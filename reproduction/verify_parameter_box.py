"""Verify a common tube of attracting BMR cycles over an eight-parameter box."""

import argparse
from fractions import Fraction
import importlib.util
from pathlib import Path
import subprocess

import numpy as np
from scipy.linalg import solve_discrete_lyapunov

# The first five entries are stiffnesses and damping gains. The last three
# are the effective yaw gain and two stereographic field coordinates.
PHYSICAL_CENTER = tuple(map(Fraction, ("1/20", "10", "2", "1/20", "3/20", "5", "1/3", "0")))
SEGMENTS = 256
STATE_DIM = 7
COEFF_DIM = 10
SHOOT_STEP = 1 / 32
SECTION_COORD = 2
LIFT_COORD = 1


def load_arithmetic(archive_root):
    """Reuse the release's outward-rounded interval operations without executing its main."""
    source = archive_root / "inputs" / "frozen" / "verify.py"
    spec = importlib.util.spec_from_file_location("frozen_arithmetic", source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def enclosure(exact):
    """Bracket a rational by the nearest binary64 value and at most one neighbor."""
    number = float(exact)
    rounded = Fraction(number)
    return (np.nextafter(number, -np.inf) if rounded > exact else number,
            np.nextafter(number, np.inf) if rounded < exact else number)


def yaw_products(b, iv):
    """Map the magnetic direction into five coefficients of the yaw polynomial."""
    x, y, z = b
    xx, yy = iv.mul(x, x), iv.mul(y, y)
    twice = iv.point(2)
    return (iv.mul(twice, iv.mul(x, y)), iv.mul(twice, iv.sub(yy, xx)),
            iv.neg(iv.mul(twice, iv.add(xx, yy))),
            iv.mul(y, z), iv.neg(iv.mul(x, z)))


def yaw_derivative(b, db, iv):
    """Differentiate the yaw polynomial's quadratic products in one direction."""
    x, y, z = b
    dx, dy, dz = db
    dxx, dyy = iv.mul(x, dx), iv.mul(y, dy)
    twice, four = iv.point(2), iv.point(4)
    return (iv.mul(twice, iv.add(iv.mul(x, dy), iv.mul(y, dx))),
            iv.mul(four, iv.sub(dyy, dxx)), iv.neg(iv.mul(four, iv.add(dxx, dyy))),
            iv.add(iv.mul(y, dz), iv.mul(z, dy)),
            iv.neg(iv.add(iv.mul(x, dz), iv.mul(z, dx))))


def coefficient_data(radius, iv):
    """Enclose the physical-to-polynomial map and its derivative on the whole box."""
    step = Fraction(radius)
    coordinate_radii = [p * step for p in PHYSICAL_CENTER[:6]] + [step, step]
    params = [(enclosure(p - r)[0], enclosure(p + r)[1])
              for p, r in zip(PHYSICAL_CENTER, coordinate_radii, strict=True)]
    yaw, u, v = params[5:]
    u2, v2 = iv.mul(u, u), iv.mul(v, v)
    radius2 = iv.add(u2, v2)
    denom = iv.add(iv.point(1), radius2)
    twice = iv.point(2)
    bx = iv.div(iv.mul(twice, u), denom)
    by = iv.div(iv.mul(twice, v), denom)
    bz = iv.div(iv.sub(radius2, iv.point(1)), denom)
    field = bx, by, bz
    products = yaw_products(field, iv)
    coefficients = [*params[:5], *(iv.mul(yaw, entry) for entry in products)]
    deriv = np.zeros((COEFF_DIM, len(params), 2))
    for i in range(5):
        deriv[i, i] = 1
    deriv[5:, 5] = products
    for j, coordinate in enumerate((u, v)):
        end_denom = iv.mul(twice, coordinate)
        db = [iv.div(iv.sub(end_denom if i == 2 else iv.point(2 if i == j else 0),
                           iv.mul(end_denom, entry)), denom)
              for i, entry in enumerate(field)]
        deriv[5:, 6 + j] = [iv.mul(yaw, entry) for entry in yaw_derivative(field, db, iv)]
    return np.asarray(coefficients), field, deriv, np.asarray([enclosure(r)[1] for r in coordinate_radii])


def center_coefficients():
    """Return tight enclosures of the exact rational coefficients at the release tuning."""
    yaw_coefficients = tuple(map(Fraction, ("0", "-18/5", "-18/5", "0", "12/5")))
    return np.asarray([enclosure(x) for x in (*PHYSICAL_CENTER[:5], *yaw_coefficients)])


def flow(executable, start, time, coeff):
    """Run the interval Taylor kernel and recover its exact binary64 endpoints."""
    bits = lambda value: str(np.float64(value).view(np.uint64))
    words = [str(SEGMENTS), bits(SHOOT_STEP)]
    words.extend(bits(value) for value in np.r_[time, coeff.ravel(), start.ravel()])
    out = subprocess.run([str(executable)], text=True, input=" ".join(words), check=True,
                         capture_output=True).stdout
    values = np.fromstring(out, sep=" ", dtype=np.uint64).view(np.float64).reshape(SEGMENTS, STATE_DIM, 22, 2)
    if not np.isfinite(values).all() or np.any(values[..., 0] > values[..., 1]):
        raise ValueError("invalid interval kernel result")
    return values


def shooting_row_data(segments, initial, iv):
    """Construct the sparse multiple-shooting Jacobians with fixed row and column ordering."""
    node_dim = SEGMENTS * STATE_DIM
    n = node_dim + 1
    segment, axis = np.indices((SEGMENTS, STATE_DIM))
    active = ~((segment == SEGMENTS - 1) & (axis == LIFT_COORD))
    segment, axis = segment[active], axis[active]
    following = ((segment + 1) % SEGMENTS) * STATE_DIM + axis
    slots = np.zeros((n, STATE_DIM + 2), dtype=int)
    slots[:-2, :STATE_DIM] = segment[:, None] * STATE_DIM + np.arange(STATE_DIM)
    slots[:-2, STATE_DIM] = node_dim
    slots[:-2, STATE_DIM + 1] = following
    slots[-2, :4] = np.arange(4)
    slots[-1, 0] = SECTION_COORD
    state_jac = np.zeros((*slots.shape, 2))
    coeff_jac = np.zeros((n, COEFF_DIM, 2))
    state_jac[:-2, :STATE_DIM + 1] = segments[segment, axis, 1:STATE_DIM + 2]
    state_jac[:-2, -1] = -1
    state_jac[-2, :4, :] = np.column_stack(iv.mul(iv.point(2), tuple(initial[:4].T)))
    state_jac[-1, 0] = 1
    coeff_jac[:-2] = segments[segment, axis, STATE_DIM + 2:STATE_DIM + 2 + COEFF_DIM]
    return slots, state_jac, coeff_jac, (segment, axis, following)


def residual_center(endpoint, centers, rows, iv):
    """Enclose the release shooting residual at the original numerical proposal."""
    segment, axis, following = rows
    residual = np.zeros((centers.size + 1, 2))
    residual[:-2] = np.column_stack(iv.sub(tuple(endpoint[segment, axis].T),
                                           iv.point(centers.ravel()[following])))
    norm = iv.point(0.)
    for x in centers[0, :4]:
        norm = iv.add(norm, iv.mul(iv.point(x), iv.point(x)))
    residual[-2] = iv.sub(norm, iv.point(1.))
    residual[-1] = centers[0, SECTION_COORD]
    return residual


def defect_at_proposal(preconditioner, slots, midpoint, iv):
    """Bound the binary64 proposal defect through verified sparse dot products."""
    n = len(slots)
    columns = [[] for _ in range(n)]
    for row, (positions, values) in enumerate(zip(slots, midpoint, strict=True)):
        for col, value in zip(positions, values, strict=True):
            if value:
                columns[col].append((row, value))
    sums = np.zeros(n)
    for col, entries in enumerate(columns):
        image = iv.point(np.zeros(n))
        for row, value in entries:
            image = iv.add(image, iv.mul(iv.point(preconditioner[:, row]), iv.point(value)))
        expected = np.zeros(n)
        expected[col] = 1
        sums = iv.up(sums + iv.ab(iv.sub(iv.point(expected), image)))
    return float(sums.max())


def radius_checks(midpoint, state_jac, coeff_jac, slots, inverse, predictor, diff, q0, eta0, radius, iv):
    """Bound the fixed-point defect and its affine-predictor residual."""
    bounds = (state_jac[..., 0], state_jac[..., 1])
    row_variation = iv.rowsum_up(iv.ab(iv.sub(bounds, iv.point(midpoint))))
    correction = iv.nonneg_dot(abs(inverse), row_variation[:, None]).max()
    qbound = iv.up(q0 + correction)
    combined = (coeff_jac[..., 0].copy(), coeff_jac[..., 1].copy())
    for j in range(slots.shape[1]):
        term = iv.mul((bounds[0][:, j, None], bounds[1][:, j, None]),
                      iv.point(predictor[slots[:, j]]))
        combined = iv.add(combined, term)
    eta_variation = iv.nonneg_dot(iv.ab(combined), diff[:, None])
    eta = iv.up(eta0 + iv.nonneg_dot(abs(inverse), eta_variation).max())
    lhs = iv.up(eta + iv.up(qbound * radius))
    print(f"Validated bounds q={qbound:.17g}, eta={eta:.17g}, eta+q*r={lhs:.17g}, r={radius:.17g}")
    if not (qbound < 1 and lhs < radius):
        raise ArithmeticError("common shooting tube did not contract")
    return float(qbound), float(eta), float(lhs)


def transverse_maps(segments, start, block_size, iv):
    """Project each short transition to a moving five-dimensional section."""
    derivative = segments[:, :, 1:STATE_DIM + 1]

    def product(start, end):
        """Multiply the interval segment derivatives with a balanced tree."""
        if start + 1 == end:
            return derivative[start, ..., 0], derivative[start, ..., 1]
        middle = (start + end) // 2
        return iv.mm_mr(product(middle, end), product(start, middle))

    nodes = list(range(0, SEGMENTS, block_size))
    charts = [(LIFT_COORD, SECTION_COORD)]
    for node in nodes[1:]:
        q_mid = iv.midpoint(tuple(start[node, :4].T))
        elim = int(np.argmax(abs(q_mid)))
        speeds = abs(iv.midpoint(tuple(segments[node, :, 20].T)))
        speeds[elim] = 0
        charts.append((elim, int(np.argmax(speeds))))
    maps = []
    chart_speed = np.inf
    for i, node in enumerate(nodes):
        j = (i + 1) % len(nodes)
        nxt = nodes[j]
        elim, phase = charts[i]
        elim_out, phase_out = charts[j]
        free = [axis for axis in range(STATE_DIM) if axis not in (elim, phase)]
        selected = [axis for axis in range(STATE_DIM) if axis not in (elim_out, phase_out)]
        lift_lo = np.eye(STATE_DIM)[:, free]
        lift_hi = lift_lo.copy()
        for col, axis in enumerate(free):
            if axis < 4:
                lift_lo[elim, col], lift_hi[elim, col] = iv.div(
                    iv.neg(tuple(start[node, axis])), tuple(start[node, elim]))
        amb = iv.mm_mr(product(node, node + block_size), (lift_lo, lift_hi))
        field = tuple(segments[nxt, :, 20, :].T)
        section_speed = iv.get(field, phase_out)
        chart_speed = min(chart_speed, max(section_speed[0], -section_speed[1]))
        ratio = iv.div(iv.get(amb, phase_out), section_speed)
        outer = iv.mul((field[0][:, None], field[1][:, None]), (ratio[0][None, :], ratio[1][None, :]))
        maps.append(iv.get(iv.sub(amb, outer), selected))
    print(f"Sections: {len(nodes)}, absolute scaled crossing speed >= {chart_speed:.17g}")
    return maps


def metric_proposals(maps, iv):
    """Propose a periodic sequence of quadratic metrics from midpoint transitions."""
    midpoints = [iv.midpoint(entry) for entry in maps]
    identity = np.eye(5)
    monodromy = identity
    for entry in midpoints:
        monodromy = entry @ monodromy
    spectral_radius = abs(np.linalg.eigvals(monodromy)).max()
    if not 0 < spectral_radius < 1:
        raise ArithmeticError("could not propose a contracting periodic metric")
    # A fraction of the observed logarithmic margin is used for the proposal.
    scale = np.exp(-0.8 * np.log(spectral_radius) / len(maps))
    scaled = [scale * entry for entry in midpoints]
    source = np.zeros((5, 5))
    for entry in reversed(scaled):
        source = identity + entry.T @ source @ entry
    first = solve_discrete_lyapunov((scale**len(maps) * monodromy).T, source)
    metrics = [first]
    for entry in reversed(scaled[1:]):
        metrics.append(identity + entry.T @ metrics[-1] @ entry)
    metrics[1:] = reversed(metrics[1:])
    factors = [np.linalg.cholesky((s + s.T) / 2).T for s in metrics]
    return factors, float((4 + scale**-2) / 5)


def attraction(segments, start, block_size, iv):
    """Verify each short transition in two consecutive quadratic metrics."""
    maps = transverse_maps(segments, start, block_size, iv)
    factors, gamma_hint = metric_proposals(maps, iv)
    identity = np.eye(5)
    max_inverse_defect = max_gram_defect = 0.
    contraction2 = 1.
    block_gains = []
    for i, transition in enumerate(maps):
        left = iv.point(factors[(i + 1) % len(maps)])
        source = iv.point(factors[i])
        proposed_inverse = iv.point(np.linalg.inv(factors[i]))
        residual = iv.sub(iv.mm_mr(source, proposed_inverse), iv.point(identity))
        inverse_defect = iv.up(5 * iv.norm_inf(residual))
        max_inverse_defect = max(max_inverse_defect, inverse_defect)
        if inverse_defect >= 1:
            raise ArithmeticError(f"source metric inverse failed at block {i}")
        output = iv.mm_mr(left, iv.mm_mr(transition, proposed_inverse))
        gram = iv.mm_mr(iv.transpose(output), output)
        lower = iv.sub(iv.point(1), iv.point(inverse_defect))

        def gram_defect(target):
            """Test a proposed local squared norm bound by a validated congruence."""
            threshold = iv.mul(iv.point(target), iv.mul(lower, lower))[0]
            dissipation = iv.sub(iv.point(threshold * identity), gram)
            try:
                cholesky = np.linalg.cholesky(iv.midpoint(dissipation))
            except np.linalg.LinAlgError:
                return np.inf
            normalizer = iv.point(np.linalg.inv(cholesky))
            normalized = iv.mm_mr(iv.mm_mr(normalizer, dissipation), iv.transpose(normalizer))
            return iv.norm_inf(iv.sub(normalized, iv.point(identity)))

        # Allow local growth. Only the validated product around the whole cycle must contract.
        low, gamma = 0., max(1., gamma_hint)
        for _ in range(8):
            defect = gram_defect(gamma)
            if defect < 1:
                break
            low, gamma = gamma, 1.05 * gamma
        if defect >= 1:
            raise ArithmeticError(f"block {i} Gram estimate failed even at {gamma:.17g}")
        for _ in range(12):
            mid = (low + gamma) / 2
            trial = gram_defect(mid)
            if trial < 1:
                gamma, defect = mid, trial
            else:
                low = mid
        max_gram_defect = max(max_gram_defect, defect)
        contraction2 = iv.up(contraction2 * gamma)
        block_gains.append(gamma)
    print(f"Common block metric defects: inverse {max_inverse_defect:.17g}, Gram {max_gram_defect:.17g}")
    print(f"Largest squared block gain {max(block_gains):.17g}; squared product {contraction2:.17g}")
    if not 0 <= contraction2 < 1:
        raise ArithmeticError("the squared return contraction must be below one")
    return float(max_inverse_defect), float(max_gram_defect), float(contraction2), np.asarray(block_gains)


def first_return(segments, initial, time, iv):
    """Exclude early returns of both physical lifts throughout the parameter tube."""
    final_lift = segments[-1, LIFT_COORD, 0, 0]
    if min(initial[LIFT_COORD, 0], final_lift, time[0]) <= 0:
        raise ArithmeticError("positive time or final lift condition failed")
    start_speed = segments[0, SECTION_COORD, 20, 0]
    if start_speed <= 0:
        raise ArithmeticError("the launch section is not transverse")
    cover = segments[:, :, 19, :]
    target = initial.copy()
    target[SECTION_COORD] = 0
    opposite = target.copy()
    opposite[:4] = -target[:4, ::-1]
    margin = lambda box, node: np.maximum(iv.dn(box[..., 0] - node[..., 1]),
                                           iv.dn(node[..., 0] - box[..., 1])).max(axis=1).min()
    same_gap = margin(cover[1:-1], target)
    opposite_gap = margin(cover, opposite)
    speed = segments[[0, SEGMENTS-1], SECTION_COORD, 21, 0].min()
    print(f"Passage bounds: same lift {same_gap:.17g}, opposite lift {opposite_gap:.17g}, endpoint speed {speed:.17g}")
    if min(same_gap, opposite_gap, speed) <= 0:
        raise ArithmeticError("a possible early return was not excluded")
    return tuple(map(float, iv.mul(iv.point(8), tuple(time))))


def main():
    """Certify the fixed family, with alternate radii available as explicit research inputs."""
    parser = argparse.ArgumentParser(description=__doc__)
    source_root = Path(__file__).resolve().parent
    parser.add_argument("--baseline", type=Path, default=source_root.parent / "research" / "baseline")
    parser.add_argument("--parameter-bits", type=int, default=27)
    parser.add_argument("--state-bits", type=int, default=21)
    parser.add_argument("--block-size", type=int, choices=(4, 8, 16, 32, 64), default=16)
    args = parser.parse_args()
    if not __debug__ or not (1 <= args.parameter_bits <= 46 and 1 <= args.state_bits <= 32):
        raise ValueError("run verification with assertions enabled and valid dyadic radii")
    baseline = args.baseline.resolve()
    iv = load_arithmetic(baseline)
    frozen = baseline / "inputs" / "frozen"
    with np.load(frozen / "shooting_centers.npz", allow_pickle=False) as supplied:
        centers, t0 = supplied["nodes"], float(supplied["tau"])
    if centers.shape != (SEGMENTS, STATE_DIM):
        raise ValueError("incorrect frozen mesh dimensions")
    folder = source_root.parent / "research"
    folder.mkdir(exist_ok=True)
    executable = folder / "parameter_flow.exe"
    subprocess.run(["g++", "-std=c++17", "-O2", "-ffp-contract=off", "-fno-fast-math",
                    "-Wno-return-type", "-I", str(frozen), str(source_root / "parameter_flow.cpp"),
                    "-o", str(executable)], check=True)

    radius, pr = 2.**(-args.state_bits), 2.**(-args.parameter_bits)
    central_coeff = center_coefficients()
    coeff, field, param_jac, diff = coefficient_data(pr, iv)
    _, _, param_center, _ = coefficient_data(0, iv)
    point_states = np.stack((centers, centers), axis=-1)
    point_time = (t0, t0)
    at_center = flow(executable, point_states, point_time, central_coeff)
    slots, state_jac, coeff_jac, rows = shooting_row_data(at_center, point_states[0], iv)
    exact_mid = iv.midpoint(tuple(np.moveaxis(state_jac, -1, 0)))
    n = len(slots)
    dense = np.zeros((n, n))
    for j in range(slots.shape[1]):
        dense[np.arange(n), slots[:, j]] += exact_mid[:, j]
    inverse = np.linalg.inv(dense)
    midpoint_coeff = iv.midpoint((coeff_jac[..., 0], coeff_jac[..., 1]))
    midpoint_param = iv.midpoint((param_center[..., 0], param_center[..., 1]))
    predictor = -inverse @ (midpoint_coeff @ midpoint_param)
    q0 = defect_at_proposal(inverse, slots, exact_mid, iv)
    r0 = residual_center(at_center[:, :, 0], centers, rows, iv)
    eta0 = iv.ab(iv.mm(iv.point(inverse), (r0[:, 0, None], r0[:, 1, None]))).max()

    shift = iv.nonneg_dot(abs(predictor), diff[:, None])[:, 0]
    radii = iv.up(radius + shift)
    start = np.stack(iv.box(centers, radii[:-1].reshape(centers.shape)), axis=-1)
    time = np.asarray(iv.box(t0, radii[-1]))
    print(f"Relative gain and absolute field-chart radius 2^-{args.parameter_bits}, predictor shift <= {shift.max():.17g}")
    print(f"Certified rectangular field enclosure (coordinate bounds): {field}")
    segments = flow(executable, start, time, coeff)
    _, state_jac, coeff_jac, _ = shooting_row_data(segments, start[0], iv)
    theta_derivative = np.stack(iv.mm((coeff_jac[..., 0], coeff_jac[..., 1]),
                                      (param_jac[..., 0], param_jac[..., 1])), axis=-1)
    qbound, eta, lhs = radius_checks(exact_mid, state_jac, theta_derivative, slots, inverse, predictor,
                                      diff, q0, eta0, radius, iv)
    period = first_return(segments, start[0], time, iv)
    s_error, defect, contraction2, block_gains = attraction(segments, start, args.block_size, iv)
    print(f"Least period interval: [{period[0]:.17g}, {period[1]:.17g}] s")
    print(f"Common squared return contraction <= {contraction2:.17g}")
    print("PASS: an analytically continued primitive exponentially attracting orbit throughout the parameter box")
    np.savez(source_root / "parameter-box-output.npz", period=period, contraction2=contraction2,
             parameter_radius=pr, state_radius=radius, qbound=qbound, eta=eta, lhs=lhs,
             s_defect=s_error, dissipation_defect=defect, squared_block_gains=block_gains, coefficient_box=coeff,
             field_box=field, initial_state=start[0], predictor=predictor)


if __name__ == "__main__":
    main()
