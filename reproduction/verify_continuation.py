"""Certify anisotropic continuations of the frozen BMR error cycle."""

import argparse
from fractions import Fraction
from pathlib import Path
import subprocess

import numpy as np
from scipy.integrate import solve_ivp

import verify_parameter_box as base

# Relative coordinates for the six gains and additive coordinates for the field.
PHYSICAL_SCALES = (*base.PHYSICAL_CENTER[:6], Fraction(1), Fraction(1))
ROOT = Path(__file__).resolve().parent


def physical_box(center, widths, iv):
    """Enclose the field chart, coefficients, and normalized parameter Jacobian."""
    physical = [p + s * t for p, s, t in zip(base.PHYSICAL_CENTER, PHYSICAL_SCALES, center)]
    delta = [s * t for s, t in zip(PHYSICAL_SCALES, widths)]
    params = [(base.enclosure(p - r)[0], base.enclosure(p + r)[1])
              for p, r in zip(physical, delta)]
    yaw, u, v = params[5:]
    u2, v2 = iv.mul(u, u), iv.mul(v, v)
    radio = iv.add(u2, v2)
    denom = iv.add(iv.point(1), radio)
    two = iv.point(2)
    field = (iv.div(iv.mul(two, u), denom), iv.div(iv.mul(two, v), denom),
             iv.div(iv.sub(radio, iv.point(1)), denom))
    products = base.yaw_products(field, iv)
    coeff = np.asarray([*params[:5], *(iv.mul(yaw, entry) for entry in products)])
    deriv = np.zeros((base.COEFF_DIM, len(params), 2))
    for j, factor in enumerate(PHYSICAL_SCALES[:5]):
        deriv[j, j] = base.enclosure(factor)
    deriv[5:, 5] = [iv.mul(base.enclosure(PHYSICAL_SCALES[5]), entry) for entry in products]
    for j, coordinate in enumerate((u, v)):
        end_denom = iv.mul(two, coordinate)
        db = [iv.div(iv.sub(end_denom if i == 2 else iv.point(2 if i == j else 0),
                           iv.mul(end_denom, entry)), denom) for i, entry in enumerate(field)]
        deriv[5:, 6 + j] = [iv.mul(yaw, entry) for entry in base.yaw_derivative(field, db, iv)]
    return coeff, field, deriv


def integrate_proposal(nodes, time, coeff):
    """Propose all segment endpoints in one floating-point integration."""
    k1, k2, h1, h2, d, a, b, c, g, h = coeff
    factor = np.broadcast_to(time, nodes.shape[0])[:, None]

    def rhs(_, state):
        """Evaluate the polynomial at the numerical ensemble."""
        w, x, y, z, X, Y, Z = state.reshape((-1, 7)).T
        nx, ny, nz = 2*(x*z+w*y), 2*(y*z-w*x), 1-2*(x*x+y*y)
        wx, wy = -k2*Y, k1*X
        wz = a*(x*x-y*y)+b*x*y+c*w*z+g*nx+h*ny
        return (factor * np.column_stack((
            -(wx*x+wy*y+wz*z)/2, (w*wx+wy*z-wz*y)/2,
            (w*wy+wz*x-wx*z)/2, (w*wz+wx*y-wy*x)/2,
            wy*Z-wz*Y-nx-h1*X, wz*X-wx*Z-ny-h2*Y, wx*Y-wy*X+1-nz-d*Z,
        ))).ravel()

    sol = solve_ivp(rhs, (0, base.SHOOT_STEP), nodes.ravel(), method="DOP853",
                    rtol=2e-13, atol=2e-15)
    if not sol.success:
        raise ArithmeticError("floating shooting proposal failed")
    return sol.y[:, -1].reshape(nodes.shape)


def prepare(executable, center_x, coeff, param, iv):
    """Construct exact enclosures around a proposed shooting center and inverse."""
    nodes = center_x[:-1].reshape((-1, base.STATE_DIM))
    point = np.stack((nodes, nodes), axis=-1)
    time = (center_x[-1],) * 2
    at_center = base.flow(executable, point, time, coeff)
    slots, jac, coeff_jac, rows = base.shooting_row_data(at_center, point[0], iv)
    midpoint = iv.midpoint(tuple(np.moveaxis(jac, -1, 0)))
    size = len(slots)
    dense = np.zeros((size, size))
    for j in range(slots.shape[1]):
        dense[np.arange(size), slots[:, j]] += midpoint[:, j]
    inverse = np.linalg.inv(dense)
    predictor = -inverse @ (iv.midpoint(tuple(np.moveaxis(coeff_jac, -1, 0)))
                            @ iv.midpoint(tuple(np.moveaxis(param, -1, 0))))
    r0 = base.residual_center(at_center[:, :, 0], nodes, rows, iv)
    err0 = iv.ab(iv.mm(iv.point(inverse), (r0[:, 0, None], r0[:, 1, None])))[:, 0]
    return slots, rows, midpoint, inverse, predictor, err0


def center_proposal(origin, offset, central, coeff, iv):
    """Recenter the shooting mesh with floating-point chord iterations."""
    _, (segment, axis, following), _, inverse, predictor, _ = central
    x = origin + predictor @ offset
    if not np.any(offset):
        return x
    coefficients = iv.midpoint(tuple(coeff.T))
    for _ in range(12):
        x_nodes = x[:-1].reshape((-1, base.STATE_DIM))
        ends = integrate_proposal(x_nodes, x[-1], coefficients)
        r = np.r_[ends[segment, axis] - x[following], x[:4] @ x[:4] - 1, x[base.SECTION_COORD]]
        dx = inverse @ r
        x = x - dx
        if abs(dx).max() < 1e-10:
            return x
    raise ArithmeticError("floating recentering did not settle")


def weighted_checks(z, variation, check_radii, q0, inv, iv):
    """Bound the displacement and Jacobian of the preconditioned Newton map."""
    # The inverse acts on the magnitudes of independently enclosed shooting rows.
    op = lambda x: iv.nonneg_dot(abs(inv), x[:, None])[:, 0]
    slope = iv.up(op(variation) + iv.up(q0 * check_radii.max()))
    q = iv.up(slope / check_radii).max()
    inward = iv.up(iv.up(slope + z) / check_radii).max()
    return slope, float(q), float(inward)


def shooting_tube(exe, root, widths, radius, proposal, iv, balance=0):
    """Validate a weighted shooting cube with affine prediction on the entire box."""
    center_coeff, _, param0 = physical_box(root[1], [Fraction(0)] * 8, iv)
    coeff, field, param = physical_box(root[1], widths, iv)
    x0 = root[0]
    slots, _, midpoint, inverse, predictor, err0 = (proposal if proposal is not None else
                                                     prepare(exe, x0, center_coeff, param0, iv))
    xnodes = x0[:-1].reshape((-1, base.STATE_DIM))
    diff = np.array([base.enclosure(entry)[1] for entry in widths])
    preconditioner_defect = base.defect_at_proposal(inverse, slots, midpoint, iv)
    shift = iv.nonneg_dot(abs(predictor), diff[:, None])[:, 0]
    r = np.full(x0.shape, radius)
    for it in range(balance + 1):
        ambient_r = iv.up(r + shift)
        start = np.stack(iv.box(xnodes, ambient_r[:-1].reshape(xnodes.shape)), axis=-1)
        time = np.asarray(iv.box(x0[-1], ambient_r[-1]))
        segments = base.flow(exe, start, time, coeff)
        _, state_jac, coeff_jac, _ = base.shooting_row_data(segments, start[0], iv)
        bounds = tuple(np.moveaxis(state_jac, -1, 0))
        spread = iv.ab(iv.sub(bounds, iv.point(midpoint)))
        theta = iv.mm(tuple(np.moveaxis(coeff_jac, -1, 0)), tuple(np.moveaxis(param, -1, 0)))
        combined = theta
        for j in range(slots.shape[1]):
            combined = iv.add(combined, iv.mul((bounds[0][:, j, None], bounds[1][:, j, None]),
                                                iv.point(predictor[slots[:, j]])))
        eta_rows = iv.nonneg_dot(iv.ab(combined), diff[:, None])
        eta = iv.up(err0 + iv.nonneg_dot(abs(inverse), eta_rows)[:, 0])
        row_p = iv.rowsum_up(iv.up(spread * r[slots]))
        slope, q, inward = weighted_checks(eta, row_p, r, preconditioner_defect, inverse, iv)
        print(f"Shooting trial {it}: shift {shift.max():.17g}, "
              f"r=[{r.min():.17g},{r.max():.17g}], q={q:.17g}, "
              f"eta_inf={eta.max():.17g}, inward ratio={inward:.17g}")
        if it != balance:
            # A bounded diagonal rescaling is a proposal. Each new enclosure is recomputed.
            required = eta + slope
            r = np.clip(required * radius / required.max(), radius/64, radius)
    print(f"Variational kernel: all {len(segments)} strict Picard covers and Taylor enclosures")
    return segments, start, time, q, inward, eta, r, predictor, field


def upper_sqrt(value, iv):
    """Verify a binary64 square-root upper bound by squaring it outwards."""
    root = max(np.sqrt(value), np.sqrt(np.finfo(float).smallest_subnormal))
    while iv.mul(iv.point(root), iv.point(root))[0] < value:
        root = iv.up(root)
    return float(root)


def frobenius_bound(matrix, iv):
    """Bound the Euclidean norm of any matrix with nonnegative entrywise bounds."""
    flat = matrix.ravel()[None, :]
    check = iv.rowsum_up(iv.up(flat * flat))[0]
    return upper_sqrt(check, iv)


def spectral_bound(matrix, iv):
    """Certify the singular-norm proposal by a Gram test and bound interval error."""
    middle = iv.midpoint(matrix)
    square = iv.mm_mr(iv.point(middle.T), iv.point(middle))
    identity = np.eye(middle.shape[1])
    guess = float(np.linalg.norm(middle, ord=2))
    limit = max(1e-12, guess * (1 + 2**-17))
    for _ in range(4):
        scalar = iv.mul(iv.point(limit), iv.point(limit))[0]
        margin = iv.sub(iv.point(scalar * identity), square)
        try:
            factor = np.linalg.cholesky(iv.midpoint(margin))
        except np.linalg.LinAlgError:
            limit *= 1.01
            continue
        normalizer = iv.point(np.linalg.inv(factor))
        transformed = iv.mm_mr(iv.mm_mr(normalizer, margin), iv.transpose(normalizer))
        if iv.norm_inf(iv.sub(transformed, iv.point(identity))) < 1:
            error = frobenius_bound(iv.ab(iv.sub(matrix, iv.point(middle))), iv)
            return float(iv.up(limit + error))
        limit *= 1.01
    return frobenius_bound(iv.ab(matrix), iv)


def return_bound(segments, start, block, iv):
    """Validate the return by propagating perturbations around signed nominal products."""
    transitions = base.transverse_maps(segments, start, block, iv)
    factors, _ = base.metric_proposals(transitions, iv)
    size = len(transitions)
    identity = np.eye(5)
    center = []
    spread = []
    for i, transition in enumerate(transitions):
        source = iv.point(factors[i])
        inverse = iv.point(np.linalg.inv(factors[i]))
        defect = iv.ab(iv.sub(iv.mm_mr(source, inverse), iv.point(identity)))
        inverse_error = frobenius_bound(defect, iv)
        if inverse_error >= 1:
            raise ArithmeticError("singular metric proposal")
        target = iv.point(factors[(i + 1) % size])
        matrix = iv.mm_mr(target, iv.mm_mr(transition, inverse))
        midpoint = iv.midpoint(matrix)
        middle = iv.point(midpoint)
        # With R=L_i Z_i, the exact adapted map equals (L_{i+1} A_i Z_i) R^{-1}.
        relative_error = iv.div(iv.point(inverse_error), iv.sub(iv.point(1), iv.point(inverse_error)))[1]
        radius = frobenius_bound(iv.ab(iv.sub(matrix, middle)), iv)
        norm = spectral_bound(matrix, iv)
        spread.append(float(iv.add(iv.point(radius), iv.mul(iv.point(norm), iv.point(relative_error)))[1]))
        center.append(middle)
    norms = np.eye(size + 1)
    for i in range(size):
        product = iv.point(identity)
        for j in range(i, size):
            product = iv.mm_mr(center[j], product)
            norms[j + 1, i] = spectral_bound(product, iv)
    errors = np.zeros(size + 1)
    for j in range(1, size + 1):
        terms = (norms[j, 1:j+1], np.array(spread[:j]), iv.up(norms[:j, 0] + errors[:j]))
        errors[j] = iv.rowsum_up(iv.up(iv.up(terms[0] * terms[1]) * terms[2])[None, :])[0]
    upper = float(iv.up(norms[-1, 0] + errors[-1]))
    print(f"Signed center return norm {norms[-1, 0]:.17g}, accumulated perturbation {errors[-1]:.17g}, "
          f"largest local perturbation {max(spread):.17g}, total {upper:.17g}")
    return upper


def run(args):
    """Run the requested experiments in one process with a shared central proposal."""
    baseline = args.baseline.resolve()
    iv = base.load_arithmetic(baseline)
    frozen = baseline / "inputs" / "frozen"
    with np.load(frozen / "shooting_centers.npz", allow_pickle=False) as supplied:
        origin = np.r_[supplied["nodes"].ravel(), float(supplied["tau"])]
    research = ROOT.parent / "research"
    research.mkdir(exist_ok=True)
    exe = research / "continuation_flow.exe"
    if not args.reuse_kernel:
        subprocess.run(["g++", "-std=c++17", "-O2", "-ffp-contract=off", "-fno-fast-math",
                        "-Wno-return-type", "-I", str(frozen), str(ROOT / "parameter_flow.cpp"),
                        "-o", str(exe)], check=True)
    zero = [Fraction(0)] * 8
    c0, _, param0 = physical_box(zero, zero, iv)
    pre = prepare(exe, origin, c0, param0, iv)
    for trial in args.trial:
        values = trial.split(",")
        if len(values) != 4:
            raise ValueError("trial is gain-bits,u-bits,v-bits,state-bits")
        g, u, v, r = (int(item) for item in values)
        widths = [Fraction(2)**-bits for bits in ([g]*6 + [u, v])]
        center = zero.copy()
        center[7] = Fraction(args.v_center)
        coeff, _, _ = physical_box(center, zero, iv)
        x0 = center_proposal(origin, np.array(center, dtype=float), pre, coeff, iv)
        print(f"Trial {trial}, v center {center[7]}, local proposal shift {abs(origin - x0).max():.17g}")
        data = shooting_tube(exe, (x0, center), widths, 2.**-r,
                             pre if not center[7] else None, iv, args.balance)
        segments, start, time, q, inward, _, _, _, field = data
        if q >= 1 or inward >= 1:
            print("FAIL: shooting inequalities")
            if not args.diagnose:
                continue
        period = base.first_return(segments, start[0], time, iv)
        old = []
        for block in args.blocks:
            try:
                gamma = return_bound(segments, start, block, iv)
            except (ArithmeticError, np.linalg.LinAlgError) as exc:
                print(f"Return bound unavailable for block {block}: {exc}")
                continue
            if args.compare:
                try:
                    old.append(base.attraction(segments, start, block, iv)[2])
                except ArithmeticError as exc:
                    print(f"Earlier return bound for block {block}: {exc}")
            if gamma < 1 and q < 1 and inward < 1:
                print(f"PASS: primitive local attractor, block {block}, period {period}, norm <= {gamma:.17g}")
        print(f"Field enclosure: {field}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, default=ROOT.parent / "research" / "baseline")
    parser.add_argument("--trial", action="append", required=True)
    parser.add_argument("--v-center", default="0")
    parser.add_argument("--blocks", type=int, nargs="+", default=[16])
    parser.add_argument("--balance", type=int, default=0)
    parser.add_argument("--compare", action="store_true")
    parser.add_argument("--diagnose", action="store_true")
    parser.add_argument("--reuse-kernel", action="store_true")
    run(parser.parse_args())
