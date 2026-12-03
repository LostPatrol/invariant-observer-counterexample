"""Validate BMR continuation by shooting between fixed local sections."""

import argparse
from fractions import Fraction
from pathlib import Path
import subprocess

import numpy as np
from scipy.linalg import block_diag, schur, solve_discrete_lyapunov

import verify_continuation as support
import verify_parameter_box as base

# The launch chart agrees with the original certificate. The other charts fix
# a transverse component and solve the unit-quaternion equation locally.
ROOT = Path(__file__).resolve().parent
COUNT = base.SEGMENTS
BLOCK = 16
ZERO = (Fraction(0),) * 8
FROZEN_RADIUS = 1e-10


def sqrt_box(a, iv):
    """Enclose a positive square root by verifying both squared endpoints."""
    if np.any(a[0] <= 0):
        raise ArithmeticError("unit-quaternion chart does not stay in its hemisphere")
    lo, hi = iv.dn(np.sqrt(a[0])), iv.up(np.sqrt(a[1]))
    while np.any(mask := (iv.mul(iv.point(lo), iv.point(lo))[1] > a[0])):
        lo[mask] = iv.dn(lo[mask])
    while np.any(mask := (iv.mul(iv.point(hi), iv.point(hi))[0] < a[1])):
        hi[mask] = iv.up(hi[mask])
    return lo, hi


def field(state, coefficients, iv):
    """Enclose the physical polynomial vector field at all chart boxes."""
    w, x, y, z, X, Y, Z = [iv.get(state, (slice(None), i)) for i in range(7)]
    k1, k2, h1, h2, d, xx, xy, wz, cx, cy = [tuple(x) for x in coefficients]
    s = iv.point
    m, a, b = iv.mul, iv.add, iv.sub
    x2, y2 = m(x, x), m(y, y)
    nx = m(s(2), a(m(x,z), m(w,y)))
    ny = m(s(2), b(m(y,z), m(w,x)))
    nz = b(s(1), m(s(2), a(x2, y2)))
    wx, wy = m(iv.neg(k2),Y), m(k1,X)
    omega = a(a(a(m(xx,b(x2,y2)),m(xy,m(x,y))),m(wz,m(w,z))),a(m(cx,nx),m(cy,ny)))
    rhs = [m(s(-.5),a(a(m(wx,x),m(wy,y)),m(omega,z))),
           m(s(.5),b(a(m(w,wx),m(wy,z)),m(omega,y))),
           m(s(.5),b(a(m(w,wy),m(omega,x)),m(wx,z))),
           m(s(.5),b(a(m(w,omega),m(wx,y)),m(wy,x))),
           b(b(b(m(wy,Z),m(omega,Y)),nx),m(h1,X)),
           b(b(b(m(omega,X),m(wx,Z)),ny),m(h2,Y)),
           b(a(b(m(wx,Y),m(wy,X)),b(s(1),nz)),m(d,Z))]
    return tuple(np.column_stack([entry[i] for entry in rhs]) for i in range(2))


def local_flow(exe, start, times, coeff):
    """Enclose each flight on its own physical timescale with the same design box."""
    bits = lambda value: str(np.float64(value).view(np.uint64))
    words = [str(COUNT), bits(base.SHOOT_STEP)]
    words.extend(bits(value) for value in coeff.ravel())
    flights = np.column_stack((times.T, np.column_stack((start[0].ravel(), start[1].ravel()))
                              .reshape(COUNT, -1)))
    words.extend(bits(value) for value in flights.ravel())
    result = subprocess.run([str(exe), "--local-time"], text=True, input=" ".join(words),
                            check=True, capture_output=True)
    boxes = np.fromstring(result.stdout, sep=" ", dtype=np.uint64).view(np.float64).reshape(COUNT, 7, 22, 2)
    if not np.isfinite(boxes).all() or np.any(boxes[..., 0] > boxes[..., 1]):
        raise ArithmeticError("nonfinite or inconsistent flight enclosure")
    return boxes


def batched_product(a, b, iv):
    """Multiply interval matrices by explicit outward-rounded vectorized sums."""
    shape = (a[0].shape[0], a[0].shape[1], b[0].shape[2])
    total = iv.point(np.zeros(shape))
    for j in range(a[0].shape[2]):
        total = iv.add(total, iv.mul((a[0][:, :, j, None], a[1][:, :, j, None]),
                                   (b[0][:, None, j, :], b[1][:, None, j, :])))
    return total


class Mesh:
    """Use five physical section coordinates and one flight offset per mesh node."""

    def __init__(self, reference, time):
        """Set fixed sections from the binary64 reference trajectory."""
        self.reference = reference
        self.time = time
        self.i = np.arange(COUNT)
        self.following = (self.i + 1) % COUNT
        self.elim = np.argmax(abs(reference[:, :4]), axis=1)
        speeds = abs(np.roll(reference, -1, axis=0) - np.roll(reference, 1, axis=0))
        speeds[self.i, self.elim] = 0
        self.phase = speeds.argmax(axis=1)
        self.elim[0], self.phase[0] = base.LIFT_COORD, base.SECTION_COORD
        self.sign = np.sign(reference[self.i, self.elim])
        self.free = np.array([[j for j in range(7) if j not in (e, p)]
                              for e, p in zip(self.elim, self.phase, strict=True)])
        self.select = np.column_stack((self.free[self.following], self.phase[self.following]))
        self.origin = np.column_stack((reference[self.i[:, None], self.free], np.zeros(COUNT)))
        self.phase_levels = reference[self.i, self.phase].copy()
        self.phase_levels[0] = 0
        count = 6 * COUNT
        self.slots = np.empty((COUNT, 6, 7), dtype=int)
        self.slots[:, :, :6] = 6*self.i[:, None, None] + np.arange(6)
        self.slots[:, :, 6] = 6*self.following[:, None] + np.r_[np.arange(5), 0]
        self.slots = self.slots.reshape(count, 7)

    def embed(self, x, width, iv):
        """Complete unit quaternions and convert local flight offsets into timescales."""
        x, width = x.reshape(COUNT, 6), width.reshape(COUNT, 6)
        lo, hi = (x, x) if not np.any(width) else iv.box(x, width)
        start = [np.zeros(self.reference.shape), np.zeros(self.reference.shape)]
        for z, src in zip(start, (lo, hi), strict=True):
            z[self.i[:, None], self.free] = src[:, :5]
            z[self.i, self.phase] = self.phase_levels
        sumq = iv.point(np.zeros(COUNT))
        for k in range(4):
            qk = start[0][:, k], start[1][:, k]
            sumq = iv.add(sumq, iv.mul(qk, qk))
        abs_q = sqrt_box(iv.sub(iv.point(1), sumq), iv)
        qlo, qhi = iv.mul(iv.point(self.sign), abs_q)
        for z, q in zip(start, (qlo, qhi), strict=True):
            z[self.i, self.elim] = q
        times = iv.add(iv.point(self.time), iv.mul(iv.point(1/base.SHOOT_STEP), (lo[:, 5], hi[:, 5])))
        if np.any(times[0] <= 0):
            raise ArithmeticError("a flight may have nonpositive duration")
        return tuple(start), np.stack(times), abs_q

    def enclose(self, exe, x, width, coeff, iv):
        """Compute the ambient flow cover and analytic section derivatives."""
        start, times, abs_q = self.embed(x, width, iv)
        boxes = local_flow(exe, start, times, coeff)
        ends = boxes[self.i[:, None], self.select, 0, :]
        shift = x.reshape(COUNT, 6)[self.following].copy()
        shift[:, 5] = self.phase_levels[self.following]
        residual = iv.sub(tuple(np.moveaxis(ends, -1, 0)), iv.point(shift))
        lifts = [np.zeros((COUNT, 7, 5)), np.zeros((COUNT, 7, 5))]
        for j in range(5):
            rows = self.free[:, j]
            active = rows < 4
            position = self.i, rows
            signed = iv.mul(iv.point(-self.sign), (start[0][position], start[1][position]))
            norm_derivative = iv.div(signed, abs_q)
            for lift, derivative in zip(lifts, norm_derivative, strict=True):
                lift[position[0], position[1], j] = 1
                lift[self.i[active], self.elim[active], j] = derivative[active]
        raw = tuple(np.moveaxis(boxes[self.i[:, None], self.select, 1:9], -1, 0))
        tangent = batched_product((raw[0][:, :, :7], raw[1][:, :, :7]), lifts, iv)
        timer = iv.mul(iv.point(1/base.SHOOT_STEP), (raw[0][:, :, 7], raw[1][:, :, 7]))
        next_deriv = np.tile(np.r_[[-1.]*5, 0.], (COUNT, 1))
        jac = tuple(np.concatenate((v, t[:, :, None], next_deriv[:, :, None]), axis=2).reshape(-1, 7)
                    for v, t in zip(tangent, timer, strict=True))
        coeff_jac = tuple(np.moveaxis(boxes[self.i[:, None], self.select, 9:19], -1, 0).reshape(2, -1, 10))
        return tuple(r.ravel() for r in residual), jac, coeff_jac, boxes, start, times

    def old_branch_match(self, widths, coeff, iv):
        """Put the old frozen orbit in the new central shooting cube."""
        # Near each old node, the old and new sampling times differ by at most this amount.
        time_shift = 2.**-30
        ambient = 2.**-23
        f = field(iv.box(self.reference, ambient), coeff, iv)
        abs_f = iv.ab(f)
        spatial = iv.up(FROZEN_RADIUS + iv.up(time_shift * abs_f))
        if spatial.max() >= ambient:
            raise ArithmeticError("old-to-new phase flight cover failed")
        options = f[0][self.i, self.phase], f[1][self.i, self.phase]
        speed = np.maximum(options[0], -options[1]).min()
        if iv.dn(speed*time_shift) <= FROZEN_RADIUS:
            raise ArithmeticError("old orbit may miss a fixed section within the matched time")
        add_time = iv.up(2*time_shift + iv.up(base.SHOOT_STEP * FROZEN_RADIUS))
        old_range = np.column_stack((spatial[self.i[:, None], self.free], np.full(COUNT, add_time)))
        overlap = iv.up(old_range.ravel() / widths).max()
        if overlap >= 1:
            raise ArithmeticError(f"the old root may lie outside the new tube, ratio {overlap:.17g}")
        return float(speed), float(overlap)


def prepare(mesh, exe, origin, coeff, param, iv):
    """Propose a preconditioner and predictor, then enclose the reference defect."""
    r0, jac, coeff_jac, *_ = mesh.enclose(exe, origin, np.zeros(origin.size), coeff, iv)
    midpoint = iv.midpoint(jac)
    dense = np.zeros((origin.size, origin.size))
    for j in range(mesh.slots.shape[1]):
        dense[np.arange(origin.size), mesh.slots[:, j]] += midpoint[:, j]
    inverse = np.linalg.inv(dense)
    predictor = -inverse @ (iv.midpoint(coeff_jac) @ iv.midpoint(tuple(np.moveaxis(param, -1, 0))))
    err0 = iv.ab(iv.mm(iv.point(inverse), (r0[0][:, None], r0[1][:, None])))[:, 0]
    q0 = base.defect_at_proposal(inverse, mesh.slots, midpoint, iv)
    return midpoint, inverse, predictor, err0, q0


def check_tube(mesh, exe, origin, param_center, widths, rmax, sweeps, iv, pre):
    """Prove uniform contraction by using independently checked coordinate radii."""
    coeff, b, param = support.physical_box(param_center, widths, iv)
    midpoint, inv, predictor, err0, def0 = pre
    param_width = np.array([base.enclosure(entry)[1] for entry in widths])
    shift = iv.nonneg_dot(abs(predictor), param_width[:, None])[:, 0]
    r = np.full(origin.shape, rmax)
    for step in range(sweeps + 1):
        _, jac, cj, segments, start, times = mesh.enclose(exe, origin, iv.up(shift+r), coeff, iv)
        spread = iv.ab(iv.sub(jac, iv.point(midpoint)))
        eta_rows = iv.mm(cj, tuple(np.moveaxis(param, -1, 0)))
        for j in range(mesh.slots.shape[1]):
            predicted = iv.mul((jac[0][:, j, None], jac[1][:, j, None]),
                               iv.point(predictor[mesh.slots[:, j]]))
            eta_rows = iv.add(eta_rows, predicted)
        eta = iv.up(err0 + iv.nonneg_dot(abs(inv), iv.nonneg_dot(iv.ab(eta_rows), param_width[:, None]))[:, 0])
        vari = iv.rowsum_up(iv.up(spread * r[mesh.slots]))
        slope, q, inward = support.weighted_checks(eta, vari, r, def0, inv, iv)
        image_radius = iv.up(slope + eta)
        print(f"Sweep {step}: r range [{r.min():.9g},{r.max():.9g}], q={q:.17g}, "
              f"eta max {eta.max():.17g}, inward={inward:.17g}")
        if step != sweeps:
            # The margin, floor, and clipping only generate integration proposals.
            r = np.clip(1.3 * image_radius, rmax/64, rmax)
    print(f"Taylor covers {len(segments)}, center predictor displacement <= {shift.max():.17g}")
    return q, inward, r, image_radius, shift, b, coeff


def verify_return(mesh, exe, origin, shift, image_radius, coeff, widths, predictor, iv):
    """Enclose the exact periodic solution before the primitive-period and stability tests."""
    start, times, _ = mesh.embed(origin, iv.up(shift + image_radius), iv)
    segments = local_flow(exe, start, times, coeff)
    endpoints = segments[mesh.i, mesh.elim[mesh.following], 0, :]
    signs = mesh.sign[mesh.following]
    sign_margin = np.where(signs > 0, endpoints[:, 0], -endpoints[:, 1]).min()
    if sign_margin <= 0:
        raise ArithmeticError("a flight may end in the wrong quaternion chart hemisphere")
    print(f"Minimum signed arrival quaternion component {sign_margin:.17g}")
    # Sum the predicted flight offsets with sign before applying the shared parameter box.
    offset = origin.reshape(COUNT, 6)[:, 5]
    signed = predictor.reshape(COUNT, 6, 8)[:, 5]
    center = iv.add(iv.point(COUNT*base.SHOOT_STEP*mesh.time),
                    (-iv.rowsum_up(-offset[None, :])[0], iv.rowsum_up(offset[None, :])[0]))
    lo, hi = -iv.rowsum_up(-signed.T), iv.rowsum_up(signed.T)
    bound = np.array([base.enclosure(entry)[1] for entry in widths])
    variation = iv.nonneg_dot(iv.ab((lo, hi))[None, :], bound[:, None])[0, 0]
    local_r = iv.rowsum_up(image_radius.reshape(COUNT, 6)[None, :, 5])[0]
    total_r = iv.up(variation + local_r)
    total = iv.add(center, (-total_r, total_r))
    checked = base.first_return(segments, np.stack(start, axis=-1)[0], iv.mul(iv.point(1/8), total), iv)
    return checked, segments, np.stack(start, axis=-1)


def periodic_factors(matrices):
    """Propose Lyapunov factors for one diagonal group of a periodic system."""
    unit = np.eye(len(matrices[0]))
    product = unit
    for matrix in matrices:
        product = matrix @ product
    rho = max(abs(np.linalg.eigvals(product)))
    scale = rho**(-.8/len(matrices)) if 0 < rho < 1 else 1.
    mats = [scale * m for m in matrices]
    forcing = np.zeros_like(unit)
    for matrix in reversed(mats):
        forcing = unit + matrix.T @ forcing @ matrix
    first = solve_discrete_lyapunov((scale**len(mats)*product).T, forcing)
    forms = [first]
    for matrix in reversed(mats[1:]):
        forms.append(unit + matrix.T @ forms[-1] @ matrix)
    forms[1:] = forms[1:][::-1]
    return [np.linalg.cholesky((form + form.T)/2).T for form in forms]


def split_return(segments, start, block, iv):
    """Bound the full return in a periodic frame with a separate slow spectral pair."""
    maps = base.transverse_maps(segments, start, block, iv)
    nominal = [iv.midpoint(matrix) for matrix in maps]
    product = np.eye(5)
    for matrix in nominal:
        product = matrix @ product
    _, first, count = schur(product, output="real", sort=lambda re, im: abs(complex(re, im)) > .2)
    if count != 2:
        raise ArithmeticError("floating frame did not isolate the slow pair")
    frames = [first]
    for matrix in nominal[:-1]:
        frames.append(np.linalg.qr(matrix @ frames[-1])[0])
    rotated_frames = frames[1:] + frames[:1]
    rotate = [right.T @ matrix @ left
              for right, matrix, left in zip(rotated_frames, nominal, frames, strict=True)]
    parts = [slice(0, 2), slice(2, 5)]
    slow, fast = [periodic_factors([m[p, p] for m in rotate]) for p in parts]
    factors = [block_diag(l, r) @ frame.T for l, r, frame in zip(slow, fast, frames, strict=True)]
    comparison = iv.point(np.eye(2))
    unit = iv.point(np.eye(5))
    max_inverse = 0.
    for i, matrix in enumerate(maps):
        source = iv.point(factors[i])
        target = iv.point(factors[(i+1) % len(maps)])
        inverse = iv.point(np.linalg.inv(factors[i]))
        e = iv.norm_inf(iv.sub(iv.mm_mr(source, inverse), unit))
        if e >= 1:
            raise ArithmeticError("could not verify a frame inverse")
        max_inverse = max(e, max_inverse)
        approximate = iv.mm_mr(target, iv.mm_mr(matrix, inverse))
        inverse_error = iv.div(iv.point(e), iv.sub(iv.point(1), iv.point(e)))[1]
        r = iv.mul(iv.point(iv.norm_inf(approximate)), iv.point(inverse_error))[1]
        adapted = iv.add(approximate, (-r, r))
        positive = np.array([[support.spectral_bound((adapted[0][p, q], adapted[1][p, q]), iv)
                              for q in parts] for p in parts])
        comparison = iv.mm(iv.point(positive), comparison)
    weights = np.ones(2)
    for _ in range(12):
        new = comparison[1] @ weights
        weights = np.maximum(new / new.max(), 2.**-30)
    applied = iv.nonneg_dot(comparison[1], weights[:, None])[:, 0]
    norm = float(iv.up(applied/weights).max())
    squared = float(iv.up(norm*norm))
    print(f"Split return comparison {comparison[1].tolist()}, inverse defect {max_inverse:.9g}; "
          f"norm {norm:.17g}, squared {squared:.17g}")
    if squared >= 1:
        raise ArithmeticError("split return comparison is not contracting")
    return squared


def relocate(mesh, origin, offset, reference, coeff, iv):
    """Propose a nearby point solution using the frozen inverse as a chord step."""
    _, inv, predictor, _, _ = reference
    x = origin + predictor @ np.array(offset, dtype=float)
    for _ in range(16):
        nodes, times, _ = mesh.embed(x, np.zeros_like(x), iv)
        end = support.integrate_proposal(iv.midpoint(nodes), times.mean(axis=0), iv.midpoint(tuple(coeff.T)))
        target = x.reshape(COUNT, 6)[mesh.following].copy()
        target[:, 5] = mesh.phase_levels[mesh.following]
        residual = end[mesh.i[:, None], mesh.select] - target
        step = inv @ residual.ravel()
        x -= step
        if abs(step).max() < 5e-11:
            return x
    raise ArithmeticError("floating recentering did not converge")


def glue(left, right, widths, iv):
    """Check one of the two root enclosures lies in the other's cube on the full face."""
    a, p, ar, ai = left
    b, q, br, bi = right
    half_width = base.enclosure(widths[7])
    delta = iv.add(iv.sub(iv.point(a), iv.point(b)), iv.mul(iv.add(iv.point(p[:, 7]), iv.point(q[:, 7])),
                                                           half_width))
    common = np.array([base.enclosure(x)[1] for x in widths[:7]])
    across = iv.nonneg_dot(iv.ab(iv.sub(iv.point(p[:, :7]), iv.point(q[:, :7]))), common[:, None])[:, 0]
    distance = iv.up(iv.ab(delta) + across)
    lr = iv.up(iv.up(distance + ai) / br).max()
    rl = iv.up(iv.up(distance + bi) / ar).max()
    return float(min(lr, rl))


def angular_inclusion(widths, degrees):
    """Verify a field-angle rectangle and an inscribed spherical cap exactly."""
    inclination, azimuth, cap = tuple(map(Fraction, degrees))
    u0 = Fraction(1, 3)
    pi_upper = Fraction(22, 7)
    x = inclination*pi_upper/360
    y = azimuth*pi_upper/180
    delta = cap*pi_upper/180
    if min(x, y, delta) <= 0 or max(x, y, delta) >= 1:
        raise ValueError("angular checks require small positive angles")
    tangent = x/(1-x*x/2)
    radial = (1+u0*u0)*tangent/(1-u0*tangent)
    ru, rv = widths[6:]
    rect_u = radial + (u0+radial)*y*y/2
    rect_v = (u0+radial)*y
    # For the inverse stereographic map, sqrt(1+u0^2) < 16/15.
    cap_v = delta/(Fraction(9, 5)-delta)
    cap_u = Fraction(16, 15)*cap_v
    if max(rect_u, cap_u) > ru or max(rect_v, cap_v) > rv:
        raise ArithmeticError("the claimed angular region is not enclosed by the chart box")
    print(f"Exact angle inclusions in degrees: inclination +/-{degrees[0]}, azimuth +/-{degrees[1]}, "
          f"spherical cap radius {degrees[2]}")


def run(args):
    """Validate aspect ratios and distinguish the three certificate inequalities."""
    iv = base.load_arithmetic(args.baseline)
    frozen = args.baseline / "inputs" / "frozen"
    with np.load(frozen / "shooting_centers.npz", allow_pickle=False) as archive:
        mesh = Mesh(archive["nodes"], float(archive["tau"]))
    origin = mesh.origin.ravel()
    exe = ROOT.parent / "research" / "section_flow.exe"
    exe.parent.mkdir(exist_ok=True)
    if not args.reuse_kernel:
        subprocess.run(["g++", "-std=c++17", "-O2", "-ffp-contract=off", "-fno-fast-math",
                        "-Wno-return-type", "-I", str(frozen), str(ROOT / "parameter_flow.cpp"),
                        "-o", str(exe)], check=True)
    central_coeff, _, param = support.physical_box(ZERO, ZERO, iv)
    pre = prepare(mesh, exe, origin, central_coeff, param, iv)
    slopes = pre[2].reshape(COUNT, 6, -1)
    print(f"Section coordinates and flight-offset predictor slopes:\n{abs(slopes).max(axis=0)}")
    if args.slabs < 0 or args.balance < 0 or (args.output and len(args.trial) != 1):
        raise ValueError("use nonnegative slab and sweep counts and one trial per output")
    for trial in args.trial:
        exponents = list(map(int, trial.split(",")))
        if len(exponents) == 4:
            exponents = [exponents[0]] * 6 + exponents[1:]
        if len(exponents) != 9 or min(exponents) <= 0 or max(exponents) > 46:
            raise ValueError("trial needs six gain, two field and one state exponent")
        *bits, r = exponents
        widths = tuple(Fraction(2)**-j for j in bits)
        total_width = (*widths[:7], (2*args.slabs+1)*widths[7])
        previous = None
        acceptance = []
        images = []
        source = []
        print(f"Trial {trial}")
        for j in range(-args.slabs, args.slabs + 1):
            offset = (*ZERO[:7], 2*j*widths[7])
            center, _, paramj = support.physical_box(offset, ZERO, iv)
            target = relocate(mesh, origin, offset, pre, center, iv) if j else origin
            proposal = prepare(mesh, exe, target, center, paramj, iv) if j else pre
            print(f"Slab {j}, chart-v center {offset[7]}")
            checked = check_tube(mesh, exe, target, offset, widths, 2.**-r, args.balance, iv, proposal)
            q, inward, radii, image_radius, shift, _, coeff = checked
            root_pass = q < 1 and inward < 1
            if not root_pass:
                print("FAIL: shooting inequalities")
                if not args.diagnose:
                    raise ArithmeticError("shooting fixed point not certified")
            link = 0.
            if j == 0:
                speed, link = mesh.old_branch_match(radii, central_coeff, iv)
                print(f"Frozen orbit chart crossing rate >= {speed:.17g}, inclusion ratio <= {link:.17g}")
            current = target, proposal[2], radii, image_radius
            adjacent = 0. if previous is None else glue(previous, current, widths, iv)
            if previous is not None:
                print(f"Shared-face inclusion ratio <= {adjacent:.17g}")
                if adjacent >= 1 and not args.diagnose:
                    raise ArithmeticError("adjacent parameter slabs did not glue")
            previous = current
            fitted = image_radius if root_pass else radii
            period, segments, start = verify_return(mesh, exe, target, shift, fitted, coeff, widths, proposal[2], iv)
            best = np.inf
            for block in args.blocks:
                return_args = segments, start, block, iv
                for method in args.return_method:
                    try:
                        decay = base.attraction(*return_args)[2] if method == "lyapunov" else split_return(*return_args)
                        best = min(best, decay)
                        if root_pass:
                            print(f"PASS: fixed sections ({method}), block {block}, period {period}, squared norm {decay:.17g}")
                    except (ArithmeticError, np.linalg.LinAlgError, ValueError) as exc:
                        print(f"Return bound {method} unavailable for block {block}: {exc}")
            if best >= 1 and not args.diagnose:
                raise ArithmeticError("transverse attraction not certified")
            images.append(image_radius)
            source.append(radii)
            acceptance.append((*period, q, inward, adjacent, link, best))
        record = np.array(acceptance)
        _, field_box, _ = support.physical_box(ZERO, total_width, iv)
        okay = np.isfinite(record).all() and record[:, 2:].max() < 1
        if okay:
            if args.field_degrees is not None:
                angular_inclusion(total_width, args.field_degrees)
            print(f"PASS: covered {len(record)} slabs, period [{record[:,0].min():.17g},{record[:,1].max():.17g}], "
                  f"max q={record[:,2].max():.17g}, inward={record[:,3].max():.17g}, "
                  f"face={record[:,4].max():.17g}, squared norm={record[:,6].max():.17g}")
            print(f"Simultaneous widths {[str(w) for w in total_width]}, field box {field_box}")
            if args.output:
                args.output.parent.mkdir(parents=True, exist_ok=True)
                np.savez(args.output, widths=np.array(total_width, dtype=float), bounds=record,
                         image_radii=np.array(images), state_radii=np.array(source), field=field_box)
        elif not args.diagnose:
            raise ArithmeticError("the parameter-box bounds or one of the joins did not pass")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, default=ROOT.parent / "research" / "baseline")
    parser.add_argument("--trial", action="append", required=True)
    parser.add_argument("--blocks", type=int, nargs="+", choices=[2,4,8,16,32,64], default=[BLOCK])
    parser.add_argument("--balance", type=int, default=1)
    parser.add_argument("--slabs", type=int, default=0, help="number of additional equal slabs on each side")
    parser.add_argument("--return-method", choices=["lyapunov", "split"], nargs="+", default=["lyapunov"])
    parser.add_argument("--diagnose", action="store_true")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--field-degrees", nargs=3, metavar=("INCLINATION", "AZIMUTH", "CAP"))
    parser.add_argument("--reuse-kernel", action="store_true")
    run(parser.parse_args())
