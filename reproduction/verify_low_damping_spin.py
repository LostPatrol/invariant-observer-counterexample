"""Certify the transverse Floquet spectrum of the less anisotropic exact spin."""

import argparse
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import subprocess

import numpy as np
from scipy.integrate import solve_ivp

from verify_parameter_box import enclosure, load_arithmetic
from verify_section_continuation import batched_product

# The global enclosure uses lambda = CENTER + HALF*xi, |xi| <= 1.
ROOT = Path(__file__).resolve().parent
CENTER = HALF = F(1, 8)
FLIGHTS = 128
TIME_ORDER = 32
TERMS = 23
SIZE = 5
TRANSITION = (F(6, 25), F(49, 200))
BRACKET = (F("0.244004"), F("0.244005"))


def characteristic(a):
    """Compute the exact monic characteristic polynomial by trace recurrence."""
    auxiliary = [[F(i == j) for j in range(SIZE)] for i in range(SIZE)]
    polynomial = [F(1)]
    for k in range(1, SIZE+1):
        auxiliary = [[sum(x*y for x, y in zip(row, col, strict=True))
                      for col in zip(*auxiliary)] for row in a]
        coefficient = -sum(auxiliary[i][i] for i in range(SIZE))/k
        polynomial.append(coefficient)
        for i in range(SIZE):
            auxiliary[i][i] += coefficient
    return polynomial


def exact_orbit():
    """Derive the candidate's stationarity identities and zero-gain Routh column."""
    ratio, spin, height = F(2, 15), F(1, 2), F(5, 6)
    u, v = 1/(spin*ratio), ratio/spin
    p1sq, p2sq = 1/(1+ratio**2), ratio**2/(1+ratio**2)
    h1, h2, d = height+u, height-v, (1-spin**2)/height
    assert (h1, h2, d, u, v) == (F(95, 6), F(17, 30), F(9, 10), F(15), F(4, 15))
    # These equations are the two horizontal and one vertical stationarity conditions.
    assert (h1-height)*spin*ratio == (height-h2)*spin/ratio == 1
    assert d*height + spin**2*(p1sq+p2sq) == 1
    normal = [[0, spin, 0, 0, 0],
              [-spin, 0, -p1sq, -p2sq, 0],
              [ratio, 0, -u, 0, -spin*ratio],
              [-1/ratio, 0, 0, v, spin/ratio],
              [0, -1, 2*spin*ratio*p1sq, -2*spin*p2sq/ratio, -d]]
    a = [[F(x) for x in row] for row in normal]
    b = [F(1), F(0), -spin, -spin, F(0)]
    polynomial = characteristic(a)
    assert polynomial[1:] == [F(469, 30), F(1001, 100), F(307, 40), F(11, 25), F(1, 24)]
    prior, row = polynomial[::2]+[F(0)], polynomial[1::2]+[F(0)]
    pivots = [prior[0], row[0]]
    for _ in range(SIZE-1):
        prior, row = row, [prior[j+1]-prior[0]*row[j+1]/row[0] for j in range(3)] + [F(0)]
        pivots.append(row[0])
    assert min(pivots) > 0 and h1/h2 == F(475, 17)
    # The phase-free model admits the constant unit direction -e_1.
    frozen = [[row[0]-b[i]/5,*row[1:]] for i,row in enumerate(a)]
    assert characteristic(frozen)[-1] == F(-2,15)
    slope = (F(-2,15)-polynomial[-1])*5
    assert slope == F(-7,8) and -polynomial[-1]/slope == F(1,21)
    print(f"Stationarity: gains {(str(h1),str(h2),str(d))}, damping ratio {h1/h2}, least period 4*pi")
    print(f"Zero-heading polynomial {[str(x) for x in polynomial]}")
    print(f"Positive exact Routh column {[str(x) for x in pivots]}")
    print("Free unit direction -e_1: characteristic constant 1/24 - 7*lambda/8, unstable for lambda > 1/21")
    return a, b


def alt_sum_bounds(terms):
    """Bound an alternating series with decreasing unsigned terms."""
    value = sum(terms[:-1], F(0))
    neighbor = value + terms[-1]
    return min(value, neighbor), max(value, neighbor)


def constants(a, b):
    """Produce rational phase intervals and time/parameter Cauchy bounds."""
    def atan_inverse(k):
        """Use two adjacent alternating arctangent partial sums."""
        return alt_sum_bounds([F((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(31)])

    p, q = atan_inverse(5), atan_inverse(239)
    pi = 16*p[0]-4*q[1], 16*p[1]-4*q[0]
    assert F(3) < pi[0] < pi[1] < F(22, 7)
    step = tuple(2*x/FLIGHTS for x in pi)
    # Use cosine decreasing and sine increasing in the whole small positive interval.
    trig = lambda x, odd: alt_sum_bounds([(-1)**k*x**(2*k+odd)/factorial(2*k+odd) for k in range(12)])
    cos_step = trig(step[1], 0)[0], trig(step[0], 0)[1]
    sin_step = trig(step[0], 1)[0], trig(step[1], 1)[1]
    assert max(sum(map(abs, row)) for row in a) < 16 and max(map(abs,b)) == 1
    # On |time| <= 4 and |xi| <= 8, each harmonic has modulus below 5/4.
    assert 4*2*F(22, 7)/FLIGHTS < F(1, 5)
    growth_bound = 4*(F(13)/FLIGHTS)*(16+(CENTER+8*HALF)*F(5, 2))
    assert 4*pi[1] < 13 and growth_bound < 8
    time_tail = F(3**8, 4**(TIME_ORDER+1))/(1-F(1, 4))
    param_tail = F(4, 3)*F(3**8, 8**TERMS)/(1-F(1, 8))
    return tuple(4*x/FLIGHTS for x in pi), step, cos_step, sin_step, time_tail+param_tail


def polynomial_flow(executable, source, a, b):
    """Run the binary64 interval kernel with rationally enclosed inputs."""
    subprocess.run(["g++", "-std=c++17", "-O2", "-ffp-contract=off", "-fno-fast-math", "-Wno-return-type",
                    "-I", str(source), str(ROOT/"low_damping_flow.cpp"), "-o", str(executable)], check=True)
    clock, frequency, cosine, sine, tail = constants(a, b)
    boxes = [*(enclosure(x) for row in a for x in row), *(enclosure(x) for x in b),
             enclosure(CENTER), enclosure(HALF),
             *(tuple(enclosure(y)[i] for i, y in enumerate(x)) for x in (clock,frequency,cosine,sine))]
    values = [x for bounds in boxes for x in bounds] + [enclosure(tail)[1]]
    words = " ".join(str(np.float64(x).view(np.uint64)) for x in values)
    result = subprocess.run([str(executable)], input=words, text=True, capture_output=True, check=True)
    header, coefficients, error = result.stdout.splitlines()
    assert tuple(map(int, header.split())) == (FLIGHTS, TIME_ORDER, TERMS)
    coeff = np.fromstring(coefficients, sep=" ", dtype=np.uint64).view(np.float64)
    coeff = coeff.reshape(TERMS,SIZE,SIZE,2)
    residual = np.fromstring(error, sep=" ", dtype=np.uint64).view(np.float64).reshape(SIZE,SIZE)
    assert np.isfinite(coeff).all() and np.isfinite(residual).all()
    assert np.all(coeff[...,0] <= coeff[...,1]) and np.all(residual >= 0)
    widest = np.nextafter(coeff[...,1]-coeff[...,0], np.inf).max()
    assert F(residual.max()) < F("7.248e-9") and F(widest) < F("4.038e-8")
    print(f"One signed polynomial over lambda in [0,1/4]: {FLIGHTS} steps, degrees "
          f"{TIME_ORDER} in time and {TERMS-1} in the parameter")
    print(f"Local analytic tail <= {float(enclosure(tail)[1]):.17g}; largest propagated tail entry "
          f"{residual.max():.17g}; largest coefficient interval width "
          f"{widest:.17g}")
    return tuple(np.moveaxis(coeff,-1,0)), residual


def horner(coeff, x, iv):
    """Evaluate an interval-coefficient matrix polynomial on an interval."""
    value = coeff[0][-1], coeff[1][-1]
    for lo, hi in zip(coeff[0][-2::-1], coeff[1][-2::-1], strict=True):
        value = iv.add(iv.mul(value, x), (lo, hi))
    return value


def complex_product(a, b, iv, multiply):
    """Multiply two complex interval matrices with the specified real product."""
    return (iv.sub(multiply(a[0], b[0], iv), multiply(a[1], b[1], iv)),
            iv.add(multiply(a[0], b[1], iv), multiply(a[1], b[0], iv)))


def complex_abs(a, iv):
    """Upper-bound complex moduli with a verified square or the one-norm."""
    real, imag = map(iv.ab,a)
    power = iv.up(iv.up(real*real)+iv.up(imag*imag))
    attempt = iv.up(np.sqrt(power))
    return np.where(iv.dn(attempt*attempt) >= power, attempt, iv.up(real+imag))


def point_modulus(z, iv):
    """Compute outward modulus endpoints of exact binary64 complex centers."""
    x, y = iv.point(z.real), iv.point(z.imag)
    sq = iv.add(iv.mul(x,x),iv.mul(y,y))
    upper = complex_abs((x,y), iv)
    candidate = iv.dn(np.sqrt(np.maximum(sq[0],0)))
    lower = np.where(iv.up(candidate*candidate) <= sq[0], candidate, np.maximum(abs(z.real),abs(z.imag)))
    return np.maximum(lower, 0), upper


def similarity(coeff, left, right, iv):
    """Change basis on each signed polynomial coefficient before interval evaluation."""
    shape = coeff[0].shape
    point_stack = lambda matrix: (iv.point(np.broadcast_to(matrix.real,shape)),
                                  iv.point(np.broadcast_to(matrix.imag,shape)))
    zero = iv.point(np.zeros(shape))
    product = complex_product(point_stack(left), (coeff, zero), iv, batched_product)
    return complex_product(product, point_stack(right), iv, batched_product)


def disk_gaps(centers, radius, i, iv):
    """Bound the gaps between one disk and every other disk."""
    real = iv.sub(iv.point(centers[i].real),iv.point(centers.real))
    imag = iv.sub(iv.point(centers[i].imag),iv.point(centers.imag))
    separation = np.maximum(np.maximum(real[0],-real[1]),np.maximum(imag[0],-imag[1]))
    return iv.dn(separation-iv.up(radius[i]+radius))


def separate_pair(centers, radius, mod_hi, iv):
    """Identify two simple conjugate disks with the remaining spectrum below one half."""
    i, mate = int(centers.imag.argmax()), int(centers.imag.argmin())
    keep = np.arange(SIZE) != i
    rest = keep & (np.arange(SIZE) != mate)
    gap = disk_gaps(centers,radius,i,iv)[keep].min()
    if (gap <= 0 or min(disk_gaps(centers,radius,mate,iv)[np.arange(SIZE) != mate]) <= 0
            or iv.dn(centers[i].imag-radius[i]) <= .5 or iv.up(centers[mate].imag+radius[mate]) >= -.5
            or iv.up(mod_hi[rest]+radius[rest]).max() >= .5):
        return None
    return i, mate, keep, gap


def pair_slope(centers, radius, mod_hi, pair, xi, derivative, flow_tail, inverse_factor, iv):
    """Bound the radial slope of a simple isolated pair by block elimination."""
    if pair is None:
        return -np.inf
    i, _, keep, gap = pair

    # The uniform error holds on the complex xi disk, so Cauchy also bounds its derivative.
    distance = iv.dn(1-iv.ab(xi))
    if distance <= 0:
        return -np.inf
    scale = enclosure(1/HALF)
    envelope = iv.up(iv.up(flow_tail*scale[1])/distance)
    h_deriv = tuple(iv.add(iv.mul(scale,part),(-envelope,envelope)) for part in derivative)
    inv_error = iv.up(iv.rowsum_up(complex_abs(h_deriv,iv)).max()*inverse_factor)
    t_deriv = tuple(iv.add(part,(-inv_error,inv_error)) for part in h_deriv)
    mags = complex_abs(t_deriv,iv)
    a_prime, b_prime = mags[i,i], iv.rowsum_up(mags[i,keep][None,:])[0]
    c_prime = mags[keep,i].max()
    d_prime = iv.rowsum_up(mags[np.ix_(keep,keep)]).max()
    b, c = radius[i], radius[keep].max()
    inverse = iv.up(1/gap)

    def product(*factors):
        """Multiply nonnegative scalar bounds with upward rounding."""
        total = 1.
        for factor in factors:
            total = iv.up(total*factor)
        return total

    e = product(b,inverse,inverse,c)
    if e >= 1:
        return -np.inf
    rhs = iv.rowsum_up(np.array([[product(b_prime,inverse,c), product(b,inverse,c_prime),
                                 product(b,inverse,inverse,d_prime,c), product(a_prime,e)]]))[0]
    eig_deriv_error = iv.up(rhs/iv.dn(1-e))
    diag_real, diag_imag = [iv.get(part,(i,i)) for part in t_deriv]
    central = iv.add(iv.mul(iv.point(centers[i].real),diag_real),
                     iv.mul(iv.point(centers[i].imag),diag_imag))[0]
    variation = iv.up(product(radius[i],a_prime)+product(iv.up(mod_hi[i]+radius[i]),eig_deriv_error))
    return float(iv.dn(2*iv.dn(central-variation)))


def disk_enclosure(coeff, error, lower, upper, iv, *, slope=False, unstable_pair=False):
    """Bound the Gershgorin disks of an exact similarity on a heading interval."""
    mid = (lower+upper)/2
    x0 = enclosure((mid-CENTER)/HALF)
    width = enclosure((upper-lower)/(2*HALF))[1]
    xi = enclosure((lower-CENTER)/HALF)[0], enclosure((upper-CENTER)/HALF)[1]
    matrix = iv.midpoint(horner(coeff, x0, iv))
    centers, z = np.linalg.eig(matrix)
    l = np.linalg.inv(z)
    l_box, z_box = (iv.point(l.real),iv.point(l.imag)), (iv.point(z.real),iv.point(z.imag))
    prod = complex_product(l_box, z_box, iv, lambda x,y,ar: ar.mm_mr(x,y))
    defect = iv.rowsum_up(complex_abs((iv.sub(prod[0],iv.point(np.eye(SIZE))),prod[1]),iv)).max()
    if not defect < 1:
        raise ArithmeticError("the proposed eigenbasis inverse is singular")
    dressed = similarity(coeff, l, z, iv)
    exact_center = tuple(horner(entry, x0, iv) for entry in dressed)
    d = np.arange(1,TERMS)[:,None,None]
    derivative = tuple(horner(iv.mul(iv.point(d),(p[0][1:],p[1][1:])), xi, iv) for p in dressed)
    paired_variation = iv.up(width*complex_abs(derivative,iv))
    flow_tail = iv.nonneg_dot(iv.nonneg_dot(complex_abs(l_box,iv),error),complex_abs(z_box,iv))
    variation = iv.up(paired_variation+flow_tail)
    norm_bound = iv.rowsum_up(iv.up(complex_abs(exact_center,iv)+variation)).max()
    inverse_factor = iv.div(iv.point(defect),iv.sub(iv.point(1),iv.point(defect)))[1]
    inverse_error = iv.up(norm_bound*inverse_factor)
    shift = (iv.sub(exact_center[0],iv.point(np.diag(centers.real))),
             iv.sub(exact_center[1],iv.point(np.diag(centers.imag))))
    radius = iv.up(iv.rowsum_up(iv.up(complex_abs(shift,iv)+variation)) + inverse_error)
    mod_lo, mod_hi = point_modulus(centers,iv)
    top = float(iv.up(mod_hi+radius).max())
    bottom = 0.
    for i in range(SIZE):
        if np.all(disk_gaps(centers,radius,i,iv)[np.arange(SIZE) != i] > 0):
            bottom = max(bottom,float(iv.dn(mod_lo[i]-radius[i])))
    pair = separate_pair(centers,radius,mod_hi,iv) if slope or unstable_pair else None
    if unstable_pair:
        bottom = 0. if pair is None else min(float(iv.dn(mod_lo[i]-radius[i])) for i in pair[:2])
    radial = pair_slope(centers,radius,mod_hi,pair,xi,derivative,flow_tail,inverse_factor,iv) if slope else None
    return bottom, top, radial


def cover(coeff, error, lower, upper, iv, criterion):
    """Use exact dyadic bisection for spectral inclusions of one global polynomial."""
    todo = [(lower,upper,0)]
    accepted = []
    while todo:
        a,b,depth = todo.pop()
        lo, hi, radial = disk_enclosure(coeff,error,a,b,iv,slope=criterion == "crossing",
                                       unstable_pair=criterion == "instability")
        if ((criterion == "attraction" and hi < 1) or (criterion == "instability" and lo > 1)
                or (criterion == "crossing" and radial > 0)):
            accepted.append((a,b,lo,hi) if radial is None else (a,b,lo,hi,radial))
            continue
        if depth >= 17:
            raise ArithmeticError(f"{criterion} unresolved on [{a},{b}], modulus [{lo},{hi}], slope {radial}")
        mid = (a+b)/2
        todo.extend([(mid,b,depth+1),(a,mid,depth+1)])
    index = {"attraction":3,"instability":2,"crossing":4}[criterion]
    extreme = max if criterion == "attraction" else min
    quantity = {"attraction":"upper modulus","instability":"lower modulus","crossing":"lower slope of squared modulus"}
    print(f"PASS: {criterion} on [{lower},{upper}], {len(accepted)} inclusions, "
          f"worst {quantity[criterion]} bound {extreme(row[index] for row in accepted):.17g}")
    for row in accepted:
        print(f"  exact cell [{row[0]},{row[1]}], {quantity[criterion]} {row[index]:.17g}")
    return accepted


def float_diagnostic(a, b, heading):
    """Independently estimate the point multiplier with ordinary floating integration."""
    a, b, heading = np.asarray(a,dtype=float), np.asarray(b,dtype=float), float(heading)

    def ode(t, vector):
        """Apply the normal variational matrix at the exact spin's phase."""
        row = [np.cos(t/2), -np.sin(t/2), 0, 0, 0]
        return ((a+heading*np.outer(b,row)) @ vector.reshape(SIZE,SIZE)).ravel()

    result = solve_ivp(ode,(0,4*np.pi),np.eye(SIZE).ravel(),method="DOP853",rtol=4e-13,atol=1e-15)
    assert result.success
    return float(abs(np.linalg.eigvals(result.y[:,-1].reshape(SIZE,SIZE))).max())


def verify(args):
    """Check the exact spin, its interval return, and both spectral regimes."""
    if not __debug__:
        raise ValueError("run the verifier with Python assertions enabled")
    iv = load_arithmetic(args.baseline)
    a,b = exact_orbit()
    print(f"Floating diagnostic at lambda=1/5: {float_diagnostic(a,b,F(1,5)):.12g}")
    scratch = ROOT.parent/"research"
    scratch.mkdir(exist_ok=True)
    coefficients,error = polynomial_flow(scratch/"low_damping_flow.exe", args.baseline/"inputs"/"frozen",a,b)
    point = disk_enclosure(coefficients,error,F(1,5),F(1,5),iv)[:2]
    print(f"At lambda=1/5, directed enclosure of spectral radius [{point[0]:.17g},{point[1]:.17g}]")
    assert F("0.90628729") < F(point[0]) <= F(point[1]) < F("0.90628757")
    stable = cover(coefficients,error,F(0),TRANSITION[0],iv,"attraction")
    unstable = cover(coefficients,error,TRANSITION[1],F(1,4),iv,"instability")
    crossing = cover(coefficients,error,*TRANSITION,iv,"crossing")
    assert F(max(row[3] for row in stable)) < F("0.999136")
    assert F(min(row[2] for row in unstable)) > F("1.000896")
    assert F(min(row[4] for row in crossing)) > F("4.25")
    left, right = [disk_enclosure(coefficients,error,x,x,iv)[:2] for x in BRACKET]
    assert F(left[1]) < F("0.99999982") < 1 < F("1.00000183") < F(right[0])
    print("PASS: one simple conjugate crossing at 0.244004 < lambda_* < 0.244005")
    print(f"Crossing bracket modulus endpoints: left {left}, right {right}")
    if args.output:
        np.savez(args.output, coefficients=np.stack(coefficients,axis=-1), remainder=error, point=point,
                 stable=np.array(stable,dtype=float), unstable=np.array(unstable,dtype=float),
                 crossing=np.array(crossing,dtype=float), bracket=(*map(float,BRACKET),left[1],right[0]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline",type=Path,default=ROOT.parent/"research"/"baseline")
    parser.add_argument("--output",type=Path)
    verify(parser.parse_args())
