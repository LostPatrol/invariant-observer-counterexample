"""Cross-check the new rate and shifted-storage formulas with exact fractions."""

from fractions import Fraction as F
from itertools import permutations, product


def dot(x, y):
    """Return the exact Euclidean pairing."""
    return sum(a * b for a, b in zip(x, y, strict=True))


def cross(x, y):
    """Evaluate the cross product without a floating-point normalization."""
    return tuple(x[(i + 1) % 3] * y[(i + 2) % 3] - x[(i + 2) % 3] * y[(i + 1) % 3]
                 for i in range(3))


def add(*vectors):
    """Add vectors componentwise as exact fractions."""
    return tuple(sum(row) for row in zip(*vectors, strict=True))


def scale(s, v):
    """Scale every component of a vector."""
    return tuple(s * x for x in v)


def determinant(matrix):
    """Use the signed permutation expansion on a small rational matrix."""
    n = len(matrix)
    value = F(0)
    for order in permutations(range(n)):
        inversions = sum(order[i] > order[j] for j in range(n) for i in range(j))
        term = F((-1)**inversions)
        for i, j in enumerate(order):
            term *= matrix[i][j]
        value += term
    return value


def check_held_rate():
    """Compare the determinant and Hurwitz identities at unequal positive damping gains."""
    cases = 0
    for k, h, a, b, c in product(((F(1), F(9)), (F(4, 9), F(36, 25))),
                                 ((F(1), F(1)), (F(1, 3), F(17, 5))),
                                 (F(1), F(3, 2)), (F(1), F(2, 3)), (F(0), F(2), F(-5, 3))):
        k1, k2 = k
        h1, h2 = h
        x = c * c
        hh, mu, sk = h1 + h2, h1 * h2, k1 + k2
        uk, vk = h1 * k2 + h2 * k1, h1 * k1 + h2 * k2
        p0 = (k1 - b * x) * (k2 - a * x) + mu * x
        a1, a2, a3 = hh, mu + sk + (1 + a * b) * x, uk + hh * x
        normal = ((0, -c, k1, 0), (c, 0, 0, k2), (-1, 0, -h1, -c * a), (0, -1, c * b, -h2))
        # Two degree-four polynomials that agree at five points coincide.
        for s in map(F, range(-2, 3)):
            matrix = [[(s if i == j else 0) - normal[i][j] for j in range(4)] for i in range(4)]
            assert determinant(matrix) == s**4 + a1 * s**3 + a2 * s**2 + a3 * s + p0
        delta2 = a1 * a2 - a3
        delta3 = a3 * delta2 - a1**2 * p0
        assert delta2 == hh * mu + vk + hh * a * b * x > 0
        assert delta3 == hh * mu * uk + mu * (k1 - k2)**2 + hh * x * (
            vk + a * b * uk + hh * (a * k1 + b * k2)) > 0
        cases += 1
    print(f"Held-rate determinant and two positive Hurwitz identities: {cases} exact cases.")


def check_storage():
    """Differentiate the physical storage independently for varied transport fractions and rates."""
    beta, d = F(1, 2), F(7, 5)
    k, gain = (F(1), F(36, 25)), (F(3, 2), F(2))
    ex, ey = F(3, 7), F(-1, 5)
    p, z = (F(2, 3), F(1, 3)), F(2, 3)
    normal = (*p, z)
    q = 1 - z
    toward = (-p[0], -p[1], q)
    ke = (k[0] * ex, k[1] * ey)
    omega_h = (-ke[1], ke[0], F(0))
    cases = 0
    for tau, sigma, c, vel_z in product((F(0), F(3, 5), F(1)), (F(0), F(2, 7), F(1)),
                                       (F(-2, 3), F(1)), (F(-3, 5), F(6, 5))):
        vel = (ex, ey, vel_z)
        delta = add(vel, scale(-1 / d, toward))
        he = (-(1 - sigma) * ey * F(6, 5) - sigma * ey,
              (1 - sigma) * ex * F(5, 6) + sigma * ex)
        actual_d_vel = add(scale(tau, cross(omega_h, vel)), (c * he[0], c * he[1], 0),
                           toward, (-gain[0] * ex, -gain[1] * ey, -d * vel_z))
        d_n = cross((omega_h[0], omega_h[1], c), normal)
        observed = dot(delta, add(actual_d_vel, scale(1 / d, d_n))) - beta * d_n[2]
        ell = (1 - tau) / d
        mixed = tuple((beta * d * k[i] - gain[i] + d + k[i] / d - ell * q * k[i]) * vel[i]
                      + c * (he[i] - (-ey, ex)[i]) for i in range(2))
        predicted = -d * dot(delta, delta) - beta * d * dot((ex, ey), ke) + dot(
            delta, (*mixed, -ell * dot(p, ke)))
        assert observed == predicted
        cases += 1
    print(f"Shifted-storage derivative identity: {cases} exact cases.")

    # At each corner the stated congruence of 4 beta d^2 K - M^T M is positive.
    for sign in (-1, 1):
        m = ((F(1), F(sign, 6)), (F(sign, 6), F(29, 30)))
        gap = [[2 * (i == j) - dot(m[i], m[j]) for j in range(2)] for i in range(2)]
        assert gap[0][0] > 0 and determinant(gap) > 0
    assert all(h - 2 * k_i < 0 for h, k_i in zip(gain, k, strict=True))
    print("Exact anisotropic single-correction certificate: both corner matrices pass and the earlier test fails.")


if __name__ == "__main__":
    check_held_rate()
    check_storage()
