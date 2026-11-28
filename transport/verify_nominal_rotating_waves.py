"""Verify the fold and an exact positive-heading-gain orbit using rational arithmetic."""

from fractions import Fraction as F


def product(left, right):
    """Multiply the small exact matrices used in the certificates."""
    return [[sum(a * b for a, b in zip(row, col)) for col in zip(*right)] for row in left]


def characteristic(matrix):
    """Return the monic characteristic polynomial via Faddeev–LeVerrier."""
    size = len(matrix)
    coefficients = [F(1)]
    auxiliary = [[F(i == j) for j in range(size)] for i in range(size)]
    for degree in range(1, size + 1):
        auxiliary = product(matrix, auxiliary)
        coefficient = -sum(auxiliary[i][i] for i in range(size)) / degree
        coefficients.append(coefficient)
        for i in range(size):
            auxiliary[i][i] += coefficient
    return coefficients


def equator(ratio, q, level, k1, k2, retained=F(1)):
    """Check a constructed equatorial solution and the closed-form normal polynomial."""
    # Scaling the two velocity perturbations by p_1 and p_2 removes their square roots.
    p1_squared = 1 / (1 + ratio**2)
    p2_squared = ratio**2 * p1_squared
    u, v = 1 / (q * ratio), ratio / q
    width = u + v
    h1, h2 = k1 * (level + u), k2 * (level - v)
    d = retained * (1 - retained * q**2 * (p2_squared / k1 + p1_squared / k2)) / level
    assert min(k1, k2, h1, h2, d, u, v) > 0

    # Check both components of the horizontal stationarity and the scalar residual.
    assert u * q * ratio == v * q / ratio == 1
    residual = 1 - d * level / retained - retained * (1 / (k1 * u) + 1 / (k2 * v)) / width
    residual_w = -d / retained - retained * (1 / (k1 * u**2) - 1 / (k2 * v**2)) / width
    residual_ww = -2 * retained * (1 / (k1 * u**3) + 1 / (k2 * v**3)) / width
    assert residual == 0 and residual_ww < 0

    # The state ordering is (azimuth, n_3, delta e_1/p_1, delta e_2/p_2, delta W).
    vertical_coupling = 2 * retained**2 * q
    normal = [
        [0, q, 0, 0, 0],
        [-q, 0, -k1 * p1_squared, -k2 * p2_squared, 0],
        [ratio, 0, -k1 * u, 0, -q * ratio],
        [-1 / ratio, 0, 0, k2 * v, q / ratio],
        [0, -retained, vertical_coupling * ratio * p1_squared,
         -vertical_coupling * p2_squared / ratio, -d],
    ]
    leading_block = [row[:4] for row in normal[:4]]
    assert characteristic(leading_block)[-1] == -2 * k1 * k2
    coefficient_sum = k1 * u - k2 * v
    coefficient_product = -k1 * k2 / q**2
    transport_moment = (k1 * u**2 - k2 * v**2) / width
    stiffness_difference = (k2 - k1) / width
    a = d + coefficient_sum
    b = coefficient_product + d * coefficient_sum + vertical_coupling * q
    c = d * coefficient_product + vertical_coupling * q * transport_moment
    polynomial = characteristic(normal)
    assert polynomial == [
        1,
        a,
        b + q**2,
        c + a * q**2 - (1 + retained) * stiffness_difference,
        b * q**2 - (1 + retained) * k1 * k2 - d * stiffness_difference,
        c * q**2 - d * k1 * k2,
    ]
    assert polynomial[-1] == 2 * retained * k1 * k2 * residual_w
    return normal, polynomial, residual_w, residual_ww, (h1, h2, d)


def verify_fold(ratio, q):
    """Certify a simple fold, a stable complementary quartic, and its heading derivative."""
    vertical = F(9, 28)
    normal, polynomial, slope, curvature, gains = equator(ratio, q, vertical, F(1), F(1))
    assert gains == (F(261, 28), F(1, 14), F(140, 81))
    assert slope == polynomial[-1] == 0
    a1, a2, a3, a4 = polynomial[1:5]
    minor2 = a1 * a2 - a3
    minor3 = a3 * minor2 - a1**2 * a4
    hurwitz = (a1, minor2, minor3, a4 * minor3)
    assert min(hurwitz) > 0

    # Solve the first four equilibrium variations for a unit heading-rate perturbation.
    u, v = 1 / (q * ratio), ratio / q
    solved = (F(0), 1 / q, q / u, -q / v)
    rates = [row[0] for row in product([row[:4] for row in normal], [[a] for a in solved])]
    assert rates[:4] == [1, 0, -q, -q]
    left_projection = -rates[4]
    assert left_projection == F(49, 54)
    assert left_projection / vertical == F(686, 243)
    print(f"Fold gains (h1, h2, d): {', '.join(map(str, gains))}")
    print(f"Fold curvatures (F_ZZ, F_d): {curvature}, {-vertical}")
    print(f"Stable quartic coefficients: {', '.join(map(str, polynomial[:5]))}")
    print(f"Quartic leading Hurwitz minors: {', '.join(map(str, hurwitz))}")
    print(f"Magnetic shift coefficient (left projection / Z): {left_projection / vertical}")


def verify_fold_family():
    """Check the scalar Hurwitz criterion on exact folds across retained transport fractions."""
    for scale in (F(1), F(1, 2), F(2, 3), F(1, 4)):
        retained = scale**2
        for ratio, scaled_spin in ((F(1, 6), F(2, 3)), (F(1, 3), F(1, 2))):
            q = scaled_spin / scale
            spin_squared = q**2
            difference = 1 / (q * ratio) - ratio / q
            damping = retained**2 * difference * spin_squared**2
            level = retained * (1 - retained * spin_squared) / damping
            _, polynomial, slope, _, gains = equator(ratio, q, level, F(1), F(1), retained)
            assert slope == polynomial[-1] == 0
            if ratio == F(1, 6):
                assert gains == (scale * F(261, 28), scale / 14, scale * F(140, 81))

            # At the fold, the quartic determinants reduce to polynomials of positive scalars.
            retained_squared = retained**2
            spin_term = retained_squared * spin_squared**2
            damping_term = spin_term * difference**2
            a1, a2, a3, a4 = polynomial[1:5]
            minor2 = a1 * a2 - a3
            minor3 = a3 * minor2 - a1**2 * a4
            assert minor2 / difference == (1 + spin_term) * damping_term + (2 * spin_term**2 - 1) / spin_squared
            assert minor3 / difference**2 == (
                spin_squared * retained_squared * (1 + spin_term) * damping_term
                + (2 * retained_squared + retained) * spin_term**2
                + (1 + 2 * retained) * spin_term + 1 + retained - retained_squared
            )
            assert a4 == (retained * spin_squared)**2 * (1 / ratio**2 + ratio**2) - 2 - retained
            assert (min(a1, minor2, minor3, a4 * minor3) > 0) == (a4 > 0) == (ratio == F(1, 6))
    print("Isotropic stiffness fold criterion checked at four exact retained fractions, with stable and unstable quartics.")


def verify_finite_heading_gain(ratio, q):
    """Verify an explicit Lyapunov inequality for the aligned ideal magnetic field."""
    normal, _, slope, _, gains = equator(ratio, q, F(3, 8), F(1), F(1))
    assert gains == (F(75, 8), F(1, 8), F(40, 27)) and slope > 0

    # The heading direction enters the normal flow as b (cos(theta), sin(theta)) C.
    heading_channel = [[F(1)], [F(0)], [-q], [-q], [F(0)]]
    heading_bound = F(1, 5)
    # Integer numerator of a proposed storage matrix, verified below without floating point.
    numerator = (
        (877518, -248539, 35912, 59052, 169272),
        (-248539, 1056691, -115971, -58518, -112147),
        (35912, -115971, 12893, 7008, 14107),
        (59052, -58518, 7008, 6880, 17794),
        (169272, -112147, 14107, 17794, 49977),
    )
    size = len(numerator)
    storage = [[F(value, 100_000) for value in row] for row in numerator]
    assert storage == [list(row) for row in zip(*storage)]
    feedback = [row[0] for row in product(storage, heading_channel)]
    storage_normal = product(storage, normal)
    dissipation = [
        [
            -storage_normal[i][j] - storage_normal[j][i]
            - (i == j and i < 2) - heading_bound**2 * feedback[i] * feedback[j]
            for j in range(size)
        ]
        for i in range(size)
    ]
    # Apply Sylvester's criterion to positively shifted storage and dissipation matrices.
    for matrix, margin in ((storage, F(1, 2500)), (dissipation, F(1, 1500))):
        for n in range(1, size + 1):
            leading = [[matrix[i][j] - margin * (i == j) for j in range(n)] for i in range(n)]
            determinant = (-1)**n * characteristic(leading)[-1]
            assert determinant > 0
    print(f"Exact aligned-field orbit gains (h1, h2, d): {', '.join(map(str, gains))}")
    print(f"Verified heading range: 0 < lambda <= {heading_bound}, with period 3*pi")
    print("Strict rational matrix margins: storage > I/2500, dissipation > I/1500")


def verify_yaw_mismatch():
    """Certify the near-vertical-field limiting rotations for every positive yaw mismatch."""
    p = [[F(2, 3)], [F(1, 3)]]
    z = F(2, 3)
    velocity = [[-F(1)], [F(1, 18)]]
    stiffness = [[F(1), F(0)], [F(0), F(36)]]
    quarter_turn = [[F(0), -F(1)], [F(1), F(0)]]
    gradient = [[-F(3, 5), -F(24, 5)]]
    projected_velocity = product(stiffness, velocity)
    jp = product(quarter_turn, p)
    heading = product(gradient, p)[0][0]
    assert sum(row[0]**2 for row in p) + z**2 == 1 and heading == -2
    assert all(z * projected_velocity[i][0] + heading * jp[i][0] == 0 for i in range(2))

    # Each coefficient is at most quadratic in sigma because only the two lower rows vary.
    # Five distinct rational values also establish the identities for both Hurwitz minors.
    for mismatch in (F(0), F(1, 4), F(1, 2), F(3, 4), F(1)):
        damping = [F(5, 9) * mismatch, 30 * mismatch]
        yaw = [[F(0), -(6 - 5 * mismatch)], [(1 + 5 * mismatch) / 6, F(0)]]
        yaw_velocity = product(yaw, velocity)
        assert all(-p[i][0] - damping[i] * velocity[i][0] + heading * yaw_velocity[i][0] == 0 for i in range(2))
        upper_left = [
            [heading * quarter_turn[i][j] - projected_velocity[i][0] * p[j][0] / z + jp[i][0] * gradient[0][j]
             for j in range(2)]
            for i in range(2)
        ]
        normal = [upper_left[i] + [z * gain for gain in stiffness[i]] for i in range(2)]
        normal += [
            [yaw_velocity[i][0] * gradient[0][j] - (i == j) for j in range(2)]
            + [heading * yaw[i][j] - damping[i] * (i == j) for j in range(2)]
            for i in range(2)
        ]
        a1, a2, a3, a4 = characteristic(normal)[1:]
        assert a1 == 3 + F(275, 9) * mismatch
        assert a2 == F(67, 3) + F(112, 9) * mismatch
        assert a3 == F(46, 3) + F(5206, 9) * mismatch - 100 * mismatch**2
        assert a4 == F(20, 3) * mismatch * (43 - 20 * mismatch)
        minor2 = a1 * a2 - a3
        assert minor2 == F(155, 3) + F(3815, 27) * mismatch + F(38900, 81) * mismatch**2
        minor3 = a3 * minor2 - a1**2 * a4
        coefficients = (F(7130, 9), F(2387300, 81), F(7915390, 243), F(14920400, 729), F(18580000, 243))
        assert minor3 == sum(coefficient * mismatch**i for i, coefficient in enumerate(coefficients))
    print("Yaw-mismatch quartic and Hurwitz polynomial identities verified for the full 0 < sigma <= 1 interval.")


def main():
    """Run the analytic witnesses and check the general polynomial across both spin signs."""
    ratio, q = F(1, 6), F(2, 3)
    verify_fold(ratio, q)
    verify_fold_family()
    verify_finite_heading_gain(ratio, q)
    verify_yaw_mismatch()
    for t, k1, k2 in ((F(1, 6), F(1), F(1, 2)), (F(1, 5), F(1), F(2)), (F(1, 4), F(2), F(1))):
        for retained in (F(1), F(1, 3), F(3, 4)):
            for sign in (-1, 1):
                equator(sign * t, sign * F(1, 2), F(3, 4), k1, k2, retained)
    print("General polynomial identity checked at 18 additional exact rational equilibria.")
    print("PASS: exact nominal folds and magnetic sensitivity, finite-gain stability, and yaw mismatch")


if __name__ == "__main__":
    main()
