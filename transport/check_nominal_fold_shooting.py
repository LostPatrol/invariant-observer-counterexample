"""Numerically cross-check the ideal-field fold derivative with a phase return map."""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar, root

# Exact fold data and the ideal field of the original interval certificate.
H1, H2 = 261 / 28, 1 / 14
FOLD_LEVEL, FOLD_DAMPING = 9 / 28, 140 / 81
FIELD_H, FIELD_Z = np.array([3 / 5, 0.0]), -4 / 5
# Positive 90-degree rotation in the horizontal plane.
J = np.array([[0.0, -1.0], [1.0, 0.0]])


def phase_field(phase, state, damping, heading_gain):
    """Evaluate the unmodified observer per unit of the increasing spin phase."""
    phi, z, e1, e2, vertical = state
    axis = np.array([np.cos(phi), np.sin(phi)])
    p = np.sqrt(1 - z**2) * axis
    e = np.array([e1, e2])
    magnetic_h = FIELD_Z * p + np.linalg.norm(FIELD_H) * (
        np.cos(phase) * (J @ axis) + z * np.sin(phase) * axis
    )
    heading = -heading_gain * (J @ FIELD_H) @ magnetic_h
    phase_rate = (J @ p) @ e / (1 - z**2)
    physical_rate = np.r_[
        heading + z * phase_rate,
        -p @ e,
        (vertical - np.array([H1, H2])) * e - p + heading * (J @ e),
        1 - z - damping * vertical - e @ e,
    ]
    return physical_rate / phase_rate


def periodic_damping(vertical, heading_gain):
    """Shoot for a periodic solution at a fixed section value of vertical error."""
    u, v = H1 - vertical, vertical - H2
    p = np.sqrt([u / (u + v), v / (u + v)])
    e = (J @ p) / np.sqrt(u * v)
    damping = (1 - e @ e) / vertical
    initial_guess = np.r_[np.arctan2(p[1], p[0]), 0.0, e, damping]

    def displacement(unknown):
        """Integrate through one full phase turn and return the shooting residual."""
        initial = np.r_[unknown[:4], vertical]
        solution = solve_ivp(
            phase_field, (0, 2 * np.pi), initial, args=(unknown[4], heading_gain),
            method="DOP853", rtol=2e-12, atol=2e-14,
        )
        assert solution.success
        return solution.y[:, -1] - initial

    solution = root(displacement, initial_guess, tol=1e-10)
    residual = np.linalg.norm(displacement(solution.x), np.inf)
    assert residual < 1e-10
    return solution.x[-1], residual


def locate_fold(heading_gain):
    """Find the local maximum damping on the section-parametrized branch."""
    search_radius = 0.004
    result = minimize_scalar(
        lambda vertical: -periodic_damping(vertical, heading_gain)[0],
        bounds=(FOLD_LEVEL - search_radius, FOLD_LEVEL + search_radius),
        method="bounded", options={"xatol": 2e-9},
    )
    assert result.success and abs(result.x - FOLD_LEVEL) < 0.9 * search_radius
    damping, residual = periodic_damping(result.x, heading_gain)
    print(f"lambda {heading_gain:+.5f}  Z {result.x:.10f}  d {damping:.11f}  residual {residual:.2e}")
    return damping


def main():
    """Check second-order difference convergence against the exact magnetic slope."""
    assert abs(locate_fold(0.0) - FOLD_DAMPING) < 1e-11
    expected = 2744 / (2025 * np.sqrt(37))
    previous = None
    for step in (0.001, 0.0005, 0.00025):
        derivative = (locate_fold(step) - locate_fold(-step)) / (2 * step)
        error = abs(derivative - expected)
        print(f"step {step:.5f}  centered slope {derivative:.9f}  analytic {expected:.9f}  error {error:.2e}")
        if previous is not None:
            assert error < 0.3 * abs(previous - expected)
            richardson = (4 * derivative - previous) / 3
        previous = derivative
    assert error < 5e-6 and abs(richardson - expected) < 2e-7
    print(f"Richardson slope {richardson:.9f}  error {abs(richardson - expected):.2e}")
    print("PASS: numerical return-map cross-check of the analytic fold sensitivity")


if __name__ == "__main__":
    main()
