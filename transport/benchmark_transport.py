"""Check the yaw-transport analysis and exercise the observer on moving sensor trajectories."""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.spatial.transform import Rotation

# Gravity-down axis, horizontal quarter-turn, and gravity in SI units.
VERTICAL = np.array([0.0, 0.0, 1.0])
TURN = np.array([[0.0, -1.0], [1.0, 0.0]])
GRAVITY = 9.81

# Single-direction and balanced multi-direction heading references.
SINGLE_REFERENCE = np.array([[0.6, 0.0, -0.8]])
BALANCED_REFERENCES = np.array([[1.0, 0.0, 0.35], [0.0, 1.0, -0.2]])
METHODS = ("matched", "horizontal only", "complete cancellation")


@dataclass
class Gains:
    """Constant observer gains and their precomputed horizontal matrices."""

    stiffness: np.ndarray
    drag: np.ndarray
    vertical_drag: float

    def __post_init__(self):
        """Construct coordinates with unit kinetic-energy metric."""
        eigenvalues, basis = np.linalg.eigh(self.stiffness)
        self.root = (basis * np.sqrt(eigenvalues)) @ basis.T
        self.root_inverse = np.linalg.inv(self.root)
        self.scaled_drag = self.root @ self.drag @ self.root_inverse
        self.transport = self.root_inverse @ TURN @ self.root
        self.drag3 = np.zeros((3, 3))
        self.drag3[:2, :2] = self.drag
        self.drag3[2, 2] = self.vertical_drag


def observer_rates(rotation, estimate, velocity, gyro, accel, yaw, gains, method):
    """Evaluate the body-frame observer using only estimates and sensor samples."""
    measured_error = rotation @ (estimate - velocity) / GRAVITY
    horizontal_rate = np.r_[TURN @ gains.stiffness @ measured_error[:2], 0.0]
    correction = horizontal_rate + yaw * VERTICAL

    # Each variant cancels the horizontal transport and selects a yaw transport.
    innovation = -gains.drag3 @ measured_error - np.cross(horizontal_rate, measured_error)
    if method == "matched":
        innovation[:2] += yaw * (gains.transport - TURN) @ measured_error[:2]
    elif method == "complete cancellation":
        innovation[:2] -= yaw * TURN @ measured_error[:2]
    body_rate = gyro + rotation.T @ correction
    velocity_rate = np.cross(estimate, gyro) + accel + GRAVITY * rotation.T @ (VERTICAL + innovation)
    return body_rate, velocity_rate


def quaternion_rate(q, omega):
    """Differentiate a scalar-first body-to-inertial quaternion using a body rate."""
    vector = q[1:]
    return 0.5 * np.r_[-np.dot(vector, omega), q[0] * omega + np.cross(vector, omega)]


def motion(t):
    """Supply nonstationary body-fixed kinematics for the synthetic sensor test."""
    gyro = np.array([0.65 * np.cos(0.7 * t), 0.4 * np.sin(0.35 * t), 0.9 + 0.3 * np.cos(0.5 * t)])
    v = np.array([2 + 0.75 * np.sin(0.8 * t), 0.55 * np.cos(0.6 * t), 0.20 * np.sin(1.1 * t)])
    vdot = np.array([0.60 * np.cos(0.8 * t), -0.33 * np.sin(0.6 * t), 0.22 * np.cos(1.1 * t)])
    return gyro, v, vdot


def sensor_errors(t, enabled):
    """Generate bounded deterministic errors for gyro, accelerometer, and velocity."""
    if not enabled:
        return np.zeros((3, 3))
    gyro_error = 0.002 * np.array([np.sin(0.9 * t), np.cos(0.6 * t), 0.2])
    accel_error = 0.010 * np.array([np.cos(1.2 * t), np.sin(0.7 * t), 0.4])
    velocity_error = 0.004 * np.array([np.sin(0.5 * t), np.cos(0.8 * t), -0.3])
    return gyro_error, accel_error, velocity_error


def lyapunov_constants(gains, level):
    """Compute a strict tilt energy and its exponential estimate on an energy sublevel."""
    eig = np.linalg.eigvalsh(gains.root)
    damping = np.linalg.eigvalsh((gains.scaled_drag + gains.scaled_drag.T) / 2)[0]
    penalty = eig[1] + np.linalg.norm(gains.scaled_drag, 2) ** 2 / (2 * eig[0])
    epsilon = min(0.5, damping / (2 * penalty))
    decay = min(damping, epsilon * eig[0]) / 2
    q_max = 2 * level / (
        1 - epsilon**2 + np.sqrt((1 - epsilon**2) ** 2 + 2 * epsilon**2 * level)
    )
    comparison = (1 + epsilon) / (2 - q_max)
    return epsilon, decay / (2 * comparison), (1 + epsilon) ** 2 / (2 * decay)


def check_sensor_equations():
    """Cross-check the reduced disturbed dynamics against the physical sensor equations."""
    rng = np.random.default_rng(481)
    stiffness = np.array([[3.6, 1.0], [1.0, 1.2]])
    horizontal_drag = np.array([[1.7, -0.25], [0.35, 0.85]])
    gains = Gains(stiffness, horizontal_drag, 0.9)
    residual = 0.0
    for _ in range(100):
        actual, estimate = Rotation.random(2, random_state=rng).as_matrix()
        v, vhat, gyro, vdot = rng.normal(size=(4, 3))
        gyro_error, accel_error, velocity_error = 0.03 * rng.normal(size=(3, 3))
        yaw = rng.uniform(-100.0, 100.0)
        accel = vdot - np.cross(v, gyro) - GRAVITY * actual.T @ VERTICAL
        angular, rate = observer_rates(
            estimate, vhat, v + velocity_error, gyro + gyro_error, accel + accel_error,
            yaw, gains, "matched",
        )
        tilt = estimate @ actual.T @ VERTICAL
        error = estimate @ (vhat - v) / GRAVITY
        noise = -estimate @ velocity_error / GRAVITY
        horizontal = np.r_[TURN @ gains.stiffness @ error[:2], 0.0]
        measured_horizontal = np.r_[TURN @ gains.stiffness @ (error + noise)[:2], 0.0]
        tilt_rate = np.cross(estimate @ (angular - gyro), tilt)
        error_rate = np.cross(estimate @ angular, error) + estimate @ (rate - vdot) / GRAVITY
        tilt_input = measured_horizontal - horizontal + estimate @ gyro_error
        error_input = (
            -gains.drag3 @ noise - np.cross(measured_horizontal, noise)
            + yaw * np.r_[(gains.transport - TURN) @ noise[:2], 0.0]
            + estimate @ (accel_error + np.cross(v, gyro_error)) / GRAVITY
        )
        nominal_tilt = np.cross(horizontal + yaw * VERTICAL + tilt_input, tilt)
        nominal_error = (
            VERTICAL - tilt - gains.drag3 @ error
            + yaw * np.r_[gains.transport @ error[:2], 0.0] + error_input
        )
        residual = max(
            residual, np.linalg.norm(tilt_rate - nominal_tilt),
            np.linalg.norm(error_rate - nominal_error),
        )
    assert residual < 1e-11
    print(f"Sensor equation cross-check (100 full-matrix cases): max residual {residual:.3g}")


def characteristic_coefficients(matrix):
    """Return exact monic characteristic coefficients by the trace recurrence."""
    state = np.eye(len(matrix), dtype=int)
    coefficients = [Fraction(1)]
    for order in range(1, len(matrix) + 1):
        state = matrix @ state
        coefficients.append(-np.trace(state) / order)
        state += coefficients[-1] * np.eye(len(matrix), dtype=int)
    return coefficients


def check_false_tilt_equilibrium():
    """Certify the rational non-upright equilibrium and its strict Routh inequalities."""
    k = np.diag([Fraction(11, 18), Fraction(11, 3)])
    z = Fraction(9, 11)
    p = np.array([Fraction(-6, 11), Fraction(2, 11)])
    e = np.array([Fraction(4, 11), Fraction(2, 11)])
    j = TURN.astype(int)
    eye = np.eye(2, dtype=int)
    assert p @ p + z * z == 1
    assert np.all(j @ p + z * k @ e == 0) and np.all(-p + (j - eye) @ e == 0)
    matrix = np.block([[j - np.outer(k @ e, p) / z, z * k], [-eye, j - eye]])
    coeffs = characteristic_coefficients(matrix)
    assert coeffs == [1, 2, Fraction(1133, 162), Fraction(991, 162), Fraction(20, 81)]
    _, a, b, c, d = coeffs
    assert all(x > 0 for x in coeffs) and a * b > c and a * b * c > c * c + a * a * d
    print("Wrong-tilt equilibrium: exact equations and Hurwitz polynomial passed")


def check_tilt_branch_polynomial():
    """Verify branch spectra formulas in exact arithmetic for positive gain families."""
    j = TURN.astype(int)
    eye = np.eye(2, dtype=int)
    tested = 0
    for c in (Fraction(1, 2), Fraction(1), Fraction(3)):
        for drag in (Fraction(1, 4), Fraction(1), Fraction(5, 2)):
            for ratio in (Fraction(1, 5), Fraction(1, 2), Fraction(4, 5)):
                gap = ratio * c * c
                m1, m2 = c * c - gap, c * c + c * c * drag * drag / gap
                matrix = np.diag([m1, m2])
                u = np.array([c * drag, gap])
                intermediate = c * j - drag * eye
                p = intermediate @ u
                length_sq = p @ p
                gain_projection = (p @ matrix @ p) / length_sq
                trace = m1 + m2
                for z in (Fraction(1, 8), Fraction(1, 2), Fraction(4, 5), Fraction(99, 100)):
                    scale = (1 - z * z) / (z * z)
                    derivative = np.block([
                        [c * j - scale * np.outer(matrix @ u, p) / length_sq, matrix],
                        [-eye, intermediate],
                    ])
                    expected = [1, 2 * drag, drag * drag + trace + (2 + scale) * c * c,
                                drag * (trace + 2 * c * c + scale * (2 * c * c - gain_projection)),
                                scale * (drag * drag + c * c) * (c * c - gain_projection)]
                    assert characteristic_coefficients(derivative) == expected
                    _, a, b, f, g = expected
                    if g > 0:
                        assert b > 0 and f > 0 and a * b > f and a * b * f > f * f + a * a * g
                    tested += 1
    print(f"Analytic tilted-branch polynomial: {tested} exact rational checks passed")


def check_disturbance_bound(gains, data, level):
    """Apply the Lyapunov tube to the deterministic sensor-error amplitudes."""
    epsilon, rate, input_gain = lyapunov_constants(gains, level)
    max_true_speed = np.linalg.norm([2.75, 0.55, 0.20])
    gyro = 0.002 * np.linalg.norm([1, 1, 0.2])
    accel = 0.010 * np.linalg.norm([1, 1, 0.4])
    velocity = 0.004 * np.linalg.norm([1, 1, 0.3]) / GRAVITY
    max_yaw = 3.1
    h_norm = np.linalg.norm(gains.root, 2)
    k_norm = np.linalg.norm(gains.stiffness, 2)
    measured_tilt = h_norm * np.sqrt(2 * level / (1 - epsilon)) + k_norm * velocity
    angular_input = k_norm * velocity + gyro
    velocity_input = (
        (np.linalg.norm(gains.drag3, 2) + measured_tilt
         + max_yaw * np.linalg.norm(gains.transport - TURN, 2)) * velocity
        + (accel + max_true_speed * gyro) / GRAVITY
    )
    bound = np.hypot(angular_input, h_norm * velocity_input)
    allowed = np.sqrt(rate * level / input_gain)
    assert data[0, 4] < level and bound < allowed
    envelope = np.exp(-rate * data[:, 0]) * data[0, 4] + (
        -np.expm1(-rate * data[:, 0])
    ) * input_gain * bound * bound / rate
    assert np.max(data[:, 4] - envelope) < 1e-6
    print(f"Disturbed tilt sublevel: input upper estimate {bound:.6f}, allowed {allowed:.6f}")


def simulate(method, gains, q_error, e_error, duration, references, forced_yaw=None, noisy=False):
    """Integrate physical rigid-body and observer states with the requested heading signal."""
    initial_true = Rotation.from_euler("ZYX", [20, -12, 8], degrees=True)
    initial_estimate = q_error * initial_true
    vhat = motion(0.0)[1] + GRAVITY * initial_estimate.inv().apply(e_error)
    initial = np.r_[
        initial_true.as_quat(scalar_first=True),
        initial_estimate.as_quat(scalar_first=True), vhat,
    ]

    def evaluate(t, state):
        """Generate measurements and integrate one coupled true/observer vector field."""
        true = Rotation.from_quat(state[:4], scalar_first=True).as_matrix()
        estimate = Rotation.from_quat(state[4:8], scalar_first=True).as_matrix()
        gyro, v, vdot = motion(t)
        accel = vdot - np.cross(v, gyro) - GRAVITY * true.T @ VERTICAL
        d_gyro, d_accel, d_velocity = sensor_errors(t, noisy)
        if forced_yaw is None:
            directions = (estimate @ (true.T @ references.T)).T
            yaw = np.cross(directions, references)[:, 2].sum()
        else:
            yaw = forced_yaw(t)
        angular, vhat_dot = observer_rates(
            estimate, state[8:], v + d_velocity, gyro + d_gyro, accel + d_accel,
            yaw, gains, method,
        )
        return np.r_[quaternion_rate(state[:4], gyro), quaternion_rate(state[4:8], angular), vhat_dot]

    time = np.linspace(0, duration, round(10 * duration) + 1)
    solution = solve_ivp(
        evaluate, (0, duration), initial, t_eval=time, method="DOP853",
        rtol=2e-9, atol=1e-11, max_step=0.2,
    )
    assert solution.success, solution.message
    true = Rotation.from_quat(solution.y[:4].T, scalar_first=True)
    estimate = Rotation.from_quat(solution.y[4:8].T, scalar_first=True)
    relative = estimate * true.inv()
    tilt = relative.apply(VERTICAL)
    tilt_angle = np.degrees(np.arctan2(np.linalg.norm(tilt[:, :2], axis=1), tilt[:, 2]))
    angle = np.degrees(relative.magnitude())
    real_velocity = np.array([motion(t)[1] for t in time])
    v_error = solution.y[8:].T - real_velocity
    e_array = estimate.apply(v_error) / GRAVITY
    w = e_array[:, :2] @ gains.root
    epsilon, _, _ = lyapunov_constants(gains, 1.7)
    energy = 1 - tilt[:, 2] + np.sum(w * w, axis=1) / 2 + epsilon * np.sum(tilt[:, :2] * w, axis=1)
    return np.column_stack((time, tilt_angle, angle, np.linalg.norm(v_error, axis=1), energy))


def check_constant_yaw_rates(gains):
    """Compare local tilt spectra under a sustained external heading-rate correction."""
    k, drag = gains.stiffness, gains.drag
    print("Tilt spectral abscissa (1/s), with no physical sensor noise:")
    for c in (0.0, 2.0, 10.0, 100.0):
        values = []
        for transport in (gains.transport, TURN, np.zeros((2, 2))):
            model = np.block([[c * TURN, k], [-np.eye(2), -drag + c * transport]])
            values.append(np.linalg.eigvals(model).real.max())
        print(f"  c={c:>5g} rad/s: matched {values[0]: .6f}, horizontal only {values[1]: .6f}, "
              f"complete cancellation {values[2]: .6f}")


def check_directional_tuning():
    """Verify the nominal pole and peak noise-gain example in state-space form."""
    specifications = ((9, 6), (1, 2))
    rho, peaks = [], []
    for stiffness, damping in specifications:
        model = np.array([[0, stiffness], [-1, -damping]])
        drive = np.array([stiffness, -damping])
        response = np.linalg.solve(1j * np.sqrt(stiffness) * np.eye(2) - model, drive)
        rho.append(-max(np.linalg.eigvals(model).real))
        peaks.append(abs(response[0]))
    assert rho[0] >= 2.5 and peaks[1] <= 0.6
    assert np.isclose(peaks[1], 0.5, rtol=0, atol=1e-14)
    print(f"Directional tuning example: axis-1 decay {rho[0]:.4f} 1/s, axis-2 peak noise gain {peaks[1]:.4f}")


def save_figure(result, path):
    """Plot the sustained heading fault and the moving full-attitude transient."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    palette = ("#116466", "#a44528", "#52668b")
    fig, axes = plt.subplots(1, 2, figsize=(10.3, 4.0), layout="constrained")
    for method, color in zip(METHODS, palette, strict=True):
        data = result[("sustained yaw fault", method)]
        axes[0].plot(data[:, 0], data[:, 1], label=method.capitalize(), color=color, lw=2)
    faulty_tilt = np.degrees(np.arccos((20 - 2 * np.sqrt(55)) / 9))
    axes[0].axhline(faulty_tilt, color=palette[1], alpha=0.65, ls="--", lw=1)
    axes[0].set(title="Sustained heading-rate fault", xlabel="Time (s)", ylabel="Tilt error (degrees)", xlim=(0, 65))
    axes[0].legend(frameon=False)
    for name, color in zip(("nominal single reference", "nominal two references"), palette[:2], strict=True):
        data = result[(name, "matched")]
        axes[1].semilogy(data[:, 0], np.where(data[:, 2] >= 1e-6, data[:, 2], np.nan),
                        label=name.removeprefix("nominal ").capitalize(),
                        color=color, lw=2)
    axes[1].set(title="Nominal in motion", xlabel="Time (s)", ylabel="Attitude error (degrees)", xlim=(0, 45))
    axes[1].legend(frameon=False)
    for axis in axes:
        axis.grid(alpha=0.20)
    fig.savefig(path, dpi=200)


def main():
    """Run the exact checks and numerical comparisons and save the sampled trajectories."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure", action="store_true", help="render benchmark.png with matplotlib")
    args = parser.parse_args()
    output = Path(__file__).resolve().parent
    check_sensor_equations()
    check_false_tilt_equilibrium()
    check_tilt_branch_polynomial()
    check_directional_tuning()

    fault_gains = Gains(np.diag([1.0, 9.0]), np.eye(2), 1.2)
    check_constant_yaw_rates(fault_gains)
    # Noncommuting nominal stiffness and damping exercise the full matrix certificate.
    stiffness = np.array([[3.6, 1.0], [1.0, 1.2]])
    drag = np.array([[1.65, -0.12], [-0.12, 0.9]])
    nominal_gains = Gains(stiffness, drag, 0.9)
    assert np.linalg.norm(stiffness @ drag - drag @ stiffness) > 0.1
    assert np.linalg.eigvalsh(nominal_gains.scaled_drag + nominal_gains.scaled_drag.T).min() > 0
    large_error = Rotation.from_euler("ZYX", [95, 122, -25], degrees=True)
    small_error = Rotation.from_euler("ZYX", [55, -5, 4], degrees=True)
    result = {}
    for label, references in (("nominal single reference", SINGLE_REFERENCE), ("nominal two references", BALANCED_REFERENCES)):
        result[label, "matched"] = simulate(
            "matched", nominal_gains, large_error, np.array([0.2, -0.15, 0.12]), 60, references,
        )
    for method in METHODS:
        result["sustained yaw fault", method] = simulate(
            method, fault_gains, small_error, np.zeros(3), 65, SINGLE_REFERENCE,
            forced_yaw=lambda t: 2.0,
        )
    result["changing yaw and sensor disturbances", "matched"] = simulate(
        "matched", fault_gains, large_error, np.array([0.05, -0.08, 0.1]), 65, SINGLE_REFERENCE,
        forced_yaw=lambda t: 2.5 * np.sin(0.35 * t) + 0.6 * np.cos(1.2 * t),
        noisy=True,
    )
    check_disturbance_bound(fault_gains, result["changing yaw and sensor disturbances", "matched"], 1.7)

    with (output / "benchmark.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(("scenario", "method", "time_s", "tilt_deg", "attitude_deg", "velocity_mps", "tilt_energy"))
        for (label, method), data in result.items():
            writer.writerows([label, method, *(f"{value:.10g}" for value in row)] for row in data)
            print(f"{label} / {method}: terminal tilt {data[-1, 1]:.4f} deg, "
                  f"attitude {data[-1, 2]:.4f} deg, velocity {data[-1, 3]:.4f} m/s")
    # Check the trajectories against the expected endpoints of the benchmark cases.
    for label in ("nominal single reference", "nominal two references"):
        assert result[label, "matched"][-1, 2] < 0.01
    faulty_tilt = np.degrees(np.arccos((20 - 2 * np.sqrt(55)) / 9))
    assert abs(result["sustained yaw fault", "horizontal only"][-1, 1] - faulty_tilt) < 0.05
    assert result["sustained yaw fault", "matched"][-1, 1] < 0.01
    assert result["changing yaw and sensor disturbances", "matched"][-1, 1] < 0.5
    if args.figure:
        save_figure(result, output / "benchmark.png")


if __name__ == "__main__":
    main()
