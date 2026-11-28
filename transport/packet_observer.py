"""IMU propagation and energy-based corrections using only fresh body-velocity packets."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.linalg import expm
from scipy.spatial.transform import Rotation

from benchmark_transport import GRAVITY, VERTICAL, Gains

# Use a contraction margin below the exact midpoint solvability limit of 2.
MAX_PHASE_STEP = 1.5
# Bound the fixed-point state error relative to its natural velocity/tilt scales.
STAGE_RELATIVE_TOLERANCE = 2.0e-13
# Use Taylor forms for the two left-Jacobian coefficients near zero.
SMALL_ANGLE_SQUARED = 1.0e-4
# A practical finite guard for fixed-point iterations, with residual checking.
STAGE_ITERATION_LIMIT = 150


@dataclass(frozen=True)
class PacketCorrection:
    """Predicted navigation state after a complete velocity-packet correction."""

    rotation: Rotation
    world_velocity: np.ndarray
    measured_error: np.ndarray
    substeps: int
    max_iterations: int
    max_stage_error: float


def propagate(rotation, world_velocity, gyro, acceleration, dt):
    """Integrate the predictor exactly for a held body gyro and specific force."""
    rotvec = dt * gyro
    squared_angle = float(rotvec @ rotvec)
    if squared_angle < SMALL_ANGLE_SQUARED:
        factor_1 = 0.5 - squared_angle / 24 + squared_angle**2 / 720
        factor_2 = 1 / 6 - squared_angle / 120 + squared_angle**2 / 5040
    else:
        angle = np.sqrt(squared_angle)
        factor_1 = (1 - np.cos(angle)) / squared_angle
        factor_2 = (angle - np.sin(angle)) / (angle * squared_angle)
    cross = np.cross(rotvec, acceleration)
    impulse = dt * (acceleration + factor_1 * cross + factor_2 * np.cross(rotvec, cross))
    predicted_velocity = world_velocity + GRAVITY * dt * VERTICAL + rotation.apply(impulse)
    return rotation * Rotation.from_rotvec(rotvec), predicted_velocity


def inverse_half_tilt(root_times_w, dt):
    """Form the inverse needed for the sphere midpoint and its Cayley rotation."""
    skew = np.zeros((3, 3))
    skew[:2, 2] = root_times_w
    skew[2, :2] = -root_times_w
    return np.linalg.solve(np.eye(3) - (dt / 2) * skew, np.eye(3))


def midpoint_stage(scaled_tilt, w, damping, dt, root, root_norm):
    """Compute a residual-checked approximation to the unique virtual midpoint."""
    damped = damping @ w
    rate = (dt * root_norm / 2) ** 2
    tolerance = STAGE_RELATIVE_TOLERANCE * (1 + np.linalg.norm(damped) + dt * root_norm)
    middle = damped.copy()
    for count in range(1, STAGE_ITERATION_LIMIT + 1):
        inverse = inverse_half_tilt(root @ middle, dt)
        candidate = damped - (root @ (inverse @ scaled_tilt)[:2]) / 2
        error_bound = np.linalg.norm(candidate - middle) / (1 - rate)
        if error_bound <= tolerance:
            return 2 * inverse - np.eye(3), damping @ (2 * middle - damped), count, error_bound
        middle = candidate
    raise RuntimeError(f"Midpoint stage residual exceeds tolerance at h*||H||={dt * root_norm:.6g}")


def virtual_steps(scaled_tilt, old_error, elapsed, gains, phase_step=MAX_PHASE_STEP):
    """Apply the dissipative midpoint update over a possibly subdivided packet gap."""
    if not np.isfinite(elapsed) or elapsed <= 0:
        raise ValueError("elapsed packet interval must be positive and finite")
    if not 0 < phase_step <= MAX_PHASE_STEP:
        raise ValueError("phase_step must be positive and at most MAX_PHASE_STEP")
    root = gains.root
    root_norm = np.linalg.norm(root, 2)
    steps = max(1, int(np.ceil(elapsed * root_norm / phase_step)))
    dt = elapsed / steps
    damping = expm(-dt * gains.scaled_drag / 2)
    vertical_decay = np.exp(-dt * gains.vertical_drag)
    vertical_weight = -np.expm1(-dt * gains.vertical_drag) / (dt * gains.vertical_drag)
    tilt_norm = np.linalg.norm(scaled_tilt)
    # Projection keeps the stage contraction valid with arbitrary packet errors.
    ray = scaled_tilt.copy() if tilt_norm <= elapsed else scaled_tilt * (elapsed / tilt_norm)
    w = root @ old_error[:2]
    vertical_velocity = old_error[2]
    increment = np.eye(3)
    max_iterations, max_stage_error = 0, 0.0
    for _ in range(steps):
        stage, w, iterations, error = midpoint_stage(ray / steps, w, damping, dt, root, root_norm)
        vertical_velocity = vertical_decay * vertical_velocity + vertical_weight * (dt - ray[2] / steps)
        ray = stage @ ray
        increment = stage @ increment
        max_iterations = max(max_iterations, iterations)
        max_stage_error = max(max_stage_error, error)
    return increment, np.r_[gains.root_inverse @ w, vertical_velocity], steps, max_iterations, max_stage_error


def correct_packet(
    rotation, world_velocity, body_velocity, old_error, elapsed, gains, heading,
    *, matched=True, phase_step=MAX_PHASE_STEP,
):
    """Correct only on packet arrival, using the previous stored measured error."""
    observed_error = (world_velocity - rotation.apply(body_velocity)) / GRAVITY
    scaled_tilt = elapsed * VERTICAL - (observed_error - old_error)
    return apply_packet_update(rotation, body_velocity, old_error, scaled_tilt, elapsed,
                               gains, heading, matched, phase_step)


def apply_packet_update(
    rotation, body_velocity, old_error, scaled_tilt, elapsed, gains, heading, matched, phase_step,
):
    """Apply the same virtual update to directly observed or reconstructed velocity."""
    increment, target, steps, iterations, stage_error = virtual_steps(
        scaled_tilt, old_error, elapsed, gains, phase_step)
    tilted = Rotation.from_matrix(increment) * rotation
    angle = float(heading(tilted))
    heading_rotation = Rotation.from_rotvec(angle * VERTICAL)
    yaw = heading_rotation.as_matrix()[:2, :2]
    if matched:
        target[:2] = gains.root_inverse @ yaw @ gains.root @ target[:2]
    else:
        target[:2] = yaw @ target[:2]
    corrected_rotation = heading_rotation * tilted
    corrected_velocity = corrected_rotation.apply(body_velocity) + GRAVITY * target
    return PacketCorrection(corrected_rotation, corrected_velocity, target, steps, iterations, stage_error)


def projection_design(rotations, phases, projectors):
    """Form the finite-window design for initial velocity error and scaled drift."""
    matrices = rotations.as_matrix()
    if len(phases) == 0 or len(matrices) != len(phases) or len(matrices) != len(projectors):
        raise ValueError("Each projection sample needs an attitude and time fraction.")
    rows = []
    for attitude, fraction, projection in zip(matrices, phases, projectors, strict=True):
        map_to_measurement = projection @ attitude.T
        rows.append(np.column_stack((map_to_measurement, fraction * map_to_measurement)))
    return np.concatenate(rows, axis=0)


def projected_residual(rotations, world_velocities, observations, projectors):
    """Express projected prediction errors in the normalized velocity units."""
    body_predictions = rotations.inv().apply(world_velocities)
    return np.concatenate([
        (projection @ predicted - reading) / GRAVITY
        for projection, predicted, reading in zip(projectors, body_predictions, observations, strict=True)
    ])


def tilt_from_projected_window(design, residual, duration, estimated_body_down, upright_limit):
    """Use two observed gravity directions with a physical body-down hemisphere prior."""
    if len(design) < 3 or not 0 < duration or not 0 <= upright_limit < np.pi / 2:
        raise ValueError("The tilt window or operating angle is invalid.")
    initial, drift = design[:, :3], design[:, 3:]
    initial_basis, singular, _ = np.linalg.svd(initial, full_matrices=False)
    rank_tolerance = singular[0] * max(initial.shape) * np.finfo(float).eps
    initial_basis = initial_basis[:, singular > rank_tolerance]
    # Eliminating the unknown initial velocity avoids estimating its weak component.
    reduced = drift - initial_basis @ (initial_basis.T @ drift)
    left, observable, right = np.linalg.svd(reduced, full_matrices=False)
    if observable[1] <= rank_tolerance:
        raise ValueError("The window does not observe two independent gravity components.")
    weak_axis = right[-1]
    alignment = np.clip(weak_axis @ estimated_body_down, -1, 1)
    weak_axis = weak_axis if alignment >= 0 else -weak_axis
    cap_cosine = np.cos(np.arccos(abs(alignment)) + upright_limit)
    if cap_cosine <= np.finfo(float).eps:
        raise ValueError("The physical envelope does not resolve the gravity hemisphere.")

    rhs = drift @ VERTICAL - residual / duration
    rhs -= initial_basis @ (initial_basis.T @ rhs)
    visible = right[:2].T @ ((left[:, :2].T @ rhs) / observable[:2])
    radius = np.sqrt(1 - cap_cosine**2)
    length = np.linalg.norm(visible)
    if length > radius:
        visible *= radius / length
    ray = visible + np.sqrt(max(cap_cosine**2, 1 - visible @ visible)) * weak_axis
    return ray, observable[1], cap_cosine


def apply_tilt_fraction(rotation, gravity_ray, fraction):
    """Reduce the measured tilt geodesically by a fraction between zero and one."""
    if not 0 <= fraction <= 1:
        raise ValueError("The tilt correction fraction must lie in [0, 1].")
    axis = np.cross(gravity_ray, VERTICAL)
    sine = np.linalg.norm(axis)
    angle = np.arctan2(sine, gravity_ray @ VERTICAL)
    if sine <= np.finfo(float).eps:
        # At the antipode use the most horizontal attitude axis to retain yaw equivariance.
        frame = rotation.as_matrix()
        axis = frame[:, np.argmin(np.abs(frame[2]))].copy()
        axis[2] = 0
        sine = np.linalg.norm(axis)
    return Rotation.from_rotvec((fraction * angle / sine) * axis) * rotation


def correct_projected(
    rotations, world_velocities, observations, projectors, phases, duration, gains, heading,
    *, min_singular_value, phase_step=MAX_PHASE_STEP,
):
    """Recover packet data from observable velocity projections and apply the same update."""
    if (len(phases) < 2 or not 0 < duration or not 0 < min_singular_value
            or phases[0] < 0 or phases[-1] != 1):
        raise ValueError("The observation window must be positive and include its endpoint.")
    if (not np.all(np.diff(phases) > 0) or len(observations) != len(projectors)
            or len(world_velocities) != len(phases)):
        raise ValueError("The projection window must have consistently ordered samples.")
    design = projection_design(rotations, phases, projectors)
    residual = projected_residual(rotations, world_velocities, observations, projectors)
    fit, _, rank, singular = np.linalg.lstsq(design, residual, rcond=None)
    if rank != 6 or singular[-1] < min_singular_value:
        raise ValueError(f"Velocity window is not adequately observable: rank {rank}, "
                         f"minimum singular value {singular[-1]:.6g}")
    old_error, drift = fit[:3], fit[3:]
    scaled_tilt = duration * VERTICAL - drift
    body_velocity = rotations[-1].inv().apply(world_velocities[-1] - GRAVITY * (old_error + drift))
    result = apply_packet_update(rotations[-1], body_velocity, old_error, scaled_tilt, duration,
                                 gains, heading, True, phase_step)
    return result, singular[-1]


def heading_flow_angle(estimated_vectors, inertial_vectors, weights, duration):
    """Solve the scalar heading innovation over one interval without Euler steps."""
    estimated = np.atleast_2d(estimated_vectors)
    inertial = np.atleast_2d(inertial_vectors)
    weights = np.asarray(weights)
    a = np.sum(weights * np.sum(estimated[:, :2] * inertial[:, :2], axis=1))
    b = np.sum(weights * np.cross(estimated, inertial)[:, 2])
    if b == 0:
        return 0.0
    phase = np.arctan2(b, a)
    half_sine = -np.sin(phase / 2) * np.exp(-duration * np.hypot(a, b))
    half_cosine = np.cos(phase / 2)
    return float(phase + 2 * np.arctan2(half_sine, half_cosine))


def certificate_constants(gains: Gains, max_virtual_step):
    """Compute the common strict Lyapunov constants for virtual packet steps."""
    eigenvalues = np.linalg.eigvalsh(gains.root)
    min_root, max_root = eigenvalues[0], eigenvalues[-1]
    damping = gains.scaled_drag
    damping_min = np.linalg.eigvalsh((damping + damping.T) / 2)[0]
    damping_max = np.linalg.norm(damping, 2)
    h = max_virtual_step
    if damping_min <= 0 or not 0 < h * max_root < 2:
        raise ValueError("the weighted damping must be positive and the virtual phase step must be below 2")
    beta = -np.expm1(-damping_min * h) / h
    penalty = max_root / 2 + damping_max * h * max_root / 4 + damping_max**2 / (4 * min_root)
    epsilon = min(0.5, beta / (4 * penalty))
    kappa = min(beta / (4 * (1 + (h * max_root) ** 2 / 4)), epsilon * min_root / 4)
    return epsilon, kappa


def storage(tilt, w, epsilon):
    """Evaluate the common tilt storage on unit gravity and scaled velocity errors."""
    return float(1 - tilt[2] + (w @ w) / 2 + epsilon * (tilt[:2] @ w))


def perturbation_bound(
    gains, elapsed, speed, gyro_bound, accel_bound, velocity_variation, phase_step=MAX_PHASE_STEP,
):
    """Bound endpoint errors using the change in measured residual noise."""
    root_norm = np.linalg.norm(gains.root, 2)
    phase = elapsed * root_norm
    if not 0 < phase or not 0 < phase_step <= MAX_PHASE_STEP:
        raise ValueError("the gap and virtual phase step must be positive")
    preintegration = elapsed * (accel_bound + speed * gyro_bound) / GRAVITY
    preintegration += (elapsed**2 / 2) * gyro_bound
    ray_error = preintegration + velocity_variation
    steps = max(1, int(np.ceil(phase / phase_step)))
    s = phase / (2 * steps)
    if steps == 1:
        stage_error = (root_norm / 2) * ray_error / (1 - s * s)
        return elapsed * gyro_bound + phase * stage_error, 2 * stage_error, ray_error
    growth = np.exp(phase * (1 + 1 / (1 - s)))
    z_error = growth * ray_error
    return (elapsed * gyro_bound + root_norm * z_error / (1 - s * s),
            root_norm * (1 + s / (1 - s * s)) * z_error, z_error)
