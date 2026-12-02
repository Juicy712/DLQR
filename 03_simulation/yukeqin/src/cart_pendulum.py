"""Cart-pole model and discrete LQR design used in the group experiment."""

from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import (
    expm,
    solve_continuous_are,
    solve_discrete_are,
    solve_discrete_lyapunov,
)


@dataclass(frozen=True)
class Parameters:
    """SI units: kg, m, kg*m^2, N*s/m, and m/s^2."""

    cart_mass: float = 0.5
    pendulum_mass: float = 0.2
    center_length: float = 0.3
    inertia: float = 0.006
    damping: float = 0.1
    gravity: float = 9.8


PARAMS = Parameters()
Q_BASE = np.diag([10.0, 1.0, 100.0, 1.0])
R_BASE = np.array([[0.1]])


def continuous_matrices(p=PARAMS):
    """Linearization about the upright position; state is [x, xdot, phi, phidot]."""
    M, m, ell, I, b, g = (
        p.cart_mass,
        p.pendulum_mass,
        p.center_length,
        p.inertia,
        p.damping,
        p.gravity,
    )
    den = I * (M + m) + M * m * ell**2
    A = np.array(
        [
            [0.0, 1.0, 0.0, 0.0],
            [0.0, -(I + m * ell**2) * b / den, m**2 * g * ell**2 / den, 0.0],
            [0.0, 0.0, 0.0, 1.0],
            [0.0, -m * ell * b / den, m * g * ell * (M + m) / den, 0.0],
        ]
    )
    B = np.array([[0.0], [(I + m * ell**2) / den], [0.0], [m * ell / den]])
    return A, B


def zoh_matrices(A, B, sampling_time):
    """Exactly discretize the linear plant under a held input."""
    n, m = B.shape
    F = np.zeros((n + m, n + m))
    F[:n, :n] = A
    F[:n, n:] = B
    E = expm(F * sampling_time)
    return E[:n, :n], E[:n, n:]


def discrete_lqr(Ad, Bd, Q, R, cross=None):
    """Solve a discrete LQR problem, optionally with state-input cross term."""
    n, m = Bd.shape
    N = np.zeros((n, m)) if cross is None else cross
    P = solve_discrete_are(Ad, Bd, Q, R, s=N)
    K = np.linalg.solve(R + Bd.T @ P @ Bd, Bd.T @ P @ Ad + N.T)
    return K, P


def continuous_lqr(A, B, Q, R):
    P = solve_continuous_are(A, B, Q, R)
    return np.linalg.solve(R, B.T @ P), P


def exact_zoh_cost(A, B, Q, R, sampling_time):
    """Integrate the continuous quadratic cost exactly over one held-input step.

    The returned W is partitioned as [[Qd, Nd], [Nd.T, Rd]].  A nonzero Nd
    is essential when comparing policies under the same continuous cost.
    """
    n, m = B.shape
    F = np.zeros((n + m, n + m))
    F[:n, :n] = A
    F[:n, n:] = B
    L = np.zeros_like(F)
    L[:n, :n] = Q
    L[n:, n:] = R
    size = n + m
    van_loan = np.block([[-F.T, L], [np.zeros_like(F), F]])
    E = expm(van_loan * sampling_time)
    W = E[size:, size:].T @ E[:size, size:]
    W = 0.5 * (W + W.T)
    return W[:n, :n], W[:n, n:], W[n:, n:]


def closed_loop_radius(Ad, Bd, K):
    return float(np.max(np.abs(np.linalg.eigvals(Ad - Bd @ K))))


def infinite_cost(Ad, Bd, Qd, Nd, Rd, K, x0):
    """Infinite continuous-equivalent cost for a stable linear sampled loop."""
    Acl = Ad - Bd @ K
    if closed_loop_radius(Ad, Bd, K) >= 1.0:
        return float("nan")
    Wcl = Qd - Nd @ K - K.T @ Nd.T + K.T @ Rd @ K
    P = solve_discrete_lyapunov(Acl.T, Wcl)
    return float(0.5 * x0 @ P @ x0)


def nonlinear_rhs(_time, state, force, p=PARAMS):
    """Full cart-pole equations with phi=0 upright and positive phi leaning left."""
    _, velocity, phi, omega = state
    M, m, ell, I, b, g = (
        p.cart_mass,
        p.pendulum_mass,
        p.center_length,
        p.inertia,
        p.damping,
        p.gravity,
    )
    mass = np.array([[M + m, -m * ell * np.cos(phi)],
                     [-m * ell * np.cos(phi), I + m * ell**2]])
    rhs = np.array(
        [force - b * velocity - m * ell * np.sin(phi) * omega**2,
         m * g * ell * np.sin(phi)]
    )
    acceleration, angular_acceleration = np.linalg.solve(mass, rhs)
    return np.array([velocity, acceleration, omega, angular_acceleration])


def simulate_nonlinear(K, initial_angle_deg, sampling_time=0.05,
                       duration=10.0, limit=10.0, substeps=5, *,
                       method="RK45", rtol=1e-9, atol=1e-11):
    """Sampled feedback and saturated ZOH force on the nonlinear plant."""
    count = int(round(duration / sampling_time))
    if not np.isclose(count * sampling_time, duration):
        raise ValueError("duration must be an integer number of sample periods")
    state = np.array([0.0, 0.0, np.deg2rad(initial_angle_deg), 0.0])
    times, states, commands, demands = [0.0], [state.copy()], [], []
    points = np.linspace(0.0, sampling_time, substeps + 1)
    for k in range(count):
        demand = float((-K @ state).item())
        force = float(np.clip(demand, -limit, limit))
        commands.append(force)
        demands.append(demand)
        solution = solve_ivp(
            nonlinear_rhs, (0.0, sampling_time), state, args=(force,),
            t_eval=points, method=method, rtol=rtol, atol=atol,
        )
        if not solution.success:
            raise RuntimeError(solution.message)
        times.extend(k * sampling_time + points[1:])
        states.extend(solution.y[:, 1:].T)
        state = solution.y[:, -1]
    # Use the new held force at each sample boundary and the last force at the final time.
    held_forces = np.r_[np.repeat(commands, substeps), commands[-1]]
    return {
        "time": np.asarray(times),
        "state": np.asarray(states),
        "force": held_forces,
        "command": np.asarray(commands),
        "demand": np.asarray(demands),
        "sampling_time": sampling_time,
        "limit": limit,
    }


def settling_time(t, absolute_error, band, minimum_hold=1.0):
    """First saved point in the final in-band interval, with a minimum dwell."""
    outside = np.flatnonzero(absolute_error > band)
    first_inside = outside[-1] + 1 if len(outside) else 0
    if first_inside == len(t) or t[-1] - t[first_inside] < minimum_hold - 1e-10:
        return float("nan")
    return float(t[first_inside])


def trajectory_metrics(run, angle_band_deg=0.5, position_band_m=0.01):
    """Finite-window metrics from the dense simulation trajectory."""
    t, state, commands = run["time"], run["state"], run["command"]
    angle_deg = np.abs(np.rad2deg(state[:, 2]))
    return {
        "settling_s": settling_time(t, angle_deg, angle_band_deg),
        "cart_settling_s": settling_time(t, np.abs(state[:, 0]), position_band_m),
        "max_cart_m": float(np.max(np.abs(state[:, 0]))),
        "peak_force_N": float(np.max(np.abs(commands))),
        "rms_force_N": float(np.sqrt(np.mean(commands**2))),
        "angle_rms_deg": float(np.sqrt(np.trapezoid(angle_deg**2, t) / (t[-1] - t[0]))),
        "saturation_percent": float(100 * np.mean(np.abs(run["demand"]) > run["limit"])),
        "final_cart_m": float(state[-1, 0]),
        "final_angle_deg": float(np.rad2deg(state[-1, 2])),
    }
