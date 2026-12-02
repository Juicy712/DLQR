"""Independent numerical checks for model, discretization, and cost."""

import numpy as np
from scipy.integrate import quad_vec, solve_ivp
from scipy.linalg import expm
from scipy.optimize import brentq

from cart_pendulum import (
    PARAMS, Q_BASE, R_BASE, closed_loop_radius, continuous_lqr, continuous_matrices,
    discrete_lqr, exact_zoh_cost, infinite_cost, nonlinear_rhs,
    simulate_nonlinear, trajectory_metrics, zoh_matrices,
)


def main():
    A, B = continuous_matrices()
    eps = 1e-6
    zero = np.zeros(4)
    jac_A = np.column_stack([
        (nonlinear_rhs(0, zero + np.eye(4)[i]*eps, 0) -
         nonlinear_rhs(0, zero - np.eye(4)[i]*eps, 0)) / (2*eps)
        for i in range(4)
    ])
    jac_B = ((nonlinear_rhs(0, zero, eps) - nonlinear_rhs(0, zero, -eps)) /
             (2*eps)).reshape(-1, 1)
    assert np.allclose(A, jac_A, rtol=1e-8, atol=1e-8)
    assert np.allclose(B, jac_B, rtol=1e-8, atol=1e-8)

    # At a finite angle, mechanical power must equal applied power minus drag.
    state = np.array([0.12, 0.35, 0.42, -1.1])
    _, v, phi, omega = state
    p = PARAMS
    coupling = p.pendulum_mass * p.center_length
    applied = 1.8
    energy_gradient = np.array([
        0.0,
        (p.cart_mass + p.pendulum_mass)*v - coupling*np.cos(phi)*omega,
        coupling*np.sin(phi)*(v*omega - p.gravity),
        (p.inertia + coupling*p.center_length)*omega - coupling*np.cos(phi)*v,
    ])
    assert np.isclose(energy_gradient @ nonlinear_rhs(0, state, applied),
                      applied*v - p.damping*v*v, atol=1e-12)

    Ts = 0.05
    Ad, Bd = zoh_matrices(A, B, Ts)
    controllability = np.hstack([np.linalg.matrix_power(Ad, i) @ Bd for i in range(4)])
    assert np.linalg.matrix_rank(controllability) == 4
    K, P = discrete_lqr(Ad, Bd, Q_BASE, R_BASE)
    residual = (Ad.T @ P @ Ad - P - Ad.T @ P @ Bd @
                np.linalg.solve(R_BASE + Bd.T @ P @ Bd, Bd.T @ P @ Ad) + Q_BASE)
    assert np.linalg.norm(residual, ord=np.inf) < 1e-8
    assert closed_loop_radius(Ad, Bd, K) < 1.0

    # Compute the same one-step cost independently by numerical quadrature.
    F = np.block([[A, B], [np.zeros((1, 5))]])
    L = np.zeros((5, 5))
    L[:4, :4], L[4:, 4:] = Q_BASE, R_BASE
    W_quad, _ = quad_vec(lambda t: expm(F.T*t) @ L @ expm(F*t), 0, Ts,
                         epsabs=1e-12, epsrel=1e-12)
    Qd, Nd, Rd = exact_zoh_cost(A, B, Q_BASE, R_BASE, Ts)
    W = np.block([[Qd, Nd], [Nd.T, Rd]])
    assert np.allclose(W, W_quad, atol=1e-11, rtol=1e-10)
    Kd, Pd = discrete_lqr(Ad, Bd, Qd, Rd, Nd)
    r_cross = (Ad.T @ Pd @ Ad - Pd + Qd -
               (Ad.T @ Pd @ Bd + Nd) @
               np.linalg.solve(Rd + Bd.T @ Pd @ Bd, Bd.T @ Pd @ Ad + Nd.T))
    assert np.linalg.norm(r_cross, ord=np.inf) < 1e-8
    Kc, _ = continuous_lqr(A, B, Q_BASE, R_BASE)

    # Locate the real pole at -1 independently of the spectral-radius search.
    def pole_at_minus_one(period):
        Ad_s, Bd_s = zoh_matrices(A, B, period)
        return np.linalg.det(np.eye(4) + Ad_s - Bd_s @ Kc)

    crossing = brentq(pole_at_minus_one, 0.075, 0.0775)
    Ad_s, Bd_s = zoh_matrices(A, B, crossing)
    assert np.isclose(closed_loop_radius(Ad_s, Bd_s, Kc), 1.0, atol=1e-9)
    x0 = np.array([0, 0, np.deg2rad(10), 0])
    cost_emulated = infinite_cost(Ad, Bd, Qd, Nd, Rd, Kc, x0)
    cost_discrete = infinite_cost(Ad, Bd, Qd, Nd, Rd, Kd, x0)
    assert cost_discrete <= cost_emulated
    assert abs(cost_discrete - float(0.5 * x0 @ Pd @ x0)) < 1e-9
    x = x0.copy()
    cost_sum = 0.0
    for _ in range(1500):
        u = -Kd @ x
        xu = np.r_[x, u]
        cost_sum += float(0.5 * xu @ W @ xu)
        x = Ad @ x + Bd @ u
    assert np.isclose(cost_sum, cost_discrete, rtol=1e-9)

    # Held-input ODE integration agrees with the exact linear discretization.
    u0 = 0.7
    ode = solve_ivp(lambda _t, x: A @ x + B[:, 0]*u0,
                    (0, Ts), x0, rtol=1e-11, atol=1e-12)
    assert np.allclose(ode.y[:, -1], Ad @ x0 + Bd[:, 0]*u0,
                       rtol=1e-9, atol=1e-10)

    slow_period = 0.08
    Ad_s, Bd_s = zoh_matrices(A, B, slow_period)
    Q_s, N_s, R_s = exact_zoh_cost(A, B, Q_BASE, R_BASE, slow_period)
    slow_Kd, _ = discrete_lqr(Ad_s, Bd_s, Q_s, R_s, N_s)
    for label, gain in (("连续增益", Kc), ("DLQR", slow_Kd)):
        run = simulate_nonlinear(gain, 10, slow_period, substeps=8,
                                 method="DOP853", rtol=1e-12, atol=1e-13)
        metrics = trajectory_metrics(run)
        tail_angle = np.abs(np.rad2deg(run["state"][run["time"] >= 8 - 1e-12, 2]))
        tail_peak = float(np.max(tail_angle))
        if label == "连续增益":
            assert np.isnan(metrics["settling_s"]) and metrics["saturation_percent"] > 40
        else:
            assert 1.0 <= metrics["settling_s"] <= 1.1 and tail_peak < 0.001
        print(f"DOP853 复核，80 ms {label}最后 2 s 摆角绝对峰值 {tail_peak:.6f}°，"
              f"限幅占比 {metrics['saturation_percent']:.1f}%。")

    print("数值检查通过：机械功率平衡、线性化、可控性、DARE、代价积分和极点穿越。")
    print(f"离散可控矩阵秩 = {np.linalg.matrix_rank(controllability)}，"
          f"基准闭环谱半径 = {closed_loop_radius(Ad, Bd, K):.6f}。")
    print(f"连续增益的实极点在 {crossing*1000:.3f} ms 穿过 -1。")


if __name__ == "__main__":
    main()
