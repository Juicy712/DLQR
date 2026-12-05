"""质点着陆模型：精确零阶保持离散化与有限、无限时域 DLQR。"""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import expm, solve_discrete_are


@dataclass(frozen=True)
class Config:
    ts: float = 0.1
    n: int = 60
    n_convergence: int = 300
    gravity: float = 9.81

    @property
    def x0(self):
        return np.array([8.0, 0.0, 20.0, -1.5])

    @property
    def q(self):
        return np.diag([0.08, 0.08, 0.08, 0.08])

    @property
    def r(self):
        return np.diag([2.0, 2.0])

    @property
    def s_land(self):
        return np.diag([1000.0, 200.0, 1000.0, 200.0])


def continuous_matrices():
    # 悬停推力已抵消重力，u_z 表示额外的净加速度。
    ac = np.zeros((4, 4))
    ac[0, 1] = ac[2, 3] = 1.0
    bc = np.zeros((4, 2))
    bc[1, 0] = bc[3, 1] = 1.0
    return ac, bc


def exact_zoh(ts):
    ac, bc = continuous_matrices()
    # 对增广矩阵取指数，得到精确零阶保持离散矩阵 A_d 和 B_d。
    augmented = np.zeros((6, 6))
    augmented[:4, :4] = ac
    augmented[:4, 4:] = bc
    exponential = expm(augmented * ts)
    return exponential[:4, :4], exponential[:4, 4:]


def gain(ad, bd, r, p_next):
    g = r + bd.T @ p_next @ bd
    return np.linalg.solve(g, bd.T @ p_next @ ad)


def joseph_step(ad, bd, q, r, p_next):
    k = gain(ad, bd, r, p_next)
    closed_loop = ad - bd @ k
    # 采用 Joseph 形式，避免在 Riccati 递推中相减接近的数值。
    p = q + k.T @ r @ k + closed_loop.T @ p_next @ closed_loop
    return p, k


def finite_dre(ad, bd, q, r, s, n):
    p = np.empty((n + 1, 4, 4))
    k = np.empty((n, 2, 4))
    p[n] = s
    for step in range(n - 1, -1, -1):
        p[step], k[step] = joseph_step(ad, bd, q, r, p[step + 1])
    return p, k


def steady_dlqr(ad, bd, q, r):
    p = solve_discrete_are(ad, bd, q, r)
    return p, gain(ad, bd, r, p)


def simulate(ad, bd, x0, gains, q, r, s):
    n = len(gains)
    states = np.empty((n + 1, 4))
    controls = np.empty((n, 2))
    state_cost = np.empty(n)
    input_cost = np.empty(n)
    states[0] = x0
    for step in range(n):
        controls[step] = -gains[step] @ states[step]
        state_cost[step] = states[step] @ q @ states[step]
        input_cost[step] = controls[step] @ r @ controls[step]
        states[step + 1] = ad @ states[step] + bd @ controls[step]
    terminal_cost = float(states[-1] @ s @ states[-1])
    # 保持此求和顺序与导出的代价相对误差口径一致。
    total_cost = float(0.5 * (np.sum(state_cost + input_cost) + terminal_cost))
    return dict(states=states, controls=controls, state_cost=state_cost,
                input_cost=input_cost, terminal_cost=terminal_cost, total_cost=total_cost)


def lowest_preterminal_height(run, ts):
    """计算 [0, N*ts] 内的最低高度，包含终点和区间内部极小点。"""
    heights = []
    for state, control in zip(run["states"][:-1], run["controls"]):
        candidates = [0.0, ts]
        if control[1] != 0.0:
            vertex = -state[3] / control[1]
            if 0.0 < vertex < ts:
                candidates.append(vertex)
        heights.extend(state[2] + state[3] * t + 0.5 * control[1] * t * t
                       for t in candidates)
    return float(min(heights))


def metrics(run, ts, s):
    states, controls = run["states"], run["controls"]
    min_height = lowest_preterminal_height(run, ts)
    return dict(terminal_px_abs_m=float(abs(states[-1, 0])),
                terminal_pz_abs_m=float(abs(states[-1, 2])),
                terminal_vz_m_per_s=float(states[-1, 3]),
                terminal_vz_abs_m_per_s=float(abs(states[-1, 3])),
                peak_net_accel_inf_m_per_s2=float(np.max(np.abs(controls))),
                peak_net_accel_2_m_per_s2=float(np.max(np.linalg.norm(controls, axis=1))),
                input_quadratic_sum=float(np.sum(run["input_cost"])),
                terminal_quadratic=float(run["terminal_cost"]),
                j_n=float(run["total_cost"]),
                min_preterminal_height_m=min_height,
                preterminal_below_ground=bool(min_height < -1e-10))
