"""参数扫描：预瞄 DLQR 与动力学 DLQR 的 tau / R / Q 权重寻优试验。"""
import numpy as np
from vehicle_dlqr import dlqr, road
from vehicle_tracking_comparison import (grid, arc, projection, DT, LF, LR,
                                         M, IZ, CF, CR, L)


def design(speed, weight_r=16.):
    A = np.array([[1., speed * DT], [0., 1.]])
    B = np.array([[(speed * DT) ** 2 / (2 * L)], [speed * DT / L]])
    return dlqr(A, B, np.diag([1., 2.]), weight_r)[0]


def design_dynamic(speed, qv, weight_r):
    cross = -LF * CF + LR * CR
    a = np.array([
        [0., 1., 0., 0.],
        [0., -(CF + CR) / (M * speed), (CF + CR) / M, cross / (M * speed)],
        [0., 0., 0., 1.],
        [0., cross / (IZ * speed), -cross / IZ,
         -(LF**2 * CF + LR**2 * CR) / (IZ * speed)],
    ])
    b = np.array([[0.], [CF / M], [0.], [LF * CF / IZ]])
    rear_from_cg = np.eye(4)
    rear_from_cg[0, 2] = rear_from_cg[1, 3] = -LR
    cg_from_rear = np.eye(4)
    cg_from_rear[0, 2] = cg_from_rear[1, 3] = LR
    a_r = rear_from_cg @ a @ cg_from_rear
    b_r = rear_from_cg @ b
    n = 4
    block = np.zeros((n + 1, n + 1))
    block[:n, :n] = DT * a_r
    block[:n, n:] = DT * b_r
    norm = np.linalg.norm(block, ord=np.inf)
    sq = max(0, int(np.ceil(np.log2(norm)))) if norm else 0
    block /= 2 ** sq
    term = discrete = np.eye(n + 1)
    for order in range(1, 19):
        term = term @ block / order
        discrete = discrete + term
    for _ in range(sq):
        discrete = discrete @ discrete
    ad, bd = discrete[:n, :n], discrete[:n, n:]
    return dlqr(ad, bd, np.diag([1., qv, 2., qv]), weight_r)[0]


def preview_curvature(s):
    x = np.interp(s, arc, grid)
    _, slope, second = road(x, 5.)
    return second / (1 + slope ** 2) ** 1.5


def simulate(speed, command_fn):
    x, y, psi, vy, yaw = LR, -0.15, 0., 0., 0.
    steer = 0.
    ss, ee, rr = [], [], []
    for k in range(1000):
        s, e, tangent, curvature = projection(x - LR * np.cos(psi),
                                              y - LR * np.sin(psi))
        angle = np.arctan2(np.sin(psi - tangent), np.cos(psi - tangent))
        command = command_fn(s, e, angle, curvature, vy, yaw)
        target = np.clip(command, -np.deg2rad(25), np.deg2rad(25))
        new_steer = steer + np.clip(target - steer,
                                    -np.deg2rad(40) * DT, np.deg2rad(40) * DT)
        rate = (new_steer - steer) / DT
        steer = new_steer
        ss.append(s); ee.append(e); rr.append(np.rad2deg(rate))
        if s >= 90:
            break

        def deriv(state):
            X, Y, heading, lateral, r = state
            fyf = CF * (steer - (lateral + LF * r) / speed)
            fyr = CR * (-(lateral - LR * r) / speed)
            return np.array([speed * np.cos(heading) - lateral * np.sin(heading),
                             speed * np.sin(heading) + lateral * np.cos(heading),
                             r, (fyf + fyr) / M - speed * r,
                             (LF * fyf - LR * fyr) / IZ])
        state = np.array([x, y, psi, vy, yaw])
        for _ in range(5):
            h = DT / 5
            a = deriv(state)
            b = deriv(state + h * a / 2)
            c = deriv(state + h * b / 2)
            d = deriv(state + h * c)
            state += h * (a + 2 * b + 2 * c + d) / 6
        x, y, psi, vy, yaw = state
    s_grid = np.linspace(0, 90, 901)
    e = np.interp(s_grid, ss, ee) * 100
    idx = np.maximum(0, np.searchsorted(ss, s_grid, side="right") - 1)
    rate = np.array(rr)[idx]
    return np.sqrt(np.mean(e ** 2)), np.max(np.abs(e)), np.sqrt(np.mean(rate ** 2))


def run_preview(speed, tau, weight_r):
    gain = design(speed, weight_r)
    dp = tau * speed
    def cmd(s, e, angle, curvature, vy, yaw):
        return np.arctan(L * preview_curvature(s + dp)) - gain @ [e, angle]
    return simulate(speed, cmd)


def run_dynamic(speed, tau, weight_r, qv):
    gain = design_dynamic(speed, qv, weight_r)
    dp = tau * speed
    understeer = M / L * (LR / CF - LF / CR)

    def cmd(s, e, angle, curvature, vy, yaw):
        rear_vy = vy - LR * yaw
        e_dot = speed * np.sin(angle) + rear_vy * np.cos(angle)
        s_dot = (speed * np.cos(angle) - rear_vy * np.sin(angle)) / (1 - curvature * e)
        angle_dot = yaw - curvature * s_dot
        steady = M * speed ** 2 * LF / (L * CR) * curvature
        zerr = [e, e_dot, angle - steady, angle_dot]
        return (L + understeer * speed ** 2) * preview_curvature(s + dp) \
               - gain @ zerr
    return simulate(speed, cmd)


if __name__ == "__main__":
    print("=== 预瞄前馈 DLQR：tau x R（RMS cm / 峰值 cm / 变化率 °/s）===")
    for speed in (6., 14.):
        print(f"-- v = {speed:.0f} m/s")
        for tau in (0.15, 0.2, 0.3, 0.4, 0.5):
            row = []
            for R in (16., 25., 40.):
                rms, peak, rate = run_preview(speed, tau, R)
                row.append(f"R{R:.0f}:{rms:5.2f}/{peak:5.2f}/{rate:4.2f}")
            print(f"  tau={tau:4.2f}  " + "  ".join(row))
    print()
    print("=== 四维动力学 DLQR：tau x R x qv（RMS cm / 峰值 cm / 变化率 °/s）===")
    for speed in (6., 14.):
        print(f"-- v = {speed:.0f} m/s")
        for tau in (0.2, 0.3, 0.5):
            row = []
            for R in (16., 25., 40.):
                for qv in (0.1, 0.5):
                    rms, peak, rate = run_dynamic(speed, tau, R, qv)
                    row.append(f"R{R:.0f}q{qv}:{rms:5.2f}/{peak:5.2f}/{rate:4.2f}")
            print(f"  tau={tau:4.2f}  " + "  ".join(row))
