"""定速横向轨迹跟踪。运行 python vehicle_dlqr.py 重建数据、图表与指标。"""
from pathlib import Path
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np


SPEED, WHEELBASE, DT = 10.0, 2.8, 0.05
ENTRY, RADIUS = 30.0, 50.0
EXIT = ENTRY + np.pi * RADIUS / 2
DURATION = 14.0
LIMIT = np.deg2rad(25)
OUTPUT = Path(__file__).resolve().parent.parent / "results"
FIELDS = "t_s,s_m,x_m,y_m,psi_rad,ey_m,epsi_rad,kappa_per_m,feedback_rad,feedforward_rad,steer_rad"


def design(speed=SPEED, weight_r=16.):
    """直线误差模型的精确零阶保持离散化与稳态 DARE。"""
    A = np.array([[1., speed * DT], [0., 1.]])
    B = np.array([[(speed * DT)**2 / (2 * WHEELBASE)], [speed * DT / WHEELBASE]])
    return dlqr(A, B, np.diag([1., 2.]), weight_r)


def dlqr(a, b, q, weight_r):
    """Solve the discrete Riccati equation and check closed-loop stability."""
    r = np.array([[weight_r]])
    p = q.copy()
    for _ in range(10000):
        gain = np.linalg.solve(r + b.T @ p @ b, b.T @ p @ a)
        next_p = q + a.T @ p @ (a - b @ gain)
        if np.max(np.abs(next_p - p)) < 1e-12:
            break
        p = (next_p + next_p.T) / 2
    else:
        raise RuntimeError("Riccati iteration did not converge")
    rho = np.max(np.abs(np.linalg.eigvals(a - b @ gain)))
    if rho >= 1:
        raise ValueError("Unstable DLQR closed loop")
    return gain.ravel(), rho


def design_dynamic(speed, dt, mass, inertia, lf, lr, cf, cr):
    """Use the rear axle as the lateral-error reference on a straight road."""
    cross = -lf * cf + lr * cr
    a = np.array([
        [0., 1., 0., 0.],
        [0., -(cf + cr) / (mass * speed), (cf + cr) / mass, cross / (mass * speed)],
        [0., 0., 0., 1.],
        [0., cross / (inertia * speed), -cross / inertia,
         -(lf**2 * cf + lr**2 * cr) / (inertia * speed)],
    ])
    b = np.array([[0.], [cf / mass], [0.], [lf * cf / inertia]])
    # On a straight path e_G = e_R + l_r e_psi to first order.
    rear_from_cg = np.eye(4)
    rear_from_cg[0, 2] = rear_from_cg[1, 3] = -lr
    cg_from_rear = np.eye(4)
    cg_from_rear[0, 2] = cg_from_rear[1, 3] = lr
    # The upper blocks of exp(dt * [A B; 0 0]) give the ZOH matrices.
    block = np.zeros((5, 5))
    block[:4, :4] = dt * (rear_from_cg @ a @ cg_from_rear)
    block[:4, 4:] = dt * (rear_from_cg @ b)
    norm = np.linalg.norm(block, ord=np.inf)
    squarings = max(0, int(np.ceil(np.log2(norm)))) if norm else 0
    block /= 2**squarings
    term = discrete = np.eye(5)
    for order in range(1, 19):
        term = term @ block / order
        discrete = discrete + term
    for _ in range(squarings):
        discrete = discrete @ discrete
    ad, bd = discrete[:4, :4], discrete[:4, 4:]
    return dlqr(ad, bd, np.diag([1., 0.1, 2., 0.1]), 16.)


def project(x, y):
    """两段直线及左转四分之一圆上的投影，横向误差向左为正。"""
    if x < ENTRY:
        return x, y, 0., 0.
    if y >= RADIUS:
        return EXIT + y - RADIUS, ENTRY + RADIUS - x, np.pi / 2, 0.
    angle = np.arctan2(x - ENTRY, RADIUS - y)
    return (ENTRY + RADIUS * angle, RADIUS - np.hypot(x - ENTRY, RADIUS - y),
            angle, 1 / RADIUS)


def simulate(gain, use_feedforward):
    x, y, psi = 0., -0.04, 0.
    samples = []
    for k in range(round(DURATION / DT)):
        s, ey, tangent, curvature = project(x, y)
        epsi = np.arctan2(np.sin(psi - tangent), np.cos(psi - tangent))
        feedback = -gain @ [ey, epsi]
        feedforward = np.arctan(WHEELBASE * curvature) if use_feedforward else 0.
        steer = np.clip(feedback + feedforward, -LIMIT, LIMIT)
        samples.append((k * DT, s, x, y, psi, ey, epsi, curvature,
                        feedback, feedforward, steer))
        # 恒速、恒转角下对圆弧精确积分，sinc 同时处理直线极限。
        dpsi = SPEED * DT * np.tan(steer) / WHEELBASE
        chord = SPEED * DT * np.sinc(dpsi / (2 * np.pi))
        x += chord * np.cos(psi + dpsi / 2)
        y += chord * np.sin(psi + dpsi / 2)
        psi += dpsi
    return np.array(samples)


def metrics(data):
    s, ey, steer = data[:, 1], data[:, 5], data[:, 10]
    mid = (s >= 55) & (s <= 90)
    peak = np.argmax(abs(ey))
    return (ey[mid].mean(), np.sqrt(np.mean(ey**2)), abs(ey[peak]), s[peak],
            np.rad2deg(max(abs(steer))), np.count_nonzero(abs(steer) >= LIMIT))


def figures(runs):
    for family in ("Microsoft YaHei", "Noto Sans CJK SC", "SimHei"):
        if family in font_manager.get_font_names():
            plt.rcParams["font.family"] = family
            break
    plt.rcParams.update({"axes.unicode_minus": False, "axes.spines.top": False,
                         "axes.spines.right": False, "font.size": 11})
    labels = ["A  仅 DLQR 反馈", "B  DLQR 反馈 + 曲率前馈"]
    colors = ["#b95023", "#006a78"]
    angle = np.linspace(0, np.pi / 2, 300)
    rx = np.r_[0, ENTRY + RADIUS * np.sin(angle), ENTRY + RADIUS]
    ry = np.r_[0, RADIUS * (1 - np.cos(angle)), 82]
    fig, (ax, zoom) = plt.subplots(1, 2, figsize=(10, 4.8), layout="constrained")
    for axis in (ax, zoom):
        for data, label, color in zip(runs, labels, colors):
            axis.plot(data[:, 2], data[:, 3], color=color, label=label, lw=2.6)
        axis.plot(rx, ry, "--", color="#242936", lw=1.1, label="参考路径")
        axis.set(xlabel="全局 X（m）", ylabel="全局 Y（m）", aspect="equal")
        axis.grid(alpha=.18)
    ax.set_title("全程轨迹")
    ax.legend(loc="upper left", fontsize=9)
    zoom.set(xlim=(64, 67), ylim=(14, 17), title="弯中局部放大（两轴等比例）")
    fig.savefig(OUTPUT / "trajectory.png", dpi=170)
    plt.close(fig)

    fig, axes = plt.subplots(2, 1, figsize=(9, 6), sharex=True, layout="constrained")
    for data, label, color in zip(runs, labels, colors):
        axes[0].plot(data[:, 1], 100 * data[:, 5], color=color, label=label)
        axes[1].step(data[:, 1], np.rad2deg(data[:, 10]), where="post", color=color)
    for axis in axes:
        axis.axvspan(ENTRY, EXIT, color="#ddd5c0", alpha=.35, zorder=0)
        axis.grid(alpha=.2)
    axes[0].axvspan(55, 90, color="#a7bba5", alpha=.4, label="弯中统计区间")
    axes[0].set(ylabel="横向误差（cm）", title="入弯、恒曲率与出弯响应（米色为弯道）")
    axes[0].legend(fontsize=9, loc="lower right")
    axes[1].set(xlabel="后轴投影里程 s（m）", ylabel="前轮转角（°）")
    fig.savefig(OUTPUT / "response.png", dpi=170)
    plt.close(fig)


def main():
    OUTPUT.mkdir(exist_ok=True)
    gain, rho = design()
    runs = [simulate(gain, flag) for flag in (False, True)]
    straight = runs[0][:, 1] < ENTRY
    assert np.array_equal(runs[0][straight], runs[1][straight])
    assert abs(runs[0][straight][-1, 5]) < 0.001
    print("K =", gain, "rho =", rho)
    for name, data in zip(("feedback", "feedforward"), runs):
        assert np.isfinite(data).all() and np.all(np.diff(data[:, 1]) > 0)
        np.savetxt(OUTPUT / (name + ".csv"), data, delimiter=",", fmt="%.12g",
                   header=FIELDS, comments="")
        print(name, "mean_m, rms_m, peak_m, peak_s_m, peak_deg, saturated:", metrics(data))
    figures(runs)


def road(x, height):
    """五次换道曲线的高度、一阶和二阶导数；端点与直线二阶连续。"""
    z = np.clip((x - 20) / 42, 0, 1)
    return (height * z**3 * (10 - 15*z + 6*z**2),
            height / 42 * 30*z**2*(1-z)**2,
            height / 42**2 * 60*z*(1-z)*(1-2*z))


def s_run(speed, method, look_time, height=5., initial=-.15):
    # 用弧长查表选择预瞄点；用连续曲线投影算误差，避免网格量化误差。
    grid = np.linspace(-10, 115, 12501)
    h, slope, _ = road(grid, height)
    arc = np.r_[0., np.cumsum(np.hypot(np.diff(grid), np.diff(h)))]
    arc -= np.interp(0., grid, arc)
    gain, _ = design(speed if method == "C" else SPEED)
    x, y, psi, prev = 0., initial, 0., 0.
    rows = []
    for k in range(1000):
        p = x
        for _ in range(5):
            py, dy, ddy = road(p, height)
            p -= ((p-x) + (py-y)*dy) / (1 + dy**2 + (py-y)*ddy)
        py, dy, ddy = road(p, height)
        tangent = np.arctan(dy)
        ey = (y-py)*np.cos(tangent) - (x-p)*np.sin(tangent)
        s = np.interp(p, grid, arc)
        curvature = ddy / (1+dy**2)**1.5
        if method == "A":
            target = np.interp(s + speed*look_time, arc, grid)
            dx, dy_target = target-x, road(target, height)[0]-y
            lateral = -dx*np.sin(psi) + dy_target*np.cos(psi)
            command = np.arctan2(2*WHEELBASE*lateral, dx**2 + dy_target**2)
        else:
            command = np.arctan(WHEELBASE*curvature) - gain @ [ey, psi-tangent]
        target_steer = np.clip(command, -LIMIT, LIMIT)
        max_step = np.deg2rad(40)*DT
        steer = prev + np.clip(target_steer-prev, -max_step, max_step)
        rows.append([k*DT, s, x, y, psi, ey, psi-tangent, curvature, command, steer,
                     np.rad2deg(steer-prev)/DT])
        if s >= 90:
            break
        prev = steer
        dpsi = speed*DT*np.tan(steer)/WHEELBASE
        chord = speed*DT*np.sinc(dpsi/(2*np.pi))
        x += chord*np.cos(psi+dpsi/2)
        y += chord*np.sin(psi+dpsi/2)
        psi += dpsi
    data = np.array(rows)
    assert s >= 90 and np.all(np.diff(data[:, 1]) > 0) and np.isfinite(data).all()
    return data


def s_metrics(data):
    s = np.linspace(0, 90, 901)
    e = 100*np.interp(s, data[:, 1], data[:, 5])
    # 命令及每拍变化率在采样点处更新。
    idx = np.searchsorted(data[:, 1], s, side="right") - 1
    rate = data[idx, 10]
    summary = [np.sqrt(np.mean(e**2)), np.sqrt(np.mean(rate**2)),
               np.max(abs(np.rad2deg(data[idx, 9])))]
    for lo, hi in [(20, 35), (35, 48), (48, 65)]:
        region = (s >= lo) & (s < hi)
        i = np.argmax(abs(e[region]))
        summary.extend([abs(e[region][i]), s[region][i]])
    return summary


def s_experiment():
    folder = OUTPUT / "S弯"
    folder.mkdir(exist_ok=True)
    # 在独立的直线纠偏工况中选前视时间，兼顾误差与转向动作。
    scores = {}
    for tau in (.35, .5, .65, .8, 1.):
        error, rate, *_ = s_metrics(s_run(10., "A", tau, height=0., initial=-.35))
        scores[tau] = (error/5)**2 + (rate/10)**2
    tau = min(scores, key=scores.get)
    print("Pure Pursuit calibration:", scores, "selected:", tau)
    columns = "t_s,s_m,x_m,y_m,psi_rad,ey_m,epsi_rad,kappa_per_m,command_rad,steer_rad,rate_deg_s"
    fig, axes = plt.subplots(3, 2, figsize=(10, 8), layout="constrained", sharex=True)
    summary = []
    for row, speed in enumerate((6, 10, 14)):
        runs = []
        for group, color, style in zip("ABC", ["#a74819","#006d83","#56368a"], ["-","-","--"]):
            d = s_run(speed, group, tau)
            runs.append(d)
            summary.append([speed, group, *s_metrics(d)])
            np.savetxt(folder / f"{group}_{speed}.csv", d, delimiter=",", header=columns,
                       comments="", fmt="%.12g")
            for ax, values in zip(axes[row], [100*d[:, 5], np.rad2deg(d[:, 9])]):
                ax.plot(d[:, 1], values, style, label=group, color=color, lw=1.6)
        if speed == 10:
            assert np.array_equal(runs[1], runs[2])
        for ax in axes[row]:
            ax.axvspan(35, 48, alpha=.15, color="#baa982")
            ax.grid(alpha=.2)
            ax.set_xlim(0, 90)
        axes[row,0].set_ylabel(f"{speed} m/s · 误差（cm）")
        axes[row,1].set_ylabel("前轮转角（°）")
    axes[0,0].set_title("横向误差：阴影为换向段")
    axes[0,1].set_title("实际施加的前轮转角")
    axes[0,0].legend(ncol=3)
    for ax in axes[-1]:
        ax.set_xlabel("参考里程（m）")
    fig.savefig(folder / "comparison.png", dpi=160)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(10, 3), layout="constrained")
    x = np.linspace(0, 90, 500)
    ax.plot(x, road(x, 5.)[0], color="black", ls=":", lw=3, label="参考线")
    for d, label, style in zip(runs, ["A 纯追踪","B 固定增益","C 随速增益"], ["-","-","--"]):
        ax.plot(d[:, 2], d[:, 3], style, label=label)
    ax.set(xlabel="X（m）", ylabel="Y（m）", title="14 m/s 换道轨迹（纵向与横向坐标刻度不同）")
    ax.legend(ncol=4)
    ax.grid(alpha=.2)
    fig.savefig(folder / "path.png", dpi=160)
    plt.close(fig)
    with (folder / "metrics.csv").open("w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out)
        writer.writerow("speed,group,rms_cm,rate_rms_deg_s,steer_peak_deg,entry_cm,entry_s,switch_cm,switch_s,exit_cm,exit_s".split(","))
        writer.writerows(summary)


if __name__ == "__main__":
    main()
    s_experiment()
