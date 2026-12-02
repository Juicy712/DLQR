"""Run and save the cart-pole DLQR experiments and static figures."""

import csv
import json
import platform
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Arc, FancyArrowPatch, Rectangle
import numpy as np
import scipy
from scipy.optimize import brentq

from cart_pendulum import (
    PARAMS, Q_BASE, R_BASE, closed_loop_radius, continuous_lqr,
    continuous_matrices, discrete_lqr, exact_zoh_cost, infinite_cost,
    simulate_nonlinear, trajectory_metrics, zoh_matrices,
)


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
PICTURES = ROOT / "pictures"
WEIGHTS = [
    ("low", "低角度权重", 25.0, "#147d92"),
    ("base", "基准角度权重", 100.0, "#df8a31"),
    ("high", "高角度权重", 400.0, "#ac4b63"),
]
WEIGHT_STYLES = ["-", "--", "-."]
SAMPLING_METHODS = [
    ("continuous", "直接采用连续增益", "#ac4b63", "--"),
    ("discrete", "按采样周期设计 DLQR", "#147d92", "-"),
]
INITIAL_ANGLES = [5, 10, 15]
SAMPLING_TIME = 0.05
DURATION = 10.0
FORCE_LIMIT = 10.0


def set_plot_style():
    available = {font.name for font in font_manager.fontManager.ttflist}
    candidates = ["Microsoft YaHei", "SimHei", "Noto Sans CJK SC", "WenQuanYi Zen Hei"]
    chosen = next((name for name in candidates if name in available), "DejaVu Sans")
    plt.rcParams.update({
        "font.sans-serif": [chosen], "axes.unicode_minus": False,
        "font.size": 11, "axes.titlesize": 12, "axes.labelsize": 10,
        "figure.facecolor": "white", "axes.facecolor": "#fbfcfd",
        "axes.edgecolor": "#cbd5dd", "grid.color": "#dbe3e8",
        "grid.linestyle": ":", "grid.alpha": 0.85,
        "savefig.facecolor": "white",
    })
    return chosen


def write_rows(path, rows, fieldnames):
    with path.open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def save_trajectory(path, run):
    data = np.column_stack((run["time"], run["state"], run["force"]))
    np.savetxt(path, data, delimiter=",", fmt="%.10g", comments="",
               header="time_s,cart_m,cart_velocity_m_s,angle_rad,angular_velocity_rad_s,force_N")


def settling_band(ax, band, label=None):
    ax.axhspan(-band, band, color="#a9cfbe", alpha=0.35, label=label)
    for edge in (-band, band):
        ax.axhline(edge, color="#78998c", lw=0.8, ls=":", zorder=1)


def draw_model(path):
    fig, ax = plt.subplots(figsize=(8.4, 4.0))
    ax.set_xlim(-1.25, 1.35)
    ax.set_ylim(-0.28, 1.05)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.plot([-1.1, 1.15], [0, 0], color="#7d8e9b", lw=2)
    ax.add_patch(Rectangle((-0.35, 0.03), 0.7, 0.22, facecolor="#2186a0",
                           edgecolor="#176079", linewidth=1.5))
    for wheel in [-0.22, 0.22]:
        ax.add_patch(plt.Circle((wheel, 0.02), 0.055, color="#34485a"))
    pivot = np.array([0.0, 0.25])
    phi = np.deg2rad(22)
    tip = pivot + np.array([-0.62 * np.sin(phi), 0.62 * np.cos(phi)])
    com = (tip + pivot) / 2
    ax.plot([pivot[0], tip[0]], [pivot[1], tip[1]], lw=6, color="#d77938",
            solid_capstyle="round")
    ax.scatter(*pivot, s=48, color="#34485a", zorder=4)
    ax.scatter(*com, s=58, color="#ac4b63", zorder=4)
    ax.plot([0, 0], [pivot[1], 0.92], "--", lw=1.2, color="#9aaab5")
    ax.add_patch(Arc(tuple(pivot), 0.32, 0.32, theta1=90, theta2=112,
                     color="#ac4b63", lw=1.7))
    ax.text(0.025, 0.42, r"$\phi$", color="#ac4b63", fontsize=16)
    ax.annotate("摆杆质心\n" + r"质量 $m$，距支点 $l$", xy=com,
                xytext=(-1.06, 0.48), va="center", color="#34485a",
                arrowprops={"arrowstyle": "-", "color": "#7d8e9b", "shrinkB": 5})
    ax.text(0.21, 0.33, r"小车 $M$", color="#34485a")
    ax.add_patch(FancyArrowPatch((0.42, 0.17), (0.94, 0.17), arrowstyle="-|>",
                                 mutation_scale=15, color="#147d92", lw=2.2))
    ax.text(0.72, 0.23, r"$u$（水平力）", color="#147d92")
    ax.annotate(r"$x$ 正方向", xy=(0.98, -0.12), xytext=(0.34, -0.12),
                arrowprops={"arrowstyle": "->", "color": "#647784"},
                color="#647784", va="center")
    ax.text(-1.06, 0.78, "竖直向上为平衡点\n正角度向左倾斜", fontsize=10,
            color="#4a5c69", linespacing=1.5)
    fig.suptitle("小车倒立摆的状态与控制输入", fontweight="bold", color="#17334a", y=0.97)
    fig.savefig(path, dpi=190, bbox_inches="tight")
    plt.close(fig)


def draw_responses(path, runs):
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 7.2), sharex=True)
    for (key, label, qphi, color), style in zip(WEIGHTS, WEIGHT_STYLES):
        run = runs[(key, 10)]
        t, state = run["time"], run["state"]
        show = t <= 5.0 + 1e-9
        short = f"{label}（{qphi:g}）"
        axes[0, 0].plot(t[show], np.rad2deg(state[show, 2]), style,
                        color=color, lw=2, label=short)
        axes[0, 1].plot(t[show], state[show, 0], style, color=color, lw=2)
        steps = np.arange(len(run["command"])) * SAMPLING_TIME
        mask = steps <= 5
        axes[1, 0].step(steps[mask], run["command"][mask], where="post",
                        color=color, ls=style, lw=1.8)
        axes[1, 1].plot(t[show], np.rad2deg(state[show, 3]), style, color=color, lw=2)
    settling_band(axes[0, 0], 0.5, "调节带")
    settling_band(axes[0, 1], 0.01)
    axes[1, 0].axhline(FORCE_LIMIT, ls="--", lw=0.8, color="#a8b5bd")
    axes[1, 0].axhline(-FORCE_LIMIT, ls="--", lw=0.8, color="#a8b5bd")
    settings = [
        ("摆角变化", "摆角 φ（°）"), ("小车位移", "小车位置 x（m）"),
        ("采样保持的控制力", "水平力 u（N）"), ("摆角速度", "角速度（°/s）"),
    ]
    for ax, (title, ylabel) in zip(axes.flat, settings):
        ax.set_title(title, loc="left", fontweight="bold")
        ax.set_ylabel(ylabel)
        ax.grid(True)
        ax.axhline(0, color="#96a7b3", lw=0.7)
    for ax in axes[1]:
        ax.set_xlabel("时间（s）")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=4, frameon=False,
               bbox_to_anchor=(0.5, 0.885), fontsize=9)
    fig.suptitle("不同角度权重下的非线性响应", fontsize=16, fontweight="bold",
                 color="#17334a", y=0.985)
    fig.text(0.5, 0.935, "初始倾角 10°  ·  采样周期 0.05 s  ·  力限制 ±10 N",
             ha="center", color="#647784", fontsize=10)
    fig.tight_layout(rect=(0.02, 0.02, 0.98, 0.84))
    fig.savefig(path, dpi=190)
    plt.close(fig)


def draw_metrics(path, metric_map):
    fig, grid = plt.subplots(2, 2, figsize=(11.8, 7.6))
    axes = grid.ravel()
    xs = np.arange(len(INITIAL_ANGLES))
    width = 0.24
    panels = [
        ("settling_s", "摆角调节至 ±0.5°", "调节时间（s）", 2),
        ("cart_settling_s", "小车回到原点 ±1 cm", "回位时间（s）", 2),
        ("max_cart_m", "小车最大位移", "位移绝对峰值（m）", 3),
        ("peak_force_N", "控制力峰值", "力绝对峰值（N）", 2),
    ]
    for i, (key, label, _, color) in enumerate(WEIGHTS):
        for ax, (metric, _, _, precision) in zip(axes, panels):
            values = [metric_map[(key, angle)][metric] for angle in INITIAL_ANGLES]
            bars = ax.bar(xs + (i - 1)*width, values, width, color=color, label=label,
                          edgecolor="white", linewidth=0.6)
            for bar, value in zip(bars, values):
                ax.text(bar.get_x()+bar.get_width()/2, bar.get_height(),
                        f"{value:.{precision}f}",
                        ha="center", va="bottom", fontsize=8, color="#425766")
    for ax, (_, title, ylabel, _) in zip(axes, panels):
        ax.set_title(title, loc="left", fontweight="bold")
        ax.set_ylabel(ylabel)
        ax.set_xticks(xs, [f"{angle}°" for angle in INITIAL_ANGLES])
        ax.set_xlabel("初始倾角")
        ax.grid(axis="y")
        ax.set_axisbelow(True)
        ax.set_ylim(0, ax.get_ylim()[1]*1.12)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.925),
               ncol=3, frameon=False, fontsize=9)
    fig.suptitle("三组权重与三个初始倾角的定量比较", fontsize=15,
                 fontweight="bold", color="#17334a", y=0.99)
    fig.tight_layout(rect=(0.02, 0.01, 0.98, 0.88))
    fig.savefig(path, dpi=190)
    plt.close(fig)


def sampling_design(A, B, Ts):
    Ad, Bd = zoh_matrices(A, B, Ts)
    Qd, Nd, Rd = exact_zoh_cost(A, B, Q_BASE, R_BASE, Ts)
    Kd, _ = discrete_lqr(Ad, Bd, Qd, Rd, Nd)
    return Ad, Bd, Qd, Nd, Rd, Kd


def sampling_analysis(A, B):
    Kc, _ = continuous_lqr(A, B, Q_BASE, R_BASE)
    x0 = np.array([0.0, 0.0, np.deg2rad(10.0), 0.0])
    rows = []
    for Ts in np.arange(0.005, 0.12001, 0.0025):
        Ts = float(round(Ts, 5))
        Ad, Bd, Qd, Nd, Rd, Kd = sampling_design(A, B, Ts)
        continuous_cost = infinite_cost(Ad, Bd, Qd, Nd, Rd, Kc, x0)
        discrete_cost = infinite_cost(Ad, Bd, Qd, Nd, Rd, Kd, x0)
        rows.append({
            "Ts_s": Ts,
            "rho_continuous_gain": closed_loop_radius(Ad, Bd, Kc),
            "rho_discrete_gain": closed_loop_radius(Ad, Bd, Kd),
            "J_continuous_gain": continuous_cost,
            "J_discrete_gain": discrete_cost,
            "cost_ratio": continuous_cost / discrete_cost,
        })

    def boundary(Ts):
        Ad, Bd = zoh_matrices(A, B, Ts)
        return closed_loop_radius(Ad, Bd, Kc) - 1.0

    bracket = next((a["Ts_s"], b["Ts_s"]) for a, b in zip(rows, rows[1:])
                   if a["rho_continuous_gain"] < 1 <= b["rho_continuous_gain"])
    crossing = float(brentq(boundary, *bracket, xtol=1e-12))
    return rows, crossing, Kc


def draw_sampling(path, rows, boundary):
    t = np.array([r["Ts_s"] for r in rows]) * 1000
    rho_c = np.array([r["rho_continuous_gain"] for r in rows])
    rho_d = np.array([r["rho_discrete_gain"] for r in rows])
    ratio = np.array([r["cost_ratio"] for r in rows])
    fig, axes = plt.subplots(1, 2, figsize=(12.1, 4.65))
    for rho, (_, label, color, style) in zip((rho_c, rho_d), SAMPLING_METHODS):
        axes[0].plot(t, rho, style, color=color, lw=2.2, label=label)
    axes[0].axhline(1, color="#455a69", ls="--", lw=1.0, label="单位圆边界")
    axes[0].axvline(boundary*1000, color="#aab7c0", ls=":", lw=1.3)
    axes[0].set_ylim(0, 3.2)
    axes[0].set_ylabel("采样闭环谱半径")
    axes[0].set_title("线性闭环稳定性", loc="left", fontweight="bold")
    axes[0].legend(frameon=False, fontsize=9, loc="upper left")
    axes[0].text(boundary*1000+2, 2.66, f"临界约 {boundary*1000:.1f} ms",
                 color="#596c79", fontsize=9)
    mask = np.isfinite(ratio)
    axes[1].plot(t[mask], ratio[mask], color="#d47f31", lw=2.2)
    axes[1].axhline(1, color="#147d92", ls="--", lw=1.0)
    axes[1].set_yscale("log")
    axes[1].set_ylabel("连续增益代价 / 离散最优代价")
    axes[1].set_title("共同连续代价下的稳定区比较", loc="left", fontweight="bold")
    axes[1].text(0.98, 0.83, "失稳后不再绘制代价比", transform=axes[1].transAxes,
                 ha="right", va="top", fontsize=9, color="#647784")
    for ax in axes:
        ax.set_xlabel("采样周期（ms）")
        ax.grid(True, which="both")
        ax.set_xlim(5, 120)
    fig.suptitle("采样周期与闭环表现：两种设计方法", fontsize=15,
                 fontweight="bold", color="#17334a", y=0.99)
    fig.text(0.5, 0.91, "线性模型  ·  零阶保持  ·  无输入限幅  ·  初始摆角 10°",
             ha="center", color="#647784", fontsize=10)
    fig.tight_layout(rect=(0.02, 0.01, 0.98, 0.87))
    fig.savefig(path, dpi=190)
    plt.close(fig)


def sampling_nonlinear(A, B, Kc):
    """Compare both designs on the same limited nonlinear plant."""
    runs, rows = {}, []
    for ms in (50, 80):
        Ts = ms / 1000
        *_, Kd = sampling_design(A, B, Ts)
        for (key, _, _, _), K in zip(SAMPLING_METHODS, (Kc, Kd)):
            run = simulate_nonlinear(K, 10, Ts, DURATION, FORCE_LIMIT,
                                     substeps=ms // 10)
            runs[(ms, key)] = run
            save_trajectory(RESULTS / f"sampling_{key}_{ms}ms.csv", run)
            last_two_seconds = run["time"] >= 8 - 1e-12
            angle = np.rad2deg(run["state"][last_two_seconds, 2])
            rows.append({
                "sampling_ms": ms,
                "method": key,
                **trajectory_metrics(run),
                "last_2s_peak_angle_deg": float(np.max(np.abs(angle))),
            })
    write_rows(RESULTS / "sampling_nonlinear_metrics.csv", rows, list(rows[0]))
    return runs


def draw_sampling_nonlinear(path, runs):
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 6.8), sharex=True, sharey="row")
    for col, ms in enumerate((50, 80)):
        angle_ax, force_ax = axes[:, col]
        settling_band(angle_ax, 0.5)
        for key, label, color, style in SAMPLING_METHODS:
            run = runs[(ms, key)]
            angle_ax.plot(run["time"], np.rad2deg(run["state"][:, 2]), style,
                          color=color, label=label, lw=1.8)
            edges = np.arange(len(run["command"]) + 1) * run["sampling_time"]
            force_ax.stairs(run["command"], edges, color=color, ls=style, lw=1.4,
                            baseline=None)
        for level in (-FORCE_LIMIT, FORCE_LIMIT):
            force_ax.axhline(level, color="#7f919c", ls=":", lw=0.9)
        angle_ax.set_title(f"采样周期 {ms} ms", loc="left", fontweight="bold")
        force_ax.set_xlabel("时间（s）")
    axes[0, 0].set_ylabel("摆角 φ（°）")
    axes[1, 0].set_ylabel("水平力 u（N）")
    for ax in axes.ravel():
        ax.grid(True)
        ax.set_xlim(0, 10)
        ax.set_axisbelow(True)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.89),
               ncol=2, frameon=False, fontsize=10)
    fig.suptitle("采样周期变化下的非线性响应", fontsize=16,
                 fontweight="bold", color="#17334a", y=0.985)
    fig.text(0.5, 0.93, "初始倾角 10°  ·  推力限幅 ±10 N", ha="center", color="#647784")
    fig.tight_layout(rect=(0.02, 0.01, 0.98, 0.83))
    fig.savefig(path, dpi=190)
    plt.close(fig)


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    PICTURES.mkdir(parents=True, exist_ok=True)
    font = set_plot_style()
    A, B = continuous_matrices()
    Ad, Bd = zoh_matrices(A, B, SAMPLING_TIME)
    runs, metric_map, metric_rows, gains, radii = {}, {}, [], {}, {}
    for key, _, qphi, _ in WEIGHTS:
        Q = Q_BASE.copy()
        Q[2, 2] = qphi
        K, _ = discrete_lqr(Ad, Bd, Q, R_BASE)
        gains[key] = K.ravel().tolist()
        radii[key] = closed_loop_radius(Ad, Bd, K)
        for angle in INITIAL_ANGLES:
            run = simulate_nonlinear(K, angle, SAMPLING_TIME, DURATION, FORCE_LIMIT)
            runs[(key, angle)] = run
            metrics = trajectory_metrics(run)
            metric_map[(key, angle)] = metrics
            metric_rows.append({"weight": key, "q_phi": qphi, "initial_angle_deg": angle, **metrics})
            save_trajectory(RESULTS / f"trajectory_{key}_{angle}deg.csv", run)
    write_rows(RESULTS / "weight_metrics.csv", metric_rows, list(metric_rows[0]))
    sampling_rows, boundary, Kc = sampling_analysis(A, B)
    write_rows(RESULTS / "sampling_metrics.csv", sampling_rows, list(sampling_rows[0]))
    nonlinear_runs = sampling_nonlinear(A, B, Kc)
    draw_model(PICTURES / "cart_pendulum_model.png")
    draw_responses(PICTURES / "weight_responses.png", runs)
    draw_metrics(PICTURES / "weight_metrics.png", metric_map)
    draw_sampling(PICTURES / "sampling_comparison.png", sampling_rows, boundary)
    draw_sampling_nonlinear(PICTURES / "sampling_nonlinear.png", nonlinear_runs)
    metadata = {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "matplotlib": matplotlib.__version__,
        "plot_font": font,
        "A_c": A.tolist(), "B_c": B.tolist(),
        "A_d_at_0.05s": Ad.tolist(), "B_d_at_0.05s": Bd.tolist(),
        "continuous_gain": Kc.ravel().tolist(),
        "weight_gains": gains,
        "weight_spectral_radii": radii,
        "emulated_linear_critical_sampling_s": boundary,
        "parameters": vars(PARAMS),
    }
    (RESULTS / "model_summary.json").write_text(
        json.dumps(metadata, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(f"已生成 13 组非线性响应与 5 张图。线性闭环临界采样周期约 {boundary*1000:.3f} ms。")
    print(f"输出目录：{ROOT}")


if __name__ == "__main__":
    main()
