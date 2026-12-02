"""Render synchronized animations from the nonlinear simulation CSVs."""

import matplotlib
matplotlib.use("Agg")
import matplotlib.animation as animation
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

from run_experiments import ROOT, WEIGHTS, set_plot_style


def render_comparison(cases, title, subtitle, filename, duration, fps, show_trace=False):
    traces = [np.genfromtxt(ROOT / "results" / filename, delimiter=",", names=True)
              for filename, _, _, _ in cases]
    time = traces[0]["time_s"]
    if any(not np.array_equal(time, trace["time_s"]) for trace in traces[1:]):
        raise ValueError("Comparison traces must share a time grid.")
    frames = np.arange(round(duration * fps) + 1) / fps
    indices = np.searchsorted(time, frames - 1e-9)
    if indices[-1] >= len(time) or not np.allclose(time[indices], frames, atol=1e-9, rtol=0):
        raise ValueError("Animation frame times must align with the simulation time grid.")

    fig = plt.figure(figsize=(9.6, 5.7) if show_trace else (11.7, 4.0))
    grid = fig.add_gridspec(2 if show_trace else 1, len(cases),
                            height_ratios=[2.1, 1] if show_trace else None, hspace=.37)
    artists = []
    for column, ((_, label, detail, color), trace) in enumerate(zip(cases, traces)):
        ax = fig.add_subplot(grid[0, column])
        ax.set_xlim(-0.75, 0.75)
        ax.set_ylim(-0.16, 0.83)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.plot([-0.71, 0.71], [0, 0], color="#b3c0c8", lw=1.5)
        ax.plot([0, 0], [0.01, 0.79], ls=":", color="#d2dce1", lw=1)
        cart = Rectangle((-0.14, 0.03), 0.28, 0.12, facecolor=color,
                         edgecolor="#354a59", linewidth=1, zorder=3)
        ax.add_patch(cart)
        rod, = ax.plot([], [], lw=5, color="#d47d3c", solid_capstyle="round")
        pivot, = ax.plot([], [], "o", color="#354a59", markersize=5)
        force = ax.annotate("", xy=(0, 0), xytext=(0, 0),
                            arrowprops={"arrowstyle": "->", "lw": 2, "color": "#ac4b63"})
        value = ax.text(0.5, 0.04, "", transform=ax.transAxes, ha="center",
                        fontsize=10, color="#425766")
        ax.set_title(f"{label}\n{detail}", fontsize=11,
                     fontweight="bold", color="#17334a", pad=8)
        artists.append((cart, rod, pivot, force, value, trace))

    if show_trace:
        graph = fig.add_subplot(grid[1, :])
        graph.axhspan(-0.5, 0.5, color="#dceadd", alpha=.85, label="±0.5° 容差带")
        markers = []
        for (_, label, _, color), trace in zip(cases, traces):
            angle = np.rad2deg(trace["angle_rad"])
            graph.plot(time, angle, color=color, lw=1.4, label=label)
            marker, = graph.plot([], [], "o", color=color, mec="white", ms=5.5, zorder=5)
            markers.append((marker, angle))
        cursor = graph.axvline(0, color="#647784", lw=1, ls="--")
        graph.set(xlim=(0, duration), ylim=(-6, 11), ylabel="摆角 (°)", xlabel="时间 (s)")
        graph.set_yticks([-5, 0, 5, 10])
        graph.grid(axis="y")
        graph.legend(loc="upper right", ncols=3, frameon=False, fontsize=9)

    clock = fig.text(0.5, 0.90, "", ha="center", color="#647784", fontsize=10)
    fig.suptitle(title, fontsize=15,
                 fontweight="bold", color="#17334a", y=0.99)
    fig.text(0.5, 0.016, "相同空间比例  ·  红箭头表示控制力方向与大小",
             ha="center", fontsize=10, color="#647784")
    fig.subplots_adjust(left=0.08 if show_trace else 0.04, right=0.96,
                        bottom=0.14 if show_trace else 0.16, top=0.80, wspace=0.12)

    def update(index):
        for cart, rod, pivot, force, value, trace in artists:
            row = trace[index]
            x = float(row["cart_m"])
            phi = float(row["angle_rad"])
            u = float(row["force_N"])
            pivot_x, pivot_y = x, 0.15
            tip_x = pivot_x - 0.60 * np.sin(phi)
            tip_y = pivot_y + 0.60 * np.cos(phi)
            cart.set_x(x - 0.14)
            rod.set_data([pivot_x, tip_x], [pivot_y, tip_y])
            pivot.set_data([pivot_x], [pivot_y])
            force.xy = (x + 0.048 * u, 0.08)
            force.set_position((x, 0.08))
            force.set_visible(abs(u) >= 0.01)
            value.set_text(f"摆角 {np.rad2deg(phi):+.2f}°   力 {u:+.2f} N")
        if show_trace:
            cursor.set_xdata([time[index], time[index]])
            for marker, angle in markers:
                marker.set_data([time[index]], [angle[index]])
        clock.set_text(f"{subtitle}  ·  时间 {time[index]:.2f} s")
        return []

    anim = animation.FuncAnimation(fig, update, frames=indices, interval=1000/fps, blit=False)
    out_path = ROOT / "video" / filename
    out_path.parent.mkdir(exist_ok=True, parents=True)
    anim.save(out_path, writer=animation.PillowWriter(fps=fps), dpi=90 if show_trace else 100)
    plt.close(fig)
    print(f"已生成：{out_path}")


def main():
    set_plot_style()
    weights = [(f"trajectory_{key}_10deg.csv", label, rf"$q_\phi$ = {qphi:g}", color)
               for key, label, qphi, color in WEIGHTS]
    render_comparison(weights, "不同权重下的小车倒立摆响应", "初始倾角 10°",
                      "weight_comparison_10deg.gif", duration=6, fps=10)
    sampling = [
        ("sampling_continuous_80ms.csv", "沿用连续 LQR 增益", "摆角持续振荡", "#b45b43"),
        ("sampling_discrete_80ms.csv", "直接设计 DLQR", "摆角回到容差带", "#367d79"),
    ]
    render_comparison(sampling, "80 ms 采样下的两种数字实现", "初始倾角 10°  ·  推力限幅 ±10 N",
                      "sampling_comparison_80ms.gif", duration=10, fps=25, show_trace=True)


if __name__ == "__main__":
    main()
