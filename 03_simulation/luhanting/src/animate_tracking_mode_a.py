"""Render one controller run. MPL requires Pillow for GIF and FFmpeg for MP4."""
import argparse
from pathlib import Path
from subprocess import CalledProcessError
from tempfile import TemporaryDirectory
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = [
    "SimHei", "Microsoft YaHei", "PingFang SC", "Noto Sans CJK SC", "DejaVu Sans",
]
plt.rcParams["axes.unicode_minus"] = False

from matplotlib.animation import FFMpegWriter, FuncAnimation, PillowWriter
from matplotlib.patches import Polygon
import numpy as np

from vehicle_tracking_comparison import DT, L, LR, LABELS, NAMES, OUT, project_onto_road, simulate
from vehicle_dlqr import road


PLAYBACK_SPEED = 1.0
STEER_VIS_GAIN = 2.5
BODY_LENGTH, BODY_WIDTH = 4.4, 1.85
TRACK_WIDTH, TIRE_LENGTH, TIRE_WIDTH = 1.56, 0.65, 0.24
LANE_WIDTH = 3.5
SPEEDS = (6, 10, 14)
STAGES = ((20, 35, "入弯", "#e8f2fa"), (35, 48, "换向", "#fff1df"), (48, 65, "出弯", "#e9f4eb"))
BLUE, ORANGE, RED = "#0077B6", "#cc620d", "#D62828"


def run_simulation(controller_name: str, speed: float) -> dict:
    """Run the existing plant once and prepare all animation channels."""
    samples = simulate(speed, controller_name)
    t, s, rear_x, rear_y, psi, ey, epsi = samples[:, :7].T
    proj_x, proj_y, _, _ = project_onto_road(rear_x, rear_y)
    return {
        "t": t, "X": rear_x + LR * np.cos(psi), "Y": rear_y + LR * np.sin(psi),
        "psi": psi, "X_r": rear_x, "Y_r": rear_y, "delta": samples[:, 9],
        "e_y": ey, "e_psi": epsi, "s": s, "X_proj": proj_x, "Y_proj": proj_y,
    }


def transform_box(cx: float, cy: float, yaw: float, length: float, width: float) -> np.ndarray:
    """Return four global vertices, ordered around the rectangle."""
    corners = np.array([[1, 1], [-1, 1], [-1, -1], [1, -1]]) * [length / 2, width / 2]
    c, s = np.cos(yaw), np.sin(yaw)
    return corners @ np.array([[c, s], [-s, c]]) + [cx, cy]


def draw_road(ax, min_x, max_x):
    # Extend the straight ends so the moving camera always has road in view.
    x = np.linspace(min_x, max_x, 1600)
    y, slope, _ = road(x, 5.)
    center = np.column_stack((x, y))
    normal = np.column_stack((-slope, np.ones_like(slope))) / np.hypot(1, slope)[:, None]
    left, right = center + LANE_WIDTH / 2 * normal, center - LANE_WIDTH / 2 * normal
    band = np.concatenate((left, right[::-1]))
    ax.fill(*band.T, color="#E8ECEF", zorder=0)
    for edge in (left, right):
        ax.plot(*edge.T, color="#6C757D", lw=1)
    ax.plot(x, y, color="#1D3557", ls="--", lw=1.5)
    for x_mark, label in ((20, "入弯起点"), (35, "换向区"),
                          (48, "出弯区"), (62, "换道终点")):
        height, gradient, _ = road(x_mark, 5.)
        normal = np.array([-gradient, 1.]) / np.hypot(1, gradient)
        point = np.array([x_mark, height])
        tick = point + np.array([-.65, .65])[:, None] * normal
        ax.plot(*tick.T, color="#8998a5", lw=1.4)
        ax.text(*(point - 2.1 * normal), label, fontsize=8, color="#50616c",
                ha="center", va="top", clip_on=True)


def init_figure(data, controller, speed):
    fig = plt.figure(figsize=(12, 7.5), dpi=150)
    layout = fig.add_gridspec(2, 2, height_ratios=[2.2, 1], hspace=.32, wspace=.22)
    ax_map = fig.add_subplot(layout[0, :])
    ax_err = fig.add_subplot(layout[1, 0])
    ax_steer = fig.add_subplot(layout[1, 1])
    ax_map.set_aspect("equal", adjustable="box")
    ax_map.set(xlabel="全局 X (m)", ylabel="全局 Y (m)")
    draw_road(ax_map, np.min(data["X_r"]) - 11, np.max(data["X_r"]) + 26)
    body = Polygon(np.zeros((4, 2)), fc="#4EA8DE", ec="#1D3557", alpha=.75, zorder=5)
    ax_map.add_patch(body)
    tires = [
        Polygon(np.zeros((4, 2)), fc=color, zorder=6)
        for color in ("#212529", "#212529", "#E63946", "#E63946")
    ]
    for tire in tires:
        ax_map.add_patch(tire)
    trail, = ax_map.plot([], [], color=BLUE, lw=1.7, zorder=3)
    offset, = ax_map.plot([], [], color=RED, lw=2, marker="o", ms=3.5, zorder=7)
    hud = ax_map.text(.016, .97, "", transform=ax_map.transAxes, va="top", fontsize=9,
                      zorder=10, bbox={"boxstyle": "round,pad=.45", "fc": "white",
                                       "ec": "#d3dce2", "alpha": .91})

    t = data["t"]
    error, steer = data["e_y"] * 100, np.rad2deg(data["delta"])
    curves = []
    for ax, values, margin, color, label in (
        (ax_err, error, 1.15, BLUE, "横向误差 (cm)"),
        (ax_steer, steer, 1.20, ORANGE, "前轮转角 (°)"),
    ):
        limit = max(1., np.max(np.abs(values)) * margin)
        ax.set(xlim=(t[0], t[-1]), ylim=(-limit, limit), xlabel="时间 (s)", ylabel=label)
        ax.axhline(0, color="#8998a5", ls="--", lw=.8)
        ax.grid(axis="y", alpha=.18)
        for start, end, stage, fill in STAGES:
            left, right = np.interp([start, end], data["s"], t)
            if right > left:
                ax.axvspan(left, right, color=fill, zorder=0)
                ax.text((left + right) / 2, 1.035, stage, transform=ax.get_xaxis_transform(),
                        ha="center", va="bottom", fontsize=8, color="#50616c")
        line, = ax.plot([], [], color=color, lw=1.7)
        dot, = ax.plot([], [], color=RED, marker="o", ms=4, ls="none")
        curves.append((line, dot, values))

    def update(frame):
        x, y, psi, delta = (data[key][frame] for key in ("X_r", "Y_r", "psi", "delta"))
        c, s = np.cos(psi), np.sin(psi)
        body.set_xy(transform_box(x + L / 2 * c, y + L / 2 * s, psi, BODY_LENGTH, BODY_WIDTH))
        for tire, (longitudinal, lateral) in zip(tires, (
            (0., TRACK_WIDTH / 2), (0., -TRACK_WIDTH / 2),
            (L, TRACK_WIDTH / 2), (L, -TRACK_WIDTH / 2),
        )):
            tire.set_xy(transform_box(
                x + c * longitudinal - s * lateral, y + s * longitudinal + c * lateral,
                psi + STEER_VIS_GAIN * delta if longitudinal else psi, TIRE_LENGTH, TIRE_WIDTH,
            ))
        trail.set_data(data["X_r"][:frame+1], data["Y_r"][:frame+1])
        offset.set_data([data["X_proj"][frame], x], [data["Y_proj"][frame], y])
        ax_map.set_xlim(x - 10., x + 25.)
        ax_map.set_ylim(y - 6., y + 6.)
        hud.set_text(
            f"控制器  {controller}  |  车速  {speed:.1f} m/s\n"
            f"时间  {t[frame]:.2f} s  |  里程  {data['s'][frame]:.1f} m\n"
            f"横向误差  {error[frame]:+.2f} cm  |  前轮转角  {steer[frame]:+.2f}°\n"
            f"俯视图前轮偏转放大 {STEER_VIS_GAIN:g} 倍"
        )
        for line, dot, values in curves:
            line.set_data(t[:frame+1], values[:frame+1])
            dot.set_data(t[frame:frame+1], values[frame:frame+1])

    return fig, update


def create_animation(sim_data: dict, output_path: str, playback_speed: float = 1.0, *,
                     controller: str = "四维动力学 DLQR", speed: float = 14.) -> Path:
    """Save a video if FFmpeg works, otherwise save an animated GIF."""
    if not np.isfinite(playback_speed) or playback_speed <= 0:
        raise ValueError("Playback speed must be finite and positive.")
    t = sim_data["t"]
    if len(t) < 2 or not np.allclose(np.diff(t), DT):
        raise ValueError(f"Expected at least two timestamps spaced {DT} s apart.")
    fps = max(1, round(playback_speed / DT))
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig, update = init_figure(sim_data, controller, speed)
    try:
        # Each frame covers [t_k, t_{k+1}); the terminal sample adds no time.
        animation = FuncAnimation(fig, update, frames=len(t)-1, interval=1000 / fps,
                                  blit=False, cache_frame_data=False)
        with TemporaryDirectory(dir=path.parent) as temp:
            if FFMpegWriter.isAvailable():
                try:
                    target = path.with_suffix(".mp4")
                    draft = Path(temp) / target.name
                    animation.save(draft, writer=FFMpegWriter(
                        fps=fps, codec="libx264", extra_args=["-pix_fmt", "yuv420p", "-movflags", "+faststart"]
                    ))
                    draft.replace(target)
                    return target
                except (OSError, CalledProcessError) as exc:
                    warnings.warn(f"FFmpeg export failed, using GIF: {exc}", stacklevel=2)
            target = path.with_suffix(".gif")
            draft = Path(temp) / target.name
            animation.save(draft, writer=PillowWriter(fps=fps))
            draft.replace(target)
            return target
    finally:
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="生成车辆横向轨迹跟踪的单控制器动画")
    parser.add_argument("--controller", choices=NAMES, default="DLQR_dynamic")
    parser.add_argument("--speed", type=int, choices=SPEEDS, default=14, help="纵向车速 (m/s)")
    parser.add_argument("--playback-speed", type=float, default=PLAYBACK_SPEED, help="播放倍率")
    parser.add_argument("--output-dir", type=Path,
                        default=OUT.parents[1] / "video")
    args = parser.parse_args()
    if not np.isfinite(args.playback_speed) or args.playback_speed <= 0:
        parser.error("--playback-speed 必须为有限正数")
    data = run_simulation(args.controller, args.speed)
    label = "四维动力学 DLQR" if args.controller == "DLQR_dynamic" else LABELS[args.controller]
    name = f"tracking_mode_a_{args.controller}_v{args.speed}"
    result = create_animation(data, str(args.output_dir / name), args.playback_speed,
                              controller=label, speed=args.speed)
    print(f"{result}  (simulation: {data['t'][-1]:.2f} s)")


if __name__ == "__main__":
    main()
