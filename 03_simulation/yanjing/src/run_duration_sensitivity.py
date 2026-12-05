"""固定模型参数，对比 4、6、8 秒的有限时域与稳态 DLQR。"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from landing import Config, exact_zoh, finite_dre, metrics, simulate, steady_dlqr
from run_experiments import trajectory_rows, write_csv


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
PICTURES = ROOT / "pictures"
HORIZONS = (40, 60, 80)


def duration_metrics(n, controller, run, ts, s_land, predicted=""):
    values = metrics(run, ts, s_land)
    # 沿用核心指标的计算结果，仅将旧字段名转换为扩展 CSV 字段名。
    min_height = values.pop("min_preterminal_height_m")
    below_ground = values.pop("preterminal_below_ground")
    return dict(n_steps=n, duration_s=n * ts, controller=controller,
                terminal_pz_m=float(run["states"][-1, 2]),
                **values, min_zoh_height_m=min_height,
                zoh_below_ground=below_ground,
                predicted_optimal_j_n=predicted,
                optimal_cost_relative_error=(
                    abs(run["total_cost"] - predicted) / abs(predicted)
                    if controller == "finite" else ""))


def plot_responses(runs, ts):
    fig, axes = plt.subplots(4, 3, figsize=(15.5, 9), constrained_layout=True)
    fields = ((0, r"Horizontal offset $p_x$ (m)"),
              (2, r"Height $p_z$ (m)"),
              (3, r"Vertical speed $v_z$ (m/s)"))
    for column, n in enumerate(HORIZONS):
        times = np.arange(n + 1) * ts
        axes[0, column].set_title(f"{n*ts:g} s  |  N={n}", fontsize=13)
        for controller, label, color in (("finite", "Finite horizon", "#1565a7"),
                                         ("steady", "Steady gain", "#e17820")):
            run = runs[(n, controller)]
            for row, (state_index, _) in enumerate(fields):
                axes[row, column].plot(times, run["states"][:, state_index],
                                       color=color, linewidth=2, label=label)
            axes[3, column].stairs(run["controls"][:, 1], times, baseline=None,
                                   color=color, linewidth=1.7, label=label)
        for row in range(4):
            ax = axes[row, column]
            ax.axhline(0, color="black", linewidth=0.65)
            ax.grid(alpha=0.25)
            ax.set_xlabel("Time (s)")
        for row, (_, label) in enumerate(fields):
            axes[row, column].set_ylabel(label)
        axes[3, column].set_ylabel(r"Vertical net acceleration $u_z$ (m/s$^2$)")
    axes[0, 0].legend(loc="best", fontsize=9)
    finite_end = runs[(80, "finite")]["states"][-1, 2]
    steady_end = runs[(80, "steady")]["states"][-1, 2]
    axes[1, 2].text(0.97, 0.93,
                    f"8 s height (below ground):\n"
                    f"Finite: {finite_end:.6f} m\nSteady: {steady_end:.6f} m",
                    transform=axes[1, 2].transAxes, ha="right", va="top",
                    color="#a52834", fontsize=9,
                    bbox=dict(facecolor="white", edgecolor="#a52834", alpha=0.95))
    fig.suptitle("Landing deadline sensitivity: same model, x0, Ts, Q, R and S_land",
                 fontsize=16)
    fig.savefig(PICTURES / "duration_responses.png", dpi=220)
    plt.close(fig)


def plot_metrics_table(rows):
    headers = ("Time", "Controller", "|px| m", "|pz| m", "vz m/s",
               "Peak |u| m/s²", "ΣuᵀRu", "J_N", "Min pz [0,T] m", "pz<0")
    body = []
    for row in rows:
        body.append((f"{row['duration_s']:g} s", row["controller"],
                     f"{row['terminal_px_abs_m']:.4f}",
                     f"{row['terminal_pz_abs_m']:.4f}",
                     f"{row['terminal_vz_m_per_s']:.4f}",
                     f"{row['peak_net_accel_inf_m_per_s2']:.3f}",
                     f"{row['input_quadratic_sum']:.2f}",
                     f"{row['j_n']:.2f}",
                     f"{row['min_zoh_height_m']:.4f}",
                     "YES" if row["zoh_below_ground"] else "NO"))
    fig, ax = plt.subplots(figsize=(16, 4), constrained_layout=True)
    ax.axis("off")
    table = ax.table(cellText=body, colLabels=headers, cellLoc="center",
                     colWidths=[0.07, 0.11, 0.085, 0.085, 0.09, 0.13,
                                0.10, 0.10, 0.10, 0.07],
                     bbox=[0.01, 0.08, 0.98, 0.78])
    table.auto_set_font_size(False)
    table.set_fontsize(10)
    for (row, column), cell in table.get_celld().items():
        cell.set_edgecolor("#d1d9e0")
        cell.set_linewidth(0.6)
        if row == 0:
            cell.set_facecolor("#173b5c")
            cell.get_text().set_color("white")
            cell.get_text().set_weight("bold")
        elif row % 2 == 1:
            cell.set_facecolor("#eaf3fa")
    fig.suptitle("Deadline comparison | same S_land used to evaluate both controllers",
                 fontsize=16)
    fig.savefig(PICTURES / "duration_metrics_table.png", dpi=220)
    plt.close(fig)


def main():
    config = Config()
    if config.ts != 0.1 or config.n != 60:
        raise ValueError("This fixed-parameter extension requires Ts=0.1 s and the 6 s base case.")
    RESULTS.mkdir(exist_ok=True)
    PICTURES.mkdir(exist_ok=True)
    ad, bd = exact_zoh(config.ts)
    _, k_inf = steady_dlqr(ad, bd, config.q, config.r)
    runs = {}
    metric_rows = []
    for n in HORIZONS:
        # 每个截止时间重新计算有限时域增益，稳态增益则保持相同。
        p, k = finite_dre(ad, bd, config.q, config.r, config.s_land, n)
        gains = {"finite": k, "steady": np.repeat(k_inf[None], n, axis=0)}
        predicted = float(0.5 * config.x0 @ p[0] @ config.x0)
        for controller, gain_sequence in gains.items():
            run = simulate(ad, bd, config.x0, gain_sequence,
                           config.q, config.r, config.s_land)
            runs[(n, controller)] = run
            rows = trajectory_rows(run, config.ts)
            write_csv(RESULTS / f"duration_{n}_{controller}.csv", rows[0].keys(), rows)
            metric_rows.append(duration_metrics(n, controller, run, config.ts,
                                                config.s_land,
                                                predicted if controller == "finite" else ""))
    write_csv(RESULTS / "duration_metrics.csv", metric_rows[0].keys(), metric_rows)
    plot_responses(runs, config.ts)
    plot_metrics_table(metric_rows)
    for row in metric_rows:
        print(f"N={row['n_steps']:2d} {row['controller']:6s} "
              f"|px|={row['terminal_px_abs_m']:.6f} m, "
              f"|pz|={row['terminal_pz_abs_m']:.6f} m, "
              f"vz={row['terminal_vz_m_per_s']:.6f} m/s, "
              f"peak={row['peak_net_accel_inf_m_per_s2']:.6f} m/s^2, "
              f"sum(uRu)={row['input_quadratic_sum']:.6f}, "
              f"J={row['j_n']:.6f}, "
              f"min_z={row['min_zoh_height_m']:.6f} m, "
              f"below_ground={row['zoh_below_ground']}")


if __name__ == "__main__":
    main()
