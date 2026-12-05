"""用同一组固定参数生成两组核心实验。"""

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy

from landing import (Config, exact_zoh, finite_dre, joseph_step, metrics, simulate,
                     steady_dlqr)


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
PICTURES = ROOT / "pictures"


def write_csv(path, fieldnames, rows):
    with path.open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def trajectory_rows(run, ts):
    rows = []
    cumulative = 0.0
    n = len(run["controls"])
    for step in range(n + 1):
        x = run["states"][step]
        row = dict(k=step, time_s=step * ts, px_m=x[0], vx_m_per_s=x[1],
                   pz_m=x[2], vz_m_per_s=x[3], ux_m_per_s2="", uz_m_per_s2="",
                   state_quadratic="", input_quadratic="",
                   cumulative_stage_half=cumulative, terminal_half="")
        if step < n:
            u = run["controls"][step]
            row.update(ux_m_per_s2=u[0], uz_m_per_s2=u[1],
                       state_quadratic=run["state_cost"][step],
                       input_quadratic=run["input_cost"][step])
            cumulative += 0.5 * (run["state_cost"][step] + run["input_cost"][step])
        else:
            # k=N 只有终端状态和终端代价，没有控制输入或阶段代价。
            row["cumulative_stage_half"] = cumulative
            row["terminal_half"] = 0.5 * run["terminal_cost"]
        rows.append(row)
    return rows


def plot_responses(finite, steady, ts):
    n = len(finite["controls"])
    times = np.arange(n + 1) * ts
    fig, axes = plt.subplots(3, 2, figsize=(11, 10), constrained_layout=True)
    fields = [(0, "Horizontal position $p_x$ (m)"),
              (2, "Height $p_z$ (m)"),
              (1, "Horizontal velocity $v_x$ (m/s)"),
              (3, "Vertical velocity $v_z$ (m/s)")]
    for ax, (column, title) in zip(axes.flat[:4], fields):
        for run, label in ((finite, "Finite horizon"), (steady, "Steady gain")):
            ax.plot(times, run["states"][:, column], label=label, linewidth=2)
        ax.set(xlabel="Time (s)", ylabel=title)
        ax.axhline(0, color="black", linewidth=0.6)
        ax.grid(alpha=0.3)
    for ax, column, title in ((axes[2, 0], 0, "$u_x$ (m/s$^2$)"),
                              (axes[2, 1], 1, "$u_z$ (m/s$^2$)")):
        for run, label in ((finite, "Finite horizon"), (steady, "Steady gain")):
            ax.stairs(run["controls"][:, column], times, baseline=None,
                      label=label, linewidth=1.7)
        ax.set(xlabel="Time (s)", ylabel=title)
        ax.axhline(0, color="black", linewidth=0.6)
        ax.grid(alpha=0.3)
    axes[0, 0].legend(loc="best")
    fig.suptitle("Same model, initial state, horizon and Q/R; cost uses S_land")
    fig.savefig(PICTURES / "controller_comparison.png", dpi=220)
    plt.close(fig)


def plot_planar(finite, steady):
    fig, ax = plt.subplots(figsize=(7, 6), constrained_layout=True)
    for run, label in ((finite, "Finite horizon"), (steady, "Steady gain")):
        states = run["states"]
        ax.plot(states[:, 0], states[:, 2], label=label, linewidth=2)
        ax.scatter(states[-1, 0], states[-1, 2], s=40)
    ax.scatter([0], [0], marker="x", color="black", s=80, label="Target")
    ax.axhline(0, color="gray", linewidth=1)
    ax.set(xlabel="Horizontal offset $p_x$ (m)", ylabel="Height $p_z$ (m)",
           title="Planar landing paths")
    ax.grid(alpha=0.3)
    ax.legend()
    fig.savefig(PICTURES / "planar_trajectory.png", dpi=220)
    plt.close(fig)


def plot_convergence(rows):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), constrained_layout=True)
    for scenario in ("zero", "land", "p_inf"):
        selected = [row for row in rows if row["terminal_weight"] == scenario]
        axes[0].semilogy([r["remaining_steps"] for r in selected],
                         np.maximum([r["p_diff_fro"] for r in selected], 1e-16),
                         marker=".", markersize=3, label=scenario)
        selected_k = selected[:-1]  # m=0 有 P(N)，但没有 K(N)。
        axes[1].semilogy([r["remaining_steps"] for r in selected_k],
                         np.maximum([r["k_diff_fro"] for r in selected_k], 1e-16),
                         marker=".", markersize=3, label=scenario)
    for ax, ylabel in zip(axes, (r"$\|P(k)-P_\infty\|_F$",
                                  r"$\|K(k)-K_\infty\|_F$")):
        ax.set(xlabel="Remaining steps $m=N-k$", ylabel=ylabel)
        ax.grid(alpha=0.3, which="both")
        ax.legend(title="Terminal S")
    fig.suptitle("DRE convergence; plotted floor $10^{-16}$")
    fig.savefig(PICTURES / "riccati_convergence.png", dpi=220)
    plt.close(fig)


def convergence_threshold(rows, scenario, threshold=1e-3):
    selected = sorted((row for row in rows if row["terminal_weight"] == scenario and
                       row["remaining_steps"] >= 1), key=lambda row: row["remaining_steps"])
    for index, row in enumerate(selected):
        if all(later["k_diff_fro"] < threshold for later in selected[index:]):
            return row["remaining_steps"]
    return None


def main():
    RESULTS.mkdir(exist_ok=True)
    PICTURES.mkdir(exist_ok=True)
    config = Config()
    ad, bd = exact_zoh(config.ts)
    p_inf, k_inf = steady_dlqr(ad, bd, config.q, config.r)
    terminal_weights = {"zero": np.zeros((4, 4)),
                        "land": config.s_land, "p_inf": p_inf}
    # 300 步用于观察 DRE 收敛；着陆对照仍使用 60 步。
    solutions = {name: finite_dre(ad, bd, config.q, config.r, s, config.n_convergence)
                 for name, s in terminal_weights.items()}
    p_land_short, k_land_short = finite_dre(ad, bd, config.q, config.r,
                                            config.s_land, config.n)
    finite = simulate(ad, bd, config.x0, k_land_short, config.q,
                      config.r, config.s_land)
    # 两种控制器的代价均采用同一个终端权重。
    steady = simulate(ad, bd, config.x0, np.repeat(k_inf[None], config.n, axis=0),
                      config.q, config.r, config.s_land)
    for label, run in (("finite", finite), ("steady", steady)):
        rows = trajectory_rows(run, config.ts)
        write_csv(RESULTS / f"trajectory_{label}.csv", rows[0].keys(), rows)

    comparison = []
    for label, run in (("finite", finite), ("steady", steady)):
        comparison.append(dict(controller=label, **metrics(run, config.ts, config.s_land)))
    write_csv(RESULTS / "comparison_metrics.csv", comparison[0].keys(), comparison)

    convergence = []
    riccati = []
    for name, (p, k) in solutions.items():
        for step in range(config.n_convergence + 1):
            remaining = config.n_convergence - step
            convergence.append(dict(terminal_weight=name, k=step,
                                    remaining_steps=remaining,
                                    p_diff_fro=float(np.linalg.norm(p[step] - p_inf, "fro")),
                                    k_diff_fro=(float(np.linalg.norm(k[step] - k_inf, "fro"))
                                                if step < config.n_convergence else "")))
            record = dict(terminal_weight=name, k=step, remaining_steps=remaining)
            record.update({f"P{i}{j}": p[step, i, j] for i in range(4) for j in range(4)})
            record.update({f"K{i}{j}": k[step, i, j] if step < config.n_convergence else ""
                           for i in range(2) for j in range(4)})
            riccati.append(record)
    write_csv(RESULTS / "convergence.csv", convergence[0].keys(), convergence)
    write_csv(RESULTS / "riccati_steps.csv", riccati[0].keys(), riccati)
    landing_riccati = []
    for step in range(config.n + 1):
        record = dict(k=step, remaining_steps=config.n - step)
        record.update({f"P{i}{j}": p_land_short[step, i, j]
                       for i in range(4) for j in range(4)})
        record.update({f"K{i}{j}": k_land_short[step, i, j] if step < config.n else ""
                       for i in range(2) for j in range(4)})
        landing_riccati.append(record)
    write_csv(RESULTS / "landing_riccati_steps.csv", landing_riccati[0].keys(),
              landing_riccati)

    plot_responses(finite, steady, config.ts)
    plot_planar(finite, steady)
    plot_convergence(convergence)

    predicted = float(0.5 * config.x0 @ p_land_short[0] @ config.x0)
    dare_step, _ = joseph_step(ad, bd, config.q, config.r, p_inf)
    summary = dict(ts_s=config.ts, n_landing=config.n,
                   n_convergence=config.n_convergence,
                   final_time_s=config.ts * config.n,
                   gravity_m_per_s2=config.gravity, x0=config.x0.tolist(),
                   q=config.q.tolist(), r=config.r.tolist(), s_land=config.s_land.tolist(),
                   a_d=ad.tolist(), b_d=bd.tolist(), p_inf=p_inf.tolist(),
                   k_inf=k_inf.tolist(),
                   dare_residual_fro=float(np.linalg.norm(p_inf - dare_step, "fro")),
                   dare_relative_residual=float(np.linalg.norm(p_inf - dare_step, "fro") /
                                                max(1.0, np.linalg.norm(p_inf, "fro"))),
                   steady_spectral_radius=float(max(abs(np.linalg.eigvals(ad - bd @ k_inf)))),
                   land_predicted_j_n=predicted,
                   land_cost_relative_error=float(abs(finite["total_cost"] - predicted) /
                                                  max(1.0, abs(predicted))),
                   fixed_point_p_max_fro=float(max(np.linalg.norm(p - p_inf, "fro")
                                               for p in solutions["p_inf"][0])),
                   fixed_point_k_max_fro=float(max(np.linalg.norm(k - k_inf, "fro")
                                               for k in solutions["p_inf"][1])),
                   convergence_m_for_k_tol_1e_minus_3={name: convergence_threshold(convergence, name)
                                                        for name in terminal_weights},
                   python_packages=dict(numpy=np.__version__, scipy=scipy.__version__,
                                        matplotlib=matplotlib.__version__))
    (RESULTS / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False),
                                           encoding="utf-8")
    print(json.dumps(dict(comparison_metrics=comparison, numerical_summary={
        key: summary[key] for key in ("dare_relative_residual", "steady_spectral_radius",
                                "land_cost_relative_error", "fixed_point_p_max_fro",
                                "fixed_point_k_max_fro", "convergence_m_for_k_tol_1e_minus_3")}),
        indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
