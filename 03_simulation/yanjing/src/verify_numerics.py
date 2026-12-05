"""独立核验代数关系、最优性及导出数据。"""

import csv
import json
from pathlib import Path

import numpy as np
from landing import Config, exact_zoh, finite_dre, simulate, steady_dlqr


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"


def load_csv(name):
    with (RESULTS / name).open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def assert_near(actual, expected, atol=1e-9, rtol=1e-9):
    np.testing.assert_allclose(actual, expected, atol=atol, rtol=rtol)


def open_loop_cost(ad, bd, x0, controls, q, r, s):
    x = x0.copy()
    total = 0.0
    for u in controls:
        total += 0.5 * (x @ q @ x + u @ r @ u)
        x = ad @ x + bd @ u
    return float(total + 0.5 * x @ s @ x)


def verify_trajectory_csv(name, run, ts, filename=None):
    rows = load_csv(filename or f"trajectory_{name}.csv")
    n = len(run["controls"])
    assert len(rows) == n + 1
    for step, row in enumerate(rows):
        assert int(row["k"]) == step
        assert_near(float(row["time_s"]), step * ts)
        assert_near([float(row[key]) for key in
                     ("px_m", "vx_m_per_s", "pz_m", "vz_m_per_s")],
                    run["states"][step])
        if step < n:
            assert_near([float(row["ux_m_per_s2"]), float(row["uz_m_per_s2"])],
                        run["controls"][step])
            assert_near(float(row["state_quadratic"]), run["state_cost"][step])
            assert_near(float(row["input_quadratic"]), run["input_cost"][step])
        else:
            assert row["ux_m_per_s2"] == row["uz_m_per_s2"] == ""
            assert row["state_quadratic"] == row["input_quadratic"] == ""
            assert_near(float(row["terminal_half"]), 0.5 * run["terminal_cost"])
            assert_near(float(row["cumulative_stage_half"]) +
                        float(row["terminal_half"]), run["total_cost"])
    return rows


def verify_duration_extension(c, ad, bd, k_inf):
    """核对各轨迹的状态方程、代价及 6 秒基线。"""
    metric_rows = load_csv("duration_metrics.csv")
    assert len(metric_rows) == 6
    baseline = load_csv("comparison_metrics.csv")
    relative_errors = {}
    for n in (40, 60, 80):
        p, k = finite_dre(ad, bd, c.q, c.r, c.s_land, n)
        assert_near(p[-1], c.s_land)
        predicted = float(0.5 * c.x0 @ p[0] @ c.x0)
        runs = {}
        for controller, gains in (("finite", k),
                                  ("steady", np.repeat(k_inf[None], n, axis=0))):
            run = simulate(ad, bd, c.x0, gains, c.q, c.r, c.s_land)
            runs[controller] = run
            filename = f"duration_{n}_{controller}.csv"
            rows = verify_trajectory_csv(controller, run, c.ts, filename)
            assert len(rows) == n + 1
            assert_near([float(rows[0][key]) for key in
                         ("px_m", "vx_m_per_s", "pz_m", "vz_m_per_s")], c.x0)
            states = np.array([[float(row[key]) for key in
                                ("px_m", "vx_m_per_s", "pz_m", "vz_m_per_s")]
                               for row in rows])
            controls = np.array([[float(row[key]) for key in
                                  ("ux_m_per_s2", "uz_m_per_s2")]
                                 for row in rows[:-1]])
            # 直接用 CSV 重算，与仿真和导出函数的实现分开核验。
            assert_near(states[1:], states[:-1] @ ad.T + controls @ bd.T,
                        atol=1e-11)
            assert_near(controls, -np.einsum("kij,kj->ki", gains, states[:-1]),
                        atol=1e-11)
            stage = np.einsum("ki,ij,kj->k", states[:-1], c.q, states[:-1])
            control_quadratic = np.einsum("ki,ij,kj->k", controls, c.r, controls)
            cost_from_csv = float(0.5 * (sum(stage) + sum(control_quadratic) +
                                         states[-1] @ c.s_land @ states[-1]))
            assert_near(cost_from_csv, run["total_cost"])
            assert_near(float(rows[-1]["cumulative_stage_half"]) +
                        float(rows[-1]["terminal_half"]), cost_from_csv)

            # 检查整个零阶保持区间的最低高度，包括抛物线内部极小点。
            candidates = []
            for state, control in zip(states[:-1], controls):
                times = [0.0, c.ts]
                if control[1] != 0.0:
                    vertex = -state[3] / control[1]
                    if 0.0 < vertex < c.ts:
                        times.append(vertex)
                candidates.extend(state[2] + state[3]*time +
                                  0.5*control[1]*time*time for time in times)
            minimum = min(candidates)

            matches = [row for row in metric_rows if int(row["n_steps"]) == n
                       and row["controller"] == controller]
            assert len(matches) == 1
            row = matches[0]
            assert_near(float(row["duration_s"]), n * c.ts)
            assert_near(float(row["terminal_px_abs_m"]), abs(states[-1, 0]))
            assert_near(float(row["terminal_pz_m"]), states[-1, 2])
            assert_near(float(row["terminal_pz_abs_m"]), abs(states[-1, 2]))
            assert_near(float(row["terminal_vz_m_per_s"]), states[-1, 3])
            assert_near(float(row["peak_net_accel_inf_m_per_s2"]),
                        np.max(np.abs(controls)))
            assert_near(float(row["input_quadratic_sum"]), sum(control_quadratic))
            assert_near(float(row["j_n"]), cost_from_csv)
            assert_near(float(row["min_zoh_height_m"]), minimum)
            assert (row["zoh_below_ground"] == "True") == (minimum < -1e-10)
            if controller == "finite":
                error = abs(cost_from_csv - predicted) / abs(predicted)
                assert error < 1e-12
                assert_near(float(row["predicted_optimal_j_n"]), predicted)
                exported_cost = float(row["j_n"])
                exported_prediction = float(row["predicted_optimal_j_n"])
                # 使用 CSV 保存的代价和理论值，按导出口径复核相对误差。
                exported_error = abs(exported_cost - exported_prediction) / abs(exported_prediction)
                assert float(row["optimal_cost_relative_error"]) == exported_error
                assert_near(exported_error, error, atol=2e-15)
                relative_errors[n] = exported_error
            else:
                assert row["predicted_optimal_j_n"] == ""
                assert row["optimal_cost_relative_error"] == ""
            if n == c.n:
                # 6 秒扩展轨迹必须与原主实验逐行一致。
                assert rows == load_csv(f"trajectory_{controller}.csv")
                old = next(item for item in baseline if item["controller"] == controller)
                for key in ("terminal_px_abs_m", "terminal_pz_abs_m",
                            "terminal_vz_m_per_s", "peak_net_accel_inf_m_per_s2",
                            "input_quadratic_sum", "j_n"):
                    assert_near(float(row[key]), float(old[key]))
                assert_near(float(row["min_zoh_height_m"]),
                            float(old["min_preterminal_height_m"]))
                assert row["zoh_below_ground"] == old["preterminal_below_ground"]
        assert runs["finite"]["total_cost"] <= runs["steady"]["total_cost"] + 1e-9
    for filename in ("duration_responses.png", "duration_metrics_table.png"):
        path = ROOT / "pictures" / filename
        assert path.is_file() and path.stat().st_size > 20_000
    return relative_errors


def main():
    c = Config()
    ad, bd = exact_zoh(c.ts)
    analytic_ad = np.eye(4)
    analytic_ad[0, 1] = analytic_ad[2, 3] = c.ts
    analytic_bd = np.array([[0.5*c.ts*c.ts, 0], [c.ts, 0],
                            [0, 0.5*c.ts*c.ts], [0, c.ts]])
    assert_near(ad, analytic_ad, atol=1e-14)
    assert_near(bd, analytic_bd, atol=1e-14)
    assert np.linalg.matrix_rank(np.hstack([np.linalg.matrix_power(ad, i) @ bd
                                             for i in range(4)])) == 4
    assert np.linalg.eigvalsh(c.q).min() > 0 and np.linalg.eigvalsh(c.r).min() > 0

    p_inf, k_inf = steady_dlqr(ad, bd, c.q, c.r)
    land_minus_inf_min_eig = float(np.linalg.eigvalsh(c.s_land - p_inf).min())
    assert land_minus_inf_min_eig > 0
    g_inf = c.r + bd.T @ p_inf @ bd
    dare = c.q + ad.T @ p_inf @ ad - ad.T @ p_inf @ bd @ k_inf
    dare_residual = np.linalg.norm(p_inf - dare, "fro")
    assert dare_residual / max(1, np.linalg.norm(p_inf, "fro")) < 1e-12
    assert_near(g_inf @ k_inf, bd.T @ p_inf @ ad, atol=1e-11)
    radius = max(abs(np.linalg.eigvals(ad - bd @ k_inf)))
    assert radius < 1

    scenarios = {"zero": np.zeros((4, 4)), "land": c.s_land, "p_inf": p_inf}
    convergence_rows = load_csv("convergence.csv")
    riccati_rows = load_csv("riccati_steps.csv")
    assert len(convergence_rows) == len(riccati_rows) == 3 * (c.n_convergence + 1)
    for name, s in scenarios.items():
        p, gains = finite_dre(ad, bd, c.q, c.r, s, c.n_convergence)
        assert_near(p[-1], s)
        for step in range(c.n_convergence + 1):
            assert_near(p[step], p[step].T, atol=2e-11)
            assert np.linalg.eigvalsh(p[step]).min() > -1e-10
            row = next(row for row in riccati_rows
                       if row["terminal_weight"] == name and int(row["k"]) == step)
            assert_near([[float(row[f"P{i}{j}"]) for j in range(4)] for i in range(4)],
                        p[step])
            conv = next(row for row in convergence_rows
                        if row["terminal_weight"] == name and int(row["k"]) == step)
            assert int(conv["remaining_steps"]) == c.n_convergence - step
            assert_near(float(conv["p_diff_fro"]), np.linalg.norm(p[step] - p_inf, "fro"))
            if step == c.n_convergence:
                assert all(row[f"K{i}{j}"] == "" for i in range(2) for j in range(4))
                assert conv["k_diff_fro"] == ""
                continue
            assert_near([[float(row[f"K{i}{j}"]) for j in range(4)] for i in range(2)],
                        gains[step])
            assert_near(float(conv["k_diff_fro"]),
                        np.linalg.norm(gains[step] - k_inf, "fro"))
            p_next = p[step + 1]
            # 用标准 DRE 公式独立核对 landing.py 中的 Joseph 递推。
            compact = c.q + ad.T @ p_next @ ad - ad.T @ p_next @ bd @ gains[step]
            assert_near(p[step], compact, atol=2e-10)
            assert_near((c.r + bd.T @ p_next @ bd) @ gains[step],
                        bd.T @ p_next @ ad, atol=2e-10)
        if name == "p_inf":
            assert max(np.linalg.norm(value - p_inf, "fro") for value in p) < 1e-10
            assert max(np.linalg.norm(value - k_inf, "fro") for value in gains) < 1e-10

    p_short, k_short = finite_dre(ad, bd, c.q, c.r, c.s_land, c.n)
    landing_riccati_rows = load_csv("landing_riccati_steps.csv")
    assert len(landing_riccati_rows) == c.n + 1
    for step, row in enumerate(landing_riccati_rows):
        assert int(row["k"]) == step and int(row["remaining_steps"]) == c.n - step
        assert_near([[float(row[f"P{i}{j}"]) for j in range(4)] for i in range(4)],
                    p_short[step])
        if step == c.n:
            assert all(row[f"K{i}{j}"] == "" for i in range(2) for j in range(4))
        else:
            assert_near([[float(row[f"K{i}{j}"]) for j in range(4)] for i in range(2)],
                        k_short[step])
    finite = simulate(ad, bd, c.x0, k_short, c.q, c.r, c.s_land)
    steady = simulate(ad, bd, c.x0, np.repeat(k_inf[None], c.n, axis=0),
                      c.q, c.r, c.s_land)
    predicted = float(0.5 * c.x0 @ p_short[0] @ c.x0)
    relative_error = abs(finite["total_cost"] - predicted) / max(1, abs(predicted))
    assert relative_error < 1e-12
    assert finite["total_cost"] <= steady["total_cost"] + 1e-9

    # 用可复现的非最优输入序列核验 Bellman 配方恒等式。
    rng = np.random.default_rng(20261204)
    alternate = finite["controls"] + rng.normal(0, 0.15, size=(c.n, 2))
    alternate_cost = open_loop_cost(ad, bd, c.x0, alternate, c.q, c.r, c.s_land)
    x = c.x0.copy()
    excess = 0.0
    for step, u in enumerate(alternate):
        delta = u + k_short[step] @ x
        g = c.r + bd.T @ p_short[step + 1] @ bd
        excess += 0.5 * delta @ g @ delta
        x = ad @ x + bd @ u
    assert_near(alternate_cost - predicted, excess, atol=2e-9)
    assert excess > 0

    for name, run in (("finite", finite), ("steady", steady)):
        verify_trajectory_csv(name, run, c.ts)
    metrics_rows = load_csv("comparison_metrics.csv")
    for name, run in (("finite", finite), ("steady", steady)):
        row = next(row for row in metrics_rows if row["controller"] == name)
        assert_near(float(row["j_n"]), run["total_cost"])
        assert_near(float(row["input_quadratic_sum"]), np.sum(run["input_cost"]))
        assert_near(float(row["terminal_pz_abs_m"]), abs(run["states"][-1, 2]))
    summary = json.loads((RESULTS / "summary.json").read_text(encoding="utf-8"))
    assert_near(summary["dare_residual_fro"], dare_residual, atol=1e-10)
    assert_near(summary["land_predicted_j_n"], predicted)
    assert_near(summary["land_cost_relative_error"], relative_error)
    assert_near(summary["steady_spectral_radius"], radius)
    for filename in ("controller_comparison.png", "planar_trajectory.png",
                     "riccati_convergence.png"):
        path = ROOT / "pictures" / filename
        assert path.is_file() and path.stat().st_size > 20_000
    duration_errors = verify_duration_extension(c, ad, bd, k_inf)
    print(f"PASS: ZOH, rank, DARE residual={dare_residual:.3e}, rho={radius:.9f}; "
          f"min eig(S_land-P_inf)={land_minus_inf_min_eig:.9f}>0; "
          f"DRE symmetry/PSD, 3 terminal weights, no K(N), Bellman excess={excess:.6f}; "
          f"cost relative error={relative_error:.3e}; CSV/figures consistent.")
    print("PASS duration N=40/60/80: CSV state equations, ZOH minimum, "
          "same-S cost, finite value identity, 6 s baseline equality; "
          + ", ".join(f"N={n} exported relative error={error:.3e}"
                      for n, error in duration_errors.items()))


if __name__ == "__main__":
    main()
