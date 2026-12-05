# 实验三：有限时域软着陆与逆向递推特性

本目录实现 [补充实验方案](../experiment_plan_plus.md)的选项 A：二维无阻尼质点、精确 ZOH 离散化、有限时域 DLQR 和同模型稳态 DLQR。理论符号分别对齐[有限时域推导](../../02_theory/member_A/DLQR_有限时域理论推导.md)和[无穷时域推导](../../02_theory/member_B/理论B_无穷时域DLQR推导稿.md)。完整参数、结果与局限见 [report.md](report.md)。

## 从本目录复现

在 `03_simulation/yanjing/` 打开终端。Python 3.10+；例如使用 conda：

```powershell
conda create -n dlqr-plus python=3.12 -y
conda activate dlqr-plus
python -m pip install -r requirements.txt
python src/run_experiments.py
python src/run_duration_sensitivity.py
python src/verify_numerics.py
```

后三条命令依次生成两组核心实验、4/6/8 秒时长实验的数据与图，并逐项验证 ZOH、DARE/DRE、状态方程、最优代价、CSV 和图片。先运行 `run_experiments.py`，因为验证脚本会把 6 秒扩展工况与原主实验逐项比较。无需手动编辑参数；固定设置在 `src/landing.py` 的 `Config` 中，时长实验仅使用 `N=40,60,80`。脚本覆盖本目录下同名生成文件。图使用英文字体，适合直接贴入 PPT。

## 文件

| 路径 | 内容 |
|---|---|
| `src/landing.py` | 连续模型、矩阵指数 ZOH、DRE、DARE、仿真与指标 |
| `src/run_experiments.py` | 运行两组核心实验，导出 CSV、JSON 和图片 |
| `src/verify_numerics.py` | 独立形式的数值与导出结果验证 |
| `src/run_duration_sensitivity.py` | 固定参数的 4/6/8 秒有限时域与稳态控制器对照 |
| `results/trajectory_finite.csv`、`trajectory_steady.csv` | 两个控制器的 61 个状态采样点、60 个区间输入及逐步代价 |
| `results/comparison_metrics.csv` | 同一 6 s 场景的终端误差、峰值输入、加权输入量、总代价、截至终点的最低高度及穿地检查；兼容字段 `min_preterminal_height_m` 和 `preterminal_below_ground` 实际覆盖 `[0,N T_s]`（含终点） |
| `results/riccati_steps.csv` | 三种终端权重下 301 个 `P(k)` 和 300 个 `K(k)`，矩阵逐元素列出 |
| `results/landing_riccati_steps.csv` | 6 s 比较实验实际使用的 61 个 `P(k)` 和 60 个 `K(k)` |
| `results/convergence.csv` | 以剩余步数 `m=N-k` 表示的矩阵 Frobenius 范数差 |
| `results/summary.json` | 固定参数、离散矩阵、稳态解、残差和版本 |
| `results/duration_40_*.csv`、`duration_60_*.csv`、`duration_80_*.csv` | 每个时长、每种控制器的逐步状态、输入和阶段代价；`*` 为 `finite` 或 `steady` |
| `results/duration_metrics.csv` | 6 个工况的末端误差、速度、峰值净加速度、加权输入量、共同 `S_land` 下的 `J_N`、截至终点的完整 ZOH 区间最低高度、穿地标记；有限时域另附理论代价和相对误差 |
| `pictures/controller_comparison.png` | 位置、高度、两方向速度及两个输入的同场对照 |
| `pictures/planar_trajectory.png` | 两个控制器的平面着陆路径 |
| `pictures/riccati_convergence.png` | 三种终端权重的 `P/K` 收敛曲线 |
| `pictures/duration_responses.png` | 4/6/8 秒位置、高度、垂向速度和垂向输入对比 |
| `pictures/duration_metrics_table.png` | 适合 PPT 的六工况指标表 |

轨迹 CSV 中，第 `k` 行的 `u(k)` 在 `[kT_s,(k+1)T_s)` 保持常值；末行 `k=N` 仅为终端状态与终端代价，输入和阶段代价留空。Riccati CSV 中 `k=N` 的增益列也留空，因为不存在 `K(N)`。
