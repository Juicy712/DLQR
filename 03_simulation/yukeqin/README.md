# 小车倒立摆的离散 LQR 仿真实验

本目录是《最优控制与状态估计》小组汇报的**小车倒立摆**部分。先比较三组角度权重在三个初始倾角下的表现，再比较两种数字实现的线性稳定性，并在 50 ms、80 ms 采样周期下复核带限幅的非线性响应。

建议先打开 **结果阅览.html** 查看主要图表、动画和结论；完整建模、方法与指标见 **report.md**。

## 文件结构

    yukeqin/
    ├── 结果阅览.html                 本地浏览器可直接打开的结果预览
    ├── report.md                     建模、实验设置、结果和分析
    ├── requirements.txt              Python 依赖
    ├── src/
    │   ├── cart_pendulum.py          模型、ZOH、LQR 和仿真函数
    │   ├── run_experiments.py        生成主要结果、数据和静态图
    │   ├── animate_pendulum.py       生成权重和 80 ms 采样的两组同步动画
    │   ├── make_review.py            根据结果生成网页预览
    │   └── verify_numerics.py        模型和数值求解检查
    ├── pictures/                     模型图、响应图、指标图和采样比较图
    ├── results/                      13 组响应、线性扫描和矩阵参数
    └── video/                        权重、80 ms 采样对照的 GIF 动画

## 复现

需要 Python 3.10 或更新版本。在本文件夹执行：

    python -m pip install -r requirements.txt
    python src/run_experiments.py
    python src/verify_numerics.py
    python src/animate_pendulum.py
    python src/make_review.py

脚本依次生成结果、检查数值、生成 GIF，以及根据数据生成本地网页。图表默认使用系统可用的中文字体，若其他电脑没有中文字体，需要安装 Microsoft YaHei、SimHei 或 Noto Sans CJK SC 等字体。

## 数据说明

| 文件 | 内容 |
|---|---|
| results/trajectory_*.csv | 9 组权重实验，采样周期均为 50 ms |
| results/sampling_continuous_*.csv、results/sampling_discrete_*.csv | 50 ms、80 ms 时两种增益作用于同一非线性模型的响应 |
| results/weight_metrics.csv | 摆角调节、小车回位、最大位移、峰值推力、RMS 和饱和占比 |
| results/sampling_metrics.csv | 5–120 ms 的 47 个线性工况，包含两种增益的谱半径与共同代价 |
| results/sampling_nonlinear_metrics.csv | 4 组带限幅的采样对照，另含最后 2 s 的摆角绝对峰值 |
| results/model_summary.json | 模型参数、矩阵、增益、稳定边界和软件版本 |

时序数据以 0.01 s 间隔记录，角度和角速度使用 rad 和 rad/s。force_N 在每个采样点记录新施加的力，区间内保持不变，末行记录最后一个区间的力。汇总表中的 nan 表示未达到持续调节要求，或线性闭环失稳、无有限无穷时域代价。

将整个 yukeqin 文件夹放入小组仓库的 03_simulation/ 即可保留报告、插图和动画之间的相对路径。报告组可引用表 1–3。PPT 可先用 `pictures/sampling_comparison.png` 给出约 75.43 ms 的线性稳定边界，再播放 [80 ms 同步动画](video/sampling_comparison_80ms.gif)，展示在相同 10° 初始倾角和 ±10 N 推力限幅下，两种数字实现的不同响应。权重部分可用 `pictures/weight_metrics.png` 展示恢复时间、行程和峰值推力的取舍。
