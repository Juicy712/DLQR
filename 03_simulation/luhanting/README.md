# 车辆横向轨迹跟踪实验

本文件夹是《最优控制与状态估计》课程小组作业：基于二自由度单轨动力学模型的车辆横向轨迹跟踪算法对比实验。在同一仿真对象上比较**基础运动学 DLQR、预瞄前馈运动学 DLQR、四维动力学 DLQR、预瞄 PID** 四种控制器，以 6、10、14 m/s 通过同一 S 形换道路径，统一按后轴误差与转向动作评价。完整结果与分析见 `report.md`。

## 目录结构

```
experament\
├── report.md                          主报告（方法、实验设置、结果表与分析、结论）
├── experiment_plan.md                 课程实验计划（选题方向与考点对照）
├── README.md                          本说明文件
│
├── src\                               全部 Python 代码
│   ├── vehicle_dlqr.py                DLQR 设计模块（ZOH 离散化、DARE 求解）；
│   │                                  含早期圆弧/S 弯实验（python vehicle_dlqr.py 可复现）
│   ├── vehicle_tracking_comparison.py 四方法主对比实验（对象仿真、控制器、指标、图表）
│   ├── animate_tracking_mode_a.py     单控制器跟踪动画生成（GIF，输出到 video\）
│   └── sweep_tuning.py                参数扫描辅助脚本（预瞄时间/权重敏感性分析）
│
├── pictures\                          报告引用的全部插图
│   ├── kinematic_model.jpg            车辆运动学模型示意图
│   ├── dynamic_model.jpg              车辆动力学模型示意图
│   ├── road_model.jpg                 参考路径与跟踪误差示意图
│   ├── vehicle_model.jpg / vehicle_geometry.png   车辆几何示意
│   └── comparison.png / trajectory.png            14 m/s 轨迹图、三车速误差与转角对比图
│
├── video\                             四种控制器在 14 m/s 下的跟踪动画 GIF
│
└── results\                           全部实验输出（可由代码重新生成）
    ├── 四方法动力学\                  主实验
    │   ├── 数据\                      12 组逐采样 CSV（每种方法 × 3 个车速）+ metrics.csv 指标汇总
    │   └── comparison.png / trajectory.png        重建的报告图（与 pictures\ 同名文件一致）
    ├── S弯\                           早期三组 S 弯对比实验（纯追踪/固定增益/随速增益）
    └── 运动学前馈对比\                早期"仅反馈 vs 反馈+曲率前馈"圆弧对比实验
```

## 环境要求

- Python 3.9+，依赖：numpy、matplotlib（动画另需 Pillow，已随 matplotlib 安装）
- 无需联网，全部计算本地完成

## 运行方式

在 `小组作业\` 目录下执行：

| 命令 | 作用 |
|---|---|
| `python src\vehicle_tracking_comparison.py` | **主实验**：重跑四方法 × 三车速仿真，重建全部 CSV、指标与报告图表（约 1 分钟） |
| `python src\vehicle_dlqr.py` | 早期圆弧/S 弯实验：反馈 vs 前馈对比、三组 S 弯数据 |
| `python src\animate_tracking_mode_a.py --controller DLQR_dynamic --speed 14` | 生成单个跟踪动画到 `video\`；`--controller` 可选 `DLQR_base / DLQR_preview / DLQR_dynamic / PID_preview`，`--speed` 可选 `6 / 10 / 14` |
| `python src\sweep_tuning.py` | 预瞄时间 τ 与权重 R 的敏感性扫描（辅助分析，非报告内容） |

## 关键设定

- 对象：二自由度单轨动力学模型（m=1500 kg，I_z=2500 kg·m²，l_f=1.2 m，l_r=1.6 m，C_f=C_r=80000 N/rad），恒定纵向车速，四阶 Runge–Kutta 积分，采样周期 T=0.05 s。
- 路径：两段直线 + 五次多项式 S 形换道曲线（42 m 内完成 5 m 横向位移），曲率一阶、二阶连续。
- 评价：后轴中心正交投影误差的全程 RMS、入弯/换向/出弯分段峰值、前轮转角变化率 RMS（限幅 ±25°、±40 °/s）。

## 主要结果（全程误差 RMS，cm / 转角变化率 RMS，°/s）

| 车速 | 基础 DLQR | 预瞄前馈 DLQR | 四维动力学 DLQR | 预瞄 PID |
|---:|---:|---:|---:|---:|
| 6 m/s | 3.62 / 3.06 | 3.56 / 2.99 | **3.52 / 2.96** | 6.55 / 3.04 |
| 10 m/s | 6.23 / 4.31 | 5.74 / 3.99 | **3.88 / 3.90** | 4.84 / 4.13 |
| 14 m/s | 12.16 / 6.25 | 10.92 / 5.40 | **4.33 / 5.28** | 6.33 / 5.50 |

四维动力学 DLQR 在全部车速下同时取得最低跟踪误差与最低转角变化率；14 m/s 下其误差比基础组低约 64%。详见报告第 5、6 节。

## 复现说明

- 代码为纯函数式脚本，无随机数，重跑结果与报告完全一致。
- 数据 CSV 列含义见各文件首行表头（时间、里程、位置、航向、误差、曲率、指令/实际转角、变化率等）。
- 修改控制器参数：增益权重与预瞄时间集中在 `src\vehicle_tracking_comparison.py` 的 `simulate()` 开头与 `src\vehicle_dlqr.py` 的 `design()` / `design_dynamic()`。
