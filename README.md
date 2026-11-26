# DLQR — 离散时间系统线性二次型调节问题（第 17 组共享工作空间）

本仓库为《最优控制与状态估计》课程第 17 组小组作业的共享协作空间，围绕 **离散时间系统线性二次型调节问题（Discrete-time LQR, DLQR）** 开展理论推导、仿真验证、汇报展示与课程报告撰写。

- **课程汇报日期**：2026-12-17（同日第 18 组汇报 LQR → $H_\infty$）
- **主教材**：Frank L. Lewis, Draguna L. Vrabie, Vassilis L. Syrmos, *Optimal Control* (3rd ed., 2012)
- **中文参考**：钟宜生《最优控制》（§7.6 离散系统线性二次型最优控制）
- **对象模型参考**：课程参考问题集（Bryson *Applied Linear Optimal Control*, Appendix B Plant Models）

---

## 目录结构与分工映射

```text
DLQR/
├── README.md                  # 项目总览、符号规范与 Git 协作说明
├── .gitignore                 # 忽略系统缓存、编译中间产物与临时锁文件
├── 01_coordination/           # 【统筹安排】大纲、排期、人员分工与进度跟踪
├── 02_theory/                 # 【理论推导】符号统一、教材精读勘误、推导与伪代码
│   ├── member_A/              #   成员 A：建模、ZOH 离散化与交叉项解耦、有限时域推导
│   └── member_B/              #   成员 B：DARE 收敛、Lyapunov 证明、裕度收缩与工程桥接
├── 03_simulation/             # 【仿真实验】Matlab / Python 仿真代码、参数表与图像输出
│   ├── scripts/               #   仿真脚本与数值一致性校验代码
│   ├── figures/               #   导出高清图表（PNG / PDF / SVG）
│   └── results/               #   参数配置表与实验数据结果（CSV / JSON）
├── 04_slides/                 # 【PPT 制作】汇报主讲幻灯片与答疑备份页
│   ├── assets/                #   PPT 配图、公式截图、流程图素材
│   └── backup_slides/         #   Q&A 备份推导与补充实验页
└── 05_report/                 # 【报告写作】15 页以上完整小组报告（LaTeX / Word）
    ├── sections/              #   分章节草稿（理论 / 仿真 / 结论）
    └── figures/               #   报告排版用图
```

---

## 小组分工与时间节点

| 文件夹 | 分工模块 | 人数 | 核心交付物 | 截止日期 |
| :--- | :--- | :---: | :--- | :--- |
| `01_coordination/` | 统筹安排 / 汇报 | 1 | 汇报大纲、组内排期与接口协调、现场汇报 | 11 月 26 日交大纲<br>12 月 17 日汇报 |
| `02_theory/` | 理论推导（A + B） | 2 | **A**：ZOH 建模与交叉项解耦、DP/PMP 双路径推导、三种等价 DRE<br>**B**：DARE 收敛与能检性、Joseph-Lyapunov 证明、裕度收缩、Emulation 对比、4 项前沿桥接<br>均需附算法伪代码与符号表 | 12 月 6 日 |
| `03_simulation/` | 仿真实验 | 2 | 三种 DRE 数值一致性检验（残差 $< 10^{-12}$）、不同 $T_s$ 下 Emulation vs. 直接 DLQR 对比曲线、参数表 | 12 月 6 日 |
| `04_slides/` | PPT 制作 | 2 | 主汇报 PPT（理论 A/B 各 4–5 分钟 + 仿真展示）与 Q&A 备份页 | 12 月 13 日 |
| `05_report/` | 报告写作 | 2 | 15 页以上完整课程报告（理论两半各 3.5–4 页 + 建模/仿真/分析/总结） | 12 月 13 日 |

---

## 全组统一符号规范（5 条硬性红线）

为了确保理论推导、仿真代码、PPT 与报告零冲突，全组统一采用以下记号（与 Lewis 第 3 版符号对照）：

1. **变量映射（Lewis → 本组统一记号）**：
   - 状态与控制：`x_k, u_k` $\rightarrow$ `x(k), u(k)`
   - 离散系统矩阵：`A, B` $\rightarrow$ `A_d, B_d`（连续矩阵记为 $A_c, B_c$，采样周期记为 $T_s$）
   - Riccati 矩阵：`S_k, S_∞, S_N` $\rightarrow$ `P(k), P_∞, S`（终端加权记为 $S$）
   - 协态向量：`λ_k` $\rightarrow$ `λ(k)`
2. **保留 $\frac{1}{2}$ 系数**：代价函数统一保留 $\frac{1}{2}$ 因子，使梯度与反馈增益不产生冗余系数 $2$。
3. **负反馈约定**：统一记为 $u^*(k) = -K(k)x(k)$。
4. **离散协态方程（无负号）**：$\lambda(k) = Qx(k) + A_d^T \lambda(k+1)$，切勿套用连续时间 $-\dot{\lambda}$ 的负号。
5. **正定性 vs. 半正定性**：严格区分可检测性（$P_\infty \succeq 0$）与可观测性（$P_\infty \succ 0$）。

---

## Git 协作约定

1. **先拉取再修改**：每次工作前执行 `git pull --rebase`。
2. **按职责目录提交**：尽量只在各自负责的子目录下编辑；二进制文件（`.pptx`、`.docx`）**禁止多人同时直接修改同一文件**，建议按模块拆文件或标明日期版本号（例如 `slides_v1_theoryA.pptx`），由负责人在汇总分支合并。
3. **Commit 信息前缀**：
   - `[coord]` 统筹与排期
   - `[theory-A]` / `[theory-B]` 理论推导
   - `[sim]` 仿真代码与实验数据
   - `[slides]` PPT 制作
   - `[report]` 报告撰写
4. **禁止上传大体积临时文件或敏感资料**：教材原件 PDF 不入本仓库（本地在上一级 `book_and_ppt/` 中查阅）。
