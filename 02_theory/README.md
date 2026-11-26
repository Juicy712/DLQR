# 02_theory — 理论推导（2 人：成员 A + 成员 B）

- **详细宏观分工与教材参考指南**：见 [division_of_labor.md](./division_of_labor.md)
- **截止日期**：2026-12-06
- **主教材**：Lewis et al., *Optimal Control* (3rd ed., 2012)
- **PDF 页码换算红线**：工作区教材 PDF（共 549 页）**`PDF 页码 = 原书页码 + 9`**（目录在 PDF pp. 5–7）。

---

## 核心分工

| 成员 | 子目录 | 负责模块 | 核实后的 Lewis 第 3 版精读页码（原书 / PDF） |
| :--- | :--- | :--- | :--- |
| **成员 A** | `member_A/` | **模块 1**：数字控制 ZOH 建模、连续代价函数离散化与交叉项解耦、调节 vs. 跟踪<br>**模块 2**：有限时域 DLQR（DP 主路径 + PMP 扫描法辅路径）、三种等价 DRE（标准形 / Woodbury 逆形 / Joseph 稳定形）及伪代码 | • Sec 2.1：pp. 19–31 / **PDF 28–40**<br>• Sec 2.2：pp. 32–53 / **PDF 41–62**（核心公式 pp. 41–47 / PDF 50–56）<br>• Ex. 2.2-3（交叉项 `T_k` 解耦）：pp. 52–53 / **PDF 61–62**<br>• Sec 2.3（ZOH 对象离散化）：pp. 53–64 / **PDF 62–73**<br>• Sec 4.4（离散跟踪 Table 4.4-1）：pp. 190–199 / **PDF 199–208**<br>• Sec 6.2（DP 推导，Ex. 6.2-2）：pp. 263–271 / **PDF 272–280**（Ex. 6.2-2 为 pp. 270–271 / PDF 279–280）<br>• Appendix A：pp. 518–526 / **PDF 527–535** |
| **成员 B** | `member_B/` | **模块 3**：无穷时域 DARE 收敛、能稳/能检 vs. 能观与 $P_\infty \succeq 0$ 二维反例、基于 Joseph 形的 Lyapunov 渐近稳定证明、辛矩阵结构<br>**模块 4**：连续 vs. 离散四维对比、$R=0$ 廉价控制与 Chang–Letov 零点吸引、离散返回差裕度收缩、Emulation 在 $T_s=0.35\text{ s}$ 失稳 vs. 直接 DLQR、Bryson 法则、4 项前沿桥接（MPC / $H_\infty$ / ADP / LQG） | • Sec 2.4：pp. 65–96 / **PDF 74–105**（DARE 定理与能检注记 pp. 69–75 / PDF 78–84；辛矩阵 pp. 80–89 / PDF 89–98）<br>• Sec 2.5（返回差式 2.5-7 与 Chang–Letov）：pp. 96–101 / **PDF 105–110**<br>• Sec 8.1（Bryson 法则式 8.1-35）：p. 307 / **PDF 316**<br>• Sec 9.5–9.6（连续裕度对照 & $H_\infty$）：pp. 409–412, 430–435 / **PDF 418–421, 439–444**<br>• Sec 10.3（零和博弈与 $H_\infty$）：pp. 450–453 / **PDF 459–462**<br>• Sec 11.2 / 11.3 / 11.5（ADP 桥接）：pp. 470–472, 482–484, 490–503 / **PDF 479–481, 491–493, 499–512** |

---

## 教材核查勘误（务必遵守）

1. **Sec 2.3 未推导连续代价函数积分离散化**：Sec 2.3 只离散化了状态方程（式 2.3-3）。交叉项 `T_k` 解耦见 **Ex. 2.2-3（原书 pp. 52–53 / PDF pp. 61–62）**；由连续 $J_c$ 经 ZOH 积分得到 $(Q_d, M_d, R_d)$ 须由成员 A 自行补全（可用 Van Loan 矩阵指数法）。
2. **Sec 2.5 未直接给出离散 GM/PM 收缩公式，且核心参数需带根号**：
   由 Lewis 式 (2.5-7) 对 SISO 情形开方可得离散返回差下界：
   $$|1 + L(e^{j\omega})| \ge \sqrt{\frac{r}{r + b_d^T P_\infty b_d}} \triangleq \alpha \in (0, 1]$$
   保证裕度为 $\text{GM} \in \left(\frac{1}{1+\alpha},\, \frac{1}{1-\alpha}\right)$，$\text{PM} = \pm 2\arcsin(\alpha/2)$。**注意 $\alpha$ 必须有平方根**。
3. **Bryson 法则在教材中存在**：见 Sec 8.1 式 (8.1-35)（原书 p. 307 / PDF p. 316），注意原书把 $u_{iM}$ 误印为 `r_{iM}`。

---

## 上下游接口

- **A → B**：$P(k) \xrightarrow{N\to\infty} P_\infty$；Joseph 稳定形 DRE 直接输入 B 的 Lyapunov 证明。
- **A/B → `03_simulation/`**：A 提供 ZOH $(A_d, B_d, Q_d, M_d, R_d)$ 与三种 DRE 公式（验证数值残差 $<10^{-12}$）；B 提供 Bryson 初值与 $T_s \in \{0.05, 0.20, 0.35\}\text{ s}$ 下的 Emulation vs. 直接 DLQR 对比方案及裕度指标。
