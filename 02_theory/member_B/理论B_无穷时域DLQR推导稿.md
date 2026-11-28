# 离散时间线性二次型调节 理论 B

第 17 组 · 无穷时域 DLQR 理论推导稿

## 1. 无穷时域 DARE 存在性、收敛条件与稳定性分析

### 1.1 与理论 A 的交接

沿用理论 A 的离散时不变系统。状态与输入记作 $x(k)\kern0.2em$、$u(k)\kern0.2em$，离散系统矩阵记作 $A_d,B_d\kern0.2em$，连续系统矩阵记作 $A_c,B_c\kern0.2em$，采样周期记作 $T_s\kern0.2em$。有限时域、稳态和终端的 Riccati 相关矩阵分别记作 $P(k),P_\infty,S\kern0.2em$。设 $Q\succeq0\kern0.2em$、$R\succ0\kern0.2em$、$S\succeq0\kern0.2em$，其中矩阵的不等号表示正定性。

$$
\begin{aligned}
x(k+1)&=A_dx(k)+B_du(k),\\
\ell(x(k),u(k))&=\frac12\big[x(k)^T Qx(k)+u(k)^T Ru(k)\big],\\
J_N&=\sum_{k=0}^{N-1}\ell(x(k),u(k))+\frac12x(N)^T Sx(N),\\
J_\infty&=\sum_{k=0}^{\infty}\ell(x(k),u(k)).
\end{aligned}
\tag{1}
$$

理论 A 的有限时域结果给出 $P(N)=S\kern0.2em$、负反馈律，以及向后递推的离散协态方程。沿用这些结果即可进入无穷时域。

$$
\begin{aligned}
u^*(k)&=-K(k)x(k),\\
K(k)&=\big[R+B_d^T P(k+1)B_d\big]^{-1}B_d^T P(k+1)A_d,\\
\lambda(k)&=Qx(k)+A_d^T\lambda(k+1),\qquad \lambda(N)=Sx(N).
\end{aligned}
\tag{2}
$$

记 $\mathcal R\kern0.2em$ 为一次 Riccati 更新，即 $P(k)=\mathcal R(P(k+1))\kern0.2em$。由于系统和权重时不变，递推次数由剩余步数 $N-k\kern0.2em$ 决定。当 $N-k\to\infty\kern0.2em$ 时，若 $P(k)\kern0.2em$ 收敛，$P(k+1)\kern0.2em$ 也收敛到同一个 $P_\infty\kern0.2em$。对递推式取极限即可得到 DARE。把 $P_\infty\kern0.2em$ 代入式 (2) 的增益公式，可求出稳态反馈律。

$$
\begin{aligned}
M_\infty&=R+B_d^T P_\infty B_d,\\
P_\infty&=Q+A_d^T P_\infty A_d
  -A_d^T P_\infty B_d M_\infty^{-1}B_d^T P_\infty A_d,\\
K_\infty&=M_\infty^{-1}B_d^T P_\infty A_d,\qquad
u^*(k)=-K_\infty x(k).
\end{aligned}
\tag{3}
$$

对任一半正定的 Riccati 矩阵，增益公式中的待逆矩阵均为正定，因而上述更新在取极限时连续。式 (3) 对应 Lewis §2.4 式 (2.4-12)～(2.4-14) 和钟宜生 §7.6.2 式 (7.6.10)～(7.6.13)。

### 1.2 存在性与收敛条件

**定理。** 取 $Q=C^T C\kern0.2em$。若 $(A_d,B_d)\kern0.2em$ 可稳定且 $(A_d,C)\kern0.2em$ 可检测，则 DARE 有唯一的对称半正定解 $P_\infty\kern0.2em$。对任意固定的 $S\succeq0\kern0.2em$，随剩余步数增加，$P(k)\kern0.2em$ 收敛到 $P_\infty\kern0.2em$。对应的 $K_\infty\kern0.2em$ 使闭环渐近稳定，并实现 $J_\infty\kern0.2em$ 的最小值。若 $(A_d,C)\kern0.2em$ 进一步可观测，则 $P_\infty\kern0.2em$ 正定。

可稳定性保证能够通过输入稳定单位圆上或圆外的模态。可检测性要求这些模态能被 $Cx(k)\kern0.2em$ 反映，这里的 $C\kern0.2em$ 由权重 $Q\kern0.2em$ 给出。钟宜生定理 7.12 使用可观测条件。Lewis 定理 2.4-2 后讨论了可检测条件下的半正定结论。

先考察 $S=0\kern0.2em$。记 $\Pi_m\kern0.2em$ 为剩余 $m\kern0.2em$ 步时的 Riccati 矩阵。增加一步后，前 $m\kern0.2em$ 步的代价至少等于原来的最优代价，新增一步的代价非负，所以 $\Pi_{m+1}\succeq\Pi_m\succeq0\kern0.2em$。由可稳定性，存在固定增益 $K_f\kern0.2em$ 使 $F_f=A_d-B_dK_f\kern0.2em$ 的极点均位于单位圆内。沿此反馈得到的无穷时域代价矩阵为递推序列提供共同上界。

$$
0\preceq\Pi_m\preceq
\sum_{j=0}^{\infty}(F_f^j)^T\big(Q+K_f^T R K_f\big)F_f^j .
\tag{4}
$$

右侧收敛，因为 $F_f^j\kern0.2em$ 指数衰减。由单调有界性，$\Pi_m\kern0.2em$ 收敛到半正定的 $P_\infty\kern0.2em$。对 $\Pi_{m+1}=\mathcal R(\Pi_m)\kern0.2em$ 取极限得到式 (3)。随后用闭环稳定性把结论推广到任意固定终端权重。

### 1.3 闭环稳定性、最优代价与解的唯一性

令 $F=A_d-B_dK_\infty\kern0.2em$ 和 $V(x)=\frac12x^T P_\infty x\kern0.2em$。将式 (3) 写成 Joseph 形式的稳态版本，得到闭环 Lyapunov 等式以及 $V\kern0.2em$ 的单步差分。

$$
\begin{aligned}
P_\infty-F^T P_\infty F &= Q+K_\infty^T R K_\infty,\\
V(x(k+1))-V(x(k))
  &=-\frac12\lVert Cx(k)\rVert_2^2
    -\frac12\lVert R^{1/2}K_\infty x(k)\rVert_2^2.
\end{aligned}
\tag{5}
$$

差分非正。要证明极点严格位于单位圆内，设 $Fv=\mu v\kern0.2em$，其中 $v\ne0\kern0.2em$，用 $v^{\mathrm H}\kern0.2em$ 和 $v\kern0.2em$ 分别左、右乘式 (5) 的第一行。这里 $\mu\kern0.2em$ 表示特征值，$\lambda(k)\kern0.2em$ 仍表示协态。

$$
(1-|\mu|^2)v^{\mathrm H}P_\infty v
  = \lVert Cv\rVert_2^2+\lVert R^{1/2}K_\infty v\rVert_2^2 .
\tag{6}
$$

若 $|\mu|\ge1\kern0.2em$，左边非正，右边非负，因此 $Cv=0\kern0.2em$ 且 $K_\infty v=0\kern0.2em$。由 $A_dv=Fv+B_dK_\infty v=\mu v\kern0.2em$ 可知，这正是可检测性所排除的模态。因此 $\rho(F)<1\kern0.2em$，闭环渐近稳定。教材中的 Lyapunov 关系见 Lewis §2.4 式 (2.4-11) 与钟宜生 §7.6.2 式 (7.6.15)。

沿稳态反馈累加式 (5)。由于末端状态趋于零，$V(x(k))\kern0.2em$ 也趋于零，得到稳态反馈实现的代价。任一控制序列的无穷时域代价都至少等于任意长度的零终端最优代价，由第 1.2 节的极限可知，稳态反馈达到了这个下界。

$$
J_\infty^*=\frac12x(0)^T P_\infty x(0).
\tag{7}
$$

当 $S\succeq0\kern0.2em$ 时，有限时域最优代价的下界为零终端最优代价，上界为采用稳态反馈时的有限时域代价。后者不超过式 (7) 加上按稳态反馈运行 $m\kern0.2em$ 步后的终端项 $\frac12x(m)^T Sx(m)\kern0.2em$。终端项随 $m\to\infty\kern0.2em$ 消失，所以两个界收敛到同一值，且 $P(k)\to P_\infty\kern0.2em$、$K(k)\to K_\infty\kern0.2em$。

**唯一性与正定性。** 任一对称半正定 DARE 解都满足式 (5) 的 Lyapunov 关系，其对应反馈也稳定。令另一解、相应增益和二次价值函数为 $\widetilde P,\widetilde K,\widetilde V(x)=\frac12x^T\widetilde P x\kern0.2em$。对单步代价配方得到

$$
\begin{aligned}
&\ell(x,u)+\widetilde V(A_dx+B_du)-\widetilde V(x)\\
&\qquad=\frac12(u+\widetilde Kx)^T
    (R+B_d^T\widetilde P B_d)(u+\widetilde Kx)\ge0 .
\end{aligned}
$$

沿 $u(k)=-\widetilde Kx(k)\kern0.2em$ 累加时右侧恒为零，故 $\widetilde V(x(0))\ge J_\infty^*\kern0.2em$。沿 $u(k)=-K_\infty x(k)\kern0.2em$ 累加时，末端项趋于零，得到 $\widetilde V(x(0))\le J_\infty^*\kern0.2em$。两者对任意初态相等，于是 $\widetilde P=P_\infty\kern0.2em$。若 $(A_d,C)\kern0.2em$ 可观测，零最优代价要求各步都满足 $u(k)=0\kern0.2em$ 和 $Cx(k)=0\kern0.2em$，因而初态必为零，$P_\infty\kern0.2em$ 正定。

## 2. 连续 vs. 离散 LQR 特性对比与采样周期影响分析

### 2.1 连续增益的采样实现与直接离散设计

连续 LQR 针对 $A_c,B_c\kern0.2em$ 和连续积分代价求解连续代数 Riccati 方程（CARE）。DLQR 针对 $A_d,B_d\kern0.2em$ 和离散求和代价求解 DARE。分别检查 $A_c-B_cK_c\kern0.2em$ 的特征值实部是否全为负，以及离散闭环矩阵的谱半径是否小于 1。比较两种数字实现时，它们都作用于同一个零阶保持对象，输入每隔 $T_s\kern0.2em$ 更新一次。

| 实现方式 | 反馈增益 | 采样闭环矩阵 |
| --- | --- | --- |
| 连续增益的采样实现（Emulation） | 保持连续 LQR 增益 $K_c\kern0.2em$ | $A_d(T_s)-B_d(T_s)K_c\kern0.2em$ |
| 直接 DLQR | 针对当前 $T_s\kern0.2em$ 求出 $K_d(T_s)\kern0.2em$ | $A_d(T_s)-B_d(T_s)K_d(T_s)\kern0.2em$ |

连续设计的闭环稳定性可能随采样实现而改变，因为 $T_s\kern0.2em$ 同时改变保持时间、$A_d\kern0.2em$ 和 $B_d\kern0.2em$。对于直接 DLQR，只要当前采样周期下的离散问题满足第一部分的条件，重新计算的增益就使对应采样闭环稳定。

若要比较两种控制器在同一连续指标下的累计代价，需要把每个采样区间内的状态代价和控制代价都积分进去。零阶保持时，区间内的输入恒为 $u(k)\kern0.2em$。令 $\tau\kern0.2em$ 为从第 $k\kern0.2em$ 个采样时刻起算的时间，则

$$
\begin{aligned}
x(kT_s+\tau)&=\Phi(\tau)x(k)+\Gamma(\tau)u(k),\qquad 0\le\tau\le T_s,\\
\Phi(\tau)&=e^{A_c\tau},\qquad
\Gamma(\tau)=\int_0^\tau e^{A_c\sigma}B_c\,\mathrm d\sigma .
\end{aligned}
$$

将区间内的状态和输入代入连续阶段代价 $\frac12(x^TQ_cx+u^TR_cu)\kern0.2em$，展开积分后得到

$$
\begin{aligned}
Q_d&=\int_0^{T_s}\Phi(\tau)^T Q_c\Phi(\tau)\,\mathrm d\tau,\\
M_d&=\int_0^{T_s}\Phi(\tau)^T Q_c\Gamma(\tau)\,\mathrm d\tau,\\
R_d&=T_sR_c+\int_0^{T_s}\Gamma(\tau)^T Q_c\Gamma(\tau)\,\mathrm d\tau .
\end{aligned}
$$

区间内的状态同时受初始状态和保持输入影响，因此即使连续指标没有交叉项，积分后也通常得到 $M_d\kern0.2em$。用以下配方，可以将含交叉项的阶段代价转换为式 (3) 对应的求解形式。

$$
\begin{aligned}
\ell_d(x,u)&=\frac12\big(x^T Q_d x+2x^T M_d u+u^T R_d u\big),\\
\widetilde u&=u+R_d^{-1}M_d^T x,\\
\widetilde A_d&=A_d-B_d R_d^{-1}M_d^T,\\
\widetilde Q_d&=Q_d-M_d R_d^{-1}M_d^T .
\end{aligned}
\tag{8}
$$

由 $(\widetilde A_d,B_d,\widetilde Q_d,R_d)\kern0.2em$ 求得 $\widetilde u(k)=-\widetilde Kx(k)\kern0.2em$ 后，还原原输入的反馈增益。

$$
K_d=\widetilde K+R_d^{-1}M_d^T.
$$

比较控制性能时，两种实现都用同一组连续权重和同一物理时长计算累计代价。在每个采样周期下，可直接将对应的 $\ell_d\kern0.2em$ 逐步相加。

### 2.2 采样稳定边界与仿真指标

以 $\dot x(t)=x(t)+u(t)\kern0.2em$ 为例，取 $Q_c=R_c=1\kern0.2em$。CARE 给出 $K_c=1+\sqrt2\kern0.2em$。零阶保持下 $A_d=\exp(T_s)\kern0.2em$、$B_d=\exp(T_s)-1\kern0.2em$。沿用连续增益后，采样闭环极点和稳定范围为

$$
\begin{aligned}
\mu_{\mathrm{em}}(T_s)&=1-\sqrt2\,[\exp(T_s)-1],\\
|\mu_{\mathrm{em}}(T_s)|<1
   &\quad\Longleftrightarrow\quad
   0<T_s<\ln(1+\sqrt2)\approx 0.8814\,\mathrm{s}.
\end{aligned}
\tag{9}
$$

直接 DLQR 使用同一连续指标的等价离散权重。此例的权重为 $q_d=[\exp(2T_s)-1]/2\kern0.2em$、$m_d=q_d-B_d\kern0.2em$、$r_d=q_d-2B_d+2T_s\kern0.2em$。两种设计的闭环谱半径如下。

| $T_s\kern0.2em$（s） | 连续增益采样实现 | 直接 DLQR |
| ---: | ---: | ---: |
| 0.10 | 0.8513 | 0.8681 |
| 0.50 | 0.0826 | 0.4893 |
| 0.90 | 1.0642 | 0.2667 |
| 1.00 | 1.4300 | 0.2269 |

当 $T_s=0.90\,\mathrm{s}\kern0.2em$ 时，两种设计分处稳定边界两侧。当 $T_s=0.50\,\mathrm{s}\kern0.2em$ 时，连续增益的谱半径更小。直接 DLQR 优化的目标还包括输入能量，因此需要结合二次代价和时域响应解读谱半径。

**给仿真组的指标。** 倒立摆仿真可在同一零阶保持对象、同一初态下，对每个 $T_s\kern0.2em$ 计算两种闭环矩阵的谱半径 $\rho(F)=\max_i|\mu_i(F)|\kern0.2em$，用 $\rho=1\kern0.2em$ 标出边界，再对照代表工况下的摆角峰值和峰值推力。若比较累计二次代价，在相同物理时长内使用同一连续权重。

### 2.3 单输入状态反馈的频域裕度

在输入端断环的标准单输入全状态反馈设置下，连续 LQR 满足 $|1+L_c(\mathrm j\omega)|\ge1\kern0.2em$，保证的增益倍率范围为 $(1/2,\infty)\kern0.2em$，相角裕度至少为 $60^\circ\kern0.2em$。参考 Lewis §9.5。

对第一部分无交叉权重的单输入 DLQR，取 $B_d=b_d\kern0.2em$、$R=r\kern0.2em$、$z=\exp(\mathrm j\omega)\kern0.2em$。由 Lewis §2.5 式 (2.5-7) 的返回差等式，

$$
\begin{aligned}
g(z)&=(zI-A_d)^{-1}b_d,\qquad L_d(z)=K_\infty g(z),\\
(r+b_d^T P_\infty b_d)|1+L_d(z)|^2
  &=r+g(z)^{\mathrm H}Qg(z)\ge r,\\
|1+L_d(z)|&\ge\alpha,\qquad
\alpha=\sqrt{\frac{r}{r+b_d^T P_\infty b_d}}\in(0,1].
\end{aligned}
\tag{10}
$$

在可直接使用 Nyquist 判据的情形下，标称轨迹避开以 $-1\kern0.2em$ 为圆心、半径 $\alpha\kern0.2em$ 的开圆盘。变化后的增益临界点在原回路上对应 $-1/\gamma\kern0.2em$。相位变化时，单位圆上的临界点与 $-1\kern0.2em$ 的距离为 $2\sin(|\phi|/2)\kern0.2em$。由此得到离散回路的保证范围。

$$
\frac1{1+\alpha}<\gamma<\frac1{1-\alpha},\qquad
|\phi|<2\arcsin(\alpha/2).
\tag{11}
$$

当 $\alpha=1\kern0.2em$ 时，增益倍率的上界为无穷大。当 $\alpha<1\kern0.2em$ 时，理论保证范围较连续情形收窄，实际裕度仍需按给定回路计算。

## 3. 工程调参视角（如 Bryson 法则）、稳态求解与展望

### 3.1 用 Bryson 法则设置权重并调整性能

Bryson 法则以平衡点附近可接受的状态偏差幅值 $\Delta x_i\kern0.2em$ 和输入偏差幅值 $\Delta u_j\kern0.2em$ 为尺度。对角权重取偏差幅值平方的倒数，使各变量在达到各自参考幅值时，对二次代价的贡献处于同一量级。如果实际关心的是性能输出 $z=Hx\kern0.2em$，可先给 $z\kern0.2em$ 定权，再换算状态权重。

$$
Q_{ii}=\frac1{(\Delta x_i)^2},\qquad
R_{jj}=\frac1{(\Delta u_j)^2},\qquad
Q=H^T Q_z H\quad (z=Hx).
\tag{12}
$$

以小车倒立摆的调节问题为例，按车位移、车速、摆角和摆角速度排列状态，控制输入为小车推力。取下表中的参考偏差，作为演示如何产生一组基准权重的示例。

| 变量 | 参考偏差幅值 | 对应对角权重 |
| --- | ---: | ---: |
| 车位移 | 0.20 m | 25 |
| 车速 | 0.50 m/s | 4 |
| 摆角 | 0.10 rad | 100 |
| 摆角速度 | 1.00 rad/s | 1 |
| 推力 | 10 N | 0.01 |

$$
Q=\operatorname{diag}(25,4,100,1),\qquad R=0.01 .
$$

调参时固定采样周期、初态和观察时长，每次只改变一类相对权重。先将摆角权重从 100 试调到 200，观察回正是否加快，以及小车位移和推力是否增大。若峰值推力过高，可单独将输入权重从 0.01 调到 0.02，重算增益，再比较响应。把 $Q\kern0.2em$ 和 $R\kern0.2em$ 同乘一个正数仅会缩放总代价，因此反馈增益由相对权重决定。

回正时间可定义为摆角最后一次进入指定误差带并在剩余观察区间内保持在带内的时刻。另记录最大车位移和峰值推力，检查是否触发饱和。表中的偏差幅值用于设置代价尺度，执行器的实际推力上限由设备或仿真工况给出。

### 3.2 稳态解的计算与验证

1. **确定求解问题。** 按给定采样周期获得 $A_d,B_d\kern0.2em$，选定 $Q,R\kern0.2em$ 并检查第 1 部分的定理条件。若从连续积分代价出发且离散代价含交叉项，先按式 (8) 转换，求解后再还原增益。
2. **求解 DARE 并计算增益。** 用 DARE 求解器得到 $P_\infty\kern0.2em$。也可从零矩阵开始迭代 Riccati 更新，与有限时域递推的结果对照。求增益时直接解下列线性方程。
3. **分别检查数值解和闭环。** 归一化残差用于检查 DARE 是否求解准确，并检查 $P_\infty\kern0.2em$ 的对称半正定性。随后用实际反馈增益代入原离散模型，确认闭环谱半径小于 1。谱半径接近 1 时，结合时域曲线检查恢复时间和峰值推力。

$$
\begin{aligned}
X_0&=0,\qquad X_{j+1}=\mathcal R(X_j),\\
(R+B_d^T P_\infty B_d)K_\infty&=B_d^T P_\infty A_d,\\
\varepsilon_P&=\frac{\lVert P_\infty-\mathcal R(P_\infty)\rVert_{\mathrm F}}
{\max\bigl(1,\lVert P_\infty\rVert_{\mathrm F}\bigr)},\\
\rho(A_d-B_dK_\infty)&<1 .
\end{aligned}
\tag{13}
$$

可进一步以剩余步数 $N-k\kern0.2em$ 为横轴，对比两种终端权重下 $\lVert K(k)-K_\infty\rVert_{\mathrm F}\kern0.2em$ 的变化。取 $S=0\kern0.2em$ 时观察增益逐步趋近稳态值。取 $S=P_\infty\kern0.2em$ 时，递推从 DARE 的不动点出发，全程保持稳态增益。这组对照可直接检验第 1 部分的收敛结论。

### 3.3 展望

**有输入或状态约束时，可衔接模型预测控制（MPC）。** 倒立摆的推力和小车行程都有实际边界。MPC 可在有限预测时域内沿用二次阶段代价，并把这些边界写入约束。在平衡点附近，可用 DLQR 的稳态代价作为终端代价的候选。对比时可以逐步增大初始摆角，观察约束触发情况和恢复时间。

**关心外部扰动的最坏影响时，可衔接 $H_\infty\kern0.2em$ 控制。** 例如把短时外力作为扰动，把摆角和控制输入纳入性能输出。DLQR 提供标称模型上的调节基线，$H_\infty\kern0.2em$ 设计则把扰动到性能输出的最大能量增益纳入目标。可在同一扰动工况下比较摆角峰值、衰减速度和控制代价。

**模型难以精确获得时，可衔接自适应动态规划（ADP）。** 从 DLQR 的二次价值函数和 Bellman 方程出发，可利用状态与输入轨迹估计价值函数参数，再改进反馈策略。在倒立摆案例中，可先用标称 DLQR 产生可比较的轨迹，再用独立工况检验学习后的增益能否稳定系统，以及累计代价是否改善。
