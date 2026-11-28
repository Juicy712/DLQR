# 离散时间线性二次型调节器：有限时域理论推导

## 1　问题背景与本文范围

数字控制器在离散时刻更新控制量，而被控对象通常在连续时间中演化。若数模转换环节采用零阶保持器（zero-order hold，ZOH），则控制量相邻两次更新之间保持不变。于是，可以先求连续对象在采样时刻的精确离散模型，再在该模型上研究离散时间线性二次型调节问题（discrete-time linear quadratic regulator，DLQR）。

本文研究**固定有限时域、自由末端、无输入和状态约束**的 DLQR。内容依次为：连续对象的 ZOH 状态方程离散化；直接给定离散二次型性能指标后的有限时域建模；扫描法及其离散 Riccati 差分方程（difference Riccati equation，DRE）等价形式；动态规划；两条路线的数学联系；DRE 的性质与逆向算法。

本文只离散化被控对象的状态方程，离散二次型性能指标随后直接给定，**不讨论连续二次代价的精确积分离散化**。一般离散极小值原理和一般动态规划原理仅作为已知理论工具引用，不从零证明。中文术语参照钟宜生《最优控制》§7.6.1 的“离散时间系统有限时间最优调节器”和“Riccati 矩阵差分方程”等表述[2]。

## 2　连续对象的 ZOH 离散化

### 2.1　采样与保持约定

考虑连续时不变线性对象

$$
\dot{x}(t)=A_cx(t)+B_cu(t),
\tag{1}
$$

其中，$x(t)\in\mathbb{R}^n$，$u(t)\in\mathbb{R}^m$，$A_c\in\mathbb{R}^{n\times n}$，$B_c\in\mathbb{R}^{n\times m}$。采样周期为固定常数 $T_s>0$，并定义

$$
x(k)=x(kT_s),\qquad
u(t)=u(k),\quad t\in[kT_s,(k+1)T_s).
\tag{2}
$$

因此，$u(k)$ 是第 $k$ 个采样区间内的常值输入。

### 2.2　采样时刻的精确状态方程

线性系统状态解给出

$$
\begin{aligned}
x((k+1)T_s)
={}&e^{A_cT_s}x(kT_s)\\
&+\int_{kT_s}^{(k+1)T_s}
 e^{A_c((k+1)T_s-\sigma)}B_cu(k)\,\mathrm{d}\sigma .
\end{aligned}
\tag{3}
$$

作变量代换 $\tau=(k+1)T_s-\sigma$。由于输入在积分区间内为常数 $u(k)$，式（3）化为

$$
x(k+1)=e^{A_cT_s}x(k)
+\left(\int_0^{T_s}e^{A_c\tau}\,\mathrm{d}\tau\right)B_cu(k).
$$

定义离散系统矩阵

$$
\boxed{
A_d=e^{A_cT_s},\qquad
B_d=\left(\int_0^{T_s}e^{A_c\tau}\,\mathrm{d}\tau\right)B_c
}
\tag{4}
$$

便得到

$$
\boxed{x(k+1)=A_dx(k)+B_du(k).}
\tag{5}
$$

式（5）在采样时刻**精确**描述式（1）在 ZOH 输入下的状态，不是 Euler 近似。该结论对应 Lewis 等[1，Sec. 2.3，式（2.3-1）—（2.3-5），原书 pp. 53–54／PDF pp. 62–63]，此处将教材记号改写为本文统一符号。

**可选注记。**若额外已知 $A_c$ 可逆，则由矩阵指数积分可得 $B_d=A_c^{-1}(A_d-I)B_c$。这只是特殊情形下的计算等式；式（4）的积分定义不要求 $A_c$ 可逆。

## 3　有限时域 DLQR 问题建立

在离散模型中，$x(k)\in\mathbb{R}^n$，$u(k)\in\mathbb{R}^m$，$A_d\in\mathbb{R}^{n\times n}$，$B_d\in\mathbb{R}^{n\times m}$。给定初始状态 $x_0$，状态方程为

$$
x(k+1)=A_dx(k)+B_du(k),\qquad x(0)=x_0.
\tag{6}
$$

设终端时刻 $N$ 为固定正整数，直接给定离散二次型性能指标

$$
\boxed{
J=\frac12x(N)^TSx(N)
+\frac12\sum_{k=0}^{N-1}
\left[x(k)^TQx(k)+u(k)^TRu(k)\right].
}
\tag{7}
$$

各权重矩阵的维数和假设为

| 矩阵 | 维数 | 假设与作用 |
|---|---:|---|
| $S$ | $n\times n$ | $S=S^T\succeq0$，终端状态权重 |
| $Q$ | $n\times n$ | $Q=Q^T\succeq0$，运行状态权重 |
| $R$ | $m\times m$ | $R=R^T\succ0$，输入权重 |

其中，$M\succeq0$ 表示对称矩阵 $M$ 正半定，$M\succ0$ 表示对称矩阵 $M$ 正定。后文还将使用 $P(k)\in\mathbb{R}^{n\times n}$、$K(k)\in\mathbb{R}^{m\times n}$ 和 $G(k)\in\mathbb{R}^{m\times m}$。

终端时刻 $N$ 固定且有限，初始状态 $x_0$ 给定，终端状态 $x(N)$ 不预先固定。决策变量是控制序列

$$
u(0),u(1),\ldots,u(N-1),
$$

状态还必须在每个时刻满足式（6）。运行求和只到 $N-1$，终端代价单独由 $S$ 加权，因此本问题不定义 $u(N)$。除上述权重假设外，不额外引入有限时域推导不需要的能控性、能稳性或能检性条件。

## 4　路线一：扫描法推导

### 4.1　状态—协态条件与自由末端条件

针对式（6）—（7）的特定问题，定义离散步哈密顿函数

$$
H(k)=\frac12\left[x(k)^TQx(k)+u(k)^TRu(k)\right]
+\lambda(k+1)^T\left[A_dx(k)+B_du(k)\right],
\tag{8}
$$

其中，协态 $\lambda(k)\in\mathbb{R}^n$。将离散最优控制条件[1，Sec. 2.2，式（2.2-1）—（2.2-7），原书 pp. 32–33／PDF pp. 41–42]特化到本文的时不变矩阵，得到状态方程

$$
x(k+1)=\frac{\partial H(k)}{\partial\lambda(k+1)}
=A_dx(k)+B_du(k),
\tag{9}
$$

协态方程

$$
\boxed{
\lambda(k)=\frac{\partial H(k)}{\partial x(k)}
=Qx(k)+A_d^T\lambda(k+1)
}
\tag{10}
$$

以及关于控制的驻值条件

$$
0=\frac{\partial H(k)}{\partial u(k)}
=Ru(k)+B_d^T\lambda(k+1).
\tag{11}
$$

由于 $x(N)$ 自由，而终端代价为 $\frac12x(N)^TSx(N)$，末端变分给出终端协态条件

$$
\boxed{\lambda(N)=Sx(N).}
\tag{12}
$$

自由末端并不意味着 $x(N)=0$，也不意味着一般有 $\lambda(N)=0$。

因为 $R\succ0$，式（11）等价于

$$
u(k)=-R^{-1}B_d^T\lambda(k+1).
\tag{13}
$$

代入状态方程（9），得到

$$
x(k+1)=A_dx(k)-B_dR^{-1}B_d^T\lambda(k+1).
\tag{14}
$$

式（10）逆向发展，状态方程则正向发展；式（12）又在终端把二者联系起来。扫描法的目的正是利用这一终端关系消除未来协态。

### 4.2　扫描假设与 Riccati 逆向递推

终端条件（12）表明，在 $k=N$ 时协态与状态成线性关系。为检验这种关系能否向更早时刻保持，引入**扫描假设**

$$
\lambda(k)=P(k)x(k),
\tag{15}
$$

其中，$P(k)\in\mathbb{R}^{n\times n}$ 尚待确定。式（12）立即要求

$$
\boxed{P(N)=S.}
\tag{16}
$$

下面推导使式（15）自洽的 $P(k)$ 递推；若该递推只依赖对象和权重矩阵，而不依赖某条特定状态轨迹，就验证了扫描形式的可行性。

将式（15）在 $k+1$ 时刻的形式代入式（14），有

$$
\left[I_n+B_dR^{-1}B_d^TP(k+1)\right]x(k+1)=A_dx(k).
\tag{17}
$$

对于后文递推产生的正半定 $P(k+1)$，矩阵 $I_n+B_dR^{-1}B_d^TP(k+1)$ 可逆，证明见附录 A。因此，状态正向形式为

$$
\boxed{
x(k+1)=\left[I_n+B_dR^{-1}B_d^TP(k+1)\right]^{-1}A_dx(k).
}
\tag{18}
$$

另一方面，把扫描假设代入协态方程（10），得到

$$
P(k)x(k)=Qx(k)+A_d^TP(k+1)x(k+1).
\tag{19}
$$

再代入式（18）。由于同样的关系可应用于以当前状态为初始状态的子问题，$x(k)$ 可作为任意当前状态处理，故两边的矩阵必须相等：

$$
\boxed{
P(k)=Q+A_d^TP(k+1)
\left[I_n+B_dR^{-1}B_d^TP(k+1)\right]^{-1}A_d.
}
\tag{20}
$$

这就是 Lewis 式（2.2-52）在本文符号下的 DRE[1，原书 pp. 42–43／PDF pp. 51–52]。它由 $P(N)=S$ 逆向递推，而式（18）随后给出状态的正向计算形式。

### 4.3　当前状态反馈与闭环方程

扫描关系还给出 $\lambda(k+1)=P(k+1)x(k+1)$。将其代入式（13），再使用对象方程（6），得

$$
\begin{aligned}
u(k)
&=-R^{-1}B_d^TP(k+1)x(k+1)\\
&=-R^{-1}B_d^TP(k+1)\left[A_dx(k)+B_du(k)\right].
\end{aligned}
$$

把含 $u(k)$ 的项移到左边并左乘 $R$，得到

$$
\left[R+B_d^TP(k+1)B_d\right]u(k)
=-B_d^TP(k+1)A_dx(k).
\tag{21}
$$

定义曲率矩阵

$$
G(k)=R+B_d^TP(k+1)B_d.
\tag{22}
$$

第 7.1 节将证明 $P(k+1)\succeq0$，因而 $G(k)\succeq R\succ0$，式（21）可唯一求解。定义反馈增益

$$
\boxed{
K(k)=\left[R+B_d^TP(k+1)B_d\right]^{-1}
B_d^TP(k+1)A_d
}
\tag{23}
$$

便得到最优状态反馈

$$
\boxed{u^*(k)=-K(k)x(k),\qquad k=0,\ldots,N-1.}
\tag{24}
$$

相应的闭环状态方程为

$$
\boxed{x(k+1)=\left[A_d-B_dK(k)\right]x(k).}
\tag{25}
$$

与式（13）相比，式（24）只使用当前状态，不再显式依赖未来协态；增益可在知道 $P(k+1)$ 后离线计算。

### 4.4　DRE 的主要等价形式

对式（20）应用附录 A 的专用 Woodbury 恒等式，可得标准增益形式

$$
\boxed{
\begin{aligned}
P(k)={}&Q+A_d^TP(k+1)A_d\\
&-A_d^TP(k+1)B_d
\left[R+B_d^TP(k+1)B_d\right]^{-1}
B_d^TP(k+1)A_d .
\end{aligned}
}
\tag{26}
$$

这对应 Lewis 式（2.2-53）。利用式（23），式（26）可立即整理为

$$
\boxed{
P(k)=Q+A_d^TP(k+1)\left[A_d-B_dK(k)\right]
}
\tag{27}
$$

即 Lewis 式（2.2-61）。进一步展开并消去交叉项，可得 Joseph 形式

$$
\boxed{
P(k)=Q+K(k)^TRK(k)
+\left[A_d-B_dK(k)\right]^TP(k+1)
\left[A_d-B_dK(k)\right].
}
\tag{28}
$$

这对应 Lewis 式（2.2-62）；逐项等价性代数见附录 B。式（28）由三个对称正半定项相加组成，特别适合分析 $P(k)$ 的对称半定性。

若额外假设 $P(k+1)$ 可逆，还可把式（26）写为 Lewis 式（2.2-54）的形式

$$
P(k)=Q+A_d^T
\left[P(k+1)^{-1}+B_dR^{-1}B_d^T\right]^{-1}A_d .
\tag{29}
$$

式（29）不是本文递推的必需形式；当 $P(k+1)$ 奇异时不能使用。相反，式（26）—（28）不要求 $P(k+1)$ 可逆。

### 4.5　配方法与最优代价

扫描条件最初来自驻值分析。为直接验证反馈律（24）使性能指标达到全局最小，使用望远镜恒等式

$$
\frac12\sum_{k=0}^{N-1}
\left[x(k+1)^TP(k+1)x(k+1)-x(k)^TP(k)x(k)\right]
=\frac12x(N)^TSx(N)-\frac12x_0^TP(0)x_0.
\tag{30}
$$

把式（30）的左端减右端作为零加入式（7），整理得

$$
J=\frac12x_0^TP(0)x_0
+\frac12\sum_{k=0}^{N-1}
\left[x(k+1)^TP(k+1)x(k+1)
+x(k)^T(Q-P(k))x(k)+u(k)^TRu(k)\right].
\tag{31}
$$

代入状态方程、DRE（26）和增益定义（23），求和中的每一项都可配方，完整展开见附录 C。结果为

$$
\boxed{
J=\frac12x_0^TP(0)x_0
+\frac12\sum_{k=0}^{N-1}
\left[u(k)+K(k)x(k)\right]^TG(k)
\left[u(k)+K(k)x(k)\right].
}
\tag{32}
$$

由于 $G(k)\succ0$，求和项对任意控制序列均非负；它当且仅当 $u(k)=-K(k)x(k)$ 对每个 $k$ 成立时取零。因此，式（24）确实给出全局最优控制，且最优总代价为

$$
\boxed{J^*(x_0)=\frac12x_0^TP(0)x_0.}
\tag{33}
$$

这一配方思路对应 Lewis 式（2.2-63）—（2.2-69）[1，原书 pp. 45–46／PDF pp. 54–55]；式（31）—（33）是本文在统一起始时刻 $k=0$ 后给出的推导。

## 5　路线二：动态规划推导

### 5.1　代价到终端与本问题的 Bellman 递推

对任意 $k=0,\ldots,N$，以 $x(k)=x$ 为当前状态，定义剩余控制序列 $u_{k:N-1}=\{u(k),\ldots,u(N-1)\}$ 所对应的代价到终端（cost-to-go）

$$
J_k(x,u_{k:N-1})
=\frac12x(N)^TSx(N)
+\frac12\sum_{j=k}^{N-1}
\left[x(j)^TQx(j)+u(j)^TRu(j)\right],
\qquad x(k)=x,
\tag{34}
$$

其中后续状态由式（6）生成。定义最优值函数

$$
V_k(x)=\min_{u(k),\ldots,u(N-1)}J_k(x,u_{k:N-1}).
\tag{35}
$$

在终端没有运行代价，故

$$
\boxed{V_N(x)=\frac12x^TSx.}
\tag{36}
$$

本问题使用的最优性递推为：把当前输入与其后的最优行为分开，便有

$$
\boxed{
V_k(x)=\min_u\left\{
\frac12x^TQx+\frac12u^TRu
+V_{k+1}(A_dx+B_du)\right\},
\qquad k=N-1,\ldots,0.
}
\tag{37}
$$

这里只陈述并应用本问题的 Bellman 递推，不证明一般动态规划原理。Lewis 的 Example 6.2-2 给出了同一推导的精炼版本[1，原书 pp. 270–271／PDF pp. 279–280]；下面显式写出首步和一般归纳步骤。

### 5.2　首步：显式计算 $k=N-1$

由式（36）和式（37），

$$
V_{N-1}(x)=\min_u\left\{
\frac12x^TQx+\frac12u^TRu
+\frac12(A_dx+B_du)^TS(A_dx+B_du)\right\}.
\tag{38}
$$

利用 $S=S^T$ 展开，得到关于 $u$ 的二次函数

$$
\begin{aligned}
V_{N-1}(x)=\min_u\bigg\{&
\frac12x^T\left(Q+A_d^TSA_d\right)x
+x^TA_d^TSB_du\\
&+\frac12u^T\left(R+B_d^TSB_d\right)u
\bigg\}.
\end{aligned}
\tag{39}
$$

记花括号内的函数为 $\Phi_{N-1}(u;x)$。其梯度和 Hessian 分别为

$$
\nabla_u\Phi_{N-1}
=\left(R+B_d^TSB_d\right)u+B_d^TSA_dx,
\qquad
\nabla_u^2\Phi_{N-1}=R+B_d^TSB_d.
\tag{40}
$$

由 $R\succ0$ 和 $S\succeq0$，对任意 $z\neq0$ 都有

$$
z^T\left(R+B_d^TSB_d\right)z
=z^TRz+(B_dz)^TS(B_dz)>0.
$$

故 Hessian 严格正定，$\Phi_{N-1}$ 是关于 $u$ 的严格凸二次函数，唯一驻点就是唯一全局最小点。因此

$$
K(N-1)=\left(R+B_d^TSB_d\right)^{-1}B_d^TSA_d,
\qquad
u^*(N-1)=-K(N-1)x.
\tag{41}
$$

将式（41）代回式（39），可整理为

$$
\begin{aligned}
V_{N-1}(x)
={}&\frac12x^T\bigg[
Q+K(N-1)^TRK(N-1)\\
&+\left(A_d-B_dK(N-1)\right)^TS
\left(A_d-B_dK(N-1)\right)\bigg]x\\
={}&\frac12x^TP(N-1)x.
\end{aligned}
\tag{42}
$$

这里定义的 $P(N-1)$ 正是式（28）在 $k=N-1$、$P(N)=S$ 时的结果，因而首步已经与扫描法一致。

### 5.3　一般步：二次型归纳与唯一全局最小化

作逆向归纳假设

$$
V_{k+1}(\xi)=\frac12\xi^TP(k+1)\xi,
\qquad P(k+1)=P(k+1)^T\succeq0.
\tag{43}
$$

式（36）说明该假设在终端成立，且 $P(N)=S$。将式（43）代入 Bellman 递推（37），仿照首步展开：

$$
V_k(x)=\min_u\left\{
\frac12x^T\left[Q+A_d^TP(k+1)A_d\right]x
+x^TA_d^TP(k+1)B_du
+\frac12u^TG(k)u
\right\},
\tag{44}
$$

其中 $G(k)$ 已由式（22）定义。记花括号内函数为 $\Phi_k(u;x)$，则

$$
\nabla_u\Phi_k=G(k)u+B_d^TP(k+1)A_dx,
\qquad
\nabla_u^2\Phi_k=G(k).
\tag{45}
$$

由归纳假设 $P(k+1)\succeq0$ 和 $R\succ0$，有 $G(k)\succeq R\succ0$。因此，式（44）仍是严格凸二次最小化，唯一全局最小点由梯度为零确定。由此重新得到

$$
\boxed{
K(k)=G(k)^{-1}B_d^TP(k+1)A_d
}
\tag{46}
$$

和

$$
\boxed{u^*(k)=-K(k)x.}
\tag{47}
$$

把 $u=-K(k)x$ 代回式（44），并合并关于 $x$ 的二次项，得到

$$
\begin{aligned}
V_k(x)
={}&\frac12x^T\bigg[
Q+K(k)^TRK(k)\\
&+\left(A_d-B_dK(k)\right)^TP(k+1)
\left(A_d-B_dK(k)\right)\bigg]x\\
={}&\frac12x^TP(k)x.
\end{aligned}
\tag{48}
$$

所以归纳形式在 $k$ 时刻继续成立，并且

$$
\boxed{
P(k)=Q+K(k)^TRK(k)
+\left[A_d-B_dK(k)\right]^TP(k+1)
\left[A_d-B_dK(k)\right].
}
\tag{49}
$$

式（49）与扫描法的 Joseph 形式（28）完全相同。由附录 B，它也等价于式（26）的标准 DRE。至此，从 $P(N)=S$ 开始，对 $k=N-1,\ldots,0$ 依次执行上述最小化，就完成了逆向归纳。

特别地，初始状态为 $x_0$ 时，全问题的最优代价为

$$
\boxed{
J^*(x_0)=V_0(x_0)=\frac12x_0^TP(0)x_0.
}
\tag{50}
$$

这与扫描法的式（33）一致。

## 6　两条路线的统一与逻辑区别

两条路线使用相同的终端矩阵 $P(N)=S$，得到相同的反馈增益（23）／（46）、相同的 DRE（26）、（28）／（49），以及相同的最优代价（33）／（50）。逆向递推由终端条件唯一确定，因此两种方法中的 $P(k)$ 和 $K(k)$ 不只是形式相似，而是同一序列。

$P(k)$ 在两种解释中同时出现：在扫描法中，它是协态与状态之间的线性映射核；在动态规划中，由 $V_k(x)=\frac12x^TP(k)x$ 可得

$$
\nabla V_k(x)=P(k)x,
\qquad \nabla^2V_k(x)=P(k).
\tag{51}
$$

因此，沿最优轨迹有

$$
\boxed{\lambda(k)=\nabla V_k(x(k))=P(k)x(k).}
$$

也就是说，协态等于最优值函数对当前状态的梯度，而 Riccati 矩阵同时是值函数的 Hessian。

两种推导的逻辑起点并不相同：

- **扫描法**从状态—协态条件和自由末端条件出发，用扫描关系把两点边值结构转化为 Riccati 逆向递推，再消去未来协态得到反馈；式（32）的配方进一步验证全局最优性。
- **动态规划**从最优剩余代价出发，在每个时刻直接求解严格凸的 Bellman 单步最小化，并通过值函数的二次型结构完成逆向归纳；Hessian $G(k)\succ0$ 在每一步直接给出唯一全局最小值。

因此，两条路线的逻辑起点和最优性论证不同，但得到相同的有限时域解。

## 7　DRE 的性质与逆向算法

### 7.1　对称半定性与求逆条件

**命题。**在上述权重假设下，由 $P(N)=S$ 和 Joseph 形式（49）生成的每个 $P(k)$ 都是对称正半定矩阵。

**证明。**采用反向数学归纳。$P(N)=S$ 由假设对称正半定。若 $P(k+1)$ 对称正半定，则对任意 $z\in\mathbb{R}^n$，由式（49）有

$$
\begin{aligned}
z^TP(k)z={}&z^TQz+\left[K(k)z\right]^TR\left[K(k)z\right]\\
&+\left[(A_d-B_dK(k))z\right]^TP(k+1)
\left[(A_d-B_dK(k))z\right]\geq0.
\end{aligned}
$$

右端三个矩阵项均为对称矩阵，故 $P(k)$ 对称；其二次型的非负性分别来自 $Q\succeq0$、$R\succ0$ 和归纳假设。于是 $P(k)\succeq0$，归纳成立。$\blacksquare$

正半定不蕴含正定。例如 $Q=S=0$ 时，递推可产生零矩阵，因此不能据此宣称 $P(k)\succ0$。但对任意 $z\in\mathbb{R}^m$，

$$
z^TG(k)z=z^TRz+(B_dz)^TP(k+1)(B_dz)\geq z^TRz,
$$

即

$$
G(k)=R+B_d^TP(k+1)B_d\succeq R\succ0.
\tag{52}
$$

所以增益公式中的 $G(k)$ 始终可逆，且式（44）的单步最小值始终唯一。含 $P(k+1)^{-1}$ 的式（29）则需要额外的 $P(k+1)$ 可逆条件，不能由上述命题推出。

### 7.2　有限时域增益为何通常随时间变化

虽然 $A_d,B_d,Q,R$ 均时不变，DRE 的边界值 $P(N)=S$ 仍位于固定终端，$P(k)$ 是从该终端向回传播的矩阵序列。一般地，

$$
P(N-1)=Q+A_d^TSA_d
-A_d^TSB_d(R+B_d^TSB_d)^{-1}B_d^TSA_d.
\tag{53}
$$

式（53）右端通常不等于 $S$，因此下一步计算出的增益也不必等于前一步。换言之，**对象和权重时不变并不意味着有限时域最优反馈增益恒定**；$K(k)$ 的时间变化来自有限时域终端条件，而不是把系统矩阵改成了时变矩阵。

### 7.3　离线逆向递推

数学公式用矩阵逆表达较为紧凑；实际计算时，不应显式形成 $G(k)^{-1}$，而应求解线性矩阵方程 $G(k)K(k)=F(k)$。下面的伪代码给出完整的离线递推。

```text
输入：A_d，B_d，Q，R，S，N
令 P(N) ← S

对 k = N-1，N-2，…，0：
    G(k) ← R + B_d^T P(k+1) B_d
    F(k) ← B_d^T P(k+1) A_d
    求解线性矩阵方程 G(k) K(k) = F(k)，得到 K(k)
    A_cl(k) ← A_d - B_d K(k)
    P(k) ← Q + K(k)^T R K(k) + A_cl(k)^T P(k+1) A_cl(k)

保存：P(0)，以及 K(0)，K(1)，…，K(N-1)
```

递推从 $P(N)=S$ 开始，第一个计算的是 $K(N-1)$。本问题不计算 $K(N)$，也不存在控制序列中的 $u(N)$。

### 7.4　前向生成最优轨迹

若需要由给定 $x_0$ 生成最优状态和输入序列，可在离线递推完成后执行：

```text
输入：x_0，A_d，B_d，以及已保存的 K(0)，…，K(N-1)
令 x(0) ← x_0

对 k = 0，1，…，N-1：
    u*(k) ← -K(k) x(k)
    保存 u*(k)
    x(k+1) ← A_d x(k) + B_d u*(k)

保存：x(0)，…，x(N) 和 u*(0)，…，u*(N-1)
```

在数字控制实施中，$u^*(k)$ 在相应采样区间内经 ZOH 保持；这里的伪代码只生成数学模型上的最优序列。增益计算使用线性矩阵方程求解，而轨迹递推不需要计算任何矩阵逆。

## 8　小结

本文首先由连续对象和 ZOH 约定推出采样时刻精确的离散状态方程，再直接给定离散二次型性能指标，建立了固定有限时域、自由末端、无约束的 DLQR 问题。扫描法从状态—协态条件及扫描关系出发，动态规划从最优值函数和逐步全局最小化出发，两条路线得到相同的

$$
P(N)=S,\qquad u^*(k)=-K(k)x(k),
$$

相同的 DRE 和最优代价 $J^*(x_0)=\frac12x_0^TP(0)x_0$。Joseph 形式证明了 $P(k)$ 的对称半定性，并保证曲率矩阵 $G(k)$ 严格正定；有限时域反馈增益通常仍随 $k$ 变化。无穷时域稳态问题不在本文范围内。

## 附录 A　Woodbury 恒等式与扫描矩阵的可逆性

本文只需要下列专用恒等式，而不展开一般分块矩阵理论。设 $P=P^T\succeq0$，$R=R^T\succ0$，并记 $G=R+B^TPB$，其余矩阵维数与正文一致，则

$$
P-PB(R+B^TPB)^{-1}B^TP
=P\left(I+BR^{-1}B^TP\right)^{-1}.
\tag{54}
$$

这就是把式（20）化为式（26）时使用的 Woodbury 等价形式，其依据是 Lewis 的矩阵求逆引理[1，Appendix A，式（A.2-11），原书 p. 520／PDF p. 529]。将式（54）中的 $P,B$ 分别取为 $P(k+1),B_d$，左乘 $A_d^T$、右乘 $A_d$ 并加上 $Q$，即得式（26）。

当 $P$ 额外可逆时，同一矩阵求逆引理还给出

$$
P-PB(R+B^TPB)^{-1}B^TP
=\left(P^{-1}+BR^{-1}B^T\right)^{-1},
\tag{55}
$$

由此得到式（29）。若 $P$ 奇异，式（26）的标准形式仍可使用，但式（55）右侧及式（29）因含 $P^{-1}$ 而失去意义。

扫描形式所用矩阵的可逆性无需假设 $P$ 可逆。由行列式恒等式 $\det(I+CD)=\det(I+DC)$，有

$$
\begin{aligned}
\det\left(I_n+B_dR^{-1}B_d^TP\right)
&=\det\left(I_m+R^{-1}B_d^TPB_d\right)\\
&=\det(R^{-1})\det\left(R+B_d^TPB_d\right)>0.
\end{aligned}
\tag{56}
$$

最后一个不等式来自 $R^{-1}\succ0$ 和 $R+B_d^TPB_d\succ0$。因此，式（18）和式（20）中的求逆在本文递推条件下均有效。

## 附录 B　紧凑形式与 Joseph 形式的等价性

固定 $k$，简记

$$
P=P(k+1),\qquad K=K(k),\qquad G=R+B_d^TPB_d,
$$

则 $GK=B_d^TPA_d$。展开 Joseph 形式中的闭环项：

$$
\begin{aligned}
&K^TRK+(A_d-B_dK)^TP(A_d-B_dK)\\
={}&A_d^TPA_d-A_d^TPB_dK-K^TB_d^TPA_d
+K^T(R+B_d^TPB_d)K\\
={}&A_d^TPA_d-A_d^TPB_dK
=A_d^TP(A_d-B_dK),
\end{aligned}
\tag{57}
$$

其中第二个等号使用了 $K^TGK=K^TB_d^TPA_d$。两边加上 $Q$，即证明式（27）与式（28）等价；再由式（23）展开 $A_d^TPB_dK$，可见它们也等价于式（26）。

## 附录 C　最优代价配方的完整代数

固定求和中的时刻 $k$，将 $x(k+1)=A_dx(k)+B_du(k)$ 代入式（31）的被求和项，得到

$$
\begin{aligned}
&x(k+1)^TP(k+1)x(k+1)
+x(k)^T(Q-P(k))x(k)+u(k)^TRu(k)\\
={}&x(k)^T\left[A_d^TP(k+1)A_d+Q-P(k)\right]x(k)\\
&+2x(k)^TA_d^TP(k+1)B_du(k)
+u(k)^TG(k)u(k).
\end{aligned}
\tag{58}
$$

由 DRE（26），

$$
A_d^TP(k+1)A_d+Q-P(k)
=A_d^TP(k+1)B_dG(k)^{-1}B_d^TP(k+1)A_d
=K(k)^TG(k)K(k).
$$

又由 $G(k)K(k)=B_d^TP(k+1)A_d$ 及 $G(k)=G(k)^T$，有

$$
A_d^TP(k+1)B_d=K(k)^TG(k).
$$

因此，式（58）恰为

$$
\left[u(k)+K(k)x(k)\right]^TG(k)
\left[u(k)+K(k)x(k)\right].
\tag{59}
$$

逐时刻代回即得式（32）。由于 $G(k)\succ0$，平方项为零当且仅当 $u(k)+K(k)x(k)=0$，这也给出最优反馈的唯一性。

## 9　参考资料

[1] Lewis, F. L., Vrabie, D. L., & Syrmos, V. L. *Optimal Control*, 3rd ed., John Wiley & Sons, 2012。本文核验和使用的具体位置如下：

- Sec. 2.2，式（2.2-1）—（2.2-7）及 Table 2.2-1，原书 pp. 32–33／PDF pp. 41–42：DLQR 模型、哈密顿函数、状态—协态条件和权重假设。
- Sec. 2.2，式（2.2-45）—（2.2-62），原书 pp. 41–44／PDF pp. 50–53：自由末端扫描法、DRE 各式、反馈增益、闭环方程和 Joseph 形式。
- Sec. 2.2，式（2.2-63）—（2.2-69），原书 pp. 45–46／PDF pp. 54–55：配方法与最优代价。
- Sec. 2.3，式（2.3-1）—（2.3-5），原书 pp. 53–54／PDF pp. 62–63：连续对象的 ZOH 离散化。
- Sec. 6.2，Example 6.2-2，例题内式（1）—（17），原书 pp. 270–271／PDF pp. 279–280：动态规划推导 DLQR。
- Appendix A.2，式（A.2-11），原书 p. 520／PDF p. 529：矩阵求逆引理；Appendix A.3—A.4，原书 pp. 521–524／PDF pp. 530–533：二次型正定性、梯度与 Hessian。

[2] 钟宜生：《最优控制》，§7.6、§7.6.1，原书 pp. 125–127／工作区 PDF pp. 140–142，式（7.6.1）—（7.6.4）及定理 7.11。本文仅据此核对“离散时间系统有限时间最优调节器”“二次型性能指标”“最优代价函数”和“Riccati 矩阵差分方程”等中文术语；具体公式推导以文献[1]为主要依据。
