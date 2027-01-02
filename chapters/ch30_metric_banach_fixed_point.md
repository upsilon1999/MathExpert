# 第 30 章：度量空间、巴拿赫空间与压缩映射定理

---

## 1. 章节导读与知识坐标

- **前置依赖**：
  - [第 01 章：数理逻辑、证明方法与集合论语言](./ch01_logic_proofs_sets.md)（等价关系与等价类）
  - [第 02 章：映射、函数、实数完备性与上下确界](./ch02_maps_reals_sup_inf.md)（$\sup/\inf$、实数完备性与有理数空洞）
  - [第 05 章：数列极限、级数收敛与自然常数 $e$](./ch05_sequences_series_e.md)（柯西列、几何级数、$p$-级数与 Weierstrass $M$-判别法）
  - [第 06 章：函数极限、连续性与 Lipschitz 连续](./ch06_limits_continuity_lipschitz.md)（一致连续、Lipschitz 连续与闭区间极值定理 EVT）
  - [第 07 章：一元微分学、中值定理与泰勒展开](./ch07_differentiation_mvt_taylor.md)（Lagrange 中值定理与 Young 不等式）
  - [第 08 章：一元积分学、反常积分与微积分基本定理](./ch08_integration_improper_ftc.md)（Riemann 积分与两类反常 $p$-积分分水岭）
  - [第 10 章：向量空间、子空间、基与维数](./ch10_vector_spaces_subspaces_basis.md)（向量空间公理与商空间 $V/U$）
  - [第 15 章：特征值、特征向量、Schur 分解与 Jordan 标准型](./ch15_eigenvalues_schur_jordan.md)（谱半径 $\rho(\mathbf{B})<1$ 收敛定理）与 [第 17 章：奇异值分解、极分解、伪逆与矩阵范数](./ch17_svd_pseudoinverse_matrix_norms.md)（矩阵诱导算子范数）
  - [第 19 章：$\mathbb{R}^n$ 的度量拓扑与高维反直觉几何](./ch19_rn_topology_high_dim_geometry.md)（有限维范数等价性、Hölder/Minkowski 不等式与 Heine-Borel 定理）
  - [第 20 章：多元微分学、雅可比、海森与隐函数定理](./ch20_multivariate_calculus_jacobian_hessian_ift.md)（反函数定理的 $\frac{1}{2}$-压缩迭代伏笔）与 [第 24 章：常微分方程（ODE）基础与存在唯一性](./ch24_ode_basics_picard_lindelof.md)（Picard-Lindelöf 存在唯一性伏笔）
- **本章核心问题**：
  1. 当我们把数学舞台从有限维欧氏空间 $\mathbb{R}^n$ 推向**无穷维空间**——点不再是一串有限个数，而是一整条连续函数曲线、一列无穷长数组、一块随机曲面甚至一个算子——我们该如何严格定义“两个函数靠得很近”与“空间没有窟窿（完备）”？为什么在 $\mathbb{R}^n$ 里天经地义的三大铁律（**范数等价、完备性不受换范数影响、有界闭集必紧**）一踏进无穷维世界就瞬间全线崩塌？
  2. 为什么数值方程求根迭代 $x_{n+1}=\cos x_n$、线性方程组迭代 $\mathbf{x}_{k+1}=\mathbf{B}\mathbf{x}_k+\mathbf{c}$、Ch 20 的反函数定理、Ch 24 的 Picard-Lindelöf 微分方程存在唯一性，乃至 Fredholm 积分方程，表面风马牛不相及，底层却全部由同一把“万能铁锤”一击定音——**巴拿赫不动点定理（压缩映射原理）**？
- **本章知识清单**：
  - **抽象度量空间（Metric Space）**：距离四公理与反三角不等式、六大经典模型（离散度量、$\mathbb{R}^n$、序列空间 $\ell^p$、连续函数空间 $C[a,b]$ 配 $d_\infty/d_1$、有界函数空间 $B(S)$、伪度量辨析）、开球/开闭集/序列收敛/连续三等价刻画/Lipschitz 与一致连续/等距同构；
  - **完备性（Completeness）与巴拿赫空间（Banach Space）**：柯西列与完备子空间 $\iff$ 闭子空间、赋范线性空间与 Banach 空间定义、**级数绝对收敛判定 Banach 空间的充要定理**、三大经典 Banach 空间 $(C[a,b],\|\cdot\|_\infty)$、$(\ell^p,\|\cdot\|_p)$（$1\le p\le\infty$）与 $(\mathbb{R}^n,\|\cdot\|)$ 的零跳步完备性证明；
  - **无穷维空间的三大震撼颠覆（对比 Ch 19！）**：范数不等价铁证（$f_n(x)=x^n$）、$(C[0,1],\|\cdot\|_1)$ 与 $(C[0,1],\|\cdot\|_2)$ 的非完备漏洞（连续斜坡列逼近阶跃函数）、**无穷维闭单位球不再紧**（$\ell^2$ 标准基两两距 $\sqrt{2}$ 正式闭环 Ch 19 伏笔！）与 Riesz 引理直觉；
  - **巴拿赫不动点定理（Banach Fixed-Point Theorem / Contraction Mapping Principle）**：完整零跳步证明（存在性、唯一性、**先验与后验双误差界**）、条件缺一不可四大经典反例（缺完备、$q=1$ 平移、严格弱压缩 $\ln(1+e^x)$、不自映）、**迭代压缩推论（$T^m$ 压缩 $\implies T$ 有唯一不动点）**、以及**跨章升华 Ch 24 Picard-Lindelöf 定理**的双路线优雅证明（迭代阶乘压缩法 + **Bielecki 加权指数范数**一步直接变压缩！）；
  - **$L^p$ 函数空间（$1\le p\le\infty$）与积分版 Hölder / Minkowski 不等式**：商去“几乎处处为零”子空间解决正定性漏洞、**积分版 Hölder 与 Minkowski 不等式零跳步严证**、本质上确界 $L^\infty$ 直觉，以及**有限区间 $L^p(a,b)$ 与无穷序列 $\ell^p$ 完全相反的嵌套方向**（$L^r(a,b)\subsetneq L^p(a,b)$ vs $\ell^p\subsetneq \ell^r$）！

---

## 2. 从已知出发（平滑过渡）

欢迎正式踏入 **第 7 卷《泛函分析基础——度量空间、希尔伯特空间与再生核》**！

回望前六卷，我们其实已经在无数个路口悄悄摸到了“泛函分析”的大门：
- 在 **Ch 10** 中，我们发现所有连续函数构成的集合 $C[a, b]$ 竟然完美满足向量空间的全部八条公理——**函数本身就是“无穷维向量”！**
- 在 **Ch 14** 中，我们在 $C[-1,1]$ 上定义了积分内积 $\langle f, g\rangle = \int_{-1}^1 f(x)g(x)\,dx$，用 Gram-Schmidt 造出了 Legendre 正交多项式；
- 在 **Ch 19** 中，我们把一维的“绝对值距离 $|x-y|$”推广到 $\mathbb{R}^n$ 中的 $L_p$ 范数距离 $\|\mathbf{x}-\mathbf{y}\|_p$，建立了开闭集、完备性与紧集；
- 在 **Ch 20** 的反函数定理与 **Ch 24** 的 Picard-Lindelöf 定理中，我们两次手写了几乎一模一样的“构造迭代序列 $\to$ 证明它是柯西列 $\to$ 利用完备性拿极限 $\to$ 检验极限是唯一解”的硬核证明！
- 在 **Ch 27–28** 的傅里叶分析中，我们反复见到 $L^1(\mathbb{R})$、$L^2(\mathbb{R})$ 与 $\ell^1(\mathbb{Z})$ 这些函数空间符号。

泛函分析（Functional Analysis）的诞生，本质上就是数学家们做了一次惊人的**统一抽象**：
> 既然数字、向量、矩阵、数列、连续函数、微分方程的解全都可以被看作“某个抽象空间里的**点**”，既然我们做分析真正依赖的不过是**“两点之间怎么量距离”**以及**“柯西列有没有极限落脚点”**这两件事，那何不把它们抽离成极简的公理体系——**度量空间**与**巴拿赫空间**——一次证完所有核心定理，然后一劳永逸地横扫方程、积分方程、微分方程与算子理论？！

不过，踏出有限维舒适区是有惊人代价的：在 $\mathbb{R}^n$ 里屡试不爽的三条直觉（换范数无所谓、连续函数空间自然完备、有界闭球一定紧），在无穷维函数空间里将**接连爆雷**。本章就带你亲手拆解每一颗雷，并铸就你进入现代论文世界的第一把泛函重剑！

---

## 3. 核心直觉与几何图像（Intuition First）

在切入公理与证明之前，先把四幅核心几何图像刻进脑海：

1. **度量空间 = 丢掉坐标系与方向，只留一把“满足三角绕路法则”的尺子**：
   - 在 $\mathbb{R}^n$ 里，你既能做加法、数乘，又能算夹角、算距离；
   - **度量空间（Metric Space）**做到了极致的“断舍离”：集合 $X$ 里的元素甚至不需要能相加（比如全球城市集合、DNA 字符串集合、概率分布集合！），只要给任意两点 $(x, y)$ 规定一个非负实数 $d(x, y)$，满足“自己到自己为 $0$、来回一样远、绕道第三方绝不会更近”，整套开球、闭集、极限、连续与完备性就能立刻原封不动地运转起来！
   - 若在此基础上，空间本身还是个向量空间，且距离是由向量长度尺子 $\|\cdot\|$ 诱导的 $d(x, y) = \|x - y\|$，再加上“空间没有窟窿（完备）”，就得到了分析学最经典的舞台——**巴拿赫空间（Banach Space）**。

2. **完备性 = “纸面上没有扎破的针孔”**：
   - 想象有理数轴 $\mathbb{Q}$：数列 $1,\; 1.4,\; 1.41,\; 1.414,\; \dots$ 越聚越紧（是货真价实的柯西列），但它们拼命奔赴的目的地 $\sqrt{2}$ 竟然是个**空洞**，根本不在 $\mathbb{Q}$ 里！
   - 放到函数空间同样如此！把连续函数空间 $C[0,1]$ 配上“面积距离” $d_1(f, g) = \int_0^1 |f(x)-g(x)|\,dx$，你可以画一列越来越陡峭的连续斜坡函数，它们彼此之间的面积差趋于 $0$（铁板钉钉的柯西列），可它们的极限却是一个**垂直断崖的阶跃函数**——一脚踩出了 $C[0,1]$ 的大门！这个“断崖窟窿”意味着 $(C[0,1], d_1)$ **不完备**；只有把所有这些窟窿全部补齐（这正是 Ch 33 Lebesgue 积分要干的大事！），才能得到完备的 $L^1[0,1]$ 空间！

3. **巴拿赫不动点定理 = “往地板上扔一张缩印的本地地图”**：
   - 想象你正站在一个封闭的展厅 $X$ 里（完备，跑不出去也踩不空），手里拿着一张展厅的高精度缩印地图，把地图平铺在展厅地板上。
   - 映射 $T$ 就是“把展厅里每个真实位置 $x$ 映射到它在地图上对应的点 $T(x)$”。因为地图是按严格比例 $q \in (0, 1)$（例如 $q = 1/100$）缩印的，展厅里任意两点相距 $10$ 米，地图上就只相距 $10$ 厘米——这就是**压缩映射（Contraction）**！
   - 神奇的事情发生了：不论你把地图怎么放、怎么旋转，地板上**必然存在且仅存在唯一一个点 $x^*$**，地图上标出的 $x^*$ 恰好精准压在展厅真实的 $x^*$ 正上方（$T(x^*) = x^*$）！而且怎么找到它？**闭着眼睛随便选个起点 $x_0$**，走到地图上 $x_0$ 的位置记为 $x_1$，再走到地图上 $x_1$ 的位置记为 $x_2$……每走一步，你离宝藏 $x^*$ 的距离至少乘以 $q$，按几何级数 $q^n$ 死死锁进那个唯一不动点！

4. **为什么无穷维空间处处反直觉？——“能量可以躲进无穷多个正交口袋，也可以挤进无限窄的针尖”**：
   - 在有限维 $\mathbb{R}^n$ 里，所有坐标就 $n$ 个，想让总面积很小就必须每个点都不高；但在无穷维函数空间 $C[0,1]$ 里，函数 $f_n(x)=x^n$ 死死把最右端钉在高度 $1$（最高点范数 $\|f_n\|_\infty \equiv 1$），却把曲线压成一根贴着底边、只有 $1/n$ 宽的极细针尖，于是总面积 $\|f_n\|_1 = \frac{1}{n+1} \to 0$！**同一列函数，用尺子 A 量纹丝不动，用尺子 B 量已经缩成零——两把尺子彻底分裂！**
   - 而在无穷序列空间 $\ell^2$ 里，标准基向量 $\mathbf{e}^{(1)}=(1,0,0,\dots),\; \mathbf{e}^{(2)}=(0,1,0,\dots),\; \mathbf{e}^{(3)}=(0,0,1,\dots),\; \dots$ 全部老老实实待在半径为 $1$ 的闭单位球面上，但它们彼此垂直、两两相距恒为 $\sqrt{2}$，永远拉不近！有限维闭球挤不下无穷多个彼此隔开 $\sqrt{2}$ 的球，但无穷维空间有**无穷多个互相垂直的房间**，把它们排得松松垮垮——因此闭单位球**不再紧致**！

---

## 4. 严谨定义、核心定理与无跳步推导（Rigorous Core）

### 4.1 抽象度量空间、度量拓扑与完备性

#### 定义 30.1（度量空间，Metric Space）
设 $X$ 为非空集合。若映射 $d: X \times X \to \mathbb{R}$ 对任意 $x, y, z \in X$ 满足以下四条公理（其中非负性可由后三条推出，习惯上并列写出）：
1. **非负性与正定性（Non-negativity & Positivity）**：$d(x, y) \ge 0$，且 $d(x, y) = 0 \iff x = y$；
2. **对称性（Symmetry）**：$d(x, y) = d(y, x)$；
3. **三角不等式（Triangle Inequality）**：$d(x, z) \le d(x, y) + d(y, z)$，

则称 $d$ 为 $X$ 上的一个**度量（Metric / 距离函数）**，称有序对 $(X, d)$ 为一个**度量空间（Metric Space）**。

> 💡 **两个立刻可用的推论与一个重要概念辨析**：
> - **反三角不等式**：对任意 $x, y, z \in X$，由 $d(x, z) \le d(x, y) + d(y, z)$ 与 $d(y, z) \le d(y, x) + d(x, z)$ 合并立得：
>   $$\big|d(x, z) - d(y, z)\big| \;\le\; d(x, y) \tag{30.1}$$
>   这立刻说明：固定 $z$ 后，函数 $x \mapsto d(x, z)$ 是 $1$-Lipschitz 连续的！
> - **伪度量（Pseudometric）**：如果把正定性里的“$d(x,y)=0 \implies x=y$”放宽（允许不同元素距离为 $0$，仅保留 $d(x,x)=0$），就称为**伪度量**。后文 4.5 节构造 $L^p$ 函数空间时，积分距离起初就是伪度量（单点改值积分差仍为 $0$），必须用 Ch 01 的等价类商掉零距元素才能升级成真正度量！
> - **符号对照**：在论文中，若空间上的度量不言自明，常直接简写为“设 $X$ 为度量空间”，而不必每次都写 $(X, d)$。

#### 六大经典度量空间模型速览

| 度量空间 $(X, d)$ | 集合 $X$ 的元素 | 度量公式 $d(x, y)$ | 核心特性与直观意义 |
| :--- | :--- | :--- | :--- |
| **1. 离散度量空间** | 任意非空集 $X$ | $d_{\text{disc}}(x, y) = \begin{cases}0, & x=y\\ 1, & x\neq y\end{cases}$ | “非同即远 $1$”；任何子集既开又闭，任何空间配它都完备！ |
| **2. 欧氏 / $L_p$ 空间** | $\mathbb{R}^n$ 或 $\mathbb{C}^n$ | $d_p(\mathbf{x}, \mathbf{y}) = \|\mathbf{x} - \mathbf{y}\|_p$（$1\le p\le\infty$） | Ch 19 已完全吃透，所有 $p$ 拓扑等价且均完备 |
| **3. 序列空间 $\ell^p$** | 满足 $\sum_{k=1}^\infty |x_k|^p < \infty$ 的无穷数列 $\mathbf{x}=(x_k)_{k=1}^\infty$ | $d_p(\mathbf{x}, \mathbf{y}) = \left(\sum_{k=1}^\infty |x_k - y_k|^p\right)^{1/p}$；$p=\infty$ 时为 $\sup_{k\ge 1}|x_k - y_k|$（有界数列空间 $\ell^\infty$） | 无穷维向量最简原型；4.2 节将严证对一切 $1\le p\le\infty$ 皆完备！ |
| **4. 连续函数配一致度量** | $[a, b]$ 上全体实/复连续函数 $C[a, b]$ | $d_\infty(f, g) = \max_{t\in[a,b]} |f(t) - g(t)|$ | 衡量两条曲线“最宽缝隙”；$d_\infty$ 收敛 $\iff$ 一致收敛，**完备！** |
| **5. 连续函数配积分度量** | $C[a, b]$ | $d_1(f, g) = \int_a^b |f(t) - g(t)|\,dt$ 或 $d_2(f, g) = \left(\int_a^b |f(t)-g(t)|^2\,dt\right)^{1/2}$ | 衡量两曲线夹出的面积/均方根误差；**均不完备（有断崖窟窿）！** |
| **6. 有界函数空间 $B(S)$** | 任意非空集 $S$ 上一切有界函数 $f: S \to \mathbb{R}$（或 $\mathbb{C}$） | $d_\infty(f, g) = \sup_{s\in S}|f(s) - g(s)|$ | 当 $S = \mathbb{N}_+$ 时恰为 $\ell^\infty$；始终完备！ |

*(小验：离散度量三角不等式怎么证？若 $x=z$ 则左端 $=0\le$ 右端；若 $x\neq z$，则 $y$ 不可能同时等于 $x$ 与 $z$，故 $d(x,y)$ 与 $d(y,z)$ 至少有一个为 $1$，右端 $\ge 1 = d(x,z)$！完证。)*

#### 定义 30.2（度量空间中的拓扑、收敛、连续与等距）
设 $(X, d_X)$ 与 $(Y, d_Y)$ 为度量空间：
1. **开球与闭球**：中心 $x_0\in X$、半径 $r>0$ 的开球 $B(x_0, r) := \{x\in X : d_X(x, x_0) < r\}$，闭球 $\bar{B}(x_0, r) := \{x\in X : d_X(x, x_0) \le r\}$；
2. **开集与闭集**：$U\subseteq X$ 为开集 $\iff \forall x\in U,\; \exists r>0$ 使 $B(x, r)\subseteq U$；$F\subseteq X$ 为闭集 $\iff X\setminus F$ 为开集；
3. **序列收敛**：序列 $\{x_n\}\subseteq X$ 收敛于 $x\in X$（记作 $x_n \to x$）$\iff \lim_{n\to\infty} d_X(x_n, x) = 0$（即 $\forall\varepsilon>0,\;\exists N$ 使 $n>N \implies d_X(x_n, x) < \varepsilon$）。
   - **极限唯一性**：若 $x_n\to x$ 且 $x_n\to y$，由三角不等式 $0 \le d_X(x, y) \le d_X(x, x_n) + d_X(x_n, y) \to 0$，由正定性立得 $x = y$！
   - **闭集的序列刻画（与 Ch 19 证明逐字相同！）**：$F \subseteq X$ 是闭集 $\iff$ 对任意 $\{x_n\}\subseteq F$，若 $x_n\to x\in X$，必有 $x\in F$。
4. **连续映射的三等价刻画**：映射 $f: X \to Y$ 在全空间 $X$ 上连续，以下三条两两等价：
   - （$\varepsilon$-$\delta$ 定义）$\forall x_0\in X,\;\forall\varepsilon>0,\;\exists\delta>0$ 使 $d_X(x, x_0)<\delta \implies d_Y(f(x), f(x_0))<\varepsilon$；
   - （序列刻画）对任意 $x_n \to x_0$，必有 $f(x_n) \to f(x_0)$；
   - （拓扑刻画）$Y$ 中任意开集 $V$ 的原像 $f^{-1}(V)$ 是 $X$ 中的开集（等价于任意闭集的原像仍是闭集）。
5. **Lipschitz 连续与等距同构**：
   - 若存在常数 $L \ge 0$ 使 $\forall x, x'\in X,\; d_Y(f(x), f(x')) \le L\,d_X(x, x')$，称 $f$ 为 **$L$-Lipschitz 连续**（显然 $L$-Lipschitz $\implies$ 一致连续 $\implies$ 连续）；
   - 若对一切 $x, x'\in X$ 精确保距 $d_Y(f(x), f(x')) = d_X(x, x')$，称 $f$ 为**等距映射（Isometry，自动单射！）**；若 $f$ 还是满射，称 $(X, d_X)$ 与 $(Y, d_Y)$ **等距同构（Isometrically Isomorphic）**——从度量几何眼光看，它们是完全相同的空间。

#### 定义 30.3（柯西列与完备度量空间，Cauchy Sequence & Complete Metric Space）
设 $(X, d)$ 为度量空间：
- 序列 $\{x_n\}\subseteq X$ 称为**柯西列（Cauchy Sequence）**，如果：
  $$\forall \varepsilon > 0,\quad \exists N \in \mathbb{N}_+,\quad \forall m, n > N \implies d(x_m, x_n) < \varepsilon$$
  *(由三角不等式，任何收敛列必是柯西列；且任何柯西列必有界，即存在 $x_0\in X$ 和 $R>0$ 使 $\{x_n\}\subseteq \bar{B}(x_0, R)$！)*
- 如果 $X$ 中的**每一个**柯西列都在 $X$ **内部**存在极限，称 $(X, d)$ 为**完备度量空间（Complete Metric Space）**。

#### 命题 30.1（完备空间与闭子空间的金钥匙等价定理）
设 $(X, d)$ 为度量空间，$M \subseteq X$ 为其非空子集（赋予限制度量 $d|_{M\times M}$ 成为子度量空间）。则：
1. 若 $(M, d)$ 是完备的，则 $M$ 必是 $X$ 中的**闭集**（无论 $X$ 本身是否完备！）；
2. **若 $(X, d)$ 本身完备，则：$(M, d)$ 完备 $\iff M$ 是 $X$ 中的闭集！**

**【零跳步证明】**
1. 设 $(M, d)$ 完备。为证 $M$ 在 $X$ 中闭，由闭集序列刻画，任取 $\{x_n\}\subseteq M$ 且在 $X$ 中收敛于 $x\in X$。因收敛列必是柯西列，故 $\{x_n\}$ 是 $M$ 中的柯西列；由 $M$ 的完备性，存在 $y\in M$ 使 $d(x_n, y) \to 0$。但在 $X$ 中极限唯一，故 $x = y \in M$！因此 $M$ 闭。
2. 设 $(X, d)$ 完备。$(\Rightarrow)$ 已由（1）证完。$(\Leftarrow)$ 设 $M$ 是 $X$ 的闭子集，任取 $M$ 中的柯西列 $\{x_n\}$。它自然也是 $X$ 中的柯西列，由 $X$ 完备，存在极限 $x\in X$ 使 $x_n \to x$；又因 $\{x_n\}\subseteq M$ 且 $M$ 闭，必有 $x\in M$！故 $(M, d)$ 完备。$\blacksquare$

*(这条定理威力极大：以后只要证明某个大空间完备，它的任意闭子空间——如齐次方程解空间、闭球、带边界条件的函数子集——立刻免费继承完备性！)*

---

### 4.2 赋范线性空间与巴拿赫空间（Banach Space）

当集合 $X$ 不仅能测距离，还拥有 Ch 10 的线性结构（加法与数乘），两者完美联姻便诞生了赋范空间。

#### 定义 30.4（赋范线性空间与巴拿赫空间）
设 $X$ 是数域 $\mathbb{F}$（$\mathbb{R}$ 或 $\mathbb{C}$）上的向量空间，$\|\cdot\|: X \to [0, \infty)$ 是定义在 $X$ 上的**范数**（满足 Ch 19 定义 19.1 的正定性、绝对齐次性 $\|\alpha x\|=|\alpha|\|x\|$ 与三角不等式 $\|x+y\|\le\|x\|+\|y\|$）。
1. 称 $(X, \|\cdot\|)$ 为**赋范线性空间（Normed Vector Space）**。每个范数自然诱导出一个度量：
   $$d(x, y) := \|x - y\| \tag{30.2}$$
   *(它不仅满足度量四公理，还额外享有两条几何对称性：**平移不变性** $d(x+z, y+z) = d(x, y)$ 与 **绝对齐次性** $d(\alpha x, \alpha y) = |\alpha|\,d(x, y)$！注意：并非所有度量都来自范数——例如离散度量就不满足齐次性 $d(2x, 0) = 1 \neq 2\cdot 1$！)*
2. 如果赋范线性空间 $(X, \|\cdot\|)$ 关于其诱导度量 $d(x, y) = \|x - y\|$ 是**完备的**，则称 $(X, \|\cdot\|)$ 为**巴拿赫空间（Banach Space）**——一句话本质：**完备的赋范线性空间**！

#### 定理 30.1（巴拿赫空间的级数绝对收敛充要判据）
设 $(X, \|\cdot\|)$ 为赋范线性空间。则以下两条件等价：
1. $(X, \|\cdot\|)$ 是 **Banach 空间**；
2. **$X$ 中任何绝对收敛的级数必定收敛**，即：对任意序列 $\{x_k\}_{k=1}^\infty \subseteq X$，只要实数级数 $\sum_{k=1}^\infty \|x_k\| < \infty$，则部分和 $S_n := \sum_{k=1}^n x_k$ 必在 $X$ 中收敛于某个极限 $S \in X$（记作 $S = \sum_{k=1}^\infty x_k$）！

**【零跳步完整证明】**
- **$(1) \implies (2)$**：设 $X$ 完备且 $\sum_{k=1}^\infty \|x_k\| < \infty$。对任意 $n > m \ge 1$，由范数三角不等式：
  $$\|S_n - S_m\| \;=\; \left\|\sum_{k=m+1}^n x_k\right\| \;\le\; \sum_{k=m+1}^n \|x_k\|$$
  因收敛实数级数的尾和满足 $\sum_{k=m+1}^n \|x_k\| \to 0$（当 $m, n \to \infty$），故 $\{S_n\}$ 是 $X$ 中的柯西列；由 $X$ 完备性，$\{S_n\}$ 必在 $X$ 中收敛！
- **$(2) \implies (1)$（精妙的“$2^{-k}$ 抽子列化裂项级数”技巧！）**：设 $X$ 满足条件（2），任取 $X$ 中的柯西列 $\{y_n\}$。
  - **第 1 步（抽快收敛子列）**：由柯西列定义，对 $k=1$，存在 $n_1$ 使 $\forall m, n \ge n_1$ 有 $\|y_m - y_n\| < 2^{-1}$；递归地，对每个 $k \ge 2$，取严格递增下标 $n_k > n_{k-1}$ 使得 $\forall m, n \ge n_k$ 有 $\|y_m - y_n\| < 2^{-k}$。
  - 特别地，相邻两项之差满足 $\|y_{n_{k+1}} - y_{n_k}\| < 2^{-k}$（$\forall k \ge 1$）。
  - **第 2 步（构造绝对收敛裂项级数）**：令 $x_1 := y_{n_1}$，且对 $k \ge 1$ 令 $x_{k+1} := y_{n_{k+1}} - y_{n_k}$。则：
    $$\sum_{k=1}^\infty \|x_k\| \;=\; \|y_{n_1}\| + \sum_{k=1}^\infty \|y_{n_{k+1}} - y_{n_k}\| \;<\; \|y_{n_1}\| + \sum_{k=1}^\infty 2^{-k} \;=\; \|y_{n_1}\| + 1 \;<\; \infty$$
    由假设（2），级数部分和 $S_m = \sum_{k=1}^m x_k = y_{n_1} + \sum_{k=1}^{m-1}(y_{n_{k+1}}-y_{n_k}) = y_{n_m}$ 收敛于某极限 $y \in X$！即子列 $\{y_{n_m}\}$ 收敛于 $y$。
  - **第 3 步（柯西列有一子列收敛 $\implies$ 整列收敛！）**：对任意 $\varepsilon > 0$，由 $\{y_n\}$ 柯西，存在 $N$ 使 $n, m \ge N \implies \|y_n - y_m\| < \frac{\varepsilon}{2}$；再取足够大的 $k$ 使 $n_k \ge N$ 且 $\|y_{n_k} - y\| < \frac{\varepsilon}{2}$。于是对一切 $n \ge N$，由三角不等式：
    $$\|y_n - y\| \;\le\; \|y_n - y_{n_k}\| + \|y_{n_k} - y\| \;<\; \frac{\varepsilon}{2} + \frac{\varepsilon}{2} \;=\; \varepsilon$$
    故整列 $y_n \to y \in X$！$(X, \|\cdot\|)$ 完备！$\blacksquare$

> 💡 **为什么读论文前要记住定理 30.1？**
> 以后在任何 Banach 空间里研究 **Neumann 级数** $\sum_{k=0}^\infty T^k$（求算子逆 $(I - T)^{-1}$）、傅里叶级数或随机级数，只要各通项的范数之和 $\sum \|x_k\| < \infty$，**无需先猜出极限是谁**，定理 30.1 直接担保级数在空间内必然收敛！

#### 定理 30.2（两大核心无穷维巴拿赫空间的零跳步完备性证明）
1. **连续函数空间 $(C[a, b], \|\cdot\|_\infty)$ 是 Banach 空间**，其中 $\|f\|_\infty := \max_{t\in[a,b]}|f(t)|$；
2. **序列空间 $(\ell^p, \|\cdot\|_p)$（对任意 $1 \le p \le \infty$）是 Banach 空间**，其中 $\|\mathbf{x}\|_p := \left(\sum_{k=1}^\infty |x_k|^p\right)^{1/p}$（$1\le p<\infty$）与 $\|\mathbf{x}\|_\infty := \sup_{k\ge 1}|x_k|$。

**【零跳步完整证明——学会完备性证明的标准“三板斧”！】**
证明一个函数/序列空间完备，永远遵循同一套行云流水的**三步法**：**(i) 逐点拿候选极限 $\to$ (ii) 证明候选者留在空间内 $\to$ (iii) 证明按空间范数收敛到它！**

- **证明（1）：$(C[a, b], \|\cdot\|_\infty)$ 完备**
  任取 $(C[a, b], \|\cdot\|_\infty)$ 中的柯西列 $\{f_n\}$。
  - **(i) 逐点取极限**：对任意固定的 $t \in [a, b]$，总有 $|f_n(t) - f_m(t)| \le \|f_n - f_m\|_\infty \to 0$，故实（或复）数列 $\{f_n(t)\}$ 是标量域的柯西列。由实数（或复数）完备性，存在逐点极限 $f(t) := \lim_{n\to\infty} f_n(t)$。
  - **(ii) 证明一致收敛 $\|f_n - f\|_\infty \to 0$**：对任意 $\varepsilon > 0$，由 $\{f_n\}$ 柯西，存在 $N$ 使对一切 $n, m \ge N$ 及**一切** $t \in [a, b]$ 恒有 $|f_n(t) - f_m(t)| \le \|f_n - f_m\|_\infty < \frac{\varepsilon}{2}$。固定 $n \ge N$ 与 $t \in [a, b]$，令 $m \to \infty$（闭区间不等号取极限保 $\le$），立得：
    $$\forall n \ge N,\;\forall t \in [a, b],\quad |f_n(t) - f(t)| \;\le\; \frac{\varepsilon}{2} \;\implies\; \|f_n - f\|_\infty = \sup_{t\in[a,b]}|f_n(t) - f(t)| \;\le\; \frac{\varepsilon}{2} < \varepsilon$$
  - **(iii) 证明极限函数 $f$ 依然连续（$f \in C[a, b]$）——经典的“$\varepsilon/3$ 三段拆桥法”！**
    任取 $t_0 \in [a, b]$ 与 $\varepsilon > 0$。由一致收敛，先取一个固定下标 $N$ 使 $\|f_N - f\|_\infty < \frac{\varepsilon}{3}$；再利用**单个**函数 $f_N$ 在 $t_0$ 处的连续性，取 $\delta > 0$ 使 $|t - t_0| < \delta \implies |f_N(t) - f_N(t_0)| < \frac{\varepsilon}{3}$。于是对一切 $|t - t_0| < \delta$：
    $$|f(t) - f(t_0)| \;\le\; \underbrace{|f(t) - f_N(t)|}_{<\,\varepsilon/3} + \underbrace{|f_N(t) - f_N(t_0)|}_{<\,\varepsilon/3} + \underbrace{|f_N(t_0) - f(t_0)|}_{<\,\varepsilon/3} \;<\; \varepsilon$$
    故 $f \in C[a, b]$ 且 $\|f_n - f\|_\infty \to 0$！$(C[a, b], \|\cdot\|_\infty)$ 完备！$\blacksquare$

- **证明（2）：$(\ell^p, \|\cdot\|_p)$（$1 \le p < \infty$）完备**（$p=\infty$ 的证明与（1）的 (i)(ii) 完全一致且更简单，只需把 $t\in[a,b]$ 换为 $k\in\mathbb{N}_+$ 并补充有界性 $|x_k| \le |x_k^{(N)}| + \varepsilon \le \|\mathbf{x}^{(N)}\|_\infty + \varepsilon$！）
  *(注：$\ell^p$ 是线性空间且 $\|\cdot\|_p$ 满足三角不等式，只需对 Ch 19 定理 19.2 有限维 Minkowski 不等式的前 $K$ 项部分和令 $K \to \infty$ 立得！)*
  现任取 $\ell^p$ 中的柯西列 $\{\mathbf{x}^{(n)}\}_{n=1}^\infty$，其中第 $n$ 个元素是无穷数列 $\mathbf{x}^{(n)} = (x_1^{(n)}, x_2^{(n)}, \dots)$。
  - **(i) 逐坐标取极限**：对每个固定坐标 $k \ge 1$，有 $|x_k^{(n)} - x_k^{(m)}| \le \|\mathbf{x}^{(n)} - \mathbf{x}^{(m)}\|_p \to 0$，故实/复数列 $\{x_k^{(n)}\}_{n=1}^\infty$ 是柯西列，存在极限 $x_k := \lim_{n\to\infty} x_k^{(n)}$。记候选序列 $\mathbf{x} := (x_1, x_2, \dots)$。
  - **(ii) 截断到前 $K$ 项放行 $m\to\infty$，再放行 $K\to\infty$！（防交换次序漏洞的关键技巧！）**
    对任意 $\varepsilon > 0$，存在 $N$ 使对一切 $n, m \ge N$ 有 $\|\mathbf{x}^{(n)} - \mathbf{x}^{(m)}\|_p < \varepsilon$。先固定**有限截断项数** $K \in \mathbb{N}_+$ 与 $n \ge N$，对一切 $m \ge N$ 显然有：
    $$\sum_{k=1}^K \big|x_k^{(n)} - x_k^{(m)}\big|^p \;\le\; \sum_{k=1}^\infty \big|x_k^{(n)} - x_k^{(m)}\big|^p \;=\; \|\mathbf{x}^{(n)} - \mathbf{x}^{(m)}\|_p^p \;<\; \varepsilon^p$$
    左端仅有**有限个 $K$ 项**，因此完全合法地逐项令 $m \to \infty$（无需任何额外换序定理！），得：
    $$\forall K \in \mathbb{N}_+,\quad \sum_{k=1}^K \big|x_k^{(n)} - x_k\big|^p \;\le\; \varepsilon^p$$
    由于右端 $\varepsilon^p$ 与 $K$ 无关，左端是单调递增有界数列，现令 $K \to \infty$ 立得：
    $$\forall n \ge N,\quad \sum_{k=1}^\infty \big|x_k^{(n)} - x_k\big|^p \;\le\; \varepsilon^p \;\implies\; \|\mathbf{x}^{(n)} - \mathbf{x}\|_p \;\le\; \varepsilon \tag{30.3}$$
  - **(iii) 确认 $\mathbf{x} \in \ell^p$ 并完成收敛**：取 $n = N$，由（30.3）知 $\mathbf{x}^{(N)} - \mathbf{x} \in \ell^p$；因为 $\mathbf{x}^{(N)} \in \ell^p$ 且 $\ell^p$ 是线性空间，故 $\mathbf{x} = \mathbf{x}^{(N)} - (\mathbf{x}^{(N)} - \mathbf{x}) \in \ell^p$！而式（30.3）同时直接宣告了 $\|\mathbf{x}^{(n)} - \mathbf{x}\|_p \to 0$！$\blacksquare$

---

### 4.3 无穷维空间的三大震撼颠覆（与 Ch 19 $\mathbb{R}^n$ 逐条对照！）

在 Ch 19 中，我们对有限维欧氏空间 $\mathbb{R}^n$ 建立了一切美好的直觉。但只要向量空间的维数变成**无穷维**（如 $C[0,1]$ 或 $\ell^2$），以下三颗“惊雷”将彻底改写你的直觉——每一条都配有极简、严密、不可辩驳的反例！

#### 颠覆一：无穷维空间的范数不再等价！
回忆 Ch 19：两个范数 $\|\cdot\|_a$ 与 $\|\cdot\|_b$ **等价**，是指存在正常数 $c, C > 0$ 使对一切 $x\in X$ 恒有 $c\|x\|_a \le \|x\|_b \le C\|x\|_a$。在 $\mathbb{R}^n$ 中所有范数两两等价；但在无穷维空间 $C[0, 1]$ 上，考察 $\|f\|_\infty = \max_{[0,1]}|f|$、$\|f\|_1 = \int_0^1 |f(x)|\,dx$ 与 $\|f\|_2 = \left(\int_0^1 |f(x)|^2\,dx\right)^{1/2}$：
- 一侧总成立：$\|f\|_1 \le \|f\|_2 \le \|f\|_\infty$（因为 $|f(x)| \le \|f\|_\infty$ 在 $[0,1]$ 积分即得，且由 Ch 08 Cauchy-Schwarz 得 $\|f\|_1 = \int_0^1 |f|\cdot 1\,dx \le \|f\|_2\cdot 1$）；
- **反向控制彻底崩溃！** 构造幂函数序列 $f_n(x) := x^n \in C[0, 1]$（$n = 1, 2, 3, \dots$），直接计算三种范数：
  $$\|f_n\|_\infty = \max_{x\in[0,1]} x^n = 1, \qquad \|f_n\|_1 = \int_0^1 x^n\,dx = \frac{1}{n + 1} \to 0, \qquad \|f_n\|_2 = \left(\int_0^1 x^{2n}\,dx\right)^{1/2} = \frac{1}{\sqrt{2n + 1}} \to 0$$
  于是比值 $\|f_n\|_\infty / \|f_n\|_1 = n + 1 \to +\infty$，$\|f_n\|_\infty / \|f_n\|_2 = \sqrt{2n+1} \to +\infty$，且 $\|f_n\|_2 / \|f_n\|_1 = \frac{n+1}{\sqrt{2n+1}} \to +\infty$！
  **结论**：在 $C[0, 1]$ 上，$\|\cdot\|_\infty$、$\|\cdot\|_2$、$\|\cdot\|_1$ **两两互不等价**！用 $L^1$ 或 $L^2$ 眼光看，$x^n$ 已经收成零函数，但在 $L_\infty$ 眼光看，它离零函数永远隔着距离 $1$！

#### 颠覆二：同一线性空间换一把不等价的范数，完备性瞬间灰飞烟灭！
刚刚我们在定理 30.2 严证了 $(C[0, 1], \|\cdot\|_\infty)$ 是铜墙铁壁的 Banach 空间。现在**空间里的元素一个不改**，只把尺子换成 $L^1$ 范数 $\|f\|_1 = \int_0^1 |f(x)|\,dx$，我们来亲手挖出它的致命窟窿！

**【反例构造：$(C[0, 1], \|\cdot\|_1)$ 与 $(C[0, 1], \|\cdot\|_2)$ 皆不完备！】**
对每个整数 $n \ge 2$，定义连续分段线性斜坡函数 $f_n \in C[0, 1]$：
$$f_n(x) \;:=\; \begin{cases}
0, & 0 \le x \le \frac{1}{2} - \frac{1}{2n} \\[4pt]
\frac{1}{2} + n\left(x - \frac{1}{2}\right), & \frac{1}{2} - \frac{1}{2n} < x < \frac{1}{2} + \frac{1}{2n} \\[4pt]
1, & \frac{1}{2} + \frac{1}{2n} \le x \le 1
\end{cases}$$
1. **证明 $\{f_n\}$ 是 $L^1$ 柯西列（也是 $L^2$ 柯西列！）**：设 $m > n \ge 2$，画出 $f_n$ 与 $f_m$ 的图像——二者仅在对称区间 $[\frac{1}{2}-\frac{1}{2n}, \frac{1}{2}+\frac{1}{2n}]$ 上不同，且围成两个全等的三角形（底边长各为 $\frac{1}{2n} - \frac{1}{2m}$、高均为 $\frac{1}{2}$）！精确计算面积：
   $$\|f_n - f_m\|_1 \;=\; 2 \times \frac{1}{2}\left(\frac{1}{2n} - \frac{1}{2m}\right)\cdot\frac{1}{2} \;=\; \frac{1}{4}\left|\frac{1}{n} - \frac{1}{m}\right| \;\xrightarrow{n,m\to\infty}\; 0$$
   同理，由于 $|f_n(x) - f_m(x)| \le 1$，立得 $\|f_n - f_m\|_2^2 \le \|f_n - f_m\|_1 \to 0$，故 $\{f_n\}$ 同时是 $L^1$ 与 $L^2$ 柯西列！
2. **反证其绝无连续极限 $g \in C[0, 1]$**：假设存在 $g \in C[0, 1]$ 使 $\|f_n - g\|_1 \to 0$。对任意 $\delta \in (0, \frac{1}{2})$，只要 $n > \frac{1}{2\delta}$，在 $[0, \frac{1}{2}-\delta]$ 上恒有 $f_n(x) \equiv 0$，而在 $[\frac{1}{2}+\delta, 1]$ 上恒有 $f_n(x) \equiv 1$，故：
   $$\int_0^{\frac{1}{2}-\delta} |g(x)|\,dx + \int_{\frac{1}{2}+\delta}^1 |1 - g(x)|\,dx \;\le\; \int_0^1 |f_n(x) - g(x)|\,dx \;=\; \|f_n - g\|_1 \;\xrightarrow{n\to\infty}\; 0$$
   左侧两非负连续函数积分皆为 $0$，由连续函数积分保号性立得：在 $[0, \frac{1}{2}-\delta]$ 上 $g(x)\equiv 0$，在 $[\frac{1}{2}+\delta, 1]$ 上 $g(x)\equiv 1$！由 $\delta > 0$ 的任意性推出：
   $$\forall x \in [0, \tfrac{1}{2}),\; g(x) = 0; \qquad \forall x \in (\tfrac{1}{2}, 1],\; g(x) = 1$$
   但此时左极限 $\lim_{x\to \frac{1}{2}^-} g(x) = 0 \neq 1 = \lim_{x\to \frac{1}{2}^+} g(x)$，与 **$g$ 在 $x = \frac{1}{2}$ 处连续**轰然矛盾！$\blacksquare$

*(历史注记：正是为了把 $(C[0,1], \|\cdot\|_1)$ 和 $(C[0,1], \|\cdot\|_2)$ 里的这类断崖窟窿全部补上，勒贝格在 1902 年发明了 Lebesgue 积分，将它们完备化成了现代概率与泛函分析的两大王牌 Banach 空间——$L^1[0,1]$ 与 $L^2[0,1]$！我们将在 Ch 33 亲手完成这场完备化盛宴！)*

#### 颠覆三：Heine-Borel 定理彻底崩塌——无穷维闭单位球不再紧！（正式闭环 Ch 19 伏笔！）
回忆 Ch 19 定理 19.3：在 $\mathbb{R}^n$ 中，“紧集 $\iff$ 有界且闭”，所以闭单位球 $\bar{B}(\mathbf{0}, 1)$ 稳稳是紧集。现在踏入无穷维 Banach 空间 $\ell^2$，考察它的闭单位球：
$$\bar{B}_{\ell^2}(\mathbf{0}, 1) \;:=\; \big\{\mathbf{x} \in \ell^2 : \|\mathbf{x}\|_2 \le 1\big\}$$
它显然既**有界**（所有元素范数 $\le 1$）又**闭**（范数映射连续，$\|\cdot\|_2^{-1}([0,1])$ 为闭集）。它紧不紧？
考察标准单位基序列 $\{\mathbf{e}^{(k)}\}_{k=1}^\infty \subset \bar{B}_{\ell^2}(\mathbf{0}, 1)$，其中 $\mathbf{e}^{(k)} = (0,\dots,0,\underbrace{1}_{\text{第 }k\text{ 位}},0,\dots)$。对任意 $j \neq k$：
$$\big\|\mathbf{e}^{(j)} - \mathbf{e}^{(k)}\big\|_2 \;=\; \sqrt{1^2 + (-1)^2} \;=\; \sqrt{2}$$
**任意两项之间的距离死死钉在 $\sqrt{2}$！** 因此 $\{\mathbf{e}^{(k)}\}$ 不可能抽出任何柯西子列，更不可能存在收敛子列！
由序列紧性（度量空间中开覆盖紧 $\iff$ 序列紧）立判：**$\ell^2$ 的闭单位球绝不紧致！**

> 💡 **一般定理（F. Riesz 紧致性定理与 Riesz 引理直觉）**：
> 泛函分析有一条如雷贯耳的定理：**赋范线性空间 $X$ 的闭单位球是紧集 $\iff \dim X < \infty$！**
> 其背后的几何直觉即 **Riesz 引理（Riesz's Lemma）**：只要 $Y$ 是赋范空间 $X$ 的真闭子空间，总能找到单位向量 $x \in X$（$\|x\|=1$），使它离 $Y$ 至少隔开 $\frac{1}{2}$ 的距离（实际上对任意 $\theta \in (0, 1)$ 都可做到 $\mathrm{dist}(x, Y) \ge \theta$）。在无穷维空间里，你可以从 $Y_1 = \mathrm{span}\{x_1\}$ 开始，不断挑出离前面所有向量张成的子空间至少远 $\frac{1}{2}$ 的新单位向量 $x_2, x_3, \dots$，造出一条两两间距 $\ge \frac{1}{2}$ 的无穷单位向量列——**无穷维闭球永远大到装得下无穷多个彼此疏远的点，绝不可能紧致！**

---

### 4.4 巴拿赫不动点定理（压缩映射原理）与完整证明

现在请出本章的绝对主角——Stefan Banach 在 1922 年博士论文中奠基的**巴拿赫不动点定理**。它只用极少的条件，就同时奉上**存在性、唯一性、显式构造算法、指数收敛速度、先验误差界与后验误差界**六重大礼！

#### 定义 30.5（压缩映射，Contraction Mapping）
设 $(X, d)$ 为度量空间。映射 $T: X \to X$ 称为一个**压缩映射（Contraction）**，如果存在一个与 $x, y$ 无关的**一致常数（压缩常数）$q \in [0, 1)$**，使得对**任意** $x, y \in X$ 恒有：
$$d\big(T(x), T(y)\big) \;\le\; q\,d(x, y) \tag{30.4}$$
*(注：压缩映射就是 Lipschitz 常数 $q < 1$ 的自映射，因此自动一致连续！满足 $T(x^*) = x^*$ 的点 $x^* \in X$ 称为 $T$ 的**不动点（Fixed Point）**。)*

#### 定理 30.3（巴拿赫不动点定理 / 压缩映射原理，Banach Fixed-Point Theorem）
设 $(X, d)$ 是**非空完备度量空间**，$T: X \to X$ 是压缩常数为 $q \in [0, 1)$ 的**压缩映射**。则：
1. **存在唯一性**：$T$ 在 $X$ 中存在**唯一**的不动点 $x^* \in X$（即 $T(x^*) = x^*$）；
2. **Picard 迭代全局收敛**：对**任意**初始点 $x_0 \in X$，递推生成的序列 $x_{n+1} := T(x_n)$（$n = 0, 1, 2, \dots$）必定收敛于该唯一不动点 $x^*$；
3. **两大黄金误差估计**：对任意 $n \ge 1$，成立**先验误差界（A Priori Error Bound）**与**后验误差界（A Posteriori Error Bound）**：
   $$\underbrace{d(x_n, x^*) \;\le\; \frac{q^n}{1 - q}\,d(x_1, x_0)}_{\text{先验界：跑前即可算步数}} \tag{30.5}$$
   $$\underbrace{d(x_n, x^*) \;\le\; \frac{q}{1 - q}\,d(x_n, x_{n-1})}_{\text{后验界：跑中实时停机更紧致}} \tag{30.6}$$

**【零跳步完整证明】**
- **第 1 步（唯一性，仅需 2 行！）**：假设 $x^*, y^* \in X$ 都是 $T$ 的不动点，即 $T(x^*)=x^*$ 且 $T(y^*)=y^*$。套用压缩条件（30.4）：
  $$d(x^*, y^*) \;=\; d\big(T(x^*), T(y^*)\big) \;\le\; q\,d(x^*, y^*) \;\implies\; (1 - q)\,d(x^*, y^*) \;\le\; 0$$
  因为 $1 - q > 0$ 且 $d(x^*, y^*) \ge 0$，必有 $d(x^*, y^*) = 0$，由度量正定性立得 $x^* = y^*$！
- **第 2 步（相邻步长按几何级数衰减）**：任取 $x_0 \in X$，令 $x_{n+1} := T(x_n)$。对 $k \ge 1$ 反复套用（30.4）归纳立得：
  $$d(x_{k+1}, x_k) \;=\; d\big(T(x_k), T(x_{k-1})\big) \;\le\; q\,d(x_k, x_{k-1}) \;\le\; \cdots \;\le\; q^k\,d(x_1, x_0) \tag{30.7}$$
- **第 3 步（证明 $\{x_n\}$ 是柯西列）**：对任意整数 $m > n \ge 0$，反复运用三角不等式拆成相邻步长之和，并代入（30.7）与等比级数求和（因 $0 \le q < 1$）：
  $$\begin{aligned}
  d(x_m, x_n) &\;\le\; d(x_n, x_{n+1}) + d(x_{n+1}, x_{n+2}) + \cdots + d(x_{m-1}, x_m) \\
  &\;\le\; \big(q^n + q^{n+1} + \cdots + q^{m-1}\big)\,d(x_1, x_0) \\
  &\;=\; q^n\,\frac{1 - q^{m-n}}{1 - q}\,d(x_1, x_0) \;<\; \frac{q^n}{1 - q}\,d(x_1, x_0)
  \end{aligned} \tag{30.8}$$
  当 $n \to \infty$ 时，因 $0 \le q < 1$，有 $q^n \to 0$，从而 $\frac{q^n}{1-q}d(x_1, x_0) \to 0$！因此 $\{x_n\}$ 是 $X$ 中的**柯西列**。
- **第 4 步（借完备性取极限并检验它是 $T$ 的不动点）**：
  - 由 **$(X, d)$ 完备**，存在极限 $x^* \in X$ 使得 $\lim_{n\to\infty} x_n = x^*$。
  - 因为 $T$ 是 $q$-Lipschitz 映射，故 $T$ 连续！对递推关系 $x_{n+1} = T(x_n)$ 两边令 $n \to \infty$，左端趋于 $x^*$，右端由连续性趋于 $T(x^*)$；由度量空间极限唯一性立得 $x^* = T(x^*)$！（也可不提连续性直接用三角不等式 1 行证：$d(T(x^*), x^*) \le d(T(x^*), x_{n+1}) + d(x_{n+1}, x^*) = d(T(x^*), T(x_n)) + d(x_{n+1}, x^*) \le q\,d(x^*, x_n) + d(x_{n+1}, x^*) \to 0$！）
- **第 5 步（推导先验界与后验界）**：
  - **先验界（30.5）**：在式（30.8）中固定 $n$，利用 $y \mapsto d(y, x_n)$ 的连续性（式 30.1）令 $m \to \infty$，立得 $d(x^*, x_n) \le \frac{q^n}{1-q}d(x_1, x_0)$！
  - **后验界（30.6）**：将 $x_{n-1}$ 视作新起点，只需做一次 $m > n$ 的三角展开并改用 $d(x_{n+j}, x_{n+j-1}) \le q^j d(x_n, x_{n-1})$：
    $$d(x_m, x_n) \;\le\; \sum_{j=1}^{m-n} d(x_{n+j}, x_{n+j-1}) \;\le\; \left(\sum_{j=1}^{m-n} q^j\right) d(x_n, x_{n-1}) \;<\; \frac{q}{1 - q}\,d(x_n, x_{n-1})$$
    固定 $n$ 令 $m \to \infty$，立证 $d(x^*, x_n) \le \frac{q}{1-q}d(x_n, x_{n-1})$！$\blacksquare$

#### ⚠️ 条件敏感度体检：四大缺一不可的经典崩溃反例！

读论文时，看到作者费劲心思验证“自映射”“闭子集（完备性）”“一致常数 $q < 1$”，绝非多此一举——**少任何一个条件，定理都会当场炸毁！**

| 缺失的定理条件 | 显式崩溃反例 | 发生了什么灾难？ |
| :--- | :--- | :--- |
| **1. 缺少完备性** | $X = (0, 1]$ 配欧氏度量，$T(x) = \frac{1}{2}x$ | $q = \frac{1}{2} < 1$ 且映入自身，但迭代 $x_n = 2^{-n}x_0 \to 0 \notin (0, 1]$——**唯一候选极限掉进了开端点的窟窿，无不动点！** |
| **2. $q = 1$（非扩张映射）** | $X = \mathbb{R}$，$T(x) = x + 1$（或 $T(x) = x$） | 对 $x+1$：$d(Tx,Ty)=d(x,y)$，**无不动点**；对 $T(x)=x$：处处不动，**唯一性崩塌！** |
| **3. 仅有严格弱压缩 $d(Tx,Ty) < d(x,y)$（无一致 $q<1$！）** | $X = \mathbb{R}$，$T(x) = \ln(1 + e^x)$（或 $X = [1,\infty)$，$T(x)=x+\frac{1}{x}$） | $T'(x) = \frac{e^x}{1+e^x} \in (0, 1)$，由 MVT 处处满足 $|T(x)-T(y)| < |x-y|$；但 $\sup_{x\in\mathbb{R}} T'(x) = 1$（不存在统一 $q < 1$！），因为 $1+e^x > e^x \implies \ln(1+e^x) > x$，曲线**永远严格悬在对角线 $y=x$ 上方，绝无不动点！** |
| **4. 不是自映射（$T(X) \not\subseteq X$）** | $X = [1, 2]$，$T(x) = \frac{1}{2}x$ | $q = \frac{1}{2} < 1$，但 $T(1) = \frac{1}{2} \notin [1, 2]$，迭代直接跑出集合 $X$，无法继续！ |

*(附注：如果在反例 3 中把空间 $X$ 加强为**紧度量空间**，那么严格弱压缩 $d(Tx,Ty)<d(x,y)$ 确实重新保证存在唯一不动点——因为连续函数 $x\mapsto d(x, T(x))$ 在紧集上必取到最小值，若最小值 $>0$ 则 $T(x_0)$ 会给出更小值引发矛盾！这正是“紧性 vs 完备性”的精妙权衡！)*

#### 推论 30.1（迭代压缩定理：$T$ 自己不压缩，$T^m$ 压缩照样行！）
设 $(X, d)$ 为非空完备度量空间，$T: X \to X$ 为任意映射（甚至无需先假定 $T$ 连续！）。如果存在某个正整数 $m \ge 1$，使得 $m$ 次复合映射 $T^m := \underbrace{T\circ T\circ \cdots \circ T}_{m\text{ 次}}$ 是 $X$ 上的压缩映射，则 **$T$ 本身依然在 $X$ 中存在唯一不动点 $x^*$**，且对任意 $x_0 \in X$ 均有 $T^n(x_0) \to x^*$！

**【零跳步证明（极其精巧的 4 行！）】**
1. 对压缩映射 $T^m$ 直接套用定理 30.3，知 $T^m$ 在 $X$ 中存在**唯一**不动点 $x^*$，即 $T^m(x^*) = x^*$。
2. 考察点 $T(x^*)$：给它套上 $T^m$，利用复合交换律 $T^m(T(x^*)) = T^{m+1}(x^*) = T(T^m(x^*)) = T(x^*)$！
3. 这说明 **$T(x^*)$ 也是 $T^m$ 的不动点！** 而 $T^m$ 的不动点是唯一的，故必有 **$T(x^*) = x^*$**（即 $x^*$ 是 $T$ 的不动点）！
4. **唯一性**：$T$ 的任何不动点自动是 $T^m$ 的不动点（$T(y)=y \implies T^m(y)=y$），故 $T$ 至多只有一个不动点！至于全序列收敛：把 $n$ 写成带余除法 $n = km + r$（$0\le r < m$），对固定的每个余数 $r \in \{0, 1, \dots, m-1\}$，子列 $T^{km+r}(x_0) = (T^m)^k(T^r(x_0)) \xrightarrow{k\to\infty} x^*$；有限个（$m$ 个）子列覆盖全下标且皆趋于 $x^*$，故 $T^n(x_0) \to x^*$！$\blacksquare$

#### 跨章升华：用巴拿赫不动点定理“双路秒杀” Ch 24 Picard-Lindelöf 定理！

回忆 Ch 24 初值问题（IVP）：
$$y'(t) \;=\; f(t, y(t)), \qquad y(t_0) \;=\; y_0$$
在闭矩形 $R = [t_0 - a, t_0 + a] \times [y_0 - b, y_0 + b]$ 上，$f$ 连续（设 $|f|\le M$）且对 $y$ 满足 $L$-Lipschitz 条件 $|f(t, y_1)-f(t, y_2)| \le L|y_1 - y_2|$。取 $h := \min(a, b/M)$，令闭区间 $I := [t_0 - h, t_0 + h]$。
我们在 Ch 24 已经证明该 IVP 等价于求解 **Picard 积分算子** $T$ 的不动点 $y = T(y)$：
$$(Ty)(t) \;:=\; y_0 + \int_{t_0}^t f\big(s, y(s)\big)\,ds, \qquad t \in I$$
构造完备度量空间 $X := \big\{y \in C(I) : \|y - y_0\|_\infty \le b\big\}$（它是 Banach 空间 $(C(I), \|\cdot\|_\infty)$ 的闭球，由命题 30.1 立知 $X$ 完备！）。容易验得 $T$ 映 $X$ 入 $X$：$\|(Ty) - y_0\|_\infty \le \int_{t_0}^t M\,ds \le Mh \le b$。
现在怎么证明 $T$ 有唯一不动点？在标准范数 $\|\cdot\|_\infty$ 下直接估计：
$$\|T(u) - T(v)\|_\infty \;=\; \max_{t\in I}\left|\int_{t_0}^t \big(f(s, u(s)) - f(s, v(s))\big)\,ds\right| \;\le\; Lh\,\|u - v\|_\infty$$
如果 $Lh \ge 1$，标准范数下 $T$ **一步并不是压缩**！传统教材往往无奈把区间 $h$ 硬生生砍短到 $h < \min(a, b/M, 1/L)$。但今天学了巴拿赫不动点定理，我们有**两套绝不缩减区间的顶级神技**：

- **神技一（迭代压缩推论 30.1）**：我们在 Ch 24 归纳过 $\big|(T^k u)(t) - (T^k v)(t)\big| \le \frac{L^k |t - t_0|^k}{k!}\,\|u - v\|_\infty$，于是：
  $$\|T^k u - T^k v\|_\infty \;\le\; \frac{(Lh)^k}{k!}\,\|u - v\|_\infty$$
  由于阶乘增长碾压一切指数，无论 $Lh$ 多大，总存在足够大的整数 $k$ 使得 $q_k := \frac{(Lh)^k}{k!} < 1$！直接调用**推论 30.1**，立证 $T$ 在完整区间 $I$ 上存在唯一连续解！
- **神技二（Bielecki 指数加权范数——一步变压缩的艺术巅峰！）**：
  在 $C(I)$ 上放弃平权尺子 $\|\cdot\|_\infty$，改用**Bielecki 范数**（选定常数 $\lambda > L$，比如 $\lambda = 2L$）：
  $$\|u\|_\lambda \;:=\; \max_{t\in I} \Big(e^{-\lambda |t - t_0|}\,|u(t)|\Big) \tag{30.9}$$
  先检查它与 $\|\cdot\|_\infty$ 等价（因 $e^{-\lambda h}\|u\|_\infty \le \|u\|_\lambda \le \|u\|_\infty$），故 $(X, \|\cdot\|_\lambda)$ 依然完备！再计算 $T$ 在这把新尺子下的压缩比（以 $t \ge t_0$ 为例，$t < t_0$ 对称）：
  $$\begin{aligned}
  \big|(Tu)(t) - (Tv)(t)\big| &\;\le\; L\int_{t_0}^t \big|u(s) - v(s)\big|\,ds \;=\; L\int_{t_0}^t e^{\lambda(s-t_0)}\,\Big(e^{-\lambda(s-t_0)}|u(s)-v(s)|\Big)\,ds \\
  &\;\le\; L\,\|u - v\|_\lambda \int_{t_0}^t e^{\lambda(s-t_0)}\,ds \;=\; L\,\|u - v\|_\lambda \cdot \frac{e^{\lambda(t-t_0)} - 1}{\lambda} \;<\; \frac{L}{\lambda}\,e^{\lambda(t-t_0)}\,\|u - v\|_\lambda
  \end{aligned}$$
  两边同乘 $e^{-\lambda(t-t_0)}$ 再对 $t \in I$ 取最大值，惊人奇迹瞬间发生：
  $$\|Tu - Tv\|_\lambda \;\le\; \frac{L}{\lambda}\,\|u - v\|_\lambda \qquad \left(q = \frac{L}{\lambda} < 1!\right) \tag{30.10}$$
  **不用砍区间 $h$，也不用算高阶 $T^k$，仅仅换了一把等价范数，一步直接压缩成功！** 这就是泛函分析“选对范数事半功倍”的终极美学！（Ch 20 反函数定理里的 $\frac{1}{2}$-压缩迭代同样是定理 30.3 在闭球 $\bar{B}(\mathbf{x}_0, r)$ 上的直接化身！）

---

### 4.5 $L^p$ 函数空间（$1 \le p \le \infty$）与积分版 Hölder / Minkowski 不等式

在傅里叶分析（Ch 27–29）、概率论与测度论（Ch 33–38）以及偏微分方程论文中，出镜率最高的一族 Banach 空间莫过于 **$L^p$ 空间**。我们在 Ch 19 已经攻克了有限维 $\mathbb{R}^n$ 的 $L_p$ 范数，本节将它们完整升级到连续函数与一般积分空间（严格测度构造将在 Ch 33 补齐，此处以区间 $I \subseteq \mathbb{R}$ 或区域 $\Omega \subseteq \mathbb{R}^d$ 上的绝对可积函数直觉自然过渡，所有代数推导与不等式证明 100% 严格通用！）。

#### 定义 30.6（$L^p(\Omega)$ 空间与“几乎处处相等”商空间构造）
设 $\Omega \subseteq \mathbb{R}^d$ 为区间或区域（例如 $\Omega = [a, b]$ 或 $\Omega = \mathbb{R}$）：
- 对 $1 \le p < \infty$，考虑所有满足 $\int_\Omega |f(\mathbf{x})|^p\,d\mathbf{x} < \infty$ 的（可测）函数构成的空间 $\mathcal{L}^p(\Omega)$，赋予积分量：
  $$\|f\|_{L^p(\Omega)} \;:=\; \left(\int_\Omega |f(\mathbf{x})|^p\,d\mathbf{x}\right)^{1/p} \tag{30.11}$$
- **⚠️ 为什么必须用商空间消除“单点篡改”漏洞？**
  取 $[0, 1]$ 上的函数 $f(x) = \begin{cases} 1, & x = \frac{1}{2}\\ 0, & x \neq \frac{1}{2}\end{cases}$。显然 $f \not\equiv 0$，但它的积分 $\|f\|_{L^p} = \left(\int_0^1 |f|^p\,dx\right)^{1/p} = 0$！这直接破坏了范数的**正定性**（$\|f\|=0 \implies f=0$），说明 $\|\cdot\|_{L^p}$ 在原始函数空间 $\mathcal{L}^p(\Omega)$ 上只是一个**半范数（Seminorm）**！
  **标准纯数学解法（直接调用 Ch 01 等价关系与 Ch 10 商空间！）**：
  规定两个函数 $f \sim g$ 当且仅当它们**几乎处处相等（Equal Almost Everywhere，记作 $f = g\;\text{a.e.}$）**，即两者不相等的集合 $\{\mathbf{x}\in\Omega : f(\mathbf{x})\neq g(\mathbf{x})\}$ 体积（测度）为零（零测集，记零测函数子空间为 $\mathcal{N}$）。定义真正的 $L^p$ 空间为商空间：
  $$L^p(\Omega) \;:=\; \mathcal{L}^p(\Omega) / \mathcal{N}$$
  在商空间里，只差几个点（甚至差全体有理点！）的函数被打包成**同一个等价类**，于是 $\|f\|_{L^p} = 0 \iff f = 0\;\text{a.e.}$（即零等价类！），范数正定性完美修复！
- **端点 $p = \infty$ 与本质上确界（Essential Supremum）**：
  为忽略零测集上的孤立毛刺（比如把零函数在 $x=\frac{1}{2}$ 处拔高到 $10^{100}$），定义**本质上确界**：
  $$\|f\|_{L^\infty(\Omega)} \;:=\; \operatorname*{ess\,sup}_{\mathbf{x}\in\Omega} |f(\mathbf{x})| \;:=\; \inf\Big\{M \ge 0 : |f(\mathbf{x})| \le M \text{ 几乎处处成立}\Big\} \tag{30.12}$$
  *(直观理解：先把零测集上的“单点毛刺”全部削平，再量剩下的最高天花板！对连续函数而言，本质上确界与普通上确界 $\sup|f|$ 100% 相等！)*

> 💡 **Riesz-Fischer 完备性定理（预告 Ch 33 终极拼图）**：
> 在 Lebesgue 积分框架下，对一切 $1 \le p \le \infty$，$(L^p(\Omega), \|\cdot\|_{L^p(\Omega)})$ 都是完备的 **Banach 空间**！它恰是我们在 4.3 节看到的非完备空间 $(C[a,b], \|\cdot\|_p)$（$1\le p<\infty$）经补全所有“断崖窟窿”后的完备化！

#### 定理 30.4（积分版 Hölder 不等式与 Minkowski 不等式）
设 $1 \le p, q \le \infty$ 为共轭指数（$\frac{1}{p} + \frac{1}{q} = 1$）。
1. **积分版 Hölder 不等式**：若 $f \in L^p(\Omega)$ 且 $g \in L^q(\Omega)$，则乘积 $fg \in L^1(\Omega)$，且：
   $$\left|\int_\Omega f(\mathbf{x}) g(\mathbf{x})\,d\mathbf{x}\right| \;\le\; \int_\Omega |f(\mathbf{x})|\,|g(\mathbf{x})|\,d\mathbf{x} \;\le\; \|f\|_{L^p(\Omega)}\,\|g\|_{L^q(\Omega)} \tag{30.13}$$
2. **积分版 Minkowski 不等式（证明 $\|\cdot\|_{L^p}$ 满足三角不等式！）**：对一切 $1 \le p \le \infty$ 及 $f, g \in L^p(\Omega)$，有 $f + g \in L^p(\Omega)$ 且：
   $$\|f + g\|_{L^p(\Omega)} \;\le\; \|f\|_{L^p(\Omega)} + \|g\|_{L^p(\Omega)} \tag{30.14}$$

**【零跳步完整证明】**
- **证明（1）**：
  - 若 $p = 1, q = \infty$（对称情形同理）：因几乎处处有 $|g(\mathbf{x})| \le \|g\|_{L^\infty}$，故 $|f(\mathbf{x}) g(\mathbf{x})| \le |f(\mathbf{x})|\,\|g\|_{L^\infty}$ a.e.，两边积分立得 $\int_\Omega |fg|\,d\mathbf{x} \le \|f\|_{L^1}\|g\|_{L^\infty}$！
  - 若 $1 < p, q < \infty$：若 $\|f\|_{L^p} = 0$ 或 $\|g\|_{L^q} = 0$，则 $f=0$ a.e. 或 $g=0$ a.e.，两侧皆为 $0$ 平凡成立。下设 $\|f\|_{L^p}>0$ 且 $\|g\|_{L^q}>0$。对每个 $\mathbf{x}\in\Omega$ 做无量纲化：
    $$a(\mathbf{x}) := \frac{|f(\mathbf{x})|}{\|f\|_{L^p}}, \qquad b(\mathbf{x}) := \frac{|g(\mathbf{x})|}{\|g\|_{L^q}}$$
    由 **Ch 07 Young 不等式**，逐点成立 $a(\mathbf{x}) b(\mathbf{x}) \le \frac{a(\mathbf{x})^p}{p} + \frac{b(\mathbf{x})^q}{q}$。两边在 $\Omega$ 上积分：
    $$\frac{\int_\Omega |f(\mathbf{x}) g(\mathbf{x})|\,d\mathbf{x}}{\|f\|_{L^p}\,\|g\|_{L^q}} \;\le\; \frac{1}{p}\int_\Omega \frac{|f(\mathbf{x})|^p}{\|f\|_{L^p}^p}\,d\mathbf{x} + \frac{1}{q}\int_\Omega \frac{|g(\mathbf{x})|^q}{\|g\|_{L^q}^q}\,d\mathbf{x} \;=\; \frac{1}{p}\cdot 1 + \frac{1}{q}\cdot 1 \;=\; 1$$
    两边同乘 $\|f\|_{L^p}\|g\|_{L^q}$ 即证（30.13）！
- **证明（2）**：
  - $p = 1$ 由 $|f+g| \le |f|+|g|$ 直接积分得证；$p = \infty$ 由几乎处处 $|f+g| \le |f|+|g| \le \|f\|_{L^\infty}+\|g\|_{L^\infty}$ 取本质上确界得证。
  - 下设 $1 < p < \infty$，共轭指数 $q := \frac{p}{p-1}$（满足 $(p-1)q = p$）。首先确认 $f+g \in L^p(\Omega)$：因为 $|f+g|^p \le (2\max(|f|, |g|))^p = 2^p\max(|f|^p, |g|^p) \le 2^p(|f|^p + |g|^p)$，两边积分有限，故 $\|f+g\|_{L^p} < \infty$！
  - 若 $\|f+g\|_{L^p} = 0$ 则平凡成立；下设 $\|f+g\|_{L^p} > 0$。拆幂并套用绝对值三角不等式：
    $$\|f+g\|_{L^p}^p \;=\; \int_\Omega |f+g|\,|f+g|^{p-1}\,d\mathbf{x} \;\le\; \int_\Omega |f|\,|f+g|^{p-1}\,d\mathbf{x} + \int_\Omega |g|\,|f+g|^{p-1}\,d\mathbf{x}$$
    对右端两项分别套用积分版 Hölder 不等式（30.13），并注意 $\big\||f+g|^{p-1}\big\|_{L^q} = \left(\int_\Omega |f+g|^{(p-1)q}\,d\mathbf{x}\right)^{1/q} = \left(\int_\Omega |f+g|^p\,d\mathbf{x}\right)^{(p-1)/p} = \|f+g\|_{L^p}^{p-1}$：
    $$\|f+g\|_{L^p}^p \;\le\; \|f\|_{L^p}\,\|f+g\|_{L^p}^{p-1} + \|g\|_{L^p}\,\|f+g\|_{L^p}^{p-1} \;=\; \big(\|f\|_{L^p} + \|g\|_{L^p}\big)\,\|f+g\|_{L^p}^{p-1}$$
    两边同除以正数 $\|f+g\|_{L^p}^{p-1}$ 即证（30.14）！$\blacksquare$

#### 定理 30.5（论文高频易混铁律！有限区域 $L^p$ vs 无穷序列 $\ell^p$ 的**反向嵌套**！）
设 $1 \le p < r \le \infty$。请务必死死对比以下三种空间的包含关系——**方向截然相反**！

1. **序列空间 $\ell^p$（控制无穷远尾巴）**：**$p$ 越小要求越严，空间越小！**
   $$\ell^1 \;\subsetneq\; \ell^2 \;\subsetneq\; \cdots \;\subsetneq\; \ell^p \;\subsetneq\; \ell^r \;\subsetneq\; \cdots \;\subsetneq\; \ell^\infty, \qquad \text{且 } \|\mathbf{x}\|_{\ell^r} \;\le\; \|\mathbf{x}\|_{\ell^p} \tag{30.15}$$
   - **证明**：若 $\mathbf{x}\in\ell^p$ 且 $\mathbf{x}\neq\mathbf{0}$，记 $u_k := |x_k|/\|\mathbf{x}\|_{\ell^p} \in [0, 1]$，则 $u_k^r \le u_k^p$，求和开 $r$ 次方即得 $\|\mathbf{x}\|_{\ell^r} \le \|\mathbf{x}\|_{\ell^p}$！
   - **严格包含反例**：调和数列 $a_k = \frac{1}{k}$ 满足 $\sum_{k=1}^\infty \frac{1}{k^2} = \frac{\pi^2}{6} < \infty$ 但 $\sum_{k=1}^\infty \frac{1}{k} = \infty$，故 $\mathbf{a} \in \ell^2 \setminus \ell^1$！

2. **有限测度区间 $L^p(a, b)$（控制局部奇点爆破，$L := b - a < \infty$）**：**$p$ 越大要求越严，空间反而越小！**
   $$L^\infty(a, b) \;\subsetneq\; \cdots \;\subsetneq\; L^r(a, b) \;\subsetneq\; L^p(a, b) \;\subsetneq\; \cdots \;\subsetneq\; L^2(a, b) \;\subsetneq\; L^1(a, b)$$
   $$\text{且 } \|f\|_{L^p(a, b)} \;\le\; (b - a)^{\frac{1}{p} - \frac{1}{r}}\,\|f\|_{L^r(a, b)} \tag{30.16}$$
   - **零跳步证明**：当 $r = \infty$ 时，直接由 $|f(x)| \le \|f\|_{L^\infty}$ a.e. 两边取 $p$ 次方积分再开 $p$ 次方即得 $\|f\|_{L^p} \le (b-a)^{1/p}\|f\|_{L^\infty}$。当 $1 \le p < r < \infty$ 时，令共轭指数 $s := \frac{r}{p} > 1$ 与 $t := \frac{s}{s-1} = \frac{r}{r-p}$，对 $|f|^p \cdot 1$ 套用积分版 Hölder 不等式（30.13）：
     $$\int_a^b |f(x)|^p \cdot 1\,dx \;\le\; \left(\int_a^b \big(|f(x)|^p\big)^{r/p}\,dx\right)^{p/r}\left(\int_a^b 1^{r/(r-p)}\,dx\right)^{(r-p)/r} \;=\; \|f\|_{L^r}^p\,(b - a)^{1 - \frac{p}{r}}$$
     两边取 $1/p$ 次幂立证式（30.16）！（注意当 $b - a = 1$ 例如概率空间全测度 $=1$ 时，常数退化为 $1$，即著名的**概率 $L^p$ 单调性** $(\mathbb{E}[|X|^p])^{1/p} \le (\mathbb{E}[|X|^r])^{1/r}$！）
   - **严格包含反例**：在 $(0, 1)$ 上取 $f(x) = x^{-1/2}$。由 Ch 08 反常积分：$\int_0^1 x^{-1/2}\,dx = 2 < \infty$，但 $\int_0^1 (x^{-1/2})^2\,dx = \int_0^1 \frac{dx}{x} = \infty$，故 $f \in L^1(0, 1) \setminus L^2(0, 1)$！

3. **无穷区间 $L^p(\mathbb{R})$（既怕局部奇点爆破，又怕无穷远尾巴太肥！）**：**任何不同的 $p \neq r$ 之间互不包含！**
   - 取 $f_1(x) = x^{-1/2}\,\mathbf{1}_{(0, 1)}(x)$：在原点有尖峰但无尾巴 $\implies f_1 \in L^1(\mathbb{R}) \setminus L^2(\mathbb{R})$；
   - 取 $f_2(x) = (1 + |x|)^{-1}$：处处光滑无尖峰但尾巴太慢 $\implies f_2 \in L^2(\mathbb{R}) \setminus L^1(\mathbb{R})$（因为 $\int_{-\infty}^\infty \frac{dx}{(1+|x|)^2} = 2 < \infty$ 而 $\int_{-\infty}^\infty \frac{dx}{1+|x|} = \infty$）！

> 🎯 **一句口诀永不混淆**：
> - **序列 $\ell^p$ 只有无穷远（没有局部爆破）**，小数取高次幂变小得更快 $\implies$ **越往高次越宽松**：$\ell^1 \subsetneq \ell^2 \subsetneq \ell^\infty$；
> - **有限区间 $L^p(0,1)$ 只有局部奇点（没有无穷远）**，大数取高次幂炸得更狠 $\implies$ **越往高次越苛刻**：$L^\infty \subsetneq L^2 \subsetneq L^1$；
> - **整条实轴 $L^p(\mathbb{R})$ 两头都要防** $\implies$ **谁也包不住谁**！

---

## 5. 经典手算例题精讲（Worked Examples）

### 例题 30.1（非线性不动点迭代的精确收敛界 & 选错等价形式为何发散）
1. 证明超越方程 $x = \cos x$ 在 $\mathbb{R}$ 上有唯一实根 $x^*$（著名的 Dottie 数），验证 $T(x) = \cos x$ 在闭区间 $I = [0.5, 1.0]$ 上是压缩映射并求精确压缩常数 $q$；若从 $x_0 = 0.5$ 启动迭代，利用**先验误差界**算出保证 $|x_n - x^*| < 10^{-6}$ 所需的最少步数 $N$。
2. 求解三次方程 $x^3 - x - 1 = 0$ 在 $[1, 2]$ 内的唯一实根，对比两种看似等价的不动点改写 $g_1(x) = (x + 1)^{1/3}$ 与 $g_2(x) = x^3 - 1$，说明为何前者飞速收敛而后者惨烈发散！

**【零跳步详解】**
1. **分析 $T(x) = \cos x$**：
   - **全局根范围锁定**：对任意 $x \in \mathbb{R}$，总有 $\cos x \in [-1, 1]$，故任何根必满足 $x \in [-1, 1]$。进一步在 $[-1, 0)$ 上 $\cos x > 0 > x$ 无根；在 $[0, 0.5)$ 上 $\cos x > \cos(0.5) \approx 0.8776 > 0.5 > x$ 亦无根！因此任何实根必落入完备闭区间 $I := [0.5, 1.0]$（完备空间 $\mathbb{R}$ 的闭子集，由命题 30.1 完备）。
   - **检验自映射**：在 $I = [0.5, 1.0]$ 上 $\cos x$ 严格递减，故像集为 $[\cos 1, \cos 0.5] \approx [0.5403, 0.8776] \subset [0.5, 1.0]$，满足 $T(I) \subseteq I$！
   - **求压缩常数 $q$**：对任意 $x, y \in [0.5, 1.0]$，由 Ch 07 Lagrange 中值定理，存在 $\xi \in (0.5, 1.0)$ 使：
     $$|T(x) - T(y)| = |T'(\xi)|\,|x - y| = |\sin\xi|\,|x - y| \;\le\; (\sin 1)\,|x - y|$$
     取 $q := \sin 1 \approx 0.841471 < 1$！由 Banach 不动点定理，存在唯一实根 $x^* \approx 0.7390851332$。
   - **先验步数估算**：$x_0 = 0.5$，$x_1 = \cos(0.5) \approx 0.877583$，故 $d(x_1, x_0) \approx 0.377583$。令先验界（30.5）严格小于 $10^{-6}$：
     $$\frac{q^n}{1 - q}\,d(x_1, x_0) < 10^{-6} \;\iff\; q^n < \frac{10^{-6}\,(1 - \sin 1)}{0.377583} \approx 4.1985 \times 10^{-7}$$
     两边取自然对数（注意 $\ln q = \ln(\sin 1) \approx -0.172604 < 0$，**同除负数不等号反向！**）：
     $$n \;>\; \frac{\ln(4.1985 \times 10^{-7})}{\ln(0.841471)} \;\approx\; \frac{-14.6834}{-0.172604} \;\approx\; 85.07 \;\implies\; N = \mathbf{86} \text{ 步！}$$
     *(对比实测：第 $10$ 步真实误差 $4.079\times 10^{-3}$，后验界 $5.369\times 10^{-2}$，先验界 $4.239\times 10^{-1}$——后验界比先验界紧致近一个数量级，因为真实局部导数 $|T'(x^*)| = \sin x^* \approx 0.6736$ 远小于全局最坏斜率 $\sin 1 \approx 0.8415$！)*
2. **对比 $g_1(x)=(x+1)^{1/3}$ vs $g_2(x)=x^3-1$**：
   - 对 $g_1(x)$ 在闭区间 $[1, 2]$ 上：$g_1(1) = 2^{1/3}\approx 1.260 \ge 1$，$g_1(2) = 3^{1/3}\approx 1.442 \le 2$，单调增故 $g_1([1,2])\subseteq[1,2]$；导数 $|g_1'(x)| = \frac{1}{3}(x+1)^{-2/3} \le \frac{1}{3}\cdot 2^{-2/3} \approx \mathbf{0.2100} < 1$！超强压缩，每一步直接削掉约 $80\%$ 误差，飞速锁死唯一根 $r^* \approx 1.3247179572$！
   - 对 $g_2(x) = x^3 - 1$：在根附近导数 $g_2'(r^*) = 3(r^*)^2 \approx 5.26 > 1$，是一个**强扩张映射**，任何非零初始误差每步被放大 $5$ 倍以上，瞬间发散爆炸！$\blacksquare$

---

### 例题 30.2（Fredholm 第二类积分方程在 Banach 空间 $C[0, 1]$ 中的存在唯一解）
考察如下第二类 Fredholm 线性积分方程（求解未知连续函数 $f \in C[0, 1]$）：
$$f(x) \;=\; x + \lambda \int_0^1 e^{-|x - y|}\,f(y)\,dy, \qquad x \in [0, 1] \tag{30.17}$$
1. 在 Banach 空间 $(C[0, 1], \|\cdot\|_\infty)$ 上定义积分算子 $(Tf)(x) := x + \lambda\int_0^1 e^{-|x-y|}f(y)\,dy$，零跳步计算其压缩常数 $q_\infty(\lambda)$，确定保证方程存在**唯一连续解**的精确参数范围 $|\lambda| < \lambda_c$；
2. 对比若改在 $L^2[0, 1]$ 空间用 Cauchy-Schwarz 估计压缩常数（Hilbert-Schmidt 范数界），得到的参数界与 $C[0, 1]$ 有何差异？
3. 当 $\lambda = 0.8$ 时，从 $f_0(x) \equiv 0$ 出发，手算前两步 Picard（Neumann）迭代 $f_1(x)$ 与 $f_2(x)$！

**【零跳步详解】**
1. **在 Banach 空间 $(C[0, 1], \|\cdot\|_\infty)$ 中求精确压缩常数**：
   - 先确认 $Tf \in C[0, 1]$：被积核 $K(x, y) = e^{-|x-y|}$ 在闭正方形 $[0,1]^2$ 上连续，由 Ch 09 含参积分连续性定理，$Tf$ 必为 $[0,1]$ 上的连续函数，故 $T: C[0,1]\to C[0,1]$ 是自映射。
   - 任取 $f, g \in C[0, 1]$ 与 $x \in [0, 1]$，直接放大：
     $$\big|(Tf)(x) - (Tg)(x)\big| \;=\; |\lambda|\left|\int_0^1 e^{-|x-y|}\big(f(y) - g(y)\big)\,dy\right| \;\le\; |\lambda|\,\|f - g\|_\infty \int_0^1 e^{-|x-y|}\,dy$$
   - 精确计算核积分 $I(x) := \int_0^1 e^{-|x-y|}\,dy$，在 $y = x$ 处拆段去掉绝对值：
     $$\begin{aligned}
     I(x) &\;=\; \int_0^x e^{-(x - y)}\,dy + \int_x^1 e^{-(y - x)}\,dy \;=\; \Big[e^{y - x}\Big]_{y=0}^{y=x} + \Big[-e^{x - y}\Big]_{y=x}^{y=1} \\
     &\;=\; (1 - e^{-x}) + (1 - e^{-(1 - x)}) \;=\; 2 - e^{-x} - e^{-(1 - x)}
     \end{aligned}$$
   - 求 $I(x)$ 在 $[0, 1]$ 上的最大值：求导 $I'(x) = e^{-x} - e^{-(1-x)} = 0 \iff x = \frac{1}{2}$；二阶导 $I''(x) = -e^{-x} - e^{-(1-x)} < 0$（严格凹函数！），故唯一最大值在区间中点 $x = \frac{1}{2}$ 处取到：
     $$\max_{x\in[0,1]} I(x) \;=\; I\!\left(\frac{1}{2}\right) \;=\; 2 - 2e^{-1/2} \;\approx\; 0.786939$$
   - 对 $x \in [0, 1]$ 取最大值得 $\|Tf - Tg\|_\infty \le q_\infty(\lambda)\,\|f - g\|_\infty$，其中：
     $$q_\infty(\lambda) \;:=\; |\lambda|\,\big(2 - 2e^{-1/2}\big)$$
   - 由 Banach 不动点定理，只要 $q_\infty(\lambda) < 1$，即：
     $$|\lambda| \;<\; \lambda_c \;:=\; \frac{1}{2(1 - e^{-1/2})} \;\approx\; \mathbf{1.270747}$$
     方程（30.17）在 $C[0, 1]$ 中必存在**唯一连续解 $f^*$**！（注意当 $\lambda = 0.8$ 时，$q_\infty = 0.8 \times 0.786939 \approx 0.629551 < 1$，完美落入压缩域！）

2. **在 $L^2[0, 1]$ 空间中的 Cauchy-Schwarz（Hilbert-Schmidt）压缩界**：
   对任意 $f, g \in L^2[0, 1]$，先对内层积分套用积分版 Cauchy-Schwarz（$p=q=2$ 的 Hölder 不等式 30.13）：
   $$\big|(Tf)(x) - (Tg)(x)\big|^2 \;\le\; |\lambda|^2 \left(\int_0^1 e^{-2|x-y|}\,dy\right)\left(\int_0^1 |f(y) - g(y)|^2\,dy\right)$$
   再对 $x \in [0, 1]$ 积分并开方，得到 $\|Tf - Tg\|_{L^2} \le |\lambda|\,\|K\|_{\mathrm{HS}}\,\|f - g\|_{L^2}$，其中 Hilbert-Schmidt 核范数为：
   $$\|K\|_{\mathrm{HS}}^2 \;=\; \int_0^1\int_0^1 e^{-2|x-y|}\,dy\,dx \;=\; \int_0^1 \left(1 - \frac{e^{-2x} + e^{-2(1-x)}}{2}\right)dx \;=\; 1 - \frac{1 - e^{-2}}{2} \;=\; \frac{1 + e^{-2}}{2}$$
   开方得 $\|K\|_{\mathrm{HS}} = \sqrt{\frac{1 + e^{-2}}{2}} \approx \mathbf{0.753437} < 0.786939$！这给出了一个**更宽的参数区间** $|\lambda| < 1/\|K\|_{\mathrm{HS}} \approx 1.32725$（当 $\lambda = 0.8$ 时 $q_{L^2} \approx 0.60275$）——这再次印证：**不同 Banach 空间范数会给出不同松紧的压缩门槛！**

3. **$\lambda = 0.8$ 的前两步手算 Picard 迭代**：
   - 第 $0$ 步：$f_0(x) = 0$；
   - 第 $1$ 步：$f_1(x) = (Tf_0)(x) = x$；
   - 第 $2$ 步：$f_2(x) = (Tf_1)(x) = x + \frac{4}{5}\left(\int_0^x y\,e^{-(x-y)}\,dy + \int_x^1 y\,e^{-(y-x)}\,dy\right)$。
     用分部积分分别算出两段：
     - $\int_0^x y\,e^{y-x}\,dy = \big[(y - 1)e^{y-x}\big]_0^x = x - 1 + e^{-x}$；
     - $\int_x^1 y\,e^{x-y}\,dy = \big[-(y + 1)e^{x-y}\big]_x^1 = (x + 1) - 2e^{x-1}$；
     两段相加巧妙抵消常数项得 $2x + e^{-x} - 2e^{x-1}$！代入即得精确闭式：
     $$f_2(x) \;=\; x + \frac{4}{5}\big(2x + e^{-x} - 2e^{x-1}\big) \;=\; \frac{13}{5}x + \frac{4}{5}e^{-x} - \frac{8}{5}e^{x-1}$$
     与后文 SymPy 符号计算完全吻合！$\blacksquare$

---

### 例题 30.3（线性迭代 $\mathbf{x}_{k+1} = \mathbf{B}\mathbf{x}_k + \mathbf{c}$：三把常用尺子全失败，换一把等价范数瞬间起死回生！）
考虑 $\mathbb{R}^2$ 上的不动点迭代 $\mathbf{x}_{k+1} = T(\mathbf{x}_k) := \mathbf{B}\mathbf{x}_k + \mathbf{c}$，其中：
$$\mathbf{B} \;=\; \begin{bmatrix} 0.5 & 1.2 \\ 0 & 0.5 \end{bmatrix}, \qquad \mathbf{c} \;=\; \begin{bmatrix} 1 \\ 1 \end{bmatrix}$$
1. 计算 $\mathbf{B}$ 的谱半径 $\rho(\mathbf{B})$ 与三大标准诱导算子范数 $\|\mathbf{B}\|_1$、$\|\mathbf{B}\|_\infty$、$\|\mathbf{B}\|_2$（回顾 Ch 17！），说明为何用这三把标准尺子**全都没法直接套用 Banach 不动点定理**；
2. 定义对角加权矩阵 $\mathbf{D} := \mathrm{diag}(1, 3)$ 与等价加权范数 $\|\mathbf{x}\|_D := \|\mathbf{D}\mathbf{x}\|_\infty$，零跳步证明 $T$ 在 $(\mathbb{R}^2, \|\cdot\|_D)$ 上是严格压缩映射（求压缩常数 $q_D$），并求出唯一不动点 $\mathbf{x}^*$！

**【零跳步详解】**
1. **标准尺子全军覆没**：
   - $\mathbf{B}$ 是上三角矩阵，特征值即对角元 $\lambda_1 = \lambda_2 = 0.5$，故谱半径 **$\rho(\mathbf{B}) = 0.5 < 1$**（由 Ch 15 谱半径定理，迭代**最终必定收敛**！）；
   - 然而查 Ch 17 诱导算子范数公式：
     - $\|\mathbf{B}\|_1 = \max\text{列绝对和} = \max(0.5,\; 1.2 + 0.5) = \mathbf{1.7} > 1$；
     - $\|\mathbf{B}\|_\infty = \max\text{行绝对和} = \max(0.5 + 1.2,\; 0.5) = \mathbf{1.7} > 1$；
     - $\|\mathbf{B}\|_2 = \sigma_1(\mathbf{B}) = \sqrt{\lambda_{\max}(\mathbf{B}^\top\mathbf{B})}$。计算 $\mathbf{B}^\top\mathbf{B} = \begin{bmatrix}0.25 & 0.6 \\ 0.6 & 1.69\end{bmatrix}$，迹 $=1.94$、行列式 $=0.0625$，最大特征值 $\frac{1.94 + \sqrt{1.94^2 - 0.25}}{2} \approx 1.9072$，开方得 $\|\mathbf{B}\|_2 \approx \mathbf{1.3810} > 1$！
   - 因为 $\|\mathbf{B}\|_1, \|\mathbf{B}\|_2, \|\mathbf{B}\|_\infty$ **全部严格大于 $1$**，在初始误差 $\mathbf{e}_0 = (2, 2)^\top$ 时，第一步误差就会反弹暴涨（$\|\mathbf{e}_1\|_\infty/\|\mathbf{e}_0\|_\infty = 1.70$、$\|\mathbf{e}_1\|_2/\|\mathbf{e}_0\|_2 \approx 1.25$），三大标准尺子都判不出压缩！

2. **对角换尺子，一招变压缩！**
   显然 $\|\mathbf{x}\|_D := \|\mathbf{D}\mathbf{x}\|_\infty = \max(|x_1|,\; 3|x_2|)$ 是 $\mathbb{R}^2$ 上的合法范数（$\mathbf{D}$ 可逆故正定，齐次与三角直接继承自 $\|\cdot\|_\infty$），由 Ch 19 有限维范数等价性知 $(\mathbb{R}^2, \|\cdot\|_D)$ 完备。
   对任意 $\mathbf{x}, \mathbf{y} \in \mathbb{R}^2$，直接计算 $T(\mathbf{x}) - T(\mathbf{y}) = \mathbf{B}(\mathbf{x} - \mathbf{y})$ 的加权范数（经典“插 $\mathbf{D}^{-1}\mathbf{D}$”手法！）：
   $$\begin{aligned}
   \|T(\mathbf{x}) - T(\mathbf{y})\|_D &\;=\; \|\mathbf{D}\mathbf{B}(\mathbf{x} - \mathbf{y})\|_\infty \;=\; \big\|(\mathbf{D}\mathbf{B}\mathbf{D}^{-1})\,\mathbf{D}(\mathbf{x} - \mathbf{y})\big\|_\infty \\
   &\;\le\; \|\mathbf{D}\mathbf{B}\mathbf{D}^{-1}\|_\infty\,\|\mathbf{D}(\mathbf{x} - \mathbf{y})\|_\infty \;=\; \|\mathbf{D}\mathbf{B}\mathbf{D}^{-1}\|_\infty\,\|\mathbf{x} - \mathbf{y}\|_D
   \end{aligned}$$
   显式算出相似变换后的矩阵：
   $$\mathbf{D}\mathbf{B}\mathbf{D}^{-1} \;=\; \begin{bmatrix} 1 & 0 \\ 0 & 3 \end{bmatrix}\begin{bmatrix} 0.5 & 1.2 \\ 0 & 0.5 \end{bmatrix}\begin{bmatrix} 1 & 0 \\ 0 & \frac{1}{3} \end{bmatrix} \;=\; \begin{bmatrix} 0.5 & 0.4 \\ 0 & 0.5 \end{bmatrix}$$
   立得其最大行和范数为：
   $$q_D \;=\; \|\mathbf{D}\mathbf{B}\mathbf{D}^{-1}\|_\infty \;=\; \max(0.5 + 0.4,\; 0.5) \;=\; \mathbf{0.9} \;<\; 1$$
   **大功告成！** 在加权范数 $\|\cdot\|_D$ 下，误差从第 $0$ 步起就每步严格压缩至少 $10\%$！
   最后解线性方程 $(\mathbf{I}_2 - \mathbf{B})\mathbf{x}^* = \mathbf{c}$，即 $\begin{bmatrix}0.5 & -1.2 \\ 0 & 0.5\end{bmatrix}\begin{bmatrix}x_1^*\\x_2^*\end{bmatrix} = \begin{bmatrix}1\\1\end{bmatrix}$：由第二行得 $x_2^* = 2$，代回第一行得 $0.5 x_1^* = 1 + 2.4 = 3.4 \implies x_1^* = 6.8$，故唯一不动点为 **$\mathbf{x}^* = (6.8,\; 2.0)^\top$**！$\blacksquare$

*(深层注记：结合 Ch 15 的 Jordan 标准型与上述缩放技巧，可以严格证明一个绝美定理——**任意满足 $\rho(\mathbf{B}) < 1$ 的矩阵，对任意 $\varepsilon > 0$，总能构造出某个等价诱导范数使 $\|\mathbf{B}\|_* \le \rho(\mathbf{B}) + \varepsilon < 1$**！换句话说，**一切谱半径小于 $1$ 的线性收敛，本质上都是换对尺子后的巴拿赫压缩映射！**)*

---

## 6. Python 可视化与数值/符号验证（Code & Visualization）

下面我们在 `mathexpert` 环境中运行 [`scripts/ch30_metric_banach_fixed_point.py`](../scripts/ch30_metric_banach_fixed_point.py)，对本章全部定理、例题与反例执行 `SymPy` 符号与 `NumPy/SciPy` 数值双校验，并绘制两张高信息密度全景图：

1. **图 1（`assets/ch30_banach_contraction_and_counterexamples.png`）**：直观呈现 $T(x)=\cos x$ 压缩蛛网螺旋锁定、真实误差被后验界与先验界双壁夹控、严格弱压缩 $T(x)=\ln(1+e^x)$ 永不相交逃向 $+\infty$ 的条件反例，以及例题 30.3 中“欧氏/$L_\infty$ 范数先反弹至 $1.70\times$，而加权范数 $\|\mathbf{D}\mathbf{e}_k\|_\infty$ 步步严格单调压扁”的惊艳对比！
2. **图 2（`assets/ch30_infinite_dim_and_lp_spaces.png`）**：将无穷维空间的颠覆与实景一览无余——$f_n(x)=x^n$ 的范数分裂、连续斜坡列逼近断崖阶跃的 $L^1$ 非完备漏洞、Fredholm 积分方程在 $(C[0,1], \|\cdot\|_\infty)$ 上的 Picard 迭代一致收敛（16 步误差降至 $2.90\times 10^{-4}$），以及 $L^p(0,1)$ 与 $\ell^p$ 完全反向嵌套的截断曲线实证！

![第 30 章核心直觉（一）：Banach 不动点定理、误差界、条件反例与等价范数技巧](../assets/ch30_banach_contraction_and_counterexamples.png)

![第 30 章核心直觉（二）：无穷维空间三大颠覆、Fredholm 积分算子与 Lp/lp 嵌套对比](../assets/ch30_infinite_dim_and_lp_spaces.png)

完整可独立运行的 Python 脚本如下（已实测通过，零报错、零乱码）：

```python
"""
第 30 章：度量空间、巴拿赫空间与压缩映射定理 — 符号/数值验证与高清可视化脚本

生成图像：
1. assets/ch30_banach_contraction_and_counterexamples.png
2. assets/ch30_infinite_dim_and_lp_spaces.png

运行环境：conda activate mathexpert
"""

import numpy as np
import sympy as sp
from scipy import integrate, optimize
import matplotlib.pyplot as plt

from plot_style import apply_style, save_fig, PALETTE

# ===================== 可调参数区 =====================
# 例题 30.1：T(x) = cos(x)
COS_X0 = 0.1
COS_N_STEPS = 25
COS_Q = float(np.sin(1.0))  # 在 [0.5, 1.0] 上的精确压缩常数 q = sin(1)

# 例题 30.2：Fredholm 积分方程 f(x) = x + lam * \int_0^1 exp(-|x-y|) f(y) dy
FRED_LAM = 0.8
FRED_N_GRID = 401
FRED_ITERS = 16

# 例题 30.3：换尺子变压缩的 2x2 线性迭代 x_{k+1} = B x_k + c
MAT_B = np.array([[0.5, 1.2], [0.0, 0.5]], dtype=float)
VEC_C = np.array([1.0, 1.0], dtype=float)
VEC_X0 = np.array([8.8, 4.0], dtype=float)  # 初始误差 e_0 = x_0 - x* = [2.0, 2.0]，完美触发标准范数瞬态反弹！
WEIGHT_D = np.diag([1.0, 3.0])              # 加权范数 ||x||_D = ||D x||_inf
LIN_STEPS = 22
# =====================================================


def solve_fredholm_exact_nystrom(lam: float, n_grid: int = 401):
    """通过等价二阶 ODE 边值约化精确求解例题 30.2，并用离散核积分残差独立校验。"""
    x = np.linspace(0.0, 1.0, n_grid)
    # 令 g(x) = \int_0^1 e^{-|x-y|} f(y) dy，两次求导得 g''(x) = g(x) - 2 f(x)
    # 代入 f(x) = x + lam * g(x) 得 g''(x) + (2*lam - 1) g(x) = -2x，边界条件 g'(0)=g(0), g'(1)=-g(1)
    omega = np.sqrt(2.0 * lam - 1.0)
    M = np.array([
        [-1.0, omega],
        [np.cos(omega) - omega * np.sin(omega), np.sin(omega) + omega * np.cos(omega)],
    ])
    rhs = np.array([2.0 / omega**2, 4.0 / omega**2])
    A, B = np.linalg.solve(M, rhs)
    g_exact = A * np.cos(omega * x) + B * np.sin(omega * x) - (2.0 / omega**2) * x
    f_exact = x + lam * g_exact

    # 独立校验：代回积分方程右端计算一致范数残差
    K = np.exp(-np.abs(x[:, None] - x[None, :]))
    w = np.ones(n_grid) * (1.0 / (n_grid - 1))
    w[0] *= 0.5
    w[-1] *= 0.5
    f_rhs = x + lam * (K @ (w * f_exact))
    residual = float(np.max(np.abs(f_exact - f_rhs)))
    return x, f_exact, residual, (A, B, omega)


def run_symbolic_and_numeric_verifications() -> None:
    """运行本章核心定理、例题与不等式的符号与数值全面校验。"""
    print("=" * 72)
    print("第 30 章：度量空间、巴拿赫空间与压缩映射定理 — 符号与数值验证")
    print("=" * 72)

    # 1. 验证例题 30.1：T(x) = cos(x)
    x_star = optimize.brentq(lambda t: np.cos(t) - t, 0.0, 1.0, xtol=1e-15)
    xs = [0.5]
    for _ in range(30):
        xs.append(float(np.cos(xs[-1])))
    xs = np.array(xs)
    q = float(np.sin(1.0))
    d10 = abs(xs[1] - xs[0])
    # 式 (30.5) 先验界保证误差 < 1e-6 所需最小步数 N
    n_req = int(np.ceil(np.log(1e-6 * (1.0 - q) / d10) / np.log(q)))
    print(f"[例题 30.1] Dottie 数 x* = cos(x*) = {x_star:.12f}")
    print(f"  在 [0.5, 1.0] 上 q = sin(1) = {q:.6f}, |x_1 - x_0| = {d10:.6f}")
    print(f"  先验界保证误差 < 1e-6 需步数 N = {n_req}")
    print(f"  第 10 步：真实误差 = {abs(xs[10]-x_star):.3e}, "
          f"后验界 = {q/(1-q)*abs(xs[10]-xs[9]):.3e}, "
          f"先验界 = {q**10/(1-q)*d10:.3e}")

    r_cube = optimize.brentq(lambda t: t**3 - t - 1.0, 1.0, 2.0, xtol=1e-15)
    q_g1 = (1.0 / 3.0) * (2.0 ** (-2.0 / 3.0))
    print(f"  x^3 - x - 1 = 0 实根 r* = {r_cube:.10f}, g1(x)=(x+1)^(1/3) 在 [1,2] 上 q = {q_g1:.6f}")

    # 2. 验证例题 30.2：Fredholm 积分方程符号积分与 Hilbert-Schmidt 范数
    t_sym, y_sym = sp.symbols("x y", real=True, nonnegative=True)
    I_expr = sp.integrate(sp.exp(-(t_sym - y_sym)), (y_sym, 0, t_sym)) + \
             sp.integrate(sp.exp(-(y_sym - t_sym)), (y_sym, t_sym, 1))
    I_simp = sp.simplify(I_expr)
    I_max_sym = sp.simplify(I_simp.subs(t_sym, sp.Rational(1, 2)))
    lam_crit = float(1.0 / float(I_max_sym))
    hs_sq = sp.integrate(
        sp.integrate(sp.exp(-2 * (t_sym - y_sym)), (y_sym, 0, t_sym))
        + sp.integrate(sp.exp(-2 * (y_sym - t_sym)), (y_sym, t_sym, 1)),
        (t_sym, 0, 1),
    )
    hs_val = float(sp.sqrt(sp.simplify(hs_sq)))
    _, _, fred_res, (A_c, B_c, om_c) = solve_fredholm_exact_nystrom(FRED_LAM, FRED_N_GRID)
    f2_sym = sp.simplify(
        t_sym
        + sp.Rational(4, 5)
        * (
            sp.integrate(y_sym * sp.exp(-(t_sym - y_sym)), (y_sym, 0, t_sym))
            + sp.integrate(y_sym * sp.exp(-(y_sym - t_sym)), (y_sym, t_sym, 1))
        )
    )
    print(f"\n[例题 30.2] Fredholm 核积分 I(x) = {I_simp}")
    print(f"  max I(x) = I(1/2) = {I_max_sym} = {float(I_max_sym):.6f}, L_inf 压缩临界 |lam| < {lam_crit:.6f}")
    print(f"  当 lam = {FRED_LAM} 时 q_inf = {FRED_LAM * float(I_max_sym):.6f} < 1; "
          f"||K||_HS = sqrt({sp.simplify(hs_sq)}) = {hs_val:.6f}, q_L2 = {FRED_LAM * hs_val:.6f}")
    print(f"  解析 ODE 约化解校验：A={A_c:.6f}, B={B_c:.6f}, omega={om_c:.6f}, 离散积分残差 = {fred_res:.3e}")
    print(f"  f_2(x) 闭式 = {f2_sym}")

    # 3. 验证例题 30.3：加权诱导范数 ||D B D^-1||_inf
    rho_B = float(np.max(np.abs(np.linalg.eigvals(MAT_B))))
    B_weighted = WEIGHT_D @ MAT_B @ np.linalg.inv(WEIGHT_D)
    x_star_lin = np.linalg.solve(np.eye(2) - MAT_B, VEC_C)
    print(f"\n[例题 30.3] 矩阵 B 谱半径 rho(B) = {rho_B:.4f} < 1")
    print(f"  标准诱导范数全超标：||B||_1 = {np.linalg.norm(MAT_B, 1):.4f}, "
          f"||B||_inf = {np.linalg.norm(MAT_B, np.inf):.4f}, ||B||_2 = {np.linalg.norm(MAT_B, 2):.4f}")
    print(f"  加权诱导范数 ||D B D^-1||_inf = {np.linalg.norm(B_weighted, np.inf):.4f} < 1（严格压缩！）")
    print(f"  唯一不动点 x* = (I - B)^-1 c = {x_star_lin}")

    # 4. 验证积分版 Hölder (30.13) & Minkowski (30.14) 不等式（p=3, q=3/2）
    p_val, q_val = 3.0, 1.5
    f_h = lambda t: np.sqrt(t)
    g_h = lambda t: 1.0 + t
    lhs_h, _ = integrate.quad(lambda t: abs(f_h(t) * g_h(t)), 0.0, 1.0)
    nf_p = integrate.quad(lambda t: abs(f_h(t)) ** p_val, 0.0, 1.0)[0] ** (1.0 / p_val)
    ng_q = integrate.quad(lambda t: abs(g_h(t)) ** q_val, 0.0, 1.0)[0] ** (1.0 / q_val)
    nfg_p = integrate.quad(lambda t: abs(f_h(t) + g_h(t)) ** p_val, 0.0, 1.0)[0] ** (1.0 / p_val)
    ng_p = integrate.quad(lambda t: abs(g_h(t)) ** p_val, 0.0, 1.0)[0] ** (1.0 / p_val)
    print(f"\n[积分 Hölder & Minkowski 检验] p=3, q=3/2, f(x)=sqrt(x), g(x)=1+x on [0,1]:")
    print(f"  Hölder:    ||fg||_1 = {lhs_h:.6f} <= ||f||_3 ||g||_(3/2) = {nf_p * ng_q:.6f}")
    print(f"  Minkowski: ||f+g||_3 = {nfg_p:.6f} <= ||f||_3 + ||g||_3 = {nf_p + ng_p:.6f}")
    print("=" * 72)


def plot_banach_contraction_and_counterexamples() -> None:
    """绘制图 1：Banach 压缩映射几何蛛网、误差界、反例与等价加权范数变压缩。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(15.0, 11.4))
    ax1, ax2, ax3, ax4 = axes.ravel()

    # (a) 压缩映射蛛网图：T(x) = cos(x)
    t = np.linspace(0.0, 1.25, 400)
    x_star = optimize.brentq(lambda s: np.cos(s) - s, 0.0, 1.0, xtol=1e-15)
    ax1.axvspan(0.5, 1.0, color="#dbeafe", alpha=0.35, zorder=1, label=r"不变闭区间 $I=[0.5, 1.0]$")
    ax1.axhspan(0.5, 1.0, color="#dbeafe", alpha=0.20, zorder=1)
    ax1.plot(t, t, "--", color=PALETTE["gray"], linewidth=1.6, label=r"恒等线 $y = x$", zorder=2)
    ax1.plot(t, np.cos(t), color=PALETTE["blue"], linewidth=2.6, label=r"压缩映射 $y = \cos x$", zorder=3)

    x_cur = COS_X0
    cx, cy = [x_cur], [0.0]
    for _ in range(12):
        y_nxt = float(np.cos(x_cur))
        cx.extend([x_cur, y_nxt])
        cy.extend([y_nxt, y_nxt])
        x_cur = y_nxt
    ax1.plot(cx, cy, color=PALETTE["orange"], linewidth=1.8, alpha=0.92, zorder=4,
             label=rf"Picard 迭代蛛网（$x_0={COS_X0}$）")
    ax1.scatter([COS_X0], [0.0], s=60, color=PALETTE["orange"], edgecolor="white", linewidth=1.0, zorder=6)
    ax1.scatter([x_star], [x_star], s=95, color=PALETTE["red"], edgecolor="white", linewidth=1.2, zorder=7)
    ax1.annotate(
        rf"唯一不动点 $x^* \approx {x_star:.5f}$" + "\n" + r"在 $[0.5,1]$ 上 $|T'(x)| \leq \sin 1 \approx 0.841 < 1$",
        xy=(x_star, x_star), xytext=(0.18, 0.24),
        fontsize=8.6, fontweight="bold", color=PALETTE["red"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5, connectionstyle="arc3,rad=0.16"),
    )
    ax1.annotate(
        r"$x_0 = 0.1$", xy=(COS_X0, 0.0), xytext=(0.16, 0.07),
        fontsize=8.6, fontweight="bold", color="#c2410c",
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=1.3),
    )
    ax1.set_xlim(0.0, 1.22); ax1.set_ylim(0.0, 1.22); ax1.set_aspect("equal")
    ax1.set_xlabel("$x$", fontsize=10.5); ax1.set_ylabel("$y$", fontsize=10.5)
    ax1.legend(loc="upper right", fontsize=8.3, framealpha=0.95)
    ax1.set_title(r"(a) Banach 压缩映射几何蛛网：$x_{n+1} = \cos(x_n)$", fontsize=11.0, fontweight="bold", pad=8)

    # (b) 真实误差 vs 先验界 (30.5) vs 后验界 (30.6)
    xs = [0.5]
    for _ in range(COS_N_STEPS):
        xs.append(float(np.cos(xs[-1])))
    xs = np.array(xs)
    n_idx = np.arange(1, COS_N_STEPS + 1)
    true_err = np.abs(xs[1:] - x_star)
    apriori_err = (COS_Q ** n_idx) / (1.0 - COS_Q) * abs(xs[1] - xs[0])
    apost_err = (COS_Q / (1.0 - COS_Q)) * np.abs(xs[1:] - xs[:-1])

    ax2.semilogy(n_idx, apriori_err, "s--", color=PALETTE["purple"], markersize=4.8, linewidth=2.0,
                 label=r"先验误差界 $\frac{q^n}{1-q}|x_1 - x_0|$（无需迭代即可预估步数）")
    ax2.semilogy(n_idx, apost_err, "^-.", color=PALETTE["orange"], markersize=5.0, linewidth=2.1,
                 label=r"后验误差界 $\frac{q}{1-q}|x_n - x_{n-1}|$（停机判据更紧致）")
    ax2.semilogy(n_idx, true_err, "o-", color=PALETTE["blue"], markersize=5.2, linewidth=2.4,
                 label=r"真实误差 $|x_n - x^*|$（局部斜率 $|T'(x^*)|=\sin x^*\approx 0.674$）")
    ax2.axhline(1e-6, color=PALETTE["gray"], linestyle=":", linewidth=1.3, label=r"目标精度 $10^{-6}$")
    ax2.annotate(
        "真实误差严格受两道铁壁夹控：\n" + r"$|x_n - x^*| \leq$ 后验界 $\leq$ 先验界",
        xy=(14, true_err[13]), xytext=(3.0, 2.0e-5),
        fontsize=8.5, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax2.set_xlim(0.5, COS_N_STEPS + 0.5); ax2.set_ylim(1e-7, 10.0)
    ax2.set_xlabel("迭代步数 $n$（起点 $x_0 = 0.5$）", fontsize=10.5)
    ax2.set_ylabel("绝对误差（对数尺度）", fontsize=10.5)
    ax2.legend(loc="lower left", fontsize=8.0, framealpha=0.95)
    ax2.set_title(r"(b) 指数收敛速率验证：先验界、后验界与真实误差", fontsize=11.0, fontweight="bold", pad=8)

    # (c) 条件缺失反例：严格弱压缩 T(x) = ln(1 + e^x) 无不动点
    u = np.linspace(-2.5, 4.0, 400)
    ax3.plot(u, u, "--", color=PALETTE["gray"], linewidth=1.7, label=r"对角线 $y = x$")
    ax3.plot(u, np.log1p(np.exp(u)), color=PALETTE["red"], linewidth=2.6,
             label=r"反例 $T(x)=\ln(1+e^x)$：处处 $0 < T'(x) < 1$ 却永不相交！")
    ax3.plot(u, u + 0.55, ":", color=PALETTE["purple"], linewidth=2.1,
             label=r"非扩张平移 $S(x) = x + 0.55$（$q=1$ 无不动点）")
    xw = -1.5
    wx, wy = [xw], [xw]
    for _ in range(5):
        yw = float(np.log1p(np.exp(xw)))
        wx.extend([xw, yw]); wy.extend([yw, yw]); xw = yw
    ax3.plot(wx, wy, color=PALETTE["orange"], linewidth=1.9, label=r"$T(x)=\ln(1+e^x)$ 迭代阶梯（逃向 $+\infty$！）")
    ax3.annotate(
        "严格弱压缩失败铁证：\n" + r"$|T(x)-T(y)| < |x-y|$ 处处成立，" + "\n"
        + r"但 $\sup T'(x) = 1$（无一致 $q<1$），" + "\n" + r"因 $e^x < 1+e^x \Rightarrow T(x) > x$，绝无不动点！",
        xy=(2.2, np.log1p(np.exp(2.2))), xytext=(-2.35, 2.35),
        fontsize=8.3, fontweight="bold", color=PALETTE["red"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5, connectionstyle="arc3,rad=-0.12"),
    )
    ax3.set_xlim(-2.5, 4.0); ax3.set_ylim(-2.2, 4.5)
    ax3.set_xlabel("$x$", fontsize=10.5); ax3.set_ylabel("$y$", fontsize=10.5)
    ax3.legend(loc="lower right", fontsize=8.0, framealpha=0.95)
    ax3.set_title(r"(c) 定理条件敏感性：缺少一致常数 $q<1$ 的经典无解反例", fontsize=11.0, fontweight="bold", pad=8)

    # (d) 例题 30.3：标准范数瞬态反弹 vs 等价加权范数严格压缩
    x_star_lin = np.linalg.solve(np.eye(2) - MAT_B, VEC_C)
    xk = VEC_X0.copy()
    err_l2 = [float(np.linalg.norm(xk - x_star_lin, 2))]
    err_linf = [float(np.linalg.norm(xk - x_star_lin, np.inf))]
    err_D = [float(np.linalg.norm(WEIGHT_D @ (xk - x_star_lin), np.inf))]
    for _ in range(LIN_STEPS):
        xk = MAT_B @ xk + VEC_C
        diff = xk - x_star_lin
        err_l2.append(float(np.linalg.norm(diff, 2)))
        err_linf.append(float(np.linalg.norm(diff, np.inf)))
        err_D.append(float(np.linalg.norm(WEIGHT_D @ diff, np.inf)))

    steps = np.arange(0, LIN_STEPS + 1)
    ax4.semilogy(steps, np.array(err_l2) / err_l2[0], "o-", color=PALETTE["red"], linewidth=2.3, markersize=5.0,
                 label=r"标准欧氏范数 $\|\mathbf{e}_k\|_2/\|\mathbf{e}_0\|_2$（$\|\mathbf{B}\|_2\approx 1.38 > 1$，先反弹！）")
    ax4.semilogy(steps, np.array(err_linf) / err_linf[0], "s--", color=PALETTE["orange"], linewidth=2.0, markersize=4.6,
                 label=r"标准 $L_\infty$ 范数 $\|\mathbf{e}_k\|_\infty/\|\mathbf{e}_0\|_\infty$（$\|\mathbf{B}\|_\infty=1.7 > 1$，先暴涨！）")
    ax4.semilogy(steps, np.array(err_D) / err_D[0], "^-", color=PALETTE["green"], linewidth=2.6, markersize=5.5,
                 label=r"加权范数 $\|\mathbf{D}\mathbf{e}_k\|_\infty/\|\mathbf{D}\mathbf{e}_0\|_\infty$（$q_D = 0.9 < 1$，步步严格压扁！）")
    ax4.axhline(1.0, color=PALETTE["gray"], linestyle=":", linewidth=1.3)
    peak_ratio_inf = err_linf[1] / err_linf[0]
    ax4.annotate(
        rf"$k=1$ 时标准 $L_\infty$ 误差反弹至 ${peak_ratio_inf:.2f}\times$！" + "\n"
        + r"但换用等价加权尺子 $\mathbf{D}=\mathrm{diag}(1,3)$ 后，" + "\n"
        + r"立刻满足 $\|\mathbf{D}\mathbf{B}\mathbf{D}^{-1}\|_\infty = 0.9 < 1$！",
        xy=(1, peak_ratio_inf), xytext=(5.0, 0.35),
        fontsize=8.3, fontweight="bold", color=PALETTE["green"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#f0fdf4", edgecolor=PALETTE["green"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.4, connectionstyle="arc3,rad=0.18"),
    )
    ax4.set_xlim(-0.4, LIN_STEPS + 0.4); ax4.set_ylim(1e-5, 4.0)
    ax4.set_xlabel("迭代步数 $k$", fontsize=10.5); ax4.set_ylabel("相对初始误差的范数比值（对数尺度）", fontsize=10.5)
    ax4.legend(loc="lower left", fontsize=7.9, framealpha=0.95)
    ax4.set_title(r"(d) 例题 30.3：换一把等价范数让非压缩瞬间变严格压缩", fontsize=11.0, fontweight="bold", pad=8)

    fig.suptitle(r"第 30 章核心直觉（一）：Banach 不动点定理、误差界、条件反例与等价范数技巧",
                 fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch30_banach_contraction_and_counterexamples.png")
    plt.close(fig)


def plot_infinite_dim_and_lp_spaces() -> None:
    """绘制图 2：无穷维范数不等价、C[0,1] L^1 非完备、Fredholm 积分方程迭代与 L^p vs l^p 反向嵌套。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(15.0, 11.4))
    ax1, ax2, ax3, ax4 = axes.ravel()

    # (a) 无穷维范数不等价：f_n(x) = x^n
    x = np.linspace(0.0, 1.0, 500)
    for n, col in zip([1, 3, 10, 50], [PALETTE["blue"], PALETTE["teal"], PALETTE["orange"], PALETTE["red"]]):
        ax1.plot(x, x ** n, color=col, linewidth=2.4,
                 label=rf"$f_{{{n}}}(x)=x^{{{n}}}$：$\|f\|_\infty=1$, $\|f\|_1={1/(n+1):.3f}$, $\|f\|_2={1/np.sqrt(2*n+1):.3f}$")
    ax1.fill_between(x, 0, x ** 50, color=PALETTE["red"], alpha=0.14)
    ax1.scatter([1.0], [1.0], s=75, color=PALETTE["dark"], zorder=6)
    ax1.annotate(
        r"端点死钉在 $f_n(1)=1$：$\|f_n\|_\infty \equiv 1$ 纹丝不动！" + "\n"
        + r"面积却以 $\|f_n\|_1 = \frac{1}{n+1} \to 0$ 坍缩为零！" + "\n"
        + r"$\Rightarrow$ 绝无常数 $C$ 使 $\|f\|_\infty \leq C\|f\|_1$！",
        xy=(0.98, 0.45), xytext=(0.06, 0.56),
        fontsize=8.4, fontweight="bold", color=PALETTE["red"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5, connectionstyle="arc3,rad=-0.12"),
    )
    ax1.set_xlim(-0.02, 1.03); ax1.set_ylim(-0.04, 1.12)
    ax1.set_xlabel("$x \\in [0, 1]$", fontsize=10.5); ax1.set_ylabel("$f_n(x) = x^n$", fontsize=10.5)
    ax1.legend(loc="upper left", fontsize=8.0, framealpha=0.95)
    ax1.set_title(r"(a) 无穷维颠覆一：$C[0,1]$ 上 $\|\cdot\|_\infty$ 与 $\|\cdot\|_1, \|\cdot\|_2$ 不等价",
                  fontsize=11.0, fontweight="bold", pad=8)

    # (b) (C[0,1], ||·||_1) 非完备漏洞：连续斜坡列逼近阶跃函数
    x_r = np.linspace(0.0, 1.0, 1000)
    for n, col in zip([2, 5, 20, 100], [PALETTE["blue"], PALETTE["teal"], PALETTE["orange"], PALETTE["purple"]]):
        ax2.plot(x_r, np.clip(0.5 + n * (x_r - 0.5), 0.0, 1.0), color=col, linewidth=2.2,
                 label=rf"连续斜坡 $f_{{{n}}}(x)$（过渡带宽 $1/{n}$）")
    ax2.plot([0.0, 0.5], [0.0, 0.0], "--", color=PALETTE["red"], linewidth=2.5,
             label=r"极限阶跃函数 $H(x - \frac{1}{2}) \notin C[0,1]$")
    ax2.plot([0.5, 1.0], [1.0, 1.0], "--", color=PALETTE["red"], linewidth=2.5)
    ax2.scatter([0.5, 0.5], [0.0, 1.0], s=55, facecolors="white", edgecolors=PALETTE["red"], linewidth=1.8, zorder=7)
    ax2.annotate(
        r"$L^1$ 距离 $\|f_n - f_m\|_1 = \frac{1}{4}\left|\frac{1}{n} - \frac{1}{m}\right| \to 0$" + "\n"
        + r"是货真价实的柯西列，但极限出现" + "\n" + r"跳变断崖，彻底逃出连续函数空间 $C[0,1]$！",
        xy=(0.50, 0.50), xytext=(0.56, 0.22),
        fontsize=8.3, fontweight="bold", color=PALETTE["red"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5, connectionstyle="arc3,rad=-0.16"),
    )
    ax2.set_xlim(-0.02, 1.02); ax2.set_ylim(-0.08, 1.15)
    ax2.set_xlabel("$x \\in [0, 1]$", fontsize=10.5); ax2.set_ylabel("$f_n(x)$", fontsize=10.5)
    ax2.legend(loc="upper left", fontsize=8.0, framealpha=0.95)
    ax2.set_title(r"(b) 无穷维颠覆二：$(C[0,1], \|\cdot\|_1)$ 不完备（有洞！）", fontsize=11.0, fontweight="bold", pad=8)

    # (c) 例题 30.2：Fredholm 积分方程 Picard 迭代
    xg, f_exact, _, _ = solve_fredholm_exact_nystrom(FRED_LAM, FRED_N_GRID)
    K = np.exp(-np.abs(xg[:, None] - xg[None, :]))
    w = np.ones(FRED_N_GRID) * (1.0 / (FRED_N_GRID - 1))
    w[0] *= 0.5; w[-1] *= 0.5
    f_cur = np.zeros_like(xg)
    saved = {0: f_cur.copy()}
    errs_inf = [float(np.max(np.abs(f_cur - f_exact)))]
    for k in range(1, FRED_ITERS + 1):
        f_cur = xg + FRED_LAM * (K @ (w * f_cur))
        errs_inf.append(float(np.max(np.abs(f_cur - f_exact))))
        if k in (1, 2, 4, 8, FRED_ITERS):
            saved[k] = f_cur.copy()

    for k, col, ls in [(0, PALETTE["gray"], ":"), (1, PALETTE["teal"], "-."),
                       (2, PALETTE["orange"], "--"), (4, PALETTE["purple"], "-."), (8, PALETTE["blue"], "-")]:
        ax3.plot(xg, saved[k], linestyle=ls, color=col, linewidth=2.1,
                 label=rf"$f_{{{k}}}(x)$（$\|f_{{{k}}}-f^*\|_\infty = {errs_inf[k]:.3e}$）")
    ax3.plot(xg, f_exact, color=PALETTE["red"], linewidth=2.8, alpha=0.90,
             label=rf"精确唯一解 $f^*(x)$（$f_{{{FRED_ITERS}}}$ 误差 ${errs_inf[FRED_ITERS]:.2e}$）")
    ax3.annotate(
        rf"$\lambda = {FRED_LAM}$ 时压缩常数：" + "\n"
        + rf"$q_\infty = 2\lambda(1-e^{{-1/2}}) \approx {2*FRED_LAM*(1-np.exp(-0.5)):.3f} < 1$" + "\n"
        + r"在完备空间 $(C[0,1], \|\cdot\|_\infty)$ 内" + "\n" + r"一致收敛到唯一连续解！",
        xy=(0.62, f_exact[int(0.62 * (FRED_N_GRID - 1))]), xytext=(0.04, 1.48),
        fontsize=8.3, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.5, connectionstyle="arc3,rad=-0.12"),
    )
    ax3.set_xlim(-0.02, 1.02); ax3.set_ylim(-0.08, 2.15)
    ax3.set_xlabel("$x \\in [0, 1]$", fontsize=10.5); ax3.set_ylabel("$f_k(x)$", fontsize=10.5)
    ax3.legend(loc="lower right", fontsize=7.9, framealpha=0.95)
    ax3.set_title(r"(c) 例题 30.2：Fredholm 积分方程在 Banach 空间 $C[0,1]$ 的 Picard 迭代",
                  fontsize=11.0, fontweight="bold", pad=8)

    # (d) L^p(0,1) 与 l^p 反向嵌套实证
    M_grid = np.logspace(0.5, 4.5, 300)
    gamma_em = 0.5772156649
    ax4.semilogx(M_grid, np.log(M_grid) + gamma_em + 0.5 / M_grid, color=PALETTE["red"], linewidth=2.5,
                 label=r"序列 $a_k=\frac{1}{k}$ 的 $\ell^1$ 部分和 $\sum_{k=1}^M \frac{1}{k} \sim \ln M \to \infty$（发散！）")
    ax4.semilogx(M_grid, (np.pi**2 / 6.0) - 1.0 / (M_grid + 0.5), "--", color=PALETTE["orange"], linewidth=2.4,
                 label=r"序列 $a_k=\frac{1}{k}$ 的 $\ell^2$ 平方和 $\sum_{k=1}^M \frac{1}{k^2} \to \frac{\pi^2}{6}$（收敛！）")
    ax4.semilogx(M_grid, np.log(M_grid), color=PALETTE["purple"], linewidth=2.5, linestyle="-.",
                 label=r"函数 $x^{-1/2}$ 的 $L^2$ 截断积分 $\int_{1/M}^1 x^{-1}dx = \ln M \to \infty$（发散！）")
    ax4.semilogx(M_grid, 2.0 * (1.0 - 1.0 / np.sqrt(M_grid)), color=PALETTE["green"], linewidth=2.6,
                 label=r"函数 $x^{-1/2}$ 的 $L^1$ 截断积分 $\int_{1/M}^1 x^{-1/2}dx \to 2$（收敛！）")
    ax4.annotate(
        "反向嵌套铁律（切勿混淆！）：\n"
        + r"• 序列空间（防无穷远尾巴）：$\ell^1 \subset \ell^2 \subset \ell^\infty$（严格包含）" + "\n"
        + r"• 有限区间（防局部奇点爆破）：$L^\infty \subset L^2 \subset L^1$（严格包含）",
        xy=(2000, np.log(2000)), xytext=(70.0, 3.0),
        fontsize=8.2, fontweight="bold", color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f8fafc", edgecolor="#64748b", alpha=0.96),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["purple"], lw=1.4, connectionstyle="arc3,rad=-0.14"),
    )
    ax4.set_xlim(3.0, 3.5e4); ax4.set_ylim(0.0, 12.2)
    ax4.set_xlabel("截断尺度 $M$（序列前 $M$ 项 / 积分区间 $[1/M, 1]$，对数尺度）", fontsize=10.2)
    ax4.set_ylabel("截断范数幂值（部分和 / 截断积分）", fontsize=10.5)
    ax4.legend(loc="upper left", fontsize=7.6, framealpha=0.95)
    ax4.set_title(r"(d) $L^p(0,1)$ 与 $\ell^p$ 反向嵌套实证：局部奇点 vs 无穷远尾巴",
                  fontsize=11.0, fontweight="bold", pad=8)

    fig.suptitle(r"第 30 章核心直觉（二）：无穷维空间三大颠覆、Fredholm 积分算子与 $L^p/\ell^p$ 嵌套对比",
                 fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch30_infinite_dim_and_lp_spaces.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_banach_contraction_and_counterexamples()
    plot_infinite_dim_and_lp_spaces()
```

---

## 7. 本章小结与分级刻意练习（Summary & Exercises）

### 核心脉络与 4 条记忆锚点
1. **度量空间 $\to$ 赋范空间 $\to$ 巴拿赫空间**：度量抽离“距离”，范数赋予“长度与线性”，**完备性封死所有柯西列极限窟窿**；证明空间完备永远用“三板斧（逐点取极限 $\to$ 放行截断证范数收敛 $\to$ 验极限留在空间内）”或“绝对收敛级数必收敛”充要判据！
2. **无穷维空间三大警钟**：在无穷维世界，**范数不再等价**（$f_n(x)=x^n$）、**同一空间换范数会丢完备性**（$(C[0,1], \|\cdot\|_1)$ 被斜坡列撕出断崖窟窿）、**有界闭单位球不再紧致**（$\ell^2$ 标准基两两距 $\sqrt{2}$ 无收敛子列）！
3. **巴拿赫不动点定理 = 构造性存在唯一性的核武器**：只要空间**完备**、映射**自映**且存在**一致常数 $q < 1$**，Picard 迭代就从任意初值出发按 $q^n$ 指数锁死唯一不动点，附赠先验与后验双误差铁壁；即使 $T$ 一步不压缩，也可靠**迭代压缩 $T^m$** 或 **换等价范数（Bielecki 范数 / 对角加权范数）**化腐朽为神奇！
4. **$L^p$ 空间与反向嵌套铁律**：商去零测函数修复正定性，Young $\to$ Hölder $\to$ Minkowski 三连击无缝升级到积分版本；死记包含方向：**$\ell^1 \subsetneq \ell^2 \subsetneq \ell^\infty$（防尾巴）** vs **$L^\infty(a,b) \subsetneq L^2(a,b) \subsetneq L^1(a,b)$（防奇点）** vs **$L^p(\mathbb{R})$ 互不包含**！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题

**练习 1（度量公理与完备性四大高频体检）**
判断下列命题真伪，若为假必须给出显式反例：
1. 在实数集 $\mathbb{R}$ 上，定义 $d(x, y) := |x - y|^2$。这是一个合法的度量；
2. 设 $d$ 是集合 $X$ 上的合法度量，定义新函数 $\tilde{d}(x, y) := \dfrac{d(x, y)}{1 + d(x, y)}$。则 $\tilde{d}$ 仍是 $X$ 上的合法度量（且把一切距离压缩进 $[0, 1)$！）；
3. 设 $c_0 := \big\{\mathbf{x}=(x_k)_{k=1}^\infty \in \ell^\infty : \lim_{k\to\infty} x_k = 0\big\}$（全体趋于零的无穷数列），赋予 $\ell^\infty$ 范数 $\|\mathbf{x}\|_\infty = \sup_k |x_k|$。则 $(c_0, \|\cdot\|_\infty)$ 是一个 **Banach 空间**；
4. 设 $c_{00}$ 为**仅有有限个非零项**的无穷数列集合，赋予 $\|\cdot\|_\infty$ 范数。则 $(c_{00}, \|\cdot\|_\infty)$ 是一个 Banach 空间。

**练习 2（不动点定理的“紧性救场”与弱压缩反例）**
1. 检验 $X = [1, +\infty)$ 上映射 $T(x) = x + \frac{1}{x}$ 是否满足 $|T(x) - T(y)| < |x - y|$（$\forall x \neq y$），并解释为何它依然没有不动点；
2. **挑战证明（Edelstein 紧空间弱压缩定理）**：若把 $(X, d)$ 加强为非空**紧度量空间**，且 $T: X \to X$ 仅满足严格弱压缩条件 $\forall x \neq y,\; d(Tx, Ty) < d(x, y)$（无需一致常数 $q < 1$！）。零跳步证明：$T$ 在 $X$ 中必有**唯一**不动点！
   *(提示：证明函数 $\varphi(x) := d(x, T(x))$ 连续，利用紧集极值定理取最小值点 $x_0$，再假设 $x_0 \neq T(x_0)$ 导出矛盾！)*

---

#### 🟡 计算与手推证明题

**练习 3（用 Banach 不动点定理严证 Neumann 级数逆算子定理！）**
设 $(X, \|\cdot\|)$ 是 Banach 空间，$A: X \to X$ 是线性映射且满足 $\|Ax\| \le q\|x\|$（其中常数 $q \in [0, 1)$）。对任意给定的 $y \in X$，考虑方程 $(I - A)x = y$（即 $x = Ax + y$）。
1. 证明映射 $T_y(x) := Ax + y$ 是 $X$ 上的压缩映射，从而方程对每个 $y \in X$ 存在**唯一解 $x^*$**；
2. 写出从 $x_0 = 0$ 出发的 Picard 迭代显式公式 $x_n = \sum_{k=0}^{n-1} A^k y$，并结合定理 30.1 证明**Neumann 级数** $(I - A)^{-1}y = \sum_{k=0}^\infty A^k y$ 在 $X$ 中收敛且满足算子界 $\|(I - A)^{-1}y\| \le \frac{1}{1 - q}\|y\|$！
   *(注：这就是 Ch 15/17 矩阵几何级数 $(\mathbf{I}-\mathbf{A})^{-1} = \sum \mathbf{A}^k$ 在任意无穷维 Banach 空间上的终极推广！)*

**练习 4（Volterra 第二类积分方程的“无条件全局唯一解”奇迹！）**
回忆例题 30.2 的 Fredholm 积分方程需要 $|\lambda|$ 足够小才能保证压缩。现在把积分上限 $1$ 换成自变量 $x$，考虑 **Volterra 积分方程**：
$$f(x) \;=\; g(x) + \lambda \int_0^x K(x, y)\,f(y)\,dy, \qquad x \in [0, 1]$$
其中 $g \in C[0, 1]$，$K(x, y)$ 在三角形 $0\le y\le x\le 1$ 上连续（记 $M := \max |K(x, y)|$）。
请用 **Bielecki 范数** $\|f\|_\alpha := \max_{x\in[0,1]} e^{-\alpha x}|f(x)|$（自选足够大的 $\alpha > 0$），零跳步证明：**对任意大的实数或复数 $\lambda \in \mathbb{C}$（无论 $|\lambda| = 10^{100}$ 多大！）**，该 Volterra 积分方程在 $C[0, 1]$ 中都恒存在**唯一连续解**！（这与 Ch 29 练习 3 的拉普拉斯解法跨章呼应！）

**练习 5（$L^p$ 插值不等式 / Lyapunov-Hölder 对数凸性）**
设 $1 \le p_0 < p_\theta < p_1 < \infty$，存在 $\theta \in (0, 1)$ 使得：
$$\frac{1}{p_\theta} \;=\; \frac{1 - \theta}{p_0} + \frac{\theta}{p_1}$$
零跳步利用积分版 Hölder 不等式（30.13），证明对任意 $f \in L^{p_0}(\Omega) \cap L^{p_1}(\Omega)$ 必有 $f \in L^{p_\theta}(\Omega)$ 且满足**$L^p$ 插值不等式**：
$$\|f\|_{L^{p_\theta}(\Omega)} \;\le\; \|f\|_{L^{p_0}(\Omega)}^{1 - \theta}\,\|f\|_{L^{p_1}(\Omega)}^\theta$$
*(提示：把 $|f|^{p_\theta}$ 拆成 $|f|^{(1-\theta)p_\theta} \cdot |f|^{\theta p_\theta}$，再配共轭指数 $r = \frac{p_0}{(1-\theta)p_\theta}$ 与 $s = \frac{p_1}{\theta p_\theta}$！)*

---

#### 🔵 Python 探索与验证题

**练习 6（Volterra 积分方程超级大 $\lambda = 50$ 的 Bielecki 收敛实验 & Newton 法超线性压缩验证）**
复制并修改 [`scripts/ch30_metric_banach_fixed_point.py`](../scripts/ch30_metric_banach_fixed_point.py)：
1. 对练习 4 中的 Volterra 方程 $f(x) = 1 + \lambda \int_0^x f(y)\,dy$（精确解显然是 $f^*(x) = e^{\lambda x}$！），取超大参数 $\lambda = 10$：在 $[0, 1]$ 上运行 Picard 迭代 $f_{k+1}(x) = 1 + 10\int_0^x f_k(y)\,dy$，画出前 30 步的**标准范数误差 $\|f_k - f^*\|_\infty$** 与 **Bielecki 范数误差 $\|f_k - f^*\|_{\alpha=20}$**。你会亲眼目睹：$\|\cdot\|_\infty$ 前 $10$ 步疯狂暴涨上千倍后才俯冲归零，而 Bielecki 范数从第 $0$ 步起就如教科书般按 $(1/2)^k$ 严格单调下降！
2. 考察求 $\sqrt{2}$ 的 **Babylonian / Newton 迭代** $T(x) = \frac{1}{2}\left(x + \frac{2}{x}\right)$ 在闭区间 $[1, 2]$ 上的压缩性（$T'(x) = \frac{1}{2} - \frac{1}{x^2}$，在 $x^*=\sqrt{2}$ 处导数居然为 **$0$**！），实测从 $x_0 = 2$ 出发仅 5 步即可将误差压至机器精度 $10^{-16}$（**二次收敛**，远超普通压缩映射的一阶线性收敛！）。

---

<details>
<summary>查看分步参考解答（严禁跳步）</summary>

#### 练习 1 解答
1. **假！** 违背三角不等式：取 $x = 0, y = 1, z = 2$，则 $d(0, 2) = 4 > 1 + 1 = d(0, 1) + d(1, 2)$！
2. **真！** 正定性与对称性显然。只需证三角不等式：考察函数 $\phi(t) := \frac{t}{1+t} = 1 - \frac{1}{1+t}$ 在 $[0, \infty)$ 上严格递增（$\phi'(t) = (1+t)^{-2} > 0$）。由 $d(x, z) \le d(x, y) + d(y, z)$ 及单调性：
   $$\tilde{d}(x, z) = \phi\big(d(x, z)\big) \le \frac{d(x,y)+d(y,z)}{1 + d(x,y) + d(y,z)} = \frac{d(x,y)}{1+d(x,y)+d(y,z)} + \frac{d(y,z)}{1+d(x,y)+d(y,z)} \le \frac{d(x,y)}{1+d(x,y)} + \frac{d(y,z)}{1+d(y,z)} = \tilde{d}(x,y) + \tilde{d}(y,z)$$
   三角不等式严丝合缝！$\blacksquare$
3. **真！** 由命题 30.1，因 $(\ell^\infty, \|\cdot\|_\infty)$ 是 Banach 空间（定理 30.2），只需证 $c_0$ 是 $\ell^\infty$ 的**闭子空间**。设 $\{\mathbf{x}^{(n)}\}\subseteq c_0$ 且 $\|\mathbf{x}^{(n)} - \mathbf{x}\|_\infty \to 0$。对任意 $\varepsilon > 0$，先取固定 $N$ 使 $\|\mathbf{x}^{(N)} - \mathbf{x}\|_\infty < \frac{\varepsilon}{2}$；再由 $\mathbf{x}^{(N)} \in c_0$，存在 $K$ 使一切 $k \ge K$ 满足 $|x_k^{(N)}| < \frac{\varepsilon}{2}$。于是对一切 $k \ge K$：
   $$|x_k| \;\le\; |x_k - x_k^{(N)}| + |x_k^{(N)}| \;\le\; \|\mathbf{x} - \mathbf{x}^{(N)}\|_\infty + |x_k^{(N)}| \;<\; \frac{\varepsilon}{2} + \frac{\varepsilon}{2} \;=\; \varepsilon$$
   故 $\lim_{k\to\infty} x_k = 0 \implies \mathbf{x} \in c_0$！从而 $c_0$ 闭，立知 $(c_0, \|\cdot\|_\infty)$ 是 Banach 空间！$\blacksquare$
4. **假！** 构造反例序列 $\mathbf{x}^{(n)} := \left(1, \frac{1}{2}, \frac{1}{3}, \dots, \frac{1}{n}, 0, 0, \dots\right) \in c_{00}$。对 $m > n$，$\|\mathbf{x}^{(m)} - \mathbf{x}^{(n)}\|_\infty = \frac{1}{n+1} \to 0$，它是柯西列，其 $\ell^\infty$ 极限为 $\mathbf{x} = \left(1, \frac{1}{2}, \frac{1}{3}, \dots\right)$，有**无穷多个非零项**，不在 $c_{00}$ 内！故 $(c_{00}, \|\cdot\|_\infty)$ 不完备（它的完备化恰是第 3 题的 $c_0$！）。$\blacksquare$

#### 练习 2 解答
1. $T'(x) = 1 - \frac{1}{x^2}$，在 $(1, +\infty)$ 上严格满足 $0 < T'(x) < 1$。对任意 $x \neq y \in [1, +\infty)$，由 Lagrange 中值定理，存在开区间内点 $\xi > 1$ 使 $|T(x) - T(y)| = (1 - \xi^{-2})|x - y| < |x - y|$。但它没有一致压缩常数 $q < 1$（因为 $\lim_{x\to\infty} T'(x) = 1$），且显然 $\forall x \ge 1,\; T(x) = x + \frac{1}{x} > x$，方程 $x + \frac{1}{x} = x \iff \frac{1}{x} = 0$ 无解！
2. **Edelstein 定理证明**：
   - 先证 $\varphi(x) := d(x, T(x))$ 连续：对任意 $x, y \in X$，两次套用三角不等式（或式 30.1）：
     $$\varphi(x) = d(x, Tx) \le d(x, y) + d(y, Ty) + d(Ty, Tx) \le 2\,d(x, y) + \varphi(y)$$
     交换 $x, y$ 得 $|\varphi(x) - \varphi(y)| \le 2\,d(x, y)$，故 $\varphi$ 是 $2$-Lipschitz 连续函数！
   - 因 $X$ 非空紧致，连续实函数 $\varphi: X \to [0, \infty)$ 在 $X$ 上必在某点 $x_0 \in X$ 达到全局最小值（紧集极值定理，由序列紧性反证 3 行立得！）。
   - 反证 $T(x_0) = x_0$：若 $T(x_0) \neq x_0$，则由严格弱压缩条件：
     $$\varphi\big(T(x_0)\big) \;=\; d\big(T(x_0), T(T(x_0))\big) \;<\; d\big(x_0, T(x_0)\big) \;=\; \varphi(x_0)$$
     这与 $\varphi(x_0)$ 是全局最小值矛盾！故必有 $T(x_0) = x_0$！
   - **唯一性**：若有两异不动点 $x^* \neq y^*$，则 $d(x^*, y^*) = d(Tx^*, Ty^*) < d(x^*, y^*)$，荒谬矛盾！$\blacksquare$

#### 练习 3 解答
1. 对任意 $x_1, x_2 \in X$，由 $A$ 的线性性与假设 $\|Ax\| \le q\|x\|$：
   $$\|T_y(x_1) - T_y(x_2)\| \;=\; \|(Ax_1 + y) - (Ax_2 + y)\| \;=\; \|A(x_1 - x_2)\| \;\le\; q\,\|x_1 - x_2\|$$
   因为 $q \in [0, 1)$ 且 $X$ 完备，由 Banach 不动点定理（定理 30.3），$T_y$ 存在唯一不动点 $x^*$，满足 $x^* = Ax^* + y \iff (I - A)x^* = y$！
2. 从 $x_0 = 0$ 启动递推：
   - $x_1 = T_y(0) = y = A^0 y$；
   - $x_2 = Ay + y = (I + A)y$；
   - 归纳设 $x_n = \sum_{k=0}^{n-1} A^k y$，则 $x_{n+1} = A x_n + y = \sum_{k=0}^{n-1} A^{k+1}y + y = \sum_{k=0}^{n} A^k y$！
   - 校验绝对收敛：由归纳得 $\|A^k y\| \le q^k \|y\|$，故 $\sum_{k=0}^\infty \|A^k y\| \le \sum_{k=0}^\infty q^k\|y\| = \frac{1}{1 - q}\|y\| < \infty$！由定理 30.1 及定理 30.3，部分和 $x_n \to x^* = (I - A)^{-1}y = \sum_{k=0}^\infty A^k y$，且由范数连续性：
     $$\big\|(I - A)^{-1}y\big\| \;=\; \lim_{n\to\infty}\left\|\sum_{k=0}^{n-1} A^k y\right\| \;\le\; \lim_{n\to\infty}\sum_{k=0}^{n-1} q^k\|y\| \;=\; \frac{1}{1 - q}\|y\| \qquad \blacksquare$$

#### 练习 4 解答
在 $C[0, 1]$ 上取常数 $\alpha := 2(|\lambda| M + 1) > 0$（确保 $\frac{|\lambda| M}{\alpha} < \frac{1}{2} < 1$！），定义 Bielecki 加权范数：
$$\|f\|_\alpha \;:=\; \max_{x\in[0,1]} e^{-\alpha x}|f(x)|$$
因 $e^{-\alpha}\|f\|_\infty \le \|f\|_\alpha \le \|f\|_\infty$，它与 $\|\cdot\|_\infty$ 等价，故 $(C[0, 1], \|\cdot\|_\alpha)$ 完备！
定义 Volterra 积分算子 $(Tf)(x) := g(x) + \lambda\int_0^x K(x, y) f(y)\,dy$，显然映 $C[0, 1]$ 入 $C[0, 1]$。对任意 $u, v \in C[0, 1]$ 与 $x \in [0, 1]$：
$$\begin{aligned}
\big|(Tu)(x) - (Tv)(x)\big| &\;\le\; |\lambda| M \int_0^x |u(y) - v(y)|\,dy \;=\; |\lambda| M \int_0^x e^{\alpha y}\,\Big(e^{-\alpha y}|u(y)-v(y)|\Big)\,dy \\
&\;\le\; |\lambda| M\,\|u - v\|_\alpha \int_0^x e^{\alpha y}\,dy \;=\; |\lambda| M\,\|u - v\|_\alpha \cdot \frac{e^{\alpha x} - 1}{\alpha} \;<\; \frac{|\lambda| M}{\alpha}\,e^{\alpha x}\,\|u - v\|_\alpha
\end{aligned}$$
两边同乘 $e^{-\alpha x}$ 并对 $x \in [0, 1]$ 取最大值：
$$\|Tu - Tv\|_\alpha \;\le\; \frac{|\lambda| M}{\alpha}\,\|u - v\|_\alpha \;<\; \frac{1}{2}\,\|u - v\|_\alpha$$
由 Banach 不动点定理，对**任意大的 $\lambda \in \mathbb{C}$**，Volterra 积分方程皆有唯一连续解！$\blacksquare$

#### 练习 5 解答
检查所给指数 $r := \frac{p_0}{(1 - \theta)p_\theta}$ 与 $s := \frac{p_1}{\theta p_\theta}$：
- 由 $\frac{1}{p_\theta} = \frac{1-\theta}{p_0} + \frac{\theta}{p_1}$ 两边同乘 $p_\theta$，立得：
  $$\frac{1}{r} + \frac{1}{s} \;=\; \frac{(1 - \theta)p_\theta}{p_0} + \frac{\theta p_\theta}{p_1} \;=\; 1$$
  且因 $0 < \theta < 1$ 及 $p_0, p_1, p_\theta > 0$，必有 $\frac{1}{r} \in (0, 1) \implies r > 1, s > 1$，是一对合法共轭指数！
- 将 $|f(\mathbf{x})|^{p_\theta}$ 拆为 $|f(\mathbf{x})|^{(1-\theta)p_\theta} \cdot |f(\mathbf{x})|^{\theta p_\theta}$，直接套用积分版 Hölder 不等式（30.13）：
  $$\begin{aligned}
  \int_\Omega |f(\mathbf{x})|^{p_\theta}\,d\mathbf{x} &\;\le\; \left(\int_\Omega \big(|f(\mathbf{x})|^{(1-\theta)p_\theta}\big)^r\,d\mathbf{x}\right)^{1/r}\left(\int_\Omega \big(|f(\mathbf{x})|^{\theta p_\theta}\big)^s\,d\mathbf{x}\right)^{1/s} \\
  &\;=\; \left(\int_\Omega |f(\mathbf{x})|^{p_0}\,d\mathbf{x}\right)^{\frac{(1-\theta)p_\theta}{p_0}} \left(\int_\Omega |f(\mathbf{x})|^{p_1}\,d\mathbf{x}\right)^{\frac{\theta p_\theta}{p_1}} \\
  &\;=\; \|f\|_{L^{p_0}}^{(1-\theta)p_\theta}\,\|f\|_{L^{p_1}}^{\theta p_\theta}
  \end{aligned}$$
  两边同取 $1/p_\theta$ 次幂即得 $\|f\|_{L^{p_\theta}} \le \|f\|_{L^{p_0}}^{1-\theta}\|f\|_{L^{p_1}}^\theta$！$\blacksquare$

#### 练习 6 解答
1. 对 $f(x) = 1 + 10\int_0^x f(y)\,dy$，第 $k$ 步 Picard 迭代恰是 $e^{10x}$ 的 $k$ 阶泰勒多项式 $\sum_{j=0}^k \frac{(10x)^j}{j!}$！在 $x=1$ 处第 $k$ 项 $10^k/k!$ 先在 $k=10$ 达到峰值 $\approx 2755.7$，故 $\|f_k - f^*\|_\infty$ 前 $10$ 步持续攀升到上万，之后阶乘碾压才俯冲归零；而在 Bielecki 范数 $\alpha = 20$ 下，每步残差都按因子 $\le \frac{10}{20} = \frac{1}{2}$ 从第 $0$ 步起严格指数单调衰减！
2. 对 $T(x) = \frac{1}{2}(x + \frac{2}{x})$，精确误差递推公式为 $x_{n+1} - \sqrt{2} = \frac{(x_n - \sqrt{2})^2}{2 x_n}$！每一步有效数字直接**翻倍**（$x_0 = 2 \to x_1 = 1.5 \to x_2 = 1.4167 \to x_3 = 1.4142157 \to x_4 = 1.4142135623747 \to x_5$ 误差 $< 10^{-16}$）！

</details>
