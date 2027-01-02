# 第 34 章：随机变量分布、多维变换与条件期望

---

## 一、章节导读与知识坐标

- **前置依赖**：
  - [第 02 章：映射、函数、实数完备性与上下确界](./ch02_maps_reals_sup_inf.md)（上/下确界 $\sup/\inf$、原像运算）；
  - [第 09 章：特殊函数、含参变量积分与 Dirac $\delta$](./ch09_special_functions_leibniz_dirac.md)（Gamma 函数 $\Gamma(z)$ 与 Beta 函数 $B(\alpha,\beta)$）；
  - [第 20 章：多元微分学、雅可比、海森与隐函数定理](./ch20_multivariate_calculus_jacobian_hessian_ift.md)（雅可比矩阵 $\mathbf{J}_{\mathbf{g}}$ 与反函数定理）；
  - [第 21 章：重积分、变量代换与高斯积分](./ch21_multiple_integrals_jacobian_gaussian.md)（Fubini-Tonelli 定理与多元变量代换 $|\det\mathbf{J}_{\boldsymbol{\Phi}}|$）；
  - [第 28 章：卷积定理、Parseval 恒等式与 FFT](./ch28_convolution_parseval_fft.md)（一维卷积 $f * g$）；
  - [第 31 章：希尔伯特空间与线性算子初探](./ch31_hilbert_space_and_operators.md)（闭子空间唯一正交投影与勾股定理）；
  - [第 33 章：测度论直觉与概率公理体系](./ch33_measure_theory_and_probability_axioms.md)（$\sigma$-代数、测度上下连续性、MCT/DCT、Radon-Nikodym 导数 $\frac{dP}{dQ}$ 与推前测度 $P_X$）。

- **本章核心问题**：
  1. **分布的操控与变形**：在 [Ch 33](./ch33_measure_theory_and_probability_axioms.md) 中，我们把随机变量 $X:\Omega\to\mathbb{R}$ 在实轴上留下的概率脚印定义为推前测度 $P_X$。但如果我们把随机向量 $\mathbf{X}$ 丢进一个非线性映射 $\mathbf{Y}=\mathbf{g}(\mathbf{X})$（比如相加、相除、极坐标变形或把 $n$ 个样本从小到大排序），新的分布究竟怎么随空间拉伸而改变？
  2. **除以零时的“条件”奇迹**：中学概率告诉我们 $P(A\mid B) = \frac{P(A\cap B)}{P(B)}$。可是当 $Y$ 是连续型随机变量时，单点事件 $\{Y=y\}$ 的概率**严格等于 $0$**！在分母为零的废墟上，现代数学如何不仅重新拯救了条件期望 $\mathbb{E}[X\mid Y]$，还震撼地发现它竟然是**希尔伯特空间 $L^2$ 上的正交投影**？

- **本章知识清单**：
  1. **累积分布函数（CDF）四大公理性质**、PMF/PDF（Radon-Nikodym 视角）与**广义分位数函数 $F_X^{-1}(u)$**（严证逆变换采样与概率积分变换 PIT）；
  2. 联合分布、边缘分布、条件分布与独立性（含非矩形支撑集反例）；
  3. **一维单调/多对一变换公式**与**多维随机向量雅可比变量代换定理**（联动 Ch 20–21，推导 Box-Muller 变换、**独立和卷积公式**与**比值密度公式**）；
  4. **次序统计量分布**：$X_{(1)}, X_{(n)}, X_{(k)}$ 的精确密度（CDF 求导裂项严证）与联合次序密度（均匀分布直连 $\mathrm{Beta}(k, n-k+1)$）；
  5. **现代条件期望 $\mathbb{E}[X\mid\mathcal{G}]$ 的双重视角**：Kolmogorov 公理化定义（调用 Ch 33 Radon-Nikodym 定理严证存在唯一性）与 **Ch 31 希尔伯特空间 $L^2$ 正交投影定理**（最佳均方逼近与残差正交性）；
  6. 条件期望七大运算律（含“已知信息提出来”四步严证）、**重期望公式（Tower Property）**、条件 Jensen 不等式，以及**全方差公式（Law of Total Variance）**的代数与勾股双证。

---

## 二、从已知出发（平滑过渡）

在上一章 [Ch 33](./ch33_measure_theory_and_probability_axioms.md) 中，我们搭起了现代概率论的钢筋骨架：
- 概率空间 $(\Omega, \mathcal{F}, P)$ 赋予了事件严格的测度；
- 随机变量 $X:\Omega\to\mathbb{R}$ 是一个可测函数，它把抽象样本空间上的概率测度 $P$“推”到实轴 $\mathbb{R}$ 上，形成**分布律（推前测度）** $P_X(B) := P(X \in B)$；
- 借助 Lebesgue 积分与 Radon-Nikodym 导数，期望 $\mathbb{E}[X] = \int_\Omega X\,dP$ 一举统一了离散求和、连续积分与混合分布。

然而，直接拿着抽象测度 $P_X$（定义在庞大的 Borel 集族 $\mathcal{B}(\mathbb{R})$ 上）去做具体计算实在太笨重了。好在 $\mathcal{B}(\mathbb{R})$ 由全体左闭半射线 $(-\infty, x]$ 生成——这意味着，只要记住所有半射线上的累积概率 $F_X(x) := P_X((-\infty, x])$，就已经毫无损漏地锁死了整个分布！

更进一步，高中阶段我们早已熟悉“给定事件 $B$（$P(B)>0$）发生时的条件概率 $P(A\mid B)=\frac{P(A\cap B)}{P(B)}$”，也熟悉一元微积分里的换元积分。但在面对高维连续随机向量时，两块旧锚点立刻撞上了天花板：
- **瓶颈 1（高维非线性变换）**：当我们有多个随机变量 $(X_1, \dots, X_n)$ 并构造新变量 $(Y_1, \dots, Y_n) = \mathbf{g}(X_1, \dots, X_n)$ 时，不仅数值变了，连微元体积也被雅可比行列式扭曲了。
- **瓶颈 2（零概率事件上的条件化）**：如果 $X, Y$ 是连续随机变量，我想问“已知 $Y = 0.5$ 时，$X$ 的平均值是多少？”，那么事件 $B = \{Y = 0.5\}$ 的概率 $P(B) = 0$——古典条件公式瞬间变成毫无意义的 $\frac{0}{0}$！

本章的任务，就是把我们在第 2、4、7 卷亲手锻造的三大重型武器——**确界 $\inf$（Ch 02）、雅可比多元变量代换（Ch 20–21）、希尔伯特空间正交投影（Ch 31）与 Radon-Nikodym 定理（Ch 33）**——全部调入概率论主战场，彻底击碎这两个瓶颈！

---

## 三、核心直觉与几何图像（Intuition First）

### 3.1 广义分位数函数：把“一桶均匀清水”塑形成任意概率分布
想象你手里只有一台极其简陋的随机数发生器：它只能均匀地吐出 $(0, 1)$ 之间的实数 $U \sim \mathrm{Unif}(0,1)$（就像把总量为 $1$ 的概率质量均匀铺在纵轴 $[0, 1]$ 上）。
如何把纵轴上的这截均匀概率水柱，变成任意一个奇形怪状的目标分布 $F_X$（哪怕它既有离散的“悬崖跳变”，又有空无一物的“水平平台”，又有弯弯曲曲的连续斜坡）？

**几何操作只有一步**：从纵轴上随机挑一个高度 $u \in (0, 1)$，水平向右射出一道激光，**记录激光第一次撞上（或超过）阶梯曲线 $y = F_X(x)$ 的横坐标 $x$**！
- 如果目标分布在一个点 $x_0$ 有高度为 $0.3$ 的“悬崖跳变”，那么纵轴上整整一段长度为 $0.3$ 的激光都会狠狠撞在同一堵垂直墙 $x = x_0$ 上——于是落地后的 $x_0$ 恰好聚齐了 $0.3$ 的概率原子！
- 如果目标分布在一截区间 $(1, 2)$ 上是平的（说明 $(1, 2)$ 里没有概率质量），激光只要高度恰好等于平台高度，我们取它**最先碰到的左端点（下确界 $\inf$）**，激光绝不会落进空荡荡的 $(1, 2)$ 内部！

这就是**广义分位数函数（Quantile Function）** $F_X^{-1}(u)$ 的几何本质——它是把 $(0,1)$ 均匀分布“映射塑形”为宇宙中一切一维概率分布的万能模具！

### 3.2 多维变量代换：概率质量守恒与空间橡皮泥的拉伸
设想 $(X, Y)$ 的联合概率密度 $p_{X,Y}(x, y)$ 是一块涂在二维橡胶板上的彩色颜料——颜色越深，代表单位面积上概率质量越密。现在你把橡胶板按一个光滑双射 $\mathbf{g}: (x,y) \mapsto (u,v)$ 任意拉伸、旋转、扭曲。
- **物理铁律（概率质量守恒）**：橡胶板上一小块原始微元面积 $dx\,dy$ 里的概率总量是 $p_{X,Y}(x,y)\,dx\,dy$；变形后，这团颜料落入新微元面积 $du\,dv$ 中，总量必须丝毫不差：
  $$p_{U,V}(u,v)\,du\,dv \;=\; p_{X,Y}(x,y)\,dx\,dy$$
- 由 [Ch 21](./ch21_multiple_integrals_jacobian_gaussian.md) 已知，微元面积的放大倍率恰好是雅可比行列式的绝对值：
  $$dx\,dy \;=\; \left|\det \mathbf{J}_{\mathbf{g}^{-1}}(u, v)\right|\,du\,dv$$
- 如果橡胶板在某处被**拉宽了 $5$ 倍**（$|\det\mathbf{J}_{\mathbf{g}}|=5$，即 $|\det\mathbf{J}_{\mathbf{g}^{-1}}|=\frac{1}{5}$），颜料就会被摊薄成原来的 $\frac{1}{5}$；反之如果被压缩，颜料就会聚拢变浓！

### 3.3 条件期望的双重直觉：“局部平滑抹平”与“阴影正交投影”
当 $X$ 是一个在样本空间 $\Omega$ 上剧烈起伏的随机变量，而你只掌握了**部分信息**（用一个更粗糙的子 $\sigma$-代数 $\mathcal{G} \subseteq \mathcal{F}$ 来刻画，比如“我只能看清把 $\Omega$ 切成若干个像素块之后的画面，或者我只观测到了 $Y$ 的值”）：
1. **平滑抹平直觉（Radon-Nikodym 视角）**：在你的视野 $\mathcal{G}$ 中，同一个像素块 $G \in \mathcal{G}$ 内部的所有细节你都分辨不出来，因此你对 $X$ 的最佳猜测 $Z = \mathbb{E}[X\mid\mathcal{G}]$ 在像素块内只能取常值；为了不欺骗自己，你要求**在你能辨认出的每一个区域 $G \in \mathcal{G}$ 上，猜测值 $Z$ 的积分总量必须与真实值 $X$ 的积分总量完全一致**：$\int_G Z\,dP = \int_G X\,dP$！
2. **几何投影直觉（希尔伯特空间视角）**：把所有方差有限的随机变量看作无限维希尔伯特空间 $L^2(\Omega, \mathcal{F}, P)$ 里的向量，内积就是 $\langle U, V\rangle = \mathbb{E}[UV]$，距离平方就是均方误差 $\mathbb{E}[(U-V)^2]$。而只依赖已知信息 $\mathcal{G}$（比如只依赖 $Y$）的所有随机变量，恰好组成了一个“平面”（闭子空间 $L^2(\Omega, \mathcal{G}, P)$）。那么 $\mathbb{E}[X\mid\mathcal{G}]$ 究竟是谁？**它就是把高空中的向量 $X$ 垂直砸向这个平面落下的那道阴影——唯一正交投影！**
   - 既然是垂直砸下去，残差向量 $X - \mathbb{E}[X\mid\mathcal{G}]$ 必然与平面内**一切向量垂直**；
   - 垂线段最短——所以条件期望必然是所有可能预测函数中**均方误差最小的唯一冠军**；
   - 而在平面上连结“常均值点 $\mathbb{E}[X]$”与“阴影点 $\mathbb{E}[X\mid\mathcal{G}]$”，再竖直连上高空的 $X$，赫然构成一个完美的直角三角形——**全方差公式 $\mathrm{Var}(X) = \mathbb{E}[\mathrm{Var}(X\mid Y)] + \mathrm{Var}(\mathbb{E}[X\mid Y])$ 不过就是这个直角三角形的勾股定理！**

---

## 四、严谨定义、核心定理与无跳步推导（Rigorous Core）

### 4.1 累积分布函数（CDF）、密度函数与广义分位数函数

#### 定义 34.1（累积分布函数 CDF）
设 $X: (\Omega, \mathcal{F}, P) \to (\mathbb{R}, \mathcal{B}(\mathbb{R}))$ 是实值随机变量。称函数 $F_X: \mathbb{R} \to [0, 1]$：
$$F_X(x) \;:=\; P(X \le x) \;=\; P_X\big((-\infty, x]\big), \qquad \forall x \in \mathbb{R}$$
为随机变量 $X$ 的**累积分布函数（Cumulative Distribution Function，简称 CDF）**——大白话本质：站在实轴的 $x$ 处往左看，收集到的全部概率质量总和。

#### 定理 34.1（CDF 的四大公理性质与跳跃原子公式）
任意实值随机变量 $X$ 的 CDF $F_X$ 必然满足以下四条性质，且对任意 $a < b$ 与 $x \in \mathbb{R}$ 精确成立：
1. **单调不减性**：若 $x_1 \le x_2$，则 $F_X(x_1) \le F_X(x_2)$；
2. **右连续性（Right-Continuity）**：对任意 $x \in \mathbb{R}$，$\lim_{y \downarrow x} F_X(y) = F_X(x)$；
3. **无穷远边界**：$\lim_{x \to -\infty} F_X(x) = 0$ 且 $\lim_{x \to +\infty} F_X(x) = 1$；
4. **左极限与跳跃原子公式**：左极限 $F_X(x^-) := \lim_{y \uparrow x} F_X(y)$ 处处存在且等于 $P(X < x)$，因此：
   $$P(X = x) \;=\; F_X(x) - F_X(x^-), \qquad P(a < X \le b) \;=\; F_X(b) - F_X(a)$$

> **【定理条件剖析】**：为什么 CDF 一定是**右连续**而不是左连续？根源在于定义中用的是闭右端不等号 $\{X \le x\}$ 而不是严格不等号 $\{X < x\}$！右连续且左极限处处存在的函数在概率论与随机过程论文中有一个著名法语简称 **càdlàg**（*continue à droite, limite à gauche*，右连左极）。反过来，由测度延拓理论（Lebesgue-Stieltjes 测度定理），**任何满足性质 1–3 的函数 $F:\mathbb{R}\to[0,1]$ 都唯一对应一个概率测度 $P_F$ 使其成为 CDF**！

**【完整无跳步证明】**：
1. **单调性**：若 $x_1 \le x_2$，则事件满足包含关系 $\{X \le x_1\} \subseteq \{X \le x_2\}$。由 [Ch 33](./ch33_measure_theory_and_probability_axioms.md) 概率测度的单调性立得 $F_X(x_1) = P(X \le x_1) \le P(X \le x_2) = F_X(x_2)$。
2. **右连续性**：固定 $x \in \mathbb{R}$，由 Ch 06 Heine 归结定理，只需证明对任意严格单调递减趋于 $x$ 的数列 $y_n \downarrow x$，都有 $\lim_{n\to\infty} F_X(y_n) = F_X(x)$。
   - 令事件列 $A_n := \{X \le y_n\}$。因 $y_1 > y_2 > \cdots$，故 $A_1 \supseteq A_2 \supseteq \cdots$ 单调递减；
   - 检验交集：$\omega \in \bigcap_{n=1}^\infty A_n \iff \forall n,\; X(\omega) \le y_n \iff X(\omega) \le \lim_{n\to\infty} y_n = x$，即 $\bigcap_{n=1}^\infty A_n = \{X \le x\}$；
   - 因为 $P$ 是**有限测度**（$P(A_1) \le 1 < \infty$），直接调用 **Ch 33 测度上连续性定理**立得：
     $$\lim_{n\to\infty} F_X(y_n) \;=\; \lim_{n\to\infty} P(A_n) \;=\; P\!\left(\bigcap_{n=1}^\infty A_n\right) \;=\; P(X \le x) \;=\; F_X(x)$$
3. **无穷远边界**：
   - 取 $x_n = -n \downarrow -\infty$，令 $B_n := \{X \le -n\}$。因随机变量 $X(\omega) \in \mathbb{R}$ 处处取有限实值，不存在 $\omega$ 使 $X(\omega) \le -n$ 对一切 $n$ 成立，故 $B_n \downarrow \emptyset$。再由 Ch 33 测度上连续性得 $\lim_{n\to\infty} F_X(-n) = P(\emptyset) = 0$，结合单调性得 $\lim_{x\to-\infty} F_X(x) = 0$；
   - 取 $x_n = n \uparrow +\infty$，令 $C_n := \{X \le n\}$，则 $C_n \uparrow \Omega$。由 **Ch 33 测度下连续性定理**得 $\lim_{n\to\infty} F_X(n) = P(\Omega) = 1$，结合单调性得 $\lim_{x\to+\infty} F_X(x) = 1$。
4. **左极限与区间公式**：
   - 因 $F_X$ 单调不减有界，由 Ch 05/06 单调有界定理，左极限 $F_X(x^-)$ 必存在。取 $z_n \uparrow x$（$z_n < x$），令 $D_n := \{X \le z_n\}$，则 $D_n$ 单调递增且 $\bigcup_{n=1}^\infty D_n = \{X < x\}$（若 $X(\omega) < x$，因 $z_n \to x$ 必存在 $N$ 使 $X(\omega) \le z_N$）。由测度下连续性立得：
     $$F_X(x^-) \;=\; \lim_{n\to\infty} P(D_n) \;=\; P\!\left(\bigcup_{n=1}^\infty D_n\right) \;=\; P(X < x)$$
   - 又因 $\{X \le x\} = \{X < x\} \sqcup \{X = x\}$（互斥并），由有限可加性立得 $F_X(x) = F_X(x^-) + P(X = x)$，移项即得 $P(X = x) = F_X(x) - F_X(x^-)$！同理由 $\{X \le b\} = \{X \le a\} \sqcup \{a < X \le b\}$ 得 $P(a < X \le b) = F_X(b) - F_X(a)$。$\blacksquare$

#### 三类核心分布与 PMF / PDF 的测度论统一
结合 [Ch 33](./ch33_measure_theory_and_probability_axioms.md) 的 Lebesgue 分解与 Radon-Nikodym 导数，常见随机变量按推前测度 $P_X$ 的性质分为：
1. **离散型（Discrete）**：存在至多可数支撑集 $\mathcal{S} = \{x_1, x_2, \dots\} \subset \mathbb{R}$ 使 $P_X(\mathcal{S}) = 1$。此时 $P_X$ 关于 $\mathcal{S}$ 上的计数测度 $\#$ 绝对连续，其 Radon-Nikodym 导数就是**概率质量函数（Probability Mass Function，简称 PMF）**：
   $$p_X(x_k) \;:=\; \frac{dP_X}{d\#}(x_k) \;=\; P(X = x_k) \;\ge\; 0, \qquad \sum_{k} p_X(x_k) \;=\; 1$$
2. **绝对连续型（Absolutely Continuous）**：$P_X \ll \lambda$（关于实轴 Lebesgue 测度绝对连续）。此时其 Radon-Nikodym 导数就是**概率密度函数（Probability Density Function，简称 PDF）** $p_X(x) := \frac{dP_X}{d\lambda}(x) \ge 0$，满足对一切 Borel 集 $B \in \mathcal{B}(\mathbb{R})$：
   $$P(X \in B) \;=\; \int_B p_X(x)\,dx, \qquad F_X(x) \;=\; \int_{-\infty}^x p_X(t)\,dt$$
   在 $p_X$ 的连续点处，由 Ch 08 微积分基本定理 FTC I，有 $F_X'(x) = p_X(x)$。
3. **混合型与奇异连续型**：如 Ch 33 例题 33.3 的混合测度 $P = \frac{2}{3}\mathrm{Exp}(1) + \frac{1}{3}\delta_0$，以及练习 6 的康托“魔鬼阶梯”（连续但 $P_X \perp \lambda$，没有 PDF 也没有 PMF！）。

> **⚠️ 易错陷阱 1：PDF 绝不是概率，它可以大于 $1$ 甚至趋于 $+\infty$！**
> 许多初学者误把 $p_X(x)$ 当成 $P(X=x)$，进而以为“概率密度不能超过 $1$”。大错特错！
> - **反例 1**：$X \sim \mathrm{Unif}(0, 0.1)$ 的密度 $p_X(x) = 10$（对 $x \in (0, 0.1)$），远大于 $1$！因为 $p_X(x)$ 的物理量纲是**单位长度上的概率密度**，只要积分面积 $\int_0^{0.1} 10\,dx = 1$ 即可；
> - **反例 2**：$X \sim \mathrm{Beta}(\frac{1}{2}, 1)$ 的密度 $p_X(x) = \frac{1}{2\sqrt{x}}$（$x \in (0, 1)$），当 $x \to 0^+$ 时 $p_X(x) \to +\infty$，依然完全合法（$\int_0^1 \frac{1}{2\sqrt{x}}\,dx = 1$）！
> - 同时对任意绝对连续随机变量，任意单点事件概率恒为 $P(X=x) = \int_x^x p_X(t)\,dt = 0$，但事件 $\{X=x\}$ 并非不可能事件 $\emptyset$！

#### 定义 34.2（广义分位数函数 Quantile Function）
对任意 CDF $F_X: \mathbb{R} \to [0, 1]$，定义其**广义逆 CDF**，又称**分位数函数（Quantile Function）** $F_X^{-1}: (0, 1) \to \mathbb{R}$ 为：
$$F_X^{-1}(u) \;:=\; \inf\big\{x \in \mathbb{R} : F_X(x) \ge u\big\}, \qquad \forall u \in (0, 1)$$
大白话本质：对给定的累积概率阈值 $u \in (0, 1)$，在实轴上找“第一个使累积概率达到或跨过 $u$ 的最左侧临界点”。

#### 定理 34.2（广义分位数的核心 Galois 等价与逆变换采样定理）
设 $F_X$ 为任意随机变量的 CDF（无论连续、离散还是混合）。则：
1. **核心等价引理**：对一切 $u \in (0, 1)$ 与 $x \in \mathbb{R}$，严格成立：
   $$F_X^{-1}(u) \;\le\; x \quad\iff\quad u \;\le\; F_X(x)$$
2. **逆变换采样定理（Inverse Transform Sampling）**：若 $U \sim \mathrm{Unif}(0, 1)$，定义随机变量 $Y := F_X^{-1}(U)$，则 $Y$ 的 CDF 精确等于 $F_X$（即 $F_X^{-1}(U) \stackrel{d}{=} X$）！
3. **概率积分变换定理（Probability Integral Transform, PIT）**：若 $F_X$ **处处连续**，则随机变量 $V := F_X(X)$ 精确服从 $\mathrm{Unif}(0, 1)$！

**【完整无跳步证明】**：
1. **证明核心等价引理**：记集合 $A_u := \{t \in \mathbb{R} : F_X(t) \ge u\}$。
   - **检验非空与有下界**：因 $u \in (0, 1)$ 且 $\lim_{t\to+\infty} F_X(t) = 1 > u$，必存在充分大的 $M$ 使 $F_X(M) \ge u$，故 $A_u \neq \emptyset$；又因 $\lim_{t\to-\infty} F_X(t) = 0 < u$，存在 $m$ 使 $t \le m$ 时 $F_X(t) < u$，故 $A_u$ 有下界 $m$。由 Ch 02 实数完备性，$F_X^{-1}(u) = \inf A_u \in \mathbb{R}$ 必有限存在！
   - **证明“$\Longleftarrow$”**：若 $u \le F_X(x)$，按定义立刻有 $x \in A_u$。由下确界定义（下界不大于集合中任一元素），立刻得 $F_X^{-1}(u) = \inf A_u \le x$！
   - **证明“$\Longrightarrow$”**（**这里精准用到了 CDF 的右连续性！**）：设 $x_0 := F_X^{-1}(u) = \inf A_u \le x$。由 Ch 02 下确界的 $\varepsilon$-刻画，对每个正整数 $n \ge 1$，必存在 $t_n \in A_u$ 满足 $x_0 \le t_n < x_0 + \frac{1}{n}$。
     - 因为 $t_n \in A_u$，有 $F_X(t_n) \ge u$；
     - 令 $y_n := x_0 + \frac{1}{n}$，因 $t_n < y_n$ 及 $F_X$ 单调不减，故 $F_X(y_n) \ge F_X(t_n) \ge u$；
     - 令 $n \to \infty$，有 $y_n \downarrow x_0$。由定理 34.1 的**右连续性**，取极限立得 $F_X(x_0) = \lim_{n\to\infty} F_X(y_n) \ge u$；
     - 最后因 $x_0 \le x$ 及 $F_X$ 单调不减，立得 $F_X(x) \ge F_X(x_0) \ge u$！双向证毕！
2. **证明逆变换采样定理**：因为 $F_X^{-1}$ 单调不减，故必为 Borel 可测函数，从而 $Y = F_X^{-1}(U)$ 是良定义的随机变量。对任意 $x \in \mathbb{R}$，直接应用刚证的核心等价引理：
   $$F_Y(x) \;=\; P\big(F_X^{-1}(U) \le x\big) \;=\; P\big(U \le F_X(x)\big)$$
   因为 $U \sim \mathrm{Unif}(0, 1)$ 且 $F_X(x) \in [0, 1]$，右端精确等于 $F_X(x)$！即 $F_Y \equiv F_X$！
3. **证明 PIT（连续情形）**：设 $F_X$ 处处连续。固定任意 $u \in (0, 1)$，记 $x_u := F_X^{-1}(u)$。由于 $F_X$ 连续（既右连续又左连续），一方面已证 $F_X(x_u) \ge u$；另一方面对任意 $n$ 有 $x_u - \frac{1}{n} \notin A_u$，故 $F_X(x_u - \frac{1}{n}) < u$，令 $n \to \infty$ 由**左连续性**得 $F_X(x_u) \le u$，从而精确达到 $F_X(x_u) = u$！
   现在考察事件 $\{F_X(X) \le u\}$ 与 $\{X \le x_u\}$ 的关系：
   - 显然由单调性，$X \le x_u \implies F_X(X) \le F_X(x_u) = u$，故 $\{X \le x_u\} \subseteq \{F_X(X) \le u\}$；
   - 反过来，若 $F_X(X) \le u$，考虑集合 $B_u := \{x : F_X(x) \le u\}$，记其上确界 $x_u^+ := \sup B_u$（如果 $F_X$ 在高度 $u$ 有一段水平平台 $[x_u, x_u^+]$，那么对平台内所有点 $x$ 都有 $F_X(x) = u$！）。由连续性仍有 $F_X(x_u^+) = u$ 且 $\{F_X(X) \le u\} \subseteq \{X \le x_u^+\}$！
   - 两头夹逼立得：
     $$u \;=\; F_X(x_u) \;=\; P(X \le x_u) \;\le\; P\big(F_X(X) \le u\big) \;\le\; P(X \le x_u^+) \;=\; F_X(x_u^+) \;=\; u$$
   于是 $P(F_X(X) \le u) = u$ 对所有 $u \in (0, 1)$ 成立，故 $F_X(X) \sim \mathrm{Unif}(0, 1)$！$\blacksquare$

> **⚠️ 易错陷阱 2（为什么 PIT 必须要求 $F_X$ 连续？）**：
> 若 $X$ 是离散的（例如 $X \sim \mathrm{Bernoulli}(0.5)$），那么 $F_X(0) = 0.5, F_X(1) = 1$，因此随机变量 $F_X(X)$ 只取两个离散值 $\{0.5, 1\}$（各占概率 $0.5$），根本不可能服从连续的 $\mathrm{Unif}(0,1)$！相反，**逆变换采样 $F_X^{-1}(U) \stackrel{d}{=} X$ 完全不需要连续性假设**——它对离散、连续、混合乃至康托奇异分布无条件普适！

---

### 4.2 联合分布、边缘分布、条件分布与独立性

设 $\mathbf{X} = (X_1, \dots, X_n)^\top: (\Omega, \mathcal{F}, P) \to (\mathbb{R}^n, \mathcal{B}(\mathbb{R}^n))$ 是一个 $n$ 维**随机向量（Random Vector）**。

#### 1. 联合 CDF 与矩形差分条件
二维联合 CDF 定义为 $F_{X,Y}(x, y) := P(X \le x, Y \le y)$。
给定平面矩形 $R = (a_1, b_1] \times (a_2, b_2]$（$a_1 < b_1, a_2 < b_2$），由集合容斥（Ch 03）立得**二阶矩形差分公式**：
$$P(a_1 < X \le b_1,\; a_2 < Y \le b_2) \;=\; F_{X,Y}(b_1, b_2) - F_{X,Y}(a_1, b_2) - F_{X,Y}(b_1, a_2) + F_{X,Y}(a_1, a_2) \;\ge\; 0$$

> **⚠️ 易错陷阱 3（对每个变量分别单调不减 $\neq$ 合法的联合 CDF！）**：
> 构造二元函数 $F(x, y) := \mathbf{1}_{\{x + y \ge 1\}}$（对 $x, y \ge 0$ 并在其他象限适当置 $0$，严格写成 $F(x,y) = 1$ 当 $x \ge 0, y \ge 0$ 且 $x+y \ge 1$，否则 $0$）。
> - 检查单变量单调性：固定 $y$ 时 $F$ 关于 $x$ 单调不减；固定 $x$ 时 $F$ 关于 $y$ 单调不减；而且右连续、边界极限也满足！
> - **然而检验矩形 $(0, 1] \times (0, 1]$ 的概率**：
>   $$F(1,1) - F(0,1) - F(1,0) + F(0,0) \;=\; 1 - 1 - 1 + 0 \;=\; -1 \;<\; 0$$
> 算出了**负概率 $-1$**！因此联合 CDF 必须满足**二阶差分非负性（2-increasing）**，绝不能靠单变量单调随便拼凑！

#### 2. 边缘化（Marginalization）与初等条件密度
若 $(X, Y)$ 具有联合概率密度 $p_{X,Y}(x, y) = \frac{dP_{X,Y}}{d\lambda_2}(x, y)$（绝对连续型），则由 **Ch 21 Tonelli 定理**（非负函数无条件允许换序积分）：
- **边缘密度（Marginal PDF）**：把不需要的变量积分“抹掉”：
  $$p_X(x) \;=\; \int_{-\infty}^{+\infty} p_{X,Y}(x, y)\,dy, \qquad p_Y(y) \;=\; \int_{-\infty}^{+\infty} p_{X,Y}(x, y)\,dx$$
- **初等条件概率密度（Conditional PDF）**：对任意满足 $p_X(x) > 0$ 的 $x$，定义：
  $$p_{Y\mid X}(y \mid x) \;:=\; \frac{p_{X,Y}(x, y)}{p_X(x)}$$
  为什么这个比值合理？设 $p_{X,Y}$ 连续，取极窄竖条 $\{x \le X \le x + \Delta x\}$（概率 $\approx p_X(x)\Delta x > 0$），再求 $Y$ 落入 $[y, y+\Delta y]$ 的古典条件概率：
  $$\frac{P(x \le X \le x+\Delta x,\; y \le Y \le y+\Delta y)}{P(x \le X \le x+\Delta x)} \;\approx\; \frac{p_{X,Y}(x, y)\,\Delta x\,\Delta y}{p_X(x)\,\Delta x} \;=\; \frac{p_{X,Y}(x, y)}{p_X(x)}\,\Delta y$$
  分子分母中的 $\Delta x$ 奇迹般消掉了！于是连乘公式 $p_{X,Y}(x,y) = p_X(x)\,p_{Y\mid X}(y\mid x)$ 与连续版贝叶斯公式 $p_{X\mid Y}(x\mid y) = \frac{p_X(x)p_{Y\mid X}(y\mid x)}{\int p_X(t)p_{Y\mid X}(y\mid t)\,dt}$ 自然成立。

#### 3. 随机变量的独立性及其等价刻画
回忆 [Ch 33](./ch33_measure_theory_and_probability_axioms.md)：随机变量 $X_1, \dots, X_n$ **相互独立**，是指对一切 Borel 集 $B_1, \dots, B_n \in \mathcal{B}(\mathbb{R})$：
$$P(X_1 \in B_1, \dots, X_n \in B_n) \;=\; \prod_{i=1}^n P(X_i \in B_i)$$
这等价于：
1. **联合 CDF 分解**：$\forall (x_1, \dots, x_n) \in \mathbb{R}^n,\; F_{X_1,\dots,X_n}(x_1, \dots, x_n) = \prod_{i=1}^n F_{X_i}(x_i)$；
2. **联合 PMF / PDF 分解**（离散或绝对连续情形）：$p_{X_1,\dots,X_n}(x_1, \dots, x_n) = \prod_{i=1}^n p_{X_i}(x_i)$（对连续型在 $\lambda_n$-a.e. 意义下成立）；
3. **因子分解便捷判别法**：若存在非负可测函数 $h_1, \dots, h_n$ 使联合密度对**全体** $(x_1, \dots, x_n) \in \mathbb{R}^n$（包含指示函数！）写成 $p_{X_1,\dots,X_n}(x_1, \dots, x_n) = h_1(x_1) h_2(x_2) \cdots h_n(x_n)$，则 $X_1, \dots, X_n$ 必然相互独立，且 $p_{X_i}(x_i) = \frac{h_i(x_i)}{\int h_i(t)\,dt}$；
4. **期望乘积律**：若 $X, Y$ 独立，且 $g(X), h(Y) \in L^1$，则 $\mathbb{E}[g(X)h(Y)] = \mathbb{E}[g(X)]\mathbb{E}[h(Y)]$（反之，若对一切有界可测 $g, h$ 成立，令 $g=\mathbf{1}_{B_1}, h=\mathbf{1}_{B_2}$ 即推回独立性！）。

> **⚠️ 易错陷阱 4（看独立性绝不能只看公式，必须把支撑集的指示函数一起写进来！）**：
> 设 $(X, Y)$ 在三角形或抛物线区域 $D = \{(x, y) : 0 < x < 1,\; x^2 < y < 1\}$ 上均匀分布（见后文例题 34.3）。它的密度表达式看起来是个光秃秃的常数：
> $$p_{X,Y}(x, y) \;=\; \frac{3}{2} \cdot \mathbf{1}_{\{0 < x < 1,\; x^2 < y < 1\}}$$
> 如果你忘了后面的指示函数 $\mathbf{1}_D(x, y)$，误以为“常数 $\frac{3}{2} = \frac{3}{2} \cdot 1$ 可拆成 $x$ 与 $y$ 的乘积”，就会荒唐地判定 $X, Y$ 独立！
> **真相**：区域 $D$ **不是**笛卡尔积矩形 $A \times B$！只要知道 $X = 0.9$，立刻知道 $Y$ 绝不可能落在 $(0, 0.81)$ 内（条件分布被死死卡住），$X$ 与 $Y$ 强烈相关！**独立性的几何必要条件是：联合密度的支撑集必须是笛卡尔积（矩形）！**

---

### 4.3 一维与多维随机变量的变换（雅可比公式、卷积与比值）

#### 定理 34.3（一维严格单调与分段单调变换公式）
设 $X$ 是绝对连续随机变量，密度为 $p_X(x)$，支撑在开区间 $I \subseteq \mathbb{R}$ 上。
1. **严格单调 $C^1$ 变换**：设 $g: I \to J$ 严格单调且 $g \in C^1(I)$，在 $I$ 上 $g'(x) \neq 0$（从而逆函数 $g^{-1}: J \to I$ 存在且可微）。则 $Y := g(X)$ 的概率密度为：
   $$p_Y(y) \;=\; \begin{cases} p_X\big(g^{-1}(y)\big)\,\left|\dfrac{d}{dy}g^{-1}(y)\right| \;=\; \dfrac{p_X\big(g^{-1}(y)\big)}{\big|g'\big(g^{-1}(y)\big)\big|}, & y \in J \\[10pt] 0, & y \notin J \end{cases}$$
2. **分段单调（多对一）变换**：若 $I$ 可拆分为至多可数个互不相交的开区间 $I_1, I_2, \dots$（相差一个零测集），在每个 $I_k$ 上 $g_k := g|_{I_k}: I_k \to J_k$ 皆为严格单调 $C^1$ 映射且 $g_k' \neq 0$，则对每个 $y$ 将所有原像支路叠加：
   $$p_Y(y) \;=\; \sum_{k:\; y \in J_k} p_X\big(g_k^{-1}(y)\big)\,\left|\frac{d}{dy}g_k^{-1}(y)\right| \;=\; \sum_{x \in g^{-1}(\{y\})} \frac{p_X(x)}{|g'(x)|}$$

**【完整无跳步证明】**：
1. 固定 $y \in J$，分两种单调方向直接用 CDF 推导：
   - **情形 A（$g$ 严格递增）**：$g(X) \le y \iff X \le g^{-1}(y)$，故 $F_Y(y) = F_X(g^{-1}(y))$。两侧对 $y$ 求导（Ch 07 链式法则 + 反函数求导法则）：
     $$p_Y(y) \;=\; F_Y'(y) \;=\; F_X'\big(g^{-1}(y)\big) \cdot \frac{d}{dy}g^{-1}(y) \;=\; p_X\big(g^{-1}(y)\big)\,\frac{d}{dy}g^{-1}(y)$$
     因 $g$ 严格递增，$\frac{d}{dy}g^{-1}(y) > 0$，故等于其绝对值！
   - **情形 B（$g$ 严格递减）**：不等号翻转！$g(X) \le y \iff X \ge g^{-1}(y)$，故 $F_Y(y) = 1 - F_X(g^{-1}(y))$（利用连续型单点概率为 $0$）。两侧对 $y$ 求导：
     $$p_Y(y) \;=\; -p_X\big(g^{-1}(y)\big)\,\frac{d}{dy}g^{-1}(y)$$
     因 $g$ 严格递减，$\frac{d}{dy}g^{-1}(y) < 0$，所以 $-\frac{d}{dy}g^{-1}(y) = \left|\frac{d}{dy}g^{-1}(y)\right|$！两种情形完美统一为一个绝对值！
2. **分段单调情形**：对任意 Borel 集 $B \subseteq \mathbb{R}$，因 $I \setminus \bigsqcup_k I_k$ 为零测集，利用可数可加性与每支上的变量代换（Ch 08 换元积分）：
   $$P(Y \in B) \;=\; \sum_k P\big(X \in I_k \cap g_k^{-1}(B)\big) \;=\; \sum_k \int_{g_k^{-1}(B \cap J_k)} p_X(x)\,dx \;=\; \sum_k \int_{B \cap J_k} p_X\big(g_k^{-1}(y)\big)\left|\frac{d}{dy}g_k^{-1}(y)\right|dy$$
   由非负级数 Tonelli/MCT 交换求和与积分，立得 $p_Y(y) = \sum_{k:\, y \in J_k} p_X(g_k^{-1}(y))\left|\frac{d}{dy}g_k^{-1}(y)\right|$！$\blacksquare$

> **快闪手算验证（平方变换产出 $\chi_1^2$ 分布）**：
> 设 $X \sim \mathcal{N}(0, 1)$，$Y = g(X) = X^2$。在 $(-\infty, 0)$ 与 $(0, +\infty)$ 上两支分别单调，对每个 $y > 0$ 有两个原像 $x_{\pm} = \pm\sqrt{y}$，且 $|g'(x_{\pm})| = 2\sqrt{y}$。直接套用多对一公式：
> $$p_Y(y) \;=\; \frac{p_X(\sqrt{y})}{2\sqrt{y}} + \frac{p_X(-\sqrt{y})}{2\sqrt{y}} \;=\; 2 \cdot \frac{\frac{1}{\sqrt{2\pi}}e^{-y/2}}{2\sqrt{y}} \;=\; \frac{1}{\sqrt{2\pi}}\,y^{-1/2} e^{-y/2}, \qquad y > 0$$
> 回顾 Ch 09 中 $\Gamma(\frac{1}{2}) = \sqrt{\pi}$，这恰好是 $\mathrm{Gamma}(\frac{1}{2}, \frac{1}{2})$，即自由度为 $1$ 的卡方分布 $\chi_1^2$！

---

#### 定理 34.4（多维随机向量雅可比变量代换定理）
设 $\mathbf{X} \in \mathbb{R}^n$ 是具有联合密度 $p_{\mathbf{X}}(\mathbf{x})$ 的绝对连续随机向量，其支撑包含在开集 $U \subseteq \mathbb{R}^n$ 内（即 $P(\mathbf{X} \in U) = 1$）。设 $\mathbf{g}: U \to V$（$V \subseteq \mathbb{R}^n$ 为开集）是一个 **$C^1$ 微分同胚（Diffeomorphism）**——即 $\mathbf{g}$ 是双射，$\mathbf{g} \in C^1(U)$，且雅可比行列式在 $U$ 上处处非零（$\det \mathbf{J}_{\mathbf{g}}(\mathbf{x}) \neq 0$，由 Ch 20 反函数定理自动保证 $\mathbf{g}^{-1} \in C^1(V)$）。
则随机向量 $\mathbf{Y} := \mathbf{g}(\mathbf{X})$ 在 $V$ 上的联合概率密度为：
$$p_{\mathbf{Y}}(\mathbf{y}) \;=\; p_{\mathbf{X}}\big(\mathbf{g}^{-1}(\mathbf{y})\big)\,\left|\det \mathbf{J}_{\mathbf{g}^{-1}}(\mathbf{y})\right| \;=\; \frac{p_{\mathbf{X}}(\mathbf{x})}{\left|\det \mathbf{J}_{\mathbf{g}}(\mathbf{x})\right|}\Bigg|_{\mathbf{x} = \mathbf{g}^{-1}(\mathbf{y})}, \qquad \forall \mathbf{y} \in V$$
而在 $\mathbb{R}^n \setminus V$ 上 $p_{\mathbf{Y}}(\mathbf{y}) = 0$。

| 符号 | 精确含义 | 形状与注意事项 |
| :--- | :--- | :--- |
| $\mathbf{g}(\mathbf{x})$ | 正向变换 $\mathbf{x} \mapsto \mathbf{y}$ | $U \subseteq \mathbb{R}^n \to V \subseteq \mathbb{R}^n$，必须同维双射 |
| $\mathbf{J}_{\mathbf{g}}(\mathbf{x})$ | 正向雅可比矩阵，$\big(\mathbf{J}_{\mathbf{g}}\big)_{ij} = \dfrac{\partial g_i}{\partial x_j}$ | $n \times n$ 方阵（分子布局，详见 Ch 20 & Ch 23） |
| $\mathbf{J}_{\mathbf{g}^{-1}}(\mathbf{y})$ | 逆向雅可比矩阵，$\big(\mathbf{J}_{\mathbf{g}^{-1}}\big)_{ij} = \dfrac{\partial (\mathbf{g}^{-1})_i}{\partial y_j}$ | 满足 $\mathbf{J}_{\mathbf{g}^{-1}}(\mathbf{y}) = \big[\mathbf{J}_{\mathbf{g}}(\mathbf{g}^{-1}(\mathbf{y}))\big]^{-1}$ |
| $\left|\det\mathbf{J}_{\mathbf{g}^{-1}}(\mathbf{y})\right|$ | 逆变换局部体积伸缩倍率 | **绝对值不可漏**！乘在 $p_{\mathbf{X}}$ 上；若用正向雅可比则**除以** $|\det\mathbf{J}_{\mathbf{g}}|$！ |

**【完整无跳步证明】**：
任取 Borel 集 $B \subseteq V$。因为 $\mathbf{g}$ 是双射，事件 $\{\mathbf{Y} \in B\} = \{\mathbf{g}(\mathbf{X}) \in B\} = \{\mathbf{X} \in \mathbf{g}^{-1}(B)\}$。
因此：
$$P(\mathbf{Y} \in B) \;=\; P\big(\mathbf{X} \in \mathbf{g}^{-1}(B)\big) \;=\; \int_{\mathbf{g}^{-1}(B)} p_{\mathbf{X}}(\mathbf{x})\,d\mathbf{x}$$
现在对右端重积分作变量代换 $\mathbf{x} = \mathbf{g}^{-1}(\mathbf{y})$（其中 $\mathbf{y}$ 扫过 $B$）。直接调用 **Ch 21 多元变量代换定理**，微元满足 $d\mathbf{x} = |\det \mathbf{J}_{\mathbf{g}^{-1}}(\mathbf{y})|\,d\mathbf{y}$，立得：
$$P(\mathbf{Y} \in B) \;=\; \int_{B} p_{\mathbf{X}}\big(\mathbf{g}^{-1}(\mathbf{y})\big)\,\left|\det \mathbf{J}_{\mathbf{g}^{-1}}(\mathbf{y})\right|\,d\mathbf{y}$$
由于上式对一切 Borel 集 $B \subseteq V$ 均成立（且 $P(\mathbf{Y} \notin V) = 0$），根据概率密度的定义（Radon-Nikodym 导数的唯一性），被积函数即为 $p_{\mathbf{Y}}(\mathbf{y})$！
最后，对恒等式 $\mathbf{g}(\mathbf{g}^{-1}(\mathbf{y})) \equiv \mathbf{y}$ 应用 Ch 20 链式法则，得 $\mathbf{J}_{\mathbf{g}}(\mathbf{g}^{-1}(\mathbf{y}))\,\mathbf{J}_{\mathbf{g}^{-1}}(\mathbf{y}) = \mathbf{I}_n$。两侧取行列式绝对值（Ch 13 乘积法则）立得 $\left|\det \mathbf{J}_{\mathbf{g}^{-1}}(\mathbf{y})\right| = \frac{1}{\left|\det \mathbf{J}_{\mathbf{g}}(\mathbf{x})\right|}\big|_{\mathbf{x}=\mathbf{g}^{-1}(\mathbf{y})}$！$\blacksquare$

> **⚠️ 易错陷阱 5（论文最高频笔误：正向雅可比 vs 逆向雅可比乘除搞反！）**：
> 记住一句永不翻车的物理口诀：**“用谁的微分，就乘谁的导数”**——我们在算 $p_{\mathbf{Y}}(\mathbf{y})\,d\mathbf{y} = p_{\mathbf{X}}(\mathbf{x})\,d\mathbf{x}$，所以：
> $$p_{\mathbf{Y}}(\mathbf{y}) \;=\; p_{\mathbf{X}}(\mathbf{x}) \cdot \left|\det \frac{\partial \mathbf{x}}{\partial \mathbf{y}}\right| \;=\; p_{\mathbf{X}}(\mathbf{x}) \cdot \left|\det \frac{\partial \mathbf{y}}{\partial \mathbf{x}}\right|^{-1}$$
> 记忆检查法：假设一维拉伸 $Y = 2X$（空间拉大 $2$ 倍），密度必须**缩水一半** $p_Y(y) = \frac{1}{2}p_X(y/2)$！这里 $\frac{dy}{dx} = 2$（在分母），$\frac{dx}{dy} = \frac{1}{2}$（在分子）。每次写完公式，拿 $Y = 2X$ 默念一秒即可 100% 杜绝乘除搞反！

#### 经典应用三大宝石（Box-Muller、独立和卷积、比值密度）

##### 宝石 1：Box-Muller 变换（用均匀随机数精确生成独立标准高斯）
设 $U_1, U_2 \stackrel{\text{i.i.d.}}{\sim} \mathrm{Unif}(0, 1)$，定义非线性映射 $\mathbf{g}: (0,1)^2 \to \mathbb{R}^2 \setminus \{z_1 \ge 0, z_2 = 0\}$：
$$Z_1 \;=\; \sqrt{-2\ln U_1}\cos(2\pi U_2), \qquad Z_2 \;=\; \sqrt{-2\ln U_1}\sin(2\pi U_2)$$
- **第一步（检验双射与求逆）**：$Z_1^2 + Z_2^2 = -2\ln U_1 \implies U_1 = \exp\!\left(-\frac{Z_1^2+Z_2^2}{2}\right) \in (0, 1)$，且辐角 $2\pi U_2 \in (0, 2\pi)$ 唯一确定，故除去零测半射线外严格是 $C^1$ 双射！
- **第二步（算正向雅可比行列式）**：记 $R := \sqrt{-2\ln U_1}$（故 $\frac{dR}{dU_1} = \frac{-1}{U_1 R}$）与 $\Theta := 2\pi U_2$：
  $$\mathbf{J}_{\mathbf{g}}(u_1, u_2) \;=\; \begin{bmatrix} \frac{-1}{u_1 R}\cos\Theta & -2\pi R\sin\Theta \\[6pt] \frac{-1}{u_1 R}\sin\Theta & 2\pi R\cos\Theta \end{bmatrix}$$
  直接展开行列式：
  $$\det \mathbf{J}_{\mathbf{g}}(u_1, u_2) \;=\; -\frac{2\pi}{u_1}\cos^2\Theta - \frac{2\pi}{u_1}\sin^2\Theta \;=\; -\frac{2\pi}{u_1}$$
- **第三步（套用定理 34.4）**：因为 $p_{U_1, U_2}(u_1, u_2) = 1$ 且 $u_1 = e^{-(z_1^2+z_2^2)/2}$：
  $$p_{Z_1, Z_2}(z_1, z_2) \;=\; \frac{1}{\left|-2\pi / u_1\right|} \;=\; \frac{u_1}{2\pi} \;=\; \frac{1}{\sqrt{2\pi}}e^{-z_1^2/2} \cdot \frac{1}{\sqrt{2\pi}}e^{-z_2^2/2}$$
  **惊人结论**：$Z_1, Z_2$ 竟然是**严格相互独立的标准正态分布 $\mathcal{N}(0,1)$**！顺便看逆方向：把两个独立标准高斯转成极坐标 $(R, \Theta)$，立得半径平方 $R^2 = Z_1^2 + Z_2^2 \sim \mathrm{Exp}(\frac{1}{2}) = \chi_2^2$ 与角度 $\Theta \sim \mathrm{Unif}(0, 2\pi)$ 相互独立！

##### 宝石 2：增广辅助变量法 $\implies$ 独立和的卷积公式（推论 34.1）
如果我只想要**一个**目标变量 $Z = X + Y$（降维 $2 \to 1$），定理 34.4 要求同维双射怎么办？**绝招叫“增广辅助变量法（Auxiliary Variable Method）”**：人为补上一个最简单的辅助变量（比如 $W = X$），凑成 $2 \to 2$ 双射，求出 $(Z, W)$ 联合密度后，再把 $W$ 积分边缘化掉！
- 令 $(Z, W) = (X + Y,\; X)$，逆变换为 $(X, Y) = (W,\; Z - W)$；
- 逆向雅可比矩阵 $\mathbf{J}_{\mathbf{g}^{-1}}(z, w) = \begin{bmatrix} 0 & 1 \\ 1 & -1 \end{bmatrix}$，故 $|\det \mathbf{J}_{\mathbf{g}^{-1}}| = |-1| = 1$！
- 于是 $p_{Z, W}(z, w) = p_{X, Y}(w, z - w) \cdot 1$。对 $w$ 积分边缘化，立即得到一般的和密度公式：
  $$p_{X+Y}(z) \;=\; \int_{-\infty}^{+\infty} p_{X, Y}(x, z - x)\,dx$$
- 当 $X, Y$ **相互独立**时，$p_{X, Y}(x, z-x) = p_X(x)p_Y(z-x)$，这就是与 [Ch 28](./ch28_convolution_parseval_fft.md) 完美对接的**概率卷积公式**：
  $$p_{X+Y}(z) \;=\; (p_X * p_Y)(z) \;=\; \int_{-\infty}^{+\infty} p_X(x)\,p_Y(z - x)\,dx$$
  （离散情形完全平行：$P(X+Y=k) = \sum_{j} P(X=j)P(Y=k-j)$！）

##### 宝石 3：比值分布密度公式（推论 34.2）
求 $Z = Y / X$ 的密度（假设 $P(X=0)=0$）。同样用辅助变量法：令 $(Z, W) = (Y/X,\; X)$，则逆变换为 $(X, Y) = (W,\; Z W)$。
- 逆向雅可比矩阵 $\mathbf{J}_{\mathbf{g}^{-1}}(z, w) = \begin{bmatrix} 0 & 1 \\ w & z \end{bmatrix}$，故 $|\det \mathbf{J}_{\mathbf{g}^{-1}}| = |-w| = |w|$（**切记带绝对值，因为 $w=x$ 可正可负！**）；
- 边缘化 $w$ 立得任意连续联合分布的**比值密度公式**：
  $$p_{Y/X}(z) \;=\; \int_{-\infty}^{+\infty} |x|\,p_{X, Y}(x, zx)\,dx$$

---

### 4.4 次序统计量分布（Order Statistics）

设 $X_1, X_2, \dots, X_n$ 为独立同分布（i.i.d.）的绝对连续随机变量，公共 CDF 为 $F(x)$，公共 PDF 为 $p(x)$。将它们在每一次实现后从小到大重新排序：
$$X_{(1)} \;\le\; X_{(2)} \;\le\; \cdots \;\le\; X_{(n)}$$
称 $X_{(k)}$ 为第 $k$ 个**次序统计量（Order Statistic）**——$X_{(1)} = \min_i X_i$ 是最小值，$X_{(n)} = \max_i X_i$ 是最大值，中位数对应 $X_{(\lceil n/2 \rceil)}$。

> **为什么次序统计量在理论分析中极其重要？** 一旦排序，$X_{(1)}, \dots, X_{(n)}$ **不再独立，也不再同分布**！比如知道最小值 $X_{(1)} = 10$，剩下的所有 $X_{(k)}$ 必然全都 $\ge 10$！下面我们精确算清它们的分布律。

#### 定理 34.5（次序统计量的边缘分布与联合分布）
设 $X_1, \dots, X_n \stackrel{\text{i.i.d.}}{\sim} F$（密度为 $p$）。则：
1. **最大值与最小值**：
   $$F_{X_{(n)}}(x) = [F(x)]^n, \qquad p_{X_{(n)}}(x) = n\,[F(x)]^{n-1}p(x)$$
   $$F_{X_{(1)}}(x) = 1 - [1 - F(x)]^n, \qquad p_{X_{(1)}}(x) = n\,[1 - F(x)]^{n-1}p(x)$$
2. **第 $k$ 次序统计量 $X_{(k)}$（$1 \le k \le n$）**：
   $$F_{X_{(k)}}(x) \;=\; \sum_{j=k}^n \binom{n}{j}[F(x)]^j [1 - F(x)]^{n-j}$$
   $$p_{X_{(k)}}(x) \;=\; \frac{n!}{(k-1)!\,(n-k)!}\,[F(x)]^{k-1}\,[1 - F(x)]^{n-k}\,p(x)$$
3. **全部次序统计量的联合密度**：
   $$p_{X_{(1)},\dots,X_{(n)}}(x_1, \dots, x_n) \;=\; n!\,\prod_{i=1}^n p(x_i) \cdot \mathbf{1}_{\{x_1 < x_2 < \cdots < x_n\}}$$
4. **均匀分布的 Beta 宝石推论**：若 $U_1, \dots, U_n \stackrel{\text{i.i.d.}}{\sim} \mathrm{Unif}(0, 1)$，则对每个 $1 \le k \le n$，精确有：
   $$U_{(k)} \;\sim\; \mathrm{Beta}(k,\; n - k + 1), \qquad \mathbb{E}[U_{(k)}] \;=\; \frac{k}{n + 1}$$

**【完整无跳步证明】**：
1. **最值公式**：
   - $\{X_{(n)} \le x\} \iff \{\forall i,\; X_i \le x\}$。由独立同分布立得 $F_{X_{(n)}}(x) = \prod_{i=1}^n P(X_i \le x) = [F(x)]^n$，求导即得 $p_{X_{(n)}}(x) = n[F(x)]^{n-1}p(x)$；
   - $\{X_{(1)} > x\} \iff \{\forall i,\; X_i > x\}$，故 $F_{X_{(1)}}(x) = 1 - P(X_{(1)} > x) = 1 - [1 - F(x)]^n$，求导即得 $p_{X_{(1)}}(x) = n[1-F(x)]^{n-1}p(x)$。
2. **第 $k$ 次序统计量（绝不跳过微积分求导裂项！）**：
   - **第一步（CDF 等价于二项尾和）**：第 $k$ 小的值 $\le x$，当且仅当**至少有 $k$ 个样本**落入 $(-\infty, x]$！记计数随机变量 $N(x) := \sum_{i=1}^n \mathbf{1}_{\{X_i \le x\}}$。因 $X_i$ i.i.d.，每个 $\mathbf{1}_{\{X_i \le x\}}$ 是成功概率为 $F(x)$ 的独立伯努利试验，故 $N(x) \sim \mathrm{Binomial}(n, F(x))$，立得：
     $$F_{X_{(k)}}(x) \;=\; P\big(N(x) \ge k\big) \;=\; \sum_{j=k}^n \binom{n}{j}[F(x)]^j[1 - F(x)]^{n-j}$$
   - **第二步（逐项求导并裂项相消！）**：为简洁记 $u := F(x)$，则 $u' = p(x)$。对 $F_{X_{(k)}}(x)$ 按乘积法则逐项求导（注意 $j=n$ 时 $(1-u)^{n-n}=1$ 导数为 $0$）：
     $$p_{X_{(k)}}(x) \;=\; p(x)\left[\sum_{j=k}^n j\binom{n}{j}u^{j-1}(1-u)^{n-j} \;-\; \sum_{j=k}^{n-1} (n-j)\binom{n}{j}u^j(1-u)^{n-j-1}\right]$$
     现在对第一个和式中的 $j = k$ 项单独拎出，对余下的 $j = k+1, \dots, n$ 做下标平移 $m = j - 1$（于是 $m$ 跑遍 $k, \dots, n-1$），并利用恒等式：
     $$(m+1)\binom{n}{m+1} \;=\; \frac{n!}{m!\,(n-m-1)!} \;=\; (n-m)\binom{n}{m}$$
     代入后，两个和式中所有 $m = k, \dots, n-1$ 的项**一对一对严丝合缝地全部抵消为零**！只剩下最前面孤零零的 $j = k$ 那一项：
     $$p_{X_{(k)}}(x) \;=\; k\binom{n}{k} u^{k-1}(1-u)^{n-k}p(x) \;=\; \frac{n!}{(k-1)!\,(n-k)!}[F(x)]^{k-1}[1-F(x)]^{n-k}p(x)$$
     **直观核对**：这个系数恰好就是把 $n$ 个样本分成“$k-1$ 个严格小于 $x$、$1$ 个刚好落在 $[x, x+dx]$、$n-k$ 个严格大于 $x$”的多项式分配数 $\binom{n}{k-1,\, 1,\, n-k}$！
3. **联合次序密度**：
   - 因 $X_i$ 绝对连续，任意两个样本相等的事件 $\bigcup_{i\neq j}\{X_i = X_j\}$ 概率为 $0$。去掉这个零测对角超平面集后，$\mathbb{R}^n$ 恰好被切成 **$n!$ 个互不相交的对称单形区域** $S_\pi := \{(x_1,\dots,x_n) : x_{\pi(1)} < x_{\pi(2)} < \cdots < x_{\pi(n)}\}$（$\pi$ 遍历 $n$ 元置换群 $S_n$）；
   - 排序映射 $\mathbf{T}: (x_1,\dots,x_n) \mapsto (x_{(1)},\dots,x_{(n)})$ 在每个区域 $S_\pi$ 上恰好是一个线性置换矩阵 $\mathbf{P}_\pi$，它是 $S_\pi$ 到主单形 $S_{\mathrm{id}} = \{y_1 < y_2 < \cdots < y_n\}$ 的双射，且由 Ch 13 知置换矩阵行列式 $|\det \mathbf{P}_\pi| = 1$！
   - 对任意 Borel 集 $B \subseteq S_{\mathrm{id}}$，将 $n!$ 个等价分支相加，并利用联合密度 $\prod_{i=1}^n p(x_i)$ 关于下标置换的完全对称性：
     $$P\big((X_{(1)},\dots,X_{(n)}) \in B\big) \;=\; \sum_{\pi \in S_n} \int_{\mathbf{P}_\pi^{-1}(B)} \prod_{i=1}^n p(x_i)\,d\mathbf{x} \;=\; n! \int_B \prod_{i=1}^n p(y_i)\,d\mathbf{y}$$
   - 立得联合密度 $p_{X_{(1)},\dots,X_{(n)}}(y_1,\dots,y_n) = n!\prod_{i=1}^n p(y_i)\cdot\mathbf{1}_{\{y_1<\cdots<y_n\}}$！
4. **均匀分布推论**：将 $F(x) = x, \; p(x) = 1$（$x \in (0, 1)$）代入第 2 条公式，对照 Ch 09 Beta 函数 $B(k, n-k+1) = \frac{\Gamma(k)\Gamma(n-k+1)}{\Gamma(n+1)} = \frac{(k-1)!(n-k)!}{n!}$：
   $$p_{U_{(k)}}(x) \;=\; \frac{1}{B(k,\; n-k+1)}\,x^{k-1}(1-x)^{(n-k+1)-1}, \qquad x \in (0, 1)$$
   这正是 $\mathrm{Beta}(k, n-k+1)$！其期望为 $\int_0^1 x\,p_{U_{(k)}}(x)\,dx = \frac{B(k+1, n-k+1)}{B(k, n-k+1)} = \frac{k}{n+1}$——$n$ 个均匀随机点在平均意义下把 $[0,1]$ 等分成了 $n+1$ 段！$\blacksquare$

---

### 4.5 条件期望的现代双重视角：Radon-Nikodym 与 $L^2$ 希尔伯特空间投影

现在迎来本章最璀璨的数学明珠——彻底建立现代概率论中**条件期望（Conditional Expectation）**的严格大厦！

#### 为什么必须告别“除以 $P(Y=y)$”？—— Borel-Kolmogorov 悖论的警钟
也许你会想：刚才 4.2 节不是用“极窄竖条极限”成功定义出条件密度 $p_{Y\mid X}(y\mid x) = \frac{p_{X,Y}(x,y)}{p_X(x)}$ 了吗？那干嘛还要大动干戈引入 $\sigma$-代数和 Radon-Nikodym？

因为**“逼近一个零概率事件”的方式并不唯一，不同逼近方式可以逼出完全不同的条件分布**！最著名的反例叫 **Borel-Kolmogorov 悖论**：假设一个点均匀分布在地球表面（二维球面 $S^2$），问“已知该点落在一个大圆上时，它沿大圆的分布是否均匀？”。
- 如果把这个大圆当成**赤道**，用两条平行纬线夹逼它（等宽赤道带），极限条件分布沿大圆是**均匀分布**；
- 如果把同一个大圆当成**本初子午线**，用两条经线夹逼它（两极窄、赤道宽的橘子瓣），极限条件分布却是密度正比于 $\cos\phi$ 的**非均匀分布**！

同一个零概率集合，仅仅换了坐标系来“取极限”，答案就彻底分裂！这雄辩地证明：**绝不能孤立地对单个零概率事件 $\{Y=y\}$ 定义条件概率/期望；必须把所有可能观测值打包成一个完整的子 $\sigma$-代数 $\mathcal{G} = \sigma(Y)$，整体定义条件期望！**

#### 定义 34.3（Kolmogorov 条件期望公理化定义）
设 $(\Omega, \mathcal{F}, P)$ 为概率空间，$X \in L^1(\Omega, \mathcal{F}, P)$（即 $\mathbb{E}[|X|] < \infty$），$\mathcal{G} \subseteq \mathcal{F}$ 是一个子 $\sigma$-代数（代表“已知信息集合”）。
若随机变量 $Z: \Omega \to \mathbb{R}$ 同时满足以下两条铁律：
1. **（信息可见性）** $Z$ 是 **$\mathcal{G}$-可测**的，且 $Z \in L^1(\Omega, \mathcal{G}, P)$；
2. **（局部平均守恒 / 部分积分相等）** 对**任意**可观测事件 $G \in \mathcal{G}$，都有：
   $$\int_G Z\,dP \;=\; \int_G X\,dP \qquad \Big(\text{等价写法：}\mathbb{E}[Z\,\mathbf{1}_G] \;=\; \mathbb{E}[X\,\mathbf{1}_G]\Big)$$
则称 $Z$ 为 $X$ 关于子 $\sigma$-代数 $\mathcal{G}$ 的**条件期望（Conditional Expectation）**，记作 $Z = \mathbb{E}[X \mid \mathcal{G}]$。
- 当 $\mathcal{G} = \sigma(Y)$（由随机变量或随机向量 $Y$ 生成的 $\sigma$-代数）时，简记为 $\mathbb{E}[X \mid Y] := \mathbb{E}[X \mid \sigma(Y)]$。

> **💡 论文符号对照（Doob-Dynkin 引理）**：
> 概率论中一个标准引理（Doob-Dynkin Lemma）指出：一个随机变量 $Z$ 是 $\sigma(Y)$-可测的，当且仅当存在某个 Borel 可测函数 $g$ 使得 $Z = g(Y)$！
> 因此，$\mathbb{E}[X \mid Y]$ **本质上是随机变量 $Y$ 的一个确定性可测函数 $g(Y)$**（从而它本身依然是一个**随机变量**！），而 $\mathbb{E}[X \mid Y = y]$ 则是把这个确定性函数在具体数值 $y$ 处求值得到的**实数 $g(y)$**！

#### 定理 34.6（条件期望的存在性与几乎必然唯一性——Ch 33 Radon-Nikodym 的辉煌应用）
对任意 $X \in L^1(\Omega, \mathcal{F}, P)$ 与任意子 $\sigma$-代数 $\mathcal{G} \subseteq \mathcal{F}$，条件期望 $\mathbb{E}[X \mid \mathcal{G}]$ **必然存在**，且在**几乎必然（$P$-a.s.）意义下唯一**（即若 $Z_1, Z_2$ 都满足定义 34.3，则 $P(Z_1 = Z_2) = 1$）。

**【完整无跳步证明】**：
- **第一步（证明 a.s. 唯一性）**：设 $Z_1, Z_2$ 皆满足定义 34.3。考虑事件 $G_+ := \{Z_1 > Z_2\}$。
  - 因为 $Z_1, Z_2$ 都是 $\mathcal{G}$-可测函数，故 $Z_1 - Z_2$ 也是 $\mathcal{G}$-可测函数，从而 $G_+ = (Z_1 - Z_2)^{-1}((0, \infty)) \in \mathcal{G}$！
  - 把 $G_+$ 代入局部平均守恒条件：$\int_{G_+} (Z_1 - Z_2)\,dP = \int_{G_+} X\,dP - \int_{G_+} X\,dP = 0$。
  - 但被积函数 $(Z_1 - Z_2)\mathbf{1}_{G_+}$ 严格非负，且在 $G_+$ 上严格大于 $0$。由 Ch 33 非负积分归零性质立得 $P(G_+) = 0$！
  - 对称地，令 $G_- := \{Z_2 > Z_1\} \in \mathcal{G}$，同理得 $P(G_-) = 0$。于是 $P(Z_1 \neq Z_2) = P(G_+ \cup G_-) = 0$，即 $Z_1 = Z_2$ a.s.！
- **第二步（证明存在性——先非负后一般）**：
  - **情形 1（$X \ge 0$）**：在更小的可测空间 $(\Omega, \mathcal{G})$ 上定义集合函数：
    $$\nu(G) \;:=\; \int_G X\,dP, \qquad \forall G \in \mathcal{G}$$
    检验 $\nu$ 的三条性质：(i) $\nu(\emptyset) = 0$ 且 $\nu(G) \ge 0$；(ii) 对互不相交的 $G_1, G_2, \dots \in \mathcal{G}$，由 Ch 33 MCT（对非负级数 $\sum X\mathbf{1}_{G_n}$）立得 $\nu(\bigsqcup G_n) = \sum \nu(G_n)$，故 $\nu$ 是 $(\Omega, \mathcal{G})$ 上的测度；(iii) $\nu(\Omega) = \mathbb{E}[X] < \infty$，故 $\nu$ 是**有限测度**！
    再把原概率测度 $P$ 限制在 $\mathcal{G}$ 上记为 $P|_{\mathcal{G}}$。对任意 $G \in \mathcal{G}$，若 $P|_{\mathcal{G}}(G) = 0$，则由零测集上积分为 $0$ 必有 $\nu(G) = \int_G X\,dP = 0$，即**绝对连续 $\nu \ll P|_{\mathcal{G}}$**！
    直接调用 **Ch 33 定理 33.8（Radon-Nikodym 定理）**：存在非负 $\mathcal{G}$-可测函数 $Z := \frac{d\nu}{dP|_{\mathcal{G}}} \in L^1(\Omega, \mathcal{G}, P)$，使得对一切 $G \in \mathcal{G}$：
    $$\int_G Z\,dP \;=\; \int_G Z\,dP|_{\mathcal{G}} \;=\; \nu(G) \;=\; \int_G X\,dP$$
    完美满足定义 34.3！
  - **情形 2（一般 $X \in L^1$）**：拆分正负部 $X = X^+ - X^-$（$X^\pm \ge 0$ 且 $X^\pm \in L^1$）。由情形 1 分别构造 $Z^+ = \mathbb{E}[X^+\mid\mathcal{G}]$ 与 $Z^- = \mathbb{E}[X^-\mid\mathcal{G}]$，令 $Z := Z^+ - Z^-$。它仍是 $\mathcal{G}$-可测 $L^1$ 函数，且由积分线性性，对一切 $G \in \mathcal{G}$ 有 $\int_G Z\,dP = \int_G X^+\,dP - \int_G X^-\,dP = \int_G X\,dP$！存在性证毕！$\blacksquare$

#### 校验：抽象定义如何瞬间退化回熟悉的初等公式？
1. **离散划分情形**：设 $\Omega = \bigsqcup_{k=1}^m B_k$（$P(B_k) > 0$），$\mathcal{G} = \sigma(B_1, \dots, B_m)$。猜测分片常函数 $Z(\omega) := \sum_{k=1}^m \frac{\mathbb{E}[X\mathbf{1}_{B_k}]}{P(B_k)}\,\mathbf{1}_{B_k}(\omega)$。显然 $Z$ 是 $\mathcal{G}$-可测的；且对每个原子块 $B_j$ 检验局部积分：
   $$\int_{B_j} Z\,dP \;=\; \frac{\mathbb{E}[X\mathbf{1}_{B_j}]}{P(B_j)} \cdot P(B_j) \;=\; \int_{B_j} X\,dP$$
   因 $\mathcal{G}$ 中每个事件都是若干 $B_j$ 的互斥并，故局部平均守恒对一切 $G \in \mathcal{G}$ 成立！由唯一性，这就是 $\mathbb{E}[X\mid\mathcal{G}]$——在每块 $B_j$ 上恰好就是初等条件期望 $\mathbb{E}[X\mid B_j]$！
2. **连续联合密度情形**：设 $(X, Y)$ 有联合密度 $p_{X,Y}(x, y)$ 且 $\mathbb{E}[|X|] < \infty$。定义函数 $g(y) := \int_{-\infty}^\infty x\,p_{X\mid Y}(x\mid y)\,dx$（在 $p_Y(y) > 0$ 处，其余置 $0$），令 $Z := g(Y)$。
   - 显然 $Z = g(Y)$ 是 $\sigma(Y)$-可测的；
   - 任取 $G \in \sigma(Y)$，它必形如 $G = \{Y \in B\}$（$B \in \mathcal{B}(\mathbb{R})$）。检验局部积分（借助 Ch 21 Fubini 定理）：
     $$\int_{\{Y \in B\}} g(Y)\,dP \;=\; \int_B g(y)\,p_Y(y)\,dy \;=\; \int_B \left(\int_{-\infty}^\infty x\,\frac{p_{X,Y}(x,y)}{p_Y(y)}\,dx\right) p_Y(y)\,dy \;=\; \iint_{\mathbb{R} \times B} x\,p_{X,Y}(x, y)\,dx\,dy \;=\; \int_{\{Y \in B\}} X\,dP$$
   - 由唯一性，立得 $\mathbb{E}[X\mid Y] = g(Y)$ a.s.！新旧体系 100% 严丝合缝！

---

#### 定理 34.7（条件期望的几何本质——希尔伯特空间 $L^2$ 唯一正交投影定理）
设 $X \in L^2(\Omega, \mathcal{F}, P)$（即二阶矩有限 $\mathbb{E}[X^2] < \infty$），$\mathcal{G} \subseteq \mathcal{F}$ 为子 $\sigma$-代数。
把 $\mathcal{H} := L^2(\Omega, \mathcal{F}, P)$ 视作实希尔伯特空间（内积 $\langle U, V\rangle := \mathbb{E}[UV]$，范数 $\|U\|_2 := \sqrt{\mathbb{E}[U^2]}$），令 $M := L^2(\Omega, \mathcal{G}, P)$ 为全体 $\mathcal{G}$-可测平方可积随机变量组成的子空间。则：
1. $M$ 是希尔伯特空间 $\mathcal{H}$ 的**闭线性子空间**；
2. 条件期望 $Z^* := \mathbb{E}[X \mid \mathcal{G}]$ 恰好等于 **$X$ 在 $M$ 上的唯一正交投影 $P_M(X)$**！等价地，以下三条刻画完全等价：
   - **(a)（全局最佳均方逼近）**：$Z^* = \arg\min_{W \in M} \mathbb{E}\big[(X - W)^2\big]$，即对任意 $W \in L^2(\Omega, \mathcal{G}, P)$ 均有：
     $$\mathbb{E}\big[(X - W)^2\big] \;=\; \mathbb{E}\big[(X - Z^*)^2\big] \;+\; \mathbb{E}\big[(Z^* - W)^2\big] \;\ge\; \mathbb{E}\big[(X - Z^*)^2\big]$$
     且等号成立 $\iff W = Z^*$ a.s.；
   - **(b)（残差正交性）**：预测残差 $(X - Z^*) \perp M$，即对一切 $W \in L^2(\Omega, \mathcal{G}, P)$ 均有：
     $$\mathbb{E}\big[(X - Z^*)\,W\big] \;=\; 0$$
   - **(c)（条件期望定义）**：$Z^* \in M$ 且对一切 $G \in \mathcal{G}$ 有 $\mathbb{E}[(X - Z^*)\mathbf{1}_G] = 0$。

**【完整无跳步证明】**：
1. **证明 $M$ 是闭子空间**：因为 $(\Omega, \mathcal{G}, P|_{\mathcal{G}})$ 本身就是一个完整的概率空间，由 Riesz-Fischer 定理（Ch 30–33），$L^2(\Omega, \mathcal{G}, P|_{\mathcal{G}})$ 是**完备的**！而在 Ch 30 中我们已严证：完备度量空间中的完备子空间必然是**闭子空间**！因此 $M$ 是 $\mathcal{H}$ 中的闭线性子空间！
2. **调用 Ch 31 希尔伯特空间正交投影定理**：由于 $M$ 是闭子空间，由 **Ch 31 定理 31.2（闭子空间正交投影定理）**，存在**唯一**元素 $Z^* \in M$ 使 $\|X - Z^*\|_2 = \min_{W \in M}\|X - W\|_2$，且它等价于正交条件：
   $$\forall W \in M, \qquad \langle X - Z^*,\; W\rangle \;=\; \mathbb{E}\big[(X - Z^*)W\big] \;=\; 0 \tag{b}$$
   此时对任意 $W \in M$，因 $Z^* - W \in M$，故 $(X - Z^*) \perp (Z^* - W)$，直接由希尔伯特空间勾股定理（Ch 14/31）：
   $$\mathbb{E}\big[(X - W)^2\big] \;=\; \|(X - Z^*) + (Z^* - W)\|_2^2 \;=\; \|X - Z^*\|_2^2 + \|Z^* - W\|_2^2 \;=\; \mathbb{E}\big[(X - Z^*)^2\big] + \mathbb{E}\big[(Z^* - W)^2\big]$$
   这就一步证明了 $(a) \iff (b)$ 及等号取等充要条件！
3. **证明 $(b) \iff (c)$（正交投影就是条件期望！）**：
   - **$(b) \implies (c)$**：对任意 $G \in \mathcal{G}$，指示函数 $W = \mathbf{1}_G$ 显然属于 $M = L^2(\Omega, \mathcal{G}, P)$（因为 $\mathbb{E}[\mathbf{1}_G^2] = P(G) \le 1 < \infty$）。代入 (b) 立得 $\mathbb{E}[(X - Z^*)\mathbf{1}_G] = 0$，即 $\int_G Z^*\,dP = \int_G X\,dP$！又因为 $Z^* \in L^2(\mathcal{G}) \subseteq L^1(\mathcal{G})$（由 Cauchy-Schwarz，$\mathbb{E}[|Z^*|] \le \sqrt{\mathbb{E}[(Z^*)^2]} < \infty$），故 $Z^*$ 完美符合定义 34.3，即 $Z^* = \mathbb{E}[X \mid \mathcal{G}]$ a.s.！
   - **$(c) \implies (b)$**：假设 $Z^* \in M$ 满足 $\mathbb{E}[(X - Z^*)\mathbf{1}_G] = 0$ 对一切 $G \in \mathcal{G}$ 成立。
     - 由线性性，上式对一切 $\mathcal{G}$-可测**简单函数** $W = \sum_{k=1}^m c_k\mathbf{1}_{G_k}$ 成立；
     - 对任意非负 $W \in L^2(\mathcal{G})$，取 Ch 33 二进简单逼近列 $0 \le s_n \uparrow W$，则 $|(X - Z^*)s_n| \le |X - Z^*|\,W \in L^1$（因为 $X-Z^*, W \in L^2$，由 Cauchy-Schwarz 乘积必在 $L^1$！）。由 **Ch 33 DCT** 取极限得 $\mathbb{E}[(X-Z^*)W] = \lim_{n\to\infty}\mathbb{E}[(X-Z^*)s_n] = 0$；
     - 对一般 $W = W^+ - W^- \in L^2(\mathcal{G})$ 拆分正负部，线性相减立得 $\mathbb{E}[(X - Z^*)W] = 0$！$\blacksquare$

> **历史与审美惊叹**：其实 **von Neumann（1940）** 正是反过来利用这里的 $L^2$ 正交投影来先在 $L^2$ 里构造条件期望，再通过截断极限延拓到 $L^1$——这与他在 Ch 33 用 Riesz 表示定理证明 Radon-Nikodym 定理同出一脉！概率论、测度论与希尔伯特空间泛函分析在此实现了大一统！

---

### 4.6 条件期望的七大核心运算律、塔性质与全方差公式

下面我们在全章最核心的“微积分法则表”中，零跳步证明现代论文中每天都要使用的条件期望运算律！所有等式/不等式均在 **$P$-a.s.** 意义下成立。

#### 定理 34.8（条件期望的七大黄金法则）
设 $X, Y \in L^1(\Omega, \mathcal{F}, P)$，$\mathcal{H} \subseteq \mathcal{G} \subseteq \mathcal{F}$ 为嵌套子 $\sigma$-代数，$a, b \in \mathbb{R}$。则：
1. **线性性**：$\mathbb{E}[aX + bY \mid \mathcal{G}] = a\mathbb{E}[X\mid\mathcal{G}] + b\mathbb{E}[Y\mid\mathcal{G}]$；
2. **保序性与三角不等式**：若 $X \le Y$ a.s.，则 $\mathbb{E}[X\mid\mathcal{G}] \le \mathbb{E}[Y\mid\mathcal{G}]$；特别地，$\big|\mathbb{E}[X\mid\mathcal{G}]\big| \le \mathbb{E}[|X|\mid\mathcal{G}]$；
3. **已知信息提出来（Taking Out What Is Known）**：若 $W$ 为 $\mathcal{G}$-可测且 $WX \in L^1$，则：
   $$\mathbb{E}[WX \mid \mathcal{G}] \;=\; W\,\mathbb{E}[X \mid \mathcal{G}]$$
   特例（令 $X \equiv 1$）：若 $W \in L^1(\mathcal{G})$，则 $\mathbb{E}[W \mid \mathcal{G}] = W$；
4. **独立信息直接扔掉**：若 $X$ 与 $\mathcal{G}$ 独立（即 $\sigma(X)$ 与 $\mathcal{G}$ 中任意两事件独立），则：
   $$\mathbb{E}[X \mid \mathcal{G}] \;=\; \mathbb{E}[X]$$
5. **重期望公式 / 塔性质（Tower Property / Law of Iterated Expectations）**：对嵌套信息 $\mathcal{H} \subseteq \mathcal{G} \subseteq \mathcal{F}$（$\mathcal{H}$ 更粗糙，$\mathcal{G}$ 更精细），粗的永远“吃掉”细的：
   $$\mathbb{E}\big[\mathbb{E}[X \mid \mathcal{G}] \mid \mathcal{H}\big] \;=\; \mathbb{E}[X \mid \mathcal{H}] \;=\; \mathbb{E}\big[\mathbb{E}[X \mid \mathcal{H}] \mid \mathcal{G}\big]$$
   特别地，取最粗糙的平凡 $\sigma$-代数 $\mathcal{H} = \{\emptyset, \Omega\}$（无任何信息），立得**全期望公式**：
   $$\mathbb{E}\big[\mathbb{E}[X \mid \mathcal{G}]\big] \;=\; \mathbb{E}[X]$$
6. **条件 Jensen 不等式**：若 $\varphi: \mathbb{R} \to \mathbb{R}$ 为凸函数且 $X, \varphi(X) \in L^1$，则：
   $$\varphi\big(\mathbb{E}[X \mid \mathcal{G}]\big) \;\le\; \mathbb{E}\big[\varphi(X) \mid \mathcal{G}\big]$$
7. **全方差公式（Law of Total Variance / Eve's Law）与全协方差公式**：
   定义条件方差 $\mathrm{Var}(X\mid\mathcal{G}) := \mathbb{E}\big[(X - \mathbb{E}[X\mid\mathcal{G}])^2 \mid \mathcal{G}\big] = \mathbb{E}[X^2\mid\mathcal{G}] - (\mathbb{E}[X\mid\mathcal{G}])^2$。若 $X, Z \in L^2$，则：
   $$\mathrm{Var}(X) \;=\; \underbrace{\mathbb{E}\big[\mathrm{Var}(X \mid \mathcal{G})\big]}_{\text{组内未解释平均方差}} \;+\; \underbrace{\mathrm{Var}\big(\mathbb{E}[X \mid \mathcal{G}]\big)}_{\text{组间可解释方差}}$$
   $$\mathrm{Cov}(X, Z) \;=\; \mathbb{E}\big[\mathrm{Cov}(X, Z \mid \mathcal{G})\big] \;+\; \mathrm{Cov}\big(\mathbb{E}[X \mid \mathcal{G}],\; \mathbb{E}[Z \mid \mathcal{G}]\big)$$

**【完整无跳步证明（全部严格从定义 34.3 出发，核心技巧就是“检验两条件 + 唯一性”！）】**：
1. **线性性**：记 $Z := a\mathbb{E}[X\mid\mathcal{G}] + b\mathbb{E}[Y\mid\mathcal{G}]$。显然 $Z$ 是 $\mathcal{G}$-可测且 $L^1$。对任意 $G \in \mathcal{G}$，由积分线性性与定义 34.3：
   $$\int_G Z\,dP = a\int_G \mathbb{E}[X\mid\mathcal{G}]\,dP + b\int_G \mathbb{E}[Y\mid\mathcal{G}]\,dP = a\int_G X\,dP + b\int_G Y\,dP = \int_G (aX+bY)\,dP$$
   由 a.s. 唯一性即证！
2. **保序性**：由线性性只需证 $X \ge 0 \implies Z := \mathbb{E}[X\mid\mathcal{G}] \ge 0$ a.s.。令 $G := \{Z < 0\} \in \mathcal{G}$。则 $0 \le \int_G X\,dP = \int_G Z\,dP \le 0$，故 $\int_G (-Z)\,dP = 0$。因 $-Z > 0$ 在 $G$ 上严格为正，必有 $P(G) = 0$！又因 $-|X| \le X \le |X|$，立得 $-\mathbb{E}[|X|\mid\mathcal{G}] \le \mathbb{E}[X\mid\mathcal{G}] \le \mathbb{E}[|X|\mid\mathcal{G}]$，即 $|\mathbb{E}[X\mid\mathcal{G}]| \le \mathbb{E}[|X|\mid\mathcal{G}]$。
3. **已知信息提出来（经典四步机严证）**：
   只需检验 $W\mathbb{E}[X\mid\mathcal{G}]$（显然 $\mathcal{G}$-可测）对一切 $G \in \mathcal{G}$ 满足 $\int_G W\mathbb{E}[X\mid\mathcal{G}]\,dP = \int_G WX\,dP$。先假设 $X \ge 0$（一般 $X$ 拆正负部 $X^+-X^-$ 线性相减即得）：
   - **Step 1（$W = \mathbf{1}_H,\; H \in \mathcal{G}$）**：因 $G \cap H \in \mathcal{G}$，直接套定义 34.3：
     $$\int_G \mathbf{1}_H\,\mathbb{E}[X\mid\mathcal{G}]\,dP = \int_{G\cap H}\mathbb{E}[X\mid\mathcal{G}]\,dP = \int_{G\cap H} X\,dP = \int_G \mathbf{1}_H X\,dP$$
   - **Step 2（非负 $\mathcal{G}$-可测简单函数 $W = \sum c_k\mathbf{1}_{H_k}$）**：由 Step 1 有限线性叠加即得；
   - **Step 3（一般非负 $\mathcal{G}$-可测 $W \ge 0$）**：取 Ch 33 二进 $\mathcal{G}$-可测简单逼近列 $0 \le s_n \uparrow W$。因 $X \ge 0$ 且由法则 2 知 $\mathbb{E}[X\mid\mathcal{G}] \ge 0$，两边被积列分别单调递增趋于 $W\mathbb{E}[X\mid\mathcal{G}]\mathbf{1}_G$ 与 $WX\mathbf{1}_G$。直接调用 **Ch 33 MCT** 两侧同时取极限：
     $$\int_G W\mathbb{E}[X\mid\mathcal{G}]\,dP = \lim_{n\to\infty}\int_G s_n\mathbb{E}[X\mid\mathcal{G}]\,dP = \lim_{n\to\infty}\int_G s_n X\,dP = \int_G WX\,dP$$
     （顺手取 $G=\Omega$ 还证明了 $W\mathbb{E}[X\mid\mathcal{G}] \in L^1$，因为 $\mathbb{E}[WX] < \infty$！）
   - **Step 4（一般 $\mathcal{G}$-可测 $W = W^+ - W^-$）**：因为 $|W|X \in L^1$，故 $W^+X, W^-X \in L^1$，分别套用 Step 3 再相减即完证！
4. **独立信息扔掉**：常数函数 $c := \mathbb{E}[X]$ 对任何 $\sigma$-代数都是可测的！对任意 $G \in \mathcal{G}$，因 $X$ 与 $\mathbf{1}_G$ 独立，利用期望乘积律：
   $$\int_G c\,dP \;=\; \mathbb{E}[X]\cdot P(G) \;=\; \mathbb{E}[X]\cdot\mathbb{E}[\mathbf{1}_G] \;=\; \mathbb{E}[X\mathbf{1}_G] \;=\; \int_G X\,dP$$
   由 a.s. 唯一性立得 $\mathbb{E}[X\mid\mathcal{G}] = \mathbb{E}[X]$！
5. **塔性质（3 行优雅秒证！）**：
   - **第一等式**：令 $Z := \mathbb{E}[X\mid\mathcal{H}]$。显然 $Z$ 是 $\mathcal{H}$-可测的；我们要验证它也是 $\mathbb{E}[X\mid\mathcal{G}]$ 关于 $\mathcal{H}$ 的条件期望。任取 $H \in \mathcal{H}$：**关键一步——因为 $\mathcal{H} \subseteq \mathcal{G}$，所以 $H$ 自动也是 $\mathcal{G}$ 里的成员（$H \in \mathcal{G}$）！** 于是连续两次调用定义 34.3：
     $$\int_H \mathbb{E}[X\mid\mathcal{G}]\,dP \;\xlongequal{H \in \mathcal{G}}\; \int_H X\,dP \;\xlongequal{H \in \mathcal{H}}\; \int_H \mathbb{E}[X\mid\mathcal{H}]\,dP$$
     由 a.s. 唯一性立得 $\mathbb{E}\big[\mathbb{E}[X\mid\mathcal{G}]\mid\mathcal{H}\big] = \mathbb{E}[X\mid\mathcal{H}]$！
   - **第二等式**：因为 $\mathbb{E}[X\mid\mathcal{H}]$ 是 $\mathcal{H}$-可测的，而 $\mathcal{H} \subseteq \mathcal{G}$，故它自动也是 $\mathcal{G}$-可测的！直接套法则 3 特例即得 $\mathbb{E}\big[\mathbb{E}[X\mid\mathcal{H}]\mid\mathcal{G}\big] = \mathbb{E}[X\mid\mathcal{H}]$！
   - **特例**：取 $\mathcal{H} = \{\emptyset, \Omega\}$，任何 $\mathcal{H}$-可测函数必为常数，且在 $\Omega$ 上积分相等即得该常数必为 $\mathbb{E}[X]$，故 $\mathbb{E}[\mathbb{E}[X\mid\mathcal{G}]] = \mathbb{E}[X]$！
6. **条件 Jensen 不等式**：由凸分析基本定理（Ch 07 一元凸性：任意凸函数等于其全体有理系数支撑仿射直线的逐点上确界），存在可数族实数对 $\{(a_n, b_n)\}_{n=1}^\infty$ 使得对一切 $x \in \mathbb{R}$ 有 $\varphi(x) = \sup_{n \ge 1}(a_n x + b_n)$。
   - 对每个固定的 $n$，有 $a_n X + b_n \le \varphi(X)$。套用法则 1（线性）与法则 2（保序）：
     $$a_n\,\mathbb{E}[X\mid\mathcal{G}] + b_n \;=\; \mathbb{E}[a_n X + b_n \mid \mathcal{G}] \;\le\; \mathbb{E}[\varphi(X) \mid \mathcal{G}] \qquad \text{a.s.}$$
   - 因为指标 $n$ 是**可数集**，可数个零测例外集的并仍是零测集！故在概率为 $1$ 的事件上，对所有 $n$ 同时成立上述不等式，对左端取 $\sup_{n \ge 1}$ 立得：
     $$\varphi\big(\mathbb{E}[X\mid\mathcal{G}]\big) \;=\; \sup_{n \ge 1}\big(a_n\,\mathbb{E}[X\mid\mathcal{G}] + b_n\big) \;\le\; \mathbb{E}\big[\varphi(X)\mid\mathcal{G}\big] \qquad \text{a.s.}$$
7. **全方差公式（双路严证！）**：
   - **证法 A（希尔伯特空间勾股定理——仅需 3 行！）**：记 $\mu := \mathbb{E}[X]$，$Z := \mathbb{E}[X\mid\mathcal{G}]$。作向量恒等拆解：
     $$X - \mu \;=\; \underbrace{(X - Z)}_{\perp\, L^2(\mathcal{G})} \;+\; \underbrace{(Z - \mu)}_{\in\, L^2(\mathcal{G})}$$
     因为 $Z - \mu \in L^2(\mathcal{G})$，由定理 34.7 的正交性知 $\langle X - Z,\; Z - \mu\rangle = 0$！套用勾股定理：
     $$\mathrm{Var}(X) \;=\; \|X - \mu\|_2^2 \;=\; \|X - Z\|_2^2 + \|Z - \mu\|_2^2 \;=\; \mathbb{E}\big[(X - \mathbb{E}[X\mid\mathcal{G}])^2\big] + \mathrm{Var}\big(\mathbb{E}[X\mid\mathcal{G}]\big)$$
     再对第一项内部套用塔性质：$\mathbb{E}\big[(X - Z)^2\big] = \mathbb{E}\Big[\mathbb{E}\big[(X - Z)^2\mid\mathcal{G}\big]\Big] = \mathbb{E}[\mathrm{Var}(X\mid\mathcal{G})]$！完毕！
   - **证法 B（代数展开 + 塔性质，同时推全协方差）**：对任意 $X, Z \in L^2$，展开条件协方差定义 $\mathrm{Cov}(X, Z\mid\mathcal{G}) := \mathbb{E}\big[(X-\mathbb{E}[X\mid\mathcal{G}])(Z-\mathbb{E}[Z\mid\mathcal{G}])\mid\mathcal{G}\big] = \mathbb{E}[XZ\mid\mathcal{G}] - \mathbb{E}[X\mid\mathcal{G}]\mathbb{E}[Z\mid\mathcal{G}]$（用到法则 1 & 3）。两侧取期望并调用塔性质 $\mathbb{E}[\mathbb{E}[XZ\mid\mathcal{G}]] = \mathbb{E}[XZ]$：
     $$\mathbb{E}[\mathrm{Cov}(X, Z\mid\mathcal{G})] \;=\; \mathbb{E}[XZ] - \mathbb{E}\big[\mathbb{E}[X\mid\mathcal{G}]\mathbb{E}[Z\mid\mathcal{G}]\big]$$
     而由塔性质，$\mathbb{E}[\mathbb{E}[X\mid\mathcal{G}]] = \mathbb{E}[X]$ 与 $\mathbb{E}[\mathbb{E}[Z\mid\mathcal{G}]] = \mathbb{E}[Z]$，故：
     $$\mathrm{Cov}\big(\mathbb{E}[X\mid\mathcal{G}],\; \mathbb{E}[Z\mid\mathcal{G}]\big) \;=\; \mathbb{E}\big[\mathbb{E}[X\mid\mathcal{G}]\mathbb{E}[Z\mid\mathcal{G}]\big] - \mathbb{E}[X]\mathbb{E}[Z]$$
     两式相加，中间交叉项精准抵消，恰好等于 $\mathbb{E}[XZ] - \mathbb{E}[X]\mathbb{E}[Z] = \mathrm{Cov}(X, Z)$！令 $Z = X$ 即得全方差公式！$\blacksquare$

---

## 五、经典手算例题精讲（Worked Examples）

### 例题 34.1（二维雅可比变换与 Gamma-Beta 独立性奇迹）
设随机变量 $X \sim \mathrm{Gamma}(\alpha, \lambda)$ 与 $Y \sim \mathrm{Gamma}(\beta, \lambda)$ 相互独立（$\alpha, \beta, \lambda > 0$），即密度分别为：
$$p_X(x) = \frac{\lambda^\alpha}{\Gamma(\alpha)}x^{\alpha-1}e^{-\lambda x}\mathbf{1}_{\{x>0\}}, \qquad p_Y(y) = \frac{\lambda^\beta}{\Gamma(\beta)}y^{\beta-1}e^{-\lambda y}\mathbf{1}_{\{y>0\}}$$
定义非线性变换 $U := X + Y$（总和）与 $V := \dfrac{X}{X + Y}$（占比）。
**求**：$(U, V)$ 的联合概率密度，并证明 $U \sim \mathrm{Gamma}(\alpha+\beta, \lambda)$、$V \sim \mathrm{Beta}(\alpha, \beta)$，且**总和 $U$ 与占比 $V$ 竟然严格相互独立！**

**【完整无跳步解答】**：
1. **确定定义域、像域与逆变换**：
   - 原开集支撑为第一象限 $U_{\text{dom}} = \{(x,y) : x > 0, y > 0\}$；
   - 由 $x > 0, y > 0$ 知 $u = x + y \in (0, \infty)$ 且 $v = \frac{x}{x+y} \in (0, 1)$，像域为开半带 $V_{\text{img}} = (0, \infty) \times (0, 1)$；
   - 解出逆变换 $\mathbf{g}^{-1}(u, v)$：由 $x = u v$ 代入 $u = x + y$ 得 $y = u - uv = u(1 - v)$。显然 $\mathbf{g}$ 与 $\mathbf{g}^{-1}$ 皆为 $C^\infty$ 映射，构成严格双射！
2. **计算逆向雅可比行列式**：
   $$\mathbf{J}_{\mathbf{g}^{-1}}(u, v) \;=\; \begin{bmatrix} \frac{\partial x}{\partial u} & \frac{\partial x}{\partial v} \\[4pt] \frac{\partial y}{\partial u} & \frac{\partial y}{\partial v} \end{bmatrix} \;=\; \begin{bmatrix} v & u \\ 1 - v & -u \end{bmatrix}$$
   $$\det \mathbf{J}_{\mathbf{g}^{-1}}(u, v) \;=\; -uv - u(1 - v) \;=\; -u \quad\implies\quad \left|\det \mathbf{J}_{\mathbf{g}^{-1}}(u, v)\right| \;=\; u \qquad (u > 0)$$
3. **套用定理 34.4 并拆分因子**：因 $X, Y$ 独立，$p_{X,Y}(x,y) = p_X(x)p_Y(y)$。对任意 $(u, v) \in (0, \infty) \times (0, 1)$：
   $$\begin{aligned}
   p_{U, V}(u, v) &\;=\; p_X(uv)\,p_Y\big(u(1-v)\big)\cdot u \\
   &\;=\; \frac{\lambda^\alpha}{\Gamma(\alpha)}(uv)^{\alpha-1}e^{-\lambda uv} \cdot \frac{\lambda^\beta}{\Gamma(\beta)}u^{\beta-1}(1-v)^{\beta-1}e^{-\lambda u(1-v)} \cdot u \\
   &\;=\; \frac{\lambda^{\alpha+\beta}}{\Gamma(\alpha)\Gamma(\beta)}\,u^{(\alpha-1)+(\beta-1)+1}\,e^{-\lambda u(v + 1 - v)}\,v^{\alpha-1}(1-v)^{\beta-1}
   \end{aligned}$$
   分子分母同乘并同除 $\Gamma(\alpha + \beta)$，并把支撑集 $\mathbf{1}_{\{u>0,\; 0<v<1\}} = \mathbf{1}_{\{u>0\}}\cdot\mathbf{1}_{\{0<v<1\}}$（**完美矩形！**）拆开：
   $$p_{U, V}(u, v) \;=\; \underbrace{\left[\frac{\lambda^{\alpha+\beta}}{\Gamma(\alpha+\beta)}\,u^{\alpha+\beta-1}e^{-\lambda u}\,\mathbf{1}_{\{u>0\}}\right]}_{p_{\mathrm{Gamma}(\alpha+\beta,\,\lambda)}(u)} \;\cdot\; \underbrace{\left[\frac{\Gamma(\alpha+\beta)}{\Gamma(\alpha)\Gamma(\beta)}\,v^{\alpha-1}(1-v)^{\beta-1}\,\mathbf{1}_{\{0<v<1\}}\right]}_{p_{\mathrm{Beta}(\alpha,\,\beta)}(v)}$$
   由 4.2 节因子分解定理立证：$U \sim \mathrm{Gamma}(\alpha+\beta, \lambda)$、$V \sim \mathrm{Beta}(\alpha, \beta)$，且 **$U$ 与 $V$ 严格相互独立**！$\blacksquare$

---

### 例题 34.2（独立和卷积、高斯比值 Cauchy 分布与指数次序统计量）
请严格求解以下三个高频经典分布：
1. 设 $X, Y \stackrel{\text{i.i.d.}}{\sim} \mathrm{Unif}(0, 1)$，求 $Z = X + Y$ 的精确概率密度；
2. 设 $X, Y \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, 1)$，求比值 $Z = Y / X$ 的精确概率密度；
3. 设 $X_1, \dots, X_n \stackrel{\text{i.i.d.}}{\sim} \mathrm{Exp}(\lambda)$（密度 $\lambda e^{-\lambda x}\mathbf{1}_{\{x>0\}}$），证明：
   - 最小值 $X_{(1)} \sim \mathrm{Exp}(n\lambda)$；
   - 定义间距 $D_1 := X_{(1)}$、$D_k := X_{(k)} - X_{(k-1)}$（$k = 2, \dots, n$），则 $D_1, \dots, D_n$ **竟然相互独立**，且 $D_k \sim \mathrm{Exp}\big((n - k + 1)\lambda\big)$（**Rényi 表示**），由此一步推出最大值期望 $\mathbb{E}[X_{(n)}] = \frac{H_n}{\lambda}$（$H_n = \sum_{j=1}^n \frac{1}{j}$ 为第 $n$ 个调和数）！

**【完整无跳步解答】**：
1. **$\mathrm{Unif}(0,1)$ 独立和卷积（切忌漏掉支撑集交集分段！）**：
   由推论 34.1：$p_Z(z) = \int_{-\infty}^\infty \mathbf{1}_{\{0 < x < 1\}}\,\mathbf{1}_{\{0 < z - x < 1\}}\,dx$。
   被积函数等于 $1$ 的充要条件是同时满足 $0 < x < 1$ 与 $z - 1 < x < z$，即 $x$ 落入区间：
   $$\big(\max(0,\, z - 1),\; \min(1,\, z)\big)$$
   按 $z$ 的取值严密分四段讨论：
   - 若 $z \le 0$ 或 $z \ge 2$：左端 $\ge$ 右端，交集为空，故 $p_Z(z) = 0$；
   - 若 $0 < z \le 1$：$\max(0, z-1) = 0,\; \min(1, z) = z$，故 $p_Z(z) = \int_0^z 1\,dx = z$；
   - 若 $1 < z < 2$：$\max(0, z-1) = z-1,\; \min(1, z) = 1$，故 $p_Z(z) = \int_{z-1}^1 1\,dx = 2 - z$。
   合并得对称三角密度：$p_Z(z) = (1 - |z - 1|)\,\mathbf{1}_{\{0 < z < 2\}}$！

2. **标准高斯比值 $Z = Y / X$**：
   直接套用推论 34.2 的比值密度公式，并利用被积函数关于 $x$ 的偶对称性：
   $$\begin{aligned}
   p_Z(z) &\;=\; \int_{-\infty}^{+\infty} |x|\cdot\frac{1}{\sqrt{2\pi}}e^{-x^2/2}\cdot\frac{1}{\sqrt{2\pi}}e^{-(zx)^2/2}\,dx \\
   &\;=\; \frac{2}{2\pi}\int_0^{+\infty} x\,\exp\!\left(-\frac{1+z^2}{2}\,x^2\right)dx
   \end{aligned}$$
   作一维换元 $t = \frac{1+z^2}{2}x^2$，则 $dt = (1 + z^2)x\,dx \implies x\,dx = \frac{dt}{1+z^2}$：
   $$p_Z(z) \;=\; \frac{1}{\pi(1 + z^2)}\int_0^{+\infty} e^{-t}\,dt \;=\; \frac{1}{\pi(1 + z^2)}, \qquad \forall z \in \mathbb{R}$$
   这正是著名的标准 **Cauchy 分布 $\mathrm{Cauchy}(0, 1)$**！它的尾巴按 $O(z^{-2})$ 极慢衰减，导致 $\mathbb{E}[|Z|] = \frac{2}{\pi}\int_0^\infty \frac{z}{1+z^2}\,dz = +\infty$——连期望都不存在！

3. **指数次序统计量的 Rényi 独立间距表示**：
   - **最小值**：由定理 34.5，$1 - F(x) = e^{-\lambda x}$（$x > 0$），故 $F_{X_{(1)}}(x) = 1 - (e^{-\lambda x})^n = 1 - e^{-n\lambda x}$，即 $X_{(1)} \sim \mathrm{Exp}(n\lambda)$；
   - **联合间距变换**：由定理 34.5，联合次序密度在 $0 < x_1 < x_2 < \cdots < x_n$ 上为：
     $$p_{X_{(1)},\dots,X_{(n)}}(x_1, \dots, x_n) \;=\; n!\,\lambda^n \exp\!\left(-\lambda \sum_{i=1}^n x_i\right)$$
     作线性双射 $d_1 = x_1,\; d_k = x_k - x_{k-1}$（$k=2,\dots,n$），把递增单形 $\{0 < x_1 < \cdots < x_n\}$ 精确拉直成正象限矩形 $\{(d_1,\dots,d_n) : d_1 > 0, \dots, d_n > 0\}$！
     逆变换是前缀和 $x_i = \sum_{k=1}^i d_k$，其雅可比矩阵 $\mathbf{J}_{\mathbf{g}^{-1}}$ 为**对角元全为 $1$ 的下三角矩阵**，故 $|\det\mathbf{J}_{\mathbf{g}^{-1}}| = 1$！
     关键一步——应用 Ch 03 双重求和换序重排指数项：
     $$\sum_{i=1}^n x_i \;=\; \sum_{i=1}^n \sum_{k=1}^i d_k \;=\; \sum_{k=1}^n \sum_{i=k}^n d_k \;=\; \sum_{k=1}^n (n - k + 1)\,d_k$$
     代入联合密度并把 $n! = \prod_{k=1}^n (n - k + 1)$ 拆配进每一项：
     $$p_{D_1,\dots,D_n}(d_1, \dots, d_n) \;=\; \prod_{k=1}^n \Big[(n - k + 1)\lambda\,e^{-(n - k + 1)\lambda d_k}\,\mathbf{1}_{\{d_k > 0\}}\Big]$$
     完美因子分解！立证 $D_1, \dots, D_n$ 相互独立且 $D_k \sim \mathrm{Exp}((n - k + 1)\lambda)$！
   - **最大值期望**：因为 $X_{(n)} = \sum_{k=1}^n D_k$，由期望线性性与 $\mathbb{E}[\mathrm{Exp}(\mu)] = 1/\mu$：
     $$\mathbb{E}[X_{(n)}] \;=\; \sum_{k=1}^n \mathbb{E}[D_k] \;=\; \sum_{k=1}^n \frac{1}{(n - k + 1)\lambda} \;=\; \frac{1}{\lambda}\sum_{j=1}^n \frac{1}{j} \;=\; \frac{H_n}{\lambda} \quad \blacksquare$$

---

### 例题 34.3（非矩形域上的条件期望曲线、塔性质、全方差公式与 $L^2$ 最佳逼近）
设二维随机向量 $(X, Y)$ 在抛物线上方的非矩形区域 $D := \{(x, y) : 0 < x < 1,\; x^2 < y < 1\}$ 上服从均匀分布。
1. 求联合密度 $p_{X,Y}$、边缘密度 $p_X, p_Y$ 与条件分布 $Y\mid(X=x)$；
2. 求条件期望 $\mathbb{E}[Y \mid X]$ 与条件方差 $\mathrm{Var}(Y \mid X)$；
3. 分别直接用 $p_Y$ 和用**塔性质 / 全方差公式**计算 $\mathbb{E}[Y]$ 与 $\mathrm{Var}(Y)$，验证两边精确相等；
4. 求出在全体线性函数 $a + bX$ 中使均方误差 $\mathbb{E}[(Y - a - bX)^2]$ 最小的**最佳线性逼近 $a^* + b^* X$**，并与条件期望 $\mathbb{E}[Y\mid X]$ 的均方误差作精确比较！

**【完整无跳步解答】**：
1. **联合与边缘密度**：
   - 区域面积 $|D| = \int_0^1 \left(\int_{x^2}^1 dy\right) dx = \int_0^1 (1 - x^2)\,dx = \left[x - \frac{x^3}{3}\right]_0^1 = \frac{2}{3}$，故联合密度为 $p_{X,Y}(x, y) = \frac{3}{2}\,\mathbf{1}_{\{0<x<1,\; x^2<y<1\}}$；
   - $X$ 的边缘密度（$0 < x < 1$）：$p_X(x) = \int_{x^2}^1 \frac{3}{2}\,dy = \frac{3}{2}(1 - x^2)$；
   - $Y$ 的边缘密度（$0 < y < 1$，注意 $x^2 < y \iff 0 < x < \sqrt{y}$）：$p_Y(y) = \int_0^{\sqrt{y}} \frac{3}{2}\,dx = \frac{3}{2}\sqrt{y}$；
   - 条件密度（固定 $x \in (0, 1)$）：$p_{Y\mid X}(y\mid x) = \frac{p_{X,Y}(x, y)}{p_X(x)} = \frac{1}{1 - x^2}\,\mathbf{1}_{\{x^2 < y < 1\}}$，即 $Y \mid (X=x) \sim \mathrm{Unif}(x^2, 1)$！
2. **条件期望与条件方差**：
   利用均匀分布 $\mathrm{Unif}(a, b)$ 的均值 $\frac{a+b}{2}$ 与方差 $\frac{(b-a)^2}{12}$，立即得：
   $$\mathbb{E}[Y \mid X] \;=\; \frac{1 + X^2}{2}, \qquad \mathrm{Var}(Y \mid X) \;=\; \frac{(1 - X^2)^2}{12}$$
   注意：$\mathbb{E}[Y\mid X=x] = \frac{1+x^2}{2}$ 是一条优雅的**非线性抛物线**，且条件方差随 $x \to 1$ 收缩归零（异方差）！
3. **验证塔性质与全方差公式**：
   - **路线 A（直接由 $p_Y(y) = \frac{3}{2}\sqrt{y}$ 积分）**：
     $$\mathbb{E}[Y] = \int_0^1 \frac{3}{2}y^{3/2}\,dy = \frac{3}{2}\cdot\frac{2}{5} = \frac{3}{5}, \qquad \mathbb{E}[Y^2] = \int_0^1 \frac{3}{2}y^{5/2}\,dy = \frac{3}{2}\cdot\frac{2}{7} = \frac{3}{7}$$
     $$\mathrm{Var}(Y) \;=\; \frac{3}{7} - \left(\frac{3}{5}\right)^2 \;=\; \frac{75 - 63}{175} \;=\; \frac{12}{175}$$
   - **路线 B（塔性质 + 全方差公式，沿 $p_X(x) = \frac{3}{2}(1-x^2)$ 积分）**：
     - 塔性质：$\mathbb{E}\big[\mathbb{E}[Y\mid X]\big] = \int_0^1 \frac{1+x^2}{2}\cdot\frac{3}{2}(1-x^2)\,dx = \frac{3}{4}\int_0^1 (1 - x^4)\,dx = \frac{3}{4}\cdot\frac{4}{5} = \frac{3}{5}$！精确一致！
     - 组内未解释平均方差：
       $$\mathbb{E}\big[\mathrm{Var}(Y\mid X)\big] \;=\; \int_0^1 \frac{(1-x^2)^2}{12}\cdot\frac{3}{2}(1-x^2)\,dx \;=\; \frac{1}{8}\int_0^1 (1 - 3x^2 + 3x^4 - x^6)\,dx \;=\; \frac{1}{8}\!\left(1 - 1 + \frac{3}{5} - \frac{1}{7}\right) \;=\; \frac{1}{8}\cdot\frac{16}{35} \;=\; \frac{2}{35}$$
     - 组间可解释方差：先算二阶矩 $\mathbb{E}\!\left[\left(\frac{1+X^2}{2}\right)^2\right] = \frac{3}{8}\int_0^1 (1+2x^2+x^4)(1-x^2)\,dx = \frac{3}{8}\int_0^1 (1 + x^2 - x^4 - x^6)\,dx = \frac{3}{8}\!\left(1 + \frac{1}{3} - \frac{1}{5} - \frac{1}{7}\right) = \frac{3}{8}\cdot\frac{104}{105} = \frac{13}{35}$，故：
       $$\mathrm{Var}\big(\mathbb{E}[Y\mid X]\big) \;=\; \frac{13}{35} - \left(\frac{3}{5}\right)^2 \;=\; \frac{65 - 63}{175} \;=\; \frac{2}{175}$$
     - 两项相加：$\frac{2}{35} + \frac{2}{175} = \frac{10 + 2}{175} = \frac{12}{175} = \mathrm{Var}(Y)$！严丝合缝！
4. **最佳线性逼近 vs $L^2$ 条件期望逼近**：
   - 先求 $\mathbb{E}[X], \mathrm{Var}(X), \mathrm{Cov}(X, Y)$：
     $$\mathbb{E}[X] = \frac{3}{2}\int_0^1 (x - x^3)\,dx = \frac{3}{8}, \qquad \mathbb{E}[X^2] = \frac{3}{2}\int_0^1 (x^2 - x^4)\,dx = \frac{1}{5} \implies \mathrm{Var}(X) = \frac{1}{5} - \frac{9}{64} = \frac{19}{320}$$
     用塔性质与法则 3（把 $X$ 提出来）速算 $\mathbb{E}[XY]$：
     $$\mathbb{E}[XY] = \mathbb{E}\big[X\,\mathbb{E}[Y\mid X]\big] = \frac{3}{4}\int_0^1 x(1-x^4)\,dx = \frac{3}{4}\!\left(\frac{1}{2}-\frac{1}{6}\right) = \frac{1}{4} \implies \mathrm{Cov}(X, Y) = \frac{1}{4} - \frac{3}{8}\cdot\frac{3}{5} = \frac{1}{40}$$
   - 在二维闭子空间 $\mathrm{span}\{1, X\} \subset L^2(\sigma(X))$ 上正交投影（见练习 4 推导），得最佳线性逼近：
     $$b^* = \frac{\mathrm{Cov}(X, Y)}{\mathrm{Var}(X)} = \frac{1/40}{19/320} = \frac{8}{19}, \qquad a^* = \mathbb{E}[Y] - b^*\mathbb{E}[X] = \frac{3}{5} - \frac{8}{19}\cdot\frac{3}{8} = \frac{42}{95}$$
   - 比较三种预测器的均方误差（MSE）：
     - 无条件常数预测 $\mathbb{E}[Y] = \frac{3}{5}$：$\mathrm{MSE}_{\text{const}} = \mathrm{Var}(Y) = \frac{12}{175} \approx 0.068571$；
     - 最佳线性逼近 $\frac{42}{95} + \frac{8}{19}X$：$\mathrm{MSE}_{\text{lin}} = \mathrm{Var}(Y) - \frac{\mathrm{Cov}(X,Y)^2}{\mathrm{Var}(X)} = \frac{12}{175} - \frac{1/1600}{19/320} = \frac{193}{3325} \approx 0.058045$；
     - **条件期望 $\mathbb{E}[Y\mid X] = \frac{1+X^2}{2}$**：$\mathrm{MSE}_{\text{cond}} = \mathbb{E}[\mathrm{Var}(Y\mid X)] = \frac{2}{35} = \frac{190}{3325} \approx 0.057143$！
     严格满足 $\mathrm{MSE}_{\text{cond}} < \mathrm{MSE}_{\text{lin}} < \mathrm{MSE}_{\text{const}}$，而线性预测多出的那 $\frac{3}{3325}$ 精确等于 $\mathbb{E}\big[(\mathbb{E}[Y\mid X] - a^* - b^*X)^2\big]$！$\blacksquare$

---

## 六、Python 可视化与数值/符号验证（Code & Visualization）

下面我们通过 [`scripts/ch34_distributions_transformations_cond_exp.py`](../scripts/ch34_distributions_transformations_cond_exp.py) 在 `mathexpert` 环境中完成了四重实证：
1. **SymPy 零误差符号核验**：精确校验例题 34.1 雅可比行列式与 Gamma-Beta 独立分解（差为 `0`）、Box-Muller 行列式 `-2*pi/u1`、例题 34.2(b) Cauchy 密度积分，以及例题 34.3 全套有理数（$\mathrm{Var}(Y)=\frac{12}{175}=\frac{2}{35}+\frac{2}{175}$、最佳线性 $\frac{42}{95}+\frac{8}{19}x$ 与残差正交内积 `0`）；
2. **图 1（广义分位数、二维雅可比变形与重尾比值）**：直观展示带跳点+平台的混合 CDF 逆变换机制，展示例题 34.1 中 $(X,Y)$ 斜坐标网经雅可比“拉直”为严格独立乘积密度（实测 $\widehat{\mathrm{Corr}}(U,V)=-0.00224$），以及高斯比值 $Y/X$ 的重尾 Cauchy 分布（$|Z|>8$ 尾概率实测 `7.834%` vs 理论 `7.917%`，比正态高 14 个数量级！）；
3. **图 2（次序统计量与条件期望 $L^2$ 投影）**：展示 $n=5$ 个独立 $\mathrm{Unif}(0,1)$ 全部 5 个次序统计量精确拟合 $\mathrm{Beta}(k, 6-k)$，展示例题 34.3 的抛物线条件期望 vs 直线逼近、$L^2$ 扰动勾股抛物线唯一极小值，以及全方差公式的精确能量柱状分解（150,000 样本实测残差内积 $+9.05\times 10^{-5}$！）。

![广义分位数函数、二维雅可比变量代换与重尾比值分布](../assets/ch34_cdf_quantile_and_2d_jacobian.png)

![次序统计量分布、条件期望 L2 正交投影与全方差分解](../assets/ch34_order_stats_and_cond_exp.png)

### 完整可独立运行代码（[`scripts/ch34_distributions_transformations_cond_exp.py`](../scripts/ch34_distributions_transformations_cond_exp.py)）

```python
"""
Ch 34 — 随机变量分布、多维变换与条件期望：可视化与符号/数值验证脚本
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy import stats
import sympy as sp

from plot_style import apply_style, save_fig, PALETTE

# ==============================================================================
# 可调全局参数（集中置顶，便于读者修改探索）
# ==============================================================================
SEED = 2027
N_MC_JACOBIAN = 40_000      # 二维非线性变换蒙特卡洛样本数
N_MC_CAUCHY = 120_000       # 高斯比值 Cauchy 蒙特卡洛样本数
N_MC_ORDER = 80_000         # 次序统计量蒙特卡洛样本数
N_MC_COND = 150_000         # 条件期望与全方差蒙特卡洛样本数

GAMMA_ALPHA = 2.0           # 例题 34.1: X ~ Gamma(alpha, lam)
GAMMA_BETA = 3.0            # 例题 34.1: Y ~ Gamma(beta, lam)
GAMMA_LAM = 1.0             # 例题 34.1: 速率参数 lambda
ORDER_N = 5                 # 次序统计量样本容量 n


def run_symbolic_verifications() -> dict:
    """使用 SymPy 对本章核心定理、例题与公式进行零误差符号推导校验。"""
    # 1) 例题 34.1：逆变换 X = UV, Y = U(1-V) 与定理 34.4 雅可比公式
    u, v = sp.symbols("u v", positive=True)
    alpha, beta, lam = sp.symbols("alpha beta lambda", positive=True)
    x_inv, y_inv = u * v, u * (1 - v)
    J_inv = sp.Matrix([
        [sp.diff(x_inv, u), sp.diff(x_inv, v)],
        [sp.diff(y_inv, u), sp.diff(y_inv, v)],
    ])
    abs_det_J_inv = sp.simplify(sp.Abs(J_inv.det()))  # |det J_{g^-1}| = u

    p_X = (lam**alpha / sp.gamma(alpha)) * x_inv**(alpha - 1) * sp.exp(-lam * x_inv)
    p_Y = (lam**beta / sp.gamma(beta)) * y_inv**(beta - 1) * sp.exp(-lam * y_inv)
    p_UV = sp.simplify(p_X * p_Y * abs_det_J_inv)
    p_U_t = (lam**(alpha + beta) / sp.gamma(alpha + beta)) * u**(alpha + beta - 1) * sp.exp(-lam * u)
    p_V_t = (sp.gamma(alpha + beta) / (sp.gamma(alpha) * sp.gamma(beta))) * v**(alpha - 1) * (1 - v)**(beta - 1)
    assert sp.simplify(p_UV - p_U_t * p_V_t) == 0  # 严格独立分解验证通过

    # 2) 例题 34.2(b)：标准高斯比值密度 p_Z(z) = \int |x| p_{X,Y}(x, zx) dx
    x_s, z_s = sp.symbols("x z", real=True)
    p_cauchy = sp.simplify(
        sp.integrate(2 * x_s * (1 / (2 * sp.pi)) * sp.exp(-x_s**2 * (1 + z_s**2) / 2), (x_s, 0, sp.oo))
    )
    assert sp.simplify(p_cauchy - 1 / (sp.pi * (1 + z_s**2))) == 0

    # 3) 例题 34.3：D = {0 < x < 1, x^2 < y < 1} 均匀分布全套有理数核验
    x, y = sp.symbols("x y", real=True)
    area_D = sp.integrate(sp.integrate(1, (y, x**2, 1)), (x, 0, 1))  # 2/3
    p_xy = sp.Rational(1, 1) / area_D                                 # 3/2
    p_x = sp.simplify(sp.integrate(p_xy, (y, x**2, 1)))               # 3(1-x^2)/2
    p_y = sp.simplify(sp.integrate(p_xy, (x, 0, sp.sqrt(y))))         # 3*sqrt(y)/2

    E_Y_given_X = sp.simplify(sp.integrate(y * (p_xy / p_x), (y, x**2, 1)))
    Var_Y_given_X = sp.simplify(sp.integrate(y**2 * (p_xy / p_x), (y, x**2, 1)) - E_Y_given_X**2)

    E_X = sp.integrate(x * p_x, (x, 0, 1))
    Var_X = sp.simplify(sp.integrate(x**2 * p_x, (x, 0, 1)) - E_X**2)
    E_Y_direct = sp.integrate(y * p_y, (y, 0, 1))
    E_Y_tower = sp.integrate(E_Y_given_X * p_x, (x, 0, 1))
    Var_Y_direct = sp.simplify(sp.integrate(y**2 * p_y, (y, 0, 1)) - E_Y_direct**2)

    E_Var_Y_given_X = sp.integrate(Var_Y_given_X * p_x, (x, 0, 1))
    Var_E_Y_given_X = sp.simplify(sp.integrate(E_Y_given_X**2 * p_x, (x, 0, 1)) - E_Y_tower**2)
    assert E_Y_direct == E_Y_tower                                    # 塔性质
    assert sp.simplify(Var_Y_direct - (E_Var_Y_given_X + Var_E_Y_given_X)) == 0  # 全方差

    # 最佳线性逼近 a* + b* X 及残差正交性检验
    Cov_XY = sp.simplify(sp.integrate(x * E_Y_given_X * p_x, (x, 0, 1)) - E_X * E_Y_direct)
    b_lin = sp.simplify(Cov_XY / Var_X)
    a_lin = sp.simplify(E_Y_direct - b_lin * E_X)
    mse_lin = sp.simplify(
        sp.integrate(sp.integrate((y - (a_lin + b_lin * x))**2 * p_xy, (y, x**2, 1)), (x, 0, 1))
    )
    E_sin2 = sp.simplify(sp.integrate(sp.sin(sp.pi * x)**2 * p_x, (x, 0, 1)))
    ortho = sp.simplify(
        sp.integrate(sp.integrate((y - E_Y_given_X) * sp.sin(sp.pi * x) * p_xy, (y, x**2, 1)), (x, 0, 1))
    )
    assert ortho == 0  # 残差与 sin(pi*X) 精确正交

    # 4) Box-Muller 雅可比行列式验证
    u1, u2 = sp.symbols("u1 u2", positive=True)
    z1_bm = sp.sqrt(-2 * sp.log(u1)) * sp.cos(2 * sp.pi * u2)
    z2_bm = sp.sqrt(-2 * sp.log(u1)) * sp.sin(2 * sp.pi * u2)
    det_bm = sp.simplify(sp.Matrix([
        [sp.diff(z1_bm, u1), sp.diff(z1_bm, u2)],
        [sp.diff(z2_bm, u1), sp.diff(z2_bm, u2)],
    ]).det())
    assert sp.simplify(det_bm + 2 * sp.pi / u1) == 0

    return {
        "a_lin": float(a_lin), "b_lin": float(b_lin), "E_Y": float(E_Y_direct),
        "Var_Y": float(Var_Y_direct), "E_Var_Y_given_X": float(E_Var_Y_given_X),
        "Var_E_Y_given_X": float(Var_E_Y_given_X), "mse_lin": float(mse_lin),
        "E_sin2": float(E_sin2),
    }


def make_figure_1(rng: np.random.Generator) -> None:
    """生成高清配图 1：CDF/分位数、二维雅可比变换前后等高线与 Cauchy 比值。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.2))
    fig.suptitle("Ch 34：广义分位数函数、二维雅可比变量代换与重尾比值分布",
                 fontsize=15, fontweight="bold", y=0.98)

    # (a) 混合分布 0.3*delta_0 + 0.35*Unif(0,1) + 0.35*Unif(2,3) 的 CDF 与广义逆
    ax = axes[0, 0]
    segs = [
        (np.linspace(-0.6, 0.0, 80, endpoint=False), np.zeros(80)),
        (np.linspace(0.0, 1.0, 120), 0.30 + 0.35 * np.linspace(0.0, 1.0, 120)),
        (np.linspace(1.0, 2.0, 80), np.full(80, 0.65)),
        (np.linspace(2.0, 3.0, 120), 0.65 + 0.35 * (np.linspace(2.0, 3.0, 120) - 2.0)),
        (np.linspace(3.0, 3.6, 60), np.ones(60)),
    ]
    for xs, ys in segs:
        ax.plot(xs, ys, color=PALETTE["blue"], lw=2.6)
    ax.plot(0.0, 0.0, "o", mfc="white", mec=PALETTE["blue"], ms=7, mew=2, zorder=5)
    ax.plot(0.0, 0.30, "o", mfc=PALETTE["blue"], mec=PALETTE["blue"], ms=7, zorder=5)
    ax.vlines(0.0, 0.0, 0.30, color=PALETTE["blue"], ls=":", lw=1.4, alpha=0.8)

    for u_val, x_val, col, lbl in [
        (0.18, 0.0, PALETTE["red"], r"$u_1=0.18 \mapsto F^{-1}=0$（落入跳点）"),
        (0.65, 1.0, PALETTE["green"], r"$u_2=0.65 \mapsto F^{-1}=1$（平台取下确界）"),
        (0.85, 2.0 + 0.20 / 0.35, PALETTE["orange"], r"$u_3=0.85 \mapsto F^{-1}\approx 2.57$"),
    ]:
        ax.hlines(u_val, -0.6, x_val, color=col, ls="--", lw=1.5, alpha=0.9)
        ax.vlines(x_val, -0.04, u_val, color=col, ls="--", lw=1.5, alpha=0.9)
        ax.plot(x_val, u_val, "o", color=col, ms=6.5, zorder=6)
        ax.plot(-0.6, u_val, "s", color=col, ms=5.5, zorder=6)
        ax.plot(x_val, -0.04, "v", color=col, ms=6.5, zorder=6, label=lbl)

    ax.annotate("跳跃原子\n$P(X=0)=0.3$", xy=(0.0, 0.15), xytext=(0.32, 0.10),
                fontsize=9.2, arrowprops=dict(arrowstyle="->", lw=1.0))
    ax.annotate("零概率平台\n$F_X$ 恒等于 $0.65$", xy=(1.55, 0.65), xytext=(1.25, 0.42),
                fontsize=9.2, arrowprops=dict(arrowstyle="->", lw=1.0))
    ax.set_xlim(-0.65, 3.6); ax.set_ylim(-0.08, 1.18)
    ax.set_xlabel(r"$x$"); ax.set_ylabel(r"$F_X(x) = P(X \leq x)$")
    ax.set_title("(a) 混合分布右连续 CDF 与广义分位数 $F_X^{-1}(u)$")
    ax.legend(loc="upper left", fontsize=8.3, framealpha=0.95)

    # (b) & (c) 例题 34.1：独立 Gamma 经 (U, V)=(X+Y, X/(X+Y)) 变换前后等高线对比
    X_s = rng.gamma(GAMMA_ALPHA, 1.0 / GAMMA_LAM, size=N_MC_JACOBIAN)
    Y_s = rng.gamma(GAMMA_BETA, 1.0 / GAMMA_LAM, size=N_MC_JACOBIAN)
    U_s, V_s = X_s + Y_s, X_s / (X_s + Y_s)
    corr_uv = np.corrcoef(U_s, V_s)[0, 1]

    ax = axes[0, 1]
    ax.scatter(X_s[:3500], Y_s[:3500], s=4, alpha=0.18, color=PALETTE["blue"], edgecolors="none", rasterized=True)
    XX, YY = np.meshgrid(np.linspace(0.02, 7.5, 220), np.linspace(0.02, 9.0, 220))
    pXY = stats.gamma.pdf(XX, GAMMA_ALPHA, scale=1/GAMMA_LAM) * stats.gamma.pdf(YY, GAMMA_BETA, scale=1/GAMMA_LAM)
    cs1 = ax.contour(XX, YY, pXY, levels=7, cmap="viridis", linewidths=1.5)
    ax.clabel(cs1, inline=True, fontsize=8, fmt="%.3f")
    for u0 in [3.0, 5.0, 7.0]:
        xs = np.linspace(0, min(u0, 7.5), 50)
        ax.plot(xs, u0 - xs, color=PALETTE["red"], ls="--", lw=1.0, alpha=0.65)
    for v0 in [0.25, 0.50, 0.75]:
        xs = np.linspace(0, 7.5, 50)
        ax.plot(xs, ((1 - v0) / v0) * xs, color=PALETTE["orange"], ls=":", lw=1.1, alpha=0.75)
    ax.text(4.8, 2.35, r"等 $u$ 线 $x+y=7$", color=PALETTE["red"], fontsize=8.8, rotation=-40)
    ax.text(5.2, 5.65, r"等 $v$ 射线 $v=0.5$", color=PALETTE["orange"], fontsize=8.8, rotation=40)
    ax.set_xlim(0, 7.5); ax.set_ylim(0, 9.0)
    ax.set_xlabel(r"$x \sim \mathrm{Gamma}(2, 1)$"); ax.set_ylabel(r"$y \sim \mathrm{Gamma}(3, 1)$")
    ax.set_title(r"(b) 变换前：独立 $(X, Y)$ 联合等高线与 $(u, v)$ 斜坐标网")

    ax = axes[1, 0]
    ax.scatter(U_s[:3500], V_s[:3500], s=4, alpha=0.18, color=PALETTE["teal"], edgecolors="none", rasterized=True)
    UU, VV = np.meshgrid(np.linspace(0.05, 13.0, 220), np.linspace(0.005, 0.995, 220))
    pUV = stats.gamma.pdf(UU, GAMMA_ALPHA + GAMMA_BETA, scale=1/GAMMA_LAM) * stats.beta.pdf(VV, GAMMA_ALPHA, GAMMA_BETA)
    cs2 = ax.contour(UU, VV, pUV, levels=7, cmap="plasma", linewidths=1.5)
    ax.clabel(cs2, inline=True, fontsize=8, fmt="%.3f")
    for u0 in [3.0, 5.0, 7.0]:
        ax.axvline(u0, color=PALETTE["red"], ls="--", lw=1.0, alpha=0.65)
    for v0 in [0.25, 0.50, 0.75]:
        ax.axhline(v0, color=PALETTE["orange"], ls=":", lw=1.1, alpha=0.75)
    ax.text(7.4, 0.84, f"$|\\det\\mathbf{{J}}_{{\\mathbf{{g}}^{{-1}}}}| = u$\n$\\widehat{{\\mathrm{{Corr}}}}(U,V) = {corr_uv:+.4f}$",
            fontsize=9.2, bbox=dict(boxstyle="round,pad=0.35", fc="white", ec=PALETTE["purple"], alpha=0.92))
    ax.set_xlim(0, 13.0); ax.set_ylim(0, 1.0)
    ax.set_xlabel(r"$u = x + y \sim \mathrm{Gamma}(5, 1)$"); ax.set_ylabel(r"$v = x / (x+y) \sim \mathrm{Beta}(2, 3)$")
    ax.set_title(r"(c) 变换后：$(U, V)$ 雅可比拉直为严格独立乘积密度")

    # (d) 例题 34.2(b)：标准高斯比值 Y/X ~ Cauchy(0, 1) 重尾对比
    ax = axes[1, 1]
    Z_ratio = rng.standard_normal(N_MC_CAUCHY) / rng.standard_normal(N_MC_CAUCHY)
    Z_clip = Z_ratio[(Z_ratio >= -8.0) & (Z_ratio <= 8.0)]
    tail_th = 2.0 * (0.5 - np.arctan(8.0) / np.pi)
    bins = np.linspace(-8.0, 8.0, 81)
    counts, edges = np.histogram(Z_clip, bins=bins)
    dens = counts / (N_MC_CAUCHY * (edges[1] - edges[0]))
    ax.bar(0.5 * (edges[:-1] + edges[1:]), dens, width=(edges[1] - edges[0]) * 0.9,
           alpha=0.45, color=PALETTE["teal"], label=f"MC 样本 $Y/X$（$N={N_MC_CAUCHY//1000}\\mathrm{{k}}$）")
    zg = np.linspace(-8.0, 8.0, 400)
    ax.plot(zg, stats.cauchy.pdf(zg), color=PALETTE["red"], lw=2.5,
            label=r"解析解 $\mathrm{Cauchy}(0,1): \frac{1}{\pi(1+z^2)}$")
    ax.plot(zg, stats.norm.pdf(zg), color=PALETTE["blue"], lw=2.0, ls="--",
            label=r"对比：标准正态 $\mathcal{N}(0,1)$")
    ax.annotate(f"重尾：$P(|Z|>8)={tail_th*100:.2f}\\%$\n（正态仅 $1.2\\times 10^{{-15}}$！）",
                xy=(5.5, stats.cauchy.pdf(5.5)), xytext=(2.1, 0.22), fontsize=8.8, color=PALETTE["red"],
                arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.1),
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=PALETTE["red"], alpha=0.9))
    ax.set_xlim(-8.0, 8.0); ax.set_ylim(0, 0.44)
    ax.set_xlabel(r"$z = y / x$"); ax.set_ylabel("概率密度 $p_Z(z)$")
    ax.set_title(r"(d) 例题 34.2(b)：标准高斯比值 $Y/X \sim \mathrm{Cauchy}(0,1)$")
    ax.legend(loc="upper left", fontsize=8.5)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "ch34_cdf_quantile_and_2d_jacobian.png")
    plt.close(fig)


def make_figure_2(rng: np.random.Generator, sym: dict) -> None:
    """生成高清配图 2：次序统计量、非矩形域条件期望曲线、L^2 最佳逼近与全方差分解。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.2))
    fig.suptitle("Ch 34：次序统计量分布、条件期望 $L^2$ 正交投影与全方差分解",
                 fontsize=15, fontweight="bold", y=0.98)

    # (a) n=5 个独立 Unif(0,1) 的全部次序统计量 Beta(k, n-k+1)
    ax = axes[0, 0]
    samples_sorted = np.sort(rng.random((N_MC_ORDER, ORDER_N)), axis=1)
    xg = np.linspace(0.001, 0.999, 300)
    cols = [PALETTE["blue"], PALETTE["teal"], PALETTE["green"], PALETTE["orange"], PALETTE["red"]]
    for k in range(1, ORDER_N + 1):
        ax.hist(samples_sorted[:, k - 1], bins=45, density=True, alpha=0.22, color=cols[k - 1])
        ax.plot(xg, stats.beta.pdf(xg, k, ORDER_N - k + 1), color=cols[k - 1], lw=2.3,
                label=rf"$X_{{({k})}} \sim \mathrm{{Beta}}({k}, {ORDER_N - k + 1})$")
    ax.set_xlim(0.0, 1.0); ax.set_ylim(0.0, 5.4)
    ax.set_xlabel(r"$x \in (0, 1)$"); ax.set_ylabel(r"概率密度 $p_{X_{(k)}}(x)$")
    ax.set_title(rf"(a) $n={ORDER_N}$ 个独立 $\mathrm{{Unif}}(0,1)$ 的全部次序统计量")
    ax.legend(loc="upper center", ncol=2, fontsize=8.5, framealpha=0.92)

    # 拒绝采样例题 34.3 非矩形域 D = {0 < x < 1, x^2 < y < 1}
    xs_l, ys_l, got = [], [], 0
    while got < N_MC_COND:
        b = int((N_MC_COND - got) * 1.65) + 1000
        xb, yb = rng.random(b), rng.random(b)
        m = yb > xb**2
        xs_l.append(xb[m]); ys_l.append(yb[m]); got += int(m.sum())
    X_d, Y_d = np.concatenate(xs_l)[:N_MC_COND], np.concatenate(ys_l)[:N_MC_COND]
    E_YgX = 0.5 * (1.0 + X_d**2)
    Var_YgX = (1.0 - X_d**2)**2 / 12.0
    mc_ortho_x = float(np.mean((Y_d - E_YgX) * X_d))

    # (b) 条件期望曲线 vs 最佳线性逼近
    ax = axes[0, 1]
    ax.scatter(X_d[:4500], Y_d[:4500], s=4.5, alpha=0.22, color=PALETTE["blue"],
               edgecolors="none", rasterized=True, label="联合样本 $(X,Y) \\sim \\mathrm{Unif}(D)$")
    xline = np.linspace(0.0, 1.0, 300)
    yc, sig = 0.5 * (1.0 + xline**2), (1.0 - xline**2) / np.sqrt(12.0)
    ax.plot(xline, xline**2, color=PALETTE["dark"], lw=1.6, label=r"支撑域下边界 $y = x^2$")
    ax.fill_between(xline, yc - sig, yc + sig, color=PALETTE["red"], alpha=0.14,
                    label=r"条件异方差带 $\mathbb{E}[Y | X]\pm\sigma(X)$")
    ax.plot(xline, yc, color=PALETTE["red"], lw=2.8, label=r"条件期望 $\mathbb{E}[Y | X=x] = \frac{1+x^2}{2}$")
    ax.plot(xline, sym["a_lin"] + sym["b_lin"] * xline, color=PALETTE["orange"], lw=2.3, ls="--",
            label=r"最佳线性逼近 $\frac{42}{95} + \frac{8}{19}x$")
    ax.axhline(sym["E_Y"], color=PALETTE["gray"], lw=1.4, ls=":", label=r"无条件均值 $\mathbb{E}[Y] = \frac{3}{5}$")
    ax.set_xlim(0.0, 1.0); ax.set_ylim(0.0, 1.04)
    ax.set_xlabel(r"$x$"); ax.set_ylabel(r"$y$")
    ax.set_title(r"(b) 例题 34.3：非矩形域条件期望曲线 vs 最佳线性逼近")
    ax.legend(loc="lower right", fontsize=8.1, framealpha=0.94)

    # (c) L^2 唯一正交投影的扰动勾股抛物线验证
    ax = axes[1, 0]
    deltas = np.linspace(-0.25, 0.25, 61)
    mse_th = sym["E_Var_Y_given_X"] + (deltas**2) * sym["E_sin2"]
    sinX = np.sin(np.pi * X_d)
    mse_mc = np.array([np.mean((Y_d - (E_YgX + d * sinX))**2) for d in deltas])
    ax.plot(deltas, mse_th, color=PALETTE["blue"], lw=2.6,
            label=r"解析勾股曲线 $\mathbb{E}[\mathrm{Var}(Y | X)] + \delta^2\mathbb{E}[\sin^2(\pi X)]$")
    ax.plot(deltas[::4], mse_mc[::4], "o", color=PALETTE["red"], ms=5.2, label="蒙特卡洛实测 $\\widehat{\\mathrm{MSE}}(\\delta)$")
    ax.axhline(sym["mse_lin"], color=PALETTE["orange"], ls="--", lw=1.9,
               label=rf"最佳线性逼近 $\mathrm{{MSE}} = \frac{{193}}{{3325}} \approx {sym['mse_lin']:.4f}$")
    ax.axhline(sym["Var_Y"], color=PALETTE["gray"], ls=":", lw=1.8,
               label=rf"常数预测 $\mathrm{{Var}}(Y) = \frac{{12}}{{175}} \approx {sym['Var_Y']:.4f}$")
    ax.plot(0.0, sym["E_Var_Y_given_X"], "*", color=PALETTE["green"], ms=13, zorder=7,
            label=rf"全局唯一极小 $\delta=0$: $\frac{{2}}{{35}} \approx {sym['E_Var_Y_given_X']:.4f}$")
    ax.set_ylim(0.0545, 0.098)
    ax.set_xlabel(r"扰动幅度 $\delta$（预测器 $h_\delta(X) = \mathbb{E}[Y | X] + \delta\sin(\pi X)$）")
    ax.set_ylabel(r"均方误差 $\mathbb{E}[(Y - h_\delta(X))^2]$")
    ax.set_title(r"(c) 条件期望作为 $L^2$ 唯一正交投影的均方误差验证")
    ax.legend(loc="upper center", fontsize=8.0, framealpha=0.94)

    # (d) 全方差公式精确分解柱状图
    ax = axes[1, 1]
    labels = ["总方差\n$\\mathrm{Var}(Y)$", "组内未解释方差\n$\\mathbb{E}[\\mathrm{Var}(Y | X)]$",
              "组间可解释方差\n$\\mathrm{Var}(\\mathbb{E}[Y | X])$", "两项之和\n(勾股验证)"]
    exact_v = [sym["Var_Y"], sym["E_Var_Y_given_X"], sym["Var_E_Y_given_X"], sym["Var_Y"]]
    mc_v = [Y_d.var(), Var_YgX.mean(), E_YgX.var(), Var_YgX.mean() + E_YgX.var()]
    xp, w = np.arange(4), 0.34
    b1 = ax.bar(xp - w / 2, exact_v, width=w, color=PALETTE["blue"], alpha=0.88, label="解析精确值")
    b2 = ax.bar(xp + w / 2, mc_v, width=w, color=PALETTE["teal"], alpha=0.85, label=f"蒙特卡洛（$N={N_MC_COND//1000}\\mathrm{{k}}$）")
    for r1, r2, fs in zip(b1, b2, ["12/175", "2/35", "2/175", "12/175"]):
        ax.text(r1.get_x() + r1.get_width() / 2, r1.get_height() + 0.0018, f"{fs}\n({r1.get_height():.4f})",
                ha="center", va="bottom", fontsize=8.3)
        ax.text(r2.get_x() + r2.get_width() / 2, r2.get_height() + 0.0018, f"{r2.get_height():.4f}",
                ha="center", va="bottom", fontsize=8.0, color=PALETTE["teal"])
    mant, exp_i = f"{mc_ortho_x:+.2e}".split("e")
    ax.text(1.12, 0.088, f"正交内积检验：$\\widehat{{\\mathbb{{E}}}}[(Y-\\mathbb{{E}}[Y | X])\\cdot X] = {mant}\\times 10^{{{int(exp_i)}}}$",
            ha="center", fontsize=8.5, bbox=dict(boxstyle="round,pad=0.35", fc="#f8f9fa", ec=PALETTE["green"], alpha=0.95))
    ax.set_xticks(xp); ax.set_xticklabels(labels, fontsize=9.2); ax.set_ylim(0, 0.105)
    ax.set_ylabel("方差（平方误差能量）"); ax.set_title("(d) 全方差公式（希尔伯特空间勾股定理）精确分解")
    ax.legend(loc="upper right", fontsize=8.8)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "ch34_order_stats_and_cond_exp.png")
    plt.close(fig)


if __name__ == "__main__":
    apply_style()
    sym = run_symbolic_verifications()
    rng = np.random.default_rng(SEED)
    make_figure_1(rng)
    make_figure_2(rng, sym)
```

---

## 七、本章小结与分级刻意练习（Summary & Exercises）

### 核心脉络与记忆锚点
1. **CDF 与广义分位数**：右连续、单调不减与无穷远 $0/1$ 极限构成了 CDF 的充要 DNA；核心等价关系 $F_X^{-1}(u) \le x \iff u \le F_X(x)$ 一举推导出普适于任意分布的逆变换采样定理 $F_X^{-1}(U) \stackrel{d}{=} X$（以及连续情形的 PIT $F_X(X) \sim \mathrm{Unif}(0,1)$）。
2. **雅可比变量代换与降维增广法**：多维双射变换下的概率质量守恒给出 $p_{\mathbf{Y}}(\mathbf{y}) = p_{\mathbf{X}}(\mathbf{g}^{-1}(\mathbf{y}))\,|\det \mathbf{J}_{\mathbf{g}^{-1}}(\mathbf{y})|$；面对降维目标（如和 $X+Y$、比值 $Y/X$），先补辅助变量成双射再边缘化，立刻导出卷积公式与比值公式。
3. **次序统计量**：$X_{(k)}$ 的密度可由二项尾和 CDF 逐项求导并精准裂项相消严证；全部次序统计量的联合密度等于 $n!\prod p(x_i)\mathbf{1}_{\{x_1<\cdots<x_n\}}$，且均匀样本的次序统计量精确服从 $\mathrm{Beta}(k, n-k+1)$。
4. **条件期望的双重巅峰**：$\mathbb{E}[X\mid\mathcal{G}]$ 在一般 $L^1$ 中是局部平均守恒的 Radon-Nikodym 导数，在 $L^2$ 希尔伯特空间中则是向闭子空间 $L^2(\mathcal{G})$ 砸下的**唯一正交投影**——残差与一切已知信息函数正交，**塔性质**是嵌套子空间的连续投影，**全方差公式**正是希尔伯特空间的勾股定理！

> **下一章预告（Ch 35）**：我们已经能熟练操作随机变量的分布与条件期望，但当把几十上百个独立随机变量相加时，手算多重卷积几乎不可能。下一章我们将请出概率论的“频域神器”——**矩母函数（MGF）与特征函数 $\varphi_X(t) = \mathbb{E}[e^{itX}]$**（无缝对接 Ch 27–28 傅里叶变换！），让卷积彻底坍缩成简单乘法！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题

**练习 1（真假判断与反例构造）**
判断以下命题真假；若为假，必须给出严格反例：
1. 设连续型随机变量 $X$ 满足 $\mathbb{E}[X] = 0$，则必有 $F_X(0) = \frac{1}{2}$；
2. 设随机变量 $X, Y \in L^2$ 满足 $\mathrm{Cov}(X, Y) = 0$（不相关），则必有 $\mathbb{E}[Y \mid X] = \mathbb{E}[Y]$ a.s.；
3. 若随机变量 $X, Y \in L^2$ 满足 $\mathbb{E}[Y \mid X] = \mathbb{E}[Y]$ a.s.，则必有 $\mathrm{Cov}(X, Y) = 0$；
4. 若随机变量 $X, Y \in L^2$ 满足 $\mathbb{E}[Y \mid X] = 0$ a.s. 且 $\mathbb{E}[X \mid Y] = 0$ a.s.，则 $X$ 与 $Y$ 必然相互独立。

**练习 2（条件期望随机性辨析与对称性妙算）**
设 $X_1, X_2, \dots, X_n \in L^1$ 独立同分布（甚至只需**可交换**，即任意置换下标联合分布不变），记总和 $S_n := X_1 + \cdots + X_n$。
利用条件期望的线性性与对称性，不作任何积分计算，3 行严格求出 $\mathbb{E}[X_1 \mid S_n]$！

---

#### 🟡 计算与手推证明题

**练习 3（次序统计量的极差分布）**
设 $U_1, \dots, U_n \stackrel{\text{i.i.d.}}{\sim} \mathrm{Unif}(0, 1)$（$n \ge 2$）。
1. 写出最小值与最大值 $(U_{(1)}, U_{(n)})$ 的联合概率密度 $p_{U_{(1)}, U_{(n)}}(u, v)$（提示：先由 $P(u \le U_{(1)} \le U_{(n)} \le v) = (v - u)^n$ 混合求二阶偏导 $-\frac{\partial^2}{\partial u\partial v}$！）；
2. 用增广辅助变量法求出**样本极差（Sample Range）** $R := U_{(n)} - U_{(1)}$ 的精确密度，并证明 $R \sim \mathrm{Beta}(n - 1,\; 2)$！

**练习 4（二维 $L^2$ 子空间正交投影 $\implies$ 最佳线性逼近公式零微积分严证）**
设 $X, Y \in L^2(\Omega, \mathcal{F}, P)$ 且 $\mathrm{Var}(X) > 0$。在 $L^2$ 希尔伯特空间中，考虑二维闭线性子空间 $M_{\text{lin}} := \{a + bX : a, b \in \mathbb{R}\} \subset L^2(\sigma(X))$。
1. 直接利用 Ch 31 正交投影的正交条件 $\langle Y - (a^* + b^*X),\; 1\rangle = 0$ 与 $\langle Y - (a^* + b^*X),\; X\rangle = 0$，零跳步推出唯一最优系数：
   $$b^* \;=\; \frac{\mathrm{Cov}(X, Y)}{\mathrm{Var}(X)}, \qquad a^* \;=\; \mathbb{E}[Y] - b^*\mathbb{E}[X]$$
2. 用勾股定理证明 $\mathrm{MSE}_{\text{lin}} = \mathrm{Var}(Y)(1 - \rho_{XY}^2)$，并借嵌套子空间 $M_{\text{lin}} \subseteq L^2(\sigma(X))$ 证明：
   $$\mathbb{E}\big[(Y - a^* - b^*X)^2\big] \;=\; \mathbb{E}\big[\mathrm{Var}(Y \mid X)\big] \;+\; \mathbb{E}\big[(\mathbb{E}[Y\mid X] - a^* - b^*X)^2\big]$$

**练习 5（随机个数之和的 Wald 恒等式与复合分布方差——塔性质与全方差巅峰实战！）**
设 $X_1, X_2, \dots \stackrel{\text{i.i.d.}}{\sim} P_X$，具有有限均值 $\mu = \mathbb{E}[X_1]$ 与有限方差 $\sigma^2 = \mathrm{Var}(X_1)$。另设非负整数随机变量 $N$（均值 $\mathbb{E}[N] < \infty$，方差 $\mathrm{Var}(N) < \infty$）与整个序列 $\{X_k\}_{k=1}^\infty$ **相互独立**。定义随机和：
$$S_N \;:=\; \sum_{k=1}^N X_k \qquad (\text{约定 } N = 0 \text{ 时 } S_0 = 0)$$
请使用**塔性质**与**全方差公式**，零跳步严证：
1. $\mathbb{E}[S_N] = \mathbb{E}[N]\cdot \mu$；
2. $\mathrm{Var}(S_N) = \mathbb{E}[N]\cdot\sigma^2 + \mathrm{Var}(N)\cdot\mu^2$！

---

#### 🔵 Python 探索与验证题

**练习 6（复合泊松随机和与广义逆变换采样实验）**
基于 [`scripts/ch34_distributions_transformations_cond_exp.py`](../scripts/ch34_distributions_transformations_cond_exp.py) 编写实验：
1. 实现图 1(a) 中混合分布 $P = 0.3\delta_0 + 0.35\mathrm{Unif}(0,1) + 0.35\mathrm{Unif}(2,3)$ 的精确分位数函数 `quantile_mixed(u)`，输入 $100,000$ 个 `rng.random()` 样本，验证其经验 CDF 与理论 $F_X(x)$ 的最大绝对偏差（Kolmogorov 距离）小于 $0.005$，且落在原子点 $0$ 的比例精确逼近 $0.3$！
2. 针对练习 5，取 $N \sim \mathrm{Poisson}(\lambda=4)$、$X_k \sim \mathrm{Gamma}(2, 1)$（故 $\mu=2, \sigma^2=2$），用 $100,000$ 次蒙特卡洛模拟核验 $\mathbb{E}[S_N] = 8$ 与 $\mathrm{Var}(S_N) = 4 \cdot 2 + 4 \cdot 4 = 24$！

---

<details>
<summary>查看分步参考解答（严禁跳步）</summary>

#### 练习 1 解答
1. **假！** 期望是“重心”，中位数才是“面积平分线”，偏态分布二者不等。反例：令 $X = Y - 1$，其中 $Y \sim \mathrm{Exp}(1)$。则 $\mathbb{E}[X] = 1 - 1 = 0$，但 $F_X(0) = P(Y \le 1) = 1 - e^{-1} \approx 0.632 \neq 0.5$！
2. **假！** 不相关仅排除**线性**关系，不排除非线性依赖！反例：取 $X \sim \mathrm{Unif}(-1, 1)$，$Y := X^2$。由奇偶对称性，$\mathbb{E}[X] = 0$ 且 $\mathbb{E}[XY] = \mathbb{E}[X^3] = 0$，故 $\mathrm{Cov}(X, Y) = 0$；然而 $Y = X^2$ 完全由 $X$ 决定，故 $\mathbb{E}[Y \mid X] = X^2 \neq \frac{1}{3} = \mathbb{E}[Y]$！
3. **真！** 由法则 3（把 $X$ 提出来）与塔性质：
   $$\mathbb{E}[XY] \;=\; \mathbb{E}\big[\mathbb{E}[XY \mid X]\big] \;=\; \mathbb{E}\big[X\,\mathbb{E}[Y \mid X]\big] \;=\; \mathbb{E}\big[X\,\mathbb{E}[Y]\big] \;=\; \mathbb{E}[X]\mathbb{E}[Y]$$
   移项即得 $\mathrm{Cov}(X, Y) = \mathbb{E}[XY] - \mathbb{E}[X]\mathbb{E}[Y] = 0$！
4. **假！** 反例：在单位圆周上的四个对称点 $\{(1,0), (-1,0), (0,1), (0,-1)\}$ 上等概率（各 $\frac{1}{4}$）取 $(X, Y)$。
   - 给定 $X = 1$ 或 $-1$ 时，$Y$ 恒为 $0$，故 $\mathbb{E}[Y\mid X=\pm 1]=0$；给定 $X = 0$ 时，$Y$ 以各 $\frac{1}{2}$ 概率取 $\pm 1$，故 $\mathbb{E}[Y\mid X=0] = 0$。于是 $\mathbb{E}[Y\mid X] \equiv 0$；由对称性同理 $\mathbb{E}[X\mid Y] \equiv 0$！
   - 然而 $P(X=1, Y=1) = 0 \neq \frac{1}{4}\cdot\frac{1}{4} = P(X=1)P(Y=1)$，故 $X, Y$ 毫不独立！$\blacksquare$

#### 练习 2 解答
因 $(X_1, \dots, X_n)$ 联合分布对任意下标置换不变，且 $S_n = \sum_{i=1}^n X_i$ 也对下标置换完全对称，故所有 $\mathbb{E}[X_i \mid S_n]$（$i = 1, \dots, n$）必然几乎必然彼此相等！
将它们全部相加，由条件期望的线性性（法则 1）以及 $S_n$ 本身是 $\sigma(S_n)$-可测的（法则 3 特例）：
$$n\,\mathbb{E}[X_1 \mid S_n] \;=\; \sum_{i=1}^n \mathbb{E}[X_i \mid S_n] \;=\; \mathbb{E}\!\left[\sum_{i=1}^n X_i \;\Big|\; S_n\right] \;=\; \mathbb{E}[S_n \mid S_n] \;=\; S_n \qquad \text{a.s.}$$
两侧同除以 $n$，立得 $\mathbb{E}[X_1 \mid S_n] = \dfrac{S_n}{n}$ a.s.！$\blacksquare$

#### 练习 3 解答
1. 对任意 $0 < u < v < 1$，事件 $\{U_{(1)} \ge u,\; U_{(n)} \le v\}$ 等价于所有 $n$ 个独立样本全部落入 $[u, v]$：
   $$P(U_{(1)} \ge u,\; U_{(n)} \le v) \;=\; \prod_{i=1}^n P(u \le U_i \le v) \;=\; (v - u)^n$$
   记 $G(u, v) := \int_u^1 \int_0^v p_{U_{(1)}, U_{(n)}}(s, t)\,dt\,ds = (v - u)^n$。按 Ch 08 FTC I 分别对 $u$（下限带负号！）与 $v$ 求混合偏导：
   $$p_{U_{(1)}, U_{(n)}}(u, v) \;=\; -\frac{\partial^2}{\partial u\,\partial v}\big[(v - u)^n\big] \;=\; -\frac{\partial}{\partial u}\big[n(v - u)^{n-1}\big] \;=\; n(n - 1)(v - u)^{n-2}\,\mathbf{1}_{\{0 < u < v < 1\}}$$
2. 令 $R = U_{(n)} - U_{(1)}$，补辅助变量 $W = U_{(1)}$。逆变换 $u = w, \; v = w + r$，逆雅可比 $\mathbf{J}_{\mathbf{g}^{-1}} = \begin{bmatrix} 1 & 0 \\ 1 & 1 \end{bmatrix}$，故 $|\det\mathbf{J}_{\mathbf{g}^{-1}}| = 1$！
   支撑约束 $0 < w < w + r < 1$ 等价于 $0 < r < 1$ 且 $0 < w < 1 - r$。对 $w$ 边缘化积分：
   $$p_R(r) \;=\; \int_0^{1-r} n(n - 1)\,r^{n-2}\,dw \;=\; n(n - 1)\,r^{n-2}(1 - r), \qquad 0 < r < 1$$
   核对 Beta 常数：$B(n - 1, 2) = \frac{\Gamma(n-1)\Gamma(2)}{\Gamma(n+1)} = \frac{(n-2)!\cdot 1!}{n!} = \frac{1}{n(n-1)}$，故精确服从 $R \sim \mathrm{Beta}(n - 1,\; 2)$！$\blacksquare$

#### 练习 4 解答
1. 将正交条件展开：
   - $\langle Y - a^* - b^*X,\; 1\rangle = \mathbb{E}[Y] - a^* - b^*\mathbb{E}[X] = 0 \implies a^* = \mathbb{E}[Y] - b^*\mathbb{E}[X]$；
   - 将 $a^*$ 代入第二式，注意 $Y - (a^* + b^*X) = (Y - \mathbb{E}[Y]) - b^*(X - \mathbb{E}[X])$，且由第一式知它与常数 $\mathbb{E}[X]$ 也正交，故等价于与中心化向量 $(X - \mathbb{E}[X])$ 正交：
     $$\mathbb{E}\big[((Y - \mathbb{E}[Y]) - b^*(X - \mathbb{E}[X]))(X - \mathbb{E}[X])\big] \;=\; \mathrm{Cov}(X, Y) - b^*\mathrm{Var}(X) \;=\; 0 \implies b^* = \frac{\mathrm{Cov}(X, Y)}{\mathrm{Var}(X)}$$
2. 令 $\hat{Y}_{\text{lin}} := a^* + b^*X$。由正交性，$Y - \mathbb{E}[Y] = (Y - \hat{Y}_{\text{lin}}) + (\hat{Y}_{\text{lin}} - \mathbb{E}[Y])$ 中两项垂直，由勾股定理：
   $$\mathrm{Var}(Y) = \mathrm{MSE}_{\text{lin}} + \mathrm{Var}(b^*X) = \mathrm{MSE}_{\text{lin}} + \frac{\mathrm{Cov}(X,Y)^2}{\mathrm{Var}(X)} \implies \mathrm{MSE}_{\text{lin}} = \mathrm{Var}(Y)\left(1 - \frac{\mathrm{Cov}(X,Y)^2}{\mathrm{Var}(X)\mathrm{Var}(Y)}\right) = \mathrm{Var}(Y)(1 - \rho_{XY}^2)$$
   又因 $\hat{Y}_{\text{lin}} \in M_{\text{lin}} \subseteq L^2(\sigma(X))$，直接将 $W = \hat{Y}_{\text{lin}}$ 代入定理 34.7 的勾股分解公式即得：
   $$\mathbb{E}\big[(Y - \hat{Y}_{\text{lin}})^2\big] \;=\; \mathbb{E}\big[(Y - \mathbb{E}[Y\mid X])^2\big] + \mathbb{E}\big[(\mathbb{E}[Y\mid X] - \hat{Y}_{\text{lin}})^2\big] \;=\; \mathbb{E}[\mathrm{Var}(Y\mid X)] + \mathbb{E}\big[(\mathbb{E}[Y\mid X] - \hat{Y}_{\text{lin}})^2\big] \quad \blacksquare$$

#### 练习 5 解答
对任意固定整数 $n \ge 0$，由于 $N$ 与整个序列 $\{X_k\}$ 相互独立，给定 $\{N = n\}$ 时 $S_N = \sum_{k=1}^n X_k$ 退化为确定个数的独立同分布之和！因此：
$$\mathbb{E}[S_N \mid N = n] \;=\; \mathbb{E}\!\left[\sum_{k=1}^n X_k\right] \;=\; n\mu, \qquad \mathrm{Var}(S_N \mid N = n) \;=\; \mathrm{Var}\!\left(\sum_{k=1}^n X_k\right) \;=\; n\sigma^2$$
写成随机变量形式（对所有 $n=0,1,2,\dots$ 一致成立）：
$$\mathbb{E}[S_N \mid N] \;=\; N\mu, \qquad \mathrm{Var}(S_N \mid N) \;=\; N\sigma^2$$
1. 套用**塔性质**：$\mathbb{E}[S_N] = \mathbb{E}\big[\mathbb{E}[S_N \mid N]\big] = \mathbb{E}[N\mu] = \mathbb{E}[N]\cdot\mu$；
2. 套用**全方差公式**：
   $$\mathrm{Var}(S_N) \;=\; \mathbb{E}\big[\mathrm{Var}(S_N \mid N)\big] + \mathrm{Var}\big(\mathbb{E}[S_N \mid N]\big) \;=\; \mathbb{E}[N\sigma^2] + \mathrm{Var}(N\mu) \;=\; \mathbb{E}[N]\cdot\sigma^2 + \mathrm{Var}(N)\cdot\mu^2 \quad \blacksquare$$

#### 练习 6 解答要点
1. 混合分布的精确分位数函数为分段函数：
   $$F_X^{-1}(u) \;=\; \begin{cases} 0, & 0 < u \le 0.30 \\ \dfrac{u - 0.30}{0.35}, & 0.30 < u \le 0.65 \\ 2 + \dfrac{u - 0.65}{0.35}, & 0.65 < u < 1 \end{cases}$$
   注意当 $u = 0.65$ 时它精确返回平台左端点 $1$，当 $u \in (0, 0.30]$ 时全部塌缩到跳跃原子 $0$！
2. 对复合泊松和 $S_N$，由练习 5 得 $\mathbb{E}[S_N] = \lambda \mu = 4 \times 2 = 8$，且泊松分布方差 $\mathrm{Var}(N) = \lambda = 4$，故 $\mathrm{Var}(S_N) = \lambda(\sigma^2 + \mu^2) = \lambda\mathbb{E}[X_1^2] = 4(2 + 4) = 24$！

</details>
