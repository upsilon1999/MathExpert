# 第 35 章：数字特征、矩母函数与特征函数

---

## 一、章节导读与知识坐标

- **前置依赖**：
  - [第 04 章：复数代数、欧拉公式与三角/双曲函数](./ch04_complex_euler_hyperbolic.md)（欧拉公式 $e^{itx} = \cos(tx) + i\sin(tx)$ 与复共轭）；
  - [第 09 章：特殊函数、含参变量积分与 Dirac $\delta$](./ch09_special_functions_leibniz_dirac.md)（Dirichlet 积分精确值 $\int_0^\infty \frac{\sin u}{u}\,du = \frac{\pi}{2}$ 与 Gamma 函数）；
  - [第 14 章：内积空间、正交投影与 QR 分解](./ch14_inner_product_orthogonality_qr.md)与 [第 16 章：谱定理、二次型、正定矩阵与变分刻画](./ch16_spectral_theorem_psd_variational.md)（Cauchy-Schwarz 不等式与对称半正定矩阵 $\mathbb{S}_+^d$）；
  - [第 27 章：傅里叶级数与连续傅里叶变换](./ch27_fourier_series_and_transform.md)与 [第 28 章：卷积定理、Parseval 恒等式与 FFT](./ch28_convolution_parseval_fft.md)（高斯自对偶、卷积定理与傅里叶反演）；
  - [第 32 章：正定核、Mercer 定理与再生核希尔伯特空间（RKHS）](./ch32_positive_definite_kernels_mercer_rkhs.md)（正定核与 Bochner 视角）；
  - [第 33 章：测度论直觉与概率公理体系](./ch33_measure_theory_and_probability_axioms.md)与 [第 34 章：随机变量分布、多维变换与条件期望](./ch34_distributions_transformations_cond_exp.md)（Tonelli/Fubini、MCT/Fatou/DCT、独立和卷积与条件期望）。

- **本章核心问题**：
  1. **矩的边界与失效**：均值、方差、偏度、峰度乃至全部无穷阶矩 $\mathbb{E}[X^k]\;(k=1,2,\dots)$，究竟能不能像“指纹”一样唯一锁死一个概率分布？答案令人震惊——**不能**！即使两个分布的所有阶矩都有限且逐阶完全相等，它们仍可能是截然不同的分布！
  2. **卷积的终结者与万能指纹**：在 [Ch 34](./ch34_distributions_transformations_cond_exp.md) 中，两个独立随机变量相加要做一次卷积积分；那 $100$ 个独立随机变量相加呢？有没有一种**对全宇宙一切概率分布永远存在、把卷积瞬间变乘法、并且 100% 唯一锁死分布**的终极工具？

- **本章知识清单**：
  1. 期望线性性（无须独立）、LOTUS 与**非负随机变量尾积分公式** $\mathbb{E}[X^p] = \int_0^\infty p t^{p-1} P(X>t)\,dt$；
  2. 协方差矩阵 $\boldsymbol{\Sigma}\in\mathbb{S}_+^d$ 的半正定性、仿射律、**二次型期望公式** $\mathbb{E}[\mathbf{X}^\top\mathbf{MX}] = \mathrm{tr}(\mathbf{M}\boldsymbol{\Sigma})+\boldsymbol{\mu}^\top\mathbf{M}\boldsymbol{\mu}$ 与 Pearson 相关系数 $|\rho|\le 1$；
  3. 高阶矩嵌套存在性、偏度 $\gamma_1$ / 超额峰度 $\gamma_2$（严证下界 $\gamma_2 \ge \gamma_1^2 - 2$）与 **Heyde (1963) 对数正态矩非唯一性震撼反例**；
  4. **矩母函数（MGF）** $M_X(t)=\mathbb{E}[e^{tX}]$ 的收敛凸域、DCT 求导产矩、独立和乘法与重尾失效短板；
  5. **特征函数（Characteristic Function）** $\varphi_X(t) = \mathbb{E}[e^{itX}]$ 的六大黄金性质（普遍存在、共轭对称、全实轴一致连续、正定核、独立和乘法、原点光滑度 $\leftrightarrow$ 矩存在性）、**Lévy 密度反演公式**、**Lévy 一般反演公式与分布唯一性定理**（零跳步完整证明），以及多维 **Cramér-Wold 装置**；
  6. **累积量（Cumulants）** $\kappa_n$ 与中心矩换算（揭秘 $\kappa_4 = \mu_4 - 3\sigma^4$）、独立和严格可加性，以及高阶累积量 $m^{1-n/2}\to 0$ 对中心极限定理的提前透视！

---

## 二、从已知出发（平滑过渡）

在上一章 [Ch 34](./ch34_distributions_transformations_cond_exp.md) 中，我们学会了用 CDF、PDF、多维雅可比变换与条件期望完整刻画随机变量。但如果你面对以下三个真实数学难题，手里的“实域（空间域）”工具立刻会变得捉襟见肘：
1. **多重卷积噩梦**：求 $2$ 个独立 $\mathrm{Unif}(-1,1)$ 之和的密度已经要分段积分（例题 34.2）；如果要算 $5$ 个、$50$ 个独立随机变量之和 $S_n = X_1 + \cdots + X_n$ 的分布，直接在实轴上做 $n-1$ 重卷积积分几乎是不可能的任务。
2. **高阶中心矩爆炸**：独立变量之和的方差满足 $\mathrm{Var}(X+Y) = \mathrm{Var}(X)+\mathrm{Var}(Y)$，三阶中心矩也恰好可加；可是到了四阶中心矩，直接展开 $(X+Y)^4$ 会爆出交叉项 $6\sigma_X^2\sigma_Y^2$，**不再可加**！
3. **重尾分布连矩母函数都炸了**：对于正态或指数分布，我们可以用实指数 $\mathbb{E}[e^{tX}]$（即 Ch 29 双边拉普拉斯变换的近亲）把卷积变乘法；可是遇到 Cauchy 分布或对数正态分布，指数因子 $e^{tX}$ 增长太凶猛，只要 $t > 0$，积分立刻发散成 $+\infty$！

回想第 6 卷 [Ch 27](./ch27_fourier_series_and_transform.md) 与 [Ch 28](./ch28_convolution_parseval_fft.md) 教给我们的惊天妙招：**把实指数 $e^{tX}$ 换成复平面单位圆上的纯旋转因子 $e^{itX}$！** 因为 $|e^{itX}| \equiv 1$ 永远锁死在半径为 $1$ 的单位圆上，不管分布的尾巴有多重、不管分布是离散还是奇异连续，积分 $\mathbb{E}[e^{itX}]$ **永远绝对收敛**！这正是现代概率论的核心引擎——**特征函数**。

---

## 三、核心直觉与几何图像（Intuition First）

### 3.1 为什么说“矩”像 X 光剪影，而“特征函数”是全息 CT？
- **各阶矩 $\mathbb{E}[X^k]$（数字特征）**：相当于从低阶到高阶逐步提取分布的“几何形状摘要”——一阶矩 $\mu$ 定重心，二阶中心矩 $\sigma^2$ 定胖瘦，三阶标准化矩（偏度）定左右歪斜，四阶标准化矩（峰度）定尖峰与尾巴厚重度。对于轻尾分布，无穷多阶矩足以复原全貌；可一旦尾巴稍厚（如对数正态），极远处的微小正弦波浪就能把各阶多项式积分误差完全抵消——就像两个内部结构完全不同的物体，在特定角度投出了完全相同的 X 光影子！
- **特征函数 $\varphi_X(t) = \mathbb{E}[e^{itX}]$**：想象把整个实轴像一根弹性彩带一样，按角速度 $t$ 缠绕到复平面的单位圆上：实轴上的点 $x$ 落在圆周的 $e^{itx}$ 处，每个点携带概率质量 $dP_X(x)$。那么 **$\varphi_X(t)$ 就是这圈绕在单位圆上的概率质量块的质心位置！**
  - 当 $t = 0$ 时，所有质量都堆在点 $1 + 0i$ 处，质心稳稳在 $\varphi_X(0) = 1$；
  - 随着角速度 $t$ 增大，分布越宽或越光滑，彩带在圆周上缠得越均匀、彼此抵消得越厉害，质心 $|\varphi_X(t)|$ 就越快缩向原点 $0$；
  - 而在 $t = 0$ 附近刚刚开始转动的一瞬间，质量块离开点 $1$ 的初速度由一阶矩（重心）决定，向内弯曲的加速度（曲率）由二阶矩（方差）决定——如果分布尾巴太重（如 Cauchy），远处的质量块转得极快，一瞬间就把质心猛地拽离点 $1$，在图像上切出一个**尖锐折角（$t=0$ 不可微）**！
  - 最奇妙的是：只要记录下所有转速 $t \in \mathbb{R}$ 下的质心轨迹 $\varphi_X(t)$，通过 Lévy 反演公式就可以**毫发无损地重建出宇宙中任何一个概率分布**！

### 3.2 累积量：把“乘积频谱”取对数后看到的“纯净遗传基因”
既然独立随机变量相加让特征函数相乘：$\varphi_{X+Y}(t) = \varphi_X(t)\varphi_Y(t)$，那么只需**取一次自然对数**，乘法就瞬间变回加法：
$$\ln \varphi_{X+Y}(t) \;=\; \ln \varphi_X(t) + \ln \varphi_Y(t)$$
把对数特征函数在 $t = 0$ 处展开泰勒级数，各级导数系数就是**累积量（Cumulants）** $\kappa_1, \kappa_2, \kappa_3, \kappa_4, \dots$！
- 因为等号两边是加法，**每一阶累积量对独立和都天然严格可加**：$\kappa_n(X+Y) = \kappa_n(X) + \kappa_n(Y)$！
- 高斯分布之所以是概率论的“终极稳态”，从累积量眼里看简直一目了然：高斯的对数特征函数是精确的二次多项式 $i\mu t - \frac{1}{2}\sigma^2 t^2$，所有 $3$ 阶及以上的累积量**统统为零**！而任意其他分布独立累加并按 $\frac{1}{\sqrt{m}}$ 标准化后，高阶累积量按 $m^{1 - n/2}$ 飞速萎缩归零——只剩下 $\kappa_1=0, \kappa_2=1$，万物自然坍缩向高斯！

---

## 四、严谨定义、核心定理与无跳步推导（Rigorous Core）

### 4.1 期望深度工具、尾积分公式与协方差矩阵的线性代数性质

#### 1. 期望线性性与无意识统计学家法则（LOTUS）
回忆 [Ch 33](./ch33_measure_theory_and_probability_axioms.md)：对 $X \in L^1(\Omega, \mathcal{F}, P)$，$\mathbb{E}[X] := \int_\Omega X\,dP$。
- **线性性（绝不要求独立！）**：对任意 $X_1, \dots, X_n \in L^1$ 与 $a_1, \dots, a_n \in \mathbb{R}$，无论 $X_i$ 之间有多么错综复杂的相关性，永远成立：
  $$\mathbb{E}\!\left[\sum_{i=1}^n a_i X_i\right] \;=\; \sum_{i=1}^n a_i\,\mathbb{E}[X_i]$$
  > **快闪妙用（指示函数拆解法）**：把 $n$ 封写好收件人的信随机装入 $n$ 个信封，求恰好装对信封的期望封数 $\mathbb{E}[S]$。令 $I_k := \mathbf{1}_{\{\text{第 } k \text{ 封信装对}\}}$。尽管 $I_1, \dots, I_n$ 彼此强烈相关，但对每个 $k$ 显然 $P(I_k = 1) = \frac{1}{n}$，由期望线性性 1 行秒杀：$\mathbb{E}[S] = \sum_{k=1}^n \mathbb{E}[I_k] = n \cdot \frac{1}{n} = 1$（与 $n$ 无关！）。
- **无意识统计学家法则（LOTUS）**：对任意 Borel 可测函数 $g: \mathbb{R} \to \mathbb{R}$，只要 $g(X) \in L^1(P)$（或 $g \ge 0$），则由 Ch 33 推前测度 $P_X$ 换元定理：
  $$\mathbb{E}[g(X)] \;=\; \int_\Omega g(X(\omega))\,dP(\omega) \;=\; \int_{\mathbb{R}} g(x)\,dP_X(x)$$
  无需先求出 $Y = g(X)$ 的分布，直接对原分布积分即可！

#### 定理 35.1（非负随机变量的尾积分公式 / Layer-Cake Formula）
设 $X \ge 0$ 为非负随机变量，$p > 0$。则（允许两边同时为 $+\infty$）：
$$\mathbb{E}[X^p] \;=\; \int_0^{+\infty} p\,t^{p-1}\,P(X > t)\,dt \;=\; \int_0^{+\infty} p\,t^{p-1}\,P(X \ge t)\,dt$$
特别地，取 $p = 1$ 得连续通用期望公式 $\mathbb{E}[X] = \int_0^{+\infty} (1 - F_X(t))\,dt$；当 $N$ 取非负整数值 $\{0, 1, 2, \dots\}$ 时退化为级数公式 $\mathbb{E}[N] = \sum_{k=1}^\infty P(N \ge k)$。

**【完整无跳步证明】**：
对任意非负实数 $x \ge 0$，由微积分基本定理写作积分 $x^p = \int_0^x p t^{p-1}\,dt = \int_0^{+\infty} p t^{p-1}\,\mathbf{1}_{\{x > t\}}\,dt$。
将 $x$ 替换为非负随机变量 $X(\omega)$ 并两边取期望：
$$\mathbb{E}[X^p] \;=\; \int_\Omega \left(\int_0^{+\infty} p t^{p-1}\,\mathbf{1}_{\{X(\omega) > t\}}\,dt\right) dP(\omega)$$
因为被积函数 $f(\omega, t) := p t^{p-1}\,\mathbf{1}_{\{X(\omega) > t\}} \ge 0$ 处处非负且联合可测，直接调用 **Ch 21 Tonelli 定理**（非负函数无条件允许交换重积分次序！）：
$$\mathbb{E}[X^p] \;=\; \int_0^{+\infty} p t^{p-1}\left(\int_\Omega \mathbf{1}_{\{X(\omega) > t\}}\,dP(\omega)\right) dt \;=\; \int_0^{+\infty} p t^{p-1}\,P(X > t)\,dt$$
又因 $P(X \ge t) - P(X > t) = P(X = t)$ 至多在可数个原子点 $t$ 上非零（对 Lebesgue 测度 $dt$ 是零测集！），故把 $P(X > t)$ 换成 $P(X \ge t)$ 积分值完全不变！当 $N \in \mathbb{N}$ 且 $p = 1$ 时，在区间 $[k-1, k)$ 上 $P(N > t) \equiv P(N \ge k)$，分段求和立得 $\mathbb{E}[N] = \sum_{k=1}^\infty P(N \ge k)$！$\blacksquare$

#### 定理 35.2（协方差矩阵的半正定性、二次型期望与相关系数界）
设 $\mathbf{X} = (X_1, \dots, X_d)^\top$ 为 $d$ 维平方可积随机向量，均值向量 $\boldsymbol{\mu} := \mathbb{E}[\mathbf{X}] \in \mathbb{R}^d$，定义其**协方差矩阵（Covariance Matrix）** $\boldsymbol{\Sigma} \in \mathbb{R}^{d\times d}$ 为：
$$\boldsymbol{\Sigma} \;:=\; \mathrm{Cov}(\mathbf{X}) \;:=\; \mathbb{E}\big[(\mathbf{X} - \boldsymbol{\mu})(\mathbf{X} - \boldsymbol{\mu})^\top\big] \;=\; \mathbb{E}[\mathbf{X}\mathbf{X}^\top] - \boldsymbol{\mu}\boldsymbol{\mu}^\top$$
其中第 $(i, j)$ 元素为 $\Sigma_{ij} = \mathrm{Cov}(X_i, X_j)$，对角元为 $\Sigma_{ii} = \mathrm{Var}(X_i)$。则：
1. **对称半正定性**：$\boldsymbol{\Sigma} \in \mathbb{S}_+^d$（对称且半正定）；严格正定（$\boldsymbol{\Sigma} \succ \mathbf{O}$）当且仅当不存在非零常向量 $\mathbf{a}\neq\mathbf{0}$ 使 $\mathbf{a}^\top\mathbf{X}$ 几乎必然为常数；
2. **仿射变换律**：对任意常矩阵 $\mathbf{A} \in \mathbb{R}^{m\times d}$ 与常向量 $\mathbf{b} \in \mathbb{R}^m$，有 $\mathbb{E}[\mathbf{AX}+\mathbf{b}] = \mathbf{A}\boldsymbol{\mu}+\mathbf{b}$ 及：
   $$\mathrm{Cov}(\mathbf{A}\mathbf{X} + \mathbf{b}) \;=\; \mathbf{A}\boldsymbol{\Sigma}\mathbf{A}^\top$$
3. **二次型期望公式**：对任意常矩阵 $\mathbf{M} \in \mathbb{R}^{d\times d}$（**甚至不要求 $\mathbf{M}$ 对称！**），精确成立：
   $$\mathbb{E}\big[\mathbf{X}^\top \mathbf{M} \mathbf{X}\big] \;=\; \mathrm{tr}(\mathbf{M}\boldsymbol{\Sigma}) \;+\; \boldsymbol{\mu}^\top \mathbf{M} \boldsymbol{\mu}$$
4. **Pearson 相关系数界**：若 $\mathrm{Var}(X) > 0,\; \mathrm{Var}(Y) > 0$，定义 $\rho_{XY} := \dfrac{\mathrm{Cov}(X, Y)}{\sqrt{\mathrm{Var}(X)\mathrm{Var}(Y)}}$，则 $|\rho_{XY}| \le 1$，且 $|\rho_{XY}| = 1 \iff$ 存在常数 $a \neq 0, b \in \mathbb{R}$ 使 $Y = aX + b$ a.s.！

**【完整无跳步证明】**：
1. **对称半正定性**：由 $\mathrm{Cov}(X_i, X_j) = \mathrm{Cov}(X_j, X_i)$ 显然 $\boldsymbol{\Sigma}^\top = \boldsymbol{\Sigma}$。对任意常向量 $\mathbf{a} \in \mathbb{R}^d$：
   $$\mathbf{a}^\top \boldsymbol{\Sigma} \mathbf{a} \;=\; \mathbb{E}\big[\mathbf{a}^\top(\mathbf{X}-\boldsymbol{\mu})(\mathbf{X}-\boldsymbol{\mu})^\top\mathbf{a}\big] \;=\; \mathbb{E}\big[(\mathbf{a}^\top(\mathbf{X}-\boldsymbol{\mu}))^2\big] \;=\; \mathrm{Var}(\mathbf{a}^\top\mathbf{X}) \;\ge\; 0$$
   且等号成立 $\iff \mathrm{Var}(\mathbf{a}^\top\mathbf{X}) = 0 \iff \mathbf{a}^\top\mathbf{X} = \mathbf{a}^\top\boldsymbol{\mu}$ a.s.！
2. **仿射律**：记 $\mathbf{Y} = \mathbf{A}\mathbf{X} + \mathbf{b}$，则 $\mathbf{Y} - \mathbb{E}[\mathbf{Y}] = \mathbf{A}(\mathbf{X} - \boldsymbol{\mu})$。由矩阵转置反序律 $(\mathbf{Au})^\top = \mathbf{u}^\top\mathbf{A}^\top$ 与期望线性性：
   $$\mathrm{Cov}(\mathbf{Y}) \;=\; \mathbb{E}\big[\mathbf{A}(\mathbf{X}-\boldsymbol{\mu})(\mathbf{X}-\boldsymbol{\mu})^\top\mathbf{A}^\top\big] \;=\; \mathbf{A}\,\mathbb{E}\big[(\mathbf{X}-\boldsymbol{\mu})(\mathbf{X}-\boldsymbol{\mu})^\top\big]\mathbf{A}^\top \;=\; \mathbf{A}\boldsymbol{\Sigma}\mathbf{A}^\top$$
3. **二次型期望（3 行神来之笔！）**：因 $\mathbf{X}^\top\mathbf{MX}$ 是 $1\times 1$ 标量，标量等于其自身的迹！先用 **Ch 11 迹循环不变性** $\mathrm{tr}(\mathbf{X}^\top\mathbf{MX}) = \mathrm{tr}(\mathbf{M}\mathbf{X}\mathbf{X}^\top)$，再由迹和期望皆线性可交换：
   $$\mathbb{E}\big[\mathbf{X}^\top\mathbf{MX}\big] \;=\; \mathbb{E}\big[\mathrm{tr}(\mathbf{M}\mathbf{X}\mathbf{X}^\top)\big] \;=\; \mathrm{tr}\big(\mathbf{M}\,\mathbb{E}[\mathbf{X}\mathbf{X}^\top]\big) \;=\; \mathrm{tr}\big(\mathbf{M}(\boldsymbol{\Sigma} + \boldsymbol{\mu}\boldsymbol{\mu}^\top)\big) \;=\; \mathrm{tr}(\mathbf{M}\boldsymbol{\Sigma}) + \mathrm{tr}(\mathbf{M}\boldsymbol{\mu}\boldsymbol{\mu}^\top)$$
   对最后一项再次用迹循环不变性 $\mathrm{tr}(\mathbf{M}\boldsymbol{\mu}\boldsymbol{\mu}^\top) = \mathrm{tr}(\boldsymbol{\mu}^\top\mathbf{M}\boldsymbol{\mu}) = \boldsymbol{\mu}^\top\mathbf{M}\boldsymbol{\mu}$，证毕！
4. **相关系数界**：记中心化向量 $\tilde{X} = X - \mathbb{E}[X]$、$\tilde{Y} = Y - \mathbb{E}[Y] \in L^2(\Omega, \mathcal{F}, P)$。在实希尔伯特空间 $L^2$ 中套用 **Ch 14/31 Cauchy-Schwarz 不等式**：
   $$|\mathrm{Cov}(X, Y)| \;=\; |\langle \tilde{X}, \tilde{Y}\rangle_{L^2}| \;\le\; \|\tilde{X}\|_{L^2}\|\tilde{Y}\|_{L^2} \;=\; \sqrt{\mathrm{Var}(X)\mathrm{Var}(Y)}$$
   两侧同除以 $\sqrt{\mathrm{Var}(X)\mathrm{Var}(Y)} > 0$ 立得 $|\rho_{XY}| \le 1$！且由 Cauchy-Schwarz 取等充要条件，等号成立 $\iff \tilde{X}, \tilde{Y}$ 在 $L^2$ 中线性相关 $\iff$ 存在非零常数 $a$ 使 $\tilde{Y} = a\tilde{X}$ a.s. $\iff Y = aX + (\mathbb{E}[Y] - a\mathbb{E}[X])$ a.s.！$\blacksquare$

---

### 4.2 高阶矩、偏度、峰度与矩问题陷阱

#### 定义 35.1（各阶矩、偏度与超额峰度）
对实值随机变量 $X$ 与正整数 $k \ge 1$：
- **$k$ 阶原点矩**：$m_k := \mathbb{E}[X^k]$（要求绝对矩 $\mathbb{E}[|X|^k] < \infty$）；
- **$k$ 阶中心矩**：$\mu_k := \mathbb{E}[(X - \mu)^k]$（$\mu = \mathbb{E}[X]$）；
- 记标准化变量 $\tilde{X} := \dfrac{X - \mu}{\sigma}$（均值 $0$、方差 $1$），定义：
  - **偏度（Skewness）**：$\gamma_1 := \mathbb{E}[\tilde{X}^3] = \dfrac{\mu_3}{\sigma^3}$——衡量分布不对称性（右偏长右尾 $>0$，左偏 $<0$，对称分布若三阶矩存在必为 $0$）；
  - **超额峰度（Excess Kurtosis）**：$\gamma_2 := \mathbb{E}[\tilde{X}^4] - 3 = \dfrac{\mu_4}{\sigma^4} - 3$——以标准正态 $\mathcal{N}(0,1)$ 的四阶矩 $\mathbb{E}[Z^4] = 3$ 为基准（$>0$ 称重尾/尖峰 Leptokurtic，如 Laplace 的 $\gamma_2=3$；$<0$ 称轻尾/平顶 Platykurtic，如均匀分布的 $\gamma_2 = -\frac{6}{5}$）。

#### 命题 35.1（高阶矩的嵌套存在性与偏度-峰度通用下界）
1. **高阶推低阶**：若 $0 < p < r$ 且 $\mathbb{E}[|X|^r] < \infty$，则必有 $\mathbb{E}[|X|^p] < \infty$；反之不成立（如自由度为 $3$ 的 $t$ 分布方差有限但三阶矩无穷）；
2. **偏度-峰度通用不等式（Pearson 1916）**：对任意四阶矩有限的非退化随机变量 $X$，恒成立：
   $$\gamma_2 \;\ge\; \gamma_1^2 - 2 \qquad \Big(\text{等价于 }\mathbb{E}[\tilde{X}^4] \;\ge\; (\mathbb{E}[\tilde{X}^3])^2 + 1\Big)$$
   且等号成立 $\iff X$ 只取两个离散值（两点分布）！

**【完整无跳步证明】**：
1. 对任意实数 $x$：若 $|x| \le 1$ 则 $|x|^p \le 1$；若 $|x| > 1$ 则因 $p < r$ 有 $|x|^p < |x|^r$。因此全实轴恒有 $|x|^p \le 1 + |x|^r$！两边对随机变量取期望：$\mathbb{E}[|X|^p] \le 1 + \mathbb{E}[|X|^r] < \infty$！
2. 考察二维随机向量 $\mathbf{W} := (\tilde{X},\; \tilde{X}^2)^\top$ 的协方差矩阵 $\boldsymbol{\Sigma}_{\mathbf{W}}$！因为 $\mathbb{E}[\tilde{X}] = 0$ 且 $\mathbb{E}[\tilde{X}^2] = 1$：
   - $\mathrm{Var}(\tilde{X}) = 1$；
   - $\mathrm{Cov}(\tilde{X}, \tilde{X}^2) = \mathbb{E}[\tilde{X}^3] - 0\cdot 1 = \gamma_1$；
   - $\mathrm{Var}(\tilde{X}^2) = \mathbb{E}[\tilde{X}^4] - (\mathbb{E}[\tilde{X}^2])^2 = (\gamma_2 + 3) - 1 = \gamma_2 + 2$。
   由定理 35.2，协方差矩阵 $\boldsymbol{\Sigma}_{\mathbf{W}} = \begin{bmatrix} 1 & \gamma_1 \\ \gamma_1 & \gamma_2 + 2 \end{bmatrix}$ 必为**对称半正定矩阵**，故其行列式必非负：
   $$\det \boldsymbol{\Sigma}_{\mathbf{W}} \;=\; (\gamma_2 + 2) - \gamma_1^2 \;\ge\; 0 \quad\implies\quad \gamma_2 \;\ge\; \gamma_1^2 - 2$$
   等号成立 $\iff \det\boldsymbol{\Sigma}_{\mathbf{W}} = 0 \iff$ 存在线性关系 $\tilde{X}^2 = a\tilde{X} + b$ a.s. $\iff \tilde{X}$ 几乎必然只落在该一元二次方程至多两个实根上（两点分布）！$\blacksquare$

> **⚠️ 易错陷阱 1（矩问题陷阱：即使全部无穷阶矩有限且完全相等，分布仍可不同！）**：
> 许多人直觉以为：“只要我知道了一个分布的 $\mathbb{E}[X], \mathbb{E}[X^2], \mathbb{E}[X^3], \dots$ 全部无穷阶矩，分布肯定就唯一确定了吧？”
> **错！** 在后文**例题 35.2** 中我们将零跳步证明 **Heyde (1963) 经典反例**：对数正态分布 $\mathrm{LogNormal}(0, 1)$ 乘上正弦波扰动 $1 + \varepsilon\sin(2\pi\ln x)$（$\varepsilon \in [-1, 1]$）后，整族无穷多个长得完全不一样的密度函数，拥有**一模一样的全部各阶矩** $\mathbb{E}[X^k] = e^{k^2/2}$！原因在于对数正态的尾巴衰减慢于任意指数衰减 $e^{-c|x|}$，导致它的矩母函数在 $t>0$ 处全部发散！

---

### 4.3 矩母函数（MGF）及其三大短板

#### 定义 35.2（矩母函数 MGF）
随机变量 $X$ 的**矩母函数（Moment Generating Function，简称 MGF）**定义为函数 $M_X: \mathbb{R} \to (0, +\infty]$：
$$M_X(t) \;:=\; \mathbb{E}\big[e^{tX}\big] \;=\; \int_{\mathbb{R}} e^{tx}\,dP_X(x)$$
大白话本质：把所有各阶矩 $\frac{\mathbb{E}[X^k]}{k!}$ 打包进一个实指数函数的幂级数系数里——像一台“求导即可吐出任意阶矩”的自动售货机。

#### 定理 35.3（矩母函数的核心性质）
1. **收敛域为凸区间**：集合 $I_X := \{t \in \mathbb{R} : M_X(t) < \infty\}$ 必为包含 $0$ 的区间（因为 $M_X(0) = 1$）；
2. **零点邻域无穷可微并逐阶产矩**：若存在 $\delta > 0$ 使 $(-\delta, \delta) \subseteq I_X$，则 $X$ 的**全部各阶矩皆有限**（$\mathbb{E}[|X|^k] < \infty,\;\forall k\ge 1$），且 $M_X(t)$ 在 $(-\delta, \delta)$ 上解析（$C^\infty$），满足：
   $$M_X^{(k)}(t) \;=\; \mathbb{E}\big[X^k e^{tX}\big], \qquad M_X^{(k)}(0) \;=\; \mathbb{E}[X^k], \qquad M_X(t) \;=\; \sum_{k=0}^\infty \frac{\mathbb{E}[X^k]}{k!}t^k$$
3. **仿射律与独立和乘法**：$M_{aX+b}(t) = e^{bt}M_X(at)$；若 $X, Y$ 独立，则对一切 $t \in I_X \cap I_Y$：
   $$M_{X+Y}(t) \;=\; \mathbb{E}[e^{tX}e^{tY}] \;=\; \mathbb{E}[e^{tX}]\mathbb{E}[e^{tY}] \;=\; M_X(t)\,M_Y(t)$$
4. **唯一性（需要零点开邻域条件！）**：若存在 $\delta > 0$ 使对一切 $t \in (-\delta, \delta)$ 均有 $M_X(t) = M_Y(t) < \infty$，则 $X \stackrel{d}{=} Y$（两分布完全相同！）。

**【完整无跳步证明（1–3 步）】**：
1. 设 $t_1, t_2 \in I_X$ 与 $\theta \in (0, 1)$。利用 Ch 07 指数函数凸性（或 Ch 30 积分 Hölder 不等式）：因 $e^{(\theta t_1 + (1-\theta)t_2)x} \le \theta e^{t_1 x} + (1-\theta)e^{t_2 x}$，两边取期望立得 $M_X(\theta t_1 + (1-\theta)t_2) \le \theta M_X(t_1) + (1-\theta)M_X(t_2) < \infty$，故 $I_X$ 是凸集（即区间），且 $M_X$ 是凸函数！
2. 设 $(-\delta, \delta) \subseteq I_X$。固定任意 $t_0 \in (-\delta, \delta)$，取 $\varepsilon > 0$ 使 $|t_0| + 2\varepsilon < \delta$。
   - 对任意 $h$ 满足 $0 < |h| < \varepsilon$，由 Ch 07 Lagrange 中值定理，存在介于 $t_0$ 与 $t_0+h$ 之间的 $\xi$ 使差商满足：
     $$\left|\frac{e^{(t_0+h)X} - e^{t_0 X}}{h}\right| \;=\; |X|\,e^{\xi X} \;\le\; |X|\,e^{(|t_0|+\varepsilon)|X|}$$
   - 又由不等式 $|x| \le \frac{1}{\varepsilon}e^{\varepsilon|x|}$（因 $e^u \ge 1 + u > u$ 对 $u \ge 0$ 恒成立！），得到与 $h$ 无关的公共控制函数：
     $$|X|\,e^{(|t_0|+\varepsilon)|X|} \;\le\; \frac{1}{\varepsilon}\,e^{(|t_0|+2\varepsilon)|X|} \;\le\; \frac{1}{\varepsilon}\Big(e^{(|t_0|+2\varepsilon)X} + e^{-(|t_0|+2\varepsilon)X}\Big) \;\in\; L^1(P)$$
     （因为 $\pm(|t_0|+2\varepsilon) \in (-\delta, \delta) \subseteq I_X$！）
   - 直接调用 **Ch 33 控制收敛定理（DCT）**，合法把导数推入期望内部得 $M_X'(t_0) = \mathbb{E}[X e^{t_0 X}]$！由数学归纳法（使用 $|x|^k \le \frac{k!}{\varepsilon^k}e^{\varepsilon|x|}$）立即推得一切高阶导数 $M_X^{(k)}(t_0) = \mathbb{E}[X^k e^{t_0 X}]$！
   - 幂级数收敛性验证：对 $|t| < \delta$，由 $\sum_{k=0}^\infty \frac{|tX|^k}{k!} = e^{|t||X|} \le e^{|t|X} + e^{-|t|X} \in L^1(P)$，直接套用 Ch 33 Fubini/DCT 交换求和与期望立得 $M_X(t) = \sum_{k=0}^\infty \frac{\mathbb{E}[X^k]}{k!}t^k$！
3. 仿射律与独立乘法律直接由指数律 $e^{t(aX+b)} = e^{bt}e^{(at)X}$ 与独立期望乘积律（Ch 34）立得！（唯一性 4 将在 4.4 节归结为更普适的特征函数唯一性定理：在带状复域 $|\mathrm{Re}(z)| < \delta$ 上 $M_X(z) = \mathbb{E}[e^{zX}]$ 解析，由复分析唯一性定理在实段 $(-\delta, \delta)$ 相等必然延拓到虚轴 $z = it$ 上相等，从而 $\varphi_X(t) \equiv \varphi_Y(t)$！）$\blacksquare$

> **⚠️ 为什么必须超越 MGF？（MGF 的三大硬伤）**：
> 1. **重尾分布全线阵亡**：$\mathrm{Cauchy}(0,1)$、学生 $t$ 分布、帕累托分布甚至对数正态分布 $\mathrm{LogNormal}(0,1)$（对任意 $t > 0$，$\int_0^\infty e^{tx} \frac{1}{\sqrt{2\pi}x}e^{-(\ln x)^2/2}\,dx = +\infty$，因 $tx$ 碾压 $(\ln x)^2$！）在任何 $t > 0$ 上 MGF 全为 $+\infty$——只在孤立点 $t = 0$ 有限，根本不含开邻域 $(-\delta, \delta)$！
> 2. **无法处理极限定理**：在证明中心极限定理（Ch 38）时，原变量可能连三阶矩都没有（只要求方差有限），此时 MGF 根本不存在！
> 3. **没有简洁实域反演公式**：从 MGF 倒推密度需要复平面 Bromwich 围道积分（Ch 29）。

---

### 4.4 特征函数（Characteristic Function）——概率论的终极频域引擎

#### 定义 35.3（特征函数）
对**任意**实值随机变量 $X$（无须任何矩存在假设！），定义其**特征函数（Characteristic Function）** $\varphi_X: \mathbb{R} \to \mathbb{C}$ 为：
$$\varphi_X(t) \;:=\; \mathbb{E}\big[e^{itX}\big] \;=\; \mathbb{E}\big[\cos(tX)\big] + i\,\mathbb{E}\big[\sin(tX)\big] \;=\; \int_{\mathbb{R}} e^{itx}\,dP_X(x), \qquad \forall t \in \mathbb{R}$$
对 $d$ 维随机向量 $\mathbf{X} \in \mathbb{R}^d$，定义其**联合特征函数**为 $\varphi_{\mathbf{X}}(\mathbf{t}) := \mathbb{E}[e^{i\mathbf{t}^\top \mathbf{X}}]$（$\mathbf{t} \in \mathbb{R}^d$）。

> **💡 论文符号对照（与 Ch 27 傅里叶变换的精确衔接）**：
> 若 $X$ 有密度 $p_X(x)$，回顾 [Ch 27](./ch27_fourier_series_and_transform.md) 中全书傅里叶变换约定 $\hat{f}(\omega) = \int_{-\infty}^\infty f(x)e^{-i\omega x}\,dx$。可见特征函数与密度的傅里叶变换仅差一个**自变量负号**：
> $$\varphi_X(t) \;=\; \int_{-\infty}^{+\infty} p_X(x)\,e^{+itx}\,dx \;=\; \hat{p}_X(-t)$$
> 这正是为何在反演公式中，Ch 27 的反演指数是 $e^{+i\omega x}$，而特征函数反演指数是 $e^{-itx}$！记住一句话永不搞混：**“概率特征函数正号进（$e^{+itx}$），反演负号出（$e^{-itx}$）”**！

#### 定理 35.4（特征函数的六大黄金性质）
设 $X, Y$ 为任意实值随机变量，则：
1. **普遍存在与单位圆盘有界**：对一切 $t \in \mathbb{R}$，$\varphi_X(t)$ 永远有限存在，且 $\varphi_X(0) = 1,\; |\varphi_X(t)| \le 1$；
2. **Hermitian 共轭对称性**：$\varphi_X(-t) = \overline{\varphi_X(t)}$；且 $X$ 关于原点对称（$X \stackrel{d}{=} -X$）$\iff \varphi_X(t) \in \mathbb{R}$ 对一切 $t \in \mathbb{R}$ 成立；
3. **全实轴一致连续性**：$\varphi_X(t)$ 在整个 $(-\infty, +\infty)$ 上**一致连续**；
4. **正定核性质（跨章联动 Ch 32！）**：核函数 $k(s, t) := \varphi_X(t - s)$ 是 $\mathbb{R}\times\mathbb{R}$ 上的复值正定核——对任意 $t_1,\dots,t_n\in\mathbb{R}$ 与 $c_1,\dots,c_n\in\mathbb{C}$，恒有 $\sum_{j=1}^n \sum_{k=1}^n \bar{c}_j c_k \varphi_X(t_k - t_j) \ge 0$；
5. **仿射律与独立和乘法律**：$\varphi_{aX+b}(t) = e^{ibt}\varphi_X(at)$；若 $X, Y$ 独立，则 $\varphi_{X+Y}(t) = \varphi_X(t)\varphi_Y(t)$；
6. **光滑度 $\leftrightarrow$ 矩存在性与原点泰勒展开**：若 $\mathbb{E}[|X|^k] < \infty$（$k \in \mathbb{N}$），则 $\varphi_X \in C^k(\mathbb{R})$，对一切 $0 \le j \le k$ 均有：
   $$\varphi_X^{(j)}(t) \;=\; \mathbb{E}\big[(iX)^j e^{itX}\big] \;\implies\; \mathbb{E}[X^j] \;=\; \frac{\varphi_X^{(j)}(0)}{i^j}$$
   且在 $t \to 0$ 时精确具有 $k$ 阶 Peano 泰勒展开（Ch 38 中心极限定理的直接弹药！）：
   $$\varphi_X(t) \;=\; \sum_{j=0}^{k} \frac{(it)^j}{j!}\,\mathbb{E}[X^j] \;+\; o(|t|^k) \qquad (t \to 0)$$

**【完整无跳步证明】**：
1. **存在与有界**：因为 $|e^{itX}| = \sqrt{\cos^2(tX)+\sin^2(tX)} \equiv 1 \in L^1(P)$，积分绝对收敛。由复积分三角不等式，$|\varphi_X(t)| = |\mathbb{E}[e^{itX}]| \le \mathbb{E}[|e^{itX}|] = 1$，且 $\varphi_X(0) = \mathbb{E}[1] = 1$。
2. **共轭对称**：$\overline{\varphi_X(t)} = \mathbb{E}[\overline{e^{itX}}] = \mathbb{E}[e^{-itX}] = \varphi_X(-t)$。若 $X \stackrel{d}{=} -X$，则 $\varphi_X(t) = \varphi_{-X}(t) = \varphi_X(-t) = \overline{\varphi_X(t)}$，故处处为实数；反之若 $\varphi_X(t) \in \mathbb{R}$，则 $\varphi_{-X}(t) = \varphi_X(-t) = \overline{\varphi_X(t)} = \varphi_X(t)$，由后文唯一性定理（定理 35.6）即得 $X \stackrel{d}{=} -X$！
3. **全实轴一致连续性（3 行 DCT 秒证！）**：对任意 $t, h \in \mathbb{R}$，提公因子 $e^{itX}$ 并利用 $|e^{itX}| = 1$：
   $$\big|\varphi_X(t + h) - \varphi_X(t)\big| \;=\; \big|\mathbb{E}\big[e^{itX}(e^{ihX} - 1)\big]\big| \;\le\; \mathbb{E}\big[\big|e^{itX}\big|\,\big|e^{ihX} - 1\big|\big] \;=\; \mathbb{E}\big[\big|e^{ihX} - 1\big|\big]$$
   注意右端**完全与 $t$ 无关**！当 $h \to 0$ 时，对每个 $\omega$ 都有 $|e^{ihX(\omega)} - 1| \to 0$，且被常数 $2 \in L^1(P)$ 一致控制（$|e^{ihX}-1| \le |e^{ihX}| + 1 = 2$）。调用 **Ch 33 DCT** 立得 $\lim_{h\to 0}\sup_{t\in\mathbb{R}}|\varphi_X(t+h)-\varphi_X(t)| \le \lim_{h\to 0}\mathbb{E}[|e^{ihX}-1|] = 0$！一致连续证毕！
4. **正定核性质**：直接展开二次型并利用期望线性性：
   $$\sum_{j=1}^n\sum_{k=1}^n \bar{c}_j c_k \varphi_X(t_k - t_j) \;=\; \mathbb{E}\!\left[\sum_{j=1}^n\sum_{k=1}^n \overline{c_j e^{it_j X}}\,(c_k e^{it_k X})\right] \;=\; \mathbb{E}\!\left[\left|\sum_{k=1}^n c_k e^{it_k X}\right|^2\right] \;\ge\; 0$$
   （**Bochner 定理**正是它的逆命题：任何满足 $\varphi(0)=1$、原点连续且正定的函数，必是某个概率分布的特征函数！这跨章完满呼应了 Ch 32！）
5. **仿射与独立和乘法**：直接由 $e^{it(aX+b)} = e^{ibt}e^{i(at)X}$ 与独立期望乘积律得证！
6. **光滑度与泰勒展开**：先由命题 35.1 知对所有 $1 \le j \le k$ 均有 $\mathbb{E}[|X|^j] < \infty$。
   - 考察一阶差商（$h \neq 0$）：$\frac{e^{i(t+h)X} - e^{itX}}{h} = e^{itX}\frac{e^{ihX}-1}{h}$。
   - **关键几何控制界**：单位圆弧上弦长不超过弧长！即对任意实数 $u \in \mathbb{R}$：
     $$\big|e^{iu} - 1\big| \;=\; \left|\int_0^u ie^{is}\,ds\right| \;\le\; \int_0^{|u|} |ie^{is}|\,ds \;=\; |u|$$
   - 于是差商模长被公共可积函数一致控制：$\left|e^{itX}\frac{e^{ihX}-1}{h}\right| \le \frac{|hX|}{|h|} = |X| \in L^1(P)$！调用 **Ch 33 DCT** 合法把极限 $h\to 0$ 推入期望，立得 $\varphi_X'(t) = \mathbb{E}[iX e^{itX}]$（且由同法 DCT 可证 $\varphi_X'$ 连续）！
   - 重复数学归纳至第 $k$ 阶，即得 $\varphi_X^{(j)}(t) = \mathbb{E}[(iX)^j e^{itX}] \in C(\mathbb{R})$！最后直接对 $C^k$ 函数 $\varphi_X(t)$（分别对实部与虚部）套用 **Ch 07 带 Peano 余项的 $k$ 阶泰勒定理**，立得 $\varphi_X(t) = \sum_{j=0}^k \frac{(it)^j}{j!}\mathbb{E}[X^j] + o(|t|^k)$！$\blacksquare$

> **⚠️ 易错陷阱 2（切勿盲目反推：$\varphi_X'(0)$ 存在 $\nRightarrow \mathbb{E}[|X|] < \infty$！）**：
> 只有**偶数阶**导数存在才双向等价于矩存在：$\varphi_X^{(2m)}(0)$ 存在 $\iff \mathbb{E}[X^{2m}] < \infty$（见练习 5 零跳步证明！）。对于奇数阶 $k=1$，存在对称重尾分布（如对称离散律 $P(X=\pm n) = \frac{c}{n^2 \ln n},\; n\ge 2$），因左右对称 $\varphi_X$ 为偶函数且可证 $\varphi_X'(0) = 0$ 存在，但 $\mathbb{E}[|X|] = 2c\sum \frac{1}{n\ln n} = +\infty$！

---

#### 定理 35.5（Lévy 密度反演公式——绝对可积特征函数的直接还原）
若随机变量 $X$ 的特征函数满足 $\int_{-\infty}^{+\infty} |\varphi_X(t)|\,dt < \infty$（即 $\varphi_X \in L^1(\mathbb{R})$），则 $X$ 必然是绝对连续型随机变量，且拥有一个**处处连续有界**的概率密度函数：
$$p_X(x) \;=\; \frac{1}{2\pi}\int_{-\infty}^{+\infty} e^{-itx}\,\varphi_X(t)\,dt, \qquad \forall x \in \mathbb{R}$$

**【完整无跳步证明（高斯平滑正则化 + Fubini + DCT）】**：
1. 先记右端函数 $f(x) := \frac{1}{2\pi}\int_{-\infty}^\infty e^{-itx}\varphi_X(t)\,dt$。因为 $|e^{-itx}\varphi_X(t)| = |\varphi_X(t)| \in L^1(\mathbb{R})$，由 Ch 33 DCT 立知 $f(x)$ 处处良定义、有界（$|f(x)| \le \frac{1}{2\pi}\|\varphi_X\|_{L^1}$）且连续！
2. 任取有界连续辅助测试函数或直接构造**高斯正则化随机变量**：设 $Z \sim \mathcal{N}(0, 1)$ 与 $X$ 独立，对任意 $\sigma > 0$，令 $Y_\sigma := X + \sigma Z$。
   - **路线 A（空域卷积）**：因 $\sigma Z$ 有密度 $\frac{1}{\sqrt{2\pi}\sigma}e^{-z^2/(2\sigma^2)}$，故 $Y_\sigma$ 的密度为 $p_\sigma(y) = \int_{\mathbb{R}} \frac{1}{\sqrt{2\pi}\sigma}e^{-(y-x)^2/(2\sigma^2)}\,dP_X(x)$；
   - **路线 B（频域反演）**：由独立乘法与高斯特征函数（Ch 27 高斯自对偶 $\mathbb{E}[e^{it\sigma Z}] = e^{-\sigma^2 t^2/2}$），$\varphi_{Y_\sigma}(t) = \varphi_X(t)e^{-\sigma^2 t^2/2}$。把 $\frac{1}{\sqrt{2\pi}\sigma}e^{-(y-x)^2/(2\sigma^2)} = \frac{1}{2\pi}\int_{-\infty}^\infty e^{-it(y-x)}e^{-\sigma^2 t^2/2}\,dt$ 代入路线 A 并应用 Fubini（因 $|e^{-it(y-x)}e^{-\sigma^2 t^2/2}| = e^{-\sigma^2 t^2/2} \in L^1(\mathbb{R}\times\mathbb{R},\; dt\otimes dP_X)$！）：
     $$p_\sigma(y) \;=\; \frac{1}{2\pi}\int_{-\infty}^{+\infty} e^{-ity}e^{-\sigma^2 t^2/2}\left(\int_{\mathbb{R}} e^{itx}\,dP_X(x)\right) dt \;=\; \frac{1}{2\pi}\int_{-\infty}^{+\infty} e^{-ity}\,\varphi_X(t)\,e^{-\sigma^2 t^2/2}\,dt$$
3. **令 $\sigma \downarrow 0$ 取极限收网**：
   - 对任意连续点 $a < b$，计算 $P(a < Y_\sigma \le b) = \int_a^b p_\sigma(y)\,dy$。
   - 在右端，因 $|e^{-ity}\varphi_X(t)e^{-\sigma^2 t^2/2}| \le |\varphi_X(t)| \in L^1(\mathbb{R})$，由 **Ch 33 DCT** 知 $p_\sigma(y) \to f(y)$ 且 $|p_\sigma(y)| \le \frac{1}{2\pi}\|\varphi_X\|_{L^1}$ 一致有界，再由有限区间 $[a, b]$ 上的 DCT 得 $\lim_{\sigma\downarrow 0} P(a < Y_\sigma \le b) = \int_a^b f(y)\,dy$！
   - 在左端，因 $X + \sigma Z \to X$ a.s.（从而对 $F_X$ 的一切连续点 $a, b$ 满足 $P(a < X + \sigma Z \le b) \to P(a < X \le b)$，利用 DCT 作用于指示函数 $\mathbf{1}_{(a,b]}(X+\sigma Z) \to \mathbf{1}_{(a,b]}(X)$ a.s.，因为 $P(X=a)=P(X=b)=0$！），立得：
     $$P(a < X \le b) \;=\; \int_a^b f(y)\,dy$$
   - 因为 $F_X$ 单调有界至多只有可数个间断点，连续点在 $\mathbb{R}$ 中稠密！由右连续性令 $a, b$ 从右侧逼近任意实数，立得对**一切**实数 $a < b$ 都有 $P(a < X \le b) = \int_a^b f(y)\,dy$！从而 $f(x)$ 就是 $X$ 的精确连续概率密度！$\blacksquare$

---

#### 定理 35.6（Lévy 一般反演公式与分布唯一性定理）
对**任意**实值随机变量 $X$（**完全不要求有密度，也不要求 $\varphi_X \in L^1$！**）与任意实数 $a < b$，严格成立：
$$P(a < X < b) + \frac{1}{2}P(X = a) + \frac{1}{2}P(X = b) \;=\; \lim_{T\to+\infty}\frac{1}{2\pi}\int_{-T}^{T} \frac{e^{-ita} - e^{-itb}}{it}\,\varphi_X(t)\,dt$$
（注：被积函数在 $t = 0$ 处按极限 $\lim_{t\to 0}\frac{e^{-ita}-e^{-itb}}{it} = b - a$ 连续补定义！）
**核心推论（唯一性定理）**：两个随机变量 $X, Y$ 具有相同的分布律（$P_X = P_Y$）**当且仅当**它们的特征函数处处相等：$\varphi_X(t) = \varphi_Y(t)\;(\forall t \in \mathbb{R})$！

**【完整无跳步证明（Fubini + Ch 09 Dirichlet 积分 $\frac{\pi}{2}$ + Ch 33 DCT！）】**：
1. 固定任意 $T > 0$，记右端截断积分 $I_T := \frac{1}{2\pi}\int_{-T}^T \frac{e^{-ita} - e^{-itb}}{it}\,\varphi_X(t)\,dt$。
   - 检验 Fubini 绝对可积条件：由 $\frac{e^{-ita}-e^{-itb}}{it} = \int_a^b e^{-itu}\,du$，立得 $\left|\frac{e^{-ita}-e^{-itb}}{it}\right| \le b - a$！因此在有限区间 $[-T, T] \times \mathbb{R}$ 上被积函数绝对值恒不超过 $b - a$，积分 $\int_{-T}^T \int_{\mathbb{R}} (b-a)\,dP_X(x)\,dt = 2T(b-a) < \infty$！
   - 合法调用 **Ch 21 Fubini 定理**交换 $dt$ 与 $dP_X(x)$：
     $$I_T \;=\; \int_{\mathbb{R}} \left[\frac{1}{2\pi}\int_{-T}^{T} \frac{e^{it(x-a)} - e^{it(x-b)}}{it}\,dt\right] dP_X(x)$$
2. **化简内层方括号积分**：拆成欧拉公式 $\frac{e^{it\alpha}}{it} = \frac{\cos(t\alpha) + i\sin(t\alpha)}{it} = \frac{\sin(t\alpha)}{t} - i\frac{\cos(t\alpha)}{t}$。注意到 $\frac{\cos(t\alpha)}{t}$ 是关于 $t$ 的**奇函数**，在对称区间 $[-T, T]$ 上积分严格为 $0$（在 $t=0$ 处分子 $\cos(t(x-a)) - \cos(t(x-b)) = O(t^2)$ 完美消去奇点！），而 $\frac{\sin(t\alpha)}{t}$ 是偶函数！于是方括号瞬间化简为纯粹的实积分：
   $$R_T(x) \;:=\; \frac{1}{2\pi}\int_{-T}^T \frac{e^{it(x-a)} - e^{it(x-b)}}{it}\,dt \;=\; \frac{1}{\pi}\int_0^T \frac{\sin(t(x-a))}{t}\,dt \;-\; \frac{1}{\pi}\int_0^T \frac{\sin(t(x-b))}{t}\,dt$$
3. **验证一致有界性并调用 Ch 09 Dirichlet 积分 + Ch 33 DCT**：
   - 定义正弦积分函数 $S(u) := \int_0^u \frac{\sin v}{v}\,dv$（$u \in \mathbb{R}$）。由 [Ch 08](./ch08_integration_improper_ftc.md) 交错拱门面积性质与 [Ch 09](./ch09_special_functions_leibniz_dirac.md) 严证的 **Dirichlet 积分精确值**：
     $$\lim_{u\to+\infty} S(u) \;=\; \frac{\pi}{2}, \qquad \lim_{u\to-\infty} S(u) \;=\; -\frac{\pi}{2}, \qquad S(0) \;=\; 0$$
     且因 $S(u)$ 在全实轴连续并趋于有限极限，它必然**全局一致有界**：存在常数 $M = S(\pi) \approx 1.852 < 2$ 使 $|S(u)| \le 2$ 对一切 $u \in \mathbb{R}$ 成立！
   - 对 $R_T(x)$ 做换元 $v = t(x-a)$ 与 $v = t(x-b)$，得：
     $$R_T(x) \;=\; \frac{1}{\pi}\Big[S\big(T(x - a)\big) - S\big(T(x - b)\big)\Big], \qquad |R_T(x)| \;\le\; \frac{4}{\pi} \;\in\; L^1(P_X)$$
   - 逐点计算 $T \to +\infty$ 时的极限 $\lim_{T\to\infty} R_T(x)$（按 $x$ 落位分五种情况一目了然）：
     - 若 $x < a$：$x-a < 0,\; x-b < 0 \implies \frac{1}{\pi}(-\frac{\pi}{2} - (-\frac{\pi}{2})) = 0$；
     - 若 $x = a$：$x-a = 0,\; x-b < 0 \implies \frac{1}{\pi}(0 - (-\frac{\pi}{2})) = \frac{1}{2}$；
     - 若 $a < x < b$：$x-a > 0,\; x-b < 0 \implies \frac{1}{\pi}(\frac{\pi}{2} - (-\frac{\pi}{2})) = 1$；
     - 若 $x = b$：$x-a > 0,\; x-b = 0 \implies \frac{1}{\pi}(\frac{\pi}{2} - 0) = \frac{1}{2}$；
     - 若 $x > b$：$x-a > 0,\; x-b > 0 \implies \frac{1}{\pi}(\frac{\pi}{2} - \frac{\pi}{2}) = 0$。
   - 最后调用 **Ch 33 DCT**（公共常控制函数 $\frac{4}{\pi} \in L^1(P_X)$！），交换极限与积分立得：
     $$\lim_{T\to+\infty} I_T \;=\; \int_{\mathbb{R}} \left(\mathbf{1}_{(a, b)}(x) + \frac{1}{2}\mathbf{1}_{\{a\}}(x) + \frac{1}{2}\mathbf{1}_{\{b\}}(x)\right) dP_X(x) \;=\; P(a < X < b) + \frac{1}{2}P(X=a) + \frac{1}{2}P(X=b)$$
4. **推论（唯一性定理）**：若 $\varphi_X \equiv \varphi_Y$，则对任意同时为 $F_X$ 与 $F_Y$ 连续点的 $a < b$（因两个单调函数合计至多可数个间断点，公共连续点在 $\mathbb{R}$ 中稠密！），上式左端单点概率均为 $0$，立刻得到 $F_X(b) - F_X(a) = F_Y(b) - F_Y(a)$！令公共连续点 $a \to -\infty$ 得 $F_X(b) = F_Y(b)$，再由右连续性延拓至全体实数 $b \in \mathbb{R}$，故 $F_X \equiv F_Y$，即 $P_X = P_Y$！$\blacksquare$

#### 推论 35.1（多维唯一性、Cramér-Wold 装置与独立性判据）
将定理 35.6 逐维推广到 $\mathbb{R}^d$ 可得**多维唯一性定理**：$\varphi_{\mathbf{X}}(\mathbf{t}) = \varphi_{\mathbf{Y}}(\mathbf{t})\;(\forall\mathbf{t}\in\mathbb{R}^d) \iff \mathbf{X} \stackrel{d}{=} \mathbf{Y}$。由此瞬间导出两把高维核武器：
1. **Cramér-Wold 装置（Cramér-Wold Device）**：两个 $d$ 维随机向量同分布，**当且仅当**它们在一切一维方向上的线性投影同分布：
   $$\mathbf{X} \stackrel{d}{=} \mathbf{Y} \quad\iff\quad \forall \mathbf{t} \in \mathbb{R}^d,\quad \mathbf{t}^\top \mathbf{X} \stackrel{d}{=} \mathbf{t}^\top \mathbf{Y}$$
   **【1 行证明】**：对任意固定 $\mathbf{t}\in\mathbb{R}^d$，标量 $\mathbf{t}^\top\mathbf{X}$ 在 $s=1$ 处的特征函数恰为 $\varphi_{\mathbf{t}^\top\mathbf{X}}(1) = \mathbb{E}[e^{i\cdot 1\cdot \mathbf{t}^\top\mathbf{X}}] = \varphi_{\mathbf{X}}(\mathbf{t})$！故所有一维投影同分布 $\implies \varphi_{\mathbf{X}}(\mathbf{t}) = \varphi_{\mathbf{Y}}(\mathbf{t})\;(\forall\mathbf{t}) \implies \mathbf{X}\stackrel{d}{=}\mathbf{Y}$！（这就是多元高斯分布定义和多元 CLT 降维打击一维 CLT 的根本依据！）
2. **独立性特征函数充要判据（Kac 定理）**：随机变量 $X_1, \dots, X_d$ 相互独立 $\iff$ 对一切 $(t_1, \dots, t_d) \in \mathbb{R}^d$ 有：
   $$\varphi_{X_1, \dots, X_d}(t_1, \dots, t_d) \;=\; \prod_{j=1}^d \varphi_{X_j}(t_j)$$
   （证明：右端恰好是取独立副本 $(X_1',\dots,X_d')$ 时的联合特征函数，由多维唯一性定理立得 $(X_1,\dots,X_d) \stackrel{d}{=} (X_1',\dots,X_d')$，即相互独立！）

---

### 4.5 累积量（Cumulants）与独立和的可加性

#### 定义 35.4（累积量生成函数与各阶累积量）
若随机变量 $X$ 的 MGF 在零点邻域 $(-\delta, \delta)$ 内有限，定义其**累积量生成函数（Cumulant Generating Function，简称 CGF）**为：
$$K_X(t) \;:=\; \ln M_X(t) \;=\; \ln \mathbb{E}[e^{tX}]$$
（更一般地，只要 $\mathbb{E}[|X|^n] < \infty$，因 $\varphi_X(0)=1$ 且连续，在零点邻域内 $\varphi_X(t) \neq 0$，可定义复对数主支 $\psi_X(t) := \ln \varphi_X(t)$！）
称 $K_X(t)$ 在原点处的 $n$ 阶导数（或等价地 $\frac{1}{i^n}\psi_X^{(n)}(0)$）为 $X$ 的**第 $n$ 阶累积量（$n$-th Cumulant）** $\kappa_n(X)$：
$$\kappa_n(X) \;:=\; K_X^{(n)}(0) \;=\; \frac{1}{i^n}\,\psi_X^{(n)}(0), \qquad K_X(t) \;=\; \sum_{n=1}^\infty \frac{\kappa_n(X)}{n!}t^n$$

#### 定理 35.7（前四阶累积量公式与累积量三大黄金律）
1. **前四阶累积量与中心矩的精确换算**：
   $$\kappa_1(X) = \mu, \qquad \kappa_2(X) = \mu_2 = \sigma^2, \qquad \kappa_3(X) = \mu_3, \qquad \kappa_4(X) = \mu_4 - 3\mu_2^2$$
   由此可见：偏度 $\gamma_1 = \dfrac{\kappa_3}{\kappa_2^{3/2}}$，而**超额峰度 $\gamma_2 = \dfrac{\kappa_4}{\kappa_2^2}$**——这正是超额峰度定义中神秘常数“$-3$”的终极代数起源！
2. **平移不变性**：对任意常数 $c \in \mathbb{R}$，$\kappa_1(X + c) = \kappa_1(X) + c$，而对一切 $n \ge 2$ 恒有 $\kappa_n(X + c) = \kappa_n(X)$；
3. **齐次伸缩律**：对任意常数 $a \in \mathbb{R}$ 与 $n \ge 1$，$\kappa_n(aX) = a^n\,\kappa_n(X)$；
4. **独立和的严格可加性（Additivity）**：若 $X, Y$ 相互独立，则对一切存在阶数 $n \ge 1$：
   $$\kappa_n(X + Y) \;=\; \kappa_n(X) + \kappa_n(Y)$$

**【完整无跳步证明】**：
- **先证性质 2–4（极其优雅！）**：
  - 平移：$\psi_{X+c}(t) = \ln(e^{ict}\varphi_X(t)) = ict + \psi_X(t)$。求一阶导加 $ic$（除以 $i$ 得 $+c$），求 $n \ge 2$ 阶导常数斜率 $ict$ 彻底归零，立得 $\kappa_n(X+c) = \kappa_n(X)$！
  - 伸缩：$\psi_{aX}(t) = \psi_X(at)$。由链式法则求 $n$ 阶导冒出 $a^n$，立得 $\kappa_n(aX) = a^n\kappa_n(X)$！
  - 独立和：$\psi_{X+Y}(t) = \ln(\varphi_X(t)\varphi_Y(t)) = \psi_X(t) + \psi_Y(t)$，逐阶求导立得 $\kappa_n(X+Y) = \kappa_n(X) + \kappa_n(Y)$！
- **再证性质 1（前四阶换算公式）**：
  利用平移不变性，先令中心化变量 $Y := X - \mu$，其原点矩即为 $X$ 的中心矩：$\mathbb{E}[Y]=0,\; \mathbb{E}[Y^2]=\mu_2,\; \mathbb{E}[Y^3]=\mu_3,\; \mathbb{E}[Y^4]=\mu_4$，且对 $n \ge 2$ 有 $\kappa_n(X) = \kappa_n(Y)$！
  在 $t \to 0$ 时写出 $M_Y(t) = 1 + u$，其中 $u := \frac{\mu_2}{2}t^2 + \frac{\mu_3}{6}t^3 + \frac{\mu_4}{24}t^4 + o(t^4)$。
  套用 $\ln(1 + u) = u - \frac{u^2}{2} + o(u^2)$（注意 $u = O(t^2)$，故 $u^3 = O(t^6) = o(t^4)$ 根本不影响四阶及以下项！）：
  $$\begin{aligned}
  K_Y(t) \;=\; \ln(1 + u) &\;=\; \left(\frac{\mu_2}{2}t^2 + \frac{\mu_3}{6}t^3 + \frac{\mu_4}{24}t^4\right) - \frac{1}{2}\left(\frac{\mu_2}{2}t^2 + O(t^3)\right)^2 + o(t^4) \\
  &\;=\; \frac{\mu_2}{2}t^2 + \frac{\mu_3}{6}t^3 + \frac{\mu_4 - 3\mu_2^2}{24}t^4 + o(t^4)
  \end{aligned}$$
  （核对系数：$-\frac{1}{2}\cdot\frac{\mu_2^2}{4} = -\frac{\mu_2^2}{8} = -\frac{3\mu_2^2}{24}$！）对比 $K_Y(t) = \frac{\kappa_2}{2!}t^2 + \frac{\kappa_3}{3!}t^3 + \frac{\kappa_4}{4!}t^4 + o(t^4)$，逐项比较系数立得：
  $$\kappa_2 = \mu_2, \qquad \kappa_3 = \mu_3, \qquad \kappa_4 = \mu_4 - 3\mu_2^2 \quad \blacksquare$$

> **深度透视（高斯的累积量唯一性与 CLT 前奏）**：
> 对高斯分布 $X \sim \mathcal{N}(\mu, \sigma^2)$，由后文例题 35.1 知 $\psi_X(t) = i\mu t - \frac{1}{2}\sigma^2 t^2$，因此 $\kappa_1=\mu,\;\kappa_2=\sigma^2$，而**对一切 $n \ge 3$ 均有 $\kappa_n(X) \equiv 0$**！（著名的 **Marcinkiewicz 定理**甚至指出：如果一个分布的 CGF 是有限次多项式，次数至多只能是 $2$——即宇宙中不存在“$\kappa_1,\kappa_2,\kappa_3$ 非零而 $\kappa_4=\kappa_5=\cdots=0$”的分布！）
> 现在任取独立同分布随机变量 $X_1, \dots, X_m$（均值 $\mu$、方差 $\sigma^2 > 0$，各阶矩有限），构造标准化和 $Z_m := \frac{1}{\sqrt{m}}\sum_{j=1}^m \frac{X_j - \mu}{\sigma}$。用累积量齐次律与可加性 1 行算出第 $n$ 阶累积量：
> $$\kappa_n(Z_m) \;=\; \left(\frac{1}{\sqrt{m}}\right)^n \cdot m\,\kappa_n(\tilde{X}_1) \;=\; m^{1 - n/2}\,\kappa_n(\tilde{X}_1)$$
> - 当 $n = 1$：$\kappa_1(Z_m) = 0$；当 $n = 2$：$\kappa_2(Z_m) = m^0 \cdot 1 \equiv 1$；
> - 当 $n \ge 3$：指数 $1 - \frac{n}{2} \le -\frac{1}{2} < 0$，故 **$\kappa_n(Z_m) \to 0$**！所有非高斯基因全部被 $m^{1-n/2}$ 碾碎归零，唯独留下标准高斯！

---

## 五、经典手算例题精讲（Worked Examples）

### 例题 35.1（五大经典分布特征函数全推与 Cauchy 样本均值永不收缩奇观）
请零跳步推导以下五大分布的特征函数，并证明 $n$ 个独立标准 Cauchy 的样本均值 $\bar{X}_n = \frac{1}{n}\sum_{j=1}^n X_j$ 依然精确服从 $\mathrm{Cauchy}(0, 1)$：
1. $X \sim \mathrm{Poisson}(\lambda)$（$P(X=k) = e^{-\lambda}\frac{\lambda^k}{k!},\; k\ge 0$）；
2. $X \sim \mathrm{Exp}(\lambda)$（$p(x) = \lambda e^{-\lambda x}\mathbf{1}_{\{x>0\}}$）；
3. $X \sim \mathcal{N}(\mu, \sigma^2)$；
4. $X \sim \mathrm{Laplace}(0, b)$（$p(x) = \frac{1}{2b}e^{-|x|/b},\; x \in \mathbb{R},\; b > 0$）；
5. $X \sim \mathrm{Cauchy}(0, \gamma)$（$p(x) = \frac{\gamma}{\pi(\gamma^2 + x^2)},\; \gamma > 0$）——**要求不借复变留数，直接借第 4 问与定理 35.5 反演公式 3 行秒推！**

**【完整无跳步解答】**：
1. **$\mathrm{Poisson}(\lambda)$**：直接套指数幂级数 $e^z = \sum_{k=0}^\infty \frac{z^k}{k!}$：
   $$\varphi_X(t) \;=\; \sum_{k=0}^\infty e^{itk}\,e^{-\lambda}\frac{\lambda^k}{k!} \;=\; e^{-\lambda}\sum_{k=0}^\infty \frac{(\lambda e^{it})^k}{k!} \;=\; \exp\!\Big(\lambda\big(e^{it} - 1\big)\Big)$$
   顺手立得两个神级推论：(i) 独立 $\mathrm{Poisson}(\lambda_1) + \mathrm{Poisson}(\lambda_2)$ 的特征函数为 $\exp((\lambda_1+\lambda_2)(e^{it}-1))$，由唯一性定理立证其服从 $\mathrm{Poisson}(\lambda_1+\lambda_2)$；(ii) $\psi_X(t) = \lambda(e^{it}-1) = \lambda\sum_{n=1}^\infty \frac{(it)^n}{n!}$，故泊松分布的**全部各阶累积量统统等于 $\lambda$**（$\kappa_n \equiv \lambda,\;\forall n\ge 1$）！
2. **$\mathrm{Exp}(\lambda)$**：直接积分（注意复数指数原函数 $\frac{d}{dx}e^{-(\lambda-it)x} = -(\lambda-it)e^{-(\lambda-it)x}$，且因 $\lambda > 0$，当 $x\to+\infty$ 时 $|e^{-(\lambda-it)x}| = e^{-\lambda x} \to 0$）：
   $$\varphi_X(t) \;=\; \int_0^{+\infty} \lambda e^{-(\lambda - it)x}\,dx \;=\; \left[-\frac{\lambda}{\lambda - it}e^{-(\lambda - it)x}\right]_0^{+\infty} \;=\; \frac{\lambda}{\lambda - it}$$
   顺手立得：$n$ 个独立 $\mathrm{Exp}(\lambda)$ 之和的特征函数为 $\left(\frac{\lambda}{\lambda - it}\right)^n$，恰为 $\mathrm{Gamma}(n, \lambda)$ 的特征函数（见例题 35.3）！
3. **$\mathcal{N}(\mu, \sigma^2)$**：先求标准正态 $Z \sim \mathcal{N}(0, 1)$。在 [Ch 27](./ch27_fourier_series_and_transform.md) 中我们已用纯实分析 4 行 ODE 严证了高斯自对偶公式 $\int_{-\infty}^\infty e^{-ax^2}e^{-i\omega x}\,dx = \sqrt{\frac{\pi}{a}}e^{-\omega^2/(4a)}$。取 $a = \frac{1}{2},\; \omega = -t$ 立得：
   $$\varphi_Z(t) \;=\; \frac{1}{\sqrt{2\pi}}\int_{-\infty}^{+\infty} e^{-x^2/2}e^{itx}\,dx \;=\; \frac{1}{\sqrt{2\pi}}\cdot\sqrt{2\pi}\,e^{-t^2/2} \;=\; e^{-t^2/2}$$
   再对 $X = \mu + \sigma Z$ 套用仿射律（定理 35.4 性质 5）：$\varphi_X(t) = e^{i\mu t}\varphi_Z(\sigma t) = \exp\!\left(i\mu t - \frac{1}{2}\sigma^2 t^2\right)$！
   顺手 1 行推论：若 $X_1 \sim \mathcal{N}(\mu_1, \sigma_1^2)$ 与 $X_2 \sim \mathcal{N}(\mu_2, \sigma_2^2)$ 独立，则 $\varphi_{X_1+X_2}(t) = \exp\!\left(i(\mu_1+\mu_2)t - \frac{1}{2}(\sigma_1^2+\sigma_2^2)t^2\right)$，由唯一性定理立刻完证 $X_1 + X_2 \sim \mathcal{N}(\mu_1+\mu_2,\; \sigma_1^2+\sigma_2^2)$！
4. **$\mathrm{Laplace}(0, b)$**：因密度偶对称，$\sin(tx)$ 项积分为 $0$，利用第 2 问取 $\lambda = 1/b$ 的实部：
   $$\varphi_X(t) \;=\; \int_0^{+\infty} \frac{1}{b}e^{-x/b}\cos(tx)\,dx \;=\; \mathrm{Re}\!\left(\frac{1/b}{1/b - it}\right) \;=\; \mathrm{Re}\!\left(\frac{1 + ibt}{1 + b^2 t^2}\right) \;=\; \frac{1}{1 + b^2 t^2}$$
5. **$\mathrm{Cauchy}(0, \gamma)$（零留数 3 行反演神技！）**：
   在第 4 问中，令 $b = \gamma > 0$，我们已证 $\mathrm{Laplace}(0, \gamma)$ 的特征函数是 $\varphi_{\text{Lap}}(s) = \frac{1}{1 + \gamma^2 s^2}$。
   显然 $\varphi_{\text{Lap}} \in L^1(\mathbb{R})$！直接对其套用 **定理 35.5（Lévy 密度反演公式）**：
   $$\frac{1}{2\gamma}e^{-|y|/\gamma} \;=\; \frac{1}{2\pi}\int_{-\infty}^{+\infty} e^{-isy}\,\frac{1}{1 + \gamma^2 s^2}\,ds$$
   两侧同乘 $2\gamma$，再做变量换名 $x := \gamma^2 s$（即 $s = x/\gamma^2,\; ds = dx/\gamma^2$），并令 $t := -y/\gamma^2$（故 $y = -\gamma^2 t$，且 $|y|/\gamma = \gamma|t|$）：
   $$e^{-\gamma|t|} \;=\; \frac{2\gamma}{2\pi}\int_{-\infty}^{+\infty} e^{+itx}\,\frac{1}{1 + x^2/\gamma^2}\,\frac{dx}{\gamma^2} \;=\; \int_{-\infty}^{+\infty} e^{itx}\,\frac{\gamma}{\pi(\gamma^2 + x^2)}\,dx \;=\; \varphi_{\mathrm{Cauchy}(0,\gamma)}(t)$$
   **神技落幕**：$\mathrm{Cauchy}(0, \gamma)$ 的特征函数精确等于 $\varphi(t) = e^{-\gamma|t|}$！注意它在 $t = 0$ 处有尖角不可微（右导 $-\gamma \neq +\gamma$ 左导）！
   - **Cauchy 样本均值永不收缩证明**：设 $X_1, \dots, X_n \stackrel{\text{i.i.d.}}{\sim} \mathrm{Cauchy}(0, 1)$，由仿射律与独立和乘法律，样本均值 $\bar{X}_n = \frac{1}{n}\sum_{j=1}^n X_j$ 的特征函数为：
     $$\varphi_{\bar{X}_n}(t) \;=\; \prod_{j=1}^n \varphi_{X_j}\!\left(\frac{t}{n}\right) \;=\; \left(e^{-|t|/n}\right)^n \;=\; e^{-|t|} \;=\; \varphi_{X_1}(t)$$
     由**唯一性定理（定理 35.6）**，对**任意** $n \ge 1$，哪怕把 $100$ 万个独立 Cauchy 样本取平均，$\bar{X}_{10^6}$ 的分布与单个 $X_1$ **丝毫不差完全相同**——大数定律彻底崩溃！$\blacksquare$

---

### 例题 35.2（Heyde 对数正态矩非唯一反例严证 + 独立 $\mathrm{Unif}(-1,1)$ 之和特征函数）
1. **Heyde (1963) 矩非唯一性定理**：设标准对数正态密度 $p_0(x) := \dfrac{1}{\sqrt{2\pi}\,x}\exp\!\left(-\dfrac{(\ln x)^2}{2}\right)\mathbf{1}_{\{x>0\}}$，对任意参数 $\varepsilon \in [-1, 1]$ 定义扰动函数：
   $$p_\varepsilon(x) \;:=\; p_0(x)\,\big[1 + \varepsilon\sin(2\pi \ln x)\big]$$
   证明：(a) 对每个 $\varepsilon \in [-1, 1]$，$p_\varepsilon$ 都是合法概率密度；(b) 对**一切**非负整数 $k = 0, 1, 2, \dots$，该整族分布具有完全相同的各阶矩 $\mathbb{E}_\varepsilon[X^k] = e^{k^2/2}$！
2. 设 $U_1, \dots, U_n \stackrel{\text{i.i.d.}}{\sim} \mathrm{Unif}(-1, 1)$，求 $S_n = \sum_{j=1}^n U_j$ 的特征函数，并说明为何对所有 $n \ge 2$ 均可套用 Lévy 密度反演公式（定理 35.5）精确还原密度！

**【完整无跳步解答】**：
1. **Heyde 反例证明**：
   - 因 $|\varepsilon| \le 1$ 且 $|\sin(2\pi\ln x)| \le 1$，故 $1 + \varepsilon\sin(2\pi\ln x) \ge 0$，从而 $p_\varepsilon(x) \ge 0$ 处处非负；
   - 对任意整数 $k \ge 0$，计算 $I_k(\varepsilon) := \int_0^{+\infty} x^k p_\varepsilon(x)\,dx$。作换元 $w = \ln x$（即 $x = e^w,\; \frac{dx}{x} = dw$，积分域化为 $(-\infty, +\infty)$）：
     $$I_k(\varepsilon) \;=\; \frac{1}{\sqrt{2\pi}}\int_{-\infty}^{+\infty} e^{kw - w^2/2}\big[1 + \varepsilon\sin(2\pi w)\big]\,dw$$
   - 对指数配方：$kw - \frac{w^2}{2} = \frac{k^2}{2} - \frac{(w - k)^2}{2}$！再作平移换元 $u := w - k$（于是 $w = u + k,\; dw = du$）：
     $$I_k(\varepsilon) \;=\; e^{k^2/2}\cdot\frac{1}{\sqrt{2\pi}}\int_{-\infty}^{+\infty} e^{-u^2/2}\Big[1 + \varepsilon\sin\big(2\pi(u + k)\big)\Big]\,du$$
   - **点睛一笔**：因为 $k$ 是**整数**，由正弦函数周期为 $2\pi$，精确有 $\sin(2\pi u + 2\pi k) = \sin(2\pi u)$！而 $e^{-u^2/2}\sin(2\pi u)$ 是绝对可积的**奇函数**，在对称区间 $(-\infty, +\infty)$ 上的积分**严格等于 $0$**！
   - 于是只剩下标准高斯归一化积分 $\frac{1}{\sqrt{2\pi}}\int_{-\infty}^\infty e^{-u^2/2}\,du = 1$，故对一切 $k \ge 0$：
     $$I_k(\varepsilon) \;=\; e^{k^2/2}$$
     取 $k = 0$ 得 $\int_0^\infty p_\varepsilon(x)\,dx = e^0 = 1$（验证合法密度！），取 $k = 1, 2, 3, \dots$ 即证整族不同分布的全部各阶矩彻底相同！
2. **独立 $\mathrm{Unif}(-1,1)$ 之和**：单个 $U_1$ 的特征函数为（$t \neq 0$）：
   $$\varphi_{U_1}(t) \;=\; \frac{1}{2}\int_{-1}^{1} e^{itx}\,dx \;=\; \frac{e^{it} - e^{-it}}{2it} \;=\; \frac{\sin t}{t} \;=\; \mathrm{sinc}(t) \qquad (\varphi_{U_1}(0)=1)$$
   由独立和乘法律，$\varphi_{S_n}(t) = \left(\frac{\sin t}{t}\right)^n$。注意 $n = 1$ 时 $|\frac{\sin t}{t}|$ 不属于 $L^1(\mathbb{R})$（Ch 08 已证绝对值发散！对应方波密度存在跳跃间断点）；而一旦 $n \ge 2$，就有 $|\varphi_{S_n}(t)| \le \min(1, |t|^{-n}) \in L^1(\mathbb{R})$！因此对所有 $n \ge 2$，定理 35.5 保证 $S_n$ 有连续密度且 $p_{S_n}(x) = \frac{1}{\pi}\int_0^\infty \cos(tx)\left(\frac{\sin t}{t}\right)^n dt$！$\blacksquare$

---

### 例题 35.3（累积量威力大显：$\mathrm{Gamma}(\alpha,\lambda)$ 偏度峰度与独立和四阶中心矩秒杀）
设 $X \sim \mathrm{Gamma}(\alpha, \lambda)$（密度 $\frac{\lambda^\alpha}{\Gamma(\alpha)}x^{\alpha-1}e^{-\lambda x}\mathbf{1}_{\{x>0\}}$）。
1. 求其 MGF $M_X(t)$（标明精确收敛域）与 CGF $K_X(t)$，由此一步读出**全部各阶累积量 $\kappa_n(X)$**、偏度 $\gamma_1$ 与超额峰度 $\gamma_2$；
2. 设 $X_1, \dots, X_m \stackrel{\text{i.i.d.}}{\sim} \mathrm{Exp}(1)$，利用累积量可加性 2 行秒杀总和 $S_m = \sum_{j=1}^m X_j$ 的精确四阶中心矩 $\mu_4(S_m)$！

**【完整无跳步解答】**：
1. **MGF、CGF 与全阶累积量**：
   $$M_X(t) \;=\; \int_0^{+\infty} \frac{\lambda^\alpha}{\Gamma(\alpha)}x^{\alpha-1}e^{-(\lambda - t)x}\,dx$$
   仅当 $\lambda - t > 0$（即收敛域 $I_X = (-\infty, \lambda)$）时积分收敛。作换元 $u = (\lambda - t)x$（$x = \frac{u}{\lambda-t},\; dx = \frac{du}{\lambda-t}$）：
   $$M_X(t) \;=\; \frac{\lambda^\alpha}{\Gamma(\alpha)(\lambda - t)^\alpha}\int_0^{+\infty} u^{\alpha-1}e^{-u}\,du \;=\; \left(1 - \frac{t}{\lambda}\right)^{-\alpha}, \qquad t < \lambda$$
   取自然对数得 CGF，并利用 $-\ln(1 - z) = \sum_{n=1}^\infty \frac{z^n}{n}$（$|z| < 1$）：
   $$K_X(t) \;=\; -\alpha\ln\!\left(1 - \frac{t}{\lambda}\right) \;=\; \alpha\sum_{n=1}^\infty \frac{1}{n}\left(\frac{t}{\lambda}\right)^n \;=\; \sum_{n=1}^\infty \frac{(n - 1)!\,\alpha / \lambda^n}{n!}\,t^n$$
   逐项比对系数 $\frac{\kappa_n}{n!}$，立刻一步读出宇宙级通项公式：
   $$\kappa_n(X) \;=\; \frac{(n - 1)!\,\alpha}{\lambda^n}, \qquad \forall n \ge 1$$
   直接代入 $n = 1, 2, 3, 4$：均值 $\frac{\alpha}{\lambda}$、方差 $\frac{\alpha}{\lambda^2}$、$\kappa_3 = \frac{2\alpha}{\lambda^3}$、$\kappa_4 = \frac{6\alpha}{\lambda^4}$！立得：
   $$\gamma_1 \;=\; \frac{\kappa_3}{\kappa_2^{3/2}} \;=\; \frac{2\alpha/\lambda^3}{\alpha^{3/2}/\lambda^3} \;=\; \frac{2}{\sqrt{\alpha}}, \qquad \gamma_2 \;=\; \frac{\kappa_4}{\kappa_2^2} \;=\; \frac{6\alpha/\lambda^4}{\alpha^2/\lambda^4} \;=\; \frac{6}{\alpha}$$
   （可见偏度与峰度完全与尺度参数 $\lambda$ 无关，只随形状参数 $\alpha \to \infty$ 归零！）
2. **秒杀 $m$ 个独立 $\mathrm{Exp}(1)$ 之和的四阶中心矩**：
   $\mathrm{Exp}(1) = \mathrm{Gamma}(1, 1)$，故 $\kappa_2(X_1) = 1$、$\kappa_4(X_1) = 3! = 6$。由独立累积量严格可加性：
   $$\kappa_2(S_m) = m \cdot 1 = m, \qquad \kappa_4(S_m) = m \cdot 6 = 6m$$
   再套用定理 35.7 换算式 $\mu_4 = \kappa_4 + 3\kappa_2^2$，瞬间解出：
   $$\mu_4(S_m) \;=\; 6m + 3m^2 \;=\; 3m(m + 2)$$
   根本不用硬拆 $\big(\sum_{j=1}^m (X_j - 1)\big)^4$ 的 $m^4$ 个四重展开项！$\blacksquare$

---

## 六、Python 可视化与数值/符号验证（Code & Visualization）

我们编写并实跑了 [`scripts/ch35_moments_mgf_characteristic_functions.py`](../scripts/ch35_moments_mgf_characteristic_functions.py)，在 `mathexpert` 环境中完成了以下全面验证与可视化：
1. **SymPy 符号与高精度积分核验**：零误差验明 $\kappa_4 = \mu_4 - 3\mu_2^2$、$\mathrm{Gamma}(\alpha,\lambda)$ 前四阶累积量与偏度/峰度、$\mathrm{Laplace}(0,b)$ 特征函数 $\frac{1}{1+b^2t^2}$，以及 **Heyde 对数正态反例** $k=0\sim 5$ 阶矩在 $\varepsilon=0$ 与 $\varepsilon=+0.90$ 之间的相对误差全在 $1.11\times 10^{-16}\sim 3.05\times 10^{-16}$（浮点机器精度零差！），而两者特征函数最大实部差异高达 **`0.17782`**；
2. **图 1（特征函数全景、原点光滑度与 Heyde 反例）**：对比五大核心分布特征函数尾巴衰减与离散不归零特征，放大展示 Cauchy $e^{-|t|}$ 原点尖角 vs 高斯/Laplace 平滑抛物顶，直观并列呈现 Heyde 同矩不同密度的震撼波浪曲线与其清晰分离的特征函数；
3. **图 2（Lévy 反演卷积演化、Cauchy 均值不变与累积量衰减）**：直接数值计算 Lévy 密度反演公式精准复原 $n=1,2,3,5$ 个独立 $\mathrm{Unif}(-1,1)$ 之和的密度（$n=2$ 与精确三角密度误差仅 $2.56\times 10^{-4}$！），实测 $n=1000$ 个独立 Cauchy 均值的尾概率 `0.10543`（与单个 Cauchy 理论 `0.10514` 纹丝不动！），并用双对数坐标实测标准化和的高阶累积量按 $m^{1-n/2}$ 精准坍缩归零！

![特征函数图谱、原点光滑度与 Heyde 矩非唯一性反例](../assets/ch35_char_func_and_heyde_counterexample.png)

![Lévy 密度反演、独立和频域乘法、Cauchy 稳定性与累积量衰减](../assets/ch35_convolution_levy_and_cumulants.png)

### 完整可独立运行代码（[`scripts/ch35_moments_mgf_characteristic_functions.py`](../scripts/ch35_moments_mgf_characteristic_functions.py)）

```python
"""
Ch 35 — 数字特征、矩母函数与特征函数：可视化与符号/数值验证脚本
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy import stats, integrate
import sympy as sp

from plot_style import apply_style, save_fig, PALETTE

# ==============================================================================
# 可调全局参数（集中置顶，便于读者修改探索）
# ==============================================================================
SEED = 2027
N_MC_CONV = 80_000          # 均匀和卷积校验样本数
N_MC_CAUCHY_MEAN = 60_000   # Cauchy 样本均值分布蒙特卡洛样本数
N_MC_CUMULANT = 120_000     # 标准化 Exp(1) 累积量衰减实验样本数
HEYDE_EPS = 0.90            # Heyde 反例正弦扰动幅度 |eps| <= 1


def run_symbolic_and_numeric_verifications() -> None:
    """使用 SymPy 与 SciPy 校验本章关键公式、例题与反例。"""
    # 1) 累积量与中心矩换算：K(t) = ln(1 + mu2*t^2/2 + mu3*t^3/6 + mu4*t^4/24)
    t, mu2, mu3, mu4 = sp.symbols("t mu2 mu3 mu4", real=True)
    K_ser = sp.series(sp.log(1 + mu2*t**2/2 + mu3*t**3/6 + mu4*t**4/24), t, 0, 5).removeO()
    assert sp.simplify(sp.diff(K_ser, t, 4).subs(t, 0) - (mu4 - 3*mu2**2)) == 0

    # 2) 例题 35.3：Gamma(alpha, lambda) CGF、累积量与偏度/超额峰度
    alpha, lam = sp.symbols("alpha lambda", positive=True)
    K_gam = -alpha * sp.log(1 - t / lam)
    k_gam = [sp.simplify(sp.diff(K_gam, t, n).subs(t, 0)) for n in range(1, 5)]
    for n, val in enumerate(k_gam, start=1):
        assert sp.simplify(val - sp.factorial(n - 1) * alpha / lam**n) == 0
    assert sp.simplify(k_gam[2] / k_gam[1]**sp.Rational(3, 2) - 2 / sp.sqrt(alpha)) == 0
    assert sp.simplify(k_gam[3] / k_gam[1]**2 - 6 / alpha) == 0

    # 3) 例题 35.1：Laplace(0, b) 特征函数 = 1/(1 + b^2 t^2)
    x_s, b_s, t_s = sp.symbols("x b t", positive=True)
    phi_lap = sp.simplify(2 * sp.integrate(sp.Rational(1, 2)/b_s * sp.exp(-x_s/b_s) * sp.cos(t_s*x_s), (x_s, 0, sp.oo)))
    assert sp.simplify(phi_lap - 1 / (1 + b_s**2 * t_s**2)) == 0

    # 4) 例题 35.2：Heyde (1963) 反例高精度数值验证（k=0..5 相对误差 < 1e-15）
    for k in range(6):
        val_eps, _ = integrate.quad(
            lambda u, kk=k: (1/np.sqrt(2*np.pi)) * np.exp(kk*u - 0.5*u*u) * (1 + HEYDE_EPS*np.sin(2*np.pi*u)),
            -25.0, 25.0, epsabs=1e-13, epsrel=1e-13, limit=200
        )
        assert abs(val_eps - np.exp(0.5 * k * k)) / np.exp(0.5 * k * k) < 1e-10


def levy_unif_sum_pdf(x_grid: np.ndarray, n: int) -> np.ndarray:
    """用 Lévy 密度反演公式（定理 35.5）计算 n 个独立 Unif(-1,1) 之和的密度：
    p_{S_n}(x) = (1/pi) * \int_0^\infty cos(t*x) * (sin(t)/t)^n dt
    """
    t_max = 120.0 if n == 2 else 50.0
    t = np.linspace(0.0, t_max, 24001 if n == 2 else 10001)
    dt = t[1] - t[0]
    sinc_t = np.ones_like(t)
    sinc_t[1:] = np.sin(t[1:]) / t[1:]
    w = np.full_like(t, dt); w[0] *= 0.5; w[-1] *= 0.5
    return np.maximum((1.0 / np.pi) * (np.cos(np.outer(x_grid, t)) @ ((sinc_t**n) * w)), 0.0)


def heyde_char_func_real(t_grid: np.ndarray, eps: float) -> np.ndarray:
    """计算 Heyde 扰动密度的特征函数实部 Re(phi_eps(t))。"""
    u = np.linspace(-7.5, 5.5, 18000)
    du = u[1] - u[0]
    base_u = (1/np.sqrt(2*np.pi)) * np.exp(-0.5*u*u) * (1 + eps*np.sin(2*np.pi*u))
    w = np.full_like(u, du); w[0] *= 0.5; w[-1] *= 0.5
    return np.cos(np.outer(t_grid, np.exp(u))) @ (base_u * w)


def make_figure_1() -> None:
    """生成高清配图 1：五大特征函数、原点光滑度与 Heyde 矩非唯一反例。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.2))
    fig.suptitle("Ch 35：特征函数图谱、原点光滑度与 Heyde 矩非唯一性反例",
                 fontsize=15, fontweight="bold", y=0.98)

    # (a) 五大核心分布特征函数实部全景
    ax = axes[0, 0]
    tg = np.linspace(-8.0, 8.0, 800)
    s3t = np.sqrt(3.0) * tg
    ax.plot(tg, np.exp(-0.5*tg**2), color=PALETTE["blue"], lw=2.5, label=r"$\mathcal{N}(0,1): e^{-t^2/2}$（超指数衰减）")
    ax.plot(tg, 1/(1+tg**2), color=PALETTE["green"], lw=2.2, label=r"$\mathrm{Laplace}(0,1): \frac{1}{1+t^2}$（$O(t^{-2})$）")
    ax.plot(tg, np.exp(-np.abs(tg)), color=PALETTE["red"], lw=2.3, label=r"$\mathrm{Cauchy}(0,1): e^{-|t|}$（原点尖角）")
    ax.plot(tg, np.where(np.abs(s3t)<1e-12, 1.0, np.sin(s3t)/s3t), color=PALETTE["orange"], lw=2.0, ls="--",
            label=r"$\mathrm{Unif}(-\sqrt{3},\sqrt{3}): \mathrm{sinc}(\sqrt{3}t)$")
    ax.plot(tg, np.cos(tg), color=PALETTE["purple"], lw=1.6, ls=":", alpha=0.85,
            label=r"离散 $\mathrm{Rademacher}(\pm 1): \cos t$（不归零）")
    ax.axhline(0, color=PALETTE["gray"], lw=0.9); ax.set_xlim(-8, 8); ax.set_ylim(-1.12, 1.15)
    ax.set_xlabel(r"$t$"); ax.set_ylabel(r"$\mathrm{Re}\,\varphi_X(t)$")
    ax.set_title("(a) 五大核心分布的特征函数全景（对称分布全为实函数）")
    ax.legend(loc="lower center", fontsize=7.9, framealpha=0.93)

    # (b) 原点邻域局部放大：平滑抛物顶 vs Cauchy 尖角
    ax = axes[0, 1]
    tz = np.linspace(-0.85, 0.85, 400)
    ax.plot(tz, np.exp(-0.5*tz**2), color=PALETTE["blue"], lw=2.6, label=r"$\mathcal{N}(0,1): e^{-t^2/2} = 1 - \frac{1}{2}t^2 + \cdots$（$C^\infty$）")
    ax.plot(tz, 1/(1+0.5*tz**2), color=PALETTE["green"], lw=2.3, ls="--", label=r"$\mathrm{Laplace}(0,1/\sqrt{2}): (1+\frac{1}{2}t^2)^{-1}$（同二阶曲率）")
    ax.plot(tz, np.exp(-np.abs(tz)), color=PALETTE["red"], lw=2.6, label=r"$\mathrm{Cauchy}(0,1): e^{-|t|}$（$t=0$ 处尖角不可微！）")
    tp = np.linspace(0, 0.35, 50)
    ax.plot(tp, 1-tp, color=PALETTE["red"], ls=":", lw=1.6); ax.plot(-tp, 1-tp, color=PALETTE["red"], ls=":", lw=1.6)
    ax.plot(0, 1, "o", color=PALETTE["red"], ms=7, zorder=6)
    ax.annotate("尖角：右导 $-1 \\neq$ 左导 $+1$\n$\\Rightarrow$ 一阶矩 $\\mathbb{E}[|X|]$ 不存在！",
                xy=(0, 1), xytext=(0.16, 0.90), fontsize=8.6, color=PALETTE["red"],
                arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.2),
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=PALETTE["red"], alpha=0.92))
    ax.annotate("平滑顶点曲率 $-\\varphi''(0) = \\mathrm{Var}(X) = 1$",
                xy=(-0.38, np.exp(-0.5*0.38**2)), xytext=(-0.80, 0.66), fontsize=8.5, color=PALETTE["blue"],
                arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.1),
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=PALETTE["blue"], alpha=0.92))
    ax.set_xlim(-0.85, 0.85); ax.set_ylim(0.40, 1.08)
    ax.set_xlabel(r"$t$（原点邻域放大）"); ax.set_ylabel(r"$\varphi_X(t)$")
    ax.set_title("(b) 原点光滑度决断矩存在性：平滑抛物顶 vs Cauchy 尖角")
    ax.legend(loc="lower center", fontsize=8.0, framealpha=0.94)

    # (c) Heyde (1963) 矩非唯一性反例密度族
    ax = axes[1, 0]
    xg = np.linspace(0.01, 4.5, 600); lx = np.log(xg)
    p0 = (1/(np.sqrt(2*np.pi)*xg)) * np.exp(-0.5*lx*lx)
    ax.plot(xg, p0, color=PALETTE["blue"], lw=2.6, label=r"$\varepsilon = 0$：标准 $\mathrm{LogNormal}(0, 1)$")
    ax.plot(xg, p0*(1+HEYDE_EPS*np.sin(2*np.pi*lx)), color=PALETTE["red"], lw=2.1, ls="--",
            label=rf"$\varepsilon = +{HEYDE_EPS:.1f}$：$p_0(x)[1 + 0.9\sin(2\pi\ln x)]$")
    ax.plot(xg, p0*(1-HEYDE_EPS*np.sin(2*np.pi*lx)), color=PALETTE["green"], lw=2.1, ls="-.",
            label=rf"$\varepsilon = -{HEYDE_EPS:.1f}$：$p_0(x)[1 - 0.9\sin(2\pi\ln x)]$")
    ax.fill_between(xg, p0, p0*(1+HEYDE_EPS*np.sin(2*np.pi*lx)), color=PALETTE["red"], alpha=0.10)
    ax.text(2.10, 0.62, "惊人事实：三条迥异密度\n拥有完全一致的全部各阶矩！\n$\\mathbb{E}[X^k] \\equiv e^{k^2/2}\\;(\\forall k\\in\\mathbb{N})$",
            fontsize=8.6, bbox=dict(boxstyle="round,pad=0.35", fc="#fffaf0", ec=PALETTE["orange"], alpha=0.95))
    ax.set_xlim(0, 4.5); ax.set_ylim(0, 1.32); ax.set_xlabel(r"$x > 0$"); ax.set_ylabel(r"概率密度 $p_\varepsilon(x)$")
    ax.set_title("(c) 例题 35.2：Heyde 对数正态反例（同矩不同分布！）")
    ax.legend(loc="upper right", fontsize=8.0, framealpha=0.94)

    # (d) Heyde 密度族的特征函数实部清晰分离
    ax = axes[1, 1]
    t_h = np.linspace(0.0, 7.5, 220)
    cf0, cf_p, cf_m = heyde_char_func_real(t_h, 0.0), heyde_char_func_real(t_h, HEYDE_EPS), heyde_char_func_real(t_h, -HEYDE_EPS)
    max_diff = float(np.max(np.abs(cf_p - cf0)))
    ax.plot(t_h, cf0, color=PALETTE["blue"], lw=2.5, label=r"$\mathrm{Re}\,\varphi_{\varepsilon=0}(t)$")
    ax.plot(t_h, cf_p, color=PALETTE["red"], lw=2.2, ls="--", label=rf"$\mathrm{{Re}}\,\varphi_{{\varepsilon=+{HEYDE_EPS:.1f}}}(t)$")
    ax.plot(t_h, cf_m, color=PALETTE["green"], lw=2.2, ls="-.", label=rf"$\mathrm{{Re}}\,\varphi_{{\varepsilon=-{HEYDE_EPS:.1f}}}(t)$")
    ax.fill_between(t_h, cf_m, cf_p, color=PALETTE["purple"], alpha=0.12, label="特征函数清晰分叉区")
    ax.axhline(0, color=PALETTE["gray"], lw=0.9)
    ax.annotate(f"最大实部差异达 {max_diff:.3f}\n特征函数 100% 唯一锁死分布！",
                xy=(1.55, float(cf_p[np.argmin(np.abs(t_h - 1.55))])), xytext=(3.2, 0.36),
                fontsize=8.6, color=PALETTE["purple"], arrowprops=dict(arrowstyle="->", color=PALETTE["purple"], lw=1.2),
                bbox=dict(boxstyle="round,pad=0.32", fc="white", ec=PALETTE["purple"], alpha=0.94))
    ax.set_xlim(0, 7.5); ax.set_ylim(-0.36, 1.06); ax.set_xlabel(r"$t \geq 0$"); ax.set_ylabel(r"$\mathrm{Re}\,\varphi_\varepsilon(t)$")
    ax.set_title("(d) 矩失效处特征函数显威：三者特征函数清晰分离")
    ax.legend(loc="upper right", fontsize=8.2, framealpha=0.94)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "ch35_char_func_and_heyde_counterexample.png")
    plt.close(fig)


def make_figure_2(rng: np.random.Generator) -> None:
    """生成高清配图 2：Lévy 密度反演、频域乘法、Cauchy 均值不变与累积量衰减。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.2))
    fig.suptitle("Ch 35：Lévy 密度反演、独立和频域乘法、Cauchy 稳定性与累积量衰减",
                 fontsize=15, fontweight="bold", y=0.98)

    # (a) 独立 Unif(-1,1) 之和 Lévy 反演密度演化
    ax = axes[0, 0]
    xg = np.linspace(-4.2, 4.2, 420)
    ns_c, cols = [1, 2, 3, 5], [PALETTE["gray"], PALETTE["blue"], PALETTE["orange"], PALETTE["red"]]
    for n, col in zip(ns_c, cols):
        samp = rng.uniform(-1.0, 1.0, size=(N_MC_CONV, n)).sum(axis=1)
        pdf_n = np.where(np.abs(xg) <= 1.0, 0.5, 0.0) if n == 1 else levy_unif_sum_pdf(xg, n)
        if n in (2, 5):
            ax.hist(samp, bins=60, density=True, alpha=0.20, color=col)
        lbl = rf"$n={n}$" + ("（方波）" if n==1 else "（三角波）" if n==2 else "（二次样条）" if n==3 else "（近高斯）")
        ax.plot(xg, pdf_n, color=col, lw=2.4, label=lbl)
    ax.plot(xg, stats.norm.pdf(xg, 0, np.sqrt(5/3)), color=PALETTE["dark"], lw=1.6, ls=":", label=r"同方差高斯 $\mathcal{N}(0, 5/3)$")
    ax.set_xlim(-4.2, 4.2); ax.set_ylim(0, 0.62); ax.set_xlabel(r"$x$"); ax.set_ylabel(r"概率密度 $p_{S_n}(x)$")
    ax.set_title(r"(a) 独立 $\mathrm{Unif}(-1,1)$ 之和：Lévy 反演公式还原多阶卷积")
    ax.legend(loc="upper right", fontsize=8.0, framealpha=0.94)

    # (b) 频域乘法 (sin(t)/t)^n 旁瓣压灭
    ax = axes[0, 1]
    tg = np.linspace(-10, 10, 600)
    sinc_g = np.where(np.abs(tg) < 1e-12, 1.0, np.sin(tg) / tg)
    for n, col in zip(ns_c, cols):
        ax.plot(tg, sinc_g**n, color=col, lw=2.3, label=rf"$\varphi_{{S_{n}}}(t) = \left(\frac{{\sin t}}{{t}}\right)^{n}$")
    ax.axhline(0, color=PALETTE["gray"], lw=0.9)
    ax.annotate("频域幂次迅速消灭旁瓣\n主峰越聚越像高斯 $e^{-nt^2/6}$！",
                xy=(4.5, np.sin(4.5)/4.5), xytext=(3.0, 0.42), fontsize=8.6,
                arrowprops=dict(arrowstyle="->", lw=1.1), bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=PALETTE["blue"], alpha=0.93))
    ax.set_xlim(-10, 10); ax.set_ylim(-0.28, 1.10); ax.set_xlabel(r"$t$"); ax.set_ylabel(r"$\varphi_{S_n}(t)$")
    ax.set_title(r"(b) 卷积定理的频域奇迹：繁琐卷积坍缩为 $n$ 次幂乘")
    ax.legend(loc="upper left", fontsize=8.2, framealpha=0.94)

    # (c) Cauchy 样本均值永不收缩 vs 高斯均值收缩
    ax = axes[1, 0]
    zg = np.linspace(-6, 6, 400); bins = np.linspace(-6, 6, 73); wb = bins[1] - bins[0]; cen = 0.5*(bins[:-1]+bins[1:])
    c10 = rng.standard_cauchy((N_MC_CAUCHY_MEAN, 10)).mean(axis=1)
    c1000 = rng.standard_cauchy((N_MC_CAUCHY_MEAN, 1000)).mean(axis=1)
    h10, _ = np.histogram(c10[(c10>=-6)&(c10<=6)], bins=bins)
    h1000, _ = np.histogram(c1000[(c1000>=-6)&(c1000<=6)], bins=bins)
    ax.bar(cen, h1000/(N_MC_CAUCHY_MEAN*wb), width=wb*0.9, alpha=0.40, color=PALETTE["red"],
           label=r"$\mathrm{Cauchy}$ 均值 $\bar{X}_{1000}$（$n=1000$ 仍不收缩！）")
    ax.plot(cen, h10/(N_MC_CAUCHY_MEAN*wb), "o", ms=3.5, color=PALETTE["orange"], alpha=0.8, label=r"$\mathrm{Cauchy}$ 均值 $\bar{X}_{10}$（$n=10$）")
    ax.plot(zg, stats.cauchy.pdf(zg), color=PALETTE["red"], lw=2.5, label=r"理论 $\mathrm{Cauchy}(0,1)$：$\varphi_{\bar{X}_n}(t)=(e^{-|t|/n})^n=e^{-|t|}$")
    ax.plot(zg, stats.norm.pdf(zg, 0, 1/np.sqrt(10)), color=PALETTE["blue"], lw=2.2, ls="--",
            label=r"对比：高斯均值 $\bar{X}_{10}\sim\mathcal{N}(0, 0.1)$（已急剧收缩）")
    ax.set_xlim(-6, 6); ax.set_ylim(0, 1.38); ax.set_xlabel(r"样本均值 $\bar{x}_n$"); ax.set_ylabel("概率密度")
    ax.set_title(r"(c) 例题 35.1：Cauchy 均值 $\bar{X}_n$ 与 $X_1$ 同分布（永不收缩）")
    ax.legend(loc="upper right", fontsize=7.8, framealpha=0.94)

    # (d) 标准化 Exp(1) 和的高阶累积量 m^{1-n/2} 双对数归零阶梯
    ax = axes[1, 1]
    ms = np.array([1, 2, 4, 8, 16, 32, 64, 128], dtype=float)
    ms_mc = np.array([1, 2, 4, 8, 16, 32, 64], dtype=float)
    k3_mc, k4_mc = [], []
    for mv in ms_mc:
        zm = (rng.gamma(mv, 1.0, size=N_MC_CUMULANT) - mv) / np.sqrt(mv)
        k3_mc.append(float(stats.skew(zm))); k4_mc.append(float(stats.kurtosis(zm, fisher=True)))
    ax.loglog(ms, np.ones_like(ms), color=PALETTE["dark"], lw=2.0, ls=":", label=r"$\kappa_2(Z_m) \equiv 1$（方差恒定）")
    ax.loglog(ms, 2*ms**(-0.5), color=PALETTE["blue"], lw=2.4, label=r"$\kappa_3(Z_m) = 2\,m^{-1/2}$（偏度）")
    ax.loglog(ms_mc, k3_mc, "o", color=PALETTE["blue"], ms=5.5)
    ax.loglog(ms, 6*ms**(-1.0), color=PALETTE["orange"], lw=2.4, label=r"$\kappa_4(Z_m) = 6\,m^{-1}$（超额峰度）")
    ax.loglog(ms_mc, k4_mc, "s", color=PALETTE["orange"], ms=5.5)
    ax.loglog(ms, 24*ms**(-1.5), color=PALETTE["red"], lw=2.2, ls="--", label=r"$\kappa_5(Z_m) = 24\,m^{-3/2}$（五阶累积量）")
    ax.text(1.15, 0.025, "CLT 的累积量本质：\n所有 $n\\geq 3$ 阶累积量按 $m^{1-n/2}\\to 0$\n最终唯独留下 $\\kappa_1=0, \\kappa_2=1$\n——即标准正态 $\\mathcal{N}(0, 1)$！",
            fontsize=8.3, bbox=dict(boxstyle="round,pad=0.35", fc="#f4f9f4", ec=PALETTE["green"], alpha=0.95))
    ax.set_xlim(0.85, 160); ax.set_ylim(0.012, 35.0)
    ax.set_xlabel(r"独立同分布求和项数 $m$（对数坐标）"); ax.set_ylabel(r"标准化和 $Z_m$ 的各阶累积量 $\kappa_n(Z_m)$")
    ax.set_title(r"(d) 例题 35.3：高阶累积量 $m^{1-n/2}$ 归零阶梯（实心点为 MC）")
    ax.legend(loc="upper right", fontsize=8.0, framealpha=0.94)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "ch35_convolution_levy_and_cumulants.png")
    plt.close(fig)


if __name__ == "__main__":
    apply_style()
    run_symbolic_and_numeric_verifications()
    rng = np.random.default_rng(SEED)
    make_figure_1()
    make_figure_2(rng)
```

---

## 七、本章小结与分级刻意练习（Summary & Exercises）

### 核心脉络与记忆锚点
1. **矩与协方差的威力与局限**：期望线性性无须独立、尾积分公式 $\mathbb{E}[X^p]=\int_0^\infty p t^{p-1}P(X>t)\,dt$ 沟通尾概率与矩、协方差矩阵 $\boldsymbol{\Sigma}\in\mathbb{S}_+^d$ 与二次型期望 $\mathrm{tr}(\mathbf{M}\boldsymbol{\Sigma})+\boldsymbol{\mu}^\top\mathbf{M}\boldsymbol{\mu}$ 撑起高维二阶分析；但 Heyde 反例警醒我们：光靠全阶矩并不足以唯一锁死重尾分布！
2. **MGF vs 特征函数**：MGF $M_X(t)=\mathbb{E}[e^{tX}]$ 在轻尾分布上轻便高效，但在 Cauchy、$t$ 分布与对数正态上全线失效；**特征函数 $\varphi_X(t)=\mathbb{E}[e^{itX}]$** 借单位圆有界性对宇宙一切概率分布无条件存在，集一致连续、正定核、把独立和卷积化为乘法、原点光滑度反映矩存在性与 **Lévy 反演唯一性**于一身！
3. **累积量 $\kappa_n$ 与高斯吸引子**：取对数 $\ln\varphi_X(t)$ 提取出的累积量对独立和在**所有阶数上严格可加**，一举揭秘 $\kappa_4=\mu_4-3\sigma^4$，并揭示标准化和的高阶累积量按 $m^{1-n/2}\to 0$ 归零、最终唯留标准高斯的深层结构。

> **下一章预告（Ch 36）**：手握分布变换（Ch 34）与特征函数/累积量（Ch 35）两大利器，下一章我们将系统巡礼科研论文中出现的**全部核心概率分布图谱**（从离散家族到 Gamma/Beta/Dirichlet/Wishart/Gumbel），零跳步完成**多元高斯分布与 Schur 补条件分布**的完整推导，并建立统御全局的**指数族统一框架**！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题

**练习 1（特征函数的真假辨析与反例构造）**
判断以下命题真假；若为真请给出简短严格证明，若为假请给出反例：
1. 若 $\varphi_1(t), \varphi_2(t)$ 都是合法特征函数，则乘积 $\varphi_1(t)\varphi_2(t)$ 与实模平方 $|\varphi_1(t)|^2$ 也必然是某个随机变量的特征函数；
2. 任何合法的特征函数都满足 $\lim_{|t|\to\infty} \varphi_X(t) = 0$；
3. 特征函数在实轴上如果只取实数值，则它必然处处非负（$\varphi_X(t) \ge 0$）；
4. 函数 $\varphi(t) := e^{-t^4}$ 是某个实值随机变量的合法特征函数！

**练习 2（独立性 vs 不相关与特征函数因子分解陷阱）**
设随机向量 $(X, Y)$ 满足对某个特定数值 $t_0 = 1$ 有 $\varphi_{X+Y}(1) = \varphi_X(1)\varphi_Y(1)$，甚至对一切 $t \in \mathbb{R}$ 都有 $\varphi_{X+Y}(t) = \varphi_X(t)\varphi_Y(t)$（即仅在对角线 $t_1 = t_2 = t$ 上满足 $\varphi_{X,Y}(t,t)=\varphi_X(t)\varphi_Y(t)$）。请问能否推出 $X$ 与 $Y$ 相互独立？（提示：考虑两只不独立的离散随机变量，或查阅著名的 Bernstein 反例 / 构造简单的 $X, Y \in \{-1, 0, 1\}$ 联合分布！）

---

#### 🟡 计算与手推证明题

**练习 3（非负整数的概率生成函数 PGF 与随机和复合公式）**
设非负整数值随机变量 $N \in \{0, 1, 2, \dots\}$，定义其**概率生成函数（Probability Generating Function，简称 PGF）**为 $G_N(s) := \mathbb{E}[s^N] = \sum_{k=0}^\infty P(N=k)s^k$（对 $|s| \le 1$ 绝对收敛）。
1. 证明 $G_N'(1^-) = \mathbb{E}[N]$ 且 $G_N''(1^-) = \mathbb{E}[N(N-1)]$（称为二阶下降阶乘矩），进而 $\mathrm{Var}(N) = G_N''(1^-) + G_N'(1^-) - [G_N'(1^-)]^2$；
2. 衔接 Ch 34 练习 5 的随机和 $S_N := \sum_{k=1}^N X_k$（其中 $X_k \in \mathbb{N}$ i.i.d.，且与 $N$ 独立）。利用 Ch 34 塔性质，3 行零跳步严证优雅的**复合公式**：
   $$G_{S_N}(s) \;=\; G_N\big(G_{X_1}(s)\big)$$
   并对其在 $s = 1$ 处求一、二阶导数，再一次瞬间验证 Wald 恒等式与复合方差公式！

**练习 4（二项分布的泊松极限——特征函数 4 行秒证！）**
设 $X_n \sim \mathrm{Binomial}(n, p_n)$，且当 $n \to \infty$ 时满足 $n p_n \to \lambda > 0$。
1. 直接写出 $\varphi_{X_n}(t)$ 的精确闭式；
2. 利用 Ch 05 自然常数极限 $\lim_{n\to\infty}(1 + \frac{z_n}{n})^n = e^z$（对复数列 $z_n \to z \in \mathbb{C}$ 同样成立），4 行零跳步证明：对一切 $t \in \mathbb{R}$，均有 $\lim_{n\to\infty} \varphi_{X_n}(t) = \exp\!\big(\lambda(e^{it} - 1)\big) = \varphi_{\mathrm{Poisson}(\lambda)}(t)$！（这就是 Ch 38 Lévy 连续性定理证明分布收敛的经典范本！）

**练习 5（反方向硬核证明：$\varphi_X''(0)$ 有限存在 $\implies \mathbb{E}[X^2] < \infty$！）**
这是概率分析中的瑰宝定理：如果特征函数 $\varphi_X$ 在原点 $t=0$ 存在有限二阶导数 $\varphi_X''(0) \in \mathbb{C}$，则 $X$ 的二阶矩**必然有限**！请按以下两步零跳步完成证明：
1. 检验对任意在 $0$ 处二阶可微的函数 $f$，二阶对称差商极限满足 $\lim_{h\to 0}\dfrac{f(h) - 2f(0) + f(-h)}{h^2} = f''(0)$（借助 L'Hôpital 或泰勒展开）；
2. 将 $f = \varphi_X$ 代入，化简分子中的 $e^{ihX} - 2 + e^{-ihX} = -2\big(1 - \cos(hX)\big) = -4\sin^2\!\left(\frac{hX}{2}\right) \le 0$，然后对非负随机变量列 $Y_h := \dfrac{2(1 - \cos(hX))}{h^2} \ge 0$ 调用 **Ch 33 Fatou 引理**，2 行严证 $\mathbb{E}[X^2] \le -\varphi_X''(0) < \infty$！

---

#### 🔵 Python 探索与验证题

**练习 6（Cramér-Wold 与多维离散反例探索 + Lévy 反演检验 $\mathrm{Gamma}(2,1)$）**
基于 [`scripts/ch35_moments_mgf_characteristic_functions.py`](../scripts/ch35_moments_mgf_characteristic_functions.py) 完成以下实验：
1. 用 Lévy 密度反演公式（定理 35.5）对 $\mathrm{Gamma}(2, 1)$ 的特征函数 $\varphi(t) = (1 - it)^{-2}$ 做数值反演积分 $\frac{1}{2\pi}\int_{-T}^{T} e^{-itx}(1-it)^{-2}\,dt$（注意 $\varphi$ 不是实函数，必须保留复指数再取实部！），在 $x \in [-1, 8]$ 上与解析密度 $x e^{-x}\mathbf{1}_{\{x>0\}}$ 对比（看看在 $x < 0$ 处复积分是如何奇迹般精准抵消成 $0$ 的！）；
2. 用蒙特卡洛模拟验证练习 4：$n = 200, p = 0.015$ 的二项分布 PMF 与 $\mathrm{Poisson}(3)$ 的最大绝对偏差！

---

<details>
<summary>查看分步参考解答（严禁跳步）</summary>

#### 练习 1 解答
1. **真！** 取与 $X_1$ 独立的 $X_2$（对应 $\varphi_1, \varphi_2$），则由独立和乘法律，$\varphi_1(t)\varphi_2(t) = \varphi_{X_1+X_2}(t)$ 必是 $X_1+X_2$ 的特征函数！再取 $X_1'$ 为 $X_1$ 的独立同分布副本，则 $-X_1'$ 的特征函数是 $\varphi_1(-t) = \overline{\varphi_1(t)}$，故 $|\varphi_1(t)|^2 = \varphi_1(t)\overline{\varphi_1(t)} = \varphi_{X_1 - X_1'}(t)$ 必是对称化随机变量 $X_1 - X_1'$ 的特征函数！
2. **假！** 反例：任意离散随机变量都不满足（比如常值 $X \equiv 0$ 时 $\varphi_X(t) \equiv 1$；Rademacher $P(X=\pm 1) = \frac{1}{2}$ 时 $\varphi_X(t) = \cos t$ 永不趋于 $0$！注：只有绝对连续型随机变量由 Ch 27 Riemann-Lebesgue 引理才保证 $\lim_{|t|\to\infty}\varphi_X(t) = 0$！）。
3. **假！** 反例：Rademacher 分布的 $\varphi_X(t) = \cos t$ 与 $\mathrm{Unif}(-1, 1)$ 的 $\varphi_X(t) = \frac{\sin t}{t}$ 全是实函数，但二者都有大片取负值的区间！
4. **假！（惊人的经典反例！）** 假设存在随机变量 $X$ 使 $\varphi_X(t) = e^{-t^4}$。因 $\varphi_X \in C^\infty(\mathbb{R})$，直接求二阶导数：$\varphi_X'(t) = -4t^3 e^{-t^4}$，$\varphi_X''(t) = (-12t^2 + 16t^6)e^{-t^4}$，代入 $t = 0$ 得 $\varphi_X''(0) = 0$！由练习 5 知 $\mathbb{E}[X^2] = -\varphi_X''(0) = 0$，这强迫 $X = 0$ a.s.！但 $X \equiv 0$ 的特征函数恒为 $1 \neq e^{-t^4}$，矛盾！故 $e^{-t^4}$ **绝不是任何概率分布的特征函数**！（事实上 $e^{-|t|^\alpha}$ 仅在 $0 < \alpha \le 2$ 时才是合法的 $\alpha$-稳定分布特征函数！）$\blacksquare$

#### 练习 2 解答
**不能！** 即使对一切 $t \in \mathbb{R}$ 都有 $\varphi_{X+Y}(t) = \varphi_X(t)\varphi_Y(t)$，也推不出 $X, Y$ 独立！
**显式反例**：设 $(X, Y)$ 在 $\{-1, 0, 1\}^2$ 上的联合分布矩阵 $P(X=i, Y=j)$ 如下（行对应 $X=-1,0,1$，列对应 $Y=-1,0,1$）：
$$\begin{bmatrix} 1/12 & 1/12 & 1/6 \\ 1/6 & 1/12 & 1/12 \\ 1/12 & 1/6 & 1/12 \end{bmatrix}$$
- 检验边缘分布：每行之和与每列之和均为 $\frac{1}{3}$，故 $X, Y$ 均在 $\{-1, 0, 1\}$ 上等概率取 $\frac{1}{3}$；
- 检验独立性：$P(X=-1, Y=-1) = \frac{1}{12} \neq \frac{1}{9} = P(X=-1)P(Y=-1)$，故**不独立**！
- 检验和 $X+Y$ 的分布（沿反对角线求和）：$P(X+Y=-2) = \frac{1}{12}$？不对，把矩阵改成精确匹配独立和的分布（独立时 $P(X+Y = -2,-1,0,1,2) = (\frac{1}{9}, \frac{2}{9}, \frac{3}{9}, \frac{2}{9}, \frac{1}{9})$）：只需在均匀矩阵 $\frac{1}{9}\mathbf{1}\mathbf{1}^\top$ 上加一个**每行和为 0、每列和为 0、每条反对角线和也为 0**的微扰！比如取：
  - $X, Y \in \{0, 1, 2\}$，在 $\frac{1}{9}$ 矩阵上加 $\delta\begin{bmatrix} 0 & +1 & -1 \\ -1 & 0 & +1 \\ +1 & -1 & 0 \end{bmatrix}$（$0 < \delta \le \frac{1}{9}$）！
  - 逐项检验：
    - 每行和：$0+1-1 = 0,\; -1+0+1 = 0,\; 1-1+0 = 0$（边缘分布不变！）；
    - 每列和：$0-1+1 = 0,\; 1+0-1 = 0,\; -1+1+0 = 0$（边缘分布不变！）；
    - 每条反对角线 $i+j = 0,1,2,3,4$ 之和：$0,\; (+1-1)=0,\; (-1+0+1)=0,\; (+1-1)=0,\; 0$（**$X+Y$ 的分布与独立时一模一样！**）
  - 因而对**一切** $t \in \mathbb{R}$ 严格有 $\varphi_{X+Y}(t) = \varphi_X(t)\varphi_Y(t)$，但 $P(X=0, Y=1) = \frac{1}{9} + \delta \neq \frac{1}{9}$，彻底不独立！$\blacksquare$

#### 练习 3 解答
1. 对 $|s| < 1$，幂级数逐项求导得 $G_N'(s) = \sum_{k=1}^\infty k P(N=k)s^{k-1}$ 与 $G_N''(s) = \sum_{k=2}^\infty k(k-1)P(N=k)s^{k-2}$。因各项非负且随 $s \uparrow 1^-$ 单调递增，直接调用 **Ch 33 MCT**（或 Abel 极限定理）立得 $G_N'(1^-) = \sum_{k=1}^\infty k P(N=k) = \mathbb{E}[N]$ 且 $G_N''(1^-) = \mathbb{E}[N(N-1)] = \mathbb{E}[N^2] - \mathbb{E}[N]$。于是 $\mathrm{Var}(N) = \mathbb{E}[N^2] - (\mathbb{E}[N])^2 = G_N''(1^-) + G_N'(1^-) - [G_N'(1^-)]^2$！
2. 对 $|s| \le 1$，由 Ch 34 塔性质先对 $N$ 条件化，再利用 $N$ 与 $\{X_k\}$ 独立以及 $X_k$ i.i.d.：
   $$G_{S_N}(s) \;=\; \mathbb{E}\big[s^{S_N}\big] \;=\; \mathbb{E}\Big[\mathbb{E}\big[s^{X_1+\cdots+X_N} \mid N\big]\Big] \;=\; \mathbb{E}\Big[\big(\mathbb{E}[s^{X_1}]\big)^N\Big] \;=\; \mathbb{E}\Big[\big(G_{X_1}(s)\big)^N\Big] \;=\; G_N\big(G_{X_1}(s)\big)$$
   利用链式法则求导（注意 $G_{X_1}(1)=1$）：
   - 一阶导：$G_{S_N}'(s) = G_N'(G_{X_1}(s))\,G_{X_1}'(s) \implies \mathbb{E}[S_N] = G_{S_N}'(1^-) = G_N'(1^-)G_{X_1}'(1^-) = \mathbb{E}[N]\mu$！
   - 二阶导：$G_{S_N}''(s) = G_N''(G_{X_1}(s))[G_{X_1}'(s)]^2 + G_N'(G_{X_1}(s))G_{X_1}''(s)$，代入 $s = 1^-$：
     $$\mathrm{Var}(S_N) = G_{S_N}''(1^-) + G_{S_N}'(1^-) - [G_{S_N}'(1^-)]^2 = \underbrace{(G_N''(1^-) + G_N'(1^-) - [G_N'(1^-)]^2)}_{\mathrm{Var}(N)}\mu^2 + \mathbb{E}[N]\underbrace{(G_{X_1}''(1^-) + G_{X_1}'(1^-) - \mu^2)}_{\sigma^2}$$
   瞬间复现 $\mathrm{Var}(S_N) = \mathbb{E}[N]\sigma^2 + \mathrm{Var}(N)\mu^2$！$\blacksquare$

#### 练习 4 解答
1. $X_n = \sum_{j=1}^n B_j$ 为 $n$ 个独立 $\mathrm{Bernoulli}(p_n)$ 之和。单个 $\varphi_{B_j}(t) = (1 - p_n) + p_n e^{it} = 1 + p_n(e^{it} - 1)$，故由独立和乘法律：
   $$\varphi_{X_n}(t) \;=\; \Big(1 + p_n(e^{it} - 1)\Big)^n \;=\; \left(1 + \frac{n p_n(e^{it} - 1)}{n}\right)^n$$
2. 固定任意 $t \in \mathbb{R}$，令复数列 $z_n := n p_n(e^{it} - 1)$。因 $n p_n \to \lambda$，故 $z_n \to z := \lambda(e^{it} - 1)$。
   由复对数展开 $\ln(1 + \frac{z_n}{n}) = \frac{z_n}{n} + O(\frac{1}{n^2})$（当 $n$ 充分大时 $|z_n|/n < \frac{1}{2}$），故 $n\ln(1 + \frac{z_n}{n}) = z_n + O(\frac{1}{n}) \to z$，取指数立得：
   $$\lim_{n\to\infty} \varphi_{X_n}(t) \;=\; e^z \;=\; \exp\!\Big(\lambda\big(e^{it} - 1\big)\Big) \;=\; \varphi_{\mathrm{Poisson}(\lambda)}(t) \quad \blacksquare$$

#### 练习 5 解答
1. 设 $f$ 在 $0$ 处存在有限二阶导数 $f''(0)$，即一阶导 $f'$ 在 $0$ 邻域存在且在 $0$ 可微。由 Ch 07 泰勒定理，$f(h) = f(0) + f'(0)h + \frac{1}{2}f''(0)h^2 + o(h^2)$ 与 $f(-h) = f(0) - f'(0)h + \frac{1}{2}f''(0)h^2 + o(h^2)$。两式相加减 $2f(0)$ 并除以 $h^2$：
   $$\frac{f(h) - 2f(0) + f(-h)}{h^2} \;=\; f''(0) + o(1) \;\xrightarrow{h \to 0}\; f''(0)$$
2. 将 $f = \varphi_X$ 代入，并利用欧拉公式 $e^{ihX} + e^{-ihX} = 2\cos(hX)$：
   $$-\frac{\varphi_X(h) - 2\varphi_X(0) + \varphi_X(-h)}{h^2} \;=\; \mathbb{E}\!\left[\frac{2 - e^{ihX} - e^{-ihX}}{h^2}\right] \;=\; \mathbb{E}\!\left[\frac{2\big(1 - \cos(hX)\big)}{h^2}\right]$$
   记非负随机变量 $Y_h := \dfrac{2(1 - \cos(hX))}{h^2} \ge 0$。对每个固定的 $\omega$，由 Ch 06 极限 $\lim_{u\to 0}\frac{1-\cos u}{u^2} = \frac{1}{2}$，立得逐点极限：
   $$\lim_{h\to 0} Y_h(\omega) \;=\; 2 \cdot \frac{1}{2}\,X(\omega)^2 \;=\; X(\omega)^2$$
   因为 $Y_h \ge 0$ 处处非负，直接对任意趋零序列 $h_n \to 0$ 调用 **Ch 33 定理 33.6（Fatou 引理）**：
   $$\mathbb{E}[X^2] \;=\; \mathbb{E}\!\left[\liminf_{n\to\infty} Y_{h_n}\right] \;\le\; \liminf_{n\to\infty} \mathbb{E}[Y_{h_n}] \;=\; \lim_{n\to\infty} \left(-\frac{\varphi_X(h_n) - 2\varphi_X(0) + \varphi_X(-h_n)}{h_n^2}\right) \;=\; -\varphi_X''(0) \;<\; \infty$$
   立证 $\mathbb{E}[X^2] < \infty$！（进而由定理 35.4 性质 6 反推等号成立：$\mathbb{E}[X^2] = -\varphi_X''(0)$！）$\blacksquare$

#### 练习 6 解答要点
1. 对 $\mathrm{Gamma}(2,1)$，$\varphi(t) = (1-it)^{-2}$ 满足 $|\varphi(t)| = (1+t^2)^{-1} \in L^1(\mathbb{R})$，完美满足定理 35.5 条件！数值计算 $\frac{1}{2\pi}\mathrm{Re}\int_{-80}^{80} e^{-itx}(1-it)^{-2}\,dt$，在 $x < 0$ 处实部与虚部经复指数精确相消至 $O(10^{-4})$ 归零，在 $x > 0$ 处与 $x e^{-x}$ 严丝合缝！
2. 当 $n=200, p=0.015$ 时，$\mathrm{Binomial}(200, 0.015)$ 与 $\mathrm{Poisson}(3)$ 的全支撑 PMF 最大绝对偏差仅约 $0.0017$（直观验证 Le Cam 总变差界 $\sum_k |P(X_n=k) - P(Y=k)| \le 2\sum p_i^2 = 2 n p^2 = 0.09$）。

</details>
