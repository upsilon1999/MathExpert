# 第 36 章：核心概率分布图谱与指数族

---

## 一、章节导读与知识坐标

- **前置依赖**：
  - [第 09 章：特殊函数、含参变量积分与 Dirac $\delta$](./ch09_special_functions_leibniz_dirac.md)（Gamma 函数 $\Gamma(z)$、Beta 函数 $B(\alpha,\beta)$、Digamma 函数 $\psi(z)$ 与 Trigamma 函数 $\psi_1(z)$）；
  - [第 13 章：行列式、分块矩阵、Schur 补与 Woodbury 恒等式](./ch13_determinants_schur_woodbury.md)（Aitken 分块 LDU 与 Schur 补行列式/分块逆）；
  - [第 16 章：谱定理、二次型、正定矩阵与变分刻画](./ch16_spectral_theorem_psd_variational.md)（实对称谱分解、Cholesky 分解与正定锥 $\mathbb{S}_{++}^d$）；
  - [第 21 章：重积分、变量代换与高斯积分](./ch21_multiple_integrals_jacobian_gaussian.md)（多元高斯积分与行列式配方）；
  - [第 30 章：度量空间、巴拿赫空间与压缩映射定理](./ch30_metric_banach_fixed_point.md)（积分 Hölder 不等式）；
  - [第 34 章：随机变量分布、多维变换与条件期望](./ch34_distributions_transformations_cond_exp.md)与 [第 35 章：数字特征、矩母函数与特征函数](./ch35_moments_mgf_characteristic_functions.md)（雅可比变量代换、特征函数唯一性、Cramér-Wold 装置与累积量）。

- **本章核心问题**：
  1. **分布之间的内在血缘**：科研论文中动辄出现近二十种离散与连续概率分布（从 Bernoulli、Poisson 到 Dirichlet、学生 $t$、Wishart、Gumbel）。它们究竟是彼此孤立的公式清单，还是通过**极限、归一化、二次型与极值变换**紧紧咬合的一张家族谱系网？
  2. **多元高斯的条件解耦与指数族大一统**：对高维耦合随机向量 $\mathbf{X}\sim\mathcal{N}(\boldsymbol{\mu}, \boldsymbol{\Sigma})$，为什么给定一部分分量 $\mathbf{X}_2$ 后，其余分量 $\mathbf{X}_1$ 的条件协方差恰好是 [Ch 13](./ch13_determinants_schur_woodbury.md) 的 **Schur 补**？更进一步，绝大多数常见分布为何能被同一个数学模板——**指数族（Exponential Family）**——统一收编，从而只需对一个凸函数 $A(\boldsymbol{\eta})$ 求导即可一次得到全部矩、协方差与共轭后验？

- **本章知识清单**：
  1. **离散分布家族**（Bernoulli / Binomial / Categorical / Multinomial / Geometric / Poisson）：完整速查表、负协方差结构与**离散无记忆性充要定理**；
  2. **连续分布全景图谱**（Uniform / Exponential / Gamma / Beta / **Dirichlet** / Laplace / Cauchy / **学生 $t_\nu$** / $\chi_\nu^2$ / **Wishart $\mathcal{W}_d(\nu,\mathbf{V})$** / **Gumbel**）：含连续无记忆性严证、Dirichlet 归一化推导、学生 $t$ 变量代换严证、Gumbel 极值起源与 **Gumbel-Max 独立性恒等式**；
  3. **多元高斯分布 $\mathcal{N}(\boldsymbol{\mu},\boldsymbol{\Sigma})$ 完整体系**：仿射与特征函数定义（联动 Ch 35 Cramér-Wold，附“边缘高斯 $\nRightarrow$ 联合高斯”显式反例）、Cholesky 雅可比密度推导、等密度马氏椭圆与谱主轴、仿射/边际/独立性三定理、**Schur 补条件分布双路零跳步严证**，以及**精度矩阵 $\boldsymbol{\Lambda}=\boldsymbol{\Sigma}^{-1}$ 零元 $\iff$ 条件独立**；
  4. **指数族统一框架**：规范形式 $h(\mathbf{x})\exp(\langle\boldsymbol{\eta},\mathbf{T}(\mathbf{x})\rangle - A(\boldsymbol{\eta}))$、自然参数域与对数配分函数 $A(\boldsymbol{\eta})$ 的**凸性严证（Hölder 不等式）**、**$\nabla A = \mathbb{E}[\mathbf{T}]$ 与 $\nabla^2 A = \mathrm{Cov}(\mathbf{T})$ 严证**、常见分布指数族规范对照表（附非指数族反例），以及**共轭先验超参数加法更新定理**。

---

## 二、从已知出发（平滑过渡）

在前面两章中，我们已经配齐了操控概率分布的全部底层器械：
- [Ch 34](./ch34_distributions_transformations_cond_exp.md) 给了我们多维雅可比变量代换定理与条件期望投影理论；
- [Ch 35](./ch35_moments_mgf_characteristic_functions.md) 给了我们特征函数唯一性定理、多维 Cramér-Wold 装置与累积量可加性。

然而在真实阅读数学与概率统计论文时，仅有抽象定理还远远不够——论文作者默认你对各种核心分布族的**定义域、参数约定、血缘转化、条件切片公式以及指数族重写技巧**了如指掌。例如：
- 看到 $\mathbf{S} = \sum_{i=1}^\nu \mathbf{z}_i\mathbf{z}_i^\top$，要立刻认出它是正定矩阵锥 $\mathbb{S}_{++}^d$ 上的 Wishart 分布；
- 看到 $\arg\max_k(\ell_k + G_k)$，要清楚为什么加上独立 Gumbel 随机变量恰好产出归一化指数概率 $\frac{e^{\ell_k}}{\sum_j e^{\ell_j}}$；
- 看到分块高斯条件方差 $\boldsymbol{\Sigma}_{11} - \boldsymbol{\Sigma}_{12}\boldsymbol{\Sigma}_{22}^{-1}\boldsymbol{\Sigma}_{21}$，要能瞬间打通 Ch 13 的 Schur 补与 Ch 34 的正交投影；
- 看到 $\nabla_{\boldsymbol{\eta}} A(\boldsymbol{\eta}) = \mathbb{E}[\mathbf{T}(\mathbf{X})]$，要明白这正是 Ch 35 累积量生成函数在参数空间上的高维升华！

本章就以纯数学的系统视角，把这些高频核心分布彻底串联成一张清晰、严密、可随时检索的知识网络。

---

## 三、核心直觉与几何图像（Intuition First）

### 3.1 概率分布家族的四大“造物原型”
看似繁杂的十几种常见分布，其实源于四个极其简洁的纯数学母题：
1. **计数与等待原型**：单次两值试验（Bernoulli）累加 $n$ 次得 Binomial，稀疏极限得 Poisson，等待首次成功得 Geometric；把离散步长缩到连续时间，几何分布就演化成唯一的连续无记忆分布 Exponential，累加 $\alpha$ 次等待时间即 Gamma！
2. **比例与单纯形原型**：把 $K$ 个独立的同速率 Gamma 变量除以它们的总和 $S$，就像把总预算 $S$ 随机切分到 $K$ 个份额里——落到概率单纯形 $\Delta^{K-1}$ 上的比例向量，在 $K=2$ 时是 Beta 分布，在一般 $K$ 维正是 **Dirichlet 分布**，并且比例与总和竟然完全独立！
3. **高斯二次型与旋转不变原型**：独立标准高斯向量 $\mathbf{Z}\sim\mathcal{N}(\mathbf{0},\mathbf{I}_d)$ 在任意正交旋转 $\mathbf{Q}\in O(d)$ 下分布完全不变（球对称！）。经仿射拉伸 $\boldsymbol{\mu}+\mathbf{L}\mathbf{Z}$ 就把单位球拉成**马氏超椭球**——多元高斯 $\mathcal{N}(\boldsymbol{\mu},\boldsymbol{\Sigma})$；平方和 $\sum Z_i^2$ 得到卡方 $\chi_\nu^2$；高斯除以独立卡方根号得到重尾学生 $t_\nu$；外积之和 $\sum \mathbf{z}_i\mathbf{z}_i^\top$ 升级成正定矩阵空间上的 **Wishart 分布**！
4. **极值与指数族统一原型**：对大量独立轻尾样本取最大值并平移定标，极限必然落入 **Gumbel 分布**；而从几何与分析的俯视视角看，几乎所有上述轻尾分布都共享同一骨架——**对数密度是自然参数 $\boldsymbol{\eta}$ 的线性函数减去一个凸归一化势能 $A(\boldsymbol{\eta})$**，即**指数族**！

### 3.2 多元高斯条件分布的几何透视：切一刀，椭圆降一维
把二维多元高斯密度想象成一座坐落在 $(x_1, x_2)$ 平面上的倾斜椭圆形山峰：
- 给定 $X_2 = x_2$，几何上就是用一块垂直于 $x_2$ 轴的玻璃板沿着直线 $X_2 = x_2$ 把山峰横切一刀，观察截面上的轮廓线！
- 因为山峰的对数高度 $-\frac{1}{2}(\mathbf{x}-\boldsymbol{\mu})^\top\boldsymbol{\Sigma}^{-1}(\mathbf{x}-\boldsymbol{\mu})$ 是关于 $(x_1, x_2)$ 的**纯二次多项式**，固定 $x_2$ 后它依然是关于 $x_1$ 的**二次多项式**——而且二次项系数 $-\frac{1}{2}\Lambda_{11}$ **完全与切片位置 $x_2$ 无关**！
- 这就一眼看穿了多元高斯条件分布的两大奇迹：
  1. 无论你在哪条水平线 $x_2$ 下刀，切出来的轮廓重新归一化后**永远是高斯钟形**，且**宽度（条件方差 $\Sigma_{1|2}$）完全相同，严格小于边缘宽度 $\Sigma_{11}$**（因为观测到 $X_2$ 消除了部分不确定性！）；
  2. 切片峰顶的位置 $\mu_{1|2}(x_2)$ 沿着一条**笔直的斜线**随 $x_2$ 线性漂移！

---

## 四、严谨定义、核心定理与无跳步推导（Rigorous Core）

### 4.1 离散分布家族全景与无记忆性充要定理

先给出科研论文最高频的六大离散分布统一速查表：

| 分布名称与记号 | 支撑集 | PMF $P(X=k)$ 或 $P(\mathbf{N}=\mathbf{n})$ | 均值 | 方差 / 协方差 | 特征函数 $\varphi(t)$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **$\mathrm{Bernoulli}(p)$** | $\{0, 1\}$ | $p^k(1-p)^{1-k}$ | $p$ | $p(1-p)$ | $(1-p) + pe^{it}$ |
| **$\mathrm{Binomial}(n, p)$** | $\{0,1,\dots,n\}$ | $\binom{n}{k}p^k(1-p)^{n-k}$ | $np$ | $np(1-p)$ | $\big((1-p)+pe^{it}\big)^n$ |
| **$\mathrm{Categorical}(\boldsymbol{\pi})$** | $\{1,\dots,K\}$（或独热 $\mathbf{e}_k$） | $\pi_k$（$\sum_{k=1}^K \pi_k = 1$） | $\mathbb{E}[\mathbf{e}_X] = \boldsymbol{\pi}$ | $\mathrm{diag}(\boldsymbol{\pi}) - \boldsymbol{\pi}\boldsymbol{\pi}^\top$ | $\sum_{k=1}^K \pi_k e^{it_k}$ |
| **$\mathrm{Multinomial}(n, \boldsymbol{\pi})$** | $\{\mathbf{n}\in\mathbb{N}^K:\sum n_k=n\}$ | $\dfrac{n!}{n_1!\cdots n_K!}\prod_{k=1}^K \pi_k^{n_k}$ | $n\boldsymbol{\pi}$ | $n\big(\mathrm{diag}(\boldsymbol{\pi}) - \boldsymbol{\pi}\boldsymbol{\pi}^\top\big)$ | $\left(\sum_{k=1}^K \pi_k e^{it_k}\right)^n$ |
| **$\mathrm{Geometric}(p)$**（含成功） | $\{1, 2, 3, \dots\}$ | $(1-p)^{k-1}p$ | $\dfrac{1}{p}$ | $\dfrac{1-p}{p^2}$ | $\dfrac{pe^{it}}{1 - (1-p)e^{it}}$ |
| **$\mathrm{Poisson}(\lambda)$** | $\{0, 1, 2, \dots\}$ | $e^{-\lambda}\dfrac{\lambda^k}{k!}$ | $\lambda$ | $\lambda$ | $\exp\!\big(\lambda(e^{it}-1)\big)$ |

> **💡 论文符号对照（几何分布双约定 & 多项分布负协方差）**：
> 1. **几何分布双约定**：部分教材定义 $Y = X - 1 \in \{0, 1, 2, \dots\}$ 为“首次成功前的**失败次数**”，此时 $P(Y=k) = (1-p)^k p$，均值 $\frac{1-p}{p}$，方差同为 $\frac{1-p}{p^2}$。阅读论文时务必先看支撑集是从 $0$ 开始还是从 $1$ 开始！
> 2. **多项分布的负协方差**：将 $\mathbf{N} \sim \mathrm{Multinomial}(n, \boldsymbol{\pi})$ 写作 $n$ 个独立独热分类向量之和 $\mathbf{N} = \sum_{m=1}^n \mathbf{Z}^{(m)}$。单次试验中 $Z_i Z_j \equiv 0$（$i \neq j$，因同一试验不可能同时落入两类），故 $\mathrm{Cov}(Z_i, Z_j) = 0 - \pi_i\pi_j = -\pi_i\pi_j < 0$，累加 $n$ 次立得 $\mathrm{Cov}(N_i, N_j) = -n\pi_i\pi_j$！几何原因显而易见：总次数 $\sum_{k=1}^K N_k \equiv n$ 守恒，一类变多必然挤压其余各类！

#### 定理 36.1（离散与连续无记忆性的唯一刻画）
1. **离散情形**：设正整数值随机变量 $X \in \{1, 2, \dots\}$ 满足 $P(X > 1) > 0$。则 $X$ 具有**无记忆性（Memorylessness）**：
   $$\forall m, n \in \mathbb{Z}_+,\qquad P(X > m + n \mid X > m) \;=\; P(X > n)$$
   **当且仅当** $X \sim \mathrm{Geometric}(p)$（其中 $p := P(X = 1) \in (0, 1)$）！
2. **连续情形**：设正实值随机变量 $T > 0$ 满足 $P(T > t) > 0\;(\forall t > 0)$。则 $T$ 具有无记忆性：
   $$\forall s, t > 0,\qquad P(T > s + t \mid T > s) \;=\; P(T > t)$$
   **当且仅当** $T \sim \mathrm{Exp}(\lambda)$（其中 $\lambda > 0$）！

**【完整无跳步证明】**：
1. 记生存函数 $S(n) := P(X > n)$（$S(0) = 1$）。无记忆性等价于 $S(m + n) = S(m)S(n)$ 对一切 $m, n \ge 1$ 成立。记 $q := S(1) = P(X > 1) \in (0, 1)$，令 $p := 1 - q$。由数学归纳法立得 $S(n) = q^n = (1-p)^n$，故 $P(X = k) = S(k-1) - S(k) = (1-p)^{k-1} - (1-p)^k = (1-p)^{k-1}p$！
2. 连续情形记生存函数 $S(t) := P(T > t) \in (0, 1]$，它是**单调不增且右连续**函数，且满足柯西指数函数方程 $S(s + t) = S(s)S(t)$（$\forall s, t > 0$）：
   - 令 $a := S(1) \in (0, 1)$（若 $S(1)=1$，则由归纳 $S(n)=1$ 违背 $\lim_{t\to\infty}S(t)=0$！），定义 $\lambda := -\ln a > 0$，于是 $S(1) = e^{-\lambda}$；
   - 对任意正整数 $n$，归纳得 $S(n) = [S(1)]^n = e^{-\lambda n}$；对任意正整数 $m$，由 $[S(1/m)]^m = S(1) = e^{-\lambda}$ 及 $S > 0$ 得 $S(1/m) = e^{-\lambda/m}$；
   - 因而对一切正**有理数** $r = \frac{n}{m} \in \mathbb{Q}_{++}$，均有 $S(r) = [S(1/m)]^n = e^{-\lambda r}$；
   - 对任意正**无理数** $t > 0$，由 Ch 02 有理数稠密性，取单调递增有理列 $r_k \uparrow t$ 与单调递减有理列 $q_k \downarrow t$。因 $S$ 单调不增，夹逼得：
     $$e^{-\lambda q_k} \;=\; S(q_k) \;\le\; S(t) \;\le\; S(r_k) \;=\; e^{-\lambda r_k}$$
     令 $k \to \infty$，两边极限皆为 $e^{-\lambda t}$，故 $S(t) = e^{-\lambda t}$ 对一切 $t > 0$ 成立，即 $T \sim \mathrm{Exp}(\lambda)$！$\blacksquare$

---

### 4.2 连续分布家族全景与四大核心推导

先给出 11 大核心连续分布统一速查表（均采用率参数 $\lambda$ 约定，如 Gamma 密度含 $e^{-\lambda x}$）：

| 分布名称与记号 | 支撑集 | 密度函数 $p(x)$（或 $p(\mathbf{x})$） | 均值 | 方差 / 协方差 |
| :--- | :--- | :--- | :--- | :--- |
| **$\mathrm{Unif}(a, b)$** | $(a, b)$ | $\dfrac{1}{b-a}$ | $\dfrac{a+b}{2}$ | $\dfrac{(b-a)^2}{12}$ |
| **$\mathrm{Exp}(\lambda)$** | $(0, \infty)$ | $\lambda e^{-\lambda x}$ | $\dfrac{1}{\lambda}$ | $\dfrac{1}{\lambda^2}$ |
| **$\mathrm{Gamma}(\alpha, \lambda)$** | $(0, \infty)$ | $\dfrac{\lambda^\alpha}{\Gamma(\alpha)}x^{\alpha-1}e^{-\lambda x}$ | $\dfrac{\alpha}{\lambda}$ | $\dfrac{\alpha}{\lambda^2}$ |
| **$\chi_\nu^2 = \mathrm{Gamma}(\frac{\nu}{2}, \frac{1}{2})$** | $(0, \infty)$ | $\dfrac{1}{2^{\nu/2}\Gamma(\nu/2)}x^{\nu/2-1}e^{-x/2}$ | $\nu$ | $2\nu$ |
| **$\mathrm{Beta}(\alpha, \beta)$** | $(0, 1)$ | $\dfrac{\Gamma(\alpha+\beta)}{\Gamma(\alpha)\Gamma(\beta)}x^{\alpha-1}(1-x)^{\beta-1}$ | $\dfrac{\alpha}{\alpha+\beta}$ | $\dfrac{\alpha\beta}{(\alpha+\beta)^2(\alpha+\beta+1)}$ |
| **$\mathrm{Dirichlet}(\boldsymbol{\alpha})$** | $\Delta^{K-1}$ | $\dfrac{\Gamma(\alpha_0)}{\prod_{k=1}^K \Gamma(\alpha_k)}\prod_{k=1}^K x_k^{\alpha_k-1}$（$\alpha_0=\sum\alpha_k$） | $\dfrac{\alpha_k}{\alpha_0}$ | $\mathrm{Cov}(X_i,X_j)=\dfrac{\alpha_i(\alpha_0\delta_{ij}-\alpha_j)}{\alpha_0^2(\alpha_0+1)}$ |
| **$\mathrm{Laplace}(\mu, b)$** | $\mathbb{R}$ | $\dfrac{1}{2b}\exp\!\left(-\dfrac{|x-\mu|}{b}\right)$ | $\mu$ | $2b^2$ |
| **$\mathrm{Cauchy}(x_0, \gamma)$** | $\mathbb{R}$ | $\dfrac{\gamma}{\pi\big(\gamma^2 + (x-x_0)^2\big)}$ | 不存在 | 不存在 |
| **学生 $t_\nu$** | $\mathbb{R}$ | $\dfrac{\Gamma((\nu+1)/2)}{\sqrt{\nu\pi}\,\Gamma(\nu/2)}\left(1 + \dfrac{t^2}{\nu}\right)^{-(\nu+1)/2}$ | $0$（$\nu > 1$） | $\dfrac{\nu}{\nu-2}$（$\nu > 2$） |
| **$\mathrm{Wishart}\;\mathcal{W}_d(\nu, \mathbf{V})$** | $\mathbb{S}_{++}^d$ | $\dfrac{|\det\mathbf{S}|^{(\nu-d-1)/2}\exp\!\big(-\frac{1}{2}\mathrm{tr}(\mathbf{V}^{-1}\mathbf{S})\big)}{2^{\nu d/2}|\det\mathbf{V}|^{\nu/2}\Gamma_d(\nu/2)}$ | $\nu\mathbf{V}$ | $\mathrm{Cov}(S_{ij},S_{kl})=\nu(V_{ik}V_{jl}+V_{il}V_{jk})$ |
| **$\mathrm{Gumbel}(\mu, \beta)$** | $\mathbb{R}$ | $\dfrac{1}{\beta}\exp\!\left(-\dfrac{x-\mu}{\beta} - e^{-(x-\mu)/\beta}\right)$ | $\mu + \beta\gamma$ | $\dfrac{\pi^2}{6}\beta^2$ |

下面我们零跳步严格推导表中最容易在论文里看晕的**四个重磅高阶分布**！

#### 1. Dirichlet 分布的 Gamma 归一化起源与矩推导（定理 36.2）
设 $Y_1, \dots, Y_K$ 相互独立且 $Y_k \sim \mathrm{Gamma}(\alpha_k, 1)$（$\alpha_k > 0$）。记总和 $S := \sum_{k=1}^K Y_k$，总参数 $\alpha_0 := \sum_{k=1}^K \alpha_k$，定义归一化随机向量：
$$\mathbf{X} \;=\; (X_1, \dots, X_K)^\top \;:=\; \left(\frac{Y_1}{S},\; \dots,\; \frac{Y_K}{S}\right)^\top \;\in\; \Delta^{K-1}$$
则 **$\mathbf{X} \sim \mathrm{Dirichlet}(\alpha_1, \dots, \alpha_K)$，$S \sim \mathrm{Gamma}(\alpha_0, 1)$，且 $\mathbf{X}$ 与 $S$ 严格相互独立！**

**【完整无跳步证明（Ch 34 例题 34.1 的 $K$ 维推广）】**：
考察 $K$ 维双射 $(Y_1, \dots, Y_K) \mapsto (X_1, \dots, X_{K-1}, S)$（因为 $X_K = 1 - \sum_{k=1}^{K-1} X_k$）。逆变换为：
$$y_1 = s x_1, \quad \dots, \quad y_{K-1} = s x_{K-1}, \quad y_K = s\left(1 - \sum_{k=1}^{K-1} x_k\right)$$
计算逆向雅可比矩阵 $\mathbf{J}_{\mathbf{g}^{-1}}$（前 $K-1$ 列对 $x_1,\dots,x_{K-1}$ 求偏导，最后一列对 $s$ 求偏导）：
$$\mathbf{J}_{\mathbf{g}^{-1}}(x_1,\dots,x_{K-1}, s) \;=\; \begin{bmatrix} s & 0 & \cdots & 0 & x_1 \\ 0 & s & \cdots & 0 & x_2 \\ \vdots & \vdots & \ddots & \vdots & \vdots \\ 0 & 0 & \cdots & s & x_{K-1} \\ -s & -s & \cdots & -s & 1 - \sum_{k=1}^{K-1} x_k \end{bmatrix}$$
把前 $K-1$ 行**全部加到第 $K$ 行**（Ch 13 初等行倍加不改变行列式！）：第 $K$ 行前 $K-1$ 个元素瞬间全变 $0$，而右下角变成 $1 - \sum_{k=1}^{K-1} x_k + \sum_{k=1}^{K-1} x_k = 1$！矩阵直接化为**上三角矩阵**，对角元为 $s, s, \dots, s, 1$，故 $|\det \mathbf{J}_{\mathbf{g}^{-1}}| = s^{K-1}$！
套用 Ch 34 定理 34.4，记 $x_K := 1 - \sum_{k=1}^{K-1} x_k > 0$：
$$\begin{aligned}
p_{X_1,\dots,X_{K-1},S}(x_1,\dots,x_{K-1}, s) &\;=\; \left(\prod_{k=1}^K \frac{1}{\Gamma(\alpha_k)}(s x_k)^{\alpha_k - 1} e^{-s x_k}\right) s^{K-1} \\
&\;=\; \underbrace{\left[\frac{1}{\Gamma(\alpha_0)} s^{\alpha_0 - 1} e^{-s}\,\mathbf{1}_{\{s>0\}}\right]}_{p_{\mathrm{Gamma}(\alpha_0, 1)}(s)} \;\cdot\; \underbrace{\left[\frac{\Gamma(\alpha_0)}{\prod_{k=1}^K \Gamma(\alpha_k)}\prod_{k=1}^K x_k^{\alpha_k - 1}\,\mathbf{1}_{\{\mathbf{x}\in\Delta^{K-1}\}}\right]}_{p_{\mathrm{Dirichlet}(\boldsymbol{\alpha})}(\mathbf{x})}
\end{aligned}$$
（指数核对：$\sum_{k=1}^K (\alpha_k - 1) + (K - 1) = \alpha_0 - K + K - 1 = \alpha_0 - 1$，且 $\sum_{k=1}^K x_k = 1$！）
因子完美分离！瞬间顺推出均值与协方差（无需做任何高维多重积分！）：因 $Y_k = S X_k$ 且 $S \perp \mathbf{X}$，故 $\mathbb{E}[Y_k] = \mathbb{E}[S]\mathbb{E}[X_k] \implies \mathbb{E}[X_k] = \frac{\alpha_k}{\alpha_0}$；同理对 $i \neq j$，$\mathbb{E}[Y_i Y_j] = \mathbb{E}[S^2]\mathbb{E}[X_i X_j]$，因为 $\mathbb{E}[Y_i Y_j] = \alpha_i \alpha_j$ 且 $\mathbb{E}[S^2] = \alpha_0(\alpha_0 + 1)$，立刻得 $\mathbb{E}[X_i X_j] = \frac{\alpha_i\alpha_j}{\alpha_0(\alpha_0+1)}$，减去 $\frac{\alpha_i\alpha_j}{\alpha_0^2}$ 即得 $\mathrm{Cov}(X_i, X_j) = -\frac{\alpha_i\alpha_j}{\alpha_0^2(\alpha_0+1)}$！$\blacksquare$

#### 2. 学生 $t_\nu$ 分布的精确密度推导（定理 36.3）
设 $Z \sim \mathcal{N}(0, 1)$ 与 $V \sim \chi_\nu^2 = \mathrm{Gamma}(\frac{\nu}{2}, \frac{1}{2})$（$\nu > 0$）相互独立，定义：
$$T \;:=\; \frac{Z}{\sqrt{V / \nu}}$$
则 $T$ 的概率密度为 $p_{t_\nu}(t) = \dfrac{\Gamma\big(\frac{\nu+1}{2}\big)}{\sqrt{\nu\pi}\,\Gamma\big(\frac{\nu}{2}\big)}\left(1 + \dfrac{t^2}{\nu}\right)^{-(\nu+1)/2}$；当 $\nu = 1$ 时精确退化为 $\mathrm{Cauchy}(0, 1)$；当 $\nu \to \infty$ 时逐点收敛于标准正态密度 $\frac{1}{\sqrt{2\pi}}e^{-t^2/2}$。

**【完整无跳步证明】**：
用 Ch 34 增广辅助变量法：令 $(T, W) = (Z/\sqrt{V/\nu},\; V)$，逆变换为 $z = t\sqrt{w/\nu},\; v = w$（$w > 0$）。
逆向雅可比矩阵 $\mathbf{J}_{\mathbf{g}^{-1}}(t, w) = \begin{bmatrix} \sqrt{w/\nu} & \frac{t}{2\sqrt{\nu w}} \\ 0 & 1 \end{bmatrix}$，故 $|\det\mathbf{J}_{\mathbf{g}^{-1}}| = \sqrt{w/\nu}$！
套用定理 34.4 并对 $w \in (0, \infty)$ 边缘化积分：
$$\begin{aligned}
p_T(t) &\;=\; \int_0^{+\infty} \frac{1}{\sqrt{2\pi}}\exp\!\left(-\frac{t^2 w}{2\nu}\right) \cdot \frac{1}{2^{\nu/2}\Gamma(\nu/2)}w^{\nu/2 - 1}e^{-w/2}\cdot \sqrt{\frac{w}{\nu}}\,dw \\
&\;=\; \frac{1}{\sqrt{2\pi\nu}\,2^{\nu/2}\Gamma(\nu/2)}\int_0^{+\infty} w^{(\nu+1)/2 - 1}\exp\!\left(-\frac{1 + t^2/\nu}{2}\,w\right)dw
\end{aligned}$$
作一维换元 $u := \frac{1 + t^2/\nu}{2}\,w$，得 $\int_0^\infty w^{\alpha-1}e^{-cw}\,dw = \frac{\Gamma(\alpha)}{c^\alpha}$（此处 $\alpha = \frac{\nu+1}{2},\; c = \frac{1+t^2/\nu}{2}$）：
$$p_T(t) \;=\; \frac{1}{\sqrt{2\pi\nu}\,2^{\nu/2}\Gamma(\nu/2)}\cdot \frac{\Gamma\big(\frac{\nu+1}{2}\big)}{\left(\frac{1+t^2/\nu}{2}\right)^{(\nu+1)/2}} \;=\; \frac{\Gamma\big(\frac{\nu+1}{2}\big)}{\sqrt{\nu\pi}\,\Gamma\big(\frac{\nu}{2}\big)}\left(1 + \frac{t^2}{\nu}\right)^{-(\nu+1)/2}$$
（$2$ 的幂次精确抵消：$2^{1/2}\cdot 2^{\nu/2} = 2^{(\nu+1)/2}$！）
- 核对 $\nu = 1$：$\Gamma(1)=1,\; \Gamma(\frac{1}{2})=\sqrt{\pi}$，立刻得 $\frac{1}{\pi(1+t^2)}$，即 $\mathrm{Cauchy}(0,1)$！
- 核对 $\nu \to \infty$：由 Ch 03/08 Stirling 近似得系数 $\frac{\Gamma((\nu+1)/2)}{\sqrt{\nu\pi}\Gamma(\nu/2)} \to \frac{1}{\sqrt{2\pi}}$，而核函数 $(1 + \frac{t^2}{\nu})^{-(\nu+1)/2} \to e^{-t^2/2}$！$\blacksquare$

#### 3. Wishart 分布 $\mathcal{W}_d(\nu, \mathbf{V})$（正定矩阵空间上的卡方推广）
设 $\mathbf{z}_1, \dots, \mathbf{z}_\nu \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(\mathbf{0}, \mathbf{V})$（其中 $\mathbf{V} \in \mathbb{S}_{++}^d$，$\nu \ge d$ 为自由度），定义 $d\times d$ 随机对称矩阵：
$$\mathbf{S} \;:=\; \sum_{i=1}^\nu \mathbf{z}_i \mathbf{z}_i^\top \;=\; \mathbf{Z}^\top \mathbf{Z} \;\in\; \mathbb{S}_{++}^d \quad (\text{a.s.})$$
则称 $\mathbf{S}$ 服从参数为 $(\nu, \mathbf{V})$ 的 **$d$ 维 Wishart 分布**，记作 $\mathbf{S} \sim \mathcal{W}_d(\nu, \mathbf{V})$。
- **为什么需要 $\nu \ge d$ 才有密度？** 因为每个外积 $\mathbf{z}_i\mathbf{z}_i^\top$ 秩为 $1$，由 Ch 12 秩次可加性 $\mathrm{rank}(\mathbf{S}) \le \nu$；只有 $\nu \ge d$ 时 $\mathbf{S}$ 才几乎必然满秩落在开锥 $\mathbb{S}_{++}^d$ 内（维度为 $\frac{d(d+1)}{2}$）！
- **多元 Gamma 函数**：$\Gamma_d(a) := \pi^{d(d-1)/4}\prod_{j=1}^d \Gamma\!\left(a - \frac{j-1}{2}\right)$（$a > \frac{d-1}{2}$）。当 $d = 1$ 时 $\Gamma_1(\frac{\nu}{2}) = \Gamma(\frac{\nu}{2})$，Wishart 密度精确退化为标量卡方缩放分布 $V_{11}\chi_\nu^2$！
- **两大核心运算律（直接由定义 $\sum \mathbf{z}_i\mathbf{z}_i^\top$ 1 行秒证！）**：
  1. 均值：$\mathbb{E}[\mathbf{S}] = \sum_{i=1}^\nu \mathbb{E}[\mathbf{z}_i\mathbf{z}_i^\top] = \nu\mathbf{V}$；
  2. 独立可加性与合同变换封闭性：若 $\mathbf{S}_1 \sim \mathcal{W}_d(\nu_1, \mathbf{V})$ 与 $\mathbf{S}_2 \sim \mathcal{W}_d(\nu_2, \mathbf{V})$ 独立，则 $\mathbf{S}_1 + \mathbf{S}_2 \sim \mathcal{W}_d(\nu_1 + \nu_2, \mathbf{V})$；对任意行满秩常阵 $\mathbf{A} \in \mathbb{R}^{m\times d}$，$\mathbf{A}\mathbf{S}\mathbf{A}^\top \sim \mathcal{W}_m(\nu, \mathbf{A}\mathbf{V}\mathbf{A}^\top)$！

#### 4. Gumbel 极值分布的起源
设 $E_1, \dots, E_n \stackrel{\text{i.i.d.}}{\sim} \mathrm{Exp}(1)$，记最大值 $M_n := \max_{1\le i\le n} E_i$。由于 $M_n$ 随 $n$ 按 $\ln n$ 向右漂移（回忆 Ch 34 例题 34.2(c)：$\mathbb{E}[M_n] = H_n \approx \ln n + \gamma$！），将其向左平移 $\ln n$，直接由 Ch 34 次序统计量定理 34.5 算 $M_n - \ln n$ 的精确 CDF（对 $x > -\ln n$）：
$$P(M_n - \ln n \le x) \;=\; P(M_n \le x + \ln n) \;=\; \big(1 - e^{-(x + \ln n)}\big)^n \;=\; \left(1 - \frac{e^{-x}}{n}\right)^n \;\xrightarrow{n\to\infty}\; \exp\!\big(-e^{-x}\big)$$
右侧求导得 $p(x) = \exp(-x - e^{-x})$（$x \in \mathbb{R}$），这正是**标准 Gumbel 分布 $\mathrm{Gumbel}(0, 1)$**！它的均值恰为欧拉常数 $\gamma$、方差恰为 $\frac{\pi^2}{6}$，且满足令人惊叹的 **Gumbel-Max 独立性恒等式**（详见例题 36.2 完整手证！）。

---

### 4.3 多元高斯分布完整推导与 Schur 补条件分布

#### 定义 36.1（多元高斯分布的统一严格定义——兼容退化与非退化！）
称 $d$ 维随机向量 $\mathbf{X} \in \mathbb{R}^d$ 服从均值为 $\boldsymbol{\mu} \in \mathbb{R}^d$、协方差矩阵为 $\boldsymbol{\Sigma} \in \mathbb{S}_+^d$（半正定）的**多元高斯分布（Multivariate Gaussian / Normal Distribution）**，记作 $\mathbf{X} \sim \mathcal{N}(\boldsymbol{\mu}, \boldsymbol{\Sigma})$，是指其联合特征函数为：
$$\varphi_{\mathbf{X}}(\mathbf{t}) \;:=\; \mathbb{E}\big[e^{i\mathbf{t}^\top \mathbf{X}}\big] \;=\; \exp\!\left(i\mathbf{t}^\top \boldsymbol{\mu} - \frac{1}{2}\mathbf{t}^\top \boldsymbol{\Sigma} \mathbf{t}\right), \qquad \forall \mathbf{t} \in \mathbb{R}^d$$

#### 定理 36.4（多元高斯的四大等价刻画、密度推导与三大基本运算律）
1. **等价刻画（Cramér-Wold 降维与仿射构造）**：以下三条完全等价：
   - (a) $\mathbf{X} \sim \mathcal{N}(\boldsymbol{\mu}, \boldsymbol{\Sigma})$；
   - (b) 对**任意**常向量 $\mathbf{t} \in \mathbb{R}^d$，一维线性投影 $\mathbf{t}^\top \mathbf{X} \sim \mathcal{N}(\mathbf{t}^\top\boldsymbol{\mu},\; \mathbf{t}^\top\boldsymbol{\Sigma}\mathbf{t})$（方差为 $0$ 时理解为退化常数）；
   - (c) 存在矩阵 $\mathbf{A} \in \mathbb{R}^{d\times r}$（满足 $\mathbf{A}\mathbf{A}^\top = \boldsymbol{\Sigma}$）与独立标准正态向量 $\mathbf{Z} \sim \mathcal{N}(\mathbf{0}, \mathbf{I}_r)$，使 $\mathbf{X} \stackrel{d}{=} \boldsymbol{\mu} + \mathbf{A}\mathbf{Z}$。
2. **非退化密度公式（$\boldsymbol{\Sigma} \succ \mathbf{O}$）**：当 $\boldsymbol{\Sigma}$ 严格正定时，$\mathbf{X}$ 具有密度：
   $$p_{\mathbf{X}}(\mathbf{x}) \;=\; \frac{1}{(2\pi)^{d/2}(\det\boldsymbol{\Sigma})^{1/2}}\exp\!\left(-\frac{1}{2}(\mathbf{x}-\boldsymbol{\mu})^\top \boldsymbol{\Sigma}^{-1}(\mathbf{x}-\boldsymbol{\mu})\right)$$
   且二次型马氏距离平方 $D_M^2 := (\mathbf{X}-\boldsymbol{\mu})^\top\boldsymbol{\Sigma}^{-1}(\mathbf{X}-\boldsymbol{\mu}) \sim \chi_d^2$！
3. **仿射封闭与边际切片**：对任意 $\mathbf{B}\in\mathbb{R}^{m\times d},\;\mathbf{c}\in\mathbb{R}^m$，有 $\mathbf{B}\mathbf{X}+\mathbf{c} \sim \mathcal{N}(\mathbf{B}\boldsymbol{\mu}+\mathbf{c},\; \mathbf{B}\boldsymbol{\Sigma}\mathbf{B}^\top)$；分块向量 $\mathbf{X} = (\mathbf{X}_1^\top, \mathbf{X}_2^\top)^\top$ 的边缘分布直接切片即得 $\mathbf{X}_1 \sim \mathcal{N}(\boldsymbol{\mu}_1, \boldsymbol{\Sigma}_{11})$！
4. **联合高斯下“不相关 $\iff$ 独立”**：分块 $\mathbf{X}_1, \mathbf{X}_2$ 相互独立 $\iff \boldsymbol{\Sigma}_{12} = \mathrm{Cov}(\mathbf{X}_1, \mathbf{X}_2) = \mathbf{O}$！

**【完整无跳步证明】**：
1. **等价刻画**：
   - $(a) \iff (b)$：对固定 $\mathbf{t}\in\mathbb{R}^d$ 与 $s \in \mathbb{R}$，$\varphi_{\mathbf{t}^\top\mathbf{X}}(s) = \varphi_{\mathbf{X}}(s\mathbf{t}) = \exp(i(\mathbf{t}^\top\boldsymbol{\mu})s - \frac{1}{2}(\mathbf{t}^\top\boldsymbol{\Sigma}\mathbf{t})s^2)$，由 Ch 35 唯一性定理等价于 $\mathbf{t}^\top\mathbf{X} \sim \mathcal{N}(\mathbf{t}^\top\boldsymbol{\mu}, \mathbf{t}^\top\boldsymbol{\Sigma}\mathbf{t})$！
   - $(c) \iff (a)$：因 $\boldsymbol{\Sigma}\succeq\mathbf{O}$，由 Ch 16 谱定理存在 $\mathbf{A} = \boldsymbol{\Sigma}^{1/2}$ 使 $\mathbf{A}\mathbf{A}^\top = \boldsymbol{\Sigma}$。取 $\mathbf{Z}\sim\mathcal{N}(\mathbf{0}, \mathbf{I}_d)$（各分量独立标准正态），直接计算 $\boldsymbol{\mu} + \mathbf{A}\mathbf{Z}$ 的特征函数：
     $$\mathbb{E}\big[e^{i\mathbf{t}^\top(\boldsymbol{\mu}+\mathbf{A}\mathbf{Z})}\big] \;=\; e^{i\mathbf{t}^\top\boldsymbol{\mu}}\,\mathbb{E}\big[e^{i(\mathbf{A}^\top\mathbf{t})^\top\mathbf{Z}}\big] \;=\; e^{i\mathbf{t}^\top\boldsymbol{\mu}}\prod_{j=1}^d e^{-\frac{1}{2}(\mathbf{A}^\top\mathbf{t})_j^2} \;=\; \exp\!\left(i\mathbf{t}^\top\boldsymbol{\mu} - \frac{1}{2}\mathbf{t}^\top\mathbf{A}\mathbf{A}^\top\mathbf{t}\right)$$
     由 Ch 35 多维唯一性定理立得 $\mathbf{X} \stackrel{d}{=} \boldsymbol{\mu} + \mathbf{A}\mathbf{Z}$！
2. **密度与马氏距离卡方律**：当 $\boldsymbol{\Sigma}\succ\mathbf{O}$ 时，由 Ch 16 存在可逆下三角 Cholesky 因子 $\mathbf{L}$ 使 $\boldsymbol{\Sigma}=\mathbf{L}\mathbf{L}^\top$（且 $\det\mathbf{L} = (\det\boldsymbol{\Sigma})^{1/2} > 0$）。对双射 $\mathbf{x} = \boldsymbol{\mu} + \mathbf{L}\mathbf{z}$（逆变换 $\mathbf{z} = \mathbf{L}^{-1}(\mathbf{x}-\boldsymbol{\mu})$，逆雅可比 $|\det\mathbf{L}^{-1}| = (\det\boldsymbol{\Sigma})^{-1/2}$）套用 Ch 34 定理 34.4：
   $$p_{\mathbf{X}}(\mathbf{x}) \;=\; \frac{1}{(2\pi)^{d/2}}\exp\!\left(-\frac{1}{2}\|\mathbf{L}^{-1}(\mathbf{x}-\boldsymbol{\mu})\|_2^2\right)\cdot(\det\boldsymbol{\Sigma})^{-1/2}$$
   展开 $\|\mathbf{L}^{-1}(\mathbf{x}-\boldsymbol{\mu})\|_2^2 = (\mathbf{x}-\boldsymbol{\mu})^\top (\mathbf{L}^{-\top}\mathbf{L}^{-1})(\mathbf{x}-\boldsymbol{\mu}) = (\mathbf{x}-\boldsymbol{\mu})^\top \boldsymbol{\Sigma}^{-1}(\mathbf{x}-\boldsymbol{\mu})$！而且它恰好等于 $\|\mathbf{Z}\|_2^2 = \sum_{j=1}^d Z_j^2 \sim \chi_d^2$！
3. **仿射、边际与独立性**：
   - $\varphi_{\mathbf{BX}+\mathbf{c}}(\mathbf{s}) = e^{i\mathbf{s}^\top\mathbf{c}}\varphi_{\mathbf{X}}(\mathbf{B}^\top\mathbf{s}) = \exp\big(i\mathbf{s}^\top(\mathbf{B}\boldsymbol{\mu}+\mathbf{c}) - \frac{1}{2}\mathbf{s}^\top(\mathbf{B}\boldsymbol{\Sigma}\mathbf{B}^\top)\mathbf{s}\big)$，仿射封闭瞬间证毕！取 $\mathbf{B} = [\mathbf{I}_{d_1}, \mathbf{O}]$ 即得边际分布！
   - 若 $\boldsymbol{\Sigma}_{12} = \mathbf{O}$，则 $\mathbf{t}^\top\boldsymbol{\Sigma}\mathbf{t} = \mathbf{t}_1^\top\boldsymbol{\Sigma}_{11}\mathbf{t}_1 + \mathbf{t}_2^\top\boldsymbol{\Sigma}_{22}\mathbf{t}_2$，于是联合特征函数精准分解为 $\varphi_{\mathbf{X}}(\mathbf{t}_1, \mathbf{t}_2) = \varphi_{\mathbf{X}_1}(\mathbf{t}_1)\varphi_{\mathbf{X}_2}(\mathbf{t}_2)$，由 Ch 35 推论 35.1（Kac 独立判据）立证 $\mathbf{X}_1 \perp \mathbf{X}_2$！$\blacksquare$

> **⚠️ 易错陷阱 1（边缘都是高斯 $\nRightarrow$ 联合是高斯！此时不相关也绝推不出独立！）**：
> 构造经典反例：设 $X \sim \mathcal{N}(0, 1)$，另取与 $X$ 独立的对称符号变量 $S$（$P(S=+1)=P(S=-1)=\frac{1}{2}$），令 $Y := S X$。
> - **检验边缘**：因标准正态对称，给定 $S=\pm 1$ 时 $Y \sim \mathcal{N}(0,1)$，故 $Y \sim \mathcal{N}(0,1)$！
> - **检验相关性**：$\mathrm{Cov}(X, Y) = \mathbb{E}[S X^2] = \mathbb{E}[S]\mathbb{E}[X^2] = 0\cdot 1 = 0$（完全不相关！）；
> - **检验联合高斯性与独立性**：$P(X + Y = 0) \ge P(S = -1) = \frac{1}{2}$！$X + Y$ 在 $0$ 处有 $\frac{1}{2}$ 的离散跳跃原子，绝不可能是连续高斯分布（违背定理 36.4(b)）！且 $|Y| = |X|$ 暴露了 $X$ 与 $Y$ 极度相依！

---

#### 定理 36.5（多元高斯条件分布——Schur 补与精度矩阵双视角！）
设联合高斯随机向量 $\mathbf{X} = \begin{bmatrix}\mathbf{X}_1 \\ \mathbf{X}_2\end{bmatrix} \sim \mathcal{N}\!\left(\begin{bmatrix}\boldsymbol{\mu}_1 \\ \boldsymbol{\mu}_2\end{bmatrix},\; \begin{bmatrix}\boldsymbol{\Sigma}_{11} & \boldsymbol{\Sigma}_{12} \\ \boldsymbol{\Sigma}_{21} & \boldsymbol{\Sigma}_{22}\end{bmatrix}\right)$，其中 $\mathbf{X}_1 \in \mathbb{R}^{d_1},\; \mathbf{X}_2 \in \mathbb{R}^{d_2}$，且假设 $\boldsymbol{\Sigma}_{22} \succ \mathbf{O}$ 可逆。
1. **协方差视角（Schur 补公式）**：给定 $\mathbf{X}_2 = \mathbf{x}_2$，$\mathbf{X}_1$ 的精确条件分布仍为多元高斯：
   $$\mathbf{X}_1 \mid (\mathbf{X}_2 = \mathbf{x}_2) \;\sim\; \mathcal{N}\!\Big(\boldsymbol{\mu}_{1|2}(\mathbf{x}_2),\;\; \boldsymbol{\Sigma}_{1|2}\Big)$$
   其中条件均值与条件协方差矩阵分别为：
   $$\boldsymbol{\mu}_{1|2}(\mathbf{x}_2) \;=\; \boldsymbol{\mu}_1 + \boldsymbol{\Sigma}_{12}\boldsymbol{\Sigma}_{22}^{-1}(\mathbf{x}_2 - \boldsymbol{\mu}_2), \qquad \boldsymbol{\Sigma}_{1|2} \;=\; \boldsymbol{\Sigma}_{11} - \boldsymbol{\Sigma}_{12}\boldsymbol{\Sigma}_{22}^{-1}\boldsymbol{\Sigma}_{21}$$
   注意 $\boldsymbol{\Sigma}_{1|2}$ 正是 [Ch 13](./ch13_determinants_schur_woodbury.md) 中 $\boldsymbol{\Sigma}_{22}$ 在 $\boldsymbol{\Sigma}$ 中的 **Schur 补 $\boldsymbol{\Sigma}/\boldsymbol{\Sigma}_{22}$**！
2. **精度矩阵视角（$\boldsymbol{\Sigma}\succ\mathbf{O}$ 时）**：记**精度矩阵（Precision Matrix）** $\boldsymbol{\Lambda} := \boldsymbol{\Sigma}^{-1} = \begin{bmatrix}\boldsymbol{\Lambda}_{11} & \boldsymbol{\Lambda}_{12} \\ \boldsymbol{\Lambda}_{21} & \boldsymbol{\Lambda}_{22}\end{bmatrix}$，则上述条件参数可极简地写为：
   $$\boldsymbol{\Sigma}_{1|2} \;=\; \boldsymbol{\Lambda}_{11}^{-1}, \qquad \boldsymbol{\mu}_{1|2}(\mathbf{x}_2) \;=\; \boldsymbol{\mu}_1 - \boldsymbol{\Lambda}_{11}^{-1}\boldsymbol{\Lambda}_{12}(\mathbf{x}_2 - \boldsymbol{\mu}_2)$$
   **核心推论（精度矩阵零元 $\iff$ 条件独立）**：对任意 $i \neq j$，记其余所有分量为 $\mathbf{X}_{-\{i,j\}}$，则：
   $$\Lambda_{ij} \;=\; 0 \quad\iff\quad X_i \;\perp\; X_j \;\big|\; \mathbf{X}_{-\{i,j\}}$$

**【完整无跳步双路证明】**：
- **证明第 1 条（正交解耦法——仅 5 行且不要求 $\boldsymbol{\Sigma}_{11}$ 可逆！）**：
  定义线性增益矩阵 $\mathbf{K} := \boldsymbol{\Sigma}_{12}\boldsymbol{\Sigma}_{22}^{-1} \in \mathbb{R}^{d_1\times d_2}$，构造消去相关性后的残差随机向量：
  $$\mathbf{U} \;:=\; \mathbf{X}_1 - \mathbf{K}\mathbf{X}_2$$
  1. 考察增广向量 $\begin{bmatrix}\mathbf{U} \\ \mathbf{X}_2\end{bmatrix} = \begin{bmatrix}\mathbf{I}_{d_1} & -\mathbf{K} \\ \mathbf{O} & \mathbf{I}_{d_2}\end{bmatrix}\begin{bmatrix}\mathbf{X}_1 \\ \mathbf{X}_2\end{bmatrix}$。由定理 36.4 仿射封闭性，它仍是**联合多元高斯向量**！
  2. 计算 $\mathbf{U}$ 与 $\mathbf{X}_2$ 的互协方差矩阵（利用 $\boldsymbol{\Sigma}_{21} = \boldsymbol{\Sigma}_{12}^\top$）：
     $$\mathrm{Cov}(\mathbf{U}, \mathbf{X}_2) \;=\; \mathrm{Cov}(\mathbf{X}_1, \mathbf{X}_2) - \mathbf{K}\,\mathrm{Cov}(\mathbf{X}_2, \mathbf{X}_2) \;=\; \boldsymbol{\Sigma}_{12} - \boldsymbol{\Sigma}_{12}\boldsymbol{\Sigma}_{22}^{-1}\boldsymbol{\Sigma}_{22} \;=\; \mathbf{O}$$
  3. 由定理 36.4(4)（联合高斯下不相关即独立），**$\mathbf{U}$ 与 $\mathbf{X}_2$ 严格相互独立**！
  4. 顺手算出独立残差 $\mathbf{U}$ 自身的均值与协方差：
     $$\mathbb{E}[\mathbf{U}] = \boldsymbol{\mu}_1 - \mathbf{K}\boldsymbol{\mu}_2$$
     $$\mathrm{Cov}(\mathbf{U}) = \boldsymbol{\Sigma}_{11} - \mathbf{K}\boldsymbol{\Sigma}_{21} - \boldsymbol{\Sigma}_{12}\mathbf{K}^\top + \mathbf{K}\boldsymbol{\Sigma}_{22}\mathbf{K}^\top = \boldsymbol{\Sigma}_{11} - \boldsymbol{\Sigma}_{12}\boldsymbol{\Sigma}_{22}^{-1}\boldsymbol{\Sigma}_{21}$$
     （中间与末尾项：$- \boldsymbol{\Sigma}_{12}\boldsymbol{\Sigma}_{22}^{-1}\boldsymbol{\Sigma}_{21} + \boldsymbol{\Sigma}_{12}\boldsymbol{\Sigma}_{22}^{-1}\boldsymbol{\Sigma}_{22}\boldsymbol{\Sigma}_{22}^{-1}\boldsymbol{\Sigma}_{21} = \mathbf{O}$ 精准抵消！）
  5. 最后将 $\mathbf{X}_1$ 写回 $\mathbf{X}_1 = \mathbf{U} + \mathbf{K}\mathbf{X}_2$。因为 $\mathbf{U} \perp \mathbf{X}_2$，在给定 $\mathbf{X}_2 = \mathbf{x}_2$ 的条件下，$\mathbf{K}\mathbf{x}_2$ 只是确定性平移向量，而 $\mathbf{U}$ 的条件分布就是其自身无条件分布 $\mathcal{N}(\boldsymbol{\mu}_1 - \mathbf{K}\boldsymbol{\mu}_2,\; \boldsymbol{\Sigma}_{1|2})$！平移相加立得：
     $$\mathbf{X}_1 \mid (\mathbf{X}_2 = \mathbf{x}_2) \;\sim\; \mathcal{N}\!\big(\boldsymbol{\mu}_1 + \mathbf{K}(\mathbf{x}_2 - \boldsymbol{\mu}_2),\;\; \boldsymbol{\Sigma}_{1|2}\big)$$
- **证明第 2 条（直接调用 Ch 13 Banachiewicz 分块求逆公式！）**：
  由 [Ch 13](./ch13_determinants_schur_woodbury.md) 定理 13.7（Banachiewicz 分块矩阵逆），$\boldsymbol{\Lambda} = \boldsymbol{\Sigma}^{-1}$ 的左上块与右上块精确满足：
  $$\boldsymbol{\Lambda}_{11} \;=\; (\boldsymbol{\Sigma}/\boldsymbol{\Sigma}_{22})^{-1} \;=\; \boldsymbol{\Sigma}_{1|2}^{-1}, \qquad \boldsymbol{\Lambda}_{12} \;=\; -\boldsymbol{\Lambda}_{11}\boldsymbol{\Sigma}_{12}\boldsymbol{\Sigma}_{22}^{-1}$$
  立刻反解出 $\boldsymbol{\Sigma}_{1|2} = \boldsymbol{\Lambda}_{11}^{-1}$ 与 $\boldsymbol{\Sigma}_{12}\boldsymbol{\Sigma}_{22}^{-1} = -\boldsymbol{\Lambda}_{11}^{-1}\boldsymbol{\Lambda}_{12}$！
  - **证明条件独立推论**：令 $\mathbf{X}_1 = (X_i, X_j)^\top \in \mathbb{R}^2$，$\mathbf{X}_2 = \mathbf{X}_{-\{i,j\}}$。则给定 $\mathbf{X}_2$ 时二元向量 $(X_i, X_j)^\top$ 的条件协方差矩阵为 $2\times 2$ 逆阵 $\boldsymbol{\Lambda}_{11}^{-1} = \begin{bmatrix}\Lambda_{ii} & \Lambda_{ij} \\ \Lambda_{ji} & \Lambda_{jj}\end{bmatrix}^{-1} = \frac{1}{\det\boldsymbol{\Lambda}_{11}}\begin{bmatrix}\Lambda_{jj} & -\Lambda_{ij} \\ -\Lambda_{ji} & \Lambda_{ii}\end{bmatrix}$！其非对角条件协方差等于 $-\frac{\Lambda_{ij}}{\det\boldsymbol{\Lambda}_{11}}$，故在条件联合高斯下，$X_i \perp X_j \mid \mathbf{X}_{-\{i,j\}} \iff$ 条件协方差为 $0 \iff \Lambda_{ij} = 0$！$\blacksquare$

---

### 4.4 指数族统一框架（Exponential Family）

#### 定义 36.2（规范指数族 Canonical Exponential Family）
设 $\nu$ 是样本空间 $\mathcal{X}$ 上的基础参考测度（离散情形取计数测度，连续情形取 Lebesgue 测度）。如果一族由参数 $\boldsymbol{\eta} \in \mathbb{R}^k$ 索引的概率分布密度（Radon-Nikodym 导数 $\frac{dP_{\boldsymbol{\eta}}}{d\nu}$）能写成如下**规范形式（Canonical Form）**：
$$p(\mathbf{x} \mid \boldsymbol{\eta}) \;=\; h(\mathbf{x})\,\exp\!\Big(\langle \boldsymbol{\eta},\; \mathbf{T}(\mathbf{x})\rangle - A(\boldsymbol{\eta})\Big)$$
则称该分布族为一个 **$k$ 参数指数族（Exponential Family）**。其中：

| 符号 | 名称 | 数学角色与性质 |
| :--- | :--- | :--- |
| $h(\mathbf{x}) \ge 0$ | 基测度承载函数（Base Measure） | 只依赖样本 $\mathbf{x}$，不含任何参数 $\boldsymbol{\eta}$；**支撑集 $\{h(\mathbf{x})>0\}$ 必须与参数无关！** |
| $\mathbf{T}(\mathbf{x}) \in \mathbb{R}^k$ | **充分统计量（Sufficient Statistic）** | 从原始样本 $\mathbf{x}$ 中提取出的全部与参数 $\boldsymbol{\eta}$ 耦合的信息摘要 |
| $\boldsymbol{\eta} \in \Omega_{\text{nat}}$ | **自然参数（Natural Parameter）** | 与 $\mathbf{T}(\mathbf{x})$ 做内积的线性坐标；自然参数域 $\Omega_{\text{nat}} := \{\boldsymbol{\eta}\in\mathbb{R}^k : A(\boldsymbol{\eta}) < \infty\}$ |
| $A(\boldsymbol{\eta})$ | **对数配分函数（Log-Partition Function）** | 强制总积分为 $1$ 的归一化对数常数：$A(\boldsymbol{\eta}) := \ln \int_{\mathcal{X}} h(\mathbf{x})\,\exp\!\big(\langle \boldsymbol{\eta}, \mathbf{T}(\mathbf{x})\rangle\big)\,d\nu(\mathbf{x})$ |

#### 定理 36.6（指数族三大核心数学定理——凸性、求导产矩与共轭闭合！）
对任意规范指数族 $p(\mathbf{x}\mid\boldsymbol{\eta}) = h(\mathbf{x})\exp(\langle\boldsymbol{\eta},\mathbf{T}(\mathbf{x})\rangle - A(\boldsymbol{\eta}))$：
1. **凸性定理**：自然参数域 $\Omega_{\text{nat}} \subseteq \mathbb{R}^k$ 必为**凸集**，且对数配分函数 $A(\boldsymbol{\eta})$ 在 $\Omega_{\text{nat}}$ 上必为**凸函数**；
2. **对数配分函数求导产出全部矩与协方差**：在 $\Omega_{\text{nat}}$ 的任意内点 $\boldsymbol{\eta}$ 处，$A(\boldsymbol{\eta}) \in C^\infty$，且其梯度与海森矩阵精确等于充分统计量的期望与协方差矩阵：
   $$\nabla_{\boldsymbol{\eta}} A(\boldsymbol{\eta}) \;=\; \mathbb{E}_{\boldsymbol{\eta}}\big[\mathbf{T}(\mathbf{X})\big], \qquad \nabla^2_{\boldsymbol{\eta}} A(\boldsymbol{\eta}) \;=\; \mathrm{Cov}_{\boldsymbol{\eta}}\big(\mathbf{T}(\mathbf{X})\big) \;\succeq\; \mathbf{O}$$
   （若不存在非零常向量 $\mathbf{c}$ 使 $\mathbf{c}^\top \mathbf{T}(\mathbf{X})$ a.s. 为常数——称为**最小表示 Minimal Representation**——则 $\nabla^2 A(\boldsymbol{\eta}) \succ \mathbf{O}$，故 $A(\boldsymbol{\eta})$ **严格凸**，且自然参数 $\boldsymbol{\eta}$ 与均值参数 $\boldsymbol{\mu}_T := \mathbb{E}_{\boldsymbol{\eta}}[\mathbf{T}(\mathbf{X})]$ 形成一一双射！）
3. **共轭先验统一构造定理**：若对参数 $\boldsymbol{\eta} \in \Omega_{\text{nat}}$ 赋予如下形式的先验密度（超参数 $\boldsymbol{\tau}_0 \in \mathbb{R}^k,\; \nu_0 > 0$ 使归一化积分有限）：
   $$\pi(\boldsymbol{\eta} \mid \boldsymbol{\tau}_0, \nu_0) \;\propto\; \exp\!\Big(\langle \boldsymbol{\eta},\; \boldsymbol{\tau}_0\rangle - \nu_0\,A(\boldsymbol{\eta})\Big)$$
   则在观测到 $n$ 个独立同分布样本 $\mathbf{x}_1, \dots, \mathbf{x}_n \stackrel{\text{i.i.d.}}{\sim} p(\cdot\mid\boldsymbol{\eta})$ 后，贝叶斯后验密度**依然属于同一个分布族**，且超参数只需极简加法更新：
   $$\pi(\boldsymbol{\eta} \mid \mathbf{x}_1, \dots, \mathbf{x}_n) \;=\; \pi(\boldsymbol{\eta} \mid \boldsymbol{\tau}_n, \nu_n), \qquad \boldsymbol{\tau}_n \;=\; \boldsymbol{\tau}_0 + \sum_{i=1}^n \mathbf{T}(\mathbf{x}_i), \qquad \nu_n \;=\; \nu_0 + n$$

**【完整无跳步证明】**：
1. **证明凸性（4 行 Ch 30 积分 Hölder 不等式！）**：
   任取 $\boldsymbol{\eta}_1, \boldsymbol{\eta}_2 \in \Omega_{\text{nat}}$ 与 $\theta \in (0, 1)$，记 $\boldsymbol{\eta}_\theta := \theta\boldsymbol{\eta}_1 + (1-\theta)\boldsymbol{\eta}_2$。记配分函数 $Z(\boldsymbol{\eta}) := e^{A(\boldsymbol{\eta})} = \int_{\mathcal{X}} h(\mathbf{x})e^{\langle\boldsymbol{\eta},\mathbf{T}(\mathbf{x})\rangle}\,d\nu(\mathbf{x})$。
   令共轭指数 $p := \frac{1}{\theta} > 1$ 与 $q := \frac{1}{1-\theta} > 1$（满足 $\frac{1}{p}+\frac{1}{q}=1$），将乘积拆开并直接套用 **Ch 30 积分 Hölder 不等式**：
   $$\begin{aligned}
   Z(\boldsymbol{\eta}_\theta) &\;=\; \int_{\mathcal{X}} \Big[h(\mathbf{x})e^{\langle\boldsymbol{\eta}_1,\mathbf{T}(\mathbf{x})\rangle}\Big]^{\theta} \Big[h(\mathbf{x})e^{\langle\boldsymbol{\eta}_2,\mathbf{T}(\mathbf{x})\rangle}\Big]^{1-\theta}\,d\nu(\mathbf{x}) \\
   &\;\le\; \left(\int_{\mathcal{X}} h(\mathbf{x})e^{\langle\boldsymbol{\eta}_1,\mathbf{T}(\mathbf{x})\rangle}\,d\nu(\mathbf{x})\right)^{\theta} \left(\int_{\mathcal{X}} h(\mathbf{x})e^{\langle\boldsymbol{\eta}_2,\mathbf{T}(\mathbf{x})\rangle}\,d\nu(\mathbf{x})\right)^{1-\theta} \;=\; Z(\boldsymbol{\eta}_1)^\theta Z(\boldsymbol{\eta}_2)^{1-\theta} \;<\; \infty
   \end{aligned}$$
   这就先证了 $\boldsymbol{\eta}_\theta \in \Omega_{\text{nat}}$（凸集！），再两边取自然对数立得：
   $$A\big(\theta\boldsymbol{\eta}_1 + (1-\theta)\boldsymbol{\eta}_2\big) \;\le\; \theta A(\boldsymbol{\eta}_1) + (1-\theta)A(\boldsymbol{\eta}_2)$$
   即 $A(\boldsymbol{\eta})$ 是凸函数！
2. **证明 $\nabla A = \mathbb{E}[\mathbf{T}]$ 与 $\nabla^2 A = \mathrm{Cov}(\mathbf{T})$（两种完全自洽的优雅路线！）**：
   - **路线（DCT 积分号下求导，无缝对接 Ch 35 定理 35.3！）**：在 $\Omega_{\text{nat}}$ 的内点 $\boldsymbol{\eta}$ 处，存在 $\delta > 0$ 使开球 $B(\boldsymbol{\eta}, \delta) \subseteq \Omega_{\text{nat}}$。这意味着对充分小的增量 $\mathbf{s} \in \mathbb{R}^k$（$\|\mathbf{s}\|_2 < \delta$），随机向量 $\mathbf{T}(\mathbf{X})$ 在 $P_{\boldsymbol{\eta}}$ 下的联合 MGF 有限且精确等于：
     $$M_{\mathbf{T}}(\mathbf{s}) \;=\; \mathbb{E}_{\boldsymbol{\eta}}\big[e^{\langle\mathbf{s}, \mathbf{T}(\mathbf{X})\rangle}\big] \;=\; \int_{\mathcal{X}} h(\mathbf{x})e^{\langle\boldsymbol{\eta}+\mathbf{s},\mathbf{T}(\mathbf{x})\rangle - A(\boldsymbol{\eta})}\,d\nu(\mathbf{x}) \;=\; \frac{Z(\boldsymbol{\eta}+\mathbf{s})}{Z(\boldsymbol{\eta})} \;=\; \exp\!\big(A(\boldsymbol{\eta}+\mathbf{s}) - A(\boldsymbol{\eta})\big)$$
     两侧取自然对数！**震撼发现**：$\mathbf{T}(\mathbf{X})$ 在分布 $P_{\boldsymbol{\eta}}$ 下的**累积量生成函数（CGF）**竟然精确等于：
     $$K_{\mathbf{T}}(\mathbf{s}) \;=\; \ln M_{\mathbf{T}}(\mathbf{s}) \;=\; A(\boldsymbol{\eta} + \mathbf{s}) - A(\boldsymbol{\eta})$$
     直接对 $\mathbf{s}$ 在 $\mathbf{s} = \mathbf{0}$ 处求梯度与海森矩阵（由 Ch 35 定理 35.3 & 35.7，DCT 合法保证 $C^\infty$ 无穷可微！），瞬间得出：
     $$\nabla_{\boldsymbol{\eta}} A(\boldsymbol{\eta}) = \nabla_{\mathbf{s}} K_{\mathbf{T}}(\mathbf{0}) = \mathbb{E}_{\boldsymbol{\eta}}\big[\mathbf{T}(\mathbf{X})\big], \qquad \nabla^2_{\boldsymbol{\eta}} A(\boldsymbol{\eta}) = \nabla^2_{\mathbf{s}} K_{\mathbf{T}}(\mathbf{0}) = \mathrm{Cov}_{\boldsymbol{\eta}}\big(\mathbf{T}(\mathbf{X})\big) \succeq \mathbf{O}$$
3. **证明共轭闭合定理**：给定 $n$ 个 i.i.d. 观测 $\mathbf{x}_1,\dots,\mathbf{x}_n$，联合似然为：
   $$p(\mathbf{x}_1,\dots,\mathbf{x}_n \mid \boldsymbol{\eta}) \;=\; \left(\prod_{i=1}^n h(\mathbf{x}_i)\right)\exp\!\left(\left\langle \boldsymbol{\eta},\; \sum_{i=1}^n \mathbf{T}(\mathbf{x}_i)\right\rangle - n\,A(\boldsymbol{\eta})\right)$$
   由贝叶斯定理，后验密度正比于先验乘以似然（丢弃不含 $\boldsymbol{\eta}$ 的常数因子 $\prod h(\mathbf{x}_i)$）：
   $$\pi(\boldsymbol{\eta}\mid \mathbf{x}_1,\dots,\mathbf{x}_n) \;\propto\; \exp\!\Big(\langle\boldsymbol{\eta},\,\boldsymbol{\tau}_0\rangle - \nu_0 A(\boldsymbol{\eta})\Big)\cdot \exp\!\left(\left\langle\boldsymbol{\eta},\,\sum_{i=1}^n \mathbf{T}(\mathbf{x}_i)\right\rangle - n A(\boldsymbol{\eta})\right) \;=\; \exp\!\Big(\langle\boldsymbol{\eta},\,\boldsymbol{\tau}_n\rangle - \nu_n A(\boldsymbol{\eta})\Big)$$
   完美闭合！$\blacksquare$

#### 常见分布的规范指数族对照速查表

| 分布 | 基测度 $h(x)$ | 自然参数 $\boldsymbol{\eta}$ | 充分统计量 $\mathbf{T}(x)$ | 对数配分函数 $A(\boldsymbol{\eta})$ | 共轭先验族 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| $\mathrm{Bernoulli}(p)$ | $1$ | $\ln\frac{p}{1-p}$ | $x$ | $\ln(1 + e^\eta)$ | $\mathrm{Beta}(\alpha,\beta)$ |
| $\mathrm{Poisson}(\lambda)$ | $\frac{1}{x!}$ | $\ln\lambda$ | $x$ | $e^\eta$ | $\mathrm{Gamma}(\alpha,\beta)$ |
| $\mathrm{Exp}(\lambda)$ | $\mathbf{1}_{x>0}$ | $-\lambda$（$<0$） | $x$ | $-\ln(-\eta)$ | $\mathrm{Gamma}(\alpha,\beta)$ |
| $\mathrm{Gamma}(\alpha,\lambda)$ | $\mathbf{1}_{x>0}$ | $(\alpha-1,\; -\lambda)^\top$ | $(\ln x,\; x)^\top$ | $\ln\Gamma(\eta_1+1)-(\eta_1+1)\ln(-\eta_2)$ | — |
| $\mathrm{Beta}(\alpha,\beta)$ | $\mathbf{1}_{0<x<1}$ | $(\alpha-1,\; \beta-1)^\top$ | $(\ln x,\; \ln(1-x))^\top$ | $\ln B(\eta_1+1,\; \eta_2+1)$ | — |
| $\mathcal{N}(\mu, \sigma^2)$ | $\frac{1}{\sqrt{2\pi}}$ | $\left(\frac{\mu}{\sigma^2},\; -\frac{1}{2\sigma^2}\right)^\top$ | $(x,\; x^2)^\top$ | $-\frac{\eta_1^2}{4\eta_2} - \frac{1}{2}\ln(-2\eta_2)$ | Normal-InvGamma |
| $\mathcal{N}(\boldsymbol{\mu}, \boldsymbol{\Sigma})$ | $(2\pi)^{-d/2}$ | $\big(\boldsymbol{\Sigma}^{-1}\boldsymbol{\mu},\; -\frac{1}{2}\boldsymbol{\Sigma}^{-1}\big)$ | $(\mathbf{x},\; \mathbf{x}\mathbf{x}^\top)$ | $\frac{1}{2}\boldsymbol{\mu}^\top\boldsymbol{\Sigma}^{-1}\boldsymbol{\mu} + \frac{1}{2}\ln\det\boldsymbol{\Sigma}$ | Normal-InvWishart |

> **⚠️ 易错陷阱 2（哪些经典分布**不是**指数族？）**：
> 1. **均匀分布 $\mathrm{Unif}(0, \theta)$（参数 $\theta > 0$ 未知）**：其密度 $p(x\mid\theta) = \frac{1}{\theta}\mathbf{1}_{\{0 < x < \theta\}}$ 的**支撑集依赖参数 $\theta$**！由于规范指数族中 $e^{\langle\boldsymbol{\eta},\mathbf{T}(x)\rangle - A(\boldsymbol{\eta})} > 0$ 处处严格为正，任何指数族成员的支撑集必须恒等于 $\{h(x)>0\}$（与参数完全无关），因此 $\mathrm{Unif}(0, \theta)$ 绝不是指数族！
> 2. **Cauchy 分布 $\mathrm{Cauchy}(\theta, 1)$ 与学生 $t_\nu(\theta)$**：对数密度 $-\ln(1 + (x-\theta)^2)$ 无法拆分成有限维内积 $\sum_{j=1}^k \eta_j(\theta) T_j(x)$，同样不属于指数族！

---

## 五、经典手算例题精讲（Worked Examples）

### 例题 36.1（三维 AR(1) 多元高斯：Schur 补条件分布与精度矩阵零元显形）
设零均值三维多元高斯向量 $\mathbf{X} = (X_1, X_2, X_3)^\top \sim \mathcal{N}(\mathbf{0}, \boldsymbol{\Sigma})$，其协方差矩阵为：
$$\boldsymbol{\Sigma} \;=\; \begin{bmatrix} 2 & 1 & 1/2 \\ 1 & 2 & 1 \\ 1/2 & 1 & 2 \end{bmatrix}$$
1. 用初等行变换手算精度矩阵 $\boldsymbol{\Lambda} = \boldsymbol{\Sigma}^{-1}$，观察 $\Lambda_{13}$；
2. 利用定理 36.5 的 Schur 补公式，直接求出给定 $X_2 = x_2$ 时二元向量 $(X_1, X_3)^\top$ 的精确条件分布，验证尽管 $\mathrm{Cov}(X_1, X_3) = \frac{1}{2} \neq 0$，但在给定 $X_2$ 后 $X_1$ 与 $X_3$ 竟然**严格条件独立**！

**【完整无跳步解答】**：
1. **手算精度矩阵 $\boldsymbol{\Lambda} = \boldsymbol{\Sigma}^{-1}$**：
   增广矩阵 $[\boldsymbol{\Sigma} \mid \mathbf{I}_3]$ 做 Gauss-Jordan 消元（先令第 1 行除以 $2$，或利用 $1, 3$ 对称性直接从中间第 2 行往外消）：
   - 先用 $R_1 \leftarrow R_1 - \frac{1}{2}R_2$ 且 $R_3 \leftarrow R_3 - \frac{1}{2}R_2$：
     $$\left[\begin{array}{ccc|ccc} 3/2 & 0 & 0 & 1 & -1/2 & 0 \\ 1 & 2 & 1 & 0 & 1 & 0 \\ 0 & 0 & 3/2 & 0 & -1/2 & 1 \end{array}\right]$$
   - 瞬间惊喜！第 1 行和第 3 行的非对角元全消成 $0$ 了！立刻令 $R_1 \leftarrow \frac{2}{3}R_1$ 与 $R_3 \leftarrow \frac{2}{3}R_3$：
     $$\left[\begin{array}{ccc|ccc} 1 & 0 & 0 & 2/3 & -1/3 & 0 \\ 1 & 2 & 1 & 0 & 1 & 0 \\ 0 & 0 & 1 & 0 & -1/3 & 2/3 \end{array}\right]$$
   - 再令 $R_2 \leftarrow \frac{1}{2}(R_2 - R_1 - R_3)$，右侧第 2 行变为 $\frac{1}{2}(-2/3,\; 1+2/3,\; -2/3) = (-1/3,\; 5/6,\; -1/3)$！故精确精度矩阵为：
     $$\boldsymbol{\Lambda} \;=\; \boldsymbol{\Sigma}^{-1} \;=\; \begin{bmatrix} 2/3 & -1/3 & 0 \\ -1/3 & 5/6 & -1/3 \\ 0 & -1/3 & 2/3 \end{bmatrix}$$
   赫然出现 **$\Lambda_{13} = \Lambda_{31} = 0$**！
2. **用 Schur 补公式求 $(X_1, X_3)^\top \mid (X_2 = x_2)$**：
   将分块重新排列为 $\mathbf{X}_A := (X_1, X_3)^\top$ 与 $X_B := X_2$，对应分块协方差为：
   $$\boldsymbol{\Sigma}_{AA} = \begin{bmatrix} 2 & 1/2 \\ 1/2 & 2 \end{bmatrix}, \qquad \boldsymbol{\Sigma}_{AB} = \begin{bmatrix} 1 \\ 1 \end{bmatrix}, \qquad \Sigma_{BB} = 2$$
   直接代入定理 36.5：
   - 条件增益：$\boldsymbol{\Sigma}_{AB}\Sigma_{BB}^{-1} = \begin{bmatrix} 1/2 \\ 1/2 \end{bmatrix}$，故条件均值 $\boldsymbol{\mu}_{A|B}(x_2) = \begin{bmatrix} x_2/2 \\ x_2/2 \end{bmatrix}$；
   - Schur 补条件协方差矩阵：
     $$\boldsymbol{\Sigma}_{A|B} \;=\; \boldsymbol{\Sigma}_{AA} - \boldsymbol{\Sigma}_{AB}\Sigma_{BB}^{-1}\boldsymbol{\Sigma}_{BA} \;=\; \begin{bmatrix} 2 & 1/2 \\ 1/2 & 2 \end{bmatrix} - \frac{1}{2}\begin{bmatrix} 1 \\ 1 \end{bmatrix}\begin{bmatrix} 1 & 1 \end{bmatrix} \;=\; \begin{bmatrix} 2 & 1/2 \\ 1/2 & 2 \end{bmatrix} - \begin{bmatrix} 1/2 & 1/2 \\ 1/2 & 1/2 \end{bmatrix} \;=\; \begin{bmatrix} 3/2 & 0 \\ 0 & 3/2 \end{bmatrix}$$
   （校验精度矩阵子块：$\boldsymbol{\Lambda}_{AA} = \begin{bmatrix} 2/3 & 0 \\ 0 & 2/3 \end{bmatrix}$，其逆矩阵恰好就是 $\begin{bmatrix} 3/2 & 0 \\ 0 & 3/2 \end{bmatrix}$！）
   条件协方差为严格对角阵 $\implies$ 给定 $X_2 = x_2$ 后，$X_1 \sim \mathcal{N}(\frac{x_2}{2}, \frac{3}{2})$ 与 $X_3 \sim \mathcal{N}(\frac{x_2}{2}, \frac{3}{2})$ **严格条件独立**！$\blacksquare$

---

### 例题 36.2（Gumbel 精确均值 $\gamma$、方差 $\frac{\pi^2}{6}$ 与 Gumbel-Max 独立性恒等式）
1. 设 $G \sim \mathrm{Gumbel}(0, 1)$（密度 $p(x) = e^{-x - e^{-x}}$），求其 MGF $M_G(t)$（$t < 1$），并无缝调用 Ch 09 的 Digamma/Trigamma 值求出精确均值 $\mathbb{E}[G]$ 与方差 $\mathrm{Var}(G)$；
2. 设 $G_1, \dots, G_K \stackrel{\text{i.i.d.}}{\sim} \mathrm{Gumbel}(0, 1)$，给定任意实常数 $\ell_1, \dots, \ell_K \in \mathbb{R}$。记 $M := \max_{1\le j\le K}(\ell_j + G_j)$ 与 $k^* := \arg\max_{1\le j\le K}(\ell_j + G_j)$。
   零跳步计算联合概率 $P(k^* = k,\; M \le m)$，一次性同时证明：
   $$P(k^* = k) \;=\; \frac{e^{\ell_k}}{\sum_{j=1}^K e^{\ell_j}}, \qquad M \;\sim\; \mathrm{Gumbel}\!\left(\ln\sum_{j=1}^K e^{\ell_j},\; 1\right), \qquad \text{且 } M \;\perp\; k^*$$

**【完整无跳步解答】**：
1. **Gumbel 的 MGF、均值与方差**：
   $$M_G(t) \;=\; \int_{-\infty}^{+\infty} e^{tx}\,e^{-x - e^{-x}}\,dx$$
   作严格单调递减换元 $u := e^{-x}$（则 $x = -\ln u,\; e^{-x}dx = -du$，积分限从 $+\infty \to 0$ 翻转后消去负号）：
   $$M_G(t) \;=\; \int_0^{+\infty} u^{-t} e^{-u}\,du \;=\; \int_0^{+\infty} u^{(1-t)-1}e^{-u}\,du \;=\; \Gamma(1 - t), \qquad \forall t < 1$$
   取对数得 CGF：$K_G(t) = \ln\Gamma(1 - t)$。对 $t$ 求一、二阶导（注意链式法则每次出负号）：
   $$K_G'(t) = -\psi(1 - t), \qquad K_G''(t) = +\psi_1(1 - t)$$
   代入 $t = 0$，直接调用 **Ch 09 严证的 $\psi(1) = -\gamma$ 与 $\psi_1(1) = \sum_{n=1}^\infty \frac{1}{n^2} = \frac{\pi^2}{6}$**，立刻得到：
   $$\mathbb{E}[G] \;=\; -\psi(1) \;=\; \gamma \;\approx\; 0.577216, \qquad \mathrm{Var}(G) \;=\; \psi_1(1) \;=\; \frac{\pi^2}{6} \;\approx\; 1.644934$$
2. **Gumbel-Max 联合概率与独立性严证**：
   固定下标 $k \in \{1, \dots, K\}$ 与实数 $m \in \mathbb{R}$。事件 $\{k^* = k,\; M \le m\}$ 等价于：令 $Y_k := \ell_k + G_k$，满足 $Y_k \le m$，同时对所有 $j \neq k$ 皆有 $\ell_j + G_j < Y_k$！
   利用 $G_1, \dots, G_K$ 独立以及 Gumbel CDF $F_G(u) = \exp(-e^{-u})$、PDF $p_G(u) = e^{-u - e^{-u}}$，先对 $Y_k = y$ 条件化再对 $y \in (-\infty, m]$ 积分：
   $$\begin{aligned}
   P(k^* = k,\; M \le m) &\;=\; \int_{-\infty}^{m} p_{Y_k}(y) \left(\prod_{j \neq k} P(\ell_j + G_j < y)\right) dy \\
   &\;=\; \int_{-\infty}^{m} \exp\!\Big(-(y - \ell_k) - e^{-(y - \ell_k)}\Big) \prod_{j \neq k} \exp\!\big(-e^{-(y - \ell_j)}\big)\,dy
   \end{aligned}$$
   把连乘指数全部合并到同一个指数头上！记归一化总和 $Z := \sum_{j=1}^K e^{\ell_j}$：
   $$P(k^* = k,\; M \le m) \;=\; \int_{-\infty}^{m} e^{\ell_k}\,e^{-y}\,\exp\!\left(-\sum_{j=1}^K e^{\ell_j} e^{-y}\right) dy \;=\; \frac{e^{\ell_k}}{Z}\int_{-\infty}^{m} Z e^{-y}\,\exp\!\big(-Z e^{-y}\big)\,dy$$
   注意到被积函数 $Z e^{-y}\exp(-Z e^{-y}) = \frac{d}{dy}\big[\exp(-Z e^{-y})\big]$ 竟然自带精确原函数！直接由微积分基本定理（$y\to-\infty$ 时 $\exp(-Z e^{-y}) \to 0$）：
   $$P(k^* = k,\; M \le m) \;=\; \underbrace{\frac{e^{\ell_k}}{\sum_{j=1}^K e^{\ell_j}}}_{\text{只依赖 } k} \;\cdot\; \underbrace{\exp\!\Big(-e^{-(m - \ln Z)}\Big)}_{\text{只依赖 } m \text{ 的 }\mathrm{Gumbel}(\ln Z,\, 1)\text{ CDF}}$$
   令 $m \to +\infty$ 得 $P(k^* = k) = \frac{e^{\ell_k}}{Z}$；对所有 $k$ 求和得 $P(M \le m) = \exp(-e^{-(m - \ln Z)})$；且联合概率精确等于两者之积 $\implies$ **$M$ 与 $k^*$ 严格相互独立**！$\blacksquare$

---

### 例题 36.3（指数族规范化实战：一元高斯与 Beta 的 $\nabla A, \nabla^2 A$ 产矩）
1. 将一元高斯 $\mathcal{N}(\mu, \sigma^2)$ 写成规范指数族，显式求出 $\boldsymbol{\eta}, \mathbf{T}(x), A(\boldsymbol{\eta})$，并通过直接求导 $\nabla_{\boldsymbol{\eta}} A(\boldsymbol{\eta})$ 与 $\nabla^2_{\boldsymbol{\eta}} A(\boldsymbol{\eta})$ 校验其精确等于 $(\mu, \mu^2+\sigma^2)^\top$ 与 $\mathrm{Cov}(X, X^2)$；
2. 将 $\mathrm{Beta}(\alpha, \beta)$ 写成规范指数族，用定理 36.6 一行秒求出极其难算的对数期望 $\mathbb{E}[\ln X]$ 与对数方差 $\mathrm{Var}(\ln X)$！

**【完整无跳步解答】**：
1. **一元高斯规范化**：展开对数密度：
   $$p(x \mid \mu, \sigma^2) \;=\; \frac{1}{\sqrt{2\pi}}\exp\!\left(\frac{\mu}{\sigma^2}x - \frac{1}{2\sigma^2}x^2 - \frac{\mu^2}{2\sigma^2} - \ln\sigma\right)$$
   对照规范形式读出：$h(x) = \frac{1}{\sqrt{2\pi}}$，$\mathbf{T}(x) = (x,\; x^2)^\top$，自然参数：
   $$\eta_1 = \frac{\mu}{\sigma^2}, \qquad \eta_2 = -\frac{1}{2\sigma^2} \;<\; 0$$
   反解原参数：$\sigma^2 = -\frac{1}{2\eta_2}$，$\mu = \eta_1\sigma^2 = -\frac{\eta_1}{2\eta_2}$。代入归一化项得对数配分函数：
   $$A(\eta_1, \eta_2) \;=\; \frac{\mu^2}{2\sigma^2} + \frac{1}{2}\ln\sigma^2 \;=\; -\frac{\eta_1^2}{4\eta_2} - \frac{1}{2}\ln(-2\eta_2)$$
   - **求梯度 $\nabla_{\boldsymbol{\eta}} A$**：
     $$\frac{\partial A}{\partial \eta_1} = -\frac{\eta_1}{2\eta_2} = \mu = \mathbb{E}[X], \qquad \frac{\partial A}{\partial \eta_2} = \frac{\eta_1^2}{4\eta_2^2} - \frac{1}{2\eta_2} = \mu^2 + \sigma^2 = \mathbb{E}[X^2]$$
   - **求海森矩阵 $\nabla^2_{\boldsymbol{\eta}} A$**：
     $$\frac{\partial^2 A}{\partial \eta_1^2} = -\frac{1}{2\eta_2} = \sigma^2, \qquad \frac{\partial^2 A}{\partial \eta_1 \partial \eta_2} = \frac{\eta_1}{2\eta_2^2} = 2\mu\sigma^2, \qquad \frac{\partial^2 A}{\partial \eta_2^2} = -\frac{\eta_1^2}{2\eta_2^3} + \frac{1}{2\eta_2^2} = 4\mu^2\sigma^2 + 2\sigma^4$$
     独立核验 $\mathrm{Cov}(X, X^2)$：令 $X = \mu + \sigma Z$（$Z\sim\mathcal{N}(0,1)$），则 $\mathrm{Cov}(X, X^2) = \mathbb{E}[\sigma Z(\mu^2+2\mu\sigma Z + \sigma^2 Z^2)] = 2\mu\sigma^2$，且 $\mathrm{Var}(X^2) = \mathrm{Var}(2\mu\sigma Z + \sigma^2 Z^2) = 4\mu^2\sigma^2 + 2\sigma^4$（因 $Z$ 与 $Z^2$ 不相关且 $\mathrm{Var}(Z^2)=2$！）——四个元素全部毫厘不差！
2. **$\mathrm{Beta}(\alpha, \beta)$ 的对数矩秒杀**：
   $$p(x \mid \alpha, \beta) \;=\; \mathbf{1}_{\{0<x<1\}}\exp\!\Big((\alpha-1)\ln x + (\beta-1)\ln(1-x) - \big[\ln\Gamma(\alpha) + \ln\Gamma(\beta) - \ln\Gamma(\alpha+\beta)\big]\Big)$$
   此处 $\eta_1 = \alpha - 1,\; \eta_2 = \beta - 1$，$\mathbf{T}(x) = (\ln x,\; \ln(1-x))^\top$，$A(\eta_1, \eta_2) = \ln\Gamma(\eta_1+1) + \ln\Gamma(\eta_2+1) - \ln\Gamma(\eta_1+\eta_2+2)$！
   直接套用定理 36.6，对 $\eta_1$ 求一阶与二阶偏导（回忆 $\frac{d}{dz}\ln\Gamma(z)=\psi(z),\; \psi'(z)=\psi_1(z)$）：
   $$\mathbb{E}[\ln X] \;=\; \frac{\partial A}{\partial \eta_1} \;=\; \psi(\alpha) - \psi(\alpha + \beta), \qquad \mathrm{Var}(\ln X) \;=\; \frac{\partial^2 A}{\partial \eta_1^2} \;=\; \psi_1(\alpha) - \psi_1(\alpha + \beta)$$
   而且交叉二阶偏导瞬间送出协方差 $\mathrm{Cov}\big(\ln X,\; \ln(1-X)\big) = -\psi_1(\alpha + \beta) < 0$！$\blacksquare$

---

## 六、Python 可视化与数值/符号验证（Code & Visualization）

我们编写并实跑了 [`scripts/ch36_distributions_gallery_and_exponential_family.py`](../scripts/ch36_distributions_gallery_and_exponential_family.py)，在 `mathexpert` 环境中完成了全面符号核验、蒙特卡洛检验与高清可视化：
1. **SymPy 符号验证与数值校验**：
   - 例题 36.1 零误差算出 $\boldsymbol{\Lambda}=\boldsymbol{\Sigma}^{-1}$ 精确分数阵（验明 $\Lambda_{13}=0$）与 Schur 补条件协方差 $\mathrm{diag}(\frac{3}{2}, \frac{3}{2})$；
   - 例题 36.2 SymPy 精确产出 Gumbel 均值 $\gamma$ 与方差 $\frac{\pi^2}{6}$，120,000 次蒙特卡洛实测 Gumbel-Max 的 4 类 Softmax 概率及各分支条件均值 `[2.6798, 2.6909, 2.6833, 2.6846]` 全部精准锁定理论值 `2.6847`，直证 $M \perp k^*$；
   - 例题 36.3 SymPy 零差验明一元高斯 $\nabla A(\boldsymbol{\eta})$ 与 $\nabla^2 A(\boldsymbol{\eta})$，$\mathrm{Beta}(2.5, 4)$ 实测 $\mathbb{E}[\ln X] = -1.08850$（理论 `-1.08975`）、$\mathrm{Var}(\ln X) = 0.32361$（理论 `0.32407`）。
2. **图 1（连续分布图谱画廊）**：呈现 $\mathrm{Gamma}(\alpha, 1)$ 随 $\alpha$ 演变、$\mathrm{Beta}(\alpha,\beta)$ 五种典型形态、学生 $t_\nu$ 对数纵轴幂律重尾 vs 高斯轻尾俯冲，以及中心化指数最大值 $M_n - \ln n$ 快速收敛于标准 Gumbel 分布；
3. **图 2（多元高斯与指数族共轭）**：呈现二维高斯马氏椭圆、正交特征主轴与三条水平切片，对应展示 Schur 补条件分布均值线性漂移与恒定缩窄方差（$\Sigma_{1|2}=0.785 < 2.00$），并列展示例题 36.1 稠密 $\boldsymbol{\Sigma}$ vs 稀疏精度阵 $\boldsymbol{\Lambda}$ 红框零元，以及 Beta-Binomial 指数族共轭后验随 $n=0,5,20,100$ 逐次精准收窄！

![核心连续概率分布图谱（Gamma、Beta、学生 t 与 Gumbel 极值）](../assets/ch36_distributions_gallery.png)

![多元高斯几何、Schur 补条件分布、精度矩阵与指数族共轭演化](../assets/ch36_multivariate_gaussian_and_exp_family.png)

### 完整可独立运行代码（[`scripts/ch36_distributions_gallery_and_exponential_family.py`](../scripts/ch36_distributions_gallery_and_exponential_family.py)）

```python
"""
Ch 36 — 核心概率分布图谱与指数族：可视化与符号/数值验证脚本
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy import stats, special
import sympy as sp

from plot_style import apply_style, save_fig, PALETTE

# ==============================================================================
# 可调全局参数（集中置顶，便于读者修改探索）
# ==============================================================================
SEED = 2027
N_MC_GUMBEL = 120_000       # Gumbel 极值收敛与 Gumbel-Max 独立性检验样本数


def run_symbolic_and_numeric_verifications(rng: np.random.Generator) -> dict:
    """使用 SymPy 与 SciPy 校验本章三大例题与核心定理。"""
    # 1) 例题 36.1：三维 AR(1) 高斯协方差矩阵、精度矩阵零元与 Schur 补
    Sigma = sp.Matrix([[2, 1, sp.Rational(1, 2)], [1, 2, 1], [sp.Rational(1, 2), 1, 2]])
    Lambda = sp.simplify(Sigma.inv())
    assert Lambda[0, 2] == 0 and Lambda[2, 0] == 0  # X_1 perp X_3 | X_2
    S_13 = sp.Matrix([[2, sp.Rational(1, 2)], [sp.Rational(1, 2), 2]])
    S_13_2 = sp.Matrix([[1], [1]])
    assert sp.simplify(S_13 - S_13_2 * sp.Matrix([[2]]).inv() * S_13_2.T) == sp.Matrix([[sp.Rational(3, 2), 0], [0, sp.Rational(3, 2)]])

    # 2) 例题 36.2：Gumbel CGF 求导得均值 EulerGamma、方差 pi^2/6
    t = sp.symbols("t", real=True)
    K_g = sp.log(sp.gamma(1 - t))
    assert sp.simplify(sp.diff(K_g, t, 1).subs(t, 0) - sp.EulerGamma) == 0
    assert sp.simplify(sp.diff(K_g, t, 2).subs(t, 0) - sp.pi**2 / 6) == 0

    # 3) 例题 36.3：一元高斯规范指数族 grad A = E[T] 与 Hess A = Cov(T)
    eta1, eta2 = sp.symbols("eta1 eta2", real=True)
    mu_s, sig_s = sp.symbols("mu sigma", positive=True)
    A_norm = -eta1**2 / (4 * eta2) - sp.Rational(1, 2) * sp.log(-2 * eta2)
    subs_m = {eta1: mu_s / sig_s**2, eta2: -1 / (2 * sig_s**2)}
    assert sp.simplify(sp.Matrix([sp.diff(A_norm, eta1), sp.diff(A_norm, eta2)]).subs(subs_m)) == sp.Matrix([mu_s, mu_s**2 + sig_s**2])
    cov_exp = sp.Matrix([[sig_s**2, 2*mu_s*sig_s**2], [2*mu_s*sig_s**2, 2*sig_s**4 + 4*mu_s**2*sig_s**2]])
    assert sp.simplify(sp.hessian(A_norm, (eta1, eta2)).subs(subs_m) - cov_exp) == sp.zeros(2, 2)

    return {"Sigma_3d": np.array(Sigma.tolist(), dtype=float), "Lambda_3d": np.array(Lambda.tolist(), dtype=float)}


def make_figure_1(rng: np.random.Generator) -> None:
    """生成高清配图 1：Gamma、Beta、学生 t 重尾对数对比与 Gumbel 极值收敛。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.2))
    fig.suptitle("Ch 36：核心连续概率分布图谱（Gamma、Beta、学生 t 与 Gumbel 极值）",
                 fontsize=15, fontweight="bold", y=0.98)

    # (a) Gamma(alpha, 1)
    ax = axes[0, 0]; xg = np.linspace(0.015, 11.0, 500)
    for a, col, ls, lbl in [
        (0.5, PALETTE["red"], "-", r"$\alpha=0.5$（原点发散，同 $\chi_1^2/2$）"),
        (1.0, PALETTE["orange"], "--", r"$\alpha=1.0$（退化为 $\mathrm{Exp}(1)$）"),
        (2.0, PALETTE["blue"], "-", r"$\alpha=2.0$（单峰右偏）"),
        (5.0, PALETTE["green"], "-.", r"$\alpha=5.0$（趋向对称钟形）"),
    ]:
        ax.plot(xg, stats.gamma.pdf(xg, a=a), color=col, lw=2.4, ls=ls, label=lbl)
    ax.set_xlim(0, 11); ax.set_ylim(0, 1.25); ax.set_xlabel(r"$x > 0$"); ax.set_ylabel(r"概率密度 $p(x)$")
    ax.set_title(r"(a) $\mathrm{Gamma}(\alpha, \lambda=1)$ 家族随形状参数 $\alpha$ 演变")
    ax.legend(loc="upper right", fontsize=8.3, framealpha=0.94)

    # (b) Beta(alpha, beta)
    ax = axes[0, 1]; xb = np.linspace(0.005, 0.995, 500)
    for a, b, col, ls, lbl in [
        (0.5, 0.5, PALETTE["red"], "-", r"$\mathrm{Beta}(0.5, 0.5)$（U 形双端发散）"),
        (1.0, 1.0, PALETTE["gray"], ":", r"$\mathrm{Beta}(1, 1) = \mathrm{Unif}(0, 1)$"),
        (5.0, 5.0, PALETTE["blue"], "-", r"$\mathrm{Beta}(5, 5)$（对称居中钟形）"),
        (2.0, 6.0, PALETTE["orange"], "--", r"$\mathrm{Beta}(2, 6)$（左移右偏）"),
        (6.0, 2.0, PALETTE["green"], "-.", r"$\mathrm{Beta}(6, 2)$（右移左偏）"),
    ]:
        ax.plot(xb, stats.beta.pdf(xb, a, b), color=col, lw=2.3, ls=ls, label=lbl)
    ax.set_xlim(0, 1); ax.set_ylim(0, 3.6); ax.set_xlabel(r"$x \in (0, 1)$"); ax.set_ylabel(r"概率密度 $p(x)$")
    ax.set_title(r"(b) $\mathrm{Beta}(\alpha, \beta)$ 在 $(0, 1)$ 上的五种典型形态")
    ax.legend(loc="upper center", fontsize=8.1, framealpha=0.94)

    # (c) 学生 t_nu 对数纵轴重尾对比
    ax = axes[1, 0]; xt = np.linspace(-8, 8, 600)
    for nu, col, ls, lbl in [
        (1, PALETTE["red"], "-", r"$t_{\nu=1} = \mathrm{Cauchy}(0,1)$（$O(|x|^{-2})$，无均值）"),
        (2, PALETTE["orange"], "--", r"$t_{\nu=2}$（$O(|x|^{-3})$，有均值无方差）"),
        (5, PALETTE["teal"], "-.", r"$t_{\nu=5}$（$O(|x|^{-6})$，有前四阶矩）"),
    ]:
        ax.semilogy(xt, stats.t.pdf(xt, df=nu), color=col, lw=2.4, ls=ls, label=lbl)
    ax.semilogy(xt, stats.norm.pdf(xt), color=PALETTE["blue"], lw=2.5,
                label=r"$\nu \to \infty$：标准正态 $\mathcal{N}(0,1)$（$e^{-x^2/2}$ 轻尾）")
    ax.annotate("对数纵轴下：\n高斯呈下弯抛物线极速俯冲\n学生 $t$ 呈缓慢幂律长尾！",
                xy=(5.5, stats.t.pdf(5.5, df=1)), xytext=(2.4, 2.2e-5), fontsize=8.3,
                arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.1),
                bbox=dict(boxstyle="round,pad=0.32", fc="white", ec=PALETTE["red"], alpha=0.93))
    ax.set_xlim(-8, 8); ax.set_ylim(1e-7, 1.0); ax.set_xlabel(r"$x$"); ax.set_ylabel(r"概率密度 $p(x)$（对数纵轴）")
    ax.set_title(r"(c) 学生 $t_\nu$ 分布重尾阶梯：从 Cauchy($\nu=1$) 到正态($\nu=\infty$)")
    ax.legend(loc="lower center", fontsize=8.0, framealpha=0.94)

    # (d) 标准 Gumbel 与中心化指数最大值 M_n - ln(n) 收敛
    ax = axes[1, 1]; x_g = np.linspace(-3, 7.5, 500)
    for n_val, col, ls in [(5, PALETTE["orange"], "--"), (50, PALETTE["teal"], "-.")]:
        m = x_g > -np.log(n_val); pn = np.zeros_like(x_g)
        pn[m] = np.exp(-x_g[m]) * (1 - np.exp(-x_g[m]) / n_val)**(n_val - 1)
        ax.plot(x_g, pn, color=col, lw=2.1, ls=ls, label=rf"$M_{{{n_val}}} - \ln {n_val}$ 精确密度（$n={n_val}$）")
    m500 = rng.exponential(1.0, size=(N_MC_GUMBEL, 500)).max(axis=1) - np.log(500.0)
    ax.hist(m500[(m500 >= -3) & (m500 <= 7.5)], bins=60, density=True, alpha=0.28, color=PALETTE["blue"],
            label=r"MC 直方图：$M_{500} - \ln 500$")
    ax.plot(x_g, np.exp(-x_g - np.exp(-x_g)), color=PALETTE["red"], lw=2.7, label=r"极限 $\mathrm{Gumbel}(0,1): e^{-x - e^{-x}}$")
    ax.axvline(np.euler_gamma, color=PALETTE["purple"], ls=":", lw=1.8, label=rf"精确均值 $\gamma \approx {np.euler_gamma:.3f}$（方差 $\pi^2/6$）")
    ax.set_xlim(-3, 7.5); ax.set_ylim(0, 0.48); ax.set_xlabel(r"$x$"); ax.set_ylabel(r"概率密度 $p(x)$")
    ax.set_title(r"(d) 例题 36.2：指数最大值 $M_n - \ln n$ 收敛于 Gumbel 分布")
    ax.legend(loc="upper right", fontsize=8.0, framealpha=0.94)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "ch36_distributions_gallery.png")
    plt.close(fig)


def make_figure_2(rng: np.random.Generator, sym: dict) -> None:
    """生成高清配图 2：多元高斯等高椭圆、Schur 补切片、精度阵零元与指数族共轭更新。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.2))
    fig.suptitle("Ch 36：多元高斯几何、Schur 补条件分布、精度矩阵与指数族共轭演化",
                 fontsize=15, fontweight="bold", y=0.98)

    # (a) 二维高斯等高椭圆、特征主轴与条件切片
    ax = axes[0, 0]
    mu2, Sig2 = np.array([0.5, 0.0]), np.array([[2.0, 1.35], [1.35, 1.5]])
    s11, s12, s22 = Sig2[0, 0], Sig2[0, 1], Sig2[1, 1]
    eigvals, eigvecs = np.linalg.eigh(Sig2)
    pts = rng.multivariate_normal(mu2, Sig2, size=3500)
    ax.scatter(pts[:, 0], pts[:, 1], s=4.5, alpha=0.20, color=PALETTE["blue"], edgecolors="none", rasterized=True)
    th = np.linspace(0, 2*np.pi, 300); uc = np.vstack([np.cos(th), np.sin(th)]); tr = eigvecs @ np.diag(np.sqrt(eigvals))
    for ks, ls in [(1, "-"), (2, "--"), (3, ":")]:
        ell = mu2[:, None] + ks * (tr @ uc)
        ax.plot(ell[0], ell[1], color=PALETTE["dark"], lw=1.7, ls=ls, label=rf"${ks}\sigma$ 马氏椭圆" if ks <= 2 else None)
    for ie, col in [(1, PALETTE["red"]), (0, PALETTE["green"])]:
        ax.annotate("", xy=mu2 + np.sqrt(eigvals[ie])*eigvecs[:, ie], xytext=mu2,
                    arrowprops=dict(arrowstyle="->", color=col, lw=2.4))
    y_sl, sl_c = [-1.5, 0.0, 1.5], [PALETTE["orange"], PALETTE["purple"], PALETTE["red"]]
    x2l = np.linspace(-3.5, 3.5, 100)
    ax.plot(mu2[0] + (s12/s22)*(x2l - mu2[1]), x2l, color=PALETTE["teal"], lw=2.2, ls="-.", label=r"条件均值线 $\mu_{1|2}(x_2)$")
    for y0, col in zip(y_sl, sl_c):
        ax.axhline(y0, color=col, lw=1.6, ls="--", alpha=0.85)
        ax.plot(mu2[0] + (s12/s22)*(y0 - mu2[1]), y0, "o", color=col, ms=7, zorder=6)
    ax.set_xlim(-4.2, 5.2); ax.set_ylim(-3.8, 3.8); ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel(r"$x_1$"); ax.set_ylabel(r"$x_2$"); ax.set_title("(a) 二维高斯马氏椭圆、谱主轴与三条条件切片")
    ax.legend(loc="upper left", fontsize=8.1, framealpha=0.94)

    # (b) Schur 补条件分布对比边缘分布
    ax = axes[0, 1]; x1g = np.linspace(-4.2, 5.2, 500)
    vs = s11 - s12**2 / s22; ss = np.sqrt(vs)
    ax.plot(x1g, stats.norm.pdf(x1g, mu2[0], np.sqrt(s11)), color=PALETTE["gray"], lw=2.2, ls=":",
            label=rf"边缘分布 $p(x_1)$：方差 $\Sigma_{{11}}={s11:.2f}$")
    for y0, col in zip(y_sl, sl_c):
        mc = mu2[0] + (s12/s22)*(y0 - mu2[1]); pc = stats.norm.pdf(x1g, mc, ss)
        ax.plot(x1g, pc, color=col, lw=2.4, label=rf"$p(x_1 \mid x_2={y0:+.1f})$：$\mu={mc:+.2f}$")
        ax.fill_between(x1g, 0, pc, color=col, alpha=0.10)
    ax.annotate(f"Schur 补条件方差恒定缩窄！\n$\\Sigma_{{1|2}} = \\Sigma_{{11}} - \\Sigma_{{12}}\\Sigma_{{22}}^{{-1}}\\Sigma_{{21}} = {vs:.3f} < {s11:.2f}$\n（完全不依赖观测值 $x_2$！）",
                xy=(mu2[0], stats.norm.pdf(mu2[0], mu2[0], ss)), xytext=(-4.0, 0.44), fontsize=8.3,
                arrowprops=dict(arrowstyle="->", color=PALETTE["purple"], lw=1.1),
                bbox=dict(boxstyle="round,pad=0.32", fc="#faf6ff", ec=PALETTE["purple"], alpha=0.95))
    ax.set_xlim(-4.2, 5.2); ax.set_ylim(0, 0.62); ax.set_xlabel(r"$x_1$"); ax.set_ylabel("概率密度")
    ax.set_title("(b) Schur 补条件分布：均值线性漂移 + 恒定缩窄方差")
    ax.legend(loc="upper right", fontsize=8.0, framealpha=0.94)

    # (c) 稠密 Sigma vs 稀疏精度阵 Lambda
    ax = axes[1, 0]; ax.set_xlim(-0.2, 7.6); ax.set_ylim(-0.6, 3.85); ax.axis("off")
    ax.set_title("(c) 例题 36.1：稠密协方差 $\\mathbf{\\Sigma}$ vs 稀疏精度阵 $\\mathbf{\\Lambda}=\\mathbf{\\Sigma}^{-1}$")
    def draw_mat(x0, mat, title, cmap_name, vmax, hi_zero=False):
        cmap = plt.get_cmap(cmap_name)
        ax.text(x0+1.5, 3.35, title, ha="center", va="bottom", fontsize=10.0, fontweight="bold")
        for i in range(3):
            for j in range(3):
                val, yb = mat[i, j], 2 - i
                is_z = hi_zero and abs(val) < 1e-12
                fc = "#fff3cd" if is_z else cmap(0.5 + 0.45*(val/vmax))
                ax.add_patch(plt.Rectangle((x0+j, yb), 1, 1, fc=fc, ec=PALETTE["red"] if is_z else "#555555", lw=2.4 if is_z else 0.9))
                tc = PALETTE["red"] if is_z else ("white" if abs(val) > 0.75*vmax else PALETTE["dark"])
                txt = min({2/3:"2/3", -1/3:"-1/3", 5/6:"5/6", 0.0:"0"}.items(), key=lambda kv: abs(kv[0]-val))[1] if hi_zero else ("1/2" if abs(val-0.5)<1e-9 else f"{val:.0f}")
                ax.text(x0+j+0.5, yb+0.5, txt, ha="center", va="center", fontsize=11.0, fontweight="bold", color=tc)
        for k in range(3):
            ax.text(x0+k+0.5, 3.07, rf"$X_{k+1}$", ha="center", va="bottom", fontsize=9.0, color=PALETTE["gray"])
            ax.text(x0-0.08, 2-k+0.5, rf"$X_{k+1}$", ha="right", va="center", fontsize=9.0, color=PALETTE["gray"])
    draw_mat(0.35, sym["Sigma_3d"], r"协方差矩阵 $\mathbf{\Sigma}$", "Blues", 2.2)
    ax.annotate("", xy=(4.02, 1.5), xytext=(3.46, 1.5), arrowprops=dict(arrowstyle="->", lw=2.2))
    ax.text(3.74, 1.72, "求逆", ha="center", fontsize=9.2, fontweight="bold")
    draw_mat(4.48, sym["Lambda_3d"], r"精度矩阵 $\mathbf{\Lambda} = \mathbf{\Sigma}^{-1}$", "RdBu_r", 1.0, True)
    ax.text(3.80, -0.35, r"尽管边缘 $\Sigma_{13} = \frac{1}{2} \neq 0$（显著相关），但 $\Lambda_{13} = 0 \Longleftrightarrow X_1 \perp X_3 \mid X_2$（精确条件独立）！",
            ha="center", va="center", fontsize=8.8, color=PALETTE["red"],
            bbox=dict(boxstyle="round,pad=0.35", fc="#fff8f8", ec=PALETTE["red"], alpha=0.95))

    # (d) 指数族 Beta-Binomial 共轭后验演化
    ax = axes[1, 1]; xp = np.linspace(0.002, 0.998, 500); flips = rng.binomial(1, 0.70, size=100)
    for n_obs, col, ls, clbl in [(0, PALETTE["gray"], ":", "先验 $n=0$: $\\mathrm{Beta}(2, 2)$"),
                                  (5, PALETTE["orange"], "--", None), (20, PALETTE["teal"], "-.", None), (100, PALETTE["blue"], "-", None)]:
        sk = int(flips[:n_obs].sum()); an, bn = 2 + sk, 2 + n_obs - sk
        pp = stats.beta.pdf(xp, an, bn)
        ax.plot(xp, pp, color=col, lw=2.4, ls=ls, label=clbl or rf"后验 $n={n_obs}$ ($\sum x_i={sk}$): $\mathrm{{Beta}}({an}, {bn})$")
        if n_obs == 100:
            ax.fill_between(xp, 0, pp, color=col, alpha=0.14)
    ax.axvline(0.70, color=PALETTE["red"], ls="--", lw=1.7, label=r"真实参数 $p^* = 0.70$")
    ax.annotate("指数族共轭加法法则：\n$\\boldsymbol{\\tau}_n = \\boldsymbol{\\tau}_0 + \\sum \\mathbf{T}(x_i)$\n后验永不跳出 Beta 族！",
                xy=(0.68, stats.beta.pdf(0.68, 2+flips.sum(), 102-flips.sum())), xytext=(0.04, 4.7), fontsize=8.4,
                arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.1),
                bbox=dict(boxstyle="round,pad=0.32", fc="white", ec=PALETTE["blue"], alpha=0.94))
    ax.set_xlim(0, 1); ax.set_ylim(0, 10.2); ax.set_xlabel(r"参数 $p \in (0, 1)$"); ax.set_ylabel(r"后验概率密度 $\pi(p \mid x_1, \dots, x_n)$")
    ax.set_title("(d) 指数族共轭先验（Beta-Binomial）随样本量逐次收窄")
    ax.legend(loc="upper left", fontsize=7.9, framealpha=0.94)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "ch36_multivariate_gaussian_and_exp_family.png")
    plt.close(fig)


if __name__ == "__main__":
    apply_style()
    rng = np.random.default_rng(SEED)
    sym = run_symbolic_and_numeric_verifications(rng)
    make_figure_1(rng)
    make_figure_2(rng, sym)
```

---

## 七、本章小结与分级刻意练习（Summary & Exercises）

### 核心脉络与记忆锚点
1. **概率分布不是孤岛，而是血缘网络**：计数与无记忆性产出 Bernoulli/Binomial/Poisson/Geometric/Exponential；独立 Gamma 归一化产出 Beta 与 Dirichlet；标准高斯旋转、二次型、比值与外积和产出多元高斯、$\chi_\nu^2$、学生 $t_\nu$ 与 Wishart；指数最大值平移定标产出 Gumbel 与 Gumbel-Max 独立性恒等式。
2. **多元高斯的线性代数之美**：多元高斯在仿射变换、边际切片、条件切片下全封闭；条件协方差正是 Ch 13 的 **Schur 补**（恒定缩窄、不依赖观测值），而精度矩阵 $\boldsymbol{\Lambda}=\boldsymbol{\Sigma}^{-1}$ 的零元精准刻画条件独立性（$\Lambda_{ij}=0 \iff X_i \perp X_j \mid \mathbf{X}_{-\{i,j\}}$）。
3. **指数族的凸几何大一统**：将分布改写为 $h(\mathbf{x})\exp(\langle\boldsymbol{\eta},\mathbf{T}(\mathbf{x})\rangle - A(\boldsymbol{\eta}))$ 后，对数配分函数 $A(\boldsymbol{\eta})$ 既是凸函数又是充分统计量的累积量生成函数——$\nabla A = \mathbb{E}[\mathbf{T}]$、$\nabla^2 A = \mathrm{Cov}(\mathbf{T})$，且其共轭先验在贝叶斯更新下只需做超参数线性加法！

> **下一章预告（Ch 37）**：我们已经熟悉了所有核心概率分布与矩工具。接下来我们将深入高维概率论最锋利的兵器库——**概率不等式与测度集中理论**（Markov/Chebyshev/Jensen/Chernoff、亚高斯与亚指数随机变量、Hoeffding/Bernstein/McDiarmid 不等式，以及高维随机投影的 **Johnson-Lindenstrauss 引理完整证明**！）

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题

**练习 1（分布家族与指数族概念辨析）**
判断以下命题真假；若为假，请说明原因或构造严格反例：
1. 若随机向量 $(X, Y)$ 满足 $X \sim \mathcal{N}(0, 1),\; Y \sim \mathcal{N}(0, 1)$ 且 $\mathrm{Cov}(X, Y) = 0$，则 $X$ 与 $Y$ 必然相互独立；
2. 对任何多元高斯向量 $\mathbf{X} = (\mathbf{X}_1^\top, \mathbf{X}_2^\top)^\top$，观测到 $\mathbf{X}_2 = \mathbf{x}_2$ 之后，$\mathbf{X}_1$ 的条件方差矩阵按 Loewner 偏序必满足 $\boldsymbol{\Sigma}_{1|2} \preceq \boldsymbol{\Sigma}_{11}$（条件化永远不会增加方差）；
3. 移位指数分布 $p(x \mid \theta) = e^{-(x - \theta)}\mathbf{1}_{\{x > \theta\}}$（未知位置参数 $\theta \in \mathbb{R}$）属于单参数指数族；
4. 两个独立泊松分布 $X \sim \mathrm{Poisson}(\lambda_1),\; Y \sim \mathrm{Poisson}(\lambda_2)$，给定总和 $X + Y = n$ 时，条件分布 $X \mid (X + Y = n)$ 精确服从 $\mathrm{Binomial}\!\left(n,\; \frac{\lambda_1}{\lambda_1 + \lambda_2}\right)$。

**练习 2（Dirichlet 分布的聚合合并性质 Aggregation Property）**
设 $(X_1, X_2, X_3, X_4) \sim \mathrm{Dirichlet}(\alpha_1, \alpha_2, \alpha_3, \alpha_4)$。请利用定理 36.2 的 Gamma 归一化表示，不作任何积分，3 行零跳步证明：将前两个分量合并后，新三维向量 $(X_1 + X_2,\; X_3,\; X_4)$ 精确服从 $\mathrm{Dirichlet}(\alpha_1 + \alpha_2,\; \alpha_3,\; \alpha_4)$，且单个边缘分量 $X_1 \sim \mathrm{Beta}(\alpha_1,\; \alpha_2+\alpha_3+\alpha_4)$！

---

#### 🟡 计算与手推证明题

**练习 3（用多元高斯与线性代数 5 行严证 Cochran 样本均值与样本方差独立定理！）**
设 $X_1, \dots, X_n \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(\mu, \sigma^2)$（$n \ge 2$），记样本均值 $\bar{X} := \frac{1}{n}\sum_{i=1}^n X_i$ 与样本方差 $S^2 := \frac{1}{n-1}\sum_{i=1}^n (X_i - \bar{X})^2$。
1. 记中心化残差向量 $\mathbf{R} := (X_1 - \bar{X}, \dots, X_n - \bar{X})^\top = (\mathbf{I}_n - \frac{1}{n}\mathbf{1}\mathbf{1}^\top)\mathbf{X}$。验证 $(\bar{X},\; \mathbf{R}^\top)^\top$ 是联合多元高斯，且 $\mathrm{Cov}(\bar{X}, \mathbf{R}) = \mathbf{0}^\top$，由此 2 行证出 **$\bar{X}$ 与 $S^2$ 严格相互独立**！
2. 利用 Ch 14/16 正交投影矩阵 $\mathbf{P} := \mathbf{I}_n - \frac{1}{n}\mathbf{1}\mathbf{1}^\top$ 的特征值（$n-1$ 个 $1$ 与 $1$ 个 $0$），经正交矩阵 $\mathbf{Q} \in O(n)$ 旋转标准高斯向量 $\mathbf{Z} = \frac{\mathbf{X}-\mu\mathbf{1}}{\sigma}$，零跳步严证：
   $$\frac{(n - 1)S^2}{\sigma^2} \;\sim\; \chi_{n-1}^2$$
   （进而立得经典的枢轴统计量 $\frac{\bar{X} - \mu}{S/\sqrt{n}} \sim t_{n-1}$！）

**练习 4（Gamma-Poisson 共轭先验的指数族统一推导）**
对泊松似然 $X_1, \dots, X_n \stackrel{\text{i.i.d.}}{\sim} \mathrm{Poisson}(\lambda)$（已知自然参数 $\eta = \ln\lambda,\; T(x)=x,\; A(\eta)=e^\eta$）：
1. 直接套用定理 36.6 的共轭先验模板 $\pi(\eta \mid \tau_0, \nu_0) \propto \exp(\eta\tau_0 - \nu_0 e^\eta)$，通过一维变量代换 $\lambda = e^\eta$（注意雅可比 $\frac{d\eta}{d\lambda} = \frac{1}{\lambda}$！）证明 $\lambda$ 的先验精确服从 $\mathrm{Gamma}(\alpha_0, \beta_0)$（写出 $\alpha_0, \beta_0$ 与 $\tau_0, \nu_0$ 的精确对应！）；
2. 写出观测 $x_1,\dots,x_n$ 后的后验分布及后验均值 $\mathbb{E}[\lambda \mid x_1,\dots,x_n]$，解释它为何是先验均值与样本均值的加权凸组合！

**练习 5（多元高斯的精度信息形式与两高斯密度乘积公式）**
设两个 $d$ 维非退化高斯密度分别为 $\mathcal{N}(\boldsymbol{\mu}_1, \boldsymbol{\Sigma}_1)$ 与 $\mathcal{N}(\boldsymbol{\mu}_2, \boldsymbol{\Sigma}_2)$，精度矩阵记为 $\boldsymbol{\Lambda}_1 = \boldsymbol{\Sigma}_1^{-1},\; \boldsymbol{\Lambda}_2 = \boldsymbol{\Sigma}_2^{-1}$。
通过合并指数二次型并配方，零跳步证明两高斯密度的逐点乘积重新归一化后仍是多元高斯 $\mathcal{N}(\boldsymbol{\mu}_*, \boldsymbol{\Sigma}_*)$，且精确满足**精度直接相加、精度加权均值**：
$$\boldsymbol{\Lambda}_* \;=\; \boldsymbol{\Lambda}_1 + \boldsymbol{\Lambda}_2, \qquad \boldsymbol{\Lambda}_*\boldsymbol{\mu}_* \;=\; \boldsymbol{\Lambda}_1\boldsymbol{\mu}_1 + \boldsymbol{\Lambda}_2\boldsymbol{\mu}_2$$

---

#### 🔵 Python 探索与验证题

**练习 6（Wishart 矩阵样本均值/特征值分布与 Cochran 独立性数值检验）**
基于 [`scripts/ch36_distributions_gallery_and_exponential_family.py`](../scripts/ch36_distributions_gallery_and_exponential_family.py) 编写验证实验：
1. 生成 $50,000$ 个自由度 $\nu = 10$、尺度矩阵 $\mathbf{V} = \begin{bmatrix}2 & 0.8 \\ 0.8 & 1.5\end{bmatrix}$ 的二维 Wishart 矩阵 $\mathbf{S} = \sum_{i=1}^{10} \mathbf{z}_i\mathbf{z}_i^\top$，核验样本均值 $\widehat{\mathbb{E}}[\mathbf{S}] \approx 10\mathbf{V}$ 以及对角元 $S_{11}/V_{11} \sim \chi_{10}^2$；
2. 针对练习 3，生成 $100,000$ 组样本容量 $n = 6$ 的 $\mathcal{N}(3, 2^2)$ 样本，检验 $\bar{X}$ 与 $S^2$ 的样本相关系数趋近于 $0$，并检验 $\frac{\bar{X}-3}{S/\sqrt{6}}$ 的直方图与精确 $t_5$ 密度重合！

---

<details>
<summary>查看分步参考解答（严禁跳步）</summary>

#### 练习 1 解答
1. **假！** 见正文易错陷阱 1 反例：$X \sim \mathcal{N}(0,1)$，$S \in \{-1, +1\}$ 等概率且与 $X$ 独立，令 $Y = SX$。则 $Y \sim \mathcal{N}(0,1)$ 且 $\mathrm{Cov}(X, Y) = 0$，但 $|Y| \equiv |X|$，完全不独立！必须要求 $(X, Y)$ **联合**服从二元高斯！
2. **真！** 由定理 36.5，$\boldsymbol{\Sigma}_{11} - \boldsymbol{\Sigma}_{1|2} = \boldsymbol{\Sigma}_{12}\boldsymbol{\Sigma}_{22}^{-1}\boldsymbol{\Sigma}_{21}$。因为 $\boldsymbol{\Sigma}_{22} \succ \mathbf{O} \implies \boldsymbol{\Sigma}_{22}^{-1} \succ \mathbf{O}$，故对任意 $\mathbf{u} \in \mathbb{R}^{d_1}$ 有 $\mathbf{u}^\top(\boldsymbol{\Sigma}_{12}\boldsymbol{\Sigma}_{22}^{-1}\boldsymbol{\Sigma}_{21})\mathbf{u} = (\boldsymbol{\Sigma}_{21}\mathbf{u})^\top \boldsymbol{\Sigma}_{22}^{-1}(\boldsymbol{\Sigma}_{21}\mathbf{u}) \ge 0$，即 $\boldsymbol{\Sigma}_{11} - \boldsymbol{\Sigma}_{1|2} \succeq \mathbf{O} \iff \boldsymbol{\Sigma}_{1|2} \preceq \boldsymbol{\Sigma}_{11}$！
3. **假！** 支撑集 $(\theta, +\infty)$ 依赖于未知参数 $\theta$，违背指数族支撑集必须与参数无关的铁律！
4. **真！** 由 Ch 35 例题 35.1 知 $X + Y \sim \mathrm{Poisson}(\lambda_1 + \lambda_2)$。对任意 $0 \le k \le n$，直接算条件概率：
   $$P(X = k \mid X + Y = n) = \frac{P(X=k)P(Y=n-k)}{P(X+Y=n)} = \frac{e^{-\lambda_1}\frac{\lambda_1^k}{k!}\cdot e^{-\lambda_2}\frac{\lambda_2^{n-k}}{(n-k)!}}{e^{-(\lambda_1+\lambda_2)}\frac{(\lambda_1+\lambda_2)^n}{n!}} = \binom{n}{k}\left(\frac{\lambda_1}{\lambda_1+\lambda_2}\right)^k\left(\frac{\lambda_2}{\lambda_1+\lambda_2}\right)^{n-k} \quad \blacksquare$$

#### 练习 2 解答
由定理 36.2，存在相互独立的 $Y_k \sim \mathrm{Gamma}(\alpha_k, 1)$（$k=1,2,3,4$）使 $X_k = Y_k / S$（$S = Y_1+Y_2+Y_3+Y_4$）。
由 Ch 35 Gamma 独立可加性，令 $W_1 := Y_1 + Y_2 \sim \mathrm{Gamma}(\alpha_1 + \alpha_2, 1)$，它与 $Y_3, Y_4$ 仍然相互独立且总和仍是 $W_1 + Y_3 + Y_4 = S$！
于是 $(X_1 + X_2, X_3, X_4) = (W_1/S, Y_3/S, Y_4/S)$，再直接反向调用定理 36.2 立得 $(X_1+X_2, X_3, X_4) \sim \mathrm{Dirichlet}(\alpha_1+\alpha_2, \alpha_3, \alpha_4)$！同理将后三项合并为 $Y_2+Y_3+Y_4 \sim \mathrm{Gamma}(\alpha_2+\alpha_3+\alpha_4, 1)$，即得 $X_1 \sim \mathrm{Dirichlet}(\alpha_1, \alpha_2+\alpha_3+\alpha_4)$ 的第一分量，正是 $\mathrm{Beta}(\alpha_1,\; \alpha_2+\alpha_3+\alpha_4)$！$\blacksquare$

#### 练习 3 解答
1. 记 $\mathbf{X} \sim \mathcal{N}(\mu\mathbf{1}, \sigma^2\mathbf{I}_n)$。向量 $\begin{bmatrix}\bar{X} \\ \mathbf{R}\end{bmatrix} = \begin{bmatrix}\frac{1}{n}\mathbf{1}^\top \\ \mathbf{I}_n - \frac{1}{n}\mathbf{1}\mathbf{1}^\top\end{bmatrix}\mathbf{X}$ 是 $\mathbf{X}$ 的线性变换，由定理 36.4 必为联合多元高斯！计算互协方差：
   $$\mathrm{Cov}(\bar{X}, \mathbf{R}) \;=\; \frac{1}{n}\mathbf{1}^\top (\sigma^2\mathbf{I}_n)\left(\mathbf{I}_n - \frac{1}{n}\mathbf{1}\mathbf{1}^\top\right)^\top \;=\; \frac{\sigma^2}{n}\left(\mathbf{1}^\top - \frac{n}{n}\mathbf{1}^\top\right) \;=\; \mathbf{0}^\top$$
   由定理 36.4(4) 立得 $\bar{X}$ 与整个残差向量 $\mathbf{R}$ 相互独立！因 $S^2 = \frac{1}{n-1}\|\mathbf{R}\|_2^2$ 是 $\mathbf{R}$ 的可测函数，故 $\bar{X} \perp S^2$！
2. 令 $\mathbf{Z} := \frac{\mathbf{X}-\mu\mathbf{1}}{\sigma} \sim \mathcal{N}(\mathbf{0}, \mathbf{I}_n)$。因 $\mathbf{P}\mathbf{1} = \mathbf{0}$，故 $\frac{\mathbf{R}}{\sigma} = \mathbf{P}\mathbf{Z}$，从而 $\frac{(n-1)S^2}{\sigma^2} = \|\mathbf{P}\mathbf{Z}\|_2^2 = \mathbf{Z}^\top \mathbf{P}^\top\mathbf{P}\mathbf{Z} = \mathbf{Z}^\top\mathbf{P}\mathbf{Z}$（因 $\mathbf{P}$ 为实对称幂等阵）。
   因 $\mathrm{rank}(\mathbf{P}) = \mathrm{tr}(\mathbf{P}) = n - 1$，由 Ch 16 谱定理存在正交矩阵 $\mathbf{Q}\in O(n)$ 使 $\mathbf{P} = \mathbf{Q}\,\mathrm{diag}(1, \dots, 1, 0)\,\mathbf{Q}^\top$。令 $\mathbf{W} := \mathbf{Q}^\top\mathbf{Z} \sim \mathcal{N}(\mathbf{0}, \mathbf{Q}^\top\mathbf{I}_n\mathbf{Q}) = \mathcal{N}(\mathbf{0}, \mathbf{I}_n)$，则：
   $$\frac{(n - 1)S^2}{\sigma^2} \;=\; \mathbf{W}^\top\,\mathrm{diag}(1,\dots,1,0)\,\mathbf{W} \;=\; \sum_{j=1}^{n-1} W_j^2 \;\sim\; \chi_{n-1}^2$$
   再因 $\frac{\bar{X}-\mu}{\sigma/\sqrt{n}} \sim \mathcal{N}(0, 1)$ 与 $\frac{(n-1)S^2}{\sigma^2}\sim\chi_{n-1}^2$ 独立，相除由定理 36.3 立得 $\frac{\bar{X}-\mu}{S/\sqrt{n}} \sim t_{n-1}$！$\blacksquare$

#### 练习 4 解答
1. 由 $\eta = \ln\lambda$，逆变换 $\lambda = e^\eta$，对先验密度作 Ch 34 一维变量代换（$\left|\frac{d\eta}{d\lambda}\right| = \frac{1}{\lambda}$）：
   $$\pi_\lambda(\lambda) \;=\; \pi_\eta(\ln\lambda)\cdot\frac{1}{\lambda} \;\propto\; \exp\!\big(\tau_0\ln\lambda - \nu_0\lambda\big)\cdot\lambda^{-1} \;=\; \lambda^{\tau_0 - 1}e^{-\nu_0\lambda}\,\mathbf{1}_{\{\lambda>0\}}$$
   对照 Gamma 密度立得 $\lambda \sim \mathrm{Gamma}(\alpha_0, \beta_0)$，其中 $\alpha_0 = \tau_0 > 0,\; \beta_0 = \nu_0 > 0$！
2. 观测 $x_1,\dots,x_n$ 后，由定理 36.6 加法更新得 $\alpha_n = \alpha_0 + \sum_{i=1}^n x_i,\; \beta_n = \beta_0 + n$，故后验为 $\mathrm{Gamma}(\alpha_0 + \sum x_i,\; \beta_0 + n)$。其后验均值为：
   $$\mathbb{E}[\lambda \mid x_1,\dots,x_n] \;=\; \frac{\alpha_0 + n\bar{x}}{\beta_0 + n} \;=\; \frac{\beta_0}{\beta_0 + n}\cdot\frac{\alpha_0}{\beta_0} \;+\; \frac{n}{\beta_0 + n}\cdot\bar{x}$$
   恰好是先验均值 $\frac{\alpha_0}{\beta_0}$（等价伪样本量 $\beta_0$）与样本均值 $\bar{x}$（真实样本量 $n$）的加权凸组合！$\blacksquare$

#### 练习 5 解答
将两高斯密度的指数部分相加（记常数项不依赖 $\mathbf{x}$ 为 $C$）：
$$\begin{aligned}
&-\frac{1}{2}(\mathbf{x}-\boldsymbol{\mu}_1)^\top\boldsymbol{\Lambda}_1(\mathbf{x}-\boldsymbol{\mu}_1) - \frac{1}{2}(\mathbf{x}-\boldsymbol{\mu}_2)^\top\boldsymbol{\Lambda}_2(\mathbf{x}-\boldsymbol{\mu}_2) \\
&\;=\; -\frac{1}{2}\mathbf{x}^\top(\boldsymbol{\Lambda}_1 + \boldsymbol{\Lambda}_2)\mathbf{x} + \mathbf{x}^\top(\boldsymbol{\Lambda}_1\boldsymbol{\mu}_1 + \boldsymbol{\Lambda}_2\boldsymbol{\mu}_2) + C
\end{aligned}$$
记 $\boldsymbol{\Lambda}_* := \boldsymbol{\Lambda}_1 + \boldsymbol{\Lambda}_2 \succ \mathbf{O}$ 与 $\boldsymbol{\mu}_* := \boldsymbol{\Lambda}_*^{-1}(\boldsymbol{\Lambda}_1\boldsymbol{\mu}_1 + \boldsymbol{\Lambda}_2\boldsymbol{\mu}_2)$，二次配方：
$$-\frac{1}{2}\mathbf{x}^\top\boldsymbol{\Lambda}_*\mathbf{x} + \mathbf{x}^\top\boldsymbol{\Lambda}_*\boldsymbol{\mu}_* \;=\; -\frac{1}{2}(\mathbf{x}-\boldsymbol{\mu}_*)^\top\boldsymbol{\Lambda}_*(\mathbf{x}-\boldsymbol{\mu}_*) + \frac{1}{2}\boldsymbol{\mu}_*^\top\boldsymbol{\Lambda}_*\boldsymbol{\mu}_*$$
忽略不含 $\mathbf{x}$ 的常数项，重新归一化后恰好是 $\mathcal{N}(\boldsymbol{\mu}_*,\; \boldsymbol{\Lambda}_*^{-1})$！$\blacksquare$

#### 练习 6 解答要点
1. 样本矩阵均值 $\frac{1}{N}\sum \mathbf{S}^{(k)}$ 应与 $10\mathbf{V} = \begin{bmatrix}20 & 8 \\ 8 & 15\end{bmatrix}$ 吻合至小数点后 1~2 位，且由于 $S_{11} = \sum_{i=1}^{10} z_{i1}^2$ 而 $z_{i1}/\sqrt{V_{11}}\sim\mathcal{N}(0,1)$，故 $S_{11}/V_{11}$ 的直方图与 $\chi_{10}^2$ 解析密度精确贴合；
2. 100,000 次独立抽样下 $\widehat{\mathrm{Corr}}(\bar{X}, S^2) = O(10^{-3}) \approx 0$，且标准化枢轴量精确符合 $t_5$（注意其重尾明显厚于标准正态，KS 检验对 $t_5$ 轻松通过 $p > 0.05$，对 $\mathcal{N}(0,1)$ 则强烈拒绝！）。

</details>
