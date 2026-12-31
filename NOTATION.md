# 全书统一数学符号速查表（NOTATION）

> 科研论文中符号五花八门，本书从第 1 章到第 57 章严格执行以下统一符号体系，并在遇到常见论文变体时显式对照，方便你随时检索。

---

## 1. 逻辑、集合与数域

| 符号 | 含义 | 说明 |
| :--- | :--- | :--- |
| $\forall,\ \exists,\ \exists!$ | 对任意、存在、存在唯一 | 一阶逻辑量词 |
| $\implies,\ \iff$ | 推出（充分）、当且仅当（充要） | $A \iff B$ 表示二者等价 |
| $\triangleq$ 或 $:=$ | 定义为 | 如 $f(x) := x^2$ |
| $\mathbb{N}, \mathbb{Z}, \mathbb{Q}, \mathbb{R}, \mathbb{C}$ | 自然数、整数、有理数、实数、复数集 | $\mathbb{R}_+$ 表示非负实数 $[0,\infty)$，$\mathbb{R}_{++}$ 表示正实数 $(0,\infty)$ |
| $\mathbb{R}^n, \mathbb{R}^{m\times n}, \mathbb{S}^n, \mathbb{S}_+^n, \mathbb{S}_{++}^n$ | $n$ 维实向量、实矩阵、对称、半正定、正定矩阵集 | 优化与矩阵论论文极高频符号 |
| $\mathbf{1}_A(x)$ 或 $\mathbb{I}[\text{条件}]$ | 指示函数（Indicator Function） | 条件成立取 $1$，否则取 $0$ |
| $\sup, \inf, \limsup, \liminf$ | 上确界、下确界、上极限、下极限 | 广义最大/最小界，即使取不到极值也存在 |
| $O, \Omega, \Theta, o, \omega, \tilde{O}$ | 渐近阶记号 | $\tilde{O}$ 表示忽略对数因子（如 $\log n$）的 $O$ |

---

## 2. 线性代数与多重线性代数

| 符号 | 含义 | 说明 |
| :--- | :--- | :--- |
| $x, y, \alpha, \lambda$ | **标量（Scalar）** | 普通斜体小写 |
| $\mathbf{x}, \mathbf{v}, \mathbf{u}, \boldsymbol{\mu}$ | **列向量（Column Vector）** | **全书默认所有向量均为列向量** $\mathbb{R}^{n\times 1}$ |
| $\mathbf{A}, \mathbf{B}, \mathbf{Q}, \boldsymbol{\Sigma}$ | **矩阵（Matrix）** | 粗体大写，$m$ 行 $n$ 列 |
| $\mathcal{T}, \mathcal{A}$ | **张量（Tensor）** | 花体大写，三阶及以上 |
| $\mathbf{I}_n$ 或 $\mathbf{I}$ | $n\times n$ 单位矩阵 | — |
| $\mathbf{A}^\top,\ \mathbf{A}^*$ | 转置、共轭转置（Hermitian 转置） | 实矩阵下 $\mathbf{A}^* = \mathbf{A}^\top$ |
| $\langle \mathbf{x}, \mathbf{y}\rangle$ 或 $\mathbf{x}^\top\mathbf{y}$ | 内积（实数下）；复内积 $\mathbf{x}^*\mathbf{y}$ | 抽象内积空间统一用 $\langle \cdot, \cdot \rangle$ |
| $\|\mathbf{x}\|_p$ | $L_p$ 范数 $(\sum_i |x_i|^p)^{1/p}$ | 不写下标 $\|\mathbf{x}\|$ 默认为欧氏 $L_2$ 范数 |
| $\|\mathbf{A}\|_2,\ \|\mathbf{A}\|_F,\ \|\mathbf{A}\|_*$ | 谱范数（最大奇异值）、Frobenius 范数、核范数（奇异值和） | 矩阵三大核心范数 |
| $\mathbf{A}\odot\mathbf{B},\ \mathbf{A}\otimes\mathbf{B}$ | Hadamard 逐元素积、Kronecker 积（或张量积） | 严格区分矩阵乘法 $\mathbf{AB}$ |
| $\mathrm{vec}(\mathbf{A})$ | 矩阵按列拉直为长列向量 | $\mathrm{vec}(\mathbf{AXB})=(\mathbf{B}^\top\otimes\mathbf{A})\mathrm{vec}(\mathbf{X})$ |
| $\mathrm{tr}(\mathbf{A}),\ \det(\mathbf{A})$ 或 $|\mathbf{A}|$ | 迹（对角线和）、行列式 | — |
| $\mathrm{rank}(\mathbf{A}),\ \ker(\mathbf{A}),\ \mathrm{im}(\mathbf{A})$ | 秩、零空间（核）、列空间（像） | — |
| $\mathbf{A}^{-1},\ \mathbf{A}^+$ | 逆矩阵、Moore-Penrose 伪逆 | — |
| $\mathbf{A} \succeq \mathbf{B},\ \mathbf{A} \succ \mathbf{B}$ | Loewner 偏序：$\mathbf{A}-\mathbf{B}$ 半正定 / 正定 | 对称矩阵空间的核心偏序关系 |

---

## 3. 微积分、向量分析、微分方程与泛函

| 符号 | 含义 | 约定 |
| :--- | :--- | :--- |
| $f'(x),\ \frac{df}{dx},\ \frac{\partial f}{\partial x_i}$ | 一元导数、偏导数 | — |
| $\nabla f(\mathbf{x})$ 或 $\nabla_{\mathbf{x}} f$ | 梯度向量（标量对列向量求导） | **分母布局：与 $\mathbf{x}$ 同形状** |
| $\frac{\partial f}{\partial \mathbf{X}}$ 或 $\nabla_{\mathbf{X}} f$ | 标量对矩阵求导 | **分母布局：与 $\mathbf{X}$ 同形状** |
| $\mathbf{J}_f(\mathbf{x})$ | 雅可比矩阵（向量函数的一阶导数矩阵） | $(\mathbf{J}_f)_{ij} = \frac{\partial f_i}{\partial x_j}$ |
| $\mathbf{H}_f(\mathbf{x})$ 或 $\nabla^2 f(\mathbf{x})$ | 海森矩阵（二阶偏导对称矩阵） | $(\mathbf{H}_f)_{ij} = \frac{\partial^2 f}{\partial x_i \partial x_j}$ |
| $\nabla \cdot \mathbf{F},\ \nabla \times \mathbf{F},\ \Delta f$ | 散度、旋度、拉普拉斯算子 $\sum_i \frac{\partial^2 f}{\partial x_i^2}$ | 向量分析核心算子 |
| $f * g,\ \hat{f}$ 或 $\mathcal{F}\{f\}$ | 卷积、傅里叶变换 | — |
| $\partial f(\mathbf{x})$ | 凸函数在 $\mathbf{x}$ 处的次微分集合 | 不可微点推广的“广义梯度集” |
| $f^*(\mathbf{y})$ | 函数 $f$ 的 Fenchel 共轭 $\sup_{\mathbf{x}}(\langle\mathbf{y},\mathbf{x}\rangle - f(\mathbf{x}))$ | 凸对偶核心工具 |
| $\Gamma(z),\ B(\alpha,\beta),\ \mathrm{erf}(x),\ \delta(x)$ | Gamma、Beta、误差函数、Dirac $\delta$ | 常用特殊/广义函数 |

---

## 4. 概率论、随机过程、统计与信息论

| 符号 | 含义 | 说明 |
| :--- | :--- | :--- |
| $(\Omega, \mathcal{F}, P)$ | 概率空间（样本空间、$\sigma$-代数、概率测度） | — |
| $X \sim P$ 或 $X \sim p(x)$ | 随机变量 $X$ 服从分布 $P$ / 密度 $p$ | 独立同分布记作 i.i.d. |
| $P \ll Q,\ \frac{dP}{dQ}$ | $P$ 关于 $Q$ 绝对连续、Radon-Nikodym 导数 | 似然比与 KL 散度的严格基础 |
| $\mathbb{E}[X],\ \mathrm{Var}(X),\ \mathrm{Cov}(X,Y)$ | 期望、方差、协方差 | 条件期望 $\mathbb{E}[X\mid Y]$ 本身是随机变量 |
| $\varphi_X(t) = \mathbb{E}[e^{itX}]$ | 随机变量 $X$ 的特征函数 | 密度函数的傅里叶变换 |
| $\xrightarrow{a.s.},\ \xrightarrow{L^p},\ \xrightarrow{P},\ \xrightarrow{d}$ | 几乎必然、$L^p$、依概率、依分布收敛 | 四大核心收敛模式 |
| $W_t,\ dW_t,\ \{\mathcal{F}_t\}$ | 标准布朗运动（维纳过程）、布朗增量、信息流 | 随机微积分核心记号 |
| $\mathcal{N}(\boldsymbol{\mu},\boldsymbol{\Sigma})$ | 多元高斯分布 | — |
| $\mathcal{I}(\theta),\ \mathbf{F}(\boldsymbol{\theta})$ | Fisher 信息量 / Fisher 信息矩阵 | — |
| $H(X),\ h(X),\ H(p,q),\ I(X;Y)$ | 离散熵、微分熵、交叉熵、互信息 | — |
| $D_{\mathrm{KL}}(p\|q),\ D_f(p\|q),\ W_p(\mu,\nu)$ | KL 散度、$f$-散度、$p$-Wasserstein 距离 | 分布差异与最优传输核心度量 |

---

## 5. 图论、微分几何与数值分析

| 符号 | 含义 | 说明 |
| :--- | :--- | :--- |
| $G=(V,E),\ \mathbf{A},\ \mathbf{D},\ \mathbf{L}$ | 图、邻接矩阵、度矩阵、图拉普拉斯矩阵 | $\mathbf{L}=\mathbf{D}-\mathbf{A}$ |
| $\mathcal{M},\ T_p\mathcal{M},\ g_p,\ \exp_p$ | 光滑流形、切空间、黎曼度量、指数映射 | 微分几何核心符号 |
| $GL(n), O(n), SO(n), \mathfrak{so}(n)$ | 一般线性群、正交群、特殊正交（旋转）群及其李代数 | 矩阵李群核心记号 |
| $\epsilon_{\text{mach}},\ \kappa(\mathbf{A})$ | 机器精度（Machine Epsilon）、条件数 | 数值稳定性核心指标 |
