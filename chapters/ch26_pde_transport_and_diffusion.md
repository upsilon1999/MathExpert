# 第 26 章 偏微分方程（PDE）导论——输运与扩散

> **卷末收官章**：本章作为**第 5 卷《微分方程与动力系统基础》**的压轴终章，把前两章的单变量时间演化 ODE 正式升维到时空耦合的**偏微分方程（Partial Differential Equations, PDE）**，彻底讲透现代分析与应用数学中最基础的两大演化机制——**输运（Transport / 连续性方程）**与**扩散（Diffusion / 热传导方程）**，并为下一卷**第 6 卷《傅里叶分析与积分变换》**铺平道路。

---

## 1. 章节导读与知识坐标

### 前置依赖
- **第 08–09 章**：分部积分、**Leibniz 积分号下求导法则**、**误差函数 $\mathrm{erf}(x)$** 与 **Dirac $\delta(x)$ 恒等逼近筛选定理**；
- **第 14 章**：函数空间 $L^2[0, L]$ 内积、正交基与正交投影思想；
- **第 16 章**：实对称矩阵特征值、二次型与 **Sylvester 惯性指数**（用于高维二阶线性 PDE 分类）；
- **第 20–21 章**：多元链式法则、雅可比矩阵、多元变量代换与**一维/多元高斯积分**；
- **第 22 章**：散度 $\nabla\cdot\mathbf{F}$、拉普拉斯算子 $\Delta u$、**高斯散度定理**、**Green 第一恒等式**与高维分部积分；
- **第 23 章**：**Jacobi 对数行列式微分公式** $d\ln|\det\mathbf{X}| = \mathrm{tr}(\mathbf{X}^{-1}d\mathbf{X})$（用于推导流映射 Liouville 体积变化律）；
- **第 24–25 章**：常微分方程积分因子法、存在唯一性与向量场演化流。

### 本章核心问题
1. **为什么同样是二阶线性 PDE，椭圆、抛物、双曲三大类却截然不同？** 主部系数对称矩阵的惯性指数如何把 PDE 精准分为静力平衡（椭圆）、不可逆瞬间光滑化（抛物）与有限速波动传播（双曲）？为什么“把热传导方程时间倒放”会触发 **Hadamard 不适定爆炸**？
2. **流体搬运物质时，密度为何必须满足连续性方程？特征线法如何把一阶 PDE 降维成 ODE？** 如何从任意控制体的质量守恒与高斯散度定理一步步推出**连续性方程 $\partial_t\rho + \nabla\cdot(\rho\mathbf{v})=0$**？为何在可压缩流中必须严格区分**纯输运方程**与**连续性方程**？当波速本身依赖振幅（拟线性 **Burgers 方程**）时，为什么特征线会在有限时刻“撞车”产生激波？
3. **一滴墨水为何必然按高斯钟形散开？怎样从零推导出热核基本解，并在有限杆上用分离变量法解出无穷级数？** 在还不借用第 6 卷傅里叶变换的前提下，如何仅凭**抛物缩放对称性 + Boltzmann 自相似变量**从头零跳步推导出 $n$ 维**高斯热核 $\Phi_n(\mathbf{x}, t)$**？如何借 Ch 09 Dirac $\delta$ 筛选定理与 Ch 22 Green 第一恒等式严证初值收敛、瞬间 $C^\infty$ 光滑化、$L^2$ 能量耗散唯一性与弱极值原理？

### 本章知识清单
- PDE 基本概念（阶数、线性/半线性/拟线性/完全非线性、叠加原理）与论文常用偏导简写对照；
- **二阶线性 PDE 分类**（二维判别式 $B^2 - AC$ 与高维对称主部矩阵惯性指数分类：椭圆 / 抛物 / 双曲）及 **Hadamard 适定性**（附**反向热方程高频爆炸反例**）；
- **一阶输运方程与特征线法（Method of Characteristics）**：常系数/带源项线性输运、变系数流映射 $\Phi_t$，以及**拟线性 Burgers 方程有限时间激波破裂时刻 $t_b = -1/\inf g'(x)$** 完整推导；
- **连续性方程 $\partial_t\rho + \nabla\cdot(\rho\mathbf{v})=0$ 质量守恒零跳步推导**、纯输运 vs 连续性方程本质差异、沿特征线的瞬时对数密度演化公式与 **Liouville 体积流公式** $\frac{d}{dt}\ln|\det\mathbf{J}_{\Phi_t}| = \nabla\cdot\mathbf{v}$；
- **热传导 / 扩散方程 $\partial_t u = D\Delta u$**（由 Fick 第一定律推导，顺引对流-扩散方程）；
- **抛物缩放对称性与高斯热核基本解 $\Phi_n(\mathbf{x}, t) = \frac{1}{(4\pi D t)^{n/2}}e^{-\|\mathbf{x}\|_2^2/(4Dt)}$** 零跳步推导、Cauchy 初值卷积解、**跨章闭环 Ch 09 Dirac $\delta$ 初值收敛**、瞬间 $C^\infty$ 光滑化与无限传播速度；
- 有界区域热方程的 **$L^2$ 能量耗散唯一性（Ch 22 Green I）**与**弱极值原理**完整证明（附无界 Tychonoff 非唯一预警）；
- **有限区间 Dirichlet 热方程的分离变量法**、$L^2[0, L]$ 正交投影系数公式与高频模态 $e^{-D(n\pi/L)^2 t}$ 平方级衰减机理（无缝对接第 6 卷傅里叶级数！）。

---

## 2. 从已知出发（平滑过渡）

在第 24–25 章中，我们研究的是**常微分方程（ODE）**：未知量 $y(t)$ 或 $\mathbf{x}(t)\in\mathbb{R}^n$ 只依赖于**一个**自变量（时间 $t$）。哪怕维数 $n = 1000$，每一时刻的状态也只是有限维空间里的一个点。

但是，当你观察一根金属杆上每一处位置的温度 $u(x, t)$，或者三维空间里一团气体的密度分布 $\rho(\mathbf{x}, t)$ 时，未知函数同时依赖**空间坐标 $\mathbf{x}=(x_1,\dots,x_n)^\top$** 与**时间 $t$** 多个自变量！它的变化规律同时牵扯到时间偏导数与空间偏导数——这就是**偏微分方程（Partial Differential Equation, PDE）**。

从动力系统视角看，一个含时演化 PDE 其实就是把第 25 章的有限维状态向量 $\mathbf{x}(t)\in\mathbb{R}^n$ 升级成了**无穷维函数空间里的一整条曲线/曲面 $u(\cdot, t)$**：在每一个时刻 $t$，微分算子（如拉普拉斯算子 $\Delta$）根据当前整张温度曲面的弯曲形态，决定下个瞬间曲面上每一个点该怎么升降。

> 💡 **论文符号对照（PDE 偏导简写惯例）**
> 读论文时，下面几套偏导记号完全等价，随时要能一秒互译：
> - 一阶偏导：$\dfrac{\partial u}{\partial t} \equiv \partial_t u \equiv u_t$，$\dfrac{\partial u}{\partial x_i} \equiv \partial_{x_i} u \equiv \partial_i u \equiv u_{x_i}$；
> - 二阶偏导：$\dfrac{\partial^2 u}{\partial x^2} \equiv \partial_{xx} u \equiv \partial_x^2 u \equiv u_{xx}$，混合偏导 $\dfrac{\partial^2 u}{\partial x\partial y} \equiv \partial_{xy} u \equiv u_{xy}$；
> - 空间算子（总指**只对空间变量 $\mathbf{x}$** 作用，不含 $t$！）：梯度 $\nabla u = (\partial_{x_1}u,\dots,\partial_{x_n}u)^\top$，散度 $\nabla\cdot\mathbf{F} = \sum_{i=1}^n \partial_{x_i} F_i$，拉普拉斯算子 $\Delta u = \nabla^2 u = \sum_{i=1}^n \partial_{x_i}^2 u$。

---

## 3. 核心直觉与几何图像（Intuition First）

在跳进符号定义之前，先把本章最核心的三幅几何画面牢牢钉在脑海里：

### 直觉一：二阶线性 PDE 的三大家族 = 肥皂膜（椭圆）、滴墨入水（抛物）、拨动琴弦（双曲）
二阶线性 PDE 虽然千变万化，但核心行为全部归于三大原型：
1. **椭圆型（如 Laplace 方程 $\Delta u = 0$）——“绷紧的肥皂膜”**：不含时间演化，是一种全局静力平衡。边界铁丝框一旦弯成什么高度，内部每一点都自动取周边邻居的平均值（Ch 22 调和函数平均值定理）。**牵一发而动全身**：你把边界某一点抬高 $1\text{ mm}$，整个肥皂膜内部瞬间全部感知并调整。
2. **抛物型（如热传导方程 $\partial_t u = D\Delta u$）——“滴入清水的一滴墨水”**：带有一阶时间导数和二阶空间拉普拉斯算子。它有强烈的**时间箭头（不可逆）**：哪怕滴下去的墨水边缘极其锐利，经过一刹那就立刻晕染平滑成圆润的钟形；你可以毫不费力预测 10 秒后墨水有多淡，却绝不可能把一盆均匀灰水精准倒放还原成当初滴下的字母形状！
3. **双曲型（如波动方程 $\partial_{tt} u = c^2\Delta u$）——“拨动的吉他琴弦”**：带有二阶时间导数（加速度）和二阶空间导数（张力曲率）。它**时间可逆、能量守恒、且信息传播速度严格有限（等于波速 $c$）**！你在原点弹一下琴弦，距离 $L$ 处的听众在 $t < L/c$ 之前什么也听不到（绝对寂静区），而且尖锐的折角会原封不动地沿着波前向前传播，不会被抹平！

### 直觉二：特征线（Characteristics） = 跳上一艘“随波逐流的小船”
面对一阶输运方程 $\partial_t u + v(x,t)\partial_x u = 0$，如果你站在岸边固定盯住一个坐标 $x$（**欧拉视角 Eulerian View**），水波从你脚下流过，既有时间变化又有空间坡度，看起来很纠结。
但只要你纵身跳上一艘以水流速度 $\dot{X}(t) = v(X(t), t)$ 随波漂流的小船（**拉格朗日视角 Lagrangian View**），小船在时空 $(x, t)$ 平面上划出的轨迹就是**特征线**！坐在船上看脚下的标量值 $u(X(t), t)$，利用多元链式法则：
$$\frac{d}{dt} u\big(X(t), t\big) \;=\; \partial_t u + \dot{X}(t)\,\partial_x u \;=\; \partial_t u + v\,\partial_x u \;=\; 0$$
**神奇的事情发生了：复杂的 PDE 沿着特征线瞬间坍缩成了全导数为零的普通 ODE！** 标量值被原封不动地打包在小船上顺流搬运。而如果水波速度本身与波高有关（$\dot{X}=u$，高浪跑得比低浪快），后面的高浪早晚会追上前面的低浪——两条特征线在 $(x, t)$ 平面上**迎头相撞**，光滑波面瞬间卷成垂直断崖，这就是**激波（Shock Wave）**的几何诞生！

### 直觉三：热传导方程 = “哪儿凸就压平、哪儿凹就填满”的局部抹平机器
回忆第 22 章我们零跳步证明的**拉普拉斯球面均值偏差定理**：
$$\Delta u(\mathbf{x}_0) \;=\; \lim_{r\to 0}\frac{2n}{r^2}\Big(\bar{u}_{S_r(\mathbf{x}_0)} - u(\mathbf{x}_0)\Big)$$
把它代进热传导方程 $\partial_t u = D\Delta u$，方程瞬间说出了一句极其直白的大白话：
> **每一点温度的上升速度 $\partial_t u$，正比于“它周围邻居的平均温度比它自己高出多少”！**
- 如果某一点是**局部温度最高峰**，周围邻居都比它冷（$\bar{u} < u$），于是 $\Delta u \le 0 \implies \partial_t u \le 0$，峰顶**只降不升**！
- 如果某一点是**局部温度最低谷**，周围邻居都比它热（$\bar{u} > u$），于是 $\Delta u \ge 0 \implies \partial_t u \ge 0$，谷底**只升不降**！
这句大白话其实已经提前剧透了本章两大核心定理——**极值原理（内部永远不会凭空冒出新的极高/极低温）**与**高频锯齿瞬间被抹平**！

---

## 4. 严谨定义、核心定理与无跳步推导（Rigorous Core）

### 4.1 PDE 基本分类、二阶线性 PDE 判别与 Hadamard 适定性

**定义 26.1（偏微分方程的阶与线性层级）**
设 $u : \Omega \subset \mathbb{R}^d \to \mathbb{R}$ 为多元未知函数，形如 $F(\mathbf{z}, u, \nabla u, \nabla^2 u, \dots, D^k u) = 0$ 的方程称为 **$k$ 阶偏微分方程**（其中 $k$ 为出现的最高偏导阶数）。按 $u$ 及其导数的出现方式，由弱到强分为四级：
1. **线性（Linear）**：关于 $u$ 及所有偏导数都是线性的，即 $\mathcal{L}[u] = f(\mathbf{z})$，其中微分算子 $\mathcal{L}$ 满足**线性叠加原理**：
   $$\mathcal{L}[c_1 u_1 + c_2 u_2] \;=\; c_1\mathcal{L}[u_1] + c_2\mathcal{L}[u_2] \qquad (\forall\,c_1, c_2 \in \mathbb{R})$$
   当右端源项 $f \equiv 0$ 时称为**齐次线性 PDE**。
2. **半线性（Semilinear）**：最高阶导数项系数只依赖自变量 $\mathbf{z}$，非线性仅出现在低阶项（如反应扩散方程 $u_t - D\Delta u = u(1-u)$）。
3. **拟线性（Quasilinear）**：关于最高阶导数是线性的，但最高阶导数的系数可以依赖 $u$ 或低阶导数（如无粘 Burgers 方程 $u_t + u\,u_x = 0$）。
4. **完全非线性（Fully Nonlinear）**：关于最高阶导数本身也是非线性的（如 Monge-Ampère 方程 $\det(\mathbf{H}_u) = f$ 或 Eikonal 方程 $\|\nabla u\|_2 = 1$）。

---

#### 二阶线性 PDE 的严格分类（直接调用 Ch 16 实对称矩阵惯性指数！）

考虑最一般的 $d$ 维二阶线性 PDE：
$$\underbrace{\sum_{i=1}^{d}\sum_{j=1}^{d} a_{ij}(\mathbf{z})\,\frac{\partial^2 u}{\partial z_i\partial z_j}}_{\text{二阶主部（Principal Part）}} \;+\; \sum_{i=1}^{d} b_i(\mathbf{z})\,\frac{\partial u}{\partial z_i} \;+\; c(\mathbf{z})\,u \;=\; f(\mathbf{z}) \tag{26.1}$$
由于对 $C^2$ 解由第 20 章 Schwarz 定理有 $\partial_{z_i z_j} u = \partial_{z_j z_i} u$，我们总可以无损地把系数矩阵对称化为实对称矩阵 $\mathbf{A}(\mathbf{z}) = \big(a_{ij}(\mathbf{z})\big) \in \mathbb{S}^d$（令 $\tilde{a}_{ij} = \frac{1}{2}(a_{ij}+a_{ji})$）。

**定义 26.2（二阶线性 PDE 的三类标准分类）**
由第 16 章谱定理与 **Sylvester 惯性定理**，在任意可逆线性坐标变换 $\tilde{\mathbf{z}} = \mathbf{P}\mathbf{z}$ 下，主部系数矩阵经历合同变换 $\tilde{\mathbf{A}} = \mathbf{P}\mathbf{A}\mathbf{P}^\top$，其特征值的正/负/零个数 $(n_+, n_-, n_0)$ 是**绝对不变量**！据此在点 $\mathbf{z}$ 处分类如下：
1. **椭圆型（Elliptic）**：$\mathbf{A}(\mathbf{z})$ 所有特征值非零且**同号**（即 $\mathbf{A} \succ \mathbf{O}$ 或 $\mathbf{A} \prec \mathbf{O}$，$n_0 = 0$）。
   - *二维特例*（$A u_{xx} + 2B u_{xy} + C u_{yy} + \cdots = f$，$\mathbf{A}=\begin{bmatrix}A&B\\B&C\end{bmatrix}$）：$\det\mathbf{A} = AC - B^2 > 0 \iff \mathbf{B^2 - AC < 0}$！
   - *原型*：**Laplace 方程** $\Delta u = 0$ 与 **Poisson 方程** $-\Delta u = f$（此时 $\mathbf{A} = \mathbf{I}_n$，全正特征值）。
2. **双曲型（Hyperbolic）**：$\mathbf{A}(\mathbf{z})$ 所有特征值非零，且**恰有 $1$ 个特征值与其余 $d-1$ 个特征值异号**（惯性指数为 $(1, d-1, 0)$ 或 $(d-1, 1, 0)$）。
   - *二维特例*：$\det\mathbf{A} = AC - B^2 < 0 \iff \mathbf{B^2 - AC > 0}$！
   - *原型*：**波动方程** $\partial_{tt} u - c^2\Delta u = 0$（$\mathbf{z}=(t, x_1,\dots,x_n)^\top$，$\mathbf{A}=\mathrm{diag}(1, -c^2,\dots,-c^2)$，一正 $n$ 负）。
3. **抛物型（Parabolic）**：$\mathbf{A}(\mathbf{z})$ 恰有 **$1$ 个零特征值**，其余 $d-1$ 个特征值**同号**（惯性指数为 $(d-1, 0, 1)$ 或 $(0, d-1, 1)$），且对应零特征值方向存在非零一阶导数项。
   - *二维特例*：$\det\mathbf{A} = AC - B^2 = 0 \iff \mathbf{B^2 - AC = 0}$（且 $A,B,C$ 不全为零）！
   - *原型*：**热传导 / 扩散方程** $\partial_t u - D\Delta u = 0$（$\mathbf{z}=(t, x_1,\dots,x_n)^\top$，$\mathbf{A}=\mathrm{diag}(0, -D,\dots,-D)$，时间方向退化为零特征值并配有 $\partial_t u$）。

> 💡 **一维波动方程速览（双曲型有限传播速度对照）**
> 考察一维波动方程 $u_{tt} - c^2 u_{xx} = 0$（$c>0$）。利用算子因式分解 $(\partial_t - c\partial_x)(\partial_t + c\partial_x)u = 0$（将在练习 3 中零跳步推导出完整的 **d'Alembert 公式**）：
> $$u(x, t) \;=\; \frac{1}{2}\big[g(x - ct) + g(x + ct)\big] + \frac{1}{2c}\int_{x-ct}^{x+ct} h(s)\,ds$$
> 可见点 $(x, t)$ 处的解**只依赖**初值在闭区间 $[x-ct,\, x+ct]$（**依赖域 Domain of Dependence**）上的取值！波速严格封顶为 $c$，与稍后抛物型热方程的“无限传播速度”形成鲜明对比。

---

#### Hadamard 适定性与“反向热方程”灾难反例

法国数学家 Jacques Hadamard 指出，一个有数学与物理意义的 PDE 定解问题（方程 + 初始条件/边界条件）必须满足三条**适定性（Well-Posedness）**标准：
1. **存在性（Existence）**：至少存在一个解；
2. **唯一性（Uniqueness）**：解是唯一的；
3. **稳定性 / 连续依赖性（Stability）**：初边值发生微小扰动时，解的变化也必须保持微小。

若违背任意一条，就称为**不适定（Ill-Posed）**。

> ⚠️ **经典反例：反向热方程（Backward Heat Equation）为什么剧烈不适定？**
> 设想把热传导方程时间倒放（等价于把扩散系数 $D > 0$ 改成 $-D < 0$）：
> $$\partial_t u \;=\; -D\,\partial_{xx} u \qquad (x \in \mathbb{R},\; t > 0)$$
> 对比两组几乎完全一样的初值：
> - 零初值 $u^{(0)}(x, 0) \equiv 0$，显然对应恒零解 $u^{(0)}(x, t) \equiv 0$；
> - 给它加上一个振幅任意微小的正弦高频扰动 $u^{(k)}(x, 0) = \dfrac{1}{k}\sin(kx)$（当 $k \to \infty$ 时，初值一致误差 $\sup_x |u^{(k)}(x,0) - u^{(0)}(x,0)| = \dfrac{1}{k} \to 0$！）。
>
> 直接求偏导可验证，它的精确解为：
> $$u^{(k)}(x, t) \;=\; \frac{1}{k}\,e^{+D k^2 t}\sin(kx)$$
> 检验：$\partial_t u^{(k)} = D k\,e^{Dk^2 t}\sin(kx)$，而 $-D\partial_{xx} u^{(k)} = -D\big(-k^2 \frac{1}{k}e^{Dk^2 t}\sin(kx)\big) = D k\,e^{Dk^2 t}\sin(kx)$，分毫不差！
> 现在固定**任意微小的正时刻** $t = 10^{-6} > 0$，考察扰动后的最大振幅：
> $$\sup_{x\in\mathbb{R}}\big|u^{(k)}(x, t) - u^{(0)}(x, t)\big| \;=\; \frac{e^{D k^2 t}}{k} \;\xrightarrow{\;k\to\infty\;}\; +\infty \text{ !}$$
> 哪怕初始测量误差只有 $10^{-100}$，只要包含足够高频率的微弱噪声，一瞬间就被 $e^{+Dk^2 t}$ 炸成天文数字！这从纯数学根源上彻底判处了“精确逆转扩散过程”的死刑——**热扩散天然具有不可逆的时间方向**！

---

### 4.2 一阶输运方程、特征线法与非线性激波破裂

现在我们从最基本的一阶演化 PDE——**输运方程（Transport / Advection Equation）**出发，亲手体验**特征线法（Method of Characteristics）**如何把偏微分方程“降维打击”成常微分方程。

**定理 26.1（常系数线性输运方程的通解与带源阻尼推广）**
1. 设常速度向量 $\mathbf{c}\in\mathbb{R}^n$，初值函数 $g \in C^1(\mathbb{R}^n)$，则齐次线性输运初值问题
   $$\partial_t u(\mathbf{x}, t) + \mathbf{c}\cdot\nabla u(\mathbf{x}, t) \;=\; 0, \qquad u(\mathbf{x}, 0) = g(\mathbf{x}) \tag{26.2}$$
   在 $\mathbb{R}^n \times \mathbb{R}$ 上有**唯一** $C^1$ 解：
   $$u(\mathbf{x}, t) \;=\; g(\mathbf{x} - \mathbf{c}t) \tag{26.3}$$
2. 更一般地，考虑带线性阻尼 $\alpha\in\mathbb{R}$ 与连续外源 $f \in C^1(\mathbb{R}^n\times\mathbb{R})$ 的非齐次输运方程
   $$\partial_t u + \mathbf{c}\cdot\nabla u + \alpha u \;=\; f(\mathbf{x}, t), \qquad u(\mathbf{x}, 0) = g(\mathbf{x})$$
   其唯一 $C^1$ 解为：
   $$u(\mathbf{x}, t) \;=\; e^{-\alpha t}g(\mathbf{x} - \mathbf{c}t) + \int_0^t e^{-\alpha(t-s)}\,f\big(\mathbf{x} - \mathbf{c}(t - s),\, s\big)\,ds \tag{26.4}$$

**【无跳步证明】**
直接证明更一般的第 2 部分（令 $\alpha = 0, f \equiv 0$ 即得第 1 部分）。
- **步骤 1（构造特征线族）**：对任意初始出发点 $\mathbf{x}_0 \in \mathbb{R}^n$，令小船以常速度 $\mathbf{c}$ 沿直线运动：
  $$\mathbf{X}(t) \;:=\; \mathbf{x}_0 + \mathbf{c}t \quad \text{（满足 } \dot{\mathbf{X}}(t) = \mathbf{c},\; \mathbf{X}(0) = \mathbf{x}_0\text{）}$$
- **步骤 2（沿特征线化为 ODE）**：定义沿该特征线的单变量函数 $z(t) := u(\mathbf{X}(t), t) = u(\mathbf{x}_0 + \mathbf{c}t,\, t)$。假设 $u\in C^1$ 是原 PDE 的解，由第 20 章多元链式法则求全导数：
  $$z'(t) \;=\; \frac{d}{dt} u(\mathbf{x}_0 + \mathbf{c}t,\, t) \;=\; \partial_t u(\mathbf{x}_0 + \mathbf{c}t,\, t) + \mathbf{c}\cdot\nabla u(\mathbf{x}_0 + \mathbf{c}t,\, t)$$
  代入原 PDE，立刻化为一阶线性常微分方程：
  $$z'(t) + \alpha z(t) \;=\; f(\mathbf{x}_0 + \mathbf{c}t,\, t), \qquad z(0) = u(\mathbf{x}_0, 0) = g(\mathbf{x}_0)$$
- **步骤 3（Ch 24 积分因子求解）**：两边同乘积分因子 $e^{\alpha t}$，得 $\frac{d}{dt}\big(e^{\alpha t}z(t)\big) = e^{\alpha t}f(\mathbf{x}_0 + \mathbf{c}t,\, t)$。从 $0$ 积分到 $t$ 再同乘 $e^{-\alpha t}$，得到唯一解：
  $$u(\mathbf{x}_0 + \mathbf{c}t,\, t) \;=\; z(t) \;=\; e^{-\alpha t}g(\mathbf{x}_0) + \int_0^t e^{-\alpha(t-s)}\,f(\mathbf{x}_0 + \mathbf{c}s,\, s)\,ds$$
- **步骤 4（反解 $\mathbf{x}_0$ 回到欧拉坐标）**：给定任意时空点 $(\mathbf{x}, t)$，唯一确定穿过它的特征线起点为 $\mathbf{x}_0 = \mathbf{x} - \mathbf{c}t$。代入上式并注意 $\mathbf{x}_0 + \mathbf{c}s = \mathbf{x} - \mathbf{c}(t-s)$，立得式（26.4）！这同时证明了唯一性。反向验证存在性：因为 $g, f \in C^1$，利用链式法则与 Leibniz 积分号下求导法则对式（26.4）直接求 $\partial_t u + \mathbf{c}\cdot\nabla u$：
  - 第一项：$\partial_t(e^{-\alpha t}g(\mathbf{x}-\mathbf{c}t)) + \mathbf{c}\cdot\nabla(e^{-\alpha t}g(\mathbf{x}-\mathbf{c}t)) = -\alpha e^{-\alpha t}g - e^{-\alpha t}\mathbf{c}\cdot\nabla g + e^{-\alpha t}\mathbf{c}\cdot\nabla g = -\alpha e^{-\alpha t}g$；
  - 第二项记 $I(\mathbf{x}, t) := \int_0^t e^{-\alpha(t-s)}f(\mathbf{x}-\mathbf{c}(t-s), s)\,ds$，由 Ch 09 变上限求导法得
    $$\partial_t I = f(\mathbf{x}, t) - \alpha I - \int_0^t e^{-\alpha(t-s)}\,\mathbf{c}\cdot\nabla f(\mathbf{x}-\mathbf{c}(t-s), s)\,ds$$
    而 $\mathbf{c}\cdot\nabla I = +\int_0^t e^{-\alpha(t-s)}\,\mathbf{c}\cdot\nabla f(\mathbf{x}-\mathbf{c}(t-s), s)\,ds$。两式相加积分项精准抵消，得 $\partial_t I + \mathbf{c}\cdot\nabla I + \alpha I = f(\mathbf{x}, t)$！验证完毕！$\blacksquare$

---

#### 推广 1：变系数输运方程与流映射（Flow Map）$\Phi_t$

若速度场 $\mathbf{v}(\mathbf{x}, t) \in C^1(\mathbb{R}^n \times \mathbb{R}; \mathbb{R}^n)$ 随位置与时间变化（且满足线性增长或全局 Lipschitz 条件以防有限时间爆破，呼应 Ch 24 练习 4！），考察**变系数线性输运方程**：
$$\partial_t u(\mathbf{x}, t) + \mathbf{v}(\mathbf{x}, t)\cdot\nabla u(\mathbf{x}, t) \;=\; 0, \qquad u(\mathbf{x}, 0) = g(\mathbf{x}) \tag{26.5}$$
1. 求解特征常微分方程组（Characteristic ODE）：
   $$\frac{d\mathbf{X}}{dt} \;=\; \mathbf{v}\big(\mathbf{X}(t),\, t\big), \qquad \mathbf{X}(0) = \mathbf{x}_0$$
   把从 $\mathbf{x}_0$ 出发在时刻 $t$ 到达的位置记作**流映射（Flow Map）** $\mathbf{X}(t) = \Phi_t(\mathbf{x}_0)$；由 Picard-Lindelöf 唯一性定理，不同起点出发的特征轨道永不相交，因此 $\Phi_t : \mathbb{R}^n \to \mathbb{R}^n$ 是光滑双射（微分同胚），其逆映射 $\Phi_t^{-1}(\mathbf{x})$ 给出“此刻位于 $\mathbf{x}$ 的流体微团在 $t=0$ 时的老家 $\mathbf{x}_0$”。
2. 沿特征线 $\frac{d}{dt} u(\Phi_t(\mathbf{x}_0), t) = \partial_t u + \mathbf{v}\cdot\nabla u = 0 \implies u(\Phi_t(\mathbf{x}_0), t) = g(\mathbf{x}_0)$。反代 $\mathbf{x}_0 = \Phi_t^{-1}(\mathbf{x})$，立得全局精确解：
   $$u(\mathbf{x}, t) \;=\; g\!\left(\Phi_t^{-1}(\mathbf{x})\right) \tag{26.6}$$

---

#### ⚠️ 推广 2 与经典破裂反例：拟线性无粘 Burgers 方程的有限时间激波！

如果波的传播速度**不再由外部给定的 $\mathbf{v}$ 决定，而是等于波的振幅 $u$ 本身**，就得到非线性 PDE 中最著名的原型——**无粘 Burgers 方程（Inviscid Burgers' Equation）**：
$$\partial_t u + u\,\partial_x u \;=\; 0, \qquad u(x, 0) = g(x) \tag{26.7}$$
我们同样祭出特征线法！设特征曲线 $X(t)$ 满足 $\dot{X}(t) = u(X(t), t),\; X(0) = x_0$。
1. 计算 $u$ 沿特征线的全导数：
   $$\frac{d}{dt} u(X(t), t) \;=\; \partial_t u + \dot{X}(t)\,\partial_x u \;=\; \partial_t u + u\,\partial_x u \;=\; 0$$
   所以 $u(X(t), t) \equiv u(X(0), 0) = g(x_0)$ 保持常值！
2. 代回特征线 ODE：$\dot{X}(t) = g(x_0)$ 也是常数！因此每条特征线竟然**依然是直线**：
   $$X(t) \;=\; x_0 + g(x_0)\,t$$
   并且光滑解满足隐式方程 $u(x, t) = g\big(x - u(x, t)\,t\big)$。
3. **致命转折（特征线撞车！）**：在线性方程（26.2）里所有特征线斜率相同（彼此平行，永不相交）；但在 Burgers 方程里，起点 $x_0$ 的坡高 $g(x_0)$ 越大，向右行进的速度越快！只要初值 $g$ 在某处存在下降坡（$g'(x_0) < 0$，左边高、右边低），左边出发的快特征线**必然在有限时间内追上并撞穿右边出发的慢特征线**！
4. **精确推导首次激波破裂时刻（Breaking Time）$t_b$**：对隐式解 $u(x, t) = g(x - u(x,t)\,t)$ 两边关于 $x$ 求偏导（应用链式法则）：
   $$\partial_x u \;=\; g'(x - u t)\cdot\big(1 - t\,\partial_x u\big) \;\implies\; \big(1 + t\,g'(x_0)\big)\,\partial_x u \;=\; g'(x_0)$$
   于是沿特征线 $x = x_0 + g(x_0)t$ 的精确空间斜率为：
   $$\partial_x u\big(x_0 + g(x_0)t,\, t\big) \;=\; \frac{g'(x_0)}{1 + t\,g'(x_0)} \tag{26.8}$$
   当 $g'(x_0) < 0$ 时，分母 $1 + t\,g'(x_0)$ 从 $1$ 单调降到 $0$！第一次归零的时刻就是波面切线变垂直（$|\partial_x u| \to \infty$）、光滑经典解彻底崩塌诞生**激波（Shock）**的精确时刻：
   $$t_b \;=\; -\frac{1}{\inf_{x_0\in\mathbb{R}} g'(x_0)} \tag{26.9}$$
   例如对光滑高斯波 $g(x) = e^{-x^2}$，求导得 $g'(x) = -2xe^{-x^2}$，$g''(x) = (4x^2 - 2)e^{-x^2} = 0$ 在最陡下坡拐点 $x_0^* = \frac{1}{\sqrt{2}}$ 处取到全局最小斜率 $g'(x_0^*) = -\sqrt{2}\,e^{-1/2}$，故首次破裂时刻精准等于：
   $$t_b \;=\; \frac{e^{1/2}}{\sqrt{2}} \;=\; \sqrt{\frac{e}{2}} \;\approx\; 1.165822$$
   （注意：哪怕初值 $g(x) = e^{-x^2}$ 是 $C^\infty$ 无限光滑的解析函数，非线性 PDE 也能在有限时间内自发造出间断激波——这与稍后线性热方程把间断瞬间磨光滑正好是**完全相反的两极**！）

---

### 4.3 连续性方程（质量守恒律）与 Liouville 体积流定理

在流体力学、统计物理与概率演化中，最核心的一阶 PDE 往往不是纯输运方程，而是由**质量守恒律（Conservation of Mass）**导出的**连续性方程（Continuity Equation）**。它也是第 22 章高斯散度定理最光辉的舞台之一！

**定理 26.2（连续性方程的严格推导）**
设 $\rho(\mathbf{x}, t) \in C^1(\mathbb{R}^n \times [0, \infty))$ 是空间标量密度场，$\mathbf{v}(\mathbf{x}, t) \in C^1(\mathbb{R}^n \times [0, \infty); \mathbb{R}^n)$ 是驱动其流动的速度场，定义**质量通量向量场（Mass Flux）** $\mathbf{J}(\mathbf{x}, t) := \rho(\mathbf{x}, t)\mathbf{v}(\mathbf{x}, t)$（单位时间穿过单位截面的质量流量）。若空间中无源无汇（质量既不凭空产生也不凭空消失），则对**任意**固定的有界光滑控制体 $\Omega \subset \mathbb{R}^n$，其内部总质量的时间变化率必等于穿过边界 $\partial\Omega$ 净流入的质量通量：
$$\frac{d}{dt}\int_\Omega \rho(\mathbf{x}, t)\,d\mathbf{x} \;=\; -\oint_{\partial\Omega} \big(\rho(\mathbf{x}, t)\mathbf{v}(\mathbf{x}, t)\big)\cdot\mathbf{n}(\mathbf{x})\,dS \tag{26.10}$$
（其中 $\mathbf{n}$ 为 $\partial\Omega$ 的单位**外**法向量，故流出为正、净流入带负号）。则 $\rho$ 与 $\mathbf{v}$ 必逐点满足**连续性方程**：
$$\partial_t \rho(\mathbf{x}, t) + \nabla\cdot\big(\rho(\mathbf{x}, t)\mathbf{v}(\mathbf{x}, t)\big) \;=\; 0 \tag{26.11}$$

**【无跳步证明】**
1. **左端微分移入积分号**：因为控制体 $\Omega$ 固定不随时间变化，且 $\rho \in C^1$（故 $\partial_t\rho$ 在紧集 $\overline{\Omega}\times[t_0-\delta, t_0+\delta]$ 上连续有界），由第 09 章 **Leibniz 积分号下求导法则**：
   $$\frac{d}{dt}\int_\Omega \rho(\mathbf{x}, t)\,d\mathbf{x} \;=\; \int_\Omega \partial_t\rho(\mathbf{x}, t)\,d\mathbf{x}$$
2. **右端面积分化为体积分**：因为 $\rho\mathbf{v} \in C^1$，由第 22 章 **一般 $n$ 维高斯散度定理**：
   $$-\oint_{\partial\Omega} (\rho\mathbf{v})\cdot\mathbf{n}\,dS \;=\; -\int_\Omega \nabla\cdot(\rho\mathbf{v})\,d\mathbf{x}$$
3. **合并并运用任意控制体局部化（反证法）**：移项合并两式，得到对**任意**光滑有界区域 $\Omega \subset \mathbb{R}^n$ 恒有
   $$\int_\Omega \Big[\partial_t\rho(\mathbf{x}, t) + \nabla\cdot\big(\rho(\mathbf{x}, t)\mathbf{v}(\mathbf{x}, t)\big)\Big]\,d\mathbf{x} \;=\; 0$$
   记被积连续函数为 $h(\mathbf{x}) := \partial_t\rho(\mathbf{x}, t) + \nabla\cdot(\rho\mathbf{v})(\mathbf{x}, t)$。反设存在某点 $\mathbf{x}_0$ 使 $h(\mathbf{x}_0) \neq 0$，不妨设 $h(\mathbf{x}_0) = c > 0$。由连续性（Ch 19），存在半径 $r > 0$ 使开球 $B_r(\mathbf{x}_0)$ 上处处有 $h(\mathbf{x}) > c/2$。取控制体 $\Omega = B_r(\mathbf{x}_0)$，则：
   $$\int_{B_r(\mathbf{x}_0)} h(\mathbf{x})\,d\mathbf{x} \;\ge\; \frac{c}{2}\cdot\mathrm{Vol}\big(B_r(\mathbf{x}_0)\big) \;>\; 0$$
   与积分恒为零矛盾！因此 $h(\mathbf{x}) \equiv 0$ 逐点成立，证毕！$\blacksquare$

> ⚠️ **高频易错陷阱：绝对不要把“连续性方程”与“纯输运方程”混为一谈！**
> 利用第 22 章散度乘积法则 $\nabla\cdot(\rho\mathbf{v}) = \mathbf{v}\cdot\nabla\rho + \rho(\nabla\cdot\mathbf{v})$，把连续性方程（26.11）彻底展开：
> $$\underbrace{\partial_t\rho + \mathbf{v}\cdot\nabla\rho}_{\text{纯输运左端（物质导数 } \frac{D\rho}{Dt}\text{）}} \;+\; \underbrace{\rho\,(\nabla\cdot\mathbf{v})}_{\text{压缩/膨胀密度修正项！}} \;=\; 0 \tag{26.12}$$
> - **只有当速度场不可压缩（无散度 $\nabla\cdot\mathbf{v} \equiv 0$）时**，修正项才消失，连续性方程才退化为纯输运方程 $\partial_t\rho + \mathbf{v}\cdot\nabla\rho = 0$！
> - 若速度场在某处汇聚收缩（$\nabla\cdot\mathbf{v} < 0$），流进小盒子的比流出的多，为了保住总质量不流失，物质被迫挤在一起，密度沿特征线**必须抬高**（$-\rho(\nabla\cdot\mathbf{v}) > 0$）；反之若流场发散膨胀（$\nabla\cdot\mathbf{v} > 0$），密度必然被稀释降低！

---

#### 沿特征线的瞬时密度演化公式与 Liouville 体积流定理（五章大闭环！）

由式（26.12），沿着特征轨迹 $\dot{\mathbf{X}}(t) = \mathbf{v}(\mathbf{X}(t), t),\; \mathbf{X}(0)=\mathbf{x}_0$（记流映射 $\mathbf{X}(t)=\Phi_t(\mathbf{x}_0)$），密度 $z(t) := \rho(\mathbf{X}(t), t)$ 满足极其优美的一阶线性齐次 ODE：
$$\frac{dz}{dt} \;=\; -(\nabla\cdot\mathbf{v})\big(\mathbf{X}(t), t\big)\cdot z(t), \qquad z(0) = \rho_0(\mathbf{x}_0)$$
分离变量（或取对数 $\frac{d}{dt}\ln\rho = -\nabla\cdot\mathbf{v}$）从 $0$ 积分到 $t$，立得**瞬时对数密度演化公式（Instantaneous Change of Variables）**：
$$\ln\rho\big(\mathbf{X}(t), t\big) \;=\; \ln\rho_0(\mathbf{x}_0) - \int_0^t (\nabla\cdot\mathbf{v})\big(\mathbf{X}(s), s\big)\,ds \tag{26.13}$$
等价写法：$\rho\big(\Phi_t(\mathbf{x}_0), t\big) = \rho_0(\mathbf{x}_0)\exp\!\left(-\int_0^t (\nabla\cdot\mathbf{v})(\Phi_s(\mathbf{x}_0), s)\,ds\right)$！

更妙的是，我们还能把式（26.13）与第 21 章变量代换雅可比行列式、第 23 章 Jacobi 矩阵微分公式彻底打通！

**推论 26.1（Liouville 体积流公式 / 流映射雅可比行列式演化律）**
设 $\Phi_t(\mathbf{x}_0)$ 是 $C^2$ 速度场 $\mathbf{v}(\mathbf{x}, t)$ 生成的流映射，记其对初值的空间雅可比矩阵为 $\mathbf{J}(t) := \mathbf{J}_{\Phi_t}(\mathbf{x}_0) \in \mathbb{R}^{n\times n}$。则对任意 $t$：
$$\frac{d}{dt}\ln\big|\det\mathbf{J}_{\Phi_t}(\mathbf{x}_0)\big| \;=\; (\nabla\cdot\mathbf{v})\big(\Phi_t(\mathbf{x}_0), t\big) \tag{26.14}$$
进而 $\big|\det\mathbf{J}_{\Phi_t}(\mathbf{x}_0)\big| = \exp\!\left(\int_0^t (\nabla\cdot\mathbf{v})(\Phi_s(\mathbf{x}_0), s)\,ds\right)$。

**【无跳步证明（4 行直通 Ch 20 + Ch 22 + Ch 23！）】**
1. 对流映射定义式 $\frac{\partial}{\partial t}\Phi_t(\mathbf{x}_0) = \mathbf{v}(\Phi_t(\mathbf{x}_0), t)$ 两边关于初值 $\mathbf{x}_0$ 求雅可比矩阵（由 Schwarz 定理交换 $\partial_t$ 与 $\nabla_{\mathbf{x}_0}$，并应用第 20 章多元链式法则）：
   $$\dot{\mathbf{J}}(t) \;=\; \mathbf{J}_{\mathbf{v}}\big(\Phi_t(\mathbf{x}_0), t\big)\,\mathbf{J}(t), \qquad \mathbf{J}(0) = \mathbf{I}_n$$
   （这就是著名的**变分方程 Variational Equation**！）
2. 因为 $\Phi_t$ 是微分同胚，矩阵 $\mathbf{J}(t)$ 处处可逆且 $\det\mathbf{J}(0)=1>0$，故 $\det\mathbf{J}(t) > 0$。
3. 直接套用第 23 章 **Jacobi 对数行列式微分公式** $\frac{d}{dt}\ln|\det\mathbf{J}(t)| = \mathrm{tr}\big(\mathbf{J}(t)^{-1}\dot{\mathbf{J}}(t)\big)$，并利用迹的循环不变性（Ch 11）与散度的迹定义（Ch 22：$\mathrm{tr}(\mathbf{J}_{\mathbf{v}}) = \nabla\cdot\mathbf{v}$）：
   $$\frac{d}{dt}\ln\big|\det\mathbf{J}(t)\big| \;=\; \mathrm{tr}\Big(\mathbf{J}(t)^{-1}\,\mathbf{J}_{\mathbf{v}}\,\mathbf{J}(t)\Big) \;=\; \mathrm{tr}\Big(\mathbf{J}_{\mathbf{v}}\big(\Phi_t(\mathbf{x}_0), t\big)\Big) \;=\; (\nabla\cdot\mathbf{v})\big(\Phi_t(\mathbf{x}_0), t\big)$$
4. 将式（26.14）与式（26.13）相乘，立即得到 $\rho(\Phi_t(\mathbf{x}_0), t)\,\big|\det\mathbf{J}_{\Phi_t}(\mathbf{x}_0)\big| \equiv \rho_0(\mathbf{x}_0)$——**这正是第 21 章多元变量代换公式下的全局质量守恒** $\int_{\Phi_t(\Omega)}\rho(\mathbf{x}, t)\,d\mathbf{x} = \int_\Omega \rho_0(\mathbf{x}_0)\,d\mathbf{x}_0$！五章纯数学知识在此严丝合缝地完成了完美闭环！$\blacksquare$

---

### 4.4 热传导 / 扩散方程、高斯热核基本解与极值/能量唯一性

现在把目光从“流体带着物质整体漂移”转向自然界另一大普遍机制——**扩散（Diffusion）**。

#### 从 Fick 第一定律推导热传导/扩散方程
热传导（Fourier 定律）与分子扩散（**Fick 第一定律**）共同遵循一条简洁定律：物质自发从高浓度/高温处向低浓度/低温处净迁移，扩散通量 $\mathbf{J}_{\mathrm{diff}}$ 与梯度方向**相反**且成正比：
$$\mathbf{J}_{\mathrm{diff}}(\mathbf{x}, t) \;=\; -D\,\nabla u(\mathbf{x}, t) \qquad (D > 0 \text{ 为扩散系数 / 热扩散率})$$
将 $\mathbf{J}_{\mathrm{diff}}$ 代入刚才严证的守恒律 $\partial_t u + \nabla\cdot\mathbf{J}_{\mathrm{diff}} = 0$，立得**$n$ 维热传导 / 扩散方程（Heat / Diffusion Equation）**：
$$\partial_t u(\mathbf{x}, t) \;=\; D\,\Delta u(\mathbf{x}, t) \;=\; D\sum_{i=1}^{n}\frac{\partial^2 u}{\partial x_i^2} \tag{26.15}$$
> 💡 **自然延伸：对流-扩散方程（Advection-Diffusion Equation）**
> 当物质既受宏观速度场 $\mathbf{v}$ 搬运（对流通量 $\rho\mathbf{v}$），又同时发生微观扩散（扩散通量 $-D\nabla\rho$）时，总通量为 $\mathbf{J} = \rho\mathbf{v} - D\nabla\rho$。代入守恒律 $\partial_t\rho + \nabla\cdot\mathbf{J} = 0$ 即得：
> $$\partial_t \rho + \nabla\cdot(\rho\mathbf{v}) \;=\; D\,\Delta\rho$$
> 请记住这张优美的面孔——到了第 9 卷第 42 章研究随机微分方程时，它将以 **Fokker-Planck 前向方程**的身份隆重回归！

---

#### 零跳步从头推导高斯热核基本解（自相似缩放 + Boltzmann 约化）

在还没有学第 6 卷傅里叶变换之前，我们怎样凭纯微积分硬功，从零“发明”出全实轴热方程 $\partial_t u = D\,\partial_{xx} u$ 的基本解？秘诀在于挖掘方程隐藏的**标度对称性（Scaling Symmetry）**！

**【完整无跳步推导】**
1. **寻找抛物缩放对称性**：设 $u(x, t)$ 是 $\partial_t u = D\partial_{xx} u$ 的任意解，尝试对空间按 $\lambda > 0$ 缩放、时间按 $\lambda^\beta$ 缩放、振幅按 $\lambda^\alpha$ 缩放，定义 $u_\lambda(x, t) := \lambda^\alpha u(\lambda x,\, \lambda^\beta t)$。用链式法则求偏导：
   $$\partial_t u_\lambda \;=\; \lambda^{\alpha + \beta}\,u_t(\lambda x, \lambda^\beta t), \qquad D\,\partial_{xx} u_\lambda \;=\; D\,\lambda^{\alpha + 2}\,u_{xx}(\lambda x, \lambda^\beta t)$$
   要使 $u_\lambda$ 仍是原热方程的解，两边的 $\lambda$ 幂次必须完全匹配：$\alpha + \beta = \alpha + 2 \implies \mathbf{\beta = 2}$！（这揭示了扩散过程最核心的**抛物时空标度律**：空间距离 $x$ 放大 $\lambda$ 倍，所需扩散时间 $t$ 必须放大 $\lambda^2$ 倍，即**扩散特征尺度 $x \sim \sqrt{t}$**！）
2. **用质量守恒锁定 $\alpha$**：我们希望基本解代表“在 $t=0$ 时刻把总量为 $1$ 的单位热量集中在原点 $x=0$ 后散开的结果”，因此对任意 $t > 0$ 总积分必须恒为 $1$：
   $$1 \;=\; \int_{-\infty}^\infty u_\lambda(x, t)\,dx \;=\; \int_{-\infty}^\infty \lambda^\alpha u(\lambda x, \lambda^2 t)\,dx \xlongequal{y = \lambda x} \lambda^{\alpha - 1}\int_{-\infty}^\infty u(y, \lambda^2 t)\,dy \;=\; \lambda^{\alpha - 1}$$
   为使上式对一切 $\lambda > 0$ 成立，必须唯一锁定 **$\alpha = 1$**！
3. **构造自相似解（Boltzmann 约化）**：要求解本身在缩放变换下保持不变（$u_\lambda(x, t) = u(x, t)$），即 $\lambda u(\lambda x, \lambda^2 t) = u(x, t)$。取 $\lambda = \dfrac{1}{\sqrt{4Dt}}$（因子 $4D$ 只为让后面 ODE 系数极度整洁！），立得自相似形式：
   $$u(x, t) \;=\; \frac{1}{\sqrt{4Dt}}\,f(\xi), \qquad \text{其中自相似变量 } \xi \;:=\; \frac{x}{\sqrt{4Dt}} \tag{26.16}$$
4. **零跳步将 PDE 化为 ODE**：先算 $\xi$ 的偏导数：
   $$\partial_x \xi \;=\; \frac{1}{\sqrt{4Dt}}, \qquad \partial_t \xi \;=\; x\cdot\left(-\frac{1}{2}\right)(4Dt)^{-3/2}(4D) \;=\; -\frac{\xi}{2t}$$
   再由乘积法则与链式法则计算 $\partial_t u$ 与 $\partial_{xx} u$：
   $$\partial_t u \;=\; -\frac{1}{2t}\cdot\frac{1}{\sqrt{4Dt}}f(\xi) + \frac{1}{\sqrt{4Dt}}f'(\xi)\left(-\frac{\xi}{2t}\right) \;=\; -\frac{1}{2t\sqrt{4Dt}}\Big(f(\xi) + \xi f'(\xi)\Big)$$
   $$\partial_x u \;=\; \frac{1}{4Dt}f'(\xi) \;\implies\; D\,\partial_{xx} u \;=\; \frac{D}{(4Dt)^{3/2}}f''(\xi) \;=\; \frac{1}{4t\sqrt{4Dt}}f''(\xi)$$
   令 $\partial_t u = D\,\partial_{xx} u$，两边同乘 $4t\sqrt{4Dt}$ 并移项，PDE 奇迹般坍缩为一条二阶常微分方程：
   $$f''(\xi) + 2\xi f'(\xi) + 2f(\xi) \;=\; 0$$
5. **全微分一眼积分 + 归一化**：注意到 $2\xi f'(\xi) + 2f(\xi) = \frac{d}{d\xi}\big(2\xi f(\xi)\big)$！方程立刻改写成全导数：
   $$\frac{d}{d\xi}\Big(f'(\xi) + 2\xi f(\xi)\Big) \;=\; 0 \;\implies\; f'(\xi) + 2\xi f(\xi) = C_1$$
   要求基本解及其导数在无穷远衰减至零（$\lim_{|\xi|\to\infty} f(\xi) = \lim_{|\xi|\to\infty} f'(\xi) = 0$，且更快于 $|\xi|^{-1}$），故唯一确定常数 $C_1 = 0$！于是：
   $$f'(\xi) = -2\xi f(\xi) \;\implies\; \frac{f'(\xi)}{f(\xi)} = -2\xi \;\implies\; f(\xi) = C_2\,e^{-\xi^2}$$
   最后利用总质量 $= 1$ 条件与第 09/21 章高斯积分 $\int_{-\infty}^\infty e^{-\xi^2}\,d\xi = \sqrt{\pi}$：
   $$1 \;=\; \int_{-\infty}^\infty \frac{C_2}{\sqrt{4Dt}}e^{-x^2/(4Dt)}\,dx \xlongequal{\xi = x/\sqrt{4Dt}} C_2\int_{-\infty}^\infty e^{-\xi^2}\,d\xi \;=\; C_2\sqrt{\pi} \;\implies\; C_2 = \frac{1}{\sqrt{\pi}}$$
   回代式（26.16），**一维高斯热核（1D Heat Kernel / Fundamental Solution）** 隆重诞生！
   $$\Phi_1(x, t) \;=\; \frac{1}{\sqrt{4\pi D t}}\,\exp\!\left(-\frac{x^2}{4Dt}\right), \qquad t > 0 \tag{26.17}$$
6. **一步推广至 $n$ 维高斯热核**：定义坐标乘积函数
   $$\Phi_n(\mathbf{x}, t) \;:=\; \prod_{j=1}^{n}\Phi_1(x_j, t) \;=\; \frac{1}{(4\pi D t)^{n/2}}\,\exp\!\left(-\frac{\|\mathbf{x}\|_2^2}{4Dt}\right), \qquad t > 0 \tag{26.18}$$
   利用多因子乘积求导法则零跳步验证：
   $$\partial_t \Phi_n \;=\; \sum_{k=1}^{n}\big(\partial_t \Phi_1(x_k, t)\big)\prod_{j\neq k}\Phi_1(x_j, t) \;=\; \sum_{k=1}^{n}\big(D\,\partial_{x_k}^2 \Phi_1(x_k, t)\big)\prod_{j\neq k}\Phi_1(x_j, t) \;=\; D\sum_{k=1}^{n}\partial_{x_k}^2\Phi_n \;=\; D\,\Delta\Phi_n$$
   且由 Fubini 定理（Ch 21），$\int_{\mathbb{R}^n}\Phi_n(\mathbf{x}, t)\,d\mathbf{x} = \prod_{j=1}^n\int_{\mathbb{R}}\Phi_1(x_j, t)\,dx_j = 1^n = 1$！仔细看式（26.18）：它分毫不差正是均值为 $\mathbf{0}$、协方差矩阵为 $\boldsymbol{\Sigma}(t) = 2Dt\,\mathbf{I}_n$（每维标准差 $\sigma(t) = \sqrt{2Dt}$）的**$n$ 维各向同性高斯分布密度**！$\blacksquare$

---

#### Cauchy 初值问题卷积解（跨章闭环 Ch 09 Dirac $\delta$ 筛选定理！）

既然 $\Phi_n(\mathbf{x}-\mathbf{y}, t)$ 代表“初始在点 $\mathbf{y}$ 投放单位热量于时刻 $t$ 在点 $\mathbf{x}$ 产生的温度响应”，那么对于一般初始分布 $g(\mathbf{y})$，按**线性叠加原理**把每个点 $\mathbf{y}$ 的初始热量 $g(\mathbf{y})\,d\mathbf{y}$ 产生的热核响应积分叠加起来，就得到全空间热方程的精确解！

**定理 26.3（全空间热方程 Cauchy 问题卷积解与三大本质特征）**
设初始函数 $g \in C_b(\mathbb{R}^n)$（在 $\mathbb{R}^n$ 上连续且有界：$\sup_{\mathbf{x}}|g(\mathbf{x})| \le M < \infty$）。定义 $t > 0$ 时的卷积函数：
$$u(\mathbf{x}, t) \;:=\; \big(\Phi_n(\cdot, t) * g\big)(\mathbf{x}) \;=\; \frac{1}{(4\pi D t)^{n/2}}\int_{\mathbb{R}^n} \exp\!\left(-\frac{\|\mathbf{x} - \mathbf{y}\|_2^2}{4Dt}\right) g(\mathbf{y})\,d\mathbf{y} \tag{26.19}$$
则：
1. **无穷次光滑且严格满足热方程**：$u \in C^\infty(\mathbb{R}^n \times (0, \infty))$，且对一切 $(\mathbf{x}, t)\in\mathbb{R}^n\times(0,\infty)$ 严格满足 $\partial_t u = D\,\Delta u$；
2. **精确回复初值**：对任意 $\mathbf{x}_0 \in \mathbb{R}^n$，有 $\displaystyle\lim_{t\to 0^+} u(\mathbf{x}_0, t) = g(\mathbf{x}_0)$（在分布意义下即 $\Phi_n(\cdot, t) \to \delta(\cdot)$！）。

**【无跳步证明】**
1. **证明 $u \in C^\infty$ 且满足热方程**：任取固定区域 $t \in [t_1, t_2]$（$0 < t_1 < t_2$）与有界球 $\|\mathbf{x}\|_2 \le R$。核函数 $\Phi_n(\mathbf{x}-\mathbf{y}, t)$ 对 $\mathbf{x}, t$ 的任意阶偏导数都形如“关于 $(\mathbf{x}-\mathbf{y})$ 的多项式 $\times\; t^{-m} \exp\!\left(-\frac{\|\mathbf{x}-\mathbf{y}\|_2^2}{4Dt}\right)$”。因为多项式增长被高斯衰减 $\exp(-\|\mathbf{x}-\mathbf{y}\|_2^2/(4Dt_2))$ 碾压，且 $|g(\mathbf{y})|\le M$，故被积函数的任意阶偏导数都被一个与 $(\mathbf{x}, t)$ 无关的绝对可积函数 $C e^{-c\|\mathbf{y}\|_2^2}$ 控制！由第 09 章**含参反常积分 Weierstrass 控制求导法则**，可以任意次把 $\partial_t$ 与 $\partial_{x_i}$ 移入积分号内，立得 $u \in C^\infty$，且：
   $$(\partial_t - D\Delta)u(\mathbf{x}, t) \;=\; \int_{\mathbb{R}^n} \underbrace{\big[(\partial_t - D\Delta_{\mathbf{x}})\Phi_n(\mathbf{x}-\mathbf{y}, t)\big]}_{=\,0}\,g(\mathbf{y})\,d\mathbf{y} \;=\; 0$$
2. **证明初值收敛（正式调用 Ch 09 恒等逼近筛选定理！）**：固定 $\mathbf{x}_0 \in \mathbb{R}^n$，任给 $\varepsilon > 0$。因 $g$ 在 $\mathbf{x}_0$ 处连续，存在 $\delta > 0$ 使得当 $\|\mathbf{z}\|_2 < \delta$ 时 $|g(\mathbf{x}_0 - \mathbf{z}) - g(\mathbf{x}_0)| < \frac{\varepsilon}{2}$。
   利用 $\int_{\mathbb{R}^n}\Phi_n(\mathbf{z}, t)\,d\mathbf{z} = 1$ 及变量代换 $\mathbf{z} = \mathbf{x}_0 - \mathbf{y}$，把差值拆分到球内 $\|\mathbf{z}\|_2 < \delta$ 与球外 $\|\mathbf{z}\|_2 \ge \delta$：
   $$\begin{aligned}
   \big|u(\mathbf{x}_0, t) - g(\mathbf{x}_0)\big| &= \left|\int_{\mathbb{R}^n} \Phi_n(\mathbf{z}, t)\big[g(\mathbf{x}_0 - \mathbf{z}) - g(\mathbf{x}_0)\big]\,d\mathbf{z}\right| \\
   &\le \int_{\|\mathbf{z}\|_2 < \delta}\Phi_n(\mathbf{z}, t)\,\frac{\varepsilon}{2}\,d\mathbf{z} \;+\; \int_{\|\mathbf{z}\|_2 \ge \delta}\Phi_n(\mathbf{z}, t)\cdot 2M\,d\mathbf{z} \\
   &\le \frac{\varepsilon}{2}\cdot 1 \;+\; 2M\int_{\|\mathbf{w}\|_2 \ge \delta/\sqrt{4Dt}} \pi^{-n/2}e^{-\|\mathbf{w}\|_2^2}\,d\mathbf{w}
   \end{aligned}$$
   最后一步做了缩放代换 $\mathbf{w} = \mathbf{z}/\sqrt{4Dt}$。当 $t \to 0^+$ 时，积分下限半径 $\frac{\delta}{\sqrt{4Dt}} \to +\infty$，由于高斯函数 $\pi^{-n/2}e^{-\|\mathbf{w}\|_2^2}$ 在 $\mathbb{R}^n$ 上绝对可积，其球外尾部积分必趋于 $0$！故存在 $t_0 > 0$ 使当 $0 < t < t_0$ 时第二项 $< \frac{\varepsilon}{2}$，总误差 $< \varepsilon$！证毕！$\blacksquare$

> 💡 **定理 26.3 揭示的热方程三大惊人数学特征**
> 1. **瞬间无穷次光滑化（Instantaneous Smoothing）**：上述证明步骤 1 **甚至不需要 $g$ 连续**——只要 $g$ 有界可积（比如带尖角的折线或阶跃间断方波！），任意 $t > 0$ 瞬间 $u(\cdot, t) \in C^\infty$！热核卷积就像一台终极磨皮机，瞬间抚平一切奇点。
> 2. **无限传播速度（Infinite Speed of Propagation）**：若 $g \ge 0$ 且只在 $[0, 1]$ 上严格为正（其余处处为 $0$），因为高斯热核 $\Phi_n(\mathbf{x}-\mathbf{y}, t) > 0$ 在全空间处处严格大于零，哪怕在 $t = 10^{-100}$ 秒、距离 $10^{100}$ 光年远处，依然有 $u(\mathbf{x}, t) > 0$！（虽然数值微小到 $e^{-10^{300}}$，但数学上严格非零！）
> 3. **最大/最小值自然夹逼**：因为 $\Phi_n > 0$ 且总积分为 $1$，$u(\mathbf{x}, t)$ 恰是 $g$ 的加权平均，立即保证 $\inf g \le u(\mathbf{x}, t) \le \sup g$！

---

#### 有界区域热方程的 $L^2$ 能量耗散唯一性与弱极值原理

在有界光滑区域 $\Omega \subset \mathbb{R}^n$（如一块金属板或一根金属杆）上，我们需要加上边界条件（例如固定边界温度的 **Dirichlet 边界条件** $u|_{\partial\Omega} = h$，或绝热无流出的 **Neumann 边界条件** $\frac{\partial u}{\partial\mathbf{n}}|_{\partial\Omega} = 0$）。如何不用求出具体解，就铁板钉钉证明解是唯一的？

**定理 26.4（$L^2$ 能量耗散与边值问题唯一性——直接调用 Ch 22 Green 第一恒等式！）**
设 $\Omega \subset \mathbb{R}^n$ 为有界光滑区域，$T > 0$。考察有界区域热方程初边值问题（带给定初值 $g$、源项 $f$ 与 Dirichlet 边值 $h$）：
$$\partial_t u - D\,\Delta u = f \text{ in } \Omega\times(0,T], \qquad u(\mathbf{x}, 0) = g(\mathbf{x}), \qquad u|_{\partial\Omega\times[0,T]} = h$$
则该问题在 $C^{2,1}(\overline{\Omega}\times[0,T])$（空间 $C^2$、时间 $C^1$）中**至多存在一个解**！

**【3 行无跳步能量法证明】**
反设 $u_1, u_2$ 均为解，令差函数 $w := u_1 - u_2$。由线性性，$w$ 满足完全**齐次**的初边值问题：
$$\partial_t w = D\,\Delta w \text{ in } \Omega\times(0,T], \qquad w(\mathbf{x}, 0) \equiv 0, \qquad w|_{\partial\Omega\times[0,T]} \equiv 0$$
定义差函数的 **$L^2$ 能量泛函** $E(t) := \dfrac{1}{2}\displaystyle\int_\Omega w(\mathbf{x}, t)^2\,d\mathbf{x} \ge 0$。对 $t$ 求导（Leibniz 法则）并直接调用第 22 章 **Green 第一恒等式** $\int_\Omega w\,\Delta w\,d\mathbf{x} = \oint_{\partial\Omega} w\frac{\partial w}{\partial\mathbf{n}}\,dS - \int_\Omega \|\nabla w\|_2^2\,d\mathbf{x}$：
$$E'(t) \;=\; \int_\Omega w\,\partial_t w\,d\mathbf{x} \;=\; D\int_\Omega w\,\Delta w\,d\mathbf{x} \;=\; D\underbrace{\oint_{\partial\Omega} w\,\frac{\partial w}{\partial\mathbf{n}}\,dS}_{=\,0\ (\text{因 } w|_{\partial\Omega}=0)} \;-\; D\int_\Omega \|\nabla w\|_2^2\,d\mathbf{x} \;=\; -D\int_\Omega \|\nabla w\|_2^2\,d\mathbf{x} \;\le\; 0 \tag{26.20}$$
注意！对于齐次 Neumann 边值 $\frac{\partial w}{\partial\mathbf{n}}|_{\partial\Omega}=0$，边界积分项同样精确为零！
因此 $E(t)$ 在 $[0, T]$ 上单调不增，结合非负性与初值 $E(0) = 0$ 得：
$$0 \;\le\; E(t) \;\le\; E(0) \;=\; 0 \quad \implies \quad E(t) \equiv 0 \quad (\forall\,t\in[0,T])$$
因为 $w(\cdot, t)^2 \ge 0$ 连续且积分为零，必有 $w(\mathbf{x}, t) \equiv 0$，即 $u_1 \equiv u_2$！$\blacksquare$

---

**定理 26.5（热方程弱极值原理 Weak Maximum Principle）**
设 $\Omega\subset\mathbb{R}^n$ 有界开集，记时空圆柱 $\Omega_T := \Omega\times(0, T]$，记其**抛物边界（Parabolic Boundary）**为底面与侧面之和（注意**不含顶盖** $\Omega\times\{T\}$！）：
$$\Gamma_T \;:=\; \big(\overline{\Omega}\times\{0\}\big) \;\cup\; \big(\partial\Omega\times[0, T]\big)$$
若 $u \in C^{2,1}(\Omega_T) \cap C(\overline{\Omega}_T)$ 满足热方程 $\partial_t u - D\Delta u = 0$，则 $u$ 在整个闭圆柱 $\overline{\Omega}_T$ 上的全局最大值与最小值**必定在抛物边界 $\Gamma_T$ 上取到**：
$$\max_{\overline{\Omega}_T} u \;=\; \max_{\Gamma_T} u, \qquad \min_{\overline{\Omega}_T} u \;=\; \min_{\Gamma_T} u \tag{26.21}$$

**【无跳步反证法证明（精妙的 $-\varepsilon t$ 微扰技巧！）】**
只需证明最大值命题（对 $-u$ 套用最大值即得最小值！）。
任取 $\varepsilon > 0$，构造辅助函数 $v_\varepsilon(\mathbf{x}, t) := u(\mathbf{x}, t) - \varepsilon t$。它在 $\Omega_T$ 上严格满足**严格次热不等式**：
$$\partial_t v_\varepsilon - D\,\Delta v_\varepsilon \;=\; (\partial_t u - D\,\Delta u) - \varepsilon \;=\; -\varepsilon \;<\; 0 \tag{26.22}$$
因为 $\overline{\Omega}_T$ 是有界闭集（紧集，Ch 19），连续函数 $v_\varepsilon$ 必在某点 $(\mathbf{x}^*, t^*) \in \overline{\Omega}_T$ 处取到全局最大值。我们断言 $(\mathbf{x}^*, t^*) \in \Gamma_T$！
- **反证**：假设 $(\mathbf{x}^*, t^*) \in \Omega_T = \Omega\times(0, T]$（即空间在开集内部 $\mathbf{x}^* \in \Omega$，时间 $0 < t^* \le T$）：
  1. 对空间变量 $\mathbf{x} \in \Omega$，$\mathbf{x}^*$ 是内点局部极大点，由第 20 章二阶必要条件，海森矩阵 $\mathbf{H}_{v_\varepsilon}(\mathbf{x}^*, t^*)$ 半负定，故其迹 $\Delta v_\varepsilon(\mathbf{x}^*, t^*) = \mathrm{tr}(\mathbf{H}_{v_\varepsilon}) \le 0$；
  2. 对时间变量 $t \in (0, T]$：若 $0 < t^* < T$ 为内点，一阶必要条件给 $\partial_t v_\varepsilon(\mathbf{x}^*, t^*) = 0$；若恰好落在顶盖 $t^* = T$（左邻域最大！），则左导数必满足 $\partial_t v_\varepsilon(\mathbf{x}^*, T) = \lim_{h\to 0^+}\frac{v_\varepsilon(\mathbf{x}^*, T) - v_\varepsilon(\mathbf{x}^*, T-h)}{h} \ge 0$！综合两种情形，必有 $\partial_t v_\varepsilon(\mathbf{x}^*, t^*) \ge 0$！
  3. 由此推得 $\partial_t v_\varepsilon(\mathbf{x}^*, t^*) - D\,\Delta v_\varepsilon(\mathbf{x}^*, t^*) \ge 0 - D\cdot 0 = 0$，与式（26.22）的 $-\varepsilon < 0$ **直接矛盾**！
- **收尾取极限 $\varepsilon \to 0^+$**：因此 $v_\varepsilon$ 的最大值必在 $\Gamma_T$ 上取到！对一切 $(\mathbf{x}, t) \in \overline{\Omega}_T$ 有：
  $$u(\mathbf{x}, t) - \varepsilon T \;\le\; u(\mathbf{x}, t) - \varepsilon t \;=\; v_\varepsilon(\mathbf{x}, t) \;\le\; \max_{\Gamma_T} v_\varepsilon \;\le\; \max_{\Gamma_T} u$$
  两边令 $\varepsilon \to 0^+$，立得 $u(\mathbf{x}, t) \le \max_{\Gamma_T} u$，即 $\max_{\overline{\Omega}_T} u = \max_{\Gamma_T} u$！$\blacksquare$

> ⚠️ **定理条件敏感度：为什么全空间热方程必须限制无穷远处增长率？**
> 定理 26.4 与 26.5 都用到了区域 $\Omega$ 的**有界性**（紧性）。如果把区域换成无界全实轴 $\mathbb{R}$ 且不加任何无穷远增长限制，俄国数学家 A. N. Tychonoff 在 1935 年构造出了一个骇人听闻的反例：存在**非零光滑解** $u(x, t) \not\equiv 0$ 满足 $\partial_t u = \partial_{xx} u$ 且初始时刻处处为零 $u(x, 0) \equiv 0$！（原理是该病态解在 $|x|\to\infty$ 时增长超过 $e^{c x^2}$，把无穷远处的“无穷大热能”借热方程的无限传播速度在瞬间灌进原点！）因此，全空间热方程的唯一性定理**必须附加增长条件**（如 $|u(\mathbf{x}, t)| \le C e^{a\|\mathbf{x}\|_2^2}$），读论文时看到这个指数增长条件，你一眼就知道它是在防堵 Tychonoff 幽灵解！

---

### 4.5 有限区间上的分离变量法（直通第 6 卷傅里叶级数！）

现在考察一根长度为 $L > 0$ 的细长均匀金属杆 $x \in [0, L]$，两端浸在冰水混合物中恒温为零度（齐次 Dirichlet 边界条件），初始温度分布为 $g(x)$：
$$\begin{cases}
\partial_t u(x, t) \;=\; D\,\partial_{xx} u(x, t), & 0 < x < L,\; t > 0 \\
u(0, t) = 0, \quad u(L, t) = 0, & t \ge 0 \\
u(x, 0) = g(x), & 0 \le x \le L
\end{cases} \tag{26.23}$$
因为有了有限边界，热核不再能直接自由向无穷远扩散。1807 年，约瑟夫·傅里叶（Joseph Fourier）为了解这道方程，发明了彻底改变整个数学史的**分离变量法（Separation of Variables）**与**傅里叶级数**！

**【四步零跳步完整求解】**
- **步骤 1（尝试寻找非零可分离“积木解” $u(x, t) = X(x)T(t)$）**：
  先暂且抛开初值 $g(x)$，只寻找同时满足 PDE 和齐次边界条件 $X(0)=X(L)=0$ 的非零变量分离解。将 $u(x, t) = X(x)T(t)$ 代入 $\partial_t u = D\,\partial_{xx} u$，得 $X(x)T'(t) = D\,X''(x)T(t)$。在非零点处两边同除以 $D\,X(x)T(t)$：
  $$\frac{T'(t)}{D\,T(t)} \;=\; \frac{X''(x)}{X(x)} \tag{26.24}$$
  **关键逻辑**：左端只是时间 $t$ 的函数（对任意固定 $t$，无论 $x$ 怎么变左端不动），右端只是空间 $x$ 的函数（无论 $t$ 怎么变右端不动）。一个只依赖 $t$ 的函数恒等于一个只依赖 $x$ 的函数，**唯一的可能就是二者共同等于同一个绝对常数**！为方便记该分离常数为 $-\lambda$（$\lambda \in \mathbb{R}$），瞬间拆出两条完全解耦的 ODE：
  $$X''(x) + \lambda X(x) = 0,\quad X(0)=X(L)=0 \qquad\text{与}\qquad T'(t) + D\lambda\,T(t) = 0$$
- **步骤 2（逐案求解空间特征值问题，零跳步排除 $\lambda < 0$ 与 $\lambda = 0$！）**：
  这是二阶常系数线性 ODE（Ch 24），按 $\lambda$ 的符号分三种情况彻底排查：
  1. **情形 $\lambda < 0$**：令 $\lambda = -\mu^2$（$\mu > 0$），特征根为 $\pm\mu$，通解 $X(x) = c_1 e^{\mu x} + c_2 e^{-\mu x}$。
     - 代入 $X(0) = 0 \implies c_1 + c_2 = 0 \implies c_2 = -c_1$；
     - 代入 $X(L) = 0 \implies c_1(e^{\mu L} - e^{-\mu L}) = 2c_1\sinh(\mu L) = 0$。因 $\mu L > 0$ 故 $\sinh(\mu L) > 0$，必有 $c_1 = c_2 = 0$，只得平凡零解，舍去！
  2. **情形 $\lambda = 0$**：$X''(x) = 0 \implies X(x) = c_1 x + c_2$。
     - 代入 $X(0) = 0 \implies c_2 = 0$；
     - 代入 $X(L) = 0 \implies c_1 L = 0 \implies c_1 = 0$，同样只得平凡零解，舍去！
  3. **情形 $\lambda > 0$**：令 $\lambda = \omega^2$（$\omega > 0$），特征根为 $\pm i\omega$，通解 $X(x) = c_1\cos(\omega x) + c_2\sin(\omega x)$。
     - 代入 $X(0) = 0 \implies c_1\cdot 1 + c_2\cdot 0 = 0 \implies c_1 = 0$；
     - 代入 $X(L) = 0 \implies c_2\sin(\omega L) = 0$。为获得非零解必须要求 $c_2 \neq 0$，从而强迫 $\sin(\omega L) = 0$，即 $\omega L = n\pi$（$n \in \mathbb{N}_+$，因 $\omega > 0$）。
  于是算子 $-\frac{d^2}{dx^2}$ 在齐次 Dirichlet 边界下的全部**离散特征值（Eigenvalues）**与**特征函数（Eigenfunctions）**被唯一锁定：
  $$\lambda_n \;=\; \left(\frac{n\pi}{L}\right)^2, \qquad X_n(x) \;=\; \sin\!\left(\frac{n\pi x}{L}\right), \qquad n = 1, 2, 3, \dots \tag{26.25}$$
- **步骤 3（求解时间模态与线性叠加）**：
  对每一个 $n \ge 1$，对应的时间一阶 ODE 为 $T_n'(t) = -D\left(\frac{n\pi}{L}\right)^2 T_n(t)$，解为 $T_n(t) = b_n\exp\!\left(-D\frac{n^2\pi^2}{L^2}t\right)$。由于热方程和齐次边界条件皆为线性，任意有限或收敛无穷线性叠加仍满足方程与边值：
  $$u(x, t) \;=\; \sum_{n=1}^{\infty} b_n\,\exp\!\left(-D\frac{n^2\pi^2}{L^2}t\right)\sin\!\left(\frac{n\pi x}{L}\right) \tag{26.26}$$
- **步骤 4（用 $L^2[0, L]$ 正交投影精准解锁系数 $b_n$！）**：
  令 $t = 0$，需要用这组正弦“积木”拼出初值 $g(x) = \sum_{n=1}^{\infty} b_n\sin\!\left(\frac{n\pi x}{L}\right)$。
  让我们**先零跳步验证这组正弦函数在 $L^2[0, L]$ 内积下两两严格正交**！对任意正整数 $m, n \ge 1$，应用三角积化和差公式 $\sin\alpha\sin\beta = \frac{1}{2}[\cos(\alpha-\beta) - \cos(\alpha+\beta)]$：
  - 当 $m \neq n$ 时：
    $$\int_0^L \sin\!\left(\frac{m\pi x}{L}\right)\sin\!\left(\frac{n\pi x}{L}\right)dx \;=\; \frac{1}{2}\left[\frac{L}{(m-n)\pi}\sin\!\left(\frac{(m-n)\pi x}{L}\right) - \frac{L}{(m+n)\pi}\sin\!\left(\frac{(m+n)\pi x}{L}\right)\right]_0^L \;=\; 0$$
  - 当 $m = n$ 时（利用半角公式 $\sin^2\theta = \frac{1-\cos 2\theta}{2}$）：
    $$\int_0^L \sin^2\!\left(\frac{n\pi x}{L}\right)dx \;=\; \int_0^L \frac{1 - \cos(2n\pi x/L)}{2}\,dx \;=\; \frac{L}{2} - \left[\frac{L}{4n\pi}\sin\!\left(\frac{2n\pi x}{L}\right)\right]_0^L \;=\; \frac{L}{2}$$
  总结为标准正交关系 $\langle X_m, X_n \rangle_{L^2[0,L]} = \frac{L}{2}\delta_{mn}$！
  现在模仿第 14 章求正交基坐标的方法，将 $g(x) = \sum_{n=1}^\infty b_n X_n(x)$ 两边同时与 $X_m(x)$ 做内积（逐项积分，交叉项全归零，只剩 $n=m$ 一项）：
  $$\int_0^L g(x)\sin\!\left(\frac{m\pi x}{L}\right)dx \;=\; b_m\cdot\frac{L}{2} \;\implies\; b_n \;=\; \frac{2}{L}\int_0^L g(x)\sin\!\left(\frac{n\pi x}{L}\right)dx \tag{26.27}$$
  **式（26.26）与（26.27）共同给出了有限杆热传导的完整解析解！**

> 💡 **为什么热方程瞬间抹平高频？看一眼指数因子 $e^{-D(n\pi/L)^2 t}$！**
> 模态 $n$ 越高，波形空间震荡越密（高频锯齿），其衰减速率却是按 **$n^2$ 平方级暴增**的：
> - 基频 $n=1$ 衰减因子为 $e^{-D(\pi/L)^2 t}$；
> - 第 $10$ 阶谐波 $n=10$ 的衰减因子是 $e^{-100 D(\pi/L)^2 t}$——衰减速度快了整整 **$100$ 倍**！
> - 而且对任意 $t > 0$，由于 $e^{-c n^2 t}$ 衰减得比任意多项式 $n^k$ 都快，级数（26.26）可以**逐项求导任意多次并一致收敛**，从另一个角度完美印证了热方程的 **$t>0$ 瞬间 $C^\infty$ 光滑化**！
> - 这组正弦展开式（26.27）正是下一章（**第 27 章傅里叶级数**）的正弦傅里叶系数——第 5 卷与第 6 卷在此无缝握手！

---

## 5. 经典手算例题精讲（Worked Examples）

### 例题 26.1（收缩流中“纯输运方程” vs “连续性方程”正面大对决）
设一维速度场为向原点线性汇聚的收缩流 $v(x, t) = -\alpha x$（$\alpha > 0$ 为常数），初始时刻 $t=0$ 给定标准高斯分布 $g(x) = \dfrac{1}{\sqrt{2\pi}}e^{-x^2/2}$。
1. 分别用特征线法求**纯输运方程** $\partial_t u + v\,\partial_x u = 0$ 与**连续性方程** $\partial_t\rho + \partial_x(\rho v) = 0$ 在同一初值 $u(x,0)=\rho(x,0)=g(x)$ 下的精确解析解；
2. 分别计算两个解在任意时刻 $t \ge 0$ 的总积分 $\int_{-\infty}^\infty u(x,t)\,dx$ 与 $\int_{-\infty}^\infty \rho(x,t)\,dx$，并解释几何意义。

**【完整手算解答】**
1. **先求共同的特征线与流映射 $\Phi_t$**：解特征 ODE $\dot{X}(t) = -\alpha X(t),\; X(0) = x_0$，立得：
   $$X(t) = \Phi_t(x_0) = x_0\,e^{-\alpha t} \;\iff\; x_0 = \Phi_t^{-1}(x) = x\,e^{+\alpha t}$$
   - **纯输运方程解 $u(x, t)$**：直接套用式（26.6），标量沿特征线不变，故：
     $$u(x, t) \;=\; g\big(\Phi_t^{-1}(x)\big) \;=\; g(x e^{\alpha t}) \;=\; \frac{1}{\sqrt{2\pi}}\exp\!\left(-\frac{x^2 e^{2\alpha t}}{2}\right)$$
   - **连续性方程解 $\rho(x, t)$**：先算速度场散度 $\nabla\cdot v = \partial_x(-\alpha x) = -\alpha$（常数！）。套用式（26.13），沿特征线：
     $$\rho(X(t), t) \;=\; \rho_0(x_0)\exp\!\left(-\int_0^t (-\alpha)\,ds\right) \;=\; e^{+\alpha t}\,g(x_0)$$
     回代 $x_0 = x e^{\alpha t}$，立得精确解：
     $$\rho(x, t) \;=\; \frac{e^{\alpha t}}{\sqrt{2\pi}}\exp\!\left(-\frac{x^2 e^{2\alpha t}}{2}\right) \;=\; \frac{1}{\sqrt{2\pi}\,\sigma(t)}\exp\!\left(-\frac{x^2}{2\sigma(t)^2}\right), \qquad \sigma(t) := e^{-\alpha t}$$
2. **总质量积分对比**（做换元 $y = x e^{\alpha t},\; dx = e^{-\alpha t}\,dy$）：
   - 纯输运总积分：$\displaystyle\int_{-\infty}^\infty u(x, t)\,dx = e^{-\alpha t}\int_{-\infty}^\infty \frac{1}{\sqrt{2\pi}}e^{-y^2/2}\,dy = \mathbf{e^{-\alpha t}} \to 0$！总质量指数级凭空蒸发，因为波峰高度始终卡在 $\frac{1}{\sqrt{2\pi}}$ 不变，宽度却被压缩成了 $e^{-\alpha t}$！
   - 连续性总积分：$\displaystyle\int_{-\infty}^\infty \rho(x, t)\,dx = e^{\alpha t}\cdot e^{-\alpha t}\cdot 1 \equiv \mathbf{1}$！随着收缩流把空间宽度压窄为 $e^{-\alpha t}$，修正因子 $e^{+\alpha t}$ 精准把峰值按同一倍率抬高，当 $t\to+\infty$ 时 $\rho(\cdot, t)$ 保持面积恒为 $1$ 并坍缩成原点处的 **Dirac $\delta(x)$**！$\blacksquare$

---

### 例题 26.2（全实轴阶跃初值的热扩散闭式解——跨章联动 Ch 09 误差函数 $\mathrm{erf}$！）
一根无限长均匀细杆，初始时刻右半段温度恒为 $1$、左半段恒为 $0$，即初值 $u(x, 0) = g(x) = \mathbf{1}_{x > 0}$（在 $x=0$ 处存在跳跃间断！）。求 $t > 0$ 时热方程 $\partial_t u = D\,\partial_{xx} u$ 的精确闭式解，并验证 $t \to 0^+$ 时的逐点极限。

**【完整手算解答】**
1. **代入 1D 高斯热核卷积公式（26.19）**：因为 $g(y) = 1$（$y > 0$）而 $g(y) = 0$（$y \le 0$），积分下限直接截断为 $0$：
   $$u(x, t) \;=\; \frac{1}{\sqrt{4\pi D t}}\int_0^{+\infty}\exp\!\left(-\frac{(x - y)^2}{4Dt}\right)dy$$
2. **变量代换化为标准高斯误差函数**：令 $\eta := \dfrac{y - x}{\sqrt{4Dt}}$，则 $y = x + \sqrt{4Dt}\,\eta$，$dy = \sqrt{4Dt}\,d\eta$。当 $y = 0$ 时下限 $\eta = -\dfrac{x}{\sqrt{4Dt}}$；当 $y \to +\infty$ 时上限 $\eta \to +\infty$。代入约去 $\sqrt{4Dt}$：
   $$u(x, t) \;=\; \frac{1}{\sqrt{\pi}}\int_{-x/\sqrt{4Dt}}^{+\infty} e^{-\eta^2}\,d\eta$$
   将积分从 $0$ 拆成两段，利用偶函数对称性与第 09 章 $\mathrm{erf}(z) := \frac{2}{\sqrt{\pi}}\int_0^z e^{-\eta^2}\,d\eta$（及 $\frac{1}{\sqrt{\pi}}\int_0^\infty e^{-\eta^2}\,d\eta = \frac{1}{2}$）：
   $$u(x, t) \;=\; \frac{1}{\sqrt{\pi}}\int_{-x/\sqrt{4Dt}}^{0} e^{-\eta^2}\,d\eta + \frac{1}{\sqrt{\pi}}\int_{0}^{+\infty} e^{-\eta^2}\,d\eta \;=\; \frac{1}{2}\,\mathrm{erf}\!\left(\frac{x}{\sqrt{4Dt}}\right) + \frac{1}{2} \;=\; \frac{1}{2}\left[1 + \mathrm{erf}\!\left(\frac{x}{\sqrt{4Dt}}\right)\right]$$
3. **验证 $t > 0$ 光滑性与 $t \to 0^+$ 极限**：
   - 对任意 $t > 0$，$\mathrm{erf}$ 是整函数（$C^\infty$），因此原来的跳跃断崖在 $t = 0^+$ 瞬间变成处处平滑的 S 形曲线！
   - 当 $t \to 0^+$ 时：若 $x > 0$，宗量 $\frac{x}{\sqrt{4Dt}} \to +\infty \implies \mathrm{erf} \to +1 \implies u \to 1$；若 $x < 0$，宗量 $\to -\infty \implies \mathrm{erf} \to -1 \implies u \to 0$；若恰好在间断点 $x = 0$，对一切 $t > 0$ 恒有 $u(0, t) = \frac{1}{2}[1 + \mathrm{erf}(0)] \equiv \mathbf{\frac{1}{2}}$（正好取左右极限的算术平均！）。$\blacksquare$

---

### 例题 26.3（有限杆 $[0, \pi]$ 恒温初值的分离变量解、能量耗散与巴塞尔奇倒数和）
求解长度为 $L = \pi$ 的齐次 Dirichlet 热方程初边值问题：
$$\partial_t u = D\,\partial_{xx} u \quad (0 < x < \pi,\; t > 0), \qquad u(0,t)=u(\pi,t)=0, \qquad u(x,0) = 1 \quad (0 < x < \pi)$$
1. 用分离变量法写出完整解析级数解；
2. 利用正交性计算 $L^2$ 能量 $E(t) = \frac{1}{2}\int_0^\pi u(x, t)^2\,dx$，直接求导验证定理 26.4 的能量耗散等式 $E'(t) = -D\int_0^\pi u_x(x, t)^2\,dx$，并在 $t \to 0^+$ 处顺手读出奇数平方倒数和 $\sum_{k=0}^\infty \frac{1}{(2k+1)^2} = \frac{\pi^2}{8}$！

**【完整手算解答】**
1. **计算正弦投影系数 $b_n$**：套用式（26.27）（此时 $L = \pi,\; g(x) = 1$）：
   $$b_n \;=\; \frac{2}{\pi}\int_0^\pi 1\cdot\sin(nx)\,dx \;=\; \frac{2}{\pi}\left[-\frac{\cos(nx)}{n}\right]_0^\pi \;=\; \frac{2}{n\pi}\big(1 - (-1)^n\big) \;=\; \begin{cases} \dfrac{4}{n\pi}, & n \text{ 为奇数 } (n = 2k+1) \\ 0, & n \text{ 为偶数} \end{cases}$$
   （直觉印证：初值 $g(x)=1$ 关于杆中点 $x=\pi/2$ 偶对称，偶数阶 $\sin(2kx)$ 关于中点奇对称，内积必然全为零！）
   代入式（26.26）立得精确级数解：
   $$u(x, t) \;=\; \frac{4}{\pi}\sum_{k=0}^{\infty} \frac{1}{2k+1}\,\exp\!\Big(-D(2k+1)^2 t\Big)\sin\big((2k+1)x\big)$$
2. **$L^2$ 能量耗散验证与奇巴塞尔恒等式**：
   记第 $n$ 阶瞬时振幅 $c_n(t) := b_n e^{-D n^2 t}$。对任意 $t > 0$，级数一致收敛，将 $u(x,t) = \sum c_n(t)\sin(nx)$ 平方并在 $[0, \pi]$ 上积分，利用 $\int_0^\pi \sin(mx)\sin(nx)\,dx = \frac{\pi}{2}\delta_{mn}$ 交叉项全部归零：
   $$E(t) \;=\; \frac{1}{2}\int_0^\pi u(x, t)^2\,dx \;=\; \frac{1}{2}\cdot\frac{\pi}{2}\sum_{n=1}^{\infty} c_n(t)^2 \;=\; \frac{\pi}{4}\sum_{k=0}^{\infty} \frac{16}{(2k+1)^2\pi^2}\,e^{-2D(2k+1)^2 t} \;=\; \frac{4}{\pi}\sum_{k=0}^{\infty} \frac{e^{-2D(2k+1)^2 t}}{(2k+1)^2}$$
   - **直接对 $E(t)$ 求导**：
     $$E'(t) \;=\; \frac{4}{\pi}\sum_{k=0}^{\infty} \frac{-2D(2k+1)^2}{(2k+1)^2}\,e^{-2D(2k+1)^2 t} \;=\; -\frac{8D}{\pi}\sum_{k=0}^{\infty} e^{-2D(2k+1)^2 t}$$
   - **另算耗散率 $-D\int_0^\pi u_x^2\,dx$**：先求导 $u_x(x, t) = \sum_{n=1}^\infty n\,c_n(t)\cos(nx)$，利用余弦正交性 $\int_0^\pi \cos(mx)\cos(nx)\,dx = \frac{\pi}{2}\delta_{mn}$（$m, n \ge 1$）：
     $$-D\int_0^\pi u_x(x, t)^2\,dx \;=\; -D\cdot\frac{\pi}{2}\sum_{k=0}^{\infty} (2k+1)^2\cdot\frac{16}{(2k+1)^2\pi^2}\,e^{-2D(2k+1)^2 t} \;=\; -\frac{8D}{\pi}\sum_{k=0}^{\infty} e^{-2D(2k+1)^2 t}$$
     **与 $E'(t)$ 分毫不差完全相等！**
   - **令 $t \to 0^+$ 的彩蛋**：初始能量直接算为 $E(0) = \frac{1}{2}\int_0^\pi 1^2\,dx = \frac{\pi}{2}$；由 Parseval 等式（将在 Ch 28 严格证明）$E(0^+) = \frac{4}{\pi}\sum_{k=0}^\infty \frac{1}{(2k+1)^2}$，立得著名恒等式：
     $$\frac{4}{\pi}\sum_{k=0}^{\infty}\frac{1}{(2k+1)^2} \;=\; \frac{\pi}{2} \;\implies\; \sum_{k=0}^{\infty}\frac{1}{(2k+1)^2} \;=\; \frac{\pi^2}{8}$$
     （进而由 $S = \sum_{n=1}^\infty\frac{1}{n^2} = \sum_{\text{奇}} + \frac{1}{4}S$ 立得 Euler 巴塞尔名题 $\sum_{n=1}^\infty \frac{1}{n^2} = \frac{4}{3}\cdot\frac{\pi^2}{8} = \frac{\pi^2}{6}$！）$\blacksquare$

---

## 6. Python 可视化与数值/符号验证（Code & Visualization）

我们编写了完整脚本 [`scripts/ch26_pde_transport_and_diffusion.py`](../scripts/ch26_pde_transport_and_diffusion.py)，在 `mathexpert` 环境中实跑并通过 **SymPy** 与 **SciPy / NumPy** 进行了 6 项硬核符号与数值验收（实测 1D/2D 热核、收缩流连续性方程、阶跃 `erf` 解与 Gibbs-Boltzmann 零通量符号残差全为严格 `0`；例题 26.3 能量耗散等式 $E'(t) = -D\int_0^\pi u_x^2\,dx$ 数值误差达机器精度 `2.22e-16`！），并生成了两张高清四联全景图：

![一阶输运、连续性质量守恒与非线性 Burgers 激波破裂全景](../assets/ch26_transport_continuity_and_burgers.png)

> **图 26.1 读图要点**：
> - **(a)** 常速线性输运中，波形沿平行特征线 $x = x_0 + ct$ 刚性平移，既不失真也不消散；
> - **(b)** 例题 26.1 收缩流 $v(x)=-0.6x$ 下，连续性方程（实线）通过 $e^{+\alpha t}$ 因子抬高峰值、把总面积死死锁在 `1.00`，而纯输运方程（虚线）峰值纹丝不动、总质量暴跌至 `0.66` 与 `0.43`；
> - **(c)–(d)** 拟线性 Burgers 方程 $u_t + u u_x = 0$ 中，高波峰追赶低波谷，特征线在 $t_b = \sqrt{e/2} \approx 1.166$ 处首次撞车，波前切线瞬间垂直（$\partial_x u \to -\infty$），超出 $t_b$ 后形式参数曲线翻转成非物理的多值“海浪卷曲”！

![热传导/扩散方程：高斯热核基本解、瞬间光滑化与分离变量谱衰减全景](../assets/ch26_heat_kernel_and_diffusion.png)

> **图 26.2 读图要点**：
> - **(a)** 一维高斯热核 $\Phi_1(x, t)$ 保持面积恒为 $1$，宽度按抛物标度律 $\sigma(t)=\sqrt{2Dt}$ 展宽；时间倒放 $t\to 0^+$ 则收缩成 Dirac $\delta(x)$ 尖峰；
> - **(b)** 例题 26.2 的阶跃断崖 $\mathbf{1}_{x>0}$ 只要经过 $t=0.01$ 瞬间便被抹成处处 $C^\infty$ 光滑的 `erf` 曲线，且一切时刻精准锚定在 $(0, \frac{1}{2})$；
> - **(c)–(d)** 例题 26.3 有限杆 $[0,\pi]$ 热传导时空热图清晰展示阶跃边角迅速圆润降温，右下半对数图直观呈现高频模态按 $-D n^2$ 平方级雪崩衰减（$n=7$ 速率是 $n=1$ 的 $49$ 倍！），且 $L^2$ 能量解析曲线与数值积分校验点分毫不差重合！

### 完整可独立运行的 Python 验证与绘图代码

```python
"""
第 26 章配套脚本：一阶线性输运与特征线、连续性方程质量守恒（收缩流对比）、
拟线性 Burgers 方程特征线相交与激波破裂、一维/高维高斯热核基本解、
阶跃初值瞬间光滑化（erf 闭式）、有限杆分离变量法与高频模态平方级衰减验证。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy import special
import sympy as sp

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
ADVECTION_C = 1.4       # 常速输运速度 c
CONTRACTION_ALPHA = 0.6 # 例题 26.1 收缩流速率 α（v(x) = -α x）
DIFFUSION_D = 0.5       # 扩散系数 D > 0
ROD_LENGTH = np.pi      # 例题 26.3 有限杆长度 L = π
FOURIER_TERMS = 120     # 分离变量级数截断项数（仅奇数项非零）
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """用 SymPy、SciPy 和 NumPy 全面验证本章所有核心定理与例题公式。"""
    print("=" * 88)
    print("第 26 章偏微分方程（输运与扩散）：SymPy 符号推导与数值精度全量校验")
    print("=" * 88)

    x, y, t = sp.symbols("x y t", real=True)
    D, alpha = sp.symbols("D alpha", positive=True)
    t_pos = sp.symbols("t_pos", positive=True)

    # 1. 验证 1D/2D 高斯热核严格满足热方程 ∂_t Φ = D ΔΦ（式 26.17–26.18）
    phi_1d = sp.exp(-x**2 / (4 * D * t_pos)) / sp.sqrt(4 * sp.pi * D * t_pos)
    res_1d = sp.simplify(sp.diff(phi_1d, t_pos) - D * sp.diff(phi_1d, x, 2))
    phi_2d = sp.exp(-(x**2 + y**2) / (4 * D * t_pos)) / (4 * sp.pi * D * t_pos)
    res_2d = sp.simplify(
        sp.diff(phi_2d, t_pos) - D * (sp.diff(phi_2d, x, 2) + sp.diff(phi_2d, y, 2))
    )
    print(f"[1] 1D 热核残差 = {res_1d}, 2D 热核残差 = {res_2d}")

    # 2. 验证例题 26.1：收缩流 v(x) = -α x 下输运方程 vs 连续性方程
    v_expr = -alpha * x
    u_trans = sp.exp(-((x * sp.exp(alpha * t)) ** 2) / 2) / sp.sqrt(2 * sp.pi)
    rho_cont = sp.exp(alpha * t) * u_trans
    res_trans = sp.simplify(sp.diff(u_trans, t) + v_expr * sp.diff(u_trans, x))
    res_cont = sp.simplify(sp.diff(rho_cont, t) + sp.diff(rho_cont * v_expr, x))
    mass_trans = sp.simplify(sp.integrate(u_trans, (x, -sp.oo, sp.oo)))
    mass_cont = sp.simplify(sp.integrate(rho_cont, (x, -sp.oo, sp.oo)))
    print(f"[2] 纯输运残差 = {res_trans}, ∫u dx = {mass_trans} | 连续性残差 = {res_cont}, ∫ρ dx = {mass_cont}")

    # 3. 验证 Burgers 方程初值 g(x) = exp(-x^2) 的精确激波破裂时刻 t_b（式 26.9）
    g_burgers = sp.exp(-x**2)
    gp = sp.diff(g_burgers, x)
    gpp = sp.diff(g_burgers, x, 2)
    x_break_0 = [pt for pt in sp.solve(gpp, x) if pt.is_positive][0]
    t_break = sp.simplify(-1 / gp.subs(x, x_break_0))
    print(f"[3] Burgers 拐点 x0* = {x_break_0}, 首次破裂时刻 t_b = {t_break} ≈ {float(t_break):.6f}")

    # 4. 验证例题 26.2：阶跃初值 erf 闭式热扩散解
    u_step = sp.Rational(1, 2) * (1 + sp.erf(x / sp.sqrt(4 * D * t_pos)))
    res_step = sp.simplify(sp.diff(u_step, t_pos) - D * sp.diff(u_step, x, 2))
    print(f"[4] 例题 26.2 erf 解残差 u_t - D u_xx = {res_step}")

    # 5. 验证例题 26.3：能量耗散定理 E'(t) = -D ∫_0^π u_x^2 dx（式 26.20）
    D_val = DIFFUSION_D
    odd_n = 2 * np.arange(0, 500) + 1
    b_n = 4.0 / (odd_n * np.pi)
    t_test = 0.25
    E_exact = (np.pi / 4.0) * np.sum((b_n**2) * np.exp(-2.0 * D_val * (odd_n**2) * t_test))
    dE_exact = -D_val * (np.pi / 2.0) * np.sum((odd_n**2) * (b_n**2) * np.exp(-2.0 * D_val * (odd_n**2) * t_test))
    x_num = np.linspace(0.0, np.pi, 4001)
    u_val = np.sum((b_n[:, None] * np.exp(-D_val * (odd_n[:, None] ** 2) * t_test)) * np.sin(odd_n[:, None] * x_num[None, :]), axis=0)
    ux_val = np.sum((odd_n[:, None] * b_n[:, None] * np.exp(-D_val * (odd_n[:, None] ** 2) * t_test)) * np.cos(odd_n[:, None] * x_num[None, :]), axis=0)
    E_num = 0.5 * np.trapezoid(u_val**2, x_num)
    dE_num = -D_val * np.trapezoid(ux_val**2, x_num)
    print(f"[5] E(t) 误差 = {abs(E_exact - E_num):.2e}, E'(t) vs -D∫u_x^2 误差 = {abs(dE_exact - dE_num):.2e}")

    # 6. 验证练习 5：Gibbs-Boltzmann 稳态解零通量 J_eq = 0
    V_pot = sp.Function("V")(x)
    rho_eq = sp.exp(-V_pot / D)
    flux_eq = sp.simplify(rho_eq * (-sp.diff(V_pot, x)) - D * sp.diff(rho_eq, x))
    print(f"[6] 练习 5 Gibbs-Boltzmann 稳态零通量 J_eq = {flux_eq}")
    print("=" * 88)


def plot_transport_continuity_and_burgers() -> None:
    """绘制图 1：线性输运特征线、连续性 vs 纯输运、Burgers 特征线撞车与激波破裂。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6))

    # (a) 常速线性输运 u_t + c u_x = 0（式 26.3）
    ax = axes[0, 0]
    x_grid = np.linspace(-2.5, 6.5, 450)
    t_grid = np.linspace(0.0, 2.6, 300)
    X, T = np.meshgrid(x_grid, t_grid)
    U_adv = np.exp(-((X - ADVECTION_C * T) / 0.55) ** 2) + 0.55 * np.exp(-(((X - ADVECTION_C * T) - 1.15) / 0.35) ** 2)
    im = ax.imshow(U_adv, extent=[x_grid.min(), x_grid.max(), t_grid.min(), t_grid.max()], origin="lower", aspect="auto", cmap="viridis")
    for x0 in np.linspace(-2.0, 3.0, 9):
        t_line = np.linspace(0.0, 2.6, 80)
        x_line = x0 + ADVECTION_C * t_line
        mask = (x_line >= x_grid.min()) & (x_line <= x_grid.max())
        ax.plot(x_line[mask], t_line[mask], color="white", linestyle="--", linewidth=1.0, alpha=0.72)
    t_main = np.linspace(0.0, 2.6, 80)
    ax.plot(ADVECTION_C * t_main, t_main, color=PALETTE["orange"], linewidth=2.3, label=r"主峰特征线 $x = ct$")
    fig.colorbar(im, ax=ax, pad=0.02, fraction=0.046).set_label(r"$u(x, t)$")
    ax.set_title(rf"(a) 线性输运 $\partial_t u + c\,\partial_x u = 0$（$c={ADVECTION_C}$）时空演化")
    ax.set_xlabel(r"空间位置 $x$")
    ax.set_ylabel(r"时间 $t$")
    ax.legend(loc="upper left", fontsize=9.5)

    # (b) 例题 26.1 收缩流对比
    ax = axes[0, 1]
    x_c = np.linspace(-3.2, 3.2, 600)
    for idx, (t_val, col) in enumerate(zip([0.0, 0.7, 1.4], [PALETTE["gray"], PALETTE["blue"], PALETTE["red"]])):
        scale = np.exp(CONTRACTION_ALPHA * t_val)
        u_val = np.exp(-0.5 * (x_c * scale) ** 2) / np.sqrt(2.0 * np.pi)
        rho_val = scale * u_val
        if idx == 0:
            ax.plot(x_c, rho_val, color=col, linewidth=2.3, label=r"$t=0$ 初始高斯（质量 $=1.00$）")
        else:
            ax.plot(x_c, rho_val, color=col, linewidth=2.3, label=rf"连续性 $\rho(x,{t_val})$（质量 $=1.00$）")
            ax.plot(x_c, u_val, color=col, linestyle="--", linewidth=1.9, label=rf"纯输运 $u(x,{t_val})$（质量 $={np.exp(-CONTRACTION_ALPHA * t_val):.2f}$）")
    ax.annotate(
        r"收缩汇聚：$\nabla\cdot v = -\alpha < 0$" + "\n" + r"$\rho$ 峰值按 $e^{\alpha t}$ 抬升保质量",
        xy=(0.05, 0.92), xytext=(1.05, 0.74),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.4),
        fontsize=9.2, bbox=dict(boxstyle="round,pad=0.32", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.92),
    )
    ax.set_title(rf"(b) 例题 26.1 收缩流 $v(x)=-\alpha x$（$\alpha={CONTRACTION_ALPHA}$）对比")
    ax.set_xlabel(r"空间位置 $x$")
    ax.set_ylabel(r"密度 $\rho$ / 标量值 $u$")
    ax.set_xlim(-3.0, 3.0)
    ax.set_ylim(-0.04, 1.08)
    ax.legend(loc="upper left", fontsize=8.4)

    # (c) Burgers 特征线撞车图（式 26.9）
    ax = axes[1, 0]
    t_break = np.sqrt(np.e / 2.0)
    x0_star = 1.0 / np.sqrt(2.0)
    x_break = x0_star + np.exp(-x0_star**2) * t_break
    t_b_grid = np.linspace(0.0, 1.85, 200)
    for x0 in np.linspace(-1.6, 2.2, 29):
        x_char = x0 + np.exp(-x0**2) * t_b_grid
        is_compress = 0.0 <= x0 <= 1.25
        ax.plot(x_char, t_b_grid, color=PALETTE["blue"] if is_compress else PALETTE["gray"], linewidth=1.25 if is_compress else 0.9, alpha=0.82 if is_compress else 0.45)
    ax.axhline(t_break, color=PALETTE["red"], linestyle="--", linewidth=1.6, label=rf"首个破裂时刻 $t_b = \sqrt{{e/2}} \approx {t_break:.3f}$")
    ax.scatter([x_break], [t_break], color=PALETTE["red"], s=70, zorder=6, edgecolor="white", linewidth=1.2)
    ax.annotate("特征线首次撞车！\n此后经典光滑解不复存在", xy=(x_break, t_break), xytext=(-1.35, 1.42),
                arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.5), fontsize=9.2, color=PALETTE["red"], fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor=PALETTE["red"], alpha=0.94))
    ax.set_title(r"(c) Burgers 方程 $\partial_t u + u\,\partial_x u = 0$ 特征线相交")
    ax.set_xlabel(r"空间位置 $x$")
    ax.set_ylabel(r"时间 $t$")
    ax.set_xlim(-1.6, 2.6)
    ax.set_ylim(0.0, 1.85)
    ax.legend(loc="lower right", fontsize=9.0)

    # (d) Burgers 波前变陡破裂
    ax = axes[1, 1]
    x0_dense = np.linspace(-2.5, 3.0, 800)
    g0 = np.exp(-x0_dense**2)
    for t_s, lbl, col, ls in [
        (0.0, r"$t = 0$（初始高斯波）", PALETTE["gray"], "-"),
        (0.5 * t_break, rf"$t = 0.5\,t_b \approx {0.5 * t_break:.2f}$（前坡变陡）", PALETTE["blue"], "-"),
        (t_break, rf"$t = t_b \approx {t_break:.2f}$（切线垂直，激波诞生！）", PALETTE["red"], "-"),
        (1.45 * t_break, r"$t = 1.45\,t_b$（形式多值翻转，非物理）", PALETTE["orange"], "--"),
    ]:
        ax.plot(x0_dense + g0 * t_s, g0, color=col, linestyle=ls, linewidth=2.2, label=lbl)
    u_break = np.exp(-x0_star**2)
    ax.scatter([x_break], [u_break], color=PALETTE["red"], s=65, zorder=6, edgecolor="white", linewidth=1.1)
    ax.vlines(x_break, u_break - 0.25, u_break + 0.25, color=PALETTE["red"], linestyle=":", linewidth=1.6)
    ax.annotate(r"$\partial_x u \to -\infty$", xy=(x_break, u_break), xytext=(x_break + 0.62, u_break + 0.14),
                arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.4), fontsize=9.5, color=PALETTE["red"], fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=PALETTE["red"], alpha=0.94))
    ax.set_title(r"(d) Burgers 波峰跑得快、波谷跑得慢：波前变陡破裂")
    ax.set_xlabel(r"空间位置 $x$")
    ax.set_ylabel(r"$u(x, t)$")
    ax.set_xlim(-2.0, 3.0)
    ax.set_ylim(-0.05, 1.32)
    ax.legend(loc="upper left", fontsize=8.4)

    fig.suptitle("一阶输运、连续性质量守恒与非线性 Burgers 激波破裂全景", fontsize=14.5, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    save_fig(fig, "ch26_transport_continuity_and_burgers.png")
    plt.close(fig)


def plot_heat_kernel_and_diffusion() -> None:
    """绘制图 2：高斯热核演化、erf 瞬间光滑化、有限杆热图、模态平方衰减与能量耗散。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6))
    D = DIFFUSION_D

    # (a) 1D 高斯热核 Φ_1(x, t)（式 26.17）
    ax = axes[0, 0]
    x_k = np.linspace(-3.5, 3.5, 700)
    for t_val, col in zip([0.03, 0.10, 0.30, 1.00], [PALETTE["red"], PALETTE["orange"], PALETTE["blue"], PALETTE["green"]]):
        sigma = np.sqrt(2.0 * D * t_val)
        phi = np.exp(-(x_k**2) / (4.0 * D * t_val)) / np.sqrt(4.0 * np.pi * D * t_val)
        ax.plot(x_k, phi, color=col, linewidth=2.2, label=rf"$t={t_val:.2f}\;(\sigma=\sqrt{{2Dt}}={sigma:.2f})$")
    ax.annotate(r"$t \to 0^+$ 时收缩为" + "\n" + r"Dirac $\delta(x)$（面积恒 $=1$）",
                xy=(-0.06, 2.22), xytext=(-3.05, 1.82),
                arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.4), fontsize=9.2,
                bbox=dict(boxstyle="round,pad=0.32", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.94))
    ax.set_title(rf"(a) 一维高斯热核 $\Phi_1(x, t)$ 扩散演化（$D={D}$）")
    ax.set_xlabel(r"空间位置 $x$")
    ax.set_ylabel(r"$\Phi_1(x, t)$")
    ax.set_xlim(-3.2, 3.2)
    ax.set_ylim(-0.08, 2.55)
    ax.legend(loc="upper right", fontsize=8.8)

    # (b) 例题 26.2 阶跃初值 erf 解
    ax = axes[0, 1]
    x_s = np.linspace(-3.5, 3.5, 700)
    ax.step(x_s, (x_s > 0.0).astype(float), where="mid", color=PALETTE["dark"], linestyle="--", linewidth=2.0,
            label=r"$t = 0$ 阶跃初值 $\mathbf{1}_{x>0}$（在 $0$ 间断）")
    for t_val, col in zip([0.01, 0.08, 0.35, 1.50], [PALETTE["red"], PALETTE["orange"], PALETTE["blue"], PALETTE["purple"]]):
        ax.plot(x_s, 0.5 * (1.0 + special.erf(x_s / np.sqrt(4.0 * D * t_val))), color=col, linewidth=2.2,
                label=rf"$t = {t_val:.2f}$（处处 $C^\infty$ 光滑）")
    ax.scatter([0.0], [0.5], color=PALETTE["dark"], s=50, zorder=6)
    ax.annotate(r"任意 $t>0$ 恒过 $(0, \frac{1}{2})$" + "\n" + r"间断瞬间被抹平！", xy=(0.0, 0.5), xytext=(0.95, 0.24),
                arrowprops=dict(arrowstyle="->", color=PALETTE["dark"], lw=1.3), fontsize=9.2,
                bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor=PALETTE["gray"], alpha=0.92))
    ax.set_title(r"(b) 例题 26.2 阶跃初值热扩散：$u=\frac{1}{2}[1+\mathrm{erf}(\frac{x}{\sqrt{4Dt}})]$")
    ax.set_xlabel(r"空间位置 $x$")
    ax.set_ylabel(r"温度 $u(x, t)$")
    ax.set_xlim(-3.2, 3.2)
    ax.set_ylim(-0.08, 1.15)
    ax.legend(loc="upper left", fontsize=8.5)

    # (c) 例题 26.3 有限杆 [0, π] 时空热图（式 26.26–26.27）
    ax = axes[1, 0]
    x_rod = np.linspace(0.0, ROD_LENGTH, 300)
    t_rod = np.linspace(0.002, 1.5, 250)
    n_odd = 2 * np.arange(0, FOURIER_TERMS) + 1
    b_odd = 4.0 / (n_odd * np.pi)
    U_rod = (np.exp(-D * np.outer(t_rod, n_odd**2)) * b_odd[None, :]) @ np.sin(np.outer(n_odd, x_rod))
    im2 = ax.imshow(U_rod, extent=[0.0, ROD_LENGTH, t_rod.min(), t_rod.max()], origin="lower", aspect="auto", cmap="inferno", vmin=0.0, vmax=1.05)
    cs = ax.contour(x_rod, t_rod, U_rod, levels=[0.2, 0.4, 0.6, 0.8], colors="white", linewidths=1.1, alpha=0.85)
    ax.clabel(cs, fmt="%.1f", fontsize=8.8)
    fig.colorbar(im2, ax=ax, pad=0.02, fraction=0.046).set_label(r"温度 $u(x, t)$")
    ax.set_title(rf"(c) 例题 26.3 有限杆 $[0,\pi]$ Dirichlet 热传导时空热图（$D={D}$）")
    ax.set_xlabel(r"杆位置 $x \in [0, \pi]$")
    ax.set_ylabel(r"时间 $t$")
    ax.set_xticks([0, np.pi / 4, np.pi / 2, 3 * np.pi / 4, np.pi])
    ax.set_xticklabels([r"$0$", r"$\pi/4$", r"$\pi/2$", r"$3\pi/4$", r"$\pi$"])

    # (d) 高频模态 n^2 衰减与 L^2 能量耗散
    ax = axes[1, 1]
    t_mod = np.linspace(0.0, 1.2, 240)
    for n_val, col, lbl in [
        (1, PALETTE["blue"], r"$n=1$（速率 $-D\cdot 1^2$）"),
        (3, PALETTE["orange"], r"$n=3$（速率 $-D\cdot 9$）"),
        (5, PALETTE["green"], r"$n=5$（速率 $-D\cdot 25$）"),
        (7, PALETTE["red"], r"$n=7$（速率 $-D\cdot 49$）"),
    ]:
        ax.semilogy(t_mod, (4.0 / (n_val * np.pi)) * np.exp(-D * (n_val**2) * t_mod), color=col, linewidth=2.1, label=lbl)
    E_curve = (np.pi / 4.0) * np.sum((b_odd[None, :] ** 2) * np.exp(-2.0 * D * np.outer(t_mod, n_odd**2)), axis=1)
    ax.semilogy(t_mod, E_curve, color=PALETTE["dark"], linestyle="--", linewidth=2.3, label=r"$L^2$ 能量 $E(t)$")
    t_check = np.array([0.05, 0.25, 0.55, 0.85, 1.10])
    x_int = np.linspace(0.0, ROD_LENGTH, 1201)
    E_check = [0.5 * np.trapezoid(np.sum((b_odd[:, None] * np.exp(-D * (n_odd[:, None] ** 2) * tc)) * np.sin(n_odd[:, None] * x_int[None, :]), axis=0) ** 2, x_int) for tc in t_check]
    ax.scatter(t_check, E_check, color=PALETTE["dark"], s=36, zorder=6, label="数值积分校验")
    ax.set_title(r"(d) 高频模态 $e^{-Dn^2 t}$ 平方级衰减与 $L^2$ 能量耗散")
    ax.set_xlabel(r"时间 $t$")
    ax.set_ylabel(r"模态振幅 $|c_n(t)|$ / 能量 $E(t)$（对数轴）")
    ax.set_xlim(0.0, 1.2)
    ax.set_ylim(1e-8, 4.0)
    ax.legend(loc="lower left", fontsize=8.2)

    fig.suptitle("热传导/扩散方程：高斯热核基本解、瞬间光滑化与分离变量谱衰减全景", fontsize=14.5, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    save_fig(fig, "ch26_heat_kernel_and_diffusion.png")
    plt.close(fig)


if __name__ == "__main__":
    apply_style()
    run_symbolic_and_numeric_verifications()
    plot_transport_continuity_and_burgers()
    plot_heat_kernel_and_diffusion()
```

---

## 7. 本章小结与分级刻意练习（Summary & Exercises）

### 核心脉络与记忆锚点
1. **二阶线性 PDE 分类看主部对称阵惯性指数**：特征值全同号 = **椭圆**（肥皂膜静平衡）；一异其余同 = **双曲**（有限速波动可逆）；恰一零其余同号 + 退化向一阶导 = **抛物**（扩散不可逆，时间倒放立刻触发 $e^{+Dk^2 t}$ Hadamard 爆炸！）。
2. **特征线法把一阶 PDE 降维为 ODE**：跳上随波漂流的小船 $\dot{\mathbf{X}} = \mathbf{v}(\mathbf{X}, t)$，纯输运方程沿船恒定；但在拟线性 Burgers 方程 $u_t + u u_x = 0$ 里，高处波速快于低处，特征线必在 $t_b = -1/\inf g'(x)$ 撞车产生激波。
3. **质量守恒 = 连续性方程 $\partial_t\rho + \nabla\cdot(\rho\mathbf{v}) = 0$**：它与纯输运方程差一个压缩/膨胀项 $\rho(\nabla\cdot\mathbf{v})$！只有无散度不可压缩流才二者合一；沿特征线对数密度精准按 $\frac{d}{dt}\ln\rho = -\nabla\cdot\mathbf{v}$ 演化，并与 Liouville 体积流公式 $\frac{d}{dt}\ln|\det\mathbf{J}_{\Phi_t}| = \nabla\cdot\mathbf{v}$ 严密互逆。
4. **高斯热核 $\Phi_n(\mathbf{x}, t) = (4\pi Dt)^{-n/2}e^{-\|\mathbf{x}\|_2^2/(4Dt)}$ 源自抛物标度律 $x\sim\sqrt{t}$**：它把全空间初值卷积为瞬间 $C^\infty$ 光滑、无限传播速度的精确解，并在 $t\to 0^+$ 时收缩为 Ch 09 的 Dirac $\delta(\mathbf{x})$。
5. **能量法与极值原理锁死唯一性，分离变量法通向傅里叶级数**：Green 第一恒等式 3 行证出 $E'(t) = -D\int_\Omega\|\nabla u\|_2^2\,d\mathbf{x} \le 0$；有限区间上的正弦特征函数在 $L^2[0, L]$ 中两两正交，高频模态按 $e^{-D(n\pi/L)^2 t}$ 平方级秒杀——这正是下一章**第 27 章傅里叶级数**的源头活水！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题

**练习 1（混合型 Tricomi 方程的跨区变型分类）**
考察气动力学中著名的二维二阶线性 **Tricomi 方程**：
$$u_{yy} - y\,u_{xx} \;=\; 0 \qquad ((x, y) \in \mathbb{R}^2)$$
1. 写出该方程的主部对称系数矩阵 $\mathbf{A}(x, y)$ 与判别式 $B^2 - AC$；
2. 指出它在**上半平面**（$y > 0$）、**$x$ 轴**（$y = 0$）与**下半平面**（$y < 0$）分别属于椭圆、抛物还是双曲型！说明一个 PDE 的类型可以随空间位置动态切换。

**练习 2（不可压缩旋转流场的守恒性 & 极值原理条件敏感度）**
1. 考察二维刚体旋转速度场 $\mathbf{v}(x, y) = (-y,\, x)^\top$。检验其散度 $\nabla\cdot\mathbf{v}$，说明在此流场下连续性方程与纯输运方程是否完全等价，并直接写出初始密度 $\rho_0(x, y)$ 在时刻 $t$ 的解析解；
2. 如果在热方程中加入线性放热反应项：$\partial_t u = D\Delta u + \alpha u$（$\alpha > 0$），定理 26.5 的弱极值原理 $\max_{\overline{\Omega}_T} u = \max_{\Gamma_T} u$ 是否还成立？请直接构造一个最简的一维齐次 Dirichlet 解析反例（提示：取 $u(x, t) = e^{(\alpha - D)t}\sin x$ 设定合适 $\alpha > D$！）予以证伪。

---

#### 🟡 计算与手推证明题

**练习 3（零跳步推导一维波动方程 d'Alembert 完整通解公式）**
考虑全实轴一维双曲型波动方程 Cauchy 初值问题（$c > 0$）：
$$u_{tt} - c^2 u_{xx} = 0, \qquad u(x, 0) = g(x), \qquad u_t(x, 0) = h(x)$$
1. 引入特征坐标变量代换 $\xi := x - ct,\; \eta := x + ct$，利用多元链式法则零跳步证明原 PDE 等价于极简的混合偏导方程 $\dfrac{\partial^2 u}{\partial\xi\partial\eta} = 0$；
2. 逐次积分得到通解 $u(x, t) = F(x - ct) + G(x + ct)$（一列右行波 + 一列左行波）；
3. 代入初值 $u(x, 0) = g(x)$ 与 $u_t(x, 0) = h(x)$，联立反解出 $F, G$，零跳步推出 **d'Alembert 完整公式**：
   $$u(x, t) \;=\; \frac{1}{2}\big[g(x - ct) + g(x + ct)\big] + \frac{1}{2c}\int_{x-ct}^{x+ct} h(s)\,ds$$

**练习 4（绝热边界 Neumann 热方程分离变量法：总热量守恒与稳态平均温度！）**
将式（26.23）的冰水边界改为两端完全**绝热（齐次 Neumann 边界）**：
$$\partial_t u = D\,\partial_{xx} u \quad (0 < x < L,\; t > 0), \qquad u_x(0, t) = u_x(L, t) = 0, \qquad u(x, 0) = g(x)$$
1. 首先直接用微积分证明总热量 $M(t) := \int_0^L u(x, t)\,dx$ 在任意时刻严格守恒（$M'(t) \equiv 0$）；
2. 用分离变量法逐案排查 $\lambda < 0,\; \lambda = 0,\; \lambda > 0$，证明此次 **$\lambda_0 = 0$ 竟然给出了非零常值特征函数 $X_0(x) = 1$**，其余特征函数为余弦族 $X_n(x) = \cos\!\left(\frac{n\pi x}{L}\right)$（$n \ge 1$）；
3. 写出完整级数解与投影系数公式，并求极限 $\lim_{t\to+\infty} u(x, t)$——看看整根绝热金属杆最终会冷却成什么温度！

**练习 5（势能梯度漂移的对流-扩散方程与 Gibbs-Boltzmann 稳态分布）**
考虑 $n$ 维**对流-扩散方程** $\partial_t\rho + \nabla\cdot(\rho\mathbf{v}) = D\,\Delta\rho$（$D > 0$），其中驱动速度场是光滑势能函数 $V(\mathbf{x})$ 的负梯度流 $\mathbf{v}(\mathbf{x}) = -\nabla V(\mathbf{x})$（即粒子一边向势能低谷滑落，一边受扩散向四周散开），且满足归一化条件 $Z := \int_{\mathbb{R}^n} e^{-V(\mathbf{x})/D}\,d\mathbf{x} < \infty$。
1. 将方程改写成通量散度形式 $\partial_t\rho = -\nabla\cdot\mathbf{J}$，写出总通量 $\mathbf{J}(\mathbf{x}, t)$；
2. 零跳步验证 **Gibbs-Boltzmann 分布** $\rho_{\mathrm{eq}}(\mathbf{x}) := \dfrac{1}{Z}\exp\!\left(-\dfrac{V(\mathbf{x})}{D}\right)$ 不仅满足稳态方程 $\partial_t\rho_{\mathrm{eq}} = 0$，而且处处严格满足**零通量平衡条件** $\mathbf{J}_{\mathrm{eq}}(\mathbf{x}) \equiv \mathbf{0}$！（这正是第 9 卷 Fokker-Planck 方程平稳分布的纯数学原型！）

---

#### 🔵 Python 探索与验证题

**练习 6（显式有限差分 FTCS 解热方程与 CFL 稳定性分水岭 $r = 0.5$ 实测）**
复制并修改 [`scripts/ch26_pde_transport_and_diffusion.py`](../scripts/ch26_pde_transport_and_diffusion.py)，用最直观的**时间前向、空间中心显式差分（FTCS）**数值求解例题 26.3（$D=0.5,\; L=\pi,\; u(x,0)=\sin x$ 精确解 $e^{-Dt}\sin x$）：
$$u_j^{n+1} \;=\; u_j^n + r\,\big(u_{j+1}^n - 2u_j^n + u_{j-1}^n\big), \qquad r \;:=\; \frac{D\,\Delta t}{(\Delta x)^2}$$
1. 固定空间网格 $N_x = 40$（$\Delta x = \pi/40$），分别在 $r = 0.48$（略低于 $0.5$）与 $r = 0.52$（略高于 $0.5$）下推进 $80$ 步并画图对比精确解，亲眼见证 $r > 0.5$ 时高频锯齿振荡如何在几步内呈指数爆炸！（提示：对比 Ch 25 显式 Euler 稳定条件 $|1 + \Delta t\,\lambda_{\min}| \le 1$，而离散拉普拉斯矩阵最小特征值恰为 $\lambda_{\min} \approx -\frac{4D}{(\Delta x)^2}$，故稳定性瞬间锁定为 $r = \frac{D\Delta t}{(\Delta x)^2} \le \frac{1}{2}$！）

---

<details>
<summary>查看分步参考解答（严禁跳步）</summary>

#### 练习 1 解答
1. 把 $u_{yy} - y\,u_{xx} = 0$ 写成标准型 $A u_{xx} + 2B u_{xy} + C u_{yy} = 0$，对比系数得 $A = -y,\; B = 0,\; C = 1$。主部对称系数矩阵为
   $$\mathbf{A}(x, y) \;=\; \begin{bmatrix} -y & 0 \\ 0 & 1 \end{bmatrix}, \qquad \Delta_{\mathrm{PDE}} \;=\; B^2 - AC \;=\; 0 - (-y)\cdot 1 \;=\; y$$
2. 逐区判定：
   - **上半平面 $y > 0$**：$B^2 - AC = y > 0$（特征值 $-y < 0$ 与 $1 > 0$ 异号）$\implies$ **双曲型**（超音速流区）；
   - **$x$ 轴 $y = 0$**：$B^2 - AC = 0$（特征值 $0$ 与 $1$）$\implies$ **抛物型**（音速临界线）；
   - **下半平面 $y < 0$**：$B^2 - AC = y < 0$（特征值 $-y > 0$ 与 $1 > 0$ 全正）$\implies$ **椭圆型**（亚音速流区）！$\blacksquare$

#### 练习 2 解答
1. 计算散度：$\nabla\cdot\mathbf{v} = \frac{\partial(-y)}{\partial x} + \frac{\partial(x)}{\partial y} = 0 + 0 \equiv 0$！因此该旋转流场严格**不可压缩**，修正项 $\rho(\nabla\cdot\mathbf{v}) \equiv 0$，连续性方程与纯输运方程**完全等价**！
   特征 ODE 为 $\dot{X} = -Y,\; \dot{Y} = X$，流映射即逆时针旋转矩阵（Ch 14 & Ch 25）：$\Phi_t(\mathbf{x}_0) = \mathbf{R}(t)\mathbf{x}_0$，其逆为顺时针旋转 $\Phi_t^{-1}(\mathbf{x}) = \mathbf{R}(-t)\mathbf{x} = (x\cos t + y\sin t,\; -x\sin t + y\cos t)^\top$。故精确解为：
   $$\rho(x, y, t) \;=\; \rho_0\big(x\cos t + y\sin t,\; -x\sin t + y\cos t\big)$$
2. **不再成立！** 取 $\Omega = (0, \pi)$，$D = 1$，$\alpha = 2 > D$，函数 $u(x, t) = e^{(\alpha - D)t}\sin x = e^t\sin x$。直接检验：
   - $\partial_t u = e^t\sin x$，而 $D u_{xx} + \alpha u = -e^t\sin x + 2e^t\sin x = e^t\sin x$，严格满足 PDE！
   - 齐次边值 $u(0, t) = u(\pi, t) = 0$；底面初值 $u(x, 0) = \sin x \le 1$，故整个抛物边界 $\Gamma_T$ 上的最大值是 $\max_{\Gamma_T} u = 1$；
   - 然而在顶盖中点 $(x, t) = (\pi/2, T)$（$T > 0$）处，$u(\pi/2, T) = e^T > 1 = \max_{\Gamma_T} u$！内部放热反应源不断生产热量，彻底打破了无源热方程的极值原理！$\blacksquare$

#### 练习 3 解答
1. 设 $w(\xi, \eta) := u(x, t)$，其中 $\xi = x - ct,\; \eta = x + ct$。由多元链式法则计算一阶偏导：
   $$u_x = w_\xi\cdot 1 + w_\eta\cdot 1 = w_\xi + w_\eta, \qquad u_t = w_\xi(-c) + w_\eta(c) = c(w_\eta - w_\xi)$$
   继续求二阶偏导（假定 $u\in C^2$，故 $w_{\xi\eta} = w_{\eta\xi}$）：
   $$u_{xx} = (w_\xi + w_\eta)_\xi\cdot 1 + (w_\xi + w_\eta)_\eta\cdot 1 = w_{\xi\xi} + 2w_{\xi\eta} + w_{\eta\eta}$$
   $$u_{tt} = c\big[(w_\eta - w_\xi)_\xi(-c) + (w_\eta - w_\xi)_\eta(c)\big] = c^2\big(w_{\xi\xi} - 2w_{\xi\eta} + w_{\eta\eta}\big)$$
   代入原方程，二次项精准消光：
   $$u_{tt} - c^2 u_{xx} = c^2\big(w_{\xi\xi} - 2w_{\xi\eta} + w_{\eta\eta} - w_{\xi\xi} - 2w_{\xi\eta} - w_{\eta\eta}\big) = -4c^2\,w_{\xi\eta} = 0$$
   因 $c > 0$，等价于 $w_{\xi\eta} = \dfrac{\partial^2 w}{\partial\xi\partial\eta} = 0$！
2. 先对 $\eta$ 积分：$\partial_\xi w(\xi, \eta) = \phi(\xi)$（仅依赖 $\xi$ 的函数）；再对 $\xi$ 积分：$w(\xi, \eta) = \int \phi(\xi)\,d\xi + G(\eta) = F(\xi) + G(\eta)$，回代坐标即得 $u(x, t) = F(x - ct) + G(x + ct)$。
3. 代入初值条件：
   - $u(x, 0) = g(x) \implies F(x) + G(x) = g(x)$（式 ①）；
   - $u_t(x, 0) = -c F'(x) + c G'(x) = h(x) \implies G'(x) - F'(x) = \dfrac{1}{c}h(x)$。从任意基点 $0$ 积分到 $x$ 得 $G(x) - F(x) = \dfrac{1}{c}\int_0^x h(s)\,ds + C_0$（式 ②）。
   将式 ① 与式 ② 相加除以 $2$，再相减除以 $2$：
   $$G(x) = \frac{1}{2}g(x) + \frac{1}{2c}\int_0^x h(s)\,ds + \frac{C_0}{2}, \qquad F(x) = \frac{1}{2}g(x) - \frac{1}{2c}\int_0^x h(s)\,ds - \frac{C_0}{2}$$
   最后把 $F$ 的宗量换成 $x-ct$、$G$ 的宗量换成 $x+ct$ 并相加，任意常数 $\pm C_0/2$ 完美抵消，合并积分区间 $\int_0^{x+ct} - \int_0^{x-ct} = \int_{x-ct}^{x+ct}$：
   $$u(x, t) \;=\; \frac{1}{2}\big[g(x - ct) + g(x + ct)\big] + \frac{1}{2c}\int_{x-ct}^{x+ct} h(s)\,ds \quad \blacksquare$$

#### 练习 4 解答
1. **总热量守恒**：由 Leibniz 法则与微积分基本定理（Ch 08 FTC II）：
   $$M'(t) \;=\; \int_0^L \partial_t u(x, t)\,dx \;=\; D\int_0^L \partial_{xx} u(x, t)\,dx \;=\; D\big[u_x(L, t) - u_x(0, t)\big] \;=\; D(0 - 0) \equiv 0$$
   故对一切 $t \ge 0$，$M(t) \equiv M(0) = \int_0^L g(x)\,dx$（两端绝热，热量无处可逃！）。
2. **分离变量逐案排查**：$u(x, t) = X(x)T(t)$ 导出 $X'' + \lambda X = 0$，配齐次 Neumann 边界 $X'(0) = X'(L) = 0$：
   - **$\lambda = -\mu^2 < 0$**：$X = c_1 e^{\mu x} + c_2 e^{-\mu x} \implies X'(x) = \mu(c_1 e^{\mu x} - c_2 e^{-\mu x})$。$X'(0)=0 \implies c_1 = c_2$；$X'(L)=0 \implies 2\mu c_1\sinh(\mu L)=0 \implies c_1=c_2=0$（仅零解，舍去）；
   - **$\lambda = 0$**：$X(x) = c_1 x + c_2 \implies X'(x) = c_1$。代入 $X'(0)=X'(L)=0$ 仅要求 $c_1 = 0$，而 **$c_2$ 可以任意非零**！于是获得零特征值 $\lambda_0 = 0$，常特征函数 $X_0(x) = 1$，对应时间模态 $T_0'(t) = 0 \implies T_0(t) = a_0$（常数！）；
   - **$\lambda = \omega^2 > 0$**：$X(x) = c_1\cos(\omega x) + c_2\sin(\omega x) \implies X'(x) = -\omega c_1\sin(\omega x) + \omega c_2\cos(\omega x)$。$X'(0)=0 \implies c_2 = 0$；$X'(L) = -\omega c_1\sin(\omega L) = 0 \implies \omega L = n\pi$（$n=1,2,3,\dots$），得 $\lambda_n = (n\pi/L)^2$ 与 $X_n(x) = \cos\!\left(\frac{n\pi x}{L}\right)$！
3. **完整级数解与稳态极限**：利用余弦正交性 $\int_0^L 1^2\,dx = L$、$\int_0^L 1\cdot\cos(n\pi x/L)\,dx = 0$ 与 $\int_0^L \cos(m\pi x/L)\cos(n\pi x/L)\,dx = \frac{L}{2}\delta_{mn}$（$m, n\ge 1$），解出完整级数：
   $$u(x, t) \;=\; a_0 + \sum_{n=1}^{\infty} a_n\,\exp\!\left(-D\frac{n^2\pi^2}{L^2}t\right)\cos\!\left(\frac{n\pi x}{L}\right)$$
   其中系数为：
   $$a_0 \;=\; \frac{1}{L}\int_0^L g(x)\,dx \;=\; \bar{g}, \qquad a_n \;=\; \frac{2}{L}\int_0^L g(x)\cos\!\left(\frac{n\pi x}{L}\right)dx \quad (n \ge 1)$$
   当 $t \to +\infty$ 时，所有 $n \ge 1$ 的余弦波动项指数衰减归零，只剩下常模态 $a_0$：
   $$\lim_{t\to+\infty} u(x, t) \;=\; a_0 \;=\; \frac{1}{L}\int_0^L g(x)\,dx \;=\; \bar{g}$$
   整根绝热杆的温度最终趋于**处处均匀的初始平均温度 $\bar{g}$**——数学与物理直觉严丝合缝！$\blacksquare$

#### 练习 5 解答
1. 利用 $\Delta\rho = \nabla\cdot(\nabla\rho)$ 合并散度，原方程改写为 $\partial_t\rho = -\nabla\cdot\big(\rho\mathbf{v} - D\nabla\rho\big)$，故总通量为：
   $$\mathbf{J}(\mathbf{x}, t) \;=\; \rho(\mathbf{x}, t)\mathbf{v}(\mathbf{x}) - D\,\nabla\rho(\mathbf{x}, t) \;=\; -\rho\,\nabla V - D\,\nabla\rho$$
2. 直接对 $\rho_{\mathrm{eq}}(\mathbf{x}) = \frac{1}{Z}e^{-V(\mathbf{x})/D}$ 应用多元链式法则求梯度：
   $$\nabla\rho_{\mathrm{eq}}(\mathbf{x}) \;=\; \frac{1}{Z}e^{-V(\mathbf{x})/D}\cdot\left(-\frac{1}{D}\nabla V(\mathbf{x})\right) \;=\; -\frac{1}{D}\,\rho_{\mathrm{eq}}(\mathbf{x})\,\nabla V(\mathbf{x})$$
   代入总通量公式：
   $$\mathbf{J}_{\mathrm{eq}}(\mathbf{x}) \;=\; -\rho_{\mathrm{eq}}\,\nabla V - D\left(-\frac{1}{D}\,\rho_{\mathrm{eq}}\,\nabla V\right) \;=\; -\rho_{\mathrm{eq}}\,\nabla V + \rho_{\mathrm{eq}}\,\nabla V \;\equiv\; \mathbf{0}$$
   因此 $\partial_t\rho_{\mathrm{eq}} = -\nabla\cdot\mathbf{J}_{\mathrm{eq}} = -\nabla\cdot\mathbf{0} = 0$！此时向谷底汇聚的势能漂移通量与向四周抹平的扩散通量在空间**每一点逐点精确抵消**（细致平衡），维持了 Gibbs-Boltzmann 稳态分布！$\blacksquare$

#### 练习 6 解答
把空间半离散化 $u_j'(t) = \frac{D}{(\Delta x)^2}(u_{j+1} - 2u_j + u_{j-1})$ 写成第 25 章线性 ODE 系统 $\dot{\mathbf{u}} = \mathbf{A}_h\mathbf{u}$，其中三对角矩阵 $\mathbf{A}_h$ 的最高频锯齿特征向量 $v_j = (-1)^j$ 对应最小（最负）特征值 $\lambda_{\min} = -\frac{4D}{(\Delta x)^2}\sin^2\!\left(\frac{(N_x-1)\pi}{2N_x}\right) \approx -\frac{4D}{(\Delta x)^2}$！
FTCS 本质上是对该刚性线性 ODE 使用**显式 Euler 法**，由第 25 章绝对稳定条件 $|1 + \Delta t\,\lambda_{\min}| \le 1 \iff -2 \le \Delta t\,\lambda_{\min} \le 0$，立即得到严格步长约束：
$$\Delta t\cdot\frac{4D}{(\Delta x)^2} \;\le\; 2 \;\iff\; r \;=\; \frac{D\,\Delta t}{(\Delta x)^2} \;\le\; \frac{1}{2}$$
当 $r = 0.48$ 时，放大因子 $1 - 4r = -0.92$（模长 $< 1$），数值解贴合 $e^{-Dt}\sin x$；一旦跨过 $0.5$ 取 $r = 0.52$，放大因子变为 $1 - 4r = -1.08$（模长 $> 1$），舍入误差中的高频锯齿 $(-1)^j$ 每步被放大 $-1.08$ 倍，经 $80$ 步暴涨 $(-1.08)^{80} \approx 472$ 倍，迅速炸成剧烈棋盘格锯齿！（这也完美解释了为什么求解高分辨率热方程常需改用 Ch 25 练习 5 的无条件 A-稳定 **Crank-Nicolson** 隐式格式！）

</details>
