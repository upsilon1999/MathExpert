# 第 22 章 向量分析、散度、拉普拉斯与高维分部积分

---

## 1. 章节导读与知识坐标

### 前置依赖
- **第 08 章**：微积分基本定理（FTC II：$\int_a^b f'(x)\,dx = f(b)-f(a)$）与一维分部积分公式；
- **第 13–14 章**：行列式、三维向量叉积 $\mathbf{u}\times\mathbf{v}$ 与正交投影；
- **第 19 章**：$\mathbb{R}^n$ 开集、紧集、连通性与区域边界 $\partial\Omega$；
- **第 20 章**：梯度 $\nabla f$、雅可比矩阵 $\mathbf{J}_{\mathbf{F}}$、Schwarz 混合偏导对称定理、海森矩阵 $\mathbf{H}_f$ 与多元二阶泰勒展开；
- **第 21 章**：$n$ 维重积分、Fubini 定理、极坐标与 $n$ 维超球坐标变换，以及多元高斯积分均值算子 $\langle\cdot\rangle_{\mathbf{A}}$。

### 本章核心问题
1. **流场的局部体检怎么量化？** 给定空间中的一个向量场 $\mathbf{F}(\mathbf{x})$（比如流体速度场）或标量场 $u(\mathbf{x})$（比如温度分布），如何用精确的微分算子度量每一点处的“净向外喷发率”（**散度 $\nabla\cdot\mathbf{F}$**）、“局部打转角速度”（**旋度 $\nabla\times\mathbf{F}$**），以及“周围邻居平均值与中心点本身之差”（**拉普拉斯算子 $\Delta u$**）？
2. **一维微积分基本定理如何升维成高维通量守恒律？** 为什么二维的**格林公式**、三维的**斯托克斯定理**与任意 $n$ 维的**高斯散度定理**，全都是“把内部海量相邻微元的边界贡献两两抵消，最后只剩下最外层总边界账单”的同一条深层规律？
3. **高维分部积分与调和算子的威力有多大？** 如何从高斯散度定理一步推导出横贯偏微分方程、泛函分析与现代概率论的**高维分部积分公式**、**Green 第一/第二恒等式**与**高维 Stein 引理**？又为什么在挖掉一个洞的非单连通平面上，“处处无旋 $\implies$ 保守场”会彻底翻车？

### 本章知识清单
- 标量场与向量场、第一/二型曲线积分（弧长 vs 环流做功）、**曲线积分基本定理**、保守场判定与挖孔平面反例 $\mathbf{F}=(-y/r^2, x/r^2)^\top$；
- 参数化曲面、切向量叉积面积微元 $\|\mathbf{r}_u\times\mathbf{r}_v\|\,du\,dv$、外法向量 $\mathbf{n}$ 与第一/二型曲面积分（通量）；
- **散度 $\nabla\cdot\mathbf{F}=\mathrm{tr}(\mathbf{J}_{\mathbf{F}})$**、**旋度 $\nabla\times\mathbf{F}$**、**拉普拉斯算子 $\Delta u=\nabla^2 u=\mathrm{tr}(\mathbf{H}_u)$** 的精确定义、乘积法则与两大零恒等式（$\nabla\times(\nabla f)=\mathbf{0},\; \nabla\cdot(\nabla\times\mathbf{F})=0$）；
- **拉普拉斯算子的“邻域均值偏差”极限定理**（无跳步二阶泰勒 + 球面积分严证）、调和函数平均值性质与极/球坐标拉普拉斯展开；
- **格林公式**（$x$/$y$-简单域无跳步 Fubini + FTC II 证明、环流型与散度型双视角、复连通挖孔域推广）与 **Kelvin-Stokes 定理**；
- **高斯散度定理（一般 $n$ 维）**（简单区域无跳步证明 + 原点奇点挖球法剖析 $n$ 维牛顿势通量 $S_{n-1}(1)$）；
- **高维分部积分公式**（有界域边界项 + 全空间快速衰减无边界版 + 高维 Stein 引理）与 **Green 第一/第二恒等式**（Dirichlet 能量、$-\Delta$ 对称半正定性与 Poisson 方程唯一性证明）。

---

## 2. 从已知出发（平滑过渡）

回望第 08 章最震撼人心的两条公式——它们几乎撑起了一元微积分的半壁江山：
1. **微积分基本定理（FTC II）**：
   $$\int_a^b f'(x)\,dx \;=\; f(b) - f(a)$$
   左端是区间**内部** $(a,b)$ 上所有无穷小导数的累加；右端却完全不看内部细节，只看区间**两个边界端点** $\{a, b\}$ 上的取值差！
2. **一维分部积分（乘积求导 $(uv)'=u'v+uv'$ 配合 FTC II）**：
   $$\int_a^b u(x)v'(x)\,dx \;=\; \Big[u(x)v(x)\Big]_a^b - \int_a^b u'(x)v(x)\,dx$$
   它的魔力在于**把导数算子从不好处理的 $v$ 身上，隔空“甩”到好处理的 $u$ 身上**（代价是冒出一项边界项 $[uv]_a^b$ 和一个负号）！

现在，我们已经站在 $\mathbb{R}^n$ 高维空间里：一维区间 $[a, b]$ 升级成了高维区域 $\Omega \subset \mathbb{R}^n$，端点 $\{a, b\}$ 升级成了高维封闭边界超曲面 $\partial\Omega$，普通导数 $f'$ 升级成了梯度 $\nabla f$、散度 $\nabla\cdot\mathbf{F}$、旋度 $\nabla\times\mathbf{F}$ 与拉普拉斯 $\Delta u$。
于是两个最自然的问题呼之欲出：
- 在 $n$ 维区域 $\Omega$ 内部累加某种“导数”，是否依然能把内部互相抵消，彻底转化为边界 $\partial\Omega$ 上的积分？
- 在高维偏微分方程或高维概率积分里，如何把导数从 $v$ 身上优雅地“甩”到 $u$ 身上？

本章的**格林公式、斯托克斯定理、高斯散度定理与 Green 第一/第二恒等式**，正是这两条一维黄金定律在 $\mathbb{R}^n$ 中的宏伟交响曲！

---

## 3. 核心直觉与几何图像（Intuition First）

### 直觉一：把流体当成“会膨胀、会打转的液体”（散度与旋度）
想象一片流动的水面，每个点 $\mathbf{x}$ 处水的速度是向量 $\mathbf{F}(\mathbf{x})$：
- **散度（Divergence，$\nabla\cdot\mathbf{F}$）= 局部“水龙头”或“下水道”的强度**：
  在点 $\mathbf{x}_0$ 周围画一个极小的闭球壳。如果从球壳流出去的水量**大于**流进来的水量，说明球心藏着一个向外喷水的“**源（Source）**”，此时 $\nabla\cdot\mathbf{F}(\mathbf{x}_0) > 0$；反之若流进多于流出，说明藏着一个向内抽水的“**汇（Sink）**”，$\nabla\cdot\mathbf{F}(\mathbf{x}_0) < 0$；如果进出严格持平（如不可压缩流体），则 $\nabla\cdot\mathbf{F} = 0$（**无散场 / 螺线管场**）。
- **旋度（Curl，$\nabla\times\mathbf{F}$）= 放进水里的微型“小风车”怎么转**：
  把一个极小的十字浆叶风车丢在点 $\mathbf{x}_0$（轴心固定、叶片自由转动）。如果风车顺着水流打转，说明流场在该点存在**局部涡旋**！在 3D 空间里，旋度向量 $\nabla\times\mathbf{F}$ 的**方向**按右手定则指向小风车的旋转轴，**模长**恰好等于风车角速度的两倍（$2\|\boldsymbol{\omega}\|$）；若小风车纹丝不动，则 $\nabla\times\mathbf{F}=\mathbf{0}$（**无旋场**）。

### 直觉二：拉普拉斯算子 $\Delta u$ 就是“周围邻居的平均值减去你自己”
很多读者把拉普拉斯算子 $\Delta u = \frac{\partial^2 u}{\partial x_1^2} + \cdots + \frac{\partial^2 u}{\partial x_n^2}$ 当成枯燥的二阶偏导之和，结果看到热传导方程 $\partial_t u = D\Delta u$ 或图拉普拉斯 $\mathbf{L}=\mathbf{D}-\mathbf{A}$（第 55 章）时完全摸不着头脑。
其实它的几何本质直白得惊人！回忆一维二阶导数的中心差分：
$$u''(x_0) = \lim_{h\to 0}\frac{u(x_0+h) + u(x_0-h) - 2u(x_0)}{h^2} = \lim_{h\to 0}\frac{2}{h^2}\left(\frac{u(x_0+h)+u(x_0-h)}{2} - u(x_0)\right)$$
括号里正是**左右两个邻居的平均值减去中心点自身的值**！推广到 $n$ 维球面 $S_r(\mathbf{x}_0)$（下节 4.2 将严格证明）：
$$\Delta u(\mathbf{x}_0) \;=\; \lim_{r\to 0^+} \frac{2n}{r^2}\Big(\bar{u}_{S_r}(\mathbf{x}_0) - u(\mathbf{x}_0)\Big)$$
一秒读懂正负号：
- **你在山谷底部（局部极小）**：周围邻居全比你高 $\implies \bar{u}_{S_r} > u(\mathbf{x}_0) \implies \mathbf{\Delta u(\mathbf{x}_0) > 0}$！
- **你在山峰顶端（局部极大）**：周围邻居全比你低 $\implies \bar{u}_{S_r} < u(\mathbf{x}_0) \implies \mathbf{\Delta u(\mathbf{x}_0) < 0}$！
- **你的值恰好等于周围一圈邻居的平均值（张紧的肥皂膜、稳态温度场）**：$\mathbf{\Delta u \equiv 0}$（**调和函数**）！
难怪热传导方程写成 $\frac{\partial u}{\partial t} = D\Delta u$（第 26 章）——邻居比你热（$\Delta u > 0$），你就升温（$\partial_t u > 0$）；邻居比你冷（$\Delta u < 0$），你就降温（$\partial_t u < 0$）！

### 直觉三：相邻细胞的“内部账单两两抵消”（格林与高斯散度定理）
把一块区域 $\Omega$ 像蜂巢一样切成成千上万个微小的正方体小房间。
统计**所有小房间**净流出水量之和 $\sum_k (\nabla\cdot\mathbf{F}_k)\Delta V_k$：
- 只要两个小房间紧挨着共享一面**内部隔墙**，从左边房间**流出**这面墙的水量，一滴不差正好是右边房间**流入**这面墙的水量（一正一负，精确抵消为 $0$！）；
- 唯一找不到邻居抵消的墙面，全都是紧贴着最外层大门的**外边界 $\partial\Omega$**！

因此，所有内部小水龙头的总产水量 $\int_\Omega \nabla\cdot\mathbf{F}\,d\mathbf{x}$，必然分毫不差地等于从最外层总边界流出的总水量 $\int_{\partial\Omega}\mathbf{F}\cdot\mathbf{n}\,dS$！二维格林公式（内部小风车相邻边反向抵消，只剩外圈大环流）也是分毫不差的同一套逻辑！

---

## 4. 严谨定义、核心定理与无跳步推导（Rigorous Core）

### 4.1 标量场、向量场与曲线/曲面积分基础

设 $\Omega \subseteq \mathbb{R}^n$ 为开集。
- **标量场（Scalar Field）**：给空间每点赋予一个实数的函数 $u: \Omega \to \mathbb{R}$；
- **向量场（Vector Field）**：给空间每点赋予一个向量的映射 $\mathbf{F}: \Omega \to \mathbb{R}^n$，分量记作 $\mathbf{F}(\mathbf{x}) = (F_1(\mathbf{x}), \dots, F_n(\mathbf{x}))^\top$。

#### 1. 两类曲线积分与保守场基本定理
设 $\gamma: [a, b] \to \Omega$ 是一条分段 $C^1$ 参数化曲线（图像记作 $C$），切速度向量为 $\gamma'(t)$，弧长微元为 $ds := \|\gamma'(t)\|_2\,dt$：
1. **第一型（标量/弧长）曲线积分**：把标量密度 $f$ 沿曲线长度累加（与参数方向无关）：
   $$\int_C f\,ds \;:=\; \int_a^b f(\gamma(t))\,\|\gamma'(t)\|_2\,dt$$
2. **第二型（向量/做功环流）曲线积分**：把向量场 $\mathbf{F}$ 在曲线切线方向上的投影累加（**依赖曲线定向**，反向曲线 $-C$ 使积分变号）：
   $$\int_C \mathbf{F}\cdot d\mathbf{r} \;:=\; \int_a^b \mathbf{F}(\gamma(t))\cdot \gamma'(t)\,dt \;=\; \int_C \sum_{i=1}^n F_i\,dx_i \tag{22.1}$$
   当 $C$ 是闭曲线（$\gamma(a)=\gamma(b)$）时，常记作环流积分 $\oint_C \mathbf{F}\cdot d\mathbf{r}$。

**定义 22.1（保守向量场与势函数）**
若存在 $C^1$ 标量场 $\varphi: \Omega \to \mathbb{R}$ 使得 $\mathbf{F}(\mathbf{x}) = \nabla\varphi(\mathbf{x})$ 在 $\Omega$ 上处处成立，则称 $\mathbf{F}$ 为 $\Omega$ 上的**保守向量场（Conservative Vector Field / Gradient Field）**，$\varphi$ 称为其**势函数（Potential Function）**。

**定理 22.1（曲线积分基本定理 / 梯度定理）**
设 $\varphi \in C^1(\Omega)$，$\gamma: [a, b] \to \Omega$ 为任意分段 $C^1$ 曲线，则：
$$\int_\gamma \nabla\varphi\cdot d\mathbf{r} \;=\; \varphi(\gamma(b)) - \varphi(\gamma(a)) \tag{22.2}$$
**【无跳步 2 行证明】**
记复合一元函数 $h(t) := \varphi(\gamma(t))$。由第 20 章多元链式法则，$h'(t) = \nabla\varphi(\gamma(t))\cdot\gamma'(t)$（在每段光滑区间上连续）。由第 08 章微积分基本定理（FTC II）分段累加相消：
$$\int_\gamma \nabla\varphi\cdot d\mathbf{r} = \int_a^b \nabla\varphi(\gamma(t))\cdot\gamma'(t)\,dt = \int_a^b h'(t)\,dt = h(b) - h(a) = \varphi(\gamma(b)) - \varphi(\gamma(a))$$
证毕！$\blacksquare$

> **推论（保守场的等价刻画与拓扑陷阱）**：
> 对开连通域 $\Omega$ 上的连续向量场 $\mathbf{F}$，下面三条严格等价：（i）$\mathbf{F}=\nabla\varphi$ 是保守场；（ii）曲线积分与路径无关（仅依赖起终点）；（iii）沿 $\Omega$ 内任意分段光滑闭曲线的环流 $\oint_C \mathbf{F}\cdot d\mathbf{r} = 0$。
> 若 $\mathbf{F} \in C^1(\Omega)$ 是保守场，则由第 20 章 Schwarz 混合偏导对称定理，必然满足**交叉偏导对称（无旋）必要条件**：
> $$\frac{\partial F_i}{\partial x_j} = \frac{\partial^2 \varphi}{\partial x_j\partial x_i} = \frac{\partial^2 \varphi}{\partial x_i\partial x_j} = \frac{\partial F_j}{\partial x_i} \qquad (\forall\, i, j)$$
> ⚠️ **易错陷阱 1（单连通性绝不能省！）**：反过来，“无旋 $\implies$ 保守场”**必须要求区域 $\Omega$ 是单连通的（Simply Connected，即区域内任何闭曲线都能在区域内连续收缩成一个点，中间没有贯穿的“洞”）**！一旦 $\Omega$ 挖去一个点（如例题 22.1 的 $\mathbb{R}^2\setminus\{\mathbf{0}\}$），哪怕处处无旋，环流依然可以非零，势函数 $\varphi$ 在整个 $\Omega$ 上根本不存在！

---

#### 2. 参数化曲面与两类曲面积分（通量）
设 $S \subset \mathbb{R}^3$ 是由 $C^1$ 正则参数化 $\mathbf{r}: D \subset \mathbb{R}^2 \to \mathbb{R}^3$（$(u,v)\mapsto \mathbf{r}(u,v)$）给出的光滑曲面，两个切向量 $\mathbf{r}_u := \frac{\partial\mathbf{r}}{\partial u}$ 与 $\mathbf{r}_v := \frac{\partial\mathbf{r}}{\partial v}$ 线性无关（即叉积 $\mathbf{r}_u\times\mathbf{r}_v \neq \mathbf{0}$）。
小网格 $[u, u+\Delta u]\times[v, v+\Delta v]$ 映成曲面上的微小切平行四边形，其面积为 $\|\mathbf{r}_u\times\mathbf{r}_v\|_2\,\Delta u\Delta v$，从而定义**面积微元** $dS := \|\mathbf{r}_u\times\mathbf{r}_v\|_2\,du\,dv$ 与**单位法向量** $\mathbf{n} := \pm\frac{\mathbf{r}_u\times\mathbf{r}_v}{\|\mathbf{r}_u\times\mathbf{r}_v\|_2}$（对封闭曲面的边界 $\partial\Omega$，全书统一规定 $\mathbf{n}$ 指向区域 $\Omega$ 的**外部**，即**外单位法向量 Outward Unit Normal**）：
1. **第一型（标量/面积）曲面积分**：
   $$\iint_S f\,dS \;:=\; \iint_D f(\mathbf{r}(u,v))\,\|\mathbf{r}_u\times\mathbf{r}_v\|_2\,du\,dv$$
2. **第二型（向量/通量 Flux）曲面积分**：把向量场 $\mathbf{F}$ 垂直穿过曲面的法向分量 $\mathbf{F}\cdot\mathbf{n}$ 累加：
   $$\iint_S \mathbf{F}\cdot\mathbf{n}\,dS \;=\; \iint_S \mathbf{F}\cdot d\mathbf{S} \;:=\; \pm\iint_D \mathbf{F}(\mathbf{r}(u,v))\cdot(\mathbf{r}_u\times\mathbf{r}_v)\,du\,dv \tag{22.3}$$
   （高维 $\mathbb{R}^n$ 中 $(n-1)$ 维超曲面 $\partial\Omega$ 上的通量 $\int_{\partial\Omega}\mathbf{F}\cdot\mathbf{n}\,dS$ 定义完全平行，其中面积微元为 $\sqrt{\det(\mathbf{J}_{\mathbf{r}}^\top\mathbf{J}_{\mathbf{r}})}\,du_1\cdots du_{n-1}$，即 Gram 行列式平方根！）

---

### 4.2 散度、旋度、拉普拉斯算子与核心微分恒等式

引入形式向量微分算符 **Nabla（Del）算子** $\nabla := \left(\frac{\partial}{\partial x_1}, \frac{\partial}{\partial x_2}, \dots, \frac{\partial}{\partial x_n}\right)^\top$。

**定义 22.2（三大核心向量微分算子）**
1. **散度（Divergence）**：对 $C^1$ 向量场 $\mathbf{F}: \Omega \subseteq \mathbb{R}^n \to \mathbb{R}^n$，定义标量场
   $$\mathrm{div}\,\mathbf{F} \;:=\; \nabla\cdot\mathbf{F} \;:=\; \sum_{i=1}^n \frac{\partial F_i}{\partial x_i} \;=\; \mathrm{tr}\big(\mathbf{J}_{\mathbf{F}}(\mathbf{x})\big) \tag{22.4}$$
   （注意这把散度和第 20 章的雅可比矩阵紧密连了起来：$\nabla\cdot\mathbf{F}$ 正是雅可比矩阵的**迹**！）
2. **旋度（Curl）**：
   - 在 **3D 空间**（$n=3$）中，对 $C^1$ 向量场 $\mathbf{F}=(F_1, F_2, F_3)^\top$，定义向量场（按形式 $3\times 3$ 行列式记忆，展开时算符必须作用在函数左侧！）：
     $$\mathrm{curl}\,\mathbf{F} \;:=\; \nabla\times\mathbf{F} \;:=\; \det\begin{bmatrix}\mathbf{e}_1 & \mathbf{e}_2 & \mathbf{e}_3 \\ \frac{\partial}{\partial x_1} & \frac{\partial}{\partial x_2} & \frac{\partial}{\partial x_3} \\ F_1 & F_2 & F_3\end{bmatrix} = \begin{bmatrix} \frac{\partial F_3}{\partial x_2} - \frac{\partial F_2}{\partial x_3} \\ \frac{\partial F_1}{\partial x_3} - \frac{\partial F_3}{\partial x_1} \\ \frac{\partial F_2}{\partial x_1} - \frac{\partial F_1}{\partial x_2} \end{bmatrix} \tag{22.5}$$
     注意：雅可比矩阵的反对称部 $\frac{1}{2}(\mathbf{J}_{\mathbf{F}}-\mathbf{J}_{\mathbf{F}}^\top)$ 恰好包含了旋度的三个独立分量（一般 $n$ 维下旋度推广为反对称二阶张量 / 外微分 2-形式）！
   - 在 **2D 平面**（$n=2$）中，把 $\mathbf{F}=(F_1, F_2, 0)^\top$ 嵌进三维后，旋度只剩第 3 分量，称为 **2D 标量旋度**：$\mathrm{curl}_{2\mathrm{D}}\,\mathbf{F} := \frac{\partial F_2}{\partial x} - \frac{\partial F_1}{\partial y}$。
3. **拉普拉斯算子（Laplacian）**：对 $C^2$ 标量场 $u: \Omega \subseteq \mathbb{R}^n \to \mathbb{R}$，定义其梯度的散度：
   $$\Delta u \;:=\; \nabla^2 u \;:=\; \nabla\cdot(\nabla u) \;=\; \sum_{i=1}^n \frac{\partial^2 u}{\partial x_i^2} \;=\; \mathrm{tr}\big(\mathbf{H}_u(\mathbf{x})\big) \tag{22.6}$$
   满足 $\Delta u \equiv 0$ 的 $C^2$ 函数称为**调和函数（Harmonic Function）**。

#### 核心微分恒等式（零跳步逐条核验）
设 $u, v \in C^2(\Omega)$，$\mathbf{F} \in C^2(\Omega; \mathbb{R}^n)$（涉旋度时取 $n=3$）：
1. **标量-向量乘积散度法则**（一维乘积求导直推，**高维分部积分的发动机**！）：
   $$\nabla\cdot(u\mathbf{F}) = \sum_{i=1}^n \frac{\partial(u F_i)}{\partial x_i} = \sum_{i=1}^n \left(\frac{\partial u}{\partial x_i}F_i + u\frac{\partial F_i}{\partial x_i}\right) = \nabla u\cdot\mathbf{F} + u\,(\nabla\cdot\mathbf{F}) \tag{22.7}$$
2. **拉普拉斯乘积法则**：对式（22.7）取 $\mathbf{F} = \nabla v$，即得
   $$\Delta(uv) = \nabla\cdot\big(v\nabla u + u\nabla v\big) = v\Delta u + 2\nabla u\cdot\nabla v + u\Delta v$$
3. **两大基本零恒等式**（第 20 章 Schwarz 混合偏导对称定理的直接结晶！）：
   - **梯度场必无旋**：$\nabla\times(\nabla u) \equiv \mathbf{0}$（例如第 1 分量为 $\frac{\partial^2 u}{\partial y\partial z} - \frac{\partial^2 u}{\partial z\partial y} = 0$，其余两分量轮换同理）；
   - **旋度场必无散**：$\nabla\cdot(\nabla\times\mathbf{F}) \equiv 0$（直接展开六项混合二阶偏导两两正负精准抵消：$\left(\frac{\partial^2 F_3}{\partial x\partial y}-\frac{\partial^2 F_3}{\partial y\partial x}\right)+\left(\frac{\partial^2 F_1}{\partial y\partial z}-\frac{\partial^2 F_1}{\partial z\partial y}\right)+\left(\frac{\partial^2 F_2}{\partial z\partial x}-\frac{\partial^2 F_2}{\partial x\partial z}\right) = 0$！）。

> ⚠️ **易错陷阱 2（$\nabla$ 不是普通数字向量，不可随意交换顺序！）**
> $\nabla\cdot\mathbf{F}$ 与 $\mathbf{F}\cdot\nabla$ 是完全不同的东西：前者是**标量函数** $\sum_i \frac{\partial F_i}{\partial x_i}$，后者是一个**方向微分算子** $\sum_i F_i\frac{\partial}{\partial x_i}$！同理，在论文里看到 $\nabla^2 u$ 时，务必结合上下文区分它是**拉普拉斯标量 $\Delta u = \mathrm{tr}(\mathbf{H}_u)$**（物理/PDE 惯例，见 `NOTATION.md` 第 3 节）还是**海森矩阵 $\mathbf{H}_u$**（最优化论文极高频惯例！全书为绝不混淆，拉普拉斯统一写作 $\Delta u$，海森矩阵写作 $\mathbf{H}_u$ 或明确标明 $\nabla^2 u \in \mathbb{S}^n$）。

---

#### 严格证明：拉普拉斯算子的“球面邻域均值偏差”定理

**定理 22.2（拉普拉斯算子的球面均值极限刻画）**
设 $u \in C^2(\Omega)$，$\mathbf{x}_0 \in \Omega$。记以 $\mathbf{x}_0$ 为心、半径 $r > 0$ 的超球面 $S_r(\mathbf{x}_0) := \{\mathbf{x}\in\mathbb{R}^n : \|\mathbf{x}-\mathbf{x}_0\|_2 = r\}$ 上 $u$ 的球面平均值：
$$\bar{u}_{S_r}(\mathbf{x}_0) \;:=\; \frac{1}{S_{n-1}(1)}\int_{S^{n-1}} u(\mathbf{x}_0 + r\boldsymbol{\xi})\,dS(\boldsymbol{\xi})$$
则必有精确极限：
$$\lim_{r\to 0^+} \frac{2n}{r^2}\Big(\bar{u}_{S_r}(\mathbf{x}_0) - u(\mathbf{x}_0)\Big) \;=\; \Delta u(\mathbf{x}_0) \tag{22.8}$$

**【无跳步完整证明】**
对单位方向向量 $\boldsymbol{\xi} \in S^{n-1}$（$\|\boldsymbol{\xi}\|_2 = 1$），把 $u(\mathbf{x}_0 + r\boldsymbol{\xi})$ 在 $\mathbf{x}_0$ 处作**第 20 章二阶 Peano 泰勒展开**：
$$u(\mathbf{x}_0 + r\boldsymbol{\xi}) - u(\mathbf{x}_0) \;=\; r\,\nabla u(\mathbf{x}_0)^\top\boldsymbol{\xi} + \frac{r^2}{2}\boldsymbol{\xi}^\top\mathbf{H}_u(\mathbf{x}_0)\boldsymbol{\xi} + R(r, \boldsymbol{\xi})$$
其中由 $u\in C^2$ 及紧球面 $S^{n-1}$ 的一致连续性，余项满足 $\sup_{\boldsymbol{\xi}\in S^{n-1}} |R(r,\boldsymbol{\xi})| = o(r^2)$。
现在对 $\boldsymbol{\xi}\in S^{n-1}$ 两边取球面平均 $\frac{1}{S_{n-1}(1)}\int_{S^{n-1}}(\cdots)\,dS(\boldsymbol{\xi})$，逐项精确计算三个球面对称积分：
1. **一阶项积分为 $0$**：因球面关于原点中心对称（$\boldsymbol{\xi}\mapsto -\boldsymbol{\xi}$ 保持测度不变），每个坐标 $\xi_i$ 是奇函数，故 $\int_{S^{n-1}}\xi_i\,dS(\boldsymbol{\xi}) = 0 \implies \int_{S^{n-1}}\nabla u(\mathbf{x}_0)^\top\boldsymbol{\xi}\,dS(\boldsymbol{\xi}) = 0$！
2. **二阶交叉项积分为 $0$**：当 $i \neq j$ 时，令反射变换将第 $i$ 坐标反号（$\xi_i \mapsto -\xi_i$，其余坐标不变），该正交反射保球面面积，而被积函数 $\xi_i\xi_j$ 变号，故 $\int_{S^{n-1}} \xi_i\xi_j\,dS(\boldsymbol{\xi}) = 0$！
3. **二阶对角项精确等于 $\frac{1}{n}$**：由坐标轮换对称性，所有 $\int_{S^{n-1}}\xi_i^2\,dS(\boldsymbol{\xi})$（$i=1,\dots,n$）全部相等；而它们的总和满足 $\sum_{i=1}^n \xi_i^2 \equiv 1$，于是：
   $$n\cdot\frac{1}{S_{n-1}(1)}\int_{S^{n-1}} \xi_i^2\,dS(\boldsymbol{\xi}) = \frac{1}{S_{n-1}(1)}\int_{S^{n-1}} \left(\sum_{k=1}^n \xi_k^2\right) dS(\boldsymbol{\xi}) = 1 \;\implies\; \frac{1}{S_{n-1}(1)}\int_{S^{n-1}}\xi_i^2\,dS(\boldsymbol{\xi}) = \frac{1}{n}$$
把这三条代入二阶项 $\sum_{i,j}(\mathbf{H}_u)_{ij}\xi_i\xi_j$，所有交叉项阵亡、对角项系数全为 $\frac{1}{n}$：
$$\bar{u}_{S_r}(\mathbf{x}_0) - u(\mathbf{x}_0) \;=\; 0 + \frac{r^2}{2}\sum_{i=1}^n (\mathbf{H}_u(\mathbf{x}_0))_{ii}\cdot\frac{1}{n} + o(r^2) \;=\; \frac{r^2}{2n}\,\Delta u(\mathbf{x}_0) + o(r^2)$$
两边同乘 $\frac{2n}{r^2}$ 并令 $r\to 0^+$，立得式（22.8）！$\blacksquare$

> **附：极坐标与球坐标下的拉普拉斯算子（高频工具，呼应第 20 章练习 3）**
> - **2D 极坐标 $(r,\theta)$**：$\displaystyle\Delta u = \frac{\partial^2 u}{\partial r^2} + \frac{1}{r}\frac{\partial u}{\partial r} + \frac{1}{r^2}\frac{\partial^2 u}{\partial \theta^2} = \frac{1}{r}\frac{\partial}{\partial r}\!\left(r\frac{\partial u}{\partial r}\right) + \frac{1}{r^2}\frac{\partial^2 u}{\partial \theta^2}$；
> - **$n$ 维径向函数 $u(\mathbf{x}) = \psi(r)$（$r=\|\mathbf{x}\|_2$）**：因 $\frac{\partial r}{\partial x_i}=\frac{x_i}{r}$ 且 $\frac{\partial^2 r}{\partial x_i^2}=\frac{r^2-x_i^2}{r^3}$，由链式法则直接累加 $i=1,\dots,n$ 得超实用径向拉普拉斯公式：
>   $$\Delta \psi(r) \;=\; \psi''(r) + \frac{n-1}{r}\,\psi'(r) \;=\; \frac{1}{r^{n-1}}\frac{d}{dr}\!\left(r^{n-1}\psi'(r)\right) \tag{22.9}$$
>   立刻令 $\Delta\psi(r) = 0$ 解出所有**径向调和函数**（即 $n$ 维牛顿/库仑势基本解！）：$r^{n-1}\psi'(r) = C \implies \psi(r) \propto \ln r$（$n=2$）或 $\psi(r) \propto r^{2-n}$（$n \ge 3$）！

---

### 4.3 格林公式与 Kelvin-Stokes 定理

**定理 22.3（格林公式，Green's Theorem）**
设 $D \subset \mathbb{R}^2$ 是有界闭区域，其边界 $\partial D$ 由有限条分段光滑的简单闭曲线组成，且赋予**正向定向（Positive Orientation）**：沿着边界行走时，区域 $D$ 始终位于你的**左手侧**（即外边界逆时针，内部挖孔边界顺时针）。若向量场 $\mathbf{F}=(P, Q)^\top \in C^1(U)$（$U \supseteq D$ 为开集），则：
$$\oint_{\partial D} (P\,dx + Q\,dy) \;=\; \iint_D \left(\frac{\partial Q}{\partial x} - \frac{\partial P}{\partial y}\right) dx\,dy \tag{22.10}$$

**【无跳步完整证明（$x$-简单且 $y$-简单区域）】**
只需分别证明两条独立等式：
$$\text{(I) }\;\oint_{\partial D} P\,dx = -\iint_D \frac{\partial P}{\partial y}\,dx\,dy, \qquad \text{(II) }\;\oint_{\partial D} Q\,dy = +\iint_D \frac{\partial Q}{\partial x}\,dx\,dy$$
两者相加立得式（22.10）！我们来无跳步证明 (I)（设 $D$ 为 $y$-简单区域：$D = \{(x,y): a\le x\le b,\; g_1(x)\le y\le g_2(x)\}$，其中 $g_1, g_2\in C^1[a,b]$）：
1. **计算右端二重积分**（调用第 21 章 Fubini 定理与第 08 章 FTC II）：
   $$-\iint_D \frac{\partial P}{\partial y}\,dx\,dy = -\int_a^b \left(\int_{g_1(x)}^{g_2(x)} \frac{\partial P}{\partial y}(x,y)\,dy\right)dx = -\int_a^b \Big[P(x, g_2(x)) - P(x, g_1(x))\Big]\,dx$$
2. **拆解左端逆时针边界环流 $\partial D = C_{\text{下}} \cup C_{\text{右}} \cup C_{\text{上}} \cup C_{\text{左}}$**：
   - 在左右两条竖直边 $C_{\text{右}}$（$x\equiv b$）与 $C_{\text{左}}$（$x\equiv a$）上，$dx = 0$，故 $\int_{C_{\text{右}}} P\,dx = \int_{C_{\text{左}}} P\,dx = 0$！
   - 在底边 $C_{\text{下}}$ 上，逆时针方向是从 $x=a$ 走到 $x=b$（参数化 $(x, g_1(x))$），贡献 $+\int_a^b P(x, g_1(x))\,dx$；
   - 在顶边 $C_{\text{上}}$ 上，逆时针方向是从 $x=b$ **反向**走到 $x=a$（参数化 $(x, g_2(x))$ 倒着走），贡献 $\int_b^a P(x, g_2(x))\,dx = -\int_a^b P(x, g_2(x))\,dx$！
   四段相加得 $\oint_{\partial D} P\,dx = \int_a^b [P(x, g_1(x)) - P(x, g_2(x))]\,dx$，与右端**一字不差完全相等**！
3. 同理把 $D$ 写成 $x$-简单区域 $c\le y\le d,\; h_1(y)\le x\le h_2(y)$（此时右边界向上 $dy>0$、左边界向下 $dy<0$），完全对称证得 (II)！
4. **推广到一般区域与复连通挖孔域**：用有限条内部辅助割线把复杂区域（甚至带洞区域！）切成若干既 $x$-简单又 $y$-简单的子块。对所有子块套用格林公式后求和——**每条内部辅助割线恰好被相邻两块一去一回反向走过两次，曲线积分精准抵消为 $0$**，剩下的正好是外边界逆时针 + 内洞边界顺时针的总正向边界积分！$\blacksquare$

> **格林公式的三大神奇副产品**：
> 1. **环流算面积**：取 $P = -\frac{y}{2},\; Q = \frac{x}{2}$（满足 $\frac{\partial Q}{\partial x}-\frac{\partial P}{\partial y} \equiv 1$），得任意平面域面积的边界公式 $\mathrm{Area}(D) = \frac{1}{2}\oint_{\partial D}(x\,dy - y\,dx)$；
> 2. **2D 散度定理（格林公式的法向化身）**：沿逆时针闭曲线 $C$，单位切向量是 $\mathbf{t} = (\frac{dx}{ds}, \frac{dy}{ds})^\top$，顺时针旋转 $90^\circ$ 即得外单位法向量 $\mathbf{n} = (\frac{dy}{ds}, -\frac{dx}{ds})^\top$！对向量场 $\mathbf{F}=(F_1, F_2)^\top$，外通量为 $\oint_{\partial D}\mathbf{F}\cdot\mathbf{n}\,ds = \oint_{\partial D} (F_1\,dy - F_2\,dx)$。套用式（22.10）（令 $P=-F_2,\; Q=F_1$）立刻变身**二维高斯散度定理**：
>    $$\oint_{\partial D} \mathbf{F}\cdot\mathbf{n}\,ds \;=\; \iint_D \left(\frac{\partial F_1}{\partial x} + \frac{\partial F_2}{\partial y}\right)dx\,dy \;=\; \iint_D (\nabla\cdot\mathbf{F})\,dx\,dy \tag{22.11}$$
> 3. **升维到三维弯曲曲面——Kelvin-Stokes 定理（旋度定理）**：
>    设 $S\subset\mathbb{R}^3$ 是分段光滑的有向曲面，边界曲线 $\partial S$ 按**右手定则**与曲面法向量 $\mathbf{n}$ 相容定向（右手拇指沿 $\mathbf{n}$，四指卷曲方向即 $\partial S$ 正向），$\mathbf{F}\in C^1(U; \mathbb{R}^3)$（$U\supseteq S$），则：
>    $$\oint_{\partial S} \mathbf{F}\cdot d\mathbf{r} \;=\; \iint_S (\nabla\times\mathbf{F})\cdot\mathbf{n}\,dS \tag{22.12}$$
>    （当 $S$ 压扁成 $xy$-平面上的区域 $D$ 且 $\mathbf{n}=\mathbf{e}_3$ 时，$(\nabla\times\mathbf{F})\cdot\mathbf{e}_3 = \frac{\partial F_2}{\partial x}-\frac{\partial F_1}{\partial y}$，Kelvin-Stokes 定理瞬间退化为格林公式！）

---

### 4.4 高斯散度定理（Gauss Divergence Theorem，一般 $n$ 维）

现在迎来全章最具统治力的核心定理——它在 $n$ 维任意欧氏空间中全部成立，是连续性方程、热传导方程、Fokker-Planck 方程与高维分部积分的绝对母定理！

**定理 22.4（高斯散度定理 / Ostrogradsky-Gauss 定理）**
设 $\Omega \subset \mathbb{R}^n$ 为有界开区域，其边界 $\partial\Omega$ 分段 $C^1$ 光滑，记 $\mathbf{n} = (n_1,\dots,n_n)^\top$ 为 $\partial\Omega$ 上指向 $\Omega$ 外部的单位外法向量。若向量场 $\mathbf{F} = (F_1,\dots,F_n)^\top \in C^1(\overline{\Omega}; \mathbb{R}^n)$，则：
$$\int_\Omega (\nabla\cdot\mathbf{F})\,d\mathbf{x} \;=\; \int_{\partial\Omega} (\mathbf{F}\cdot\mathbf{n})\,dS \tag{22.13}$$

#### 公式（22.13）符号解剖表

| 符号 | 几何与分析含义 |
| :--- | :--- |
| $\Omega \subset \mathbb{R}^n$ | 有界开区域（积分维数为 $n$ 维体积） |
| $\partial\Omega$ | $\Omega$ 的 $(n-1)$ 维封闭边界超曲面 |
| $\mathbf{n}(\mathbf{x}) \in S^{n-1}$ | 边界点 $\mathbf{x}\in\partial\Omega$ 处指向 $\Omega$ **外部**的单位法向量 |
| $\nabla\cdot\mathbf{F} = \sum_{i=1}^n \frac{\partial F_i}{\partial x_i}$ | 向量场在内部每点的局部散度（净发散率） |
| $\mathbf{F}\cdot\mathbf{n}\,dS$ | 向量场穿过边界微元 $dS$ 向外流出的局部通量 |

**【无跳步完整证明（简单区域分解法）】**
按分量拆开式（22.13），只需对每个坐标方向 $k \in \{1,\dots,n\}$ 单独证明分量等式：
$$\int_\Omega \frac{\partial F_k}{\partial x_k}(\mathbf{x})\,d\mathbf{x} \;=\; \int_{\partial\Omega} F_k(\mathbf{x})\,n_k(\mathbf{x})\,dS$$
把 $k = 1,\dots,n$ 全部相加立得式（22.13）！
不失一般性取 $k = n$（记前 $n-1$ 个坐标为 $\tilde{\mathbf{x}} = (x_1,\dots,x_{n-1}) \in D \subset \mathbb{R}^{n-1}$），设 $\Omega$ 沿 $x_n$ 方向是**简单区域**（复杂光滑域可借内部割面或单位分解拆为有限个简单区域之和，相邻内部割面的外法向量一正一负 $\mathbf{n}_+ = -\mathbf{n}_-$ 精确抵消！）：
$$\Omega = \big\{(\tilde{\mathbf{x}}, x_n) : \tilde{\mathbf{x}}\in D,\; g_1(\tilde{\mathbf{x}}) < x_n < g_2(\tilde{\mathbf{x}})\big\} \qquad (g_1, g_2 \in C^1(\overline{D}))$$
1. **计算左端体积分**（Fubini 定理 + FTC II）：
   $$\int_\Omega \frac{\partial F_n}{\partial x_n}\,d\mathbf{x} = \int_D \left(\int_{g_1(\tilde{\mathbf{x}})}^{g_2(\tilde{\mathbf{x}})} \frac{\partial F_n}{\partial x_n}(\tilde{\mathbf{x}}, x_n)\,dx_n\right)d\tilde{\mathbf{x}} = \int_D \Big[F_n(\tilde{\mathbf{x}}, g_2(\tilde{\mathbf{x}})) - F_n(\tilde{\mathbf{x}}, g_1(\tilde{\mathbf{x}}))\Big]\,d\tilde{\mathbf{x}}$$
2. **精确计算右端边界超曲面积分 $\partial\Omega = S_{\text{顶}} \cup S_{\text{底}} \cup S_{\text{侧}}$**：
   - **垂直柱面侧壁 $S_{\text{侧}}$**：外法向量完全水平（与 $x_n$ 轴垂直），故 $n_n \equiv 0$，侧壁对 $\int F_n n_n\,dS$ 的贡献严格为 **$0$**！
   - **顶盖 $S_{\text{顶}}$**：参数化为显式曲面 $x_n = g_2(\tilde{\mathbf{x}})$，等价于等值面 $G(\mathbf{x}) := x_n - g_2(\tilde{\mathbf{x}}) = 0$。由第 20 章梯度正交等值面定理，其**向上（指向外部）的单位外法向量**为：
     $$\mathbf{n}_{\text{顶}} = \frac{\nabla G}{\|\nabla G\|_2} = \frac{(-\nabla_{\tilde{\mathbf{x}}} g_2,\, +1)^\top}{\sqrt{1 + \|\nabla_{\tilde{\mathbf{x}}} g_2\|_2^2}} \;\implies\; n_n = \frac{+1}{\sqrt{1 + \|\nabla_{\tilde{\mathbf{x}}} g_2\|_2^2}}$$
     而显式图像超曲面的**面积微元**为（切向量组成的 Gram 矩阵是 $\mathbf{I}_{n-1} + \nabla g_2\nabla g_2^\top$，由第 13 章矩阵行列式引理其行列式恰好是 $1 + \|\nabla g_2\|_2^2$！）：
     $$dS_{\text{顶}} = \sqrt{1 + \|\nabla_{\tilde{\mathbf{x}}} g_2\|_2^2}\,d\tilde{\mathbf{x}}$$
     **最美妙的约分瞬间爆发**——$n_n$ 的分母与 $dS$ 的根号因子精确抵消：
     $$n_n\,dS_{\text{顶}} = \frac{+1}{\cancel{\sqrt{1+\|\nabla g_2\|_2^2}}}\cdot\cancel{\sqrt{1+\|\nabla g_2\|_2^2}}\,d\tilde{\mathbf{x}} = +d\tilde{\mathbf{x}}$$
     故顶盖贡献恰好为 $+\int_D F_n(\tilde{\mathbf{x}}, g_2(\tilde{\mathbf{x}}))\,d\tilde{\mathbf{x}}$！
   - **底盖 $S_{\text{底}}$**：参数化为 $x_n = g_1(\tilde{\mathbf{x}})$，但外法向量指向**下方**（$n_n < 0$），故 $\mathbf{n}_{\text{底}} = \frac{(+\nabla_{\tilde{\mathbf{x}}} g_1,\, -1)^\top}{\sqrt{1 + \|\nabla_{\tilde{\mathbf{x}}} g_1\|_2^2}}$，同样精准约分出 $n_n\,dS_{\text{底}} = -d\tilde{\mathbf{x}}$，底盖贡献恰好为 $-\int_D F_n(\tilde{\mathbf{x}}, g_1(\tilde{\mathbf{x}}))\,d\tilde{\mathbf{x}}$！
3. 三块边界相加得 $\int_{\partial\Omega} F_n n_n\,dS = \int_D [F_n(\tilde{\mathbf{x}}, g_2(\tilde{\mathbf{x}})) - F_n(\tilde{\mathbf{x}}, g_1(\tilde{\mathbf{x}}))]\,d\tilde{\mathbf{x}}$，与左端丝毫不差！$\blacksquare$

> ⚠️ **易错陷阱 3（区域内有奇点时，绝不能直接套散度定理！）**
> 定理 22.4 要求 $\mathbf{F} \in C^1(\overline{\Omega})$ 在**整个区域内部处处光滑无奇点**。若 $\mathbf{F}$ 在原点 $\mathbf{0}\in\Omega$ 爆炸（如 $n$ 维逆幂场 $\mathbf{G}(\mathbf{x}) = \mathbf{x}/\|\mathbf{x}\|_2^n$，在 $\mathbb{R}^n\setminus\{\mathbf{0}\}$ 处处有 $\nabla\cdot\mathbf{G}\equiv 0$），直接写 $\int_{\partial\Omega}\mathbf{G}\cdot\mathbf{n}\,dS = \int_\Omega 0\,d\mathbf{x} = 0$ 会铸成大错！
> **正确解法（挖球法）**：在 $\Omega$ 内部围绕奇点挖去一个极小球 $B_\varepsilon(\mathbf{0})$，在不含奇点的挖孔域 $\Omega_\varepsilon := \Omega\setminus\overline{B_\varepsilon(\mathbf{0})}$ 上合法应用散度定理，得外边界通量**恒等于**内球面通量 $\int_{S_\varepsilon}\mathbf{G}\cdot\mathbf{n}_{\text{外}}\,dS = S_{n-1}(1) \neq 0$（见例题 22.2，这也是 $n$ 维 Dirac $\delta(\mathbf{x})$ 广义散度 $\nabla\cdot(\mathbf{x}/\|\mathbf{x}\|_2^n) = S_{n-1}(1)\delta(\mathbf{x})$ 的深刻起源！）。

---

### 4.5 高维分部积分与 Green 第一、第二恒等式

现在，把第 4.2 节的乘积散度法则（22.7）$\nabla\cdot(u\mathbf{F}) = \nabla u\cdot\mathbf{F} + u(\nabla\cdot\mathbf{F})$ 直接塞进高斯散度定理（22.13），一整座现代偏微分方程与高维分析的宝库瞬间向我们敞开！

**定理 22.5（高维分部积分公式，Multivariate Integration by Parts）**
设 $\Omega \subset \mathbb{R}^n$ 为有界分段 $C^1$ 区域，外单位法向量为 $\mathbf{n} = (n_1,\dots,n_n)^\top$。
1. **标量-向量通用形式**（对任意 $u\in C^1(\overline{\Omega})$ 与 $\mathbf{F}\in C^1(\overline{\Omega};\mathbb{R}^n)$）：
   $$\int_\Omega u\,(\nabla\cdot\mathbf{F})\,d\mathbf{x} \;=\; \int_{\partial\Omega} u\,(\mathbf{F}\cdot\mathbf{n})\,dS \;-\; \int_\Omega \nabla u\cdot\mathbf{F}\,d\mathbf{x} \tag{22.14}$$
2. **单分量偏导形式**（取 $\mathbf{F} = v\mathbf{e}_i$，对任意 $u, v\in C^1(\overline{\Omega})$）：
   $$\int_\Omega u\,\frac{\partial v}{\partial x_i}\,d\mathbf{x} \;=\; \int_{\partial\Omega} u\,v\,n_i\,dS \;-\; \int_\Omega \frac{\partial u}{\partial x_i}\,v\,d\mathbf{x} \tag{22.15}$$
3. **全空间无边界推论（概率与 PDE 论文每日必用！）**：
   若 $\Omega = \mathbb{R}^n$，且 $u\mathbf{F}$ 在无穷远处快速衰减（严格条件：存在半径序列 $R_k\to\infty$ 使 $\int_{S_{R_k}} |u|\|\mathbf{F}\|_2\,dS \to 0$，例如 $u$ 具紧支集 $C_c^\infty(\mathbb{R}^n)$ 或 $\mathbf{F}$ 含高斯因子 $e^{-\frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{x}}$ 而 $u$ 多项式增长），且右端与左端绝对可积，则边界项在 $R_k\to\infty$ 彻底归零，得极简**无边界高维分部积分**：
   $$\int_{\mathbb{R}^n} u\,(\nabla\cdot\mathbf{F})\,d\mathbf{x} \;=\; -\int_{\mathbb{R}^n} \nabla u\cdot\mathbf{F}\,d\mathbf{x} \tag{22.16}$$

**【证明】**
由式（22.7）得 $u(\nabla\cdot\mathbf{F}) = \nabla\cdot(u\mathbf{F}) - \nabla u\cdot\mathbf{F}$，两边在 $\Omega$ 上积分并对第一项直接套用高斯散度定理（22.13），立得式（22.14）！取 $\mathbf{F}=v\mathbf{e}_i$ 立得（22.15）；在球体 $B_{R_k}(\mathbf{0})$ 上应用（22.14）再令 $R_k\to\infty$ 即得（22.16）。$\blacksquare$

---

**定理 22.6（Green 第一恒等式与 Green 第二恒等式）**
记沿外法向 $\mathbf{n}$ 的方向导数（称为**外法向导数 Normal Derivative**）为 $\dfrac{\partial v}{\partial n} := \nabla v\cdot\mathbf{n}$。对任意 $u, v \in C^2(\overline{\Omega})$：
1. **Green 第一恒等式（Green's First Identity）**：在式（22.14）中令 $\mathbf{F} = \nabla v$（于是 $\nabla\cdot\mathbf{F} = \Delta v$ 且 $\mathbf{F}\cdot\mathbf{n} = \frac{\partial v}{\partial n}$）：
   $$\int_\Omega u\,\Delta v\,d\mathbf{x} \;=\; \int_{\partial\Omega} u\,\frac{\partial v}{\partial n}\,dS \;-\; \int_\Omega \nabla u\cdot\nabla v\,d\mathbf{x} \tag{22.17}$$
2. **Green 第二恒等式（Green's Second Identity）**：交换式（22.17）中 $u$ 与 $v$ 的位置并两式相减，对称项 $\int_\Omega \nabla u\cdot\nabla v\,d\mathbf{x}$ 精准抵消：
   $$\int_\Omega \big(u\,\Delta v - v\,\Delta u\big)\,d\mathbf{x} \;=\; \int_{\partial\Omega} \left(u\,\frac{\partial v}{\partial n} - v\,\frac{\partial u}{\partial n}\right)dS \tag{22.18}$$

> **这两条恒等式背后震撼人心的深层算子意义（提前打通第 26、31、55 章！）**：
> - **为什么论文常写“负拉普拉斯算子 $-\Delta$ 是半正定的”？**
>   在 Green 第一恒等式（22.17）中取 $v = u$ 且设 $u|_{\partial\Omega} = 0$（或在全空间快速衰减），移项立刻得到：
>   $$\langle u,\, -\Delta u \rangle_{L^2} \;=\; \int_\Omega u\,(-\Delta u)\,d\mathbf{x} \;=\; \int_\Omega \|\nabla u\|_2^2\,d\mathbf{x} \;\ge\; 0$$
>   右端的 $\mathcal{E}[u] := \frac{1}{2}\int_\Omega \|\nabla u\|_2^2\,d\mathbf{x}$ 称为 **Dirichlet 能量（Dirichlet Energy）**！这就把高维连续偏微分算子 $-\Delta$ 与第 16 章的正定矩阵（$\mathbf{x}^\top\mathbf{A}\mathbf{x}\ge 0$）以及第 55 章的图拉普拉斯矩阵（$\mathbf{x}^\top\mathbf{L}\mathbf{x}=\sum w_{ij}(x_i-x_j)^2 \ge 0$）彻底打通成了同一个数学灵魂！
> - **为什么拉普拉斯算子 $\Delta$ 是“对称（形式自伴）算子”？**
>   在 Green 第二恒等式（22.18）中若 $u, v$ 在边界 $\partial\Omega$ 上同为零（或法向导数为零、或在无穷远快速衰减），右端归零，即得 $\langle u, \Delta v\rangle_{L^2} = \langle \Delta u, v\rangle_{L^2}$——正如有限维里的对称矩阵 $\mathbf{u}^\top(\mathbf{A}\mathbf{v}) = (\mathbf{A}\mathbf{u})^\top\mathbf{v}$！

---

#### 向量分析大一统全景表（全部都是“内部导数累加 = 边界账单”！）

| 定理名称 | 内部区域 $\Omega$（维数） | 边界 $\partial\Omega$（维数） | 核心公式 |
| :--- | :--- | :--- | :--- |
| **微积分基本定理（Ch 08）** | 区间 $[a,b]$（1D） | 两端点 $\{a,b\}$（0D） | $\displaystyle\int_a^b f'(x)\,dx = f(b) - f(a)$ |
| **曲线积分基本定理（22.2）** | 曲线 $C$（1D） | 起点与终点（0D） | $\displaystyle\int_C \nabla\varphi\cdot d\mathbf{r} = \varphi(B)-\varphi(A)$ |
| **格林公式（22.10）** | 平面区域 $D$（2D） | 闭曲线 $\partial D$（1D） | $\displaystyle\iint_D (\partial_x Q - \partial_y P)\,dx\,dy = \oint_{\partial D} (P\,dx+Q\,dy)$ |
| **Kelvin-Stokes 定理（22.12）** | 3D 曲面 $S$（2D） | 空间闭曲线 $\partial S$（1D） | $\displaystyle\iint_S (\nabla\times\mathbf{F})\cdot\mathbf{n}\,dS = \oint_{\partial S}\mathbf{F}\cdot d\mathbf{r}$ |
| **高斯散度定理（22.13）** | $n$ 维区域 $\Omega$（$n$D） | $(n-1)$ 维闭超曲面 $\partial\Omega$ | $\displaystyle\int_\Omega (\nabla\cdot\mathbf{F})\,d\mathbf{x} = \int_{\partial\Omega} (\mathbf{F}\cdot\mathbf{n})\,dS$ |

（在第 56 章微分几何中，你会看到这五条跨越 1D 到 $n$D 的宏伟定理全都可以浓缩成外微分的**一条终极方程**：广义 Stokes 定理 $\int_\Omega d\omega = \int_{\partial\Omega}\omega$！）

---

## 5. 经典手算例题精讲（Worked Examples）

### 例题 22.1（挖孔平面的反直觉环流与复连通格林公式）
考察定义在挖孔平面 $\Omega = \mathbb{R}^2 \setminus \{\mathbf{0}\}$ 上的二维向量场
$$\mathbf{F}(x, y) = \begin{bmatrix} P(x,y) \\ Q(x,y) \end{bmatrix} = \begin{bmatrix} -\dfrac{y}{x^2+y^2} \\[8pt] \dfrac{x}{x^2+y^2} \end{bmatrix}$$
1. 证明在 $\Omega$ 内处处满足 $\frac{\partial Q}{\partial x} - \frac{\partial P}{\partial y} \equiv 0$（处处无旋）且 $\frac{\partial P}{\partial x} + \frac{\partial Q}{\partial y} \equiv 0$（处处无散）；
2. 直接计算沿单位圆 $C_1: x^2+y^2=1$（逆时针）的环流 $\oint_{C_1}\mathbf{F}\cdot d\mathbf{r}$，说明为什么 $\mathbf{F}$ 在 $\Omega$ 上**不是保守场**；
3. 无需硬算椭圆参数化积分，利用复连通格林公式求出沿逆时针椭圆 $C_2: \frac{x^2}{9} + \frac{y^2}{4} = 1$ 的精确环流 $\oint_{C_2}\mathbf{F}\cdot d\mathbf{r}$，以及沿不包围原点的闭圆 $C_3: (x-2)^2+(y+2)^2 = 1$ 的环流。

**【分步手推解答】**
1. **逐项求偏导检验无旋与无散**：
   对任意 $(x,y)\neq(0,0)$，用商法则求偏导：
   $$\frac{\partial Q}{\partial x} = \frac{1\cdot(x^2+y^2) - x\cdot 2x}{(x^2+y^2)^2} = \frac{y^2-x^2}{(x^2+y^2)^2}, \qquad \frac{\partial P}{\partial y} = \frac{-1\cdot(x^2+y^2) - (-y)\cdot 2y}{(x^2+y^2)^2} = \frac{y^2-x^2}{(x^2+y^2)^2}$$
   故标量旋度 $\frac{\partial Q}{\partial x} - \frac{\partial P}{\partial y} \equiv 0$！同理 $\frac{\partial P}{\partial x} = \frac{2xy}{(x^2+y^2)^2}$、$\frac{\partial Q}{\partial y} = -\frac{2xy}{(x^2+y^2)^2}$，散度 $\nabla\cdot\mathbf{F} \equiv 0$！
2. **沿单位圆 $C_1$ 直接算环流**：
   参数化 $C_1$: $\gamma(t) = (\cos t, \sin t)^\top$（$t\in[0,2\pi]$），则 $\gamma'(t) = (-\sin t, \cos t)^\top$ 且 $x^2+y^2=1$：
   $$\oint_{C_1} \mathbf{F}\cdot d\mathbf{r} = \int_0^{2\pi} \Big((-\sin t)(-\sin t) + (\cos t)(\cos t)\Big)\,dt = \int_0^{2\pi} 1\,dt = 2\pi \neq 0$$
   因为存在闭曲线环流不为 $0$，由定理 22.1 推论知 **$\mathbf{F}$ 在 $\mathbb{R}^2\setminus\{\mathbf{0}\}$ 上绝不是保守场**！根源就在于 $\Omega$ 挖去了原点 $\mathbf{0}$，**不再单连通**！（注：在切掉负 $x$ 轴后的单连通区域上，它的势函数正是极角 $\theta = \mathrm{atan2}(y,x)$，绕原点一圈多值跳变 $2\pi$！）
3. **复连通格林公式秒杀复杂椭圆 $C_2$ 与外圆 $C_3$**：
   - 考察 $C_2$ 与 $C_1$ 夹成的环形区域 $D_{\text{环}}$（$C_1$ 完全落在椭圆 $C_2$ 内部，故原点 $\mathbf{0}\notin D_{\text{环}}$，$\mathbf{F}$ 在 $D_{\text{环}}$ 上 $C^1$ 光滑无奇点！）。
     环形区域的正向边界由“外边界 $C_2$ 逆时针”与“内边界 $-C_1$ 顺时针”组成，套用格林公式（22.10）：
     $$\oint_{C_2} \mathbf{F}\cdot d\mathbf{r} - \oint_{C_1} \mathbf{F}\cdot d\mathbf{r} = \iint_{D_{\text{环}}} \underbrace{\left(\frac{\partial Q}{\partial x} - \frac{\partial P}{\partial y}\right)}_{\equiv\, 0} dx\,dy = 0 \;\implies\; \oint_{C_2}\mathbf{F}\cdot d\mathbf{r} = \oint_{C_1}\mathbf{F}\cdot d\mathbf{r} = 2\pi$$
   - 对闭圆 $C_3$（圆心 $(2,-2)$ 距原点 $2\sqrt{2} > 1$），其内部闭圆盘 $D_3$ 不含原点，直接套用单连通格林公式：
     $$\oint_{C_3} \mathbf{F}\cdot d\mathbf{r} = \iint_{D_3} 0\,dx\,dy = 0$$
   这就是复变函数 Cauchy 积分定理在实向量分析里的完美前身！$\blacksquare$

---

### 例题 22.2（3D 高斯散度定理降维算通量 + 逆平方场挖球定理）
1. 设三维向量场 $\mathbf{F}(x, y, z) = \big(x^3 + y\sin z,\; y^3 - e^{xz},\; 3z + x^2 y\big)^\top$，求 $\mathbf{F}$ 向外穿过半径为 $R > 0$ 的闭球面 $S_R = \{x^2+y^2+z^2 = R^2\}$ 的总通量 $\displaystyle\iint_{S_R} \mathbf{F}\cdot\mathbf{n}\,dS$；
2. 考察三维逆平方径向场 $\mathbf{G}(\mathbf{x}) := \dfrac{\mathbf{x}}{\|\mathbf{x}\|_2^3}$（$\mathbf{x}\in\mathbb{R}^3\setminus\{\mathbf{0}\}$）：
   - 证明在 $\mathbb{R}^3\setminus\{\mathbf{0}\}$ 内处处有 $\nabla\cdot\mathbf{G}(\mathbf{x}) \equiv 0$；
   - 设 $S = \partial\Omega$ 是任意包含原点的光滑闭曲面，利用挖球法严格证明 $\displaystyle\iint_S \mathbf{G}\cdot\mathbf{n}\,dS = 4\pi$。

**【分步手推解答】**
1. **散度定理瞬间化繁为简**：
   如果直接把 $e^{xz}$ 与 $y\sin z$ 塞进球面通量积分，几乎无法手算！但注意到 $\mathbf{F} \in C^\infty(\mathbb{R}^3)$ 在实心闭球 $B_R$ 内处处光滑，立刻计算散度——那些吓人的非多项式项 $y\sin z,\; -e^{xz},\; x^2 y$ **分别不含 $x,\; y,\; z$，求偏导瞬间全军覆没归零！**
   $$\nabla\cdot\mathbf{F} = \frac{\partial}{\partial x}(x^3+y\sin z) + \frac{\partial}{\partial y}(y^3-e^{xz}) + \frac{\partial}{\partial z}(3z+x^2 y) = 3x^2 + 3y^2 + 3$$
   套用高斯散度定理（22.13），切换第 21 章三维球坐标（$x^2+y^2 = r^2\sin^2\varphi,\; dV = r^2\sin\varphi\,dr\,d\varphi\,d\theta$）：
   $$\begin{aligned}
   \iint_{S_R} \mathbf{F}\cdot\mathbf{n}\,dS &= \iiint_{B_R} \big(3(x^2+y^2) + 3\big)\,dV \\
   &= \int_0^{2\pi} d\theta \int_0^\pi d\varphi \int_0^R \big(3r^2\sin^2\varphi\big)r^2\sin\varphi\,dr \;+\; 3\cdot\frac{4}{3}\pi R^3 \\
   &= 2\pi\cdot\underbrace{\left(\int_0^\pi \sin^3\varphi\,d\varphi\right)}_{4/3}\cdot\left(3\cdot\frac{R^5}{5}\right) + 4\pi R^3 \\
   &= \frac{8}{5}\pi R^5 + 4\pi R^3 = \frac{4\pi R^3(2R^2 + 5)}{5}
   \end{aligned}$$
   （其中 $\int_0^\pi \sin^3\varphi\,d\varphi = \int_0^\pi (1-\cos^2\varphi)\sin\varphi\,d\varphi = \left[-\cos\varphi+\frac{1}{3}\cos^3\varphi\right]_0^\pi = \frac{4}{3}$！）
2. **逆平方场散度为零却通量恒为 $4\pi$**：
   - 记 $r = \|\mathbf{x}\|_2 = \sqrt{x^2+y^2+z^2} > 0$，因 $\frac{\partial r}{\partial x_i} = \frac{x_i}{r}$，对任意 $i\in\{1,2,3\}$：
     $$\frac{\partial}{\partial x_i}\!\left(\frac{x_i}{r^3}\right) = \frac{1\cdot r^3 - x_i\cdot 3r^2\frac{x_i}{r}}{r^6} = \frac{r^2 - 3x_i^2}{r^5}$$
     对 $i=1,2,3$ 求和，因 $x_1^2+x_2^2+x_3^2 = r^2$：
     $$\nabla\cdot\mathbf{G}(\mathbf{x}) = \frac{3r^2 - 3(x_1^2+x_2^2+x_3^2)}{r^5} = \frac{3r^2 - 3r^2}{r^5} \equiv 0 \qquad (\forall\,\mathbf{x}\neq\mathbf{0})$$
   - **挖球法算通量**：因为 $\mathbf{0}\in\Omega$（开集），存在足够小半径 $\varepsilon > 0$ 使得闭球 $\overline{B_\varepsilon(\mathbf{0})} \subset \Omega$。记挖孔区域 $\Omega_\varepsilon := \Omega \setminus \overline{B_\varepsilon(\mathbf{0})}$。
     在 $\Omega_\varepsilon$ 内 $\mathbf{G}$ 处处 $C^\infty$ 光滑且 $\nabla\cdot\mathbf{G}\equiv 0$！注意 $\partial\Omega_\varepsilon$ 由外曲面 $S$（外法向量 $\mathbf{n}$）与内球面 $S_\varepsilon$（指向 $\Omega_\varepsilon$ 外部即指向原点，故其外法向量为 $-\mathbf{n}_{\text{球}} = -\frac{\mathbf{x}}{\varepsilon}$！）共同构成。对 $\Omega_\varepsilon$ 应用高斯散度定理：
     $$0 = \iiint_{\Omega_\varepsilon} (\nabla\cdot\mathbf{G})\,dV = \iint_S \mathbf{G}\cdot\mathbf{n}\,dS + \iint_{S_\varepsilon} \mathbf{G}\cdot\!\left(-\frac{\mathbf{x}}{\varepsilon}\right)dS$$
     移项并代入球面 $S_\varepsilon$ 上 $\|\mathbf{x}\|_2 = \varepsilon$：
     $$\iint_S \mathbf{G}\cdot\mathbf{n}\,dS = \iint_{S_\varepsilon} \frac{\mathbf{x}}{\varepsilon^3}\cdot\frac{\mathbf{x}}{\varepsilon}\,dS = \iint_{S_\varepsilon} \frac{\varepsilon^2}{\varepsilon^4}\,dS = \frac{1}{\varepsilon^2}\cdot\mathrm{Area}(S_\varepsilon) = \frac{1}{\varepsilon^2}\cdot 4\pi\varepsilon^2 = 4\pi$$
   通量完全与曲面 $S$ 的奇形怪状无关，只取决于原点奇点是否在内部！（在一般 $n$ 维下，把 $\mathbf{G}$ 换为 $\mathbf{x}/\|\mathbf{x}\|_2^n$，完全相同的推导得出通量恒等于单位球面积 $S_{n-1}(1) = \frac{2\pi^{n/2}}{\Gamma(n/2)}$！）$\blacksquare$

---

### 例题 22.3（Green 第一恒等式证 Poisson 方程唯一性 + 高维 Stein 引理）
1. 设 $\Omega \subset \mathbb{R}^n$ 是有界光滑开区域，$f\in C(\overline{\Omega})$，$g\in C(\partial\Omega)$。证明 **Dirichlet 泊松方程边值问题**
   $$\begin{cases} -\Delta u(\mathbf{x}) = f(\mathbf{x}), & \mathbf{x}\in\Omega \\ u(\mathbf{x}) = g(\mathbf{x}), & \mathbf{x}\in\partial\Omega \end{cases}$$
   在 $C^2(\overline{\Omega})$ 中**至多有一个解**！
2. 设 $\mathbf{A} \in \mathbb{S}_{++}^n$，回忆第 21 章定义的归一化高斯均值算子 $\langle h(\mathbf{x})\rangle_{\mathbf{A}} := \frac{1}{Z(\mathbf{A})}\int_{\mathbb{R}^n} h(\mathbf{x})e^{-\frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{x}}\,d\mathbf{x}$。利用无边界高维分部积分（22.16），对任意多项式增长的 $C^1$ 函数 $g: \mathbb{R}^n \to \mathbb{R}$ 严格证明**高维 Stein 引理（Gaussian Integration by Parts）**：
   $$\big\langle \mathbf{A}\mathbf{x}\,g(\mathbf{x}) \big\rangle_{\mathbf{A}} \;=\; \big\langle \nabla g(\mathbf{x}) \big\rangle_{\mathbf{A}} \quad \Longleftrightarrow \quad \big\langle \mathbf{x}\,g(\mathbf{x}) \big\rangle_{\mathbf{A}} \;=\; \mathbf{A}^{-1}\big\langle \nabla g(\mathbf{x}) \big\rangle_{\mathbf{A}}$$
   并由此 1 行重证第 21 章的二阶矩公式 $\langle \mathbf{x}\mathbf{x}^\top\rangle_{\mathbf{A}} = \mathbf{A}^{-1}$！

**【分步手推解答】**
1. **能量法 4 行严证 Poisson 方程解的唯一性**：
   - 假设 $u_1, u_2 \in C^2(\overline{\Omega})$ 都是该边值问题的解，构造差函数 $w := u_1 - u_2 \in C^2(\overline{\Omega})$；
   - 由拉普拉斯算子的线性性，差函数 $w$ 满足齐次方程与零边界条件：
     $$\Delta w(\mathbf{x}) = \Delta u_1 - \Delta u_2 = -f + f \equiv 0 \quad (\mathbf{x}\in\Omega), \qquad w(\mathbf{x}) = g - g \equiv 0 \quad (\mathbf{x}\in\partial\Omega)$$
   - 在 Green 第一恒等式（22.17）中令 $u = v = w$：
     $$0 = \int_\Omega w\,\underbrace{\Delta w}_{=\,0}\,d\mathbf{x} = \int_{\partial\Omega} \underbrace{w}_{=\,0}\,\frac{\partial w}{\partial n}\,dS - \int_\Omega \|\nabla w(\mathbf{x})\|_2^2\,d\mathbf{x} \;\implies\; \int_\Omega \|\nabla w(\mathbf{x})\|_2^2\,d\mathbf{x} = 0$$
   - 因为被积函数 $\|\nabla w(\mathbf{x})\|_2^2 \ge 0$ 且连续，积分归零必导致 $\nabla w(\mathbf{x}) \equiv \mathbf{0}$ 在 $\Omega$ 内处处成立！在 $\Omega$ 的每个连通分支上，$w$ 必为常数；又由于连续延拓至边界 $\partial\Omega$ 上 $w \equiv 0$，该常数只能是 $0$！于是 $w \equiv 0 \implies u_1 \equiv u_2$，解严格唯一！
2. **无边界高维分部积分 3 行严证高维 Stein 引理**：
   - 记高斯密度函数 $\rho(\mathbf{x}) := \frac{1}{Z(\mathbf{A})}\exp\!\left(-\frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{x}\right)$。直接求其梯度（因 $\mathbf{A}$ 对称，由第 20 章二次型求导 $\nabla(\frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{x}) = \mathbf{A}\mathbf{x}$）：
     $$\nabla \rho(\mathbf{x}) = -\mathbf{A}\mathbf{x}\,\rho(\mathbf{x}) \;\implies\; (\mathbf{A}\mathbf{x})_i\,\rho(\mathbf{x}) = -\frac{\partial\rho}{\partial x_i}(\mathbf{x})$$
   - 对任意分量 $i \in \{1,\dots,n\}$，因为 $g$ 多项式增长而 $\rho$ 超指数衰减，边界球面通量 $\int_{S_R} |g(\mathbf{x})|\rho(\mathbf{x})\,dS \to 0$（当 $R\to\infty$）。套用无边界单分量分部积分（式 22.15–22.16）：
     $$\big\langle (\mathbf{A}\mathbf{x})_i\,g(\mathbf{x}) \big\rangle_{\mathbf{A}} = \int_{\mathbb{R}^n} g(\mathbf{x})\left(-\frac{\partial\rho}{\partial x_i}(\mathbf{x})\right)d\mathbf{x} = -\left(-\int_{\mathbb{R}^n}\frac{\partial g}{\partial x_i}(\mathbf{x})\,\rho(\mathbf{x})\,d\mathbf{x}\right) = \left\langle \frac{\partial g}{\partial x_i}(\mathbf{x}) \right\rangle_{\mathbf{A}}$$
   - 把 $i=1,\dots,n$ 堆叠成列向量即得 $\langle \mathbf{A}\mathbf{x}\,g(\mathbf{x})\rangle_{\mathbf{A}} = \langle\nabla g(\mathbf{x})\rangle_{\mathbf{A}}$，两边左乘常数矩阵 $\mathbf{A}^{-1}$ 即得 $\langle\mathbf{x}\,g(\mathbf{x})\rangle_{\mathbf{A}} = \mathbf{A}^{-1}\langle\nabla g(\mathbf{x})\rangle_{\mathbf{A}}$！
   - **1 行秒杀二阶矩**：取 $g(\mathbf{x}) = x_j$（此时 $\nabla g = \mathbf{e}_j$），立刻得到 $\langle \mathbf{x} x_j \rangle_{\mathbf{A}} = \mathbf{A}^{-1}\mathbf{e}_j$（即 $\mathbf{A}^{-1}$ 的第 $j$ 列！），将 $j=1,\dots,n$ 横向拼成矩阵就是 **$\langle \mathbf{x}\mathbf{x}^\top\rangle_{\mathbf{A}} = \mathbf{A}^{-1}$**！$\blacksquare$

---

## 6. Python 可视化与数值/符号验证（Code & Visualization）

在 `mathexpert` 环境中实跑配套脚本 [`scripts/ch22_vector_calculus_divergence_laplacian_ibp.py`](../scripts/ch22_vector_calculus_divergence_laplacian_ibp.py)，用 SymPy 与 NumPy 全面校验两大零恒等式、例题 22.1–22.3（含 4 维高维 Stein 引理 $N=10^6$ 蒙特卡洛实测误差 $1.82\times 10^{-3}$ 与三维球体 Green 第一/第二恒等式符号零误差！），并生成两幅高清配图：

![源/汇场、Taylor-Green 涡旋与挖孔平面无旋非保守反例三联向量场图鉴](../assets/ch22_div_curl_fields_gallery.png)

> **图 1 解读**：
> - **左图（无旋有散）**：$\mathbf{F}_1=(\sin x,\sin y)^\top$ 的散度 $\cos x+\cos y$ 在原点 $(0,0)$ 达到峰值 $+2$（深红源区，流线向四周发散），在四角 $(\pm\pi,\pm\pi)$ 跌至 $-2$（深蓝汇区，流线向内收束），全局处处无旋；
> - **中图（无散有旋）**：Taylor-Green 涡旋 $\mathbf{F}_2=(-\sin x\cos y,\cos x\sin y)^\top$ 严格满足 $\nabla\cdot\mathbf{F}_2\equiv 0$（不可压缩），而标量旋度 $-2\sin x\sin y$ 形成红橙（逆时针涡，$+2$）与深紫（顺时针涡，$-2$）交替排布的流体涡阵；
> - **右图（例题 22.1 挖孔反例）**：$\mathbf{F}_3=(-y/r^2, x/r^2)^\top$ 在去掉原点红叉奇点后处处无旋无散，但任何包围原点的闭合路径（蓝实线单位圆 $C_1$ 与橙虚线倾斜椭圆 $C_2$）环流均精确等于 $2\pi$（SymPy+SciPy 数值验证误差 `0.00e+00`），而不包原点的绿圈 $C_3$ 环流精确为 $0$！

![拉普拉斯算子的圆周均值偏差极限验证与三大积分定理的数值二阶收敛曲线](../assets/ch22_laplacian_mean_and_divergence_thm.png)

> **图 2 解读**：
> - **左图**：将测试圆半径 $r$ 从 $1$ 向右压低至 $3\times 10^{-4}$，圆周均值差商 $\frac{4}{r^2}(\bar{u}_{S_r}-u(\mathbf{x}_0))$ 在波谷函数（红线）精准收敛至 $\Delta u_1=+6$，在波峰函数（蓝线）精准收敛至 $\Delta u_3=-5$；最令人惊叹的是调和函数 $u_2=x^3-3xy^2$（绿线）——即使在 $r\sim 1$ 的宏观大圆上也**纹丝不动死死贴在 $0$ 线上**，直观实证了调和函数的**严格平均值性质**！
> - **右图**：在半径 $R=1.5$ 的三维球体与二维圆盘上，随着网格划分数 $N$ 从 $12$ 增至 $240$，**3D 高斯散度定理**（蓝圆）、**Green 第一恒等式**（橙方）与 **2D 格林公式**（绿三角）左右两侧数值积分的相对误差全线平直贴合 $O(N^{-2})$ 二阶理论斜率线，在 $N=240$ 时分别降至 $1.1\times 10^{-5}$、$1.4\times 10^{-5}$ 与 $8.7\times 10^{-6}$！

完整可独立运行代码（与 [`scripts/ch22_vector_calculus_divergence_laplacian_ibp.py`](../scripts/ch22_vector_calculus_divergence_laplacian_ibp.py) 完全同步）：

```python
"""
第 22 章配套脚本：散度与旋度向量场图鉴（含挖孔平面非保守反例）、
拉普拉斯算子的“圆周均值偏差”几何本质（及调和函数严格平均值性质）、
高斯散度定理 / 格林公式 / Green 第一与第二恒等式 / 高维 Stein 引理的
SymPy 精确符号验证与高精度数值收敛实验。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy import integrate
import sympy as sp

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
GALLERY_LIM = np.pi
GALLERY_N = 180
LAP_R_GRID = np.logspace(-3.5, 0.2, 120)
TEST_R = 1.5
GRID_N_LIST = np.array([12, 20, 32, 48, 72, 108, 160, 240])
RNG_SEED = 22
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """用 SymPy、SciPy 与 NumPy 全量核验第 22 章核心恒等式、例题与练习题。"""
    print("=" * 88)
    print("第 22 章核心恒等式与经典例题：SymPy 精确符号 + 高精度数值验证")
    print("=" * 88)

    x, y, z, r, phi, theta = sp.symbols("x y z r phi theta", real=True)
    R_pos = sp.symbols("R_pos", positive=True)

    # 1. 两大零恒等式符号校验：curl(grad f) == 0, div(curl F) == 0
    f_arb = sp.Function("f")(x, y, z)
    F1, F2, F3 = sp.Function("F1")(x, y, z), sp.Function("F2")(x, y, z), sp.Function("F3")(x, y, z)
    grad_f = [sp.diff(f_arb, x), sp.diff(f_arb, y), sp.diff(f_arb, z)]
    curl_grad_f = [
        sp.simplify(sp.diff(grad_f[2], y) - sp.diff(grad_f[1], z)),
        sp.simplify(sp.diff(grad_f[0], z) - sp.diff(grad_f[2], x)),
        sp.simplify(sp.diff(grad_f[1], x) - sp.diff(grad_f[0], y)),
    ]
    curl_F = [sp.diff(F3, y) - sp.diff(F2, z), sp.diff(F1, z) - sp.diff(F3, x), sp.diff(F2, x) - sp.diff(F1, y)]
    div_curl_F = sp.simplify(sp.diff(curl_F[0], x) + sp.diff(curl_F[1], y) + sp.diff(curl_F[2], z))
    print("[1] 向量分析两大基本零恒等式校验:")
    print(f"    curl(grad f) = {curl_grad_f},   div(curl F) = {div_curl_F}（精确恒零！）")

    # 2. 例题 22.1：挖孔平面涡旋场 F = (-y/(x^2+y^2), x/(x^2+y^2))
    P_v, Q_v = -y / (x**2 + y**2), x / (x**2 + y**2)
    curl_v = sp.simplify(sp.diff(Q_v, x) - sp.diff(P_v, y))
    div_v = sp.simplify(sp.diff(P_v, x) + sp.diff(Q_v, y))
    t = sp.symbols("t", real=True)
    xe, ye = 3 * sp.cos(t), 2 * sp.sin(t)
    integrand_e = sp.simplify(P_v.subs({x: xe, y: ye}) * sp.diff(xe, t) + Q_v.subs({x: xe, y: ye}) * sp.diff(ye, t))
    circ_e_num, _ = integrate.quad(sp.lambdify(t, integrand_e, "numpy"), 0.0, 2.0 * np.pi, epsabs=1e-13)
    print("\n[2] 例题 22.1（挖孔平面奇异涡旋场 F = (-y/r^2, x/r^2)）:")
    print(f"    标量旋度 = {curl_v},  散度 = {div_v},  椭圆数值环流 = {circ_e_num:.12f} (误差: {abs(circ_e_num - 2*np.pi):.2e})")

    # 3. 例题 22.2：3D 高斯散度定理通量计算 + 3D 逆平方场散度验证
    F_ex2 = [x**3 + y * sp.sin(z), y**3 - sp.exp(x * z), 3 * z + x**2 * y]
    div_ex2 = sp.simplify(sp.diff(F_ex2[0], x) + sp.diff(F_ex2[1], y) + sp.diff(F_ex2[2], z))
    vol_flux = sp.simplify(sp.integrate(
        sp.integrate(sp.integrate((3 * r**2 * sp.sin(phi)**2 + 3) * r**2 * sp.sin(phi), (r, 0, R_pos)), (phi, 0, sp.pi)),
        (theta, 0, 2 * sp.pi),
    ))
    r_expr = sp.sqrt(x**2 + y**2 + z**2)
    div_inv_sq = sp.simplify(sp.diff(x / r_expr**3, x) + sp.diff(y / r_expr**3, y) + sp.diff(z / r_expr**3, z))
    print("\n[3] 例题 22.2（3D 高斯散度定理与逆平方场）:")
    print(f"    div F = {div_ex2},  球面 S_R 总外通量 = {vol_flux},  div(x/||x||^3) = {div_inv_sq}")

    # 4. 三维球体 B_R 上 Green 第一与第二恒等式（式 22.17–22.18）精确校验
    u_g = x**2 + 2 * y**2 - z
    v_g = x**4 + y**2 + z**2 + x * y
    lap_u = sp.diff(u_g, x, 2) + sp.diff(u_g, y, 2) + sp.diff(u_g, z, 2)
    lap_v = sp.diff(v_g, x, 2) + sp.diff(v_g, y, 2) + sp.diff(v_g, z, 2)
    grad_dot = sp.diff(u_g, x) * sp.diff(v_g, x) + sp.diff(u_g, y) * sp.diff(v_g, y) + sp.diff(u_g, z) * sp.diff(v_g, z)

    def integrate_ball(expr: sp.Expr) -> sp.Expr:
        sub = expr.subs({x: r * sp.sin(phi) * sp.cos(theta), y: r * sp.sin(phi) * sp.sin(theta), z: r * sp.cos(phi)})
        return sp.simplify(sp.integrate(
            sp.integrate(sp.integrate(sub * r**2 * sp.sin(phi), (r, 0, R_pos)), (phi, 0, sp.pi)), (theta, 0, 2 * sp.pi)
        ))

    def integrate_sphere_normal_deriv(pref: sp.Expr, target: sp.Expr) -> sp.Expr:
        dn_target = (sp.diff(target, x) * x + sp.diff(target, y) * y + sp.diff(target, z) * z) / R_pos
        sub = (pref * dn_target).subs({x: R_pos * sp.sin(phi) * sp.cos(theta), y: R_pos * sp.sin(phi) * sp.sin(theta), z: R_pos * sp.cos(phi)})
        return sp.simplify(sp.integrate(sp.integrate(sub * R_pos**2 * sp.sin(phi), (phi, 0, sp.pi)), (theta, 0, 2 * sp.pi)))

    g1_lhs = integrate_ball(u_g * lap_v)
    g1_rhs = sp.simplify(integrate_sphere_normal_deriv(u_g, v_g) - integrate_ball(grad_dot))
    g2_lhs = integrate_ball(u_g * lap_v - v_g * lap_u)
    g2_rhs = sp.simplify(integrate_sphere_normal_deriv(u_g, v_g) - integrate_sphere_normal_deriv(v_g, u_g))
    print("\n[4] 三维球体 B_R 上 Green 第一 & 第二恒等式 SymPy 精确校验:")
    print(f"    Green 第一恒等式: LHS = {g1_lhs},  差 = {sp.simplify(g1_lhs - g1_rhs)}")
    print(f"    Green 第二恒等式: LHS = {g2_lhs},  差 = {sp.simplify(g2_lhs - g2_rhs)}")

    # 5. 例题 22.3（2）：高维 Stein 引理 <A x g(x)>_A == <∇g(x)>_A 4维实测（N=1e6）
    A4 = np.array([[2.5, -0.6, 0.2, 0.0], [-0.6, 2.0, -0.5, 0.1],
                   [0.2, -0.5, 1.8, -0.4], [0.0, 0.1, -0.4, 2.2]], dtype=float)
    rng = np.random.default_rng(RNG_SEED)
    L_chol = np.linalg.cholesky(A4)
    x_mc = np.linalg.solve(L_chol.T, rng.standard_normal((4, 1_000_000)))
    g_val = np.sin(x_mc[0] + 0.5 * x_mc[1]) + 0.3 * (x_mc[2]**2) * x_mc[3]
    grad_g = np.vstack([np.cos(x_mc[0] + 0.5 * x_mc[1]), 0.5 * np.cos(x_mc[0] + 0.5 * x_mc[1]),
                        0.6 * x_mc[2] * x_mc[3], 0.3 * (x_mc[2]**2)])
    lhs_stein = np.mean((A4 @ x_mc) * g_val[None, :], axis=1)
    rhs_stein = np.mean(grad_g, axis=1)
    print("\n[5] 例题 22.3（高维 Stein 引理 4 维实测, N=1e6）:")
    print(f"    最大绝对差 = {np.max(np.abs(lhs_stein - rhs_stein)):.3e}（精准吻合！）")

    # 6. 练习 3 精确符号核验
    I_p3a = sp.integrate(sp.integrate(3 * y - 2 * y, (y, 0, 1)), (x, 0, 2))
    I_p3b = sp.integrate(sp.integrate(sp.integrate(2 * x + 2 * y + 2 * z, (x, 0, 1)), (y, 0, 1)), (z, 0, 1))
    print(f"\n[6] 练习 3 精确符号核验: (a) = {I_p3a},  (b) = {I_p3b}")
    print("=" * 88)


def plot_div_curl_gallery() -> None:
    """生成图 1：源/汇场、Taylor-Green 涡旋与挖孔奇异涡旋三联图鉴。"""
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.9))
    xg = np.linspace(-GALLERY_LIM, GALLERY_LIM, GALLERY_N)
    yg = np.linspace(-GALLERY_LIM, GALLERY_LIM, GALLERY_N)
    X, Y = np.meshgrid(xg, yg)

    # 左图：纯源/汇场
    ax = axes[0]
    U1, V1, div1 = np.sin(X), np.sin(Y), np.cos(X) + np.cos(Y)
    im1 = ax.imshow(div1, extent=[-GALLERY_LIM, GALLERY_LIM, -GALLERY_LIM, GALLERY_LIM],
                    origin="lower", cmap="RdBu_r", vmin=-2.0, vmax=2.0, alpha=0.82)
    ax.streamplot(xg, yg, U1, V1, color="#222222", linewidth=1.05, density=1.15, arrowsize=1.0)
    ax.scatter([0.0], [0.0], color="#8B0000", s=55, edgecolor="white", linewidth=1.2, zorder=6)
    ax.text(0.18, 0.28, "源点 $(0,0)$\n$\\nabla\\cdot\\mathbf{F}=+2$", fontsize=8.4, color="#6b0000",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#dddddd", alpha=0.90), zorder=7)
    fig.colorbar(im1, ax=ax, fraction=0.046, pad=0.04).set_label(r"散度 $\nabla\cdot\mathbf{F}_1 = \cos x + \cos y$", fontsize=9.2)
    ax.set_title("无旋有散：纯源/汇场\n$\\mathbf{F}_1=(\\sin x,\\,\\sin y)^\\top$", pad=8)
    ax.set_xlabel("$x$"); ax.set_ylabel("$y$"); ax.set_aspect("equal")

    # 中图：Taylor-Green 涡旋
    ax = axes[1]
    U2, V2, curl2 = -np.sin(X) * np.cos(Y), np.cos(X) * np.sin(Y), -2.0 * np.sin(X) * np.sin(Y)
    im2 = ax.imshow(curl2, extent=[-GALLERY_LIM, GALLERY_LIM, -GALLERY_LIM, GALLERY_LIM],
                    origin="lower", cmap="PuOr_r", vmin=-2.0, vmax=2.0, alpha=0.84)
    ax.streamplot(xg, yg, U2, V2, color="#222222", linewidth=1.05, density=1.15, arrowsize=1.0)
    ax.scatter([np.pi / 2, -np.pi / 2], [-np.pi / 2, -np.pi / 2], color="#222222", s=42, edgecolor="white", linewidth=1.1, zorder=6)
    ax.text(0.32, -2.55, "逆时针涡\n$\\mathrm{curl}=+2$", fontsize=8.2, color="#7f3b08",
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#dddddd", alpha=0.90), zorder=7)
    ax.text(-2.75, -2.55, "顺时针涡\n$\\mathrm{curl}=-2$", fontsize=8.2, color="#2d004b",
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#dddddd", alpha=0.90), zorder=7)
    fig.colorbar(im2, ax=ax, fraction=0.046, pad=0.04).set_label(r"标量旋度 $\partial_x F_y - \partial_y F_x$", fontsize=9.2)
    ax.set_title("无散有旋：Taylor-Green 涡旋\n$\\mathbf{F}_2=(-\\sin x\\cos y,\\,\\cos x\\sin y)^\\top$", pad=8)
    ax.set_xlabel("$x$"); ax.set_ylabel("$y$"); ax.set_aspect("equal")

    # 右图：例题 22.1 挖孔奇异涡旋反例
    ax = axes[2]
    lim3 = 2.6
    x3 = np.linspace(-lim3, lim3, 180)
    X3, Y3 = np.meshgrid(x3, x3)
    R2 = X3**2 + Y3**2
    R2_safe = np.where(R2 < 0.04, np.nan, R2)
    ax.contourf(X3, Y3, np.log1p(1.0 / np.sqrt(np.where(R2 < 0.04, 0.04, R2))), levels=20, cmap="YlGnBu", alpha=0.28)
    ax.streamplot(x3, x3, np.nan_to_num(-Y3 / R2_safe), np.nan_to_num(X3 / R2_safe),
                  color=PALETTE["gray"], linewidth=0.95, density=1.05, arrowsize=0.95)
    tt = np.linspace(0, 2 * np.pi, 300)
    ax.plot(np.cos(tt), np.sin(tt), color=PALETTE["blue"], lw=2.4, label=r"$C_1$（单位圆）：$\oint=2\pi$")
    ex, ey, ang = 2.15 * np.cos(tt), 1.45 * np.sin(tt), np.deg2rad(22)
    ax.plot(ex * np.cos(ang) - ey * np.sin(ang), ex * np.sin(ang) + ey * np.cos(ang),
            color=PALETTE["orange"], lw=2.3, ls="--", label=r"$C_2$（包原点椭圆）：$\oint=2\pi$")
    ax.plot(1.65 + 0.55 * np.cos(tt), -1.65 + 0.55 * np.sin(tt),
            color=PALETTE["green"], lw=2.3, label=r"$C_3$（不包原点）：$\oint=0$")
    ax.scatter([0.0], [0.0], color=PALETTE["red"], marker="x", s=110, linewidths=2.8, zorder=8)
    ax.annotate("挖去奇点 $\\mathbf{0}$", xy=(0.06, -0.06), xytext=(0.45, -0.58), color=PALETTE["red"],
                fontsize=8.6, fontweight="bold", arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.2),
                bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#f0b0b0", alpha=0.92), zorder=9)
    ax.set_title("例题 22.1：处处无旋却非保守！\n$\\mathbf{F}_3=(-y/r^2,\\,x/r^2)^\\top$（挖孔平面）", pad=8)
    ax.set_xlabel("$x$"); ax.set_ylabel("$y$"); ax.set_xlim(-lim3, lim3); ax.set_ylim(-lim3, lim3); ax.set_aspect("equal")
    ax.legend(loc="upper left", fontsize=8.1, framealpha=0.94)

    fig.tight_layout(w_pad=1.8)
    save_fig(fig, "ch22_div_curl_fields_gallery.png")
    plt.close(fig)


def plot_laplacian_and_divergence_convergence() -> None:
    """生成图 2：拉普拉斯圆周均值极限验证 + 散度定理/Green 恒等式高精度收敛验证。"""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.5))
    phi_ring = np.linspace(0.0, 2.0 * np.pi, 512, endpoint=False)

    def ring_laplacian_quotient(func, x0: float, y0: float, radii: np.ndarray) -> np.ndarray:
        u0 = func(x0, y0)
        return np.array([4.0 * (np.mean(func(x0 + rr * np.cos(phi_ring), y0 + rr * np.sin(phi_ring))) - u0) / (rr**2)
                         for rr in radii])

    q_valley = ring_laplacian_quotient(lambda xv, yv: xv**2 + 2.0 * yv**2 + 0.35 * xv**4, 0.0, 0.0, LAP_R_GRID)
    q_harm = ring_laplacian_quotient(lambda xv, yv: xv**3 - 3.0 * xv * yv**2, 0.8, 0.4, LAP_R_GRID)
    q_peak = ring_laplacian_quotient(lambda xv, yv: np.cos(2.0 * xv) * np.cos(yv), 0.0, 0.0, LAP_R_GRID)

    ax1.semilogx(LAP_R_GRID, q_valley, color=PALETTE["red"], lw=2.4,
                 label=r"波谷 $u_1=x^2+2y^2+0.35x^4$：邻居更高，$\Delta u_1(0,0)=+6$")
    ax1.semilogx(LAP_R_GRID, q_harm, color=PALETTE["green"], lw=2.4,
                 label=r"调和函数 $u_2=x^3-3xy^2$：对一切 $r$ 恒零，$\Delta u_2\equiv 0$")
    ax1.semilogx(LAP_R_GRID, q_peak, color=PALETTE["blue"], lw=2.4,
                 label=r"波峰 $u_3=\cos(2x)\cos y$：邻居更低，$\Delta u_3(0,0)=-5$")
    ax1.axhline(6.0, color=PALETTE["red"], ls=":", lw=1.4, alpha=0.85)
    ax1.axhline(0.0, color=PALETTE["green"], ls=":", lw=1.2, alpha=0.75)
    ax1.axhline(-5.0, color=PALETTE["blue"], ls=":", lw=1.4, alpha=0.85)
    ax1.invert_xaxis()
    ax1.set_ylim(-6.6, 8.6)
    ax1.set_xlabel(r"测试圆周半径 $r$（向右 $r \to 0^+$）")
    ax1.set_ylabel(r"圆周均值差商 $\dfrac{4}{r^2}(\bar{u}_{S_r}(\mathbf{x}_0) - u(\mathbf{x}_0))$")
    ax1.set_title(r"拉普拉斯算子的几何本质：邻域圆周均值与中心之差", pad=10)
    ax1.legend(loc="center right", bbox_to_anchor=(0.98, 0.25), fontsize=8.4, framealpha=0.94)
    ax1.annotate("波谷：周边平均 > 中心\n$\\Delta u_1 = +6$", xy=(1e-3, 6.0), xytext=(5e-2, 6.75),
                 color=PALETTE["red"], fontsize=8.7, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.2))
    ax1.annotate("波峰：周边平均 < 中心\n$\\Delta u_3 = -5$", xy=(1e-3, -5.0), xytext=(5e-2, -6.15),
                 color=PALETTE["blue"], fontsize=8.7, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.2))

    exact_div3d = (8.0 / 5.0) * np.pi * TEST_R**5 + 4.0 * np.pi * TEST_R**3
    exact_green2d = (7.0 / 4.0) * np.pi * TEST_R**4
    err_div3d, err_green1, err_green2d = [], [], []
    for N in GRID_N_LIST:
        dphi, dth = np.pi / N, 2.0 * np.pi / N
        PH, TH = np.meshgrid((np.arange(N) + 0.5) * dphi, (np.arange(N) + 0.5) * dth, indexing="ij")
        nx, ny, nz = np.sin(PH) * np.cos(TH), np.sin(PH) * np.sin(TH), np.cos(PH)
        xs, ys, zs = TEST_R * nx, TEST_R * ny, TEST_R * nz
        flux_num = np.sum(((xs**3 + ys * np.sin(zs)) * nx + (ys**3 - np.exp(xs * zs)) * ny
                           + (3.0 * zs + xs**2 * ys) * nz) * (TEST_R**2 * np.sin(PH))) * dphi * dth
        err_div3d.append(abs(flux_num - exact_div3d) / exact_div3d)

        dr_v = TEST_R / N
        r_v = (np.arange(N) + 0.5) * dr_v
        u_s = xs**2 + 2.0 * ys**2 - zs
        dvn_s = (2.0 * (xs**2 + ys**2 + zs**2) + 2.0 * xs * ys) / TEST_R
        surf_g1 = np.sum(u_s * dvn_s * (TEST_R**2 * np.sin(PH))) * dphi * dth
        ang_quad = np.sum((10.0 * nx**2 + 20.0 * ny**2 + 6.0 * nx * ny) * np.sin(PH)) * dphi * dth
        ang_lin = np.sum((-8.0 * nz) * np.sin(PH)) * dphi * dth
        vol_g1 = (np.sum(r_v**4) * dr_v) * ang_quad + (np.sum(r_v**3) * dr_v) * ang_lin
        err_green1.append(abs(vol_g1 - surf_g1) / abs(surf_g1))

        R2D, T2D = np.meshgrid((np.arange(N) + 0.5) * (TEST_R / N), (np.arange(N) + 0.5) * (2.0 * np.pi / N), indexing="ij")
        int_2d = np.sum((3.0 * np.cos(T2D)**2 + 4.0 * np.sin(T2D)**2) * (R2D**3)) * (TEST_R / N) * (2.0 * np.pi / N)
        err_green2d.append(abs(int_2d - exact_green2d) / exact_green2d)

    ax2.loglog(GRID_N_LIST, err_div3d, color=PALETTE["blue"], marker="o", ms=5.2, lw=2.2,
               label=f"3D 高斯散度定理（终值误差 ${err_div3d[-1]:.1e}$）")
    ax2.loglog(GRID_N_LIST, err_green1, color=PALETTE["orange"], marker="s", ms=5.0, lw=2.2,
               label=f"Green 第一恒等式（终值误差 ${err_green1[-1]:.1e}$）")
    ax2.loglog(GRID_N_LIST, err_green2d, color=PALETTE["green"], marker="^", ms=5.2, lw=2.2,
               label=f"2D 格林公式（终值误差 ${err_green2d[-1]:.1e}$）")
    ax2.loglog(GRID_N_LIST, 2.0 * (GRID_N_LIST.astype(float) ** (-2.0)), color=PALETTE["dark"],
               ls="--", lw=1.8, alpha=0.85, label=r"中点数值积分理论二阶斜率 $O(N^{-2})$")
    ax2.set_xlabel("球面 / 区域单轴网格划分数 $N$（对数尺度）")
    ax2.set_ylabel("两侧积分相对误差 $|\\mathrm{LHS} - \\mathrm{RHS}| / |\\mathrm{RHS}|$")
    ax2.set_title(f"三大核心积分定理（$R={TEST_R}$）数值网格收敛验证", pad=10)
    ax2.legend(loc="lower left", fontsize=8.6, framealpha=0.94)
    ax2.grid(True, which="both", linestyle="--", alpha=0.5)

    fig.tight_layout(w_pad=2.4)
    save_fig(fig, "ch22_laplacian_mean_and_divergence_thm.png")
    plt.close(fig)


if __name__ == "__main__":
    apply_style()
    run_symbolic_and_numeric_verifications()
    plot_div_curl_gallery()
    plot_laplacian_and_divergence_convergence()
```

---

## 7. 本章小结与分级刻意练习（Summary & Exercises）

### 核心脉络与记忆锚点
1. **三大算子的立体画像**：散度 $\nabla\cdot\mathbf{F}=\mathrm{tr}(\mathbf{J}_{\mathbf{F}})$ 度量“局部净外流膨胀率”，旋度 $\nabla\times\mathbf{F}$ 度量“局部打转角速度”，拉普拉斯 $\Delta u=\mathrm{tr}(\mathbf{H}_u)$ 度量“周围球面邻居平均值减去中心点自身的值”（波谷为正、波峰为负、调和函数恒为零）。
2. **两大零恒等式与拓扑单连通红线**：由 Schwarz 混合偏导对称定理，永远有 $\nabla\times(\nabla u)=\mathbf{0}$ 与 $\nabla\cdot(\nabla\times\mathbf{F})=0$；但逆命题“无旋 $\implies$ 保守场”**必须依赖区域单连通**（例题 22.1 挖孔平面反例是永恒的警钟！）。
3. **高维微积分基本定理大一统**：一维 FTC II、曲线积分基本定理、格林公式、Kelvin-Stokes 定理与 $n$ 维高斯散度定理，全都是“内部微元相邻墙面抵消、只剩最外层边界账单”的同源守恒律；遇到区域内部奇点（如 $\mathbf{x}/\|\mathbf{x}\|_2^n$），必须先用**挖球法**隔离奇点再套散度定理！
4. **高维分部积分与 Green 恒等式是算子对称性的心脏**：由 $\nabla\cdot(u\mathbf{F})=\nabla u\cdot\mathbf{F}+u\nabla\cdot\mathbf{F}$ 配合散度定理，立刻得到把导数隔空转移的高维分部积分（全空间快速衰减时边界归零，3 行即出高维 Stein 引理！），以及证明 $-\Delta$ 半正定（Dirichlet 能量 $\int\|\nabla u\|_2^2\,d\mathbf{x}\ge 0$）与 $\Delta$ 形式自伴的 Green 第一/第二恒等式。

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题

**练习 1（向量微积分四大易错命题辨析）**
判断下列四个命题的真假；若为真请简要说明依据，若为假请给出精确反例：
1. 若二维向量场 $\mathbf{F}\in C^1(\Omega)$ 在开连通域 $\Omega$ 上满足 $\frac{\partial F_2}{\partial x}-\frac{\partial F_1}{\partial y}\equiv 0$，则必存在势函数 $\varphi$ 使得 $\mathbf{F}=\nabla\varphi$；
2. 若三维向量场 $\mathbf{F}\in C^2(\mathbb{R}^3)$ 处处满足 $\nabla\cdot\mathbf{F}\equiv 0$ 且 $\mathbf{F}(\mathbf{0})\neq\mathbf{0}$，则 $\mathbf{F}$ 必在某点非零旋度；
3. 若 $u\in C^2(\mathbb{R}^2)$ 在原点取严格局部极大值，则必然有 $\Delta u(\mathbf{0}) < 0$；
4. 若 $u\in C^2(\overline{\Omega})$ 是有界光滑域上的**调和函数**（$\Delta u\equiv 0$）且在边界上恒为常数 $c$（$u|_{\partial\Omega}\equiv c$），则在区域内部也必然处处恒等于 $c$。

**练习 2（边界项不可乱丢的警告）**
考察一维全直线 $\mathbb{R}$ 上的函数 $u(x) = 1$ 与 $F(x) = \arctan x$。
1. 直接分别计算 $\displaystyle\int_{-\infty}^\infty u(x)F'(x)\,dx$ 与 $-\displaystyle\int_{-\infty}^\infty u'(x)F(x)\,dx$；
2. 二者为什么不相等？无边界分部积分公式（22.16）的哪条前提条件被破坏了？

---

#### 🟡 计算与手推证明题

**练习 3（格林公式与高斯散度定理基础硬功）**
1. 用格林公式计算环流 $\displaystyle\oint_C \big(y^2 + e^{x^2}\big)\,dx + \big(3xy + \cos(y^3)\big)\,dy$，其中 $C$ 是矩形 $[0, 2]\times[0, 1]$ 的逆时针正向边界；
2. 用高斯散度定理计算向量场 $\mathbf{F}(x,y,z) = (x^2, y^2, z^2)^\top$ 向外穿过单位立方体 $[0, 1]^3$ 六个表面的总通量。

**练习 4（Neumann 边值问题相容性条件与差常数唯一性）**
设 $\Omega \subset \mathbb{R}^n$ 是有界连通光滑区域，考察 **Neumann（法向导数）泊松方程边值问题**：
$$\begin{cases} -\Delta u(\mathbf{x}) = f(\mathbf{x}), & \mathbf{x}\in\Omega \\ \dfrac{\partial u}{\partial n}(\mathbf{x}) = h(\mathbf{x}), & \mathbf{x}\in\partial\Omega \end{cases}$$
1. 用高斯散度定理（或 Green 第一恒等式取 $u\equiv 1$）证明：该问题存在 $C^2(\overline{\Omega})$ 解的一个**必要相容性条件**是
   $$\int_\Omega f(\mathbf{x})\,d\mathbf{x} + \int_{\partial\Omega} h(\mathbf{x})\,dS \;=\; 0$$
   （解释几何意义：如果屋子内部水龙头总产水量与墙壁总流出量对不上账，稳态解根本不可能存在！）
2. 利用 Green 第一恒等式证明：若该 Neumann 问题存在两个解 $u_1, u_2 \in C^2(\overline{\Omega})$，则它们至多相差一个全局常数（$u_1 - u_2 \equiv C$）。

**练习 5（调和函数的严格平均值定理：从局部极限升级为任意大球！）**
设 $u \in C^2(\Omega)$ 是开集 $\Omega\subseteq\mathbb{R}^n$ 上的**调和函数**（$\Delta u \equiv 0$），且闭球 $\overline{B_R(\mathbf{x}_0)} \subset \Omega$。定义球面均值函数
$$\Phi(r) \;:=\; \frac{1}{S_{n-1}(1)}\int_{S^{n-1}} u(\mathbf{x}_0 + r\boldsymbol{\xi})\,dS(\boldsymbol{\xi}) \qquad (0 < r \le R)$$
利用第 09 章 Leibniz 积分号下求导法则与本章高斯散度定理，**零跳步证明** $\Phi'(r) \equiv 0$，从而严证调和函数的**球面平均值性质**：对一切 $0 < r \le R$，均有 $\Phi(r) \equiv u(\mathbf{x}_0)$！（这正是图 2 左图绿线对所有半径纹丝不动贴死 $0$ 的终极理论证明！）

---

#### 🔵 Python 探索与验证题

**练习 6（Helmholtz 正交分解直觉与拉普拉斯特征值检验）**
复制并修改脚本 [`scripts/ch22_vector_calculus_divergence_laplacian_ibp.py`](../scripts/ch22_vector_calculus_divergence_laplacian_ibp.py)：
1. 对混合二维向量场 $\mathbf{F} = \mathbf{F}_1 + \mathbf{F}_2 = (\sin x - \sin x\cos y,\; \sin y + \cos x\sin y)^\top$，同时计算并可视化其散度与旋度，验证它的散度**完全由无旋部 $\mathbf{F}_1$ 贡献**、旋度**完全由无散部 $\mathbf{F}_2$ 贡献**；
2. 在单位正方形 $\Omega=[0,\pi]^2$ 上取两个零边界正弦基函数 $u_{m,k}(x,y)=\sin(mx)\sin(ky)$，用数值网格验证它们是 $-\Delta$ 的严格特征函数（特征值 $\lambda_{m,k}=m^2+k^2 > 0$），并借 Green 第二恒等式检验当 $(m_1,k_1)\neq(m_2,k_2)$ 时它们在 $L^2(\Omega)$ 中严格正交！

---

<details>
<summary>查看分步参考解答（严禁跳步）</summary>

#### 练习 1 解答
1. **假！** 缺少**单连通**条件。反例即例题 22.1 挖孔平面 $\Omega=\mathbb{R}^2\setminus\{\mathbf{0}\}$ 上的 $\mathbf{F}=(-y/r^2, x/r^2)^\top$：处处无旋却沿单位圆环流为 $2\pi\neq 0$，无全局势函数！
2. **假！** 反例：常向量场 $\mathbf{F}(x,y,z) \equiv (1, 0, 0)^\top$（或任意调和势梯度场 $\mathbf{F}=\nabla(x^2-y^2)=(2x,-2y,0)^\top$），它处处非零，却同时满足 $\nabla\cdot\mathbf{F}\equiv 0$ 且 $\nabla\times\mathbf{F}\equiv\mathbf{0}$！
3. **假！** 严格局部极大值只能保证二阶必要条件 $\mathbf{H}_u(\mathbf{0}) \preceq \mathbf{O}$，故只能保证 **$\Delta u(\mathbf{0}) = \mathrm{tr}(\mathbf{H}_u(\mathbf{0})) \le 0$**，未必严格小于 $0$！反例：$u(x,y) = -(x^4 + y^4)$ 在 $(0,0)$ 取严格局部极大值 $0$，但 $\mathbf{H}_u(\mathbf{0}) = \mathbf{O} \implies \Delta u(\mathbf{0}) = 0$！
4. **真！** 令 $w := u - c$，则 $\Delta w = \Delta u \equiv 0$ 且 $w|_{\partial\Omega} \equiv 0$。套用 Green 第一恒等式（22.17）得 $\int_\Omega \|\nabla w\|_2^2\,d\mathbf{x} = \int_{\partial\Omega} w\frac{\partial w}{\partial n}\,dS - \int_\Omega w\Delta w\,d\mathbf{x} = 0$，故 $\nabla w\equiv\mathbf{0}$，结合边界值为 $0$ 得 $w\equiv 0 \implies u\equiv c$！$\blacksquare$

#### 练习 2 解答
1. 直接计算两项积分：
   - $\displaystyle\int_{-\infty}^\infty 1\cdot\frac{1}{1+x^2}\,dx = \big[\arctan x\big]_{-\infty}^{+\infty} = \frac{\pi}{2} - \left(-\frac{\pi}{2}\right) = \pi$；
   - $-\displaystyle\int_{-\infty}^\infty 0\cdot\arctan x\,dx = 0$。
2. 显然 $\pi \neq 0$！破坏的原因是**无穷远边界项并未趋于 $0$**：$\lim_{R\to\infty}\big[u(x)F(x)\big]_{-R}^{R} = \lim_{R\to\infty}(\arctan R - \arctan(-R)) = \frac{\pi}{2} - (-\frac{\pi}{2}) = \pi \neq 0$！因此无边界公式（22.16）**绝不能在未验证边界通量衰减趋零时盲用**！$\blacksquare$

#### 练习 3 解答
1. **格林公式秒杀矩形环流**：
   记 $P = y^2 + e^{x^2},\; Q = 3xy + \cos(y^3)$。计算偏导时，最难缠的 $e^{x^2}$ 与 $\cos(y^3)$ 因不含另一变量瞬间归零：
   $$\frac{\partial Q}{\partial x} - \frac{\partial P}{\partial y} = 3y - 2y = y$$
   由格林公式（22.10）：
   $$\oint_C (P\,dx+Q\,dy) = \int_0^2\!\int_0^1 y\,dy\,dx = 2\cdot\left[\frac{y^2}{2}\right]_0^1 = 2\cdot\frac{1}{2} = 1$$
2. **高斯散度定理秒杀立方体通量**：
   计算散度 $\nabla\cdot\mathbf{F} = \frac{\partial(x^2)}{\partial x}+\frac{\partial(y^2)}{\partial y}+\frac{\partial(z^2)}{\partial z} = 2x + 2y + 2z$。由定理 22.4 与对称性：
   $$\iint_{\partial([0,1]^3)} \mathbf{F}\cdot\mathbf{n}\,dS = \int_0^1\!\int_0^1\!\int_0^1 (2x+2y+2z)\,dx\,dy\,dz = 3\cdot\int_0^1 2x\,dx = 3\cdot 1 = 3$$
   证毕！$\blacksquare$

#### 练习 4 解答
1. **证明 Neumann 相容性条件**：
   把方程 $-\Delta u = f$ 改写为 $\nabla\cdot(\nabla u) = -f$，两边在 $\Omega$ 上积分并套用高斯散度定理（22.13）（或直接在 Green 第一恒等式（22.17）中令测试函数取常函数 $1$）：
   $$-\int_\Omega f(\mathbf{x})\,d\mathbf{x} = \int_\Omega \Delta u\,d\mathbf{x} = \int_{\partial\Omega} \nabla u\cdot\mathbf{n}\,dS = \int_{\partial\Omega} \frac{\partial u}{\partial n}\,dS = \int_{\partial\Omega} h(\mathbf{x})\,dS$$
   移项即得 $\displaystyle\int_\Omega f(\mathbf{x})\,d\mathbf{x} + \int_{\partial\Omega} h(\mathbf{x})\,dS = 0$！
2. **证明至多差一个常数**：
   设 $u_1, u_2$ 均为解，令 $w := u_1 - u_2 \in C^2(\overline{\Omega})$，则 $\Delta w \equiv 0$（$\Omega$ 内）且 $\frac{\partial w}{\partial n} \equiv 0$（$\partial\Omega$ 上）。
   在 Green 第一恒等式（22.17）中取 $u = v = w$：
   $$0 = \int_\Omega w\,\underbrace{\Delta w}_{=\,0}\,d\mathbf{x} = \int_{\partial\Omega} w\,\underbrace{\frac{\partial w}{\partial n}}_{=\,0}\,dS - \int_\Omega \|\nabla w\|_2^2\,d\mathbf{x} \;\implies\; \int_\Omega \|\nabla w\|_2^2\,d\mathbf{x} = 0$$
   因 $\|\nabla w\|_2^2 \ge 0$ 且连续，必有 $\nabla w \equiv \mathbf{0}$ 在 $\Omega$ 内处处成立。由于 $\Omega$ **连通**，必存在常数 $C\in\mathbb{R}$ 使得 $w(\mathbf{x})\equiv C$，即 $u_1(\mathbf{x}) - u_2(\mathbf{x}) \equiv C$！（不像 Dirichlet 问题把边界值钉死了，给解加任意常数完全不改变 $\Delta u$ 与 $\frac{\partial u}{\partial n}$！）$\blacksquare$

#### 练习 5 解答
对任意 $r \in (0, R)$，对 $\Phi(r) = \frac{1}{S_{n-1}(1)}\int_{S^{n-1}} u(\mathbf{x}_0 + r\boldsymbol{\xi})\,dS(\boldsymbol{\xi})$ 关于 $r$ 应用第 09 章 Leibniz 积分号下求导法则（因 $u\in C^2$ 在紧集上导数一致有界）与多元链式法则：
$$\Phi'(r) = \frac{1}{S_{n-1}(1)}\int_{S^{n-1}} \nabla u(\mathbf{x}_0 + r\boldsymbol{\xi})\cdot\boldsymbol{\xi}\,dS(\boldsymbol{\xi})$$
现在作球面坐标缩放换元 $\mathbf{y} = \mathbf{x}_0 + r\boldsymbol{\xi} \in S_r(\mathbf{x}_0)$：
- 单位向量 $\boldsymbol{\xi} = \frac{\mathbf{y}-\mathbf{x}_0}{r}$ 恰好正是球面 $S_r(\mathbf{x}_0)$ 的**外单位法向量 $\mathbf{n}(\mathbf{y})$**；
- 半径为 $r$ 的 $(n-1)$ 维球面面积微元与单位球面满足 $dS(\mathbf{y}) = r^{n-1} dS(\boldsymbol{\xi})$（即 $dS(\boldsymbol{\xi}) = r^{1-n} dS(\mathbf{y})$）！
代入上式并立刻对球体 $B_r(\mathbf{x}_0)$ 应用**高斯散度定理（22.13）**：
$$\Phi'(r) = \frac{1}{S_{n-1}(1)\,r^{n-1}}\int_{S_r(\mathbf{x}_0)} \nabla u(\mathbf{y})\cdot\mathbf{n}(\mathbf{y})\,dS(\mathbf{y}) = \frac{1}{S_{n-1}(1)\,r^{n-1}}\int_{B_r(\mathbf{x}_0)} \underbrace{\Delta u(\mathbf{y})}_{\equiv\, 0}\,d\mathbf{y} \equiv 0$$
因此 $\Phi(r)$ 在 $(0, R]$ 上恒为常数！由 $u$ 在 $\mathbf{x}_0$ 处的连续性，$\lim_{r\to 0^+}\Phi(r) = u(\mathbf{x}_0)$，于是对一切 $0 < r \le R$ 严格成立：
$$\frac{1}{S_{n-1}(1)}\int_{S^{n-1}} u(\mathbf{x}_0 + r\boldsymbol{\xi})\,dS(\boldsymbol{\xi}) \;=\; u(\mathbf{x}_0)$$
（再对 $r\in[0,R]$ 乘 $r^{n-1}$ 积分还可立刻推出实心球平均值同样精确等于 $u(\mathbf{x}_0)$！）证毕！$\blacksquare$

#### 练习 6 解答
1. 由微分算子线性性，$\nabla\cdot(\mathbf{F}_1+\mathbf{F}_2) = \nabla\cdot\mathbf{F}_1 + 0 = \cos x+\cos y$，$\mathrm{curl}_{2\mathrm{D}}(\mathbf{F}_1+\mathbf{F}_2) = 0 + \mathrm{curl}_{2\mathrm{D}}\mathbf{F}_2 = -2\sin x\sin y$（这正是著名的 **Helmholtz-Hodge 正交分解**的直观演示：任意光滑向量场可拆为“无旋梯度场 + 无散旋度场”！）；
2. 直接求二阶偏导得 $-\Delta u_{m,k} = (m^2+k^2)u_{m,k}$，且 $u_{m,k}|_{\partial([0,\pi]^2)}\equiv 0$。当 $\lambda_1 \neq \lambda_2$ 时，由 Green 第二恒等式（边界项为 $0$）：
   $$(\lambda_2 - \lambda_1)\iint_\Omega u_1 u_2\,dx\,dy = \iint_\Omega (u_2\Delta u_1 - u_1\Delta u_2)\,dx\,dy = 0 \;\implies\; \iint_\Omega u_1 u_2\,dx\,dy = 0$$
   （若 $\lambda_1 = \lambda_2$ 但 $(m_1,k_1)\neq(m_2,k_2)$，直接由一维三角函数正交性也可验证内积为 $0$！）。

</details>
