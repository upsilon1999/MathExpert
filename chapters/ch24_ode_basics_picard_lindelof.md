# 第 24 章 常微分方程（ODE）基础与存在唯一性

---

## 1. 章节导读与知识坐标

### 前置依赖
- **第 04 章**：复数共轭成对定理与欧拉公式 $e^{i\theta}=\cos\theta+i\sin\theta$；
- **第 05–06 章**：级数一致收敛与 Weierstrass $M$-判别法、Cauchy 收敛准则、**Lipschitz 连续性**与微分判别法；
- **第 08 章**：微积分基本定理（FTC I & II）、积分单调性与换元/分部积分；
- **第 10–13 章**：向量空间维数、仿射解空间 $\mathbf{x}_p+\ker(\mathbf{A})$、行列式与线性无关判别；
- **第 19–20 章**：$\mathbb{R}^n$ 紧集与连续偏导数。

### 本章核心问题
1. **怎么“看见”并求解一阶常微分方程？** 方程 $y' = f(t, y)$ 在平面上究竟画出了什么几何图像？可分离、齐次、一阶线性与 Bernoulli 四类经典一阶方程背后，究竟藏着怎样统一的“凑全微分 / 线性化”套路？
2. **给了一个初值，解一定存在吗？一定唯一吗？能一直活到 $t\to\infty$ 吗？** 为什么 $y' = \sqrt{y},\; y(0)=0$ 竟然能从同一个起点分裂出**无穷多条**在不同时刻“苏醒起飞”的解曲线？为什么 $y' = y^2,\; y(0)=1$ 又会在有限时刻 $t^*=1$ 处直冲无穷大（**有限时间爆破**）？我们需要什么铁律（**Lipschitz 条件**）来通过 **Picard-Lindelöf 定理**与 **Grönwall 不等式**彻底锁死解的存在唯一性与稳定性？
3. **高阶常系数线性 ODE 的解为什么总长成指数、幂次与正余弦？** 为什么 $n$ 阶齐次线性 ODE 的全部解构成一个 **$n$ 维向量空间**？特征方程出现 $m$ 重根时为什么凭空冒出 $t e^{rt}, \dots, t^{m-1} e^{rt}$？右端非齐次项不是多项式/指数（比如 $\sec t$）时如何用**常数变易法**通杀？

### 本章知识清单
- ODE 核心概念（阶数、线性/非线性、自治/非自治、初值问题 IVP、方向场、通解与平衡/奇解）；
- 四类经典一阶 ODE 解析解法：**可分离变量**（含零点平衡解检查）、**齐次方程**、**一阶线性与积分因子法**、**Bernoulli 方程**（完整解出 Logistic 方程）；
- **Grönwall 不等式**（微分版与积分版零跳步严证）；
- **Picard-Lindelöf 局部存在唯一性定理**（Volterra 积分方程等价化 + Picard 逐次逼近 + 阶乘级数 $L^k/k!$ 一致收敛 + Grönwall 唯一性与初值连续依赖性完整自洽证明）；
- 条件破裂三大经典反例：**非 Lipschitz 多解分叉（Peano 扫帚 $y'=\sqrt{y}$）**、**非全局 Lipschitz 有限时间爆破（$y'=y^2$）**、不连续无解；
- 高阶线性 ODE 基础：**Wronskian 行列式与 Abel 恒等式**（附一般函数 $W\equiv 0\not\Rightarrow$ 线性相关反例）、解空间维数 $=n$、**微分算子移位恒等式 $P(D)[t^k e^{rt}]=e^{rt}P(D+r)[t^k]$** 严证重根结构、实单根/重根/共轭复根通解，以及**待定系数法（含共振修正）**与**常数变易法（Variation of Parameters）**。

---

## 2. 从已知出发（平滑过渡）

从本章起，我们正式踏入**第 5 卷《微分方程与动力系统基础》**。
在第 08 章积分学中，你其实早已解过最简单的一类常微分方程：
$$y'(t) = g(t), \quad y(t_0) = y_0 \quad\Longrightarrow\quad y(t) = y_0 + \int_{t_0}^t g(s)\,ds$$
这里，右端变化率 $g(t)$ 只依赖时间 $t$，不依赖系统当前所处的状态 $y(t)$，所以直接做一次定积分就大功告成。

但自然界与现代应用数学中几乎所有真正迷人的演化过程，都具有**状态反馈（State Feedback）**：**此刻的变化速率 $y'(t)$ 取决于此刻的状态 $y(t)$ 本身**！例如：
- 种群越多、繁殖越快，但接近环境上限 $K$ 时增速放缓：$y' = r y(1 - y/K)$；
- 弹簧拉得越长、回弹加速度越大：$y'' + \omega^2 y = 0$；
- 梯度流沿负梯度方向持续下降：$\dot{\mathbf{x}}(t) = -\nabla f(\mathbf{x}(t))$（第 25 章与第 52 章的核心桥梁！）。

一旦未知函数 $y(t)$ 同时出现在方程左端的导数和右端的函数里，我们再也无法靠“两边直接积分”脱身——我们必须发展出一套既能**精确求解经典方程**、又能在方程根本没有初等闭式解时依然**严格判定解是否存在、唯一、稳定与否**的完整纯数学理论！

---

## 3. 核心直觉与几何图像（Intuition First）

### 直觉一：方向场是“满屏铺开的指路小箭头”，解曲线是“顺着箭头滑行的轨迹”
面对任意一阶常微分方程 $y' = f(t, y)$，你不需要会解它，就能立刻在 $(t, y)$ 平面上“看见”它！
方程 $y' = f(t, y)$ 本质上是一张**斜率指令表**：它告诉你在平面上每一个点 $(t, y)$ 处，凡是经过该点的解曲线，其切线斜率**必须恰好等于 $f(t, y)$**。
如果我们在网格的每个点 $(t, y)$ 画一根斜率为 $f(t, y)$ 的短小切线箭头，整张平面就铺满了**方向场（Direction Field / Slope Field）**；而给定初值 $y(t_0)=y_0$，求 ODE 的解无非就是把一粒没有质量的尘埃放在 $(t_0, y_0)$，让它**处处与脚下的指路箭头严格相切地顺流滑行**，滑出的轨迹就是**积分曲线（Integral Curve）**！

### 直觉二：为什么 Lipschitz 条件能锁死唯一性，而 $\sqrt{y}$ 会分裂成“扫帚”？
顺着方向场滑行时，两条轨迹能不能在某一点撞在一起并分叉？
- 如果流场速度对状态 $y$ 的变化率有界（即第 06 章的 **$L$-Lipschitz 条件** $|f(t,y_1)-f(t,y_2)| \le L|y_1-y_2|$），那么两条紧挨着的轨迹之间的距离 $\Delta y(t)$ 最多只能按指数速率 $|\Delta y(t)| \le |\Delta y_0| e^{L|t-t_0|}$ 拉开。如果它们在起点重合（$\Delta y_0 = 0$），那么 $0\cdot e^{L|t-t_0|} \equiv 0$——**它们永远不可能分开！** 这正是唯一性的灵魂！
- 反过来，考察 $y' = \sqrt{y}$ 在 $y=0$ 附近：$\frac{\partial(\sqrt{y})}{\partial y} = \frac{1}{2\sqrt{y}} \to +\infty$！在 $y=0$ 这条线上斜率对状态极度过敏（不是 Lipschitz 连续！），导致一粒放在 $(0, 0)$ 的尘埃既可以永远赖在 $y\equiv 0$ 上一动不动，也可以先赖着不动睡到任意时刻 $c \ge 0$，然后突然“苏醒”沿着抛物线 $y_c(t) = \frac{1}{4}(t-c)^2$ 顺滑起飞——从同一点生出无穷多条解，形成壮观的 **Peano 扫帚（Peano Brush）**！

### 直觉三：Picard 迭代就像“不断用方向场修正草图”，直到草图自己纹丝不动
怎么在根本算不出初等解析解时，从无到有地造出一个真实解？
先把微分方程改写成等价的积分方程 $y(t) = y_0 + \int_{t_0}^t f(s, y(s))\,ds$。现在玩一场“自我修正”游戏：
1. 先随便猜一条最傻的水平直线草图 $y_0(t) \equiv y_0$；
2. 沿着草图把脚下的方向场斜率积分一遍，画出第一版修正曲线 $y_1(t) = y_0 + \int_{t_0}^t f(s, y_0(s))\,ds$；
3. 把 $y_1$ 再塞回右端积分出 $y_2$，如此循环往复：$y_{k+1}(t) = y_0 + \int_{t_0}^t f(s, y_k(s))\,ds$！

奇妙的是，因为每积分一次就会在时间步长 $(t-t_0)^k$ 底下自动多出一个分母 $k$，迭代 $k$ 次后相邻两次草图的差距被**阶乘分母 $\frac{(L|t-t_0|)^k}{k!}$** 狠狠压扁！哪怕 Lipschitz 常数 $L$ 大如山岳，阶乘增长最终必胜指数增长，草图序列以**超指数速率**精准锁死到唯一真实解！

---

## 4. 严谨定义、核心定理与无跳步推导（Rigorous Core）

### 4.1 ODE 基本概念与四类经典一阶 ODE 解析解法

**定义 24.1（常微分方程与初值问题 IVP）**
含有一个自变量 $t$、未知函数 $y(t)$ 及其直到 $n$ 阶导数的方程
$$F\big(t,\, y,\, y',\, y'',\, \dots,\, y^{(n)}\big) = 0$$
称为 **$n$ 阶常微分方程（$n$-th Order Ordinary Differential Equation, ODE）**。
- 若方程能写成 $y^{(n)} = f(t, y, y', \dots, y^{(n-1)})$，称为**显式（正规）ODE**；
- 若关于未知函数及其各阶导数全部线性（即 $\sum_{k=0}^n a_k(t) y^{(k)} = g(t)$），称为**线性 ODE**，否则为**非线性 ODE**；
- 若右端显式不含自变量 $t$（如 $y' = f(y)$），称为**自治方程（Autonomous ODE）**（其解具有时间平移不变性：若 $y(t)$ 是解，则 $y(t-c)$ 也是解！）；
- 附带某点 $t_0$ 处的 $n$ 个初始状态 $y(t_0)=y_0,\; y'(t_0)=y_1,\;\dots,\; y^{(n-1)}(t_0)=y_{n-1}$ 的求解任务称为 **初值问题（Initial Value Problem, IVP / Cauchy 问题）**。

#### 四类经典一阶 ODE 的无跳步求解框架

**类型 1：可分离变量方程（Separable ODE）**
$$y' = g(t)\,h(y)$$
- **⚠️ 漏解预警（先找平衡解！）**：在两边除以 $h(y)$ 之前，**必须先解代数方程 $h(y^*) = 0$**！每一个实根 $y^*$ 都直接给出一条常值**平衡解（Equilibrium Solution）** $y(t) \equiv y^*$（它可能根本不包含在下面分离积分得到的通解族里！）。
- 在 $h(y) \neq 0$ 的区域内，分离变量并两边对 $t$ 积分（用第 08 章换元法 $\int \frac{y'(t)}{h(y(t))}\,dt = \int \frac{dy}{h(y)}$）：
  $$\int \frac{dy}{h(y)} \;=\; \int g(t)\,dt + C$$

**类型 2：一阶齐次方程（Homogeneous First-Order ODE）**
$$y' = F\!\left(\frac{y}{t}\right) \qquad (t \neq 0)$$
令比值换元 $u(t) := \frac{y(t)}{t} \iff y(t) = t\,u(t)$。由乘积求导得 $y' = u + t\,u'$，代入原方程得：
$$u + t\,u' = F(u) \;\implies\; t\,\frac{du}{dt} = F(u) - u$$
瞬间化为类型 1 的**可分离变量方程**！（同样注意检查 $F(u^*)=u^*$ 对应的直线解 $y = u^* t$！）

**类型 3：一阶线性 ODE 与积分因子法（Linear First-Order ODE & Integrating Factor）**
$$y' + p(t)\,y \;=\; q(t) \tag{24.1}$$
其中 $p, q$ 在开区间 $I$ 上连续。
- **如何自然“发明”积分因子？** 观察左端 $y' + p(t)y$，很像乘积求导 $(\mu y)' = \mu y' + \mu' y$！只要给方程两边同乘一个处处非零的辅助函数 $\mu(t)$，并要求它恰好满足 $\mu'(t) = \mu(t)p(t)$（可分离变量！解出一个特解即可）：
  $$\mu(t) \;:=\; \exp\!\left(\int_{t_0}^t p(s)\,ds\right) > 0 \tag{24.2}$$
  则左端神奇地打包成一个完美的全导数：
  $$\frac{d}{dt}\big(\mu(t)\,y(t)\big) = \mu(t)\,y'(t) + \mu(t)p(t)\,y(t) = \mu(t)\,q(t)$$
- 两边从 $t_0$ 积分到 $t$（设初值 $y(t_0) = y_0$，且注意到 $\mu(t_0)=1$）并同除以 $\mu(t)$，得到全区间 $I$ 上的**唯一精确解析解（常数变易公式雏形）**：
  $$y(t) \;=\; \underbrace{y_0\,\frac{1}{\mu(t)}}_{\text{齐次通解 } y_h(t)} \;+\; \underbrace{\frac{1}{\mu(t)}\int_{t_0}^t \mu(s)\,q(s)\,ds}_{\text{非齐次特解 } y_p(t)} \tag{24.3}$$
  （细品结构：与第 12 章线性方程组 $\mathbf{x} = \mathbf{x}_p + \ker\mathbf{A}$ 完全同构——线性 ODE 的全局解集同样是一个仿射子空间，且不存在有限时间爆破，只要 $p, q$ 在整个区间 $I$ 连续，解必然活满整个 $I$！）

**类型 4：Bernoulli 方程（非线性 $\to$ 线性化的经典桥梁）**
$$y' + p(t)\,y \;=\; q(t)\,y^\alpha \qquad (\alpha \in \mathbb{R}\setminus\{0, 1\}) \tag{24.4}$$
（当 $\alpha > 0$ 时先记下平衡解 $y\equiv 0$！）在 $y \neq 0$ 区域，两边同除以 $y^\alpha$ 得 $y^{-\alpha}y' + p(t)y^{1-\alpha} = q(t)$。
敏锐地注意到 $\frac{d}{dt}(y^{1-\alpha}) = (1-\alpha)y^{-\alpha}y'$！于是作非线性代换 $v(t) := y(t)^{1-\alpha}$，代入即得：
$$\frac{1}{1-\alpha}\,v' + p(t)\,v = q(t) \;\Longleftrightarrow\; v' + (1-\alpha)p(t)\,v \;=\; (1-\alpha)q(t) \tag{24.5}$$
非线性魔兽瞬间驯化成类型 3 的标准一阶线性 ODE！（见例题 24.1 用它 3 行解出 Logistic 方程！）

---

### 4.2 Grönwall 不等式与 Picard-Lindelöf 存在唯一性定理

现在进入本章最硬核的分析支柱。为了同时覆盖一阶标量方程与第 25 章的一阶向量系统，以下所有证明**天然适用于任意 $n$ 维向量系统 $\mathbf{y}'(t) = \mathbf{f}(t, \mathbf{y}(t))$**（为读起来最直观，我们用标量 $y, |\cdot|$ 书写，只需把 $|\cdot|$ 换成欧氏范数 $\|\cdot\|_2$，每一行证明一字不改全部适用于 $\mathbb{R}^n$！）。

#### 预备兵器：Grönwall 不等式（微分方程稳定性分析第一不等式！）

**引理 24.1（Grönwall 不等式——微分版与积分版）**
1. **微分版**：设 $u \in C^1([t_0, T])$，$a \in C([t_0, T])$，且对一切 $t\in[t_0, T]$ 满足微分不等式 $u'(t) \le a(t)\,u(t)$，则：
   $$u(t) \;\le\; u(t_0)\,\exp\!\left(\int_{t_0}^t a(s)\,ds\right) \qquad (\forall\, t\in[t_0, T]) \tag{24.6}$$
2. **积分版（常系数核心版）**：设 $u \in C([t_0, T])$ 非负，常数 $C \ge 0,\; L \ge 0$，且对一切 $t\in[t_0, T]$ 满足积分不等式
   $$u(t) \;\le\; C + L\int_{t_0}^t u(s)\,ds$$
   则必然有指数控制界：
   $$u(t) \;\le\; C\,e^{L(t-t_0)} \qquad (\forall\, t\in[t_0, T]) \tag{24.7}$$

**【无跳步完整证明】**
1. **证微分版（巧借积分因子！）**：定义严格正的辅助因子 $\phi(t) := \exp\!\left(-\int_{t_0}^t a(s)\,ds\right) > 0$。对乘积 $\phi(t)u(t)$ 求导：
   $$\frac{d}{dt}\big(\phi(t)\,u(t)\big) = \phi(t)\,u'(t) - a(t)\phi(t)\,u(t) = \phi(t)\big(u'(t) - a(t)u(t)\big) \;\le\; 0$$
   故 $\phi(t)u(t)$ 在 $[t_0, T]$ 上单调不增，即 $\phi(t)u(t) \le \phi(t_0)u(t_0) = u(t_0)$。两边同乘 $\phi(t)^{-1} = \exp(\int_{t_0}^t a(s)\,ds) > 0$ 立得式（24.6）！
2. **证积分版**：令右端积分项为 $w(t) := C + L\int_{t_0}^t u(s)\,ds$。由第 08 章微积分基本定理 FTC I，$w \in C^1([t_0, T])$ 且 $w(t_0) = C$；由已知条件 $u(t) \le w(t)$ 且 $L \ge 0$，求导得：
   $$w'(t) = L\,u(t) \;\le\; L\,w(t)$$
   直接对 $w(t)$ 套用刚才证好的微分版（24.6）（取 $a(s)\equiv L$），得 $w(t) \le w(t_0)e^{L(t-t_0)} = C e^{L(t-t_0)}$。最后结合 $u(t) \le w(t)$，即得 $u(t) \le C e^{L(t-t_0)}$！$\blacksquare$
   （注：对称地，在区间 $[t_0-h, t_0]$ 向过去回溯时，同样有 $u(t) \le C e^{L|t-t_0|}$！）

---

#### 核心基石：Picard-Lindelöf 局部存在唯一性定理

考虑初值问题（IVP）：
$$y'(t) = f(t, y(t)), \qquad y(t_0) = y_0 \tag{24.8}$$
记以初值点 $(t_0, y_0)$ 为中心的闭矩形区域：
$$R := [t_0 - a,\, t_0 + a] \times [y_0 - b,\, y_0 + b] \subset \mathbb{R}^2 \qquad (a > 0,\; b > 0)$$

**定义 24.2（关于状态变量 $y$ 的 Lipschitz 条件）**
称 $f(t, y)$ 在区域 $R$ 上关于状态变量 $y$ 满足 **$L$-Lipschitz 条件**，如果存在常数 $L \ge 0$，使得对一切 $(t, y_1), (t, y_2) \in R$ 均有：
$$\big|f(t, y_1) - f(t, y_2)\big| \;\le\; L\,|y_1 - y_2| \tag{24.9}$$
（**最常用的充分判据**：若偏导数 $\frac{\partial f}{\partial y}$ 在紧矩形 $R$ 上连续，由第 19 章多元极值定理有界 $L := \max_R |\partial_y f| < \infty$，再由第 07 章 Lagrange 中值定理自动满足 $L$-Lipschitz 条件！）

**引理 24.2（微分方程 $\iff$ Volterra 积分方程）**
设 $f$ 在 $R$ 上连续，$I = [t_0-h, t_0+h]$（$h \le a$）。函数 $y: I \to [y_0-b, y_0+b]$ 是 IVP（24.8）的 $C^1(I)$ 解，**当且仅当** $y \in C(I)$ 且满足 **Volterra 积分方程**：
$$y(t) \;=\; y_0 + \int_{t_0}^t f\big(s,\, y(s)\big)\,ds \qquad (\forall\, t\in I) \tag{24.10}$$
**证明**：$(\Rightarrow)$ 对 $y'(s) = f(s, y(s))$ 两边从 $t_0$ 到 $t$ 积分调用 FTC II 立得；$(\Leftarrow)$ 若 $y\in C(I)$ 满足（24.10），则复合函数 $s \mapsto f(s, y(s))$ 连续，由 FTC I 知右端可微且导数为 $f(t, y(t))$（故 $y\in C^1(I)$），代入 $t=t_0$ 得 $y(t_0) = y_0 + 0 = y_0$！$\blacksquare$

---

**定理 24.3（Picard-Lindelöf 局部存在唯一性定理与初值连续依赖性）**
设 $f(t, y)$ 在闭矩形 $R = [t_0-a, t_0+a]\times[y_0-b, y_0+b]$ 上**连续**，且关于 $y$ 满足 **$L$-Lipschitz 条件（24.9）**。由紧集连续必有界，记 $M := \max_{(t,y)\in R} |f(t, y)| < \infty$（若 $M=0$ 则 $y\equiv y_0$ 平凡唯一，下设 $M > 0$），取安全时间半宽：
$$h \;:=\; \min\!\left\{a,\; \frac{b}{M}\right\} > 0 \tag{24.11}$$
则在闭区间 $I := [t_0 - h,\, t_0 + h]$ 上：
1. **存在性**：IVP（24.8）至少存在一个 $C^1(I)$ 解 $y^*(t)$，且满足 $|y^*(t) - y_0| \le b$；
2. **唯一性**：该解在 $I$ 上**严格唯一**；
3. **初值连续依赖性**：若 $\tilde{y}(t)$ 是同方程在另一初值 $\tilde{y}(t_0)=\tilde{y}_0$ 下的解（仍在 $R$ 内），则对一切 $t\in I$：
   $$\big|y^*(t) - \tilde{y}(t)\big| \;\le\; |y_0 - \tilde{y}_0|\,e^{L|t - t_0|} \tag{24.12}$$

**【零跳步完整自洽证明（不依赖第 30 章抽象 Banach 不动点，直击阶乘收敛本质！）】**
只就右半区间 $[t_0, t_0+h]$ 书写（左半区间 $[t_0-h, t_0]$ 完全对称，将 $t-t_0$ 替换为 $|t-t_0|$ 即可）。

- **第一步：构造 Picard 逐次逼近序列并验证绝不跑出矩形 $R$**
  递归定义函数列 $\{y_k(t)\}_{k=0}^\infty \subset C([t_0, t_0+h])$：
  $$y_0(t) \equiv y_0, \qquad y_{k+1}(t) := y_0 + \int_{t_0}^t f\big(s,\, y_k(s)\big)\,ds \qquad (k = 0, 1, 2, \dots)$$
  用数学归纳法验证每一步都良定义且不越界（$|y_k(t) - y_0| \le b$）：
  - $k = 0$ 时 $|y_0(t) - y_0| = 0 \le b$ 显然成立；
  - 若 $y_k \in C([t_0, t_0+h])$ 且图像全在 $R$ 内，则 $s\mapsto f(s, y_k(s))$ 连续且 $|f(s, y_k(s))| \le M$，从而 $y_{k+1}$ 良定义、连续，且由安全时间宽 $h \le b/M$：
    $$|y_{k+1}(t) - y_0| \;\le\; \int_{t_0}^t |f(s, y_k(s))|\,ds \;\le\; M(t - t_0) \;\le\; M h \;\le\; b$$
  因此**所有迭代曲线 $y_k(t)$ 都被牢牢锁在矩形 $R$ 内部！**（这就是 $h = \min\{a, b/M\}$ 神秘界限的几何来源——以最大允许斜率 $M$ 冲刺，走出矩形顶盖或底盖至少要花时间 $b/M$！）

- **第二步：归纳严证相邻迭代差的阶乘衰减界（超指数收敛的核心奇迹！）**
  我们用数学归纳法证明：对一切整数 $k \ge 0$ 与一切 $t \in [t_0, t_0+h]$，均有
  $$\big|y_{k+1}(t) - y_k(t)\big| \;\le\; M\,L^k\,\frac{(t - t_0)^{k+1}}{(k+1)!} \tag{24.13}$$
  - **奠基（$k=0$）**：$|y_1(t) - y_0(t)| = \left|\int_{t_0}^t f(s, y_0)\,ds\right| \le M(t-t_0) = M L^0 \frac{(t-t_0)^1}{1!}$，成立！
  - **归纳递推（$k-1 \to k$）**：利用 $L$-Lipschitz 条件（24.9）与归纳假设：
    $$\begin{aligned}
    \big|y_{k+1}(t) - y_k(t)\big| &= \left|\int_{t_0}^t \Big(f(s, y_k(s)) - f(s, y_{k-1}(s))\Big)\,ds\right| \\
    &\le L\int_{t_0}^t |y_k(s) - y_{k-1}(s)|\,ds \\
    &\le L\int_{t_0}^t M L^{k-1}\,\frac{(s - t_0)^k}{k!}\,ds = M\,L^k\,\frac{(t - t_0)^{k+1}}{(k+1)!}
    \end{aligned}$$
  归纳完成！（注意：这里**完全不需要**要求 $Lh < 1$！阶乘分母 $(k+1)!$ 无论 $L$ 多大都能强行压垮分子！）

- **第三步：Weierstrass $M$-判别法证一致收敛，并验证极限函数 $y^*$ 满足积分方程**
  将 $y_n(t)$ 写成裂项级数部分和：$y_n(t) = y_0 + \sum_{k=0}^{n-1} \big(y_{k+1}(t) - y_k(t)\big)$。
  由式（24.13），通项在 $[t_0, t_0+h]$ 上被与 $t$ 无关的正项常数控制：
  $$\sup_{t\in[t_0, t_0+h]} |y_{k+1}(t) - y_k(t)| \;\le\; M L^k\frac{h^{k+1}}{(k+1)!} =: c_k$$
  而常数级数 $\sum_{k=0}^\infty c_k = \frac{M}{L}(e^{Lh}-1) < \infty$（$L=0$ 时为 $Mh < \infty$）绝对收敛！
  由级数一致收敛的 Weierstrass $M$-判别法（第 05–06 章：一致收敛的连续函数列极限必连续！），存在连续函数 $y^* \in C([t_0, t_0+h])$ 使 $y_k \rightrightarrows y^*$ 一致收敛，且 $|y^*(t)-y_0|\le b$。
  进一步，由于 $|f(s, y_k(s)) - f(s, y^*(s))| \le L|y_k(s) - y^*(s)| \le L\|y_k - y^*\|_\infty \to 0$，积分与极限合法交换：
  $$\left|\int_{t_0}^t f(s, y_k(s))\,ds - \int_{t_0}^t f(s, y^*(s))\,ds\right| \;\le\; L h\,\|y_k - y^*\|_\infty \;\xrightarrow{\;k\to\infty\;}\; 0$$
  对递归式 $y_{k+1}(t) = y_0 + \int_{t_0}^t f(s, y_k(s))\,ds$ 两边令 $k\to\infty$，立得 $y^*(t) = y_0 + \int_{t_0}^t f(s, y^*(s))\,ds$！由引理 24.2，$y^*$ 是 IVP（24.8）的 $C^1$ 解！**存在性证毕！**

- **第四步：用 Grönwall 不等式一箭双雕证明唯一性与初值连续依赖性**
  设 $y^*(t)$ 与 $\tilde{y}(t)$ 分别是初值 $y_0$ 与 $\tilde{y}_0$ 下的两个解（都在 $R$ 内）。记差值非负连续函数 $u(t) := |y^*(t) - \tilde{y}(t)|$。将两者写成积分方程相减并取绝对值：
  $$\begin{aligned}
  u(t) = |y^*(t) - \tilde{y}(t)| &= \left|(y_0 - \tilde{y}_0) + \int_{t_0}^t \Big(f(s, y^*(s)) - f(s, \tilde{y}(s))\Big)\,ds\right| \\
  &\le |y_0 - \tilde{y}_0| + L\int_{t_0}^t |y^*(s) - \tilde{y}(s)|\,ds = |y_0 - \tilde{y}_0| + L\int_{t_0}^t u(s)\,ds
  \end{aligned}$$
  直接套用**积分版 Grönwall 不等式（24.7）**（取 $C = |y_0 - \tilde{y}_0|$），瞬间得到式（24.12）：
  $$|y^*(t) - \tilde{y}(t)| \;\le\; |y_0 - \tilde{y}_0|\,e^{L|t - t_0|}$$
  特别当两者同初值 $\tilde{y}_0 = y_0$ 时，右端恒等于 $0 \implies u(t) \equiv 0 \implies y^*(t) \equiv \tilde{y}(t)$！**唯一性与连续依赖性同时圆满证毕！**$\blacksquare$

---

#### ⚠️ 条件敏感度深度体检：三大定理边界破裂反例！

读懂 Picard-Lindelöf 定理的真正标志，是清清楚楚知道**缺了哪条假设、方程会以何种方式崩塌**：

| 缺失条件 | 经典反例 IVP | 崩塌现象与精确剖析 |
| :--- | :--- | :--- |
| **1. 缺失 $y$-Lipschitz 条件**（仅保持连续） | $y' = \sqrt{|y|},\; y(0) = 0$ | **存在但不唯一（Peano 扫帚）**：在 $y=0$ 处 $\partial_y(\sqrt{y}) = \frac{1}{2\sqrt{y}}\to\infty$，不满足任何 Lipschitz 界！对任意实数 $c \ge 0$，函数 $y_c(t) := \begin{cases}0, & t\le c \\ \frac{1}{4}(t-c)^2, & t>c\end{cases}$ 全都是 $C^1(\mathbb{R})$ 精确解（再加上 $y_\infty\equiv 0$），同一初值生出不可数无穷多解！（注：仅靠连续性虽保局部存在——**Peano 存在定理**，但绝不保唯一！） |
| **2. 仅局部 Lipschitz，非全局 Lipschitz** | $y' = y^2,\; y(0) = y_0 > 0$ | **局部唯一但有限时间爆破（Finite-Time Blow-up）**：$\partial_y(y^2) = 2y$ 在任何有界矩形上有界，但在全实轴 $\mathbb{R}$ 上无界！分离变量解出唯一解 $y(t) = \frac{y_0}{1 - y_0 t}$，在有限时刻 $t^* = \frac{1}{y_0}$ 冲向 $+\infty$，无法延拓到 $[0,\infty)$！（反之，若 $f$ 在整个条带 $[t_0, T]\times\mathbb{R}$ 上满足**全局 $L$-Lipschitz**，则 Picard 迭代无需 $b/M$ 截断，解必然存在且唯一地活满整个 $[t_0, T]$！） |
| **3. 缺失连续性** | $y' = \begin{cases}1, & y\le 0\\ -1, & y>0\end{cases},\; y(0)=0$ | **经典 $C^1$ 解根本不存在**：在 $y=0$ 下方箭头向上推、在 $y=0$ 上方箭头向下压，任何离开 $0$ 的尝试都被瞬间打回，但若停在 $y\equiv 0$ 则 $y'=0 \neq 1 = f(t,0)$，矛盾！ |

---

### 4.3 高阶常系数线性 ODE：Wronskian、特征方程与特解通法

考察 $n$ 阶线性 ODE（首项系数 $a_n(t) \neq 0$，两边同除可标准化为首一形式）：
$$y^{(n)} + p_{n-1}(t)\,y^{(n-1)} + \cdots + p_1(t)\,y' + p_0(t)\,y \;=\; g(t) \tag{24.14}$$
当 $g(t) \equiv 0$ 时称为对应的**齐次线性 ODE**，记线性微分算子 $\mathcal{L}[y] := y^{(n)} + \sum_{k=0}^{n-1} p_k(t)y^{(k)}$。

#### 1. 解空间维数 $= n$ 与 Wronskian / Abel 恒等式

把任意 $n$ 阶线性 ODE 写成一阶 $n$ 维向量系统 $\mathbf{u} := (y, y', \dots, y^{(n-1)})^\top$，它满足线性方程组 $\mathbf{u}' = \mathbf{A}(t)\mathbf{u} + \mathbf{b}(t)$（见第 25 章），在系数 $p_k, g$ 连续的区间 $I$ 上自动满足**全局 Lipschitz 条件**！由此由向量版 Picard-Lindelöf 定理立得：
- 对任意初始向量 $\mathbf{c} = (c_0, c_1, \dots, c_{n-1})^\top \in \mathbb{R}^n$，齐次方程 $\mathcal{L}[y] = 0$ 存在唯一解 $y_{\mathbf{c}} \in C^n(I)$；
- 映射 $\mathbf{c} \mapsto y_{\mathbf{c}}$ 是 $\mathbb{R}^n \to \ker(\mathcal{L})$ 的**线性同构**（第 11 章！），因此**$n$ 阶齐次线性 ODE 的全部解严格构成一个 $n$ 维向量空间**！
- 非齐次方程 $\mathcal{L}[y] = g$ 的通解构成仿射空间：$y(t) = y_p(t) + \sum_{k=1}^n c_k y_k(t)$（其中 $\{y_1,\dots,y_n\}$ 是齐次解空间的一组基，称为**基本解组 Fundamental Set of Solutions**）。

如何检验 $n$ 个齐次解 $y_1,\dots,y_n$ 线性无关（构成基本解组）？引入 **Wronskian 行列式**：
$$W(y_1,\dots,y_n)(t) \;:=\; \det\begin{bmatrix}
y_1(t) & y_2(t) & \cdots & y_n(t) \\
y_1'(t) & y_2'(t) & \cdots & y_n'(t) \\
\vdots & \vdots & \ddots & \vdots \\
y_1^{(n-1)}(t) & y_2^{(n-1)}(t) & \cdots & y_n^{(n-1)}(t)
\end{bmatrix} \tag{24.15}$$

**定理 24.4（Abel 恒等式与基本解组判别定理）**
设 $y_1,\dots,y_n$ 是 $n$ 阶齐次线性 ODE $\mathcal{L}[y]=0$（系数 $p_k\in C(I)$）的 $n$ 个解，则对任意 $t, t_0 \in I$ 严格成立 **Abel 恒等式**：
$$W(t) \;=\; W(t_0)\,\exp\!\left(-\int_{t_0}^t p_{n-1}(s)\,ds\right) \tag{24.16}$$
由此立刻得出震撼推论：对同一齐次线性 ODE 的 $n$ 个解，$W(t)$ 要么在 $I$ 上**处处非零**（当且仅当 $\{y_1,\dots,y_n\}$ 线性无关，构成基本解组），要么在 $I$ 上**恒等于零**（当且仅当线性相关）——绝不可能在某点为零而在另一点非零！

**【无跳步证明（行列式逐行求导神技！）】**
由第 13 章行列式对各行的多重线性性，对 $n\times n$ 矩阵行列式 $\det[\mathbf{r}_1(t)^\top; \dots; \mathbf{r}_n(t)^\top]$ 求导等于“每次只对第 $i$ 行求导、其余行保持不变”的 $n$ 个行列式之和！
在 $W(t)$ 中，第 $i$ 行恰好是第 $i-1$ 行的导数（$\mathbf{r}_i = \mathbf{r}_{i-1}'$）。于是对前 $n-1$ 行求导后，第 $i$ 行变成 $\mathbf{r}_i' = \mathbf{r}_{i+1}$，与原本的第 $i+1$ 行**完全重合**，行列式直接归零！因此**唯一存活的只有对最后一行（第 $n$ 行）求导的那一个行列式**：
$$W'(t) = \det\begin{bmatrix} \mathbf{r}_1^\top \\ \vdots \\ \mathbf{r}_{n-1}^\top \\ (y_1^{(n)},\dots,y_n^{(n)}) \end{bmatrix}$$
将齐次 ODE $y_j^{(n)} = -p_{n-1}(t)y_j^{(n-1)} - \cdots - p_0(t)y_j$ 代入最后一行！其中含 $p_0, p_1, \dots, p_{n-2}$ 的线性组合分别与第 $1, 2, \dots, n-1$ 行成比例，由第 13 章行列式行倍加不变性全部被消掉，只剩下 $-p_{n-1}(t)$ 乘以原第 $n$ 行：
$$W'(t) \;=\; -p_{n-1}(t)\,W(t)$$
这是一阶线性齐次 ODE，用式（24.3）直接解出 $W(t) = W(t_0)\exp(-\int_{t_0}^t p_{n-1}(s)\,ds)$！
最后检验线性无关充要性：若在某点 $t_0$ 有 $W(t_0)=0$，则初值矩阵奇异，存在非零常数 $\mathbf{c}\in\mathbb{R}^n$ 使组合解 $y(t):=\sum c_k y_k(t)$ 满足全零初值 $y(t_0)=\cdots=y^{(n-1)}(t_0)=0$，由 Picard-Lindelöf 唯一性必有 $y(t)\equiv 0$（线性相关！）；反之若线性相关则各列线性相关必致 $W(t)\equiv 0$！$\blacksquare$

> ⚠️ **易错陷阱（Peano 经典警示）**：Abel 恒等式与“$W\equiv 0\iff$ 线性相关”**仅对同一个齐次线性 ODE 的解成立**！对于**任意**光滑函数，可能出现线性无关却 $W(t)\equiv 0$：例如 $y_1(t) = t^3$ 与 $y_2(t) = |t|^3$ 在 $\mathbb{R}$ 上 $C^2$ 光滑且线性无关（在 $t>0$ 相等、$t<0$ 相反），却处处有 $W(t) = t^3(3t|t|) - |t|^3(3t^2) \equiv 0$！（因为它们不可能同时是系数连续的二阶齐次线性 ODE 的解！）

---

#### 2. 常系数齐次线性 ODE：算子移位恒等式 3 行揭秘重根由来！

当系数 $a_0,\dots,a_n\in\mathbb{R}$ 全为常数（$a_n\neq 0$）时，引入微分算子 $D := \frac{d}{dt}$ 与**特征多项式（Characteristic Polynomial）** $P(r) := a_n r^n + a_{n-1} r^{n-1} + \cdots + a_1 r + a_0$，齐次方程紧凑写作：
$$P(D)[y] = 0$$
因为 $(D - r)[e^{rt}u(t)] = e^{rt}u'(t) = e^{rt}\,D[u(t)]$，改写即得 $D[e^{rt}u] = e^{rt}(D+r)[u]$；反复迭代 $k$ 次得 $D^k[e^{rt}u] = e^{rt}(D+r)^k[u]$，按线性组合叠加立得极其优雅的**指数算子移位恒等式（Exponential Shift Formula）**：
$$P(D)\big[e^{rt}\,u(t)\big] \;=\; e^{rt}\,P(D + r)\big[u(t)\big] \tag{24.17}$$
**一举破解全部特征根奥秘**：
1. **单实根 $r$**（$P(r)=0$）：取 $u(t)\equiv 1$，得 $P(D)[e^{rt}] = e^{rt}P(r) = 0$，给出解 $e^{rt}$；
2. **$m$ 重根 $r$**（即 $P(r) = P'(r) = \cdots = P^{(m-1)}(r) = 0$，多项式可因式分解为 $P(\lambda) = Q(\lambda)(\lambda - r)^m$）：
   于是 $P(D + r) = Q(D + r)\,D^m$！现在任取多项式 $u(t) = t^k$（$k = 0, 1, \dots, m-1$），因为 $m$ 阶导数 $D^m[t^k] \equiv 0$，代入式（24.17）瞬间得：
   $$P(D)\big[t^k e^{rt}\big] \;=\; e^{rt}\,Q(D+r)\,\underbrace{D^m[t^k]}_{\equiv\, 0} \;\equiv\; 0 \qquad (k = 0, 1, \dots, m-1)$$
   **这就彻底解释了为什么 $m$ 重特征根精确衍生出 $m$ 个线性无关解 $e^{rt},\; t e^{rt},\; \dots,\; t^{m-1} e^{rt}$！**
3. **共轭复根 $r = \alpha \pm i\beta$（$\beta > 0$，重数 $m$）**：由第 04 章实系数多项式复根共轭成对定理与欧拉公式 $e^{(\alpha+i\beta)t} = e^{\alpha t}\cos(\beta t) + i\,e^{\alpha t}\sin(\beta t)$，因 $P(D)$ 是实算子，复解的实部与虚部各自都是实齐次解！由此得到 $2m$ 个线性无关实基函数：
   $$t^k e^{\alpha t}\cos(\beta t), \qquad t^k e^{\alpha t}\sin(\beta t) \qquad (k = 0, 1, \dots, m-1)$$
   总计 $n$ 个解（计入代数重数），通过 Vandermonde / 指数独立性恰构成 $n$ 维基本解组！

---

#### 3. 非齐次特解两大通法：待定系数法与常数变易法

1. **待定系数法（Undetermined Coefficients，适合指数/多项式/正余弦右端）**：
   若 $g(t) = Q_d(t)\,e^{\alpha t}\cos(\beta t)$（或含 $\sin(\beta t)$，$Q_d$ 为 $d$ 次多项式），查看复数 $\alpha + i\beta$ 在特征方程 $P(r)=0$ 中的重数 $s$（不是根则 $s=0$，是 $m$ 重根则 $s=m$）：
   - **共振修正原理**：若 $s > 0$，原拟设项会被 $P(D)$ 湮灭（归零！），由算子移位公式（24.17），只需整体乘以 **$t^s$** 避开零核即可！
   - 标准试探特解：$y_p(t) = t^s e^{\alpha t}\big(A_d(t)\cos(\beta t) + B_d(t)\sin(\beta t)\big)$（若 $\beta=0$ 则仅保留 $t^s e^{\alpha t}A_d(t)$），代回原方程对比系数即得！

2. **常数变易法（Variation of Parameters，通杀任意连续右端 $g(t)$！）**：
   对于任意二阶首一线性 ODE $y'' + p(t)y' + q(t)y = g(t)$，已知齐次基本解组 $\{y_1(t), y_2(t)\}$（Wronskian $W(t) = y_1 y_2' - y_1' y_2 \neq 0$）。Lagrange 的天才构想是把齐次通解 $c_1 y_1 + c_2 y_2$ 中的**常数 $c_1, c_2$ 升级为未知函数 $u_1(t), u_2(t)$**：
   $$y_p(t) := u_1(t)\,y_1(t) + u_2(t)\,y_2(t)$$
   求一阶导数：$y_p' = (u_1 y_1' + u_2 y_2') + (u_1' y_1 + u_2' y_2)$。由于我们有两个自由函数却只有一个方程，主动施加一个**消去二阶导数 $u_1'', u_2''$ 的辅助约束** $u_1' y_1 + u_2' y_2 \equiv 0$！
   再求二阶导数：$y_p'' = u_1 y_1'' + u_2 y_2'' + u_1' y_1' + u_2' y_2'$。代入原 ODE，利用 $\mathcal{L}[y_1]=\mathcal{L}[y_2]=0$，所有不含 $u_1', u_2'$ 的项全部神奇归零，只留下一个清爽的 $2\times 2$ 线性方程组：
   $$\begin{bmatrix} y_1(t) & y_2(t) \\ y_1'(t) & y_2'(t) \end{bmatrix}\begin{bmatrix} u_1'(t) \\ u_2'(t) \end{bmatrix} \;=\; \begin{bmatrix} 0 \\ g(t) \end{bmatrix}$$
   由第 13 章 Cramer 法则立即解出 $u_1', u_2'$ 并积分，得到**二阶常数变易通用公式**：
   $$u_1'(t) = -\frac{y_2(t)\,g(t)}{W(t)}, \quad u_2'(t) = \frac{y_1(t)\,g(t)}{W(t)} \;\implies\; y_p(t) = \int_{t_0}^t \frac{y_1(s)y_2(t) - y_2(s)y_1(t)}{W(s)}\,g(s)\,ds \tag{24.18}$$
   （一般 $n$ 阶完全平行：施加 $n-1$ 条约束 $\sum_{j=1}^n u_j' y_j^{(k)} = 0$（$k=0,\dots,n-2$）与最后一条 $\sum_{j=1}^n u_j' y_j^{(n-1)} = g(t)$，系数矩阵恰好是 $n\times n$ Wronskian 矩阵，Cramer 法则一步解出每个 $u_j'(t)$！）

---

## 5. 经典手算例题精讲（Worked Examples）

### 例题 24.1（积分因子法实战 + Bernoulli 方程精确求解 Logistic 模型）
1. 求解一阶线性初值问题：$t\,y' + 2y = t^3 e^t,\quad y(1) = 0$（$t > 0$）；
2. 用 Bernoulli 线性化方法完整求解 Logistic 方程初值问题：$y' = r\,y\!\left(1 - \frac{y}{K}\right),\quad y(0) = y_0 > 0$（常数 $r, K > 0$）。

**【分步手推解答】**
1. **标准一阶线性积分因子法**：
   - **先化为首一标准形**（千万别忘了两边除以首项系数 $t$！）：$y' + \frac{2}{t}\,y = t^2 e^t$（$t > 0$），故 $p(t)=\frac{2}{t},\; q(t)=t^2 e^t$；
   - 计算积分因子：$\mu(t) = \exp\!\left(\int \frac{2}{t}\,dt\right) = e^{2\ln t} = t^2$；
   - 两边同乘 $t^2$，左端精准打包为全导数：
     $$\frac{d}{dt}\big(t^2 y(t)\big) = t^4 e^t$$
   - 反复应用第 08 章分部积分（对 $t^4 e^t$ 列表格降次 4 次）：
     $$\int t^4 e^t\,dt = \big(t^4 - 4t^3 + 12t^2 - 24t + 24\big)e^t + C$$
   - 代入初值 $t=1, y(1)=0$：$0 = (1 - 4 + 12 - 24 + 24)e + C = 9e + C \implies C = -9e$；
   - 两边同除以 $t^2$ 得精确解：
     $$y(t) \;=\; \frac{\big(t^4 - 4t^3 + 12t^2 - 24t + 24\big)e^t - 9e}{t^2} \qquad (t > 0)$$
2. **Bernoulli 线性化求解 Logistic 方程**：
   - 展开为 Bernoulli 标准形（$\alpha = 2$）：$y' - r y = -\frac{r}{K}y^2$（先记下平衡解 $y\equiv 0$，此外显然 $y\equiv K$ 也是平衡解）；
   - 当 $y_0 > 0$ 时（由唯一性解不会跨过 $y\equiv 0$），作倒数代换 $v(t) := y(t)^{1-2} = \frac{1}{y(t)}$，则 $v' = -y^{-2}y'$，代入式（24.5）立得常系数一阶线性 ODE：
     $$v' + r\,v = \frac{r}{K}, \qquad v(0) = \frac{1}{y_0}$$
   - 乘积分因子 $e^{rt}$：$\frac{d}{dt}(e^{rt}v) = \frac{r}{K}e^{rt} \implies e^{rt}v(t) - \frac{1}{y_0} = \frac{1}{K}(e^{rt} - 1)$；
   - 解出 $v(t) = \frac{1}{K} + \left(\frac{1}{y_0}-\frac{1}{K}\right)e^{-rt}$，取倒数即得著名的 **Logistic S 形曲线闭式解**：
     $$y(t) \;=\; \frac{K\,y_0}{y_0 + (K - y_0)e^{-rt}}$$
   - 顺手验算拐点（最快增长位置）：$y'' = r y'(1 - 2y/K) = 0 \implies y = K/2$！并且当 $t\to+\infty$ 时，无论正初值 $y_0$ 在 $K$ 下方还是上方，$y(t) \to K$（吸引平衡解）！$\blacksquare$

---

### 例题 24.2（手算 Picard 逐次逼近收敛 + Grönwall 初值扰动界）
考察初值问题 $y' = y + t,\quad y(0) = 1$：
1. 从 $y_0(t) \equiv 1$ 出发，手推前 4 步 Picard 迭代 $y_1, y_2, y_3, y_4$，归纳出通项公式 $y_k(t)$ 并取 $k\to\infty$ 验证其收敛至精确解 $y^*(t) = 2e^t - t - 1$；
2. 若初值产生微小误差 $\tilde{y}(0) = 1 + \delta$，用 Grönwall 不等式估计 $|y^*(t)-\tilde{y}(t)|$ 在 $[0, T]$ 上的上界，并与精确解之差对比。

**【分步手推解答】**
1. **手算 Picard 迭代与通项归纳**：
   积分算子为 $y_{k+1}(t) = 1 + \int_0^t (y_k(s) + s)\,ds$。逐次代入：
   - $y_0(t) = 1$；
   - $y_1(t) = 1 + \int_0^t (1 + s)\,ds = 1 + t + \frac{t^2}{2}$；
   - $y_2(t) = 1 + \int_0^t \left(1 + 2s + \frac{s^2}{2}\right)ds = 1 + t + t^2 + \frac{t^3}{6}$；
   - $y_3(t) = 1 + \int_0^t \left(1 + 2s + s^2 + \frac{s^3}{6}\right)ds = 1 + t + t^2 + \frac{t^3}{3} + \frac{t^4}{24}$；
   - $y_4(t) = 1 + \int_0^t \left(1 + 2s + s^2 + \frac{s^3}{3} + \frac{s^4}{24}\right)ds = 1 + t + t^2 + \frac{t^3}{3} + \frac{t^4}{12} + \frac{t^5}{120}$。
   观察系数规律（$t^2$ 项为 $\frac{2}{2!}$，$t^3$ 项为 $\frac{2}{3!}$，$t^4$ 项为 $\frac{2}{4!}$，唯有最高次项 $t^{k+1}$ 系数是 $\frac{1}{(k+1)!}$！），易用归纳法严证对一切 $k \ge 1$：
   $$y_k(t) \;=\; 1 + t + 2\sum_{j=2}^k \frac{t^j}{j!} + \frac{t^{k+1}}{(k+1)!} \;=\; 2\sum_{j=0}^k \frac{t^j}{j!} - t - 1 + \frac{t^{k+1}}{(k+1)!}$$
   当 $k\to\infty$ 时，$\sum_{j=0}^k \frac{t^j}{j!} \to e^t$ 且 $\frac{t^{k+1}}{(k+1)!} \to 0$，于是 $y_k(t)$ 在任意紧区间上一致收敛至精确解 **$y^*(t) = 2e^t - t - 1$**！（直接验算：$(y^*)' = 2e^t - 1 = (2e^t - t - 1) + t = y^* + t$ 且 $y^*(0) = 1$！）
2. **Grönwall 界 vs 真实误差**：
   此处 $f(t, y) = y + t$ 满足全局 Lipschitz 常数 $L = 1$（$|\partial_y f| \equiv 1$）。由定理 24.3 式（24.12），对任意 $t \ge 0$：
   $$|y^*(t) - \tilde{y}(t)| \;\le\; |y_0 - \tilde{y}_0|\,e^{1\cdot t} = |\delta|\,e^t$$
   而真实解 $\tilde{y}(t) = (2+\delta)e^t - t - 1$，真实误差 $|y^*(t) - \tilde{y}(t)| = |\delta|e^t$——**Grönwall 不等式在线性方程上竟然精确取等（最紧界）！**$\blacksquare$

---

### 例题 24.3（高阶常系数 ODE 全景战：特征根共振 + 常数变易法）
1. 求解二阶初值问题：$y'' - 4y' + 4y = 6e^{2t},\quad y(0) = 1,\; y'(0) = 0$；
2. 求非齐次二阶 ODE $y'' + y = \sec t$ 在区间 $t\in\left(-\frac{\pi}{2}, \frac{\pi}{2}\right)$ 上的精确通解。

**【分步手推解答】**
1. **重根共振 + 待定系数法**：
   - 特征方程 $r^2 - 4r + 4 = (r - 2)^2 = 0$，有**二重实根 $r = 2$**（$s = 2$），故齐次通解为
     $$y_h(t) = (c_1 + c_2 t)e^{2t}$$
   - 右端 $g(t) = 6e^{2t}$ 的指数 $\alpha = 2$ 恰好撞上特征方程的二重根！因此必须乘 $t^2$ 做共振修正，设试探特解 $y_p(t) = A t^2 e^{2t}$；
   - **巧用算子移位恒等式（24.17）一秒求 $A$**（绝不用痛苦展开乘积二阶导！）：
     $$(D - 2)^2\big[A t^2 e^{2t}\big] = e^{2t}\,D^2[A t^2] = e^{2t}\cdot(2A) \equiv 6e^{2t} \;\implies\; A = 3$$
     （哇！用算子移位恒等式一步心算出 $A=3$，彻底告别冗长求导！）
   - 完整通解 $y(t) = (c_1 + c_2 t + 3t^2)e^{2t}$。代入初值：
     - $y(0) = c_1 = 1$；
     - $y'(t) = (c_2 + 6t)e^{2t} + 2(c_1 + c_2 t + 3t^2)e^{2t} \implies y'(0) = c_2 + 2c_1 = 0 \implies c_2 = -2$。
     故唯一解为 **$y(t) = (1 - 2t + 3t^2)e^{2t}$**！
2. **常数变易法攻克非初等拟设项 $\sec t$**：
   - 齐次方程 $y'' + y = 0$ 特征根 $r = \pm i$，基本解组为 $y_1(t) = \cos t,\; y_2(t) = \sin t$；
   - 计算 Wronskian：$W(t) = \det\begin{bmatrix}\cos t & \sin t \\ -\sin t & \cos t\end{bmatrix} = \cos^2 t + \sin^2 t \equiv 1$；
   - 直接代入常数变易公式（24.18）（$g(t) = \sec t = \frac{1}{\cos t}$，且在 $(-\frac{\pi}{2}, \frac{\pi}{2})$ 上 $\cos t > 0$）：
     $$u_1'(t) = -\frac{\sin t \cdot \sec t}{1} = -\frac{\sin t}{\cos t} \;\implies\; u_1(t) = \ln(\cos t)$$
     $$u_2'(t) = \frac{\cos t \cdot \sec t}{1} = 1 \;\implies\; u_2(t) = t$$
   - 拼回特解 $y_p(t) = u_1 y_1 + u_2 y_2 = (\cos t)\ln(\cos t) + t\sin t$，于是完整通解为：
     $$y(t) \;=\; c_1\cos t + c_2\sin t + (\cos t)\ln(\cos t) + t\sin t \qquad \left(t\in\left(-\frac{\pi}{2},\,\frac{\pi}{2}\right)\right)$$
   证毕！$\blacksquare$

---

## 6. Python 可视化与数值/符号验证（Code & Visualization）

在 `mathexpert` 环境中运行配套脚本 [`scripts/ch24_ode_basics_picard_lindelof.py`](../scripts/ch24_ode_basics_picard_lindelof.py)，使用 SymPy 零误差核验例题 24.1–24.3、前 6 阶 Picard 迭代归纳闭式与练习 3 精确解，并生成两幅高清配图：

![Logistic 方程方向场与积分曲线族及非 Lipschitz Peano 扫帚多解分叉](../assets/ch24_direction_field_and_nonuniqueness.png)

> **图 1 解读**：
> - **左图**：Logistic 方程 $y' = y(1 - y/4)$ 的归一化方向场箭头与多初值积分曲线族。每一条积分曲线处处严格与灰色指路箭头相切；无论正初值在 $K=4$ 上方还是下方，都被吸引到红虚线平衡解 $y\equiv 4$，且在 $y=K/2=2$ 处达到最大增长斜率；
> - **右图**：非 Lipschitz 灾难反例 $y' = \sqrt{y},\; y(0) = 0$。因为 $\partial_y(\sqrt{y}) = \frac{1}{2\sqrt{y}}\to\infty$ 击穿 Lipschitz 条件，从原点 $(0,0)$ 竟然分叉出恒零解 $y_\infty\equiv 0$ 与一整族在任意时刻 $c\in\{0, 0.5, 1.0, 1.5, 2.0\}$ 平滑苏醒起飞的抛物线解 $y_c(t)=\frac{1}{4}(t-c)_+^2$，唯一性彻底崩溃！

![例题 24.2 Picard 迭代超指数收敛全景与有限时间爆破逃逸](../assets/ch24_picard_iteration_and_blowup.png)

> **图 2 解读**：
> - **左图**：例题 24.2（$y'=y+t,\; y(0)=1$）的精确解 $y^*(t)=2e^t-t-1$（黑粗实线）与前 5 次 Picard 迭代 $y_0\sim y_4$。左上角的半对数嵌图显示一致误差 $\|y_k - y^*\|_\infty$ 呈**向下弯曲的凹曲线**——这意味着收敛速率严格快于任何指数衰减，正是证明中阶乘分母 $1/(k+1)!$ 的威力体现（至 $k=10$ 误差已坍缩至 $<10^{-4}$）！
> - **右图**：$y'=y^2,\; y(0)=y_0>0$ 虽满足局部 Lipschitz（局部存在且唯一），却不满足全局 Lipschitz，三条初值曲线 $y_0\in\{0.5, 1.0, 2.0\}$ 分别在各自的有限爆破时刻 $t^*=1/y_0 \in \{2.0, 1.0, 0.5\}$ 处贴着垂直渐近线冲向 $+\infty$！

完整可独立运行代码（与 [`scripts/ch24_ode_basics_picard_lindelof.py`](../scripts/ch24_ode_basics_picard_lindelof.py) 完全同步）：

```python
"""
第 24 章配套脚本：一阶 ODE 方向场与积分曲线族、非 Lipschitz 导致的多解分叉（Peano 扫帚）、
Picard 逐次逼近超指数收敛演示、有限时间爆破（Finite-Time Blow-up）以及
全章例题与高阶常系数 ODE（含共振与常数变易法）的 SymPy 符号精确核验。
"""

import sys
from pathlib import Path
import math
import numpy as np
import matplotlib.pyplot as plt
import sympy as sp

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
LOGISTIC_R = 1.0
LOGISTIC_K = 4.0
LOGISTIC_Y0_LIST = [0.15, 0.7, 1.8, 4.0, 5.4, 6.8]
PEANO_C_LIST = [0.0, 0.5, 1.0, 1.5, 2.0]
PICARD_T_MAX = 2.0
PICARD_K_SHOW = [0, 1, 2, 3, 4]
PICARD_K_ERR_MAX = 10
BLOWUP_Y0_LIST = [0.5, 1.0, 2.0]
# ==============================================================================


def run_symbolic_verifications() -> None:
    """用 SymPy 全量校验第 24 章全部例题、Picard 迭代闭式与练习题。"""
    print("=" * 88)
    print("第 24 章核心定理与经典例题：SymPy 精确符号核验")
    print("=" * 88)

    t, s = sp.symbols("t s", real=True)
    y = sp.Function("y")

    # 1. 例题 24.1：积分因子法 & Logistic Bernoulli 方程
    sol1a = sp.dsolve(sp.Eq(t * sp.diff(y(t), t) + 2 * y(t), t**3 * sp.exp(t)), y(t), ics={y(1): 0})
    hand1a = ((t**4 - 4 * t**3 + 12 * t**2 - 24 * t + 24) * sp.exp(t) - 9 * sp.E) / t**2
    r_s, K_s, y0_s = sp.symbols("r K y0", positive=True)
    y_log = K_s * y0_s / (y0_s + (K_s - y0_s) * sp.exp(-r_s * t))
    print(f"[1] 例题 24.1 (a) 手推差 = {sp.simplify(sol1a.rhs - hand1a)}, "
          f"(b) Logistic 残差 = {sp.simplify(sp.diff(y_log, t) - r_s * y_log * (1 - y_log / K_s))}")

    # 2. 例题 24.2：Picard 迭代 y' = y + t, y(0) = 1
    yk = sp.Integer(1)
    print("\n[2] 例题 24.2 Picard 迭代精确展开:")
    for k in range(6):
        if k >= 1:
            yk = sp.expand(1 + sp.integrate(yk.subs(t, s) + s, (s, 0, t)))
            closed_k = 2 * sum(t**j / sp.factorial(j) for j in range(k + 1)) - t - 1 + t**(k + 1) / sp.factorial(k + 1)
            chk = sp.simplify(yk - closed_k)
        else:
            chk = 0
        print(f"    y_{k}(t) = {yk}   (归纳闭式差 = {chk})")

    # 3. 例题 24.3：共振待定系数法 & 常数变易法
    sol3a = sp.dsolve(sp.Eq(sp.diff(y(t), t, 2) - 4 * sp.diff(y(t), t) + 4 * y(t), 6 * sp.exp(2 * t)),
                      y(t), ics={y(0): 1, sp.diff(y(t), t).subs(t, 0): 0})
    yp_3b = sp.cos(t) * sp.log(sp.cos(t)) + t * sp.sin(t)
    print(f"\n[3] 例题 24.3 (a) 共振解 = {sp.factor(sol3a.rhs)}, "
          f"(b) 常数变易残差 = {sp.simplify(sp.diff(yp_3b, t, 2) + yp_3b - 1 / sp.cos(t))}")

    # 4. 练习 3 精确符号核验
    sol_p3a = sp.dsolve(sp.Eq(sp.diff(y(t), t) + y(t) / t, t * y(t)**2), y(t), ics={y(1): 1})
    sol_p3b = sp.dsolve(sp.Eq(sp.diff(y(t), t, 2) + 2 * sp.diff(y(t), t) + 5 * y(t), 10 * sp.cos(t)),
                        y(t), ics={y(0): 0, sp.diff(y(t), t).subs(t, 0): 0})
    print(f"\n[4] 练习 3 核验: (a) {sp.simplify(sol_p3a.rhs)},  (b) {sp.simplify(sol_p3b.rhs)}")
    print("=" * 88)


def plot_direction_field_and_peano() -> None:
    """生成图 1：Logistic 方向场与积分曲线族 + 非 Lipschitz Peano 扫帚多解分叉图。"""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.5))

    t_grid, y_grid = np.linspace(0.0, 5.0, 22), np.linspace(-0.4, 7.2, 20)
    T, Y = np.meshgrid(t_grid, y_grid)
    dY, dT = LOGISTIC_R * Y * (1.0 - Y / LOGISTIC_K), np.ones_like(Y)
    norm = np.hypot(dT, dY)
    ax1.quiver(T, Y, dT / norm, dY / norm, color="#9aa4b0", alpha=0.72, scale=28, width=0.0032, headwidth=3.2, headlength=3.8, zorder=1)

    t_dense = np.linspace(0.0, 5.0, 300)
    colors_log = [PALETTE["blue"], PALETTE["teal"], PALETTE["green"], PALETTE["dark"], PALETTE["orange"], PALETTE["purple"]]
    for y0, col in zip(LOGISTIC_Y0_LIST, colors_log):
        if np.isclose(y0, LOGISTIC_K):
            ax1.axhline(LOGISTIC_K, color=PALETTE["red"], lw=2.5, ls="--", label=rf"吸引平衡解 $y \equiv K = {LOGISTIC_K:.0f}$", zorder=4)
        else:
            y_sol = LOGISTIC_K * y0 / (y0 + (LOGISTIC_K - y0) * np.exp(-LOGISTIC_R * t_dense))
            ax1.plot(t_dense, y_sol, color=col, lw=2.3, label=(rf"$y_0 = {y0}$" if y0 in (0.15, 1.8, 6.8) else None), zorder=3)
    ax1.axhline(0.0, color=PALETTE["gray"], lw=1.8, ls=":", label=r"排斥平衡解 $y \equiv 0$", zorder=3)
    ax1.axhline(LOGISTIC_K / 2.0, color=PALETTE["green"], lw=1.1, ls="-.", alpha=0.65)
    ax1.text(3.35, 2.15, r"最快增长拐点 $y = K/2 = 2$", fontsize=8.6, color=PALETTE["green"],
             bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#c8e6c9", alpha=0.92), zorder=5)
    ax1.set_xlim(0.0, 5.0); ax1.set_ylim(-0.5, 7.2)
    ax1.set_xlabel("时间 $t$"); ax1.set_ylabel("状态 $y(t)$")
    ax1.set_title(r"方向场与积分曲线族：Logistic 方程 $y' = y(1 - y/4)$", pad=10)
    ax1.legend(loc="upper right", fontsize=8.4, framealpha=0.94)

    t_g2, y_g2 = np.linspace(0.0, 3.6, 20), np.linspace(0.0, 3.6, 18)
    T2, Y2 = np.meshgrid(t_g2, y_g2)
    dY2, dT2 = np.sqrt(np.maximum(Y2, 0.0)), np.ones_like(Y2)
    norm2 = np.hypot(dT2, dY2)
    ax2.quiver(T2, Y2, dT2 / norm2, dY2 / norm2, color="#9aa4b0", alpha=0.70, scale=26, width=0.0032, headwidth=3.2, headlength=3.8, zorder=1)
    t2_dense = np.linspace(0.0, 3.6, 400)
    for c_val, col in zip(PEANO_C_LIST, [PALETTE["red"], PALETTE["orange"], PALETTE["blue"], PALETTE["purple"], PALETTE["teal"]]):
        ax2.plot(t2_dense, np.where(t2_dense <= c_val, 0.0, 0.25 * (t2_dense - c_val) ** 2), color=col, lw=2.4,
                 label=rf"分叉解 $c={c_val:.1f}$：$y_c(t)=\frac{{1}}{{4}}(t-{c_val:.1f})_+^2$", zorder=4)
        ax2.scatter([c_val], [0.0], color=col, s=38, edgecolor="white", lw=0.9, zorder=5)
    ax2.plot(t2_dense, np.zeros_like(t2_dense), color=PALETTE["dark"], lw=2.6, ls="--", label=r"恒零解 $y_\infty(t) \equiv 0$", zorder=4)
    ax2.scatter([0.0], [0.0], color=PALETTE["dark"], s=70, edgecolor="white", lw=1.3, zorder=6)
    ax2.annotate("同一初值 $(0,0)$！\n$\\partial_y(\\sqrt{y}) = \\frac{1}{2\\sqrt{y}} \\to \\infty$\n非 Lipschitz $\\Rightarrow$ 唯一性崩溃！",
                 xy=(0.05, 0.05), xytext=(0.05, 2.25), fontsize=8.4, color=PALETTE["red"], fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.32", facecolor="white", edgecolor="#f0b0b0", alpha=0.95),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.5, connectionstyle="arc3,rad=0.18"), zorder=7)
    ax2.set_xlim(-0.1, 3.6); ax2.set_ylim(-0.22, 3.55)
    ax2.set_xlabel("时间 $t$"); ax2.set_ylabel("状态 $y(t)$")
    ax2.set_title(r"非 Lipschitz 灾难：$y' = \sqrt{y},\; y(0)=0$ 的 Peano 多解分叉", pad=10)
    ax2.legend(loc="upper right", fontsize=7.9, framealpha=0.95)

    fig.tight_layout(w_pad=2.2)
    save_fig(fig, "ch24_direction_field_and_nonuniqueness.png")
    plt.close(fig)


def plot_picard_and_blowup() -> None:
    """生成图 2：Picard 逐次逼近超指数收敛图 + 有限时间爆破 y' = y^2 逃逸图。"""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.5))
    t_arr = np.linspace(0.0, PICARD_T_MAX, 300)
    y_exact = 2.0 * np.exp(t_arr) - t_arr - 1.0

    def picard_k(t_v: np.ndarray, k: int) -> np.ndarray:
        if k == 0:
            return np.ones_like(t_v)
        return 2.0 * sum((t_v ** j) / math.factorial(j) for j in range(k + 1)) - t_v - 1.0 + (t_v ** (k + 1)) / math.factorial(k + 1)

    ax1.plot(t_arr, y_exact, color=PALETTE["dark"], lw=3.0, label=r"精确解 $y^*(t) = 2e^t - t - 1$", zorder=6)
    for k, col, ls in zip(PICARD_K_SHOW, [PALETTE["gray"], PALETTE["red"], PALETTE["orange"], PALETTE["blue"], PALETTE["green"]],
                          [":", "-.", "--", "--", "-."]):
        yk = picard_k(t_arr, k)
        ax1.plot(t_arr, yk, color=col, ls=ls, lw=2.0, label=rf"$y_{k}(t)$（最大误差 ${np.max(np.abs(yk - y_exact)):.2e}$）", zorder=5 - k * 0.2)

    ax_in = ax1.inset_axes([0.14, 0.56, 0.36, 0.36])
    ks = np.arange(0, PICARD_K_ERR_MAX + 1)
    ax_in.semilogy(ks, [np.max(np.abs(picard_k(t_arr, int(k)) - y_exact)) for k in ks], color=PALETTE["purple"], marker="o", ms=4.0, lw=1.8)
    ax_in.set_title(r"一致误差 $\|y_k - y^*\|_\infty$（阶乘收敛）", fontsize=8.0, pad=3)
    ax_in.set_xlabel("迭代步 $k$", fontsize=7.6); ax_in.set_xticks([0, 2, 4, 6, 8, 10]); ax_in.tick_params(labelsize=7.4)
    ax_in.grid(True, which="both", ls="--", alpha=0.45)

    ax1.set_xlim(0.0, PICARD_T_MAX); ax1.set_ylim(0.0, 12.6)
    ax1.set_xlabel("时间 $t$"); ax1.set_ylabel("$y_k(t)$")
    ax1.set_title(r"例题 24.2：Picard 迭代逼近 $y'=y+t,\; y(0)=1$", pad=10)
    ax1.legend(loc="lower right", fontsize=8.2, framealpha=0.95)

    for y0, col in zip(BLOWUP_Y0_LIST, [PALETTE["green"], PALETTE["blue"], PALETTE["red"]]):
        t_star = 1.0 / y0
        t_seg = np.linspace(0.0, t_star - 0.035, 320)
        ax2.plot(t_seg, y0 / (1.0 - y0 * t_seg), color=col, lw=2.5,
                 label=rf"$y_0={y0:.1f}$：$y(t)=\frac{{{y0:.1f}}}{{1-{y0:.1f}t}}$（爆破 $t^*={t_star:.1f}$）", zorder=4)
        ax2.axvline(t_star, color=col, ls="--", lw=1.5, alpha=0.78, zorder=2)
        ax2.scatter([0.0], [y0], color=col, s=48, edgecolor="white", lw=1.0, zorder=5)
    ax2.annotate("局部 Lipschitz 保局部唯一，\n但非线性增长 $y^2$ 导致解在\n有限时间 $t^*=1/y_0$ 逃逸至 $+\\infty$！",
                 xy=(1.0, 11.5), xytext=(1.12, 13.8), fontsize=8.6, color=PALETTE["dark"],
                 bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#cccccc", alpha=0.95),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.4), zorder=7)
    ax2.set_xlim(-0.05, 2.38); ax2.set_ylim(0.0, 20.0)
    ax2.set_xlabel("时间 $t$"); ax2.set_ylabel("状态 $y(t)$")
    ax2.set_title(r"有限时间爆破：$y' = y^2,\; y(0)=y_0>0$（非全局 Lipschitz）", pad=10)
    ax2.legend(loc="center", bbox_to_anchor=(0.66, 0.36), fontsize=8.0, framealpha=0.96)

    fig.tight_layout(w_pad=2.2)
    save_fig(fig, "ch24_picard_iteration_and_blowup.png")
    plt.close(fig)


if __name__ == "__main__":
    apply_style()
    run_symbolic_verifications()
    plot_direction_field_and_peano()
    plot_picard_and_blowup()
```

---

## 7. 本章小结与分级刻意练习（Summary & Exercises）

### 核心脉络与记忆锚点
1. **一阶 ODE 解析四板斧**：可分离（别忘零点平衡解！）$\to$ 齐次（$u=y/t$ 化分离）$\to$ 一阶线性（积分因子 $\mu=e^{\int p\,dt}$ 打包全导数）$\to$ Bernoulli（$v=y^{1-\alpha}$ 线性化）。
2. **Picard-Lindelöf 与 Grönwall 双剑守卫存在唯一性**：连续 + $y$-Lipschitz $\implies$ 闭矩形安全窗 $h=\min\{a, b/M\}$ 上 Picard 迭代以阶乘速率 $\frac{L^k h^{k+1}}{(k+1)!}$ 一致收敛至唯一解，且对初值满足指数稳定界 $|y(t)-\tilde{y}(t)|\le |y_0-\tilde{y}_0|e^{L|t-t_0|}$；一旦打破 $y$-Lipschitz（如 $y'=\sqrt{y}$），立刻爆发 Peano 多解分叉；若仅局部 Lipschitz（如 $y'=y^2$），解虽局部唯一却可能在有限时刻爆破！
3. **高阶线性 ODE 的线性代数骨架**：$n$ 阶齐次解空间维数严格等于 $n$，Wronskian 满足 Abel 恒等式（非零即处处非零）；常系数情形由**指数算子移位恒等式 $P(D)[e^{rt}u]=e^{rt}P(D+r)[u]$** 一举统摄单根、$m$ 重根（$t^k e^{rt}$）、共轭复根与共振修正，而**常数变易法**凭 Cramer 法则通杀任意连续右端项 $g(t)$！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题

**练习 1（存在唯一性与全局延拓精准诊断）**
对下列四个一阶初值问题，分别判定其右端函数在初值点附近是否满足 Picard-Lindelöf 定理的局部 Lipschitz 条件；若满足，进一步判断是否能保证解在整个 $(-\infty, +\infty)$ 上全局存在（不爆破）：
1. $y' = \sin(t y) + t^2,\quad y(0) = 1$；
2. $y' = y^{2/3},\quad y(0) = 0$；
3. $y' = y^{2/3},\quad y(0) = 1$；
4. $y' = 1 + y^2,\quad y(0) = 0$。

**练习 2（Wronskian 行列式的边界条件辨析）**
1. 直接验证函数 $y_1(t) = t^2$ 与 $y_2(t) = t|t|$ 在 $\mathbb{R}$ 上一阶连续可微且线性无关，却处处满足 Wronskian $W(y_1, y_2)(t) \equiv 0$；
2. 这是否与定理 24.4（Abel 恒等式）矛盾？请用一句话点破核心原因！

---

#### 🟡 计算与手推证明题

**练习 3（Bernoulli 方程 + 共轭复根阻尼受迫振荡 IVP）**
精确求解以下两个初值问题（写出最大存在区间）：
1. $y' + \dfrac{y}{t} = t\,y^2,\quad y(1) = 1$（$t > 0$）；
2. $y'' + 2y' + 5y = 10\cos t,\quad y(0) = 0,\; y'(0) = 0$。

**练习 4（全局 Lipschitz $\implies$ 全局存在唯一性严证）**
设 $f(t, y)$ 在整个无限垂直条带 $S := [t_0, T] \times \mathbb{R}$ 上连续，且对所有 $t\in[t_0, T]$ 与所有 $y_1, y_2 \in \mathbb{R}$ 满足**全局 $L$-Lipschitz 条件** $|f(t, y_1) - f(t, y_2)| \le L|y_1 - y_2|$。
仿照定理 24.3 的证明步骤，直接利用阶乘级数 $\frac{L^k(T-t_0)^{k+1}}{(k+1)!}$ 严格证明：IVP $y'=f(t,y),\; y(t_0)=y_0$ 在**整个区间 $[t_0, T]$** 上存在唯一 $C^1$ 解（彻底杜绝有限时间爆破！）。

**练习 5（高阶特征根与重根 Wronskian / 线性无关性手证）**
设 $r_1 \neq r_2$ 为实数，分别直接计算并证明以下两组函数的 Wronskian 处处非零：
1. $\{e^{r_1 t},\; e^{r_2 t}\}$；
2. $\{e^{rt},\; t e^{rt},\; t^2 e^{rt}\}$（验证 $W(t) = 2 e^{3rt} \neq 0$！）。

---

#### 🔵 Python 探索与验证题

**练习 6（Picard 迭代数值引擎与共振振幅爆炸实验）**
复制并修改脚本 [`scripts/ch24_ode_basics_picard_lindelof.py`](../scripts/ch24_ode_basics_picard_lindelof.py)：
1. 对非线性方程 $y' = \cos(t) - y^2,\; y(0) = 0$（无初等解析解！），用离散梯形积分编写一个纯 NumPy 数值 Picard 迭代器，迭代 12 步观察 $\|y_{k+1}-y_k\|_\infty$ 随 $k$ 的超指数坍缩，并与 `scipy.integrate.solve_ivp(..., rtol=1e-12)` 参考解比对精度；
2. 对无阻尼受迫谐振子 $y'' + \omega_0^2 y = \cos(\omega t),\; y(0)=y'(0)=0$（取 $\omega_0=2$），分别绘制接近共振 $\omega=1.8$（拍频现象）与精确共振 $\omega=2.0$（解 $y(t) = \frac{t}{4}\sin(2t)$ 振幅线性无界增长！）的曲线对比图。

---

<details>
<summary>查看分步参考解答（严禁跳步）</summary>

#### 练习 1 解答
1. **局部 Lipschitz 且全局存在唯一**：$\partial_y f = t\cos(ty)$ 在任意有限区间 $[-T, T]\times\mathbb{R}$ 上有统一上界 $|\partial_y f|\le T$，满足任意有限时间条带上的**全局 Lipschitz 条件**（见练习 4），故在 $(-\infty, +\infty)$ 上存在唯一全局解！
2. **不满足局部 Lipschitz（失去唯一性）**：$\partial_y(y^{2/3}) = \frac{2}{3}y^{-1/3}$ 在 $y=0$ 处趋于 $\infty$！与 $y'=\sqrt{y}$ 同理，存在整族分叉解 $y_c(t) = \frac{1}{27}(t-c)_+^3$ 与 $y\equiv 0$！
3. **局部 Lipschitz（局部存在唯一）**：此时初值 $y_0 = 1 > 0$ 远离奇异线 $y = 0$！取 $b = \frac{1}{2}$，在 $[y_0-b, y_0+b] = [\frac{1}{2}, \frac{3}{2}]$ 上 $|\partial_y f| = \frac{2}{3}y^{-1/3} \le \frac{2}{3}\cdot 2^{1/3} < \infty$，故在 $t=0$ 的邻域内局部存在唯一解（为 $y(t) = (1 + \frac{t}{3})^3$，但向过去回溯至 $t = -3$ 撞上 $y=0$ 后就会发生分叉失去全局唯一性！）。
4. **局部 Lipschitz，但有限时间爆破（无法全局存在）**：$\partial_y(1+y^2) = 2y$ 局部有界但全局无界；分离变量得精确解 $y(t) = \tan t$，最大存在区间仅为 $(-\frac{\pi}{2}, \frac{\pi}{2})$，在 $t = \pm\frac{\pi}{2}$ 处双向有限时间爆破！$\blacksquare$

#### 练习 2 解答
1. 分段求导：在 $t \ge 0$ 时 $y_2(t) = t^2 \implies y_2'(t) = 2t$；在 $t < 0$ 时 $y_2(t) = -t^2 \implies y_2'(t) = -2t$。统一写作 $y_2'(t) = 2|t|$（在 $t=0$ 处左右导数皆为 $0$，故 $y_2 \in C^1(\mathbb{R})$）。
   - **线性无关**：若 $c_1 t^2 + c_2 t|t| \equiv 0$，代入 $t=1$ 得 $c_1+c_2=0$，代入 $t=-1$ 得 $c_1-c_2=0 \implies c_1=c_2=0$！
   - **Wronskian 恒零**：对一切 $t\in\mathbb{R}$，$W(t) = t^2(2|t|) - (t|t|)(2t) = 2t^2|t| - 2t^2|t| \equiv 0$！
2. **毫不矛盾！** 定理 24.4 的前提是 $y_1, y_2$ 必须同为**某个系数连续的二阶齐次线性 ODE** 的解；而 $y_1=t^2$ 满足 $t^2 y'' - 2t y' + 2y = 0$，化首一形式为 $y'' - \frac{2}{t}y' + \frac{2}{t^2}y = 0$，其系数在 $t=0$ 处奇异不连续，根本不满足定理条件！$\blacksquare$

#### 练习 3 解答
1. **Bernoulli 方程 $y' + \frac{y}{t} = t y^2,\; y(1)=1$**：
   - 此处 $\alpha = 2$，令 $v(t) := y(t)^{-1}$（$v(1) = 1$），则 $v' = -y^{-2}y'$，代入式（24.5）得一阶线性 ODE：
     $$v' - \frac{1}{t}\,v = -t$$
   - 积分因子 $\mu(t) = \exp\!\left(-\int \frac{dt}{t}\right) = t^{-1}$（$t > 0$）。两边同乘 $t^{-1}$：
     $$\frac{d}{dt}\!\left(\frac{v(t)}{t}\right) = -1 \;\implies\; \frac{v(t)}{t} = -t + C$$
   - 代入 $t=1,\; v(1)=1$ 得 $1 = -1 + C \implies C = 2$，故 $v(t) = t(2 - t)$。取倒数得唯一解：
     $$y(t) \;=\; \frac{1}{t(2 - t)} \qquad (\text{最大存在区间：}(0, 2)\text{，在 }t\to 0^+\text{ 与 }t\to 2^-\text{ 双端爆破！})$$
2. **共轭复根受迫振荡 $y'' + 2y' + 5y = 10\cos t,\; y(0)=y'(0)=0$**：
   - 特征方程 $r^2 + 2r + 5 = (r+1)^2 + 4 = 0 \implies r = -1 \pm 2i$，齐次通解 $y_h(t) = e^{-t}(c_1\cos 2t + c_2\sin 2t)$；
   - 右端 $10\cos t$ 对应复频率 $i \neq -1\pm 2i$（无共振），设特解 $y_p(t) = A\cos t + B\sin t$，求导代入：
     $$(-A\cos t - B\sin t) + 2(-A\sin t + B\cos t) + 5(A\cos t + B\sin t) = (4A + 2B)\cos t + (-2A + 4B)\sin t \equiv 10\cos t$$
     解方程组 $4A+2B=10,\; -2A+4B=0 \implies A=2,\; B=1$，即 $y_p(t) = 2\cos t + \sin t$！
   - 代入初值 $y(0) = c_1 + 2 = 0 \implies c_1 = -2$；$y'(0) = (-c_1 + 2c_2) + 1 = 0 \implies 2 + 2c_2 + 1 = 0 \implies c_2 = -\frac{3}{2}$。
   - 唯一全局解（最大存在区间 $(-\infty, +\infty)$）：
     $$y(t) \;=\; 2\cos t + \sin t - e^{-t}\!\left(2\cos 2t + \frac{3}{2}\sin 2t\right)$$
   证毕！$\blacksquare$

#### 练习 4 解答
因为 $f$ 在整个无限条带 $[t_0, T]\times\mathbb{R}$ 上有定义，Picard 迭代 $y_0(t)\equiv y_0,\; y_{k+1}(t) = y_0 + \int_{t_0}^t f(s, y_k(s))\,ds$ 在**整个区间 $[t_0, T]$** 上对所有 $k\ge 0$ 全部自动良定义，根本无需担心跑出 $y$ 方向边界 $b$！
记常数 $M_0 := \max_{t\in[t_0, T]} |f(t, y_0)| < \infty$（由 $t\mapsto f(t, y_0)$ 在紧区间 $[t_0, T]$ 上连续保证）。
1. 奠基（$k=0$）：$|y_1(t) - y_0(t)| \le \int_{t_0}^t |f(s, y_0)|\,ds \le M_0(t - t_0)$；
2. 归纳递推（同式 24.13，对任意 $t\in[t_0, T]$ 利用全局 $L$-Lipschitz 条件）：
   $$|y_{k+1}(t) - y_k(t)| \;\le\; L\int_{t_0}^t |y_k(s) - y_{k-1}(s)|\,ds \;\le\; M_0 L^k \frac{(t - t_0)^{k+1}}{(k+1)!} \;\le\; M_0 L^k \frac{(T - t_0)^{k+1}}{(k+1)!}$$
3. 因为常数级数 $\sum_{k=0}^\infty M_0 L^k \frac{(T-t_0)^{k+1}}{(k+1)!} = \frac{M_0}{L}(e^{L(T-t_0)}-1) < \infty$ 收敛，由 Weierstrass $M$-判别法知 $y_k \rightrightarrows y^*$ 在整个 $[t_0, T]$ 上一致收敛，极限函数 $y^*$ 满足 Volterra 积分方程，故为全区间 $[t_0, T]$ 上的 $C^1$ 解；最后对任意两个解的差套用 Grönwall 不等式（24.7）即得全区间唯一性！$\blacksquare$

#### 练习 5 解答
1. 对 $\{e^{r_1 t}, e^{r_2 t}\}$：
   $$W(t) = \det\begin{bmatrix}e^{r_1 t} & e^{r_2 t} \\ r_1 e^{r_1 t} & r_2 e^{r_2 t}\end{bmatrix} = (r_2 - r_1)\,e^{(r_1+r_2)t} \neq 0 \qquad (\forall\, t\in\mathbb{R})$$
2. 对 $\{e^{rt}, t e^{rt}, t^2 e^{rt}\}$：先从三列各抽出公因子 $e^{rt}$（乘积得 $e^{3rt}$），写出导数系数矩阵并直接用初等行变换消去 $r$（或注意到若 $y_k(t) = e^{rt} t^k$，由移位法则 $(D-r)^m[y_k] = e^{rt} D^m[t^k]$，把第 2 行减去 $r$ 倍第 1 行、第 3 行减去 $2r$ 倍新第 2 行和 $r^2$ 倍第 1 行，行列式值不变！）：
   $$W(t) = e^{3rt}\det\begin{bmatrix}1 & t & t^2 \\ 0 & 1 & 2t \\ 0 & 0 & 2\end{bmatrix} = 2\,e^{3rt} \neq 0 \qquad (\forall\, t\in\mathbb{R})$$
   （这一步初等行变换直接可推广到任意 $m$ 重根：$\det = 1!\,2!\cdots(m-1)!\,e^{m r t} \neq 0$！）$\blacksquare$

#### 练习 6 解答
1. 对 $y' = \cos t - y^2,\; y(0)=0$ 在 $[0, 1]$ 上取 $N=2000$ 网格点做数值 Picard 迭代，约 10 步内 $\|y_{k+1}-y_k\|_\infty$ 即可跌破 $10^{-11}$，与 `solve_ivp` 的差受限于离散梯形步长 $O(h^2)\approx 10^{-7}$；
2. 对 $y'' + 4y = \cos(\omega t)$，$\omega = 1.8$ 时解为 $\frac{\cos(1.8t)-\cos(2t)}{4 - 1.8^2} = \frac{2\sin(0.1t)\sin(1.9t)}{0.76}$，呈现周期性忽大忽小的**拍频包络**；当 $\omega \to 2.0$ 时，由洛必达法则极限化为 $y(t) = \frac{t}{4}\sin(2t)$，振幅随时间 $t$ 无界线性发散（共振）！

</details>
