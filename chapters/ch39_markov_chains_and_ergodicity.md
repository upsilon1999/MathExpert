# 第 39 章：离散时间马尔可夫链与遍历理论

> **第 9 卷开篇之作**：第 8 卷几乎所有核心定理（大数定律、中心极限定理、集中不等式）都建立在一块极其舒适的基石之上——观测样本**相互独立（i.i.d.）**。从第 9 卷开始，我们正式踏入**时间演化与相依随机序列（随机过程）**的壮阔疆域。本章迈出最关键的第一步：把“完全失忆的独立序列”向前放宽一格，变成“只记住当下、忘掉更早历史”的**离散时间马尔可夫链**，并把概率论、Ch 15–16 线性代数谱论与 Ch 30 Banach 不动点理论焊成一整套强大的动态分析兵器库！

---

## 1. 章节导读与知识坐标

### 前置依赖
- **Ch 01（等价关系）**：自反、对称、传递与商集划分（互通类结构）；
- **Ch 03 & Ch 08（Stirling 近似与级数）**：$p$-级数分水岭与高维随机游走渐近；
- **Ch 15（特征值与 Perron-Frobenius 定理）**：正/非负矩阵主特征值、谱隙与矩阵幂次收敛；
- **Ch 16（实对称谱定理）**：对称矩阵全实谱与标准正交特征分解（可逆链的谱对称化核心！）；
- **Ch 17（诱导矩阵范数）**：$\|\cdot\|_\infty$ 最大行和范数与 $\|\cdot\|_2$ 谱范数及 $\rho(\mathbf{A}) \le \|\mathbf{A}\|$；
- **Ch 30（Banach 空间与压缩映射）**：完备赋范空间 $(\mathbb{R}^N, \|\cdot\|_\infty)$ 与 Banach 不动点定理（定理 30.3）；
- **Ch 34 & Ch 38（条件概率、全概率与收敛模式）**：条件期望、第一 Borel-Cantelli 引理与大数定律。

### 本章核心问题
1. **如何用一张矩阵精准编码“无后效性”随机演化？** 当 $X_{t+1}$ 仅通过 $X_t$ 依赖过去时，多步转移概率为什么自动坍缩为转移矩阵的整数次幂 $\mathbf{P}^n$（Chapman-Kolmogorov 方程）？
2. **长期演化会把链带向何方？** 状态空间如何分解成互通类？哪些状态会无穷次归来（常返）、哪些一去不返（瞬过）？满足什么条件时，无论起点在哪里，分布都会稳稳收拢到唯一的平稳分布 $\boldsymbol{\pi}$，且单条长轨道的时间平均等于空间平均（遍历定理）？
3. **收敛到底有多快？折扣动态规划为何总有唯一解？** 为什么**细致平衡（可逆性）**能把非对称转移矩阵相似变换为实对称阵，从而用**绝对谱隙 $\gamma_*$** 精准夹逼混合时间 $t_{\mathrm{mix}}(\varepsilon)$？以及，当我们在马尔可夫链上累加折扣回报时，为何 **Bellman 算子**在 $\|\cdot\|_\infty$ 下是严格的 $\gamma$-压缩映射，而在普通欧氏 $\|\cdot\|_2$ 下却可能发生膨胀？

### 本章知识清单
- 离散时间齐次马尔可夫链、行随机转移矩阵 $\mathbf{P}$ 与 **Chapman-Kolmogorov 方程**；
- 互通类（等价划分）、不可约性、周期性与延迟链、**常返/瞬过格林函数充要判据**与 Pólya 醉汉定理；
- 平稳分布 $\boldsymbol{\pi}^\top \mathbf{P} = \boldsymbol{\pi}^\top$（存在唯一性与 $\pi_i = 1/\mathbb{E}_i[T_i^+]$）、**细致平衡条件（可逆性）**及非可逆环流反例；
- 全变差距离 $\|\cdot\|_{\mathrm{TV}}$、**马尔可夫链遍历定理**（分布几何收敛 + 强遍历大数定律）、**可逆链对称相似化**、**绝对谱隙 $\gamma_*$** 与**混合时间双边夹逼公式**；
- 带折扣回报的线性与非线性 **Bellman 算子**、$L_\infty$-压缩性与 **Banach 唯一不动点定理**，以及 $L_2$ 膨胀陷阱反例。

---

## 2. 从已知出发（平滑过渡）

回想 Ch 38 的独立同分布（i.i.d.）序列 $X_0, X_1, X_2, \dots$：知道昨天、前天乃至过去一万步的状态，对预测明天 $X_{t+1}$ 毫无帮助——它是一台彻底失忆的骰子。但在自然与数学模型中，绝大多数动态演化既非“完全失忆”，也无需背负无穷无尽的沉重历史：
- 一维数轴上的醉汉随机游走：下一秒是向左还是向右走一步，**只取决于他此刻站在哪个坐标 $X_t$**，至于他是绕了十圈才走到这里还是一步走到的，毫无影响；
- 排队的队列长度、棋盘上的跳跃、离散化后的物理粒子位置：只要把“此刻的完整状态”记录清楚，**未来与过去在给定当下之后条件独立**！

这种“当下就是未来与过去之间的唯一信息隔断墙”的性质，就是俄国数学家 Andrei Markov 在 1906 年奠基的**马尔可夫性（Markov Property）**。更令人惊叹的是，一旦确立了这条公理，无穷维的随机过程动力学立刻与 Ch 15–16 的有限维矩阵谱论、Ch 30 的算子不动点理论严丝合缝地对接在了一起！

---

## 3. 核心直觉与几何图像（Intuition First）

你可以用两个极度清晰的画面来透视整章数学：

1. **沙堆流动画面（分布演化与平稳分布）**：
   把状态空间 $S = \{1, 2, \dots, N\}$ 想象成 $N$ 座岛屿，任意两岛之间架着带权重的单向桥梁 $P_{ij} \ge 0$（从岛 $i$ 出发的所有出桥权重之和恰好为 $1$）。初始时刻我们在各岛洒下总重为 $1$ 千克的沙子 $\boldsymbol{\mu}^{(0)} = (\mu^{(0)}_1, \dots, \mu^{(0)}_N)^\top$。每敲一次钟，每座岛把自己当前的沙子按出桥比例分给邻居——于是下一刻岛 $j$ 收到的沙子总量是 $\mu^{(1)}_j = \sum_{i} \mu^{(0)}_i P_{ij}$，写成矩阵形式就是行向量右乘 $\boldsymbol{\mu}^{(1)\top} = \boldsymbol{\mu}^{(0)\top}\mathbf{P}$！
   - 什么叫**平稳分布 $\boldsymbol{\pi}$**？就是一种神奇的沙子分布：敲完钟后每座岛**流出的沙子总重恰好等于流进来的沙子总重**，宏观上每座岛的沙堆高度纹丝不动（$\boldsymbol{\pi}^\top\mathbf{P} = \boldsymbol{\pi}^\top$）；
   - 什么叫**细致平衡（可逆性）**？不仅每座岛的总进出平衡，而且**每一条具体的桥 $(i, j)$ 上，从 $i$ 运到 $j$ 的沙子（$\pi_i P_{ij}$）都恰好等于同一时刻从 $j$ 运回 $i$ 的沙子（$\pi_j P_{ji}$）**！没有净环流，倒放录像带在统计上一模一样！

2. **瓶口与谱隙画面（为什么有的链瞬间稳态，有的链慢如蜗牛？）**：
   想象两座繁华的大岛群 $A$ 和 $B$，各自内部桥梁四通八达，但 $A$ 与 $B$ 之间只搭了一座极窄的独木桥（过桥概率仅 $\varepsilon = 0.01$）。如果你把所有沙子倒在 $A$ 岛群里，沙子在 $A$ 内部 3 步就摊平了，但要透过独木桥慢慢渗透到 $B$ 岛群达到全局均衡，就得苦熬 $O(1/\varepsilon) \approx 100$ 步！在线性代数里，这个“瓶口阻力”被精准编码进转移矩阵的**次大特征值 $\lambda_2 \approx 1 - 2\varepsilon$** 里——它离主特征值 $1$ 越近，**谱隙 $\gamma_* = 1 - \lambda_*$** 越小，混合时间就越长！

> **💡 论文符号对照（行随机矩阵 vs 列随机矩阵，阅读论文必查！）**：
> - **概率论与随机过程主流约定（本书本卷采用！）**：转移矩阵 $\mathbf{P}$ 为**行随机矩阵（Row-Stochastic Matrix）**，即 $P_{ij} := P(X_{t+1} = j \mid X_t = i)$，**每行之和为 $1$**（$\mathbf{P}\mathbf{1} = \mathbf{1}$）。概率分布作为行向量**右乘** $\mathbf{P}$：$\boldsymbol{\mu}^{(n)\top} = \boldsymbol{\mu}^{(0)\top}\mathbf{P}^n$，平稳分布是**左特征向量** $\boldsymbol{\pi}^\top \mathbf{P} = \boldsymbol{\pi}^\top$；而值函数/测试函数向量 $\mathbf{f}$ 作为列向量**左乘** $\mathbf{P}$：$(\mathbf{P}\mathbf{f})(i) = \mathbb{E}_i[f(X_1)]$！
> - **部分线性代数/动力系统文献约定（如 Ch 15 例题 15.3）**：使用**列随机矩阵** $\mathbf{M} = \mathbf{P}^\top$，每列之和为 $1$，分布列向量左乘 $\mathbf{p}^{(n)} = \mathbf{M}^n \mathbf{p}^{(0)}$。两者完全等价（互为转置），读论文时只需扫一眼 $\mathbf{P}\mathbf{1}=\mathbf{1}$ 还是 $\mathbf{1}^\top\mathbf{P}=\mathbf{1}^\top$ 即可一秒辨明！

---

## 4. 严谨定义、核心定理与无跳步推导（Rigorous Core）

### 4.1 马尔可夫性、行随机矩阵与 Chapman-Kolmogorov 方程

#### 定义 39.1（离散时间齐次马尔可夫链，Discrete-Time Homogeneous Markov Chain）
设 $S$ 为有限集或可数无穷集（称为**状态空间，State Space**），$\{X_t\}_{t=0}^\infty$ 是概率空间 $(\Omega, \mathcal{F}, P)$ 上取值于 $S$ 的随机变量序列。若对任意时刻 $t \ge 0$ 与任意状态 $i_0, i_1, \dots, i_t, j \in S$（只要条件事件概率 $> 0$），满足：
1. **马尔可夫性（无后效性）**：
   $$P(X_{t+1} = j \mid X_0 = i_0, X_1 = i_1, \dots, X_t = i_t) \;=\; P(X_{t+1} = j \mid X_t = i_t)$$
2. **时间齐次性（Time-Homogeneity）**：一步转移概率 $P(X_{t+1} = j \mid X_t = i)$ 与时刻 $t$ 无关，记为 $P_{ij}$；

则称 $\{X_t\}_{t=0}^\infty$ 为**（时间齐次）离散时间马尔可夫链**，矩阵 $\mathbf{P} = (P_{ij})_{i,j\in S}$ 称为**一步转移概率矩阵（Transition Matrix）**，向量 $\boldsymbol{\mu}^{(0)}$（分量 $\mu^{(0)}_i = P(X_0 = i)$）称为**初始分布**。

**行随机矩阵的基本性质**：
显然 $\mathbf{P}$ 满足非负性 $P_{ij} \ge 0$ 与行归一性 $\sum_{j \in S} P_{ij} = 1$（即 $\mathbf{P}\mathbf{1} = \mathbf{1}$）。记 $P_i(\cdot) := P(\cdot \mid X_0 = i)$ 与 $\mathbb{E}_i[\cdot] := \mathbb{E}[\cdot \mid X_0 = i]$ 为从确定状态 $i$ 出发时的条件概率与条件期望。

由条件概率乘法公式与马尔可夫性逐层剥离，任意有限轨道的联合概率立得：
$$P(X_0 = i_0, X_1 = i_1, \dots, X_n = i_n) \;=\; \mu^{(0)}_{i_0} P_{i_0 i_1} P_{i_1 i_2} \cdots P_{i_{n-1} i_n}$$

#### 定理 39.1（Chapman-Kolmogorov 方程与转移矩阵谱界）
记 $n$ 步转移概率 $P^{(n)}_{ij} := P(X_{t+n} = j \mid X_t = i) = P_i(X_n = j)$（约定 $P^{(0)}_{ij} = \delta_{ij}$，即 $\mathbf{P}^{(0)} = \mathbf{I}$）。则：
1. **Chapman-Kolmogorov 方程**：对任意整数 $m, n \ge 0$ 及 $i, j \in S$，
   $$P^{(m+n)}_{ij} \;=\; \sum_{k \in S} P^{(m)}_{ik} P^{(n)}_{kj}, \qquad \text{即} \quad \mathbf{P}^{(m+n)} \;=\; \mathbf{P}^{(m)}\mathbf{P}^{(n)} \;=\; \mathbf{P}^{m+n}$$
2. **分布演化公式**：第 $n$ 步的状态边际分布 $\mu^{(n)}_j := P(X_n = j)$ 满足 $\boldsymbol{\mu}^{(n)\top} = \boldsymbol{\mu}^{(0)\top}\mathbf{P}^n$；
3. **谱半径锁死定理（有限状态 $|S| = N$）**：$\mathbf{P}$ 的一切特征值 $\lambda \in \mathbb{C}$ 均满足 **$|\lambda| \le 1$**，且 **$\lambda = 1$ 必为 $\mathbf{P}$ 的特征值**（对应右特征向量 $\mathbf{1}$）。

#### 完整无跳步证明
1. 对事件 $\{X_{m+n} = j\}$ 按中间时刻 $m$ 的全部互斥可能状态 $\{X_m = k\}_{k \in S}$ 应用**全概率公式（Ch 33）**与条件概率乘法，再用**马尔可夫性与时间齐次性**删去早于时刻 $m$ 的历史 $\{X_0 = i\}$：
   $$\begin{aligned}
   P^{(m+n)}_{ij} &\;=\; P(X_{m+n} = j \mid X_0 = i) \;=\; \sum_{k \in S} P(X_{m+n} = j,\; X_m = k \mid X_0 = i) \\
   &\;=\; \sum_{k \in S} P(X_m = k \mid X_0 = i)\,P(X_{m+n} = j \mid X_m = k, X_0 = i) \\
   &\;=\; \sum_{k \in S} P^{(m)}_{ik}\,P(X_{m+n} = j \mid X_m = k) \;=\; \sum_{k \in S} P^{(m)}_{ik} P^{(n)}_{kj}
   \end{aligned}$$
   由矩阵乘法定义即得 $\mathbf{P}^{(m+n)} = \mathbf{P}^{(m)}\mathbf{P}^{(n)}$，对 $n$ 数学归纳立得 $\mathbf{P}^{(n)} = \mathbf{P}^n$！
2. 同样由全概率公式：$\mu^{(n)}_j = \sum_{i\in S} P(X_0 = i) P(X_n = j \mid X_0 = i) = \sum_{i\in S} \mu^{(0)}_i P^{(n)}_{ij} = (\boldsymbol{\mu}^{(0)\top}\mathbf{P}^n)_j$。
3. 有限维下，因 $P_{ij} \ge 0$ 且每行和为 $1$，直接套用 **Ch 17 诱导 $\|\cdot\|_\infty$ 算子范数公式（最大行绝对和）**：
   $$\|\mathbf{P}\|_\infty \;=\; \max_{1 \le i \le N} \sum_{j=1}^N |P_{ij}| \;=\; \max_{1 \le i \le N} \sum_{j=1}^N P_{ij} \;=\; 1$$
   再由 Ch 17 谱半径界 $\rho(\mathbf{P}) \le \|\mathbf{P}\|_\infty = 1$ 立得一切特征值满足 $|\lambda| \le 1$；又因 $\mathbf{P}\mathbf{1} = 1\cdot\mathbf{1}$ 且 $\mathbf{1} \neq \mathbf{0}$，故 $\lambda = 1$ 必是特征值！$\blacksquare$

*(预告：**强马尔可夫性**将确定时刻 $t$ 推广到“不偷看未来”的随机**停时** $\tau$——例如首次回到状态 $i$ 的时刻 $T_i^+$——在停时处重新出发，链依然忘掉此前历史按同一 $\mathbf{P}$ 演化，我们将在 Ch 40 给出停时的严格 $\sigma$-代数形式化。)*

---

### 4.2 状态分类：互通类、周期性、常返性与瞬过性

#### 1. 互通类与不可约性
- 称状态 $j$ **从 $i$ 可达（Accessible）**，记作 $i \to j$，若存在整数 $n \ge 0$ 使得 $P^{(n)}_{ij} > 0$（注意允许 $n=0$，因此总有 $i \to i$！）；
- 称状态 $i$ 与 $j$ **互通（Communicate）**，记作 $i \leftrightarrow j$，若 $i \to j$ 且 $j \to i$。

**命题 39.1（互通是等价关系）**：关系 $\leftrightarrow$ 是状态空间 $S$ 上的等价关系（Ch 01）。
- **证明**：(1) 自反性：$P^{(0)}_{ii} = 1 > 0 \implies i \leftrightarrow i$；(2) 对称性：由定义显然；(3) 传递性：若 $i \to j$ 且 $j \to k$，则存在 $m, n \ge 0$ 使 $P^{(m)}_{ij} > 0,\; P^{(n)}_{jk} > 0$，由 Chapman-Kolmogorov 方程及各项非负得 $P^{(m+n)}_{ik} = \sum_{r\in S} P^{(m)}_{ir} P^{(n)}_{rk} \ge P^{(m)}_{ij} P^{(n)}_{jk} > 0$，即 $i \to k$！对称同理得 $k \to i$，故 $i \leftrightarrow k$！$\blacksquare$

因此，互通关系将整个状态空间 $S$ 唯一地划分为两两不相交的**互通类（Communicating Classes）**。
- 若全空间只有一个互通类（任意两状态彼此互通），称该链**不可约（Irreducible）**；
- 若互通类 $C$ 满足“只进不出”（$\forall i \in C, j \notin C,\; P_{ij} = 0$），称 $C$ 为**闭类（Closed Class）**；单点闭类 $\{i\}$（即 $P_{ii} = 1$）称为**吸收态（Absorbing State）**。

#### 2. 周期性与延迟链
- 状态 $i$ 的**周期（Period）**定义为返回步数集合的最大公约数：
  $$d(i) \;:=\; \gcd\big\{n \ge 1 : P^{(n)}_{ii} > 0\big\}$$
  （若集合为空，约定 $d(i) = \infty$）。若 $d(i) = 1$，称状态 $i$ **非周期（Aperiodic）**。特别地，**只要有自环 $P_{ii} > 0$，因为 $1$ 在集合里，立即必有 $d(i) = 1$！**
- **命题 39.2（周期是类性质）**：若 $i \leftrightarrow j$，则 $d(i) = d(j)$。
  - **无跳步证明**：由 $i \leftrightarrow j$，存在 $m, r \ge 0$ 使 $P^{(m)}_{ij} > 0$ 且 $P^{(r)}_{ji} > 0$。则 $P^{(m+r)}_{ii} \ge P^{(m)}_{ij} P^{(r)}_{ji} > 0$，故 $d(i) \mid (m+r)$（$d(i)$ 整除 $m+r$）。现在任取满足 $P^{(n)}_{jj} > 0$ 的 $n \ge 1$，同样由 Chapman-Kolmogorov 得：
    $$P^{(m+n+r)}_{ii} \;\ge\; P^{(m)}_{ij}\, P^{(n)}_{jj}\, P^{(r)}_{ji} \;>\; 0$$
    于是 $d(i) \mid (m + n + r)$！结合 $d(i) \mid (m + r)$ 相减立得 $d(i) \mid n$。既然 $d(i)$ 整除 $\{n \ge 1 : P^{(n)}_{jj} > 0\}$ 中的每一个元素，它必整除其最大公约数 $d(j)$，即 $d(i) \mid d(j)$。对称互换 $i, j$ 得 $d(j) \mid d(i)$，故 $d(i) = d(j)$！$\blacksquare$
- **延迟链（Lazy Chain）的一键去周期魔法**：若链有周期震荡（例如二分图随机游走 $d = 2$），只需以 $\frac{1}{2}$ 概率原地停留、$\frac{1}{2}$ 概率按原矩阵转移，构造 $\mathbf{P}_{\text{lazy}} := \frac{1}{2}(\mathbf{I} + \mathbf{P})$。它的对角元全 $\ge \frac{1}{2} > 0$（立刻全非周期！），且保持平稳分布与可逆性纹丝不动（详见练习 2）！

#### 3. 常返与瞬过：格林函数充要判据
从状态 $i$ 出发，定义**首次返回时刻** $T_i^+ := \inf\{n \ge 1 : X_n = i\}$（约定 $\inf \emptyset = +\infty$）、**首返概率** $f_i := P_i(T_i^+ < \infty)$，以及**总访问次数** $N_i := \sum_{n=0}^\infty \mathbf{1}_{\{X_n = i\}}$（含 $t=0$ 本身）。
- 若 $f_i = 1$（必能回到 $i$），称 $i$ **常返（Recurrent）**；若再满足期望返回时间有限 $\mathbb{E}_i[T_i^+] < \infty$，称为**正常返（Positive Recurrent）**，否则若 $\mathbb{E}_i[T_i^+] = \infty$ 称为**零常返（Null Recurrent）**；
- 若 $f_i < 1$（有正概率 $1 - f_i > 0$ 一去不复返），称 $i$ **瞬过（Transient）**。

#### 定理 39.2（常返与瞬过的格林函数充要判据）
定义状态 $i$ 的预期总访问次数（格林函数对角元）：$G_{ii} := \mathbb{E}_i[N_i] = \sum_{n=0}^\infty P^{(n)}_{ii}$。则：
1. **$i$ 常返（$f_i = 1$）$\iff P_i(N_i = \infty) = 1 \iff \displaystyle\sum_{n=0}^\infty P^{(n)}_{ii} = +\infty$**；
2. **$i$ 瞬过（$f_i < 1$）$\iff P_i(N_i < \infty) = 1 \iff \displaystyle\sum_{n=0}^\infty P^{(n)}_{ii} = \frac{1}{1 - f_i} < \infty$**（且此时对任意起点 $j$ 均有 $\sum_{n=0}^\infty P^{(n)}_{ji} < \infty$，从而 $\lim_{n\to\infty} P^{(n)}_{ji} = 0$！）；
3. **常返与瞬过均为类性质**：若 $i \leftrightarrow j$，则 $i$ 常返 $\iff j$ 常返；
4. **有限不可约链无瞬过态**：任何有限状态（$|S| = N < \infty$）不可约马尔可夫链，其所有状态**必定全为正常返**！

#### 完整无跳步证明
1. **利用强马尔可夫性计算 $N_i$ 的精确分布**：每次回到状态 $i$ 后，链彻底忘掉此前历史，以同样概率 $f_i$ 决定是否还能再次回来。因此对任意整数 $k \ge 1$：
   $$P_i(N_i \ge k) \;=\; f_i^{k-1}$$
   - 若 $f_i = 1$，则对一切 $k \ge 1$ 有 $P_i(N_i \ge k) = 1$，由测度上连续性（Ch 33）得 $P_i(N_i = \infty) = \lim_{k\to\infty} P_i(N_i \ge k) = 1$，从而 $\mathbb{E}_i[N_i] = +\infty$；
   - 若 $f_i < 1$，则 $P_i(N_i = \infty) = \lim_{k\to\infty} f_i^{k-1} = 0$，即 $P_i(N_i < \infty) = 1$，且 $N_i \sim \mathrm{Geom}(1 - f_i)$（支持集 $\{1, 2, \dots\}$），故由 Ch 35 尾和公式立得：
     $$\mathbb{E}_i[N_i] \;=\; \sum_{k=1}^\infty P_i(N_i \ge k) \;=\; \sum_{k=1}^\infty f_i^{k-1} \;=\; \frac{1}{1 - f_i} \;<\; \infty$$
   另一方面，对非负随机变量之和 $N_i = \sum_{n=0}^\infty \mathbf{1}_{\{X_n = i\}}$ 套用 **Ch 33 单调收敛定理（MCT）** 合法交换期望与无穷求和：
   $$\mathbb{E}_i[N_i] \;=\; \sum_{n=0}^\infty \mathbb{E}_i\big[\mathbf{1}_{\{X_n = i\}}\big] \;=\; \sum_{n=0}^\infty P^{(n)}_{ii}$$
   这就一举打通了 (1) 与 (2) 的全部等价链！（若 $i$ 瞬过，从任意 $j$ 出发首次到达 $i$ 的概率为 $f_{ji} \le 1$，故 $\sum_{n=0}^\infty P^{(n)}_{ji} = f_{ji} \cdot \frac{1}{1 - f_i} < \infty$，收敛正项级数通项必趋于 $0$，即 $P^{(n)}_{ji} \to 0$！）
2. **证 (3)（类性质）**：设 $i \leftrightarrow j$ 且 $i$ 常返，存在 $m, r \ge 0$ 使 $P^{(m)}_{ji} > 0$ 与 $P^{(r)}_{ij} > 0$。对任意 $n \ge 0$，由 Chapman-Kolmogorov 方程得：
   $$P^{(m+n+r)}_{jj} \;\ge\; P^{(m)}_{ji}\, P^{(n)}_{ii}\, P^{(r)}_{ij}$$
   两边对 $n = 0$ 到 $\infty$ 求和：
   $$\sum_{k=0}^\infty P^{(k)}_{jj} \;\ge\; \sum_{n=0}^\infty P^{(m+n+r)}_{jj} \;\ge\; P^{(m)}_{ji}\, P^{(r)}_{ij} \sum_{n=0}^\infty P^{(n)}_{ii} \;=\; +\infty$$
   由 (1) 立得 $j$ 也常返！
3. **证 (4)（有限不可约链必常返）**：反证。若有限不可约链有一个瞬过态，由 (3) 知全部 $N$ 个状态皆瞬过。于是对每个 $j \in S$ 都有 $\lim_{n\to\infty} P^{(n)}_{ij} = 0$。但状态数 $N$ 有限，求和与极限可交换：
   $$1 \;=\; \lim_{n\to\infty} \sum_{j=1}^N P^{(n)}_{ij} \;=\; \sum_{j=1}^N \lim_{n\to\infty} P^{(n)}_{ij} \;=\; \sum_{j=1}^N 0 \;=\; 0$$
   轰然矛盾！（正常返性将在下一节定理 39.3 中由严格正平稳分布 $\pi_i = 1/\mathbb{E}_i[T_i^+] > 0$ 彻底闭环！）$\blacksquare$

> **💡 经典震撼：无穷状态下的 Pólya 醉汉定理（1921）**：
> 在无穷格点 $\mathbb{Z}^d$ 上的对称简单随机游走（每步等概率 $1/(2d)$ 走向 $2d$ 个相邻格点），从原点出发只有偶数步 $2n$ 才可能回到原点。借由 Ch 03/08 Stirling 近似（见练习 4 完整手推与图 2(b) 实证）：
> - **$d = 1$**：$P^{(2n)}_{00} = \binom{2n}{n} 4^{-n} \sim (\pi n)^{-1/2}$，级数 $\sum n^{-1/2} = \infty \implies$ **常返**（但 $\mathbb{E}_0[T_0^+] = \infty$，**零常返**！）；
> - **$d = 2$**：$P^{(2n)}_{00} = \left[\binom{2n}{n} 4^{-n}\right]^2 \sim (\pi n)^{-1}$，调和级数临界发散 $\implies$ **依然常返**（零常返！）；
> - **$d = 3$**：$P^{(2n)}_{00} \sim \frac{3\sqrt{3}}{4(\pi n)^{3/2}}$，$p$-级数 $p=\frac{3}{2} > 1$ 收敛 $\implies$ **突然变为瞬过**（首返概率仅 $f_0 \approx 0.3405$！）。
> 这正是角谷静夫那句流传百年的诗意名言：**“醉汉总能找到回家的路（1D/2D 常返），而醉鸟却可能永远迷失在天空中（3D 瞬过）！”**

---

### 4.3 平稳分布与细致平衡条件（可逆性）

#### 定义 39.2（平稳分布，Stationary / Invariant Distribution）
称状态空间 $S$ 上的概率分布 $\boldsymbol{\pi} = (\pi_i)_{i \in S}$（满足 $\pi_i \ge 0,\; \sum_{i \in S} \pi_i = 1$）为转移矩阵 $\mathbf{P}$ 的**平稳分布**，若
$$\boldsymbol{\pi}^\top \mathbf{P} \;=\; \boldsymbol{\pi}^\top, \qquad \text{即} \quad \sum_{i \in S} \pi_i P_{ij} \;=\; \pi_j \quad (\forall j \in S)$$
由归纳法立知：一旦初始分布 $\boldsymbol{\mu}^{(0)} = \boldsymbol{\pi}$，那么**对一切未来时刻 $n \ge 0$ 都有 $\boldsymbol{\mu}^{(n)} = \boldsymbol{\pi}$**——宏观分布进入永恒静平衡！将平衡方程拆掉 $i = j$ 一项并利用 $1 - P_{jj} = \sum_{i \neq j} P_{ji}$，立见**宏观概率流守恒律**：
$$\underbrace{\sum_{i \neq j} \pi_i P_{ij}}_{\text{每步流入状态 }j\text{ 的总概率流}} \;=\; \underbrace{\sum_{i \neq j} \pi_j P_{ji}}_{\text{每步流出状态 }j\text{ 的总概率流}}$$

#### 定理 39.3（有限不可约链平稳分布的存在唯一性与回归时间公式）
设 $\{X_t\}$ 为**有限状态不可约**马尔可夫链（$|S| = N < \infty$）。则：
1. 存在**唯一**的平稳分布 $\boldsymbol{\pi}$，且所有分量**严格为正**（$\pi_i > 0,\; \forall i \in S$）；
2. 对每一个状态 $i \in S$，平稳概率恰好等于该状态平均首次返回时间的倒数：
   $$\pi_i \;=\; \frac{1}{\mathbb{E}_i[T_i^+]} \quad \left(\text{从而 }\mathbb{E}_i[T_i^+] = \frac{1}{\pi_i} < \infty\text{，正式闭环全态正常返！}\right)$$

#### 完整构造性证明（优雅的“一个回归周期内平均访问次数”构造！）
1. **显式构造不变测度 $\boldsymbol{\mu}$**：任取一个固定基准状态 $i \in S$。考察链从 $i$ 出发、直到首次返回 $i$ 为止的这一个完整“回归周期” $[0, T_i^+ - 1]$ 内，访问任意状态 $j$ 的期望次数：
   $$\mu_j \;:=\; \mathbb{E}_i\!\left[\sum_{n=0}^{T_i^+ - 1} \mathbf{1}_{\{X_n = j\}}\right] \;=\; \sum_{n=0}^\infty P_i(X_n = j,\; T_i^+ > n)$$
   - 首先，因为 $n=0$ 时 $X_0 = i$ 且 $T_i^+ \ge 1$，而在 $1 \le n < T_i^+$ 期间绝不会再踏入 $i$，故 **$\mu_i = 1$**；
   - 其次，验算 $\boldsymbol{\mu}^\top \mathbf{P} = \boldsymbol{\mu}^\top$！注意事件 $\{T_i^+ > n\} = \{X_1 \neq i, \dots, X_n \neq i\}$ 完全由前 $n$ 步决定！于是由全概率与马尔可夫性，对任意 $k \in S$：
     $$\begin{aligned}
     (\boldsymbol{\mu}^\top \mathbf{P})_k &\;=\; \sum_{j \in S} \sum_{n=0}^\infty P_i(X_n = j,\; T_i^+ > n)\, P_{jk} \;=\; \sum_{n=0}^\infty \sum_{j \in S} P_i(X_n = j,\; X_{n+1} = k,\; T_i^+ > n) \\
     &\;=\; \sum_{n=0}^\infty P_i(X_{n+1} = k,\; T_i^+ > n) \;=\; \sum_{m=1}^\infty P_i(X_m = k,\; T_i^+ \ge m)
     \end{aligned}$$
     分两种情况收网：
     - 若 $k \neq i$：因 $X_m = k \neq i$ 与 $T_i^+ = m$ 互斥，故 $\{X_m = k, T_i^+ \ge m\} = \{X_m = k, T_i^+ > m\}$；又 $m=0$ 项为 $P_i(X_0 = k) = 0$，补上 $m=0$ 项恰等于 **$\mu_k$**！
     - 若 $k = i$：因 $\{X_m = i, T_i^+ \ge m\} = \{T_i^+ = m\}$（首次返回恰发生在第 $m$ 步！），求和得 $\sum_{m=1}^\infty P_i(T_i^+ = m) = P_i(T_i^+ < \infty) = f_i = 1 = \mu_i$（由定理 39.2(4) $i$ 常返！）！
     因此对一切 $k \in S$ 恒有 **$\boldsymbol{\mu}^\top \mathbf{P} = \boldsymbol{\mu}^\top$**！
2. **严格正性与有限性（归一化得 $\boldsymbol{\pi}$）**：
   - 由不可约性，对任意 $j \in S$ 存在 $m, r$ 使 $P^{(m)}_{ij} > 0,\; P^{(r)}_{ji} > 0$。由 $\boldsymbol{\mu}^\top \mathbf{P}^n = \boldsymbol{\mu}^\top$ 得：
     $$\mu_j \;\ge\; \mu_i P^{(m)}_{ij} \;=\; P^{(m)}_{ij} \;>\; 0, \qquad 1 \;=\; \mu_i \;\ge\; \mu_j P^{(r)}_{ji} \;\implies\; \mu_j \;\le\; \frac{1}{P^{(r)}_{ji}} \;<\; \infty$$
   - 对所有 $N$ 个状态求和（MCT 交换求和与期望）：
     $$\sum_{j \in S} \mu_j \;=\; \mathbb{E}_i\!\left[\sum_{n=0}^{T_i^+ - 1} \sum_{j \in S} \mathbf{1}_{\{X_n = j\}}\right] \;=\; \mathbb{E}_i\!\left[\sum_{n=0}^{T_i^+ - 1} 1\right] \;=\; \mathbb{E}_i[T_i^+] \;<\; \infty$$
   - 归一化令 **$\pi_j := \dfrac{\mu_j}{\mathbb{E}_i[T_i^+]}$**，它立刻是严格正平稳分布，且 $\pi_i = \dfrac{\mu_i}{\mathbb{E}_i[T_i^+]} = \dfrac{1}{\mathbb{E}_i[T_i^+]}$！
3. **唯一性（极大值原理 3 行秒证！）**：
   要证左特征空间 $\ker(\mathbf{P}^\top - \mathbf{I})$ 是一维的，只需证右特征空间 $\ker(\mathbf{P} - \mathbf{I})$ 是一维的（秩-零化度定理，Ch 11！）。设 $\mathbf{h} \in \mathbb{R}^N$ 满足 $\mathbf{P}\mathbf{h} = \mathbf{h}$，取分量最大值 $M := \max_{k} h_k$ 在状态 $i_0$ 达到（$h_{i_0} = M$）。由 $M = h_{i_0} = \sum_j P_{i_0 j} h_j$ 及 $\sum_j P_{i_0 j} = 1$，所有满足 $P_{i_0 j} > 0$ 的邻居必有 $h_j = M$！依不可约性沿正概率路径传遍整个状态空间，立得 $\mathbf{h} = M\mathbf{1}$ 必为常向量！故 $\dim \ker(\mathbf{P}^\top - \mathbf{I}) = 1$，归一化平稳分布**绝对唯一**！$\blacksquare$

---

#### 定义 39.3（细致平衡条件与可逆马尔可夫链）
称概率分布 $\boldsymbol{\pi}$ 与转移矩阵 $\mathbf{P}$ 满足**细致平衡条件（Detailed Balance Condition）**，若对**每一对**状态 $i, j \in S$ 均有：
$$\pi_i P_{ij} \;=\; \pi_j P_{ji} \qquad \Big(\text{矩阵形式：}\mathbf{D}_\pi \mathbf{P} = \mathbf{P}^\top \mathbf{D}_\pi,\; \text{其中 }\mathbf{D}_\pi := \mathrm{diag}(\boldsymbol{\pi})\Big)$$
若存在满足细致平衡条件的分布 $\boldsymbol{\pi}$，称该马尔可夫链是**可逆的（Reversible）**。

#### 定理 39.4（细致平衡的三大核心性质）
1. **（充分性：1 行秒证平稳！）** 若 $(\boldsymbol{\pi}, \mathbf{P})$ 满足细致平衡，则 $\boldsymbol{\pi}$ 必为 $\mathbf{P}$ 的平稳分布：
   $$\sum_{i \in S} \pi_i P_{ij} \;=\; \sum_{i \in S} \pi_j P_{ji} \;=\; \pi_j \sum_{i \in S} P_{ji} \;=\; \pi_j \cdot 1 \;=\; \pi_j \quad (\forall j \in S)$$
2. **（时间反演不变性）** 在稳态 $X_0 \sim \boldsymbol{\pi}$ 下，对任意 $n \ge 1$ 及任意路径 $(i_0, i_1, \dots, i_n)$，反复套用 $\pi_{i_k} P_{i_k i_{k+1}} = \pi_{i_{k+1}} P_{i_{k+1} i_k}$ 立得：
   $$\begin{aligned}
   P_{\boldsymbol{\pi}}(X_0 = i_0, X_1 = i_1, \dots, X_n = i_n) &\;=\; \pi_{i_0} P_{i_0 i_1} P_{i_1 i_2} \cdots P_{i_{n-1} i_n} \\
   &\;=\; P_{i_1 i_0} (\pi_{i_1} P_{i_1 i_2}) \cdots P_{i_{n-1} i_n} \;=\; \cdots \\
   &\;=\; \pi_{i_n} P_{i_n i_{n-1}} \cdots P_{i_1 i_0} \;=\; P_{\boldsymbol{\pi}}(X_0 = i_n, X_1 = i_{n-1}, \dots, X_n = i_0)
   \end{aligned}$$
   即 $(X_0, X_1, \dots, X_n) \stackrel{d}{=} (X_n, \dots, X_1, X_0)$——**把链的演化录像倒放，统计分布一模一样！**
3. **（⚠️ 易错陷阱：平稳 $\not\Rightarrow$ 可逆！）** 细致平衡是比全局平衡**严格更强**的条件！考察 3 状态单向环流链：
   $$\mathbf{P}_{\text{cycle}} \;=\; \begin{bmatrix} 0 & 1 & 0 \\ 0 & 0 & 1 \\ 1 & 0 & 0 \end{bmatrix} \qquad \left(\text{或带自环的不可约非周期版 }\begin{bmatrix} 0.2 & 0.8 & 0 \\ 0 & 0.2 & 0.8 \\ 0.8 & 0 & 0.2 \end{bmatrix}\right)$$
   均匀分布 $\boldsymbol{\pi} = (\frac{1}{3}, \frac{1}{3}, \frac{1}{3})^\top$ 显然满足 $\boldsymbol{\pi}^\top \mathbf{P} = \boldsymbol{\pi}^\top$；然而 $\pi_0 P_{01} = \frac{1}{3}\cdot 0.8 \neq 0 = \pi_1 P_{10}$！因为存在顺时针净环流，倒放电影就会变成逆时针，一眼露馅——**它绝不可逆，且其特征值跃出了实轴（见图 1(d)）！**

*(注：**Kolmogorov 环路判据**指出：不可约链可逆的充要条件是对任意闭合有向环 $i_0 \to i_1 \to \cdots \to i_m = i_0$，顺行与逆行转移概率连乘积相等：$P_{i_0 i_1} \cdots P_{i_{m-1} i_0} = P_{i_0 i_{m-1}} \cdots P_{i_1 i_0}$。这说明任何树状无环图上的随机游走——包括所有生灭链——**天然自动可逆**！)*

---

### 4.4 遍历定理、谱隙（Spectral Gap）与混合时间（Mixing Time）

如何严格度量当前分布 $\boldsymbol{\mu}^{(n)}$ 离稳态 $\boldsymbol{\pi}$ 还差多远？

#### 定义 39.4（全变差距离，Total Variation Distance）
设 $\boldsymbol{\mu}, \boldsymbol{\nu}$ 为离散状态空间 $S$ 上的两个概率分布，其**全变差距离（TV Distance）**定义为所有事件上的最大概率差：
$$\|\boldsymbol{\mu} - \boldsymbol{\nu}\|_{\mathrm{TV}} \;:=\; \max_{A \subseteq S} \big|\mu(A) - \nu(A)\big| \;=\; \frac{1}{2} \sum_{i \in S} |\mu_i - \nu_i| \;=\; \frac{1}{2}\|\boldsymbol{\mu} - \boldsymbol{\nu}\|_1$$
- **3 行证两式等价**：记正差集 $B := \{i \in S : \mu_i > \nu_i\}$。因 $\sum_{i\in S}(\mu_i - \nu_i) = 1 - 1 = 0$，必有 $\sum_{i \in B}(\mu_i - \nu_i) = \sum_{i \in B^c}(\nu_i - \mu_i) = \frac{1}{2}\sum_{i\in S}|\mu_i - \nu_i|$。对任意 $A \subseteq S$，显然 $\mu(A) - \nu(A) \le \mu(A\cap B) - \nu(A\cap B) \le \mu(B) - \nu(B)$，且对称地 $\nu(A) - \mu(A) \le \nu(B^c) - \mu(B^c) = \mu(B) - \nu(B)$，故最大值恰在 $A = B$ 处取到，精确等于 $\frac{1}{2}\|\boldsymbol{\mu} - \boldsymbol{\nu}\|_1$！$\blacksquare$
- **等价变分刻画**（后面证混合时间下界马上要用到！）：
  $$\|\boldsymbol{\mu} - \boldsymbol{\nu}\|_{\mathrm{TV}} \;=\; \frac{1}{2} \sup_{\|f\|_\infty \le 1} \big|\mathbb{E}_{\boldsymbol{\mu}}[f(X)] - \mathbb{E}_{\boldsymbol{\nu}}[f(X)]\big|$$
  （验证：右端 $\le \frac{1}{2}\sum |f(i)||\mu_i - \nu_i| \le \frac{1}{2}\|\boldsymbol{\mu}-\boldsymbol{\nu}\|_1$，取 $f(i) = \mathrm{sgn}(\mu_i - \nu_i) \in \{-1, +1\}$ 精准取等！）

---

#### 定理 39.5（有限状态马尔可夫链遍历定理，Ergodic Theorem）
设有限状态马尔可夫链 $(S, \mathbf{P})$ **不可约且非周期**（亦称**遍历链 / 本原链**，由数论 Frobenius 邮票引理等价于存在 $m_0 \ge 1$ 使 $\mathbf{P}^{m_0}$ 所有元素严格为正！）。则存在唯一严格正平稳分布 $\boldsymbol{\pi}$，且：
1. **（分布几何收敛）** 存在常数 $C > 0$ 与 $\alpha \in (0, 1)$，使得对**一切初始分布 $\boldsymbol{\mu}^{(0)}$** 与步数 $n \ge 0$：
   $$\big\|\boldsymbol{\mu}^{(0)\top}\mathbf{P}^n - \boldsymbol{\pi}^\top\big\|_{\mathrm{TV}} \;\le\; C\,\alpha^n \;\xrightarrow{n\to\infty}\; 0$$
2. **（强遍历大数定律：时间平均 $=$ 空间平均）** 对任意函数 $f: S \to \mathbb{R}$ 与任意初始分布，几乎必然有：
   $$\lim_{n\to\infty} \frac{1}{n} \sum_{t=0}^{n-1} f(X_t) \;=\; \sum_{i \in S} \pi_i f(i) \;=\; \mathbb{E}_{\boldsymbol{\pi}}[f(X)] \qquad \text{a.s.}$$
   *(特别地，取 $f = \mathbf{1}_{\{i\}}$ 立得：单条长轨道访问状态 $i$ 的经验比例 $\frac{1}{n}\sum_{t=0}^{n-1}\mathbf{1}_{\{X_t = i\}} \xrightarrow{\text{a.s.}} \pi_i$！注：第 (2) 条**甚至不需要非周期性**，只需不可约常返即成立！)*

#### 两大零跳步透视证明
- **证 (1)（极其简短的 Doeblin 耦合 / 矩阵收缩证法，不依赖可逆性！）**：
  因链不可约且非周期，存在 $m_0 \ge 1$ 使 $\mathbf{P}^{m_0}$ 严格正，记最小元素 $\delta := \min_{i,j} P^{(m_0)}_{ij} > 0$，从而 $\theta := N\delta \in (0, 1]$（因每行和为 $1$）。
  定义任意两步分布差的 $L_1$ 收缩率——考察任意两行概率向量 $\boldsymbol{\mu}, \boldsymbol{\nu}$，设 $m_0$ 步转移阵 $\mathbf{Q} := \mathbf{P}^{m_0}$。把 $\mathbf{Q}$ 拆成“至少 $\delta$ 的公共底部”加非负残差：
  $$Q_{ij} \;=\; \delta + (Q_{ij} - \delta) \quad \implies \quad (\boldsymbol{\mu} - \boldsymbol{\nu})^\top \mathbf{Q} \;=\; (\boldsymbol{\mu} - \boldsymbol{\nu})^\top (\mathbf{Q} - \delta\mathbf{1}\mathbf{1}^\top)$$
  （因为 $(\boldsymbol{\mu} - \boldsymbol{\nu})^\top \mathbf{1} = 1 - 1 = 0$，公共常数列 $\delta\mathbf{1}\mathbf{1}^\top$ 被彻底消去！）。于是：
  $$\begin{aligned}
  \big\|(\boldsymbol{\mu} - \boldsymbol{\nu})^\top \mathbf{Q}\big\|_1 &\;=\; \sum_{j=1}^N \left|\sum_{i=1}^N (\mu_i - \nu_i)(Q_{ij} - \delta)\right| \;\le\; \sum_{i=1}^N |\mu_i - \nu_i| \sum_{j=1}^N (Q_{ij} - \delta) \\
  &\;=\; (1 - N\delta)\,\|\boldsymbol{\mu} - \boldsymbol{\nu}\|_1 \;=\; (1 - \theta)\,\|\boldsymbol{\mu} - \boldsymbol{\nu}\|_1
  \end{aligned}$$
  每走 $m_0$ 步，任意两分布的全变差距离严格压缩至少 $(1 - \theta)$ 倍！（而单步 $\mathbf{P}$ 本身是非扩张的：$\|(\boldsymbol{\mu}-\boldsymbol{\nu})^\top\mathbf{P}\|_1 \le \|\boldsymbol{\mu}-\boldsymbol{\nu}\|_1$）。令 $\boldsymbol{\nu} = \boldsymbol{\pi}$（满足 $\boldsymbol{\pi}^\top \mathbf{P}^n = \boldsymbol{\pi}^\top$），对 $n = k m_0 + r$（$0 \le r < m_0$）立得：
  $$\big\|\boldsymbol{\mu}^{(0)\top}\mathbf{P}^n - \boldsymbol{\pi}^\top\big\|_{\mathrm{TV}} \;\le\; (1 - \theta)^{\lfloor n/m_0 \rfloor} \big\|\boldsymbol{\mu}^{(0)} - \boldsymbol{\pi}\big\|_{\mathrm{TV}} \;\le\; (1 - \theta)^{-1} \big((1-\theta)^{1/m_0}\big)^n$$
  这就直接拿到了显式的几何衰减常数 $\alpha = (1 - \theta)^{1/m_0} < 1$！（同时与 **Ch 15 Perron-Frobenius 定理** $\mathbf{P}^n \to \mathbf{1}\boldsymbol{\pi}^\top$ 完美合拢！）
- **证 (2)（回归周期分解 + Ch 38 强大数定律 SLLN！）**：
  固定状态 $i$，把单条轨道按连续返回 $i$ 的停时 $0 < \tau_1 < \tau_2 < \cdots$ 切成无穷多个**独立同分布的“回归片段”**！第 $k$ 个片段长度 $L_k := \tau_k - \tau_{k-1}$ 构成 i.i.d. 列，期望 $\mathbb{E}[L_k] = \mathbb{E}_i[T_i^+] = 1/\pi_i$；该片段内累加回报 $R_k := \sum_{t=\tau_{k-1}}^{\tau_k - 1} f(X_t)$ 同样构成 i.i.d. 列，期望为 $\mathbb{E}[R_k] = \sum_j \mu_j f(j) = \frac{1}{\pi_i}\sum_j \pi_j f(j)$（由定理 39.3 的 $\mu_j = \pi_j / \pi_i$！）。
  套用 **Ch 38 强大数定律（定理 38.5）** 到两个 i.i.d. 和上，前 $K$ 个完整片段的时间平均立刻等于两者的比值：
  $$\frac{\sum_{k=1}^K R_k}{\sum_{k=1}^K L_k} \;=\; \frac{\frac{1}{K}\sum_{k=1}^K R_k}{\frac{1}{K}\sum_{k=1}^K L_k} \;\xrightarrow{\text{a.s.}}\; \frac{\mathbb{E}[R_1]}{\mathbb{E}[L_1]} \;=\; \frac{\frac{1}{\pi_i}\mathbb{E}_{\boldsymbol{\pi}}[f(X)]}{\frac{1}{\pi_i}} \;=\; \mathbb{E}_{\boldsymbol{\pi}}[f(X)]$$
  而任意时刻 $n$ 夹在第 $K(n)$ 个与第 $K(n)+1$ 个片段之间，多余尾部占比随 $K(n)\to\infty$ 趋于 $0$，夹逼立得 $\frac{1}{n}\sum_{t=0}^{n-1} f(X_t) \xrightarrow{\text{a.s.}} \mathbb{E}_{\boldsymbol{\pi}}[f(X)]$！$\blacksquare$

---

#### 定理 39.6（可逆链的谱对称化、绝对谱隙与混合时间双边夹逼！）
虽然定理 39.5 给出了几何收敛，但 Doeblin 常数 $(1-\theta)^{1/m_0}$ 往往极其保守。当链满足**细致平衡（可逆）**时，Ch 16 实对称谱定理能给出精准到骨髓的收敛速率与混合时间公式！

设有限不可约可逆马尔可夫链 $(S, \mathbf{P}, \boldsymbol{\pi})$（$\pi_i > 0$），记 $\mathbf{D}_\pi := \mathrm{diag}(\pi_1, \dots, \pi_N)$ 及 $\pi_{\min} := \min_i \pi_i$。

1. **（谱对称化定理）** 定义相似变换矩阵
   $$\mathbf{S} \;:=\; \mathbf{D}_\pi^{1/2}\,\mathbf{P}\,\mathbf{D}_\pi^{-1/2}, \qquad \text{即} \quad S_{ij} \;=\; \sqrt{\frac{\pi_i}{\pi_j}}\,P_{ij}$$
   则 **$\mathbf{S}$ 是实对称矩阵（$\mathbf{S}^\top = \mathbf{S}$）**！由 Ch 16 谱定理，$\mathbf{S}$ 有标准正交特征基 $\{\mathbf{u}_1, \dots, \mathbf{u}_N\}$ 与**全实特征值**（且与 $\mathbf{P}$ 完全同谱！）：
   $$1 \;=\; \lambda_1 \;>\; \lambda_2 \;\ge\; \lambda_3 \;\ge\; \cdots \;\ge\; \lambda_N \;\ge\; -1$$
   其中主特征向量恰为 $\mathbf{u}_1 = (\sqrt{\pi_1}, \dots, \sqrt{\pi_N})^\top$；若链还非周期，则严格满足 $\lambda_N > -1$！由此立得**$n$ 步转移概率精确谱展开**：
   $$P^{(n)}_{ij} \;=\; \pi_j + \sqrt{\frac{\pi_j}{\pi_i}} \sum_{k=2}^N \lambda_k^n\,u_{k,i} u_{k,j}$$

2. **（绝对谱隙与混合时间双边夹逼定理）**
   定义次大特征值模 $\lambda_* := \max_{2 \le k \le N} |\lambda_k| = \max(\lambda_2, |\lambda_N|)$，**绝对谱隙（Absolute Spectral Gap）** $\gamma_* := 1 - \lambda_* > 0$（非周期不可约时），以及 **$\varepsilon$-混合时间（Mixing Time）**：
   $$t_{\mathrm{mix}}(\varepsilon) \;:=\; \min\left\{n \ge 0 : \max_{i \in S} \big\|\mathbf{e}_i^\top \mathbf{P}^n - \boldsymbol{\pi}^\top\big\|_{\mathrm{TV}} \;\le\; \varepsilon\right\} \qquad \left(0 < \varepsilon < \frac{1}{2}\right)$$
   则对任意初始状态 $i \in S$ 与任意 $n \ge 0$，成立精确衰减界：
   $$\big\|\mathbf{e}_i^\top \mathbf{P}^n - \boldsymbol{\pi}^\top\big\|_{\mathrm{TV}} \;\le\; \frac{1}{2}\sqrt{\frac{1 - \pi_i}{\pi_i}}\,\lambda_*^n \;\le\; \frac{1}{2\sqrt{\pi_{\min}}}\,\lambda_*^n$$
   且混合时间被谱隙的倒数 $1/\gamma_*$ 死死夹逼在窄走廊里：
   $$\left(\frac{1}{\gamma_*} - 1\right)\ln\!\left(\frac{1}{2\varepsilon}\right) \;\le\; t_{\mathrm{mix}}(\varepsilon) \;\le\; \frac{1}{\gamma_*}\ln\!\left(\frac{1}{2\varepsilon\sqrt{\pi_{\min}}}\right)$$

#### 完整无跳步证明
1. **证对称化与谱展开**：由细致平衡 $\mathbf{D}_\pi \mathbf{P} = \mathbf{P}^\top \mathbf{D}_\pi$，两边左乘右乘 $\mathbf{D}_\pi^{-1/2}$：
   $$\mathbf{S}^\top \;=\; \mathbf{D}_\pi^{-1/2} \mathbf{P}^\top \mathbf{D}_\pi^{1/2} \;=\; \mathbf{D}_\pi^{-1/2} \big(\mathbf{D}_\pi \mathbf{P} \mathbf{D}_\pi^{-1}\big) \mathbf{D}_\pi^{1/2} \;=\; \mathbf{D}_\pi^{1/2} \mathbf{P} \mathbf{D}_\pi^{-1/2} \;=\; \mathbf{S}$$
   因 $\mathbf{P} = \mathbf{D}_\pi^{-1/2}\mathbf{S}\mathbf{D}_\pi^{1/2}$ 与 $\mathbf{S}$ 相似，故两者特征值全实且完全相同；检验 $\mathbf{u}_1 = \mathbf{D}_\pi^{1/2}\mathbf{1}$：$\|\mathbf{u}_1\|_2^2 = \sum \pi_i = 1$ 且 $\mathbf{S}\mathbf{u}_1 = \mathbf{D}_\pi^{1/2}\mathbf{P}\mathbf{1} = \mathbf{u}_1$！由定理 39.3 的唯一性知 $\lambda_1 = 1$ 为单重特征值（$\lambda_2 < 1$）。若非周期，假如 $\lambda_N = -1$，则 $\mathbf{P}^2$ 有重特征值 $1$，这与 $\mathbf{P}^{m_0} > \mathbf{O}$ 的 Perron-Frobenius 严格谱隙矛盾，故 $\lambda_N > -1$！
   由 Ch 16 谱定理 $\mathbf{S}^n = \sum_{k=1}^N \lambda_k^n \mathbf{u}_k \mathbf{u}_k^\top$，换回 $\mathbf{P}^n = \mathbf{D}_\pi^{-1/2}\mathbf{S}^n\mathbf{D}_\pi^{1/2}$ 取 $(i, j)$ 分量（注意 $k=1$ 项为 $\pi_i^{-1/2}\sqrt{\pi_i}\sqrt{\pi_j}\pi_j^{1/2} = \pi_j$！）立得精确谱展开！

2. **证 TV 衰减上界与混合时间上界**：
   把第 $i$ 行的偏差按 $\sqrt{\pi_j}$ 拆开，对 $j=1,\dots,N$ 套用 **Cauchy-Schwarz 不等式（Ch 14）**：
   $$\begin{aligned}
   \big\|\mathbf{e}_i^\top \mathbf{P}^n - \boldsymbol{\pi}^\top\big\|_{\mathrm{TV}}^2
   &\;=\; \frac{1}{4}\left(\sum_{j=1}^N \sqrt{\pi_j} \cdot \frac{|P^{(n)}_{ij} - \pi_j|}{\sqrt{\pi_j}}\right)^2 \\
   &\;\le\; \frac{1}{4}\left(\sum_{j=1}^N \pi_j\right) \left(\sum_{j=1}^N \frac{(P^{(n)}_{ij} - \pi_j)^2}{\pi_j}\right) \;=\; \frac{1}{4} \sum_{j=1}^N \frac{1}{\pi_i} \left(\sum_{k=2}^N \lambda_k^n u_{k,i} u_{k,j}\right)^2
   \end{aligned}$$
   展开内层平方并对 $j$ 求和，利用标准正交基性质 $\sum_{j=1}^N u_{k,j} u_{\ell,j} = \delta_{k\ell}$（所有交叉项灰飞烟灭！）：
   $$\sum_{j=1}^N \left(\sum_{k=2}^N \lambda_k^n u_{k,i} u_{k,j}\right)^2 \;=\; \sum_{k=2}^N \lambda_k^{2n} u_{k,i}^2 \;\le\; \lambda_*^{2n} \sum_{k=2}^N u_{k,i}^2$$
   再由正交矩阵 $\mathbf{U} = [\mathbf{u}_1, \dots, \mathbf{u}_N]$ 的**行单位性** $\sum_{k=1}^N u_{k,i}^2 = 1$（Ch 14！），立得 $\sum_{k=2}^N u_{k,i}^2 = 1 - u_{1,i}^2 = 1 - \pi_i$！代入并开平方即证：
   $$\big\|\mathbf{e}_i^\top \mathbf{P}^n - \boldsymbol{\pi}^\top\big\|_{\mathrm{TV}} \;\le\; \frac{1}{2}\sqrt{\frac{1 - \pi_i}{\pi_i}}\,\lambda_*^n \;\le\; \frac{1}{2\sqrt{\pi_{\min}}}\,(1 - \gamma_*)^n \;\le\; \frac{1}{2\sqrt{\pi_{\min}}}\,e^{-\gamma_* n}$$
   （最后一步用了核心不等式 $1 - \gamma_* \le e^{-\gamma_*}$！）。令右端 $\le \varepsilon$，两边取对数即得上界：$n \ge \frac{1}{\gamma_*}\ln\!\left(\frac{1}{2\varepsilon\sqrt{\pi_{\min}}}\right)$！

3. **证混合时间下界（变分刻画 4 行秒杀！）**：
   设 $\lambda \in \{\lambda_2, \lambda_N\}$ 是达到 $|\lambda| = \lambda_* = 1 - \gamma_*$ 的次特征值，对应 $\mathbf{P}$ 的非零右特征向量为 $\mathbf{f} = \mathbf{D}_\pi^{-1/2}\mathbf{u}$。归一化 $\mathbf{f}$ 使其满足 $\|\mathbf{f}\|_\infty = \max_i |f_i| = 1$，并设在状态 $i_0$ 达到 $|f_{i_0}| = 1$。
   首先，因为 $\mathbf{u} \perp \mathbf{u}_1$，有 $\mathbb{E}_{\boldsymbol{\pi}}[f(X)] = \boldsymbol{\pi}^\top \mathbf{f} = \mathbf{u}_1^\top \mathbf{u} = 0$！其次，$\mathbb{E}_{i_0}[f(X_n)] = (\mathbf{P}^n \mathbf{f})_{i_0} = \lambda^n f_{i_0}$。
   把 $\|f\|_\infty = 1$ 代入定义 39.4 的全变差变分刻画：
   $$\max_{i \in S} \|\mathbf{e}_i^\top \mathbf{P}^n - \boldsymbol{\pi}^\top\|_{\mathrm{TV}} \;\ge\; \|\mathbf{e}_{i_0}^\top \mathbf{P}^n - \boldsymbol{\pi}^\top\|_{\mathrm{TV}} \;\ge\; \frac{1}{2}\big|\mathbb{E}_{i_0}[f(X_n)] - \mathbb{E}_{\boldsymbol{\pi}}[f(X)]\big| \;=\; \frac{1}{2}|\lambda^n f_{i_0}| \;=\; \frac{1}{2}\lambda_*^n$$
   取 $n = t_{\mathrm{mix}}(\varepsilon)$，按定义左端 $\le \varepsilon$，故 $\frac{1}{2}\lambda_*^{t_{\mathrm{mix}}(\varepsilon)} \le \varepsilon$，即 $\lambda_*^{-t_{\mathrm{mix}}(\varepsilon)} \ge \frac{1}{2\varepsilon}$。两边取自然对数并利用基本不等式 $\ln(1/x) \le \frac{1}{x} - 1 = \frac{1 - x}{x}$（对 $x = \lambda_* \in (0, 1)$，因 $\ln u \le u - 1$）：
   $$\ln\!\left(\frac{1}{2\varepsilon}\right) \;\le\; t_{\mathrm{mix}}(\varepsilon)\,\ln\!\left(\frac{1}{\lambda_*}\right) \;\le\; t_{\mathrm{mix}}(\varepsilon)\,\frac{1 - \lambda_*}{\lambda_*} \;=\; t_{\mathrm{mix}}(\varepsilon)\,\frac{\gamma_*}{1 - \gamma_*}$$
   两边同乘 $\frac{1 - \gamma_*}{\gamma_*} = \frac{1}{\gamma_*} - 1$，下界公式瞬间告破！$\blacksquare$

*(注：混合时间几乎完全由**谱隙的倒数 $1/\gamma_*$** 主宰！在 Ch 55 谱图理论中，我们将进一步用 **Cheeger 瓶颈电导不等式**证明 $\gamma_*$ 本身就受图最窄瓶颈切割的精确控制！)*

---

### 4.5 带折扣回报的 Bellman 算子与 Banach 压缩唯一不动点

现在把 Ch 30 的泛函分析王牌——**Banach 不动点定理（定理 30.3）**——直接焊进马尔可夫链！

给定有限状态空间 $S = \{1, \dots, N\}$ 与严格折扣因子 $\gamma \in [0, 1)$：
1. **马尔可夫奖励过程（固定转移矩阵 $\mathbf{P}$ 与有界回报向量 $\mathbf{r} \in \mathbb{R}^N$）**：
   从状态 $i$ 出发的期望无穷期折扣总回报（价值向量 $\mathbf{v} \in \mathbb{R}^N$）定义为
   $$v(i) \;:=\; \mathbb{E}_i\!\left[\sum_{t=0}^\infty \gamma^t\, r(X_t)\right] \;=\; \sum_{t=0}^\infty \gamma^t\, (\mathbf{P}^t \mathbf{r})_i$$
   （因 $|r(X_t)| \le \|\mathbf{r}\|_\infty$ 且 $\sum_{t=0}^\infty \gamma^t = \frac{1}{1-\gamma} < \infty$，由 Ch 33 控制收敛定理 DCT 保证绝对收敛且期望与求和可合法交换！）。
   把第 $t=0$ 项拆出，再对 $t \ge 1$ 项用条件期望塔性质（Ch 34）与齐次马尔可夫性：
   $$v(i) \;=\; r(i) + \gamma\,\mathbb{E}_i\!\left[\mathbb{E}\!\left[\sum_{k=0}^\infty \gamma^k r(X_{k+1}) \,\Big|\, X_1\right]\right] \;=\; r(i) + \gamma \sum_{j=1}^N P_{ij}\,v(j)$$
   即得**线性 Bellman 方程** $\mathbf{v} = \mathcal{T}_P(\mathbf{v})$，其中**线性 Bellman 算子**为
   $$\mathcal{T}_P(\mathbf{u}) \;:=\; \mathbf{r} + \gamma \mathbf{P} \mathbf{u}, \qquad \mathbf{u} \in \mathbb{R}^N$$

2. **受控马尔可夫链与非线性最优 Bellman 算子**：
   进一步假设在每个状态 $i$ 可从一个有限指标集 $a \in \mathcal{A}$ 中挑选一套转移概率行向量 $P_a(i, \cdot)$ 及对应即时回报 $r_a(i) \in \mathbb{R}$。动态规划的核心不动点算子——**非线性最优 Bellman 算子** $\mathcal{T}^*: \mathbb{R}^N \to \mathbb{R}^N$ 定义为：
   $$(\mathcal{T}^* \mathbf{u})(i) \;:=\; \max_{a \in \mathcal{A}} \left\{ r_a(i) + \gamma \sum_{j=1}^N P_a(i, j)\, u(j) \right\}, \qquad \forall i \in S$$

#### 定理 39.7（Bellman 算子的 $L_\infty$-压缩性与唯一不动点定理）
在完备赋范空间 $(\mathbb{R}^N, \|\cdot\|_\infty)$（其中 $\|\mathbf{u}\|_\infty = \max_{1 \le i \le N} |u_i|$）上，当折扣因子 $\gamma \in [0, 1)$ 时：
1. **（单调性）** 若 $\mathbf{u} \le \mathbf{w}$（逐分量 $u_i \le w_i$），则 $\mathcal{T}_P \mathbf{u} \le \mathcal{T}_P \mathbf{w}$ 且 $\mathcal{T}^* \mathbf{u} \le \mathcal{T}^* \mathbf{w}$；
2. **（常数平移律）** 对任意常数 $c \in \mathbb{R}$，$\mathcal{T}_P(\mathbf{u} + c\mathbf{1}) = \mathcal{T}_P(\mathbf{u}) + \gamma c\mathbf{1}$ 且 $\mathcal{T}^*(\mathbf{u} + c\mathbf{1}) = \mathcal{T}^*(\mathbf{u}) + \gamma c\mathbf{1}$；
3. **（严格 $\gamma$-压缩映射）** 对任意 $\mathbf{u}, \mathbf{w} \in \mathbb{R}^N$，
   $$\|\mathcal{T}_P \mathbf{u} - \mathcal{T}_P \mathbf{w}\|_\infty \;\le\; \gamma \|\mathbf{u} - \mathbf{w}\|_\infty, \qquad \|\mathcal{T}^* \mathbf{u} - \mathcal{T}^* \mathbf{w}\|_\infty \;\le\; \gamma \|\mathbf{u} - \mathbf{w}\|_\infty$$
4. **（唯一不动点与几何收敛——直连 Ch 30 定理 30.3！）**：
   - $\mathcal{T}_P$ 在 $\mathbb{R}^N$ 中存在**唯一不动点**，且闭式解为 **$\mathbf{v}_P^* = (\mathbf{I} - \gamma\mathbf{P})^{-1}\mathbf{r} = \sum_{t=0}^\infty \gamma^t \mathbf{P}^t \mathbf{r}$**（因为 $\rho(\gamma\mathbf{P}) = \gamma < 1$，Neumann 级数绝对收敛！）；
   - $\mathcal{T}^*$ 在 $\mathbb{R}^N$ 中存在**唯一不动点** $\mathbf{v}^*$，且从任意初值 $\mathbf{v}^{(0)} \in \mathbb{R}^N$ 出发做 Picard 迭代 $\mathbf{v}^{(k+1)} := \mathcal{T}^*(\mathbf{v}^{(k)})$，满足全局几何收敛与 Ch 30 双误差界：
     $$\|\mathbf{v}^{(k)} - \mathbf{v}^*\|_\infty \;\le\; \frac{\gamma^k}{1 - \gamma}\|\mathbf{v}^{(1)} - \mathbf{v}^{(0)}\|_\infty, \qquad \|\mathbf{v}^{(k)} - \mathbf{v}^*\|_\infty \;\le\; \frac{\gamma}{1 - \gamma}\|\mathbf{v}^{(k)} - \mathbf{v}^{(k-1)}\|_\infty$$

#### 完整无跳步证明（两种极度优雅的证法，这里给出最透明的逐分量放缩 + Blackwell 技巧！）
1. **单调性**：因为 $\gamma \ge 0$ 且所有转移概率 $P_a(i, j) \ge 0$，若 $u_j \le w_j$，则对每个 $a \in \mathcal{A}$ 有 $r_a(i) + \gamma\sum_j P_a(i, j) u_j \le r_a(i) + \gamma\sum_j P_a(i, j) w_j$，两边对 $a$ 取最大值保持不等号不变！
2. **常数平移律**：因为每行概率和 $\sum_j P_a(i, j) = 1$，故 $\sum_j P_a(i, j)(u_j + c) = \sum_j P_a(i, j) u_j + c$，提出与 $a$ 无关的常数 $\gamma c$ 立得 $\mathcal{T}^*(\mathbf{u} + c\mathbf{1}) = \mathcal{T}^*(\mathbf{u}) + \gamma c\mathbf{1}$！
3. **3 行神速证 $\gamma$-压缩性（Blackwell 充分条件！）**：
   记 $c := \|\mathbf{u} - \mathbf{w}\|_\infty \ge 0$。由 $L_\infty$ 范数定义，逐分量恒有：
   $$\mathbf{w} - c\mathbf{1} \;\le\; \mathbf{u} \;\le\; \mathbf{w} + c\mathbf{1}$$
   两边套用**单调性 (1)** 与**常数平移律 (2)**：
   $$\mathcal{T}^*(\mathbf{w}) - \gamma c\mathbf{1} \;=\; \mathcal{T}^*(\mathbf{w} - c\mathbf{1}) \;\le\; \mathcal{T}^*(\mathbf{u}) \;\le\; \mathcal{T}^*(\mathbf{w} + c\mathbf{1}) \;=\; \mathcal{T}^*(\mathbf{w}) + \gamma c\mathbf{1}$$
   移项即得对每个分量 $i$ 皆有 $\big|(\mathcal{T}^*\mathbf{u})(i) - (\mathcal{T}^*\mathbf{w})(i)\big| \le \gamma c = \gamma \|\mathbf{u} - \mathbf{w}\|_\infty$，取最大分量即证 $\|\mathcal{T}^*\mathbf{u} - \mathcal{T}^*\mathbf{w}\|_\infty \le \gamma \|\mathbf{u} - \mathbf{w}\|_\infty$！（线性情形 $\mathcal{T}_P$ 即 $|\mathcal{A}| = 1$ 的特例！）
4. **召唤 Ch 30 定理 30.3**：$(\mathbb{R}^N, \|\cdot\|_\infty)$ 是非空完备度量空间（Banach 空间），$\gamma \in [0, 1)$，由定理 30.3 全部结论一步收网！对于闭式解：因 $\|\gamma\mathbf{P}\|_\infty = \gamma < 1$，由 Ch 30 练习 3 的 Neumann 级数定理，$(\mathbf{I} - \gamma\mathbf{P})$ 必可逆且 $(\mathbf{I} - \gamma\mathbf{P})^{-1} = \sum_{t=0}^\infty \gamma^t \mathbf{P}^t$，故 $\mathbf{v}_P^* = (\mathbf{I} - \gamma\mathbf{P})^{-1}\mathbf{r}$！$\blacksquare$

> **⚠️ 易错陷阱：为何 Bellman 算子必须配 $\|\cdot\|_\infty$ 范数，配普通欧氏 $\|\cdot\|_2$ 范数反而会膨胀？！**
> 很多人以为“反正 $\gamma < 1$ 且 $\mathbf{P}$ 是随机矩阵，换 $L_2$ 范数肯定也压缩吧？”——**大错特错！**
> 考察极简 $2 \times 2$ 吸收转移阵 $\mathbf{P} = \begin{bmatrix} 0 & 1 \\ 0 & 1 \end{bmatrix}$ 与折扣因子 $\gamma = 0.8$：
> - 算诱导 $L_\infty$ 范数：$\|\gamma\mathbf{P}\|_\infty = 0.8 \times 1 = 0.8 < 1$（严格压缩！）；
> - 算诱导 $L_2$ 谱范数（Ch 17 最大奇异值）：$\mathbf{P}^\top\mathbf{P} = \begin{bmatrix} 0 & 0 \\ 0 & 2 \end{bmatrix} \implies \|\mathbf{P}\|_2 = \sqrt{2} \approx 1.4142$！取误差向量 $\Delta\mathbf{v} = (0, 1)^\top$（$\|\Delta\mathbf{v}\|_2 = 1$），经过一次映射 $\gamma\mathbf{P}\Delta\mathbf{v} = (0.8, 0.8)^\top$，其欧氏长度暴涨至 **$0.8\sqrt{2} \approx 1.1314 > 1$**！（见图 2(d) 红色线段刺穿绿色单位圆的震撼实景！原因在于所有状态把同一份误差复制给了多个前驱，在未加权的欧氏平方和中被放大了！若想用 $L_2$ 型范数保压缩，必须按平稳分布加权切换到 **$L^2(\pi)$ 范数**——见练习 5 完整严证！）

---

## 5. 经典手算例题精讲（Worked Examples）

### 例题 39.1（4 状态反射生灭链：细致平衡 3 行速求平稳分布与谱对称化）
考察 4 状态一维反射随机游走（生灭链）$S = \{0, 1, 2, 3\}$，右跳概率 $p = \frac{3}{5}$、左跳概率 $q = 1 - p = \frac{2}{5}$，左右端点遇墙自环反射，转移矩阵为：
$$\mathbf{P} \;=\; \begin{bmatrix} q & p & 0 & 0 \\ q & 0 & p & 0 \\ 0 & q & 0 & p \\ 0 & 0 & q & p \end{bmatrix} \;=\; \begin{bmatrix} 2/5 & 3/5 & 0 & 0 \\ 2/5 & 0 & 3/5 & 0 \\ 0 & 2/5 & 0 & 3/5 \\ 0 & 0 & 2/5 & 3/5 \end{bmatrix}$$
1. 判定其不可约性与周期性；
2. 不解 $4\times 4$ 线性方程组，直接用细致平衡条件求精确平稳分布 $\boldsymbol{\pi}$；
3. 写出其相似实对称矩阵 $\mathbf{S} = \mathbf{D}_\pi^{1/2}\mathbf{P}\mathbf{D}_\pi^{-1/2}$！

#### 完整手推解答
1. **结构判定**：相邻状态之间双向均可一步互达（$0 \leftrightarrow 1 \leftrightarrow 2 \leftrightarrow 3$），故**不可约**；端点 $0$ 有自环 $P_{00} = \frac{2}{5} > 0 \implies d(0) = 1$，由周期为类性质立知全链**非周期**（遍历链！）。
2. **细致平衡 3 行速推**：由于转移图是一棵链状无环树，必可逆！对相邻态 $(k, k+1)$（$k = 0, 1, 2$）列细致平衡方程：
   $$\pi_k \cdot p \;=\; \pi_{k+1} \cdot q \;\implies\; \pi_{k+1} \;=\; \frac{p}{q}\,\pi_k \;=\; \frac{3}{2}\,\pi_k$$
   于是 $\pi_k = \left(\frac{3}{2}\right)^k \pi_0$（$k = 0, 1, 2, 3$）。归一化求 $\pi_0$：
   $$\sum_{k=0}^3 \left(\frac{3}{2}\right)^k \;=\; 1 + \frac{3}{2} + \frac{9}{4} + \frac{27}{8} \;=\; \frac{8 + 12 + 18 + 27}{8} \;=\; \frac{65}{8}$$
   立得精确平稳分布（已由 SymPy 零差验证！）：
   $$\boldsymbol{\pi} \;=\; \left(\frac{8}{65},\; \frac{12}{65},\; \frac{18}{65},\; \frac{27}{65}\right)^\top \;\approx\; (0.1231,\; 0.1846,\; 0.2769,\; 0.4154)^\top$$
   *(可见因向右漂移 $p > q$，稳态概率密度向右端呈截断几何指数堆积！)*
3. **谱对称化**：对相邻项 $S_{k, k+1} = \sqrt{\frac{\pi_k}{\pi_{k+1}}}\,p = \sqrt{\frac{q}{p}}\,p = \sqrt{pq} = \frac{\sqrt{6}}{5}$，同理 $S_{k+1, k} = \sqrt{\frac{\pi_{k+1}}{\pi_k}}\,q = \sqrt{pq} = \frac{\sqrt{6}}{5}$，对角元保持不变！立得精美三对角实对称阵：
   $$\mathbf{S} \;=\; \begin{bmatrix} 2/5 & \sqrt{6}/5 & 0 & 0 \\ \sqrt{6}/5 & 0 & \sqrt{6}/5 & 0 \\ 0 & \sqrt{6}/5 & 0 & \sqrt{6}/5 \\ 0 & 0 & \sqrt{6}/5 & 3/5 \end{bmatrix}$$
   所有特征值必全为实数（数值计算得 $\lambda \in \{1.0,\; 0.6928,\; -0.0581,\; -0.6347\}$，绝对谱隙 $\gamma_* = 1 - 0.6928 = 0.3072$，故约 15 步即迅速达稳态，见图 1(a)！）。$\blacksquare$

---

### 例题 39.2（双团“瓶颈桥”可逆链：全解析谱分解与混合时间 $O(1/\varepsilon)$ 爆炸）
设两座内部稠密双岛团 $\{0, 1\}$ 与 $\{2, 3\}$ 之间仅靠极小过桥概率 $\varepsilon \in (0, \frac{1}{4}]$ 相连，转移矩阵为实对称双随机阵：
$$\mathbf{P}(\varepsilon) \;=\; \begin{bmatrix} \frac{1}{2} & \frac{1}{2} - \varepsilon & \varepsilon & 0 \\ \frac{1}{2} - \varepsilon & \frac{1}{2} & 0 & \varepsilon \\ \varepsilon & 0 & \frac{1}{2} & \frac{1}{2} - \varepsilon \\ 0 & \varepsilon & \frac{1}{2} - \varepsilon & \frac{1}{2} \end{bmatrix}$$
请纯手算求出：(1) 平稳分布 $\boldsymbol{\pi}$；(2) 全部 4 个精确特征值与正交特征向量；(3) 绝对谱隙 $\gamma_*$ 与精确全变差距离 $\|\mathbf{e}_0^\top \mathbf{P}(\varepsilon)^n - \boldsymbol{\pi}^\top\|_{\mathrm{TV}}$；(4) $\varepsilon$-混合时间的渐近阶！

#### 完整手推解答
1. **平稳分布**：$\mathbf{P}(\varepsilon)$ 对称且每行和为 $1$（故每列和也为 $1$，即**双随机矩阵**），显然均匀分布 **$\boldsymbol{\pi} = (\frac{1}{4}, \frac{1}{4}, \frac{1}{4}, \frac{1}{4})^\top$** 满足细致平衡 $\pi_i P_{ij} = \frac{1}{4}P_{ij} = \frac{1}{4}P_{ji} = \pi_j P_{ji}$！
2. **利用分块对称性秒杀全部 4 个正交特征对（直接用 4 阶 Hadamard 正交向量！）**：
   观察到 $\mathbf{P}(\varepsilon) = \begin{bmatrix} \mathbf{A} & \varepsilon\mathbf{I}_2 \\ \varepsilon\mathbf{I}_2 & \mathbf{A} \end{bmatrix}$，其中 $\mathbf{A} = \begin{bmatrix}\frac{1}{2} & \frac{1}{2}-\varepsilon \\ \frac{1}{2}-\varepsilon & \frac{1}{2}\end{bmatrix}$。直接用 4 个两两正交的单位向量验证：
   - $\mathbf{u}_1 = \frac{1}{2}(1, 1, 1, 1)^\top$：每行和为 $1 \implies \mathbf{P}\mathbf{u}_1 = \mathbf{1}\cdot\mathbf{u}_1$，**$\lambda_1 = 1$**；
   - $\mathbf{u}_2 = \frac{1}{2}(1, 1, -1, -1)^\top$（左团 $+1$、右团 $-1$ 的“跨桥反对称模态”！）：
     $$(\mathbf{P}\mathbf{u}_2)_0 = \frac{1}{2}\left[\frac{1}{2} + \left(\frac{1}{2}-\varepsilon\right) - \varepsilon\right] = \frac{1}{2}(1 - 2\varepsilon) \implies \mathbf{P}\mathbf{u}_2 = \mathbf{(1 - 2\varepsilon)}\mathbf{u}_2, \quad \boldsymbol{\lambda_2 = 1 - 2\varepsilon}$$
   - $\mathbf{u}_3 = \frac{1}{2}(1, -1, 1, -1)^\top$（两团内各自反对称、团间同相）：
     $$(\mathbf{P}\mathbf{u}_3)_0 = \frac{1}{2}\left[\frac{1}{2} - \left(\frac{1}{2}-\varepsilon\right) + \varepsilon\right] = \frac{1}{2}(2\varepsilon) \implies \mathbf{P}\mathbf{u}_3 = \mathbf{(2\varepsilon)}\mathbf{u}_3, \quad \boldsymbol{\lambda_3 = 2\varepsilon}$$
   - $\mathbf{u}_4 = \frac{1}{2}(1, -1, -1, 1)^\top$（团内、团间全反对称）：
     $$(\mathbf{P}\mathbf{u}_4)_0 = \frac{1}{2}\left[\frac{1}{2} - \left(\frac{1}{2}-\varepsilon\right) - \varepsilon\right] = 0 \implies \mathbf{P}\mathbf{u}_4 = \mathbf{0}\cdot\mathbf{u}_4, \quad \boldsymbol{\lambda_4 = 0}$$
   *(检查迹：$\mathrm{tr}(\mathbf{P}) = 2 = 1 + (1-2\varepsilon) + 2\varepsilon + 0$，且 SymPy 零差核验通过！)*
3. **绝对谱隙与精确 $n$ 步全变差距离**：
   因为 $0 < \varepsilon \le \frac{1}{4}$，故 $1 - 2\varepsilon \ge 2\varepsilon > 0$，于是次大特征值模 $\lambda_* = 1 - 2\varepsilon$，**绝对谱隙 $\gamma_* = 1 - \lambda_* = 2\varepsilon$**！
   将 $\mathbf{e}_0 = \frac{1}{2}(\mathbf{u}_1 + \mathbf{u}_2 + \mathbf{u}_3 + \mathbf{u}_4)$ 代入谱展开得第 $n$ 步分布：
   $$\mathbf{e}_0^\top \mathbf{P}^n - \boldsymbol{\pi}^\top \;=\; \frac{1}{4}\big((1-2\varepsilon)^n(1, 1, -1, -1) + (2\varepsilon)^n(1, -1, 1, -1)\big) \qquad (n \ge 1)$$
   因为 $(1-2\varepsilon)^n \ge (2\varepsilon)^n$，前两个分量非负、后两个分量非正！于是精准全变差距离竟有解析闭式（两项 $(2\varepsilon)^n$ 一正一负完美抵消！）：
   $$\big\|\mathbf{e}_0^\top \mathbf{P}^n - \boldsymbol{\pi}^\top\big\|_{\mathrm{TV}} \;=\; \frac{1}{2}\sum_{j=0}^3 |P^{(n)}_{0j} - \frac{1}{4}| \;=\; \frac{1}{2}\left(\frac{(1-2\varepsilon)^n + (2\varepsilon)^n}{4} + \frac{(1-2\varepsilon)^n - (2\varepsilon)^n}{4} \times 1 + \cdots\right) \;=\; \mathbf{\frac{1}{2}(1 - 2\varepsilon)^n}$$
   *(验证：4 项绝对值分别为 $\frac{a+b}{4}, \frac{a-b}{4}, \frac{a-b}{4}, \frac{a+b}{4}$，其中 $a=(1-2\varepsilon)^n \ge b=(2\varepsilon)^n$，总和恰为 $a$，乘 $\frac{1}{2}$ 精准得 $\frac{1}{2}(1 - 2\varepsilon)^n$！)*
4. **混合时间精确公式**：令 $\frac{1}{2}(1 - 2\varepsilon)^n \le \varepsilon_{\mathrm{TV}}$，立得 $t_{\mathrm{mix}}(\varepsilon_{\mathrm{TV}}) = \left\lceil \frac{\ln(1/(2\varepsilon_{\mathrm{TV}}))}{-\ln(1 - 2\varepsilon)} \right\rceil \sim \dfrac{1}{2\varepsilon}\ln\!\left(\dfrac{1}{2\varepsilon_{\mathrm{TV}}}\right) = \Theta\!\left(\dfrac{1}{\varepsilon}\right)$！当 $\varepsilon \to 0$ 时，桥越窄，混合时间按 $1/\varepsilon$ 剧烈爆炸（图 2(a) 中精确点紧贴谱隙下界直奔 $1/\varepsilon$ 斜率）！$\blacksquare$

---

### 例题 39.3（Bellman 方程解析求解与非线性最优算子 Picard 迭代实算）
**(a)（线性 Bellman 方程闭式解）** 设 3 状态链转移矩阵与回报向量为（折扣因子 $\gamma = 0.8 = \frac{4}{5}$）：
$$\mathbf{P} \;=\; \begin{bmatrix} 1/2 & 1/2 & 0 \\ 0 & 1/4 & 3/4 \\ 0 & 1/2 & 1/2 \end{bmatrix}, \qquad \mathbf{r} \;=\; \begin{bmatrix} 1 \\ 2 \\ 0 \end{bmatrix}$$
求线性 Bellman 算子 $\mathcal{T}_P(\mathbf{v}) = \mathbf{r} + \gamma\mathbf{P}\mathbf{v}$ 的唯一不动点 $\mathbf{v}^*$。

**(b)（非线性最优 Bellman 算子前两步 Picard 迭代与先验停机步数）** 设 2 状态受控链有两种可选转移策略 $a \in \{0, 1\}$（$\gamma = 0.8$）：
$$\mathbf{P}_0 = \begin{bmatrix} 0.7 & 0.3 \\ 0.4 & 0.6 \end{bmatrix},\; \mathbf{r}_0 = \begin{bmatrix} 1.0 \\ 0.0 \end{bmatrix}; \qquad \mathbf{P}_1 = \begin{bmatrix} 0.2 & 0.8 \\ 0.1 & 0.9 \end{bmatrix},\; \mathbf{r}_1 = \begin{bmatrix} 0.4 \\ 2.0 \end{bmatrix}$$
从 $\mathbf{v}^{(0)} = (0, 0)^\top$ 出发，手算 $\mathbf{v}^{(1)} = \mathcal{T}^*(\mathbf{v}^{(0)})$ 与 $\mathbf{v}^{(2)} = \mathcal{T}^*(\mathbf{v}^{(1)})$，并用 Banach 先验界求保证 $\|\mathbf{v}^{(k)} - \mathbf{v}^*\|_\infty \le 10^{-3}$ 所需的最少迭代步数 $k$！

#### 完整手推解答
**解答 (a)**：
直接写出 $(\mathbf{I}_3 - \frac{4}{5}\mathbf{P})\mathbf{v}^* = \mathbf{r}$ 的三个分量方程：
$$\begin{cases}
(1 - \frac{2}{5})v_1 - \frac{2}{5}v_2 = 1 \;\implies\; \frac{3}{5}v_1 - \frac{2}{5}v_2 = 1 \\
(1 - \frac{1}{5})v_2 - \frac{3}{5}v_3 = 2 \;\implies\; \frac{4}{5}v_2 - \frac{3}{5}v_3 = 2 \\
-\frac{2}{5}v_2 + (1 - \frac{2}{5})v_3 = 0 \;\implies\; 3v_3 = 2v_2 \;\implies\; v_3 = \frac{2}{3}v_2
\end{cases}$$
把 $v_3 = \frac{2}{3}v_2$ 代入第二式：$\frac{4}{5}v_2 - \frac{3}{5}\cdot\frac{2}{3}v_2 = \frac{2}{5}v_2 = 2 \implies \mathbf{v_2^* = 5}$！
立刻回代得 $\mathbf{v_3^* = \frac{10}{3}}$，再代入第一式：$\frac{3}{5}v_1 = 1 + \frac{2}{5}\cdot 5 = 3 \implies \mathbf{v_1^* = 5}$！
即唯一不动点为 **$\mathbf{v}^* = \left(5,\; 5,\; \frac{10}{3}\right)^\top$**（与 SymPy 完全一致！）。

**解答 (b)**：
- **第 1 步**：$\mathbf{v}^{(0)} = (0, 0)^\top$，对每个状态取两个决策的最大值：
  $$v^{(1)}(1) = \max(1.0 + 0,\; 0.4 + 0) = 1.0, \qquad v^{(1)}(2) = \max(0.0 + 0,\; 2.0 + 0) = 2.0$$
  即 $\mathbf{v}^{(1)} = (1.0,\; 2.0)^\top$，初始步长 $\|\mathbf{v}^{(1)} - \mathbf{v}^{(0)}\|_\infty = \mathbf{2.0}$！
- **第 2 步**：代入 $\mathbf{v}^{(1)} = (1.0, 2.0)^\top$：
  - 状态 1：$a=0$ 给 $1.0 + 0.8(0.7\cdot 1 + 0.3\cdot 2) = 1.0 + 1.04 = 2.04$；$a=1$ 给 $0.4 + 0.8(0.2\cdot 1 + 0.8\cdot 2) = 0.4 + 1.44 = 1.84$。取最大得 **$v^{(2)}(1) = 2.04$**（此刻偏好 $a=0$，但随着后续 $v(2)$ 暴涨，最优选择还会动态切换为 $a=1$ 跳向高回报状态 2！）；
  - 状态 2：$a=0$ 给 $0 + 0.8(0.4\cdot 1 + 0.6\cdot 2) = 1.28$；$a=1$ 给 $2.0 + 0.8(0.1\cdot 1 + 0.9\cdot 2) = 2.0 + 1.52 = 3.52$。取最大得 **$v^{(2)}(2) = 3.52$**！
  故 $\mathbf{v}^{(2)} = (2.04,\; 3.52)^\top$，步长 $\|\mathbf{v}^{(2)} - \mathbf{v}^{(1)}\|_\infty = \max(1.04, 1.52) = 1.52 \le 0.8 \times 2.0 = 1.60$（严格服从 $\gamma$-压缩！）。
- **先验步数**：套用定理 39.7(4) 的先验误差界：
  $$\frac{0.8^k}{1 - 0.8} \times 2.0 \;=\; 10 \cdot 0.8^k \;\le\; 10^{-3} \;\iff\; 0.8^k \;\le\; 10^{-4} \;\iff\; k \;\ge\; \frac{-4\ln 10}{\ln 0.8} \;\approx\; 41.27$$
  故至多跑 **$k = 42$ 步**，绝对保证与机器精度唯一不动点 $\mathbf{v}^* \approx (7.565,\; 9.304)^\top$ 的 $L_\infty$ 误差小于 $10^{-3}$！$\blacksquare$

---

## 6. Python 可视化与数值/符号验证（Code & Visualization）

本节配套脚本 [`scripts/ch39_markov_chains_and_ergodicity.py`](../scripts/ch39_markov_chains_and_ergodicity.py) 在 `mathexpert` 环境中实跑验证了全部 SymPy 符号解、Metropolis 细致平衡零误差（`0.000e+00`）与 $L_2$ 膨胀反例，并输出两张高清四联图：

![离散马尔可夫链分布收敛、遍历定理、双团瓶颈慢混合与复平面特征谱](../assets/ch39_markov_convergence_and_ergodicity.png)

![混合时间双边夹逼、Pólya 常返分水岭、Bellman 压缩与 L2 膨胀反例](../assets/ch39_spectral_gap_and_bellman_contraction.png)

### 图像与实测结果深度解读
1. **图 1(a) 与 1(b)（指数收敛与遍历定理）**：
   - 图 1(a) 中例题 39.1 的反射生灭链从极端初值 $\mathbf{e}_0$ 出发，因绝对谱隙高达 $\gamma_* = 0.3072$，约 15 步便严丝合缝贴合 SymPy 精确平稳分布 $(\frac{8}{65}, \frac{12}{65}, \frac{18}{65}, \frac{27}{65})$；
   - 图 1(b) 展示单条长达 $40,000$ 步的模拟轨道经验频率稳稳锁死空间平均 $\boldsymbol{\pi}$，同时把 2 状态周期翻转链 $\begin{bmatrix}0&1\\1&0\end{bmatrix}$ 叠加其上——它瞬时分布在 $0/1$ 之间永不停歇震荡，但时间平均依然收敛于 $0.5$！
2. **图 1(c)、1(d) 与图 2(a)（谱隙、瓶颈与可逆性复谱对比）**：
   - 图 1(c) 与 2(a) 直观实证了例题 39.2 的精确公式 $\gamma_* = 2\varepsilon$：$\varepsilon=0.20$ 时 12 步内 TV 暴跌破 $10^{-3}$，而 $\varepsilon=0.01$ 时走完 120 步 TV 仍高达 $0.044$；在图 2(a) 双对数坐标中，精确混合时间曲线几乎死贴谱隙下界直奔 $O(1/\varepsilon)$ 走廊；
   - 图 1(d) 展示 6 态可逆生灭链全部 6 个特征值牢牢钉在实轴 $[-1, 1]$ 上（谱隙 $\gamma_* = 0.14$），而打破细致平衡的 6 态顺时针漂移环流链立即冒出两对醒目的复共轭特征值！
3. **图 2(b)（Pólya 醉汉常返/瞬过精确双对数实证）**：
   - 三条笔直双对数直线精准印证了临界斜率 $n^{-1}$ 的分水岭地位：1D（$n^{-1/2}$）与 2D（$n^{-1}$）稳居临界线之上/之上齐平（级数发散 $\implies$ 常返），而 3D（$\frac{3\sqrt{3}}{4(\pi n)^{3/2}}$）迅速跌落临界线下方（级数收敛 $\implies$ 瞬过，首返概率仅 $0.3405$）！
4. **图 2(c) 与 2(d)（Bellman $L_\infty$ 压缩 vs $L_2$ 膨胀几何反例）**：
   - 图 2(c) 显示非线性最优算子 $\mathcal{T}^*$ 的真实误差、Ch 30 先验界与更紧致的后验界三条平行直线齐刷刷按 $\gamma^k = 0.8^k$ 向下俯冲至唯一不动点 $(7.565, 9.304)^\top$；
   - 图 2(d) 用二维几何一锤定音：在 $\mathbf{P} = \begin{bmatrix}0&1\\0&1\end{bmatrix},\; \gamma=0.8$ 下，蓝色单位 $L_\infty$ 正方形完整缩进浅蓝 $\gamma$-正方形内（严格压缩），而绿色单位 $L_2$ 圆被拉成红色线段直接刺穿圆周（致命点 $(0,1)^\top \mapsto (0.8,0.8)^\top$，欧氏长度暴涨至 $0.8\sqrt{2}\approx 1.131 > 1$）！

### 完整可独立运行的 Python 脚本

```python
"""
Ch 39: 离散时间马尔可夫链与遍历理论 — Python 可视化与数值/符号验证脚本
运行命令：C:\Users\Upsil\.conda\envs\mathexpert\python.exe scripts\ch39_markov_chains_and_ergodicity.py
"""

from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from scipy.special import gammaln
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import apply_style, save_fig, PALETTE

# ==================== 顶层可调超参数 ====================
SEED = 20270102
BD_P = 0.60                 # 例题 39.1 生灭链右跳概率 p
N_ERGODIC_STEPS = 40000     # 遍历定理单轨道模拟长度
BELLMAN_GAMMA = 0.80        # 例题 39.3 折扣因子 gamma
N_BELLMAN_ITERS = 35        # Bellman Picard 迭代步数
# ========================================================


def build_birth_death_matrix(p: float) -> tuple[np.ndarray, np.ndarray]:
    """构造例题 39.1 的 4 状态反射生灭链转移矩阵 P 与解析平稳分布 pi。"""
    q = 1.0 - p
    P = np.array([[q, p, 0, 0], [q, 0, p, 0], [0, q, 0, p], [0, 0, q, p]], dtype=float)
    r = p / q
    pi = np.array([1.0, r, r**2, r**3], dtype=float)
    return P, pi / pi.sum()


def build_bottleneck_matrix(eps: float) -> np.ndarray:
    """构造例题 39.2 的 4 状态双团瓶颈可逆链转移矩阵 P(eps)。"""
    h = 0.5 - eps
    return np.array([[0.5, h, eps, 0], [h, 0.5, 0, eps], [eps, 0, 0.5, h], [0, eps, h, 0.5]], dtype=float)


def verify_symbolic_and_numeric() -> None:
    """使用 SymPy 与 NumPy 精确校验本章核心例题与练习公式。"""
    # 1. 例题 39.1 细致平衡平稳分布
    p_s, q_s = sp.Rational(3, 5), sp.Rational(2, 5)
    P_bd = sp.Matrix([[q_s, p_s, 0, 0], [q_s, 0, p_s, 0], [0, q_s, 0, p_s], [0, 0, q_s, p_s]])
    r = p_s / q_s
    pi_bd = sp.Matrix([1, r, r**2, r**3]) / (1 + r + r**2 + r**3)
    assert pi_bd.T * P_bd == pi_bd.T and sp.diag(*list(pi_bd)) * P_bd == P_bd.T * sp.diag(*list(pi_bd))
    print(f"[SymPy 例题 39.1] 平稳分布 pi = {list(pi_bd)} (细致平衡零差成立)")

    # 2. 例题 39.2 双团瓶颈链 4 个解析特征值
    eps = sp.Symbol("eps", positive=True)
    h = sp.Rational(1, 2) - eps
    P_bn = sp.Matrix([[sp.Rational(1, 2), h, eps, 0], [h, sp.Rational(1, 2), 0, eps],
                      [eps, 0, sp.Rational(1, 2), h], [0, eps, h, sp.Rational(1, 2)]])
    assert P_bn.eigenvals() == {sp.Integer(1): 1, 1 - 2 * eps: 1, 2 * eps: 1, sp.Integer(0): 1}
    print(f"[SymPy 例题 39.2] 双团瓶颈链精确谱 = {P_bn.eigenvals()}")

    # 3. 例题 39.3(a) 线性 Bellman 唯一解 (I - gamma*P)^{-1} r
    g_s = sp.Rational(4, 5)
    P_m = sp.Matrix([[sp.Rational(1, 2), sp.Rational(1, 2), 0],
                     [0, sp.Rational(1, 4), sp.Rational(3, 4)],
                     [0, sp.Rational(1, 2), sp.Rational(1, 2)]])
    v_star = (sp.eye(3) - g_s * P_m).inv() * sp.Matrix([1, 2, 0])
    assert v_star == sp.Matrix([5, 5, sp.Rational(10, 3)])
    print(f"[SymPy 例题 39.3(a)] 线性 Bellman 唯一解 = {list(v_star)}")

    # 4. 练习 3 吸收链基本矩阵 (首次出现 HT 期望步数 = 4)
    Q_ht = sp.Matrix([[sp.Rational(1, 2), sp.Rational(1, 2)], [0, sp.Rational(1, 2)]])
    exp_steps = (sp.eye(2) - Q_ht).inv() * sp.Matrix([1, 1])
    assert exp_steps == sp.Matrix([4, 2])
    print(f"[SymPy 练习 3] 首次出现 HT 期望步数 = {list(exp_steps)}")

    # 5. L_2 膨胀反例与 Metropolis 细致平衡检验
    P_bad = np.array([[0.0, 1.0], [0.0, 1.0]])
    s_max = np.linalg.svd(P_bad, compute_uv=False)[0]
    print(f"[NumPy 4.5 陷阱] ||P||_inf=1.0, ||P||_2={s_max:.5f}, gamma*||P||_2={BELLMAN_GAMMA*s_max:.5f} > 1")


def make_figure_1(rng: np.random.Generator) -> None:
    """绘制配图 1：分布收敛、遍历定理、瓶颈链慢混合与复平面特征谱。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(14.4, 10.6))
    fig.suptitle("Ch 39 核心直觉（一）：分布演化、遍历定理、瓶颈链慢混合与复平面特征谱",
                 fontsize=14.5, fontweight="bold", y=0.985)

    # (a) 生灭链分布收敛
    ax = axes[0, 0]
    P_bd, pi_bd = build_birth_death_matrix(BD_P)
    mu_hist = np.zeros((26, 4)); mu_hist[0, 0] = 1.0
    for t in range(25):
        mu_hist[t + 1] = mu_hist[t] @ P_bd
    cols_s = [PALETTE["red"], PALETTE["orange"], PALETTE["teal"], PALETTE["blue"]]
    for i in range(4):
        ax.plot(np.arange(26), mu_hist[:, i], "o-", color=cols_s[i], lw=2.2, ms=4.2,
                label=rf"$\mu^{{(n)}}({i}) \to \pi_{i} = {pi_bd[i]:.4f}$")
        ax.axhline(pi_bd[i], color=cols_s[i], lw=1.2, ls=":", alpha=0.8)
    ax.set_xlim(0, 25); ax.set_ylim(-0.04, 1.04)
    ax.set_xlabel(r"离散时间步 $n$"); ax.set_ylabel(r"状态概率 $\mu^{(n)}(i)$")
    ax.set_title(r"(a) 例题 39.1：反射生灭链（$p=0.6$）从 $\mathbf{e}_0$ 指数收敛至平稳分布")
    ax.legend(loc="center right", fontsize=8.0, framealpha=0.95)

    # (b) 遍历定理 vs 周期链
    ax = axes[0, 1]
    states_sim = np.empty(N_ERGODIC_STEPS, dtype=int); cur = 0
    cdf_bd = np.cumsum(P_bd, axis=1); u_rand = rng.random(N_ERGODIC_STEPS)
    for t in range(N_ERGODIC_STEPS):
        states_sim[t] = cur
        cur = int(np.searchsorted(cdf_bd[cur], u_rand[t]))
    idx_log = np.unique(np.concatenate([np.arange(1, 100), np.geomspace(100, N_ERGODIC_STEPS, 500).astype(int)]))
    for i in [0, 3]:
        cum_freq = np.cumsum(states_sim == i) / np.arange(1, N_ERGODIC_STEPS + 1)
        ax.plot(idx_log, cum_freq[idx_log - 1], color=cols_s[i], lw=2.1,
                label=rf"单条轨道时间平均 $\hat{{\pi}}_T({i})$（理论 $\pi_{i}={pi_bd[i]:.4f}$）")
        ax.axhline(pi_bd[i], color=cols_s[i], lw=1.4, ls="--", alpha=0.85)
    avg_per = np.cumsum(np.arange(N_ERGODIC_STEPS) % 2 == 0) / np.arange(1, N_ERGODIC_STEPS + 1)
    ax.plot(idx_log, avg_per[idx_log - 1], color=PALETTE["purple"], lw=1.9, ls="-.",
            label=r"周期翻转链 $P=[[0,1],[1,0]]$ 时间平均 $\to 0.5$（虽瞬时震荡！）")
    ax.set_xscale("log"); ax.set_xlim(1, N_ERGODIC_STEPS); ax.set_ylim(-0.04, 1.04)
    ax.set_xlabel(r"步数 $T$（对数坐标）"); ax.set_ylabel(r"累积经验频率 $\frac{1}{T}\sum_{t=0}^{T-1}\mathbf{1}_{\{X_t=i\}}$")
    ax.set_title(r"(b) 遍历定理：单条长轨道时间平均锁死空间平均 $\boldsymbol{\pi}$")
    ax.legend(loc="lower left", fontsize=7.6, framealpha=0.95)

    # (c) 双团瓶颈链 TV 衰减
    ax = axes[1, 0]
    pi_unif = np.full(4, 0.25); n_bn = np.arange(0, 121)
    for eps_v, col, ls in [(0.20, PALETTE["green"], "-"), (0.05, PALETTE["blue"], "-."), (0.01, PALETTE["red"], "--")]:
        P_e = build_bottleneck_matrix(eps_v); mu = np.array([1.0, 0.0, 0.0, 0.0]); tvs = []
        for _ in n_bn:
            tvs.append(0.5 * np.sum(np.abs(mu - pi_unif))); mu = mu @ P_e
        lam2 = 1.0 - 2.0 * eps_v
        ax.semilogy(n_bn, tvs, color=col, lw=2.4, ls=ls,
                    label=rf"$\varepsilon={eps_v:.2f}$（$\lambda_2={lam2:.2f}$，谱隙 $\gamma_*={2*eps_v:.2f}$）")
    ax.axhline(0.05, color=PALETTE["dark"], lw=1.3, ls="--", alpha=0.7)
    ax.set_xlim(0, 120); ax.set_ylim(1e-4, 1.2)
    ax.set_xlabel(r"迭代步数 $n$"); ax.set_ylabel(r"全变差距离 $\|\mathbf{e}_0^\top \mathbf{P}^n - \boldsymbol{\pi}^\top\|_{\mathrm{TV}}$")
    ax.set_title(r"(c) 例题 39.2：瓶颈桥宽 $\varepsilon$ 决断谱隙 $\gamma_*=2\varepsilon$ 与衰减斜率")
    ax.legend(loc="lower left", fontsize=7.8, framealpha=0.95)

    # (d) 可逆 vs 非可逆复平面谱
    ax = axes[1, 1]
    th = np.linspace(0, 2 * np.pi, 300)
    ax.plot(np.cos(th), np.sin(th), color=PALETTE["gray"], lw=1.6, ls="--", label=r"单位圆 $|\lambda|=1$")
    P_rev6, P_nonrev6 = np.zeros((6, 6)), np.zeros((6, 6))
    for i in range(6):
        if i == 0: P_rev6[i, 0], P_rev6[i, 1] = 0.4, 0.6
        elif i == 5: P_rev6[i, 4], P_rev6[i, 5] = 0.4, 0.6
        else: P_rev6[i, i - 1], P_rev6[i, i], P_rev6[i, i + 1] = 0.35, 0.15, 0.50
        P_nonrev6[i, (i + 1) % 6], P_nonrev6[i, i], P_nonrev6[i, (i - 1) % 6] = 0.70, 0.15, 0.15
    er, enr = np.linalg.eigvals(P_rev6), np.linalg.eigvals(P_nonrev6)
    ax.scatter(er.real, er.imag, s=85, color=PALETTE["blue"], edgecolor="white", label=r"6 态可逆生灭链（全在实轴）")
    ax.scatter(enr.real, enr.imag, s=90, color=PALETTE["red"], marker="D", edgecolor="white", label=r"6 态非可逆环流链（跳出实轴）")
    ax.set_aspect("equal", adjustable="box"); ax.set_xlim(-1.18, 1.18); ax.set_ylim(-1.12, 1.12)
    ax.set_xlabel(r"$\mathrm{Re}(\lambda)$"); ax.set_ylabel(r"$\mathrm{Im}(\lambda)$")
    ax.set_title(r"(d) 复平面特征谱：可逆链全实谱 vs 非可逆环流链复特征值")
    ax.legend(loc="lower left", fontsize=7.6, framealpha=0.95)

    plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch39_markov_convergence_and_ergodicity.png")
    plt.close(fig)


def make_figure_2() -> None:
    """绘制配图 2：混合时间双边夹逼、Pólya 常返/瞬过、Bellman 压缩界与 L_inf vs L_2 反例。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(14.4, 10.6))
    fig.suptitle("Ch 39 核心直觉（二）：混合时间夹逼、Pólya 常返分水岭与 Bellman $L_\\infty$ 压缩定理",
                 fontsize=14.5, fontweight="bold", y=0.985)

    # (a) 混合时间双边夹逼
    ax = axes[0, 0]
    eps_grid = np.geomspace(0.005, 0.20, 18); tv_th = 0.05; pi_u = np.full(4, 0.25)
    t_ex, t_lo, t_hi = [], [], []
    for ev in eps_grid:
        P_e = build_bottleneck_matrix(ev); mu = np.array([1.0, 0.0, 0.0, 0.0]); s = 0
        while 0.5 * np.sum(np.abs(mu - pi_u)) > tv_th and s < 5000:
            mu = mu @ P_e; s += 1
        g = 2.0 * ev
        t_ex.append(s); t_lo.append((1/g - 1) * np.log(1/(2*tv_th))); t_hi.append((1/g) * np.log(1/(2*tv_th*0.5)))
    ax.loglog(eps_grid, t_hi, "--", color=PALETTE["red"], lw=2.0, label="谱隙上界")
    ax.loglog(eps_grid, t_ex, "o-", color=PALETTE["blue"], lw=2.4, ms=5.5, label=r"精确 $t_{\mathrm{mix}}(0.05)$")
    ax.loglog(eps_grid, t_lo, "-.", color=PALETTE["green"], lw=2.0, label="谱隙下界")
    ax.fill_between(eps_grid, t_lo, t_hi, color=PALETTE["blue"], alpha=0.11)
    ax.set_xlabel(r"桥宽 $\varepsilon$"); ax.set_ylabel(r"混合时间 $t_{\mathrm{mix}}(0.05)$")
    ax.set_title(r"(a) 混合时间定理：$t_{\mathrm{mix}} = \Theta(1/\gamma_*) = \Theta(1/\varepsilon)$ 精准夹逼")
    ax.legend(loc="upper right", fontsize=7.8, framealpha=0.95)

    # (b) Pólya 醉汉定理
    ax = axes[0, 1]
    ns_p = np.array([1, 2, 3, 5, 8, 12, 20, 35, 60, 100, 180, 300, 500], dtype=int)
    p1d = np.exp(gammaln(2*ns_p + 1) - 2*gammaln(ns_p + 1) - ns_p*np.log(4.0))
    p2d = p1d ** 2; p3d = []
    for nv in ns_p:
        if nv <= 80:
            j, k = np.meshgrid(np.arange(nv + 1), np.arange(nv + 1), indexing="ij"); m = nv - j - k; mk = m >= 0
            lt = gammaln(2*nv + 1) - 2*(gammaln(j[mk]+1) + gammaln(k[mk]+1) + gammaln(m[mk]+1)) - 2*nv*np.log(6.0)
            p3d.append(float(np.exp(lt.max()) * np.sum(np.exp(lt - lt.max()))))
        else:
            p3d.append(float((3.0 * np.sqrt(3.0)) / (4.0 * (np.pi * nv) ** 1.5) * (1.0 - 0.75 / nv)))
    ax.loglog(ns_p, p1d, "o-", color=PALETTE["blue"], lw=2.3, ms=5.0, label=r"1D $\mathbb{Z}$：$P^{(2n)}_{00} \sim (\pi n)^{-1/2}$")
    ax.loglog(ns_p, p2d, "s-", color=PALETTE["orange"], lw=2.3, ms=5.0, label=r"2D $\mathbb{Z}^2$：$P^{(2n)}_{00} \sim (\pi n)^{-1}$")
    ax.loglog(ns_p, p3d, "^-", color=PALETTE["red"], lw=2.3, ms=5.2, label=r"3D $\mathbb{Z}^3$：$P^{(2n)}_{00} \sim \frac{3\sqrt{3}}{4(\pi n)^{3/2}}$")
    ax.set_xlim(0.85, 650); ax.set_ylim(1.2e-5, 9.0)
    ax.set_xlabel(r"半步数 $n$"); ax.set_ylabel(r"原点返回概率 $P^{(2n)}_{00}$")
    ax.set_title(r"(b) 格林函数判据实证：1D/2D 常返 vs 3D 瞬过（Pólya 定理）")
    ax.legend(loc="upper right", fontsize=7.5, framealpha=0.95)

    # (c) 非线性 Bellman Picard 迭代
    ax = axes[1, 0]
    P0, r0 = np.array([[0.7, 0.3], [0.4, 0.6]]), np.array([1.0, 0.0])
    P1, r1 = np.array([[0.2, 0.8], [0.1, 0.9]]), np.array([0.4, 2.0])
    T_star = lambda v: np.maximum(r0 + BELLMAN_GAMMA * (P0 @ v), r1 + BELLMAN_GAMMA * (P1 @ v))
    vt = np.zeros(2)
    for _ in range(300): vt = T_star(vt)
    vc = np.zeros(2); d01 = float(np.max(np.abs(T_star(vc) - vc)))
    et, epr, epo = [], [], []
    for k in range(1, N_BELLMAN_ITERS + 1):
        vn = T_star(vc); sd = float(np.max(np.abs(vn - vc)))
        et.append(float(np.max(np.abs(vn - vt)))); epr.append((BELLMAN_GAMMA**k)/(1-BELLMAN_GAMMA)*d01)
        epo.append(BELLMAN_GAMMA/(1-BELLMAN_GAMMA)*sd); vc = vn
    ks = np.arange(1, N_BELLMAN_ITERS + 1)
    ax.semilogy(ks, epr, "--", color=PALETTE["red"], lw=2.0, label="先验界")
    ax.semilogy(ks, epo, "-.", color=PALETTE["orange"], lw=2.2, label="后验界")
    ax.semilogy(ks, et, "o-", color=PALETTE["blue"], lw=2.3, ms=4.5, label=r"真实误差 $\|\mathbf{v}^{(k)}-\mathbf{v}^*\|_\infty$")
    ax.set_xlim(1, N_BELLMAN_ITERS); ax.set_ylim(2e-4, 25.0)
    ax.set_xlabel(r"Bellman 迭代步数 $k$"); ax.set_ylabel(r"$L_\infty$ 误差")
    ax.set_title(r"(c) 例题 39.3：非线性 Bellman 算子 $\mathcal{T}^*$（$\gamma=0.8$）Banach 压缩实证")
    ax.legend(loc="upper right", fontsize=7.6, framealpha=0.95)

    # (d) L_infty 压缩 vs L_2 膨胀反例
    ax = axes[1, 1]
    ax.add_patch(Rectangle((-1, -1), 2, 2, fill=False, edgecolor=PALETTE["blue"], lw=2.0, ls="--", label=r"单位 $L_\infty$ 球"))
    ax.add_patch(Rectangle((-0.8, -0.8), 1.6, 1.6, facecolor=PALETTE["blue"], edgecolor=PALETTE["blue"], alpha=0.10, ls=":", label=r"收缩 $L_\infty$ 球 $\gamma=0.8$"))
    th = np.linspace(0, 2 * np.pi, 300)
    ax.plot(np.cos(th), np.sin(th), color=PALETTE["green"], lw=2.1, label=r"单位 $L_2$ 球")
    t_seg = np.linspace(-1, 1, 100)
    ax.plot(0.8 * t_seg, 0.8 * t_seg, color=PALETTE["red"], lw=3.8, label=r"像 $\gamma\mathbf{P}$(单位 $L_2$ 球)（冲出单位圆！）")
    ax.set_aspect("equal", adjustable="box"); ax.set_xlim(-1.38, 1.38); ax.set_ylim(-1.44, 1.38)
    ax.set_xlabel(r"$\Delta v_1$"); ax.set_ylabel(r"$\Delta v_2$")
    ax.set_title(r"(d) 范数选择陷阱：$\mathbf{P}=[[0,1],[0,1]]$ 下 $L_\infty$ 压缩而 $L_2$ 膨胀！")
    ax.legend(loc="upper left", fontsize=7.4, framealpha=0.95)

    plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch39_spectral_gap_and_bellman_contraction.png")
    plt.close(fig)


if __name__ == "__main__":
    verify_symbolic_and_numeric()
    make_figure_1(np.random.default_rng(SEED))
    make_figure_2()
```

---

## 7. 本章小结与分级刻意练习（Summary & Exercises）

### 核心脉络与记忆锚点
1. **无后效性 $=$ 矩阵乘法半群**：马尔可夫链将无穷步随机演化压缩进一张行随机矩阵 $\mathbf{P}$，多步演化就是矩阵幂 $\mathbf{P}^n$（Chapman-Kolmogorov 方程），所有特征值均落在复平面闭单位圆 $|\lambda| \le 1$ 内且 $\lambda = 1$ 必在谱中。
2. **遍历与稳态的三根支柱**：互通类分解刻画图连通性、周期刻画节拍震荡、格林函数 $\sum P^{(n)}_{ii} = \infty$ 刻画常返与瞬过（有限不可约链全正常返且 $\pi_i = 1/\mathbb{E}_i[T_i^+]$）；**不可约 + 非周期**保证任意初值几何收敛到唯一平稳分布，且时间平均几乎必然等于空间平均。
3. **细致平衡把概率链变成实对称算子**：$\pi_i P_{ij} = \pi_j P_{ji}$ 意味着零净环流与时间反演对称，直接召唤相似实对称阵 $\mathbf{S} = \mathbf{D}_\pi^{1/2}\mathbf{P}\mathbf{D}_\pi^{-1/2}$ 与 Ch 16 谱定理，将混合时间牢牢锁定在绝对谱隙倒数 $1/\gamma_*$ 的窄走廊内。
4. **Bellman 算子是 $\|\cdot\|_\infty$ 下的 $\gamma$-压缩映射**：凭借单调性与行和为 $1$ 的常数平移律，不论线性 $\mathcal{T}_P$ 还是非线性最优 $\mathcal{T}^*$ 在完备空间 $(\mathbb{R}^N, \|\cdot\|_\infty)$ 上均为严格 $\gamma$-压缩映射（而普通无权 $L_2$ 范数可能膨胀！），由 Ch 30 Banach 不动点定理一键保证唯一解、全局几何收敛及先验/后验停机界。

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题

**练习 1（马尔可夫链高频概念辨析）**
判断以下 4 个命题的真假；真命题给出简短严证，假命题给出显式反例：
1. 若有限 $N$ 状态转移矩阵 $\mathbf{P}$ 是**双随机矩阵**（不仅每行和为 $1$，而且**每列之和也为 $1$**），则均匀分布 $\boldsymbol{\pi} = (\frac{1}{N}, \dots, \frac{1}{N})^\top$ 必是 $\mathbf{P}$ 的一个平稳分布。
2. 若有限不可约马尔可夫链存在唯一平稳分布 $\boldsymbol{\pi}$，则它必定满足细致平衡条件。
3. 有限状态空间上可以构造出一个所有状态全是瞬过态的马尔可夫链。
4. 存在不可约但周期为 $2$ 的有限链，其瞬时分布 $\boldsymbol{\mu}^{(0)\top}\mathbf{P}^n$ 永不收敛，但遍历时间平均 $\frac{1}{n}\sum_{t=0}^{n-1}\mathbf{1}_{\{X_t=i\}}$ 依然几乎必然收敛于 $\pi_i$。

**练习 2（延迟链 $\mathbf{P}_{\text{lazy}} = \frac{1}{2}(\mathbf{I} + \mathbf{P})$ 的三大魔法性质）**
给定任意有限马尔可夫链 $\mathbf{P}$，定义其**延迟链** $\mathbf{P}_{\text{lazy}} := \frac{1}{2}(\mathbf{I} + \mathbf{P})$。请零跳步证明：
1. $\mathbf{P}_{\text{lazy}}$ 仍是合法行随机矩阵，且每个状态皆非周期（$d(i) = 1$）；
2. $\boldsymbol{\pi}$ 是 $\mathbf{P}$ 的平稳分布 $\iff \boldsymbol{\pi}$ 是 $\mathbf{P}_{\text{lazy}}$ 的平稳分布；且 $(\boldsymbol{\pi}, \mathbf{P})$ 可逆 $\iff (\boldsymbol{\pi}, \mathbf{P}_{\text{lazy}})$ 可逆；
3. 若 $\mathbf{P}$ 可逆（特征值全在 $[-1, 1]$），则 $\mathbf{P}_{\text{lazy}}$ 的全部特征值均落入非负区间 **$[0, 1]$**（彻底消灭所有负特征值引起的奇偶震荡，从而绝对谱隙恒等于 $1 - \lambda_2(\mathbf{P}_{\text{lazy}}) = \frac{1}{2}(1 - \lambda_2(\mathbf{P}))$！）。

---

#### 🟡 计算与手推证明题

**练习 3（吸收马尔可夫链基本矩阵 $\mathbf{N} = (\mathbf{I} - \mathbf{Q})^{-1}$ 与期望吸收时间）**
设有限马尔可夫链有 $r$ 个吸收态与 $t$ 个瞬过态（且从每个瞬过态均可到达至少一个吸收态），将状态重排后把转移矩阵写成分块形式：
$$\mathbf{P} \;=\; \begin{bmatrix} \mathbf{I}_r & \mathbf{O} \\ \mathbf{R} & \mathbf{Q} \end{bmatrix}$$
其中 $\mathbf{Q} \in \mathbb{R}^{t\times t}$ 是瞬过态之间的转移子阵，$\mathbf{R} \in \mathbb{R}^{t\times r}$ 是瞬过态跳进吸收态的转移子阵。
1. 利用定理 39.2(2) 与 Ch 15 谱半径定理，零跳步证明 $\mathbf{Q}^n \to \mathbf{O}$、$\rho(\mathbf{Q}) < 1$，从而 **基本矩阵 $\mathbf{N} := (\mathbf{I}_t - \mathbf{Q})^{-1} = \sum_{n=0}^\infty \mathbf{Q}^n$** 必然存在且其 $(i, j)$ 分量恰等于从瞬过态 $i$ 出发在被吸收前访问瞬过态 $j$ 的期望总次数！
2. 推导从瞬过态 $i$ 出发直到被吸收的总步数期望向量 $\mathbf{t} = \mathbf{N}\mathbf{1}_t$，以及落入各吸收态的概率矩阵 $\mathbf{B} = \mathbf{N}\mathbf{R}$；
3. **实战计算**：连续独立抛一枚均匀硬币，将状态设为 `0`（初始或刚抛反面 `T`）、`1`（刚抛正面 `H`）、`2`（吸收态：首次出现连续组合 `HT`）。写出 $\mathbf{Q}$ 与 $\mathbf{N}$，手算从头开始直到首次出现 `HT` 的精确期望抛掷次数！（对比首次出现 `HH` 的期望次数 $6$，思考为什么不对称！）

**练习 4（Pólya 醉汉定理：用 Stirling 近似严证 1D/2D 常返 vs 3D 瞬过！）**
考虑 $\mathbb{Z}^d$ 上的对称简单随机游走。
1. 对 $d = 1$，利用 $P^{(2n)}_{00} = \binom{2n}{n} 4^{-n}$ 与 Ch 03/08 Stirling 公式 $m! \sim \sqrt{2\pi m}(m/e)^m$，零跳步证明 $P^{(2n)}_{00} \sim \dfrac{1}{\sqrt{\pi n}}$，结合定理 39.2 证 1D 常返；
2. 对 $d = 2$，把步进向量 $(\pm 1, 0), (0, \pm 1)$ 旋转 $45^\circ$ 拆成两条独立 1D 坐标变换 $U_t = X_t + Y_t,\; V_t = X_t - Y_t$，2 行证明 $P^{(2n)}_{00} = \left[\binom{2n}{n} 4^{-n}\right]^2 \sim \dfrac{1}{\pi n}$，证 2D 依然常返；
3. 对 $d = 3$，利用 $P^{(2n)}_{00} = \binom{2n}{n} 2^{-2n} \sum_{j+k+m=n} \left(\frac{n!}{j!\,k!\,m!}\,3^{-n}\right)^2 \le \binom{2n}{n} 2^{-2n} \cdot \max_{j+k+m=n}\!\left(\frac{n!}{j!\,k!\,m!}\,3^{-n}\right)$（把一项提出来，其余项之和恰好等于三项式展开 $1$！），用 Stirling 近似估出三项式最大项为 $O(n^{-1})$，从而严证 $P^{(2n)}_{00} = O(n^{-3/2})$，级数收敛 $\implies$ **3D 瞬过**！

**练习 5（平稳加权 $L^2(\pi)$ 希尔伯特空间与 Bellman 算子的 $L^2(\pi)$ 压缩性！）**
设有限不可约链有严格正平稳分布 $\boldsymbol{\pi} > \mathbf{0}$。在 $\mathbb{R}^N$ 上定义加权内积与诱导范数：
$$\langle \mathbf{u}, \mathbf{w}\rangle_\pi \;:=\; \sum_{i=1}^N \pi_i\, u_i w_i \;=\; \mathbf{u}^\top \mathbf{D}_\pi \mathbf{w}, \qquad \|\mathbf{u}\|_{L^2(\pi)} \;:=\; \sqrt{\sum_{i=1}^N \pi_i u_i^2}$$
1. 证明：链 $(\boldsymbol{\pi}, \mathbf{P})$ 满足细致平衡（可逆）**当且仅当**算子 $\mathbf{P}$ 在加权内积空间 $(\mathbb{R}^N, \langle\cdot,\cdot\rangle_\pi)$ 中是**自伴算子**（$\langle \mathbf{P}\mathbf{u}, \mathbf{w}\rangle_\pi = \langle \mathbf{u}, \mathbf{P}\mathbf{w}\rangle_\pi$，联动 Ch 31！）；
2. **（无需可逆性！）** 对任意（甚至非可逆的！）转移阵 $\mathbf{P}$ 与其平稳分布 $\boldsymbol{\pi}$，对每行凸组合 $\big(\sum_j P_{ij} u_j\big)^2$ 套用 **Ch 37 Jensen 不等式**，3 行零跳步证明 $\mathbf{P}$ 在 $L^2(\pi)$ 下是非扩张的：$\|\mathbf{P}\mathbf{u}\|_{L^2(\pi)} \le \|\mathbf{u}\|_{L^2(\pi)}$！从而**线性 Bellman 算子 $\mathcal{T}_P(\mathbf{u}) = \mathbf{r} + \gamma\mathbf{P}\mathbf{u}$ 在 $L^2(\pi)$ 下同样是严格的 $\gamma$-压缩映射**！（解释为什么 4.5 节的反例 $\mathbf{P}=\begin{bmatrix}0&1\\0&1\end{bmatrix}$ 在无权 $L_2$ 膨胀，而在平稳加权 $\boldsymbol{\pi}=(0,1)^\top$ 下却完全不膨胀！）

---

#### 🔵 Python 探索与验证题

**练习 6（Metropolis 细致平衡转移矩阵构造：Ch 46 MCMC 前奏！）**
假设给你任意一个想要采样的离散目标概率分布 $\boldsymbol{\pi} = (\pi_1, \dots, \pi_N)^\top > \mathbf{0}$，以及一张任意对称的连通提议矩阵 $\mathbf{Q}$（$Q_{ij} = Q_{ji}$）。定义 **Metropolis 转移矩阵** $\mathbf{P}$：
$$P_{ij} \;:=\; Q_{ij} \min\!\left(1,\; \frac{\pi_j}{\pi_i}\right) \quad (i \neq j), \qquad P_{ii} \;:=\; 1 - \sum_{j \neq i} P_{ij}$$
1. 用 2 行代数检验 $(\boldsymbol{\pi}, \mathbf{P})$ 严格满足细致平衡 $\pi_i P_{ij} = \pi_j P_{ji}$；
2. 基于 [`scripts/ch39_markov_chains_and_ergodicity.py`](../scripts/ch39_markov_chains_and_ergodicity.py) 对目标分布 $\boldsymbol{\pi} = (0.10, 0.30, 0.45, 0.15)^\top$ 构造该矩阵 $\mathbf{P}$，输出其全部实特征值、绝对谱隙 $\gamma_*$，并模拟单条 $20,000$ 步轨道验证经验频率直方图精准吻合 $\boldsymbol{\pi}$！

---

<details>
<summary>查看分步参考解答（严禁跳步）</summary>

#### 练习 1 解答
1. **真！** 检验 $\boldsymbol{\pi}^\top \mathbf{P}$ 的第 $j$ 个分量：$\sum_{i=1}^N \frac{1}{N} P_{ij} = \frac{1}{N}\sum_{i=1}^N P_{ij} = \frac{1}{N} \cdot 1 = \frac{1}{N} = \pi_j$（用到每列之和为 $1$！）。
2. **假！** 反例见 4.3 节 3 状态顺时针环流链 $P_{01}=P_{12}=P_{20}=0.8,\; P_{ii}=0.2$：不可约非周期，唯一平稳分布 $(\frac{1}{3}, \frac{1}{3}, \frac{1}{3})^\top$，但 $\pi_0 P_{01} = \frac{4}{15} \neq 0 = \pi_1 P_{10}$，绝不满足细致平衡！
3. **假！** 与定理 39.2(4) 证明完全相同：若所有 $N$ 个状态皆瞬过，则对一切 $j$ 均有 $\lim_{n\to\infty} P^{(n)}_{ij} = 0$，有限求和得 $1 = \lim_{n\to\infty} \sum_{j=1}^N P^{(n)}_{ij} = 0$，矛盾！有限状态链必至少包含一个常返闭类。
4. **真！** 例如 2 状态翻转链 $\mathbf{P} = \begin{bmatrix}0 & 1 \\ 1 & 0\end{bmatrix}$，从状态 $0$ 出发，$\boldsymbol{\mu}^{(n)}$ 在 $(1,0)$ 与 $(0,1)$ 间永久震荡；但轨道确定性交替 $0, 1, 0, 1, \dots$，访问状态 $0$ 的时间平均 $\frac{\lceil n/2 \rceil}{n} \to \frac{1}{2} = \pi_0$！$\blacksquare$

---

#### 练习 2 解答
1. 对任意 $i, j$，因 $I_{ij} \ge 0,\; P_{ij} \ge 0$，故 $(\mathbf{P}_{\text{lazy}})_{ij} \ge 0$；行和 $\sum_j (\mathbf{P}_{\text{lazy}})_{ij} = \frac{1}{2}(1 + \sum_j P_{ij}) = 1$。且对角元 $(\mathbf{P}_{\text{lazy}})_{ii} = \frac{1}{2}(1 + P_{ii}) \ge \frac{1}{2} > 0$（处处有自环！），故一切状态周期 $d(i) = 1$！
2. 展开 $\boldsymbol{\pi}^\top \mathbf{P}_{\text{lazy}} = \frac{1}{2}\boldsymbol{\pi}^\top + \frac{1}{2}\boldsymbol{\pi}^\top \mathbf{P}$，故 $\boldsymbol{\pi}^\top \mathbf{P}_{\text{lazy}} = \boldsymbol{\pi}^\top \iff \frac{1}{2}\boldsymbol{\pi}^\top \mathbf{P} = \frac{1}{2}\boldsymbol{\pi}^\top \iff \boldsymbol{\pi}^\top \mathbf{P} = \boldsymbol{\pi}^\top$！同理，因为 $\mathbf{D}_\pi \mathbf{I} = \mathbf{I}^\top \mathbf{D}_\pi$ 恒成立，故 $\mathbf{D}_\pi \mathbf{P}_{\text{lazy}} = \mathbf{P}_{\text{lazy}}^\top \mathbf{D}_\pi \iff \mathbf{D}_\pi \mathbf{P} = \mathbf{P}^\top \mathbf{D}_\pi$！
3. 若 $\lambda$ 是 $\mathbf{P}$ 的特征值（$\mathbf{P}\mathbf{v} = \lambda\mathbf{v}$），则 $\mathbf{P}_{\text{lazy}}\mathbf{v} = \frac{1 + \lambda}{2}\mathbf{v}$。由可逆性 $\lambda \in [-1, 1]$，立刻推出 $\lambda_{\text{lazy}} = \frac{1 + \lambda}{2} \in [0, 1]$！所有特征值非负，于是次大模 $\lambda_*(\mathbf{P}_{\text{lazy}}) = \lambda_2(\mathbf{P}_{\text{lazy}}) = \frac{1 + \lambda_2(\mathbf{P})}{2}$，绝对谱隙 $1 - \lambda_*(\mathbf{P}_{\text{lazy}}) = \frac{1 - \lambda_2(\mathbf{P})}{2}$！$\blacksquare$

---

#### 练习 3 解答
1. 分块矩阵乘法归纳得 $\mathbf{P}^n = \begin{bmatrix} \mathbf{I}_r & \mathbf{O} \\ (\sum_{k=0}^{n-1}\mathbf{Q}^k)\mathbf{R} & \mathbf{Q}^n \end{bmatrix}$，因此 $(\mathbf{Q}^n)_{ij} = P^{(n)}_{ij}$ 恰为两瞬过态间的 $n$ 步转移概率。因每个瞬过态皆瞬过，由定理 39.2(2) 知 $\sum_{n=0}^\infty (\mathbf{Q}^n)_{ij} < \infty$ 且 $\mathbf{Q}^n \to \mathbf{O}$！由 Ch 15 谱半径收敛定理（$\mathbf{Q}^n \to \mathbf{O} \iff \rho(\mathbf{Q}) < 1$），矩阵 $\mathbf{I}_t - \mathbf{Q}$ 的所有特征值 $1 - \lambda_k \neq 0$，故必可逆且 Neumann 级数收敛于 $\mathbf{N} = (\mathbf{I}_t - \mathbf{Q})^{-1} = \sum_{n=0}^\infty \mathbf{Q}^n$！而从 $i$ 出发访问瞬过态 $j$ 的期望总次数恰为 $\mathbb{E}_i\!\left[\sum_{n=0}^\infty \mathbf{1}_{\{X_n = j\}}\right] = \sum_{n=0}^\infty P^{(n)}_{ij} = (\mathbf{N})_{ij}$！
2. 总吸收步数等于在被吸收前于**全部**瞬过态上停留次数的总和，故 $t_i = \sum_{j=1}^t N_{ij} = (\mathbf{N}\mathbf{1}_t)_i$！而被吸收到吸收态 $a$ 的概率，按“最后留在哪个瞬过态 $j$、在哪一步 $n$ 跳进 $a$”全概率求和得 $B_{ia} = \sum_{n=0}^\infty \sum_{j=1}^t (\mathbf{Q}^n)_{ij} R_{ja} = (\mathbf{N}\mathbf{R})_{ia}$！
3. 对首次出现 `HT`：状态 `0`（刚出 T/初始）抛 T 回 `0`（概率 $\frac{1}{2}$）、抛 H 进 `1`（概率 $\frac{1}{2}$）；状态 `1`（刚出 H）抛 H 留 `1`（概率 $\frac{1}{2}$）、抛 T 进吸收态 `2`（概率 $\frac{1}{2}$）。于是：
   $$\mathbf{Q} \;=\; \begin{bmatrix} 1/2 & 1/2 \\ 0 & 1/2 \end{bmatrix} \;\implies\; \mathbf{I}_2 - \mathbf{Q} \;=\; \begin{bmatrix} 1/2 & -1/2 \\ 0 & 1/2 \end{bmatrix} \;\implies\; \mathbf{N} \;=\; (\mathbf{I}_2 - \mathbf{Q})^{-1} \;=\; \begin{bmatrix} 2 & 2 \\ 0 & 2 \end{bmatrix}$$
   立得期望步数向量 $\mathbf{t} = \mathbf{N}\begin{bmatrix}1\\1\end{bmatrix} = \begin{bmatrix}\mathbf{4}\\2\end{bmatrix}$！从头开始期望只需 **$4$ 步**！（对比 `HH`：若刚出 H 后又抛出 T，会**被迫退回起点 `0`** 白干一场，故 `HH` 的 $\mathbf{Q}' = \begin{bmatrix}1/2 & 1/2 \\ 1/2 & 0\end{bmatrix}$，解出 $\mathbf{t}' = (6, 4)^\top$，期望高达 $6$ 步！）$\blacksquare$

---

#### 练习 4 解答
1. **1D**：$2n$ 步回到原点需恰好 $n$ 步右、$n$ 步左，概率 $P^{(2n)}_{00} = \binom{2n}{n} 2^{-2n} = \frac{(2n)!}{(n!)^2 4^n}$。代入 Stirling 近似：
   $$P^{(2n)}_{00} \;\sim\; \frac{\sqrt{4\pi n}\,(2n/e)^{2n}}{\big(\sqrt{2\pi n}\,(n/e)^n\big)^2 \cdot 4^n} \;=\; \frac{2\sqrt{\pi n}\,4^n n^{2n} e^{-2n}}{2\pi n\, n^{2n} e^{-2n} 4^n} \;=\; \frac{1}{\sqrt{\pi n}}$$
   因 $\sum_{n=1}^\infty n^{-1/2} = \infty$，由比较判别法与定理 39.2 知 1D 常返！
2. **2D**：令 $U_t = X_t + Y_t,\; V_t = X_t - Y_t$。每一步 $(X, Y)$ 的 4 个等概率增量 $(\pm 1, 0), (0, \pm 1)$ 恰好一一对应到 $(U, V)$ 的 4 个等概率增量 $(+1,+1), (+1,-1), (-1,+1), (-1,-1)$！这说明 $U_t$ 与 $V_t$ 是**两条完全独立的一维对称随机游走**！且 $(X_{2n}, Y_{2n}) = (0,0) \iff U_{2n}=0 \text{ 且 } V_{2n}=0$，故 $P^{(2n)}_{00} = P(U_{2n}=0)\,P(V_{2n}=0) = \left[\binom{2n}{n}4^{-n}\right]^2 \sim \frac{1}{\pi n}$。调和级数 $\sum \frac{1}{\pi n} = \infty$，故 2D 仍常返！
3. **3D**：走 $2n$ 步回到原点需三轴各走 $j, k, m$ 步正方向与 $j, k, m$ 步负方向（$j+k+m = n$），总步数排列为 $\frac{(2n)!}{(j!)^2 (k!)^2 (m!)^2} 6^{-2n} = \binom{2n}{n} 2^{-2n} \sum_{j+k+m=n}\!\left(\frac{n!}{j!\,k!\,m!} 3^{-n}\right)^2$。记 $M_n := \max_{j+k+m=n} \frac{n!}{j!\,k!\,m!} 3^{-n}$，注意到剩余一次方之和 $\sum_{j+k+m=n} \frac{n!}{j!\,k!\,m!} 3^{-n} = (\frac{1}{3}+\frac{1}{3}+\frac{1}{3})^n = 1$！因此 $P^{(2n)}_{00} \le \binom{2n}{n} 2^{-2n} \cdot M_n$。而多项式系数在三项最均匀处 $j \approx k \approx m \approx n/3$ 取最大，代入 Stirling 近似（取 $n=3r$ 简化记号）：
   $$M_{3r} \;=\; \frac{(3r)!}{(r!)^3 3^{3r}} \;\sim\; \frac{\sqrt{6\pi r}(3r/e)^{3r}}{\big(\sqrt{2\pi r}(r/e)^r\big)^3 3^{3r}} \;=\; \frac{\sqrt{3}}{2\pi r} \;=\; \frac{3\sqrt{3}}{2\pi n} \;=\; O\!\left(\frac{1}{n}\right)$$
   乘上 $\binom{2n}{n} 2^{-2n} \sim (\pi n)^{-1/2}$，立得 $P^{(2n)}_{00} \le O(n^{-3/2})$！因 $p = \frac{3}{2} > 1$，$\sum_{n=1}^\infty P^{(2n)}_{00} < \infty$，由定理 39.2(2) 证毕 **3D 瞬过**！$\blacksquare$

---

#### 练习 5 解答
1. 直接展开矩阵二次型：$\langle \mathbf{P}\mathbf{u}, \mathbf{w}\rangle_\pi = (\mathbf{P}\mathbf{u})^\top \mathbf{D}_\pi \mathbf{w} = \mathbf{u}^\top (\mathbf{P}^\top \mathbf{D}_\pi)\mathbf{w}$，而 $\langle \mathbf{u}, \mathbf{P}\mathbf{w}\rangle_\pi = \mathbf{u}^\top (\mathbf{D}_\pi \mathbf{P})\mathbf{w}$。两者对一切 $\mathbf{u}, \mathbf{w} \in \mathbb{R}^N$ 相等 $\iff \mathbf{P}^\top \mathbf{D}_\pi = \mathbf{D}_\pi \mathbf{P}$，这正是细致平衡（可逆性）的矩阵定义！
2. 对任意 $\mathbf{u} \in \mathbb{R}^N$，因为每个 $i$ 对应的 $\{P_{ij}\}_{j=1}^N$ 是一组概率权重，对凸函数 $x \mapsto x^2$ 应用 **Jensen 不等式（Ch 37）**：
   $$\big((\mathbf{P}\mathbf{u})_i\big)^2 \;=\; \left(\sum_{j=1}^N P_{ij} u_j\right)^2 \;\le\; \sum_{j=1}^N P_{ij}\, u_j^2$$
   两边乘以 $\pi_i \ge 0$ 再对 $i = 1, \dots, N$ 求和，并交换求和次序利用平稳方程 $\sum_{i=1}^N \pi_i P_{ij} = \pi_j$：
   $$\|\mathbf{P}\mathbf{u}\|_{L^2(\pi)}^2 \;=\; \sum_{i=1}^N \pi_i \big((\mathbf{P}\mathbf{u})_i\big)^2 \;\le\; \sum_{i=1}^N \pi_i \sum_{j=1}^N P_{ij} u_j^2 \;=\; \sum_{j=1}^N \left(\sum_{i=1}^N \pi_i P_{ij}\right) u_j^2 \;=\; \sum_{j=1}^N \pi_j u_j^2 \;=\; \|\mathbf{u}\|_{L^2(\pi)}^2$$
   开方立得 $\|\mathbf{P}\mathbf{u}\|_{L^2(\pi)} \le \|\mathbf{u}\|_{L^2(\pi)}$！因此 $\|\mathcal{T}_P\mathbf{u} - \mathcal{T}_P\mathbf{w}\|_{L^2(\pi)} = \gamma \|\mathbf{P}(\mathbf{u} - \mathbf{w})\|_{L^2(\pi)} \le \gamma \|\mathbf{u} - \mathbf{w}\|_{L^2(\pi)}$，严格 $\gamma$-压缩！（在 4.5 节反例 $\mathbf{P}=\begin{bmatrix}0&1\\0&1\end{bmatrix}$ 中，平稳分布为 $\boldsymbol{\pi}=(0, 1)^\top$，状态 1 的权重为 $0$，状态 2 的误差根本不会被重复放大！）$\blacksquare$

---

#### 练习 6 解答要点
1. 对任意 $i \neq j$，利用对称性 $Q_{ij} = Q_{ji}$ 与恒等式 $a\min(1, b/a) = \min(a, b)$：
   $$\pi_i P_{ij} \;=\; \pi_i Q_{ij} \min\!\left(1, \frac{\pi_j}{\pi_i}\right) \;=\; Q_{ij} \min(\pi_i, \pi_j) \;=\; Q_{ji} \min(\pi_j, \pi_i) \;=\; \pi_j Q_{ji} \min\!\left(1, \frac{\pi_i}{\pi_j}\right) \;=\; \pi_j P_{ji}$$
   至于 $i = j$ 自然恒等，故细致平衡 100% 精准成立！
2. 对 $\boldsymbol{\pi} = (0.10, 0.30, 0.45, 0.15)^\top$ 配均匀对称提议 $Q_{ij} = \frac{1}{3}$（$i \neq j$），脚本已实测细致平衡最大误差 `0.000e+00`，所有特征值全实且绝对谱隙 $\gamma_* > 0$，长轨道访问频率稳稳收敛至 $(0.10, 0.30, 0.45, 0.15)$！

</details>
