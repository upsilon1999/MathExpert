# 第 38 章：随机变量收敛模式与极限定理

> **第 8 卷收官之作**：如果说 Ch 33–36 搭建了现代概率论的静态舞台（测度空间、分布律、特征函数与指数族），Ch 37 锻造了有限样本的“非渐近护盾”（集中不等式），那么本章就是让整个概率论大厦**在 $n \to \infty$ 的时间长河中真正运转起来的核心引擎**。从今天起，你在任何概率、统计与分析论文中看到 $\xrightarrow{\text{a.s.}}$、$\xrightarrow{P}$、$\xrightarrow{d}$、Borel-Cantelli、大数定律、中心极限定理、Berry-Esseen、Slutsky 与 Delta 方法时，都将一眼看穿它们的精确边界与内在灵魂。

---

## 1. 章节导读与知识坐标

### 前置依赖
- **Ch 02（实数完备性与 $\limsup/\liminf$）**：集合上极限与数列上下极限；
- **Ch 05（数列与级数）**：级数收敛、交错与几何级数、自然常数 $e = \lim(1 + z/n)^n$；
- **Ch 06 & Ch 07（连续性与泰勒展开）**：连续性、一致连续性、Carathéodory 导数刻画与带 Peano 余项泰勒定理；
- **Ch 20（多元微分学）**：雅可比矩阵 $\mathbf{J}_{\mathbf{g}}$ 与多元一阶泰勒展开；
- **Ch 33（测度与概率公理）**：测度上下连续性、MCT/Fatou/DCT 三大收敛定理、第一 Borel-Cantelli 引理；
- **Ch 34（分布与 CDF）**：累积分布函数（CDF）的右连左极（càdlàg）性质；
- **Ch 35（特征函数）**：特征函数 $\varphi_X(t) = \mathbb{E}[e^{itX}]$ 的泰勒展开、Lévy 反演与唯一性定理、多维 Cramér-Wold 装置；
- **Ch 37（概率不等式）**：Markov、Chebyshev、Jensen 不等式。

### 本章核心问题
1. **为何随机变量的“收敛”会分裂出四种截然不同的版本？** 普通实数列 $a_n \to a$ 只有一种含义；但随机变量是一列定义在样本空间 $\Omega$ 上的函数 $X_n(\omega)$。我们究竟是在要求“每条样本轨迹最终稳定（a.s.）”、“偏差能量平均归零（$L^p$）”、“单次抽检出轨率趋零（$P$）”，还是仅仅要求“宏观直方图形状趋同（$d$）”？这四种收敛之间有哪些不可逾越的鸿沟？
2. **为什么样本均值必然锁死真实期望（大数定律），而放大 $\sqrt{n}$ 倍的涨落又必然坍缩成同一座正态钟形山峰（中心极限定理）？** 弱大数（WLLN）与强大数（SLLN）差在哪里？能否用特征函数零漏洞、不乱取复对数地把中心极限定理（CLT）彻底证透？
3. **如何把已知的极限安全地传递到新构造的随机量上？** 当我们对收敛序列做非线性变换、拼装比值，或用样本标准差 $S_n$ 顶替未知的真实标准差 $\sigma$ 时，连续映射定理、Slutsky 定理与一阶/二阶/多维 Delta 方法分别提供了怎样的精准护栏？

### 本章知识清单
- 四大收敛模式（$\xrightarrow{\text{a.s.}},\; \xrightarrow{L^p},\; \xrightarrow{P},\; \xrightarrow{d}$）的严格定义、Portmanteau 等价刻画与完整蕴含图；
- 全部蕴含箭头的零跳步证明（含常数极限逆袭通道、Riesz 子列抽取定理）与五大不可逆反例（打字机序列、窄高尖峰、对称取负等）；
- 第一与第二 Borel-Cantelli 引理（含缺独立性反例）与 a.s. 收敛的级数判据；
- 弱大数定律（Chebyshev 两两不相关版 & Khinchin 特征函数版）与强大数定律（四阶矩完整证明 & Kolmogorov 充要定理之必要性证明）；
- Lévy 连续性定理（含质量逃逸反例）、**经典中心极限定理（CLT）完整无跳步特征函数证明**、多维 CLT（Cramér-Wold）、Lindeberg-Feller/Lyapunov 推广与 **Berry-Esseen 收敛速率定理**；
- 连续映射定理（CMT）、**Slutsky 定理**（含非定常极限失效反例）与**一阶、二阶及多维 Delta 方法**。

---

## 2. 从已知出发（平滑过渡）

在 Ch 05 中，判断一列确定性实数 $\{a_n\}$ 是否收敛到 $a$ 非常简单：只要对任意精度管道 $\varepsilon > 0$，存在时刻 $N$，使得 $n \ge N$ 之后所有项统统落进 $|a_n - a| < \varepsilon$ 即可。

然而到了 Ch 30（函数空间）与 Ch 33（概率论），我们面对的不再是单个实数，而是一列定义在概率空间 $(\Omega, \mathcal{F}, P)$ 上的随机变量（可测函数）$\{X_n(\omega)\}_{n=1}^\infty$。回想 Ch 30 中函数序列的收敛就曾分裂出“逐点收敛”、“一致收敛”和“$L^p$ 范数收敛”：
- 如果我们把每个样本点 $\omega \in \Omega$ 看作“一条平行宇宙的完整演化轨道”，要求几乎每条轨道自己都满足普通数列极限 $X_n(\omega) \to X(\omega)$，就得到**几乎必然收敛（a.s.）**；
- 如果我们只关心误差 $p$ 次方在所有平行宇宙里的“平均能量” $\mathbb{E}[|X_n - X|^p] \to 0$，就得到 **$L^p$ 收敛**；
- 如果我们只关心在第 $n$ 步随机抽查一个平行宇宙，它“此刻偏离超过 $\varepsilon$ 的比例” $P(|X_n - X| > \varepsilon) \to 0$，就得到**依概率收敛（$P$）**；
- 甚至更极端：如果我们连 $X_n$ 和 $X$ 是否活在同一个概率空间都不管，只把它们各自的直方图（累积分布函数 $F_{X_n}$ 和 $F_X$）叠在一起看形状是否重合，就得到**依分布收敛（$d$）**！

这四种视角每降低一个档次，丢掉的约束就多一层，适用范围也就广一层——**弱大数定律（WLLN）**说的是依概率收敛，**强大数定律（SLLN）**升级为几乎必然收敛，而**中心极限定理（CLT）**谈的只能是依分布收敛（因为标准化和 $Z_n$ 每一步都在不停震荡，轨道本身根本不会停下来，但它的宏观钟形分布却稳如磐石！）。

---

## 3. 核心直觉与几何图像（Intuition First）

在进入严格证明之前，先把四种收敛模式的几何图像和彼此之间的“单行道”牢牢刻在脑海里：

### 3.1 四种收敛的一句话大白话本质
1. **几乎必然收敛（Almost Sure Convergence，记作 $X_n \xrightarrow{\text{a.s.}} X$）**：
   - **本质**：对概率为 $1$ 的“几乎所有样本轨道 $\omega$”，数列 $X_n(\omega)$ 自己都稳稳收敛到 $X(\omega)$——只要 $n$ 足够大，这条轨道**进了 $\varepsilon$-管道就永远不再出来**（但不同轨道 $\omega$ 进管道的时刻 $N(\omega)$ 可以各不相同）。
2. **$L^p$ 收敛（Convergence in $L^p$ / $p$-th Mean，记作 $X_n \xrightarrow{L^p} X$，$p \ge 1$）**：
   - **本质**：误差的 $p$ 次方期望 $\mathbb{E}[|X_n - X|^p] \to 0$（当 $p=2$ 时称为**均方收敛**）。它极其痛恨“极小概率却振幅爆炸的极端黑天鹅”：哪怕出轨概率只有 $1/n$，只要出轨一次振幅高达 $n$，平方能量期望 $\frac{1}{n} \cdot n^2 = n \to \infty$ 也会立刻引爆 $L^2$ 收敛！
3. **依概率收敛（Convergence in Probability，记作 $X_n \xrightarrow{P} X$）**：
   - **本质**：对任意容忍误差 $\varepsilon > 0$，在第 $n$ 步横截面拍一张快照，“此刻出轨的样本比例” $P(|X_n - X| > \varepsilon) \to 0$。它**不管出轨振幅有多大**，也**不管单条轨道将来还会不会反复轮流溜出去捣乱**！
   - **震撼几何图像——打字机序列（Typewriter Sequence）**：想象区间 $[0, 1]$ 上有一块高度为 $1$ 的红色脉冲方块，先盖住整个 $[0,1]$，接着宽度缩半为 $\frac{1}{2}$ 从左扫到右（$[0, \frac{1}{2}], [\frac{1}{2}, 1]$），接着宽度缩为 $\frac{1}{4}$ 从左扫到右 4 格，再缩为 $\frac{1}{8}$ 扫 8 格……在第 $n$ 步，红方块的面积（即出轨概率 $P(X_n \neq 0)$，同时也是 $L^p$ 能量 $\mathbb{E}[|X_n|^p]$！）越来越窄趋于 $0$，所以**它既依概率收敛于 $0$，又在一切 $L^p$ 下收敛于 $0$**；可是你死盯区间里**任何一个固定点 $\omega_0 \in [0, 1]$**，打字机每一层扫描都必定会从 $\omega_0$ 头顶碾过去一次，于是 $X_n(\omega_0)$ 永远在 $0$ 和 $1$ 之间无穷次反复横跳——**竟没有哪怕一个点收敛！**
4. **依分布收敛（Convergence in Distribution / Weak Convergence，记作 $X_n \xrightarrow{d} X$）**：
   - **本质**：只看宏观概率分布律的形状（CDF 曲线在连续点处重合），完全无视 $X_n$ 与 $X$ 的逐点关系。举个极简例子：掷一枚均匀硬币 $X \in \{-1, +1\}$，令 $X_n \equiv -X$（始终跟 $X$ 唱反调！）。因为 $-X$ 和 $X$ 的概率分布一模一样，所以 $X_n \xrightarrow{d} X$ 毫无压力地成立；但它们的差 $|X_n - X| \equiv 2$ 永远不会靠近 $0$，依概率收敛连门都没有！

### 3.2 四种收敛的完整单行道地图

```mermaid
flowchart TD
    AS["几乎必然收敛 (a.s.)<br/>P(lim X_n = X) = 1"]
    LP["L^p 收敛 (p >= 1)<br/>E[|X_n - X|^p] -> 0"]
    LQ["L^q 收敛 (q > p >= 1)<br/>E[|X_n - X|^q] -> 0"]
    PR["依概率收敛 (P)<br/>P(|X_n - X| > eps) -> 0"]
    DI["依分布收敛 (d)<br/>F_{X_n}(x) -> F_X(x), x in C(F_X)"]

    LQ -->|"总是成立 (Jensen / Hölder)"| LP
    LP -->|"总是成立 (Markov)"| PR
    AS -->|"总是成立 (测度连续性)"| PR
    PR -->|"总是成立 (双边夹逼)"| DI

    DI -.->|"逆袭通道 1：当极限 X = c 为常数时等价"| PR
    PR -.->|"逆袭通道 2：必存在子列 X_{n_k} -> X (Riesz)"| AS
    PR -.->|"有界护盾：|X_n| <= M (或一致可积)"| LP
```

> **💡 记忆铁律**：
> - **几乎必然（a.s.）与 $L^p$ 彼此互不蕴含**！窄高尖峰 $n\mathbf{1}_{[0,1/n]}$ 满足 a.s. 却炸毁 $L^p$；打字机序列满足 $L^p$ 却处处不收敛；
> - **依概率（$P$）是中枢枢纽**：上面两条强收敛都汇流到它，它自己又流向最弱的依分布（$d$）；
> - **两条黄金逆袭通道**：依分布收敛到**常数 $c$** 自动升级为依概率收敛；依概率收敛虽不能推全序列 a.s.，但一定能抽出一条**几乎必然收敛的加速子列**！

---

## 4. 严谨定义、核心定理与无跳步推导（Rigorous Core）

设所有随机变量 $X, X_1, X_2, \dots$（除依分布收敛外）均定义在同一个概率空间 $(\Omega, \mathcal{F}, P)$ 上，默认取值于 $\mathbb{R}$（对 $\mathbb{R}^d$ 向量只需把 $|X_n - X|$ 替换为欧氏范数 $\|\mathbf{X}_n - \mathbf{X}\|_2$，一切定义与定理完全平行成立）。

### 4.1 四大收敛模式的严格定义与等价刻画

#### 定义 38.1（几乎必然收敛，Almost Sure Convergence）
称随机变量序列 $\{X_n\}$ **几乎必然收敛**于 $X$，记作 $X_n \xrightarrow{\text{a.s.}} X$（或 $X_n \to X\ \text{a.s.}$），若
$$P\!\left(\left\{\omega \in \Omega : \lim_{n \to \infty} X_n(\omega) = X(\omega)\right\}\right) \;=\; 1$$

**关键等价刻画（连接 $\limsup$ 与 Borel-Cantelli 的桥梁）**：
回想 Ch 01 与 Ch 33 的事件上极限记号：对事件列 $\{A_n\}$，
$$\limsup_{n\to\infty} A_n \;=\; \{A_n\ \text{i.o.}\} \;:=\; \bigcap_{m=1}^\infty \bigcup_{n=m}^\infty A_n$$
表示“$\omega$ 落入无穷多个 $A_n$ 中”（i.o. 即 infinitely often）。下面我们零跳步证明：
$$X_n \xrightarrow{\text{a.s.}} X \;\iff\; \forall \varepsilon > 0,\quad P\!\left(\limsup_{n\to\infty} \{|X_n - X| > \varepsilon\}\right) \;=\; 0 \;\iff\; \forall \varepsilon > 0,\quad \lim_{m\to\infty} P\!\left(\sup_{n \ge m} |X_n - X| > \varepsilon\right) \;=\; 0$$

**证明**：
1. 记收敛事件 $C := \{\omega : \lim_{n\to\infty} X_n(\omega) = X(\omega)\}$。按数列极限的 $\varepsilon$-$N$ 定义（Ch 05），把连续参数 $\varepsilon > 0$ 离散化为可数有理序列 $\frac{1}{k}$（$k \in \mathbb{N}_+$）：
   $$\omega \in C \;\iff\; \forall k \ge 1,\;\exists m \ge 1,\;\forall n \ge m,\; |X_n(\omega) - X(\omega)| \le \frac{1}{k}$$
   取补集（Ch 01 De Morgan 律把 $\forall/\exists$ 互换为 $\bigcup/\bigcap$）：
   $$C^c \;=\; \bigcup_{k=1}^\infty \bigcap_{m=1}^\infty \bigcup_{n=m}^\infty \left\{|X_n - X| > \frac{1}{k}\right\} \;=\; \bigcup_{k=1}^\infty \limsup_{n\to\infty}\left\{|X_n - X| > \frac{1}{k}\right\}$$
2. 若 $P(C) = 1$，则 $P(C^c) = 0$。对任意 $\varepsilon > 0$，取 $k > 1/\varepsilon$，由单调性得 $\limsup\{|X_n - X| > \varepsilon\} \subseteq \limsup\{|X_n - X| > 1/k\} \subseteq C^c$，故概率为 $0$。反之，若对一切 $\varepsilon > 0$ 该概率均为 $0$，特别对 $\varepsilon = 1/k$ 均成立，由概率的**可数次可加性（Ch 33 Union Bound）**得 $P(C^c) \le \sum_{k=1}^\infty 0 = 0$，即 $P(C) = 1$！
3. 最后注意集合列 $B_m(\varepsilon) := \bigcup_{n=m}^\infty \{|X_n - X| > \varepsilon\}$ 是**单调递减**的（$B_1 \supseteq B_2 \supseteq \cdots$），且交集恰为 $\limsup\{|X_n - X| > \varepsilon\}$。由于总概率 $P(B_1) \le 1 < \infty$，由 **Ch 33 测度上连续性定理**立得：
   $$P\!\left(\limsup_{n\to\infty}\{|X_n - X| > \varepsilon\}\right) \;=\; \lim_{m\to\infty} P(B_m(\varepsilon)) \;=\; \lim_{m\to\infty} P\!\left(\sup_{n \ge m} |X_n - X| > \varepsilon\right) \quad \blacksquare$$

> **💡 直觉透视**：请死死盯住最后一个等式！
> - **依概率收敛**只要求：$\lim_{n\to\infty} P(|X_n - X| > \varepsilon) = 0$（第 $n$ 步**单个点**出轨的概率归零）；
> - **几乎必然收敛**却要求：$\lim_{m\to\infty} P\!\left(\sup_{n \ge m} |X_n - X| > \varepsilon\right) = 0$（从第 $m$ 步到**无穷远整个尾部**哪怕出轨一次的概率都要归零）！
> 一字之差（$\sup_{n\ge m}$ 在概率号里面！），正是“单点快照”与“全尾部锁死”的本质天堑！

---

#### 定义 38.2（$L^p$ 收敛，Convergence in $L^p$）
给定实数 $p \ge 1$，设 $\mathbb{E}[|X_n|^p] < \infty$ 且 $\mathbb{E}[|X|^p] < \infty$。称 $\{X_n\}$ **$L^p$ 收敛**（亦称 $p$ 阶矩收敛）于 $X$，记作 $X_n \xrightarrow{L^p} X$，若
$$\lim_{n\to\infty} \mathbb{E}\big[|X_n - X|^p\big] \;=\; 0 \quad \Big(\text{等价于}\;\lim_{n\to\infty}\|X_n - X\|_{L^p} = 0\Big)$$
特别地，$p = 1$ 称为**平均收敛（$L^1$ 收敛）**，$p = 2$ 称为**均方收敛（Mean-Square Convergence，$L^2$ 收敛）**。

**高阶矩推低阶矩（$q > p \ge 1 \implies L^q \implies L^p$）**：
设 $q > p \ge 1$。函数 $\phi(u) := u^{q/p}$ 在 $[0, \infty)$ 上二阶导数 $\phi''(u) = \frac{q}{p}(\frac{q}{p}-1)u^{q/p-2} \ge 0$，是凸函数。对非负随机变量 $U = |X_n - X|^p$ 应用 **Ch 37 Jensen 不等式**：
$$\Big(\mathbb{E}\big[|X_n - X|^p\big]\Big)^{q/p} \;\le\; \mathbb{E}\big[\big(|X_n - X|^p\big)^{q/p}\big] \;=\; \mathbb{E}\big[|X_n - X|^q\big]$$
两边取 $1/q$ 次幂即得 $\|X_n - X\|_{L^p} \le \|X_n - X\|_{L^q}$（这正是 Ch 30 有限测度空间 $L^q \subseteq L^p$ 嵌套铁律在总测度 $P(\Omega)=1$ 下的精确化身！）。因此若 $X_n \xrightarrow{L^q} X$，必有 $X_n \xrightarrow{L^p} X$。$\blacksquare$

---

#### 定义 38.3（依概率收敛，Convergence in Probability）
称 $\{X_n\}$ **依概率收敛**于 $X$，记作 $X_n \xrightarrow{P} X$（论文中也常写作 $\operatorname*{plim}_{n\to\infty} X_n = X$），若对任意 $\varepsilon > 0$，
$$\lim_{n\to\infty} P\big(|X_n - X| > \varepsilon\big) \;=\; 0$$
（注：将严格不等号 $>$ 换为 $\ge$ 完全等价，因为 $\{|X_n - X| > \varepsilon\} \subseteq \{|X_n - X| \ge \varepsilon\} \subseteq \{|X_n - X| > \varepsilon/2\}$。）

---

#### 定义 38.4（依分布收敛 / 弱收敛，Convergence in Distribution / Weak Convergence）
设随机变量 $X_n, X$ 的累积分布函数（CDF）分别为 $F_{X_n}, F_X$（它们甚至不必定义在同一个概率空间上！）。称 $\{X_n\}$ **依分布收敛**于 $X$，记作 $X_n \xrightarrow{d} X$（或 $X_n \Rightarrow X$，或 $X_n \xrightarrow{\mathcal{L}} X$），若对 $F_X$ 的**每一个连续点** $x \in C(F_X)$，均有
$$\lim_{n\to\infty} F_{X_n}(x) \;=\; F_X(x)$$

> **⚠️ 易错陷阱与条件敏感度剖析：为什么必须在 $F_X$ 的“连续点”上收敛，而不是所有 $x \in \mathbb{R}$？**
> 考察最无害的确定性常值随机变量 $X_n \equiv \frac{1}{n}$ 与极限 $X \equiv 0$。显而易见，$X_n$ 几乎必然、$L^p$、依概率全方位收敛于 $0$！但是算一下它们的 CDF：
> $$F_{X_n}(x) = \mathbf{1}_{[1/n, \infty)}(x), \qquad F_X(x) = \mathbf{1}_{[0, \infty)}(x)$$
> 在跳跃点 $x = 0$ 处：对一切 $n \ge 1$，都有 $F_{X_n}(0) = P(\frac{1}{n} \le 0) = \mathbf{0}$，然而 $F_X(0) = P(0 \le 0) = \mathbf{1}$！于是 $\lim_{n\to\infty} F_{X_n}(0) = 0 \neq 1 = F_X(0)$！
> 如果强行要求在**一切**实数点上 CDF 收敛，就会闹出“确定序列 $\frac{1}{n}$ 居然不依分布收敛于 $0$”的荒唐笑话！豁免跳跃点（由 Ch 34 知道单调函数至多有可数个跳跃点，连续点集 $C(F_X)$ 在 $\mathbb{R}$ 中稠密，唯一决定整个分布！）完美化解了这一缺陷。

**Portmanteau 等价刻画（论文高维依分布收敛的标准定义）**：
在 $\mathbb{R}^d$ 中（或者更一般的度量空间中，那里甚至没有一维 CDF！），依分布收敛 $X_n \xrightarrow{d} X$ 的统一等价定义是：对**一切有界连续函数** $g \in C_b(\mathbb{R}^d)$，均有
$$\lim_{n\to\infty} \mathbb{E}[g(X_n)] \;=\; \mathbb{E}[g(X)]$$
我们立刻零跳步验证一维情形下**“有界连续函数期望收敛 $\implies$ CDF 连续点收敛”**这一极其优美的夹逼技巧（后面证明 Slutsky 定理和连续映射定理也会反复用到这种“光滑斜坡夹指示函数”的构造！）：
- 任取 $F_X$ 的一个连续点 $x_0$，以及任意小的 $\delta > 0$。构造两个连续有界的分段线性“斜坡指示函数” $g_\delta^-(t)$ 和 $g_\delta^+(t)$：
  - $g_\delta^+(t)$ 在 $(-\infty, x_0]$ 上恒为 $1$，在 $[x_0 + \delta, \infty)$ 上恒为 $0$，在 $[x_0, x_0 + \delta]$ 上线性从 $1$ 降到 $0$；
  - $g_\delta^-(t)$ 在 $(-\infty, x_0 - \delta]$ 上恒为 $1$，在 $[x_0, \infty)$ 上恒为 $0$，在 $[x_0 - \delta, x_0]$ 上线性从 $1$ 降到 $0$。
- 显然对一切 $t \in \mathbb{R}$ 都有精准夹逼链：
  $$\mathbf{1}_{(-\infty, x_0 - \delta]}(t) \;\le\; g_\delta^-(t) \;\le\; \mathbf{1}_{(-\infty, x_0]}(t) \;\le\; g_\delta^+(t) \;\le\; \mathbf{1}_{(-\infty, x_0 + \delta]}(t)$$
- 对 $X_n$ 取期望得 $\mathbb{E}[g_\delta^-(X_n)] \le F_{X_n}(x_0) \le \mathbb{E}[g_\delta^+(X_n)]$。取 $n \to \infty$ 的上下极限，并利用假设 $\mathbb{E}[g_\delta^\pm(X_n)] \to \mathbb{E}[g_\delta^\pm(X)]$：
  $$F_X(x_0 - \delta) \;\le\; \mathbb{E}[g_\delta^-(X)] \;\le\; \liminf_{n\to\infty} F_{X_n}(x_0) \;\le\; \limsup_{n\to\infty} F_{X_n}(x_0) \;\le\; \mathbb{E}[g_\delta^+(X)] \;\le\; F_X(x_0 + \delta)$$
- 令 $\delta \downarrow 0$，因为 $x_0$ 是 $F_X$ 的**连续点**，左右两端 $F_X(x_0 - \delta)$ 与 $F_X(x_0 + \delta)$ 双双收敛到 $F_X(x_0)$！由夹逼定理立得 $\lim_{n\to\infty} F_{X_n}(x_0) = F_X(x_0)$！$\blacksquare$
（反方向 $F_{X_n}(x) \to F_X(x) \implies \mathbb{E}[g(X_n)] \to \mathbb{E}[g(X)]$ 可通过在有界大区间 $[-M, M]$（两端取连续点且截尾概率 $<\varepsilon$）上用阶梯函数一致逼近连续函数 $g$ 直接得证，属于标准 Portmanteau 定理的组成部分。）

---

### 4.2 蕴含关系全链路无跳步证明与五大经典反例

#### 定理 38.1（四种收敛模式蕴含主定理）
设 $X, X_1, X_2, \dots$ 为同一概率空间上的随机变量（(3) 中极限可不共空间），则：
1. **$X_n \xrightarrow{\text{a.s.}} X \implies X_n \xrightarrow{P} X$**；
2. **$X_n \xrightarrow{L^p} X\ (p \ge 1) \implies X_n \xrightarrow{P} X$**；
3. **$X_n \xrightarrow{P} X \implies X_n \xrightarrow{d} X$**；
4. **（常数极限逆袭）** 若 $c \in \mathbb{R}$ 为确定常数，则 **$X_n \xrightarrow{d} c \iff X_n \xrightarrow{P} c$**；
5. **（Riesz 子列抽取定理）** 若 $X_n \xrightarrow{P} X$，则**必存在严格递增子列 $\{n_k\}_{k=1}^\infty$**，使得 **$X_{n_k} \xrightarrow{\text{a.s.}} X$**；
6. **（有界控制逆袭）** 若 $X_n \xrightarrow{P} X$ 且存在常数 $M > 0$ 使 $|X_n| \le M$ a.s. 对一切 $n$ 成立，则对**任意** $p \ge 1$ 均有 **$X_n \xrightarrow{L^p} X$**。

#### 完整无跳步证明
- **证 (1)（a.s. $\implies P$）**：
  任取 $\varepsilon > 0$。对任意 $m \ge 1$，显然事件包含关系 $\{|X_m - X| > \varepsilon\} \subseteq \bigcup_{n=m}^\infty \{|X_n - X| > \varepsilon\} = \left\{\sup_{n\ge m}|X_n - X| > \varepsilon\right\}$ 成立。由测度单调性得
  $$0 \;\le\; P(|X_m - X| > \varepsilon) \;\le\; P\!\left(\sup_{n \ge m} |X_n - X| > \varepsilon\right)$$
  由定义 38.1 的等价刻画，当 $m \to \infty$ 时右端趋于 $0$，夹逼立得 $\lim_{m\to\infty} P(|X_m - X| > \varepsilon) = 0$。

- **证 (2)（$L^p \implies P$）**：
  任取 $\varepsilon > 0$。因为事件 $\{|X_n - X| > \varepsilon\} = \{|X_n - X|^p > \varepsilon^p\}$，对非负随机变量 $|X_n - X|^p$ 应用 **Ch 37 Markov 不等式**：
  $$0 \;\le\; P(|X_n - X| > \varepsilon) \;\le\; \frac{\mathbb{E}\big[|X_n - X|^p\big]}{\varepsilon^p} \;\xrightarrow{n\to\infty}\; 0$$

- **证 (3)（$P \implies d$）**：
  任取 $F_X$ 的连续点 $x \in C(F_X)$ 及任意 $\delta > 0$。把事件 $\{X_n \le x\}$ 按 $|X_n - X|$ 是否超过 $\delta$ 拆成两块（全概率分解）：
  $$\{X_n \le x\} \;=\; \big(\{X_n \le x\} \cap \{|X_n - X| \le \delta\}\big) \;\cup\; \big(\{X_n \le x\} \cap \{|X_n - X| > \delta\}\big)$$
  在第一块里，$X = (X - X_n) + X_n \le \delta + x$；第二块显然包含于 $\{|X_n - X| > \delta\}$。由单调性与 Union Bound：
  $$F_{X_n}(x) \;=\; P(X_n \le x) \;\le\; P(X \le x + \delta) + P(|X_n - X| > \delta) \;=\; F_X(x + \delta) + P(|X_n - X| > \delta)$$
  对称地，把 $X$ 和 $X_n$ 互换，把 $x$ 换为 $x - \delta$，完全同理得：
  $$F_X(x - \delta) \;=\; P(X \le x - \delta) \;\le\; P(X_n \le x) + P(|X_n - X| > \delta) \;=\; F_{X_n}(x) + P(|X_n - X| > \delta)$$
  移项联立两式，对一切 $n \ge 1$ 皆有：
  $$F_X(x - \delta) - P(|X_n - X| > \delta) \;\le\; F_{X_n}(x) \;\le\; F_X(x + \delta) + P(|X_n - X| > \delta)$$
  固定 $\delta > 0$，先令 $n \to \infty$，利用 $X_n \xrightarrow{P} X$ 消去尾概率项：
  $$F_X(x - \delta) \;\le\; \liminf_{n\to\infty} F_{X_n}(x) \;\le\; \limsup_{n\to\infty} F_{X_n}(x) \;\le\; F_X(x + \delta)$$
  再令 $\delta \downarrow 0$，因 $x \in C(F_X)$ 为连续点，两端均收敛至 $F_X(x)$，立得 $\lim_{n\to\infty} F_{X_n}(x) = F_X(x)$！

- **证 (4)（$X_n \xrightarrow{d} c \iff X_n \xrightarrow{P} c$）**：
  “$\Longleftarrow$”已由 (3) 证毕。证“$\Longrightarrow$”：常数 $c$ 的 CDF 是 $F_c(x) = \mathbf{1}_{[c, \infty)}(x)$，其唯一间断点是 $x = c$，因此在 $c - \varepsilon$ 与 $c + \varepsilon$ 处（对一切 $\varepsilon > 0$）均为连续点！利用 $F_{X_n}(c - \varepsilon) \to F_c(c - \varepsilon) = 0$ 与 $F_{X_n}(c + \varepsilon/2) \to F_c(c + \varepsilon/2) = 1$：
  $$P(|X_n - c| > \varepsilon) \;=\; P(X_n < c - \varepsilon) + P(X_n > c + \varepsilon) \;\le\; F_{X_n}(c - \varepsilon) + \big(1 - F_{X_n}(c + \varepsilon/2)\big) \;\xrightarrow{n\to\infty}\; 0 + (1 - 1) \;=\; 0$$
  （注意 $P(X_n > c + \varepsilon) = 1 - F_{X_n}(c + \varepsilon) \le 1 - F_{X_n}(c + \varepsilon/2)$，直接避免去检验 $c+\varepsilon$ 处边界，甚至直接写 $1 - F_{X_n}(c + \varepsilon)$ 也行，因为 $c + \varepsilon$ 也是连续点！）

- **证 (5)（Riesz 子列抽取定理）**：
  思路极度精妙：**把依概率收敛的速率人为抽稀成等比级数 $2^{-k}$，强行触发第一 Borel-Cantelli 引理！**
  因为 $X_n \xrightarrow{P} X$，对每个 $k = 1, 2, \dots$，令精度为 $2^{-k}$，必可归纳选出严格递增的正整数 $n_1 < n_2 < \cdots < n_k < \cdots$，使得
  $$P\!\left(|X_{n_k} - X| > 2^{-k}\right) \;<\; 2^{-k}, \qquad \forall k \ge 1$$
  记事件 $A_k := \{|X_{n_k} - X| > 2^{-k}\}$。由于 $\sum_{k=1}^\infty P(A_k) < \sum_{k=1}^\infty 2^{-k} = 1 < \infty$，应用下一节将立刻复盘的**第一 Borel-Cantelli 引理（Ch 33 练习 2 & 本章定理 38.2）**，立得
  $$P\!\left(\limsup_{k\to\infty} A_k\right) \;=\; 0 \quad \iff \quad P\!\left(\exists K(\omega),\;\forall k \ge K(\omega),\;|X_{n_k}(\omega) - X(\omega)| \le 2^{-k}\right) \;=\; 1$$
  而一旦对某 $\omega$ 存在 $K(\omega)$ 使 $k \ge K(\omega)$ 后 $|X_{n_k}(\omega) - X(\omega)| \le 2^{-k} \to 0$，自然有 $\lim_{k\to\infty} X_{n_k}(\omega) = X(\omega)$！故 $X_{n_k} \xrightarrow{\text{a.s.}} X$！

- **证 (6)（一致有界护盾：$P \implies L^p$）**：
  先证 $|X| \le M$ a.s.：由 (5) 抽取子列 $X_{n_k} \xrightarrow{\text{a.s.}} X$，既然对所有 $k$ 有 $|X_{n_k}| \le M$ a.s.（可数交仍为概率 $1$），取极限立得 $|X| \le M$ a.s.，从而 $|X_n - X| \le 2M$ a.s.。
  现在任取 $\varepsilon > 0$，把误差拆成“管内”与“管外”两块：
  $$\mathbb{E}\big[|X_n - X|^p\big] \;=\; \mathbb{E}\big[|X_n - X|^p \mathbf{1}_{\{|X_n - X| \le \varepsilon\}}\big] + \mathbb{E}\big[|X_n - X|^p \mathbf{1}_{\{|X_n - X| > \varepsilon\}}\big] \;\le\; \varepsilon^p + (2M)^p P(|X_n - X| > \varepsilon)$$
  先令 $n \to \infty$ 得 $\limsup_{n\to\infty} \mathbb{E}[|X_n - X|^p] \le \varepsilon^p$；再由 $\varepsilon > 0$ 的任意性令 $\varepsilon \downarrow 0$，即证 $\mathbb{E}[|X_n - X|^p] \to 0$！$\blacksquare$

> **💡 前沿拓展预告（一致可积性 UI）**：定理 38.1(6) 中“一致有界 $|X_n| \le M$”其实可以放宽到现代测度概率中最著名的充要条件——**一致可积性（Uniform Integrability, UI）**：$X_n \xrightarrow{L^1} X \iff X_n \xrightarrow{P} X \text{ 且 } \{X_n\} \text{ 一致可积}$（Vitali 收敛定理，将在 Ch 40 鞅论中大显身手）。

---

#### ⚠️ 五大不可逆反例全景剖析（证明地图上没有任何多余箭头！）

| 欲证伪的错误命题 | 经典反例构造（设 $U \sim \mathrm{Unif}(0, 1)$） | 精确验算为什么“前成立、后崩溃” |
| :--- | :--- | :--- |
| **$L^p \not\Rightarrow \text{a.s.}$** 及 **$P \not\Rightarrow \text{a.s.}$** | **打字机序列**：将 $n \ge 1$ 唯一写成 $n = 2^k + j$（$k \ge 0,\; 0 \le j < 2^k$），令 $X_n = \mathbf{1}_{[j/2^k, (j+1)/2^k]}(U)$ | 对任意 $p \ge 1$，$\mathbb{E}[|X_n|^p] = P(X_n=1) = 2^{-k} \to 0$，故既 $L^p$ 又依概率收敛于 $0$；但对**每一个** $\omega \in [0, 1]$，每层 $k$ 恰好有一个 $j$ 覆盖 $\omega$（$X_n(\omega)=1$）且有其他 $j'$ 不覆盖（$X_n(\omega)=0$），故 $\limsup X_n(\omega)=1 \neq 0=\liminf X_n(\omega)$，**处处不收敛**！ |
| **$\text{a.s.} \not\Rightarrow L^p$** | **窄高尖峰**：$X_n = n^{2/p}\mathbf{1}_{[0, 1/n]}(U)$ | 对一切 $\omega \in (0, 1]$，只要 $n > 1/\omega$ 就有 $X_n(\omega) = 0$，故 $X_n \xrightarrow{\text{a.s.}} 0$；但 $\mathbb{E}[|X_n|^p] = n^2 \cdot \frac{1}{n} = n \to +\infty$！ |
| **$d \not\Rightarrow P$** | **对称取负**：$X \sim \mathcal{N}(0, 1)$，令 $X_n \equiv -X$ | 因为 $-X$ 与 $X$ 同分布，故 $F_{X_n} \equiv F_X$，立得 $X_n \xrightarrow{d} X$；但 $P(|X_n - X| > 1) = P(|X| > \frac{1}{2}) \approx 0.617 \not\to 0$！ |
| **$L^p \not\Rightarrow L^q$（$p < q$）** | **临界尖峰**：$X_n = n^{1/q}\mathbf{1}_{[0, 1/n]}(U)$ | $\mathbb{E}[|X_n|^p] = n^{p/q - 1} \to 0$（因 $p/q < 1$），故 $X_n \xrightarrow{L^p} 0$；但 $\mathbb{E}[|X_n|^q] = n \cdot \frac{1}{n} = 1 \not\to 0$！ |
| **$\text{a.s.} \not\Rightarrow$ 期望收敛** | 取 $p=1$ 的窄高尖峰 $X_n = n\mathbf{1}_{[0, 1/n]}(U)$ | $X_n \xrightarrow{\text{a.s.}} 0$，但 $\mathbb{E}[X_n] = 1 \neq 0 = \mathbb{E}[0]$！（呼应 Ch 33 Fatou 严格不等式！） |

---

### 4.3 第一与第二 Borel-Cantelli 引理

如何在实战中证明“几乎必然收敛”或“某事件无穷次发生”？这两条看似短小、实则威力无穷的 0-1 法则引理就是最锋利的手术刀。

#### 定理 38.2（第一 Borel-Cantelli 引理，呼应 Ch 33 练习 2）
设 $\{A_n\}_{n=1}^\infty$ 是概率空间 $(\Omega, \mathcal{F}, P)$ 中的**任意**事件列（**完全不需要独立！**）。若
$$\sum_{n=1}^\infty P(A_n) \;<\; \infty$$
则
$$P\!\left(\limsup_{n\to\infty} A_n\right) \;=\; P(A_n\ \text{i.o.}) \;=\; 0$$

**证明（3 行自洽复盘）**：
对任意 $m \ge 1$，由定义 $\limsup A_n = \bigcap_{k=1}^\infty \bigcup_{n=k}^\infty A_n \subseteq \bigcup_{n=m}^\infty A_n$。套用测度单调性与可数次可加性（Ch 33 Union Bound）：
$$0 \;\le\; P\!\left(\limsup_{n\to\infty} A_n\right) \;\le\; P\!\left(\bigcup_{n=m}^\infty A_n\right) \;\le\; \sum_{n=m}^\infty P(A_n)$$
因为收敛正项级数的余项和当 $m \to \infty$ 时趋于 $0$（Ch 05），令 $m \to \infty$ 立得 $P(\limsup A_n) = 0$。$\blacksquare$

**推论 38.2（a.s. 收敛的级数黄金判据 / 完全收敛）**：
若对**任意** $\varepsilon > 0$，均有 $\sum_{n=1}^\infty P(|X_n - X| > \varepsilon) < \infty$，则 $X_n \xrightarrow{\text{a.s.}} X$！
（证明：对每个 $\varepsilon > 0$ 令 $A_n = \{|X_n - X| > \varepsilon\}$，第一 Borel-Cantelli 引理立刻给出 $P(\limsup A_n) = 0$，由定义 38.1 的等价刻画即证！）

---

#### 定理 38.3（第二 Borel-Cantelli 引理）
设 $\{A_n\}_{n=1}^\infty$ 是**相互独立（Mutually Independent）**的事件列。若
$$\sum_{n=1}^\infty P(A_n) \;=\; \infty$$
则
$$P\!\left(\limsup_{n\to\infty} A_n\right) \;=\; P(A_n\ \text{i.o.}) \;=\; 1$$

#### 完整无跳步证明
要证明 $P\!\left(\bigcap_{m=1}^\infty \bigcup_{n=m}^\infty A_n\right) = 1$，等价于证明其补集概率为 $0$：
$$\left(\limsup_{n\to\infty} A_n\right)^c \;=\; \bigcup_{m=1}^\infty \bigcap_{n=m}^\infty A_n^c$$
由可数次可加性，只需对**每一个固定的 $m \ge 1$**，证明 $P\!\left(\bigcap_{n=m}^\infty A_n^c\right) = 0$ 即可！
1. 记有限交 $C_{m, N} := \bigcap_{n=m}^N A_n^c$。当 $N \to \infty$ 时 $C_{m, N}$ 单调递减趋于 $\bigcap_{n=m}^\infty A_n^c$，由测度上连续性（Ch 33）：
   $$P\!\left(\bigcap_{n=m}^\infty A_n^c\right) \;=\; \lim_{N\to\infty} P\!\left(\bigcap_{n=m}^N A_n^c\right)$$
2. 因为 $\{A_n\}$ 相互独立，补事件列 $\{A_n^c\}$ 同样相互独立（Ch 33），故有限交的概率拆为连乘积：
   $$P\!\left(\bigcap_{n=m}^N A_n^c\right) \;=\; \prod_{n=m}^N P(A_n^c) \;=\; \prod_{n=m}^N \big(1 - P(A_n)\big)$$
3. 祭出全分析最常用的初等不等式：**对一切 $x \in \mathbb{R}$，均有 $1 - x \le e^{-x}$**（由 $e^{-x}$ 在 $x=0$ 处的切线凸性，Ch 07）。代入 $x = P(A_n) \in [0, 1]$ 得：
   $$0 \;\le\; \prod_{n=m}^N \big(1 - P(A_n)\big) \;\le\; \prod_{n=m}^N \exp\!\big(-P(A_n)\big) \;=\; \exp\!\left(-\sum_{n=m}^N P(A_n)\right)$$
4. 因为 $\sum_{n=1}^\infty P(A_n) = \infty$，去掉有限个首项 $1 \sim m-1$ 后余和依然发散：$\sum_{n=m}^N P(A_n) \xrightarrow{N\to\infty} +\infty$，于是右端 $\exp(-\cdots) \to 0$！夹逼得 $P\!\left(\bigcap_{n=m}^\infty A_n^c\right) = 0$。最后对所有 $m \ge 1$ 求并得 $P((\limsup A_n)^c) \le \sum_{m=1}^\infty 0 = 0$，即 $P(\limsup A_n) = 1$！$\blacksquare$

> **⚠️ 易错陷阱：缺少“独立性”时，第二 Borel-Cantelli 引理瞬间失效！**
> 在 $[0, 1]$ 均匀概率空间上，取嵌套递减事件 $A_n := (0, 1/n]$。虽然 $\sum_{n=1}^\infty P(A_n) = \sum_{n=1}^\infty \frac{1}{n} = \infty$（调和级数发散），但 $\limsup_{n\to\infty} A_n = \bigcap_{m=1}^\infty (0, 1/m] = \emptyset$（Ch 01 & Ch 02 阿基米德性质！），故 $P(A_n\ \text{i.o.}) = 0 \neq 1$！原因正是事件高度正相关（前一个不发生，后面统统不发生），完全违背了独立性！
> *（注：进阶概率论中用 Paley-Zygmund / 二阶矩法可将“相互独立”进一步弱化为**两两独立**，即 Kochen-Stone / Erdős-Rényi 加强版，但绝不能彻底去掉独立性。）*

---

### 4.4 弱大数定律（WLLN）与强大数定律（SLLN）

记样本均值 $\bar{X}_n := \frac{1}{n} S_n = \frac{1}{n} \sum_{i=1}^n X_i$。大数定律要回答的核心问题是：随着独立观测次数 $n$ 无限增多，随机的样本平均 $\bar{X}_n$ 是否会以确定无疑的姿态收拢到真实期望 $\mu$？

#### 定理 38.4（弱大数定律，Weak Law of Large Numbers, WLLN）
- **版本 A（Chebyshev 有限方差版，仅需两两不相关！）**：
  设 $X_1, X_2, \dots$ 是**两两不相关**的随机变量列，$\mathbb{E}[X_i] = \mu$ 且 $\mathrm{Var}(X_i) \le \sigma^2 < \infty$。则
  $$\bar{X}_n \;\xrightarrow{L^2}\; \mu, \qquad \text{从而} \quad \bar{X}_n \;\xrightarrow{P}\; \mu$$
- **版本 B（Khinchin 有限一阶矩版，无需方差存在！）**：
  设 $X_1, X_2, \dots$ 独立同分布（i.i.d.），且仅要求一阶绝对矩有限 $\mathbb{E}[|X_1|] < \infty$（记 $\mu := \mathbb{E}[X_1]$）。则依然有
  $$\bar{X}_n \;\xrightarrow{P}\; \mu$$

#### 完整无跳步证明
- **证版本 A**：由期望线性性 $\mathbb{E}[\bar{X}_n] = \mu$；由两两不相关（协方差全为 $0$，Ch 35），
  $$\mathbb{E}\big[(\bar{X}_n - \mu)^2\big] \;=\; \mathrm{Var}(\bar{X}_n) \;=\; \frac{1}{n^2}\sum_{i=1}^n \mathrm{Var}(X_i) \;\le\; \frac{\sigma^2}{n} \;\xrightarrow{n\to\infty}\; 0$$
  这就直接证明了 $\bar{X}_n \xrightarrow{L^2} \mu$，由定理 38.1(2)（或直接套用 Chebyshev 不等式 $P(|\bar{X}_n - \mu| > \varepsilon) \le \frac{\sigma^2}{n\varepsilon^2} \to 0$）立得 $\bar{X}_n \xrightarrow{P} \mu$！
- **证版本 B（特征函数 4 行秒杀，无缝衔接 Ch 35 与下方定理 38.6！）**：
  设 $X_1$ 的特征函数为 $\varphi(t) = \mathbb{E}[e^{itX_1}]$。因为 $\mathbb{E}[|X_1|] < \infty$，由 **Ch 35 特征函数原点可微与一阶 Peano 泰勒展开**得：
  $$\varphi(t) \;=\; 1 + i\mu t + o(t) \qquad (t \to 0)$$
  对任意固定 $t \in \mathbb{R}$，由 i.i.d. 独立和乘法律（Ch 35）：
  $$\varphi_{\bar{X}_n}(t) \;=\; \mathbb{E}\big[e^{i(t/n)(X_1+\cdots+X_n)}\big] \;=\; \left[\varphi\!\left(\frac{t}{n}\right)\right]^n \;=\; \left(1 + \frac{i\mu t}{n} + o\!\left(\frac{1}{n}\right)\right)^n$$
  由下一节将严格证明的复数指数极限定理（引理 38.1），当 $n \to \infty$ 时右端收敛于
  $$\lim_{n\to\infty} \varphi_{\bar{X}_n}(t) \;=\; e^{i\mu t} \;=\; \varphi_\mu(t)$$
  其中 $e^{i\mu t}$ 是常值随机变量 $\mu$ 的特征函数（在 $t=0$ 处显然连续！）。由 **Lévy 连续性定理（定理 38.6）** 立得 $\bar{X}_n \xrightarrow{d} \mu$；再借 **定理 38.1(4) 常数极限逆袭通道**，立即升级为 $\bar{X}_n \xrightarrow{P} \mu$！$\blacksquare$

> **⚠️ 易错陷阱：缺少 $\mathbb{E}[|X_1|] < \infty$ 时，大数定律彻底崩盘！**
> 典型反例就是 Ch 35 例题 35.1 的标准 Cauchy 分布 $X_i \stackrel{\text{i.i.d.}}{\sim} \mathrm{Cauchy}(0, 1)$：由于其重尾 $1/(\pi(1+x^2))$ 导致 $\mathbb{E}[|X_1|] = +\infty$，样本均值 $\bar{X}_n$ 的特征函数恒为 $(e^{-|t|/n})^n = e^{-|t|}$，即**对一切 $n$ 都有 $\bar{X}_n \stackrel{d}{=} X_1$**！抽一万次、一亿次再取平均，误差分布跟只抽一次**一模一样，永不收缩**（见图 1(c) 中惊心动魄的红色狂跳轨道）！

---

#### 定理 38.5（强大数定律，Strong Law of Large Numbers, SLLN）
- **版本 A（Cantelli 四阶矩版——可完全零跳步自洽证明！）**：
  设 $X_1, X_2, \dots$ 独立同分布，$\mathbb{E}[X_1] = \mu$ 且**四阶中心矩有限** $\mu_4 := \mathbb{E}[(X_1 - \mu)^4] < \infty$。则
  $$\bar{X}_n \;\xrightarrow{\text{a.s.}}\; \mu$$
- **版本 B（Kolmogorov 终极充要版）**：
  设 $X_1, X_2, \dots$ 独立同分布，则存在实常数 $\mu$ 使得 $\bar{X}_n \xrightarrow{\text{a.s.}} \mu$ **当且仅当** $\mathbb{E}[|X_1|] < \infty$（且此时必有 $\mu = \mathbb{E}[X_1]$）。

#### 完整无跳步证明
1. **零跳步严证版本 A（四阶矩 + 第一 Borel-Cantelli）**：
   为什么 Chebyshev 的二阶矩 $O(1/n)$ 证不出 a.s. 收敛？因为调和级数 $\sum \frac{1}{n} = \infty$ 触发不了第一 Borel-Cantelli 引理！只要把阶数提到**四阶**，分母立刻从 $n$ 跃升为 $n^2$，$\sum \frac{1}{n^2} = \frac{\pi^2}{6} < \infty$ 直接通杀！
   记中心化变量 $Y_i := X_i - \mu$，则 $Y_1, Y_2, \dots$ i.i.d.，满足 $\mathbb{E}[Y_i] = 0$、$\mathbb{E}[Y_i^2] = \sigma^2 \le \sqrt{\mu_4} < \infty$（由 Jensen）、$\mathbb{E}[Y_i^4] = \mu_4 < \infty$。展开四次方之和：
   $$\mathbb{E}\!\left[\left(\sum_{i=1}^n Y_i\right)^4\right] \;=\; \sum_{i=1}^n \sum_{j=1}^n \sum_{k=1}^n \sum_{\ell=1}^n \mathbb{E}[Y_i Y_j Y_k Y_\ell]$$
   把 $n^4$ 个四元组 $(i, j, k, \ell)$ 按指标相等的模式分类统计：
   - **只要有某个指标单独只出现 1 次**（即 $3+1$ 型、$2+1+1$ 型、$1+1+1+1$ 型）：因 $\{Y_i\}$ 相互独立，可把那个孤立的 $\mathbb{E}[Y_r] = 0$ 因子拆出来，故期望**全等于 $0$**！
   - **四指标全相同（$i=j=k=\ell$）**：共有 $n$ 项，每项为 $\mathbb{E}[Y_i^4] = \mu_4$，贡献 $n\mu_4$；
   - **两两成对（两个不同指标各出现 2 次）**：先从 $n$ 个指标选 2 个无序对有 $\binom{n}{2} = \frac{n(n-1)}{2}$ 种，再从 4 个位置选 2 个放较小的指标有 $\binom{4}{2} = 6$ 种，总计 $6 \cdot \frac{n(n-1)}{2} = 3n(n-1)$ 项！每项因独立等于 $\mathbb{E}[Y_i^2]\mathbb{E}[Y_j^2] = \sigma^4$，贡献 $3n(n-1)\sigma^4$！
   合并立得精确恒等式：
   $$\mathbb{E}\!\left[\big(S_n - n\mu\big)^4\right] \;=\; n\mu_4 + 3n(n-1)\sigma^4 \;\le\; \big(\mu_4 + 3\sigma^4\big) n^2$$
   对任意 $\varepsilon > 0$，对非负变量 $(\bar{X}_n - \mu)^4$ 应用 **Markov 不等式**：
   $$P(|\bar{X}_n - \mu| > \varepsilon) \;=\; P\!\left((\bar{X}_n - \mu)^4 > \varepsilon^4\right) \;\le\; \frac{\mathbb{E}[(S_n - n\mu)^4]}{n^4 \varepsilon^4} \;\le\; \frac{\mu_4 + 3\sigma^4}{\varepsilon^4} \cdot \frac{1}{n^2}$$
   对 $n = 1$ 到 $\infty$ 求和，因 $\sum_{n=1}^\infty \frac{1}{n^2} = \frac{\pi^2}{6} < \infty$，得 $\sum_{n=1}^\infty P(|\bar{X}_n - \mu| > \varepsilon) < \infty$！由**推论 38.2（第一 Borel-Cantelli）** 立得 $\bar{X}_n \xrightarrow{\text{a.s.}} \mu$！$\blacksquare$

2. **零跳步严证版本 B 的必要性（$\mathbb{E}[|X_1|] = \infty \implies \bar{X}_n$ a.s. 不收敛，第二 Borel-Cantelli 显威！）**：
   反设 $\mathbb{E}[|X_1|] = \infty$。利用非负随机变量积分的整数阶梯下界（Ch 35 尾积分公式的离散夹逼）：对任意非负实数 $u \ge 0$，有 $\sum_{n=1}^\infty \mathbf{1}_{\{u \ge n\}} = \lfloor u \rfloor > u - 1$，两边取期望并由 **Ch 33 单调收敛定理（MCT）** 交换求和与期望：
   $$\sum_{n=1}^\infty P(|X_1| \ge n) \;=\; \mathbb{E}\big[\lfloor |X_1| \rfloor\big] \;\ge\; \mathbb{E}[|X_1|] - 1 \;=\; +\infty$$
   因为同分布，所以 $\sum_{n=1}^\infty P(|X_n| \ge n) = \infty$！又因为 $\{X_n\}$ **相互独立**，事件列 $A_n := \{|X_n| \ge n\}$ 相互独立，直接触发**第二 Borel-Cantelli 引理（定理 38.3）**：
   $$P(|X_n| \ge n\ \text{i.o.}) \;=\; 1$$
   现在用恒等式 $X_n = S_n - S_{n-1} = n\bar{X}_n - (n-1)\bar{X}_{n-1}$ 除以 $n$：
   $$\frac{X_n}{n} \;=\; \bar{X}_n - \frac{n-1}{n}\bar{X}_{n-1}$$
   若某条轨道 $\omega$ 满足 $\bar{X}_n(\omega) \to \mu \in \mathbb{R}$（有限极限），则右端必趋于 $\mu - 1\cdot\mu = 0$，从而 $\frac{|X_n(\omega)|}{n} \to 0$，这与 $|X_n(\omega)| \ge n$（即 $\frac{|X_n(\omega)|}{n} \ge 1$）无穷次发生**直接矛盾**！故 $P(\bar{X}_n \text{ 收敛于有限数}) = 0$！$\blacksquare$
   *（注：版本 B 充分性只需 $\mathbb{E}[|X_1|] < \infty$ 时的经典极简证明是 Etemadi (1981) 截断法：把 $X_i$ 分解为正负部 $X_i^+ - X_i^-$，截断为 $Y_k = X_k \mathbf{1}_{\{X_k \le k\}}$ 证明二阶矩之和沿几何子列 $k_m = \lfloor \alpha^m \rfloor$（$\alpha > 1$）可加，先证子列 a.s. 收敛，再利用非负部分和单调性把中间所有项夹逼在 $\alpha^{-1}\mu$ 与 $\alpha\mu$ 之间，最后令 $\alpha \downarrow 1$ 即完成通杀！）*

---

### 4.5 Lévy 连续性定理与中心极限定理（CLT）完整特征函数证明

大数定律告诉我们 $\bar{X}_n - \mu \to 0$，但没有说清楚误差缩小的“内部微观形状”是什么。如果我们把误差乘以 $\sqrt{n}$ 放大镜（恰好抵消标准差 $\sigma/\sqrt{n}$！），就会目睹整个概率论最辉煌的奇迹——**中心极限定理**。

#### 定理 38.6（Lévy 连续性定理，Lévy's Continuity Theorem）
设 $\{X_n\}_{n=1}^\infty$ 为随机变量列，对应的特征函数为 $\varphi_{X_n}(t) = \mathbb{E}[e^{itX_n}]$。
1. **（必要方向）** 若 $X_n \xrightarrow{d} X$，则对一切 $t \in \mathbb{R}$，均有 $\lim_{n\to\infty} \varphi_{X_n}(t) = \varphi_X(t)$；
2. **（充分方向——核心引擎！）** 若对一切 $t \in \mathbb{R}$，逐点极限 $\varphi(t) := \lim_{n\to\infty} \varphi_{X_n}(t)$ 存在，**且 $\varphi(t)$ 在原点 $t = 0$ 处连续**，则 $\varphi(t)$ 必定是某个随机变量 $X$ 的特征函数，且
   $$X_n \;\xrightarrow{d}\; X$$

**为什么必要方向几乎白送，而充分方向非要加上“$\varphi(t)$ 在 $t=0$ 连续”不可？**
- 必要方向：对任意固定 $t \in \mathbb{R}$，实部 $\cos(tx)$ 和虚部 $\sin(tx)$ 都是**有界连续函数**！由 Portmanteau 等价刻画立刻得出 $\mathbb{E}[e^{itX_n}] = \mathbb{E}[\cos(tX_n)] + i\mathbb{E}[\sin(tX_n)] \to \mathbb{E}[\cos(tX)] + i\mathbb{E}[\sin(tX)] = \varphi_X(t)$！
- **⚠️ 充分方向缺条件崩盘反例（质量逃逸）**：取 $X_n \sim \mathcal{N}(0, n)$。由 Ch 35 知道 $\varphi_{X_n}(t) = e^{-nt^2/2}$。当 $n \to \infty$ 时：
  $$\varphi(t) \;=\; \lim_{n\to\infty} e^{-nt^2/2} \;=\; \begin{cases} 1, & t = 0 \\ 0, & t \neq 0 \end{cases}$$
  逐点极限处处存在！但它在 $t = 0$ 处**断裂不连续**。此时 $X_n$ 的钟形曲线越压越扁，所有概率质量全部逃往 $\pm\infty$（对一切 $x$ 都有 $F_{X_n}(x) \to \frac{1}{2}$，这不是任何概率分布的 CDF！）。
- **充分方向的深刻证明骨架**：核心在于把原点连续性转化为分布族的**胎紧性（Tightness，防止质量逃往无穷远！）**——用 Ch 21 Fubini 换序可证神奇的截尾控制不等式（对一切 $u > 0$）：
  $$P\!\left(|X_n| > \frac{2}{u}\right) \;\le\; \frac{1}{u}\int_{-u}^{u} \big(1 - \varphi_{X_n}(t)\big)\,dt$$
  （验证：对右端用 Fubini 化为 $2\mathbb{E}\!\left[1 - \frac{\sin(uX_n)}{uX_n}\right]$；当 $|uX_n| > 2$ 时 $\frac{\sin(uX_n)}{uX_n} \le \frac{1}{2}$，故被积式 $\ge \frac{1}{2}$，乘 $2$ 即 $\ge \mathbf{1}_{\{|X_n| > 2/u\}}$！）。只要 $\varphi(t)$ 在 $t = 0$ 连续且 $\varphi(0)=1$，任给 $\varepsilon > 0$ 选足够小的 $u$ 使 $\frac{1}{u}\int_{-u}^u (1-\varphi(t))\,dt < \varepsilon$，借 DCT 就把全体 $\{X_n\}$ 的质量牢牢锁在有限盒 $[-2/u, 2/u]$ 内！再结合 Helly 选择定理抽出任意弱收敛子列，由 **Ch 35 定理 35.6（Lévy 唯一性定理）** 知所有子列共享同一个特征函数 $\varphi$、必收于同一个极限分布 $X$，从而整个序列 $X_n \xrightarrow{d} X$！

---

在给出中心极限定理的完整证明前，我们先补齐一个**绝对不能跳过、且绝不能用“复数取对数”蒙混过关**的纯分析引理！

#### 引理 38.1（复数指数极限与连乘望远镜引理）
1. **（连乘望远镜不等式）** 若复数 $a_1,\dots,a_n, b_1,\dots,b_n \in \mathbb{C}$ 满足 $|a_k| \le 1,\; |b_k| \le 1$（$\forall k = 1,\dots,n$），则
   $$\left|\prod_{k=1}^n a_k - \prod_{k=1}^n b_k\right| \;\le\; \sum_{k=1}^n |a_k - b_k|$$
2. **（复指数极限）** 若复数列 $\{z_n\}_{n=1}^\infty \subset \mathbb{C}$ 收敛于 $z \in \mathbb{C}$，则
   $$\lim_{n\to\infty} \left(1 + \frac{z_n}{n}\right)^n \;=\; e^z$$

**完整无跳步证明**：
1. 写望远镜裂项（逐项把 $a_k$ 替换成 $b_k$）：
   $$\prod_{k=1}^n a_k - \prod_{k=1}^n b_k \;=\; \sum_{j=1}^n \left(\prod_{k=1}^{j-1} a_k\right) (a_j - b_j) \left(\prod_{k=j+1}^n b_k\right)$$
   两边取复模并套用三角不等式，利用 $|a_k| \le 1$ 与 $|b_k| \le 1$ 立得 $\le \sum_{j=1}^n 1 \cdot |a_j - b_j| \cdot 1 = \sum_{j=1}^n |a_j - b_j|$！
2. 对每个 $n$，记 $M := \sup_{n \ge 1} |z_n| < \infty$（收敛复数列必有界）。因为实数 $e^{M/n} \ge 1$，把两项同时除以 $e^{M/n}$ 强行缩进单位圆盘：
   $$\left|\frac{1 + z_n/n}{e^{M/n}}\right| \;\le\; \frac{1 + M/n}{e^{M/n}} \;\le\; 1, \qquad \left|\frac{e^{z_n/n}}{e^{M/n}}\right| \;=\; e^{(\mathrm{Re}(z_n)-M)/n} \;\le\; 1$$
   套用 (1)（令 $a_k = \frac{1 + z_n/n}{e^{M/n}},\; b_k = \frac{e^{z_n/n}}{e^{M/n}}$），再两边乘以 $(e^{M/n})^n = e^M$：
   $$\left|\left(1 + \frac{z_n}{n}\right)^n - e^{z_n}\right| \;\le\; e^M \cdot n \cdot \left|e^{z_n/n} - \left(1 + \frac{z_n}{n}\right)\right|$$
   由复指数幂级数（Ch 05）得余项界（对 $|w| \le M/n \le 1$）：
   $$\left|e^w - (1 + w)\right| \;=\; \left|\sum_{m=2}^\infty \frac{w^m}{m!}\right| \;\le\; |w|^2 \sum_{m=2}^\infty \frac{1}{m!} \;=\; (e - 2)|w|^2 \;\le\; |w|^2$$
   代入 $w = z_n/n$ 得
   $$\left|\left(1 + \frac{z_n}{n}\right)^n - e^{z_n}\right| \;\le\; e^M \cdot n \cdot \frac{M^2}{n^2} \;=\; \frac{M^2 e^M}{n} \;\xrightarrow{n\to\infty}\; 0$$
   又因复指数函数 $w \mapsto e^w$ 连续且 $z_n \to z$，故 $e^{z_n} \to e^z$！由三角不等式立得 $\left(1 + \frac{z_n}{n}\right)^n \to e^z$！$\blacksquare$

> **💡 为什么这个证明如此珍贵？** 绝大多数简写教材在证 CLT 时顺手对复数特征函数写 $\ln \varphi(t/\sqrt{n})$，却回避了“复数对数是多值函数、分支割线在哪里、如何保证主值对数成立”的隐患。用引理 38.1 的**连乘望远镜不等式**，全程不取一次复对数，严谨到无懈可击！

---

#### 定理 38.7（Lindeberg-Lévy 经典中心极限定理，Central Limit Theorem, CLT）
设 $X_1, X_2, \dots$ 为独立同分布（i.i.d.）的随机变量列，具有有限期望 $\mathbb{E}[X_1] = \mu$ 和有限正方差 $0 < \mathrm{Var}(X_1) = \sigma^2 < \infty$。定义标准化部分和
$$Z_n \;:=\; \frac{S_n - n\mu}{\sigma\sqrt{n}} \;=\; \frac{\sqrt{n}(\bar{X}_n - \mu)}{\sigma}$$
则当 $n \to \infty$ 时，
$$Z_n \;\xrightarrow{d}\; Z \sim \mathcal{N}(0, 1)$$
即对一切实数 $x \in \mathbb{R}$（因标准正态 CDF $\Phi(x)$ 处处连续！），均有
$$\lim_{n\to\infty} P(Z_n \le x) \;=\; \Phi(x) \;=\; \frac{1}{\sqrt{2\pi}} \int_{-\infty}^x e^{-u^2/2}\,du$$

#### 完整无跳步特征函数证明
1. **标准化归约**：定义零均值、单位方差的 i.i.d. 随机变量
   $$Y_k \;:=\; \frac{X_k - \mu}{\sigma}, \qquad \mathbb{E}[Y_k] = 0,\quad \mathbb{E}[Y_k^2] = 1$$
   于是 $Z_n = \frac{1}{\sqrt{n}}\sum_{k=1}^n Y_k$。记 $Y_1$ 的特征函数为 $\varphi_Y(s) := \mathbb{E}[e^{isY_1}]$。
2. **二阶 Peano 泰勒展开**：由于 $\mathbb{E}[Y_1^2] = 1 < \infty$，由 **Ch 35 特征函数原点光滑度与泰勒展开定理**，在 $s \to 0$ 时有：
   $$\varphi_Y(s) \;=\; 1 + i\mathbb{E}[Y_1]\,s + \frac{i^2}{2}\mathbb{E}[Y_1^2]\,s^2 + o(s^2) \;=\; 1 - \frac{s^2}{2} + o(s^2)$$
   （若想再次自洽确认余项 $o(s^2)$：记 $R(u) := e^{iu} - (1 + iu - \frac{u^2}{2})$，利用 Ch 07 积分余项易证 $|R(u)| \le \min(u^2, \frac{|u|^3}{6})$，故 $\frac{|R(sY_1)|}{s^2} \le Y_1^2 \in L^1$ 且对每个固定 $Y_1$ 随 $s\to 0$ 趋于 $0$，套用 **Ch 33 控制收敛定理 DCT** 立即得 $\mathbb{E}[R(sY_1)]/s^2 \to 0$！）
3. **独立和特征函数乘积**：固定任意实数 $t \in \mathbb{R}$。由独立同分布的乘法性质（Ch 35）：
   $$\varphi_{Z_n}(t) \;=\; \mathbb{E}\!\left[\exp\!\left(it\cdot\frac{1}{\sqrt{n}}\sum_{k=1}^n Y_k\right)\right] \;=\; \prod_{k=1}^n \mathbb{E}\!\left[\exp\!\left(i\frac{t}{\sqrt{n}}Y_k\right)\right] \;=\; \left[\varphi_Y\!\left(\frac{t}{\sqrt{n}}\right)\right]^n$$
4. **代入二阶展开并应用引理 38.1**：将 $s = \frac{t}{\sqrt{n}} \to 0$ 代入第 2 步展开式：
   $$\varphi_Y\!\left(\frac{t}{\sqrt{n}}\right) \;=\; 1 - \frac{t^2}{2n} + o\!\left(\frac{t^2}{n}\right) \;=\; 1 + \frac{z_n}{n}$$
   其中记 $z_n := -\frac{t^2}{2} + n \cdot o\!\left(\frac{1}{n}\right)$，显然 $\lim_{n\to\infty} z_n = -\frac{t^2}{2} \in \mathbb{C}$！直接套用**引理 38.1(2)**：
   $$\lim_{n\to\infty} \varphi_{Z_n}(t) \;=\; \lim_{n\to\infty} \left(1 + \frac{z_n}{n}\right)^n \;=\; e^{-t^2/2}$$
5. **Lévy 连续性定理一锤定音**：极限函数 $\varphi(t) = e^{-t^2/2}$ 在 $t = 0$ 处显然连续，且正是标准正态分布 $\mathcal{N}(0, 1)$ 的特征函数（Ch 35 例题 35.1）。由 **定理 38.6（Lévy 连续性定理）** 立得
   $$Z_n \;\xrightarrow{d}\; \mathcal{N}(0, 1) \qquad \blacksquare$$

---

#### 推论 38.7（多维中心极限定理：Cramér-Wold 3 行秒证！）
设 $\mathbf{X}_1, \mathbf{X}_2, \dots \in \mathbb{R}^d$ 为 i.i.d. 随机向量，具有有限均值向量 $\boldsymbol{\mu} = \mathbb{E}[\mathbf{X}_1]$ 与有限协方差矩阵 $\boldsymbol{\Sigma} = \mathrm{Cov}(\mathbf{X}_1) \in \mathbb{S}_+^d$。则
$$\sqrt{n}\big(\bar{\mathbf{X}}_n - \boldsymbol{\mu}\big) \;\xrightarrow{d}\; \mathcal{N}(\mathbf{0}, \boldsymbol{\Sigma})$$

**证明（无缝联动 Ch 35 Cramér-Wold 装置！）**：
任取固定投影向量 $\mathbf{a} \in \mathbb{R}^d$，考察一维标量投影 $W_k := \mathbf{a}^\top(\mathbf{X}_k - \boldsymbol{\mu})$。显然 $W_1, W_2, \dots$ i.i.d.，均值为 $0$，方差为 $\mathrm{Var}(W_1) = \mathbf{a}^\top\boldsymbol{\Sigma}\mathbf{a}$。
- 若 $\mathbf{a}^\top\boldsymbol{\Sigma}\mathbf{a} > 0$，由一维 CLT（定理 38.7）立得 $\mathbf{a}^\top[\sqrt{n}(\bar{\mathbf{X}}_n - \boldsymbol{\mu})] = \frac{1}{\sqrt{n}}\sum_{k=1}^n W_k \xrightarrow{d} \mathcal{N}(0, \mathbf{a}^\top\boldsymbol{\Sigma}\mathbf{a})$；
- 若 $\mathbf{a}^\top\boldsymbol{\Sigma}\mathbf{a} = 0$，则 $W_k = 0$ a.s.，投影恒为 $0 \sim \mathcal{N}(0, 0)$，同样收敛！
注意到对 $\mathbf{Z} \sim \mathcal{N}(\mathbf{0}, \boldsymbol{\Sigma})$ 恰有 $\mathbf{a}^\top\mathbf{Z} \sim \mathcal{N}(0, \mathbf{a}^\top\boldsymbol{\Sigma}\mathbf{a})$（Ch 36）。因为这对**一切** $\mathbf{a} \in \mathbb{R}^d$ 均成立（等价于多维特征函数 $\varphi_{\sqrt{n}(\bar{\mathbf{X}}_n-\boldsymbol{\mu})}(\mathbf{a}) = \varphi_{\mathbf{a}^\top[\sqrt{n}(\bar{\mathbf{X}}_n-\boldsymbol{\mu})]}(1) \to e^{-\frac{1}{2}\mathbf{a}^\top\boldsymbol{\Sigma}\mathbf{a}}$），由多维 **Cramér-Wold 装置（Ch 35）** 与 Lévy 连续性定理即证！$\blacksquare$

---

#### 超越 i.i.d. 与渐近：Lindeberg-Feller CLT 与 Berry-Esseen 定量速率
科研论文中经常遇到**独立但不同分布**的和，或者需要知道“$n$ 究竟多大时正态近似才靠谱”，这里给出两大工业级核心定理：

1. **Lindeberg-Feller / Lyapunov CLT（无“巨无霸”条款）**：
   设 $X_1, X_2, \dots$ **独立但不必同分布**，均值 $\mu_k$、方差 $\sigma_k^2 > 0$，总方差 $B_n^2 := \sum_{k=1}^n \sigma_k^2$。只要没有单个变量独占总方差（即**Lindeberg 条件**：对任意 $\varepsilon > 0$，
   $$\lim_{n\to\infty} \frac{1}{B_n^2} \sum_{k=1}^n \mathbb{E}\!\left[(X_k - \mu_k)^2\,\mathbf{1}_{\{|X_k - \mu_k| > \varepsilon B_n\}}\right] \;=\; 0$$
   或其更易验证的充分条件——**Lyapunov 条件**：存在 $\delta > 0$ 使 $\frac{1}{B_n^{2+\delta}}\sum_{k=1}^n \mathbb{E}[|X_k - \mu_k|^{2+\delta}] \to 0$），就依然有 $\frac{1}{B_n}\sum_{k=1}^n (X_k - \mu_k) \xrightarrow{d} \mathcal{N}(0, 1)$！
   *反例直觉*：若取权重按几何级数狂跌的独立和 $\sum_{k=1}^n 2^{-k} R_k$（$R_k \sim \mathrm{Rademacher}(\pm 1)$），第一项 $2^{-1}R_1$ 一家就吃掉了总方差 $\frac{1}{3}$ 中的 $\frac{1}{4}$（占 $75\%$！），严重违背 Lindeberg 条件——它在练习 6 中将被实证收敛到**均匀分布 $\mathrm{Unif}(-1, 1)$**，绝非正态！

2. **Berry-Esseen 定理（CLT 的精确收敛速率！）**：
   设 $X_1, \dots, X_n$ i.i.d.，均值 $\mu$、方差 $\sigma^2 > 0$，且**三阶绝对中心矩有限** $\rho := \mathbb{E}[|X_1 - \mu|^3] < \infty$。则对一切 $n \ge 1$，标准化和 $Z_n = \frac{S_n - n\mu}{\sigma\sqrt{n}}$ 的真实 CDF 与标准正态 $\Phi(x)$ 的最大全局偏差受控于：
   $$\sup_{x \in \mathbb{R}} \big|F_{Z_n}(x) - \Phi(x)\big| \;\le\; C \cdot \frac{\rho}{\sigma^3 \sqrt{n}}$$
   其中绝对常数已由 Shevtsova (2011) 精进至 $C \le \mathbf{0.4748}$！
   - **深刻洞见**：CLT 的普遍收敛速度是 **$O(n^{-1/2})$**，而比例系数由无量纲偏斜/重尾因子 $\rho/\sigma^3$ 控制：越偏态的分布（如 $\mathrm{Bernoulli}(0.05)$，$\rho/\sigma^3 \approx 4.15$）比对称分布需要多出几倍甚至几十倍的样本才能逼近钟形！（更神奇的是，对偏度为 $0$ 的连续对称分布如 $\mathrm{Unif}(-1,1)$，Edgeworth 展开的 $O(n^{-1/2})$ 主误差项因三阶中心矩为 $0$ 而抵消，实际误差飙升至 **$O(n^{-1})$**——见图 2(b) 的精准实证！）

---

### 4.6 渐近推演三大瑞士军刀：连续映射、Slutsky 与 Delta 方法

在推演复杂统计量与算法渐近性质时，下面三大定理几乎每篇理论论文都会反复出场。

#### 定理 38.8（连续映射定理，Continuous Mapping Theorem, CMT）
设随机向量列 $\mathbf{X}_n, \mathbf{X} \in \mathbb{R}^d$，函数 $\mathbf{g}: \mathbb{R}^d \to \mathbb{R}^k$ 的不连续点集记为 $D_{\mathbf{g}}$。若 **$P(\mathbf{X} \in D_{\mathbf{g}}) = 0$**（特别地，若 $\mathbf{g}$ 处处连续，此条件自动满足！），则：
1. $\mathbf{X}_n \xrightarrow{\text{a.s.}} \mathbf{X} \implies \mathbf{g}(\mathbf{X}_n) \xrightarrow{\text{a.s.}} \mathbf{g}(\mathbf{X})$；
2. $\mathbf{X}_n \xrightarrow{P} \mathbf{X} \implies \mathbf{g}(\mathbf{X}_n) \xrightarrow{P} \mathbf{g}(\mathbf{X})$；
3. $\mathbf{X}_n \xrightarrow{d} \mathbf{X} \implies \mathbf{g}(\mathbf{X}_n) \xrightarrow{d} \mathbf{g}(\mathbf{X})$。

#### 完整无跳步证明（这里证遍 (1)(2)，并在 $\mathbf{g}$ 连续时秒证 (3)）
- **证 (1)（a.s.）**：记好事件 $E := \{\omega : \lim \mathbf{X}_n(\omega) = \mathbf{X}(\omega)\} \cap \{\omega : \mathbf{X}(\omega) \notin D_{\mathbf{g}}\}$。因为两个事件概率皆为 $1$，交集概率 $P(E) = 1$。对任意 $\omega \in E$，因 $\mathbf{g}$ 在 $\mathbf{X}(\omega)$ 处连续，由连续函数的序列刻画（Ch 06 Heine 归结定理）立得 $\lim \mathbf{g}(\mathbf{X}_n(\omega)) = \mathbf{g}(\mathbf{X}(\omega))$！
- **证 (2)（依概率，利用子列技巧避开一致连续性烦恼！）**：
  先证一个极其通用的**子列判别引理**：$\mathbf{Y}_n \xrightarrow{P} \mathbf{Y} \iff$ **$\{\mathbf{Y}_n\}$ 的任意子列 $\{\mathbf{Y}_{n_j}\}$ 中，都能再抽出一条子子列 $\{\mathbf{Y}_{n_{j_\ell}}\}$ 几乎必然收敛于 $\mathbf{Y}$！**
  - “$\Longrightarrow$”：若 $\mathbf{Y}_n \xrightarrow{P} \mathbf{Y}$，则任意子列也依概率收敛，由 Riesz 定理 38.1(5) 立得 a.s. 子子列；
  - “$\Longleftarrow$”：反证。若 $\mathbf{Y}_n \not\xrightarrow{P} \mathbf{Y}$，则存在 $\varepsilon, \eta > 0$ 与子列 $n_j$ 使 $P(\|\mathbf{Y}_{n_j} - \mathbf{Y}\| > \varepsilon) \ge \eta$ 对一切 $j$ 成立。该子列的任意子子列依然满足该下界，故不可能依概率收敛，更不可能 a.s. 收敛（由定理 38.1(1)），矛盾！
  现在 2 行秒杀 (2)：任取 $\{\mathbf{g}(\mathbf{X}_n)\}$ 的子列 $\{\mathbf{g}(\mathbf{X}_{n_j})\}$。因 $\mathbf{X}_{n_j} \xrightarrow{P} \mathbf{X}$，由 Riesz 定理抽出子子列 $\mathbf{X}_{n_{j_\ell}} \xrightarrow{\text{a.s.}} \mathbf{X}$；套用刚证好的 (1) 得 $\mathbf{g}(\mathbf{X}_{n_{j_\ell}}) \xrightarrow{\text{a.s.}} \mathbf{g}(\mathbf{X})$；由子列判别引理立得 $\mathbf{g}(\mathbf{X}_n) \xrightarrow{P} \mathbf{g}(\mathbf{X})$！
- **证 (3)（$\mathbf{g}$ 连续时借 Portmanteau 1 行秒证）**：任取有界连续函数 $h \in C_b(\mathbb{R}^k)$，则复合函数 $h \circ \mathbf{g} \in C_b(\mathbb{R}^d)$ 同样有界连续！因 $\mathbf{X}_n \xrightarrow{d} \mathbf{X}$，直接得 $\mathbb{E}[h(\mathbf{g}(\mathbf{X}_n))] = \mathbb{E}[(h\circ\mathbf{g})(\mathbf{X}_n)] \to \mathbb{E}[(h\circ\mathbf{g})(\mathbf{X})] = \mathbb{E}[h(\mathbf{g}(\mathbf{X}))]$，即 $\mathbf{g}(\mathbf{X}_n) \xrightarrow{d} \mathbf{g}(\mathbf{X})$！$\blacksquare$

---

#### 定理 38.9（Slutsky 定理，Slutsky's Theorem）
设 $X_n \xrightarrow{d} X$，且 **$Y_n \xrightarrow{P} c$（$c \in \mathbb{R}$ 为确定常数！）**，则：
1. **联合依分布收敛**：$(X_n, Y_n)^\top \xrightarrow{d} (X, c)^\top$；
2. **$X_n + Y_n \xrightarrow{d} X + c$**；
3. **$Y_n X_n \xrightarrow{d} c X$**；
4. 若 $c \neq 0$，则 **$\dfrac{X_n}{Y_n} \xrightarrow{d} \dfrac{X}{c}$**。

#### 完整无跳步证明
只要证出第 (1) 条，第 (2)(3)(4) 条只需对连续函数（或除 $y=0$ 处外连续，因 $P(c=0)=0$！）$(x, y) \mapsto x+y,\; xy,\; x/y$ 套用**连续映射定理（定理 38.8(3)）** 瞬间全盘秒杀！

为了证 (1)，我们先证一个同样极高频的**收敛等价引理（Converging Together Lemma）**：
> **引理 38.2**：若 $\mathbf{U}_n \xrightarrow{d} \mathbf{U}$ 且 $\|\mathbf{V}_n - \mathbf{U}_n\|_2 \xrightarrow{P} 0$，则 $\mathbf{V}_n \xrightarrow{d} \mathbf{U}$！

- **证明引理 38.2**：任取有界 Lipschitz 连续函数 $h: \mathbb{R}^m \to \mathbb{R}$（设 $|h(\mathbf{u})| \le M$，且 $|h(\mathbf{v}) - h(\mathbf{u})| \le L\|\mathbf{v} - \mathbf{u}\|_2$；由 Portmanteau 定理，检验所有有界 Lipschitz 函数的期望收敛已足以刻画依分布收敛——事实上之前构造的斜坡指示函数 $g_\delta^\pm$ 本身就是 $1/\delta$-Lipschitz 的！）。对任意 $\varepsilon > 0$，把期望差按 $\|\mathbf{V}_n - \mathbf{U}_n\|_2$ 是否大于 $\varepsilon$ 拆分：
  $$\big|\mathbb{E}[h(\mathbf{V}_n)] - \mathbb{E}[h(\mathbf{U}_n)]\big| \;\le\; \mathbb{E}\big[|h(\mathbf{V}_n) - h(\mathbf{U}_n)|\big] \;\le\; L\varepsilon + 2M \cdot P(\|\mathbf{V}_n - \mathbf{U}_n\|_2 > \varepsilon)$$
  先令 $n \to \infty$，因 $P(\|\mathbf{V}_n - \mathbf{U}_n\|_2 > \varepsilon) \to 0$，得 $\limsup_{n\to\infty} |\mathbb{E}[h(\mathbf{V}_n)] - \mathbb{E}[h(\mathbf{U}_n)]| \le L\varepsilon$；再令 $\varepsilon \downarrow 0$ 即得 $\mathbb{E}[h(\mathbf{V}_n)] - \mathbb{E}[h(\mathbf{U}_n)] \to 0$。结合 $\mathbb{E}[h(\mathbf{U}_n)] \to \mathbb{E}[h(\mathbf{U})]$，立得 $\mathbb{E}[h(\mathbf{V}_n)] \to \mathbb{E}[h(\mathbf{U})]$，即 $\mathbf{V}_n \xrightarrow{d} \mathbf{U}$！
- **2 行完成 Slutsky (1)**：令 $\mathbf{U}_n := (X_n, c)^\top$，$\mathbf{V}_n := (X_n, Y_n)^\top$。
  - 首先，对任意有界连续函数 $h(x, y)$，一元函数 $\tilde{h}(x) := h(x, c)$ 有界连续，因 $X_n \xrightarrow{d} X$ 得 $\mathbb{E}[h(X_n, c)] \to \mathbb{E}[h(X, c)]$，即 $\mathbf{U}_n = (X_n, c)^\top \xrightarrow{d} (X, c)^\top$；
  - 其次，$\|\mathbf{V}_n - \mathbf{U}_n\|_2 = |Y_n - c| \xrightarrow{P} 0$！
  直接套用引理 38.2，立得 $(X_n, Y_n)^\top \xrightarrow{d} (X, c)^\top$！$\blacksquare$

> **⚠️ 易错陷阱：如果 $Y_n \xrightarrow{d} Y$（不是常数！），Slutsky 定理彻底失效！**
> 反例极其简单：设 $X \sim \mathcal{N}(0, 1)$，取 $X_n \equiv X$，而 $Y_n := (-1)^n X$。因为对称性，显然 $X_n \xrightarrow{d} \mathcal{N}(0,1)$ 且 $Y_n \xrightarrow{d} \mathcal{N}(0,1)$。可是看它们的和：
> $$X_n + Y_n \;=\; \begin{cases} 2X \sim \mathcal{N}(0, 4), & n \text{ 为偶数} \\ 0, & n \text{ 为奇数} \end{cases}$$
> 奇数项和偶数项在不同分布之间剧烈反复横跳，根本不依分布收敛！只有当 $Y_n$ 收敛于**确定常数 $c$** 时，$(X_n, Y_n)$ 的联合耦合结构才会被彻底“锁死”，不会出现神秘相关性捣乱！

---

#### 定理 38.10（Delta 方法——一阶、二阶与多维完整版）
Delta 方法的本质极为透彻：**把微积分里的局部泰勒线性化（Ch 07 & Ch 20）直接套在依分布收敛的渐近正态随机变量上！**

1. **（一维一阶 Delta 方法）** 设序列 $\{T_n\}$、常数 $\theta \in \mathbb{R}$ 与发散正数列 $a_n \to \infty$（最常见为 $a_n = \sqrt{n}$）满足
   $$a_n (T_n - \theta) \;\xrightarrow{d}\; Z$$
   （特别地，当 $Z \sim \mathcal{N}(0, \sigma^2)$ 时为渐近正态）。若函数 $g: \mathbb{R} \to \mathbb{R}$ 在点 $\theta$ 处**可微**，则
   $$a_n \big(g(T_n) - g(\theta)\big) \;\xrightarrow{d}\; g'(\theta)\,Z$$
   特别当 $Z \sim \mathcal{N}(0, \sigma^2)$ 时，$a_n(g(T_n) - g(\theta)) \xrightarrow{d} \mathcal{N}\!\big(0,\; [g'(\theta)]^2 \sigma^2\big)$！

2. **（一维二阶 Delta 方法——处理 $g'(\theta) = 0$ 的退化相变！）** 若上述条件中 $g'(\theta) = 0$，且 $g$ 在 $\theta$ 处**二阶可微**（$g''(\theta) \neq 0$），则一阶项退化为 $0$，需将放大倍率平方为 **$a_n^2$**：
   $$a_n^2 \big(g(T_n) - g(\theta)\big) \;\xrightarrow{d}\; \frac{1}{2} g''(\theta)\,Z^2$$
   特别当 $a_n = \sqrt{n}$ 且 $Z \sim \mathcal{N}(0, \sigma^2)$ 时，$n\big(g(T_n) - g(\theta)\big) \xrightarrow{d} \frac{1}{2}g''(\theta)\sigma^2 \chi_1^2$（缩放卡方分布！）。

3. **（多维 Delta 方法）** 设随机向量 $\mathbf{T}_n \in \mathbb{R}^d$ 满足 $\sqrt{n}(\mathbf{T}_n - \boldsymbol{\theta}) \xrightarrow{d} \mathcal{N}(\mathbf{0}, \boldsymbol{\Sigma})$，且映射 $\mathbf{g}: \mathbb{R}^d \to \mathbb{R}^k$ 在 $\boldsymbol{\theta}$ 处 **Fréchet 可微**，雅可比矩阵为 $\mathbf{J}_{\mathbf{g}}(\boldsymbol{\theta}) \in \mathbb{R}^{k \times d}$。则
   $$\sqrt{n}\big(\mathbf{g}(\mathbf{T}_n) - \mathbf{g}(\boldsymbol{\theta})\big) \;\xrightarrow{d}\; \mathcal{N}\!\Big(\mathbf{0},\; \mathbf{J}_{\mathbf{g}}(\boldsymbol{\theta})\,\boldsymbol{\Sigma}\,\mathbf{J}_{\mathbf{g}}(\boldsymbol{\theta})^\top\Big)$$

#### 完整无跳步证明（Carathéodory 分解 + CMT + Slutsky，全程零除零漏洞！）
- **证 (1)（一阶 Delta）**：
  - **第一步（证 $T_n \xrightarrow{P} \theta$）**：把差值写成 $T_n - \theta = \frac{1}{a_n} \cdot [a_n(T_n - \theta)]$。因 $\frac{1}{a_n} \to 0$（常数）且 $a_n(T_n - \theta) \xrightarrow{d} Z$，由 **Slutsky 定理（定理 38.9(3)）** 立得 $T_n - \theta \xrightarrow{d} 0 \cdot Z = 0$；再由**常数极限逆袭（定理 38.1(4)）** 得 $T_n \xrightarrow{P} \theta$！
  - **第二步（Ch 07 Carathéodory 导数分解）**：因为 $g$ 在 $\theta$ 处可微，定义余项函数
    $$R(x) \;:=\; \begin{cases} \dfrac{g(x) - g(\theta)}{x - \theta} - g'(\theta), & x \neq \theta \\[6pt] 0, & x = \theta \end{cases}$$
    由导数定义知 $\lim_{x\to\theta} R(x) = 0 = R(\theta)$，即 $R(x)$ 在点 $\theta$ 处**连续**！且对一切 $x \in \mathbb{R}$（包括 $x=\theta$，绝无除零漏洞！）恒成立精确等式：
    $$g(x) - g(\theta) \;=\; \big(g'(\theta) + R(x)\big)(x - \theta)$$
  - **第三步（CMT + Slutsky 收网）**：令 $x = T_n$ 并两边乘以 $a_n$：
    $$a_n\big(g(T_n) - g(\theta)\big) \;=\; \big(g'(\theta) + R(T_n)\big) \cdot a_n(T_n - \theta)$$
    因 $T_n \xrightarrow{P} \theta$ 且 $R$ 在 $\theta$ 处连续（$P(\theta \in D_R) = 0$），由 **连续映射定理（定理 38.8(2)）** 得 $R(T_n) \xrightarrow{P} R(\theta) = 0$，从而 $g'(\theta) + R(T_n) \xrightarrow{P} g'(\theta)$（常数！）。最后对乘积套用 **Slutsky 定理（定理 38.9(3)）** 立得
    $$a_n\big(g(T_n) - g(\theta)\big) \;\xrightarrow{d}\; g'(\theta)\,Z \qquad \blacksquare$$

- **证 (2)（二阶 Delta）**：
  因为 $g'(\theta) = 0$ 且 $g''(\theta)$ 存在，由 **Ch 07 二阶 Peano 泰勒定理**，定义在 $\theta$ 处连续且 $R_2(\theta) = 0$ 的余项函数 $R_2(x) := \frac{g(x) - g(\theta)}{(x - \theta)^2} - \frac{1}{2}g''(\theta)$（$x \neq \theta$），对一切 $x \in \mathbb{R}$ 恒有：
  $$a_n^2\big(g(T_n) - g(\theta)\big) \;=\; \left(\frac{1}{2}g''(\theta) + R_2(T_n)\right) \cdot \big[a_n(T_n - \theta)\big]^2$$
  由连续映射定理得 $\big[a_n(T_n - \theta)\big]^2 \xrightarrow{d} Z^2$ 且 $R_2(T_n) \xrightarrow{P} 0$，套用 Slutsky 定理立得 $a_n^2(g(T_n)-g(\theta)) \xrightarrow{d} \frac{1}{2}g''(\theta)Z^2$！$\blacksquare$

- **证 (3)（多维 Delta）**：
  由 Ch 20 Fréchet 可微定义，$\mathbf{g}(\mathbf{x}) - \mathbf{g}(\boldsymbol{\theta}) = \mathbf{J}_{\mathbf{g}}(\boldsymbol{\theta})(\mathbf{x} - \boldsymbol{\theta}) + \mathbf{r}(\mathbf{x})\|\mathbf{x} - \boldsymbol{\theta}\|_2$，其中向量函数 $\mathbf{r}(\mathbf{x})$ 在 $\boldsymbol{\theta}$ 处连续且 $\mathbf{r}(\boldsymbol{\theta}) = \mathbf{0}$。两边乘 $\sqrt{n}$ 并代入 $\mathbf{T}_n$：
  $$\sqrt{n}\big(\mathbf{g}(\mathbf{T}_n) - \mathbf{g}(\boldsymbol{\theta})\big) \;=\; \mathbf{J}_{\mathbf{g}}(\boldsymbol{\theta})\big[\sqrt{n}(\mathbf{T}_n - \boldsymbol{\theta})\big] + \mathbf{r}(\mathbf{T}_n)\cdot\big\|\sqrt{n}(\mathbf{T}_n - \boldsymbol{\theta})\big\|_2$$
  第一项由 CMT（线性映射连续！）依分布收敛于 $\mathbf{J}_{\mathbf{g}}(\boldsymbol{\theta})\mathbf{Z} \sim \mathcal{N}(\mathbf{0}, \mathbf{J}_{\mathbf{g}}(\boldsymbol{\theta})\boldsymbol{\Sigma}\mathbf{J}_{\mathbf{g}}(\boldsymbol{\theta})^\top)$；第二项中 $\mathbf{r}(\mathbf{T}_n) \xrightarrow{P} \mathbf{0}$ 而 $\|\sqrt{n}(\mathbf{T}_n - \boldsymbol{\theta})\|_2 \xrightarrow{d} \|\mathbf{Z}\|_2$，由 Slutsky 定理第二项依概率收敛于 $\mathbf{0}$！再由**引理 38.2（收敛等价引理）** 立得证！$\blacksquare$

---

## 5. 经典手算例题精讲（Worked Examples）

### 例题 38.1（四种收敛模式与 Borel-Cantelli 排雷相图实战）
给定参数 $\alpha \in \mathbb{R},\; \beta > 0$，对比以下两列具有**完全相同的边缘分布**的随机变量列：
- **序列 A（同一均匀变量驱动的嵌套尖峰）**：设 $U \sim \mathrm{Unif}(0, 1)$，定义 $X_n := n^\alpha \mathbf{1}_{(0, n^{-\beta}]}(U)$；
- **序列 B（相互独立的稀疏尖峰）**：设 $B_1, B_2, \dots$ **相互独立**且 $B_n \sim \mathrm{Bernoulli}(n^{-\beta})$，定义 $Y_n := n^\alpha B_n$。

请对两列变量分别彻底求明参数 $(\alpha, \beta)$ 的精确充要范围，使得收敛于 $0$ 在以下意义下成立：(1) 依概率（$P$）；(2) $L^p$ 收敛（$p \ge 1$）；(3) 几乎必然收敛（a.s.）。

#### 完整手推解答
先注意：对每个固定 $n$，$X_n$ 与 $Y_n$ 的**单变量边缘分布完全相同**（均以概率 $n^{-\beta}$ 取 $n^\alpha$，以概率 $1 - n^{-\beta}$ 取 $0$），因此只依赖单个 $n$ 边缘分布的**依概率收敛**与 **$L^p$ 收敛**结论对序列 A、B 完全一致！

1. **依概率收敛（$P$）**：
   任取 $\varepsilon > 0$。无论 $\alpha$ 取正、零还是负：
   - 若 $\alpha < 0$，则 $n^\alpha \to 0$，只要 $n$ 足够大便有 $|X_n| \le n^\alpha < \varepsilon$ 处处成立，故 $P(|X_n| > \varepsilon) = 0 \to 0$；
   - 若 $\alpha \ge 0$，只要 $n^\alpha > \varepsilon$ 就有 $\{|X_n| > \varepsilon\} = \{X_n = n^\alpha\}$，故 $P(|X_n| > \varepsilon) = n^{-\beta} \xrightarrow{n\to\infty} 0$（因为 $\beta > 0$！）。
   **结论 (1)**：对**所有** $\alpha \in \mathbb{R},\; \beta > 0$，序列 A、B 均满足 **$X_n \xrightarrow{P} 0$ 与 $Y_n \xrightarrow{P} 0$**（振幅涨得再疯狂，只要出轨概率趋于 $0$，依概率收敛毫不在乎！）。

2. **$L^p$ 收敛（$p \ge 1$）**：
   直接计算 $p$ 阶绝对矩：
   $$\mathbb{E}\big[|X_n|^p\big] \;=\; \mathbb{E}\big[|Y_n|^p\big] \;=\; (n^\alpha)^p \cdot n^{-\beta} \;=\; n^{p\alpha - \beta}$$
   该幂函数趋于 $0$ 当且仅当指数严格为负：$p\alpha - \beta < 0 \iff \beta > p\alpha$！
   **结论 (2)**：序列 A、B 满足 **$L^p$ 收敛于 $0 \iff \beta > p\alpha$**（特别地，$L^1$ 边界是直线 $\beta = \alpha$，$L^2$ 边界是直线 $\beta = 2\alpha$，见图 1(b)！）。

3. **几乎必然收敛（a.s.）——联合分布的戏剧性分水岭！**
   - **序列 A（嵌套单调）**：对任意固定的 $\omega \in (0, 1)$，因 $\beta > 0$，必存在 $N(\omega) > \omega^{-1/\beta}$，使得对一切 $n \ge N(\omega)$ 均有 $n^{-\beta} < \omega$，于是 $X_n(\omega) = 0$！因此无论 $\beta$ 多小（哪怕 $\beta = 0.01$！），**序列 A 永远满足 $X_n \xrightarrow{\text{a.s.}} 0$**！
   - **序列 B（相互独立）**：需要分 $\alpha < 0$ 与 $\alpha \ge 0$ 讨论！
     - 若 $\alpha < 0$，因 $|Y_n(\omega)| \le n^\alpha \to 0$ 对一切 $\omega$ 确定性成立，故恒有 $Y_n \xrightarrow{\text{a.s.}} 0$；
     - 若 **$\alpha \ge 0$**，只要 $\varepsilon \in (0, 1)$（当 $n \ge 1$ 时 $n^\alpha \ge 1 > \varepsilon$），便有 $\{|Y_n| > \varepsilon\} = \{B_n = 1\}$，且 $P(B_n = 1) = n^{-\beta}$。回忆 Ch 05 的 $p$-级数分水岭 $\sum_{n=1}^\infty n^{-\beta}$：
       - 当 **$\beta > 1$** 时，$\sum_{n=1}^\infty P(B_n = 1) = \sum_{n=1}^\infty n^{-\beta} < \infty$，由**第一 Borel-Cantelli 引理（定理 38.2）** 立得 $P(B_n = 1\ \text{i.o.}) = 0$，从而对几乎每个 $\omega$，$B_n(\omega)$ 最终恒为 $0$，即 **$Y_n \xrightarrow{\text{a.s.}} 0$**！
       - 当 **$0 < \beta \le 1$** 时，$\sum_{n=1}^\infty P(B_n = 1) = \infty$，因为 $\{B_n\}$ **相互独立**，由**第二 Borel-Cantelli 引理（定理 38.3）** 立得 $P(B_n = 1\ \text{i.o.}) = 1$！于是几乎每条轨道上无穷次出现 $Y_n(\omega) = n^\alpha \ge 1$，故 **$Y_n$ 几乎必然不收敛于 $0$**！

> **💡 例题 38.1 的核心启示**：序列 A 和 B 在任意时刻 $n$ 的边缘分布一模一样，却一个“永远 a.s. 收敛”，一个在 $\alpha \ge 0, \beta \le 1$ 区域“几乎必然发散”！这彻底印证了：**依分布/依概率/$L^p$ 只看单步边缘分布，唯有几乎必然收敛真正感知跨时间的联合依赖结构！** 看着图 1(b) 的 $(\alpha, \beta)$ 相图，你一秒就能信手拈来任意一对收敛模式的反例点！

---

### 例题 38.2（Slutsky 定理核心实战：未知方差下学生化均值的渐近正态性）
设 $X_1, X_2, \dots, X_n$ 为来自**任意分布**（不必是正态分布！）的 i.i.d. 随机变量，具有未知期望 $\mu \in \mathbb{R}$ 与未知有限正方差 $\sigma^2 \in (0, \infty)$。定义样本均值 $\bar{X}_n = \frac{1}{n}\sum_{i=1}^n X_i$ 与无偏样本方差
$$S_n^2 \;:=\; \frac{1}{n - 1} \sum_{i=1}^n (X_i - \bar{X}_n)^2$$
请零跳步证明：
1. 样本标准差 $S_n := \sqrt{S_n^2}$ 是真实标准差 $\sigma$ 的强相合估计量：$S_n \xrightarrow{\text{a.s.}} \sigma$（从而 $S_n \xrightarrow{P} \sigma$）；
2. 用 $S_n$ 替换未知真实标准差 $\sigma$ 后，**学生化样本均值**依然渐近服从标准正态分布：
   $$T_n \;:=\; \frac{\sqrt{n}(\bar{X}_n - \mu)}{S_n} \;\xrightarrow{d}\; \mathcal{N}(0, 1)$$

#### 完整手推解答
1. **证明 $S_n \xrightarrow{\text{a.s.}} \sigma$**：
   先展开平方和（熟悉的平方均值减均值平方恒等式）：
   $$\sum_{i=1}^n (X_i - \bar{X}_n)^2 \;=\; \sum_{i=1}^n X_i^2 - 2\bar{X}_n \sum_{i=1}^n X_i + n\bar{X}_n^2 \;=\; \sum_{i=1}^n X_i^2 - n\bar{X}_n^2$$
   两边除以 $n - 1$，并写成乘积形式：
   $$S_n^2 \;=\; \frac{n}{n - 1} \left(\frac{1}{n}\sum_{i=1}^n X_i^2 - \bar{X}_n^2\right)$$
   - 因为 $\mathbb{E}[X_1^2] = \sigma^2 + \mu^2 < \infty$，对 i.i.d. 序列 $\{X_i^2\}$ 应用 **Kolmogorov SLLN（定理 38.5B）** 得 $\frac{1}{n}\sum_{i=1}^n X_i^2 \xrightarrow{\text{a.s.}} \mathbb{E}[X_1^2] = \sigma^2 + \mu^2$；
   - 又由 $\mathbb{E}[|X_1|] \le \sqrt{\mathbb{E}[X_1^2]} < \infty$，应用 SLLN 得 $\bar{X}_n \xrightarrow{\text{a.s.}} \mu$，由 **CMT（定理 38.8(1)）** 对连续函数 $x \mapsto x^2$ 得 $\bar{X}_n^2 \xrightarrow{\text{a.s.}} \mu^2$；
   - 结合确定系数 $\frac{n}{n-1} \to 1$ 与连续算术运算（a.s. 收敛集的有限交仍概率为 $1$），立得
     $$S_n^2 \;\xrightarrow{\text{a.s.}}\; 1 \cdot \big((\sigma^2 + \mu^2) - \mu^2\big) \;=\; \sigma^2$$
   - 最后对 $[0, \infty)$ 上的连续函数 $u \mapsto \sqrt{u}$ 再用一次 **CMT（定理 38.8(1)）**，得 $S_n = \sqrt{S_n^2} \xrightarrow{\text{a.s.}} \sqrt{\sigma^2} = \sigma$；由定理 38.1(1) 立得 $S_n \xrightarrow{P} \sigma$！

2. **证明 $T_n \xrightarrow{d} \mathcal{N}(0, 1)$**：
   将 $T_n$ 精确拆解为已知 $\sigma$ 的标准 CLT 项与比值扰动项之商：
   $$T_n \;=\; \frac{\sqrt{n}(\bar{X}_n - \mu) / \sigma}{S_n / \sigma} \;=\; \frac{Z_n}{Y_n}$$
   其中：
   - 分子 $Z_n := \frac{\sqrt{n}(\bar{X}_n - \mu)}{\sigma} \xrightarrow{d} \mathcal{N}(0, 1)$（由**经典 CLT 定理 38.7**！）；
   - 分母 $Y_n := \frac{S_n}{\sigma} \xrightarrow{P} \frac{\sigma}{\sigma} = 1 \neq 0$（确定非零常数！）。
   直接套用 **Slutsky 定理（定理 38.9(4)）**，立得
   $$T_n \;=\; \frac{Z_n}{Y_n} \;\xrightarrow{d}\; \frac{\mathcal{N}(0, 1)}{1} \;=\; \mathcal{N}(0, 1) \qquad \blacksquare$$

*(这就是为什么当样本量较大时，即使总体高度偏态如 $\mathrm{Exp}(1)$ 且方差完全未知，用样本标准差构造的渐近正态区间依然精准无比——图 2(c) 将在 $n=500$ 下给出实测 KS 偏差仅 `0.0143` 的惊艳验证！)*

---

### 例题 38.3（一阶 Delta 稳定方差变换与二阶 Delta 卡方相变）
**(a)（一阶 Delta：Logit 与 Fisher 反正弦稳定方差变换）**
设 $X_1, \dots, X_n \stackrel{\text{i.i.d.}}{\sim} \mathrm{Bernoulli}(p)$（$0 < p < 1$），样本比例 $\hat{p}_n := \bar{X}_n$。
1. 推导对数几率（Logit）变换 $g_1(\hat{p}_n) := \ln\dfrac{\hat{p}_n}{1 - \hat{p}_n}$ 的渐近分布；
2. 求一个单调递增光滑函数 $g_2(p)$，使得 $\sqrt{n}\big(g_2(\hat{p}_n) - g_2(p)\big)$ 的渐近方差**完全不依赖未知参数 $p$**（恒等于 $1$）！

**(b)（二阶 Delta 退化相变）**
设 $X_1, \dots, X_n$ i.i.d.，期望 $\mu$、方差 $\sigma^2 > 0$，考察平方函数 $h(x) = x^2$ 作用在样本均值 $\bar{X}_n$ 上：分别求 $\mu \neq 0$ 与 $\mu = 0$ 时 $\bar{X}_n^2 - \mu^2$ 在正确缩放倍率下的非退化极限分布！

#### 完整手推解答
**解答 (a)**：
因为 $\mathbb{E}[X_1] = p,\; \mathrm{Var}(X_1) = p(1 - p) > 0$，由经典 CLT（定理 38.7）有
$$\sqrt{n}(\hat{p}_n - p) \;\xrightarrow{d}\; \mathcal{N}\!\big(0,\; p(1 - p)\big)$$
1. **Logit 变换**：对 $g_1(p) = \ln p - \ln(1 - p)$ 求导：
   $$g_1'(p) \;=\; \frac{1}{p} + \frac{1}{1 - p} \;=\; \frac{1}{p(1 - p)}$$
   代入**一维一阶 Delta 方法（定理 38.10(1)）**，渐近方差为
   $$\big[g_1'(p)\big]^2 \cdot p(1 - p) \;=\; \frac{1}{p^2(1 - p)^2} \cdot p(1 - p) \;=\; \frac{1}{p(1 - p)}$$
   故 $\sqrt{n}\!\left(\ln\frac{\hat{p}_n}{1-\hat{p}_n} - \ln\frac{p}{1-p}\right) \xrightarrow{d} \mathcal{N}\!\left(0,\; \frac{1}{p(1-p)}\right)$！
2. **寻找稳定方差变换（解一阶可分离 ODE，呼应 Ch 24！）**：
   我们要渐近方差 $[g_2'(p)]^2 \cdot p(1 - p) \equiv 1$，取正根得
   $$g_2'(p) \;=\; \frac{1}{\sqrt{p(1 - p)}}$$
   作换元 $u = \sqrt{p}$（则 $p = u^2,\; dp = 2u\,du$）：
   $$g_2(p) \;=\; \int \frac{dp}{\sqrt{p(1 - p)}} \;=\; \int \frac{2u\,du}{u\sqrt{1 - u^2}} \;=\; \int \frac{2\,du}{\sqrt{1 - u^2}} \;=\; 2\arcsin\sqrt{p}$$
   这就是大名鼎鼎的 **Fisher 反正弦稳定方差变换**！由一阶 Delta 方法，无论真实参数 $p \in (0, 1)$ 等于 $0.10$、$0.50$ 还是 $0.85$，统统满足
   $$\sqrt{n}\big(2\arcsin\sqrt{\hat{p}_n} - 2\arcsin\sqrt{p}\big) \;\xrightarrow{d}\; \mathcal{N}(0, 1)$$

**解答 (b)**：
由 CLT 得 $\sqrt{n}(\bar{X}_n - \mu) \xrightarrow{d} Z \sim \mathcal{N}(0, \sigma^2)$。对 $h(x) = x^2$ 求导：$h'(x) = 2x,\; h''(x) = 2$。
- **情形一（$\mu \neq 0$，一阶未退化）**：$h'(\mu) = 2\mu \neq 0$，直接套用一阶 Delta 方法：
  $$\sqrt{n}(\bar{X}_n^2 - \mu^2) \;\xrightarrow{d}\; \mathcal{N}\!\big(0,\; 4\mu^2\sigma^2\big)$$
- **情形二（$\mu = 0$，一阶退化相变！）**：此时 $h'(0) = 0$，若仍乘 $\sqrt{n}$ 只会退化为常数 $0$（$\sqrt{n}\bar{X}_n^2 \xrightarrow{P} 0$）！改用**二阶 Delta 方法（定理 38.10(2)）**，把放大倍率平方为 **$n$**，因 $h''(0) = 2$：
  $$n\bar{X}_n^2 \;=\; (\sqrt{n})^2 \big(h(\bar{X}_n) - h(0)\big) \;\xrightarrow{d}\; \frac{1}{2} h''(0)\,Z^2 \;=\; Z^2 \;=\; \sigma^2 \left(\frac{Z}{\sigma}\right)^2 \;\sim\; \sigma^2 \chi_1^2$$
  （其实直接看 $n\bar{X}_n^2 = (\sqrt{n}\bar{X}_n)^2$ 对平方函数用 CMT 同样一步到位！但在一般非二次函数如 $h(x) = 1 - \cos x$ 在 $x=0$ 处，二阶 Delta 方法就是不可替代的普适利器！）$\blacksquare$

---

## 6. Python 可视化与数值/符号验证（Code & Visualization）

下面我们通过 [`scripts/ch38_convergence_modes_lln_clt.py`](../scripts/ch38_convergence_modes_lln_clt.py) 在 `mathexpert` 环境中完成全章核心定理的符号校验、零噪声精确反演与高精度蒙特卡洛实验，并生成两张高清四联图：

![四种收敛模式、例题 38.1 相图、强大数定律与 Riesz 子列](../assets/ch38_convergence_modes_and_lln.png)

![中心极限定理演化、Berry-Esseen 速率、Slutsky 学生化均值与 Delta 相变](../assets/ch38_clt_berry_esseen_and_delta.png)

### 图像与实测数据深度解读
1. **图 1(a) 与 1(d)（打字机序列与 Riesz 抽稀）**：
   - 在图 1(a) 中，每进入下一层 $k$，红色脉冲的宽度缩半为 $2^{-k}$（所以单步出轨概率与 $L^p$ 能量均按 $2^{-k} \to 0$），但代表任意固定样本点 $\omega_0 = 0.62$ 的绿色虚线**在每一层都必然撞上红色脉冲**（绿点标记），直观坐实了“$L^p$ 与 $P$ 皆收敛，却没有哪怕一个样本点收敛”的反直觉奇观；
   - 在图 1(d) 中，全序列尾概率之和 $\sum_{k=0}^\infty 2^k \cdot 2^{-k} = \infty$ 无法触发第一 Borel-Cantelli；一旦抽出 Riesz 子列 $n_k = 2^k$，尾概率之和瞬间坍缩成几何级数 $\sum_{k=0}^\infty 2^{-k} = 2 < \infty$，立即锁死 $X_{n_k} \xrightarrow{\text{a.s.}} 0$！
2. **图 1(b) 与 1(c)（例题 38.1 相图与 SLLN vs Cauchy）**：
   - 图 1(b) 将独立尖峰族 $Y_n = n^\alpha B_n$ 的 $(\alpha, \beta)$ 参数平面清晰切出三大分水岭：$\beta = 1$（独立 a.s. 边界）、$\beta = 2\alpha$（$L^2$ 边界）、$\beta = \alpha$（$L^1$ 边界），四大象限里的 4 个实测点正是前文反例表的活体标本；
   - 图 1(c) 中 8 条独立的 $\mathrm{Exp}(1)$ 样本均值轨道全部乖乖钻进 $\mu \pm 3\sigma/\sqrt{n}$ 收缩漏斗锁死 $\mu = 1$；而缺一阶矩的红色 $\mathrm{Cauchy}(0,1)$ 样本均值直到 $n=10^4$ 仍在剧烈跳崖，永不收敛！
3. **图 2(a) 与 2(b)（CLT 演化与 Berry-Esseen 速率精准实证）**：
   - 图 2(a) 展示高度右偏且在 $z=-1$ 断崖截断的 $\mathrm{Exp}(1)$ 标准化和，在 $n=30 \sim 200$ 之间迅速被 $\sqrt{n}$ 揉成几乎严丝合缝的 $\mathcal{N}(0,1)$ 钟形曲线；
   - 图 2(b) 用精确解析 CDF（对 $\mathrm{Bernoulli}(0.05)$ 与 $\mathrm{Exp}(1)$）及 **Ch 35 Gil-Pelaez 特征函数零噪声精确反演**（对 $\mathrm{Unif}(-1,1)$）绘出最大 KS 偏差：两个偏态分布精准平行于基准斜率 $O(n^{-1/2})$，全程稳居 Shevtsova 的 Berry-Esseen 理论上界下方；而对称无偏的 $\mathrm{Unif}(-1,1)$ 因三阶矩为 $0$ 抵消了主误差项，呈现惊人的笔直 **$O(n^{-1})$** 陡峭直线（$n=600$ 时偏差低至 $4\times 10^{-5}$）！
4. **图 2(c) 与 2(d)（Slutsky 学生化均值与 Delta 相变实证）**：
   - SymPy 零差核验了 Logit 渐近方差 $\frac{1}{p(1-p)}$、Fisher 反正弦稳定方差恒为 $1$、以及练习 5 比值估计量多维 Delta 精确方差；
   - 在 $n=500$ 的偏态 $\mathrm{Exp}(1)$ 模拟（$40,000$ 次重复）中，样本标准差均值 `0.99726`（理论 `1.0`），未知 $\sigma$ 的 Slutsky 学生化均值 $T_n$ 实测标准差 `1.00811`、与 $\mathcal{N}(0,1)$ 的 KS 偏差仅 `0.0143`；
   - Fisher 反正弦变换在 $p = 0.10, 0.50, 0.85$ 下实测标准差分别为 `1.00229 / 0.99873 / 0.99757`（内嵌小图三条密度曲线几乎像素级重合于 $\mathcal{N}(0,1)$！）；而二阶 Delta 统计量 $n\bar{X}_n^2$（$\mu=0$）实测均值 `1.00313`（理论 `1.0`）、方差 `2.01215`（理论 `2.0`），精准贴合 $\chi_1^2$ 密度！

### 完整可独立运行的 Python 脚本

```python
"""
Ch 38: 随机变量收敛模式与极限定理 — Python 可视化与数值/符号验证脚本
运行命令：C:\Users\Upsil\.conda\envs\mathexpert\python.exe scripts\ch38_convergence_modes_lln_clt.py
"""

from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import apply_style, save_fig, PALETTE

# ==================== 顶层可调超参数 ====================
SEED = 20270102
N_LLN_STEPS = 10000          # SLLN 路径长度
N_LLN_PATHS = 8              # SLLN 展示的独立轨道数
N_CLT_SAMPLES = 40000        # CLT 密度与 Slutsky / Delta 蒙特卡洛重复次数
BE_C_CONST = 0.4748          # Shevtsova (2011) 精确 Berry-Esseen 常数上界
N_SLUTSKY = 500              # 例题 38.2 学生化均值样本量
N_DELTA = 400                # 例题 38.3 Delta 方法样本量
# ========================================================


def verify_symbolic_and_numeric(rng: np.random.Generator) -> None:
    """用 SymPy 和高精度蒙特卡洛验证本章核心定理与例题公式。"""
    # 1. SymPy 校验例题 38.3(a): [g'(p)]^2 * p*(1-p)
    p = sp.symbols("p", positive=True)
    var_p = p * (1 - p)
    asym_var_logit = sp.simplify(sp.diff(sp.log(p / (1 - p)), p) ** 2 * var_p)
    asym_var_asin = sp.simplify(sp.diff(2 * sp.asin(sp.sqrt(p)), p) ** 2 * var_p)
    assert sp.simplify(asym_var_logit - 1 / (p * (1 - p))) == 0
    assert sp.simplify(asym_var_asin - 1) == 0
    print(f"[SymPy 例题 38.3(a)] Logit 渐近方差 = {asym_var_logit}, Fisher 反正弦渐近方差 = {asym_var_asin}")

    # 2. SymPy 校验练习 5: 多维 Delta 方法 J_g * Sigma * J_g^T (g(x,y) = x/y)
    mx, my, sx2, sy2, sxy = sp.symbols("mu_x mu_y sigma_x^2 sigma_y^2 sigma_xy", real=True)
    x, y = sp.symbols("x y", real=True)
    J_ratio = sp.Matrix([[sp.diff(x / y, x), sp.diff(x / y, y)]]).subs({x: mx, y: my})
    Sigma = sp.Matrix([[sx2, sxy], [sxy, sy2]])
    asym_var_ratio = sp.simplify((J_ratio * Sigma * J_ratio.T)[0, 0])
    expected_ratio = (sx2 * my**2 - 2 * sxy * mx * my + sy2 * mx**2) / my**4
    assert sp.simplify(asym_var_ratio - expected_ratio) == 0
    print(f"[SymPy 练习 5] 多维 Delta 比值渐近方差 = {asym_var_ratio}")

    # 3. 蒙特卡洛验证例题 38.2 Slutsky 学生化均值 T_n (Exp(1), mu=1, sigma=1)
    X_exp = rng.exponential(scale=1.0, size=(N_CLT_SAMPLES, N_SLUTSKY))
    t_stat = np.sqrt(N_SLUTSKY) * (X_exp.mean(axis=1) - 1.0) / X_exp.std(axis=1, ddof=1)
    ks_t = stats.kstest(t_stat, "norm")
    print(f"[MC 例题 38.2] std(T_n)={t_stat.std():.5f}, KS(T_n vs N(0,1))={ks_t.statistic:.5f}")

    # 4. 蒙特卡洛验证例题 38.3(a) Fisher 反正弦稳定方差 (p = 0.10, 0.50, 0.85)
    for p_val in [0.10, 0.50, 0.85]:
        phat = rng.binomial(N_DELTA, p_val, size=N_CLT_SAMPLES) / N_DELTA
        z_asin = np.sqrt(N_DELTA) * (2.0 * np.arcsin(np.sqrt(phat)) - 2.0 * np.arcsin(np.sqrt(p_val)))
        print(f"[MC 例题 38.3(a)] p={p_val:.2f}: std = {z_asin.std():.5f} (理论 1.00000)")

    # 5. 蒙特卡洛验证例题 38.3(b) 二阶 Delta n * Xbar_n^2 -> chi2_1
    rad_bar = (2 * rng.binomial(N_DELTA, 0.5, size=N_CLT_SAMPLES) - N_DELTA) / N_DELTA
    w_stat = N_DELTA * (rad_bar ** 2)
    print(f"[MC 例题 38.3(b)] n*Xbar_n^2: mean={w_stat.mean():.5f} (1.0), var={w_stat.var():.5f} (2.0)")

    # 6. 蒙特卡洛验证练习 6 非 Lindeberg 独立和 sum 2^{-k} R_k -> Unif(-1, 1)
    weights = 2.0 ** (-np.arange(1, 31))
    S_non_lind = rng.choice([-1.0, 1.0], size=(N_CLT_SAMPLES, 30)) @ weights
    ks_unif = stats.kstest(S_non_lind, "uniform", args=(-1.0, 2.0))
    print(f"[MC 练习 6] sum 2^(-k) R_k vs Unif(-1,1): KS={ks_unif.statistic:.5f} (p={ks_unif.pvalue:.4f})")


def typewriter_interval(n: int) -> tuple[float, float, int]:
    """返回第 n 项打字机脉冲支撑区间 [j/2^k, (j+1)/2^k] 及层级 k (n = 2^k + j)。"""
    k = int(np.floor(np.log2(n)))
    j = n - (1 << k)
    width = 1.0 / (1 << k)
    return j * width, (j + 1) * width, k


def make_figure_1(rng: np.random.Generator) -> None:
    """绘制配图 1：打字机序列、例题 38.1 收敛相图、SLLN vs Cauchy、Riesz 子列抽取。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(14.4, 10.6))
    fig.suptitle("Ch 38 核心直觉（一）：四种收敛模式差异、收敛相图、大数定律与 Riesz 子列",
                 fontsize=14.5, fontweight="bold", y=0.985)

    # (a) 打字机序列时空热图
    ax = axes[0, 0]
    N_tw, n_grid_omega = 63, 512
    omega_vals = np.linspace(0.0, 1.0, n_grid_omega, endpoint=False)
    Z_tw = np.zeros((N_tw, n_grid_omega))
    for idx in range(N_tw):
        a, b, _ = typewriter_interval(idx + 1)
        Z_tw[idx, (omega_vals >= a) & (omega_vals < b)] = 1.0
    ax.imshow(Z_tw, aspect="auto", origin="lower", extent=[0.0, 1.0, 0.5, N_tw + 0.5],
              cmap="RdBu_r", vmin=-0.15, vmax=1.15, interpolation="nearest")
    w0 = 0.62
    ax.axvline(w0, color=PALETTE["green"], lw=2.0, ls="--", label=rf"固定样本点 $\omega_0={w0}$")
    hits = [n for n in range(1, N_tw + 1) if typewriter_interval(n)[0] <= w0 < typewriter_interval(n)[1]]
    ax.scatter([w0] * len(hits), hits, color=PALETTE["green"], edgecolor="white", s=46, zorder=6,
               label=r"$X_n(\omega_0)=1$（每层必命中！）")
    for k in [1, 2, 3, 4, 5]:
        y_sep = (1 << k) - 0.5
        ax.axhline(y_sep, color="#444444", lw=0.8, ls=":", alpha=0.7)
        ax.text(0.015, y_sep + 0.35, rf"第 $k={k}$ 层（宽 $2^{{-{k}}}$）", fontsize=7.6, color="#222222",
                bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.78))
    ax.set_xlabel(r"样本点 $\omega \in [0, 1]$"); ax.set_ylabel(r"序号 $n$（$1 \leq n \leq 63$）")
    ax.set_title(r"(a) 打字机序列：$X_n \to 0$（$L^p, P$ 皆成立），却处处不收敛！")
    ax.legend(loc="upper right", fontsize=8.0, framealpha=0.95)

    # (b) 例题 38.1 独立尖峰族收敛相图
    ax = axes[0, 1]
    aa = np.linspace(-0.3, 1.5, 400)
    ax.fill_between(aa, 0.0, 2.6, color="#eef2f7", alpha=0.95)
    ax.fill_between(aa, 1.0, 2.6, color=PALETTE["green"], alpha=0.16)
    ax.fill_between(aa, np.clip(2.0 * aa, 0.0, 2.6), 2.6, color=PALETTE["blue"], alpha=0.18)
    ax.axhline(1.0, color=PALETTE["green"], lw=2.4, label=r"a.s. 边界 $\beta = 1$（第二 BC 引理）")
    ax.plot(aa, 2.0 * aa, color=PALETTE["blue"], lw=2.4, ls="--", label=r"$L^2$ 边界 $\beta = 2\alpha$（$\mathbb{E}[Y_n^2]=n^{2\alpha-\beta}$）")
    ax.plot(aa, aa, color=PALETTE["orange"], lw=1.8, ls=":", label=r"$L^1$ 边界 $\beta = \alpha$（$\mathbb{E}[|Y_n|]=n^{\alpha-\beta}$）")
    for px, py, col, txt, txy in [
        (0.25, 0.55, PALETTE["red"], "仅 $P$ 与 $L^1$（非 $L^2$、非 a.s.）\n例：$(0.25, 0.55)$", (0.10, 0.16)),
        (0.15, 0.72, PALETTE["purple"], "$L^2$ 且 $P$，却不 a.s.！\n例：$(0.15, 0.72)$", (-0.25, 0.62)),
        (1.05, 1.45, PALETTE["dark"], "a.s. 且 $P$，却不 $L^2$！\n例：$(1.05, 1.45)$", (0.76, 0.72)),
        (0.45, 2.05, PALETTE["green"], "全能区：a.s. + $L^2$ + $P$\n例：$(0.45, 2.05)$", (0.62, 1.96)),
    ]:
        ax.scatter([px], [py], s=65, color=col, edgecolor="white", lw=1.2, zorder=7)
        ax.annotate(txt, xy=(px, py), xytext=txy, fontsize=7.9, fontweight="bold", color=col,
                    arrowprops=dict(arrowstyle="->", color=col, lw=1.2),
                    bbox=dict(boxstyle="round,pad=0.24", fc="white", ec=col, alpha=0.94))
    ax.set_xlim(-0.3, 1.5); ax.set_ylim(0.0, 2.6)
    ax.set_xlabel(r"振幅指数 $\alpha$（$Y_n = n^\alpha B_n$）"); ax.set_ylabel(r"稀疏指数 $\beta$（$P(B_n=1) = n^{-\beta}$）")
    ax.set_title(r"(b) 例题 38.1：独立尖峰族 $Y_n = n^\alpha B_n$ 的 $(\alpha, \beta)$ 收敛相图")
    ax.legend(loc="upper left", fontsize=7.8, framealpha=0.95)

    # (c) 强大数定律 SLLN vs Cauchy
    ax = axes[1, 0]
    ns = np.arange(1, N_LLN_STEPS + 1)
    idx_plot = np.unique(np.concatenate([np.arange(1, 200), np.geomspace(200, N_LLN_STEPS, 700).astype(int)])) - 1
    for p_i in range(N_LLN_PATHS):
        cum_mean = np.cumsum(rng.exponential(1.0, size=N_LLN_STEPS)) / ns
        ax.plot(ns[idx_plot], cum_mean[idx_plot], color=PALETTE["blue"], alpha=0.58, lw=1.35,
                label=(r"$\mathrm{Exp}(1)$ 样本均值 $\bar{X}_n$（8 条轨道）" if p_i == 0 else None))
    env = 3.0 / np.sqrt(ns[idx_plot])
    ax.plot(ns[idx_plot], 1.0 + env, color=PALETTE["dark"], lw=1.7, ls="--", label=r"$\mu \pm 3\sigma/\sqrt{n}$ 理论收缩漏斗")
    ax.plot(ns[idx_plot], 1.0 - env, color=PALETTE["dark"], lw=1.7, ls="--")
    ax.axhline(1.0, color=PALETTE["green"], lw=2.0, label=r"真实期望 $\mu = 1$（a.s. 极限）")
    cauchy_mean = np.cumsum(rng.standard_cauchy(size=N_LLN_STEPS)) / ns
    ax.plot(ns[idx_plot], np.clip(cauchy_mean[idx_plot], -2.8, 4.8), color=PALETTE["red"], lw=1.7, alpha=0.88,
            label=r"$\mathrm{Cauchy}(0,1)$ 样本均值（缺 $\mathbb{E}|X|<\infty$，永不收敛！）")
    ax.set_xscale("log"); ax.set_xlim(1, N_LLN_STEPS); ax.set_ylim(-2.4, 4.6)
    ax.set_xlabel(r"样本量 $n$（对数坐标）"); ax.set_ylabel(r"累积样本均值 $\bar{X}_n$")
    ax.set_title(r"(c) 强大数定律：$\mathrm{Exp}(1)$ 全轨道 a.s. 锁死 $\mu=1$ vs $\mathrm{Cauchy}$ 崩盘")
    ax.legend(loc="upper right", fontsize=7.8, framealpha=0.95)

    # (d) Riesz 子列抽取实战
    ax = axes[1, 1]
    ns_r = np.arange(1, 128)
    p_vals = np.array([1.0 / (1 << int(np.floor(np.log2(n)))) for n in ns_r])
    sub_idx = np.array([1 << k for k in range(7)])
    sub_p = np.array([1.0 / (1 << k) for k in range(7)])
    ax.semilogy(ns_r, p_vals, color=PALETTE["blue"], lw=2.3,
                label=r"全序列 $P(|X_n|>\frac{1}{2})=\mathbb{E}[X_n^2]=2^{-\lfloor\log_2 n\rfloor}$")
    ax.semilogy(sub_idx, sub_p, "o-", color=PALETTE["red"], lw=2.2, ms=7.0, zorder=6,
                label=r"Riesz 子列 $n_k = 2^k$：$P(|X_{n_k}|>\frac{1}{2}) = 2^{-k}$")
    ax.annotate("全序列尾概率之和：\n" + r"$\sum_{n=1}^\infty P(|X_n|>\frac{1}{2}) = \sum_{k=0}^\infty 2^k\cdot 2^{-k} = \infty$" +
                "\n→ 无法触发第一 Borel-Cantelli，全序列处处不收敛！",
                xy=(48, 1.0 / 32.0), xytext=(22, 0.28), fontsize=8.0, color=PALETTE["blue"], fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.2),
                bbox=dict(boxstyle="round,pad=0.28", fc="#eff6ff", ec=PALETTE["blue"], alpha=0.95))
    ax.annotate("抽取 Riesz 加速子列 $n_k = 2^k$：\n" + r"$\sum_{k=0}^\infty P(|X_{n_k}|>\frac{1}{2}) = \sum_{k=0}^\infty 2^{-k} = 2 < \infty$" +
                "\n" + r"→ 触发第一 BC 引理 $\Rightarrow X_{n_k} \to 0\ (\mathrm{a.s.})$！",
                xy=(64, 1.0 / 64.0), xytext=(56, 0.0022), fontsize=7.9, color=PALETTE["red"], fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.2),
                bbox=dict(boxstyle="round,pad=0.26", fc="#fef2f2", ec=PALETTE["red"], alpha=0.95))
    ax.set_xlim(1, 127); ax.set_ylim(1.1e-3, 1.8)
    ax.set_xlabel(r"序号 $n$"); ax.set_ylabel(r"出轨概率 $P(|X_n| > 1/2)$（对数坐标）")
    ax.set_title(r"(d) Riesz 子列定理：用 $2^{-k}$ 抽稀强行触发第一 Borel-Cantelli")
    ax.legend(loc="lower left", fontsize=8.0, framealpha=0.95)

    plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch38_convergence_modes_and_lln.png")
    plt.close(fig)


def make_figure_2(rng: np.random.Generator) -> None:
    """绘制配图 2：CLT 密度演化、Berry-Esseen 速率、Slutsky 学生化均值与 Delta 相变。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(14.4, 10.6))
    fig.suptitle("Ch 38 核心直觉（二）：中心极限定理、Berry-Esseen 速率、Slutsky 与 Delta 方法",
                 fontsize=14.5, fontweight="bold", y=0.985)

    # (a) 偏态 Exp(1) 标准化和 CLT 演化
    ax = axes[0, 0]
    zg = np.linspace(-3.8, 4.6, 500)
    for nv, col, ls in [(1, PALETTE["red"], ":"), (5, PALETTE["orange"], "-."),
                        (30, PALETTE["teal"], "--"), (200, PALETTE["blue"], "-")]:
        s_val = nv + np.sqrt(nv) * zg
        pdf_z = np.where(s_val > 0, np.sqrt(nv) * stats.gamma.pdf(s_val, a=nv, scale=1.0), 0.0)
        ax.plot(zg, pdf_z, color=col, ls=ls, lw=2.3, label=rf"$n={nv}$（偏度 $2/\sqrt{{n}}={2/np.sqrt(nv):.2f}$）")
        if nv == 200:
            z_mc = (rng.gamma(nv, 1.0, size=N_CLT_SAMPLES) - nv) / np.sqrt(nv)
            ax.hist(z_mc, bins=65, range=(-3.8, 4.6), density=True, color=col, alpha=0.18)
    ax.plot(zg, stats.norm.pdf(zg), color=PALETTE["dark"], lw=2.2, ls=(0, (4, 2)), label=r"CLT 极限：标准正态 $\mathcal{N}(0, 1)$")
    ax.set_xlim(-3.8, 4.6); ax.set_ylim(0.0, 0.88)
    ax.set_xlabel(r"标准化和 $Z_n = \frac{S_n - n}{\sqrt{n}}$（i.i.d. $X_i \sim \mathrm{Exp}(1)$）"); ax.set_ylabel("概率密度")
    ax.set_title(r"(a) 经典 CLT：高度偏态 $\mathrm{Exp}(1)$ 标准化和坍缩至 $\mathcal{N}(0,1)$")
    ax.legend(loc="upper right", fontsize=7.8, framealpha=0.95)

    # (b) Berry-Esseen O(n^{-1/2}) 收敛速率（含 Gil-Pelaez 精确反演！）
    ax = axes[0, 1]
    n_be_list = np.array([2, 5, 10, 20, 50, 100, 250, 600], dtype=int)
    rho_exp = 12.0 / np.e - 2.0
    xg_be = np.linspace(-5.5, 6.5, 4000); phi_be = stats.norm.cdf(xg_be)
    ks_exp = [float(np.max(np.abs(stats.gamma.cdf(nv + np.sqrt(nv) * xg_be, a=nv, scale=1.0) - phi_be))) for nv in n_be_list]

    p_b = 0.05; sig_b = np.sqrt(p_b * (1.0 - p_b))
    ratio_b = (p_b * (1.0 - p_b) ** 3 + (1.0 - p_b) * p_b ** 3) / (sig_b ** 3)
    ks_bern = []
    for nv in n_be_list:
        k_vals = np.arange(0, nv + 1)
        cdf_r = stats.binom.cdf(k_vals, nv, p_b)
        cdf_l = np.concatenate([[0.0], cdf_r[:-1]])
        phi_j = stats.norm.cdf((k_vals - nv * p_b) / (sig_b * np.sqrt(nv)))
        ks_bern.append(float(max(np.max(np.abs(cdf_r - phi_j)), np.max(np.abs(cdf_l - phi_j)))))

    # Unif(-1,1): Ch 35 Gil-Pelaez 特征函数精确反演 (零 MC 噪声!)
    t_gp = np.linspace(1e-5, 25.0, 2500); w_gp = np.full_like(t_gp, t_gp[1] - t_gp[0]); w_gp[0] *= 0.5; w_gp[-1] *= 0.5
    xg_u = np.linspace(0.0, 4.0, 400); phi_u_ref = stats.norm.cdf(xg_u)
    sin_tx_over_t = np.sin(np.outer(xg_u, t_gp)) / t_gp[None, :]
    ks_unif = []
    for nv in n_be_list:
        arg = t_gp * np.sqrt(3.0 / nv)
        cdf_u = 0.5 + (1.0 / np.pi) * (sin_tx_over_t @ (((np.sin(arg) / arg) ** nv) * w_gp))
        ks_unif.append(float(np.max(np.abs(cdf_u - phi_u_ref))))

    ax.loglog(n_be_list, ks_bern, "s-", color=PALETTE["red"], lw=2.3, ms=5.8, label=rf"$\mathrm{{Bernoulli}}(0.05)$（$\rho/\sigma^3={ratio_b:.2f}$）")
    ax.loglog(n_be_list, BE_C_CONST * ratio_b / np.sqrt(n_be_list), "--", color=PALETTE["red"], lw=1.4, alpha=0.72, label=r"Berry-Esseen 上界（$\mathrm{Bern}(0.05)$）")
    ax.loglog(n_be_list, ks_exp, "o-", color=PALETTE["blue"], lw=2.3, ms=5.8, label=rf"$\mathrm{{Exp}}(1)$（$\rho/\sigma^3={rho_exp:.2f}$）")
    ax.loglog(n_be_list, BE_C_CONST * rho_exp / np.sqrt(n_be_list), "--", color=PALETTE["blue"], lw=1.4, alpha=0.72, label=r"Berry-Esseen 上界（$\mathrm{Exp}(1)$）")
    ax.loglog(n_be_list, ks_unif, "^-", color=PALETTE["green"], lw=2.2, ms=5.8, label=r"$\mathrm{Unif}(-1,1)$（对称无偏，实达 $O(n^{-1})$！）")
    n_ref = np.array([25.0, 250.0])
    ax.loglog(n_ref, 0.35 * (n_ref / 25.0) ** (-0.5), ":", color=PALETTE["dark"], lw=1.8, label=r"基准斜率 $O(n^{-1/2})$")
    ax.set_xlim(1.6, 800); ax.set_ylim(2e-5, 1.8)
    ax.set_xlabel(r"样本量 $n$（对数坐标）"); ax.set_ylabel(r"最大 CDF 偏差 $\sup_x |F_{Z_n}(x) - \Phi(x)|$")
    ax.set_title(r"(b) Berry-Esseen 定理：$O(n^{-1/2})$ 速率与偏态因子 $\rho/\sigma^3$")
    ax.legend(loc="lower left", fontsize=7.6, framealpha=0.95)

    # (c) 例题 38.2 Slutsky 学生化均值
    ax = axes[1, 0]
    X_sl = rng.exponential(1.0, size=(N_CLT_SAMPLES, N_SLUTSKY))
    xbar_sl = X_sl.mean(axis=1); s_sl = X_sl.std(axis=1, ddof=1)
    t_sl = np.sqrt(N_SLUTSKY) * (xbar_sl - 1.0) / s_sl
    z_oracle = np.sqrt(N_SLUTSKY) * (xbar_sl - 1.0)
    zg2 = np.linspace(-4.2, 4.2, 400)
    ax.hist(t_sl, bins=70, range=(-4.2, 4.2), density=True, color=PALETTE["teal"], alpha=0.45, edgecolor="white", lw=0.4,
            label=rf"未知 $\sigma$ 学生化 $T_n = \frac{{\sqrt{{n}}(\bar{{X}}_n-\mu)}}{{S_n}}$（$n={N_SLUTSKY}$）")
    ax.plot(zg2, stats.gaussian_kde(z_oracle)(zg2), color=PALETTE["orange"], lw=2.1, ls="--",
            label=r"已知真 $\sigma$ 的 $Z_n = \frac{\sqrt{n}(\bar{X}_n-\mu)}{\sigma}$")
    ax.plot(zg2, stats.norm.pdf(zg2), color=PALETTE["dark"], lw=2.4, label=r"Slutsky 理论极限 $\mathcal{N}(0, 1)$")
    ax.set_xlim(-4.2, 4.2); ax.set_ylim(0.0, 0.48)
    ax.set_xlabel("标准化统计量取值"); ax.set_ylabel("概率密度")
    ax.set_title(r"(c) 例题 38.2：非正态 $\mathrm{Exp}(1)$ 下 Slutsky 学生化均值逼近 $\mathcal{N}(0,1)$")
    ax.legend(loc="upper left", fontsize=7.8, framealpha=0.95)

    # (d) 例题 38.3 二阶 Delta 卡方相变 + Fisher 稳定方差内嵌图
    ax = axes[1, 1]
    rad_bar = (2 * rng.binomial(N_DELTA, 0.5, size=N_CLT_SAMPLES) - N_DELTA) / N_DELTA
    xw = np.linspace(0.03, 7.5, 400)
    ax.hist(N_DELTA * (rad_bar ** 2), bins=75, range=(0.0, 7.5), density=True, color=PALETTE["purple"], alpha=0.38,
            edgecolor="white", lw=0.4, label=rf"二阶 Delta：$n\bar{{X}}_n^2$（$\mu=0, n={N_DELTA}$）")
    ax.plot(xw, stats.chi2.pdf(xw, df=1), color=PALETTE["purple"], lw=2.5, label=r"二阶理论极限：$\sigma^2 \chi_1^2$（因 $h'(0)=0$！）")
    xu = np.linspace(-6.0, 7.5, 400)
    ax.plot(xu, stats.norm.pdf(xu, loc=0.0, scale=2.0), color=PALETTE["orange"], lw=2.2, ls="--",
            label=r"对比一阶未退化：$\mu=1$ 时 $\sqrt{n}(\bar{X}_n^2-1)\to\mathcal{N}(0, 4)$（依分布）")
    inset = ax.inset_axes([0.48, 0.43, 0.49, 0.45])
    zi = np.linspace(-3.4, 3.4, 250)
    for p_v, col, ls in [(0.10, PALETTE["red"], "--"), (0.50, PALETTE["blue"], "-."), (0.85, PALETTE["green"], ":")]:
        ph = rng.binomial(N_DELTA, p_v, size=20000) / N_DELTA
        za = np.sqrt(N_DELTA) * (2.0 * np.arcsin(np.sqrt(ph)) - 2.0 * np.arcsin(np.sqrt(p_v)))
        inset.plot(zi, stats.gaussian_kde(za)(zi), color=col, ls=ls, lw=1.7, label=rf"$p={p_v:.2f}$")
    inset.plot(zi, stats.norm.pdf(zi), color=PALETTE["dark"], lw=1.6, label=r"$\mathcal{N}(0,1)$")
    inset.set_title(r"Fisher 稳定方差 $2\arcsin\sqrt{\hat{p}_n}$", fontsize=8.2, fontweight="bold")
    inset.set_xlim(-3.4, 3.4); inset.set_ylim(0, 0.47); inset.tick_params(labelsize=7.2)
    inset.legend(loc="upper right", fontsize=6.6, ncol=2, framealpha=0.92)
    ax.set_xlim(-4.2, 7.5); ax.set_ylim(0.0, 1.38)
    ax.set_xlabel("变换后统计量取值"); ax.set_ylabel("概率密度")
    ax.set_title(r"(d) 例题 38.3：二阶 Delta 卡方相变（$h'(0)=0$）与 Fisher 稳定方差")
    ax.legend(loc="upper left", fontsize=7.6, framealpha=0.95)

    plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch38_clt_berry_esseen_and_delta.png")
    plt.close(fig)


if __name__ == "__main__":
    rng_main = np.random.default_rng(SEED)
    verify_symbolic_and_numeric(rng_main)
    make_figure_1(rng_main)
    make_figure_2(rng_main)
```

---

## 7. 本章小结与分级刻意练习（Summary & Exercises）

### 核心脉络与记忆锚点
1. **四种收敛的本质分工**：$\xrightarrow{\text{a.s.}}$ 管“每条轨道的尾部锁死”，$\xrightarrow{L^p}$ 管“全局偏差的 $p$ 阶能量归零”（两者互不蕴含，典型反例是窄高尖峰与打字机序列），两者均汇流向“单步快照出轨率归零”的 $\xrightarrow{P}$，再汇流向“只看宏观直方图形状”的 $\xrightarrow{d}$；两条关键逆袭通道是**极限为常数（$d \iff P$）**与 **Riesz 子列抽取（$P \implies$ 子列 a.s.）**。
2. **Borel-Cantelli 是概率极限的 0-1 开关**：级数收敛 $\sum P(A_n) < \infty$ 无条件推 $P(A_n\ \text{i.o.}) = 0$（第一引理，推动四阶矩 SLLN 与 Riesz 子列）；级数发散 $\sum P(A_n) = \infty$ **在独立性护航下**推 $P(A_n\ \text{i.o.}) = 1$（第二引理，一举证破 $\mathbb{E}|X|=\infty$ 时 SLLN 必崩溃！）。
3. **两大极限定理的尺度分工**：大数定律（LLN）表明 $\bar{X}_n - \mu = o_P(1)$（且在 $\mathbb{E}|X|<\infty$ 下 a.s. 归零），而中心极限定理（CLT）用 $\sqrt{n}$ 显微镜把 $O_P(n^{-1/2})$ 涨落放大，借特征函数二阶泰勒展开 + 望远镜复指数极限 + Lévy 连续性定理，揭示出**一切有限方差独立同分布和的普适高斯吸引子**（Berry-Esseen 精准给出 $O(\rho/(\sigma^3\sqrt{n}))$ 逼近速度）。
4. **渐近推演三大瑞士军刀**：连续映射定理（CMT）让光滑变换无缝遗传 a.s. / $P$ / $d$ 收敛；Slutsky 定理允许把趋近于**非零常数**的随机项安全做加减乘除（如用 $S_n$ 替身未知 $\sigma$）；Delta 方法把泰勒线性（及退化时的二次）逼近直接搬到渐近分布上，成为推导一切非线性统计量渐近方差的标准武器。

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题

**练习 1（四大渐近高频陷阱排雷）**
判断以下 4 个命题的真假；真命题给出简短严证，假命题给出显式反例：
1. 若 $X_n \xrightarrow{d} X$ 且 $Y_n \xrightarrow{d} Y$，则必有 $X_n + Y_n \xrightarrow{d} X + Y$。
2. 若 $X_n \xrightarrow{d} X$ 且 $X_n \xrightarrow{d} Y$，则 $X$ 与 $Y$ 必定同分布（$F_X \equiv F_Y$），但未必满足 $P(X = Y) = 1$。
3. **（Pólya 一致收敛定理直觉）** 若 $X_n \xrightarrow{d} X$ 且极限 CDF $F_X$ 在 $\mathbb{R}$ 上**处处连续**（例如标准正态 $\Phi(x)$），则逐点收敛自动升级为全实轴一致收敛：$\sup_{x \in \mathbb{R}} |F_{X_n}(x) - F_X(x)| \to 0$。
4. 若 $X_n \xrightarrow{P} 0$ 且 $\mathbb{E}[X_n] = 0$ 对一切 $n$ 成立，则必有 $\mathrm{Var}(X_n) \to 0$。

**练习 2（Borel-Cantelli 终极实战：独立标准正态最大值的精确 $\sqrt{2\ln n}$ 阶！）**
设 $Z_1, Z_2, \dots \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, 1)$。回忆 Ch 09 严证的高斯双边 Mill's Ratio 尾界（对一切 $x > 0$）：
$$\frac{x}{x^2 + 1} \cdot \frac{1}{\sqrt{2\pi}} e^{-x^2/2} \;\le\; P(Z_1 > x) \;\le\; \frac{1}{x} \cdot \frac{1}{\sqrt{2\pi}} e^{-x^2/2}$$
请利用第一与第二 Borel-Cantelli 引理，零跳步证明：
$$\limsup_{n\to\infty} \frac{Z_n}{\sqrt{2\ln n}} \;=\; 1 \qquad \text{a.s.}$$
（对比 Ch 37 练习 2 的非渐近上界 $\mathbb{E}[\max_{j\le n} Z_j] \le \sqrt{2\ln n}$，你刚刚亲手证出了这组经典渐近常数 $1$ 不可再改进！）

---

#### 🟡 计算与手推证明题

**练习 3（特征函数 5 行严证 Poisson 分布的渐近正态性）**
设 $N_\lambda \sim \mathrm{Poisson}(\lambda)$（其中 $\lambda > 0$ 可为任意实数，不必是整数！），其期望与方差均为 $\lambda$，特征函数为 $\varphi_{N_\lambda}(t) = \exp\!\big(\lambda(e^{it} - 1)\big)$（Ch 35）。请不借用整数分解的 CLT，直接用特征函数 + Lévy 连续性定理零跳步证明：当 $\lambda \to +\infty$ 时，
$$Z_\lambda \;:=\; \frac{N_\lambda - \lambda}{\sqrt{\lambda}} \;\xrightarrow{d}\; \mathcal{N}(0, 1)$$

**练习 4（Scheffé 引理：密度逐点收敛 $\implies$ 全变差一致收敛 $\implies$ 依分布收敛！）**
设随机变量 $X_n, X$ 具有关于 Lebesgue 测度的概率密度函数 $p_n(x), p(x)$，且 $p_n(x) \to p(x)$ 对几乎所有 $x \in \mathbb{R}$ 成立。请利用恒等式 $|u| = u + 2\max(-u, 0)$ 与 **Ch 33 控制收敛定理（DCT）**，零跳步证明著名的 **Scheffé 引理**：
1. $\lim_{n\to\infty} \int_{-\infty}^\infty |p_n(x) - p(x)|\,dx = 0$（$L^1$ 密度收敛！）；
2. 从而对**全体 Borel 集一致收敛**（即 Ch 48 的全变差距离趋于 $0$）：$\sup_{B \in \mathcal{B}(\mathbb{R})} |P(X_n \in B) - P(X \in B)| \le \frac{1}{2}\int_{-\infty}^\infty |p_n(x) - p(x)|\,dx \to 0$，自然立刻推出 $X_n \xrightarrow{d} X$！

**练习 5（多维 Delta 方法经典实战：样本均值比值估计量的渐近方差）**
设二维随机向量 $(X_1, Y_1)^\top, \dots, (X_n, Y_n)^\top$ i.i.d.，均值向量 $\boldsymbol{\mu} = (\mu_x, \mu_y)^\top$（其中 $\mu_y \neq 0$），协方差矩阵 $\boldsymbol{\Sigma} = \begin{bmatrix} \sigma_x^2 & \sigma_{xy} \\ \sigma_{xy} & \sigma_y^2 \end{bmatrix}$。请利用多维 CLT（推论 38.7）与多维 Delta 方法（定理 38.10(3)），零跳步推导比值统计量 $R_n := \dfrac{\bar{X}_n}{\bar{Y}_n}$ 的渐近正态分布：
$$\sqrt{n}\left(\frac{\bar{X}_n}{\bar{Y}_n} - \frac{\mu_x}{\mu_y}\right) \;\xrightarrow{d}\; \mathcal{N}\!\left(0,\; \frac{\sigma_x^2 \mu_y^2 - 2\sigma_{xy}\mu_x\mu_y + \sigma_y^2\mu_x^2}{\mu_y^4}\right)$$

---

#### 🔵 Python 探索与验证题

**练习 6（破坏 Lindeberg 条件的“巨无霸”独立和收敛到均匀分布！）**
设 $R_1, R_2, \dots \stackrel{\text{i.i.d.}}{\sim} \mathrm{Rademacher}(\pm 1)$，考察加权独立和 $S_n := \sum_{k=1}^n 2^{-k} R_k$。
1. **手算特征函数**：利用 $\varphi_{R_k}(t) = \cos t$ 与经典二倍角望远镜乘积 $\prod_{k=1}^n \cos(t/2^k) = \dfrac{\sin t}{2^n \sin(t/2^n)}$，4 行证明 $\lim_{n\to\infty} \varphi_{S_n}(t) = \dfrac{\sin t}{t} = \varphi_{\mathrm{Unif}(-1,1)}(t)$，从而 **$S_n \xrightarrow{d} \mathrm{Unif}(-1, 1)$**（而不是正态分布！）；
2. **Python 验证**：基于 [`scripts/ch38_convergence_modes_lln_clt.py`](../scripts/ch38_convergence_modes_lln_clt.py)（脚本中已内置核心检验函数！），画出 $n=30$ 时 $S_n$ 的经验直方图与 $\mathrm{Unif}(-1,1)$ 常数密度 $0.5$ 的对比图，并检验若把权重改成 $k^{-1/2}$（满足 Lindeberg 条件），标准化和是否瞬间恢复为标准正态 $\mathcal{N}(0, 1)$！

---

<details>
<summary>查看分步参考解答（严禁跳步）</summary>

#### 练习 1 解答
1. **假！** 正文第 4.6 节已给出极简反例：$X_n \equiv X \sim \mathcal{N}(0, 1)$，$Y_n = (-1)^n X$，二者均依分布收敛于 $\mathcal{N}(0,1)$，但 $X_n + Y_n$ 偶项为 $2X$、奇项为 $0$，根本不收敛！
2. **真！** 对任意公共连续点 $x \in C(F_X) \cap C(F_Y)$，极限唯一性给出 $F_X(x) = \lim F_{X_n}(x) = F_Y(x)$。因单调函数的间断点至多可数，公共连续点集在 $\mathbb{R}$ 中稠密；由 CDF 右连续性（Ch 34），对一切 $x_0 \in \mathbb{R}$ 均可取递减公共连续点列 $x_m \downarrow x_0$，得 $F_X(x_0) = \lim F_X(x_m) = \lim F_Y(x_m) = F_Y(x_0)$！但 $X$ 与 $Y$ 只需同分布，完全不必几乎必然相等（例如 $Y = -X$ 且 $X \sim \mathcal{N}(0, 1)$ 时 $P(X = Y) = 0$）。
3. **真！** 简短严证 Pólya 定理：任给 $\varepsilon > 0$，选正整数 $M > 2/\varepsilon$。因 $F_X$ 连续且从 $0$ 增至 $1$，由介值定理（Ch 06）存在有限个分点 $-\infty = t_0 < t_1 < \cdots < t_{M-1} < t_M = +\infty$，使 $F_X(t_j) = j/M$（$j=1,\dots,M-1$）。由逐点收敛，存在 $N$ 使对一切 $n \ge N$ 及全部有限个分点 $j=1,\dots,M-1$ 均有 $|F_{X_n}(t_j) - F_X(t_j)| < \frac{1}{M}$。现在对任意 $x \in [t_{j-1}, t_j]$，由单调性：
   $$F_{X_n}(x) - F_X(x) \;\le\; F_{X_n}(t_j) - F_X(t_{j-1}) \;=\; \big(F_{X_n}(t_j) - F_X(t_j)\big) + \frac{1}{M} \;<\; \frac{2}{M} \;<\; \varepsilon$$
   对称地 $F_{X_n}(x) - F_X(x) \ge F_{X_n}(t_{j-1}) - F_X(t_j) > -\frac{2}{M} > -\varepsilon$。故 $\sup_{x\in\mathbb{R}}|F_{X_n}(x) - F_X(x)| \le \varepsilon$！
4. **假！** 反例：取对称三点分布 $P(X_n = n) = P(X_n = -n) = \frac{1}{2n}$，$P(X_n = 0) = 1 - \frac{1}{n}$。则 $\mathbb{E}[X_n] = 0$，且 $P(|X_n| > \varepsilon) = \frac{1}{n} \to 0$（故 $X_n \xrightarrow{P} 0$）；然而 $\mathrm{Var}(X_n) = \mathbb{E}[X_n^2] = n^2 \cdot \frac{1}{n} = n \to +\infty$！$\blacksquare$

---

#### 练习 2 解答
要证 $\limsup_{n\to\infty} \frac{Z_n}{\sqrt{2\ln n}} = 1$ a.s.，只需对任意 $\varepsilon > 0$，同时证明：(i) 上界 $\le 1 + \varepsilon$ a.s.；(ii) 下界 $\ge 1 - \varepsilon$ a.s.（再取 $\varepsilon = 1/k$ 可数交即可！）。
1. **上界（第一 Borel-Cantelli）**：记 $c_+ := 1 + \varepsilon > 1$，令 $x_n := c_+ \sqrt{2\ln n}$（$n \ge 2$）。代入 Mill's Ratio 上界：
   $$P(Z_n > c_+\sqrt{2\ln n}) \;\le\; \frac{1}{\sqrt{2\pi}\, c_+\sqrt{2\ln n}} \exp\!\left(-\frac{c_+^2 \cdot 2\ln n}{2}\right) \;=\; \frac{1}{2 c_+\sqrt{\pi \ln n}} \cdot \frac{1}{n^{c_+^2}}$$
   因 $c_+^2 > 1$，$p$-级数 $\sum_{n=2}^\infty n^{-c_+^2} < \infty$，故 $\sum_{n=2}^\infty P(Z_n > c_+\sqrt{2\ln n}) < \infty$！由**第一 Borel-Cantelli 引理**得 $P(Z_n > c_+\sqrt{2\ln n}\ \text{i.o.}) = 0$，即 $\limsup \frac{Z_n}{\sqrt{2\ln n}} \le 1 + \varepsilon$ a.s.！
2. **下界（第二 Borel-Cantelli）**：记 $c_- := 1 - \varepsilon \in (0, 1)$，令 $y_n := c_- \sqrt{2\ln n}$。代入 Mill's Ratio 下界：
   $$P(Z_n > c_-\sqrt{2\ln n}) \;\ge\; \frac{y_n}{y_n^2 + 1} \cdot \frac{1}{\sqrt{2\pi}} e^{-y_n^2/2} \;=\; \frac{c_-\sqrt{2\ln n}}{(2c_-^2\ln n + 1)\sqrt{2\pi}} \cdot \frac{1}{n^{c_-^2}}$$
   因 $c_-^2 < 1$，对足够大的 $n$ 有 $\frac{c_-\sqrt{2\ln n}}{(2c_-^2\ln n + 1)\sqrt{2\pi}} \ge \frac{1}{n^{(1 - c_-^2)/2}}$（对数增长远慢于任意正幂！），于是通项 $\ge n^{-(1+c_-^2)/2}$，指数小于 $1$，故级数发散：$\sum_{n=2}^\infty P(Z_n > c_-\sqrt{2\ln n}) = \infty$！
   因为 $\{Z_n\}$ **相互独立**，由**第二 Borel-Cantelli 引理**立得 $P(Z_n > c_-\sqrt{2\ln n}\ \text{i.o.}) = 1$，即 $\limsup \frac{Z_n}{\sqrt{2\ln n}} \ge 1 - \varepsilon$ a.s.！
联立并令 $\varepsilon = 1/k \downarrow 0$（可数交仍为概率 $1$），即证 $\limsup_{n\to\infty} \frac{Z_n}{\sqrt{2\ln n}} = 1$ a.s.！$\blacksquare$

---

#### 练习 3 解答
固定任意实数 $t \in \mathbb{R}$。由特征函数的仿射变换法则（Ch 35）：
$$\varphi_{Z_\lambda}(t) \;=\; \mathbb{E}\!\left[\exp\!\left(it\frac{N_\lambda - \lambda}{\sqrt{\lambda}}\right)\right] \;=\; e^{-it\sqrt{\lambda}}\,\varphi_{N_\lambda}\!\left(\frac{t}{\sqrt{\lambda}}\right) \;=\; \exp\!\left(-it\sqrt{\lambda} + \lambda\left(e^{it/\sqrt{\lambda}} - 1\right)\right)$$
令 $u := \frac{t}{\sqrt{\lambda}} \to 0$（当 $\lambda \to \infty$）。由复指数二阶泰勒展开（Ch 05/07）得 $e^{iu} = 1 + iu - \frac{u^2}{2} + O(|u|^3)$，于是括号内的指数部分化为：
$$-it\sqrt{\lambda} + \lambda\left(\frac{it}{\sqrt{\lambda}} - \frac{t^2}{2\lambda} + O\!\left(\frac{|t|^3}{\lambda^{3/2}}\right)\right) \;=\; -\frac{t^2}{2} + O\!\left(\frac{|t|^3}{\sqrt{\lambda}}\right) \;\xrightarrow{\lambda\to\infty}\; -\frac{t^2}{2}$$
因指数函数 $w \mapsto e^w$ 连续，故对一切 $t \in \mathbb{R}$ 均有 $\lim_{\lambda\to\infty} \varphi_{Z_\lambda}(t) = e^{-t^2/2} = \varphi_{\mathcal{N}(0,1)}(t)$！
由 **Lévy 连续性定理（定理 38.6）** 立得 $Z_\lambda \xrightarrow{d} \mathcal{N}(0, 1)$！$\blacksquare$

---

#### 练习 4 解答
1. 记正负部分：$f_n^+(x) := \max(p(x) - p_n(x), 0) \ge 0$，以及 $f_n^-(x) := \max(p_n(x) - p(x), 0) \ge 0$。
   首先有逐点恒等式：
   $$|p_n(x) - p(x)| \;=\; f_n^+(x) + f_n^-(x), \qquad p(x) - p_n(x) \;=\; f_n^+(x) - f_n^-(x)$$
   因为 $p_n, p$ 均为概率密度，总积分均为 $1$，故 $\int (p(x) - p_n(x))\,dx = 1 - 1 = 0$，从而 $\int f_n^+(x)\,dx = \int f_n^-(x)\,dx$！于是：
   $$\int_{-\infty}^\infty |p_n(x) - p(x)|\,dx \;=\; 2 \int_{-\infty}^\infty f_n^+(x)\,dx$$
   现在盯住 $f_n^+(x) = \max(p(x) - p_n(x), 0)$：因为 $p_n(x) \ge 0$，所以对几乎所有 $x$ 皆有完美的 **$L^1$ 控制天花板**：
   $$0 \;\le\; f_n^+(x) \;\le\; p(x), \qquad \int_{-\infty}^\infty p(x)\,dx \;=\; 1 < \infty$$
   又因 $p_n(x) \to p(x)$ a.e.，故 $f_n^+(x) \to 0$ a.e.！直接应用 **Ch 33 控制收敛定理（DCT）**，立得 $\int_{-\infty}^\infty f_n^+(x)\,dx \to 0$，从而 $\int_{-\infty}^\infty |p_n(x) - p(x)|\,dx \to 0$！
2. 对任意 Borel 集 $B \in \mathcal{B}(\mathbb{R})$，注意
   $$P(X_n \in B) - P(X \in B) \;=\; \int_B (p_n - p)\,dx \;=\; -\int_{B^c} (p_n - p)\,dx$$
   两边取绝对值并把两式相加除以 $2$：
   $$\big|P(X_n \in B) - P(X \in B)\big| \;\le\; \frac{1}{2}\left(\int_B |p_n - p|\,dx + \int_{B^c} |p_n - p|\,dx\right) \;=\; \frac{1}{2}\int_{-\infty}^\infty |p_n(x) - p(x)|\,dx$$
   右端与 $B$ 无关，取上确界立得 $\sup_{B\in\mathcal{B}(\mathbb{R})}|P(X_n\in B) - P(X\in B)| \le \frac{1}{2}\int |p_n - p|\,dx \to 0$！（特别取 $B = (-\infty, x]$ 立得全实轴一致的 $F_{X_n}(x) \to F_X(x)$，即 $X_n \xrightarrow{d} X$！）$\blacksquare$

---

#### 练习 5 解答
由**多维 CLT（推论 38.7）** 得：
$$\sqrt{n}\!\left(\begin{bmatrix}\bar{X}_n \\ \bar{Y}_n\end{bmatrix} - \begin{bmatrix}\mu_x \\ \mu_y\end{bmatrix}\right) \;\xrightarrow{d}\; \mathcal{N}\!\left(\mathbf{0},\; \begin{bmatrix}\sigma_x^2 & \sigma_{xy} \\ \sigma_{xy} & \sigma_y^2\end{bmatrix}\right)$$
定义标量函数 $g(x, y) := \dfrac{x}{y}$。因为 $\mu_y \neq 0$，$g$ 在 $(\mu_x, \mu_y)^\top$ 的邻域内无穷次可微，其 $1 \times 2$ 雅可比矩阵为：
$$\mathbf{J}_g(\mu_x, \mu_y) \;=\; \begin{bmatrix} \dfrac{\partial g}{\partial x} & \dfrac{\partial g}{\partial y} \end{bmatrix}\bigg|_{(\mu_x, \mu_y)} \;=\; \begin{bmatrix} \dfrac{1}{\mu_y} & -\dfrac{\mu_x}{\mu_y^2} \end{bmatrix}$$
套用**多维 Delta 方法（定理 38.10(3)）**，计算标量渐近方差 $\mathbf{J}_g \boldsymbol{\Sigma} \mathbf{J}_g^\top$：
$$\begin{aligned}
\mathbf{J}_g \boldsymbol{\Sigma} \mathbf{J}_g^\top
&\;=\; \begin{bmatrix} \frac{1}{\mu_y} & -\frac{\mu_x}{\mu_y^2} \end{bmatrix} \begin{bmatrix} \sigma_x^2 & \sigma_{xy} \\ \sigma_{xy} & \sigma_y^2 \end{bmatrix} \begin{bmatrix} \frac{1}{\mu_y} \\ -\frac{\mu_x}{\mu_y^2} \end{bmatrix} \\
&\;=\; \frac{\sigma_x^2}{\mu_y^2} - \frac{2\sigma_{xy}\mu_x}{\mu_y^3} + \frac{\sigma_y^2 \mu_x^2}{\mu_y^4} \;=\; \frac{\sigma_x^2 \mu_y^2 - 2\sigma_{xy}\mu_x\mu_y + \sigma_y^2 \mu_x^2}{\mu_y^4}
\end{aligned}$$
即得 $\sqrt{n}\!\left(\frac{\bar{X}_n}{\bar{Y}_n} - \frac{\mu_x}{\mu_y}\right) \xrightarrow{d} \mathcal{N}\!\left(0,\; \frac{\sigma_x^2 \mu_y^2 - 2\sigma_{xy}\mu_x\mu_y + \sigma_y^2 \mu_x^2}{\mu_y^4}\right)$！（已在脚本中经 SymPy 零差校验！）$\blacksquare$

---

#### 练习 6 解答要点
1. 对 $t \neq 0$，由独立和乘法律得 $\varphi_{S_n}(t) = \prod_{k=1}^n \varphi_{R_k}(t/2^k) = \prod_{k=1}^n \cos\!\left(\frac{t}{2^k}\right)$。两边同乘 $\sin(t/2^n)$ 并反复逆用二倍角公式 $2\sin\theta\cos\theta = \sin(2\theta)$，逐层向上折叠 $n$ 次立得：
   $$2^n \sin\!\left(\frac{t}{2^n}\right) \prod_{k=1}^n \cos\!\left(\frac{t}{2^k}\right) \;=\; \sin t \;\implies\; \varphi_{S_n}(t) \;=\; \frac{\sin t}{2^n \sin(t/2^n)}$$
   当 $n \to \infty$ 时，由 $\lim_{u\to 0}\frac{\sin u}{u} = 1$（Ch 06）得 $2^n \sin(t/2^n) = t \cdot \frac{\sin(t/2^n)}{t/2^n} \to t$，故 $\varphi_{S_n}(t) \to \frac{\sin t}{t}$（且在 $t=0$ 处等于 $1$，处处连续！），这正是 $\mathrm{Unif}(-1, 1)$ 的特征函数（Ch 35），由 Lévy 连续性定理立得 $S_n \xrightarrow{d} \mathrm{Unif}(-1, 1)$！（直觉上这正是把二进制随机展开 $0.b_1 b_2 b_3 \cdots_2$ 线性平移映射到 $[-1, 1]$！）
2. 脚本中 `40,000` 次模拟的 `sum 2^(-k) R_k` 与 $\mathrm{Unif}(-1,1)$ 的 KS 统计量仅 `0.00399`（$p = 0.5452$），实测标准差 `0.57673` 完美贴合 $1/\sqrt{3} \approx 0.57735$！而若将权重改为 $w_k = k^{-1/2}$，总方差 $B_n^2 = \sum_{k=1}^n \frac{1}{k} \sim \ln n \to \infty$，最大单项方差 $w_1^2 / B_n^2 = 1/\ln n \to 0$，满足 Lindeberg 条件，标准化和 $S_n / \sqrt{H_n}$ 立刻收敛到 $\mathcal{N}(0, 1)$！

</details>
