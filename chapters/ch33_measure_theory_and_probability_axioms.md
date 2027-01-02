# 第 33 章：测度论直觉与概率公理体系

---

## 1. 章节导读与知识坐标

- **前置依赖**：
  - [第 01 章：数理逻辑、证明方法与集合论语言](./ch01_logic_proofs_sets.md)（集合运算、De Morgan 律与等价关系）
  - [第 02 章：映射、函数、实数完备性与上下确界](./ch02_maps_reals_sup_inf.md)（原像 $f^{-1}(B)$ 保交并补运算、$\sup/\inf$ 与 $\limsup/\liminf$）
  - [第 05 章：数列极限、级数收敛与自然常数 $e$](./ch05_sequences_series_e.md)（单调有界收敛与正项级数）
  - [第 08 章：一元积分学、反常积分与微积分基本定理](./ch08_integration_improper_ftc.md)（Darboux/Riemann 积分与 **Dirichlet 函数不可积伏笔**）
  - [第 09 章：特殊函数、含参变量积分与 Dirac $\delta$](./ch09_special_functions_leibniz_dirac.md)（Leibniz 积分号下求导与 Dirac $\delta$）
  - [第 19 章：$\mathbb{R}^n$ 的度量拓扑与高维反直觉几何](./ch19_rn_topology_high_dim_geometry.md)（开集、闭集与度量拓扑）
  - [第 30 章：度量空间、巴拿赫空间与压缩映射定理](./ch30_metric_banach_fixed_point.md)（$L^p$ 空间几乎处处商空间与 $(C[0,1], \|\cdot\|_1)$ 不完备伏笔）
- **本章核心问题**：
  1. 高中概率论已经有了“古典概型”与“几何概型”，为什么现代概率、随机过程和统计论文一开篇却非要摆出那个看起来故作高深的三元组 **$(\Omega, \mathcal{F}, P)$**？难道不能直接给样本空间 $\Omega$ 的**每一个**子集都赋上概率或长度吗？（揭开 **Vitali 不可测集悖论**与“无穷多个 $0$ 相加却等于 $1$”的深层逻辑危机！）
  2. 为什么 Riemann 积分遇到极其简单的“有理点取 $1$、无理点取 $0$”的 Dirichlet 函数就当场瘫痪，且连交换极限与积分 $\lim \int f_n = \int \lim f_n$ 都要求苛刻的一致收敛？把“沿 $x$ 轴切矩形（Riemann）”反过来变成“沿 $y$ 轴分层数硬币（**Lebesgue 积分**）”后，为什么瞬间解放出三大换序神剑——**MCT、Fatou 引理与控制收敛定理 DCT**，并用 **Radon-Nikodym 导数 $\frac{dP}{dQ}$** 一统离散概率、连续密度与混合分布？
- **本章知识清单**：
  - **为什么必须建立测度论**：两大古典概率危机与 **Vitali 不可测集悖论**零跳步剖析；
  - **$\sigma$-代数（$\sigma$-Algebra）与 Borel 集 $\mathcal{B}(\mathbb{R})$**：三公理及推论、生成 $\sigma$-代数、Borel 集的四种等价生成元，以及 $\sigma$-代数作为“**信息颗粒度 / 可分辨事件库**”的本质直觉；
  - **测度与 Kolmogorov 概率空间 $(\Omega, \mathcal{F}, P)$**：一般测度（计数测度、Dirac 测度 $\delta_{x_0}$ 闭环 Ch 09、Lebesgue 测度 $\lambda$ 与零测集）、概率三公理、五大核心推论（补集、单调性、**次可加性 Union Bound**、容斥原理、以及**测度上下连续性定理**与无穷测度反例）；
  - **条件概率、全概率、贝叶斯公式与事件独立性**：条件概率本身是合法概率测度、乘法/全概率/Bayes 公式、独立 vs 互斥辨析、以及**两两独立 $\neq$ 相互独立的三硬币经典反例**；
  - **可测函数、随机变量与“几乎必然（a.s.）”**：原像可测定义与半射线便捷判别、连续函数必可测、**非负可测函数的二进简单阶梯单调逼近定理**、推前分布律 $P_X = X_\# P$ 与“几乎必然（a.s.）/ 几乎处处（a.e.）”；
  - **Lebesgue 积分四步建造法与三大收敛定理**：Riemann 横切 vs Lebesgue 竖切、四步严格构造（正式闭环 **Ch 08 Dirichlet 函数 Lebesgue 积分为 $0$** 与 **Ch 30 Riesz-Fischer $L^p$ 完备性**！）、期望 $\mathbb{E}[X]=\int_\Omega X\,dP$ 一统天下；**MCT**、**Fatou 引理（用 MCT 4 行零跳步严证 + 质量逃逸严格不等反例！）**、**控制收敛定理 DCT（用 Fatou 5 行零跳步完证 + 无 $L^1$ 控制翻车反例！）**；
  - **绝对连续 $P \ll Q$、奇异测度 $P \perp Q$ 与 Radon-Nikodym 导数 $\frac{dP}{dQ}$**：严格定义、混合测度与康托奇异分布辨析、**Radon-Nikodym 定理**与四大微积分运算法则（换测度期望公式、链式法则、逆导数法则，以及 PDF/PMF 的统一本质！）与 Lebesgue 分解直觉。

---

## 2. 从已知出发（平滑过渡）

欢迎正式开启 **第 8 卷《概率论与测度基础（从公理到集中不等式）》**！

在高中数学里，我们接触过两种看似毫不相干的概率算法：
- **离散型（掷骰子）**：把每个结果的概率**加起来** $P(A) = \sum_{x \in A} p(x)$，期望是 $\sum x p(x)$；
- **连续型（在 $[0, 1]$ 上随机扎针）**：把概率密度**积起来** $P(A) = \int_A p(x)\,dx$，期望是 $\int x p(x)\,dx$。

可是一旦深入现代数学和前沿科研论文，这套“小学加减 + 大一微积分”的拼凑体系立刻会撞上四面铜墙铁壁：
1. **混合分布无处安放**：如果一个随机变量以 $\frac{1}{3}$ 概率精准取 $0$，以 $\frac{2}{3}$ 概率服从指数分布 $\mathrm{Exp}(1)$，它既没有普通 PMF，也没有普通 PDF，期望该写求和还是写积分？
2. **“无穷多个 $0$ 相加怎么等于 $1$”的逻辑裂缝**：在 $[0, 1]$ 上均匀扎针，扎中任何一个特定实数 $x$ 的概率都是 $0$；可整个区间 $[0, 1] = \bigcup_{x\in[0,1]} \{x\}$ 是所有单点的并集，概率却是 $1$！如果允许“任意多个互斥事件概率相加”，就会瞬间推出 $1 = 0 + 0 + \cdots = 0$ 的弥天荒谬！
3. **并非所有子集都能定义长度（Vitali 悖论）**：实数轴 $[0, 1)$ 里存在极其怪异的碎片子集，无论你给它赋多大的概率（哪怕 $0$ 或 $0.0001$），只要要求“平移不变”和“可数可加”，就会立刻引发数学矛盾！
4. **Riemann 积分太脆弱**：不仅连有理数指示函数 $\mathbf{1}_{\mathbb{Q}}$（Ch 08）都积不出来，而且在 $(C[0,1], \|\cdot\|_1)$ 里还会留下不完备的断崖窟窿（Ch 30）！

1933 年，苏联数学巨匠 **Andrey Kolmogorov** 借鉴 Henri Lebesgue 的测度论，用仅仅**三条极简公理**将全部概率论彻底公理化——从此，离散求和、连续积分、混合分布、随机过程、似然比、KL 散度全部统一在同一个晶莹剔透的数学屋檐下：**$(\Omega, \mathcal{F}, P)$**！

---

## 3. 核心直觉与几何图像（Intuition First）

先在脑海里牢牢钉住四幅核心直觉图景：

1. **$\sigma$-代数 $\mathcal{F}$ = “你手里这台观测仪器的像素分辨率（合法提问清单）”**：
   - 样本空间 $\Omega$ 是宇宙中所有可能发生的精细结果，但我们绝不能对着“不可测的怪异碎屑”乱问概率。
   - **$\sigma$-代数 $\mathcal{F}$** 就是被允许询问概率的**“合法事件库”**（$\Omega$ 的一个精选子集族）。它只要求三件合情合理的事：(1) 知道全集 $\Omega$ 必然发生；(2) 如果你能判断“事件 $A$ 发没发生”，你自然也能判断“$A$ 没发生（补集 $A^c$）”；(3) 如果你能逐一判断可数个事件 $A_1, A_2, \dots$，你自然也能判断“它们至少发生了一个（可数并 $\bigcup A_n$）”。
   - 粗分辨率的仪器只能分辨少数大块（小 $\sigma$-代数）；随着时间推移收集到更多信息，你手里的 $\sigma$-代数越来越细密——这正是第 9 卷（Ch 40）随机过程**信息流（Filtration $\{\mathcal{F}_t\}$）**的物理灵魂！

2. **Riemann 横切 vs Lebesgue 竖切 = “按口袋顺序数钱 vs 按钞票面额分类数钱”**：
   - 假设你桌子上乱七八糟堆了一大堆硬币（1 角、5 角、1 元）：
   - **Riemann 积分**的做法是：**从左到右按位置（$x$ 轴）**一枚一枚捡起来相加——如果硬币堆得太乱、每毫米里既有 1 元又有 0 元（像 Dirichlet 函数），按位置根本切不出规整矩形！
   - **Lebesgue 积分**的做法截然相反：**按钞票面额（$y$ 轴值域高度）先分类！** 把所有面额 1 元的归成一堆 $E_1$、所有 5 角的归成一堆 $E_2$、所有 1 角的归成一堆 $E_3$，最后只算一次加权和：
     $$1\text{元} \times (\text{堆 }E_1\text{ 的个数}) + 0.5\text{元} \times (\text{堆 }E_2\text{ 的个数}) + \cdots$$
   - 面对 Dirichlet 函数 $\mathbf{1}_{\mathbb{Q}}$：面额只有两档——$1$（对应有理数集 $\mathbb{Q}\cap[0,1]$，可数集总长度为 $0$！）和 $0$（对应无理数集，长度为 $1$）——Lebesgue 一秒结账：$1\times 0 + 0\times 1 = \mathbf{0}$！

3. **三大收敛定理（MCT / Fatou / DCT）= “防质量偷偷逃跑的三道安检门”**：
   - 什么时候能合法交换极限和积分 $\lim_{n\to\infty}\int f_n\,d\mu = \int (\lim_{n\to\infty} f_n)\,d\mu$？
   - 交换失败只有两种死法：要么**面积横着跑去了无穷远**（如移动方块 $\mathbf{1}_{[n, n+1]}$），要么**面积竖着挤进了宽度为零的尖峰针刺**（如 $h_n(x) = n^2 x e^{-nx}$ 在 $x\to 0^+$ 炸成无穷高针尖！）。
   - **Fatou 引理**坦诚地说：质量只能“逃走损失”，绝不会凭空多出来，所以极限的面积至多 $\le$ 面积的极限（$\int \liminf f_n \le \liminf \int f_n$）；
   - **MCT（单调收敛）**封死了后退之路：$0 \le f_n \uparrow f$ 只能往上长，质量无处逃逸，必取等号；
   - **DCT（控制收敛）**最全能：只要你能给所有 $|f_n|$ 盖上一块**总面积有限的固定天花板 $g \in L^1$**（$|f_n| \le g$），质量既跑不到无穷远（尾巴被 $g$ 压死），也挤不进针尖（头顶被 $g$ 摁死），极限与积分 100% 安全互换！

4. **绝对连续 $P \ll Q$ 与 Radon-Nikodym 导数 $\frac{dP}{dQ}$ = “换一把权重刻度尺，把分布 $Q$ 重塑成分布 $P$”**：
   - 什么叫 $P$ 关于 $Q$ 绝对连续（$P \ll Q$）？大白话就是：**“凡是 $Q$ 觉得概率为 $0$ 的盲区，$P$ 也绝不允许在那里偷偷藏质量！”**
   - 只要满足这个条件，你就可以把 $P$ 完完全全看成是在 $Q$ 的每一处微元上乘了一个局部“放大/缩小倍率因子” $\frac{dP}{dQ}(x)$（就像把质量密度看成体积微元的倍率因子一样！）：在 $P$ 更看重的地方 $\frac{dP}{dQ} > 1$，在 $P$ 冷落的地方 $\frac{dP}{dQ} < 1$！于是算 $P$ 下的期望，只需把 $Q$ 下的样本乘上倍率权重 $\frac{dP}{dQ}$ 求平均即可——这正是现代统计重要性采样与随机微积分 Girsanov 定理的唯一底座！

---

## 4. 严谨定义、核心定理与无跳步推导（Rigorous Core）

### 4.1 为什么不能给所有子集都赋概率？（Vitali 不可测集悖论）

先用一段极短却震撼人心的反证法，彻底打消“为什么不能直接取 $\mathcal{F} = 2^\Omega$（幂集）”的疑问！

#### 定理 33.1（Vitali 不可测集定理）
**不存在**定义在 $[0, 1)$ 的**全体子集** $2^{[0, 1)}$ 上的函数 $\mu: 2^{[0, 1)} \to [0, \infty]$，能够同时满足以下三条看似天经地义的几何直觉：
1. **归一化**：$\mu([0, 1)) = 1$；
2. **可数可加性**：对任意两两不相交的**可数**子集列 $\{A_k\}_{k=1}^\infty$，$\mu\!\left(\bigcup_{k=1}^\infty A_k\right) = \sum_{k=1}^\infty \mu(A_k)$；
3. **模 $1$ 平移不变性**：对任意 $A \subseteq [0, 1)$ 与平移量 $r \in [0, 1)$，记模 $1$ 平移集 $A \oplus r := \{(x + r) \bmod 1 : x \in A\}$，恒有 $\mu(A \oplus r) = \mu(A)$。

**【零跳步反证证明（借助 Ch 01 等价关系 + 选择公理！）】**
假设这样的 $\mu$ 存在。在 $[0, 1)$ 上定义二元关系：$x \sim y \iff x - y \in \mathbb{Q}$（相差一个有理数）。易验 $\sim$ 满足自反、对称、传递性，是 $[0, 1)$ 上的等价关系，将 $[0, 1)$ 划分为两两不相交的等价类。
利用选择公理，从每一个等价类中**恰好挑出一个代表元**，组成集合 $V \subseteq [0, 1)$（称为 **Vitali 集**）。
因为有理数集 $\mathbb{Q} \cap [0, 1)$ 是**可数集**，可将其全部元素列举为 $\{r_1, r_2, r_3, \dots\}$。考察可数族平移集 $\{V \oplus r_k\}_{k=1}^\infty$：
1. **两两不相交**：若 $z \in (V \oplus r_j) \cap (V \oplus r_k)$，则存在 $v_1, v_2 \in V$ 使 $v_1 + r_j \equiv v_2 + r_k \pmod 1 \implies v_1 - v_2 \in \mathbb{Q}$，故 $v_1 \sim v_2$；由于 $V$ 在每个等价类里只取了唯一代表元，必有 $v_1 = v_2$，进而 $r_j = r_k \implies j = k$！
2. **并集覆盖整个 $[0, 1)$**：对任意 $x \in [0, 1)$，必存在其所属等价类的代表元 $v \in V$ 使 $x - v \in \mathbb{Q}$，故 $r := (x - v) \bmod 1 \in \mathbb{Q} \cap [0, 1)$ 恰等于某个 $r_k$，于是 $x = v \oplus r_k \in V \oplus r_k$！从而 $[0, 1) = \bigsqcup_{k=1}^\infty (V \oplus r_k)$！
3. **导出荒谬矛盾**：套用三条性质，令 $c := \mu(V) \in [0, 1]$：
   $$1 \;=\; \mu([0, 1)) \;=\; \sum_{k=1}^\infty \mu(V \oplus r_k) \;=\; \sum_{k=1}^\infty \mu(V) \;=\; \sum_{k=1}^\infty c$$
   - 若 $c = 0$，右端无穷个 $0$ 相加 $= 0 \neq 1$；
   - 若 $c > 0$，右端无穷个正数 $c$ 相加 $= +\infty \neq 1$！
   无论 $c$ 取何值都轰然矛盾！因此，**为了保住可数可加性与平移不变性，我们必须忍痛把像 $V$ 这样的怪胎子集踢出“可测事件库 $\mathcal{F}$”！** $\blacksquare$

---

### 4.2 $\sigma$-代数、Borel 集与 Kolmogorov 概率空间 $(\Omega, \mathcal{F}, P)$

#### 定义 33.1（$\sigma$-代数与可测空间，$\sigma$-Algebra & Measurable Space）
设 $\Omega$ 为非空集合（在概率论中称为**样本空间，Sample Space**）。$\Omega$ 的一个子集族 $\mathcal{F} \subseteq 2^\Omega$ 称为 $\Omega$ 上的一个 **$\sigma$-代数（$\sigma$-Algebra / $\sigma$-Field）**，如果满足三条公理：
1. **（含全集）** $\Omega \in \mathcal{F}$；
2. **（对补集封闭）** 若 $A \in \mathcal{F}$，则 $A^c := \Omega \setminus A \in \mathcal{F}$；
3. **（对可数并封闭）** 若 $A_1, A_2, \dots \in \mathcal{F}$，则 $\bigcup_{n=1}^\infty A_n \in \mathcal{F}$。

二元组 $(\Omega, \mathcal{F})$ 称为**可测空间（Measurable Space）**，$\mathcal{F}$ 中的每个集合称为**可测集（事件，Event）**。

*(直接推论：$\emptyset = \Omega^c \in \mathcal{F}$；由 Ch 01 De Morgan 律 $\bigcap_{n=1}^\infty A_n = \left(\bigcup_{n=1}^\infty A_n^c\right)^c \in \mathcal{F}$，故 $\mathcal{F}$ 自动对**可数交**、**有限并/交**、**集合差 $A\setminus B = A\cap B^c$** 全部封闭！但注意：对**不可数并**一般不封闭！)*

- **生成 $\sigma$-代数（Generated $\sigma$-Algebra）**：对任意子集族 $\mathcal{C} \subseteq 2^\Omega$，包含 $\mathcal{C}$ 的所有 $\sigma$-代数的交集仍是 $\sigma$-代数（易验交集保三公理！），称为由 $\mathcal{C}$ 生成的最小 $\sigma$-代数，记作 $\sigma(\mathcal{C})$。
- **Borel $\sigma$-代数（Borel $\sigma$-Algebra，记作 $\mathcal{B}(\mathbb{R})$ 或 $\mathcal{B}(\mathbb{R}^d)$）**：由 $\mathbb{R}$（或 $\mathbb{R}^d$）中全体**开集**生成的 $\sigma$-代数！
  > 💡 **四类等价生成元**：在 $\mathbb{R}$ 上，全体开集、全体闭集、全体开区间 $(a, b)$、以及全体左闭或右闭半射线 $(-\infty, x]$ 生成的最小 $\sigma$-代数**100% 完全相同，都是 $\mathcal{B}(\mathbb{R})$**！（例如 $(-\infty, x] = \bigcap_{n=1}^\infty (-\infty, x + \frac{1}{n})$ 是可数个开集之交；反之任意开区间 $(a, b) = \bigcup_{n=1}^\infty (-\infty, b - \frac{1}{n}] \setminus (-\infty, a]$！）因此所有区间、开集、闭集、单点集、有理数集 $\mathbb{Q}$、康托集全都乖乖躺在 $\mathcal{B}(\mathbb{R})$ 里——你在工程和常规数学里徒手写得出来的集合，几乎 100% 都是 Borel 集！

#### 定义 33.2（测度与 Kolmogorov 概率空间）
设 $(\Omega, \mathcal{F})$ 为可测空间。映射 $\mu: \mathcal{F} \to [0, +\infty]$ 称为**测度（Measure）**，如果满足：
1. **（空集零测）** $\mu(\emptyset) = 0$；
2. **（可数可加性，Countable Additivity / $\sigma$-Additivity）** 对任意两两不相交的可测集列 $\{A_n\}_{n=1}^\infty \subseteq \mathcal{F}$（即 $i\neq j \implies A_i \cap A_j = \emptyset$）：
   $$\mu\!\left(\bigcup_{n=1}^\infty A_n\right) \;=\; \sum_{n=1}^\infty \mu(A_n) \tag{33.1}$$

三元组 $(\Omega, \mathcal{F}, \mu)$ 称为**测度空间**。如果额外满足**$\mu(\Omega) = 1$**，通常记作 $P$，称三元组 **$(\Omega, \mathcal{F}, P)$ 为 Kolmogorov 概率空间（Probability Space）**，$P$ 为**概率测度**！
*(注：若存在可数族 $E_n \in \mathcal{F}$ 使 $\Omega = \bigcup_{n=1}^\infty E_n$ 且 $\mu(E_n) < \infty$，称 $\mu$ 为 **$\sigma$-有限测度**——例如 $\mathbb{R}$ 上的 Lebesgue 测度 $\lambda$，因为 $\mathbb{R} = \bigcup_{n=1}^\infty [-n, n]$！概率测度更强，是有限测度。)*

#### 四大基础测度模型速览
1. **计数测度（Counting Measure）**：$\mu_{\#}(A) := |A|$（有限集取元素个数，无限集取 $+\infty$），离散求和的底层测度；
2. **Dirac 点测度（Dirac Measure，跨章闭环 Ch 09！）**：固定 $x_0 \in \Omega$，定义 $\delta_{x_0}(A) := \mathbf{1}_A(x_0) = \begin{cases}1, & x_0\in A\\ 0, & x_0\notin A\end{cases}$！它是一个合法的概率测度，所有质量 $1$ 精准锁在单点 $x_0$ 上，于是 $\int_\Omega f\,d\delta_{x_0} = f(x_0)$！
3. **Lebesgue 测度（Lebesgue Measure $\lambda$）**：$(\mathbb{R}, \mathcal{B}(\mathbb{R}))$ 上唯一满足区间长度公式 $\lambda([a, b]) = b - a$ 的平移不变测度（高维 $\mathbb{R}^d$ 上满足超矩形体积 $\prod(b_i - a_i)$）。
   - **零测集（Null Set）**：满足 $\lambda(N) = 0$ 的集合。任意单点 $\{x\}$ 测度为 $0$，从而**任意可数集（如全体有理数 $\mathbb{Q}$！）测度均为 $\lambda(\mathbb{Q}) = \sum_{q\in\mathbb{Q}} \lambda(\{q\}) = 0$**！
   - *(惊人补充：零测集未必可数！著名的三分 **康托集（Cantor Set）** 每次挖掉中间三分之一，总挖掉长度 $\frac{1}{3}+\frac{2}{9}+\frac{4}{27}+\cdots = 1$，故 $\lambda(C) = 0$，但康托集却是**不可数集**！)*

#### 定理 33.2（概率测度的五大核心性质与上下连续性定理）
在概率空间 $(\Omega, \mathcal{F}, P)$（及适当条件下的测度空间）中，对任意事件 $A, B, A_n \in \mathcal{F}$：
1. **补集与单调性**：$P(A^c) = 1 - P(A)$；若 $A \subseteq B$，则 $P(B \setminus A) = P(B) - P(A)$ 且 $P(A) \le P(B)$；
2. **可数次可加性（Union Bound / Boole 不等式，第 37 章集中不等式超高频！）**：对**未必互斥**的可数事件列 $\{A_n\}$：
   $$P\!\left(\bigcup_{n=1}^\infty A_n\right) \;\le\; \sum_{n=1}^\infty P(A_n) \tag{33.2}$$
3. **下连续性（递增事件列极限）**：若 $A_1 \subseteq A_2 \subseteq \cdots$（记 $A_n \uparrow A := \bigcup_{n=1}^\infty A_n$），则：
   $$\lim_{n\to\infty} P(A_n) \;=\; P\!\left(\bigcup_{n=1}^\infty A_n\right) \tag{33.3}$$
4. **上连续性（递减事件列极限）**：若 $A_1 \supseteq A_2 \supseteq \cdots$（记 $A_n \downarrow A := \bigcap_{n=1}^\infty A_n$），则：
   $$\lim_{n\to\infty} P(A_n) \;=\; P\!\left(\bigcap_{n=1}^\infty A_n\right) \tag{33.4}$$

**【零跳步完整证明（核心技巧：把任意并拆成两两不相交的“剥洋葱圆环”！）】**
- **证（2）Union Bound**：构造不相交剥壳序列 $B_1 := A_1$，$B_n := A_n \setminus \bigcup_{k=1}^{n-1} A_k$（$n\ge 2$）。显然 $\{B_n\}$ 两两不相交、$B_n \subseteq A_n$ 且 $\bigcup_{n=1}^\infty B_n = \bigcup_{n=1}^\infty A_n$！由可数可加性与单调性：
  $$P\!\left(\bigcup_{n=1}^\infty A_n\right) \;=\; P\!\left(\bigcup_{n=1}^\infty B_n\right) \;=\; \sum_{n=1}^\infty P(B_n) \;\le\; \sum_{n=1}^\infty P(A_n)$$
- **证（3）下连续性**：设 $A_1 \subseteq A_2 \subseteq \cdots$，记 $A_0 := \emptyset$，定义不相交圆环 $D_n := A_n \setminus A_{n-1}$。则 $\bigcup_{k=1}^n D_k = A_n$ 且 $\bigsqcup_{n=1}^\infty D_n = \bigcup_{n=1}^\infty A_n$。由可数可加性与级数定义：
  $$P\!\left(\bigcup_{n=1}^\infty A_n\right) \;=\; \sum_{n=1}^\infty P(D_n) \;=\; \lim_{N\to\infty}\sum_{n=1}^N P(D_n) \;=\; \lim_{N\to\infty} P(A_N)$$
- **证（4）上连续性**：设 $A_1 \supseteq A_2 \supseteq \cdots$，取补集得递增列 $A_1^c \subseteq A_2^c \subseteq \cdots$ 且 $\bigcup_{n=1}^\infty A_n^c = \left(\bigcap_{n=1}^\infty A_n\right)^c$。对 $\{A_n^c\}$ 套用（3）并用 $P(E^c) = 1 - P(E)$ 立得 $1 - P(\bigcap A_n) = \lim_{n\to\infty}(1 - P(A_n))$，整理即证（33.4）！$\blacksquare$

> ⚠️ **一般测度空间的陷阱警告（上连续性必须要求 $\mu(A_1) < \infty$！）**：
> 式（33.3）下连续性对**任意测度**（含无穷测度）恒成立；但式（33.4）上连续性在**无穷测度**上若缺少“存在某 $k$ 使 $\mu(A_k) < \infty$”，会当场崩溃！
> **经典反例**：在 $(\mathbb{R}, \mathcal{B}(\mathbb{R}), \lambda)$ 上取递减射线 $A_n := [n, +\infty)$。显然 $A_1 \supseteq A_2 \supseteq \cdots$ 且 $\bigcap_{n=1}^\infty A_n = \emptyset$（$\lambda(\emptyset) = 0$），但对一切 $n$ 均有 $\lambda(A_n) = +\infty$，故 $\lim_{n\to\infty}\lambda(A_n) = +\infty \neq 0$！概率空间因 $P(\Omega) = 1 < \infty$ 自动免于此劫！

---

### 4.3 条件概率、全概率、贝叶斯公式与独立性

设 $(\Omega, \mathcal{F}, P)$ 为概率空间，事件 $B \in \mathcal{F}$ 满足 $P(B) > 0$。
1. **条件概率（Conditional Probability）**：定义 $P(A \mid B) := \dfrac{P(A \cap B)}{P(B)}$（$\forall A \in \mathcal{F}$）。
   *(关键结构性质：固定 $B$ 后，映射 $A \mapsto P(A \mid B)$ 本身完全满足 Kolmogorov 概率三公理，因此它是一个货真价实的概率测度——几何上即“把世界缩小到 $B$ 里并按 $1/P(B)$ 重新归一化”！)*
2. **乘法公式**：对 $P(A_1\cap\cdots\cap A_{n-1}) > 0$，反复展开立得 $P(A_1\cap\cdots\cap A_n) = P(A_1)P(A_2\mid A_1)\cdots P(A_n\mid A_1\cap\cdots\cap A_{n-1})$。
3. **全概率公式与贝叶斯公式（Law of Total Probability & Bayes' Theorem）**：设 $\{B_k\}_{k=1}^\infty \subseteq \mathcal{F}$ 是 $\Omega$ 的可数不相交划分（$\bigsqcup B_k = \Omega,\; P(B_k) > 0$），则对任意 $A \in \mathcal{F}$：
   $$P(A) \;=\; \sum_{k=1}^\infty P(A \cap B_k) \;=\; \sum_{k=1}^\infty P(A \mid B_k)\,P(B_k) \tag{33.5}$$
   进一步若 $P(A) > 0$，立刻得**贝叶斯公式**：
   $$P(B_j \mid A) \;=\; \frac{P(A \mid B_j)\,P(B_j)}{\sum_{k=1}^\infty P(A \mid B_k)\,P(B_k)} \tag{33.6}$$
4. **事件独立性（Independence）**：
   - 两事件 $A, B$ 独立 $\iff P(A \cap B) = P(A)P(B)$（与**互斥** $A\cap B=\emptyset$ 截然不同！两个正概率事件若互斥，则 $P(A\cap B) = 0 \neq P(A)P(B) > 0$，它们反而极度**负相关/不独立**！）；
   - 有限事件族 $A_1, \dots, A_n$ **相互独立（Mutually Independent）**，要求对**每一个**非空指标子集 $\{i_1,\dots,i_k\} \subseteq \{1,\dots,n\}$（共 $2^n - n - 1$ 条等式！）同时成立：
     $$P(A_{i_1} \cap \cdots \cap A_{i_k}) \;=\; \prod_{j=1}^k P(A_{i_j})$$
   - **⚠️ 易错警钟**：仅仅验证两两独立（$k=2$）**推不出**相互独立！（见例题 33.1 经典两枚硬币三事件反例！）

---

### 4.4 可测函数、随机变量、推前测度与“几乎必然（a.s.）”

#### 定义 33.3（可测函数与随机变量，Measurable Function & Random Variable）
设 $(\Omega, \mathcal{F})$ 为可测空间。映射 $X: \Omega \to \mathbb{R}$ 称为 **$\mathcal{F}$-可测函数**（在概率空间 $(\Omega, \mathcal{F}, P)$ 上称为**实值随机变量，Random Variable**），如果对每一个 Borel 集 $B \in \mathcal{B}(\mathbb{R})$，其原像都是 $\mathcal{F}$ 中的合法事件：
$$X^{-1}(B) \;:=\; \big\{\omega \in \Omega : X(\omega) \in B\big\} \;\in\; \mathcal{F} \tag{33.7}$$
*(一句话本质：随机变量根本不是“随机的数”，而是一个**把样本空间 $\Omega$ 映到实轴 $\mathbb{R}$ 的确定性可测函数**！它要求“$X$ 落在任意实数区间 $B$ 内”这件事必须是 $\mathcal{F}$ 中可问概率的合法事件！)*

#### 命题 33.1（可测性便捷判别、推前分布律与简单函数逼近定理）
1. **半射线一步判别**：$X: \Omega \to \mathbb{R}$ 是随机变量 $\iff \forall x \in \mathbb{R},\; \{X \le x\} := \{\omega : X(\omega) \le x\} \in \mathcal{F}$！
   *(零跳步证明：集合族 $\mathcal{G} := \{B \subseteq \mathbb{R} : X^{-1}(B) \in \mathcal{F}\}$ 由 Ch 02 原像保补集与可数并立知本身是一个 $\sigma$-代数！既然它包含了所有半射线 $(-\infty, x]$，就必然包含它们生成的最小 $\sigma$-代数 $\mathcal{B}(\mathbb{R})$！)* $\blacksquare$
   - 推论：一切连续函数 $g: \mathbb{R}\to\mathbb{R}$ 必为 Borel 可测函数（开集原像皆开）；随机变量的加减乘除、$\max/\min$、$\sup_n X_n, \inf_n X_n, \limsup_n X_n, \liminf_n X_n$ 及极限函数**统统依然是随机变量**！
2. **推前测度 / 分布律（Pushforward Measure / Law of $X$）**：每个随机变量 $X$ 自然在 $(\mathbb{R}, \mathcal{B}(\mathbb{R}))$ 上诱导出一个概率测度 $P_X$（也记作 $X_\# P$ 或 $\mathcal{L}(X)$）：
   $$P_X(B) \;:=\; P\big(X^{-1}(B)\big) \;=\; P(X \in B) \qquad (\forall B \in \mathcal{B}(\mathbb{R}))$$
3. **几乎必然（Almost Surely, a.s.）与几乎处处（Almost Everywhere, a.e.）**：
   称某性质（如 $X = Y$ 或 $X_n \to X$）**几乎必然成立**（在一般测度空间称**几乎处处成立**），是指该性质**不成立的例外集合**包含于某个零测事件 $N \in \mathcal{F}$（$P(N) = 0$），即 $P(\{\omega : X(\omega) = Y(\omega)\}) = 1$。
4. **简单函数单调逼近定理（Lebesgue 积分的核心阶梯！）**：
   称只取有限个实值且可测的函数 $s(\omega) = \sum_{k=1}^m a_k \mathbf{1}_{A_k}(\omega)$（$A_k \in \mathcal{F}$ 两两不相交）为**简单函数（Simple Function）**。
   **对任意非负可测函数 $f: \Omega \to [0, +\infty]$，必存在一列非负简单函数 $\{s_n\}_{n=1}^\infty$ 满足 $0 \le s_1 \le s_2 \le \cdots \uparrow f$ 逐点递增收敛！**
   *(显式二进构造：把值域 $[0, n)$ 按步长 $2^{-n}$ 切成 $n 2^n$ 层，高于 $n$ 的统一截断为 $n$：*
   $$s_n(\omega) \;:=\; \sum_{k=0}^{n 2^n - 1} \frac{k}{2^n}\,\mathbf{1}_{\{\frac{k}{2^n} \le f(\omega) < \frac{k+1}{2^n}\}}(\omega) \;+\; n\,\mathbf{1}_{\{f(\omega) \ge n\}}(\omega) \tag{33.8}$$
   *易验每步 $s_{n+1}$ 恰把 $s_n$ 的每个区间一分为二故 $s_n \le s_{n+1}$，且当 $f(\omega) < \infty$ 且 $n > f(\omega)$ 时 $0 \le f(\omega) - s_n(\omega) < 2^{-n} \to 0$；当 $f(\omega) = \infty$ 时 $s_n(\omega) = n \to \infty$！)* $\blacksquare$

---

### 4.5 Lebesgue 积分四步建造法与三大收敛定理（MCT / Fatou / DCT）

在任意测度空间 $(\Omega, \mathcal{F}, \mu)$ 上，Lebesgue 积分按“从最简单积木逐级搭高楼”的**标准四步法**严格建成：

1. **第 1 步（指示函数）**：对 $A \in \mathcal{F}$，定义 $\int_\Omega \mathbf{1}_A\,d\mu := \mu(A)$；
2. **第 2 步（非负简单函数）**：对 $s = \sum_{k=1}^m a_k \mathbf{1}_{A_k}$（$a_k \ge 0,\; A_k\in\mathcal{F}$ 不相交，约定 $0 \cdot \infty = 0$），定义：
   $$\int_\Omega s\,d\mu \;:=\; \sum_{k=1}^m a_k\,\mu(A_k) \;\in\; [0, +\infty]$$
   *(即把每种面额 $a_k$ 乘以它对应的原像集合总测度 $\mu(A_k)$！容易验证与表示法无关，且满足线性性与单调性。)*
3. **第 3 步（任意非负可测函数 $f: \Omega \to [0, +\infty]$）**：用一切垫在 $f$ 下方的非负简单函数取上确界：
   $$\int_\Omega f\,d\mu \;:=\; \sup\left\{\int_\Omega s\,d\mu \;:\; s \text{ 为简单函数且 } 0 \le s \le f\right\} \;\in\; [0, +\infty] \tag{33.9}$$
4. **第 4 步（一般实值可测函数 $f: \Omega \to \mathbb{R}$）**：拆成非负的**正部** $f^+ := \max(f, 0)$ 与**负部** $f^- := \max(-f, 0)$（满足 $f = f^+ - f^-$ 且 $|f| = f^+ + f^-$）。只要 $\int_\Omega |f|\,d\mu = \int_\Omega f^+\,d\mu + \int_\Omega f^-\,d\mu < \infty$（记作 **$f \in L^1(\mu)$**），定义：
   $$\int_\Omega f\,d\mu \;:=\; \int_\Omega f^+\,d\mu - \int_\Omega f^-\,d\mu \tag{33.10}$$

> 💡 **三场跨章大闭环瞬间完成！**
> 1. **闭环 Ch 08 Dirichlet 函数悬案**：$\mathbf{1}_{\mathbb{Q}\cap[0,1]}$ 本身就是第 1 步最简单的指示函数！其 Lebesgue 积分一步即得 $\int_{[0,1]} \mathbf{1}_{\mathbb{Q}}\,d\lambda = \lambda(\mathbb{Q}\cap[0,1]) = \mathbf{0}$！同时，任何 $[a, b]$ 上 Riemann 可积的函数必 Lebesgue 可积且两者积分值 100% 相等！
> 2. **统一全书概率期望**：在概率空间 $(\Omega, \mathcal{F}, P)$ 上，随机变量 $X \in L^1(P)$ 的**数学期望**统一定义为 $\mathbb{E}[X] := \int_\Omega X\,dP$！当 $P$ 是离散测度时自动退化为 $\sum x_k p_k$，当 $P$ 有密度时退化为 $\int x p(x)\,dx$，当 $P$ 是混合测度时二者自动并肩求和！
> 3. **闭环 Ch 30 $L^p$ 完备性（Riesz-Fischer 定理）**：利用下面马上证出的 MCT 与 Fatou 引理，Ch 30 中缺失的 $L^p(\mu)$（$1\le p\le\infty$）完备性（补齐 $(C[0,1], \|\cdot\|_1)$ 断崖窟窿！）便一举彻底打通！

#### 定理 33.3（Lebesgue 积分三大收敛定理：MCT、Fatou 引理与 DCT！）

设 $(\Omega, \mathcal{F}, \mu)$ 为测度空间，$\{f_n\}_{n=1}^\infty$ 为可测函数列：

1. **单调收敛定理（Monotone Convergence Theorem, MCT — Beppo Levi）**：
   若 $0 \le f_1 \le f_2 \le \cdots$ 几乎处处单调递增且 $f_n \to f$ a.e.，则：
   $$\lim_{n\to\infty} \int_\Omega f_n\,d\mu \;=\; \int_\Omega f\,d\mu \qquad (\text{允许两侧同时为 } +\infty!) \tag{33.11}$$
   *(推论：**非负级数 Tonelli 求和换序**：对任意非负可测函数列 $u_k \ge 0$，永远无条件成立 $\int_\Omega \sum_{k=1}^\infty u_k\,d\mu = \sum_{k=1}^\infty \int_\Omega u_k\,d\mu$！)*

2. **Fatou 引理（Fatou's Lemma）**：
   若对所有 $n$ 均有 $f_n \ge 0$ a.e.（**只需非负，无需单调、无需收敛、无需控制函数！**），则：
   $$\int_\Omega \left(\liminf_{n\to\infty} f_n\right) d\mu \;\le\; \liminf_{n\to\infty} \int_\Omega f_n\,d\mu \tag{33.12}$$

3. **控制收敛定理（Dominated Convergence Theorem, DCT — Lebesgue）**：
   若 $f_n \to f$ a.e.，且存在一个**与 $n$ 无关的非负可积控制函数 $g \in L^1(\mu)$**（即 $\int_\Omega g\,d\mu < \infty$！）使得对一切 $n$ 均有 $|f_n| \le g$ a.e.，则 $f \in L^1(\mu)$，且：
   $$\lim_{n\to\infty} \int_\Omega |f_n - f|\,d\mu \;=\; 0, \qquad \lim_{n\to\infty} \int_\Omega f_n\,d\mu \;=\; \int_\Omega f\,d\mu \tag{33.13}$$

**【零跳步完整核心证明（亲眼见证 MCT $\implies$ Fatou $\implies$ DCT 的惊艳多米诺骨牌！）】**
*(先给出 MCT 证明要点，再 100% 零跳步严证 Fatou 与 DCT！)*
- **MCT 证明核心（$\alpha$-缩放借下连续性）**：由 $f_n \le f$ 立得 $\lim_{n\to\infty}\int f_n\,d\mu \le \int f\,d\mu$。为证反向 $\ge$，由上确界定义（33.9），只需对任意满足 $0 \le s \le f$ 的简单函数 $s$ 与任意常数 $\alpha \in (0, 1)$ 证明 $\alpha\int s\,d\mu \le \lim_{n\to\infty}\int f_n\,d\mu$！
  定义递增可测集列 $E_n := \{\omega : f_n(\omega) \ge \alpha\,s(\omega)\}$。因 $f_n \uparrow f \ge s$ 且 $\alpha < 1$，对任何 $\omega$（若 $s(\omega)=0$ 则 $\omega\in E_1$；若 $s(\omega)>0$ 则 $\alpha s(\omega) < f(\omega)$ 故充分大 $n$ 必落入 $E_n$），有 **$E_n \uparrow \Omega$**！在 $E_n$ 上 $f_n \ge \alpha s\,\mathbf{1}_{E_n}$，积分得：
  $$\int_\Omega f_n\,d\mu \;\ge\; \int_{E_n} f_n\,d\mu \;\ge\; \alpha\int_{E_n} s\,d\mu \;=\; \alpha\sum_{k=1}^m a_k\,\mu(A_k \cap E_n)$$
  因为 $A_k \cap E_n \uparrow A_k$，由**测度下连续性（33.3）**令 $n \to \infty$ 得 $\lim_{n\to\infty}\int f_n\,d\mu \ge \alpha\sum a_k \mu(A_k) = \alpha\int s\,d\mu$！最后令 $\alpha \to 1^-$ 并对所有 $0\le s\le f$ 取上确界，立证 $\lim\int f_n\,d\mu \ge \int f\,d\mu$！$\blacksquare$

- **用 MCT 4 行零跳步严证 Fatou 引理（33.12）**：
  对每个 $k \ge 1$，定义尾下确界函数 $g_k(\omega) := \inf_{n \ge k} f_n(\omega) \ge 0$。
  1. 显然 $0 \le g_1 \le g_2 \le \cdots$ 单调递增，且按 $\liminf$ 定义（Ch 02）恰有 $g_k \uparrow \liminf_{n\to\infty} f_n$！
  2. 对每个固定 $k$ 与一切 $n \ge k$，因 $g_k \le f_n$，由积分单调性有 $\int g_k\,d\mu \le \int f_n\,d\mu$；对右端取 $n \ge k$ 的下确界得 $\int g_k\,d\mu \le \inf_{n \ge k} \int f_n\,d\mu$！
  3. 两边令 $k \to \infty$：左端由 **MCT（33.11）** 精准等于 $\int (\liminf_{n\to\infty} f_n)\,d\mu$，右端按定义恰是 $\liminf_{n\to\infty}\int f_n\,d\mu$！完证！$\blacksquare$

- **用 Fatou 引理 5 行零跳步严证控制收敛定理 DCT（33.13）**：
  1. 因 $|f_n| \le g$ a.e. 且 $f_n \to f$ a.e.，故 $|f| \le g$ a.e.，从而 $f \in L^1(\mu)$ 且三角不等式给出 $|f_n - f| \le |f_n| + |f| \le 2g$ a.e.！
  2. **巧思：构造非负函数 $h_n := 2g - |f_n - f| \ge 0$ a.e.！**（注意它非负才能合法套 Fatou 引理！）
  3. 对非负列 $\{h_n\}$ 直接套用 Fatou 引理（33.12），注意 $\liminf_{n\to\infty} h_n = 2g - 0 = 2g$ a.e.：
     $$\int_\Omega 2g\,d\mu \;=\; \int_\Omega \liminf_{n\to\infty}\big(2g - |f_n - f|\big)\,d\mu \;\le\; \liminf_{n\to\infty}\int_\Omega \big(2g - |f_n - f|\big)\,d\mu \;=\; \int_\Omega 2g\,d\mu - \limsup_{n\to\infty}\int_\Omega |f_n - f|\,d\mu$$
  4. **关键一击（动用 $\int g\,d\mu < \infty$！）**：正因为 $\int_\Omega 2g\,d\mu < \infty$ 是一个**有限实数**，我们才能合法从两边同时减掉它（绝不会出现 $\infty - \infty$！），瞬间得到：
     $$0 \;\le\; -\limsup_{n\to\infty}\int_\Omega |f_n - f|\,d\mu \;\implies\; \limsup_{n\to\infty}\int_\Omega |f_n - f|\,d\mu \;\le\; 0 \;\implies\; \lim_{n\to\infty}\int_\Omega |f_n - f|\,d\mu \;=\; 0$$
  5. 最后由 $\left|\int f_n\,d\mu - \int f\,d\mu\right| \le \int |f_n - f|\,d\mu \to 0$ 立证 $\lim\int f_n\,d\mu = \int f\,d\mu$！$\blacksquare$

> ⚠️ **三大定理条件缺失反例速查**：
> - **MCT 改成递减无 $L^1$ 上界必翻车**：在 $\mathbb{R}$ 上取 $f_n(x) = \mathbf{1}_{[n, \infty)}(x) \downarrow 0$，但 $\int f_n\,d\lambda = \infty \not\to 0$！
> - **Fatou 为何不能取等号**：在 $\mathbb{R}$ 上移动脉冲 $\mathbf{1}_{[n, n+1]} \to 0$（质量逃往无穷远），或在 $[0, 1]$ 上尖峰 $h_n(x) = n^2 x e^{-nx} \to 0$（质量逃进原点针尖），两者均是 $0 = \int \liminf < \liminf \int = 1$！
> - **DCT 缺少“与 $n$ 无关的公共 $L^1$ 天花板 $g$”必翻车**：对 $h_n(x) = n^2 x e^{-nx}$，每个 $h_n$ 自身都在 $L^1[0, 1]$ 里（面积 $\le 1$），但它们的**逐点上包络** $\sup_n h_n(x) \sim \frac{1}{e x}$ 在 $[0, 1]$ 上积分 $\int_0^1 \frac{dx}{x} = +\infty \notin L^1$！找不到公共 $L^1$ 天花板，交换极限与积分瞬间炸毁！

---

### 4.6 绝对连续性 $P \ll Q$、奇异测度 $P \perp Q$ 与 Radon-Nikodym 导数 $\frac{dP}{dQ}$

读信息论（Ch 48 KL 散度）、随机微积分（Ch 42 Girsanov 定理）或现代数理统计论文时，几乎页页都会撞见这两个神秘符号：**$P \ll Q$** 与 **$\dfrac{dP}{dQ}$**。今天我们彻底把它讲透！

#### 定义 33.4（绝对连续与相互奇异，Absolute Continuity & Mutual Singularity）
设 $\mu, \nu$ 是同一个可测空间 $(\Omega, \mathcal{F})$ 上的两个测度（最常见为两个概率测度 $P, Q$）：
1. **绝对连续（Absolutely Continuous，记作 $P \ll Q$，也称 $Q$ 支配 $P$）**：
   $$P \ll Q \;\iff\; \forall A \in \mathcal{F},\quad Q(A) = 0 \implies P(A) = 0 \tag{33.14}$$
   *(等价直觉：在 $Q$ 认为绝不可能发生的零测集上，$P$ 也绝不允许发生！若同时有 $P \ll Q$ 且 $Q \ll P$，称 $P$ 与 $Q$ **等价测度，Equivalent Measures**，记作 $P \sim Q$——两者拥有完全相同的零测集！)*
2. **相互奇异（Mutually Singular，记作 $P \perp Q$）**：
   存在事件 $E \in \mathcal{F}$，使得 $P$ 把全部质量都放在 $E$ 里、$Q$ 把全部质量都放在补集 $E^c$ 里：
   $$P(E^c) = 0 \quad \text{且} \quad Q(E) = 0$$
   *(经典例子：Dirac 测度 $\delta_0$ 与 Lebesgue 测度 $\lambda$ 相互奇异 $\delta_0 \perp \lambda$——只需取 $E = \{0\}$，有 $\delta_0(\{0\}^c)=0$ 且 $\lambda(\{0\})=0$！)*

#### 定理 33.4（Radon-Nikodym 定理与四大黄金微积分法则）
设 $\mu, \nu$ 是 $(\Omega, \mathcal{F})$ 上的两个 **$\sigma$-有限测度**（任意概率测度自动满足！）。如果 **$\mu \ll \nu$**，则存在一个几乎处处（$\nu$-a.e.）**唯一**的非负可测函数 $f: \Omega \to [0, \infty)$，使得对每一个可测集 $A \in \mathcal{F}$ 恒成立：
$$\mu(A) \;=\; \int_A f\,d\nu \tag{33.15}$$
这个函数 $f$ 称为 $\mu$ 关于 $\nu$ 的 **Radon-Nikodym 导数（似然比 / 密度）**，记作 **$\dfrac{d\mu}{d\nu}$**！

*(证明思路注记：在 Ch 31 希尔伯特空间已学的基础上，John von Neumann 发明了一个美到令人窒息的 10 行证明——令 $\rho := \mu + \nu$，在希尔伯特空间 $L^2(\rho)$ 上定义有界线性泛函 $\varphi(h) := \int h\,d\mu$，直接调用 **Ch 31 Riesz 表示定理**抓出唯一代表元 $g \in L^2(\rho)$ 使 $\int h\,d\mu = \int hg\,d(\mu+\nu)$，移项整理立得 $\frac{d\mu}{d\nu} = \frac{g}{1 - g}$！这就是第 7 卷泛函分析与第 8 卷测度论的跨卷巅峰联姻！)*

**Radon-Nikodym 导数的四大黄金运算法则（与普通导数惊人相似！）**：
1. **换测度期望公式（Change of Measure）**：若 $P \ll Q$，则对任意非负可测函数（或 $P$-可积函数）$g$：
   $$\mathbb{E}_P[g(X)] \;=\; \int_\Omega g\,dP \;=\; \int_\Omega g\,\frac{dP}{dQ}\,dQ \;=\; \mathbb{E}_Q\!\left[g(X)\,\frac{dP}{dQ}(X)\right] \tag{33.16}$$
   *(零跳步验证：由指示函数 $g = \mathbf{1}_A$ 即式 33.15 出发 $\to$ 线性推至简单函数 $\to$ MCT 推至非负可测函数 $\to$ 拆正负部推至一般 $L^1(P)$ 函数！这是测度论证明的“标准四步机器”！)*
2. **链式法则（Chain Rule）**：若 $\mu \ll \nu \ll \rho$（皆 $\sigma$-有限），则：
   $$\frac{d\mu}{d\rho} \;=\; \frac{d\mu}{d\nu}\cdot\frac{d\nu}{d\rho} \qquad (\rho\text{-a.e.}) \tag{33.17}$$
3. **逆导数法则**：若 $P \sim Q$（等价测度），则 $\frac{dP}{dQ} > 0$（a.e.）且 $\dfrac{dQ}{dP} = \left(\dfrac{dP}{dQ}\right)^{-1}$！
4. **PDF 与 PMF 的大一统**：
   - 连续型随机变量的 **概率密度函数 PDF** $p(x)$，本质上就是 $P_X \ll \lambda$ 时的 Radon-Nikodym 导数 $p(x) = \dfrac{dP_X}{d\lambda}(x)$；
   - 离散型随机变量的 **概率质量函数 PMF** $p(x_k)$，本质上就是 $P_X \ll \mu_{\#}$ 时的 Radon-Nikodym 导数 $p(x_k) = \dfrac{dP_X}{d\mu_{\#}}(x_k)$；
   - 两个都有正密度 $p, q$ 的连续分布之间的似然比，由链式法则立得 $\dfrac{dP}{dQ}(x) = \dfrac{dP/d\lambda}{dQ/d\lambda}(x) = \dfrac{p(x)}{q(x)}$！
   - **Lebesgue 分解定理直觉**：实轴上**任意**概率测度 $P$ 都可唯一拆成三部分之和：$P = P_{\text{ac}} + P_{\text{disc}} + P_{\text{sc}}$（绝对连续部分 $\ll \lambda$ + 可数点质量离散部分 + 奇异连续部分，如集中在康托零测集上却没有单点跳变的**康托“魔鬼阶梯”分布**！）。

---

## 5. 经典手算例题精讲（Worked Examples）

### 例题 33.1（$\sigma$-代数原子划分生成 & “两两独立但不相互独立”反例）
1. 设有限样本空间 $\Omega = \{1, 2, 3, 4\}$，事件族 $\mathcal{C} = \{\{1, 2\},\; \{2, 3\}\}$。零跳步求出最小 $\sigma$-代数 $\sigma(\mathcal{C})$ 的全部元素，并解释其“最小不可分原子划分”结构；
2. 独立抛掷两枚均匀硬币，$\Omega = \{\mathrm{HH}, \mathrm{HT}, \mathrm{TH}, \mathrm{TT}\}$ 等概率。定义三个事件：$A = \{\text{第 1 枚正面}\}$，$B = \{\text{第 2 枚正面}\}$，$C = \{\text{两枚朝向相同}\}$。验证 $A, B, C$ **两两独立**，却**不相互独立**！

**【零跳步详解】**
1. **用原子划分秒求 $\sigma(\mathcal{C})$**：
   记 $E_1 = \{1, 2\},\; E_2 = \{2, 3\}$。由补集与交集封闭，以下四个非空不相交**原子（Atoms）**必全部属于 $\sigma(\mathcal{C})$：
   - $E_1 \cap E_2 = \{2\}$；
   - $E_1 \cap E_2^c = \{1\}$；
   - $E_1^c \cap E_2 = \{3\}$；
   - $E_1^c \cap E_2^c = \{4\}$！
   *等等，所有 4 个单点 $\{1\}, \{2\}, \{3\}, \{4\}$ 竟然全部被切分出来了！* 由并集封闭，这 $4$ 个单点的任意并集都在 $\sigma(\mathcal{C})$ 里，因此 $\sigma(\mathcal{C}) = 2^\Omega$（共 $2^4 = \mathbf{16}$ 个元素）！
   *(对比变体：若把 $\mathcal{C}$ 换成 $\{\{1, 2\}\}$，则只有 $2$ 个原子 $\{1, 2\}$ 与 $\{3, 4\}$，于是 $\sigma(\mathcal{C}) = \{\emptyset, \{1,2\}, \{3,4\}, \Omega\}$ 共 $2^2 = 4$ 个元素——此时仪器根本分不清 $1$ 和 $2$，也分不清 $3$ 和 $4$！)*
2. **三事件独立性逐项检验**：
   列出集合：$A = \{\mathrm{HH}, \mathrm{HT}\}$，$B = \{\mathrm{HH}, \mathrm{TH}\}$，$C = \{\mathrm{HH}, \mathrm{TT}\}$。三者概率皆为 $P(A) = P(B) = P(C) = \frac{2}{4} = \frac{1}{2}$。
   - **检验两两独立**：
     - $A \cap B = \{\mathrm{HH}\} \implies P(A\cap B) = \frac{1}{4} = \frac{1}{2}\cdot\frac{1}{2} = P(A)P(B)$ ✅
     - $A \cap C = \{\mathrm{HH}\} \implies P(A\cap C) = \frac{1}{4} = \frac{1}{2}\cdot\frac{1}{2} = P(A)P(C)$ ✅
     - $B \cap C = \{\mathrm{HH}\} \implies P(B\cap C) = \frac{1}{4} = \frac{1}{2}\cdot\frac{1}{2} = P(B)P(C)$ ✅
   - **检验三者联合**：$A \cap B \cap C = \{\mathrm{HH}\}$，故 $P(A \cap B \cap C) = \mathbf{\frac{1}{4}} \neq \mathbf{\frac{1}{8}} = P(A)P(B)P(C)$！
   *(直觉一目了然：一旦同时告诉你 $A$ 和 $B$ 都发生了，你就 100% 确定两枚都是正面，从而 $C$ 必然发生——$P(C \mid A\cap B) = 1 \neq \frac{1}{2}$！)* $\blacksquare$

---

### 例题 33.2（控制收敛定理 DCT 实战秒杀极限积分 & Fatou 严格不等式反例！）
1. 利用控制收敛定理（DCT）严格求极限：
   $$\lim_{n\to\infty} \int_0^\infty \frac{n\sin(x/n)}{x(1 + x^2)}\,dx$$
2. 考察 $[0, 1]$ 上的非负函数列 $h_n(x) := n^2 x e^{-nx}$。直接算出 $\lim_{n\to\infty}\int_0^1 h_n(x)\,dx$ 与 $\int_0^1 \left(\lim_{n\to\infty} h_n(x)\right)dx$，验证 Fatou 引理严格不等号，并指出为何不能套用 DCT！

**【零跳步详解】**
1. **严格检验 DCT 三要件**：
   令 $f_n(x) := \dfrac{n\sin(x/n)}{x(1 + x^2)}$（$x \in (0, \infty)$）。
   - **要件 1（逐点极限）**：固定任意 $x > 0$，令 $u = x/n \to 0^+$，由 Ch 06 重要极限 $\lim_{u\to 0}\frac{\sin u}{u} = 1$：
     $$\lim_{n\to\infty} f_n(x) \;=\; \frac{1}{1 + x^2}\lim_{n\to\infty}\frac{\sin(x/n)}{x/n} \;=\; \frac{1}{1 + x^2}$$
   - **要件 2（寻找与 $n$ 无关的控制函数 $g$）**：回忆基本不等式 $|\sin u| \le |u|$（$\forall u \in \mathbb{R}$），代入 $u = x/n > 0$ 得 $|\sin(x/n)| \le x/n \implies \left|\frac{n\sin(x/n)}{x}\right| \le 1$！于是对一切 $n \ge 1$ 与 $x > 0$ 恒有：
     $$|f_n(x)| \;\le\; \frac{1}{1 + x^2} \;=:\; g(x)$$
   - **要件 3（验证控制函数 $g \in L^1(0, \infty)$）**：
     $$\int_0^\infty g(x)\,dx \;=\; \int_0^\infty \frac{dx}{1 + x^2} \;=\; \Big[\arctan x\Big]_0^\infty \;=\; \frac{\pi}{2} \;<\; \infty$$
   - **合法调用 DCT（33.13）**：交换极限与积分，一击秒杀：
     $$\lim_{n\to\infty}\int_0^\infty \frac{n\sin(x/n)}{x(1 + x^2)}\,dx \;=\; \int_0^\infty \frac{dx}{1 + x^2} \;=\; \mathbf{\frac{\pi}{2}}$$
2. **Fatou 严格不等式剖析**：
   - **逐点极限**：当 $x = 0$ 时 $h_n(0) = 0 \to 0$；当 $x \in (0, 1]$ 固定时，指数衰减 $e^{-nx}$ 碾压多项式 $n^2$，故 $h_n(x) = n^2 x e^{-nx} \to 0$！于是 $\lim_{n\to\infty} h_n(x) \equiv 0$，其积分为 **$\int_0^1 0\,dx = 0$**！
   - **先积分后取极限**：作换元 $u = nx$（$du = n\,dx$）并用分部积分：
     $$\int_0^1 n^2 x e^{-nx}\,dx \;=\; \int_0^n u e^{-u}\,du \;=\; \Big[-(u + 1)e^{-u}\Big]_0^n \;=\; 1 - (n + 1)e^{-n} \;\xrightarrow{n\to\infty}\; \mathbf{1}$$
   - 验证 Fatou 引理：$0 = \int_0^1 \liminf h_n\,dx < \liminf \int_0^1 h_n\,dx = 1$（质量全部躲进高度为 $h_n(1/n) = n/e \to \infty$ 的极窄尖峰里，找不到任何 $L^1[0,1]$ 控制函数！）。$\blacksquare$

---

### 例题 33.3（混合测度的 Radon-Nikodym 统一表示 & 指数分布换测度期望实战！）
1. 在 $[0, \infty)$ 上定义混合概率测度 $P := \frac{2}{3}\mu_{\mathrm{Exp}(1)} + \frac{1}{3}\delta_0$（即 $P(A) = \frac{2}{3}\int_A e^{-x}\,dx + \frac{1}{3}\mathbf{1}_A(0)$）。证明 $P \not\ll \lambda$，再构造支配测度 $\nu := \lambda + \delta_0$ 写出精确的 Radon-Nikodym 导数 $\frac{dP}{d\nu}$，并一步计算期望 $\mathbb{E}_P[e^{-X}]$；
2. 设 $[0, \infty)$ 上两个连续概率测度 $P = \mathrm{Exp}(2)$（密度 $p(x) = 2e^{-2x}$）与 $Q = \mathrm{Exp}(1)$（密度 $q(x) = e^{-x}$）。验证 $P \sim Q$，写出 $\frac{dP}{dQ}(x)$，并用换测度公式（33.16）核验 $\mathbb{E}_P[X] = \mathbb{E}_Q\!\left[X\frac{dP}{dQ}(X)\right]$！

**【零跳步详解】**
1. **混合测度统合**：
   - 取单点事件 $A = \{0\}$，则 $\lambda(\{0\}) = 0$，然而 $P(\{0\}) = 0 + \frac{1}{3}\cdot 1 = \frac{1}{3} > 0$！违背（33.14），故 **$P \not\ll \lambda$**（不存在纯关于 Lebesgue 测度的普通 PDF！）。
   - 取参考测度 $\nu := \lambda + \delta_0$（显然 $\sigma$-有限）。对任意 $A \in \mathcal{B}([0, \infty))$，若 $\nu(A) = \lambda(A) + \delta_0(A) = 0$，则必同时有 $\lambda(A) = 0$ 且 $0 \notin A$，从而 $P(A) = 0$，立证 **$P \ll \nu$**！
   - 构造分段导数函数：
     $$f(x) \;:=\; \frac{2}{3}e^{-x}\,\mathbf{1}_{(0, \infty)}(x) + \frac{1}{3}\,\mathbf{1}_{\{0\}}(x)$$
     检验式（33.15）：对任意 $A \in \mathcal{B}([0, \infty))$，利用 $\lambda(\{0\}) = 0$ 与 $\delta_0((0, \infty)) = 0$：
     $$\int_A f\,d(\lambda + \delta_0) \;=\; \int_A \frac{2}{3}e^{-x}\,d\lambda + f(0)\,\mathbf{1}_A(0) \;=\; \frac{2}{3}\int_A e^{-x}\,dx + \frac{1}{3}\mathbf{1}_A(0) \;=\; P(A)$$
     由唯一性立得 $\dfrac{dP}{d\nu}(x) = \frac{2}{3}e^{-x}\mathbf{1}_{(0,\infty)}(x) + \frac{1}{3}\mathbf{1}_{\{0\}}(x)$！
   - 一步算期望 $\mathbb{E}_P[e^{-X}]$：
     $$\mathbb{E}_P[e^{-X}] \;=\; \int_{[0,\infty)} e^{-x}\frac{dP}{d\nu}\,d(\lambda + \delta_0) \;=\; \frac{2}{3}\int_0^\infty e^{-2x}\,dx + \frac{1}{3}\,e^0 \;=\; \frac{2}{3}\cdot\frac{1}{2} + \frac{1}{3} \;=\; \mathbf{\frac{2}{3}}$$
2. **连续测度换测度验算**：
   - 在 $[0, \infty)$ 上 $p(x) = 2e^{-2x} > 0$ 与 $q(x) = e^{-x} > 0$ 处处严格为正，故 $P(A) = 0 \iff \lambda(A) = 0 \iff Q(A) = 0$，即 **$P \sim Q$（等价测度！）**。
   - 由链式法则（33.17），Radon-Nikodym 导数为：
     $$\frac{dP}{dQ}(x) \;=\; \frac{p(x)}{q(x)} \;=\; \frac{2e^{-2x}}{e^{-x}} \;=\; \mathbf{2e^{-x}}$$
   - 验算换测度期望公式（33.16）：
     - 直接在 $P$ 下算：$\mathbb{E}_P[X] = \int_0^\infty x\cdot 2e^{-2x}\,dx = \mathbf{\frac{1}{2}}$；
     - 换到 $Q$ 下乘权重算：$\mathbb{E}_Q\!\left[X\cdot\frac{dP}{dQ}(X)\right] = \int_0^\infty x\cdot(2e^{-x})\cdot e^{-x}\,dx = \int_0^\infty 2x e^{-2x}\,dx = \mathbf{\frac{1}{2}}$！
     后文蒙特卡洛实验从 $Q = \mathrm{Exp}(1)$ 采样 $50,000$ 点，实测加权平均 `0.49931` 与归一化校验 $\mathbb{E}_Q[\frac{dP}{dQ}] = 1.00016$ 精准锁定理论值 `0.5` 与 `1.0`！$\blacksquare$

---

## 6. Python 可视化与数值/符号验证（Code & Visualization）

我们在 `mathexpert` 环境中运行 [`scripts/ch33_measure_theory_and_probability_axioms.py`](../scripts/ch33_measure_theory_and_probability_axioms.py)，利用 `SymPy` 与 `SciPy` 完成全部例题的符号解析与高精度数值验证（零警告、8 位小数精准吻合闭式解，50,000 次蒙特卡洛换测度检验 $\mathbb{E}_Q[\frac{dP}{dQ}]=1.00016$、$\mathbb{E}_Q[X\frac{dP}{dQ}]=0.49931$！），绘制两张高清晰教学全景图：

1. **图 1（`assets/ch33_riemann_vs_lebesgue_and_simple_approx.png`）**：将 Riemann 横切矩形、Lebesgue 沿 $y$ 轴分层并底部彩带聚拢原像集合 $E_k$、二进简单阶梯单调逼近 $s_n\uparrow f$，以及 Dirichlet 函数 Riemann 崩盘 vs Lebesgue 归零四幅画面同屏呈现！
2. **图 2（`assets/ch33_dct_fatou_and_radon_nikodym.png`）**：直观对比 DCT 的 $L^1$ 天花板护盾（例题 33.2a）、缺控制函数引发的 Fatou 严格不等式尖峰逃逸（例题 33.2b）、混合测度 $P=\frac{2}{3}\mathrm{Exp}(1)+\frac{1}{3}\delta_0$ 的 CDF 跳变与统一 Radon-Nikodym 导数（例题 33.3a），以及 $\frac{dP}{dQ}=2e^{-x}$ 的局部测度重加权几何（例题 33.3b）！

![第 33 章核心直觉（一）：Riemann 横切 vs Lebesgue 竖切、阶梯逼近与 Dirichlet 闭环](../assets/ch33_riemann_vs_lebesgue_and_simple_approx.png)

![第 33 章核心直觉（二）：控制收敛定理、Fatou 引理与 Radon-Nikodym 导数](../assets/ch33_dct_fatou_and_radon_nikodym.png)

完整可独立运行的 Python 脚本如下（已实测通过，零报错、零警告、零乱码）：

```python
"""
第 33 章：测度论直觉与概率公理体系 — 符号/数值验证与高清可视化脚本

生成图像：
1. assets/ch33_riemann_vs_lebesgue_and_simple_approx.png
2. assets/ch33_dct_fatou_and_radon_nikodym.png

运行环境：conda activate mathexpert
"""

import numpy as np
import sympy as sp
from scipy import integrate
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from plot_style import apply_style, save_fig, PALETTE

# ===================== 可调参数区 =====================
RNG_SEED = 2027
MC_SAMPLES = 50000
# =====================================================


def bimodal_func(x: np.ndarray) -> np.ndarray:
    """光滑非负双峰测试函数（用于直观对比 Riemann 横切与 Lebesgue 竖切）。"""
    return 0.25 + 1.45 * np.exp(-18.0 * (x - 0.30) ** 2) + 1.05 * np.exp(-22.0 * (x - 0.74) ** 2)


def dyadic_simple_approx(y: np.ndarray, n: int) -> np.ndarray:
    """二进简单函数单调逼近 s_n(x) = min(floor(2^n * y) / 2^n, n)（对应式 33.8）。"""
    step = 2.0 ** (-n)
    return np.minimum(np.floor(y / step) * step, float(n))


def run_symbolic_and_numeric_verifications() -> None:
    """运行本章核心例题与定理的 SymPy 符号与 SciPy/Monte Carlo 数值双校验。"""
    print("=" * 74)
    print("第 33 章：测度论直觉与概率公理体系 — 符号与数值验证")
    print("=" * 74)

    x, n_sym = sp.symbols("x n", positive=True)

    # 1. 例题 33.2(a)：DCT 检验 \int_0^\infty n*sin(x/n)/(x*(1+x^2)) dx -> pi/2
    exact_limit = sp.integrate(1 / (1 + x**2), (x, 0, sp.oo))
    print(f"[例题 33.2(a)] DCT 极限积分值 int_0^oo 1/(1+x^2) dx = {exact_limit} ≈ {float(exact_limit):.8f}")
    for nv in [1, 5, 20, 100]:
        v1, _ = integrate.quad(lambda t: nv * np.sin(t / nv) / (t * (1.0 + t**2)), 0.0, 1.0)
        v2, _ = integrate.quad(lambda t: nv / (t * (1.0 + t**2)), 1.0, np.inf, weight="sin", wvar=1.0 / nv)
        val_n = v1 + v2
        exact_n = (np.pi / 2.0) * nv * (1.0 - np.exp(-1.0 / nv))
        print(f"  n = {nv:3d}: 数值积分 = {val_n:.8f}（解析闭式 = {exact_n:.8f}, 距 pi/2 差 {abs(val_n - np.pi/2):.3e}）")

    # 2. 例题 33.2(b)：Fatou 严格不等号反例 h_n(x) = n^2 x e^{-nx} on [0, 1]
    int_hn = sp.simplify(sp.integrate(n_sym**2 * x * sp.exp(-n_sym * x), (x, 0, 1)))
    print(f"\n[例题 33.2(b)] int_0^1 n^2 x e^(-nx) dx = {int_hn} -> {sp.limit(int_hn, n_sym, sp.oo)}（逐点极限积分 = 0 < 1！）")

    # 3. 例题 33.3(a)：混合分布 P = (2/3)Exp(1) + (1/3)delta_0 下 E_P[e^{-X}]
    ep_mix = sp.Rational(2, 3) * sp.integrate(sp.exp(-2 * x), (x, 0, sp.oo)) + sp.Rational(1, 3)
    print(f"\n[例题 33.3(a)] 混合测度 E_P[e^(-X)] = {sp.simplify(ep_mix)} ≈ {float(ep_mix):.6f}")

    # 4. 例题 33.3(b)：Radon-Nikodym 导数 dP/dQ = 2e^{-x} 换测度期望验证
    rng = np.random.default_rng(RNG_SEED)
    q_samples = rng.exponential(scale=1.0, size=MC_SAMPLES)
    rn_weights = 2.0 * np.exp(-q_samples)
    print(f"\n[例题 33.3(b)] 蒙特卡洛换测度检验（从 Q=Exp(1) 采样 {MC_SAMPLES} 点）：")
    print(f"  E_Q[dP/dQ] = {np.mean(rn_weights):.5f} (理论 1.0), E_Q[X * dP/dQ] = {np.mean(q_samples * rn_weights):.5f} (理论 0.5)")
    print("=" * 74)


def plot_riemann_vs_lebesgue_and_simple_approx() -> None:
    """绘制图 1：Riemann 横切 vs Lebesgue 竖切、二进简单逼近与 Dirichlet 不可积对比。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(15.0, 11.4))
    ax1, ax2, ax3, ax4 = axes.ravel()
    xg = np.linspace(0.0, 1.0, 600)
    yg = bimodal_func(xg)

    # (a) Riemann 视角：沿 x 轴等距切分
    ax1.plot(xg, yg, color=PALETTE["dark"], linewidth=2.6, label=r"目标函数 $f(x)$（双峰光滑非负曲线）", zorder=5)
    for k in range(10):
        x_l, dx = k * 0.1, 0.1
        h_low = float(np.min(bimodal_func(np.linspace(x_l, x_l + dx, 40))))
        ax1.add_patch(Rectangle((x_l, 0.0), dx, h_low, facecolor=PALETTE["blue"], edgecolor="#1e3a8a", alpha=0.35, linewidth=1.2, zorder=3))
        ax1.axvline(x_l, color="#94a3b8", linestyle=":", linewidth=0.8, zorder=1)
    ax1.annotate(
        r"Riemann 积分思维（沿定义域 $x$ 轴切）：" + "\n" + r"把底边 $[0,1]$ 等宽切成 $n$ 份，$m_k \cdot \Delta x_k$" + "\n"
        + r"$\Rightarrow$ 一旦函数高频震荡跳变（如 Dirichlet），" + "\n" + r"每个小区间内上下确界差恒为 $1$，当场崩溃！",
        xy=(0.35, bimodal_func(np.array([0.35]))[0] * 0.80), xytext=(0.45, 1.72),
        fontsize=8.0, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax1.set_xlim(-0.02, 1.02); ax1.set_ylim(-0.08, 2.42)
    ax1.set_xlabel("$x \\in [0, 1]$（定义域等分切条）", fontsize=10.5); ax1.set_ylabel("$f(x)$", fontsize=10.5)
    ax1.legend(loc="upper left", fontsize=8.0, framealpha=0.95)
    ax1.set_title(r"(a) Riemann 积分：按位置（$x$ 轴）竖直切矩形", fontsize=11.0, fontweight="bold", pad=8)

    # (b) Lebesgue 视角：沿 y 轴分层并聚拢原像集合 E_k
    ax2.plot(xg, yg, color=PALETTE["dark"], linewidth=2.6, label=r"同一函数 $f(x)$", zorder=6)
    y_levels = [0.25, 0.55, 0.85, 1.15, 1.45, 1.75]
    band_cols = ["#93c5fd", "#6ee7b7", "#fcd34d", "#fca5a5", "#c4b5fd"]
    for idx_b in range(len(y_levels) - 1):
        y0, y1, col_b = y_levels[idx_b], y_levels[idx_b + 1], band_cols[idx_b]
        ax2.axhline(y0, color="#64748b", linestyle="--", linewidth=0.9, alpha=0.75, zorder=2)
        mask = (yg >= y0) & (yg < y1)
        ax2.fill_between(xg, 0.0, y0, where=mask, color=col_b, alpha=0.45, zorder=3)
        ax2.fill_between(xg, y0, np.minimum(yg, y1), where=(yg >= y0), color=col_b, alpha=0.30, zorder=2)
        ax2.fill_between(xg, -0.11, -0.02, where=mask, color=col_b, edgecolor="#334155", linewidth=0.4, zorder=5)
    ax2.axhline(y_levels[-1], color="#64748b", linestyle="--", linewidth=0.9, alpha=0.75)
    ax2.annotate(
        r"Lebesgue 积分思维（沿值域 $y$ 轴分层）：" + "\n" + r"先把高度近似相同的点聚成原像集 $E_k=f^{-1}([y_{k-1},y_k))$，" + "\n"
        + r"再算 $\sum y_{k-1}\cdot \mu(E_k)$（像按面额数硬币！）" + "\n" + r"注意：同一色带 $E_k$ 可以由多段离散区间拼成！",
        xy=(0.74, 1.08), xytext=(0.38, 1.78), fontsize=7.9, fontweight="bold", color="#0f766e", zorder=10,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#f0fdfa", edgecolor=PALETTE["teal"], alpha=0.96),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["teal"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax2.text(0.50, -0.185, r"底部彩带 = 原像可测集 $E_k = \{x : y_{k-1} \leq f(x) < y_k\}$（同色归为一堆量总测度 $\mu(E_k)$！）",
             ha="center", va="center", fontsize=8.0, fontweight="bold", color=PALETTE["dark"])
    ax2.set_xlim(-0.02, 1.02); ax2.set_ylim(-0.26, 2.48)
    ax2.set_xlabel("$x \\in [0, 1]$", fontsize=10.5); ax2.set_ylabel("$y$（值域等高分层）", fontsize=10.5)
    ax2.legend(loc="upper left", fontsize=8.0, framealpha=0.95)
    ax2.set_title(r"(b) Lebesgue 积分：按高度（$y$ 轴）分层聚拢原像测度", fontsize=11.0, fontweight="bold", pad=8)

    # (c) 二进简单阶梯函数单调逼近 s_n ↑ f
    ax3.plot(xg, yg, color=PALETTE["dark"], linewidth=2.6, label=r"目标非负可测函数 $f(x)$", zorder=6)
    for n_step, col, ls in [(1, PALETTE["orange"], "--"), (2, PALETTE["teal"], "-."), (3, PALETTE["blue"], "-")]:
        ax3.step(xg, dyadic_simple_approx(yg, n_step), where="mid", color=col, linestyle=ls, linewidth=1.9, alpha=0.92,
                 label=rf"简单函数 $s_{n_step}(x)$（值域步长 $2^{{-{n_step}}}={2**(-n_step):.3f}$）")
    ax3.annotate(
        r"二进阶梯单调逼近定理：" + "\n" + r"$0 \leq s_1(x) \leq s_2(x) \leq \cdots \uparrow f(x)$" + "\n"
        + r"且 $\int f\,d\mu = \lim_{n\to\infty}\int s_n\,d\mu$（MCT）！",
        xy=(0.30, dyadic_simple_approx(bimodal_func(np.array([0.30])), 3)[0]), xytext=(0.51, 1.82),
        fontsize=8.1, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.4, connectionstyle="arc3,rad=0.16"),
    )
    ax3.set_xlim(-0.02, 1.02); ax3.set_ylim(-0.05, 2.48)
    ax3.set_xlabel("$x \\in [0, 1]$", fontsize=10.5); ax3.set_ylabel("$s_n(x)$", fontsize=10.5)
    ax3.legend(loc="upper left", fontsize=7.9, framealpha=0.95)
    ax3.set_title(r"(c) 非负可测函数的简单函数单调逼近构造 $s_n \uparrow f$", fontsize=11.0, fontweight="bold", pad=8)

    # (d) Dirichlet 函数 1_Q：Riemann 崩溃 vs Lebesgue 精准归零
    rats = np.array(sorted({p / q for q in range(1, 29) for p in range(0, q + 1)}))
    ax4.axhspan(0.0, 1.0, color=PALETTE["red"], alpha=0.08, label=r"Riemann 上和 $U(f,P) \equiv 1$ vs 下和 $L(f,P) \equiv 0$（不可积！）")
    ax4.plot([0.0, 1.0], [0.0, 0.0], color=PALETTE["blue"], linewidth=3.2, label=r"无理数集 $[0,1]\setminus\mathbb{Q}$：取 $0$，测度 $\lambda = 1$")
    ax4.vlines(rats, 0.0, 1.0, color=PALETTE["red"], linewidth=0.55, alpha=0.45)
    ax4.scatter(rats, np.ones_like(rats), s=14, color=PALETTE["red"], zorder=5,
                label=r"有理数集 $\mathbb{Q}\cap[0,1]$：取 $1$，可数集测度 $\lambda(\mathbb{Q}) = 0$！")
    ax4.annotate(
        r"跨章闭环 Ch 08 悬案（Dirichlet 函数）：" + "\n" + r"• Riemann 切 $x$ 轴：每块含理/无理点 $\Rightarrow$ 不可积！" + "\n"
        + r"• Lebesgue 切 $y$ 轴：仅两层值域 $0$ 与 $1$：" + "\n" + r"  $\int_{[0,1]} \mathbf{1}_{\mathbb{Q}}\,d\lambda = 1\cdot\lambda(\mathbb{Q}\cap[0,1]) + 0\cdot 1 = \mathbf{0}$！",
        xy=(0.50, 1.0), xytext=(0.06, 0.34), fontsize=8.1, fontweight="bold", color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#ffffff", edgecolor=PALETTE["red"], alpha=0.96),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax4.set_xlim(-0.02, 1.02); ax4.set_ylim(-0.12, 1.48)
    ax4.set_xlabel("$x \\in [0, 1]$（示意：分母 $\\leq 28$ 的有理点脉冲）", fontsize=10.5); ax4.set_ylabel(r"$\mathbf{1}_{\mathbb{Q}}(x)$", fontsize=10.5)
    ax4.legend(loc="upper center", fontsize=7.6, framealpha=0.96)
    ax4.set_title(r"(d) Dirichlet 函数 $\mathbf{1}_{\mathbb{Q}}$：Riemann 崩溃 vs Lebesgue 归零", fontsize=11.0, fontweight="bold", pad=8)

    fig.suptitle(r"第 33 章核心直觉（一）：Riemann 横切 vs Lebesgue 竖切、阶梯逼近与 Dirichlet 闭环", fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch33_riemann_vs_lebesgue_and_simple_approx.png")
    plt.close(fig)


def plot_dct_fatou_and_radon_nikodym() -> None:
    """绘制图 2：DCT 控制收敛、Fatou 严格不等式反例、混合分布测度与 Radon-Nikodym 换测度重加权。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(15.0, 11.4))
    ax1, ax2, ax3, ax4 = axes.ravel()

    # (a) 例题 33.2(a)：DCT 控制收敛实景
    xd = np.linspace(1e-4, 6.0, 600)
    g_dom = 1.0 / (1.0 + xd ** 2)
    ax1.plot(xd, g_dom, color=PALETTE["red"], linewidth=2.8, linestyle="--",
             label=r"$L^1$ 控制天花板 $g(x) = \frac{1}{1+x^2}$（$\int_0^\infty g = \frac{\pi}{2} < \infty$）", zorder=6)
    ax1.fill_between(xd, 0.0, g_dom, color=PALETTE["red"], alpha=0.09)
    for nv, col, ls in [(1, PALETTE["gray"], ":"), (2, PALETTE["orange"], "-."),
                        (5, PALETTE["teal"], "--"), (20, PALETTE["blue"], "-")]:
        ax1.plot(xd, nv * np.sin(xd / nv) / (xd * (1.0 + xd ** 2)), color=col, linestyle=ls, linewidth=2.1,
                 label=rf"$f_{{{nv}}}(x) = \frac{{{nv}\sin(x/{nv})}}{{x(1+x^2)}}$（严格 $|f_n| \leq g$！）")
    ax1.axhline(0.0, color="#94a3b8", linewidth=1.0, linestyle=":")
    ax1.annotate(
        r"控制收敛定理（DCT）护航：" + "\n" + r"所有 $f_n(x)$ 被同一个可积天花板 $g(x)$ 牢牢压住，" + "\n"
        + r"质量无法逃往无穷远或挤成尖峰 $\Rightarrow$" + "\n" + r"$\lim_{n\to\infty}\int_0^\infty f_n\,dx = \int_0^\infty \frac{dx}{1+x^2} = \frac{\pi}{2}$！",
        xy=(1.0, 0.5), xytext=(1.95, 0.42), fontsize=8.1, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax1.set_xlim(0.0, 6.0); ax1.set_ylim(-0.18, 1.25)
    ax1.set_xlabel("$x \\in (0, \\infty)$", fontsize=10.5); ax1.set_ylabel("$f_n(x)$", fontsize=10.5)
    ax1.legend(loc="upper right", fontsize=7.6, framealpha=0.95)
    ax1.set_title(r"(a) 例题 33.2(a)：控制收敛定理（DCT）的 $L^1$ 天花板护盾", fontsize=11.0, fontweight="bold", pad=8)

    # (b) 例题 33.2(b)：Fatou 严格不等号反例
    xf = np.linspace(0.0, 1.0, 800)
    for nv, col in zip([4, 10, 25, 60], [PALETTE["blue"], PALETTE["teal"], PALETTE["orange"], PALETTE["red"]]):
        hn = (nv ** 2) * xf * np.exp(-nv * xf)
        ax2.plot(xf, hn, color=col, linewidth=2.3, label=rf"$h_{{{nv}}}(x)={nv}^2 x e^{{-{nv}x}}$（面积 $\int_0^1 h_n = {1-(nv+1)*np.exp(-nv):.4f}$）")
        ax2.fill_between(xf, 0.0, hn, color=col, alpha=0.10)
    ax2.plot(xf, np.zeros_like(xf), "--", color=PALETTE["dark"], linewidth=2.2, label=r"逐点极限 $h(x) = \lim_{n\to\infty} h_n(x) \equiv 0$（面积 $= 0$！）")
    ax2.annotate(
        r"无 $L^1$ 控制函数时的经典翻车：" + "\n" + r"峰值高度 $h_n(1/n) = n/e \to +\infty$，" + "\n"
        + r"总面积 $1$ 全逃进了原点 $0^+$ 缝隙里！" + "\n" + r"验证 Fatou 严格不等式：" + "\n"
        + r"$0 = \int_0^1 \liminf h_n < \liminf \int_0^1 h_n = 1$！",
        xy=(1.0 / 60.0, 60.0 / np.e), xytext=(0.25, 11.2), fontsize=8.1, fontweight="bold", color=PALETTE["red"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5, connectionstyle="arc3,rad=0.14"),
    )
    ax2.set_xlim(-0.02, 0.72); ax2.set_ylim(-0.6, 25.0)
    ax2.set_xlabel("$x \\in [0, 1]$（放大至 $[0, 0.72]$ 展示尖峰逃逸）", fontsize=10.5); ax2.set_ylabel("$h_n(x)$", fontsize=10.5)
    ax2.legend(loc="upper right", fontsize=7.8, framealpha=0.95)
    ax2.set_title(r"(b) 例题 33.2(b)：缺 $L^1$ 控制函数与 Fatou 严格不等式实景", fontsize=11.0, fontweight="bold", pad=8)

    # (c) 例题 33.3(a)：混合测度 CDF 与 Radon-Nikodym 导数
    xm_neg, xm_pos = np.linspace(-0.8, 0.0, 120), np.linspace(0.0, 4.0, 400)
    ax3.plot(xm_neg, np.zeros_like(xm_neg), color=PALETTE["blue"], linewidth=2.6, label=r"混合分布 CDF $F_P(x) = P((-\infty, x])$")
    ax3.plot(xm_pos, (1.0 / 3.0) + (2.0 / 3.0) * (1.0 - np.exp(-xm_pos)), color=PALETTE["blue"], linewidth=2.6)
    ax3.scatter([0.0], [0.0], s=60, facecolors="white", edgecolors=PALETTE["blue"], linewidth=1.8, zorder=7)
    ax3.plot(xm_pos, (2.0 / 3.0) * np.exp(-xm_pos), "--", color=PALETTE["orange"], linewidth=2.4,
             label=r"连续部分密度 $\frac{dP}{d\nu}(x)=\frac{2}{3}e^{-x}$（$x > 0$，关于 $\lambda$）")
    ax3.vlines([0.0], 0.0, 1.0 / 3.0, colors=PALETTE["red"], linewidth=5.0, alpha=0.88,
               label=r"离散原子质量 $\frac{dP}{d\nu}(0)=\frac{1}{3}$（$x = 0$，关于 $\delta_0$！）", zorder=8)
    ax3.scatter([0.0], [1.0 / 3.0], s=85, color=PALETTE["red"], edgecolor="white", linewidth=1.0, zorder=9)
    ax3.annotate(
        r"原点 $x=0$ 藏着 $\frac{1}{3}$ 离散质量（$P \not\ll \lambda$！）" + "\n" + r"但换参考测度 $\nu = \lambda + \delta_0$ 后 $P \ll \nu$，" + "\n"
        + r"Radon-Nikodym 导数一举统一连续与离散！",
        xy=(0.0, 1.0 / 3.0), xytext=(0.75, 0.34), fontsize=8.0, fontweight="bold", color=PALETTE["red"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5, connectionstyle="arc3,rad=-0.16"),
    )
    ax3.set_xlim(-0.65, 3.8); ax3.set_ylim(-0.06, 1.28)
    ax3.set_xlabel("$x$", fontsize=10.5); ax3.set_ylabel("CDF / Radon-Nikodym 导数值", fontsize=10.5)
    ax3.legend(loc="upper right", fontsize=7.6, framealpha=0.95)
    ax3.set_title(r"(c) 例题 33.3(a)：混合测度 $P = \frac{2}{3}\mathrm{Exp}(1)+\frac{1}{3}\delta_0$ 统一表示", fontsize=11.0, fontweight="bold", pad=8)

    # (d) 例题 33.3(b)：Radon-Nikodym 导数 dP/dQ 重加权
    xr = np.linspace(0.0, 3.5, 500)
    q_pdf, p_pdf, rn_ratio = np.exp(-xr), 2.0 * np.exp(-2.0 * xr), 2.0 * np.exp(-xr)
    ax4.plot(xr, q_pdf, color=PALETTE["blue"], linewidth=2.4, label=r"参考测度 $Q=\mathrm{Exp}(1)$ 密度 $q(x)=e^{-x}$")
    ax4.plot(xr, p_pdf, color=PALETTE["green"], linewidth=2.6, label=r"目标测度 $P=\mathrm{Exp}(2)$ 密度 $p(x)=2e^{-2x}$")
    ax4.plot(xr, rn_ratio, "--", color=PALETTE["purple"], linewidth=2.5, label=r"Radon-Nikodym 导数 $\frac{dP}{dQ}(x) = \frac{p(x)}{q(x)} = 2e^{-x}$")
    ax4.axhline(1.0, color=PALETTE["gray"], linestyle=":", linewidth=1.3)
    x_cross = np.log(2.0)
    ax4.axvline(x_cross, color=PALETTE["gray"], linestyle=":", linewidth=1.3)
    ax4.fill_between(xr, q_pdf, p_pdf, where=(xr <= x_cross), color=PALETTE["green"], alpha=0.14)
    ax4.fill_between(xr, p_pdf, q_pdf, where=(xr >= x_cross), color=PALETTE["blue"], alpha=0.12)
    ax4.scatter([x_cross], [1.0], s=70, color=PALETTE["purple"], edgecolor="white", linewidth=1.1, zorder=7)
    ax4.annotate(
        r"临界点 $x = \ln 2 \approx 0.693$：$\frac{dP}{dQ} = 1$" + "\n" + r"• $x < \ln 2$：放大权重（$\frac{dP}{dQ} > 1$）" + "\n"
        + r"• $x > \ln 2$：压低权重（$\frac{dP}{dQ} < 1$）" + "\n" + r"换测度公式：$\mathbb{E}_P[g] = \mathbb{E}_Q\!\left[g\cdot\frac{dP}{dQ}\right]$",
        xy=(x_cross, 1.0), xytext=(1.15, 0.85), fontsize=8.0, fontweight="bold", color=PALETTE["purple"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#faf5ff", edgecolor=PALETTE["purple"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["purple"], lw=1.4, connectionstyle="arc3,rad=-0.12"),
    )
    ax4.set_xlim(0.0, 3.5); ax4.set_ylim(-0.06, 2.38)
    ax4.set_xlabel("$x \\in [0, \\infty)$", fontsize=10.5); ax4.set_ylabel("密度 / 导数比值", fontsize=10.5)
    ax4.legend(loc="upper right", fontsize=7.8, framealpha=0.95)
    ax4.set_title(r"(d) 例题 33.3(b)：Radon-Nikodym 导数 $\frac{dP}{dQ}$ 的测度重加权本质", fontsize=11.0, fontweight="bold", pad=8)

    fig.suptitle(r"第 33 章核心直觉（二）：控制收敛定理、Fatou 引理与 Radon-Nikodym 导数", fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch33_dct_fatou_and_radon_nikodym.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_riemann_vs_lebesgue_and_simple_approx()
    plot_dct_fatou_and_radon_nikodym()
```

---

## 7. 本章小结与分级刻意练习（Summary & Exercises）

### 核心脉络与 4 条记忆锚点
1. **$(\Omega, \mathcal{F}, P)$ 为何缺一不可**：Vitali 悖论证明不可能给 $[0, 1)$ 的一切子集赋平移不变可数可加测度，故必须用 **$\sigma$-代数 $\mathcal{F}$** 限定合法事件库；Kolmogorov 三公理配合可数可加性自动推演出 Union Bound 与概率上下连续性！
2. **Lebesgue 积分 = 按值域高度分层数硬币**：借助二进简单阶梯单调逼近 $s_n\uparrow f$ 建成，彻底解决 Ch 08 Dirichlet 不可积悬案（$\int_{[0,1]}\mathbf{1}_{\mathbb{Q}}\,d\lambda = 0$），并将期望 $\mathbb{E}[X]=\int_\Omega X\,dP$ 一统离散、连续与混合分布！
3. **三大收敛定理多米诺骨牌（MCT $\implies$ Fatou $\implies$ DCT）**：非负递增用 **MCT**；仅非负时 **Fatou 引理**担保“质量只减不增” $\int\liminf f_n \le \liminf\int f_n$；只要有公共可积天花板 $|f_n|\le g\in L^1$，**DCT** 立刻允许安全互换极限与积分！
4. **$P \ll Q$ 与 Radon-Nikodym 导数 $\frac{dP}{dQ}$**：只要 $Q$ 的零测盲区也是 $P$ 的零测盲区，就存在唯一密度倍率 $\frac{dP}{dQ}$ 满足换测度公式 $\mathbb{E}_P[g]=\mathbb{E}_Q[g\frac{dP}{dQ}]$——PDF、PMF 与似然比在测度论眼光下原是同一事物！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题

**练习 1（测度论与概率公理五大高频体检）**
判断以下命题正误，假命题必须给出严格反例：
1. 若事件 $A, B$ 满足 $P(A) = 0$，则 $A$ 必然是空集 $\emptyset$；
2. 两个 $\sigma$-代数的并集 $\mathcal{F}_1 \cup \mathcal{F}_2$ 必定还是 $\sigma$-代数；
3. 若两个正概率事件 $A, B$ 互斥（$A\cap B=\emptyset$），则它们必然**不独立**；
4. 若函数列 $f_n \ge 0$ 单调**递减**收敛于 $0$（$f_n \downarrow 0$）在 $\mathbb{R}$ 上，则必有 $\lim_{n\to\infty}\int_{\mathbb{R}} f_n\,d\lambda = 0$；
5. 设 $P$ 是 $\mathcal{N}(0, 1)$ 概率测度，$Q$ 是 $\mathrm{Uniform}[0, 1]$ 概率测度。则 $Q \ll P$，但 $P \not\ll Q$！

**练习 2（$\sigma$-代数与事件极限定理——预告 Borel-Cantelli！）**
对事件序列 $\{A_n\}_{n=1}^\infty \subseteq \mathcal{F}$，定义**上极限事件**（“$A_n$ 发生无穷多次，i.o.”）为：
$$\limsup_{n\to\infty} A_n \;:=\; \bigcap_{n=1}^\infty \bigcup_{k=n}^\infty A_k$$
零跳步利用测度上连续性与 Union Bound 证明**第一 Borel-Cantelli 引理**：只要 $\sum_{n=1}^\infty P(A_n) < \infty$，必有 **$P(\limsup_{n\to\infty} A_n) = 0$**！（第 38 章几乎必然收敛的第一王牌！）

---

#### 🟡 计算与手推证明题

**练习 3（用控制收敛定理 DCT 零跳步严证 Ch 09 Leibniz 积分号下求导法则！）**
设 $f(t, x)$ 对每个固定 $x\in\Omega$ 关于 $t \in (a, b)$ 可微，且存在与 $t$ 无关的非负可积函数 $g \in L^1(\mu)$ 使得对一切 $t\in(a, b)$ 与 $x\in\Omega$ 恒有 $\left|\frac{\partial f}{\partial t}(t, x)\right| \le g(x)$。记 $F(t) := \int_\Omega f(t, x)\,d\mu(x)$（假设对每个 $t$ 可积）。
请用 **Lagrange 中值定理 + 控制收敛定理 DCT**，零跳步证明 $F(t)$ 在 $(a, b)$ 上可微且：
$$F'(t) \;=\; \int_\Omega \frac{\partial f}{\partial t}(t, x)\,d\mu(x)$$

**练习 4（用 MCT + 级数绝对收敛判据零跳步证出 Ch 30 伏笔——$L^1(\mu)$ 空间完备性！）**
回忆 Ch 30 定理 30.1：赋范空间 $(X, \|\cdot\|)$ 是 Banach 空间 $\iff$ 任意绝对收敛级数 $\sum_{k=1}^\infty \|f_k\| < \infty$ 必收敛！
请对 $X = L^1(\mu)$，任取满足 $\sum_{k=1}^\infty \int_\Omega |f_k|\,d\mu < \infty$ 的可测函数列 $\{f_k\}$：
1. 对非负部分和 $G_N(x) := \sum_{k=1}^N |f_k(x)|$ 调用 **MCT**，证明 $G(x) := \sum_{k=1}^\infty |f_k(x)| \in L^1(\mu)$，进而几乎处处有 $G(x) < \infty$，因此级数 $f(x) := \sum_{k=1}^\infty f_k(x)$ 几乎处处绝对收敛！
2. 令部分和 $S_N(x) := \sum_{k=1}^N f_k(x)$，利用控制函数 $|S_N(x) - f(x)| \le 2G(x) \in L^1(\mu)$ 调用 **DCT**，一步证出 $\|S_N - f\|_{L^1} \to 0$！（5 行正式闭环 Ch 30 的 Riesz-Fischer $L^1$ 完备性！）

**练习 5（两高斯测度之间的 Radon-Nikodym 导数与逆换测度）**
设 $P = \mathcal{N}(\mu, \sigma^2)$ 与 $Q = \mathcal{N}(0, \sigma^2)$ 为实轴上的两个同方差高斯概率测度。
1. 说明 $P \sim Q$，并零跳步化简 Radon-Nikodym 导数 $\dfrac{dP}{dQ}(x) = \exp\!\left(\dfrac{\mu}{\sigma^2}x - \dfrac{\mu^2}{2\sigma^2}\right)$（这就是 Ch 42 Girsanov 定理的离散一维原型！）；
2. 直接利用期望公式校验 $\mathbb{E}_Q\!\left[\frac{dP}{dQ}(X)\right] = 1$ 与 $\mathbb{E}_Q\!\left[X\frac{dP}{dQ}(X)\right] = \mu$！

---

#### 🔵 Python 探索与验证题

**练习 6（康托“魔鬼阶梯”奇异连续分布可视化与 Fatou 移动方块对比）**
复制并修改 [`scripts/ch33_measure_theory_and_probability_axioms.py`](../scripts/ch33_measure_theory_and_probability_axioms.py)：
1. 用递归迭代 $F_{k+1}(x) = \frac{1}{2}F_k(3x)\mathbf{1}_{[0,1/3]} + \frac{1}{2}\mathbf{1}_{(1/3, 2/3)} + \left(\frac{1}{2} + \frac{1}{2}F_k(3x-2)\right)\mathbf{1}_{[2/3, 1]}$ 画出前 $6$ 阶 **康托分布 CDF（魔鬼阶梯，Devil's Staircase）**！你会亲眼目睹一个**处处连续、几乎处处导数为 $0$**（$F'(x)=0\;\lambda$-a.e.！）却从 $0$ 稳步攀升到 $1$ 的惊奇概率分布——它是 $P \perp \lambda$ 却没有任何离散原子跳变的**奇异连续测度**活化石！

---

<details>
<summary>查看分步参考解答（严禁跳步）</summary>

#### 练习 1 解答
1. **假！** 反例：在 $([0, 1], \mathcal{B}([0, 1]), \lambda)$ 上取 $A = \{0.5\}$（甚至取 $A = \mathbb{Q}\cap[0,1]$！），$A \neq \emptyset$ 但 $P(A) = 0$！
2. **假！** 反例：取 $\Omega = \{1, 2, 3\}$，$\mathcal{F}_1 = \{\emptyset, \{1\}, \{2, 3\}, \Omega\}$，$\mathcal{F}_2 = \{\emptyset, \{2\}, \{1, 3\}, \Omega\}$。二者皆是 $\sigma$-代数，但 $\{1\}, \{2\} \in \mathcal{F}_1 \cup \mathcal{F}_2$，它们的并集 $\{1, 2\} \notin \mathcal{F}_1 \cup \mathcal{F}_2$，违背并集封闭！
3. **真！** 设 $P(A) > 0, P(B) > 0$ 且 $A \cap B = \emptyset$。则 $P(A\cap B) = P(\emptyset) = 0 < P(A)P(B)$，故必不独立！
4. **假！** 反例：$f_n(x) = \frac{1}{n}\mathbf{1}_{[0, n]}(x)$（或 $\mathbf{1}_{[n, \infty)}(x)$）在 $\mathbb{R}$ 上单调递减趋于 $0$，但 $\int_{\mathbb{R}} f_n\,d\lambda \equiv 1 \not\to 0$！（递减收敛需额外要求某项 $f_1 \in L^1$ 充当 DCT 控制函数！）
5. **真！** 对任意 $A \in \mathcal{B}(\mathbb{R})$，若 $P(A) = \int_A \frac{1}{\sqrt{2\pi}}e^{-x^2/2}\,dx = 0$，因高斯密度处处严格为正，必有 $\lambda(A) = 0 \implies Q(A) = \lambda(A\cap[0,1]) = 0$，故 $Q \ll P$！反之取 $A = [2, 3]$，有 $Q(A) = 0$ 但 $P(A) > 0$，故 $P \not\ll Q$！$\blacksquare$

#### 练习 2 解答
记尾并事件 $B_n := \bigcup_{k=n}^\infty A_k$。显然 $B_1 \supseteq B_2 \supseteq \cdots$ 递减且 $\bigcap_{n=1}^\infty B_n = \limsup_{n\to\infty} A_n$。
先由概率**上连续性（33.4）**，再对每个 $B_n$ 套用 **Union Bound（33.2）**：
$$P\!\left(\limsup_{n\to\infty} A_n\right) \;=\; P\!\left(\bigcap_{n=1}^\infty B_n\right) \;=\; \lim_{n\to\infty} P(B_n) \;=\; \lim_{n\to\infty} P\!\left(\bigcup_{k=n}^\infty A_k\right) \;\le\; \lim_{n\to\infty}\sum_{k=n}^\infty P(A_k) \;=\; 0$$
（因收敛正项级数 $\sum_{k=1}^\infty P(A_k) < \infty$ 的尾和必趋于 $0$！）故 $P(\limsup_{n\to\infty} A_n) = 0$！$\blacksquare$

#### 练习 3 解答
固定 $t \in (a, b)$，任取非零实数列 $h_n \to 0$（使 $t + h_n \in (a, b)$）。构造差商函数列：
$$q_n(x) \;:=\; \frac{f(t + h_n, x) - f(t, x)}{h_n}$$
- **逐点极限**：由可微性，$\lim_{n\to\infty} q_n(x) = \frac{\partial f}{\partial t}(t, x)$；
- **公共 $L^1$ 控制**：对每个 $n$ 与 $x$，由 Ch 07 Lagrange 中值定理，存在介于 $t$ 与 $t + h_n$ 之间的 $\xi_n(x) \in (a, b)$ 使：
  $$|q_n(x)| \;=\; \left|\frac{\partial f}{\partial t}(\xi_n(x), x)\right| \;\le\; g(x) \;\in\; L^1(\mu)$$
- 直接对 $\{q_n\}$ 调用 **DCT（33.13）**：
  $$\lim_{n\to\infty}\frac{F(t + h_n) - F(t)}{h_n} \;=\; \lim_{n\to\infty}\int_\Omega q_n(x)\,d\mu(x) \;=\; \int_\Omega \frac{\partial f}{\partial t}(t, x)\,d\mu(x)$$
因 $\{h_n\}$ 为任意趋零非零列，由 Heine 归结定理立证 $F'(t) = \int_\Omega \frac{\partial f}{\partial t}(t, x)\,d\mu(x)$！$\blacksquare$

#### 练习 4 解答
1. 令 $G_N(x) := \sum_{k=1}^N |f_k(x)|$，显然 $0 \le G_1 \le G_2 \le \cdots \uparrow G(x) := \sum_{k=1}^\infty |f_k(x)|$。调用 **MCT（33.11）**：
   $$\int_\Omega G\,d\mu \;=\; \lim_{N\to\infty}\int_\Omega G_N\,d\mu \;=\; \lim_{N\to\infty}\sum_{k=1}^N \int_\Omega |f_k|\,d\mu \;=\; \sum_{k=1}^\infty \|f_k\|_{L^1} \;<\; \infty$$
   故 $G \in L^1(\mu)$！若集合 $E := \{x : G(x) = +\infty\}$ 测度 $\mu(E) > 0$，则 $\int_\Omega G\,d\mu \ge \infty \cdot \mu(E) = +\infty$ 矛盾！故 $\mu(E) = 0$，即几乎处处 $G(x) < \infty$，从而绝对收敛级数 $f(x) := \sum_{k=1}^\infty f_k(x)$ 几乎处处有限收敛（在零测集 $E$ 上置 $0$）！
2. 令 $S_N := \sum_{k=1}^N f_k$，则 $S_N \to f$ a.e. 且 $|S_N - f| \le |S_N| + |f| \le G + G = 2G \in L^1(\mu)$！直接调用 **DCT（33.13）** 立得 $\|S_N - f\|_{L^1} = \int_\Omega |S_N - f|\,d\mu \to 0$！由 Ch 30 定理 30.1 完证 **$L^1(\mu)$ 是完备的 Banach 空间**！$\blacksquare$

#### 练习 5 解答
1. 两者密度在 $\mathbb{R}$ 上处处严格为正，故拥有完全相同的零测集（$P \sim Q$）。直接作密度比并配方化简：
   $$\frac{dP}{dQ}(x) \;=\; \frac{\frac{1}{\sqrt{2\pi}\sigma}\exp\!\left(-\frac{(x-\mu)^2}{2\sigma^2}\right)}{\frac{1}{\sqrt{2\pi}\sigma}\exp\!\left(-\frac{x^2}{2\sigma^2}\right)} \;=\; \exp\!\left(-\frac{x^2 - 2\mu x + \mu^2 - x^2}{2\sigma^2}\right) \;=\; \exp\!\left(\frac{\mu}{\sigma^2}x - \frac{\mu^2}{2\sigma^2}\right)$$
2. 验算：乘回 $Q$ 密度即完美还原 $P = \mathcal{N}(\mu, \sigma^2)$ 密度，故 $\mathbb{E}_Q[\frac{dP}{dQ}(X)] = \int_{-\infty}^\infty p(x)\,dx = 1$ 且 $\mathbb{E}_Q[X\frac{dP}{dQ}(X)] = \int_{-\infty}^\infty x\,p(x)\,dx = \mu$！$\blacksquare$

#### 练习 6 解答
在第 $k$ 阶迭代中，魔鬼阶梯在 $2^k - 1$ 个被挖掉的中间开区间（总长度 $1 - (2/3)^k \to 1$）上全部是水平平台（导数严格为 $0$！），全部 $1$ 单位的概率质量增量完全挤在剩余长度 $(2/3)^k \to 0$ 的康托集上。极限函数 $F(x)$ 满足一致收敛（$|F_{k+1} - F_k|_\infty \le 2^{-k-1}$），故处处连续（无任何跳跃原子），却在测度为 $1$ 的康托补集上恒有 $F'(x) = 0$——因此 $\int_0^1 F'(x)\,dx = 0 \neq 1 = F(1) - F(0)$（FTC II 在非绝对连续函数上的经典失效反例！）！

</details>
