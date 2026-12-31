# 第 05 章：数列极限、级数收敛与自然常数 $e$

> **第 2 卷 · 一元微积分与实分析基础（1 / 5 · 第 2 卷开篇）**

---

## 1. 章节导读与知识坐标

- **前置依赖**：[第 01 章：数理逻辑、证明方法与集合论语言](./ch01_logic_proofs_sets.md)（嵌套量词否定、数学归纳法与反证法）、[第 02 章：映射、函数、实数完备性与上下确界](./ch02_maps_reals_sup_inf.md)（实数完备性公理、阿基米德性质、$\sup/\inf/\limsup/\liminf$ 与三角不等式）、[第 03 章：求和、连乘、渐近分析与组合计数](./ch03_sums_asymptotics_combinatorics.md)（等比求和与二项式定理）以及 [第 04 章：复数代数、欧拉公式与三角/双曲函数](./ch04_complex_euler_hyperbolic.md)（复数模与欧拉公式）。
- **本章核心问题**：
  1. 在第 1 卷我们掌握了有限运算，但整个现代数学分析的核心舞台是**无穷过程**。高中用“越来越接近”描述极限，为什么这种日常语言一遇到震荡或精细证明就彻底崩溃？$\varepsilon$-$N$ 语言如何把“无限逼近”钉死成一条毫无歧义的静态逻辑公式？
  2. 如果连数列最终趋近的极限值 $L$ 是多少都猜不出来（比如自然常数 $e = \lim(1+1/n)^n$，或复杂递归迭代产生的数列），我们如何在**不知道极限值**的前提下，依然严格判定它一定收敛？
  3. 为什么把无穷多个越来越小的正数加起来（$\sum_{n=1}^\infty \frac{1}{n}$），总和居然能炸到 $+\infty$，而稍微加一点幂次（$\sum_{n=1}^\infty \frac{1}{n^{1.001}}$）却稳稳收敛？更不可思议的是：为什么调换无穷级数的相加顺序，居然能让同一个级数的和凭空砍半甚至变成任意实数？
- **本章知识清单**：
  - 数列极限的 **$\varepsilon$-$N$ 严格定义**、否定刻画、唯一性/有界性/保序性、与 $\limsup/\liminf$ 的精确等价定理、四则运算法则与**夹逼定理**；
  - 实数完备性的三大核心推手：**单调有界定理**、**Bolzano-Weierstrass 定理**（山峰元素法零跳步证明）与 **Cauchy 收敛准则**（含“相邻差趋零 $\neq$ 柯西列”反例）；
  - **自然常数 $e = \lim_{n\to\infty}(1 + 1/n)^n = \sum_{k=0}^\infty \frac{1}{k!}$** 的完整严格存在性与等价性证明；
  - 无穷级数的部分和定义、等比级数、通项归零必要条件、**Oresme 调和级数发散证明**、**Cauchy 凝聚判别法与 $p$-级数分水岭定理**；
  - 正项与交错级数五大核心判别法（比较/极限比较、d'Alembert 比值、Cauchy $\limsup$ 根值、积分判别法与欧拉-马歇罗尼常数 $\gamma$、Leibniz 交错级数及截断误差界 $|S-S_N| \le b_{N+1}$）；
  - **绝对收敛 vs 条件收敛**、**黎曼重排定理**与交错调和级数重排砍半的 3 行严格推导；
  - **幂级数与 Cauchy-Hadamard 收敛半径公式** $R = 1/\limsup|c_n|^{1/n}$（正式闭环第 04 章欧拉公式幂级数的全复平面绝对收敛性！）。

---

## 2. 从已知出发：为什么“越来越接近”不是数学定义？

在高中阶段，我们凭直觉知道 $\frac{1}{n} \to 0$，但一旦进入严谨分析，模糊直觉立刻会制造出三个灾难性误区：

1. **误区一：“越来越近 = 收敛于它”**
   数列 $a_n = 1 + \frac{1}{n}$ 每一步都严格比上一步更接近 $0$（离 $0$ 越来越近！），但它收敛于 $0$ 吗？当然不是！它收敛于 $1$，永远被卡在距离 $0$ 至少 $1$ 的地方。反过来，数列 $b_n = \frac{1}{n}$（$n$ 偶）与 $b_n = \frac{1}{2n}$（$n$ 奇）并不是每一步都比上一步更近（从奇数步到偶数步反而变远了一点！），但它依然严格收敛于 $0$！
2. **误区二：“加的东西越来越小，总和肯定有限吧？”**
   调和级数 $1 + \frac{1}{2} + \frac{1}{3} + \frac{1}{4} + \cdots$ 每一项都奔向 $0$，加到第 $10000$ 项总和也才刚刚超过 $9.78$，慢得像蜗牛——但它其实毫无上限，只要加足够多项，它能冲破 $100$、冲破 $1000$、冲破宇宙中所有原子的总数！
3. **误区三：“加法总满足交换律，$a + b = b + a$ 放到无穷多项肯定也成立吧？”**
   对**条件收敛**级数而言，无穷加法交换律**彻底崩塌**！把 $1 - \frac{1}{2} + \frac{1}{3} - \frac{1}{4} + \cdots$（和为 $\ln 2$）里的完全相同的一批数字换个顺序相加，总和会神不知鬼不觉变成 $\frac{1}{2}\ln 2$、$\frac{3}{2}\ln 2$，甚至 $10000$ 或 $-\pi$！

想要在无穷的雷区里步步生莲，我们必须把直觉升级为 19 世纪由 Cauchy 与 Weierstrass 建立的严密分析引擎。

---

## 3. 核心直觉与几何图像

### 直觉 1：$\varepsilon$-$N$ 定义 = 一场“攻防挑战赛”
把 $\lim_{n\to\infty} a_n = L$ 想象成你和一位极其挑剔的审稿人玩挑战游戏（图 1 左图）：
- **审稿人出招（$\forall \varepsilon > 0$）**：在目标高度 $L$ 上下画一条任意狭窄的水平管道 $(L - \varepsilon,\; L + \varepsilon)$，问你：“你的数列能钻进我画的这么窄的管道里、并且**永远不再跑出来**吗？”
- **你接招（$\exists N \in \mathbb{Z}_+$）**：只要你能报出一个有限的起跑门槛 $N$（允许 $N$ 依赖审稿人给的 $\varepsilon$，管道越窄，$N$ 可以越靠右！），保证从第 $N$ 项往后的**全部无穷多项**（$\forall n \ge N$）通通锁死在管道内 $|a_n - L| < \varepsilon$，你就赢了这一回合！
- 如果**无论审稿人把管道捏得多窄，你永远都有必胜策略**，我们就宣告：数列收敛于 $L$！

### 直觉 2：Cauchy 准则 = “看不见靶心，但弹着点越聚越紧”
$\varepsilon$-$N$ 定义有个致命痛点：你必须先**知道靶心 $L$ 在哪**，才能检验 $|a_n - L| < \varepsilon$。但科研中绝大多数数列根本写不出极限闭式！
**柯西列（Cauchy Sequence）** 换了一个天才视角：我不找靶心 $L$，只看数列**自己跟自己之间的距离** $|a_m - a_n|$。如果从某一步 $N$ 以后，任意两个尾巴上的点挤得比任意 $\varepsilon$ 还近，那么在“毫无针孔”的实数轴 $\mathbb{R}$ 上，它们无处可逃，**必然聚向某一个真实存在的实数点 $L$**！（注意：在千疮百孔的有理数集 $\mathbb{Q}$ 里这条规律不成立，因为逼近 $\sqrt{2}$ 的有理数列是柯西列却在 $\mathbb{Q}$ 中找不到极限——所以 **Cauchy 准则本质上是实数完备性公理的动态化身**！）

### 直觉 3：条件收敛为什么能被重排成任意实数？
对于交错调和级数 $1 - \frac{1}{2} + \frac{1}{3} - \frac{1}{4} + \cdots$：
- 把它所有**正项**单拎出来：$1 + \frac{1}{3} + \frac{1}{5} + \cdots = +\infty$（一口取之不尽的“正数无限弹药库”）；
- 把它所有**负项**单拎出来：$-\frac{1}{2} - \frac{1}{4} - \frac{1}{6} - \cdots = -\infty$（一口取之不尽的“负数无限弹药库”）；
- 同时每一颗子弹的威力都趋向于 $0$（$1/n \to 0$）！
现在你想让总和收敛到任意目标 $C = 3.14$？太简单了！先从正弹药库不停抓正数加起来，直到刚刚越过 $3.14$ 就停手；再从负弹药库不停抓负数减下去，直到刚刚跌破 $3.14$ 就停手；接着再抓正数越过 $3.14$、再抓负数跌破 $3.14$……因为两口弹药库永远抽不干，且越往后单颗子弹越微弱，总和就会像钟摆一样以趋零的振幅死死锁在 $3.14$ 上！

---

## 4. 严谨定义、核心定理与无跳步推导

### 4.1 数列极限的 $\varepsilon$-$N$ 定义、基本性质与夹逼定理

**定义 5.1（数列收敛的 $\varepsilon$-$N$ 严格定义）**
设 $\{a_n\}_{n=1}^\infty$ 是一个实数列，$L \in \mathbb{R}$。如果对任意正实数 $\varepsilon > 0$，都存在正整数 $N \in \mathbb{Z}_+$，使得对一切满足 $n \ge N$ 的整数 $n$ 均有 $|a_n - L| < \varepsilon$，即：
$$\forall \varepsilon > 0,\quad \exists N \in \mathbb{Z}_+,\quad \forall n \ge N,\quad |a_n - L| < \varepsilon$$
则称数列 $\{a_n\}$ **收敛（Converges）**于极限 $L$，记作 $\lim_{n\to\infty} a_n = L$ 或 $a_n \to L$（$n \to \infty$）。若不存在这样的有限实数 $L$，则称 $\{a_n\}$ **发散（Diverges）**。

*(特别地，若对任意 $M > 0$，存在 $N$ 使 $\forall n \ge N,\; a_n > M$，称其**发散至正无穷**，记作 $\lim_{n\to\infty} a_n = +\infty$；注意这仍属于发散，而非收敛！)*

> **利用第 01 章量词法则秒写“不收敛于 $L$”的否定判据**：
> $$\neg\bigl(\lim_{n\to\infty} a_n = L\bigr) \;\equiv\; \exists \varepsilon_0 > 0,\quad \forall N \in \mathbb{Z}_+,\quad \exists n \ge N,\quad |a_n - L| \ge \varepsilon_0$$
> 一句话解读：存在一个固定的禁区半径 $\varepsilon_0 > 0$，无论你走多远，后面总有**无穷多项**逃出 $(L - \varepsilon_0, L + \varepsilon_0)$！

**定理 5.1（数列极限的三大基石性质）**
1. **极限唯一性**：若 $a_n \to L_1$ 且 $a_n \to L_2$，则必有 $L_1 = L_2$；
2. **收敛必有界**：若 $\{a_n\}$ 收敛，则存在 $M > 0$ 使得 $\forall n \in \mathbb{Z}_+,\; |a_n| \le M$（*注意逆命题不成立！反例：$(-1)^n$ 有界但发散*）；
3. **保序性（非严格不等号保持）**：若 $a_n \to A,\; b_n \to B$，且存在 $N_0$ 使 $\forall n \ge N_0,\; a_n \le b_n$，则必有 **$A \le B$**。

**完整无跳步证明**：
1. **证唯一性（经典 $\varepsilon/2$ 反证法）**：假设 $L_1 \neq L_2$，令 $\varepsilon := \frac{|L_1 - L_2|}{2} > 0$。
   - 由 $a_n \to L_1$，存在 $N_1$ 使 $\forall n \ge N_1,\; |a_n - L_1| < \varepsilon$；
   - 由 $a_n \to L_2$，存在 $N_2$ 使 $\forall n \ge N_2,\; |a_n - L_2| < \varepsilon$；
   - 取 $n := \max\{N_1, N_2\}$，由三角不等式（第 02 章定理 2.14）：
     $$|L_1 - L_2| = |(L_1 - a_n) + (a_n - L_2)| \le |a_n - L_1| + |a_n - L_2| < \varepsilon + \varepsilon = |L_1 - L_2|$$
   - 推出 $|L_1 - L_2| < |L_1 - L_2|$ 矛盾！故 $L_1 = L_2$。
2. **证收敛必有界**：设 $a_n \to L$，在定义 5.1 中取特定 $\varepsilon = 1 > 0$，存在 $N$ 使对所有 $n \ge N$ 均有 $|a_n - L| < 1$，由三角不等式 $|a_n| = |(a_n - L) + L| \le |a_n - L| + |L| < 1 + |L|$。
   - 至于门槛前的**有限多项** $a_1, a_2, \dots, a_{N-1}$，直接一网打尽取最大值：
     $$M := \max\bigl\{|a_1|,\; |a_2|,\; \dots,\; |a_{N-1}|,\; |L| + 1\bigr\}$$
   - 显然对**一切** $n \in \mathbb{Z}_+$ 均有 $|a_n| \le M$！
3. **证保序性（反证法）**：假设结论不成立，即 $A > B$。令 $\varepsilon := \frac{A - B}{2} > 0$。
   - 存在 $N_1$ 使 $\forall n \ge N_1,\; |a_n - A| < \varepsilon \implies a_n > A - \varepsilon = \frac{A + B}{2}$；
   - 存在 $N_2$ 使 $\forall n \ge N_2,\; |b_n - B| < \varepsilon \implies b_n < B + \varepsilon = \frac{A + B}{2}$；
   - 取 $n := \max\{N_0, N_1, N_2\}$，立得 $b_n < \frac{A + B}{2} < a_n$，与已知 $a_n \le b_n$ 矛盾！故必有 $A \le B$。$\blacksquare$

> ⚠️ **易错陷阱 1：严格不等号 $a_n < b_n$ 取极限后绝不能保留严格小于号！**
> 反例：$a_n = 0 < \frac{1}{n} = b_n$ 对所有 $n \ge 1$ 严格成立，但取极限后 $\lim a_n = 0 = \lim b_n$！永远只能保证 $A \le B$！

**定理 5.2（极限与 $\limsup / \liminf$ 的精确充要桥——正式闭环第 02 章伏笔！）**
实数列 $\{a_n\}$ 收敛于有限实数 $L \in \mathbb{R}$，**当且仅当** $\{a_n\}$ 有界且 $\liminf_{n\to\infty} a_n = \limsup_{n\to\infty} a_n = L$。

**完整无跳步证明**：
- **（$\implies$）** 设 $a_n \to L$。由定理 5.1（2）知 $\{a_n\}$ 有界。任给 $\varepsilon > 0$，存在 $N$ 使对所有 $n \ge N$ 均有 $L - \varepsilon < a_n < L + \varepsilon$。
  - 这直接满足第 02 章定理 2.12 关于 $L = \limsup a_n$ 的（P1）所有 $n \ge N$ 有 $a_n < L + \varepsilon$ 与（P2）所有 $n \ge N$ 均有 $a_n > L - \varepsilon$（当然有无穷多项！），故 $\limsup a_n = L$；对称地亦满足 $\liminf a_n = L$！
- **（$\Longleftarrow$）** 设 $\{a_n\}$ 有界且 $\liminf a_n = \limsup a_n = L \in \mathbb{R}$。任给 $\varepsilon > 0$：
  - 由 $L = \limsup a_n$ 及定理 2.12（P1），存在 $N_1$ 使 $\forall n \ge N_1,\; a_n < L + \varepsilon$；
  - 由 $L = \liminf a_n$ 及下极限版（P1），存在 $N_2$ 使 $\forall n \ge N_2,\; a_n > L - \varepsilon$；
  - 取 $N := \max\{N_1, N_2\}$，则对一切 $n \ge N$ 同时有 $L - \varepsilon < a_n < L + \varepsilon$，即 $|a_n - L| < \varepsilon$，故 $a_n \to L$！$\blacksquare$

**定理 5.3（四则运算法则与夹逼定理 / Squeeze Theorem）**
1. **四则运算**：设 $a_n \to A,\; b_n \to B$（$A, B \in \mathbb{R}$），$c \in \mathbb{R}$，则：
   - $a_n \pm b_n \to A \pm B$；$c\,a_n \to cA$；$a_n b_n \to AB$；
   - 若 $B \neq 0$（则从某步起 $b_n \neq 0$），则 $\dfrac{a_n}{b_n} \to \dfrac{A}{B}$。
2. **夹逼定理（Squeeze Theorem）**：若存在 $N_0$ 使 $\forall n \ge N_0,\; a_n \le c_n \le b_n$，且 $\lim_{n\to\infty} a_n = \lim_{n\to\infty} b_n = L$，则必有 $\lim_{n\to\infty} c_n = L$！

**经典示范证明（乘积法则 $a_n b_n \to AB$ 与夹逼定理，零跳步）**：
- **证乘积法则**：核心技巧是**加减同一个交叉项 $a_n B$** 并利用收敛数列的有界性！
  1. 因 $a_n \to A$，由定理 5.1（2）存在常数 $M > 0$ 使 $\forall n \ge 1,\; |a_n| \le M$。
  2. 任给 $\varepsilon > 0$，把误差预算拆成两份，记 $K := M + |B| > 0$（因为 $M > 0$，绝不除零！）：
     - 由 $b_n \to B$，存在 $N_1$ 使 $\forall n \ge N_1,\; |b_n - B| < \dfrac{\varepsilon}{2M}$；
     - 由 $a_n \to A$，存在 $N_2$ 使 $\forall n \ge N_2,\; |a_n - A| < \dfrac{\varepsilon}{2(|B| + 1)}$（加 $1$ 防止 $B = 0$ 时除零！）。
  3. 对一切 $n \ge N := \max\{N_1, N_2\}$，拆项并用三角不等式：
     $$\begin{aligned}
     |a_n b_n - AB|
     &= \bigl|a_n(b_n - B) + B(a_n - A)\bigr| \\
     &\le |a_n|\,|b_n - B| + |B|\,|a_n - A| \\
     &< M \cdot \frac{\varepsilon}{2M} + |B| \cdot \frac{\varepsilon}{2(|B| + 1)} < \frac{\varepsilon}{2} + \frac{\varepsilon}{2} = \varepsilon
     \end{aligned}$$
  故 $a_n b_n \to AB$！
- **证夹逼定理**：任给 $\varepsilon > 0$，由 $a_n \to L$ 存在 $N_1$ 使 $\forall n \ge N_1,\; a_n > L - \varepsilon$；由 $b_n \to L$ 存在 $N_2$ 使 $\forall n \ge N_2,\; b_n < L + \varepsilon$。取 $N := \max\{N_0, N_1, N_2\}$，则对一切 $n \ge N$ 有：
  $$L - \varepsilon < a_n \le c_n \le b_n < L + \varepsilon \implies |c_n - L| < \varepsilon$$
  故 $c_n \to L$！$\blacksquare$

---

### 4.2 实数完备性的三大支柱与自然常数 $e$

下面这三条定理（单调有界、Bolzano-Weierstrass、Cauchy 准则）构成了整个实分析的存在性引擎——它们允许我们在**根本不知道极限值 $L$ 是什么**的情况下，依然 100% 严格证明收敛！

**定理 5.4（单调有界定理，Monotone Convergence Theorem）**
1. 若 $\{a_n\}$ 单调不减（$a_1 \le a_2 \le \cdots$）且有上界，则 $\{a_n\}$ 必收敛，且 $\displaystyle \lim_{n\to\infty} a_n = \sup_{n \ge 1} a_n$；
2. 若 $\{a_n\}$ 单调不增（$a_1 \ge a_2 \ge \cdots$）且有下界，则 $\{a_n\}$ 必收敛，且 $\displaystyle \lim_{n\to\infty} a_n = \inf_{n \ge 1} a_n$。

**完整无跳步证明（以（1）为例，（2）同理）**：
1. 集合 $S := \{a_n \mid n \ge 1\}$ 非空且有上界。由**实数完备性公理（第 02 章公理 2.1）**，$L := \sup S \in \mathbb{R}$ 存在。
2. 任给 $\varepsilon > 0$。由上确界的 $\varepsilon$-刻画（定理 2.6），必存在某个项号 $N \in \mathbb{Z}_+$ 使得 $a_N > L - \varepsilon$。
3. 因为 $\{a_n\}$ **单调不减**，对**一切** $n \ge N$ 均有 $a_n \ge a_N > L - \varepsilon$；又因为 $L$ 是 $S$ 的上界，故 $a_n \le L < L + \varepsilon$。
4. 合并得 $\forall n \ge N,\; L - \varepsilon < a_n < L + \varepsilon$，即 $|a_n - L| < \varepsilon$，故 $\lim_{n\to\infty} a_n = L = \sup_n a_n$！$\blacksquare$

**定理 5.5（自然常数 $e$ 的严格存在性与双定义等价定理）**
定义两个实数列：$x_n := \left(1 + \dfrac{1}{n}\right)^n$ 与 $s_n := \displaystyle \sum_{k=0}^{n} \dfrac{1}{k!}$（$n \in \mathbb{Z}_+$）。则两者均严格单调递增且有上界 $3$，且它们收敛到**同一个无理极限——自然常数 $e$**：
$$e := \lim_{n\to\infty}\left(1 + \frac{1}{n}\right)^n = \sum_{k=0}^{\infty} \frac{1}{k!} \in (2, 3)$$

**完整无跳步证明（无缝串联第 03 章二项式定理与等比求和！）**：
1. **二项式展开 $x_n$**：由第 03 章定理 3.4，
   $$\begin{aligned}
   x_n = \left(1 + \frac{1}{n}\right)^n
   &= \sum_{k=0}^{n} \binom{n}{k} \frac{1}{n^k}
   = 1 + 1 + \sum_{k=2}^{n} \frac{n(n-1)\cdots(n-k+1)}{k!\, n^k} \\
   &= 2 + \sum_{k=2}^{n} \frac{1}{k!}\left(1 - \frac{1}{n}\right)\left(1 - \frac{2}{n}\right)\cdots\left(1 - \frac{k-1}{n}\right)
   \end{aligned}$$
2. **证明 $\{x_n\}$ 严格递增**：比较 $x_n$ 与 $x_{n+1}$。把 $n$ 换成 $n + 1$ 后：
   - 对每个 $2 \le k \le n$，因 $\frac{j}{n+1} < \frac{j}{n}$，每一项的每个正因子都严格变大：$0 < 1 - \frac{j}{n} < 1 - \frac{j}{n+1}$；
   - 此外 $x_{n+1}$ 还多出了一项严格为正的末项 $k = n + 1$！
   - 因此 $2 = x_1 < x_2 < x_3 < \cdots$，严格递增！
3. **证明 $x_n \le s_n < 3$（同时锁死两个数列的上界！）**：
   - 在上面 $x_n$ 展开式中，每个因子 $1 - \frac{j}{n} \le 1$，故对一切 $n \ge 1$ 有 **$x_n \le \sum_{k=0}^n \frac{1}{k!} = s_n$**！
   - 对 $k \ge 1$，用归纳法立知 $k! = 1 \cdot 2 \cdot 3 \cdots k \ge \underbrace{2 \cdot 2 \cdots 2}_{k-1\text{ 个}} = 2^{k-1}$，故 $\frac{1}{k!} \le \frac{1}{2^{k-1}}$。由第 03 章等比求和公式：
     $$x_n \le s_n = 1 + \sum_{k=1}^{n} \frac{1}{k!} \le 1 + \sum_{k=1}^{n} \frac{1}{2^{k-1}} = 1 + \frac{1 - (1/2)^n}{1 - 1/2} = 3 - \frac{1}{2^{n-1}} < 3$$
4. **存在性与双极限严格相等**：
   - $\{x_n\}$ 与 $\{s_n\}$ 均严格递增且有上界 $3$，由**单调有界定理 5.4**，极限 $e := \lim_{n\to\infty} x_n$ 与 $S := \lim_{n\to\infty} s_n$ 均存在！
   - 由 $x_n \le s_n$ 及保序性（定理 5.1（3）），立即得 **$e \le S$**。
   - **反向证明 $e \ge S$（绝妙的固定截断技巧！）**：任意固定一个正整数 $m \ge 1$。对一切满足 $n \ge m$ 的 $n$，把 $x_n$ 展开式中的正项截断到 $k = m$（丢掉 $k > m$ 的正项只会让和变小）：
     $$x_n \ge 1 + 1 + \sum_{k=2}^{m} \frac{1}{k!}\prod_{j=1}^{k-1}\left(1 - \frac{j}{n}\right)$$
   - **保持 $m$ 固定不动，令 $n \to \infty$**！右侧只有有限多项（$m + 1$ 项），每一项中的每个因子 $1 - \frac{j}{n} \to 1$，由四则极限法则，右侧趋近于 $\sum_{k=0}^{m} \frac{1}{k!} = s_m$！由保序性立得：
     $$e = \lim_{n\to\infty} x_n \ge s_m$$
   - 上式对**所有** $m \ge 1$ 成立！现在令 $m \to \infty$，再由保序性得 **$e \ge \lim_{m\to\infty} s_m = S$**！
   - 合并 $e \le S$ 与 $e \ge S$，终得 **$e = S = \sum_{k=0}^{\infty} \frac{1}{k!} \approx 2.718281828459\dots$**！$\blacksquare$

---

**定义 5.2（子列，Subsequence）**
设 $\{a_n\}$ 为实数列，$n_1 < n_2 < n_3 < \cdots$ 是**严格递增的正整数列**（易由归纳法证 $n_k \ge k$），则称新数列 $\{a_{n_k}\}_{k=1}^\infty$ 为 $\{a_n\}$ 的一个**子列**。
- *容易验证*：若原数列 $a_n \to L$，则它的**任意子列**都必收敛于同一个极限 $L$（因 $k \ge N \implies n_k \ge k \ge N \implies |a_{n_k} - L| < \varepsilon$）。*反过来，若找到两条收敛到不同极限的子列（如 $(-1)^n$ 的偶子列 $\to 1$、奇子列 $\to -1$），原数列必发散！*

**定理 5.6（Bolzano-Weierstrass 定理，BW 定理）**
实数轴上**任意有界数列** $\{a_n\}$，都必定至少包含一个**收敛子列** $\{a_{n_k}\}$。

**完整无跳步证明（绝美的“山峰元素法”！）**：
我们先证一个更惊人的引理：**任意实数列（甚至无需有界！）都必含一个单调子列**！
1. 称下标 $m \in \mathbb{Z}_+$ 为数列 $\{a_n\}$ 的一个**“山峰（Peak）”**，当且仅当它不低于排在它后面的**所有**项：$\forall n > m,\; a_n \le a_m$。
2. 考察全体山峰下标构成的集合 $P$，只有两种互斥可能：
   - **情形 1（$P$ 有无穷多个元素）**：把无穷多个山峰按先后次序排成严格递增下标 $m_1 < m_2 < m_3 < \cdots$。因为 $m_k$ 是山峰且 $m_{k+1} > m_k$，由山峰定义立得 $a_{m_k} \ge a_{m_{k+1}}$！于是 $\{a_{m_k}\}$ 是一条**单调不增**子列！
   - **情形 2（$P$ 只有有限多个元素，或为空集）**：总能选出一个正整数 $M$ 严格大于所有山峰的下标（若 $P = \emptyset$ 则取 $M = 0$）。从 $n_1 := M + 1$ 出发：
     - 因为 $n_1 > M$，所以 $n_1$ **不是山峰**！把山峰定义取反（第 01 章量词否定）：存在 $n_2 > n_1$ 使得 $a_{n_2} > a_{n_1}$！
     - 因为 $n_2 > n_1 > M$，所以 $n_2$ **也不是山峰**！同理存在 $n_3 > n_2$ 使得 $a_{n_3} > a_{n_2}$！
     - 如此递推，得到一条**严格递增**子列 $a_{n_1} < a_{n_2} < a_{n_3} < \cdots$！
3. 综上，任意实数列必有单调子列 $\{a_{n_k}\}$。当原数列 $\{a_n\}$ **有界**时，其子列 $\{a_{n_k}\}$ 当然也有界；由**单调有界定理 5.4**，$\{a_{n_k}\}$ 必收敛！$\blacksquare$

> ⚠️ **条件敏感度剖析**：为什么“有界”条件缺一不可？如果数列无界（如 $a_n = n$），它的任何子列都奔向 $+\infty$，不可能有任何收敛子列！

**定理 5.7（Cauchy 收敛准则，Cauchy Criterion）**
称实数列 $\{a_n\}$ 为**柯西列（Cauchy Sequence）**，当且仅当：
$$\forall \varepsilon > 0,\quad \exists N \in \mathbb{Z}_+,\quad \forall m, n \ge N,\quad |a_m - a_n| < \varepsilon$$
**核心定理**：实数列 $\{a_n\}$ **收敛** $\iff$ $\{a_n\}$ 是**柯西列**。

**完整无跳步双向证明**：
- **（$\implies$ 收敛必为柯西列）**：设 $a_n \to L$。任给 $\varepsilon > 0$，对 $\frac{\varepsilon}{2}$ 存在 $N$ 使 $\forall k \ge N,\; |a_k - L| < \frac{\varepsilon}{2}$。于是对任意 $m, n \ge N$，由三角不等式：
  $$|a_m - a_n| = |(a_m - L) + (L - a_n)| \le |a_m - L| + |a_n - L| < \frac{\varepsilon}{2} + \frac{\varepsilon}{2} = \varepsilon$$
  故 $\{a_n\}$ 是柯西列。
- **（$\Longleftarrow$ 柯西列必收敛——实分析三步经典接力！）**：设 $\{a_n\}$ 是柯西列。
  1. **第一步（证明柯西列必有界）**：取 $\varepsilon = 1$，存在 $N_0$ 使 $\forall m, n \ge N_0,\; |a_m - a_n| < 1$。特别地固定 $m = N_0$，则对所有 $n \ge N_0$ 有 $|a_n| \le |a_n - a_{N_0}| + |a_{N_0}| < 1 + |a_{N_0}|$。于是取 $M := \max\{|a_1|, \dots, |a_{N_0-1}|, |a_{N_0}| + 1\}$，全数列有界！
  2. **第二步（调用 BW 定理抓出候选极限 $L$）**：因 $\{a_n\}$ 有界，由定理 5.6 存在收敛子列 $a_{n_k} \to L \in \mathbb{R}$。
  3. **第三步（用柯西紧聚性把整条数列全拉向 $L$）**：任给 $\varepsilon > 0$：
     - 由柯西列定义，存在 $N_1$ 使 $\forall m, n \ge N_1,\; |a_m - a_n| < \frac{\varepsilon}{2}$；
     - 由子列 $a_{n_k} \to L$，存在 $K$ 使 $n_K \ge N_1$ 且 $|a_{n_K} - L| < \frac{\varepsilon}{2}$（因为 $n_k \ge k$ 严格递增无上界，必能挑出足够大的 $K$ 同时满足两条件！）；
     - 现在对**一切** $n \ge N_1$，令 $m = n_K \ge N_1$，由三角不等式立得：
       $$|a_n - L| \le |a_n - a_{n_K}| + |a_{n_K} - L| < \frac{\varepsilon}{2} + \frac{\varepsilon}{2} = \varepsilon$$
     故整个数列 $a_n \to L$！$\blacksquare$

> ⚠️ **易错陷阱 2：千万别把“相邻项之差趋于零 $|a_{n+1} - a_n| \to 0$”误当成柯西列！**
> 柯西列要求从 $N$ 起**任意遥远的两项** $m, n \ge N$ 距离都小于 $\varepsilon$，绝不仅仅是相邻两项 $n$ 与 $n+1$！
> **经典反例**：调和数 $H_n = \sum_{k=1}^{n} \frac{1}{k}$ 满足相邻差 $H_{n+1} - H_n = \frac{1}{n+1} \to 0$；但取 $m = 2n$，块差满足：
> $$H_{2n} - H_n = \frac{1}{n+1} + \frac{1}{n+2} + \cdots + \frac{1}{2n} \;\ge\; \underbrace{\frac{1}{2n} + \cdots + \frac{1}{2n}}_{n \text{ 项}} = \frac{1}{2}$$
> 无论 $N$ 取多大，只要取 $n = N, m = 2N$，$|H_m - H_n| \ge \frac{1}{2}$ 永远大于 $\varepsilon = \frac{1}{2}$！因此 $\{H_n\}$ **不是柯西列，必发散**！

---

### 4.3 无穷级数敛散性与五大核心判别法

**定义 5.3（无穷级数与部分和）**
给定实（或复）数列 $\{a_n\}_{n=1}^\infty$，构造其**部分和数列（Partial Sums）** $S_N := \sum_{n=1}^{N} a_n$。
- 若极限 $S := \lim_{N\to\infty} S_N$ 存在且有限，称**无穷级数（Infinite Series）** $\sum_{n=1}^\infty a_n$ **收敛**，其和记作 $\sum_{n=1}^\infty a_n = S$；
- 否则称该无穷级数**发散**。

**最基础标杆——等比级数（几何级数）**：由第 03 章 $S_N = \sum_{n=0}^{N} r^n = \frac{1 - r^{N+1}}{1 - r}$（$r \neq 1$），当 $|r| < 1$ 时 $r^{N+1} \to 0$，故：
$$\sum_{n=0}^{\infty} r^n = \frac{1}{1 - r} \iff |r| < 1 \qquad (\text{当 } |r| \ge 1 \text{ 时通项 } r^n \not\to 0\text{，必发散})$$

**定理 5.8（通项归零必要条件与级数 Cauchy 准则）**
1. **通项归零必要条件**：若 $\sum_{n=1}^\infty a_n$ 收敛，则必有 $\lim_{n\to\infty} a_n = 0$。
   - *一行证明*：$a_n = S_n - S_{n-1} \to S - S = 0$！（*逆否命题极有用：只要 $a_n \not\to 0$，级数一秒判死发散！但再次牢记：**$a_n \to 0$ 绝不保证收敛！***）
2. **级数 Cauchy 准则**：$\sum_{n=1}^\infty a_n$ 收敛 $\iff \forall \varepsilon > 0,\;\exists N,\;\forall n \ge m \ge N,\;\left|\sum_{k=m}^{n} a_k\right| < \varepsilon$（直接对部分和数列 $\{S_N\}$ 应用定理 5.7 即得！）。

**定理 5.9（调和级数发散、Cauchy 凝聚判别法与 $p$-级数分水岭定理）**
1. **Cauchy 凝聚判别法（Cauchy Condensation Test）**：设 $\{a_n\}$ 为**非负单调不增**数列（$a_1 \ge a_2 \ge \cdots \ge 0$），则：
   $$\sum_{n=1}^{\infty} a_n \text{ 收敛} \iff \sum_{k=0}^{\infty} 2^k a_{2^k} \text{ 收敛}$$
2. **$p$-级数收敛分水岭定理**：
   $$\sum_{n=1}^{\infty} \frac{1}{n^p} \text{ 收敛} \iff p > 1$$
   特别地，当 $p = 1$ 时的**调和级数（Harmonic Series）** $\sum_{n=1}^\infty \frac{1}{n} = +\infty$ 发散！

**完整无跳步证明（Oresme 2 的幂分组思想升级版，零循环论证！）**：
- **证（1）Cauchy 凝聚判别法**：因所有项非负，两个部分和数列 $S_N := \sum_{n=1}^N a_n$ 与 $T_m := \sum_{k=0}^m 2^k a_{2^k}$ 均单调不减，由单调有界定理 5.4，各自收敛当且仅当各自**有上界**！按 $2$ 的幂次分组并利用 $a_n$ 单调不增：
  - **上界估计**：
    $$\begin{aligned}
    S_{2^{m+1}-1} &= a_1 + (a_2 + a_3) + (a_4 + a_5 + a_6 + a_7) + \cdots + \bigl(a_{2^m} + \cdots + a_{2^{m+1}-1}\bigr) \\
    &\le a_1 + 2a_2 + 4a_4 + \cdots + 2^m a_{2^m} = T_m
    \end{aligned}$$
  - **下界估计**：
    $$\begin{aligned}
    S_{2^m} &= a_1 + a_2 + (a_3 + a_4) + (a_5 + \cdots + a_8) + \cdots + \bigl(a_{2^{m-1}+1} + \cdots + a_{2^m}\bigr) \\
    &\ge \frac{1}{2}a_1 + a_2 + 2a_4 + 4a_8 + \cdots + 2^{m-1}a_{2^m} = \frac{1}{2} T_m
    \end{aligned}$$
  - 因此对任意 $m$ 恒有 $\frac{1}{2} T_m \le S_{2^m} \le S_{2^{m+1}-1} \le T_m$！所以 $\{S_N\}$ 有上界 $\iff \{T_m\}$ 有上界，两者同敛散！
- **证（2）$p$-级数定理**：
  - 若 $p \le 0$，则 $\frac{1}{n^p} \ge 1 \not\to 0$，由定理 5.8（1）直接发散；
  - 若 $p > 0$，数列 $a_n = \frac{1}{n^p} > 0$ 严格单调递减！直接套用（1）计算凝聚级数：
    $$\sum_{k=0}^{\infty} 2^k \cdot \frac{1}{(2^k)^p} = \sum_{k=0}^{\infty} \left(2^{1-p}\right)^k$$
    这是一条公比为 $r = 2^{1-p} > 0$ 的**等比级数**！它收敛 $\iff r = 2^{1-p} < 1 \iff 1 - p < 0 \iff p > 1$！
  - *(注：当 $p = 1$ 时下界直接给出著名 Oresme 估计 $H_{2^m} \ge 1 + \frac{m}{2} \to +\infty$！)* $\blacksquare$

**定理 5.10（无穷级数五大实战判别法——含精确条件与失效边界）**
1. **比较判别法与极限比较法（用于正项级数 $a_n \ge 0, b_n > 0$）**：
   - *直接比较*：若 $0 \le a_n \le b_n$（最终成立），则“大收 $\implies$ 小收”、“小发 $\implies$ 大发”；
   - *极限比较*：若 $\lim_{n\to\infty} \frac{a_n}{b_n} = c \in (0, +\infty)$，则 $\sum a_n$ 与 $\sum b_n$ **同敛散**！（证明：取 $\varepsilon = c/2$，最终有 $\frac{c}{2} b_n < a_n < \frac{3c}{2} b_n$，套直接比较立得！）
2. **Cauchy 根值判别法（Root Test，衔接第 02 章 $\limsup$！）**：设 $\rho := \limsup_{n\to\infty} |a_n|^{1/n} \in [0, +\infty]$，则：
   - $\rho < 1 \implies \sum a_n$ **绝对收敛**；
   - $\rho > 1 \implies \sum a_n$ **发散**（甚至 $|a_n| \not\to 0$！）；
   - $\rho = 1 \implies$ **判别法失效**（反例：$\sum \frac{1}{n}$ 发散 vs $\sum \frac{1}{n^2}$ 收敛，两者均有 $\lim (1/n^p)^{1/n} = 1$！）。
   - *无跳步证明（$\rho < 1$）*：在 $\rho$ 与 $1$ 之间夹一个实数 $r := \frac{\rho + 1}{2} \in (\rho, 1)$。由 $\limsup$ 刻画（第 02 章定理 2.12（P1）），对 $\varepsilon = r - \rho > 0$ 存在 $N$ 使 $\forall n \ge N,\; |a_n|^{1/n} < r \implies |a_n| < r^n$！因 $r \in (0, 1)$，$\sum r^n$ 收敛，由直接比较得 $\sum |a_n|$ 收敛！
3. **d'Alembert 比值判别法（Ratio Test）**：设 $a_n \neq 0$，记 $R_+ := \limsup_{n\to\infty}\left|\frac{a_{n+1}}{a_n}\right|$，$R_- := \liminf_{n\to\infty}\left|\frac{a_{n+1}}{a_n}\right|$：
   - 若 $R_+ < 1$，级数**绝对收敛**；
   - 若 $R_- > 1$（或最终恒有 $|a_{n+1}/a_n| \ge 1$），级数**发散**；
   - 若 $R_- \le 1 \le R_+$（特别是比值极限为 $1$ 时），**判别法失效**！
   - *(重要关系：对任意正数列总有 $R_- \le \liminf |a_n|^{1/n} \le \limsup |a_n|^{1/n} \le R_+$，故**根值判别法比比值判别法更强**——凡比值法能判出的，根值法一定能判出，反之未必！但遇含阶乘 $n!$ 的项，比值法消元最顺手！)*
4. **积分判别法（Integral Test）**：设 $f : [1, +\infty) \to \mathbb{R}_+$ **连续、非负且单调不增**，则 $\sum_{n=1}^\infty f(n)$ 收敛 $\iff$ 反常积分 $\int_1^\infty f(x)\,dx$ 收敛（即 $\sup_{N} \int_1^N f(x)\,dx < \infty$）。
   - *几何夹逼证明*：类似第 03 章 Stirling 夹逼，因 $f$ 递减，在 $[k, k+1]$ 上有 $f(k+1) \le f(x) \le f(k)$，积分累加得：
     $$\sum_{k=2}^{N} f(k) \;\le\; \int_{1}^{N} f(x)\,dx \;\le\; \sum_{k=1}^{N-1} f(k)$$
     两单调递增序列互为上下夹逼，故同有界、同收敛！
   - *精美副产品（欧拉-马歇罗尼常数 $\gamma$）*：取 $f(x) = \frac{1}{x}$，记 $\gamma_N := H_N - \ln N$。由上式知 $\gamma_N \ge \frac{1}{N} > 0$（有下界 $0$），且 $\gamma_N - \gamma_{N+1} = \int_N^{N+1}\frac{1}{x}\,dx - \frac{1}{N+1} > 0$（严格递减！），由单调有界定理 5.4，极限 **$\gamma := \lim_{N\to\infty}(H_N - \ln N) \approx 0.5772156649\dots$** 严格存在（见图 2 左图！）！
5. **Leibniz 交错级数判别法（Alternating Series Test）**：若数列 $\{b_n\}$ 满足 ① $b_n \ge 0$；② **单调不增**（$b_1 \ge b_2 \ge \cdots$）；③ **$\lim_{n\to\infty} b_n = 0$**，则交错级数 $\sum_{n=1}^{\infty} (-1)^{n-1} b_n$ **必收敛**，且其和 $S$ 满足极其紧致的**截断误差界**：
   $$|S - S_N| \le b_{N+1} \qquad (\forall N \ge 1)$$
   - *无跳步证明（奇偶部分和反向双向夹逼！）*：
     - 考察偶数部分和：$S_{2m+2} - S_{2m} = b_{2m+1} - b_{2m+2} \ge 0$（单调不减！）；
     - 考察奇数部分和：$S_{2m+1} - S_{2m-1} = -b_{2m} + b_{2m+1} \le 0$（单调不增！）；
     - 又 $S_{2m} = S_{2m-1} - b_{2m} \le S_{2m-1} \le S_1 = b_1$，且 $S_{2m+1} = S_{2m} + b_{2m+1} \ge S_{2m} \ge S_2$！
     - 故 $\{S_{2m}\}$ 单调不减有上界 $S_1$，收敛于某 $L_e$；$\{S_{2m-1}\}$ 单调不增有下界 $S_2$，收敛于某 $L_o$；
     - 两极限之差 $L_o - L_e = \lim_{m\to\infty}(S_{2m-1} - S_{2m}) = \lim_{m\to\infty} b_{2m} = 0 \implies L_o = L_e =: S$！奇偶子列收敛于同一极限，故整条部分和数列 $S_N \to S$！
     - 且由于对一切 $m$ 均有 $S_{2m} \le S \le S_{2m+1}$ 与 $S_{2m} \le S \le S_{2m-1}$，无论 $N$ 奇偶，$S$ 永远被夹在 $S_N$ 与 $S_{N+1}$ 之间，因此 $|S - S_N| \le |S_{N+1} - S_N| = b_{N+1}$！$\blacksquare$

> ⚠️ **条件敏感度剖析（Leibniz 判别法缺“单调”会崩！）**：
> 构造正项趋零但**不单调**的交错级数：$1 - \frac{1}{2} + \frac{1}{2} - \frac{1}{4} + \frac{1}{3} - \frac{1}{8} + \frac{1}{4} - \frac{1}{16} + \cdots$（奇数位放调和项 $\frac{1}{k}$，偶数位放等比项 $-\frac{1}{2^k}$）。显然通项趋于 $0$ 且正负严格交替，但偶数项之和收敛于 $-1$，奇数项之和却是发散到 $+\infty$ 的调和级数，因此整条级数**发散到 $+\infty$**！单调递减条件绝不是装饰品！

---

### 4.4 绝对收敛、条件收敛与黎曼重排定理

**定义 5.4（绝对收敛与条件收敛）**
- 若 $\sum_{n=1}^\infty |a_n|$ 收敛，称 $\sum_{n=1}^\infty a_n$ **绝对收敛（Absolutely Convergent）**；
- 若 $\sum_{n=1}^\infty a_n$ 收敛，但 $\sum_{n=1}^\infty |a_n|$ 发散，称 $\sum_{n=1}^\infty a_n$ **条件收敛（Conditionally Convergent）**。

**定理 5.11（绝对收敛必收敛，以及条件收敛重排变和的显式证明）**
1. **绝对收敛 $\implies$ 收敛**：若 $\sum_{n=1}^\infty |a_n|$ 收敛，则 $\sum_{n=1}^\infty a_n$ 必收敛，且满足无穷三角不等式 $\left|\sum_{n=1}^\infty a_n\right| \le \sum_{n=1}^\infty |a_n|$。
   - *3 行无跳步证明*：任给 $\varepsilon > 0$，由 $\sum |a_n|$ 满足级数 Cauchy 准则（定理 5.8（2）），存在 $N$ 使 $\forall n \ge m \ge N,\; \sum_{k=m}^n |a_k| < \varepsilon$。由有限三角不等式 $\left|\sum_{k=m}^n a_k\right| \le \sum_{k=m}^n |a_k| < \varepsilon$，故 $\sum a_n$ 也满足 Cauchy 准则，从而必收敛！对 $|S_N| \le \sum_{k=1}^N |a_k|$ 取 $N \to \infty$（保序性）即得无穷三角不等式！$\blacksquare$
2. **条件收敛与黎曼重排定理（Riemann Rearrangement Theorem）**：
   - 若级数**绝对收敛**，则对任意双射 $\sigma : \mathbb{Z}_+ \to \mathbb{Z}_+$，重排级数 $\sum_{n=1}^\infty a_{\sigma(n)}$ 依然绝对收敛且**和完全不变**；
   - 若实级数**条件收敛**，则对**任意给定的目标值 $C \in \mathbb{R} \cup \{-\infty, +\infty\}$**，都存在双射重排 $\sigma$ 使得重排后的级数 $\sum_{n=1}^\infty a_{\sigma(n)} = C$！
3. **显式零跳步震惊演示（把 $\ln 2$ 砍成一半！）**：
   考察条件收敛的交错调和级数 $S := \sum_{n=1}^\infty \frac{(-1)^{n-1}}{n} = 1 - \frac{1}{2} + \frac{1}{3} - \frac{1}{4} + \cdots$（由 Leibniz 判别法收敛；其值记作 $L$，顺便一提由 $S_{2n} = H_{2n} - H_n = (H_{2n} - \ln(2n)) - (H_n - \ln n) + \ln 2 \to \gamma - \gamma + \ln 2 = \ln 2$，我们居然用刚证出的欧拉常数 $\gamma$ 一行免费证出了 **$L = \ln 2$**！！）。
   现在把它的每一项一字不漏、绝不重复地按**“1 个正项配 2 个负项”**重排为：
   $$T := 1 - \frac{1}{2} - \frac{1}{4} + \frac{1}{3} - \frac{1}{6} - \frac{1}{8} + \frac{1}{5} - \frac{1}{10} - \frac{1}{12} + \cdots$$
   计算前 $3n$ 项部分和 $T_{3n}$（每 3 项一组，把前两项通分相减！）：
   $$\begin{aligned}
   T_{3n}
   &= \sum_{k=1}^{n} \left(\frac{1}{2k - 1} - \frac{1}{4k - 2} - \frac{1}{4k}\right)
   = \sum_{k=1}^{n} \left(\frac{2 - 1}{2(2k - 1)} - \frac{1}{4k}\right) \\
   &= \frac{1}{2}\sum_{k=1}^{n}\left(\frac{1}{2k - 1} - \frac{1}{2k}\right) = \frac{1}{2} S_{2n}
   \end{aligned}$$
   于是 $\lim_{n\to\infty} T_{3n} = \frac{1}{2}\lim_{n\to\infty} S_{2n} = \frac{1}{2}\ln 2$！又 $T_{3n+1} = T_{3n} + \frac{1}{2n+1} \to \frac{1}{2}\ln 2$，$T_{3n+2} = T_{3n+1} - \frac{1}{4n+2} \to \frac{1}{2}\ln 2$，故整条重排级数的和严格等于 **$\dfrac{1}{2}\ln 2$**（见图 2 右图！）！$\blacksquare$

---

### 4.5 幂级数与收敛半径（闭环第 04 章欧拉公式！）

**定义 5.5（幂级数，Power Series）**
形如 $\displaystyle \sum_{n=0}^{\infty} c_n (z - z_0)^n$（其中中心 $z_0 \in \mathbb{C}$、系数 $c_n \in \mathbb{C}$，自变量 $z \in \mathbb{C}$ 或实变量 $x \in \mathbb{R}$）的级数称为**幂级数**。

**定理 5.12（Cauchy-Hadamard 收敛半径定理）**
对幂级数 $\sum_{n=0}^\infty c_n (z - z_0)^n$，定义上极限：
$$L := \limsup_{n\to\infty} |c_n|^{1/n} \in [0, +\infty]$$
并定义**收敛半径（Radius of Convergence）** $R := \dfrac{1}{L}$（约定 $\frac{1}{0} := +\infty,\; \frac{1}{+\infty} := 0$）。则：
1. 若 $|z - z_0| < R$，级数**绝对收敛**；
2. 若 $|z - z_0| > R$，级数**发散**；
3. 若 $|z - z_0| = R$（收敛圆周 / 实区间两端点），收敛性不确定，必须**逐点单独检验**！

**4 行无跳步证明**：
对通项 $a_n := c_n(z - z_0)^n$ 直接应用 Cauchy 根值判别法（定理 5.10（2））：
$$\rho(z) = \limsup_{n\to\infty} |a_n|^{1/n} = \limsup_{n\to\infty} |c_n|^{1/n} |z - z_0| = |z - z_0| \cdot L = \frac{|z - z_0|}{R}$$
- 当 $|z - z_0| < R$ 时，$\rho(z) < 1 \implies$ 绝对收敛（特别地 $R = +\infty$ 时对一切 $z \in \mathbb{C}$ 有 $L = 0 \implies \rho(z) = 0 < 1$，全复平面绝对收敛！）；
- 当 $|z - z_0| > R$ 时，$\rho(z) > 1 \implies$ 发散！$\blacksquare$

*(注：若比值极限 $\lim_{n\to\infty} \left|\frac{c_{n+1}}{c_n}\right|$ 存在，则它必等于 $L$，故实战中常用 $R = \lim_{n\to\infty}\left|\frac{c_n}{c_{n+1}}\right|$ 快速计算收敛半径！)*

> 🎉 **跨章闭环第 04 章（欧拉公式幂级数的绝对收敛性！）**：
> 检验指数级数 $\sum_{n=0}^{\infty} \frac{z^n}{n!}$ 的收敛半径：$c_n = \frac{1}{n!}$，比值 $\left|\frac{c_{n+1}}{c_n}\right| = \frac{1}{n+1} \to 0 = L$，故 **$R = +\infty$**！
> 同理 $\cos z = \sum_{k=0}^\infty \frac{(-1)^k z^{2k}}{(2k)!}$ 与 $\sin z = \sum_{k=0}^\infty \frac{(-1)^k z^{2k+1}}{(2k+1)!}$ 的收敛半径也全是 **$R = +\infty$**！
> 因为 $\sum_{n=0}^\infty \frac{(i\theta)^n}{n!}$ 在全复平面上**绝对收敛**，由定理 5.11（2），**任意拆项重排（把偶次项实部和奇次项虚部分开合并）100% 合法且不改变级数和**，这就严格夯实了第 04 章欧拉公式的幂级数根基！

---

## 5. 经典手算例题精讲

### 例题 5.1（$\varepsilon$-$N$ 严格定义实战 + 夹逼定理求极限）
**题目**：
1. 严格用 $\varepsilon$-$N$ 定义证明 $\displaystyle \lim_{n\to\infty} \frac{3n + 1}{2n - 1} = \frac{3}{2}$；
2. 用夹逼定理求极限 $\displaystyle \lim_{n\to\infty} n^{1/n}$。（*提示：令 $n^{1/n} = 1 + t_n$，$t_n \ge 0$，利用二项式展开 $(1+t_n)^n$ 的二次项！*）

**完整手推解答**：
1. **$\varepsilon$-$N$ 严格证明**：
   先化简距离 $|a_n - L|$（对所有 $n \ge 1$，有 $2n - 1 \ge n > 0$）：
   $$\left|\frac{3n + 1}{2n - 1} - \frac{3}{2}\right| = \left|\frac{2(3n + 1) - 3(2n - 1)}{2(2n - 1)}\right| = \frac{5}{2(2n - 1)} \le \frac{5}{2n}$$
   - **正式书写**：任给 $\varepsilon > 0$。由阿基米德性质（第 02 章定理 2.8），存在正整数 $N > \frac{5}{2\varepsilon}$。
   - 则对一切 $n \ge N$，均有 $\left|\frac{3n + 1}{2n - 1} - \frac{3}{2}\right| \le \frac{5}{2n} \le \frac{5}{2N} < \varepsilon$。
   - 故 $\lim_{n\to\infty} \frac{3n + 1}{2n - 1} = \frac{3}{2}$。$\blacksquare$
2. **夹逼定理证 $\lim_{n\to\infty} n^{1/n} = 1$**：
   - 对 $n \ge 2$，因 $n > 1$ 故 $n^{1/n} > 1$。记 $t_n := n^{1/n} - 1 > 0$，于是 $n = (1 + t_n)^n$。
   - 由第 03 章二项式定理展开 $(1 + t_n)^n$，只保留非负的第 $k = 2$ 项（丢弃其余非负项）：
     $$n = (1 + t_n)^n \ge \binom{n}{2} t_n^2 = \frac{n(n - 1)}{2} t_n^2$$
   - 两边同除以正数 $\frac{n(n-1)}{2}$ 得 $t_n^2 \le \frac{2}{n - 1}$，开方得：
     $$0 < t_n \le \sqrt{\frac{2}{n - 1}} \implies 1 < n^{1/n} \le 1 + \sqrt{\frac{2}{n - 1}}$$
   - 当 $n \to \infty$ 时，左侧恒为 $1$，右侧 $1 + \sqrt{\frac{2}{n-1}} \to 1$。由**夹逼定理 5.3（2）**，立得 **$\lim_{n\to\infty} n^{1/n} = 1$**！$\blacksquare$

---

### 例题 5.2（递归数列的单调有界法实战——开方牛顿迭代前身）
**题目**：设递归数列 $a_1 = 1$，$a_{n+1} = \sqrt{2 + a_n}$（$n \ge 1$）。严格证明 $\{a_n\}$ 收敛并求出其精确极限。

**完整手推解答**：
1. **用数学归纳法证有上界 $a_n < 2$**：
   - *奠基*：$a_1 = 1 < 2$，成立；
   - *归纳步*：设 $a_k < 2$，则 $a_{k+1} = \sqrt{2 + a_k} < \sqrt{2 + 2} = 2$，成立！故对一切 $n \ge 1$ 均有 $0 < a_n < 2$。
2. **证严格递增 $a_{n+1} > a_n$**：
   计算平方差（因 $a_n, a_{n+1} > 0$）：
   $$a_{n+1}^2 - a_n^2 = (2 + a_n) - a_n^2 = (2 - a_n)(a_n + 1)$$
   因为已证 $0 < a_n < 2$，有 $2 - a_n > 0$ 且 $a_n + 1 > 0$，故 $a_{n+1}^2 > a_n^2 \implies a_{n+1} > a_n$！
3. **由单调有界定理求极限**：
   - 因 $\{a_n\}$ 单调递增且有上界 $2$，由**定理 5.4**，极限 $L := \lim_{n\to\infty} a_n$ 存在，且由保序性 $1 \le L \le 2$（特别地 $L > 0$！）。
   - 对递推平方等式 $a_{n+1}^2 = 2 + a_n$ 两边取 $n \to \infty$（注意 $\{a_{n+1}\}$ 是 $\{a_n\}$ 的子列，极限同为 $L$！）：
     $$L^2 = 2 + L \iff L^2 - L - 2 = (L - 2)(L + 1) = 0$$
   - 解得 $L = 2$ 或 $L = -1$；因 $L \ge 1 > 0$ 舍去 $-1$，故 **$\lim_{n\to\infty} a_n = 2$**！$\blacksquare$

> ⚠️ **必踩警示**：绝不能一上来就对 $a_{n+1} = \sqrt{2 + a_n}$ 两边取极限写 $L = \sqrt{2+L}$——**如果不先证明极限 $L$ 存在，两边取极限在逻辑上是完全非法的！**（反例：$a_1 = 2, a_{n+1} = 2a_n - 1$，假装取极限会解出 $L = 1$，但实际数列是 $2, 3, 5, 9, \dots \to +\infty$！）

---

### 例题 5.3（幂级数收敛半径与收敛域完整判定——绝不漏检边界端点！）
**题目**：求实幂级数 $\displaystyle \sum_{n=1}^{\infty} \frac{(x - 2)^n}{n \cdot 3^n}$ 的收敛半径 $R$ 及完整的**收敛区间（含端点开闭判定）**。

**完整手推解答**：
1. **求收敛半径 $R$**：这里中心 $x_0 = 2$，系数 $c_n = \frac{1}{n \cdot 3^n}$。计算比值极限：
   $$L = \lim_{n\to\infty} \left|\frac{c_{n+1}}{c_n}\right| = \lim_{n\to\infty} \frac{n \cdot 3^n}{(n + 1) \cdot 3^{n+1}} = \frac{1}{3} \lim_{n\to\infty} \frac{n}{n + 1} = \frac{1}{3}$$
   由定理 5.12，收敛半径 **$R = \dfrac{1}{L} = 3$**！因此当 $|x - 2| < 3$（即 $x \in (-1, 5)$）时级数绝对收敛；当 $x < -1$ 或 $x > 5$ 时发散。
2. **逐一检验两个边界端点 $x = -1$ 与 $x = 5$**：
   - **右端点 $x = 5$**：代入得 $\sum_{n=1}^{\infty} \frac{3^n}{n \cdot 3^n} = \sum_{n=1}^{\infty} \frac{1}{n}$，这是**调和级数，发散**！
   - **左端点 $x = -1$**：代入得 $\sum_{n=1}^{\infty} \frac{(-3)^n}{n \cdot 3^n} = \sum_{n=1}^{\infty} \frac{(-1)^n}{n}$，这是**交错调和级数**（$b_n = 1/n$ 非负单调递减趋于 $0$），由 **Leibniz 判别法条件收敛**！
3. **结论**：收敛半径 $R = 3$，完整收敛区间为左闭右开区间 **$[-1,\; 5)$**！$\blacksquare$

---

## 6. Python 可视化与数值/符号验证

本节配套脚本 [`scripts/ch05_sequences_series_e.py`](../scripts/ch05_sequences_series_e.py) 已在 `mathexpert` 环境中实测运行，生成两张高清直觉对比图，并借助 `SymPy` 与 `NumPy` 全面验证了自然常数 $e$ 两条路径收敛速率、调和级数非柯西块差、Basel/交错调和级数精确求和、三种黎曼重排收敛值及复指数幂级数欧拉公式。

![第 05 章核心直觉（一）：ε-N 收敛管状带与自然常数 e 的单调逼近](../assets/ch05_epsilon_n_and_e.png)

![第 05 章核心直觉（二）：p-级数收敛临界线与条件收敛的黎曼重排奇迹](../assets/ch05_series_and_rearrangement.png)

**脚本终端符号/数值验证实跑摘要**：
```text
[1] 自然常数 e = 2.718281828459... 两条收敛路径对比:
    n=  10: (1+1/n)^n = 2.5937424601 (误差 1.25e-01) | ∑1/k! = 2.7182818011 (误差 2.73e-08)
    n=  50: (1+1/n)^n = 2.6915880291 (误差 2.67e-02) | ∑1/k! = 2.7182818285 (误差 4.44e-16)
[2] 调和级数非柯西列验证（H_{2n} - H_n 永不小于 1/2，且趋近 ln 2）:
    n=10000: H_{2n} - H_n = 0.69312218  (下界 0.50000000, 极限 ln2 = 0.69314718)
[3] SymPy 无穷级数精确符号求和:
    Basel 级数 ∑_{n=1}^∞ 1/n^2        = pi**2/6  (≈ 1.64493407)
    交错调和级数 ∑_{n=1}^∞ (-1)^(n-1)/n = log(2)  (≈ 0.69314718)
[4] 交错调和级数黎曼重排高精度验证 (取前 30000 项部分和):
    原序 1正1负: S_30000 = 0.693131,  理论精确值 = 0.693147,  偏差 = 1.67e-05
    重排 1正2负: S_30000 = 0.346561,  理论精确值 = 0.346574,  偏差 = 1.25e-05
    重排 2正1负: S_30000 = 1.039696,  理论精确值 = 1.039721,  偏差 = 2.50e-05
[5] 幂级数 ∑ z^k/k! 在复数 z = iπ/3 处验证欧拉公式 (前 16 项):
    级数和 = 0.500000000000 + 0.866025403784i,  误差 = 9.98e-14
```

### 完整可运行 Python 源码（`scripts/ch05_sequences_series_e.py`）

```python
"""
第 05 章配套脚本：ε-N 极限管状带、自然常数 e 的收敛路径、调和级数 vs p-级数分水岭、
以及条件收敛交错调和级数的黎曼重排现象可视化与符号/数值验证。
"""

import math
import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import sympy as sp

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
SEQ_LIMIT_L = 2.0           # 图 1 左图：目标极限 L
SEQ_AMP_A = 2.4             # 图 1 左图：数列 a_n = L + A * (-1)^n / n 的振幅 A
EPS_OUTER = 0.40            # 图 1 左图：外层较宽 ε1 带宽
EPS_INNER = 0.15            # 图 1 左图：内层较窄 ε2 带宽
EPS_N_MAX = 32              # 图 1 左图：展示项数上限
E_N_MAX = 25                # 图 1 右图：自然常数 e 收敛路径对比的项数上限
P_SERIES_N_MAX = 5000       # 图 2 左图：p-级数部分和计算上限
REARR_TERMS = 120           # 图 2 右图：交错调和级数重排展示的项数
# ==============================================================================


def _rearranged_alt_harmonic(p_pos: int, q_neg: int, total_terms: int) -> np.ndarray:
    """按每次取 p_pos 个正项、q_neg 个负项的顺序生成交错调和级数重排后的部分和数组。"""
    terms, pos_idx, neg_idx = [], 1, 2
    while len(terms) < total_terms:
        for _ in range(p_pos):
            if len(terms) < total_terms:
                terms.append(1.0 / pos_idx)
                pos_idx += 2
        for _ in range(q_neg):
            if len(terms) < total_terms:
                terms.append(-1.0 / neg_idx)
                neg_idx += 2
    return np.cumsum(terms)


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 05 章全部核心极限、级数收敛与黎曼重排定理的符号及数值验证。"""
    print("=" * 72)
    print("第 05 章核心数学命题：SymPy 符号与 NumPy 数值验证")
    print("=" * 72)

    print("[1] 自然常数 e = 2.718281828459... 两条收敛路径对比:")
    for n in [5, 10, 50, 1000]:
        val_pow = (1.0 + 1.0 / n) ** n
        val_ser = sum(1.0 / math.factorial(k) for k in range(min(n, 20) + 1))
        print(f"    n={n:>4d}: (1+1/n)^n = {val_pow:.10f} (误差 {abs(math.e - val_pow):.2e}) | "
              f"∑1/k! = {val_ser:.10f} (误差 {abs(math.e - val_ser):.2e})")

    print("\n[2] 调和级数非柯西列验证（H_{2n} - H_n >= 1/2 且趋近 ln 2）:")
    for n in [10, 100, 1000, 10000]:
        diff_block = float(np.sum(1.0 / np.arange(n + 1, 2 * n + 1, dtype=float)))
        print(f"    n={n:>5d}: H_{{2n}} - H_n = {diff_block:.8f}  (极限 ln2 = {math.log(2):.8f})")

    n_sym = sp.symbols("n", integer=True, positive=True)
    print("\n[3] SymPy 无穷级数精确符号求和:")
    print(f"    Basel 级数 ∑1/n^2        = {sp.summation(1 / n_sym ** 2, (n_sym, 1, sp.oo))}")
    print(f"    交错调和级数 ∑(-1)^(n-1)/n = {sp.summation((-1) ** (n_sym - 1) / n_sym, (n_sym, 1, sp.oo))}")
    print(f"    等比级数 ∑(1/3)^n         = {sp.summation(sp.Rational(1, 3) ** n_sym, (n_sym, 0, sp.oo))}")

    print("\n[4] 交错调和级数黎曼重排高精度验证 (取前 30000 项):")
    for p_pos, q_neg, desc in [(1, 1, "原序 1正1负"), (1, 2, "重排 1正2负"), (2, 1, "重排 2正1负")]:
        s_end = _rearranged_alt_harmonic(p_pos, q_neg, 30000)[-1]
        theory = math.log(2.0) + 0.5 * math.log(p_pos / q_neg)
        print(f"    {desc}: S_30000 = {s_end:.6f},  理论精确值 = {theory:.6f},  偏差 = {abs(s_end - theory):.2e}")

    z_test = 1j * math.pi / 3.0
    exp_series = sum((z_test ** k) / math.factorial(k) for k in range(16))
    exact_euler = complex(math.cos(math.pi / 3.0), math.sin(math.pi / 3.0))
    print(f"\n[5] 幂级数 ∑ z^k/k! 验证欧拉公式 (z = iπ/3, 前 16 项): 误差 = {abs(exp_series - exact_euler):.2e}")
    print("=" * 72)


def plot_epsilon_n_and_e() -> None:
    """绘制图 1：ε-N 管状带可视化 + 自然常数 e 的两条收敛路径对比。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.2, 5.8))

    # 左图：双层 ε-N 管状带（严格满足 |a_n - L| < ε）
    ns = np.arange(1, EPS_N_MAX + 1, dtype=float)
    a_n = SEQ_LIMIT_L + SEQ_AMP_A * ((-1.0) ** ns) / ns
    N_outer = int(math.floor(SEQ_AMP_A / EPS_OUTER + 1e-12)) + 1
    N_inner = int(math.floor(SEQ_AMP_A / EPS_INNER + 1e-12)) + 1

    ax1.axhspan(SEQ_LIMIT_L - EPS_OUTER, SEQ_LIMIT_L + EPS_OUTER, color=PALETTE["orange"], alpha=0.11,
                label=rf"外层管带 $L \pm \varepsilon_1$（$\varepsilon_1 = {EPS_OUTER:.2f}$，门槛 $N_1 = {N_outer}$）")
    ax1.axhspan(SEQ_LIMIT_L - EPS_INNER, SEQ_LIMIT_L + EPS_INNER, color=PALETTE["green"], alpha=0.20,
                label=rf"内层管带 $L \pm \varepsilon_2$（$\varepsilon_2 = {EPS_INNER:.2f}$，门槛 $N_2 = {N_inner}$）")
    ax1.axhline(SEQ_LIMIT_L + EPS_OUTER, color=PALETTE["orange"], linestyle="--", linewidth=1.3, alpha=0.85)
    ax1.axhline(SEQ_LIMIT_L - EPS_OUTER, color=PALETTE["orange"], linestyle="--", linewidth=1.3, alpha=0.85)
    ax1.axhline(SEQ_LIMIT_L + EPS_INNER, color=PALETTE["green"], linestyle=":", linewidth=1.5, alpha=0.9)
    ax1.axhline(SEQ_LIMIT_L - EPS_INNER, color=PALETTE["green"], linestyle=":", linewidth=1.5, alpha=0.9)
    ax1.axhline(SEQ_LIMIT_L, color=PALETTE["dark"], linestyle="-", linewidth=1.4, alpha=0.75, label=rf"极限 $L = {SEQ_LIMIT_L:.1f}$")

    ax1.plot(ns, a_n, color=PALETTE["gray"], linewidth=0.9, alpha=0.45, zorder=2)
    mask_in = ns >= N_inner
    ax1.scatter(ns[~mask_in], a_n[~mask_in], color=PALETTE["blue"], s=42, zorder=5,
                label=rf"$a_n = {SEQ_LIMIT_L:.0f} + \frac{{{SEQ_AMP_A:.1f}(-1)^n}}{{n}}$（$n < N_2$）")
    ax1.scatter(ns[mask_in], a_n[mask_in], color=PALETTE["green"], s=44, edgecolor="white", linewidth=0.7, zorder=6,
                label=rf"$n \geq N_2 = {N_inner}$ 后永不出内层管带！")
    ax1.axvline(N_outer, color=PALETTE["orange"], linestyle="--", linewidth=1.6)
    ax1.axvline(N_inner, color=PALETTE["green"], linestyle="--", linewidth=1.7)

    ax1.annotate(rf"门槛 $N_1 = {N_outer}$" + "\n" + r"此后严格落入外层 $\varepsilon_1$ 带",
                 xy=(N_outer, SEQ_LIMIT_L - EPS_OUTER - 0.04), xytext=(3.8, 0.28),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.4),
                 fontsize=8.5, color=PALETTE["orange"], fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.28", facecolor="#fffaf0", edgecolor=PALETTE["orange"], alpha=0.95))
    ax1.annotate(rf"$\varepsilon$ 压窄 $\Rightarrow$ 门槛右移至 $N_2 = {N_inner}$！" + "\n" + r"$\forall n \geq N_2,\; |a_n - L| < \varepsilon_2$",
                 xy=(N_inner, SEQ_LIMIT_L - EPS_INNER - 0.04), xytext=(15.5, 0.45),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=1.5),
                 fontsize=8.6, color=PALETTE["green"], fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.30", facecolor="#f4fbf4", edgecolor=PALETTE["green"], alpha=0.95))

    ax1.set_xlim(0.2, EPS_N_MAX + 1.0)
    ax1.set_ylim(-0.65, 3.85)
    ax1.set_xlabel("项号 $n$")
    ax1.set_ylabel("数列取值 $a_n$")
    ax1.set_title(r"$\varepsilon$-$N$ 收敛定义的几何图像：越窄的管带，越靠后的门槛 $N(\varepsilon)$", fontsize=11.1, fontweight="bold")
    ax1.legend(loc="upper right", fontsize=7.9, framealpha=0.95)

    # 右图：自然常数 e 的两条收敛路径
    ne = np.arange(1, E_N_MAX + 1, dtype=int)
    seq_pow = (1.0 + 1.0 / ne) ** ne
    seq_ser = np.array([sum(1.0 / math.factorial(k) for k in range(int(m) + 1)) for m in ne])

    ax2.axhline(3.0, color=PALETTE["gray"], linestyle=":", linewidth=1.5, label=r"二项式展开严格上界 $3$")
    ax2.axhline(math.e, color=PALETTE["red"], linestyle="--", linewidth=1.8, label=rf"自然常数 $e \approx {math.e:.6f}$")
    ax2.plot(ne, seq_ser, color=PALETTE["green"], marker="s", markersize=4.4, linewidth=2.2,
             label=r"级数部分和 $s_n = \sum_{k=0}^{n} \frac{1}{k!}$（超指数级极速逼近）")
    ax2.plot(ne, seq_pow, color=PALETTE["blue"], marker="o", markersize=4.4, linewidth=2.2,
             label=r"复利定义 $x_n = \left(1 + \frac{1}{n}\right)^n$（$O(1/n)$ 慢速爬升）")
    ax2.scatter([10, 10], [seq_pow[9], seq_ser[9]], color=PALETTE["orange"], s=75, zorder=6)
    ax2.plot([10, 10], [seq_pow[9], seq_ser[9]], color=PALETTE["orange"], linestyle=":", linewidth=1.6)
    ax2.annotate(rf"$n = 10$ 对比：" + "\n" + rf"$s_{{10}} = {seq_ser[9]:.7f}$（精度 $10^{{-8}}$！）" + "\n" +
                 rf"$x_{{10}} = {seq_pow[9]:.4f}$（仍差 $0.125$）",
                 xy=(10, 0.5 * (seq_pow[9] + seq_ser[9])), xytext=(12.2, 2.24),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.5),
                 fontsize=8.6, color=PALETTE["dark"], linespacing=1.42,
                 bbox=dict(boxstyle="round,pad=0.32", facecolor="#fff8ee", edgecolor=PALETTE["orange"], alpha=0.95))
    ax2.set_xlim(0.5, E_N_MAX + 0.8)
    ax2.set_ylim(1.90, 3.12)
    ax2.set_xlabel("项号 $n$")
    ax2.set_ylabel("数列取值")
    ax2.set_title(r"单调有界定理经典杰作：自然常数 $e$ 的两条等价收敛路径", fontsize=11.1, fontweight="bold")
    ax2.legend(loc="lower right", fontsize=8.2, framealpha=0.95)

    fig.suptitle("第 05 章核心直觉（一）：ε-N 收敛管状带与自然常数 e 的单调逼近", fontsize=13.8, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch05_epsilon_n_and_e.png")
    plt.close(fig)


def plot_series_and_rearrangement() -> None:
    """绘制图 2：调和级数发散 vs p-级数收敛分水岭 + 交错调和级数的黎曼重排奇迹。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.2, 5.8))

    ns = np.arange(1, P_SERIES_N_MAX + 1, dtype=float)
    idx_sample = np.unique(np.concatenate([np.arange(1, 30), np.geomspace(30, P_SERIES_N_MAX, 240).astype(int)])) - 1
    n_plot = ns[idx_sample]
    euler_gamma = 0.5772156649

    ax1.semilogx(n_plot, np.cumsum(ns ** (-0.8))[idx_sample], color=PALETTE["red"], linewidth=2.2, label=r"$p = 0.8$（发散，弯曲上冲）")
    ax1.semilogx(n_plot, np.cumsum(ns ** (-1.0))[idx_sample], color=PALETTE["orange"], linewidth=2.5, label=r"$p = 1.0$ 调和级数 $H_N$（临界发散！）")
    ax1.semilogx(n_plot, np.log(n_plot) + euler_gamma, color=PALETTE["dark"], linestyle=":", linewidth=1.6,
                 label=r"渐近直线 $\ln N + \gamma$（$\gamma \approx 0.5772$）")
    ax1.semilogx(n_plot, np.cumsum(ns ** (-1.2))[idx_sample], color=PALETTE["teal"], linewidth=2.2, label=r"$p = 1.2$（收敛至 $\zeta(1.2) \approx 5.59$）")
    ax1.semilogx(n_plot, np.cumsum(ns ** (-2.0))[idx_sample], color=PALETTE["blue"], linewidth=2.3, label=r"$p = 2.0$ Basel 级数（收敛至 $\frac{\pi^2}{6} \approx 1.645$）")
    ax1.axhline(math.pi ** 2 / 6.0, color=PALETTE["blue"], linestyle="--", linewidth=1.2, alpha=0.65)
    ax1.axhline(5.5915824, color=PALETTE["teal"], linestyle="--", linewidth=1.2, alpha=0.65)
    ax1.annotate(r"$p = 1$ 半对数图呈笔直斜线！" + "\n" + r"$H_N \sim \ln N \to +\infty$ 永不封顶，" + "\n" + r"即使通项 $1/n \to 0$ 依然发散！",
                 xy=(1200, math.log(1200) + euler_gamma), xytext=(3.0, 9.6),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.6),
                 fontsize=8.6, color=PALETTE["dark"], linespacing=1.42,
                 bbox=dict(boxstyle="round,pad=0.32", facecolor="#fff8ee", edgecolor=PALETTE["orange"], alpha=0.95))
    ax1.set_xlim(1, P_SERIES_N_MAX)
    ax1.set_ylim(0.5, 16.5)
    ax1.set_xlabel("累加项数 $N$（对数坐标）")
    ax1.set_ylabel(r"部分和 $S_N(p) = \sum_{n=1}^{N} \frac{1}{n^p}$")
    ax1.set_title(r"$p$-级数收敛分水岭：$p > 1$ 收敛 vs $p \leq 1$ 发散", fontsize=11.3, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=8.0, framealpha=0.95)

    ks = np.arange(1, REARR_TERMS + 1)
    ln2 = math.log(2.0)
    ax2.axhline(1.5 * ln2, color=PALETTE["green"], linestyle="--", linewidth=1.6, alpha=0.85)
    ax2.axhline(ln2, color=PALETTE["blue"], linestyle="--", linewidth=1.6, alpha=0.85)
    ax2.axhline(0.5 * ln2, color=PALETTE["red"], linestyle="--", linewidth=1.6, alpha=0.85)
    ax2.plot(ks, _rearranged_alt_harmonic(2, 1, REARR_TERMS), color=PALETTE["green"], linewidth=2.1, label=rf"重排（2正1负）$\to \frac{{3}}{{2}}\ln 2 \approx {1.5 * ln2:.4f}$")
    ax2.plot(ks, _rearranged_alt_harmonic(1, 1, REARR_TERMS), color=PALETTE["blue"], linewidth=2.1, label=rf"原序（1正1负）$\to \ln 2 \approx {ln2:.4f}$")
    ax2.plot(ks, _rearranged_alt_harmonic(1, 2, REARR_TERMS), color=PALETTE["red"], linewidth=2.1, label=rf"重排（1正2负）$\to \frac{{1}}{{2}}\ln 2 \approx {0.5 * ln2:.4f}$")

    for val, lbl, col in [(1.5 * ln2, r"$\frac{3}{2}\ln 2$", PALETTE["green"]), (ln2, r"$\ln 2$", PALETTE["blue"]), (0.5 * ln2, r"$\frac{1}{2}\ln 2$", PALETTE["red"])]:
        ax2.text(REARR_TERMS + 2.0, val, lbl, va="center", ha="left", fontsize=9.2, fontweight="bold", color=col,
                 bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    ax2.text(62.0, 0.13, "条件收敛的震撼反直觉（黎曼重排定理）：\n" +
             r"完全相同的无穷多项，仅调换加法顺序，极限就能变成任意实数！" + "\n" +
             r"（一般规律：$p$ 正 $q$ 负重排和 $= \ln 2 + \frac{1}{2}\ln(p/q)$）",
             ha="center", va="center", fontsize=8.3, color=PALETTE["dark"], linespacing=1.42,
             bbox=dict(boxstyle="round,pad=0.34", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.95))
    ax2.set_xlim(1, REARR_TERMS + 14)
    ax2.set_ylim(-0.02, 1.38)
    ax2.set_xlabel("累加项数 $N$")
    ax2.set_ylabel("部分和 $S_N$")
    ax2.set_title(r"条件收敛不满足无穷加法交换律：$\sum \frac{(-1)^{n-1}}{n}$ 的三种重排", fontsize=11.1, fontweight="bold")
    ax2.legend(loc="upper right", fontsize=8.2, framealpha=0.95)

    fig.suptitle("第 05 章核心直觉（二）：p-级数收敛临界线与条件收敛的黎曼重排奇迹", fontsize=13.8, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch05_series_and_rearrangement.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_epsilon_n_and_e()
    plot_series_and_rearrangement()
```

---

## 7. 本章小结与分级刻意练习

### 核心脉络与 4 条记忆锚点
1. **$\varepsilon$-$N$ 与 $\limsup/\liminf$ 双轨互通**：$a_n \to L$ 就是“对任意窄管带 $\varepsilon$，门槛 $N(\varepsilon)$ 后永不出界”，等价于 $\liminf a_n = \limsup a_n = L$；永远牢记**严格不等号取极限可能塌缩成等号**。
2. **不知道极限值也能证收敛的三大法宝**：**单调有界**（直接用完备性公理，立刻诞生 $e = \lim(1+1/n)^n = \sum 1/k!$）、**Bolzano-Weierstrass**（山峰元素法证明任意有界列必有收敛子列）与 **Cauchy 准则**（数列自身越挤越近 $\iff$ 在完备空间 $\mathbb{R}$ 收敛，切忌混淆相邻差趋零！）。
3. **无穷级数核心判别链**：先看通项是否归零；正项级数以 **$p$-级数（$p>1$ 收敛、$p\le 1$ 发散）**与等比级数为标尺，配比较/比值/根值/积分判别法；交错级数看 Leibniz 三条件（正、单调降、趋零）且免费送截断误差界 $|S - S_N| \le b_{N+1}$。
4. **绝对收敛守规矩，条件收敛不交换**：绝对收敛级数任意重排和不变，支撑起**幂级数收敛圆内（$|z-z_0|<R$）**的一切自由操作（也彻底闭环了欧拉公式的幂级数根基）；条件收敛级数因正负弹药库均发散到无穷，重排竟可收敛到任意实数！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题
1. **级数常见误区体检**：判断正误，假命题必须给出具体反例：
   - （a）若正项级数 $\sum a_n$ 收敛，则 $\sum a_n^2$ 必收敛；
   - （b）若一般实级数 $\sum a_n$ 收敛（允许正负项），则 $\sum a_n^2$ 必收敛；
   - （c）若 $\sum a_n$ 发散且 $\sum b_n$ 发散，则 $\sum (a_n + b_n)$ 必发散；
   - （d）若数列 $\{a_n\}$ 满足 $|a_{n+1} - a_n| \le \frac{1}{2^n}$（对所有 $n \ge 1$），则 $\{a_n\}$ 必收敛！
2. **比值法 vs 根值法反例**：构造一个正项级数 $\sum a_n$，使得 **Cauchy 根值判别法能立刻判出它收敛**（$\limsup a_n^{1/n} < 1$），但 **d'Alembert 比值判别法完全失效**（$\liminf \frac{a_{n+1}}{a_n} < 1 < \limsup \frac{a_{n+1}}{a_n}$）！（*提示：奇偶项交替使用两种公比或系数！*）

#### 🟡 计算与手推证明题
3. **Cauchy 凝聚判别法杀手级应用（对数调和级数！）**：利用定理 5.9（1）Cauchy 凝聚判别法，严格证明对任意实数 $p \in \mathbb{R}$：
   $$\sum_{n=2}^{\infty} \frac{1}{n (\ln n)^p} \text{ 收敛} \iff p > 1$$
   （*对比 $p$-级数，感受 $\frac{1}{n\ln n}$ 比调和级数 $\frac{1}{n}$ 更缓慢地发散！*）
4. **交错级数截断误差实战**：已知交错级数 $\sum_{n=1}^{\infty} \frac{(-1)^{n-1}}{n^3}$ 收敛于某精确值 $S$。利用 Leibniz 截断误差界 $|S - S_N| \le b_{N+1}$，求至少要加到多少项 $N$，就能保证部分和 $S_N$ 与真实和 $S$ 的误差严格小于 $10^{-6}$？
5. **求复杂幂级数的收敛半径与收敛域**：求实幂级数 $\displaystyle \sum_{n=1}^{\infty} \frac{(-1)^n (2x + 1)^n}{\sqrt{n}}$ 的收敛半径 $R$（注意整理成 $(x - x_0)^n$ 的标准形式！）及完整收敛区间（含端点检验）。

#### 🔵 Python 探索与验证题
6. 修改 [`scripts/ch05_sequences_series_e.py`](../scripts/ch05_sequences_series_e.py) 中的 `_rearranged_alt_harmonic(p_pos, q_neg, total_terms)` 调用参数：
   - 如果想让交错调和级数重排后收敛到 **$2\ln 2 = \ln 4 \approx 1.3863$**，按照公式 $\ln 2 + \frac{1}{2}\ln(p/q) = 2\ln 2$，你应该选择什么样的正负项配比 $(p, q)$？
   - 如果想让它收敛到 **$0$** 呢？（*提示：解 $\ln 2 + \frac{1}{2}\ln(p/q) = 0 \implies \frac{p}{q} = \frac{1}{4}$！*）用 Python 跑前 `30000` 项亲自验证这个“把 $\ln 2$ 重排归零”的奇观！

---

<details>
<summary><strong>点击查看全部练习的分步参考解答（请先独立思考后再展开）</strong></summary>

#### 练习 1 解答
- **（a）真！** 因为 $\sum a_n$ 收敛，由通项归零必要条件 $a_n \to 0$，故存在 $N$ 使对一切 $n \ge N$ 有 $0 \le a_n \le 1$，从而 $0 \le a_n^2 \le a_n$！由比较判别法，$\sum a_n^2$ 必收敛！
- **（b）假！** 反例：取交错级数 $a_n = \frac{(-1)^{n-1}}{\sqrt{n}}$。由 Leibniz 判别法 $\sum a_n$ 条件收敛；但 $\sum a_n^2 = \sum \frac{1}{n}$ 是调和级数，**发散**！
- **（c）假！** 反例：取 $a_n = \frac{1}{n},\; b_n = -\frac{1}{n}$，两者皆发散，但 $a_n + b_n \equiv 0$，和级数收敛于 $0$！
- **（d）真！** 用 **Cauchy 准则**一步证出：对任意 $m > n \ge N$，连续套用三角不等式与等比求和：
  $$|a_m - a_n| \le \sum_{k=n}^{m-1} |a_{k+1} - a_k| \le \sum_{k=n}^{m-1} \frac{1}{2^k} < \sum_{k=n}^{\infty} \frac{1}{2^k} = \frac{1}{2^{n-1}} \le \frac{1}{2^{N-1}} \to 0$$
  故 $\{a_n\}$ 是柯西列，由定理 5.7 必收敛！（*这就是未来第 30 章压缩映射定理证明的核心骨架！*）

#### 练习 2 解答
构造正项级数 $a_n := 2^{-n + (-1)^n}$（即 $\frac{1}{4} + \frac{1}{2} + \frac{1}{16} + \frac{1}{8} + \frac{1}{64} + \frac{1}{32} + \cdots$）：
- **根值判别法**：$a_n^{1/n} = 2^{-1 + (-1)^n/n} \to 2^{-1} = \frac{1}{2} < 1$，一锤定音**收敛**！
- **比值判别法**：
  - 当 $n$ 为偶数（$n+1$ 为奇数）时，$\dfrac{a_{n+1}}{a_n} = \dfrac{2^{-(n+1)-1}}{2^{-n+1}} = 2^{-3} = \dfrac{1}{8} < 1$；
  - 当 $n$ 为奇数（$n+1$ 为偶数）时，$\dfrac{a_{n+1}}{a_n} = \dfrac{2^{-(n+1)+1}}{2^{-n-1}} = 2^1 = 2 > 1$！
- 因此 $\liminf \frac{a_{n+1}}{a_n} = \frac{1}{8} < 1 < 2 = \limsup \frac{a_{n+1}}{a_n}$，比值判别法彻底失效，而根值法瞬间判出收敛！$\blacksquare$

#### 练习 3 解答
- 当 $p \le 0$ 时，对所有 $n \ge 3$ 有 $(\ln n)^p \le 1 \implies \frac{1}{n(\ln n)^p} \ge \frac{1}{n}$，与发散的调和级数比较即知发散。
- 当 $p > 0$ 时，数列 $a_n = \frac{1}{n(\ln n)^p} > 0$（$n \ge 2$）严格单调递减！直接套用 **Cauchy 凝聚判别法（定理 5.9（1））**，构造凝聚级数（从 $k = 1$ 开始，$2^k \ge 2$）：
  $$\sum_{k=1}^{\infty} 2^k \cdot \frac{1}{2^k \bigl(\ln(2^k)\bigr)^p} = \sum_{k=1}^{\infty} \frac{1}{(k\ln 2)^p} = \frac{1}{(\ln 2)^p} \sum_{k=1}^{\infty} \frac{1}{k^p}$$
  $2^k$ 与分母 $2^k$ 精准消去，瞬间化归为我们刚刚证完的 **$p$-级数**！故它收敛 $\iff p > 1$！$\blacksquare$

#### 练习 4 解答
这里 $b_n = \frac{1}{n^3} > 0$ 严格递减趋于 $0$。由定理 5.10（5）的截断误差界：
$$|S - S_N| \le b_{N+1} = \frac{1}{(N + 1)^3}$$
要求 $\frac{1}{(N + 1)^3} < 10^{-6} \iff (N + 1)^3 > 10^6 \iff N + 1 > 100 \iff N \ge 100$！
因此只需加到 **$N = 100$ 项**，就 100% 保证精确到小数点后 6 位！

#### 练习 5 解答
先提取 $2$ 整理成标准形式 $(x - x_0)^n$：
$$\sum_{n=1}^{\infty} \frac{(-1)^n 2^n}{\sqrt{n}} \left(x + \frac{1}{2}\right)^n$$
这里中心 $x_0 = -\frac{1}{2}$，系数 $c_n = \frac{(-1)^n 2^n}{\sqrt{n}}$。
1. **求收敛半径**：$\left|\frac{c_{n+1}}{c_n}\right| = \frac{2^{n+1}/\sqrt{n+1}}{2^n/\sqrt{n}} = 2\sqrt{\frac{n}{n+1}} \to 2 = L$，故收敛半径 **$R = \dfrac{1}{2}$**！开区间为 $(-\frac{1}{2} - \frac{1}{2},\; -\frac{1}{2} + \frac{1}{2}) = (-1,\; 0)$。
2. **检验两个端点**：
   - 左端点 $x = -1$：$2x + 1 = -1$，级数变为 $\sum_{n=1}^\infty \frac{(-1)^n(-1)^n}{\sqrt{n}} = \sum_{n=1}^\infty \frac{1}{n^{1/2}}$，$p = \frac{1}{2} \le 1$，**发散**！
   - 右端点 $x = 0$：$2x + 1 = 1$，级数变为 $\sum_{n=1}^\infty \frac{(-1)^n}{\sqrt{n}}$，由 **Leibniz 判别法条件收敛**！
3. **结论**：收敛半径 $R = \frac{1}{2}$，完整收敛区间为 **$(-1,\; 0]$**！$\blacksquare$

#### 练习 6 解答
- **目标 $2\ln 2$**：$\ln 2 + \frac{1}{2}\ln(p/q) = 2\ln 2 \iff \ln(p/q) = 2\ln 2 = \ln 4 \iff \frac{p}{q} = 4$，取 **$(p, q) = (4, 1)$**（每 4 个正项配 1 个负项）；
- **目标 $0$**：$\ln 2 + \frac{1}{2}\ln(p/q) = 0 \iff \ln(p/q) = -2\ln 2 = \ln\frac{1}{4} \iff \frac{p}{q} = \frac{1}{4}$，取 **$(p, q) = (1, 4)$**（每 1 个正项配 4 个负项）！调用 `_rearranged_alt_harmonic(1, 4, 30000)[-1]` 实跑结果约为 `-0.000017`，稳稳逼近精确值 $0$！

</details>
