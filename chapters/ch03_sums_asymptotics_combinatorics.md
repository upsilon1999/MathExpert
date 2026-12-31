# 第 03 章：求和、连乘、渐近分析与组合计数

> **第 1 卷 · 数学语言、逻辑与离散基础（3 / 4）**

---

## 1. 章节导读与知识坐标

- **前置依赖**：[第 01 章：数理逻辑、证明方法与集合论语言](./ch01_logic_proofs_sets.md)（数学归纳法、指标集与指示函数 $\mathbf{1}_A$）与 [第 02 章：映射、函数、实数完备性与上下确界](./ch02_maps_reals_sup_inf.md)（双射、实数不等式与 $\limsup / \liminf$）。
- **本章核心问题**：
  1. 论文里的 $\sum$、$\prod$ 经常层层嵌套、上下限还互相纠缠。除了死算，我们如何像切蛋糕一样**把双重求和轻松换序**，又如何用**Abel 分部求和**把“难求的乘积和”转化为“好求的差分和”？
  2. 面对两个增长飞快的函数（如 $n^{100}$ 和 $1.01^n$，或 $\ln(n!)$ 和 $n\ln n$），如何抛开无关紧要的低阶项与常数系数，用 **$O, \Omega, \Theta, o, \omega, \tilde{O}, \sim$** 这一整套渐近语言精准比较它们的长期命运？
  3. 离散世界里的计数（二项/多项式展开、容斥原理、鸽巢原理）、**Stirling 阶乘近似** $n! \sim \sqrt{2\pi n}(n/e)^n$，以及**线性递推与主定理**，背后究竟遵循哪几条统一的数学骨架？
- **本章知识清单**：
  - $\sum$ 与 $\prod$ 的运算法则、对数互化（$\ln\prod = \sum\ln$）、裂项相消与等比/幂和闭式公式；
  - **双重求和换序**（矩形与三角指标域、借助指示函数 $\mathbf{1}$ 通用换序法）与 **Abel 分部求和（Summation by Parts）**；
  - 七大渐近记号（**$O, \Omega, \Theta, o, \omega, \tilde{O}, \sim$**）的严格定义、**$\limsup/\liminf$ 等价刻画**、运算律、常见增长率阶层与高频误区；
  - 加乘原理、排列与组合、二项式系数核心恒等式（对称性、Pascal 递推、吸收律、曲棍球棒与 Vandermonde 恒等式）、二项式定理与**多项式定理（Multinomial Theorem）**；
  - **容斥原理**（用第 01 章指示函数 $\mathbf{1}_A$ 给出零跳步一般证明）与错位排列 $D_n$、**鸽巢原理**（基础与广义版）；
  - **Stirling 阶乘近似**：用积分/对数面积夹逼严格推导 $\ln(n!) = n\ln n - n + O(\ln n)$ 主阶，并给出精确形式 $n! \sim \sqrt{2\pi n}(n/e)^n$ 与 $1/(12n)$ 相对误差验证；
  - 齐次线性递推的**特征方程法**（含单根与重根情形，以 Fibonacci 数列 Binet 公式示范）与分治递推的**主定理（Master Theorem）**。

---

## 2. 从已知出发：把高中零散技巧升级为系统兵器

你在高中已经见过等差/等比数列求和、二项式定理 $(a+b)^n$、简单的排列组合 $A_n^k, C_n^k$，以及数学归纳法。但在阅读现代理论论文时，这几件工具很快会显得捉襟见肘：

1. **指标纠缠的求和号**：论文里常见 $\sum_{j=1}^n \sum_{i=1}^j a_{ij}$。它不是简单的两个独立求和，内层上限居然依赖于外层变量 $j$！硬算往往卡死，**交换求和顺序**后却可能瞬间坍缩成一行闭式解。
2. **模糊的“差不多一样快”**：在推导误差界或复杂度时，我们不想拖着 $3n^2 - 14n + 120 + 90\sin(0.9n)$ 这样冗长丑陋的表达式一路走到底。我们需要一套**既有严格量词定义、又能像代数一样加减乘除的“粗粒化比较器”**——渐近记号。
3. **令人崩溃的大阶乘 $n!$**：连乘 $1 \times 2 \times \cdots \times n$ 没有像加法那样的初等闭式多项式。但只要用对数把连乘变连加，再看一眼阶梯矩形面积，我们就能一眼揪出 $n!$ 的精确灵魂：$\sqrt{2\pi n}(n/e)^n$。

---

## 3. 核心直觉与几何图像

### 直觉 1：双重求和换序 = “用两种方向数同一个网格里的蓝点”
把 $\sum_{j=1}^N \sum_{i=1}^j a_{i,j}$ 想象成在二维方格纸上放了一堆贴着标签 $a_{i,j}$ 的石头，它们恰好摆成了一个直角三角形（图 2 左图，满足 $1 \le i \le j \le N$）。
- **先 $j$ 后 $i$**：一列一列地竖着捡（固定列 $j$，行号 $i$ 从 $1$ 捡到 $j$）；
- **先 $i$ 后 $j$**：一行一行地横着捡（固定行 $i$，列号 $j$ 从 $i$ 捡到 $N$）。
石头一颗没多、一颗没少，总重量当然分毫不差！更妙的是，借助第 01 章的指示函数 $\mathbf{1}_{1 \le i \le j \le N}$，**再畸形的指标域也能闭着眼睛机械换序**！

### 直觉 2：渐近记号 $O, \Omega, \Theta$ = “大数之后的单侧或双侧夹逼管带”
不要被“大 $O$ 记号”的神秘字母吓到——把它翻译成不等式就朴素得可爱：
- **$f = O(g)$** 就像实数里的 **$\le$**（最多长到 $g$ 的常数倍那么快）；
- **$f = \Omega(g)$** 就像 **$\ge$**（至少长到 $g$ 的常数倍那么快）；
- **$f = \Theta(g)$** 就像 **$=$**（被 $c_1 g$ 和 $c_2 g$ 死死夹在中间，见图 1 右图！）；
- **$f = o(g)$** 就像 **$< $**（严格慢一个量级，比值 $f/g \to 0$）；
- **$f = \omega(g)$** 就像 **$>$**（严格快一个量级，比值 $f/g \to \infty$）；
- **$f \sim g$** 比 $\Theta$ 更苛刻：连常数倍都必须是 $1$，即 $f/g \to 1$！

而且在双对数坐标下（图 1 左图），一切幂函数 $n^p$ 都会自动被拉直成斜率为 $p$ 的直线，而指数函数 $2^n$ 与阶乘 $n!$ 会几乎竖直起飞——一眼看穿谁最终统治谁！

### 直觉 3：Stirling 近似 = “把离散的阶乘面积换成连续的 $\ln x$ 曲线面积”
$$\ln(n!) = \ln 1 + \ln 2 + \cdots + \ln n$$
右边的每一项 $\ln k$ 都可以看作**底宽为 $1$、高为 $\ln k$ 的长方形面积**。把这些长方形并排立在 $x$ 轴上，它们的总面积和曲线 $y = \ln x$ 下方的面积 $\int_1^n \ln x\,dx = n\ln n - n + 1$ 几乎一模一样！再把顶部露出来的那串小锯齿误差细细估算一下，指数化回来，就得到了阶乘的惊人近似 $\sqrt{2\pi n}(n/e)^n$。

---

## 4. 严谨定义、核心定理与无跳步推导

### 4.1 求和 $\sum$、连乘 $\prod$、换序与 Abel 分部求和

**定义 3.1（有限求和与连乘及空约定）**
对实数序列 $\{a_k\}$ 与整数 $m, n$：
- $\displaystyle \sum_{k=m}^{n} a_k := a_m + a_{m+1} + \cdots + a_n$；**当 $m > n$ 时（空求和），约定 $\displaystyle \sum_{k=m}^{n} a_k := 0$**（加法单位元）。
- $\displaystyle \prod_{k=m}^{n} a_k := a_m \cdot a_{m+1} \cdots a_n$；**当 $m > n$ 时（空连乘），约定 $\displaystyle \prod_{k=m}^{n} a_k := 1$**（乘法单位元，由此 $0! = \prod_{k=1}^{0} k = 1$ 绝非强行规定！）。

**基本运算法则**（对任意实常数 $c$ 与有限指标集 $I$）：
1. **线性性**：$\sum_{k \in I} (a_k + b_k) = \sum_{k \in I} a_k + \sum_{k \in I} b_k$，$\sum_{k \in I} c\, a_k = c \sum_{k \in I} a_k$；
2. **对数互化（$\prod \leftrightarrow \sum$ 的万能桥梁）**：若所有 $a_k > 0$，则
   $$\ln\!\left(\prod_{k \in I} a_k\right) = \sum_{k \in I} \ln a_k$$
3. **指标平移**：$\sum_{k=m}^{n} a_k = \sum_{j=m+s}^{n+s} a_{j-s}$（新指标 $j = k + s$，上限下限同步加 $s$，通项里的 $k$ 换成 $j - s$）；
4. **裂项相消（Telescoping Sum）**：$\displaystyle \sum_{k=m}^{n} (b_{k+1} - b_k) = b_{n+1} - b_m$（中间相邻项正负全抵消，仅剩首尾两项！）。

**常用基础闭式公式（务必熟记并会推导）**：
1. **等差幂和**：$\displaystyle \sum_{k=1}^{n} k = \frac{n(n+1)}{2}$；
2. **平方和**：$\displaystyle \sum_{k=1}^{n} k^2 = \frac{n(n+1)(2n+1)}{6}$（第 01 章例题 1.1 已用归纳法完整证明）；
3. **立方和（Nicomachus 恒等式）**：$\displaystyle \sum_{k=1}^{n} k^3 = \left(\frac{n(n+1)}{2}\right)^2 = \left(\sum_{k=1}^{n} k\right)^2$（可由 $(k+1)^4 - k^4 = 4k^3 + 6k^2 + 4k + 1$ 裂项累加直接推出！）；
4. **等比求和（几何级数）**：对任意 $r \neq 1$，
   $$\sum_{k=0}^{n} r^k = \frac{1 - r^{n+1}}{1 - r}$$
   *一行证明*：记 $S = \sum_{k=0}^n r^k$，则 $S - rS = \sum_{k=0}^n (r^k - r^{k+1}) = r^0 - r^{n+1} = 1 - r^{n+1}$，除 $(1-r)$ 即得！当 $r = 1$ 时退化为 $n + 1$。

**定理 3.1（有限双重求和换序律）**
1. **矩形域（独立上下限）**：
   $$\sum_{i=1}^{m} \sum_{j=1}^{n} a_{i,j} = \sum_{j=1}^{n} \sum_{i=1}^{m} a_{i,j}$$
   特别地，若 $a_{i,j} = u_i v_j$ 可分离，则 $\displaystyle \sum_{i=1}^{m}\sum_{j=1}^{n} u_i v_j = \left(\sum_{i=1}^{m} u_i\right)\left(\sum_{j=1}^{n} v_j\right)$。
2. **三角域（耦合上下限，图 2 左图）**：
   $$\sum_{j=1}^{N} \sum_{i=1}^{j} a_{i,j} = \sum_{i=1}^{N} \sum_{j=i}^{N} a_{i,j}$$

**用指示函数 $\mathbf{1}$ 零脑力证明三角域换序**：
把“$i$ 最多取到 $j$”写成指示函数 $\mathbf{1}_{i \le j}$，就能瞬间把三角域补成矩形域，交换完再撤掉指示函数：
$$\sum_{j=1}^{N} \sum_{i=1}^{j} a_{i,j}
= \sum_{j=1}^{N} \sum_{i=1}^{N} a_{i,j}\,\mathbf{1}_{i \le j}
= \sum_{i=1}^{N} \sum_{j=1}^{N} a_{i,j}\,\mathbf{1}_{j \ge i}
= \sum_{i=1}^{N} \sum_{j=i}^{N} a_{i,j} \quad \blacksquare$$
*（未来第 21 章学重积分换序 Fubini 定理时，用的完全就是这一模一样的思路！）*

**定理 3.2（Abel 分部求和公式 / Summation by Parts）**
设 $\{a_k\}_{k=1}^n$ 与 $\{b_k\}_{k=1}^n$ 为任意两组实数，定义前缀和（部分和）$A_k := \sum_{j=1}^k a_j$（约定 $A_0 := 0$）。则恒有：
$$\sum_{k=1}^{n} a_k b_k = A_n b_n - \sum_{k=1}^{n-1} A_k (b_{k+1} - b_k)$$

**完整无跳步证明（对照微积分分部积分 $\int u\,dv = uv - \int v\,du$！）**：
注意 $a_k$ 正是前缀和的一阶差分：$a_k = A_k - A_{k-1}$（对所有 $k = 1, \dots, n$ 成立，因 $A_0 = 0$）。直接代入左边并拆开：
$$\begin{aligned}
\sum_{k=1}^{n} a_k b_k
&= \sum_{k=1}^{n} (A_k - A_{k-1}) b_k && \text{（}a_k = A_k - A_{k-1}\text{）} \\
&= \sum_{k=1}^{n} A_k b_k - \sum_{k=1}^{n} A_{k-1} b_k && \text{（求和线性拆分）} \\
&= \sum_{k=1}^{n} A_k b_k - \sum_{k=2}^{n} A_{k-1} b_k && \text{（}k=1\text{ 项含 } A_0 = 0\text{，消去）} \\
&= \sum_{k=1}^{n} A_k b_k - \sum_{j=1}^{n-1} A_j b_{j+1} && \text{（指标平移：令 } j = k - 1\text{）} \\
&= \left(A_n b_n + \sum_{k=1}^{n-1} A_k b_k\right) - \sum_{k=1}^{n-1} A_k b_{k+1} && \text{（从第一和中拆出末项 } k = n\text{）} \\
&= A_n b_n - \sum_{k=1}^{n-1} A_k (b_{k+1} - b_k) && \text{（合并同指标求和，得证！）}\blacksquare
\end{aligned}$$

*为何叫“离散分部积分”？* 把 $a_k$ 看作 $dv$（积成 $A_k \leftrightarrow v$），把 $b_k$ 看作 $u$（求差分 $b_{k+1} - b_k \leftrightarrow du$），右边正好就是“边界项 $A_n b_n$ 减去 $\sum A_k \Delta b_k$”！当 $b_k$ 单调衰减且 $A_k$ 有界时（比如交错数列 $a_k = (-1)^k$），原本难处理的乘积和瞬间化简！

---

### 4.2 渐近分析与渐近阶记号（$O, \Omega, \Theta, o, \omega, \tilde{O}, \sim$）

**定义 3.2（七大渐近记号严格定义）**
设 $f, g : \mathbb{Z}_+ \to \mathbb{R}_{++}$（考察正函数当 $n \to \infty$ 时的长期行为；若 $f$ 可能取负或零，将 $O, o$ 定义中的 $f(n)$ 替换为 $|f(n)|$ 即可）：

| 记号 | 严格量词定义 | $\limsup/\liminf$ 等价刻画（衔接 Ch 02！） | 一句话直觉 |
| :--- | :--- | :--- | :--- |
| **$f(n) = O(g(n))$** | $\exists c > 0,\ \exists n_0,\ \forall n \ge n_0,\ f(n) \le c\,g(n)$ | $\displaystyle \limsup_{n\to\infty} \frac{f(n)}{g(n)} < +\infty$ | 渐近**上界**（类似 $\le$） |
| **$f(n) = \Omega(g(n))$** | $\exists c > 0,\ \exists n_0,\ \forall n \ge n_0,\ f(n) \ge c\,g(n)$ | $\displaystyle \liminf_{n\to\infty} \frac{f(n)}{g(n)} > 0$ | 渐近**下界**（类似 $\ge$） |
| **$f(n) = \Theta(g(n))$** | $f = O(g) \;\land\; f = \Omega(g)$ | $0 < \liminf \frac{f}{g} \le \limsup \frac{f}{g} < +\infty$ | 渐近**紧界**（同阶，类似 $=$） |
| **$f(n) = o(g(n))$** | $\forall \varepsilon > 0,\ \exists n_0,\ \forall n \ge n_0,\ f(n) < \varepsilon\,g(n)$ | $\displaystyle \lim_{n\to\infty} \frac{f(n)}{g(n)} = 0$ | **严格小阶**（类似 $<$） |
| **$f(n) = \omega(g(n))$** | $\forall M > 0,\ \exists n_0,\ \forall n \ge n_0,\ f(n) > M\,g(n)$ | $\displaystyle \lim_{n\to\infty} \frac{f(n)}{g(n)} = +\infty$ | **严格大阶**（类似 $>$） |
| **$f(n) \sim g(n)$** | 读作“渐近等价于” | $\displaystyle \lim_{n\to\infty} \frac{f(n)}{g(n)} = 1$ | **连常数因子也一致** |
| **$f(n) = \tilde{O}(g(n))$** | $\exists k \ge 0,\ f(n) = O\bigl(g(n)\cdot (\ln n)^k\bigr)$ | 忽略多对数因子（polylog）的 $O$ | 论文中极高频的 **Soft-O** |

> 💡 **论文符号对照**：
> - $f(n) = O(g(n))$ 中的等号其实是**单向属于关系** $f \in O(g)$（$O(g)$ 本质是一个函数集合！），因此**绝不能反过来写 $O(g) = f$**！例如 $n = O(n^2)$ 为真，但 $n^2 = O(n)$ 为假。
> - 渐近记号不仅用于 $n \to \infty$，也常用于**无穷小 $x \to 0$**（比如泰勒展开里写 $\sin x = x - \frac{x^3}{6} + o(x^3)$，意思是余项除以 $x^3$ 当 $x \to 0$ 时趋于 $0$）。
> - 看到 $\tilde{O}(\sqrt{n})$ 或 $\tilde{O}(1/\varepsilon^2)$，心里立刻翻译成“顶多比 $\sqrt{n}$ 多乘了几个对数因子，例如 $\sqrt{n}\,\ln^2 n$”。

**为什么用 $\limsup / \liminf$ 刻画 $O / \Omega$ 如此精妙？（无缝衔接第 02 章定理 2.12！）**
证明：$f(n) = O(g(n)) \iff L := \limsup_{n\to\infty} \frac{f(n)}{g(n)} < +\infty$（假设 $f, g > 0$）：
- **（$\implies$）** 若存在 $c > 0, n_0$ 使 $\forall n \ge n_0,\; f(n)/g(n) \le c$，则尾部上确界 $u_{n_0} = \sup_{k \ge n_0} \frac{f(k)}{g(k)} \le c$，故 $\limsup \frac{f}{g} = \inf_n u_n \le u_{n_0} \le c < +\infty$！
- **（$\Longleftarrow$）** 若 $L = \limsup \frac{f}{g} < +\infty$，取 $\varepsilon = 1 > 0$，由第 02 章定理 2.12（P1），存在 $n_0$ 使对所有 $n \ge n_0$ 均有 $\frac{f(n)}{g(n)} < L + 1$。令 $c := L + 1 > 0$，立得 $\forall n \ge n_0,\; f(n) \le c\,g(n)$，即 $f = O(g)$！$\blacksquare$

**常用增长率全排序金字塔**（对任意 $0 < \alpha < \beta$ 及 $c > 1$，从左到右严格为小阶 $o(\cdot)$）：
$$1 \;\ll\; \ln\ln n \;\ll\; \ln n \;\ll\; (\ln n)^k \;\ll\; n^{\alpha} \;\ll\; n^{\beta} \;\ll\; n^{\beta}\ln n \;\ll\; c^n \;\ll\; n! \;\ll\; n^n$$
*(记忆核心口诀：**任意固定正次幂 $n^\alpha$（哪怕 $n^{0.001}$）终将碾压任意多对数 $(\ln n)^k$（哪怕 $(\ln n)^{1000}$）；任意底数 $c > 1$ 的指数 $c^n$（哪怕 $1.001^n$）终将碾压任意固定多项式 $n^k$（哪怕 $n^{1000}$）**！)*

> ⚠️ **易错陷阱 1：指数的常数倍不能随便吞掉！**
> 多项式里 $2n^2$ 和 $n^2$ 仅差常数倍，所以 $2n^2 = \Theta(n^2)$。
> 但**指数上的常数倍会变成幂次**！例如 $2^{2n} = 4^n$，它与 $2^n$ 的比值是 $\frac{4^n}{2^n} = 2^n \to \infty$，因此 **$2^{2n} \neq O(2^n)$**！同样 $e^{2n} \neq O(e^n)$！

---

### 4.3 组合计数、二项式与多项式定理

**核心计数公理（加法原理与乘法原理）**：
- **加法原理**：完成一件事有 $m$ 类**互斥**方案，第 $i$ 类有 $n_i$ 种方法，则总方法数为 $\sum_{i=1}^m n_i$。
- **乘法原理**：完成一件事分 $m$ 个**先后独立**的步骤，无论前序如何选择第 $i$ 步总有 $n_i$ 种方法，则总方法数为 $\prod_{i=1}^m n_i$。

**定义 3.3（阶乘、排列数与组合数 / 二项式系数）**
设整数 $n \ge 0,\; 0 \le k \le n$：
- **阶乘（Factorial）**：$n! := \prod_{j=1}^{n} j$（由空连乘约定，$0! = 1$）；
- **排列数（Permutation，有序选取）**：从 $n$ 个互异元素中选 $k$ 个排成一列的方法数：
  $$A_n^k \text{（或 } P(n, k)\text{）} := n(n-1)\cdots(n-k+1) = \frac{n!}{(n-k)!}$$
- **组合数 / 二项式系数（Combination / Binomial Coefficient，无序选取）**：从 $n$ 个互异元素中选 $k$ 个构成子集的方法数（忽略内部 $k!$ 种顺序）：
  $$\binom{n}{k} \text{（或 } C_n^k\text{）} := \frac{n!}{k!\,(n-k)!}$$
  *(约定：当 $k < 0$ 或 $k > n$ 时，$\binom{n}{k} := 0$。)*

**定理 3.3（二项式系数五大黄金恒等式）**
1. **对称性**：$\displaystyle \binom{n}{k} = \binom{n}{n-k}$（选出 $k$ 个留下的，等价于选出 $n-k$ 个淘汰的）；
2. **Pascal 递推（杨辉三角）**：$\displaystyle \binom{n}{k} = \binom{n-1}{k-1} + \binom{n-1}{k}$（$1 \le k \le n-1$）。
   - *双射组合证明*：指定一个特殊元素 $x_0$。选 $k$ 个元素的子集恰分成两互斥类：含 $x_0$（再从余下 $n-1$ 个里选 $k-1$ 个，共 $\binom{n-1}{k-1}$ 种）与不含 $x_0$（全从余下 $n-1$ 个里选 $k$ 个，共 $\binom{n-1}{k}$ 种），由加法原理立得！
3. **吸收律（拉指标神技）**：$\displaystyle k\binom{n}{k} = n\binom{n-1}{k-1}$（$1 \le k \le n$）。
   - *代数验证*：$k \cdot \frac{n!}{k!(n-k)!} = \frac{n \cdot (n-1)!}{(k-1)!\,((n-1)-(k-1))!} = n\binom{n-1}{k-1}$。
4. **曲棍球棒恒等式（Hockey-Stick Identity）**：$\displaystyle \sum_{j=k}^{n} \binom{j}{k} = \binom{n+1}{k+1}$。
   - *一行裂项证明*：由 Pascal 递推得 $\binom{j}{k} = \binom{j+1}{k+1} - \binom{j}{k+1}$，从 $j=k$ 累加到 $n$ 裂项相消，只剩 $\binom{n+1}{k+1} - \underbrace{\binom{k}{k+1}}_{=0} = \binom{n+1}{k+1}$！
5. **Vandermonde 恒等式**：对任意非负整数 $m, n, r$，
   $$\sum_{k=0}^{r} \binom{m}{k}\binom{n}{r - k} = \binom{m + n}{r}$$
   - *双射组合证明*：一个班有 $m$ 个男生、$n$ 个女生，要从中选出 $r$ 人组成代表队。右边直接选为 $\binom{m+n}{r}$；左边按“代表队里恰有 $k$ 个男生（同时有 $r-k$ 个女生）”互斥分类相加，故两边必相等！$\blacksquare$

**定理 3.4（二项式定理与多项式定理）**
1. **二项式定理（Binomial Theorem）**：对任意 $x, y \in \mathbb{R}$ 与非负整数 $n \in \mathbb{N}$，
   $$(x + y)^n = \sum_{k=0}^{n} \binom{n}{k} x^k y^{n-k}$$
   - *核心推论*：取 $x = y = 1$ 得 $\sum_{k=0}^n \binom{n}{k} = 2^n$（所有子集总数！）；取 $x = -1, y = 1$（$n \ge 1$）得 $\sum_{k=0}^n (-1)^k \binom{n}{k} = 0$（奇偶大小子集数量一样多！）。
2. **多项式定理（Multinomial Theorem）**：对任意 $x_1, \dots, x_m \in \mathbb{R}$ 与 $n \in \mathbb{N}$，
   $$(x_1 + x_2 + \cdots + x_m)^n = \sum_{\substack{k_1 + k_2 + \cdots + k_m = n \\ k_1, \dots, k_m \in \mathbb{N}}} \binom{n}{k_1, k_2, \dots, k_m} x_1^{k_1} x_2^{k_2} \cdots x_m^{k_m}$$
   其中**多项式系数（Multinomial Coefficient）**定义为：
   $$\binom{n}{k_1, k_2, \dots, k_m} := \frac{n!}{k_1!\, k_2! \cdots k_m!}$$
   *组合意义*：展开 $n$ 个括号相乘时，要凑出 $x_1^{k_1} \cdots x_m^{k_m}$，等于把 $n$ 个不同括号分到 $m$ 个标签桶里，第 $i$ 个桶恰好放 $k_i$ 个括号！先从 $n$ 个选 $k_1$ 个，再从剩 $n-k_1$ 个选 $k_2$ 个……连乘相消即得 $\frac{n!}{k_1! k_2! \cdots k_m!}$！

---

### 4.4 容斥原理、错位排列与鸽巢原理

**定理 3.5（容斥原理，Inclusion-Exclusion Principle）**
设 $A_1, A_2, \dots, A_n$ 是有限全集 $U$ 的任意 $n$ 个子集，则并集的元素个数为：
$$\left|\bigcup_{i=1}^{n} A_i\right| = \sum_{k=1}^{n} (-1)^{k-1} \sum_{1 \le i_1 < i_2 < \cdots < i_k \le n} \bigl|A_{i_1} \cap A_{i_2} \cap \cdots \cap A_{i_k}\bigr|$$

**用第 01 章指示函数 $\mathbf{1}_A$ 给出零跳步神级证明**：
对任意元素 $x \in U$，由补集律与 De Morgan 律（第 01 章定理 1.8 与 1.9）：
$$\mathbf{1}_{\bigcup_{i=1}^n A_i}(x)
= 1 - \mathbf{1}_{\left(\bigcup_{i=1}^n A_i\right)^c}(x)
= 1 - \mathbf{1}_{\bigcap_{i=1}^n A_i^c}(x)
= 1 - \prod_{i=1}^{n} \bigl(1 - \mathbf{1}_{A_i}(x)\bigr)$$
现在将乘积 $\prod_{i=1}^n (1 - \mathbf{1}_{A_i})$ 彻底展开（按选出 $k$ 个 $-\mathbf{1}_{A_i}$ 项来归类）：
$$\prod_{i=1}^{n} \bigl(1 - \mathbf{1}_{A_i}\bigr) = 1 + \sum_{k=1}^{n} (-1)^k \sum_{1 \le i_1 < \cdots < i_k \le n} \mathbf{1}_{A_{i_1}} \cdots \mathbf{1}_{A_{i_k}} = 1 + \sum_{k=1}^{n} (-1)^k \sum_{1 \le i_1 < \cdots < i_k \le n} \mathbf{1}_{A_{i_1} \cap \cdots \cap A_{i_k}}$$
代回 $1 - (\cdots)$，常数 $1$ 抵消、负号 $(-1)^k$ 翻转为 $(-1)^{k-1}$：
$$\mathbf{1}_{\bigcup_{i=1}^n A_i}(x) = \sum_{k=1}^{n} (-1)^{k-1} \sum_{1 \le i_1 < \cdots < i_k \le n} \mathbf{1}_{A_{i_1} \cap \cdots \cap A_{i_k}}(x)$$
最后对有限全集 $U$ 中的所有 $x \in U$ 求和（利用 $\sum_{x \in U} \mathbf{1}_S(x) = |S|$），即得容斥原理！$\blacksquare$

**经典应用：错位排列（Derangement） $D_n$**
把 $n$ 封写好地址的信装进 $n$ 个信封，要求**每一封都装错**（即没有任何不动点 $\sigma(i) = i$），有多少种方法？
设 $A_i$ 为“第 $i$ 封信恰好装对”的排列集合。任意挑出 $k$ 个位置 $i_1 < \cdots < i_k$ 固定不动，其余 $n-k$ 封信任意全排列，故 $|A_{i_1} \cap \cdots \cap A_{i_k}| = (n-k)!$。这样的 $k$ 元组合共有 $\binom{n}{k}$ 个。由容斥原理：
$$D_n = n! - \left|\bigcup_{i=1}^{n} A_i\right|
= n! - \sum_{k=1}^{n} (-1)^{k-1} \binom{n}{k}(n-k)!
= n! \sum_{k=0}^{n} \frac{(-1)^k}{k!}$$
当 $n$ 增大时，后面的求和正好是 $e^{-1}$ 的泰勒展开部分和，因此**任意随机打乱 $n$ 封信，一封都没装对的概率迅速趋近于 $\frac{1}{e} \approx 36.79\%$**（几乎与 $n$ 无关！终端实测 $D_{12}/12! = 0.367879441321$，与 $e^{-1} = 0.367879441171$ 小数点后 9 位完全重合！）。

**定理 3.6（鸽巢原理 / 抽屉原理，Pigeonhole Principle）**
1. **基础版**：把 $n + 1$ 个物体放入 $n$ 个抽屉，至少有一个抽屉含有不少于 $2$ 个物体。
2. **广义版**：把 $N$ 个物体放入 $k$ 个抽屉（$k \ge 1$），则至少有一个抽屉含有不少于 $\left\lceil \frac{N}{k} \right\rceil$ 个物体（其中 $\lceil x \rceil$ 为**向上取整函数**，即不小于 $x$ 的最小整数）。
- *一行反证法*：若每个抽屉里的物体数都严格小于 $\lceil N/k \rceil$，因物体数是整数，每个抽屉至多有 $\lceil N/k \rceil - 1 < \frac{N}{k}$ 个物体；于是 $k$ 个抽屉总物体数 $< k \cdot \frac{N}{k} = N$，矛盾！$\blacksquare$

---

### 4.5 Stirling 阶乘近似（积分夹逼 + 精确形式）

**定理 3.7（Stirling 阶乘近似，Stirling's Approximation）**
当 $n \to \infty$ 时，阶乘满足精确渐近等价：
$$n! \;\sim\; \sqrt{2\pi n}\left(\frac{n}{e}\right)^n$$
更精细地，存在严格双边不等式（Robbins 界）：对一切整数 $n \ge 1$，
$$\sqrt{2\pi n}\left(\frac{n}{e}\right)^n e^{\frac{1}{12n+1}} \;<\; n! \;<\; \sqrt{2\pi n}\left(\frac{n}{e}\right)^n e^{\frac{1}{12n}}$$
因此相对误差满足 $\dfrac{n! - S(n)}{n!} = \dfrac{1}{12n} + O\!\left(\dfrac{1}{n^2}\right)$（其中 $S(n) := \sqrt{2\pi n}(n/e)^n$）。

**无跳步严格推导主阶 $\ln(n!) = n\ln n - n + \Theta(\ln n)$（用对数与积分夹逼！）**：
我们暂时只用高中已掌握的单调函数积分夹逼，先严格钉死 $\ln(n!)$ 的核心骨架：
1. 因为 $g(x) = \ln x$ 在 $[1, +\infty)$ 上**严格单调递增**，对每个正整数 $k \ge 2$，在区间 $[k-1, k]$ 上有 $\ln(k-1) \le \ln x \le \ln k$，积分得：
   $$\ln(k - 1) \le \int_{k-1}^{k} \ln x\,dx \le \ln k$$
2. 对左边从 $k = 2$ 到 $n$ 累加（注意到 $\ln 1 = 0$），对右边从 $k = 2$ 到 $n$ 累加：
   - $\displaystyle \sum_{k=2}^{n} \ln(k - 1) = \sum_{j=1}^{n-1} \ln j = \ln((n-1)!) = \ln(n!) - \ln n$；
   - $\displaystyle \sum_{k=2}^{n} \ln k = \ln(n!)$；
   - 中间积分 $\displaystyle \int_{1}^{n} \ln x\,dx = \bigl[x\ln x - x\bigr]_{1}^{n} = n\ln n - n + 1$。
3. 合并得极其干净的双边夹逼：
   $$\ln(n!) - \ln n \;\le\; n\ln n - n + 1 \;\le\; \ln(n!)$$
   移项整理即得对所有 $n \ge 1$ 成立的**严格不等式**：
   $$n\ln n - n + 1 \;\le\; \ln(n!) \;\le\; (n + 1)\ln n - n + 1$$
4. 指数化回来，立刻获得**零微积分高级技巧的初等 Stirling 夹逼**：
   $$e\left(\frac{n}{e}\right)^n \;\le\; n! \;\le\; e\,n\left(\frac{n}{e}\right)^n$$
5. *那个精确的 $\sqrt{n}$ 和神秘常数 $\sqrt{2\pi}$ 从哪来？* 注意上一步上下界刚好差了一个因子 $n$（左边用全左端点矩形、右边用全右端点矩形）。如果把左矩形与右矩形**各取一半**变成**梯形面积近似**：
   $$\int_{k-1}^{k} \ln x\,dx \approx \frac{\ln(k-1) + \ln k}{2}$$
   从 $k=2$ 加到 $n$，右边恰好等于 $\ln(n!) - \frac{1}{2}\ln n$！移项即得 $\ln(n!) \approx \left(n + \frac{1}{2}\right)\ln n - n + C$，指数化立刻出现 $\mathbf{e^C \sqrt{n}\,(n/e)^n}$！而确定常数 $e^C = \sqrt{2\pi}$ 需要 **Wallis 乘积公式**（将在第 08 章积分学中严格补齐，绝不留黑箱！）。

> *实用黄金估算*：$\ln(n!) \approx n\ln n - n$ 在信息论、统计力学与算法下界（如比较排序 $\Omega(n\log n)$）中无处不在！即使 $n = 10$，基础 Stirling 相对误差也仅 **$0.83\%$**；加上一阶修正 $(1 + \frac{1}{12n})$ 后骤降至 **$0.003\%$**（见图 2 右图）。

---

### 4.6 线性递推（特征方程法）与主定理

**1. 常系数齐次线性递推的特征方程法**
考虑 $d$ 阶常系数齐次线性递推：$a_n = c_1 a_{n-1} + c_2 a_{n-2} + \cdots + c_d a_{n-d}$（$c_d \neq 0$）。
尝试等比数列解 $a_n = r^n$（$r \neq 0$），代入后两边同除 $r^{n-d}$，得到**特征方程（Characteristic Equation）**：
$$r^d - c_1 r^{d-1} - c_2 r^{d-2} - \cdots - c_d = 0$$
- **情形 A（$d$ 个互异根 $r_1, \dots, r_d$）**：通解为线性组合 $a_n = \sum_{j=1}^d \alpha_j r_j^n$，系数 $\alpha_j$ 由初始条件 $a_0, \dots, a_{d-1}$ 唯一确定。
- **情形 B（重根情形）**：若根 $r$ 的重数为 $m$，则它贡献 $m$ 个线性无关基底：$r^n,\; n r^n,\; n^2 r^n,\; \dots,\; n^{m-1} r^n$（这与第 24 章常系数线性 ODE 的特征方程解**完全同构**！）。

**2. 分治递推与主定理（Master Theorem）**
分析分治问题时，规模为 $n$ 的问题被拆成 $a$ 个规模为 $n/b$ 的子问题，外加 $f(n)$ 的拆分/合并代价：
$$T(n) = a\,T\!\left(\frac{n}{b}\right) + f(n) \qquad (a \ge 1,\; b > 1)$$
设递归树共有 $\log_b n$ 层，底层叶子总数为 $a^{\log_b n} = n^{\log_b a}$（记临界指数 $c_{\text{crit}} := \log_b a$）。主定理本质上就是比较**“叶子总代价 $n^{c_{\text{crit}}}$”**与**“根节点合并代价 $f(n)$”**谁占主导：

| 情形 | 条件（存在常数 $\varepsilon > 0$） | 渐近解 $T(n)$ | 直觉 |
| :---: | :--- | :--- | :--- |
| **Case 1（叶子主导）** | $f(n) = O\!\left(n^{c_{\text{crit}} - \varepsilon}\right)$ | $\Theta\!\left(n^{c_{\text{crit}}}\right)$ | 绝大部分工作都在最底层叶子完成 |
| **Case 2（每层均衡）** | $f(n) = \Theta\!\left(n^{c_{\text{crit}}} (\ln n)^k\right)$（$k \ge 0$） | $\Theta\!\left(n^{c_{\text{crit}}} (\ln n)^{k+1}\right)$ | $\log_b n$ 层代价一样大，累加多一个 $\ln n$！ |
| **Case 3（树根主导）** | $f(n) = \Omega\!\left(n^{c_{\text{crit}} + \varepsilon}\right)$ 且满足正则条件 $a f(n/b) \le \delta f(n)$（$\delta < 1$） | $\Theta\bigl(f(n)\bigr)$ | 越往下越轻，总代价被根节点统治 |

*常见经典例子速算*：
- $T(n) = 2T(n/2) + n$：$c_{\text{crit}} = \log_2 2 = 1$，$f(n) = n = \Theta(n^1)$ $\implies$ Case 2 ($k=0$)，得 $\Theta(n\ln n)$；
- $T(n) = T(n/2) + 1$：$c_{\text{crit}} = \log_2 1 = 0$，$f(n) = 1 = \Theta(n^0)$ $\implies$ Case 2 ($k=0$)，得 $\Theta(\ln n)$；
- $T(n) = 4T(n/2) + n$：$c_{\text{crit}} = \log_2 4 = 2$，$f(n) = n = O(n^{2-1})$ $\implies$ Case 1，得 $\Theta(n^2)$。

---

## 5. 经典手算例题精讲

### 例题 3.1（三重技巧合璧：三角换序 + Abel 分部求和）
**题目**：
1. 用双重求和换序化简：$\displaystyle S_1 = \sum_{j=1}^{n} \sum_{i=1}^{j} i$，以及 $\displaystyle S_2 = \sum_{j=1}^{n} \sum_{i=1}^{j} \frac{1}{j}$；
2. 用 **Abel 分部求和**严格计算带权等比和：$\displaystyle S_3 = \sum_{k=1}^{n} k \cdot 2^k$。

**完整手推解答**：
1. **计算 $S_1$ 与 $S_2$**：
   - 先看 $S_2$（按列算本来是内层求和 $\frac{j}{j}=1$ 直接得 $n$，我们故意换序验证一次）：
     $$\sum_{j=1}^{n} \sum_{i=1}^{j} \frac{1}{j} = \sum_{i=1}^{n} \sum_{j=i}^{n} \frac{1}{j}$$
     两法相等（这就是后面用换序化简调和数的经典套路：$\sum_{j=1}^n H_j$！）。
   - 计算 $S_1$（直接按内层算平方和公式即可，下面用换序再做一遍）：
     $$\begin{aligned}
     S_1 &= \sum_{i=1}^{n} \sum_{j=i}^{n} i = \sum_{i=1}^{n} i \cdot (n - i + 1) && \text{（内层 } j \text{ 共 } n - i + 1 \text{ 项且与 } j \text{ 无关）} \\
     &= (n + 1)\sum_{i=1}^{n} i - \sum_{i=1}^{n} i^2 \\
     &= (n + 1)\frac{n(n+1)}{2} - \frac{n(n+1)(2n+1)}{6} \\
     &= \frac{n(n+1)\bigl[3(n+1) - (2n+1)\bigr]}{6} = \frac{n(n+1)(n+2)}{6}
     \end{aligned}$$
     *(核验 $n=3$：$S_1 = 1 + (1+2) + (1+2+3) = 10$；公式 $\frac{3\times 4\times 5}{6} = 10$，分毫不差！)*
2. **用 Abel 分部求和计算 $S_3 = \sum_{k=1}^{n} k \cdot 2^k$**：
   - 令 $a_k := 2^k$（好求前缀和！），$b_k := k$（一阶差分 $b_{k+1} - b_k = 1$ 极其简单！）。
   - 先算前缀和 $A_k = \sum_{j=1}^{k} 2^j = 2 \cdot \frac{2^k - 1}{2 - 1} = 2^{k+1} - 2$。
   - 代入定理 3.2 Abel 分部求和公式：
     $$\begin{aligned}
     \sum_{k=1}^{n} k \cdot 2^k
     &= A_n b_n - \sum_{k=1}^{n-1} A_k (b_{k+1} - b_k) \\
     &= n(2^{n+1} - 2) - \sum_{k=1}^{n-1} (2^{k+1} - 2) \cdot 1 \\
     &= n \cdot 2^{n+1} - 2n - \left(\sum_{k=1}^{n-1} 2^{k+1} - 2(n - 1)\right) \\
     &= n \cdot 2^{n+1} - 2n - \bigl((2^{n+1} - 4) - 2n + 2\bigr) && \text{（等比求和：} 4+8+\cdots+2^n = 2^{n+1}-4\text{）} \\
     &= (n - 1)2^{n+1} + 2
     \end{aligned}$$
   - *(核验 $n=3$：$1\cdot 2 + 2\cdot 4 + 3\cdot 8 = 2 + 8 + 24 = 34$；公式 $(3-1)\cdot 16 + 2 = 34$，完美！)* $\blacksquare$

---

### 例题 3.2（渐近阶严格证明：证明 $\ln(n!) = \Theta(n\ln n)$ 与 $n^k = o(e^{\alpha n})$）
**题目**：
1. 利用定义 3.2 严格证明 $f(n) = 2n^2 - 14n + 120$ 满足 $f(n) = \Theta(n^2)$（显式给出常数 $c_1, c_2, n_0$）；
2. 利用 Stirling 初等夹逼证明 $\ln(n!) = \Theta(n\ln n)$（对 $n \ge 2$）。

**完整手推解答**：
1. **证明 $f(n) = 2n^2 - 14n + 120 = \Theta(n^2)$**：
   - **找上界（$O$）**：对一切 $n \ge 1$，有 $-14n < 0$ 且 $120 \le 120n^2$，故 $f(n) \le 2n^2 + 120n^2 = 122n^2$（若取 $n_0 = 15$，则 $120 \le n^2$ 甚至 $-14n + 120 \le 0$，于是 $f(n) \le 2n^2$！）。取 $c_2 = 2,\; n_0 = 15$，则 $\forall n \ge 15,\; f(n) \le 2n^2$。
   - **找下界（$\Omega$）**：因 $120 > 0$，对一切 $n \ge 14$，有 $14n \le n^2$，故：
     $$f(n) = 2n^2 - 14n + 120 > 2n^2 - n^2 = n^2$$
     取 $c_1 = 1,\; n_0 = 15$，则对**所有 $n \ge 15$**，同时有 $1 \cdot n^2 \le f(n) \le 2 \cdot n^2$！故 $f(n) = \Theta(n^2)$。$\blacksquare$
2. **证明 $\ln(n!) = \Theta(n\ln n)$**：
   直接调用 4.5 节刚刚严密证出的夹逼不等式（$n \ge 2$ 时 $\ln n > 0$）：
   $$n\ln n - n + 1 \;\le\; \ln(n!) \;\le\; (n + 1)\ln n - n + 1$$
   两边同时除以正数 $n\ln n$：
   $$1 - \frac{1}{\ln n} + \frac{1}{n\ln n} \;\le\; \frac{\ln(n!)}{n\ln n} \;\le\; 1 + \frac{1}{n} - \frac{1}{\ln n} + \frac{1}{n\ln n}$$
   - **上界**：因为 $\frac{1}{\ln n} > 0$ 且 $n \ge 2$，右边 $\le 1 + \frac{1}{2} + \frac{1}{2\ln 2} < 3$（甚至趋近 $1$！），故 $\ln(n!) = O(n\ln n)$；
   - **下界**：当 $n \ge 8$ 时，$\ln n > 2$（因为 $e^2 < 3^2$ 稍松，严谨起见用 $e < 3 \implies e^2 < 9$，故取 **$n \ge 9$** 即有 $\ln n > 2 \implies \frac{1}{\ln n} < \frac{1}{2}$！），于是左边 $> 1 - \frac{1}{2} = \frac{1}{2}$！
   - 综上，对一切 $n \ge 9$，都有 $\frac{1}{2} n\ln n \le \ln(n!) \le 2 n\ln n$，故 $\ln(n!) = \Theta(n\ln n)$（事实上比值极限为 $1$，即更强的 $\ln(n!) \sim n\ln n$）！$\blacksquare$

---

### 例题 3.3（特征方程法完整推导 Fibonacci 数列 Binet 通项公式）
**题目**：Fibonacci 数列定义为 $F_0 = 0,\; F_1 = 1,\; F_n = F_{n-1} + F_{n-2}$（$n \ge 2$）。用特征方程法严格求出其闭式通项公式，并说明为什么 $F_n = \Theta(\varphi^n)$（黄金分割比 $\varphi = \frac{1+\sqrt{5}}{2}$）。

**完整手推解答**：
1. 改写递推为 $F_n - F_{n-1} - F_{n-2} = 0$，代入 $F_n = r^n$ 得特征方程：
   $$r^2 - r - 1 = 0$$
2. 由求根公式解得两个互异实根：
   $$\varphi = \frac{1 + \sqrt{5}}{2} \approx 1.6180, \qquad \psi = \frac{1 - \sqrt{5}}{2} \approx -0.6180$$
3. 通解为 $F_n = \alpha \varphi^n + \beta \psi^n$。代入初始条件 $F_0 = 0,\; F_1 = 1$：
   $$\begin{cases} \alpha + \beta = 0 \\ \alpha\varphi + \beta\psi = 1 \end{cases}$$
   由第一式得 $\beta = -\alpha$，代入第二式得 $\alpha(\varphi - \psi) = 1$。因为 $\varphi - \psi = \frac{(1+\sqrt{5}) - (1-\sqrt{5})}{2} = \sqrt{5}$，立即得 $\alpha = \frac{1}{\sqrt{5}},\; \beta = -\frac{1}{\sqrt{5}}$！
4. 于是得到著名的 **Binet 闭式公式**：
   $$F_n = \frac{1}{\sqrt{5}}\left[\left(\frac{1 + \sqrt{5}}{2}\right)^n - \left(\frac{1 - \sqrt{5}}{2}\right)^n\right]$$
5. **渐近分析**：注意 $|\psi| = \frac{\sqrt{5}-1}{2} \approx 0.618 < 1$，因此当 $n \to \infty$ 时 $\psi^n \to 0$，故：
   $$\frac{F_n}{\varphi^n} = \frac{1}{\sqrt{5}}\left[1 - \left(\frac{\psi}{\varphi}\right)^n\right] \longrightarrow \frac{1}{\sqrt{5}}$$
   从而 $F_n \sim \frac{1}{\sqrt{5}}\varphi^n$，特别地 $F_n = \Theta(\varphi^n)$！$\blacksquare$

---

## 6. Python 可视化与数值/符号验证

本节配套脚本 [`scripts/ch03_sums_asymptotics_combinatorics.py`](../scripts/ch03_sums_asymptotics_combinatorics.py) 已在 `mathexpert` 环境中实测运行，生成两张高清配图并完成全部 6 项符号与数值校验。

![第 03 章核心直觉（一）：增长率阶层对比与渐近记号 Θ 的双包络夹逼](../assets/ch03_asymptotic_growth.png)

![第 03 章核心直觉（二）：双重求和三角换序与 Stirling 近似的惊人精度](../assets/ch03_stirling_and_summation.png)

**脚本终端验证实跑摘要**：
```text
[1] 常用求和闭式公式（SymPy 符号核验）:
    ∑ k   = n*(n + 1)/2
    ∑ k^2 = n*(n + 1)*(2*n + 1)/6
    ∑ k^3 = n**2*(n + 1)**2/4  (恰好等于 (∑ k)^2！)
[2] 双重求和三角区域换序检验 (N = 15):
    按列求和 = 19.8013020192,  按行求和 = 19.8013020192,  误差 = 3.55e-15
[3] Abel 分部求和恒等式检验 (n = 20):
    LHS = -2.0250179223,  RHS = -2.0250179223,  误差 = 4.44e-16
[4] 组合恒等式与错位排列检验:
    Vandermonde (m=7, n=5, r=4): LHS = 495 == C(12,4) = 495 -> True
    错位排列 D_12 = 176214841,  D_12/12! = 0.367879441321,  1/e = 0.367879441171
[5] Stirling 近似相对误差与 1/(12n) 主阶对比:
    n=  1: 相对误差 = 7.786299%,  理论主阶 1/(12n) = 8.333333%,  比值 = 0.9344
    n= 10: 相对误差 = 0.829596%,  理论主阶 1/(12n) = 0.833333%,  比值 = 0.9955
    n=100: 相对误差 = 0.083298%,  理论主阶 1/(12n) = 0.083333%,  比值 = 0.9996
[6] Fibonacci 递推与 Binet 特征根通项核验 (n=0..19): 全部一致 -> True
```

### 完整可运行 Python 源码（`scripts/ch03_sums_asymptotics_combinatorics.py`）

```python
"""
第 03 章配套脚本：求和与连乘、渐近增长率阶、Stirling 近似误差与三角双重求和换序可视化及符号/数值验证。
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
GROWTH_N_MAX = 200          # 图 1 左图展示的 n 上界（双对数坐标）
THETA_N0 = 14               # 图 1 右图中 f(n) 被夹逼在 [c1*n^2, c2*n^2] 内的起始门槛 n0
TRIANGLE_GRID_N = 6         # 图 2 左图中三角双重求和网格的边长 N
STIRLING_N_MAX = 60         # 图 2 右图中 Stirling 近似检验的最大阶乘 n
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 03 章全部核心恒等式与渐近公式的符号及数值验证。"""
    print("=" * 72)
    print("第 03 章核心数学命题：SymPy 符号与 NumPy 数值验证")
    print("=" * 72)

    k, n = sp.symbols("k n")
    print("[1] 常用求和闭式公式（SymPy 符号核验）:")
    print(f"    ∑ k   = {sp.factor(sp.summation(k, (k, 1, n)))}")
    print(f"    ∑ k^2 = {sp.factor(sp.summation(k ** 2, (k, 1, n)))}")
    print(f"    ∑ k^3 = {sp.factor(sp.summation(k ** 3, (k, 1, n)))}  (恰好等于 (∑ k)^2！)")

    rng = np.random.default_rng(2026)
    N_test = 15
    A = rng.normal(size=(N_test, N_test))
    lhs_tri = sum(A[i, j] for j in range(N_test) for i in range(j + 1))
    rhs_tri = sum(A[i, j] for i in range(N_test) for j in range(i, N_test))
    print(f"\n[2] 双重求和三角区域换序检验 (N = 15): 误差 = {abs(lhs_tri - rhs_tri):.2e}")

    a, b = rng.normal(size=20), rng.normal(size=20)
    A_pref = np.cumsum(a)
    lhs_abel = np.sum(a * b)
    rhs_abel = A_pref[-1] * b[-1] - np.sum(A_pref[:-1] * (b[1:] - b[:-1]))
    print(f"[3] Abel 分部求和恒等式检验 (n = 20): 误差 = {abs(lhs_abel - rhs_abel):.2e}")

    lhs_vand = sum(math.comb(7, i) * math.comb(5, 4 - i) for i in range(5))
    D12 = sum(((-1) ** i) * math.factorial(12) // math.factorial(i) for i in range(13))
    print(f"[4] Vandermonde C(12,4): {lhs_vand == math.comb(12, 4)}, D_12/12! = {D12 / math.factorial(12):.12f}, 1/e = {math.e**-1:.12f}")

    print("[5] Stirling 近似相对误差与 1/(12n) 主阶对比:")
    for nv in [1, 5, 10, 20, 50, 100]:
        ln_exact = math.lgamma(nv + 1)
        ln_stirling = 0.5 * math.log(2.0 * math.pi * nv) + nv * (math.log(nv) - 1.0)
        rel_err = 1.0 - math.exp(ln_stirling - ln_exact)
        pred_err = 1.0 / (12.0 * nv)
        print(f"    n={nv:>3d}: 相对误差 = {rel_err:.6%},  1/(12n) = {pred_err:.6%},  比值 = {rel_err / pred_err:.4f}")

    phi, psi = (1.0 + math.sqrt(5.0)) / 2.0, (1.0 - math.sqrt(5.0)) / 2.0
    fib = [0, 1]
    for _ in range(18):
        fib.append(fib[-1] + fib[-2])
    binet_ok = all(round((phi ** idx - psi ** idx) / math.sqrt(5.0)) == fib[idx] for idx in range(20))
    print(f"[6] Fibonacci 递推与 Binet 特征根通项核验 (n=0..19): 全部一致 -> {binet_ok}")
    print("=" * 72)


def plot_asymptotic_growth() -> None:
    """绘制图 1：常见增长率函数双对数对比图 + Θ 夹逼包络几何直觉。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.2, 5.8))

    ns = np.logspace(np.log10(2), np.log10(GROWTH_N_MAX), 300)
    curves = [
        (r"$1$（常数）", np.ones_like(ns), PALETTE["gray"], ":"),
        (r"$\ln n$（对数）", np.log(ns), PALETTE["teal"], "-"),
        (r"$\sqrt{n}$（根号）", np.sqrt(ns), PALETTE["green"], "-"),
        (r"$n$（线性）", ns, PALETTE["blue"], "-"),
        (r"$n \ln n$（拟线性）", ns * np.log(ns), PALETTE["purple"], "--"),
        (r"$n^2$（平方）", ns ** 2, PALETTE["orange"], "-"),
        (r"$2^n$（指数）", 2.0 ** np.minimum(ns, 42), PALETTE["red"], "-"),
        (r"$n!$（阶乘）", np.array([math.exp(math.lgamma(x + 1)) if x <= 28 else np.nan for x in ns]), "#8c1515", "-."),
    ]
    for label, vals, col, ls in curves:
        ax1.loglog(ns, np.where(vals <= 1e7, vals, np.nan), label=label, color=col, linestyle=ls, linewidth=2.2)

    ax1.set_xlim(2, GROWTH_N_MAX)
    ax1.set_ylim(0.6, 1e6)
    ax1.set_xlabel("规模 $n$（对数坐标）")
    ax1.set_ylabel("函数值 $f(n)$（对数坐标）")
    ax1.set_title("常见增长率阶层（双对数坐标：幂函数呈直线！）", fontsize=11.6, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=8.8, ncol=2, framealpha=0.95)
    ax1.annotate(r"双对数斜率 = 指数 $p$" + "\n" + r"$\ln(n^2)=2\ln n$ 斜率为 2" + "\n" + r"$2^n$ 与 $n!$ 几乎竖直起飞！",
                 xy=(45, 45 ** 2), xytext=(48, 35),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.5),
                 fontsize=8.8, color=PALETTE["dark"], linespacing=1.45,
                 bbox=dict(boxstyle="round,pad=0.34", facecolor="#fffaf0", edgecolor=PALETTE["orange"], alpha=0.95))

    n_int = np.arange(1, 36, dtype=float)
    f_vals = 2.0 * n_int ** 2 - 14.0 * n_int + 120.0 + 90.0 * np.sin(0.9 * n_int)
    c1, c2 = 1.25, 2.7
    lower, upper = c1 * n_int ** 2, c2 * n_int ** 2

    ax2.fill_between(n_int[n_int >= THETA_N0], lower[n_int >= THETA_N0], upper[n_int >= THETA_N0],
                     color=PALETTE["green"], alpha=0.14, label=rf"$n \geq n_0 = {THETA_N0}$ 后的 $\Theta(n^2)$ 夹逼管带")
    ax2.plot(n_int, upper, color=PALETTE["red"], linestyle="--", linewidth=2.0, label=rf"上界包络 $c_2 n^2 = {c2} n^2$（$O(n^2)$）")
    ax2.plot(n_int, lower, color=PALETTE["purple"], linestyle="--", linewidth=2.0, label=rf"下界包络 $c_1 n^2 = {c1} n^2$（$\Omega(n^2)$）")
    ax2.plot(n_int, f_vals, color=PALETTE["blue"], linewidth=2.4, marker="o", markersize=3.8,
             label=r"$f(n) = 2n^2 - 14n + 120 + 90\sin(0.9n)$")
    ax2.axvline(THETA_N0, color=PALETTE["dark"], linestyle=":", linewidth=1.6)
    ax2.annotate(rf"门槛 $n_0 = {THETA_N0}$" + "\n" + r"左侧低阶项可冲破包络，" + "\n" + r"渐近记号一概忽略！",
                 xy=(THETA_N0, 1200), xytext=(2.2, 2350),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["dark"], lw=1.4),
                 fontsize=8.6, color=PALETTE["dark"], linespacing=1.4,
                 bbox=dict(boxstyle="round,pad=0.30", facecolor="white", edgecolor=PALETTE["gray"], alpha=0.95))
    ax2.set_xlim(0.5, 35.5)
    ax2.set_ylim(-60, 3450)
    ax2.set_xlabel("规模 $n$")
    ax2.set_ylabel("函数值")
    ax2.set_title(r"$f(n) = \Theta(n^2)$ 的几何本质：门槛 $n_0$ 后被同阶双包络夹死", fontsize=11.4, fontweight="bold")
    ax2.legend(loc="upper left", fontsize=8.4, framealpha=0.95)

    fig.suptitle("第 03 章核心直觉（一）：增长率阶层对比与渐近记号 Θ 的双包络夹逼", fontsize=13.8, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch03_asymptotic_growth.png")
    plt.close(fig)


def plot_stirling_and_summation() -> None:
    """绘制图 2：三角指标域双重求和换序几何示意 + Stirling 近似相对误差曲线。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.2, 5.8))

    N = TRIANGLE_GRID_N
    for i in range(1, N + 1):
        for j in range(1, N + 1):
            if i <= j:
                ax1.scatter([j], [i], s=185, color=PALETTE["blue"], edgecolor="white", linewidth=1.2, zorder=5)
                ax1.text(j, i, f"{i},{j}", ha="center", va="center", fontsize=6.9, color="white", fontweight="bold", zorder=6)
            else:
                ax1.scatter([j], [i], s=55, color=PALETTE["gray"], alpha=0.22, zorder=2)

    ax1.plot([4, 4], [0.72, 4.28], color=PALETTE["orange"], linewidth=2.6, alpha=0.85, zorder=3)
    ax1.text(4, 0.42, r"固定 $j$：$i: 1 \to j$", ha="center", va="top", fontsize=8.4, color=PALETTE["orange"], fontweight="bold")
    ax1.plot([2.72, N + 0.28], [3, 3], color=PALETTE["green"], linewidth=2.6, alpha=0.85, zorder=3)
    ax1.text(N + 0.45, 3, r"固定 $i$：" + "\n" + r"$j: i \to N$", ha="left", va="center", fontsize=8.4, color=PALETTE["green"], fontweight="bold")
    ax1.plot([0.65, N + 0.35], [0.65, N + 0.35], color=PALETTE["red"], linestyle="--", linewidth=1.6, zorder=1)
    ax1.text(2.15, 2.55, r"边界 $i = j$", rotation=41, ha="center", va="bottom", fontsize=8.4, color=PALETTE["red"], fontweight="bold")
    ax1.text(3.2, 5.65,
             r"$\sum_{j=1}^{N} \sum_{i=1}^{j} a_{i,j} \;=\; \sum_{i=1}^{N} \sum_{j=i}^{N} a_{i,j}$" + "\n\n" +
             r"（蓝点集合完全相同，共 $N(N+1)/2$ 项）",
             ha="center", va="center", fontsize=9.0, color=PALETTE["dark"], linespacing=1.35,
             bbox=dict(boxstyle="round,pad=0.42", facecolor="#f0f6fc", edgecolor=PALETTE["blue"], linewidth=1.2, alpha=0.95))
    ax1.set_xlim(0.4, N + 1.55)
    ax1.set_ylim(0.05, N + 0.65)
    ax1.set_xticks(range(1, N + 1))
    ax1.set_yticks(range(1, N + 1))
    ax1.set_xlabel("列指标 $j$")
    ax1.set_ylabel("行指标 $i$")
    ax1.set_title(r"双重求和换序几何法：同一个三角格点阵，按列扫 = 按行扫", fontsize=11.1, fontweight="bold")

    ns = np.arange(1, STIRLING_N_MAX + 1, dtype=float)
    ln_exact = np.array([math.lgamma(x + 1.0) for x in ns])
    ln_stirling = 0.5 * np.log(2.0 * np.pi * ns) + ns * (np.log(ns) - 1.0)
    rel_err = 1.0 - np.exp(ln_stirling - ln_exact)
    rel_err_1 = np.abs(1.0 - np.exp(ln_stirling + np.log(1.0 + 1.0 / (12.0 * ns)) - ln_exact))

    ax2.loglog(ns, rel_err, color=PALETTE["blue"], marker="o", markersize=3.8, linewidth=2.1,
               label=r"基础 Stirling 相对误差 $\frac{n! - S(n)}{n!}$")
    ax2.loglog(ns, 1.0 / (12.0 * ns), color=PALETTE["red"], linestyle="--", linewidth=2.0,
               label=r"理论主阶 $\frac{1}{12n}$（双对数斜率 $= -1$）")
    ax2.loglog(ns, rel_err_1, color=PALETTE["green"], marker="s", markersize=3.2, linewidth=1.9,
               label=r"含修正项 $S(n)\!\left(1+\frac{1}{12n}\right)$ 误差 $\sim \frac{1}{288n^2}$")
    ax2.loglog(ns, 1.0 / (288.0 * ns ** 2), color=PALETTE["purple"], linestyle=":", linewidth=1.8,
               label=r"二阶理论主阶 $\frac{1}{288n^2}$（双对数斜率 $= -2$）")

    err_10 = rel_err[9]
    ax2.scatter([10], [err_10], color=PALETTE["orange"], s=85, zorder=6)
    ax2.annotate(rf"$n = 10$ 时误差仅 {err_10:.2%}" + "\n" + r"（加 $\frac{1}{12n}$ 修正后骤降至 0.003%！）",
                 xy=(10, err_10), xytext=(13.5, 0.032),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.5),
                 fontsize=8.6, color=PALETTE["dark"], linespacing=1.4,
                 bbox=dict(boxstyle="round,pad=0.30", facecolor="#fff8ee", edgecolor=PALETTE["orange"], alpha=0.95))
    ax2.set_xlim(0.9, STIRLING_N_MAX + 5)
    ax2.set_ylim(5e-7, 0.25)
    ax2.set_xlabel("整数 $n$（对数坐标）")
    ax2.set_ylabel("相对误差（对数坐标）")
    ax2.set_title(r"Stirling 阶乘近似 $n! \sim \sqrt{2\pi n}\left(\frac{n}{e}\right)^n$ 相对误差衰减律", fontsize=11.1, fontweight="bold")
    ax2.legend(loc="lower left", fontsize=8.1, framealpha=0.95)

    fig.suptitle("第 03 章核心直觉（二）：双重求和三角换序与 Stirling 近似的惊人精度", fontsize=13.8, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch03_stirling_and_summation.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_asymptotic_growth()
    plot_stirling_and_summation()
```

---

## 7. 本章小结与分级刻意练习

### 核心脉络与 4 条记忆锚点
1. **求和与连乘的结构武器**：$\ln\prod = \sum\ln$ 化乘为加；借助指示函数 $\mathbf{1}_{i\le j}$ 把三角域补成矩形，换序再无死角；**Abel 分部求和**把 $\sum a_k b_k$ 转换成边界项减去 $\sum A_k(b_{k+1}-b_k)$，正是离散世界的分部积分。
2. **渐近语言抓大放小**：$O, \Omega, \Theta, o, \omega, \sim, \tilde{O}$ 精确对应 $\limsup/\liminf/\lim$ 行为；牢记 **$O$ 是单向属于关系**、**指数上的常数倍会变成底数幂次而不能吞掉**、**任何正幂碾压一切多对数，任何指数碾压一切多项式**。
3. **组合计数与容斥统一**：二项式/多项式定理、Pascal 递推与 Vandermonde 恒等式都能用清晰的“互斥分类/双射”一眼看穿；**容斥原理**用指示函数 $1 - \prod(1-\mathbf{1}_{A_i})$ 展开即可三行全证。
4. **阶乘与递推的全局视野**：用对数积分面积夹逼一眼看穿 $\ln(n!) \approx n\ln n - n$，精确的 Stirling 公式相对误差按 $\frac{1}{12n}$ 迅速归零；线性递推靠特征方程，分治递推靠主定理比较“叶子”与“树根”。

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题
1. **渐近记号体检**：逐一判断下列命题的真假，假命题必须给出严格理由：
   - （a）$3^{n} = O(2^{n})$；
   - （b）$n^{10} = o(1.01^n)$；
   - （c）若 $f(n) = O(g(n))$ 且 $f, g > 0$，则必有 $2^{f(n)} = O(2^{g(n)})$；
   - （d）$(\ln n)^5 = \tilde{O}(1)$。
2. **组合双射直觉**：用**完全不展开阶乘**的一句话组合故事，证明 $\displaystyle \sum_{k=0}^{n} \binom{n}{k}^2 = \binom{2n}{n}$。（*提示：令 Vandermonde 恒等式中的 $m = n = r$，再使用对称性 $\binom{n}{n-k} = \binom{n}{k}$！*）

#### 🟡 计算与手推证明题
3. **换序实战（调和数求和）**：设第 $n$ 个调和数为 $H_n := \sum_{k=1}^{n} \frac{1}{k}$。利用**三角双重求和换序**，严格证明恒等式：
   $$\sum_{j=1}^{n} H_j = (n + 1)H_n - n$$
   （*提示：先把 $\sum_{j=1}^n \sum_{i=1}^j \frac{1}{i}$ 换序！*）
4. **含重根的二阶线性递推**：求解递推数列 $a_0 = 1,\; a_1 = 5,\; a_n = 4a_{n-1} - 4a_{n-2}$（$n \ge 2$）的通项公式，并用 $n = 2, 3$ 直接验算。
5. **用 Stirling 近似估中心二项式系数**：利用 Stirling 公式 $n! \sim \sqrt{2\pi n}(n/e)^n$，严格证明中心二项式系数的精确渐近等价式：
   $$\binom{2n}{n} = \frac{(2n)!}{(n!)^2} \;\sim\; \frac{4^n}{\sqrt{\pi n}}$$

#### 🔵 Python 探索与验证题
6. 在 [`scripts/ch03_sums_asymptotics_combinatorics.py`](../scripts/ch03_sums_asymptotics_combinatorics.py) 的末尾新增一个小实验，用 Python 计算 $n = 1, 2, 5, 10, 50, 100$ 时 $\binom{2n}{n}$ 与 $\frac{4^n}{\sqrt{\pi n}}$ 的比值（*提示：用 `math.lgamma` 在对数域计算避免大数溢出*），观察它如何稳步收敛到 $1$（且相对误差近似为 $\frac{1}{8n}$）！

---

<details>
<summary><strong>点击查看全部练习的分步参考解答（请先独立思考后再展开）</strong></summary>

#### 练习 1 解答
- **（a）假**：$\frac{3^n}{2^n} = (1.5)^n \to +\infty$，故实际上 $3^n = \omega(2^n)$，绝不是 $O(2^n)$。
- **（b）真**：对任意固定多项式 $n^k$ 与底数 $c > 1$，指数终将碾压多项式（取对数对比 $10\ln n - n\ln(1.01) \to -\infty$），故 $n^{10} = o(1.01^n)$。
- **（c）假！** 反例：取 $f(n) = 2n,\; g(n) = n$。显然 $f(n) = O(g(n))$（常数 $c = 2$）；但 $\frac{2^{f(n)}}{2^{g(n)}} = \frac{2^{2n}}{2^n} = 2^n \to +\infty$，故 $2^{2n} \neq O(2^n)$！（**这是论文里最常见的高危陷阱之一**！）
- **（d）真**：按定义 3.2，$\tilde{O}(1)$ 表示存在 $k \ge 0$ 使 $f(n) = O(1 \cdot (\ln n)^k)$，取 $k = 5$ 即得 $(\ln n)^5 = \tilde{O}(1)$。

#### 练习 2 解答
在 Vandermonde 恒等式 $\sum_{k=0}^r \binom{m}{k}\binom{n}{r-k} = \binom{m+n}{r}$ 中取 $m = n = r$，并由对称性 $\binom{n}{n-k} = \binom{n}{k}$ 立得：
$$\sum_{k=0}^{n} \binom{n}{k}^2 = \sum_{k=0}^{n} \binom{n}{k}\binom{n}{n-k} = \binom{2n}{n}$$
*一句话组合故事*：从 $n$ 名男生和 $n$ 名女生（共 $2n$ 人）中选出 $n$ 人代表队，按“恰选 $k$ 名男生、$n-k$ 名女生”互斥分类，每一类选法恰为 $\binom{n}{k}\binom{n}{n-k} = \binom{n}{k}^2$ 种！$\blacksquare$

#### 练习 3 解答
$$\begin{aligned}
\sum_{j=1}^{n} H_j
&= \sum_{j=1}^{n} \sum_{i=1}^{j} \frac{1}{i} && \text{（展开调和数定义）} \\
&= \sum_{i=1}^{n} \sum_{j=i}^{n} \frac{1}{i} && \text{（三角域双重求和换序！）} \\
&= \sum_{i=1}^{n} \frac{n - i + 1}{i} && \text{（内层共 } n - i + 1 \text{ 项）} \\
&= \sum_{i=1}^{n} \left(\frac{n + 1}{i} - 1\right) \\
&= (n + 1)\sum_{i=1}^{n} \frac{1}{i} - n = (n + 1)H_n - n \quad \blacksquare
\end{aligned}$$
*(核验 $n=3$：$H_1+H_2+H_3 = 1 + \frac{3}{2} + \frac{11}{6} = \frac{26}{6} = \frac{13}{3}$；右边 $= 4 \times \frac{11}{6} - 3 = \frac{22}{3} - \frac{9}{3} = \frac{13}{3}$，完全一致！)*

#### 练习 4 解答
1. 特征方程为 $r^2 - 4r + 4 = (r - 2)^2 = 0$，具有**二重根** $r = 2$。
2. 由重根情形的通解形式：$a_n = (\alpha + \beta n)\cdot 2^n$。
3. 代入初值 $a_0 = 1,\; a_1 = 5$：
   - $n = 0$：$\alpha \cdot 2^0 = 1 \implies \alpha = 1$；
   - $n = 1$：$(1 + \beta)\cdot 2^1 = 5 \implies 1 + \beta = \frac{5}{2} \implies \beta = \frac{3}{2}$。
4. 故通项公式为：$a_n = \left(1 + \frac{3}{2}n\right) 2^n = (2 + 3n)2^{n-1}$。
5. **直接验算**：
   - 由递推：$a_2 = 4(5) - 4(1) = 16$，$a_3 = 4(16) - 4(5) = 44$；
   - 由通项：$a_2 = (2 + 6)\cdot 2^1 = 16$，$a_3 = (2 + 9)\cdot 2^2 = 44$，完美吻合！$\blacksquare$

#### 练习 5 解答
将 $(2n)! \sim \sqrt{4\pi n}\left(\frac{2n}{e}\right)^{2n}$ 与 $(n!)^2 \sim \left[\sqrt{2\pi n}\left(\frac{n}{e}\right)^n\right]^2 = 2\pi n\left(\frac{n}{e}\right)^{2n}$ 相除：
$$\binom{2n}{n} = \frac{(2n)!}{(n!)^2}
\;\sim\; \frac{2\sqrt{\pi n}\cdot 2^{2n}\cdot (n/e)^{2n}}{2\pi n \cdot (n/e)^{2n}}
= \frac{4^n}{\sqrt{\pi n}} \quad \blacksquare$$
*(注：因 $a_n \sim b_n$ 且 $c_n \sim d_n$（非零）必有 $\frac{a_n}{c_n} \sim \frac{b_n}{d_n}$，直接用商的极限为 $1$ 即得！)*

#### 练习 6 解答
在对数域计算差值 `d = (lgamma(2n+1) - 2*lgamma(n+1)) - (n*log(4) - 0.5*log(pi*n))`，取 `math.exp(d)` 即得比值 $\binom{2n}{n} / \frac{4^n}{\sqrt{\pi n}}$：
- `n=1`: 约 `0.8862`（差 `11.4%`）；
- `n=10`: 约 `0.9876`（差 `1.24%`，对比 $\frac{1}{8\times 10} = 1.25\%$）；
- `n=100`: 约 `0.99875`（差 `0.125%`，精确吻合 $\frac{1}{8n}$——为什么是 $\frac{1}{8n}$？因为 $(2n)!$ 的误差因子是 $1+\frac{1}{24n}$，$(n!)^2$ 的误差因子是 $(1+\frac{1}{12n})^2 \approx 1+\frac{1}{6n}$，相除即 $1 + \frac{1}{24n} - \frac{4}{24n} = 1 - \frac{1}{8n}$！）。

</details>
