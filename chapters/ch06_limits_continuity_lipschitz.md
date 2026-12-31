# 第 06 章：函数极限、连续性与 Lipschitz 连续

> **第 2 卷 · 一元微积分与实分析基础（2 / 5）**

---

## 1. 章节导读与知识坐标

- **前置依赖**：[第 01 章：数理逻辑、证明方法与集合论语言](./ch01_logic_proofs_sets.md)（嵌套量词顺序与否定法则、反证法）、[第 02 章：映射、函数、实数完备性与上下确界](./ch02_maps_reals_sup_inf.md)（映射与原像、实数完备性公理、$\sup/\inf$ 的 $\varepsilon$-刻画、有理数与无理数稠密性、三角不等式）、[第 04 章：复数代数、欧拉公式与三角/双曲函数](./ch04_complex_euler_hyperbolic.md)（三角恒等式）以及 [第 05 章：数列极限、级数收敛与自然常数 $e$](./ch05_sequences_series_e.md)（$\varepsilon$-$N$ 极限、夹逼定理、Bolzano-Weierstrass 定理、Cauchy 收敛准则与 $e^u$ 幂级数）。
- **本章核心问题**：
  1. 在第 05 章，我们用 $\varepsilon$-$N$ 征服了离散指标 $n \to \infty$ 的数列极限；现在要把自变量升级为在实数轴上**连续滑行**的 $x \to x_0$。为什么函数极限的 $\varepsilon$-$\delta$ 定义非要苛刻地写上“$0 < |x - x_0| < \delta$”（硬把中心点 $x_0$ 挖掉）？这个“去心”条件如何将“函数极限”与“函数连续”彻底划清界限？
  2. 科研论文中处处可见这样的定理开头：“**设 $f$ 在闭区间 $[a, b]$ 上连续**”。为什么偏偏是“闭区间”？把方括号改成圆括号 $(a, b)$，或者把区间的上界放开到 $[0, +\infty)$，有界性定理、最值定理（EVT）、介值定理（IVT）与一致连续性究竟会怎样瞬间崩盘？
  3. 为什么前沿分析、微分方程与优化论文极少满足于“设 $f$ 连续”，而是反复要求更强的**一致连续**、**$\alpha$-Hölder 连续**乃至 **$L$-Lipschitz 连续**？这些看似令人头晕的正则性条件之间究竟构成怎样一座严密不可逆的“光滑度阶梯”？
- **本章知识清单**：
  - 聚点与函数极限的 **$\varepsilon$-$\delta$ 严格定义**、否定刻画、单侧极限（$f(x_0^\pm)$）与无穷远/无穷大极限；
  - **Heine 归结定理**（打通第 05 章数列极限与本章函数极限的充要桥梁）、局部有界性、局部保号性、四则运算与函数夹逼定理（含 $\lim_{x\to 0}\frac{\sin x}{x} = 1$ 与 $\lim_{x\to 0}\frac{1-\cos x}{x^2} = \frac{1}{2}$ 的无循环严格证明，以及复合极限失效反例）；
  - 函数连续性的 $\varepsilon$-$\delta$ 与数列等价定义、四则与复合连续性定理、**四大间断点完整分类**及 **Dirichlet 处处不连续函数**与 **Thomae 函数**；
  - **闭区间上连续函数的四大基石定理（全套无跳步证明）**：**有界性定理**、**Weierstrass 最值定理（EVT）**、**Bolzano 零点存在定理与介值定理（IVT）**（附惊艳推论：**一维 Brouwer 不动点定理**）以及 **Heine-Cantor 一致连续定理**，附四缺一反例全剖析；
  - **一致连续性**（量词顺序颠倒的威力、保柯西列定理、$1/x$ 与 $x^2$ 非一致连续的严格证明）；
  - **Lipschitz 连续与 $\alpha$-Hölder 连续**的严格定义、**几何双锥（Double Cone）**本质、$\alpha > 1$ 坍缩为常函数的无导数证明、**五大正则性严格真包含阶梯**（附每一层严格反例：$-\frac{1}{\ln x}$、$\sqrt{x}$、$x^2$）、Lipschitz 代数封闭性与连续模 $\omega_f(\delta)$ 论文记号对照。

---

## 2. 从已知出发：当离散脚步升级为连续滑行，旧直觉的三大盲区

高中阶段，我们对“连续函数”往往只留下一个模糊的手绘印象——“**笔尖不离开纸面一笔画出来的曲线**”，对求极限也习惯“直接把 $x_0$ 代进去算”。一旦进入严谨分析，这三个旧直觉会立刻把人带进沟里：

1. **盲区一：“求 $x \to x_0$ 的极限，就是把 $x_0$ 代进表达式？”**
   考察 $f(x) = \frac{\sin x}{x}$ 或 $g(x) = \frac{x^2 - 1}{x - 1}$。在目标点 $x_0 = 0$ 或 $x_0 = 1$ 处，表达式直接出现 $\frac{0}{0}$ 根本没有定义！即便我们强行补上一个格格不入的值（例如令 $g(1) = 999$），曲线在 $1$ 附近依然稳稳奔向 $2$。可见：**极限只关心“紧挨着 $x_0$ 的周围发生了什么”，而对“$x_0$ 自己这一点的取值”完全盲视！** 只有当周围趋势与中心点取值严丝合缝地吻合（$\lim_{x\to x_0} f(x) = f(x_0)$），才叫**连续**。
2. **盲区二：“只要曲线一笔不断（处处连续），性质一定很好吧？”**
   考察 $f(x) = \frac{1}{x}$ 在开区间 $(0, 1)$ 上：它一笔不断、处处光滑连续！但它既没有上界、也取不到最大值或最小值；更糟的是，靠近 $0^+$ 时你把 $x$ 轻轻挪动百万分之一，$f(x)$ 却能暴涨成千上万！再看 $g(x) = x^2$ 在整条实轴 $\mathbb{R}$ 上同样处处连续，但越往远处曲线越陡，输入微小扰动 $\frac{1}{n}$ 照样能引发大于 $2$ 的输出跳变。**“逐点连续”只管局部不撕裂，根本管不住全局的放大失控！**
3. **盲区三：“好，那我加强到闭区间上一致连续，总该安全了吧？”**
   考察 $h(x) = \sqrt{x}$ 在闭区间 $[0, 1]$ 上：它既闭又连续，因而满足极好的一致连续性。但是走到原点 $x = 0$ 看一眼它的变化率：从 $0$ 跨出微小一步 $h$，输出猛增 $\sqrt{h}$，放大倍率 $\frac{\sqrt{h} - 0}{h} = \frac{1}{\sqrt{h}} \to +\infty$！也就是说，哪怕一致连续，曲线依然可能在某点**斜率竖直爆炸**！想要彻底锁死函数在全域上的最大变化率上限，数学家发明了现代分析最核心的度量——**Lipschitz 连续**。

---

## 3. 核心直觉与几何图像

### 直觉 1：$\varepsilon$-$\delta$ 定义 = “二维矩形锁死挑战赛”与去心盲区
在第 05 章里，$\varepsilon$-$N$ 是一条向右无限延伸的水平管带；到了连续变量 $x \to x_0$，它升级成一个以 $(x_0, L)$ 为中心的**二维锁死矩形** $(x_0 - \delta, x_0 + \delta) \times (L - \varepsilon, L + \varepsilon)$（见图 1 左图）：
- **审稿人出招（$\forall \varepsilon > 0$）**：在目标高度 $L$ 上下画出高度为 $2\varepsilon$ 的水平误差带 $(L - \varepsilon, L + \varepsilon)$；
- **你接招（$\exists \delta > 0$）**：你必须在 $x_0$ 左右挑出一个足够窄的竖直控制窗 $(x_0 - \delta, x_0 + \delta)$，使得除了正中心 $x = x_0$ 这一根竖线不管之外（**去心邻域** $0 < |x - x_0| < \delta$），曲线在窗口内的每一寸都乖乖锁在这个绿框里面——**绝不许从绿框的顶边或底边戳出去**，只能从左右两条边穿进穿出！

### 直觉 2：闭区间 $[a, b]$ 的魔力 = “既封顶封底，又严禁瞬移”
为什么把连续函数关进**闭区间 $[a, b]$**（既**有界**、又包含两端点不留缺口），就立刻免费收获三大奇迹（图 1 右图）？
- 因为**没有缺口且不延伸到无穷**，曲线找不到“藏身之所”去无限冲高（**有界性定理**），也无法把最高点/最低点“藏在区间边缘的空心圆洞里”让你永远贴近却踩不到（**Weierstrass 最值定理 EVT**）；
- 因为**连续且定义域是完整无断缝的区间**，曲线想从横轴下方 $f(a) < 0$ 走到横轴上方 $f(b) > 0$，绝不能“瞬移”跨过 $y = 0$，必定至少在某一处实打实地踩到横轴（**Bolzano 零点定理与介值定理 IVT**）。

### 直觉 3：逐点连续 vs 一致连续 = “因地制宜的弹性尺” vs “全域通用的铁尺”
假设你是质检员，要求无论在什么位置，函数输出误差都不能超过 $\varepsilon = 0.45$（图 2 左图）：
- **逐点连续**允许你**看人下菜碟**：在 $f(x) = 1/x$ 平缓处 $x_1 = 1.45$，输入误差可以放宽到 $\delta_1 \approx 0.57$；到了陡峭处 $x_2 = 0.52$，你赶紧把输入容差捏扁到 $\delta_2 \approx 0.099$；再靠近 $0^+$，你还得继续把 $\delta$ 捏到 $10^{-6}, 10^{-12}\dots$。这没违背逐点连续，因为每个点都确实能配出一个专属的 $\delta(x_0, \varepsilon) > 0$；
- **一致连续**则是一条铁律：**先给 $\varepsilon$，你必须一次性交出一把“全场通用”的固定宽度尺子 $\delta(\varepsilon) > 0$**，不管把这把尺子挪到定义域的哪个角落，只要两点间距小于 $\delta$，高度差就统统小于 $\varepsilon$！对于 $1/x$ 在 $(0, 1)$ 上，由于越靠左所需窗口 $\delta \approx \varepsilon x_0^2 \to 0$，没有任何一把正宽度的铁尺能扛住靠近 $0^+$ 的悬崖，因此它**不是一致连续**！

### 直觉 4：Lipschitz 连续 = “绝不刺穿的几何双锥（Double Cone）”
把两条过原点、斜率分别为 $+L$ 和 $-L$ 的直线画出来，它们把平面切成四个区域：上下两个像沙漏一样的尖顶区域是**“禁止双锥区”**（$|y| > L|x|$），左右两个像蝴蝶结一样的敞口区域是**“允许区”**（$|y| \le L|x|$）（见图 2 右图）。
- **$L$-Lipschitz 连续的几何真相**：把这个双锥的顶点平滑拖动到函数图像上的**任意一点** $(x_0, f(x_0))$，整条函数曲线的其余部分必须 100% 乖乖留在左右蝴蝶结允许区内，**永远不能刺入上下禁止双锥区**！
- 换言之，图像上任意两点连成的割线斜率绝对值全被铁索锁死在 $[-L, L]$ 之内！而 $\frac{1}{2}$-Hölder 函数 $h(x) = \sqrt{x}$ 在原点切线竖直，哪怕你把双锥斜率 $L$ 调到一亿，只要放大原点附近 $(0, 1/L^2)$，曲线照样一头**刺穿禁止双锥**！

---

## 4. 严谨定义、核心定理与无跳步推导

### 4.1 函数极限的 $\varepsilon$-$\delta$ 定义、Heine 归结定理与基本性质

在写函数极限之前，必须先交代一个初学者常忽略、但严谨分析绝不能省的前提：**只有当自变量真能从定义域内部无限靠近 $x_0$ 时，谈论 $\lim_{x\to x_0} f(x)$ 才有意义！**

**定义 6.1（聚点与函数极限的 $\varepsilon$-$\delta$ 严格定义）**
1. **聚点（Accumulation Point / Limit Point）**：设 $D \subseteq \mathbb{R}$，$x_0 \in \mathbb{R}$（注意 $x_0$ **不必属于 $D$**）。如果对任意 $\delta > 0$，去心邻域 $(x_0 - \delta, x_0 + \delta) \setminus \{x_0\}$ 与 $D$ 的交集都**非空**，则称 $x_0$ 是集合 $D$ 的一个**聚点**。
   - *一句话大白话*：在 $x_0$ 身边无论画多小的圆圈，圈里总能捞到 $D$ 中异于 $x_0$ 的点（例如 $0$ 是 $(0, 1)$ 的聚点，尽管 $0 \notin (0, 1)$；而整数集 $\mathbb{Z}$ 没有任何聚点）。
2. **函数极限（Limit of a Function）**：设函数 $f : D \to \mathbb{R}$，$x_0$ 是 $D$ 的聚点，$L \in \mathbb{R}$。如果：
   $$\forall \varepsilon > 0,\quad \exists \delta > 0,\quad \forall x \in D,\quad \bigl(0 < |x - x_0| < \delta \implies |f(x) - L| < \varepsilon\bigr)$$
   则称当 $x$ 趋于 $x_0$ 时 $f(x)$ 的**极限为 $L$**，记作 $\displaystyle \lim_{x \to x_0} f(x) = L$ 或 $f(x) \to L$（$x \to x_0$）。

| 公式片段 | 角色与精确含义 | 为什么绝不能少/绝不能改？ |
| :--- | :--- | :--- |
| $\forall \varepsilon > 0$ | 审稿人任选纵轴误差容忍半径 | 必须对**任意小**的正数都成立，只对某一个 $\varepsilon$ 成立不算收敛 |
| $\exists \delta > 0$ | 你针对该 $\varepsilon$ 构造的横轴控制半径 | $\delta$ **允许依赖 $\varepsilon$ 与 $x_0$**（常写作 $\delta(\varepsilon)$），且必须严格大于 $0$ |
| $x \in D$ | 仅检验定义域内部的合法输入 | 避免在 $f$ 无定义的地方取值 |
| **$0 < |x - x_0| < \delta$** | **去心邻域**：严格排除 $x = x_0$ 本身 | 决定“极限与 $f(x_0)$ 取值（甚至有无定义）彻底无关”！ |
| $|f(x) - L| < \varepsilon$ | 函数值落入目标水平带 $(L - \varepsilon, L + \varepsilon)$ | 锁死纵轴偏差 |

> **为什么要求 $x_0$ 必须是 $D$ 的聚点？**
> 假设 $D = \{0\} \cup [1, 2]$，$x_0 = 0$ 是孤立点而非聚点。一旦取 $\delta = \frac{1}{2}$，满足 $x \in D$ 且 $0 < |x - 0| < \frac{1}{2}$ 的点**一个也没有**！由第 01 章“假前提推出任意结论（空真）”，对**任意实数 $L$**（比如 $L = 0$ 和 $L = 100$）上述蕴含式竟都同时为真，极限唯一性当场崩塌！聚点条件彻底堵死了这个逻辑漏洞。

> **用第 01 章量词法则秒写“$\lim_{x\to x_0} f(x) \neq L$”的否定判据**：
> $$\exists \varepsilon_0 > 0,\quad \forall \delta > 0,\quad \exists x \in D,\quad \bigl(0 < |x - x_0| < \delta \;\land\; |f(x) - L| \ge \varepsilon_0\bigr)$$

**定义 6.2（单侧极限与无穷远/无穷大极限）**
1. **右极限与左极限（One-Sided Limits）**：
   - 若 $x_0$ 是 $D \cap (x_0, +\infty)$ 的聚点，把 $0 < |x - x_0| < \delta$ 替换为 $0 < x - x_0 < \delta$（仅从右侧逼近），得到的极限称为**右极限**，记作 $\displaystyle \lim_{x \to x_0^+} f(x)$ 或 $f(x_0^+)$（论文亦常记作 $\lim_{x \downarrow x_0} f(x)$）；
   - 把条件替换为 $0 < x_0 - x < \delta$（仅从左侧逼近），称为**左极限**，记作 $\displaystyle \lim_{x \to x_0^-} f(x)$ 或 $f(x_0^-)$（亦记作 $\lim_{x \uparrow x_0} f(x)$）。
   - **充要判据**（当 $x_0$ 同时是左右两侧聚点时）：$\displaystyle \lim_{x \to x_0} f(x) = L \iff f(x_0^-) = f(x_0^+) = L$。（*证法*：正向显然；反向分别取左右半径 $\delta_-, \delta_+$，令 $\delta := \min\{\delta_-, \delta_+\} > 0$，则 $0 < |x - x_0| < \delta$ 分左右两支皆落入 $|f(x) - L| < \varepsilon$！）
2. **无穷远极限与无穷大极限**：
   - $\displaystyle \lim_{x \to +\infty} f(x) = L \iff \forall \varepsilon > 0,\;\exists M \in \mathbb{R},\;\forall x \in D,\;(x > M \implies |f(x) - L| < \varepsilon)$；
   - $\displaystyle \lim_{x \to x_0} f(x) = +\infty \iff \forall M > 0,\;\exists \delta > 0,\;\forall x \in D,\;(0 < |x - x_0| < \delta \implies f(x) > M)$（注意仍属极限不存在的特殊发散情形！）。

---

**定理 6.1（Heine 归结定理 / 函数极限的数列等价刻画——打通第 05 章的黄金大桥！）**
设 $f : D \to \mathbb{R}$，$x_0$ 为 $D$ 的聚点，$L \in \mathbb{R}$。则以下两个命题等价：
1. （$\varepsilon$-$\delta$ 函数极限）$\displaystyle \lim_{x \to x_0} f(x) = L$；
2. （数列归结）对**任意**满足 $x_n \in D \setminus \{x_0\}$（$\forall n \ge 1$）且 $\lim_{n\to\infty} x_n = x_0$ 的数列 $\{x_n\}$，都必有 $\displaystyle \lim_{n\to\infty} f(x_n) = L$。

**完整无跳步双向证明**：
- **（$1 \implies 2$）**：设 $\lim_{x\to x_0} f(x) = L$，任取数列 $\{x_n\} \subset D \setminus \{x_0\}$ 使 $x_n \to x_0$。
  1. 任给 $\varepsilon > 0$。由（1）的函数极限定义，存在 $\delta > 0$ 使 $\forall x \in D,\; 0 < |x - x_0| < \delta \implies |f(x) - L| < \varepsilon$；
  2. 将这个 $\delta > 0$ 当作第 05 章数列极限定义里的误差门槛！由 $x_n \to x_0$，存在 $N \in \mathbb{Z}_+$ 使 $\forall n \ge N,\; |x_n - x_0| < \delta$；
  3. 又因已知 $x_n \in D \setminus \{x_0\}$，故对一切 $n \ge N$ 同时满足 $x_n \in D$ 与 $0 < |x_n - x_0| < \delta$，代入步骤 1 立得 $|f(x_n) - L| < \varepsilon$！因此 $f(x_n) \to L$。
- **（$2 \implies 1$，经典反证法 + 取 $\delta_n = \frac{1}{n}$ 构造法！）**：假设（2）成立，但（1）不成立。
  1. 将（1）取否定：存在某个固定常数 $\varepsilon_0 > 0$，使得对**任意** $\delta > 0$，都存在 $x \in D$ 满足 $0 < |x - x_0| < \delta$ 但 $|f(x) - L| \ge \varepsilon_0$；
  2. 对每个正整数 $n = 1, 2, 3, \dots$，依次令 $\delta := \frac{1}{n} > 0$，从上述否定断言中挑出一个对应的点 $x_n \in D$，它同时满足：
     $$0 < |x_n - x_0| < \frac{1}{n} \qquad \text{且} \qquad |f(x_n) - L| \ge \varepsilon_0$$
  3. 于是我们构造出了一条数列 $\{x_n\} \subset D \setminus \{x_0\}$，且由夹逼定理 $0 < |x_n - x_0| < \frac{1}{n} \implies x_n \to x_0$！
  4. 按照前提（2），必须有 $f(x_n) \to L$；但构造出的数列对**所有** $n$ 都有 $|f(x_n) - L| \ge \varepsilon_0 > 0$，绝对不可能收敛于 $L$，矛盾！故（1）必然成立！$\blacksquare$

> 🎯 **Heine 归结定理的两大杀手级威力**：
> 1. **免费继承第 05 章全部工具**：函数极限的唯一性、四则运算法则与夹逼定理，只要搬出 Heine 定理，立刻 1 行归结为第 05 章已经证好的数列定理！
> 2. **秒杀极限不存在（抓两条不同极限的数列！）**：例如证明 $\displaystyle \lim_{x\to 0} \sin\left(\frac{1}{x}\right)$ 不存在——
>    - 取数列 $x_n := \frac{1}{n\pi} \to 0$（$x_n \neq 0$），则 $\sin(1/x_n) = \sin(n\pi) = 0 \to 0$；
>    - 再取数列 $y_n := \frac{1}{2n\pi + \pi/2} \to 0$（$y_n \neq 0$），则 $\sin(1/y_n) = \sin(2n\pi + \frac{\pi}{2}) = 1 \to 1 \neq 0$！
>    - 两条趋于 $0$ 的数列映出不同极限，由 Heine 定理逆否命题，极限**绝不存在**！

---

**定理 6.2（函数极限的局部性质、夹逼定理与第一个重要极限 $\lim_{x\to 0}\frac{\sin x}{x} = 1$）**
设 $x_0$ 为 $D$ 的聚点，$\lim_{x\to x_0} f(x) = A$，$\lim_{x\to x_0} g(x) = B$（$A, B \in \mathbb{R}$）：
1. **唯一性、四则运算与夹逼定理**：极限唯一；$f \pm g \to A \pm B$、$fg \to AB$、$f/g \to A/B$（$B \neq 0$）；若在某去心邻域内 $h_1(x) \le f(x) \le h_2(x)$ 且 $h_1, h_2 \to L$，则 $f \to L$（皆由 Heine 定理 6.1 与第 05 章定理 5.1/5.3 一行推出！）。
2. **局部有界性**：存在 $\delta > 0$ 与 $M > 0$，使对一切满足 $x \in D,\; 0 < |x - x_0| < \delta$ 的 $x$ 有 $|f(x)| \le M$（*取 $\varepsilon = 1$，得 $|f(x)| < |A| + 1$，注意只是**局部**有界，不能推全域有界！*）。
3. **局部保号性（极高频核心引理！）**：若 $A > 0$，则存在 $\delta > 0$，使得对一切满足 $x \in D$ 且 $0 < |x - x_0| < \delta$ 的 $x$，恒有 **$f(x) > \dfrac{A}{2} > 0$**！（对称地，若 $A < 0$，则在某去心邻域内恒有 $f(x) < \frac{A}{2} < 0$。）
   - *2 行无跳步证明*：在定义 6.1 中令 $\varepsilon := \frac{A}{2} > 0$，存在 $\delta > 0$ 使 $0 < |x - x_0| < \delta \implies |f(x) - A| < \frac{A}{2} \implies f(x) > A - \frac{A}{2} = \frac{A}{2} > 0$！$\blacksquare$
4. **经典重要极限（无导数、无循环论证的严格几何夹逼证明！）**：
   $$\lim_{x \to 0} \frac{\sin x}{x} = 1, \qquad \lim_{x \to 0} \frac{1 - \cos x}{x^2} = \frac{1}{2}$$
   *(这里自变量 $x$ 严格采用**弧度制**！)*

**无跳步严格推导（严禁超前偷用洛必达法则——因为求 $(\sin x)'$ 本身就要依赖此极限！）**：
1. 先看 $x \in (0, \frac{\pi}{2})$。在以原点 $O$ 为心、半径 $1$ 的单位圆上取三点：$A = (1, 0)$、圆周点 $P = (\cos x, \sin x)$ 以及射线 $OP$ 与切线 $x = 1$ 的交点 $T = (1, \tan x)$。
2. 三个平面区域严格逐层包含：$\triangle OAP \subset \text{圆扇形 } OAP \subset \triangle OAT$，故面积严格满足：
   $$\frac{1}{2} \cdot 1 \cdot \sin x \;\le\; \frac{1}{2} \cdot 1^2 \cdot x \;\le\; \frac{1}{2} \cdot 1 \cdot \tan x = \frac{\sin x}{2\cos x}$$
3. 从左侧不等式立得 $0 < \sin x \le x$（当 $x \ge \frac{\pi}{2}$ 时亦有 $\sin x \le 1 < x$；由奇偶性即得对**一切实数** $x \in \mathbb{R}$ 恒有 **$|\sin x| \le |x|$**！）。
4. 利用倍角公式 $1 - \cos x = 2\sin^2\left(\frac{x}{2}\right)$（第 04 章）及上步不等式：
   $$0 \le 1 - \cos x = 2\sin^2\left(\frac{x}{2}\right) \le 2\left(\frac{|x|}{2}\right)^2 = \frac{x^2}{2}$$
   当 $x \to 0$ 时 $\frac{x^2}{2} \to 0$，由夹逼定理立得 **$\lim_{x\to 0} \cos x = 1$**！
5. 回到步骤 2 的双不等式，三边同除以正数 $\frac{1}{2}\sin x$ 得 $1 \le \frac{x}{\sin x} \le \frac{1}{\cos x}$；全部为正数取倒数（不等号反向）：
   $$\cos x \;\le\; \frac{\sin x}{x} \;\le\; 1 \qquad \left(\forall x \in \left(0, \frac{\pi}{2}\right)\right)$$
   注意到 $\cos(-x) = \cos x$ 且 $\frac{\sin(-x)}{-x} = \frac{\sin x}{x}$ 皆为偶函数，故上式对一切 $0 < |x| < \frac{\pi}{2}$ 均成立！令 $x \to 0$，左侧 $\cos x \to 1$、右侧恒为 $1$，由**函数夹逼定理**立得 **$\lim_{x\to 0}\frac{\sin x}{x} = 1$**！
6. 顺手推第二个极限：对 $x \neq 0$，直接代数变形并应用乘积极限法则：
   $$\frac{1 - \cos x}{x^2} = \frac{2\sin^2(x/2)}{x^2} = \frac{1}{2}\left(\frac{\sin(x/2)}{x/2}\right)^2 \xrightarrow{x \to 0} \frac{1}{2} \cdot 1^2 = \frac{1}{2} \qquad \blacksquare$$

> ⚠️ **易错陷阱 1：复合函数极限绝不能无条件“变量代换”！**
> 很多人以为“只要 $\lim_{x\to x_0} g(x) = u_0$ 且 $\lim_{u\to u_0} f(u) = L$，就一定有 $\lim_{x\to x_0} f(g(x)) = L$”——**这是彻头彻尾的假命题！**
> **经典反例**：令内函数 $g(x) \equiv 0$（常函数），外函数 $f(u) := \begin{cases} 1, & u \neq 0, \\ 0, & u = 0. \end{cases}$
> - 显然 $\lim_{x\to 0} g(x) = 0 =: u_0$，且 $\lim_{u\to 0} f(u) = 1$（去心邻域内 $f(u) \equiv 1$）；
> - 但复合函数 $f(g(x)) = f(0) \equiv 0$，所以 $\lim_{x\to 0} f(g(x)) = 0 \neq 1$！
> - **崩溃原因**：$g(x)$ 竟然精准地踩在了外函数 $f$ 的中心点 $u_0$ 上，绕过了外函数极限定义的“去心条件 $0 < |u - u_0|$”！
> - **何时 100% 安全合法？** 满足以下两条之一即可：① **外函数 $f$ 在 $u_0$ 处连续**（即 $f(u_0) = L$，踩上去也不怕！）；或 ② 存在去心邻域 $0 < |x - x_0| < \delta_0$ 使内函数**恒不取到 $u_0$**（$g(x) \neq u_0$，如上面 $u = x/2$ 当 $x \neq 0$ 时恒不为 $0$！）。

---

### 4.2 连续性定义、运算封闭性与间断点完整分类

把定义 6.1 中的“去心”去掉、且把目标 $L$ 钉死为 $f(x_0)$，就得到了现代数学最核心的概念之一——**连续性**。

**定义 6.3（函数在一点处连续与集合上连续）**
设 $f : D \to \mathbb{R}$，$x_0 \in D$。称 $f$ 在点 $x_0$ 处**连续（Continuous at $x_0$）**，当且仅当：
$$\forall \varepsilon > 0,\quad \exists \delta > 0,\quad \forall x \in D,\quad \bigl(|x - x_0| < \delta \implies |f(x) - f(x_0)| < \varepsilon\bigr)$$
若 $f$ 在集合 $D$ 的每一点处都连续，则称 $f$ 在 $D$ 上连续，记作 **$f \in C(D)$**（当 $D = [a, b]$ 时简记作 $f \in C([a, b])$ 或 $C[a, b]$，端点 $a, b$ 处自动分别指右连续与左连续）。

**连续性的三种等价判据（特别注意聚点 vs 孤立点！）**：
1. 当 $x_0 \in D$ 是**聚点**时：$f$ 在 $x_0$ 处连续 $\iff$ ① $f(x_0)$ 有定义；② $\lim_{x\to x_0} f(x)$ 存在；③ **$\lim_{x\to x_0} f(x) = f(x_0)$**（三要素缺一不可！）；
2. 当 $x_0 \in D$ 是**孤立点**（存在 $\delta_0 > 0$ 使 $(x_0 - \delta_0, x_0 + \delta_0) \cap D = \{x_0\}$）时：取 $\delta = \delta_0$，满足 $|x - x_0| < \delta$ 的只有 $x = x_0$ 自己，$|f(x_0) - f(x_0)| = 0 < \varepsilon$ 恒成立，故**任何函数在孤立点处自动连续**（例如定义在 $\mathbb{Z}$ 上的任意数列天然都是连续映射！）；
3. **数列等价刻画（跨聚点与孤立点通吃！）**：$f$ 在 $x_0 \in D$ 处连续 $\iff$ 对任意满足 $x_n \in D$ 且 $x_n \to x_0$ 的数列 $\{x_n\}$（**允许 $x_n = x_0$**），均有 $f(x_n) \to f(x_0)$！（证明与定理 6.1 完全平行。）

> 💡 **拓宽视野（为第 19 章拓扑学埋伏笔）**：在更抽象的度量空间与拓扑空间中，“连续”有一个极其优雅、无需 $\varepsilon$-$\delta$ 的等价定义——**$f$ 在全域连续 $\iff$ 任意开集 $U$ 的原像 $f^{-1}(U)$（第 02 章核心概念！）在定义域中仍是开集**！到第 19 章我们将严格证明这一美妙等价。

**定理 6.3（连续函数的四则运算与复合连续性定理）**
1. 若 $f, g : D \to \mathbb{R}$ 在 $x_0 \in D$ 处连续，$c \in \mathbb{R}$，则 $f \pm g,\; cf,\; fg$ 在 $x_0$ 处连续；若 $g(x_0) \neq 0$，则 $f / g$ 在 $x_0$ 处连续；$|f|$ 也在 $x_0$ 处连续（因 $\bigl||f(x)| - |f(x_0)|\bigr| \le |f(x) - f(x_0)|$，反三角不等式立得！）。
2. **复合连续性定理**：设 $g : D_g \to \mathbb{R}$ 在 $x_0 \in D_g$ 处连续，$f : D_f \to \mathbb{R}$ 在 $y_0 := g(x_0) \in D_f$ 处连续，且 $g(D_g) \subseteq D_f$，则复合函数 $(f \circ g)(x) := f(g(x))$ 在 $x_0$ 处**必连续**！

**复合连续性完整无跳步证明（两级“$\varepsilon \to \eta \to \delta$”传导链）**：
1. 任给 $\varepsilon > 0$。
2. 由外函数 $f$ 在 $y_0 = g(x_0)$ 处连续，存在中间控制半径 $\eta > 0$，使得对一切 $y \in D_f$：
   $$|y - g(x_0)| < \eta \implies |f(y) - f(g(x_0))| < \varepsilon$$
3. 把这个 $\eta > 0$ 当作内函数 $g$ 的纵轴目标误差！由 $g$ 在 $x_0$ 处连续，存在 $\delta > 0$，使得对一切 $x \in D_g$：
   $$|x - x_0| < \delta \implies |g(x) - g(x_0)| < \eta$$
4. 联立步骤 3 与步骤 2（因为 $g(x) \in g(D_g) \subseteq D_f$）：对一切 $x \in D_g$，只要 $|x - x_0| < \delta$，就有 $|g(x) - g(x_0)| < \eta$，从而 $|f(g(x)) - f(g(x_0))| < \varepsilon$！故 $f \circ g$ 在 $x_0$ 处连续！$\blacksquare$

---

**定义 6.4（间断点完整分类与两大病态经典反例）**
若函数在点 $x_0$ 处不连续（但在 $x_0$ 的某去心邻域有定义），按左右极限存在情况精确分为两类四种：

| 大类 | 子类型 | 精确特征 | 经典代表例子（$x_0 = 0$） |
| :--- | :--- | :--- | :--- |
| **第一类间断点**<br>（$f(x_0^-)$ 与 $f(x_0^+)$ 均存在且有限） | **可去间断点**<br>（Removable） | $f(x_0^-) = f(x_0^+) = L$，但 $f(x_0)$ 无定义或 $f(x_0) \neq L$（只需重定义单点即可修补连续！） | $\dfrac{\sin x}{x}$、$x\sin\left(\dfrac{1}{x}\right)$（图 1 左图！） |
| | **跳跃间断点**<br>（Jump） | $f(x_0^-) \neq f(x_0^+)$，函数值在 $x_0$ 发生有限高度跃迁 | $\mathrm{sgn}(x)$、$\dfrac{1}{1 + e^{-1/x}}$（左 $0$ 右 $1$） |
| **第二类间断点**<br>（至少一侧极限不存在或为无穷） | **无穷间断点**<br>（Infinite） | 至少一侧趋于 $+\infty$ 或 $-\infty$ | $\dfrac{1}{x}$、$\ln|x|$ |
| | **震荡间断点**<br>（Oscillatory / Essential） | 极限既不有限也不为无穷，在有限区间内无限次剧烈往返 | $\sin\left(\dfrac{1}{x}\right)$（在 $[-1, 1]$ 间无限震荡！） |

> 🔥 **刷新认知的两大实分析病态经典（直觉杀手！）**：
> 1. **Dirichlet 函数（处处不连续！）**：定义 $D(x) := \mathbf{1}_{\mathbb{Q}}(x) = \begin{cases} 1, & x \in \mathbb{Q}, \\ 0, & x \in \mathbb{R} \setminus \mathbb{Q}. \end{cases}$
>    - **3 行证明它在 $\mathbb{R}$ 上每一点都不连续**：任取 $x_0 \in \mathbb{R}$。由第 02 章定理 2.9（有理数与无理数的稠密性），在每个区间 $(x_0 - \frac{1}{n}, x_0 + \frac{1}{n})$ 中既能抓出一个有理数 $q_n \to x_0$（此时 $D(q_n) = 1 \to 1$），又能抓出一个无理数 $r_n \to x_0$（此时 $D(r_n) = 0 \to 0$）！两条趋于 $x_0$ 的数列像极限不同，故 $D$ 在**任意实数 $x_0$ 处都不连续**！
> 2. **Thomae 爆米花函数（只在所有无理点连续、在所有有理点不连续！）**：定义
>    $$T(x) := \begin{cases} \dfrac{1}{q}, & x = \dfrac{p}{q} \in \mathbb{Q}\text{（最简分数，}q > 0\text{）}, \\ 0, & x \in \mathbb{R} \setminus \mathbb{Q}. \end{cases}$$
>    - 在任意有理点 $x_0 = p/q$ 处：$T(x_0) = 1/q > 0$，但附近存在无理数列 $r_n \to x_0$ 使 $T(r_n) = 0 \not\to 1/q$，故在**一切有理点不连续**！
>    - 在任意无理点 $x_0 \notin \mathbb{Q}$ 处：任给 $\varepsilon > 0$，令 $N := \lfloor 1/\varepsilon \rfloor$。在 $(x_0 - 1, x_0 + 1)$ 内分母满足 $q \le N$ 的最简有理数**只有有限多个**！记它们到无理点 $x_0$ 的最小正距离为 $\delta > 0$（因为 $x_0$ 无理，不可能重合于任何有理数！）。则在 $(x_0 - \delta, x_0 + \delta)$ 内，任何无理数 $x$ 满足 $|T(x) - 0| = 0 < \varepsilon$，而任何有理数 $x = p/q$ 分母必有 $q > N \implies |T(x) - 0| = \frac{1}{q} < \frac{1}{N} \le \varepsilon$！故 $T$ 在**一切无理点奇迹般地连续**！（*有趣的是，反过来“在所有有理点连续、在所有无理点不连续”的函数在数学上可以证明根本不存在！*）

---

### 4.3 闭区间上连续函数的三大基石定理

下面这三条定理是整个一元微积分、最优化存在性与非线性方程求根的**总地基**。请务必体会第 02 章实数完备性公理与第 05 章 Bolzano-Weierstrass 定理是如何在此处精准发威的！

**定理 6.4（闭区间连续函数的有界性定理，Boundedness Theorem）**
若函数 $f : [a, b] \to \mathbb{R}$ 在**有界闭区间 $[a, b]$** 上连续，则 $f$ 在 $[a, b]$ 上**必有界**，即存在 $M > 0$ 使得 $\forall x \in [a, b],\; |f(x)| \le M$。

**完整无跳步证明（反证法 + Bolzano-Weierstrass 定理！）**：
1. 假设 $f$ 在 $[a, b]$ 上无界。则对每个正整数 $n = 1, 2, 3, \dots$，实数 $n$ 都不是 $|f|$ 的上界，故必存在点 $x_n \in [a, b]$ 使得 **$|f(x_n)| > n$**。
2. 这样构造出的数列 $\{x_n\}$ 全部落在有界区间 $[a, b]$ 内（$a \le x_n \le b$），故 $\{x_n\}$ 是**有界数列**！
3. 调用第 05 章 **Bolzano-Weierstrass 定理（定理 5.6）**，$\{x_n\}$ 必包含一个收敛子列 $x_{n_k} \to x^*$。
4. 因为 $a \le x_{n_k} \le b$ 对一切 $k$ 成立，由数列极限保序性（第 05 章定理 5.1（3）），极限点必满足 **$a \le x^* \le b$**，即 **$x^* \in [a, b]$**！（*看清楚了！闭区间把极限点死死留在了内部！*）
5. 因为 $f$ 在 $x^* \in [a, b]$ 处**连续**，由定义 6.3 的数列刻画，必有 $f(x_{n_k}) \to f(x^*)$（有限实数！），因而由收敛数列必有界（定理 5.1（2）），$\{|f(x_{n_k})|\}$ 必有界。
6. 但另一方面，由构造 $|f(x_{n_k})| > n_k \ge k \to +\infty$，无界！矛盾！故 $f$ 在 $[a, b]$ 上必有界！$\blacksquare$

---

**定理 6.5（Weierstrass 最值定理，Extreme Value Theorem / EVT）**
若 $f : [a, b] \to \mathbb{R}$ 在有界闭区间 $[a, b]$ 上连续，则 $f$ 在 $[a, b]$ 上必定**真实取到**全局最大值与全局最小值，即存在 $x_{\max}, x_{\min} \in [a, b]$ 使得：
$$f(x_{\min}) = \inf_{x \in [a, b]} f(x) \;\le\; f(x) \;\le\; \sup_{x \in [a, b]} f(x) = f(x_{\max}) \qquad (\forall x \in [a, b])$$

**完整无跳步证明（衔接第 02 章 $\sup$ 的 $\varepsilon$-刻画与第 05 章 BW 定理！）**：
只证最大值存在（对 $-f$ 应用同一结论立得最小值！）。
1. 令值域集合 $S := \{f(x) \mid x \in [a, b]\}$。显然 $S \neq \emptyset$；由**有界性定理 6.4**，$S$ 有上界。
2. 由**实数完备性公理（第 02 章公理 2.1）**，上确界 $M := \sup S \in \mathbb{R}$ 存在！下面证明必存在 $x_{\max} \in [a, b]$ 使 $f(x_{\max}) = M$。
3. 对每个正整数 $n \ge 1$，取 $\varepsilon = \frac{1}{n} > 0$。由上确界的 $\varepsilon$-刻画（第 02 章定理 2.6），必存在 $x_n \in [a, b]$ 使得：
   $$M - \frac{1}{n} < f(x_n) \le M$$
   由夹逼定理立即得 **$\lim_{n\to\infty} f(x_n) = M$**！
4. 注意数列 $\{x_n\}$ 本身未必收敛（例如函数在两个不同点同时冲向最大值时，$x_n$ 可以在两座山峰间来回跳！）。但因为 $\{x_n\} \subset [a, b]$ 有界，再次调用 **Bolzano-Weierstrass 定理（定理 5.6）**，抽取出收敛子列 $x_{n_k} \to x_{\max}$。
5. 由闭区间保序性，$x_{\max} \in [a, b]$；由 $f$ 在 $x_{\max}$ 处连续，有 $\lim_{k\to\infty} f(x_{n_k}) = f(x_{\max})$。
6. 另一方面，$\{f(x_{n_k})\}$ 是 $\{f(x_n)\}$ 的子列，故其极限也为 $M$！由极限唯一性，必有 **$f(x_{\max}) = M = \sup_{x \in [a, b]} f(x)$**！$\blacksquare$

---

**定理 6.6（Bolzano 零点存在定理与介值定理，Intermediate Value Theorem / IVT）**
1. **Bolzano 零点存在定理**：若 $f \in C([a, b])$ 且两端点异号（$f(a) < 0 < f(b)$ 或 $f(a) > 0 > f(b)$），则至少存在一点 $c \in (a, b)$ 使得 **$f(c) = 0$**。
2. **一般介值定理（IVT）**：若 $f \in C([a, b])$，对任意严格介于 $f(a)$ 与 $f(b)$ 之间的实数 $y_0$，都至少存在一点 $c \in (a, b)$ 使得 **$f(c) = y_0$**。

**完整无跳步证明（用第 02 章上确界精确锁出“最后一次沉在横轴下的边界点”！）**：
1. **证（1）**：不妨设 $f(a) < 0 < f(b)$（若 $f(a) > 0 > f(b)$，对 $-f$ 证明即可）。构造集合：
   $$E := \{x \in [a, b] \mid f(x) < 0\}$$
   - 因为 $f(a) < 0$，故 $a \in E$，$E$ **非空**；又 $E \subseteq [a, b]$，故 $E$ **有上界 $b$**。
   - 由**实数完备性公理（公理 2.1）**，上确界 **$c := \sup E \in [a, b]$** 存在！
   - 下面用**局部保号性（定理 6.2（3））**逐一枪毙 $f(c) < 0$ 与 $f(c) > 0$ 两种可能：
     - **排除 $f(c) < 0$**：假设 $f(c) < 0$。首先因 $f(b) > 0$，故必有 $c < b$。由 $f$ 在 $c$ 处连续及局部保号性，存在 $\delta > 0$（取小一点使 $c + \delta < b$）使得对一切 $x \in [c, c + \delta)$ 均有 $f(x) < 0$！特别地取 $x_1 := c + \frac{\delta}{2} \in (c, b)$，有 $f(x_1) < 0 \implies x_1 \in E$！但 $x_1 > c = \sup E$，与 $c$ 是 $E$ 的上界矛盾！
     - **排除 $f(c) > 0$**：假设 $f(c) > 0$。首先因 $f(a) < 0$，故必有 $c > a$。由 $f$ 在 $c$ 处连续及局部保号性，存在 $\delta > 0$（取小一点使 $c - \delta > a$）使得对一切 $x \in (c - \delta, c]$ 均有 $f(x) > 0$！这意味着 $(c - \delta, c]$ 里**没有任何 $E$ 的元素**；又 $c$ 是 $E$ 的上界，$(c, b]$ 里更没有 $E$ 的元素！于是 $c - \delta$ 成了 $E$ 的一个**更小的上界**，与 $c = \sup E$ 是最小上界矛盾！
   - 既然 $f(c) < 0$ 与 $f(c) > 0$ 皆导致矛盾，由实数三歧性必有 **$f(c) = 0$**！又 $f(a) < 0 < f(b)$，故 $c \neq a, b$，即 **$c \in (a, b)$**！
2. **证（2）**：令辅助函数 $g(x) := f(x) - y_0$，它仍在 $[a, b]$ 上连续且 $g(a)$ 与 $g(b)$ 异号，对 $g$ 直接套用（1）得 $c \in (a, b)$ 使 $g(c) = 0 \iff f(c) = y_0$！$\blacksquare$

> 🎉 **三大惊艳推论（论文与竞赛最爱！）**：
> - **推论 6.6a（闭区间的连续像仍是闭区间）**：设 $f \in C([a, b])$，令 $m = \min_{[a,b]} f,\; M = \max_{[a,b]} f$（EVT 保证存在且取到），再对 $x_{\min}, x_{\max}$ 之间的任意介值 $y_0 \in (m, M)$ 套用 IVT，立得值域恰好等于闭区间 **$f([a, b]) = [m, M]$**！
> - **推论 6.6b（一维 Brouwer 不动点定理）**：若 $f : [a, b] \to [a, b]$ 连续（把闭区间映回自身），则必存在至少一个**不动点（Fixed Point）** $x^* \in [a, b]$ 使得 **$f(x^*) = x^*$**！
>   - *3 行绝美证明*：令 $g(x) := f(x) - x \in C([a, b])$。因 $f([a, b]) \subseteq [a, b]$，必有 $f(a) \ge a \implies g(a) \ge 0$，且 $f(b) \le b \implies g(b) \le 0$。若两端点之一 $g$ 为 $0$，该端点即是不动点；否则 $g(a) > 0 > g(b)$，由 Bolzano 零点定理必存在 $x^* \in (a, b)$ 使 $g(x^*) = 0 \iff f(x^*) = x^*$！$\blacksquare$
> - **推论 6.6c（反函数连续性定理）**：若 $f : [a, b] \to \mathbb{R}$ 连续且**严格单调**（如严格递增），则 $f : [a, b] \to [f(a), f(b)]$ 是双射（单射由严格单调保证，满射由推论 6.6a 保证），且其逆函数 $f^{-1} : [f(a), f(b)] \to [a, b]$ **亦严格单调且连续**！（*证法直觉*：反函数若在某点间断，因它单调，只能发生跳跃间断，这会在值域 $[a, b]$ 里撕开一道空洞，与原定义域 $[a, b]$ 无空洞矛盾！严格化只需对任意 $\varepsilon > 0$，令 $\eta := \min\{f(x_0 + \varepsilon) - y_0,\; y_0 - f(x_0 - \varepsilon)\} > 0$ 即可！）

> ⚠️ **条件敏感度剖析（为什么“闭、有界、连续、区间”四块拼图缺一不可？）**：
>
> | 缺失的条件 | 经典反例 | 究竟哪条定理当场崩溃？ |
> | :--- | :--- | :--- |
> | **缺“闭”**（开区间） | $f(x) = \frac{1}{x}$ 在 $(0, 1)$ 上；$g(x) = x$ 在 $(0, 1)$ 上 | $1/x$ **无界**（破定理 6.4）；$x$ 有界但 $\sup = 1, \inf = 0$ **皆取不到**（破 EVT 6.5）！ |
> | **缺“有界”**（无穷闭区间） | $f(x) = x$ 在 $[0, +\infty)$ 上；$g(x) = \frac{x^2}{1+x^2}$ 在 $\mathbb{R}$ 上 | $x$ **无界**（破定理 6.4）；$\frac{x^2}{1+x^2}$ 有界但 $\sup = 1$ **取不到**（破 EVT 6.5）！ |
> | **缺“连续”**（有跳跃间断） | $f(x) = \begin{cases} -1, & x \in [-1, 0], \\ 1, & x \in (0, 1]. \end{cases}$ | $f(-1) = -1 < 0 < 1 = f(1)$，但**无任何零点**（破 IVT 6.6）！又如 $g(x) = x$（$x<1$）而 $g(1)=0$ 在 $[0,1]$ 上取不到 $\sup = 1$（破 EVT）！ |
> | **缺“区间连通性”** | $D = [0, 1] \cup [2, 3]$，$f|_{[0,1]} \equiv -1,\; f|_{[2,3]} \equiv 1$ | $f$ 在 $D$ 上处处连续且两端异号，却**没有任何零点**（破 IVT 6.6）！ |

---

### 4.4 一致连续性与 Heine-Cantor 定理

回头审视第 01 章的量词顺序铁律：“$\forall x\,\exists y$” 与 “$\exists y\,\forall x$” 是天壤之别的两个世界！函数连续性的定义一旦把 $\exists \delta$ 挪到 $\forall x$ 的**前面**，就诞生了全局均匀控制的核心概念——**一致连续性**。

**定义 6.5（一致连续性，Uniform Continuity）**
设 $f : D \to \mathbb{R}$。对比以下两条公式的量词位置：
- **逐点连续（$D$ 上每点连续）**：
  $$\forall x_0 \in D,\quad \forall \varepsilon > 0,\quad \exists \delta(x_0, \varepsilon) > 0,\quad \forall x \in D,\quad \bigl(|x - x_0| < \delta \implies |f(x) - f(x_0)| < \varepsilon\bigr)$$
- **一致连续（Uniformly Continuous on $D$）**：
  $$\forall \varepsilon > 0,\quad \exists \delta(\varepsilon) > 0,\quad \forall x, y \in D,\quad \bigl(|x - y| < \delta \implies |f(x) - f(y)| < \varepsilon\bigr)$$

*一句话本质*：一致连续要求 $\delta$ **只依赖误差 $\varepsilon$，绝不依赖位置 $x, y$**！显然“一致连续 $\implies$ 连续”，但反之远不成立！

**推论（非一致连续的数列杀手判据——直接把定义 6.5 取否定！）**：
$f$ 在 $D$ 上**不一致连续** $\iff$ 存在固定 $\varepsilon_0 > 0$ 与两条数列 $\{x_n\}, \{y_n\} \subset D$，使得：
$$\lim_{n\to\infty} |x_n - y_n| = 0 \qquad \text{但} \qquad |f(x_n) - f(y_n)| \ge \varepsilon_0 \quad (\forall n \ge 1)$$
*(证法：取否定后，对每个 $n$ 令 $\delta = \frac{1}{n}$，抓出一对点 $x_n, y_n \in D$ 满足 $|x_n - y_n| < \frac{1}{n}$ 且 $|f(x_n) - f(y_n)| \ge \varepsilon_0$ 即可！)*

**两大经典非一致连续反例（零跳步手推！）**：
1. **$f(x) = \dfrac{1}{x}$ 在 $(0, 1)$ 上连续但非一致连续**（图 2 左图！）：
   - 取 $x_n := \frac{1}{n} \in (0, 1)$ 与 $y_n := \frac{1}{n + 1} \in (0, 1)$（$n \ge 2$）；
   - 间距 $|x_n - y_n| = \frac{1}{n(n+1)} \to 0$，但高度差 $|f(x_n) - f(y_n)| = |n - (n + 1)| = 1 \ge \varepsilon_0 := 1$ 永不缩小！故非一致连续！
2. **$g(x) = x^2$ 在 $\mathbb{R}$ 上连续但非一致连续**：
   - 取 $x_n := n + \frac{1}{n}$ 与 $y_n := n$；
   - 间距 $|x_n - y_n| = \frac{1}{n} \to 0$，但高度差 $|g(x_n) - g(y_n)| = \left(n + \frac{1}{n}\right)^2 - n^2 = 2 + \frac{1}{n^2} > 2 =: \varepsilon_0$ 永不缩小！故非一致连续！

---

**定理 6.7（Heine-Cantor 定理——闭区间送出的第四件大礼！）**
若函数 $f : [a, b] \to \mathbb{R}$ 在**有界闭区间 $[a, b]$** 上连续，则 $f$ 在 $[a, b]$ 上必**一致连续**！

**完整无跳步证明（反证法 + Bolzano-Weierstrass 定理的又一次绝美演出！）**：
1. 假设 $f$ 在 $[a, b]$ 上连续但**不一致连续**。由上面刚推导的非一致连续数列判据，存在固定常数 $\varepsilon_0 > 0$ 与两条数列 $\{x_n\}, \{y_n\} \subset [a, b]$，满足：
   $$|x_n - y_n| \to 0 \qquad \text{且} \qquad |f(x_n) - f(y_n)| \ge \varepsilon_0 \quad (\forall n \ge 1)$$
2. 因为 $\{x_n\} \subset [a, b]$ 有界，调用第 05 章 **Bolzano-Weierstrass 定理（定理 5.6）**，抽出收敛子列 $x_{n_k} \to x^*$；由闭区间保序性，$x^* \in [a, b]$！
3. 再看对应的另一条子列 $\{y_{n_k}\}$：写成 $y_{n_k} = (y_{n_k} - x_{n_k}) + x_{n_k}$。已知 $y_{n_k} - x_{n_k} \to 0$ 且 $x_{n_k} \to x^*$，由极限加法法则立得 **$y_{n_k} \to x^*$**（两条子列聚向同一个极限点 $x^* \in [a, b]$！）！
4. 因为 $f$ 在 $x^* \in [a, b]$ 处**连续**，所以同时有 $f(x_{n_k}) \to f(x^*)$ 与 $f(y_{n_k}) \to f(x^*)$！
5. 两式相减得 $\lim_{k\to\infty} |f(x_{n_k}) - f(y_{n_k})| = |f(x^*) - f(x^*)| = 0$，但这与对所有 $k$ 恒有 $|f(x_{n_k}) - f(y_{n_k})| \ge \varepsilon_0 > 0$ 彻底矛盾！故 $f$ 必在 $[a, b]$ 上一致连续！$\blacksquare$

**定理 6.8（一致连续保柯西列定理——衔接第 05 章定理 5.7！）**
若 $f : D \to \mathbb{R}$ 在 $D$ 上**一致连续**，则对 $D$ 中的**任意柯西列** $\{x_n\}$，其像数列 $\{f(x_n)\}$ 仍是柯西列（进而在实数轴 $\mathbb{R}$ 上必收敛！）。

**4 行无跳步证明**：
1. 任给 $\varepsilon > 0$。由 $f$ 一致连续，存在 $\delta > 0$ 使 $\forall u, v \in D,\; |u - v| < \delta \implies |f(u) - f(v)| < \varepsilon$；
2. 由 $\{x_n\}$ 是柯西列（第 05 章定理 5.7），针对这个 $\delta > 0$ 存在 $N \in \mathbb{Z}_+$，使 $\forall m, n \ge N,\; |x_m - x_n| < \delta$；
3. 将步骤 2 代入步骤 1，立得 $\forall m, n \ge N,\; |f(x_m) - f(x_n)| < \varepsilon$！故 $\{f(x_n)\}$ 是柯西列，在完备的 $\mathbb{R}$ 中必收敛！$\blacksquare$

> 💡 **定理 6.8 的神效（秒判开区间 $(a, b)$ 上是否一致连续！）**：
> 在有限开区间 $(a, b)$ 上，连续函数 $f$ 是一致连续的**充要条件**是左右端点极限 $f(a^+)$ 与 $f(b^-)$ **都存在且有限**（此时补上端点值就延拓成 $C([a, b])$，由 Heine-Cantor 一致连续；反之若某端点极限不存在，取趋于该端点的柯西列 $x_n$，像数列不收敛，由定理 6.8 逆否命题一秒判死非一致连续！）。例如 $\sin(1/x)$ 在 $(0, 1)$ 上虽**有界且连续**，但右极限 $\lim_{x\to 0^+}\sin(1/x)$ 不存在，一秒秒杀它在 $(0, 1)$ 上**非一致连续**！

---

### 4.5 Lipschitz 连续、Hölder 连续与五大正则性严格阶梯

现在我们来到本章面向现代科研论文最核心的一节。读最优化、微分方程、最优传输（第 49 章 Kantorovich-Rubinstein 对偶！）和泛函分析论文时，你会以惊人频率撞见这两个名字：**Lipschitz 连续**与 **Hölder 连续**。

**定义 6.6（Lipschitz 连续、最佳常数、压缩映射与局部 Lipschitz）**
设 $f : D \to \mathbb{R}$。
1. **Lipschitz 连续（$L$-Lipschitz Continuous）**：如果存在非负常数 $L \ge 0$，使得对定义域内**任意两点** $x, y \in D$ 恒有：
   $$|f(x) - f(y)| \le L |x - y|$$
   则称 $f$ 在 $D$ 上是 **$L$-Lipschitz 连续**的（简称 Lipschitz 连续）。
2. **最佳 Lipschitz 常数（Lipschitz Constant / Semi-Norm）**：所有满足上述不等式的 $L$ 的下确界，恰等于任意两点割线斜率绝对值的上确界：
   $$\mathrm{Lip}(f) := \sup_{\substack{x, y \in D \\ x \neq y}} \frac{|f(x) - f(y)|}{|x - y|} \in [0, +\infty]$$
   （函数 Lipschitz 连续 $\iff \mathrm{Lip}(f) < +\infty$！）
3. **压缩映射（Contraction Mapping）**：若 $f : D \to D$ 是 $L$-Lipschitz 连续且严格满足 **$0 \le L < 1$**，称 $f$ 为压缩映射——任意两点经映射后距离严格按比例缩水！（第 30 章 **Banach 不动点定理**的唯一核心假设！）
4. **局部 Lipschitz 连续（Locally Lipschitz）**：若对每一点 $x_0 \in D$，都存在它的某个邻域 $U$ 使 $f$ 限制在 $U \cap D$ 上是 Lipschitz 连续的（常数允许随邻域变化），称 $f$ 局部 Lipschitz。
   - *例子*：$f(x) = x^2$ 在整条 $\mathbb{R}$ 上**不是**（全局）Lipschitz，但它在任意有界区间 $[-M, M]$ 上满足 $|x^2 - y^2| = |x + y||x - y| \le 2M|x - y|$，是 $2M$-Lipschitz——因此 $x^2$ 在 $\mathbb{R}$ 上是**局部 Lipschitz 连续**的！（这是第 24 章 ODE Picard-Lindelöf 解唯一性定理的关键假设！）

**定义 6.7（$\alpha$-Hölder 连续，Hölder Continuity）**
设 $f : D \to \mathbb{R}$，指数 $\alpha > 0$。如果存在常数 $C \ge 0$ 使得：
$$|f(x) - f(y)| \le C |x - y|^\alpha \qquad (\forall x, y \in D)$$
则称 $f$ 在 $D$ 上是 **$\alpha$-Hölder 连续**的，此类函数空间常记作 **$C^{0,\alpha}(D)$**。
- 显然，当 **$\alpha = 1$** 时，Hölder 连续**正好就是 Lipschitz 连续**！
- 当 $0 < \alpha < 1$ 时（如 $\alpha = \frac{1}{2}$），在 $|x - y| < 1$ 的小尺度下 $|x - y|^\alpha > |x - y|$，意味着它比 Lipschitz 放宽了约束，允许曲线局部变得更陡（甚至切线竖直，如 $\sqrt{x}$！）。

---

**定理 6.9（惊人事实：为什么 Hölder 指数 $\alpha$ 绝不能大于 $1$？——坍缩定理！）**
设 $I \subseteq \mathbb{R}$ 是一个非退化区间（包含多于一个点），若 $f : I \to \mathbb{R}$ 满足 $|f(x) - f(y)| \le C |x - y|^\alpha$ 且 **$\alpha > 1$**，则 $f$ 必为**常函数**！

**完整无跳步证明（完全不需要导数，仅用等分 $n$ 段 + 三角不等式！）**：
1. 任取区间内两点 $x, y \in I$（不妨设 $x < y$）。对任意正整数 $n \ge 1$，把闭区间 $[x, y] \subseteq I$ 等分成 $n$ 小段，分点记为：
   $$t_k := x + \frac{k}{n}(y - x) \in I \qquad (k = 0, 1, 2, \dots, n)$$
   相邻两分点间距恰为 $t_k - t_{k-1} = \dfrac{y - x}{n}$。
2. 将 $f(y) - f(x)$ 裂项为 $n$ 个相邻增量之和，反复套用三角不等式与 $\alpha$-Hölder 条件：
   $$\begin{aligned}
   |f(y) - f(x)|
   &= \left|\sum_{k=1}^{n} \bigl(f(t_k) - f(t_{k-1})\bigr)\right|
   \le \sum_{k=1}^{n} \bigl|f(t_k) - f(t_{k-1})\bigr| \\
   &\le \sum_{k=1}^{n} C \left(\frac{y - x}{n}\right)^\alpha
   = n \cdot C \frac{(y - x)^\alpha}{n^\alpha}
   = C (y - x)^\alpha \cdot \frac{1}{n^{\alpha - 1}}
   \end{aligned}$$
3. 因为 **$\alpha > 1$**，故 $\alpha - 1 > 0$，当 $n \to \infty$ 时右侧 $\dfrac{C(y - x)^\alpha}{n^{\alpha - 1}} \to 0$！
4. 非负数 $|f(y) - f(x)|$ 小于等于一个趋于 $0$ 的数列，由夹逼定理（或保序性）立得 $|f(y) - f(x)| = 0 \implies f(y) = f(x)$！由 $x, y \in I$ 的任意性，$f$ 在整个区间 $I$ 上恒为常数！$\blacksquare$

*(注：这一证明完美解释了为什么所有论文写 $C^{0,\alpha}$ 时都默认限定 $0 < \alpha \le 1$！)*

---

**定理 6.10（一元函数五大正则性严格真包含阶梯！）**
在非退化区间（如 $[0, 1/2]$ 或 $\mathbb{R}$）上，从强到弱存在如下严格真包含的正则性阶梯（每一步箭头都**成立且绝不可逆**！）：
$$\text{常函数}\;(\alpha > 1) \;\subsetneq\; \text{Lipschitz 连续}\;(\alpha = 1) \;\subsetneq\; \alpha\text{-Hölder 连续}\;(0 < \alpha < 1) \;\subsetneq\; \text{一致连续} \;\subsetneq\; \text{连续}$$

**完整无跳步双向（蕴含 + 严格反例）证明**：
1. **证明每个正向包含关系（$\subseteq$）**：
   - **Lipschitz $\implies$ 任意 $\alpha$-Hölder（在有界域 $D$ 上，设直径 $d := \sup_{x,y\in D}|x-y| < \infty$）**：
     $$|f(x) - f(y)| \le L |x - y| = L |x - y|^{1-\alpha} |x - y|^\alpha \le \bigl(L d^{1-\alpha}\bigr) |x - y|^\alpha$$
     *(注：在无界域 $\mathbb{R}$ 上需注意细节——例如 $f(x) = x$ 是 $1$-Lipschitz，但 $|x - 0| / |x - 0|^{1/2} = \sqrt{|x|} \to \infty$，所以在无界域上常加“有界函数”或讨论局部 Hölder；而在任意有界闭区间 $[a, b]$ 上 Lipschitz 严格包含于一切 $C^{0,\alpha}([a, b])$！)*
   - **$\alpha$-Hölder（含 Lipschitz）$\implies$ 一致连续（在任意集合 $D \subseteq \mathbb{R}$ 上无条件成立！）**：
     - 若 $C = 0$，函数恒常，显然一致连续；
     - 若 $C > 0$，任给 $\varepsilon > 0$，直接显式令 **$\delta := \left(\dfrac{\varepsilon}{C}\right)^{1/\alpha} > 0$**（完全不依赖位置 $x, y$！）。则对任意 $x, y \in D$，只要 $|x - y| < \delta$，即有：
       $$|f(x) - f(y)| \le C |x - y|^\alpha < C \cdot \delta^\alpha = C \cdot \frac{\varepsilon}{C} = \varepsilon$$
       （特别地，对 $L$-Lipschitz 函数取 $\delta = \frac{\varepsilon}{L}$ 一步到位！）故必一致连续！
   - **一致连续 $\implies$ 连续**：定义 6.5 直接特化固定 $y = x_0$ 即得。

2. **证明每一层都严格不可逆（全套硬核反例，零跳步！）**：
   - **反例 A（$\frac{1}{2}$-Hölder，但绝非 Lipschitz）**：$h(x) = \sqrt{x}$ 在 $[0, 1]$ 上（见图 2 右图！）。
     - **先证它是 $1$-常数 $\frac{1}{2}$-Hölder**：任取 $x, y \in [0, 1]$，不妨设 $x \ge y \ge 0$。计算差值：
       $$(x - y) - (\sqrt{x} - \sqrt{y})^2 = (x - y) - (x + y - 2\sqrt{xy}) = 2\sqrt{y}(\sqrt{x} - \sqrt{y}) \ge 0$$
       故 $(\sqrt{x} - \sqrt{y})^2 \le x - y = |x - y|$，两边开非负算术平方根立得 **$|\sqrt{x} - \sqrt{y}| \le |x - y|^{1/2}$**！
     - **再证它不是 Lipschitz**：假设存在 $L > 0$ 使 $|\sqrt{x} - \sqrt{y}| \le L|x - y|$。取 $y = 0$、$x > 0$，得 $\sqrt{x} \le L x \iff \frac{1}{\sqrt{x}} \le L$。只需令 $x = \frac{1}{(L+1)^2} \in (0, 1)$，左侧等于 $L + 1 > L$，矛盾！
   - **反例 B（一致连续，但对任何 $\alpha > 0$ 都不是 $\alpha$-Hölder！）**：在闭区间 $[0, \frac{1}{2}]$ 上定义
     $$f(x) := \begin{cases} -\dfrac{1}{\ln x}, & x \in \left(0, \dfrac{1}{2}\right], \\ 0, & x = 0. \end{cases}$$
     - **先证它在 $[0, \frac{1}{2}]$ 上一致连续**：在 $(0, \frac{1}{2}]$ 上 $\ln x \le -\ln 2 < 0$，分母非零且连续，故 $f$ 连续；在 $x = 0$ 处，任给 $\varepsilon > 0$，取 $\delta := \min\left\{\frac{1}{2},\; e^{-2/\varepsilon}\right\} > 0$，则对 $0 < x < \delta$ 有 $\ln x < -\frac{2}{\varepsilon} \implies -\ln x > \frac{2}{\varepsilon} \implies |f(x) - 0| = \frac{1}{-\ln x} < \frac{\varepsilon}{2} < \varepsilon$，故在 $0$ 处右连续！于是 $f \in C([0, \frac{1}{2}])$，由 **Heine-Cantor 定理 6.7**，它在 $[0, \frac{1}{2}]$ 上**一致连续**！
     - **再证它对任何 $\alpha > 0$ 都绝非 $\alpha$-Hölder**（*无导数，借用第 05 章 $e^u$ 幂级数！*）：任取 $\alpha > 0$ 与 $C > 0$。考察 $y = 0$ 与 $x \in (0, \frac{1}{2}]$ 的 Hölder 比值，作变量代换 $t := -\ln x \ge \ln 2 > 0$（于是 $x = e^{-t}$）：
       $$\frac{|f(x) - f(0)|}{|x - 0|^\alpha} = \frac{1 / (-\ln x)}{x^\alpha} = \frac{e^{\alpha t}}{t}$$
       由第 05 章定理 5.5 与 5.12 的指数级数 $e^u = \sum_{k=0}^\infty \frac{u^k}{k!}$（对 $u > 0$ 所有项为正，仅保留 $k = 2$ 项即得 $e^u > \frac{u^2}{2}$！）：
       $$\frac{e^{\alpha t}}{t} > \frac{(\alpha t)^2 / 2}{t} = \frac{\alpha^2}{2} t \xrightarrow{t \to +\infty\; (x \to 0^+)} +\infty$$
       因此只要取足够小的 $x$（使 $t > \frac{2C}{\alpha^2}$），比值就严格冲破 $C$！故 $f$ **不属于任何 $C^{0,\alpha}([0, \frac{1}{2}])$**！
   - **反例 C（连续，但非一致连续）**：前节已严格证明 $x^2$ 在 $\mathbb{R}$ 上、$1/x$ 在 $(0, 1)$ 上皆连续但非一致连续！$\blacksquare$

---

**定理 6.11（Lipschitz 函数的运算封闭性——科研公式估算核心工具！）**
设 $f, g : D \to \mathbb{R}$ 分别是 $L_f$-Lipschitz 与 $L_g$-Lipschitz 连续函数，$a, b \in \mathbb{R}$，则：
1. **线性组合**：$af + bg$ 是 $(|a|L_f + |b|L_g)$-Lipschitz 连续；
2. **复合乘法律**：若 $g(D_g) \subseteq D_f$，则 $f \circ g$ 是 **$(L_f L_g)$-Lipschitz** 连续！
3. **逐点最大/最小值与绝对值**：$|f|$ 仍是 $L_f$-Lipschitz；$\max(f, g)$ 与 $\min(f, g)$ 皆为 **$\max(L_f, L_g)$-Lipschitz** 连续！
4. **有界域乘积**：若 $|f(x)| \le M_f$ 且 $|g(x)| \le M_g$ 在 $D$ 上有界，则乘积 $fg$ 是 **$(M_f L_g + M_g L_f)$-Lipschitz** 连续！（*注意无界时不封闭：反例 $f(x) = g(x) = x$ 皆 $1$-Lipschitz，但 $f(x)g(x) = x^2$ 在 $\mathbb{R}$ 上非 Lipschitz！*）

**完整无跳步证明（精选复合律与逐点最大值的绝妙技巧！）**：
- **证（2）复合乘法律**：任取 $x, y \in D_g$，连续套用外层与内层的 Lipschitz 不等式：
  $$\bigl|f(g(x)) - f(g(y))\bigr| \le L_f \bigl|g(x) - g(y)\bigr| \le L_f \bigl(L_g |x - y|\bigr) = (L_f L_g) |x - y|$$
- **证（3）逐点最大值 $h(x) := \max(f(x), g(x))$**：任取 $x, y \in D$，记 $L := \max(L_f, L_g)$。
  - 对任意 $x, y$，因为 $f(x) \le f(y) + L_f|x - y| \le \max(f(y), g(y)) + L|x - y| = h(y) + L|x - y|$，且同理 $g(x) \le g(y) + L_g|x - y| \le h(y) + L|x - y|$；
  - 既然 $f(x)$ 与 $g(x)$ 两者同时都不超过右侧同一个数，它们中的较大者当然也不超过右侧：
    $$h(x) = \max(f(x), g(x)) \le h(y) + L|x - y| \implies h(x) - h(y) \le L|x - y|$$
  - 交换 $x$ 与 $y$ 的角色，对称地立得 $h(y) - h(x) \le L|x - y|$！合并即得 $|h(x) - h(y)| \le \max(L_f, L_g)|x - y|$！
  - *(推论：常函数 $0$ 是 $0$-Lipschitz，恒等函数 $x$ 是 $1$-Lipschitz，故截断函数 $\max(0, x)$ 与绝对值 $|x| = \max(x, -x)$ 都是 **$1$-Lipschitz 连续**的！)*
- **证（4）有界乘积**：加减交叉项 $f(x)g(y)$（同第 05 章数列乘积证明！）：
  $$\begin{aligned}
  |f(x)g(x) - f(y)g(y)|
  &= \bigl|f(x)(g(x) - g(y)) + g(y)(f(x) - f(y))\bigr| \\
  &\le |f(x)|\,|g(x) - g(y)| + |g(y)|\,|f(x) - f(y)| \\
  &\le (M_f L_g + M_g L_f)|x - y| \qquad \blacksquare
  \end{aligned}$$

> 💡 **论文高频符号与“连续模”大一统速查**：
> 1. $C(D)$ 或 $C^0(D)$：$D$ 上全体连续函数；$C_b(D)$：有界连续函数；$C^{0,\alpha}(D)$：$\alpha$-Hölder 连续函数；$\mathrm{Lip}(f)$ 或 $\|f\|_{\mathrm{Lip}}$：最佳 Lipschitz 常数。
> 2. **连续模（Modulus of Continuity）**：科研论文常定义 $\displaystyle \omega_f(\delta) := \sup_{\substack{x,y \in D \\ |x-y| \le \delta}} |f(x) - f(y)|$（输入差不超过 $\delta$ 时输出最大可能差值）。用这一把标尺，本章三大正则性瞬间浓缩为三行诗：
>    - $f$ **一致连续** $\iff \displaystyle \lim_{\delta \to 0^+} \omega_f(\delta) = 0$；
>    - $f$ **$\alpha$-Hölder 连续** $\iff \omega_f(\delta) \le C \delta^\alpha$（$\omega_f(\delta) = O(\delta^\alpha)$）；
>    - $f$ **$L$-Lipschitz 连续** $\iff \omega_f(\delta) \le L \delta$（$\omega_f(\delta) = O(\delta)$）！

---

## 5. 经典手算例题精讲

### 例题 6.1（非线性函数 $\varepsilon$-$\delta$ 严格证明——招牌“预截断 $\delta \le 1$ 技巧”）
**题目**：严格用函数极限的 $\varepsilon$-$\delta$ 定义（定义 6.1）证明 $\displaystyle \lim_{x \to 2} x^3 = 8$。

**完整手推解答**：
1. **草稿分析（分解因式 + 锁死浮动因子）**：
   我们需要控制 $|x^3 - 8| = |x - 2|\cdot |x^2 + 2x + 4|$。
   痛点在于因子 $|x^2 + 2x + 4|$ 会随 $x$ 变化，不能直接把 $\delta$ 写成含 $x$ 的式子（$\delta$ 只能依赖 $\varepsilon$，绝不能依赖 $x$！）。
   **破局神技**：先人为加一道预限制 **$\delta \le 1$**！一旦 $|x - 2| < 1$，就有 $1 < x < 3$，于是浮动因子立刻被钉死一个纯数字上界：
   $$|x^2 + 2x + 4| < 3^2 + 2 \cdot 3 + 4 = 19$$
   此时 $|x^3 - 8| < 19|x - 2|$，只需再要求 $|x - 2| < \frac{\varepsilon}{19}$ 即可！
2. **正式无跳步证明**：
   - 任给 $\varepsilon > 0$。取 **$\delta := \min\left\{1,\; \dfrac{\varepsilon}{19}\right\} > 0$**。
   - 对任意满足 $0 < |x - 2| < \delta$ 的实数 $x$：
     - 一方面 $|x - 2| < \delta \le 1 \implies 1 < x < 3 \implies 0 < x^2 + 2x + 4 < 9 + 6 + 4 = 19$；
     - 另一方面 $|x - 2| < \delta \le \dfrac{\varepsilon}{19}$。
   - 两式相乘得：
     $$|x^3 - 8| = |x - 2|\cdot|x^2 + 2x + 4| < \frac{\varepsilon}{19} \cdot 19 = \varepsilon$$
   - 由定义 6.1，严格证得 $\lim_{x \to 2} x^3 = 8$！$\blacksquare$

---

### 例题 6.2（介值定理的构造神技——“圆周对径点等温定理”一维原型）
**题目**：设函数 $f : [0, 1] \to \mathbb{R}$ 连续，且满足首尾相接条件 **$f(0) = f(1)$**。严格证明：必定存在至少一点 $c \in \left[0, \frac{1}{2}\right]$，使得：
$$f\left(c + \frac{1}{2}\right) = f(c)$$
*(直观想象：把 $[0, 1]$ 粘成赤道圆周，气温连续分布，则赤道上必存在一对正好隔半圈的对径点，此刻温度分毫不差完全相等！)*

**完整手推解答**：
1. **构造差值辅助函数**：在闭区间 $\left[0, \frac{1}{2}\right]$ 上定义函数
   $$g(x) := f\left(x + \frac{1}{2}\right) - f(x)$$
   因为 $x \mapsto x + \frac{1}{2}$ 连续且把 $[0, \frac{1}{2}]$ 映入 $[0, 1]$，由复合与差值连续性（定理 6.3），$g \in C\left(\left[0, \frac{1}{2}\right]\right)$！
2. **计算两端点值（发现惊人的相反数对称！）**：
   $$g(0) = f\left(\frac{1}{2}\right) - f(0), \qquad g\left(\frac{1}{2}\right) = f(1) - f\left(\frac{1}{2}\right)$$
   代入已知条件 $f(1) = f(0)$，立得：
   $$g\left(\frac{1}{2}\right) = f(0) - f\left(\frac{1}{2}\right) = -g(0)$$
3. **分两种情况用 Bolzano 零点定理收官**：
   - **情形 1**：若 $g(0) = 0$，则直接取 $c := 0 \in [0, \frac{1}{2}]$，已有 $f(\frac{1}{2}) = f(0)$，命题成立！
   - **情形 2**：若 $g(0) \neq 0$，则两端点乘积 $g(0) \cdot g\left(\frac{1}{2}\right) = -\bigl(g(0)\bigr)^2 < 0$，严格异号！
     由 **Bolzano 零点存在定理（定理 6.6（1））**，必存在 $c \in \left(0, \frac{1}{2}\right)$ 使得 $g(c) = 0 \iff f\left(c + \frac{1}{2}\right) = f(c)$！$\blacksquare$

---

### 例题 6.3（纯代数零导数判定 Lipschitz 连续与最佳常数 $\mathrm{Lip}(f)$）
**题目**：在不借助任何导数工具的前提下，严格证明以下两个函数在全实轴 $\mathbb{R}$ 上都是 **$1$-Lipschitz 连续**的，并精确证明它们的最佳常数均为 $\mathrm{Lip} = 1$：
1. $f(x) = \sin x$；
2. $h(x) = \dfrac{x}{1 + |x|}$。

**完整手推解答**：
1. **证明 $f(x) = \sin x$ 的 $\mathrm{Lip}(\sin) = 1$**：
   - **证上界 $\mathrm{Lip}(\sin) \le 1$**：任取 $x, y \in \mathbb{R}$，利用第 04 章三角和差化积公式 $\sin x - \sin y = 2\cos\frac{x+y}{2}\sin\frac{x-y}{2}$，再结合 $|\cos u| \le 1$ 与第 4.1 节已严格证出的 $|\sin t| \le |t|$：
     $$|\sin x - \sin y| = 2\left|\cos\frac{x + y}{2}\right|\cdot\left|\sin\frac{x - y}{2}\right| \le 2 \cdot 1 \cdot \left|\frac{x - y}{2}\right| = |x - y|$$
     因此 $\mathrm{Lip}(\sin) \le 1$！
   - **证紧致性 $\mathrm{Lip}(\sin) \ge 1$**：令 $y = 0,\; x \neq 0$，由最佳常数定义对一切 $x \neq 0$ 有 $\mathrm{Lip}(\sin) \ge \frac{|\sin x - \sin 0|}{|x - 0|} = \left|\frac{\sin x}{x}\right|$。令 $x \to 0$，由定理 6.2（4）$\lim_{x\to 0}\frac{\sin x}{x} = 1$ 及保序性，立得 $\mathrm{Lip}(\sin) \ge 1$！合并得 **$\mathrm{Lip}(\sin) = 1$**！
2. **证明 $h(x) = \dfrac{x}{1 + |x|}$ 的 $\mathrm{Lip}(h) = 1$**：
   - **证上界 $\mathrm{Lip}(h) \le 1$**：任取 $x, y \in \mathbb{R}$，按 $x, y$ 是否同号分两类讨论：
     - **情形 1（$xy \ge 0$，即同号或至少一个为 $0$）**：此时必有 $x|y| = y|x|$（若皆 $\ge 0$ 两边均为 $xy$；若皆 $\le 0$ 两边均为 $-xy$）。直接通分相减：
       $$|h(x) - h(y)| = \left|\frac{x(1 + |y|) - y(1 + |x|)}{(1 + |x|)(1 + |y|)}\right| = \frac{|(x - y) + (x|y| - y|x|)|}{(1 + |x|)(1 + |y|)} = \frac{|x - y|}{(1 + |x|)(1 + |y|)} \le |x - y|$$
       （最后一步因为分母 $(1 + |x|)(1 + |y|) \ge 1$！）
     - **情形 2（$xy < 0$，即一正一负）**：此时 $h(x)$ 与 $h(y)$ 也严格一正一负，且 $|x - y| = |x| + |y|$！于是：
       $$|h(x) - h(y)| = |h(x)| + |h(y)| = \frac{|x|}{1 + |x|} + \frac{|y|}{1 + |y|} \le |x| + |y| = |x - y|$$
     综合两种情形，对一切 $x, y \in \mathbb{R}$ 恒有 $|h(x) - h(y)| \le |x - y|$，故 $\mathrm{Lip}(h) \le 1$！
   - **证紧致性 $\mathrm{Lip}(h) \ge 1$**：取 $y = 0,\; x > 0$，有 $\mathrm{Lip}(h) \ge \frac{|h(x) - h(0)|}{|x - 0|} = \frac{1}{1 + x}$。令 $x \to 0^+$，右侧趋于 $1$，由保序性立得 $\mathrm{Lip}(h) \ge 1$！合并得 **$\mathrm{Lip}(h) = 1$**！$\blacksquare$

---

## 6. Python 可视化与数值/符号验证

本节配套脚本 [`scripts/ch06_limits_continuity_lipschitz.py`](../scripts/ch06_limits_continuity_lipschitz.py) 已在 `mathexpert` 环境中实测运行，输出两张高清直觉对比图，并用 `SymPy`、`NumPy` 与 `SciPy` 全面检验了经典函数极限、跳跃/震荡间断、基于 IVT 的二分法求根、非一致连续数列对构造，以及 Lipschitz / $\frac{1}{2}$-Hölder / 非 Hölder 函数的割线斜率与比值行为。

![第 06 章核心直觉（一）：ε-δ 去心邻域通道与闭区间连续函数的三大基石定理](../assets/ch06_epsilon_delta_and_ivt_evt.png)

![第 06 章核心直觉（二）：一致连续的窗口门槛与 Lipschitz 双锥正则性阶梯](../assets/ch06_uniform_holder_lipschitz.png)

**脚本终端符号/数值验证实跑摘要**：
```text
[1] SymPy 函数极限、单侧跳跃与震荡极限符号验证:
    lim_(x->0) sin(x)/x           = 1
    lim_(x->0) (1 - cos x)/x^2    = 1/2
    lim_(x->0) (1 + x)^(1/x)      = E
    跳跃间断 1/(1+e^(-1/x)):  右极限 = 1,  左极限 = 0  (左右不等 => 极限不存在)
    夹逼可去 x*sin(1/x) (x->0)    = 0
    震荡间断 sin(1/x)   (x->0)    = AccumBounds(-1, 1)  (在 [-1, 1] 间无限震荡，无极限)

[2] 介值定理（IVT）二分法验证方程 x^3 + x - 1 = 0 在 [0, 1] 上的唯一根:
    二分法 (44 步) = 0.6823278038281,  SciPy brentq = 0.6823278038280,  误差 = 3.97e-14
    EVT 闭区间 [0, 3] 多项式最值: 全局最大 f(3.0000) = 0.8500, 全局最小 f(2.1483) = -0.8346

[3] 非一致连续反例检验（|x_n - y_n| -> 0 但 |f(x_n) - f(y_n)| 永不归零）:
    n=  10 | 1/x 在 (0,1): Δx=9.09e-03, Δf=1.0000 | x^2 在 R: Δx=1.00e-01, Δf=2.010000
    n= 100 | 1/x 在 (0,1): Δx=9.90e-05, Δf=1.0000 | x^2 在 R: Δx=1.00e-02, Δf=2.000100
    n=1000 | 1/x 在 (0,1): Δx=9.99e-07, Δf=1.0000 | x^2 在 R: Δx=1.00e-03, Δf=2.000001

[4] Lipschitz 与 Hölder 正则性等级数值检验:
    sin(x) 在 R 上的最大割线斜率近似           = 0.99999832  (理论 Lipschitz 常数 L* = 1.00000000)
    Logistic 1/(1+e^-x) 最大割线斜率近似       = 0.24999925  (理论 Lipschitz 常数 L* = 0.25000000)
    √x 在原点割线斜率 |√h - 0|/h (h=10^-2..-8) = [10.0, 100.0, 1000.0, 10000.0]  -> +∞ (非 Lipschitz!)
    √x 的 1/2-Hölder 比值 |√h - 0|/h^(1/2)     = [1.0, 1.0, 1.0, 1.0]  <= 1.0 (1/2-Hölder!)
    -1/ln(x) 对 α=0.1 的 Hölder 比值 (x=10^-4..-32) = ['0.27', '0.34', '1.08', '21.51'] -> +∞ (非任何 α-Hölder!)
```

### 完整可运行 Python 源码（`scripts/ch06_limits_continuity_lipschitz.py`）

```python
"""
第 06 章配套脚本：ε-δ 函数极限通道与去心邻域、闭区间连续函数三大定理（IVT/EVT）、
连续 vs 一致连续的窗口压扁对比、以及 Lipschitz 几何双锥 vs Hölder 连续可视化与符号/数值验证。
"""

import math
import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import sympy as sp
from scipy import optimize

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
ED_X0 = 1.5                # 图 1 左图：考察函数极限的中心点 x_0
ED_EPS = 0.70              # 图 1 左图：审稿人给定的目标纵轴误差半径 ε
ED_JUMP_VAL = 1.05         # 图 1 左图：人为把 f(x_0) 的取值改掉，以演示去心邻域不看中心点！
UNIF_EPS = 0.45            # 图 2 左图：对 f(x) = 1/x 固定的统一纵轴误差半径 ε
UNIF_X1 = 1.45             # 图 2 左图：平缓处的测试点 x_1
UNIF_X2 = 0.52             # 图 2 左图：陡峭处的测试点 x_2
CONE_SLOPE_L = 1.5         # 图 2 右图：测试双锥斜率 L（|y| <= L|x| 为允许区，|y| > L|x| 为禁止区）
# ==============================================================================


def _poly_ivt_evt(x: np.ndarray | float) -> np.ndarray | float:
    """图 1 右图所用的闭区间连续测试多项式 f(x) = 0.75x^3 - 3.15x^2 + 3.15x - 0.50。"""
    return 0.75 * x ** 3 - 3.15 * x ** 2 + 3.15 * x - 0.50


def _bisection_ivt(func, a: float, b: float, tol: float = 1e-13, max_iter: int = 100) -> tuple[float, int]:
    """完全基于 Bolzano 介值定理（IVT）的二分法求根实现。"""
    fa, fb = func(a), func(b)
    if fa * fb > 0:
        raise ValueError("区间两端点函数值同号，不满足 Bolzano 零点存在定理条件！")
    for step in range(1, max_iter + 1):
        mid = 0.5 * (a + b)
        fmid = func(mid)
        if abs(fmid) == 0.0 or 0.5 * (b - a) < tol:
            return mid, step
        if fa * fmid < 0:
            b, fb = mid, fmid
        else:
            a, fa = mid, fmid
    return 0.5 * (a + b), max_iter


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 06 章核心极限、介值/最值定理、一致连续性与 Lipschitz/Hölder 连续的符号与数值验证。"""
    print("=" * 76)
    print("第 06 章核心数学命题：SymPy 符号与 NumPy / SciPy 数值验证")
    print("=" * 76)

    # 1. SymPy 符号极限与单侧极限 / 震荡极限验证
    x = sp.symbols("x", real=True)
    lim_sinc = sp.limit(sp.sin(x) / x, x, 0)
    lim_cos = sp.limit((1 - sp.cos(x)) / x ** 2, x, 0)
    lim_e = sp.limit((1 + x) ** (1 / x), x, 0)
    lim_jump_r = sp.limit(1 / (1 + sp.exp(-1 / x)), x, 0, dir="+")
    lim_jump_l = sp.limit(1 / (1 + sp.exp(-1 / x)), x, 0, dir="-")
    lim_squeeze = sp.limit(x * sp.sin(1 / x), x, 0)
    lim_osc = sp.limit(sp.sin(1 / x), x, 0)

    print("[1] SymPy 函数极限、单侧跳跃与震荡极限符号验证:")
    print(f"    lim_(x->0) sin(x)/x           = {lim_sinc}")
    print(f"    lim_(x->0) (1 - cos x)/x^2    = {lim_cos}")
    print(f"    lim_(x->0) (1 + x)^(1/x)      = {lim_e}")
    print(f"    跳跃间断 1/(1+e^(-1/x)):  右极限 = {lim_jump_r},  左极限 = {lim_jump_l}  (左右不等 => 极限不存在)")
    print(f"    夹逼可去 x*sin(1/x) (x->0)    = {lim_squeeze}")
    print(f"    震荡间断 sin(1/x)   (x->0)    = {lim_osc}  (在 [-1, 1] 间无限震荡，无极限)")

    # 2. 介值定理二分法求根与最值定理数值验证
    g_root = lambda t: t ** 3 + t - 1.0
    root_bisect, steps = _bisection_ivt(g_root, 0.0, 1.0, tol=1e-13)
    root_brent = optimize.brentq(g_root, 0.0, 1.0, xtol=1e-15)
    print("\n[2] 介值定理（IVT）二分法验证方程 x^3 + x - 1 = 0 在 [0, 1] 上的唯一根:")
    print(f"    二分法 ({steps} 步) = {root_bisect:.13f},  SciPy brentq = {root_brent:.13f},  误差 = {abs(root_bisect - root_brent):.2e}")

    res_max = optimize.minimize_scalar(lambda t: -_poly_ivt_evt(t), bounds=(0.0, 3.0), method="bounded")
    res_min = optimize.minimize_scalar(lambda t: _poly_ivt_evt(t), bounds=(0.0, 3.0), method="bounded")
    x_cand = np.array([0.0, 3.0, res_max.x, res_min.x])
    y_cand = _poly_ivt_evt(x_cand)
    i_max, i_min = int(np.argmax(y_cand)), int(np.argmin(y_cand))
    print(f"    EVT 闭区间 [0, 3] 多项式最值: 全局最大 f({x_cand[i_max]:.4f}) = {y_cand[i_max]:.4f}, "
          f"全局最小 f({x_cand[i_min]:.4f}) = {y_cand[i_min]:.4f}")

    # 3. 破坏一致连续性的显式靠近数列对验证
    print("\n[3] 非一致连续反例检验（|x_n - y_n| -> 0 但 |f(x_n) - f(y_n)| 永不归零）:")
    for n in [10, 100, 1000]:
        dx_inv = abs(1.0 / n - 1.0 / (n + 1))
        df_inv = abs(n - (n + 1))
        dx_sq = abs((n + 1.0 / n) - n)
        df_sq = abs((n + 1.0 / n) ** 2 - n ** 2)
        print(f"    n={n:>4d} | 1/x 在 (0,1): Δx={dx_inv:.2e}, Δf={df_inv:.4f} | "
              f"x^2 在 R: Δx={dx_sq:.2e}, Δf={df_sq:.6f}")

    # 4. Lipschitz 常数、1/2-Hölder 常数与“一致连续但非任何 α-Hölder”反例检验
    print("\n[4] Lipschitz 与 Hölder 正则性等级数值检验:")
    xs = np.linspace(-6.0, 6.0, 2001)
    sin_slopes = np.abs(np.diff(np.sin(xs)) / np.diff(xs))
    sig = 1.0 / (1.0 + np.exp(-xs))
    sig_slopes = np.abs(np.diff(sig) / np.diff(xs))
    print(f"    sin(x) 在 R 上的最大割线斜率近似           = {sin_slopes.max():.8f}  (理论 Lipschitz 常数 L* = 1.00000000)")
    print(f"    Logistic 1/(1+e^-x) 最大割线斜率近似       = {sig_slopes.max():.8f}  (理论 Lipschitz 常数 L* = 0.25000000)")

    hs = np.array([1e-2, 1e-4, 1e-6, 1e-8])
    lip_ratios = np.sqrt(hs) / hs
    holder_ratios = np.sqrt(hs) / (hs ** 0.5)
    print(f"    √x 在原点割线斜率 |√h - 0|/h (h=10^-2..-8) = {[round(float(v), 1) for v in lip_ratios]}  -> +∞ (非 Lipschitz!)")
    print(f"    √x 的 1/2-Hölder 比值 |√h - 0|/h^(1/2)     = {[round(float(v), 4) for v in holder_ratios]}  <= 1.0 (1/2-Hölder!)")

    alpha_test = 0.1
    xs_log = np.array([1e-4, 1e-8, 1e-16, 1e-32])
    non_holder_ratios = (-1.0 / np.log(xs_log)) / (xs_log ** alpha_test)
    print(f"    -1/ln(x) 对 α={alpha_test} 的 Hölder 比值 (x=10^-4..-32) = {[f'{v:.2f}' for v in non_holder_ratios]} -> +∞ (非任何 α-Hölder!)")
    print("=" * 76)


def plot_epsilon_delta_and_ivt_evt() -> None:
    """绘制图 1：ε-δ 矩形锁死通道（含去心邻域） + 闭区间连续函数 IVT / EVT 全景。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 5.9))

    # 左图：ε-δ 矩形锁死通道与去心邻域
    f_curve = lambda t: 0.5 * t ** 2 + 0.5
    L_val = f_curve(ED_X0)
    x_right = math.sqrt(2.0 * (L_val + ED_EPS - 0.5))
    x_left = math.sqrt(max(0.0, 2.0 * (L_val - ED_EPS - 0.5)))
    delta = min(x_right - ED_X0, ED_X0 - x_left)

    xs = np.linspace(0.1, 2.55, 400)
    ys = f_curve(xs)

    ax1.axhspan(L_val - ED_EPS, L_val + ED_EPS, color=PALETTE["orange"], alpha=0.12,
                label=rf"目标误差带 $L \pm \varepsilon$（$\varepsilon = {ED_EPS:.2f}$）")
    ax1.axvspan(ED_X0 - delta, ED_X0 + delta, color=PALETTE["green"], alpha=0.13,
                label=rf"去心邻域控制窗 $0 < |x - x_0| < \delta$（$\delta \approx {delta:.2f}$）")

    rect_x = [ED_X0 - delta, ED_X0 + delta, ED_X0 + delta, ED_X0 - delta, ED_X0 - delta]
    rect_y = [L_val - ED_EPS, L_val - ED_EPS, L_val + ED_EPS, L_val + ED_EPS, L_val - ED_EPS]
    ax1.plot(rect_x, rect_y, color=PALETTE["green"], linewidth=2.2, linestyle="-", zorder=5,
             label=r"$\varepsilon$-$\delta$ 锁死矩形：曲线必从此盒左右穿出")

    ax1.axhline(L_val, color=PALETTE["dark"], linestyle=":", linewidth=1.2, alpha=0.7)
    ax1.axvline(ED_X0, color=PALETTE["dark"], linestyle=":", linewidth=1.2, alpha=0.7)
    ax1.axhline(L_val + ED_EPS, color=PALETTE["orange"], linestyle="--", linewidth=1.1, alpha=0.8)
    ax1.axhline(L_val - ED_EPS, color=PALETTE["orange"], linestyle="--", linewidth=1.1, alpha=0.8)
    ax1.axvline(ED_X0 - delta, color=PALETTE["green"], linestyle="--", linewidth=1.1, alpha=0.8)
    ax1.axvline(ED_X0 + delta, color=PALETTE["green"], linestyle="--", linewidth=1.1, alpha=0.8)

    mask_in = (xs > ED_X0 - delta) & (xs < ED_X0 + delta)
    ax1.plot(xs, ys, color=PALETTE["blue"], linewidth=2.3, zorder=4, label=r"$f(x) = \frac{1}{2}x^2 + \frac{1}{2}$（$x \neq x_0$）")
    ax1.plot(xs[mask_in], ys[mask_in], color=PALETTE["green"], linewidth=3.4, zorder=6)

    ax1.scatter([ED_X0], [L_val], facecolor="white", edgecolor=PALETTE["blue"], s=95, linewidth=2.3, zorder=8)
    ax1.scatter([ED_X0], [ED_JUMP_VAL], color=PALETTE["red"], s=78, zorder=9,
                label=rf"孤立取值 $f(x_0) = {ED_JUMP_VAL:.2f} \neq L$（可去间断）")

    ax1.annotate(rf"空心圆 $(x_0, L) = ({ED_X0:.1f},\; {L_val:.3f})$" + "\n" +
                 r"去心邻域 $0 < |x - x_0| < \delta$ 自动避开 $x_0$！" + "\n" +
                 r"故极限仍严格为 $L$，不受 $f(x_0)$ 干扰",
                 xy=(ED_X0 - 0.04, L_val + 0.03), xytext=(0.15, 2.02),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.5),
                 fontsize=8.3, color=PALETTE["dark"], linespacing=1.38,
                 bbox=dict(boxstyle="round,pad=0.28", facecolor="#f2f7fd", edgecolor=PALETTE["blue"], alpha=0.95))
    ax1.annotate(r"$f(x_0)$ 跳到此处：" + "\n" + r"$\lim_{x\to x_0} f(x) = L$ 仍存在，" + "\n" + r"但 $f$ 在 $x_0$ 处不连续！",
                 xy=(ED_X0 + 0.03, ED_JUMP_VAL - 0.03), xytext=(1.68, 0.35),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.5),
                 fontsize=8.3, color=PALETTE["red"], linespacing=1.38,
                 bbox=dict(boxstyle="round,pad=0.28", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.95))

    ax1.set_xlim(0.1, 2.55)
    ax1.set_ylim(0.15, 3.85)
    ax1.set_xlabel("自变量 $x$")
    ax1.set_ylabel("函数值 $f(x)$")
    ax1.set_title(r"$\varepsilon$-$\delta$ 极限的几何图像与“去心邻域”的深意", fontsize=11.3, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=7.6, framealpha=0.95)

    # 右图：闭区间 [0, 3] 上连续函数的最值定理 (EVT) 与介值定理 (IVT)
    a, b = 0.0, 3.0
    t_grid = np.linspace(a, b, 500)
    y_grid = _poly_ivt_evt(t_grid)

    res_loc_max = optimize.minimize_scalar(lambda t: -_poly_ivt_evt(t), bounds=(a, 2.0), method="bounded")
    res_loc_min = optimize.minimize_scalar(lambda t: _poly_ivt_evt(t), bounds=(1.0, b), method="bounded")
    cands = [a, b, res_loc_max.x, res_loc_min.x]
    vals = [_poly_ivt_evt(c) for c in cands]
    x_max, y_max = cands[int(np.argmax(vals))], max(vals)
    x_min, y_min = cands[int(np.argmin(vals))], min(vals)

    roots = []
    for i in range(len(t_grid) - 1):
        if y_grid[i] * y_grid[i + 1] <= 0:
            r, _ = _bisection_ivt(_poly_ivt_evt, float(t_grid[i]), float(t_grid[i + 1]))
            roots.append(r)

    ax2.axhspan(y_min, y_max, color=PALETTE["teal"], alpha=0.09,
                label=rf"值域恰为闭区间 $[m, M] = [{y_min:.2f},\; {y_max:.2f}]$")
    ax2.axhline(0.0, color=PALETTE["dark"], linewidth=1.2, alpha=0.8)
    ax2.axhline(y_max, color=PALETTE["purple"], linestyle="--", linewidth=1.3, alpha=0.85)
    ax2.axhline(y_min, color=PALETTE["orange"], linestyle="--", linewidth=1.3, alpha=0.85)
    ax2.axvline(a, color=PALETTE["gray"], linestyle=":", linewidth=1.2)
    ax2.axvline(b, color=PALETTE["gray"], linestyle=":", linewidth=1.2)

    ax2.plot(t_grid, y_grid, color=PALETTE["blue"], linewidth=2.6, zorder=4,
             label=r"$f \in C[0, 3]$（闭区间上连续）")
    ax2.scatter([a, b], [_poly_ivt_evt(a), _poly_ivt_evt(b)], color=PALETTE["dark"], s=62, zorder=6)
    ax2.scatter([x_max], [y_max], color=PALETTE["purple"], s=100, marker="^", zorder=8,
                label=rf"EVT 全局最大：$M = f({x_max:.2f}) = {y_max:.2f}$")
    ax2.scatter([x_min], [y_min], color=PALETTE["orange"], s=100, marker="v", zorder=8,
                label=rf"EVT 全局最小：$m = f({x_min:.2f}) = {y_min:.2f}$")
    ax2.scatter(roots, [0.0] * len(roots), color=PALETTE["red"], s=82, zorder=9,
                label=rf"IVT 零点：$f(c) = 0$（共 {len(roots)} 处穿轴）")

    k_mid = -0.25
    ax2.axhline(k_mid, color=PALETTE["green"], linestyle="-.", linewidth=1.35, alpha=0.85)
    ax2.text(0.18, k_mid - 0.14, r"任意介值 $y_0 \in [m, M]$ 必被命中", fontsize=8.2,
             color=PALETTE["green"], fontweight="bold",
             bbox=dict(facecolor="white", edgecolor="none", pad=1.2, alpha=0.85))

    ax2.annotate(rf"边界点即全局最大！" + "\n" + rf"$M = f(3) = {y_max:.2f}$" + "\n" + r"（开区间 $(0, 3)$ 会丢掉它！）",
                 xy=(x_max - 0.03, y_max + 0.03), xytext=(1.75, 1.18),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["purple"], lw=1.5),
                 fontsize=8.3, color=PALETTE["purple"], fontweight="bold", linespacing=1.35,
                 bbox=dict(boxstyle="round,pad=0.28", facecolor="#f8f3fc", edgecolor=PALETTE["purple"], alpha=0.95))
    ax2.annotate(rf"内部谷底即全局最小" + "\n" + rf"$m = f({x_min:.2f}) = {y_min:.2f}$",
                 xy=(x_min - 0.04, y_min - 0.02), xytext=(0.42, -1.16),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.5),
                 fontsize=8.3, color=PALETTE["orange"], fontweight="bold", linespacing=1.35,
                 bbox=dict(boxstyle="round,pad=0.26", facecolor="#fff8ee", edgecolor=PALETTE["orange"], alpha=0.95))
    ax2.annotate(rf"Bolzano 零点 $c_1 \approx {roots[0]:.2f}$" + "\n" + r"（$f(0)<0<f(3)$，必穿轴）",
                 xy=(roots[0] + 0.02, 0.04), xytext=(0.88, 0.56),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.5),
                 fontsize=8.2, color=PALETTE["red"], fontweight="bold", linespacing=1.35,
                 bbox=dict(boxstyle="round,pad=0.26", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.95))

    ax2.set_xlim(-0.18, 3.18)
    ax2.set_ylim(-1.32, 1.88)
    ax2.set_xlabel("闭区间 $x \\in [0, 3]$")
    ax2.set_ylabel("函数值 $f(x)$")
    ax2.set_title("闭区间连续函数三大定理全景：有界、必达最值（EVT）与介值（IVT）", fontsize=11.0, fontweight="bold")
    ax2.legend(loc="upper left", fontsize=7.6, framealpha=0.95)

    fig.suptitle("第 06 章核心直觉（一）：ε-δ 去心邻域通道与闭区间连续函数的三大基石定理", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch06_epsilon_delta_and_ivt_evt.png")
    plt.close(fig)


def plot_uniform_holder_lipschitz() -> None:
    """绘制图 2：连续 vs 一致连续窗口压扁对比 + Lipschitz 双锥约束 vs 1/2-Hölder 刺穿双锥。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 5.9))

    # 左图：f(x) = 1/x 在 (0, 2.2] 上连续但非一致连续
    xs = np.linspace(0.24, 2.35, 500)
    ys = 1.0 / xs
    ax1.plot(xs, ys, color=PALETTE["blue"], linewidth=2.5, zorder=4, label=r"$f(x) = \frac{1}{x}$（在 $(0, +\infty)$ 处处连续）")

    def _max_delta_inv(x0: float, eps: float) -> float:
        y0 = 1.0 / x0
        return min(x0 - 1.0 / (y0 + eps), 1.0 / max(1e-6, y0 - eps) - x0)

    d1, d2 = _max_delta_inv(UNIF_X1, UNIF_EPS), _max_delta_inv(UNIF_X2, UNIF_EPS)
    y1, y2 = 1.0 / UNIF_X1, 1.0 / UNIF_X2

    for x0, y0, d, col, lbl in [
        (UNIF_X1, y1, d1, PALETTE["green"], rf"平缓处 $x_1 = {UNIF_X1:.2f}$：同 $\varepsilon = {UNIF_EPS:.2f}$ 容忍宽窗 $\delta_1 \approx {d1:.2f}$"),
        (UNIF_X2, y2, d2, PALETTE["red"], rf"陡峭处 $x_2 = {UNIF_X2:.2f}$：同 $\varepsilon = {UNIF_EPS:.2f}$ 被压成窄窗 $\delta_2 \approx {d2:.3f}$"),
    ]:
        ax1.fill_between([x0 - d, x0 + d], y0 - UNIF_EPS, y0 + UNIF_EPS, color=col, alpha=0.18, zorder=3)
        rx = [x0 - d, x0 + d, x0 + d, x0 - d, x0 - d]
        ry = [y0 - UNIF_EPS, y0 - UNIF_EPS, y0 + UNIF_EPS, y0 + UNIF_EPS, y0 - UNIF_EPS]
        ax1.plot(rx, ry, color=col, linewidth=2.0, zorder=6, label=lbl)
        ax1.scatter([x0], [y0], color=col, s=62, zorder=7)
        ax1.annotate("", xy=(x0 + d, 0.14), xytext=(x0 - d, 0.14), arrowprops=dict(arrowstyle="<->", color=col, lw=2.0))
        ax1.plot([x0 - d, x0 - d], [0.14, y0 - UNIF_EPS], color=col, linestyle=":", linewidth=1.1, alpha=0.75)
        ax1.plot([x0 + d, x0 + d], [0.14, y0 - UNIF_EPS], color=col, linestyle=":", linewidth=1.1, alpha=0.75)

    ax1.text(UNIF_X1, 0.24, rf"$2\delta_1 \approx {2*d1:.2f}$", ha="center", va="bottom",
             fontsize=8.6, color=PALETTE["green"], fontweight="bold")
    ax1.text(UNIF_X2, 0.24, rf"$2\delta_2 \approx {2*d2:.2f}$", ha="center", va="bottom",
             fontsize=8.6, color=PALETTE["red"], fontweight="bold",
             bbox=dict(facecolor="white", edgecolor="none", pad=1.0, alpha=0.88))

    ax1.annotate(r"越靠近 $0^+$，曲线越近乎竖直！" + "\n" +
                 rf"相同纵轴误差 $\varepsilon = {UNIF_EPS:.2f}$，" + "\n" +
                 r"所需 $\delta(x_0, \varepsilon) \approx \varepsilon x_0^2 \to 0$，" + "\n" +
                 r"不存在全局统一的 $\delta(\varepsilon) > 0$！" + "\n" +
                 r"$\Rightarrow$ 在 $(0, 1)$ 上非一致连续",
                 xy=(UNIF_X2 + d2, y2 + 0.15), xytext=(1.02, 2.38),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.6),
                 fontsize=8.4, color=PALETTE["dark"], linespacing=1.40,
                 bbox=dict(boxstyle="round,pad=0.32", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.95))

    ax1.set_xlim(0.05, 2.35)
    ax1.set_ylim(0.0, 4.15)
    ax1.set_xlabel("自变量 $x$")
    ax1.set_ylabel(r"函数值 $f(x) = 1/x$")
    ax1.set_title(r"逐点连续 vs 一致连续：为何 $1/x$ 在 $(0, 1)$ 上没有全局统一 $\delta$", fontsize=11.0, fontweight="bold")
    ax1.legend(loc="upper right", fontsize=7.8, framealpha=0.95)

    # 右图：Lipschitz 双锥几何约束 vs 1/2-Hölder 刺穿双锥
    xr = np.linspace(-0.35, 1.35, 600)
    xr_pos = np.linspace(0.0, 1.35, 500)
    y_upper, y_lower = CONE_SLOPE_L * np.abs(xr), -CONE_SLOPE_L * np.abs(xr)

    ax2.fill_between(xr, y_upper, 1.65, color=PALETTE["red"], alpha=0.11,
                     label=rf"斜率 $\pm L$（$L = {CONE_SLOPE_L:.1f}$）的禁止双锥区 $|y| > L|x|$")
    ax2.fill_between(xr, -0.75, y_lower, color=PALETTE["red"], alpha=0.11)
    ax2.plot(xr, y_upper, color=PALETTE["red"], linestyle="--", linewidth=1.6, alpha=0.85)
    ax2.plot(xr, y_lower, color=PALETTE["red"], linestyle="--", linewidth=1.6, alpha=0.85)

    ax2.text(1.06, -0.45, "双锥允许区\n" + r"$|f(x) - f(0)| \leq L|x|$", ha="center", va="center",
             fontsize=8.4, color=PALETTE["green"], fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#f4fbf4", edgecolor=PALETTE["green"], alpha=0.92))

    ax2.plot(xr, np.sin(xr), color=PALETTE["blue"], linewidth=2.6, zorder=5,
             label=r"$g(x) = \sin x$（$1$-Lipschitz：永不刺入双锥禁区！）")

    x_cross, y_cross = 1.0 / (CONE_SLOPE_L ** 2), 1.0 / CONE_SLOPE_L
    mask_pierce = xr_pos <= x_cross
    ax2.plot(xr_pos, np.sqrt(xr_pos), color=PALETTE["orange"], linewidth=2.5, zorder=5,
             label=r"$h(x) = \sqrt{x}$（$\frac{1}{2}$-Hölder，但非 Lipschitz！）")
    ax2.plot(xr_pos[mask_pierce], np.sqrt(xr_pos[mask_pierce]), color=PALETTE["red"], linewidth=3.8, zorder=6,
             label=rf"刺穿禁区段 $x \in (0,\; 1/L^2) = (0,\; {x_cross:.2f})$")

    ax2.scatter([0.0], [0.0], color=PALETTE["dark"], s=65, zorder=8)
    ax2.scatter([x_cross], [y_cross], color=PALETTE["red"], s=72, edgecolor="white", linewidth=0.9, zorder=8)

    ax2.annotate(r"$\sqrt{x}$ 在原点切线竖直！" + "\n" +
                 rf"无论 $L$ 选多大，在 $x \in (0, 1/L^2)$" + "\n" +
                 r"必然刺穿禁止双锥（$\frac{\sqrt{x}}{x} = \frac{1}{\sqrt{x}} \to +\infty$）",
                 xy=(0.14, math.sqrt(0.14)), xytext=(0.48, 1.15),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.6),
                 fontsize=8.2, color=PALETTE["red"], fontweight="bold", linespacing=1.38,
                 bbox=dict(boxstyle="round,pad=0.30", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.95))
    ax2.annotate(r"$\sin x$ 处处满足 $|\sin x - \sin y| \leq 1 \cdot |x - y|$" + "\n" +
                 r"把双锥顶点滑到任意点，曲线绝不触碰禁区",
                 xy=(0.82, math.sin(0.82)), xytext=(0.25, -0.58),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.5),
                 fontsize=8.2, color=PALETTE["blue"], fontweight="bold", linespacing=1.36,
                 bbox=dict(boxstyle="round,pad=0.28", facecolor="#f2f7fd", edgecolor=PALETTE["blue"], alpha=0.95))

    ax2.axhline(0.0, color=PALETTE["gray"], linewidth=0.9, alpha=0.7)
    ax2.axvline(0.0, color=PALETTE["gray"], linewidth=0.9, alpha=0.7)
    ax2.set_xlim(-0.32, 1.35)
    ax2.set_ylim(-0.72, 1.62)
    ax2.set_xlabel("自变量 $x$")
    ax2.set_ylabel("函数值 $y$")
    ax2.set_title(r"Lipschitz 连续的几何双锥（Double Cone）本质 vs $\frac{1}{2}$-Hölder 越界", fontsize=11.0, fontweight="bold")
    ax2.legend(loc="upper left", fontsize=7.5, framealpha=0.95)

    fig.suptitle("第 06 章核心直觉（二）：一致连续的窗口门槛与 Lipschitz 双锥正则性阶梯", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch06_uniform_holder_lipschitz.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_epsilon_delta_and_ivt_evt()
    plot_uniform_holder_lipschitz()
```

---

## 7. 本章小结与分级刻意练习

### 核心脉络与 4 条记忆锚点
1. **去心邻域与 Heine 黄金桥**：$\lim_{x\to x_0} f(x) = L$ 只看去心邻域 $0 < |x - x_0| < \delta$，与 $f(x_0)$ 取值无关；通过 **Heine 归结定理**，函数极限与第 05 章数列极限彻底打通；只有当周围极限精准吻合中心取值 $\lim_{x\to x_0} f(x) = f(x_0)$ 时，函数才在 $x_0$ 处连续。
2. **闭区间 $[a, b]$ 的四件大礼**：只要 $f \in C([a, b])$，Bolzano-Weierstrass 定理与实数完备性公理便联手送出**有界性**、**必达全局最值（EVT）**、**介值/零点与一维不动点（IVT）**，以及 **Heine-Cantor 一致连续性**；记住“闭、有界、连续、连通”缺一不可。
3. **量词一换，天壤之别**：逐点连续的 $\delta(x_0, \varepsilon)$ 可以因地制宜无限压扁；**一致连续**要求全局一把尺子 $\delta(\varepsilon)$ 通用，并且必然**把柯西列映成柯西列**。
4. **正则性严格阶梯与双锥几何**：
   $$\text{常函数}\;(\alpha>1) \;\subsetneq\; \text{Lipschitz}\;(\alpha=1) \;\subsetneq\; \alpha\text{-Hölder}\;(0<\alpha<1) \;\subsetneq\; \text{一致连续} \;\subsetneq\; \text{连续}$$
   **Lipschitz 连续**就是“把斜率 $\pm L$ 的禁止双锥顶点滑到图像任意点，曲线永不刺入禁区”；且它对线性组合、复合（常数相乘 $L_f L_g$）与逐点最值 $\max/\min$ 完美封闭！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题
1. **正误辨析（假命题必须给出严格反例！）**：
   - （a）若 $f : \mathbb{R} \to \mathbb{R}$ 连续且有界，则 $f$ 必在 $\mathbb{R}$ 上一致连续；
   - （b）若 $f : (0, 1) \to \mathbb{R}$ 一致连续，则 $f$ 必在 $(0, 1)$ 上有界；
   - （c）若 $f, g : \mathbb{R} \to \mathbb{R}$ 皆为 Lipschitz 连续，则乘积函数 $f(x)g(x)$ 必为 Lipschitz 连续；
   - （d）若 $f : \mathbb{R} \to \mathbb{R}$ 满足对一切 $x, y \in \mathbb{R}$ 有 $|f(x) - f(y)| \le 5 |x - y|^{1.01}$，则 $f(2027) = f(0)$！
2. **神奇的“单点连续函数”**：构造一个定义在整条实数轴 $\mathbb{R}$ 上的函数 $f : \mathbb{R} \to \mathbb{R}$，使得它**只在 $x = 0$ 这一孤零零的一点处连续，而在所有其他实数 $x \neq 0$ 处全部不连续**！（*提示：把 Dirichlet 函数 $D(x) = \mathbf{1}_{\mathbb{Q}}(x)$ 乘以一个在 $0$ 处归零的因子！*）

#### 🟡 计算与手推证明题
3. **$\varepsilon$-$\delta$ 严格功底训练**：用严格 $\varepsilon$-$\delta$ 定义证明 $\displaystyle \lim_{x \to 3} \frac{1}{x} = \frac{1}{3}$。（*提示：先预截断 $\delta \le 1$，锁死分母下界 $x > 2$！*）
4. **介值定理的经典应用（奇数次实系数多项式必有实根！）**：设 $P(x) = a_n x^n + a_{n-1} x^{n-1} + \cdots + a_1 x + a_0$ 是任意**奇数次**实系数多项式（$n \ge 1$ 为奇数，$a_n \neq 0$）。不依赖代数基本定理，仅用本章极限与 Bolzano 零点定理，严格证明 $P(x) = 0$ 至少有一个实根！（*提示：提公因式 $a_n x^n$，证 $x \to +\infty$ 与 $x \to -\infty$ 时 $P(x)$ 必取异号！*）
5. **从局部 Lipschitz 到全局的桥梁（分段拼接与压缩不动点）**：
   - （a）证明函数 $f(x) = \sqrt{x}$ 虽然在 $[0, +\infty)$ 上不是 Lipschitz，但它在任意闭区间 $[a, +\infty)$（其中 $a > 0$）上是 **$\dfrac{1}{2\sqrt{a}}$-Lipschitz 连续**的！（*提示：分子有理化 $\sqrt{x} - \sqrt{y} = \frac{x - y}{\sqrt{x} + \sqrt{y}}$！*）
   - （b）设 $f : [0, 1] \to [0, 1]$ 是 $L$-Lipschitz 连续且 $0 \le L < 1$（压缩映射）。由推论 6.6b 它至少有一个不动点；用 2 行证明这个不动点必定**唯一**！

#### 🔵 Python 探索与验证题
6. 打开 [`scripts/ch06_limits_continuity_lipschitz.py`](../scripts/ch06_limits_continuity_lipschitz.py)，动手探索以下两个实验：
   - **实验 A（双锥刺穿临界点追踪）**：依次把顶部参数 `CONE_SLOPE_L` 从 `1.5` 改为 `3.0` 和 `5.0`，重新运行并观察图 2 右图红色刺穿段 $(0, 1/L^2)$ 如何迅速缩向原点却**永远无法彻底消失**；
   - **实验 B（用二分法求超越方程不动点）**：直接复用脚本里的 `_bisection_ivt`，求解超越方程 $\cos x = x$（即余弦函数在 $[0, 1]$ 上的唯一不动点，亦称 Dottie 数 $\approx 0.7390851332\dots$），记录达到 $10^{-13}$ 精度所需的步数，并与理论估计 $\lceil \log_2(10^{13}) \rceil = 44$ 步对照！

---

<details>
<summary><strong>点击查看全部练习的分步参考解答（请先独立思考后再展开）</strong></summary>

#### 练习 1 解答
- **（a）假！** 反例：$f(x) = \sin(x^2)$ 在 $\mathbb{R}$ 上处处连续且有界（$|f(x)| \le 1$），但随着 $x \to +\infty$ 震荡频率越来越快！取 $x_n := \sqrt{2n\pi}$ 与 $y_n := \sqrt{2n\pi + \pi/2}$，则：
  $$|x_n - y_n| = \frac{\pi / 2}{\sqrt{2n\pi + \pi/2} + \sqrt{2n\pi}} \to 0$$
  但 $|f(x_n) - f(y_n)| = |0 - 1| = 1$ 永不趋于 $0$，故非一致连续！
- **（b）真！** 两种严格证法：
  - *证法 1（直接有限覆盖）*：对 $\varepsilon = 1$，存在 $\delta > 0$ 使 $|x - y| < \delta \implies |f(x) - f(y)| < 1$。选正整数 $N > \frac{1}{\delta}$，把 $(0, 1)$ 分成 $N$ 段长度小于 $\delta$ 的小区间。对任意 $x \in (0, 1)$，经最多 $N$ 步从中心点 $x_0 = \frac{1}{2}$ 跳到 $x$，每步函数值增量严格小于 $1$，故 $|f(x)| \le |f(\frac{1}{2})| + N$，全局有界！
  - *证法 2（利用定理 6.8 保柯西列）*：假设无界，存在 $x_n \in (0, 1)$ 使 $|f(x_n)| > n$；由 BW 定理抽出收敛子列 $x_{n_k} \to c \in [0, 1]$，故 $\{x_{n_k}\}$ 是柯西列；由定理 6.8，$\{f(x_{n_k})\}$ 必为柯西列从而有界，与 $|f(x_{n_k})| > n_k \to \infty$ 矛盾！
- **（c）假！** 反例：$f(x) = x,\; g(x) = x$ 在 $\mathbb{R}$ 上皆 $1$-Lipschitz，但乘积 $f(x)g(x) = x^2$ 在 $\mathbb{R}$ 上甚至不是一致连续，更不是 Lipschitz！
- **（d）真！** 这里 Hölder 指数 $\alpha = 1.01 > 1$！由**定理 6.9（$\alpha > 1$ 坍缩定理）**，$f$ 在整条实轴 $\mathbb{R}$ 上必为常函数，因此 $f(2027) = f(0)$！

#### 练习 2 解答
构造 $f(x) := x \cdot \mathbf{1}_{\mathbb{Q}}(x) = \begin{cases} x, & x \in \mathbb{Q}, \\ 0, & x \in \mathbb{R} \setminus \mathbb{Q}. \end{cases}$
- **在 $x = 0$ 处连续**：对一切 $x \in \mathbb{R}$ 恒有 $|f(x) - f(0)| = |f(x)| \le |x|$。任给 $\varepsilon > 0$，取 $\delta = \varepsilon$，则 $|x - 0| < \delta \implies |f(x) - f(0)| \le |x| < \varepsilon$，连续！
- **在任意 $x_0 \neq 0$ 处不连续**：由有理数与无理数稠密性，存在有理数列 $q_n \to x_0$ 使 $f(q_n) = q_n \to x_0 \neq 0$，同时存在无理数列 $r_n \to x_0$ 使 $f(r_n) = 0 \to 0 \neq x_0$！由 Heine 归结定理，在 $x_0$ 处极限不存在，故必不连续！$\blacksquare$

#### 练习 3 解答
草稿：$\left|\frac{1}{x} - \frac{1}{3}\right| = \frac{|x - 3|}{3|x|}$。先预截断 $\delta \le 1$，则 $|x - 3| < 1 \implies 2 < x < 4 \implies 3|x| > 6 \implies \frac{|x - 3|}{3|x|} < \frac{|x - 3|}{6}$！
**正式证明**：任给 $\varepsilon > 0$，取 **$\delta := \min\{1,\; 6\varepsilon\} > 0$**。
对一切满足 $0 < |x - 3| < \delta$ 的实数 $x$：
- 因 $|x - 3| < \delta \le 1$，故 $2 < x < 4$，特别地 $x > 2 > 0 \implies 3|x| > 6$；
- 又 $|x - 3| < \delta \le 6\varepsilon$，故：
  $$\left|\frac{1}{x} - \frac{1}{3}\right| = \frac{|x - 3|}{3|x|} < \frac{6\varepsilon}{6} = \varepsilon$$
由定义 6.1 证毕！$\blacksquare$

#### 练习 4 解答
不妨设最高次系数 $a_n > 0$（若 $a_n < 0$，考察 $-P(x)$ 即可，零点完全相同）。对 $x \neq 0$ 提公因式：
$$P(x) = a_n x^n \left(1 + \frac{a_{n-1}}{a_n x} + \frac{a_{n-2}}{a_n x^2} + \cdots + \frac{a_0}{a_n x^n}\right) =: a_n x^n \cdot Q(x)$$
当 $|x| \to +\infty$ 时，括号内除第一项 $1$ 外其余有限项全部趋于 $0$，故 $\lim_{x \to \pm\infty} Q(x) = 1 > 0$！
由极限定义（取 $\varepsilon = \frac{1}{2}$），存在充分大的 $M > 0$，使得对一切满足 $|x| \ge M$ 的实数均有 $Q(x) > \frac{1}{2} > 0$！
现在特别取两个点 $x = M > 0$ 与 $x = -M < 0$，利用 **$n$ 为奇数**（因此 $M^n > 0$ 而 $(-M)^n = -M^n < 0$！）：
- $P(M) = a_n M^n Q(M) > \frac{1}{2} a_n M^n > 0$；
- $P(-M) = -a_n M^n Q(-M) < -\frac{1}{2} a_n M^n < 0$！
多项式 $P(x)$ 在闭区间 $[-M, M]$ 上连续且两端异号，由 **Bolzano 零点存在定理（定理 6.6（1））**，必存在 $c \in (-M, M)$ 使 $P(c) = 0$！$\blacksquare$

#### 练习 5 解答
- **（a）** 任取 $x, y \in [a, +\infty)$，因 $x \ge a > 0$ 且 $y \ge a > 0$，分母满足 $\sqrt{x} + \sqrt{y} \ge 2\sqrt{a} > 0$。分子有理化直接得：
  $$|\sqrt{x} - \sqrt{y}| = \left|\frac{(\sqrt{x} - \sqrt{y})(\sqrt{x} + \sqrt{y})}{\sqrt{x} + \sqrt{y}}\right| = \frac{|x - y|}{\sqrt{x} + \sqrt{y}} \le \frac{1}{2\sqrt{a}}|x - y|$$
  证毕！（*且令 $x, y \to a^+$ 可见 $\frac{1}{2\sqrt{a}}$ 正是最佳 Lipschitz 常数！*）
- **（b）** 假设 $x_1, x_2 \in [0, 1]$ 都是不动点，即 $f(x_1) = x_1,\; f(x_2) = x_2$。代入压缩不等式：
  $$|x_1 - x_2| = |f(x_1) - f(x_2)| \le L |x_1 - x_2| \implies (1 - L)|x_1 - x_2| \le 0$$
  因为 $1 - L > 0$ 且 $|x_1 - x_2| \ge 0$，必有 $|x_1 - x_2| = 0 \implies x_1 = x_2$！故不动点**存在且唯一**！$\blacksquare$

#### 练习 6 解答
- **实验 A**：修改 `CONE_SLOPE_L = 3.0` 时，红色刺穿段缩至 $(0, 1/9) \approx (0, 0.111)$；改为 `5.0` 时缩至 $(0, 0.04)$——只要把原点附近无限放大，$\sqrt{x}$ 总能先于任何有限斜率直线冲入禁区！
- **实验 B**：令 `g = lambda t: math.cos(t) - t`，因 $g(0) = 1 > 0$ 且 $g(1) = \cos(1) - 1 < 0$，调用 `_bisection_ivt(g, 0.0, 1.0, tol=1e-13)`，恰好经过 **`44` 步**收敛至 Dottie 数 `0.7390851332152`（因为每一步把区间精确砍半，第 $k$ 步后最大误差 $\le 2^{-k}$，解 $2^{-k} < 10^{-13} \iff k > 13 \log_2 10 \approx 43.185 \implies k = 44$ 步！）。

</details>
