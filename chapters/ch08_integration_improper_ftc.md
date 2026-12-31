# 第 08 章：一元积分学、反常积分与微积分基本定理

> **第 2 卷 · 一元微积分与实分析基础（4 / 5）**

---

## 1. 章节导读与知识坐标

- **前置依赖**：[第 02 章：映射、函数、实数完备性与上下确界](./ch02_maps_reals_sup_inf.md)（$\sup/\inf$、完备性公理与有理/无理数稠密性）、[第 03 章：求和、连乘、渐近分析与组合计数](./ch03_sums_asymptotics_combinatorics.md)（Abel 分部求和与 Stirling 近似常数 $\sqrt{2\pi}$ 伏笔！）、[第 05 章：数列极限、级数收敛与自然常数 $e$](./ch05_sequences_series_e.md)（单调有界定理、$p$-级数与 Cauchy 准则）、[第 06 章：函数极限、连续性与 Lipschitz 连续](./ch06_limits_continuity_lipschitz.md)（有界性、EVT、IVT 与 Heine-Cantor 一致连续定理）以及 [第 07 章：一元微分学、中值定理与泰勒展开](./ch07_differentiation_mvt_taylor.md)（乘积/链式法则、Lagrange 中值定理与洛必达法则）。
- **本章核心问题**：
  1. 怎样在不依赖模糊几何直觉的前提下，严格定义任意有界函数在闭区间 $[a, b]$ 下方的“有向面积”？为什么实分析教材钟爱 **Darboux 上下和双向夹逼**，又为什么处处有界的 Dirichlet 函数 $\mathbf{1}_{\mathbb{Q}}(x)$ 竟在 Riemann 意义下彻底不可积？
  2. **微分**（求局部瞬间变化率）与**积分**（求区间整体面积累加）原本是两套完全独立的运算，**微积分基本定理（FTC I & II）**究竟凭什么把它们锻造成一对精确的互逆桥梁？如果被积函数在区间内部有瑕点或原函数不连续，盲目套用牛顿-莱布尼茨公式为什么会算出“正函数积分为负”的荒唐错案？
  3. 当积分区间奔向无穷远 $[1, +\infty)$，或被积函数在端点爆炸到无穷大 $(0, 1]$ 时，**反常积分**何时收敛、何时发散？为什么分部积分不仅能推出**带积分余项的泰勒公式**，还能通过 **Wallis 乘积**正式补齐第 03 章悬而未决的 **Stirling 精确常数 $\sqrt{2\pi}$**？
- **本章知识清单**：
  - 区间分割、加细引理、**Darboux 上和 $U(f, P)$ 与下和 $L(f, P)$**、上下积分与 **Riemann 积分**严格定义；
  - **Darboux 可积充要准则**、三大可积/不可积标杆定理（**闭区间连续必可积**、**单调必可积**、Dirichlet 函数不可积并预告第 33 章 Lebesgue 积分）；
  - 定积分线性性、区间可加性、保序性、积分三角不等式、**积分版 Cauchy-Schwarz 不等式**，以及基础版与加权版**积分中值定理**；
  - **微积分基本定理（FTC I & FTC II）**完整无跳步证明（FTC I 仅需单点连续、FTC II 仅需 $f$ 可积！）与变上下限积分求导公式；
  - **换元积分法**、**分部积分法**、**带积分余项的泰勒公式**，以及 **Wallis 积分与 Wallis 乘积**（正式跨章闭环第 03 章 **Stirling 近似常数 $\sqrt{2\pi}$ 与 Robbins 上界 $e^{1/(12n)}$**！）；
  - 两类**反常积分**（无穷区间与无界瑕点）严格定义、柯西主值陷阱、**双向 $p$-积分分水岭**、比较/绝对收敛判别法与 **Dirichlet 积分 $\int_0^\infty \frac{\sin x}{x}\,dx$ 条件收敛**完整剖析。

---

## 2. 从已知出发：彻底纠正高中积分留下的三个倒置认知

高中阶段为了速算面积，往往直接把“定积分”当成“找原函数再代入上下限”来教。这种因果倒置在进入严谨分析与阅读论文时会引发三个严重错觉：

1. **倒置一：“定积分的定义就是求导的逆运算？”**
   **完全相反！** 定积分的本体定义是用无限细密的矩形上下夹逼面积，**压根不需要任何导数概念**！事实上：
   - 很多**没有原函数**的函数照样完美可积！例如阶跃函数 $f(x) = \mathbf{1}_{[0, 1]}(x)$ 在 $[-1, 1]$ 上有跳跃间断，由第 07 章 Darboux 性质知它绝不可能是任何函数的导数，但它的定积分明明白白等于 $1$！
   - 反过来，也存在**处处有原函数（即本身是某可导函数的导数）但却 Riemann 不可积**的病态函数（例如 $G(x) = x^2\sin(1/x^2)$ 的导数在 $0$ 附近无界，根本不在 Riemann 积分的适用域内！）。
   - **微积分基本定理（FTC）**绝不是循环定义，而是数学史上最伟大的跨界桥——它必须验证严格前提，才能把面积极限转化为原函数差值！
2. **倒置二：“只要光滑函数存在原函数，就一定能用初等函数写出来？”**
   大错特错！概率与分析中无处不在的高斯函数 $e^{-x^2}$、Dirichlet 核 $\frac{\sin x}{x}$ 与 $\frac{e^x}{x}$ 全都是 $C^\infty(\mathbb{R})$ 光滑函数。由本章 FTC I，它们的原函数 $F(x) = \int_0^x e^{-t^2}\,dt$ 百分之百存在且光滑——但法国数学家 Liouville 严格证明，它们**绝不可能写成任何有限个初等函数（多项式、指数、对数、三角）的四则与复合**！正因如此，现代数学才专门给它们起名（如误差函数 $\mathrm{erf}(x)$，见第 09 章！）。
3. **倒置三：“拿原函数代上下限永远安全？”**
   看这则著名错算：求 $\int_{-1}^{1} \frac{1}{x^2}\,dx$，有人直接套原函数 $-\frac{1}{x}$ 算出 $\left[-\frac{1}{x}\right]_{-1}^{1} = -1 - 1 = -2$！**一个恒大于 $0$ 的函数，积分居然算成了负数 $-2$？！** 罪魁祸首是被积函数在内部奇点 $x = 0$ 处爆炸到了 $+\infty$，原函数 $-\frac{1}{x}$ 在 $x = 0$ 处断裂不连续，彻底违反了 FTC II 的前提——实际该反常积分发散到 $+\infty$！

---

## 3. 核心直觉与几何图像

### 直觉 1：Darboux 上下和 = “外包天花板”与“内嵌地板”的双向钳夹
想要严密定义曲边图形的面积，最稳妥的办法是同时给出一个“肯定偏大的上界”和一个“肯定偏小的下界”（图 1 左图）：
- 把底边 $[a, b]$ 切成 $n$ 个小条 $[x_{i-1}, x_i]$；
- 在每个小条上，用函数最高处 $M_i = \sup f$ 盖一座**外包矩形**，总面积叫 **Darboux 上和 $U(f, P)$**；用函数最低处 $m_i = \inf f$ 铺一块**内嵌矩形**，总面积叫 **Darboux 下和 $L(f, P)$**；
- 真实面积（如果存在）必被死死锁在 $[L(f, P),\; U(f, P)]$ 之间！每当你往分割里多插一个切点，外包天花板只能往下压，内嵌地板只能往上抬。如果通过不断加细，**橙色斜线夹缝 $U(f, P) - L(f, P)$ 的总面积能被压到比任意 $\varepsilon$ 还薄**，那么上下界最终必撞向同一个唯一实数——这就是 **Riemann 积分**！

### 直觉 2：微积分基本定理（FTC I）= “前沿推进速率等于水柱高度”
把变上限积分 $F(x) = \int_a^x f(t)\,dt$ 想象成一根从左往右扫描的激光线扫过的**累计面积**（图 1 右图）：
- 当激光线从 $x$ 向右多推进一小步 $h$，新扫进来的绿色窄条面积是 $\Delta F = F(x + h) - F(x) = \int_x^{x+h} f(t)\,dt$；
- 这个绿色窄条虽然顶边微弯，但它稳稳被夹在高度为 $m_h$ 与 $M_h$ 的两个窄矩形之间：$m_h \cdot h \le \Delta F \le M_h \cdot h \implies m_h \le \frac{\Delta F}{h} \le M_h$；
- 只要 $f$ 在前沿 $x$ 处**连续**，随着步长 $h \to 0$，窄条内最高点 $M_h$ 与最低点 $m_h$ 瞬间同时坍缩到前沿水柱高度 **$f(x)$**——于是面积的瞬时增长率 $F'(x)$ 精准等于前沿高度 $f(x)$！

### 直觉 3：换元与分部积分 = 链式与乘积求导法则的镜像倒放
- **换元积分**本质上是“坐标轴弹性拉伸”：把 $u = \varphi(t)$ 换成新变量 $t$，每个微小底宽 $du$ 会被拉伸 $\varphi'(t)$ 倍，所以必须同步补上雅可比伸缩因子 $du = \varphi'(t)\,dt$（这正是第 21 章高维重积分雅可比行列式 $|\det\mathbf{J}|$ 的一维原型！）；
- **分部积分** $\int u\,dv = [uv] - \int v\,du$ 是第 03 章离散 **Abel 分部求和** 的连续化身——它把“求导的担子”从 $v$ 乾坤大挪移到 $u$ 身上，在微分方程与泛函分析中是施展高维能量估计的头号绝技！

### 直觉 4：反常积分的“双向镜像”与条件收敛抵消
观察函数 $1/x^p$ 在两片无限战场上的表现（图 2 左图）：
- 在**无穷远尾 $[1, +\infty)$**，底边无限长，必须靠曲线砸向 $x$ 轴够快才能把面积封顶——临界线在 **$p > 1$**；
- 在**原点奇点 $(0, 1]$**，高度冲向 $+\infty$，必须靠曲线贴向 $y$ 轴够“瘦”才能让面积有限——临界线恰好完全镜像翻转，变成 **$p < 1$**！
- 而居中分水岭 **$p = 1$（$1/x$）**两头不讨好，左侧面积无穷、右侧面积也无穷！至于交错震荡的 **Dirichlet 积分** $\int_0^\infty \frac{\sin x}{x}\,dx$（图 2 右图），全靠正负波瓣此消彼长才锁死在 $\frac{\pi}{2}$；一旦套上绝对值剥夺抵消机会，每跨一个 $\pi$ 就至少加上 $\frac{2}{k\pi}$，立刻原形毕露化为发散的调和级数！

---

## 4. 严谨定义、核心定理与无跳步推导

### 4.1 Darboux 上下和、Riemann 可积准则与可积函数类

**定义 8.1（分割、加细、Darboux 上下和与 Riemann 积分）**
设 $f : [a, b] \to \mathbb{R}$ 是闭区间 $[a, b]$（$a < b$）上的**有界函数**（即存在 $B > 0$ 使 $|f(x)| \le B$；*为什么必须先要求有界？否则某小段上 $\sup f = +\infty$ 或 $\inf f = -\infty$，上下和直接失去有限值！*）。
1. **分割（Partition）**：有限有序点集 $P = \{x_0, x_1, \dots, x_n\}$ 满足 $a = x_0 < x_1 < \cdots < x_n = b$。记第 $i$ 小段长度 $\Delta x_i := x_i - x_{i-1}$，记**网眼细度（Mesh / Norm）** $\|P\| := \max_{1 \le i \le n} \Delta x_i$。若 $P \subseteq Q$，称分割 $Q$ 是 $P$ 的**加细（Refinement）**。
2. **Darboux 上和与下和**：在第 $i$ 小区间 $I_i := [x_{i-1}, x_i]$ 上记 $M_i := \sup_{x \in I_i} f(x)$，$m_i := \inf_{x \in I_i} f(x)$（由 $f$ 有界及实数完备性公理皆有限！）。定义：
   $$U(f, P) := \sum_{i=1}^{n} M_i \Delta x_i \quad\text{（上和）}, \qquad L(f, P) := \sum_{i=1}^{n} m_i \Delta x_i \quad\text{（下和）}$$
3. **上积分、下积分与 Riemann 可积**：记 $[a, b]$ 全体分割的集合为 $\mathcal{P}[a, b]$，定义：
   $$\overline{\int_{a}^{b}} f(x)\,dx := \inf_{P \in \mathcal{P}[a, b]} U(f, P), \qquad \underline{\int_{a}^{b}} f(x)\,dx := \sup_{P \in \mathcal{P}[a, b]} L(f, P)$$
   如果 **$\displaystyle \underline{\int_{a}^{b}} f(x)\,dx = \overline{\int_{a}^{b}} f(x)\,dx$**，则称 $f$ 在 $[a, b]$ 上 **Riemann 可积（或 Darboux 可积）**，记作 **$f \in \mathcal{R}([a, b])$**，并将此共同值记作定积分 $\displaystyle \int_{a}^{b} f(x)\,dx$！
   *(习惯约定：$\int_a^a f := 0$，且当 $a > b$ 时定义 $\int_a^b f := -\int_b^a f$！)*

**核心前置引理（加细单调性与上下积分有序性——零跳步证明！）**
1. 若 $Q$ 是 $P$ 的加细（$P \subseteq Q$），则 **$L(f, P) \le L(f, Q) \le U(f, Q) \le U(f, P)$**；
2. 对任意两个分割 $P_1, P_2 \in \mathcal{P}[a, b]$，恒有 **$L(f, P_1) \le U(f, P_2)$**，从而上下积分必存在有限且满足 **$\displaystyle \underline{\int_{a}^{b}} f \le \overline{\int_{a}^{b}} f$**。

**完整无跳步证明**：
1. 先证在 $P$ 中**只插入一个新分点** $c \in (x_{k-1}, x_k)$ 得到 $Q = P \cup \{c\}$ 的情形：
   - 其余小段完全不动，只有第 $k$ 段 $[x_{k-1}, x_k]$ 裂成 $[x_{k-1}, c]$ 与 $[c, x_k]$。记这两小段上的上确界为 $M'_k, M''_k$，因两者皆为 $[x_{k-1}, x_k]$ 的子集，必有 $M'_k \le M_k$ 且 $M''_k \le M_k$！
   - 于是 $M'_k(c - x_{k-1}) + M''_k(x_k - c) \le M_k(c - x_{k-1}) + M_k(x_k - c) = M_k \Delta x_k \implies U(f, Q) \le U(f, P)$！
   - 对称地由 $m'_k \ge m_k,\; m''_k \ge m_k$ 立得 $L(f, Q) \ge L(f, P)$！
   - 一般加细 $Q \supseteq P$ 只是有限次逐点插入，归纳即得 $L(f, P) \le L(f, Q) \le U(f, Q) \le U(f, P)$！
2. 任取 $P_1, P_2 \in \mathcal{P}[a, b]$，构造**公共加细** $Q := P_1 \cup P_2$（同时包含 $P_1, P_2$ 的所有分点！）。由（1）立得：
   $$L(f, P_1) \le L(f, Q) \le U(f, Q) \le U(f, P_2)$$
   固定 $P_2$，可见 $U(f, P_2)$ 是全体下和集合的上界，故下积分 $\underline{\int_a^b} f = \sup_{P_1} L(f, P_1) \le U(f, P_2)$；再对任意 $P_2$ 取下确界，立得 $\underline{\int_a^b} f \le \inf_{P_2} U(f, P_2) = \overline{\int_a^b} f$！$\blacksquare$

> 💡 **与经典 Riemann 和的严格等价性**：对任意分割 $P$ 及每段任选的采样点 $\xi_i \in [x_{i-1}, x_i]$，经典 **Riemann 和** $S(f, P, \{\xi_i\}) := \sum_{i=1}^n f(\xi_i)\Delta x_i$ 显然恒夹在 $L(f, P) \le S(f, P, \{\xi_i\}) \le U(f, P)$ 之间！可以证明（Darboux 定理）：$f$ 按定义 8.1 可积 $\iff$ 存在 $I \in \mathbb{R}$ 使对任意 $\varepsilon > 0$，存在 $\delta > 0$，凡满足 $\|P\| < \delta$ 及任意选点 $\{\xi_i\}$ 皆有 $|S(f, P, \{\xi_i\}) - I| < \varepsilon$。Darboux 写法省去了烦人的任意选点，是现代实分析证明的标准语言！

---

**定理 8.1（Darboux 可积充要准则）**
闭区间 $[a, b]$ 上的有界函数 $f \in \mathcal{R}([a, b])$，**当且仅当**：
$$\forall \varepsilon > 0,\quad \exists P \in \mathcal{P}[a, b],\quad U(f, P) - L(f, P) < \varepsilon$$

**4 行无跳步双向证明**：
- **（$\implies$）**：设 $\underline{\int} f = \overline{\int} f =: I$。任给 $\varepsilon > 0$，由上下确界的 $\varepsilon$-刻画（第 02 章定理 2.6），存在 $P_1, P_2$ 使 $U(f, P_1) < I + \frac{\varepsilon}{2}$ 且 $L(f, P_2) > I - \frac{\varepsilon}{2}$。取公共加细 $P := P_1 \cup P_2$，由加细引理：
  $$U(f, P) - L(f, P) \le U(f, P_1) - L(f, P_2) < \left(I + \frac{\varepsilon}{2}\right) - \left(I - \frac{\varepsilon}{2}\right) = \varepsilon$$
- **（$\Longleftarrow$）**：任给 $\varepsilon > 0$，存在 $P$ 使 $U(f, P) - L(f, P) < \varepsilon$。因为 $L(f, P) \le \underline{\int} f \le \overline{\int} f \le U(f, P)$，立得 $0 \le \overline{\int} f - \underline{\int} f \le U(f, P) - L(f, P) < \varepsilon$！由 $\varepsilon > 0$ 的任意性，必有 $\overline{\int} f = \underline{\int} f$！$\blacksquare$

---

**三大可积与不可积标杆定理（无缝调用第 06 章 Heine-Cantor 一致连续定理！）**

**定理 8.2（闭区间连续函数必可积）**
若 $f \in C([a, b])$，则 $f \in \mathcal{R}([a, b])$。

**完整无跳步证明**：
1. 由第 06 章有界性定理 6.4，$f$ 在 $[a, b]$ 上有界；由 **Heine-Cantor 定理（定理 6.7）**，$f$ 在 $[a, b]$ 上**一致连续**！
2. 任给 $\varepsilon > 0$，针对正数 $\varepsilon' := \dfrac{\varepsilon}{2(b - a)} > 0$，由一致连续性存在 $\delta > 0$ 使 $\forall x, y \in [a, b],\; |x - y| < \delta \implies |f(x) - f(y)| < \varepsilon'$。
3. 选任意满足细度 $\|P\| < \delta$ 的分割 $P$（例如 $n$ 等分使 $\frac{b-a}{n} < \delta$）。在每个小闭区间 $[x_{i-1}, x_i]$ 上，由 **Weierstrass 最值定理（定理 6.5）**，存在 $u_i, v_i \in [x_{i-1}, x_i]$ 使 $M_i = f(u_i),\; m_i = f(v_i)$。因 $|u_i - v_i| \le \Delta x_i < \delta$，立得 $M_i - m_i = f(u_i) - f(v_i) < \varepsilon'$！
4. 累加得：
   $$U(f, P) - L(f, P) = \sum_{i=1}^{n} (M_i - m_i)\Delta x_i < \varepsilon' \sum_{i=1}^{n} \Delta x_i = \frac{\varepsilon}{2(b - a)} \cdot (b - a) = \frac{\varepsilon}{2} < \varepsilon$$
   由定理 8.1，立证 $f \in \mathcal{R}([a, b])$！$\blacksquare$

**定理 8.3（闭区间单调函数必可积——哪怕有无穷多个跳跃间断点！）**
若 $f : [a, b] \to \mathbb{R}$ 在 $[a, b]$ 上单调（如单调不减），则 $f \in \mathcal{R}([a, b])$。

**3 行裂项相消无跳步证明**：
若 $f(a) = f(b)$ 则 $f$ 恒常显然可积；设 $f(b) > f(a)$。任给 $\varepsilon > 0$，取 $n$ 等分分割 $P_n$（$\Delta x_i = \frac{b-a}{n}$）。因 $f$ 单调不减，每段恰有 $M_i = f(x_i),\; m_i = f(x_{i-1})$！于是：
$$U(f, P_n) - L(f, P_n) = \frac{b - a}{n}\sum_{i=1}^{n}\bigl(f(x_i) - f(x_{i-1})\bigr) = \frac{(b - a)\bigl(f(b) - f(a)\bigr)}{n}$$
只需取整数 $n > \frac{(b - a)(f(b) - f(a))}{\varepsilon}$ 即得 $U - L < \varepsilon$，由定理 8.1 证毕！$\blacksquare$
*(同理，仅有**有限个间断点**的有界函数——如一切分段连续函数——只需用总宽小于 $\frac{\varepsilon}{4B}$ 的微小区间盖住这有限个间断点，其余连续段套用定理 8.2，立证其必 Riemann 可积！)*

> 🔥 **Riemann 积分的天花板：Dirichlet 函数不可积（预告第 33 章 Lebesgue 积分！）**
> 考察第 06 章的 Dirichlet 函数 $D(x) = \mathbf{1}_{\mathbb{Q}}(x)$ 在 $[0, 1]$ 上。对**任意**分割 $P$ 的**任意**小区间 $[x_{i-1}, x_i]$，由有理数与无理数的稠密性（第 02 章定理 2.9），里面既有有理数（$D = 1$）又有无理数（$D = 0$），故恒有 $M_i = 1,\; m_i = 0$！
> 因此对一切分割 $P$ 恒有 $U(D, P) = 1,\; L(D, P) = 0 \implies \overline{\int_0^1} D = 1 \neq 0 = \underline{\int_0^1} D$，**Riemann 不可积**！
> *(剧透：第 33 章将介绍 **Lebesgue 积分**——它不再横切自变量轴，而是按函数值“竖切测度”：有理数集 $\mathbb{Q} \cap [0, 1]$ 的长度测度为 $0$，因此 Dirichlet 函数的 Lebesgue 积分极其优雅地等于 $1 \cdot 0 + 0 \cdot 1 = 0$！)*

---

### 4.2 定积分核心性质、积分 Cauchy-Schwarz 与积分中值定理

**定理 8.4（定积分五大基本代数与不等式性质）**
设 $f, g \in \mathcal{R}([a, b])$，$\alpha, \beta \in \mathbb{R}$：
1. **线性性**：$\alpha f + \beta g \in \mathcal{R}([a, b])$，且 $\displaystyle \int_a^b \bigl(\alpha f(x) + \beta g(x)\bigr)\,dx = \alpha \int_a^b f(x)\,dx + \beta \int_a^b g(x)\,dx$；
2. **区间可加性**：对任意 $c \in (a, b)$，$f \in \mathcal{R}([a, b]) \iff f \in \mathcal{R}([a, c])$ 且 $f \in \mathcal{R}([c, b])$，且 $\displaystyle \int_a^b f = \int_a^c f + \int_c^b f$；
3. **保序性**：若 $\forall x \in [a, b],\; f(x) \le g(x)$，则 $\displaystyle \int_a^b f(x)\,dx \le \int_a^b g(x)\,dx$；
4. **积分三角不等式**：$|f| \in \mathcal{R}([a, b])$，且 $\displaystyle \left|\int_a^b f(x)\,dx\right| \le \int_a^b |f(x)|\,dx$（由 $-|f| \le f \le |f|$ 套保序性 1 行证出！）；
5. **乘积可积与积分版 Cauchy-Schwarz 不等式（为第 14、31 章内积空间埋下黄金锚点！）**：$fg \in \mathcal{R}([a, b])$，且：
   $$\left(\int_{a}^{b} f(x) g(x)\,dx\right)^2 \;\le\; \left(\int_{a}^{b} f(x)^2\,dx\right)\left(\int_{a}^{b} g(x)^2\,dx\right)$$
   - **3 行零跳步证明（二次函数非负判别式法！）**：对任意实数 $\lambda \in \mathbb{R}$，因 $(f(x) + \lambda g(x))^2 \ge 0$，由线性性与保序性得关于 $\lambda$ 的非负二次多项式：
     $$Q(\lambda) := \int_{a}^{b} \bigl(f(x) + \lambda g(x)\bigr)^2\,dx = \left(\int_{a}^{b} g^2\right)\lambda^2 + 2\left(\int_{a}^{b} fg\right)\lambda + \left(\int_{a}^{b} f^2\right) \ge 0$$
     - 若 $\int_a^b g^2 = 0$，必须同时有 $\int_a^b fg = 0$（否则一次函数 $Q(\lambda)$ 必能取负值！），不等式化为 $0 \le 0$ 成立；
     - 若 $\int_a^b g^2 > 0$，开口向上的抛物线 $Q(\lambda) \ge 0$ 恒成立当且仅当判别式 $\Delta/4 = \left(\int fg\right)^2 - \left(\int f^2\right)\left(\int g^2\right) \le 0$！移项即证毕！$\blacksquare$

**定理 8.5（积分第一中值定理与推广加权版）**
1. **基础版**：若 $f \in C([a, b])$，则必存在 $\xi \in [a, b]$ 使得 $\displaystyle \int_{a}^{b} f(x)\,dx = f(\xi)(b - a)$（即 $\frac{1}{b-a}\int_a^b f(x)\,dx$ 恰为 $f$ 在 $[a, b]$ 上的平均值！）。
2. **推广加权版**：若 $f \in C([a, b])$，$g \in \mathcal{R}([a, b])$ 且在 $[a, b]$ 上**保号**（如 $\forall x \in [a, b],\; g(x) \ge 0$），则必存在 $\xi \in [a, b]$ 使得：
   $$\int_{a}^{b} f(x) g(x)\,dx = f(\xi) \int_{a}^{b} g(x)\,dx$$

**3 行无跳步证明（直接证推广版，令 $g \equiv 1$ 即得基础版！）**：
1. 由第 06 章 EVT 6.5，$f$ 在 $[a, b]$ 上有最小值 $m$ 与最大值 $M$，满足 $m \le f(x) \le M$。
2. 因 **$g(x) \ge 0$**，乘上 $g(x)$ 不改变不等号方向：$m\,g(x) \le f(x)g(x) \le M\,g(x)$！由保序性积分得：
   $$m \int_{a}^{b} g(x)\,dx \;\le\; \int_{a}^{b} f(x)g(x)\,dx \;\le\; M \int_{a}^{b} g(x)\,dx$$
3. 若 $\int_a^b g = 0$，夹逼立得 $\int_a^b fg = 0$，任意 $\xi \in [a, b]$ 皆使等式为 $0 = 0$；若 $\int_a^b g > 0$，同除以 $\int_a^b g$ 得比值 $\mu := \frac{\int fg}{\int g} \in [m, M]$，由第 06 章 **介值定理（推论 6.6a）**，必存在 $\xi \in [a, b]$ 使 $f(\xi) = \mu$！$\blacksquare$

> ⚠️ **条件敏感度反例（权函数 $g$ 变号会立刻炸裂！）**：取 $f(x) = g(x) = x$ 在 $[-1, 1]$ 上，左侧 $\int_{-1}^1 x^2\,dx = \frac{2}{3}$，而右侧 $f(\xi)\int_{-1}^1 x\,dx = \xi \cdot 0 = 0 \neq \frac{2}{3}$！$g(x)$ 保号条件绝不可少！

---

### 4.3 微积分基本定理（FTC I & FTC II——连接微分与积分的世纪之桥！）

**定理 8.6（微积分基本定理第一部分 / FTC I：变上限积分求导定理）**
设 $f \in \mathcal{R}([a, b])$，定义变上限累积积分函数：
$$F(x) := \int_{a}^{x} f(t)\,dt \qquad (x \in [a, b])$$
则：
1. $F$ 在 $[a, b]$ 上必 **$M$-Lipschitz 连续**（其中 $M := \sup_{t \in [a, b]} |f(t)| < \infty$，特别地 $F \in C([a, b])$！）；
2. 如果 $f$ 在某一点 $x_0 \in [a, b]$ 处**连续**，则 $F$ 在 $x_0$ 处**必可导**，且：
   $$F'(x_0) = f(x_0)$$
   *(在端点 $a, b$ 处分别指右导数与左导数！)*

**完整无跳步证明（不依赖积分中值定理，仅用单点连续 $\varepsilon$-$\delta$ 一步到位！）**：
1. **证（1）**：对任意 $x, y \in [a, b]$（不妨设 $y \le x$），由区间可加性与积分三角不等式：
   $$|F(x) - F(y)| = \left|\int_{y}^{x} f(t)\,dt\right| \le \int_{y}^{x} |f(t)|\,dt \le \int_{y}^{x} M\,dt = M|x - y|$$
   直接证出 $F$ 是 $M$-Lipschitz 连续！
2. **证（2）**：设 $f$ 在 $x_0 \in [a, b]$ 处连续。任给 $\varepsilon > 0$，存在 $\delta > 0$ 使对一切 $t \in [a, b]$ 满足 $|t - x_0| < \delta$ 时皆有 $|f(t) - f(x_0)| < \varepsilon$。
   对任意满足 $0 < |h| < \delta$ 且 $x_0 + h \in [a, b]$ 的步长 $h$，注意常数写作 $f(x_0) = \frac{1}{h}\int_{x_0}^{x_0+h} f(x_0)\,dt$，故：
   $$\begin{aligned}
   \left|\frac{F(x_0 + h) - F(x_0)}{h} - f(x_0)\right|
   &= \left|\frac{1}{h}\int_{x_0}^{x_0+h} \bigl(f(t) - f(x_0)\bigr)\,dt\right| \\
   &\le \frac{1}{|h|} \left|\int_{x_0}^{x_0+h} \bigl|f(t) - f(x_0)\bigr|\,dt\right| \\
   &\le \frac{1}{|h|} \cdot \varepsilon \cdot |h| = \varepsilon
   \end{aligned}$$
   （无论 $h > 0$ 或 $h < 0$，积分区间内所有 $t$ 皆满足 $|t - x_0| \le |h| < \delta \implies |f(t) - f(x_0)| < \varepsilon$！）由导数极限定义立得 **$F'(x_0) = f(x_0)$**！$\blacksquare$

**重要推论（变上下限复合积分求导公式）**：若 $f$ 连续，且 $\alpha(x), \beta(x)$ 可导，则由 FTC I 与链式法则：
$$\frac{d}{dx}\int_{\alpha(x)}^{\beta(x)} f(t)\,dt = f\bigl(\beta(x)\bigr)\,\beta'(x) - f\bigl(\alpha(x)\bigr)\,\alpha'(x)$$
*(只需把积分拆成 $\int_c^{\beta(x)} f - \int_c^{\alpha(x)} f$，对两项分别套用链式法则即秒出！)*

---

**定理 8.7（微积分基本定理第二部分 / FTC II：Newton-Leibniz 公式）**
设 $f \in \mathcal{R}([a, b])$，并且存在函数 $G : [a, b] \to \mathbb{R}$ 在 $[a, b]$ 上**连续**、在 $(a, b)$ 上可导且满足 **$G'(x) = f(x)$**（$\forall x \in (a, b)$，即 $G$ 是 $f$ 的一个原函数），则：
$$\int_{a}^{b} f(x)\,dx = G(b) - G(a) =: \Bigl[G(x)\Bigr]_{a}^{b}$$

**完整无跳步证明（超强版本：不要求 $f$ 连续，仅需 $f$ 可积！直接结合 Darboux 上下和 + Lagrange MVT！）**：
1. 任取 $[a, b]$ 的一个分割 $P = \{a = x_0 < x_1 < \cdots < x_n = b\}$。把总增量裂项为各子区间增量之和：
   $$G(b) - G(a) = \sum_{i=1}^{n} \bigl(G(x_i) - G(x_{i-1})\bigr)$$
2. 在每个子区间 $[x_{i-1}, x_i]$ 上，$G$ 连续且在开区间 $(x_{i-1}, x_i)$ 可导。调用第 07 章 **Lagrange 中值定理（定理 7.5）**，存在 $\xi_i \in (x_{i-1}, x_i)$ 使得：
   $$G(x_i) - G(x_{i-1}) = G'(\xi_i)(x_i - x_{i-1}) = f(\xi_i)\Delta x_i$$
3. 在每个子区间上必有 $m_i \le f(\xi_i) \le M_i$，累加立得对**一切分割 $P$** 恒成立的双边不等式：
   $$L(f, P) \;\le\; \sum_{i=1}^{n} f(\xi_i)\Delta x_i = G(b) - G(a) \;\le\; U(f, P)$$
4. 对左侧取所有分割的上确界、对右侧取所有分割的下确界，得 $\displaystyle \underline{\int_a^b} f \le G(b) - G(a) \le \overline{\int_a^b} f$；因为 $f \in \mathcal{R}([a, b])$，上下积分同等于 $\int_a^b f(x)\,dx$，由夹逼立得 **$\displaystyle \int_a^b f(x)\,dx = G(b) - G(a)$**！$\blacksquare$

---

### 4.4 换元法、分部积分法与 Wallis-Stirling $\sqrt{2\pi}$ 跨章大闭环！

**定理 8.8（定积分换元法则，Substitution Rule）**
设 $\varphi \in C^1([\alpha, \beta])$（一阶连续可导），$f$ 在闭区间 $\varphi([\alpha, \beta])$ 上连续，则：
$$\int_{\alpha}^{\beta} f\bigl(\varphi(t)\bigr)\,\varphi'(t)\,dt = \int_{\varphi(\alpha)}^{\varphi(\beta)} f(u)\,du$$

**3 行无跳步证明**：
设 $c := \varphi(\alpha)$，定义变上限原函数 $F(u) := \int_c^u f(s)\,ds$（由 FTC I 8.6，$F'(u) = f(u)$ 处处成立）。考察复合函数 $H(t) := F\bigl(\varphi(t)\bigr)$，由链式法则 $H'(t) = f(\varphi(t))\varphi'(t)$（在 $[\alpha, \beta]$ 上连续，故可积！）。对 $H$ 套用 FTC II 8.7：
$$\int_{\alpha}^{\beta} f\bigl(\varphi(t)\bigr)\,\varphi'(t)\,dt = H(\beta) - H(\alpha) = F\bigl(\varphi(\beta)\bigr) - F\bigl(\varphi(\alpha)\bigr) = \int_{\varphi(\alpha)}^{\varphi(\beta)} f(u)\,du \qquad \blacksquare$$

**定理 8.9（分部积分法 & 带积分余项的泰勒公式）**
1. **分部积分法（Integration by Parts）**：若 $u, v \in C^1([a, b])$，则：
   $$\int_{a}^{b} u(x) v'(x)\,dx = \Bigl[u(x) v(x)\Bigr]_{a}^{b} - \int_{a}^{b} u'(x) v(x)\,dx \qquad \text{（简记 }\int u\,dv = [uv] - \int v\,du\text{）}$$
   - *2 行证明*：因 $(uv)' = u'v + uv' \in C([a, b])$，两边在 $[a, b]$ 上积分并套用 FTC II，即得 $u(b)v(b) - u(a)v(a) = \int_a^b u'v + \int_a^b uv'$，移项证毕！
2. **推论（带积分余项的泰勒公式——与第 07 章 Lagrange 余项完美大一统！）**：
   若 $f \in C^{n+1}$ 于含 $x_0, x$ 的闭区间上，则：
   $$f(x) = \sum_{k=0}^{n} \frac{f^{(k)}(x_0)}{k!}(x - x_0)^k + \frac{1}{n!}\int_{x_0}^{x} f^{(n+1)}(t)\,(x - t)^n\,dt$$
   - **归纳法无跳步证明**：$n = 0$ 时即 FTC II：$f(x) = f(x_0) + \int_{x_0}^x f'(t)\,dt$！假设对 $n = k$ 成立，对其积分余项做一次分部积分——令 $u = f^{(k+1)}(t)$，$dv = \frac{(x - t)^k}{k!}\,dt \implies v = -\frac{(x - t)^{k+1}}{(k+1)!}$：
     $$\begin{aligned}
     \frac{1}{k!}\int_{x_0}^{x} f^{(k+1)}(t)(x - t)^k\,dt
     &= \left[-f^{(k+1)}(t)\frac{(x - t)^{k+1}}{(k + 1)!}\right]_{t=x_0}^{t=x} + \frac{1}{(k + 1)!}\int_{x_0}^{x} f^{(k+2)}(t)(x - t)^{k+1}\,dt \\
     &= \frac{f^{(k+1)}(x_0)}{(k + 1)!}(x - x_0)^{k+1} + \frac{1}{(k + 1)!}\int_{x_0}^{x} f^{(k+2)}(t)(x - t)^{k+1}\,dt
     \end{aligned}$$
     归纳即证毕！*(而且注意 $(x - t)^n$ 在 $x_0$ 与 $x$ 之间**恒不变号**，直接套用加权积分中值定理 8.5，立刻得到 $\frac{f^{(n+1)}(\xi)}{n!}\int_{x_0}^x (x - t)^n\,dt = \frac{f^{(n+1)}(\xi)}{(n+1)!}(x - x_0)^{n+1}$——一秒复现第 07 章 Lagrange 余项！)* $\blacksquare$

---

**定理 8.10（Wallis 积分、Wallis 乘积与第 03 章 Stirling 精确常数 $\sqrt{2\pi}$ 的世纪大闭环！）**
> 🎉 **还记得第 03 章留下的那个承诺吗？** 我们在第 03 章用对数矩形夹逼证出了 $n!$ 的骨架 $(n/e)^n$，并承诺在本章用 **Wallis 乘积**亲自把神秘常数 **$\sqrt{2\pi}$** 无黑箱推导出来！下面我们用 100% 自洽、零跳步的微积分硬功完成这场跨章大闭环！

1. **第一步（分部积分导出 Wallis 积分递推）**：对整数 $n \ge 0$ 定义 $I_n := \displaystyle \int_{0}^{\pi/2} \sin^n x\,dx$。直接算得 $I_0 = \frac{\pi}{2}$，$I_1 = \bigl[-\cos x\bigr]_0^{\pi/2} = 1$。对 $n \ge 2$ 做一次分部积分（令 $u = \sin^{n-1} x,\; dv = \sin x\,dx \implies v = -\cos x$）：
   $$\begin{aligned}
   I_n &= \Bigl[-\sin^{n-1} x \cos x\Bigr]_{0}^{\pi/2} + (n - 1)\int_{0}^{\pi/2} \sin^{n-2} x \cos^2 x\,dx \\
   &= 0 + (n - 1)\int_{0}^{\pi/2} \sin^{n-2} x (1 - \sin^2 x)\,dx = (n - 1)(I_{n-2} - I_n)
   \end{aligned}$$
   移项整理即得经典 **Wallis 递推公式** $I_n = \dfrac{n - 1}{n} I_{n - 2}$，反复迭代展开奇偶两支：
   $$I_{2m} = \frac{(2m - 1)!!}{(2m)!!} \cdot \frac{\pi}{2} = \frac{(2m)!}{2^{2m}(m!)^2} \cdot \frac{\pi}{2}, \qquad I_{2m+1} = \frac{(2m)!!}{(2m + 1)!!} = \frac{2^{2m}(m!)^2}{(2m + 1)!}$$
   *(这里用到了 $(2m)!! = 2^m m!$ 与 $(2m - 1)!! = \frac{(2m)!}{2^m m!}$！)*
2. **第二步（夹逼证出 Wallis 极限）**：在 $[0, \frac{\pi}{2}]$ 上 $0 \le \sin x \le 1$，故 $\sin^{2m+1} x \le \sin^{2m} x \le \sin^{2m-1} x$，由保序性得 $I_{2m+1} \le I_{2m} \le I_{2m-1}$。同除以 $I_{2m+1} > 0$ 并代入 $I_{2m+1} = \frac{2m}{2m+1}I_{2m-1}$：
   $$1 \;\le\; \frac{I_{2m}}{I_{2m+1}} \;\le\; \frac{I_{2m-1}}{I_{2m+1}} = \frac{2m + 1}{2m} \xrightarrow{m \to \infty} 1$$
   由夹逼定理得 $\lim_{m\to\infty}\frac{I_{2m}}{I_{2m+1}} = 1$！代入第一步闭式：
   $$\frac{I_{2m}}{I_{2m+1}} = \frac{((2m)!)^2 (2m + 1)}{2^{4m}(m!)^4} \cdot \frac{\pi}{2} \xrightarrow{m \to \infty} 1 \implies \lim_{m \to \infty} \frac{2^{4m}(m!)^4}{((2m)!)^2 (2m + 1)} = \frac{\pi}{2}$$
   两边乘以 $\frac{2m+1}{m} \to 2$ 得 $\lim_{m\to\infty} \frac{2^{4m}(m!)^4}{((2m)!)^2 m} = \pi$，开非负平方根即得核心极限：
   $$\lim_{m \to \infty} \frac{2^{2m}(m!)^2}{(2m)!\,\sqrt{m}} = \sqrt{\pi}$$
3. **第三步（证明 Stirling 序列 $a_n := \dfrac{n!}{\sqrt{n}(n/e)^n}$ 必收敛于正极限 $C > 0$，且免费送 Robbins 上界！）**：
   计算相邻项比值的对数：
   $$\frac{a_n}{a_{n+1}} = \frac{n!}{\sqrt{n}(n/e)^n} \cdot \frac{\sqrt{n+1}((n+1)/e)^{n+1}}{(n+1)!} = \left(1 + \frac{1}{n}\right)^{n + \frac{1}{2}} e^{-1} \implies \ln\frac{a_n}{a_{n+1}} = \left(n + \frac{1}{2}\right)\ln\frac{n+1}{n} - 1$$
   作巧妙代换 $t := \dfrac{1}{2n + 1} \in (0, 1)$，立即验证 $\dfrac{1 + t}{1 - t} = \dfrac{n + 1}{n}$ 且 $\dfrac{1}{2t} = n + \dfrac{1}{2}$！利用积分恒等式 $\ln\frac{1+t}{1-t} = \int_0^t \left(\frac{1}{1 - s} + \frac{1}{1 + s}\right)ds = 2\int_0^t \frac{ds}{1 - s^2}$：
   $$\ln\frac{a_n}{a_{n+1}} = \frac{1}{t}\int_{0}^{t} \frac{ds}{1 - s^2} - 1 = \frac{1}{t}\int_{0}^{t} \frac{s^2}{1 - s^2}\,ds$$
   - **严格递减**：被积函数 $\frac{s^2}{1 - s^2} > 0$，故 $\ln\frac{a_n}{a_{n+1}} > 0 \implies a_1 > a_2 > a_3 > \cdots$；
   - **严格正下界（裂项相消！）**：对 $s \in [0, t]$ 有 $\frac{1}{1 - s^2} \le \frac{1}{1 - t^2}$，故：
     $$\ln\frac{a_n}{a_{n+1}} \le \frac{1}{t(1 - t^2)}\int_{0}^{t} s^2\,ds = \frac{t^2}{3(1 - t^2)} = \frac{1}{3\bigl((2n + 1)^2 - 1\bigr)} = \frac{1}{12n(n + 1)} = \frac{1}{12}\left(\frac{1}{n} - \frac{1}{n + 1}\right)$$
     从 $k = 1$ 到 $n - 1$ 裂项累加得 $\ln a_1 - \ln a_n < \frac{1}{12}\left(1 - \frac{1}{n}\right) < \frac{1}{12}$；因 $a_1 = e$，故 $\ln a_n > 1 - \frac{1}{12} = \frac{11}{12} \implies a_n > e^{11/12} > 2.50 > 0$！
   - 由第 05 章**单调有界定理（定理 5.4）**，极限 **$C := \lim_{n\to\infty} a_n \in [e^{11/12}, e]$ 严格存在且大于 $0$**！（*把上面裂项式从 $k = n$ 累加到 $\infty$ 竟直接附送了第 03 章 Robbins 上界 $a_n \le C e^{\frac{1}{12n}}$！*）
4. **第四步（2 行精准锁死 $C = \sqrt{2\pi}$！）**：计算比值 $\dfrac{a_m^2}{a_{2m}}$ 并令 $m \to \infty$：
   $$\frac{a_m^2}{a_{2m}} = \frac{\dfrac{(m!)^2}{m(m/e)^{2m}}}{\dfrac{(2m)!}{\sqrt{2m}(2m/e)^{2m}}} = \sqrt{2} \cdot \frac{2^{2m}(m!)^2}{(2m)!\,\sqrt{m}} \xrightarrow{m \to \infty} \sqrt{2} \cdot \sqrt{\pi} = \sqrt{2\pi}$$
   而左侧 $\dfrac{a_m^2}{a_{2m}} \to \dfrac{C^2}{C} = C$！因此 **$C = \sqrt{2\pi}$**，彻底严格证得 **Stirling 公式**：
   $$n! \;\sim\; \sqrt{2\pi n}\left(\frac{n}{e}\right)^n \qquad \blacksquare$$

---

### 4.5 反常积分（无穷区间与无界瑕点）与敛散性判别法

Riemann 积分要求“**有限闭区间 + 有界被积函数**”。一旦打破这两条限制之一，就必须借助极限将其推广为**反常积分（Improper Integral）**。

**定义 8.2（第一类与第二类反常积分）**
1. **第一类（无穷区间反常积分）**：设对任意 $R > a$ 均有 $f \in \mathcal{R}([a, R])$。若极限 $\displaystyle \lim_{R \to +\infty} \int_{a}^{R} f(x)\,dx = I \in \mathbb{R}$ 存在且有限，称反常积分 $\int_a^{+\infty} f(x)\,dx$ **收敛**于 $I$，否则称**发散**。
   - **双侧无穷积分**：任选分界点 $c \in \mathbb{R}$，定义 $\displaystyle \int_{-\infty}^{+\infty} f(x)\,dx := \int_{-\infty}^{c} f(x)\,dx + \int_{c}^{+\infty} f(x)\,dx$，规定其收敛**当且仅当左右两支各自独立收敛**！
   - ⚠️ **易错陷阱（切忌混淆“收敛”与“柯西主值”）**：$\int_{-\infty}^{+\infty} x\,dx$ 是**发散**的（因 $\int_0^{+\infty} x\,dx = +\infty$）！虽然对称极限（称为**柯西主值**）$\mathrm{P.V.}\int_{-\infty}^{+\infty} x\,dx := \lim_{R\to+\infty}\int_{-R}^R x\,dx = 0$ 存在，但这绝不代表原反常积分收敛！
2. **第二类（无界被积函数 / 瑕积分）**：设 $f$ 在 $a^+$ 无界（称 $a$ 为**瑕点，Singularity**），但对任意 $\eta \in (0, b - a)$ 有 $f \in \mathcal{R}([a + \eta, b])$。若极限 $\displaystyle \lim_{\eta \to 0^+} \int_{a+\eta}^{b} f(x)\,dx = I \in \mathbb{R}$ 存在有限，称 $\int_a^b f(x)\,dx$ **收敛**于 $I$，否则**发散**。
   - 若瑕点 $c \in (a, b)$ 在区间**内部**，必须拆分为 $\int_a^c f + \int_c^b f$ 且**左右两侧各自独立收敛**！（这就彻底解释了第 2 节 $\int_{-1}^1 \frac{dx}{x^2}$ 为何发散到 $+\infty$ 而不是 $-2$！）

**定理 8.11（反常积分的双向 $p$-分水岭定理——必背核心标尺！）**
1. **无穷远标尺**：$\displaystyle \int_{1}^{+\infty} \frac{dx}{x^p}$ 收敛 $\iff \mathbf{p > 1}$（收敛时等于 $\dfrac{1}{p - 1}$）；
2. **原点瑕点标尺**：$\displaystyle \int_{0}^{1} \frac{dx}{x^p}$ 收敛 $\iff \mathbf{p < 1}$（收敛时等于 $\dfrac{1}{1 - p}$）；
3. **一般奇点平移**：$\displaystyle \int_{a}^{b} \frac{dx}{(x - a)^p}$ 收敛 $\iff p < 1$；而全射线 $\displaystyle \int_0^{+\infty} \frac{dx}{x^p}$ 对**一切 $p \in \mathbb{R}$ 永远发散**！

**直接无跳步验证**：
- 当 $p \neq 1$ 时，$\displaystyle \int_1^R x^{-p}\,dx = \frac{R^{1-p} - 1}{1 - p}$：若 $p > 1$ 则 $1 - p < 0 \implies R^{1-p} \to 0$，收敛于 $\frac{1}{p - 1}$；若 $p < 1$ 则 $R^{1-p} \to +\infty$，发散！当 $p = 1$ 时 $\int_1^R \frac{dx}{x} = \ln R \to +\infty$，发散！
- 当 $p \neq 1$ 时，$\displaystyle \int_\eta^1 x^{-p}\,dx = \frac{1 - \eta^{1-p}}{1 - p}$：若 $p < 1$ 则 $1 - p > 0 \implies \eta^{1-p} \to 0$，收敛于 $\frac{1}{1 - p}$；若 $p > 1$ 则 $\eta^{1-p} \to +\infty$，发散！当 $p = 1$ 时 $\int_\eta^1 \frac{dx}{x} = -\ln\eta \to +\infty$，发散！$\blacksquare$

---

**定理 8.12（反常积分四大核心判别法与 Dirichlet 条件收敛积分）**
以第一类 $\int_a^{+\infty} f(x)\,dx$ 为例（第二类瑕积分完全平行！）：
1. **非负函数比较与极限比较判别法**：若 $0 \le f(x) \le g(x)$（$x \ge a$），则“大收 $\implies$ 小收”、“小发 $\implies$ 大发”；若 $f \ge 0, g > 0$ 且 $\lim_{x\to+\infty}\frac{f(x)}{g(x)} = c \in (0, +\infty)$，则 $\int_a^\infty f$ 与 $\int_a^\infty g$ **同敛散**！（因单调递增变上限函数收敛 $\iff$ 有上界！）
2. **绝对收敛必收敛**：若 $\int_a^{+\infty} |f(x)|\,dx$ 收敛（称**绝对收敛**），则 $\int_a^{+\infty} f(x)\,dx$ 必收敛！（*3 行证明*：由 Cauchy 准则，任给 $\varepsilon > 0$ 存在 $M$ 使 $\forall R_2 > R_1 > M,\; \int_{R_1}^{R_2} |f| < \varepsilon$；由积分三角不等式 $\left|\int_{R_1}^{R_2} f\right| \le \int_{R_1}^{R_2} |f| < \varepsilon$，故原积分满足 Cauchy 准则必收敛！）
3. **Dirichlet 判别法（判定震荡条件收敛的利器！）**：若 ① $F(R) := \int_a^R f(x)\,dx$ 在 $[a, +\infty)$ 上**有界**（$|F(R)| \le K$）；② $g \in C^1([a, +\infty))$ **单调趋于 $0$**（$g'(x) \le 0$ 且 $\lim_{x\to\infty} g(x) = 0$），则 $\int_a^{+\infty} f(x)g(x)\,dx$ **必收敛**！
   - *4 行分部积分证明*：对任意 $R > a$，利用 $F'(x) = f(x)$ 做分部积分：
     $$\int_{a}^{R} f(x)g(x)\,dx = F(R)g(R) - \int_{a}^{R} F(x)g'(x)\,dx$$
     因 $F$ 有界且 $g(R) \to 0$，边界项 $F(R)g(R) \to 0$；又因 $g'(x) \le 0$，右侧积分绝对值被控为 $\int_a^R |F(x)g'(x)|\,dx \le K\int_a^R (-g'(x))\,dx = K(g(a) - g(R)) \le K g(a) < \infty$，故 $\int_a^\infty F g'$ **绝对收敛**！于是原积分必收敛！$\blacksquare$
4. **殿堂级典范（Dirichlet 积分 $\displaystyle \int_0^{+\infty} \frac{\sin x}{x}\,dx$ 条件收敛！）**：
   - *收敛性*：在 $[0, 1]$ 上补定义 $0$ 处值为 $1$ 后连续可积；在 $[1, +\infty)$ 上令 $f(x) = \sin x$（$\left|\int_1^R \sin x\,dx\right| = |\cos 1 - \cos R| \le 2$ 有界！），$g(x) = \frac{1}{x}$ 单调递减趋于 $0$，套 **Dirichlet 判别法**立得**收敛**！（第 09 章将用含参积分精确算出其值为 $\dfrac{\pi}{2}$！）
   - *非绝对收敛*：把 $[0, n\pi]$ 切成 $n$ 个长度为 $\pi$ 的波瓣（每瓣上 $\frac{1}{x} \ge \frac{1}{k\pi}$ 且 $\int_{(k-1)\pi}^{k\pi} |\sin x|\,dx = 2$！）：
     $$\int_{0}^{n\pi} \frac{|\sin x|}{x}\,dx = \sum_{k=1}^{n} \int_{(k-1)\pi}^{k\pi} \frac{|\sin x|}{x}\,dx \ge \sum_{k=1}^{n} \frac{1}{k\pi} \cdot 2 = \frac{2}{\pi} H_n \xrightarrow{n \to \infty} +\infty$$
     受调和级数托底，故它**绝不绝对收敛**（这将在第 33 章成为“Riemann 广义可积但 Lebesgue 不可积”的头号经典案例！）！$\blacksquare$

---

## 5. 经典手算例题精讲

### 例题 8.1（变上下限求导 FTC I + 洛必达法则联合实战）
**题目**：
1. 设 $F(x) := \displaystyle \int_{x}^{x^2} e^{-t^2}\,dt$，求导数 $F'(x)$；
2. 计算极限 $\displaystyle \lim_{x \to 0^+} \frac{\int_{0}^{x^2} \sin(\sqrt{t})\,dt}{x^3}$。

**完整手推解答**：
1. 因为 $f(t) = e^{-t^2}$ 在 $\mathbb{R}$ 上处处连续，直接套用定理 8.6 推论（变上下限复合求导，令 $\beta(x) = x^2,\; \alpha(x) = x$）：
   $$F'(x) = e^{-(x^2)^2} \cdot (x^2)' - e^{-x^2} \cdot (x)' = 2x\,e^{-x^4} - e^{-x^2}$$
2. 检验未定式：当 $x \to 0^+$ 时分子上下限均趋于 $0$（积分趋于 $0$），分母 $x^3 \to 0$，呈 $\frac{0}{0}$ 型！
   被积函数 $\sin(\sqrt{t})$ 在 $[0, +\infty)$ 连续，故分子可导且导数为 $\sin(\sqrt{x^2}) \cdot (x^2)' = 2x\sin x$（注意 $x > 0 \implies \sqrt{x^2} = x$！）。套用一次洛必达法则（定理 7.7）与第 06 章 $\lim\frac{\sin x}{x} = 1$：
   $$\lim_{x \to 0^+} \frac{\int_{0}^{x^2} \sin(\sqrt{t})\,dt}{x^3} = \lim_{x \to 0^+} \frac{2x \sin x}{3x^2} = \frac{2}{3}\lim_{x \to 0^+} \frac{\sin x}{x} = \frac{2}{3} \qquad \blacksquare$$

---

### 例题 8.2（分部积分“回环解方程法”与三角换元精确算圆面积）
**题目**：
1. 计算定积分 $J := \displaystyle \int_{0}^{\pi} e^x \sin x\,dx$；
2. 设 $a > 0$，用三角换元严格计算半圆面积 $\displaystyle \int_{-a}^{a} \sqrt{a^2 - x^2}\,dx$。

**完整手推解答**：
1. **两次分部积分回环移项**：
   - 第一次（$u = \sin x,\; dv = e^x\,dx$）：
     $$J = \Bigl[e^x \sin x\Bigr]_{0}^{\pi} - \int_{0}^{\pi} e^x \cos x\,dx = (0 - 0) - \int_{0}^{\pi} e^x \cos x\,dx$$
   - 第二次（对 $\int_0^\pi e^x \cos x\,dx$ 令 $u = \cos x,\; dv = e^x\,dx$）：
     $$\int_{0}^{\pi} e^x \cos x\,dx = \Bigl[e^x \cos x\Bigr]_{0}^{\pi} + \int_{0}^{\pi} e^x \sin x\,dx = (-e^\pi - 1) + J$$
   - 代回第一式得方程 $J = -(-e^\pi - 1 + J) = e^\pi + 1 - J \implies 2J = e^\pi + 1 \implies \mathbf{J = \dfrac{e^\pi + 1}{2}}$！
2. **三角换元（务必盯紧换限与去绝对值符号！）**：
   令 $x = \varphi(t) := a\sin t$，$t \in \left[-\frac{\pi}{2}, \frac{\pi}{2}\right]$（则 $\varphi(-\frac{\pi}{2}) = -a,\; \varphi(\frac{\pi}{2}) = a$，且 $dx = a\cos t\,dt$）。
   特别注意：当 $t \in \left[-\frac{\pi}{2}, \frac{\pi}{2}\right]$ 时 **$\cos t \ge 0$**，因此 $\sqrt{a^2 - x^2} = a|\cos t| = a\cos t$！套用换元法则 8.8 与降幂公式 $\cos^2 t = \frac{1 + \cos(2t)}{2}$：
   $$\int_{-a}^{a} \sqrt{a^2 - x^2}\,dx = \int_{-\pi/2}^{\pi/2} a^2 \cos^2 t\,dt = a^2 \int_{-\pi/2}^{\pi/2} \frac{1 + \cos(2t)}{2}\,dt = a^2 \left[\frac{t}{2} + \frac{\sin(2t)}{4}\right]_{-\pi/2}^{\pi/2} = \frac{\pi a^2}{2} \qquad \blacksquare$$

---

### 例题 8.3（双端混合反常积分敛散性完整判定）
**题目**：求参数 $p \in \mathbb{R}$ 的全部取值范围，使得广义积分 $\displaystyle \int_{0}^{+\infty} \frac{\ln(1 + x)}{x^p}\,dx$ 收敛。

**完整手推解答**：
此积分同时包含**原点瑕点 $0^+$** 与 **无穷远上限 $+\infty$**！必须在内部取分界点（例如 $c = 1$）拆成两支：
$$\int_{0}^{+\infty} \frac{\ln(1 + x)}{x^p}\,dx = \underbrace{\int_{0}^{1} \frac{\ln(1 + x)}{x^p}\,dx}_{J_1} + \underbrace{\int_{1}^{+\infty} \frac{\ln(1 + x)}{x^p}\,dx}_{J_2}$$
原积分收敛 $\iff J_1$ 与 $J_2$ **同时收敛**！
1. **判定原点支 $J_1$（与 $1/x^{p-1}$ 极限比较）**：
   因 $\lim_{x\to 0^+} \frac{\ln(1 + x)}{x} = 1$（第 07 章导数 $(\ln(1+x))'|_{x=0} = 1$），有：
   $$\lim_{x \to 0^+} \frac{\ln(1 + x) / x^p}{1 / x^{p - 1}} = \lim_{x \to 0^+} \frac{\ln(1 + x)}{x} = 1 \in (0, +\infty)$$
   由极限比较判别法（定理 8.12（1））与原点 $p$-标尺（定理 8.11（2）），$J_1$ 收敛 $\iff p - 1 < 1 \iff \mathbf{p < 2}$！
2. **判定无穷远支 $J_2$（构造中间幂次 $q$ 压制对数！）**：
   - **若 $p \le 1$**：对一切 $x \ge 1$ 有 $\ln(1 + x) \ge \ln 2 > 0$ 且 $x^p \le x$，故 $\frac{\ln(1 + x)}{x^p} \ge \frac{\ln 2}{x}$；因 $\int_1^\infty \frac{dx}{x}$ 发散，由比较判别法 $J_2$ **发散**！
   - **若 $p > 1$**：取正数 $\varepsilon := \frac{p - 1}{2} > 0$，令中间指数 $q := p - \varepsilon = \frac{p + 1}{2} > 1$！用洛必达法则验证对数被任意正幂碾压：
     $$\lim_{x \to +\infty} \frac{\ln(1 + x) / x^p}{1 / x^q} = \lim_{x \to +\infty} \frac{\ln(1 + x)}{x^\varepsilon} = \lim_{x \to +\infty} \frac{1 / (1 + x)}{\varepsilon x^{\varepsilon - 1}} = \lim_{x \to +\infty} \frac{1}{\varepsilon(x^\varepsilon + x^{\varepsilon - 1})} = 0$$
     故存在 $M \ge 1$ 使对一切 $x \ge M$ 有 $0 < \frac{\ln(1 + x)}{x^p} \le \frac{1}{x^q}$；因 $q > 1$，$\int_M^\infty \frac{dx}{x^q}$ 收敛，故 $J_2$ **收敛**！
3. **合并结论**：$J_1$ 与 $J_2$ 同时收敛的充要条件是 **$1 < p < 2$**！（*特别地，当 $p = \frac{3}{2}$ 时，由本节 Python SymPy 验证可知精确值恰为 $2\pi$！*）$\blacksquare$

---

## 6. Python 可视化与数值/符号验证

本节配套脚本 [`scripts/ch08_integration_improper_ftc.py`](../scripts/ch08_integration_improper_ftc.py) 已在 `mathexpert` 环境中实测运行，生成两张高清直觉图，并借助 `SymPy`、`NumPy` 与 `SciPy` 全面验证了 Darboux 上下和 $O(1/N)$ 夹逼、例题符号积分、**Wallis 乘积与 Stirling 常数 $\sqrt{2\pi}$ 跨章闭环**以及 Dirichlet 条件收敛积分。

![第 08 章核心直觉（一）：Darboux 上下和双向夹逼与微积分基本定理](../assets/ch08_darboux_and_ftc.png)

![第 08 章核心直觉（二）：反常积分的双向临界与条件收敛奇观](../assets/ch08_improper_p_and_dirichlet.png)

**脚本终端符号/数值验证实跑摘要**：
```text
[1] Darboux 上下和双向夹逼验证（真实积分值 = 5.0481590138）:
    N=  8: L(f,P) = 4.79984471 <= I <= U(f,P) = 5.30102631 | 夹缝 U - L = 0.501182
    N= 32: L(f,P) = 4.98565605 <= I <= U(f,P) = 5.11095145 | 夹缝 U - L = 0.125295
    N=128: L(f,P) = 5.03250614 <= I <= U(f,P) = 5.06382999 | 夹缝 U - L = 0.031324
    N=512: L(f,P) = 5.04424410 <= I <= U(f,P) = 5.05207506 | 夹缝 U - L = 0.007831

[2] SymPy 经典定积分与反常积分符号验证:
    回环分部积分 ∫_0^π e^x sin(x) dx          = 1/2 + exp(pi)/2  (≈ 12.07034632)
    三角换元半圆 ∫_-a^a √(a^2 - x^2) dx       = pi*a**2/2
    双端混合反常 ∫_0^∞ ln(1+x)/x^(3/2) dx     = 2*pi  (≈ 6.28318531)
    Dirichlet 反常积分 ∫_0^∞ sin(x)/x dx      = pi/2  (≈ 1.57079633)

[3] Wallis 乘积与 Stirling 常数 √(2π) = 2.5066282746 闭环验证:
    m=   10: Wallis 比值 = 1.79473926 (√π=1.77245385) | Stirling a_m = 2.52759712 (偏差 2.10e-02)
    m=  100: Wallis 比值 = 1.77467079 (√π=1.77245385) | Stirling a_m = 2.50871800 (偏差 2.09e-03)
    m= 1000: Wallis 比值 = 1.77267542 (√π=1.77245385) | Stirling a_m = 2.50683717 (偏差 2.09e-04)
    m=10000: Wallis 比值 = 1.77247601 (√π=1.77245385) | Stirling a_m = 2.50664916 (偏差 2.09e-05)

[4] Dirichlet 积分条件收敛 vs 绝对值积分受调和级数托底发散:
    R= 5π: ∫sin(x)/x = 1.633965 (逼近 π/2=1.570796) | ∫|sin x|/x = 2.866737 >= (2/π)H_5 = 1.453615
    R=20π: ∫sin(x)/x = 1.554889 (逼近 π/2=1.570796) | ∫|sin x|/x = 3.748853 >= (2/π)H_20 = 2.290392
    R=50π: ∫sin(x)/x = 1.564431 (逼近 π/2=1.570796) | ∫|sin x|/x = 4.332157 >= (2/π)H_50 = 2.864283
```

### 完整可运行 Python 源码（`scripts/ch08_integration_improper_ftc.py`）

```python
"""
第 08 章配套脚本：Darboux 上下和双向夹逼、微积分基本定理（FTC I）前沿推进几何、
反常积分 1/x^p 双向临界分水岭、Dirichlet 积分条件收敛，以及 Wallis 乘积闭环 Stirling 常数 √(2π)。
"""

import math
import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import sympy as sp
from scipy import integrate, special

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
DARBOUX_A = 0.2            # 图 1 左图：积分左端点 a
DARBOUX_B = 2.8            # 图 1 左图：积分右端点 b
DARBOUX_N = 8              # 图 1 左图：可视化展示的等分矩形个数 N（可改为 16、32 观察夹缝缩窄！）
FTC_X = 1.65               # 图 1 右图：累积面积前沿位置 x
FTC_H = 0.36               # 图 1 右图：向右推进的小步长 h
DIRICHLET_R_MAX = 36.0     # 图 2 右图：Dirichlet 积分上限 R 展示范围
# ==============================================================================


def _demo_integrand(x: np.ndarray | float) -> np.ndarray | float:
    """图 1 所用的光滑正函数 f(x) = 0.28 x^2 + 0.55 sin(1.5x) + 0.95。"""
    return 0.28 * x ** 2 + 0.55 * np.sin(1.5 * x) + 0.95


def _darboux_sums(func, a: float, b: float, n_bins: int, samples_per_bin: int = 80) -> tuple[float, float, np.ndarray, np.ndarray, np.ndarray]:
    """计算 n_bins 等分分割下的 Darboux 下和 L(f, P) 与上和 U(f, P)。"""
    edges = np.linspace(a, b, n_bins + 1)
    dx = (b - a) / n_bins
    lows, highs = np.empty(n_bins), np.empty(n_bins)
    for i in range(n_bins):
        vals = func(np.linspace(edges[i], edges[i + 1], samples_per_bin))
        lows[i], highs[i] = float(np.min(vals)), float(np.max(vals))
    return float(np.sum(lows) * dx), float(np.sum(highs) * dx), edges, lows, highs


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 08 章 Darboux 夹逼、FTC/分部积分、Wallis-Stirling √(2π) 闭环与反常积分验证。"""
    print("=" * 78)
    print("第 08 章核心数学命题：SymPy 符号与 NumPy / SciPy 数值验证")
    print("=" * 78)

    exact_val, _ = integrate.quad(_demo_integrand, DARBOUX_A, DARBOUX_B, epsabs=1e-13, epsrel=1e-13)
    print(f"[1] Darboux 上下和双向夹逼验证（真实积分值 = {exact_val:.10f}）:")
    for n_bins in [8, 32, 128, 512]:
        low_s, up_s, _, _, _ = _darboux_sums(_demo_integrand, DARBOUX_A, DARBOUX_B, n_bins)
        print(f"    N={n_bins:>3d}: L(f,P) = {low_s:.8f} <= I <= U(f,P) = {up_s:.8f} | 夹缝 U - L = {up_s - low_s:.6f}")

    x, a = sp.symbols("x a", real=True, positive=True)
    int_ibp = sp.simplify(sp.integrate(sp.exp(x) * sp.sin(x), (x, 0, sp.pi)))
    int_semicircle = sp.simplify(sp.integrate(sp.sqrt(a ** 2 - x ** 2), (x, -a, a)))
    int_mixed = sp.simplify(sp.integrate(sp.log(1 + x) / x ** sp.Rational(3, 2), (x, 0, sp.oo)))
    int_dirichlet = sp.integrate(sp.sin(x) / x, (x, 0, sp.oo))
    print("\n[2] SymPy 经典定积分与反常积分符号验证:")
    print(f"    回环分部积分 ∫_0^π e^x sin(x) dx          = {int_ibp}  (≈ {float(int_ibp):.8f})")
    print(f"    三角换元半圆 ∫_-a^a √(a^2 - x^2) dx       = {int_semicircle}")
    print(f"    双端混合反常 ∫_0^∞ ln(1+x)/x^(3/2) dx     = {int_mixed}  (≈ {float(int_mixed):.8f})")
    print(f"    Dirichlet 反常积分 ∫_0^∞ sin(x)/x dx      = {int_dirichlet}  (≈ {float(int_dirichlet):.8f})")

    print(f"\n[3] Wallis 乘积与 Stirling 常数 √(2π) = {math.sqrt(2 * math.pi):.10f} 闭环验证:")
    for m in [10, 100, 1000, 10000]:
        log_wallis = 2 * m * math.log(2.0) + 2 * math.lgamma(m + 1) - math.lgamma(2 * m + 1) - 0.5 * math.log(m)
        log_am = math.lgamma(m + 1) - (m + 0.5) * math.log(m) + m
        am_val = math.exp(log_am)
        print(f"    m={m:>5d}: Wallis 比值 = {math.exp(log_wallis):.8f} (√π={math.sqrt(math.pi):.8f}) | "
              f"Stirling a_m = {am_val:.8f} (偏差 {am_val - math.sqrt(2 * math.pi):.2e})")

    print("\n[4] Dirichlet 积分条件收敛 vs 绝对值积分受调和级数托底发散:")
    for n_pi in [5, 20, 50]:
        si_val, _ = special.sici(n_pi * math.pi)
        abs_int = sum(integrate.quad(lambda t: abs(math.sin(t)) / t, (k - 1) * math.pi, k * math.pi)[0] for k in range(1, n_pi + 1))
        harm_lb = (2.0 / math.pi) * sum(1.0 / k for k in range(1, n_pi + 1))
        print(f"    R={n_pi:>2d}π: ∫sin(x)/x = {si_val:.6f} (逼近 π/2={math.pi/2:.6f}) | "
              f"∫|sin x|/x = {abs_int:.6f} >= (2/π)H_{n_pi} = {harm_lb:.6f}")
    print("=" * 78)


def plot_darboux_and_ftc() -> None:
    """绘制图 1：Darboux 上下和双向夹逼 + 微积分基本定理（FTC I）前沿增量几何。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 5.9))

    xs = np.linspace(DARBOUX_A, DARBOUX_B, 500)
    ys = _demo_integrand(xs)
    low_s, up_s, edges, lows, highs = _darboux_sums(_demo_integrand, DARBOUX_A, DARBOUX_B, DARBOUX_N)
    low_64, up_64, _, _, _ = _darboux_sums(_demo_integrand, DARBOUX_A, DARBOUX_B, 64)
    dx = (DARBOUX_B - DARBOUX_A) / DARBOUX_N
    exact_val, _ = integrate.quad(_demo_integrand, DARBOUX_A, DARBOUX_B)

    ax1.bar(edges[:-1], lows, width=dx, align="edge", color=PALETTE["blue"], alpha=0.28,
            edgecolor=PALETTE["blue"], linewidth=1.1, zorder=2,
            label=rf"Darboux 下和 $L(f, P) = \sum m_i \Delta x_i \approx {low_s:.3f}$")
    ax1.bar(edges[:-1], highs - lows, bottom=lows, width=dx, align="edge", color=PALETTE["orange"], alpha=0.35,
            edgecolor=PALETTE["orange"], linewidth=1.2, hatch="///", zorder=3,
            label=rf"上下差值夹缝 $U - L = \sum (M_i - m_i)\Delta x_i \approx {up_s - low_s:.3f}$")
    ax1.plot(xs, ys, color=PALETTE["dark"], linewidth=2.6, zorder=5,
             label=rf"$f(x)$（真实积分 $\int_a^b f = {exact_val:.3f}$）")

    idx_hi = 5
    ax1.annotate(rf"第 {idx_hi+1} 小段 $[x_{idx_hi}, x_{idx_hi+1}]$：" + "\n" +
                 r"顶边 $M_i = \sup f$，底边 $m_i = \inf f$" + "\n" +
                 r"加细分割 $\Rightarrow$ 橙色夹缝面积 $\to 0$！",
                 xy=(edges[idx_hi] + 0.5 * dx, 0.5 * (lows[idx_hi] + highs[idx_hi])), xytext=(0.32, 2.38),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.6),
                 fontsize=8.2, color=PALETTE["dark"], linespacing=1.36,
                 bbox=dict(boxstyle="round,pad=0.28", facecolor="#fff8ee", edgecolor=PALETTE["orange"], alpha=0.95))
    ax1.text(1.52, 0.42, rf"加密收敛对照：" + "\n" + rf"$N = {DARBOUX_N}$：$U - L = {up_s - low_s:.3f}$" + "\n" +
             rf"$N = 64$：$U - L = {up_64 - low_64:.3f}$",
             ha="center", va="center", fontsize=8.3, color=PALETTE["blue"], fontweight="bold", linespacing=1.36,
             bbox=dict(boxstyle="round,pad=0.28", facecolor="#f2f7fd", edgecolor=PALETTE["blue"], alpha=0.95))

    ax1.set_xlim(0.05, 2.95)
    ax1.set_ylim(0.0, 3.85)
    ax1.set_xlabel(r"分割区间 $x \in [0.2,\; 2.8]$（当前 $N = 8$ 等分）")
    ax1.set_ylabel("函数值 $f(x)$")
    ax1.set_title(r"Darboux 上下和的双向夹逼：夹缝可任意小 $\Leftrightarrow$ Riemann 可积", fontsize=10.9, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=7.8, framealpha=0.95)

    x_ftc = np.linspace(0.0, 2.95, 500)
    ax2.plot(x_ftc, _demo_integrand(x_ftc), color=PALETTE["dark"], linewidth=2.6, zorder=5, label=r"连续被积函数 $f(t)$")
    x_cum = np.linspace(DARBOUX_A, FTC_X, 300)
    x_strip = np.linspace(FTC_X, FTC_X + FTC_H, 120)
    y_strip = _demo_integrand(x_strip)
    m_h, M_h = float(np.min(y_strip)), float(np.max(y_strip))
    fx_val = float(_demo_integrand(FTC_X))

    ax2.fill_between(x_cum, 0.0, _demo_integrand(x_cum), color=PALETTE["blue"], alpha=0.22, zorder=2,
                     label=r"已累积面积 $F(x) = \int_a^x f(t)\,dt$")
    ax2.fill_between(x_strip, 0.0, y_strip, color=PALETTE["green"], alpha=0.38, zorder=3,
                     label=r"前沿增量 $\Delta F = F(x+h) - F(x) = \int_x^{x+h} f(t)\,dt$")
    ax2.plot([FTC_X, FTC_X + FTC_H, FTC_X + FTC_H, FTC_X, FTC_X], [0, 0, M_h, M_h, 0],
             color=PALETTE["red"], linestyle="--", linewidth=1.6, zorder=6,
             label=r"窄条上下夹逼：$m_h \cdot h \leq \Delta F \leq M_h \cdot h$")
    ax2.axhline(m_h, xmin=FTC_X / 2.95, xmax=(FTC_X + FTC_H) / 2.95, color=PALETTE["red"], linestyle=":", linewidth=1.6, zorder=6)
    ax2.scatter([FTC_X], [fx_val], color=PALETTE["green"], s=85, edgecolor="white", linewidth=1.0, zorder=8)
    ax2.axvline(FTC_X, color=PALETTE["green"], linestyle=":", linewidth=1.3, alpha=0.8)

    ax2.annotate("", xy=(FTC_X + FTC_H, 0.20), xytext=(FTC_X, 0.20), arrowprops=dict(arrowstyle="<->", color=PALETTE["green"], lw=2.0))
    ax2.text(FTC_X + 0.5 * FTC_H, 0.28, r"步长 $h$", ha="center", va="bottom", fontsize=8.6, color=PALETTE["green"], fontweight="bold")
    ax2.text(0.5 * (DARBOUX_A + FTC_X), 0.72, r"面积 $F(x)$", ha="center", va="center", fontsize=10.5, color=PALETTE["blue"], fontweight="bold")
    ax2.annotate(r"前沿水柱高度 $f(x)$！" + "\n" + r"$\frac{F(x+h) - F(x)}{h} \in [m_h,\; M_h]$" + "\n" +
                 r"当 $h \to 0$ 且 $f$ 在 $x$ 连续：" + "\n" + r"$m_h,\; M_h \to f(x) \;\Rightarrow\; F'(x) = f(x)$！",
                 xy=(FTC_X + 0.04, fx_val + 0.05), xytext=(0.24, 2.28),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=1.6),
                 fontsize=8.3, color=PALETTE["dark"], linespacing=1.38,
                 bbox=dict(boxstyle="round,pad=0.30", facecolor="#f4fbf4", edgecolor=PALETTE["green"], alpha=0.95))

    ax2.set_xlim(0.0, 2.95)
    ax2.set_ylim(0.0, 3.85)
    ax2.set_xlabel("积分变量 $t$")
    ax2.set_ylabel("被积函数 $f(t)$")
    ax2.set_title("微积分基本定理（FTC I）几何本质：面积增速等于前沿高度", fontsize=10.9, fontweight="bold")
    ax2.legend(loc="upper left", fontsize=7.6, framealpha=0.95)

    fig.suptitle("第 08 章核心直觉（一）：Darboux 上下和双向夹逼与微积分基本定理", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch08_darboux_and_ftc.png")
    plt.close(fig)


def plot_improper_p_and_dirichlet() -> None:
    """绘制图 2：反常积分 1/x^p 双向临界曲线 + Dirichlet 积分条件收敛 vs 绝对发散。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 5.9))

    x_l = np.linspace(0.06, 1.0, 300)
    x_r = np.linspace(1.0, 5.2, 400)
    x_all = np.concatenate([x_l, x_r[1:]])

    ax1.plot(x_all, x_all ** (-0.6), color=PALETTE["green"], linewidth=2.4, zorder=4,
             label=r"$p = 0.6 < 1$：原点区 $(0, 1]$ 收敛（$=2.5$），无穷尾 $[1, \infty)$ 发散")
    ax1.plot(x_all, x_all ** (-1.0), color=PALETTE["red"], linewidth=2.8, linestyle="--", zorder=5,
             label=r"$p = 1.0$ 临界线 $1/x$：原点与无穷尾两侧全部发散！")
    ax1.plot(x_all, x_all ** (-1.8), color=PALETTE["blue"], linewidth=2.4, zorder=4,
             label=r"$p = 1.8 > 1$：无穷尾 $[1, \infty)$ 收敛（$=1.25$），原点区 $(0, 1]$ 发散")
    ax1.fill_between(x_l, 0.0, x_l ** (-0.6), color=PALETTE["green"], alpha=0.16, zorder=1)
    ax1.fill_between(x_r, 0.0, x_r ** (-1.8), color=PALETTE["blue"], alpha=0.18, zorder=1)
    ax1.axvline(1.0, color=PALETTE["dark"], linestyle=":", linewidth=1.6, zorder=6)
    ax1.scatter([1.0], [1.0], color=PALETTE["dark"], s=72, zorder=7)

    ax1.annotate(r"原点瑕点战场 $(0, 1]$" + "\n" + r"要求冲高别太猛：$p < 1$ 收敛！" + "\n" +
                 r"（绿色阴影面积 $= \frac{1}{1-0.6} = 2.5$）",
                 xy=(0.45, 0.45 ** (-0.6)), xytext=(1.25, 3.05),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=1.5),
                 fontsize=8.2, color=PALETTE["dark"], linespacing=1.36,
                 bbox=dict(boxstyle="round,pad=0.28", facecolor="#f4fbf4", edgecolor=PALETTE["green"], alpha=0.95))
    ax1.annotate(r"无穷远尾战场 $[1, +\infty)$" + "\n" + r"要求衰减得够快：$p > 1$ 收敛！" + "\n" +
                 r"（蓝色阴影面积 $= \frac{1}{1.8-1} = 1.25$）",
                 xy=(2.35, 2.35 ** (-1.8)), xytext=(2.22, 1.55),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.5),
                 fontsize=8.2, color=PALETTE["dark"], linespacing=1.36,
                 bbox=dict(boxstyle="round,pad=0.28", facecolor="#f2f7fd", edgecolor=PALETTE["blue"], alpha=0.95))

    ax1.set_xlim(0.0, 5.2)
    ax1.set_ylim(0.0, 5.35)
    ax1.set_xlabel("自变量 $x$")
    ax1.set_ylabel(r"被积函数 $1/x^p$")
    ax1.set_title(r"反常积分 $1/x^p$ 双向分水岭：原点看 $p < 1$，无穷远看 $p > 1$", fontsize=10.9, fontweight="bold")
    ax1.legend(loc="upper right", fontsize=7.5, framealpha=0.96)

    r_grid = np.linspace(0.05, DIRICHLET_R_MAX, 500)
    si_vals, _ = special.sici(r_grid)
    t_fine = np.linspace(1e-6, DIRICHLET_R_MAX, 12000)
    cum_abs_fine = integrate.cumulative_trapezoid(np.abs(np.sin(t_fine)) / t_fine, t_fine, initial=0.0)
    abs_vals = np.interp(r_grid, t_fine, cum_abs_fine)

    ax2.axhline(0.5 * math.pi, color=PALETTE["red"], linestyle="--", linewidth=1.8, zorder=4,
                label=rf"精确极限 $\int_0^\infty \frac{{\sin x}}{{x}}\,dx = \frac{{\pi}}{{2}} \approx {0.5*math.pi:.4f}$")
    ax2.plot(r_grid, si_vals, color=PALETTE["blue"], linewidth=2.5, zorder=5,
             label=r"Dirichlet 积分 $\mathrm{Si}(R) = \int_0^R \frac{\sin x}{x}\,dx$（正负抵消，条件收敛！）")
    ax2.plot(r_grid, abs_vals, color=PALETTE["orange"], linewidth=2.5, zorder=5,
             label=r"绝对值积分 $\int_0^R \frac{|\sin x|}{x}\,dx$（受 $\frac{2}{\pi}H_n$ 托底，发散至 $+\infty$！）")
    k_pis = np.array([1, 2, 3, 4]) * math.pi
    si_pis, _ = special.sici(k_pis)
    ax2.scatter(k_pis, si_pis, color=PALETTE["blue"], s=45, zorder=7)

    ax2.annotate(r"正负波瓣交替抵消：" + "\n" + r"振幅 $O(1/R) \to 0$，死死锁在 $\frac{\pi}{2}$！",
                 xy=(4 * math.pi, float(si_pis[3])), xytext=(14.0, 0.52),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.5),
                 fontsize=8.3, color=PALETTE["blue"], fontweight="bold", linespacing=1.36,
                 bbox=dict(boxstyle="round,pad=0.28", facecolor="#f2f7fd", edgecolor=PALETTE["blue"], alpha=0.95))
    ax2.annotate(r"加绝对值后失去抵消：" + "\n" + r"每跨一个 $\pi$ 至少增 $\frac{2}{k\pi}$，" + "\n" + r"化为调和级数永不封顶！",
                 xy=(25.0, float(np.interp(25.0, r_grid, abs_vals))), xytext=(20.2, 3.78),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.5),
                 fontsize=8.2, color=PALETTE["dark"], linespacing=1.36,
                 bbox=dict(boxstyle="round,pad=0.28", facecolor="#fff8ee", edgecolor=PALETTE["orange"], alpha=0.95))

    ax2.set_xlim(0.0, DIRICHLET_R_MAX)
    ax2.set_ylim(0.0, 4.75)
    ax2.set_xlabel("积分上限 $R$")
    ax2.set_ylabel("积分累积值")
    ax2.set_title(r"条件收敛反常积分典范：$\int_0^\infty \frac{\sin x}{x}\,dx$ 收敛但绝非绝对收敛", fontsize=10.8, fontweight="bold")
    ax2.legend(loc="upper left", fontsize=7.6, framealpha=0.96)

    fig.suptitle("第 08 章核心直觉（二）：反常积分的双向临界与条件收敛奇观", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch08_improper_p_and_dirichlet.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_darboux_and_ftc()
    plot_improper_p_and_dirichlet()
```

---

## 7. 本章小结与分级刻意练习

### 核心脉络与 4 条记忆锚点
1. **积分本体不是“求导的逆”，而是 Darboux 上下夹逼**：$f \in \mathcal{R}([a, b]) \iff$ 存在分割使上下和夹缝 $U(f, P) - L(f, P) < \varepsilon$。闭区间**连续函数**（靠 Heine-Cantor 一致连续）与**单调函数**（靠裂项相消）皆可积；但密集震荡的 Dirichlet 函数 $\mathbf{1}_{\mathbb{Q}}$ 在 Riemann 意义下不可积。
2. **微积分基本定理（FTC I & II）架起世纪之桥**：**FTC I** 说明只要被积函数在 $x_0$ 连续，变上限面积增速 $F'(x_0) = f(x_0)$；**FTC II** 说明只要 $f$ 可积且存在连续原函数 $G$（$G'=f$），便有 $\int_a^b f = G(b) - G(a)$——严防在内部瑕点直接硬套 FTC II！
3. **分部积分与换元积分是计算与证明双核引擎**：分部积分不仅带来**带积分余项的泰勒公式**（直接统一第 07 章 Lagrange 余项），更通过 **Wallis 积分递推**与 **Wallis 乘积**，无黑箱补齐了第 03 章 **Stirling 公式的精确常数 $\sqrt{2\pi}$ 与 Robbins 上界**！
4. **反常积分的双向镜像与条件收敛**：对 $1/x^p$，无穷远 $[1, \infty)$ 看 **$p > 1$**，原点瑕点 $(0, 1]$ 看 **$p < 1$**；双侧/内部瑕点必须**各支独立收敛**；以 $\int_0^\infty \frac{\sin x}{x}\,dx$ 为代表的震荡反常积分可由 **Dirichlet 判别法**证条件收敛，但套上绝对值即化为发散的调和级数。

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题
1. **积分学四大误区体检**（判断正误，假命题必须给出反例！）：
   - （a）若 $f \in \mathcal{R}([a, b])$，则 $f$ 在 $[a, b]$ 上必定存在原函数 $G$（满足 $\forall x,\; G'(x) = f(x)$）；
   - （b）若 $f \in C([a, b])$ 且 $f(x) \ge 0$，又知 $\int_a^b f(x)\,dx = 0$，则必有 $\forall x \in [a, b],\; f(x) = 0$；
   - （c）若把（b）中的“连续”削弱为“仅 Riemann 可积”，结论依然成立；
   - （d）若反常积分 $\int_1^{+\infty} f(x)\,dx$ 收敛且 $f$ 连续，则必有 $\lim_{x \to +\infty} f(x) = 0$！（*警惕！第 05 章级数有通项归零必要条件，反常积分还有吗？！*）
2. **Thomae 爆米花函数竟然 Riemann 可积！**：回想第 06 章只在所有无理点连续、在所有有理点取 $1/q$ 的 Thomae 函数 $T(x)$。简述思路证明它在 $[0, 1]$ 上 **Riemann 可积且 $\int_0^1 T(x)\,dx = 0$**！（*提示：对任意 $\varepsilon > 0$，在 $[0, 1]$ 中满足 $T(x) \ge \varepsilon/2$ 的有理点只有**有限多个**！把这有限多个点用极窄区间罩起来！*）

#### 🟡 计算与手推证明题
3. **利用 Riemann 和定义求离散级数极限（积分化归神技！）**：将下列极限改写为 $[0, 1]$ 上的 Riemann 和并精确求值：
   $$\lim_{n \to \infty} \sum_{k=1}^{n} \frac{n}{n^2 + k^2}$$
4. **King's Property（对称换元杀手锏！）**：
   - 利用换元 $u = a + b - x$ 证明对任意连续函数 $f \in C([a, b])$ 恒有 $\displaystyle \int_a^b f(x)\,dx = \int_a^b f(a + b - x)\,dx$；
   - 立刻用它 2 行秒杀看起来极其吓人的积分：$\displaystyle \int_{0}^{\pi/2} \frac{\sin^{2027} x}{\sin^{2027} x + \cos^{2027} x}\,dx$！
5. **Fresnel 光学反常积分的敛散性判定**：证明反常积分 $\displaystyle \int_{0}^{+\infty} \sin(x^2)\,dx$ **收敛**！（*提示：先作换元 $u = x^2$，把高频振荡转化为 $\int_0^\infty \frac{\sin u}{2\sqrt{u}}\,du$，再套用 Dirichlet 判别法！*）

#### 🔵 Python 探索与验证题
6. 打开 [`scripts/ch08_integration_improper_ftc.py`](../scripts/ch08_integration_improper_ftc.py)：
   - 在代码中验证练习 5 的 Fresnel 积分：用 `scipy.integrate.quad` 或 `scipy.special.fresnel` 计算 $\int_0^{+\infty} \sin(x^2)\,dx$，核验它是否精准等于 $\sqrt{\dfrac{\pi}{8}} \approx 0.62665707$！
   - 把顶部参数 `DARBOUX_N` 从 `8` 依次改成 `16`、`32`，重新运行并直观看见图 1 左图中的橙色斜线夹缝如何迅速贴平压扁至几乎消失！

---

<details>
<summary><strong>点击查看全部练习的分步参考解答（请先独立思考后再展开）</strong></summary>

#### 练习 1 解答
- **（a）假！** 反例：阶跃函数 $f(x) = \mathbf{1}_{[0, 1]}(x)$ 在 $[-1, 1]$ 上单调递增，由定理 8.3 必可积；但它在 $0$ 处有跳跃间断，由第 07 章 Darboux 性质知它绝不存在原函数！
- **（b）真！** 反证法：若存在 $x_0 \in [a, b]$ 使 $f(x_0) > 0$，由连续性与局部保号性（第 06 章定理 6.2（3）），存在一小段子区间 $[c, d] \subseteq [a, b]$（$c < d$）使该段上恒有 $f(x) \ge \frac{1}{2}f(x_0) > 0$，于是 $\int_a^b f \ge \int_c^d f \ge \frac{1}{2}f(x_0)(d - c) > 0$，矛盾！
- **（c）假！** 反例：取 $f(x) = 0$（$x \neq 0.5$）而 $f(0.5) = 1$ 在 $[0, 1]$ 上，显然 $f \ge 0$ 且可积、积分 $= 0$，但 $f(0.5) = 1 \neq 0$！
- **（d）假！（极经典震撼反例！）** 在每个正整数 $n \ge 2$ 处立起一座底宽为 $\frac{1}{2^n}$、高为 $1$ 的尖三角帐篷（其余地方全为 $0$），函数 $f$ 处处连续非负，每座帐篷面积仅 $\frac{1}{2 \cdot 2^n}$，总积分 $\int_1^\infty f(x)\,dx = \sum_{n=2}^\infty \frac{1}{2^{n+1}} = \frac{1}{4} < \infty$ 完美收敛——但对所有整数 $n \ge 2$ 恒有 $f(n) = 1$，故 $\lim_{x\to+\infty} f(x)$ **绝不为 $0$（甚至不存在！）**！

#### 练习 2 解答
1. 下和显然恒为 $0$：因为任何非空小区间内都有无理数（$T = 0$），故 $m_i = 0 \implies L(T, P) \equiv 0$；
2. 任给 $\varepsilon > 0$。满足 $T(x) = \frac{1}{q} \ge \frac{\varepsilon}{2}$ 的最简分数分母满足 $q \le \frac{2}{\varepsilon}$，这样的有理点在 $[0, 1]$ 内**只有有限多个**，记其个数为 $K$！
3. 构造分割 $P$：用 $K$ 个总长度严格小于 $\frac{\varepsilon}{2}$ 的极窄小区间把这 $K$ 个“高点”全部严密罩住（每个小区间上 $M_i \le 1$，总面积贡献 $< 1 \cdot \frac{\varepsilon}{2} = \frac{\varepsilon}{2}$）；
4. 剩下的所有区间里不包含任何 $T \ge \frac{\varepsilon}{2}$ 的点，故每段 $M_i < \frac{\varepsilon}{2}$，总面积贡献 $< \frac{\varepsilon}{2} \cdot 1 = \frac{\varepsilon}{2}$！
5. 合并得 $U(T, P) - L(T, P) = U(T, P) < \frac{\varepsilon}{2} + \frac{\varepsilon}{2} = \varepsilon$！由 Darboux 准则 8.1，$T \in \mathcal{R}([0, 1])$ 且 $\int_0^1 T(x)\,dx = 0$！$\blacksquare$

#### 练习 3 解答
提取因子 $\frac{1}{n}$ 改写为 $[0, 1]$ 的 $n$ 等分右端点 Riemann 和：
$$\sum_{k=1}^{n} \frac{n}{n^2 + k^2} = \frac{1}{n}\sum_{k=1}^{n} \frac{1}{1 + (k / n)^2}$$
令 $f(x) := \dfrac{1}{1 + x^2} \in C([0, 1])$，上式恰好是 $f$ 在 $[0, 1]$ 等分分割下的 Riemann 和！由定理 8.2 可积性与 FTC II：
$$\lim_{n \to \infty} \sum_{k=1}^{n} \frac{n}{n^2 + k^2} = \int_{0}^{1} \frac{1}{1 + x^2}\,dx = \Bigl[\arctan x\Bigr]_{0}^{1} = \frac{\pi}{4} - 0 = \frac{\pi}{4} \qquad \blacksquare$$

#### 练习 4 解答
1. 令 $u = a + b - x$，则 $du = -dx$，$x = a \implies u = b$，$x = b \implies u = a$。由换元法则 8.8：
   $$\int_{a}^{b} f(x)\,dx = \int_{b}^{a} f(a + b - u)(-du) = \int_{a}^{b} f(a + b - u)\,du$$
2. 记 $I := \int_{0}^{\pi/2} \frac{\sin^{2027} x}{\sin^{2027} x + \cos^{2027} x}\,dx$。套用 King's Property（$u = \frac{\pi}{2} - x$，注意 $\sin(\frac{\pi}{2}-x) = \cos x,\; \cos(\frac{\pi}{2}-x) = \sin x$）：
   $$I = \int_{0}^{\pi/2} \frac{\cos^{2027} x}{\cos^{2027} x + \sin^{2027} x}\,dx$$
   两式相加，分子分母完全相等约成 $1$！
   $$2I = \int_{0}^{\pi/2} 1\,dx = \frac{\pi}{2} \implies \mathbf{I = \frac{\pi}{4}} \qquad \blacksquare$$

#### 练习 5 解答
拆成 $\int_0^1 \sin(x^2)\,dx$（连续有限常积分）与 $\int_1^{+\infty} \sin(x^2)\,dx$。对后一支作换元 $u = x^2$（$x = \sqrt{u},\; dx = \frac{du}{2\sqrt{u}}$，$u \in [1, +\infty)$）：
$$\int_{1}^{+\infty} \sin(x^2)\,dx = \frac{1}{2}\int_{1}^{+\infty} \frac{\sin u}{\sqrt{u}}\,du$$
检验 **Dirichlet 判别法（定理 8.12（3））**：
- $f(u) = \sin u$ 的变上限积分 $\left|\int_1^R \sin u\,du\right| = |\cos 1 - \cos R| \le 2$ 在 $[1, +\infty)$ 上有界；
- $g(u) = \frac{1}{\sqrt{u}} \in C^1([1, +\infty))$ 严格单调递减且 $\lim_{u\to+\infty} g(u) = 0$。
故 $\int_1^{+\infty} \frac{\sin u}{\sqrt{u}}\,du$ 收敛，从而 Fresnel 积分 $\int_0^{+\infty} \sin(x^2)\,dx$ **严格收敛**！（*有趣的是，这里被积函数 $\sin(x^2)$ 在 $x \to \infty$ 时甚至不趋于 $0$，全靠越震越密才抵消收敛！*）$\blacksquare$

#### 练习 6 解答
利用 `scipy.special.fresnel`（其定义为 $S(z) = \int_0^z \sin(\frac{\pi}{2} t^2)\,dt \to \frac{1}{2}$），换元 $x = \sqrt{\frac{\pi}{2}} t$ 得 $\int_0^\infty \sin(x^2)\,dx = \sqrt{\frac{\pi}{2}} \cdot \frac{1}{2} = \sqrt{\frac{\pi}{8}} \approx 0.6266570687$！当把 `DARBOUX_N` 从 `8` 依次翻倍到 `16`、`32`，夹缝 $U - L$ 将按精确的 $O(1/N)$ 律从 `0.501` 依次砍半为 `0.251` 与 `0.125`！

</details>
