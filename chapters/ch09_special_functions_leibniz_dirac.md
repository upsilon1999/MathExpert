# 第 09 章：特殊函数、含参变量积分与 Dirac $\delta$

> **第 2 卷 · 一元微积分与实分析基础（5 / 5 · 本卷收官）**

---

## 1. 章节导读与知识坐标

- **前置依赖**：[第 02 章：映射、函数、实数完备性与上下确界](./ch02_maps_reals_sup_inf.md)（$\sup/\inf$ 与完备性公理）、[第 05 章：数列极限、级数收敛与自然常数 $e$](./ch05_sequences_series_e.md)（Bolzano-Weierstrass 定理、夹逼定理、$p$-级数与欧拉-马歇罗尼常数 $\gamma$）、[第 06 章：函数极限、连续性与 Lipschitz 连续](./ch06_limits_continuity_lipschitz.md)（Heine-Cantor 一致连续定理）、[第 07 章：一元微分学、中值定理与泰勒展开](./ch07_differentiation_mvt_taylor.md)（Lagrange 中值定理、洛必达法则、Young 不等式、一元凸函数三弦斜率与 Cauchy 光滑非解析函数 $e^{-1/x^2}$），以及 [第 08 章：一元积分学、反常积分与微积分基本定理](./ch08_integration_improper_ftc.md)（Darboux 积分、积分 Cauchy-Schwarz 不等式、积分中值定理、FTC I & II、分部/换元积分、双向 $p$-反常积分与 **Dirichlet 积分 $\int_0^\infty \frac{\sin x}{x}\,dx$ 遗留精确值悬念**！）。
- **本章核心问题**：
  1. 当被积函数和积分上下限同时依赖外部参数 $x$（如 $F(x) = \int_{a(x)}^{b(x)} f(x, t)\,dt$ 或无穷区间 $\int_a^\infty f(x, t)\,dt$）时，什么时候可以把求导号 $\frac{d}{dx}$ 安全地“推入”积分号内部（**Leibniz 积分号下求导法则**）？为什么这招不仅能纯一维无循环攻克**高斯积分 $\int_{-\infty}^\infty e^{-x^2}\,dx = \sqrt{\pi}$** 与第 08 章悬而未决的 **Dirichlet 积分精确值 $\frac{\pi}{2}$**，却又为什么在缺乏控制函数时会彻底翻车？
  2. 把阶乘 $n!$ 光滑延拓到连续实数时，明明存在无穷多条光滑曲线（如 $e^{\sin(2\pi x)}\Gamma(x)$）全都穿过 $(1, 0!), (2, 1!), (3, 2!), \dots$，**Gamma 函数 $\Gamma(z)$** 究竟凭什么成为**唯一**的标准延拓（**Bohr-Mollerup 唯一性定理**）？它与 **Beta 函数 $B(\alpha, \beta)$**、**Digamma 函数 $\psi(z)$** 以及**误差函数 $\mathrm{erf}(x)$** 之间存在哪些精密恒等式与非渐近尾界？
  3. 论文与物理公式中随处可见的 **Dirac $\delta(x)$** 宣称“在 $0$ 处无穷大、在其余处全为 $0$、总面积却等于 $1$”——这在普通 Riemann 积分意义下明明是彻头彻尾的逻辑矛盾！现代分析究竟如何借助**广义函数（分布）**与**恒等逼近序列（如高斯窄峰序列 $\phi_\sigma$）**，把 $\delta(x)$ 铸造成完全严格且威力无穷的数学工具？
- **本章知识清单**：
  - 闭矩形上的连续性与一致连续性、**固定区间与变上下限 Leibniz 积分号下求导法则**；
  - 含参变量反常积分的**一致收敛**、**Weierstrass $M$-控制函数判别法**、**无穷区间 Leibniz 法则**及无控制条件失效反例；
  - **纯一维无循环证明高斯积分 $\int_{-\infty}^\infty e^{-x^2}\,dx = \sqrt{\pi}$** 与**跨章闭环第 08 章 Dirichlet 积分 $\int_0^\infty \frac{\sin x}{x}\,dx = \frac{\pi}{2}$**；
  - **Gamma 函数 $\Gamma(z)$**（递推律、阶乘与半整数值、负实轴极点延拓与留数、对数严格凸性、**Bohr-Mollerup 唯一性定理**、Gauss 极限公式、Legendre 倍元公式与 Euler 反射公式）；
  - **Beta 函数 $B(\alpha, \beta)$**（对称性、三角与无穷区间等价形式、纯一维严格证明 **Beta-Gamma 基本关系式** $B(\alpha,\beta) = \frac{\Gamma(\alpha)\Gamma(\beta)}{\Gamma(\alpha+\beta)}$）；
  - **Digamma 函数 $\psi(z)$ 与 Trigamma 函数 $\psi_1(z)$**（递推律、严证 $\psi(1) = -\gamma$ 与调和数桥梁、无穷级数表示及 $\psi_1(1) = \frac{\pi^2}{6}$）；
  - **误差函数 $\mathrm{erf}(x)$ 与互补误差函数 $\mathrm{erfc}(x)$**（幂级数展开、标准正态积分换算、**Mill's Ratio 双向严格夹逼界**与 **Chernoff 高斯尾界 $e^{-x^2}$**）；
  - **Dirac $\delta(x)$ 广义函数**（测试函数空间 $C_c^\infty(\mathbb{R})$ 与 Bump 函数、分布泛函定义、**恒等逼近筛选定理**完整证明、线性缩放/复合零点公式、广义导数 $H'(x) = \delta(x)$ 与 $\delta^2$ 不可乘警告）。

---

## 2. 从已知出发：突破“初等函数”与“普通函数”的两道天花板

学完第 05–08 章后，你已经握紧了一元微积分的四大王牌工具（极限、连续、微分、积分）。但只要真正翻开分析、概率、微分方程或数理统计论文，迎面就会撞上三堵高墙：

1. **第一堵墙：积分撕裂了“初等函数”的封闭性**
   求导是温柔的——多项式、指数、对数、三角函数无论怎么复合，求导之后永远还是初等函数。但**积分截然不同**！哪怕被积函数简单到只有一行，例如 $e^{-t^2}$、$t^{x-1}e^{-t}$ 或 $t^{\alpha-1}(1-t)^{\beta-1}$，它们的原函数都已经彻底逃出了初等函数的牢笼（第 08 章已提及 Liouville 不可初等积定理）。数学家干脆直面现实：**既然这些“含参变量积分”在数学大厦里天天登场，就把最核心的那几位正式册封、起名立传、研究透彻它们的解析律与恒等式**——这便是 **特殊函数（Special Functions）** 的由来！
2. **第二堵墙：把求导塞进积分号 = 交换两个极限**
   对有限和求导，线性性保证 $\frac{d}{dx}\sum_{k=1}^n f_k(x) = \sum_{k=1}^n f'_k(x)$ 永远无条件成立。可积分是“连续无穷求和”！想写下 $\frac{d}{dx}\int_a^\infty f(x, t)\,dt = \int_a^\infty \frac{\partial f}{\partial x}(x, t)\,dt$，实质上是在强行交换**求导极限 $\lim_{h\to 0}$** 与**积分/无穷区间极限 $\lim_{R\to\infty}$**。正如第 05 章黎曼重排定理所警示：一旦缺少**一致收敛（或控制函数）**这座安全阀，交换极限轻则算丢常数，重则把 $1$ 算成 $0$！
3. **第三堵墙：单点质量 $= 1$ 在普通函数世界里“查无此人”**
   物理与概率中常需要刻画“全部质量 $1$ 死死压在唯一一点 $x = 0$ 上”的理想脉冲。可由第 08 章积分基本性质，若普通函数 $f$ 仅在单点 $x = 0$ 非零而其余点全为 $0$，其积分必然恒等于 $0$，绝无可能等于 $1$！要想打破僵局，必须完成一次范式级跃迁——从**逐点取值函数**升级为**作用在光滑测试函数上的线性泛函（广义函数 / 分布）**。

---

## 3. 核心直觉与几何图像

### 直觉 1：变上下限 Leibniz 求导 = “水箱左右推墙 + 顶部同步升降”
想象一个横跨区间 $[a(x), b(x)]$、顶部曲线为 $y = f(x, t)$ 的二维水箱，水箱总面积就是 $F(x) = \int_{a(x)}^{b(x)} f(x, t)\,dt$。当控制参数 $x$ 微微增加 $dx$ 时，水箱面积为什么会变？仔细拆解，恰好只有**三个独立来源**：
- **右墙向外推**：右边界从 $b(x)$ 移动到 $b(x) + b'(x)\,dx$，多扫进一条高为 $f(x, b(x))$ 的竖直水柱，贡献面积 **$+f(x, b(x))\,b'(x)\,dx$**；
- **左墙向右缩**：左边界从 $a(x)$ 移动到 $a(x) + a'(x)\,dx$，吞掉一条高为 $f(x, a(x))$ 的竖直水柱，贡献面积 **$-f(x, a(x))\,a'(x)\,dx$**；
- **顶部整体抬升**：在原有底盘 $[a(x), b(x)]$ 的每一处 $t$ 上，水面高度抬升了 $\frac{\partial f}{\partial x}(x, t)\,dx$，把所有竖直微条的增高累加起来，贡献面积 **$+\left(\int_{a(x)}^{b(x)} \frac{\partial f}{\partial x}(x, t)\,dt\right)dx$**！
三块拼图合在一起除以 $dx$，就是赫赫有名的 **Leibniz 变限积分求导公式**！

### 直觉 2：$\Gamma(x)$ 的双面人格与 $\psi(x)$ 的“斜率指示灯”
请看后文图 1 左图：
- 在**正半轴 $(0, +\infty)$** 上，$\Gamma(x)$ 像一条极其光滑、向下垂出优美碗底的弹性缆绳，精准穿过每一个离散阶乘点 $(1, 0!), (2, 1!), (3, 2!), (4, 3! = 6)$，并由**对数严格凸性**锁定了唯一形态；
- 紫色虚线 **Digamma 函数 $\psi(x) = \frac{\Gamma'(x)}{\Gamma(x)}$** 就是 $\Gamma(x)$ 的“相对增长率指示灯”：在 $x = 1$ 处它等于 $-\gamma \approx -0.577 < 0$（说明 $\Gamma$ 还在下坡）；当它恰好在 **$x_0 \approx 1.4616$** 处由负穿零变正时，$\Gamma(x)$ 精准触底拿到正半轴唯一极小值 $\Gamma(x_0) \approx 0.8856$；
- 在**负半轴**上，原本的积分早已发散，但顺着递推法则 $\Gamma(x) = \frac{\Gamma(x+1)}{x}$ 倒推延拓后，$\Gamma(x)$ 在每个非正整数 $0, -1, -2, \dots$ 处竖起一排**交替变号的垂直渐近线（一阶极点）**！

### 直觉 3：$\mathrm{erf}(x)$ 的平滑阶跃与高斯尾部的“超指数雪崩”
观察后文图 1 右图及其左下角插图：
- **误差函数 $\mathrm{erf}(x) = \frac{2}{\sqrt{\pi}}\int_0^x e^{-t^2}\,dt$** 是把对称高斯钟形曲线从原点向外扫出的面积，因此天然是一条关于原点奇对称、在 $[-1, +1]$ 之间极其丝滑过渡的 S 形阶跃曲线；
- 而它的余项 **互补误差函数 $\mathrm{erfc}(x) = 1 - \mathrm{erf}(x)$** 衡量高斯尾部的剩余面积——在半对数坐标系中，随着 $x$ 增大它呈抛物线状向下**超指数雪崩**（比任何 $e^{-cx}$ 都快！），并且被仅用一次分部积分推出来的 **Mill's Ratio 红绿双界**死死焊合，比值 $1 + \frac{1}{2x^2} \to 1$！

### 直觉 4：Dirac $\delta(x)$ = “底宽缩成针尖、总面积死守 1”的激光探针
观察后文图 2 左右两图：
- 左图展示了高斯核 $\phi_\sigma(x) = \frac{1}{\sqrt{2\pi}\sigma} e^{-x^2/(2\sigma^2)}$ 随着 $\sigma$ 从 $0.80 \to 0.40 \to 0.20 \to 0.08$ 不断收紧的过程：峰高 $\frac{1}{\sqrt{2\pi}\sigma}$ 拔地而起冲向 $+\infty$，除原点外的一切地方迅速压平归零，但**每一条曲线下方的阴影总面积死守恒等于 $1$**；
- 右图展示了拿这根“单位面积激光探针”沿整条数轴扫描连续函数 $f(x)$ 并做加权平均 $\int \phi_\sigma(u - x)f(u)\,du$ 的神奇效果：当 $\sigma$ 较大时曲线被糊成平滑波浪；随着 $\sigma \to 0^+$，探针的视野彻底锁死在单点 $x$ 极小邻域，输出曲线一毫不差地重现出原函数 $f(x)$——这正是 **Dirac $\delta$ 筛选性质** 与 **恒等逼近定理** 的几何真容！

---

## 4. 严谨定义、核心定理与无跳步推导

### 4.1 含参变量积分与 Leibniz 积分号下求导法则

为保证零跳步、不提前透支第 19 章多元拓扑知识，我们先用**已严格证明的第 05 章 Bolzano-Weierstrass 定理**，6 行补齐闭矩形上二元连续函数的一致连续性引理。

**前置引理（闭矩形上的连续与一致连续性）**
设二元函数 $f(x, t)$ 在闭矩形 $R := [c, d] \times [a, b]$ 上连续，即对任意 $(x_0, t_0) \in R$ 及 $\varepsilon > 0$，存在 $\delta > 0$ 使凡 $(x, t) \in R$ 满足 $|x - x_0| < \delta$ 且 $|t - t_0| < \delta$ 时均有 $|f(x, t) - f(x_0, t_0)| < \varepsilon$。则 $f$ 在 $R$ 上**一致连续**：对任意 $\varepsilon > 0$，存在仅依赖 $\varepsilon$ 的 $\delta > 0$，使对**所有** $(x_1, t_1), (x_2, t_2) \in R$，只要 $|x_1 - x_2| < \delta$ 且 $|t_1 - t_2| < \delta$，必有 $|f(x_1, t_1) - f(x_2, t_2)| < \varepsilon$。

**完整无跳步证明**：
反证法。若 $f$ 在 $R$ 上不一致连续，则存在 $\varepsilon_0 > 0$，对每个 $n \in \mathbb{Z}_+$ 都可挑出一对点 $(x_n, t_n), (u_n, v_n) \in R$ 满足 $|x_n - u_n| < \frac{1}{n}$、$|t_n - v_n| < \frac{1}{n}$，但 $|f(x_n, t_n) - f(u_n, v_n)| \ge \varepsilon_0$。
1. 因 $\{x_n\} \subseteq [c, d]$ 有界，由第 05 章 **Bolzano-Weierstrass 定理（定理 5.4）**，存在收敛子列 $x_{n_k} \to x^* \in [c, d]$；
2. 对应的第二坐标子列 $\{t_{n_k}\} \subseteq [a, b]$ 同样有界，再次应用 Bolzano-Weierstrass 定理，抽出子子列 $t_{n_{k_j}} \to t^* \in [a, b]$（此时 $x_{n_{k_j}}$ 仍收敛于 $x^*$！）；
3. 由 $|u_{n_{k_j}} - x^*| \le |u_{n_{k_j}} - x_{n_{k_j}}| + |x_{n_{k_j}} - x^*| < \frac{1}{n_{k_j}} + |x_{n_{k_j}} - x^*| \to 0$，同理 $v_{n_{k_j}} \to t^*$；
4. 因 $f$ 在点 $(x^*, t^*) \in R$ 连续，故当 $j \to \infty$ 时 $f(x_{n_{k_j}}, t_{n_{k_j}}) \to f(x^*, t^*)$ 且 $f(u_{n_{k_j}}, v_{n_{k_j}}) \to f(x^*, t^*)$，从而 $|f(x_{n_{k_j}}, t_{n_{k_j}}) - f(u_{n_{k_j}}, v_{n_{k_j}})| \to 0$，与恒 $\ge \varepsilon_0$ 矛盾！$\blacksquare$

---

**定理 9.1（固定区间含参积分的连续性与 Leibniz 求导法则）**
设 $R := [c, d] \times [a, b]$，定义含参积分 $F(x) := \displaystyle \int_a^b f(x, t)\,dt$（$x \in [c, d]$）。
1. **连续性**：若 $f(x, t)$ 在 $R$ 上连续，则 $F \in C([c, d])$；
2. **Leibniz 积分号下求导法则（固定区间版）**：若 $f(x, t)$ 与关于 $x$ 的偏导数 $f_x(x, t) := \dfrac{\partial f}{\partial x}(x, t)$ 均在 $R$ 上连续，则 $F \in C^1([c, d])$，且对一切 $x \in [c, d]$（端点取单侧导数）：
   $$F'(x) = \frac{d}{dx}\int_{a}^{b} f(x, t)\,dt = \int_{a}^{b} \frac{\partial f}{\partial x}(x, t)\,dt$$

**完整无跳步证明**：
1. 任给 $\varepsilon > 0$。由前置引理，$f$ 在 $R$ 上一致连续，故存在 $\delta > 0$，凡 $|x - x_0| < \delta$ 且 $t \in [a, b]$（因 $|t - t| = 0 < \delta$）皆有 $|f(x, t) - f(x_0, t)| < \frac{\varepsilon}{b - a}$。由第 08 章积分三角不等式：
   $$|F(x) - F(x_0)| = \left|\int_a^b \bigl(f(x, t) - f(x_0, t)\bigr)\,dt\right| \le \int_a^b |f(x, t) - f(x_0, t)|\,dt < \frac{\varepsilon}{b - a}\cdot (b - a) = \varepsilon$$
   即证 $F \in C([c, d])$！
2. 任取 $x \in [c, d]$ 及 $\varepsilon > 0$。因 $f_x$ 在闭矩形 $R$ 上连续，由前置引理 $f_x$ 在 $R$ 上一致连续，故存在 $\delta > 0$，只要 $|x' - x| < \delta$（$x' \in [c, d]$）且 $t \in [a, b]$，就有 $|f_x(x', t) - f_x(x, t)| < \frac{\varepsilon}{b - a}$。
   对任意满足 $0 < |h| < \delta$ 且 $x + h \in [c, d]$ 的增量 $h$，固定每个 $t \in [a, b]$，对一元函数 $u \mapsto f(u, t)$ 在 $x$ 与 $x + h$ 之间应用第 07 章 **Lagrange 中值定理（定理 7.4）**：存在介于 $x$ 与 $x + h$ 之间的 $\xi_{h, t}$ 使得
   $$\frac{f(x + h, t) - f(x, t)}{h} = f_x(\xi_{h, t}, t)$$
   注意 $|\xi_{h, t} - x| < |h| < \delta$ 对**所有 $t \in [a, b]$ 统一成立**！因此：
   $$\left|\frac{F(x + h) - F(x)}{h} - \int_a^b f_x(x, t)\,dt\right| = \left|\int_a^b \bigl(f_x(\xi_{h, t}, t) - f_x(x, t)\bigr)\,dt\right| \le \int_a^b \left|f_x(\xi_{h, t}, t) - f_x(x, t)\right| dt < \frac{\varepsilon}{b - a}(b - a) = \varepsilon$$
   由导数定义，立证 $F'(x) = \int_a^b f_x(x, t)\,dt$！最后再对连续函数 $f_x$ 应用本定理第（1）条，知 $F' \in C([c, d])$，即 $F \in C^1([c, d])$！$\blacksquare$

---

**定理 9.2（一般变上下限 Leibniz 积分求导公式）**
设 $a(x), b(x)$ 在区间 $I$ 上可导，取值落于闭区间 $[\alpha, \beta]$ 内，且 $f(x, t)$ 与 $f_x(x, t)$ 在 $I \times [\alpha, \beta]$ 上连续。令 $\Phi(x) := \displaystyle \int_{a(x)}^{b(x)} f(x, t)\,dt$，则 $\Phi$ 在 $I$ 上可导且：
$$\frac{d}{dx}\int_{a(x)}^{b(x)} f(x, t)\,dt = f\bigl(x, b(x)\bigr)\,b'(x) - f\bigl(x, a(x)\bigr)\,a'(x) + \int_{a(x)}^{b(x)} \frac{\partial f}{\partial x}(x, t)\,dt$$

**长公式符号解剖表**：

| 符号组件 | 数学身份 | 几何直觉（水箱模型） |
| :--- | :--- | :--- |
| $f(x, b(x))\,b'(x)$ | 上限边界项 | 右墙以速度 $b'(x)$ 向右推进，扫入高度为 $f(x, b(x))$ 的新水柱 |
| $-f(x, a(x))\,a'(x)$ | 下限边界项 | 左墙以速度 $a'(x)$ 向右缩进，吃掉高度为 $f(x, a(x))$ 的旧水柱 |
| $\displaystyle \int_{a(x)}^{b(x)} \frac{\partial f}{\partial x}(x, t)\,dt$ | 内部演化项 | 固定当前水箱底盘 $[a(x), b(x)]$，水面各处按速度 $\frac{\partial f}{\partial x}$ 垂直抬升的净面积变化 |

**完整无跳步证明（不依赖尚未学习的多元链式法则！）**：
固定 $x \in I$，取微小增量 $h \neq 0$ 使 $x + h \in I$。利用第 08 章积分区间可加性（无论端点大小顺序恒成立）：
$$\int_{a(x+h)}^{b(x+h)} f(x+h, t)\,dt = \int_{a(x+h)}^{a(x)} f(x+h, t)\,dt + \int_{a(x)}^{b(x)} f(x+h, t)\,dt + \int_{b(x)}^{b(x+h)} f(x+h, t)\,dt$$
减去 $\Phi(x) = \int_{a(x)}^{b(x)} f(x, t)\,dt$，再利用 $\int_{a(x+h)}^{a(x)} = -\int_{a(x)}^{a(x+h)}$，两端同除以 $h$：
$$\frac{\Phi(x + h) - \Phi(x)}{h} = \underbrace{\frac{1}{h}\int_{b(x)}^{b(x+h)} f(x+h, t)\,dt}_{\text{(I)}} - \underbrace{\frac{1}{h}\int_{a(x)}^{a(x+h)} f(x+h, t)\,dt}_{\text{(II)}} + \underbrace{\int_{a(x)}^{b(x)} \frac{f(x+h, t) - f(x, t)}{h}\,dt}_{\text{(III)}}$$
逐项取 $h \to 0$ 极限：
- **处理 (I)**：对连续一元函数 $t \mapsto f(x+h, t)$ 在以 $b(x)$ 和 $b(x+h)$ 为端点的闭区间上应用第 08 章 **第一积分中值定理（定理 8.5）**（若 $b(x+h)=b(x)$ 则两端均为 $0$，取 $\xi_h = b(x)$ 同样成立）：存在介于 $b(x)$ 与 $b(x+h)$ 之间的 $\xi_h$ 使得：
  $$\text{(I)} = f(x + h, \xi_h) \cdot \frac{b(x + h) - b(x)}{h}$$
  因 $b$ 在 $x$ 处可导必连续，故 $h \to 0 \implies b(x+h) \to b(x)$，由夹逼定理得 $\xi_h \to b(x)$！又因 $f$ 在点 $(x, b(x))$ 连续，故 $f(x + h, \xi_h) \to f(x, b(x))$，且 $\frac{b(x+h) - b(x)}{h} \to b'(x)$，立得 $\text{(I)} \to f(x, b(x))\,b'(x)$；
- **处理 (II)**：完全对称，存在介于 $a(x)$ 与 $a(x+h)$ 之间的 $\eta_h \to a(x)$，故 $\text{(II)} \to f(x, a(x))\,a'(x)$；
- **处理 (III)**：积分限 $a(x), b(x)$ 此时已锁定为常数，直接调用**定理 9.1（2）**，立得 $\text{(III)} \to \int_{a(x)}^{b(x)} f_x(x, t)\,dt$！
三项相加即证！$\blacksquare$

---

当积分上限变成 $+\infty$（或端点有瑕点）时，闭矩形不再有界，前置引理的一致连续性自动失效！此时必须请出分析学里最重要的“统一护栏”——**一致收敛（Uniform Convergence）**与**控制函数（Dominating Function）**。

**定义 9.1（含参变量反常积分的一致收敛）**
设对每个 $x \in I$，反常积分 $F(x) := \int_a^{+\infty} f(x, t)\,dt$ 均收敛。若对任意 $\varepsilon > 0$，存在**与 $x$ 无关的统一阈值 $R_0 > a$**，使得对一切 $R \ge R_0$ 和**一切 $x \in I$** 恒有：
$$\left|\int_{R}^{+\infty} f(x, t)\,dt\right| < \varepsilon$$
则称该含参反常积分在 $I$ 上**一致收敛（Uniformly Convergent）**。（*大白话本质：不管你把参数 $x$ 拧到 $I$ 里的哪个刻度，只要把积分截断到同一个 $R_0$，后面所有尾巴的误差全被一把压到 $\varepsilon$ 以内，谁也不能“偷跑”到无穷远处藏起来！*）

**定理 9.3（Weierstrass $M$-判别法与无穷区间 Leibniz 积分号下求导法则）**
设 $f(x, t)$ 与 $f_x(x, t)$ 在 $[c, d] \times [a, +\infty)$ 上连续。
1. **Weierstrass $M$-判别法（控制函数准则）**：若存在与 $x$ 无关的非负函数 $g(t)$，满足 $\displaystyle \int_a^{+\infty} g(t)\,dt < +\infty$，且对一切 $(x, t) \in [c, d] \times [a, +\infty)$ 均有 $|f(x, t)| \le g(t)$，则 $\int_a^{+\infty} f(x, t)\,dt$ 在 $[c, d]$ 上**一致收敛**，且 $F(x) := \int_a^{+\infty} f(x, t)\,dt$ 在 $[c, d]$ 上**连续**！（*💡 预告：这正是第 33 章现代实分析王牌——**Lebesgue 控制收敛定理（DCT）**在 Riemann 反常积分中的直接前身！*）
2. **无穷区间 Leibniz 求导法则**：若（i）至少在一点 $x_0 \in [c, d]$ 处反常积分 $\int_a^{+\infty} f(x_0, t)\,dt$ 收敛；（ii）存在与 $x$ 无关的非负可积控制函数 $g(t)$（$\int_a^{+\infty} g(t)\,dt < +\infty$），使得对一切 $(x, t) \in [c, d] \times [a, +\infty)$ 均有：
   $$\left|\frac{\partial f}{\partial x}(x, t)\right| \le g(t)$$
   则对一切 $x \in [c, d]$，$F(x) := \int_a^{+\infty} f(x, t)\,dt$ 一致收敛、连续可导，且求导与无穷积分可合法交换：
   $$F'(x) = \frac{d}{dx}\int_{a}^{+\infty} f(x, t)\,dt = \int_{a}^{+\infty} \frac{\partial f}{\partial x}(x, t)\,dt$$
   *（注：当积分区间的左端或右端存在第二类无界瑕点时——例如 $(0, 1]$ 或 $(0, +\infty)$——只需把两端的极小/极大尾巴 $(0, \eta]$ 与 $[R, +\infty)$ 用同一可积控制函数 $g(t)$ 同步罩住，定理与下方证明完全一字不改成立！）*

**完整无跳步证明**：
1. **证（1）**：因 $\int_a^\infty g(t)\,dt < \infty$，任给 $\varepsilon > 0$，存在 $R_0 > a$ 使 $\forall R \ge R_0,\; \int_R^\infty g(t)\,dt < \varepsilon$。于是由 $|f(x, t)| \le g(t)$ 立即有 $\left|\int_R^\infty f(x, t)\,dt\right| \le \int_R^\infty |f(x, t)|\,dt \le \int_R^\infty g(t)\,dt < \varepsilon$ 对所有 $x \in [c, d]$ 统一成立，即证一致收敛！
   下证 $F$ 连续：任取 $x_0 \in [c, d]$ 及 $\varepsilon > 0$，先取定 $R > a$ 使对一切 $x \in [c, d]$ 皆有 $\left|\int_R^\infty f(x, t)\,dt\right| < \frac{\varepsilon}{3}$。再对有限段 $F_R(x) := \int_a^R f(x, t)\,dt$ 用定理 9.1（1），存在 $\delta > 0$ 使 $|x - x_0| < \delta \implies |F_R(x) - F_R(x_0)| < \frac{\varepsilon}{3}$。三角不等式立得：
   $$|F(x) - F(x_0)| \le |F_R(x) - F_R(x_0)| + \left|\int_R^\infty f(x, t)\,dt\right| + \left|\int_R^\infty f(x_0, t)\,dt\right| < \frac{\varepsilon}{3} + \frac{\varepsilon}{3} + \frac{\varepsilon}{3} = \varepsilon$$
2. **证（2）**：先验证 $F(x)$ 对一切 $x \in [c, d]$ 收敛：由 Lagrange 中值定理，对每个 $t$ 存在 $\xi$ 介于 $x$ 与 $x_0$ 之间使 $|f(x, t) - f(x_0, t)| = |f_x(\xi, t)||x - x_0| \le (d - c)g(t)$，故 $\int_a^\infty (f(x, t) - f(x_0, t))\,dt$ 绝对收敛，加上已知收敛的 $\int_a^\infty f(x_0, t)\,dt$ 即知 $F(x)$ 在 $[c, d]$ 上收敛。
   再证求导公式：任取 $x \in [c, d]$ 与 $\varepsilon > 0$。因 $\int_a^\infty g(t)\,dt < \infty$，先锁死一个足够大的截断点 $R > a$，使得 $\int_R^\infty g(t)\,dt < \frac{\varepsilon}{4}$。对任意 $h \neq 0$（$x + h \in [c, d]$），将误差劈成“有限主段 $[a, R]$”与“无穷尾巴 $[R, +\infty)$”：
   $$\left|\frac{F(x + h) - F(x)}{h} - \int_a^{+\infty} f_x(x, t)\,dt\right| \le \underbrace{\left|\int_a^R \left(\frac{f(x + h, t) - f(x, t)}{h} - f_x(x, t)\right) dt\right|}_{\text{有限段}} + \underbrace{\int_R^{+\infty} \left|\frac{f(x + h, t) - f(x, t)}{h} - f_x(x, t)\right| dt}_{\text{无穷尾巴}}$$
   - **锁死无穷尾巴**：对每个 $t \ge R$，由 Lagrange 中值定理存在介于 $x$ 与 $x+h$ 之间的 $\xi_{h, t} \in [c, d]$ 使 $\frac{f(x+h, t) - f(x, t)}{h} = f_x(\xi_{h, t}, t)$。由控制条件 $|f_x| \le g(t)$：
     $$\left|f_x(\xi_{h, t}, t) - f_x(x, t)\right| \le |f_x(\xi_{h, t}, t)| + |f_x(x, t)| \le 2 g(t)$$
     从而不管 $h$ 取多小，**无穷尾巴 $\le 2\int_R^\infty g(t)\,dt < 2 \cdot \frac{\varepsilon}{4} = \frac{\varepsilon}{2}$**！
   - **压扁有限主段**：此时 $R$ 已是固定常数！对有限区间 $[a, R]$ 直接套用**定理 9.1（2）**，存在 $\delta > 0$ 使当 $0 < |h| < \delta$ 时，**有限段 $< \frac{\varepsilon}{2}$**！
   - 合并两段：误差 $< \frac{\varepsilon}{2} + \frac{\varepsilon}{2} = \varepsilon$，立证 $F'(x) = \int_a^\infty f_x(x, t)\,dt$！$\blacksquare$

> ⚠️ **易错陷阱：没有控制函数硬套 Leibniz 法则的惊悚翻车反例！**
> 考察二元光滑函数 $f(x, t) := x^3 e^{-x^2 t}$（$x \in \mathbb{R},\; t \in [0, +\infty)$）及其积分 $F(x) := \displaystyle \int_0^{+\infty} x^3 e^{-x^2 t}\,dt$：
> - 当 $x \neq 0$ 时，直接套 FTC II 算出 $F(x) = x^3 \left[-\dfrac{e^{-x^2 t}}{x^2}\right]_0^{+\infty} = x^3 \cdot \dfrac{1}{x^2} = x$；
> - 当 $x = 0$ 时，被积函数恒为 $0$，所以 $F(0) = 0$！
> - 可见对**一切实数 $x \in \mathbb{R}$**，这个函数恒等于直线 **$F(x) \equiv x$**，因此它在原点的真实导数铁定是 **$F'(0) = 1$**！
> - 现在试着不验条件，蛮干地把求导推进积分号：偏导数 $f_x(x, t) = (3x^2 - 2x^4 t)e^{-x^2 t}$；代入 $x = 0$ 得到 $f_x(0, t) \equiv 0$，于是积分算出：
>   $$\int_0^{+\infty} f_x(0, t)\,dt = \int_0^{+\infty} 0\,dt = \mathbf{0 \neq 1 = F'(0)}!!$$
> **病根解剖**：为什么会丢掉整整 $1$ 的面积？观察 $f_x(x, t)$ 当 $x \to 0$ 时的形状——在 $t \sim 1/x^2$ 的遥远位置，总有一个高度 $O(x^2)$、宽度 $O(1/x^2)$、总面积恒为 $O(1)$ 的“逃逸鼓包”顺着正半轴逃往 $+\infty$！任何与 $x$ 无关的可积控制函数 $g(t)$ 都绝不可能在整条 $[0, \infty)$ 上同时罩住这串永不消逝的逃逸鼓包！

---

#### 含参求导法（“费曼积分神技”）两大压轴战果

在论文与竞赛中，把一个原本不含参数的定积分**人为嵌进一个参数**，再应用 Leibniz 求导法则化为初等积分反推回去，常被称为“费曼技巧（Feynman's Trick）”。下面我们用它**零循环**解决两大重量级历史难题！

**战果 A（纯一维无循环严格证明高斯积分 $\displaystyle \int_{-\infty}^{+\infty} e^{-x^2}\,dx = \sqrt{\pi}$！）**
*(注：很多教程会直接用极坐标重积分推导高斯积分，但重积分换元与 Fubini 定理要到第 21 章才会严格证明！在这里，我们只用本节刚证明的**有限区间 Leibniz 法则（定理 9.1）**就能 100% 严谨攻破它！)*

对 $t \ge 0$，构造两个辅助函数：
$$F(t) := \left(\int_{0}^{t} e^{-x^2}\,dx\right)^2, \qquad G(t) := \int_{0}^{1} \frac{e^{-t^2(1 + u^2)}}{1 + u^2}\,du$$
1. **求 $F'(t)$**：由第 08 章 FTC I 与第 07 章链式法则：
   $$F'(t) = 2\left(\int_{0}^{t} e^{-x^2}\,dx\right) e^{-t^2} = 2\int_{0}^{t} e^{-t^2 - x^2}\,dx$$
   对 $t > 0$ 作线性换元 $x = tu$（$dx = t\,du$，积分限由 $[0, t]$ 变为 $[0, 1]$）：
   $$F'(t) = 2t \int_{0}^{1} e^{-t^2(1 + u^2)}\,du$$
   （验证 $t = 0$ 时左右两边均为 $0$，故对一切 $t \ge 0$ 成立！）
2. **求 $G'(t)$**：因 $\phi(t, u) := \dfrac{e^{-t^2(1+u^2)}}{1+u^2}$ 及其偏导 $\phi_t(t, u) = -2t e^{-t^2(1+u^2)}$ 在任意闭矩形 $[0, T] \times [0, 1]$ 上均连续，由**定理 9.1（固定区间 Leibniz 法则）**：
   $$G'(t) = \int_{0}^{1} \frac{\partial}{\partial t}\left(\frac{e^{-t^2(1+u^2)}}{1+u^2}\right) du = -2t \int_{0}^{1} e^{-t^2(1 + u^2)}\,du$$
3. **奇迹抵消！** 对一切 $t \ge 0$：
   $$\bigl(F(t) + G(t)\bigr)' = F'(t) + G'(t) \equiv 0$$
   由第 07 章 **Lagrange 中值定理推论**，$F(t) + G(t)$ 在 $[0, +\infty)$ 上必为常数！代入 $t = 0$ 定出该常数：
   $$F(0) + G(0) = 0 + \int_{0}^{1} \frac{1}{1 + u^2}\,du = \Bigl[\arctan u\Bigr]_0^1 = \frac{\pi}{4}$$
   于是对一切 $t \ge 0$ 恒有精确恒等式：
   $$\left(\int_{0}^{t} e^{-x^2}\,dx\right)^2 + \int_{0}^{1} \frac{e^{-t^2(1 + u^2)}}{1 + u^2}\,du = \frac{\pi}{4}$$
4. **令 $t \to +\infty$ 收网**：注意到 $0 \le G(t) = e^{-t^2} \int_0^1 \frac{e^{-t^2 u^2}}{1 + u^2}\,du \le e^{-t^2} \int_0^1 \frac{du}{1 + u^2} = \frac{\pi}{4} e^{-t^2} \xrightarrow{t \to +\infty} 0$！由夹逼定理知 $G(t) \to 0$，从而 $\left(\int_0^{+\infty} e^{-x^2}\,dx\right)^2 = \frac{\pi}{4}$。因被积函数恒正，开正平方根并利用偶函数对称性，立得：
   $$\int_{0}^{+\infty} e^{-x^2}\,dx = \frac{\sqrt{\pi}}{2}, \qquad \int_{-\infty}^{+\infty} e^{-x^2}\,dx = \sqrt{\pi} \qquad \blacksquare$$

---

**战果 B（跨章闭环第 08 章遗留悬念——严证 Dirichlet 积分 $\displaystyle \int_{0}^{+\infty} \frac{\sin x}{x}\,dx = \frac{\pi}{2}$！）**
第 08 章中，我们借助 Dirichlet 判别法证明了该积分**条件收敛**，却苦于 $\frac{\sin x}{x}$ 没有初等原函数而无法直接算出它的值。现在人为乘进一只指数衰减因子 $e^{-\alpha x}$（$\alpha \ge 0$），构造含参积分：
$$I(\alpha) := \int_{0}^{+\infty} e^{-\alpha x} \frac{\sin x}{x}\,dx \qquad (\alpha \ge 0)$$
1. **在 $\alpha > 0$ 区域内对 $\alpha$ 求导**：任固定 $\delta > 0$，在任意闭区间 $[\delta, M]$ 上，偏导数 $f_\alpha(\alpha, x) = -e^{-\alpha x}\sin x$ 满足控制界 $|f_\alpha(\alpha, x)| \le e^{-\delta x}$，而 $\int_0^\infty e^{-\delta x}\,dx = \frac{1}{\delta} < \infty$！由**定理 9.3（2）**与第 08 章例题 8.1 同款回环分部积分（留作顺手核验：$\int_0^\infty e^{-\alpha x}\sin x\,dx = \frac{1}{1+\alpha^2}$）：
   $$I'(\alpha) = -\int_{0}^{+\infty} e^{-\alpha x}\sin x\,dx = -\frac{1}{1 + \alpha^2} \qquad (\forall \alpha > 0)$$
2. **反推原函数并用 $\alpha \to +\infty$ 定常数**：积分得 $I(\alpha) = C - \arctan \alpha$。利用基本不等式 $|\sin x| \le x$（$x \ge 0$），有：
   $$|I(\alpha)| \le \int_{0}^{+\infty} e^{-\alpha x} \cdot \frac{|\sin x|}{x}\,dx \le \int_{0}^{+\infty} e^{-\alpha x}\,dx = \frac{1}{\alpha} \xrightarrow{\alpha \to +\infty} 0$$
   而 $\lim_{\alpha \to +\infty} \arctan \alpha = \frac{\pi}{2}$，故 $0 = C - \frac{\pi}{2} \implies C = \frac{\pi}{2}$！从而对一切 $\alpha > 0$：
   $$I(\alpha) = \frac{\pi}{2} - \arctan \alpha$$
3. **最关键的补洞一步（绝不跳步！）**：能否直接令 $\alpha \to 0^+$ 就断言 $I(0) = \frac{\pi}{2}$？**必须严格证明 $I(\alpha)$ 在 $\alpha = 0$ 处右连续！** 我们来证明 $I(\alpha)$ 在整个 $[0, +\infty)$ 上**一致收敛**：
   任取 $R > 0$ 与 $B > R$，记 $h_\alpha(x) := \dfrac{e^{-\alpha x}}{x}$（显然对任意 $\alpha \ge 0$ 均正且严格递减，$h'_\alpha(x) < 0$），并记 $S(x) := \int_R^x \sin t\,dt = \cos R - \cos x$（显然 $S(R) = 0$ 且 $|S(x)| \le 2$）。施展一次分部积分：
   $$\int_{R}^{B} \frac{e^{-\alpha x}}{x}\sin x\,dx = \Bigl[h_\alpha(x) S(x)\Bigr]_{R}^{B} - \int_{R}^{B} S(x)\,h'_\alpha(x)\,dx$$
   取绝对值并利用 $|S(x)| \le 2$ 与 $-h'_\alpha(x) > 0$：
   $$\left|\int_{R}^{B} e^{-\alpha x}\frac{\sin x}{x}\,dx\right| \le 2 h_\alpha(B) + 2\int_{R}^{B} \bigl(-h'_\alpha(x)\bigr)\,dx = 2 h_\alpha(B) + 2\bigl(h_\alpha(R) - h_\alpha(B)\bigr) = 2 h_\alpha(R) = \frac{2 e^{-\alpha R}}{R} \le \frac{2}{R}$$
   令 $B \to +\infty$，得到**与 $\alpha \ge 0$ 完全无关的一致尾巴上界**：
   $$\left|\int_{R}^{+\infty} e^{-\alpha x}\frac{\sin x}{x}\,dx\right| \le \frac{2}{R} \qquad (\forall \alpha \ge 0)$$
   由定义 9.1，$I(\alpha)$ 在 $[0, +\infty)$ 上一致收敛！按定理 9.3（1）同一三角不等式三段切分法，$I(\alpha)$ 在 $[0, +\infty)$ 上连续（尤其在 $0$ 处右连续）！于是合法取极限：
   $$\int_{0}^{+\infty} \frac{\sin x}{x}\,dx = I(0) = \lim_{\alpha \to 0^+} I(\alpha) = \lim_{\alpha \to 0^+} \left(\frac{\pi}{2} - \arctan \alpha\right) = \frac{\pi}{2} \qquad \blacksquare$$

---

### 4.2 Gamma 函数 $\Gamma(z)$：阶乘的唯一对数凸延拓与 Bohr-Mollerup 定理

**定义 9.2（Gamma 函数 / Euler 第二类积分）**
对于实变量 $x > 0$（更一般地，对实部满足 $\mathrm{Re}(z) > 0$ 的复数 $z \in \mathbb{C}$），**Gamma 函数（Gamma Function）**——本质上是把离散阶乘 $n!$ 丝滑插值到连续实数与复数域的唯一标准延拓——定义为含参反常积分：
$$\Gamma(z) := \int_{0}^{+\infty} t^{z-1} e^{-t}\,dt \qquad (\mathrm{Re}(z) > 0)$$

**收敛域严格核验**：将积分拆为近原点瑕点区 $(0, 1]$ 与无穷远区 $[1, +\infty)$（调用第 08 章双向 $p$-积分判别法）：
- 在 $(0, 1]$ 上：$|t^{z-1} e^{-t}| = t^{\mathrm{Re}(z)-1} e^{-t} \le t^{\mathrm{Re}(z)-1} = \dfrac{1}{t^{1 - \mathrm{Re}(z)}}$。由第 08 章原点 $p$-积分判别法，当且仅当 $1 - \mathrm{Re}(z) < 1 \iff \mathbf{\mathrm{Re}(z) > 0}$ 时绝对收敛！（若 $x \le 0$，则 $t^{x-1}e^{-t} \ge e^{-1} t^{-1}$，在 $0^+$ 处必发散！）
- 在 $[1, +\infty)$ 上：对任意固定 $\mathrm{Re}(z)$，指数衰减 $e^{-t}$ 压倒一切幂函数，有 $\lim_{t\to+\infty} t^2 \cdot t^{\mathrm{Re}(z)-1} e^{-t} = 0$，故与 $1/t^2$ 比较必绝对收敛！

---

**定理 9.4（Gamma 函数的六大基石性质——全套零跳步证明）**
对于正实数 $x > 0$：
1. **初值**：$\Gamma(1) = 1$；
2. **核心递推律（降阶公式）**：$\Gamma(x + 1) = x\,\Gamma(x)$；
3. **阶乘延拓**：对一切非负整数 $n \in \mathbb{N}$，$\Gamma(n + 1) = n!$（特别地 $0! = \Gamma(1) = 1$）；
4. **半整数精确值**：$\Gamma\left(\dfrac{1}{2}\right) = \sqrt{\pi}$，进而对任意 $n \in \mathbb{N}$，
   $$\Gamma\left(n + \frac{1}{2}\right) = \frac{(2n - 1)!!}{2^n}\sqrt{\pi} = \frac{(2n)!}{4^n n!}\sqrt{\pi}$$
5. **无穷次可微与导数积分公式**：$\Gamma \in C^\infty(0, +\infty)$，且对任意正整数 $k$：
   $$\Gamma^{(k)}(x) = \int_{0}^{+\infty} (\ln t)^k\, t^{x-1} e^{-t}\,dt$$
6. **对数严格凸性（Log-Convexity）**：$\ln \Gamma(x)$ 在 $(0, +\infty)$ 上**严格凸**，即 $(\ln \Gamma(x))'' > 0$。

**完整无跳步证明**：
1. $\Gamma(1) = \int_0^\infty e^{-t}\,dt = \Bigl[-e^{-t}\Bigr]_0^\infty = 0 - (-1) = 1$。
2. 对 $\Gamma(x+1) = \int_0^\infty t^x e^{-t}\,dt$ 在 $[\varepsilon, R]$ 上作分部积分（$u = t^x,\; dv = e^{-t}\,dt$）：
   $$\int_\varepsilon^R t^x e^{-t}\,dt = \Bigl[-t^x e^{-t}\Bigr]_\varepsilon^R + x\int_\varepsilon^R t^{x-1} e^{-t}\,dt$$
   因 $x > 0$，令 $\varepsilon \to 0^+$ 得 $\varepsilon^x e^{-\varepsilon} \to 0$；令 $R \to +\infty$ 得 $R^x e^{-R} \to 0$！两端取极限立得 $\Gamma(x + 1) = x\,\Gamma(x)$！
3. 数学归纳法：$n = 0$ 时 $\Gamma(1) = 1 = 0!$；若 $\Gamma(n+1) = n!$，则由（2）得 $\Gamma(n+2) = (n+1)\Gamma(n+1) = (n+1)n! = (n+1)!$！
4. 对 $\Gamma(1/2) = \int_0^\infty t^{-1/2} e^{-t}\,dt$ 作换元 $t = u^2$（$u > 0,\; dt = 2u\,du$）：
   $$\Gamma\left(\frac{1}{2}\right) = \int_0^{+\infty} u^{-1} e^{-u^2} \cdot 2u\,du = 2\int_0^{+\infty} e^{-u^2}\,du = 2 \cdot \frac{\sqrt{\pi}}{2} = \sqrt{\pi}$$
   （直接对接 4.1 节战果 A！）反复应用递推律（2）$n$ 次，得 $\Gamma(n + \frac{1}{2}) = (n - \frac{1}{2})(n - \frac{3}{2})\cdots\frac{1}{2}\Gamma(\frac{1}{2}) = \frac{(2n-1)!!}{2^n}\sqrt{\pi}$；又因 $(2n)! = (2n)!!(2n-1)!! = 2^n n! (2n-1)!!$，消去 $(2n-1)!!$ 即得 $\frac{(2n)!}{4^n n!}\sqrt{\pi}$！
5. 任取紧区间 $[x_0, x_1] \subset (0, +\infty)$。对任意 $x \in [x_0, x_1]$ 与任意 $k \ge 1$，记偏导被积项 $h_k(x, t) := \frac{\partial^k}{\partial x^k}(t^{x-1}e^{-t}) = (\ln t)^k t^{x-1}e^{-t}$。构造与 $x$ 无关的控制函数：
   $$g_k(t) := \begin{cases} |\ln t|^k t^{x_0 - 1}, & 0 < t \le 1 \\ (\ln t)^k t^{x_1 - 1} e^{-t}, & t > 1 \end{cases}$$
   显然对所有 $x \in [x_0, x_1]$ 皆有 $|h_k(x, t)| \le g_k(t)$！验证 $g_k$ 在 $(0, +\infty)$ 可积：在 $(0, 1]$ 上取 $\delta = x_0 / 2 > 0$，由第 07 章洛必达法则知 $\lim_{t\to 0^+} t^\delta |\ln t|^k = 0$，故 $|\ln t|^k t^{x_0 - 1} \le C t^{x_0/2 - 1}$（$1 - x_0/2 < 1$，原点可积！）；在 $[1, +\infty)$ 上 $g_k(t) = o(t^{-2})$（无穷远可积！）。于是对 $k = 1, 2, \dots$ 反复应用**定理 9.3（2）**即证！
6. 由（5）的积分公式，$\Gamma(x) > 0$ 且：
   $$(\ln \Gamma(x))'' = \left(\frac{\Gamma'(x)}{\Gamma(x)}\right)' = \frac{\Gamma''(x)\Gamma(x) - \bigl(\Gamma'(x)\bigr)^2}{\Gamma(x)^2}$$
   对分子应用第 08 章**积分版 Cauchy-Schwarz 不等式**（取 $u(t) := t^{(x-1)/2} e^{-t/2}$ 与 $v(t) := (\ln t)\,t^{(x-1)/2} e^{-t/2}$，先在 $[\varepsilon, R]$ 上应用再令 $\varepsilon \to 0^+, R \to \infty$）：
   $$\bigl(\Gamma'(x)\bigr)^2 = \left(\int_0^\infty u(t)v(t)\,dt\right)^2 < \left(\int_0^\infty u(t)^2\,dt\right)\left(\int_0^\infty v(t)^2\,dt\right) = \Gamma(x)\,\Gamma''(x)$$
   *(严格小于号成立是因为 $\ln t$ 在 $(0, \infty)$ 上绝不是常函数，故 $v(t)$ 与 $u(t)$ 绝不成比例！)* 于是 $(\ln\Gamma(x))'' > 0$，即 $\ln\Gamma(x)$ 在 $(0, +\infty)$ 上**严格凸**！$\blacksquare$

---

#### 负实轴的解析延拓与极点留数

积分定义 $\int_0^\infty t^{x-1} e^{-t}\,dt$ 在 $x \le 0$ 处虽然发散，但我们可以**倒用递推公式** $\Gamma(x) := \dfrac{\Gamma(x + 1)}{x}$ 把它一步步光滑延拓到整个负半轴（挖掉所有非正整数）：
- 当 $x \in (-1, 0)$ 时，$x + 1 \in (0, 1)$，于是定义 $\Gamma(x) := \dfrac{\Gamma(x + 1)}{x}$；
- 当 $x \in (-2, -1)$ 时，$x + 2 \in (0, 1)$，于是定义 $\Gamma(x) := \dfrac{\Gamma(x + 2)}{x(x + 1)}$；
- 一般地，对任意 $x \in (-k, -k + 1)$（$k \in \mathbb{Z}_+$），唯一定义：
  $$\Gamma(x) := \frac{\Gamma(x + k)}{x(x + 1)\cdots(x + k - 1)} \qquad (x \in \mathbb{R} \setminus \{0, -1, -2, \dots\})$$
由此立刻算出 $\Gamma(x)$ 在每个非正整数**一阶极点（Simple Pole）** $x = -m$（$m = 0, 1, 2, \dots$）处的渐近强度（**留数，Residue**）：取 $k = m + 1$，将 $(x + m)$ 约掉后令 $x \to -m$：
$$\lim_{x \to -m} (x + m)\,\Gamma(x) = \lim_{x \to -m} \frac{\Gamma(x + m + 1)}{x(x + 1)\cdots(x + m - 1)} = \frac{\Gamma(1)}{(-m)(-m + 1)\cdots(-1)} = \frac{(-1)^m}{m!}$$
这完美解释了后文图 1 左图中的奇观：在 $x = 0, -1, -2, -3, \dots$ 处，曲线不仅冲向 $\pm\infty$，而且每跨过一个负整数极点，符号就严格翻转一次！

---

#### 终极拷问：为什么偏偏是 $\Gamma(x)$ 而不是其他阶乘插值？（Bohr-Mollerup 定理！）

敏锐的读者一定会问：穿过 $(1, 0!), (2, 1!), (3, 2!), \dots$ 且满足递推关系 $f(x+1) = xf(x)$ 的无穷光滑正函数其实有**无穷多个**！
- **反例构造**：取任意正的光滑 $1$-周期函数（例如 $p(x) := e^{\sin(2\pi x)}$），定义 $f(x) := e^{\sin(2\pi x)}\Gamma(x)$！检查一下：$f(1) = e^0 \Gamma(1) = 1$，且 $f(x+1) = e^{\sin(2\pi x + 2\pi)}\Gamma(x+1) = x f(x)$，因而在所有整数点上都精准等于 $n!$，且 $f \in C^\infty(0, \infty)$！
- 那它差在哪？差在 $\ln f(x) = \sin(2\pi x) + \ln\Gamma(x)$ 上下狂摆——在 $x = 1.25$ 处二阶导数 $(\ln f)''(1.25) = -4\pi^2 + \psi_1(1.25) \approx -38.3 < 0$，彻底破坏了**对数凸性**！

1922 年，丹麦数学家 Harald Bohr 与 Johannes Mollerup 证明了一个石破天惊的唯一性定理——只要加上**对数凸性**这一条极其自然的几何约束，所有歪门邪道瞬间出局，$\Gamma(x)$ 是**宇宙间唯一解**！

**定理 9.5（Bohr-Mollerup 唯一性定理与 Gauss 极限公式）**
设正函数 $f : (0, +\infty) \to (0, +\infty)$ 满足以下三条公理：
- **(BM1)** $f(1) = 1$；
- **(BM2)** 对一切 $x > 0$，$f(x + 1) = x\,f(x)$；
- **(BM3)** $\ln f(x)$ 在 $(0, +\infty)$ 上是**凸函数**。

则 $f(x)$ 被这三条公理**唯一确定**，即对一切 $x > 0$ 恒有 **$f(x) = \Gamma(x)$**，并且同时给出著名的 **Gauss 无穷极限表示**：
$$\Gamma(x) = \lim_{n \to \infty} \frac{n^x\, n!}{x(x + 1)(x + 2)\cdots(x + n)} \qquad (\forall x > 0)$$

**完整无跳步证明（纯粹基于第 07 章凸函数三弦斜率 + 第 05 章夹逼定理！）**：
1. 先由定理 9.4 知 $\Gamma(x)$ 本身满足 (BM1)–(BM3)。现任取一个满足 (BM1)–(BM3) 的正函数 $f$。由 (BM1) 与 (BM2) 归纳立得 $f(k + 1) = k!$（$\forall k \in \mathbb{N}$）。
2. 先锁定任意 $x \in (0, 1]$，取任意整数 $n \ge 2$，考察数轴上四个有序点 $n - 1 < n < n + x \le n + 1$。记凸函数 $\phi(t) := \ln f(t)$。由第 07 章凸函数割线斜率单调不减性（三弦引理）：
   $$\frac{\phi(n) - \phi(n - 1)}{n - (n - 1)} \le \frac{\phi(n + x) - \phi(n)}{(n + x) - n} \le \frac{\phi(n + 1) - \phi(n)}{(n + 1) - n}$$
   利用 $\phi(k + 1) - \phi(k) = \ln\frac{f(k+1)}{f(k)} = \ln k$，上式瞬间化简为：
   $$\ln(n - 1) \le \frac{\ln f(n + x) - \ln\bigl((n - 1)!\bigr)}{x} \le \ln n$$
3. 三边同乘正数 $x > 0$，加上 $\ln((n - 1)!)$，再同取严格递增的指数函数 $\exp(\cdot)$：
   $$(n - 1)^x (n - 1)! \le f(n + x) \le n^x (n - 1)!$$
4. 反复应用 (BM2) 把 $f(n + x)$ 展开到底：$f(n + x) = (n - 1 + x)(n - 2 + x)\cdots(x + 1)\,x\,f(x)$！将其代入上式并同除以正乘积 $P_n(x) := x(x + 1)\cdots(x + n - 1)$，记 $a_n(x) := \dfrac{n^x (n - 1)!}{x(x + 1)\cdots(x + n - 1)}$：
   $$\left(\frac{n - 1}{n}\right)^x a_n(x) \le f(x) \le a_n(x)$$
   反过来把 $a_n(x)$ 夹在中间：
   $$f(x) \le a_n(x) \le \left(\frac{n}{n - 1}\right)^x f(x)$$
5. 令 $n \to \infty$：因 $\lim_{n\to\infty}\left(\frac{n}{n-1}\right)^x = 1^x = 1$，由第 05 章**夹逼定理**立得极限存在且唯一等于 $f(x)$：
   $$f(x) = \lim_{n \to \infty} a_n(x) = \lim_{n \to \infty} \frac{n^x\, n!}{x(x + 1)\cdots(x + n)} \cdot \frac{n + x}{n} = \lim_{n \to \infty} \frac{n^x\, n!}{x(x + 1)\cdots(x + n)}$$
   （这一极限表达式只含 $x$ 和 $n$，**完全不依赖具体函数 $f$**！）
6. 因此对所有 $x \in (0, 1]$ 必有 $f(x) = \Gamma(x)$！再反复由递推律 $f(x + 1) = x f(x)$ 向右逐段推演到 $(1, 2], (2, 3], \dots$，立即覆盖整个 $(0, +\infty)$！（且易验 Gauss 极限对所有 $x > 0$ 满足同一递推式，故该极限公式对一切 $x > 0$ 成立！）$\blacksquare$

**Bohr-Mollerup 定理的顺手大礼（4 行秒证 Legendre 倍元公式！）**：
对 $x > 0$ 构造辅助函数 $h(x) := \dfrac{2^{x - 1}}{\sqrt{\pi}}\,\Gamma\!\left(\dfrac{x}{2}\right)\Gamma\!\left(\dfrac{x + 1}{2}\right)$：
- $h(1) = \dfrac{1}{\sqrt{\pi}}\Gamma(1/2)\Gamma(1) = \dfrac{\sqrt{\pi}}{\sqrt{\pi}} = 1$；
- $h(x + 1) = \dfrac{2^x}{\sqrt{\pi}}\Gamma\!\left(\dfrac{x + 1}{2}\right)\Gamma\!\left(\dfrac{x}{2} + 1\right) = \dfrac{2^x}{\sqrt{\pi}}\Gamma\!\left(\dfrac{x + 1}{2}\right)\cdot\dfrac{x}{2}\Gamma\!\left(\dfrac{x}{2}\right) = x\,h(x)$；
- $\ln h(x) = (x - 1)\ln 2 - \frac{1}{2}\ln\pi + \ln\Gamma(\frac{x}{2}) + \ln\Gamma(\frac{x+1}{2})$ 是仿射函数与两个凸函数之和，必为凸函数！
由**定理 9.5** 立得 $h(x) \equiv \Gamma(x)$！令 $x = 2z$，即得大名鼎鼎的 **Legendre 倍元公式（Duplication Formula）**：
$$\Gamma(z)\,\Gamma\!\left(z + \frac{1}{2}\right) = 2^{1 - 2z}\sqrt{\pi}\,\Gamma(2z) \qquad (\forall z > 0)$$

> 💡 **补充经典恒等式——Euler 反射公式（Reflection Formula）**：
> 对一切非整数 $z \notin \mathbb{Z}$，Gamma 函数还满足极为对称的 **Euler 反射公式**：
> $$\Gamma(z)\,\Gamma(1 - z) = \frac{\pi}{\sin(\pi z)}$$
> 它把 $\sin(\pi z)$ 的整数零点精准翻转为 $\Gamma$ 的极点！代入 $z = \frac{1}{2}$ 立得 $\Gamma(1/2)^2 = \pi \implies \Gamma(1/2) = \sqrt{\pi}$。（*诚实声明：该公式的完整严格证明依赖复分析留数定理或 $\sin(\pi z) = \pi z \prod_{n=1}^\infty (1 - z^2/n^2)$ 无穷乘积展开，此处不作任何跳步伪证，而在第 6 节 Python 中做 15 位浮点高精度验证！*）

---

### 4.3 Beta 函数 $B(\alpha, \beta)$ 与 Beta-Gamma 桥梁

**定义 9.3（Beta 函数 / Euler 第一类积分）**
对于实参数 $\alpha > 0,\; \beta > 0$，**Beta 函数（Beta Function）**定义为有限开区间 $(0, 1)$ 上的含参（反常）积分：
$$B(\alpha, \beta) := \int_{0}^{1} t^{\alpha - 1}(1 - t)^{\beta - 1}\,dt \qquad (\alpha > 0,\; \beta > 0)$$
- **收敛性核验**：切成 $(0, \frac{1}{2}]$ 与 $[\frac{1}{2}, 1)$ 两段。近 $0$ 端被积函数等价于 $t^{\alpha - 1}$，由第 08 章 $p$-积分准则需 $1 - \alpha < 1 \iff \alpha > 0$；近 $1$ 端令 $u = 1 - t$ 等价于 $u^{\beta - 1}$，需 $\beta > 0$！

**性质 9.6（Beta 函数的四大等价形态与递推律——无跳步换元推导）**
1. **对称性**：$B(\alpha, \beta) = B(\beta, \alpha)$。（换元 $u = 1 - t,\; du = -dt$ 即得！）
2. **三角形式（无缝对接第 08 章 Wallis 积分！）**：
   $$B(\alpha, \beta) = 2\int_{0}^{\pi/2} \sin^{2\alpha - 1}\theta\,\cos^{2\beta - 1}\theta\,d\theta$$
   *证*：令 $t = \sin^2\theta$（$\theta \in [0, \frac{\pi}{2}]$），则 $1 - t = \cos^2\theta$，$dt = 2\sin\theta\cos\theta\,d\theta$，代入即得！
3. **无穷区间有理形式**：
   $$B(\alpha, \beta) = \int_{0}^{+\infty} \frac{u^{\alpha - 1}}{(1 + u)^{\alpha + \beta}}\,du$$
   *证*：令 $t = \dfrac{u}{1 + u}$（$u \in (0, +\infty)$ 严格递增映射到 $t \in (0, 1)$），则 $1 - t = \dfrac{1}{1 + u}$，$dt = \dfrac{du}{(1 + u)^2}$，代入得：
   $$B(\alpha, \beta) = \int_{0}^{+\infty} \frac{u^{\alpha - 1}}{(1 + u)^{\alpha - 1}} \cdot \frac{1}{(1 + u)^{\beta - 1}} \cdot \frac{du}{(1 + u)^2} = \int_{0}^{+\infty} \frac{u^{\alpha - 1}}{(1 + u)^{\alpha + \beta}}\,du \qquad \blacksquare$$
4. **递推恒等式**：
   $$B(\alpha + 1, \beta) = \frac{\alpha}{\alpha + \beta}\,B(\alpha, \beta)$$
   *证*：对 $B(\alpha + 1, \beta) = \int_0^1 t^\alpha (1 - t)^{\beta - 1}\,dt$ 做一次分部积分（$u = t^\alpha,\; dv = (1-t)^{\beta-1}\,dt \implies v = -\frac{(1-t)^\beta}{\beta}$）：
   $$B(\alpha + 1, \beta) = \left[-t^\alpha \frac{(1 - t)^\beta}{\beta}\right]_{0}^{1} + \frac{\alpha}{\beta}\int_{0}^{1} t^{\alpha - 1}(1 - t)^\beta\,dt = \frac{\alpha}{\beta}\,B(\alpha, \beta + 1)$$
   （边界项在 $0$ 端与 $1$ 端因 $\alpha > 0, \beta > 0$ 全归零！）又利用恒等式 $1 = t + (1 - t)$ 拆开：
   $$B(\alpha, \beta) = \int_{0}^{1} t^{\alpha - 1}(1 - t)^{\beta - 1}\bigl(t + (1 - t)\bigr)\,dt = B(\alpha + 1, \beta) + B(\alpha, \beta + 1)$$
   将 $B(\alpha, \beta + 1) = \frac{\beta}{\alpha}B(\alpha + 1, \beta)$ 代入立得 $B(\alpha, \beta) = \left(1 + \frac{\beta}{\alpha}\right)B(\alpha + 1, \beta) = \frac{\alpha + \beta}{\alpha}B(\alpha + 1, \beta)$，移项即证！$\blacksquare$

---

**定理 9.7（Beta-Gamma 基本关系式——100% 纯一维零循环严格证明！）**
对任意 $\alpha > 0,\; \beta > 0$，Beta 函数与 Gamma 函数由下式精密咬合：
$$B(\alpha, \beta) = \frac{\Gamma(\alpha)\,\Gamma(\beta)}{\Gamma(\alpha + \beta)}$$

*(注：传统教材常靠二重积分极坐标换元来证此式，但重积分 Fubini 与雅可比换元要到第 21 章才会严格建立。在这里，我们直接用刚证明的 **Bohr-Mollerup 定理 9.5** 加上第 07 章 **Young 不等式**，完成一份 100% 严格、不超纲的纯一维证明！)*

**前置 3 行小工具（积分版 Hölder 不等式）**：
任取 $p > 1, q > 1$ 使 $\frac{1}{p} + \frac{1}{q} = 1$，及非负可积函数 $U, V$（记 $A := \left(\int_0^1 U^p\right)^{1/p} > 0,\; B := \left(\int_0^1 V^q\right)^{1/q} > 0$）。对每个 $t$ 套用第 07 章 **Young 不等式**（$ab \le \frac{a^p}{p} + \frac{b^q}{q}$）：
$$\frac{U(t)}{A}\cdot\frac{V(t)}{B} \le \frac{1}{p}\frac{U(t)^p}{A^p} + \frac{1}{q}\frac{V(t)^q}{B^q}$$
在 $(0, 1)$ 上积分（先在 $[\varepsilon, 1-\varepsilon]$ 积分再取极限 $\varepsilon \to 0^+$）得 $\frac{1}{AB}\int_0^1 UV \le \frac{1}{p} + \frac{1}{q} = 1$，即 **$\displaystyle \int_0^1 U(t)V(t)\,dt \le \left(\int_0^1 U(t)^p\,dt\right)^{1/p}\left(\int_0^1 V(t)^q\,dt\right)^{1/q}$**！

**定理 9.7 完整无跳步证明**：
任意固定 $\beta > 0$，将下式视为正变量 $\alpha > 0$ 的一元函数：
$$f(\alpha) := \frac{B(\alpha, \beta)\,\Gamma(\alpha + \beta)}{\Gamma(\beta)} > 0$$
逐条验证 Bohr-Mollerup 三大公理：
1. **验 (BM1)**：直接算出 $B(1, \beta) = \int_0^1 (1 - t)^{\beta - 1}\,dt = \left[-\frac{(1 - t)^\beta}{\beta}\right]_0^1 = \frac{1}{\beta}$，于是
   $$f(1) = \frac{(1/\beta)\cdot \Gamma(1 + \beta)}{\Gamma(\beta)} = \frac{(1/\beta)\cdot \beta\Gamma(\beta)}{\Gamma(\beta)} = 1$$
2. **验 (BM2)**：同时代入性质 9.6（4）的 Beta 递推律与定理 9.4（2）的 Gamma 递推律：
   $$f(\alpha + 1) = \frac{B(\alpha + 1, \beta)\,\Gamma(\alpha + 1 + \beta)}{\Gamma(\beta)} = \frac{\frac{\alpha}{\alpha + \beta}B(\alpha, \beta) \cdot (\alpha + \beta)\Gamma(\alpha + \beta)}{\Gamma(\beta)} = \alpha\,f(\alpha)$$
3. **验 (BM3)（$\ln f(\alpha)$ 凸）**：$\ln f(\alpha) = \ln B(\alpha, \beta) + \ln \Gamma(\alpha + \beta) - \ln \Gamma(\beta)$。已知 $\ln\Gamma(\alpha + \beta)$ 是凸函数（定理 9.4（6）），只需证 $\ln B(\alpha, \beta)$ 关于 $\alpha$ 是凸函数！
   任取 $\alpha_1, \alpha_2 > 0$ 与 $\lambda \in (0, 1)$，记 $p := \frac{1}{\lambda} > 1,\; q := \frac{1}{1-\lambda} > 1$（满足 $\frac{1}{p} + \frac{1}{q} = 1$）。将被积函数巧妙拆乘：
   $$t^{\lambda \alpha_1 + (1 - \lambda)\alpha_2 - 1}(1 - t)^{\beta - 1} = \underbrace{\Bigl(t^{\alpha_1 - 1}(1 - t)^{\beta - 1}\Bigr)^{\lambda}}_{U(t)} \cdot \underbrace{\Bigl(t^{\alpha_2 - 1}(1 - t)^{\beta - 1}\Bigr)^{1 - \lambda}}_{V(t)}$$
   套用上述 3 行积分 Hölder 不等式：
   $$B\bigl(\lambda\alpha_1 + (1-\lambda)\alpha_2,\; \beta\bigr) \le B(\alpha_1, \beta)^{\lambda}\, B(\alpha_2, \beta)^{1 - \lambda}$$
   两边取 $\ln$ 立得 $\ln B(\lambda\alpha_1 + (1-\lambda)\alpha_2, \beta) \le \lambda \ln B(\alpha_1, \beta) + (1-\lambda)\ln B(\alpha_2, \beta)$！两个凸函数之和仍为凸函数，故 $\ln f(\alpha)$ 必凸！
4. **收网**：由 **Bohr-Mollerup 定理 9.5**，对一切 $\alpha > 0$ 必有 $f(\alpha) \equiv \Gamma(\alpha)$，移项即证 $B(\alpha, \beta) = \dfrac{\Gamma(\alpha)\Gamma(\beta)}{\Gamma(\alpha + \beta)}$！$\blacksquare$

> 💡 **一箭双雕的惊喜推论**：
> 1. 代入 $\alpha = \beta = \frac{1}{2}$ 并结合三角形式 $B(\frac{1}{2}, \frac{1}{2}) = 2\int_0^{\pi/2} 1\,d\theta = \pi$，立刻给出**独立于 4.1 节的第二条纯一维路径**重证 $\Gamma(\frac{1}{2}) = \sqrt{\pi}$！
> 2. 令 $2\alpha - 1 = m,\; 2\beta - 1 = n$，立即把第 08 章所有 Wallis 幂三角积分一网打尽为万能闭式：
>    $$\int_{0}^{\pi/2} \sin^m\theta\,\cos^n\theta\,d\theta = \frac{1}{2}\,B\!\left(\frac{m + 1}{2},\; \frac{n + 1}{2}\right) = \frac{\Gamma\!\left(\frac{m + 1}{2}\right)\Gamma\!\left(\frac{n + 1}{2}\right)}{2\,\Gamma\!\left(\frac{m + n + 2}{2}\right)} \qquad (m, n > -1)$$

---

### 4.4 Digamma 函数 $\psi(z)$ 与多伽马（Polygamma）家族

**定义 9.4（Digamma 与 Trigamma 函数）**
在现代概率论、统计数学与分析论文中，一旦需要对含有 $\Gamma(\alpha)$ 的对数表达式求导（例如对数归一化常数求一二阶导数），就会迎面撞见 **Digamma 函数（双伽马函数）** $\psi(x)$ 及其导数 **Trigamma 函数（三伽马函数）** $\psi_1(x)$：
$$\psi(x) := \frac{d}{dx}\ln \Gamma(x) = \frac{\Gamma'(x)}{\Gamma(x)}, \qquad \psi_1(x) := \psi'(x) = \frac{d^2}{dx^2}\ln \Gamma(x) \qquad (x > 0)$$
（一般地，第 $m$ 阶导数 $\psi_m(x) := \frac{d^{m+1}}{dx^{m+1}}\ln \Gamma(x)$ 统称为**多伽马函数（Polygamma Functions）**，有时也记作 $\psi^{(m)}(x)$。）

**定理 9.8（Digamma 函数的四大核心恒等式——含 $\psi(1) = -\gamma$ 与级数展开无跳步证明！）**
1. **递推关系**：对一切 $x > 0$，
   $$\psi(x + 1) = \psi(x) + \frac{1}{x}$$
2. **与调和数 $H_n$ 及欧拉常数 $\gamma$（第 05 章！）的精确桥梁**：
   $$\psi(1) = -\gamma \approx -0.5772156649, \qquad \psi(n + 1) = H_n - \gamma = \sum_{k=1}^{n}\frac{1}{k} - \gamma \quad (\forall n \in \mathbb{Z}_+)$$
3. **无穷级数表示与渐近行为**：对一切 $x > 0$，
   $$\psi(x) = -\gamma + \sum_{k=0}^{\infty}\left(\frac{1}{k + 1} - \frac{1}{x + k}\right), \qquad \text{且对一切 } x > 1:\; \ln(x - 1) \le \psi(x) \le \ln x$$
4. **Trigamma 级数与严格单调性**：对一切 $x > 0$，
   $$\psi_1(x) = \psi'(x) = \sum_{k=0}^{\infty} \frac{1}{(x + k)^2} > 0, \qquad \text{特别地 } \psi_1(1) = \sum_{k=1}^{\infty}\frac{1}{k^2} = \frac{\pi^2}{6}$$

**完整无跳步证明（极其干净的凸性夹逼证法！）**：
1. 对 $\ln\Gamma(x + 1) = \ln x + \ln\Gamma(x)$ 两端关于 $x$ 求导，瞬间得到 $\psi(x + 1) = \frac{1}{x} + \psi(x)$！
2. 反复应用（1）$n$ 次，得一般移位恒等式：
   $$\psi(x + n) = \psi(x) + \sum_{k=0}^{n-1}\frac{1}{x + k} \implies \psi(x) = \psi(x + n) - \sum_{k=0}^{n-1}\frac{1}{x + k} \qquad (\star)$$
   特别地取 $x = 1$ 得 $\psi(n + 1) = \psi(1) + H_n$！
   下证 **$\ln(t - 1) \le \psi(t) \le \ln t$（$\forall t > 1$）**：由定理 9.4（6），$\phi(t) := \ln\Gamma(t)$ 是严格凸可导函数，故在任意 $t > 1$ 处的切线斜率 $\psi(t) = \phi'(t)$ 必夹在左单位弦斜率与右单位弦斜率之间：
   $$\ln(t - 1) = \frac{\ln\Gamma(t) - \ln\Gamma(t - 1)}{1} \le \psi(t) \le \frac{\ln\Gamma(t + 1) - \ln\Gamma(t)}{1} = \ln t$$
   *(这里用到了 $\Gamma(t) = (t-1)\Gamma(t-1)$ 与 $\Gamma(t+1) = t\Gamma(t)$！)*
   特别取 $t = n \ge 2$ 并代入 $\psi(n) = \psi(1) + H_{n-1}$：
   $$\ln(n - 1) - H_{n - 1} \le \psi(1) \le \ln n - H_{n - 1} = \bigl(\ln(n - 1) - H_{n - 1}\bigr) + \ln\frac{n}{n - 1}$$
   令 $n \to \infty$：由第 05 章欧拉常数定义 $\gamma := \lim_{m\to\infty}(H_m - \ln m)$ 及 $\ln\frac{n}{n-1} \to 0$，左右两端同时逼近 $-\gamma$！由夹逼定理立证 **$\psi(1) = -\gamma$**！
3. 对任意 $x > 0$ 与 $n \ge 2$，将 $(\star)$ 式改写为：
   $$\psi(x) = \bigl(\psi(x + n) - \ln n\bigr) + \bigl(\ln n - H_n\bigr) + \sum_{k=0}^{n-1}\left(\frac{1}{k + 1} - \frac{1}{x + k}\right)$$
   - 第一项：将刚证完的不等式 $\ln(t - 1) \le \psi(t) \le \ln t$ 代入 $t = x + n$（$n > 1$），立得 $\ln\left(1 + \frac{x - 1}{n}\right) \le \psi(x + n) - \ln n \le \ln\left(1 + \frac{x}{n}\right)$，随 $n \to \infty$ 夹逼归 **$0$**！
   - 第二项：$\ln n - H_n \to -\gamma$！
   - 第三项：对所有 $k \ge 1$，通项绝对值满足 $\left|\frac{1}{k+1} - \frac{1}{x+k}\right| = \frac{|x - 1|}{(k+1)(x+k)} \le \frac{|x - 1|}{k^2}$，由 $p=2$ 级数比较知该无穷级数绝对收敛！
   合并三项即证 Digamma 无穷级数公式！
4. 对（3）的级数在任意闭区间 $[c, d] \subset (0, +\infty)$ 上逐项求导，导数通项满足一致控制 $\left|\frac{d}{dx}\left(\frac{1}{k+1} - \frac{1}{x+k}\right)\right| = \frac{1}{(x+k)^2} \le \frac{1}{(c+k)^2}$（可和 $p=2$ 级数！），可合法逐项求导（与定理 9.3 离散级数版完全同理），立得 $\psi_1(x) = \sum_{k=0}^\infty \frac{1}{(x+k)^2} > 0$！由此看出 $\psi(x)$ 在 $(0, +\infty)$ 上严格单调递增，从 $\lim_{x\to 0^+} \psi(x) = -\infty$ 增至 $\lim_{x\to+\infty}\psi(x) = +\infty$，由第 06 章介值定理恰有**唯一零点 $x_0 \approx 1.461632$**——恰好对应 $\Gamma(x)$ 在正半轴的唯一极小值点！$\blacksquare$

---

### 4.5 误差函数 $\mathrm{erf}(x)$、互补误差函数 $\mathrm{erfc}(x)$ 与高斯尾界

**定义 9.5（误差函数与互补误差函数）**
为了表达无初等原函数的高斯积分，定义**误差函数（Error Function）** $\mathrm{erf}(x)$ 与**互补误差函数（Complementary Error Function）** $\mathrm{erfc}(x)$ 为：
$$\mathrm{erf}(x) := \frac{2}{\sqrt{\pi}} \int_{0}^{x} e^{-t^2}\,dt, \qquad \mathrm{erfc}(x) := 1 - \mathrm{erf}(x) = \frac{2}{\sqrt{\pi}} \int_{x}^{+\infty} e^{-t^2}\,dt \qquad (x \in \mathbb{R})$$

**基础解析性质速查（直接由 FTC I、4.1 高斯积分与幂级数导出）**：
1. **奇偶性与单调性**：$\mathrm{erf}(0) = 0$，奇函数 $\mathrm{erf}(-x) = -\mathrm{erf}(x)$；由 FTC I 知 $\mathrm{erf}'(x) = \dfrac{2}{\sqrt{\pi}} e^{-x^2} > 0$，故严格单调递增；
2. **归一化极限**：直接由 4.1 节战果 A（$\int_0^\infty e^{-t^2}\,dt = \frac{\sqrt{\pi}}{2}$），立得 $\lim_{x\to+\infty}\mathrm{erf}(x) = 1$，$\lim_{x\to-\infty}\mathrm{erf}(x) = -1$；
3. **标准正态累积分布积分换算**：设 $\Phi(z) := \dfrac{1}{\sqrt{2\pi}} \int_{-\infty}^{z} e^{-u^2/2}\,du$。拆成 $\int_{-\infty}^0 + \int_0^z$，前一项由对称性等于 $\frac{1}{2}$；对后一项作换元 $t = u / \sqrt{2}$（$du = \sqrt{2}\,dt$），立得：
   $$\Phi(z) = \frac{1}{2} + \frac{1}{\sqrt{2\pi}} \int_{0}^{z/\sqrt{2}} e^{-t^2}\sqrt{2}\,dt = \frac{1}{2}\left[1 + \mathrm{erf}\!\left(\frac{z}{\sqrt{2}}\right)\right], \qquad 1 - \Phi(z) = \frac{1}{2}\,\mathrm{erfc}\!\left(\frac{z}{\sqrt{2}}\right)$$
4. **全实轴收敛的幂级数展开**：将 $e^{-t^2} = \sum_{n=0}^{\infty} \frac{(-1)^n t^{2n}}{n!}$（在任意闭区间 $[0, x]$ 上一致收敛）逐项积分（每项误差由交错级数 Leibniz 界控制！）：
   $$\mathrm{erf}(x) = \frac{2}{\sqrt{\pi}} \sum_{n=0}^{\infty} \frac{(-1)^n x^{2n + 1}}{n!\,(2n + 1)} = \frac{2}{\sqrt{\pi}}\left(x - \frac{x^3}{3} + \frac{x^5}{10} - \frac{x^7}{42} + \cdots\right)$$

---

**定理 9.9（高斯尾部非渐近双界：Mill's Ratio 双向夹逼与 Chernoff 上界）**
1. **Mill's Ratio 双向严格夹逼**：对一切正实数 $x > 0$，恒有：
   $$\frac{2}{\sqrt{\pi}}\,\frac{x}{2x^2 + 1}\,e^{-x^2} < \mathrm{erfc}(x) < \frac{e^{-x^2}}{\sqrt{\pi}\,x}$$
   从而立得经典大 $x$ 渐近等价式：$\mathrm{erfc}(x) \sim \dfrac{e^{-x^2}}{\sqrt{\pi}\,x}$（$x \to +\infty$）！
2. **Chernoff 型全非负轴简明上界**：对一切 $x \ge 0$（包括极小 $x$！），恒有：
   $$\mathrm{erfc}(x) \le e^{-x^2}$$
   *(💡 注意对比：当 $x < \frac{1}{\sqrt{\pi}} \approx 0.564$ 时，Mill 上界系数 $\frac{1}{\sqrt{\pi} x} > 1$，反而是 Chernoff 界 $e^{-x^2}$ 更紧；而一旦 $x > \frac{1}{\sqrt{\pi}}$，Mill 上界多了一个衰减因子 $\frac{1}{\sqrt{\pi} x}$，显著紧于 Chernoff 界！)*

**完整无跳步证明（极简 6 行杀招！）**：
1. **证 Mill's Ratio 双界**：考察 $J(x) := \int_x^{+\infty} e^{-t^2}\,dt = \frac{\sqrt{\pi}}{2}\mathrm{erfc}(x)$（$x > 0$）。对 $J(x) = \int_x^\infty \frac{1}{2t}\cdot(2t e^{-t^2})\,dt$ 施展一次分部积分（$u = \frac{1}{2t},\; dv = 2t e^{-t^2}\,dt \implies v = -e^{-t^2}$）：
   $$J(x) = \left[-\frac{e^{-t^2}}{2t}\right]_{x}^{+\infty} - \int_{x}^{+\infty} \frac{e^{-t^2}}{2t^2}\,dt = \frac{e^{-x^2}}{2x} - \int_{x}^{+\infty} \frac{e^{-t^2}}{2t^2}\,dt$$
   - **立得上界**：因为后一项积分 $\int_x^\infty \frac{e^{-t^2}}{2t^2}\,dt > 0$，直接扔掉即得 **$J(x) < \dfrac{e^{-x^2}}{2x}$**！
   - **立得下界**：对一切 $t > x > 0$ 恒有 $\dfrac{1}{2t^2} < \dfrac{1}{2x^2}$，故 $\int_x^\infty \frac{e^{-t^2}}{2t^2}\,dt < \frac{1}{2x^2}\int_x^\infty e^{-t^2}\,dt = \frac{1}{2x^2}J(x)$！代入上式移项：
     $$\left(1 + \frac{1}{2x^2}\right) J(x) > \frac{e^{-x^2}}{2x} \implies J(x) > \frac{x}{2x^2 + 1}\,e^{-x^2}$$
   将上下界同乘 $\dfrac{2}{\sqrt{\pi}}$ 即证！两界比值为 $\dfrac{1/(2x)}{x/(2x^2+1)} = 1 + \dfrac{1}{2x^2} \xrightarrow{x\to+\infty} 1$，故渐近等价立现！
2. **证 Chernoff 上界**：构造辅助函数 $g(x) := e^{-x^2} - \mathrm{erfc}(x)$（$x \ge 0$）。计算边界与导数：
   - $g(0) = 1 - 1 = 0$，且 $\lim_{x\to+\infty} g(x) = 0 - 0 = 0$；
   - $g'(x) = -2x e^{-x^2} + \dfrac{2}{\sqrt{\pi}} e^{-x^2} = 2 e^{-x^2}\left(\dfrac{1}{\sqrt{\pi}} - x\right)$！
   可见 $g(x)$ 在 $[0, \frac{1}{\sqrt{\pi}}]$ 上严格递增（从 $0$ 爬上正峰），在 $[\frac{1}{\sqrt{\pi}}, +\infty)$ 上严格递减（单调回落至 $0$），因此对一切 $x \ge 0$ 恒有 $g(x) \ge 0 \implies \mathrm{erfc}(x) \le e^{-x^2}$！$\blacksquare$

---

### 4.6 Dirac $\delta(x)$ 广义函数：从“逻辑矛盾”到分布与恒等逼近序列

#### 第一步：直面矛盾——为什么 $\delta(x)$ 绝不是普通函数？
许多非纯数学教材把 Dirac $\delta$ 写成：
$$\delta(x) \text{“}=\text{”} \begin{cases} +\infty, & x = 0 \\ 0, & x \neq 0 \end{cases}, \qquad \text{且 } \int_{-\infty}^{+\infty} \delta(x)\,dx = 1$$
请立刻用第 08 章的严谨眼光识破它：**在普通函数（点态映射 $f : \mathbb{R} \to \mathbb{R}$）的世界里，这根本是不可能存在的矛盾！** 因为由第 08 章定理，改变有界函数在单个点（乃至有限个点）上的取值绝不改变其 Riemann 积分（即便升级到第 33 章 Lebesgue 积分，单点集测度仍为 $0$，单点取 $+\infty$ 照样积分 $= 0$！）。因此，上面那条分段式**只是直觉草图，绝不是数学定义**。

为了给 Dirac $\delta$ 颁发合法的数学身份证，现代分析发展出两条高度互补的严格路线：

---

#### 第二步：严格路线一——Schwartz 广义函数（分布，Distribution）视角

一个普通局部可积函数 $f$ 究竟靠什么在积分里发挥作用？不是靠它孤立的单点值，而是靠它和任意光滑函数 $\varphi$ 做内积配对产生的数值：
$$T_f[\varphi] := \int_{-\infty}^{+\infty} f(x)\,\varphi(x)\,dx$$
法国数学家 Laurent Schwartz（1950 年菲尔兹奖得主）反客为主：**干脆抛开“函数在每点取几”的执念，直接把“吃进一个光滑测试函数、吐出一个实数的连续线性泛函”定义为广义函数（Distribution）！**

**定义 9.6（测试函数空间与 Dirac $\delta$ 分布）**
1. **测试函数空间（Space of Test Functions）** $\mathcal{D}(\mathbb{R}) := C_c^\infty(\mathbb{R})$：由全体在 $\mathbb{R}$ 上**无穷次可微**且具有**紧支集（Compact Support，即存在某个有限区间 $[-R, R]$ 使其在区间外恒为 $0$）**的函数 $\varphi : \mathbb{R} \to \mathbb{R}$ 构成。
   *(💡 跨章呼应第 07 章！这个空间不是空集！把第 07 章见过的 Cauchy 非解析光滑函数 $e^{-1/x^2}$ 稍作变形，即可拼出分析学最著名的 **鼓包函数（Bump Function）**：*
   $$\eta(x) := \begin{cases} e^{-\frac{1}{1 - x^2}}, & |x| < 1 \\ 0, & |x| \ge 1 \end{cases} \in C_c^\infty(\mathbb{R})$$
   *它在 $[-1, 1]$ 外严丝合缝地归零，却在 $x = \pm 1$ 处无穷阶光滑衔接！)*
2. **Dirac $\delta$ 分布（Dirac Delta Distribution）**：定义为将任意测试函数 $\varphi \in C_c^\infty(\mathbb{R})$（实际上任何在 $x_0$ 连续的函数均可）直接映射为其在指定点取值的**线性泛函**：
   $$\langle \delta, \varphi \rangle := \varphi(0), \qquad \langle \delta_{x_0}, \varphi \rangle := \varphi(x_0)$$
   为与普通函数积分记号保持无缝兼容，数学与物理文献普遍采用如下**形式积分记法**（称为 **筛选性质，Sifting Property**）：
   $$\int_{-\infty}^{+\infty} \delta(x)\,\varphi(x)\,dx := \varphi(0), \qquad \int_{-\infty}^{+\infty} \delta(x - x_0)\,\varphi(x)\,dx := \varphi(x_0)$$

> 💡 **论文符号对照**：你在不同文献里可能同时看到 $\langle \delta, \varphi \rangle$、$\delta[\varphi]$、$\int \delta(x)\varphi(x)\,dx$ 或概率论测度记号 $\int \varphi(x)\,d\delta_0(x)$（Dirac 点质量测度，第 33 章），它们表达的都是完全相同的数学内核——**把测试函数 $\varphi$ 在指定点的取值精准“筛”出来**！

---

#### 第三步：严格路线二——恒等逼近序列（Approximation to the Identity / Nascent Delta Sequence）

虽然 $\delta$ 本身不是普通函数，但它可以写成一族**极其规矩的普通光滑函数在积分作用下的极限**！

**定义 9.7（Dirac $\delta$ 恒等逼近序列 / 软化核）**
一族非负可积函数 $\{\phi_\varepsilon\}_{\varepsilon > 0}$ 若同时满足以下三条公理，则称为一个 **恒等逼近序列（Approximation to the Identity，又称 Dirac 序列或软化核 Mollifier）**：
1. **非负性**：$\forall \varepsilon > 0,\; \forall x \in \mathbb{R},\; \phi_\varepsilon(x) \ge 0$；
2. **单位面积归一化**：$\forall \varepsilon > 0,\; \displaystyle \int_{-\infty}^{+\infty} \phi_\varepsilon(x)\,dx = 1$；
3. **质量向原点集中**：对任意固定半径 $r > 0$，$\displaystyle \lim_{\varepsilon \to 0^+} \int_{|x| \ge r} \phi_\varepsilon(x)\,dx = 0$。

**三大经典 Dirac 逼近核检验**：
- **高斯核（Gaussian Kernel，最核心！）**：$\phi_\sigma(x) := \dfrac{1}{\sqrt{2\pi}\sigma} e^{-\frac{x^2}{2\sigma^2}}$（$\sigma > 0$）。
  - 验公理 2：换元 $u = \frac{x}{\sqrt{2}\sigma}$，$\int_{-\infty}^\infty \phi_\sigma(x)\,dx = \frac{1}{\sqrt{\pi}}\int_{-\infty}^\infty e^{-u^2}\,du = \frac{\sqrt{\pi}}{\sqrt{\pi}} = 1$（对接 4.1 节战果 A！）；
  - 验公理 3：$\int_{|x| \ge r} \phi_\sigma(x)\,dx = \mathrm{erfc}\!\left(\dfrac{r}{\sqrt{2}\sigma}\right) \le e^{-\frac{r^2}{2\sigma^2}} \xrightarrow{\sigma \to 0^+} 0$（对接 4.5 节定理 9.9！全章完美闭环！）。
- **Cauchy / Lorentz 核**：$L_\varepsilon(x) := \dfrac{1}{\pi}\dfrac{\varepsilon}{x^2 + \varepsilon^2}$。积分得 $\frac{1}{\pi}\Bigl[\arctan\frac{x}{\varepsilon}\Bigr]_{-\infty}^{+\infty} = 1$；尾质量 $= 1 - \frac{2}{\pi}\arctan\frac{r}{\varepsilon} \to 0$。
- **矩形盒核（Boxcar Kernel）**：$B_\varepsilon(x) := \dfrac{1}{2\varepsilon}\mathbf{1}_{[-\varepsilon, \varepsilon]}(x)$。一旦 $\varepsilon < r$，尾质量直接严格等于 $0$！

**定理 9.10（恒等逼近筛选定理——完整 $\varepsilon$-$\delta$ 无跳步证明！）**
设 $\{\phi_\varepsilon\}_{\varepsilon > 0}$ 是满足定义 9.7 的任意恒等逼近序列，函数 $f : \mathbb{R} \to \mathbb{R}$ 在全实轴上**有界**（即存在 $M > 0$ 使 $\forall x \in \mathbb{R},\; |f(x)| \le M$）且在点 $x_0$ 处**连续**（并在任意有界区间可积）。则：
$$\lim_{\varepsilon \to 0^+} \int_{-\infty}^{+\infty} \phi_\varepsilon(x - x_0)\,f(x)\,dx = f(x_0)$$

**完整无跳步证明**：
任给精度 $\eta > 0$。
1. **利用单位面积（公理 2）凑差**：因 $\int_{-\infty}^\infty \phi_\varepsilon(x - x_0)\,dx = \int_{-\infty}^\infty \phi_\varepsilon(u)\,du = 1$，故可以把常数 $f(x_0)$ 塞进积分号里相减：
   $$\left|\int_{-\infty}^{+\infty} \phi_\varepsilon(x - x_0)\,f(x)\,dx - f(x_0)\right| = \left|\int_{-\infty}^{+\infty} \phi_\varepsilon(x - x_0)\,\bigl(f(x) - f(x_0)\bigr)\,dx\right| \le \int_{-\infty}^{+\infty} \phi_\varepsilon(x - x_0)\,\bigl|f(x) - f(x_0)\bigr|\,dx$$
   *(此处用到了公理 1 非负性：$\phi_\varepsilon \ge 0$！)*
2. **用 $f$ 在 $x_0$ 的连续性划定近场半径 $r$**：针对 $\frac{\eta}{2} > 0$，存在 $r > 0$，使凡 $|x - x_0| < r$ 皆有 $|f(x) - f(x_0)| < \dfrac{\eta}{2}$。
3. **劈成近场 $|x - x_0| < r$ 与远场 $|x - x_0| \ge r$ 两段**：
   - **近场贡献**：
     $$\int_{|x - x_0| < r} \phi_\varepsilon(x - x_0)\,\bigl|f(x) - f(x_0)\bigr|\,dx \le \frac{\eta}{2}\int_{|x - x_0| < r} \phi_\varepsilon(x - x_0)\,dx \le \frac{\eta}{2}\cdot 1 = \frac{\eta}{2}$$
   - **远场贡献**：利用全局有界性 $|f(x) - f(x_0)| \le |f(x)| + |f(x_0)| \le 2M$，并令 $u = x - x_0$：
     $$\int_{|x - x_0| \ge r} \phi_\varepsilon(x - x_0)\,\bigl|f(x) - f(x_0)\bigr|\,dx \le 2M \int_{|u| \ge r} \phi_\varepsilon(u)\,du$$
4. **用公理 3 锁死远场**：随着固定 $r > 0$ 已定，由质量集中公理存在 $\varepsilon_0 > 0$，使当 $0 < \varepsilon < \varepsilon_0$ 时 $\int_{|u| \ge r} \phi_\varepsilon(u)\,du < \dfrac{\eta}{4M}$，于是远场贡献 $< 2M \cdot \dfrac{\eta}{4M} = \dfrac{\eta}{2}$！
5. **合并**：对一切 $0 < \varepsilon < \varepsilon_0$，总误差 $< \dfrac{\eta}{2} + \dfrac{\eta}{2} = \eta$！即证极限精准等于 $f(x_0)$！$\blacksquare$

> 💡 **进阶直觉（高斯筛选的精确二阶偏差！）**：如果 $f \in C^2$ 且使用对称高斯核 $\phi_\sigma$，对 $f(x_0 + \sigma z)$ 作二阶泰勒展开 $f(x_0) + f'(x_0)\sigma z + \frac{1}{2}f''(x_0)\sigma^2 z^2 + o(\sigma^2)$ 再与标准高斯核 $\phi_1(z)$ 积分（奇数次项积分为 $0$，$\int z^2\phi_1(z)\,dz = 1$！），立得：
> $$\int_{-\infty}^{+\infty} \phi_\sigma(x - x_0)\,f(x)\,dx = f(x_0) + \frac{1}{2}f''(x_0)\,\sigma^2 + o(\sigma^2)$$
> 也就是说，高斯筛选不仅收敛，而且以极快的 $O(\sigma^2)$ 速度收敛——后文第 6 节 Python 实测将逐位验证这行公式！

---

#### 第四步：Dirac $\delta$ 的五大严格运算法则与广义导数

检验任意关于广义函数的等式 $S = T$，**唯一合法的标准动作是：把左右两边同时套在任意测试函数 $\varphi \in C_c^\infty(\mathbb{R})$ 上做积分配对，验证 $\langle S, \varphi \rangle = \langle T, \varphi \rangle$**！

1. **偶对称性**：$\delta(-x) = \delta(x)$（下方线性缩放律取 $a = -1$ 的特例）。
2. **线性缩放律（⚠️ 绝不能漏绝对值 $|a|$！）**：对任意非零实数 $a \neq 0$，
   $$\delta(ax) = \frac{1}{|a|}\,\delta(x)$$
   **无跳步推导**：对任意测试函数 $\varphi$ 考察形式积分 $\int_{-\infty}^{+\infty} \delta(ax)\,\varphi(x)\,dx$，作变量代换 $u = ax$（$x = u/a,\; dx = du / a$）：
   - 若 $a > 0$：积分限保持 $(-\infty, +\infty)$，得 $\int_{-\infty}^{+\infty} \delta(u)\,\varphi(u/a)\,\dfrac{du}{a} = \dfrac{1}{a}\varphi(0)$；
   - 若 $a < 0$：积分限**上下翻转**为 $(+\infty, -\infty)$！将其翻正须多添一个负号，于是 $-\dfrac{1}{a} = \dfrac{1}{|a|}$，得 $\int_{-\infty}^{+\infty} \delta(u)\,\varphi(u/a)\,\dfrac{du}{|a|} = \dfrac{1}{|a|}\varphi(0)$！
   合并两种情形：对一切 $a \neq 0$，恒有 $\langle \delta(ax), \varphi \rangle = \frac{1}{|a|}\varphi(0) = \left\langle \frac{1}{|a|}\delta, \varphi \right\rangle$！
3. **与光滑函数相乘**：$f(x)\,\delta(x - x_0) = f(x_0)\,\delta(x - x_0)$。（因为 $\int f(x)\delta(x-x_0)\varphi(x)\,dx = \bigl(f\cdot\varphi\bigr)(x_0) = f(x_0)\varphi(x_0) = \int f(x_0)\delta(x-x_0)\varphi(x)\,dx$！）
4. **复合函数零点展开公式（论文计算高频核武器！）**：
   设 $g \in C^1(\mathbb{R})$ 只有孤立的**简单零点** $\{x_k\}$（即 $g(x_k) = 0$ 且 $g'(x_k) \neq 0$），则：
   $$\delta\bigl(g(x)\bigr) = \sum_{k} \frac{\delta(x - x_k)}{|g'(x_k)|}$$
   **无跳步推导**：在每个简单零点 $x_k$ 周围，因 $g'(x_k) \neq 0$ 且 $g'$ 连续，存在足够小的互不相交开区间 $I_k = (x_k - r_k, x_k + r_k)$ 使 $g$ 在 $I_k$ 上严格单调（反函数 $g_k^{-1}$ 存在且可导，第 07 章定理 7.2！）。在所有 $I_k$ 之外 $|g(x)|$ 远离 $0$，对逼近核 $\phi_\varepsilon(g(x))$ 无贡献；在每个 $I_k$ 内作换元 $u = g(x)$（$du = g'(x)\,dx$，若 $g'(x_k) < 0$ 则翻正上下限自动产生绝对值 $|g'(x)|$！）：
   $$\int_{I_k} \delta\bigl(g(x)\bigr)\,\varphi(x)\,dx = \int_{g(I_k)} \delta(u)\,\frac{\varphi\bigl(g_k^{-1}(u)\bigr)}{\bigl|g'\bigl(g_k^{-1}(u)\bigr)\bigr|}\,du = \frac{\varphi(x_k)}{|g'(x_k)|}$$
   把所有零点处的贡献相加，即证！$\blacksquare$
5. **广义导数（弱导数）与 Heaviside 阶跃函数**：
   对任意普通光滑函数 $f$ 与紧支集测试函数 $\varphi \in C_c^\infty(\mathbb{R})$，分部积分因 $\varphi(\pm\infty) = 0$ 自动杀掉边界项：$\int_{-\infty}^\infty f'(x)\varphi(x)\,dx = -\int_{-\infty}^\infty f(x)\varphi'(x)\,dx$。于是 Schwartz 直接借此**定义任意分布 $T$ 的广义导数 $T'$**（把求导重担从粗糙对象 $T$ 转嫁到无限光滑的 $\varphi$ 身上！）：
   $$\langle T', \varphi \rangle := -\langle T, \varphi' \rangle \qquad \bigl(\forall \varphi \in C_c^\infty(\mathbb{R})\bigr)$$
   - **立证 Heaviside 单位阶跃函数 $H(x) := \mathbf{1}_{[0, +\infty)}(x)$ 的广义导数就是 $\delta(x)$**：
     $$\langle H', \varphi \rangle = -\int_{-\infty}^{+\infty} H(x)\,\varphi'(x)\,dx = -\int_{0}^{+\infty} \varphi'(x)\,dx = -\Bigl[\varphi(x)\Bigr]_{0}^{+\infty} = -\bigl(0 - \varphi(0)\bigr) = \varphi(0) = \langle \delta, \varphi \rangle$$
     故在广义函数意义下，**$H'(x) = \delta(x)$**！（这赋予了“阶跃跳高 $+1$ 的斜率是单位脉冲 $\delta$”完全严密的数学涵义！）
   - **立得 $\delta$ 的 $k$ 阶广义导数**：反复转移导数 $k$ 次，得：
     $$\langle \delta^{(k)}, \varphi \rangle = (-1)^k \varphi^{(k)}(0) \quad \text{即形式记作} \quad \int_{-\infty}^{+\infty} \delta^{(k)}(x - x_0)\,\varphi(x)\,dx = (-1)^k \varphi^{(k)}(x_0)$$

> ⚠️ **易错陷阱：绝对不能把两个 Dirac $\delta$ 直接相乘！**
> 广义函数空间是一个合法的线性空间（可以加减、数乘、求任意阶导数、与光滑函数相乘），但**它不是乘法代数**——像 $\delta(x)^2$ 这样的表达式在 Schwartz 分布理论中**没有严格定义**！
> 用高斯逼近序列立见端倪：计算 $\phi_\sigma(x)^2$ 的总面积：
> $$\int_{-\infty}^{+\infty} \phi_\sigma(x)^2\,dx = \frac{1}{2\pi\sigma^2}\int_{-\infty}^{+\infty} e^{-\frac{x^2}{\sigma^2}}\,dx = \frac{1}{2\pi\sigma^2}\cdot \sqrt{\pi}\,\sigma = \frac{1}{2\sqrt{\pi}\,\sigma} \xrightarrow{\sigma \to 0^+} +\infty$$
> 平方后连质量都彻底爆炸发散了，根本不可能收敛到任何有限分布！阅读论文若在推导草稿中看到 $\delta(x)^2$，务必警惕是否发生了非法形式运算！

---

## 5. 经典手算例题精讲

### 例题 9.1（Leibniz 积分号下求导实战：破解对数奇异积分）
对参数 $a > -1$，严格计算反常含参积分：
$$I(a) := \int_{0}^{1} \frac{x^a - 1}{\ln x}\,dx$$

**无跳步解答**：
1. **核验积分与控制条件**：任取任意紧子区间 $[a_0, a_1] \subset (-1, +\infty)$，被积函数 $f(a, x) := \dfrac{x^a - 1}{\ln x}$ 在 $x \to 1^-$ 处为可去奇点（由洛必达法则 $\lim_{x\to 1^-}\frac{x^a - 1}{\ln x} = \lim_{x\to 1^-}\frac{a x^{a-1}}{1/x} = a$）；在 $x \to 0^+$ 处因 $a_0 > -1$，$|f(a, x)| \le \frac{x^{a_0} + 1}{|\ln x|}$ 在 $(0, 1/2]$ 可积，故 $I(a)$ 收敛。
   对参数 $a$ 求偏导，分母里棘手的 $\ln x$ 瞬间被精准消去！
   $$\frac{\partial f}{\partial a}(a, x) = \frac{x^a \ln x}{\ln x} = x^a \qquad (0 < x < 1)$$
   对一切 $a \in [a_0, a_1]$ 与 $x \in (0, 1)$，因 $0 < x < 1$ 故 $x^a \le x^{a_0} =: g(x)$！而因为 $a_0 > -1$，控制函数满足 $\int_0^1 g(x)\,dx = \int_0^1 x^{a_0}\,dx = \frac{1}{a_0 + 1} < +\infty$！
2. **合法应用定理 9.3（2）求导**：
   $$I'(a) = \int_{0}^{1} x^a\,dx = \left[\frac{x^{a + 1}}{a + 1}\right]_{0}^{1} = \frac{1}{a + 1} \qquad (\forall a > -1)$$
3. **回推原函数并定常数**：对 $a$ 积分得 $I(a) = \ln(a + 1) + C$。代入特值 $a = 0$，被积函数 $\frac{x^0 - 1}{\ln x} \equiv 0$，故 $I(0) = 0 \implies \ln 1 + C = 0 \implies C = 0$！
   因此对一切 $a > -1$，精确闭式为：
   $$\int_{0}^{1} \frac{x^a - 1}{\ln x}\,dx = \ln(a + 1) \qquad \blacksquare$$

---

### 例题 9.2（Gamma 与 Beta 联合秒杀两大经典反常积分）
利用 Gamma 与 Beta 函数的核心公式，计算下列两个反常积分的精确闭式值：
$$\text{(a)}\;\; J_1 := \int_{0}^{+\infty} x^4 e^{-2x^2}\,dx, \qquad \text{(b)}\;\; J_2 := \int_{0}^{+\infty} \frac{\sqrt{x}}{(1 + x)^3}\,dx$$

**无跳步解答**：
- **求解 (a)**：目标是将指数部分 $e^{-2x^2}$ 化为标准 Gamma 核 $e^{-t}$。令 $t = 2x^2$（$x \in (0, +\infty)$ 严格递增对应 $t \in (0, +\infty)$），解出：
  $$x = \frac{t^{1/2}}{\sqrt{2}}, \qquad dx = \frac{1}{2\sqrt{2}}\,t^{-1/2}\,dt, \qquad x^4 = \frac{t^2}{4}$$
  代入积分：
  $$J_1 = \int_{0}^{+\infty} \frac{t^2}{4}\, e^{-t} \cdot \frac{1}{2\sqrt{2}}\,t^{-1/2}\,dt = \frac{1}{8\sqrt{2}} \int_{0}^{+\infty} t^{3/2} e^{-t}\,dt = \frac{1}{8\sqrt{2}}\,\Gamma\!\left(\frac{5}{2}\right)$$
  连续使用 Gamma 递推律与 $\Gamma(1/2) = \sqrt{\pi}$：
  $$\Gamma\!\left(\frac{5}{2}\right) = \frac{3}{2}\,\Gamma\!\left(\frac{3}{2}\right) = \frac{3}{2}\cdot\frac{1}{2}\,\Gamma\!\left(\frac{1}{2}\right) = \frac{3\sqrt{\pi}}{4}$$
  合并化简并分母有理化：
  $$J_1 = \frac{1}{8\sqrt{2}} \cdot \frac{3\sqrt{\pi}}{4} = \frac{3\sqrt{\pi}}{32\sqrt{2}} = \frac{3\sqrt{2\pi}}{64}$$
- **求解 (b)**：直接对比 Beta 函数无穷区间有理形式 $B(\alpha, \beta) = \int_0^{+\infty} \dfrac{x^{\alpha - 1}}{(1 + x)^{\alpha + \beta}}\,dx$（性质 9.6（3））！
  对号入座：
  $$\alpha - 1 = \frac{1}{2} \implies \alpha = \frac{3}{2}, \qquad \alpha + \beta = 3 \implies \beta = \frac{3}{2}$$
  由 Beta-Gamma 关系式（定理 9.7）：
  $$J_2 = B\!\left(\frac{3}{2},\; \frac{3}{2}\right) = \frac{\Gamma(3/2)\,\Gamma(3/2)}{\Gamma(3)} = \frac{\left(\frac{1}{2}\sqrt{\pi}\right)^2}{2!} = \frac{\pi / 4}{2} = \frac{\pi}{8} \qquad \blacksquare$$

---

### 例题 9.3（Dirac $\delta$ 复合零点积分与折线函数的二阶广义导数）
1. 计算形式积分 $\displaystyle K := \int_{-3}^{3} (x^3 + 2x + 5)\,\delta(x^2 - 4)\,dx$；
2. 求绝对值函数 $f(x) := |x|$ 的一阶与二阶广义导数 $f'(x), f''(x)$，并给出几何解释。

**无跳步解答**：
1. 令 $g(x) := x^2 - 4$，解 $g(x) = 0$ 得两个简单零点 $x_1 = -2$ 与 $x_2 = 2$（均落在积分开区间 $(-3, 3)$ 内部！若某零点落于区间外部则不计入！）。计算导数模长：$|g'(-2)| = |-4| = 4$，$|g'(2)| = |4| = 4$。
   由复合零点展开公式（4.6 节法则 4）：
   $$\delta(x^2 - 4) = \frac{\delta(x + 2)}{4} + \frac{\delta(x - 2)}{4}$$
   记 $h(x) := x^3 + 2x + 5$，套用筛选性质：
   $$K = \frac{h(-2)}{4} + \frac{h(2)}{4} = \frac{(-8 - 4 + 5) + (8 + 4 + 5)}{4} = \frac{-7 + 17}{4} = \frac{10}{4} = \frac{5}{2}$$
   *(注：注意偶对称部分 $x^3 + 2x$ 在 $\pm 2$ 处正好正负抵消，只剩常数项 $5$ 贡献 $(5+5)/4 = 5/2$！)*
2. 对任意测试函数 $\varphi \in C_c^\infty(\mathbb{R})$，依据广义导数定义 $\langle f', \varphi \rangle = -\langle f, \varphi' \rangle$，分段拆开绝对值并分别施展分部积分（利用 $\varphi(\pm\infty) = 0$）：
   $$\begin{aligned}
   \langle f', \varphi \rangle &= -\int_{-\infty}^{0} (-x)\varphi'(x)\,dx - \int_{0}^{+\infty} x\,\varphi'(x)\,dx \\
   &= \left(\Bigl[x\varphi(x)\Bigr]_{-\infty}^{0} - \int_{-\infty}^{0} \varphi(x)\,dx\right) - \left(\Bigl[x\varphi(x)\Bigr]_{0}^{+\infty} - \int_{0}^{+\infty} \varphi(x)\,dx\right) \\
   &= \int_{-\infty}^{+\infty} \mathrm{sgn}(x)\,\varphi(x)\,dx
   \end{aligned}$$
   其中符号函数 $\mathrm{sgn}(x) := 2H(x) - 1$（$x < 0$ 取 $-1$，$x > 0$ 取 $+1$）！于是**一阶广义导数 $f'(x) = 2H(x) - 1$**。
   再求二阶广义导数，直接利用常数导数为 $0$ 以及 $H'(x) = \delta(x)$：
   $$f''(x) = \bigl(2H(x) - 1\bigr)' = 2H'(x) = \mathbf{2\,\delta(x)}$$
   **几何透视**：$|x|$ 在原点左侧斜率为 $-1$、右侧斜率为 $+1$，在原点处折出一个**斜率净跳变量为 $+2$ 的尖角**——普通微积分只能在原点无奈摊手宣布“不可导”，而广义导数却精准地将这处 $+2$ 的斜率跳变记录为原点处强度为 $2$ 的脉冲 $2\delta(x)$！$\blacksquare$

---

## 6. Python 可视化与数值/符号验证

本节配套脚本 [`scripts/ch09_special_functions_leibniz_dirac.py`](../scripts/ch09_special_functions_leibniz_dirac.py) 已在 `mathexpert` Conda 环境中实跑通过，同步完成全章四大核心模块的 SymPy 符号校验、SciPy 高精度数值验证与双联高清可视化：

![Gamma / Digamma 延拓全貌与误差函数高斯尾界夹逼](../assets/ch09_gamma_digamma_erf.png)

*图 1（左）：$\Gamma(x)$ 在正半轴穿过所有离散阶乘锚点 $(n+1, n!)$、在 $x_0 \approx 1.4616$ 处取得唯一正极小值（恰好对准 Digamma 紫色虚线的唯一零点 $\psi(x_0) = 0$！），而在负半轴借助递推延拓在 $0, -1, -2, -3$ 处形成交替翻号的一阶极点。（右）：半对数坐标系下，$\mathrm{erfc}(x)$ 的超指数衰减尾巴被 Mill's Ratio 红绿双界死死焊合（$x \ge 2$ 时几乎肉眼难分！），左下角插图同步展示奇对称 S 形曲线 $\mathrm{erf}(x)$ 全貌。*

![Dirac δ 的高斯恒等逼近序列与筛选卷积定理](../assets/ch09_leibniz_and_dirac_delta.png)

*图 2（左）：随着高斯标准差 $\sigma$ 从 $0.80$ 逐级缩至 $0.08$，核函数 $\phi_\sigma(x)$ 迅速收窄拔尖至 $4.99$，两翼按 $\mathrm{erfc}(r/(\sqrt{2}\sigma))$ 超指数归零，但总面积死守恒等于 $1$。（右）：恒等逼近筛选定理实测——随着 $\sigma$ 从 $0.65 \to 0.28 \to 0.09$ 缩小，平滑滤波曲线 $\int \phi_\sigma(u - x)f(u)\,du$ 在整条数轴上（特别标注探针点 $x_0 = 0.70$）精准收敛回黑色真实函数 $f(x)$！*

### 完整可运行 Python 验证与绘图脚本

```python
"""
第 09 章配套脚本：Gamma / Beta / Digamma / 误差函数 erf(x)、Leibniz 积分号下求导法则
（含 Dirichlet 积分精确值 π/2 与反例验证），以及 Dirac δ(x) 高斯恒等逼近序列与筛选性质。

生成图像：
1. assets/ch09_gamma_digamma_erf.png
   - 左图：Gamma 函数 Γ(x) 延拓全貌（含正半轴插值阶乘点、负半轴交替极点）与 Digamma 函数 ψ(x) 零点对应
   - 右图：误差函数 erf(x)、互补误差函数 erfc(x) 与高斯尾界（Mill's Ratio 上下界与 Chernoff 界）对数夹逼验证
2. assets/ch09_leibniz_and_dirac_delta.png
   - 左图：高斯窄峰序列 φ_σ(x) 逼近 Dirac δ(x)（随 σ 缩小峰高冲向 +∞，总面积恒等于 1）
   - 右图：Dirac δ 筛选性质与卷积恒等逼近：(f * φ_σ)(x) 随 σ -> 0+ 精准收敛回原函数 f(x)
"""

import math
import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import sympy as sp
from scipy import integrate, optimize, special

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
GAMMA_X_MIN = -3.75                        # 图 1 左图：Gamma 展示左边界
GAMMA_X_MAX = 4.35                         # 图 1 左图：Gamma 展示右边界
GAUSS_SIGMAS = [0.80, 0.40, 0.20, 0.08]    # 图 2 左图：高斯逼近序列标准差 σ
CONV_SIGMAS = [0.65, 0.28, 0.09]           # 图 2 右图：卷积滤波平滑标准差 σ
PROBE_X0 = 0.70                            # 图 2 右图：重点监测筛选收敛的探针点 x0
# ==============================================================================


def _gaussian_kernel(x: np.ndarray | float, sigma: float) -> np.ndarray | float:
    """单位面积高斯恒等逼近核 φ_σ(x) = 1/(√(2π)σ) * exp(-x^2/(2σ^2))。"""
    return np.exp(-0.5 * (x / sigma) ** 2) / (math.sqrt(2.0 * math.pi) * sigma)


def _target_signal(x: np.ndarray | float) -> np.ndarray | float:
    """光滑测试函数 f(x) = 1.45 + 0.75 sin(2.1x) + 0.35 cos(3.8x) - 0.10 x^2。"""
    return 1.45 + 0.75 * np.sin(2.1 * x) + 0.35 * np.cos(3.8 * x) - 0.10 * x ** 2


def _target_signal_d2(x: float) -> float:
    """测试函数 f(x) 的精确二阶导数 f''(x)，用于验证高斯滤波 O(σ^2) 渐近偏差。"""
    return -0.75 * (2.1 ** 2) * math.sin(2.1 * x) - 0.35 * (3.8 ** 2) * math.cos(3.8 * x) - 0.20


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 09 章 Leibniz 法则、特殊函数族与 Dirac δ 符号及高精度数值验证。"""
    print("=" * 80)
    print("第 09 章核心数学命题：SymPy 符号与 NumPy / SciPy 数值验证")
    print("=" * 80)

    # 1. Leibniz 变上下限公式、Dirichlet 积分族、例题 9.1 与无控制函数失效反例
    x_s, t_s = sp.symbols("x t", real=True, positive=True)
    F_var = lambda xv: integrate.quad(lambda tv: math.sin(xv * tv) / tv, xv, xv ** 2, epsabs=1e-13, epsrel=1e-13)[0]
    x0_test, h_fd = 1.5, 1e-6
    num_deriv = (F_var(x0_test + h_fd) - F_var(x0_test - h_fd)) / (2.0 * h_fd)
    ana_deriv = (
        (math.sin(x0_test ** 3) / (x0_test ** 2)) * (2.0 * x0_test)
        - (math.sin(x0_test ** 2) / x0_test) * 1.0
        + (math.sin(x0_test ** 3) - math.sin(x0_test ** 2)) / x0_test
    )
    print("[1] Leibniz 积分号下求导法则与经典积分验证:")
    print(f"    变限检验 F(x)=∫_x^{{x^2}} sin(xt)/t dt 在 x={x0_test}: "
          f"理论值 = {ana_deriv:.10f} | 中心差分 = {num_deriv:.10f} | 差 = {abs(ana_deriv - num_deriv):.2e}")

    for aval in [0.5, 2.0, 4.0]:
        val_num, _ = integrate.quad(lambda u: (u ** aval - 1.0) / math.log(u), 0.0, 1.0, epsabs=1e-13, epsrel=1e-13)
        print(f"    例题 9.1 (a={aval:.1f}): 数值积分 = {val_num:.10f} | 理论 ln(a+1) = {math.log(aval + 1.0):.10f}")

    print("    Dirichlet 衰减族 I(α) = π/2 - arctan(α) 趋近 π/2 验证:")
    for alpha in [2.0, 0.5, 0.05]:
        val_dir, _ = integrate.quad(lambda u: math.exp(-alpha * u) * math.sin(u) / u, 0.0, np.inf, limit=400)
        exact_dir = 0.5 * math.pi - math.atan(alpha)
        print(f"      α={alpha:>4.2f}: 数值 = {val_dir:.10f} | π/2 - arctan(α) = {exact_dir:.10f}")

    f_bad = x_s ** 3 * sp.exp(-x_s ** 2 * t_s)
    F_bad_sym = sp.integrate(f_bad, (t_s, 0, sp.oo))
    fx_at_0 = sp.diff(f_bad, x_s).subs(x_s, 0)
    print(f"    失效反例 F(x)=∫_0^∞ x^3 e^{{-x^2 t}} dt = {F_bad_sym} => F'(0)=1, "
          f"而 ∫_0^∞ f_x(0,t) dt = {sp.integrate(fx_at_0, (t_s, 0, sp.oo))} (不一致收敛导致失效!)")

    # 2. Gamma / Beta / Digamma / Trigamma 核心恒等式验证
    print("\n[2] Gamma / Beta / Digamma 恒等式与极点留数验证:")
    euler_gamma = float(sp.EulerGamma.evalf(15))
    x_min_gamma = optimize.brentq(special.digamma, 1.0, 2.0, xtol=1e-14)
    print(f"    Γ(1/2) = {special.gamma(0.5):.10f} vs √π = {math.sqrt(math.pi):.10f}")
    print(f"    Γ 正半轴唯一极小值点 x0 = {x_min_gamma:.10f}, Γ(x0) = {special.gamma(x_min_gamma):.10f}, "
          f"ψ(x0) = {special.digamma(x_min_gamma):.2e}")
    print(f"    ψ(1)   = {special.digamma(1.0):.10f} vs -γ = {-euler_gamma:.10f}")
    print(f"    ψ_1(1) = {special.polygamma(1, 1.0):.10f} vs π^2/6 = {math.pi ** 2 / 6.0:.10f}")

    alpha_b, beta_b = 2.3, 1.7
    b_quad, _ = integrate.quad(lambda u: (u ** (alpha_b - 1.0)) * ((1.0 - u) ** (beta_b - 1.0)), 0.0, 1.0)
    b_gamma = special.gamma(alpha_b) * special.gamma(beta_b) / special.gamma(alpha_b + beta_b)
    print(f"    Beta-Gamma (2.3, 1.7): 积分 = {b_quad:.10f} | Γ(α)Γ(β)/Γ(α+β) = {b_gamma:.10f}")

    z_ref, z_dup = 0.3, 1.4
    print(f"    Euler 反射公式 (z=0.3): Γ(z)Γ(1-z) = {special.gamma(z_ref) * special.gamma(1 - z_ref):.10f} | "
          f"π/sin(πz) = {math.pi / math.sin(math.pi * z_ref):.10f}")
    print(f"    Legendre 倍元 (z=1.4):  左侧 = {special.gamma(z_dup) * special.gamma(z_dup + 0.5):.10f} | "
          f"右侧 = {(2 ** (1 - 2 * z_dup)) * math.sqrt(math.pi) * special.gamma(2 * z_dup):.10f}")

    eps_pole = 1e-7
    print(f"    负整数极点留数 (m=2): lim (x+2)Γ(x) ≈ {eps_pole * special.gamma(-2.0 + eps_pole):.10f} | 理论 = 0.5000000000")

    ex92_a = sp.simplify(sp.integrate(x_s ** 4 * sp.exp(-2 * x_s ** 2), (x_s, 0, sp.oo)))
    ex92_b = sp.simplify(sp.integrate(sp.sqrt(x_s) / (1 + x_s) ** 3, (x_s, 0, sp.oo)))
    print(f"    例题 9.2 (a) ∫_0^∞ x^4 e^{{-2x^2}} dx = {ex92_a} (≈ {float(ex92_a):.10f})")
    print(f"    例题 9.2 (b) ∫_0^∞ √x/(1+x)^3 dx      = {ex92_b} (≈ {float(ex92_b):.10f})")

    # 3. 误差函数 erf(x) 与 Mill's Ratio 高斯尾界验证
    print("\n[3] 互补误差函数 erfc(x) 的 Mill's Ratio 双向严格夹逼验证:")
    for xv in [0.5, 1.0, 2.0, 3.0]:
        erfc_val = special.erfc(xv)
        lb = (2.0 / math.sqrt(math.pi)) * (xv / (2.0 * xv ** 2 + 1.0)) * math.exp(-xv ** 2)
        ub = math.exp(-xv ** 2) / (math.sqrt(math.pi) * xv)
        chernoff = math.exp(-xv ** 2)
        print(f"    x={xv:.1f}: Mill下界 {lb:.4e} <= erfc(x)={erfc_val:.4e} <= Mill上界 {ub:.4e} | Chernoff={chernoff:.4e}")

    # 4. Dirac δ 高斯逼近筛选收敛与例题 9.3 复合零点积分验证
    print("\n[4] Dirac δ 恒等逼近筛选收敛与复合零点 δ(x^2 - 4) 验证:")
    exact_fx0, f2_x0 = float(_target_signal(PROBE_X0)), _target_signal_d2(PROBE_X0)
    for sig in [0.40, 0.15, 0.05, 0.01]:
        sifted, _ = integrate.quad(
            lambda u: _gaussian_kernel(u - PROBE_X0, sig) * _target_signal(u),
            PROBE_X0 - 8.0 * sig, PROBE_X0 + 8.0 * sig, epsabs=1e-13, epsrel=1e-13
        )
        print(f"    σ={sig:.2f}: 筛选值 = {sifted:.8f} (真值={exact_fx0:.8f}) | "
              f"偏差 = {sifted - exact_fx0:+.2e} | 理论 (1/2)f''(x0)σ^2 = {0.5 * f2_x0 * sig ** 2:+.2e}")

    for sig in [0.10, 0.02, 0.005]:
        comp_val, _ = integrate.quad(
            lambda u: (u ** 3 + 2.0 * u + 5.0) * _gaussian_kernel(u ** 2 - 4.0, sig),
            -3.0, 3.0, points=[-2.0, 2.0], limit=300, epsabs=1e-11, epsrel=1e-11
        )
        print(f"    复合零点 ∫_-3^3 (x^3+2x+5) φ_σ(x^2-4) dx (σ={sig:.3f}): {comp_val:.8f} (理论 = 2.50000000)")
    print("=" * 80)


def plot_gamma_digamma_erf() -> None:
    """绘制图 1：Gamma/Digamma 全实轴延拓与零点对应 + 误差函数 erf/erfc 与 Mill's Ratio 尾界。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.6, 6.0))

    eps_gap = 0.015
    intervals = [
        (GAMMA_X_MIN, -3.0 - eps_gap),
        (-3.0 + eps_gap, -2.0 - eps_gap),
        (-2.0 + eps_gap, -1.0 - eps_gap),
        (-1.0 + eps_gap, 0.0 - eps_gap),
        (0.0 + eps_gap, GAMMA_X_MAX),
    ]
    for idx, (a_i, b_i) in enumerate(intervals):
        xs_seg = np.linspace(a_i, b_i, 600)
        ys_seg = np.where(np.abs(special.gamma(xs_seg)) > 12.0, np.nan, special.gamma(xs_seg))
        label = r"$\Gamma(x)$（正半轴光滑延拓 $n!$，负半轴递推延拓）" if idx == 4 else None
        ax1.plot(xs_seg, ys_seg, color=PALETTE["blue"], linewidth=2.4, zorder=4, label=label)

    xs_pos = np.linspace(0.08, GAMMA_X_MAX, 500)
    ys_psi = np.where(special.digamma(xs_pos) < -8.0, np.nan, special.digamma(xs_pos))
    ax1.plot(xs_pos, ys_psi, color=PALETTE["purple"], linewidth=2.3, linestyle="--", zorder=5,
             label=r"Digamma 函数 $\psi(x) = (\ln\Gamma(x))' = \Gamma'(x)/\Gamma(x)$")

    for idx, pole in enumerate([0, -1, -2, -3]):
        ax1.axvline(pole, color=PALETTE["red"], linestyle=":", linewidth=1.35, alpha=0.85, zorder=2,
                    label=r"一阶极点 $x = 0, -1, -2, \dots$" if idx == 0 else None)
    ax1.axhline(0.0, color=PALETTE["dark"], linewidth=0.95, alpha=0.65, zorder=1)

    ax1.scatter([1.0, 2.0, 3.0, 4.0], [1.0, 1.0, 2.0, 6.0], color=PALETTE["orange"], s=72,
                edgecolor="white", linewidth=1.0, zorder=8, label=r"整数锚点 $\Gamma(n+1) = n!$（$n=0,1,2,3$）")
    for nx, ny, txt, (dx_t, dy_t) in [
        (1.0, 1.0, "$(1, 0!)$", (0.04, 0.44)), (2.0, 1.0, "$(2, 1!)$", (-0.12, 0.44)),
        (3.0, 2.0, "$(3, 2!)$", (-0.68, 0.22)), (4.0, 6.0, "$(4, 3!=6)$", (-0.90, 0.16)),
    ]:
        ax1.text(nx + dx_t, ny + dy_t, txt, fontsize=8.0, color=PALETTE["dark"], fontweight="bold", zorder=9)

    x0_min = optimize.brentq(special.digamma, 1.0, 2.0, xtol=1e-14)
    y0_min = float(special.gamma(x0_min))
    ax1.plot([x0_min, x0_min], [0.0, y0_min], color=PALETTE["green"], linestyle=":", linewidth=1.6, zorder=6)
    ax1.scatter([x0_min, x0_min], [y0_min, 0.0], color=PALETTE["green"], s=58, zorder=9)
    ax1.annotate(
        r"唯一正极小值 $x_0 \approx 1.462$：" + "\n" +
        r"$\psi(x_0) = 0 \Leftrightarrow \Gamma'(x_0) = 0$！" + "\n" +
        r"且 $\psi(1) = -\gamma \approx -0.577$",
        xy=(x0_min, 0.0), xytext=(1.55, -3.55),
        arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=1.5),
        fontsize=8.1, color=PALETTE["dark"], linespacing=1.35,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f4fbf4", edgecolor=PALETTE["green"], alpha=0.95)
    )
    ax1.annotate(
        r"负半轴靠 $\Gamma(x) = \frac{\Gamma(x+1)}{x}$ 延拓：" + "\n" + r"每越过一个负整数就翻一次号！",
        xy=(-1.5, float(special.gamma(-1.5))), xytext=(-3.65, 4.95),
        arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.4),
        fontsize=8.0, color=PALETTE["dark"], linespacing=1.35, zorder=10,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f2f7fd", edgecolor=PALETTE["blue"], alpha=0.97)
    )
    ax1.set_xlim(GAMMA_X_MIN, GAMMA_X_MAX)
    ax1.set_ylim(-5.5, 7.2)
    ax1.set_xlabel("实自变量 $x$")
    ax1.set_ylabel(r"函数值 $\Gamma(x),\; \psi(x)$")
    ax1.set_title(r"$\Gamma(x)$ 全实轴延拓与 $\psi(x)$：正轴对数凸、负轴极点交替", fontsize=10.8, fontweight="bold")
    ax1.legend(loc="lower left", fontsize=7.5, framealpha=0.95)

    x_tail = np.linspace(0.35, 3.45, 400)
    erfc_y = special.erfc(x_tail)
    mill_lb = (2.0 / math.sqrt(math.pi)) * (x_tail / (2.0 * x_tail ** 2 + 1.0)) * np.exp(-x_tail ** 2)
    mill_ub = np.exp(-x_tail ** 2) / (math.sqrt(math.pi) * x_tail)
    chern_ub = np.exp(-x_tail ** 2)

    ax2.semilogy(x_tail, chern_ub, color=PALETTE["orange"], linestyle="-.", linewidth=2.0, zorder=4,
                 label=r"Chernoff 简明上界 $e^{-x^2}$（对一切 $x \geq 0$ 成立）")
    ax2.semilogy(x_tail, mill_ub, color=PALETTE["red"], linestyle="--", linewidth=2.2, zorder=5,
                 label=r"Mill's Ratio 上界 $\frac{e^{-x^2}}{\sqrt{\pi}\,x}$")
    ax2.semilogy(x_tail, erfc_y, color=PALETTE["blue"], linewidth=2.7, zorder=6,
                 label=r"精确互补误差函数 $\mathrm{erfc}(x) = \frac{2}{\sqrt{\pi}}\int_x^\infty e^{-t^2}\,dt$")
    ax2.semilogy(x_tail, mill_lb, color=PALETTE["green"], linestyle=":", linewidth=2.5, zorder=7,
                 label=r"Mill's Ratio 下界 $\frac{2}{\sqrt{\pi}}\frac{x}{2x^2+1}e^{-x^2}$")
    ax2.fill_between(x_tail, mill_lb, mill_ub, color=PALETTE["blue"], alpha=0.14, zorder=2)

    ax2.annotate(
        r"上下界比值 $= 1 + \frac{1}{2x^2} \to 1$！" + "\n" + r"当 $x \geq 2$ 时，蓝线几乎被" + "\n" + r"红绿双界死死焊合！",
        xy=(2.45, float(special.erfc(2.45))), xytext=(2.22, 6.2e-3),
        arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.5),
        fontsize=8.2, color=PALETTE["dark"], linespacing=1.36, zorder=10,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f2f7fd", edgecolor=PALETTE["blue"], alpha=0.97)
    )
    ax2.set_xlim(0.30, 3.50)
    ax2.set_ylim(2e-7, 3.0)
    ax2.set_xlabel("正阈值 $x$")
    ax2.set_ylabel("尾部数值（对数坐标）")
    ax2.set_title(r"$\mathrm{erfc}(x)$ 的超指数衰减与 Mill's Ratio 双向严格夹逼", fontsize=10.8, fontweight="bold")
    ax2.legend(loc="upper right", fontsize=7.5, framealpha=0.96)

    ax_in = ax2.inset_axes([0.09, 0.09, 0.43, 0.37])
    x_erf, x_sh = np.linspace(-2.6, 2.6, 300), np.linspace(0.0, 1.0, 100)
    y_g = (2.0 / math.sqrt(math.pi)) * np.exp(-x_sh ** 2)
    ax_in.plot(x_erf, special.erf(x_erf), color=PALETTE["blue"], linewidth=2.1, zorder=4)
    ax_in.plot(x_sh, y_g, color=PALETTE["orange"], linewidth=1.2, linestyle="--", zorder=3)
    ax_in.fill_between(x_sh, 0.0, y_g, color=PALETTE["orange"], alpha=0.22, zorder=2)
    ax_in.axhline(1.0, color=PALETTE["gray"], linestyle="--", linewidth=1.0)
    ax_in.axhline(-1.0, color=PALETTE["gray"], linestyle="--", linewidth=1.0)
    ax_in.axhline(0.0, color=PALETTE["dark"], linewidth=0.7, alpha=0.6)
    ax_in.axvline(0.0, color=PALETTE["dark"], linewidth=0.7, alpha=0.6)
    ax_in.set_xlim(-2.6, 2.6)
    ax_in.set_ylim(-1.22, 1.25)
    ax_in.set_title(r"$\mathrm{erf}(x) = \frac{2}{\sqrt{\pi}}\int_0^x e^{-t^2}dt$ 全貌", fontsize=8.4, fontweight="bold", pad=3)
    ax_in.tick_params(labelsize=7.4)
    ax_in.grid(True, linestyle="--", alpha=0.5)

    fig.suptitle("第 09 章核心直觉（一）：Gamma / Digamma 延拓与误差函数高斯尾界", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch09_gamma_digamma_erf.png")
    plt.close(fig)


def plot_leibniz_and_dirac_delta() -> None:
    """绘制图 2：高斯窄峰序列逼近 Dirac δ(x) + 筛选性质与卷积恒等逼近验证。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.6, 6.0))

    x_d = np.linspace(-2.4, 2.4, 1200)
    colors_d = [PALETTE["teal"], PALETTE["blue"], PALETTE["orange"], PALETTE["red"]]
    for sig, col in zip(GAUSS_SIGMAS, colors_d):
        y_d = _gaussian_kernel(x_d, sig)
        peak = 1.0 / (math.sqrt(2.0 * math.pi) * sig)
        ax1.plot(x_d, y_d, color=col, linewidth=2.3, zorder=5,
                 label=rf"$\sigma = {sig:.2f}$：峰值 $\phi_\sigma(0) \approx {peak:.2f}$，面积 $\equiv 1$")
        ax1.fill_between(x_d, 0.0, y_d, color=col, alpha=0.10, zorder=2)

    ax1.annotate("", xy=(0.0, 5.55), xytext=(0.0, 4.98),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=2.5))
    ax1.annotate(
        r"随着 $\sigma \to 0^+$：" + "\n" +
        r"1. 峰高 $\frac{1}{\sqrt{2\pi}\sigma} \to +\infty$；" + "\n" +
        r"2. 任意 $x \neq 0$ 处 $\phi_\sigma(x) \to 0$；" + "\n" +
        r"3. 总积分 $\int_{-\infty}^\infty \phi_\sigma(x)\,dx \equiv 1$ 死守不变！",
        xy=(0.06, 4.70), xytext=(0.62, 3.35),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.6),
        fontsize=8.2, color=PALETTE["dark"], linespacing=1.38,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.95)
    )
    ax1.annotate(
        r"尾部质量 $\int_{|x|\geq r} \phi_\sigma = \mathrm{erfc}\!\left(\frac{r}{\sqrt{2}\sigma}\right) \to 0$" + "\n" +
        r"（直接对接 4.5 节高斯尾界！）",
        xy=(-0.95, float(_gaussian_kernel(-0.95, 0.80))), xytext=(-2.30, 1.85),
        arrowprops=dict(arrowstyle="->", color=PALETTE["teal"], lw=1.4),
        fontsize=8.0, color=PALETTE["dark"], linespacing=1.35,
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#f0fbfc", edgecolor=PALETTE["teal"], alpha=0.95)
    )
    ax1.set_xlim(-2.4, 2.4)
    ax1.set_ylim(0.0, 5.75)
    ax1.set_xlabel("自变量 $x$")
    ax1.set_ylabel(r"高斯逼近核 $\phi_\sigma(x)$")
    ax1.set_title(r"Dirac $\delta(x)$ 的高斯恒等逼近序列：底宽缩针尖，面积恒为 $1$", fontsize=10.8, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=7.6, framealpha=0.95)

    x_c = np.linspace(-2.4, 2.4, 420)
    ax2.plot(x_c, _target_signal(x_c), color=PALETTE["dark"], linewidth=2.8, zorder=6,
             label=r"目标连续函数 $f(x)$（极限 $\sigma \to 0^+$）")

    colors_c, styles_c = [PALETTE["orange"], PALETTE["purple"], PALETTE["green"]], ["-.", "--", "-"]
    z_quad = np.linspace(-6.5, 6.5, 360)
    w_quad = np.exp(-0.5 * z_quad ** 2) / math.sqrt(2.0 * math.pi)
    dz = z_quad[1] - z_quad[0]
    probe_vals = []
    for sig, col, ls in zip(CONV_SIGMAS, colors_c, styles_c):
        f_conv = np.sum(_target_signal(x_c[:, None] + sig * z_quad[None, :]) * w_quad[None, :], axis=1) * dz
        val_x0 = float(np.sum(_target_signal(PROBE_X0 + sig * z_quad) * w_quad) * dz)
        probe_vals.append((sig, val_x0))
        ax2.plot(x_c, f_conv, color=col, linestyle=ls, linewidth=2.2, zorder=5,
                 label=rf"筛选卷积 $\int \phi_\sigma(u-x)f(u)\,du$（$\sigma = {sig:.2f}$）")

    exact_x0 = float(_target_signal(PROBE_X0))
    ax2.axvline(PROBE_X0, color=PALETTE["blue"], linestyle=":", linewidth=1.6, zorder=4)
    ax2.scatter([PROBE_X0], [exact_x0], color=PALETTE["red"], s=85, edgecolor="white", linewidth=1.0, zorder=9)
    ax2.fill_between(x_c, 0.0, 0.16 * _gaussian_kernel(x_c - PROBE_X0, 0.12), color=PALETTE["blue"], alpha=0.22, zorder=3)
    ax2.text(PROBE_X0, 0.12, r"探针 $\phi_\sigma(u - x_0)$", ha="center", va="bottom",
             fontsize=7.9, color=PALETTE["blue"], fontweight="bold")

    summary_lines = [rf"探针点 $x_0 = {PROBE_X0:.2f}$ 筛选收敛实测："] + [
        rf"$\sigma = {sig:.2f}$：筛选值 $= {pv:.4f}$" for sig, pv in probe_vals
    ] + [rf"精确值 $f(x_0) = {exact_x0:.4f}$！"]
    ax2.annotate(
        "\n".join(summary_lines), xy=(PROBE_X0, exact_x0), xytext=(-2.26, 2.28),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.6),
        fontsize=8.1, color=PALETTE["dark"], linespacing=1.38,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#fff8ee", edgecolor=PALETTE["orange"], alpha=0.96)
    )
    ax2.set_xlim(-2.4, 2.4)
    ax2.set_ylim(0.0, 3.25)
    ax2.set_xlabel("观察位置 $x$")
    ax2.set_ylabel("函数值 / 筛选加权均值")
    ax2.set_title(r"恒等逼近筛选定理：$\lim_{\sigma \to 0^+} \int \phi_\sigma(u-x)f(u)\,du = f(x)$", fontsize=10.8, fontweight="bold")
    ax2.legend(loc="upper right", fontsize=7.5, framealpha=0.96)

    fig.suptitle(r"第 09 章核心直觉（二）：Dirac $\delta(x)$ 的高斯逼近序列与筛选定理", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch09_leibniz_and_dirac_delta.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_gamma_digamma_erf()
    plot_leibniz_and_dirac_delta()
```

---

## 7. 本章小结与分级刻意练习（第 2 卷圆满收官！）

### 核心脉络与 4 条记忆锚点
1. **Leibniz 积分号下求导法则的本质与安全阀**：有限变上下限求导分解为“右墙推进 $-$ 左墙缩进 $+$ 内部抬升”三项；无穷区间或含瑕点求导必须有**可积控制函数 $|f_x(x, t)| \le g(t)$**（或一致收敛）护航，否则会出现 $F'(0) = 1 \neq 0 = \int f_x(0, t)\,dt$ 的逃逸鼓包翻车！借助这套武器，我们纯一维无循环证完**高斯积分 $\sqrt{\pi}$** 与 **Dirichlet 积分 $\frac{\pi}{2}$**。
2. **Gamma 函数的唯一性与特殊函数铁三角**：**Bohr-Mollerup 定理**一锤定音——$\Gamma(x)$ 是满足 $f(1)=1$、$f(x+1)=xf(x)$ 且**对数凸**的唯一阶乘延拓；借此 4 行纯一维严证 **Beta-Gamma 桥梁 $B(\alpha,\beta)=\frac{\Gamma(\alpha)\Gamma(\beta)}{\Gamma(\alpha+\beta)}$** 与 **Legendre 倍元公式**；而对数导数 **Digamma $\psi(x)$** 用三弦斜率夹逼出 $\psi(1)=-\gamma$ 与 $\psi(n+1) = H_n - \gamma$，把离散调和数与连续微积分焊成一体。
3. **误差函数 $\mathrm{erf}(x)$ 与高斯尾界**：$\mathrm{erf}(x)$ 为无初等原函数的高斯积分赋予标准记号；一次分部积分直接锁定 **Mill's Ratio 双向严格夹逼** $\frac{2}{\sqrt{\pi}}\frac{x}{2x^2+1}e^{-x^2} < \mathrm{erfc}(x) < \frac{e^{-x^2}}{\sqrt{\pi}x}$，配合全非负轴 **Chernoff 上界 $e^{-x^2}$** 成为高维概率论集中不等式的常驻基石。
4. **Dirac $\delta(x)$ 的双重严密身份**：它不是普通点态函数，而是在测试函数空间 $C_c^\infty(\mathbb{R})$ 上的点评估线性泛函 $\langle \delta, \varphi \rangle = \varphi(0)$，同时也是高斯/Cauchy/盒核等**恒等逼近序列**在积分作用下的严格极限；其运算一切以测试函数配对为准（$\delta(ax) = \frac{1}{|a|}\delta(x)$、$H'(x) = \delta(x)$，且严禁随意做 $\delta^2$ 乘法！）。

> 🎉 **里程碑祝贺**：至此，**第 2 卷《一元微积分与实分析基础》（Ch 05 – Ch 09）全部圆满完结！** 你已从高中直觉出发，亲手搭起 $\varepsilon$-$N$/$\varepsilon$-$\delta$、实数完备性、Lipschitz/Hölder 连续、中值定理、泰勒余项、Darboux 积分、FTC、反常积分、Leibniz 含参求导、特殊函数族与广义函数 $\delta(x)$ 的完整实分析大厦。下一卷（**第 3 卷 · Ch 10 起**），我们将迈入宏伟的**线性代数与矩阵论完整体系**！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题
1. **四大高频陷阱体检**（判断正误，假命题必须给出具体反例或指出缺失条件！）：
   - （a）若 $f : (0, +\infty) \to (0, +\infty)$ 满足 $f(1) = 1$、$f(x+1) = xf(x)$ 且无穷次可微 $f \in C^\infty(0, \infty)$，则必有 $f(x) \equiv \Gamma(x)$；
   - （b）对任意非零常数 $a \neq 0$，恒有 $\delta(ax) = \dfrac{1}{a}\delta(x)$；
   - （c）对任意正整数 $n$，利用 $\Gamma$ 与 $\psi$ 的定义立知 $\Gamma'(n + 1) = n!\,(H_n - \gamma)$；
   - （d）因为对一切 $t \in [0, 1]$ 都有 $\lim_{n\to\infty} n^2 t e^{-nt} = 0$，所以必有 $\lim_{n\to\infty} \int_0^1 n^2 t e^{-nt}\,dt = \int_0^1 0\,dt = 0$！
2. **检查非负性公理的必要性**：在定义 9.7（Dirac 恒等逼近序列）中，如果撤掉公理 1“$\phi_\varepsilon(x) \ge 0$”，仅要求 $\int \phi_\varepsilon = 1$ 与尾质量归零，还必须补加什么条件才能保证筛选定理 9.10 仍对所有有界连续函数 $f$ 成立？（*提示：回看定理 9.10 证明第 1 步和第 3 步中究竟在哪里用到了 $\phi_\varepsilon \ge 0$！*）

#### 🟡 计算与手推证明题
3. **Leibniz 含参求导计算“高斯余弦傅里叶变换”**：
   对于任意 $b \in \mathbb{R}$，定义 $F(b) := \displaystyle \int_{-\infty}^{+\infty} e^{-x^2}\cos(bx)\,dx$。
   - 严格验证可对 $b$ 在积分号下求导，再利用分部积分推出一阶微分方程 $F'(b) = -\dfrac{b}{2} F(b)$；
   - 结合初值 $F(0) = \sqrt{\pi}$ 求出 $F(b)$ 的精确闭式！（*你会提前惊叹地发现：**高斯函数的傅里叶变换依然是高斯函数**——这是第 27 章傅里叶分析最核心的魔术！*）
4. **用 Beta-Gamma 与 Digamma 秒杀两个含对数/幂次的难题**：
   - （a）对正实数 $p > 0$，计算 $\displaystyle \int_{0}^{1} \bigl(-\ln t\bigr)^p\,dt$（*提示：换元 $u = -\ln t$！*）；
   - （b）证明在半整数点 $\frac{1}{2}$ 处，Digamma 函数精确等于：$\psi\!\left(\dfrac{1}{2}\right) = -\gamma - 2\ln 2$！（*提示：对刚证完的 **Legendre 倍元公式** $\Gamma(z)\Gamma(z + \frac{1}{2}) = 2^{1 - 2z}\sqrt{\pi}\,\Gamma(2z)$ 两端先取对数再求导，然后代入 $z = \frac{1}{2}$！*）
5. **Dirac $\delta$ 综合运算**：计算形式积分 $\displaystyle \int_{0}^{4} (2x + 1)\,\delta'(x - 2)\,dx$ 与 $\displaystyle \int_{0}^{2\pi} e^x\,\delta(\sin x - \tfrac{1}{2})\,dx$。

#### 🔵 Python 探索与验证题
6. 打开 [`scripts/ch09_special_functions_leibniz_dirac.py`](../scripts/ch09_special_functions_leibniz_dirac.py)：
   - 仿照高斯核函数 `_gaussian_kernel`，在脚本中新增 **Cauchy 核** $L_\varepsilon(x) = \frac{1}{\pi}\frac{\varepsilon}{x^2 + \varepsilon^2}$，作用在**有界光滑函数** $g(x) = 1.45 + 0.75\sin(2.1x) + 0.35\cos(3.8x)$（*思考：为什么此时必须去掉 `_target_signal` 里的无界二次项 $-0.10x^2$？对照定理 9.10 的有界性前提与 Cauchy 核的 $O(1/x^2)$ 尾巴！*）上，比较它在 `PROBE_X0 = 0.70` 处随 $\varepsilon \in \{0.4, 0.1, 0.02, 0.005\}$ 的筛选误差——你会直观看见 Cauchy 核因厚尾缺乏有限二阶矩，收敛速度明显慢于高斯核的 $O(\sigma^2)$；
   - 数值核验练习 3 的高斯余弦变换 $F(b) = \sqrt{\pi}\,e^{-b^2/4}$ 以及练习 4（b）的 $\psi(1/2) = -\gamma - 2\ln 2$！

---

<details>
<summary><strong>点击查看全部练习的分步参考解答（请先独立思考后再展开）</strong></summary>

#### 练习 1 解答
- **（a）假！** 缺失了最关键的**对数凸性**！反例就是正文构造的 $f(x) := e^{\sin(2\pi x)}\Gamma(x) \in C^\infty(0, \infty)$，它满足 $f(1)=1$ 与 $f(x+1)=xf(x)$，但绝不等于 $\Gamma(x)$！
- **（b）假！** 漏掉了绝对值！正确公式是 $\delta(ax) = \dfrac{1}{|a|}\delta(x)$。反例：取 $a = -1$，$\int \delta(-x)\varphi(x)\,dx = \varphi(0) = +\langle \delta, \varphi \rangle$，绝不是 $-\langle \delta, \varphi \rangle$！
- **（c）真！** 因为 $\psi(x) = \frac{\Gamma'(x)}{\Gamma(x)} \implies \Gamma'(x) = \Gamma(x)\psi(x)$。代入 $x = n + 1$，并结合 $\Gamma(n+1) = n!$ 与 $\psi(n+1) = H_n - \gamma$，立得 $\Gamma'(n+1) = n!(H_n - \gamma)$！
- **（d）假！** 实际计算（换元 $u = nt,\; dt = du/n$）：
  $$\int_{0}^{1} n^2 t e^{-nt}\,dt = \int_{0}^{n} u e^{-u}\,du \xrightarrow{n \to \infty} \int_{0}^{+\infty} u e^{-u}\,du = \Gamma(2) = \mathbf{1 \neq 0}!!$$
  原因与 4.1 节反例镜像同源：函数峰值 $n/e$ 位于 $t = 1/n$ 处随 $n \to \infty$ 缩向原点形成尖峰，**没有任何可积控制函数 $g(t)$ 能统领全部 $n$**（上包络 $\sup_n n^2 t e^{-nt} \sim \frac{1}{e t}$ 在 $(0, 1]$ 上不可积！）！

#### 练习 2 解答
回看定理 9.10 证明第 1 步和第 3 步：近场估计需要 $\int_{|x-x_0| < r} |\phi_\varepsilon(x - x_0)|\,dx$ 保持有界！如果撤掉非负性 $\phi_\varepsilon \ge 0$，只需补加**$L^1$ 范数一致有界条件**：存在常数 $C > 0$ 使 $\forall \varepsilon > 0,\; \int_{-\infty}^{+\infty} |\phi_\varepsilon(x)|\,dx \le C$，并将公理 3 改为 $\lim_{\varepsilon \to 0^+}\int_{|x| \ge r} |\phi_\varepsilon(x)|\,dx = 0$，则近场贡献 $\le C\cdot \frac{\eta}{2}$，远场贡献 $\le 2M \int_{|u|\ge r}|\phi_\varepsilon(u)|\,du \to 0$，筛选定理照常严格成立！（*例如在傅里叶分析中极其著名的振荡核 $\frac{\sin(x/\varepsilon)}{\pi x}$ 虽然不满足 $L^1$ 有界，但在更高正则性条件下仍能作为 Dirichlet 核工作，详见第 27 章！*）

#### 练习 3 解答
1. **验控制条件**：对参数 $b$ 求偏导得 $\frac{\partial}{\partial b}\bigl(e^{-x^2}\cos(bx)\bigr) = -x e^{-x^2}\sin(bx)$，其绝对值满足 $|x e^{-x^2}\sin(bx)| \le |x| e^{-x^2} =: g(x)$（完全不依赖 $b$！），且 $\int_{-\infty}^{+\infty} |x|e^{-x^2}\,dx = 2\int_0^\infty x e^{-x^2}\,dx = \Bigl[-e^{-x^2}\Bigr]_0^\infty = 1 < +\infty$！由定理 9.3（2）可合法积分号下求导！
2. **求导并分部积分**：
   $$F'(b) = -\int_{-\infty}^{+\infty} x e^{-x^2}\sin(bx)\,dx = \int_{-\infty}^{+\infty} \sin(bx)\,d\!\left(\frac{1}{2}e^{-x^2}\right)$$
   分部积分（无穷远边界项 $\frac{1}{2}e^{-x^2}\sin(bx) \to 0$）：
   $$F'(b) = 0 - \frac{1}{2}\int_{-\infty}^{+\infty} e^{-x^2}\cdot b\cos(bx)\,dx = -\frac{b}{2}\,F(b)$$
3. **求解微分方程**：构造辅助函数 $H(b) := e^{b^2/4} F(b)$（积分因子法！）。求导得：
   $$H'(b) = e^{b^2/4}\left(\frac{b}{2}F(b) + F'(b)\right) = e^{b^2/4}\left(\frac{b}{2}F(b) - \frac{b}{2}F(b)\right) \equiv 0$$
   由 Lagrange 中值定理，$H(b) \equiv H(0) = e^0 F(0) = \int_{-\infty}^{+\infty} e^{-x^2}\,dx = \sqrt{\pi}$！因此：
   $$\int_{-\infty}^{+\infty} e^{-x^2}\cos(bx)\,dx = \sqrt{\pi}\,e^{-b^2/4} \qquad \blacksquare$$

#### 练习 4 解答
- **（a）**：令 $u = -\ln t \iff t = e^{-u}$（$t \in (0, 1) \iff u \in (0, +\infty)$，且 $dt = -e^{-u}\,du$）：
  $$\int_{0}^{1} (-\ln t)^p\,dt = \int_{+\infty}^{0} u^p (-e^{-u}\,du) = \int_{0}^{+\infty} u^p e^{-u}\,du = \Gamma(p + 1)$$
- **（b）**：对 Legendre 倍元公式 $\Gamma(z)\Gamma(z + \frac{1}{2}) = 2^{1 - 2z}\sqrt{\pi}\,\Gamma(2z)$ 两端取自然对数：
  $$\ln\Gamma(z) + \ln\Gamma\!\left(z + \frac{1}{2}\right) = (1 - 2z)\ln 2 + \frac{1}{2}\ln\pi + \ln\Gamma(2z)$$
  两端关于 $z$ 求导（注意链式法则 $\frac{d}{dz}\ln\Gamma(2z) = 2\psi(2z)$！）：
  $$\psi(z) + \psi\!\left(z + \frac{1}{2}\right) = -2\ln 2 + 2\psi(2z)$$
  代入 $z = \frac{1}{2}$：
  $$\psi\!\left(\frac{1}{2}\right) + \psi(1) = -2\ln 2 + 2\psi(1) \implies \psi\!\left(\frac{1}{2}\right) = \psi(1) - 2\ln 2 = -\gamma - 2\ln 2 \qquad \blacksquare$$

#### 练习 5 解答
1. 因 $x_0 = 2 \in (0, 4)$，由一阶广义导数公式 $\langle \delta'_{x_0}, \varphi \rangle = -\varphi'(x_0)$：
   $$\int_{0}^{4} (2x + 1)\,\delta'(x - 2)\,dx = -\left.\frac{d}{dx}(2x + 1)\right|_{x = 2} = -2$$
2. 令 $g(x) := \sin x - \frac{1}{2}$。在区间 $[0, 2\pi]$ 内，$g(x) = 0$ 恰有两个简单零点 $x_1 = \frac{\pi}{6}$ 与 $x_2 = \frac{5\pi}{6}$！
   分别计算导数模长：
   $$\left|g'\!\left(\frac{\pi}{6}\right)\right| = \left|\cos\frac{\pi}{6}\right| = \frac{\sqrt{3}}{2}, \qquad \left|g'\!\left(\frac{5\pi}{6}\right)\right| = \left|\cos\frac{5\pi}{6}\right| = \left|-\frac{\sqrt{3}}{2}\right| = \frac{\sqrt{3}}{2}$$
   由复合零点展开公式：
   $$\int_{0}^{2\pi} e^x\,\delta\!\left(\sin x - \frac{1}{2}\right) dx = \frac{e^{\pi/6}}{\sqrt{3}/2} + \frac{e^{5\pi/6}}{\sqrt{3}/2} = \frac{2}{\sqrt{3}}\left(e^{\pi/6} + e^{5\pi/6}\right) \qquad \blacksquare$$

#### 练习 6 解答
1. **为什么要去掉 $-0.10x^2$？** 高斯核 $e^{-x^2/(2\sigma^2)}$ 超指数衰减，即使乘上无界多项式 $x^2$ 仍全局可积；但 Cauchy 核仅以 $O(1/x^2)$ 代数衰减，乘上 $x^2$ 后被积函数在无穷远趋于非零常数导致反常积分直接发散——这恰恰印证了定理 9.10 **“$f$ 全局有界”** 这一条件对一般厚尾逼近核绝非多余！
2. 实测可见：对有界函数 $g(x)$，由于 Cauchy 核缺乏有限二阶矩（$\int_{-\infty}^\infty x^2 L_\varepsilon(x)\,dx = +\infty$），其筛选误差只随 $\varepsilon$ 线性级缓慢下降（对单个余弦 $\cos(\omega x)$ 甚至有解析解 $\int L_\varepsilon(u-x)\cos(\omega u)\,du = e^{-\omega\varepsilon}\cos(\omega x) = (1 - \omega\varepsilon + \cdots)\cos(\omega x)$，误差精确为 $O(\varepsilon)$！），在 $\varepsilon = 0.01$ 时误差仍比高斯核 $\sigma = 0.01$ 的 $O(\sigma^2)$ 误差大出一个数量级以上！此外 `scipy.special.digamma(0.5)` $= -1.9635100260$，与 $-\gamma - 2\ln 2 \approx -0.5772156649 - 1.3862943611 = -1.9635100260$ 精准吻合至小数点后 15 位！

</details>
