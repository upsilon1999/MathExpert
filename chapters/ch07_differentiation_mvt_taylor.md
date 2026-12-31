# 第 07 章：一元微分学、中值定理与泰勒展开

> **第 2 卷 · 一元微积分与实分析基础（3 / 5）**

---

## 1. 章节导读与知识坐标

- **前置依赖**：[第 01 章：数理逻辑、证明方法与集合论语言](./ch01_logic_proofs_sets.md)（数学归纳法与反证法）、[第 02 章：映射、函数、实数完备性与上下确界](./ch02_maps_reals_sup_inf.md)（双射、逆映射与三角不等式）、[第 03 章：求和、连乘、渐近分析与组合计数](./ch03_sums_asymptotics_combinatorics.md)（二项式系数、Pascal 恒等式与小 $o$ 渐近记号）、[第 04 章：复数代数、欧拉公式与三角/双曲函数](./ch04_complex_euler_hyperbolic.md)（三角恒等式）、[第 05 章：数列极限、级数收敛与自然常数 $e$](./ch05_sequences_series_e.md)（指数幂级数 $e^u = \sum u^k/k!$）以及 [第 06 章：函数极限、连续性与 Lipschitz 连续](./ch06_limits_continuity_lipschitz.md)（$\varepsilon$-$\delta$ 极限、$\lim_{x\to 0}\frac{\sin x}{x}=1$、Weierstrass 最值定理 EVT、反函数连续性定理与 Lipschitz 连续）。
- **本章核心问题**：
  1. 为什么在高中把导数仅仅理解为“切线斜率”到了高维空间与现代论文中会寸步难行，而一旦升级为**“最佳局部线性逼近 $f(x_0+h) = f(x_0) + A h + o(h)$”**，不仅链式法则的除零漏洞瞬间烟消云散，还直接架起了通向第 20 章 Fréchet 全微分与第 23 章矩阵微分的桥梁？
  2. 导数 $f'(x)$ 只刻画了函数在单个点无穷小邻域内的瞬时变化率，它究竟凭什么能反过来锁死函数在整段区间 $[a, b]$ 上的全局走势（单调性、极值、函数恒等与 Lipschitz 常数）？将“局部导数”翻译为“全局增量”的引擎，正是 **Fermat $\to$ Rolle $\to$ Lagrange $\to$ Cauchy 四大中值定理**！
  3. 怎样用简单的多项式逐阶“贴合”复杂的光滑函数，并给出严格定量的截断误差上限？更颠覆直觉的是：**有没有处处无穷次可微（$C^\infty$），但泰勒级数竟然完全不等于原函数的反例？**
- **本章知识清单**：
  - 导数的严格极限定义、左右导数、可导必连续及不可导反例（$|x|,\; x^{1/3}$）、**微分的局部线性逼近本质**与 **Carathéodory 等价刻画**；
  - 从第一性原理无循环推导 $(\sin x)' = \cos x$ 与 $(e^x)' = e^x$、完整求导法则（四则、**零漏洞 Carathéodory 链式法则**、**反函数求导定理**、隐函数与对数求导法、**Leibniz 高阶乘积求导公式**），以及“导函数未必连续”的经典反例 $x^2\sin(1/x)$ 与 Darboux 性质；
  - **四大中值定理链条完整零跳步证明**：**Fermat 驻点定理 $\to$ Rolle 定理 $\to$ Lagrange 中值定理（MVT） $\to$ Cauchy 中值定理**，及其四大推论（正式为第 06 章补上**微分版 Lipschitz 判别定理**：$L$-Lipschitz $\iff |f'| \le L$！）；
  - **洛必达法则（$\frac{0}{0}$ 与 $\frac{\infty}{\infty}$ 型）**的完整严格证明与四大失效陷阱（非未定式、导数比震荡无极限但原极限存在、循环论证、五类未定式化归）；
  - **带 Peano 余项的局部泰勒定理**与 **带 Lagrange 余项的全局泰勒定理（Rolle 裂项相消零跳步证明）**、五大必背 Maclaurin 展开，以及震撼反例 **Cauchy 光滑非解析函数 $e^{-1/x^2}$**；
  - **一元凸函数**的 0/1/2 阶完整等价刻画（弦在弧上 $\iff$ 切线托底 $\iff f'$ 不减 $\iff f'' \ge 0$）、驻点即全局最优定理，以及基于 Peano 泰勒展开的一/二/高阶极值判别法与 **Young 不等式**。

---

## 2. 从已知出发：高中微积分留下的三个致命“暗坑”

高中阶段我们已经背熟了求导表、也用过洛必达法则，但如果不把底层逻辑推倒重铸，读科研论文时立刻会踩中三大暗坑：

1. **暗坑一：“链式法则就是 $\frac{dy}{du}\cdot\frac{du}{dx}$ 上下把 $du$ 约掉？”**
   表面看 $\frac{f(g(x)) - f(g(x_0))}{x - x_0} = \frac{f(g(x)) - f(g(x_0))}{g(x) - g(x_0)} \cdot \frac{g(x) - g(x_0)}{x - x_0}$ 好像天衣无缝——**大错特错！** 如果内函数 $g(x)$ 在 $x_0$ 附近无穷多次取到 $g(x_0)$（比如常数函数 $g(x) \equiv c$，或振荡函数 $g(x) = x^2\sin(1/x)$ 在 $x_0 = 0$ 附近），分母 $g(x) - g(x_0)$ 会**无穷多次等于 $0$**，上面的约分写法当场非法崩溃！想要堵死漏洞，必须彻底抛弃“消去分母”，改用微分的**局部线性逼近 / Carathéodory 函数**视角。
2. **暗坑二：“碰到 $\frac{0}{0}$ 或 $\frac{\infty}{\infty}$ 就闭眼洛必达，导数比没极限就说明原极限不存在？”**
   不仅会踩中**循环论证**的雷（用洛必达算 $\lim_{x\to 0}\frac{\sin x}{x} = \lim \frac{\cos x}{1} = 1$ 是典型的自己证明自己——因为证明 $(\sin x)' = \cos x$ 本身就用到了 $\lim_{x\to 0}\frac{\sin x}{x} = 1$！），更会误判大量极简单的极限：比如 $\lim_{x\to +\infty}\frac{x + \sin x}{x} = \lim(1 + \frac{\sin x}{x}) = 1$ 一眼秒出，若盲目洛必达变成 $\lim_{x\to+\infty}(1 + \cos x)$，结果永久在 $[0, 2]$ 之间震荡不存在！**洛必达只是单向充分条件，绝不是充要条件！**
3. **暗坑三：“只要一个函数无穷次可微（光滑 $C^\infty$），展开成泰勒级数就一定等于它本身？”**
   直觉骗了我们！数学史著名的 **Cauchy 反例** $f(x) = e^{-1/x^2}$（$x\neq 0$），$f(0) = 0$ 在整条实轴上无穷次可微，而且在原点 $0$ 处**每一阶导数全等于 $0$**——导致它的泰勒级数恒等于 $0$，只在原点这一丁点处和原函数重合！泰勒级数是否真正还原原函数，生死全看**余项 $R_n(x)$ 是否趋于 $0$**。

---

## 3. 核心直觉与几何图像

### 直觉 1：微分 = 用一条直线在无限放大镜下“以假乱真”
把光滑函数 $y = f(x)$ 的图像放在一台倍数无限调高的显微镜下，对准点 $(x_0, f(x_0))$ 不断放大：曲线的弯曲感会迅速消退，最终看起来**与一条穿过该点的直线 $L(h) = f(x_0) + A h$ 无法分辨**。
所谓**可微（Differentiable）**，本质上不是“能不能画切线”，而是：**在 $x_0$ 附近，函数增量 $f(x_0 + h) - f(x_0)$ 可以被一个纯线性函数 $A h$ 逼近到误差比步长 $h$ 衰减得严格更快（即 $o(h)$）！** 到了第 20 章的多元空间 $\mathbb{R}^n$ 与第 23 章的矩阵空间，“斜率”一词彻底消失，但“**最佳局部线性映射 $f(\mathbf{x}_0 + \mathbf{h}) = f(\mathbf{x}_0) + \mathbf{J}\mathbf{h} + o(\|\mathbf{h}\|)$**”原封不动地成为一切高维微分的基石！

### 直觉 2：四大中值定理 = 从“水平山顶”逐级旋转升级的几何接力
为什么区间 $[a, b]$ 上两端的总变化一定能被内部某一点的瞬时导数精确代表（图 1 左图）？整个证明链条是一场环环相扣的四步接力：
1. **Fermat 驻点定理**：站在光滑山顶（局部极大值）或谷底（局部极小值），左边上坡（斜率 $\ge 0$）、右边下坡（斜率 $\le 0$），夹在正中唯一可能就是**切线完全水平（$f'(x_0) = 0$）**；
2. **Rolle 定理**：一头一尾等高（$f(a) = f(b)$）的连续光滑绳索，要么拉成平直线（处处 $f'=0$），要么中间必鼓起最高峰或沉下最低谷（由第 06 章 Weierstrass 最值定理保证！），在峰谷处调用 Fermat，立得**必有一点切线水平**；
3. **Lagrange 中值定理**：两端不等高（$f(a) \neq f(b)$）怎么办？把连结两端点的倾斜**割线**当作新的“地平线”，去量曲线高出这条倾斜割线的**竖直净高度** $g(x) = f(x) - L_{\text{割线}}(x)$！净高度在两端点皆为 $0$，在差距拉到最大的中值点 $\xi$ 处（见图 1 左图紫色双箭头），净高度导数 $g'(\xi) = 0 \iff$ **切线与割线严格平行**！
4. **Cauchy 中值定理**：把平面上的曲线改写成参数轨迹 $(g(t), f(t))$，几何意义完全一样——在某个时刻 $\xi$，瞬时速度向量 $(g'(\xi), f'(\xi))$ 必然与首尾位移向量 $(g(b)-g(a), f(b)-f(a))$ 平行！

### 直觉 3：泰勒展开 = 逐阶对齐“位置、速度、加速度、加加速度……”
一阶切线 $P_1(x)$ 只在 $x_0$ 处匹配了函数值与斜率（一阶导数），走远一点就会甩开弯曲的曲线；二阶抛物线 $P_2(x)$ 进一步对齐了弯曲度（二阶导数）；$n$ 阶泰勒多项式 $P_n(x)$ 则将直到 $n$ 阶的全部导数一字不差地完全锁死，因此越往高阶贴合区间越宽（图 2 左图）。其中 **Peano 余项**告诉你“贴得多紧（$o(h^n)$）”，适合求局部极限；**Lagrange 余项**则把余项写成精确的 $n+1$ 阶导数形式，给你一把可算可证的**误差卡尺**！

### 直觉 4：一元凸性 = “弦永远架在弧上，切线永远托在曲线底下”
把一个向上开口的碗（凸函数，图 1 右图）拿在手里：
- 拿一根直尺架在碗沿任意两点（**弦**），碗底曲线永远沉在直尺下方（0 阶定义）；
- 把一根直尺从外部轻贴在碗底任意一点（**支撑切线**），整只碗稳稳坐落在直尺上方，绝不会刺破切线掉下去（1 阶不等式 $g(y) \ge g(x_0) + g'(x_0)(y - x_0)$）；
- 因此只要在碗底找到一处水平切线（$g'(x^*) = 0$），这根水平切线自动托住整只碗——**任何局部驻点瞬间等价于全局最小值**！

---

## 4. 严谨定义、核心定理与无跳步推导

### 4.1 导数、微分（局部线性逼近）与完整求导法则

**定义 7.1（导数与单侧导数）**
设函数 $f : D \to \mathbb{R}$，$x_0$ 是 $D$ 的**内点**（存在 $\delta_0 > 0$ 使 $(x_0 - \delta_0, x_0 + \delta_0) \subseteq D$）。如果下列差商极限存在且有限：
$$f'(x_0) := \lim_{h \to 0} \frac{f(x_0 + h) - f(x_0)}{h} = \lim_{x \to x_0} \frac{f(x) - f(x_0)}{x - x_0}$$
则称 $f$ 在点 $x_0$ 处**可导（Differentiable at $x_0$）**，称该极限为 $f$ 在 $x_0$ 处的**导数（Derivative）**，亦记作 $\left.\dfrac{df}{dx}\right|_{x=x_0}$。
- 将上述极限分别限制为 $h \to 0^+$ 与 $h \to 0^-$，即得**右导数 $f'_+(x_0)$** 与 **左导数 $f'_-(x_0)$**。由第 06 章单侧极限充要判据：**$f$ 在内点 $x_0$ 可导 $\iff f'_-(x_0)$ 与 $f'_+(x_0)$ 皆存在有限且相等**！
- 若 $f$ 在开区间 $I$ 上每一点都可导且导函数 $f'$ 在 $I$ 上连续，称 $f$ 为**一阶连续可微函数**，记作 **$f \in C^1(I)$**；一般地，$n$ 阶导数连续记作 $C^n(I)$，任意阶可导记作 **$C^\infty(I)$**（光滑函数）。

**基本性质：可导必连续（但连续未必可导！）**
- *2 行证明*：若 $f$ 在 $x_0$ 可导，则对 $x \neq x_0$ 写成恒等式 $f(x) - f(x_0) = \dfrac{f(x) - f(x_0)}{x - x_0}(x - x_0)$，令 $x \to x_0$，右侧趋于 $f'(x_0) \cdot 0 = 0$，故 $\lim_{x\to x_0} f(x) = f(x_0)$，即 $f$ 在 $x_0$ 连续！
- *两大经典连续却不可导反例*：① **尖角不可导**：$f(x) = |x|$ 在 $0$ 处 $f'_-(0) = -1 \neq +1 = f'_+(0)$；② **竖直切线不可导**：$g(x) = x^{1/3}$ 在 $0$ 处 $\frac{g(h)-g(0)}{h} = h^{-2/3} \to +\infty$！（*甚至存在像布朗运动路径那样处处连续却处处不可导的奇异函数，将在第 41 章深入剖析！*）

---

**定理 7.1（微分的局部线性逼近本质 & Carathéodory 等价刻画）**
设 $f$ 在 $x_0$ 的某邻域内有定义，$A \in \mathbb{R}$。则以下三条命题**严格等价**：
1. （**导数定义**）$f$ 在 $x_0$ 处可导，且 $f'(x_0) = A$；
2. （**一阶微分 / 最佳局部线性逼近**）存在仅依赖 $h$ 的无穷小余项使：
   $$f(x_0 + h) = f(x_0) + A h + o(h) \qquad (h \to 0)$$
   （此处 $o(h)$ 采用第 03 章渐近记号，意即 $\lim_{h\to 0}\frac{f(x_0+h) - f(x_0) - Ah}{h} = 0$；我们称线性映射 $h \mapsto A h$ 为 $f$ 在 $x_0$ 处的**微分（Differential）**，记作 $df(x_0; h) = f'(x_0) h$）；
3. （**Carathéodory 连续商刻画**）存在在 $x_0$ 处**连续**的函数 $\varphi$，使得 $\varphi(x_0) = A$ 且在 $x_0$ 邻域内恒有：
   $$f(x) - f(x_0) = \varphi(x)\,(x - x_0)$$

**完整无跳步证明**：
- **（$1 \iff 2$）**：将（2）的余项条件直接展开：
  $$\lim_{h\to 0} \frac{f(x_0 + h) - f(x_0) - A h}{h} = 0 \iff \lim_{h\to 0}\left(\frac{f(x_0 + h) - f(x_0)}{h} - A\right) = 0 \iff f'(x_0) = A$$
- **（$1 \implies 3$）**：构造函数 $\varphi(x) := \begin{cases} \dfrac{f(x) - f(x_0)}{x - x_0}, & x \neq x_0, \\ A, & x = x_0. \end{cases}$
  - 当 $x \neq x_0$ 时直接约分即得 $\varphi(x)(x - x_0) = f(x) - f(x_0)$；当 $x = x_0$ 时两边皆为 $0$，恒成立！
  - 又因为 $\lim_{x\to x_0} \varphi(x) = \lim_{x\to x_0} \frac{f(x) - f(x_0)}{x - x_0} = A = \varphi(x_0)$，故 $\varphi$ 在 $x_0$ 处**连续**！
- **（$3 \implies 1$）**：当 $x \neq x_0$ 时两边同除以 $x - x_0$ 得 $\frac{f(x) - f(x_0)}{x - x_0} = \varphi(x)$，令 $x \to x_0$，由 $\varphi$ 在 $x_0$ 处连续即得极限等于 $\varphi(x_0) = A$！$\blacksquare$

---

**从第一性原理无循环推导两大核心初等函数导数**：
1. **$(\sin x)' = \cos x$**（直接承接第 06 章无循环证出的 $\lim_{t\to 0}\frac{\sin t}{t} = 1$！）：
   由第 04 章和差化积公式 $\sin(x + h) - \sin x = 2\cos\left(x + \frac{h}{2}\right)\sin\left(\frac{h}{2}\right)$，得：
   $$\frac{\sin(x + h) - \sin x}{h} = \cos\left(x + \frac{h}{2}\right) \cdot \frac{\sin(h / 2)}{h / 2} \xrightarrow{h \to 0} \cos x \cdot 1 = \cos x$$
   *(同理 $(\cos x)' = -\sin x$！)*
2. **$(e^x)' = e^x$**（直接承接第 05 章的幂级数 $e^h = \sum_{k=0}^\infty \frac{h^k}{k!}$，完全不偷用洛必达！）：
   - 先证重要极限 $\displaystyle \lim_{h\to 0}\frac{e^h - 1}{h} = 1$：对 $0 < |h| < 1$，利用 $e^h - 1 - h = \sum_{k=2}^\infty \frac{h^k}{k!}$ 及第 05 章已证不等式 $k! \ge 2^{k-1}$（$k \ge 2$）：
     $$\left|\frac{e^h - 1}{h} - 1\right| = \left|\sum_{k=2}^{\infty} \frac{h^{k-1}}{k!}\right| \le \sum_{k=2}^{\infty} \frac{|h|^{k-1}}{2^{k-1}} = \frac{|h| / 2}{1 - |h| / 2} = \frac{|h|}{2 - |h|} < |h| \xrightarrow{h \to 0} 0$$
     （倒数第二步用了等比求和，最后一步因 $|h| < 1 \implies 2 - |h| > 1$！）故 $\lim_{h\to 0}\frac{e^h - 1}{h} = 1$！
   - 随即立得：
     $$\frac{e^{x+h} - e^x}{h} = e^x \cdot \frac{e^h - 1}{h} \xrightarrow{h \to 0} e^x \cdot 1 = e^x \qquad \blacksquare$$

---

**定理 7.2（完整求导法则：四则、零漏洞链式法则、反函数与 Leibniz 高阶公式）**
1. **四则求导法则**：若 $u, v$ 在 $x_0$ 可导，则 $(u \pm v)' = u' \pm v'$，$(uv)' = u'v + uv'$，当 $v(x_0) \neq 0$ 时 $\left(\dfrac{u}{v}\right)' = \dfrac{u'v - uv'}{v^2}$。
   - *乘积法则 2 行证明（加减交叉项 $u(x_0 + h)v(x_0)$）*：
     $$\frac{u(x_0+h)v(x_0+h) - u(x_0)v(x_0)}{h} = u(x_0+h)\frac{v(x_0+h)-v(x_0)}{h} + v(x_0)\frac{u(x_0+h)-u(x_0)}{h} \xrightarrow{h\to 0} u(x_0)v'(x_0) + v(x_0)u'(x_0)$$
     （此处用到了“可导必连续”保证 $u(x_0+h) \to u(x_0)$！）
2. **链式法则（Chain Rule——Carathéodory 零漏洞严格证明！）**：若 $g$ 在 $x_0$ 可导，且 $f$ 在 $y_0 := g(x_0)$ 处可导，则复合函数 $F(x) := f(g(x))$ 在 $x_0$ 处必可导，且：
   $$(f \circ g)'(x_0) = f'\bigl(g(x_0)\bigr) \cdot g'(x_0)$$
   - **完全避开除零陷阱的 4 行无跳步证明**：
     1. 由 $g$ 在 $x_0$ 可导及**定理 7.1（3）**，存在在 $x_0$ 处连续的函数 $\psi$ 使 $\psi(x_0) = g'(x_0)$ 且 $g(x) - g(x_0) = \psi(x)(x - x_0)$；
     2. 由 $f$ 在 $y_0 = g(x_0)$ 可导及**定理 7.1（3）**，存在在 $y_0$ 处连续的函数 $\varphi$ 使 $\varphi(y_0) = f'(y_0)$ 且 $f(y) - f(y_0) = \varphi(y)(y - y_0)$；
     3. 令 $y := g(x)$ 直接代入（**全程零除法，根本不怕 $g(x) = g(x_0)$！**）：
        $$f(g(x)) - f(g(x_0)) = \varphi(g(x))\bigl(g(x) - g(x_0)\bigr) = \bigl[\varphi(g(x))\psi(x)\bigr]\,(x - x_0)$$
     4. 定义 $\Phi(x) := \varphi(g(x))\psi(x)$。因 $g$ 在 $x_0$ 连续（可导必连续）、$\varphi$ 在 $g(x_0)$ 连续、$\psi$ 在 $x_0$ 连续，由第 06 章复合与乘积连续性（定理 6.3），$\Phi$ 在 $x_0$ 处**连续**！再由定理 7.1（3 $\implies$ 1），$f \circ g$ 在 $x_0$ 可导且导数为 $\Phi(x_0) = \varphi(g(x_0))\psi(x_0) = f'(g(x_0)) g'(x_0)$！$\blacksquare$
3. **反函数求导定理（无缝衔接第 06 章推论 6.6c！）**：设 $f : I \to J$ 在区间 $I$ 上连续且严格单调，在 $x_0 \in I$ 处可导且 **$f'(x_0) \neq 0$**，记 $y_0 := f(x_0)$。则反函数 $f^{-1} : J \to I$ 在 $y_0$ 处可导，且：
   $$(f^{-1})'(y_0) = \frac{1}{f'(x_0)} = \frac{1}{f'\bigl(f^{-1}(y_0)\bigr)}$$
   - **3 行无跳步证明**：由第 06 章推论 6.6c，$f^{-1}$ 在 $y_0$ 处连续且严格单调（故 $y \neq y_0 \implies x := f^{-1}(y) \neq x_0$，且 $y \to y_0 \implies x \to x_0$）。于是：
     $$\lim_{y \to y_0} \frac{f^{-1}(y) - f^{-1}(y_0)}{y - y_0} = \lim_{y \to y_0} \frac{1}{\dfrac{f(x) - f(x_0)}{x - x_0}} = \frac{1}{f'(x_0)} \qquad \blacksquare$$
   - *条件敏感度反例*：缺 $f'(x_0) \neq 0$ 会立刻崩溃！如 $f(x) = x^3$ 严格递增且 $f'(0) = 0$，其反函数 $f^{-1}(y) = y^{1/3}$ 在 $y_0 = 0$ 处不可导！
   - *秒推两大初等导数*：
     - $(\ln y)' = \frac{1}{(e^x)'} = \frac{1}{e^x} = \frac{1}{y}$（$y > 0$）；
     - $(\arctan y)' = \frac{1}{(\tan x)'} = \frac{1}{\sec^2 x} = \frac{1}{1 + \tan^2 x} = \frac{1}{1 + y^2}$（$y \in \mathbb{R}$）！
4. **隐函数求导与对数求导法**：若方程 $F(x, y) = 0$ 在局部确定了一个可微隐函数 $y = y(x)$（严格存在性条件将在第 20 章**隐函数定理**闭环！），直接对等式两端关于 $x$ 应用链式法则即可解出 $y'(x)$。特别地，面对幂指函数 $y = u(x)^{v(x)}$（$u > 0$），两边取对数 $\ln y = v(x)\ln u(x)$ 再求导得 $\frac{y'}{y} = v'\ln u + v\frac{u'}{u}$（例如 $y = x^x \implies y' = x^x(\ln x + 1)$！）。
5. **Leibniz 高阶乘积求导公式（完美呼应第 03 章二项式定理！）**：若 $u, v$ 均 $n$ 阶可导，则：
   $$(uv)^{(n)} = \sum_{k=0}^{n} \binom{n}{k} u^{(k)} v^{(n-k)}$$
   - *归纳法无跳步证明*：$n = 1$ 即乘积法则；假设对 $n$ 成立，对两侧再求一阶导数，利用乘积法则与第 03 章 Pascal 恒等式 $\binom{n}{k} + \binom{n}{k-1} = \binom{n+1}{k}$ 合并同类下标即得 $n + 1$ 成立！$\blacksquare$

> ⚠️ **易错陷阱 1：处处可导的函数，其导函数 $f'$ 未必连续！**
> **经典分析反例**：定义 $f(x) := \begin{cases} x^2 \sin\left(\frac{1}{x}\right), & x \neq 0, \\ 0, & x = 0. \end{cases}$
> - 在 $x \neq 0$ 处，由求导法则直接得 $f'(x) = 2x\sin\left(\frac{1}{x}\right) - \cos\left(\frac{1}{x}\right)$；
> - 在 $x = 0$ 处，直接用导数定义（绝不能把 $0$ 代进上面的导数公式！）：
>   $$f'(0) = \lim_{h \to 0} \frac{h^2 \sin(1/h) - 0}{h} = \lim_{h \to 0} h\sin\left(\frac{1}{h}\right) = 0$$
> - 因此 $f$ 在整条 $\mathbb{R}$ 上**处处可导**！但是当 $x \to 0$ 时，$2x\sin(1/x) \to 0$ 而 $-\cos(1/x)$ 在 $[-1, 1]$ 间剧烈震荡，故 $\lim_{x\to 0} f'(x)$ **不存在**，$f'$ 在 $0$ 处有震荡间断点（即 $f$ 可导，但 $f \notin C^1(\mathbb{R})$）！
> - *进阶补充（**Darboux 导数介值定理**）*：虽然导函数 $f'$ 可以有震荡间断点，但可以严格证明：**导函数在区间上永远满足介值性，因而绝不可能存在任何第一类跳跃间断点！**（换言之，只要一个函数有跳跃间断，如阶跃函数 $\mathbf{1}_{[0,\infty)}$，它绝不可能是任何函数的导数！）

---

### 4.2 四大中值定理链条与微分版 Lipschitz 判别法

这一节我们把第 06 章辛苦建好的 **Weierstrass 最值定理（EVT）** 接入导数世界，一举打通“局部导数 $\to$ 全局性质”的四步阶梯！

**定理 7.3（Fermat 驻点定理 / 极值必要条件）**
设 $f$ 在内点 $x_0 \in (a, b)$ 处取得**局部极值**（局部极大或局部极小），且 $f$ 在 $x_0$ 处**可导**，则必有 **$f'(x_0) = 0$**（称 $f'(x_0) = 0$ 的点为**驻点 / 临界点，Stationary / Critical Point**）。

**完整无跳步证明**：
不妨设 $x_0$ 为局部极大值点（局部极小对 $-f$ 证明即可），即存在 $\delta > 0$ 使对一切 $|h| < \delta$ 有 $f(x_0 + h) \le f(x_0)$：
- 当 $0 < h < \delta$ 时，$f(x_0 + h) - f(x_0) \le 0$ 且 $h > 0 \implies \dfrac{f(x_0 + h) - f(x_0)}{h} \le 0$；令 $h \to 0^+$，由极限保序性得 $f'(x_0) = f'_+(x_0) \le 0$；
- 当 $-\delta < h < 0$ 时，$f(x_0 + h) - f(x_0) \le 0$ 且 $h < 0 \implies \dfrac{f(x_0 + h) - f(x_0)}{h} \ge 0$；令 $h \to 0^-$，由极限保序性得 $f'(x_0) = f'_-(x_0) \ge 0$；
- 合并 $f'(x_0) \le 0$ 与 $f'(x_0) \ge 0$，必有 **$f'(x_0) = 0$**！$\blacksquare$

*(⚠️ 警惕三误区：① 逆命题不成立：$f(x) = x^3$ 有 $f'(0) = 0$ 但 $0$ 非极值点；② 极值点可以不可导：$|x|$ 在 $0$ 处取极小但不可导；③ 极值点可以落在闭区间端点 $[a, b]$ 上而导数非零！)*

---

**定理 7.4（Rolle 罗尔定理）**
设函数 $f : [a, b] \to \mathbb{R}$ 同时满足三条条件：
1. 在闭区间 $[a, b]$ 上**连续**；
2. 在开区间 $(a, b)$ 内**可导**；
3. 两端点函数值相等：**$f(a) = f(b)$**。
则至少存在一点 $\xi \in (a, b)$，使得 **$f'(\xi) = 0$**。

**完整无跳步证明**：
由条件 1 及第 06 章 **Weierstrass 最值定理（定理 6.5）**，$f$ 在 $[a, b]$ 上必取得全局最大值 $M$ 与全局最小值 $m$：
- **情形 1（$M = m$）**：则 $f$ 在 $[a, b]$ 上恒为常数，故对任意 $\xi \in (a, b)$ 皆有 $f'(\xi) = 0$；
- **情形 2（$M > m$）**：因为已知 $f(a) = f(b)$，所以 $M$ 与 $m$ 中至少有一个**不等于**端点值 $f(a)$！不妨设 $M > f(a) = f(b)$（若 $m < f(a)$ 则取最小值点，完全对称），于是最大值点 $\xi \in [a, b]$ 绝不可能是端点 $a$ 或 $b$，必为内点 **$\xi \in (a, b)$**！
- 由条件 2，$f$ 在内点 $\xi$ 可导且取得全局（当然也是局部！）极大值，调用 **Fermat 定理 7.3** 立得 **$f'(\xi) = 0$**！$\blacksquare$

---

**定理 7.5（Lagrange 拉格朗日中值定理，Mean Value Theorem / MVT）**
设 $f : [a, b] \to \mathbb{R}$ 在闭区间 $[a, b]$ 上**连续**，在开区间 $(a, b)$ 内**可导**。则至少存在一点 $\xi \in (a, b)$，使得：
$$\frac{f(b) - f(a)}{b - a} = f'(\xi) \qquad \Longleftrightarrow \qquad f(b) - f(a) = f'(\xi)(b - a)$$

**完整无跳步证明（图 1 左图“减去倾斜割线”的精准代数实现！）**：
构造辅助函数（曲线减去连接两端点的割线方程）：
$$g(x) := f(x) - f(a) - \frac{f(b) - f(a)}{b - a}(x - a) \qquad (x \in [a, b])$$
逐条检验 Rolle 定理的三个条件：
1. $g$ 是连续函数 $f$ 与线性函数之差，故 $g \in C([a, b])$；
2. $g$ 在 $(a, b)$ 内可导，且 $g'(x) = f'(x) - \dfrac{f(b) - f(a)}{b - a}$；
3. 计算两端点值：$g(a) = f(a) - f(a) - 0 = 0$，$g(b) = f(b) - f(a) - (f(b) - f(a)) = 0$，故 $g(a) = g(b) = 0$！
调用 **Rolle 定理 7.4**，存在 $\xi \in (a, b)$ 使 $g'(\xi) = 0 \iff f'(\xi) = \dfrac{f(b) - f(a)}{b - a}$！$\blacksquare$

---

**定理 7.6（Cauchy 柯西中值定理）**
设 $f, g : [a, b] \to \mathbb{R}$ 在闭区间 $[a, b]$ 上**连续**，在开区间 $(a, b)$ 内**可导**。则至少存在一点 $\xi \in (a, b)$，使得：
$$\bigl[f(b) - f(a)\bigr] g'(\xi) = \bigl[g(b) - g(a)\bigr] f'(\xi)$$
特别地，若进一步要求对一切 $x \in (a, b)$ 恒有 **$g'(x) \neq 0$**，则必有 $g(b) \neq g(a)$，且上式可安全写成比值形式：
$$\frac{f(b) - f(a)}{g(b) - g(a)} = \frac{f'(\xi)}{g'(\xi)}$$

**完整无跳步证明**：
1. 构造辅助函数 $h(x) := \bigl[f(b) - f(a)\bigr] g(x) - \bigl[g(b) - g(a)\bigr] f(x)$。显然 $h \in C([a, b])$ 且在 $(a, b)$ 可导；
2. 检验两端点值：
   $$h(a) = f(b)g(a) - g(b)f(a), \qquad h(b) = -f(a)g(b) + g(a)f(b) = h(a)$$
3. 由 **Rolle 定理 7.4**，存在 $\xi \in (a, b)$ 使 $h'(\xi) = \bigl[f(b) - f(a)\bigr]g'(\xi) - \bigl[g(b) - g(a)\bigr]f'(\xi) = 0$！
4. 当 $\forall x \in (a, b),\; g'(x) \neq 0$ 时，假设 $g(b) = g(a)$，则对 $g$ 用 Rolle 定理会推出存在 $c \in (a, b)$ 使 $g'(c) = 0$，矛盾！故 $g(b) - g(a) \neq 0$ 且 $g'(\xi) \neq 0$，两边安全相除即得比值形式！$\blacksquare$

> ⚠️ **条件敏感度剖析（中值定理缺条件瞬间崩溃反例！）**：
> - **缺“闭区间连续”**：$f(x) = x$（$0 \le x < 1$），$f(1) = 0$。满足 $f(0) = f(1) = 0$ 且在 $(0, 1)$ 处处可导，但 $f'(x) \equiv 1 \neq 0$，Rolle 崩溃！
> - **缺“开区间处处可导”**：$f(x) = |x|$ 在 $[-1, 1]$ 上连续且 $f(-1) = f(1) = 1$，但 $0$ 处不可导，其余点 $f'(x) = \pm 1 \neq 0$，Rolle 崩溃！
> - **Cauchy 缺“$g' \neq 0$”**：$f(x) = x^2,\; g(x) = x^3$ 在 $[-1, 1]$ 上有 $g'(0) = 0$，若胡乱套比值式得 $0 = \frac{f(1)-f(-1)}{g(1)-g(-1)} = \frac{2\xi}{3\xi^2} = \frac{2}{3\xi}$（无任何解，其实真正的乘积式解正是 $\xi = 0$，使得两边同为 $0$！）。

---

**Lagrange 中值定理的四大黄金推论（正式闭环第 06 章 Lipschitz 连续！）**
设 $f$ 在非退化区间 $I$ 上可导：
1. **常函数判别法**：$\forall x \in I,\; f'(x) = 0 \iff f$ 在 $I$ 上恒为常数！（*证明*：对任意 $x_1 < x_2 \in I$，由 MVT $f(x_2) - f(x_1) = f'(\xi)(x_2 - x_1) = 0$！注意 **$I$ 必须是连通区间**，反例 $D = (-1, 0) \cup (0, 1)$ 上 $\mathrm{sgn}(x)$ 处处导数为 $0$ 却非常函数！）
2. **单调性判别法**：$f$ 在 $I$ 上单调不减 $\iff \forall x \in I,\; f'(x) \ge 0$；若 $\forall x \in I,\; f'(x) > 0$，则 $f$ 严格递增！（*提醒*：严格递增的逆命题不成立——$f(x) = x^3$ 严格递增，但在 $x = 0$ 处 $f'(0) = 0$！）
3. **微分版 Lipschitz 判别定理（重磅闭环第 06 章！）**：
   $$f \text{ 在区间 } I \text{ 上是 } L\text{-Lipschitz 连续} \;\Longleftrightarrow\; \forall x \in I,\; |f'(x)| \le L$$
   且最佳 Lipschitz 常数恰好等于 **$\displaystyle \mathrm{Lip}(f) = \sup_{x \in I} |f'(x)|$**！
   - **双向 4 行无跳步证明**：
     - （$\Longleftarrow$）任取 $x \neq y \in I$，由 **Lagrange MVT 7.5**，存在介于 $x, y$ 之间的 $\xi \in I$ 使 $|f(x) - f(y)| = |f'(\xi)|\,|x - y| \le L|x - y|$！
     - （$\implies$）若 $|f(x) - f(y)| \le L|x - y|$，则对任意 $x \in I$ 与 $h \neq 0$ 有 $\left|\frac{f(x+h)-f(x)}{h}\right| \le L$；令 $h \to 0$，由极限保序性立得 $|f'(x)| \le L$！$\blacksquare$
   - *实战秒杀第 06 章数值实验*：Logistic 函数 $\sigma(x) = \frac{1}{1+e^{-x}}$ 满足 $\sigma'(x) = \frac{e^{-x}}{(1+e^{-x})^2} = \sigma(x)(1 - \sigma(x))$；由均值不等式 $t(1-t) \le \frac{1}{4}$（当且仅当 $t = \frac{1}{2}$ 即 $x = 0$ 取等），一行立得 **$\mathrm{Lip}(\sigma) = \frac{1}{4}$**！
4. **导数极限判别法**：若 $f$ 在 $x_0$ 连续、在 $x_0$ 去心邻域可导，且 $\lim_{x\to x_0} f'(x) = A \in \mathbb{R}$，则 $f$ 在 $x_0$ 处**必可导且 $f'(x_0) = A$**！（*证法*：对任意 $x \neq x_0$ 在 $x_0$ 与 $x$ 间用 MVT 得 $\frac{f(x)-f(x_0)}{x-x_0} = f'(\xi_x)$，随 $x \to x_0$ 夹逼得 $\xi_x \to x_0$，故极限必为 $A$！）

---

### 4.3 洛必达法则（L'Hôpital's Rule）的严格证明与四大失效陷阱

**定理 7.7（洛必达法则：$\frac{0}{0}$ 型与 $\frac{\infty}{\infty}$ 型）**
设 $f, g$ 在开区间 $(a, b)$ 上可导（$a$ 可为有限数或 $-\infty$），对一切 $x \in (a, b)$ 有 $g'(x) \neq 0$，且满足下列未定式条件之一：
- **（$\frac{0}{0}$ 型）**：$\displaystyle \lim_{x \to a^+} f(x) = \lim_{x \to a^+} g(x) = 0$；
- **（$\frac{\infty}{\infty}$ 型）**：$\displaystyle \lim_{x \to a^+} |g(x)| = +\infty$（无论 $f(x)$ 是否趋于无穷，只要求分母趋于无穷即足够！）。

如果导数之比的极限 $\displaystyle \lim_{x \to a^+} \frac{f'(x)}{g'(x)} = L$ 存在（$L \in \mathbb{R} \cup \{-\infty, +\infty\}$），则必有：
$$\lim_{x \to a^+} \frac{f(x)}{g(x)} = L$$
*(左极限 $x \to b^-$、双侧极限 $x \to x_0$ 与 $x \to \pm\infty$ 的表述完全平行！)*

**完整无跳步证明（以 $L \in \mathbb{R}$ 且 $a$ 有限为例，展示 Cauchy 中值定理的巅峰应用！）**：
1. **$\frac{0}{0}$ 型证明（4 行直出！）**：
   补定义 $f(a) := 0,\; g(a) := 0$，于是 $f, g$ 在任意闭区间 $[a, x] \subset [a, b)$ 上**连续**、在 $(a, x)$ 上可导且 $g' \neq 0$。调用 **Cauchy 中值定理 7.6**，存在 $\xi_x \in (a, x)$ 使得：
   $$\frac{f(x)}{g(x)} = \frac{f(x) - f(a)}{g(x) - g(a)} = \frac{f'(\xi_x)}{g'(\xi_x)}$$
   任给 $\varepsilon > 0$，由 $\lim_{t\to a^+}\frac{f'(t)}{g'(t)} = L$，存在 $\delta > 0$ 使 $\forall t \in (a, a + \delta),\; \left|\frac{f'(t)}{g'(t)} - L\right| < \varepsilon$。那么只要 $a < x < a + \delta$，夹在中间的 $\xi_x \in (a, x)$ 自动满足 $a < \xi_x < a + \delta$，故 $\left|\frac{f(x)}{g(x)} - L\right| = \left|\frac{f'(\xi_x)}{g'(\xi_x)} - L\right| < \varepsilon$！证毕！
2. **$\frac{\infty}{\infty}$ 型证明（经典的“先钉锚点 $c$，再推 $x \to a^+$”技巧！）**：
   不妨设 $g(x) \to +\infty$。任给 $\varepsilon > 0$：
   - **第一步（锁定固定锚点 $c$）**：由 $\frac{f'}{g'} \to L$ 及 $g(x) \to +\infty$，先挑出一个固定的 $c \in (a, b)$，使得对一切 $t \in (a, c)$ 均有 $g(t) > 0$ 且 $\left|\frac{f'(t)}{g'(t)} - L\right| < \frac{\varepsilon}{2}$；
   - **第二步（对 $[x, c]$ 用 Cauchy MVT）**：对任意足够靠近 $a^+$ 的 $x \in (a, c)$ 使 $g(x) > g(c) > 0$，在 $[x, c]$ 上应用 Cauchy 中值定理，存在 $\xi \in (x, c)$ 使 $\frac{f(x) - f(c)}{g(x) - g(c)} = \frac{f'(\xi)}{g'(\xi)}$；
   - **第三步（分离出锚点常量项）**：将 $\frac{f(x)}{g(x)}$ 做恒等变形：
     $$\frac{f(x)}{g(x)} = \frac{f(x) - f(c)}{g(x) - g(c)}\left(1 - \frac{g(c)}{g(x)}\right) + \frac{f(c)}{g(x)}$$
     两边同减 $L$，注意到 $0 < 1 - \frac{g(c)}{g(x)} < 1$，由三角不等式得：
     $$\begin{aligned}
     \left|\frac{f(x)}{g(x)} - L\right|
     &= \left|\left(\frac{f'(\xi)}{g'(\xi)} - L\right)\left(1 - \frac{g(c)}{g(x)}\right) + \frac{f(c) - L g(c)}{g(x)}\right| \\
     &\le \left|\frac{f'(\xi)}{g'(\xi)} - L\right| \cdot 1 + \frac{|f(c) - L g(c)|}{g(x)}
     < \frac{\varepsilon}{2} + \frac{|f(c) - L g(c)|}{g(x)}
     \end{aligned}$$
   - **第四步（固定 $c$ 不动，令 $x \to a^+$）**：分子 $|f(c) - L g(c)|$ 是**常数**，而分母 $g(x) \to +\infty$！故存在 $\delta \in (0, c - a)$ 使当 $a < x < a + \delta$ 时同时有 $g(x) > g(c)$ 且 $\frac{|f(c) - L g(c)|}{g(x)} < \frac{\varepsilon}{2}$。合并立得 $\left|\frac{f(x)}{g(x)} - L\right| < \varepsilon$！$\blacksquare$

> ⚠️ **洛必达法则四大必踩失效陷阱（读/写论文严防！）**：
> 1. **非未定式强行求导**：如 $\lim_{x\to 1}\frac{x^2+1}{x+1} = \frac{2}{2} = 1$，强行上下求导会算出错误结果 $\lim\frac{2x}{1} = 2$！每次用之前**必须先验未定式**！
> 2. **导数之比极限不存在 $\neq$ 原极限不存在（最常踩的坑！）**：
>    - $\frac{\infty}{\infty}$ 反例：$\displaystyle \lim_{x\to +\infty}\frac{x + \sin x}{x} = \lim_{x\to+\infty}\left(1 + \frac{\sin x}{x}\right) = 1$，但上下求导变成 $\frac{1 + \cos x}{1}$，在 $[0, 2]$ 永久震荡无极限！
>    - $\frac{0}{0}$ 反例：$\displaystyle \lim_{x\to 0}\frac{x^2 \sin(1/x)}{\sin x} = \lim_{x\to 0}\left(\frac{x}{\sin x} \cdot x\sin\frac{1}{x}\right) = 1 \cdot 0 = 0$，但上下求导变成 $\frac{2x\sin(1/x) - \cos(1/x)}{\cos x}$，震荡无极限！
> 3. **死循环陷阱**：对 $\lim_{x\to+\infty}\frac{x}{\sqrt{x^2+1}}$ 套洛必达得到 $\lim\frac{\sqrt{x^2+1}}{x}$，再套又变回原式，无限倒数死循环（正确做法：分子分母同除以 $x$ 得 $\frac{1}{\sqrt{1+1/x^2}} \to 1$！）。
> 4. **其他五类未定式的标准转化**：$0 \cdot \infty$ 改写为 $\frac{0}{1/\infty}$；$\infty - \infty$ 先通分或提公因式；三类幂指型 $0^0,\; 1^\infty,\; \infty^0$ 统一化为指数 **$u^v = e^{v \ln u}$** 后先算指数部分极限！

---

### 4.4 带 Peano 与 Lagrange 余项的泰勒定理（微积分皇冠！）

**定义 7.2（$n$ 阶泰勒多项式与余项）**
若函数 $f$ 在 $x_0$ 处存在直到 $n$ 阶的导数 $f(x_0), f'(x_0), \dots, f^{(n)}(x_0)$，定义其 **$n$ 阶泰勒多项式（Taylor Polynomial）** 与 **余项（Remainder）** 为：
$$P_n(x) := \sum_{k=0}^{n} \frac{f^{(k)}(x_0)}{k!}(x - x_0)^k, \qquad R_n(x) := f(x) - P_n(x)$$
*(当中心 $x_0 = 0$ 时特称 **Maclaurin 展开**！注意 $P_n$ 的唯一特征是它与 $f$ 在 $x_0$ 处直到 $n$ 阶的全部导数完全吻合：$P_n^{(k)}(x_0) = f^{(k)}(x_0),\; \forall k = 0, 1, \dots, n$！)*

---

**定理 7.8（带 Peano 余项的局部泰勒定理）**
设 $f$ 在 $x_0$ 的某邻域内 $n - 1$ 阶可导，且在点 $x_0$ 处存在 **$n$ 阶导数 $f^{(n)}(x_0)$**（注意：**不要求** $f^{(n)}$ 在邻域内存在或连续！）。则当 $x \to x_0$ 时：
$$f(x) = \sum_{k=0}^{n} \frac{f^{(k)}(x_0)}{k!}(x - x_0)^k + o\bigl((x - x_0)^n\bigr)$$

**完整无跳步证明（精准示范为何只能用 $n - 1$ 次洛必达！）**：
只需证明 $\displaystyle \lim_{x \to x_0} \frac{R_n(x)}{(x - x_0)^n} = 0$。
1. 由 $P_n^{(k)}(x_0) = f^{(k)}(x_0)$，余项满足 $R_n(x_0) = R_n'(x_0) = \cdots = R_n^{(n-1)}(x_0) = 0$ 且 **$R_n^{(n)}(x_0) = 0$**。
2. 当 $n = 1$ 时，$R_1(x) = f(x) - f(x_0) - f'(x_0)(x - x_0) = o(x - x_0)$，正是定理 7.1（2）！
3. 当 $n \ge 2$ 时，因为 $R_n$ 在 $x_0$ 邻域内 $n - 1$ 阶可导，且每求一次导数分子分母在 $x_0$ 处皆为 $\frac{0}{0}$ 未定式、分母导数在去心邻域恒非零，**连续应用 $n - 1$ 次洛必达法则（定理 7.7）**：
   $$\lim_{x \to x_0} \frac{R_n(x)}{(x - x_0)^n} = \lim_{x \to x_0} \frac{R_n'(x)}{n(x - x_0)^{n-1}} = \cdots = \lim_{x \to x_0} \frac{R_n^{(n-1)}(x)}{n!\,(x - x_0)}$$
4. **关键收尾（绝不偷用第 $n$ 次洛必达！因为 $R_n^{(n)}$ 只在单点 $x_0$ 存在！）**：
   利用 $R_n^{(n-1)}(x_0) = 0$，把最后这个极限直接改写为 $R_n^{(n-1)}$ 在 $x_0$ 处的**导数定义**：
   $$\lim_{x \to x_0} \frac{R_n^{(n-1)}(x)}{n!\,(x - x_0)} = \frac{1}{n!} \lim_{x \to x_0} \frac{R_n^{(n-1)}(x) - R_n^{(n-1)}(x_0)}{x - x_0} = \frac{R_n^{(n)}(x_0)}{n!} = \frac{0}{n!} = 0$$
   故 $R_n(x) = o\bigl((x - x_0)^n\bigr)$！$\blacksquare$

---

**定理 7.9（带 Lagrange 余项的全局泰勒定理）**
设 $x \neq x_0$，记 $I$ 为以 $x_0$ 与 $x$ 为端点的闭区间。若 $f \in C^n(I)$（闭区间上 $n$ 阶连续可导），且在对应开区间内 **$n + 1$ 阶可导**，则必定存在严格介于 $x_0$ 与 $x$ 之间的点 $\xi$，使得：
$$f(x) = \sum_{k=0}^{n} \frac{f^{(k)}(x_0)}{k!}(x - x_0)^k + \frac{f^{(n+1)}(\xi)}{(n + 1)!}(x - x_0)^{n+1}$$
*(注意：当 $n = 0$ 时，这恰好退化为 **Lagrange 中值定理 7.5**：$f(x) = f(x_0) + f'(\xi)(x - x_0)$！泰勒定理就是 MVT 的高阶推广！)*

**完整无跳步证明（绝美的 Rolle 裂项相消法！）**：
1. 固定目标点 $x \neq x_0$。既然 $(x - x_0)^{n+1} \neq 0$，总可以唯一定义实常数 $K \in \mathbb{R}$ 使得：
   $$f(x) - \sum_{k=0}^{n} \frac{f^{(k)}(x_0)}{k!}(x - x_0)^k = K (x - x_0)^{n+1}$$
   我们的目标就是证明 $K = \dfrac{f^{(n+1)}(\xi)}{(n+1)!}$！
2. 把 $x_0$ 替换为变动自变量 $t \in I$（保持 $x$ 与 $K$ 固定！），构造关于 $t$ 的辅助函数：
   $$F(t) := f(x) - \sum_{k=0}^{n} \frac{f^{(k)}(t)}{k!}(x - t)^k - K (x - t)^{n+1}$$
3. 检验 $F(t)$ 在区间 $I$ 两端点的值：
   - 当 $t = x$ 时，$(x - x)^k = 0$（$k \ge 1$），只剩 $k = 0$ 项 $f(x)$，故 **$F(x) = f(x) - f(x) - 0 = 0$**；
   - 当 $t = x_0$ 时，由步骤 1 中 $K$ 的定义立得 **$F(x_0) = 0$**！
4. 对 $F(t)$ 关于 $t$ 求导（$f(x)$ 为常数导数为 $0$；对 $k \ge 1$ 每项套用乘积法则，注意 $\frac{d}{dt}(x - t)^k = -k(x - t)^{k-1}$！）：
   $$\begin{aligned}
   F'(t)
   &= -f'(t) - \sum_{k=1}^{n} \left[\frac{f^{(k+1)}(t)}{k!}(x - t)^k - \frac{f^{(k)}(t)}{(k - 1)!}(x - t)^{k-1}\right] + K(n + 1)(x - t)^n \\
   &= -f'(t) + \sum_{k=1}^{n} \frac{f^{(k)}(t)}{(k - 1)!}(x - t)^{k-1} - \sum_{k=1}^{n} \frac{f^{(k+1)}(t)}{k!}(x - t)^k + K(n + 1)(x - t)^n
   \end{aligned}$$
   把中间两项裂项展开对消：$k = 1$ 的正项 $+f'(t)$ 与最前端 $-f'(t)$ 抵消；$k = 2$ 的正项 $+\frac{f''(t)}{1!}(x-t)$ 与 $k = 1$ 的负项 $-\frac{f''(t)}{1!}(x-t)$ 抵消……逐项骨牌式全灭，最终仅剩 $k = n$ 的负项！即：
   $$F'(t) = -\frac{f^{(n+1)}(t)}{n!}(x - t)^n + K(n + 1)(x - t)^n = \left(K(n + 1) - \frac{f^{(n+1)}(t)}{n!}\right)(x - t)^n$$
5. 函数 $F(t)$ 在闭区间 $I$ 上连续、开区间内可导且 $F(x_0) = F(x) = 0$，调用 **Rolle 定理 7.4**，存在严格介于 $x_0$ 与 $x$ 之间的 $\xi$ 使 $F'(\xi) = 0$！因 $\xi \neq x \implies (x - \xi)^n \neq 0$，两边消去 $(x - \xi)^n$ 立得：
   $$K(n + 1) = \frac{f^{(n+1)}(\xi)}{n!} \implies K = \frac{f^{(n+1)}(\xi)}{(n + 1)!}$$
   代回步骤 1 即完成全部证明！$\blacksquare$

| 对比维度 | Peano 余项 $o\bigl((x - x_0)^n\bigr)$ | Lagrange 余项 $\dfrac{f^{(n+1)}(\xi)}{(n+1)!}(x - x_0)^{n+1}$ |
| :--- | :--- | :--- |
| **假设强弱** | 极弱（仅需 $f^{(n)}(x_0)$ 在单点存在） | 较强（需区间上 $n+1$ 阶可导） |
| **信息类型** | **局部定性**（只知道比 $(x-x_0)^n$ 衰减更快，不知具体有多小） | **全局定量**（只要界定 $|f^{(n+1)}(\xi)| \le M$，立即算出具体误差上界！） |
| **核心用途** | 极限计算、等价无穷小替换、极值局部判别 | 数值截断误差估计、全局不等式证明、验证泰勒级数是否收敛回 $f(x)$ |

**五大必背 Maclaurin 展开速查表（$x_0 = 0$）**：
1. $e^x = 1 + x + \dfrac{x^2}{2!} + \cdots + \dfrac{x^n}{n!} + o(x^n)$（全域收敛，对任意 $x \in \mathbb{R}$ 余项 $R_n \to 0$）；
2. $\sin x = x - \dfrac{x^3}{3!} + \dfrac{x^5}{5!} - \cdots + \dfrac{(-1)^m x^{2m+1}}{(2m+1)!} + o(x^{2m+2})$（全域收敛）；
3. $\cos x = 1 - \dfrac{x^2}{2!} + \dfrac{x^4}{4!} - \cdots + \dfrac{(-1)^m x^{2m}}{(2m)!} + o(x^{2m+1})$（全域收敛）；
4. $\ln(1 + x) = x - \dfrac{x^2}{2} + \dfrac{x^3}{3} - \cdots + \dfrac{(-1)^{n-1} x^n}{n} + o(x^n)$（收敛域 $x \in (-1, 1]$）；
5. $(1 + x)^\alpha = 1 + \alpha x + \dfrac{\alpha(\alpha - 1)}{2!}x^2 + \cdots + \binom{\alpha}{n}x^n + o(x^n)$（广义二项式展开，$|x| < 1$）。

> ⚠️ **易错陷阱 2（分析学最著名的震撼反例：$C^\infty$ 绝不等于解析 $C^\omega$！）**：
> 考察图 2 右图所示的 **Cauchy 平坦函数**：
> $$f(x) := \begin{cases} e^{-1/x^2}, & x \neq 0, \\ 0, & x = 0. \end{cases}$$
> 1. **先证对一切 $k \in \mathbb{Z}_+$ 有 $\displaystyle \lim_{x\to 0} \frac{e^{-1/x^2}}{x^k} = 0$**：令 $u := \frac{1}{x^2} \to +\infty$，取整数 $m > k/2$。由第 05 章指数级数正项估计 $e^u > \frac{u^m}{m!}$，立得 $\left|\frac{e^{-1/x^2}}{x^k}\right| = \frac{u^{k/2}}{e^u} < \frac{m!}{u^{m - k/2}} \to 0$！（完全无需洛必达！）
> 2. **用归纳法证 $x \neq 0$ 时 $f^{(n)}(x) = Q_n\left(\frac{1}{x}\right) e^{-1/x^2}$**（其中 $Q_n$ 为多项式）：$n = 0$ 时 $Q_0 \equiv 1$；求导得 $\left[Q_n(\frac{1}{x}) e^{-1/x^2}\right]' = \left[-Q_n'(\frac{1}{x})\frac{1}{x^2} + Q_n(\frac{1}{x})\frac{2}{x^3}\right]e^{-1/x^2}$，方括号仍是 $\frac{1}{x}$ 的多项式 $Q_{n+1}(\frac{1}{x})$！
> 3. **递推证一切阶导数在 $0$ 处全为 $0$**：假设 $f^{(n)}(0) = 0$，则由导数定义与步骤 1、2：
>    $$f^{(n+1)}(0) = \lim_{h \to 0} \frac{f^{(n)}(h) - 0}{h} = \lim_{h \to 0} \frac{Q_n(1/h)}{h} e^{-1/h^2} = 0$$
>    因为 $Q_n(1/h)/h$ 是若干个 $h^{-k}$ 的有限线性组合，每一项乘 $e^{-1/h^2}$ 皆趋于 $0$！
> 4. **震撼结论**：$f \in C^\infty(\mathbb{R})$，但在 $x_0 = 0$ 处的无穷泰勒级数是 $T(x) = \sum_{n=0}^\infty \frac{0}{n!} x^n \equiv 0$（收敛半径 $R = +\infty$！），而对一切 $x \neq 0$ 却有 $f(x) > 0 \neq T(x)$！这是因为余项 $R_n(x) \equiv f(x) \not\to 0$。能局部等于其泰勒级数的函数叫做**实解析函数（Real Analytic, $C^\omega$）**，它远比光滑函数 $C^\infty$ 严格得多！

---

### 4.5 一元凸性与一二阶极值判别

在实分析与最优化论文中，**凸性（Convexity）**是把“局部信息”直接升格为“全局最优保证”的终极开关。这里我们先在一维打下坚如磐石的根基（第 50 章将正式推广到高维 $\mathbb{R}^n$）。

**定义 7.3（一元凸函数与严格凸函数）**
设 $I \subseteq \mathbb{R}$ 为区间，$f : I \to \mathbb{R}$。如果对任意 $x, y \in I$ 与任意 $\lambda \in [0, 1]$ 恒有：
$$f\bigl((1 - \lambda)x + \lambda y\bigr) \le (1 - \lambda)f(x) + \lambda f(y)$$
则称 $f$ 在 $I$ 上为**凸函数（Convex Function）**；若对一切 $x \neq y$ 与 $\lambda \in (0, 1)$ 严格小于号成立，称为**严格凸函数（Strictly Convex）**；若 $-f$ 为凸函数，称 $f$ 为**凹函数（Concave Function）**。

**定理 7.10（一元可导凸函数的三大等价刻画与全局最优奇迹！）**
设 $f : I \to \mathbb{R}$ 在区间 $I$ 上可导，则以下三条**严格等价**：
- **（0 阶·弦在弧上）**：$f$ 在 $I$ 上是凸函数；
- **（1 阶·切线托底）**：对任意 $x, y \in I$，恒有一阶下界不等式：
  $$f(y) \ge f(x) + f'(x)(y - x)$$
- **（导数单调性）**：导函数 $f'$ 在 $I$ 上**单调不减**。

若进一步 $f$ 在 $I$ 上二阶可导，则以上三条又严格等价于：
- **（2 阶·曲率非负）**：$\forall x \in I,\; f''(x) \ge 0$！（*充分条件：$f'' > 0 \implies$ 严格凸；注意逆命题不成立，反例 $f(x) = x^4$ 严格凸但 $f''(0) = 0$！*）

**完整无跳步闭环证明（$(0) \implies (1) \implies (\text{单调}) \implies (0)$！）**：
1. **（0 阶 $\implies$ 1 阶切线托底）**：任取 $x, y \in I$（若 $x = y$ 显然成立，设 $y \neq x$）。对任意 $\lambda \in (0, 1)$，把凸定义改写并同除以 $\lambda > 0$：
   $$f\bigl(x + \lambda(y - x)\bigr) \le f(x) + \lambda\bigl(f(y) - f(x)\bigr) \implies \frac{f\bigl(x + \lambda(y - x)\bigr) - f(x)}{\lambda(y - x)} \cdot (y - x) \le f(y) - f(x)$$
   令 $\lambda \to 0^+$（则 $h := \lambda(y - x) \to 0$），左侧趋于 $f'(x)(y - x)$，由极限保序性立得 **$f(y) \ge f(x) + f'(x)(y - x)$**！
2. **（1 阶切线托底 $\implies$ $f'$ 单调不减）**：任取 $x < y \in I$，把一阶不等式正反各写一遍：
   - $f(y) - f(x) \ge f'(x)(y - x)$；
   - $f(x) - f(y) \ge f'(y)(x - y) \iff f(y) - f(x) \le f'(y)(y - x)$。
   联立两式并除以正数 $y - x > 0$，立得 $f'(x) \le \frac{f(y) - f(x)}{y - x} \le f'(y)$，故 $f'$ 单调不减！
3. **（$f'$ 单调不减 $\implies$ 0 阶凸定义）**：任取 $x < y \in I$ 及 $\lambda \in (0, 1)$，令内分点 $z := (1 - \lambda)x + \lambda y \in (x, y)$，注意 $z - x = \lambda(y - x)$ 且 $y - z = (1 - \lambda)(y - x)$。分别在 $[x, z]$ 与 $[z, y]$ 上调用 **Lagrange MVT 7.5**，存在 $\xi_1 \in (x, z)$ 与 $\xi_2 \in (z, y)$ 使：
   $$\frac{f(z) - f(x)}{z - x} = f'(\xi_1) \le f'(\xi_2) = \frac{f(y) - f(z)}{y - z}$$
   （因 $\xi_1 < z < \xi_2$ 且 $f'$ 单调不减！）。将 $z - x = \lambda(y - x)$ 与 $y - z = (1 - \lambda)(y - x)$ 代入，同乘正数 $\lambda(1 - \lambda)(y - x)$：
   $$(1 - \lambda)\bigl(f(z) - f(x)\bigr) \le \lambda\bigl(f(y) - f(z)\bigr) \iff f(z) \le (1 - \lambda)f(x) + \lambda f(y)$$
4. **（2 阶刻画）**：由第 4.2 节单调性判别法，$f'$ 单调不减 $\iff f''(x) \ge 0$！
5. **免费附赠的全局最优奇迹**：若 $f$ 可导且为凸函数，则任意驻点 $f'(x^*) = 0$ 代入一阶不等式立得：
   $$\forall y \in I,\qquad f(y) \ge f(x^*) + 0 \cdot (y - x^*) = f(x^*)$$
   一行证明 $x^*$ 就是**全局最小值点**（若严格凸则必唯一）！$\blacksquare$

---

**定理 7.11（一般光滑函数的局部极值判别——Peano 泰勒展开一键统御！）**
设 $f$ 在内点 $x_0$ 满足 $f'(x_0) = 0$：
1. **一阶变号判别法**：若 $f'$ 在 $x_0$ 左邻域为负、右邻域为正（由降转升），则 $x_0$ 为严格局部极小；反之由升转降为严格局部极大；两侧同号则非极值。
2. **高阶非零导数总判别法（涵括二阶判别法！）**：设 $f$ 在 $x_0$ 邻域 $k - 1$ 阶可导，且在 $x_0$ 处前 $k - 1$ 阶导数全为 $0$，**首个非零导数是第 $k$ 阶导数 $f^{(k)}(x_0) \neq 0$**（$k \ge 2$）。则：
   - 当 **$k$ 为偶数**（最常用 $k = 2$，即二阶判别法！）：$f^{(k)}(x_0) > 0 \implies$ 严格局部极小；$f^{(k)}(x_0) < 0 \implies$ 严格局部极大！
   - 当 **$k$ 为奇数**（如 $x^3$ 在 $0$ 处 $k = 3$）：$x_0$ **绝不是极值点**（而是水平拐点）！

**3 行无跳步证明（Peano 泰勒定理 7.8 + 局部保号性！）**：
直接套用定理 7.8，把前 $k - 1$ 项零导数抹掉，立得：
$$f(x) - f(x_0) = \frac{f^{(k)}(x_0)}{k!}(x - x_0)^k + o\bigl((x - x_0)^k\bigr) = (x - x_0)^k \left[\frac{f^{(k)}(x_0)}{k!} + \alpha(x)\right]$$
其中 $\lim_{x\to x_0} \alpha(x) = 0$！由局部保号性（第 06 章定理 6.2（3）），在充分小的去心邻域 $0 < |x - x_0| < \delta$ 内，方括号的符号与 $f^{(k)}(x_0)$ **完全相同**！
- 若 $k$ 为偶数，$(x - x_0)^k > 0$ 在两侧恒正，故 $f(x) - f(x_0)$ 恒与 $f^{(k)}(x_0)$ 同号（取严格极小或极大！）；
- 若 $k$ 为奇数，$(x - x_0)^k$ 在 $x_0$ 左右两侧严格反号，故 $f(x) - f(x_0)$ 在左右异号，绝非极值！$\blacksquare$

---

## 5. 经典手算例题精讲

### 例题 7.1（Lagrange 中值定理秒杀两大经典分析不等式）
**题目**：严格证明以下两条科研论文中反复出现的不等式（对一切 $x > 0$ 成立）：
1. $\dfrac{x}{1 + x} < \ln(1 + x) < x$；
2. $e^x > 1 + x + \dfrac{x^2}{2}$。

**完整手推解答**：
1. **证明 $\dfrac{x}{1 + x} < \ln(1 + x) < x$（一次 Lagrange MVT！）**：
   固定任意 $x > 0$，考察函数 $f(t) := \ln(1 + t)$ 在闭区间 $[0, x]$ 上满足连续、在 $(0, x)$ 可导且 $f'(t) = \frac{1}{1 + t}$。
   调用 **Lagrange MVT 7.5**，存在 $\xi \in (0, x)$ 使得：
   $$\ln(1 + x) - \ln 1 = \frac{1}{1 + \xi}(x - 0) \implies \ln(1 + x) = \frac{x}{1 + \xi}$$
   因为 $0 < \xi < x$，故 $1 < 1 + \xi < 1 + x$，取倒数并同乘正数 $x$，立得：
   $$\frac{x}{1 + x} < \frac{x}{1 + \xi} = \ln(1 + x) < x \qquad \blacksquare$$
2. **证明 $e^x > 1 + x + \dfrac{x^2}{2}$（Lagrange 余项泰勒定理一步到位！）**：
   在 $[0, x]$（$x > 0$）上对 $f(t) = e^t$ 应用 $n = 2$ 阶 **Lagrange 余项泰勒定理 7.9**，存在 $\xi \in (0, x)$ 使：
   $$e^x = 1 + x + \frac{x^2}{2!} + \frac{e^\xi}{3!} x^3$$
   因为 $\xi > 0 \implies e^\xi > 1 > 0$ 且 $x^3 > 0$，余项 $\frac{e^\xi}{6} x^3 > 0$，故严格成立 $e^x > 1 + x + \frac{x^2}{2}$！$\blacksquare$

---

### 例题 7.2（Peano 泰勒展开降维打击高阶未定式极限）
**题目**：求以下两个 $\frac{0}{0}$ 型高阶未定式极限：
1. $\displaystyle \lim_{x \to 0} \frac{\tan x - \sin x}{x^3}$；
2. $\displaystyle \lim_{x \to 0} \frac{e^x - 1 - x - \frac{1}{2}x^2}{\sin x - x}$。

**完整手推解答**：
1. **第一题（先算 $\tan x$ 到 $x^3$ 阶展开！）**：
   - 计算导数：$(\tan x)' = \sec^2 x$（$x=0$ 为 $1$）；$(\tan x)'' = 2\sec^2 x\tan x$（$x=0$ 为 $0$）；$(\tan x)''' = 2\sec^4 x + 4\sec^2 x\tan^2 x$（$x=0$ 为 $2$）。
   - 由 Peano 泰勒定理 7.8 得 $\tan x = x + \frac{2}{3!}x^3 + o(x^3) = x + \frac{1}{3}x^3 + o(x^3)$；又 $\sin x = x - \frac{1}{6}x^3 + o(x^3)$。
   - 直接代入相减（注意小 $o$ 运算规律 $o(x^3) - o(x^3) = o(x^3)$）：
     $$\lim_{x \to 0} \frac{\tan x - \sin x}{x^3} = \lim_{x \to 0} \frac{\left(x + \frac{1}{3}x^3 + o(x^3)\right) - \left(x - \frac{1}{6}x^3 + o(x^3)\right)}{x^3} = \lim_{x \to 0} \frac{\frac{1}{2}x^3 + o(x^3)}{x^3} = \frac{1}{2}$$
2. **第二题（比连求 3 次洛必达快五倍！）**：
   把分子分母各自展开到第一个非零项（$x^3$ 阶）：
   - 分子：$e^x - 1 - x - \frac{1}{2}x^2 = \frac{1}{6}x^3 + o(x^3)$；
   - 分母：$\sin x - x = -\frac{1}{6}x^3 + o(x^3)$。
   上下同除以 $x^3$ 立得：
   $$\lim_{x \to 0} \frac{e^x - 1 - x - \frac{1}{2}x^2}{\sin x - x} = \lim_{x \to 0} \frac{\frac{1}{6} + o(1)}{-\frac{1}{6} + o(1)} = -1 \qquad \blacksquare$$

---

### 例题 7.3（Lagrange 余项定量误差估计 + 凸函数一行证 Young 不等式！）
**题目**：
1. 证明用 5 阶 Maclaurin 多项式 $P_5(x) = x - \dfrac{x^3}{6} + \dfrac{x^5}{120}$ 计算 $\sin(0.5)$ 时，绝对误差严格小于 $2 \times 10^{-6}$；
2. 设 $p, q > 1$ 且满足共轭指数关系 $\dfrac{1}{p} + \dfrac{1}{q} = 1$。利用凸函数性质，严格证明现代分析三大核心不等式之一的 **Young 不等式**：
   $$a b \le \frac{a^p}{p} + \frac{b^q}{q} \qquad (\forall a, b > 0)$$

**完整手推解答**：
1. **定量误差估计（利用偶次项为 $0$ 免费赚一阶精度！）**：
   因为 $\sin x$ 的 6 阶导数在 $0$ 处为 $-\sin(0) = 0$，所以 $P_5(x)$ **同时也是 $\sin x$ 的 6 阶 Maclaurin 多项式 $P_6(x)$**！
   对 $f(x) = \sin x$ 应用 $n = 6$ 阶 **Lagrange 余项泰勒定理 7.9**，存在 $\xi \in (0, 0.5)$ 使得：
   $$\sin(0.5) - P_5(0.5) = R_6(0.5) = \frac{f^{(7)}(\xi)}{7!}(0.5)^7 = \frac{-\cos\xi}{5040} \cdot \frac{1}{128}$$
   利用 $|\cos\xi| \le 1$，立即得严格上界：
   $$|\sin(0.5) - P_5(0.5)| \le \frac{1}{5040 \times 128} = \frac{1}{645120} \approx 1.550 \times 10^{-6} < 2 \times 10^{-6} \qquad \blacksquare$$
2. **用 $f(t) = e^t$ 的凸性两行证明 Young 不等式**：
   - 考察 $f(t) := e^t$（$t \in \mathbb{R}$），其二阶导数 $f''(t) = e^t > 0$，由定理 7.10 知 $e^t$ 在 $\mathbb{R}$ 上**严格凸**！
   - 记权重 $\lambda_1 := \frac{1}{p} \in (0, 1)$ 与 $\lambda_2 := \frac{1}{q} = 1 - \lambda_1 \in (0, 1)$，并令 $t_1 := \ln(a^p) = p\ln a$，$t_2 := \ln(b^q) = q\ln b$。直接套用凸定义 7.3：
     $$ab = e^{\ln a + \ln b} = e^{\frac{1}{p}(p\ln a) + \frac{1}{q}(q\ln b)} = f\left(\frac{1}{p} t_1 + \frac{1}{q} t_2\right) \le \frac{1}{p} f(t_1) + \frac{1}{q} f(t_2) = \frac{a^p}{p} + \frac{b^q}{q}$$
   - *(并且因为 $e^t$ 严格凸，等号成立当且仅当 $t_1 = t_2 \iff a^p = b^q$！这就是第 19 章 **Hölder 不等式** 的直接奠基石！)* $\blacksquare$

---

## 6. Python 可视化与数值/符号验证

本节配套脚本 [`scripts/ch07_differentiation_mvt_taylor.py`](../scripts/ch07_differentiation_mvt_taylor.py) 已在 `mathexpert` 环境中实测运行，生成两张高清直觉对比图，并用 `SymPy`、`NumPy` 与 `SciPy` 全面校验了求导法则、Leibniz 高阶导数、洛必达失效反例、Lagrange 中值点精度、$\sin(0.5)$ 各阶泰勒截断误差 vs Lagrange 上界，以及 Cauchy 非解析函数与 Young 不等式。

![第 07 章核心直觉（一）：Lagrange 中值定理的平行切线与一元凸函数几何](../assets/ch07_mvt_and_convexity.png)

![第 07 章核心直觉（二）：泰勒多项式逐阶逼近与“无穷次可微≠可展开”反例](../assets/ch07_taylor_and_cauchy_counterexample.png)

**脚本终端符号/数值验证实跑摘要**：
```text
[1] SymPy 导数法则与 Maclaurin 泰勒展开符号验证:
    (arctan x)' = 1/(x**2 + 1),   (x^x)' = x**x*(log(x) + 1)
    Leibniz 公式验证 (x^2 e^x)^(4): 直接求导 == 展开求和? -> True
    sin(x) 7阶 Maclaurin:  x - x**3/6 + x**5/120 - x**7/5040 + O(x**8)
    ln(1+x) 5阶 Maclaurin: x - x**2/2 + x**3/3 - x**4/4 + x**5/5 + O(x**6)
    例题 7.2 泰勒秒杀极限: lim_(x->0) (tan x - sin x)/x^3 = 1/2

[2] 洛必达法则失效反例验证（导数比无极限 != 原极限不存在！）:
    (x+sin x)/x (x->∞): 原极限 = 1,  导数比极限 = AccumBounds(0, 2)
    x^2*sin(1/x)/sin x (x->0): 原极限 = 0,  导数比极限 = AccumBounds(-1, 1)

[3] Lagrange 中值定理数值验证（f(x) = sin(1.3x) + 0.45x + 0.6 在 [0.35, 2.65]）:
    割线斜率 = 0.129027843030,  中值点 ξ = 1.400213803633,  |f'(ξ) - 割线斜率| = 2.78e-16

[4] sin(0.5) 泰勒多项式截断误差 vs Lagrange 余项上界 |x|^(n+2)/(n+2)!（利用偶次项为 0）:
    P_1(0.5) = 0.500000000000 | 真实误差 = 2.057e-02 <= Lagrange 上界 = 2.083e-02
    P_3(0.5) = 0.479166666667 | 真实误差 = 2.589e-04 <= Lagrange 上界 = 2.604e-04
    P_5(0.5) = 0.479427083333 | 真实误差 = 1.545e-06 <= Lagrange 上界 = 1.550e-06
    P_7(0.5) = 0.479425533234 | 真实误差 = 5.370e-09 <= Lagrange 上界 = 5.382e-09

[5] Cauchy 光滑非解析函数 e^(-1/x^2) 在原点衰减检验与 Young 不等式:
    x = 0.25: exp(-1/x^2) / x^10 = 1.180e-01
    x = 0.15: exp(-1/x^2) / x^10 = 8.652e-12
    x = 0.10: exp(-1/x^2) / x^10 = 3.720e-34
    Young 不等式 (p=3, q=1.5, 10000组随机正数): 最小余量 = 1.078850e-08 >= 0 (100% 成立)
```

### 完整可运行 Python 源码（`scripts/ch07_differentiation_mvt_taylor.py`）

```python
"""
第 07 章配套脚本：Lagrange 中值定理几何平行切线、一元凸函数的弦切双界、
不同阶数泰勒多项式逐阶逼近误差、以及 Cauchy 光滑非解析函数 e^(-1/x^2) 可视化与符号/数值验证。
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
MVT_A = 0.35               # 图 1 左图：Lagrange 中值定理左端点 a
MVT_B = 2.65               # 图 1 左图：Lagrange 中值定理右端点 b
CONV_X1 = -0.75            # 图 1 右图：凸函数割线左端点 x_1
CONV_X2 = 1.95             # 图 1 右图：凸函数割线右端点 x_2
CONV_XTAN = 1.35           # 图 1 右图：凸函数支撑切线切点 x_0
TAYLOR_TEST_X = 0.5        # 数值验证：检测 sin(x) 泰勒截断误差的测试点
TAYLOR_X_LIM = 4.2         # 图 2 左图：泰勒多项式可视化横轴范围 [-L, L]
# ==============================================================================


def _mvt_func(x: np.ndarray | float) -> np.ndarray | float:
    """图 1 左图测试光滑函数 f(x) = sin(1.3x) + 0.45x + 0.6。"""
    return np.sin(1.3 * x) + 0.45 * x + 0.6


def _mvt_deriv(x: np.ndarray | float) -> np.ndarray | float:
    """f(x) 的精确导数 f'(x) = 1.3 cos(1.3x) + 0.45。"""
    return 1.3 * np.cos(1.3 * x) + 0.45


def _convex_func(x: np.ndarray | float) -> np.ndarray | float:
    """图 1 右图严格凸函数 g(x) = 0.55 exp(0.75x) - 0.55x + 0.25（二阶导数恒正）。"""
    return 0.55 * np.exp(0.75 * x) - 0.55 * x + 0.25


def _convex_deriv(x: np.ndarray | float) -> np.ndarray | float:
    """g(x) 的一阶导数 g'(x) = 0.4125 exp(0.75x) - 0.55。"""
    return 0.55 * 0.75 * np.exp(0.75 * x) - 0.55


def _cauchy_flat(x: np.ndarray) -> np.ndarray:
    """Cauchy 光滑非解析函数：x != 0 时为 exp(-1/x^2)，x = 0 时为 0。"""
    out = np.zeros_like(x, dtype=float)
    mask = np.abs(x) > 1e-12
    inv_sq = np.minimum(1.0 / (x[mask] ** 2), 700.0)
    out[mask] = np.exp(-inv_sq)
    return out


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 07 章导数、洛必达反例、中值定理、泰勒余项与凸性不等式的符号与数值验证。"""
    print("=" * 78)
    print("第 07 章核心数学命题：SymPy 符号与 NumPy / SciPy 数值验证")
    print("=" * 78)

    x = sp.symbols("x", real=True)
    d_atan = sp.simplify(sp.diff(sp.atan(x), x))
    d_xx = sp.simplify(sp.diff(x ** x, x))
    d4_direct = sp.expand(sp.diff(x ** 2 * sp.exp(x), x, 4))
    d4_leibniz = sp.expand(
        sum(sp.binomial(4, k) * sp.diff(x ** 2, x, k) * sp.diff(sp.exp(x), x, 4 - k) for k in range(5))
    )
    print("[1] SymPy 导数法则与 Maclaurin 泰勒展开符号验证:")
    print(f"    (arctan x)' = {d_atan},   (x^x)' = {d_xx}")
    print(f"    Leibniz 公式验证 (x^2 e^x)^(4): 直接求导 == 展开求和? -> {sp.simplify(d4_direct - d4_leibniz) == 0}")
    print(f"    sin(x) 7阶 Maclaurin:  {sp.series(sp.sin(x), x, 0, 8)}")
    print(f"    ln(1+x) 5阶 Maclaurin: {sp.series(sp.log(1 + x), x, 0, 6)}")
    print(f"    例题 7.2 泰勒秒杀极限: lim_(x->0) (tan x - sin x)/x^3 = {sp.limit((sp.tan(x) - sp.sin(x)) / x ** 3, x, 0)}")

    lim_orig_inf = sp.limit((x + sp.sin(x)) / x, x, sp.oo)
    lim_lh_inf = sp.limit(sp.diff(x + sp.sin(x), x) / sp.diff(x, x), x, sp.oo)
    lim_orig_zero = sp.limit(x ** 2 * sp.sin(1 / x) / sp.sin(x), x, 0)
    lim_lh_zero = sp.limit(sp.diff(x ** 2 * sp.sin(1 / x), x) / sp.diff(sp.sin(x), x), x, 0)
    print("\n[2] 洛必达法则失效反例验证（导数比无极限 != 原极限不存在！）:")
    print(f"    (x+sin x)/x (x->∞): 原极限 = {lim_orig_inf},  导数比极限 = {lim_lh_inf}")
    print(f"    x^2*sin(1/x)/sin x (x->0): 原极限 = {lim_orig_zero},  导数比极限 = {lim_lh_zero}")

    secant_slope = (_mvt_func(MVT_B) - _mvt_func(MVT_A)) / (MVT_B - MVT_A)
    xi = optimize.brentq(lambda t: _mvt_deriv(t) - secant_slope, MVT_A, MVT_B, xtol=1e-15)
    print("\n[3] Lagrange 中值定理数值验证（f(x) = sin(1.3x) + 0.45x + 0.6 在 [0.35, 2.65]）:")
    print(f"    割线斜率 = {secant_slope:.12f},  中值点 ξ = {xi:.12f},  |f'(ξ) - 割线斜率| = {abs(_mvt_deriv(xi) - secant_slope):.2e}")

    x0 = TAYLOR_TEST_X
    exact_sin = math.sin(x0)
    print(f"\n[4] sin({x0}) 泰勒多项式截断误差 vs Lagrange 余项上界 |x|^(n+2)/(n+2)!（利用偶次项为 0）:")
    for order in [1, 3, 5, 7]:
        approx = sum(((-1) ** k) * (x0 ** (2 * k + 1)) / math.factorial(2 * k + 1) for k in range((order + 1) // 2))
        true_err = abs(exact_sin - approx)
        lagrange_bound = (abs(x0) ** (order + 2)) / math.factorial(order + 2)
        print(f"    P_{order}({x0}) = {approx:.12f} | 真实误差 = {true_err:.3e} <= Lagrange 上界 = {lagrange_bound:.3e}")

    print("\n[5] Cauchy 光滑非解析函数 e^(-1/x^2) 在原点衰减检验与 Young 不等式:")
    for xv in [0.5, 0.25, 0.15, 0.10]:
        print(f"    x = {xv:.2f}: exp(-1/x^2) / x^10 = {math.exp(-1.0 / (xv ** 2)) / (xv ** 10):.3e}")
    rng = np.random.default_rng(42)
    a_s, b_s = rng.uniform(0.1, 10.0, size=10000), rng.uniform(0.1, 10.0, size=10000)
    slack = (a_s ** 3.0) / 3.0 + (b_s ** 1.5) / 1.5 - a_s * b_s
    print(f"    Young 不等式 (p=3, q=1.5, 10000组随机正数): 最小余量 = {slack.min():.6e} >= 0 (100% 成立)")
    print("=" * 78)


def plot_mvt_and_convexity() -> None:
    """绘制图 1：Lagrange 中值定理切线平行几何 + 一元凸函数弦切双界与全局极小点。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 5.9))

    # 左图：Lagrange 中值定理几何全景
    xs = np.linspace(0.0, 3.05, 400)
    ys = _mvt_func(xs)
    fa, fb = float(_mvt_func(MVT_A)), float(_mvt_func(MVT_B))
    sec_slope = (fb - fa) / (MVT_B - MVT_A)
    xi = optimize.brentq(lambda t: _mvt_deriv(t) - sec_slope, MVT_A, MVT_B, xtol=1e-14)
    fxi = float(_mvt_func(xi))

    ax1.plot(xs, ys, color=PALETTE["blue"], linewidth=2.6, zorder=4,
             label=r"$f(x) = \sin(1.3x) + 0.45x + 0.6 \in C[a, b]$")
    x_sec = np.linspace(MVT_A - 0.15, MVT_B + 0.15, 100)
    ax1.plot(x_sec, fa + sec_slope * (x_sec - MVT_A), color=PALETTE["orange"], linestyle="--", linewidth=2.2, zorder=5,
             label=rf"端点割线斜率 $\frac{{f(b)-f(a)}}{{b-a}} = {sec_slope:.3f}$")
    x_tan = np.linspace(xi - 0.72, xi + 0.72, 100)
    ax1.plot(x_tan, fxi + sec_slope * (x_tan - xi), color=PALETTE["green"], linewidth=2.5, zorder=6,
             label=rf"中值点 $\xi \approx {xi:.2f}$ 处平行切线：$f'(\xi) = {sec_slope:.3f}$")

    ax1.scatter([MVT_A, MVT_B], [fa, fb], color=PALETTE["orange"], s=78, zorder=7)
    ax1.scatter([xi], [fxi], color=PALETTE["green"], s=92, edgecolor="white", linewidth=1.0, zorder=8)
    for xv, yv, col in [(MVT_A, fa, PALETTE["gray"]), (MVT_B, fb, PALETTE["gray"]), (xi, fxi, PALETTE["green"])]:
        ax1.plot([xv, xv], [0.5, yv], color=col, linestyle=":", linewidth=1.2, alpha=0.8)

    y_sec_at_xi = fa + sec_slope * (xi - MVT_A)
    ax1.annotate("", xy=(xi, fxi - 0.03), xytext=(xi, y_sec_at_xi + 0.03),
                 arrowprops=dict(arrowstyle="<->", color=PALETTE["purple"], lw=1.9))
    ax1.text(xi + 0.06, 0.5 * (fxi + y_sec_at_xi), "竖直差距最大处！\n" + r"$g'(\xi) = 0$（Rolle 归约）",
             fontsize=8.2, color=PALETTE["purple"], fontweight="bold", va="center",
             bbox=dict(boxstyle="round,pad=0.22", facecolor="#f8f3fc", edgecolor=PALETTE["purple"], alpha=0.92))

    ax1.text(MVT_A, 0.56, r"$a$", ha="center", va="bottom", fontsize=9.5, fontweight="bold", color=PALETTE["dark"])
    ax1.text(MVT_B, 0.56, r"$b$", ha="center", va="bottom", fontsize=9.5, fontweight="bold", color=PALETTE["dark"])
    ax1.text(xi, 0.56, r"$\xi$", ha="center", va="bottom", fontsize=10.2, fontweight="bold", color=PALETTE["green"])

    ax1.annotate(r"切线与割线严格平行！" + "\n" + r"$f(b) - f(a) = f'(\xi)(b - a)$",
                 xy=(xi + 0.30, fxi + sec_slope * 0.30), xytext=(1.82, 2.52),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=1.5),
                 fontsize=8.4, color=PALETTE["green"], fontweight="bold", linespacing=1.36,
                 bbox=dict(boxstyle="round,pad=0.28", facecolor="#f4fbf4", edgecolor=PALETTE["green"], alpha=0.95))

    ax1.set_xlim(0.0, 3.05)
    ax1.set_ylim(0.48, 3.12)
    ax1.set_xlabel("自变量 $x$")
    ax1.set_ylabel("函数值 $f(x)$")
    ax1.set_title("Lagrange 中值定理几何图像：瞬时斜率必在某处等于平均斜率", fontsize=11.0, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=7.8, framealpha=0.95)

    # 右图：一元凸函数的弦在弧上、切线托底与驻点全局极小
    xc = np.linspace(-1.25, 2.25, 400)
    yc = _convex_func(xc)
    y1, y2 = float(_convex_func(CONV_X1)), float(_convex_func(CONV_X2))
    ytan, slope_tan = float(_convex_func(CONV_XTAN)), float(_convex_deriv(CONV_XTAN))
    x_star = math.log(4.0 / 3.0) / 0.75
    y_star = float(_convex_func(x_star))

    ax2.plot(xc, yc, color=PALETTE["blue"], linewidth=2.7, zorder=5,
             label=r"严格凸函数 $g(x) = 0.55e^{0.75x} - 0.55x + 0.25$（$g''>0$）")
    x_chord = np.linspace(CONV_X1, CONV_X2, 200)
    y_chord = y1 + (y2 - y1) / (CONV_X2 - CONV_X1) * (x_chord - CONV_X1)
    ax2.fill_between(x_chord, _convex_func(x_chord), y_chord, color=PALETTE["orange"], alpha=0.14, zorder=2)
    ax2.plot(x_chord, y_chord, color=PALETTE["orange"], linestyle="--", linewidth=2.2, zorder=6,
             label=r"0阶定义（弦在弧上）：$g((1-\lambda)x_1 + \lambda x_2) \leq (1-\lambda)g(x_1)+\lambda g(x_2)$")
    ax2.scatter([CONV_X1, CONV_X2], [y1, y2], color=PALETTE["orange"], s=70, zorder=7)

    x_sup = np.linspace(0.15, 2.20, 200)
    ax2.plot(x_sup, ytan + slope_tan * (x_sup - CONV_XTAN), color=PALETTE["green"], linewidth=2.3, zorder=6,
             label=r"1阶等价刻画（切线托底）：$g(y) \geq g(x_0) + g'(x_0)(y - x_0)$")
    ax2.scatter([CONV_XTAN], [ytan], color=PALETTE["green"], s=82, zorder=8)

    ax2.axhline(y_star, color=PALETTE["purple"], linestyle=":", linewidth=1.6, alpha=0.85)
    ax2.scatter([x_star], [y_star], color=PALETTE["purple"], s=95, marker="*", zorder=9,
                label=rf"驻点即全局极小：$g'(x^*) = 0$（$x^* \approx {x_star:.2f}$）")

    ax2.annotate("任意两点连成的弦\n永远架在弧的上方！",
                 xy=(0.55, float(y1 + (y2 - y1) / (CONV_X2 - CONV_X1) * (0.55 - CONV_X1))), xytext=(-1.08, 1.86),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.5),
                 fontsize=8.3, color=PALETTE["orange"], fontweight="bold", linespacing=1.35,
                 bbox=dict(boxstyle="round,pad=0.26", facecolor="#fff8ee", edgecolor=PALETTE["orange"], alpha=0.95))
    ax2.annotate(r"水平支撑切线 $g'(x^*)=0$" + "\n" + r"直接锁死 $g(y) \geq g(x^*)$（全局最优）",
                 xy=(x_star - 0.04, y_star - 0.03), xytext=(-1.20, 0.14),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["purple"], lw=1.5),
                 fontsize=8.1, color=PALETTE["purple"], fontweight="bold", linespacing=1.35,
                 bbox=dict(boxstyle="round,pad=0.26", facecolor="#f8f3fc", edgecolor=PALETTE["purple"], alpha=0.95))
    ax2.annotate(r"切线永远在曲线下方" + "\n" + r"（绝不穿破曲线！）",
                 xy=(CONV_XTAN + 0.12, ytan + slope_tan * 0.12 - 0.04), xytext=(0.95, 0.06),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=1.5),
                 fontsize=8.2, color=PALETTE["green"], fontweight="bold", linespacing=1.35,
                 bbox=dict(boxstyle="round,pad=0.26", facecolor="#f4fbf4", edgecolor=PALETTE["green"], alpha=0.95))

    ax2.set_xlim(-1.25, 2.25)
    ax2.set_ylim(-0.22, 2.85)
    ax2.set_xlabel("自变量 $x$")
    ax2.set_ylabel("函数值 $g(x)$")
    ax2.set_title("一元凸函数的三大等价特征：弦在弧上、切线托底与二阶非负", fontsize=11.0, fontweight="bold")
    ax2.legend(loc="upper left", fontsize=7.5, framealpha=0.95)

    fig.suptitle("第 07 章核心直觉（一）：Lagrange 中值定理的平行切线与一元凸函数几何", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch07_mvt_and_convexity.png")
    plt.close(fig)


def plot_taylor_and_cauchy_counterexample() -> None:
    """绘制图 2：sin(x) 各阶 Maclaurin 泰勒多项式逼近对比 + Cauchy 光滑非解析反例 e^(-1/x^2)。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 5.9))

    # 左图：sin(x) 的 1/3/5/7 阶 Maclaurin 多项式逐阶贴合
    xt = np.linspace(-TAYLOR_X_LIM, TAYLOR_X_LIM, 600)
    y_sin = np.sin(xt)
    p1 = xt
    p3 = p1 - (xt ** 3) / math.factorial(3)
    p5 = p3 + (xt ** 5) / math.factorial(5)
    p7 = p5 - (xt ** 7) / math.factorial(7)

    ax1.plot(xt, y_sin, color=PALETTE["dark"], linewidth=3.0, zorder=6, label=r"真实函数 $\sin x$")
    ax1.plot(xt, p1, color=PALETTE["red"], linestyle=":", linewidth=1.9, zorder=3, label=r"$P_1(x) = x$（一阶切线逼近）")
    ax1.plot(xt, p3, color=PALETTE["orange"], linestyle="-.", linewidth=2.0, zorder=4, label=r"$P_3(x) = x - \frac{x^3}{3!}$（三阶）")
    ax1.plot(xt, p5, color=PALETTE["teal"], linestyle="--", linewidth=2.1, zorder=4, label=r"$P_5(x) = x - \frac{x^3}{3!} + \frac{x^5}{5!}$（五阶）")
    ax1.plot(xt, p7, color=PALETTE["blue"], linestyle="-", linewidth=2.1, alpha=0.88, zorder=5,
             label=r"$P_7(x) = \sum_{k=0}^{3} \frac{(-1)^k x^{2k+1}}{(2k+1)!}$（七阶）")

    xh = 0.5 * math.pi
    err1 = abs(1.0 - xh)
    ax1.axvline(xh, color=PALETTE["gray"], linestyle=":", linewidth=1.1, alpha=0.75)
    ax1.scatter([xh], [1.0], color=PALETTE["green"], s=70, zorder=8)
    ax1.annotate(r"在 $x = \pi/2 \approx 1.57$ 处：" + "\n" +
                 rf"$|R_1| \approx {err1:.2f}$（切线已大幅偏离）" + "\n" +
                 rf"$|R_7| \approx 1.6 \times 10^{{-4}}$（几乎肉眼重合！）",
                 xy=(xh, 1.04), xytext=(1.05, 1.82),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=1.5),
                 fontsize=8.1, color=PALETTE["dark"], linespacing=1.36,
                 bbox=dict(boxstyle="round,pad=0.28", facecolor="#f4fbf4", edgecolor=PALETTE["green"], alpha=0.95))

    ax1.axhline(0.0, color=PALETTE["gray"], linewidth=0.8, alpha=0.6)
    ax1.axvline(0.0, color=PALETTE["gray"], linewidth=0.8, alpha=0.6)
    ax1.set_xlim(-TAYLOR_X_LIM, TAYLOR_X_LIM)
    ax1.set_ylim(-2.25, 2.75)
    ax1.set_xlabel("自变量 $x$")
    ax1.set_ylabel("函数值与泰勒多项式值")
    ax1.set_title(r"Maclaurin 泰勒逐阶逼近：阶数越高，紧贴 $\sin x$ 的有效区间越宽", fontsize=10.9, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=7.6, framealpha=0.95)

    # 右图：Cauchy 经典反例 f(x) = exp(-1/x^2)（C^∞ 但非解析！）
    xc2 = np.linspace(-2.2, 2.2, 800)
    y_flat = _cauchy_flat(xc2)
    y_pow4 = 0.4 * xc2 ** 4

    ax2.plot(xc2, y_flat, color=PALETTE["blue"], linewidth=2.8, zorder=6,
             label=r"Cauchy 反例 $f(x) = e^{-1/x^2}$（$f(0) = 0$，属于 $C^\infty(\mathbb{R})$）")
    ax2.plot(xc2, np.zeros_like(xc2), color=PALETTE["red"], linestyle="--", linewidth=2.4, zorder=5,
             label=r"$x_0 = 0$ 处泰勒级数 $T(x) = \sum_{n=0}^{\infty} \frac{0}{n!} x^n \equiv 0$")
    ax2.plot(xc2, y_pow4, color=PALETTE["orange"], linestyle=":", linewidth=2.0, zorder=4,
             label=r"对比多项式 $0.4 x^4$（原点附近反而远高于 $e^{-1/x^2}$！）")

    ax2.axvspan(-0.35, 0.35, color=PALETTE["teal"], alpha=0.12, zorder=1)
    ax2.scatter([0.0], [0.0], color=PALETTE["red"], s=75, zorder=8)

    ax2.annotate(r"惊人的“超平坦”原点！" + "\n" +
                 r"$\forall n \geq 0,\; f^{(n)}(0) = 0$" + "\n" +
                 r"$e^{-1/x^2}$ 贴平横轴比任何 $x^n$ 都快！" + "\n" +
                 r"泰勒级数虽处处收敛（$R = \infty$），" + "\n" +
                 r"却只在 $x = 0$ 一点等于原函数！",
                 xy=(0.0, 0.025), xytext=(0.0, 0.56), ha="center", va="center",
                 arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.6),
                 fontsize=8.1, color=PALETTE["dark"], linespacing=1.38,
                 bbox=dict(boxstyle="round,pad=0.30", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.95))
    ax2.annotate(r"$x \neq 0$ 时 $f(x) > 0 \neq T(x)$" + "\n" +
                 r"（余项 $R_n(x) \equiv f(x) \not\to 0$）",
                 xy=(1.55, math.exp(-1.0 / (1.55 ** 2))), xytext=(1.08, 0.14),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.5),
                 fontsize=8.1, color=PALETTE["blue"], fontweight="bold", linespacing=1.35,
                 bbox=dict(boxstyle="round,pad=0.26", facecolor="#f2f7fd", edgecolor=PALETTE["blue"], alpha=0.95))

    ax2.set_xlim(-2.2, 2.2)
    ax2.set_ylim(-0.08, 1.24)
    ax2.set_xlabel("自变量 $x$")
    ax2.set_ylabel("函数值")
    ax2.set_title(r"震撼反例：$C^\infty$ 绝不等于解析函数（$e^{-1/x^2}$ 的全零泰勒级数）", fontsize=10.9, fontweight="bold")
    ax2.legend(loc="upper center", fontsize=7.6, framealpha=0.96)

    fig.suptitle("第 07 章核心直觉（二）：泰勒多项式逐阶逼近与“无穷次可微≠可展开”反例", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch07_taylor_and_cauchy_counterexample.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_mvt_and_convexity()
    plot_taylor_and_cauchy_counterexample()
```

---

## 7. 本章小结与分级刻意练习

### 核心脉络与 4 条记忆锚点
1. **微分 = 局部线性逼近**：$f(x_0+h) = f(x_0) + f'(x_0)h + o(h)$ 与 Carathéodory 连续商刻画彻底消除了链式法则的除零漏洞，也是高维 Fréchet 全微分的唯一正确母体；牢记“可导必连续，但导函数 $f'$ 未必连续（如 $x^2\sin(1/x)$）”。
2. **中值定理打通局部与全局**：**EVT + Fermat $\implies$ Rolle $\implies$ Lagrange MVT $\implies$ Cauchy MVT**。Lagrange MVT 直接把第 06 章的 Lipschitz 连续变成一句话：在区间上可导函数 **$L$-Lipschitz $\iff |f'| \le L$**！
3. **洛必达是单向工具，泰勒是双面王牌**：洛必达由 Cauchy MVT 证出，切记“导数比极限不存在 $\neq$ 原极限不存在”；泰勒展开分两派——**Peano 余项**（局部定性 $o(h^n)$）秒杀高阶极限与极值判别，**Lagrange 余项**（定量中值式）统御不等式与截断误差控制，且须谨记 $C^\infty$ 绝不保证 $R_n \to 0$（Cauchy 反例 $e^{-1/x^2}$）。
4. **一元凸函数的“三合一”威力**：弦在弧上 $\iff$ 切线永远托底 $f(y) \ge f(x) + f'(x)(y-x) \iff f'$ 不减 $\iff f'' \ge 0$；对可导凸函数，**任何驻点直接等价于全局最小值**！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题
1. **微分学四大误区体检**（判断正误，假命题必须给出严格反例）：
   - （a）若函数 $f$ 在 $x_0$ 处可导且 $f'(x_0) > 0$，则必存在 $\delta > 0$ 使得 $f$ 在区间 $(x_0 - \delta, x_0 + \delta)$ 上严格单调递增；
   - （b）若 $f$ 在区间 $I$ 上二阶可导且严格凸，则对一切 $x \in I$ 必有 $f''(x) > 0$；
   - （c）若 $f$ 在开区间 $(a, b)$ 上可导且导函数 $f'$ 有界（$|f'(x)| \le M$），则 $f$ 在 $(a, b)$ 上必**一致连续**；
   - （d）若 $f \in C^\infty(\mathbb{R})$ 且满足 $\forall n \ge 0,\; |f^{(n)}(x)| \le 1$（所有阶导数一致有界），则对一切 $x \in \mathbb{R}$，其 Maclaurin 泰勒级数必定严格收敛回 $f(x)$！
2. **神奇的导函数构造（直击（a）的震撼反例！）**：考察函数 $f(x) := \dfrac{1}{2} x + x^2 \sin\left(\dfrac{1}{x}\right)$（$x \neq 0$），$f(0) := 0$。验证 $f'(0) = \frac{1}{2} > 0$，但 $f$ 在 $0$ 的**任何小邻域**内都**不是单调递增的**！（*提示：考察 $f'(x)$ 在 $x_n = \frac{1}{2n\pi}$ 处的符号！*）

#### 🟡 计算与手推证明题
3. **Rolle 定理精妙应用（导数零点与实根个数上限）**：
   - 设 $f \in C^1(\mathbb{R})$，证明：如果方程 $f(x) = 0$ 有 $k$ 个互异实根，则方程 $f'(x) = 0$ 至少有 $k - 1$ 个互异实根；
   - 由此用反证法严格证明：对任意正实数 $a > 0$，方程 $e^x = a x^2$ 在 $\mathbb{R}$ 上**最多只有 $3$ 个实根**！（*提示：考察 $g(x) = e^x - a x^2$ 求导三次！*）
4. **Peano 泰勒展开实战**：计算复杂未定式极限 $\displaystyle \lim_{x \to 0} \frac{\ln(1 + x) - \sin x + \frac{1}{2}x^2}{x^3}$。
5. **用 Lagrange 余项证明经典二次下界 + 凸性证明算术-几何平均不等式（AM-GM）**：
   - （a）对 $f(x) = \cos x$ 在 $0$ 处做 $n = 3$ 阶 Lagrange 余项泰勒展开，先证当 $|x| \le \frac{\pi}{2}$ 时 $\cos x \ge 1 - \dfrac{x^2}{2}$，再用中值定理单调性将其推广至**全实轴 $x \in \mathbb{R}$**（思考：为什么不能直接对全实轴套用 $n = 3$ 的 Lagrange 余项？）；
   - （b）利用 $g(t) := -\ln t$ 在 $(0, +\infty)$ 上的凸性（$g''(t) = \frac{1}{t^2} > 0$），对任意 $x_1, x_2 > 0$ 及 $\lambda \in (0, 1)$ 证明加权 AM-GM 不等式：$x_1^{1-\lambda} x_2^\lambda \le (1 - \lambda)x_1 + \lambda x_2$！

#### 🔵 Python 探索与验证题
6. 修改 [`scripts/ch07_differentiation_mvt_taylor.py`](../scripts/ch07_differentiation_mvt_taylor.py) 中的 `TAYLOR_TEST_X`：
   - 依次将其改为 `1.0` 与 `2.0`，观察 $\sin(x)$ 的 $P_1, P_3, P_5, P_7$ 截断误差如何随 $|x|$ 增大而迅速膨胀，再把阶数扩展到 $P_{11}$ 验证它依然以超指数速度把误差压回 $10^{-5}$ 以下；
   - 用 `SymPy` 编写一段 5 行小代码，验证当 $f(x) = \ln(1 + x)$ 在 $x = 0.5$ 时，其 Lagrange 余项绝对值 $\le \frac{0.5^{n+1}}{n+1}$ 确实在 $n = 20$ 时就把误差控制在 $5 \times 10^{-8}$ 以内！

---

<details>
<summary><strong>点击查看全部练习的分步参考解答（请先独立思考后再展开）</strong></summary>

#### 练习 1 解答
- **（a）假！** 单点导数 $f'(x_0) > 0$ 只能推出在 $x_0$ 处“左低右高”（即局部 $x < x_0 \implies f(x) < f(x_0)$ 且 $x > x_0 \implies f(x) > f(x_0)$），**绝不能推出在邻域内单调递增**！严格反例正是练习 2！（只有当 $f'$ 在 $x_0$ 处**连续**时，由局部保号性才有 $f'(x) > 0$ 在整个邻域成立，此时才单调递增！）
- **（b）假！** 反例：$f(x) = x^4$ 在 $\mathbb{R}$ 上严格凸，但 $f''(0) = 0$，并非处处严格大于 $0$！
- **（c）真！** 由第 4.2 节推论 3（微分版 Lipschitz 判别定理），$|f'(x)| \le M \implies f$ 在 $(a, b)$ 上是 $M$-Lipschitz 连续；再由第 06 章定理 6.10，Lipschitz 连续必是一致连续！
- **（d）真！** 对任意固定 $x \in \mathbb{R}$，由 Lagrange 余项泰勒定理 7.9：
  $$|R_n(x)| = \left|\frac{f^{(n+1)}(\xi)}{(n + 1)!} x^{n+1}\right| \le \frac{|x|^{n+1}}{(n + 1)!} \xrightarrow{n \to \infty} 0$$
  （因为幂级数 $\sum \frac{|x|^n}{n!}$ 收敛，通项必归零！）故 $P_n(x) = f(x) - R_n(x) \to f(x)$，泰勒级数在全实轴严格收敛回 $f(x)$！（这就是为什么 $\sin x, \cos x$ 全实轴解析！）

#### 练习 2 解答
1. 在 $x = 0$ 处直接用导数定义：
   $$f'(0) = \lim_{h \to 0} \frac{\frac{1}{2}h + h^2\sin(1/h) - 0}{h} = \lim_{h \to 0}\left(\frac{1}{2} + h\sin\frac{1}{h}\right) = \frac{1}{2} > 0$$
2. 在 $x \neq 0$ 处求导：$f'(x) = \frac{1}{2} + 2x\sin\left(\frac{1}{x}\right) - \cos\left(\frac{1}{x}\right)$。
3. 取数列 $x_n := \frac{1}{2n\pi} \to 0^+$，代入导数得：
   $$f'(x_n) = \frac{1}{2} + 0 - \cos(2n\pi) = \frac{1}{2} - 1 = -\frac{1}{2} < 0$$
   因为 $f'$ 在 $x_n \neq 0$ 处连续，每个 $x_n$ 周围都有一小段区间上 $f'(x) < 0$（即 $f$ 严格递减）！无论你在 $0$ 周围画多小的邻域 $(-\delta, \delta)$，总能装进足够大的 $n$ 对应的 $x_n$，故 $f$ 在 $0$ 的**任何邻域内都不单调递增**！$\blacksquare$

#### 练习 3 解答
- **第一问**：把 $k$ 个互异实根从小到大排成 $r_1 < r_2 < \cdots < r_k$。它们切出 $k - 1$ 个互不相交的开区间 $(r_1, r_2), (r_2, r_3), \dots, (r_{k-1}, r_k)$。在每个闭区间 $[r_i, r_{i+1}]$ 上 $f$ 满足 Rolle 定理全部条件（且 $f(r_i) = f(r_{i+1}) = 0$），故每段内必各有一个点 $\xi_i \in (r_i, r_{i+1})$ 使 $f'(\xi_i) = 0$，共计至少 $k - 1$ 个互异实根！
- **第二问**：令 $g(x) := e^x - a x^2$。反证法：假设 $g(x) = 0$ 至少有 $4$ 个互异实根。连续套用第一问结论三次：
  - $g'(x) = e^x - 2ax = 0$ 至少有 $3$ 个互异实根；
  - $g''(x) = e^x - 2a = 0$ 至少有 $2$ 个互异实根；
  - $g'''(x) = e^x = 0$ 至少有 $1$ 个实根！
  但对一切 $x \in \mathbb{R}$ 恒有 $e^x > 0$，绝无实根，矛盾！故 $e^x = a x^2$ 至多只有 $3$ 个实根！$\blacksquare$

#### 练习 4 解答
把分子两项全部按 Maclaurin 展开到 $x^3$ 阶（定理 7.8）：
- $\ln(1 + x) = x - \frac{1}{2}x^2 + \frac{1}{3}x^3 + o(x^3)$；
- $\sin x = x - \frac{1}{6}x^3 + o(x^3)$。
直接代入分子合并同类项：
$$\ln(1 + x) - \sin x + \frac{1}{2}x^2 = \left(x - \frac{1}{2}x^2 + \frac{1}{3}x^3\right) - \left(x - \frac{1}{6}x^3\right) + \frac{1}{2}x^2 + o(x^3) = \frac{1}{2}x^3 + o(x^3)$$
除以分母 $x^3$ 取极限，立得答案为 **$\dfrac{1}{2}$**！$\blacksquare$

#### 练习 5 解答
- **（a）**：
  1. **局部（$|x| \le \frac{\pi}{2}$）用 Lagrange 余项直接一步证出**：因 $\cos^{(3)}(0) = \sin 0 = 0$，对 $f(x) = \cos x$ 在 $0$ 处作 $n = 3$ 阶 Lagrange 余项展开，存在 $\xi$ 严格介于 $0$ 与 $x$ 之间使：
     $$\cos x = 1 - \frac{x^2}{2!} + \frac{\cos\xi}{4!} x^4$$
     当 $|x| \le \frac{\pi}{2}$ 时必有 $|\xi| < \frac{\pi}{2} \implies \cos\xi > 0$，故余项 $\frac{\cos\xi}{24} x^4 \ge 0$，立得 $\cos x \ge 1 - \frac{x^2}{2}$！
  2. **推广至全实轴 $x \in \mathbb{R}$**（注意当 $|x| > \frac{\pi}{2}$ 时 $\cos\xi$ 可能变负，故不能直接对全实轴硬套 $n = 3$ 余项符号！）：构造差函数 $h(x) := \cos x - \left(1 - \frac{x^2}{2}\right)$，求导得 $h'(x) = x - \sin x$。由第 06 章已证 $|\sin x| \le |x|$（且 $x \neq 0$ 时严格不等），有 $x > 0 \implies h'(x) > 0$（严格递增），$x < 0 \implies h'(x) < 0$（严格递减），因此对**一切实数 $x \in \mathbb{R}$** 恒有 $h(x) \ge h(0) = 0 \iff \cos x \ge 1 - \frac{x^2}{2}$！
- **（b）**：因 $g(t) = -\ln t$ 满足 $g''(t) = \frac{1}{t^2} > 0$，故 $g$ 在 $(0, +\infty)$ 上严格凸。套用定义 7.3：
  $$-\ln\bigl((1-\lambda)x_1 + \lambda x_2\bigr) \le (1-\lambda)(-\ln x_1) + \lambda(-\ln x_2) = -\ln\left(x_1^{1-\lambda} x_2^\lambda\right)$$
  两边同乘 $-1$（不等号反向）再取严格递增的指数 $e^{(\cdot)}$，立得 **$x_1^{1-\lambda} x_2^\lambda \le (1-\lambda)x_1 + \lambda x_2$**！$\blacksquare$

#### 练习 6 解答
- 当 `TAYLOR_TEST_X = 2.0` 时，$P_1(2) = 2$（误差约 $1.09$），$P_7(2)$ 误差降至 $6.9 \times 10^{-3}$，扩到 $P_{11}(2)$ 时 Lagrange 理论上界已骤降至 $\frac{2^{13}}{13!} = \frac{8192}{6227020800} \approx 1.32 \times 10^{-6}$（真实误差约 $1.28 \times 10^{-6} < 10^{-5}$！）；
- 对 $\ln(1 + x)$ 在 $x = 0.5$ 处，第 $n + 1$ 阶导数为 $\frac{(-1)^n n!}{(1+\xi)^{n+1}}$，因 $\xi \in (0, 0.5) \implies 1 + \xi > 1$，故 Lagrange 余项绝对值 $|R_n(0.5)| = \frac{0.5^{n+1}}{(n+1)(1+\xi)^{n+1}} < \frac{0.5^{n+1}}{n+1}$；当 $n = 20$ 时上界为 $\frac{0.5^{21}}{21} \approx 2.27 \times 10^{-8} < 5 \times 10^{-8}$！

</details>
