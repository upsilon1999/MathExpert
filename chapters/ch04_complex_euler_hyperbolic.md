# 第 04 章：复数代数、欧拉公式与三角/双曲函数

> **第 1 卷 · 数学语言、逻辑与离散基础（4 / 4 · 第 1 卷收官章）**

---

## 1. 章节导读与知识坐标

- **前置依赖**：[第 01 章：数理逻辑、证明方法与集合论语言](./ch01_logic_proofs_sets.md)（数学归纳法、反证法）、[第 02 章：映射、函数、实数完备性与上下确界](./ch02_maps_reals_sup_inf.md)（域公理与序公理、双射与逆映射、绝对值与三角不等式）以及 [第 03 章：求和、连乘、渐近分析与组合计数](./ch03_sums_asymptotics_combinatorics.md)（等比求和公式与二项式定理）。
- **本章核心问题**：
  1. 虚数单位 $i = \sqrt{-1}$ 真的只是数学家为了解 $x^2 + 1 = 0$ 而硬编出来的“幽灵”吗？如果我们把数域从一维实轴 $\mathbb{R}$ 拓展到二维复平面 $\mathbb{C}$，到底得到了哪些惊人的代数与几何馈赠（比如“乘法即旋转缩放”），又付出了什么代价（为什么复数不能比大小）？
  2. 为什么被誉为数学皇冠明珠的**欧拉公式 $e^{i\theta} = \cos\theta + i\sin\theta$** 能够把指数、三角、旋转、振动和正多边形对称性统一在同一行公式里？它又是怎样把一大堆令人头疼的高中三角恒等式和傅里叶变换底层公式降维成小学生幂运算的？
  3. 论文里频繁现身的**双曲函数（$\sinh, \cosh, \tanh$）** 与**反双曲函数**，为什么名字里都带着“双曲”二字，又和圆三角函数（$\sin, \cos, \tan$）在复平面上存在怎样令人拍案叫绝的统一桥梁？
- **本章知识清单**：
  - 复数域 $\mathbb{C}$ 的严格构造、代数运算法则，以及**复数域不能成为有序域**的严格反证；
  - 复平面（Argand 平面）、实部/虚部、共轭运算 $\bar{z}$、模 $|z|$、辐角 $\arg(z)$ 与主辐角 $\mathrm{Arg}(z) \in (-\pi, \pi]$、**复数三角不等式与平行四边形恒等式**；
  - 极坐标表示、**复数乘法 = 旋转 + 缩放**的几何定理、**欧拉公式 $e^{i\theta} = \cos\theta + i\sin\theta$**（微分运动视角 + 幂级数视角预告）、欧拉恒等式 $e^{i\pi} + 1 = 0$、三角函数的欧拉逆表示与复幂多值性陷阱；
  - **De Moivre 定理**（全整数归纳证明）、一般复数开 $n$ 次方、**$n$ 次单位根正多边形与单位根正交求和律** $\sum_{j=0}^{n-1} (\omega_n^k)^j = n\,\mathbf{1}_{n\mid k}$、代数基本定理与实系数多项式共轭复根成对定理；
  - **双曲函数（$\sinh, \cosh, \tanh$）** 的指数偶奇分解、**单位圆 vs 等轴双曲线等面积扇形**严格推导、核心恒等式与导数、**复平面统一桥梁（Osborn 法则本质）**，以及**反双曲函数（$\mathrm{arsinh}, \mathrm{arcosh}, \mathrm{artanh}$）** 的精确对数闭式推导。

---

## 2. 从已知出发：把“怪异的虚数”拉回最自然的几何世界

在高中数学课上，复数常常只占短短几页：告诉你“规定 $i^2 = -1$”，然后练习 $(a+bi)(c+di)$ 的展开与分母实数化。很多同学读完以后依然满腹狐疑：现实世界里根本没有平方等于 $-1$ 的数，为什么高阶数学、傅里叶分析（第 6 卷）、矩阵特征值（第 3 卷）和概率特征函数 $\varphi_X(t) = \mathbb{E}[e^{itX}]$（第 8 卷）却处处离不开复数？

把视角从“一维数轴上的拉伸”切换成“二维平面上的旋转”，一切瞬间豁然开朗：

1. **一维实数乘法的局限**：在实数轴上，乘以 $-1$ 相当于把箭头**掉头旋转 $180^\circ$**。既然可以一步转 $180^\circ$，那“**只转一半——逆时针旋转 $90^\circ$**”对应哪个操作呢？连做两次“逆转 $90^\circ$”恰好就是掉头 $180^\circ$（即乘以 $-1$）！于是，**虚数单位 $i$ 根本不是什么虚无缥缈的幽灵，它就是二维平面上极其朴素的“逆时针旋转 $90^\circ$ 算子”**！
2. **告别死记硬背的三角恒等式**：高中背得焦头烂额的 $\cos(\alpha+\beta)$、$\sin(3\theta)$、积化和差、降幂公式，只要写进欧拉公式 $e^{i\theta} = \cos\theta + i\sin\theta$，全部坍缩成一句初中指数律 $e^{i\alpha}e^{i\beta} = e^{i(\alpha+\beta)}$！
3. **打通三角函数与双曲函数的任督二脉**：在实数轴上，$\cos x$ 永远上下震荡，而 $\cosh x = \frac{e^x + e^{-x}}{2}$ 一路指数狂飙，看起来风马牛不相及。但只要允许自变量走进复平面，你会震惊地发现：**$\cos(ix) = \cosh x$**——它们只是同一个复指数函数分别沿“虚轴”和“实轴”切出的两个截面！

---

## 3. 核心直觉与几何图像

### 直觉 1：复数乘法 = 旋转 + 缩放，乘以 $i$ = 逆时针旋转 $90^\circ$
把任意非零复数 $z = a + bi$ 看作二维平面（实轴为横轴、虚轴为纵轴）上从原点出发的箭头：它的长度是**模** $r = |z|$，它与正实轴的夹角是**辐角** $\theta = \arg(z)$。
- 复数**加法** $z_1 + z_2$ 就是熟悉的向量平行四边形首尾相加；
- 复数**乘法** $z_1 z_2$ 则施展了一套优雅的刚体缩放舞：**把两个箭头的长度相乘（$|z_1||z_2|$），把它们的角度相加（$\theta_1 + \theta_2$）**（见图 1 左图）！
- 特别地，$i$ 站在虚轴正上方，模长 $1$、角度 $90^\circ$。所以任何复数乘以 $i$，长度分毫不变，仅仅**逆时针干脆利落地转过 $90^\circ$**！连乘两次 $i$ 就是转 $180^\circ$，自然回到相反数 $-z$（即 $i^2 = -1$）。

### 直觉 2：为什么 $e^{i\theta}$ 会精确画出单位圆？
回忆指数函数的灵魂性质：$(e^{kt})' = k\, e^{kt}$。
- 当系数 $k = 1$（实数）时，点 $x(t) = e^t$ 的速度 $x'(t) = x(t)$ **与位置同向**，于是它沿着实轴不断自我加速狂奔；
- 当系数 $k = i$（虚数）时，点 $z(\theta) = e^{i\theta}$ 的速度向量 $z'(\theta) = i\, z(\theta)$ 永远是当前位置向量**逆时针旋转 $90^\circ$** 的方向！
在物理学与几何学里，一个从 $(1, 0)$ 出发的质点，如果它的速度方向**时刻严格垂直于半径**且速率恒为 $1$，它还能走到哪去？**它只能以单位速率沿着半径为 $1$ 的单位圆逆时针做匀速圆周运动**！经过弧度 $\theta$ 后，它的横纵坐标必然精准落在 $(\cos\theta, \sin\theta)$——这就是欧拉公式 $e^{i\theta} = \cos\theta + i\sin\theta$ 最摄人心魄的几何真相！

### 直觉 3：圆三角 vs 双曲函数——两块“面积完全相等”的扇形
为什么 $\cosh t, \sinh t$ 名字里非要带“双曲（Hyperbolic）”？看看图 2 左图：
- 在**单位圆** $x^2 + y^2 = 1$ 上，从 $(1, 0)$ 扫到点 $(\cos t_0, \sin t_0)$，原点与弧段围出的蓝色圆扇形面积恰好是 **$\frac{t_0}{2}$**；
- 在**单位等轴双曲线** $x^2 - y^2 = 1$ 的右支上，从 $(1, 0)$ 扫到点 $(\cosh t_0, \sinh t_0)$，原点与双曲线弧围出的橙色双曲扇形面积**同样严格等于 $\frac{t_0}{2}$**！
两者在几何定义上是如出一辙的孪生兄弟：一个以圆扇形面积为参数，另一个以双曲扇形面积为参数！

---

## 4. 严谨定义、核心定理与无跳步推导

### 4.1 复数域 $\mathbb{C}$ 的严格构造与不可排序定理

为了彻底消除“$i = \sqrt{-1}$ 是拍脑袋发明的”这种逻辑不安，现代数学用早已扎实建好的实数对 $\mathbb{R}^2$（第 01 章笛卡尔积与第 02 章实数公理）来严格构造复数域。

**定义 4.1（复数域 $\mathbb{C}$ 的构造性定义）**
在二维有序实数对集合 $\mathbb{C} := \mathbb{R} \times \mathbb{R} = \{(a, b) \mid a, b \in \mathbb{R}\}$ 上定义加法与乘法：
$$(a, b) + (c, d) := (a + c,\; b + d)$$
$$(a, b) \cdot (c, d) := (ac - bd,\; ad + bc)$$
易直接逐条验证 $(\mathbb{C}, +, \cdot)$ 满足第 02 章的全部**域公理**：
- 加法单位元为 $(0, 0)$，乘法单位元为 $(1, 0)$；
- 对任意非零复数 $(a, b) \neq (0, 0)$，因 $a, b \in \mathbb{R}$ 不全为零，故 $a^2 + b^2 > 0$，其**乘法逆元**显式存在：
  $$(a, b)^{-1} = \left(\frac{a}{a^2 + b^2},\; \frac{-b}{a^2 + b^2}\right)$$
  直接相乘验证：$(a, b) \cdot \left(\frac{a}{a^2+b^2}, \frac{-b}{a^2+b^2}\right) = \left(\frac{a^2+b^2}{a^2+b^2},\; \frac{-ab+ba}{a^2+b^2}\right) = (1, 0)$！
- 把形如 $(a, 0)$ 的元素自然等同于实数 $a \in \mathbb{R}$，并记**虚数单位（Imaginary Unit）** $i := (0, 1)$。于是：
  $$i^2 = (0, 1)\cdot(0, 1) = (0\cdot 0 - 1\cdot 1,\; 0\cdot 1 + 1\cdot 0) = (-1, 0) = -1$$
  且任意复数 $(a, b) = (a, 0) + (b, 0)\cdot(0, 1)$ 唯一地写成标准代数形式 **$z = a + bi$**（$a, b \in \mathbb{R}$）。

> **实数到复数的唯一代价**：我们得到了解开一切代数方程的超能力，却失去了一件事——**“比大小”的相容全序**！

**定理 4.1（复数域 $\mathbb{C}$ 不可成为有序域）**
在复数域 $\mathbb{C}$ 上，**不存在**任何与复数加法和乘法相容的全序关系 $\le$（即无法满足第 02 章 §4.3 的序公理）。

**完整无跳步反证法**：
1. 假设 $\mathbb{C}$ 上存在满足序公理的全序关系 $\le$（注意在任何有序域中，对任意 $w \neq 0$ 必有 $w^2 > 0$：若 $w > 0$ 两边同乘 $w$ 得 $w^2 > 0$；若 $w < 0$ 则 $-w > 0$，两正数相乘 $(-w)(-w) = w^2 > 0$。特别地，$1 = 1^2 > 0$，从而 $-1 < 0$）。
2. 因为虚数单位 $i \neq 0$，由上述性质立得 $i^2 > 0$。
3. 但 $i^2 = -1$，于是推出 $-1 > 0$，与第 1 步已证的 $-1 < 0$ 产生直接矛盾！
4. 故 $\mathbb{C}$ 上不可能存在任何与域运算相容的全序关系。$\blacksquare$

> ⚠️ **易错陷阱 1**：在论文和证明中，**永远不要写 $z_1 < z_2$ 或 $i > 0$**（除非先显式确认它们都是实数）！复数之间只能比较它们的**模（实数）**，如 $|z_1| < |z_2|$，或者分别比较实部/虚部！

---

### 4.2 复平面、共轭、模与复数几何不等式

**定义 4.2（实部、虚部、共轭、模与辐角）**
设复数 $z = a + bi$（$a, b \in \mathbb{R}$）：
- **实部（Real Part）**：$\mathrm{Re}(z) := a \in \mathbb{R}$；**虚部（Imaginary Part）**：$\mathrm{Im}(z) := b \in \mathbb{R}$（注意：**虚部是实数 $b$，不含 $i$**！）；
- **复共轭（Complex Conjugate）**：$\bar{z} := a - bi$（在矩阵论和量子/泛函文献中也常记作 $z^*$）；几何上是把点 $(a, b)$ **沿实轴做镜像翻转**（见图 1 左图）；
- **模（Modulus / Absolute Value）**：$|z| := \sqrt{a^2 + b^2} \in \mathbb{R}_+$（即点 $(a, b)$ 到原点的欧氏距离）；
- **辐角（Argument）与主辐角（Principal Argument）**：对非零复数 $z \neq 0$，满足 $\cos\theta = \frac{a}{|z|}$ 且 $\sin\theta = \frac{b}{|z|}$ 的任意实数 $\theta$ 称为 $z$ 的一个**辐角**，记作 $\arg(z)$（它有无穷多值，彼此相差 $2\pi k,\; k \in \mathbb{Z}$）；其中落在半开区间 **$(-\pi, \pi]$** 内的唯一值称为**主辐角**，记作 $\mathrm{Arg}(z) \in (-\pi, \pi]$。

> ⚠️ **易错陷阱 2：千万别直接用 $\arctan(b/a)$ 算主辐角 $\mathrm{Arg}(a+bi)$！**
> 因为 $\arctan$ 的值域仅限于 $(-\frac{\pi}{2}, \frac{\pi}{2})$（第一、四象限），如果点落在第二或第三象限（$a < 0$），$\arctan(b/a)$ 会给你差整整 $\pi$（$180^\circ$）的相反方向！
> 精确的分象限公式就是数值计算中无处不在的双参数反正切函数 $\mathrm{atan2}(b, a)$：
> $$\mathrm{Arg}(a + bi) = \mathrm{atan2}(b, a) = \begin{cases} \arctan(b/a), & a > 0, \\ \arctan(b/a) + \pi, & a < 0,\; b \ge 0, \\ \arctan(b/a) - \pi, & a < 0,\; b < 0, \\ +\pi/2, & a = 0,\; b > 0, \\ -\pi/2, & a = 0,\; b < 0. \end{cases}$$

**定理 4.2（共轭与模的核心性质、复数三角不等式与平行四边形恒等式）**
对任意复数 $z, z_1, z_2 \in \mathbb{C}$：
1. **共轭基本律**：$\overline{\bar{z}} = z$；$\mathrm{Re}(z) = \frac{z + \bar{z}}{2}$；$\mathrm{Im}(z) = \frac{z - \bar{z}}{2i}$；$z \in \mathbb{R} \iff \bar{z} = z$；
2. **共轭保四则运算**：$\overline{z_1 + z_2} = \bar{z}_1 + \bar{z}_2$，$\overline{z_1 z_2} = \bar{z}_1 \bar{z}_2$，当 $z_2 \neq 0$ 时 $\overline{(z_1 / z_2)} = \bar{z}_1 / \bar{z}_2$；
3. **模与共轭的黄金联结**：$z\bar{z} = |z|^2$，由此得非零复数倒数（分母实数化）公式 $z^{-1} = \dfrac{\bar{z}}{|z|^2}$；
4. **模的乘法性与实部压制**：$|z_1 z_2| = |z_1|\,|z_2|$；$|\mathrm{Re}(z)| \le |z|$ 且 $|\mathrm{Im}(z)| \le |z|$；
5. **复数三角不等式与反三角不等式**：
   $$|z_1 + z_2| \le |z_1| + |z_2|, \qquad \bigl||z_1| - |z_2|\bigr| \le |z_1 - z_2|$$
   其中三角不等式等号成立 $\iff z_1 \bar{z}_2 \in \mathbb{R}_+$（即 $z_1, z_2$ 中至少一个为零，或二者在复平面上同向共线）；
6. **平行四边形恒等式（Parallelogram Law）**：
   $$|z_1 + z_2|^2 + |z_1 - z_2|^2 = 2\bigl(|z_1|^2 + |z_2|^2\bigr)$$

**关键性质的完整无跳步证明**：
- **证（2）中的 $\overline{z_1 z_2} = \bar{z}_1\bar{z}_2$**：设 $z_1 = a+bi,\; z_2 = c+di$（$a,b,c,d \in \mathbb{R}$）。
  - 左边：$\overline{z_1 z_2} = \overline{(ac - bd) + (ad + bc)i} = (ac - bd) - (ad + bc)i$；
  - 右边：$\bar{z}_1 \bar{z}_2 = (a - bi)(c - di) = (ac - bd) + (-ad - bc)i = (ac - bd) - (ad + bc)i$，两边完全一致！
- **证（4）模的乘法性**：利用（2）与（3），一行极简无根号证明：
  $$|z_1 z_2|^2 = (z_1 z_2)\overline{(z_1 z_2)} = (z_1 z_2)(\bar{z}_1 \bar{z}_2) = (z_1 \bar{z}_1)(z_2 \bar{z}_2) = |z_1|^2 |z_2|^2$$
  因两边均非负，开平方即得 $|z_1 z_2| = |z_1|\,|z_2|$！
- **证（5）复数三角不等式及取等条件**：利用 $|w|^2 = w\bar{w}$ 展开 $|z_1 + z_2|^2$：
  $$\begin{aligned}
  |z_1 + z_2|^2
  &= (z_1 + z_2)\overline{(z_1 + z_2)} = (z_1 + z_2)(\bar{z}_1 + \bar{z}_2) && \text{（共轭保加法）} \\
  &= z_1\bar{z}_1 + z_1\bar{z}_2 + z_2\bar{z}_1 + z_2\bar{z}_2 && \text{（乘法分配律）} \\
  &= |z_1|^2 + \bigl(z_1\bar{z}_2 + \overline{z_1\bar{z}_2}\bigr) + |z_2|^2 && \text{（因 } \overline{z_1\bar{z}_2} = \bar{z}_1 z_2 = z_2\bar{z}_1\text{）} \\
  &= |z_1|^2 + 2\,\mathrm{Re}(z_1\bar{z}_2) + |z_2|^2 && \text{（性质（1）：} w + \bar{w} = 2\mathrm{Re}(w)\text{）} \\
  &\le |z_1|^2 + 2|z_1\bar{z}_2| + |z_2|^2 && \text{（性质（4）：} \mathrm{Re}(w) \le |w|\text{）} \\
  &= |z_1|^2 + 2|z_1|\,|z_2| + |z_2|^2 = \bigl(|z_1| + |z_2|\bigr)^2 && \text{（} |\bar{z}_2| = |z_2| \text{ 与模乘法性）}
  \end{aligned}$$
  两边非负开平方即得 $|z_1 + z_2| \le |z_1| + |z_2|$！而且上述推导中唯一的不等号是 $\mathrm{Re}(w) \le |w|$（$w = z_1\bar{z}_2$），它取等当且仅当 $\mathrm{Im}(w) = 0$ 且 $\mathrm{Re}(w) \ge 0$，即 **$z_1\bar{z}_2 \in \mathbb{R}_+$**！（反三角不等式完全套用第 02 章定理 2.14（3）的对称拆法 $|z_1| = |(z_1-z_2)+z_2| \le |z_1-z_2|+|z_2|$ 一步即得！）
- **证（6）平行四边形恒等式**：把上面展开的 $|z_1 + z_2|^2 = |z_1|^2 + 2\mathrm{Re}(z_1\bar{z}_2) + |z_2|^2$ 与把 $z_2$ 换为 $-z_2$ 得到的 $|z_1 - z_2|^2 = |z_1|^2 - 2\mathrm{Re}(z_1\bar{z}_2) + |z_2|^2$ 直接相加，交叉项 $\pm 2\mathrm{Re}(z_1\bar{z}_2)$ 完美抵消，立得：
  $$|z_1 + z_2|^2 + |z_1 - z_2|^2 = 2\bigl(|z_1|^2 + |z_2|^2\bigr) \quad \blacksquare$$
  *(几何意义：以 $z_1, z_2$ 为邻边的平行四边形，两条对角线的平方和恰好等于四条边的平方和！第 14 章内积空间中它还会原封不动重现！)*

---

### 4.3 极坐标、复数乘法的旋转本质与欧拉公式

对任意非零复数 $z = a + bi$，记 $r = |z| > 0,\; \theta = \arg(z)$，则 $a = r\cos\theta,\; b = r\sin\theta$，得到**三角极坐标形式**：
$$z = r(\cos\theta + i\sin\theta)$$

先用纯代数验证两个极坐标复数相乘会发生什么！设 $z_1 = r_1(\cos\theta_1 + i\sin\theta_1),\; z_2 = r_2(\cos\theta_2 + i\sin\theta_2)$：
$$\begin{aligned}
z_1 z_2
&= r_1 r_2 \bigl[(\cos\theta_1\cos\theta_2 - \sin\theta_1\sin\theta_2) + i(\sin\theta_1\cos\theta_2 + \cos\theta_1\sin\theta_2)\bigr] \\
&= r_1 r_2 \bigl[\cos(\theta_1 + \theta_2) + i\sin(\theta_1 + \theta_2)\bigr] \qquad \text{（三角和角公式！）}
\end{aligned}$$
看！函数 $E(\theta) := \cos\theta + i\sin\theta$ 居然完美满足指数函数的核心灵魂方程：
$$E(\theta_1)\cdot E(\theta_2) = E(\theta_1 + \theta_2), \qquad E(0) = 1$$
而且对实变量 $\theta$ 求导试试？
$$E'(\theta) = -\sin\theta + i\cos\theta = i(\cos\theta + i\sin\theta) = i\,E(\theta)$$
这正是指数函数 $e^{i\theta}$ 独一无二的微分方程签名 $y' = iy,\; y(0) = 1$！

**定义 4.3（欧拉公式与一般复指数函数）**
对任意实数 $\theta \in \mathbb{R}$，**欧拉公式（Euler's Formula）**给出复单位圆指数表示：
$$e^{i\theta} := \cos\theta + i\sin\theta$$
一般地，对任意复数 $z = a + ib$（$a, b \in \mathbb{R}$），**复指数函数（Complex Exponential）**定义为：
$$e^{z} = e^{a + ib} := e^a (\cos b + i\sin b)$$

**定理 4.3（欧拉公式的严格自洽性、复指数律与三角函数逆表示）**
1. **微分验证（为什么必然是 $e^{i\theta}$ 而非别的底数？）**：若将 $e^{i\theta}$ 视为满足导数律 $\frac{d}{d\theta} e^{i\theta} = i e^{i\theta}$、$e^0 = 1$ 的唯一光滑函数，考察辅助函数 $g(\theta) := e^{-i\theta}(\cos\theta + i\sin\theta)$。由乘积求导法则：
   $$g'(\theta) = (-i e^{-i\theta})(\cos\theta + i\sin\theta) + e^{-i\theta}(-\sin\theta + i\cos\theta) = e^{-i\theta}\bigl[(-i\cos\theta + \sin\theta) + (-\sin\theta + i\cos\theta)\bigr] = 0$$
   导数恒为零说明 $g(\theta)$ 是常函数！代入 $\theta = 0$ 得 $g(\theta) \equiv g(0) = e^0(1 + 0) = 1$，两边同乘 $e^{i\theta}$ 即得 $e^{i\theta} = \cos\theta + i\sin\theta$！
   *(注：幂级数视角将在第 05 与 07 章严格闭环：当证明了 $e^z = \sum_{n=0}^\infty \frac{z^n}{n!}$ 在全复平面绝对收敛后，把 $z = i\theta$ 代入并按偶次项 $i^{2k} = (-1)^k$ 与奇次项 $i^{2k+1} = i(-1)^k$ 拆开，正好是 $\cos\theta + i\sin\theta$ 的泰勒级数！)*
2. **一般复指数乘法律**：对任意 $z_1 = a_1 + ib_1,\; z_2 = a_2 + ib_2 \in \mathbb{C}$，恒有
   $$e^{z_1} e^{z_2} = e^{a_1}e^{a_2}\bigl[\cos(b_1+b_2) + i\sin(b_1+b_2)\bigr] = e^{(a_1+a_2) + i(b_1+b_2)} = e^{z_1 + z_2}$$
   同时 $|e^{a + ib}| = e^a\sqrt{\cos^2 b + \sin^2 b} = e^a > 0$（复指数永不为零！），且 $\overline{e^{i\theta}} = e^{-i\theta}$。
3. **欧拉恒等式**：令 $\theta = \pi$，得联系数学五大基本常数 $e, i, \pi, 1, 0$ 的**欧拉恒等式**：
   $$e^{i\pi} + 1 = 0$$
4. **欧拉逆表示（把三角函数彻底代数化！）**：将 $e^{i\theta} = \cos\theta + i\sin\theta$ 与 $e^{-i\theta} = \cos\theta - i\sin\theta$ 相加、相减，立得：
   $$\cos\theta = \frac{e^{i\theta} + e^{-i\theta}}{2}, \qquad \sin\theta = \frac{e^{i\theta} - e^{-i\theta}}{2i}$$

> **威力一瞥：三行推翻死记硬背的三角积化和差！**
> 忘记 $\cos\alpha\cos\beta$ 怎么拆了？直接代入欧拉逆表示展开：
> $$\cos\alpha\cos\beta = \frac{e^{i\alpha} + e^{-i\alpha}}{2} \cdot \frac{e^{i\beta} + e^{-i\beta}}{2} = \frac{1}{4}\Bigl[\bigl(e^{i(\alpha+\beta)} + e^{-i(\alpha+\beta)}\bigr) + \bigl(e^{i(\alpha-\beta)} + e^{-i(\alpha-\beta)}\bigr)\Bigr] = \frac{\cos(\alpha+\beta) + \cos(\alpha-\beta)}{2}$$
> 零记忆负担、绝不会错符号！

> ⚠️ **易错陷阱 3：复指数的周期性与“假证明 $1 = e^{-2\pi}$”剖析！**
> 因为 $\cos(\theta + 2\pi k) = \cos\theta,\; \sin(\theta + 2\pi k) = \sin\theta$，复指数是**以 $2\pi i$ 为周期的周期函数**：$e^{z + 2\pi i k} = e^z$（$\forall k \in \mathbb{Z}$），因此复指数**不是单射**！
> 看看这个坑翻无数人的经典假证明：
> > “因为 $e^{2\pi i} = 1$，两边同时取 $i$ 次方得 $(e^{2\pi i})^i = 1^i = 1$，而左边 $= e^{2\pi i \cdot i} = e^{-2\pi}$，故 $e^{-2\pi} = 1$！”
>
> **漏洞在哪？** 指数结合律 $(a^b)^c = a^{bc}$ 在底数或指数为复数且 $c \notin \mathbb{Z}$ 时**根本不成立**！因为复幂定义为多值函数 $w^c := e^{c \ln w}$，而 $1$ 的复对数有无穷多支：$\ln 1 = 2\pi i k$（$k \in \mathbb{Z}$）！所以 $1^i = e^{i \cdot (2\pi i k)} = e^{-2\pi k}$ 本来就是一个包含 $\{ \dots, e^{2\pi}, 1, e^{-2\pi}, \dots \}$ 的无穷多值集合！等式左边取了 $k = 1$ 分支（$e^{-2\pi}$），右边偷换成了 $k = 0$ 分支（$1$），张冠李戴才酿出荒谬等式！

---

### 4.4 De Moivre 定理、$n$ 次单位根与代数基本定理

**定理 4.4（De Moivre 定理）**
对任意实数 $\theta \in \mathbb{R}$ 与任意**整数** $n \in \mathbb{Z}$（正、负、零皆可），恒有：
$$(\cos\theta + i\sin\theta)^n = \cos(n\theta) + i\sin(n\theta)$$
用欧拉记号即 $(e^{i\theta})^n = e^{in\theta}$（注意这里 $n$ 必须是**整数**，此时单值且严格成立！）。

**完整无跳步证明（衔接第 01 章数学归纳法！）**：
1. **情形 1（非负整数 $n \ge 0$）**：对 $n$ 使用弱数学归纳法：
   - **奠基步（$n = 0$）**：左边 $= (\cos\theta + i\sin\theta)^0 = 1$，右边 $= \cos 0 + i\sin 0 = 1$，成立。
   - **归纳假设**：设对整数 $k \ge 0$ 成立 $(\cos\theta + i\sin\theta)^k = \cos(k\theta) + i\sin(k\theta)$。
   - **归纳步（$n = k + 1$）**：
     $$\begin{aligned}
     (\cos\theta + i\sin\theta)^{k+1}
     &= (\cos\theta + i\sin\theta)^k (\cos\theta + i\sin\theta) \\
     &= \bigl(\cos(k\theta) + i\sin(k\theta)\bigr)(\cos\theta + i\sin\theta) && \text{（代入归纳假设）} \\
     &= \bigl[\cos(k\theta)\cos\theta - \sin(k\theta)\sin\theta\bigr] + i\bigl[\sin(k\theta)\cos\theta + \cos(k\theta)\sin\theta\bigr] \\
     &= \cos\bigl((k+1)\theta\bigr) + i\sin\bigl((k+1)\theta\bigr) && \text{（三角和角公式）}
     \end{aligned}$$
   故对一切 $n \ge 0$ 成立。
2. **情形 2（负整数 $n < 0$）**：记 $m := -n > 0$（正整数）。由情形 1 与复数倒数公式（定理 4.2（3））：
   $$\begin{aligned}
   (\cos\theta + i\sin\theta)^n
   &= \frac{1}{(\cos\theta + i\sin\theta)^m} = \frac{1}{\cos(m\theta) + i\sin(m\theta)} \\
   &= \frac{\cos(m\theta) - i\sin(m\theta)}{\cos^2(m\theta) + \sin^2(m\theta)} = \cos(m\theta) - i\sin(m\theta) && \text{（分母实数化，分母为 } 1\text{）} \\
   &= \cos(-m\theta) + i\sin(-m\theta) = \cos(n\theta) + i\sin(n\theta) && \text{（}\cos\text{ 偶、}\sin\text{ 奇）}\blacksquare
   \end{aligned}$$

**定理 4.5（一般复数开 $n$ 次方与 $n$ 次单位根）**
设 $n \in \mathbb{Z}_+$，非零复数 $w = r e^{i\varphi}$（$r = |w| > 0$）。方程 $z^n = w$ 在 $\mathbb{C}$ 中恰有 **$n$ 个互不相同的复根**：
$$z_k = r^{1/n} \exp\!\left(i\,\frac{\varphi + 2\pi k}{n}\right), \qquad k = 0, 1, 2, \dots, n - 1$$
特别地，当 $w = 1$（$r = 1, \varphi = 0$）时，方程 $z^n = 1$ 的 $n$ 个解称为 **$n$ 次单位根（$n$-th Roots of Unity）**。记**主 $n$ 次单位根（Primitive $n$-th Root of Unity）**为：
$$\omega_n := e^{i\frac{2\pi}{n}} = \cos\!\frac{2\pi}{n} + i\sin\!\frac{2\pi}{n}$$
则全部 $n$ 个单位根恰为它的前 $n$ 次幂：$\{1,\; \omega_n,\; \omega_n^2,\; \dots,\; \omega_n^{n-1}\}$，几何上恰好是单位圆内接**正 $n$ 边形的 $n$ 个顶点**（见图 1 右图）！

**完整无跳步证明**：
设 $z = \rho e^{i\theta}$（$\rho > 0$）满足 $z^n = w = r e^{i\varphi}$。由 De Moivre 定理，$z^n = \rho^n e^{in\theta}$。两非零复数相等当且仅当**模相等且辐角相差 $2\pi$ 的整数倍**：
$$\rho^n = r \iff \rho = r^{1/n}, \qquad n\theta = \varphi + 2\pi k \iff \theta = \frac{\varphi + 2\pi k}{n} \quad (k \in \mathbb{Z})$$
由带余除法，任意整数 $k$ 可唯一写作 $k = qn + r_0$（$0 \le r_0 \le n - 1$），于是 $\frac{\varphi + 2\pi k}{n} = \frac{\varphi + 2\pi r_0}{n} + 2\pi q$，对应的复指数完全重合！而对任意 $0 \le k_1 < k_2 \le n - 1$，辐角差 $\frac{2\pi(k_2 - k_1)}{n} \in (0, 2\pi)$，绝不是 $2\pi$ 的整数倍，因此 $k = 0, 1, \dots, n-1$ 恰好给出全部 $n$ 个**互异复根**。$\blacksquare$

下面这条极其精炼的定理，正是未来第 28 章 **离散傅里叶变换（DFT）矩阵酉正交性**与 **FFT 快速算法**的跳动心脏！

**定理 4.6（单位根正交求和律）**
设 $n \in \mathbb{Z}_+$，$\omega_n = e^{i\frac{2\pi}{n}}$。对任意整数 $k \in \mathbb{Z}$，恒有：
$$\sum_{j=0}^{n-1} (\omega_n^k)^j = \begin{cases} n, & n \mid k \text{（即 } k \text{ 是 } n \text{ 的整数倍）}, \\ 0, & n \nmid k \text{（即 } k \text{ 不是 } n \text{ 的整数倍）}. \end{cases}$$

**完整无跳步证明（衔接第 03 章等比求和！）**：
记公比 $q := \omega_n^k = e^{i\frac{2\pi k}{n}}$，分两种情形讨论：
1. **情形 1（$n \mid k$）**：设 $k = mn$（$m \in \mathbb{Z}$），则 $q = e^{i \cdot 2\pi m} = 1$。故每一项 $q^j = 1$，累加 $n$ 项得 $\sum_{j=0}^{n-1} 1 = n$！
2. **情形 2（$n \nmid k$）**：此时 $\frac{2\pi k}{n}$ 不是 $2\pi$ 的整数倍，故 $q = e^{i\frac{2\pi k}{n}} \neq 1$！直接应用第 03 章等比求和公式：
   $$\sum_{j=0}^{n-1} q^j = \frac{1 - q^n}{1 - q} = \frac{1 - (\omega_n^k)^n}{1 - q} = \frac{1 - (\omega_n^n)^k}{1 - q} = \frac{1 - 1^k}{1 - q} = \frac{0}{1 - q} = 0 \quad \blacksquare$$
*(几何直觉见图 1 右图：当 $k = 1$ 时，$\sum_{j=0}^{n-1} \omega_n^j = 0$ 说明正 $n$ 边形从中心指向所有顶点的 $n$ 支等长向量完美对称抵消，重心稳稳落在原点！)*

**定理 4.7（代数基本定理与实系数多项式共轭复根成对定理）**
1. **代数基本定理（Fundamental Theorem of Algebra）**：任意次数 $n \ge 1$ 的复系数多项式 $P(z) = c_n z^n + \cdots + c_1 z + c_0$（$c_k \in \mathbb{C},\; c_n \neq 0$）在 $\mathbb{C}$ 中至少有一个复根；反复分解一次因式，它在 $\mathbb{C}$ 中**恰有 $n$ 个复根**（计重数）：$P(z) = c_n \prod_{k=1}^{n} (z - r_k)$。*（严格证明依赖复分析中的 Liouville 定理或拓扑学，此处先行掌握其核心结论与推论。）*
2. **实系数多项式共轭复根成对定理**：若 $P(z) = \sum_{k=0}^{n} c_k z^k$ 的所有系数都是**实数**（$c_k \in \mathbb{R}$），且复数 $z_0$ 是它的根（$P(z_0) = 0$），则其共轭复数 **$\bar{z}_0$ 必也是它的根**（$P(\bar{z}_0) = 0$）！

**完整无跳步证明（共轭成对定理）**：
对等式 $P(z_0) = \sum_{k=0}^{n} c_k z_0^k = 0$ 两边同时取复共轭，连续应用定理 4.2（2）“共轭保加、保乘”与“实数共轭等于自身（$\bar{c}_k = c_k$）”：
$$0 = \bar{0} = \overline{\sum_{k=0}^{n} c_k z_0^k} = \sum_{k=0}^{n} \overline{c_k z_0^k} = \sum_{k=0}^{n} \bar{c}_k (\bar{z}_0)^k = \sum_{k=0}^{n} c_k (\bar{z}_0)^k = P(\bar{z}_0) \quad \blacksquare$$
*推论*：任何**奇数次**实系数多项式（例如实矩阵的特征多项式当维度 $n$ 为奇数时！）至少必有一个**实根**（因为非实复根必须两两成共轭对出现，总数为偶数！）。

---

### 4.5 双曲函数、几何同源性、复平面统一桥梁与反双曲函数

回忆一个极具美感的代数事实：任何定义在对称区间上的函数 $f(x)$ 都可以唯一拆成**偶函数**与**奇函数**之和：
$$f(x) = \underbrace{\frac{f(x) + f(-x)}{2}}_{\text{偶部}} + \underbrace{\frac{f(x) - f(-x)}{2}}_{\text{奇部}}$$
把这套分解直接套在最重要的实指数函数 $f(x) = e^x$ 上，**双曲余弦与双曲正弦瞬间诞生**！

**定义 4.4（双曲函数家族，Hyperbolic Functions）**
对任意实数（乃至复数）$x$，定义：
- **双曲余弦（Hyperbolic Cosine）**：$\displaystyle \cosh x := \frac{e^x + e^{-x}}{2}$（偶函数，最小值为 $\cosh 0 = 1$）；
- **双曲正弦（Hyperbolic Sine）**：$\displaystyle \sinh x := \frac{e^x - e^{-x}}{2}$（奇函数，严格递增，值域为整个 $\mathbb{R}$）；
- **双曲正切（Hyperbolic Tangent）**：$\displaystyle \tanh x := \frac{\sinh x}{\cosh x} = \frac{e^x - e^{-x}}{e^x + e^{-x}} = \frac{e^{2x} - 1}{e^{2x} + 1} = \frac{2}{1 + e^{-2x}} - 1$（奇函数，严格递增，值域为开区间 $(-1, 1)$）；
- 其余三个倒数双曲函数：$\mathrm{sech}\,x := \dfrac{1}{\cosh x}$，$\mathrm{csch}\,x := \dfrac{1}{\sinh x}$（$x \neq 0$），$\coth x := \dfrac{\cosh x}{\sinh x}$（$x \neq 0$）。

立刻观察最美对称式：$e^x = \cosh x + \sinh x$，且 $e^{-x} = \cosh x - \sinh x$！两式相乘：
$$1 = e^x \cdot e^{-x} = (\cosh x + \sinh x)(\cosh x - \sinh x) = \cosh^2 x - \sinh^2 x$$
这就是双曲线方程 $x^2 - y^2 = 1$！

**严格验证图 2 左图的惊人几何同源性——双曲扇形面积恰为 $\frac{t_0}{2}$**：
在第一象限中，考察原点 $O(0,0)$、双曲线顶点 $(1,0)$ 与点 $P(\cosh t_0, \sinh t_0)$（$t_0 > 0$）所围成的双曲扇形区域。它的面积等于**大直角三角形面积**（底 $\cosh t_0$、高 $\sinh t_0$）减去**曲线 $y = \sqrt{x^2 - 1}$ 在 $[1, \cosh t_0]$ 下的曲边梯形面积**：
$$A(t_0) = \frac{1}{2}\cosh t_0 \sinh t_0 - \int_{1}^{\cosh t_0} \sqrt{x^2 - 1}\,dx$$
做变量代换 $x = \cosh u$（$u$ 从 $0$ 增至 $t_0$），于是 $\sqrt{x^2 - 1} = \sqrt{\cosh^2 u - 1} = \sinh u$（因 $u \ge 0 \implies \sinh u \ge 0$），且 $dx = \sinh u\,du$：
$$\int_{1}^{\cosh t_0} \sqrt{x^2 - 1}\,dx
= \int_{0}^{t_0} \sinh^2 u\,du
= \int_{0}^{t_0} \frac{\cosh(2u) - 1}{2}\,du
= \left[\frac{\sinh(2u)}{4} - \frac{u}{2}\right]_{0}^{t_0}
= \frac{1}{2}\cosh t_0 \sinh t_0 - \frac{t_0}{2}$$
*(其中用到了下面定理 4.8 的恒等式 $\sinh^2 u = \frac{\cosh(2u)-1}{2}$ 与 $\sinh(2u) = 2\sinh u\cosh u$。)*
代回面积公式，前面的 $\frac{1}{2}\cosh t_0 \sinh t_0$ 严丝合缝彻底抵消：
$$A(t_0) = \frac{1}{2}\cosh t_0 \sinh t_0 - \left(\frac{1}{2}\cosh t_0 \sinh t_0 - \frac{t_0}{2}\right) = \frac{t_0}{2} \quad \blacksquare$$
于是参数 $t_0$ 的精确几何意义就是**双曲扇形面积的两倍**——与单位圆上弧度角 $\theta_0$ 等于圆扇形面积的两倍形成 100% 镜像对应！

**定理 4.8（双曲函数核心恒等式、导数与复平面统一桥梁）**
1. **核心恒等式**：
   - $\cosh^2 x - \sinh^2 x = 1$；两边同除以 $\cosh^2 x$ 得 **$1 - \tanh^2 x = \mathrm{sech}^2 x$**；
   - **和差角公式**：
     $$\sinh(x \pm y) = \sinh x\cosh y \pm \cosh x\sinh y, \qquad \cosh(x \pm y) = \cosh x\cosh y \pm \sinh x\sinh y$$
     $$\tanh(x \pm y) = \frac{\tanh x \pm \tanh y}{1 \pm \tanh x\tanh y}$$
   - **倍角与降幂公式**：$\sinh(2x) = 2\sinh x\cosh x$；$\cosh(2x) = \cosh^2 x + \sinh^2 x = 2\cosh^2 x - 1 = 1 + 2\sinh^2 x$；$\sinh^2 x = \frac{\cosh(2x)-1}{2}$；$\cosh^2 x = \frac{\cosh(2x)+1}{2}$。
2. **导数公式（注意全为正号，无正负交替！）**：
   $$(\sinh x)' = \cosh x, \qquad (\cosh x)' = \sinh x, \qquad (\tanh x)' = \mathrm{sech}^2 x = 1 - \tanh^2 x$$
3. **复平面统一桥梁（Osborn 法则的本质来源！）**：将欧拉逆表示延拓到复变量 $z$（$\cos z := \frac{e^{iz}+e^{-iz}}{2},\; \sin z := \frac{e^{iz}-e^{-iz}}{2i}$），代入纯虚数 $z = ix$：
   $$\cos(ix) = \frac{e^{i(ix)} + e^{-i(ix)}}{2} = \frac{e^{-x} + e^{x}}{2} = \cosh x$$
   $$\sin(ix) = \frac{e^{i(ix)} - e^{-i(ix)}}{2i} = \frac{e^{-x} - e^{x}}{2i} = \frac{i(e^x - e^{-x})}{2} = i\sinh x \qquad \left(\text{因 } \frac{-1}{i} = i\right)$$
   同理立得：$\cosh(ix) = \cos x$、$\sinh(ix) = i\sin x$、$\tanh(ix) = i\tan x$！

> 💡 **一秒记牢所有双曲恒等式的秘诀（Osborn 法则）**：
> 任意一条你早已滚瓜烂熟的三角恒等式，只要把 $\cos \to \cosh$、$\sin \to \sinh$，并把**每一项中两个正弦的乘积（包括 $\sin^2$ 或隐含的 $\tan^2 = \frac{\sin^2}{\cos^2}$）前面翻转一次正负号**，就 100% 自动变成对应的双曲恒等式！
> *为什么？* 因为刚证完的桥梁显示 $\sin(ix) = i\sinh x$，两个 $\sin$ 一相乘就多出一个 $i^2 = -1$！
> - $\cos^2 + \sin^2 = 1 \;\longrightarrow\; \cosh^2 - \sinh^2 = 1$；
> - $\cos(x+y) = \cos x\cos y - \sin x\sin y \;\longrightarrow\; \cosh(x+y) = \cosh x\cosh y + \sinh x\sinh y$；
> - $\tan(x+y) = \frac{\tan x + \tan y}{1 - \tan x\tan y} \;\longrightarrow\; \tanh(x+y) = \frac{\tanh x + \tanh y}{1 + \tanh x\tanh y}$！

**定理 4.9（反双曲函数的精确对数闭式公式）**
因为 $\sinh : \mathbb{R} \to \mathbb{R}$、$\cosh\big|_{[0,\infty)} : [0, \infty) \to [1, \infty)$ 与 $\tanh : \mathbb{R} \to (-1, 1)$ 均为严格单调递增的双射（衔接第 02 章双射可逆定理 2.2！），它们各自存在唯一逆映射，统称**反双曲函数（Inverse Hyperbolic Functions）**，并均可写成精确对数闭式：
1. **$\mathrm{arsinh}(y) = \ln\!\bigl(y + \sqrt{y^2 + 1}\bigr)$**（定义域 $y \in \mathbb{R}$）；
2. **$\mathrm{arcosh}(y) = \ln\!\bigl(y + \sqrt{y^2 - 1}\bigr)$**（定义域 $y \ge 1$，值域 $[0, +\infty)$）；
3. **$\mathrm{artanh}(y) = \dfrac{1}{2}\ln\!\left(\dfrac{1 + y}{1 - y}\right)$**（定义域 $y \in (-1, 1)$）。

*(注意标准命名前缀是 **`ar-`**（area，意为“面积”，呼应前面双曲扇形面积！），而非三角反函数的 `arc-`（弧长）；当然部分文献也沿用 $\sinh^{-1}, \cosh^{-1}, \tanh^{-1}$。)*

**完整无跳步推导（以（1）与（3）为例，（2）留作例题 4.3 精讲）**：
- **推导（1）$\mathrm{arsinh}(y)$**：设 $x = \mathrm{arsinh}(y) \iff y = \sinh x = \frac{e^x - e^{-x}}{2}$。令正数 $u := e^x > 0$，则 $e^{-x} = \frac{1}{u}$：
  $$y = \frac{u - \frac{1}{u}}{2} \iff 2yu = u^2 - 1 \iff u^2 - 2yu - 1 = 0$$
  用求根公式解关于 $u$ 的一元二次方程：
  $$u = \frac{2y \pm \sqrt{4y^2 + 4}}{2} = y \pm \sqrt{y^2 + 1}$$
  **严格舍根检验**：因为 $\sqrt{y^2 + 1} > |y| \ge y$，故减号根 $y - \sqrt{y^2 + 1} < 0$，与 $u = e^x > 0$ 矛盾，必须舍去！而加号根 $y + \sqrt{y^2 + 1} > y + |y| \ge 0$ 恒正。因此唯一合法解为 $e^x = y + \sqrt{y^2 + 1}$，两边取自然对数得：
  $$x = \mathrm{arsinh}(y) = \ln\!\bigl(y + \sqrt{y^2 + 1}\bigr)$$
- **推导（3）$\mathrm{artanh}(y)$**：设 $y \in (-1, 1)$，$x = \mathrm{artanh}(y) \iff y = \tanh x = \frac{e^{2x} - 1}{e^{2x} + 1}$。两边同乘 $e^{2x} + 1 > 0$：
  $$y(e^{2x} + 1) = e^{2x} - 1 \iff e^{2x}(1 - y) = 1 + y$$
  因为 $|y| < 1$，有 $1 - y > 0$ 且 $1 + y > 0$，合法相除得 $e^{2x} = \frac{1 + y}{1 - y} > 0$。两边取自然对数并除以 $2$，立得：
  $$x = \mathrm{artanh}(y) = \frac{1}{2}\ln\!\left(\frac{1 + y}{1 - y}\right) \quad \blacksquare$$

---

## 5. 经典手算例题精讲

### 例题 4.1（求解一般复数方程 $z^4 = -16$ 的全部复根）
**题目**：在复数域 $\mathbb{C}$ 中求出方程 $z^4 = -16$ 的全部复根，同时写出极坐标与直角坐标形式，并验证它们的总和为 $0$。

**完整手推解答**：
1. 先将右边 $w = -16$ 化为极坐标形式：模长 $r = |-16| = 16$；它位于负实轴上，主辐角 $\varphi = \pi$，即 $w = 16 e^{i\pi}$。
2. 直接应用定理 4.5（$n = 4$，$r^{1/4} = 16^{1/4} = 2$），全部 $4$ 个互异复根为：
   $$z_k = 2 \exp\!\left(i\,\frac{\pi + 2\pi k}{4}\right), \qquad k = 0, 1, 2, 3$$
3. 逐个代入 $k = 0, 1, 2, 3$ 写出极坐标与直角坐标：
   - $k = 0$：$z_0 = 2 e^{i\frac{\pi}{4}} = 2\left(\frac{\sqrt{2}}{2} + i\frac{\sqrt{2}}{2}\right) = \sqrt{2} + i\sqrt{2}$；
   - $k = 1$：$z_1 = 2 e^{i\frac{3\pi}{4}} = 2\left(-\frac{\sqrt{2}}{2} + i\frac{\sqrt{2}}{2}\right) = -\sqrt{2} + i\sqrt{2}$；
   - $k = 2$：$z_2 = 2 e^{i\frac{5\pi}{4}} = 2\left(-\frac{\sqrt{2}}{2} - i\frac{\sqrt{2}}{2}\right) = -\sqrt{2} - i\sqrt{2}$；
   - $k = 3$：$z_3 = 2 e^{i\frac{7\pi}{4}} = 2\left(\frac{\sqrt{2}}{2} - i\frac{\sqrt{2}}{2}\right) = \sqrt{2} - i\sqrt{2}$。
4. **几何与代数双重检验**：
   - 4 个根均匀分布在半径为 $2$ 的圆周上，构成一个旋转 $45^\circ$ 的正方形；且 $(z_0, z_3)$ 与 $(z_1, z_2)$ 两两互为共轭（印证定理 4.7 实系数方程 $z^4 + 16 = 0$ 的共轭成对定理！）；
   - 四根相加：$z_0 + z_1 + z_2 + z_3 = (\sqrt{2}-\sqrt{2}-\sqrt{2}+\sqrt{2}) + i(\sqrt{2}+\sqrt{2}-\sqrt{2}-\sqrt{2}) = 0$！$\blacksquare$

---

### 例题 4.2（欧拉公式 + 等比求和秒杀三角和 $\sum_{k=0}^n \cos(k\theta)$ 与三倍角降幂）
**题目**：
1. 设 $\theta \in \mathbb{R}$ 且 $\theta \notin 2\pi\mathbb{Z}$（即 $e^{i\theta} \neq 1$），用欧拉公式与等比求和严格推导三角级数闭式和：
   $$C_n(\theta) := \sum_{k=0}^{n} \cos(k\theta) = \frac{\cos\!\left(\frac{n}{2}\theta\right)\sin\!\left(\frac{n+1}{2}\theta\right)}{\sin\!\left(\frac{\theta}{2}\right)} = \frac{1}{2} + \frac{\sin\!\left((n + \frac{1}{2})\theta\right)}{2\sin\!\left(\frac{\theta}{2}\right)}$$
2. 用欧拉逆表示推导三次余弦降幂公式：$\cos^3\theta = \frac{1}{4}\cos(3\theta) + \frac{3}{4}\cos\theta$。

**完整手推解答**：
1. **推导 $C_n(\theta)$**（注意这是第 27 章傅里叶级数 **Dirichlet 核**的直接基石！）：
   - 由欧拉公式，$\cos(k\theta) = \mathrm{Re}(e^{ik\theta}) = \mathrm{Re}\bigl((e^{i\theta})^k\bigr)$，利用实部的线性性把实数和升级为复等比和：
     $$C_n(\theta) = \mathrm{Re}\!\left(\sum_{k=0}^{n} (e^{i\theta})^k\right)$$
   - 因为 $e^{i\theta} \neq 1$，直接套用第 03 章等比求和公式，再用**“提取半角因子”经典技巧**（分子提 $e^{i\frac{n+1}{2}\theta}$，分母提 $e^{i\frac{\theta}{2}}$）：
     $$\begin{aligned}
     \sum_{k=0}^{n} e^{ik\theta}
     &= \frac{1 - e^{i(n+1)\theta}}{1 - e^{i\theta}} \\
     &= \frac{e^{i\frac{n+1}{2}\theta}\left(e^{-i\frac{n+1}{2}\theta} - e^{i\frac{n+1}{2}\theta}\right)}{e^{i\frac{\theta}{2}}\left(e^{-i\frac{\theta}{2}} - e^{i\frac{\theta}{2}}\right)} && \text{（分子分母各提半角指数！）} \\
     &= e^{i\frac{n}{2}\theta} \cdot \frac{-2i\sin\!\left(\frac{n+1}{2}\theta\right)}{-2i\sin\!\left(\frac{\theta}{2}\right)} && \text{（因 } e^{-i\alpha} - e^{i\alpha} = -2i\sin\alpha\text{）} \\
     &= \left(\cos\frac{n\theta}{2} + i\sin\frac{n\theta}{2}\right) \frac{\sin\!\left(\frac{n+1}{2}\theta\right)}{\sin\!\left(\frac{\theta}{2}\right)}
     \end{aligned}$$
   - 因为后面的分式纯属**实数**，取实部瞬间得到第一式：
     $$C_n(\theta) = \frac{\cos\!\left(\frac{n}{2}\theta\right)\sin\!\left(\frac{n+1}{2}\theta\right)}{\sin\!\left(\frac{\theta}{2}\right)}$$
     *(顺便免费白送虚部正弦和：$\sum_{k=0}^n \sin(k\theta) = \frac{\sin(\frac{n}{2}\theta)\sin(\frac{n+1}{2}\theta)}{\sin(\frac{\theta}{2})}$！)*
   - 对分子应用积化和差 $2\sin A\cos B = \sin(A+B) + \sin(A-B)$（令 $A = \frac{n+1}{2}\theta,\; B = \frac{n}{2}\theta$，于是 $A + B = (n + \frac{1}{2})\theta,\; A - B = \frac{\theta}{2}$）：
     $$C_n(\theta) = \frac{\sin\!\left((n + \frac{1}{2})\theta\right) + \sin\!\left(\frac{\theta}{2}\right)}{2\sin\!\left(\frac{\theta}{2}\right)} = \frac{1}{2} + \frac{\sin\!\left((n + \frac{1}{2})\theta\right)}{2\sin\!\left(\frac{\theta}{2}\right)} \quad \blacksquare$$
2. **推导 $\cos^3\theta$ 降幂公式**：
   由欧拉逆表示 $\cos\theta = \frac{e^{i\theta} + e^{-i\theta}}{2}$ 与二项式立方展开 $(a+b)^3 = a^3 + 3a^2b + 3ab^2 + b^3$：
   $$\begin{aligned}
   \cos^3\theta
   &= \frac{1}{8}\bigl(e^{i\theta} + e^{-i\theta}\bigr)^3 \\
   &= \frac{1}{8}\bigl(e^{i3\theta} + 3e^{i\theta} + 3e^{-i\theta} + e^{-i3\theta}\bigr) \\
   &= \frac{1}{4}\cdot\frac{e^{i3\theta} + e^{-i3\theta}}{2} + \frac{3}{4}\cdot\frac{e^{i\theta} + e^{-i\theta}}{2} \\
   &= \frac{1}{4}\cos(3\theta) + \frac{3}{4}\cos\theta \quad \blacksquare
   \end{aligned}$$
   *(移项整理立刻同时送出三倍角公式 $\cos(3\theta) = 4\cos^3\theta - 3\cos\theta$！)*

---

### 例题 4.3（双曲正切和角公式、$\mathrm{arcosh}$ 对数推导与反双曲求导）
**题目**：
1. 直接从双曲函数指数定义出发，无跳步推导 $\cosh(x+y)$ 与 $\tanh(x+y)$ 的和角公式；
2. 完整推导 $\mathrm{arcosh}(y) = \ln\!\bigl(y + \sqrt{y^2 - 1}\bigr)$（$y \ge 1$），并说明舍去减号根的严格理由；
3. 推导导数公式 $\dfrac{d}{dy}\mathrm{arsinh}(y) = \dfrac{1}{\sqrt{y^2 + 1}}$。

**完整手推解答**：
1. **推导 $\cosh(x+y)$ 与 $\tanh(x+y)$**：
   - 先验证 $\cosh(x+y) = \cosh x\cosh y + \sinh x\sinh y$：展开右边：
     $$\begin{aligned}
     \cosh x\cosh y + \sinh x\sinh y
     &= \frac{(e^x + e^{-x})(e^y + e^{-y}) + (e^x - e^{-x})(e^y - e^{-y})}{4} \\
     &= \frac{(e^{x+y} + e^{x-y} + e^{-x+y} + e^{-x-y}) + (e^{x+y} - e^{x-y} - e^{-x+y} + e^{-x-y})}{4} \\
     &= \frac{2e^{x+y} + 2e^{-(x+y)}}{4} = \frac{e^{x+y} + e^{-(x+y)}}{2} = \cosh(x + y)
     \end{aligned}$$
   - 完全同理得 $\sinh(x+y) = \sinh x\cosh y + \cosh x\sinh y$。两式相除并令分子分母同除以正数 $\cosh x\cosh y > 0$：
     $$\tanh(x + y) = \frac{\sinh(x + y)}{\cosh(x + y)} = \frac{\sinh x\cosh y + \cosh x\sinh y}{\cosh x\cosh y + \sinh x\sinh y} = \frac{\tanh x + \tanh y}{1 + \tanh x\tanh y}$$
2. **推导 $\mathrm{arcosh}(y)$（$y \ge 1$，$x \ge 0$）**：
   - 设 $x = \mathrm{arcosh}(y) \ge 0 \iff y = \cosh x = \frac{e^x + e^{-x}}{2}$。令 $u := e^x$。因为规定主支 **$x \ge 0$**，必有 **$u = e^x \ge 1$**！
   - 代入得 $2yu = u^2 + 1 \iff u^2 - 2yu + 1 = 0$，由求根公式（因 $y \ge 1$，判别式 $4(y^2-1) \ge 0$）：
     $$u = y \pm \sqrt{y^2 - 1}$$
   - **舍根检验**：注意两个根互为倒数（$(y + \sqrt{y^2-1})(y - \sqrt{y^2-1}) = y^2 - (y^2 - 1) = 1$）！
     - 当 $y = 1$ 时两根重合均为 $1$；
     - 当 $y > 1$ 时，加号根 $y + \sqrt{y^2 - 1} > 1$，故减号根 $y - \sqrt{y^2 - 1} = \frac{1}{y + \sqrt{y^2-1}} \in (0, 1)$！
     - 因为主支要求 $u = e^x \ge 1$，减号根对应的是负支 $x = -\ln(y+\sqrt{y^2-1}) < 0$，必须舍去！于是唯一主支解为 $\mathrm{arcosh}(y) = \ln\!\bigl(y + \sqrt{y^2 - 1}\bigr)$。
3. **求导 $\frac{d}{dy}\mathrm{arsinh}(y)$**：直接对 $\ln\!\bigl(y + \sqrt{y^2 + 1}\bigr)$ 用链式法则求导：
   $$\frac{d}{dy}\ln\!\bigl(y + \sqrt{y^2 + 1}\bigr)
   = \frac{1}{y + \sqrt{y^2 + 1}} \cdot \left(1 + \frac{2y}{2\sqrt{y^2 + 1}}\right)
   = \frac{1}{y + \sqrt{y^2 + 1}} \cdot \frac{\sqrt{y^2 + 1} + y}{\sqrt{y^2 + 1}}
   = \frac{1}{\sqrt{y^2 + 1}} \quad \blacksquare$$
   *(对比熟悉的 $(\arcsin y)' = \frac{1}{\sqrt{1 - y^2}}$：仅仅把减号变成加号，连导数公式也完美呼应圆与双曲线！)*

---

## 6. Python 可视化与数值/符号验证

本节配套脚本 [`scripts/ch04_complex_euler_hyperbolic.py`](../scripts/ch04_complex_euler_hyperbolic.py) 已在 `mathexpert` 环境中实测运行，生成两张高清几何对比图，并借助 `SymPy` 与 `NumPy` 对平行四边形恒等式、欧拉/De Moivre 三角恒等式、$n$ 次单位根正交求和律、复平面统一桥梁及全部三个反双曲对数闭式公式完成了精确校验。

![第 04 章核心直觉（一）：复数乘法的旋转缩放几何与 n 次单位根对称性](../assets/ch04_complex_rotation_and_roots.png)

![第 04 章核心直觉（二）：单位圆与双曲线的几何同源性及双曲/三角函数对照](../assets/ch04_trig_vs_hyperbolic.png)

**脚本终端符号/数值验证实跑摘要**：
```text
[1] 复数平行四边形恒等式检验:
    |z1+z2|^2 + |z1-z2|^2 == 2(|z1|^2 + |z2|^2) -> True
[2] 欧拉公式与 De Moivre 定理导出三角恒等式检验:
    和角公式 cos(α+β), sin(α+β) 精确吻合 -> True
    三倍角公式 cos(3θ), sin(3θ) 精确吻合 -> True
[3] 8 次单位根正交求和律检验 (k = 0..16):
    最大数值误差 = 4.97e-14  (精确满足 n·1_{n|k})
[4] 双曲恒等式、复平面统一桥梁与反双曲对数公式检验:
    cosh^2(x) - sinh^2(x) = 1
    复平面桥梁 cos(ix)=cosh(x), sin(ix)=i·sinh(x) -> True
    反双曲对数闭式验证: arsinh=True, arcosh=True, artanh=True
```

### 完整可运行 Python 源码（`scripts/ch04_complex_euler_hyperbolic.py`）

```python
"""
第 04 章配套脚本：复平面旋转缩放乘法、n 次单位根正多边形、单位圆 vs 等轴双曲线与三角/双曲函数可视化及符号/数值验证。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Arc
import sympy as sp

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
Z1_R, Z1_DEG = 1.45, 25.0   # 图 1 左图：复数 z1 的模长与辐角（角度）
Z2_R, Z2_DEG = 1.50, 40.0   # 图 1 左图：复数 z2 的模长与辐角（角度）
N_ROOTS = 8                 # 图 1 右图：n 次单位根的阶数 n（可尝试 5, 6, 7, 12）
SECTOR_T0 = 1.0             # 图 2 左图：圆扇形与双曲扇形的公共参数 t0（面积均为 t0/2）
X_PLOT_LIM = 3.0            # 图 2 右图：函数曲线横轴范围 [-X_PLOT_LIM, X_PLOT_LIM]
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 04 章核心代数恒等式、单位根正交性与双曲/反双曲公式的符号及数值验证。"""
    print("=" * 72)
    print("第 04 章核心数学命题：SymPy 符号与 NumPy 数值验证")
    print("=" * 72)

    # 1. 复数平行四边形恒等式（对应定理 4.2(6)）
    a, b, c, d = sp.symbols("a b c d", real=True)
    z1, z2 = a + sp.I * b, c + sp.I * d
    lhs_para = sp.expand((z1 + z2) * sp.conjugate(z1 + z2) + (z1 - z2) * sp.conjugate(z1 - z2))
    rhs_para = sp.expand(2 * (z1 * sp.conjugate(z1) + z2 * sp.conjugate(z2)))
    print(f"[1] 复数平行四边形恒等式: {sp.simplify(lhs_para - rhs_para) == 0}")

    # 2. 欧拉公式与 De Moivre 定理（对应定理 4.3 & 4.4）
    alpha, beta, theta = sp.symbols("alpha beta theta", real=True)
    prod_euler = sp.expand((sp.cos(alpha) + sp.I * sp.sin(alpha)) * (sp.cos(beta) + sp.I * sp.sin(beta)))
    demoivre_3 = sp.expand((sp.cos(theta) + sp.I * sp.sin(theta)) ** 3)
    print(f"[2] 和角公式精确吻合: {sp.simplify(sp.re(prod_euler) - sp.cos(alpha + beta)) == 0 and sp.simplify(sp.im(prod_euler) - sp.sin(alpha + beta)) == 0}")
    print(f"    三倍角公式精确吻合: {sp.simplify(sp.re(demoivre_3) - (4*sp.cos(theta)**3 - 3*sp.cos(theta))) == 0}")

    # 3. n 次单位根正交求和律（对应定理 4.6）
    omega = np.exp(2j * np.pi / N_ROOTS)
    j_idx = np.arange(N_ROOTS)
    max_err = max(
        abs(np.sum((omega ** k) ** j_idx) - (float(N_ROOTS) if k % N_ROOTS == 0 else 0.0))
        for k in range(2 * N_ROOTS + 1)
    )
    print(f"[3] {N_ROOTS} 次单位根正交求和律最大误差: {max_err:.2e}")

    # 4. 双曲恒等式、复平面桥梁与反双曲对数公式（对应定理 4.8 & 4.9）
    x = sp.symbols("x", real=True)
    arsinh_log = sp.log(x + sp.sqrt(x ** 2 + 1))
    artanh_log = sp.Rational(1, 2) * sp.log((1 + x) / (1 - x))
    u_expr = sp.exp(2 * artanh_log)
    ok_arsinh = sp.simplify(sp.sinh(arsinh_log).rewrite(sp.exp) - x) == 0
    ok_arcosh = all(abs(np.cosh(np.log(v + np.sqrt(v ** 2 - 1))) - v) < 1e-12 for v in [1.0, 1.5, 3.0, 10.0])
    ok_artanh = sp.simplify((u_expr - 1) / (u_expr + 1) - x) == 0
    print(f"[4] cosh^2 - sinh^2 = {sp.simplify(sp.cosh(x)**2 - sp.sinh(x)**2)}")
    print(f"    复平面桥梁 cos(ix)=cosh(x), sin(ix)=i·sinh(x): {sp.simplify(sp.cos(sp.I*x) - sp.cosh(x)) == 0 and sp.simplify(sp.sin(sp.I*x) - sp.I*sp.sinh(x)) == 0}")
    print(f"    反双曲对数闭式验证: arsinh={ok_arsinh}, arcosh={ok_arcosh}, artanh={ok_artanh}")
    print("=" * 72)


def _draw_vec(ax, z: complex, color: str, label: str = "", ls: str = "-", lw: float = 2.2) -> None:
    """在复平面上从原点绘制指向复数 z 的有向箭头。"""
    ax.annotate("", xy=(z.real, z.imag), xytext=(0.0, 0.0),
                arrowprops=dict(arrowstyle="-|>,head_length=0.55,head_width=0.30", color=color, lw=lw, linestyle=ls),
                zorder=5)
    ax.scatter([z.real], [z.imag], color=color, s=36, zorder=6)
    if label:
        ax.plot([], [], color=color, linestyle=ls, linewidth=lw, label=label)


def plot_complex_rotation_and_roots() -> None:
    """绘制图 1：复平面旋转缩放乘法 + n 次单位根正多边形。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 6.2))

    # 左图：复数乘法即旋转 + 缩放
    z1 = Z1_R * np.exp(1j * np.deg2rad(Z1_DEG))
    z2 = Z2_R * np.exp(1j * np.deg2rad(Z2_DEG))
    z_prod, z_rot90, z1_conj = z1 * z2, 1j * z1, np.conj(z1)

    ax1.axhline(0.0, color=PALETTE["dark"], linewidth=1.0, zorder=1)
    ax1.axvline(0.0, color=PALETTE["dark"], linewidth=1.0, zorder=1)
    t_circ = np.linspace(0, 2 * np.pi, 300)
    ax1.plot(np.cos(t_circ), np.sin(t_circ), color=PALETTE["gray"], linestyle=":", linewidth=1.3, alpha=0.75, label="单位圆 $|z| = 1$")

    _draw_vec(ax1, z1, PALETTE["blue"], rf"$z_1 = {Z1_R:.2f}\,e^{{i\cdot {Z1_DEG:.0f}^\circ}}$")
    _draw_vec(ax1, z2, PALETTE["orange"], rf"$z_2 = {Z2_R:.2f}\,e^{{i\cdot {Z2_DEG:.0f}^\circ}}$")
    _draw_vec(ax1, z_prod, PALETTE["red"], rf"$z_1 z_2 = {abs(z_prod):.2f}\,e^{{i\cdot {Z1_DEG + Z2_DEG:.0f}^\circ}}$", lw=2.6)
    _draw_vec(ax1, z_rot90, PALETTE["green"], rf"$i\,z_1 = {Z1_R:.2f}\,e^{{i\cdot {Z1_DEG + 90:.0f}^\circ}}$（逆转 $90^\circ$）", ls="--", lw=2.0)
    _draw_vec(ax1, z1_conj, PALETTE["purple"], rf"$\bar{{z}}_1 = {Z1_R:.2f}\,e^{{-i\cdot {Z1_DEG:.0f}^\circ}}$（实轴对称）", ls=":", lw=2.0)
    ax1.plot([z1.real, z1_conj.real], [z1.imag, z1_conj.imag], color=PALETTE["purple"], linestyle=":", linewidth=1.1, alpha=0.7)

    ax1.add_patch(Arc((0, 0), 0.90, 0.90, angle=0, theta1=0, theta2=Z1_DEG, color=PALETTE["blue"], lw=1.6))
    ax1.add_patch(Arc((0, 0), 1.30, 1.30, angle=0, theta1=0, theta2=Z1_DEG + Z2_DEG, color=PALETTE["red"], lw=1.5, ls="--"))
    ax1.add_patch(Arc((0, 0), 1.70, 1.70, angle=0, theta1=Z1_DEG, theta2=Z1_DEG + 90.0, color=PALETTE["green"], lw=1.5, ls=":"))

    ax1.text(z1.real + 0.08, z1.imag + 0.04, r"$z_1$", fontsize=10.5, fontweight="bold", color=PALETTE["blue"])
    ax1.text(z2.real + 0.08, z2.imag + 0.04, r"$z_2$", fontsize=10.5, fontweight="bold", color=PALETTE["orange"])
    ax1.text(z_prod.real + 0.08, z_prod.imag - 0.02, r"$z_1 z_2$", fontsize=10.8, fontweight="bold", color=PALETTE["red"])
    ax1.text(z_rot90.real - 0.30, z_rot90.imag + 0.08, r"$i z_1$", fontsize=10.5, fontweight="bold", color=PALETTE["green"])
    ax1.text(z1_conj.real + 0.08, z1_conj.imag - 0.14, r"$\bar{z}_1$", fontsize=10.5, fontweight="bold", color=PALETTE["purple"])
    ax1.text(0.70, 0.11, rf"$\theta_1={Z1_DEG:.0f}^\circ$", fontsize=8.4, color=PALETTE["blue"], fontweight="bold")
    ax1.text(0.45, 0.68, r"$\theta_1+\theta_2$", ha="center", va="center", fontsize=8.2, color=PALETTE["red"], fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.82))
    ax1.text(-0.34, 0.90, r"$+90^\circ$", fontsize=8.6, color=PALETTE["green"], fontweight="bold")
    ax1.text(-1.65, -0.98, "乘法几何铁律：\n" + r"$|z_1 z_2| = |z_1|\,|z_2|$（模相乘）" + "\n" + r"$\arg(z_1 z_2) = \theta_1 + \theta_2$（角相加）",
             fontsize=8.6, color=PALETTE["dark"], linespacing=1.42,
             bbox=dict(boxstyle="round,pad=0.34", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.95))

    ax1.set_aspect("equal", adjustable="box")
    ax1.set_xlim(-1.75, 2.05)
    ax1.set_ylim(-1.22, 2.68)
    ax1.set_xlabel(r"实轴 $\mathrm{Re}(z)$")
    ax1.set_ylabel(r"虚轴 $\mathrm{Im}(z)$")
    ax1.set_title("复平面上的乘法（旋转+缩放）、乘 $i$ 与共轭翻转", fontsize=11.4, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=8.0, framealpha=0.94)

    # 右图：n 次单位根正多边形
    n = N_ROOTS
    ks = np.arange(n)
    angles = 2.0 * np.pi * ks / n
    roots = np.exp(1j * angles)
    ax2.axhline(0.0, color=PALETTE["gray"], linewidth=0.9, zorder=1)
    ax2.axvline(0.0, color=PALETTE["gray"], linewidth=0.9, zorder=1)
    ax2.plot(np.cos(t_circ), np.sin(t_circ), color=PALETTE["blue"], linestyle="--", linewidth=1.6, alpha=0.65, label="单位圆 $|z| = 1$")

    poly_x, poly_y = np.append(roots.real, roots.real[0]), np.append(roots.imag, roots.imag[0])
    ax2.fill(poly_x, poly_y, color=PALETTE["teal"], alpha=0.12, zorder=2)
    ax2.plot(poly_x, poly_y, color=PALETTE["teal"], linewidth=2.1, zorder=3, label=rf"正 ${n}$ 边形（$z^{n} = 1$ 的全部解）")

    for k, r in zip(ks, roots):
        col = PALETTE["red"] if k == 1 else PALETTE["blue"]
        ax2.annotate("", xy=(r.real, r.imag), xytext=(0.0, 0.0),
                     arrowprops=dict(arrowstyle="-|>,head_length=0.48,head_width=0.25", color=col, lw=2.3 if k == 1 else 1.4, alpha=0.9), zorder=4)
        ax2.scatter([r.real], [r.imag], color=col, s=56 if k == 1 else 44, edgecolor="white", linewidth=1.0, zorder=6)
        r_lbl = 1.24 if k == 0 else (1.22 if n <= 8 else 1.25)
        lx, ly = r_lbl * np.cos(angles[k]), r_lbl * np.sin(angles[k])
        if k == 0:
            lbl_txt, lx = rf"$\omega_{{{n}}}^0 = 1$", lx + 0.05
        elif k == 1:
            lbl_txt, lx = rf"$\omega_{{{n}}} = e^{{i\frac{{2\pi}}{{{n}}}}}$", lx + 0.14
        else:
            lbl_txt = rf"$\omega_{{{n}}}^{{{k}}}$"
        ax2.text(lx, ly, lbl_txt, ha="center", va="center", fontsize=9.2 if k <= 1 else 8.8,
                 fontweight="bold", color=PALETTE["red"] if k == 1 else PALETTE["dark"])

    ax2.add_patch(Arc((0, 0), 0.56, 0.56, angle=0, theta1=0, theta2=360.0 / n, color=PALETTE["red"], lw=1.8))
    ax2.text(0.45 * np.cos(np.pi / n), 0.45 * np.sin(np.pi / n), rf"$\frac{{2\pi}}{{{n}}}$",
             ha="center", va="center", fontsize=8.8, color=PALETTE["red"], fontweight="bold")
    ax2.scatter([0.0], [0.0], color=PALETTE["dark"], s=38, zorder=7)
    ax2.text(0.0, -1.52, rf"对称重心在原点：$\sum_{{k=0}}^{{{n-1}}} \omega_{{{n}}}^k = 0$（向量完美抵消！）",
             ha="center", va="center", fontsize=9.0, fontweight="bold", color=PALETTE["dark"],
             bbox=dict(boxstyle="round,pad=0.34", facecolor="#f0f6fc", edgecolor=PALETTE["blue"], alpha=0.95))

    ax2.set_aspect("equal", adjustable="box")
    ax2.set_xlim(-1.55, 1.72)
    ax2.set_ylim(-1.75, 1.52)
    ax2.set_xlabel(r"实轴 $\mathrm{Re}(z)$")
    ax2.set_ylabel(r"虚轴 $\mathrm{Im}(z)$")
    ax2.set_title(rf"${n}$ 次单位根：单位圆上均匀分布的正 ${n}$ 边形", fontsize=11.4, fontweight="bold")
    ax2.legend(loc="upper left", fontsize=8.2, framealpha=0.94)

    fig.suptitle("第 04 章核心直觉（一）：复数乘法的旋转缩放几何与 n 次单位根对称性", fontsize=13.8, fontweight="bold", y=1.00)
    fig.tight_layout()
    save_fig(fig, "ch04_complex_rotation_and_roots.png")
    plt.close(fig)


def plot_trig_vs_hyperbolic() -> None:
    """绘制图 2：单位圆 vs 等轴双曲线等面积扇形源头 + 双曲与三角函数曲线形态对照。"""
    apply_style()
    fig = plt.figure(figsize=(14.2, 6.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.02, 1.12], wspace=0.22)

    # 左图：单位圆 x^2 + y^2 = 1 与等轴双曲线 x^2 - y^2 = 1 等面积扇形
    ax_l = fig.add_subplot(gs[0])
    t0 = SECTOR_T0
    ang_full = np.linspace(0, 2 * np.pi, 400)
    ax_l.plot(np.cos(ang_full), np.sin(ang_full), color=PALETTE["blue"], linewidth=2.2, label=r"单位圆 $x^2 + y^2 = 1$")
    ang_sec = np.linspace(0, t0, 120)
    ax_l.fill(np.concatenate([[0.0], np.cos(ang_sec), [0.0]]), np.concatenate([[0.0], np.sin(ang_sec), [0.0]]),
              color=PALETTE["blue"], alpha=0.20, label=rf"圆扇形面积 $= t_0/2 = {t0/2:.2f}$")

    t_hyp = np.linspace(-1.45, 1.45, 300)
    ax_l.plot(np.cosh(t_hyp), np.sinh(t_hyp), color=PALETTE["orange"], linewidth=2.3, label=r"单位双曲线 $x^2 - y^2 = 1$")
    x_asym = np.linspace(-1.4, 2.5, 100)
    ax_l.plot(x_asym, x_asym, color=PALETTE["gray"], linestyle="--", linewidth=1.1, alpha=0.65, label=r"渐近线 $y = \pm x$")
    ax_l.plot(x_asym, -x_asym, color=PALETTE["gray"], linestyle="--", linewidth=1.1, alpha=0.65)
    t_sec = np.linspace(0, t0, 120)
    ax_l.fill(np.concatenate([[0.0], np.cosh(t_sec), [0.0]]), np.concatenate([[0.0], np.sinh(t_sec), [0.0]]),
              color=PALETTE["orange"], alpha=0.22, label=rf"双曲扇形面积 $= t_0/2 = {t0/2:.2f}$")

    px_c, py_c = np.cos(t0), np.sin(t0)
    px_h, py_h = np.cosh(t0), np.sinh(t0)
    ax_l.plot([0, px_c], [0, py_c], color=PALETTE["blue"], linewidth=1.8)
    ax_l.plot([0, px_h], [0, py_h], color=PALETTE["orange"], linewidth=1.8)
    ax_l.plot([px_c, px_c], [0, py_c], color=PALETTE["blue"], linestyle=":", linewidth=1.4)
    ax_l.plot([px_h, px_h], [0, py_h], color=PALETTE["orange"], linestyle=":", linewidth=1.4)
    ax_l.scatter([px_c, px_h], [py_c, py_h], color=[PALETTE["blue"], PALETTE["orange"]], s=65, zorder=6)
    ax_l.annotate(rf"$(\cos t_0, \sin t_0)$" + "\n" + rf"$= ({px_c:.2f}, {py_c:.2f})$",
                  xy=(px_c, py_c), xytext=(-1.18, 1.38),
                  arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.5),
                  fontsize=8.7, fontweight="bold", color=PALETTE["blue"],
                  bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor=PALETTE["blue"], alpha=0.95))
    ax_l.annotate(rf"$(\cosh t_0, \sinh t_0)$" + "\n" + rf"$= ({px_h:.2f}, {py_h:.2f})$",
                  xy=(px_h, py_h), xytext=(1.15, 1.72),
                  arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.5),
                  fontsize=8.7, fontweight="bold", color=PALETTE["orange"],
                  bbox=dict(boxstyle="round,pad=0.28", facecolor="#fffaf0", edgecolor=PALETTE["orange"], alpha=0.95))

    ax_l.axhline(0.0, color=PALETTE["dark"], linewidth=0.9, zorder=1)
    ax_l.axvline(0.0, color=PALETTE["dark"], linewidth=0.9, zorder=1)
    ax_l.set_aspect("equal", adjustable="box")
    ax_l.set_xlim(-1.35, 2.55)
    ax_l.set_ylim(-1.65, 2.25)
    ax_l.set_xlabel("$x$")
    ax_l.set_ylabel("$y$")
    ax_l.set_title(rf"几何同源性（$t_0 = {t0:.1f}$）：圆扇形与双曲扇形面积同为 $t_0/2$", fontsize=11.1, fontweight="bold")
    ax_l.legend(loc="lower left", fontsize=8.0, framealpha=0.94)

    # 右图：cosh/sinh 指数分解 + tanh vs sin/cos
    right_gs = gs[1].subgridspec(2, 1, hspace=0.34)
    xs = np.linspace(-X_PLOT_LIM, X_PLOT_LIM, 400)

    ax_rt = fig.add_subplot(right_gs[0])
    ax_rt.plot(xs, np.cosh(xs), color=PALETTE["orange"], linewidth=2.4, label=r"$\cosh x = \frac{e^x + e^{-x}}{2}$（偶函数，最小值 $1$）")
    ax_rt.plot(xs, np.sinh(xs), color=PALETTE["blue"], linewidth=2.4, label=r"$\sinh x = \frac{e^x - e^{-x}}{2}$（奇函数，单调递增）")
    ax_rt.plot(xs, 0.5 * np.exp(xs), color=PALETTE["gray"], linestyle="--", linewidth=1.3, alpha=0.75, label=r"指数渐近线 $\pm\frac{1}{2}e^x$ 与 $\frac{1}{2}e^{-x}$")
    ax_rt.plot(xs, -0.5 * np.exp(-xs), color=PALETTE["gray"], linestyle="--", linewidth=1.3, alpha=0.75)
    ax_rt.plot(xs, 0.5 * np.exp(-xs), color=PALETTE["gray"], linestyle=":", linewidth=1.2, alpha=0.65)
    ax_rt.axhline(0.0, color=PALETTE["dark"], linewidth=0.8)
    ax_rt.axvline(0.0, color=PALETTE["dark"], linewidth=0.8)
    ax_rt.scatter([0.0, 0.0], [1.0, 0.0], color=[PALETTE["orange"], PALETTE["blue"]], s=48, zorder=5)
    ax_rt.set_xlim(-X_PLOT_LIM, X_PLOT_LIM)
    ax_rt.set_ylim(-6.5, 8.2)
    ax_rt.set_ylabel("函数值")
    ax_rt.set_title(r"指数分解视角：$e^x = \cosh x + \sinh x$（偶部 + 奇部）", fontsize=11.0, fontweight="bold")
    ax_rt.legend(loc="upper center", fontsize=8.0, framealpha=0.94)

    ax_rb = fig.add_subplot(right_gs[1])
    ax_rb.plot(xs, np.tanh(xs), color=PALETTE["red"], linewidth=2.5, label=r"$\tanh x = \frac{e^x - e^{-x}}{e^x + e^{-x}}$（单调平滑饱和至 $\pm 1$）")
    ax_rb.plot(xs, np.sin(xs), color=PALETTE["teal"], linestyle="--", linewidth=1.9, label=r"$\sin x = \frac{e^{ix} - e^{-ix}}{2i}$（周期震荡）")
    ax_rb.plot(xs, np.cos(xs), color=PALETTE["purple"], linestyle=":", linewidth=2.0, label=r"$\cos x = \frac{e^{ix} + e^{-ix}}{2}$（周期震荡）")
    ax_rb.axhline(1.0, color=PALETTE["red"], linestyle=":", linewidth=1.1, alpha=0.65)
    ax_rb.axhline(-1.0, color=PALETTE["red"], linestyle=":", linewidth=1.1, alpha=0.65)
    ax_rb.axhline(0.0, color=PALETTE["dark"], linewidth=0.8)
    ax_rb.axvline(0.0, color=PALETTE["dark"], linewidth=0.8)
    ax_rb.set_xlim(-X_PLOT_LIM, X_PLOT_LIM)
    ax_rb.set_ylim(-1.42, 1.55)
    ax_rb.set_xlabel("$x$")
    ax_rb.set_ylabel("函数值")
    ax_rb.set_title(r"实指数 $\tanh x$（有界饱和）vs 虚指数 $\sin x, \cos x$（周期震荡）", fontsize=11.0, fontweight="bold")
    ax_rb.legend(loc="lower right", fontsize=8.0, framealpha=0.94)

    fig.suptitle("第 04 章核心直觉（二）：单位圆与双曲线的几何同源性及双曲/三角函数对照", fontsize=13.8, fontweight="bold", y=0.99)
    save_fig(fig, "ch04_trig_vs_hyperbolic.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_complex_rotation_and_roots()
    plot_trig_vs_hyperbolic()
```

---

## 7. 本章小结与分级刻意练习

### 核心脉络与 4 条记忆锚点
1. **复数是二维旋转缩放的完美代数**：$\mathbb{C}$ 作为 $\mathbb{R}^2$ 配复乘法构成完备的域（代数学封闭，却牺牲了全序结构）；乘法即“模相乘、角相加”，乘以 $i$ 就是逆时针旋转 $90^\circ$，共轭 $\bar{z}$ 则是实轴镜像。
2. **欧拉公式把旋转、三角与指数三合一**：$e^{i\theta} = \cos\theta + i\sin\theta$ 让三角函数变为复指数代数运算 $\cos\theta = \frac{e^{i\theta}+e^{-i\theta}}{2},\; \sin\theta = \frac{e^{i\theta}-e^{-i\theta}}{2i}$；但务必警惕复指数的 $2\pi i$ 周期性导致非整数复幂多值。
3. **De Moivre 与 $n$ 次单位根的完美对称性**：$z^n = 1$ 的 $n$ 个解 $\omega_n^k = e^{i\frac{2\pi k}{n}}$ 均匀钉在单位圆正 $n$ 边形顶点上，满足贯穿傅里叶分析的正交求和律 $\sum_{j=0}^{n-1} (\omega_n^k)^j = n\,\mathbf{1}_{n \mid k}$。
4. **双曲与圆三角实为一家**：几何上，圆扇形与双曲扇形共享“面积 $= t_0 / 2$”的同源参数化；复平面上，$\cos(ix) = \cosh x$ 与 $\sin(ix) = i\sinh x$ 揭示了两者不过是复指数沿虚轴与实轴的两个截面，而三大反双曲函数均可显式写成简洁的对数闭式！

> 🎉 **第 1 卷圆满收官**：至此，你已经彻底打通了整部教程第 1 卷《数学语言、逻辑与离散基础》（Ch 01–04）的全部底层文法——从量词、集合、映射、实数完备性与 $\sup/\limsup$，到求和换序、渐近阶、组合计数、复数与欧拉公式。下一章起，我们将迈入**第 2 卷《一元微积分与实分析基础》**，从第 05 章的 $\varepsilon$-$N$ 数列极限与无穷级数正式起航！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题
1. **复数易错体检**：判断以下说法的正误，并给出严格证明或反例：
   - （a）对任意 $z \in \mathbb{C}$，都有 $z^2 = |z|^2$；
   - （b）对任意 $z_1, z_2 \in \mathbb{C}$，若 $|z_1 + z_2| = |z_1| + |z_2|$ 且 $z_1, z_2 \neq 0$，则必存在正实数 $\lambda > 0$ 使 $z_2 = \lambda z_1$；
   - （c）求复数 $z = -1 - i\sqrt{3}$ 的主辐角 $\mathrm{Arg}(z) \in (-\pi, \pi]$（检查是否落入 $\arctan$ 象限陷阱！）。
2. **欧拉公式求复数幂**：利用复指数主值定义 $i = e^{i\frac{\pi}{2}}$，计算主值 $i^i$ 的精确数值——它是虚数还是**纯实数**？！

#### 🟡 计算与手推证明题
3. **复数代数证明（单位圆上的纯虚数判定）**：设复数 $z \in \mathbb{C}$ 满足 $|z| = 1$ 且 $z \neq -1$。利用共轭运算（定理 4.2）无跳步证明：
   $$w := \frac{z - 1}{z + 1}$$
   是一个**纯虚数**（即 $\mathrm{Re}(w) = 0$，等价于 $\bar{w} = -w$）！并解释它的初中几何意义（*提示：直径所对的圆周角！*）。
4. **单位根因式分解恒等式**：设 $n \ge 2$，$\omega_n = e^{i\frac{2\pi}{n}}$。利用多项式分解 $z^n - 1 = \prod_{k=0}^{n-1} (z - \omega_n^k)$，两行严格证明两个精妙恒等式：
   - （a）$\displaystyle \prod_{k=1}^{n-1} (1 - \omega_n^k) = n$；
   - （b）由此取模推导出著名的正弦连乘公式：$\displaystyle \prod_{k=1}^{n-1} \sin\!\left(\frac{k\pi}{n}\right) = \frac{n}{2^{n-1}}$！（*提示：$|1 - e^{i\alpha}| = 2\sin(\alpha/2)$ 对 $\alpha \in (0, 2\pi)$！*）
5. **反双曲函数微积分闭环**：利用 $\mathrm{artanh}(y) = \frac{1}{2}\ln\!\left(\frac{1 + y}{1 - y}\right)$（$|y| < 1$），严格推导其导数 $\frac{d}{dy}\mathrm{artanh}(y) = \frac{1}{1 - y^2}$，并对比 $(\arctan y)' = \frac{1}{1 + y^2}$！

#### 🔵 Python 探索与验证题
6. 打开 [`scripts/ch04_complex_euler_hyperbolic.py`](../scripts/ch04_complex_euler_hyperbolic.py)：
   - 将第 32 行的 `N_ROOTS` 改为奇数（例如 `N_ROOTS = 5` 或 `7`），重新运行脚本观察正五/七边形顶点分布与终端正交求和律误差；
   - 顺便在脚本末尾加 2 行 Python 代码，数值验证练习 4（b）中的正弦连乘公式 $\prod_{k=1}^{n-1}\sin(k\pi/n) = n / 2^{n-1}$ 对 $n = 3, 5, 8, 12$ 是否精确到 $10^{-15}$！

---

<details>
<summary><strong>点击查看全部练习的分步参考解答（请先独立思考后再展开）</strong></summary>

#### 练习 1 解答
- **（a）假！** 反例：取 $z = i$，则 $z^2 = -1$，但 $|z|^2 = 1^2 = 1 \neq -1$。正确恒等式是 $z\bar{z} = |z|^2$（仅当 $z \in \mathbb{R}$ 时 $z^2 = |z|^2$）。
- **（b）真！** 由定理 4.2（5），等号成立 $\iff z_1\bar{z}_2 \in \mathbb{R}_+$。因 $z_1, z_2 \neq 0$，必存在正实数 $c > 0$ 使 $z_1\bar{z}_2 = c$，两边同乘 $z_2$ 得 $z_1 |z_2|^2 = c z_2 \implies z_2 = \frac{|z_2|^2}{c} z_1$。令 $\lambda := \frac{|z_2|^2}{c} > 0$，得证！
- **（c）**：$a = -1 < 0,\; b = -\sqrt{3} < 0$，位于**第三象限**！若误用 $\arctan(\sqrt{3}) = \frac{\pi}{3}$ 就落入第一象限了。由 $\mathrm{atan2}$ 公式第三支：
  $$\mathrm{Arg}(-1 - i\sqrt{3}) = \arctan(\sqrt{3}) - \pi = \frac{\pi}{3} - \pi = -\frac{2\pi}{3} \in (-\pi, \pi]$$
  检验：$|z| = 2$，$2\bigl(\cos(-\frac{2\pi}{3}) + i\sin(-\frac{2\pi}{3})\bigr) = 2(-\frac{1}{2} - i\frac{\sqrt{3}}{2}) = -1 - i\sqrt{3}$，精确无误！

#### 练习 2 解答
将主值 $i = e^{i\frac{\pi}{2}}$ 代入复幂定义 $w^c = e^{c \ln w}$：
$$i^i = \bigl(e^{i\frac{\pi}{2}}\bigr)^i = e^{i \cdot i\frac{\pi}{2}} = e^{-\frac{\pi}{2}} \approx 0.207879576\dots$$
**居然是一个千真万确的正实数！**（若计入复对数的全部多值分支 $\ln i = i(\frac{\pi}{2} + 2\pi k)$，则 $i^i$ 的全部值 $e^{-\frac{\pi}{2} - 2\pi k}$ 全都是正实数！）

#### 练习 3 解答
因为 $|z| = 1$，有 $z\bar{z} = 1 \implies \bar{z} = \frac{1}{z}$。计算 $w = \frac{z - 1}{z + 1}$ 的共轭（利用共轭保加减除）：
$$\bar{w} = \frac{\bar{z} - 1}{\bar{z} + 1} = \frac{\frac{1}{z} - 1}{\frac{1}{z} + 1} = \frac{1 - z}{1 + z} = -\frac{z - 1}{z + 1} = -w$$
由 $\bar{w} = -w$ 得 $2\mathrm{Re}(w) = w + \bar{w} = 0 \implies \mathrm{Re}(w) = 0$，故 $w$ 是纯虚数！
*几何意义*：复数 $z - 1$ 是从点 $A(1, 0)$ 指向圆周点 $P(z)$ 的向量，$z + 1$ 是从点 $B(-1, 0)$ 指向 $P(z)$ 的向量；商 $\frac{z-1}{z+1}$ 为纯虚数说明两向量辐角差为 $\pm\frac{\pi}{2}$，即**向量 $AP \perp BP$——这正是泰勒斯定理：圆的直径所对的圆周角恒为直角！** $\blacksquare$

#### 练习 4 解答
- **（a）**：因为 $1, \omega_n, \dots, \omega_n^{n-1}$ 是多项式 $z^n - 1$ 的全部 $n$ 个互异根，有恒等式：
  $$z^n - 1 = (z - 1)\prod_{k=1}^{n-1} (z - \omega_n^k)$$
  另一方面，由等比求和公式有 $z^n - 1 = (z - 1)(1 + z + z^2 + \cdots + z^{n-1})$。两边消去多项式因式 $(z - 1)$，得到对一切 $z \in \mathbb{C}$ 成立的多项式恒等式：
  $$\prod_{k=1}^{n-1} (z - \omega_n^k) = 1 + z + z^2 + \cdots + z^{n-1}$$
  令 $z = 1$ 代入两边，立得：
  $$\prod_{k=1}^{n-1} (1 - \omega_n^k) = \underbrace{1 + 1 + \cdots + 1}_{n \text{ 项}} = n \quad \blacksquare$$
- **（b）**：对（a）式两边取模并利用模的乘法性，得 $\prod_{k=1}^{n-1} |1 - \omega_n^k| = n$。
  计算每一项 $|1 - e^{i\alpha}|$（其中 $\alpha = \frac{2\pi k}{n} \in (0, 2\pi)$，故 $\frac{\alpha}{2} = \frac{k\pi}{n} \in (0, \pi) \implies \sin(\frac{\alpha}{2}) > 0$）：
  $$|1 - e^{i\alpha}| = \bigl|e^{i\frac{\alpha}{2}}(e^{-i\frac{\alpha}{2}} - e^{i\frac{\alpha}{2}})\bigr| = 1 \cdot \bigl|-2i\sin\!\left(\frac{\alpha}{2}\right)\bigr| = 2\sin\!\left(\frac{\alpha}{2}\right) = 2\sin\!\left(\frac{k\pi}{n}\right)$$
  代入连乘号（共 $n - 1$ 个因子 $2$）：
  $$2^{n-1} \prod_{k=1}^{n-1} \sin\!\left(\frac{k\pi}{n}\right) = n \implies \prod_{k=1}^{n-1} \sin\!\left(\frac{k\pi}{n}\right) = \frac{n}{2^{n-1}} \quad \blacksquare$$

#### 练习 5 解答
利用对数拆分 $\mathrm{artanh}(y) = \frac{1}{2}\bigl[\ln(1 + y) - \ln(1 - y)\bigr]$（$|y| < 1$ 时真数均严格正），逐项求导：
$$\frac{d}{dy}\mathrm{artanh}(y) = \frac{1}{2}\left(\frac{1}{1 + y} - \frac{-1}{1 - y}\right) = \frac{1}{2}\cdot\frac{(1 - y) + (1 + y)}{(1 + y)(1 - y)} = \frac{1}{1 - y^2} \quad \blacksquare$$
对比 $(\arctan y)' = \frac{1}{1 + y^2}$：正负号一翻，圆函数与双曲函数的镜像对称性再次惊艳重现！

#### 练习 6 解答
即使 `N_ROOTS = 5`（奇数，不再有成对相反顶点两两抵消！），正五边形 5 条径向向量的合力依然严格归零（数值误差 $\sim 10^{-15}$），因为旋转 $\frac{2\pi}{5}$ 后合力不变的唯一平面向量只有零向量！
验证正弦连乘公式的 2 行代码：
```python
for n in [3, 5, 8, 12]:
    lhs = np.prod([np.sin(k * np.pi / n) for k in range(1, n)])
    print(f"n={n:>2d}: LHS={lhs:.15f}, n/2^(n-1)={n / 2**(n-1):.15f}, 误差={abs(lhs - n/2**(n-1)):.2e}")
```
实跑结果在 $n = 3, 5, 8, 12$ 下误差均在 $10^{-16}$ 机器精度量级！

</details>
