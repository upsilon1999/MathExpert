# 第 10 章：向量空间、子空间、基与维数

> **第 3 卷 · 线性代数与矩阵论（1 / 9 · 本卷开篇）**

---

## 1. 章节导读与知识坐标

- **前置依赖**：[第 01 章：数理逻辑、证明方法与集合论语言](./ch01_logic_proofs_sets.md)（数学归纳法、反证法、集合运算与**等价关系/商集划分**——将在本章商空间 $V/U$ 中大放异彩！）、[第 02 章：映射、函数、实数完备性与上下确界](./ch02_maps_reals_sup_inf.md)（双射与唯一性语言）、[第 04 章：复数代数、欧拉公式与三角/双曲函数](./ch04_complex_euler_hyperbolic.md)（复数域 $\mathbb{C}$ 运算），以及第 2 卷积累的连续函数空间 $C([a, b])$、光滑测试函数空间 $C_c^\infty(\mathbb{R})$ 与泰勒多项式（将作为非箭头向量空间的绝佳典范！）。
- **本章核心问题**：
  1. 为什么现代数学不再把“向量”狭隘地定义为“带箭头的线段”或“一排数字”，而是抽离出**向量空间八条公理**？同一集合（例如 $\mathbb{C}^2$）仅仅把标量域从 $\mathbb{C}$ 换成 $\mathbb{R}$，为什么它的维数就会凭空翻倍？
  2. 凭什么一个有限维向量空间里，**随便怎么换基底，基向量的个数永远一模一样**？我们能否在完全不借用矩阵消元或行列式（绝不循环论证！）的前提下，仅凭公理严格证明 **Steinitz 替换定理**与**维数良定义性**？
  3. 为什么两个子空间的**并集 $U \cup W$** 几乎总不是子空间，必须引入**和空间 $U + W$** 与 **Grassmann 维数公式**？当扩展到三个子空间时，为何“两两交集都是 $\{\mathbf{0}\}$”仍不足以构成**直和**？又该如何像“压扁平行千层饼”一样，彻底看懂令无数论文读者望而生畏的**商空间 $V / U$**？
- **本章知识清单**：
  - 实/复**向量空间八公理**、标量域 $\mathbb{F} \in \{\mathbb{R}, \mathbb{C}\}$ 的决定性影响、六大抽象/具体向量空间模型；
  - **子空间**一步判别法、几何过原点本质、子空间交恒封闭而**并封闭 $\iff$ 互相包含**的充要定理；
  - **线性组合**、**张成空间 $\mathrm{span}(S)$**、**线性无关/相关**与核心引擎——**线性相关引理（Linear Dependence Lemma）**；
  - **基（Basis）**的四大等价刻画、**有序基坐标 $[\mathbf{v}]_{\mathcal{B}}$ 唯一性**、**Steinitz 替换定理**、**维数良定义性**、基扩充/张成组缩减与满维数快捷判别；
  - 子空间的和 $U + W$、**Grassmann 维数公式 $\dim(U + W) = \dim U + \dim W - \dim(U \cap W)$**、**直和 $U \oplus W$**（含三子空间两两交零反例）与补子空间存在性；
  - **商空间 $V / U$**（等价类陪集 $\mathbf{v} + U$、运算**良定义性**完整证明、平行塌缩几何直觉与**商空间维数定理 $\dim(V / U) = \dim V - \dim U$**）。

---

## 2. 从已知出发：打破“向量 = 箭头”的思维天花板

高中解析几何和物理课留给我们的第一印象往往是：“向量就是平面或三维空间里一根带方向和长度的箭头，写成 $(x, y)$ 或 $(x, y, z)$。”

但一踏入现代数学与前沿论文，你会立刻发现一个令人震撼的现象：**多项式、矩阵、连续函数、无穷数列、微分方程的解集、甚至概率测度的线性组合，全都被数学家当作“向量”来处理！** 为什么？

回想一下我们在第 2 卷（Ch 05–09）里不知不觉用过多少次“线性叠加”：
- 两个连续函数 $f, g \in C([a, b])$ 相加 $f + g$ 仍然连续，乘上常数 $c \in \mathbb{R}$ 得到 $cf$ 仍然连续；
- 两个在 $x_0$ 可导的函数相加仍可导，求导算子满足 $(af + bg)' = af' + bg'$；
- 两个 Riemann 可积函数相加仍可积，积分算子满足 $\int (af + bg) = a\int f + b\int g$；
- 两个紧支集光滑测试函数 $\varphi, \psi \in C_c^\infty(\mathbb{R})$ 的任意线性组合仍是测试函数！

数学家敏锐地洞察到：**把这些形态迥异的对象拧成同一套理论的，绝不是它们“长得像不像箭头”，而是它们都支持“加法”与“数乘”这两种封闭且规矩的运算！** 只要把这两种运算遵守的 8 条基本游戏规则写下来，后面关于“基、坐标、维数、线性变换、特征值、投影”的成百上千条宏伟定理，就可以**一次性同时对箭头、数组、矩阵、多项式、函数和算子全部生效**！

这就是本卷开篇的核心升级：**从具体计算技巧，跃迁到结构化的空间与算子思维**。

---

## 3. 核心直觉与几何图像

### 直觉 1：子空间 = 锁死在原点的“自给自足的线性世界”
在 $\mathbb{R}^3$ 中（见后文图 1 左图），一根穿过原点的直线或一张穿过原点的平面，就是一个**子空间**：无论你把里面的向量怎么首尾相接（加法）或拉长压扁翻方向（数乘），你永远逃不出这根直线或这张平面！相反，一张**没过原点**的平面（如 $z = 1$）绝不是子空间——把里面的向量乘以 $0$ 瞬间就掉出了平面！
- **线性相关退化的几何真容**：在图 1 左图的蓝色平面 $U$ 上，两个不共线的向量 $\mathbf{u}_1, \mathbf{u}_2$ 已经撑满了整张二维平面；一旦你再加进第三个与它们共面的向量 $\mathbf{u}_3 = 0.85\mathbf{u}_1 - 0.4\mathbf{u}_2$，它压根提供不了任何冲出平面的新维度，于是 3 个向量张成的空间发生“维数塌陷”，依然只是 2 维平面而非整个 $\mathbb{R}^3$！
- **Grassmann 维数直觉**：两张过原点的 2 维平面 $U$ 和 $W$ 在 $\mathbb{R}^3$ 中相交于一条绿色 1 维直线 $U \cap W$。二者联手能撑满整个 3 维空间，为什么不是 $2 + 2 = 4$ 维？因为交线 $U \cap W$ 的那 1 个维度被两张平面**重复数了两次**，扣除重复计数恰好得到 $\dim(U + W) = 2 + 2 - 1 = 3$！

### 直觉 2：向量是客观本体，坐标只是选定基底后的“门牌号”
请看后文图 1 右图：红色箭头 $\mathbf{v}$ 客观地插在二维平面上。
- 如果你选用常规的灰色直角网格（标准基 $\mathcal{E} = (\mathbf{e}_1, \mathbf{e}_2)$），要从原点走到红点，得往右走 $3.5$ 步、往上走 $2.5$ 步，所以它的坐标是 $[\mathbf{v}]_{\mathcal{E}} = (3.5, 2.5)^\top$；
- 如果你换一套蓝橙两色的斜交平行四边形网格（新基 $\mathcal{B} = (\mathbf{b}_1, \mathbf{b}_2)$），从原点沿着 $\mathbf{b}_1$ 迈 $2$ 步、再沿着 $\mathbf{b}_2$ 迈 $1$ 步就一分不差地撞上红点，于是同一个向量在新基下的坐标瞬间变成极其干净的 $[\mathbf{v}]_{\mathcal{B}} = (2, 1)^\top$！
记住线性代数最根本的哲学：**几何实体 $\mathbf{v}$ 独立于坐标系而存在；选一组“基”，就是给空间铺一套无冗余、无死角的平行四边形网格，让每个点获得唯一的一串门牌号（坐标）！**

### 直觉 3：直和 = “零冗余的唯一拆解”，谨防三子空间陷阱
想要把整个空间拆成几个更简单的子空间 $U_1, \dots, U_k$ 的**直和**，核心诉求是：**空间里每个向量只能以唯一的方式拆成各子空间分量之和**。
- 在后文图 2 左图中，$x$ 轴 $U_1$ 与 $y$ 轴 $U_2$ 联手构成直和 $\mathbb{R}^2 = U_1 \oplus U_2$，任何点都有唯一的横纵拆解；
- 可一旦贪心多塞进第三条过原点斜线 $U_3$（$y = x$），尽管三条直线**两两交集都是孤零零的原点 $\{\mathbf{0}\}$**，目标向量 $(2, 2)^\top$ 却立刻有了无穷多种合法拆法（沿直角走 $(2,0)+(0,2)+(0,0)$，或直接斜走 $(0,0)+(0,0)+(2,2)$）——因为 $U_3$ 已经完全落在 $U_1 + U_2$ 里面了！

### 直觉 4：商空间 $V / U$ = “戴上近视镜，把平行于 $U$ 的整片空间捏成一个点”
商空间听起来极度抽象，其实几何画面简单得像切千层饼（见后文图 2 右图）：
- 在 $\mathbb{R}^2$ 里先选定一条过原点的蓝色直线子空间 $U$。现在规定：**只要两个向量之差 $\mathbf{v}' - \mathbf{v}$ 沿着 $U$ 的方向（即 $\mathbf{v}' - \mathbf{v} \in U$），我们就“故意忽略沿 $U$ 方向的差异”，把它们视为同一个对象！**
- 这样一来，每一条平行于 $U$ 的仿射直线 $\mathbf{v} + U$（称为**陪集**）里的无穷多个点全被粘成了一个整体；整个二维平面被切成了互不相交的一叠平行线！
- 把每条平行线捏成一个红点（沿着横截红线计数），二维平面瞬间塌缩成了一条**一维直线**，维数恰好从 $2$ 降到了 $2 - 1 = 1$！

---

## 4. 严谨定义、核心定理与无跳步推导

### 4.1 向量空间八公理、基础推论与标量域的作用

在全书第 3 卷中，我们用 $\mathbb{F}$ 统一表示**标量域（Scalar Field）**，除非特别说明，$\mathbb{F}$ 总代表实数域 $\mathbb{R}$ 或复数域 $\mathbb{C}$。（*之所以同时兼容 $\mathbb{R}$ 和 $\mathbb{C}$，是因为第 15 章求实矩阵特征值时必然会自然溢出到复数域 $\mathbb{C}$！*）

**定义 10.1（向量空间，Vector Space）**
设 $V$ 是一个非空集合（其元素统称为**向量**），配有**向量加法** $+ : V \times V \to V$（对任意 $\mathbf{u}, \mathbf{v} \in V$ 唯一给出 $\mathbf{u} + \mathbf{v} \in V$）与**标量乘法（数乘）** $\cdot : \mathbb{F} \times V \to V$（对任意 $a \in \mathbb{F}, \mathbf{v} \in V$ 唯一给出 $a\mathbf{v} \in V$）。若这两项**封闭运算**对一切 $\mathbf{u}, \mathbf{v}, \mathbf{w} \in V$ 与一切 $a, b \in \mathbb{F}$ 满足以下 **八条公理**，则称 $(V, +, \cdot)$ 为**数域 $\mathbb{F}$ 上的向量空间**（简记为 $\mathbb{F}$-向量空间）：

| 类别 | 编号 | 公理名称 | 精确数学表达式 |
| :---: | :---: | :--- | :--- |
| **加法四公理** | (A1) | 加法交换律 | $\mathbf{u} + \mathbf{v} = \mathbf{v} + \mathbf{u}$ |
| | (A2) | 加法结合律 | $(\mathbf{u} + \mathbf{v}) + \mathbf{w} = \mathbf{u} + (\mathbf{v} + \mathbf{w})$ |
| | (A3) | 加法零元存在性 | $\exists \mathbf{0} \in V,\; \forall \mathbf{v} \in V,\; \mathbf{v} + \mathbf{0} = \mathbf{v}$ |
| | (A4) | 加法逆元（负向量）存在性 | $\forall \mathbf{v} \in V,\; \exists (-\mathbf{v}) \in V,\; \mathbf{v} + (-\mathbf{v}) = \mathbf{0}$ |
| **数乘四公理** | (M1) | 数乘结合律 | $a(b\mathbf{v}) = (ab)\mathbf{v}$ |
| | (M2) | 数乘单位元律 | $1\mathbf{v} = \mathbf{v}$（其中 $1$ 为 $\mathbb{F}$ 的乘法单位元） |
| | (M3) | 对向量加法的分配律 | $a(\mathbf{u} + \mathbf{v}) = a\mathbf{u} + a\mathbf{v}$ |
| | (M4) | 对标量加法的分配律 | $(a + b)\mathbf{v} = a\mathbf{v} + b\mathbf{v}$ |

> 💡 **为什么不能少写任何一条？（公理的严密推演演示）**
> 看似理所当然的“$0\mathbf{v} = \mathbf{0}$”与“$(-1)\mathbf{v} = -\mathbf{v}$”并没有列在八公理里，因为它们可以从八公理**无跳步严格推出**：
> 1. **零向量唯一**：若 $\mathbf{0}$ 与 $\mathbf{0}'$ 均满足 (A3)，则 $\mathbf{0} \stackrel{\text{(A3)}}{=} \mathbf{0} + \mathbf{0}' \stackrel{\text{(A1)}}{=} \mathbf{0}' + \mathbf{0} \stackrel{\text{(A3)}}{=} \mathbf{0}'$；
> 2. **负向量唯一**：若 $\mathbf{v} + \mathbf{w}_1 = \mathbf{0}$ 且 $\mathbf{v} + \mathbf{w}_2 = \mathbf{0}$，则 $\mathbf{w}_1 = \mathbf{w}_1 + \mathbf{0} = \mathbf{w}_1 + (\mathbf{v} + \mathbf{w}_2) = (\mathbf{w}_1 + \mathbf{v}) + \mathbf{w}_2 = \mathbf{0} + \mathbf{w}_2 = \mathbf{w}_2$；
> 3. **标量 $0$ 乘任意向量得零向量（$0\mathbf{v} = \mathbf{0}$）**：由 $\mathbb{F}$ 中 $0 + 0 = 0$ 与 (M4) 得 $0\mathbf{v} = (0 + 0)\mathbf{v} = 0\mathbf{v} + 0\mathbf{v}$；两边同加 $0\mathbf{v}$ 的负元 $-(0\mathbf{v})$ 并用 (A2)(A3)(A4)，立得 $\mathbf{0} = 0\mathbf{v}$！同理用 (M3) 立证 **$a\mathbf{0} = \mathbf{0}$**；
> 4. **$(-1)\mathbf{v} = -\mathbf{v}$**：由 (M2)(M4) 及第 3 条，$\mathbf{v} + (-1)\mathbf{v} = 1\mathbf{v} + (-1)\mathbf{v} = (1 + (-1))\mathbf{v} = 0\mathbf{v} = \mathbf{0}$，由负向量唯一性立得 $(-1)\mathbf{v} = -\mathbf{v}$！
> 5. **零乘积律**：若 $c\mathbf{v} = \mathbf{0}$，则必有 $c = 0$ 或 $\mathbf{v} = \mathbf{0}$！（证：若 $c \neq 0$，因 $\mathbb{F}$ 是域存在倒数 $c^{-1}$，两边左乘 $c^{-1}$ 并用 (M1)(M2) 得 $\mathbf{v} = 1\mathbf{v} = (c^{-1}c)\mathbf{v} = c^{-1}(c\mathbf{v}) = c^{-1}\mathbf{0} = \mathbf{0}$！）
> *(反例思考：若强行把 $\mathbb{R}^2$ 的数乘改成 $c \odot (x, y) := (cx, 0)$，它满足除 (M2) 外全部七条公理，唯独打破 $1\odot(x, y) = (x, 0) \neq (x, y)$，可见 (M2) 绝非摆设！)*

#### 六大核心向量空间画廊（彻底突破“箭头”局限）
1. **标准列向量空间 $\mathbb{F}^n$**：$\mathbb{R}^n$ 与 $\mathbb{C}^n$（全书默认列向量 $\mathbf{x} = (x_1, \dots, x_n)^\top$），逐分量加法与数乘；
2. **矩阵空间 $\mathbb{F}^{m \times n}$**：所有 $m \times n$ 矩阵按逐元素加法与数乘构成向量空间（后文还将看到对称矩阵集 $\mathbb{S}^n$ 也是其子空间！）；
3. **多项式空间 $\mathcal{P}_n(\mathbb{F})$ 与 $\mathcal{P}(\mathbb{F})$**：次数不超过 $n$ 的多项式全体 $\mathcal{P}_n(\mathbb{F}) := \{a_0 + a_1 t + \cdots + a_n t^n : a_i \in \mathbb{F}\}$（注：零多项式必在其中！），以及所有有限次多项式全体 $\mathcal{P}(\mathbb{F})$；
4. **函数空间 $C([a, b])$、$C^k(\mathbb{R})$ 与 $C_c^\infty(\mathbb{R})$**：第 2 卷见过的闭区间连续函数、$k$ 阶连续可微函数与第 09 章测试函数空间，按逐点加法 $(f+g)(x) = f(x)+g(x)$ 与数乘 $(cf)(x) = c\,f(x)$ 皆为无穷维向量空间；
5. **数列空间 $\mathbb{F}^\mathbb{N}$**：全体无穷数列 $(x_1, x_2, \dots)$ 按逐项加法与数乘构成向量空间（收敛数列与绝对可和级数 $\ell^1$ 均为其子空间，预告第 30 章！）；
6. **非标准运算向量空间 $(\mathbb{R}_{++}, \oplus, \odot)$**：取全体正实数 $V = (0, +\infty)$，标量域 $\mathbb{F} = \mathbb{R}$，定义“加法”为普通乘法 $x \oplus y := xy$，“数乘”为乘幂 $c \odot x := x^c$！
   - 核验一下：零向量竟然是数字 **$1$**（因为 $x \oplus 1 = x \cdot 1 = x$）！向量 $x$ 的“负向量”竟然是 **$1/x$**（因为 $x \oplus (1/x) = 1$）！标量分配律 $(a + b)\odot x = x^{a+b} = x^a x^b = (a\odot x) \oplus (b\odot x)$ 严丝合缝！（本质上是对数映射 $\ln : (\mathbb{R}_{++}, \oplus, \odot) \to (\mathbb{R}, +, \cdot)$ 搬运了结构！）

> ⚠️ **易错陷阱：标量域 $\mathbb{F}$ 绝不是可有可无的装饰品！**
> 考察集合 $V = \mathbb{C}$（全体复数）：
> - 若标量域取 **$\mathbb{F} = \mathbb{C}$**：任何复数 $z$ 都能写成 $z \cdot 1$，只需 **1** 个基向量 $\{1\}$ 就撑满整个 $\mathbb{C}$——因此 $\dim_{\mathbb{C}}(\mathbb{C}) = 1$！
> - 若标量域取 **$\mathbb{F} = \mathbb{R}$**：只允许用**实数**做数乘，此时 $1$ 和 $i$ 无法互相实数倍表出，任意 $z = a \cdot 1 + b \cdot i$（$a, b \in \mathbb{R}$）需要 **2** 个基向量 $\{1, i\}$——因此 $\dim_{\mathbb{R}}(\mathbb{C}) = 2$！
> 一般地，对任意复向量空间 $V$，一旦把标量域限制为实数 $\mathbb{R}$，其维数精确翻倍：**$\dim_{\mathbb{R}}(V) = 2\,\dim_{\mathbb{C}}(V)$**！读论文时务必看清作者写的是“over $\mathbb{R}$”还是“over $\mathbb{C}$”！

---

### 4.2 子空间、一步判别法与交/并运算定理

**定义 10.2（子空间，Subspace）**
设 $V$ 是 $\mathbb{F}$-向量空间，$U \subseteq V$ 是其子集。如果 $U$ 在继承 $V$ 原有的加法与数乘运算下，自身也构成一个 $\mathbb{F}$-向量空间，则称 $U$ 是 $V$ 的**线性子空间（Linear Subspace）**，常记作 $U \le V$（或 $U \subseteq V$ 并注明子空间）。

每次检验子空间都要重验八条公理太繁琐——幸好结合律、交换律、分配律、$1\mathbf{v}=\mathbf{v}$ 对子集天然免费继承，真正需要防备的只有**非空（含零元）**与**对线性组合封闭**！

**定理 10.1（子空间一步判别定理）**
$V$ 的子集 $U \subseteq V$ 是 $V$ 的子空间，**当且仅当**同时满足以下两条：
1. **含零元（等价于非空）**：$\mathbf{0} \in U$（若已知 $U \neq \emptyset$，则由下条取 $a = b = 0$ 亦可自动推出 $\mathbf{0} \in U$）；
2. **线性组合封闭**：$\forall \mathbf{u}, \mathbf{w} \in U,\; \forall a, b \in \mathbb{F},\quad a\mathbf{u} + b\mathbf{w} \in U$。

**完整无跳步证明**：
- **（$\implies$）**：若 $U$ 本身是向量空间，必存在 $U$ 的零元 $\mathbf{0}_U$ 使 $\mathbf{0}_U + \mathbf{0}_U = \mathbf{0}_U$；在母空间 $V$ 中两边同加 $-\mathbf{0}_U$ 得 $\mathbf{0}_U = \mathbf{0}$，故 $\mathbf{0} \in U$！又 $U$ 对加法和数乘分别封闭，故 $a\mathbf{u} \in U,\; b\mathbf{w} \in U \implies a\mathbf{u} + b\mathbf{w} \in U$！
- **（$\Longleftarrow$）**：由条件（2），取 $a = b = 1$ 得加法封闭（$\mathbf{u} + \mathbf{w} \in U$）；取 $b = 0$ 得数乘封闭（$a\mathbf{u} \in U$）；由条件（1），零元 $\mathbf{0} \in U$，满足 (A3)；对任意 $\mathbf{u} \in U$，在（2）中取 $a = -1, b = 0$ 得 $-\mathbf{u} = (-1)\mathbf{u} \in U$，满足 (A4)！其余公理 (A1)(A2)(M1)–(M4) 对 $V$ 中所有元素成立，当然对其子集 $U$ 成立！$\blacksquare$

> 💡 **几何警觉：区分“子空间”与“仿射子空间”**
> 在 $\mathbb{R}^2$ 中，直线 $L_1 = \{(x, y)^\top : y = 2x\}$ 过原点，是子空间；而平行平移后的直线 $L_2 = \{(x, y)^\top : y = 2x + 1\}$ 不含 $(0, 0)^\top$，**绝不是子空间**（它是**仿射子空间** $(0, 1)^\top + L_1$，将在 4.6 节与第 50 章凸分析中反复出现！）。同理，齐次线性方程组 $\mathbf{Ax} = \mathbf{0}$ 的解集是子空间，而非齐次方程组 $\mathbf{Ax} = \mathbf{b}$（$\mathbf{b} \neq \mathbf{0}$）的解集不是子空间！

---

**定理 10.2（子空间的交恒为子空间，而并集几乎总不是子空间！）**
设 $V$ 是 $\mathbb{F}$-向量空间。
1. **任意交封闭**：设 $\{U_\alpha\}_{\alpha \in I}$ 是 $V$ 的任意一族（可有限可无穷）子空间，则它们的交集 $\displaystyle \bigcap_{\alpha \in I} U_\alpha$ 必为 $V$ 的子空间；
2. **并集封闭充要条件**：设 $U, W$ 是 $V$ 的两个子空间，则 $U \cup W$ 是 $V$ 的子空间 **当且仅当 $U \subseteq W$ 或 $W \subseteq U$**！

**完整无跳步证明**：
1. 对每个 $\alpha \in I$ 均有 $\mathbf{0} \in U_\alpha$，故 $\mathbf{0} \in \bigcap_{\alpha \in I} U_\alpha$。任取 $\mathbf{u}, \mathbf{w} \in \bigcap_{\alpha \in I} U_\alpha$ 与 $a, b \in \mathbb{F}$：对每个 $\alpha \in I$ 均有 $\mathbf{u}, \mathbf{w} \in U_\alpha$，因 $U_\alpha$ 是子空间故 $a\mathbf{u} + b\mathbf{w} \in U_\alpha$；由于这对所有 $\alpha \in I$ 成立，立得 $a\mathbf{u} + b\mathbf{w} \in \bigcap_{\alpha \in I} U_\alpha$！由定理 10.1 证毕！
2. - **（$\Longleftarrow$）**：若 $U \subseteq W$，则 $U \cup W = W$ 是子空间；若 $W \subseteq U$，则 $U \cup W = U$ 是子空间。
   - **（$\implies$，反证法！）**：假设 $U \cup W$ 是子空间，却既不满足 $U \subseteq W$ 也不满足 $W \subseteq U$。那么：
     - 由 $U \not\subseteq W$，存在向量 $\mathbf{u} \in U$ 使得 $\mathbf{u} \notin W$；
     - 由 $W \not\subseteq U$，存在向量 $\mathbf{w} \in W$ 使得 $\mathbf{w} \notin U$。
     因为 $\mathbf{u}, \mathbf{w} \in U \cup W$ 且 $U \cup W$ 是子空间，必有它们的和 **$\mathbf{u} + \mathbf{w} \in U \cup W$**，即要么 $\mathbf{u} + \mathbf{w} \in U$，要么 $\mathbf{u} + \mathbf{w} \in W$！
     - 若 $\mathbf{u} + \mathbf{w} \in U$：因 $\mathbf{u} \in U$ 且 $U$ 对减法封闭，立得 $\mathbf{w} = (\mathbf{u} + \mathbf{w}) - \mathbf{u} \in U$，与 $\mathbf{w} \notin U$ 矛盾！
     - 若 $\mathbf{u} + \mathbf{w} \in W$：因 $\mathbf{w} \in W$ 且 $W$ 对减法封闭，立得 $\mathbf{u} = (\mathbf{u} + \mathbf{w}) - \mathbf{w} \in W$，与 $\mathbf{u} \notin W$ 矛盾！
     两种可能全盘崩溃，故必有 $U \subseteq W$ 或 $W \subseteq U$！$\blacksquare$

*(直观例子：$\mathbb{R}^2$ 中 $x$ 轴与 $y$ 轴的并集是一个“十字架”，$(1, 0)^\top$ 和 $(0, 1)^\top$ 都在十字架上，但它们的和 $(1, 1)^\top$ 已经飞出了十字架！)*

---

### 4.3 线性组合、张成空间与线性相关引理

**定义 10.3（线性组合与张成空间，Linear Combination & Span）**
设 $S \subseteq V$ 是向量空间 $V$ 的任意子集。
1. 形如 $c_1 \mathbf{v}_1 + c_2 \mathbf{v}_2 + \cdots + c_m \mathbf{v}_m$（其中 $m \in \mathbb{Z}_+,\; \mathbf{v}_1, \dots, \mathbf{v}_m \in S,\; c_1, \dots, c_m \in \mathbb{F}$）的**有限和**，称为 $S$ 中向量的一个**线性组合（Linear Combination）**。
2. $S$ 中向量所有可能线性组合组成的集合，称为 $S$ 的**张成空间（Span，又称线性包）**，记作 $\mathrm{span}(S)$（若 $S = \{\mathbf{v}_1, \dots, \mathbf{v}_m\}$ 为有限集，常简记作 $\mathrm{span}(\mathbf{v}_1, \dots, \mathbf{v}_m)$；特别约定空集的张成空间 $\mathrm{span}(\emptyset) := \{\mathbf{0}\}$！）。若 $\mathrm{span}(S) = V$，称 $S$ **张成（Spans）** $V$，或 $S$ 是 $V$ 的一个张成组。

**基础性质（$\mathrm{span}(S)$ 是包含 $S$ 的最小子空间）**：
1. $\mathrm{span}(S)$ 必为 $V$ 的子空间且 $S \subseteq \mathrm{span}(S)$（任意两个有限线性组合的线性组合仍是有限线性组合，且 $0\mathbf{v} = \mathbf{0} \in \mathrm{span}(S)$）；
2. 若 $W$ 是 $V$ 的任意包含 $S$ 的子空间（$S \subseteq W$），则必有 $\mathrm{span}(S) \subseteq W$（因 $W$ 对加法和数乘封闭，归纳即知 $S$ 的一切有限线性组合皆落于 $W$ 内）。因此 $\mathrm{span}(S)$ 恰好等于包含 $S$ 的所有子空间之交！

---

**定义 10.4（线性无关与线性相关，Linear Independence & Dependence）**
设 $(\mathbf{v}_1, \dots, \mathbf{v}_m)$ 是 $V$ 中的有限向量列表（$m \ge 1$）。
- 如果向量方程
  $$c_1 \mathbf{v}_1 + c_2 \mathbf{v}_2 + \cdots + c_m \mathbf{v}_m = \mathbf{0} \qquad (c_1, \dots, c_m \in \mathbb{F})$$
  **只有全零解（平凡解）** $c_1 = c_2 = \cdots = c_m = 0$，则称 $(\mathbf{v}_1, \dots, \mathbf{v}_m)$ **线性无关（Linearly Independent）**。（*大白话本质：这组向量里没有任何一个多余的“跟屁虫”，谁也别想靠别人线性凑出来！*）
- 反之，如果存在**不全为零**的标量 $c_1, \dots, c_m \in \mathbb{F}$ 使得 $c_1 \mathbf{v}_1 + \cdots + c_m \mathbf{v}_m = \mathbf{0}$，则称 $(\mathbf{v}_1, \dots, \mathbf{v}_m)$ **线性相关（Linearly Dependent）**。
- *(约定：空列表 $\emptyset$ 视为线性无关；无穷集合 $S$ 称为线性无关，当且仅当它的每一个有限子集均线性无关！)*

> ⚠️ **两条立即可查的“秒杀判据”与一大经典雷区**：
> - **含零必相关**：只要列表里包含零向量 $\mathbf{0}$（例如 $\mathbf{v}_1 = \mathbf{0}$），立即可取 $1\cdot\mathbf{0} + 0\mathbf{v}_2 + \cdots + 0\mathbf{v}_m = \mathbf{0}$，必然线性相关！
> - **子集遗传性**：线性无关组的任意子集必仍线性无关；含线性相关子集的更大列表必仍线性相关！
> - **⚠️ 雷区：两两线性无关 $\neq$ 整体线性无关！** 例如 $\mathbb{R}^2$ 中的三个向量 $\mathbf{v}_1 = (1, 0)^\top,\; \mathbf{v}_2 = (0, 1)^\top,\; \mathbf{v}_3 = (1, 1)^\top$：任意挑两个都不共线（两两线性无关），但整体满足 $1\cdot\mathbf{v}_1 + 1\cdot\mathbf{v}_2 + (-1)\cdot\mathbf{v}_3 = \mathbf{0}$，线性相关！

---

接下来登场的是整章——乃至整套抽象线性代数维数理论——最核心的引擎引理！

**核心引理（线性相关引理，Linear Dependence Lemma）**
设向量列表 $(\mathbf{v}_1, \dots, \mathbf{v}_m)$ 在 $V$ 中**线性相关**。则存在某个下标 $r \in \{1, 2, \dots, m\}$ 使得：
1. $\mathbf{v}_r \in \mathrm{span}(\mathbf{v}_1, \dots, \mathbf{v}_{r - 1})$（特别地，当 $r = 1$ 时意味着 $\mathbf{v}_1 \in \mathrm{span}(\emptyset) = \{\mathbf{0}\}$，即 $\mathbf{v}_1 = \mathbf{0}$；若已知 $\mathbf{v}_1 \neq \mathbf{0}$，则必有 $r \ge 2$！）；
2. 从列表中**删去 $\mathbf{v}_r$ 后，张成空间丝毫不变**：
   $$\mathrm{span}(\mathbf{v}_1, \dots, \mathbf{v}_{r - 1}, \mathbf{v}_{r + 1}, \dots, \mathbf{v}_m) = \mathrm{span}(\mathbf{v}_1, \dots, \mathbf{v}_m)$$

**完整无跳步证明**：
1. 因 $(\mathbf{v}_1, \dots, \mathbf{v}_m)$ 线性相关，存在不全为零的标量 $c_1, \dots, c_m \in \mathbb{F}$ 使 $c_1\mathbf{v}_1 + \cdots + c_m\mathbf{v}_m = \mathbf{0}$。
2. 令 **$r := \max\{i \in \{1, \dots, m\} : c_i \neq 0\}$** 为所有非零系数中**最大的下标**！（因为系数不全为零，该有限非空整数集必有唯一最大值 $r$！）于是 $c_r \neq 0$，且所有下标 $> r$ 的系数全为 $0$，方程简化为：
   $$c_1 \mathbf{v}_1 + \cdots + c_{r - 1} \mathbf{v}_{r - 1} + c_r \mathbf{v}_r = \mathbf{0}$$
   - 若 $r = 1$：方程变为 $c_1\mathbf{v}_1 = \mathbf{0}$ 且 $c_1 \neq 0$，由零乘积律得 $\mathbf{v}_1 = \mathbf{0} \in \mathrm{span}(\emptyset)$；
   - 若 $r \ge 2$：移项并同乘标量倒数 $c_r^{-1} \in \mathbb{F}$，立得：
     $$\mathbf{v}_r = \left(-\frac{c_1}{c_r}\right)\mathbf{v}_1 + \cdots + \left(-\frac{c_{r - 1}}{c_r}\right)\mathbf{v}_{r - 1} \in \mathrm{span}(\mathbf{v}_1, \dots, \mathbf{v}_{r - 1})$$
3. 证删去 $\mathbf{v}_r$ 不改变张成空间：显然“删后的 span $\subseteq$ 原 span”。反之，任取原 span 中的向量 $\mathbf{x} = \sum_{i=1}^m a_i \mathbf{v}_i$，把上式 $\mathbf{v}_r = \sum_{j=1}^{r-1} \left(-\frac{c_j}{c_r}\right)\mathbf{v}_j$（$r=1$ 时直接把 $a_1\mathbf{v}_1 = \mathbf{0}$ 丢掉！）代入 $\mathbf{x}$ 中，即把 $\mathbf{x}$ 改写成了仅含 $\mathbf{v}_1, \dots, \mathbf{v}_{r-1}, \mathbf{v}_{r+1}, \dots, \mathbf{v}_m$ 的线性组合！故双向包含相等！$\blacksquare$

---

### 4.4 基、唯一坐标、Steinitz 替换定理与维数基石

**定义 10.5（基与有序基坐标，Basis & Coordinates）**
向量列表 $\mathcal{B} = (\mathbf{b}_1, \dots, \mathbf{b}_n)$ 称为 $V$ 的一组**（有序）基（Basis）**，如果它同时满足两条黄金条件：
1. $\mathcal{B}$ **线性无关**（无冗余）；
2. $\mathrm{span}(\mathcal{B}) = V$（无死角，张成整个空间）。

**定理 10.3（基的四大等价刻画与坐标唯一性）**
设 $\mathcal{B} = (\mathbf{b}_1, \dots, \mathbf{b}_n)$ 是有限维空间 $V$ 中的向量列表，则以下四个命题**两两等价**：
1. $\mathcal{B}$ 是 $V$ 的一组**基**（线性无关且张成 $V$）；
2. **唯一坐标表示**：$V$ 中的每一个向量 $\mathbf{v}$ 都可以**唯一地**写成 $\mathbf{v} = c_1\mathbf{b}_1 + \cdots + c_n\mathbf{b}_n$（称列向量 $[\mathbf{v}]_{\mathcal{B}} := (c_1, \dots, c_n)^\top \in \mathbb{F}^n$ 为 $\mathbf{v}$ 在有序基 $\mathcal{B}$ 下的**坐标向量**！）；
3. **极大线性无关组**：$\mathcal{B}$ 线性无关，但往 $\mathcal{B}$ 中再添进 $V$ 的任意一个向量 $\mathbf{v}$，所得新列表 $(\mathbf{b}_1, \dots, \mathbf{b}_n, \mathbf{v})$ 必线性相关；
4. **极小张成组**：$\mathcal{B}$ 张成 $V$，但从 $\mathcal{B}$ 中删去任意一个向量 $\mathbf{b}_j$，剩下的 $n - 1$ 个向量不再张成 $V$。

**完整无跳步循环证明**：
- **（1）$\iff$（2）**：
  - （1）$\implies$（2）：因 $\mathcal{B}$ 张成 $V$，存在性成立；若 $\mathbf{v} = \sum_{i=1}^n c_i\mathbf{b}_i = \sum_{i=1}^n d_i\mathbf{b}_i$，两式相减得 $\sum_{i=1}^n (c_i - d_i)\mathbf{b}_i = \mathbf{0}$，由线性无关得 $c_i - d_i = 0 \implies c_i = d_i$（$\forall i$），唯一性成立！
  - （2）$\implies$（1）：存在性直接给出张成 $V$；对 $\mathbf{0} = 0\mathbf{b}_1 + \cdots + 0\mathbf{b}_n$ 应用唯一性，即知 $\sum c_i \mathbf{b}_i = \mathbf{0}$ 唯有全零解，故线性无关！
- **（1）$\iff$（3）**：
  - （1）$\implies$（3）：对任意 $\mathbf{v} \in V$，因 $\mathcal{B}$ 张成 $V$，存在 $c_i$ 使 $\mathbf{v} = \sum c_i\mathbf{b}_i \implies c_1\mathbf{b}_1 + \cdots + c_n\mathbf{b}_n + (-1)\mathbf{v} = \mathbf{0}$，系数不全为零（最后一个是 $-1$！），故线性相关！
  - （3）$\implies$（1）：只需证 $\mathcal{B}$ 张成 $V$。任取 $\mathbf{v} \in V$，由极大性 $(\mathbf{b}_1, \dots, \mathbf{b}_n, \mathbf{v})$ 线性相关，故存在不全为零的 $c_1, \dots, c_n, d$ 使 $\sum c_i\mathbf{b}_i + d\mathbf{v} = \mathbf{0}$。若 $d = 0$，则 $\sum c_i\mathbf{b}_i = \mathbf{0}$ 且 $c_i$ 不全为零，与 $\mathcal{B}$ 线性无关矛盾！故 $d \neq 0$，移项除 $d$ 得 $\mathbf{v} = \sum (-c_i/d)\mathbf{b}_i \in \mathrm{span}(\mathcal{B})$！
- **（1）$\iff$（4）**：
  - （1）$\implies$（4）：若删去 $\mathbf{b}_j$ 后仍张成 $V$，则 $\mathbf{b}_j$ 可被其余 $n - 1$ 个向量线性表出，与 $\mathcal{B}$ 线性无关矛盾！
  - （4）$\implies$（1）：反证！若 $\mathcal{B}$ 线性相关，由**线性相关引理**，必可删去某个 $\mathbf{b}_r$ 而不改变张成空间，即剩下的 $n - 1$ 个向量依然张成 $V$，与极小性矛盾！$\blacksquare$

---

现在，我们不借用任何矩阵消元或行列式，仅靠刚才的**线性相关引理**，正面攻克线性代数维数理论的最高心脏——**Steinitz 替换定理**！

**定理 10.4（Steinitz 替换定理 / 维数比较基本定理）**
设有限列表 $W = (\mathbf{w}_1, \dots, \mathbf{w}_m)$ **张成**向量空间 $V$，而列表 $U = (\mathbf{u}_1, \dots, \mathbf{u}_k)$ 在 $V$ 中**线性无关**。则必有：
$$k \le m$$
（即：**任何线性无关组的长度，绝不可能超过任何张成组的长度！** 并且可以从 $W$ 中挑出 $m - k$ 个向量与 $U$ 拼接，依然张成 $V$！）

**完整无跳步证明（逐步替换归纳法）**：
从初始张成组 $B_0 := (\mathbf{w}_1, \dots, \mathbf{w}_m)$（长度 $m$）出发，按步号 $j = 1, 2, \dots, k$ 依次把 $\mathbf{u}_j$ 插进去，同时踢出 $W$ 中的一个冗余向量：
- **第 1 步**：把 $\mathbf{u}_1$ 放在 $B_0$ 最前面，得到列表 $(\mathbf{u}_1, \mathbf{w}_1, \dots, \mathbf{w}_m)$。因为 $B_0$ 张成 $V$，故 $\mathbf{u}_1 \in \mathrm{span}(B_0)$，此列表必线性相关！又因 $U$ 线性无关，必有 $\mathbf{u}_1 \neq \mathbf{0}$。应用**线性相关引理**：必存在某下标 $r \ge 2$ 使第 $r$ 个向量（它必定是某个 $\mathbf{w}_{i_1}$！）可被其前面的向量表出，删去 $\mathbf{w}_{i_1}$ 后得到仍张成 $V$、长度仍为 $m$ 的新列表 $B_1$（含 $\mathbf{u}_1$ 与 $m - 1$ 个 $\mathbf{w}$ 向量）！
- **归纳第 $j$ 步（$2 \le j \le k$）**：假设第 $j - 1$ 步结束后，已得到长度仍为 $m$ 的张成组 $B_{j - 1}$，其前 $j - 1$ 个元素是 $\mathbf{u}_1, \dots, \mathbf{u}_{j - 1}$，后面跟着来自 $W$ 的 $m - (j - 1)$ 个向量。
  - *封口检验*：有没有可能此时 $W$ 里的向量已经被踢光了（即 $j - 1 = m$ 而还有 $\mathbf{u}_j$ 没插进来）？**绝不可能！** 因为如果 $j - 1 = m$，则 $B_m = (\mathbf{u}_1, \dots, \mathbf{u}_m)$ 已经张成整个 $V$，于是 $\mathbf{u}_{m + 1} \in \mathrm{span}(\mathbf{u}_1, \dots, \mathbf{u}_m)$，这与 $U = (\mathbf{u}_1, \dots, \mathbf{u}_k)$ 线性无关彻底矛盾！
  - 因此此时 $B_{j - 1}$ 中必定至少还剩 $1$ 个 $\mathbf{w}$ 向量！现在把 $\mathbf{u}_j$ 插入 $\mathbf{u}_{j - 1}$ 之后、剩余 $\mathbf{w}$ 向量之前，构成长度为 $m + 1$ 的列表：
    $$\bigl(\mathbf{u}_1, \dots, \mathbf{u}_{j - 1}, \mathbf{u}_j,\; \text{剩余的 } m - j + 1 \text{ 个 } \mathbf{w}\bigr)$$
    因为 $B_{j - 1}$ 已张成 $V$，故 $\mathbf{u}_j \in \mathrm{span}(B_{j - 1})$，新列表必线性相关！应用**线性相关引理**，存在列表中的某个向量落于其**前方向量**的张成空间内。这个被挑出来的向量可能是 $\mathbf{u}_1, \dots, \mathbf{u}_j$ 中的某一个 $\mathbf{u}_s$（$1 \le s \le j$）吗？**绝对不可能！** 因为 $(\mathbf{u}_1, \dots, \mathbf{u}_j)$ 作为 $U$ 的子列表线性无关，任何 $\mathbf{u}_s$ 都不可能是 $\mathbf{u}_1, \dots, \mathbf{u}_{s-1}$ 的线性组合！
    因此，被挑出来删去的向量**必定是后面剩余的某个 $\mathbf{w}$ 向量**！删去它后，我们得到长度仍为 $m$ 的张成组 $B_j$，包含 $\mathbf{u}_1, \dots, \mathbf{u}_j$ 及 $m - j$ 个剩余的 $\mathbf{w}$ 向量！
- **结论**：归纳推进到第 $k$ 步后，我们从初始的 $m$ 个 $\mathbf{w}$ 向量里严格踢掉了 $k$ 个互不相同的 $\mathbf{w}$ 向量，剩余个数 $m - k \ge 0$，故必有 **$k \le m$**，且 $B_k$ 正是替换后的张成组！$\blacksquare$

---

**维数四大基石推论（由定理 10.4 触发的多米诺骨牌——零跳步全证明！）**

如果向量空间 $V$ 存在有限张成组，则称 $V$ 为**有限维向量空间（Finite-Dimensional Vector Space）**；否则称为**无穷维向量空间（Infinite-Dimensional Vector Space）**（例如 $\mathcal{P}(\mathbb{R})$ 含任意长的线性无关组 $1, t, t^2, \dots, t^m$，故由定理 10.4 不可能被任何有限组张成，必为无穷维！同理 $C([a, b])$ 因包含 $\mathcal{P}(\mathbb{R})$ 也必为无穷维！）。

1. **推论 1（维数的良定义性）**：有限维空间 $V$ 的任意两组基 $\mathcal{B}_1$（长 $n$）与 $\mathcal{B}_2$（长 $m$）必含**完全相同个数的向量**（$n = m$）！
   *2 行证明*：$\mathcal{B}_1$ 线性无关、$\mathcal{B}_2$ 张成 $V \xrightarrow{\text{定理 10.4}} n \le m$；交换角色 $\mathcal{B}_2$ 线性无关、$\mathcal{B}_1$ 张成 $V \xrightarrow{\text{定理 10.4}} m \le n$；故 **$n = m$**！这个只依赖空间本身、完全不依赖选基方式的不变量，正式定义为 $V$ 的**维数（Dimension）**，记作 **$\dim V$**（特别地，零空间 $\{\mathbf{0}\}$ 的基为空列表 $\emptyset$，故 $\dim\{\mathbf{0}\} = 0$！）。
2. **推论 2（张成组缩减定理 & 基扩充定理）**：设 $V$ 有限维（$\dim V = n$）：
   - **缩减**：每个有限张成组都可以不断删去冗余向量缩减为 $V$ 的一组基（只要还线性相关，就用线性相关引理删掉 1 个向量而不改张成空间，至多有限步必停于线性无关组！）；
   - **扩充**：$V$ 中每个线性无关组 $U = (\mathbf{u}_1, \dots, \mathbf{u}_k)$ 都可以扩充为 $V$ 的一组基！（证：取 $V$ 任意一组基 $(\mathbf{w}_1, \dots, \mathbf{w}_n)$，逐个考察 $\mathbf{w}_j$：若 $\mathbf{w}_j \in \mathrm{span}(\text{当前列表})$ 就跳过，否则并入当前列表！每次并入都保持线性无关，全部检完后张成空间包含所有 $\mathbf{w}_j$ 故必等于 $V$，所得即为含 $U$ 的一组基！）
   *(💡 进阶注记：无穷维空间的代数基，即 **Hamel 基**，其存在性需依赖集合论的选择公理 / Zorn 引理；而在第 31 章 Hilbert 空间中，我们将引入允许收敛无穷级数展开的拓扑正交基，二者不可混淆！)*
3. **推论 3（满维数快捷判别定理）**：设 $\dim V = n$，列表 $\mathcal{B} = (\mathbf{v}_1, \dots, \mathbf{v}_n)$ 恰好含 **$n$** 个向量，则：
   $$\mathcal{B}\text{ 线性无关} \iff \mathcal{B}\text{ 张成 } V \iff \mathcal{B}\text{ 是 } V\text{ 的基}$$
   *证*：若 $\mathcal{B}$ 线性无关，由推论 2 可扩充为基，而基长度必等于 $n$，故一个向量也不用加，本身就是基！若 $\mathcal{B}$ 张成 $V$，由推论 2 可缩减为基，而基长度必等于 $n$，故一个向量也不能删，本身就是基！
4. **推论 4（子空间维数单调与相等判定）**：若 $U$ 是有限维空间 $V$ 的子空间，则 $U$ 必有限维且 **$\dim U \le \dim V$**；而且 **$\dim U = \dim V \iff U = V$**！
   *证*：由定理 10.4，$U$ 中任何线性无关组长度 $\le \dim V$，故按步扩充必在有限步内停于 $U$ 的一组基（长 $k \le \dim V$）；若 $k = \dim V$，则 $U$ 的这组基在 $V$ 中是长为 $\dim V$ 的线性无关组，由推论 3 直接张成整个 $V$，故 $U = \mathrm{span}(\text{该基}) = V$！$\blacksquare$

---

### 4.5 子空间的和、Grassmann 维数公式与直和 $U \oplus W$

既然子空间的**并集** $U \cup W$ 破坏了线性封闭性，我们要找“包含 $U$ 和 $W$ 的最小子空间”——它正是**子空间的和**！

**定义 10.6（子空间的和与直和，Sum & Direct Sum）**
设 $U_1, U_2, \dots, U_k$ 是向量空间 $V$ 的子空间。
1. **和空间（Sum of Subspaces）**：定义为各自挑一个向量相加所能触及的全体集合：
   $$U_1 + U_2 + \cdots + U_k := \bigl\{\mathbf{u}_1 + \mathbf{u}_2 + \cdots + \mathbf{u}_k : \mathbf{u}_i \in U_i,\; i = 1, \dots, k\bigr\}$$
   易验它是包含 $U_1 \cup \cdots \cup U_k$ 的**最小子空间**（即 $\mathrm{span}(U_1 \cup \cdots \cup U_k)$）！
2. **直和（Direct Sum）**：如果和空间中的**每一个向量** $\mathbf{v} \in U_1 + \cdots + U_k$ 都可以**唯一地**写成 $\mathbf{v} = \mathbf{u}_1 + \cdots + \mathbf{u}_k$（$\mathbf{u}_i \in U_i$），则称该和为**直和**，特记作：
   $$U_1 \oplus U_2 \oplus \cdots \oplus U_k$$

---

**定理 10.5（直和的充要判别准则）**
1. **一般 $k$ 个子空间**：以下三者两两等价：
   - (i) $U_1 + \cdots + U_k$ 是直和 $U_1 \oplus \cdots \oplus U_k$；
   - (ii) **零向量拆解唯一**：若 $\mathbf{u}_1 + \cdots + \mathbf{u}_k = \mathbf{0}$（$\mathbf{u}_i \in U_i$），则必有 $\mathbf{u}_1 = \cdots = \mathbf{u}_k = \mathbf{0}$；
   - (iii) **每个子空间与其余诸子空间之和仅交于零**：对每个 $i \in \{1, \dots, k\}$，都有 $U_i \cap \left(\sum_{j \neq i} U_j\right) = \{\mathbf{0}\}$。
2. **两子空间特例（$k = 2$）**：$U + W$ 是直和 $U \oplus W$，**当且仅当 $U \cap W = \{\mathbf{0}\}$**！

**完整无跳步证明**：
- **(i) $\implies$ (ii)**：显然（$\mathbf{0} = \mathbf{0} + \cdots + \mathbf{0}$ 已是一种拆法，唯一性立得全为零）。
- **(ii) $\implies$ (i)**：若 $\mathbf{v} = \sum \mathbf{u}_i = \sum \mathbf{u}'_i$（$\mathbf{u}_i, \mathbf{u}'_i \in U_i$），两式相减得 $\sum_{i=1}^k (\mathbf{u}_i - \mathbf{u}'_i) = \mathbf{0}$，因 $\mathbf{u}_i - \mathbf{u}'_i \in U_i$，由 (ii) 立得 $\mathbf{u}_i - \mathbf{u}'_i = \mathbf{0} \implies \mathbf{u}_i = \mathbf{u}'_i$（$\forall i$）！
- **(ii) $\iff$ (iii)**：若 (ii) 成立，任取 $\mathbf{x} \in U_i \cap \sum_{j \neq i} U_j$，则 $\mathbf{x} = \sum_{j \neq i} \mathbf{u}_j$，移项得 $(-\mathbf{x}) + \sum_{j \neq i} \mathbf{u}_j = \mathbf{0}$，由 (ii) 得 $-\mathbf{x} = \mathbf{0} \implies \mathbf{x} = \mathbf{0}$！反之若 (iii) 成立且 $\sum_{i=1}^k \mathbf{u}_i = \mathbf{0}$，对任意 $i$ 移项得 $\mathbf{u}_i = \sum_{j \neq i} (-\mathbf{u}_j) \in U_i \cap \sum_{j \neq i} U_j = \{\mathbf{0}\}$，故 $\mathbf{u}_i = \mathbf{0}$！
- 当 $k = 2$ 时，(iii) 直接退化为 $U \cap W = \{\mathbf{0}\}$！$\blacksquare$

> ⚠️ **必考易错陷阱（$k \ge 3$ 时两两交零 $\neq$ 直和！）**：
> 很多初学者误把两子空间准则照搬成“只要 $U_i \cap U_j = \{\mathbf{0}\}$（$\forall i \neq j$）就是直和”——**大错特错！** 正如后文图 2 左图所示，在 $\mathbb{R}^2$ 中取 $U_1 = \mathrm{span}\{(1,0)^\top\},\; U_2 = \mathrm{span}\{(0,1)^\top\},\; U_3 = \mathrm{span}\{(1,1)^\top\}$，虽然 $U_1 \cap U_2 = U_1 \cap U_3 = U_2 \cap U_3 = \{\mathbf{0}\}$，但 $U_3 \cap (U_1 + U_2) = U_3 \cap \mathbb{R}^2 = U_3 \neq \{\mathbf{0}\}$！$(1, 0) + (0, 1) + (-1, -1) = \mathbf{0}$ 给出了零向量的非零拆解！

---

**定理 10.6（Grassmann 维数公式，Dimension Formula）**
设 $U, W$ 是有限维向量空间 $V$ 的两个子空间，则：
$$\dim(U + W) = \dim U + \dim W - \dim(U \cap W)$$
特别地，若为直和（$U \cap W = \{\mathbf{0}\}$），则 $\dim(U \oplus W) = \dim U + \dim W$（归纳立得：$\dim(U_1 \oplus \cdots \oplus U_k) = \sum_{i=1}^k \dim U_i$！）。

**完整无跳步证明（基扩充标准示范！）**：
1. 设 $\dim(U \cap W) = r$，取 $U \cap W$ 的一组基 $\mathcal{B}_0 = (\mathbf{z}_1, \dots, \mathbf{z}_r)$（若 $r = 0$ 则为空列表，下文所有含 $\mathbf{z}$ 的项自动省略，推理完全照旧！）。
2. 因为 $\mathcal{B}_0$ 是 $U$ 中的线性无关组，由**基扩充定理（推论 2）**，可添加 $p$ 个向量扩充为 $U$ 的一组基：
   $$\mathcal{B}_U = (\mathbf{z}_1, \dots, \mathbf{z}_r,\; \mathbf{u}_1, \dots, \mathbf{u}_p), \qquad \dim U = r + p$$
3. 同理，将 $\mathcal{B}_0$ 扩充为 $W$ 的一组基：
   $$\mathcal{B}_W = (\mathbf{z}_1, \dots, \mathbf{z}_r,\; \mathbf{w}_1, \dots, \mathbf{w}_q), \qquad \dim W = r + q$$
4. 现在拼装候选列表 $\mathcal{B} := (\mathbf{z}_1, \dots, \mathbf{z}_r,\; \mathbf{u}_1, \dots, \mathbf{u}_p,\; \mathbf{w}_1, \dots, \mathbf{w}_q)$（长度恰好是 $r + p + q = (r+p) + (r+q) - r = \dim U + \dim W - \dim(U \cap W)$！），我们来证明 **$\mathcal{B}$ 恰为 $U + W$ 的一组基**：
   - **证张成 $U + W$**：任取 $\mathbf{x} = \mathbf{u} + \mathbf{w} \in U + W$（$\mathbf{u} \in U, \mathbf{w} \in W$）。因 $\mathbf{u} \in \mathrm{span}(\mathcal{B}_U)$ 且 $\mathbf{w} \in \mathrm{span}(\mathcal{B}_W)$，二者相加显然是 $\mathcal{B}$ 的线性组合！
   - **证线性无关**：设存在标量使
     $$\sum_{i=1}^{r} a_i \mathbf{z}_i + \sum_{j=1}^{p} b_j \mathbf{u}_j + \sum_{l=1}^{q} c_l \mathbf{w}_l = \mathbf{0} \qquad (\dagger)$$
     将含 $\mathbf{w}_l$ 的项单独移到等号右边，定义过渡向量 $\mathbf{y}$：
     $$\mathbf{y} := \sum_{l=1}^{q} c_l \mathbf{w}_l = -\sum_{i=1}^{r} a_i \mathbf{z}_i - \sum_{j=1}^{p} b_j \mathbf{u}_j$$
     **核心转折点**：左边表明 $\mathbf{y} \in W$，右边表明 $\mathbf{y} \in U$——因此 **$\mathbf{y} \in U \cap W$**！！
     既在 $U \cap W$ 中，$\mathbf{y}$ 必可由 $U \cap W$ 的基 $\mathcal{B}_0$ 线性表出，即存在 $d_1, \dots, d_r \in \mathbb{F}$ 使 $\mathbf{y} = \sum_{i=1}^r d_i \mathbf{z}_i$！代回 $\mathbf{y}$ 的左端定义：
     $$\sum_{l=1}^{q} c_l \mathbf{w}_l - \sum_{i=1}^{r} d_i \mathbf{z}_i = \mathbf{0}$$
     注意到 $\{\mathbf{z}_1, \dots, \mathbf{z}_r, \mathbf{w}_1, \dots, \mathbf{w}_q\}$ 正是 $W$ 的基 $\mathcal{B}_W$，它**线性无关**！因此立刻强迫 **$c_1 = \cdots = c_q = 0$**（以及 $d_i = 0$）！
     把 $c_l = 0$ 代回原式 $(\dagger)$，剩下 $\sum_{i=1}^r a_i \mathbf{z}_i + \sum_{j=1}^p b_j \mathbf{u}_j = \mathbf{0}$；又因为 $\mathcal{B}_U$ 是 $U$ 的基**线性无关**，立刻强迫 **$a_1 = \cdots = a_r = 0$ 且 $b_1 = \cdots = b_p = 0$**！
5. 全部系数均为零，$\mathcal{B}$ 是 $U + W$ 的基，故 $\dim(U + W) = r + p + q = \dim U + \dim W - \dim(U \cap W)$！$\blacksquare$

**定理 10.7（补子空间存在定理）**
设 $U$ 是有限维向量空间 $V$ 的任意子空间，则**必存在** $V$ 的子空间 $W$ 使得 $V = U \oplus W$（称 $W$ 为 $U$ 的一个**补子空间，Complement**）。
*3 行证明*：取 $U$ 的基 $(\mathbf{u}_1, \dots, \mathbf{u}_k)$，由基扩充定理扩充为 $V$ 的基 $(\mathbf{u}_1, \dots, \mathbf{u}_k, \mathbf{w}_1, \dots, \mathbf{w}_m)$，令 $W := \mathrm{span}(\mathbf{w}_1, \dots, \mathbf{w}_m)$。显然 $U + W = V$，且由维数公式 $\dim(U \cap W) = k + m - (k + m) = 0 \implies U \cap W = \{\mathbf{0}\}$，故 $V = U \oplus W$！$\blacksquare$
*(⚠️ 注意：补子空间一般**不唯一**！在 $\mathbb{R}^2$ 中，$x$ 轴的补子空间可以是 $y$ 轴，也可以是任何斜线 $y = kx$！直到第 14 章引入内积后，我们才会拥有唯一规范的**正交补 $U^\perp$**！)*

---

### 4.6 商空间 $V / U$：等价类、良定义性与维数定理

当补子空间 $W$ 并不唯一时，数学家自然会问：“能不能不人为挑选某个具体的补子空间 $W$，而是以一种**完全对称、不依赖任何额外选择**的方式，直接把子空间 $U$ 从 $V$ 里‘除掉’？”——答案就是极度优雅的**商空间（Quotient Space）**！

**定义 10.7（由子空间诱导的等价关系、陪集与商空间 $V / U$）**
设 $U$ 是 $\mathbb{F}$-向量空间 $V$ 的子空间。
1. **等价关系（跨章对接第 01 章！）**：在 $V$ 上定义二元关系 $\sim_U$：
   $$\mathbf{v}_1 \sim_U \mathbf{v}_2 \;\;:\!\!\iff\;\; \mathbf{v}_1 - \mathbf{v}_2 \in U$$
   3 行检验它确实是等价关系：**自反性**（$\mathbf{v} - \mathbf{v} = \mathbf{0} \in U$）、**对称性**（$\mathbf{v}_1 - \mathbf{v}_2 \in U \implies \mathbf{v}_2 - \mathbf{v}_1 = -(\mathbf{v}_1 - \mathbf{v}_2) \in U$）、**传递性**（$\mathbf{v}_1 - \mathbf{v}_2 \in U$ 且 $\mathbf{v}_2 - \mathbf{v}_3 \in U \implies \mathbf{v}_1 - \mathbf{v}_3 = (\mathbf{v}_1 - \mathbf{v}_2) + (\mathbf{v}_2 - \mathbf{v}_3) \in U$）！
2. **陪集 / 等价类（Coset）**：向量 $\mathbf{v} \in V$ 所在的等价类，正是把 $U$ 平移 $\mathbf{v}$ 得到的仿射子空间：
   $$\mathbf{v} + U := \{\mathbf{v} + \mathbf{u} : \mathbf{u} \in U\}$$
   *(核验：$\mathbf{v}' \sim_U \mathbf{v} \iff \mathbf{v}' - \mathbf{v} = \mathbf{u} \in U \iff \mathbf{v}' = \mathbf{v} + \mathbf{u} \in \mathbf{v} + U$！因此 $\mathbf{v}_1 + U = \mathbf{v}_2 + U \iff \mathbf{v}_1 - \mathbf{v}_2 \in U$！)*
3. **商空间（Quotient Space）**：全体互不相同的陪集组成的集合（商集）记作 $V / U := \{\mathbf{v} + U : \mathbf{v} \in V\}$，在其上定义加法与数乘：
   $$(\mathbf{v}_1 + U) + (\mathbf{v}_2 + U) := (\mathbf{v}_1 + \mathbf{v}_2) + U, \qquad c\,(\mathbf{v} + U) := (c\mathbf{v}) + U \quad (c \in \mathbb{F})$$

**最关键的严谨性检查——运算的良定义性（Well-Definedness）！**
为什么必须检查良定义性？因为同一个陪集有无穷多个不同的“代言人”（代表元）：如果 $\mathbf{v}_1 + U = \mathbf{v}'_1 + U$ 且 $\mathbf{v}_2 + U = \mathbf{v}'_2 + U$，万一换个代表元算出的结果落在不同的陪集里，上面的定义就直接自相矛盾崩溃了！下面 4 行严密验证它**100% 良定义**：
- 由 $\mathbf{v}_1 + U = \mathbf{v}'_1 + U$ 与 $\mathbf{v}_2 + U = \mathbf{v}'_2 + U$，知 $\mathbf{v}'_1 - \mathbf{v}_1 \in U$ 且 $\mathbf{v}'_2 - \mathbf{v}_2 \in U$；
- **验加法良定义**：$(\mathbf{v}'_1 + \mathbf{v}'_2) - (\mathbf{v}_1 + \mathbf{v}_2) = (\mathbf{v}'_1 - \mathbf{v}_1) + (\mathbf{v}'_2 - \mathbf{v}_2) \in U$（因 $U$ 对加法封闭！），故 $(\mathbf{v}'_1 + \mathbf{v}'_2) + U = (\mathbf{v}_1 + \mathbf{v}_2) + U$！
- **验数乘良定义**：$c\mathbf{v}'_1 - c\mathbf{v}_1 = c(\mathbf{v}'_1 - \mathbf{v}_1) \in U$（因 $U$ 对数乘封闭！），故 $(c\mathbf{v}'_1) + U = (c\mathbf{v}_1) + U$！
- 运算良定义之后，八条向量空间公理全部直接从 $V$ 顺手继承，其中**商空间的零向量就是子空间 $U$ 本身**（$\mathbf{0} + U = U$），陪集 $\mathbf{v} + U$ 的负元是 $(-\mathbf{v}) + U$！

---

**定理 10.8（商空间维数定理——纯基扩充零循环证明！）**
设 $V$ 是有限维向量空间，$U$ 是 $V$ 的子空间，则商空间 $V / U$ 也是有限维向量空间，且：
$$\dim(V / U) = \dim V - \dim U$$

**完整无跳步证明**：
设 $\dim U = k,\; \dim V = k + m$（于是 $m = \dim V - \dim U$）。取 $U$ 的一组基 $(\mathbf{u}_1, \dots, \mathbf{u}_k)$，由**基扩充定理**将其扩充为 $V$ 的一组基：
$$(\mathbf{u}_1, \dots, \mathbf{u}_k,\; \mathbf{w}_1, \dots, \mathbf{w}_m)$$
我们断言：这 $m$ 个陪集 $\mathcal{Q} := (\mathbf{w}_1 + U, \dots, \mathbf{w}_m + U)$ 恰好构成 $V / U$ 的一组基！
1. **证张成 $V / U$**：任取陪集 $\mathbf{v} + U \in V / U$。将代表元 $\mathbf{v} \in V$ 用 $V$ 的上述基展开：
   $$\mathbf{v} = \sum_{i=1}^{k} a_i \mathbf{u}_i + \sum_{j=1}^{m} b_j \mathbf{w}_j$$
   注意到前一项 $\sum_{i=1}^k a_i \mathbf{u}_i \in U$，故 $\mathbf{v} - \sum_{j=1}^m b_j \mathbf{w}_j \in U$！按陪集相等条件立得：
   $$\mathbf{v} + U = \left(\sum_{j=1}^{m} b_j \mathbf{w}_j\right) + U = \sum_{j=1}^{m} b_j\,(\mathbf{w}_j + U) \in \mathrm{span}(\mathcal{Q})$$
2. **证线性无关**：设存在标量 $b_1, \dots, b_m \in \mathbb{F}$ 使 $\sum_{j=1}^m b_j(\mathbf{w}_j + U) = \mathbf{0}_{V/U} = U$。
   由商空间运算定义，这等价于 $\left(\sum_{j=1}^m b_j \mathbf{w}_j\right) + U = U \iff \sum_{j=1}^m b_j \mathbf{w}_j \in U$！
   既落在 $U$ 中，必可用 $U$ 的基 $(\mathbf{u}_1, \dots, \mathbf{u}_k)$ 唯一表出：存在 $a_1, \dots, a_k \in \mathbb{F}$ 使 $\sum_{j=1}^m b_j \mathbf{w}_j = \sum_{i=1}^k a_i \mathbf{u}_i$，移项得：
   $$\sum_{i=1}^{k} (-a_i)\mathbf{u}_i + \sum_{j=1}^{m} b_j \mathbf{w}_j = \mathbf{0}$$
   因为 $(\mathbf{u}_1, \dots, \mathbf{u}_k, \mathbf{w}_1, \dots, \mathbf{w}_m)$ 是 $V$ 的一组基（线性无关！），必有全部系数为零，特别地 **$b_1 = \cdots = b_m = 0$**！
3. 因此 $\mathcal{Q}$ 是 $V / U$ 的一组基，故 $\dim(V / U) = m = \dim V - \dim U$！$\blacksquare$

> 💡 **商空间在全书中的三大高光应用预告**：
> 1. **第 11 章（第一同构定理）**：任意线性映射 $T : V \to W$，商掉“被压扁为零的部分 $\ker T$”后，商空间 $V / \ker T$ 与像空间 $\mathrm{im}\,T$ 精准同构，立即给出秩-零化度定理 $\dim V = \dim\ker T + \dim\mathrm{im}\,T$！
> 2. **第 30/33 章（构造 $L^p$ 空间）**：两个只在零测集上不同的函数 $\int |f - g|^p = 0$ 会破坏范数正定性；现代测度论正是把“几乎处处等于 $0$ 的函数子空间 $\mathcal{N}$”商掉，定义 $L^p := \mathcal{L}^p / \mathcal{N}$ 才让 $L^p$ 成为严格的 Banach / Hilbert 空间！
> 3. **本卷例题 10.3（b）（泰勒截断的代数本质）**：把多项式空间里所有 $O(t^2)$ 以上高阶项组成的子空间商掉，剩下的商空间恰好就是函数的线性近似空间！

---

## 5. 经典手算例题精讲

### 例题 10.1（抽象多项式空间的基验证与泰勒移位坐标）
在实多项式空间 $\mathcal{P}_2(\mathbb{R})$（所有次数 $\le 2$ 的实系数多项式）中，考察有序列表 $\mathcal{B} := \bigl(1,\; t - 1,\; (t - 1)^2\bigr)$。
1. 证明 $\mathcal{B}$ 是 $\mathcal{P}_2(\mathbb{R})$ 的一组基，并指出 $\dim \mathcal{P}_2(\mathbb{R})$；
2. 求多项式 $p(t) := 3t^2 - 4t + 5$ 在标准单项式基 $\mathcal{E} = (1, t, t^2)$ 与移位基 $\mathcal{B}$ 下的坐标向量 $[p]_{\mathcal{E}}$ 与 $[p]_{\mathcal{B}}$。

**无跳步解答**：
1. 先知标准基 $\mathcal{E} = (1, t, t^2)$ 张成 $\mathcal{P}_2(\mathbb{R})$ 且线性无关（多项式恒等于零 $\iff$ 各项系数全为零），故 $\dim \mathcal{P}_2(\mathbb{R}) = 3$。
   因为 $\mathcal{B}$ 恰好包含 $3$ 个向量，由**满维数快捷判别定理（推论 3）**，只需验证 $\mathcal{B}$ **线性无关**即可！设存在 $c_0, c_1, c_2 \in \mathbb{R}$ 使得对一切 $t \in \mathbb{R}$ 恒有：
   $$c_0 \cdot 1 + c_1 (t - 1) + c_2 (t - 1)^2 \equiv 0$$
   - 令 $t = 1$：立得 $c_0 = 0$；
   - 两端对 $t$ 求导得 $c_1 + 2c_2(t - 1) \equiv 0$，令 $t = 1$ 立得 $c_1 = 0$；
   - 再求导得 $2c_2 \equiv 0 \implies c_2 = 0$！
   故 $\mathcal{B}$ 线性无关，必为 $\mathcal{P}_2(\mathbb{R})$ 的一组基！
2. 在标准基 $\mathcal{E} = (1, t, t^2)$ 下，$p(t) = 5\cdot 1 + (-4)\cdot t + 3\cdot t^2 \implies [p]_{\mathcal{E}} = (5, -4, 3)^\top$。
   在移位基 $\mathcal{B}$ 下，直接用第 07 章在 $t = 1$ 处的**泰勒展开**（或配方法 $t = (t - 1) + 1$）：
   $$p(1) = 3 - 4 + 5 = 4, \qquad p'(t) = 6t - 4 \implies p'(1) = 2, \qquad p''(t) = 6 \implies \frac{p''(1)}{2!} = 3$$
   故 $p(t) = 4\cdot 1 + 2(t - 1) + 3(t - 1)^2$，唯一坐标为 **$[p]_{\mathcal{B}} = (4, 2, 3)^\top$**！*(绝妙跨卷联动：多项式在 $t_0$ 处的泰勒系数，代数本质上正是该多项式在移位基 $\bigl(1, (t-t_0), \dots, (t-t_0)^n\bigr)$ 下的坐标！)* $\blacksquare$

---

### 例题 10.2（$\mathbb{R}^4$ 中显式子空间的交、和与 Grassmann 维数公式实战）
在 $\mathbb{R}^4$ 中，设两个子空间分别为：
$$U := \mathrm{span}\{\mathbf{u}_1, \mathbf{u}_2\}, \qquad W := \mathrm{span}\{\mathbf{w}_1, \mathbf{w}_2\}$$
其中 $\mathbf{u}_1 = (1, 1, 0, 0)^\top,\; \mathbf{u}_2 = (0, 1, 1, 0)^\top,\; \mathbf{w}_1 = (1, 2, 1, 0)^\top,\; \mathbf{w}_2 = (0, 0, 1, 1)^\top$。
求 $U, W, U \cap W, U + W$ 各自的基与维数，并核验 Grassmann 维数公式。

**无跳步解答**：
1. **核验 $U$ 与 $W$ 的维数**：
   - $\mathbf{u}_1, \mathbf{u}_2$ 不成比例（$\mathbf{u}_1$ 第一分量非零而 $\mathbf{u}_2$ 第一分量为零），故线性无关，$\dim U = 2$；
   - $\mathbf{w}_1, \mathbf{w}_2$ 不成比例（$\mathbf{w}_1$ 第一分量非零而 $\mathbf{w}_2$ 第一分量为零），故线性无关，$\dim W = 2$。
2. **求交子空间 $U \cap W$**：向量 $\mathbf{x} \in U \cap W \iff$ 存在 $a_1, a_2, b_1, b_2 \in \mathbb{R}$ 使得 $\mathbf{x} = a_1\mathbf{u}_1 + a_2\mathbf{u}_2 = b_1\mathbf{w}_1 + b_2\mathbf{w}_2$。逐分量展开方程：
   $$\begin{cases}
   \text{第 1 分量：} & a_1 = b_1 \\
   \text{第 2 分量：} & a_1 + a_2 = 2b_1 \\
   \text{第 3 分量：} & a_2 = b_1 + b_2 \\
   \text{第 4 分量：} & 0 = b_2
   \end{cases}$$
   从第 4 式直接得 $b_2 = 0$；由第 1 式得 $a_1 = b_1$；代入第 2 式得 $a_2 = 2b_1 - a_1 = b_1$；代入第 3 式 $b_1 = b_1 + 0$ 恒成立！
   令自由参数 $b_1 = t \in \mathbb{R}$，立得 $\mathbf{x} = t\mathbf{w}_1 = t(1, 2, 1, 0)^\top$！
   故 $U \cap W = \mathrm{span}\{(1, 2, 1, 0)^\top\}$，是一维直线，**$\dim(U \cap W) = 1$**！（注意到 $\mathbf{w}_1 = \mathbf{u}_1 + \mathbf{u}_2$！）
3. **求 $U + W$ 的基与维数**：按定理 10.6 证明思路，因 $\mathbf{w}_1 = \mathbf{u}_1 + \mathbf{u}_2$ 冗余可删，剩下候选列表 $(\mathbf{u}_1, \mathbf{u}_2, \mathbf{w}_2)$ 显然张成 $U + W$。检验其线性无关性：设 $c_1\mathbf{u}_1 + c_2\mathbf{u}_2 + c_3\mathbf{w}_2 = \mathbf{0}$，看第 4 分量得 $c_3 = 0$，看第 1 分量得 $c_1 = 0$，再看第 2 分量得 $c_2 = 0$！
   故 $(\mathbf{u}_1, \mathbf{u}_2, \mathbf{w}_2)$ 是 $U + W$ 的一组基，**$\dim(U + W) = 3$**！
4. **核验 Grassmann 公式**：$\dim U + \dim W - \dim(U \cap W) = 2 + 2 - 1 = 3 = \dim(U + W)$，完全吻合！$\blacksquare$

---

### 例题 10.3（矩阵空间的经典直和分解与多项式商空间计算）
1. 在 $n \times n$ 实矩阵空间 $V = \mathbb{R}^{n \times n}$ 中，记**对称矩阵集合** $\mathbb{S}^n := \{\mathbf{A} \in \mathbb{R}^{n \times n} : \mathbf{A}^\top = \mathbf{A}\}$ 与**反对称矩阵集合** $\mathcal{A}^n := \{\mathbf{B} \in \mathbb{R}^{n \times n} : \mathbf{B}^\top = -\mathbf{B}\}$。证明两者均为子空间、$\mathbb{R}^{n \times n} = \mathbb{S}^n \oplus \mathcal{A}^n$，并精确计算 $\dim \mathbb{S}^n$ 与 $\dim \mathcal{A}^n$！
2. 在 $\mathcal{P}_3(\mathbb{R})$ 中，令 $U := \{p \in \mathcal{P}_3(\mathbb{R}) : p(0) = 0 \text{ 且 } p'(0) = 0\}$。证明 $U$ 是子空间，并写出商空间 $\mathcal{P}_3(\mathbb{R}) / U$ 的一组基与维数。

**无跳步解答**：
1. - **子空间验证**：零矩阵满足 $\mathbf{O}^\top = \mathbf{O} = -\mathbf{O}$，故 $\mathbf{O} \in \mathbb{S}^n \cap \mathcal{A}^n$。对任意 $a, b \in \mathbb{R}$ 及 $\mathbf{A}_1, \mathbf{A}_2 \in \mathbb{S}^n$，由转置线性性 $(a\mathbf{A}_1 + b\mathbf{A}_2)^\top = a\mathbf{A}_1^\top + b\mathbf{A}_2^\top = a\mathbf{A}_1 + b\mathbf{A}_2 \in \mathbb{S}^n$；同理 $\mathcal{A}^n$ 亦为子空间。
   - **证直和 $\mathbb{R}^{n\times n} = \mathbb{S}^n \oplus \mathcal{A}^n$**：
     - 证和满整个空间：对任意 $\mathbf{M} \in \mathbb{R}^{n\times n}$，恒等拆分：
       $$\mathbf{M} = \underbrace{\frac{1}{2}(\mathbf{M} + \mathbf{M}^\top)}_{\in\,\mathbb{S}^n} + \underbrace{\frac{1}{2}(\mathbf{M} - \mathbf{M}^\top)}_{\in\,\mathcal{A}^n}$$
       （验证转置：$\left(\frac{\mathbf{M}+\mathbf{M}^\top}{2}\right)^\top = \frac{\mathbf{M}^\top+\mathbf{M}}{2}$ 对称；$\left(\frac{\mathbf{M}-\mathbf{M}^\top}{2}\right)^\top = -\frac{\mathbf{M}-\mathbf{M}^\top}{2}$ 反对称！）故 $\mathbb{R}^{n\times n} = \mathbb{S}^n + \mathcal{A}^n$！
     - 证交集为零：若 $\mathbf{X} \in \mathbb{S}^n \cap \mathcal{A}^n$，则 $\mathbf{X} = \mathbf{X}^\top = -\mathbf{X} \implies 2\mathbf{X} = \mathbf{O} \implies \mathbf{X} = \mathbf{O}$！由定理 10.5（2），得证 **$\mathbb{R}^{n\times n} = \mathbb{S}^n \oplus \mathcal{A}^n$**！
   - **精算维数**：记 $\mathbf{E}_{ij}$ 为仅在 $(i, j)$ 处为 $1$、其余全为 $0$ 的标准矩阵单元。
     - 对称矩阵由对角线 $n$ 个自由元（$\mathbf{E}_{ii}$）加上严格上三角 $\frac{n(n-1)}{2}$ 个成对自由元（$\mathbf{E}_{ij} + \mathbf{E}_{ji},\; i < j$）唯一确定，基向量线性无关且张成 $\mathbb{S}^n$，故 **$\dim \mathbb{S}^n = n + \dfrac{n(n-1)}{2} = \dfrac{n(n+1)}{2}$**；
     - 反对称矩阵对角线必全为 $0$（$b_{ii} = -b_{ii} \implies b_{ii} = 0$），仅由严格上三角成对自由元（$\mathbf{E}_{ij} - \mathbf{E}_{ji},\; i < j$）唯一确定，故 **$\dim \mathcal{A}^n = \dfrac{n(n-1)}{2}$**！
     - 检验直和维数：$\dfrac{n(n+1)}{2} + \dfrac{n(n-1)}{2} = n^2 = \dim\mathbb{R}^{n\times n}$！*(伏笔：$\mathbb{S}^n$ 将在第 16 章谱定理与正定锥中担任主角，而 $\mathcal{A}^n$ 正是第 56 章旋转李群 $SO(n)$ 的李代数 $\mathfrak{so}(n)$！)*
2. 设 $p(t) = a_0 + a_1 t + a_2 t^2 + a_3 t^3 \in \mathcal{P}_3(\mathbb{R})$，则 $p(0) = a_0,\; p'(0) = a_1$。故 $p \in U \iff a_0 = a_1 = 0 \iff p(t) = a_2 t^2 + a_3 t^3$，即 $U = \mathrm{span}(t^2, t^3)$（显然是 2 维子空间！）。
   将 $U$ 的基 $(t^2, t^3)$ 扩充为 $\mathcal{P}_3(\mathbb{R})$ 的基 $(t^2, t^3, 1, t)$。由**定理 10.8 证明构造**，商空间 $\mathcal{P}_3(\mathbb{R}) / U$ 的一组基为 **$(1 + U,\; t + U)$**，维数为 **$\dim(\mathcal{P}_3(\mathbb{R}) / U) = 4 - 2 = 2$**！
   *(洞见：任意多项式 $a_0 + a_1 t + a_2 t^2 + a_3 t^3$ 掉进商空间后，高阶项 $a_2 t^2 + a_3 t^3 \in U$ 全部被吸收归零，只留下在原点处的一阶线性近似 $(a_0 + a_1 t) + U$！)* $\blacksquare$

---

## 6. Python 可视化与数值/符号验证

本节配套脚本 [`scripts/ch10_vector_spaces_subspaces_basis.py`](../scripts/ch10_vector_spaces_subspaces_basis.py) 已在 `mathexpert` 环境中实跑通过，同步完成全章五大核心模块的 SymPy 精确符号验证与两张双联高清教学配图：

![R^3 子空间交和退化与不同基底下的坐标网格](../assets/ch10_subspaces_and_bases.png)

*图 1（左）：$\mathbb{R}^3$ 中两个过原点的二维平面子空间 $U, W$ 交于绿色一维直线 $U \cap W$，直观演示 Grassmann 公式 $\dim(U + W) = 2 + 2 - 1 = 3$；同时平面 $U$ 内的红色向量 $\mathbf{u}_3 = 0.85\mathbf{u}_1 - 0.4\mathbf{u}_2$ 展示线性相关退化。（右）：同一个红色向量 $\mathbf{v}$ 在灰色标准直角基下坐标为 $(3.5, 2.5)^\top$，而在蓝橙斜交基 $\mathcal{B} = (\mathbf{b}_1, \mathbf{b}_2)$ 下坐标化简为极其整洁的 $(2, 1)^\top$！*

![直和两两交零反例与商空间 R^2/U 几何降维](../assets/ch10_direct_sum_and_quotient.png)

*图 2（左）：$\mathbb{R}^2$ 中三条过原点直线 $U_1, U_2, U_3$ 虽然两两交集全是原点 $\{\mathbf{0}\}$，但目标向量 $(2, 2)^\top$ 存在橙色折线与红色斜线等多种不同拆解，彻底击破“两两交零即直和”的常见误区。（右）：商空间 $\mathbb{R}^2 / U$ 几何真相——所有平行于蓝色直线 $U$ 的虚线陪集 $\mathbf{v} + U$ 被典范商映射 $\pi$ 捏扁成横截红线上的单个点（同一陪集内不同代表元 $\mathbf{v}, \mathbf{v}'$ 之差必平行于 $U$），实现 $\dim(\mathbb{R}^2 / U) = 2 - 1 = 1$ 的对称降维！*

### 完整可运行 Python 验证与绘图脚本

```python
"""
第 10 章配套脚本：向量空间、子空间、线性无关与张成、不同基底下的坐标网格、
Grassmann 维数公式、三子空间“两两交为零≠直和”反例，以及商空间 V/U 的平行陪集几何。

生成图像：
1. assets/ch10_subspaces_and_bases.png
   - 左图：R^3 中两二维平面子空间 U, W 的交线 U∩W（Grassmann 公式 2+2-1=3）与平面内线性相关退化示意
   - 右图：同一向量 v 在标准正交基 E 与斜交基 B 下的网格与坐标对比（[v]_E = (3.5, 2.5)^T vs [v]_B = (2, 1)^T）
2. assets/ch10_direct_sum_and_quotient.png
   - 左图：R^2 中三条过原点直线 U1, U2, U3 两两交为零但非直和（同一向量 v=(2,2)^T 的多重拆解反例）
   - 右图：商空间 R^2 / U 的几何真容——平行陪集族 v + U 经典范映射 π 塌缩为一维直线，dim(V/U) = 2 - 1 = 1
"""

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
B1_VEC = np.array([1.5, 0.5])       # 图 1 右图：新基底第一向量 b1
B2_VEC = np.array([0.5, 1.5])       # 图 1 右图：新基底第二向量 b2
COORD_B = np.array([2.0, 1.0])      # 图 1 右图：目标向量在基底 B 下的坐标 [v]_B = (c1, c2)^T
QUOTIENT_DIR = np.array([2.0, 1.0]) # 图 2 右图：1 维子空间 U 的方向向量
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 10 章向量空间、基与坐标、Grassmann 维数公式与商空间良定义性的符号验证。"""
    print("=" * 80)
    print("第 10 章核心数学命题：SymPy 精确符号与 NumPy 数值验证")
    print("=" * 80)

    # 1. 非标准向量空间 (R_{++}, ⊕, ⊙) 与多项式空间 P_2(R) 基变换坐标验证
    x_p, a_s, b_s = sp.symbols("x a b", positive=True)
    oplus = lambda u, v: u * v
    odot = lambda c, u: u ** c
    lhs_dist = sp.simplify(odot(a_s + b_s, x_p))
    rhs_dist = sp.simplify(oplus(odot(a_s, x_p), odot(b_s, x_p)))
    print("[1] 非标准向量空间 (R_{++}, ⊕=乘法, ⊙=乘幂) 与多项式空间 P_2(R) 坐标验证:")
    print(f"    标量加法分配律检验：(a+b)⊙x = {lhs_dist} vs (a⊙x)⊕(b⊙x) = {rhs_dist} | 相等 = {lhs_dist == rhs_dist}")
    print(f"    零元检验：x ⊕ 1 = {oplus(x_p, 1)} | 负元检验：x ⊕ (1/x) = {oplus(x_p, 1 / x_p)}")

    t = sp.Symbol("t")
    p_poly = 3 * t ** 2 - 4 * t + 5
    c0, c1, c2 = sp.symbols("c0 c1 c2")
    poly_diff = sp.Poly(c0 + c1 * (t - 1) + c2 * (t - 1) ** 2 - p_poly, t)
    sol_poly = sp.solve(poly_diff.all_coeffs(), (c0, c1, c2))
    print(f"    多项式 p(t) = {p_poly} 在单项式基 (1, t, t^2) 下坐标 = (5, -4, 3)^T")
    print(f"    在移位基 (1, t-1, (t-1)^2) 下唯一坐标 = ({sol_poly[c0]}, {sol_poly[c1]}, {sol_poly[c2]})^T")

    # 2. 图 1 右图同一向量在标准基 E 与斜交基 B 下的坐标验证
    B_mat = np.column_stack([B1_VEC, B2_VEC])
    v_std = B_mat @ COORD_B
    coord_recovered = np.linalg.solve(B_mat, v_std)
    print("\n[2] 不同基底下的坐标表示检验（图 1 右图）:")
    print(f"    标准基坐标 [v]_E = {v_std.tolist()} | 新基 B 坐标 [v]_B = {coord_recovered.round(6).tolist()}")

    # 3. 例题 10.2：R^4 中两子空间 U, W 的 Grassmann 维数公式精确验证
    u1, u2 = sp.Matrix([1, 1, 0, 0]), sp.Matrix([0, 1, 1, 0])
    w1, w2 = sp.Matrix([1, 2, 1, 0]), sp.Matrix([0, 0, 1, 1])
    dim_U = sp.Matrix.hstack(u1, u2).rank()
    dim_W = sp.Matrix.hstack(w1, w2).rank()
    dim_U_plus_W = sp.Matrix.hstack(u1, u2, w1, w2).rank()
    ker_vecs = sp.Matrix.hstack(u1, u2, -w1, -w2).nullspace()
    inter_basis = [vec[0] * u1 + vec[1] * u2 for vec in ker_vecs]
    dim_inter = len(inter_basis)
    print("\n[3] 例题 10.2：R^4 子空间 Grassmann 维数公式验证:")
    print(f"    dim(U) = {dim_U}, dim(W) = {dim_W}, dim(U ∩ W) = {dim_inter}, dim(U + W) = {dim_U_plus_W}")
    print(f"    校验 dim(U) + dim(W) - dim(U ∩ W) = {dim_U + dim_W - dim_inter} == dim(U + W) = {dim_U_plus_W}")
    print(f"    U ∩ W 的一组基向量：{[v.T.tolist()[0] for v in inter_basis]}")

    # 4. 标量域敏感性：C^2 作为 C-向量空间 vs R-向量空间
    print("\n[4] 标量域改变维数：C^2 在 C 上 vs 在 R 上:")
    print("    dim_C(C^2) = 2（基为 e1=(1,0)^T, e2=(0,1)^T）")
    print(f"    dim_R(C^2) = {sp.Matrix.eye(4).rank()}（基为 (1,0)^T, (i,0)^T, (0,1)^T, (0,i)^T）")

    # 5. 商空间 R^3 / U 良定义性与维数验证
    u_dir = sp.Matrix([1, 1, 0])
    v1, v2 = sp.Matrix([2, 0, 3]), sp.Matrix([0, -1, 4])
    v1_alt, v2_alt = v1 + 5 * u_dir, v2 - 3 * u_dir
    diff_sum = (v1_alt + v2_alt) - (v1 + v2)
    in_U = sp.Matrix.hstack(u_dir, diff_sum).rank() == 1
    ext_basis = sp.Matrix.hstack(u_dir, sp.Matrix([0, 1, 0]), sp.Matrix([0, 0, 1]))
    print("\n[5] 商空间 R^3 / U（U = span{(1,1,0)^T}）良定义性与维数验证:")
    print(f"    (v1'+v2') - (v1+v2) = {diff_sum.T.tolist()[0]} ∈ U ? -> {in_U}（不依赖代表元！）")
    print(f"    基扩充矩阵秩 = {ext_basis.rank()} => 商空间基为 {{e2 + U, e3 + U}}，dim(R^3 / U) = 3 - 1 = 2")
    print("=" * 80)


def plot_subspaces_and_bases() -> None:
    """绘制图 1：R^3 子空间交和与线性相关退化 + 同一向量在两套基底网格下的坐标对比。"""
    apply_style()
    fig = plt.figure(figsize=(14.8, 6.2))
    ax1 = fig.add_subplot(1, 2, 1, projection="3d")
    ax2 = fig.add_subplot(1, 2, 2)

    s_grid = np.linspace(-1.6, 1.6, 16)
    XX, YY = np.meshgrid(s_grid, s_grid)
    ax1.plot_surface(XX, YY, 0.20 * XX + 0.15 * YY, color=PALETTE["blue"], alpha=0.26,
                     edgecolor=PALETTE["blue"], linewidth=0.35, rstride=3, cstride=3)
    ax1.plot_surface(XX, YY, -0.45 * XX + 0.65 * YY, color=PALETTE["orange"], alpha=0.24,
                     edgecolor=PALETTE["orange"], linewidth=0.35, rstride=3, cstride=3)

    t_line = np.linspace(-1.35, 1.35, 60)
    ax1.plot(t_line, 1.3 * t_line, 0.395 * t_line, color=PALETTE["green"], linewidth=3.2, zorder=10)

    u1, u2 = np.array([1.25, 0.0, 0.25]), np.array([0.0, 1.25, 0.1875])
    u3 = 0.85 * u1 - 0.40 * u2
    for vec, col in [(u1, PALETTE["blue"]), (u2, PALETTE["teal"]), (u3, PALETTE["red"])]:
        ax1.quiver(0, 0, 0, vec[0], vec[1], vec[2], color=col, linewidth=2.4, arrow_length_ratio=0.14)

    ax1.scatter([0], [0], [0], color=PALETTE["dark"], s=65, zorder=12)
    ax1.text(0.08, -0.35, -0.22, r"$\mathbf{0}$", fontsize=10, fontweight="bold", color=PALETTE["dark"])
    ax1.text(u1[0] + 0.06, u1[1] + 0.06, u1[2] + 0.02, r"$\mathbf{u}_1$", fontsize=9.5, fontweight="bold", color=PALETTE["blue"])
    ax1.text(u2[0] - 0.24, u2[1] + 0.06, u2[2] + 0.08, r"$\mathbf{u}_2$", fontsize=9.5, fontweight="bold", color=PALETTE["teal"])
    ax1.text(u3[0] + 0.05, u3[1] - 0.22, u3[2] - 0.24, r"$\mathbf{u}_3 = 0.85\mathbf{u}_1 - 0.4\mathbf{u}_2$（共面退化！）",
             fontsize=8.0, fontweight="bold", color=PALETTE["red"])
    ax1.text(-1.45, -1.35, -0.77, r"平面 $U$ ($\dim=2$)", fontsize=8.6, color=PALETTE["blue"], fontweight="bold")
    ax1.text(-1.45, 1.15, 1.52, r"平面 $W$ ($\dim=2$)", fontsize=8.6, color=PALETTE["orange"], fontweight="bold")
    ax1.text(0.95, 1.25, 0.68, r"$U \cap W$ ($\dim=1$)", fontsize=8.6, color=PALETTE["green"], fontweight="bold")
    ax1.set_xlim(-1.7, 1.7); ax1.set_ylim(-1.7, 1.7); ax1.set_zlim(-1.3, 1.5)
    ax1.set_xlabel("$x$", labelpad=4); ax1.set_ylabel("$y$", labelpad=4); ax1.set_zlabel("$z$", labelpad=4)
    ax1.view_init(elev=22, azim=-56)
    ax1.set_title(r"$\mathbb{R}^3$ 子空间与 Grassmann 公式：$\dim(U+W) = 2 + 2 - 1 = 3$", fontsize=10.6, fontweight="bold", pad=8)

    for k in range(-1, 6):
        ax2.axvline(k, color="#dddddd", linestyle="--", linewidth=0.8, zorder=1)
        ax2.axhline(k, color="#dddddd", linestyle="--", linewidth=0.8, zorder=1)
    t_grid = np.linspace(-2.5, 4.5, 2)
    for k in range(-2, 5):
        p1, p2 = k * B2_VEC + t_grid[0] * B1_VEC, k * B2_VEC + t_grid[1] * B1_VEC
        q1, q2 = k * B1_VEC + t_grid[0] * B2_VEC, k * B1_VEC + t_grid[1] * B2_VEC
        ax2.plot([p1[0], p2[0]], [p1[1], p2[1]], color=PALETTE["blue"], alpha=0.22, linewidth=1.0, zorder=2)
        ax2.plot([q1[0], q2[0]], [q1[1], q2[1]], color=PALETTE["orange"], alpha=0.24, linewidth=1.0, zorder=2)

    ax2.axhline(0.0, color=PALETTE["dark"], linewidth=1.0, zorder=3)
    ax2.axvline(0.0, color=PALETTE["dark"], linewidth=1.0, zorder=3)
    ax2.annotate("", xy=(1.0, 0.0), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["gray"], lw=2.0, mutation_scale=13), zorder=6)
    ax2.annotate("", xy=(0.0, 1.0), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["gray"], lw=2.0, mutation_scale=13), zorder=6)
    ax2.text(0.85, -0.32, r"$\mathbf{e}_1$", fontsize=9.2, color=PALETTE["gray"], fontweight="bold")
    ax2.text(-0.34, 0.85, r"$\mathbf{e}_2$", fontsize=9.2, color=PALETTE["gray"], fontweight="bold")

    ax2.annotate("", xy=tuple(B1_VEC), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=2.6, mutation_scale=15), zorder=7)
    ax2.annotate("", xy=tuple(B2_VEC), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.6, mutation_scale=15), zorder=7)
    ax2.text(B1_VEC[0] + 0.06, B1_VEC[1] - 0.30, r"$\mathbf{b}_1 = (1.5, 0.5)^\top$", fontsize=8.6, color=PALETTE["blue"], fontweight="bold")
    ax2.text(B2_VEC[0] - 0.42, B2_VEC[1] + 0.24, r"$\mathbf{b}_2 = (0.5, 1.5)^\top$", fontsize=8.6, color=PALETTE["orange"], fontweight="bold")

    c1_b1 = COORD_B[0] * B1_VEC
    v_target = c1_b1 + COORD_B[1] * B2_VEC
    ax2.plot([0.0, c1_b1[0], v_target[0]], [0.0, c1_b1[1], v_target[1]], color=PALETTE["blue"], linestyle="--", linewidth=1.8, zorder=6)
    ax2.plot([COORD_B[1] * B2_VEC[0], v_target[0]], [COORD_B[1] * B2_VEC[1], v_target[1]], color=PALETTE["orange"], linestyle="--", linewidth=1.6, zorder=6)
    ax2.annotate("", xy=tuple(v_target), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=3.0, mutation_scale=16), zorder=9)
    ax2.scatter([v_target[0]], [v_target[1]], color=PALETTE["red"], s=65, zorder=10)
    ax2.plot([v_target[0], v_target[0]], [0.0, v_target[1]], color=PALETTE["gray"], linestyle=":", linewidth=1.3, zorder=4)
    ax2.plot([0.0, v_target[0]], [v_target[1], v_target[1]], color=PALETTE["gray"], linestyle=":", linewidth=1.3, zorder=4)
    ax2.text(2.45, 0.62, r"$2\mathbf{b}_1$", fontsize=9.2, color=PALETTE["blue"], fontweight="bold")
    ax2.text(3.38, 1.65, r"$+\,1\mathbf{b}_2$", fontsize=9.2, color=PALETTE["orange"], fontweight="bold")
    ax2.annotate(
        r"同一个几何向量 $\mathbf{v}$：" + "\n" +
        rf"• 标准基 $\mathcal{{E}}$ 下：$[\mathbf{{v}}]_{{\mathcal{{E}}}} = ({v_target[0]:.1f},\; {v_target[1]:.1f})^\top$" + "\n" +
        rf"• 斜交基 $\mathcal{{B}}$ 下：$[\mathbf{{v}}]_{{\mathcal{{B}}}} = ({COORD_B[0]:.0f},\; {COORD_B[1]:.0f})^\top$" + "\n" +
        r"向量是本体，坐标只是选基后的门牌号！",
        xy=tuple(v_target), xytext=(0.15, 3.08),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.6),
        fontsize=8.3, color=PALETTE["dark"], linespacing=1.38, zorder=11,
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.97)
    )
    ax2.set_xlim(-0.7, 4.6); ax2.set_ylim(-0.6, 4.45); ax2.set_aspect("equal", adjustable="box")
    ax2.set_xlabel("$x_1$（标准基第一轴）"); ax2.set_ylabel("$x_2$（标准基第二轴）")
    ax2.set_title(r"基底网格与坐标唯一性：换基不改向量本体，只改坐标数字", fontsize=10.6, fontweight="bold")
    ax2.grid(False)

    fig.suptitle("第 10 章核心直觉（一）：高维子空间交和退化与不同基底下的坐标表示", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch10_subspaces_and_bases.png")
    plt.close(fig)


def plot_direct_sum_and_quotient() -> None:
    """绘制图 2：三子空间两两交为零≠直和反例 + 商空间 R^2 / U 平行陪集塌缩几何。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.6, 6.0))

    t_s = np.linspace(-1.0, 3.3, 100)
    ax1.axhline(0.0, color=PALETTE["blue"], linewidth=2.4, zorder=3, label=r"$U_1 = \mathrm{span}\{(1,0)^\top\}$（$x$ 轴）")
    ax1.axvline(0.0, color=PALETTE["green"], linewidth=2.4, zorder=3, label=r"$U_2 = \mathrm{span}\{(0,1)^\top\}$（$y$ 轴）")
    ax1.plot(t_s, t_s, color=PALETTE["purple"], linewidth=2.4, zorder=3, label=r"$U_3 = \mathrm{span}\{(1,1)^\top\}$（斜线 $y=x$）")

    ax1.annotate("", xy=(2.0, 0.0), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.6, ls="--", mutation_scale=15), zorder=7)
    ax1.annotate("", xy=(2.0, 2.0), xytext=(2.0, 0.0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.6, ls="--", mutation_scale=15), zorder=7)
    ax1.annotate("", xy=(2.0, 2.0), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=3.0, mutation_scale=16), zorder=8)
    ax1.scatter([0.0, 2.0], [0.0, 2.0], color=[PALETTE["dark"], PALETTE["red"]], s=[72, 78], zorder=10)
    ax1.text(-0.08, -0.26, r"$\mathbf{0} = U_i \cap U_j$", ha="right", fontsize=8.5, color=PALETTE["dark"], fontweight="bold")
    ax1.text(1.06, 0.12, r"拆解 A：$(2,0) \in U_1$", ha="center", fontsize=8.3, color=PALETTE["orange"], fontweight="bold")
    ax1.text(2.12, 0.98, r"$+\,(0,2) \in U_2$", ha="left", fontsize=8.3, color=PALETTE["orange"], fontweight="bold")
    ax1.text(0.88, 1.06, r"拆解 B：直接 $(2,2) \in U_3$", rotation=45, ha="center", va="bottom", fontsize=8.3, color=PALETTE["red"], fontweight="bold")
    ax1.annotate(
        r"致命陷阱：两两交集均为 $\{\mathbf{0}\}$ 绝非直和！" + "\n" +
        r"同一向量 $\mathbf{v} = (2, 2)^\top$ 有无穷多种拆分：" + "\n" +
        r"• 拆解 A：$(2,0) + (0,2) + (0,0)$" + "\n" +
        r"• 拆解 B：$(0,0) + (0,0) + (2,2)$" + "\n" +
        r"原因：$U_3 \cap (U_1 + U_2) = U_3 \neq \{\mathbf{0}\}$！",
        xy=(2.0, 2.0), xytext=(-0.92, 2.38),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.5),
        fontsize=7.9, color=PALETTE["dark"], linespacing=1.35, zorder=11,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.97)
    )
    ax1.set_xlim(-1.02, 3.35); ax1.set_ylim(-0.72, 3.68); ax1.set_aspect("equal", adjustable="box")
    ax1.set_xlabel("$x_1$"); ax1.set_ylabel("$x_2$")
    ax1.set_title(r"直和判别雷区：$\mathbb{R}^2 = U_1 \oplus U_2$ 成立，但 $U_1 + U_2 + U_3$ 非直和", fontsize=10.5, fontweight="bold")
    ax1.legend(loc="lower right", fontsize=7.6, framealpha=0.96)

    d_vec = QUOTIENT_DIR / np.linalg.norm(QUOTIENT_DIR)
    n_vec = np.array([-d_vec[1], d_vec[0]])
    t_coset = np.linspace(-3.6, 3.6, 100)
    coset_ks = [-2, -1, 0, 1, 2]
    coset_colors = [PALETTE["gray"], PALETTE["teal"], PALETTE["blue"], PALETTE["orange"], PALETTE["purple"]]
    for k, col in zip(coset_ks, coset_colors):
        pts = k * 0.85 * n_vec[:, None] + d_vec[:, None] * t_coset[None, :]
        lbl = (r"商空间零元：$\mathbf{0} + U = U$（过原点直线）" if k == 0
               else (r"平行陪集 $\mathbf{v} + U$（整条线 = 商空间里的一个点！）" if k == 2 else None))
        ax2.plot(pts[0], pts[1], color=col, linewidth=(3.0 if k == 0 else 1.8), linestyle=("-" if k == 0 else "--"), zorder=4, label=lbl)

    s_axis = np.linspace(-2.35, 2.35, 80)
    ax2.plot(s_axis * n_vec[0], s_axis * n_vec[1], color=PALETTE["red"], linewidth=2.4, zorder=6,
             label=r"典范商映射 $\pi(\mathbf{v}) = \mathbf{v} + U$ 压扁为 1 维商空间")
    for k in coset_ks:
        pt_q = k * 0.85 * n_vec
        ax2.scatter([pt_q[0]], [pt_q[1]], color=PALETTE["red"], s=58, edgecolor="white", linewidth=0.9, zorder=9)

    base_k2 = 2 * 0.85 * n_vec
    v_rep1, v_rep2 = base_k2 + 1.05 * d_vec, base_k2 + 2.55 * d_vec
    ax2.annotate("", xy=tuple(v_rep1), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["purple"], lw=2.0, mutation_scale=13), zorder=7)
    ax2.annotate("", xy=tuple(v_rep2), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["purple"], lw=2.0, ls=":", mutation_scale=13), zorder=7)
    ax2.annotate("", xy=tuple(v_rep2), xytext=tuple(v_rep1), arrowprops=dict(arrowstyle="-|>", color=PALETTE["green"], lw=2.8, mutation_scale=14), zorder=8)
    ax2.scatter([v_rep1[0], v_rep2[0]], [v_rep1[1], v_rep2[1]], color=PALETTE["purple"], s=58, zorder=10)
    ax2.text(v_rep1[0] - 0.14, v_rep1[1] + 0.18, r"$\mathbf{v}$", fontsize=9.2, color=PALETTE["purple"], fontweight="bold")
    ax2.text(v_rep2[0] + 0.12, v_rep2[1] - 0.16, r"$\mathbf{v}'$", fontsize=9.2, color=PALETTE["purple"], fontweight="bold")
    ax2.text(0.5 * (v_rep1[0] + v_rep2[0]) - 0.25, 0.5 * (v_rep1[1] + v_rep2[1]) + 0.30,
             r"$\mathbf{v}' - \mathbf{v} \in U$", fontsize=8.4, color=PALETTE["green"], fontweight="bold")
    ax2.annotate(
        r"$\mathbf{v}$ 与 $\mathbf{v}'$ 落在同一条平行线上" + "\n" +
        r"$\Longleftrightarrow \mathbf{v}' - \mathbf{v} \in U$" + "\n" +
        r"$\Longleftrightarrow \mathbf{v} + U = \mathbf{v}' + U$！" + "\n" +
        r"把每条平行线捏成 1 个点：$\dim(\mathbb{R}^2/U) = 2 - 1 = 1$",
        xy=tuple(base_k2), xytext=(-3.25, 2.02),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.5),
        fontsize=7.8, color=PALETTE["dark"], linespacing=1.35, zorder=11,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f2f7fd", edgecolor=PALETTE["blue"], alpha=0.97)
    )
    ax2.set_xlim(-3.35, 3.35); ax2.set_ylim(-2.55, 3.55); ax2.set_aspect("equal", adjustable="box")
    ax2.set_xlabel("$x_1$"); ax2.set_ylabel("$x_2$")
    ax2.set_title(r"商空间 $\mathbb{R}^2 / U$ 几何直觉：平行陪集千层饼塌缩降维", fontsize=10.5, fontweight="bold")
    ax2.legend(loc="lower right", fontsize=7.4, framealpha=0.96)

    fig.suptitle(r"第 10 章核心直觉（二）：直和唯一性反例与商空间 $V / U$ 的几何降维", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch10_direct_sum_and_quotient.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_subspaces_and_bases()
    plot_direct_sum_and_quotient()
```

---

## 7. 本章小结与分级刻意练习

### 核心脉络与 4 条记忆锚点
1. **公理化升维**：向量空间由封闭加法与数乘的 **8 条公理**定义，涵盖箭头、数组、矩阵、多项式、函数与非标准运算空间；标量域 $\mathbb{F}$ 不可省略（$\dim_{\mathbb{R}} V = 2\dim_{\mathbb{C}} V$）。子空间须含 $\mathbf{0}$ 且对线性组合封闭；任意交恒为子空间，但并集是子空间 $\iff$ 二者存在包含关系。
2. **维数良定义的纯公理主干**：**线性相关引理** $\longrightarrow$ **Steinitz 替换定理**（线性无关组长度 $\le$ 张成组长度） $\longrightarrow$ 任意两组基元素个数相等（$\dim V$ 良定义）+ 缩减/扩充定理 + 满维数快捷判别！全程零行列式、零循环！
3. **交、和与直和的精确账本**：**Grassmann 公式** $\dim(U + W) = \dim U + \dim W - \dim(U \cap W)$ 精确扣除重复计数；直和 $U_1 \oplus \cdots \oplus U_k$ 的本质是拆解唯一（等价于 $U_i \cap \sum_{j\neq i} U_j = \{\mathbf{0}\}$），切记 $k \ge 3$ 时“两两交零”绝不够！
4. **商空间 $V / U$ 的几何与代数统一**：借助等价关系 $\mathbf{v}_1 - \mathbf{v}_2 \in U$ 将所有平行陪集 $\mathbf{v} + U$ 各自捏成一个元素，经严格验证运算不依赖代表元（良定义），以零人为选择的方式完成降维 **$\dim(V / U) = \dim V - \dim U$**。

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题
1. **五大高频误区体检**（判断正误，假命题必须给出反例！）：
   - （a）集合 $S = \{(x, y)^\top \in \mathbb{R}^2 : xy = 0\}$（即 $x$ 轴与 $y$ 轴的并）对标量乘法封闭且包含零向量，因此它是 $\mathbb{R}^2$ 的子空间；
   - （b）集合 $W = \{p \in \mathcal{P}_3(\mathbb{R}) : \deg(p) = 3\}$（所有**恰好** 3 次的多项式）是 $\mathcal{P}_3(\mathbb{R})$ 的子空间；
   - （c）在 5 维向量空间 $V$ 中，任意两个 3 维子空间 $U, W$ 的交集 $U \cap W$ 必定至少含有一个非零向量；
   - （d）如果向量列表 $(\mathbf{v}_1, \mathbf{v}_2, \mathbf{v}_3)$ 线性无关，则列表 $(\mathbf{v}_1 + \mathbf{v}_2,\; \mathbf{v}_2 + \mathbf{v}_3,\; \mathbf{v}_3 + \mathbf{v}_1)$ 也必定线性无关；
   - （e）若 $V = U \oplus W_1 = U \oplus W_2$（$W_1, W_2$ 均为 $U$ 的补子空间），则必有 $W_1 = W_2$。
2. **三个子空间并集的经典推广**：如果 $V$ 是实向量空间（标量域为无穷域 $\mathbb{R}$），能否用**有限个真子空间**（每个都不等于整个 $V$）的并集覆盖整个 $V$？（*提示：思考 $\mathbb{R}^2$ 里能否用有限条过原点的直线把整个平面涂满！尝试用严谨反证法证明对一般 $\mathbb{R}$-向量空间答案都是“绝不可能”！*）

#### 🟡 计算与手推证明题
3. **函数空间中的线性无关判定（打通微积分与线代！）**：
   证明在实函数空间 $C(\mathbb{R})$ 中，三个指数函数 $\bigl(e^x,\; e^{2x},\; e^{3x}\bigr)$ 是**线性无关**的！（*提示：假设 $c_1 e^x + c_2 e^{2x} + c_3 e^{3x} \equiv 0$，既可以用连续求导在 $x = 0$ 取值，也可以两边同除以 $e^{3x}$ 再令 $x \to +\infty$ 一步步剥离系数！*）
4. **偶函数与奇函数的经典直和分解**：
   设 $V = \mathbb{R}^{\mathbb{R}}$ 为所有定义在 $\mathbb{R}$ 上的实函数构成的向量空间，记偶函数集合 $U_{\text{even}} := \{f \in V : \forall x,\; f(-x) = f(x)\}$，奇函数集合 $U_{\text{odd}} := \{f \in V : \forall x,\; f(-x) = -f(x)\}$。严格证明 $U_{\text{even}}, U_{\text{odd}}$ 均为子空间且 **$V = U_{\text{even}} \oplus U_{\text{odd}}$**！（*对比一下它和例题 10.3（1）对称/反对称矩阵直和分解在代数结构上有多么惊人的一致！*）
5. **商空间运算实战与子空间对应**：
   在 $\mathbb{R}^3$ 中，取子空间 $U := \{(x, y, z)^\top \in \mathbb{R}^3 : x + y + z = 0\}$。
   - 求出 $\dim U$ 与 $\dim(\mathbb{R}^3 / U)$；
   - 给出 $\mathbb{R}^3 / U$ 的一组基，并判断向量 $\mathbf{v}_1 = (3, 1, 2)^\top$ 与 $\mathbf{v}_2 = (10, -4, 0)^\top$ 是否代表商空间 $\mathbb{R}^3 / U$ 中的**同一个元素**！

#### 🔵 Python 探索与验证题
6. 打开 [`scripts/ch10_vector_spaces_subspaces_basis.py`](../scripts/ch10_vector_spaces_subspaces_basis.py)：
   - 修改顶部参数 `B1_VEC` 与 `B2_VEC` 为两根近乎平行的向量（`B1_VEC = np.array([1.5, 0.5])` 与 `B2_VEC = np.array([1.4, 0.55])`），重新运行观察图 1 右图中的平行四边形网格变得多么狭长畸变，并用 `np.linalg.solve(B_mat, [3.5, 2.5])` 计算同一个固定目标向量 $(3.5, 2.5)^\top$ 在这套近病态基下的坐标数字如何剧烈暴涨！（*这正是第 17 章**矩阵条件数 $\kappa(\mathbf{A})$**与数值病态的几何伏笔！*）
   - 在脚本中用 SymPy 检验：在实向量空间 $\mathcal{P}_3(\mathbb{R})$ 中，列表 $(1,\; x,\; \frac{1}{2}(3x^2 - 1),\; \frac{1}{2}(5x^3 - 3x))$（前四个 **Legendre 正交多项式**，将在第 14、31 章重逢！）是否构成一组基，并算出 $x^3$ 在这组基下的唯一坐标！

---

<details>
<summary><strong>点击查看全部练习的分步参考解答（请先独立思考后再展开）</strong></summary>

#### 练习 1 解答
- **（a）假！** 对加法不封闭！$(1, 0)^\top \in S$ 且 $(0, 1)^\top \in S$，但 $(1, 0)^\top + (0, 1)^\top = (1, 1)^\top \notin S$（因为 $1 \cdot 1 = 1 \neq 0$）！这也直接印证了定理 10.2（2）。
- **（b）假！** 既不含零多项式（零多项式不是 3 次），又对加法不封闭（例如 $p(t) = t^3 + t \in W,\; q(t) = -t^3 + 1 \in W$，但 $p + q = t + 1 \notin W$）！这就是为何定义 $\mathcal{P}_3(\mathbb{R})$ 必须说“次数**不超过** $3$”。
- **（c）真！** 由 Grassmann 维数公式（定理 10.6）及 $U + W \subseteq V \implies \dim(U + W) \le 5$：
  $$\dim(U \cap W) = \dim U + \dim W - \dim(U + W) \ge 3 + 3 - 5 = 1$$
  交集维数至少为 $1$，故必含非零向量！
- **（d）真！**（但在标量域特征为 2 的有限域上不成立，在本书 $\mathbb{F} \in \{\mathbb{R}, \mathbb{C}\}$ 上恒真！）设 $a(\mathbf{v}_1 + \mathbf{v}_2) + b(\mathbf{v}_2 + \mathbf{v}_3) + c(\mathbf{v}_3 + \mathbf{v}_1) = \mathbf{0}$，合并同类项得 $(a+c)\mathbf{v}_1 + (a+b)\mathbf{v}_2 + (b+c)\mathbf{v}_3 = \mathbf{0}$。由 $(\mathbf{v}_1, \mathbf{v}_2, \mathbf{v}_3)$ 线性无关得 $a+c = 0,\; a+b = 0,\; b+c = 0$。三式相加得 $2(a+b+c) = 0 \implies a+b+c = 0$，分别减前三式立得 $a = b = c = 0$！
- **（e）假！** 补子空间绝不唯一！反例：在 $\mathbb{R}^2$ 中取 $U = \mathrm{span}\{(1, 0)^\top\}$，则 $W_1 = \mathrm{span}\{(0, 1)^\top\}$ 与 $W_2 = \mathrm{span}\{(1, 1)^\top\}$ 都满足 $\mathbb{R}^2 = U \oplus W_1 = U \oplus W_2$，但 $W_1 \neq W_2$！

#### 练习 2 解答
**绝不可能！** 优雅反证法：假设 $V = U_1 \cup U_2 \cup \cdots \cup U_k$，其中每个 $U_i$ 都是 $V$ 的真子空间，且我们取**个数 $k \ge 2$ 最少**的一组覆盖（从而没有一个 $U_i$ 被其余诸子空间的并所包含！）。
1. 特别地，$U_1 \not\subseteq U_2 \cup \cdots \cup U_k$，故可挑出 $\mathbf{u} \in U_1$ 满足 $\mathbf{u} \notin \bigcup_{j=2}^k U_j$；又因 $U_1 \neq V$，可挑出 $\mathbf{v} \in V \setminus U_1$！
2. 考察包含无穷多个向量的直线族 $\{\mathbf{u} + t\mathbf{v} : t \in \mathbb{R}\}$：
   - 对任意 $t \neq 0$，都不可能有 $\mathbf{u} + t\mathbf{v} \in U_1$（否则 $\mathbf{v} = t^{-1}((\mathbf{u} + t\mathbf{v}) - \mathbf{u}) \in U_1$，矛盾！）；
   - 因此，这无穷多个非零参数 $t \in \mathbb{R} \setminus \{0\}$ 对应的向量 $\mathbf{u} + t\mathbf{v}$ 必须全部落进有限个集合 $U_2, \dots, U_k$ 里！
3. 由第 03 章**鸽巢原理**，必存在某个下标 $j \in \{2, \dots, k\}$ 以及两个**不同**的非零实数 $t_1 \neq t_2$，使得 $\mathbf{u} + t_1\mathbf{v} \in U_j$ 且 $\mathbf{u} + t_2\mathbf{v} \in U_j$！
4. 两向量相减得 $(t_1 - t_2)\mathbf{v} \in U_j \implies \mathbf{v} \in U_j$；进而 $\mathbf{u} = (\mathbf{u} + t_1\mathbf{v}) - t_1\mathbf{v} \in U_j$，与当初选取的 $\mathbf{u} \notin \bigcup_{j=2}^k U_j$ 彻底矛盾！$\blacksquare$

#### 练习 3 解答
**极简极限剥离证法（对接第 2 卷极限！）**：
设存在实数 $c_1, c_2, c_3 \in \mathbb{R}$ 使得对一切 $x \in \mathbb{R}$ 恒有：
$$c_1 e^x + c_2 e^{2x} + c_3 e^{3x} = 0$$
1. 两端同除以正数 $e^{3x}$ 得 $c_1 e^{-2x} + c_2 e^{-x} + c_3 = 0$；令 $x \to +\infty$，因 $e^{-2x} \to 0$ 且 $e^{-x} \to 0$，立得 **$c_3 = 0$**！
2. 方程退化为 $c_1 e^x + c_2 e^{2x} = 0$；两端同除以 $e^{2x}$ 得 $c_1 e^{-x} + c_2 = 0$；再令 $x \to +\infty$，立得 **$c_2 = 0$**！
3. 最后剩下 $c_1 e^x = 0$，因 $e^x > 0$ 立得 **$c_1 = 0$**！故 $(e^x, e^{2x}, e^{3x})$ 线性无关！（*推广：用同一招可立刻证明任意互不相同的实数 $\lambda_1 < \lambda_2 < \cdots < \lambda_m$ 对应的指数函数族 $(e^{\lambda_1 x}, \dots, e^{\lambda_m x})$ 全部线性无关！*）$\blacksquare$

#### 练习 4 解答
1. **子空间验证**：零函数满足 $0(-x) = 0 = -0$，故在两者之中；若 $f, g \in U_{\text{even}}$，则 $(af + bg)(-x) = af(-x) + bg(-x) = af(x) + bg(x) = (af+bg)(x)$，故 $U_{\text{even}}$ 是子空间；同理 $U_{\text{odd}}$ 是子空间。
2. **和满整个空间**：对任意函数 $f \in \mathbb{R}^{\mathbb{R}}$，构造显式拆解：
   $$f(x) = \underbrace{\frac{f(x) + f(-x)}{2}}_{f_{\text{even}}(x)} + \underbrace{\frac{f(x) - f(-x)}{2}}_{f_{\text{odd}}(x)}$$
   易验 $f_{\text{even}}(-x) = f_{\text{even}}(x) \in U_{\text{even}}$ 且 $f_{\text{odd}}(-x) = -f_{\text{odd}}(x) \in U_{\text{odd}}$！
3. **交集为零**：若 $h \in U_{\text{even}} \cap U_{\text{odd}}$，则对一切 $x \in \mathbb{R}$ 有 $h(x) = h(-x) = -h(x) \implies 2h(x) = 0 \implies h(x) \equiv 0$！由定理 10.5（2）立证 $V = U_{\text{even}} \oplus U_{\text{odd}}$！$\blacksquare$

#### 练习 5 解答
1. 方程 $x + y + z = 0 \iff z = -x - y$，故 $U$ 中任意向量可唯一表为 $x(1, 0, -1)^\top + y(0, 1, -1)^\top$，得 $\dim U = 2$！由商空间维数定理 10.8，**$\dim(\mathbb{R}^3 / U) = 3 - 2 = 1$**。
2. 任取一个**不在 $U$ 内**的向量（例如 $\mathbf{e}_1 = (1, 0, 0)^\top$，满足 $1 + 0 + 0 = 1 \neq 0$），将 $U$ 的基扩充为 $\mathbb{R}^3$ 的基，立得 $\mathbb{R}^3 / U$ 的一组基为 **$\{\mathbf{e}_1 + U\}$**！
3. 检验 $\mathbf{v}_1$ 与 $\mathbf{v}_2$ 是否代表同一陪集：计算它们的差
   $$\mathbf{v}_1 - \mathbf{v}_2 = (3, 1, 2)^\top - (10, -4, 0)^\top = (-7,\; 5,\; 2)^\top$$
   核验坐标之和：$-7 + 5 + 2 = \mathbf{0}$！因此 $\mathbf{v}_1 - \mathbf{v}_2 \in U$，故 **$\mathbf{v}_1 + U = \mathbf{v}_2 + U$，它们精确代表商空间中的同一个元素！**（实质上，陪集 $\mathbf{v} + U$ 完全由三个分量之和 $x + y + z$ 唯一决定：$\mathbf{v}_1$ 与 $\mathbf{v}_2$ 的分量和均等于 $6$！）$\blacksquare$

#### 练习 6 解答
1. 当把 `B1_VEC = [1.5, 0.5]`、`B2_VEC = [1.4, 0.55]` 改得几乎共线时，斜交基网格会被拉成极扁的菱形细条；求逆计算同一固定向量 $\mathbf{v} = (3.5, 2.5)^\top$ 在这套近病态基下的精确坐标，竟然暴涨为 $[\mathbf{v}]_{\mathcal{B}} = (-12.6,\; +16.0)^\top$（检验：$-12.6(1.5, 0.5) + 16.0(1.4, 0.55) = (-18.9, -6.3) + (22.4, 8.8) = (3.5, 2.5)$！）——两个巨大的相反方向步长相抵才能凑出个小目标，这正是数值不稳定（高条件数）的本质几何图景！
2. 四个 Legendre 多项式次数严格递增为 $0, 1, 2, 3$，按最高次项逐阶剥离立知线性无关，恰含 4 个向量故为 $\mathcal{P}_3(\mathbb{R})$ 的一组基；用 SymPy 求解得：
   $$x^3 = 0 \cdot P_0(x) + \frac{3}{5} P_1(x) + 0 \cdot P_2(x) + \frac{2}{5} P_3(x) \implies [x^3]_{\text{Legendre}} = \left(0,\; \frac{3}{5},\; 0,\; \frac{2}{5}\right)^\top$$

</details>
