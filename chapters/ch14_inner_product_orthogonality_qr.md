# 第 14 章：内积空间、正交投影与 QR 分解

> **第 3 卷 · 线性代数与矩阵论（5 / 9）**

---

## 1. 章节导读与知识坐标

- **前置依赖**：[第 10 章：向量空间、子空间、基与维数](./ch10_vector_spaces_subspaces_basis.md)（抽象向量空间与直和 $U \oplus W$）、[第 11 章：线性映射、矩阵表示、基变换与对偶空间](./ch11_linear_maps_matrices_dual.md)（基变换与矩阵乘法）、[第 12 章：线性方程组、高斯消元、LU 分解与四大子空间](./ch12_linear_systems_lu_four_subspaces.md)（四大子空间正交补直觉与实/复 Gram 保秩律 $\mathrm{rank}(\mathbf{A}^*\mathbf{A}) = \mathrm{rank}(\mathbf{A})$），以及 [第 13 章：行列式、分块矩阵、Schur 补与 Woodbury 恒等式](./ch13_determinants_schur_woodbury.md)（行列式定向与可逆性判据）。
- **本章核心问题**：
  1. 在第 10–11 章里，抽象向量空间只有加法与数乘，根本谈不上“长度”“距离”和“垂直”！一旦给实或复向量空间装入**内积（Inner Product）**这套几何标尺，为什么它会自动推演出 **Cauchy-Schwarz 不等式**、三角不等式、**平行四边形法则**与 **极化恒等式**？为什么 $L_1$ 和 $L_\infty$ 范数无论怎样构造，都绝不可能来自任何内积？
  2. 当超定线性方程组 $\mathbf{Ax} = \mathbf{b}$ 无解（$\mathbf{b} \notin \mathcal{C}(\mathbf{A})$）时，如何从列空间 $\mathcal{C}(\mathbf{A})$ 里找出离 $\mathbf{b}$ **严格唯一最近**的最佳逼近点 $\hat{\mathbf{b}} = \mathbf{P}\mathbf{b}$？为什么**正交投影矩阵**的充要代数刻画恰好是 **$\mathbf{P}^2 = \mathbf{P}$ 且 $\mathbf{P}^* = \mathbf{P}$**？缺少对称性会变成什么？
  3. 任意列满秩矩阵都可分解为“标准正交基 $\times$ 上三角阵”——**QR 分解（$\mathbf{A} = \mathbf{QR}$）**。为什么经典 **Gram-Schmidt（CGS）** 在病态矩阵上会惨烈地丢失正交性，而改进版 **MGS**、**Householder 镜面反射**与 **Givens 平面旋转** 如何从根本上守住机器精度？为什么用 QR 求解最小二乘远胜直接求解正规方程 $\mathbf{A}^\top\mathbf{A}\hat{\mathbf{x}} = \mathbf{A}^\top\mathbf{b}$？
- **本章知识清单**：
  - **实/复内积空间公理体系**：五大经典内积模型（欧氏、酉空间、加权、Frobenius、$L^2$ 函数空间）、诱导范数、**Cauchy-Schwarz 不等式**、三角不等式、勾股定理（含复数域逆命题失效反例）、**平行四边形法则**与**实/复极化恒等式**；
  - **正交基、Gram-Schmidt 与正交投影定理**：正交组线性无关性、Gram-Schmidt 正交化、Parseval 等式与 Bessel 不等式、正交补 $W^\perp$、$V = W \oplus W^\perp$、$(W^\perp)^\perp = W$ 及**唯一最佳逼近定理**；
  - **正交投影矩阵与线性最小二乘**：$\mathbf{P}^2 = \mathbf{P},\; \mathbf{P}^* = \mathbf{P}$ 充要刻画（附斜投影反例）、显式公式 $\mathbf{Q}\mathbf{Q}^*$ 与 $\mathbf{A}(\mathbf{A}^*\mathbf{A})^{-1}\mathbf{A}^*$、**正规方程 $\mathbf{A}^*\mathbf{A}\hat{\mathbf{x}} = \mathbf{A}^*\mathbf{b}$** 的几何投影与纯代数双证明（含秩亏相容性）；
  - **正交矩阵 $O(n)$、特殊正交旋转群 $SO(n)$ 与酉矩阵 $U(n)$**：五大等价刻画（用极化恒等式由保长反推保内积）、行列式 $\pm 1$（旋转 vs 反射）、2D 旋转/反射矩阵与高瘦半正交陷阱；
  - **QR 分解三大算法**：瘦型与完整型 QR 唯一性定理、**CGS vs MGS** 数值稳定性剖析、**Householder 镜面反射器**（含防灾难性抵消符号法则）与 **Givens 平面旋转**单点消零推导。

---

## 2. 从已知出发：给“抽象向量空间”装上尺子与量角器

你在高中平面与空间解析几何里早就用过向量的数量积 $\mathbf{u} \cdot \mathbf{v} = \|\mathbf{u}\|\|\mathbf{v}\|\cos\theta = \sum u_i v_i$：它一举干了两件大事——算长度 $\|\mathbf{u}\| = \sqrt{\mathbf{u}\cdot\mathbf{u}}$，以及判垂直 $\mathbf{u} \cdot \mathbf{v} = 0$。

到了现代数学与科研论文里，这套几何直觉被推向了三个更深远的维度：
1. **对象推广（不再局限于箭头！）**：不仅 $\mathbb{R}^n$ 和 $\mathbb{C}^n$ 里有“垂直”，矩阵空间 $\mathbb{R}^{m\times n}$ 里两个矩阵也能算“内积” $\mathrm{tr}(\mathbf{A}^\top\mathbf{B})$，甚至连续函数空间 $C[a, b]$ 里两个多项式或三角函数也能用积分 $\int_a^b f(x)g(x)\,dx = 0$ 判定“彼此垂直”！（这正是第 27 章傅里叶分析与第 31 章希尔伯特空间的共同基石！）
2. **垂线段最短 $\to$ 最佳逼近与最小二乘**：小学几何就知道“从直线外一点向直线作垂线，垂线段最短”。把“直线”换成任意 $n$ 维子空间 $\mathcal{C}(\mathbf{A})$，把“点”换成高维向量 $\mathbf{b}$，“垂足”就是正交投影 $\hat{\mathbf{b}} = \mathbf{P}\mathbf{b}$，它天然就是超定方程组 $\mathbf{Ax} = \mathbf{b}$ 的**最小二乘最优解**！
3. **保长刚体变换 $\to$ 数值最稳的 QR 分解**：在第 12 章我们用剪切初等矩阵（不保长度，可能放大误差！）把 $\mathbf{A}$ 消成上三角，得到 $\mathbf{PA} = \mathbf{LU}$；本章改用**绝对不拉伸、不压缩长度的刚体镜面反射（Householder）与平面旋转（Givens）**把 $\mathbf{A}$ 消成上三角，瞬间诞生数值线代中最稳如磐石的矩阵分解——**$\mathbf{A} = \mathbf{Q}\mathbf{R}$**！

---

## 3. 核心直觉与几何图像

### 直觉 1：正交投影与最小二乘 = 同一枚硬币的 3D 与 2D 两面
请先欣赏后文**图 1**（例题 14.1 的双重视角实景）：
- **左图（3D 向量空间视角）**：三个观测值拼成的目标向量 $\mathbf{b} = (1, 3, 2)^\top$ 悬空飘在矩阵列空间平面 $\mathcal{C}(\mathbf{A})$ 之外，因此 $\mathbf{Ax} = \mathbf{b}$ 无精确解。向淡蓝色平面作垂线落下的红色垂足 $\hat{\mathbf{b}} = \mathbf{P}\mathbf{b}$，把残差 $\mathbf{e} = \mathbf{b} - \hat{\mathbf{b}}$ 垂直钉在平面上（带鲜红立体直角符号）。对于平面内任意其他候选点 $\mathbf{w}$，勾股定理立刻保证斜边长度严格大于直角边：$\|\mathbf{b} - \mathbf{w}\|^2 = \|\mathbf{e}\|^2 + \|\hat{\mathbf{b}} - \mathbf{w}\|^2 > \|\mathbf{e}\|^2$！
- **右图（2D 数据拟合视角）**：同一组方程画在 $(t, y)$ 平面上，恰好是拿直线 $\hat{y} = \hat{c}_0 + \hat{c}_1 t$ 去拟合三个不共线点 $(0,1), (1,3), (2,2)$！3D 空间里那根垂直红柱 $\mathbf{e}$ 的长度平方 $\|\mathbf{e}\|_2^2 = 1.50$，精确等于 2D 拟合图里三条红色竖直误差段平方和 $e_1^2 + e_2^2 + e_3^2$！而“残差垂直于列空间” $\mathbf{A}^\top\mathbf{e} = \mathbf{0}$ 展开，恰好就是 $\sum e_i = 0$（正负残差总和抵消）且 $\sum t_i e_i = 0$（残差与横坐标力矩平衡）！

### 直觉 2：Householder 镜面反射与 QR 分解的稳定性天堑
再看后文**图 2**：
- **左图（镜面反射双选之谜）**：要把蓝色向量 $\mathbf{x}$ 严格保长地“照镜子”反射到 $x_1$ 坐标轴上，等长虚线圆与 $x_1$ 轴有两个交点：$-\|\mathbf{x}\|\mathbf{e}_1$ 与 $+\|\mathbf{x}\|\mathbf{e}_1$，对应绿实线与橙虚线两面合法镜子。当 $\mathbf{x}$ 靠近 $+x_1$ 轴时，右侧橙色法向量 $\mathbf{v}_- = \mathbf{x} - \|\mathbf{x}\|\mathbf{e}_1$ 极其短小（首分量由几乎相等的两个大数相减，浮点有效位大量蒸发！），而左侧绿色法向量 $\mathbf{v}_+ = \mathbf{x} + \|\mathbf{x}\|\mathbf{e}_1$ 粗壮稳固（首分量同号相加，零抵消！）。这就是工业界一律选用 **$\mathbf{v} = \mathbf{x} + \mathrm{sgn}(x_1)\|\mathbf{x}\|_2\mathbf{e}_1$** 的几何秘密！
- **右图（三大 QR 算法正交稳定性对决）**：虽然经典 Gram-Schmidt（CGS）、改进 MGS 与 Householder QR 在精确数学里给出完全一样的分解，但在双精度浮点实测中，随着条件数 $\kappa(\mathbf{A})$ 爬升，CGS 的正交误差按 $O(\epsilon_{\text{mach}}\kappa^2)$ 失控，在 $\kappa \approx 10^8$ 彻底崩盘成 $O(1)$；MGS 延缓为 $O(\epsilon_{\text{mach}}\kappa)$；唯有每步都乘严格正交刚体矩阵的 **Householder QR**，哪怕 $\kappa = 10^{12}$ 依然死死钉在 $10^{-15}$ 的机器精度底线上纹丝不动！

---

## 4. 严谨定义、核心定理与无跳步推导

### 4.1 实/复内积空间公理、Cauchy-Schwarz 与极化恒等式

**定义 14.1（内积空间，Inner Product Space）**
设 $V$ 是数域 $\mathbb{F}$（$\mathbb{R}$ 或 $\mathbb{C}$）上的向量空间。称二元函数 $\langle \cdot, \cdot \rangle : V \times V \to \mathbb{F}$ 为 $V$ 上的一个**内积（Inner Product）**，如果对任意 $\mathbf{u}, \mathbf{v}, \mathbf{w} \in V$ 及标量 $\alpha, \beta \in \mathbb{F}$，它满足以下三条公理：
1. **（共轭对称性，Conjugate Symmetry）**
   $$\langle \mathbf{u}, \mathbf{v} \rangle = \overline{\langle \mathbf{v}, \mathbf{u} \rangle}$$
   *(当 $\mathbb{F} = \mathbb{R}$ 时退化为普通对称性 $\langle \mathbf{u}, \mathbf{v}\rangle = \langle \mathbf{v}, \mathbf{u}\rangle$；特别地，令 $\mathbf{v} = \mathbf{u}$ 得 $\langle \mathbf{u}, \mathbf{u}\rangle = \overline{\langle \mathbf{u}, \mathbf{u}\rangle}$，自动保证了 **$\langle \mathbf{u}, \mathbf{u}\rangle \in \mathbb{R}$**！)*
2. **（对第二变量的线性性，Linearity in the Second Argument）**
   $$\langle \mathbf{u}, \alpha\mathbf{v} + \beta\mathbf{w} \rangle = \alpha\langle \mathbf{u}, \mathbf{v} \rangle + \beta\langle \mathbf{u}, \mathbf{w} \rangle$$
   *(结合公理 1 立刻导出**对第一变量的共轭线性性**：$\langle \alpha\mathbf{u} + \beta\mathbf{v}, \mathbf{w}\rangle = \overline{\langle \mathbf{w}, \alpha\mathbf{u}+\beta\mathbf{v}\rangle} = \overline{\alpha}\langle \mathbf{u}, \mathbf{w}\rangle + \overline{\beta}\langle \mathbf{v}, \mathbf{w}\rangle$！这种一边线性、一边共轭线性的形式称为**半双线性形式，Sesquilinear Form**。)*
3. **（正定性，Positive Definiteness）**
   $$\langle \mathbf{u}, \mathbf{u} \rangle \ge 0, \qquad \text{且}\quad \langle \mathbf{u}, \mathbf{u}\rangle = 0 \iff \mathbf{u} = \mathbf{0}$$

配备了内积的向量空间 $(V, \langle \cdot, \cdot\rangle)$ 称为**内积空间**（有限维实内积空间常称**欧几里得空间，Euclidean Space**，有限维复内积空间常称**酉空间，Unitary Space**）。由内积自然定义的**诱导范数（Induced Norm）**与距离为：
$$\|\mathbf{u}\| := \sqrt{\langle \mathbf{u}, \mathbf{u} \rangle} \ge 0, \qquad d(\mathbf{u}, \mathbf{v}) := \|\mathbf{u} - \mathbf{v}\|$$

> 💡 **论文符号对照（复内积线性槽约定！）**：
> 在**实数域 $\mathbb{R}$** 上，左右两槽完全对称，所有教材与论文写法毫无区别。在**复数域 $\mathbb{C}$** 上，存在两套等价的行业惯例：
> - **矩阵论与物理惯例（本教程遵从 `NOTATION.md` 采用此标准）**：标准复内积写为 $\langle \mathbf{x}, \mathbf{y}\rangle = \mathbf{x}^*\mathbf{y} = \sum_{i=1}^n \overline{x_i} y_i$，即**右槽（第二变量）线性、左槽共轭线性**（与量子力学 Dirac 括号 $\langle \psi \mid \phi\rangle$ 及矩阵乘积 $\mathbf{Q}^*\mathbf{x}$ 天然对齐！）；
> - **纯数学泛函惯例（如 Rudin / Axler 教材）**：取 $\langle \mathbf{x}, \mathbf{y}\rangle = \sum_{i=1}^n x_i \overline{y_i} = \mathbf{y}^*\mathbf{x}$，即**左槽线性、右槽共轭线性**。
> 阅读复空间论文时只需扫一眼作者写的是 $\mathbf{x}^*\mathbf{y}$ 还是 $\mathbf{y}^*\mathbf{x}$，把系数共轭位置对调即可 100% 无缝换算！

#### 五大经典内积空间模型（看清内积的普适性！）

| 向量空间 $V$ | 内积公式 $\langle \mathbf{u}, \mathbf{v}\rangle$ | 对应诱导范数 $\|\mathbf{u}\|$ |
| :--- | :--- | :--- |
| 标准欧氏空间 $\mathbb{R}^n$ | $\mathbf{u}^\top \mathbf{v} = \sum_{i=1}^n u_i v_i$ | 欧氏 $L_2$ 范数 $\sqrt{\sum u_i^2}$ |
| 标准酉空间 $\mathbb{C}^n$ | $\mathbf{u}^* \mathbf{v} = \sum_{i=1}^n \overline{u_i} v_i$ | 复 $L_2$ 范数 $\sqrt{\sum |u_i|^2}$ |
| 加权欧氏空间 $(\mathbb{R}^n, \mathbf{W})$ | $\mathbf{u}^\top \mathbf{W} \mathbf{v}$（$\mathbf{W}$ 对称正定，Ch 16 详解） | 马氏/加权范数 $\sqrt{\mathbf{u}^\top\mathbf{W}\mathbf{u}}$ |
| 矩阵空间 $\mathbb{F}^{m \times n}$ | **Frobenius 内积** $\mathrm{tr}(\mathbf{A}^*\mathbf{B}) = \sum_{i,j}\overline{a_{ij}}b_{ij}$ | Frobenius 范数 $\|\mathbf{A}\|_F = \sqrt{\sum |a_{ij}|^2}$ |
| 连续函数空间 $C[a, b]$ | **$L^2$ 内积** $\int_a^b \overline{f(x)}\,g(x)\,dx$ | $L^2$ 范数 $\bigl(\int_a^b |f(x)|^2\,dx\bigr)^{1/2}$ |

*(⚠️ 反例提醒：在 $\mathbb{C}^n$ 上绝不能用无共轭的 $\mathbf{u}^\top\mathbf{v}$ 当内积！取非零向量 $\mathbf{u} = (1, i)^\top \in \mathbb{C}^2$，得 $\mathbf{u}^\top\mathbf{u} = 1^2 + i^2 = 0$，直接违背正定性公理 3！)*

---

**定理 14.1（Cauchy-Schwarz 不等式、三角不等式与勾股定理）**
在任意实或复内积空间 $(V, \langle \cdot, \cdot\rangle)$ 中，对一切 $\mathbf{u}, \mathbf{v} \in V$：
1. **（Cauchy-Schwarz 不等式）**
   $$|\langle \mathbf{u}, \mathbf{v} \rangle| \le \|\mathbf{u}\|\,\|\mathbf{v}\|$$
   且等号成立 **$\iff$** $\mathbf{u}$ 与 $\mathbf{v}$ **线性相关**！
2. **（三角不等式与反三角不等式）**
   $$\|\mathbf{u} + \mathbf{v}\| \le \|\mathbf{u}\| + \|\mathbf{v}\|, \qquad \bigl|\|\mathbf{u}\| - \|\mathbf{v}\|\bigr| \le \|\mathbf{u} - \mathbf{v}\|$$
   *(结合绝对齐次性 $\|\alpha\mathbf{u}\| = \sqrt{\overline{\alpha}\alpha\langle\mathbf{u},\mathbf{u}\rangle} = |\alpha|\,\|\mathbf{u}\|$ 与正定性，诱导范数严格满足范数全部公理！)*
3. **（勾股定理，Pythagorean Theorem）** 若 $\mathbf{u} \perp \mathbf{v}$（即 $\langle \mathbf{u}, \mathbf{v}\rangle = 0$），则：
   $$\|\mathbf{u} + \mathbf{v}\|^2 = \|\mathbf{u}\|^2 + \|\mathbf{v}\|^2$$

**完整无跳步证明（实/复通用，彻底避开实数判别式局限！）**：
1. **证 Cauchy-Schwarz**：
   - 若 $\mathbf{u} = \mathbf{0}$，两端皆为 $0$，且 $\{\mathbf{0}, \mathbf{v}\}$ 显然线性相关，成立！
   - 若 $\mathbf{u} \neq \mathbf{0}$（故 $\|\mathbf{u}\| > 0$），构造 $\mathbf{v}$ 减掉沿 $\mathbf{u}$ 方向正交投影后的残差向量：
     $$\mathbf{w} := \mathbf{v} - \frac{\langle \mathbf{u}, \mathbf{v}\rangle}{\|\mathbf{u}\|^2}\mathbf{u}$$
     先检验 $\mathbf{w}$ 与 $\mathbf{u}$ 严格正交（使用第二变量线性公理 2！）：
     $$\langle \mathbf{u}, \mathbf{w}\rangle = \langle \mathbf{u}, \mathbf{v}\rangle - \frac{\langle \mathbf{u}, \mathbf{v}\rangle}{\|\mathbf{u}\|^2}\underbrace{\langle \mathbf{u}, \mathbf{u}\rangle}_{=\,\|\mathbf{u}\|^2} = 0$$
     由公理 3 正定性，$\|\mathbf{w}\|^2 \ge 0$。将其展开（利用第一变量共轭线性与 $\langle \mathbf{u}, \mathbf{w}\rangle = 0 \implies \langle \mathbf{w}, \mathbf{u}\rangle = 0$）：
     $$0 \le \|\mathbf{w}\|^2 = \left\langle \mathbf{v} - \frac{\langle \mathbf{u}, \mathbf{v}\rangle}{\|\mathbf{u}\|^2}\mathbf{u},\; \mathbf{w}\right\rangle = \langle \mathbf{v}, \mathbf{w}\rangle - 0 = \left\langle \mathbf{v},\; \mathbf{v} - \frac{\langle \mathbf{u}, \mathbf{v}\rangle}{\|\mathbf{u}\|^2}\mathbf{u}\right\rangle = \|\mathbf{v}\|^2 - \frac{\langle \mathbf{u}, \mathbf{v}\rangle \overbrace{\langle \mathbf{v}, \mathbf{u}\rangle}^{=\,\overline{\langle \mathbf{u}, \mathbf{v}\rangle}}}{\|\mathbf{u}\|^2} = \|\mathbf{v}\|^2 - \frac{|\langle \mathbf{u}, \mathbf{v}\rangle|^2}{\|\mathbf{u}\|^2}$$
     移项同乘 $\|\mathbf{u}\|^2$ 并开平方，立得 $|\langle \mathbf{u}, \mathbf{v}\rangle| \le \|\mathbf{u}\|\|\mathbf{v}\|$！
   - **等号充要条件**：上述唯一不等号取等 $\iff \|\mathbf{w}\|^2 = 0 \iff \mathbf{w} = \mathbf{0} \iff \mathbf{v} = \frac{\langle \mathbf{u}, \mathbf{v}\rangle}{\|\mathbf{u}\|^2}\mathbf{u} \iff \mathbf{u}, \mathbf{v}$ 线性相关！
   *(立即可摘的几何定义：在实内积空间中，由 $-1 \le \frac{\langle \mathbf{u}, \mathbf{v}\rangle}{\|\mathbf{u}\|\|\mathbf{v}\|} \le 1$，任意两个非零向量的**夹角** $\theta := \arccos\frac{\langle \mathbf{u}, \mathbf{v}\rangle}{\|\mathbf{u}\|\|\mathbf{v}\|} \in [0, \pi]$ 严格良定义！)*
2. **证三角不等式**：展开 $\|\mathbf{u}+\mathbf{v}\|^2$ 并利用 $z + \bar{z} = 2\mathrm{Re}(z) \le 2|z|$ 与 Cauchy-Schwarz：
   $$\|\mathbf{u} + \mathbf{v}\|^2 = \|\mathbf{u}\|^2 + \langle \mathbf{u}, \mathbf{v}\rangle + \overline{\langle \mathbf{u}, \mathbf{v}\rangle} + \|\mathbf{v}\|^2 = \|\mathbf{u}\|^2 + 2\mathrm{Re}\langle \mathbf{u}, \mathbf{v}\rangle + \|\mathbf{v}\|^2 \le \|\mathbf{u}\|^2 + 2|\langle \mathbf{u}, \mathbf{v}\rangle| + \|\mathbf{v}\|^2 \le (\|\mathbf{u}\| + \|\mathbf{v}\|)^2$$
   两端非负开方得 $\|\mathbf{u}+\mathbf{v}\| \le \|\mathbf{u}\| + \|\mathbf{v}\|$！把 $\mathbf{u} = (\mathbf{u}-\mathbf{v}) + \mathbf{v}$ 代入即得 $\|\mathbf{u}\| - \|\mathbf{v}\| \le \|\mathbf{u}-\mathbf{v}\|$，互换 $\mathbf{u}, \mathbf{v}$ 得反三角不等式！
3. **证勾股定理**：把 $\langle \mathbf{u}, \mathbf{v}\rangle = 0$ 代入上式即得 $\|\mathbf{u}+\mathbf{v}\|^2 = \|\mathbf{u}\|^2 + \|\mathbf{v}\|^2$！$\blacksquare$

> ⚠️ **复内积空间必防陷阱（勾股定理逆命题在 $\mathbb{C}$ 上不成立！）**：
> 在实内积空间里，$\|\mathbf{u}+\mathbf{v}\|^2 = \|\mathbf{u}\|^2 + \|\mathbf{v}\|^2 \iff 2\langle \mathbf{u}, \mathbf{v}\rangle = 0 \iff \mathbf{u} \perp \mathbf{v}$；
> 但在**复内积空间**里，该等式只能推出 $\mathrm{Re}\langle \mathbf{u}, \mathbf{v}\rangle = 0$，绝推不出 $\langle \mathbf{u}, \mathbf{v}\rangle = 0$！
> **反例**：在 $\mathbb{C}^1$ 中取 $u = 1,\; v = i$，有 $|1 + i|^2 = 2 = |1|^2 + |i|^2$，但 $\langle 1, i\rangle = \bar{1}\cdot i = i \neq 0$，二者并不正交！

---

**定理 14.2（平行四边形法则与极化恒等式）**
在内积空间 $(V, \langle \cdot, \cdot\rangle)$ 中，诱导范数必满足：
1. **（平行四边形法则，Parallelogram Law）** 对任意 $\mathbf{u}, \mathbf{v} \in V$：
   $$\|\mathbf{u} + \mathbf{v}\|^2 + \|\mathbf{u} - \mathbf{v}\|^2 = 2\|\mathbf{u}\|^2 + 2\|\mathbf{v}\|^2$$
   *(几何直觉：平行四边形两条对角线长度的平方和，等于四条边长度的平方和！)*
2. **（极化恒等式，Polarization Identities——仅用长度重构内积！）**
   - 当 $\mathbb{F} = \mathbb{R}$ 时：
     $$\langle \mathbf{u}, \mathbf{v} \rangle = \frac{1}{4}\Bigl(\|\mathbf{u} + \mathbf{v}\|^2 - \|\mathbf{u} - \mathbf{v}\|^2\Bigr)$$
   - 当 $\mathbb{F} = \mathbb{C}$ 时（按本教程第二变量线性约定 $\langle \mathbf{u}, \mathbf{v}\rangle = \mathbf{u}^*\mathbf{v}$！）：
     $$\langle \mathbf{u}, \mathbf{v} \rangle = \frac{1}{4}\Bigl(\|\mathbf{u} + \mathbf{v}\|^2 - \|\mathbf{u} - \mathbf{v}\|^2 - i\|\mathbf{u} + i\mathbf{v}\|^2 + i\|\mathbf{u} - i\mathbf{v}\|^2\Bigr)$$

**完整无跳步证明**：
直接展开 $\|\mathbf{u} \pm \mathbf{v}\|^2 = \|\mathbf{u}\|^2 + \|\mathbf{v}\|^2 \pm 2\mathrm{Re}\langle \mathbf{u}, \mathbf{v}\rangle$：
- 两式**相加**，交叉项 $\pm 2\mathrm{Re}\langle \mathbf{u}, \mathbf{v}\rangle$ 精确抵消，立得**平行四边形法则**；
- 两式**相减**，立得 $\|\mathbf{u}+\mathbf{v}\|^2 - \|\mathbf{u}-\mathbf{v}\|^2 = 4\mathrm{Re}\langle \mathbf{u}, \mathbf{v}\rangle$（在实数域 $\mathbb{R}$ 上立刻得实极化恒等式！）；
- 在复数域 $\mathbb{C}$ 上，再把 $\mathbf{v}$ 换为 $i\mathbf{v}$ 代入展开（牢记右槽线性、左槽共轭线性！设 $\langle \mathbf{u}, \mathbf{v}\rangle = a + bi$）：
  $$\|\mathbf{u} \pm i\mathbf{v}\|^2 = \|\mathbf{u}\|^2 + \|\mathbf{v}\|^2 \pm \bigl(\langle \mathbf{u}, i\mathbf{v}\rangle + \langle i\mathbf{v}, \mathbf{u}\rangle\bigr) = \|\mathbf{u}\|^2 + \|\mathbf{v}\|^2 \pm \bigl(i\langle \mathbf{u}, \mathbf{v}\rangle - i\overline{\langle \mathbf{u}, \mathbf{v}\rangle}\bigr) = \|\mathbf{u}\|^2 + \|\mathbf{v}\|^2 \mp 2\,\mathrm{Im}\langle \mathbf{u}, \mathbf{v}\rangle$$
  于是 $\|\mathbf{u} - i\mathbf{v}\|^2 - \|\mathbf{u} + i\mathbf{v}\|^2 = 4\,\mathrm{Im}\langle \mathbf{u}, \mathbf{v}\rangle$！拼成 $\langle \mathbf{u}, \mathbf{v}\rangle = \mathrm{Re}\langle \mathbf{u}, \mathbf{v}\rangle + i\,\mathrm{Im}\langle \mathbf{u}, \mathbf{v}\rangle$ 即证复极化恒等式！$\blacksquare$

> 💡 **为什么说平行四边形法则是“检验范数是否由内积诱导”的试金石？（Jordan-von Neumann 定理）**
> 不仅每个内积诱导的范数都必须满足平行四边形法则，Jordan 与 von Neumann 在 1935 年证明其**逆命题也成立**：一个范数 $\|\cdot\|$ 能由某个内积诱导（且由极化恒等式唯一决定！）**当且仅当**它满足平行四边形法则！
> **立即戳穿两大非内积范数（在 $\mathbb{R}^2$ 取 $\mathbf{u} = (1, 0)^\top,\; \mathbf{v} = (0, 1)^\top$）**：
> - **$L_1$ 范数** $\|\mathbf{x}\|_1 = |x_1|+|x_2|$：左侧 $\| (1,1)^\top\|_1^2 + \|(1,-1)^\top\|_1^2 = 2^2 + 2^2 = 8$，右侧 $2(1^2 + 1^2) = 4 \neq 8$！
> - **$L_\infty$ 范数** $\|\mathbf{x}\|_\infty = \max(|x_1|, |x_2|)$：左侧 $1^2 + 1^2 = 2$，右侧 $2(1^2 + 1^2) = 4 \neq 2$！
> 事实上在全部 $L_p$ 范数（$1 \le p \le \infty$）中，**唯有 $p = 2$ 对应内积空间**！这就是 $L_2$ 空间独具“垂直、投影与角度”的根本原因！

---

### 4.2 标准正交基、Gram-Schmidt 构造与最佳逼近（正交投影定理）

**定义 14.2（正交组、标准正交组与标准正交基）**
在内积空间 $V$ 中，向量组 $\{\mathbf{q}_1, \dots, \mathbf{q}_k\}$ 称为：
- **正交组（Orthogonal Set）**：若对一切 $i \neq j$ 均有 $\langle \mathbf{q}_i, \mathbf{q}_j\rangle = 0$；
- **标准正交组（Orthonormal Set）**：若还满足单位长度，即 $\langle \mathbf{q}_i, \mathbf{q}_j\rangle = \delta_{ij}$（Kronecker 符号）；
- **标准正交基（Orthonormal Basis）**：既是基又是标准正交组！

**引理 14.1（标准正交基的三大梦幻超能力）**
设 $\{\mathbf{q}_1, \dots, \mathbf{q}_k\}$ 是标准正交组，记 $W := \mathrm{span}\{\mathbf{q}_1, \dots, \mathbf{q}_k\}$：
1. **自动线性无关**：若 $\sum_{j=1}^k c_j \mathbf{q}_j = \mathbf{0}$，两边对 $\mathbf{q}_i$ 取内积立得 $0 = \sum_{j=1}^k c_j \delta_{ij} = c_i$，故全系数归零！
2. **坐标免解方程一秒读出 + Parseval 能量守恒**：对任意 $\mathbf{w} = \sum_{j=1}^k c_j \mathbf{q}_j \in W$，两端对 $\mathbf{q}_i$ 取内积立得 **$c_i = \langle \mathbf{q}_i, \mathbf{w}\rangle$**，故：
   $$\mathbf{w} = \sum_{j=1}^{k} \langle \mathbf{q}_j, \mathbf{w}\rangle\,\mathbf{q}_j, \qquad \|\mathbf{w}\|^2 = \sum_{j=1}^{k} \bigl|\langle \mathbf{q}_j, \mathbf{w}\rangle\bigr|^2 \quad \text{（Parseval 等式）}$$
3. **Bessel 不等式**：对母空间中**任意** $\mathbf{v} \in V$，令 $\mathbf{p} := \sum_{j=1}^k \langle \mathbf{q}_j, \mathbf{v}\rangle\,\mathbf{q}_j \in W$，易验残差 $\mathbf{e} := \mathbf{v} - \mathbf{p}$ 与每个 $\mathbf{q}_i$ 正交（$\langle \mathbf{q}_i, \mathbf{e}\rangle = \langle \mathbf{q}_i, \mathbf{v}\rangle - \langle \mathbf{q}_i, \mathbf{v}\rangle = 0$），故 $\mathbf{e} \perp \mathbf{p}$！由勾股定理立得：
   $$\|\mathbf{v}\|^2 = \|\mathbf{p}\|^2 + \|\mathbf{e}\|^2 \ge \|\mathbf{p}\|^2 = \sum_{j=1}^{k} \bigl|\langle \mathbf{q}_j, \mathbf{v}\rangle\bigr|^2$$

---

为了彻底杜绝逻辑循环（先保证每个有限维子空间必有标准正交基，再证正交投影定理！），我们立刻给出大名鼎鼎的 **Gram-Schmidt 正交化定理**。

**定理 14.3（Gram-Schmidt 正交化定理）**
设 $\{\mathbf{a}_1, \mathbf{a}_2, \dots, \mathbf{a}_n\}$ 是内积空间 $V$ 中任意一组线性无关向量。按如下递推公式依次构造：
$$\mathbf{v}_1 := \mathbf{a}_1, \qquad \mathbf{q}_1 := \frac{\mathbf{v}_1}{\|\mathbf{v}_1\|}$$
$$\mathbf{v}_k := \mathbf{a}_k - \sum_{j=1}^{k-1} \langle \mathbf{q}_j, \mathbf{a}_k\rangle\,\mathbf{q}_j, \qquad \mathbf{q}_k := \frac{\mathbf{v}_k}{\|\mathbf{v}_k\|} \qquad (k = 2, \dots, n)$$
则对每一个 $k = 1, \dots, n$：（1）$\mathbf{v}_k \neq \mathbf{0}$（永不除以零！）；（2）$\{\mathbf{q}_1, \dots, \mathbf{q}_k\}$ 构成标准正交组，且与原向量组保持完全相同的前缀张成空间 **$\mathrm{span}\{\mathbf{q}_1, \dots, \mathbf{q}_k\} = \mathrm{span}\{\mathbf{a}_1, \dots, \mathbf{a}_k\}$**！

**完整无跳步证明（对 $k$ 数学归纳）**：
- **归纳基（$k = 1$）**：由线性无关知 $\mathbf{a}_1 \neq \mathbf{0}$，故 $\|\mathbf{v}_1\| > 0$，$\|\mathbf{q}_1\| = 1$，且 $\mathrm{span}\{\mathbf{q}_1\} = \mathrm{span}\{\mathbf{a}_1\}$！
- **归纳步（设对 $k - 1$ 成立，证 $k$）**：
  1. **证 $\mathbf{v}_k \neq \mathbf{0}$**：若 $\mathbf{v}_k = \mathbf{0}$，则 $\mathbf{a}_k = \sum_{j=1}^{k-1} \langle \mathbf{q}_j, \mathbf{a}_k\rangle \mathbf{q}_j \in \mathrm{span}\{\mathbf{q}_1, \dots, \mathbf{q}_{k-1}\} = \mathrm{span}\{\mathbf{a}_1, \dots, \mathbf{a}_{k-1}\}$（由归纳假设），与 $\{\mathbf{a}_1, \dots, \mathbf{a}_k\}$ 线性无关矛盾！故 $\|\mathbf{v}_k\| > 0$，$\mathbf{q}_k$ 良定义且 $\|\mathbf{q}_k\| = 1$。
  2. **证正交性**：对任意 $i \in \{1, \dots, k - 1\}$，用第二变量线性与归纳假设 $\langle \mathbf{q}_i, \mathbf{q}_j\rangle = \delta_{ij}$ 计算：
     $$\langle \mathbf{q}_i, \mathbf{v}_k\rangle = \langle \mathbf{q}_i, \mathbf{a}_k\rangle - \sum_{j=1}^{k-1} \langle \mathbf{q}_j, \mathbf{a}_k\rangle \underbrace{\langle \mathbf{q}_i, \mathbf{q}_j\rangle}_{=\,\delta_{ij}} = \langle \mathbf{q}_i, \mathbf{a}_k\rangle - \langle \mathbf{q}_i, \mathbf{a}_k\rangle = 0$$
     除以正标量 $\|\mathbf{v}_k\|$ 即得 $\langle \mathbf{q}_i, \mathbf{q}_k\rangle = 0$！
  3. **证前缀张成空间相等**：由构造式 $\mathbf{q}_k \in \mathrm{span}\{\mathbf{q}_1, \dots, \mathbf{q}_{k-1}, \mathbf{a}_k\} = \mathrm{span}\{\mathbf{a}_1, \dots, \mathbf{a}_k\}$，反之 $\mathbf{a}_k = \|\mathbf{v}_k\|\mathbf{q}_k + \sum_{j=1}^{k-1}\langle \mathbf{q}_j, \mathbf{a}_k\rangle\mathbf{q}_j \in \mathrm{span}\{\mathbf{q}_1, \dots, \mathbf{q}_k\}$，故两张成空间双向包含、严格相等！$\blacksquare$

*(立即可得：任意有限维内积空间及其任意非零子空间，都必定存在标准正交基！)*

---

**定理 14.4（有限维正交分解与最佳逼近定理 / 正交投影定理）**
设 $W$ 是有限维内积空间 $V$ 的任意子空间，定义其**正交补（Orthogonal Complement）**为：
$$W^\perp := \bigl\{\mathbf{z} \in V : \forall \mathbf{w} \in W,\; \langle \mathbf{w}, \mathbf{z}\rangle = 0\bigr\}$$
则以下四条全部严格成立：
1. **（正交直和分解）** $V = W \oplus W^\perp$，即任意 $\mathbf{v} \in V$ 都存在**唯一**分解 $\mathbf{v} = \mathbf{p} + \mathbf{e}$（其中 $\mathbf{p} \in W,\; \mathbf{e} \in W^\perp$）；
2. **（二次正交补还原）** $(W^\perp)^\perp = W$；
3. **（显式正交投影公式）** 取 $W$ 的任意一组标准正交基 $\{\mathbf{q}_1, \dots, \mathbf{q}_k\}$，上述唯一分量 $\mathbf{p}$（称为 $\mathbf{v}$ 在 $W$ 上的**正交投影，Orthogonal Projection**，记作 $P_W(\mathbf{v})$）精准等于：
   $$P_W(\mathbf{v}) = \sum_{j=1}^{k} \langle \mathbf{q}_j, \mathbf{v}\rangle\,\mathbf{q}_j$$
   *(并且它**与标准正交基的选取完全无关**，只取决于子空间 $W$ 本身！)*
4. **（唯一最佳逼近定理——“垂线段严格最短”！）** 对任意 $\mathbf{v} \in V$ 与任意 $\mathbf{w} \in W$，恒有：
   $$\|\mathbf{v} - \mathbf{w}\|^2 = \bigl\|\mathbf{v} - P_W(\mathbf{v})\bigr\|^2 + \bigl\|P_W(\mathbf{v}) - \mathbf{w}\bigr\|^2 \ge \bigl\|\mathbf{v} - P_W(\mathbf{v})\bigr\|^2$$
   且等号成立 **$\iff \mathbf{w} = P_W(\mathbf{v})$**！

**完整无跳步证明**：
1. **证（1）与（3）**：先验 $W \cap W^\perp = \{\mathbf{0}\}$：若 $\mathbf{z} \in W \cap W^\perp$，则 $\langle \mathbf{z}, \mathbf{z}\rangle = 0 \implies \mathbf{z} = \mathbf{0}$！再证任意 $\mathbf{v} \in V$ 可拆成 $W + W^\perp$：若 $W = \{\mathbf{0}\}$ 则 $W^\perp = V$，显然成立；若 $\dim W = k \ge 1$，由定理 14.3 取 $W$ 的一组标准正交基 $\{\mathbf{q}_1, \dots, \mathbf{q}_k\}$，定义 $\mathbf{p} := \sum_{j=1}^k \langle \mathbf{q}_j, \mathbf{v}\rangle \mathbf{q}_j \in W$ 与 $\mathbf{e} := \mathbf{v} - \mathbf{p}$。前文引理 14.1 已验 $\langle \mathbf{q}_i, \mathbf{e}\rangle = 0$（$i=1,\dots,k$），由第一变量共轭线性知对一切 $\mathbf{w} \in W$ 有 $\langle \mathbf{w}, \mathbf{e}\rangle = 0 \implies \mathbf{e} \in W^\perp$！从而 $V = W + W^\perp$ 且 $W \cap W^\perp = \{\mathbf{0}\} \implies V = W \oplus W^\perp$！由直和分解唯一性，分量 $\mathbf{p}$ 完全唯一，自然与基底选取无关！
2. **证（2）**：显然 $W \subseteq (W^\perp)^\perp$（若 $\mathbf{w} \in W$，则它与每个 $\mathbf{z} \in W^\perp$ 正交）。又由（1）知 $\dim W + \dim W^\perp = \dim V$ 且 $\dim W^\perp + \dim(W^\perp)^\perp = \dim V$，两式相减立得 $\dim(W^\perp)^\perp = \dim W$！由 Ch 10 子空间维数相等推论，必有 $(W^\perp)^\perp = W$！
3. **证（4）**：记 $\mathbf{p} = P_W(\mathbf{v})$。对任意 $\mathbf{w} \in W$，拆分 $\mathbf{v} - \mathbf{w} = (\mathbf{v} - \mathbf{p}) + (\mathbf{p} - \mathbf{w})$。因为 $\mathbf{v} - \mathbf{p} \in W^\perp$ 而 $\mathbf{p} - \mathbf{w} \in W$，两向量严格正交！直接套用勾股定理（定理 14.1（3））立得：
   $$\|\mathbf{v} - \mathbf{w}\|^2 = \|\mathbf{v} - \mathbf{p}\|^2 + \|\mathbf{p} - \mathbf{w}\|^2 \ge \|\mathbf{v} - \mathbf{p}\|^2$$
   等号成立 $\iff \|\mathbf{p} - \mathbf{w}\|^2 = 0 \iff \mathbf{w} = \mathbf{p}$！$\blacksquare$

---

### 4.3 正交投影矩阵（$\mathbf{P}^2=\mathbf{P}, \mathbf{P}^*=\mathbf{P}$）与线性最小二乘

现在把抽象算子 $P_W$ 落地到标准欧氏/酉空间 $\mathbb{F}^m$ 上，看看它在矩阵世界里长什么样！

**定理 14.5（正交投影矩阵的充要代数刻画与显式公式）**
1. **（充要代数刻画）** 方阵 $\mathbf{P} \in \mathbb{F}^{m \times m}$ 是某个子空间 $W \subseteq \mathbb{F}^m$ 上的**正交投影矩阵**（即 $\forall \mathbf{v} \in \mathbb{F}^m,\; \mathbf{Pv} = P_W(\mathbf{v})$）**当且仅当**它同时满足两条代数方程：
   $$\mathbf{P}^2 = \mathbf{P} \quad \text{（幂等，Idempotent）} \qquad \text{且} \qquad \mathbf{P}^* = \mathbf{P} \quad \text{（自伴 / 实对称）}$$
   *(且此时投影目标子空间正是 $W = \mathrm{im}(\mathbf{P})$，同时 $\mathbf{I}_m - \mathbf{P}$ 正是到正交补 $W^\perp = \ker(\mathbf{P})$ 的正交投影矩阵！)*
2. **（两大显式计算公式）**：
   - 若 $\mathbf{Q} \in \mathbb{F}^{m \times r}$ 的列构成 $W$ 的标准正交基（$\mathbf{Q}^*\mathbf{Q} = \mathbf{I}_r$），则：
     $$\mathbf{P} = \mathbf{Q}\mathbf{Q}^*$$
     *(特例：向非零单向量 $\mathbf{a} \in \mathbb{F}^m$ 张成直线的正交投影矩阵为 $\mathbf{P}_{\mathbf{a}} = \frac{\mathbf{a}\mathbf{a}^*}{\mathbf{a}^*\mathbf{a}}$！)*
   - 若 $\mathbf{A} \in \mathbb{F}^{m \times n}$ 的列构成 $W$ 的一般基（即 $\mathbf{A}$ **列满秩**），则 $\mathbf{A}^*\mathbf{A} \in \mathbb{F}^{n \times n}$ 必可逆，且：
     $$\mathbf{P} = \mathbf{A}(\mathbf{A}^*\mathbf{A})^{-1}\mathbf{A}^*$$

**完整无跳步证明**：
1. **证（1）正向（$\implies$）**：设 $\mathbf{P}$ 是到 $W$ 的正交投影矩阵。
   - **证幂等**：对任意 $\mathbf{v}$，$\mathbf{Pv} \in W$，而对 $W$ 内向量再投影一次等于自身，故 $\mathbf{P}(\mathbf{Pv}) = \mathbf{Pv} \implies \mathbf{P}^2 = \mathbf{P}$！
   - **证自伴**：对任意 $\mathbf{u}, \mathbf{v} \in \mathbb{F}^m$，因 $\mathbf{Pu} \in W$ 且 $(\mathbf{I}_m - \mathbf{P})\mathbf{v} \in W^\perp$，内积为零：
     $$0 = \langle \mathbf{Pu},\; (\mathbf{I}_m - \mathbf{P})\mathbf{v}\rangle = (\mathbf{Pu})^*(\mathbf{I}_m - \mathbf{P})\mathbf{v} = \mathbf{u}^*\mathbf{P}^*(\mathbf{I}_m - \mathbf{P})\mathbf{v} = \mathbf{u}^*(\mathbf{P}^* - \mathbf{P}^*\mathbf{P})\mathbf{v}$$
     因对一切 $\mathbf{u}, \mathbf{v}$ 恒成立，矩阵必为零：$\mathbf{P}^* = \mathbf{P}^*\mathbf{P}$！两边再同取共轭转置（注意 $(\mathbf{P}^*\mathbf{P})^* = \mathbf{P}^*\mathbf{P}$！），立得 $\mathbf{P} = (\mathbf{P}^*)^* = \mathbf{P}^*\mathbf{P} = \mathbf{P}^*$！
2. **证（1）反向（$\Longleftarrow$）**：设 $\mathbf{P}^2 = \mathbf{P}$ 且 $\mathbf{P}^* = \mathbf{P}$，令 $W := \mathrm{im}(\mathbf{P})$。
   - 对任意 $\mathbf{v} \in \mathbb{F}^m$，写成 $\mathbf{v} = \mathbf{Pv} + (\mathbf{I}_m - \mathbf{P})\mathbf{v}$。显然 $\mathbf{Pv} \in W$！
   - 检验残差 $(\mathbf{I}_m - \mathbf{P})\mathbf{v}$ 是否落在 $W^\perp$ 中：任取 $\mathbf{w} = \mathbf{Pu} \in W$，算内积：
     $$\langle \mathbf{Pu},\; (\mathbf{I}_m - \mathbf{P})\mathbf{v}\rangle = \mathbf{u}^*\mathbf{P}^*(\mathbf{I}_m - \mathbf{P})\mathbf{v} \stackrel{\mathbf{P}^*=\mathbf{P}}{=} \mathbf{u}^*(\mathbf{P} - \mathbf{P}^2)\mathbf{v} \stackrel{\mathbf{P}^2=\mathbf{P}}{=} \mathbf{u}^*\mathbf{O}\mathbf{v} = 0$$
     故 $(\mathbf{I}_m - \mathbf{P})\mathbf{v} \in W^\perp$！由正交分解唯一性（定理 14.4（1）），必有 $\mathbf{Pv} = P_W(\mathbf{v})$！
3. **证（2）显式公式**：
   - 设 $\mathbf{Q} = [\mathbf{q}_1, \dots, \mathbf{q}_r]$ 列标准正交，直接由定理 14.4（3）改写为矩阵乘积：
     $$P_W(\mathbf{v}) = \sum_{j=1}^r (\mathbf{q}_j^*\mathbf{v})\mathbf{q}_j = \sum_{j=1}^r (\mathbf{q}_j\mathbf{q}_j^*)\mathbf{v} = (\mathbf{Q}\mathbf{Q}^*)\mathbf{v}$$
   - 若 $\mathbf{A} \in \mathbb{F}^{m \times n}$ 列满秩，由 Ch 12 定理 12.4（5）（实/复 Gram 保秩律），$\mathrm{rank}(\mathbf{A}^*\mathbf{A}) = \mathrm{rank}(\mathbf{A}) = n$，故 $\mathbf{A}^*\mathbf{A}$ 可逆！直接检验 $\mathbf{P} := \mathbf{A}(\mathbf{A}^*\mathbf{A})^{-1}\mathbf{A}^*$：
     - $\mathbf{P}^2 = \mathbf{A}(\mathbf{A}^*\mathbf{A})^{-1}(\mathbf{A}^*\mathbf{A})(\mathbf{A}^*\mathbf{A})^{-1}\mathbf{A}^* = \mathbf{P}$；
     - $\mathbf{P}^* = \mathbf{A}\bigl((\mathbf{A}^*\mathbf{A})^{-1}\bigr)^*\mathbf{A}^* = \mathbf{A}(\mathbf{A}^*\mathbf{A})^{-1}\mathbf{A}^* = \mathbf{P}$；
     - $\mathrm{im}(\mathbf{P}) \subseteq \mathcal{C}(\mathbf{A})$，又对任意 $\mathbf{Ax} \in \mathcal{C}(\mathbf{A})$ 有 $\mathbf{P}(\mathbf{Ax}) = \mathbf{A}(\mathbf{A}^*\mathbf{A})^{-1}(\mathbf{A}^*\mathbf{A})\mathbf{x} = \mathbf{Ax}$，故 $\mathrm{im}(\mathbf{P}) = \mathcal{C}(\mathbf{A})$！由（1）证毕！$\blacksquare$

> ⚠️ **必防高频陷阱：只有 $\mathbf{P}^2 = \mathbf{P}$ 而不对称的矩阵叫“斜投影”！**
> 取非对称矩阵 $\mathbf{P} = \begin{bmatrix}1 & 1 \\ 0 & 0\end{bmatrix}$。直接相乘知 $\mathbf{P}^2 = \mathbf{P}$，它确实把整个 $\mathbb{R}^2$ 拍到 $x$ 轴上，且落在 $x$ 轴上的点再拍一次不动；但它把 $\mathbf{v} = (0, 1)^\top$ 映到了 $(1, 0)^\top$，残差 $\mathbf{v} - \mathbf{Pv} = (-1, 1)^\top$ 根本不垂直于 $x$ 轴（距离 $\sqrt{2} > 1$）！所以**只谈幂等绝不保证最短距离，必须加自伴 $\mathbf{P}^* = \mathbf{P}$ 才是正交投影**！

---

**定理 14.6（线性最小二乘问题与正规方程——几何 + 纯代数双证明！）**
给定任意矩阵 $\mathbf{A} \in \mathbb{F}^{m \times n}$ 与右端向量 $\mathbf{b} \in \mathbb{F}^m$，考虑**线性最小二乘问题（Linear Least Squares Problem）**：
$$\min_{\mathbf{x} \in \mathbb{F}^n} \|\mathbf{Ax} - \mathbf{b}\|_2^2$$
1. **（充要刻画：正规方程，Normal Equations）** $\hat{\mathbf{x}} \in \mathbb{F}^n$ 是最小二乘解 **$\iff$** 残差 $\mathbf{e} = \mathbf{b} - \mathbf{A}\hat{\mathbf{x}} \perp \mathcal{C}(\mathbf{A})$ **$\iff$** $\hat{\mathbf{x}}$ 满足**正规方程**：
   $$\mathbf{A}^*\mathbf{A}\hat{\mathbf{x}} = \mathbf{A}^*\mathbf{b}$$
2. **（普遍相容性与唯一解条件）**：
   - 无论 $\mathbf{A}$ 是否满秩，正规方程**永远有解**（且全部最小二乘解给出的预测投影 $\hat{\mathbf{b}} = \mathbf{A}\hat{\mathbf{x}} = P_{\mathcal{C}(\mathbf{A})}(\mathbf{b})$ **唯一不变**！）；
   - 最小二乘解 $\hat{\mathbf{x}}$ **唯一** $\iff \mathbf{A}$ **列满秩**（$\ker(\mathbf{A}) = \{\mathbf{0}\}$），此时闭式解为：
     $$\hat{\mathbf{x}} = (\mathbf{A}^*\mathbf{A})^{-1}\mathbf{A}^*\mathbf{b}$$
3. **（QR 极速稳健解法）** 若列满秩矩阵已做瘦 QR 分解 $\mathbf{A} = \hat{\mathbf{Q}}\hat{\mathbf{R}}$（$\hat{\mathbf{Q}}^*\hat{\mathbf{Q}} = \mathbf{I}_n$，$\hat{\mathbf{R}}$ 上三角可逆），正规方程直接约简为上三角回代系统：
   $$\hat{\mathbf{R}}\hat{\mathbf{x}} = \hat{\mathbf{Q}}^*\mathbf{b}$$

**完整无跳步证明**：
- **证法 1（几何投影直击本质！）**：令 $W := \mathcal{C}(\mathbf{A})$。最小化 $\|\mathbf{Ax} - \mathbf{b}\|_2^2$ 等价于在 $W$ 中找离 $\mathbf{b}$ 最近的向量 $\mathbf{w} = \mathbf{Ax}$。由定理 14.4（4）（最佳逼近定理），当且仅当 $\mathbf{A}\hat{\mathbf{x}} = P_W(\mathbf{b}) \iff \mathbf{b} - \mathbf{A}\hat{\mathbf{x}} \in \mathcal{C}(\mathbf{A})^\perp = \mathcal{N}(\mathbf{A}^*)$（Ch 12 四大基本子空间定理！）$\iff \mathbf{A}^*(\mathbf{b} - \mathbf{A}\hat{\mathbf{x}}) = \mathbf{0} \iff \mathbf{A}^*\mathbf{A}\hat{\mathbf{x}} = \mathbf{A}^*\mathbf{b}$！
- **证法 2（纯代数零微积分二次配方法！）**：若 $\mathbf{A}^*\mathbf{A}\hat{\mathbf{x}} = \mathbf{A}^*\mathbf{b}$，对任意 $\mathbf{x} \in \mathbb{F}^n$ 记扰动 $\mathbf{d} := \mathbf{x} - \hat{\mathbf{x}}$，则 $\mathbf{Ax} - \mathbf{b} = (\mathbf{A}\hat{\mathbf{x}} - \mathbf{b}) + \mathbf{Ad}$。直接展开模平方：
  $$\|\mathbf{Ax} - \mathbf{b}\|^2 = \|\mathbf{A}\hat{\mathbf{x}} - \mathbf{b}\|^2 + \|\mathbf{Ad}\|^2 + 2\mathrm{Re}\bigl\langle \mathbf{Ad},\; \mathbf{A}\hat{\mathbf{x}} - \mathbf{b}\bigr\rangle$$
  计算交叉项：$\langle \mathbf{Ad},\; \mathbf{A}\hat{\mathbf{x}} - \mathbf{b}\rangle = \mathbf{d}^* \mathbf{A}^*(\mathbf{A}\hat{\mathbf{x}} - \mathbf{b}) = \mathbf{d}^*(\mathbf{A}^*\mathbf{A}\hat{\mathbf{x}} - \mathbf{A}^*\mathbf{b}) = 0$！故：
  $$\|\mathbf{Ax} - \mathbf{b}\|^2 = \|\mathbf{A}\hat{\mathbf{x}} - \mathbf{b}\|^2 + \|\mathbf{Ad}\|^2 \ge \|\mathbf{A}\hat{\mathbf{x}} - \mathbf{b}\|^2$$
  这不仅零微积分证完全局最优性，还顺手看出全部最小二乘解构成仿射集 $\hat{\mathbf{x}} + \ker(\mathbf{A})$（等号 $\iff \mathbf{Ad} = \mathbf{0}$）！
- **证（2）相容性**：因 $P_{\mathcal{C}(\mathbf{A})}(\mathbf{b}) \in \mathcal{C}(\mathbf{A})$，必存在 $\hat{\mathbf{x}}$ 使 $\mathbf{A}\hat{\mathbf{x}} = P_{\mathcal{C}(\mathbf{A})}(\mathbf{b})$，故正规方程恒有解！当 $\mathbf{A}$ 列满秩时 $\ker(\mathbf{A}) = \{\mathbf{0}\}$ 且 $\mathbf{A}^*\mathbf{A}$ 可逆，解唯一！
- **证（3）QR 约简**：把 $\mathbf{A} = \hat{\mathbf{Q}}\hat{\mathbf{R}}$ 代入正规方程：
  $$\hat{\mathbf{R}}^* \underbrace{(\hat{\mathbf{Q}}^*\hat{\mathbf{Q}})}_{=\,\mathbf{I}_n} \hat{\mathbf{R}}\hat{\mathbf{x}} = \hat{\mathbf{R}}^*\hat{\mathbf{Q}}^*\mathbf{b}$$
  因 $\hat{\mathbf{R}}$ 可逆故 $\hat{\mathbf{R}}^*$ 也可逆，左乘 $(\hat{\mathbf{R}}^*)^{-1}$ 立得 **$\hat{\mathbf{R}}\hat{\mathbf{x}} = \hat{\mathbf{Q}}^*\mathbf{b}$**！$\blacksquare$

> 💡 **为什么数值科学计算宁愿用 QR 解最小二乘，也尽量避免显式构造 $\mathbf{A}^\top\mathbf{A}$？**
> 显式乘出 $\mathbf{A}^\top\mathbf{A}$ 会把矩阵的病态程度（条件数，Ch 17 严证）直接**平方放大**：$\kappa(\mathbf{A}^\top\mathbf{A}) = \kappa(\mathbf{A})^2$！例如在著名 **Läuchli 矩阵** $\mathbf{A} = \begin{bmatrix}1 & 1 \\ \varepsilon & 0 \\ 0 & \varepsilon\end{bmatrix}$（取 $\varepsilon = 10^{-9}$）中，$\mathbf{A}$ 本身完全列满秩，但在双精度浮点下 $\mathbf{A}^\top\mathbf{A} = \begin{bmatrix}1+\varepsilon^2 & 1 \\ 1 & 1+\varepsilon^2\end{bmatrix}$ 因 $1 + 10^{-18}$ 舍入直接变成 $1$，**整个 $\mathbf{A}^\top\mathbf{A}$ 瞬间塌缩成全 1 奇异矩阵彻底算不出解**！而直接做 Householder QR 分解，根本不平方元素，精度毫发无损！

---

### 4.4 正交矩阵、酉矩阵与刚体旋转

**定义 14.3（正交矩阵 $O(n)$ 与酉矩阵 $U(n)$）**
- 实方阵 $\mathbf{Q} \in \mathbb{R}^{n \times n}$ 若满足 **$\mathbf{Q}^\top\mathbf{Q} = \mathbf{I}_n$**，称为**正交矩阵（Orthogonal Matrix）**，全体 $n$ 阶正交矩阵构成**正交群 $O(n)$**；
- 复方阵 $\mathbf{U} \in \mathbb{C}^{n \times n}$ 若满足 **$\mathbf{U}^*\mathbf{U} = \mathbf{I}_n$**，称为**酉矩阵（Unitary Matrix）**，全体 $n$ 阶酉矩阵构成**酉群 $U(n)$**。

*(为统一叙述，下述定理用 $\mathbb{F}$ 与共轭转置 $*$ 涵盖实正交与复酉两种情形！)*

**定理 14.7（正交/酉矩阵的五大等价刻画与行列式性质）**
对方阵 $\mathbf{Q} \in \mathbb{F}^{n \times n}$，以下五条命题两两严格等价：
1. $\mathbf{Q}^*\mathbf{Q} = \mathbf{I}_n$（各列构成 $\mathbb{F}^n$ 的标准正交基）；
2. $\mathbf{Q}$ 可逆，且 **$\mathbf{Q}^{-1} = \mathbf{Q}^*$**（求逆只需免费转置/共轭转置！）；
3. $\mathbf{Q}\mathbf{Q}^* = \mathbf{I}_n$（各行也自动构成标准正交基！）；
4. **（保内积）** 对一切 $\mathbf{x}, \mathbf{y} \in \mathbb{F}^n$，$\langle \mathbf{Qx}, \mathbf{Qy}\rangle = \langle \mathbf{x}, \mathbf{y}\rangle$；
5. **（保长度 / 等距同构，Isometry）** 对一切 $\mathbf{x} \in \mathbb{F}^n$，$\|\mathbf{Qx}\|_2 = \|\mathbf{x}\|_2$！

并且若上述成立：在实数下必有 **$\det(\mathbf{Q}) = \pm 1$**（复数下 $|\det(\mathbf{Q})| = 1$）；全体保持定向（$\det(\mathbf{Q}) = +1$）的实正交矩阵构成**特殊正交群 / 旋转群 $SO(n) := \{\mathbf{Q} \in O(n) : \det(\mathbf{Q}) = +1\}$**！

**完整无跳步证明**：
- **（1）$\iff$（2）$\iff$（3）**：对有限维方阵，单侧逆自动等于双侧逆（Ch 11 同维单满等价），故 $\mathbf{Q}^*\mathbf{Q} = \mathbf{I}_n \iff \mathbf{Q}^{-1} = \mathbf{Q}^* \iff \mathbf{Q}\mathbf{Q}^* = \mathbf{I}_n$！
- **（1）$\implies$（4）$\implies$（5）**：$\langle \mathbf{Qx}, \mathbf{Qy}\rangle = (\mathbf{Qx})^*(\mathbf{Qy}) = \mathbf{x}^*(\mathbf{Q}^*\mathbf{Q})\mathbf{y} = \mathbf{x}^*\mathbf{y} = \langle \mathbf{x}, \mathbf{y}\rangle$；令 $\mathbf{y} = \mathbf{x}$ 开方即得 $\|\mathbf{Qx}\| = \|\mathbf{x}\|$！
- **（5）$\implies$（4）$\implies$（1）（极化恒等式神来之笔！）**：若对一切向量保长度 $\|\mathbf{Qz}\| = \|\mathbf{z}\|$，把 $\mathbf{Qx}, \mathbf{Qy}$ 代入定理 14.2 的实/复**极化恒等式**（例如实数下 $\langle \mathbf{Qx}, \mathbf{Qy}\rangle = \frac{1}{4}(\|\mathbf{Q}(\mathbf{x}+\mathbf{y})\|^2 - \|\mathbf{Q}(\mathbf{x}-\mathbf{y})\|^2) = \frac{1}{4}(\|\mathbf{x}+\mathbf{y}\|^2 - \|\mathbf{x}-\mathbf{y}\|^2) = \langle \mathbf{x}, \mathbf{y}\rangle$，复数下四项同理全等！），立得保内积（4）！再把标准基 $\mathbf{e}_i, \mathbf{e}_j$ 代入（4）得 $(\mathbf{Q}^*\mathbf{Q})_{ij} = \langle \mathbf{Q}\mathbf{e}_i, \mathbf{Q}\mathbf{e}_j\rangle = \langle \mathbf{e}_i, \mathbf{e}_j\rangle = \delta_{ij}$，即 $\mathbf{Q}^*\mathbf{Q} = \mathbf{I}_n$！
- **行列式**：由 Ch 13 乘积法则与共轭转置行列式，$1 = \det(\mathbf{I}_n) = \det(\mathbf{Q}^*\mathbf{Q}) = \overline{\det(\mathbf{Q})}\det(\mathbf{Q}) = |\det(\mathbf{Q})|^2 \implies |\det(\mathbf{Q})| = 1$（实数下即为 $\pm 1$）！$\blacksquare$

#### 2D 正交群 $O(2)$ 的完整解剖：旋转 vs 反射
任何 $2 \times 2$ 实正交矩阵第一列都是单位圆上一点 $(\cos\theta, \sin\theta)^\top$，第二列必须垂直且为单位长，故只有两种可能——恰好把 $O(2)$ 一分为二：
$$\mathbf{R}(\theta) = \begin{bmatrix} \cos\theta & -\sin\theta \\ \sin\theta & \cos\theta \end{bmatrix} \;\; (\det = +1,\; \text{逆时针旋转 }\theta), \qquad \mathbf{F}(\theta) = \begin{bmatrix} \cos\theta & \sin\theta \\ \sin\theta & -\cos\theta \end{bmatrix} \;\; (\det = -1,\; \text{沿倾角 }\tfrac{\theta}{2}\text{ 直线镜面反射!})$$
*(顺带一提：在 $\mathbb{R}^3$ 中，$SO(3)$ 的每个旋转都绕某根固定单位轴 $\mathbf{k}$ 转过 $\theta$ 角，将在第 56 章李群 $SO(n)$ 中借矩阵指数 $e^{\theta[\mathbf{k}]_\times}$ 导出著名的 Rodrigues 旋转公式！)*

> ⚠️ **必防易错陷阱：高瘦半正交矩阵 $\hat{\mathbf{Q}} \in \mathbb{R}^{m \times n}$（$m > n$）绝不是正交矩阵！**
> 当 $\hat{\mathbf{Q}}$ 是长方形列标准正交阵（$m > n$）时，虽然 $\hat{\mathbf{Q}}^\top \hat{\mathbf{Q}} = \mathbf{I}_n$，但它**不可逆**，且反过来乘 **$\hat{\mathbf{Q}}\hat{\mathbf{Q}}^\top \neq \mathbf{I}_m$**——因为 $\mathrm{rank}(\hat{\mathbf{Q}}\hat{\mathbf{Q}}^\top) = n < m$，它其实是到 $n$ 维列空间的 $m \times m$ 正交投影矩阵！

---

### 4.5 QR 分解的唯一性与三大工业算法（CGS/MGS、Householder、Givens）

#### 1. 瘦型与完整型 QR 分解及唯一性定理

**定理 14.8（QR 分解存在与唯一性定理）**
设矩阵 $\mathbf{A} \in \mathbb{F}^{m \times n}$（$m \ge n$）**列满秩**（$\mathrm{rank}(\mathbf{A}) = n$）。则：
1. **（瘦型 / 约简 QR 分解，Reduced / Thin QR）** 存在**唯一**一对矩阵 $(\hat{\mathbf{Q}}, \hat{\mathbf{R}})$，使得：
   $$\mathbf{A} = \hat{\mathbf{Q}}\hat{\mathbf{R}}$$
   其中 $\hat{\mathbf{Q}} \in \mathbb{F}^{m \times n}$ 列标准正交（$\hat{\mathbf{Q}}^*\hat{\mathbf{Q}} = \mathbf{I}_n$），$\hat{\mathbf{R}} \in \mathbb{F}^{n \times n}$ 是**主对角线元素全部严格为正（$r_{kk} > 0$）**的上三角矩阵！
2. **（完整 QR 分解，Full QR）** 将 $\hat{\mathbf{Q}}$ 的 $n$ 列扩充为 $\mathbb{F}^m$ 的完整标准正交基 $\mathbf{Q} = [\hat{\mathbf{Q}}, \mathbf{Q}_\perp] \in \mathbb{F}^{m \times m}$（其中 $\mathbf{Q}_\perp$ 恰好张成左零空间 $\mathcal{C}(\mathbf{A})^\perp = \mathcal{N}(\mathbf{A}^*)$！），并在 $\hat{\mathbf{R}}$ 下方补 $(m-n)\times n$ 零块即得：
   $$\mathbf{A} = \mathbf{Q}\mathbf{R} = \bigl[\hat{\mathbf{Q}},\; \mathbf{Q}_\perp\bigr]\begin{bmatrix} \hat{\mathbf{R}} \\ \mathbf{O} \end{bmatrix}$$

**完整无跳步证明**：
- **存在性**：对 $\mathbf{A}$ 的 $n$ 个线性无关列施用 Gram-Schmidt（定理 14.3），移项得第 $k$ 列：
  $$\mathbf{a}_k = \sum_{j=1}^{k-1} \underbrace{\langle \mathbf{q}_j, \mathbf{a}_k\rangle}_{=:\,r_{jk}} \mathbf{q}_j + \underbrace{\|\mathbf{v}_k\|}_{=:\,r_{kk} > 0}\mathbf{q}_k$$
  按 Ch 11 矩阵乘法列视角组装，恰好就是 $\mathbf{A} = \hat{\mathbf{Q}}\hat{\mathbf{R}}$ 且 $r_{kk} > 0$！
- **唯一性（3 行“上三角酉阵必为单位阵”神证！）**：
  假设存在两组对角全正的瘦 QR 分解 $\mathbf{A} = \hat{\mathbf{Q}}_1\hat{\mathbf{R}}_1 = \hat{\mathbf{Q}}_2\hat{\mathbf{R}}_2$。因对角元全正，$\hat{\mathbf{R}}_1, \hat{\mathbf{R}}_2$ 皆可逆；定义上三角矩阵 $\mathbf{D} := \hat{\mathbf{R}}_1\hat{\mathbf{R}}_2^{-1}$（两个上三角阵之积与逆仍为上三角阵，且其对角元 $d_{kk} = (\hat{\mathbf{R}}_1)_{kk} / (\hat{\mathbf{R}}_2)_{kk} > 0$！）。
  计算 $\mathbf{D}^*\mathbf{D}$：由 $\hat{\mathbf{Q}}_1\hat{\mathbf{R}}_1 = \hat{\mathbf{Q}}_2\hat{\mathbf{R}}_2$ 得 $\hat{\mathbf{Q}}_2 = \hat{\mathbf{Q}}_1\mathbf{D}$，两边左乘各自共轭转置：
  $$\mathbf{I}_n = \hat{\mathbf{Q}}_2^*\hat{\mathbf{Q}}_2 = \mathbf{D}^*(\hat{\mathbf{Q}}_1^*\hat{\mathbf{Q}}_1)\mathbf{D} = \mathbf{D}^*\mathbf{D}$$
  故 **$\mathbf{D}$ 是对角元全正的上三角酉矩阵**！逐列检验 $\mathbf{D}$：
  - 第 1 列只有 $d_{11}$ 非零且长为 $1 \implies |d_{11}|^2 = 1 \xrightarrow{d_{11}>0} d_{11} = 1$；
  - 由第 1 行与第 1 列模长皆为 $1$（或归纳第 $k$ 列前 $k-1$ 行与前 $k-1$ 列正交：$\mathbf{e}_j^*\mathbf{d}_k = d_{jk} = 0$，剩余 $|d_{kk}|^2 = 1 \implies d_{kk} = 1$！），立得 **$\mathbf{D} = \mathbf{I}_n$**！
  于是 $\hat{\mathbf{R}}_1 = \hat{\mathbf{R}}_2$，进而 $\hat{\mathbf{Q}}_1 = \mathbf{A}\hat{\mathbf{R}}_1^{-1} = \mathbf{A}\hat{\mathbf{R}}_2^{-1} = \hat{\mathbf{Q}}_2$！$\blacksquare$

*(注：若不强制要求 $r_{kk} > 0$，例如后文 Householder 反射常产生负对角元 $r_{kk} < 0$，只需把对应行和对应列同乘 $-1$ 即可一键转为唯一正对角标准形式！)*

---

#### 2. 经典 CGS vs 改进 MGS（数值稳定第一关）
在精确算术中，以下两种写法给出完全相同的 $\mathbf{q}_k$，但在计算机浮点里天差地别：
- **经典 CGS（Classic Gram-Schmidt）**：先拿**原始列 $\mathbf{a}_k$** 一口气算出所有 $r_{jk} = \mathbf{q}_j^*\mathbf{a}_k$（$j=1,\dots,k-1$），再统一相减 $\mathbf{v}_k = \mathbf{a}_k - \sum_{j=1}^{k-1} r_{jk}\mathbf{q}_j$。当 $\mathbf{a}_k$ 几乎落在前面列张成的子空间内时，总相减发生严重抵消，舍入残差沿着已有方向回渗，正交性损失以 **$O(\epsilon_{\text{mach}}\kappa(\mathbf{A})^2)$** 恶化！
- **改进 MGS（Modified Gram-Schmidt）**：改用**实时串行剥离**——初值 $\mathbf{v} \leftarrow \mathbf{a}_k$，对 $j = 1, \dots, k-1$ 依次执行：
  $$r_{jk} \leftarrow \mathbf{q}_j^*\mathbf{v}, \qquad \mathbf{v} \leftarrow \mathbf{v} - r_{jk}\mathbf{q}_j$$
  虽然在精确数学中 $\mathbf{q}_j^*(\mathbf{a}_k - \sum_{i<j} r_{ik}\mathbf{q}_i) = \mathbf{q}_j^*\mathbf{a}_k$ 毫无区别，但实时用更新后的 $\mathbf{v}$ 投影，能顺手把前几步残留的舍入泄漏再次清扫掉，将正交损失降至 **$O(\epsilon_{\text{mach}}\kappa(\mathbf{A}))$**！但要想彻底斩断对条件数 $\kappa(\mathbf{A})$ 的依赖，必须请出正交变换大师——**Householder 反射器**与 **Givens 旋转**！

---

#### 3. 工业终极黄金标准：Householder 镜面反射器（Householder Reflector）

**定理 14.9（Householder 反射器性质与单步消列定理）**
对任意非零向量 $\mathbf{v} \in \mathbb{F}^m$，定义 **Householder 反射矩阵**：
$$\mathbf{H} := \mathbf{I}_m - 2\,\frac{\mathbf{v}\mathbf{v}^*}{\mathbf{v}^*\mathbf{v}} \in \mathbb{F}^{m \times m}$$
1. **（四大代数与几何性质）**
   - $\mathbf{H}^* = \mathbf{H}$（Hermitian / 实对称）；
   - $\mathbf{H}^*\mathbf{H} = \mathbf{H}^2 = \mathbf{I}_m$（酉/正交且自身互逆，照两次镜子还原！）；
   - $\mathbf{H}\mathbf{v} = -\mathbf{v}$，且对一切 $\mathbf{w} \in \mathbf{v}^\perp$ 有 $\mathbf{H}\mathbf{w} = \mathbf{w}$（精确关于超平面 $\mathbf{v}^\perp$ 镜面反射！）；
   - $\det(\mathbf{H}) = -1$（改变定向的镜面反射！）。
2. **（一记镜面清空整列下方！）** 对任意非零实向量 $\mathbf{x} = (x_1, \dots, x_m)^\top \in \mathbb{R}^m$，取**防抵消法向量**：
   $$\mathbf{v} := \mathbf{x} + \sigma\,\|\mathbf{x}\|_2\,\mathbf{e}_1, \qquad \text{其中 }\sigma := \begin{cases} +1, & x_1 \ge 0 \\ -1, & x_1 < 0 \end{cases}$$
   则对应的反射矩阵 $\mathbf{H}$ 精准把 $\mathbf{x}$ 反射到第一坐标轴，**一步将第 $2$ 至第 $m$ 个分量全部打成 $0$**：
   $$\mathbf{H}\mathbf{x} = -\sigma\,\|\mathbf{x}\|_2\,\mathbf{e}_1 = \bigl(-\sigma\|\mathbf{x}\|_2,\; 0,\; \dots,\; 0\bigr)^\top$$

**完整无跳步证明**：
1. 检验（1）：
   - $\mathbf{H}^* = \mathbf{I}_m - 2\frac{(\mathbf{v}\mathbf{v}^*)^*}{\mathbf{v}^*\mathbf{v}} = \mathbf{H}$；
   - $\mathbf{H}^2 = \mathbf{I}_m - 4\frac{\mathbf{v}\mathbf{v}^*}{\mathbf{v}^*\mathbf{v}} + 4\frac{\mathbf{v}(\mathbf{v}^*\mathbf{v})\mathbf{v}^*}{(\mathbf{v}^*\mathbf{v})^2} = \mathbf{I}_m$；
   - $\mathbf{Hv} = \mathbf{v} - 2\frac{\mathbf{v}(\mathbf{v}^*\mathbf{v})}{\mathbf{v}^*\mathbf{v}} = -\mathbf{v}$；若 $\mathbf{v}^*\mathbf{w} = 0$ 则 $\mathbf{Hw} = \mathbf{w} - 0 = \mathbf{w}$；
   - 用 Ch 13 秩-1 矩阵行列式引理（定理 13.9（2））1 行秒证行列式：
     $$\det(\mathbf{H}) = \det\left(\mathbf{I}_m + \mathbf{v}\left(-\frac{2\mathbf{v}^*}{\mathbf{v}^*\mathbf{v}}\right)\right) = 1 - \frac{2\mathbf{v}^*\mathbf{v}}{\mathbf{v}^*\mathbf{v}} = -1$$
2. 检验（2）：记 $\alpha := \sigma\|\mathbf{x}\|_2$（注意 $\alpha^2 = \|\mathbf{x}\|_2^2$ 且 $\mathbf{v} = \mathbf{x} + \alpha\mathbf{e}_1$）。
   先算内积 $\mathbf{v}^\top\mathbf{v}$ 与 $\mathbf{v}^\top\mathbf{x}$：
   $$\mathbf{v}^\top\mathbf{v} = \|\mathbf{x}\|_2^2 + 2\alpha x_1 + \alpha^2 = 2\bigl(\|\mathbf{x}\|_2^2 + \alpha x_1\bigr), \qquad \mathbf{v}^\top\mathbf{x} = \|\mathbf{x}\|_2^2 + \alpha x_1 = \frac{1}{2}\mathbf{v}^\top\mathbf{v}$$
   *(因为 $\sigma$ 与 $x_1$ 同号，故 $\alpha x_1 = |x_1|\|\mathbf{x}\|_2 \ge 0$，保证 $\mathbf{v}^\top\mathbf{v} \ge 2\|\mathbf{x}\|_2^2 > 0$，绝不可能因相减归零或丢失有效数字！)*
   代入 $\mathbf{Hx}$ 立得：
   $$\mathbf{Hx} = \mathbf{x} - 2\,\frac{\mathbf{v}^\top\mathbf{x}}{\mathbf{v}^\top\mathbf{v}}\,\mathbf{v} = \mathbf{x} - 2\cdot\frac{1}{2}\mathbf{v} = \mathbf{x} - (\mathbf{x} + \alpha\mathbf{e}_1) = -\alpha\mathbf{e}_1 = -\sigma\|\mathbf{x}\|_2\mathbf{e}_1 \qquad \blacksquare$$

**完整 Householder QR 分解流程（$O(2mn^2 - \frac{2}{3}n^3)$ 隐式外积运算！）**：
- 第 $k$ 步（$k = 1, \dots, n$），对当前矩阵右下 $(m - k + 1) \times 1$ 列向量构造小反射阵 $\tilde{\mathbf{H}}_k$，嵌入左上单位阵形成块对角正交阵 $\mathbf{H}_k = \mathrm{diag}(\mathbf{I}_{k-1}, \tilde{\mathbf{H}}_k)$。左乘 $\mathbf{H}_k$ 只动第 $k$ 行及以下，**绝不破坏前 $k - 1$ 列已经清好的零**！
- 经过 $n$ 步得 $\mathbf{H}_n \cdots \mathbf{H}_1 \mathbf{A} = \mathbf{R}$（上三角），令 $\mathbf{Q} := \mathbf{H}_1 \mathbf{H}_2 \cdots \mathbf{H}_n$（每块都是正交对称阵，乘积仍是严格正交阵！），即得完整 QR 分解 **$\mathbf{A} = \mathbf{Q}\mathbf{R}$**！
- 工程实现中绝不显式构造 $m \times m$ 稠密矩阵 $\mathbf{H}_k$，而是用向量外积 $\mathbf{A} - 2\mathbf{u}(\mathbf{u}^\top\mathbf{A})$（$\mathbf{u} = \mathbf{v}/\|\mathbf{v}\|_2$）就地更新！

---

#### 4. 外科手术刀：Givens 平面旋转（Givens Rotation）

如果要消零的矩阵已经非常稀疏（例如只有极少数非零元需要打成零，或仅对已有 QR 新增了一行数据），动用“整列一起翻”的 Householder 反射反倒会破坏已有的零结构！此时请出**精确单点消零工具——Givens 平面旋转矩阵** $\mathbf{G}(i, j, \theta) \in O(m)$：它在单位阵 $\mathbf{I}_m$ 中仅改动第 $i, j$ 行的交叉 $2 \times 2$ 块为平面旋转阵：
$$\begin{bmatrix} c & s \\ -s & c \end{bmatrix}\begin{bmatrix} a \\ b \end{bmatrix} = \begin{bmatrix} r \\ 0 \end{bmatrix}, \qquad r := \sqrt{a^2 + b^2},\quad c := \frac{a}{r},\quad s := \frac{b}{r}$$
*(直接检验：$ca + sb = \frac{a^2+b^2}{r} = r$，$-sa + cb = \frac{-ba + ab}{r} = 0$，且 $c^2 + s^2 = 1$ 严格正交、$\det(\mathbf{G}) = +1$！)*
每次左乘 $\mathbf{G}(i, j, \theta)$ **只改动第 $i$ 行和第 $j$ 行**，对其他 $m - 2$ 行秋毫无犯，极其适合稀疏矩阵、Hessenberg 矩阵上三角化及并行流式计算！

#### QR 分解四大算法全景对比表

| 算法 | 典型浮点运算量（$m \times n$） | 正交性损失 $\|\hat{\mathbf{Q}}^\top\hat{\mathbf{Q}} - \mathbf{I}\|_2$ | 核心适用场景 |
| :--- | :---: | :---: | :--- |
| **经典 Gram-Schmidt (CGS)** | $2mn^2$ | $O(\epsilon_{\text{mach}}\,\kappa(\mathbf{A})^2)$（易崩溃！） | 仅用于手算教学与理论推导，**切勿用于病态数值计算** |
| **改进 Gram-Schmidt (MGS)** | $2mn^2$ | $O(\epsilon_{\text{mach}}\,\kappa(\mathbf{A}))$ | 中等条件数、需要逐列产出 $\mathbf{q}_k$ 的迭代算法（如 Arnoldi） |
| **Householder 反射 QR** | $2mn^2 - \frac{2}{3}n^3$ | **$O(\epsilon_{\text{mach}})$（无条件稳健！）** | **稠密矩阵 QR 分解与最小二乘的工业标准（LAPACK / NumPy 默认）** |
| **Givens 平面旋转 QR** | 稠密 $3mn^2 - n^3$；稀疏极低 | **$O(\epsilon_{\text{mach}})$（无条件稳健！）** | 稀疏矩阵、带状/Hessenberg 矩阵、流式追加单行更新 |

---

## 5. 经典手算例题精讲

### 例题 14.1（3D 空间正交投影 + 正规方程与瘦 QR 双路解最小二乘）
给定 3 个平面观测点 $(t_i, b_i) = (0, 1),\; (1, 3),\; (2, 2)$，欲拟合直线 $y = c_0 + c_1 t$，对应超定线性系统：
$$\mathbf{A} = \begin{bmatrix} 1 & 0 \\ 1 & 1 \\ 1 & 2 \end{bmatrix}, \qquad \mathbf{b} = \begin{bmatrix} 1 \\ 3 \\ 2 \end{bmatrix}$$
1. 分别用**正规方程**与 **Gram-Schmidt 瘦 QR 分解**求出唯一最小二乘解 $\hat{\mathbf{x}} = (\hat{c}_0, \hat{c}_1)^\top$；
2. 求出投影矩阵 $\mathbf{P}$、投影点 $\hat{\mathbf{b}} = \mathbf{P}\mathbf{b}$ 与残差 $\mathbf{e} = \mathbf{b} - \hat{\mathbf{b}}$，并逐项验证 $\mathbf{A}^\top\mathbf{e} = \mathbf{0}$ 与勾股定理 $\|\mathbf{b}\|^2 = \|\hat{\mathbf{b}}\|^2 + \|\mathbf{e}\|^2$！

**无跳步解答**：
1. **路径 A（正规方程 $\mathbf{A}^\top\mathbf{A}\hat{\mathbf{x}} = \mathbf{A}^\top\mathbf{b}$）**：
   $$\mathbf{A}^\top\mathbf{A} = \begin{bmatrix} 1 & 1 & 1 \\ 0 & 1 & 2 \end{bmatrix}\begin{bmatrix} 1 & 0 \\ 1 & 1 \\ 1 & 2 \end{bmatrix} = \begin{bmatrix} 3 & 3 \\ 3 & 5 \end{bmatrix}, \qquad \mathbf{A}^\top\mathbf{b} = \begin{bmatrix} 1 & 1 & 1 \\ 0 & 1 & 2 \end{bmatrix}\begin{bmatrix} 1 \\ 3 \\ 2 \end{bmatrix} = \begin{bmatrix} 6 \\ 7 \end{bmatrix}$$
   因 $\det(\mathbf{A}^\top\mathbf{A}) = 15 - 9 = 6 \neq 0$，立即求出逆阵并解出 $\hat{\mathbf{x}}$：
   $$\hat{\mathbf{x}} = (\mathbf{A}^\top\mathbf{A})^{-1}\mathbf{A}^\top\mathbf{b} = \frac{1}{6}\begin{bmatrix} 5 & -3 \\ -3 & 3 \end{bmatrix}\begin{bmatrix} 6 \\ 7 \end{bmatrix} = \frac{1}{6}\begin{bmatrix} 9 \\ 3 \end{bmatrix} = \begin{bmatrix} 3/2 \\ 1/2 \end{bmatrix}$$
   故最佳拟合直线为 **$\hat{y} = 1.5 + 0.5\,t$**！

2. **路径 B（Gram-Schmidt 瘦 QR 分解解 $\hat{\mathbf{R}}\hat{\mathbf{x}} = \hat{\mathbf{Q}}^\top\mathbf{b}$）**：
   - 第 1 列 $\mathbf{a}_1 = (1, 1, 1)^\top$：$r_{11} = \|\mathbf{a}_1\| = \sqrt{3}$，得 $\mathbf{q}_1 = \frac{1}{\sqrt{3}}(1, 1, 1)^\top$；
   - 第 2 列 $\mathbf{a}_2 = (0, 1, 2)^\top$：$r_{12} = \mathbf{q}_1^\top\mathbf{a}_2 = \frac{0+1+2}{\sqrt{3}} = \sqrt{3}$；剥离分量得 $\mathbf{v}_2 = (0, 1, 2)^\top - \sqrt{3}\cdot\frac{1}{\sqrt{3}}(1, 1, 1)^\top = (-1, 0, 1)^\top$！
   - 归一化：$r_{22} = \|\mathbf{v}_2\| = \sqrt{2}$，得 $\mathbf{q}_2 = \frac{1}{\sqrt{2}}(-1, 0, 1)^\top$！于是：
     $$\hat{\mathbf{Q}} = \begin{bmatrix} 1/\sqrt{3} & -1/\sqrt{2} \\ 1/\sqrt{3} & 0 \\ 1/\sqrt{3} & 1/\sqrt{2} \end{bmatrix}, \qquad \hat{\mathbf{R}} = \begin{bmatrix} \sqrt{3} & \sqrt{3} \\ 0 & \sqrt{2} \end{bmatrix}$$
   - 计算右端 $\hat{\mathbf{Q}}^\top\mathbf{b} = \begin{bmatrix} (1+3+2)/\sqrt{3} \\ (-1+0+2)/\sqrt{2} \end{bmatrix} = \begin{bmatrix} 2\sqrt{3} \\ 1/\sqrt{2} \end{bmatrix}$，回代 $\hat{\mathbf{R}}\hat{\mathbf{x}} = \hat{\mathbf{Q}}^\top\mathbf{b}$：
     - 第 2 行：$\sqrt{2}\hat{c}_1 = 1/\sqrt{2} \implies \hat{c}_1 = \frac{1}{2}$；
     - 第 1 行：$\sqrt{3}\hat{c}_0 + \sqrt{3}\cdot\frac{1}{2} = 2\sqrt{3} \implies \hat{c}_0 = \frac{3}{2}$！与路径 A 分毫不差！

3. **投影矩阵、投影点、残差正交与勾股定理检验**：
   $$\mathbf{P} = \hat{\mathbf{Q}}\hat{\mathbf{Q}}^\top = \frac{1}{3}\begin{bmatrix}1&1&1\\1&1&1\\1&1&1\end{bmatrix} + \frac{1}{2}\begin{bmatrix}1&0&-1\\0&0&0\\-1&0&1\end{bmatrix} = \frac{1}{6}\begin{bmatrix} 5 & 2 & -1 \\ 2 & 2 & 2 \\ -1 & 2 & 5 \end{bmatrix}$$
   投影点 $\hat{\mathbf{b}} = \mathbf{A}\hat{\mathbf{x}} = \bigl(\frac{3}{2},\; 2,\; \frac{5}{2}\bigr)^\top$，残差 $\mathbf{e} = \mathbf{b} - \hat{\mathbf{b}} = \bigl(-\frac{1}{2},\; 1,\; -\frac{1}{2}\bigr)^\top$！
   - 检验正交：$\mathbf{a}_1^\top\mathbf{e} = -\frac{1}{2} + 1 - \frac{1}{2} = 0$，$\mathbf{a}_2^\top\mathbf{e} = 0(-\frac{1}{2}) + 1(1) + 2(-\frac{1}{2}) = 0$！
   - 检验勾股：$\|\mathbf{b}\|^2 = 1 + 9 + 4 = 14$，而 $\|\hat{\mathbf{b}}\|^2 + \|\mathbf{e}\|^2 = \bigl(\frac{9}{4} + 4 + \frac{25}{4}\bigr) + \bigl(\frac{1}{4} + 1 + \frac{1}{4}\bigr) = \frac{25}{2} + \frac{3}{2} = 14$！$\blacksquare$

---

### 例题 14.2（Householder 反射器无跳步手推 $3 \times 2$ 矩阵的完整 QR 分解）
严格采用防抵消符号法则，对下述 $3 \times 2$ 矩阵做完整 Householder QR 分解 $\mathbf{A} = \mathbf{Q}\mathbf{R}$：
$$\mathbf{A} = \begin{bmatrix} 3 & -1 \\ 4 & 7 \\ 0 & 12 \end{bmatrix}$$

**无跳步解答**：
1. **第 1 步（清零第 1 列下方）**：
   - 取第 1 列 $\mathbf{x}_1 = (3, 4, 0)^\top$，范数 $\|\mathbf{x}_1\|_2 = \sqrt{3^2 + 4^2 + 0^2} = 5$；
   - 因首元 $3 \ge 0$，取 $\sigma = +1$，得法向量 $\mathbf{v}_1 = \mathbf{x}_1 + 5\mathbf{e}_1 = (8, 4, 0)^\top$！
   - *(实用技巧：反射阵 $\mathbf{I} - 2\frac{\mathbf{v}\mathbf{v}^\top}{\mathbf{v}^\top\mathbf{v}}$ 对法向量的非零标量缩放完全不变！故把 $\mathbf{v}_1$ 除以公因子 $4$ 约简为 $\tilde{\mathbf{v}}_1 = (2, 1, 0)^\top$，$\tilde{\mathbf{v}}_1^\top\tilde{\mathbf{v}}_1 = 5$！)*
   - 构造第 1 步反射阵 $\mathbf{H}_1$：
     $$\mathbf{H}_1 = \mathbf{I}_3 - \frac{2}{5}\begin{bmatrix}2\\1\\0\end{bmatrix}\begin{bmatrix}2 & 1 & 0\end{bmatrix} = \begin{bmatrix} 1 & 0 & 0 \\ 0 & 1 & 0 \\ 0 & 0 & 1 \end{bmatrix} - \frac{1}{5}\begin{bmatrix} 8 & 4 & 0 \\ 4 & 2 & 0 \\ 0 & 0 & 0 \end{bmatrix} = \begin{bmatrix} -3/5 & -4/5 & 0 \\ -4/5 & 3/5 & 0 \\ 0 & 0 & 1 \end{bmatrix}$$
   - 左乘 $\mathbf{A}$：
     $$\mathbf{H}_1\mathbf{A} = \begin{bmatrix} -3/5 & -4/5 & 0 \\ -4/5 & 3/5 & 0 \\ 0 & 0 & 1 \end{bmatrix}\begin{bmatrix} 3 & -1 \\ 4 & 7 \\ 0 & 12 \end{bmatrix} = \begin{bmatrix} -5 & -5 \\ 0 & \mathbf{5} \\ 0 & \mathbf{12} \end{bmatrix}$$
2. **第 2 步（清零第 2 列第 3 行元素）**：
   - 取右下角 $2 \times 1$ 子向量 $\mathbf{x}_2 = (5, 12)^\top$，范数精准为 $\|\mathbf{x}_2\|_2 = \sqrt{5^2 + 12^2} = 13$！
   - 因首元 $5 \ge 0$，得 $\mathbf{v}_2 = (5 + 13, 12)^\top = (18, 12)^\top$，约去公因子 $6$ 得 $\tilde{\mathbf{v}}_2 = (3, 2)^\top$（$\tilde{\mathbf{v}}_2^\top\tilde{\mathbf{v}}_2 = 13$）！
   - 构造 $2 \times 2$ 子反射阵与 $3 \times 3$ 嵌入反射阵 $\mathbf{H}_2$：
     $$\tilde{\mathbf{H}}_2 = \mathbf{I}_2 - \frac{2}{13}\begin{bmatrix}9 & 6 \\ 6 & 4\end{bmatrix} = \frac{1}{13}\begin{bmatrix} -5 & -12 \\ -12 & 5 \end{bmatrix} \implies \mathbf{H}_2 = \begin{bmatrix} 1 & 0 & 0 \\ 0 & -5/13 & -12/13 \\ 0 & -12/13 & 5/13 \end{bmatrix}$$
   - 于是最终上三角 $\mathbf{R}$ 与完整正交 $\mathbf{Q} = \mathbf{H}_1\mathbf{H}_2$ 为：
     $$\mathbf{R} = \mathbf{H}_2(\mathbf{H}_1\mathbf{A}) = \begin{bmatrix} -5 & -5 \\ 0 & -13 \\ 0 & 0 \end{bmatrix}, \qquad \mathbf{Q} = \mathbf{H}_1\mathbf{H}_2 = \begin{bmatrix} -3/5 & 4/13 & 48/65 \\ -4/5 & -3/13 & -36/65 \\ 0 & -12/13 & 5/13 \end{bmatrix}$$
   *(直接验算：$\mathbf{Q}$ 前两列与 $\mathbf{R}$ 乘积第 1 列 $= (-5)(-3/5, -4/5, 0)^\top = (3, 4, 0)^\top$，第 2 列 $= (-5)(-3/5, -4/5, 0)^\top + (-13)(4/13, -3/13, -12/13)^\top = (3-4, 4+3, 0+12)^\top = (-1, 7, 12)^\top = \mathbf{a}_2$，且第 3 列 $(48/65, -36/65, 5/13)^\top$ 恰好给出左零空间 $\mathcal{N}(\mathbf{A}^\top)$ 的单位基向量！)* $\blacksquare$

---

### 例题 14.3（函数空间 $L^2[-1, 1]$ 上的 Gram-Schmidt —— 构造 Legendre 正交多项式！）
在二次多项式向量空间 $\mathcal{P}_2[-1, 1]$ 上配备函数内积 $\langle f, g\rangle := \int_{-1}^{1} f(x)g(x)\,dx$：
1. 对单片基 $\{1, x, x^2\}$ 施行 Gram-Schmidt 正交化，求出彼此正交的多项式基 $\{p_0, p_1, p_2\}$（它们正是物理与数值求积中大名鼎鼎的前三个 **Legendre 正交多项式**的常数倍！）；
2. 利用这组正交基，仅用 3 行求出三次函数 $f(x) = x^3$ 在 $\mathcal{P}_2[-1, 1]$ 中的**唯一 $L^2$ 最佳二次多项式逼近 $p^*(x)$**！

**无跳步解答**：
先记住对称区间积分快捷规律：对奇数 $m$，$\int_{-1}^1 x^m\,dx = 0$；对偶数 $m$，$\int_{-1}^1 x^m\,dx = \frac{2}{m+1}$！
1. **Gram-Schmidt 逐项构造**：
   - $p_0(x) = 1$，模平方 $\langle p_0, p_0\rangle = \int_{-1}^1 1\,dx = 2$；
   - $p_1(x) = x - \frac{\langle p_0, x\rangle}{\langle p_0, p_0\rangle}p_0 = x - \frac{0}{2}\cdot 1 = x$，模平方 $\langle p_1, p_1\rangle = \int_{-1}^1 x^2\,dx = \frac{2}{3}$；
   - 计算投影系数：$\langle p_0, x^2\rangle = \int_{-1}^1 x^2\,dx = \frac{2}{3}$，$\langle p_1, x^2\rangle = \int_{-1}^1 x^3\,dx = 0$，故：
     $$p_2(x) = x^2 - \frac{2/3}{2}\cdot 1 - \frac{0}{2/3}\cdot x = \mathbf{x^2 - \frac{1}{3}}$$
     *(顺手验正交：$\langle 1, x^2-\frac{1}{3}\rangle = \frac{2}{3} - \frac{2}{3} = 0$，$\langle x, x^2-\frac{1}{3}\rangle = 0$；乘以 $\frac{3}{2}$ 即得标准归一化 $P_2(1) = 1$ 的二阶 Legendre 多项式 $P_2(x) = \frac{1}{2}(3x^2 - 1)$！)*
2. **求 $f(x) = x^3$ 的最佳 $L^2$ 二次逼近（无需解任何 $3 \times 3$ 方程组！）**：
   直接按正交投影公式 $p^* = \sum_{k=0}^2 \frac{\langle p_k, f\rangle}{\langle p_k, p_k\rangle} p_k$ 算三个内积：
   - 因 $p_0, p_2$ 为偶函数而 $x^3$ 为奇函数，立得 $\langle p_0, x^3\rangle = 0$ 且 $\langle p_2, x^3\rangle = 0$！
   - 唯一非零项：$\langle p_1, x^3\rangle = \int_{-1}^1 x^4\,dx = \frac{2}{5}$！
   故 $x^3$ 在 $[-1, 1]$ 上的唯一 $L^2$ 最佳二次逼近竟然是一条直线：
   $$p^*(x) = \frac{2/5}{2/3}\,x = \mathbf{\frac{3}{5}x}$$
   *(最小均方误差 $\|x^3 - \frac{3}{5}x\|_2^2 = \|x^3\|_2^2 - \|\frac{3}{5}x\|_2^2 = \frac{2}{7} - \frac{9}{25}\cdot\frac{2}{3} = \frac{2}{7} - \frac{6}{25} = \frac{8}{175}$！)* $\blacksquare$

---

## 6. Python 可视化与数值/符号验证

本节配套脚本 [`scripts/ch14_inner_product_orthogonality_qr.py`](../scripts/ch14_inner_product_orthogonality_qr.py) 在 `mathexpert` Conda 环境中实跑生成两张核心配图，并用 SymPy 与 NumPy 完成了本章全部符号与数值核验：
- **图 1** 完整打通例题 14.1 的 3D 空间正交投影实景（红色垂线 $\mathbf{e} \perp \mathcal{C}(\mathbf{A})$ 与立体直角）与 2D 直线最小二乘拟合的对偶几何等价；
- **图 2** 左图清晰剖析 2D Householder 反射器的长/短双镜面防抵消原理，右图实测对比 $40 \times 20$ 测试矩阵条件数 $\kappa$ 从 $10^1$ 增至 $10^{12}$ 时的正交性损失：在 $\kappa = 10^{10}$ 处，经典 CGS 的正交误差高达 $4.91$（完全失效），改进 MGS 为 $1.21 \times 10^{-7}$，而 **Householder QR 始终死死守在 $1.45 \times 10^{-15}$ 的机器精度基准线上**！

![第 14 章核心直觉（一）：正交投影与线性最小二乘的几何统一（例题 14.1 实景）](../assets/ch14_projection_and_least_squares.png)

![第 14 章核心直觉（二）：Householder 镜面反射几何与 QR 分解数值稳定性大对决](../assets/ch14_householder_and_qr_stability.png)

### 完整可独立运行的 Python 脚本（逐行注释对应数学公式）

```python
"""
第 14 章配套脚本：内积空间、极化恒等式、正交投影与最小二乘、
Householder 镜面反射几何，以及 CGS / MGS / Householder QR 正交稳定性实测对比。
保存路径：scripts/ch14_inner_product_orthogonality_qr.py
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Circle
import sympy as sp

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
EX1_T = np.array([0.0, 1.0, 2.0])              # 图 1：例题 14.1 自变量 t
EX1_B = np.array([1.0, 3.0, 2.0])              # 图 1：例题 14.1 观测向量 b
HH_VEC_X = np.array([2.75, 0.78])              # 图 2 左图：2D Householder 演示向量
QR_M, QR_N = 40, 20                            # 图 2 右图：测试矩阵形状 m × n
KAPPA_EXPONENTS = np.linspace(1.0, 12.0, 23)   # 图 2 右图：条件数 κ = 10^p 网格
# ==============================================================================


def classical_gram_schmidt(A: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """经典 Gram-Schmidt (CGS)：基于原始列一次性投影，浮点病态下正交损失 O(ε κ^2)。"""
    m, n = A.shape
    Q = np.zeros((m, n), dtype=float)
    R = np.zeros((n, n), dtype=float)
    for k in range(n):
        v = A[:, k].copy()
        for j in range(k):
            R[j, k] = np.dot(Q[:, j], A[:, k])
        for j in range(k):
            v = v - R[j, k] * Q[:, j]
        R[k, k] = np.linalg.norm(v)
        Q[:, k] = v / R[k, k]
    return Q, R


def modified_gram_schmidt(A: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """改进 Gram-Schmidt (MGS)：串行实时剥离残差，正交损失降至 O(ε κ)。"""
    m, n = A.shape
    Q = np.zeros((m, n), dtype=float)
    R = np.zeros((n, n), dtype=float)
    for k in range(n):
        v = A[:, k].copy()
        for j in range(k):
            R[j, k] = np.dot(Q[:, j], v)
            v = v - R[j, k] * Q[:, j]
        R[k, k] = np.linalg.norm(v)
        Q[:, k] = v / R[k, k]
    return Q, R


def householder_qr(A: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """工业标准 Householder 反射 QR（防抵消符号法则），正交损失无条件稳守 O(ε)。"""
    m, n = A.shape
    R = A.astype(float).copy()
    Q_full = np.eye(m, dtype=float)
    for k in range(n):
        x = R[k:, k]
        norm_x = np.linalg.norm(x)
        if norm_x == 0.0:
            continue
        sign = 1.0 if x[0] >= 0.0 else -1.0
        v = x.copy()
        v[0] = v[0] + sign * norm_x              # 同号相加防抵消！
        v = v / np.linalg.norm(v)
        R[k:, k:] -= 2.0 * np.outer(v, v @ R[k:, k:])
        Q_full[:, k:] -= 2.0 * np.outer(Q_full[:, k:] @ v, v)
    return Q_full[:, :n], R[:n, :n]


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 14 章极化恒等式、最小二乘、Householder/Givens 与 Legendre 精确校验。"""
    print("=" * 84)
    print("第 14 章核心数学命题：SymPy 精确符号与 NumPy 数值验证")
    print("=" * 84)

    # 1. 复极化恒等式验证（<u, v> = u* v）与 L1/L∞ 非内积范数反例
    u1, u2, v1, v2 = sp.symbols("u1 u2 v1 v2", complex=True)
    u_vec, v_vec = sp.Matrix([u1, u2]), sp.Matrix([v1, v2])
    inner_uv = (u_vec.H * v_vec)[0]
    norm2 = lambda z: (z.H * z)[0]
    polar_rhs = sp.Rational(1, 4) * (
        norm2(u_vec + v_vec) - norm2(u_vec - v_vec)
        - sp.I * norm2(u_vec + sp.I * v_vec) + sp.I * norm2(u_vec - sp.I * v_vec)
    )
    print("[1] 复内积极化恒等式（<u, v> = u* v）与非内积范数反例检验:")
    print(f"    SymPy 符号检验复极化恒等式 == u* v ? -> {sp.simplify(sp.expand(polar_rhs - inner_uv)) == 0}")
    u_ex, v_ex = np.array([1.0, 0.0]), np.array([0.0, 1.0])
    print(f"    L1 平行四边形：左={np.linalg.norm(u_ex+v_ex,1)**2 + np.linalg.norm(u_ex-v_ex,1)**2:.0f} != 右=4")
    print(f"    L∞ 平行四边形：左={np.linalg.norm(u_ex+v_ex,np.inf)**2 + np.linalg.norm(u_ex-v_ex,np.inf)**2:.0f} != 右=4")

    # 2. 例题 14.1：最小二乘正规方程 vs 瘦 QR、投影阵与勾股定理
    A1 = sp.Matrix([[1, 0], [1, 1], [1, 2]])
    b1 = sp.Matrix([1, 3, 2])
    x_hat = (A1.T * A1).inv() * (A1.T * b1)
    P1 = A1 * (A1.T * A1).inv() * A1.T
    b_hat, e1 = P1 * b1, b1 - P1 * b1
    Q1, R1 = A1.QRdecomposition()
    x_hat_qr = R1.inv() * (Q1.T * b1)
    print("\n[2] 例题 14.1：3D 投影与直线最小二乘精确符号检验:")
    print(f"    正规方程解 = {x_hat.T.tolist()[0]} | 瘦 QR 解 = {x_hat_qr.T.tolist()[0]}")
    print(f"    投影阵 P^2==P: {P1*P1==P1} | P^T==P: {P1.T==P1} | A^T e == 0: {A1.T*e1==sp.zeros(2,1)}")
    print(f"    勾股定理 ||b||^2={(b1.T*b1)[0]} == ||b_hat||^2({(b_hat.T*b_hat)[0]}) + ||e||^2({(e1.T*e1)[0]})")

    # 3. 例题 14.2：3×2 矩阵 Householder 完整 QR 分解精确校验
    A2_clean = sp.Matrix([[3, -1], [4, 7], [0, 12]])
    v1_hh = sp.Matrix([2, 1, 0])
    H1 = sp.eye(3) - 2 * (v1_hh * v1_hh.T) / (v1_hh.T * v1_hh)[0]
    A2_s1 = H1 * A2_clean
    v2_sub = sp.Matrix([3, 2])
    H2 = sp.diag(1, sp.eye(2) - 2 * (v2_sub * v2_sub.T) / (v2_sub.T * v2_sub)[0])
    R2, Q2 = H2 * A2_s1, H1 * H2
    print("\n[3] 例题 14.2：3×2 矩阵 Householder 完整 QR 分解精确符号校验:")
    print(f"    R = {R2.tolist()} | Q^T Q == I_3: {Q2.T*Q2 == sp.eye(3)} | Q * R == A: {Q2*R2 == A2_clean}")

    # 4. 例题 14.3：L^2[-1, 1] 空间 Gram-Schmidt 构造 Legendre 正交基与 x^3 最佳逼近
    x = sp.Symbol("x", real=True)
    ip_l2 = lambda f, g: sp.integrate(f * g, (x, -1, 1))
    p0 = sp.Integer(1)
    p1 = x - (ip_l2(p0, x) / ip_l2(p0, p0)) * p0
    p2 = x**2 - (ip_l2(p0, x**2) / ip_l2(p0, p0)) * p0 - (ip_l2(p1, x**2) / ip_l2(p1, p1)) * p1
    f_proj = sum((ip_l2(pk, x**3) / ip_l2(pk, pk)) * pk for pk in (p0, p1, p2))
    print("\n[4] 例题 14.3：L^2[-1, 1] Legendre 正交基与 x^3 最佳二次逼近:")
    print(f"    p0={p0}, p1={p1}, p2={sp.simplify(p2)} | x^3 最佳逼近 = {sp.simplify(f_proj)}")

    # 5. Givens 旋转单点消零校验
    a_g, b_g = sp.Integer(3), sp.Integer(4)
    r_g = sp.sqrt(a_g**2 + b_g**2)
    G_rot = sp.Matrix([[a_g / r_g, b_g / r_g], [-b_g / r_g, a_g / r_g]])
    print(f"\n[5] Givens 旋转校验：G*[3,4]^T = {(G_rot*sp.Matrix([a_g,b_g])).T.tolist()[0]} | det(G) = {G_rot.det()}")
    print("=" * 84)


def plot_projection_and_least_squares() -> None:
    """绘制图 1：左图 3D 正交投影与勾股最佳逼近 + 右图 2D 数据拟合对偶视角。"""
    apply_style()
    fig = plt.figure(figsize=(15.2, 6.4))
    ax1 = fig.add_subplot(1, 2, 1, projection="3d")
    ax2 = fig.add_subplot(1, 2, 2)

    A = np.column_stack([np.ones_like(EX1_T), EX1_T])
    b = EX1_B.copy()
    x_hat = np.linalg.lstsq(A, b, rcond=None)[0]
    b_hat, e_vec = A @ x_hat, b - A @ x_hat

    c0_grid, c1_grid = np.meshgrid(np.linspace(-0.2, 2.4, 8), np.linspace(-0.2, 1.3, 8))
    ax1.plot_surface(c0_grid, c0_grid + c1_grid, c0_grid + 2.0 * c1_grid, color="#93c5fd", alpha=0.25, edgecolor="#60a5fa", linewidth=0.5)
    w_alt = A @ np.array([0.55, 0.95])
    ax1.quiver(0, 0, 0, b[0], b[1], b[2], color=PALETTE["dark"], linewidth=2.4, arrow_length_ratio=0.09)
    ax1.quiver(0, 0, 0, b_hat[0], b_hat[1], b_hat[2], color=PALETTE["blue"], linewidth=2.6, arrow_length_ratio=0.09)
    ax1.quiver(b_hat[0], b_hat[1], b_hat[2], e_vec[0], e_vec[1], e_vec[2], color=PALETTE["red"], linewidth=3.0, arrow_length_ratio=0.20)
    ax1.scatter([w_alt[0]], [w_alt[1]], [w_alt[2]], color=PALETTE["orange"], s=50, zorder=8)
    ax1.plot([b_hat[0], w_alt[0]], [b_hat[1], w_alt[1]], [b_hat[2], w_alt[2]], color=PALETTE["green"], linestyle="--", linewidth=2.0)
    ax1.plot([b[0], w_alt[0]], [b[1], w_alt[1]], [b[2], w_alt[2]], color=PALETTE["orange"], linestyle=":", linewidth=2.2)

    u_e, u_w = e_vec / np.linalg.norm(e_vec), (w_alt - b_hat) / np.linalg.norm(w_alt - b_hat)
    sq = 0.24
    rt_pts = np.array([b_hat + sq * u_e, b_hat + sq * u_e + sq * u_w, b_hat + sq * u_w])
    ax1.plot(rt_pts[:, 0], rt_pts[:, 1], rt_pts[:, 2], color=PALETTE["red"], linewidth=2.0)
    ax1.scatter([0, b[0], b_hat[0]], [0, b[1], b_hat[1]], [0, b[2], b_hat[2]], color=[PALETTE["dark"], PALETTE["dark"], PALETTE["blue"]], s=44, zorder=9)

    ax1.text(b[0] + 0.05, b[1] + 0.08, b[2] - 0.36, r"$\mathbf{b}=(1,3,2)^\top$", color=PALETTE["dark"], fontsize=9.2, fontweight="bold")
    ax1.text(b_hat[0] + 0.28, b_hat[1] - 0.15, b_hat[2] - 0.52, r"$\hat{\mathbf{b}}=\mathbf{P}\mathbf{b}$", color=PALETTE["blue"], fontsize=9.2, fontweight="bold")
    mid_e = 0.5 * (b + b_hat)
    ax1.text(mid_e[0] - 0.15, mid_e[1] + 0.05, mid_e[2] + 0.42, r"$\mathbf{e}\perp\mathcal{C}(\mathbf{A})$", color=PALETTE["red"],
             fontsize=9.0, fontweight="bold", bbox=dict(boxstyle="round,pad=0.16", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95))
    ax1.text(w_alt[0] + 0.20, w_alt[1] - 0.85, w_alt[2] + 0.06, r"任意 $\mathbf{w}\in\mathcal{C}(\mathbf{A})$", color="#c2410c", fontsize=8.6, fontweight="bold")
    ax1.text(1.70, 2.35, 3.85, r"列空间平面 $\mathcal{C}(\mathbf{A})$", color=PALETTE["blue"], fontsize=9.0, fontweight="bold")
    ax1.text2D(0.02, 0.96,
               f"唯一最近点（最佳逼近定理）：\n$\\|\\mathbf{{b}} - \\mathbf{{w}}\\|^2 = \\|\\mathbf{{e}}\\|^2 + \\|\\hat{{\\mathbf{{b}}}} - \\mathbf{{w}}\\|^2$\n"
               f"最小残差 $\\|\\mathbf{{e}}\\| = \\sqrt{{1.5}} \\approx {np.linalg.norm(e_vec):.2f} < \\|\\mathbf{{b}}-\\mathbf{{w}}\\| = {np.linalg.norm(b - w_alt):.2f}$",
               transform=ax1.transAxes, fontsize=8.3, va="top", color=PALETTE["dark"], linespacing=1.42,
               bbox=dict(boxstyle="round,pad=0.28", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.95))
    ax1.set_xlim(-0.1, 2.5); ax1.set_ylim(0.0, 3.6); ax1.set_zlim(0.0, 4.1)
    ax1.set_xlabel("$b_1$", fontsize=9.8, labelpad=3); ax1.set_ylabel("$b_2$", fontsize=9.8, labelpad=3); ax1.set_zlabel("$b_3$", fontsize=9.8, labelpad=3)
    ax1.view_init(elev=16, azim=18)
    ax1.set_title(r"3D 空间视角：正交投影 $\hat{\mathbf{b}}=\mathbf{P}\mathbf{b}$ 与垂线段最短", fontsize=10.6, fontweight="bold", pad=8)

    t_line = np.linspace(-0.35, 2.35, 100)
    ax2.plot(t_line, x_hat[0] + x_hat[1] * t_line, color=PALETTE["blue"], linewidth=2.6, label=r"最小二乘最优直线 $\hat{y} = 1.5 + 0.5\,t$（$\sum e_i^2 = 1.50$）")
    ax2.plot(t_line, 0.55 + 0.95 * t_line, color=PALETTE["orange"], linestyle="--", linewidth=1.8, alpha=0.85,
             label=rf"非最优直线 $y = 0.55 + 0.95\,t$（$\sum (b_i-w_i)^2 = {np.sum((b-w_alt)**2):.2f}$）")
    for i, (ti, bi, bhati, ei) in enumerate(zip(EX1_T, b, b_hat, e_vec)):
        ax2.plot([ti, ti], [bhati, bi], color=PALETTE["red"], linewidth=2.8, zorder=4)
        ax2.text(ti + (0.08 if i < 2 else 0.07), 0.5 * (bi + bhati), f"$e_{i+1} = {ei:+.1f}$", color=PALETTE["red"],
                 fontsize=9.2, fontweight="bold", va="center", bbox=dict(boxstyle="round,pad=0.14", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.92))
    ax2.scatter(EX1_T, b, color=PALETTE["dark"], s=75, zorder=6, label=r"观测数据点 $(t_i, b_i)$")
    ax2.scatter(EX1_T, b_hat, color=PALETTE["blue"], marker="s", s=58, zorder=6, label=r"拟合投影点 $(t_i, \hat{b}_i)$")
    ax2.text(0.50, 0.05, r"两图严格等价：3D 残差垂直条件 $\mathbf{A}^\top\mathbf{e} = \mathbf{0}$ 展开即 $\sum e_i = 0$ 且 $\sum t_i e_i = 0$！" + "\n" +
             r"核验：$e_1+e_2+e_3 = -0.5+1.0-0.5 = 0$，$0(-0.5)+1(1.0)+2(-0.5) = 0$！",
             transform=ax2.transAxes, ha="center", va="bottom", fontsize=8.3, color=PALETTE["dark"], linespacing=1.42,
             bbox=dict(boxstyle="round,pad=0.28", facecolor="#f0fdf4", edgecolor=PALETTE["green"], alpha=0.95))
    ax2.set_xlim(-0.35, 2.55); ax2.set_ylim(0.25, 3.65)
    ax2.set_xlabel(r"自变量 $t$", fontsize=10.5); ax2.set_ylabel(r"观测值 $y$", fontsize=10.5)
    ax2.legend(loc="upper left", fontsize=8.4, framealpha=0.95)
    ax2.set_title(r"2D 拟合视角：最小化 $\sum_{i=1}^3 e_i^2 = \|\mathbf{Ax}-\mathbf{b}\|_2^2$", fontsize=10.6, fontweight="bold", pad=8)

    fig.suptitle(r"第 14 章核心直觉（一）：正交投影与线性最小二乘的几何统一（例题 14.1 实景）", fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch14_projection_and_least_squares.png")
    plt.close(fig)


def plot_householder_and_qr_stability() -> None:
    """绘制图 2：左图 2D Householder 镜面反射双镜对比 + 右图 CGS / MGS / Householder 正交稳定性对比。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.4), gridspec_kw={"width_ratios": [1.02, 1.05]})

    x = HH_VEC_X.copy()
    nx = float(np.linalg.norm(x))
    target_neg, target_pos = np.array([-nx, 0.0]), np.array([+nx, 0.0])
    v_plus, v_minus = x - target_neg, x - target_pos

    ax1.add_patch(Circle((0.0, 0.0), nx, fill=False, edgecolor="#94a3b8", linestyle=":", linewidth=1.5, zorder=1))
    ax1.axhline(0, color="#cbd5e1", linewidth=1.1, zorder=1); ax1.axvline(0, color="#cbd5e1", linewidth=1.1, zorder=1)
    dir_m_plus = np.array([-v_plus[1], v_plus[0]]) / np.linalg.norm(v_plus)
    dir_m_minus = np.array([-v_minus[1], v_minus[0]]) / np.linalg.norm(v_minus)
    t_m = np.array([-3.35, 3.35])
    ax1.plot(t_m * dir_m_plus[0], t_m * dir_m_plus[1], color=PALETTE["green"], linewidth=2.5, zorder=3, label=r"安全镜面 $\mathbf{v}_+^\perp$（$\mathbf{v}_+=\mathbf{x}+\|\mathbf{x}\|\mathbf{e}_1$）")
    ax1.plot(t_m * dir_m_minus[0], t_m * dir_m_minus[1], color=PALETTE["orange"], linestyle="--", linewidth=1.9, alpha=0.85, zorder=3, label=r"危险镜面 $\mathbf{v}_-^\perp$（$\mathbf{v}_-=\mathbf{x}-\|\mathbf{x}\|\mathbf{e}_1$，易抵消！）")

    ax1.annotate("", xy=x, xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=2.8, mutation_scale=15), zorder=6)
    ax1.annotate("", xy=target_neg, xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["green"], lw=2.8, mutation_scale=15), zorder=6)
    ax1.annotate("", xy=target_pos, xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.2, ls="--", mutation_scale=13), zorder=5)
    ax1.plot([x[0], target_neg[0]], [x[1], target_neg[1]], color=PALETTE["green"], linestyle=":", linewidth=1.8, zorder=4)
    ax1.plot([x[0], target_pos[0]], [x[1], target_pos[1]], color=PALETTE["orange"], linestyle=":", linewidth=1.8, zorder=4)

    mid_p = 0.5 * (x + target_neg)
    u_vp = v_plus / np.linalg.norm(v_plus)
    rt_p = np.array([mid_p + 0.22 * u_vp, mid_p + 0.22 * u_vp + 0.22 * dir_m_plus, mid_p + 0.22 * dir_m_plus])
    ax1.plot(rt_p[:, 0], rt_p[:, 1], color=PALETTE["green"], linewidth=1.6, zorder=5)
    ax1.add_patch(FancyArrowPatch(x * 0.96, target_neg * 0.96, connectionstyle="arc3,rad=0.35", arrowstyle="-|>", mutation_scale=13, color=PALETTE["green"], linewidth=1.8, alpha=0.85, zorder=5))

    ax1.text(x[0] + 0.08, x[1] + 0.24, r"原始 $\mathbf{x}$", color=PALETTE["blue"], fontsize=9.8, fontweight="bold")
    ax1.text(target_neg[0] - 0.12, 0.34, r"$\mathbf{H}_+\mathbf{x} = -\|\mathbf{x}\|\mathbf{e}_1$", color="#15803d", fontsize=9.2, fontweight="bold", ha="center",
             bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.82))
    ax1.text(target_pos[0] - 0.02, -0.44, r"$+\|\mathbf{x}\|\mathbf{e}_1$", color="#c2410c", fontsize=9.0, fontweight="bold", ha="center")
    ax1.text(mid_p[0] + 0.05, mid_p[1] + 0.30, r"长法向量 $\mathbf{v}_+$" + f"\n(长度={np.linalg.norm(v_plus):.2f})", color="#15803d", fontsize=8.3,
             fontweight="bold", ha="center", bbox=dict(boxstyle="round,pad=0.16", facecolor="#f0fdf4", edgecolor=PALETTE["green"], alpha=0.94))
    ax1.text(target_pos[0] + 0.24, 0.32, r"极短 $\mathbf{v}_-$" + f"\n({np.linalg.norm(v_minus):.2f})", color="#c2410c", fontsize=8.0, fontweight="bold", ha="left")
    ax1.text(-3.20, 2.38, r"圆周 $\|\mathbf{Hx}\|=\|\mathbf{x}\|$" + "\n（正交反射严保长度！）", color="#475569", fontsize=8.2, ha="left")
    ax1.text(0.50, 0.03, r"工业法则：$\mathbf{v} = \mathbf{x} + \mathrm{sgn}(x_1)\|\mathbf{x}\|_2\mathbf{e}_1$ 保证首分量同号相加，杜绝浮点灾难性抵消！",
             transform=ax1.transAxes, ha="center", va="bottom", fontsize=8.0, color=PALETTE["dark"],
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.95))
    ax1.set_xlim(-3.75, 4.05); ax1.set_ylim(-2.55, 3.25); ax1.set_aspect("equal")
    ax1.set_xlabel("$x_1$", fontsize=10.2); ax1.set_ylabel("$x_2$", fontsize=10.2)
    ax1.legend(loc="lower left", bbox_to_anchor=(0.01, 0.13), fontsize=8.0, framealpha=0.94)
    ax1.set_title(r"Householder 反射器 $\mathbf{H}=\mathbf{I}-2\frac{\mathbf{v}\mathbf{v}^\top}{\mathbf{v}^\top\mathbf{v}}$ 双镜面几何", fontsize=10.5, fontweight="bold", pad=8)

    rng = np.random.default_rng(14)
    U_base, _ = np.linalg.qr(rng.standard_normal((QR_M, QR_N)))
    V_base, _ = np.linalg.qr(rng.standard_normal((QR_N, QR_N)))
    kappas, I_n = 10.0 ** KAPPA_EXPONENTS, np.eye(QR_N)
    err_cgs, err_mgs, err_hh = [], [], []
    for kap in kappas:
        A_test = (U_base * np.geomspace(1.0, 1.0 / kap, QR_N)) @ V_base.T
        Qc, _ = classical_gram_schmidt(A_test)
        Qm, _ = modified_gram_schmidt(A_test)
        Qh, _ = householder_qr(A_test)
        err_cgs.append(float(np.linalg.norm(Qc.T @ Qc - I_n, 2)))
        err_mgs.append(float(np.linalg.norm(Qm.T @ Qm - I_n, 2)))
        err_hh.append(float(np.linalg.norm(Qh.T @ Qh - I_n, 2)))

    err_cgs_arr, err_mgs_arr, err_hh_arr = np.array(err_cgs), np.array(err_mgs), np.array(err_hh)
    idx_8, idx_10, eps_m = int(np.argmin(np.abs(KAPPA_EXPONENTS - 8.0))), int(np.argmin(np.abs(KAPPA_EXPONENTS - 10.0))), np.finfo(float).eps

    ax2.loglog(kappas, err_cgs_arr, "o-", color=PALETTE["red"], linewidth=2.4, markersize=5.8, label=r"经典 Gram-Schmidt (CGS)：$O(\epsilon_{\mathrm{mach}}\,\kappa^2)$")
    ax2.loglog(kappas, err_mgs_arr, "s-", color=PALETTE["orange"], linewidth=2.4, markersize=5.8, label=r"改进 Gram-Schmidt (MGS)：$O(\epsilon_{\mathrm{mach}}\,\kappa)$")
    ax2.loglog(kappas, err_hh_arr, "^-", color=PALETTE["green"], linewidth=2.5, markersize=6.0, label=r"Householder 反射 QR：恒守 $O(\epsilon_{\mathrm{mach}})$！")
    ax2.loglog(kappas, np.minimum(eps_m * kappas**2, 3.0), "--", color=PALETTE["red"], alpha=0.38, linewidth=1.3)
    ax2.loglog(kappas, eps_m * kappas, "--", color=PALETTE["orange"], alpha=0.45, linewidth=1.3)
    ax2.axhline(eps_m, color=PALETTE["gray"], linestyle=":", linewidth=1.2)
    ax2.text(3.0e1, eps_m * 0.22, r"双精度机器精度 $\epsilon_{\mathrm{mach}} \approx 2.2\times 10^{-16}$", fontsize=8.0, color="#475569")
    ax2.annotate("CGS 在 $\\kappa\\approx 10^8$ 彻底崩盘！\n正交性误差飙至 $O(1)$", xy=(kappas[idx_8], err_cgs_arr[idx_8]), xytext=(1.4e8, 3.0e-3),
                 fontsize=8.2, fontweight="bold", color=PALETTE["red"], bbox=dict(boxstyle="round,pad=0.22", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.6))
    ax2.annotate("Householder 全程零漂移！", xy=(kappas[idx_10], err_hh_arr[idx_10]), xytext=(1.8e7, 6.0e-14),
                 fontsize=8.3, fontweight="bold", color="#15803d", bbox=dict(boxstyle="round,pad=0.22", facecolor="#f0fdf4", edgecolor=PALETTE["green"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["green"], lw=1.6))
    ax2.set_ylim(2.0e-17, 25.0)
    ax2.set_xlabel(r"测试矩阵条件数 $\kappa(\mathbf{A})$（$40\times 20$，对数尺度）", fontsize=10.3)
    ax2.set_ylabel(r"正交性损失 $\|\hat{\mathbf{Q}}^\top \hat{\mathbf{Q}} - \mathbf{I}_n\|_2$（对数尺度）", fontsize=10.3)
    ax2.legend(loc="upper left", fontsize=8.1, framealpha=0.95)
    ax2.set_title("QR 分解三大算法正交稳定性实测：CGS 崩盘 vs Householder 磐石", fontsize=10.5, fontweight="bold", pad=8)

    fig.suptitle(r"第 14 章核心直觉（二）：Householder 镜面反射几何与 QR 分解数值稳定性大对决", fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch14_householder_and_qr_stability.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_projection_and_least_squares()
    plot_householder_and_qr_stability()
```

---

## 7. 本章小结与分级刻意练习

### 核心脉络与 4 条记忆锚点
1. **内积公理锁死全套几何结构**：共轭对称 + 线性 + 正定三条公理一举导出 **Cauchy-Schwarz 不等式**、三角不等式、勾股定理与**平行四边形法则**；在所有 $L_p$ 范数中唯有 $p = 2$ 通过平行四边形法则检验，能够由内积诱导（并靠极化恒等式用长度反推出内积）！
2. **正交投影 = 唯一最佳逼近 = 最小二乘**：有限维子空间 $W$ 将母空间垂直切成 $V = W \oplus W^\perp$；矩阵 $\mathbf{P}$ 为正交投影阵当且仅当 **$\mathbf{P}^2 = \mathbf{P}$ 且 $\mathbf{P}^* = \mathbf{P}$**；超定方程 $\mathbf{Ax} = \mathbf{b}$ 的最小二乘解等价于残差垂直列空间 $\mathbf{A}^*\mathbf{A}\hat{\mathbf{x}} = \mathbf{A}^*\mathbf{b}$，列满秩时借瘦 QR 分解直接化成上三角回代 $\hat{\mathbf{R}}\hat{\mathbf{x}} = \hat{\mathbf{Q}}^*\mathbf{b}$，彻底避开 $\mathbf{A}^*\mathbf{A}$ 的条件数平方灾难！
3. **正交/酉矩阵 = 刚体等距同构**：方阵 $\mathbf{Q}$ 保长度 $\iff$ 保内积 $\iff \mathbf{Q}^{-1} = \mathbf{Q}^*$；实正交阵 $\det(\mathbf{Q}) = \pm 1$ 严格区分为保定向旋转 $SO(n)$ 与镜面反射两类；务必警惕长方形半正交阵 $\hat{\mathbf{Q}}^\top\hat{\mathbf{Q}} = \mathbf{I}_n$ 但 $\hat{\mathbf{Q}}\hat{\mathbf{Q}}^\top \neq \mathbf{I}_m$！
4. **QR 分解的算法演进与稳定性天堑**：列满秩矩阵存在唯一对角全正的瘦 QR 分解；面对病态矩阵，经典 CGS 按 $O(\epsilon_{\text{mach}}\kappa^2)$ 崩盘、MGS 按 $O(\epsilon_{\text{mach}}\kappa)$ 漂移，唯有全程左乘保长刚体变换的 **Householder 反射（稠密首选，配合防抵消符号法则）** 与 **Givens 旋转（稀疏/流式首选）** 无条件稳守机器精度 $O(\epsilon_{\text{mach}})$！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题
1. **五大高频陷阱体检**（判断正误，假命题必须给出具体反例！）：
   - （a）在复内积空间 $\mathbb{C}^n$ 中，若 $\|\mathbf{u} + \mathbf{v}\|^2 = \|\mathbf{u}\|^2 + \|\mathbf{v}\|^2$，则必有 $\mathbf{u} \perp \mathbf{v}$；
   - （b）只要 $n \times n$ 实矩阵 $\mathbf{P}$ 满足幂等性 $\mathbf{P}^2 = \mathbf{P}$，$\mathbf{P}$ 就一定是到 $\mathcal{C}(\mathbf{P})$ 上的正交投影矩阵；
   - （c）若 $m \times n$ 实矩阵 $\hat{\mathbf{Q}}$（$m > n$）满足 $\hat{\mathbf{Q}}^\top\hat{\mathbf{Q}} = \mathbf{I}_n$，则必有 $\hat{\mathbf{Q}}\hat{\mathbf{Q}}^\top = \mathbf{I}_m$；
   - （d）任何 Householder 反射矩阵 $\mathbf{H} = \mathbf{I}_n - 2\frac{\mathbf{v}\mathbf{v}^\top}{\mathbf{v}^\top\mathbf{v}}$ 都属于特殊正交旋转群 $SO(n)$；
   - （e）对于任意秩亏矩阵 $\mathbf{A} \in \mathbb{R}^{m \times n}$（$\mathrm{rank}(\mathbf{A}) < n$）与任意 $\mathbf{b} \in \mathbb{R}^m$，正规方程 $\mathbf{A}^\top\mathbf{A}\hat{\mathbf{x}} = \mathbf{A}^\top\mathbf{b}$ 依然必定有解！
2. **一秒心算最小二乘的投影几何**：已知矩阵 $\mathbf{A} \in \mathbb{R}^{5 \times 3}$ 列满秩，其列空间正交投影矩阵为 $\mathbf{P}$。求 $\mathrm{tr}(\mathbf{P})$ 与 $\det(\mathbf{P})$ 的精确值！（*提示：利用标准正交基 $\mathbf{P} = \hat{\mathbf{Q}}\hat{\mathbf{Q}}^\top$ 与 Ch 11 迹循环不变性 $\mathrm{tr}(\mathbf{XY})=\mathrm{tr}(\mathbf{YX})$！*）

#### 🟡 计算与手推证明题
3. **投影矩阵的迹 = 投影子空间的维数**：
   设 $\mathbf{P} \in \mathbb{F}^{m \times m}$ 是到 $r$ 维子空间 $W \subseteq \mathbb{F}^m$ 的正交投影矩阵。证明：
   $$\mathrm{tr}(\mathbf{P}) = \mathrm{rank}(\mathbf{P}) = r$$
   并顺手证明：任意正交投影矩阵满足 $\|\mathbf{Pv}\|_2 \le \|\mathbf{v}\|_2$（即正交投影绝不放大向量长度，为第 17 章算子范数 $\|\mathbf{P}\|_2 = 1$ 铺路！）。
4. **Hadamard 行列式不等式（QR 分解 3 行封神证明！）**：
   设任意方阵 $\mathbf{A} = [\mathbf{a}_1, \dots, \mathbf{a}_n] \in \mathbb{R}^{n \times n}$。利用 QR 分解 $\mathbf{A} = \mathbf{QR}$ 证明经典的 **Hadamard 不等式**：
   $$|\det(\mathbf{A})| \le \prod_{k=1}^{n} \|\mathbf{a}_k\|_2$$
   并说明几何意义（各棱长固定时，长方体比任何斜平行六面体体积都大！）以及等号成立的充要条件！
5. **Givens 平面旋转手推 QR 分解**：
   对矩阵 $\mathbf{A} = \begin{bmatrix} 0 & 1 \\ 3 & 2 \\ 4 & 1 \end{bmatrix}$ 依次施用三次 Givens 平面旋转（先在 $(2, 3)$ 平面消去第 1 列第 3 行的 $4$，再在 $(1, 2)$ 平面把第 1 列主元旋上首行，最后在 $(2, 3)$ 平面消去第 2 列第 3 行非零元）手算出完整 QR 分解 $\mathbf{A} = \mathbf{QR}$！

#### 🔵 Python 探索与验证题
6. 打开 [`scripts/ch14_inner_product_orthogonality_qr.py`](../scripts/ch14_inner_product_orthogonality_qr.py)：
   - 构造正文提到的 $3 \times 2$ **Läuchli 矩阵** $\mathbf{A} = \begin{bmatrix}1 & 1 \\ \varepsilon & 0 \\ 0 & \varepsilon\end{bmatrix}$ 与右端项 $\mathbf{b} = (2, \varepsilon, \varepsilon)^\top$（显然真解精确为 $\mathbf{x}^* = (1, 1)^\top$！），让 $\varepsilon$ 从 $10^{-1}$ 递减到 $10^{-10}$，实测对比“显式解正规方程 $\mathbf{A}^\top\mathbf{A}\hat{\mathbf{x}} = \mathbf{A}^\top\mathbf{b}$”与“Householder QR 求解 $\hat{\mathbf{R}}\hat{\mathbf{x}} = \hat{\mathbf{Q}}^\top\mathbf{b}$”的解相对误差，亲眼见证正规方程在 $\varepsilon = 10^{-8}$ 附近的灾难性精度崩塌！
   - 在例题 14.3 的脚本代码里把多项式阶数拓展到 $n = 5$，用 SymPy 自动打印出前 6 个标准 Legendre 多项式 $P_0(x), \dots, P_5(x)$ 并绘制它们在 $[-1, 1]$ 上的图像！

---

<details>
<summary><strong>点击查看全部练习的分步参考解答（请先独立思考后再展开）</strong></summary>

#### 练习 1 解答
- **（a）假！** 在复内积空间 $\mathbb{C}^1$ 取 $u = 1,\; v = i$，有 $|1+i|^2 = 2 = |1|^2 + |i|^2$，但 $\langle 1, i\rangle = i \neq 0$，并不正交！
- **（b）假！** 反例：斜投影矩阵 $\mathbf{P} = \begin{bmatrix}1 & 1 \\ 0 & 0\end{bmatrix}$ 满足 $\mathbf{P}^2 = \mathbf{P}$，但 $\mathbf{P}^\top \neq \mathbf{P}$，不是正交投影！
- **（c）假！** 高瘦矩阵 $\hat{\mathbf{Q}} \in \mathbb{R}^{m \times n}$（$m > n$）满足 $\mathrm{rank}(\hat{\mathbf{Q}}\hat{\mathbf{Q}}^\top) \le n < m = \mathrm{rank}(\mathbf{I}_m)$，绝不可能等于 $\mathbf{I}_m$（如 $\hat{\mathbf{Q}} = (1, 0)^\top \implies \hat{\mathbf{Q}}\hat{\mathbf{Q}}^\top = \begin{bmatrix}1&0\\0&0\end{bmatrix} \neq \mathbf{I}_2$）！
- **（d）假！** 由定理 14.9，$\det(\mathbf{H}) = -1$，属于 $O(n)$ 但绝不属于要求 $\det = +1$ 的旋转群 $SO(n)$！
- **（e）真！** 因为投影向量 $P_{\mathcal{C}(\mathbf{A})}(\mathbf{b})$ 必然落在列空间 $\mathcal{C}(\mathbf{A})$ 内，必存在（至少一个）$\hat{\mathbf{x}}$ 满足 $\mathbf{A}\hat{\mathbf{x}} = P_{\mathcal{C}(\mathbf{A})}(\mathbf{b})$，从而必满足正规方程 $\mathbf{A}^\top\mathbf{A}\hat{\mathbf{x}} = \mathbf{A}^\top\mathbf{b}$！（秩亏仅导致解不唯一，绝不会无解！）

#### 练习 2 解答
设 $\hat{\mathbf{Q}} \in \mathbb{R}^{5 \times 3}$ 为列空间的一组标准正交基，则 $\mathbf{P} = \hat{\mathbf{Q}}\hat{\mathbf{Q}}^\top$。
- **迹**：由 Ch 11 迹循环不变性，$\mathrm{tr}(\mathbf{P}) = \mathrm{tr}(\hat{\mathbf{Q}}\hat{\mathbf{Q}}^\top) = \mathrm{tr}(\hat{\mathbf{Q}}^\top\hat{\mathbf{Q}}) = \mathrm{tr}(\mathbf{I}_3) = \mathbf{3}$！
- **行列式**：因 $\mathrm{rank}(\mathbf{P}) = 3 < 5$，$\mathbf{P}$ 奇异不可逆，故 $\det(\mathbf{P}) = \mathbf{0}$！

#### 练习 3 解答
取 $r$ 维子空间 $W$ 的标准正交基拼成 $\hat{\mathbf{Q}} \in \mathbb{F}^{m \times r}$（$\hat{\mathbf{Q}}^*\hat{\mathbf{Q}} = \mathbf{I}_r$），则 $\mathbf{P} = \hat{\mathbf{Q}}\hat{\mathbf{Q}}^*$。
1. $\mathrm{tr}(\mathbf{P}) = \mathrm{tr}(\hat{\mathbf{Q}}\hat{\mathbf{Q}}^*) = \mathrm{tr}(\hat{\mathbf{Q}}^*\hat{\mathbf{Q}}) = \mathrm{tr}(\mathbf{I}_r) = r$，且 $\mathrm{rank}(\mathbf{P}) = \dim\mathrm{im}(\mathbf{P}) = \dim W = r$！
2. 对任意 $\mathbf{v} \in \mathbb{F}^m$，因 $\mathbf{Pv} \perp (\mathbf{I}_m - \mathbf{P})\mathbf{v}$，由勾股定理立得：
   $$\|\mathbf{v}\|_2^2 = \|\mathbf{Pv}\|_2^2 + \|(\mathbf{I}_m - \mathbf{P})\mathbf{v}\|_2^2 \ge \|\mathbf{Pv}\|_2^2 \implies \|\mathbf{Pv}\|_2 \le \|\mathbf{v}\|_2 \qquad \blacksquare$$

#### 练习 4 解答
- 若 $\mathbf{A}$ 奇异不可逆，则 $|\det(\mathbf{A})| = 0 \le \prod_{k=1}^n \|\mathbf{a}_k\|_2$，显然成立（且等号成立 $\iff$ 至少有一列是零向量）；
- 若 $\mathbf{A}$ 可逆，作对角元全正的 QR 分解 $\mathbf{A} = \mathbf{QR}$（$\mathbf{Q} \in O(n),\; r_{kk} > 0$）。
  1. 一方面由 Ch 13 乘积法则与正交阵 $|\det\mathbf{Q}| = 1$：
     $$|\det(\mathbf{A})| = |\det(\mathbf{Q})|\cdot |\det(\mathbf{R})| = 1 \cdot \prod_{k=1}^{n} r_{kk}$$
  2. 另一方面，因正交矩阵 $\mathbf{Q}$ 保长度，对每一列 $\mathbf{a}_k = \mathbf{Q}\mathbf{r}_k$ 有：
     $$\|\mathbf{a}_k\|_2^2 = \|\mathbf{r}_k\|_2^2 = \sum_{j=1}^{k} r_{jk}^2 = r_{kk}^2 + \sum_{j=1}^{k-1} r_{jk}^2 \ge r_{kk}^2 \implies r_{kk} \le \|\mathbf{a}_k\|_2$$
  把这 $n$ 条非负不等式累乘，立证 **$|\det(\mathbf{A})| = \prod_{k=1}^n r_{kk} \le \prod_{k=1}^n \|\mathbf{a}_k\|_2$**！
  **等号充要条件**：对可逆阵，等号成立 $\iff$ 一切严格上三角元 $r_{jk} = 0$（$j < k$）$\iff \mathbf{R}$ 为对角阵 $\iff \mathbf{A}$ 的**全部 $n$ 列两两正交**（含奇异情形合写为：要么存在零列，要么全部列两两正交）！$\blacksquare$

#### 练习 5 解答
1. **第 1 次旋转（在 $(2, 3)$ 平面消去 $(3, 1)$ 处的 $4$）**：
   对第 $2, 3$ 行首元 $(3, 4)^\top$，模长 $r = 5$，$c_1 = \frac{3}{5},\; s_1 = \frac{4}{5}$，构造：
   $$\mathbf{G}_1 = \begin{bmatrix} 1 & 0 & 0 \\ 0 & 3/5 & 4/5 \\ 0 & -4/5 & 3/5 \end{bmatrix} \implies \mathbf{G}_1\mathbf{A} = \begin{bmatrix} 0 & 1 \\ 5 & 2 \\ 0 & -1 \end{bmatrix}$$
2. **第 2 次旋转（在 $(1, 2)$ 平面消去 $(2, 1)$ 处的 $5$）**：
   对第 $1, 2$ 行首元 $(0, 5)^\top$，模长 $r = 5$，$c_2 = 0,\; s_2 = 1$，构造：
   $$\mathbf{G}_2 = \begin{bmatrix} 0 & 1 & 0 \\ -1 & 0 & 0 \\ 0 & 0 & 1 \end{bmatrix} \implies \mathbf{R} = \mathbf{G}_2\mathbf{G}_1\mathbf{A} = \begin{bmatrix} 5 & 2 \\ 0 & -1 \\ 0 & -1 \end{bmatrix}$$
   *(注意第 2 列第 3 行还有 $-1$ 未消！再补第 3 次 $(2, 3)$ 平面旋转 $\mathbf{G}_3$ 将 $(-1, -1)^\top$ 旋至 $(\sqrt{2}, 0)^\top$！)*
   对第 $2, 3$ 行第二列元 $(-1, -1)^\top$，模长 $\sqrt{2}$，$c_3 = -\frac{1}{\sqrt{2}},\; s_3 = -\frac{1}{\sqrt{2}}$：
   $$\mathbf{G}_3 = \begin{bmatrix} 1 & 0 & 0 \\ 0 & -1/\sqrt{2} & -1/\sqrt{2} \\ 0 & 1/\sqrt{2} & -1/\sqrt{2} \end{bmatrix} \implies \mathbf{R} = \mathbf{G}_3\mathbf{G}_2\mathbf{G}_1\mathbf{A} = \begin{bmatrix} 5 & 2 \\ 0 & \sqrt{2} \\ 0 & 0 \end{bmatrix}$$
   最后把三次旋转逆序转置累乘得完整正交矩阵 $\mathbf{Q} = \mathbf{G}_1^\top \mathbf{G}_2^\top \mathbf{G}_3^\top = \begin{bmatrix} 0 & 1/\sqrt{2} & -1/\sqrt{2} \\ 3/5 & 4/(5\sqrt{2}) & 4/(5\sqrt{2}) \\ 4/5 & -3/(5\sqrt{2}) & -3/(5\sqrt{2}) \end{bmatrix}$！（*逐列检验 $\mathbf{QR} = \mathbf{A}$ 严丝合缝！*）$\blacksquare$

#### 练习 6 解答
在 Läuchli 矩阵实验中，当 $\varepsilon = 10^{-7}$ 时正规方程相对误差已飙升至 $\sim 10^{-2}$，到 $\varepsilon = 10^{-8}$ 时 `np.linalg.solve(A.T @ A, A.T @ b)` 直接抛出奇异矩阵报错或给出完全无意义的垃圾解（误差 $100\%$）；而 Householder QR 解 $\hat{\mathbf{R}}\hat{\mathbf{x}} = \hat{\mathbf{Q}}^\top\mathbf{b}$ 即使在 $\varepsilon = 10^{-10}$ 下依然维持 $\sim 10^{-6}$ 的高精度！

</details>
