# 第 12 章：线性方程组、高斯消元、LU 分解与四大子空间

> **第 3 卷 · 线性代数与矩阵论（3 / 9）**

---

## 1. 章节导读与知识坐标

- **前置依赖**：[第 10 章：向量空间、子空间、基与维数](./ch10_vector_spaces_subspaces_basis.md)（子空间、基扩充、直和 $U \oplus W$ 与仿射陪集 $\mathbf{x}_p + U$），以及 [第 11 章：线性映射、矩阵表示、基变换与对偶空间](./ch11_linear_maps_matrices_dual.md)（核 $\ker$、像 $\mathrm{im}$、秩-零化度定理、矩阵乘法的四种视角、对偶映射转置定理与零化子证明 $\mathrm{rank}(\mathbf{A}^\top) = \mathrm{rank}(\mathbf{A})$）。
- **本章核心问题**：
  1. 我们在中学就会用“加减消元法”解二元/三元方程组，但上升到任意 $m \times n$ 矩阵方程 $\mathbf{Ax} = \mathbf{b}$ 时：为什么无论按什么顺序做初等行变换，最终化出的**行最简形（RREF）**永远**唯一确定**？为什么行变换绝不改变行空间与零空间，却会**摧毁原来的列空间**？
  2. 为什么计算机解大型线性方程组几乎从不先求逆矩阵 $\mathbf{A}^{-1}$，而是将高斯消元沉淀为 **$\mathbf{PA} = \mathbf{LU}$ 三角分解**？为何反向连乘消元矩阵时，每步的消元乘数 $\ell_{ij}$ 会奇迹般“零串扰”直接落座在单位下三角矩阵 $\mathbf{L}$ 里？如果跳过**部分选主元**，一颗 $10^{-16}$ 的小主元怎样让求解结果瞬间 100% 崩盘？
  3. 任意一个长方形、甚至秩亏的 $m \times n$ 实矩阵 $\mathbf{A}$，究竟在输入空间 $\mathbb{R}^n$ 与输出空间 $\mathbb{R}^m$ 中雕刻出了哪四个相互正交、维度严密守恒的几何区域（**Gilbert Strang 四大基本子空间**）？为什么说 $\mathbf{A}$ 把行空间到列空间变成了一座严格可逆的双射桥？
- **本章知识清单**：
  - 三类**初等行变换**与可逆**初等矩阵**、行阶梯形（REF）与**行最简形（RREF）唯一性定理**；
  - **Rouché-Capelli 相容性定理**、解空间的仿射陪集结构 $\mathbf{x}_p + \ker(\mathbf{A})$、解的分类全景表、RREF 零空间特解基与 Gauss-Jordan 求逆证明；
  - 矩阵秩的**等价定义**、**秩分解 $\mathbf{A} = \mathbf{CR}_0$**，以及四大核心秩不等式（次可加性、乘积上界、**Sylvester 秩下界**、**Frobenius 三矩阵不等式**）与实/复 Gram 保秩律；
  - **LU 分解**（利用外积公式 3 行揭秘乘数零串扰落座奇迹）、无行交换 LU 存在条件、**部分选主元 PLU 分解（$\mathbf{PA} = \mathbf{LU}$）**的代数与浮点稳定性剖析及 $O(n^3)$ vs $O(n^2)$ 复杂度账本；
  - **线性代数基本定理（Strang 四大基本子空间）**：维数守恒、行空间 $\leftrightarrow$ 列空间双射核心、两组精确正交补直和分解（$\mathcal{C}(\mathbf{A}^\top)\perp\mathcal{N}(\mathbf{A})$ 与 $\mathcal{C}(\mathbf{A})\perp\mathcal{N}(\mathbf{A}^\top)$），以及 **Fredholm 择一定理**。

---

## 2. 从已知出发：把“方程组消元手艺”升格为“矩阵结构学”

你在初高中解过无数次二元、三元一次方程组：把第一行乘个倍数加到第二行消去 $x_1$，再往上回代求出未知数。看似只是机械的加减乘除，但在现代矩阵论的聚光灯下，每一记消元动作背后都藏着极其深刻的代数与几何结构：

1. **视角升级一（从“解几个数”到“看清整个解集合的几何形状”）**：
   对于 $\mathbf{Ax} = \mathbf{b}$，我们不仅关心“有没有解”，更关心所有解拼成的几何形状——它正是第 10 章刚学过的**仿射陪集 $\mathbf{x}_p + \ker(\mathbf{A})$**：拿一根特解箭头 $\mathbf{x}_p$ 把齐次零空间 $\ker(\mathbf{A})$ 整体平行平移过去！
2. **视角升级二（消元 = 左乘下三角矩阵，矩阵分解从此诞生！）**：
   回想第 11 章矩阵乘法**视角 3（行组合视角）**：对矩阵 $\mathbf{A}$ 做初等行变换，代数上等价于在 $\mathbf{A}$ **左边乘上一串可逆初等矩阵** $\mathbf{E}_k \cdots \mathbf{E}_1 \mathbf{A} = \mathbf{U}$！把这一串消元记录打包逆乘回右边，就得到了现代数值线代最核心的算法基石——**$\mathbf{PA} = \mathbf{LU}$ 分解**！
3. **视角升级三（一图统领整个线性代数）**：
   任意 $m \times n$ 矩阵 $\mathbf{A}$ 同时掌管着 $\mathbb{R}^n$ 与 $\mathbb{R}^m$ 里的**四大基本子空间**——行空间、零空间、列空间、左零空间。掌握了它们的维数、基底提取法与两组垂直正交关系，整部线性代数（从方程组可解性到第 14 章最小二乘投影、再到第 17 章 SVD）的脉络瞬间一通百通！

---

## 3. 核心直觉与几何图像

### 直觉 1：Strang 四大基本子空间 = 矩阵 $\mathbf{A}$ 的“全景 X 光片”
请看后文图 1 左图——这张图被公认为线性代数史上最具洞察力的结构图：
- **左侧输入世界 $\mathbb{R}^n$** 被严丝合缝地一刀切成两个**在原点呈 $90^\circ$ 垂直正交**的子空间：
  - 上半区是**行空间 $\mathcal{C}(\mathbf{A}^\top)$**（蓝色，$\dim = r$），它是真正干活的“有效信号区”；
  - 下半区是**零空间 $\mathcal{N}(\mathbf{A})$**（橙红，$\dim = n - r$），它是会被 $\mathbf{A}$ 彻底捏碎清零的“盲区”；
  - 任意输入向量 $\mathbf{x} \in \mathbb{R}^n$ 都可唯一垂直拆成 $\mathbf{x} = \mathbf{x}_r + \mathbf{x}_n$！
- **右侧输出世界 $\mathbb{R}^m$** 同样被严丝合缝地切成两个 **$90^\circ$ 垂直正交**的子空间：
  - 上半区是**列空间 $\mathcal{C}(\mathbf{A})$**（绿色，$\dim = r$），它是 $\mathbf{A}$ 所有可能输出覆盖的“可达区”；
  - 下半区是**左零空间 $\mathcal{N}(\mathbf{A}^\top)$**（紫色，$\dim = m - r$），它是 $\mathbf{A}$ 永远够不着、且垂直于所有列向量的“不可达残差区”！
- **矩阵 $\mathbf{A}$ 的真实动作**：先把盲区分量 $\mathbf{x}_n$ 直接压成右侧原点 $\mathbf{0}$，再把有效分量 $\mathbf{x}_r$ **一对一、无损双射**地映成目标 $\mathbf{b} = \mathbf{A}\mathbf{x}_r \in \mathcal{C}(\mathbf{A})$！
- 图 1 右图给出了一个 $\mathbb{R}^3$ 中的真实 3D 截面：蓝色行空间平面 $x + y - z = 0$ 与橙色零空间直线 $\mathcal{N}(\mathbf{A})$ 垂直相交；凡是落在高空绿色虚线（仿射解线 $\mathbf{x}_r + \mathcal{N}(\mathbf{A})$）上的无穷多个解 $\mathbf{x} = \mathbf{x}_r + \mathbf{x}_n$，经 $\mathbf{A}$ 映射后全部汇入同一个输出 $\mathbf{b}$！

### 直觉 2：为什么计算机不敢做“无选主元 LU”？（小主元引发的浮点雪崩）
在纸笔精确代数里，只要左上角主元 $\varepsilon \neq 0$（哪怕 $\varepsilon = 10^{-16}$），高斯消元就能继续往下算。但在 IEEE-754 双精度浮点世界里（仅有约 $16$ 位有效十进制数字），拿 $1/\varepsilon = 10^{16}$ 这么巨大的乘数去乘第一行再减到第二行，**原本第二行里稳稳当当的数字 $1$ 瞬间被 $10^{16}$ 的舍入尾数彻底吃光**！
观察后文图 2 左图：随着主元 $\varepsilon$ 从 $10^{-1}$ 缩小到 $10^{-17}$，无选主元 LU 的相对误差像断崖火箭一样一路飙升到 $100\%$（把真解 $(1, 1)^\top$ 错算成 $(0, 1)^\top$）；而只需多做一步**部分选主元（在当前列下方挑绝对值最大的元素换到主元行）**，所有乘数绝对值立被压死在 $|\ell_{ij}| \le 1$，误差曲线全程贴死在机器精度 $10^{-16}$！

---

## 4. 严谨定义、核心定理与无跳步推导

### 4.1 初等行变换、初等矩阵与 RREF 唯一性定理

**定义 12.1（初等行变换与初等矩阵，Elementary Row Operations & Matrices）**
对矩阵 $\mathbf{A} \in \mathbb{F}^{m \times n}$ 的三种**初等行变换**，代数上分别精确对应于在 $\mathbf{A}$ **左侧乘上一个可逆的 $m \times m$ 初等矩阵**（由第 11 章矩阵乘法视角 3——左乘即行组合——立得，且把该行变换直接施于单位阵 $\mathbf{I}_m$ 即得对应初等矩阵！）：

| 变换类型 | 行操作描述 | 对应初等矩阵（施于 $\mathbf{I}_m$） | 显式逆矩阵（一步撤回！） |
| :--- | :--- | :--- | :--- |
| **第一类（行交换）** | 交换第 $i$ 行与第 $j$ 行（$i \neq j$） | **置换矩阵** $\mathbf{P}_{ij}$ | $\mathbf{P}_{ij}^{-1} = \mathbf{P}_{ij}$（自身互逆！） |
| **第二类（倍乘行）** | 将第 $i$ 行同乘非零标量 $c \neq 0$ | **对角缩放阵** $\mathbf{D}_i(c)$ | $\mathbf{D}_i(c)^{-1} = \mathbf{D}_i(c^{-1})$ |
| **第三类（倍加消元）** | 将第 $j$ 行的 $c$ 倍加到第 $i$ 行（$i \neq j$） | $\mathbf{E}_{ij}(c) := \mathbf{I}_m + c\,\mathbf{e}_i\mathbf{e}_j^\top$ | $\mathbf{E}_{ij}(c)^{-1} = \mathbf{E}_{ij}(-c)$ |

*(核验第三类逆矩阵：$(\mathbf{I}_m + c\mathbf{e}_i\mathbf{e}_j^\top)(\mathbf{I}_m - c\mathbf{e}_i\mathbf{e}_j^\top) = \mathbf{I}_m - c^2 \mathbf{e}_i(\underbrace{\mathbf{e}_j^\top\mathbf{e}_i}_{=0,\; i\neq j})\mathbf{e}_j^\top = \mathbf{I}_m$！)*

若矩阵 $\mathbf{B}$ 可由 $\mathbf{A}$ 经有限次初等行变换得到——等价地，存在可逆矩阵 $\mathbf{M} \in \mathbb{F}^{m \times m}$（有限个初等矩阵之积）使 $\mathbf{B} = \mathbf{M}\mathbf{A}$——称 $\mathbf{A}$ 与 $\mathbf{B}$ **行等价（Row Equivalent）**。

---

**定义 12.2（行阶梯形 REF 与行最简形 RREF）**
矩阵 $\mathbf{R} \in \mathbb{F}^{m \times n}$ 称为**行阶梯形（Row Echelon Form, REF）**，如果：
1. 所有全零行（若有）全部沉在矩阵最底部；
2. 每个非零行的首个非零元素（称为**主元，Pivot**）所在列号，严格大于它上一行主元所在列号（呈“下楼梯”状，主元下方全为 $0$）。

如果在此基础上还满足以下两条，则称 $\mathbf{R}$ 为**行最简形（Reduced Row Echelon Form, RREF）**：
3. 每个主元都归一化等于 **$1$**；
4. 每个主元所在列（**主元列，Pivot Column**）中，**除该主元为 $1$ 外，上下其余元素全为 $0$**！

*(不难用有限步高斯-约旦消元算法将任意矩阵化为 RREF。但一个至关重要的问题是：如果两个人走不同的消元顺序，最后化出的 RREF 会不会长的不一样？下面用 8 行归纳法彻底封口！)*

**定理 12.1（行最简形 RREF 唯一性定理）**
任意矩阵 $\mathbf{A} \in \mathbb{F}^{m \times n}$ 行等价于**唯一**一个行最简形矩阵 $\mathbf{R} = \mathrm{rref}(\mathbf{A})$。

**完整无跳步证明（对列数 $n$ 数学归纳！）**：
先观察一条立即可验的不变性：若 $\mathbf{R} = \mathbf{M}\mathbf{A}$ 与 $\mathbf{S} = \mathbf{N}\mathbf{A}$（$\mathbf{M}, \mathbf{N}$ 可逆）都是 $\mathbf{A}$ 的 RREF，则两者拥有**完全相同的零空间**：$\mathbf{Rx} = \mathbf{0} \iff \mathbf{MAx} = \mathbf{0} \iff \mathbf{Ax} = \mathbf{0} \iff \mathbf{NAx} = \mathbf{0} \iff \mathbf{Sx} = \mathbf{0}$！
- **归纳基（$n = 1$）**：单列矩阵 $\mathbf{A} \in \mathbb{F}^{m \times 1}$ 要么全零（唯一 RREF 为 $\mathbf{0}$），要么非零（唯一 RREF 为 $\mathbf{e}_1 = (1, 0, \dots, 0)^\top$），结论成立！
- **归纳步（设对 $n - 1$ 列成立，证 $n$ 列）**：把 $\mathbf{A}, \mathbf{R}, \mathbf{S}$ 各自劈成前 $n - 1$ 列与第 $n$ 列：
  $$\mathbf{A} = [\mathbf{A}' \mid \mathbf{a}_n], \qquad \mathbf{R} = [\mathbf{R}' \mid \mathbf{r}_n], \qquad \mathbf{S} = [\mathbf{S}' \mid \mathbf{s}_n]$$
  注意：删去 RREF 的最后一列后剩下的 $\mathbf{R}', \mathbf{S}'$ 显然仍是 RREF，且仍满足 $\mathbf{R}' = \mathbf{M}\mathbf{A}'$ 与 $\mathbf{S}' = \mathbf{N}\mathbf{A}'$！由归纳假设，**前 $n - 1$ 列严格全等：$\mathbf{R}' = \mathbf{S}'$**！现只需证明第 $n$ 列满足 **$\mathbf{r}_n = \mathbf{s}_n$**：
  - **情形 1：第 $n$ 列在 $\mathbf{R}$ 中是自由列（非主元列）**。设 $\mathbf{R}'$ 有 $r$ 个主元列，下标为 $p_1 < \cdots < p_r$（它们分别是标准基向量 $\mathbf{e}_1, \dots, \mathbf{e}_r$！）。由于 $\mathbf{r}_n$ 仅在前 $r$ 行可能有非零元 $r_{1n}, \dots, r_{rn}$（第 $r+1$ 行及以下全零，否则第 $n$ 列就会出现新主元！），故 $\mathbf{r}_n = \sum_{i=1}^r r_{in}\,\mathbf{r}_{p_i}$！
    构造向量 $\mathbf{v} \in \mathbb{F}^n$：令 $v_{p_i} = r_{in}$，$v_n = -1$，其余分量全为 $0$。显然 $\mathbf{R}\mathbf{v} = \sum_{i=1}^r r_{in}\mathbf{r}_{p_i} - \mathbf{r}_n = \mathbf{0}$，即 $\mathbf{v} \in \ker(\mathbf{R}) = \ker(\mathbf{S})$！因此 $\mathbf{S}\mathbf{v} = \mathbf{0}$，展开立得：
    $$\mathbf{s}_n = \sum_{i=1}^{r} r_{in}\,\mathbf{s}_{p_i} \stackrel{\mathbf{S}' = \mathbf{R}'}{=} \sum_{i=1}^{r} r_{in}\,\mathbf{r}_{p_i} = \mathbf{r}_n$$
  - **情形 2：第 $n$ 列在 $\mathbf{R}$ 中是主元列**。则第 $n$ 列在 $\mathbf{S}$ 中也**必定是主元列**（否则对 $\mathbf{S}$ 套用情形 1 会反推出 $\mathbf{r}_n = \mathbf{s}_n$ 可被 $\mathbf{R}'$ 的列线性表出，与主元列在 $r+1$ 行为 $1$ 矛盾！）。因 $\mathbf{R}' = \mathbf{S}'$ 都有 $r$ 个非零行，按 RREF 定义，两者第 $n$ 列的新主元必须同时落在第 $r + 1$ 行取 $1$ 且其余全 $0$，即 **$\mathbf{r}_n = \mathbf{e}_{r+1} = \mathbf{s}_n$**！
  综合两种情形，必有 $\mathbf{R} = \mathbf{S}$！$\blacksquare$

> ⚠️ **必防高频大坑：初等行变换到底保什么、毁什么？**
> 设 $\mathbf{R} = \mathbf{M}\mathbf{A}$（$\mathbf{M}$ 可逆）：
> 1. **绝对不变**：**零空间 $\ker(\mathbf{R}) = \ker(\mathbf{A})$**、**行空间 $\mathcal{C}(\mathbf{R}^\top) = \mathcal{C}(\mathbf{A}^\top)$**（因 $\mathbf{R}$ 的行是 $\mathbf{A}$ 行的可逆线性组合！），以及**列之间的全部线性相关关系**（$\sum c_j \mathbf{a}_j = \mathbf{0} \iff \sum c_j \mathbf{r}_j = \mathbf{0}$）；
> 2. **彻底改变**：**列空间 $\mathcal{C}(\mathbf{R}) \neq \mathcal{C}(\mathbf{A})$**（例如 $\mathbf{A} = \begin{bmatrix}1&1\\2&2\end{bmatrix}$ 的列空间是直线 $y=2x$，其 RREF $\mathbf{R} = \begin{bmatrix}1&1\\0&0\end{bmatrix}$ 的列空间却变成了 $x$ 轴 $y=0$！）以及**左零空间 $\mathcal{N}(\mathbf{R}^\top) \neq \mathcal{N}(\mathbf{A}^\top)$**！
> **黄金铁律**：要求 $\mathbf{A}$ 的列空间 $\mathcal{C}(\mathbf{A})$ 的基，**必须先在 $\mathbf{R}$ 里认出主元列位置，再回原矩阵 $\mathbf{A}$ 中去摘取对应位置的原始列向量**，绝不能直接拿 $\mathbf{R}$ 的列冒充！

---

### 4.2 线性方程组 $\mathbf{Ax} = \mathbf{b}$ 的解空间结构与 Gauss-Jordan 求逆

**定理 12.2（Rouché-Capelli 相容性定理与解集仿射结构）**
设 $\mathbf{A} \in \mathbb{F}^{m \times n},\; \mathbf{b} \in \mathbb{F}^m$，增广矩阵记作 $[\mathbf{A} \mid \mathbf{b}] \in \mathbb{F}^{m \times (n+1)}$。
1. **相容性（有解）充要条件**：
   $$\mathbf{Ax} = \mathbf{b}\text{ 有解} \iff \mathbf{b} \in \mathcal{C}(\mathbf{A}) \iff \mathrm{rank}(\mathbf{A}) = \mathrm{rank}\bigl([\mathbf{A} \mid \mathbf{b}]\bigr)$$
   *(实操判据：化增广阵 $[\mathbf{A} \mid \mathbf{b}]$ 为行阶梯形时，**不出现**形如 $[0, \dots, 0 \mid d]$（$d \neq 0$）的矛盾行！)*
2. **解空间的仿射陪集结构（对接第 10 章！）**：若 $\mathbf{x}_p$ 是 $\mathbf{Ax} = \mathbf{b}$ 的任意一个**特解**（即 $\mathbf{Ax}_p = \mathbf{b}$），则方程组的全部解构成仿射陪集：
   $$\mathcal{S} = \mathbf{x}_p + \ker(\mathbf{A}) = \bigl\{\mathbf{x}_p + \mathbf{x}_h : \mathbf{x}_h \in \ker(\mathbf{A})\bigr\}$$
   *3 行证明*：若 $\mathbf{x} = \mathbf{x}_p + \mathbf{x}_h$（$\mathbf{Ax}_h = \mathbf{0}$），则 $\mathbf{Ax} = \mathbf{Ax}_p + \mathbf{Ax}_h = \mathbf{b} + \mathbf{0} = \mathbf{b}$；反之若 $\mathbf{Ax} = \mathbf{b}$，令 $\mathbf{x}_h := \mathbf{x} - \mathbf{x}_p$，则 $\mathbf{Ax}_h = \mathbf{Ax} - \mathbf{Ax}_p = \mathbf{b} - \mathbf{b} = \mathbf{0} \implies \mathbf{x}_h \in \ker(\mathbf{A})$！$\blacksquare$

#### 线性方程组 $\mathbf{Ax} = \mathbf{b}$（$m \times n$，秩 $r$）解的全景分类表

| 矩阵秩结构 | 几何身份 | 对给定 $\mathbf{b} \in \mathbb{F}^m$ 解的个数 | $\ker(\mathbf{A})$ 维数 |
| :--- | :--- | :--- | :---: |
| **$r = m = n$（满秩方阵）** | 双射同构，可逆阵 | 对**任意** $\mathbf{b}$ 均有**唯一解** $\mathbf{x} = \mathbf{A}^{-1}\mathbf{b}$ | $0$ |
| **$r = n < m$（瘦高列满秩）** | 单射非满射（超定系统） | **零解或唯一解**（仅当 $\mathbf{b} \in \mathcal{C}(\mathbf{A})$ 有唯一解） | $0$ |
| **$r = m < n$（矮胖行满秩）** | 满射非单射（欠定系统） | 对**任意** $\mathbf{b}$ 均有**无穷多解**（构成 $n - m$ 维仿射空间） | $n - m > 0$ |
| **$r < m$ 且 $r < n$（双亏阵）** | 既非单射又非满射 | **零解或无穷多解**（有解时构成 $n - r$ 维仿射空间） | $n - r > 0$ |

#### 从 RREF 一秒读出 $\ker(\mathbf{A})$ 的基（特解基构造法）与 Gauss-Jordan 求逆
- **零空间特解基**：设 $\mathbf{R} = \mathrm{rref}(\mathbf{A})$ 有 $r$ 个主元变量和 $n - r$ 个自由变量。依次让**某一个自由变量等于 $1$、其余 $n - r - 1$ 个自由变量全等于 $0$**，代入 $\mathbf{Rx} = \mathbf{0}$ 立即读出所有主元变量的值，得到 $n - r$ 个向量 $\mathbf{s}_1, \dots, \mathbf{s}_{n-r} \in \ker(\mathbf{A})$。
  - 因为它们在 $n - r$ 个自由变量位置上恰好拼成单位阵 $\mathbf{I}_{n-r}$，故天然**线性无关**；又由秩-零化度定理 $\dim\ker(\mathbf{A}) = n - r$，由第 10 章满维数判别推论，它们必是 $\ker(\mathbf{A})$ 的一组基！
- **Gauss-Jordan 求逆原理**：方阵 $\mathbf{A} \in \mathbb{F}^{n \times n}$ 可逆 $\iff \mathrm{rref}(\mathbf{A}) = \mathbf{I}_n$！把增广块矩阵 $[\mathbf{A} \mid \mathbf{I}_n]$ 做初等行变换（等价于整体左乘可逆阵 $\mathbf{M}$）化为 $[\mathbf{I}_n \mid \mathbf{M}]$：因为 $\mathbf{MA} = \mathbf{I}_n$，方阵单侧逆即双侧逆（Ch 11 同维单满等价！），故右半块精准等于 **$\mathbf{M} = \mathbf{A}^{-1}$**！

---

### 4.3 矩阵秩的等价定义、秩分解与四大核心秩不等式

**定理 12.3（矩阵秩的等价刻画与秩分解定理 $\mathbf{A} = \mathbf{CR}$）**
对任意非零矩阵 $\mathbf{A} \in \mathbb{F}^{m \times n}$，以下四个正整数**严格相等**，统称为 $\mathbf{A}$ 的**秩（Rank）** $\mathrm{rank}(\mathbf{A}) = r$：
1. **列秩**：列空间维数 $\dim\mathcal{C}(\mathbf{A})$；
2. **行秩**：行空间维数 $\dim\mathcal{C}(\mathbf{A}^\top)$；
3. **主元个数**：行最简形 $\mathrm{rref}(\mathbf{A})$ 中非零行（主元）的个数；
4. **外积最小分解项数**：把 $\mathbf{A}$ 写成有限个秩-1 外积矩阵之和 $\mathbf{A} = \sum_{k=1}^s \mathbf{u}_k \mathbf{v}_k^\top$ 所需的**最小项数 $s$**！
   *(预告：第 13 章严格建立行列式之后，还将补齐第 5 个等价定义——非零子式的最高阶数！)*

并且 $\mathbf{A}$ 必可做**满秩分解（Full-Rank Factorization / CR 分解）**：
$$\mathbf{A} = \mathbf{C}\,\mathbf{R}_0 \qquad \bigl(\mathbf{C} \in \mathbb{F}^{m \times r}\text{ 列满秩},\;\; \mathbf{R}_0 \in \mathbb{F}^{r \times n}\text{ 行满秩}\bigr)$$

**完整无跳步证明**：
设 $\mathbf{R} = \mathrm{rref}(\mathbf{A})$ 共有 $r$ 个主元列（下标 $p_1 < \cdots < p_r$）。
1. **构造 $\mathbf{A} = \mathbf{C}\mathbf{R}_0$**：取原矩阵 $\mathbf{A}$ 的那 $r$ 个主元列拼成 $\mathbf{C} \in \mathbb{F}^{m \times r}$，取 $\mathbf{R}$ 的前 $r$ 个非零行拼成 $\mathbf{R}_0 \in \mathbb{F}^{r \times n}$！
   检验第 $j$ 列：在 $\mathbf{R}$ 中，第 $j$ 列等于前 $r$ 个主元列以 $\mathbf{R}_0$ 第 $j$ 列元素为系数的线性组合（因为 $\mathbf{R}$ 的主元列就是 $\mathbf{e}_1, \dots, \mathbf{e}_r$！）。又因为初等行变换完美保持列之间的线性关系，故原矩阵 $\mathbf{A}$ 的第 $j$ 列也必然等于 $\mathbf{C}$ 的各列以 $\mathbf{R}_0$ 第 $j$ 列为系数的线性组合——这按 Ch 11 视角 2 正是 **$\mathbf{A} = \mathbf{C}\mathbf{R}_0$**！
2. **一举打通 (1)=(2)=(3)**：
   - $\mathbf{C}$ 的 $r$ 列线性无关（与 $\mathbf{R}$ 的 $r$ 个主元列同线性关系）且由 $\mathbf{A} = \mathbf{C}\mathbf{R}_0$ 知 $\mathbf{A}$ 的每一列都是 $\mathbf{C}$ 列的线性组合，故 $\mathbf{C}$ 是 $\mathcal{C}(\mathbf{A})$ 的基 $\implies$ **列秩 $= r$**！
   - $\mathbf{R}_0$ 的 $r$ 行在主元位置上拼成 $\mathbf{I}_r$ 故线性无关，且由行等价知其张成 $\mathcal{C}(\mathbf{A}^\top)$，故 **行秩 $= r$**！（这给了 Ch 11 练习 2 对偶证明之外的第二条构造性证明！）
3. **证 (4) 最小外积项数 $= r$**：由 $\mathbf{A} = \mathbf{C}\mathbf{R}_0$ 施用 Ch 11 **视角 4（外积求和）**，立得 $\mathbf{A} = \sum_{k=1}^r \mathbf{c}_k \tilde{\mathbf{r}}_k^\top$ 是 $r$ 个秩-1 矩阵之和，故最小项数 $s \le r$！反之，若 $\mathbf{A} = \sum_{k=1}^s \mathbf{u}_k \mathbf{v}_k^\top$，则对任意 $\mathbf{x}$ 有 $\mathbf{Ax} = \sum_{k=1}^s (\mathbf{v}_k^\top\mathbf{x})\mathbf{u}_k \in \mathrm{span}(\mathbf{u}_1, \dots, \mathbf{u}_s)$，故 $r = \dim\mathcal{C}(\mathbf{A}) \le s$！合得 $s = r$！$\blacksquare$

---

**定理 12.4（四大核心秩不等式与实/复 Gram 保秩律——全套零跳步证明！）**
在阅读矩阵论、数理统计与优化论文时，以下五条秩定理几乎是高频标配：
1. **秩的次可加性（三角不等式）**：对同形矩阵 $\mathbf{A}, \mathbf{B} \in \mathbb{F}^{m \times n}$，
   $$\mathrm{rank}(\mathbf{A} + \mathbf{B}) \le \mathrm{rank}(\mathbf{A}) + \mathrm{rank}(\mathbf{B})$$
2. **乘积秩上界**：对 $\mathbf{A} \in \mathbb{F}^{m \times k},\; \mathbf{B} \in \mathbb{F}^{k \times n}$，
   $$\mathrm{rank}(\mathbf{AB}) \le \min\bigl(\mathrm{rank}(\mathbf{A}),\; \mathrm{rank}(\mathbf{B})\bigr)$$
3. **Sylvester 秩不等式（乘积秩下界！）**：对 $\mathbf{A} \in \mathbb{F}^{m \times k},\; \mathbf{B} \in \mathbb{F}^{k \times n}$，
   $$\mathrm{rank}(\mathbf{A}) + \mathrm{rank}(\mathbf{B}) - k \le \mathrm{rank}(\mathbf{AB})$$
4. **Frobenius 秩不等式（三矩阵链式不等式！）**：对 $\mathbf{A} \in \mathbb{F}^{m \times p},\; \mathbf{B} \in \mathbb{F}^{p \times q},\; \mathbf{C} \in \mathbb{F}^{q \times n}$，
   $$\mathrm{rank}(\mathbf{AB}) + \mathrm{rank}(\mathbf{BC}) \le \mathrm{rank}(\mathbf{B}) + \mathrm{rank}(\mathbf{ABC})$$
5. **实/复 Gram 矩阵保秩律**：对任意实矩阵 $\mathbf{A} \in \mathbb{R}^{m \times n}$，有 $\ker(\mathbf{A}^\top\mathbf{A}) = \ker(\mathbf{A})$ 且 $\mathrm{rank}(\mathbf{A}^\top\mathbf{A}) = \mathrm{rank}(\mathbf{A}\mathbf{A}^\top) = \mathrm{rank}(\mathbf{A})$；**对复矩阵 $\mathbf{A} \in \mathbb{C}^{m \times n}$，必须换用共轭转置 $\mathbf{A}^*$**：$\mathrm{rank}(\mathbf{A}^*\mathbf{A}) = \mathrm{rank}(\mathbf{A}\mathbf{A}^*) = \mathrm{rank}(\mathbf{A})$！

**完整无跳步证明（全部只需秩-零化度定理，干净到极致！）**：
1. **证（1）**：对任意 $\mathbf{x} \in \mathbb{F}^n$，$(\mathbf{A}+\mathbf{B})\mathbf{x} = \mathbf{Ax} + \mathbf{Bx} \in \mathcal{C}(\mathbf{A}) + \mathcal{C}(\mathbf{B})$，故 $\mathcal{C}(\mathbf{A}+\mathbf{B}) \subseteq \mathcal{C}(\mathbf{A}) + \mathcal{C}(\mathbf{B})$。由 Ch 10 Grassmann 公式立得 $\mathrm{rank}(\mathbf{A}+\mathbf{B}) \le \dim\mathcal{C}(\mathbf{A}) + \dim\mathcal{C}(\mathbf{B}) - \dim(\mathcal{C}(\mathbf{A})\cap\mathcal{C}(\mathbf{B})) \le \mathrm{rank}(\mathbf{A}) + \mathrm{rank}(\mathbf{B})$！
2. **证（2）**：已在 Ch 11 练习 1（b）严证。
3. **证（3）（Sylvester 不等式）**：将左乘 $\mathbf{A}$ 限制在子空间 $\mathrm{im}(\mathbf{B}) \subseteq \mathbb{F}^k$ 上，定义线性映射 $T : \mathrm{im}(\mathbf{B}) \to \mathbb{F}^m,\; \mathbf{y} \mapsto \mathbf{A}\mathbf{y}$。
   - 显然 $\mathrm{im}(T) = \mathrm{im}(\mathbf{AB})$，故 $\dim\mathrm{im}(T) = \mathrm{rank}(\mathbf{AB})$；
   - 核空间 $\ker(T) = \ker(\mathbf{A}) \cap \mathrm{im}(\mathbf{B}) \subseteq \ker(\mathbf{A})$，故 $\dim\ker(T) \le \dim\ker(\mathbf{A}) = k - \mathrm{rank}(\mathbf{A})$！
   对 $T$ 套用 Ch 11 **秩-零化度定理**：
   $$\mathrm{rank}(\mathbf{AB}) = \dim\mathrm{im}(T) = \dim\mathrm{im}(\mathbf{B}) - \dim\ker(T) \ge \mathrm{rank}(\mathbf{B}) - \bigl(k - \mathrm{rank}(\mathbf{A})\bigr) = \mathrm{rank}(\mathbf{A}) + \mathrm{rank}(\mathbf{B}) - k$$
4. **证（4）（Frobenius 不等式）**：同样考虑左乘 $\mathbf{A}$ 在两个嵌套子空间 $\mathrm{im}(\mathbf{BC}) \subseteq \mathrm{im}(\mathbf{B}) \subseteq \mathbb{F}^p$ 上的限制映射：
   $$S : \mathrm{im}(\mathbf{B}) \to \mathrm{im}(\mathbf{AB}), \qquad S_0 : \mathrm{im}(\mathbf{BC}) \to \mathrm{im}(\mathbf{ABC})$$
   因定义域满足 $\mathrm{im}(\mathbf{BC}) \subseteq \mathrm{im}(\mathbf{B})$，核空间必然同步嵌套：
   $$\ker(S_0) = \ker(\mathbf{A}) \cap \mathrm{im}(\mathbf{BC}) \;\subseteq\; \ker(\mathbf{A}) \cap \mathrm{im}(\mathbf{B}) = \ker(S)$$
   因此 $\dim\ker(S_0) \le \dim\ker(S)$！对 $S_0$ 与 $S$ 分别套用秩-零化度定理代入两端：
   $$\mathrm{rank}(\mathbf{BC}) - \mathrm{rank}(\mathbf{ABC}) = \dim\ker(S_0) \le \dim\ker(S) = \mathrm{rank}(\mathbf{B}) - \mathrm{rank}(\mathbf{AB})$$
   移项即证 **$\mathrm{rank}(\mathbf{AB}) + \mathrm{rank}(\mathbf{BC}) \le \mathrm{rank}(\mathbf{B}) + \mathrm{rank}(\mathbf{ABC})$**！（*注：取 $\mathbf{B} = \mathbf{I}_k$ 立刻退化回 Sylvester 不等式！*）
5. **证（5）（Gram 保秩律）**：显然 $\ker(\mathbf{A}) \subseteq \ker(\mathbf{A}^*\mathbf{A})$。反之，若 $\mathbf{A}^*\mathbf{A}\mathbf{x} = \mathbf{0}$，两边左乘 $\mathbf{x}^*$ 得：
   $$0 = \mathbf{x}^*\mathbf{A}^*\mathbf{A}\mathbf{x} = (\mathbf{Ax})^*(\mathbf{Ax}) = \sum_{i=1}^{m} |(\mathbf{Ax})_i|^2 \implies \forall i,\; (\mathbf{Ax})_i = 0 \implies \mathbf{Ax} = \mathbf{0}$$
   故 $\ker(\mathbf{A}^*\mathbf{A}) = \ker(\mathbf{A})$！由秩-零化度定理，立得 $\mathrm{rank}(\mathbf{A}^*\mathbf{A}) = n - \dim\ker(\mathbf{A}^*\mathbf{A}) = n - \dim\ker(\mathbf{A}) = \mathrm{rank}(\mathbf{A})$！将 $\mathbf{A}$ 换成 $\mathbf{A}^*$ 即得 $\mathrm{rank}(\mathbf{A}\mathbf{A}^*) = \mathrm{rank}(\mathbf{A}^*) = \mathrm{rank}(\mathbf{A})$！$\blacksquare$

> ⚠️ **复矩阵陷阱反例**：对于复矩阵，千万别把实数的 $\mathrm{rank}(\mathbf{A}^\top\mathbf{A}) = \mathrm{rank}(\mathbf{A})$ 照搬过去！取 $2 \times 1$ 复列向量 $\mathbf{A} = \begin{bmatrix}1 \\ i\end{bmatrix}$（显然 $\mathrm{rank}(\mathbf{A}) = 1$），用普通转置算出 $\mathbf{A}^\top\mathbf{A} = [1^2 + i^2] = [0]$，**秩竟坍缩成了 $0$**！而换用共轭转置 $\mathbf{A}^* = \begin{bmatrix}1 & -i\end{bmatrix}$，算出 $\mathbf{A}^*\mathbf{A} = [1 + 1] = [2]$，秩完好保持为 $1$！

---

### 4.4 高斯消元的矩阵化身：LU 分解与部分选主元（PLU）

把高斯消元的前向消元步骤写成矩阵乘法，就诞生了科学计算中解线性方程组的第一号核心分解——**LU 分解**。

**定理 12.5（LU 分解与乘数零串扰落座奇迹）**
设方阵 $\mathbf{A} \in \mathbb{F}^{n \times n}$ 在前向高斯消元过程中**无需行交换**即可消为上三角矩阵 $\mathbf{U} \in \mathbb{F}^{n \times n}$（每步主元 $u_{kk} \neq 0$）。记第 $k$ 步把第 $k$ 行下方元素清零所用的消元乘数为 $\ell_{ik} := a_{ik}^{(k)} / u_{kk}$（$i = k + 1, \dots, n$）。则：
1. $\mathbf{A}$ 可精确分解为 **$\mathbf{A} = \mathbf{L}\mathbf{U}$**，其中 $\mathbf{L}$ 是主对角线全为 $1$ 的**单位下三角矩阵（Unit Lower Triangular Matrix）**；
2. **乘数零串扰奇迹**：$\mathbf{L}$ 的严格下三角 $(i, k)$ 位置元素**恰好就是第 $k$ 步消元的原始乘数 $\ell_{ik}$**，完全不出现任何二次交叉相乘项！
3. **唯一性**：若 $\mathbf{A}$ 可逆且存在上述 $\mathbf{A} = \mathbf{LU}$ 分解，则单位下三角阵 $\mathbf{L}$ 与上三角阵 $\mathbf{U}$ **唯一确定**！

**完整无跳步证明（用 Ch 11 外积记号 4 行揭秘零串扰奇迹！）**：
1. 第 $k$ 步消元（$k = 1, \dots, n - 1$）一次性将第 $k$ 列主元下方的所有行 $i > k$ 分别减去第 $k$ 行的 $\ell_{ik}$ 倍。定义**乘数列向量**：
   $$\mathbf{m}_k := \bigl(\underbrace{0, \dots, 0}_{k\text{ 个}},\; \ell_{k+1, k},\; \ell_{k+2, k},\; \dots,\; \ell_{n, k}\bigr)^\top \in \mathbb{F}^n$$
   则第 $k$ 步消元矩阵恰为 **$\mathbf{M}_k := \mathbf{I}_n - \mathbf{m}_k \mathbf{e}_k^\top$**！
   因为 $\mathbf{m}_k$ 在第 $k$ 位为 $0$，有 $\mathbf{e}_k^\top \mathbf{m}_k = 0$，于是 1 行立得其显式逆矩阵：
   $$(\mathbf{I}_n - \mathbf{m}_k \mathbf{e}_k^\top)(\mathbf{I}_n + \mathbf{m}_k \mathbf{e}_k^\top) = \mathbf{I}_n - \mathbf{m}_k (\underbrace{\mathbf{e}_k^\top \mathbf{m}_k}_{=\,0})\mathbf{e}_k^\top = \mathbf{I}_n \implies \mathbf{M}_k^{-1} = \mathbf{I}_n + \mathbf{m}_k \mathbf{e}_k^\top$$
2. 完整前向消元即 $\mathbf{M}_{n-1}\cdots\mathbf{M}_2\mathbf{M}_1\mathbf{A} = \mathbf{U}$，两边按逆序左乘逆矩阵得 $\mathbf{A} = \mathbf{L}\mathbf{U}$，其中：
   $$\mathbf{L} := \mathbf{M}_1^{-1}\mathbf{M}_2^{-1}\cdots\mathbf{M}_{n-1}^{-1} = (\mathbf{I}_n + \mathbf{m}_1\mathbf{e}_1^\top)(\mathbf{I}_n + \mathbf{m}_2\mathbf{e}_2^\top)\cdots(\mathbf{I}_n + \mathbf{m}_{n-1}\mathbf{e}_{n-1}^\top)$$
3. **奇迹揭晓！** 凡下标满足 **$j < k$**，由于 $\mathbf{m}_k$ 的前 $k$ 个分量全为 $0$，必然有 **$\mathbf{e}_j^\top \mathbf{m}_k = 0$**！因此乘开上式时，**所有二次及更高次交叉项全部恒等于零**！归纳展开立刻得到：
   $$\mathbf{L} = \mathbf{I}_n + \sum_{k=1}^{n-1} \mathbf{m}_k \mathbf{e}_k^\top = \begin{bmatrix} 1 & 0 & 0 & \cdots & 0 \\ \ell_{21} & 1 & 0 & \cdots & 0 \\ \ell_{31} & \ell_{32} & 1 & \cdots & 0 \\ \vdots & \vdots & \ddots & \ddots & \vdots \\ \ell_{n1} & \ell_{n2} & \cdots & \ell_{n,n-1} & 1 \end{bmatrix}$$
   *(反观正向乘积 $\mathbf{M}_2\mathbf{M}_1$：因 $\mathbf{e}_2^\top\mathbf{m}_1 = \ell_{21} \neq 0$，正向乘积左下角会出现恼人的交叉项 $+\ell_{32}\ell_{21}$！只有反向还原出的 $\mathbf{L}$ 才能奇迹般零串扰！)*
4. **证唯一性**：若可逆阵 $\mathbf{A} = \mathbf{L}_1\mathbf{U}_1 = \mathbf{L}_2\mathbf{U}_2$，则 $\mathbf{L}_1, \mathbf{L}_2, \mathbf{U}_1, \mathbf{U}_2$ 皆可逆，移项得：
   $$\mathbf{L}_2^{-1}\mathbf{L}_1 = \mathbf{U}_2\mathbf{U}_1^{-1}$$
   左侧是两个单位下三角阵之积（仍为**单位下三角阵**！），右侧是两个上三角阵之积（仍为**上三角阵**！）。一个既是单位下三角又是上三角的矩阵，只能是单位阵 **$\mathbf{I}_n$**！故 $\mathbf{L}_1 = \mathbf{L}_2$ 且 $\mathbf{U}_1 = \mathbf{U}_2$！$\blacksquare$

---

#### 部分选主元（PLU 分解）：$\mathbf{P}\mathbf{A} = \mathbf{L}\mathbf{U}$

并非所有可逆矩阵都能不做行交换就分解为 $\mathbf{A} = \mathbf{LU}$！最简单的反例是置换矩阵 $\mathbf{A} = \begin{bmatrix}0 & 1 \\ 1 & 0\end{bmatrix}$（左上角首元为 $0$，根本没法做除法！）。即使首元不是精确的 $0$，而是一个极小数 $\varepsilon = 10^{-16}$（如后文图 2 左图），不做行交换也会因大乘数 $1/\varepsilon$ 触发浮点灾难性抵消！

**解决方案——部分选主元（Partial Pivoting）**：在第 $k$ 步消元前，扫描第 $k$ 列当前行及下方所有元素 $|a_{kk}^{(k)}|, \dots, |a_{nk}^{(k)}|$，挑选**绝对值最大**的那一行与第 $k$ 行互换（对应左乘置换矩阵 $\mathbf{P}_k$），保证所有消元乘数满足 **$|\ell_{ik}| \le 1$**！
可以严格证明（每次行交换 $\mathbf{P}_k$ 都可顺着乘数向量向下“透传”到最左侧汇总成总置换矩阵 $\mathbf{P} = \mathbf{P}_{n-1}\cdots\mathbf{P}_1$！）：
- **定理（PLU 普遍存在定理）**：**任何**方阵 $\mathbf{A} \in \mathbb{F}^{n \times n}$（甚至长方形矩阵！）都存在置换矩阵 $\mathbf{P}$、单位下三角矩阵 $\mathbf{L}$（且 $|\ell_{ij}| \le 1$）与上三角矩阵 $\mathbf{U}$，使得：
  $$\mathbf{P}\mathbf{A} = \mathbf{L}\mathbf{U}$$
- **两步极速求解与复杂度账本**：一旦花约 $\frac{2}{3}n^3$ 次浮点运算做好 $\mathbf{PA} = \mathbf{LU}$，解 $\mathbf{Ax} = \mathbf{b} \iff \mathbf{LUx} = \mathbf{Pb}$ 彻底拆成两步毫无难度的三角求解：
  1. **前向代换（Forward Substitution）**：解下三角方程 $\mathbf{Ly} = \mathbf{Pb}$（仅需 $n^2$ 次浮点运算）；
  2. **反向回代（Back Substitution）**：解上三角方程 $\mathbf{Ux} = \mathbf{y}$（仅需 $n^2$ 次浮点运算）！
  若对同一个系数矩阵 $\mathbf{A}$ 反复求解 $K$ 个不同右端项 $\mathbf{b}^{(1)}, \dots, \mathbf{b}^{(K)}$，只需分解**一次** $\frac{2}{3}n^3$，后续每个右端项仅需 $2n^2$，远胜反复求逆！

---

### 4.5 线性代数基本定理：Strang 四大基本子空间及其正交关系

为了在 $\mathbb{R}^d$ 中精确刻画“垂直”，我们先引入标准**欧氏点积（Dot Product）**：对 $\mathbf{u}, \mathbf{v} \in \mathbb{R}^d$，定义 $\mathbf{u}^\top\mathbf{v} := \sum_{i=1}^d u_i v_i$（更一般的抽象实/复内积空间将在第 14 章全面展开！）。
- 若 $\mathbf{u}^\top\mathbf{v} = 0$，称 $\mathbf{u}$ 与 $\mathbf{v}$ **正交（Orthogonal）**，记作 $\mathbf{u} \perp \mathbf{v}$；
- 对任意子空间 $S \subseteq \mathbb{R}^d$，定义其**正交补（Orthogonal Complement）**为与 $S$ 中所有向量都垂直的向量集合：
  $$S^\perp := \bigl\{\mathbf{x} \in \mathbb{R}^d : \forall \mathbf{s} \in S,\; \mathbf{x}^\top\mathbf{s} = 0\bigr\}$$
  （易验 $S^\perp$ 是子空间，且 $S \cap S^\perp = \{\mathbf{0}\}$：若 $\mathbf{x} \in S \cap S^\perp$，则 $\mathbf{x}^\top\mathbf{x} = \sum x_i^2 = 0 \implies \mathbf{x} = \mathbf{0}$！）

现在，请迎接本卷前半程的集大成巅峰——**线性代数基本定理（The Fundamental Theorem of Linear Algebra）**！

**定理 12.6（线性代数基本定理：四大基本子空间的维数、双射核心与正交补）**
设 $\mathbf{A} \in \mathbb{R}^{m \times n}$ 为任意秩为 $r$ 的实矩阵，记其**四大基本子空间**为：

| 空间名称 | 标准记号 | 所在母空间 | 精确维数 | 基底提取法（基于 $\mathbf{R} = \mathrm{rref}(\mathbf{A})$） |
| :--- | :---: | :---: | :---: | :--- |
| **行空间** | $\mathcal{C}(\mathbf{A}^\top) = \mathrm{im}(\mathbf{A}^\top)$ | $\mathbb{R}^n$ | $r$ | $\mathbf{R}$ 的前 $r$ 个非零行（转成列向量） |
| **零空间** | $\mathcal{N}(\mathbf{A}) = \ker(\mathbf{A})$ | $\mathbb{R}^n$ | $n - r$ | $\mathbf{Rx} = \mathbf{0}$ 对应的 $n - r$ 个自由变量特解基 |
| **列空间** | $\mathcal{C}(\mathbf{A}) = \mathrm{im}(\mathbf{A})$ | $\mathbb{R}^m$ | $r$ | **原矩阵 $\mathbf{A}$** 中对应 $\mathbf{R}$ 主元位置的 $r$ 列！ |
| **左零空间** | $\mathcal{N}(\mathbf{A}^\top) = \ker(\mathbf{A}^\top)$ | $\mathbb{R}^m$ | $m - r$ | 对 $[\mathbf{A}\mid\mathbf{I}_m] \to [\mathbf{R}\mid\mathbf{E}]$ 取 $\mathbf{E}$ 的后 $m - r$ 行（或解 $\mathbf{A}^\top\mathbf{y} = \mathbf{0}$） |

则以下三大结论全部严格成立：
1. **（第一部分 · 维数守恒）**：$\dim\mathcal{C}(\mathbf{A}^\top) = \dim\mathcal{C}(\mathbf{A}) = r$，$\dim\mathcal{N}(\mathbf{A}) = n - r$，$\dim\mathcal{N}(\mathbf{A}^\top) = m - r$；
2. **（第二部分 · 两组精确正交补直和！）**：
   $$\mathcal{C}(\mathbf{A}^\top)^\perp = \mathcal{N}(\mathbf{A}) \;\text{ 且 }\; \mathbb{R}^n = \mathcal{C}(\mathbf{A}^\top) \oplus \mathcal{N}(\mathbf{A})$$
   $$\mathcal{C}(\mathbf{A})^\perp = \mathcal{N}(\mathbf{A}^\top) \;\text{ 且 }\; \mathbb{R}^m = \mathcal{C}(\mathbf{A}) \oplus \mathcal{N}(\mathbf{A}^\top)$$
3. **（第三部分 · 行空间到列空间的可逆双射核心！）**：将左乘 $\mathbf{A}$ 限制在行空间上，映射 $\mathbf{x}_r \mapsto \mathbf{A}\mathbf{x}_r$ 构成从 **$\mathcal{C}(\mathbf{A}^\top)$ 到 $\mathcal{C}(\mathbf{A})$ 的双射线性同构**！（即对列空间中每一个 $\mathbf{b} \in \mathcal{C}(\mathbf{A})$，存在**唯一**的行空间向量 $\mathbf{x}_r \in \mathcal{C}(\mathbf{A}^\top)$ 满足 $\mathbf{A}\mathbf{x}_r = \mathbf{b}$！）

**完整无跳步证明**：
1. **证（1）**：由定理 12.3 行秩 = 列秩 = $r$，再分别对 $\mathbf{A} : \mathbb{R}^n \to \mathbb{R}^m$ 与 $\mathbf{A}^\top : \mathbb{R}^m \to \mathbb{R}^n$ 应用 Ch 11 秩-零化度定理，立得 $\dim\mathcal{N}(\mathbf{A}) = n - r$ 与 $\dim\mathcal{N}(\mathbf{A}^\top) = m - r$！
2. **证（2）**：
   - 设 $\mathbf{A}$ 的第 $1, \dots, m$ 行（转置成列向量）为 $\tilde{\mathbf{a}}_1, \dots, \tilde{\mathbf{a}}_m \in \mathbb{R}^n$，它们张成行空间 $\mathcal{C}(\mathbf{A}^\top)$。由矩阵乘向量内积定义：
     $$\mathbf{x} \in \mathcal{N}(\mathbf{A}) \iff \mathbf{Ax} = \mathbf{0} \iff \forall i \in \{1, \dots, m\},\; \tilde{\mathbf{a}}_i^\top \mathbf{x} = 0 \iff \forall \mathbf{r} \in \mathcal{C}(\mathbf{A}^\top),\; \mathbf{r}^\top \mathbf{x} = 0 \iff \mathbf{x} \in \mathcal{C}(\mathbf{A}^\top)^\perp$$
     这就一步证完了 **$\mathcal{N}(\mathbf{A}) = \mathcal{C}(\mathbf{A}^\top)^\perp$**！
   - 再证直和：由正交补性质 $\mathcal{C}(\mathbf{A}^\top) \cap \mathcal{N}(\mathbf{A}) = \mathcal{C}(\mathbf{A}^\top) \cap \mathcal{C}(\mathbf{A}^\top)^\perp = \{\mathbf{0}\}$；由 Grassmann 公式，$\dim\bigl(\mathcal{C}(\mathbf{A}^\top) \oplus \mathcal{N}(\mathbf{A})\bigr) = r + (n - r) = n = \dim\mathbb{R}^n$！由第 10 章子空间维数相等推论，必有 **$\mathbb{R}^n = \mathcal{C}(\mathbf{A}^\top) \oplus \mathcal{N}(\mathbf{A})$**！
   - 将上述推导中的 $\mathbf{A}$ 全部替换为 $\mathbf{A}^\top$（注意 $(\mathbf{A}^\top)^\top = \mathbf{A}$！），瞬间对称证得 **$\mathcal{N}(\mathbf{A}^\top) = \mathcal{C}(\mathbf{A})^\perp$** 与 **$\mathbb{R}^m = \mathcal{C}(\mathbf{A}) \oplus \mathcal{N}(\mathbf{A}^\top)$**！
3. **证（3）**：记限制映射 $L_r : \mathcal{C}(\mathbf{A}^\top) \to \mathcal{C}(\mathbf{A}),\; \mathbf{x}_r \mapsto \mathbf{A}\mathbf{x}_r$。
   - **证单射**：若 $L_r(\mathbf{x}_r) = \mathbf{0}$，则 $\mathbf{x}_r \in \mathcal{C}(\mathbf{A}^\top) \cap \mathcal{N}(\mathbf{A}) = \{\mathbf{0}\} \implies \mathbf{x}_r = \mathbf{0}$，故 $L_r$ 单射！
   - **证双射**：因为定义域与目标空间都是有限维且同为 $r$ 维（$\dim\mathcal{C}(\mathbf{A}^\top) = \dim\mathcal{C}(\mathbf{A}) = r$），由 Ch 11 同维单满等价推论，$L_r$ 必为**双射线性同构**！$\blacksquare$

**立即可摘的超级推论——Fredholm 择一定理（Fredholm Alternative）**：
由 $\mathcal{C}(\mathbf{A})^\perp = \mathcal{N}(\mathbf{A}^\top)$ 且 $(\mathcal{C}(\mathbf{A})^\perp)^\perp = \mathcal{C}(\mathbf{A})$（因维数之和为 $m$ 且包含显然！），立得对任意 $\mathbf{A} \in \mathbb{R}^{m \times n}$ 与 $\mathbf{b} \in \mathbb{R}^m$，**以下两件事有且仅有一件成立**：
- **情形 I**：方程 $\mathbf{Ax} = \mathbf{b}$ **有解**（即 $\mathbf{b} \in \mathcal{C}(\mathbf{A})$）；
- **情形 II**：存在左零空间向量 $\mathbf{y} \in \mathbb{R}^m$ 使 **$\mathbf{A}^\top\mathbf{y} = \mathbf{0}$ 且 $\mathbf{y}^\top\mathbf{b} \neq 0$**（即 $\mathbf{y}$ 是“无解的铁证证书”：因为若存在 $\mathbf{x}$ 使 $\mathbf{Ax} = \mathbf{b}$，两端左乘 $\mathbf{y}^\top$ 立得 $0 = (\mathbf{A}^\top\mathbf{y})^\top\mathbf{x} = \mathbf{y}^\top\mathbf{Ax} = \mathbf{y}^\top\mathbf{b} \neq 0$，矛盾！）。

*(💡 跨章预告：这个“无解必有分离证书 $\mathbf{y}$”的思想，正是第 51 章凸优化中 **Farkas 引理与拉格朗日强对偶** 的线性等式原型！)*

---

## 5. 经典手算例题精讲

### 例题 12.1（RREF 解方程组 + 提取全部四大基本子空间基并核验正交性）
已知矩阵与右端向量：
$$\mathbf{A} = \begin{bmatrix} 1 & 2 & -1 & 3 \\ 2 & 4 & 1 & 9 \\ 1 & 2 & 2 & 6 \end{bmatrix}, \qquad \mathbf{b} = \begin{bmatrix} 4 \\ 11 \\ 7 \end{bmatrix}$$
1. 用初等行变换将增广矩阵 $[\mathbf{A} \mid \mathbf{b}]$ 化为 RREF，求 $\mathbf{Ax} = \mathbf{b}$ 的完整仿射通解；
2. 写出 $\mathbf{A}$ 全部**四大基本子空间**的一组基，并检验两组正交性与 Fredholm 条件！

**无跳步解答**：
1. **高斯-约旦消元化 RREF**：
   $$[\mathbf{A} \mid \mathbf{b}] = \left[\begin{array}{cccc|c} 1 & 2 & -1 & 3 & 4 \\ 2 & 4 & 1 & 9 & 11 \\ 1 & 2 & 2 & 6 & 7 \end{array}\right] \xrightarrow[\;R_3 - R_1\;]{R_2 - 2R_1} \left[\begin{array}{cccc|c} 1 & 2 & -1 & 3 & 4 \\ 0 & 0 & 3 & 3 & 3 \\ 0 & 0 & 3 & 3 & 3 \end{array}\right] \xrightarrow[\;\frac{1}{3}R_2\;]{R_3 - R_2} \left[\begin{array}{cccc|c} 1 & 2 & -1 & 3 & 4 \\ 0 & 0 & 1 & 1 & 1 \\ 0 & 0 & 0 & 0 & 0 \end{array}\right] \xrightarrow{R_1 + R_2} \left[\begin{array}{cccc|c} \mathbf{1} & 2 & 0 & 4 & 5 \\ 0 & 0 & \mathbf{1} & 1 & 1 \\ 0 & 0 & 0 & 0 & 0 \end{array}\right]$$
   - 无矛盾行，故方程相容（秩 $r = 2$）；主元列为**第 1 列与第 3 列**，自由变量为 $x_2, x_4$！
   - 方程组等价于 $x_1 = 5 - 2x_2 - 4x_4,\; x_3 = 1 - x_4$。令自由变量 $x_2 = x_4 = 0$ 得特解 $\mathbf{x}_p = (5, 0, 1, 0)^\top$；再分别取 $(x_2, x_4) = (1, 0)$ 与 $(0, 1)$ 读出零空间特解基：
     $$\mathbf{x} = \underbrace{\begin{bmatrix} 5 \\ 0 \\ 1 \\ 0 \end{bmatrix}}_{\mathbf{x}_p} + s\underbrace{\begin{bmatrix} -2 \\ 1 \\ 0 \\ 0 \end{bmatrix}}_{\mathbf{s}_1} + t\underbrace{\begin{bmatrix} -4 \\ 0 \\ -1 \\ 1 \end{bmatrix}}_{\mathbf{s}_2} \qquad (s, t \in \mathbb{R})$$
2. **提取四大基本子空间基并核验正交性**：
   - **行空间 $\mathcal{C}(\mathbf{A}^\top)$（$\dim = 2$）**：取 $\mathbf{R}$ 的两个非零行：$\mathbf{r}_1 = (1, 2, 0, 4)^\top,\; \mathbf{r}_2 = (0, 0, 1, 1)^\top$；
   - **零空间 $\mathcal{N}(\mathbf{A})$（$\dim = 4 - 2 = 2$）**：$\mathbf{s}_1 = (-2, 1, 0, 0)^\top,\; \mathbf{s}_2 = (-4, 0, -1, 1)^\top$；
     - *检验 $\mathcal{C}(\mathbf{A}^\top) \perp \mathcal{N}(\mathbf{A})$*：$\mathbf{r}_1^\top\mathbf{s}_1 = -2+2 = 0$，$\mathbf{r}_1^\top\mathbf{s}_2 = -4+4 = 0$，$\mathbf{r}_2^\top\mathbf{s}_1 = 0$，$\mathbf{r}_2^\top\mathbf{s}_2 = -1+1 = 0$，**全部严格正交**！
   - **列空间 $\mathcal{C}(\mathbf{A})$（$\dim = 2$）**：回**原矩阵 $\mathbf{A}$** 摘取第 1 列与第 3 列（绝不能取 $\mathbf{R}$ 的列！）：$\mathbf{c}_1 = (1, 2, 1)^\top,\; \mathbf{c}_2 = (-1, 1, 2)^\top$；
   - **左零空间 $\mathcal{N}(\mathbf{A}^\top)$（$\dim = 3 - 2 = 1$）**：观察消元过程最后一行的来源：$R_3^{\text{final}} = (R_3 - R_1) - (R_2 - 2R_1) = 1\cdot R_1 - 1\cdot R_2 + 1\cdot R_3 = \mathbf{0}$！故基向量就是 **$\mathbf{y}_1 = (1, -1, 1)^\top$**！
     - *检验 $\mathcal{C}(\mathbf{A}) \perp \mathcal{N}(\mathbf{A}^\top)$*：$\mathbf{c}_1^\top\mathbf{y}_1 = 1 - 2 + 1 = 0$，$\mathbf{c}_2^\top\mathbf{y}_1 = -1 - 1 + 2 = 0$！
     - *检验 Fredholm 条件*：$\mathbf{y}_1^\top\mathbf{b} = 1\cdot 4 - 1\cdot 11 + 1\cdot 7 = 0$，精准吻合相容性！$\blacksquare$

---

### 例题 12.2（$4 \times 4$ 矩阵部分选主元 PLU 分解 $\mathbf{PA} = \mathbf{LU}$ 完整手推）
求下述 $4 \times 4$ 矩阵（第 1 列首元为 $0$，必须选主元！）的部分选主元分解 $\mathbf{PA} = \mathbf{LU}$：
$$\mathbf{A} = \begin{bmatrix} 0 & 2 & 1 & -1 \\ 2 & -2 & 4 & 2 \\ 1 & 1 & 5 & 1 \\ -2 & 4 & -1 & 3 \end{bmatrix}$$

**无跳步解答**：
1. **第 1 步（选第 1 列最大绝对值主元并消元）**：第 1 列元素为 $0, 2, 1, -2$，最大绝对值为 $2$，将第 2 行与第 1 行互换（记录置换 $\mathbf{P} = \mathbf{P}_{12}$）：
   $$\mathbf{P}\mathbf{A} = \begin{bmatrix} \mathbf{2} & -2 & 4 & 2 \\ 0 & 2 & 1 & -1 \\ 1 & 1 & 5 & 1 \\ -2 & 4 & -1 & 3 \end{bmatrix}$$
   计算第 1 列乘数：$\ell_{21} = \frac{0}{2} = 0,\; \ell_{31} = \frac{1}{2} = 0.5,\; \ell_{41} = \frac{-2}{2} = -1$。执行 $R_3 \leftarrow R_3 - 0.5 R_1,\; R_4 \leftarrow R_4 - (-1) R_1$：
   $$\mathbf{A}^{(2)} = \begin{bmatrix} 2 & -2 & 4 & 2 \\ 0 & \mathbf{2} & 1 & -1 \\ 0 & 2 & 3 & 0 \\ 0 & 2 & 3 & 5 \end{bmatrix}$$
2. **第 2 步**：第 2 列主元及下方全为 $2$，最大绝对值已在第 2 行，无需再换行！乘数：$\ell_{32} = \frac{2}{2} = 1,\; \ell_{42} = \frac{2}{2} = 1$。执行 $R_3 \leftarrow R_3 - R_2,\; R_4 \leftarrow R_4 - R_2$：
   $$\mathbf{A}^{(3)} = \begin{bmatrix} 2 & -2 & 4 & 2 \\ 0 & 2 & 1 & -1 \\ 0 & 0 & \mathbf{2} & 1 \\ 0 & 0 & 2 & 6 \end{bmatrix}$$
3. **第 3 步**：第 3 列主元及下方均为 $2$，无需再换行！乘数 $\ell_{43} = \frac{2}{2} = 1$，执行 $R_4 \leftarrow R_4 - R_3$ 即得上三角 $\mathbf{U}$，并将所有乘数直接落座进 $\mathbf{L}$：
   $$\mathbf{P} = \begin{bmatrix} 0&1&0&0 \\ 1&0&0&0 \\ 0&0&1&0 \\ 0&0&0&1 \end{bmatrix}, \qquad \mathbf{L} = \begin{bmatrix} 1 & 0 & 0 & 0 \\ 0 & 1 & 0 & 0 \\ 0.5 & 1 & 1 & 0 \\ -1 & 1 & 1 & 1 \end{bmatrix}, \qquad \mathbf{U} = \begin{bmatrix} 2 & -2 & 4 & 2 \\ 0 & 2 & 1 & -1 \\ 0 & 0 & 2 & 1 \\ 0 & 0 & 0 & 5 \end{bmatrix}$$
   *(直接验证 $\mathbf{L}\mathbf{U}$：第 3 行 $= 0.5(2,-2,4,2) + 1(0,2,1,-1) + 1(0,0,2,1) = (1, 1, 5, 1)$；第 4 行 $= -1(2,-2,4,2) + 1(0,2,1,-1) + 1(0,0,2,1) + 1(0,0,0,5) = (-2, 4, -1, 3)$，与 $\mathbf{PA}$ 逐元严丝合缝！)* $\blacksquare$

---

### 例题 12.3（秩分解 $\mathbf{A} = \mathbf{CR}$ 与 Sylvester 秩不等式秒证幂等阵秩恒等式）
1. 将例题 12.1 的秩-2 矩阵 $\mathbf{A}$ 写成满秩分解 $\mathbf{A} = \mathbf{C}\mathbf{R}_0$ 及 2 张秩-1 矩阵外积之和；
2. 设方阵 $\mathbf{A} \in \mathbb{F}^{n \times n}$ 是幂等（投影）矩阵，即满足 $\mathbf{A}^2 = \mathbf{A}$。用本章秩不等式 3 行严证：
   $$\mathrm{rank}(\mathbf{A}) + \mathrm{rank}(\mathbf{I}_n - \mathbf{A}) = n$$

**无跳步解答**：
1. 依定理 12.3，取例题 12.1 的主元列拼成 $\mathbf{C} \in \mathbb{R}^{3 \times 2}$，取 RREF 前两行拼成 $\mathbf{R}_0 \in \mathbb{R}^{2 \times 4}$：
   $$\mathbf{A} = \mathbf{C}\mathbf{R}_0 = \begin{bmatrix} 1 & -1 \\ 2 & 1 \\ 1 & 2 \end{bmatrix}\begin{bmatrix} 1 & 2 & 0 & 4 \\ 0 & 0 & 1 & 1 \end{bmatrix} = \begin{bmatrix} 1 \\ 2 \\ 1 \end{bmatrix}\begin{bmatrix} 1 & 2 & 0 & 4 \end{bmatrix} + \begin{bmatrix} -1 \\ 1 \\ 2 \end{bmatrix}\begin{bmatrix} 0 & 0 & 1 & 1 \end{bmatrix}$$
2. 双向夹逼（完美演示次可加性与 Sylvester 联手威力！）：
   - **下界 $\ge n$**：因 $\mathbf{A} + (\mathbf{I}_n - \mathbf{A}) = \mathbf{I}_n$，由**次可加性（定理 12.4（1））**：
     $$n = \mathrm{rank}(\mathbf{I}_n) = \mathrm{rank}\bigl(\mathbf{A} + (\mathbf{I}_n - \mathbf{A})\bigr) \le \mathrm{rank}(\mathbf{A}) + \mathrm{rank}(\mathbf{I}_n - \mathbf{A})$$
   - **上界 $\le n$**：因 $\mathbf{A}^2 = \mathbf{A} \implies \mathbf{A}(\mathbf{I}_n - \mathbf{A}) = \mathbf{O}$，对乘积 $\mathbf{A}(\mathbf{I}_n - \mathbf{A})$ 套用 **Sylvester 秩不等式（定理 12.4（3））**：
     $$\mathrm{rank}(\mathbf{A}) + \mathrm{rank}(\mathbf{I}_n - \mathbf{A}) - n \le \mathrm{rank}\bigl(\mathbf{A}(\mathbf{I}_n - \mathbf{A})\bigr) = \mathrm{rank}(\mathbf{O}) = 0 \implies \mathrm{rank}(\mathbf{A}) + \mathrm{rank}(\mathbf{I}_n - \mathbf{A}) \le n$$
   两界夹死，立得 $\mathrm{rank}(\mathbf{A}) + \mathrm{rank}(\mathbf{I}_n - \mathbf{A}) = n$！*(顺便看出：它恰好是 Ch 11 练习 3 直和分解 $\mathbb{F}^n = \mathrm{im}(\mathbf{A}) \oplus \ker(\mathbf{A})$ 的纯矩阵秩版本，因 $\ker(\mathbf{A}) = \mathrm{im}(\mathbf{I}_n - \mathbf{A})$！)* $\blacksquare$

---

## 6. Python 可视化与数值/符号验证

本节配套脚本 [`scripts/ch12_linear_systems_lu_four_subspaces.py`](../scripts/ch12_linear_systems_lu_four_subspaces.py) 已在 `mathexpert` 环境中实跑通过，同步完成 RREF 与四大基本子空间正交性/Fredholm 相容性、Sylvester 与 Frobenius 秩不等式、复矩阵 $\mathbf{A}^\top\mathbf{A}$ 失秩反例、SymPy/SciPy PLU 精确校验及小主元浮点崩盘测试，并生成两张高清教学配图：

![Strang 四大基本子空间全景架构与 R^3 行零空间正交仿射解线实景](../assets/ch12_four_fundamental_subspaces.png)

*图 1（左）：Gilbert Strang 殿堂级四大基本子空间全景图——$\mathbb{R}^n$ 中行空间与零空间在原点严格 $90^\circ$ 正交，$\mathbb{R}^m$ 中列空间与左零空间严格 $90^\circ$ 正交，$\mathbf{A}$ 把零空间压成原点，同时在行空间与列空间之间架起严格可逆双射。（右）：$\mathbb{R}^3$ 秩-2 矩阵实景，清晰呈现蓝色行空间平面 $\mathcal{C}(\mathbf{A}^\top)$、垂直穿出的橙色零空间直线 $\mathcal{N}(\mathbf{A})$、高空平行的绿色仿射解线 $\mathbf{x}_r + \mathcal{N}(\mathbf{A})$，以及一般解 $\mathbf{x} = \mathbf{x}_r + \mathbf{x}_n$ 构成的空间直角矩形！*

![部分选主元 PLU 数值稳定性对数误差对比与 PA=LU 结构解剖](../assets/ch12_lu_pivoting_stability.png)

*图 2（左）：针对 $2\times 2$ 陷阱系统 $\begin{bmatrix}\varepsilon & 1 \\ 1 & 1\end{bmatrix}\mathbf{x} = \begin{bmatrix}1 \\ 2\end{bmatrix}$，随着主元 $\varepsilon$ 从 $10^{-1}$ 缩至 $10^{-17}$，无选主元 LU（红线）相对误差按 $\epsilon_{\text{mach}}/\varepsilon$ 一路飙升至 $100\%$ 彻底报废，而部分选主元 PLU（绿虚线）全程牢牢压在双精度机器精度 $\lesssim 10^{-16}$。（右）：例题 12.2 的 $4\times 4$ 矩阵 $\mathbf{PA} = \mathbf{LU}$ 精确色块解剖——直观看见每步消元乘数零串扰落座在 $\mathbf{L}$ 橙色严格下三角，且 $\mathbf{U}$ 绿色对角主元为整洁稳健的 $2, 2, 2, 5$！*

### 完整可运行 Python 验证与绘图脚本

```python
"""
第 12 章配套脚本：线性方程组 RREF 解空间结构、秩不等式（Sylvester / Frobenius）、
LU 与部分选主元 PLU 分解数值稳定性对比，以及 Strang 四大基本子空间维度与正交全景。

生成图像：
1. assets/ch12_four_fundamental_subspaces.png
   - 左图：线性代数基本定理（Strang 四大基本子空间正交双蝶图）
   - 右图：3D 实矩阵 A 的行空间平面 C(A^T) ⊥ 零空间直线 N(A) 与仿射解线 x_r + N(A) 几何实景
2. assets/ch12_lu_pivoting_stability.png
   - 左图：小主元 ε -> 10^{-17} 时朴素无选主元 LU 相对误差飙升至 100% vs 部分选主元 PLU 稳守机器精度
   - 右图：4×4 实例矩阵的 PLU 分解 PA = L U 精确元素色块解剖
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon
import sympy as sp
from scipy import linalg

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
EPS_EXPONENTS = np.linspace(-1.0, -17.0, 65)  # 图 2 左图：小主元 ε = 10^k 范围
DEMO_LU_MAT = np.array([                      # 图 2 右图：例题 12.2 的 4×4 矩阵
    [0.0,  2.0,  1.0, -1.0],
    [2.0, -2.0,  4.0,  2.0],
    [1.0,  1.0,  5.0,  1.0],
    [-2.0, 4.0, -1.0,  3.0],
], dtype=float)
# ==============================================================================


def _solve_2x2_no_pivot(eps: float) -> np.ndarray:
    """朴素无选主元高斯消元求解 [[eps, 1], [1, 1]] x = [1, 2]^T。"""
    l21 = 1.0 / eps
    u22 = 1.0 - l21 * 1.0
    y2 = 2.0 - l21 * 1.0
    x2 = y2 / u22
    x1 = (1.0 - 1.0 * x2) / eps
    return np.array([x1, x2], dtype=float)


def _solve_2x2_partial_pivot(eps: float) -> np.ndarray:
    """部分选主元（交换两行使大主元 1 居上）求解 [[eps, 1], [1, 1]] x = [1, 2]^T。"""
    l21 = eps / 1.0
    u22 = 1.0 - l21 * 1.0
    y2 = 1.0 - l21 * 2.0
    x2 = y2 / u22
    x1 = (2.0 - 1.0 * x2) / 1.0
    return np.array([x1, x2], dtype=float)


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 12 章 RREF、秩不等式、PLU 分解与四大基本子空间的精确符号与数值验证。"""
    print("=" * 82)
    print("第 12 章核心数学命题：SymPy 精确符号与 SciPy / NumPy 数值验证")
    print("=" * 82)

    # 1. 例题 12.1：RREF、四大基本子空间与正交/Fredholm 验证
    A1 = sp.Matrix([[1, 2, -1, 3], [2, 4, 1, 9], [1, 2, 2, 6]])
    b1 = sp.Matrix([4, 11, 7])
    R1, pivots1 = A1.rref()
    Aug1_rref, _ = A1.row_join(b1).rref()
    null_basis, col_basis, row_basis, left_null_basis = A1.nullspace(), A1.columnspace(), A1.rowspace(), A1.T.nullspace()
    print("[1] 例题 12.1：RREF、四大基本子空间基与正交性全校验（A 为 3×4，秩 r=2）:")
    print(f"    主元列下标（0-based）= {pivots1} | RREF R = {R1.tolist()}")
    print(f"    增广阵 RREF = {Aug1_rref.tolist()} (相容性：rank(A)={A1.rank()} == rank([A|b])={A1.row_join(b1).rank()})")
    print(f"    列空间 C(A) 基（取原阵 A 主元列！）= {[v.T.tolist()[0] for v in col_basis]}")
    print(f"    行空间 C(A^T) 基                   = {[v.tolist()[0] for v in row_basis]}")
    print(f"    零空间 N(A) 基                     = {[v.T.tolist()[0] for v in null_basis]}")
    print(f"    左零空间 N(A^T) 基                 = {[v.T.tolist()[0] for v in left_null_basis]}")
    orth_row_null = all((r_vec * n_vec)[0] == 0 for r_vec in row_basis for n_vec in null_basis)
    orth_col_lnull = all((c_vec.T * ln_vec)[0] == 0 for c_vec in col_basis for ln_vec in left_null_basis)
    fredholm_ok = all((ln_vec.T * b1)[0] == 0 for ln_vec in left_null_basis)
    print(f"    正交校验：C(A^T) ⊥ N(A) -> {orth_row_null} | C(A) ⊥ N(A^T) -> {orth_col_lnull}")
    print(f"    Fredholm 择一校验：b ⊥ N(A^T) -> {fredholm_ok}（故 Ax=b 必有解！）")
    print(f"    特解检验：A * x_p = {(A1 * sp.Matrix([5, 0, 1, 0])).T.tolist()[0]} == b = {b1.T.tolist()[0]}")

    # 2. Sylvester 与 Frobenius 秩不等式校验（真秩亏矩阵）+ 复矩阵 A^T A 失秩反例
    rng = np.random.default_rng(12)
    Ar = rng.integers(-2, 3, size=(4, 3)) @ rng.integers(-2, 3, size=(3, 4))
    Br = rng.integers(-2, 3, size=(4, 3)) @ rng.integers(-2, 3, size=(3, 4))
    Cr = rng.integers(-2, 3, size=(4, 3)) @ rng.integers(-2, 3, size=(3, 4))
    rA, rB, rAB, rBC, rABC = (
        np.linalg.matrix_rank(Ar), np.linalg.matrix_rank(Br),
        np.linalg.matrix_rank(Ar @ Br), np.linalg.matrix_rank(Br @ Cr),
        np.linalg.matrix_rank(Ar @ Br @ Cr),
    )
    print("\n[2] 秩不等式与实/复 Gram 保秩反例检验:")
    print(f"    Sylvester: rank(A)+rank(B)-k = {rA}+{rB}-4 = {rA+rB-4} <= rank(AB) = {rAB} <= min({rA},{rB})")
    print(f"    Frobenius: rank(AB)+rank(BC) = {rAB}+{rBC} = {rAB+rBC} <= rank(B)+rank(ABC) = {rB}+{rABC} = {rB+rABC}")
    A_complex = sp.Matrix([[1], [sp.I]])
    print(f"    复矩阵反例 A = [1, i]^T (2×1, rank=1)：rank(A^T A) = {(A_complex.T * A_complex).rank()}（失秩！） vs "
          f"rank(A* A) = {(A_complex.H * A_complex).rank()}（共轭转置保秩！）")

    # 3. 例题 12.2：PLU 分解精确符号与 SciPy 数值校验 + 小主元稳定性实测
    A_lu = sp.Matrix(DEMO_LU_MAT.astype(int))
    L_sym, U_sym, perm_list = A_lu.LUdecomposition()
    P_sym = sp.eye(4).permute_rows(perm_list)
    P_sc, L_sc, U_sc = linalg.lu(DEMO_LU_MAT)
    res_sc = np.max(np.abs(P_sc.T @ DEMO_LU_MAT - L_sc @ U_sc))
    print("\n[3] 例题 12.2：4×4 矩阵 PLU 分解精确验证与部分选主元稳定性测试:")
    print(f"    SymPy 精确校验 P*A == L*U ? -> {P_sym * A_lu == L_sym * U_sym}")
    print(f"    SciPy PLU 重构残差 ||P^T A - L U||_max = {res_sc:.2e}")
    eps_bad = 1e-16
    x_exact = np.array([1.0 / (1.0 - eps_bad), (1.0 - 2.0 * eps_bad) / (1.0 - eps_bad)])
    x_np, x_pp = _solve_2x2_no_pivot(eps_bad), _solve_2x2_partial_pivot(eps_bad)
    print(f"    小主元 ε=1e-16：无选主元相对误差 = {np.linalg.norm(x_np - x_exact, np.inf) / np.linalg.norm(x_exact, np.inf):.2e} | "
          f"PLU 相对误差 = {np.linalg.norm(x_pp - x_exact, np.inf) / np.linalg.norm(x_exact, np.inf):.2e}")
    print("=" * 82)


def plot_four_fundamental_subspaces() -> None:
    """绘制图 1：左图 Strang 四大基本子空间正交双蝶图 + 右图 R^3 行/零空间正交实景。"""
    apply_style()
    fig = plt.figure(figsize=(15.0, 6.4))
    ax1 = fig.add_subplot(1, 2, 1)
    ax2 = fig.add_subplot(1, 2, 2, projection="3d")

    ax1.set_xlim(0.0, 10.0); ax1.set_ylim(0.0, 7.6); ax1.axis("off")
    ax1.add_patch(FancyBboxPatch((0.25, 0.70), 3.45, 6.05, boxstyle="round,pad=0.14", facecolor="#f8fafc", edgecolor="#cbd5e1", linewidth=1.4, zorder=1))
    ax1.add_patch(FancyBboxPatch((6.30, 0.70), 3.45, 6.05, boxstyle="round,pad=0.14", facecolor="#f8fafc", edgecolor="#cbd5e1", linewidth=1.4, zorder=1))
    ax1.text(1.98, 7.05, r"输入空间 $\mathbb{R}^n$（维数 $n$）", ha="center", va="center", fontsize=11.0, fontweight="bold", color=PALETTE["dark"])
    ax1.text(8.02, 7.05, r"输出空间 $\mathbb{R}^m$（维数 $m$）", ha="center", va="center", fontsize=11.0, fontweight="bold", color=PALETTE["dark"])

    o_l, u_dir, v_dir, sz = np.array([2.15, 3.65]), np.array([-0.82, 0.57]), np.array([0.57, 0.82]), 0.24
    poly_row = np.array([o_l, o_l + 1.80 * u_dir, o_l + 1.80 * u_dir + 1.45 * v_dir, o_l + 1.45 * v_dir])
    poly_null = np.array([o_l, o_l - 1.75 * v_dir, o_l - 1.75 * v_dir - 1.35 * u_dir, o_l - 1.35 * u_dir])
    ax1.add_patch(Polygon(poly_row, closed=True, facecolor="#dbeafe", edgecolor=PALETTE["blue"], linewidth=2.1, zorder=3))
    ax1.add_patch(Polygon(poly_null, closed=True, facecolor="#ffedd5", edgecolor=PALETTE["orange"], linewidth=2.1, zorder=3))
    rt_l = np.array([o_l + sz * u_dir, o_l + sz * u_dir - sz * v_dir, o_l - sz * v_dir])
    ax1.plot(rt_l[:, 0], rt_l[:, 1], color=PALETTE["dark"], linewidth=1.4, zorder=6)
    ax1.scatter([o_l[0]], [o_l[1]], color=PALETTE["dark"], s=52, zorder=8)
    ax1.text(o_l[0] + 0.16, o_l[1] + 0.05, r"$\mathbf{0}$", fontsize=9.2, fontweight="bold", zorder=9)
    c_row, c_null = np.mean(poly_row, axis=0), np.mean(poly_null, axis=0)
    ax1.text(c_row[0], c_row[1] + 0.12, r"行空间 $\mathcal{C}(\mathbf{A}^\top)$", ha="center", va="center", fontsize=9.2, fontweight="bold", color=PALETTE["blue"], zorder=7)
    ax1.text(c_row[0], c_row[1] - 0.30, r"$\dim = r$", ha="center", va="center", fontsize=8.6, color=PALETTE["blue"], zorder=7)
    ax1.text(c_null[0], c_null[1] + 0.12, r"零空间 $\mathcal{N}(\mathbf{A})$", ha="center", va="center", fontsize=9.2, fontweight="bold", color="#c2410c", zorder=7)
    ax1.text(c_null[0], c_null[1] - 0.30, r"$\dim = n - r$", ha="center", va="center", fontsize=8.6, color="#c2410c", zorder=7)
    ax1.text(1.98, 1.02, r"$\mathcal{C}(\mathbf{A}^\top) \perp \mathcal{N}(\mathbf{A})$，$\mathbb{R}^n = \mathcal{C}(\mathbf{A}^\top)\oplus\mathcal{N}(\mathbf{A})$",
             ha="center", va="center", fontsize=8.0, fontweight="bold", color=PALETTE["dark"])

    o_r, u_r, v_r = np.array([7.85, 3.65]), np.array([0.82, 0.57]), np.array([-0.57, 0.82])
    poly_col = np.array([o_r, o_r + 1.80 * u_r, o_r + 1.80 * u_r + 1.45 * v_r, o_r + 1.45 * v_r])
    poly_lnull = np.array([o_r, o_r - 1.75 * v_r, o_r - 1.75 * v_r - 1.35 * u_r, o_r - 1.35 * u_r])
    ax1.add_patch(Polygon(poly_col, closed=True, facecolor="#dcfce7", edgecolor=PALETTE["green"], linewidth=2.1, zorder=3))
    ax1.add_patch(Polygon(poly_lnull, closed=True, facecolor="#f3e8ff", edgecolor=PALETTE["purple"], linewidth=2.1, zorder=3))
    rt_r = np.array([o_r + sz * u_r, o_r + sz * u_r - sz * v_r, o_r - sz * v_r])
    ax1.plot(rt_r[:, 0], rt_r[:, 1], color=PALETTE["dark"], linewidth=1.4, zorder=6)
    ax1.scatter([o_r[0]], [o_r[1]], color=PALETTE["dark"], s=52, zorder=8)
    ax1.text(o_r[0] - 0.30, o_r[1] + 0.05, r"$\mathbf{0}$", fontsize=9.2, fontweight="bold", zorder=9)
    c_col, c_lnull = np.mean(poly_col, axis=0), np.mean(poly_lnull, axis=0)
    ax1.text(c_col[0], c_col[1] + 0.12, r"列空间 $\mathcal{C}(\mathbf{A})$", ha="center", va="center", fontsize=9.2, fontweight="bold", color="#15803d", zorder=7)
    ax1.text(c_col[0], c_col[1] - 0.30, r"$\dim = r$", ha="center", va="center", fontsize=8.6, color="#15803d", zorder=7)
    ax1.text(c_lnull[0], c_lnull[1] + 0.12, r"左零空间 $\mathcal{N}(\mathbf{A}^\top)$", ha="center", va="center", fontsize=9.0, fontweight="bold", color=PALETTE["purple"], zorder=7)
    ax1.text(c_lnull[0], c_lnull[1] - 0.30, r"$\dim = m - r$", ha="center", va="center", fontsize=8.6, color=PALETTE["purple"], zorder=7)
    ax1.text(8.02, 1.02, r"$\mathcal{C}(\mathbf{A}) \perp \mathcal{N}(\mathbf{A}^\top)$，$\mathbb{R}^m = \mathcal{C}(\mathbf{A})\oplus\mathcal{N}(\mathbf{A}^\top)$",
             ha="center", va="center", fontsize=8.0, fontweight="bold", color=PALETTE["dark"])

    ax1.annotate("", xy=(7.35, 5.42), xytext=(2.65, 5.42), arrowprops=dict(arrowstyle="<->", color=PALETTE["blue"], lw=2.6, connectionstyle="arc3,rad=-0.22"), zorder=8)
    ax1.text(5.0, 6.22, r"$\mathbf{A}$：行空间 $\leftrightarrow$ 列空间 严格双射！" + "\n" + r"$\mathbf{x}_r \mapsto \mathbf{A}\mathbf{x}_r = \mathbf{b}$（可逆核心！）",
             ha="center", va="center", fontsize=8.2, fontweight="bold", color=PALETTE["blue"], linespacing=1.35,
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.96))
    ax1.annotate("", xy=(7.72, 3.66), xytext=(2.90, 2.75), arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.1, ls="--", connectionstyle="arc3,rad=-0.18"), zorder=7)
    ax1.text(5.0, 4.30, r"$\mathbf{A}\mathbf{x}_n = \mathbf{0}$" + "\n" + r"（零空间全压成 $\mathbf{0}$）",
             ha="center", va="center", fontsize=7.9, fontweight="bold", color="#c2410c", linespacing=1.28, zorder=11,
             bbox=dict(boxstyle="round,pad=0.22", facecolor="#fff7ed", edgecolor=PALETTE["orange"], alpha=0.97))
    ax1.annotate("", xy=(2.28, 3.56), xytext=(7.10, 2.48), arrowprops=dict(arrowstyle="-|>", color=PALETTE["purple"], lw=1.9, ls=":", connectionstyle="arc3,rad=-0.20"), zorder=7)
    ax1.text(5.0, 1.72, r"$\mathbf{A}^\top \mathbf{y} = \mathbf{0}$（左零空间被 $\mathbf{A}^\top$ 压成 $\mathbf{0}$）",
             ha="center", va="center", fontsize=7.8, color=PALETTE["purple"], fontweight="bold", zorder=11,
             bbox=dict(boxstyle="round,pad=0.22", facecolor="#faf5ff", edgecolor=PALETTE["purple"], alpha=0.97))
    ax1.set_title("线性代数基本定理：Strang 四大基本子空间全景架构", fontsize=11.0, fontweight="bold", pad=6)

    g = np.linspace(-1.45, 1.45, 14)
    XX, YY = np.meshgrid(g, g)
    ax2.plot_surface(XX, YY, XX + YY, color=PALETTE["blue"], alpha=0.24, edgecolor=PALETTE["blue"], linewidth=0.35, rstride=3, cstride=3)
    t_n = np.linspace(-1.25, 1.25, 50)
    ax2.plot(t_n, t_n, -t_n, color=PALETTE["orange"], linewidth=3.2, zorder=8)

    x_r, n_vec = np.array([0.55, 0.65, 1.20]), np.array([1.0, 1.0, -1.0])
    x_n = 0.72 * n_vec
    x_full = x_r + x_n
    t_sol = np.linspace(-0.75, 1.15, 50)
    ax2.plot(x_r[0] + t_sol, x_r[1] + t_sol, x_r[2] - t_sol, color=PALETTE["green"], linestyle="--", linewidth=2.5, zorder=9)
    ax2.quiver(0, 0, 0, x_r[0], x_r[1], x_r[2], color=PALETTE["blue"], linewidth=2.6, arrow_length_ratio=0.14)
    ax2.quiver(0, 0, 0, x_n[0], x_n[1], x_n[2], color=PALETTE["orange"], linewidth=2.6, arrow_length_ratio=0.15)
    ax2.quiver(0, 0, 0, x_full[0], x_full[1], x_full[2], color=PALETTE["red"], linewidth=2.8, arrow_length_ratio=0.12)
    ax2.plot([x_n[0], x_full[0]], [x_n[1], x_full[1]], [x_n[2], x_full[2]], color=PALETTE["blue"], linestyle=":", linewidth=1.4, zorder=7)
    ax2.scatter([0, x_r[0], x_full[0]], [0, x_r[1], x_full[1]], [0, x_r[2], x_full[2]],
                color=[PALETTE["dark"], PALETTE["blue"], PALETTE["red"]], s=[60, 64, 68], zorder=12)
    ax2.text(-0.12, -0.35, -0.34, r"$\mathbf{0}$", fontsize=9.5, fontweight="bold")
    ax2.text(x_r[0] - 0.52, x_r[1] + 0.15, x_r[2] + 0.25, r"$\mathbf{x}_r \in \mathcal{C}(\mathbf{A}^\top)$", fontsize=8.6, color=PALETTE["blue"], fontweight="bold")
    ax2.text(0.42, 0.72, -1.25, r"$\mathcal{N}(\mathbf{A}) \perp$ 平面", fontsize=8.6, color="#c2410c", fontweight="bold")
    ax2.text(x_full[0] + 0.08, x_full[1] + 0.08, x_full[2] + 0.18, r"一般解 $\mathbf{x} = \mathbf{x}_r + \mathbf{x}_n$", fontsize=8.5, color=PALETTE["red"], fontweight="bold")
    ax2.text(x_r[0] - 0.95, x_r[1] - 0.75, x_r[2] + 0.72, r"仿射解线 $\mathbf{x}_r + \mathcal{N}(\mathbf{A})$", fontsize=8.3, color="#15803d", fontweight="bold")
    ax2.text(-1.25, -1.20, -1.85, r"行空间平面 $\mathcal{C}(\mathbf{A}^\top)$" + "\n" + r"$x + y - z = 0$（$\dim=2$）", fontsize=8.1, color=PALETTE["blue"], fontweight="bold")
    ax2.set_xlim(-1.6, 1.95); ax2.set_ylim(-1.6, 1.85); ax2.set_zlim(-2.2, 2.3)
    ax2.set_xlabel("$x_1$", labelpad=4); ax2.set_ylabel("$x_2$", labelpad=4); ax2.set_zlabel("$x_3$", labelpad=4)
    ax2.view_init(elev=20, azim=-44)
    ax2.set_title(r"$\mathbb{R}^3$ 实景：行空间平面 $\perp$ 零空间直线与仿射解线 $\mathbf{x}_r + \mathcal{N}(\mathbf{A})$", fontsize=10.4, fontweight="bold", pad=8)

    fig.suptitle("第 12 章核心直觉（一）：线性代数基本定理与解空间仿射正交几何", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch12_four_fundamental_subspaces.png")
    plt.close(fig)


def plot_lu_pivoting_stability() -> None:
    """绘制图 2：无选主元 LU vs 部分选主元 PLU 数值稳定性对数误差图 + PA = L U 精确色块解剖。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.6, 5.9))

    eps_vals = 10.0 ** EPS_EXPONENTS
    err_no_piv, err_piv = np.empty_like(eps_vals), np.empty_like(eps_vals)
    for i, ev in enumerate(eps_vals):
        x_true = np.array([1.0 / (1.0 - ev), (1.0 - 2.0 * ev) / (1.0 - ev)])
        err_no_piv[i] = max(np.linalg.norm(_solve_2x2_no_pivot(float(ev)) - x_true, np.inf) / np.linalg.norm(x_true, np.inf), 1e-17)
        err_piv[i] = max(np.linalg.norm(_solve_2x2_partial_pivot(float(ev)) - x_true, np.inf) / np.linalg.norm(x_true, np.inf), 1e-17)

    ax1.loglog(eps_vals, err_no_piv, color=PALETTE["red"], linewidth=2.6, marker="o", markersize=3.8, zorder=5,
               label=r"朴素无选主元 LU：误差 $\approx \epsilon_{\mathrm{mach}} / \varepsilon$，一路飙升至 $100\%$！")
    ax1.loglog(eps_vals, err_piv, color=PALETTE["green"], linewidth=2.6, linestyle="--", marker="s", markersize=3.4, zorder=6,
               label=r"部分选主元 PLU：全程稳压在机器精度 $\lesssim 10^{-16}$！")
    ax1.axhline(1.0, color=PALETTE["orange"], linestyle=":", linewidth=1.6, zorder=3, label="相对误差 = 100%（解彻底报废）")
    ax1.axhline(np.finfo(float).eps, color=PALETTE["gray"], linestyle="-.", linewidth=1.3, zorder=3,
                label=r"IEEE-754 双精度机器精度 $\epsilon_{\mathrm{mach}} \approx 2.22 \times 10^{-16}$")
    ax1.annotate(
        r"灾难性抵消临界点 $\varepsilon \lesssim 10^{-16}$：" + "\n" + r"大乘数 $1/\varepsilon$ 直接吞掉小数 $1$，" + "\n" + r"把真解 $(1, 1)^\top$ 算成荒唐的 $(0, 1)^\top$！",
        xy=(1e-16, 1.0), xytext=(1e-11, 2e-3), arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.6),
        fontsize=8.1, color=PALETTE["dark"], linespacing=1.36, zorder=10,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.96)
    )
    ax1.invert_xaxis(); ax1.set_xlim(2e-1, 4e-18); ax1.set_ylim(5e-18, 6.0)
    ax1.set_xlabel(r"左上角主元尺度 $\varepsilon$（从左到右越来越接近 $0$）")
    ax1.set_ylabel(r"求解相对误差 $\|\hat{\mathbf{x}} - \mathbf{x}^*\|_\infty / \|\mathbf{x}^*\|_\infty$")
    ax1.set_title(r"为什么必须部分选主元（PLU）？$\left[\varepsilon, 1;\; 1, 1\right]\mathbf{x} = [1, 2]^\top$ 数值实测", fontsize=10.5, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=7.4, framealpha=0.96)

    P_sc, L_sc, U_sc = linalg.lu(DEMO_LU_MAT)
    PA_mat = P_sc.T @ DEMO_LU_MAT
    ax2.set_xlim(0.0, 15.2); ax2.set_ylim(0.0, 6.4); ax2.axis("off")

    def _draw_mat_grid(x0: float, y0: float, M: np.ndarray, title_m: str, mode: str) -> None:
        cell, n_sz = 1.02, M.shape[0]
        ax2.text(x0 + 0.5 * n_sz * cell, y0 + n_sz * cell + 0.34, title_m, ha="center", va="bottom", fontsize=9.8, fontweight="bold", color=PALETTE["dark"])
        for r in range(n_sz):
            for c in range(n_sz):
                val = M[r, c]
                cx, cy = x0 + c * cell, y0 + (n_sz - 1 - r) * cell
                if mode == "L":
                    fc, tc = ("#dbeafe", PALETTE["blue"]) if r == c else (("#ffedd5", "#c2410c") if r > c else ("#f8fafc", "#bbbbbb"))
                elif mode == "U":
                    fc, tc = ("#dcfce7", "#15803d") if r == c else (("#f0f9ff", PALETTE["dark"]) if r < c else ("#f8fafc", "#bbbbbb"))
                else:
                    fc, tc = ("#f1f5f9", PALETTE["dark"]) if abs(val) > 1e-12 else ("#f8fafc", "#aaaaaa")
                ax2.add_patch(FancyBboxPatch((cx + 0.04, cy + 0.04), cell - 0.08, cell - 0.08, boxstyle="round,pad=0.02", facecolor=fc, edgecolor="#94a3b8", linewidth=0.9))
                val_str = "0" if abs(val) < 1e-12 else (f"{val:.0f}" if abs(val - round(val)) < 1e-9 else f"{val:.2f}")
                ax2.text(cx + 0.5 * cell, cy + 0.5 * cell, val_str, ha="center", va="center", fontsize=8.6, color=tc,
                         fontweight=("bold" if (mode == "L" and r >= c) or (mode == "U" and r == c) else "normal"))

    _draw_mat_grid(0.25, 1.55, PA_mat, r"行置换后 $\mathbf{P}\mathbf{A}$", "PA")
    ax2.text(4.78, 3.55, "=", ha="center", va="center", fontsize=15, fontweight="bold", color=PALETTE["dark"])
    _draw_mat_grid(5.25, 1.55, L_sc, r"单位下三角 $\mathbf{L}$", "L")
    ax2.text(9.78, 3.55, r"$\times$", ha="center", va="center", fontsize=14, fontweight="bold", color=PALETTE["dark"])
    _draw_mat_grid(10.25, 1.55, U_sc, r"上三角 $\mathbf{U}$", "U")
    ax2.text(
        7.60, 0.72,
        r"• 橙格（$\mathbf{L}$ 严格下三角）：精确保存每步前向消元乘数 $\ell_{ij}$，彼此零串扰直接落座！" + "\n" +
        r"• 蓝格（$\mathbf{L}$ 对角线恒为 $1$）与绿格（$\mathbf{U}$ 对角主元 $2, 2, 2, 5$）：选大主元确保数值稳健！",
        ha="center", va="center", fontsize=8.0, color=PALETTE["dark"], linespacing=1.42,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.96)
    )
    ax2.set_title(r"$\mathbf{PA} = \mathbf{LU}$ 三角分解解剖（例题 12.2：首元为 $0$ 触发自动选主元！）", fontsize=10.5, fontweight="bold")

    fig.suptitle(r"第 12 章核心直觉（二）：部分选主元 $\mathbf{PA} = \mathbf{LU}$ 的数值稳健性与结构解剖", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch12_lu_pivoting_stability.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_four_fundamental_subspaces()
    plot_lu_pivoting_stability()
```

---

## 7. 本章小结与分级刻意练习

### 核心脉络与 4 条记忆锚点
1. **RREF 唯一性与行变换守恒清单**：任何矩阵的行最简形 $\mathrm{rref}(\mathbf{A})$ 唯一确定；初等行变换等价于左乘可逆矩阵，**保持行空间、零空间与列线性关系不变，但改变列空间与左零空间**——取列空间基务必回原矩阵 $\mathbf{A}$ 摘取主元列！
2. **解空间与秩不等式兵器库**：相容方程组 $\mathbf{Ax} = \mathbf{b}$ 的全部解构成仿射陪集 $\mathbf{x}_p + \ker(\mathbf{A})$；矩阵秩同时等于列秩、行秩、主元数与最小秩-1 外积和项数（$\mathbf{A} = \mathbf{CR}_0$）；用秩-零化度一举拿下 **Sylvester**（$\mathrm{rank}(\mathbf{A})+\mathrm{rank}(\mathbf{B})-k \le \mathrm{rank}(\mathbf{AB})$）与 **Frobenius** 两大核心秩不等式，并牢记复矩阵保秩须用共轭转置 $\mathbf{A}^*\mathbf{A}$！
3. **PLU 分解的代数奇迹与数值底线**：反向还原的消元矩阵积 $\mathbf{L} = \mathbf{M}_1^{-1}\cdots\mathbf{M}_{n-1}^{-1}$ 因 $\mathbf{e}_j^\top\mathbf{m}_k = 0$（$j < k$）零串扰直接装入原始乘数；部分选主元 $\mathbf{PA} = \mathbf{LU}$ 既绕过零主元死胡同，又将乘数压在 $|\ell_{ik}| \le 1$ 彻底消除小主元浮点崩盘。
4. **Strang 四大基本子空间与 Fredholm 择一**：$\mathbb{R}^n = \mathcal{C}(\mathbf{A}^\top) \oplus \mathcal{N}(\mathbf{A})$（正交，$r + (n-r)$）与 $\mathbb{R}^m = \mathcal{C}(\mathbf{A}) \oplus \mathcal{N}(\mathbf{A}^\top)$（正交，$r + (m-r)$），矩阵 $\mathbf{A}$ 在 $\mathcal{C}(\mathbf{A}^\top) \leftrightarrow \mathcal{C}(\mathbf{A})$ 之间是严格双射；方程 $\mathbf{Ax} = \mathbf{b}$ 有解当且仅当 $\mathbf{b} \perp \mathcal{N}(\mathbf{A}^\top)$！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题
1. **五大高频陷阱体检**（判断正误，假命题必须给出具体反例！）：
   - （a）若矩阵 $\mathbf{B}$ 由 $\mathbf{A}$ 经初等行变换得到，则 $\mathcal{C}(\mathbf{B}) = \mathcal{C}(\mathbf{A})$；
   - （b）只要 $n \times n$ 方阵 $\mathbf{A}$ 可逆，就一定存在无需行交换的 $\mathbf{A} = \mathbf{LU}$ 分解；
   - （c）对任意矩阵 $\mathbf{A} \in \mathbb{R}^{m \times n}$，若把右端项 $\mathbf{b}$ 乘以 $2$，方程组 $\mathbf{Ax} = 2\mathbf{b}$ 的特解加倍，但零空间 $\ker(\mathbf{A})$ 纹丝不动；
   - （d）存在非零矩阵 $\mathbf{A}, \mathbf{B} \in \mathbb{R}^{2 \times 2}$ 满足 $\mathbf{AB} = \mathbf{O}$，但 $\mathbf{BA} \neq \mathbf{O}$；
   - （e）若实矩阵 $\mathbf{A} \in \mathbb{R}^{m \times n}$ 列满秩（$\mathrm{rank}(\mathbf{A}) = n$），则 $n \times n$ 对称方阵 $\mathbf{A}^\top\mathbf{A}$ 必定可逆！
2. **用四大子空间解释“无解证书”**：在例题 12.1 中（已知 $\mathcal{N}(\mathbf{A}^\top) = \mathrm{span}\{(1, -1, 1)^\top\}$），不重新做任何消元，1 秒判定以下两个右端项 $\mathbf{b}_1 = (2, 5, 3)^\top$ 与 $\mathbf{b}_2 = (2, 5, 4)^\top$ 各自对应的 $\mathbf{Ax} = \mathbf{b}$ 是否有解！

#### 🟡 计算与手推证明题
3. **利用 Frobenius 秩不等式秒证经典矩阵恒等式**：
   设 $n \times n$ 矩阵 $\mathbf{A}$ 满足 $\mathrm{rank}(\mathbf{A}^2) = \mathrm{rank}(\mathbf{A})$。证明对一切整数 $k \ge 2$，恒有：
   $$\mathrm{rank}(\mathbf{A}^k) = \mathrm{rank}(\mathbf{A})$$
   *(提示：对三元组 $(\mathbf{A}, \mathbf{A}, \mathbf{A}^{k-2})$ 套用 Frobenius 秩不等式做归纳！)*
4. **对称矩阵的 $LDL^\top$ 分解**：
   设对称矩阵 $\mathbf{A} = \mathbf{A}^\top \in \mathbb{R}^{n \times n}$ 存在无行交换且主元全非零的唯一分解 $\mathbf{A} = \mathbf{L}\mathbf{U}$（$\mathbf{L}$ 单位下三角、$\mathbf{U}$ 上三角）。记对角矩阵 $\mathbf{D} := \mathrm{diag}(u_{11}, \dots, u_{nn})$，将 $\mathbf{U}$ 写为 $\mathbf{D}\tilde{\mathbf{U}}$（$\tilde{\mathbf{U}}$ 单位上三角）。利用 LU 唯一性 3 行证明：必有 $\tilde{\mathbf{U}} = \mathbf{L}^\top$，即对称阵必有对称分解 **$\mathbf{A} = \mathbf{L}\mathbf{D}\mathbf{L}^\top$**！（*直接为第 16 章正定矩阵 **Cholesky 分解 $\mathbf{A} = \tilde{\mathbf{L}}\tilde{\mathbf{L}}^\top$** 铺平道路！*）
5. **Gauss-Jordan 实操求逆与左零空间**：
   构造矩阵 $\mathbf{A} = \begin{bmatrix} 1 & 2 & 1 \\ 2 & 5 & 4 \\ 1 & 3 & 4 \end{bmatrix}$。用增广行变换 $[\mathbf{A} \mid \mathbf{I}_3] \to [\mathbf{I}_3 \mid \mathbf{A}^{-1}]$ 手算求出 $\mathbf{A}^{-1}$，并用 $\mathbf{A}\mathbf{A}^{-1} = \mathbf{I}_3$ 逐元验算！

#### 🔵 Python 探索与验证题
6. 打开 [`scripts/ch12_linear_systems_lu_four_subspaces.py`](../scripts/ch12_linear_systems_lu_four_subspaces.py)：
   - 写一段基准计时代码（`time.perf_counter()`），取 $n = 400$ 的随机满秩方阵 $\mathbf{A}$ 与 $K = 80$ 个随机右端向量 $\mathbf{b}^{(j)}$，实测对比“每次调用 `np.linalg.solve(A, b)`（重复 $O(n^3)$ 分解）”与“先调用一次 `scipy.linalg.lu_factor(A)` 再循环调用 `scipy.linalg.lu_solve`（每次仅 $O(n^2)$）”的耗时差距，感受 $O(n^3)$ 降维到 $O(n^2)$ 的真实加速比！
   - 构造一个 $4 \times 4$ 奇异对称矩阵，用 SymPy 核验当存在零主元时 $\mathbf{A} = \mathbf{L}\mathbf{D}\mathbf{L}^\top$ 可能会失效，必须改用置换对角块分解。

---

<details>
<summary><strong>点击查看全部练习的分步参考解答（请先独立思考后再展开）</strong></summary>

#### 练习 1 解答
- **（a）假！** 行变换保持行空间和零空间不变，但会改变列空间！反例：$\mathbf{A} = \begin{bmatrix}1&1\\2&2\end{bmatrix} \to \mathbf{B} = \begin{bmatrix}1&1\\0&0\end{bmatrix}$，$\mathcal{C}(\mathbf{A}) = \mathrm{span}\{(1, 2)^\top\} \neq \mathrm{span}\{(1, 0)^\top\} = \mathcal{C}(\mathbf{B})$！
- **（b）假！** 反例：$\mathbf{A} = \begin{bmatrix}0 & 1 \\ 1 & 0\end{bmatrix}$ 可逆，但若写成 $\begin{bmatrix}1 & 0 \\ \ell & 1\end{bmatrix}\begin{bmatrix}u_{11} & u_{12} \\ 0 & u_{22}\end{bmatrix}$，左上角得 $u_{11} = 0$，于是第一列乘积必全为 $0$，绝不可能等于 $\begin{bmatrix}0 \\ 1\end{bmatrix}$！必须左乘置换矩阵写成 $\mathbf{PA} = \mathbf{LU}$！
- **（c）真！** 若 $\mathbf{Ax}_p = \mathbf{b}$，则 $\mathbf{A}(2\mathbf{x}_p) = 2\mathbf{b}$，故 $2\mathbf{x}_p$ 是新特解；而零空间 $\ker(\mathbf{A}) = \{\mathbf{x} : \mathbf{Ax} = \mathbf{0}\}$ 仅与 $\mathbf{A}$ 有关，丝毫不受右端项影响！
- **（d）真！** 反例：取 $\mathbf{A} = \begin{bmatrix}0 & 1 \\ 0 & 0\end{bmatrix},\; \mathbf{B} = \begin{bmatrix}1 & 0 \\ 0 & 0\end{bmatrix}$。直接相乘得 $\mathbf{AB} = \begin{bmatrix}0 & 0 \\ 0 & 0\end{bmatrix} = \mathbf{O}$，但 $\mathbf{BA} = \begin{bmatrix}0 & 1 \\ 0 & 0\end{bmatrix} \neq \mathbf{O}$！
- **（e）真！** 由定理 12.4（5）（实矩阵 Gram 保秩律），$\mathrm{rank}(\mathbf{A}^\top\mathbf{A}) = \mathrm{rank}(\mathbf{A}) = n$！而 $\mathbf{A}^\top\mathbf{A}$ 是 $n \times n$ 方阵，满秩即双射可逆！（*这是第 14 章最小二乘正规方程 $\mathbf{A}^\top\mathbf{A}\hat{\mathbf{x}} = \mathbf{A}^\top\mathbf{b}$ 存在唯一解的铁证！*）

#### 练习 2 解答
直接用左零空间基向量 $\mathbf{y}_1 = (1, -1, 1)^\top$ 与右端项做点积检验 Fredholm 条件 $\mathbf{y}_1^\top \mathbf{b} = 0$：
- 对 $\mathbf{b}_1 = (2, 5, 3)^\top$：$\mathbf{y}_1^\top \mathbf{b}_1 = 1\cdot 2 - 1\cdot 5 + 1\cdot 3 = \mathbf{0} \implies \mathbf{b}_1 \perp \mathcal{N}(\mathbf{A}^\top) \implies \mathbf{b}_1 \in \mathcal{C}(\mathbf{A})$，故 **$\mathbf{Ax} = \mathbf{b}_1$ 有解**（无穷多解）！
- 对 $\mathbf{b}_2 = (2, 5, 4)^\top$：$\mathbf{y}_1^\top \mathbf{b}_2 = 1\cdot 2 - 1\cdot 5 + 1\cdot 4 = \mathbf{1 \neq 0}$，$\mathbf{y}_1$ 本身就是无解铁证证书，故 **$\mathbf{Ax} = \mathbf{b}_2$ 无解**！

#### 练习 3 解答
对 $k \ge 2$ 用数学归纳法：
- **归纳基（$k = 2$）**：已知 $\mathrm{rank}(\mathbf{A}^2) = \mathrm{rank}(\mathbf{A})$，成立！
- **归纳步**：假设对 $k \ge 2$ 有 $\mathrm{rank}(\mathbf{A}^k) = \mathrm{rank}(\mathbf{A})$，欲证 $\mathrm{rank}(\mathbf{A}^{k+1}) = \mathrm{rank}(\mathbf{A})$。
  - 上界：由乘积秩上界，$\mathrm{rank}(\mathbf{A}^{k+1}) = \mathrm{rank}(\mathbf{A}\cdot\mathbf{A}^k) \le \mathrm{rank}(\mathbf{A}^k) = \mathrm{rank}(\mathbf{A})$；
  - 下界：对三元组 $(\mathbf{A},\; \mathbf{A},\; \mathbf{A}^{k-1})$ 应用 **Frobenius 秩不等式（定理 12.4（4））**：
    $$\mathrm{rank}(\mathbf{A}\cdot\mathbf{A}) + \mathrm{rank}(\mathbf{A}\cdot\mathbf{A}^{k-1}) \le \mathrm{rank}(\mathbf{A}) + \mathrm{rank}(\mathbf{A}\cdot\mathbf{A}\cdot\mathbf{A}^{k-1})$$
    即 $\mathrm{rank}(\mathbf{A}^2) + \mathrm{rank}(\mathbf{A}^k) \le \mathrm{rank}(\mathbf{A}) + \mathrm{rank}(\mathbf{A}^{k+1})$！
    将 $\mathrm{rank}(\mathbf{A}^2) = \mathrm{rank}(\mathbf{A})$ 与归纳假设 $\mathrm{rank}(\mathbf{A}^k) = \mathrm{rank}(\mathbf{A})$ 代入，两边消去一个 $\mathrm{rank}(\mathbf{A})$ 立得 $\mathrm{rank}(\mathbf{A}) \le \mathrm{rank}(\mathbf{A}^{k+1})$！
  两界夹死，故 $\mathrm{rank}(\mathbf{A}^{k+1}) = \mathrm{rank}(\mathbf{A})$！$\blacksquare$

#### 练习 4 解答
将 $\mathbf{U} = \mathbf{D}\tilde{\mathbf{U}}$ 代入 $\mathbf{A} = \mathbf{L}\mathbf{U}$ 得 $\mathbf{A} = \mathbf{L}\mathbf{D}\tilde{\mathbf{U}}$（其中 $\mathbf{L}$ 单位下三角、$\tilde{\mathbf{U}}$ 单位上三角、$\mathbf{D}$ 可逆对角阵，故 $\mathbf{A}$ 可逆）。
两边同取转置并利用 $\mathbf{A}^\top = \mathbf{A}$ 与 $\mathbf{D}^\top = \mathbf{D}$：
$$\mathbf{A} = \mathbf{A}^\top = (\mathbf{L}\mathbf{D}\tilde{\mathbf{U}})^\top = \tilde{\mathbf{U}}^\top \mathbf{D} \mathbf{L}^\top = \underbrace{\tilde{\mathbf{U}}^\top}_{\text{单位下三角}} \cdot \underbrace{(\mathbf{D}\mathbf{L}^\top)}_{\text{上三角}}$$
这给出了可逆阵 $\mathbf{A}$ 的第二套“单位下三角 $\times$ 上三角”分解！由 **LU 分解唯一性（定理 12.5（3））**，必有 $\tilde{\mathbf{U}}^\top = \mathbf{L} \implies \tilde{\mathbf{U}} = \mathbf{L}^\top$，因此 **$\mathbf{A} = \mathbf{L}\mathbf{D}\mathbf{L}^\top$**！$\blacksquare$

#### 练习 5 解答
将 $[\mathbf{A} \mid \mathbf{I}_3]$ 做初等行变换：
$$\left[\begin{array}{ccc|ccc} 1 & 2 & 1 & 1 & 0 & 0 \\ 2 & 5 & 4 & 0 & 1 & 0 \\ 1 & 3 & 4 & 0 & 0 & 1 \end{array}\right] \xrightarrow[\;R_3-R_1\;]{R_2-2R_1} \left[\begin{array}{ccc|ccc} 1 & 2 & 1 & 1 & 0 & 0 \\ 0 & 1 & 2 & -2 & 1 & 0 \\ 0 & 1 & 3 & -1 & 0 & 1 \end{array}\right] \xrightarrow{R_3 - R_2} \left[\begin{array}{ccc|ccc} 1 & 2 & 1 & 1 & 0 & 0 \\ 0 & 1 & 2 & -2 & 1 & 0 \\ 0 & 0 & 1 & 1 & -1 & 1 \end{array}\right]$$
自底向上把主元上方清零（先 $R_2 - 2R_3,\; R_1 - R_3$，再 $R_1 - 2R_2$）：
$$\xrightarrow[\;R_1 - R_3\;]{R_2 - 2R_3} \left[\begin{array}{ccc|ccc} 1 & 2 & 0 & 0 & 1 & -1 \\ 0 & 1 & 0 & -4 & 3 & -2 \\ 0 & 0 & 1 & 1 & -1 & 1 \end{array}\right] \xrightarrow{R_1 - 2R_2} \left[\begin{array}{ccc|ccc} 1 & 0 & 0 & 8 & -5 & 3 \\ 0 & 1 & 0 & -4 & 3 & -2 \\ 0 & 0 & 1 & 1 & -1 & 1 \end{array}\right]$$
故 $\mathbf{A}^{-1} = \begin{bmatrix} 8 & -5 & 3 \\ -4 & 3 & -2 \\ 1 & -1 & 1 \end{bmatrix}$！逐元验算：
$$\mathbf{A}\mathbf{A}^{-1} = \begin{bmatrix} 1 & 2 & 1 \\ 2 & 5 & 4 \\ 1 & 3 & 4 \end{bmatrix}\begin{bmatrix} 8 & -5 & 3 \\ -4 & 3 & -2 \\ 1 & -1 & 1 \end{bmatrix} = \begin{bmatrix} 8-8+1 & -5+6-1 & 3-4+1 \\ 16-20+4 & -10+15-4 & 6-10+4 \\ 8-12+4 & -5+9-4 & 3-6+4 \end{bmatrix} = \mathbf{I}_3 \qquad \blacksquare$$

#### 练习 6 解答
实测在 $n = 400,\; K = 80$ 时，重复调用 80 次完整 `np.linalg.solve`（总运算约 $80 \times \frac{2}{3}n^3$）耗时明显高于先调用一次 `scipy.linalg.lu_factor` 再循环 80 次 `lu_solve`（总运算约 $\frac{2}{3}n^3 + 80 \times 2n^2$），通常能实测出 **15~40 倍** 的速度差距！对奇异或首元为零的对称阵（如 $\begin{bmatrix}0 & 1 \\ 1 & 0\end{bmatrix}$），任何普通行交换都会破坏对称性，因此工业数值库（如 LAPACK 的 Bunch-Kaufman 算法）采用对称双侧置换 $\mathbf{P}\mathbf{A}\mathbf{P}^\top = \mathbf{L}\mathbf{D}\mathbf{L}^\top$（允许 $\mathbf{D}$ 含 $2\times 2$ 对称对角块）！

</details>
