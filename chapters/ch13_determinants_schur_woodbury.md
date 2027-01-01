# 第 13 章：行列式、分块矩阵、Schur 补与 Woodbury 恒等式

> **第 3 卷 · 线性代数与矩阵论（4 / 9）**

---

## 1. 章节导读与知识坐标

- **前置依赖**：[第 10 章：向量空间、子空间、基与维数](./ch10_vector_spaces_subspaces_basis.md)（线性无关与基）、[第 11 章：线性映射、矩阵表示、基变换与对偶空间](./ch11_linear_maps_matrices_dual.md)（相似变换 $\mathbf{P}^{-1}\mathbf{A}\mathbf{P}$、矩阵乘法的四种视角与多线性直觉），以及 [第 12 章：线性方程组、高斯消元、LU 分解与四大子空间](./ch12_linear_systems_lu_four_subspaces.md)（三类初等行变换、PLU 分解 $\mathbf{PA}=\mathbf{LU}$ 与矩阵秩的等价刻画）。
- **本章核心问题**：
  1. 我们在中学只见过二阶 $ad-bc$ 或三阶对角线法则，但推广到任意 $n \times n$ 方阵时：**行列式（Determinant）**究竟是一个怎样的数学怪物？为什么只需短短**三条几何公理**（多重线性、交替性、单位归一化），就能把 $n!$ 项的 Leibniz 展开公式唯一锁死，并顺手给出 $\det(\mathbf{AB})=\det(\mathbf{A})\det(\mathbf{B})$、可逆性判据以及矩阵秩的**第 5 个等价定义**？
  2. 当一个大矩阵按结构划分为 $2 \times 2$ **分块矩阵（Block Matrix）** $\mathbf{M} = \begin{bmatrix}\mathbf{A} & \mathbf{B} \\ \mathbf{C} & \mathbf{D}\end{bmatrix}$ 时，把高斯消元直接升格为**分块消元**，为什么自然会蹦出一个贯穿现代矩阵论与统计学论文的残差块——**Schur 补（Schur Complement）** $\mathbf{S} = \mathbf{D} - \mathbf{C}\mathbf{A}^{-1}\mathbf{B}$？为什么千万不能把标量 $2\times 2$ 行列式照搬成 $\det(\mathbf{AD}-\mathbf{BC})$？
  3. 如果已经拥有 $n \times n$ 大矩阵的逆 $\mathbf{A}^{-1}$（或 $\mathbf{A}$ 是容易求逆的对角阵），现在给 $\mathbf{A}$ 叠加了一个低秩修正 $\mathbf{U}\mathbf{C}\mathbf{V}$（其中 $k \ll n$），为什么无需重新花 $O(n^3)$ 代价求逆，就能靠 **Sherman-Morrison-Woodbury 恒等式** 和 **矩阵行列式引理** 在 $O(nk^2 + k^3)$ 时间内算出**分毫不差**的新逆矩阵与新行列式？
- **本章知识清单**：
  - **行列式公理化体系**：有向体积几何直觉、Weierstrass 三大公理、六大行性质推演、对称群 $S_n$ 与排列符号 $\mathrm{sgn}(\sigma)$ 的无漏洞证明、**Leibniz 展开公式的存在唯一性**；
  - **行列式三大黄金法则**：可逆性充要判据、**乘积法则 $\det(\mathbf{AB})=\det(\mathbf{A})\det(\mathbf{B})$**、**转置不变性 $\det(\mathbf{A}^\top)=\det(\mathbf{A})$**、相似不变性与 PLU $O(n^3)$ 计算法，以及**跨章闭环 Ch 12——矩阵秩第 5 等价定义（最高阶非零子式）**；
  - **Laplace 展开、伴随矩阵与 Cramer 法则**：代数余子式、正行展开与错行归零、$\mathbf{A}\,\mathrm{adj}(\mathbf{A}) = \det(\mathbf{A})\mathbf{I}_n$、Cramer 法则双证法与 **Vandermonde 行列式**；
  - **分块矩阵与 Schur 补全套定理**：分块三角行列式引理、**分块 Aitken LDU 分解**、Schur 分块行列式公式（附非交换陷阱剖析）、**Guttman 秩可加公式**、**Banachiewicz 分块求逆公式**，以及**跨章闭环 Ch 12——无行交换 LU 分解存在的顺序主子式充要条件**；
  - **矩阵行列式引理与 Woodbury 恒等式**：用同一母矩阵双路 Schur 消元一箭双雕严证**广义矩阵行列式引理**、**Sylvester 行列式恒等式 $\det(\mathbf{I}_n + \mathbf{UV}) = \det(\mathbf{I}_k + \mathbf{VU})$**、**Sherman-Morrison-Woodbury 求逆恒等式**及 **Push-through 恒等式**。

---

## 2. 从已知出发：把“面积公式”和“高斯消元”推向终极形态

回想两件你早已熟悉的事情，它们将直接引出本章的两大支柱：

1. **旧锚点一（二阶叉积面积 $\to$ $n$ 维有向体积）**：
   高中解析几何里，平面上两个向量 $\mathbf{a}_1 = (a, c)^\top,\; \mathbf{a}_2 = (b, d)^\top$ 张成的平行四边形面积等于 $|ad - bc|$。如果把它们竖着拼成 $2 \times 2$ 矩阵 $\mathbf{A} = \begin{bmatrix}a & b \\ c & d\end{bmatrix}$，这个数 $ad - bc$ 就是二阶行列式！它不仅测量面积，连正负号都有几何含义：$\mathbf{a}_1$ 逆时针扫向 $\mathbf{a}_2$ 取正，被镜像翻成顺时针就取负。一旦推广到任意 $n$ 维空间，如何抛开低维肉眼画图，用纯代数公理锁死这个“有向体积缩放倍率”？这就是 **4.1–4.3 节** 的使命。
2. **旧锚点二（标量消元 $\to$ 分块消元与低秩更新）**：
   在第 12 章我们用初等行变换把 $2 \times 2$ 标量矩阵 $\begin{bmatrix}a & b \\ c & d\end{bmatrix}$（$a \neq 0$）消成上三角：第二行减去第一行的 $c/a$ 倍，右下角残留的新主元恰好是 $s = d - c a^{-1} b$！
   现在大胆把这四个数字 $a, b, c, d$ 全部升级为**矩阵子块** $\mathbf{A}, \mathbf{B}, \mathbf{C}, \mathbf{D}$——只要牢记矩阵乘法**不可交换**（必须严格区分左乘还是右乘！），那个右下角残差块瞬间长成 **$\mathbf{S} = \mathbf{D} - \mathbf{C}\mathbf{A}^{-1}\mathbf{B}$**，这就是响彻现代数学的 **Schur 补**！由这一个简单动作出发，分块行列式、分块求逆、顺序主子式 LU 判据、矩阵行列式引理与 Woodbury 恒等式会像多米诺骨牌一样全线倒下！

---

## 3. 核心直觉与几何图像

### 直觉 1：行列式的几何灵魂 = 有向体积缩放倍率 + 空间定向开关
请先凝视后文**图 1**（左图 2D 四象限画廊 + 右图 3D 平行六面体）：
- **绝对值 $|\det(\mathbf{A})|$ 管“胖瘦”**：在 $\mathbb{R}^2$ 里，单位正方形（面积 $1$）的边是标准基 $\mathbf{e}_1, \mathbf{e}_2$；经矩阵 $\mathbf{A}$ 变换后，它们变成矩阵的两列 $\mathbf{a}_1, \mathbf{a}_2$，单位正方形变成平行四边形，面积精准缩放为 $|\det(\mathbf{A})|$ 倍！在 $\mathbb{R}^3$ 里（图 1 右图），单位立方体（体积 $1$）变成以三列 $\mathbf{b}_1, \mathbf{b}_2, \mathbf{b}_3$ 为棱的平行六面体，体积等于“绿底面积 $\|\mathbf{b}_1 \times \mathbf{b}_2\| \times$ 垂直高 $h$” $= |\det(\mathbf{B})|$！
- **正负号 $\mathrm{sgn}(\det\mathbf{A})$ 管“左右手翻面”**：图 1 左下角的 $\mathbf{A}_2$ 把原本从蓝箭头 $\mathbf{a}_1$ **逆时针**转到橙箭头 $\mathbf{a}_2$ 的平面像翻煎饼一样翻了个面，变成了**顺时针**旋转，于是 $\det(\mathbf{A}_2) = -1.60 < 0$！
- **零行列式 $\det(\mathbf{A}_0) = 0$ 管“维度坍缩”**：图 1 右下角两列共线，整个二维平面被一巴掌拍扁成一维直线，面积归零——信息永久丢失，矩阵不可逆！
- **剪切不变性 $\det(\mathbf{E}) = 1$（整套消元算法的心脏！）**：图 1 右上角把单位正方形推斜成绿色平行四边形，**底边没变、垂直高度没变，所以面积纹丝不动**！在代数里，这恰恰对应高斯消元的第三类行变换“把一行的倍数加到另一行”**绝不改变行列式**！

### 直觉 2：为什么 Woodbury 恒等式能“把 $n \times n$ 大求逆压扁成 $k \times k$ 小求逆”？
请提前一览后文**图 2 左图**的双路流程图：
很多读者初读论文看到 **Woodbury 恒等式** $(\mathbf{A}+\mathbf{UCV})^{-1} = \mathbf{A}^{-1} - \mathbf{A}^{-1}\mathbf{U}(\mathbf{C}^{-1}+\mathbf{V}\mathbf{A}^{-1}\mathbf{U})^{-1}\mathbf{V}\mathbf{A}^{-1}$，只觉得像天外来客、背了就忘。其实它背后藏着一个惊人的几何/代数魔法：
- 构造一个 $(n+k) \times (n+k)$ 的“母矩阵” $\mathbf{M} = \begin{bmatrix}\mathbf{A} & \mathbf{U} \\ -\mathbf{V} & \mathbf{C}^{-1}\end{bmatrix}$；
- **走右路（先消右下角小块 $\mathbf{C}^{-1}$）**：残留的左上 Schur 补恰好是我们想求逆的大阵 $\mathbf{A} + \mathbf{U}\mathbf{C}\mathbf{V}$，因此大矩阵 $\mathbf{M}^{-1}$ 的左上块正是 $(\mathbf{A}+\mathbf{UCV})^{-1}$；
- **走左路（先消左上角已知可逆块 $\mathbf{A}$）**：残留的右下 Schur 补是一个区区 **$k \times k$ 的袖珍小矩阵** $\mathbf{C}^{-1} + \mathbf{V}\mathbf{A}^{-1}\mathbf{U}$！此时算出 $\mathbf{M}^{-1}$ 的左上块，只须对这个 $k \times k$ 袖珍小矩阵求逆！
- 同一个矩阵的逆矩阵唯一，左右两路算出的左上块必然分毫不差——**Woodbury 恒等式与矩阵行列式引理瞬间同时诞生**！图 2 右图的实测数据更是令人震撼：当 $n = 2200,\; k = 10$ 时，Woodbury 比直接解稠密线性方程组快出 **380 多倍**，且解的相对误差仅为 $4.27 \times 10^{-15}$（零近似误差，精确到机器精度）！

---

## 4. 严谨定义、核心定理与无跳步推导

### 4.1 行列式的公理化定义与存在唯一性

为了不依赖低维直观、严格覆盖任意维数 $n \ge 1$ 及任意数域 $\mathbb{F}$（$\mathbb{R}$ 或 $\mathbb{C}$），我们采用 **Weierstrass 公理化定义**：把方阵 $\mathbf{A} \in \mathbb{F}^{n \times n}$ 按行写为行向量组 $\mathbf{A} = \begin{bmatrix}\mathbf{r}_1^\top \\ \vdots \\ \mathbf{r}_n^\top\end{bmatrix}$，将其行列式定义为满足三条极简几何公理的函数。

**定义 13.1（行列式函数，Determinant Function）**
称映射 $D : \mathbb{F}^{n \times n} \to \mathbb{F}$（记作 $D(\mathbf{A}) = D(\mathbf{r}_1^\top, \dots, \mathbf{r}_n^\top)$）为 $n$ 阶**行列式函数**，若它同时满足以下三条公理：
1. **（多重线性性，Multilinearity）** 固定其余 $n - 1$ 行，对任意一行 $\mathbf{r}_i^\top$ 都是线性的：对一切标量 $\alpha, \beta \in \mathbb{F}$ 及向量 $\mathbf{u}, \mathbf{v} \in \mathbb{F}^n$，
   $$D(\dots, \alpha\mathbf{u}^\top + \beta\mathbf{v}^\top, \dots) = \alpha\,D(\dots, \mathbf{u}^\top, \dots) + \beta\,D(\dots, \mathbf{v}^\top, \dots)$$
2. **（交替性，Alternating）** 若 $\mathbf{A}$ 中存在两行完全相同（$\exists\, i \neq j$ 使 $\mathbf{r}_i^\top = \mathbf{r}_j^\top$），则：
   $$D(\mathbf{A}) = 0$$
3. **（归一化，Normalization）** 单位矩阵的行列式恒为 $1$：
   $$D(\mathbf{I}_n) = 1$$

*(直觉对应：公理 1 = 单条棱拉长 $\alpha$ 倍，体积放大 $\alpha$ 倍；公理 2 = 两条棱重合压扁，体积归零；公理 3 = 标准单位超立方体的体积为 $1$！)*

---

**定理 13.1（三大公理直接推演的六大行性质）**
任何满足定义 13.1 的函数 $D$ 自动具有以下六条性质：
1. **（含零行归零）** 若 $\mathbf{A}$ 有某一行全为 $\mathbf{0}^\top$，则 $D(\mathbf{A}) = 0$；
2. **（交换两行变号 / 反对称性）** 交换 $\mathbf{A}$ 的第 $i$ 行与第 $j$ 行（$i \neq j$）得到矩阵 $\mathbf{A}'$，则 $D(\mathbf{A}') = -D(\mathbf{A})$；
3. **（两行成比例归零）** 若某两行满足 $\mathbf{r}_i^\top = c\,\mathbf{r}_j^\top$（$i \neq j$），则 $D(\mathbf{A}) = 0$；
4. **（倍加行变换不变性 / 剪切守恒）** 将第 $j$ 行的 $c$ 倍加到第 $i$ 行（$i \neq j$）不改变行列式：$D(\mathbf{E}_{ij}(c)\mathbf{A}) = D(\mathbf{A})$；
5. **（初等矩阵的行列式与左乘初等阵法则）** 对 Ch 12 定义的三类初等矩阵：
   $$D(\mathbf{P}_{ij}) = -1, \qquad D(\mathbf{D}_i(c)) = c, \qquad D(\mathbf{E}_{ij}(c)) = 1$$
   且对**任意**初等矩阵 $\mathbf{E}$ 与**任意**方阵 $\mathbf{A}$，恒有 $D(\mathbf{E}\mathbf{A}) = D(\mathbf{E})\,D(\mathbf{A})$；
6. **（三角矩阵行列式）** 若 $\mathbf{T} \in \mathbb{F}^{n \times n}$ 为上三角或下三角矩阵，则 $D(\mathbf{T}) = \prod_{i=1}^n t_{ii}$（主对角元之积）。

**完整无跳步证明**：
1. **证（1）**：把零行写成 $0 \cdot \mathbf{0}^\top$，由公理 1（多重线性性）提出标量 $0$，得 $D(\dots, \mathbf{0}^\top, \dots) = 0 \cdot D(\dots, \mathbf{0}^\top, \dots) = 0$。
2. **证（2）**：令第 $i$ 行和第 $j$ 行同时取 $\mathbf{u}^\top + \mathbf{v}^\top$。由公理 2（两行相同）知其值为 $0$；再用公理 1 对第 $i$ 行与第 $j$ 行逐次展开为 4 项：
   $$0 = D(\dots, \mathbf{u}^\top+\mathbf{v}^\top, \dots, \mathbf{u}^\top+\mathbf{v}^\top, \dots) = \underbrace{D(\dots,\mathbf{u}^\top,\dots,\mathbf{u}^\top,\dots)}_{=\,0\text{（公理 2）}} + D(\dots,\mathbf{u}^\top,\dots,\mathbf{v}^\top,\dots) + D(\dots,\mathbf{v}^\top,\dots,\mathbf{u}^\top,\dots) + \underbrace{D(\dots,\mathbf{v}^\top,\dots,\mathbf{v}^\top,\dots)}_{=\,0\text{（公理 2）}}$$
   移项即得 $D(\dots, \mathbf{v}^\top, \dots, \mathbf{u}^\top, \dots) = -D(\dots, \mathbf{u}^\top, \dots, \mathbf{v}^\top, \dots)$！
3. **证（3）**：由公理 1 提出 $c$ 后剩余两行均为 $\mathbf{r}_j^\top$，由公理 2 立得 $c \cdot 0 = 0$。
4. **证（4）**：用公理 1 拆分第 $i$ 行的 $\mathbf{r}_i^\top + c\mathbf{r}_j^\top$：
   $$D(\dots, \mathbf{r}_i^\top + c\mathbf{r}_j^\top, \dots, \mathbf{r}_j^\top, \dots) = D(\dots, \mathbf{r}_i^\top, \dots, \mathbf{r}_j^\top, \dots) + c\,\underbrace{D(\dots, \mathbf{r}_j^\top, \dots, \mathbf{r}_j^\top, \dots)}_{=\,0\text{（公理 2）}} = D(\mathbf{A})$$
5. **证（5）**：将 $\mathbf{A} = \mathbf{I}_n$ 分别代入性质（2）、公理 1（单行乘 $c$）及性质（4），立得 $D(\mathbf{P}_{ij}) = -D(\mathbf{I}_n) = -1$、$D(\mathbf{D}_i(c)) = c\,D(\mathbf{I}_n) = c$、$D(\mathbf{E}_{ij}(c)) = D(\mathbf{I}_n) = 1$；再对任意 $\mathbf{A}$ 分别应用同样三条性质，即得 $D(\mathbf{P}_{ij}\mathbf{A}) = -D(\mathbf{A}) = D(\mathbf{P}_{ij})D(\mathbf{A})$、$D(\mathbf{D}_i(c)\mathbf{A}) = c\,D(\mathbf{A}) = D(\mathbf{D}_i(c))D(\mathbf{A})$、$D(\mathbf{E}_{ij}(c)\mathbf{A}) = D(\mathbf{A}) = D(\mathbf{E}_{ij}(c))D(\mathbf{A})$！
6. **证（6）**：先看上三角矩阵 $\mathbf{T}$：
   - **情形 A（存在某个对角元 $t_{kk} = 0$）**：取最大的使 $t_{kk} = 0$ 的行号 $k$。如果 $k = n$，第 $n$ 行全零，由（1）知 $D(\mathbf{T}) = 0 = \prod t_{ii}$；如果 $k < n$，则对所有 $j > k$ 有 $t_{jj} \neq 0$，反复用倍加行变换（性质 4，不改 $D$）自底向上把第 $k$ 行在第 $k+1, \dots, n$ 列的元素全消为 $0$，于是第 $k$ 行变全零行，由（1）得 $D(\mathbf{T}) = 0 = \prod t_{ii}$！
   - **情形 B（所有对角元 $t_{ii} \neq 0$）**：反复用倍加行变换（性质 4，不改 $D$）自底向上把主对角线上方所有非零元清零，化为对角矩阵 $\mathrm{diag}(t_{11}, \dots, t_{nn})$；再逐行套用公理 1 提出每个 $t_{ii}$ 并用公理 3，立得 $D(\mathbf{T}) = \left(\prod_{i=1}^n t_{ii}\right)D(\mathbf{I}_n) = \prod_{i=1}^n t_{ii}$！
   下三角矩阵只需改按自顶向下消去主对角线下方非零元，推理完全对称！$\blacksquare$

---

#### 排列符号的零漏洞构造与 Leibniz 存在唯一性定理

仅靠定义 13.1，我们还必须回答两个根本问题：**满足三条公理的函数一定存在吗？如果存在，它是唯一的吗？** 为此我们需要引入**对称群（Symmetric Group）** $S_n$——即集合 $\{1, 2, \dots, n\}$ 上所有双射（**排列，Permutation**）$\sigma : \{1, \dots, n\} \to \{1, \dots, n\}$ 组成的集合（共有 $n!$ 个元素）。

**引理 13.1（排列符号 $\mathrm{sgn}(\sigma)$ 的良定义性与同态律）**
引入 $n$ 个形式变元 $x_1, \dots, x_n$ 及范德蒙德多项式 $\Delta(x_1, \dots, x_n) := \prod_{1 \le i < j \le n} (x_j - x_i)$。对任意排列 $\sigma \in S_n$，定义其**符号（Sign / Parity）** $\mathrm{sgn}(\sigma) \in \{+1, -1\}$ 为满足下式的唯一常数：
$$\Delta\bigl(x_{\sigma(1)}, \dots, x_{\sigma(n)}\bigr) = \mathrm{sgn}(\sigma)\,\Delta(x_1, \dots, x_n)$$
则以下四条性质严格成立：
1. **逆序数等价公式**：$\mathrm{sgn}(\sigma) = (-1)^{\mathrm{inv}(\sigma)}$，其中 $\mathrm{inv}(\sigma) := \#\{(i, j) : 1 \le i < j \le n \text{ 且 } \sigma(i) > \sigma(j)\}$ 是排列 $\sigma$ 的**逆序数（Inversion Number）**；
2. **乘法同态律**：对任意 $\sigma, \tau \in S_n$，恒有 $\mathrm{sgn}(\sigma \circ \tau) = \mathrm{sgn}(\sigma)\,\mathrm{sgn}(\tau)$；
3. **逆排列同号**：$\mathrm{sgn}(\sigma^{-1}) = \mathrm{sgn}(\sigma)$；
4. **对换必变号**：若 $\tau = (p, q)$ 是只交换 $p \neq q$ 两元素的**对换（Transposition）**，则 $\mathrm{sgn}(\tau) = -1$！

**完整无跳步证明**：
1. 比较 $\prod_{1\le i < j \le n}(x_{\sigma(j)} - x_{\sigma(i)})$ 与 $\prod_{1\le a < b \le n}(x_b - x_a)$：因为 $\sigma$ 是双射，每个无序对 $\{a, b\}$（$a < b$）恰好对应唯一一对 $i < j$ 使 $\{\sigma(i), \sigma(j)\} = \{a, b\}$！若 $\sigma(i) < \sigma(j)$ 则该因子正是 $+(x_b - x_a)$；若 $\sigma(i) > \sigma(j)$（构成一个逆序对！）则该因子恰好变号为 $-(x_b - x_a)$！累乘所有无序对立得 $\Delta(x_{\sigma(1)}, \dots, x_{\sigma(n)}) = (-1)^{\mathrm{inv}(\sigma)}\Delta(x_1, \dots, x_n)$！
2. **证同态律（2 行封神！）**：先后按 $\tau$ 再按 $\sigma$ 重排变元：
   $$\mathrm{sgn}(\sigma\circ\tau)\,\Delta(x_1,\dots,x_n) = \prod_{i<j}\bigl(x_{\sigma(\tau(j))} - x_{\sigma(\tau(i))}\bigr) \stackrel{\text{令 }y_k:=x_{\sigma(k)}}{=} \Delta(y_{\tau(1)},\dots,y_{\tau(n)}) = \mathrm{sgn}(\tau)\,\Delta(y_1,\dots,y_n) = \mathrm{sgn}(\tau)\mathrm{sgn}(\sigma)\,\Delta(x_1,\dots,x_n)$$
   消去非零多项式 $\Delta$ 立得 $\mathrm{sgn}(\sigma\circ\tau) = \mathrm{sgn}(\sigma)\mathrm{sgn}(\tau)$！
3. **证（3）**：取 $\tau = \sigma^{-1}$，因恒等排列 $\mathrm{id}$ 逆序数为 $0$ 故 $\mathrm{sgn}(\mathrm{id}) = 1$，由（2）得 $\mathrm{sgn}(\sigma)\mathrm{sgn}(\sigma^{-1}) = 1 \implies \mathrm{sgn}(\sigma^{-1}) = \mathrm{sgn}(\sigma)$！
4. **证（4）**：设 $p < q$，直接清点对换 $\tau = (p, q)$ 的逆序对：
   - 因子 $(x_q - x_p)$ 变成 $(x_p - x_q)$，贡献 **1** 个负号；
   - 对任意夹在中间的 $m \in (p, q)$，配对因子 $(x_m - x_p)(x_q - x_m)$ 变成 $(x_m - x_q)(x_p - x_m) = (-(x_q - x_m))(-(x_m - x_p))$，**两个负号精准相消**！
   - 其余不含 $p, q$ 或位于 $(p, q)$ 同侧的因子完全不改号！
   综上总变号次数恰好是奇数（净 $-1$），即 $\mathrm{sgn}(\tau) = -1$！$\blacksquare$

*(💡 导师赞叹：多少教材在“把任意排列拆成对换乘积后，对换个数的奇偶性唯一不变”这一步一笔带过，而借范德蒙德多项式 $\Delta$ 仅用 4 行就做到了天衣无缝、绝无循环！)*

---

**定理 13.2（行列式的存在唯一性与 Leibniz 展开公式）**
在 $\mathbb{F}^{n \times n}$ 上满足定义 13.1 三条公理的行列式函数**存在且唯一**，它必由 **Leibniz 展开公式** 给出：
$$\det(\mathbf{A}) = \sum_{\sigma \in S_n} \mathrm{sgn}(\sigma) \prod_{i=1}^{n} a_{i, \sigma(i)}$$

**完整无跳步证明**：
- **第一部分：唯一性（假定 $D$ 满足三条公理，推导出它必须是 Leibniz 公式！）**
  把 $\mathbf{A}$ 的第 $i$ 行按标准基行向量 $\mathbf{e}_1^\top, \dots, \mathbf{e}_n^\top$ 展开：$\mathbf{r}_i^\top = \sum_{j_i = 1}^{n} a_{i, j_i} \mathbf{e}_{j_i}^\top$（$i = 1, \dots, n$）。
  对全部 $n$ 行依次施用公理 1（多重线性性），展开为全部 $n^n$ 个多重指标 $(j_1, \dots, j_n) \in \{1, \dots, n\}^n$ 之和：
  $$D(\mathbf{A}) = \sum_{j_1=1}^n \cdots \sum_{j_n=1}^n a_{1, j_1} a_{2, j_2} \cdots a_{n, j_n}\, D\bigl(\mathbf{e}_{j_1}^\top, \mathbf{e}_{j_2}^\top, \dots, \mathbf{e}_{j_n}^\top\bigr)$$
  只要 $(j_1, \dots, j_n)$ 中存在两个相等下标 $j_p = j_q$（$p \neq q$），就有两行同为 $\mathbf{e}_{j_p}^\top$，由公理 2（交替性）立得该项 $D = 0$！因此非零项只能来自互不相同的排列 $\sigma \in S_n$（令 $j_i = \sigma(i)$）：
  $$D(\mathbf{A}) = \sum_{\sigma \in S_n} \left(\prod_{i=1}^n a_{i, \sigma(i)}\right) D\bigl(\mathbf{e}_{\sigma(1)}^\top, \dots, \mathbf{e}_{\sigma(n)}^\top\bigr)$$
  如何求 $D(\mathbf{e}_{\sigma(1)}^\top, \dots, \mathbf{e}_{\sigma(n)}^\top)$？任何排列 $\sigma$ 都可通过有限次对换 $\tau_1, \dots, \tau_m$ 排回自然序 $(1, 2, \dots, n)$（即 $\tau_m \cdots \tau_1 \sigma = \mathrm{id}$）。每做一次两行对换，由定理 13.1（2）行列式乘以 $-1$，同时由引理 13.1（2）（4）排列符号也乘以 $-1$！经过 $m$ 次对换变成 $\mathbf{I}_n$ 后：
  $$D\bigl(\mathbf{e}_{\sigma(1)}^\top, \dots, \mathbf{e}_{\sigma(n)}^\top\bigr) = (-1)^m D(\mathbf{I}_n) = \mathrm{sgn}(\sigma) \cdot 1 = \mathrm{sgn}(\sigma)$$
  代回即锁死 $D(\mathbf{A}) = \sum_{\sigma \in S_n} \mathrm{sgn}(\sigma) \prod_{i=1}^n a_{i, \sigma(i)}$！

- **第二部分：存在性（验证 Leibniz 显式公式确实满足定义 13.1 的全部三条公理！）**
  记 $L(\mathbf{A}) := \sum_{\sigma \in S_n} \mathrm{sgn}(\sigma) \prod_{i=1}^n a_{i, \sigma(i)}$。
  1. **多重线性性**：在求和的每一项 $\mathrm{sgn}(\sigma)\prod_{i=1}^n a_{i,\sigma(i)}$ 中，第 $k$ 行元素 $a_{k, \sigma(k)}$ 恰好出现一次且为一次幂，故对第 $k$ 行的线性组合 $\alpha\mathbf{u}^\top + \beta\mathbf{v}^\top$ 逐项拆分即得 $L(\dots, \alpha\mathbf{u}^\top+\beta\mathbf{v}^\top, \dots) = \alpha L(\dots,\mathbf{u}^\top,\dots) + \beta L(\dots,\mathbf{v}^\top,\dots)$；
  2. **归一化**：对 $\mathbf{I}_n$，$(\mathbf{I}_n)_{i,\sigma(i)} = \delta_{i,\sigma(i)}$，仅当 $\sigma = \mathrm{id}$ 时连乘为 $1$，其余所有 $\sigma \neq \mathrm{id}$ 必含零因子，故 $L(\mathbf{I}_n) = \mathrm{sgn}(\mathrm{id})\cdot 1 = 1$；
  3. **交替性（两两配对精确抵消法！）**：设 $\mathbf{A}$ 的第 $p$ 行与第 $q$ 行完全相同（$p \neq q$），即 $\forall j,\; a_{p,j} = a_{q,j}$。固定对换 $\tau = (p, q) \in S_n$。将 $S_n$ 精确划分为偶排列集 $A_n = \{\sigma : \mathrm{sgn}(\sigma) = +1\}$ 与奇排列集 $O_n = \{\sigma : \mathrm{sgn}(\sigma) = -1\}$；映射 $\sigma \mapsto \sigma \circ \tau$ 由引理 13.1（2）（4）满足 $\mathrm{sgn}(\sigma\circ\tau) = -\mathrm{sgn}(\sigma)$，构成 **$A_n \leftrightarrow O_n$ 之间的一一双射配对**！
     比较配对项 $\sigma$ 与 $\sigma' := \sigma \circ \tau$ 的乘积部分：对一切 $i \notin \{p, q\}$ 有 $\sigma'(i) = \sigma(i)$；而对 $p, q$ 有：
     $$a_{p, \sigma'(p)} a_{q, \sigma'(q)} = a_{p, \sigma(q)} a_{q, \sigma(p)} \stackrel{\mathbf{r}_p = \mathbf{r}_q}{=} a_{q, \sigma(q)} a_{p, \sigma(p)}$$
     即 $\prod_{i=1}^n a_{i,\sigma'(i)} = \prod_{i=1}^n a_{i,\sigma(i)}$，但两者符号 $\mathrm{sgn}(\sigma') = -\mathrm{sgn}(\sigma)$ 严格相反！因此 $L(\mathbf{A}) = \sum_{\sigma \in A_n} \bigl[\prod a_{i,\sigma(i)} - \prod a_{i,\sigma'(i)}\bigr] = 0$！$\blacksquare$

---

### 4.2 行列式的三大黄金法则与矩阵秩的第 5 等价定义

有了存在唯一性与初等矩阵左乘法则，行列式最强大的三条核心定理几乎水到渠成。

**定理 13.3（可逆性判据、乘积法则与转置不变性）**
对任意方阵 $\mathbf{A}, \mathbf{B} \in \mathbb{F}^{n \times n}$：
1. **（可逆性充要判据）** $\mathbf{A}$ 可逆 $\iff \det(\mathbf{A}) \neq 0$；
2. **（乘积法则 / Cauchy-Binet 方阵版）** $\det(\mathbf{A}\mathbf{B}) = \det(\mathbf{A})\,\det(\mathbf{B})$；
3. **（转置不变性）** $\det(\mathbf{A}^\top) = \det(\mathbf{A})$（在复矩阵下还有 $\det(\mathbf{A}^*) = \overline{\det(\mathbf{A})}$）。

**完整无跳步证明**：
1. **证（1）**：由 Ch 12，存在有限个初等矩阵 $\mathbf{E}_1, \dots, \mathbf{E}_s$ 使 $\mathbf{E}_s \cdots \mathbf{E}_1 \mathbf{A} = \mathbf{R} = \mathrm{rref}(\mathbf{A})$。反复套用定理 13.1（5）得：
   $$\det(\mathbf{R}) = \det(\mathbf{E}_s)\cdots\det(\mathbf{E}_1)\,\det(\mathbf{A})$$
   注意每个初等矩阵的行列式皆非零（$-1$、$c \neq 0$ 或 $1$）！
   - 若 $\mathbf{A}$ 可逆，则 $\mathbf{R} = \mathbf{I}_n$，左侧 $\det(\mathbf{R}) = 1 \neq 0$，故必有 $\det(\mathbf{A}) \neq 0$；
   - 若 $\mathbf{A}$ 不可逆，则 $\mathrm{rank}(\mathbf{A}) < n$，故 $\mathbf{R}$ 至少有一全零行，由定理 13.1（1）左侧 $\det(\mathbf{R}) = 0$，消去非零系数立得 $\det(\mathbf{A}) = 0$！
2. **证（2）**：分两种互斥情形：
   - **情形 1（$\mathbf{A}$ 不可逆）**：由 Ch 12 乘积秩上界，$\mathrm{rank}(\mathbf{AB}) \le \mathrm{rank}(\mathbf{A}) < n$，故 $\mathbf{AB}$ 也不可逆！由（1）知两边同为 $0$：$\det(\mathbf{AB}) = 0 = 0 \cdot \det(\mathbf{B}) = \det(\mathbf{A})\det(\mathbf{B})$！
   - **情形 2（$\mathbf{A}$ 可逆）**：因 $\mathrm{rref}(\mathbf{A}) = \mathbf{I}_n$，存在初等矩阵使 $\mathbf{E}_s\cdots\mathbf{E}_1 \mathbf{A} = \mathbf{I}_n \implies \mathbf{A} = \mathbf{E}_1^{-1}\cdots\mathbf{E}_s^{-1}$（有限个初等矩阵之积！记为 $\mathbf{A} = \mathbf{F}_1\cdots\mathbf{F}_s$）。反复应用定理 13.1（5）逐层脱壳：
     $$\det(\mathbf{AB}) = \det(\mathbf{F}_1\cdots\mathbf{F}_s\mathbf{B}) = \det(\mathbf{F}_1)\cdots\det(\mathbf{F}_s)\,\det(\mathbf{B}) = \det(\mathbf{F}_1\cdots\mathbf{F}_s)\,\det(\mathbf{B}) = \det(\mathbf{A})\,\det(\mathbf{B})$$
3. **证（3）**：记 $\mathbf{A}^\top$ 的 $(i, j)$ 元为 $a'_{ij} = a_{ji}$。代入 Leibniz 公式：
   $$\det(\mathbf{A}^\top) = \sum_{\sigma \in S_n} \mathrm{sgn}(\sigma) \prod_{i=1}^{n} a_{\sigma(i), i}$$
   在每一个连乘中，令指标变换 $k = \sigma(i) \iff i = \sigma^{-1}(k)$。因 $\sigma$ 是双射，$i$ 跑遍 $1,\dots,n$ 等价于 $k$ 跑遍 $1,\dots,n$，且标量乘法可交换，故 $\prod_{i=1}^n a_{\sigma(i), i} = \prod_{k=1}^n a_{k, \sigma^{-1}(k)}$！再令求和置换变量 $\tau := \sigma^{-1}$（当 $\sigma$ 跑遍 $S_n$ 时 $\tau$ 也恰好跑遍 $S_n$），并用引理 13.1（3）$\mathrm{sgn}(\sigma) = \mathrm{sgn}(\tau)$：
   $$\det(\mathbf{A}^\top) = \sum_{\tau \in S_n} \mathrm{sgn}(\tau) \prod_{k=1}^{n} a_{k, \tau(k)} = \det(\mathbf{A})$$
   对复共轭转置 $\mathbf{A}^* = \overline{\mathbf{A}^\top}$，对 Leibniz 有限加乘式取共轭即可透传到每个元素，故 $\det(\mathbf{A}^*) = \overline{\det(\mathbf{A}^\top)} = \overline{\det(\mathbf{A})}$！$\blacksquare$

#### 瞬间摘取的 5 条核心推论（与实操计算秘诀！）
1. **列性质全对称镜像**：由 $\det(\mathbf{A}^\top) = \det(\mathbf{A})$，行列式对**列向量**同样满足全部多重线性、交替性、倍加列不变、交换两列变号！
2. **逆矩阵行列式**：由 $\mathbf{A}\mathbf{A}^{-1} = \mathbf{I}_n$ 两边取 $\det$，立得 **$\det(\mathbf{A}^{-1}) = \bigl(\det(\mathbf{A})\bigr)^{-1}$**。
3. **相似不变性（回应 Ch 11！）**：对任意可逆 $\mathbf{P}$，$\det(\mathbf{P}^{-1}\mathbf{A}\mathbf{P}) = \det(\mathbf{P}^{-1})\det(\mathbf{A})\det(\mathbf{P}) = \det(\mathbf{A})$！因此行列式是**抽象线性算子 $T: V \to V$ 的固有几何不变量**，与基底选择无关！
4. **标量数乘幂次律**：将 $\mathbf{A}$ 乘以标量 $c$ 等于对**全部 $n$ 行**各乘一次 $c$，故 **$\det(c\mathbf{A}) = c^n \det(\mathbf{A})$**！
5. **PLU $O(n^3)$ 极速行列式算法**：用 Leibniz 公式直接算 $20 \times 20$ 行列式需要 $20! \approx 2.4 \times 10^{18}$ 次乘法（超级计算机都算不完）；而先做 Ch 12 的 $\mathbf{PA} = \mathbf{LU}$（仅 $\frac{2}{3}n^3$ 次运算！），两边取 $\det$ 得 $\det(\mathbf{P})\det(\mathbf{A}) = \det(\mathbf{L})\det(\mathbf{U}) = 1 \cdot \prod_{i=1}^n u_{ii}$，其中置换阵 $\mathbf{P}$ 经 $s$ 次行交换组成（$\det\mathbf{P} = (-1)^s$），于是立得工业标准公式：
   $$\det(\mathbf{A}) = (-1)^s \prod_{i=1}^{n} u_{ii}$$

> ⚠️ **必防两大高频血坑（几乎每个初学者都踩过！）**：
> 1. **行列式不是矩阵加法的线性函数！** 一般地 **$\det(\mathbf{A} + \mathbf{B}) \neq \det(\mathbf{A}) + \det(\mathbf{B})$**！最简反例：取 $\mathbf{A} = \mathbf{B} = \mathbf{I}_2$，左侧 $\det(2\mathbf{I}_2) = 4$，右侧 $1 + 1 = 2$！切记：行列式只对**单行（或单列）**线性，绝不是对整个矩阵线性！
> 2. **把标量 $c$ 提出行列式外忘了加 $n$ 次方！** 在 $n$ 维空间把每条棱都拉长 $2$ 倍，体积放大的是 $2^n$ 倍而非 $2$ 倍——例如 $\det(-\mathbf{A}) = (-1)^n \det(\mathbf{A})$（奇数阶变号，偶数阶不变号！）。

---

#### 跨章闭环 Ch 12：矩阵秩的第 5 等价定义（子式秩）

在任意 $m \times n$ 矩阵 $\mathbf{A}$ 中，任选 $k$ 个行下标 $I = \{i_1 < \cdots < i_k\}$ 与 $k$ 个列下标 $J = \{j_1 < \cdots < j_k\}$，由它们交叉截出的 $k \times k$ 子矩阵记作 $\mathbf{A}_{I, J}$，其行列式 $\det(\mathbf{A}_{I, J})$ 称为 $\mathbf{A}$ 的一个 **$k$ 阶子式（$k$-th Order Minor）**。

**定理 13.4（矩阵秩的第 5 等价刻画：最高阶非零子式）**
对任意非零矩阵 $\mathbf{A} \in \mathbb{F}^{m \times n}$，$\mathrm{rank}(\mathbf{A}) = r$ **当且仅当** $\mathbf{A}$ 存在至少一个非零的 $r$ 阶子式，且一切 $(r + 1)$ 阶子式（若存在）全为零！

**完整无跳步证明**：
- **（$\implies$）设 $\mathrm{rank}(\mathbf{A}) = r$**：
  1. 先证任意 $(r+1)$ 阶子阵 $\mathbf{A}_{I, J}$ 必奇异：其列空间包含于删行后的 $\mathbf{A}_{I, :}$，由 Ch 12 秩性质，$\mathrm{rank}(\mathbf{A}_{I, J}) \le \mathrm{rank}(\mathbf{A}) = r < r + 1$，故方阵 $\mathbf{A}_{I, J}$ 不满秩，由定理 13.3（1）知 $\det(\mathbf{A}_{I, J}) = 0$！
  2. 再构造一个非零 $r$ 阶子式：因列秩 $= r$，选出 $r$ 个线性无关列下标 $J$，组成列满秩子矩阵 $\mathbf{A}_{:, J} \in \mathbb{F}^{m \times r}$（其秩为 $r$）；再因行秩 $=$ 列秩 $= r$，从 $\mathbf{A}_{:, J}$ 的 $m$ 行中选出 $r$ 个线性无关行下标 $I$，组成 $r \times r$ 子矩阵 $\mathbf{A}_{I, J}$！它有 $r$ 个线性无关行，故 $\mathrm{rank}(\mathbf{A}_{I, J}) = r$，满秩可逆 $\implies \det(\mathbf{A}_{I, J}) \neq 0$！
- **（$\Longleftarrow$）设最高阶非零子式为 $s$ 阶**：记 $r := \mathrm{rank}(\mathbf{A})$。由正向已证结论，一切高于 $r$ 阶的子式必全零，故 $s \le r$；又因存在非零 $r$ 阶子式，故最高阶必满足 $s \ge r$。两界夹死得 $r = s$！$\blacksquare$

*(此定理正式补齐了 Ch 12 定理 12.3 预告的矩阵秩第 5 等价定义！)*

---

### 4.3 Laplace 展开、伴随矩阵与 Cramer 法则

在符号推导和理论分析中，我们经常需要把一个 $n$ 阶行列式沿某一行或某一列拆成 $(n-1)$ 阶行列式的线性组合。

**定义 13.2（余子式、代数余子式与伴随矩阵）**
对 $\mathbf{A} \in \mathbb{F}^{n \times n}$（$n \ge 2$），删去第 $i$ 行和第 $j$ 列后剩下的 $(n-1) \times (n-1)$ 子矩阵记为 $\mathbf{A}^{(i, j)}$：
1. **$M_{ij} := \det(\mathbf{A}^{(i, j)})$** 称为元素 $a_{ij}$ 的**余子式（Minor）**；
2. **$C_{ij} := (-1)^{i+j} M_{ij}$** 称为元素 $a_{ij}$ 的**代数余子式（Cofactor）**（符号呈棋盘格正负交替！）；
3. 将所有代数余子式排成矩阵 $\mathbf{C} = (C_{ij})$ 后**取转置**，称为 $\mathbf{A}$ 的**伴随矩阵（Adjugate / Classical Adjoint Matrix）**：
   $$\mathrm{adj}(\mathbf{A}) := \mathbf{C}^\top, \qquad \text{即 }\bigl(\mathrm{adj}(\mathbf{A})\bigr)_{ij} = C_{ji}$$

> 💡 **论文符号对照**：千万别把古典伴随矩阵 $\mathrm{adj}(\mathbf{A})$ 和复矩阵的共轭转置 $\mathbf{A}^*$（英文常称 Hermitian adjoint）搞混！中文教材有时把 $\mathrm{adj}(\mathbf{A})$ 简记成 $\mathbf{A}^*$，但为了全书在复数域与泛函分析中零歧义，本教程及现代国际文献严格统一：**$\mathrm{adj}(\mathbf{A})$ 专指代数余子式转置矩阵，$\mathbf{A}^*$ 专指共轭转置矩阵**！

---

**定理 13.5（Laplace 按行/列展开与错行归零定理）**
对任意方阵 $\mathbf{A} \in \mathbb{F}^{n \times n}$ 及任意行标 $i, k \in \{1, \dots, n\}$：
$$\sum_{j=1}^{n} a_{ij} C_{kj} = \delta_{ik}\,\det(\mathbf{A}) = \begin{cases} \det(\mathbf{A}), & i = k \quad \text{（正行展开）} \\ 0, & i \neq k \quad \text{（错行归零！）} \end{cases}$$
对称地，按列展开亦有 $\sum_{i=1}^{n} a_{ij} C_{ik} = \delta_{jk}\,\det(\mathbf{A})$。

**完整无跳步证明**：
1. **先证正行展开（$i = k$）**：
   将第 $i$ 行按标准基拆分 $\mathbf{r}_i^\top = \sum_{j=1}^n a_{ij}\mathbf{e}_j^\top$，由公理 1（多重线性性）得：
   $$\det(\mathbf{A}) = \sum_{j=1}^{n} a_{ij}\, \det(\tilde{\mathbf{A}}_{ij})$$
   其中 $\tilde{\mathbf{A}}_{ij}$ 是把 $\mathbf{A}$ 的第 $i$ 行替换成第 $j$ 个标准基行向量 $\mathbf{e}_j^\top$ 后的矩阵。
   现通过相邻交换把 $\tilde{\mathbf{A}}_{ij}$ 的第 $i$ 行一路冒泡换到第 $1$ 行（耗时 $i - 1$ 次行交换），再把第 $j$ 列一路冒泡换到第 $1$ 列（耗时 $j - 1$ 次列交换），总计耗 $(i - 1) + (j - 1)$ 次交换，符号乘以 $(-1)^{i+j-2} = (-1)^{i+j}$，且**其余 $n-1$ 行和 $n-1$ 列的相对顺序完全不变**，得到分块矩阵：
   $$\mathbf{B}_{ij} = \begin{bmatrix} 1 & \mathbf{0}^\top \\ \mathbf{v} & \mathbf{A}^{(i, j)} \end{bmatrix}$$
   对 $\mathbf{B}_{ij}$ 直接代入 Leibniz 公式 $\sum_{\sigma \in S_n} \mathrm{sgn}(\sigma) b_{1,\sigma(1)} \prod_{r=2}^n b_{r, \sigma(r)}$：因第 $1$ 行只有 $b_{1,1} = 1$ 非零，其余 $b_{1,c} = 0$（$c \ge 2$），故**只能取固定 $\sigma(1) = 1$ 的那些排列**！这些排列与 $\{2, \dots, n\}$ 上的排列 $\tilde{\sigma} \in S_{n-1}$ 一一对应且逆序数完全相同（$1$ 比所有 $2,\dots,n$ 都小，不产生任何新逆序！），因此：
   $$\det(\mathbf{B}_{ij}) = \sum_{\tilde{\sigma} \in S_{n-1}} \mathrm{sgn}(\tilde{\sigma}) \prod_{r=2}^n b_{r, \tilde{\sigma}(r)} = \det\bigl(\mathbf{A}^{(i, j)}\bigr) = M_{ij}$$
   合得 $\det(\tilde{\mathbf{A}}_{ij}) = (-1)^{i+j} M_{ij} = C_{ij}$，代回即证 $\det(\mathbf{A}) = \sum_{j=1}^n a_{ij} C_{ij}$！
2. **再证错行归零（$i \neq k$）**：
   构造新矩阵 $\hat{\mathbf{A}}$：把 $\mathbf{A}$ 的第 $k$ 行抹掉，用第 $i$ 行的内容原封不动抄一份覆盖进去，其余行不变！
   - 一方面，$\hat{\mathbf{A}}$ 的第 $i$ 行与第 $k$ 行完全相同，由公理 2 知 $\det(\hat{\mathbf{A}}) = 0$；
   - 另一方面，删去第 $k$ 行后 $\hat{\mathbf{A}}$ 与 $\mathbf{A}$ 完全一致，故 $\hat{\mathbf{A}}$ 第 $k$ 行的代数余子式恰好就是原阵的 $C_{kj}$！把 $\det(\hat{\mathbf{A}})$ 按第 $k$ 行做正行展开，立得：
     $$0 = \det(\hat{\mathbf{A}}) = \sum_{j=1}^{n} \hat{a}_{kj} C_{kj} = \sum_{j=1}^{n} a_{ij} C_{kj}$$
3. 对 $\mathbf{A}^\top$ 套用上述行展开（注意 $\mathbf{A}^\top$ 的 $(j, i)$ 代数余子式等于原阵的 $C_{ij}$！），瞬间得按列展开公式！$\blacksquare$

---

**定理 13.6（伴随矩阵恒等式与 Cramer 法则）**
对任意方阵 $\mathbf{A} \in \mathbb{F}^{n \times n}$：
1. **（伴随矩阵主恒等式）** 无论 $\mathbf{A}$ 是否可逆，恒有：
   $$\mathbf{A}\,\mathrm{adj}(\mathbf{A}) = \mathrm{adj}(\mathbf{A})\,\mathbf{A} = \det(\mathbf{A})\,\mathbf{I}_n$$
   特别地，当 $\det(\mathbf{A}) \neq 0$ 时，逆矩阵有显式闭式公式：
   $$\mathbf{A}^{-1} = \frac{1}{\det(\mathbf{A})}\,\mathrm{adj}(\mathbf{A})$$
2. **（Cramer 法则，Cramer's Rule）** 当 $\det(\mathbf{A}) \neq 0$ 时，线性方程组 $\mathbf{Ax} = \mathbf{b}$ 的唯一解 $\mathbf{x} = (x_1, \dots, x_n)^\top$ 的第 $j$ 个分量等于：
   $$x_j = \frac{\det\bigl(\mathbf{A}_j(\mathbf{b})\bigr)}{\det(\mathbf{A})} \qquad (j = 1, \dots, n)$$
   其中 $\mathbf{A}_j(\mathbf{b})$ 表示将 $\mathbf{A}$ 的第 $j$ 列替换为右端向量 $\mathbf{b}$ 所得到的新矩阵！

**完整无跳步证明**：
1. 直接计算乘积 $\mathbf{A}\,\mathrm{adj}(\mathbf{A})$ 的 $(i, k)$ 元（记住 $\mathrm{adj}(\mathbf{A}) = \mathbf{C}^\top$，故其第 $(j, k)$ 元是 $C_{kj}$！）：
   $$\bigl(\mathbf{A}\,\mathrm{adj}(\mathbf{A})\bigr)_{ik} = \sum_{j=1}^{n} a_{ij} \bigl(\mathrm{adj}(\mathbf{A})\bigr)_{jk} = \sum_{j=1}^{n} a_{ij} C_{kj} \stackrel{\text{定理 13.5}}{=} \delta_{ik}\det(\mathbf{A})$$
   同理计算 $\bigl(\mathrm{adj}(\mathbf{A})\,\mathbf{A}\bigr)_{ik} = \sum_{j=1}^n C_{ji} a_{jk} = \delta_{ik}\det(\mathbf{A})$！故当 $\det(\mathbf{A}) \neq 0$ 时两边同除以 $\det(\mathbf{A})$ 立得 $\mathbf{A}^{-1} = \frac{1}{\det(\mathbf{A})}\mathrm{adj}(\mathbf{A})$！
2. **证 Cramer 法则（2 行超优雅矩阵替换证法！）**：
   将单位阵 $\mathbf{I}_n$ 的第 $j$ 列替换成解向量 $\mathbf{x}$，记作矩阵 $\mathbf{X}_j := [\mathbf{e}_1, \dots, \mathbf{e}_{j-1}, \mathbf{x}, \mathbf{e}_{j+1}, \dots, \mathbf{e}_n]$。
   - 一方面，按第 $j$ 行（只有 $(j, j)$ 处为 $x_j$，其余全 $0$！）对 $\mathbf{X}_j$ 做 Laplace 展开，立得 $\det(\mathbf{X}_j) = x_j \det(\mathbf{I}_{n-1}) = x_j$！
   - 另一方面，按 Ch 11 矩阵乘法列视角计算 $\mathbf{A}\mathbf{X}_j$：除第 $j$ 列为 $\mathbf{Ax} = \mathbf{b}$ 外，其余第 $k \neq j$ 列均为 $\mathbf{A}\mathbf{e}_k = \mathbf{a}_k$，故 **$\mathbf{A}\mathbf{X}_j = \mathbf{A}_j(\mathbf{b})$**！
   两端同取行列式并用乘积法则：$\det(\mathbf{A})\cdot x_j = \det(\mathbf{A})\det(\mathbf{X}_j) = \det(\mathbf{A}\mathbf{X}_j) = \det(\mathbf{A}_j(\mathbf{b}))$，除以非零的 $\det(\mathbf{A})$ 即证！$\blacksquare$

> 💡 **为什么伴随逆和 Cramer 法则在论文中地位崇高，但在数值代码里严禁使用？**
> - **理论价值无价**：它们揭示了 $\mathbf{A}^{-1}$ 的每个元素都是 $\mathbf{A}$ 元素的**光滑有理函数**（分子分母皆多项式！），这不仅立刻保证了可逆矩阵集合 $GL(n, \mathbb{R})$ 是开集、求逆运算无穷可微（直接支撑第 23 章矩阵微分公式 $d\ln|\det\mathbf{A}| = \mathrm{tr}(\mathbf{A}^{-1}d\mathbf{A})$），在 $2\times 2$、$3\times 3$ 符号解析推导中也极其顺手！
> - **数值禁忌**：直接按定义计算 $n+1$ 个 $n$ 阶行列式若用递归展开需 $O((n+1)!)$ 运算；即便用 PLU 算每个行列式也需 $O(n^4)$，比直接一次 PLU 求解（$O(n^3)$）慢了整整一个数量级且数值误差远大！

---

### 4.4 分块矩阵运算、Schur 补与无行交换 LU 闭环

现代矩阵论论文极少逐个标量写 $a_{ij}$，绝大多数公式都是把矩阵切成大块来操作的——这就是**分块矩阵（Block / Partitioned Matrix）**。

#### 分块乘法与转置的两条铁律
1. **相容分块乘法**：设 $\mathbf{A} \in \mathbb{F}^{m \times k},\; \mathbf{B} \in \mathbb{F}^{k \times n}$。只要 **$\mathbf{A}$ 的列划分尺寸 $(k_1, \dots, k_t)$ 与 $\mathbf{B}$ 的行划分尺寸完全一致**，就可以把子块直接当“普通数字”按矩阵乘法规则乘加——**唯一必须死守的纪律是每个小块乘积的左右顺序绝不能颠倒**！例如对相容 $2 \times 2$ 分块：
   $$\begin{bmatrix} \mathbf{A}_{11} & \mathbf{A}_{12} \\ \mathbf{A}_{21} & \mathbf{A}_{22} \end{bmatrix} \begin{bmatrix} \mathbf{B}_{11} & \mathbf{B}_{12} \\ \mathbf{B}_{21} & \mathbf{B}_{22} \end{bmatrix} = \begin{bmatrix} \mathbf{A}_{11}\mathbf{B}_{11} + \mathbf{A}_{12}\mathbf{B}_{21} & \mathbf{A}_{11}\mathbf{B}_{12} + \mathbf{A}_{12}\mathbf{B}_{22} \\ \mathbf{A}_{21}\mathbf{B}_{11} + \mathbf{A}_{22}\mathbf{B}_{21} & \mathbf{A}_{21}\mathbf{B}_{12} + \mathbf{A}_{22}\mathbf{B}_{22} \end{bmatrix}$$
2. **分块转置双动作**：分块矩阵取转置时，**既要把大块位置转置，也要把每个小块自身内部转置**：
   $$\begin{bmatrix} \mathbf{A} & \mathbf{B} \\ \mathbf{C} & \mathbf{D} \end{bmatrix}^\top = \begin{bmatrix} \mathbf{A}^\top & \mathbf{C}^\top \\ \mathbf{B}^\top & \mathbf{D}^\top \end{bmatrix}$$

---

#### 分块三角行列式引理（绝不跳过证明！）

在推演 Schur 补之前，我们先用 5 行零漏洞证明一块最基础的垫脚石——**分块三角矩阵的行列式等于对角块行列式之积**！

**引理 13.2（分块三角行列式引理）**
设 $\mathbf{A} \in \mathbb{F}^{p \times p},\; \mathbf{D} \in \mathbb{F}^{q \times q}$ 均为方阵，则无论右上块 $\mathbf{B} \in \mathbb{F}^{p \times q}$ 或左下块 $\mathbf{C} \in \mathbb{F}^{q \times p}$ 取何值，恒有：
$$\det\begin{bmatrix} \mathbf{A} & \mathbf{B} \\ \mathbf{O} & \mathbf{D} \end{bmatrix} = \det\begin{bmatrix} \mathbf{A} & \mathbf{O} \\ \mathbf{C} & \mathbf{D} \end{bmatrix} = \det(\mathbf{A})\,\det(\mathbf{D})$$

**完整无跳步证明（Leibniz 置换阻断法，一步直击本质！）**：
记分块上三角矩阵 $\mathbf{M} = \begin{bmatrix}\mathbf{A} & \mathbf{B} \\ \mathbf{O} & \mathbf{D}\end{bmatrix} \in \mathbb{F}^{(p+q)\times(p+q)}$，代入 Leibniz 公式：$\det(\mathbf{M}) = \sum_{\sigma \in S_{p+q}} \mathrm{sgn}(\sigma) \prod_{i=1}^{p+q} m_{i, \sigma(i)}$。
1. **阻断筛选**：因为左下角 $q \times p$ 区域全为 $0$（即对一切 $i > p$ 且 $j \le p$ 恒有 $m_{ij} = 0$），任何要贡献非零乘积的排列 $\sigma \in S_{p+q}$ 必须把后 $q$ 个行标 $\{p+1, \dots, p+q\}$ 全部映入后 $q$ 个列标 $\{p+1, \dots, p+q\}$！
   由于 $\sigma$ 是有限集上的双射，剩下的前 $p$ 个行标 $\{1, \dots, p\}$ 也必然被 $\sigma$ 完整映入前 $p$ 个列标 $\{1, \dots, p\}$！（由此右上块 $\mathbf{B}$ 中的元素根本不可能出现在任何非零项里！）
2. **符号与乘积分解**：这样的每个双射 $\sigma$ 唯一对应于一对独立排列 $\sigma_1 \in S_p$（作用在前 $p$ 个下标）和 $\sigma_2 \in S_q$（作用在后 $q$ 个下标平移 $p$ 位）。因为所有前 $p$ 个像都严格小于后 $q$ 个像，跨块之间**零逆序对**，故 $\mathrm{inv}(\sigma) = \mathrm{inv}(\sigma_1) + \mathrm{inv}(\sigma_2) \implies \mathrm{sgn}(\sigma) = \mathrm{sgn}(\sigma_1)\,\mathrm{sgn}(\sigma_2)$！
3. **双求和拆成乘积**：
   $$\det(\mathbf{M}) = \sum_{\sigma_1 \in S_p} \sum_{\sigma_2 \in S_q} \mathrm{sgn}(\sigma_1)\mathrm{sgn}(\sigma_2) \left(\prod_{i=1}^p a_{i,\sigma_1(i)}\right)\left(\prod_{j=1}^q d_{j,\sigma_2(j)}\right) = \left(\sum_{\sigma_1\in S_p}\mathrm{sgn}(\sigma_1)\prod_{i=1}^p a_{i,\sigma_1(i)}\right)\left(\sum_{\sigma_2\in S_q}\mathrm{sgn}(\sigma_2)\prod_{j=1}^q d_{j,\sigma_2(j)}\right) = \det(\mathbf{A})\,\det(\mathbf{D})$$
对分块下三角矩阵取转置，利用定理 13.3（3）$\det(\mathbf{M}^\top) = \det(\mathbf{M})$ 瞬间证毕！$\blacksquare$

*(⚠️ 致命条件提醒：$\mathbf{A}$ 和 $\mathbf{D}$ **必须是方阵**！如果对角块不是方阵，分块三角行列式完全不成立！)*

---

#### 分块高斯消元与 Schur 补的诞生

现在考虑任意 $2 \times 2$ 分块方阵 $\mathbf{M} = \begin{bmatrix}\mathbf{A} & \mathbf{B} \\ \mathbf{C} & \mathbf{D}\end{bmatrix} \in \mathbb{F}^{(p+q)\times(p+q)}$（其中对角块 $\mathbf{A} \in \mathbb{F}^{p \times p},\; \mathbf{D} \in \mathbb{F}^{q \times q}$ 皆为方阵）。

假设左上角块 **$\mathbf{A}$ 可逆**。模仿高斯消元，我们想一口气把左下块 $\mathbf{C}$ 和右上块 $\mathbf{B}$ 全消成零块！
- **左乘下三角块消元阵**（把第 1 块行左乘 $-\mathbf{C}\mathbf{A}^{-1}$ 加到第 2 块行）：
  $$\begin{bmatrix} \mathbf{I}_p & \mathbf{O} \\ -\mathbf{C}\mathbf{A}^{-1} & \mathbf{I}_q \end{bmatrix} \begin{bmatrix} \mathbf{A} & \mathbf{B} \\ \mathbf{C} & \mathbf{D} \end{bmatrix} = \begin{bmatrix} \mathbf{A} & \mathbf{B} \\ \mathbf{O} & \mathbf{D} - \mathbf{C}\mathbf{A}^{-1}\mathbf{B} \end{bmatrix}$$
- **再右乘上三角块消元阵**（把第 1 块列右乘 $-\mathbf{A}^{-1}\mathbf{B}$ 加到第 2 块列）：
  $$\begin{bmatrix} \mathbf{I}_p & \mathbf{O} \\ -\mathbf{C}\mathbf{A}^{-1} & \mathbf{I}_q \end{bmatrix} \begin{bmatrix} \mathbf{A} & \mathbf{B} \\ \mathbf{C} & \mathbf{D} \end{bmatrix} \begin{bmatrix} \mathbf{I}_p & -\mathbf{A}^{-1}\mathbf{B} \\ \mathbf{O} & \mathbf{I}_q \end{bmatrix} = \begin{bmatrix} \mathbf{A} & \mathbf{O} \\ \mathbf{O} & \mathbf{D} - \mathbf{C}\mathbf{A}^{-1}\mathbf{B} \end{bmatrix}$$
由于 $\begin{bmatrix}\mathbf{I}_p & \mathbf{O} \\ -\mathbf{X} & \mathbf{I}_q\end{bmatrix}^{-1} = \begin{bmatrix}\mathbf{I}_p & \mathbf{O} \\ \mathbf{X} & \mathbf{I}_q\end{bmatrix}$ 与 $\begin{bmatrix}\mathbf{I}_p & -\mathbf{Y} \\ \mathbf{O} & \mathbf{I}_q\end{bmatrix}^{-1} = \begin{bmatrix}\mathbf{I}_p & \mathbf{Y} \\ \mathbf{O} & \mathbf{I}_q\end{bmatrix}$（直接乘开立验！），移回右侧就得到整个分块矩阵论的**母恒等式（Aitken 分块 LDU 分解）**：
$$\begin{bmatrix} \mathbf{A} & \mathbf{B} \\ \mathbf{C} & \mathbf{D} \end{bmatrix} = \begin{bmatrix} \mathbf{I}_p & \mathbf{O} \\ \mathbf{C}\mathbf{A}^{-1} & \mathbf{I}_q \end{bmatrix} \begin{bmatrix} \mathbf{A} & \mathbf{O} \\ \mathbf{O} & \mathbf{S}_{\mathbf{A}} \end{bmatrix} \begin{bmatrix} \mathbf{I}_p & \mathbf{A}^{-1}\mathbf{B} \\ \mathbf{O} & \mathbf{I}_q \end{bmatrix}$$

**定义 13.3（Schur 补，Schur Complement）**
对上述分块矩阵 $\mathbf{M} = \begin{bmatrix}\mathbf{A} & \mathbf{B} \\ \mathbf{C} & \mathbf{D}\end{bmatrix}$：
- 当 $\mathbf{A}$ 可逆时，称 $q \times q$ 矩阵 **$\mathbf{S}_{\mathbf{A}} = (\mathbf{M} / \mathbf{A}) := \mathbf{D} - \mathbf{C}\mathbf{A}^{-1}\mathbf{B}$** 为 **$\mathbf{A}$ 在 $\mathbf{M}$ 中的 Schur 补**；
- 对称地，当 $\mathbf{D}$ 可逆时，先消右下角 $\mathbf{D}$ 上方的 $\mathbf{B}$ 与左侧的 $\mathbf{C}$，得 **分块 UDL 分解**：
  $$\begin{bmatrix} \mathbf{A} & \mathbf{B} \\ \mathbf{C} & \mathbf{D} \end{bmatrix} = \begin{bmatrix} \mathbf{I}_p & \mathbf{B}\mathbf{D}^{-1} \\ \mathbf{O} & \mathbf{I}_q \end{bmatrix} \begin{bmatrix} \mathbf{S}_{\mathbf{D}} & \mathbf{O} \\ \mathbf{O} & \mathbf{D} \end{bmatrix} \begin{bmatrix} \mathbf{I}_p & \mathbf{O} \\ \mathbf{D}^{-1}\mathbf{C} & \mathbf{I}_q \end{bmatrix}$$
  称 $p \times p$ 矩阵 **$\mathbf{S}_{\mathbf{D}} = (\mathbf{M} / \mathbf{D}) := \mathbf{A} - \mathbf{B}\mathbf{D}^{-1}\mathbf{C}$** 为 **$\mathbf{D}$ 在 $\mathbf{M}$ 中的 Schur 补**！

#### 长公式符号解剖表（Schur 补与分块系统）

| 符号 | 精确维度 | 角色与物理/方程直觉 |
| :--- | :---: | :--- |
| $\mathbf{A},\; \mathbf{D}$ | $p \times p,\; q \times q$ | 两个主对角方阵块（选作消元主元的块必须可逆！） |
| $\mathbf{B},\; \mathbf{C}$ | $p \times q,\; q \times p$ | 两个非对角耦合块（把两组变量 $\mathbf{x}_1 \in \mathbb{F}^p$ 与 $\mathbf{x}_2 \in \mathbb{F}^q$ 缠绕在一起） |
| $\mathbf{S}_{\mathbf{A}} = \mathbf{D} - \mathbf{C}\mathbf{A}^{-1}\mathbf{B}$ | $q \times q$ | 从方程组 $\mathbf{Ax}_1+\mathbf{Bx}_2=\mathbf{b}_1,\;\mathbf{Cx}_1+\mathbf{Dx}_2=\mathbf{b}_2$ 中消去 $\mathbf{x}_1$ 后，**$\mathbf{x}_2$ 的有效系数矩阵**！ |
| $\mathbf{S}_{\mathbf{D}} = \mathbf{A} - \mathbf{B}\mathbf{D}^{-1}\mathbf{C}$ | $p \times p$ | 对称地，从方程组中消去 $\mathbf{x}_2$ 后，**$\mathbf{x}_1$ 的有效系数矩阵**！（*第 36 章多元高斯条件协方差 $\boldsymbol{\Sigma}_{11} - \boldsymbol{\Sigma}_{12}\boldsymbol{\Sigma}_{22}^{-1}\boldsymbol{\Sigma}_{21}$ 正是它！*） |

---

**定理 13.7（Schur 补四大核心定理——由分块 LDU 一气呵成！）**
设 $\mathbf{M} = \begin{bmatrix}\mathbf{A} & \mathbf{B} \\ \mathbf{C} & \mathbf{D}\end{bmatrix}$ 满足 $\mathbf{A} \in \mathbb{F}^{p \times p}$ 可逆，记 $\mathbf{S} := \mathbf{S}_{\mathbf{A}} = \mathbf{D} - \mathbf{C}\mathbf{A}^{-1}\mathbf{B}$。则：
1. **（Schur 分块行列式公式）**
   $$\det(\mathbf{M}) = \det(\mathbf{A})\,\det\bigl(\mathbf{D} - \mathbf{C}\mathbf{A}^{-1}\mathbf{B}\bigr)$$
   *(对称地，若 $\mathbf{D}$ 可逆，则 $\det(\mathbf{M}) = \det(\mathbf{D})\,\det(\mathbf{A} - \mathbf{B}\mathbf{D}^{-1}\mathbf{C})$！)*
2. **（Guttman 秩可加公式）**
   $$\mathrm{rank}(\mathbf{M}) = \mathrm{rank}(\mathbf{A}) + \mathrm{rank}\bigl(\mathbf{D} - \mathbf{C}\mathbf{A}^{-1}\mathbf{B}\bigr) = p + \mathrm{rank}(\mathbf{S})$$
   *(推论：$\mathbf{M}$ 可逆 $\iff \mathbf{S}$ 可逆！)*
3. **（Banachiewicz 分块求逆公式）** 若 $\mathbf{A}$ 与 $\mathbf{S}$ 皆可逆，则：
   $$\begin{bmatrix} \mathbf{A} & \mathbf{B} \\ \mathbf{C} & \mathbf{D} \end{bmatrix}^{-1} = \begin{bmatrix} \mathbf{A}^{-1} + \mathbf{A}^{-1}\mathbf{B}\mathbf{S}^{-1}\mathbf{C}\mathbf{A}^{-1} & -\mathbf{A}^{-1}\mathbf{B}\mathbf{S}^{-1} \\ -\mathbf{S}^{-1}\mathbf{C}\mathbf{A}^{-1} & \mathbf{S}^{-1} \end{bmatrix}$$
4. **（对称分块求逆公式）** 若 $\mathbf{D}$ 与 $\mathbf{S}_{\mathbf{D}} := \mathbf{A} - \mathbf{B}\mathbf{D}^{-1}\mathbf{C}$ 皆可逆，则：
   $$\begin{bmatrix} \mathbf{A} & \mathbf{B} \\ \mathbf{C} & \mathbf{D} \end{bmatrix}^{-1} = \begin{bmatrix} \mathbf{S}_{\mathbf{D}}^{-1} & -\mathbf{S}_{\mathbf{D}}^{-1}\mathbf{B}\mathbf{D}^{-1} \\ -\mathbf{D}^{-1}\mathbf{C}\mathbf{S}_{\mathbf{D}}^{-1} & \mathbf{D}^{-1} + \mathbf{D}^{-1}\mathbf{C}\mathbf{S}_{\mathbf{D}}^{-1}\mathbf{B}\mathbf{D}^{-1} \end{bmatrix}$$

**完整无跳步证明**：
全部只需对分块 LDU 母恒等式 $\mathbf{M} = \mathbf{L}_b \mathbf{D}_b \mathbf{U}_b$（其中 $\mathbf{L}_b = \begin{bmatrix}\mathbf{I}_p & \mathbf{O} \\ \mathbf{C}\mathbf{A}^{-1} & \mathbf{I}_q\end{bmatrix},\; \mathbf{D}_b = \begin{bmatrix}\mathbf{A} & \mathbf{O} \\ \mathbf{O} & \mathbf{S}\end{bmatrix},\; \mathbf{U}_b = \begin{bmatrix}\mathbf{I}_p & \mathbf{A}^{-1}\mathbf{B} \\ \mathbf{O} & \mathbf{I}_q\end{bmatrix}$）做一步代数操作！
1. **证（1）**：两端取行列式并用乘积法则（定理 13.3）和分块三角引理（引理 13.2）：
   $$\det(\mathbf{M}) = \underbrace{\det(\mathbf{L}_b)}_{=\,1\cdot 1 = 1} \cdot \underbrace{\det(\mathbf{D}_b)}_{=\,\det(\mathbf{A})\det(\mathbf{S})} \cdot \underbrace{\det(\mathbf{U}_b)}_{=\,1\cdot 1 = 1} = \det(\mathbf{A})\,\det(\mathbf{S})$$
2. **证（2）**：因 $\mathbf{L}_b$ 与 $\mathbf{U}_b$ 皆可逆，左右乘可逆阵不改变秩（Ch 12），故 $\mathrm{rank}(\mathbf{M}) = \mathrm{rank}(\mathbf{D}_b) = \mathrm{rank}(\mathbf{A}) + \mathrm{rank}(\mathbf{S})$！（分块对角阵的行空间是两块正交直和，主元数直接相加！）
3. **证（3）**：对 $\mathbf{M} = \mathbf{L}_b \mathbf{D}_b \mathbf{U}_b$ 按逆序逐块求逆再相乘：
   $$\mathbf{M}^{-1} = \mathbf{U}_b^{-1} \mathbf{D}_b^{-1} \mathbf{L}_b^{-1} = \begin{bmatrix} \mathbf{I}_p & -\mathbf{A}^{-1}\mathbf{B} \\ \mathbf{O} & \mathbf{I}_q \end{bmatrix} \begin{bmatrix} \mathbf{A}^{-1} & \mathbf{O} \\ \mathbf{O} & \mathbf{S}^{-1} \end{bmatrix} \begin{bmatrix} \mathbf{I}_p & \mathbf{O} \\ -\mathbf{C}\mathbf{A}^{-1} & \mathbf{I}_q \end{bmatrix}$$
   先乘后两块：
   $$\begin{bmatrix} \mathbf{A}^{-1} & \mathbf{O} \\ \mathbf{O} & \mathbf{S}^{-1} \end{bmatrix}\begin{bmatrix} \mathbf{I}_p & \mathbf{O} \\ -\mathbf{C}\mathbf{A}^{-1} & \mathbf{I}_q \end{bmatrix} = \begin{bmatrix} \mathbf{A}^{-1} & \mathbf{O} \\ -\mathbf{S}^{-1}\mathbf{C}\mathbf{A}^{-1} & \mathbf{S}^{-1} \end{bmatrix}$$
   再左乘第一块 $\begin{bmatrix}\mathbf{I}_p & -\mathbf{A}^{-1}\mathbf{B} \\ \mathbf{O} & \mathbf{I}_q\end{bmatrix}$，精准得出：
   $$\mathbf{M}^{-1} = \begin{bmatrix} \mathbf{A}^{-1} + \mathbf{A}^{-1}\mathbf{B}\mathbf{S}^{-1}\mathbf{C}\mathbf{A}^{-1} & -\mathbf{A}^{-1}\mathbf{B}\mathbf{S}^{-1} \\ -\mathbf{S}^{-1}\mathbf{C}\mathbf{A}^{-1} & \mathbf{S}^{-1} \end{bmatrix}$$
4. **证（4）**：对分块 UDL 分解 $\mathbf{M} = \mathbf{U}'_b \mathbf{D}'_b \mathbf{L}'_b$ 做完全对称的逆序乘积即证！$\blacksquare$

> ⚠️ **必防超级陷阱：$\det\begin{bmatrix}\mathbf{A}&\mathbf{B}\\\mathbf{C}&\mathbf{D}\end{bmatrix}$ 一般绝不等于 $\det(\mathbf{AD} - \mathbf{BC})$！**
> 什么时候才能把 Schur 分块行列式 $\det(\mathbf{A})\det(\mathbf{D} - \mathbf{C}\mathbf{A}^{-1}\mathbf{B})$ 化简成类似 $2 \times 2$ 标量的“交叉相乘相减”？
> 试把 $\mathbf{A}$ 乘进第二个行列式里：$\det(\mathbf{A})\det(\mathbf{D} - \mathbf{C}\mathbf{A}^{-1}\mathbf{B}) = \det(\mathbf{A}\mathbf{D} - \mathbf{A}\mathbf{C}\mathbf{A}^{-1}\mathbf{B})$！
> 仅当 **$\mathbf{A}\mathbf{C} = \mathbf{C}\mathbf{A}$**（两个左列子块彼此交换！）时，才有 $\mathbf{A}\mathbf{C}\mathbf{A}^{-1} = \mathbf{C}$，从而化简为 **$\det(\mathbf{AD} - \mathbf{CB})$**！（同理：若 $\mathbf{CD} = \mathbf{DC}$，得 $\det(\mathbf{AD} - \mathbf{BC})$；若 $\mathbf{AB} = \mathbf{BA}$，得 $\det(\mathbf{DA} - \mathbf{CB})$！）
> 一旦子块互不交换，直接写 $\det(\mathbf{AD} - \mathbf{BC})$ 彻底错误！（见后文例题 13.2 的整数实锤反例：真值 $1$，而 $\det(\mathbf{AD}-\mathbf{BC}) = -3$，$\det(\mathbf{AD}-\mathbf{CB}) = 9$！）

---

#### 跨章闭环 Ch 12：无行交换 LU 分解的存在唯一充要条件

在第 12 章我们留下了一个悬念：究竟什么样的可逆矩阵不需要任何行交换就能直接分解为 $\mathbf{A} = \mathbf{L}\mathbf{U}$？现在用分块矩阵乘法 6 行彻底封口！

**定义（顺序主子式，Leading Principal Minor）**
对 $n \times n$ 方阵 $\mathbf{A}$，取其左上角前 $k$ 行与前 $k$ 列截出的 $k \times k$ 子矩阵 $\mathbf{A}_k := \mathbf{A}_{1:k,\; 1:k}$，称 $\Delta_k := \det(\mathbf{A}_k)$（$k = 1, \dots, n$）为 $\mathbf{A}$ 的第 $k$ 阶**顺序主子式**。

**定理 13.8（无行交换 LU 分解的顺序主子式充要定理）**
1. 若方阵 $\mathbf{A} \in \mathbb{F}^{n \times n}$ 的**前 $n - 1$ 阶顺序主子式全部非零**（$\Delta_1, \Delta_2, \dots, \Delta_{n-1} \neq 0$），则 $\mathbf{A}$ 存在无需行交换的**唯一**分解 $\mathbf{A} = \mathbf{L}\mathbf{U}$（$\mathbf{L}$ 单位下三角，$\mathbf{U}$ 上三角）；
2. 更对称地，**$\mathbf{A}$ 可逆且存在无需行交换的唯一 $\mathbf{A} = \mathbf{LU}$ 分解 $\iff$ 全部 $n$ 个顺序主子式 $\Delta_1, \dots, \Delta_n$ 皆非零**！

**完整无跳步证明**：
- **先证必要性（若 $\mathbf{A} = \mathbf{LU}$ 且 $\mathbf{A}$ 可逆）**：将 $\mathbf{A} = \mathbf{LU}$ 在第 $k$ 行/列处分块（$1 \le k \le n$）：
  $$\begin{bmatrix} \mathbf{A}_k & \mathbf{A}_{12} \\ \mathbf{A}_{21} & \mathbf{A}_{22} \end{bmatrix} = \begin{bmatrix} \mathbf{L}_k & \mathbf{O} \\ \mathbf{L}_{21} & \mathbf{L}_{22} \end{bmatrix} \begin{bmatrix} \mathbf{U}_k & \mathbf{U}_{12} \\ \mathbf{O} & \mathbf{U}_{22} \end{bmatrix} = \begin{bmatrix} \mathbf{L}_k \mathbf{U}_k & \mathbf{L}_k \mathbf{U}_{12} \\ \mathbf{L}_{21}\mathbf{U}_k & \mathbf{L}_{21}\mathbf{U}_{12} + \mathbf{L}_{22}\mathbf{U}_{22} \end{bmatrix}$$
  对比左上块立得 **$\mathbf{A}_k = \mathbf{L}_k \mathbf{U}_k$**！因 $\mathbf{A}$ 可逆，由 $\det(\mathbf{A}) = \prod_{i=1}^n u_{ii} \neq 0$ 知所有 $u_{ii} \neq 0$，于是对每个 $k$ 取行列式得：
  $$\Delta_k = \det(\mathbf{A}_k) = \det(\mathbf{L}_k)\det(\mathbf{U}_k) = 1 \cdot \prod_{i=1}^{k} u_{ii} \neq 0$$
- **再证充分性（设 $\Delta_1, \dots, \Delta_{n-1} \neq 0$，对阶数 $n$ 归纳构造唯一 $\mathbf{A} = \mathbf{LU}$！）**：
  - **归纳基（$n = 1$）**：$\mathbf{A} = [a_{11}] = [1][a_{11}]$，唯一成立！
  - **归纳步（设对 $n-1$ 阶成立，证 $n$ 阶）**：将 $n$ 阶阵 $\mathbf{A}$ 按 $(n-1) + 1$ 分块为 $\mathbf{A} = \begin{bmatrix}\mathbf{A}_{n-1} & \mathbf{b} \\ \mathbf{c}^\top & a_{nn}\end{bmatrix}$。
    - 因为 $\mathbf{A}_{n-1}$ 的全部 $n - 1$ 阶顺序主子式 $\Delta_1, \dots, \Delta_{n-1}$ 均非零，由归纳假设 $\mathbf{A}_{n-1}$ 可逆且存在唯一分解 **$\mathbf{A}_{n-1} = \mathbf{L}_{n-1}\mathbf{U}_{n-1}$**（且 $\mathbf{L}_{n-1}, \mathbf{U}_{n-1}$ 皆可逆！）。
    - 待定分解 $\begin{bmatrix}\mathbf{A}_{n-1} & \mathbf{b} \\ \mathbf{c}^\top & a_{nn}\end{bmatrix} = \begin{bmatrix}\mathbf{L}_{n-1} & \mathbf{0} \\ \boldsymbol{\ell}^\top & 1\end{bmatrix} \begin{bmatrix}\mathbf{U}_{n-1} & \mathbf{u} \\ \mathbf{0}^\top & u_{nn}\end{bmatrix}$，按分块乘法展开比对四块，解出唯一未知量：
      1. 右上块 $\mathbf{L}_{n-1}\mathbf{u} = \mathbf{b} \implies \mathbf{u} = \mathbf{L}_{n-1}^{-1}\mathbf{b}$（唯一！）；
      2. 左下块 $\boldsymbol{\ell}^\top \mathbf{U}_{n-1} = \mathbf{c}^\top \implies \boldsymbol{\ell}^\top = \mathbf{c}^\top \mathbf{U}_{n-1}^{-1}$（唯一！）；
      3. 右下块 $\boldsymbol{\ell}^\top\mathbf{u} + u_{nn} = a_{nn} \implies u_{nn} = a_{nn} - \mathbf{c}^\top \mathbf{U}_{n-1}^{-1}\mathbf{L}_{n-1}^{-1}\mathbf{b} = a_{nn} - \mathbf{c}^\top\mathbf{A}_{n-1}^{-1}\mathbf{b}$（唯一，且它**正是 $\mathbf{A}_{n-1}$ 在 $\mathbf{A}$ 中的标量 Schur 补**！由 Schur 行列式公式还有 $u_{nn} = \Delta_n / \Delta_{n-1}$！）。
    唯一存在性得证！且当 $\Delta_n \neq 0$ 时 $\mathbf{A}$ 可逆且 $u_{nn} \neq 0$！$\blacksquare$

*(看清这个绝妙公式：$u_{kk} = \Delta_k / \Delta_{k-1}$！无行交换高斯消元遇到的第 $k$ 个主元，本质上就是相邻两阶顺序主子式之比！所以只要中间任何一阶顺序主子式 $\Delta_k = 0$，比如 $\begin{bmatrix}1&2&3\\2&4&7\\3&5&8\end{bmatrix}$ 虽可逆（$\det=1$）但 $\Delta_2 = 1\cdot 4 - 2\cdot 2 = 0$，消元第 2 步就必撞见零主元，非行交换不可！)*

---

### 4.5 矩阵行列式引理与 Sherman-Morrison-Woodbury 恒等式

现在迎来本章压轴的双子星神定理——它们在多元统计、高斯过程、数值优化（拟牛顿更新）与大规模矩阵计算中无处不在。正如第 3 节预告的，我们把它们放进**同一个分块母矩阵的双路 Schur 补消元**里，一举双收！

**定理 13.9（广义矩阵行列式引理与 Sylvester 行列式恒等式）**
设 $\mathbf{A} \in \mathbb{F}^{n \times n}$ 与 $\mathbf{C} \in \mathbb{F}^{k \times k}$ 皆可逆，$\mathbf{U} \in \mathbb{F}^{n \times k},\; \mathbf{V} \in \mathbb{F}^{k \times n}$ 为任意长方形矩阵。则：
1. **（广义矩阵行列式引理，Matrix Determinant Lemma）**
   $$\det(\mathbf{A} + \mathbf{U}\mathbf{C}\mathbf{V}) = \det(\mathbf{A})\,\det(\mathbf{C})\,\det\bigl(\mathbf{C}^{-1} + \mathbf{V}\mathbf{A}^{-1}\mathbf{U}\bigr)$$
2. **（秩-1 矩阵行列式引理）** 取 $k = 1,\; \mathbf{C} = [1],\; \mathbf{U} = \mathbf{u} \in \mathbb{F}^n,\; \mathbf{V} = \mathbf{v}^\top \in \mathbb{F}^{1 \times n}$：
   $$\det(\mathbf{A} + \mathbf{u}\mathbf{v}^\top) = \det(\mathbf{A})\bigl(1 + \mathbf{v}^\top \mathbf{A}^{-1}\mathbf{u}\bigr)$$
3. **（Sylvester / Weinstein-Aronszajn 行列式恒等式）** 对任意长方形矩阵 $\mathbf{U} \in \mathbb{F}^{n \times k},\; \mathbf{V} \in \mathbb{F}^{k \times n}$：
   $$\det(\mathbf{I}_n + \mathbf{U}\mathbf{V}) = \det(\mathbf{I}_k + \mathbf{V}\mathbf{U})$$

**定理 13.10（Sherman-Morrison-Woodbury 矩阵求逆恒等式）**
在上述相同假设下（$\mathbf{A} \in \mathbb{F}^{n \times n},\; \mathbf{C} \in \mathbb{F}^{k \times k}$ 可逆）：
1. **可逆等价性**：大矩阵 $\mathbf{A} + \mathbf{U}\mathbf{C}\mathbf{V}$ 可逆 **$\iff$** $k \times k$ 小矩阵（常称**电容矩阵，Capacitance Matrix**）$\mathbf{C}^{-1} + \mathbf{V}\mathbf{A}^{-1}\mathbf{U}$ 可逆！
2. **（Woodbury 矩阵求逆恒等式，Woodbury Matrix Identity）** 当上述可逆条件满足时：
   $$(\mathbf{A} + \mathbf{U}\mathbf{C}\mathbf{V})^{-1} = \mathbf{A}^{-1} - \mathbf{A}^{-1}\mathbf{U}\bigl(\mathbf{C}^{-1} + \mathbf{V}\mathbf{A}^{-1}\mathbf{U}\bigr)^{-1}\mathbf{V}\mathbf{A}^{-1}$$
3. **（Sherman-Morrison 秩-1 求逆公式）** 取 $k = 1,\; \mathbf{C} = [1],\; \mathbf{U} = \mathbf{u},\; \mathbf{V} = \mathbf{v}^\top$，当且仅当 $1 + \mathbf{v}^\top\mathbf{A}^{-1}\mathbf{u} \neq 0$ 时可逆，且：
   $$(\mathbf{A} + \mathbf{u}\mathbf{v}^\top)^{-1} = \mathbf{A}^{-1} - \frac{\mathbf{A}^{-1}\mathbf{u}\,\mathbf{v}^\top\mathbf{A}^{-1}}{1 + \mathbf{v}^\top\mathbf{A}^{-1}\mathbf{u}}$$
4. **（Push-Through 穿行恒等式）** 对任意非零标量 $\lambda \neq 0$ 及 $\mathbf{U} \in \mathbb{F}^{n \times k},\; \mathbf{V} \in \mathbb{F}^{k \times n}$，只要 $\lambda\mathbf{I}_n + \mathbf{UV}$（等价于 $\lambda\mathbf{I}_k + \mathbf{VU}$）可逆，恒有：
   $$(\lambda\mathbf{I}_n + \mathbf{U}\mathbf{V})^{-1}\mathbf{U} = \mathbf{U}(\lambda\mathbf{I}_k + \mathbf{V}\mathbf{U})^{-1}$$

---

**双路统一零跳步证明（定理 13.9 + 定理 13.10 一箭双雕！）**：
构造 $(n + k) \times (n + k)$ 分块母矩阵：
$$\mathbf{M} := \begin{bmatrix} \mathbf{A} & \mathbf{U} \\ -\mathbf{V} & \mathbf{C}^{-1} \end{bmatrix}$$
由于左上块 $\mathbf{A}$ 与右下块 $\mathbf{C}^{-1}$ **同时可逆**，我们对同一个 $\mathbf{M}$ 分别计算两个 Schur 补：
- **路径 A（消左上块 $\mathbf{A}$）**：$\mathbf{S}_{\mathbf{A}} = \mathbf{C}^{-1} - (-\mathbf{V})\mathbf{A}^{-1}\mathbf{U} = \mathbf{C}^{-1} + \mathbf{V}\mathbf{A}^{-1}\mathbf{U}$；
- **路径 B（消右下块 $\mathbf{C}^{-1}$）**：$\mathbf{S}_{\mathbf{C}^{-1}} = \mathbf{A} - \mathbf{U}(\mathbf{C}^{-1})^{-1}(-\mathbf{V}) = \mathbf{A} + \mathbf{U}\mathbf{C}\mathbf{V}$！

**第一步：立刻拿下定理 13.9（矩阵行列式引理 & Sylvester）**
对 $\mathbf{M}$ 分别从路径 A 和路径 B 套用定理 13.7（1）（Schur 分块行列式公式），两者必然相等：
$$\det(\mathbf{A})\,\det\bigl(\mathbf{C}^{-1} + \mathbf{V}\mathbf{A}^{-1}\mathbf{U}\bigr) = \det(\mathbf{M}) = \det(\mathbf{C}^{-1})\,\det(\mathbf{A} + \mathbf{U}\mathbf{C}\mathbf{V})$$
两边同乘 $\det(\mathbf{C}) = \bigl(\det(\mathbf{C}^{-1})\bigr)^{-1}$，立得 **广义矩阵行列式引理**：
$$\det(\mathbf{A} + \mathbf{U}\mathbf{C}\mathbf{V}) = \det(\mathbf{A})\,\det(\mathbf{C})\,\det\bigl(\mathbf{C}^{-1} + \mathbf{V}\mathbf{A}^{-1}\mathbf{U}\bigr)$$
- 取 $k=1,\;\mathbf{C}=1,\;\mathbf{U}=\mathbf{u},\;\mathbf{V}=\mathbf{v}^\top$ 即得秩-1 引理；
- 取 $\mathbf{A}=\mathbf{I}_n,\;\mathbf{C}=\mathbf{I}_k$ 立得 **Sylvester 恒等式** $\det(\mathbf{I}_n + \mathbf{UV}) = \det(\mathbf{I}_k + \mathbf{VU})$！

**第二步：立刻拿下定理 13.10（Woodbury 恒等式——揭示由来！）**
1. 由第一步的行列式等式，因为 $\det(\mathbf{A}) \neq 0$ 且 $\det(\mathbf{C}) \neq 0$，立即得出 $\det(\mathbf{A} + \mathbf{UCV}) \neq 0 \iff \det(\mathbf{C}^{-1} + \mathbf{V}\mathbf{A}^{-1}\mathbf{U}) \neq 0$，故可逆性严格等价！
2. 当二者皆可逆时，$\mathbf{M}$ 可逆且逆矩阵唯一！对 $\mathbf{M}^{-1}$ 的**左上角 $(1, 1)$ 子块**分别从路径 A（定理 13.7（3））与路径 B（定理 13.7（4））读出：
   - 路径 A 的 $(1, 1)$ 块（注意母矩阵左下块是 $-\mathbf{V}$，带上负号变减号！）：
     $$(\mathbf{M}^{-1})_{11} = \mathbf{A}^{-1} + \mathbf{A}^{-1}\mathbf{U}\,\mathbf{S}_{\mathbf{A}}^{-1}(-\mathbf{V})\mathbf{A}^{-1} = \mathbf{A}^{-1} - \mathbf{A}^{-1}\mathbf{U}\bigl(\mathbf{C}^{-1} + \mathbf{V}\mathbf{A}^{-1}\mathbf{U}\bigr)^{-1}\mathbf{V}\mathbf{A}^{-1}$$
   - 路径 B 的 $(1, 1)$ 块：
     $$(\mathbf{M}^{-1})_{11} = \mathbf{S}_{\mathbf{C}^{-1}}^{-1} = (\mathbf{A} + \mathbf{U}\mathbf{C}\mathbf{V})^{-1}$$
   令两式相等，**Woodbury 恒等式**分毫不差地诞生！

**附：2 行直接代数核验（顺手演示如何一秒检验是否写错符号！）**：
记 $\mathbf{K} := \mathbf{C}^{-1} + \mathbf{V}\mathbf{A}^{-1}\mathbf{U}$。将 Woodbury 右式左乘于 $(\mathbf{A} + \mathbf{U}\mathbf{C}\mathbf{V})$：
$$\begin{aligned}
\bigl(\mathbf{A}^{-1} - \mathbf{A}^{-1}\mathbf{U}\mathbf{K}^{-1}\mathbf{V}\mathbf{A}^{-1}\bigr)(\mathbf{A} + \mathbf{U}\mathbf{C}\mathbf{V})
&= \mathbf{I}_n + \mathbf{A}^{-1}\mathbf{U}\mathbf{C}\mathbf{V} - \mathbf{A}^{-1}\mathbf{U}\mathbf{K}^{-1}\mathbf{V} - \mathbf{A}^{-1}\mathbf{U}\mathbf{K}^{-1}(\mathbf{V}\mathbf{A}^{-1}\mathbf{U})\mathbf{C}\mathbf{V} \\
&= \mathbf{I}_n + \mathbf{A}^{-1}\mathbf{U}\mathbf{C}\mathbf{V} - \mathbf{A}^{-1}\mathbf{U}\mathbf{K}^{-1}\bigl(\underbrace{\mathbf{C}^{-1} + \mathbf{V}\mathbf{A}^{-1}\mathbf{U}}_{=\,\mathbf{K}}\bigr)\mathbf{C}\mathbf{V} \\
&= \mathbf{I}_n + \mathbf{A}^{-1}\mathbf{U}\mathbf{C}\mathbf{V} - \mathbf{A}^{-1}\mathbf{U}\mathbf{C}\mathbf{V} = \mathbf{I}_n
\end{aligned}$$
3. **证（4）Push-Through 穿行恒等式（1 行技巧！）**：直接从显而易见的分配律出发：
   $$(\lambda\mathbf{I}_n + \mathbf{U}\mathbf{V})\mathbf{U} = \lambda\mathbf{U} + \mathbf{U}\mathbf{V}\mathbf{U} = \mathbf{U}(\lambda\mathbf{I}_k + \mathbf{V}\mathbf{U})$$
   在左端左乘 $(\lambda\mathbf{I}_n + \mathbf{UV})^{-1}$、右端右乘 $(\lambda\mathbf{I}_k + \mathbf{VU})^{-1}$，一步证毕！$\blacksquare$

> ⚠️ **Sherman-Morrison 的奇异击穿陷阱**：
> 即使 $\mathbf{A}$ 非常健康地可逆，叠加一个秩-1 微扰 $\mathbf{u}\mathbf{v}^\top$ 也有可能精准把矩阵击穿变成奇异矩阵——精确判据就是分母 **$1 + \mathbf{v}^\top\mathbf{A}^{-1}\mathbf{u} = 0$**！例如 $\mathbf{A} = \mathbf{I}_2,\; \mathbf{u} = (1, 0)^\top,\; \mathbf{v} = (-1, 0)^\top$，算出 $1 + \mathbf{v}^\top\mathbf{I}_2^{-1}\mathbf{u} = 1 - 1 = 0$，确实 $\mathbf{I}_2 + \mathbf{u}\mathbf{v}^\top = \begin{bmatrix}0 & 0 \\ 0 & 1\end{bmatrix}$ 不可逆！

---

## 5. 经典手算例题精讲

### 例题 13.1（PLU 行列式实战 + $n$ 阶 Vandermonde 行列式完整手推）
1. 用高斯消元法求下述 $4 \times 4$ 矩阵的行列式（绝不蛮干展开 24 项！）：
   $$\mathbf{A} = \begin{bmatrix} 2 & 1 & 0 & -1 \\ 4 & 3 & 2 & 1 \\ 2 & 2 & 5 & 3 \\ -2 & 0 & 3 & 4 \end{bmatrix}$$
2. 完整证明 **$n$ 阶 Vandermonde 行列式**公式（与 Ch 11 Lagrange 多项式插值唯一性直接咬合！）：
   $$V_n(x_1, \dots, x_n) := \det\begin{bmatrix} 1 & x_1 & x_1^2 & \cdots & x_1^{n-1} \\ 1 & x_2 & x_2^2 & \cdots & x_2^{n-1} \\ \vdots & \vdots & \vdots & \ddots & \vdots \\ 1 & x_n & x_n^2 & \cdots & x_n^{n-1} \end{bmatrix} = \prod_{1 \le i < j \le n} (x_j - x_i)$$

**无跳步解答**：
1. **高斯消元化上三角（仅用第三类倍加行变换，行列式全程纹丝不动！）**：
   - 第 1 列消元：$R_2 \leftarrow R_2 - 2R_1,\; R_3 \leftarrow R_3 - R_1,\; R_4 \leftarrow R_4 + R_1$：
     $$\det(\mathbf{A}) = \det\begin{bmatrix} \mathbf{2} & 1 & 0 & -1 \\ 0 & \mathbf{1} & 2 & 3 \\ 0 & 1 & 5 & 4 \\ 0 & 1 & 3 & 3 \end{bmatrix}$$
   - 第 2 列消元：$R_3 \leftarrow R_3 - R_2,\; R_4 \leftarrow R_4 - R_2$：
     $$= \det\begin{bmatrix} 2 & 1 & 0 & -1 \\ 0 & 1 & 2 & 3 \\ 0 & 0 & \mathbf{3} & 1 \\ 0 & 0 & 1 & 0 \end{bmatrix}$$
   - 第 3 列消元（为避开分数，可交换 $R_3, R_4$ 令行列式变一次号，或直接 $R_4 \leftarrow R_4 - \frac{1}{3}R_3$）：
     $$= \det\begin{bmatrix} 2 & 1 & 0 & -1 \\ 0 & 1 & 2 & 3 \\ 0 & 0 & 3 & 1 \\ 0 & 0 & 0 & -\frac{1}{3} \end{bmatrix} = 2 \times 1 \times 3 \times \left(-\frac{1}{3}\right) = \mathbf{-2}$$
2. **证明 $n$ 阶 Vandermonde 行列式（数学归纳法 + 自右向左倍加列变换！）**：
   - **归纳基（$n = 2$）**：$V_2(x_1, x_2) = \det\begin{bmatrix}1 & x_1 \\ 1 & x_2\end{bmatrix} = x_2 - x_1$，成立！
   - **归纳步（设对 $n - 1$ 阶成立，证 $n$ 阶）**：在 $V_n$ 中**自右向左**依次对第 $k = n, n-1, \dots, 2$ 列执行第三类列变换 **$C_k \leftarrow C_k - x_1 C_{k-1}$**（每步均不改变行列式！）：
     - 第一行从第 2 列起全变成 $x_1^{k-1} - x_1 \cdot x_1^{k-2} = 0$！
     - 第 $j$ 行（$j \ge 2$）的第 $k$ 列变成 $x_j^{k-1} - x_1 x_j^{k-2} = x_j^{k-2}(x_j - x_1)$！
     于是：
     $$V_n(x_1, \dots, x_n) = \det\begin{bmatrix} 1 & 0 & 0 & \cdots & 0 \\ 1 & (x_2 - x_1) & x_2(x_2 - x_1) & \cdots & x_2^{n-2}(x_2 - x_1) \\ \vdots & \vdots & \vdots & \ddots & \vdots \\ 1 & (x_n - x_1) & x_n(x_n - x_1) & \cdots & x_n^{n-2}(x_n - x_1) \end{bmatrix}$$
     先按第 $1$ 行做 Laplace 展开降为 $(n-1) \times (n-1)$ 行列式，再由多重线性性从剩余矩阵的第 $j = 2, \dots, n$ 行分别提出公因式 $(x_j - x_1)$：
     $$V_n(x_1, \dots, x_n) = \left[\prod_{j=2}^{n} (x_j - x_1)\right] V_{n-1}(x_2, \dots, x_n) \stackrel{\text{归纳假设}}{=} \left[\prod_{j=2}^{n}(x_j - x_1)\right] \prod_{2 \le i < j \le n} (x_j - x_i) = \prod_{1 \le i < j \le n} (x_j - x_i)$$
   *(即刻推论：当且仅当节点 $x_1, \dots, x_n$ 两两互异时，$V_n \neq 0$，多项式插值线性方程组 $\mathbf{V}\mathbf{c} = \mathbf{y}$ 存在唯一解！)* $\blacksquare$

---

### 例题 13.2（非交换分块矩阵 Schur 补求逆 + 戳穿 $\det(\mathbf{AD}-\mathbf{BC})$ 陷阱）
给定如下 $4 \times 4$ 分块矩阵 $\mathbf{M} = \begin{bmatrix}\mathbf{A} & \mathbf{B} \\ \mathbf{C} & \mathbf{D}\end{bmatrix}$，其中四个 $2 \times 2$ 子块为：
$$\mathbf{A} = \begin{bmatrix} 1 & 2 \\ 0 & 1 \end{bmatrix}, \quad \mathbf{B} = \begin{bmatrix} 1 & 0 \\ 2 & 1 \end{bmatrix}, \quad \mathbf{C} = \begin{bmatrix} 0 & 1 \\ 1 & 1 \end{bmatrix}, \quad \mathbf{D} = \begin{bmatrix} 3 & 2 \\ 0 & 1 \end{bmatrix}$$
1. 用 Schur 补公式手算 $\det(\mathbf{M})$，并计算 $\det(\mathbf{AD} - \mathbf{BC})$ 与 $\det(\mathbf{AD} - \mathbf{CB})$ 验证非交换陷阱；
2. 用 Banachiewicz 分块求逆公式手算完整的 $\mathbf{M}^{-1}$！

**无跳步解答**：
1. **求 $\mathbf{A}^{-1}$ 与 Schur 补 $\mathbf{S} = \mathbf{D} - \mathbf{C}\mathbf{A}^{-1}\mathbf{B}$**：
   - 因 $\mathbf{A}$ 是单位上三角矩阵，$\det(\mathbf{A}) = 1$，立刻写出 $\mathbf{A}^{-1} = \begin{bmatrix} 1 & -2 \\ 0 & 1 \end{bmatrix}$；
   - 依次计算：
     $$\mathbf{A}^{-1}\mathbf{B} = \begin{bmatrix} 1 & -2 \\ 0 & 1 \end{bmatrix}\begin{bmatrix} 1 & 0 \\ 2 & 1 \end{bmatrix} = \begin{bmatrix} -3 & -2 \\ 2 & 1 \end{bmatrix}, \qquad \mathbf{C}\mathbf{A}^{-1} = \begin{bmatrix} 0 & 1 \\ 1 & 1 \end{bmatrix}\begin{bmatrix} 1 & -2 \\ 0 & 1 \end{bmatrix} = \begin{bmatrix} 0 & 1 \\ 1 & -1 \end{bmatrix}$$
     $$\mathbf{C}\mathbf{A}^{-1}\mathbf{B} = \begin{bmatrix} 0 & 1 \\ 1 & 1 \end{bmatrix}\begin{bmatrix} -3 & -2 \\ 2 & 1 \end{bmatrix} = \begin{bmatrix} 2 & 1 \\ -1 & -1 \end{bmatrix}$$
   - 故 **Schur 补**：
     $$\mathbf{S} = \mathbf{D} - \mathbf{C}\mathbf{A}^{-1}\mathbf{B} = \begin{bmatrix} 3 & 2 \\ 0 & 1 \end{bmatrix} - \begin{bmatrix} 2 & 1 \\ -1 & -1 \end{bmatrix} = \begin{bmatrix} 1 & 1 \\ 1 & 2 \end{bmatrix}$$
   - 由 Schur 行列式公式：**$\det(\mathbf{M}) = \det(\mathbf{A})\det(\mathbf{S}) = 1 \times (1\cdot 2 - 1\cdot 1) = \mathbf{1}$**！
   - **戳穿非交换陷阱**：$\mathbf{AD} = \begin{bmatrix}3 & 4 \\ 0 & 1\end{bmatrix}$，而 $\mathbf{BC} = \begin{bmatrix}0 & 1 \\ 1 & 3\end{bmatrix},\; \mathbf{CB} = \begin{bmatrix}2 & 1 \\ 3 & 1\end{bmatrix}$，故：
     $$\det(\mathbf{AD} - \mathbf{BC}) = \det\begin{bmatrix}3 & 3 \\ -1 & -2\end{bmatrix} = -3 \neq 1, \qquad \det(\mathbf{AD} - \mathbf{CB}) = \det\begin{bmatrix}1 & 3 \\ -3 & 0\end{bmatrix} = 9 \neq 1$$
     （可见盲目套用标量公式彻底翻车！）
2. **用 Banachiewicz 分块公式组装完整 $\mathbf{M}^{-1}$**：
   - 先求 $2 \times 2$ 逆 $\mathbf{S}^{-1} = \frac{1}{1}\begin{bmatrix}2 & -1 \\ -1 & 1\end{bmatrix} = \begin{bmatrix}2 & -1 \\ -1 & 1\end{bmatrix}$；
   - 算出右上块与左下块：
     $$-\mathbf{A}^{-1}\mathbf{B}\mathbf{S}^{-1} = -\begin{bmatrix} -3 & -2 \\ 2 & 1 \end{bmatrix}\begin{bmatrix} 2 & -1 \\ -1 & 1 \end{bmatrix} = -\begin{bmatrix} -4 & 1 \\ 3 & -1 \end{bmatrix} = \begin{bmatrix} 4 & -1 \\ -3 & 1 \end{bmatrix}$$
     $$-\mathbf{S}^{-1}\mathbf{C}\mathbf{A}^{-1} = -\begin{bmatrix} 2 & -1 \\ -1 & 1 \end{bmatrix}\begin{bmatrix} 0 & 1 \\ 1 & -1 \end{bmatrix} = -\begin{bmatrix} -1 & 3 \\ 1 & -2 \end{bmatrix} = \begin{bmatrix} 1 & -3 \\ -1 & 2 \end{bmatrix}$$
   - 最后算左上块 $\mathbf{A}^{-1} + (\mathbf{A}^{-1}\mathbf{B}\mathbf{S}^{-1})(\mathbf{C}\mathbf{A}^{-1})$：
     $$\begin{bmatrix} 1 & -2 \\ 0 & 1 \end{bmatrix} + \begin{bmatrix} -4 & 1 \\ 3 & -1 \end{bmatrix}\begin{bmatrix} 0 & 1 \\ 1 & -1 \end{bmatrix} = \begin{bmatrix} 1 & -2 \\ 0 & 1 \end{bmatrix} + \begin{bmatrix} 1 & -5 \\ -1 & 4 \end{bmatrix} = \begin{bmatrix} 2 & -7 \\ -1 & 5 \end{bmatrix}$$
   - 拼装成完整 $4 \times 4$ 精确逆矩阵：
     $$\mathbf{M}^{-1} = \begin{bmatrix} 2 & -7 & 4 & -1 \\ -1 & 5 & -3 & 1 \\ 1 & -3 & 2 & -1 \\ -1 & 2 & -1 & 1 \end{bmatrix}$$
     *(仅做几次 $2 \times 2$ 乘加就干脆利落地求出了 $4 \times 4$ 精确整数逆，与后文 SymPy 校验逐元全等！)* $\blacksquare$

---

### 例题 13.3（秩-1 矩阵行列式引理与 Sherman-Morrison 实战：全 1 矩阵加对角阵）
在多元统计（等方差等协方差结构）与图论（完全图拉普拉斯矩阵）中反复出现如下 $n \times n$ 矩阵（$\mathbf{1}_n = (1, 1, \dots, 1)^\top \in \mathbb{R}^n$，$\alpha \neq 0$）：
$$\mathbf{M}_n(\alpha, \beta) := \alpha\mathbf{I}_n + \beta\,\mathbf{1}_n\mathbf{1}_n^\top = \begin{bmatrix} \alpha + \beta & \beta & \cdots & \beta \\ \beta & \alpha + \beta & \cdots & \beta \\ \vdots & \vdots & \ddots & \vdots \\ \beta & \beta & \cdots & \alpha + \beta \end{bmatrix}$$
1. 用秩-1 矩阵行列式引理 2 行求出 $\det\bigl(\mathbf{M}_n(\alpha, \beta)\bigr)$，并指出全部奇异临界条件；
2. 当矩阵可逆时，用 Sherman-Morrison 公式 3 行求出 $\mathbf{M}_n(\alpha, \beta)^{-1}$ 的显式闭式公式！

**无跳步解答**：
1. 令 $\mathbf{A} = \alpha\mathbf{I}_n$（可逆，且 $\det\mathbf{A} = \alpha^n,\; \mathbf{A}^{-1} = \frac{1}{\alpha}\mathbf{I}_n$）、$\mathbf{u} = \beta\mathbf{1}_n$、$\mathbf{v} = \mathbf{1}_n$。
   先算内积标量：$\mathbf{v}^\top\mathbf{A}^{-1}\mathbf{u} = \mathbf{1}_n^\top\left(\frac{1}{\alpha}\mathbf{I}_n\right)(\beta\mathbf{1}_n) = \frac{\beta}{\alpha}\mathbf{1}_n^\top\mathbf{1}_n = \frac{n\beta}{\alpha}$。
   直接代入**秩-1 矩阵行列式引理（定理 13.9（2））**：
   $$\det\bigl(\mathbf{M}_n(\alpha, \beta)\bigr) = \alpha^n \left(1 + \frac{n\beta}{\alpha}\right) = \mathbf{\alpha^{n-1}(\alpha + n\beta)}$$
   *(由连续性该式对 $\alpha = 0$ 亦成立！因此 $\mathbf{M}_n(\alpha, \beta)$ 奇异当且仅当 **$\alpha = 0$**（此时秩为 $1$）或 **$\alpha + n\beta = 0$**（即 $\beta = -\alpha/n$，此时每行和全为 $0$，向量 $\mathbf{1}_n$ 掉进零空间！）。)*
2. 当 $\alpha \neq 0$ 且 $\alpha + n\beta \neq 0$ 时，分母 $1 + \mathbf{v}^\top\mathbf{A}^{-1}\mathbf{u} = \frac{\alpha + n\beta}{\alpha} \neq 0$。直接代入 **Sherman-Morrison 公式（定理 13.10（3））**：
   $$\begin{aligned}
   \bigl(\alpha\mathbf{I}_n + \beta\,\mathbf{1}_n\mathbf{1}_n^\top\bigr)^{-1}
   &= \frac{1}{\alpha}\mathbf{I}_n - \frac{\left(\frac{1}{\alpha}\beta\mathbf{1}_n\right)\left(\frac{1}{\alpha}\mathbf{1}_n^\top\right)}{1 + \frac{n\beta}{\alpha}} \\
   &= \frac{1}{\alpha}\mathbf{I}_n - \frac{\beta}{\alpha(\alpha + n\beta)}\,\mathbf{1}_n\mathbf{1}_n^\top
   \end{aligned}$$
   *(1 秒心算验算：乘以 $(\alpha\mathbf{I}_n + \beta\mathbf{1}_n\mathbf{1}_n^\top)$，非对角系数的 $\mathbf{1}_n\mathbf{1}_n^\top$ 前总共凑出 $\frac{\beta}{\alpha} - \frac{\beta}{\alpha+n\beta} - \frac{n\beta^2}{\alpha(\alpha+n\beta)} = \frac{\beta(\alpha+n\beta) - \alpha\beta - n\beta^2}{\alpha(\alpha+n\beta)} = 0$，严谨归 $\mathbf{I}_n$！)* $\blacksquare$

---

## 6. Python 可视化与数值/符号验证

本节配套脚本 [`scripts/ch13_determinants_schur_woodbury.py`](../scripts/ch13_determinants_schur_woodbury.py) 在 `mathexpert` Conda 环境中实跑生成两张核心教学配图，并用 SymPy 符号引擎与 NumPy/SciPy 逐项核验了本章全部例题与定理：
- **图 1** 直观呈现 2D 四象限有向面积/定向翻转画廊（正拉伸、剪切保面积、负翻转逆变顺、奇异压扁）与 3D 平行六面体有向体积缩放；
- **图 2** 一图打通“双路 Schur 消元推导矩阵行列式引理与 Woodbury 恒等式”的完整结构，并实测 $k = 10$ 低秩修正下维度 $n$ 从 $100$ 增至 $2200$ 时的求解耗时——在 $n = 2200$ 处 Woodbury 仅需 $0.17\text{ ms}$，比直接稠密求解（$65.5\text{ ms}$）**提速 380 余倍**，同时全维度解的最大相对误差仅为 $4.27 \times 10^{-15}$！

![第 13 章核心直觉（一）：行列式的几何灵魂——有向体积缩放因子与空间定向指示器](../assets/ch13_determinant_volume_and_orientation.png)

![第 13 章核心直觉（二）：Schur 补双路消元母原理与 Woodbury 低秩求逆加速实证](../assets/ch13_schur_and_woodbury_speedup.png)

### 完整可独立运行的 Python 脚本（逐行注释对应数学公式）

```python
"""
第 13 章配套脚本：行列式有向体积与定向几何、分块矩阵 Schur 补、
矩阵行列式引理与 Sherman-Morrison-Woodbury 恒等式的符号校验与数值加速实验。
保存路径：scripts/ch13_determinants_schur_woodbury.py
"""

import sys
import time
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, FancyArrowPatch
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import sympy as sp
from scipy import linalg

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
# 图 1 右图：3×3 体积缩放演示矩阵（各列为平行六面体的三条棱向量）
MAT_3D_VOL = np.array([
    [1.6, 0.5, 0.3],
    [0.2, 1.4, 0.4],
    [0.1, 0.2, 1.3],
], dtype=float)

# 图 2 右图：Woodbury 基准计时实验参数
WOODBURY_RANK_K = 10                                  # 低秩微扰的秩 k（满足 k << n）
WOODBURY_N_LIST = [100, 200, 400, 700, 1100, 1600, 2200]  # 矩阵维度 n 梯度
BENCH_REPEATS = 5                                     # 每个维度重复计时取中位数，消除偶发抖动
# ==============================================================================


def solve_woodbury_diag(diag_a: np.ndarray, U: np.ndarray, C: np.ndarray,
                        V: np.ndarray, b: np.ndarray) -> np.ndarray:
    """
    利用 Sherman-Morrison-Woodbury 恒等式精确求解 (diag(a) + U C V) x = b：
        (A + U C V)^{-1} b = A^{-1} b - A^{-1} U (C^{-1} + V A^{-1} U)^{-1} V A^{-1} b
    其中 A = diag(diag_a) 为可逆对角阵，全程仅需 O(n k^2 + k^3) 运算，绝不显式构造 n×n 稠密矩阵！
    """
    # 第 1 步：计算 A^{-1} b 与 A^{-1} U（对角阵求逆只需逐行相除，耗时 O(n k)）
    inv_a = 1.0 / diag_a
    a_inv_b = inv_a * b                          # 形状 (n,)
    a_inv_u = inv_a[:, None] * U                 # 形状 (n, k)

    # 第 2 步：构造 k×k 小矩阵（电容矩阵）M_cap = C^{-1} + V A^{-1} U，耗时 O(n k^2 + k^3)
    c_inv = np.linalg.inv(C)
    m_cap = c_inv + V @ a_inv_u                  # 形状 (k, k)

    # 第 3 步：求解 k 维小线性方程组 M_cap w = V (A^{-1} b)，耗时 O(k^3)
    rhs_small = V @ a_inv_b                      # 形状 (k,)
    w = np.linalg.solve(m_cap, rhs_small)        # 形状 (k,)

    # 第 4 步：合并低秩修正项，耗时 O(n k)
    return a_inv_b - a_inv_u @ w


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 13 章行列式、Vandermonde、Schur 补与 Woodbury 恒等式的完整符号与数值校验。"""
    print("=" * 84)
    print("第 13 章核心数学命题：SymPy 精确符号与 NumPy / SciPy 数值验证")
    print("=" * 84)

    # 1. 例题 13.1：4×4 矩阵行列式（PLU 乘积 vs SymPy 精确值）+ Vandermonde 符号分解
    A_ex1 = sp.Matrix([
        [2,  1,  0, -1],
        [4,  3,  2,  1],
        [2,  2,  5,  3],
        [-2, 0,  3,  4],
    ])
    det_sym = A_ex1.det()
    P_sc, L_sc, U_sc = linalg.lu(np.array(A_ex1.tolist(), dtype=float))
    det_plu = np.linalg.det(P_sc) * np.prod(np.diag(U_sc))
    print("[1] 例题 13.1：4×4 矩阵行列式与 Vandermonde 行列式符号校验:")
    print(f"    SymPy 精确 det(A) = {det_sym} | PLU 主元连乘 (-1)^s ∏ u_ii = {det_plu:.6f}")

    x1, x2, x3, x4 = sp.symbols("x1 x2 x3 x4")
    V_mat = sp.Matrix([
        [1, x1, x1**2, x1**3],
        [1, x2, x2**2, x2**3],
        [1, x3, x3**2, x3**3],
        [1, x4, x4**2, x4**3],
    ])
    v_det_factored = sp.factor(V_mat.det())
    v_expected = (x2 - x1) * (x3 - x1) * (x4 - x1) * (x3 - x2) * (x4 - x2) * (x4 - x3)
    print(f"    4×4 Vandermonde 符号展开因式分解 == ∏(x_j - x_i) ? -> {sp.simplify(v_det_factored - v_expected) == 0}")

    # 2. 例题 13.2：非交换分块矩阵 Schur 补、分块求逆与 det(AD-BC) 陷阱证伪
    A_blk = sp.Matrix([[1, 2], [0, 1]])
    B_blk = sp.Matrix([[1, 0], [2, 1]])
    C_blk = sp.Matrix([[0, 1], [1, 1]])
    D_blk = sp.Matrix([[3, 2], [0, 1]])
    M_blk = sp.BlockMatrix([[A_blk, B_blk], [C_blk, D_blk]]).as_explicit()

    A_inv = A_blk.inv()
    S_schur = D_blk - C_blk * A_inv * B_blk
    S_inv = S_schur.inv()

    # 按 Banachiewicz 分块逆公式手工拼装
    M_inv_formula = sp.BlockMatrix([
        [A_inv + A_inv * B_blk * S_inv * C_blk * A_inv, -A_inv * B_blk * S_inv],
        [-S_inv * C_blk * A_inv,                         S_inv],
    ]).as_explicit()

    det_M = M_blk.det()
    det_schur = A_blk.det() * S_schur.det()
    det_wrong_ad_bc = (A_blk * D_blk - B_blk * C_blk).det()
    det_wrong_ad_cb = (A_blk * D_blk - C_blk * B_blk).det()

    print("\n[2] 例题 13.2：非交换 4×4 分块矩阵 Schur 补与分块求逆全校验:")
    print(f"    Schur 补 S = D - C A^{{-1}} B = {S_schur.tolist()}")
    print(f"    真 det(M) = {det_M} | det(A)·det(S) = {det_schur}（完全一致！）")
    print(f"    ⚠️ 非交换反例：det(AD - BC) = {det_wrong_ad_bc}，det(AD - CB) = {det_wrong_ad_cb}（全错！）")
    print(f"    Banachiewicz 分块逆 == M.inv() 逐元精确相等 ? -> {M_inv_formula == M_blk.inv()}")
    print(f"    M^-1 精确整数矩阵 = {M_blk.inv().tolist()}")
    print(f"    伴随矩阵检验 M * adj(M) == det(M) * I_4 ? -> {M_blk * M_blk.adjugate() == det_M * sp.eye(4)}")

    # 3. 跨章闭环 Ch 12：顺序主子式与无行交换 LU 存在条件校验
    A_nolup = sp.Matrix([[1, 2, 3], [2, 4, 7], [3, 5, 8]])
    print("\n[3] 跨章闭环 Ch 12：顺序主子式判定无行交换 LU 存在性:")
    print(f"    反例矩阵 A = {A_nolup.tolist()} | det(A) = {A_nolup.det()} (可逆！)")
    print(f"    顺序主子式 Δ_1 = {A_nolup[:1, :1].det()}, Δ_2 = {A_nolup[:2, :2].det()} (=0 -> 必触发行交换！)")

    # 4. 例题 13.3：α I_n + β 1 1^T 的行列式引理与 Sherman-Morrison 符号验证
    alpha, beta = sp.symbols("alpha beta", nonzero=True)
    n_sm = 4
    ones = sp.ones(n_sm, 1)
    M_sm = alpha * sp.eye(n_sm) + beta * (ones * ones.T)
    det_sm_formula = alpha**(n_sm - 1) * (alpha + n_sm * beta)
    inv_sm_formula = (sp.eye(n_sm) / alpha) - (beta / (alpha * (alpha + n_sm * beta))) * (ones * ones.T)
    print("\n[4] 例题 13.3：M = α I_4 + β 1 1^T 矩阵行列式引理与 Sherman-Morrison 符号校验:")
    print(f"    det(M) == α^3 (α + 4β) ? -> {sp.simplify(M_sm.det() - det_sm_formula) == 0}")
    print(f"    M * M_inv_SM == I_4 ?    -> {sp.simplify(M_sm * inv_sm_formula - sp.eye(n_sm)) == sp.zeros(n_sm)}")

    # 5. Sylvester 行列式恒等式与一般长方形矩阵的 Woodbury 恒等式数值高精度验证
    rng = np.random.default_rng(13)
    n_test, k_test = 120, 6
    A_num = rng.standard_normal((n_test, n_test)) + 4.0 * np.eye(n_test)
    U_num = rng.standard_normal((n_test, k_test))
    V_num = rng.standard_normal((k_test, n_test))
    C_num = rng.standard_normal((k_test, k_test)) + 3.0 * np.eye(k_test)

    sylv_lhs = np.linalg.det(np.eye(n_test) + 0.1 * U_num @ V_num)
    sylv_rhs = np.linalg.det(np.eye(k_test) + 0.1 * V_num @ U_num)
    sylv_rel = abs(sylv_lhs - sylv_rhs) / abs(sylv_lhs)

    _, logdet_lhs = np.linalg.slogdet(A_num + U_num @ C_num @ V_num)
    A_inv_num = np.linalg.inv(A_num)
    C_inv_num = np.linalg.inv(C_num)
    _, ld_A = np.linalg.slogdet(A_num)
    _, ld_C = np.linalg.slogdet(C_num)
    _, ld_cap = np.linalg.slogdet(C_inv_num + V_num @ A_inv_num @ U_num)
    logdet_rhs = ld_A + ld_C + ld_cap

    inv_direct = np.linalg.inv(A_num + U_num @ C_num @ V_num)
    inv_woodbury = A_inv_num - A_inv_num @ U_num @ np.linalg.inv(C_inv_num + V_num @ A_inv_num @ U_num) @ V_num @ A_inv_num
    wood_rel_err = np.linalg.norm(inv_direct - inv_woodbury, "fro") / np.linalg.norm(inv_direct, "fro")

    print("\n[5] Sylvester 行列式恒等式、矩阵行列式引理与 Woodbury 数值精度校验 (n=120, k=6):")
    print(f"    Sylvester 相对误差 |det(I_n+UV) - det(I_k+VU)| / |lhs| = {sylv_rel:.2e}")
    print(f"    对数行列式引理残差 |ln|A+UCV| - (ln|A|+ln|C|+ln|C^{{-1}}+VA^{{-1}}U|)| = {abs(logdet_lhs - logdet_rhs):.2e}")
    print(f"    Woodbury 逆矩阵 Frobenius 相对误差 = {wood_rel_err:.2e}")
    print("=" * 84)


def _draw_parallelogram(ax: plt.Axes, M: np.ndarray, origin: np.ndarray,
                        fc: str, ec: str, label_title: str, det_str: str,
                        orient_mode: str) -> None:
    """在指定偏移中心绘制 2×2 矩阵作用在单位正方形上的像（含列向量箭头与定向弯曲箭头）。"""
    c1, c2 = M[:, 0], M[:, 1]
    pts = np.array([origin, origin + c1, origin + c1 + c2, origin + c2])
    u_pts = np.array([origin, origin + [1.0, 0.0], origin + [1.0, 1.0], origin + [0.0, 1.0]])
    ax.add_patch(Polygon(u_pts, closed=True, facecolor="#f1f5f9", edgecolor="#94a3b8",
                         linestyle="--", linewidth=1.1, alpha=0.75, zorder=2))

    if orient_mode != "zero":
        ax.add_patch(Polygon(pts, closed=True, facecolor=fc, edgecolor=ec, linewidth=2.0, alpha=0.35, zorder=3))
        ax.add_patch(Polygon(pts, closed=True, facecolor="none", edgecolor=ec, linewidth=1.9, zorder=4))
    else:
        ax.plot([origin[0], origin[0] + c1[0] + c2[0]],
                [origin[1], origin[1] + c1[1] + c2[1]], color=ec, linewidth=3.4, zorder=5)

    ax.annotate("", xy=origin + c1, xytext=origin,
                arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=2.3, mutation_scale=13), zorder=6)
    ax.annotate("", xy=origin + c2, xytext=origin,
                arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.3, mutation_scale=13), zorder=6)

    if orient_mode == "pos":
        ax.text(origin[0] + c1[0] * 0.62, origin[1] + c1[1] * 0.62 - 0.24, r"$\mathbf{a}_1$", color=PALETTE["blue"], fontsize=9.2, fontweight="bold", zorder=8)
        ax.text(origin[0] + c2[0] * 0.56 - 0.28, origin[1] + c2[1] * 0.56 + 0.06, r"$\mathbf{a}_2$", color="#c2410c", fontsize=9.2, fontweight="bold", zorder=8)
    elif orient_mode == "shear":
        ax.text(origin[0] + 0.52, origin[1] - 0.24, r"$\mathbf{a}_1$", color=PALETTE["blue"], fontsize=9.2, fontweight="bold", zorder=8)
        ax.text(origin[0] + c2[0] * 0.45 - 0.26, origin[1] + c2[1] * 0.58 + 0.08, r"$\mathbf{a}_2$", color="#c2410c", fontsize=9.2, fontweight="bold", zorder=8)
    elif orient_mode == "neg":
        ax.text(origin[0] + c1[0] * 0.52 - 0.28, origin[1] + c1[1] * 0.62 + 0.04, r"$\mathbf{a}_1$", color=PALETTE["blue"], fontsize=9.2, fontweight="bold", zorder=8)
        ax.text(origin[0] + c2[0] * 0.62 + 0.04, origin[1] + c2[1] * 0.62 - 0.26, r"$\mathbf{a}_2$", color="#c2410c", fontsize=9.2, fontweight="bold", zorder=8)
    else:
        ax.text(origin[0] + c1[0] * 0.80 - 0.16, origin[1] + c1[1] * 0.80 + 0.24, r"$\mathbf{a}_1$", color=PALETTE["blue"], fontsize=9.2, fontweight="bold", zorder=8)
        ax.text(origin[0] + c2[0] * 0.45 - 0.20, origin[1] + c2[1] * 0.45 + 0.20, r"$\mathbf{a}_2$", color="#c2410c", fontsize=9.2, fontweight="bold", zorder=8)

    if orient_mode in ("pos", "shear", "neg"):
        p_start = origin + 0.36 * c1 / (np.linalg.norm(c1) + 1e-12)
        p_end = origin + 0.36 * c2 / (np.linalg.norm(c2) + 1e-12)
        rad = 0.32 if orient_mode != "neg" else -0.32
        ax.add_patch(FancyArrowPatch(p_start, p_end, connectionstyle=f"arc3,rad={rad}",
                                     arrowstyle="-|>", mutation_scale=11, color=ec, linewidth=1.8, zorder=7))
        center = origin + 0.5 * (c1 + c2)
        orient_txt = "逆时针 (+)" if orient_mode != "neg" else "顺时针 (−)"
        ax.text(center[0], center[1], orient_txt, ha="center", va="center", fontsize=8.2, fontweight="bold", color=ec,
                zorder=9, bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor=ec, alpha=0.90))
    else:
        ax.text(origin[0] + 1.42, origin[1] + 0.22, "压扁共线！\n面积 = 0", ha="center", va="center", fontsize=8.0,
                fontweight="bold", color=ec, zorder=9, bbox=dict(boxstyle="round,pad=0.18", facecolor="#faf5ff", edgecolor=ec, alpha=0.95))

    ax.text(origin[0] + 0.85, origin[1] + 2.02, f"{label_title}\n{det_str}", ha="center", va="center", fontsize=8.8,
            fontweight="bold", color=PALETTE["dark"], linespacing=1.30,
            bbox=dict(boxstyle="round,pad=0.22", facecolor="#f8fafc", edgecolor="#cbd5e1", alpha=0.95))


def plot_determinant_volume_and_orientation() -> None:
    """绘制图 1：左图 2D 四象限有向面积与定向翻转画廊 + 右图 3D 平行六面体有向体积缩放。"""
    apply_style()
    fig = plt.figure(figsize=(15.2, 6.6))
    ax1 = fig.add_subplot(1, 2, 1)
    ax2 = fig.add_subplot(1, 2, 2, projection="3d")

    ax1.set_xlim(-0.55, 6.35); ax1.set_ylim(-0.55, 5.65); ax1.set_aspect("equal"); ax1.axis("off")
    _draw_parallelogram(ax1, np.array([[1.6, 0.4], [0.3, 1.45]]), np.array([0.10, 3.00]),
                        PALETTE["blue"], PALETTE["blue"], "① 拉伸变形（保逆时针定向）", r"$\det(\mathbf{A}_1) = +2.20$", "pos")
    _draw_parallelogram(ax1, np.array([[1.0, 0.85], [0.0, 1.0]]), np.array([3.50, 3.00]),
                        PALETTE["green"], "#15803d", "② 剪切变换（底高不变，面积守恒）", r"$\det(\mathbf{E}) = +1.00$", "shear")
    _draw_parallelogram(ax1, np.array([[0.40, 1.50], [1.20, 0.50]]), np.array([0.10, 0.05]),
                        PALETTE["red"], PALETTE["red"], "③ 镜像翻转（逆时针 → 顺时针！）", r"$\det(\mathbf{A}_2) = -1.60$", "neg")
    _draw_parallelogram(ax1, np.array([[1.20, 0.60], [0.80, 0.40]]), np.array([3.50, 0.05]),
                        PALETTE["purple"], PALETTE["purple"], "④ 奇异退化（两列线性相关）", r"$\det(\mathbf{A}_0) = 0$", "zero")
    ax1.text(2.90, -0.42, r"灰虚线方框 = 原始单位正方形（面积 $+1$）；蓝箭头 = 第一列 $\mathbf{a}_1$，橙箭头 = 第二列 $\mathbf{a}_2$",
             ha="center", va="center", fontsize=8.4, color="#475569", fontweight="bold")
    ax1.set_title(r"2D 几何本质：$\det(\mathbf{A})$ = 平行四边形的有向面积（绝对值缩放 + 符号记定向）", fontsize=10.6, fontweight="bold", pad=8)

    B = MAT_3D_VOL
    b1, b2, b3 = B[:, 0], B[:, 1], B[:, 2]
    det_B = np.linalg.det(B)

    def _box_faces(v1: np.ndarray, v2: np.ndarray, v3: np.ndarray) -> list[list[np.ndarray]]:
        o = np.zeros(3)
        return [
            [o, v1, v1 + v2, v2], [v3, v1 + v3, v1 + v2 + v3, v2 + v3],
            [o, v1, v1 + v3, v3], [v2, v1 + v2, v1 + v2 + v3, v2 + v3],
            [o, v2, v2 + v3, v3], [v1, v1 + v2, v1 + v2 + v3, v1 + v3],
        ]

    ax2.add_collection3d(Poly3DCollection(_box_faces(np.array([1., 0., 0.]), np.array([0., 1., 0.]), np.array([0., 0., 1.])),
                                          facecolors="#e2e8f0", edgecolors="#64748b", linewidths=1.0, linestyles="--", alpha=0.18))
    ax2.add_collection3d(Poly3DCollection(_box_faces(b1, b2, b3), facecolors="#93c5fd", edgecolors=PALETTE["blue"], linewidths=1.35, alpha=0.22))
    ax2.add_collection3d(Poly3DCollection([[np.zeros(3), b1, b1 + b2, b2]], facecolors="#86efac", edgecolors="#15803d", linewidths=1.8, alpha=0.40))

    ax2.quiver(0, 0, 0, b1[0], b1[1], b1[2], color=PALETTE["blue"], linewidth=2.6, arrow_length_ratio=0.11)
    ax2.quiver(0, 0, 0, b2[0], b2[1], b2[2], color=PALETTE["orange"], linewidth=2.6, arrow_length_ratio=0.11)
    ax2.quiver(0, 0, 0, b3[0], b3[1], b3[2], color=PALETTE["red"], linewidth=2.6, arrow_length_ratio=0.11)

    n_vec = np.cross(b1, b2)
    n_unit = n_vec / np.linalg.norm(n_vec)
    h_val = float(np.dot(b3, n_unit))
    foot = b3 - h_val * n_unit
    ax2.plot([b3[0], foot[0]], [b3[1], foot[1]], [b3[2], foot[2]], color=PALETTE["purple"], linestyle=":", linewidth=2.2)
    ax2.scatter([foot[0]], [foot[1]], [foot[2]], color=PALETTE["purple"], s=34)

    ax2.text(b1[0] + 0.08, b1[1] - 0.14, b1[2], r"$\mathbf{b}_1$", color=PALETTE["blue"], fontsize=10.5, fontweight="bold")
    ax2.text(b2[0] + 0.06, b2[1] + 0.14, b2[2] + 0.08, r"$\mathbf{b}_2$", color="#c2410c", fontsize=10.5, fontweight="bold")
    ax2.text(b3[0] - 0.16, b3[1], b3[2] + 0.12, r"$\mathbf{b}_3$", color=PALETTE["red"], fontsize=10.5, fontweight="bold")
    mid_h = 0.5 * (b3 + foot)
    ax2.text(mid_h[0] - 0.25, mid_h[1] - 0.55, mid_h[2] + 0.05, f"高 $h={h_val:.2f}$", color=PALETTE["purple"],
             fontsize=9.0, fontweight="bold", bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor=PALETTE["purple"], alpha=0.96))

    base_area = float(np.linalg.norm(n_vec))
    ax2.text2D(0.03, 0.94,
               f"单位立方体体积（灰虚线）= $1.00$\n绿底面积 $\\|\\mathbf{{b}}_1 \\times \\mathbf{{b}}_2\\| = {base_area:.2f}$，高 $h = {h_val:.2f}$\n"
               f"平行六面体有向体积 $\\det(\\mathbf{{B}}) = {det_B:.2f} > 0$（右手系）",
               transform=ax2.transAxes, fontsize=8.5, va="top", color=PALETTE["dark"], linespacing=1.42,
               bbox=dict(boxstyle="round,pad=0.30", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.95))
    ax2.set_xlim(0.0, 2.45); ax2.set_ylim(0.0, 2.25); ax2.set_zlim(0.0, 1.95)
    ax2.set_xlabel("$x$", fontsize=10, labelpad=4); ax2.set_ylabel("$y$", fontsize=10, labelpad=4); ax2.set_zlabel("$z$", fontsize=10, labelpad=4)
    ax2.view_init(elev=22, azim=-56)
    ax2.set_title(r"3D 几何本质：$\det(\mathbf{B})$ = 平行六面体有向体积（底面积 $\times$ 高）", fontsize=10.6, fontweight="bold", pad=8)

    fig.suptitle(r"第 13 章核心直觉（一）：行列式的几何灵魂——有向体积缩放因子与空间定向指示器", fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch13_determinant_volume_and_orientation.png")
    plt.close(fig)


def plot_schur_and_woodbury_speedup() -> None:
    """绘制图 2：左图分块矩阵双路 Schur 消元推导图解 + 右图 Woodbury 求解实测耗时对比。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.4), gridspec_kw={"width_ratios": [1.08, 1.0]})

    ax1.set_xlim(0.0, 10.0); ax1.set_ylim(0.0, 8.2); ax1.axis("off")
    ax1.add_patch(FancyBboxPatch((1.35, 5.95), 7.30, 2.05, boxstyle="round,pad=0.14", facecolor="#f8fafc", edgecolor="#64748b", linewidth=1.8))
    ax1.text(5.00, 7.72, r"同一个分块母矩阵 $\mathbf{M} \in \mathbb{F}^{(n+k)\times(n+k)}$（设 $\mathbf{A},\; \mathbf{C}$ 皆可逆）",
             ha="center", va="center", fontsize=9.4, fontweight="bold", color=PALETTE["dark"])
    ax1.text(2.45, 6.80, r"$\mathbf{M} =$", ha="center", va="center", fontsize=11.0, fontweight="bold", color=PALETTE["dark"])
    ax1.plot([3.12, 2.98, 2.98, 3.12], [7.42, 7.42, 6.18, 6.18], color=PALETTE["dark"], lw=1.8)
    ax1.plot([6.10, 6.24, 6.24, 6.10], [7.42, 7.42, 6.18, 6.18], color=PALETTE["dark"], lw=1.8)
    ax1.add_patch(FancyBboxPatch((3.16, 6.66), 1.72, 0.70, boxstyle="round,pad=0.02", facecolor="#dbeafe", edgecolor=PALETTE["blue"], lw=1.4))
    ax1.text(4.02, 7.01, r"$\mathbf{A}\;(n\times n)$", ha="center", va="center", fontsize=8.8, fontweight="bold", color=PALETTE["blue"])
    ax1.add_patch(FancyBboxPatch((4.96, 6.66), 1.08, 0.70, boxstyle="round,pad=0.02", facecolor="#f1f5f9", edgecolor="#94a3b8", lw=1.2))
    ax1.text(5.50, 7.01, r"$\mathbf{U}\;(n\times k)$", ha="center", va="center", fontsize=8.3, color=PALETTE["dark"])
    ax1.add_patch(FancyBboxPatch((3.16, 6.22), 1.72, 0.38, boxstyle="round,pad=0.02", facecolor="#f1f5f9", edgecolor="#94a3b8", lw=1.2))
    ax1.text(4.02, 6.41, r"$-\mathbf{V}\;(k\times n)$", ha="center", va="center", fontsize=8.3, color=PALETTE["dark"])
    ax1.add_patch(FancyBboxPatch((4.96, 6.22), 1.08, 0.38, boxstyle="round,pad=0.02", facecolor="#ffedd5", edgecolor=PALETTE["orange"], lw=1.4))
    ax1.text(5.50, 6.41, r"$\mathbf{C}^{-1}\;(k\times k)$", ha="center", va="center", fontsize=8.3, fontweight="bold", color="#c2410c")
    ax1.text(7.42, 6.80, "两种块消元顺序\n必得同一个\n行列式与逆矩阵！", ha="center", va="center", fontsize=8.0, color="#475569", linespacing=1.35)

    ax1.annotate("", xy=(2.48, 5.25), xytext=(3.85, 5.92), arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=2.2))
    ax1.annotate("", xy=(7.52, 5.25), xytext=(6.15, 5.92), arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.2))
    ax1.text(1.95, 5.62, r"路径 A：先消左上 $\mathbf{A}$", ha="center", va="center", fontsize=8.3, fontweight="bold", color=PALETTE["blue"])
    ax1.text(8.05, 5.62, r"路径 B：先消右下 $\mathbf{C}^{-1}$", ha="center", va="center", fontsize=8.3, fontweight="bold", color="#c2410c")

    ax1.add_patch(FancyBboxPatch((0.20, 2.95), 4.52, 2.24, boxstyle="round,pad=0.12", facecolor="#f0f9ff", edgecolor=PALETTE["blue"], linewidth=1.6))
    ax1.text(2.46, 4.90, r"$\mathbf{A}$ 的 Schur 补（仅 $k\times k$ 小块！）", ha="center", va="center", fontsize=8.6, fontweight="bold", color=PALETTE["blue"])
    ax1.text(2.46, 4.35, r"$\mathbf{S}_{\mathbf{A}} = \mathbf{C}^{-1} + \mathbf{V}\mathbf{A}^{-1}\mathbf{U}$", ha="center", va="center", fontsize=9.6, fontweight="bold", color=PALETTE["dark"])
    ax1.text(2.46, 3.52, r"$\det(\mathbf{M}) = \det(\mathbf{A})\,\det(\mathbf{S}_{\mathbf{A}})$" + "\n" +
             r"$(\mathbf{M}^{-1})_{11} = \mathbf{A}^{-1} - \mathbf{A}^{-1}\mathbf{U}\mathbf{S}_{\mathbf{A}}^{-1}\mathbf{V}\mathbf{A}^{-1}$",
             ha="center", va="center", fontsize=8.2, color=PALETTE["dark"], linespacing=1.48)

    ax1.add_patch(FancyBboxPatch((5.28, 2.95), 4.52, 2.24, boxstyle="round,pad=0.12", facecolor="#fff7ed", edgecolor=PALETTE["orange"], linewidth=1.6))
    ax1.text(7.54, 4.90, r"$\mathbf{C}^{-1}$ 的 Schur 补（目标 $n\times n$ 大阵！）", ha="center", va="center", fontsize=8.6, fontweight="bold", color="#c2410c")
    ax1.text(7.54, 4.35, r"$\mathbf{S}_{\mathbf{C}^{-1}} = \mathbf{A} + \mathbf{U}\mathbf{C}\mathbf{V}$", ha="center", va="center", fontsize=9.6, fontweight="bold", color=PALETTE["dark"])
    ax1.text(7.54, 3.52, r"$\det(\mathbf{M}) = \det(\mathbf{C}^{-1})\,\det(\mathbf{A} + \mathbf{U}\mathbf{C}\mathbf{V})$" + "\n" +
             r"$(\mathbf{M}^{-1})_{11} = (\mathbf{A} + \mathbf{U}\mathbf{C}\mathbf{V})^{-1}$",
             ha="center", va="center", fontsize=8.2, color=PALETTE["dark"], linespacing=1.48)

    ax1.annotate("", xy=(2.46, 2.15), xytext=(2.46, 2.92), arrowprops=dict(arrowstyle="-|>", color=PALETTE["green"], lw=2.2))
    ax1.annotate("", xy=(7.54, 2.15), xytext=(7.54, 2.92), arrowprops=dict(arrowstyle="-|>", color=PALETTE["green"], lw=2.2))
    ax1.text(5.00, 2.54, "比对两边结果，瞬间锁定两大神公式！", ha="center", va="center", fontsize=8.4, fontweight="bold",
             color="#15803d", bbox=dict(boxstyle="round,pad=0.18", facecolor="#f0fdf4", edgecolor="#86efac", alpha=0.95))

    ax1.add_patch(FancyBboxPatch((0.20, 0.20), 9.60, 1.90, boxstyle="round,pad=0.14", facecolor="#f0fdf4", edgecolor=PALETTE["green"], linewidth=2.0))
    ax1.text(5.00, 1.62, r"① 矩阵行列式引理：$\det(\mathbf{A}+\mathbf{UCV}) = \det(\mathbf{A})\,\det(\mathbf{C})\,\det(\mathbf{C}^{-1}+\mathbf{V}\mathbf{A}^{-1}\mathbf{U})$",
             ha="center", va="center", fontsize=8.5, fontweight="bold", color="#15803d")
    ax1.text(5.00, 0.76, r"② Woodbury 逆恒等式：$(\mathbf{A}+\mathbf{UCV})^{-1} = \mathbf{A}^{-1} - \mathbf{A}^{-1}\mathbf{U}(\mathbf{C}^{-1}+\mathbf{V}\mathbf{A}^{-1}\mathbf{U})^{-1}\mathbf{V}\mathbf{A}^{-1}$",
             ha="center", va="center", fontsize=8.4, fontweight="bold", color=PALETTE["dark"])
    ax1.set_title("双路 Schur 补消元：一箭双雕推演行列式引理与 Woodbury 恒等式", fontsize=10.5, fontweight="bold", pad=8)

    rng = np.random.default_rng(2027)
    n_arr = np.array(WOODBURY_N_LIST, dtype=int)
    t_direct, t_woodbury, max_rel_err = [], [], 0.0
    _ = np.linalg.solve(np.eye(64) + 0.01 * rng.standard_normal((64, 64)), np.ones(64))

    for n_val in n_arr:
        diag_a = rng.uniform(1.5, 4.0, size=n_val)
        U = rng.standard_normal((n_val, WOODBURY_RANK_K)) / np.sqrt(n_val)
        V = rng.standard_normal((WOODBURY_RANK_K, n_val)) / np.sqrt(n_val)
        C = np.eye(WOODBURY_RANK_K) + 0.2 * rng.standard_normal((WOODBURY_RANK_K, WOODBURY_RANK_K))
        b = rng.standard_normal(n_val)

        dt_d, x_d = [], None
        for _ in range(BENCH_REPEATS):
            t0 = time.perf_counter()
            x_d = np.linalg.solve(np.diag(diag_a) + (U @ C) @ V, b)
            dt_d.append((time.perf_counter() - t0) * 1e3)
        t_direct.append(float(np.median(dt_d)))

        inner_loops, dt_w, x_w = 25, [], None
        for _ in range(BENCH_REPEATS):
            t0 = time.perf_counter()
            for _ in range(inner_loops):
                x_w = solve_woodbury_diag(diag_a, U, C, V, b)
            dt_w.append((time.perf_counter() - t0) * 1e3 / inner_loops)
        t_woodbury.append(float(np.median(dt_w)))

        rel_err = float(np.linalg.norm(x_w - x_d, np.inf) / np.linalg.norm(x_d, np.inf))
        max_rel_err = max(max_rel_err, rel_err)

    t_direct_arr, t_wood_arr = np.array(t_direct), np.array(t_woodbury)
    speedup_max = t_direct_arr[-1] / t_wood_arr[-1]

    ax2.loglog(n_arr, t_direct_arr, "o-", color=PALETTE["red"], linewidth=2.4, markersize=6.5, label=r"直接稠密求解 $(\mathbf{D}+\mathbf{UCV})\mathbf{x}=\mathbf{b}$ [$O(n^3)$]")
    ax2.loglog(n_arr, t_wood_arr, "s-", color=PALETTE["green"], linewidth=2.4, markersize=6.5, label=rf"Woodbury 恒等式求解 ($k={WOODBURY_RANK_K}$) [$O(nk^2 + k^3)$]")
    ref_n3 = t_direct_arr[-2] * (n_arr / n_arr[-2])**3 * 1.45
    ref_n1 = t_wood_arr[-2] * (n_arr / n_arr[-2])**1 * 0.68
    ax2.loglog(n_arr, ref_n3, "--", color=PALETTE["red"], alpha=0.45, linewidth=1.3, label=r"参考斜率 $\propto n^3$")
    ax2.loglog(n_arr, ref_n1, ":", color=PALETTE["green"], alpha=0.65, linewidth=1.5, label=r"参考斜率 $\propto n$")

    ax2.annotate("", xy=(n_arr[-1], t_wood_arr[-1] * 1.18), xytext=(n_arr[-1], t_direct_arr[-1] * 0.85),
                 arrowprops=dict(arrowstyle="<->", color=PALETTE["blue"], lw=2.0))
    ax2.text(n_arr[-1] * 0.88, np.sqrt(t_direct_arr[-1] * t_wood_arr[-1]), f"实测加速\n{speedup_max:.0f} 倍！",
             ha="right", va="center", fontsize=9.2, fontweight="bold", color=PALETTE["blue"],
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95))

    exp_err = int(np.floor(np.log10(max_rel_err)))
    mant_err = max_rel_err / (10.0 ** exp_err)
    ax2.set_ylim(min(t_wood_arr.min(), ref_n1.min()) * 0.16, max(t_direct_arr.max(), ref_n3.max()) * 2.2)
    ax2.text(0.96, 0.04,
             "全维度实测最大解误差：\n"
             rf"$\|\mathbf{{x}}_{{\mathrm{{Woodbury}}}} - \mathbf{{x}}_{{\mathrm{{direct}}}}\|_\infty / \|\mathbf{{x}}_{{\mathrm{{direct}}}}\|_\infty = {mant_err:.2f} \times 10^{{{exp_err}}}$" + "\n"
             "（精确到机器精度，零近似误差！）",
             transform=ax2.transAxes, ha="right", va="bottom", fontsize=8.2, color=PALETTE["dark"], linespacing=1.42,
             bbox=dict(boxstyle="round,pad=0.28", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.96))
    ax2.set_xlabel(r"矩阵维度 $n$（对数尺度）", fontsize=10.5)
    ax2.set_ylabel("单次求解中位耗时（毫秒 ms，对数尺度）", fontsize=10.5)
    ax2.set_xlim(85, 2800)
    ax2.legend(loc="upper left", fontsize=8.2, framealpha=0.95)
    ax2.set_title(rf"Woodbury 数值实测（固定低秩 $k={WOODBURY_RANK_K}$）：精确降维百倍提速", fontsize=10.5, fontweight="bold", pad=8)

    fig.suptitle(r"第 13 章核心直觉（二）：Schur 补双路消元母原理与 Woodbury 低秩求逆加速实证", fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch13_schur_and_woodbury_speedup.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_determinant_volume_and_orientation()
    plot_schur_and_woodbury_speedup()
```

---

## 7. 本章小结与分级刻意练习

### 核心脉络与 4 条记忆锚点
1. **行列式的公理本质与几何双职责**：唯一满足“多重线性 + 交替性 + 单位归一化”的 Leibniz 函数就是行列式——绝对值 $|\det\mathbf{A}|$ 测量 $n$ 维有向体积缩放倍率，正负号记录空间是否翻面，归零代表降维不可逆；牢记 $\det(\mathbf{AB})=\det(\mathbf{A})\det(\mathbf{B})$、$\det(\mathbf{A}^\top)=\det(\mathbf{A})$、$\det(c\mathbf{A})=c^n\det(\mathbf{A})$ 以及**切勿误以为 $\det(\mathbf{A}+\mathbf{B})=\det(\mathbf{A})+\det(\mathbf{B})$**！
2. **理论闭式 vs 数值计算的分工**：Laplace 展开、伴随矩阵 $\mathbf{A}\,\mathrm{adj}(\mathbf{A})=\det(\mathbf{A})\mathbf{I}_n$ 与 Cramer 法则提供了无价的解析与可微性结构，但高维数值计算行列式务必走 PLU 分解 $\det(\mathbf{A})=(-1)^s\prod u_{ii}$；并且最高阶非零子式补齐了矩阵秩的第 5 等价刻画。
3. **Schur 补是一切分块公式的母节点**：分块消元 $\mathbf{M} = \mathbf{L}_b\mathbf{D}_b\mathbf{U}_b$ 催生残差块 $\mathbf{S}_{\mathbf{A}} = \mathbf{D} - \mathbf{C}\mathbf{A}^{-1}\mathbf{B}$，一举派生出分块行列式 $\det(\mathbf{A})\det(\mathbf{S}_{\mathbf{A}})$、Guttman 秩可加公式、Banachiewicz 分块逆与**无行交换 LU 存在的顺序主子式非零充要条件**——绝不可在非交换子块上照搬标量 $\det(\mathbf{AD}-\mathbf{BC})$！
4. **双路 Schur 消元锁死 Woodbury 与行列式引理**：对同一母矩阵 $\begin{bmatrix}\mathbf{A}&\mathbf{U}\\-\mathbf{V}&\mathbf{C}^{-1}\end{bmatrix}$ 走两条消元路径，同时诞生了 **矩阵行列式引理**、**Sylvester 恒等式 $\det(\mathbf{I}_n+\mathbf{UV})=\det(\mathbf{I}_k+\mathbf{VU})$** 与 **Woodbury 求逆恒等式**，将大规模低秩微扰求逆从 $O(n^3)$ 精准压扁到 $O(nk^2+k^3)$！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题
1. **五大高频陷阱体检**（判断正误，假命题必须给出具体反例！）：
   - （a）对任意 $3 \times 3$ 矩阵 $\mathbf{A}$，$\det(2\mathbf{A}) = 2\det(\mathbf{A})$；
   - （b）对任意 $n \times n$ 矩阵 $\mathbf{A}, \mathbf{B}$，$\det(\mathbf{A} + \mathbf{B}) = \det(\mathbf{A}) + \det(\mathbf{B})$；
   - （c）若分块矩阵 $\mathbf{M} = \begin{bmatrix}\mathbf{A} & \mathbf{B} \\ \mathbf{C} & \mathbf{D}\end{bmatrix}$ 的四个子块都是 $2 \times 2$ 方阵且 $\mathbf{A}\mathbf{C} = \mathbf{C}\mathbf{A}$（即使 $\mathbf{A}$ 不可逆！），依然有 $\det(\mathbf{M}) = \det(\mathbf{AD} - \mathbf{CB})$；*(提示：考虑连续性极限 $\mathbf{A} + \varepsilon\mathbf{I}_2$ 随 $\varepsilon \to 0$！)*
   - （d）只要 $\mathbf{A} \in \mathbb{R}^{n \times n}$ 可逆，对任意非零向量 $\mathbf{u}, \mathbf{v} \in \mathbb{R}^n$，$\mathbf{A} + \mathbf{u}\mathbf{v}^\top$ 必定也可逆；
   - （e）若可逆方阵 $\mathbf{A} \in \mathbb{R}^{n \times n}$ 存在无需行交换的 $\mathbf{A} = \mathbf{L}\mathbf{U}$ 分解，则 $\mathbf{A}$ 的主对角线第一个元素 $a_{11}$ 必然非零！
2. **用三维几何解释行列式符号**：在 $\mathbb{R}^3$ 中，记三个标准基 $\mathbf{e}_1, \mathbf{e}_2, \mathbf{e}_3$ 构成右手系。若线性变换把整个空间绕 $z$ 轴旋转 $\theta$ 角，再沿 $xy$ 平面做镜像反射（$z \mapsto -z$），不写矩阵算子具体数值，1 秒说出其行列式的精确值！

#### 🟡 计算与手推证明题
3. **奇数阶反对称矩阵必奇异**：
   设实矩阵 $\mathbf{A} \in \mathbb{R}^{n \times n}$ 满足**反对称（Skew-Symmetric）**条件 $\mathbf{A}^\top = -\mathbf{A}$。
   - （a）3 行证明：当 $n$ 为**奇数**时，必有 $\det(\mathbf{A}) = 0$（即奇数阶反对称阵永不可逆！）；
   - （b）构造一个 $2 \times 2$ 非奇异反对称实矩阵，说明偶数阶时结论不成立！
4. **伴随矩阵的行列式恒等式**：
   设 $\mathbf{A} \in \mathbb{F}^{n \times n}$（$n \ge 2$）。
   - （a）当 $\det(\mathbf{A}) \neq 0$ 时，利用 $\mathbf{A}\,\mathrm{adj}(\mathbf{A}) = \det(\mathbf{A})\mathbf{I}_n$ 证明：
     $$\det\bigl(\mathrm{adj}(\mathbf{A})\bigr) = \bigl(\det(\mathbf{A})\bigr)^{n-1}$$
   - （b）当 $\mathbf{A}$ 不可逆（$\det(\mathbf{A}) = 0$）时，上式是否仍然成立？给出完整分情况讨论证明（提示：利用定理 13.4 按 $\mathrm{rank}(\mathbf{A}) \le n - 2$ 与 $\mathrm{rank}(\mathbf{A}) = n - 1$ 分开讨论！）。
5. **用 Sylvester 恒等式速算超高阶行列式**：
   不通过常规消元，仅用 3 行求出下述 $n \times n$ 矩阵 $\mathbf{K} = \mathbf{I}_n + \mathbf{u}\mathbf{v}^\top + \mathbf{w}\mathbf{z}^\top$ 在 $n = 100$ 时的精确行列式，其中 $\mathbf{u} = \mathbf{e}_1 + \mathbf{e}_2,\; \mathbf{v} = \mathbf{e}_1 + 2\mathbf{e}_2,\; \mathbf{w} = \mathbf{e}_1 - \mathbf{e}_2,\; \mathbf{z} = 3\mathbf{e}_1 + \mathbf{e}_2$！（*提示：写成 $\mathbf{I}_{100} + \mathbf{U}\mathbf{V}$，压扁成 $2 \times 2$ 行列式！*）

#### 🔵 Python 探索与验证题
6. 打开 [`scripts/ch13_determinants_schur_woodbury.py`](../scripts/ch13_determinants_schur_woodbury.py)：
   - 保持 $n = 1000$ 不变，让低秩参数 $k$ 从 $5$ 逐步增大到 $50, 100, 300, 600, 900$，实测绘制“Woodbury 耗时 vs 直接求解耗时”随 $k/n$ 比例变化的交叉曲线，亲眼找到 Woodbury 相对直接求逆的**盈亏平衡点（Break-even Ratio $k/n$）**！
   - 用 SymPy 生成符号 $3 \times 3$、$4 \times 4$、$5 \times 5$ 一般反对称矩阵，实测验证练习 3 中的结论，并观察 $4 \times 4$ 反对称矩阵的行列式居然是一个多项式的**完全平方**（著名的 **Pfaffian 平方定理**）！

---

<details>
<summary><strong>点击查看全部练习的分步参考解答（请先独立思考后再展开）</strong></summary>

#### 练习 1 解答
- **（a）假！** 由标量数乘幂次律，$\det(c\mathbf{A}) = c^n\det(\mathbf{A})$。对 $3 \times 3$ 矩阵取 $\mathbf{A} = \mathbf{I}_3$，则 $\det(2\mathbf{I}_3) = 2^3 \cdot 1 = 8 \neq 2$！
- **（b）假！** 反例：$\mathbf{A} = \mathbf{I}_2,\; \mathbf{B} = \mathbf{I}_2$，则 $\det(\mathbf{A}+\mathbf{B}) = \det(2\mathbf{I}_2) = 4 \neq 1 + 1 = 2$！
- **（c）真！** 当 $\mathbf{A}$ 可逆且 $\mathbf{AC} = \mathbf{CA}$ 时，正文已证 $\det(\mathbf{M}) = \det(\mathbf{A})\det(\mathbf{D}-\mathbf{C}\mathbf{A}^{-1}\mathbf{B}) = \det(\mathbf{AD}-\mathbf{A}\mathbf{C}\mathbf{A}^{-1}\mathbf{B}) = \det(\mathbf{AD}-\mathbf{CB})$。当 $\mathbf{A}$ 不可逆时，考虑多项式 $\det(\mathbf{A} + t\mathbf{I}_2)$（关于 $t$ 仅有至多 $2$ 个根！），对所有充分小的非零 $t \neq 0$，矩阵 $\mathbf{A}_t := \mathbf{A} + t\mathbf{I}_2$ 可逆且仍满足 $\mathbf{A}_t \mathbf{C} = (\mathbf{A}+t\mathbf{I}_2)\mathbf{C} = \mathbf{CA} + t\mathbf{C} = \mathbf{C}\mathbf{A}_t$！故对一切小 $t \neq 0$ 有 $\det\begin{bmatrix}\mathbf{A}+t\mathbf{I}_2 & \mathbf{B} \\ \mathbf{C} & \mathbf{D}\end{bmatrix} = \det((\mathbf{A}+t\mathbf{I}_2)\mathbf{D} - \mathbf{CB})$；两端都是关于 $t$ 的多项式（连续函数！），令 $t \to 0$ 立得原式对奇异 $\mathbf{A}$ 依然严格成立！
- **（d）假！** 反例：$\mathbf{A} = \mathbf{I}_2,\; \mathbf{u} = (1, 0)^\top,\; \mathbf{v} = (-1, 0)^\top$，算出 $1 + \mathbf{v}^\top\mathbf{A}^{-1}\mathbf{u} = 0$，故 $\mathbf{A}+\mathbf{u}\mathbf{v}^\top = \begin{bmatrix}0 & 0 \\ 0 & 1\end{bmatrix}$ 奇异不可逆！
- **（e）真！** 由定理 13.8（无行交换 LU 存在条件），全部顺序主子式非零，特别地第 1 阶顺序主子式 $\Delta_1 = \det([a_{11}]) = a_{11} \neq 0$！

#### 练习 2 解答
绕 $z$ 轴旋转 $\theta$ 角是刚体保定向旋转，不改变体积也不翻面，行列式为 **$+1$**；沿 $xy$ 平面镜像反射（$z \mapsto -z$）不改变体积但将右手系翻成了左手系，行列式为 **$-1$**！由乘积法则，复合变换的行列式精准等于 $(+1) \times (-1) = \mathbf{-1}$！

#### 练习 3 解答
- **（a）**：由转置不变性（定理 13.3（3））及标量数乘幂次律：
  $$\det(\mathbf{A}) = \det(\mathbf{A}^\top) = \det(-\mathbf{A}) = (-1)^n \det(\mathbf{A})$$
  当 $n$ 为奇数时 $(-1)^n = -1$，故 $\det(\mathbf{A}) = -\det(\mathbf{A}) \implies 2\det(\mathbf{A}) = 0 \implies \det(\mathbf{A}) = 0$！
- **（b）**：偶数阶反例：取 $2 \times 2$ 矩阵 $\mathbf{A} = \begin{bmatrix}0 & 1 \\ -1 & 0\end{bmatrix}$，满足 $\mathbf{A}^\top = -\mathbf{A}$，但 $\det(\mathbf{A}) = 0 - (-1) = 1 \neq 0$，完全可逆！$\blacksquare$

#### 练习 4 解答
- **（a）当 $\det(\mathbf{A}) \neq 0$**：对 $\mathbf{A}\,\mathrm{adj}(\mathbf{A}) = \det(\mathbf{A})\,\mathbf{I}_n$ 两端同时取行列式，左侧用乘积法则，右侧用数乘幂次律（$\det(\mathbf{A})$ 是标量！）：
  $$\det(\mathbf{A})\cdot\det\bigl(\mathrm{adj}(\mathbf{A})\bigr) = \bigl(\det(\mathbf{A})\bigr)^n \cdot \det(\mathbf{I}_n) = \bigl(\det(\mathbf{A})\bigr)^n$$
  因 $\det(\mathbf{A}) \neq 0$，两端消去一个 $\det(\mathbf{A})$ 即证 $\det(\mathrm{adj}(\mathbf{A})) = (\det(\mathbf{A}))^{n-1}$！
- **（b）当 $\det(\mathbf{A}) = 0$ 时依然成立（两端皆为 $0$！）**：
  - 若 $\mathrm{rank}(\mathbf{A}) \le n - 2$：由定理 13.4，一切 $(n - 1)$ 阶子式全为零，故 $\mathrm{adj}(\mathbf{A}) = \mathbf{O}$，显然 $\det(\mathrm{adj}(\mathbf{A})) = 0 = 0^{n-1}$！
  - 若 $\mathrm{rank}(\mathbf{A}) = n - 1$：由 $\mathbf{A}\,\mathrm{adj}(\mathbf{A}) = \det(\mathbf{A})\mathbf{I}_n = \mathbf{O}$，可知 $\mathrm{adj}(\mathbf{A})$ 的每一列都落在 $\ker(\mathbf{A})$ 中，故 $\mathrm{rank}(\mathrm{adj}(\mathbf{A})) \le \dim\ker(\mathbf{A}) = n - (n - 1) = 1 < n$（因 $n \ge 2$）！因此 $\mathrm{adj}(\mathbf{A})$ 必定奇异，故 $\det(\mathrm{adj}(\mathbf{A})) = 0 = 0^{n-1}$！$\blacksquare$

#### 练习 5 解答
将矩阵写为 $\mathbf{K} = \mathbf{I}_{100} + \mathbf{U}\mathbf{V}$，其中 $\mathbf{U} = [\mathbf{u},\; \mathbf{w}] \in \mathbb{R}^{100 \times 2}$，$\mathbf{V} = \begin{bmatrix}\mathbf{v}^\top \\ \mathbf{z}^\top\end{bmatrix} \in \mathbb{R}^{2 \times 100}$！
先算极小的 $2 \times 2$ 矩阵 $\mathbf{V}\mathbf{U}$：
$$\mathbf{V}\mathbf{U} = \begin{bmatrix} \mathbf{v}^\top\mathbf{u} & \mathbf{v}^\top\mathbf{w} \\ \mathbf{z}^\top\mathbf{u} & \mathbf{z}^\top\mathbf{w} \end{bmatrix} = \begin{bmatrix} 1\cdot 1 + 2\cdot 1 & 1\cdot 1 + 2\cdot(-1) \\ 3\cdot 1 + 1\cdot 1 & 3\cdot 1 + 1\cdot(-1) \end{bmatrix} = \begin{bmatrix} 3 & -1 \\ 4 & 2 \end{bmatrix}$$
直接套用 **Sylvester 行列式恒等式（定理 13.9（3））**：
$$\det(\mathbf{K}) = \det(\mathbf{I}_{100} + \mathbf{UV}) = \det(\mathbf{I}_2 + \mathbf{VU}) = \det\begin{bmatrix} 4 & -1 \\ 4 & 3 \end{bmatrix} = 4 \times 3 - (-1) \times 4 = \mathbf{16} \qquad \blacksquare$$

#### 练习 6 解答
在 $n = 1000$ 时，由于 Woodbury 需要执行两次 $n \times k$ 与 $k \times n$ 级别的矩阵乘加加上 $k \times k$ 求逆，总计算量约为 $2n k^2 + \frac{2}{3}k^3$（当求解向量而非构造全逆时甚至仅 $O(nk^2+k^3)$），一般当 $k \lesssim 0.25\,n \sim 0.4\,n$ 时 Woodbury 占据压倒性优势，而当 $k$ 接近 $n$（变成满秩更新）时反而不如直接求解快！对于 $4 \times 4$ 一般实反对称矩阵 $\mathbf{A} = (a_{ij})$（$a_{ii}=0,\; a_{ji}=-a_{ij}$），SymPy 展开因式分解会精准吐出 $\det(\mathbf{A}) = (a_{12}a_{34} - a_{13}a_{24} + a_{14}a_{23})^2 \ge 0$！

</details>
