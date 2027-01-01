# 第 11 章：线性映射、矩阵表示、基变换与对偶空间

> **第 3 卷 · 线性代数与矩阵论（2 / 9）**

---

## 1. 章节导读与知识坐标

- **前置依赖**：[第 01 章：数理逻辑、证明方法与集合论语言](./ch01_logic_proofs_sets.md)（等价关系）、[第 02 章：映射、函数、实数完备性与上下确界](./ch02_maps_reals_sup_inf.md)（单射/满射/双射与映射复合）、[第 09 章：特殊函数、含参变量积分与 Dirac $\delta$](./ch09_special_functions_leibniz_dirac.md)（积分与点评估泛函直觉），以及 [第 10 章：向量空间、子空间、基与维数](./ch10_vector_spaces_subspaces_basis.md)（基扩充定理、维数良定义性、坐标向量 $[\mathbf{v}]_{\mathcal{B}}$ 与商空间 $V / U$）。
- **本章核心问题**：
  1. 什么是保持向量空间结构不变的“合法动作”（**线性映射**）？为什么一个无穷点集上的线性映射，竟然只要盯住有限个基向量的落点就能被一张**矩阵** 100% 无损压缩记录？
  2. 一个线性映射 $T : V \to W$ 究竟把多少维度“压死成了零”（**核 $\ker T$**），又把多少维度送进了目标空间（**像 $\mathrm{im}\,T$**）？**秩-零化度定理**与**第一同构定理（$V / \ker T \cong \mathrm{im}\,T$）**怎样把第 10 章的商空间与维数守恒严丝合缝地焊在一起？
  3. 矩阵乘法为什么要规定成看似古怪的“行点乘列”而不是逐元素相乘？**矩阵乘法的四种等价视角**各自有什么威力？同一个算子换一套基底为什么会变成**相似矩阵 $\mathbf{P}^{-1}\mathbf{A}\mathbf{P}$**？而科研论文里神出鬼没的**对偶空间 $V^*$** 与**对偶映射 $T^*$**，又如何揭开矩阵转置 $\mathbf{A}^\top$ 的真正代数灵魂？
- **本章知识清单**：
  - **线性映射**定义、向量空间 $\mathcal{L}(V, W)$、**基上取值唯一决定线性映射定理**；
  - **核 $\ker T$**、**像 $\mathrm{im}\,T$**、单射核判别法（$\ker T = \{\mathbf{0}\}$）与**线性同构**；
  - **秩-零化度定理（Rank-Nullity Theorem）**、**第一同构定理（$V / \ker T \cong \mathrm{im}\,T$）**、有限维同维单满等价与无穷维移位算子反例；
  - 线性映射的**矩阵表示 $[T]_{\mathcal{B} \to \mathcal{C}}$**、**映射复合 $\leftrightarrow$ 矩阵乘法**推导，以及**矩阵乘法的四种等价视角**（内积/列组合/行组合/秩-1 外积求和）；
  - **过渡矩阵 $\mathbf{P}$**、坐标反变律 $[\mathbf{v}]_{\mathcal{B}} = \mathbf{P}^{-1}[\mathbf{v}]_{\mathcal{E}}$、**基变换与相似矩阵 $\mathbf{B} = \mathbf{P}^{-1}\mathbf{A}\mathbf{P}$**，以及**迹的循环不变性与相似不变量**；
  - **线性泛函与对偶空间 $V^*$**、**对偶基 $\mathcal{B}^*$**（等高线标尺几何与 Lagrange 插值基）、**对偶映射 $T^*$ 与转置定理 $[T^*] = [T]^\top$**、**零化子 $U^0$**（附 4 行纯对偶证 $\mathrm{rank}(\mathbf{A}^\top) = \mathrm{rank}(\mathbf{A})$！）及**二次对偶典范同构 $V \cong V^{**}$**。

---

## 2. 从已知出发：把“静物画”变成“动态电影”

第 10 章里，我们搭好了舞台（向量空间 $V$）并铺上了网格（基与坐标）。但如果空间里什么事都不发生，那只是一张静止的画。线性代数真正让人拍案叫绝的飞跃在于：**引入让空间动起来的“线性映射（Linear Map）”，并彻底打破“矩阵只是一张数字表格”的陈旧观念！**

高中或传统工科线代课往往一上来就把矩阵当作一堆硬邦邦的数表，死记硬背“左边横着扫、右边竖着扫、对应相乘再相加”的矩阵乘法口诀，再硬背一句“相似矩阵是 $\mathbf{P}^{-1}\mathbf{A}\mathbf{P}$”。结果读论文时一遇到非标准基、抽象算子或对偶空间 $V^*$ 就彻底懵圈。

本章将把**因果顺序彻底翻正**：
1. **先有抽象的线性映射 $T : V \to W$**（它是客观的几何变形或算子动作，不依赖任何坐标系）；
2. **一旦选定输入基和输出基**，把基向量的像一列一列排成数表，就自然诞生了**矩阵**；
3. **两个线性映射连续复合 $S \circ T$**，迫使矩阵乘法**唯一必然**地长成“行点乘列”的模样；
4. **给同一个算子换一套更合身的基底衣服**，就自然推导出 $\mathbf{B} = \mathbf{P}^{-1}\mathbf{A}\mathbf{P}$；
5. **把映射的落脚点选成标量域 $\mathbb{F}$**，就自然打开了现代分析、微分几何与凸优化中无处不在的**对偶空间 $V^*$**！

---

## 3. 核心直觉与几何图像

### 直觉 1：矩阵的每一列，就是对应标准基向量“飞到了哪里”
请看后文图 1 的 2×2 变换画廊：线性映射最迷人的几何特征是——**它把原点锁死不动，且保持所有网格线依然是等距平行直线**（绝不掰弯、绝不扭曲成弧线！）。
正因如此，想知道整个二维平面上无穷多个点都飞去了哪儿，你根本不用挨个记录——**只需死死盯住两根基向量 $\mathbf{e}_1$（蓝）和 $\mathbf{e}_2$（橙）的落点 $T(\mathbf{e}_1)$ 与 $T(\mathbf{e}_2)$**，然后把它们分别写进矩阵的第 1 列和第 2 列！
- **旋转 $\mathbf{R}$**：网格整体刚体转过 $40^\circ$，正方形仍是等面积正方形，没有任何向量被压成零（$\ker = \{\mathbf{0}\},\; \mathrm{im} = \mathbb{R}^2$）；
- **对角缩放 $\mathbf{S}$**：两根坐标轴方向互不串扰，沿 $x_1$ 拉长 $1.65$ 倍、沿 $x_2$ 压扁至 $0.65$ 倍；
- **水平剪切 $\mathbf{H}$**：底边 $\mathbf{e}_1$ 纹丝不动，纵轴 $\mathbf{e}_2$ 向右滑成 $(0.85, 1)^\top$，正方形变成等底等高的平行四边形；
- **正交投影 $\mathbf{P}_L$（秩-零化度定理现场！）**：两列 $(0.8, 0.4)^\top$ 与 $(0.4, 0.2)^\top$ 居然共线！整张二维网格被一巴掌拍扁进 1 维绿色直线 **$\mathrm{im}\,T$**（$\dim = 1$），而整条与之垂直的红色虚线 **$\ker T$**（$\dim = 1$）全军覆没被压成了原点 $\mathbf{0}$——丢失的维度 $1$ 加上存活的维度 $1$，正好守恒等于输入维数 $2$！

### 直觉 2：相似矩阵 $\mathbf{B} = \mathbf{P}^{-1}\mathbf{A}\mathbf{P}$ = “翻译 $\to$ 行动 $\to$ 反翻译”
请看后文图 2 左图：同一个几何变形 $T$，在标准直角基 $\mathcal{E}$ 下长成一副密密麻麻、纵横耦合的稠密矩阵 $\mathbf{A} = \begin{bmatrix}1.5 & 1 \\ 0.5 & 1\end{bmatrix}$；可一旦你顺着它天然的拉伸主轴 $\mathbf{b}_1 = (2, 1)^\top$ 与 $\mathbf{b}_2 = (-1, 1)^\top$ 换上斜交新基 $\mathcal{B}$，这个变换立刻原形毕露——不过是“沿 $\mathbf{b}_1$ 拉长 $2$ 倍、沿 $\mathbf{b}_2$ 压扁 $0.5$ 倍”的极简对角阵 $\mathbf{B} = \mathrm{diag}(2, 0.5)$！
为什么公式恰好是 $\mathbf{B} = \mathbf{P}^{-1}\mathbf{A}\mathbf{P}$？想像你只会说“新基语言”，而机器 $\mathbf{A}$ 只懂“旧基语言”：
1. 先拿 $\mathbf{P}$ 把新基坐标翻译成旧基坐标；
2. 再让 $\mathbf{A}$ 在旧基世界里执行变换；
3. 最后拿 $\mathbf{P}^{-1}$ 把旧基结果翻译回新基语言！
合起来正是 **$\mathbf{P}^{-1}\mathbf{A}\mathbf{P}$**！

### 直觉 3：对偶空间 $V^*$ 的元素 = “等间距平行等高线标尺”
请看后文图 2 右图：如果说原空间 $V$ 里的向量是一根根“箭头”，那么对偶空间 $V^*$ 里的线性泛函 $\varphi : V \to \mathbb{R}$ 几何上就是一张张**等间距平行等高线标尺**！
- 蓝线簇 $\varphi_1 = 0, 1, 2$ 精准平行于 $\mathbf{b}_2$（保证 $\varphi_1(\mathbf{b}_2) = 0$），且恰好在 $\mathbf{b}_1$ 箭头尖端刻度为 $1$（$\varphi_1(\mathbf{b}_1) = 1$）；
- 橙线簇 $\varphi_2 = 0, 1, 2$ 精准平行于 $\mathbf{b}_1$（保证 $\varphi_2(\mathbf{b}_1) = 0$），且恰好在 $\mathbf{b}_2$ 箭头尖端刻度为 $1$（$\varphi_2(\mathbf{b}_2) = 1$）；
- 于是任意插进一根红色箭头 $\mathbf{v} = (1, 2)^\top$，只需低头数一数它的尖端落在哪条蓝等高线（$\varphi_1 = 1$）与哪条橙等高线（$\varphi_2 = 1$）的交点上，立刻直接读出新基坐标 **$[\mathbf{v}]_{\mathcal{B}} = (\varphi_1(\mathbf{v}), \varphi_2(\mathbf{v}))^\top = (1, 1)^\top$**！

---

## 4. 严谨定义、核心定理与无跳步推导

### 4.1 线性映射、唯一延拓、核 $\ker T$ 与像 $\mathrm{im}\,T$

**定义 11.1（线性映射 / 线性算子，Linear Map / Linear Operator）**
设 $V, W$ 是同一标量域 $\mathbb{F} \in \{\mathbb{R}, \mathbb{C}\}$ 上的向量空间。映射 $T : V \to W$ 称为**线性映射（Linear Map，又称线性变换）**，如果它同时保持加法与数乘——等价地，对一切 $\mathbf{u}, \mathbf{v} \in V$ 与一切 $a, b \in \mathbb{F}$ 满足：
$$T(a\mathbf{u} + b\mathbf{v}) = a\,T(\mathbf{u}) + b\,T(\mathbf{v})$$
- **立得必要条件**：取 $a = b = 0$，任意线性映射必将零向量映为零向量：**$T(\mathbf{0}_V) = \mathbf{0}_W$**！（所以凡是不把原点映到原点的仿射平移 $\mathbf{x} \mapsto \mathbf{x} + \mathbf{b}$（$\mathbf{b} \neq \mathbf{0}$）绝不是线性映射！）
- **线性映射空间**：记所有从 $V$ 到 $W$ 的线性映射全体为 $\mathcal{L}(V, W)$（或 $\mathrm{Hom}_{\mathbb{F}}(V, W)$）。定义逐点加法 $(S + T)(\mathbf{v}) := S(\mathbf{v}) + T(\mathbf{v})$ 与数乘 $(cT)(\mathbf{v}) := c\,T(\mathbf{v})$，易验 $\mathcal{L}(V, W)$ 自身构成一个 $\mathbb{F}$-向量空间！特别地，当 $V = W$ 时，称 $T \in \mathcal{L}(V) := \mathcal{L}(V, V)$ 为 $V$ 上的**线性算子（Linear Operator）**。

---

**定理 11.1（基上取值唯一决定线性映射定理）**
设 $(\mathbf{v}_1, \dots, \mathbf{v}_n)$ 是有限维空间 $V$ 的一组基，而 $\mathbf{w}_1, \dots, \mathbf{w}_n \in W$ 是目标空间 $W$ 中**任意**给定的 $n$ 个向量（可以重复、可以为零、完全不受任何限制！）。则**存在唯一**的线性映射 $T \in \mathcal{L}(V, W)$，使得：
$$T(\mathbf{v}_j) = \mathbf{w}_j \qquad (\forall j = 1, 2, \dots, n)$$

**完整无跳步证明**：
1. **存在性构造**：对任意 $\mathbf{v} \in V$，由第 10 章定理 10.3（2）（坐标唯一性），存在**唯一**标量元组 $(c_1, \dots, c_n) \in \mathbb{F}^n$ 使 $\mathbf{v} = \sum_{j=1}^n c_j \mathbf{v}_j$。据此定义映射 $T : V \to W$ 为：
   $$T(\mathbf{v}) := \sum_{j=1}^{n} c_j \mathbf{w}_j$$
   因坐标 $(c_1, \dots, c_n)$ 唯一，$T$ 良定义！特别地，对基向量 $\mathbf{v}_k = 1\cdot\mathbf{v}_k$，直接算出 $T(\mathbf{v}_k) = \mathbf{w}_k$！
   再验线性性：任取 $\mathbf{u} = \sum c_j\mathbf{v}_j,\; \mathbf{v} = \sum d_j\mathbf{v}_j$ 与 $a, b \in \mathbb{F}$，因 $a\mathbf{u} + b\mathbf{v} = \sum (ac_j + bd_j)\mathbf{v}_j$，故：
   $$T(a\mathbf{u} + b\mathbf{v}) = \sum_{j=1}^{n} (ac_j + bd_j)\mathbf{w}_j = a\sum_{j=1}^{n} c_j\mathbf{w}_j + b\sum_{j=1}^{n} d_j\mathbf{w}_j = aT(\mathbf{u}) + bT(\mathbf{v})$$
2. **唯一性**：若另有一线性映射 $S \in \mathcal{L}(V, W)$ 也满足 $S(\mathbf{v}_j) = \mathbf{w}_j$（$\forall j$），则对任意 $\mathbf{v} = \sum c_j\mathbf{v}_j \in V$，利用 $S$ 的线性性反复展开：
   $$S(\mathbf{v}) = S\!\left(\sum_{j=1}^{n} c_j \mathbf{v}_j\right) = \sum_{j=1}^{n} c_j S(\mathbf{v}_j) = \sum_{j=1}^{n} c_j \mathbf{w}_j = T(\mathbf{v})$$
   故 $S = T$！$\blacksquare$

---

**定义 11.2（核 $\ker T$、像 $\mathrm{im}\,T$ 与线性同构）**
设 $T \in \mathcal{L}(V, W)$。
1. **核 / 零空间（Kernel / Null Space）**：所有被 $T$ 压成零向量的输入集合：
   $$\ker T := \bigl\{\mathbf{v} \in V : T(\mathbf{v}) = \mathbf{0}_W\bigr\} \subseteq V$$
   *(论文常见等价记号：$\mathrm{null}(T)$ 或 $\mathcal{N}(T)$。)*
2. **像 / 值域（Image / Range）**：所有可能输出的集合：
   $$\mathrm{im}\,T := \bigl\{T(\mathbf{v}) : \mathbf{v} \in V\bigr\} \subseteq W$$
   *(论文常见等价记号：$\mathrm{range}(T)$ 或 $\mathcal{R}(T)$。)*
3. **子空间验证（一步判别法）**：
   - $T(\mathbf{0}_V) = \mathbf{0}_W \implies \mathbf{0}_V \in \ker T$；若 $\mathbf{u}, \mathbf{v} \in \ker T$，则 $T(a\mathbf{u} + b\mathbf{v}) = a\mathbf{0} + b\mathbf{0} = \mathbf{0} \implies a\mathbf{u} + b\mathbf{v} \in \ker T$，故 **$\ker T$ 是 $V$ 的子空间**！
   - $\mathbf{0}_W = T(\mathbf{0}_V) \in \mathrm{im}\,T$；若 $\mathbf{y}_1 = T(\mathbf{u}),\; \mathbf{y}_2 = T(\mathbf{v}) \in \mathrm{im}\,T$，则 $a\mathbf{y}_1 + b\mathbf{y}_2 = T(a\mathbf{u} + b\mathbf{v}) \in \mathrm{im}\,T$，故 **$\mathrm{im}\,T$ 是 $W$ 的子空间**！
4. **线性同构（Linear Isomorphism）**：若 $T \in \mathcal{L}(V, W)$ 是**双射**（既单射又满射），则称 $T$ 为**同构（Isomorphism）**，称 $V$ 与 $W$ **同构**，记作 **$V \cong W$**。
   - **逆映射自动线性**：若 $T$ 为同构，则其集合论逆映射 $T^{-1} : W \to V$ 自动是线性映射！（证：对任意 $\mathbf{y}_1, \mathbf{y}_2 \in W$，令 $\mathbf{x}_1 = T^{-1}(\mathbf{y}_1),\; \mathbf{x}_2 = T^{-1}(\mathbf{y}_2)$，则 $T(a\mathbf{x}_1 + b\mathbf{x}_2) = aT(\mathbf{x}_1) + bT(\mathbf{x}_2) = a\mathbf{y}_1 + b\mathbf{y}_2$，两边施用 $T^{-1}$ 即得 $T^{-1}(a\mathbf{y}_1 + b\mathbf{y}_2) = aT^{-1}(\mathbf{y}_1) + bT^{-1}(\mathbf{y}_2)$！）

**定理 11.2（单射的核判别法）**
线性映射 $T \in \mathcal{L}(V, W)$ 是**单射（Injective）**，**当且仅当 $\ker T = \{\mathbf{0}_V\}$**！

**3 行无跳步双向证明**：
- **（$\implies$）**：若 $T$ 单射，且 $\mathbf{v} \in \ker T$，则 $T(\mathbf{v}) = \mathbf{0}_W = T(\mathbf{0}_V)$，由单射定义立得 $\mathbf{v} = \mathbf{0}_V$，故 $\ker T = \{\mathbf{0}_V\}$；
- **（$\Longleftarrow$）**：若 $\ker T = \{\mathbf{0}_V\}$，设 $T(\mathbf{u}) = T(\mathbf{v})$，由线性性得 $T(\mathbf{u} - \mathbf{v}) = T(\mathbf{u}) - T(\mathbf{v}) = \mathbf{0}_W \implies \mathbf{u} - \mathbf{v} \in \ker T = \{\mathbf{0}_V\} \implies \mathbf{u} = \mathbf{v}$，故 $T$ 单射！$\blacksquare$

*(此外，对任意有限维 $\mathbb{F}$-空间 $V$ 及一组基 $\mathcal{B} = (\mathbf{v}_1, \dots, \mathbf{v}_n)$，坐标映射 $\Phi_{\mathcal{B}} : V \to \mathbb{F}^n,\; \mathbf{v} \mapsto [\mathbf{v}]_{\mathcal{B}}$ 显然线性且双射，故 **$V \cong \mathbb{F}^n$**！由此立得：**两个有限维 $\mathbb{F}$-空间同构 $\iff \dim V = \dim W$**！)*

---

### 4.2 秩-零化度定理与第一同构定理

**定理 11.3（秩-零化度定理，Rank-Nullity Theorem）**
设 $V$ 为**有限维**向量空间，$T \in \mathcal{L}(V, W)$（注意：目标空间 $W$ 甚至不必预设有限维！）。则 $\mathrm{im}\,T$ 必有限维，且满足维度守恒律：
$$\dim V = \dim(\ker T) + \dim(\mathrm{im}\,T)$$
其中 $\mathrm{rank}(T) := \dim(\mathrm{im}\,T)$ 称为 $T$ 的**秩（Rank）**，$\mathrm{nullity}(T) := \dim(\ker T)$ 称为 $T$ 的**零化度（Nullity）**。

**完整无跳步证明（基扩充标准示范）**：
1. 因为 $\ker T$ 是有限维空间 $V$ 的子空间，由第 10 章推论 4 知 $\ker T$ 有限维；取 $\ker T$ 的一组基 $(\mathbf{u}_1, \dots, \mathbf{u}_k)$（$k = \dim\ker T$；若 $k = 0$ 则取空列表，下述步骤完全照旧！）。
2. 由第 10 章**基扩充定理**，可补加 $r$ 个向量将其扩充为 $V$ 的一组基：
   $$\bigl(\mathbf{u}_1, \dots, \mathbf{u}_k,\; \mathbf{w}_1, \dots, \mathbf{w}_r\bigr), \qquad \dim V = k + r$$
3. 现在证明列表 $\mathcal{I} := \bigl(T(\mathbf{w}_1), \dots, T(\mathbf{w}_r)\bigr)$ 恰好构成 **$\mathrm{im}\,T$ 的一组基**：
   - **证张成 $\mathrm{im}\,T$**：任取 $\mathbf{y} \in \mathrm{im}\,T$，则存在 $\mathbf{v} \in V$ 使 $\mathbf{y} = T(\mathbf{v})$。将 $\mathbf{v}$ 用 $V$ 的上述基展开：$\mathbf{v} = \sum_{i=1}^k a_i \mathbf{u}_i + \sum_{j=1}^r b_j \mathbf{w}_j$。施用线性映射 $T$，利用 $\mathbf{u}_i \in \ker T \implies T(\mathbf{u}_i) = \mathbf{0}_W$：
     $$\mathbf{y} = T(\mathbf{v}) = \sum_{i=1}^{k} a_i \underbrace{T(\mathbf{u}_i)}_{\mathbf{0}_W} + \sum_{j=1}^{r} b_j T(\mathbf{w}_j) = \sum_{j=1}^{r} b_j T(\mathbf{w}_j) \in \mathrm{span}(\mathcal{I})$$
   - **证线性无关**：设存在标量 $b_1, \dots, b_r \in \mathbb{F}$ 使 $\sum_{j=1}^r b_j T(\mathbf{w}_j) = \mathbf{0}_W$。利用 $T$ 的线性性合并：
     $$T\!\left(\sum_{j=1}^{r} b_j \mathbf{w}_j\right) = \mathbf{0}_W \implies \sum_{j=1}^{r} b_j \mathbf{w}_j \in \ker T$$
     既然落在 $\ker T$ 中，必可用 $\ker T$ 的基 $(\mathbf{u}_1, \dots, \mathbf{u}_k)$ 线性表出：存在 $a_1, \dots, a_k \in \mathbb{F}$ 使 $\sum_{j=1}^r b_j \mathbf{w}_j = \sum_{i=1}^k a_i \mathbf{u}_i$，移项得：
     $$\sum_{i=1}^{k} (-a_i)\mathbf{u}_i + \sum_{j=1}^{r} b_j \mathbf{w}_j = \mathbf{0}_V$$
     因为 $(\mathbf{u}_1, \dots, \mathbf{u}_k, \mathbf{w}_1, \dots, \mathbf{w}_r)$ 是 $V$ 的基（线性无关！），必有全部系数为零，特别地 **$b_1 = \cdots = b_r = 0$**！
4. 因此 $\mathcal{I}$ 是 $\mathrm{im}\,T$ 的基，从而 $\dim(\mathrm{im}\,T) = r$，立得 $\dim V = k + r = \dim(\ker T) + \dim(\mathrm{im}\,T)$！$\blacksquare$

---

**定理 11.4（线性代数第一同构定理——跨章闭环第 10 章商空间 $V / U$！）**
对任意（甚至无穷维！）线性映射 $T \in \mathcal{L}(V, W)$，定义从商空间 $V / \ker T$ 到像空间 $\mathrm{im}\,T$ 的诱导映射 $\widetilde{T} : V / \ker T \to \mathrm{im}\,T$：
$$\widetilde{T}(\mathbf{v} + \ker T) := T(\mathbf{v})$$
则 $\widetilde{T}$ 是良定义的**线性同构**，即：
$$V / \ker T \;\cong\; \mathrm{im}\,T$$

**完整无跳步证明**：
1. **良定义性**：若 $\mathbf{v}_1 + \ker T = \mathbf{v}_2 + \ker T$，则 $\mathbf{v}_1 - \mathbf{v}_2 \in \ker T \implies T(\mathbf{v}_1 - \mathbf{v}_2) = \mathbf{0}_W \implies T(\mathbf{v}_1) = T(\mathbf{v}_2)$，不依赖代表元！
2. **线性性**：$\widetilde{T}\bigl(a(\mathbf{v}_1+\ker T) + b(\mathbf{v}_2+\ker T)\bigr) = \widetilde{T}((a\mathbf{v}_1+b\mathbf{v}_2)+\ker T) = T(a\mathbf{v}_1+b\mathbf{v}_2) = aT(\mathbf{v}_1) + bT(\mathbf{v}_2) = a\widetilde{T}(\mathbf{v}_1+\ker T) + b\widetilde{T}(\mathbf{v}_2+\ker T)$！
3. **满射性**：对任意 $\mathbf{y} = T(\mathbf{v}) \in \mathrm{im}\,T$，直接取陪集 $\mathbf{v} + \ker T$ 即有 $\widetilde{T}(\mathbf{v} + \ker T) = \mathbf{y}$！
4. **单射性**：若 $\widetilde{T}(\mathbf{v} + \ker T) = \mathbf{0}_W$，即 $T(\mathbf{v}) = \mathbf{0}_W$，则 $\mathbf{v} \in \ker T \implies \mathbf{v} + \ker T = \mathbf{0} + \ker T = \mathbf{0}_{V/\ker T}$，由定理 11.2 立知 $\widetilde{T}$ 单射！$\blacksquare$
*(极美复证：当 $V$ 有限维时，把 $V / \ker T \cong \mathrm{im}\,T$ 与第 10 章定理 10.8 $\dim(V/\ker T) = \dim V - \dim\ker T$ 拼接，瞬间给出秩-零化度定理的第二条概念性证明！)*

---

**重要推论（有限维同维单满等价）**
设 $V, W$ 均为**有限维**且 **$\dim V = \dim W$**，则对任意 $T \in \mathcal{L}(V, W)$：
$$T\text{ 单射} \iff T\text{ 满射} \iff T\text{ 可逆（双射同构）}$$
*2 行证明*：$T$ 单射 $\stackrel{\text{定理 11.2}}{\iff} \dim(\ker T) = 0 \stackrel{\text{定理 11.3}}{\iff} \dim(\mathrm{im}\,T) = \dim V = \dim W \stackrel{\text{Ch 10 推论 4}}{\iff} \mathrm{im}\,T = W \iff T$ 满射！$\blacksquare$

> ⚠️ **条件敏感度警报：去掉“有限维”后，单射与满射立刻分道扬镳！**
> 在无穷维数列空间 $V = \mathbb{R}^\mathbb{N}$ 上考察一对算子：
> - **右移算子** $R(x_1, x_2, x_3, \dots) := (0, x_1, x_2, \dots)$：显然 $\ker R = \{\mathbf{0}\}$ 故**单射**，但 $(1, 0, 0, \dots) \notin \mathrm{im}\,R$ 故**非满射**！
> - **左移算子** $L(x_1, x_2, x_3, \dots) := (x_2, x_3, x_4, \dots)$：任意 $(y_1, y_2, \dots) = L(0, y_1, y_2, \dots)$ 故**满射**，但 $L(1, 0, 0, \dots) = \mathbf{0}$ 故**非单射**！
> 同理，在无穷维多项式空间 $\mathcal{P}(\mathbb{R})$ 上，求导算子 $D(p) = p'$ 是满射但非单射，乘 $t$ 算子 $M_t(p) = tp(t)$ 是单射但非满射！这正是读泛函分析论文时绝不可乱用有限维惯性的原因！

---

### 4.3 线性映射的矩阵表示与矩阵乘法的四种等价视角

**定义 11.3（线性映射的矩阵表示 $[T]_{\mathcal{B} \to \mathcal{C}}$）**
设 $\mathcal{B} = (\mathbf{v}_1, \dots, \mathbf{v}_n)$ 是 $V$ 的有序基，$\mathcal{C} = (\mathbf{w}_1, \dots, \mathbf{w}_m)$ 是 $W$ 的有序基，$T \in \mathcal{L}(V, W)$。把每个输入基向量 $\mathbf{v}_j$ 经 $T$ 映射后，在输出基 $\mathcal{C}$ 下的坐标列向量 $[T(\mathbf{v}_j)]_{\mathcal{C}} = (a_{1j}, a_{2j}, \dots, a_{mj})^\top$ 依次排成第 $1, 2, \dots, n$ 列，所得的 $m \times n$ 矩阵称为 **$T$ 在基 $\mathcal{B}, \mathcal{C}$ 下的矩阵表示**：
$$T(\mathbf{v}_j) = \sum_{i=1}^{m} a_{ij}\,\mathbf{w}_i \quad (j = 1, \dots, n) \quad\Longleftrightarrow\quad [T]_{\mathcal{B} \to \mathcal{C}} := \begin{bmatrix} a_{11} & a_{12} & \cdots & a_{1n} \\ a_{21} & a_{22} & \cdots & a_{2n} \\ \vdots & \vdots & \ddots & \vdots \\ a_{m1} & a_{m2} & \cdots & a_{mn} \end{bmatrix} \in \mathbb{F}^{m \times n}$$
*(核心记忆锚点：**矩阵的第 $j$ 列 = 第 $j$ 个输入基向量的像的坐标 $[T(\mathbf{v}_j)]_{\mathcal{C}}$**！当 $V = W$ 且 $\mathcal{B} = \mathcal{C}$ 时简记为 $[T]_{\mathcal{B}}$！)*

---

**定理 11.5（矩阵-向量乘法与映射复合 $\leftrightarrow$ 矩阵乘法！）**
1. **线性映射化为矩阵乘向量**：设 $\mathbf{A} = [T]_{\mathcal{B} \to \mathcal{C}} \in \mathbb{F}^{m \times n}$。对任意 $\mathbf{v} \in V$，记坐标 $[\mathbf{v}]_{\mathcal{B}} = (x_1, \dots, x_n)^\top$，则输出坐标满足：
   $$[T(\mathbf{v})]_{\mathcal{C}} = \mathbf{A}\,[\mathbf{v}]_{\mathcal{B}} = \sum_{j=1}^{n} x_j\,\mathbf{a}_j \qquad \bigl(\mathbf{a}_j \text{ 为 }\mathbf{A}\text{ 的第 }j\text{ 列}\bigr)$$
2. **映射复合决定矩阵乘法**：设 $V \xrightarrow{T} W \xrightarrow{S} U$ 均为线性映射，基分别为 $\mathcal{B}$（长 $n$）、$\mathcal{C}$（长 $k$）、$\mathcal{D}$（长 $m$），记 $\mathbf{A} = [S]_{\mathcal{C} \to \mathcal{D}} \in \mathbb{F}^{m \times k}$ 与 $\mathbf{B} = [T]_{\mathcal{B} \to \mathcal{C}} \in \mathbb{F}^{k \times n}$。则复合线性映射 $S \circ T \in \mathcal{L}(V, U)$ 的矩阵精确等于矩阵乘积 $\mathbf{A}\mathbf{B}$：
   $$[S \circ T]_{\mathcal{B} \to \mathcal{D}} = [S]_{\mathcal{C} \to \mathcal{D}}\,[T]_{\mathcal{B} \to \mathcal{C}}, \qquad \text{其中 } (\mathbf{A}\mathbf{B})_{ij} = \sum_{r=1}^{k} a_{ir}\,b_{rj}$$
3. **空间同构与维数**：映射 $T \mapsto [T]_{\mathcal{B} \to \mathcal{C}}$ 是 $\mathcal{L}(V, W) \xrightarrow{\sim} \mathbb{F}^{m \times n}$ 的线性同构，故 $\dim \mathcal{L}(V, W) = (\dim V)(\dim W) = mn$。

**完整无跳步推导（彻底揭秘矩阵乘法为什么不是逐元素乘！）**：
1. 展开 $\mathbf{v} = \sum_{j=1}^n x_j \mathbf{v}_j$，施用 $T$ 的线性性并代入 $T(\mathbf{v}_j) = \sum_{i=1}^m a_{ij}\mathbf{w}_i$，再利用第 03 章有限双重求和换序：
   $$T(\mathbf{v}) = \sum_{j=1}^{n} x_j T(\mathbf{v}_j) = \sum_{j=1}^{n} x_j \sum_{i=1}^{m} a_{ij}\mathbf{w}_i = \sum_{i=1}^{m} \left(\sum_{j=1}^{n} a_{ij} x_j\right) \mathbf{w}_i$$
   读取 $\mathbf{w}_i$ 的系数，即得 $[T(\mathbf{v})]_{\mathcal{C}}$ 的第 $i$ 个分量恰为 $\sum_{j=1}^n a_{ij} x_j = (\mathbf{A}[\mathbf{v}]_{\mathcal{B}})_i$！
2. 计算复合映射 $(S \circ T)$ 作用在基向量 $\mathbf{v}_j$ 上：
   $$(S \circ T)(\mathbf{v}_j) = S\bigl(T(\mathbf{v}_j)\bigr) = S\!\left(\sum_{r=1}^{k} b_{rj} \mathbf{w}_r\right) = \sum_{r=1}^{k} b_{rj}\,S(\mathbf{w}_r) = \sum_{r=1}^{k} b_{rj} \sum_{i=1}^{m} a_{ir} \mathbf{u}_i = \sum_{i=1}^{m} \left(\sum_{r=1}^{k} a_{ir} b_{rj}\right) \mathbf{u}_i$$
   读取基向量 $\mathbf{u}_i$ 前面的坐标系数：$([S \circ T]_{\mathcal{B}\to\mathcal{D}})_{ij}$ **被迫唯一地等于 $\displaystyle \sum_{r=1}^k a_{ir} b_{rj}$**！！
3. 由定理 11.1，每个矩阵都唯一对应一个线性映射，故 $T \mapsto [T]_{\mathcal{B}\to\mathcal{C}}$ 是双射线性同构！$\blacksquare$

> 💡 **瞬间免费收获矩阵乘法的代数规律**：
> - **结合律 $(\mathbf{AB})\mathbf{C} = \mathbf{A}(\mathbf{BC})$ 无需繁琐指标爆算**：因为函数复合 $(R \circ S) \circ T = R \circ (S \circ T)$ 恒成立，矩阵乘积作为其坐标表示自然严格结合！
> - **一般不可交换 $\mathbf{AB} \neq \mathbf{BA}$**：因为几何动作先后顺序不可互换！例如逆时针旋转 $90^\circ$ 矩阵 $\mathbf{R}_{90} = \begin{bmatrix}0 & -1 \\ 1 & 0\end{bmatrix}$ 与剪切矩阵 $\mathbf{H} = \begin{bmatrix}1 & 1 \\ 0 & 1\end{bmatrix}$：$\mathbf{R}_{90}\mathbf{H} = \begin{bmatrix}0 & -1 \\ 1 & 1\end{bmatrix} \neq \begin{bmatrix}1 & -1 \\ 1 & 0\end{bmatrix} = \mathbf{H}\mathbf{R}_{90}$！

---

#### 矩阵乘法 $\mathbf{C} = \mathbf{A}\mathbf{B}$ 的四种等价视角（读论文必备内功！）

设 $\mathbf{A} \in \mathbb{F}^{m \times k}$ 的列向量记为 $\mathbf{a}_1, \dots, \mathbf{a}_k \in \mathbb{F}^m$、行向量记为 $\tilde{\mathbf{a}}_1^\top, \dots, \tilde{\mathbf{a}}_m^\top \in \mathbb{F}^{1 \times k}$；$\mathbf{B} \in \mathbb{F}^{k \times n}$ 的列向量记为 $\mathbf{b}_1, \dots, \mathbf{b}_n \in \mathbb{F}^k$、行向量记为 $\tilde{\mathbf{b}}_1^\top, \dots, \tilde{\mathbf{b}}_k^\top \in \mathbb{F}^{1 \times n}$。乘积 $\mathbf{C} = \mathbf{A}\mathbf{B} \in \mathbb{F}^{m \times n}$ 拥有**四种完全等价、威力截然不同**的看待方式：

| 视角编号 | 视角名称 | 精确公式表达 | 核心结构洞察（读论文秒懂秘密） |
| :---: | :--- | :--- | :--- |
| **视角 1** | **内积（逐元素）视角** | $c_{ij} = \tilde{\mathbf{a}}_i^\top \mathbf{b}_j = \displaystyle \sum_{r=1}^{k} a_{ir} b_{rj}$ | 算单个元素最直接；$\mathbf{A}^\top\mathbf{A}$ 的第 $(i,j)$ 元是两列的内积（Gram 矩阵！） |
| **视角 2** | **列组合视角** | $\mathbf{c}_j = \mathbf{A}\mathbf{b}_j = \displaystyle \sum_{r=1}^{k} b_{rj}\,\mathbf{a}_r$ | **$\mathbf{AB}$ 的每一列都是 $\mathbf{A}$ 各列的线性组合！** 立得 $\mathrm{im}(\mathbf{AB}) \subseteq \mathrm{im}(\mathbf{A})$！ |
| **视角 3** | **行组合视角** | $\tilde{\mathbf{c}}_i^\top = \tilde{\mathbf{a}}_i^\top \mathbf{B} = \displaystyle \sum_{r=1}^{k} a_{ir}\,\tilde{\mathbf{b}}_r^\top$ | **$\mathbf{AB}$ 的每一行都是 $\mathbf{B}$ 各行的线性组合！** 高斯消元左乘初等矩阵就是行组合！ |
| **视角 4** | **外积求和视角（秩-1 叠加）** | $\mathbf{A}\mathbf{B} = \displaystyle \sum_{r=1}^{k} \mathbf{a}_r\,\tilde{\mathbf{b}}_r^\top$ | 把 $m \times n$ 矩阵拆成 **$k$ 张秩-1 矩阵 $\mathbf{a}_r \tilde{\mathbf{b}}_r^\top$ 之和**！直接对接第 16 章谱分解与第 17 章 SVD！ |

*(核验视角 4：等式右边第 $(i, j)$ 个元素是 $\sum_{r=1}^k (\mathbf{a}_r \tilde{\mathbf{b}}_r^\top)_{ij} = \sum_{r=1}^k a_{ir} b_{rj} = c_{ij}$，与视角 1 分毫不差！)*

---

### 4.4 基变换、过渡矩阵与相似矩阵 $\mathbf{P}^{-1}\mathbf{A}\mathbf{P}$

本节彻底终结线性代数里最容易写反左右顺序的痛点——**基变换与相似矩阵**！

**定义 11.4（过渡矩阵 / 基变换矩阵，Change-of-Basis Matrix）**
设有限维空间 $V$ 有两套有序基：“旧基” $\mathcal{E} = (\mathbf{e}_1, \dots, \mathbf{e}_n)$ 与“新基” $\mathcal{B} = (\mathbf{b}_1, \dots, \mathbf{b}_n)$。把恒等映射 $\mathrm{id}_V(\mathbf{v}) = \mathbf{v}$ 从 $\mathcal{B}$ 到 $\mathcal{E}$ 的矩阵表示定义为**过渡矩阵 $\mathbf{P}$**：
$$\mathbf{P} := [\mathrm{id}_V]_{\mathcal{B} \to \mathcal{E}} = \begin{bmatrix} | & | & & | \\ [\mathbf{b}_1]_{\mathcal{E}} & [\mathbf{b}_2]_{\mathcal{E}} & \cdots & [\mathbf{b}_n]_{\mathcal{E}} \\ | & | & & | \end{bmatrix} \in \mathbb{F}^{n \times n}$$
*(极简铁律：**$\mathbf{P}$ 的各列就是新基向量在旧基下的坐标！** 且因 $\mathrm{id}_V$ 可逆，$\mathbf{P}$ 必可逆，其逆矩阵恰好是从旧基到新基的过渡矩阵：$\mathbf{P}^{-1} = [\mathrm{id}_V]_{\mathcal{E} \to \mathcal{B}}$！)*

**坐标变换公式（反变律！）**：直接对 $\mathrm{id}_V$ 应用定理 11.5（1）：
$$[\mathbf{v}]_{\mathcal{E}} = [\mathrm{id}_V(\mathbf{v})]_{\mathcal{E}} = [\mathrm{id}_V]_{\mathcal{B} \to \mathcal{E}}\,[\mathbf{v}]_{\mathcal{B}} = \mathbf{P}\,[\mathbf{v}]_{\mathcal{B}} \qquad \Longleftrightarrow \qquad [\mathbf{v}]_{\mathcal{B}} = \mathbf{P}^{-1}\,[\mathbf{v}]_{\mathcal{E}}$$
*(防呆自检：新基越拉长（$\mathbf{P}$ 越大），同一个向量的坐标读数反而越缩小（$\mathbf{P}^{-1}$ 越小）！)*

---

**定理 11.6（线性算子的基变换公式与相似矩阵）**
设线性算子 $T \in \mathcal{L}(V)$ 在旧基 $\mathcal{E}$ 下矩阵为 $\mathbf{A} = [T]_{\mathcal{E}}$，在新基 $\mathcal{B}$ 下矩阵为 $\mathbf{B} = [T]_{\mathcal{B}}$，过渡矩阵 $\mathbf{P} = [\mathrm{id}_V]_{\mathcal{B} \to \mathcal{E}}$（列为新基向量），则：
$$\mathbf{B} = \mathbf{P}^{-1}\mathbf{A}\mathbf{P}$$
*(一般地，对于异空间映射 $T \in \mathcal{L}(V, W)$，输入基由 $\mathcal{B}$ 换为 $\mathcal{B}'$（过渡矩阵 $\mathbf{P} = [\mathrm{id}_V]_{\mathcal{B}'\to\mathcal{B}}$），输出基由 $\mathcal{C}$ 换为 $\mathcal{C}'$（过渡矩阵 $\mathbf{Q} = [\mathrm{id}_W]_{\mathcal{C}'\to\mathcal{C}}$），则 $[T]_{\mathcal{B}'\to\mathcal{C}'} = \mathbf{Q}^{-1}[T]_{\mathcal{B}\to\mathcal{C}}\mathbf{P}$！)*

**完整无跳步证明**：
把算子 $T$ 写成恒等映射的复合：$T = \mathrm{id}_V \circ T \circ \mathrm{id}_V$，依次追踪输入输出基底：
$$\mathcal{B} \xrightarrow{\;\mathrm{id}_V\;} \mathcal{E} \xrightarrow{\;T\;} \mathcal{E} \xrightarrow{\;\mathrm{id}_V\;} \mathcal{B}$$
对上述三步复合反复套用**定理 11.5（2）（复合 $\leftrightarrow$ 矩阵乘法）**：
$$[T]_{\mathcal{B}} = [\mathrm{id}_V \circ T \circ \mathrm{id}_V]_{\mathcal{B} \to \mathcal{B}} = [\mathrm{id}_V]_{\mathcal{E} \to \mathcal{B}}\,[T]_{\mathcal{E} \to \mathcal{E}}\,[\mathrm{id}_V]_{\mathcal{B} \to \mathcal{E}} = \mathbf{P}^{-1}\mathbf{A}\mathbf{P} \qquad \blacksquare$$

**定义 11.5（矩阵相似与相似不变量）**
两个方阵 $\mathbf{A}, \mathbf{B} \in \mathbb{F}^{n \times n}$ 称为**相似（Similar）**，记作 $\mathbf{A} \sim \mathbf{B}$，如果存在可逆矩阵 $\mathbf{P} \in \mathbb{F}^{n \times n}$ 使 $\mathbf{B} = \mathbf{P}^{-1}\mathbf{A}\mathbf{P}$。（易验相似是等价关系！其深层几何本质是：**$\mathbf{A}$ 与 $\mathbf{B}$ 代表完全同一个线性算子 $T$ 在不同基底下的两套坐标外衣！**）

既然是同一个算子，一切真正属于算子 $T$ 内在几何属性的量——统称为**相似不变量（Similarity Invariants）**——必然在 $\mathbf{A} \mapsto \mathbf{P}^{-1}\mathbf{A}\mathbf{P}$ 下毫发无伤！我们先严证其中最基础的两位：
1. **矩阵的迹（Trace）**：定义方阵主对角线元素之和 $\mathrm{tr}(\mathbf{A}) := \sum_{i=1}^n a_{ii}$。
   - **迹的循环不变性（Cyclic Property）**：对任意 $\mathbf{X} \in \mathbb{F}^{m \times n},\; \mathbf{Y} \in \mathbb{F}^{n \times m}$，交换双重求和顺序立得：
     $$\mathrm{tr}(\mathbf{X}\mathbf{Y}) = \sum_{i=1}^{m} (\mathbf{X}\mathbf{Y})_{ii} = \sum_{i=1}^{m} \sum_{j=1}^{n} x_{ij} y_{ji} = \sum_{j=1}^{n} \sum_{i=1}^{m} y_{ji} x_{ij} = \sum_{j=1}^{n} (\mathbf{Y}\mathbf{X})_{jj} = \mathrm{tr}(\mathbf{Y}\mathbf{X})$$
   - **立证迹是相似不变量**：把 $\mathbf{X} = \mathbf{P}^{-1}\mathbf{A},\; \mathbf{Y} = \mathbf{P}$ 代入循环律：
     $$\mathrm{tr}(\mathbf{P}^{-1}\mathbf{A}\mathbf{P}) = \mathrm{tr}\bigl((\mathbf{P}^{-1}\mathbf{A})\mathbf{P}\bigr) = \mathrm{tr}\bigl(\mathbf{P}\mathbf{P}^{-1}\mathbf{A}\bigr) = \mathrm{tr}(\mathbf{I}\mathbf{A}) = \mathrm{tr}(\mathbf{A})$$
   *(由此，我们可以摆脱基底束缚，合法地定义抽象算子 $T$ 的迹 $\mathrm{tr}(T) := \mathrm{tr}([T]_{\mathcal{B}})$！)*
2. **矩阵的秩**：因为 $\mathbf{A}$ 与 $\mathbf{P}^{-1}\mathbf{A}\mathbf{P}$ 表示同一个算子 $T$，故 $\mathrm{rank}(\mathbf{P}^{-1}\mathbf{A}\mathbf{P}) = \dim(\mathrm{im}\,T) = \mathrm{rank}(\mathbf{A})$！
*(预告：第 13 章的行列式 $\det(\mathbf{A})$ 与第 15 章的特征多项式/特征值，同样全都是相似不变量！)*

---

### 4.5 线性泛函、对偶空间 $V^*$、对偶映射 $T^*$ 与二次对偶

**定义 11.6（线性泛函与对偶空间，Linear Functional & Dual Space）**
设 $V$ 是 $\mathbb{F}$-向量空间。
1. 从 $V$ 映到标量域 $\mathbb{F}$ 的线性映射 $\varphi : V \to \mathbb{F}$ 称为 $V$ 上的**线性泛函（Linear Functional，又称余向量 Covector）**——你可以把它想象成一把把输入向量映射为标量读数的线性标尺！
   *(经典实例：$\mathbb{F}^n$ 上左乘行向量 $\mathbf{x} \mapsto \mathbf{c}^\top\mathbf{x}$；矩阵空间上的迹 $\mathbf{A} \mapsto \mathrm{tr}(\mathbf{A})$；连续函数空间上的定积分 $f \mapsto \int_a^b f(t)\,dt$；以及第 09 章的点评估泛函 $\delta_{x_0}(f) = f(x_0)$！)*
2. 所有线性泛函构成的向量空间称为 $V$ 的**对偶空间（Dual Space）**，记作：
   $$V^* := \mathcal{L}(V, \mathbb{F})$$
   论文中常使用**对偶配对记号（Dual Pairing）** $\langle \varphi, \mathbf{v} \rangle := \varphi(\mathbf{v})$（注意它与内积不同——此时 $V$ 上**完全不需要定义任何内积或夹角**！）。

---

**定理 11.7（对偶基定理，Dual Basis Theorem）**
设 $\mathcal{B} = (\mathbf{v}_1, \dots, \mathbf{v}_n)$ 是有限维空间 $V$ 的一组有序基。对每个 $i \in \{1, \dots, n\}$，由定理 11.1 **唯一存在**线性泛函 $\varphi_i \in V^*$ 满足 Kronecker $\delta$ 条件：
$$\varphi_i(\mathbf{v}_j) = \delta_{ij} := \begin{cases} 1, & i = j \\ 0, & i \neq j \end{cases} \qquad (\forall j = 1, \dots, n)$$
则 $\mathcal{B}^* := (\varphi_1, \dots, \varphi_n)$ 是对偶空间 $V^*$ 的一组基（称为 $\mathcal{B}$ 的**对偶基，Dual Basis**），从而 **$\dim V^* = \dim V = n$**；并且对任意向量 $\mathbf{v} \in V$ 与任意泛函 $\varphi \in V^*$，都有精准的对偶展开式：
$$\mathbf{v} = \sum_{i=1}^{n} \varphi_i(\mathbf{v})\,\mathbf{v}_i, \qquad \varphi = \sum_{i=1}^{n} \varphi(\mathbf{v}_i)\,\varphi_i$$

**完整无跳步证明**：
1. **证第一展开式**：设 $\mathbf{v} = \sum_{j=1}^n c_j \mathbf{v}_j$，将 $\varphi_i$ 作用在两端得 $\varphi_i(\mathbf{v}) = \sum_{j=1}^n c_j \varphi_i(\mathbf{v}_j) = \sum_{j=1}^n c_j \delta_{ij} = c_i$！即 $\varphi_i$ 正是“提取第 $i$ 个坐标的读数探针”！
2. **证张成 $V^*$（即第二展开式）**：任取 $\varphi \in V^*$，构造组合 $\psi := \sum_{i=1}^n \varphi(\mathbf{v}_i)\,\varphi_i \in V^*$。检验 $\psi$ 与 $\varphi$ 在每一个基向量 $\mathbf{v}_k$ 上的取值：
   $$\psi(\mathbf{v}_k) = \sum_{i=1}^{n} \varphi(\mathbf{v}_i)\,\varphi_i(\mathbf{v}_k) = \sum_{i=1}^{n} \varphi(\mathbf{v}_i)\,\delta_{ik} = \varphi(\mathbf{v}_k)$$
   由定理 11.1（基上取值相等即映射全等！），立得 $\varphi = \psi = \sum_{i=1}^n \varphi(\mathbf{v}_i)\,\varphi_i$！
3. **证线性无关**：设 $\sum_{i=1}^n c_i \varphi_i = 0$（零泛函）。将等式两端作用在基向量 $\mathbf{v}_k$ 上，得 $0 = \sum_{i=1}^n c_i \varphi_i(\mathbf{v}_k) = c_k$！对所有 $k = 1, \dots, n$ 成立，故 $\mathcal{B}^*$ 线性无关！$\blacksquare$

> 💡 **显式计算对偶基的“一秒法则”**：
> 在 $\mathbb{F}^n$ 中，若把有序基 $\mathcal{B} = (\mathbf{b}_1, \dots, \mathbf{b}_n)$ 拼成列矩阵 $\mathbf{P} = [\mathbf{b}_1, \dots, \mathbf{b}_n]$，那么对偶基泛函 $\varphi_i(\mathbf{x}) = \mathbf{r}_i^\top \mathbf{x}$ 所对应的行向量矩阵 $\mathbf{R} = \begin{bmatrix}\mathbf{r}_1^\top \\ \vdots \\ \mathbf{r}_n^\top\end{bmatrix}$ 必须满足 $\mathbf{R}\mathbf{P} = \mathbf{I}_n$（第 $(i, j)$ 元恰为 $\varphi_i(\mathbf{b}_j) = \delta_{ij}$！）——因此 **对偶基的行向量恰好就是 $\mathbf{P}^{-1}$ 的第 $1, 2, \dots, n$ 行**！
> *(⚠️ 警惕常见误区：$\varphi_1$ 绝不只依赖于 $\mathbf{b}_1$，而是依赖**整组基**！如果把 $\mathbf{b}_2$ 换一个方向，$\mathbf{P}^{-1}$ 的第 1 行也会跟着改变——正如后文图 2 右图所示，因为蓝等高线 $\varphi_1 = 0$ 必须死死平行于 $\mathbf{b}_2$！)*

---

**定义 11.7 与定理 11.8（对偶映射 $T^*$：矩阵转置 $\mathbf{A}^\top$ 的真正代数灵魂！）**
设 $T \in \mathcal{L}(V, W)$。定义其**对偶映射（Dual Map / Transpose Map）** $T^* : W^* \to V^*$（**注意箭头反转：从 $W^*$ 拉回到 $V^*$！**）为：
$$(T^*\psi)(\mathbf{v}) := \psi\bigl(T(\mathbf{v})\bigr) \qquad (\forall \psi \in W^*,\; \forall \mathbf{v} \in V)$$
（即 $T^*\psi := \psi \circ T$，先用 $T$ 把 $\mathbf{v}$ 送去 $W$，再用 $W$ 上的标尺 $\psi$ 测量它！易验 $T^* \in \mathcal{L}(W^*, V^*)$！）

**定理 11.8（对偶映射的矩阵就是原矩阵的转置！）**
设 $V, W$ 有限维，基分别为 $\mathcal{B} = (\mathbf{v}_1, \dots, \mathbf{v}_n)$ 与 $\mathcal{C} = (\mathbf{w}_1, \dots, \mathbf{w}_m)$，对应对偶基为 $\mathcal{B}^* = (\varphi_1, \dots, \varphi_n)$ 与 $\mathcal{C}^* = (\psi_1, \dots, \psi_m)$。若 $[T]_{\mathcal{B} \to \mathcal{C}} = \mathbf{A} \in \mathbb{F}^{m \times n}$，则：
$$[T^*]_{\mathcal{C}^* \to \mathcal{B}^*} = \mathbf{A}^\top \in \mathbb{F}^{n \times m}$$

**完整 4 行无跳步证明**：
记 $\mathbf{M} = (m_{rk}) := [T^*]_{\mathcal{C}^* \to \mathcal{B}^*} \in \mathbb{F}^{n \times m}$。按矩阵表示定义 11.3，第 $k$ 列记录 $T^*(\psi_k)$ 在基 $\mathcal{B}^*$ 下的展开：
$$T^*(\psi_k) = \sum_{j=1}^{n} m_{jk}\,\varphi_j$$
将上面这个泛函等式的左右两边同时作用在原基向量 $\mathbf{v}_r$（$1 \le r \le n$）上：
- **左边**：$\bigl(T^*(\psi_k)\bigr)(\mathbf{v}_r) = \psi_k\bigl(T(\mathbf{v}_r)\bigr) = \psi_k\!\left(\sum_{i=1}^{m} a_{ir}\mathbf{w}_i\right) = \sum_{i=1}^{m} a_{ir}\,\psi_k(\mathbf{w}_i) = \sum_{i=1}^{m} a_{ir}\,\delta_{ki} = a_{kr}$；
- **右边**：$\left(\sum_{j=1}^{n} m_{jk}\,\varphi_j\right)(\mathbf{v}_r) = \sum_{j=1}^{n} m_{jk}\,\varphi_j(\mathbf{v}_r) = \sum_{j=1}^{n} m_{jk}\,\delta_{jr} = m_{rk}$！
因此对一切 $1 \le r \le n,\; 1 \le k \le m$ 恒有 **$m_{rk} = a_{kr} = (\mathbf{A}^\top)_{rk}$**，即 $\mathbf{M} = \mathbf{A}^\top$！$\blacksquare$

---

#### 零化子 $U^0$ 与二次对偶典范同构 $V \cong V^{**}$

1. **零化子（Annihilator）**：对子空间 $U \subseteq V$，定义其在对偶空间中“把整个 $U$ 全部测成 $0$”的泛函子空间：
   $$U^0 := \bigl\{\varphi \in V^* : \forall \mathbf{u} \in U,\; \varphi(\mathbf{u}) = 0\bigr\} \le V^*$$
   **维数公式**：取 $U$ 的基 $(\mathbf{u}_1, \dots, \mathbf{u}_k)$ 扩充为 $V$ 的基 $(\mathbf{u}_1, \dots, \mathbf{u}_k, \mathbf{w}_1, \dots, \mathbf{w}_{n-k})$，考察其对偶基 $(\varphi_1, \dots, \varphi_k, \eta_1, \dots, \eta_{n-k})$。任一 $\varphi = \sum a_i\varphi_i + \sum b_j\eta_j \in U^0 \iff \forall i,\; 0 = \varphi(\mathbf{u}_i) = a_i$！故 $(\eta_1, \dots, \eta_{n-k})$ 正是 $U^0$ 的一组基，立证：
   $$\dim U + \dim U^0 = \dim V$$
   *(预告：练习 2 将仅用 4 行借助 $\ker(T^*) = (\mathrm{im}\,T)^0$ 与上式，提前给出“矩阵行秩等于列秩 $\mathrm{rank}(\mathbf{A}^\top) = \mathrm{rank}(\mathbf{A})$”的最优雅纯抽象证明！)*
2. **二次对偶（Double Dual）的典范同构 $V \cong V^{**}$**：
   虽然有限维空间满足 $\dim V = \dim V^* \implies V \cong V^*$，但把 $\mathbf{v}_i$ 对应到 $\varphi_i$ 的同构**严重依赖你人为挑选的基底 $\mathcal{B}$**（换基就变！）。令人拍案叫绝的是，再取一次对偶得到 $V^{**} := (V^*)^*$ 后，存在一个**完全不依赖任何基底选择的天然（典范，Canonical）同构** $\mathrm{ev} : V \to V^{**}$：
   $$\bigl(\mathrm{ev}(\mathbf{v})\bigr)(\varphi) := \varphi(\mathbf{v}) \qquad (\forall \mathbf{v} \in V,\; \forall \varphi \in V^*)$$
   *(直觉：以前是“固定标尺 $\varphi$，喂进不同向量 $\mathbf{v}$”；现在反客为主——“固定向量 $\mathbf{v}$，喂进不同标尺 $\varphi$ 读出 $\varphi(\mathbf{v})$”！)*
   **3 行无跳步证明 $\mathrm{ev}$ 是同构**：显然 $\mathrm{ev}$ 线性。证单射：若 $\mathbf{v} \neq \mathbf{0}$，由基扩充定理将 $(\mathbf{v})$ 扩充为 $V$ 的一组基 $(\mathbf{v}, \mathbf{v}_2, \dots, \mathbf{v}_n)$，则其对偶基的第一个泛函满足 $\varphi_1(\mathbf{v}) = 1 \neq 0 \implies (\mathrm{ev}(\mathbf{v}))(\varphi_1) \neq 0 \implies \mathrm{ev}(\mathbf{v}) \neq 0$！故 $\ker(\mathrm{ev}) = \{\mathbf{0}\}$ 单射！又因 $\dim V^{**} = \dim V^* = \dim V < \infty$，由同维单满等价推论立得 **$\mathrm{ev} : V \xrightarrow{\sim} V^{**}$ 是典范同构**！$\blacksquare$

---

## 5. 经典手算例题精讲

### 例题 11.1（抽象求导算子的矩阵表示、核/像与秩-零化度检验）
考察多项式求导算子 $D : \mathcal{P}_3(\mathbb{R}) \to \mathcal{P}_2(\mathbb{R})$，$D(p) := p'$。选定标准基 $\mathcal{B} = (1, t, t^2, t^3)$ 与 $\mathcal{C} = (1, t, t^2)$。
1. 求出矩阵表示 $\mathbf{D} = [D]_{\mathcal{B} \to \mathcal{C}}$，并用矩阵乘坐标计算 $D(5 - 4t + 3t^2 + 2t^3)$；
2. 求出 $\ker D$ 与 $\mathrm{im}\,D$ 的基，并核验秩-零化度定理。

**无跳步解答**：
1. 逐一计算 $D$ 作用在 $\mathcal{B}$ 每个基向量上，并写成在 $\mathcal{C} = (1, t, t^2)$ 下的坐标列：
   $$\begin{aligned}
   D(1) = 0 &= 0\cdot 1 + 0\cdot t + 0\cdot t^2 \implies [D(1)]_{\mathcal{C}} = (0, 0, 0)^\top \\
   D(t) = 1 &= 1\cdot 1 + 0\cdot t + 0\cdot t^2 \implies [D(t)]_{\mathcal{C}} = (1, 0, 0)^\top \\
   D(t^2) = 2t &= 0\cdot 1 + 2\cdot t + 0\cdot t^2 \implies [D(t^2)]_{\mathcal{C}} = (0, 2, 0)^\top \\
   D(t^3) = 3t^2 &= 0\cdot 1 + 0\cdot t + 3\cdot t^2 \implies [D(t^3)]_{\mathcal{C}} = (0, 0, 3)^\top
   \end{aligned}$$
   将四列拼成 $3 \times 4$ 矩阵：
   $$\mathbf{D} = [D]_{\mathcal{B} \to \mathcal{C}} = \begin{bmatrix} 0 & 1 & 0 & 0 \\ 0 & 0 & 2 & 0 \\ 0 & 0 & 0 & 3 \end{bmatrix}$$
   对 $p(t) = 5 - 4t + 3t^2 + 2t^3$，坐标 $[p]_{\mathcal{B}} = (5, -4, 3, 2)^\top$。矩阵相乘得：
   $$\mathbf{D}[p]_{\mathcal{B}} = \begin{bmatrix} 0 & 1 & 0 & 0 \\ 0 & 0 & 2 & 0 \\ 0 & 0 & 0 & 3 \end{bmatrix}\begin{bmatrix} 5 \\ -4 \\ 3 \\ 2 \end{bmatrix} = \begin{bmatrix} -4 \\ 6 \\ 6 \end{bmatrix} \longleftrightarrow -4 + 6t + 6t^2 = p'(t)$$
   与微积分直接求导分毫不差！
2. 解 $\mathbf{D}\mathbf{x} = \mathbf{0}$ 得 $x_2 = 0,\; 2x_3 = 0,\; 3x_4 = 0$，$x_1$ 任意，故 $\ker D = \mathrm{span}\{1\}$（全体常数多项式！$\dim\ker D = 1$）；$\mathbf{D}$ 的后三列张成整个 $\mathbb{R}^3$，故 $\mathrm{im}\,D = \mathcal{P}_2(\mathbb{R})$（满射！$\dim\mathrm{im}\,D = 3$）。核验：$\dim\ker D + \dim\mathrm{im}\,D = 1 + 3 = 4 = \dim\mathcal{P}_3(\mathbb{R})$！$\blacksquare$

---

### 例题 11.2（基变换化稠密阵为对角阵，并秒算矩阵 $k$ 次幂 $\mathbf{A}^k$！）
已知线性算子 $T \in \mathcal{L}(\mathbb{R}^2)$ 在标准基 $\mathcal{E}$ 下矩阵为 $\mathbf{A} = \begin{bmatrix}3/2 & 1 \\ 1/2 & 1\end{bmatrix}$。取新基 $\mathcal{B} = (\mathbf{b}_1, \mathbf{b}_2)$，其中 $\mathbf{b}_1 = (2, 1)^\top,\; \mathbf{b}_2 = (-1, 1)^\top$。
1. 写出过渡矩阵 $\mathbf{P}$ 及其逆 $\mathbf{P}^{-1}$，并计算 $T$ 在新基 $\mathcal{B}$ 下的矩阵 $\mathbf{B} = \mathbf{P}^{-1}\mathbf{A}\mathbf{P}$；
2. 利用相似关系推出任意正整数次幂 $\mathbf{A}^k$ 的精确闭式表达式！

**无跳步解答**：
1. 过渡矩阵列为新基向量：$\mathbf{P} = \begin{bmatrix}2 & -1 \\ 1 & 1\end{bmatrix}$。由 $2\times 2$ 求逆（$ad - bc = 2\cdot 1 - (-1)\cdot 1 = 3$）：
   $$\mathbf{P}^{-1} = \frac{1}{3}\begin{bmatrix}1 & 1 \\ -1 & 2\end{bmatrix}$$
   直接计算 $\mathbf{B} = \mathbf{P}^{-1}\mathbf{A}\mathbf{P}$：先算 $\mathbf{A}\mathbf{P} = \begin{bmatrix}3/2 & 1 \\ 1/2 & 1\end{bmatrix}\begin{bmatrix}2 & -1 \\ 1 & 1\end{bmatrix} = \begin{bmatrix}4 & -1/2 \\ 2 & 1/2\end{bmatrix}$，再左乘 $\mathbf{P}^{-1}$：
   $$\mathbf{B} = \frac{1}{3}\begin{bmatrix}1 & 1 \\ -1 & 2\end{bmatrix}\begin{bmatrix}4 & -1/2 \\ 2 & 1/2\end{bmatrix} = \frac{1}{3}\begin{bmatrix}6 & 0 \\ 0 & 3/2\end{bmatrix} = \begin{bmatrix}2 & 0 \\ 0 & 1/2\end{bmatrix}$$
   *(直接核验几何意义：$\mathbf{A}\mathbf{b}_1 = 2\mathbf{b}_1$，$\mathbf{A}\mathbf{b}_2 = \frac{1}{2}\mathbf{b}_2$！这就是第 15 章**特征向量与对角化**的先行预告！)*
2. 由 $\mathbf{A} = \mathbf{P}\mathbf{B}\mathbf{P}^{-1}$，连续自乘 $k$ 次，中间所有的 $\mathbf{P}^{-1}\mathbf{P} = \mathbf{I}$ 像拉链一样全部抵消！
   $$\mathbf{A}^k = (\mathbf{P}\mathbf{B}\mathbf{P}^{-1})(\mathbf{P}\mathbf{B}\mathbf{P}^{-1})\cdots(\mathbf{P}\mathbf{B}\mathbf{P}^{-1}) = \mathbf{P}\mathbf{B}^k\mathbf{P}^{-1}$$
   而对角阵的 $k$ 次幂只需对角元各自取 $k$ 次幂：$\mathbf{B}^k = \mathrm{diag}(2^k,\; 2^{-k})$！代回展开：
   $$\mathbf{A}^k = \frac{1}{3}\begin{bmatrix}2 & -1 \\ 1 & 1\end{bmatrix}\begin{bmatrix}2^k & 0 \\ 0 & 2^{-k}\end{bmatrix}\begin{bmatrix}1 & 1 \\ -1 & 2\end{bmatrix} = \frac{1}{3}\begin{bmatrix}2^{k+1} & -2^{-k} \\ 2^k & 2^{-k}\end{bmatrix}\begin{bmatrix}1 & 1 \\ -1 & 2\end{bmatrix} = \frac{1}{3}\begin{bmatrix}2^{k+1} + 2^{-k} & 2^{k+1} - 2^{1-k} \\ 2^k - 2^{-k} & 2^k + 2^{1-k}\end{bmatrix}$$
   *(验 $k = 1$：$\frac{1}{3}\begin{bmatrix}4.5 & 3 \\ 1.5 & 3\end{bmatrix} = \begin{bmatrix}1.5 & 1 \\ 0.5 & 1\end{bmatrix} = \mathbf{A}$，分毫不差！)* $\blacksquare$

---

### 例题 11.3（对偶基的惊艳真身：Lagrange 插值基多项式！）
在二次多项式空间 $V = \mathcal{P}_2(\mathbb{R})$ 中，取三个互异节点 $x_0 = 0,\; x_1 = 1,\; x_2 = 2$，定义三个**点评估线性泛函** $\varphi_0, \varphi_1, \varphi_2 \in V^*$：
$$\varphi_0(p) := p(0), \qquad \varphi_1(p) := p(1), \qquad \varphi_2(p) := p(2)$$
1. 证明 $(\varphi_0, \varphi_1, \varphi_2)$ 是对偶空间 $V^*$ 的一组基；
2. 求出其在 $V$ 中对应的原基 $\mathcal{B} = (L_0, L_1, L_2)$（即满足 $\varphi_i(L_j) = L_j(x_i) = \delta_{ij}$！），并写出任意 $p \in \mathcal{P}_2(\mathbb{R})$ 在该基下的展开式。

**无跳步解答**：
1. 因为 $\dim V^* = \dim \mathcal{P}_2(\mathbb{R}) = 3$，只需证 $(\varphi_0, \varphi_1, \varphi_2)$ 线性无关（或直接构造出满足 $\varphi_i(L_j) = \delta_{ij}$ 的多项式 $L_0, L_1, L_2$，瞬间同时证完两问！）。
2. 我们直接构造满足 $L_j(x_i) = \delta_{ij}$ 的二次多项式 $L_0, L_1, L_2$：
   - 要求 $L_0(1) = L_0(2) = 0$，故必含因式 $(t - 1)(t - 2)$，即 $L_0(t) = c_0(t - 1)(t - 2)$；代入 $L_0(0) = 1$ 得 $c_0(-1)(-2) = 1 \implies c_0 = \frac{1}{2}$，故 **$L_0(t) = \dfrac{(t - 1)(t - 2)}{2}$**；
   - 要求 $L_1(0) = L_1(2) = 0$ 且 $L_1(1) = 1$，设 $L_1(t) = c_1 t(t - 2)$，代入 $t = 1$ 得 $-c_1 = 1 \implies c_1 = -1$，故 **$L_1(t) = -t(t - 2)$**；
   - 要求 $L_2(0) = L_2(1) = 0$ 且 $L_2(2) = 1$，设 $L_2(t) = c_2 t(t - 1)$，代入 $t = 2$ 得 $2c_2 = 1 \implies c_2 = \frac{1}{2}$，故 **$L_2(t) = \dfrac{t(t - 1)}{2}$**！
3. **一步双证**：若 $a_0 \varphi_0 + a_1 \varphi_1 + a_2 \varphi_2 = 0$，分别作用在 $L_0, L_1, L_2$ 上即刻读出 $a_0 = a_1 = a_2 = 0$，故 $(\varphi_0, \varphi_1, \varphi_2)$ 线性无关必为 $V^*$ 的基！同理 $(L_0, L_1, L_2)$ 必为 $V$ 的基，由定理 11.7 对偶展开式立得大名鼎鼎的 **Lagrange 插值公式**：
   $$p(t) = \varphi_0(p)\,L_0(t) + \varphi_1(p)\,L_1(t) + \varphi_2(p)\,L_2(t) = p(0)\,L_0(t) + p(1)\,L_1(t) + p(2)\,L_2(t) \qquad \blacksquare$$

---

## 6. Python 可视化与数值/符号验证

本节配套脚本 [`scripts/ch11_linear_maps_matrices_dual.py`](../scripts/ch11_linear_maps_matrices_dual.py) 已在 `mathexpert` 环境中实跑通过，同步完成抽象求导算子秩-零化度、四视角矩阵乘法等价性、相似矩阵与对偶映射转置定理的 SymPy 符号检验，并生成两张高清教学配图：

![2D 网格在旋转、缩放、剪切与正交投影矩阵下的变换画廊](../assets/ch11_linear_transforms_gallery.png)

*图 1：四类基础 2D 线性变换对比画廊。每个子图均保留灰色原网格与虚线单位正方形，直观展示矩阵的两列如何精准钉住 $T(\mathbf{e}_1)$（深蓝）与 $T(\mathbf{e}_2)$（深橙）的落点；右下角的正交投影 $\mathbf{P}_L$ 更是将秩-零化度定理 $\dim\ker T + \dim\mathrm{im}\,T = 1 + 1 = 2$ 刻画得淋漓尽致！*

![同一算子的基变换相似对角化与对偶基等高线标尺几何](../assets/ch11_similarity_and_dual_space.png)

*图 2（左）：稠密矩阵 $\mathbf{A} = [[1.5, 1], [0.5, 1]]$ 在斜交基 $\mathcal{B} = (\mathbf{b}_1, \mathbf{b}_2)$ 下化为极简对角阵 $\mathbf{B} = \mathbf{P}^{-1}\mathbf{A}\mathbf{P} = \mathrm{diag}(2, 0.5)$，复杂空间耦合瞬间解耦。（右）：同一组非正交基的对偶基 $\mathcal{B}^* = (\varphi_1, \varphi_2)$（恰好是 $\mathbf{P}^{-1}$ 的两行！）的等高线标尺几何——蓝线族平行于 $\mathbf{b}_2$、橙线族平行于 $\mathbf{b}_1$，测试向量 $\mathbf{v} = (1, 2)^\top$ 落在 $\varphi_1=1$ 与 $\varphi_2=1$ 交点，直接读出新基坐标 $(1, 1)^\top$！*

### 完整可运行 Python 验证与绘图脚本

```python
"""
第 11 章配套脚本：线性映射的 2D 网格几何变形（旋转/缩放/剪切/投影与秩-零化度直觉）、
矩阵乘法的四种等价视角、基变换与相似矩阵 B = P^{-1} A P，以及对偶空间 V* 与对偶基等高线标尺几何。

生成图像：
1. assets/ch11_linear_transforms_gallery.png
   - 2×2 四联网格变换画廊：逆时针旋转、非均匀缩放、水平剪切、正交投影（直击 ker T 与 im T 秩-零化度！）
2. assets/ch11_similarity_and_dual_space.png
   - 左图：同一线性算子 T 在标准基下为稠密矩阵 A，换到基底 B=(b1, b2) 下化为对角阵 B = P^{-1} A P
   - 右图：对偶空间 V* 与对偶基 φ1, φ2（P^{-1} 的各行）的等高线标尺几何——数穿过的等高线即得坐标！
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
ROT_DEG = 40.0                       # 图 1：逆时针旋转角度（度）
SHEAR_K = 0.85                       # 图 1：水平剪切系数
BASIS_B1 = np.array([2.0, 1.0])      # 图 2：新基第一向量 b1（T 在此方向伸缩 λ1）
BASIS_B2 = np.array([-1.0, 1.0])     # 图 2：新基第二向量 b2（T 在此方向伸缩 λ2）
LAMBDA_1, LAMBDA_2 = 2.0, 0.5        # 图 2：T 在新基 B 下的对角伸缩因子
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 11 章秩-零化度、四视角矩阵乘法、基变换相似性与对偶映射转置的精确符号验证。"""
    print("=" * 80)
    print("第 11 章核心数学命题：SymPy 精确符号与 NumPy 数值验证")
    print("=" * 80)

    # 1. 多项式求导算子 D: P_3(R) -> P_2(R) 的矩阵表示与秩-零化度定理验证
    D_mat = sp.Matrix([[0, 1, 0, 0], [0, 0, 2, 0], [0, 0, 0, 3]])
    ker_D, im_D = D_mat.nullspace(), D_mat.columnspace()
    print("[1] 抽象求导算子 D: P_3(R) -> P_2(R) 的矩阵表示与秩-零化度定理验证:")
    print(f"    矩阵 [D]_{{B->C}} 形状 = {D_mat.shape} | dim(ker D) = {len(ker_D)} | dim(im D) = {len(im_D)}")
    print(f"    校验 dim(ker D) + dim(im D) = {len(ker_D) + len(im_D)} == dim(P_3) = 4")
    print(f"    ker(D) 的基坐标（对应常数多项式）= {[v.T.tolist()[0] for v in ker_D]}")

    # 2. 矩阵乘法四种等价视角验证 & 旋转 vs 剪切不可交换验证
    rng = np.random.default_rng(11)
    A_num = rng.integers(-4, 5, size=(3, 4)).astype(float)
    B_num = rng.integers(-4, 5, size=(4, 2)).astype(float)
    C_direct = A_num @ B_num
    C_inner = np.array([[np.dot(A_num[i, :], B_num[:, j]) for j in range(B_num.shape[1])] for i in range(A_num.shape[0])])
    C_cols = np.column_stack([sum(B_num[r, j] * A_num[:, r] for r in range(A_num.shape[1])) for j in range(B_num.shape[1])])
    C_rows = np.vstack([sum(A_num[i, r] * B_num[r, :] for r in range(A_num.shape[1])) for i in range(A_num.shape[0])])
    C_outer = sum(np.outer(A_num[:, r], B_num[r, :]) for r in range(A_num.shape[1]))
    print("\n[2] 矩阵乘法四种等价视角偏差校验与不可交换性验证:")
    print(f"    最大偏差：内积={np.max(np.abs(C_direct - C_inner)):.1e} | 列组合={np.max(np.abs(C_direct - C_cols)):.1e} | "
          f"行组合={np.max(np.abs(C_direct - C_rows)):.1e} | 外积求和={np.max(np.abs(C_direct - C_outer)):.1e}")

    R90, Sh = sp.Matrix([[0, -1], [1, 0]]), sp.Matrix([[1, 1], [0, 1]])
    print(f"    旋转90°与剪切不可交换：R90*Sh = {(R90 * Sh).tolist()} != Sh*R90 = {(Sh * R90).tolist()}")

    # 3. 基变换与相似矩阵 B = P^{-1} A P 与迹/秩相似不变量验证（对应图 2 左图）
    P = sp.Matrix([[2, -1], [1, 1]])
    B_diag = sp.Matrix([[2, 0], [0, sp.Rational(1, 2)]])
    A_std = sp.simplify(P * B_diag * P.inv())
    B_check = sp.simplify(P.inv() * A_std * P)
    print("\n[3] 基变换与相似矩阵 B = P^{-1} A P 精确符号检验（图 2 左图）:")
    print(f"    过渡矩阵 P = {P.tolist()} | P^{{-1}} = {P.inv().tolist()}")
    print(f"    标准基稠密矩阵 A = P B P^{{-1}} = {A_std.tolist()}")
    print(f"    换回新基 B = P^{{-1}} A P = {B_check.tolist()} | 严格相等 = {B_check == B_diag}")
    print(f"    相似不变量校验：tr(A) = {A_std.trace()} == tr(B) = {B_diag.trace()} | rank(A) = {A_std.rank()} == rank(B) = {B_diag.rank()}")

    # 4. 对偶基 Kronecker δ 筛选性与对偶映射 T* 矩阵 == A^T 验证
    P_inv = P.inv()
    v_test = sp.Matrix([1, 2])
    D_dual_mat = sp.Matrix(4, 3, lambda r, k: D_mat[k, r])
    P_proj = sp.Rational(1, 5) * sp.Matrix([[4, 2], [2, 1]])
    print("\n[4] 对偶基、对偶映射转置定理与零化子维数验证:")
    print(f"    对偶基配对矩阵 [φ_i(b_j)] = P^{{-1}} P = {(P_inv * P).tolist()} (精确等于 I_2!)")
    print(f"    测试向量 v=(1,2)^T 经对偶基读数 [φ_1(v), φ_2(v)]^T = {(P_inv * v_test).T.tolist()[0]}")
    print(f"    对偶映射矩阵 [D*] == [D]^T ? -> {D_dual_mat == D_mat.T}（形状从 {D_mat.shape} 翻转为 {D_dual_mat.shape}！）")
    print(f"    投影矩阵 P_L：dim(im P_L) = {P_proj.rank()} | dim(ker P_L^T) = dim((im P_L)^0) = {len(P_proj.T.nullspace())} | 和 = 2")
    print("=" * 80)


def _draw_2d_transform_panel(ax: plt.Axes, M: np.ndarray, title: str, mat_tex: str,
                             note: str, is_projection: bool = False) -> None:
    """在指定子图上绘制标准网格与经 2×2 矩阵 M 变换后的网格、单位正方形及基向量像。"""
    g_vals, t_line = np.arange(-2, 3), np.linspace(-2.2, 2.2, 80)
    for k in g_vals:
        ax.plot(t_line, np.full_like(t_line, k), color="#e2e2e2", linewidth=0.75, zorder=1)
        ax.plot(np.full_like(t_line, k), t_line, color="#e2e2e2", linewidth=0.75, zorder=1)

    sq_orig = np.array([[0, 1, 1, 0, 0], [0, 0, 1, 1, 0]], dtype=float)
    ax.plot(sq_orig[0], sq_orig[1], color=PALETTE["gray"], linestyle=":", linewidth=1.3, zorder=2)

    for k in g_vals:
        pts_h = M @ np.vstack([t_line, np.full_like(t_line, k)])
        pts_v = M @ np.vstack([np.full_like(t_line, k), t_line])
        ax.plot(pts_h[0], pts_h[1], color=(PALETTE["blue"] if k == 0 else "#7aaed6"),
                alpha=(0.85 if is_projection else 0.65), linewidth=(1.6 if k == 0 else 0.9), zorder=3)
        ax.plot(pts_v[0], pts_v[1], color=(PALETTE["orange"] if k == 0 else "#f2b073"),
                alpha=(0.85 if is_projection else 0.65), linewidth=(1.6 if k == 0 else 0.9), zorder=3)

    sq_img = M @ sq_orig
    if not is_projection:
        ax.fill(sq_img[0], sq_img[1], color=PALETTE["teal"], alpha=0.22, edgecolor=PALETTE["teal"], linewidth=1.5, zorder=4)
    else:
        s_proj = np.linspace(-2.4, 2.4, 80)
        ax.plot(s_proj, 0.5 * s_proj, color=PALETTE["green"], linewidth=3.0, zorder=5, label=r"像空间 $\mathrm{im}\,T$（$\dim=1$）")
        ax.plot(-0.5 * s_proj, s_proj, color=PALETTE["red"], linestyle="--", linewidth=2.3, zorder=5,
                label=r"核空间 $\ker T$（全压成 $\mathbf{0}$，$\dim=1$）")
        ax.legend(loc="lower right", fontsize=7.5, framealpha=0.95)

    me1, me2 = M[:, 0], M[:, 1]
    ax.annotate("", xy=tuple(me1), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=2.8, mutation_scale=15), zorder=8)
    ax.annotate("", xy=tuple(me2), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.8, mutation_scale=15), zorder=8)
    ax.scatter([0.0], [0.0], color=PALETTE["dark"], s=45, zorder=9)
    off1 = (0.08, -0.26) if me1[1] >= 0 else (0.08, -0.24)
    off2 = (-0.42, 0.14) if not is_projection else (-0.18, 0.24)
    ax.text(me1[0] + off1[0], me1[1] + off1[1], r"$T(\mathbf{e}_1)$", fontsize=8.8, color=PALETTE["blue"], fontweight="bold", zorder=10)
    ax.text(me2[0] + off2[0], me2[1] + off2[1], r"$T(\mathbf{e}_2)$", fontsize=8.8, color=PALETTE["orange"], fontweight="bold", zorder=10)
    ax.text(-2.08, 2.04, mat_tex + "\n" + note, ha="left", va="top", fontsize=7.9, color=PALETTE["dark"],
            linespacing=1.35, zorder=11, bbox=dict(boxstyle="round,pad=0.30", facecolor="white", edgecolor="#bbbbbb", alpha=0.95))
    ax.set_xlim(-2.25, 2.25); ax.set_ylim(-2.25, 2.25); ax.set_aspect("equal", adjustable="box")
    ax.set_title(title, fontsize=10.6, fontweight="bold"); ax.set_xlabel("$x_1$", fontsize=9.5); ax.set_ylabel("$x_2$", fontsize=9.5)
    ax.grid(False)


def plot_linear_transforms_gallery() -> None:
    """绘制图 1：2D 网格在旋转、缩放、剪切、正交投影四类典型矩阵下的几何变形画廊。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(12.6, 11.4))
    theta = math.radians(ROT_DEG)
    _draw_2d_transform_panel(
        axes[0, 0], np.array([[math.cos(theta), -math.sin(theta)], [math.sin(theta), math.cos(theta)]]),
        rf"（一）逆时针旋转 {ROT_DEG:.0f}°：刚体旋转，单满双射",
        r"$\mathbf{R}$ 两列：$(\cos 40^\circ, \sin 40^\circ)^\top,\; (-\sin 40^\circ, \cos 40^\circ)^\top$",
        r"保长度与夹角，$\ker=\{\mathbf{0}\},\;\mathrm{im}=\mathbb{R}^2$"
    )
    _draw_2d_transform_panel(
        axes[0, 1], np.array([[1.65, 0.0], [0.0, 0.65]]),
        "（二）非均匀对角缩放：坐标轴方向解耦拉伸",
        r"$\mathbf{S} = \mathrm{diag}(1.65,\; 0.65)$：两列 $(1.65, 0)^\top,\; (0, 0.65)^\top$",
        r"$x_1$ 拉长 $1.65$ 倍，$x_2$ 压扁至 $0.65$ 倍"
    )
    _draw_2d_transform_panel(
        axes[1, 0], np.array([[1.0, SHEAR_K], [0.0, 1.0]]),
        "（三）水平剪切：保底高与面积的倾斜滑移",
        rf"$\mathbf{{H}}$ 两列：$(1, 0)^\top,\; ({SHEAR_K:.2f}, 1)^\top$",
        r"$T(\mathbf{e}_1)=\mathbf{e}_1$ 不动，正方形滑成平行四边形"
    )
    _draw_2d_transform_panel(
        axes[1, 1], np.array([[0.8, 0.4], [0.4, 0.2]]),
        r"（四）正交投影：$\dim\ker T + \dim\mathrm{im}\,T = 1 + 1 = 2$",
        r"$\mathbf{P}_L$ 两列：$(0.8, 0.4)^\top,\; (0.4, 0.2)^\top$（两列共线！）",
        r"整张 2D 网格被拍扁到 1 维绿线 $\mathrm{im}\,T$ 上！", is_projection=True
    )
    fig.suptitle("第 11 章核心直觉（一）：矩阵即线性变换——两列坐标精确记录基向量落点", fontsize=13.6, fontweight="bold", y=0.995)
    fig.tight_layout()
    save_fig(fig, "ch11_linear_transforms_gallery.png")
    plt.close(fig)


def plot_similarity_and_dual_space() -> None:
    """绘制图 2：同算子换基对角化（B = P^{-1} A P）+ 对偶基等高线标尺几何。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.6, 6.2))
    P = np.column_stack([BASIS_B1, BASIS_B2])
    A_std = P @ np.diag([LAMBDA_1, LAMBDA_2]) @ np.linalg.inv(P)

    t_g = np.linspace(-2.5, 3.0, 2)
    for k in range(-2, 4):
        p1, p2 = k * BASIS_B2 + t_g[0] * BASIS_B1, k * BASIS_B2 + t_g[1] * BASIS_B1
        q1, q2 = k * BASIS_B1 + t_g[0] * BASIS_B2, k * BASIS_B1 + t_g[1] * BASIS_B2
        ax1.plot([p1[0], p2[0]], [p1[1], p2[1]], color=PALETTE["blue"], alpha=0.14, linewidth=0.9, zorder=1)
        ax1.plot([q1[0], q2[0]], [q1[1], q2[1]], color=PALETTE["orange"], alpha=0.16, linewidth=0.9, zorder=1)
    ax1.axhline(0.0, color=PALETTE["dark"], linewidth=0.9, alpha=0.55, zorder=2)
    ax1.axvline(0.0, color=PALETTE["dark"], linewidth=0.9, alpha=0.55, zorder=2)

    Tb1, Tb2 = A_std @ BASIS_B1, A_std @ BASIS_B2
    v_in = BASIS_B1 + BASIS_B2
    v_out = A_std @ v_in
    ax1.annotate("", xy=tuple(Tb1), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["teal"], lw=3.0, ls="--", mutation_scale=16), zorder=5)
    ax1.annotate("", xy=tuple(BASIS_B1), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=2.8, mutation_scale=15), zorder=7)
    ax1.annotate("", xy=tuple(BASIS_B2), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.6, mutation_scale=15), zorder=6)
    ax1.annotate("", xy=tuple(Tb2), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["purple"], lw=3.0, ls="--", mutation_scale=15), zorder=8)
    ax1.annotate("", xy=tuple(v_in), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["dark"], lw=2.4, mutation_scale=14), zorder=8)
    ax1.annotate("", xy=tuple(v_out), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=2.8, mutation_scale=16), zorder=9)
    ax1.annotate("", xy=tuple(v_out), xytext=tuple(v_in), arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=2.0, connectionstyle="arc3,rad=-0.22"), zorder=7)
    ax1.text(2.18, 2.74, r"算子 $T$", fontsize=9.0, color=PALETTE["green"], fontweight="bold")
    ax1.text(BASIS_B1[0] + 0.06, BASIS_B1[1] - 0.34, r"$\mathbf{b}_1$", fontsize=9.4, color=PALETTE["blue"], fontweight="bold")
    ax1.text(Tb1[0] - 0.42, Tb1[1] - 0.50, r"$T(\mathbf{b}_1) = 2\mathbf{b}_1$", fontsize=8.8, color=PALETTE["teal"], fontweight="bold")
    ax1.text(BASIS_B2[0] - 0.42, BASIS_B2[1] + 0.08, r"$\mathbf{b}_2$", fontsize=9.4, color=PALETTE["orange"], fontweight="bold")
    ax1.text(Tb2[0] - 1.05, Tb2[1] - 0.30, r"$T(\mathbf{b}_2) = 0.5\mathbf{b}_2$", fontsize=8.4, color=PALETTE["purple"], fontweight="bold")
    ax1.text(v_in[0] - 0.25, v_in[1] + 0.16, r"$\mathbf{v} = (1, 2)^\top$", fontsize=8.6, color=PALETTE["dark"], fontweight="bold")
    ax1.text(v_out[0] - 0.65, v_out[1] + 0.24, r"$T(\mathbf{v}) = (3.5, 2.5)^\top$", fontsize=8.6, color=PALETTE["red"], fontweight="bold")
    ax1.text(
        -1.72, 3.68,
        r"同一线性算子 $T$ 的两套坐标外衣：" + "\n" +
        r"• 标准基 $\mathcal{E}$：稠密阵 $\mathbf{A} = [[1.5,\; 1],\; [0.5,\; 1]]$" + "\n" +
        r"• 斜交基 $\mathcal{B}$：对角阵 $\mathbf{B} = \mathbf{P}^{-1}\mathbf{A}\mathbf{P} = \mathrm{diag}(2,\; 0.5)$" + "\n" +
        r"换上合身基底，复杂耦合瞬间解耦！",
        ha="left", va="top", fontsize=8.0, color=PALETTE["dark"], linespacing=1.38, zorder=11,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#f2f7fd", edgecolor=PALETTE["blue"], alpha=0.96)
    )
    ax1.set_xlim(-1.85, 4.45); ax1.set_ylim(-0.65, 3.85); ax1.set_aspect("equal", adjustable="box")
    ax1.set_xlabel("$x_1$"); ax1.set_ylabel("$x_2$"); ax1.grid(False)
    ax1.set_title(r"基变换与相似矩阵 $\mathbf{B} = \mathbf{P}^{-1}\mathbf{A}\mathbf{P}$：同一变换换基化简", fontsize=10.5, fontweight="bold")

    xs_d = np.linspace(-2.0, 4.2, 100)
    for c_val in [-1, 0, 1, 2]:
        lbl1 = (r"$\varphi_1 = 0, 1, 2$（平行 $\mathbf{b}_2$，$\varphi_1(\mathbf{b}_1)=1,\;\varphi_1(\mathbf{b}_2)=0$）" if c_val == 1 else None)
        lbl2 = (r"$\varphi_2 = 0, 1, 2$（平行 $\mathbf{b}_1$，$\varphi_2(\mathbf{b}_1)=0,\;\varphi_2(\mathbf{b}_2)=1$）" if c_val == 1 else None)
        ax2.plot(xs_d, 3.0 * c_val - xs_d, color=PALETTE["blue"], alpha=0.72, linewidth=(2.2 if c_val == 0 else 1.4),
                 linestyle=("-" if c_val == 0 else "--"), zorder=2, label=lbl1)
        ax2.plot(xs_d, 0.5 * (xs_d + 3.0 * c_val), color=PALETTE["orange"], alpha=0.78, linewidth=(2.2 if c_val == 0 else 1.4),
                 linestyle=("-" if c_val == 0 else ":"), zorder=2, label=lbl2)

    for c_val, (tx, ty) in [(0, (1.15, -1.05)), (1, (2.65, 0.55)), (2, (3.45, 2.75))]:
        ax2.text(tx, ty, rf"$\varphi_1={c_val}$", fontsize=8.0, color=PALETTE["blue"], fontweight="bold", rotation=-45,
                 ha="center", va="center", bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.82))
    for c_val, (tx, ty) in [(0, (3.30, 1.65)), (1, (2.75, 2.95)), (2, (-1.15, 2.48))]:
        ax2.text(tx, ty, rf"$\varphi_2={c_val}$", fontsize=8.0, color=PALETTE["orange"], fontweight="bold", rotation=26.5,
                 ha="center", va="center", bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.82))

    ax2.annotate("", xy=tuple(BASIS_B1), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=2.8, mutation_scale=15), zorder=7)
    ax2.annotate("", xy=tuple(BASIS_B2), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.8, mutation_scale=15), zorder=7)
    ax2.annotate("", xy=tuple(v_in), xytext=(0.0, 0.0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=3.0, mutation_scale=16), zorder=9)
    ax2.scatter([0.0, v_in[0]], [0.0, v_in[1]], color=[PALETTE["dark"], PALETTE["red"]], s=[55, 72], zorder=10)
    ax2.text(BASIS_B1[0] - 0.10, BASIS_B1[1] - 0.38, r"$\mathbf{b}_1$", fontsize=9.5, color=PALETTE["blue"], fontweight="bold")
    ax2.text(BASIS_B2[0] - 0.38, BASIS_B2[1] - 0.12, r"$\mathbf{b}_2$", fontsize=9.5, color=PALETTE["orange"], fontweight="bold")
    ax2.annotate(
        r"测试向量 $\mathbf{v} = (1, 2)^\top$：" + "\n" +
        r"• 落在蓝线 $\varphi_1 = 1$ 上" + "\n" +
        r"• 落在橙线 $\varphi_2 = 1$ 上" + "\n" +
        r"$\Rightarrow\; [\mathbf{v}]_{\mathcal{B}} = (\varphi_1(\mathbf{v}), \varphi_2(\mathbf{v}))^\top = (1, 1)^\top$！",
        xy=tuple(v_in), xytext=(-1.75, -1.28),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.6, connectionstyle="arc3,rad=-0.26"),
        fontsize=7.9, color=PALETTE["dark"], linespacing=1.35, zorder=11,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.97)
    )
    ax2.set_xlim(-1.88, 4.15); ax2.set_ylim(-1.45, 3.65); ax2.set_aspect("equal", adjustable="box")
    ax2.set_xlabel("$x_1$"); ax2.set_ylabel("$x_2$"); ax2.grid(False)
    ax2.set_title(r"对偶基 $\mathcal{B}^* = (\varphi_1, \varphi_2)$ 的等高线标尺几何（$\mathbf{P}^{-1}$ 的两行！）", fontsize=10.5, fontweight="bold")
    ax2.legend(loc="upper left", fontsize=7.3, framealpha=0.95)

    fig.suptitle(r"第 11 章核心直觉（二）：相似基变换 $\mathbf{P}^{-1}\mathbf{A}\mathbf{P}$ 与对偶空间等高线标尺", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch11_similarity_and_dual_space.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_linear_transforms_gallery()
    plot_similarity_and_dual_space()
```

---

## 7. 本章小结与分级刻意练习

### 核心脉络与 4 条记忆锚点
1. **线性映射与维度守恒**：基上取值唯一决定线性映射；单射 $\iff \ker T = \{\mathbf{0}\}$；**秩-零化度定理** $\dim V = \dim\ker T + \dim\mathrm{im}\,T$ 与**第一同构定理** $V/\ker T \cong \mathrm{im}\,T$ 互为表里；有限维同维空间下单射 $\iff$ 满射 $\iff$ 可逆（但无穷维移位算子立刻打破此等价！）。
2. **矩阵与乘法的本源**：矩阵的第 $j$ 列即第 $j$ 个基向量的像坐标 $[T(\mathbf{v}_j)]_{\mathcal{C}}$；矩阵乘法是映射复合 $S \circ T$ 的必然推论，兼具**内积 / 列组合 / 行组合 / 秩-1 外积求和**四种等价视角。
3. **基变换与相似性**：以新基向量为列拼成过渡矩阵 $\mathbf{P}$，向量坐标服从反变律 $[\mathbf{v}]_{\mathcal{B}} = \mathbf{P}^{-1}[\mathbf{v}]_{\mathcal{E}}$，算子矩阵按“翻译-行动-反翻译”变为相似矩阵 $\mathbf{B} = \mathbf{P}^{-1}\mathbf{A}\mathbf{P}$；迹（靠 $\mathrm{tr}(\mathbf{XY}) = \mathrm{tr}(\mathbf{YX})$）与秩皆为相似不变量。
4. **对偶空间与转置之魂**：对偶空间 $V^* = \mathcal{L}(V, \mathbb{F})$ 中的对偶基 $\mathcal{B}^*$ 几何上是平行等高线标尺（矩阵即为 $\mathbf{P}^{-1}$ 的各行！）；对偶映射 $T^* : W^* \to V^*$ 的矩阵精准等于 **$\mathbf{A}^\top$**；零化子满足 $\dim U + \dim U^0 = \dim V$，二次对偶存在不依赖选基的典范同构 $V \cong V^{**}$。

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题
1. **五大高频陷阱体检**（判断正误，假命题必须给出具体反例或严谨反证！）：
   - （a）对任意固定非零向量 $\mathbf{b} \in \mathbb{R}^n$，平移映射 $T(\mathbf{x}) := \mathbf{x} + \mathbf{b}$ 是 $\mathbb{R}^n \to \mathbb{R}^n$ 的线性映射；
   - （b）对任意可相乘矩阵 $\mathbf{A} \in \mathbb{F}^{m \times k}$ 与 $\mathbf{B} \in \mathbb{F}^{k \times n}$，必有 $\mathrm{rank}(\mathbf{AB}) \le \min\bigl(\mathrm{rank}(\mathbf{A}),\; \mathrm{rank}(\mathbf{B})\bigr)$；
   - （c）若两个 $n \times n$ 实方阵 $\mathbf{A}, \mathbf{B}$ 满足 $\mathrm{tr}(\mathbf{A}) = \mathrm{tr}(\mathbf{B})$ 且 $\mathrm{rank}(\mathbf{A}) = \mathrm{rank}(\mathbf{B})$，则 $\mathbf{A}$ 与 $\mathbf{B}$ 必定相似；
   - （d）存在有限维复方阵 $\mathbf{A}, \mathbf{B} \in \mathbb{C}^{n \times n}$ 使得它们的交换子满足 $\mathbf{AB} - \mathbf{BA} = \mathbf{I}_n$；
   - （e）在无穷维多项式空间 $\mathcal{P}(\mathbb{R})$ 上，定义求导算子 $D(p) = p'$ 与乘 $t$ 算子 $M_t(p) = t\,p(t)$，则满足 $D \circ M_t - M_t \circ D = \mathrm{id}$！（*震撼对比（d）与（e）！*）
2. **用对偶空间 4 行纯抽象证明“矩阵行秩 = 列秩”**：
   对任意有限维线性映射 $T \in \mathcal{L}(V, W)$，证明：
   $$\ker(T^*) = (\mathrm{im}\,T)^0$$
   并立刻由此结合秩-零化度定理与零化子维数公式，推出 $\mathrm{rank}(T^*) = \mathrm{rank}(T)$，即对任意矩阵 $\mathbf{A} \in \mathbb{F}^{m \times n}$ 恒有 **$\mathrm{rank}(\mathbf{A}^\top) = \mathrm{rank}(\mathbf{A})$**！

#### 🟡 计算与手推证明题
3. **投影（幂等）算子的空间直和分解**：
   设线性算子 $P \in \mathcal{L}(V)$ 满足幂等条件 $P^2 = P$（即 $P(P(\mathbf{v})) = P(\mathbf{v})$）。不假设 $V$ 有限维，直接证明：
   $$V = \ker P \oplus \mathrm{im}\,P$$
   *(提示：对任意 $\mathbf{v} \in V$，构造恒等拆解 $\mathbf{v} = (\mathbf{v} - P(\mathbf{v})) + P(\mathbf{v})$！)*
4. **巧用相似基变换秒求 2D 镜像反射矩阵**：
   设 $T \in \mathcal{L}(\mathbb{R}^2)$ 是关于过原点直线 $L : y = 2x$ 的镜像反射变换（即 $L$ 上向量保持不变，与 $L$ 垂直的向量完全反向）。
   - 选取贴合 $L$ 的天然基底 $\mathcal{B} = \bigl((1, 2)^\top,\; (-2, 1)^\top\bigr)$，直接写出 $T$ 在 $\mathcal{B}$ 下的极简对角矩阵 $\mathbf{B}$；
   - 利用 $\mathbf{A} = \mathbf{P}\mathbf{B}\mathbf{P}^{-1}$ 算出 $T$ 在标准基 $\mathcal{E}$ 下的矩阵 $\mathbf{A}$，并验证 $\mathbf{A}^2 = \mathbf{I}_2$ 与 $\mathrm{tr}(\mathbf{A}) = 0$！
5. **秩-1 外积矩阵的迹与任意次幂公式**：
   设列向量 $\mathbf{u}, \mathbf{v} \in \mathbb{R}^n$ 均非零，构造秩-1 外积矩阵 $\mathbf{A} := \mathbf{u}\mathbf{v}^\top \in \mathbb{R}^{n \times n}$。
   - 证明 $\mathrm{rank}(\mathbf{A}) = 1$ 且 $\mathrm{tr}(\mathbf{A}) = \mathbf{v}^\top \mathbf{u}$；
   - 利用矩阵乘法结合律，1 行证明对所有正整数 $k \ge 1$ 恒有 $\mathbf{A}^k = (\mathbf{v}^\top \mathbf{u})^{k - 1}\mathbf{A}$！

#### 🔵 Python 探索与验证题
6. 打开 [`scripts/ch11_linear_maps_matrices_dual.py`](../scripts/ch11_linear_maps_matrices_dual.py)：
   - 写 5 行代码用 SymPy 校验例题 11.2 中 $\mathbf{A}^{10}$ 的直接矩阵连乘与闭式公式 $\mathbf{P}\mathbf{B}^{10}\mathbf{P}^{-1}$ 是否逐元素完全一致；
   - 保持 `BASIS_B1 = [2.0, 1.0]` 完全不动，将 `BASIS_B2` 改为 `[0.0, 1.0]`，计算新的 $\mathbf{P}^{-1}$ 的两行系数（即新对偶基 $\varphi_1, \varphi_2$），验证为何蓝线簇 $\varphi_1(x, y) = c$ 被迫从斜线转为竖直线（因为 $\varphi_1$ 必须死守 $\varphi_1(\mathbf{b}_2) = 0$！）。

---

<details>
<summary><strong>点击查看全部练习的分步参考解答（请先独立思考后再展开）</strong></summary>

#### 练习 1 解答
- **（a）假！** $T(\mathbf{0}) = \mathbf{b} \neq \mathbf{0}$，连原点都不保，违反线性映射基本必要条件！
- **（b）真！** 由列组合视角 2，$\mathrm{im}(\mathbf{AB}) \subseteq \mathrm{im}(\mathbf{A}) \implies \mathrm{rank}(\mathbf{AB}) \le \mathrm{rank}(\mathbf{A})$；另一方面，结合练习 2 证完的 $\mathrm{rank}(\mathbf{M}^\top) = \mathrm{rank}(\mathbf{M})$，对 $(\mathbf{AB})^\top = \mathbf{B}^\top \mathbf{A}^\top$ 再用一次列组合即得 $\mathrm{rank}(\mathbf{AB}) = \mathrm{rank}(\mathbf{B}^\top \mathbf{A}^\top) \le \mathrm{rank}(\mathbf{B}^\top) = \mathrm{rank}(\mathbf{B})$！故必不超过二者较小值！
- **（c）假！** 反例：$\mathbf{A} = \begin{bmatrix}1 & 0 \\ 0 & 1\end{bmatrix} = \mathbf{I}_2$ 与 $\mathbf{B} = \begin{bmatrix}1 & 1 \\ 0 & 1\end{bmatrix}$。两者迹都等于 $2$，秩都等于 $2$，但对任意可逆矩阵 $\mathbf{P}$ 恒有 $\mathbf{P}^{-1}\mathbf{I}_2\mathbf{P} = \mathbf{I}_2 \neq \mathbf{B}$，绝不相似！
- **（d）假！（极经典迹反证！）** 若 $\mathbf{AB} - \mathbf{BA} = \mathbf{I}_n$，两边同取迹，利用迹的线性性与循环不变性 $\mathrm{tr}(\mathbf{AB}) = \mathrm{tr}(\mathbf{BA})$：
  $$0 = \mathrm{tr}(\mathbf{AB}) - \mathrm{tr}(\mathbf{BA}) = \mathrm{tr}(\mathbf{AB} - \mathbf{BA}) = \mathrm{tr}(\mathbf{I}_n) = n \ge 1$$
  推出 $0 = n \ge 1$，彻底矛盾！
- **（e）真！** 对任意多项式 $p \in \mathcal{P}(\mathbb{R})$，由乘积求导法则：
  $$\bigl((D \circ M_t - M_t \circ D)(p)\bigr)(t) = \frac{d}{dt}\bigl(t\,p(t)\bigr) - t\,p'(t) = \bigl(p(t) + t\,p'(t)\bigr) - t\,p'(t) = p(t)$$
  故 $D \circ M_t - M_t \circ D = \mathrm{id}$！*(对比（d）与（e）表明：海森堡正则对易关系 $AB - BA = I$ 在任何有限维空间里都不可能成立，只能在无穷维函数空间里实现！)*

#### 练习 2 解答
1. **证 $\ker(T^*) = (\mathrm{im}\,T)^0$**：对任意 $\psi \in W^*$，按定义做一步步等价重写：
   $$\begin{aligned}
   \psi \in \ker(T^*) &\iff T^*\psi = 0_{V^*} \\
   &\iff \forall \mathbf{v} \in V,\quad (T^*\psi)(\mathbf{v}) = 0 \\
   &\iff \forall \mathbf{v} \in V,\quad \psi\bigl(T(\mathbf{v})\bigr) = 0 \\
   &\iff \forall \mathbf{w} \in \mathrm{im}\,T,\quad \psi(\mathbf{w}) = 0 \iff \psi \in (\mathrm{im}\,T)^0
   \end{aligned}$$
2. **证 $\mathrm{rank}(T^*) = \mathrm{rank}(T)$**：对 $T^* : W^* \to V^*$ 应用秩-零化度定理（定理 11.3），再代入上式与零化子维数公式（4.5 节 $\dim U + \dim U^0 = \dim W$）：
   $$\mathrm{rank}(T^*) = \dim W^* - \dim\ker(T^*) = \dim W - \dim\bigl((\mathrm{im}\,T)^0\bigr) = \dim(\mathrm{im}\,T) = \mathrm{rank}(T)$$
   对任意矩阵 $\mathbf{A} \in \mathbb{F}^{m \times n}$，令 $T(\mathbf{x}) = \mathbf{Ax}$，由定理 11.8 知 $[T^*] = \mathbf{A}^\top$，故立得 **$\mathrm{rank}(\mathbf{A}^\top) = \mathrm{rank}(\mathbf{A})$**！$\blacksquare$

#### 练习 3 解答
1. **证和满整个空间 $V = \ker P + \mathrm{im}\,P$**：对任意 $\mathbf{v} \in V$，写恒等式 $\mathbf{v} = \bigl(\mathbf{v} - P(\mathbf{v})\bigr) + P(\mathbf{v})$。
   显然 $P(\mathbf{v}) \in \mathrm{im}\,P$；而 $P(\mathbf{v} - P(\mathbf{v})) = P(\mathbf{v}) - P^2(\mathbf{v}) = P(\mathbf{v}) - P(\mathbf{v}) = \mathbf{0}$，故 $\mathbf{v} - P(\mathbf{v}) \in \ker P$！
2. **证交集为零 $\ker P \cap \mathrm{im}\,P = \{\mathbf{0}\}$**：若 $\mathbf{x} \in \ker P \cap \mathrm{im}\,P$，则一方面 $P(\mathbf{x}) = \mathbf{0}$；另一方面存在 $\mathbf{w} \in V$ 使 $\mathbf{x} = P(\mathbf{w})$，于是 $\mathbf{x} = P(\mathbf{w}) = P^2(\mathbf{w}) = P(P(\mathbf{w})) = P(\mathbf{x}) = \mathbf{0}$！
由第 10 章定理 10.5（2），立证 $V = \ker P \oplus \mathrm{im}\,P$！$\blacksquare$

#### 练习 4 解答
1. 直线 $L$ 的方向向量 $\mathbf{b}_1 = (1, 2)^\top$ 满足 $T(\mathbf{b}_1) = \mathbf{b}_1$；垂直方向 $\mathbf{b}_2 = (-2, 1)^\top$ 满足 $T(\mathbf{b}_2) = -\mathbf{b}_2$。因此在新基 $\mathcal{B}$ 下矩阵极其简单：
   $$\mathbf{B} = [T]_{\mathcal{B}} = \begin{bmatrix}1 & 0 \\ 0 & -1\end{bmatrix}$$
2. 过渡矩阵 $\mathbf{P} = \begin{bmatrix}1 & -2 \\ 2 & 1\end{bmatrix}$，其逆为 $\mathbf{P}^{-1} = \dfrac{1}{5}\begin{bmatrix}1 & 2 \\ -2 & 1\end{bmatrix}$。于是标准基矩阵：
   $$\mathbf{A} = \mathbf{P}\mathbf{B}\mathbf{P}^{-1} = \frac{1}{5}\begin{bmatrix}1 & -2 \\ 2 & 1\end{bmatrix}\begin{bmatrix}1 & 0 \\ 0 & -1\end{bmatrix}\begin{bmatrix}1 & 2 \\ -2 & 1\end{bmatrix} = \frac{1}{5}\begin{bmatrix}1 & 2 \\ 2 & -1\end{bmatrix}\begin{bmatrix}1 & 2 \\ -2 & 1\end{bmatrix} = \frac{1}{5}\begin{bmatrix}-3 & 4 \\ 4 & 3\end{bmatrix}$$
   检验：$\mathbf{A}^2 = \frac{1}{25}\begin{bmatrix}9+16 & -12+12 \\ -12+12 & 16+9\end{bmatrix} = \mathbf{I}_2$（反射两次回到原位！），且 $\mathrm{tr}(\mathbf{A}) = \frac{-3+3}{5} = 0 = \mathrm{tr}(\mathbf{B})$！$\blacksquare$

#### 练习 5 解答
1. 对任意 $\mathbf{x} \in \mathbb{R}^n$，$\mathbf{A}\mathbf{x} = \mathbf{u}(\mathbf{v}^\top \mathbf{x}) = (\mathbf{v}^\top\mathbf{x})\mathbf{u} \in \mathrm{span}\{\mathbf{u}\}$；因 $\mathbf{v} \neq \mathbf{0}$，可取 $\mathbf{x} = \mathbf{v}$ 使 $\mathbf{v}^\top\mathbf{v} > 0$，故 $\mathrm{im}\,\mathbf{A} = \mathrm{span}\{\mathbf{u}\} \implies \mathrm{rank}(\mathbf{A}) = 1$！
   由迹的循环不变性（把 $\mathbf{u} \in \mathbb{R}^{n \times 1}$ 与 $\mathbf{v}^\top \in \mathbb{R}^{1 \times n}$ 交换！）：$\mathrm{tr}(\mathbf{u}\mathbf{v}^\top) = \mathrm{tr}(\mathbf{v}^\top\mathbf{u}) = \mathbf{v}^\top\mathbf{u}$！（或直接按定义累加对角元 $\sum_{i=1}^n u_i v_i = \mathbf{v}^\top\mathbf{u}$！）
2. 利用结合律（标量 $\mathbf{v}^\top\mathbf{u}$ 可自由提到最前）：
   $$\mathbf{A}^k = \underbrace{(\mathbf{u}\mathbf{v}^\top)(\mathbf{u}\mathbf{v}^\top)\cdots(\mathbf{u}\mathbf{v}^\top)}_{k\text{ 次}} = \mathbf{u}(\mathbf{v}^\top\mathbf{u})(\mathbf{v}^\top\mathbf{u})\cdots(\mathbf{v}^\top\mathbf{u})\mathbf{v}^\top = (\mathbf{v}^\top\mathbf{u})^{k - 1}\,\mathbf{u}\mathbf{v}^\top = (\mathbf{v}^\top\mathbf{u})^{k - 1}\mathbf{A} \qquad \blacksquare$$

#### 练习 6 解答
1. 用 SymPy 计算得 $\mathbf{A}^{10} = \dfrac{1}{1024}\begin{bmatrix}699051 & 699050 \\ 349525 & 349526\end{bmatrix} \approx \begin{bmatrix}682.667 & 682.666 \\ 341.333 & 341.334\end{bmatrix}$，与 $\mathbf{P}\mathbf{B}^{10}\mathbf{P}^{-1}$ 逐分式 100% 一致！
2. 把 $\mathbf{b}_2$ 改成 $(0, 1)^\top$ 后，$\mathbf{P} = \begin{bmatrix}2 & 0 \\ 1 & 1\end{bmatrix} \implies \mathbf{P}^{-1} = \begin{bmatrix}1/2 & 0 \\ -1/2 & 1\end{bmatrix}$，于是对偶泛函立即变为 $\varphi_1(x, y) = \frac{1}{2}x$（等高线彻底转成了竖直线，只为死守 $\varphi_1(\mathbf{b}_2) = 0$！），生动印证对偶基整体耦合的反变特性！

</details>
