# 第 18 章：高级矩阵乘积与多重线性代数（张量）

---

## 1. 章节导读与知识坐标

- **前置依赖**：
  - [第 10 章：向量空间、子空间、基与维数](./ch10_vector_spaces_subspaces_basis.md)（直和 $\oplus$、基与维数）
  - [第 11 章：线性映射、矩阵表示、基变换与对偶空间](./ch11_linear_maps_matrices_dual.md)（线性映射、对偶空间 $V^*$、基变换与矩阵乘法四种视角）
  - [第 13 章：行列式、分块矩阵、Schur 补与 Woodbury 恒等式](./ch13_determinants_schur_woodbury.md)（分块矩阵乘法、行列式乘积与秩）
  - [第 14 章：内积空间、正交投影与 QR 分解](./ch14_inner_product_orthogonality_qr.md)（正交投影矩阵、勾股定理与最小二乘）
  - [第 15 章：特征值、特征向量、Schur 分解与 Jordan 标准型](./ch15_eigenvalues_schur_jordan.md)（Schur 酉三角化分解与矩阵指数可交换加法律）
  - [第 16 章：谱定理、二次型、正定矩阵与变分刻画](./ch16_spectral_theorem_psd_variational.md)（有限维谱定理、半正定/正定矩阵与 Rayleigh 商）
  - [第 17 章：奇异值分解（SVD）、极分解、伪逆与矩阵范数](./ch17_svd_pseudoinverse_matrix_norms.md)（SVD、Moore-Penrose 伪逆与 Eckart-Young-Mirsky 最佳低秩逼近）
- **本章核心问题**：
  1. 我们在第 11~17 章几乎只用了一种矩阵乘法 $\mathbf{AB}$，但现代应用数学论文里到处可见 $\mathbf{A}\odot\mathbf{B}$、$\mathbf{A}\otimes\mathbf{B}$、$\mathbf{A}\diamond\mathbf{B}$ 以及 $\mathrm{vec}(\mathbf{AXB})=(\mathbf{B}^\top\otimes\mathbf{A})\mathrm{vec}(\mathbf{X})$——**这些“高级矩阵乘积”各自的数学本质是什么？为什么两个正定矩阵逐元素相乘竟然还是正定的？又如何靠拉直算子把未知矩阵 $\mathbf{X}$ 被左右夹击的线性矩阵方程瞬间破解？**
  2. 当输入不再是一个向量，而是同时吃进 $N$ 个向量的**多重线性映射（张量）**时，为什么把矩阵理论简单推广到三维数组会突然遭遇“天崩地裂”的数学奇观——**为什么 $2\times 2\times 2$ 张量的秩可以是 $3$？为什么 Ch 17 坚不可摧的 Eckart-Young 最佳低秩逼近在高阶 CP 秩下竟然会彻底失效（最优解根本不存在）？而高阶 SVD（HOSVD / Tucker 分解）又凭什么能稳稳守住误差护栏？**
- **本章知识清单**：
  - **Hadamard 逐元素积（$\mathbf{A}\odot\mathbf{B}$）**：对角/迹桥梁、**Schur 乘积定理**（双路线完整证明）、秩次乘上界与升秩陷阱；
  - **Kronecker 积（$\mathbf{A}\otimes\mathbf{B}$）与向量化算子（$\mathrm{vec}$）**：分块自相似结构、**混合乘积性质**、用 Schur 酉三角化零漏洞严证谱/迹/交叉指数行列式、**Kronecker 和与矩阵指数 $e^{\mathbf{A}\oplus\mathbf{B}}=e^{\mathbf{A}}\otimes e^{\mathbf{B}}$**、Hadamard 积作为 Kronecker 积主子阵与特征值双边夹逼、**Roth 恒等式 $\mathrm{vec}(\mathbf{AXB})=(\mathbf{B}^\top\otimes\mathbf{A})\mathrm{vec}(\mathbf{X})$** 与 **Sylvester / Lyapunov 线性矩阵方程唯一解定理**；
  - **Khatri-Rao 积（$\mathbf{A}\diamond\mathbf{B}$）**：按列 Kronecker 积、对角夹心向量化、与 Kronecker 积的混合乘积律、**Gram 矩阵坍缩为 Hadamard 积**及伪逆公式；
  - **多重线性映射与张量的严格本质**：$k$-重线性映射、张量积空间 $V_1\otimes\cdots\otimes V_N$ 的泛性质与维数乘积律、纯张量（外积）与不可分解性反证、基底坐标表示与多重线性基变换律；
  - **爱因斯坦求和约定、张量缩并、模式展开与 $n$-模乘积**：哑指标/自由指标规则、纤维与切片、Kolda-Bader 模式-$n$ 展开 $\mathbf{T}_{(n)}$、模式-$n$ 乘积 $\mathcal{T}\times_n\mathbf{U}$ 及与 Kronecker 积的彻底闭环；
  - **高阶张量秩奇观与两大分解**：CP 秩的四大反直觉现象（**边境秩 Border Rank 灾难完整证明**）、CP 分解与矩阵化/Kruskal 唯一性、Tucker 多重线性秩与 **截断 HOSVD 的 $\sqrt{N}$-准最优误差界完整证明**。

---

## 2. 从已知出发（平滑过渡）

回望整整八章（Ch 10 ~ Ch 17）的第 3 卷旅程，我们已经将**二阶对象（矩阵与线性映射）**解剖到了极致：从四大基本子空间、LU/QR/Schur/Jordan 分解，到实对称谱定理、正定矩阵与万能的奇异值分解 SVD。

但当我们准备合上第 3 卷、跨入第 4 卷多元与矩阵微积分以及更高维的现代数学世界时，标准矩阵乘法 $\mathbf{AB}$ 突然显露出了**三个根本性的“力不从心”**：

1. **逐点调制与对称保正定困境**：
   假设有两个 $n\times n$ 实对称正定矩阵 $\mathbf{A}, \mathbf{B} \succ \mathbf{O}$。它们的标准乘积 $\mathbf{AB}$ 甚至**通常连对称都不是**（因为 $(\mathbf{AB})^\top = \mathbf{B}\mathbf{A} \neq \mathbf{AB}$），自然更谈不上对称正定！可是，如果我们像初中生第一次见到矩阵时“天真地”做**逐元素相乘** $(a_{ij}b_{ij})$，结果不仅天然对称，而且竟然**严格保正定**！这绝不是巧合，背后藏着深刻的算子结构。
2. **解耦“夹心矩阵方程”的困境**：
   在微分方程稳定性分析（Ch 25）与矩阵微积分（Ch 23）中，未知矩阵 $\mathbf{X}$ 常常被夹在中间，例如 **Sylvester 方程**：
   $$\mathbf{A}\mathbf{X} + \mathbf{X}\mathbf{B} = \mathbf{C}$$
   由于矩阵乘法不可交换，你绝不能写成 $(\mathbf{A}+\mathbf{B})\mathbf{X}=\mathbf{C}$！我们迫切需要一套代数工具，能把未知矩阵 $\mathbf{X}$ 拉成一根列向量 $\mathrm{vec}(\mathbf{X})$，同时把左右夹击它的 $\mathbf{A}$ 和 $\mathbf{B}$ 编织成一个大系数矩阵——这正是 **Kronecker 积 $\mathbf{A}\otimes\mathbf{B}$** 的使命。
3. **维度灾难与双线性以上的世界**：
   向量是 $1$ 阶数组（$1$ 个指标 $x_i$），矩阵是 $2$ 阶数组（$2$ 个指标 $A_{ij}$，刻画两个空间之间的线性映射或双线性型）。但在三维以上的物理场、多元高阶导数（三阶偏导 $\frac{\partial^3 f}{\partial x_i\partial x_j\partial x_k}$）与多模态数据结构中，我们需要同时处理 $3$ 个甚至 $N$ 个线性槽位——这就是**多重线性代数与张量（Tensors）**的疆域。

本章作为**第 3 卷《线性代数与矩阵论》的压轴收官之章**，将一口气打通高级矩阵乘积与高阶张量代数，让你看到：**Hadamard 积、Kronecker 积、Khatri-Rao 积与张量分解并非四个零散补丁，而是同一座多重线性大厦的四个切面！**

---

## 3. 核心直觉与几何图像（Intuition First）

在展开严谨证明之前，先给大脑装上四幅最直观的几何/图像锚点：

1. **Hadamard 积 $\mathbf{A}\odot\mathbf{B}$ = “透明滤镜叠加”与“主子阵切片”**：
   - 把同尺寸矩阵 $\mathbf{A}$ 和 $\mathbf{B}$ 想象成两张尺寸完全相同的彩色胶片，逐像素叠加相乘就是 $\mathbf{A}\odot\mathbf{B}$。
   - 但为什么它居然保正定？更深一层的真相是：**$\mathbf{A}\odot\mathbf{B}$ 恰好是更高维的 Kronecker 积 $\mathbf{A}\otimes\mathbf{B}$ 中挑出第 $1, n+2, 2n+3, \dots, n^2$ 行和列切出来的“正对角主子阵”**！既然母矩阵 $\mathbf{A}\otimes\mathbf{B}$ 正定，它的任何主子阵（由 Ch 16）必然也是正定的！
2. **Kronecker 积 $\mathbf{A}\otimes\mathbf{B}$ = “自相似分形放大镜”与“独立系统的耦合状态”**：
   - 从图像看，$\mathbf{A}\otimes\mathbf{B}$ 把矩阵 $\mathbf{A}$ 的每一个标量格子 $a_{ij}$ 都用整个缩小/缩放后的矩阵模板 $a_{ij}\mathbf{B}$ 替换掉，形成高度规则的**块状自相似结构**（见图 1 左图）。
   - 从空间看，若 $\mathbf{A}$ 作用在系统 1（空间 $U$），$\mathbf{B}$ 作用在系统 2（空间 $V$），则 $\mathbf{A}\otimes\mathbf{B}$ 正是“两套系统各自同步独立演化”在联合状态空间 $U\otimes V$ 上的唯一线性算子！因此，只要 $\mathbf{A}\mathbf{u}=\lambda\mathbf{u}$ 且 $\mathbf{B}\mathbf{v}=\mu\mathbf{v}$，联合态 $\mathbf{u}\otimes\mathbf{v}$ 瞬间被拉长 $\lambda\mu$ 倍——这就是 Kronecker 积特征值全为两两乘积的几何灵魂！
3. **张量 $\mathcal{T}$ = “多槽位线性机器”，数组只是它在选定坐标系下的“账本”**：
   - 回忆 Ch 11：一个线性映射 $T: U \to V$ 是几何本体，一旦选好基底它就变成一张 $2$ 维表格（矩阵）。
   - 同理，一个 $N$ 阶**张量（Tensor）**本质上是吃进 $N$ 个向量（分别来自 $V_1,\dots,V_N$）、吐出一个标量、且对每个槽位都满足线性的**多重线性机器**；一旦给每个空间选定基底，把它在所有基向量组合上的输出登记造册，就成了一个 $N$ 维数据魔方（$N$ 阶数组）。换基底时，机器本身纹丝不动，魔方里的数字按每个槽位同步做线性变换！
4. **CP 秩的“边境秩幽灵” vs HOSVD 的“正交稳健护栏”**：
   - 对矩阵（$2$ 阶张量），秩 $\le r$ 的集合是一个**闭集**（奇异值连续变化，极限的秩绝不会突然跳高），所以截断 SVD 永远给出全局最优低秩逼近。
   - 但一踏入 $3$ 阶张量，灾难降临：你可以用两个**方向几乎相反、长度同步暴涨到无穷大（$+k$ 与 $-k$）**的秩-1 张量互相“灾难性抵消”，无限逼近一个本身秩为 $3$ 的目标张量！误差可以压到 $10^{-100}$，却永远达不到 $0$（因为极限处秩突然从 $2$ 跃升到 $3$，就像开区间 $(0,1)$ 永远取不到最小值 $0$！）。
   - 相比之下，**Tucker / HOSVD** 在每个维度上各自做严格正交投影，把高阶问题稳妥锚定在 Ch 17 坚固的矩阵 SVD 之上，彻底杜绝爆炸抵消，虽未必严丝合缝取到全局最小，却有铁打的 $\sqrt{N}$ 倍准最优安全护栏！

---

## 4. 严谨定义、核心定理与无跳步推导（Rigorous Core）

### 4.1 Hadamard 逐元素积与 Schur 乘积定理

#### 定义 18.1（Hadamard 积 / Schur 积，Hadamard Product）
设 $\mathbf{A} = (a_{ij}),\; \mathbf{B} = (b_{ij}) \in \mathbb{F}^{m \times n}$ 为**同形状**矩阵（$\mathbb{F} = \mathbb{R}$ 或 $\mathbb{C}$）。它们的 **Hadamard 积（Hadamard Product，又称 Schur 积或逐元素积）**记作 $\mathbf{A} \odot \mathbf{B} \in \mathbb{F}^{m \times n}$，定义为逐分量相乘：
$$(\mathbf{A} \odot \mathbf{B})_{ij} := a_{ij}\,b_{ij}, \qquad \forall\, 1 \le i \le m,\; 1 \le j \le n$$

> 💡 **论文符号对照**：本书遵从 `NOTATION.md`，将 Hadamard 积统一记为 $\mathbf{A} \odot \mathbf{B}$。在部分张量分解文献（如 Kolda & Bader 2009）中，作者用 $\mathbf{A} * \mathbf{B}$ 表示 Hadamard 积，而将 $\odot$ 留给后文的 Khatri-Rao 积；也有文献用 $\circ$ 表示 Hadamard 积。阅读论文时务必先看文章开头的 Notation 小节确认 $\odot, *, \circ$ 的指代！

由定义逐元素验证，Hadamard 积立即可得以下基本代数律（与普通矩阵乘法截然不同！）：
1. **交换律、结合律与加法分配律**：$\mathbf{A}\odot\mathbf{B} = \mathbf{B}\odot\mathbf{A}$；$(\mathbf{A}\odot\mathbf{B})\odot\mathbf{C} = \mathbf{A}\odot(\mathbf{B}\odot\mathbf{C})$；$\mathbf{A}\odot(\mathbf{B}+\mathbf{C}) = \mathbf{A}\odot\mathbf{B} + \mathbf{A}\odot\mathbf{C}$；
2. **乘法单位元是全 $1$ 矩阵 $\mathbf{J}_{m\times n} = \mathbf{1}_m\mathbf{1}_n^\top$**（而非单位阵 $\mathbf{I}$！），且 $(\mathbf{A}\odot\mathbf{B})^\top = \mathbf{A}^\top\odot\mathbf{B}^\top$、$(\mathbf{A}\odot\mathbf{B})^* = \mathbf{A}^*\odot\mathbf{B}^*$（注意转置**不反序**！）；
3. **秩-1 外积的 Hadamard 积恒等式**：对任意 $\mathbf{u}, \mathbf{w} \in \mathbb{F}^m$ 与 $\mathbf{v}, \mathbf{z} \in \mathbb{F}^n$，逐元素对比即得：
   $$\big((\mathbf{u}\mathbf{v}^\top) \odot (\mathbf{w}\mathbf{z}^\top)\big)_{ij} = (u_i v_j)(w_i z_j) = (u_i w_i)(v_j z_j) = \big((\mathbf{u}\odot\mathbf{w})(\mathbf{v}\odot\mathbf{z})^\top\big)_{ij}$$
   即
   $$(\mathbf{u}\mathbf{v}^\top) \odot (\mathbf{w}\mathbf{z}^\top) = (\mathbf{u}\odot\mathbf{w})(\mathbf{v}\odot\mathbf{z})^\top \tag{18.1}$$

#### 引理 18.1（Hadamard 积与对角阵、迹的三大桥梁恒等式）
设 $\mathbf{A}, \mathbf{B} \in \mathbb{R}^{m \times n}$，$\mathbf{u} \in \mathbb{R}^m,\; \mathbf{v} \in \mathbb{R}^n$，记 $\mathbf{D}_{\mathbf{u}} := \mathrm{diag}(\mathbf{u}) \in \mathbb{R}^{m \times m}$ 与 $\mathbf{D}_{\mathbf{v}} := \mathrm{diag}(\mathbf{v}) \in \mathbb{R}^{n \times n}$。则：
1. **Frobenius 内积桥梁**：$\mathrm{tr}(\mathbf{A}^\top \mathbf{B}) = \mathbf{1}_m^\top (\mathbf{A}\odot\mathbf{B})\mathbf{1}_n = \sum_{i=1}^m\sum_{j=1}^n a_{ij}b_{ij}$；
2. **对角夹心可自由移位**：$\mathbf{D}_{\mathbf{u}}(\mathbf{A}\odot\mathbf{B})\mathbf{D}_{\mathbf{v}} = (\mathbf{D}_{\mathbf{u}}\mathbf{A}\mathbf{D}_{\mathbf{v}})\odot\mathbf{B} = (\mathbf{D}_{\mathbf{u}}\mathbf{A})\odot(\mathbf{B}\mathbf{D}_{\mathbf{v}})$；
3. **二次型与迹互化恒等式**（矩阵微积分与统计协方差推导极高频！）：
   $$\mathbf{u}^\top (\mathbf{A} \odot \mathbf{B}) \mathbf{v} = \mathrm{tr}\!\left(\mathbf{D}_{\mathbf{u}}\,\mathbf{A}\,\mathbf{D}_{\mathbf{v}}\,\mathbf{B}^\top\right) \tag{18.2}$$

**【无跳步证明】**
- （1）由迹定义，$\mathrm{tr}(\mathbf{A}^\top\mathbf{B}) = \sum_{j=1}^n (\mathbf{A}^\top\mathbf{B})_{jj} = \sum_{j=1}^n \sum_{i=1}^m a_{ij}b_{ij} = \sum_{i,j}(\mathbf{A}\odot\mathbf{B})_{ij} = \mathbf{1}_m^\top(\mathbf{A}\odot\mathbf{B})\mathbf{1}_n$。
- （2）左侧第 $(i,j)$ 元为 $u_i (a_{ij} b_{ij}) v_j = (u_i a_{ij} v_j) b_{ij} = (u_i a_{ij})(b_{ij} v_j)$，与后两式第 $(i,j)$ 元逐项完全相同。
- （3）展开等式（18.2）左侧：
  $$\mathbf{u}^\top (\mathbf{A} \odot \mathbf{B}) \mathbf{v} = \sum_{i=1}^m \sum_{j=1}^n u_i a_{ij} b_{ij} v_j$$
  展开右侧矩阵乘积的对角元之和：
  $$\mathrm{tr}\!\left(\mathbf{D}_{\mathbf{u}}\mathbf{A}\mathbf{D}_{\mathbf{v}}\mathbf{B}^\top\right) = \sum_{i=1}^m \left(\mathbf{D}_{\mathbf{u}}\mathbf{A}\mathbf{D}_{\mathbf{v}}\mathbf{B}^\top\right)_{ii} = \sum_{i=1}^m \sum_{j=1}^n (\mathbf{D}_{\mathbf{u}}\mathbf{A}\mathbf{D}_{\mathbf{v}})_{ij}\,(\mathbf{B}^\top)_{ji} = \sum_{i=1}^m \sum_{j=1}^n (u_i a_{ij} v_j)\,b_{ij}$$
  左右完全相等！$\blacksquare$

#### 定理 18.1（Schur 乘积定理，Schur Product Theorem）
设 $\mathbf{A}, \mathbf{B} \in \mathbb{S}_+^n$ 为两个 $n\times n$ 实对称半正定矩阵（复 Hermitian 半正定阵亦同理成立）。则：
1. **半正定封闭性**：$\mathbf{A} \odot \mathbf{B} \in \mathbb{S}_+^n$（仍是半正定矩阵）；
2. **正定封闭性**：若 $\mathbf{A}, \mathbf{B} \in \mathbb{S}_{++}^n$（均严格正定），则 $\mathbf{A} \odot \mathbf{B} \in \mathbb{S}_{++}^n$（仍严格正定）；更一般地，只要 $\mathbf{A} \succ \mathbf{O}$ 且 $\mathbf{B} \succeq \mathbf{O}$ 且 $\mathbf{B}$ 的所有主对角元 $b_{ii} > 0$，就有 $\mathbf{A}\odot\mathbf{B} \succ \mathbf{O}$！

**【证明（路线一：直接调用 Ch 16 谱定理，零跳步）】**
1. **对称性**：$(\mathbf{A}\odot\mathbf{B})^\top = \mathbf{A}^\top\odot\mathbf{B}^\top = \mathbf{A}\odot\mathbf{B} \in \mathbb{S}^n$。
2. **半正定性**：由 Ch 16 有限维谱定理，$\mathbf{A}, \mathbf{B} \in \mathbb{S}_+^n$ 分别存在特征分解（特征值均非负 $\lambda_i \ge 0,\; \mu_j \ge 0$）：
   $$\mathbf{A} = \sum_{i=1}^n \lambda_i \mathbf{u}_i \mathbf{u}_i^\top, \qquad \mathbf{B} = \sum_{j=1}^n \mu_j \mathbf{v}_j \mathbf{v}_j^\top$$
   由 Hadamard 积的双线性性与恒等式（18.1）展开：
   $$\mathbf{A} \odot \mathbf{B} = \sum_{i=1}^n \sum_{j=1}^n \lambda_i \mu_j \, (\mathbf{u}_i\mathbf{u}_i^\top) \odot (\mathbf{v}_j\mathbf{v}_j^\top) = \sum_{i=1}^n \sum_{j=1}^n \lambda_i \mu_j \, (\mathbf{u}_i \odot \mathbf{v}_j)(\mathbf{u}_i \odot \mathbf{v}_j)^\top$$
   对任意向量 $\mathbf{x} \in \mathbb{R}^n$ 计算二次型：
   $$\mathbf{x}^\top (\mathbf{A} \odot \mathbf{B}) \mathbf{x} = \sum_{i=1}^n \sum_{j=1}^n \underbrace{\lambda_i \mu_j}_{\ge\, 0} \, \underbrace{\big((\mathbf{u}_i \odot \mathbf{v}_j)^\top \mathbf{x}\big)^2}_{\ge\, 0} \ge 0$$
   故 $\mathbf{A} \odot \mathbf{B} \succeq \mathbf{O}$！
3. **正定性（加强版一次证完！）**：设 $\mathbf{A} \succ \mathbf{O}$（故所有 $\lambda_i > 0$，且 $\{\mathbf{u}_1,\dots,\mathbf{u}_n\}$ 构成 $\mathbb{R}^n$ 的标准正交基），且 $\mathbf{B} \succeq \mathbf{O}$ 满足所有对角元 $b_{kk} > 0$。
   令 $\mathbf{x} \in \mathbb{R}^n$ 满足 $\mathbf{x}^\top(\mathbf{A}\odot\mathbf{B})\mathbf{x} = 0$，我们证明必有 $\mathbf{x} = \mathbf{0}$：
   利用引理 18.1 式（18.2）（取 $\mathbf{u}=\mathbf{v}=\mathbf{x}$）及 $\mathbf{B} = \mathbf{B}^{1/2}\mathbf{B}^{1/2}$（Ch 16 半正定唯一平方根）：
   $$0 = \mathbf{x}^\top(\mathbf{A}\odot\mathbf{B})\mathbf{x} = \mathrm{tr}\!\left(\mathbf{D}_{\mathbf{x}} \mathbf{A} \mathbf{D}_{\mathbf{x}} \mathbf{B}\right) = \mathrm{tr}\!\left(\mathbf{B}^{1/2}\mathbf{D}_{\mathbf{x}}\mathbf{A}\mathbf{D}_{\mathbf{x}}\mathbf{B}^{1/2}\right)$$
   记 $\mathbf{M} := \mathbf{A}^{1/2}\mathbf{D}_{\mathbf{x}}\mathbf{B}^{1/2}$。由迹的循环不变性与对称性，上式正是 $\|\mathbf{M}\|_F^2 = \mathrm{tr}(\mathbf{M}^\top\mathbf{M}) = 0$！由 Frobenius 范数正定性必有 $\mathbf{M} = \mathbf{O}$。
   左乘可逆矩阵 $\mathbf{A}^{-1/2}$ 得 $\mathbf{D}_{\mathbf{x}}\mathbf{B}^{1/2} = \mathbf{O}$，右乘 $\mathbf{B}^{1/2}$ 再得 $\mathbf{D}_{\mathbf{x}}\mathbf{B} = \mathbf{O}$！
   取该矩阵的第 $(k, k)$ 个主对角元：$x_k b_{kk} = 0$。因已知对一切 $k$ 均有 $b_{kk} > 0$，故必有 $x_k = 0$（$\forall k=1,\dots,n$），即 $\mathbf{x} = \mathbf{0}$！从而 $\mathbf{A}\odot\mathbf{B} \succ \mathbf{O}$！$\blacksquare$

> **条件敏感度剖析（为什么加强版条件“$b_{kk}>0$”不可少？）**：
> 若仅 $\mathbf{A} \succ \mathbf{O}$ 且 $\mathbf{B} \succeq \mathbf{O}$，但 $\mathbf{B}$ 有某个对角元为 $0$（例如 $\mathbf{B}=\mathrm{diag}(1,0)$），则 $\mathbf{A}\odot\mathbf{B}$ 的第二行与第二列全为 $0$，必然退化为半正定而非严格正定！而若 $\mathbf{B}\succ\mathbf{O}$，由 Ch 16 正定阵性质必有 $b_{kk} = \mathbf{e}_k^\top\mathbf{B}\mathbf{e}_k > 0$，立即推出经典正定封闭性！（注：4.2 节还将给出用 Kronecker 积主子阵的 3 行“路线二”证明，并附赠精确的特征值双边夹逼界！）

#### 命题 18.1（Hadamard 积的秩次乘不等式）
对任意同形矩阵 $\mathbf{A}, \mathbf{B} \in \mathbb{F}^{m \times n}$，必有：
$$\mathrm{rank}(\mathbf{A} \odot \mathbf{B}) \;\le\; \mathrm{rank}(\mathbf{A}) \cdot \mathrm{rank}(\mathbf{B}) \tag{18.3}$$

**【无跳步证明】**
设 $r_A = \mathrm{rank}(\mathbf{A}),\; r_B = \mathrm{rank}(\mathbf{B})$。由 Ch 12 满秩分解（或 Ch 17 紧凑 SVD），可将 $\mathbf{A}, \mathbf{B}$ 分别表为 $r_A$ 个与 $r_B$ 个秩-1 矩阵之和：$\mathbf{A} = \sum_{i=1}^{r_A} \mathbf{u}_i\mathbf{v}_i^\top$，$\mathbf{B} = \sum_{j=1}^{r_B} \mathbf{w}_j\mathbf{z}_j^\top$。代入恒等式（18.1）得：
$$\mathbf{A} \odot \mathbf{B} = \sum_{i=1}^{r_A}\sum_{j=1}^{r_B} (\mathbf{u}_i\odot\mathbf{w}_j)(\mathbf{v}_i\odot\mathbf{z}_j)^\top$$
右侧至多是 $r_A r_B$ 个秩-1 矩阵之和。由 Ch 12 秩的次可加性，立得 $\mathrm{rank}(\mathbf{A}\odot\mathbf{B}) \le r_A r_B$！$\blacksquare$

> ⚠️ **易错陷阱（Hadamard 积可以“升秩”！）**：
> 切勿套用普通矩阵乘法的记忆误以为 $\mathrm{rank}(\mathbf{A}\odot\mathbf{B}) \le \min(\mathrm{rank}(\mathbf{A}), \mathrm{rank}(\mathbf{B}))$！恰恰相反，**两个低秩矩阵的 Hadamard 积可以生出高得多的秩**！
> 例如取 $\mathbf{A} = \mathbf{B} = \begin{bmatrix}1&1&0\\1&0&1\\2&1&1\end{bmatrix}$，显然第 $3$ 行等于前两行之和，故 $\mathrm{rank}(\mathbf{A}) = \mathrm{rank}(\mathbf{B}) = 2$；但它们的 Hadamard 积 $\mathbf{A}\odot\mathbf{A} = \begin{bmatrix}1&1&0\\1&0&1\\4&1&1\end{bmatrix}$ 的行列式为 $\det(\mathbf{A}\odot\mathbf{A}) = 1(0-1)-1(1-4) = 2 \neq 0$，反而跃升至**满秩 $3 > 2$**！

---

### 4.2 Kronecker 积、向量化算子与线性矩阵方程

#### 定义 18.2（Kronecker 积 / 矩阵直积，Kronecker Product）
设 $\mathbf{A} = (a_{ij}) \in \mathbb{F}^{m \times n}$ 与 $\mathbf{B} = (b_{rs}) \in \mathbb{F}^{p \times q}$（**对维度毫无限制！**）。它们的 **Kronecker 积（Kronecker Product）**记作 $\mathbf{A} \otimes \mathbf{B} \in \mathbb{F}^{(mp) \times (nq)}$，定义为由 $m \times n$ 个 $p \times q$ 子块拼装而成的分块矩阵：
$$\mathbf{A} \otimes \mathbf{B} := \begin{bmatrix} a_{11}\mathbf{B} & a_{12}\mathbf{B} & \cdots & a_{1n}\mathbf{B} \\ a_{21}\mathbf{B} & a_{22}\mathbf{B} & \cdots & a_{2n}\mathbf{B} \\ \vdots & \vdots & \ddots & \vdots \\ a_{m1}\mathbf{B} & a_{m2}\mathbf{B} & \cdots & a_{mn}\mathbf{B} \end{bmatrix} \in \mathbb{F}^{(mp)\times(nq)}$$

**精确元素索引映射公式**（1-indexed）：对于 $1 \le i \le m,\; 1 \le r \le p,\; 1 \le j \le n,\; 1 \le s \le q$，
$$(\mathbf{A} \otimes \mathbf{B})_{(i-1)p + r,\; (j-1)q + s} = a_{ij}\,b_{rs} \tag{18.4}$$

| 符号 | 含义与维度 | 记忆口诀 |
| :--- | :--- | :--- |
| $\mathbf{A} \in \mathbb{F}^{m\times n}$ | 左侧宏观骨架矩阵 | 决定分块网格的行列块数（$m\times n$ 块）与缩放权重 $a_{ij}$ |
| $\mathbf{B} \in \mathbb{F}^{p\times q}$ | 右侧微观模板矩阵 | 被整体复制 $mn$ 份塞入每个子块并各自乘以 $a_{ij}$ |
| $(i-1)p + r$ | 全局行号（$1 \sim mp$） | 第 $i$ 个行块（每块高 $p$）内的第 $r$ 行 |
| $(j-1)q + s$ | 全局列号（$1 \sim nq$） | 第 $j$ 个列块（每块宽 $q$）内的第 $s$ 列 |

#### 定理 18.2（Kronecker 积的七大核心代数法则）
设下列各矩阵的尺寸均满足相应运算的相容条件，则：
1. **双线性性与结合律**：
   $$(\alpha\mathbf{A} + \beta\mathbf{A}') \otimes \mathbf{B} = \alpha(\mathbf{A}\otimes\mathbf{B}) + \beta(\mathbf{A}'\otimes\mathbf{B}), \qquad (\mathbf{A}\otimes\mathbf{B})\otimes\mathbf{C} = \mathbf{A}\otimes(\mathbf{B}\otimes\mathbf{C})$$
2. **转置与共轭转置（⚠️ 顺序不变，绝不反序！）**：
   $$(\mathbf{A} \otimes \mathbf{B})^\top = \mathbf{A}^\top \otimes \mathbf{B}^\top, \qquad (\mathbf{A} \otimes \mathbf{B})^* = \mathbf{A}^* \otimes \mathbf{B}^*$$
3. **混合乘积性质（Mixed-Product Property，最核心发动机！）**：若 $\mathbf{AC}$ 与 $\mathbf{BD}$ 均有定义（即 $\mathbf{A}$ 列数 $= \mathbf{C}$ 行数，$\mathbf{B}$ 列数 $= \mathbf{D}$ 行数），则：
   $$(\mathbf{A} \otimes \mathbf{B})(\mathbf{C} \otimes \mathbf{D}) = (\mathbf{AC}) \otimes (\mathbf{BD}) \tag{18.5}$$
4. **逆矩阵与 Moore-Penrose 伪逆（⚠️ 同样不反序！）**：
   - 若 $\mathbf{A}, \mathbf{B}$ 均可逆，则 $\mathbf{A}\otimes\mathbf{B}$ 可逆且 $(\mathbf{A}\otimes\mathbf{B})^{-1} = \mathbf{A}^{-1} \otimes \mathbf{B}^{-1}$；
   - 对任意矩阵 $\mathbf{A}, \mathbf{B}$，伪逆恒满足 $(\mathbf{A}\otimes\mathbf{B})^+ = \mathbf{A}^+ \otimes \mathbf{B}^+$！
5. **酉阵/正交阵、SVD、秩与范数乘性**：
   - 若 $\mathbf{U}, \mathbf{V}$ 为酉阵（正交阵），则 $\mathbf{U}\otimes\mathbf{V}$ 仍为酉阵（正交阵）；
   - $\mathbf{A}\otimes\mathbf{B}$ 的奇异值恰好是全部成对乘积 $\{\sigma_i(\mathbf{A})\sigma_j(\mathbf{B})\}$，因而：
     $$\mathrm{rank}(\mathbf{A}\otimes\mathbf{B}) = \mathrm{rank}(\mathbf{A})\,\mathrm{rank}(\mathbf{B}), \qquad \|\mathbf{A}\otimes\mathbf{B}\|_2 = \|\mathbf{A}\|_2\|\mathbf{B}\|_2, \qquad \|\mathbf{A}\otimes\mathbf{B}\|_F = \|\mathbf{A}\|_F\|\mathbf{B}\|_F$$
6. **谱、迹与行列式（对任意复方阵 $\mathbf{A}\in\mathbb{C}^{m\times m},\; \mathbf{B}\in\mathbb{C}^{n\times n}$ 无条件成立，无需可对角化！）**：
   设 $\mathbf{A}$ 的特征值（计代数重数）为 $\lambda_1,\dots,\lambda_m$，$\mathbf{B}$ 的特征值为 $\mu_1,\dots,\mu_n$，则：
   - $\mathbf{A}\otimes\mathbf{B}$ 的全部 $mn$ 个特征值（计重数）恰好为 $\{\lambda_i \mu_j : 1\le i\le m,\; 1\le j\le n\}$；
   - 迹满足乘性：$\mathrm{tr}(\mathbf{A}\otimes\mathbf{B}) = \mathrm{tr}(\mathbf{A})\,\mathrm{tr}(\mathbf{B})$；
   - **行列式满足交叉指数律**：
     $$\det(\mathbf{A} \otimes \mathbf{B}) = (\det \mathbf{A})^n\,(\det \mathbf{B})^m \tag{18.6}$$
7. **非交换性与换位相似性**：一般 $\mathbf{A}\otimes\mathbf{B} \neq \mathbf{B}\otimes\mathbf{A}$（例如 $\begin{bmatrix}1&0\\0&0\end{bmatrix}\otimes\begin{bmatrix}0&1\\0&0\end{bmatrix}$ 与反序结果非零元位置完全不同！）。但存在唯一依赖尺寸的**换位置换矩阵（Commutation Matrix）** $\mathbf{K}_{p,m} \in \mathbb{R}^{(mp)\times(mp)}$ 与 $\mathbf{K}_{q,n} \in \mathbb{R}^{(nq)\times(nq)}$（满足 $\mathbf{K}_{p,m}\mathrm{vec}(\mathbf{M}) = \mathrm{vec}(\mathbf{M}^\top)$）使得 $\mathbf{B}\otimes\mathbf{A} = \mathbf{K}_{p,m}(\mathbf{A}\otimes\mathbf{B})\mathbf{K}_{q,n}^\top$；当二者为方阵时，$\mathbf{A}\otimes\mathbf{B}$ 与 $\mathbf{B}\otimes\mathbf{A}$ **正交相似**（故同谱、同迹、同行列式）！

**【零跳步完整证明】**
- **证（1）**：双线性由分块乘法定义显然成立；结合律验证任一坐标：三阶索引 $(i,r,u)$ 处左右两侧元素皆为 $a_{ij}b_{rs}c_{uv}$，完全一致。
- **证（2）**：$(\mathbf{A}\otimes\mathbf{B})^\top$ 的第 $(j, i)$ 个 $q\times p$ 子块是原矩阵第 $(i, j)$ 个子块 $a_{ij}\mathbf{B}$ 的转置，即 $a_{ij}\mathbf{B}^\top = (\mathbf{A}^\top)_{ji}\mathbf{B}^\top$，正是 $\mathbf{A}^\top\otimes\mathbf{B}^\top$！共轭转置只需同时对标量 $a_{ij}$ 取共轭，即 $\overline{a_{ij}}\mathbf{B}^* = (\mathbf{A}^*)_{ji}\mathbf{B}^*$。
- **证（3，混合乘积性质）**：设 $\mathbf{A}\in\mathbb{F}^{m\times k},\; \mathbf{C}\in\mathbb{F}^{k\times n},\; \mathbf{B}\in\mathbb{F}^{p\times \ell},\; \mathbf{D}\in\mathbb{F}^{\ell\times q}$。将 $\mathbf{A}\otimes\mathbf{B}$ 按 $m\times k$ 分块、$\mathbf{C}\otimes\mathbf{D}$ 按 $k\times n$ 分块（子块尺寸分别为 $p\times\ell$ 与 $\ell\times q$，严格相容！）。由 Ch 13 分块矩阵乘法法则，乘积 $(\mathbf{A}\otimes\mathbf{B})(\mathbf{C}\otimes\mathbf{D})$ 的第 $(i, j)$ 个 $p\times q$ 子块为：
  $$\sum_{t=1}^k (a_{it}\mathbf{B})(c_{tj}\mathbf{D}) = \left(\sum_{t=1}^k a_{it}c_{tj}\right)\mathbf{BD} = (\mathbf{AC})_{ij}\,\mathbf{BD}$$
  这恰好就是 $(\mathbf{AC})\otimes(\mathbf{BD})$ 的第 $(i,j)$ 个子块！
- **证（4）**：逆矩阵：利用（3），$(\mathbf{A}\otimes\mathbf{B})(\mathbf{A}^{-1}\otimes\mathbf{B}^{-1}) = (\mathbf{A}\mathbf{A}^{-1})\otimes(\mathbf{B}\mathbf{B}^{-1}) = \mathbf{I}_m\otimes\mathbf{I}_n = \mathbf{I}_{mn}$！
  伪逆：直接用（2）与（3）逐一检验 Ch 17 Moore-Penrose 四大公理：
  1. $(\mathbf{A}\otimes\mathbf{B})(\mathbf{A}^+\otimes\mathbf{B}^+)(\mathbf{A}\otimes\mathbf{B}) = (\mathbf{AA^+A})\otimes(\mathbf{BB^+B}) = \mathbf{A}\otimes\mathbf{B}$；
  2. 同理 $(\mathbf{A}^+\otimes\mathbf{B}^+)(\mathbf{A}\otimes\mathbf{B})(\mathbf{A}^+\otimes\mathbf{B}^+) = \mathbf{A}^+\otimes\mathbf{B}^+$；
  3. $\big((\mathbf{A}\otimes\mathbf{B})(\mathbf{A}^+\otimes\mathbf{B}^+)\big)^* = (\mathbf{AA^+})^*\otimes(\mathbf{BB^+})^* = (\mathbf{AA^+})\otimes(\mathbf{BB^+})$；
  4. $\big((\mathbf{A}^+\otimes\mathbf{B}^+)(\mathbf{A}\otimes\mathbf{B})\big)^* = (\mathbf{A^+A})^*\otimes(\mathbf{B^+B})^* = (\mathbf{A^+A})\otimes(\mathbf{B^+B})$。
  由 Ch 17 伪逆唯一性定理，必有 $(\mathbf{A}\otimes\mathbf{B})^+ = \mathbf{A}^+\otimes\mathbf{B}^+$！
- **证（5）**：若 $\mathbf{U},\mathbf{V}$ 为酉阵，由（2）（3）得 $(\mathbf{U}\otimes\mathbf{V})^*(\mathbf{U}\otimes\mathbf{V}) = (\mathbf{U}^*\mathbf{U})\otimes(\mathbf{V}^*\mathbf{V}) = \mathbf{I}\otimes\mathbf{I} = \mathbf{I}$。
  进一步设 Ch 17 SVD 为 $\mathbf{A} = \mathbf{U}_A\boldsymbol{\Sigma}_A\mathbf{V}_A^*$ 与 $\mathbf{B} = \mathbf{U}_B\boldsymbol{\Sigma}_B\mathbf{V}_B^*$，反复应用（3）与（2）得：
  $$\mathbf{A}\otimes\mathbf{B} = (\mathbf{U}_A\otimes\mathbf{U}_B)\,(\boldsymbol{\Sigma}_A\otimes\boldsymbol{\Sigma}_B)\,(\mathbf{V}_A\otimes\mathbf{V}_B)^*$$
  由于 $\mathbf{U}_A\otimes\mathbf{U}_B$ 与 $\mathbf{V}_A\otimes\mathbf{V}_B$ 皆为酉阵，而 $\boldsymbol{\Sigma}_A\otimes\boldsymbol{\Sigma}_B$ 是非负矩形对角阵（只需做行列置换即可将非零对角元 $\sigma_i(\mathbf{A})\sigma_j(\mathbf{B})$ 按降序排到主对角线！），由 Ch 17 奇异值唯一性立得全部非零奇异值为 $\{\sigma_i(\mathbf{A})\sigma_j(\mathbf{B})\}$！由此直接推出：
  - 非零奇异值个数：$\mathrm{rank}(\mathbf{A}\otimes\mathbf{B}) = \mathrm{rank}(\mathbf{A})\cdot\mathrm{rank}(\mathbf{B})$；
  - 最大奇异值：$\|\mathbf{A}\otimes\mathbf{B}\|_2 = \max_{i,j}\sigma_i(\mathbf{A})\sigma_j(\mathbf{B}) = \sigma_1(\mathbf{A})\sigma_1(\mathbf{B}) = \|\mathbf{A}\|_2\|\mathbf{B}\|_2$；
  - 平方和开方：$\|\mathbf{A}\otimes\mathbf{B}\|_F = \sqrt{\sum_{i,j}\sigma_i(\mathbf{A})^2\sigma_j(\mathbf{B})^2} = \sqrt{\sum_i \sigma_i(\mathbf{A})^2}\sqrt{\sum_j\sigma_j(\mathbf{B})^2} = \|\mathbf{A}\|_F\|\mathbf{B}\|_F$。
- **证（6，用 Ch 15 Schur 酉三角化零漏洞严证！）**：
  ⚠️ *警惕常见教材漏洞*：若只对特征向量算 $(\mathbf{A}\otimes\mathbf{B})(\mathbf{u}_i\otimes\mathbf{v}_j) = \lambda_i\mu_j(\mathbf{u}_i\otimes\mathbf{v}_j)$，当 $\mathbf{A}$ 或 $\mathbf{B}$ 不可对角化（亏损阵）时特征向量凑不够 $mn$ 个，无法确定重数！
  正确零漏洞证法：调用 Ch 15 **Schur 酉三角化定理**，对**任意**复方阵存在酉阵 $\mathbf{U}\in U(m),\; \mathbf{V}\in U(n)$ 与上三角阵 $\mathbf{T}_A, \mathbf{T}_B$，使 $\mathbf{A} = \mathbf{U}\mathbf{T}_A\mathbf{U}^*$（$\mathbf{T}_A$ 主对角元为 $\lambda_1,\dots,\lambda_m$）且 $\mathbf{B} = \mathbf{V}\mathbf{T}_B\mathbf{V}^*$（$\mathbf{T}_B$ 主对角元为 $\mu_1,\dots,\mu_n$）。由（2）（3）（5）：
  $$\mathbf{A} \otimes \mathbf{B} = (\mathbf{U}\otimes\mathbf{V})\,(\mathbf{T}_A \otimes \mathbf{T}_B)\,(\mathbf{U}\otimes\mathbf{V})^*$$
  观察分块矩阵 $\mathbf{T}_A\otimes\mathbf{T}_B$：因 $\mathbf{T}_A$ 严格下三角元全为 $0$，故其严格下三角子块全为零块；而每个对角子块 $\lambda_i \mathbf{T}_B$ 本身又是上三角阵！因此 $\mathbf{T}_A\otimes\mathbf{T}_B$ **整体仍是上三角矩阵**，其主对角元恰好依次列出全部 $mn$ 个数 $\lambda_1\mu_1,\dots,\lambda_1\mu_n,\dots,\lambda_m\mu_1,\dots,\lambda_m\mu_n$！
  因酉相似严格保持特征多项式、迹与行列式，立即一箭三雕：
  - 全部特征值（计代数重数）正是 $\{\lambda_i\mu_j\}$；
  - $\mathrm{tr}(\mathbf{A}\otimes\mathbf{B}) = \sum_{i=1}^m\sum_{j=1}^n \lambda_i\mu_j = \left(\sum_{i=1}^m\lambda_i\right)\left(\sum_{j=1}^n\mu_j\right) = \mathrm{tr}(\mathbf{A})\,\mathrm{tr}(\mathbf{B})$；
  - $\det(\mathbf{A}\otimes\mathbf{B}) = \prod_{i=1}^m\prod_{j=1}^n (\lambda_i\mu_j) = \left(\prod_{i=1}^m \lambda_i^n\right)\left(\prod_{j=1}^n \mu_j^m\right) = (\det\mathbf{A})^n\,(\det\mathbf{B})^m$！$\blacksquare$

> ⚠️ **行列式交叉指数陷阱**：牢记 $\det(\mathbf{A}_{m\times m}\otimes\mathbf{B}_{n\times n}) = (\det\mathbf{A})^n(\det\mathbf{B})^m$——**$\det\mathbf{A}$ 的指数是对方的尺寸 $n$，$\det\mathbf{B}$ 的指数是 $\mathbf{A}$ 的尺寸 $m$！** 记法验证：当 $\mathbf{A} = c\mathbf{I}_1$（$m=1$）时，$\mathbf{A}\otimes\mathbf{B} = c\mathbf{B}$ 的行列式是 $c^n\det\mathbf{B} = (\det\mathbf{A})^n(\det\mathbf{B})^1$，一秒验对！

#### 推论 18.1（Kronecker 和与矩阵指数恒等式）
设 $\mathbf{A} \in \mathbb{C}^{m \times m},\; \mathbf{B} \in \mathbb{C}^{n \times n}$。定义它们的 **Kronecker 和（Kronecker Sum）**为：
$$\mathbf{A} \oplus \mathbf{B} := \mathbf{A} \otimes \mathbf{I}_n + \mathbf{I}_m \otimes \mathbf{B} \in \mathbb{C}^{(mn)\times(mn)}$$
*(注：语境明确时 $\oplus$ 用于矩阵指 Kronecker 和，而非 Ch 10 的子空间直和。)* 则：
1. **谱为两两之和**：$\mathbf{A}\oplus\mathbf{B}$ 的全部 $mn$ 个特征值（计重数）恰好是 $\{\lambda_i(\mathbf{A}) + \mu_j(\mathbf{B}) : 1\le i\le m,\; 1\le j\le n\}$；
2. **矩阵指数分裂律**：
   $$e^{\mathbf{A} \oplus \mathbf{B}} = e^{\mathbf{A}} \otimes e^{\mathbf{B}} \tag{18.7}$$

**【无跳步证明】**
1. 套用上文同一组 Schur 酉阵 $\mathbf{U}\otimes\mathbf{V}$ 做酉相似变换，由混合乘积性质（18.5）：
   $$(\mathbf{U}\otimes\mathbf{V})^*(\mathbf{A}\oplus\mathbf{B})(\mathbf{U}\otimes\mathbf{V}) = \mathbf{T}_A\otimes\mathbf{I}_n + \mathbf{I}_m\otimes\mathbf{T}_B$$
   两项皆为上三角阵，其和仍为上三角阵，主对角元正是全部 $\lambda_i(\mathbf{A})+\mu_j(\mathbf{B})$！
2. 检验两项的可交换性：由（18.5），
   $$(\mathbf{A}\otimes\mathbf{I}_n)(\mathbf{I}_m\otimes\mathbf{B}) = \mathbf{A}\otimes\mathbf{B} = (\mathbf{I}_m\otimes\mathbf{B})(\mathbf{A}\otimes\mathbf{I}_n)$$
   二者严格可交换！于是调用 **Ch 15 矩阵指数可交换加法律**，并利用 $(\mathbf{A}\otimes\mathbf{I}_n)^k = \mathbf{A}^k\otimes\mathbf{I}_n$ 与 $(\mathbf{I}_m\otimes\mathbf{B})^k = \mathbf{I}_m\otimes\mathbf{B}^k$（级数逐项合并）：
   $$e^{\mathbf{A}\oplus\mathbf{B}} = e^{\mathbf{A}\otimes\mathbf{I}_n}\,e^{\mathbf{I}_m\otimes\mathbf{B}} = \left(\sum_{k=0}^\infty \frac{\mathbf{A}^k}{k!}\otimes\mathbf{I}_n\right)\!\left(\mathbf{I}_m\otimes\sum_{\ell=0}^\infty \frac{\mathbf{B}^\ell}{\ell!}\right) = (e^{\mathbf{A}}\otimes\mathbf{I}_n)(\mathbf{I}_m\otimes e^{\mathbf{B}}) = e^{\mathbf{A}}\otimes e^{\mathbf{B}}$$
   完美闭环！$\blacksquare$

---

#### 定理 18.3（血脉打通：Hadamard 积 = Kronecker 积的主子阵 + 特征值双边夹逼！）
构造**列选择矩阵（Selection Matrix）** $\mathbf{J}_m \in \mathbb{R}^{m^2 \times m}$，其第 $i$ 列定义为标准基向量的 Kronecker 积 $\mathbf{e}_i \otimes \mathbf{e}_i$（$i = 1, \dots, m$）。显然 $\mathbf{J}_m^\top \mathbf{J}_m = \mathbf{I}_m$（列标准正交！）。则：
1. 对任意同形矩阵 $\mathbf{A}, \mathbf{B} \in \mathbb{F}^{m \times n}$，有精确的主子阵提取公式：
   $$\mathbf{A} \odot \mathbf{B} = \mathbf{J}_m^\top (\mathbf{A} \otimes \mathbf{B}) \mathbf{J}_n \tag{18.8}$$
2. **Schur 乘积定理（路线二：3 行秒证！）与特征值双边夹逼**：若 $\mathbf{A}, \mathbf{B} \in \mathbb{S}_+^n$（半正定），则 $\mathbf{A}\odot\mathbf{B}$ 的全部特征值必被严丝合缝夹在走廊中：
   $$\lambda_{\min}(\mathbf{A})\,\lambda_{\min}(\mathbf{B}) \;\le\; \lambda_k(\mathbf{A}\odot\mathbf{B}) \;\le\; \lambda_{\max}(\mathbf{A})\,\lambda_{\max}(\mathbf{B}), \qquad \forall\, k = 1, \dots, n \tag{18.9}$$
   特别地，若 $\mathbf{A}, \mathbf{B} \succ \mathbf{O}$，则 $\lambda_{\min}(\mathbf{A}\odot\mathbf{B}) \ge \lambda_{\min}(\mathbf{A})\lambda_{\min}(\mathbf{B}) > 0$，立即再证 $\mathbf{A}\odot\mathbf{B} \succ \mathbf{O}$！

**【无跳步证明】**
1. 计算式（18.8）右侧第 $(i, j)$ 元（利用混合乘积性质（18.5））：
   $$\big(\mathbf{J}_m^\top(\mathbf{A}\otimes\mathbf{B})\mathbf{J}_n\big)_{ij} = (\mathbf{e}_i\otimes\mathbf{e}_i)^\top(\mathbf{A}\otimes\mathbf{B})(\mathbf{e}_j\otimes\mathbf{e}_j) = (\mathbf{e}_i^\top\mathbf{A}\mathbf{e}_j)\otimes(\mathbf{e}_i^\top\mathbf{B}\mathbf{e}_j) = a_{ij}\,b_{ij} = (\mathbf{A}\odot\mathbf{B})_{ij}$$
   式（18.8）成立！
2. 当 $\mathbf{A}, \mathbf{B} \in \mathbb{S}_+^n$ 时，$\mathbf{A}\otimes\mathbf{B} \in \mathbb{S}_+^{n^2}$，由定理 18.2（6）知其最小/最大特征值正是 $\lambda_{\min}(\mathbf{A})\lambda_{\min}(\mathbf{B})$ 与 $\lambda_{\max}(\mathbf{A})\lambda_{\max}(\mathbf{B})$。对任意单位向量 $\mathbf{x} \in \mathbb{R}^n$（$\|\mathbf{x}\|_2=1$），令 $\mathbf{y} := \mathbf{J}_n\mathbf{x} \in \mathbb{R}^{n^2}$，则 $\|\mathbf{y}\|_2^2 = \mathbf{x}^\top\mathbf{J}_n^\top\mathbf{J}_n\mathbf{x} = \mathbf{x}^\top\mathbf{I}_n\mathbf{x} = 1$（仍是单位向量！）。于是套用 **Ch 16 Rayleigh-Ritz 极值定理**：
   $$\lambda_{\min}(\mathbf{A})\lambda_{\min}(\mathbf{B}) = \lambda_{\min}(\mathbf{A}\otimes\mathbf{B}) \le \mathbf{y}^\top(\mathbf{A}\otimes\mathbf{B})\mathbf{y} = \mathbf{x}^\top(\mathbf{A}\odot\mathbf{B})\mathbf{x} \le \lambda_{\max}(\mathbf{A}\otimes\mathbf{B}) = \lambda_{\max}(\mathbf{A})\lambda_{\max}(\mathbf{B})$$
   取 $\mathbf{x}$ 为 $\mathbf{A}\odot\mathbf{B}$ 的任意单位特征向量即证式（18.9）！$\blacksquare$

---

#### 定义 18.3 与定理 18.4（向量化算子 $\mathrm{vec}$ 与 Roth 恒等式）
对矩阵 $\mathbf{X} = [\mathbf{x}_1, \mathbf{x}_2, \dots, \mathbf{x}_n] \in \mathbb{F}^{m \times n}$，定义**按列拉直的向量化算子（Vectorization Operator）** $\mathrm{vec}: \mathbb{F}^{m\times n} \to \mathbb{F}^{mn}$：
$$\mathrm{vec}(\mathbf{X}) := \begin{bmatrix} \mathbf{x}_1 \\ \mathbf{x}_2 \\ \vdots \\ \mathbf{x}_n \end{bmatrix} = \sum_{j=1}^n \mathbf{e}_j \otimes \mathbf{x}_j \in \mathbb{F}^{mn}$$
（显然 $\mathrm{vec}$ 是线性双射，且保 Frobenius 内积：$\langle \mathbf{A}, \mathbf{B}\rangle_F = \mathrm{tr}(\mathbf{A}^\top\mathbf{B}) = \mathrm{vec}(\mathbf{A})^\top\mathrm{vec}(\mathbf{B})$！）

**定理 18.4（Roth 向量化恒等式，Roth's Column Lemma）**：对任意相容矩阵 $\mathbf{A} \in \mathbb{F}^{p\times m},\; \mathbf{X} \in \mathbb{F}^{m\times n},\; \mathbf{B} \in \mathbb{F}^{n\times q}$，恒有：
$$\mathrm{vec}(\mathbf{A}\mathbf{X}\mathbf{B}) = (\mathbf{B}^\top \otimes \mathbf{A})\,\mathrm{vec}(\mathbf{X}) \tag{18.10}$$

> ⚠️ **复矩阵致命细节**：即便 $\mathbf{A}, \mathbf{X}, \mathbf{B}$ 为复矩阵，式（18.10）右侧依然是**不带共轭的普通转置 $\mathbf{B}^\top$**，绝不是共轭转置 $\mathbf{B}^*$！（因为乘积 $\mathbf{AXB}$ 中从未对 $\mathbf{B}$ 的元素取过复共轭！）

**【零跳步证明】**
- **第一步（先证单个秩-1 外积 $\mathrm{vec}(\mathbf{u}\mathbf{v}^\top) = \mathbf{v}\otimes\mathbf{u}$）**：对任意 $\mathbf{u}\in\mathbb{F}^m,\; \mathbf{v}=(v_1,\dots,v_n)^\top\in\mathbb{F}^n$，矩阵 $\mathbf{u}\mathbf{v}^\top = [v_1\mathbf{u},\; v_2\mathbf{u},\; \dots,\; v_n\mathbf{u}]$。将其按列垂直堆叠，正是 $\begin{bmatrix} v_1\mathbf{u} \\ \vdots \\ v_n\mathbf{u} \end{bmatrix} = \mathbf{v}\otimes\mathbf{u}$！
- **第二步（按列展开 $\mathbf{X}$ 并直接套用混合乘积性质）**：将 $\mathbf{X} = [\mathbf{x}_1,\dots,\mathbf{x}_n] = \sum_{j=1}^n \mathbf{x}_j \mathbf{e}_j^\top$（其中 $\mathbf{e}_j \in \mathbb{F}^n$），代入 $\mathbf{AXB}$：
  $$\mathbf{AXB} = \sum_{j=1}^n (\mathbf{A}\mathbf{x}_j)(\mathbf{e}_j^\top \mathbf{B}) = \sum_{j=1}^n (\mathbf{A}\mathbf{x}_j)(\mathbf{B}^\top\mathbf{e}_j)^\top$$
  两侧同时取线性的 $\mathrm{vec}$ 算子，并调用第一步的秩-1 公式与混合乘积性质（18.5）：
  $$\mathrm{vec}(\mathbf{AXB}) = \sum_{j=1}^n \mathrm{vec}\!\left((\mathbf{A}\mathbf{x}_j)(\mathbf{B}^\top\mathbf{e}_j)^\top\right) = \sum_{j=1}^n (\mathbf{B}^\top\mathbf{e}_j) \otimes (\mathbf{A}\mathbf{x}_j) = \sum_{j=1}^n (\mathbf{B}^\top \otimes \mathbf{A})(\mathbf{e}_j \otimes \mathbf{x}_j) = (\mathbf{B}^\top \otimes \mathbf{A})\,\mathrm{vec}(\mathbf{X})$$
  严丝合缝！$\blacksquare$

#### 推论 18.2（Sylvester 方程与 Lyapunov 方程唯一解充要定理）
考虑未知矩阵 $\mathbf{X} \in \mathbb{C}^{m\times n}$ 的 **Sylvester 线性矩阵方程**：
$$\mathbf{A}\mathbf{X} + \mathbf{X}\mathbf{B} = \mathbf{C} \qquad (\mathbf{A}\in\mathbb{C}^{m\times m},\; \mathbf{B}\in\mathbb{C}^{n\times n},\; \mathbf{C}\in\mathbb{C}^{m\times n}) \tag{18.11}$$
对该方程两侧取 $\mathrm{vec}$，利用 Roth 恒等式（18.10）（把 $\mathbf{AX}$ 写作 $\mathbf{AX}\mathbf{I}_n$，把 $\mathbf{XB}$ 写作 $\mathbf{I}_m\mathbf{XB}$）即得完全等价的 $mn$ 维标准线性方程组：
$$\underbrace{\big(\mathbf{I}_n \otimes \mathbf{A} + \mathbf{B}^\top \otimes \mathbf{I}_m\big)}_{\text{记作 }\mathbf{M} \;=\; \mathbf{B}^\top \oplus \mathbf{A}}\,\mathrm{vec}(\mathbf{X}) = \mathrm{vec}(\mathbf{C}) \tag{18.12}$$
由推论 18.1 及 $\mathbf{B}^\top$ 与 $\mathbf{B}$ 同谱（Ch 13 $\det(\lambda\mathbf{I}-\mathbf{B}^\top)=\det(\lambda\mathbf{I}-\mathbf{B})$），系数矩阵 $\mathbf{M}$ 的全部 $mn$ 个特征值恰好为 $\{\lambda_i(\mathbf{A}) + \mu_j(\mathbf{B})\}$！因此：
> **Sylvester 方程（18.11）对任意右端阵 $\mathbf{C}$ 存在唯一解 $\mathbf{X}$，当且仅当 $\mathbf{A}$ 与 $-\mathbf{B}$ 没有公共特征值，即 $\lambda_i(\mathbf{A}) + \mu_j(\mathbf{B}) \neq 0$（$\forall\, i, j$）！**

特别地，当 $\mathbf{B} = \mathbf{A}^\top$ 时化为动力系统稳定性核心的 **连续时间 Lyapunov 方程** $\mathbf{A}^\top\mathbf{X} + \mathbf{X}\mathbf{A} = -\mathbf{Q}$（将在 Ch 25 深度大放异彩）：只要 $\mathbf{A}$ 的所有特征值实部严格小于 $0$（Hurwitz 稳定），就有 $\mathrm{Re}(\lambda_i+\lambda_j) < 0 \implies \lambda_i+\lambda_j\neq 0$，保证唯一解必存在！

---

### 4.3 Khatri-Rao 积（按列 Kronecker 积）

在解耦带对角阵夹心的矩阵方程与后文 CP 张量分解中，我们需要一种介于 Hadamard 积与 Kronecker 积之间的“混血乘积”——**Khatri-Rao 积**。

#### 定义 18.4（按列 Khatri-Rao 积，Column-wise Khatri-Rao Product）
设两个**列数相同**的矩阵 $\mathbf{A} = [\mathbf{a}_1, \dots, \mathbf{a}_r] \in \mathbb{F}^{m \times r}$ 与 $\mathbf{B} = [\mathbf{b}_1, \dots, \mathbf{b}_r] \in \mathbb{F}^{p \times r}$。它们的 **Khatri-Rao 积**（本书记作 $\mathbf{A} \diamond \mathbf{B} \in \mathbb{F}^{(mp) \times r}$，以与 Hadamard 积 $\odot$ 彻底区分）定义为对应列逐一做 Kronecker 积：
$$\mathbf{A} \diamond \mathbf{B} := \begin{bmatrix} \mathbf{a}_1 \otimes \mathbf{b}_1 & \mathbf{a}_2 \otimes \mathbf{b}_2 & \cdots & \mathbf{a}_r \otimes \mathbf{b}_r \end{bmatrix} \in \mathbb{F}^{(mp)\times r} \tag{18.13}$$
*(注：当 $r=1$ 即两列向量时，Khatri-Rao 积退化为普通的 Kronecker 积 $\mathbf{a}\otimes\mathbf{b}$；此外，也有文献研究“按行 Kronecker 积 / Face-splitting 积” $\mathbf{A}\bullet\mathbf{B} := (\mathbf{A}^\top\diamond\mathbf{B}^\top)^\top$。)*

#### 定理 18.5（Khatri-Rao 积的三大黄金恒等式）
设 $\mathbf{A} \in \mathbb{F}^{m\times r},\; \mathbf{B} \in \mathbb{F}^{p\times r}$，$\mathbf{d} = (d_1,\dots,d_r)^\top \in \mathbb{F}^r$，且 $\mathbf{C} \in \mathbb{F}^{s\times m},\; \mathbf{E} \in \mathbb{F}^{t\times p}$。则：
1. **对角夹心向量化恒等式**：
   $$\mathrm{vec}\!\left(\mathbf{A}\,\mathrm{diag}(\mathbf{d})\,\mathbf{B}^\top\right) = (\mathbf{B} \diamond \mathbf{A})\,\mathbf{d} \tag{18.14}$$
2. **与 Kronecker 积的混合乘积律**：
   $$(\mathbf{C} \otimes \mathbf{E})(\mathbf{A} \diamond \mathbf{B}) = (\mathbf{CA}) \diamond (\mathbf{EB}) \tag{18.15}$$
3. **Gram 矩阵奇迹坍缩为 Hadamard 积（CP 分解最小二乘的核心加速器！）**：
   $$(\mathbf{A} \diamond \mathbf{B})^*(\mathbf{A} \diamond \mathbf{B}) = (\mathbf{A}^*\mathbf{A}) \odot (\mathbf{B}^*\mathbf{B}) \in \mathbb{F}^{r\times r} \tag{18.16}$$
   由此立得 **Khatri-Rao 伪逆闭式**（避免显式构造 $(mp)\times(mp)$ 巨型矩阵！）：
   $$(\mathbf{A} \diamond \mathbf{B})^+ = \Big((\mathbf{A}^*\mathbf{A}) \odot (\mathbf{B}^*\mathbf{B})\Big)^+\,(\mathbf{A} \diamond \mathbf{B})^* \tag{18.17}$$

**【零跳步证明】**
- **证（1）**：按秩-1 外积展开 $\mathbf{A}\,\mathrm{diag}(\mathbf{d})\,\mathbf{B}^\top = \sum_{k=1}^r d_k\,\mathbf{a}_k \mathbf{b}_k^\top$。两侧取 $\mathrm{vec}$，调用定理 18.4 第一步 $\mathrm{vec}(\mathbf{a}_k\mathbf{b}_k^\top) = \mathbf{b}_k\otimes\mathbf{a}_k$：
  $$\mathrm{vec}\!\left(\mathbf{A}\,\mathrm{diag}(\mathbf{d})\,\mathbf{B}^\top\right) = \sum_{k=1}^r d_k\,(\mathbf{b}_k\otimes\mathbf{a}_k) = [\mathbf{b}_1\otimes\mathbf{a}_1,\dots,\mathbf{b}_r\otimes\mathbf{a}_r]\mathbf{d} = (\mathbf{B}\diamond\mathbf{A})\mathbf{d}$$
- **证（2）**：取等式（18.15）左侧的第 $k$ 列，直接应用混合乘积性质（18.5）：
  $$(\mathbf{C}\otimes\mathbf{E})(\mathbf{a}_k\otimes\mathbf{b}_k) = (\mathbf{C}\mathbf{a}_k)\otimes(\mathbf{E}\mathbf{b}_k) = \big((\mathbf{CA})\diamond(\mathbf{EB})\big)_{:,k}$$
- **证（3）**：计算 $(\mathbf{A}\diamond\mathbf{B})^*(\mathbf{A}\diamond\mathbf{B})$ 的第 $(i, j)$ 个标量元素，再次调用混合乘积性质（18.5）：
  $$\big((\mathbf{A}\diamond\mathbf{B})^*(\mathbf{A}\diamond\mathbf{B})\big)_{ij} = (\mathbf{a}_i\otimes\mathbf{b}_i)^*(\mathbf{a}_j\otimes\mathbf{b}_j) = (\mathbf{a}_i^*\mathbf{a}_j)\otimes(\mathbf{b}_i^*\mathbf{b}_j) = (\mathbf{A}^*\mathbf{A})_{ij}(\mathbf{B}^*\mathbf{B})_{ij} = \big((\mathbf{A}^*\mathbf{A})\odot(\mathbf{B}^*\mathbf{B})\big)_{ij}$$
  至于伪逆式（18.17），只需记住对任意矩阵 $\mathbf{M}$ 均有广义恒等式 $\mathbf{M}^+ = (\mathbf{M}^*\mathbf{M})^+\mathbf{M}^*$（利用 SVD $\mathbf{M}=\mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^*$ 立刻验证：$(\mathbf{V}\boldsymbol{\Sigma}^\top\boldsymbol{\Sigma}\mathbf{V}^*)^+\mathbf{V}\boldsymbol{\Sigma}^\top\mathbf{U}^* = \mathbf{V}(\boldsymbol{\Sigma}^\top\boldsymbol{\Sigma})^+\boldsymbol{\Sigma}^\top\mathbf{U}^* = \mathbf{V}\boldsymbol{\Sigma}^+\mathbf{U}^* = \mathbf{M}^+$！），令 $\mathbf{M}=\mathbf{A}\diamond\mathbf{B}$ 并代入（18.16）即刻完工！$\blacksquare$

---

### 4.4 多重线性映射、张量积空间与张量的本质

现在，我们从“矩阵的特殊乘法”正式跃迁到更广阔的天地：**多重线性代数（Multilinear Algebra）**。

#### 定义 18.5（$N$-重线性映射，Multilinear Map）
设 $V_1, V_2, \dots, V_N$ 与 $W$ 均为数域 $\mathbb{F}$ 上的向量空间。映射 $T: V_1 \times V_2 \times \cdots \times V_N \to W$ 称为 **$N$-重线性映射（$N$-Multilinear Map）**，如果固定其余 $N-1$ 个槽位后，它对每一个第 $k$ 个槽位都是线性映射：即对任意 $k \in \{1,\dots,N\}$、$\alpha,\beta \in \mathbb{F}$ 及 $\mathbf{v}_k, \mathbf{v}_k' \in V_k$，恒有：
$$T(\mathbf{v}_1, \dots, \alpha\mathbf{v}_k + \beta\mathbf{v}_k', \dots, \mathbf{v}_N) = \alpha\,T(\mathbf{v}_1, \dots, \mathbf{v}_k, \dots, \mathbf{v}_N) + \beta\,T(\mathbf{v}_1, \dots, \mathbf{v}_k', \dots, \mathbf{v}_N)$$
所有此类 $N$-重线性映射构成向量空间，记作 $\mathcal{L}(V_1, \dots, V_N;\, W)$。
- $N = 1$：普通线性映射；
- $N = 2,\; W = \mathbb{F}$：**双线性型（Bilinear Form）**，如内积 $\langle \mathbf{u}, \mathbf{v}\rangle = \mathbf{u}^\top\mathbf{A}\mathbf{v}$；
- $N = n,\; V_1=\cdots=V_n=\mathbb{F}^n,\; W=\mathbb{F}$：Ch 13 的**行列式 $\det(\mathbf{a}_1, \dots, \mathbf{a}_n)$** 正是典范的交替 $n$-重线性映射！

> ⚠️ **极易混淆的概念辨析**：$N$-重线性映射**绝不是**笛卡尔积直和空间 $V_1 \oplus \cdots \oplus V_N$ 上的线性映射！
> 反例：最简单的双线性映射 $B(x, y) = xy$，满足 $B(2x, 2y) = 4xy \neq 2\,B(x, y)$！在线性代数里，输入整体放大 $2$ 倍输出只放大 $2$ 倍；而在 $N$-重线性代数里，每个槽位各自放大 $2$ 倍，输出会放大 $2^N$ 倍！

那么，有没有办法把麻烦的“$N$-重线性映射”重新变回我们驾轻就熟的“普通单线性映射”呢？答案正是现代数学最优雅的构造之一——**张量积空间**！

#### 定义 18.6（张量积空间与泛性质，Tensor Product Space & Universal Property）
给定有限维向量空间 $V_1, \dots, V_N$，存在一个向量空间 $V_1 \otimes \cdots \otimes V_N$ 以及一个典范 $N$-重线性映射 $\otimes: V_1\times\cdots\times V_N \to V_1\otimes\cdots\otimes V_N$（将 $(\mathbf{v}_1,\dots,\mathbf{v}_N)$ 映为**纯张量** $\mathbf{v}_1\otimes\cdots\otimes\mathbf{v}_N$），满足如下**泛性质（Universal Property）**：
> 对任意向量空间 $W$ 和任意 $N$-重线性映射 $T \in \mathcal{L}(V_1,\dots,V_N;\, W)$，**存在唯一**的普通线性映射 $\widetilde{T}: V_1\otimes\cdots\otimes V_N \to W$，使得对一切 $\mathbf{v}_k \in V_k$ 都有：
> $$\widetilde{T}(\mathbf{v}_1 \otimes \cdots \otimes \mathbf{v}_N) = T(\mathbf{v}_1, \dots, \mathbf{v}_N)$$

**有限维空间下的具体构造与维数定理**：
设 $V_k$ 的一组有序基为 $\{\mathbf{e}_1^{(k)}, \dots, \mathbf{e}_{I_k}^{(k)}\}$（$\dim V_k = I_k$）。则所有形式积：
$$\left\{\mathbf{e}_{i_1}^{(1)} \otimes \mathbf{e}_{i_2}^{(2)} \otimes \cdots \otimes \mathbf{e}_{i_N}^{(N)} \;\middle|\; 1 \le i_1 \le I_1,\; \dots,\; 1 \le i_N \le I_N\right\}$$
构成张量积空间 $V_1\otimes\cdots\otimes V_N$ 的一组基！从而维数满足**乘法公式**（与 Ch 10 直和的加法公式 $\dim(U\oplus V)=\dim U+\dim V$ 形成鲜明对照！）：
$$\dim(V_1 \otimes V_2 \otimes \cdots \otimes V_N) = \prod_{k=1}^N \dim V_k = I_1 I_2 \cdots I_N \tag{18.18}$$

#### 张量的两种等价面孔（坐标无关本体 vs $N$ 阶数组）
利用 Ch 11 对偶空间，有限维下存在典范同构 $\mathcal{L}(V_1,\dots,V_N;\,\mathbb{R}) \cong V_1^* \otimes \cdots \otimes V_N^*$：
- **抽象本体**：张量 $\mathcal{T}$ 是张量积空间 $V_1 \otimes \cdots \otimes V_N$（或对偶张量积空间）中的一个元素；
- **坐标数组**：一旦给每个空间选定基底，任意张量 $\mathcal{T}$ 可唯一展开为基张量的线性组合：
  $$\mathcal{T} = \sum_{i_1=1}^{I_1}\cdots\sum_{i_N=1}^{I_N} t_{i_1 i_2 \cdots i_N}\;\mathbf{e}_{i_1}^{(1)} \otimes \mathbf{e}_{i_2}^{(2)} \otimes \cdots \otimes \mathbf{e}_{i_N}^{(N)}$$
  这 $I_1 I_2 \cdots I_N$ 个坐标系数 $t_{i_1\cdots i_N}$ 排成一个 $N$ 维数组（记作 $\mathcal{T} \in \mathbb{R}^{I_1 \times I_2 \times \cdots \times I_N}$），称 $N$ 为张量的**阶数（Order / Mode Count）**：$0$ 阶是标量，$1$ 阶是向量，$2$ 阶是矩阵，$N \ge 3$ 为高阶张量！
- **纯张量（外积，Outer Product）**：本书对数组版纯张量记为 $\mathbf{u}^{(1)} \circ \mathbf{u}^{(2)} \circ \cdots \circ \mathbf{u}^{(N)} \in \mathbb{R}^{I_1\times\cdots\times I_N}$，其坐标正是各向量对应分量的乘积：
  $$\big(\mathbf{u}^{(1)} \circ \mathbf{u}^{(2)} \circ \cdots \circ \mathbf{u}^{(N)}\big)_{i_1 i_2 \cdots i_N} := u^{(1)}_{i_1}\,u^{(2)}_{i_2}\cdots u^{(N)}_{i_N} \tag{18.19}$$
  *(注意区别：$\mathbf{u}\circ\mathbf{v} = \mathbf{u}\mathbf{v}^\top \in \mathbb{R}^{m\times n}$ 是 $2$ 阶矩阵外积，而 $\mathbf{u}\otimes\mathbf{v} \in \mathbb{R}^{mn}$ 是按列拉直的一维长向量！二者仅差一个 $\mathrm{vec}$ 展平！)*

> ⚠️ **极易踩空的误区（不是所有张量都是纯张量！）**：
> 张量积空间 $U\otimes V$ 是由所有纯张量 $\mathbf{u}\otimes\mathbf{v}$ **张成的线性空间**，而非纯张量的集合本身！
> **反证法严证**：在 $\mathbb{R}^2\otimes\mathbb{R}^2$ 中考虑元素 $\mathcal{T} = \mathbf{e}_1\otimes\mathbf{e}_1 + \mathbf{e}_2\otimes\mathbf{e}_2$（对应单位矩阵 $\mathbf{I}_2$）。假设它能写成单个纯张量 $\mathbf{u}\otimes\mathbf{v}$（$\mathbf{u}=(u_1,u_2)^\top,\; \mathbf{v}=(v_1,v_2)^\top$），比较 4 个坐标得 $u_1v_1=1,\; u_2v_2=1,\; u_1v_2=0,\; u_2v_1=0$。由前两式知 $u_1,v_1,u_2,v_2$ 全非零，但这与 $u_1v_2=0$ 彻底矛盾！故绝大多数张量必须是**多个纯张量的和**！

*(基变换预告：在 $\mathbb{R}^{I_1\times\cdots\times I_N}$ 中，若各模式基底按 $\mathbf{P}^{(n)}$ 变换，张量数组将通过后文 4.5 节的“全模式乘积” $\mathcal{T}' = \mathcal{T}\times_1(\mathbf{P}^{(1)})^{-1}\cdots\times_N(\mathbf{P}^{(N)})^{-1}$ 同步变换——这正是 Ch 56 微分几何中协变/逆变张量变换律的有限维线性原型！)*

---

### 4.5 爱因斯坦求和约定、张量缩并、模式展开与 $n$-模乘积

手写四重、五重 $\sum$ 符号既丑陋又极易出错。物理学家爱因斯坦在广义相对论中发明了一套极其凝练的速记法则，如今已全面统治数学、物理与科学计算论文（也是 `np.einsum` 的理论蓝本）。

#### 定义 18.7（爱因斯坦求和约定，Einstein Summation Convention）
在一个单项表达式中（在欧氏标准正交基下暂不区分上下标，待 Ch 56 黎曼几何再严格区分上逆变、下协变）：
1. **哑指标（Dummy Index / Bound Index）**：凡在**同一项中成对出现两次**的下标，**默认对该下标在其全部取值范围内求和**，省略 $\sum$ 符号；哑指标改名不影响结果（如 $a_{ij}b_{jk} = a_{im}b_{mk}$）；
2. **自由指标（Free Index）**：在每一项中**只出现一次**的下标不求和，决定了结果张量的阶数与形状，且等式左右两边的自由指标集合必须**完全一致**；
3. **三条铁律**：任何同一项中，同一个指标**绝不允许出现 $3$ 次或以上**（除非显式写明 $\sum$ 或如 `einsum` 显式指明输出指标，例如 Hadamard 积 $C_{ij}=A_{ij}B_{ij}$ 在严格爱因斯坦约定下**不适用**自动求和！）。

| 经典运算 | 标准矩阵/求和写法 | 爱因斯坦求和速记 | `np.einsum` 写法 |
| :--- | :--- | :--- | :--- |
| 向量内积 | $\mathbf{u}^\top\mathbf{v} = \sum_i u_i v_i$ | $u_i v_i$ | `"i,i->"` |
| 矩阵乘法 | $(\mathbf{AB})_{ik} = \sum_j A_{ij}B_{jk}$ | $A_{ij}B_{jk}$ | `"ij,jk->ik"` |
| 矩阵迹 | $\mathrm{tr}(\mathbf{A}) = \sum_i A_{ii}$ | $A_{ii}$ | `"ii->"` |
| Frobenius 内积 | $\mathrm{tr}(\mathbf{A}^\top\mathbf{B}) = \sum_{i,j} A_{ij}B_{ij}$ | $A_{ij}B_{ij}$ | `"ij,ij->"` |
| 双线性型 | $\mathbf{x}^\top\mathbf{A}\mathbf{y} = \sum_{i,j} x_i A_{ij} y_j$ | $x_i A_{ij} y_j$ | `"i,ij,j->"` |
| 秩-1 三阶外积 | $(\mathbf{a}\circ\mathbf{b}\circ\mathbf{c})_{ijk} = a_i b_j c_k$ | $a_i b_j c_k$ | `"i,j,k->ijk"` |
| **张量缩并（Contraction）** | $\mathcal{C}_{i\ell} = \sum_{j,k}\mathcal{A}_{ijk}\mathcal{B}_{jk\ell}$ | $\mathcal{A}_{ijk}\mathcal{B}_{jk\ell}$ | `"ijk,jkl->il"` |

- **张量缩并（Tensor Contraction）**：将两个（或单个）张量中尺寸相同的一对（或多对）指标配对相乘并求和，每缩并一对指标，总阶数减少 $2$！矩阵乘法就是“两个 $2$ 阶张量缩并 $1$ 对指标得到 $2+2-2=2$ 阶张量”；求迹就是“单个 $2$ 阶张量自缩并得到 $0$ 阶标量”！
- **张量内积与 Frobenius 范数**：对同形状实张量 $\mathcal{A}, \mathcal{B} \in \mathbb{R}^{I_1\times\cdots\times I_N}$，定义：
  $$\langle \mathcal{A}, \mathcal{B}\rangle := \sum_{i_1=1}^{I_1}\cdots\sum_{i_N=1}^{I_N} a_{i_1\cdots i_N}\,b_{i_1\cdots i_N}, \qquad \|\mathcal{A}\|_F := \sqrt{\langle \mathcal{A}, \mathcal{A}\rangle}$$

#### 定义 18.8（纤维、切片与模式-$n$ 展开 $\mathbf{T}_{(n)}$）
对三阶张量 $\mathcal{T}\in\mathbb{R}^{I_1\times I_2\times I_3}$：
- **纤维（Fiber）**：固定除一个指标外的其余所有指标得到的列向量——模式-1 纤维（列纤维）$\mathcal{T}_{:jk}$、模式-2 纤维（行纤维）$\mathcal{T}_{i:k}$、模式-3 纤维（管纤维）$\mathcal{T}_{ij:}$；
- **切片（Slice）**：固定一个指标得到的二维矩阵——水平切片 $\mathcal{T}_{i::}$、侧面切片 $\mathcal{T}_{:j:}$、正面切片 $\mathcal{T}_{::k}$。

**模式-$n$ 展开（Mode-$n$ Unfolding / Matricization，记作 $\mathbf{T}_{(n)}$）**：
将 $N$ 阶张量 $\mathcal{T} \in \mathbb{R}^{I_1\times\cdots\times I_N}$ 的所有模式-$n$ 纤维作为列排成一个二维矩阵 $\mathbf{T}_{(n)} \in \mathbb{R}^{I_n \times \left(\prod_{k\neq n} I_k\right)}$。遵从 **Kolda-Bader（2009）标准列序**（与 `vec` 按列拉直及 Fortran 列优先完全一致！），张量元素 $\mathcal{T}_{i_1\cdots i_N}$ 映射到矩阵 $\mathbf{T}_{(n)}$ 的第 $(i_n,\; j)$ 位置，其中列号 $j$ 为：
$$j = 1 + \sum_{\substack{k=1 \\ k \neq n}}^N (i_k - 1)\,J_k, \qquad J_k := \prod_{\substack{m=1 \\ m \neq n}}^{k-1} I_m \tag{18.20}$$
（空乘积约定为 $1$！即越靠前的模式下标变化得越快！例如对三阶张量 $I_1\times I_2\times I_3$，$\mathbf{T}_{(1)}$ 把正面切片 $\mathbf{T}_{::1}, \mathbf{T}_{::2}, \dots, \mathbf{T}_{::I_3}$ 从左到右依次并排拼接成 $I_1 \times (I_2 I_3)$ 大矩阵！）
显然，展开只是重新排列元素，严格保范数与内积：$\|\mathbf{T}_{(n)}\|_F = \|\mathcal{T}\|_F$！

#### 定义 18.9 与定理 18.6（模式-$n$ 乘积 $\mathcal{T}\times_n \mathbf{U}$ 及 Kronecker 闭环定理）
设 $\mathcal{T} \in \mathbb{R}^{I_1\times\cdots\times I_N}$ 与矩阵 $\mathbf{U} \in \mathbb{R}^{J \times I_n}$。它们的**模式-$n$ 乘积（Mode-$n$ Product）**记作 $\mathcal{Y} = \mathcal{T} \times_n \mathbf{U} \in \mathbb{R}^{I_1\times\cdots\times I_{n-1}\times J \times I_{n+1}\times\cdots\times I_N}$，元素级定义为沿第 $n$ 轴与 $\mathbf{U}$ 的列做张量缩并：
$$(\mathcal{T} \times_n \mathbf{U})_{i_1\cdots i_{n-1}\, j\, i_{n+1}\cdots i_N} := \sum_{i_n=1}^{I_n} \mathcal{T}_{i_1\cdots i_N}\,U_{j,\, i_n} \tag{18.21}$$
直白地说：**把张量 $\mathcal{T}$ 的每一根模式-$n$ 纤维都左乘矩阵 $\mathbf{U}$！**

**定理 18.6（模式-$n$ 乘积的四大核心定律）**：
1. **矩阵化等价律**：$\mathcal{Y} = \mathcal{T} \times_n \mathbf{U} \iff \mathbf{Y}_{(n)} = \mathbf{U}\,\mathbf{T}_{(n)}$；
2. **不同模式可交换律**：对任意 $m \neq n$，
   $$(\mathcal{T} \times_m \mathbf{A}) \times_n \mathbf{B} = (\mathcal{T} \times_n \mathbf{B}) \times_m \mathbf{A}$$
3. **同一模式结合律**：对相容矩阵 $\mathbf{A} \in \mathbb{R}^{J\times I_n},\; \mathbf{B} \in \mathbb{R}^{K\times J}$，
   $$(\mathcal{T} \times_n \mathbf{A}) \times_n \mathbf{B} = \mathcal{T} \times_n (\mathbf{BA})$$
4. **全模式乘积的 Kronecker 展开与向量化大闭环**：设 $\mathcal{Y} = \mathcal{G} \times_1 \mathbf{A}^{(1)} \times_2 \mathbf{A}^{(2)} \cdots \times_N \mathbf{A}^{(N)}$（其中 $\mathcal{G} \in \mathbb{R}^{R_1\times\cdots\times R_N},\; \mathbf{A}^{(k)} \in \mathbb{R}^{I_k \times R_k}$），则对任意模式 $n \in \{1,\dots,N\}$ 恒有：
   $$\mathbf{Y}_{(n)} = \mathbf{A}^{(n)}\,\mathbf{G}_{(n)}\,\Big(\mathbf{A}^{(N)} \otimes \cdots \otimes \mathbf{A}^{(n+1)} \otimes \mathbf{A}^{(n-1)} \otimes \cdots \otimes \mathbf{A}^{(1)}\Big)^\top \tag{18.22}$$
   以及全张量按列拉直恒等式：
   $$\mathrm{vec}(\mathcal{Y}) = \big(\mathbf{A}^{(N)} \otimes \mathbf{A}^{(N-1)} \otimes \cdots \otimes \mathbf{A}^{(1)}\big)\,\mathrm{vec}(\mathcal{G}) \tag{18.23}$$

**【零跳步证明】**
- **证（1）**：因 $\mathbf{T}_{(n)}$ 的每一列恰好是一根模式-$n$ 纤维，左乘 $\mathbf{U}$ 就是把每根模式-$n$ 纤维变换为 $\sum_{i_n} U_{j,i_n}\mathcal{T}_{i_1\cdots i_N}$，对应位置索引 $j_{\text{col}}$ 由其余模式 $(i_k)_{k\neq n}$ 决定且完全不变，正是 $\mathbf{Y}_{(n)}$！
- **证（2）**：对 $m \neq n$，展开左侧元素级坐标：
  $$\big((\mathcal{T}\times_m\mathbf{A})\times_n\mathbf{B}\big)_{\dots p \dots q \dots} = \sum_{i_n=1}^{I_n} B_{q,i_n}\left(\sum_{i_m=1}^{I_m} A_{p,i_m}\,\mathcal{T}_{\dots i_m \dots i_n \dots}\right) = \sum_{i_m=1}^{I_m} A_{p,i_m}\left(\sum_{i_n=1}^{I_n} B_{q,i_n}\,\mathcal{T}_{\dots i_m \dots i_n \dots}\right)$$
  （有限双重求和自由换序，Ch 03！），右侧正是 $\big((\mathcal{T}\times_n\mathbf{B})\times_m\mathbf{A}\big)_{\dots p\dots q\dots}$！
- **证（3）**：连续两次套用（1）：$\big((\mathcal{T}\times_n\mathbf{A})\times_n\mathbf{B}\big)_{(n)} = \mathbf{B}(\mathbf{A}\mathbf{T}_{(n)}) = (\mathbf{BA})\mathbf{T}_{(n)} = \big(\mathcal{T}\times_n(\mathbf{BA})\big)_{(n)}$，展开为双射故原张量相等！
- **证（4）**：因线性性，只需对纯基张量 $\mathcal{G} = \mathbf{e}_{r_1}\circ\cdots\circ\mathbf{e}_{r_N}$ 验证！此时 $\mathcal{Y} = \mathbf{a}_{r_1}^{(1)}\circ\cdots\circ\mathbf{a}_{r_N}^{(N)}$（$\mathbf{a}_{r_k}^{(k)}$ 为 $\mathbf{A}^{(k)}$ 第 $r_k$ 列）。按 Kolda-Bader 列序式（18.20）（越靠前模式下标变化越快，恰对应 Kronecker 积最右侧因子！），纯张量按列拉直为：
  $$\mathrm{vec}(\mathcal{Y}) = \mathbf{a}_{r_N}^{(N)} \otimes \cdots \otimes \mathbf{a}_{r_1}^{(1)} = (\mathbf{A}^{(N)}\mathbf{e}_{r_N}) \otimes \cdots \otimes (\mathbf{A}^{(1)}\mathbf{e}_{r_1}) = (\mathbf{A}^{(N)}\otimes\cdots\otimes\mathbf{A}^{(1)})(\mathbf{e}_{r_N}\otimes\cdots\otimes\mathbf{e}_{r_1}) = (\mathbf{A}^{(N)}\otimes\cdots\otimes\mathbf{A}^{(1)})\mathrm{vec}(\mathcal{G})$$
  （倒数第二步反复调用了混合乘积性质（18.5）！）。同理，按模式-$n$ 展开纯张量 $\mathcal{Y}$ 得秩-1 矩阵 $\mathbf{Y}_{(n)} = \mathbf{a}_{r_n}^{(n)}\big(\mathbf{a}_{r_N}^{(N)}\otimes\cdots\otimes\mathbf{a}_{r_{n+1}}^{(n+1)}\otimes\mathbf{a}_{r_{n-1}}^{(n-1)}\otimes\cdots\otimes\mathbf{a}_{r_1}^{(1)}\big)^\top$，对照 $\mathbf{G}_{(n)} = \mathbf{e}_{r_n}(\mathbf{e}_{r_N}\otimes\cdots\otimes\mathbf{e}_{r_1})^\top$ 即刻严证式（18.22）！$\blacksquare$

> 💡 **跨节完美闭环**：当 $N = 2$ 时，二阶张量 $\mathcal{G} = \mathbf{X}$ 满足 $\mathcal{Y} = \mathbf{X}\times_1\mathbf{A}\times_2\mathbf{B}^\top = \mathbf{AXB}$，代入式（18.23）瞬间得到 $\mathrm{vec}(\mathbf{AXB}) = (\mathbf{B}^\top\otimes\mathbf{A})\mathrm{vec}(\mathbf{X})$——**Roth 向量化恒等式正是 $N$ 阶张量全模式乘积在 $N=2$ 时的特例！**

---

### 4.6 高阶张量秩的“反直觉深渊”与两大经典分解（CP 与 Tucker / HOSVD）

对二维矩阵而言，列秩、行秩、非零奇异值个数、最少秩-1 外积和个数——所有“秩”的定义全部奇迹般地合而为一！但在 $N \ge 3$ 阶张量中，**这个伊甸园碎裂了**，分化出了截然不同的两种秩与两大分解体系。

#### 定义 18.10（张量秩 / CP 秩，Tensor Rank）
非零张量 $\mathcal{T} \in \mathbb{F}^{I_1\times\cdots\times I_N}$ 称为**秩-1 张量（Rank-1 Tensor）**，如果它可以写成 $N$ 个非零向量的纯外积 $\mathbf{a}^{(1)}\circ\cdots\circ\mathbf{a}^{(N)}$。
任意张量 $\mathcal{T}$ 的 **CP 秩（Canonical Polyadic Rank / Tensor Rank）**，记作 $\mathrm{rank}_{\mathbb{F}}(\mathcal{T})$，定义为将 $\mathcal{T}$ 写成秩-1 张量之和所需的最少项数 $R$：
$$\mathcal{T} = \sum_{r=1}^R \mathbf{a}_r^{(1)} \circ \mathbf{a}_r^{(2)} \circ \cdots \circ \mathbf{a}_r^{(N)} \tag{18.24}$$
（零张量的秩定义为 $0$。）

#### 高阶张量秩的四大反直觉奇观（矩阵与高阶张量的天堑！）
1. **秩可以超过任一维度**：$m\times n$ 矩阵的秩永远 $\le \min(m, n)$；但 $2\times 2\times 2$ 实张量的最大可能秩竟然高达 **$3 > 2$**！（一般三阶张量上界为 $\min(I_1I_2, I_1I_3, I_2I_3)$。）
2. **实数域秩 $\neq$ 复数域秩**：对任何实矩阵 $\mathbf{A}$，其在 $\mathbb{R}$ 上与在 $\mathbb{C}$ 上的秩永远相等；但对实三阶张量 $\mathcal{T}$，完全可能出现 $\mathrm{rank}_{\mathbb{C}}(\mathcal{T}) < \mathrm{rank}_{\mathbb{R}}(\mathcal{T})$（例如经典的 $2\times 2\times 2$ 旋转切片张量：正面切片为 $\begin{bmatrix}1&0\\0&1\end{bmatrix}$ 与 $\begin{bmatrix}0&1\\-1&0\end{bmatrix}$，在 $\mathbb{R}$ 上秩为 $3$，但在 $\mathbb{C}$ 上可借 $i$ 特征分解为 $2$ 个复秩-1 张量之和，复秩仅为 $2$！）。
3. **计算张量秩是 NP-hard**：矩阵秩用高斯消元 $O(n^3)$ 即可算出；Håstad（1990）证明了判定一般三阶张量的 CP 秩是 **NP-hard** 问题！
4. **最具颠覆性的奇观——边境秩（Border Rank）灾难与最佳低秩逼近不存在！**

#### 定理 18.7（边境秩经典反例：Ch 17 Eckart-Young 定理在高阶 CP 秩下彻底崩溃！）
在 $\mathbb{R}^{2\times 2\times 2}$ 中考虑对称三阶张量：
$$\mathcal{T} := \mathbf{e}_1\circ\mathbf{e}_1\circ\mathbf{e}_2 + \mathbf{e}_1\circ\mathbf{e}_2\circ\mathbf{e}_1 + \mathbf{e}_2\circ\mathbf{e}_1\circ\mathbf{e}_1 \tag{18.25}$$
则以下两个惊人的事实**同时成立**：
1. $\mathcal{T}$ 的精确 CP 秩满足 **$\mathrm{rank}(\mathcal{T}) = 3$**（绝不可能写成 $2$ 个秩-1 张量之和！）；
2. 存在一列**秩至多为 $2$** 的张量序列 $\{\mathcal{T}_k\}_{k=1}^\infty$，使得 $\|\mathcal{T}_k - \mathcal{T}\|_F \to 0$（当 $k \to \infty$）！
由此推论：**在所有秩 $\le 2$ 的张量集合中，逼近 $\mathcal{T}$ 的误差下确界 $\inf_{\mathrm{rank}(\mathcal{X})\le 2}\|\mathcal{T}-\mathcal{X}\|_F = 0$，但此下确界永远无法达到——$\mathcal{T}$ 不存在最佳秩-2 逼近！**

**【零跳步完整证明】**
- **第一部分：反证法严证 $\mathrm{rank}(\mathcal{T}) = 3$**。
  由定义式（18.25）显然 $\mathrm{rank}(\mathcal{T}) \le 3$。写出 $\mathcal{T}$ 的两个正面切片（按第 $3$ 指标 $k=1, 2$ 切开）：
  $$\mathbf{T}_{::1} = \begin{bmatrix} 0 & 1 \\ 1 & 0 \end{bmatrix}, \qquad \mathbf{T}_{::2} = \begin{bmatrix} 1 & 0 \\ 0 & 0 \end{bmatrix}$$
  反设 $\mathrm{rank}(\mathcal{T}) \le 2$，即存在两组向量使 $\mathcal{T} = \mathbf{a}_1\circ\mathbf{b}_1\circ\mathbf{c}_1 + \mathbf{a}_2\circ\mathbf{b}_2\circ\mathbf{c}_2$。则两个正面切片必同时落在这两个秩-1 矩阵 $\mathbf{M}_1 := \mathbf{a}_1\mathbf{b}_1^\top$ 与 $\mathbf{M}_2 := \mathbf{a}_2\mathbf{b}_2^\top$ 的线性张成空间中：
  $$\mathbf{T}_{::1} = c_{11}\mathbf{M}_1 + c_{21}\mathbf{M}_2, \qquad \mathbf{T}_{::2} = c_{12}\mathbf{M}_1 + c_{22}\mathbf{M}_2$$
  1. 由于 $\mathbf{T}_{::1} = \begin{bmatrix}0&1\\1&0\end{bmatrix}$ 秩为 $2$，故 $\mathbf{M}_1, \mathbf{M}_2$ 必为非零秩-1 矩阵且线性无关，而且 $\mathbf{T}_{::1}, \mathbf{T}_{::2}$ 线性无关，因此张成空间完全相同：
     $$\mathrm{span}\{\mathbf{M}_1, \mathbf{M}_2\} = \mathrm{span}\{\mathbf{T}_{::1}, \mathbf{T}_{::2}\} = \left\{\begin{bmatrix}\alpha & \beta \\ \beta & 0\end{bmatrix} : \alpha, \beta \in \mathbb{R}\right\}$$
  2. 现在找这个二维矩阵空间里**所有秩-1 矩阵**！对任意 $\mathbf{M} = \begin{bmatrix}\alpha & \beta \\ \beta & 0\end{bmatrix}$，其行列式为 $\det(\mathbf{M}) = -\beta^2$。一个非零 $2\times 2$ 矩阵秩为 $1$ 当且仅当 $\det(\mathbf{M}) = 0 \iff \beta = 0$！
  3. 这意味着整个二维空间 $\mathrm{span}\{\mathbf{T}_{::1}, \mathbf{T}_{::2}\}$ 里**唯一方向上的秩-1 矩阵只有 $\begin{bmatrix}\alpha & 0 \\ 0 & 0\end{bmatrix}$**（彼此全线性相关）！
  4. 由此 $\mathbf{M}_1$ 与 $\mathbf{M}_2$ 必定共线（成比例），它们绝不可能张成整个二维空间 $\mathrm{span}\{\mathbf{T}_{::1}, \mathbf{T}_{::2}\}$！**矛盾！** 故 $\mathrm{rank}(\mathcal{T}) = 3$！（注：该证明对 $\mathbb{C}$ 同样一字不差成立，故其复秩也是 $3$！）
- **第二部分：显式构造秩-2 逼近序列 $\mathcal{T}_k \to \mathcal{T}$**。
  对任意整数 $k \ge 1$，定义由两个秩-1 张量相减构成的序列：
  $$\mathcal{T}_k := k\left(\mathbf{e}_1 + \frac{1}{k}\mathbf{e}_2\right)^{\circ 3} - k\,\mathbf{e}_1^{\circ 3}$$
  （其中 $\mathbf{v}^{\circ 3} := \mathbf{v}\circ\mathbf{v}\circ\mathbf{v}$）。显然对一切 $k$ 都有 $\mathrm{rank}(\mathcal{T}_k) \le 2$！利用三线性分配律彻底展开第一项：
  $$\left(\mathbf{e}_1 + \frac{1}{k}\mathbf{e}_2\right)^{\circ 3} = \mathbf{e}_1^{\circ 3} + \frac{1}{k}\underbrace{(\mathbf{e}_1\circ\mathbf{e}_1\circ\mathbf{e}_2 + \mathbf{e}_1\circ\mathbf{e}_2\circ\mathbf{e}_1 + \mathbf{e}_2\circ\mathbf{e}_1\circ\mathbf{e}_1)}_{\text{恰好是 }\mathcal{T}\text{！}} + \frac{1}{k^2}(\mathbf{e}_1\circ\mathbf{e}_2\circ\mathbf{e}_2 + \mathbf{e}_2\circ\mathbf{e}_1\circ\mathbf{e}_2 + \mathbf{e}_2\circ\mathbf{e}_2\circ\mathbf{e}_1) + \frac{1}{k^3}\mathbf{e}_2^{\circ 3}$$
  乘以 $k$ 再减去 $k\,\mathbf{e}_1^{\circ 3}$，精确算出残差张量：
  $$\mathcal{T}_k - \mathcal{T} = \frac{1}{k}(\mathbf{e}_1\circ\mathbf{e}_2\circ\mathbf{e}_2 + \mathbf{e}_2\circ\mathbf{e}_1\circ\mathbf{e}_2 + \mathbf{e}_2\circ\mathbf{e}_2\circ\mathbf{e}_1) + \frac{1}{k^2}\mathbf{e}_2^{\circ 3}$$
  由于后 $4$ 个基张量占据互异数组格子（两两正交），立即算出精确 Frobenius 误差：
  $$\|\mathcal{T}_k - \mathcal{T}\|_F = \sqrt{\frac{1}{k^2} + \frac{1}{k^2} + \frac{1}{k^2} + \frac{1}{k^4}} = \sqrt{\frac{3}{k^2} + \frac{1}{k^4}} \;\xrightarrow{k \to \infty}\; 0$$
  证毕！$\blacksquare$

*(注：能被秩 $\le r$ 序列任意逼近的最小 $r$ 称为张量的**边境秩（Border Rank）**，本例中 $\mathrm{rank}(\mathcal{T})=3$ 而边境秩 $=2$！该现象从拓扑上揭示了：秩 $\le r$ 的高阶张量集合在 $\mathbb{R}^{I_1\times\cdots\times I_N}$ 中**不是闭集**——我们将在下一章 Ch 19 严格学习度量拓扑中的开闭集与紧集！)*

---

#### 两大经典张量分解：CP 分解 vs Tucker 分解（HOSVD）

##### 1. CP 分解（Canonical Polyadic / CANDECOMP / PARAFAC Decomposition）
将 $N$ 阶张量 $\mathcal{T} \in \mathbb{R}^{I_1\times\cdots\times I_N}$ 近似表为 $R$ 个单位规范化秩-1 张量的加权和（常采用 Kruskal 简记 $\llbracket \boldsymbol{\lambda};\, \mathbf{A}^{(1)},\dots,\mathbf{A}^{(N)}\rrbracket$）：
$$\mathcal{T} \approx \llbracket \boldsymbol{\lambda};\, \mathbf{A}^{(1)}, \dots, \mathbf{A}^{(N)} \rrbracket := \sum_{r=1}^R \lambda_r\, \mathbf{a}_r^{(1)} \circ \mathbf{a}_r^{(2)} \circ \cdots \circ \mathbf{a}_r^{(N)} \tag{18.26}$$
其中因子矩阵 $\mathbf{A}^{(n)} = [\mathbf{a}_1^{(n)},\dots,\mathbf{a}_R^{(n)}] \in \mathbb{R}^{I_n \times R}$。
- **CP 分解与 Khatri-Rao 积的绝妙对接**：以 $N=3$ 为例，按模式-1 展开（由定理 18.5 与列序（18.20）直接导出！）：
  $$\mathbf{T}_{(1)} \approx \mathbf{A}^{(1)}\,\mathrm{diag}(\boldsymbol{\lambda})\,\big(\mathbf{A}^{(3)} \diamond \mathbf{A}^{(2)}\big)^\top \tag{18.27}$$
  当固定 $\mathbf{A}^{(2)}, \mathbf{A}^{(3)}$ 求最优因子矩阵 $\widetilde{\mathbf{A}}^{(1)} := \mathbf{A}^{(1)}\mathrm{diag}(\boldsymbol{\lambda})$ 时，极小化 $\|\mathbf{T}_{(1)} - \widetilde{\mathbf{A}}^{(1)}(\mathbf{A}^{(3)}\diamond\mathbf{A}^{(2)})^\top\|_F^2$ 正是一个标准线性最小二乘问题！调用 Ch 17 伪逆与定理 18.5 式（18.17）瞬间写出**交替最小二乘（ALS）闭式更新步**：
  $$\widetilde{\mathbf{A}}^{(1)} = \mathbf{T}_{(1)}\big(\mathbf{A}^{(3)}\diamond\mathbf{A}^{(2)}\big)\Big((\mathbf{A}^{(3)\top}\mathbf{A}^{(3)})\odot(\mathbf{A}^{(2)\top}\mathbf{A}^{(2)})\Big)^+ \tag{18.28}$$
  你看到了吗？右端括号里只是小小的 $R\times R$ 矩阵的 Hadamard 积求伪逆——4.1 的 Hadamard 积、4.3 的 Khatri-Rao 积与 Ch 17 的伪逆在此刻奇迹般地会师于同一行公式！
- **Kruskal 唯一性定理（对比矩阵 SVD 的独特奇迹）**：矩阵分解 $\mathbf{A} = \mathbf{U}\mathbf{V}^\top$ 永远存在旋转模糊性（$\mathbf{U}\mathbf{Q}\cdot\mathbf{Q}^\top\mathbf{V}^\top$）；然而对三阶张量，Kruskal（1977）证明：定义矩阵的 **$k$-秩** $k_{\mathbf{A}}$ 为满足“任意 $k$ 列均线性无关”的最大整数，若三因子矩阵满足：
  $$k_{\mathbf{A}^{(1)}} + k_{\mathbf{A}^{(2)}} + k_{\mathbf{A}^{(3)}} \;\ge\; 2R + 2$$
  则 CP 分解在除去列的统一置换与各因子间的标量缩放外，**本质唯一**（没有任何正交旋转自由度）！

##### 2. Tucker 分解与高阶奇异值分解（HOSVD）
为了避开 CP 秩 NP-hard 与边境秩崩盘，Tucker（1966）与 De Lathauwer 等（2000）换了一个视角——不再执着于单一标量秩，而是直接刻画每个模式展开矩阵的维度。

- **多重线性秩（Multilinear Rank / Tucker Rank）**：定义 $N$ 元组 $(R_1, R_2, \dots, R_N)$，其中 $R_n := \mathrm{rank}(\mathbf{T}_{(n)})$ 是第 $n$ 个模式展开的普通矩阵秩！
- **Tucker 分解**：将张量分解为一个压缩的**核心张量（Core Tensor）** $\mathcal{G} \in \mathbb{R}^{r_1\times\cdots\times r_N}$ 与 $N$ 个列正交**因子矩阵** $\mathbf{U}^{(n)} \in \mathbb{R}^{I_n\times r_n}$（$(\mathbf{U}^{(n)})^\top\mathbf{U}^{(n)} = \mathbf{I}_{r_n}$）的全模式乘积：
  $$\mathcal{T} \approx \mathcal{G} \times_1 \mathbf{U}^{(1)} \times_2 \mathbf{U}^{(2)} \cdots \times_N \mathbf{U}^{(N)} \tag{18.29}$$
  *(当 $r_n = R_n$ 精确分解时，由于每个 $\mathbf{U}^{(n)}$ 列标准正交，反复用定理 18.6（3）左乘转置即得核心张量 $\mathcal{G} = \mathcal{T}\times_1(\mathbf{U}^{(1)})^\top\cdots\times_N(\mathbf{U}^{(N)})^\top$！注：CP 分解正是核心张量 $\mathcal{G}$ 为超对角张量 $\mathcal{G}_{r\cdots r}=\lambda_r$ 时的 Tucker 特例！)*

**HOSVD（Higher-Order SVD）构造算法**：
对每个模式 $n = 1, \dots, N$，对展开矩阵 $\mathbf{T}_{(n)}$ 做标准矩阵 SVD（Ch 17）：
$$\mathbf{T}_{(n)} = \mathbf{U}^{(n)}\,\boldsymbol{\Sigma}^{(n)}\,(\mathbf{V}^{(n)})^\top$$
其中奇异值降序记为 $\sigma_1^{(n)} \ge \sigma_2^{(n)} \ge \cdots \ge \sigma_{I_n}^{(n)} \ge 0$。取每个 $\mathbf{U}^{(n)}$ 的前 $r_n$ 列组成截断列正交阵 $\mathbf{U}_{r_n}^{(n)} \in \mathbb{R}^{I_n \times r_n}$，令投影矩阵 $\mathbf{P}_n := \mathbf{U}_{r_n}^{(n)}(\mathbf{U}_{r_n}^{(n)})^\top$，则**截断 HOSVD 重构**为：
$$\widehat{\mathcal{T}}_{\mathrm{HOSVD}} := \mathcal{T} \times_1 \mathbf{P}_1 \times_2 \mathbf{P}_2 \cdots \times_N \mathbf{P}_N = \Big(\mathcal{T}\times_1(\mathbf{U}_{r_1}^{(1)})^\top\cdots\times_N(\mathbf{U}_{r_N}^{(N)})^\top\Big)\times_1\mathbf{U}_{r_1}^{(1)}\cdots\times_N\mathbf{U}_{r_N}^{(N)} \tag{18.30}$$

#### 定理 18.8（截断 HOSVD 的 $\sqrt{N}$-准最优误差界定理，完整零跳步证明！）
设 $\mathcal{T} \in \mathbb{R}^{I_1\times\cdots\times I_N}$，目标截断多重线性秩为 $(r_1,\dots,r_N)$，记所有多重线性秩不超过 $(r_1,\dots,r_N)$ 的张量对 $\mathcal{T}$ 的全局最优 Frobenius 逼近误差为 $e_{\mathrm{opt}} := \inf_{\mathrm{rank}_{\mathrm{ML}}(\mathcal{X})\le(r_1,\dots,r_N)} \|\mathcal{T}-\mathcal{X}\|_F$（此下确界必定可达到！）。则截断 HOSVD 满足严格双边夹逼：
$$\max_{1\le n\le N}\sqrt{\sum_{i=r_n+1}^{I_n} (\sigma_i^{(n)})^2} \;\le\; e_{\mathrm{opt}} \;\le\; \|\mathcal{T} - \widehat{\mathcal{T}}_{\mathrm{HOSVD}}\|_F \;\le\; \sqrt{\sum_{n=1}^N \sum_{i=r_n+1}^{I_n} (\sigma_i^{(n)})^2} \;\le\; \sqrt{N}\,e_{\mathrm{opt}} \tag{18.31}$$

**【零跳步完整证明】**
1. **先证最左侧不等式（任意低多重线性秩逼近的绝对下界）**：
   设 $\mathcal{X}$ 为任意多重线性秩 $\le (r_1,\dots,r_N)$ 的张量。则对每个固定模式 $n$，展开矩阵 $\mathbf{X}_{(n)}$ 的矩阵秩必 $\le r_n$。由展开保 Frobenius 范数与 **Ch 17 Eckart-Young-Mirsky 最佳低秩逼近定理**：
   $$\|\mathcal{T} - \mathcal{X}\|_F^2 = \|\mathbf{T}_{(n)} - \mathbf{X}_{(n)}\|_F^2 \;\ge\; \sum_{i=r_n+1}^{I_n} (\sigma_i^{(n)})^2, \qquad \forall\, n = 1, \dots, N$$
   两边对 $\mathcal{X}$ 取下确界并对 $n$ 取最大值即证 $\max_n \sqrt{\sum_{i>r_n}(\sigma_i^{(n)})^2} \le e_{\mathrm{opt}}$；同时把上述 $N$ 条不等式加总即得：
   $$\sum_{n=1}^N \sum_{i=r_n+1}^{I_n} (\sigma_i^{(n)})^2 \;\le\; N\,e_{\mathrm{opt}}^2 \tag{18.32}$$
2. **再证核心上界（望远镜正交分解 + Ch 14 勾股定理！）**：
   引入记号 $\mathcal{P}_k(\mathcal{Z}) := \mathcal{Z} \times_k \mathbf{P}_k$ 与补投影 $\mathcal{P}_k^\perp(\mathcal{Z}) := \mathcal{Z} \times_k (\mathbf{I}_{I_k} - \mathbf{P}_k)$。由定理 18.6（2）知不同模式投影算子彼此**严格可交换**，且每个 $\mathbf{P}_k$ 是对称正交投影阵（满足 $\mathbf{P}_k^\top = \mathbf{P}_k,\; \mathbf{P}_k^2 = \mathbf{P}_k,\; \mathbf{P}_k(\mathbf{I}-\mathbf{P}_k)=\mathbf{O}$）。
   做经典的**逐模望远镜恒等式拆解**：
   $$\mathcal{T} - \widehat{\mathcal{T}}_{\mathrm{HOSVD}} = \mathcal{T} - \mathcal{P}_1\mathcal{P}_2\cdots\mathcal{P}_N(\mathcal{T}) = \sum_{n=1}^N \Big(\mathcal{P}_1\cdots\mathcal{P}_{n-1}\mathcal{P}_n^\perp\Big)(\mathcal{T})$$
   *(验算：以 $N=3$ 为例，右侧为 $(\mathcal{I}-\mathcal{P}_1) + \mathcal{P}_1(\mathcal{I}-\mathcal{P}_2) + \mathcal{P}_1\mathcal{P}_2(\mathcal{I}-\mathcal{P}_3) = \mathcal{I} - \mathcal{P}_1\mathcal{P}_2\mathcal{P}_3$，裂项完美抵消！)*
   **关键检验：这 $N$ 项两两严格正交！** 任取 $1 \le m < n \le N$，考察第 $m$ 项 $\mathcal{W}_m = \mathcal{P}_1\cdots\mathcal{P}_{m-1}\mathcal{P}_m^\perp(\mathcal{T})$ 与第 $n$ 项 $\mathcal{W}_n = \mathcal{P}_1\cdots\mathcal{P}_m\cdots\mathcal{P}_{n-1}\mathcal{P}_n^\perp(\mathcal{T})$ 的张量内积：沿模式 $m$ 展开，$\mathcal{W}_m$ 左侧作用了 $(\mathbf{I}-\mathbf{P}_m)$，而 $\mathcal{W}_n$ 左侧作用了 $\mathbf{P}_m$；因 $(\mathbf{I}-\mathbf{P}_m)^\top \mathbf{P}_m = (\mathbf{I}-\mathbf{P}_m)\mathbf{P}_m = \mathbf{O}$，故 $\langle \mathcal{W}_m, \mathcal{W}_n\rangle = \mathrm{tr}\big((\mathbf{W}_m)_{(m)}^\top(\mathbf{W}_n)_{(m)}\big) = 0$！
   于是直接应用 **Ch 14 勾股定理**：
   $$\|\mathcal{T} - \widehat{\mathcal{T}}_{\mathrm{HOSVD}}\|_F^2 = \sum_{n=1}^N \left\|\big(\mathcal{P}_1\cdots\mathcal{P}_{n-1}\mathcal{P}_n^\perp\big)(\mathcal{T})\right\|_F^2$$
   最后，对每一项注意到任意正交投影不增大 Frobenius 范数（$\|\mathbf{P}_k \mathbf{Z}\|_F \le \|\mathbf{Z}\|_F$），逐一脱去 $\mathcal{P}_1,\dots,\mathcal{P}_{n-1}$：
   $$\left\|\big(\mathcal{P}_1\cdots\mathcal{P}_{n-1}\mathcal{P}_n^\perp\big)(\mathcal{T})\right\|_F^2 \;\le\; \left\|\mathcal{P}_n^\perp(\mathcal{T})\right\|_F^2 = \left\|(\mathbf{I}_{I_n} - \mathbf{P}_n)\mathbf{T}_{(n)}\right\|_F^2 = \sum_{i=r_n+1}^{I_n} (\sigma_i^{(n)})^2$$
   对 $n=1,\dots,N$ 求和并与式（18.32）拼接开方，即圆满证毕整条双边不等式链（18.31）！$\blacksquare$

---

## 5. 经典手算例题精讲（Worked Examples）

### 例题 18.1（Hadamard 积、Kronecker 积与谱/迹/交叉指数行列式速算）
设两个 $2\times 2$ 实对称矩阵为：
$$\mathbf{A} = \begin{bmatrix} 2 & 1 \\ 1 & 2 \end{bmatrix}, \qquad \mathbf{B} = \begin{bmatrix} 3 & -1 \\ -1 & 3 \end{bmatrix}$$
1. 计算 Hadamard 积 $\mathbf{A}\odot\mathbf{B}$ 及其特征值，验证 Schur 乘积定理与双边夹逼界（18.9）；
2. 写出 $4\times 4$ 矩阵 $\mathbf{A}\otimes\mathbf{B}$，**禁止展开 $4\times 4$ 特征多项式或行列式**，直接利用定理 18.2 秒求 $\mathbf{A}\otimes\mathbf{B}$ 的全部 4 个特征值、迹与行列式。

**【分步手推解答】**
1. **先求 $\mathbf{A}, \mathbf{B}$ 的谱**：
   - $\mathbf{A}$ 对称且行和均为 $3$，迹为 $4$，行列式为 $3$，立得特征值 $\lambda(\mathbf{A}) = \{1, 3\}$（均 $>0$，故 $\mathbf{A}\succ\mathbf{O}$）；
   - $\mathbf{B}$ 迹为 $6$，行列式为 $9 - 1 = 8$，立得特征值 $\lambda(\mathbf{B}) = \{2, 4\}$（均 $>0$，故 $\mathbf{B}\succ\mathbf{O}$）。
   - 逐元素相乘得 Hadamard 积：
     $$\mathbf{A} \odot \mathbf{B} = \begin{bmatrix} 2\times 3 & 1\times(-1) \\ 1\times(-1) & 2\times 3 \end{bmatrix} = \begin{bmatrix} 6 & -1 \\ -1 & 6 \end{bmatrix}$$
   - $\mathbf{A}\odot\mathbf{B}$ 迹为 $12$，行列式为 $36 - 1 = 35$，特征值为 $\{5, 7\}$（严格正定！）。
   - 核验双边夹逼界（18.9）：下界 $\lambda_{\min}(\mathbf{A})\lambda_{\min}(\mathbf{B}) = 1\times 2 = 2$，上界 $\lambda_{\max}(\mathbf{A})\lambda_{\max}(\mathbf{B}) = 3\times 4 = 12$，确实满足 $2 \le 5 \le 7 \le 12$！
2. **Kronecker 积及其谱/迹/行列式**：
   按定义分块拼装：
   $$\mathbf{A} \otimes \mathbf{B} = \begin{bmatrix} 2\mathbf{B} & 1\mathbf{B} \\ 1\mathbf{B} & 2\mathbf{B} \end{bmatrix} = \begin{bmatrix} 6 & -2 & 3 & -1 \\ -2 & 6 & -1 & 3 \\ 3 & -1 & 6 & -2 \\ -1 & 3 & -2 & 6 \end{bmatrix}$$
   直接调用定理 18.2（6）：
   - **全部 4 个特征值**（两两乘积）：$\{1\times 2,\; 1\times 4,\; 3\times 2,\; 3\times 4\} = \{2,\; 4,\; 6,\; 12\}$；
   - **迹**：$\mathrm{tr}(\mathbf{A}\otimes\mathbf{B}) = \mathrm{tr}(\mathbf{A})\mathrm{tr}(\mathbf{B}) = 4 \times 6 = 24$（核对：$2+4+6+12 = 24$，且对角线 $6\times 4 = 24$！）；
   - **行列式**：$\det(\mathbf{A}\otimes\mathbf{B}) = (\det\mathbf{A})^2(\det\mathbf{B})^2 = 3^2 \times 8^2 = 9 \times 64 = 576$（核对特征值连乘：$2\times 4\times 6\times 12 = 576$！）。$\blacksquare$

---

### 例题 18.2（用 Roth 向量化恒等式精准求解 Sylvester 矩阵方程）
求解如下 $2\times 2$ Sylvester 线性矩阵方程中的未知矩阵 $\mathbf{X} \in \mathbb{R}^{2\times 2}$：
$$\mathbf{A}\mathbf{X} + \mathbf{X}\mathbf{B} = \mathbf{C}, \qquad \mathbf{A} = \begin{bmatrix} 2 & 1 \\ 0 & 3 \end{bmatrix},\quad \mathbf{B} = \begin{bmatrix} 1 & 0 \\ 2 & 4 \end{bmatrix},\quad \mathbf{C} = \begin{bmatrix} 7 & 13 \\ 2 & 7 \end{bmatrix}$$

**【分步手推解答】**
- **第一步（利用谱条件预判解的存在唯一性）**：
  $\mathbf{A}$ 为上三角阵，特征值为 $\{2, 3\}$；$\mathbf{B}$ 为下三角阵，特征值为 $\{1, 4\}$。四组两两之和为 $\{3, 4, 6, 7\}$，全部非零！由推论 18.2 知方程存在**唯一解**。
- **第二步（按列拉直化为 $4\times 4$ 线性方程组）**：
  由式（18.12），系数矩阵为 $\mathbf{M} = \mathbf{I}_2 \otimes \mathbf{A} + \mathbf{B}^\top \otimes \mathbf{I}_2$。注意 $\mathbf{B}^\top = \begin{bmatrix} 1 & 2 \\ 0 & 4 \end{bmatrix}$ 竟也是上三角阵！计算两项并相加：
  $$\mathbf{I}_2 \otimes \mathbf{A} = \begin{bmatrix} 2 & 1 & 0 & 0 \\ 0 & 3 & 0 & 0 \\ 0 & 0 & 2 & 1 \\ 0 & 0 & 0 & 3 \end{bmatrix}, \qquad \mathbf{B}^\top \otimes \mathbf{I}_2 = \begin{bmatrix} 1 & 0 & 2 & 0 \\ 0 & 1 & 0 & 2 \\ 0 & 0 & 4 & 0 \\ 0 & 0 & 0 & 4 \end{bmatrix} \implies \mathbf{M} = \begin{bmatrix} 3 & 1 & 2 & 0 \\ 0 & 4 & 0 & 2 \\ 0 & 0 & 6 & 1 \\ 0 & 0 & 0 & 7 \end{bmatrix}$$
  右端向量按列拉直为 $\mathrm{vec}(\mathbf{C}) = (7,\; 2,\; 13,\; 7)^\top$。
- **第三步（上三角直接回代！）**：设 $\mathrm{vec}(\mathbf{X}) = (x_{11}, x_{21}, x_{12}, x_{22})^\top$，从第 4 行往上逐行回代：
  1. $7 x_{22} = 7 \implies x_{22} = 1$；
  2. $6 x_{12} + 1 \cdot x_{22} = 13 \implies 6 x_{12} = 12 \implies x_{12} = 2$；
  3. $4 x_{21} + 2 \cdot x_{22} = 2 \implies 4 x_{21} = 0 \implies x_{21} = 0$；
  4. $3 x_{11} + 1 \cdot x_{21} + 2 \cdot x_{12} = 7 \implies 3 x_{11} + 0 + 4 = 7 \implies x_{11} = 1$。
- **第四步（折回矩阵并代回检验）**：
  $$\mathbf{X} = \begin{bmatrix} x_{11} & x_{12} \\ x_{21} & x_{22} \end{bmatrix} = \begin{bmatrix} 1 & 2 \\ 0 & 1 \end{bmatrix}$$
  验证：$\mathbf{AX} + \mathbf{XB} = \begin{bmatrix}2&5\\0&3\end{bmatrix} + \begin{bmatrix}5&8\\2&4\end{bmatrix} = \begin{bmatrix}7&13\\2&7\end{bmatrix} = \mathbf{C}$，分毫不差！$\blacksquare$

---

### 例题 18.3（三阶张量的模式展开、$n$-模乘积与 CP 秩 vs Tucker 秩大对比）
继续考察定理 18.7 中的 $2\times 2\times 2$ 对称张量 $\mathcal{T} = \mathbf{e}_1\circ\mathbf{e}_1\circ\mathbf{e}_2 + \mathbf{e}_1\circ\mathbf{e}_2\circ\mathbf{e}_1 + \mathbf{e}_2\circ\mathbf{e}_1\circ\mathbf{e}_1$：
1. 写出其全部三个模式展开矩阵 $\mathbf{T}_{(1)}, \mathbf{T}_{(2)}, \mathbf{T}_{(3)}$，并求其 Tucker 多重线性秩 $(R_1, R_2, R_3)$，与它的 CP 秩做对比；
2. 设矩阵 $\mathbf{U} = \begin{bmatrix} 1 & 2 \\ -1 & 1 \end{bmatrix}$，用矩阵化等价定理手算模式-1 乘积 $\mathcal{Y} = \mathcal{T}\times_1\mathbf{U}$ 的两个正面切片。

**【分步手推解答】**
1. **模式展开与多重线性秩**：
   已知 $\mathcal{T}$ 的两个正面切片为 $\mathbf{T}_{::1} = \begin{bmatrix}0&1\\1&0\end{bmatrix}$ 与 $\mathbf{T}_{::2} = \begin{bmatrix}1&0\\0&0\end{bmatrix}$。按 Kolda-Bader 列序（18.20），将正面切片从左到右并排拼接即得模式-1 展开 $\mathbf{T}_{(1)} \in \mathbb{R}^{2\times 4}$：
   $$\mathbf{T}_{(1)} = \begin{bmatrix} \mathbf{T}_{::1} & \mathbf{T}_{::2} \end{bmatrix} = \begin{bmatrix} 0 & 1 & 1 & 0 \\ 1 & 0 & 0 & 0 \end{bmatrix}$$
   由于 $\mathcal{T}$ 对三个指标完全对称（交换任意两下标数组不变），故三个模式展开矩阵完全相同：
   $$\mathbf{T}_{(1)} = \mathbf{T}_{(2)} = \mathbf{T}_{(3)} = \begin{bmatrix} 0 & 1 & 1 & 0 \\ 1 & 0 & 0 & 0 \end{bmatrix}$$
   显然其矩阵秩为 $2$，因此 **Tucker 多重线性秩为 $(R_1, R_2, R_3) = (2, 2, 2)$**！
   **震撼对比**：该张量的三个展开秩全都不超过 $2$（任何二维矩阵只要展开秩为 $2$ 其秩必为 $2$），但由定理 18.7 已知其 **CP 秩却严格等于 $3$**（而边境秩又落回 $2$）！这直观印证了高阶张量中“多重线性秩”与“CP 秩”的本质分道扬镳。
2. **用定理 18.6（1）计算模式-1 乘积 $\mathcal{Y} = \mathcal{T}\times_1\mathbf{U}$**：
   直接左乘展开矩阵：
   $$\mathbf{Y}_{(1)} = \mathbf{U}\,\mathbf{T}_{(1)} = \begin{bmatrix} 1 & 2 \\ -1 & 1 \end{bmatrix}\begin{bmatrix} 0 & 1 & 1 & 0 \\ 1 & 0 & 0 & 0 \end{bmatrix} = \begin{bmatrix} 2 & 1 & 1 & 0 \\ 1 & -1 & -1 & 0 \end{bmatrix}$$
   将 $2\times 4$ 矩阵切回左右两块 $2\times 2$ 正面切片，立得：
   $$\mathbf{Y}_{::1} = \begin{bmatrix} 2 & 1 \\ 1 & -1 \end{bmatrix}, \qquad \mathbf{Y}_{::2} = \begin{bmatrix} 1 & 0 \\ -1 & 0 \end{bmatrix}$$
   （核验元素级公式：例如 $\mathcal{Y}_{111} = U_{11}\mathcal{T}_{111} + U_{12}\mathcal{T}_{211} = 1\cdot 0 + 2\cdot 1 = 2$，精准一致！$\blacksquare$）

---

## 6. Python 可视化与数值/符号验证（Code & Visualization）

下面我们在 `mathexpert` 环境中运行配套脚本 [`scripts/ch18_kronecker_hadamard_tensors.py`](../scripts/ch18_kronecker_hadamard_tensors.py)，用 SymPy、NumPy 与 SciPy 全量核验例题 18.1~18.3、主子阵恒等式、Khatri-Rao Gram 坍缩、Kronecker 和矩阵指数以及 `np.einsum` 张量缩并，并绘制两幅高清直观教学配图：

![Kronecker 积自相似块结构与 Hadamard 积 Schur 乘积定理特征值夹逼](../assets/ch18_kronecker_hadamard_products.png)

> **图 1 解读**：
> - **左图**：$3\times 3$ 矩阵 $\mathbf{A}$ 与 $3\times 3$ 矩阵 $\mathbf{B}$ 的 Kronecker 积 $\mathbf{A}\otimes\mathbf{B}$ 构成 $9\times 9$ 热力图。粗黑网格划出的每个 $3\times 3$ 宏观子块都精确呈现为标量 $a_{ij}$ 缩放整个模板矩阵 $\mathbf{B}$ 的自相似结构（例如 $a_{21}=0$ 处整块清零，$a_{23}=-2.0$ 处颜色与 $+2.0\mathbf{B}$ 完全反相）；
> - **右图**：两个 $6\times 6$ 随机正定矩阵 $\mathbf{A}, \mathbf{B}\succ\mathbf{O}$ 经 Kronecker 积后产生 $36$ 个成对乘积特征值 $\lambda_i\mu_j$（橙点，精确铺满 $[0.48, 18.00]$ 区间），而作为其 $6\times 6$ 主子阵的 Hadamard 积 $\mathbf{A}\odot\mathbf{B}$ 的 $6$ 个特征值（绿菱形，落在 $[2.81, 7.08]$）被严丝合缝锁在蓝色夹逼走廊内，远离红线 $\lambda=0$！

![高阶张量边境秩灾难曲线与截断 HOSVD 准最优误差界实证](../assets/ch18_tensors_border_rank_hosvd.png)

> **图 2 解读**：
> - **左图**：边境秩（Border Rank）灾难实景！随着 $k$ 从 $2$ 增至 $10^4$，秩-2 逼近序列 $\mathcal{T}_k$ 与秩-3 目标张量 $\mathcal{T}$ 的残差 $\|\mathcal{T}_k-\mathcal{T}\|_F = \sqrt{3/k^2+1/k^4}$ 沿精确斜率 $-1$ 的蓝色双对数直线滑向 $0$；与此同时，构成 $\mathcal{T}_k$ 的两个反向秩-1 分量范数（红线）沿斜率 $+1$ 同步暴涨至 $10^4 \to \infty$——它们靠越来越剧烈的“天文数字抵消”凑出微小残差，却永远无法在有限处落地成秩-2 张量！
> - **右图**：对 $16\times 16\times 16$ 三阶光滑函数张量执行截断 HOSVD，从 $r=1$ 到 $r=10$，实测重构误差曲线（蓝实线）全程稳稳夹在理论下界（绿虚线）与 $\sqrt{3}$ 倍平方和上界（橙虚线）构成的狭窄通道内；在 $r=6$ 时仅需原存储量的 $12.3\%$，相对误差就骤降至 $2.54\times 10^{-4}$！

完整可独立运行代码（与 [`scripts/ch18_kronecker_hadamard_tensors.py`](../scripts/ch18_kronecker_hadamard_tensors.py) 完全同步）：

```python
"""
第 18 章配套脚本：Hadamard 积与 Schur 乘积定理、Kronecker 积与 Roth 向量化恒等式、
Khatri-Rao 积、爱因斯坦求和约定（np.einsum）、张量模式展开、边境秩（Border Rank）奇观
与高阶奇异值分解（HOSVD / Tucker 分解）准最优误差界验证。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import sympy as sp
from scipy import linalg

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
KRON_A = np.array([
    [ 2.0, -1.0,  0.5],
    [ 0.0,  1.5, -2.0],
    [-1.5,  1.0,  2.0],
])
KRON_B = np.array([
    [ 1.0,  0.6, -0.4],
    [-0.5,  1.0,  0.8],
    [ 0.3, -0.7,  0.9],
])
SCHUR_N = 6
SCHUR_SEED = 18
BORDER_K_VALS = np.logspace(0.3, 4.0, 26)
TENSOR_N = 16
HOSVD_R_MAX = 10
# ==============================================================================


def mode_n_unfold(T: np.ndarray, mode: int) -> np.ndarray:
    """Kolda-Bader 标准模式-n 展开 T_(n)（mode 为 0-indexed，列优先对齐 vec）。"""
    perm = [mode] + [i for i in range(T.ndim) if i != mode]
    return np.reshape(np.transpose(T, perm), (T.shape[mode], -1), order="F")


def mode_n_product(T: np.ndarray, U: np.ndarray, mode: int) -> np.ndarray:
    """计算模式-n 乘积 T ×_n U（对应公式 (18.21)）。"""
    res = np.tensordot(T, U, axes=([mode], [1]))
    return np.moveaxis(res, -1, mode)


def khatri_rao(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """计算同列数矩阵的按列 Khatri-Rao 积 A ♢ B（对应公式 (18.13)）。"""
    assert A.shape[1] == B.shape[1], "Khatri-Rao 积要求两矩阵列数相同！"
    return np.einsum("ir,jr->ijr", A, B).reshape(A.shape[0] * B.shape[0], A.shape[1])


def vec_col(M: np.ndarray) -> np.ndarray:
    """按列拉直矩阵 M 为一维列向量 vec(M)。"""
    return M.reshape(-1, order="F")


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 18 章全部核心恒等式、例题、einsum 等价性与张量定理的精确校验。"""
    print("=" * 86)
    print("第 18 章核心数学命题：SymPy 精确符号与 NumPy / SciPy 数值验证")
    print("=" * 86)

    # 1. 例题 18.1：Hadamard 积、Kronecker 积与谱/迹/交叉指数行列式公式 (18.6)
    A1 = sp.Matrix([[2, 1], [1, 2]])
    B1 = sp.Matrix([[3, -1], [-1, 3]])
    H1 = A1.multiply_elementwise(B1)
    K1 = sp.kronecker_product(A1, B1)
    det_K1 = K1.det()
    det_formula = (A1.det() ** B1.rows) * (B1.det() ** A1.rows)
    eigs_A1 = sorted(A1.eigenvals().keys())
    eigs_B1 = sorted(B1.eigenvals().keys())
    eigs_H1 = sorted(H1.eigenvals().keys())
    eigs_K1 = sorted([k for k, m in K1.eigenvals().items() for _ in range(m)])
    pair_prods = sorted([a * b for a in eigs_A1 for b in eigs_B1])
    print("[1] 例题 18.1：Hadamard 积、Kronecker 积与谱/迹/行列式校验:")
    print(f"    A ⊙ B = {H1.tolist()} | 特征值 = {eigs_H1} ∈ [{eigs_A1[0]*eigs_B1[0]}, {eigs_A1[-1]*eigs_B1[-1]}]")
    print(f"    A ⊗ B 特征值 = {eigs_K1} == 成对积 {pair_prods} -> {eigs_K1 == pair_prods}")
    print(f"    tr(A ⊗ B) = {K1.trace()} == tr(A)tr(B) = {A1.trace()*B1.trace()} | "
          f"det(A ⊗ B) = {det_K1} == (det A)^2 (det B)^2 = {det_formula}")

    # 2. 例题 18.2：利用 Roth 恒等式 (18.10) 求解 2×2 Sylvester 方程 (18.11)
    A2 = sp.Matrix([[2, 1], [0, 3]])
    B2 = sp.Matrix([[1, 0], [2, 4]])
    C2 = sp.Matrix([[7, 13], [2, 7]])
    M2 = sp.kronecker_product(sp.eye(2), A2) + sp.kronecker_product(B2.T, sp.eye(2))
    vec_C2 = sp.Matrix([C2[0, 0], C2[1, 0], C2[0, 1], C2[1, 1]])
    vec_X2 = M2.LUsolve(vec_C2)
    X2 = sp.Matrix([[vec_X2[0], vec_X2[2]], [vec_X2[1], vec_X2[3]]])
    sylv_ok = sp.simplify(A2 * X2 + X2 * B2 - C2) == sp.zeros(2)
    print("\n[2] 例题 18.2：Sylvester 方程 AX + XB = C 精确求解:")
    print(f"    Kronecker 和矩阵 M = I⊗A + B^T⊗I（上三角！）行列式 = {M2.det()} ≠ 0")
    print(f"    精确唯一解 X = {X2.tolist()} | 代回 AX + XB == C -> {sylv_ok}")

    # 3. 验证公式 (18.8) 主子阵、(18.16) Khatri-Rao Gram 坍缩、(18.14) 对角夹心、(18.7) 矩阵指数
    rng = np.random.default_rng(1801)
    P_mat = rng.standard_normal((4, 3))
    Q_mat = rng.standard_normal((5, 3))
    A_sub, B_sub = rng.standard_normal((4, 5)), rng.standard_normal((4, 5))
    Jm, Jn = np.zeros((16, 4)), np.zeros((25, 5))
    for i in range(4):
        Jm[i * 4 + i, i] = 1.0
    for j in range(5):
        Jn[j * 5 + j, j] = 1.0
    err_sub = np.linalg.norm((A_sub * B_sub) - Jm.T @ np.kron(A_sub, B_sub) @ Jn)
    KR = khatri_rao(P_mat, Q_mat)
    err_kr_gram = np.linalg.norm((KR.T @ KR) - (P_mat.T @ P_mat) * (Q_mat.T @ Q_mat))
    d_vec = rng.standard_normal(3)
    err_kr_diag = np.linalg.norm(vec_col(P_mat @ np.diag(d_vec) @ Q_mat.T) - khatri_rao(Q_mat, P_mat) @ d_vec)
    Aa, Bb = rng.standard_normal((3, 3)) * 0.4, rng.standard_normal((4, 4)) * 0.4
    kron_sum = np.kron(Aa, np.eye(4)) + np.kron(np.eye(3), Bb)
    err_exp = np.linalg.norm(linalg.expm(kron_sum) - np.kron(linalg.expm(Aa), linalg.expm(Bb)))
    print("\n[3] 四大核心高级乘积恒等式数值校验（误差应为 ~1e-15）:")
    print(f"    主子阵恒等式 ||A⊙B - J_m^T(A⊗B)J_n||_F        = {err_sub:.2e}")
    print(f"    Khatri-Rao Gram 坍缩 ||(P♢Q)^T(P♢Q)-(P^TP)⊙(Q^TQ)|| = {err_kr_gram:.2e}")
    print(f"    对角夹心向量化 ||vec(P diag(d) Q^T) - (Q♢P)d|| = {err_kr_diag:.2e}")
    print(f"    Kronecker 和指数 ||exp(A⊕B) - exp(A)⊗exp(B)|| = {err_exp:.2e}")

    # 4. 爱因斯坦求和约定 np.einsum、公式 (18.22) Tucker 展开与 (18.27) CP 矩阵化校验
    X_m, A_m, B_m = rng.standard_normal((3, 4)), rng.standard_normal((2, 3)), rng.standard_normal((4, 5))
    err_roth = np.linalg.norm(vec_col(np.einsum("ij,jk,kl->il", A_m, X_m, B_m)) - np.kron(B_m.T, A_m) @ vec_col(X_m))
    G_t = rng.standard_normal((2, 3, 4))
    U1, U2, U3 = rng.standard_normal((5, 2)), rng.standard_normal((4, 3)), rng.standard_normal((3, 4))
    Y_ein = np.einsum("abc,ia,jb,kc->ijk", G_t, U1, U2, U3)
    Y_mod = mode_n_product(mode_n_product(mode_n_product(G_t, U1, 0), U2, 1), U3, 2)
    err_tucker_ein = np.linalg.norm(Y_ein - Y_mod)
    err_tucker_kron = np.linalg.norm(mode_n_unfold(Y_ein, 0) - U1 @ mode_n_unfold(G_t, 0) @ np.kron(U3, U2).T)
    R_cp = 4
    lam_cp = np.array([2.5, -1.3, 0.8, 1.7])
    F1, F2, F3 = rng.standard_normal((5, R_cp)), rng.standard_normal((4, R_cp)), rng.standard_normal((3, R_cp))
    T_cp = np.einsum("r,ir,jr,kr->ijk", lam_cp, F1, F2, F3)
    err_cp_mat = np.linalg.norm(mode_n_unfold(T_cp, 0) - F1 @ np.diag(lam_cp) @ khatri_rao(F3, F2).T)
    print("\n[4] 爱因斯坦求和约定 (np.einsum) 与张量展开/CP 矩阵化校验:")
    print(f"    Roth 向量化恒等式误差                  = {err_roth:.2e}")
    print(f"    Tucker 三模乘积 einsum vs 逐模乘积误差 = {err_tucker_ein:.2e}")
    print(f"    Tucker 展开定理 Y_(1)=U1 G_(1)(U3⊗U2)^T= {err_tucker_kron:.2e}")
    print(f"    CP 矩阵化公式 T_(1)=A1 Λ (A3♢A2)^T     = {err_cp_mat:.2e}")

    # 5. 例题 18.3：2×2×2 边境秩反例精确验证
    e1, e2 = np.array([1.0, 0.0]), np.array([0.0, 1.0])
    T_br = (np.einsum("i,j,k->ijk", e1, e1, e2)
            + np.einsum("i,j,k->ijk", e1, e2, e1)
            + np.einsum("i,j,k->ijk", e2, e1, e1))
    ranks_tucker = [int(np.linalg.matrix_rank(mode_n_unfold(T_br, m))) for m in range(3)]
    k_test = 100.0
    v_k = e1 + e2 / k_test
    T_k = k_test * np.einsum("i,j,k->ijk", v_k, v_k, v_k) - k_test * np.einsum("i,j,k->ijk", e1, e1, e1)
    print("\n[5] 例题 18.3：2×2×2 边境秩经典张量验证:")
    print(f"    Tucker 多重线性秩 = {tuple(ranks_tucker)}，但 CP 秩 = 3（边境秩 = 2！）")
    print(f"    k = 100 时秩-2 逼近实测残差 = {np.linalg.norm(T_k - T_br):.8e} vs 解析公式 = {np.sqrt(3/k_test**2 + 1/k_test**4):.8e}")
    print("=" * 86)


def plot_kronecker_and_hadamard() -> None:
    """绘制图 1：Kronecker 积自相似块结构 + Schur 乘积定理特征值夹逼。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.5), gridspec_kw={"width_ratios": [1.02, 1.06]})

    # 左图：3×3 ⊗ 3×3 = 9×9 Kronecker 积热力图
    K_mat = np.kron(KRON_A, KRON_B)
    vmax = float(np.max(np.abs(K_mat)))
    im = ax1.imshow(K_mat, cmap="RdBu_r", vmin=-vmax, vmax=vmax, interpolation="nearest")
    for idx in range(1, 9):
        if idx % 3 == 0:
            ax1.axhline(idx - 0.5, color="#0f172a", linewidth=2.3, zorder=5)
            ax1.axvline(idx - 0.5, color="#0f172a", linewidth=2.3, zorder=5)
        else:
            ax1.axhline(idx - 0.5, color="#94a3b8", linewidth=0.6, alpha=0.6, zorder=3)
            ax1.axvline(idx - 0.5, color="#94a3b8", linewidth=0.6, alpha=0.6, zorder=3)
    for i in range(3):
        for j in range(3):
            a_val = KRON_A[i, j]
            lbl = f"${a_val:+.1f}\\mathbf{{B}}$" if a_val != 0 else r"$0\cdot\mathbf{B}$"
            ax1.text(3 * j + 1.0, 3 * i + 1.0, lbl, ha="center", va="center",
                     fontsize=8.6, fontweight="bold", color="#0f172a",
                     bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#334155", alpha=0.86), zorder=7)
    cbar = fig.colorbar(im, ax=ax1, fraction=0.044, pad=0.03)
    cbar.set_label("矩阵元素数值", fontsize=9.5)
    ax1.set_xticks([1, 4, 7]); ax1.set_xticklabels([r"列块 $j=1$", r"列块 $j=2$", r"列块 $j=3$"], fontsize=9.5)
    ax1.set_yticks([1, 4, 7]); ax1.set_yticklabels([r"行块 $i=1$", r"行块 $i=2$", r"行块 $i=3$"], fontsize=9.5)
    ax1.grid(False)
    ax1.set_title(r"Kronecker 积 $\mathbf{A}_{3\times 3}\otimes\mathbf{B}_{3\times 3}$ 的 $9\times 9$ 自相似块结构",
                  fontsize=10.5, fontweight="bold", pad=9)

    # 右图：Schur 乘积定理与特征值夹逼走廊 (18.9)
    rng = np.random.default_rng(SCHUR_SEED)
    Qa, _ = np.linalg.qr(rng.standard_normal((SCHUR_N, SCHUR_N)))
    Qb, _ = np.linalg.qr(rng.standard_normal((SCHUR_N, SCHUR_N)))
    eigs_A = np.array([0.8, 1.3, 1.9, 2.7, 3.6, 4.5])
    eigs_B = np.array([0.6, 1.1, 1.7, 2.3, 3.1, 4.0])
    A_psd, B_psd = Qa @ np.diag(eigs_A) @ Qa.T, Qb @ np.diag(eigs_B) @ Qb.T
    eigs_H = np.sort(np.linalg.eigvalsh(A_psd * B_psd))
    eigs_K = np.sort(np.linalg.eigvalsh(np.kron(A_psd, B_psd)))
    low_bound, high_bound = float(eigs_A.min() * eigs_B.min()), float(eigs_A.max() * eigs_B.max())

    ax2.axhspan(low_bound, high_bound, color="#dbeafe", alpha=0.35, zorder=1,
                label=rf"Schur 夹逼走廊 $[\lambda_{{\min}}(A)\lambda_{{\min}}(B),\,\lambda_{{\max}}(A)\lambda_{{\max}}(B)] = [{low_bound:.2f},\,{high_bound:.2f}]$")
    ax2.axhline(low_bound, color=PALETTE["blue"], linestyle="--", linewidth=1.6, zorder=2)
    ax2.axhline(high_bound, color=PALETTE["blue"], linestyle="--", linewidth=1.6, zorder=2)
    ax2.axhline(0.0, color=PALETTE["red"], linestyle=":", linewidth=1.4, zorder=2, label="正定红线 $\\lambda = 0$")
    x_pos = [0.0, 1.0, 2.2, 3.4]
    jitter_k = rng.uniform(-0.14, 0.14, size=len(eigs_K))
    ax2.scatter(np.full_like(eigs_A, x_pos[0]), eigs_A, s=55, color=PALETTE["teal"], edgecolors="white", linewidth=0.8, zorder=5, label=r"$\mathbf{A}\succ\mathbf{O}$ 的特征值（6 个）")
    ax2.scatter(np.full_like(eigs_B, x_pos[1]), eigs_B, s=55, color=PALETTE["purple"], edgecolors="white", linewidth=0.8, zorder=5, label=r"$\mathbf{B}\succ\mathbf{O}$ 的特征值（6 个）")
    ax2.scatter(x_pos[2] + jitter_k, eigs_K, s=36, color=PALETTE["orange"], alpha=0.78, edgecolors="#9a3412", linewidth=0.6, zorder=4, label=r"$\mathbf{A}\otimes\mathbf{B}$ 全部 36 个积特征值 $\lambda_i\mu_j$")
    ax2.scatter(np.full_like(eigs_H, x_pos[3]), eigs_H, s=82, marker="D", color=PALETTE["green"], edgecolors="#064e3b", linewidth=1.0, zorder=6, label=r"$\mathbf{A}\odot\mathbf{B}$ 的 6 个特征值（严格正定！）")
    ax2.plot([x_pos[3], x_pos[3]], [eigs_H.min(), eigs_H.max()], color=PALETTE["green"], linewidth=2.4, alpha=0.65, zorder=5)
    ax2.annotate(f"主子阵定理护航：\n最小特征值 {eigs_H.min():.2f} > {low_bound:.2f} > 0\n最大特征值 {eigs_H.max():.2f} < {high_bound:.2f}",
                 xy=(x_pos[3], float(eigs_H.max()) + 0.35), xytext=(2.58, 12.8), fontsize=8.2, fontweight="bold", color="#15803d",
                 bbox=dict(boxstyle="round,pad=0.25", facecolor="#f0fdf4", edgecolor=PALETTE["green"], alpha=0.96),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["green"], lw=1.6, connectionstyle="arc3,rad=-0.12"))
    ax2.set_xticks(x_pos); ax2.set_xticklabels([r"$\mathbf{A}$", r"$\mathbf{B}$", r"$\mathbf{A}\otimes\mathbf{B}$" + "\n(36×36)", r"$\mathbf{A}\odot\mathbf{B}$" + "\n(6×6 主子阵)"], fontsize=9.6)
    ax2.set_xlim(-0.55, 4.05); ax2.set_ylim(-1.2, 20.8); ax2.set_ylabel("特征值大小 $\\lambda$", fontsize=10.3)
    ax2.legend(loc="upper left", fontsize=7.6, framealpha=0.95)
    ax2.set_title(r"Schur 乘积定理：$\mathbf{A}\odot\mathbf{B}$ 作为 $\mathbf{A}\otimes\mathbf{B}$ 主子阵的特征值夹逼", fontsize=10.5, fontweight="bold", pad=9)

    fig.suptitle(r"第 18 章核心直觉（一）：Kronecker 积的分块自相似性与 Hadamard 积的 Schur 正定夹逼", fontsize=13.4, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch18_kronecker_hadamard_products.png")
    plt.close(fig)


def plot_border_rank_and_hosvd() -> None:
    """绘制图 2：2×2×2 边境秩灾难双曲线 + 16×16×16 三阶张量 HOSVD 准最优界实证。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.4), gridspec_kw={"width_ratios": [1.02, 1.05]})

    # 左图：边境秩灾难（定理 18.7）
    e1, e2 = np.array([1.0, 0.0]), np.array([0.0, 1.0])
    T_br = (np.einsum("i,j,k->ijk", e1, e1, e2)
            + np.einsum("i,j,k->ijk", e1, e2, e1)
            + np.einsum("i,j,k->ijk", e2, e1, e1))
    res_norms, comp_norms = [], []
    for k in BORDER_K_VALS:
        v_k = e1 + e2 / k
        term1 = k * np.einsum("i,j,k->ijk", v_k, v_k, v_k)
        T_k = term1 - k * np.einsum("i,j,k->ijk", e1, e1, e1)
        res_norms.append(float(np.linalg.norm(T_k - T_br)))
        comp_norms.append(float(np.linalg.norm(term1)))

    ax1.loglog(BORDER_K_VALS, res_norms, "o-", color=PALETTE["blue"], linewidth=2.4, markersize=5.0,
               label=r"秩-2 逼近误差 $\|\mathcal{T}_k - \mathcal{T}\|_F = \sqrt{3/k^2 + 1/k^4} \sim \sqrt{3}/k \to 0$")
    ax1.loglog(BORDER_K_VALS, comp_norms, "s-", color=PALETTE["red"], linewidth=2.4, markersize=4.8,
               label=r"单个秩-1 分量范数 $\|k(\mathbf{e}_1 + \frac{1}{k}\mathbf{e}_2)^{\circ 3}\|_F \sim k \to \infty$")
    ax1.axhline(np.linalg.norm(T_br), color="#64748b", linestyle="--", linewidth=1.5,
                label=r"目标张量自身范数 $\|\mathcal{T}\|_F = \sqrt{3} \approx 1.732$")
    ax1.annotate("误差无限逼近 0，\n却永达不到秩-2 极限！\n（低秩集合不是闭集）",
                 xy=(320, np.sqrt(3) / 320), xytext=(12, 3e-3), fontsize=8.2, fontweight="bold", color=PALETTE["blue"],
                 bbox=dict(boxstyle="round,pad=0.23", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.6))
    ax1.annotate("两个反向巨无霸分量\n同步暴涨至 $O(k) \\to \\infty$\n靠灾难性抵消造出残差",
                 xy=(400, 400), xytext=(8, 350), fontsize=8.2, fontweight="bold", color=PALETTE["red"],
                 bbox=dict(boxstyle="round,pad=0.23", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.6))
    ax1.set_xlim(1.5, 1.5e4); ax1.set_ylim(8e-5, 4e4)
    ax1.set_xlabel("序列指标 $k$（对数尺度）", fontsize=10.3); ax1.set_ylabel("Frobenius 范数（对数尺度）", fontsize=10.3)
    ax1.legend(loc="lower left", fontsize=7.6, framealpha=0.95)
    ax1.set_title(r"高阶 CP 秩的边境秩（Border Rank）奇观：$\mathrm{rank}(\mathcal{T})=3$ vs 边境秩 $=2$", fontsize=10.2, fontweight="bold", pad=8)

    # 右图：16×16×16 三阶光滑张量截断 HOSVD 准最优误差界（定理 18.8）
    grid = np.linspace(-1.2, 1.2, TENSOR_N)
    X, Y, Z = np.meshgrid(grid, grid, grid, indexing="ij")
    T_smooth = 1.0 / (0.65 + X**2 + Y**2 + Z**2) + 0.35 * np.sin(1.4 * X * Y) * np.cos(1.3 * Z)
    Us, s_modes = [], []
    for m in range(3):
        Um, sm, _ = np.linalg.svd(mode_n_unfold(T_smooth, m), full_matrices=False)
        Us.append(Um); s_modes.append(sm)

    rs = np.arange(1, HOSVD_R_MAX + 1)
    hosvd_errs, upper_bounds, lower_bounds = [], [], []
    for r in rs:
        P1, P2, P3 = Us[0][:, :r] @ Us[0][:, :r].T, Us[1][:, :r] @ Us[1][:, :r].T, Us[2][:, :r] @ Us[2][:, :r].T
        T_hat = mode_n_product(mode_n_product(mode_n_product(T_smooth, P1, 0), P2, 1), P3, 2)
        hosvd_errs.append(float(np.linalg.norm(T_smooth - T_hat)))
        tail_sq = [float(np.sum(s_modes[m][r:]**2)) for m in range(3)]
        upper_bounds.append(float(np.sqrt(sum(tail_sq))))
        lower_bounds.append(float(np.sqrt(max(tail_sq))))
    hosvd_errs, upper_bounds, lower_bounds = map(np.array, (hosvd_errs, upper_bounds, lower_bounds))

    ax2.semilogy(rs, upper_bounds, "^--", color=PALETTE["orange"], linewidth=2.0, markersize=5.6,
                 label=r"理论平方和上界 $\sqrt{\sum_{n=1}^3\sum_{i>r}(\sigma_i^{(n)})^2} \leq \sqrt{3}\,e_{\mathrm{opt}}$")
    ax2.semilogy(rs, hosvd_errs, "o-", color=PALETTE["blue"], linewidth=2.6, markersize=6.0,
                 label=r"截断 HOSVD 实测误差 $\|\mathcal{T}-\hat{\mathcal{T}}_{\mathrm{HOSVD}}\|_F$")
    ax2.semilogy(rs, lower_bounds, "v--", color=PALETTE["green"], linewidth=2.0, markersize=5.6,
                 label=r"任意秩-$(r,r,r)$ 逼近理论下界 $\max_n \sqrt{\sum_{i>r}(\sigma_i^{(n)})^2}$")
    ax2.fill_between(rs, lower_bounds, upper_bounds, color=PALETTE["blue"], alpha=0.12)
    rel_r6 = hosvd_errs[5] / np.linalg.norm(T_smooth)
    exp_r6 = int(np.floor(np.log10(rel_r6)))
    mant_r6 = rel_r6 / (10.0 ** exp_r6)
    ax2.text(0.04, 0.05,
             "关键对比（稳健性护城河）：\n"
             r"与 CP 边境秩崩盘截然不同，截断 HOSVD 借助三模式正交投影，" + "\n"
             r"误差永远被严丝合缝夹在 $[e_{\mathrm{opt}},\, \sqrt{3}\,e_{\mathrm{opt}}]$ 狭窄带内！" + "\n"
             rf"$r=6$ 时仅需 $12.3\%$ 存储量，相对误差低至 ${mant_r6:.2f} \times 10^{{{exp_r6}}}$！",
             transform=ax2.transAxes, ha="left", va="bottom", fontsize=7.9, color=PALETTE["dark"], linespacing=1.40,
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.96))
    ax2.set_xlim(0.5, HOSVD_R_MAX + 0.5); ax2.set_ylim(2e-8, 30.0); ax2.set_xticks(rs)
    ax2.set_xlabel("截断多重线性秩 $r$（即 $(r, r, r)$）", fontsize=10.3); ax2.set_ylabel("Frobenius 逼近误差（对数尺度）", fontsize=10.3)
    ax2.legend(loc="upper right", fontsize=7.6, framealpha=0.95)
    ax2.set_title(r"截断 HOSVD（Tucker 分解）准最优误差界实证（$16\times 16\times 16$ 张量）", fontsize=10.2, fontweight="bold", pad=8)

    fig.suptitle(r"第 18 章核心直觉（二）：高阶张量的边境秩深渊（CP）与正交截断稳健护栏（HOSVD）", fontsize=13.4, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch18_tensors_border_rank_hosvd.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_kronecker_and_hadamard()
    plot_border_rank_and_hosvd()
```

---

## 7. 本章小结与分级刻意练习

### 核心脉络与 4 条记忆锚点
1. **Hadamard 积与 Schur 正定护城河**：$\mathbf{A}\odot\mathbf{B}$ 看似朴素地逐元素相乘，实则是 Kronecker 积 $\mathbf{A}\otimes\mathbf{B}$ 的正对角主子阵 $\mathbf{J}_m^\top(\mathbf{A}\otimes\mathbf{B})\mathbf{J}_n$；这一血脉关系既 3 行秒证了 **Schur 乘积定理**（正定/半正定封闭），又立刻锁死其全部特征值落于 $[\lambda_{\min}(\mathbf{A})\lambda_{\min}(\mathbf{B}),\, \lambda_{\max}(\mathbf{A})\lambda_{\max}(\mathbf{B})]$！但切记 $\mathrm{rank}(\mathbf{A}\odot\mathbf{B}) \le \mathrm{rank}(\mathbf{A})\mathrm{rank}(\mathbf{B})$ 可以**升秩**！
2. **Kronecker 积、Roth 恒等式与 Khatri-Rao 积**：混合乘积性质 $(\mathbf{A}\otimes\mathbf{B})(\mathbf{C}\otimes\mathbf{D})=(\mathbf{AC})\otimes(\mathbf{BD})$ 是一切推论的总引擎——转置与求逆均**不反序**、特征值两两相乘、行列式指数**交叉**（$\det(\mathbf{A}_{m\times m}\otimes\mathbf{B}_{n\times n})=(\det\mathbf{A})^n(\det\mathbf{B})^m$）；Roth 恒等式 $\mathrm{vec}(\mathbf{AXB})=(\mathbf{B}^\top\otimes\mathbf{A})\mathrm{vec}(\mathbf{X})$ 一招破解 Sylvester/Lyapunov 矩阵方程，而 Khatri-Rao 积凭借神奇的 Gram 坍缩 $(\mathbf{A}\diamond\mathbf{B})^*(\mathbf{A}\diamond\mathbf{B})=(\mathbf{A}^*\mathbf{A})\odot(\mathbf{B}^*\mathbf{B})$ 打通了 CP 最小二乘更新！
3. **张量本质与爱因斯坦缩并**：张量是坐标无关的多重线性映射（泛性质将 $N$-重线性转化为张量积空间 $V_1\otimes\cdots\otimes V_N$ 上的单线性映射，维数满足**乘法律**），$N$ 维数组只是选定基底后的坐标账本；模式-$n$ 展开与模式-$n$ 乘积由式（18.22）~（18.23）与 Kronecker 积完美合流（$N=2$ 退化为 Roth 恒等式！）。
4. **高阶秩的“深渊”与“稳健护栏”**：迈入 $N \ge 3$ 阶后，CP 秩可超过单边维度、实复有别、NP-hard，更出现**边境秩灾难**（低秩集合不闭，最佳低秩 CP 逼近可能根本不存在！）；而 **Tucker / 截断 HOSVD** 以各模式展开矩阵的 SVD 为基石，借可交换正交投影与勾股定理死守 $[e_{\mathrm{opt}},\, \sqrt{N}\,e_{\mathrm{opt}}]$ 准最优安全带！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题
1. **五大高频陷阱体检**（判断正误，假命题必须给出反例或反驳依据！）：
   - （a）若 $\mathbf{A}, \mathbf{B} \in \mathbb{R}^{n\times n}$ 均可逆，则它们的 Hadamard 积 $\mathbf{A}\odot\mathbf{B}$ 也必定可逆；
   - （b）对任意可逆方阵 $\mathbf{A}, \mathbf{B}$，必有 $(\mathbf{A}\otimes\mathbf{B})^{-1} = \mathbf{B}^{-1}\otimes\mathbf{A}^{-1}$；
   - （c）对任意复矩阵 $\mathbf{A}\in\mathbb{C}^{m\times m},\; \mathbf{X}\in\mathbb{C}^{m\times n},\; \mathbf{B}\in\mathbb{C}^{n\times n}$，向量化恒等式为 $\mathrm{vec}(\mathbf{AXB}) = (\mathbf{B}^*\otimes\mathbf{A})\mathrm{vec}(\mathbf{X})$；
   - （d）对任意 $3\times 3\times 3$ 实张量 $\mathcal{T}$，其在实数域上的 CP 秩永远不超过 $3$；
   - （e）对任意 $N$ 阶张量 $\mathcal{T}$ 与任意目标多重线性秩 $(r_1,\dots,r_N)$，截断 HOSVD 必定给出全局最小 Frobenius 逼近误差（即等号 $\|\mathcal{T}-\widehat{\mathcal{T}}_{\mathrm{HOSVD}}\|_F = e_{\mathrm{opt}}$ 恒成立）！
2. **爱因斯坦求和合法性体检**：指出以下哪些表达式在严格爱因斯坦求和约定下**合法**，哪些**非法**，并将合法表达式翻译回标准矩阵/迹/范数符号：
   - （i）$A_{ij}B_{jk}C_{ki}$；（ii）$u_i A_{ij} B_{jk} v_k$；（iii）$A_{ij}B_{ij}C_{ij}$；（iv）$A_{ij}x_j = y_k$。

#### 🟡 计算与手推证明题
3. **Oppenheim 不等式核心特例（Hadamard 积的行列式下界）**：
   设 $\mathbf{A} = (a_{ij}),\; \mathbf{B} = (b_{ij}) \in \mathbb{S}_{++}^n$ 为两个实对称正定矩阵。利用 Ch 16 正定阵性质与定理 18.1，证明以下经典下界：
   - （a）若 $\mathbf{B} = \mathrm{diag}(b_{11},\dots,b_{nn})$ 为正对角阵，验证 $\det(\mathbf{A}\odot\mathbf{B}) = \prod_{i=1}^n (a_{ii}b_{ii}) \ge \det(\mathbf{A})\det(\mathbf{B})$（提示：回忆 Ch 14 练习中的 Hadamard 行列式不等式 $\det(\mathbf{A}) \le \prod a_{ii}$！）；
   - （b）证明对任意 $\mathbf{A}, \mathbf{B} \in \mathbb{S}_{++}^n$，恒有 **$\det(\mathbf{A}\odot\mathbf{B}) \ge \det(\mathbf{A})\,\det(\mathbf{B})$** 吗？*先用 $2\times 2$ 矩阵检验，再证明比它更强的 Oppenheim 不等式（$n=2$ 情形）：*
     $$\det(\mathbf{A}\odot\mathbf{B}) \;\ge\; \det(\mathbf{A})\prod_{i=1}^2 b_{ii} \;\ge\; \det(\mathbf{A})\,\det(\mathbf{B})$$
4. **用 Roth 恒等式 3 行严证迹与 Kronecker 积的经典桥梁**：
   对任意相容矩阵 $\mathbf{A}, \mathbf{B}, \mathbf{C}, \mathbf{D}$，证明：
   $$\mathrm{tr}(\mathbf{A}^\top \mathbf{B} \mathbf{C} \mathbf{D}^\top) = \mathrm{vec}(\mathbf{A})^\top (\mathbf{D}\otimes\mathbf{B})\,\mathrm{vec}(\mathbf{C})$$
   *(注：此公式将在第 4 卷 Ch 23 矩阵微积分推导二阶海森矩阵时频繁亮相！)*
5. **用实/复张量对比手证 $\mathrm{rank}_{\mathbb{C}}(\mathcal{T}) = 2$**：
   考察 $2\times 2\times 2$ 实张量 $\mathcal{T}$，其两个正面切片为 $\mathbf{T}_{::1} = \begin{bmatrix}1 & 0 \\ 0 & 1\end{bmatrix}$ 与 $\mathbf{T}_{::2} = \begin{bmatrix}0 & 1 \\ -1 & 0\end{bmatrix}$。
   - （a）用类似定理 18.7 的行列式反证法证明它在实数域上 **$\mathrm{rank}_{\mathbb{R}}(\mathcal{T}) = 3$**；
   - （b）在复数域 $\mathbb{C}$ 上显式写出它的两个复秩-1 张量之和，证明 **$\mathrm{rank}_{\mathbb{C}}(\mathcal{T}) = 2$**！

#### 🔵 Python 探索与验证题
6. 打开 [`scripts/ch18_kronecker_hadamard_tensors.py`](../scripts/ch18_kronecker_hadamard_tensors.py)：
   - 编写 15 行纯 NumPy 代码实现三阶张量的 **CP-ALS（交替最小二乘）**算法（直接调用式（18.28）的 Khatri-Rao 伪逆公式！），分别在两个张量上做实验：
     1. 一个真实的秩-3 随机张量 $\mathcal{T}_{\text{clean}} = \sum_{r=1}^3 \mathbf{a}_r\circ\mathbf{b}_r\circ\mathbf{c}_r$：观察残差迅速收敛至 $10^{-14}$ 且回收出的因子矩阵在除去列置换与缩放后与真值精确吻合（亲手体验 Kruskal 唯一性！）；
     2. 边境秩张量（例题 18.3），强行设定 $R = 2$ 跑 500 步 CP-ALS：亲眼观察“沼泽停滞（Swamp）”现象——重构误差缓慢下降的同时，因子矩阵的范数不断向无穷大发散！

---

<details>
<summary><strong>点击查看全部练习的分步参考解答（请先独立思考后再展开）</strong></summary>

#### 练习 1 解答
- **（a）假！** 反例：$\mathbf{A} = \begin{bmatrix}1&0\\0&1\end{bmatrix}$ 与 $\mathbf{B} = \begin{bmatrix}0&1\\1&0\end{bmatrix}$ 皆可逆（$\det = \pm 1$），但 $\mathbf{A}\odot\mathbf{B} = \mathbf{O}$ 完全不可逆！
- **（b）假！** Kronecker 积求逆**绝不反序**！正确公式为 $(\mathbf{A}\otimes\mathbf{B})^{-1} = \mathbf{A}^{-1}\otimes\mathbf{B}^{-1}$。反例：取 $\mathbf{A}=2\mathbf{I}_2,\; \mathbf{B}=\mathbf{I}_1$，左侧为 $\frac{1}{2}\mathbf{I}_2$；若二者非交换尺寸不同（如 $2\times 2$ 与 $3\times 3$），甚至元素位置都不匹配！
- **（c）假！** 复矩阵下同样是不带共轭的普通转置 $\mathbf{B}^\top$，而非 $\mathbf{B}^*$！反例：取 $1\times 1$ 复数 $A=1,\; X=1,\; B=i$，左侧 $\mathrm{vec}(AXB) = [i]$，而 $B^* A X = [-i] \neq [i]$！
- **（d）假！** 甚至 $2\times 2\times 2$ 实张量的秩就能达到 $3$，而 $3\times 3\times 3$ 实张量的典型秩可达 $5$！
- **（e）假！** 截断 HOSVD 仅保证 $\sqrt{N}$-准最优（定理 18.8），一般略大于全局最优 $e_{\mathrm{opt}}$（唯有 $N=2$ 矩阵情形由 Eckart-Young 定理保证严格最优！）。在 $N \ge 3$ 时可由交替正交迭代（HOOI）进一步压低 HOSVD 误差。

#### 练习 2 解答
- （i）**合法**：$i, j, k$ 均恰好成对出现两次，全为哑指标，结果为标量 **$\mathrm{tr}(\mathbf{ABC})$**；
- （ii）**合法**：$i, j, k$ 均成对出现两次，结果为标量 **$\mathbf{u}^\top\mathbf{AB}\mathbf{v}$**；
- （iii）**非法**：同一项中下标 $i$ 和 $j$ 各出现了 **3 次**，违背“哑指标只能成对出现两次”铁律！
- （iv）**非法**：左侧自由指标为 $i$，右侧自由指标为 $k$，等式两边自由指标不一致！

#### 练习 3 解答
- （a）当 $\mathbf{B} = \mathrm{diag}(b_{11},\dots,b_{nn})$ 正定时，$\mathbf{A}\odot\mathbf{B} = \mathrm{diag}(a_{11}b_{11},\dots,a_{nn}b_{nn})$，故 $\det(\mathbf{A}\odot\mathbf{B}) = \prod_{i=1}^n a_{ii}b_{ii} = \left(\prod_{i=1}^n a_{ii}\right)\det(\mathbf{B})$。对正定阵 $\mathbf{A} = \mathbf{L}\mathbf{L}^\top$（Ch 16 Cholesky），有 $a_{ii} = \sum_{j\le i} L_{ij}^2 \ge L_{ii}^2$，故 $\prod a_{ii} \ge \prod L_{ii}^2 = \det(\mathbf{A})$（正定阵 Hadamard 行列式不等式），于是 $\det(\mathbf{A}\odot\mathbf{B}) \ge \det(\mathbf{A})\det(\mathbf{B})$！
- （b）对 $n = 2$，设 $\mathbf{A} = \begin{bmatrix}a_{11}&a_{12}\\a_{12}&a_{22}\end{bmatrix} \succ \mathbf{O}$ 与 $\mathbf{B} = \begin{bmatrix}b_{11}&b_{12}\\b_{12}&b_{22}\end{bmatrix} \succ \mathbf{O}$。由正定性知 $a_{11},a_{22},b_{11},b_{22}>0$ 且 $a_{11}a_{22}>a_{12}^2,\; b_{11}b_{22}>b_{12}^2$。直接展开：
  $$\det(\mathbf{A}\odot\mathbf{B}) = a_{11}a_{22}b_{11}b_{22} - a_{12}^2 b_{12}^2 > a_{11}a_{22}b_{11}b_{22} - a_{12}^2(b_{11}b_{22}) = (a_{11}a_{22} - a_{12}^2)\,b_{11}b_{22} = \det(\mathbf{A})\,b_{11}b_{22}$$
  *(此处严格利用了 $b_{12}^2 < b_{11}b_{22}$ 与 $a_{12}^2 \ge 0$！当 $a_{12}=0$ 时取等，故应写 $\ge$。)* 再由 $b_{11}b_{22} \ge b_{11}b_{22}-b_{12}^2 = \det(\mathbf{B})$ 立得：
  $$\det(\mathbf{A}\odot\mathbf{B}) \;\ge\; \det(\mathbf{A})\,b_{11}b_{22} \;\ge\; \det(\mathbf{A})\,\det(\mathbf{B})$$
  *(事实上 Oppenheim 在 1930 年用数学归纳法证明了此不等式对任意维度 $n$ 均成立！)* $\blacksquare$

#### 练习 4 解答
先利用 $\mathrm{vec}$ 保 Frobenius 内积性质 $\mathrm{tr}(\mathbf{A}^\top \mathbf{M}) = \mathrm{vec}(\mathbf{A})^\top \mathrm{vec}(\mathbf{M})$（令 $\mathbf{M} = \mathbf{B}\mathbf{C}\mathbf{D}^\top$），再直接套用 Roth 恒等式（18.10）：
$$\mathrm{tr}(\mathbf{A}^\top \mathbf{B}\mathbf{C}\mathbf{D}^\top) = \mathrm{vec}(\mathbf{A})^\top \mathrm{vec}(\mathbf{B}\mathbf{C}\mathbf{D}^\top) = \mathrm{vec}(\mathbf{A})^\top \big((\mathbf{D}^\top)^\top \otimes \mathbf{B}\big)\,\mathrm{vec}(\mathbf{C}) = \mathrm{vec}(\mathbf{A})^\top (\mathbf{D}\otimes\mathbf{B})\,\mathrm{vec}(\mathbf{C})$$
恰好 1 行（展开 3 步）证毕！$\blacksquare$

#### 练习 5 解答
- **（a）证 $\mathrm{rank}_{\mathbb{R}}(\mathcal{T}) = 3$**：
  1. 首先构造显式的实秩-3 分解以证 $\mathrm{rank}_{\mathbb{R}}(\mathcal{T}) \le 3$：
     $$\mathcal{T} = \mathbf{e}_1\circ\mathbf{e}_1\circ(\mathbf{e}_1-\mathbf{e}_2) + \mathbf{e}_2\circ\mathbf{e}_2\circ(\mathbf{e}_1+\mathbf{e}_2) + (\mathbf{e}_1-\mathbf{e}_2)\circ(\mathbf{e}_1+\mathbf{e}_2)\circ\mathbf{e}_2$$
     验算：第 $1$ 切片 $= \mathbf{e}_1\mathbf{e}_1^\top + \mathbf{e}_2\mathbf{e}_2^\top = \mathbf{I}_2$；第 $2$ 切片 $= -\mathbf{e}_1\mathbf{e}_1^\top + \mathbf{e}_2\mathbf{e}_2^\top + (\mathbf{e}_1\mathbf{e}_1^\top + \mathbf{e}_1\mathbf{e}_2^\top - \mathbf{e}_2\mathbf{e}_1^\top - \mathbf{e}_2\mathbf{e}_2^\top) = \begin{bmatrix}0&1\\-1&0\end{bmatrix}$！完全精确！
  2. 反设 $\mathrm{rank}_{\mathbb{R}}(\mathcal{T}) \le 2$，则二维实矩阵空间 $\mathrm{span}\{\mathbf{T}_{::1}, \mathbf{T}_{::2}\} = \left\{\begin{bmatrix}\alpha & \beta \\ -\beta & \alpha\end{bmatrix} : \alpha, \beta \in \mathbb{R}\right\}$ 中必须存在非零实秩-1 矩阵。但对任意 $(\alpha, \beta) \in \mathbb{R}^2 \setminus \{(0,0)\}$，其行列式为 $\det = \alpha^2 + \beta^2 > 0$——**整个实张成空间里连一个非零秩-1 矩阵都没有！** 彻底矛盾！故 $\mathrm{rank}_{\mathbb{R}}(\mathcal{T}) = 3$！
- **（b）证 $\mathrm{rank}_{\mathbb{C}}(\mathcal{T}) = 2$**：
  一旦进入复数域 $\mathbb{C}$，方程 $\alpha^2 + \beta^2 = 0$ 立刻有了非零解 $\beta = \pm i\alpha$！构造复秩-1 矩阵 $\mathbf{M}_1 = \frac{1}{2}\begin{bmatrix}1\\-i\end{bmatrix}\begin{bmatrix}1 & i\end{bmatrix} = \frac{1}{2}\begin{bmatrix}1 & i \\ -i & 1\end{bmatrix}$ 与 $\mathbf{M}_2 = \overline{\mathbf{M}_1} = \frac{1}{2}\begin{bmatrix}1\\i\end{bmatrix}\begin{bmatrix}1 & -i\end{bmatrix} = \frac{1}{2}\begin{bmatrix}1 & -i \\ i & 1\end{bmatrix}$。立得：
  $$\mathbf{M}_1 + \mathbf{M}_2 = \begin{bmatrix}1 & 0 \\ 0 & 1\end{bmatrix} = \mathbf{T}_{::1}, \qquad -i\mathbf{M}_1 + i\mathbf{M}_2 = \begin{bmatrix}0 & 1 \\ -1 & 0\end{bmatrix} = \mathbf{T}_{::2}$$
  因此复数域上的精确秩-2 分解为：
  $$\mathcal{T} = \frac{1}{2}\begin{bmatrix}1\\-i\end{bmatrix}\circ\begin{bmatrix}1\\i\end{bmatrix}\circ\begin{bmatrix}1\\-i\end{bmatrix} + \frac{1}{2}\begin{bmatrix}1\\i\end{bmatrix}\circ\begin{bmatrix}1\\-i\end{bmatrix}\circ\begin{bmatrix}1\\i\end{bmatrix}$$
  结合 $\mathrm{rank}(\mathbf{T}_{(1)}) = 2$，故 $\mathrm{rank}_{\mathbb{C}}(\mathcal{T}) = 2 < 3 = \mathrm{rank}_{\mathbb{R}}(\mathcal{T})$！$\blacksquare$

#### 练习 6 解答
在干净的秩-3 随机张量上，CP-ALS 通常在 30~80 步内将相对误差压低至 $<10^{-12}$，且将估计因子矩阵列归一化后与真实因子按列做相关矩阵，必为绝对值 $1$ 的置换矩阵（完美印证 Kruskal 唯一性）。而在边境秩张量上强制运行 $R=2$ 的 CP-ALS 时，两个因子向量会趋于几乎完全共线且权值 $|\lambda_1|, |\lambda_2|$ 同步飙升至 $10^3 \sim 10^6$ 以上，误差在沼泽中极其缓慢地拖尾趋零——这就是数值张量计算中著名的“CP 退化（Degeneracy）”现象！

</details>

---

> 🎉 **第 3 卷《线性代数与矩阵论》（Ch 10 ~ Ch 18）圆满收官！**
> 从抽象向量空间八公理出发，我们一路攻克了对偶空间、四大基本子空间、Schur 补与 Woodbury、正交投影与 QR、Schur/Jordan 与矩阵指数、谱定理与 Courant-Fischer 变分、SVD 与 Eckart-Young，直至本章的 Kronecker/Hadamard/Khatri-Rao 与高阶张量代数！
>
> 接下来，我们将正式开启 **第 4 卷《多元微积分、向量分析与矩阵微积分》** 的第一站——**Ch 19：$\mathbb{R}^n$ 的度量拓扑与高维反直觉几何**，不仅会正式为本章“低秩张量集不是闭集”补上严格的开闭集/紧集拓扑语言，更将亲手揭开高维单位球“薄壳集中”与随机向量几乎正交的震撼几何真相！
