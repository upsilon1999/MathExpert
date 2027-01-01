# 第 16 章：谱定理、二次型、正定矩阵与变分刻画

> **第 3 卷 · 线性代数与矩阵论（7 / 9）**

---

## 1. 章节导读与知识坐标

- **前置依赖**：[第 10 章：向量空间、子空间、基与维数](./ch10_vector_spaces_subspaces_basis.md)（Grassmann 维数公式）、[第 12 章：线性方程组、高斯消元、LU 分解与四大子空间](./ch12_linear_systems_lu_four_subspaces.md)（对称阵 $\mathbf{LDL}^\top$ 分解）、[第 13 章：行列式、分块矩阵、Schur 补与 Woodbury 恒等式](./ch13_determinants_schur_woodbury.md)（顺序主子式与分块 LDU）、[第 14 章：内积空间、正交投影与 QR 分解](./ch14_inner_product_orthogonality_qr.md)（正交/酉矩阵与正交投影），以及 [第 15 章：特征值、特征向量、Schur 分解与 Jordan 标准型](./ch15_eigenvalues_schur_jordan.md)（Schur 酉三角化分解 $\mathbf{A}=\mathbf{U}\mathbf{T}\mathbf{U}^*$）。
- **本章核心问题**：
  1. 在上一章里，一般方阵可谓“危机四伏”——可能有复特征值、可能有无法对角化的亏损 Jordan 块、特征向量之间也斜七歪八。为什么只要矩阵满足极简的对称条件（实对称 $\mathbf{A}^\top = \mathbf{A}$ 或复 Hermitian $\mathbf{A}^* = \mathbf{A}$），一切杂病瞬间蒸发，不仅特征值全实、不同特征子空间严格正交，还能用**刚体正交/酉矩阵彻底对角化**（**谱定理**）？
  2. 多元二次函数 $q(\mathbf{x}) = \mathbf{x}^\top\mathbf{A}\mathbf{x}$ 在空间中雕琢出“碗”（正定）、“槽”（半正定）与“马鞍”（不定）三大基本曲面。为什么任意可逆换元（合同变换）虽会改写特征值数值，却绝改不了正/负/零特征值的个数（**Sylvester 惯性定理**）？如何从谱、顺序主子式、Schur 补、唯一平方根与 **Cholesky 分解 $\mathbf{A} = \mathbf{L}\mathbf{L}^\top$** 六条等价路径全面掌控**正定/半正定锥 $\mathbb{S}_{++}^n, \mathbb{S}_+^n$ 与 Loewner 偏序 $\mathbf{A} \succeq \mathbf{B}$**？
  3. 抛开高次特征多项式求根，如何纯粹用优化极值（变分视角！）直接定义并刻画对称矩阵的任意第 $k$ 大特征值（**Rayleigh 商**与 **Courant-Fischer 极小极大定理**）？当对称矩阵叠加对称微扰 $\mathbf{A} + \mathbf{E}$ 或删去一行一列时，为什么全部特征值的漂移都被 **Weyl 不等式** 与 **Cauchy 交错定理** 死死锁住？
- **本章知识清单**：
  - **有限维谱定理（Spectral Theorem）**：Hermitian / 实对称矩阵的特征值全实、异特征子空间正交、借 Ch 15 Schur 分解 3 行秒证酉/实正交对角化、秩-1 正交投影和分解与对称阵函数演算 $f(\mathbf{A})$；
  - **二次型、合同变换与 Sylvester 惯性定理**：一般二次型无损对称化、合同 $\mathbf{S}^\top\mathbf{A}\mathbf{S}$ vs 相似 $\mathbf{P}^{-1}\mathbf{A}\mathbf{P}$ 辨析、子空间维数碰撞法零跳步严证惯性三元组 $(n_+, n_-, n_0)$ 合同不变性；
  - **正定/半正定矩阵六大等价判别法与 Cholesky 分解**：二次型 / 全正特征值 / Sylvester 顺序主子式全正 / 唯一正定平方根 $\mathbf{A}^{1/2}$ / 列满秩 Gram 分解 / **Cholesky 唯一分解 $\mathbf{A}=\mathbf{LL}^\top$** 完整闭环证明，半正定顺序主子式失效反例、**Schur 补正定充要条件**、**Loewner 偏序 $\mathbf{A}\succeq\mathbf{B}$**（严证逆反序律 $\mathbf{B}^{-1}\succeq\mathbf{A}^{-1}$，戳穿平方不保序反例！）；
  - **Rayleigh 商与 Courant-Fischer 极小极大定理**：Rayleigh-Ritz 首尾极值与任意第 $k$ 大特征值的全局 $\max\min$ / $\min\max$ 变分刻画完整证明；
  - **Weyl 特征值扰动不等式与 Cauchy 交错定理**：Weyl 上下界与扰动护栏 $|\lambda_k(\mathbf{A}+\mathbf{E})-\lambda_k(\mathbf{A})| \le \|\mathbf{E}\|_2$、Loewner 谱单调性，以及删去一行一列的 Cauchy 主子阵特征值交错拉链。

---

## 2. 从已知出发：把一元抛物线 $ax^2$ 升格为高维几何地形

在一元微积分（第 07 章）里，决定函数在驻点处是极小值（向上开口抛物线 $ax^2,\; a > 0$）、极平拐点（$a = 0$）还是极大值（向下开口 $a < 0$）的，就是二阶导数 $a = f''(x_0)$ 的正负号！

进入 $n$ 维空间后，二阶泰勒展开的主部变成了一个实对称二次型 $q(\mathbf{x}) = \mathbf{x}^\top\mathbf{A}\mathbf{x}$（对应第 20 章海森矩阵 $\mathbf{H}_f$），多元高斯分布的指数核心也是二次型 $-\frac{1}{2}\mathbf{x}^\top\boldsymbol{\Sigma}^{-1}\mathbf{x}$（第 36 章），图论中的能量泛函则是 $\mathbf{x}^\top\mathbf{L}\mathbf{x} = \sum w_{ij}(x_i - x_j)^2$（第 55 章）。
面对满是交叉项 $2a_{ij}x_i x_j$ 的多元二次函数，**谱定理**相当于一口气把坐标系刚性旋转到它的正交主轴上，瞬间消灭全部交叉项：
$$\mathbf{x}^\top\mathbf{A}\mathbf{x} = \lambda_1 y_1^2 + \lambda_2 y_2^2 + \cdots + \lambda_n y_n^2$$
高维世界的一切曲率秘密，瞬间化归为我们最熟悉的 $n$ 条独立一元抛物线！

---

## 3. 核心直觉与几何图像

### 直觉 1：二次型的三大地形（碗 / 槽 / 马鞍）与正交特征主轴
请凝视后文**图 1**（三联 3D 二次型曲面与底面等高线投影画廊）：
- **① 正定矩阵（蓝碗，$\lambda_1 = 6 > 0,\; \lambda_2 = 1 > 0$）**：沿任意方向离开原点都严格向上爬升，原点是唯一全局极小点；底面等高线是一圈圈同心椭圆，**红实线 $\mathbf{q}_1$（最大特征值主轴）对应最陡方向和椭圆短半轴**，与之严格垂直的**黑虚线 $\mathbf{q}_2$（最小特征值主轴）对应最平缓方向和椭圆长半轴**！
- **② 半正定矩阵（绿槽，$\lambda_1 = 4 > 0,\; \lambda_2 = 0$）**：沿着 $\mathbf{q}_1$ 向上弯曲，但沿着零特征向量 $\mathbf{q}_2$ 方向曲率归零，把整个椭圆碗拉伸成了平底 U 形槽，槽底整条直线 $\mathrm{span}\{\mathbf{q}_2\}$ 上函数值恒为 $0$！
- **③ 不定矩阵（红蓝马鞍，$\lambda_1 = 3 > 0,\; \lambda_2 = -2 < 0$）**：沿红轴 $\mathbf{q}_1$ 向上翘起、沿垂直黑轴 $\mathbf{q}_2$ 向下塌陷，底面等高线化作双曲线，原点是典型的**鞍点**！

### 直觉 2：Rayleigh 商波浪、Weyl 扰动护栏与 Cauchy 交错拉链
再看后文**图 2**：
- **左图（Rayleigh 商极值波浪）**：沿着单位圆 $\mathbf{u}(\theta) = (\cos\theta, \sin\theta)^\top$ 走一圈，测量对称矩阵沿每个方向的“高度” $R_{\mathbf{A}}(\theta) = \mathbf{u}^\top\mathbf{A}\mathbf{u}$，它画出一条极其平滑的余弦波——**波峰精准顶死在最大特征值 $\lambda_1$（对应 $\mathbf{q}_1$），波谷精准卡死在最小特征值 $\lambda_2$（对应正交方向 $\mathbf{q}_2$，与波峰相位恰好相差 $\pi/2$！）**；
- **右图（Weyl 护栏与 Cauchy 拉链）**：给一个 $5 \times 5$ 实对称阵叠加强度为 $t$ 的单位范数对称噪声 $t\mathbf{E}$，全部 5 条真实特征值演化曲线**一步都不敢越出浅色线性护栏锥带 $\lambda_k(\mathbf{A}) \pm t\|\mathbf{E}\|_2$**（与上一章亏损阵微扰爆炸形成鲜明反差——对称矩阵的特征值天生具备 $1$-Lipschitz 级钢铁稳定性！）；而在最左侧 $t < 0$ 的标尺上，删去最后一行一列得到的 $4 \times 4$ 主子阵特征值 $\mu_1, \dots, \mu_4$（橙色菱形）像拉链齿一样严密嵌在原阵的五个特征值间隙里！

---

## 4. 严谨定义、核心定理与无跳步推导

### 4.1 实对称与复 Hermitian 矩阵的谱定理

记 $n$ 阶**实对称矩阵集合**与**复 Hermitian（共轭对称）矩阵集合**分别为：
$$\mathbb{S}^n := \bigl\{\mathbf{A} \in \mathbb{R}^{n \times n} : \mathbf{A}^\top = \mathbf{A}\bigr\}, \qquad \mathbb{H}^n := \bigl\{\mathbf{A} \in \mathbb{C}^{n \times n} : \mathbf{A}^* = \mathbf{A}\bigr\}$$
显然 $\mathbb{S}^n \subset \mathbb{H}^n$。它们在线性代数中的地位宛如实数在复数中的地位——拥有整部矩阵论中最无瑕的谱结构！

**定理 16.1（有限维谱定理，Spectral Theorem）**
1. **（复 Hermitian 版）** 若 $\mathbf{A} \in \mathbb{H}^n$（$\mathbf{A}^* = \mathbf{A}$），则：
   - **（特征值全实）** $\mathbf{A}$ 的全部 $n$ 个特征值均为实数（$\sigma(\mathbf{A}) \subset \mathbb{R}$）；
   - **（特征子空间正交）** 对应不同特征值的特征向量彼此严格正交（$\lambda_i \neq \lambda_j \implies \mathbf{v}_i^*\mathbf{v}_j = 0$）；
   - **（酉对角化）** 存在**酉矩阵** $\mathbf{U} = [\mathbf{u}_1, \dots, \mathbf{u}_n] \in U(n)$ 与**实对角矩阵** $\boldsymbol{\Lambda} = \mathrm{diag}(\lambda_1, \dots, \lambda_n)$，使得：
     $$\mathbf{A} = \mathbf{U}\boldsymbol{\Lambda}\mathbf{U}^* = \sum_{i=1}^{n} \lambda_i\,\mathbf{u}_i\mathbf{u}_i^*$$
2. **（实对称版）** 若 $\mathbf{A} \in \mathbb{S}^n$（$\mathbf{A}^\top = \mathbf{A}$），则特征向量亦可全部取为**实向量**，即存在**实正交矩阵** $\mathbf{Q} = [\mathbf{q}_1, \dots, \mathbf{q}_n] \in O(n)$ 与实对角阵 $\boldsymbol{\Lambda}$，使得：
   $$\mathbf{A} = \mathbf{Q}\boldsymbol{\Lambda}\mathbf{Q}^\top = \sum_{i=1}^{n} \lambda_i\,\mathbf{q}_i\mathbf{q}_i^\top$$

**完整无跳步证明**：
1. **证特征值全实**：设 $\mathbf{Av} = \lambda\mathbf{v}$（$\mathbf{v} \in \mathbb{C}^n \setminus \{\mathbf{0}\}$）。两边左乘 $\mathbf{v}^*$，利用 $\mathbf{A}^* = \mathbf{A}$：
   $$\lambda\,\|\mathbf{v}\|_2^2 = \mathbf{v}^*(\lambda\mathbf{v}) = \mathbf{v}^*\mathbf{A}\mathbf{v} = (\mathbf{A}^*\mathbf{v})^*\mathbf{v} = (\mathbf{Av})^*\mathbf{v} = (\lambda\mathbf{v})^*\mathbf{v} = \bar{\lambda}\,\|\mathbf{v}\|_2^2$$
   因 $\|\mathbf{v}\|_2^2 > 0$，消去即得 $\lambda = \bar{\lambda} \implies \lambda \in \mathbb{R}$！
2. **证异特征值特征向量正交**：设 $\mathbf{Av}_i = \lambda_i\mathbf{v}_i,\; \mathbf{Av}_j = \lambda_j\mathbf{v}_j$ 且 $\lambda_i \neq \lambda_j$（均已证为实数！）。计算 $\mathbf{v}_i^*\mathbf{A}\mathbf{v}_j$ 两条路径：
   $$\lambda_j (\mathbf{v}_i^*\mathbf{v}_j) = \mathbf{v}_i^*(\mathbf{Av}_j) = (\mathbf{A}^*\mathbf{v}_i)^*\mathbf{v}_j = (\mathbf{Av}_i)^*\mathbf{v}_j = \lambda_i (\mathbf{v}_i^*\mathbf{v}_j)$$
   即 $(\lambda_j - \lambda_i)(\mathbf{v}_i^*\mathbf{v}_j) = 0$。因 $\lambda_j \neq \lambda_i$，必有 **$\mathbf{v}_i^*\mathbf{v}_j = 0$**！
3. **证酉对角化（借 Ch 15 Schur 分解 3 行封神！）**：由 Ch 15 定理 15.3，对 $\mathbf{A}$ 作 Schur 酉三角化 $\mathbf{A} = \mathbf{U}\mathbf{T}\mathbf{U}^*$（$\mathbf{U} \in U(n)$，$\mathbf{T}$ 上三角）。两端同取共轭转置并代入 $\mathbf{A}^* = \mathbf{A}$：
   $$\mathbf{U}\mathbf{T}^*\mathbf{U}^* = (\mathbf{U}\mathbf{T}\mathbf{U}^*)^* = \mathbf{A}^* = \mathbf{A} = \mathbf{U}\mathbf{T}\mathbf{U}^* \implies \mathbf{T}^* = \mathbf{T}$$
   因为 $\mathbf{T}$ 是上三角矩阵，$\mathbf{T}^*$ 是下三角矩阵；二者相等意味着 $\mathbf{T}$ 所有非对角元素全为零，且主对角元满足 $\overline{t_{ii}} = t_{ii} \in \mathbb{R}$！故 $\mathbf{T} = \boldsymbol{\Lambda}$ 必为实对角阵，展开列外积即 $\mathbf{A} = \sum_{i=1}^n \lambda_i \mathbf{u}_i\mathbf{u}_i^*$！
4. **证实对称版（确保 $\mathbf{Q}$ 为纯实正交阵！）**：当 $\mathbf{A} \in \mathbb{S}^n$ 时，已证其一切特征值 $\lambda_1 \in \mathbb{R}$。故齐次实方程组 $(\lambda_1\mathbf{I}_n - \mathbf{A})\mathbf{x} = \mathbf{0}$ 系数全实且奇异，必存在非零**实特征向量** $\mathbf{q}_1 \in \mathbb{R}^n$（归一化 $\|\mathbf{q}_1\|_2 = 1$）！于是 Ch 15 Schur 归纳法的每一步（实 Gram-Schmidt 扩充实正交阵 $\mathbf{Q}_1 \in O(n)$、右下块 $\mathbf{A}_1 = \mathbf{V}_1^\top\mathbf{A}\mathbf{V}_1$ 依然保持实对称！）全程停留在 $\mathbb{R}^n$ 内，最终产出纯实正交矩阵 $\mathbf{Q} \in O(n)$ 与实对角阵 $\boldsymbol{\Lambda}$！$\blacksquare$

*(几何本质解读：$\mathbf{A} = \sum_{i=1}^n \lambda_i (\mathbf{q}_i\mathbf{q}_i^\top)$ 把任意实对称算子彻底拆解为 $n$ 个两两正交的一维正交投影算子 $\mathbf{P}_i = \mathbf{q}_i\mathbf{q}_i^\top$ 的加权和！这也自然定义了**对称矩阵的函数演算（Functional Calculus）**：对任意定义在 $\sigma(\mathbf{A})$ 上的标量函数 $f$，定义 $f(\mathbf{A}) := \mathbf{Q}\,\mathrm{diag}(f(\lambda_1),\dots,f(\lambda_n))\,\mathbf{Q}^\top = \sum_{i=1}^n f(\lambda_i)\mathbf{q}_i\mathbf{q}_i^\top$！)*

---

### 4.2 二次型、合同变换与 Sylvester 惯性定理

**定义 16.1（实二次型与合同变换）**
1. 对任意实对称矩阵 $\mathbf{A} \in \mathbb{S}^n$，称二阶齐次多元多项式：
   $$q_{\mathbf{A}}(\mathbf{x}) := \mathbf{x}^\top\mathbf{A}\mathbf{x} = \sum_{i=1}^{n} a_{ii}x_i^2 + 2\sum_{1 \le i < j \le n} a_{ij}x_i x_j$$
   为对应于 $\mathbf{A}$ 的**二次型（Quadratic Form）**。
   *(注：若原本给定的是非对称矩阵 $\mathbf{M}$，因为标量等于自身转置 $\mathbf{x}^\top\mathbf{M}\mathbf{x} = (\mathbf{x}^\top\mathbf{M}\mathbf{x})^\top = \mathbf{x}^\top\mathbf{M}^\top\mathbf{x}$，故恒有 $\mathbf{x}^\top\mathbf{M}\mathbf{x} = \mathbf{x}^\top\left(\frac{\mathbf{M}+\mathbf{M}^\top}{2}\right)\mathbf{x}$！因此任何实二次型都**唯一**对应一个对称矩阵 $\mathbf{A} = \frac{1}{2}(\mathbf{M}+\mathbf{M}^\top) \in \mathbb{S}^n$！)*
2. 对 $\mathbf{A}, \mathbf{B} \in \mathbb{S}^n$，若存在可逆矩阵 $\mathbf{S} \in GL(n, \mathbb{R})$ 使得 **$\mathbf{B} = \mathbf{S}^\top\mathbf{A}\mathbf{S}$**，称 $\mathbf{B}$ 与 $\mathbf{A}$ **合同（Congruent）**（几何上对应可逆坐标代换 $\mathbf{x} = \mathbf{S}\mathbf{y}$ 把二次型变为 $q_{\mathbf{A}}(\mathbf{Sy}) = \mathbf{y}^\top(\mathbf{S}^\top\mathbf{A}\mathbf{S})\mathbf{y}$！）。

> ⚠️ **严防概念混淆：相似 $\mathbf{P}^{-1}\mathbf{A}\mathbf{P}$ vs 合同 $\mathbf{S}^\top\mathbf{A}\mathbf{S}$！**
> 只有当变换矩阵是**正交矩阵**（$\mathbf{S}^{-1} = \mathbf{S}^\top$）时，合同变换才等于相似变换并保持特征值不变！对于一般非正交可逆阵 $\mathbf{S}$，合同变换会**改变特征值的具体数值**（例如取 $\mathbf{A}=\mathbf{I}_2,\; \mathbf{S}=\mathrm{diag}(2, 3)$，合同阵 $\mathbf{S}^\top\mathbf{A}\mathbf{S} = \mathrm{diag}(4, 9)$ 特征值从 $1, 1$ 变成了 $4, 9$！）。但下面这条辉煌定理证明：**合同变换绝不可能改变特征值的正、负、零个数！**

---

**定理 16.2（Sylvester 惯性定理，Sylvester's Law of Inertia）**
对任意实对称矩阵 $\mathbf{A} \in \mathbb{S}^n$，记其**惯性三元组（Inertia）**为 $\mathrm{In}(\mathbf{A}) := \bigl(n_+(\mathbf{A}),\; n_-(\mathbf{A}),\; n_0(\mathbf{A})\bigr)$，分别表示 $\mathbf{A}$ 的正特征值个数、负特征值个数与零特征值个数（均按重数计）。若 $\mathbf{B} = \mathbf{S}^\top\mathbf{A}\mathbf{S}$（$\mathbf{S} \in GL(n, \mathbb{R})$ 可逆），则：
$$\mathrm{In}(\mathbf{B}) = \mathrm{In}(\mathbf{A}), \qquad \text{即 }n_+(\mathbf{B}) = n_+(\mathbf{A}),\;\; n_-(\mathbf{B}) = n_-(\mathbf{A}),\;\; n_0(\mathbf{B}) = n_0(\mathbf{A})$$

**完整无跳步证明（6 行子空间维数碰撞法！）**：
1. **零特征值个数守恒**：因 $\mathbf{S}, \mathbf{S}^\top$ 均可逆，左右乘可逆阵保秩（Ch 12），故 $\mathrm{rank}(\mathbf{B}) = \mathrm{rank}(\mathbf{A})$，进而由谱定理 $n_0(\mathbf{B}) = n - \mathrm{rank}(\mathbf{B}) = n - \mathrm{rank}(\mathbf{A}) = n_0(\mathbf{A})$！
2. **正特征值个数守恒**：记 $p := n_+(\mathbf{A}),\; q := n_+(\mathbf{B})$。借助谱定理分别将 $\mathbf{A}, \mathbf{B}$ 正交对角化：
   - 令 $V_+ \subseteq \mathbb{R}^n$ 为 $\mathbf{A}$ 全部 $p$ 个**正特征值**对应正交特征向量张成的子空间：$\dim V_+ = p$，且对任意非零 $\mathbf{x} = \sum_{i=1}^p c_i \mathbf{q}_i \in V_+$，有 **$\mathbf{x}^\top\mathbf{A}\mathbf{x} = \sum_{i=1}^p \lambda_i c_i^2 > 0$**！
   - 令 $W_{\le 0} \subseteq \mathbb{R}^n$ 为 $\mathbf{B}$ 全部 $n - q$ 个**非正特征值（$\le 0$）**对应正交特征向量张成的子空间：$\dim W_{\le 0} = n - q$，且对任意 $\mathbf{y} \in W_{\le 0}$ 有 $\mathbf{y}^\top\mathbf{B}\mathbf{y} \le 0$。将其通过可逆映射 $\mathbf{S}$ 映入原空间，记 $U := \mathbf{S}(W_{\le 0}) \subseteq \mathbb{R}^n$：因 $\mathbf{S}$ 为线性同构，**$\dim U = n - q$**，且对任意 $\mathbf{x} = \mathbf{Sy} \in U$，有 **$\mathbf{x}^\top\mathbf{A}\mathbf{x} = \mathbf{y}^\top(\mathbf{S}^\top\mathbf{A}\mathbf{S})\mathbf{y} = \mathbf{y}^\top\mathbf{B}\mathbf{y} \le 0$**！
   - **碰撞交集**：绝不存在非零向量 $\mathbf{x} \in V_+ \cap U$（否则 $\mathbf{x}^\top\mathbf{A}\mathbf{x}$ 同时严格大于 $0$ 又小于等于 $0$，矛盾！），故 $V_+ \cap U = \{\mathbf{0}\}$！
   - 套用 Ch 10 Grassmann 维数公式：
     $$p + (n - q) = \dim V_+ + \dim U = \dim(V_+ + U) + \underbrace{\dim(V_+ \cap U)}_{=\,0} \le n \implies p \le q$$
   - 对逆合同关系 $\mathbf{A} = (\mathbf{S}^{-1})^\top\mathbf{B}\mathbf{S}^{-1}$ 互换 $\mathbf{A}, \mathbf{B}$ 角色，对称立得 $q \le p$！故 **$n_+(\mathbf{A}) = n_+(\mathbf{B})$**！
3. **负特征值个数守恒**：$n_-(\mathbf{B}) = n - n_0(\mathbf{B}) - n_+(\mathbf{B}) = n - n_0(\mathbf{A}) - n_+(\mathbf{A}) = n_-(\mathbf{A})$！$\blacksquare$

*(推论：任何实二次型 $\mathbf{x}^\top\mathbf{A}\mathbf{x}$ 都可通过合同变换化成只含 $+1, -1, 0$ 的**规范型** $z_1^2 + \cdots + z_{n_+}^2 - z_{n_++1}^2 - \cdots - z_{n_++n_-}^2$，且 $n_+, n_-$ 唯一决定其几何形态是碗、槽还是马鞍！)*

---

### 4.3 正定/半正定矩阵六大等价判别法、Cholesky 分解与 Loewner 偏序

**定义 16.2（正定 / 半正定矩阵与 Loewner 偏序）**
对实对称矩阵 $\mathbf{A} \in \mathbb{S}^n$（复 Hermitian 矩阵 $\mathbf{A} \in \mathbb{H}^n$ 把 $\mathbf{x}^\top$ 换为 $\mathbf{x}^*$ 完全平行！）：
- 称 $\mathbf{A}$ 为**正定矩阵（Positive Definite, PD）**，记作 $\mathbf{A} \in \mathbb{S}_{++}^n$ 或 **$\mathbf{A} \succ \mathbf{O}$**，若 $\forall \mathbf{x} \in \mathbb{R}^n \setminus \{\mathbf{0}\},\; \mathbf{x}^\top\mathbf{A}\mathbf{x} > 0$；
- 称 $\mathbf{A}$ 为**半正定矩阵（Positive Semidefinite, PSD）**，记作 $\mathbf{A} \in \mathbb{S}_+^n$ 或 **$\mathbf{A} \succeq \mathbf{O}$**，若 $\forall \mathbf{x} \in \mathbb{R}^n,\; \mathbf{x}^\top\mathbf{A}\mathbf{x} \ge 0$；
- 若 $-\mathbf{A} \succ \mathbf{O}$（或 $-\mathbf{A} \succeq \mathbf{O}$），称 $\mathbf{A}$ 为**负定（半负定）**；若既有方向使 $\mathbf{x}^\top\mathbf{A}\mathbf{x} > 0$ 又有方向使 $\mathbf{x}^\top\mathbf{A}\mathbf{x} < 0$，称 $\mathbf{A}$ 为**不定（Indefinite）**；
- 在对称矩阵空间 $\mathbb{S}^n$ 上定义 **Loewner 偏序（Loewner Partial Order）**：
  $$\mathbf{A} \succeq \mathbf{B} \;\stackrel{\triangle}{\iff}\; \mathbf{A} - \mathbf{B} \in \mathbb{S}_+^n, \qquad \mathbf{A} \succ \mathbf{B} \;\stackrel{\triangle}{\iff}\; \mathbf{A} - \mathbf{B} \in \mathbb{S}_{++}^n$$

*(⚠️ 强调约定：虽然非对称阵 $\mathbf{M} = \begin{bmatrix}1&1\\-1&1\end{bmatrix}$ 也满足 $\mathbf{x}^\top\mathbf{M}\mathbf{x} = x_1^2+x_2^2 > 0$，但它有复特征值 $1\pm i$；本教程与国际优化/统计论文严格约定，**$\mathbb{S}_{++}^n, \mathbb{S}_+^n$ 与 $\succeq, \succ$ 仅定义在对称/Hermitian 矩阵上**！)*

---

**定理 16.3（实对称正定矩阵六大等价判别定理与 Cholesky 唯一分解）**
对实对称矩阵 $\mathbf{A} \in \mathbb{S}^n$，以下六个命题两两严格等价：
1. **（二次型正定）** $\forall \mathbf{x} \in \mathbb{R}^n \setminus \{\mathbf{0}\},\; \mathbf{x}^\top\mathbf{A}\mathbf{x} > 0$；
2. **（全正特征谱）** $\mathbf{A}$ 的全部 $n$ 个特征值严格为正：$\lambda_1 \ge \cdots \ge \lambda_n > 0$；
3. **（Sylvester 顺序主子式判别法）** $\mathbf{A}$ 的全部 $n$ 个顺序主子式严格为正：$\Delta_k := \det(\mathbf{A}_{1:k,\; 1:k}) > 0$（$k = 1, \dots, n$）；
4. **（唯一正定平方根）** 存在**唯一**正定矩阵 $\mathbf{A}^{1/2} \in \mathbb{S}_{++}^n$ 满足 $(\mathbf{A}^{1/2})^2 = \mathbf{A}$；
5. **（列满秩 Gram 分解）** 存在列满秩矩阵 $\mathbf{B} \in \mathbb{R}^{m \times n}$（特别地，可逆方阵）使 $\mathbf{A} = \mathbf{B}^\top\mathbf{B}$；
6. **（Cholesky 唯一分解）** 存在**唯一**主对角线元素全部严格为正（$\ell_{ii} > 0$）的下三角矩阵 $\mathbf{L} \in \mathbb{R}^{n \times n}$，使得：
   $$\mathbf{A} = \mathbf{L}\mathbf{L}^\top$$

**完整无跳步闭环证明**：
- **（1）$\iff$（2）**：由谱定理写 $\mathbf{A} = \mathbf{Q}\boldsymbol{\Lambda}\mathbf{Q}^\top$，令 $\mathbf{y} = \mathbf{Q}^\top\mathbf{x}$（$\mathbf{x}\neq\mathbf{0} \iff \mathbf{y}\neq\mathbf{0}$），则 $\mathbf{x}^\top\mathbf{A}\mathbf{x} = \sum_{i=1}^n \lambda_i y_i^2$。若所有 $\lambda_i > 0$ 显然严格正；反之若存在某 $\lambda_k \le 0$，取 $\mathbf{x} = \mathbf{q}_k \neq \mathbf{0}$ 立得 $\mathbf{q}_k^\top\mathbf{A}\mathbf{q}_k = \lambda_k \le 0$ 矛盾！
- **（2）$\implies$（4）（含唯一性严证！）**：
  - *存在*：定义 $\mathbf{R} := \mathbf{Q}\,\mathrm{diag}(\sqrt{\lambda_1}, \dots, \sqrt{\lambda_n})\,\mathbf{Q}^\top$，显然 $\mathbf{R} \in \mathbb{S}_{++}^n$ 且 $\mathbf{R}^2 = \mathbf{Q}\boldsymbol{\Lambda}\mathbf{Q}^\top = \mathbf{A}$！
  - *唯一*：设另有 $\mathbf{X} \in \mathbb{S}_{++}^n$ 满足 $\mathbf{X}^2 = \mathbf{A}$。对 $\mathbf{X}$ 的任一特征对 $\mathbf{Xv} = \mu\mathbf{v}$（由正定知 $\mu > 0$），有 $\mathbf{Av} = \mathbf{X}^2\mathbf{v} = \mu^2\mathbf{v}$！记 $\lambda := \mu^2 > 0$，则 $\mu = +\sqrt{\lambda}$ 唯一确定，且 $\mathbf{v} \in E_\lambda(\mathbf{A})$；由于 $\mathbf{X}$ 的正交特征基张成全空间，将它们按 $\mu^2$ 归类必恰好拼成 $\mathbf{A}$ 的每个特征子空间 $E_\lambda(\mathbf{A})$！故在每个 $E_\lambda(\mathbf{A})$ 上 $\mathbf{X}$ 与 $\mathbf{R}$ 同等于 $\sqrt{\lambda}\mathbf{I}$，从而 $\mathbf{X} = \mathbf{R} = \mathbf{A}^{1/2}$ 唯一确定！
- **（4）$\implies$（5）$\implies$（1）**：令 $\mathbf{B} = \mathbf{A}^{1/2}$（全正特征值故可逆列满秩！）即得（5）；反之若 $\mathbf{A} = \mathbf{B}^\top\mathbf{B}$ 且 $\mathbf{B}$ 列满秩（$\ker\mathbf{B}=\{\mathbf{0}\}$），则对一切 $\mathbf{x} \neq \mathbf{0}$ 有 $\mathbf{x}^\top\mathbf{A}\mathbf{x} = \|\mathbf{Bx}\|_2^2 > 0$！
- **（1）$\implies$（3）**：对任意 $1 \le k \le n$，把 $\mathbf{x}$ 限制为后 $n - k$ 维全零的向量 $\mathbf{x} = (\tilde{\mathbf{x}}^\top, \mathbf{0}^\top)^\top$（$\tilde{\mathbf{x}} \in \mathbb{R}^k \setminus \{\mathbf{0}\}$），立得 $\tilde{\mathbf{x}}^\top \mathbf{A}_k \tilde{\mathbf{x}} = \mathbf{x}^\top\mathbf{A}\mathbf{x} > 0$！故每个顺序主子阵 $\mathbf{A}_k \in \mathbb{S}_{++}^k$ 皆正定，由（1）$\implies$（2）其全部特征值严格为正，从而 $\Delta_k = \det(\mathbf{A}_k) = \prod_{j=1}^k \lambda_j(\mathbf{A}_k) > 0$！
- **（3）$\implies$（6）（无缝闭环 Ch 12 & Ch 13！）**：因全部顺序主子式 $\Delta_1, \dots, \Delta_n > 0$ 皆非零，由 Ch 13 定理 13.8 与 Ch 12 练习 4（对称阵的 $\mathbf{LDL}^\top$ 分解！），存在**唯一**单位下三角阵 $\tilde{\mathbf{L}}$ 与对角阵 $\mathbf{D} = \mathrm{diag}(d_1, \dots, d_n)$ 使 $\mathbf{A} = \tilde{\mathbf{L}}\mathbf{D}\tilde{\mathbf{L}}^\top$，且各主元精准为 $d_k = \Delta_k / \Delta_{k-1} > 0$（记 $\Delta_0 := 1$）！令 $\mathbf{L} := \tilde{\mathbf{L}}\mathbf{D}^{1/2}$，则 $\mathbf{L}$ 下三角、对角元 $\ell_{kk} = \sqrt{d_k} > 0$ 且 $\mathbf{L}\mathbf{L}^\top = \tilde{\mathbf{L}}\mathbf{D}\tilde{\mathbf{L}}^\top = \mathbf{A}$！
  *Cholesky 唯一性*：若另有正对角下三角阵 $\mathbf{L}_2$ 满足 $\mathbf{L}_2\mathbf{L}_2^\top = \mathbf{A}$，把 $\mathbf{L}_2$ 每一列除以其正对角元写成 $\mathbf{L}_2 = \tilde{\mathbf{L}}_2 \mathbf{D}_2^{1/2}$，立得 $\mathbf{A} = \tilde{\mathbf{L}}_2 \mathbf{D}_2 \tilde{\mathbf{L}}_2^\top$；由 $\mathbf{LDL}^\top$ 唯一性必有 $\tilde{\mathbf{L}}_2 = \tilde{\mathbf{L}},\; \mathbf{D}_2 = \mathbf{D} \implies \mathbf{L}_2 = \mathbf{L}$！
- **（6）$\implies$（5）**：令 $\mathbf{B} = \mathbf{L}^\top$（对角全正故可逆），完美闭环！$\blacksquare$

> ⚠️ **两大超级必防血坑！**
> 1. **半正定（PSD）绝不能只检验 $n$ 个顺序主子式 $\Delta_k \ge 0$！**
>    反例：$\mathbf{A} = \begin{bmatrix}0 & 0 \\ 0 & -1\end{bmatrix}$ 的两个顺序主子式 $\Delta_1 = 0 \ge 0,\; \Delta_2 = 0 \ge 0$ 全部非负，但它显然不是半正定矩阵（$(0,1)\mathbf{A}(0,1)^\top = -1 < 0$）！半正定的充要行列式判据必须检查**全部 $2^n - 1$ 个主子式**（任意选相同行/列下标集 $I$ 截出的 $\det(\mathbf{A}_{I, I}) \ge 0$）！
> 2. **Cholesky 分解的工程威力**：计算 $\mathbf{A} = \mathbf{L}\mathbf{L}^\top$ 仅需 **$\frac{1}{3}n^3$ 次浮点运算**（只有高斯消元 LU 分解的一半！），且由于每步开方主元 $\ell_{kk} > 0$ 天然有界（满足 $\sum_{j=1}^k \ell_{kj}^2 = a_{kk}$），**无需任何行交换选主元即可保证绝对数值稳定**——在现代数值库中，“试跑一次 Cholesky 是否遇到负数开方”也是最快判定大矩阵正定性的黄金标准！

---

**推论 16.4（Schur 补正定条件与 Loewner 偏序的深层规律）**
1. **（Schur 补正定充要定理——直通第 50–51 章半定规划 SDP！）**
   对对称分块矩阵 $\mathbf{M} = \begin{bmatrix}\mathbf{A} & \mathbf{B} \\ \mathbf{B}^\top & \mathbf{C}\end{bmatrix} \in \mathbb{S}^{p+q}$：
   $$\mathbf{M} \succ \mathbf{O} \iff \mathbf{A} \succ \mathbf{O} \;\text{ 且 }\; \mathbf{S}_{\mathbf{A}} := \mathbf{C} - \mathbf{B}^\top\mathbf{A}^{-1}\mathbf{B} \succ \mathbf{O}$$
   *(1 行证明：当 $\mathbf{A} \succ \mathbf{O}$ 时 $\mathbf{A}$ 可逆，由 Ch 13 Aitken 分块 LDU，$\mathbf{M} = \mathbf{L}_b\,\mathrm{diag}(\mathbf{A}, \mathbf{S}_{\mathbf{A}})\,\mathbf{L}_b^\top$ 与块对角阵合同，由 Sylvester 惯性定理立证！)*
2. **（Loewner 偏序的基本律与两大反直觉警示！）**
   - $\succeq$ 是 $\mathbb{S}^n$ 上的严格偏序（自反、反对称、传递），且半正定集 $\mathbb{S}_+^n$ 构成**闭凸锥**（$\mathbf{A}, \mathbf{B} \succeq \mathbf{O},\; \alpha, \beta \ge 0 \implies \alpha\mathbf{A} + \beta\mathbf{B} \succeq \mathbf{O}$）；合同变换保序：$\mathbf{A} \succeq \mathbf{B} \implies \mathbf{S}^\top\mathbf{A}\mathbf{S} \succeq \mathbf{S}^\top\mathbf{B}\mathbf{S}$！
   - **逆反序律（严格证明！）**：若 $\mathbf{A} \succeq \mathbf{B} \succ \mathbf{O}$，则必有 **$\mathbf{B}^{-1} \succeq \mathbf{A}^{-1}$**！
     *3 行神证*：在 $\mathbf{A} \succeq \mathbf{B}$ 两端合同左/右乘正定对称阵 $\mathbf{B}^{-1/2}$，令 $\mathbf{X} := \mathbf{B}^{-1/2}\mathbf{A}\mathbf{B}^{-1/2} \in \mathbb{S}_{++}^n$，立得 $\mathbf{X} \succeq \mathbf{I}_n$（即 $\mathbf{X}$ 全部特征值 $\lambda_i \ge 1$！）。于是 $\mathbf{X}^{-1}$ 全部特征值 $1/\lambda_i \le 1$，故 $\mathbf{I}_n \succeq \mathbf{X}^{-1} = \mathbf{B}^{1/2}\mathbf{A}^{-1}\mathbf{B}^{1/2}$！两端再合同乘以 $\mathbf{B}^{-1/2}$ 立得 **$\mathbf{B}^{-1} \succeq \mathbf{A}^{-1}$**！$\blacksquare$
   - **⚠️ 平方不保序陷阱！**：实数里 $a \ge b > 0 \implies a^2 \ge b^2$，但在矩阵 Loewner 偏序里 **$\mathbf{A} \succeq \mathbf{B} \succ \mathbf{O}$ 绝推不出 $\mathbf{A}^2 \succeq \mathbf{B}^2$**！**精妙反例**：取 $\mathbf{B} = \begin{bmatrix}1 & 0 \\ 0 & 2\end{bmatrix} \succ \mathbf{O}$ 与 $\mathbf{A} = \begin{bmatrix}3 & 2 \\ 2 & 4\end{bmatrix} \succ \mathbf{O}$：易验 $\mathbf{A} - \mathbf{B} = \begin{bmatrix}2 & 2 \\ 2 & 2\end{bmatrix} \succeq \mathbf{O}$，但 $\mathbf{A}^2 - \mathbf{B}^2 = \begin{bmatrix}12 & 14 \\ 14 & 16\end{bmatrix}$ 的行列式为 $192 - 196 = -4 < 0$，出现负特征值 $-0.1421$，根本不半正定！（*顺便一提：由 Löwner-Heinz 定理，矩阵幂 $t \mapsto \mathbf{A}^t$ 仅在 $0 \le t \le 1$ 时是算子单调的，例如 $\mathbf{A}^{1/2} \succeq \mathbf{B}^{1/2}$ 永远成立，但一旦 $t > 1$ 就彻底失效！*）

---

### 4.4 Rayleigh 商与 Courant-Fischer 极小极大变分定理

为了把对称矩阵的全部特征值从“代数求根”解放到“极值优化”的世界，我们先把任意 Hermitian（或实对称）矩阵 $\mathbf{A} \in \mathbb{H}^n$ 的全部 $n$ 个实特征值按**降序**排列：
$$\lambda_1(\mathbf{A}) \ge \lambda_2(\mathbf{A}) \ge \cdots \ge \lambda_n(\mathbf{A})$$

> 💡 **论文符号对照**：优化与统计论文大多采用上述**降序**记法 $\lambda_{\max} = \lambda_1 \ge \cdots \ge \lambda_n = \lambda_{\min}$；而图谱理论（如第 55 章图拉普拉斯矩阵 $0 = \lambda_1 \le \lambda_2 \le \cdots \le \lambda_n$）常采用**升序**记法。读论文遇到 $\lambda_k$ 时，务必第一眼确认作者的排序方向！

**定义 16.3（Rayleigh 商，Rayleigh Quotient）**
对 $\mathbf{A} \in \mathbb{H}^n$ 及任意非零向量 $\mathbf{x} \in \mathbb{C}^n \setminus \{\mathbf{0}\}$，定义其 **Rayleigh 商**（必为实数！）为：
$$R_{\mathbf{A}}(\mathbf{x}) := \frac{\mathbf{x}^*\mathbf{A}\mathbf{x}}{\mathbf{x}^*\mathbf{x}} = \left(\frac{\mathbf{x}}{\|\mathbf{x}\|_2}\right)^*\mathbf{A}\left(\frac{\mathbf{x}}{\|\mathbf{x}\|_2}\right) \in \mathbb{R}$$
*(标度不变性：对任何非零标量 $\alpha \neq 0$，$R_{\mathbf{A}}(\alpha\mathbf{x}) = R_{\mathbf{A}}(\mathbf{x})$，故只需在单位球面 $\|\mathbf{u}\|_2 = 1$ 上考察 $\mathbf{u}^*\mathbf{A}\mathbf{u}$！)*

---

**定理 16.5（Rayleigh-Ritz 极值定理与 Courant-Fischer 极小极大定理）**
设 $\mathbf{A} \in \mathbb{H}^n$ 的降序实特征值为 $\lambda_1(\mathbf{A}) \ge \lambda_2(\mathbf{A}) \ge \cdots \ge \lambda_n(\mathbf{A})$。
1. **（Rayleigh-Ritz 首尾极值）**：
   $$\lambda_1(\mathbf{A}) = \max_{\mathbf{x} \neq \mathbf{0}} R_{\mathbf{A}}(\mathbf{x}) = \max_{\|\mathbf{u}\|_2 = 1} \mathbf{u}^*\mathbf{A}\mathbf{u}, \qquad \lambda_n(\mathbf{A}) = \min_{\mathbf{x} \neq \mathbf{0}} R_{\mathbf{A}}(\mathbf{x}) = \min_{\|\mathbf{u}\|_2 = 1} \mathbf{u}^*\mathbf{A}\mathbf{u}$$
2. **（Courant-Fischer-Weyl 极小极大定理——完全无需先求前 $k-1$ 个特征向量的全局变分刻画！）**：对每一个 $k \in \{1, 2, \dots, n\}$，
   $$\lambda_k(\mathbf{A}) = \max_{\substack{S \subseteq \mathbb{C}^n \\ \dim S = k}} \; \min_{\substack{\mathbf{x} \in S \\ \mathbf{x} \neq \mathbf{0}}} R_{\mathbf{A}}(\mathbf{x}) = \min_{\substack{T \subseteq \mathbb{C}^n \\ \dim T = n - k + 1}} \; \max_{\substack{\mathbf{x} \in T \\ \mathbf{x} \neq \mathbf{0}}} R_{\mathbf{A}}(\mathbf{x})$$
   *(实对称矩阵将子空间改为 $S, T \subseteq \mathbb{R}^n$ 完全成立！)*

**完整无跳步证明（维数碰撞黄金两步！）**：
由谱定理（定理 16.1），取对应 $\lambda_1 \ge \cdots \ge \lambda_n$ 的一组标准正交特征基 $\{\mathbf{u}_1, \dots, \mathbf{u}_n\}$。任意非零向量可展开为 $\mathbf{x} = \sum_{i=1}^n c_i \mathbf{u}_i$（$\sum |c_i|^2 > 0$），代入 Rayleigh 商立得加权平均形式：
$$R_{\mathbf{A}}(\mathbf{x}) = \frac{\sum_{i=1}^{n} \lambda_i |c_i|^2}{\sum_{i=1}^{n} |c_i|^2}$$
*(立得 $\lambda_n \le R_{\mathbf{A}}(\mathbf{x}) \le \lambda_1$ 且分别在 $\mathbf{u}_n, \mathbf{u}_1$ 处取等，即证（1）！)*

现证（2）的第一式（$\max\min$）：
- **第一步（证 $\max\min \ge \lambda_k$：构造达标子空间）**：取前 $k$ 个特征向量张成的 $k$ 维子空间 $S^* := \mathrm{span}\{\mathbf{u}_1, \dots, \mathbf{u}_k\}$。对任意非零 $\mathbf{x} = \sum_{i=1}^k c_i \mathbf{u}_i \in S^*$，因 $\lambda_1 \ge \cdots \ge \lambda_k$，立有：
  $$R_{\mathbf{A}}(\mathbf{x}) = \frac{\sum_{i=1}^{k} \lambda_i |c_i|^2}{\sum_{i=1}^{k} |c_i|^2} \ge \frac{\sum_{i=1}^{k} \lambda_k |c_i|^2}{\sum_{i=1}^{k} |c_i|^2} = \lambda_k$$
  且在 $\mathbf{x} = \mathbf{u}_k \in S^*$ 处精准取等，故 $\min_{\mathbf{x}\in S^*\setminus\{\mathbf{0}\}} R_{\mathbf{A}}(\mathbf{x}) = \lambda_k \implies \max_{\dim S = k}\min_{\mathbf{x}\in S\setminus\{\mathbf{0}\}} R_{\mathbf{A}}(\mathbf{x}) \ge \lambda_k$！
- **第二步（证 $\max\min \le \lambda_k$：任意 $k$ 维子空间必与后 $n - k + 1$ 维空间碰撞！）**：定义后 $n - k + 1$ 维特征子空间 $W_k := \mathrm{span}\{\mathbf{u}_k, \mathbf{u}_{k+1}, \dots, \mathbf{u}_n\}$（$\dim W_k = n - k + 1$）。
  对**任意** $k$ 维子空间 $S \subseteq \mathbb{C}^n$，由 Ch 10 Grassmann 维数公式：
  $$\dim(S \cap W_k) = \dim S + \dim W_k - \dim(S + W_k) \ge k + (n - k + 1) - n = 1$$
  故 $S \cap W_k$ 中必存在至少一个**非零交向量** $\mathbf{x}_0 = \sum_{i=k}^n c_i \mathbf{u}_i \neq \mathbf{0}$！因 $\lambda_k \ge \lambda_{k+1} \ge \cdots \ge \lambda_n$，必有：
  $$\min_{\mathbf{x}\in S\setminus\{\mathbf{0}\}} R_{\mathbf{A}}(\mathbf{x}) \le R_{\mathbf{A}}(\mathbf{x}_0) = \frac{\sum_{i=k}^{n} \lambda_i |c_i|^2}{\sum_{i=k}^{n} |c_i|^2} \le \lambda_k$$
  因为这对**一切** $k$ 维子空间 $S$ 均成立，取最大即得 $\max_{\dim S = k}\min_{\mathbf{x}\in S\setminus\{\mathbf{0}\}} R_{\mathbf{A}}(\mathbf{x}) \le \lambda_k$！两界夹死，第一式证毕！

现证（2）的第二式（$\min\max$）：对 $-\mathbf{A}$ 套用刚证好的第一式——注意 $-\mathbf{A}$ 的降序第 $j$ 大特征值恰为 $-\lambda_{n - j + 1}(\mathbf{A})$，令 $j = n - k + 1$ 立得：
$$-\lambda_k(\mathbf{A}) = \lambda_{n-k+1}(-\mathbf{A}) = \max_{\dim T = n - k + 1} \min_{\mathbf{x}\in T\setminus\{\mathbf{0}\}} \bigl(-R_{\mathbf{A}}(\mathbf{x})\bigr) = -\min_{\dim T = n - k + 1} \max_{\mathbf{x}\in T\setminus\{\mathbf{0}\}} R_{\mathbf{A}}(\mathbf{x})$$
两端同乘 $-1$，彻底证毕！$\blacksquare$

*(直觉形象比喻：$\lambda_k = \max_{\dim S=k}\min_{\mathbf{x}\in S} R_{\mathbf{A}}(\mathbf{x})$ 就像一场博弈——你挑一块 $k$ 维“高地” $S$，对手总能在你这块高地里找出最低的洼地；你想让这块高地的“最短板”尽量高，所能做到的最高短板恰好就是 $\lambda_k(\mathbf{A})$！)*

---

### 4.5 Weyl 特征值扰动不等式与 Cauchy 特征值交错定理

有了 Courant-Fischer 极小极大定理，线性代数与矩阵扰动论中最具威力的两条不等式瞬间唾手可得！

**定理 16.6（Weyl 特征值扰动不等式，Weyl's Inequality）**
设 $\mathbf{A}, \mathbf{B} \in \mathbb{H}^n$ 为任意两个 Hermitian（或实对称）矩阵，特征值均降序排列。则：
1. 对一切满足 $1 \le i, j \le n$ 且 $i + j - 1 \le n$ 的指标，有**上界不等式**：
   $$\lambda_{i + j - 1}(\mathbf{A} + \mathbf{B}) \le \lambda_i(\mathbf{A}) + \lambda_j(\mathbf{B})$$
2. 对一切满足 $1 \le i, j \le n$ 且 $i + j - n \ge 1$ 的指标，有**下界不等式**：
   $$\lambda_{i + j - n}(\mathbf{A} + \mathbf{B}) \ge \lambda_i(\mathbf{A}) + \lambda_j(\mathbf{B})$$
3. **（最常用扰动护栏与 Loewner 谱单调性！）** 取 $j = 1$ 与 $j = n$，记对称扰动为 $\mathbf{E} \in \mathbb{H}^n$，则对每一个 $k = 1, \dots, n$：
   $$\lambda_k(\mathbf{A}) + \lambda_n(\mathbf{E}) \;\le\; \lambda_k(\mathbf{A} + \mathbf{E}) \;\le\; \lambda_k(\mathbf{A}) + \lambda_1(\mathbf{E})$$
   特别地：
   - **扰动护栏**：$\bigl|\lambda_k(\mathbf{A} + \mathbf{E}) - \lambda_k(\mathbf{A})\bigr| \le \max\bigl(|\lambda_1(\mathbf{E})|,\; |\lambda_n(\mathbf{E})|\bigr) = \rho(\mathbf{E}) = \|\mathbf{E}\|_2$！
   - **Loewner 谱单调性**：若 $\mathbf{A} \succeq \mathbf{B}$（即 $\mathbf{E} = \mathbf{A} - \mathbf{B} \succeq \mathbf{O}$，故 $\lambda_n(\mathbf{E}) \ge 0$），则对一切 $k = 1, \dots, n$ 恒有 **$\lambda_k(\mathbf{A}) \ge \lambda_k(\mathbf{B})$**！

**完整无跳步证明（Courant-Fischer + 维数碰撞 5 行秒杀！）**：
1. 令 $k := i + j - 1 \in \{1, \dots, n\}$。
   - 在 $\mathbf{A}$ 的标准正交特征基 $\{\mathbf{u}_1, \dots, \mathbf{u}_n\}$ 中，取后 $n - i + 1$ 维子空间 $U_A := \mathrm{span}\{\mathbf{u}_i, \dots, \mathbf{u}_n\}$（其上一切非零向量满足 $R_{\mathbf{A}}(\mathbf{x}) \le \lambda_i(\mathbf{A})$）；
   - 在 $\mathbf{B}$ 的标准正交特征基 $\{\mathbf{w}_1, \dots, \mathbf{w}_n\}$ 中，取后 $n - j + 1$ 维子空间 $U_B := \mathrm{span}\{\mathbf{w}_j, \dots, \mathbf{w}_n\}$（其上一切非零向量满足 $R_{\mathbf{B}}(\mathbf{x}) \le \lambda_j(\mathbf{B})$）。
   - 由 Grassmann 公式估计交空间 $T_0 := U_A \cap U_B$ 的维数：
     $$\dim T_0 \ge (n - i + 1) + (n - j + 1) - n = n - (i + j - 1) + 1 = n - k + 1$$
   - 从 $T_0$ 中任取一个维数恰为 $n - k + 1$ 的子空间 $T \subseteq T_0$。套用 Courant-Fischer 第二式（$\min\max$ 刻画）并利用 $R_{\mathbf{A}+\mathbf{B}}(\mathbf{x}) = R_{\mathbf{A}}(\mathbf{x}) + R_{\mathbf{B}}(\mathbf{x})$：
     $$\lambda_k(\mathbf{A} + \mathbf{B}) \le \max_{\mathbf{x}\in T\setminus\{\mathbf{0}\}} \bigl(R_{\mathbf{A}}(\mathbf{x}) + R_{\mathbf{B}}(\mathbf{x})\bigr) \le \max_{\mathbf{x}\in T\setminus\{\mathbf{0}\}} R_{\mathbf{A}}(\mathbf{x}) + \max_{\mathbf{x}\in T\setminus\{\mathbf{0}\}} R_{\mathbf{B}}(\mathbf{x}) \le \lambda_i(\mathbf{A}) + \lambda_j(\mathbf{B})$$
2. 将上式应用于 $-\mathbf{A}$ 与 $-\mathbf{B}$：令 $i' := n - i + 1,\; j' := n - j + 1$（验证 $i' + j' - 1 = 2n + 1 - i - j \le n \iff i + j - n \ge 1$！），立得：
   $$-\lambda_{i+j-n}(\mathbf{A}+\mathbf{B}) = \lambda_{i'+j'-1}(-\mathbf{A}-\mathbf{B}) \le \lambda_{i'}(-\mathbf{A}) + \lambda_{j'}(-\mathbf{B}) = -\lambda_i(\mathbf{A}) - \lambda_j(\mathbf{B})$$
   两端同乘 $-1$ 即证下界不等式！取 $j = 1$ 与 $j = n$ 立刻得到推论（3）！$\blacksquare$

---

**推论 16.7（Cauchy 特征值交错定理，Cauchy Interlacing Theorem）**
设 $\mathbf{A} \in \mathbb{H}^n$，删去其任意第 $r$ 行和第 $r$ 列后剩下的 $(n - 1) \times (n - 1)$ 主子矩阵记为 $\mathbf{B} \in \mathbb{H}^{n-1}$（降序特征值记作 $\mu_1 \ge \mu_2 \ge \cdots \ge \mu_{n-1}$）。则二者特征值严密交错：
$$\lambda_1(\mathbf{A}) \ge \mu_1 \ge \lambda_2(\mathbf{A}) \ge \mu_2 \ge \cdots \ge \lambda_{n-1}(\mathbf{A}) \ge \mu_{n-1} \ge \lambda_n(\mathbf{A})$$

**完整无跳步证明（3 行直连 Courant-Fischer！）**：
把 $\mathbb{C}^{n-1}$ 等距嵌入为超平面 $H := \{\mathbf{x} \in \mathbb{C}^n : x_r = 0\}$（$\dim H = n - 1$），显然对每个 $\mathbf{x} \in H \setminus \{\mathbf{0}\}$ 去掉第 $r$ 位记为 $\tilde{\mathbf{x}} \in \mathbb{C}^{n-1}$ 后，严格满足 $R_{\mathbf{A}}(\mathbf{x}) = R_{\mathbf{B}}(\tilde{\mathbf{x}})$！
- **证 $\mu_k \le \lambda_k(\mathbf{A})$**：在 Courant-Fischer 第一式中，把候选 $k$ 维子空间从全空间 $\mathbb{C}^n$ 缩小到仅在超平面 $H$ 内挑选，最大值只能变小或不变：
  $$\mu_k = \max_{\substack{S \subseteq H \\ \dim S = k}} \min_{\mathbf{x}\in S\setminus\{\mathbf{0}\}} R_{\mathbf{A}}(\mathbf{x}) \;\le\; \max_{\substack{S \subseteq \mathbb{C}^n \\ \dim S = k}} \min_{\mathbf{x}\in S\setminus\{\mathbf{0}\}} R_{\mathbf{A}}(\mathbf{x}) = \lambda_k(\mathbf{A})$$
- **证 $\mu_k \ge \lambda_{k+1}(\mathbf{A})$**：将刚证完的不等式应用于 $-\mathbf{A}$ 与 $-\mathbf{B}$ 的第 $n - k$ 大特征值：
  $$-\mu_k = \lambda_{n-k}(-\mathbf{B}) \le \lambda_{n-k}(-\mathbf{A}) = -\lambda_{k+1}(\mathbf{A}) \implies \mu_k \ge \lambda_{k+1}(\mathbf{A}) \qquad \blacksquare$$

*(💡 跨章预告：Cauchy 交错定理不仅直接推导出对称矩阵删去任意一行一列保持正定，更是在第 55 章谱图论中刻画“图删去一个顶点后拉普拉斯谱如何变化”的杀手锏！)*

---

## 5. 经典手算例题精讲

### 例题 16.1（实对称矩阵的正交谱分解与二次型主轴标准化）
给定二次型 $q(x_1, x_2) = 5x_1^2 + 4x_1 x_2 + 2x_2^2$：
1. 写出对应的实对称矩阵 $\mathbf{A}$，求出其正交谱分解 $\mathbf{A} = \mathbf{Q}\boldsymbol{\Lambda}\mathbf{Q}^\top$ 与秩-1 投影和；
2. 写出消除交叉项后的标准二次型，并指明椭圆 $q(\mathbf{x}) = 6$ 的两条正交主轴方向与长短半轴长度！

**无跳步解答**：
1. 交叉项系数 $4$ 均分给对称位置得 $\mathbf{A} = \begin{bmatrix} 5 & 2 \\ 2 & 2 \end{bmatrix} \in \mathbb{S}^2$。
   - **求特征值**：$p_{\mathbf{A}}(\lambda) = (\lambda - 5)(\lambda - 2) - 4 = \lambda^2 - 7\lambda + 6 = (\lambda - 6)(\lambda - 1) = 0$，得 **$\lambda_1 = 6,\; \lambda_2 = 1$**（全正，严格正定！）。
   - **求标准正交特征向量**：
     - 对 $\lambda_1 = 6$：$(6\mathbf{I}_2 - \mathbf{A}) = \begin{bmatrix}1 & -2 \\ -2 & 4\end{bmatrix} \implies v_1 = 2v_2$，单位化得 **$\mathbf{q}_1 = \frac{1}{\sqrt{5}}\begin{bmatrix}2 \\ 1\end{bmatrix}$**；
     - 对 $\lambda_2 = 1$：$(1\mathbf{I}_2 - \mathbf{A}) = \begin{bmatrix}-4 & -2 \\ -2 & -1\end{bmatrix} \implies 2v_1 + v_2 = 0$，单位化得 **$\mathbf{q}_2 = \frac{1}{\sqrt{5}}\begin{bmatrix}-1 \\ 2\end{bmatrix}$**！
     *(检验正交性：$\mathbf{q}_1^\top\mathbf{q}_2 = \frac{-2+2}{5} = 0$，且 $\det[\mathbf{q}_1, \mathbf{q}_2] = +1 \implies \mathbf{Q} \in SO(2)$ 是纯刚体旋转！)*
   - **谱分解与秩-1 投影和**：
     $$\mathbf{A} = \underbrace{\frac{1}{\sqrt{5}}\begin{bmatrix}2 & -1 \\ 1 & 2\end{bmatrix}}_{\mathbf{Q}} \begin{bmatrix}6 & 0 \\ 0 & 1\end{bmatrix} \underbrace{\frac{1}{\sqrt{5}}\begin{bmatrix}2 & 1 \\ -1 & 2\end{bmatrix}}_{\mathbf{Q}^\top} = \frac{6}{5}\begin{bmatrix}4 & 2 \\ 2 & 1\end{bmatrix} + \frac{1}{5}\begin{bmatrix}1 & -2 \\ -2 & 4\end{bmatrix}$$
2. **主轴标准化与椭圆半轴**：令正交坐标换元 $\mathbf{y} = \mathbf{Q}^\top\mathbf{x}$，立得标准型 **$q(\mathbf{x}) = 6y_1^2 + y_2^2$**！
   对等高线椭圆 $6y_1^2 + y_2^2 = 6 \iff \frac{y_1^2}{1^2} + \frac{y_2^2}{(\sqrt{6})^2} = 1$：
   - **短半轴**：沿 $\mathbf{q}_1 = \frac{1}{\sqrt{5}}(2, 1)^\top$（最大特征值 $\lambda_1 = 6$ 最陡方向！），长度为 $\sqrt{6/\lambda_1} = \mathbf{1}$；
   - **长半轴**：沿 $\mathbf{q}_2 = \frac{1}{\sqrt{5}}(-1, 2)^\top$（最小特征值 $\lambda_2 = 1$ 最平缓方向！），长度为 $\sqrt{6/\lambda_2} = \mathbf{\sqrt{6}}$！$\blacksquare$

---

### 例题 16.2（$3 \times 3$ 实对称阵的正定性多路体检与 Cholesky 分解 $\mathbf{A} = \mathbf{L}\mathbf{L}^\top$ 手推）
检验下述实对称矩阵是否正定，并完整手推其唯一正对角 Cholesky 分解 $\mathbf{A} = \mathbf{L}\mathbf{L}^\top$：
$$\mathbf{A} = \begin{bmatrix} 4 & 2 & -4 \\ 2 & 10 & 1 \\ -4 & 1 & 9 \end{bmatrix}$$

**无跳步解答**：
1. **Sylvester 顺序主子式体检**：
   - $\Delta_1 = 4 > 0$；
   - $\Delta_2 = \det\begin{bmatrix}4 & 2 \\ 2 & 10\end{bmatrix} = 40 - 4 = 36 > 0$；
   - $\Delta_3 = \det(\mathbf{A}) = 4(90 - 1) - 2(18 + 4) - 4(2 + 40) = 356 - 44 - 168 = 144 > 0$！
   全部三级顺序主子式严格为正 $\implies$ **$\mathbf{A} \in \mathbb{S}_{++}^3$ 严格正定**！
   *(顺手校验 Schur 补：以左上 $2\times 2$ 块 $\mathbf{A}_{11}$ 为主元，右下 $1\times 1$ Schur 补必等于 $\Delta_3/\Delta_2 = 144/36 = \mathbf{4} > 0$！)*
2. **逐列手推 Cholesky 分解 $\mathbf{A} = \mathbf{L}\mathbf{L}^\top$**：设 $\mathbf{L} = \begin{bmatrix}\ell_{11} & 0 & 0 \\ \ell_{21} & \ell_{22} & 0 \\ \ell_{31} & \ell_{32} & \ell_{33}\end{bmatrix}$（$\ell_{ii} > 0$），按 $\mathbf{L}\mathbf{L}^\top$ 逐列比对元素：
   - **第 1 列**：
     - $\ell_{11}^2 = a_{11} = 4 \implies \ell_{11} = \mathbf{2}$；
     - $\ell_{21}\ell_{11} = a_{21} = 2 \implies \ell_{21} = \frac{2}{2} = \mathbf{1}$；
     - $\ell_{31}\ell_{11} = a_{31} = -4 \implies \ell_{31} = \frac{-4}{2} = \mathbf{-2}$！
   - **第 2 列**：
     - $\ell_{21}^2 + \ell_{22}^2 = a_{22} = 10 \implies \ell_{22} = \sqrt{10 - 1^2} = \sqrt{9} = \mathbf{3}$；
     - $\ell_{31}\ell_{21} + \ell_{32}\ell_{22} = a_{32} = 1 \implies (-2)(1) + 3\ell_{32} = 1 \implies \ell_{32} = \mathbf{1}$！
   - **第 3 列**：
     - $\ell_{31}^2 + \ell_{32}^2 + \ell_{33}^2 = a_{33} = 9 \implies \ell_{33} = \sqrt{9 - (-2)^2 - 1^2} = \sqrt{4} = \mathbf{2}$！
   最终得出精确整数 Cholesky 因子：
   $$\mathbf{L} = \begin{bmatrix} 2 & 0 & 0 \\ 1 & 3 & 0 \\ -2 & 1 & 2 \end{bmatrix} \qquad \bigl(\text{核验对角乘积平方：}2^2 = 4 = \Delta_1,\; 2^2\cdot 3^2 = 36 = \Delta_2,\; 2^2\cdot 3^2\cdot 2^2 = 144 = \Delta_3!\bigr) \qquad \blacksquare$$

---

### 例题 16.3（Weyl 扰动护栏速算特征值界 + Loewner 偏序平方反例校验）
1. 给定实对称矩阵 $\mathbf{A} = \mathrm{diag}(5, 2, -1)$ 与对称微扰 $\mathbf{E} = \begin{bmatrix} 0 & 0.3 & 0 \\ 0.3 & 0 & 0.4 \\ 0 & 0.4 & 0 \end{bmatrix}$。不求 $\mathbf{A} + \mathbf{E}$ 的三次特征方程，利用 Weyl 扰动不等式快速框定 $\mathbf{A} + \mathbf{E}$ 全部三个特征值的严格区间，并判断 $\mathbf{A} + \mathbf{E}$ 的正/负惯性指数；
2. 检验 $\mathbf{A}_0 = \begin{bmatrix}3 & 2 \\ 2 & 4\end{bmatrix}$ 与 $\mathbf{B}_0 = \begin{bmatrix}1 & 0 \\ 0 & 2\end{bmatrix}$ 满足 $\mathbf{A}_0 \succeq \mathbf{B}_0 \succ \mathbf{O}$ 但 $\mathbf{A}_0^2 \not\succeq \mathbf{B}_0^2$！

**无跳步解答**：
1. **先求微扰 $\mathbf{E}$ 的精确特征值**：展开 $p_{\mathbf{E}}(\mu) = \det\begin{bmatrix}\mu & -0.3 & 0 \\ -0.3 & \mu & -0.4 \\ 0 & -0.4 & \mu\end{bmatrix} = \mu^3 - (0.3^2 + 0.4^2)\mu = \mu(\mu^2 - 0.25) = 0$，立得 $\sigma(\mathbf{E}) = \{+0.5,\; 0,\; -0.5\}$，故 **$\lambda_1(\mathbf{E}) = 0.5,\; \lambda_3(\mathbf{E}) = -0.5$**！
   - 套用 **Weyl 扰动护栏（定理 16.6（3））** $\lambda_k(\mathbf{A}) - 0.5 \le \lambda_k(\mathbf{A}+\mathbf{E}) \le \lambda_k(\mathbf{A}) + 0.5$：
     $$\lambda_1(\mathbf{A}+\mathbf{E}) \in [4.5,\; 5.5], \qquad \lambda_2(\mathbf{A}+\mathbf{E}) \in [1.5,\; 2.5], \qquad \lambda_3(\mathbf{A}+\mathbf{E}) \in [-1.5,\; -0.5]$$
   - 三个区间完全不跨越零点！故无需任何数值求根，立刻断言 $\mathbf{A} + \mathbf{E}$ 保持严格两正一负（惯性 $(2, 1, 0)$ 且必定可逆）！*(数值核验真谱约为 $5.030,\; 2.023,\; -1.053$，全部稳稳落在护栏内部！)*
2. **检验 Loewner 偏序平方反例**：
   - $\mathbf{B}_0 = \mathrm{diag}(1, 2) \succ \mathbf{O}$；差阵 $\mathbf{A}_0 - \mathbf{B}_0 = \begin{bmatrix}2 & 2 \\ 2 & 2\end{bmatrix} = 2\begin{bmatrix}1\\1\end{bmatrix}\begin{bmatrix}1 & 1\end{bmatrix} \succeq \mathbf{O}$，故 **$\mathbf{A}_0 \succeq \mathbf{B}_0 \succ \mathbf{O}$**！
   - 直接计算平方差：
     $$\mathbf{A}_0^2 - \mathbf{B}_0^2 = \begin{bmatrix} 13 & 14 \\ 14 & 20 \end{bmatrix} - \begin{bmatrix} 1 & 0 \\ 0 & 4 \end{bmatrix} = \begin{bmatrix} 12 & 14 \\ 14 & 16 \end{bmatrix}$$
     其行列式 $\det(\mathbf{A}_0^2 - \mathbf{B}_0^2) = 12 \times 16 - 14^2 = 192 - 196 = -4 < 0$，必有一正一负特征值（约 $28.14$ 与 $-0.142$），故 **$\mathbf{A}_0^2 \not\succeq \mathbf{B}_0^2$**！$\blacksquare$

---

## 6. Python 可视化与数值/符号验证

本节配套脚本 [`scripts/ch16_spectral_theorem_psd_variational.py`](../scripts/ch16_spectral_theorem_psd_variational.py) 在 `mathexpert` Conda 环境中实跑生成两张核心教学配图，并用 SymPy 与 SciPy 全量核验了本章全部例题与定理：
- **图 1** 三联展示正定（蓝椭圆碗）、半正定（绿退化槽）与不定（红蓝双曲马鞍）二次型的 3D 地形、底面等高线投影及严格垂直的正交特征主轴 $\mathbf{q}_1 \perp \mathbf{q}_2$；
- **图 2** 左图绘制单位圆上 Rayleigh 商 $R_{\mathbf{A}}(\theta)$ 的光滑周期波浪，直观锁定波峰 $\lambda_1$ 与波谷 $\lambda_2$ 恰隔 $\pi/2$；右图实测 $5 \times 5$ 对称阵在对称扰动 $t\mathbf{E}$ 下的 5 条真实谱轨迹全部乖乖锁死在 Weyl 锥形护栏内，并在左侧标尺直观呈现 $4 \times 4$ 主子阵特征值的 Cauchy 交错拉链！

![第 16 章核心直觉（一）：实对称二次型 x^T A x 的三大几何形态与正交特征主轴](../assets/ch16_quadratic_forms_gallery.png)

![第 16 章核心直觉（二）：Rayleigh 商极值刻画、Weyl 谱扰动护栏与 Cauchy 交错定理](../assets/ch16_rayleigh_weyl_interlacing.png)

### 完整可独立运行的 Python 脚本（逐行注释对应数学公式）

```python
"""
第 16 章配套脚本：实对称/Hermitian 谱定理、二次型曲面（正定碗 / 半正定槽 / 不定马鞍）、
Cholesky 分解、Loewner 偏序反例、Rayleigh 商、Courant-Fischer 与 Weyl / Cauchy 交错验证。
保存路径：scripts/ch16_spectral_theorem_psd_variational.py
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
MAT_PD = np.array([[5.0, 2.0], [2.0, 2.0]])      # 正定：λ1 = 6, λ2 = 1
MAT_PSD = np.array([[2.0, 2.0], [2.0, 2.0]])     # 半正定：λ1 = 4, λ2 = 0
MAT_INDEF = np.array([[2.0, 2.0], [2.0, -1.0]])  # 不定：λ1 = 3, λ2 = -2
WEYL_DIM = 5
WEYL_T_GRID = np.linspace(0.0, 1.0, 61)
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 16 章谱定理、Cholesky、Loewner 偏序、Weyl 与 Cauchy 交错的全量校验。"""
    print("=" * 84)
    print("第 16 章核心数学命题：SymPy 精确符号与 NumPy / SciPy 数值验证")
    print("=" * 84)

    # 1. 例题 16.1：正交谱分解与秩-1 投影和
    A1 = sp.Matrix([[5, 2], [2, 2]])
    q1, q2 = sp.Matrix([2, 1]) / sp.sqrt(5), sp.Matrix([-1, 2]) / sp.sqrt(5)
    Q1, Lam1 = q1.row_join(q2), sp.diag(6, 1)
    print("[1] 例题 16.1：正交谱分解与秩-1 投影和检验:")
    print(f"    Q^T Q == I_2: {sp.simplify(Q1.T*Q1 - sp.eye(2))==sp.zeros(2)} | "
          f"Q Λ Q^T == A: {sp.simplify(Q1*Lam1*Q1.T - A1)==sp.zeros(2)}")

    # 2. 例题 16.2：顺序主子式、Schur 补与 Cholesky 分解
    A2 = sp.Matrix([[4, 2, -4], [2, 10, 1], [-4, 1, 9]])
    L2_exact = sp.Matrix([[2, 0, 0], [1, 3, 0], [-2, 1, 2]])
    S_schur = A2[2:, 2:] - A2[:2, 2:].T * A2[:2, :2].inv() * A2[:2, 2:]
    print("\n[2] 例题 16.2：顺序主子式、Schur 补与 Cholesky 精确检验:")
    print(f"    Δ_1={A2[:1,:1].det()}, Δ_2={A2[:2,:2].det()}, Δ_3={A2.det()} | Schur 补 = {S_schur.tolist()}")
    print(f"    Cholesky L L^T == A: {L2_exact*L2_exact.T == A2} | SymPy 一致: {A2.cholesky() == L2_exact}")

    # 3. Loewner 偏序：逆反序律 vs 平方不保序反例
    B_lo, A_lo = sp.Matrix([[1, 0], [0, 2]]), sp.Matrix([[3, 2], [2, 4]])
    diff_inv, diff_sq = B_lo.inv() - A_lo.inv(), A_lo**2 - B_lo**2
    print("\n[3] Loewner 偏序深度检验 (A=[[3,2],[2,4]] ⪰ B=[[1,0],[0,2]] ≻ 0):")
    print(f"    B^-1 - A^-1 特征值 = {[round(float(v.evalf()), 4) for v in diff_inv.eigenvals().keys()]}（全 >= 0！）")
    print(f"    A^2 - B^2 行列式 = {diff_sq.det()} < 0, 特征值 = {[round(float(v.evalf()), 4) for v in diff_sq.eigenvals().keys()]}（不保序！）")

    # 4. 例题 16.3：Weyl 扰动区间检验
    A3 = np.diag([5.0, 2.0, -1.0])
    E3 = np.array([[0.0, 0.3, 0.0], [0.3, 0.0, 0.4], [0.0, 0.4, 0.0]])
    eig_A3 = np.sort(np.linalg.eigvalsh(A3))[::-1]
    eig_E3 = np.sort(np.linalg.eigvalsh(E3))[::-1]
    eig_AE3 = np.sort(np.linalg.eigvalsh(A3 + E3))[::-1]
    weyl_ok = all((eig_A3[k] + eig_E3[-1] - 1e-12 <= eig_AE3[k] <= eig_A3[k] + eig_E3[0] + 1e-12) for k in range(3))
    print(f"\n[4] 例题 16.3：Weyl 真谱 = {[round(float(x), 5) for x in eig_AE3]} | 全落护栏内 -> {weyl_ok}")

    # 5. Sylvester 惯性定理 + 正定唯一平方根验证
    rng = np.random.default_rng(16)
    S_inv = rng.standard_normal((4, 4)) + 2.0 * np.eye(4)
    A_ind = np.diag([4.0, 1.5, 0.0, -3.0])
    eigs_cong = np.linalg.eigvalsh(S_inv.T @ A_ind @ S_inv)
    A_sqrt = linalg.sqrtm(np.array(A2.tolist(), dtype=float))
    print(f"\n[5] Sylvester 惯性守恒 (n+, n-, n0) = ({int(np.sum(eigs_cong>1e-10))}, {int(np.sum(eigs_cong<-1e-10))}, {int(np.sum(np.abs(eigs_cong)<=1e-10))}) | "
          f"平方根残差 = {np.linalg.norm(A_sqrt @ A_sqrt - np.array(A2.tolist(), dtype=float), 'fro'):.2e}")
    print("=" * 84)


def plot_quadratic_forms_gallery() -> None:
    """绘制图 1：三联 3D 二次型曲面（正定碗 / 半正定槽 / 不定马鞍）+ 底部等高线与正交主轴。"""
    apply_style()
    fig = plt.figure(figsize=(16.0, 5.8))
    configs = [
        (MAT_PD, "① 正定矩阵（碗状抛物面）", r"$\mathbf{A}=\left[5,2;\;2,2\right]$，$\lambda_1=6,\;\lambda_2=1$", "Blues", (-1.5, 1.5), (-3.0, 14.0), -3.0),
        (MAT_PSD, "② 半正定矩阵（退化抛物槽）", r"$\mathbf{A}=\left[2,2;\;2,2\right]$，$\lambda_1=4,\;\lambda_2=0$", "Greens", (-1.5, 1.5), (-3.0, 14.0), -3.0),
        (MAT_INDEF, "③ 不定矩阵（双曲马鞍面）", r"$\mathbf{A}=\left[2,2;\;2,-1\right]$，$\lambda_1=3,\;\lambda_2=-2$", "coolwarm", (-1.5, 1.5), (-9.0, 9.0), -9.0),
    ]
    for idx, (M, title_main, subtitle_tex, cmap_name, lim_xy, lim_z, z_off) in enumerate(configs, start=1):
        ax = fig.add_subplot(1, 3, idx, projection="3d")
        grid = np.linspace(lim_xy[0], lim_xy[1], 65)
        X, Y = np.meshgrid(grid, grid)
        Z = M[0, 0] * X**2 + 2.0 * M[0, 1] * X * Y + M[1, 1] * Y**2
        ax.plot_surface(X, Y, np.clip(Z, lim_z[0] + 0.5, lim_z[1]), cmap=cmap_name, alpha=0.76, edgecolor="none", antialiased=True)
        ax.contour(X, Y, Z, levels=9, zdir="z", offset=z_off, cmap=cmap_name, linewidths=1.35)

        eigvals, eigvecs = np.linalg.eigh(M)
        order = np.argsort(eigvals)[::-1]
        q1, q2 = eigvecs[:, order[0]], eigvecs[:, order[1]]
        if q1[0] < 0: q1 = -q1
        if q2[1] < 0: q2 = -q2
        scale_a = 1.25
        ax.plot([-scale_a * q1[0], scale_a * q1[0]], [-scale_a * q1[1], scale_a * q1[1]], [z_off, z_off], color=PALETTE["red"], linewidth=2.4, zorder=10)
        ax.plot([-scale_a * q2[0], scale_a * q2[0]], [-scale_a * q2[1], scale_a * q2[1]], [z_off, z_off], color=PALETTE["dark"], linewidth=2.2, linestyle="--", zorder=10)
        ax.text(scale_a * q1[0] * 1.08, scale_a * q1[1] * 1.08, z_off + 0.25, r"$\mathbf{q}_1$", color=PALETTE["red"], fontsize=9.8, fontweight="bold")
        ax.text(-scale_a * q2[0] * 1.12, -scale_a * q2[1] * 1.12, z_off + 0.25, r"$\mathbf{q}_2$", color=PALETTE["dark"], fontsize=9.8, fontweight="bold")
        ax.scatter([0.0], [0.0], [0.0], color=PALETTE["red"], s=45, zorder=12)
        ax.set_xlim(lim_xy); ax.set_ylim(lim_xy); ax.set_zlim(lim_z)
        ax.set_xlabel("$x_1$", fontsize=9.5, labelpad=2); ax.set_ylabel("$x_2$", fontsize=9.5, labelpad=2); ax.set_zlabel(r"$\mathbf{x}^\top\mathbf{A}\mathbf{x}$", fontsize=9.5, labelpad=2)
        ax.view_init(elev=25, azim=-55)
        ax.set_title(f"{title_main}\n{subtitle_tex}", fontsize=9.8, fontweight="bold", pad=6)

    fig.suptitle(r"第 16 章核心直觉（一）：实对称二次型 $\mathbf{x}^\top\mathbf{A}\mathbf{x}$ 的三大几何形态与正交特征主轴", fontsize=13.4, fontweight="bold", y=0.99)
    fig.text(0.50, 0.01, r"底面红实线 $\mathbf{q}_1$ = 最大特征值主轴（上升最陡 / 椭圆短半轴），黑虚线 $\mathbf{q}_2 \perp \mathbf{q}_1$ = 最小特征值主轴（最平缓 / 槽底零谷 / 马鞍下弯方向）",
             ha="center", va="bottom", fontsize=9.0, color="#334155", fontweight="bold")
    fig.tight_layout(rect=[0.0, 0.04, 1.0, 0.94])
    save_fig(fig, "ch16_quadratic_forms_gallery.png")
    plt.close(fig)


def plot_rayleigh_weyl_interlacing() -> None:
    """绘制图 2：左图单位圆上 Rayleigh 商极值波浪 + 右图 Weyl 扰动护栏与 Cauchy 交错拉链。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.4), gridspec_kw={"width_ratios": [1.0, 1.08]})

    thetas = np.linspace(0.0, 2.0 * np.pi, 400)
    U_circ = np.vstack([np.cos(thetas), np.sin(thetas)])
    R_pd = np.sum(U_circ * (MAT_PD @ U_circ), axis=0)
    R_ind = np.sum(U_circ * (MAT_INDEF @ U_circ), axis=0)

    ax1.plot(thetas, R_pd, "-", color=PALETTE["blue"], linewidth=2.6, label=r"正定阵 $\mathbf{A}_{\mathrm{PD}}=[5,2;\;2,2]$（$\lambda_1=6,\;\lambda_2=1$）")
    ax1.plot(thetas, R_ind, "-", color=PALETTE["red"], linewidth=2.4, label=r"不定阵 $\mathbf{A}_{\mathrm{indef}}=[2,2;\;2,-1]$（$\lambda_1=3,\;\lambda_2=-2$）")
    for y_l, col, ls in [(6.0, PALETTE["blue"], "--"), (1.0, PALETTE["blue"], ":"), (3.0, PALETTE["red"], "--"), (-2.0, PALETTE["red"], ":")]:
        ax1.axhline(y_l, color=col, linestyle=ls, alpha=0.50, linewidth=1.3)
    ax1.axhline(0.0, color="#94a3b8", linewidth=1.0)

    th1_pd = float(np.arctan2(1.0, 2.0))
    th2_pd = th1_pd + 0.5 * np.pi
    th2_ind = float(np.arctan2(2.0, -1.0))
    ax1.scatter([th1_pd, th2_pd], [6.0, 1.0], color=PALETTE["blue"], s=68, zorder=7)
    ax1.scatter([th2_ind], [-2.0], color=PALETTE["red"], s=68, zorder=7)
    ax1.annotate(r"波峰精准卡死 $\lambda_1 = 6$" + "\n" + r"方向 $\mathbf{q}_1 = (2,1)^\top/\sqrt{5}$", xy=(th1_pd, 6.0), xytext=(th1_pd + 0.65, 6.45),
                 fontsize=8.2, fontweight="bold", color=PALETTE["blue"], bbox=dict(boxstyle="round,pad=0.20", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.5))
    ax1.annotate(r"波谷卡死 $\lambda_2 = 1$" + "\n" + r"正交轴 $\theta_2 = \theta_1 + \frac{\pi}{2}$", xy=(th2_pd, 1.0), xytext=(th2_pd + 0.45, 0.10),
                 fontsize=8.1, fontweight="bold", color=PALETTE["blue"], bbox=dict(boxstyle="round,pad=0.20", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.5))
    ax1.annotate(r"不定阵波谷 $\lambda_2 = -2 < 0$", xy=(th2_ind, -2.0), xytext=(th2_ind + 0.65, -2.55),
                 fontsize=8.2, fontweight="bold", color=PALETTE["red"], bbox=dict(boxstyle="round,pad=0.18", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5))
    ax1.set_xticks([0, np.pi/2, np.pi, 1.5*np.pi, 2*np.pi]); ax1.set_xticklabels(["$0$", r"$\pi/2$", r"$\pi$", r"$3\pi/2$", r"$2\pi$"])
    ax1.set_xlim(0.0, 2.0 * np.pi); ax1.set_ylim(-3.1, 7.6)
    ax1.set_xlabel(r"单位向量方向角 $\theta$（$\mathbf{u}(\theta) = (\cos\theta, \sin\theta)^\top$）", fontsize=10.3)
    ax1.set_ylabel(r"Rayleigh 商 $R_{\mathbf{A}}(\theta) = \mathbf{u}^\top\mathbf{A}\mathbf{u}$", fontsize=10.3)
    ax1.legend(loc="upper right", fontsize=8.0, framealpha=0.95)
    ax1.set_title(r"Rayleigh-Ritz 变分极值：波峰/波谷即最大/最小特征值", fontsize=10.5, fontweight="bold", pad=8)

    rng = np.random.default_rng(1616)
    Q_rand, _ = np.linalg.qr(rng.standard_normal((WEYL_DIM, WEYL_DIM)))
    base_eigs = np.array([8.0, 5.2, 2.6, -0.4, -3.2])
    A0 = 0.5 * (Q_rand @ np.diag(base_eigs) @ Q_rand.T + (Q_rand @ np.diag(base_eigs) @ Q_rand.T).T)
    M_noise = rng.standard_normal((WEYL_DIM, WEYL_DIM))
    E_sym = 0.5 * (M_noise + M_noise.T)
    E_sym = E_sym / np.linalg.norm(E_sym, 2)

    ts = WEYL_T_GRID
    trajs = np.array([np.sort(np.linalg.eigvalsh(A0 + t_val * E_sym))[::-1] for t_val in ts])
    eigs_sub = np.sort(np.linalg.eigvalsh(A0[:4, :4]))[::-1]

    colors_5 = [PALETTE["blue"], PALETTE["teal"], PALETTE["green"], PALETTE["purple"], PALETTE["red"]]
    for k in range(WEYL_DIM):
        c_k = colors_5[k]
        ax2.fill_between(ts, base_eigs[k] - ts, base_eigs[k] + ts, color=c_k, alpha=0.14, zorder=1)
        ax2.plot(ts, base_eigs[k] + ts, "--", color=c_k, alpha=0.45, linewidth=1.0, zorder=2)
        ax2.plot(ts, base_eigs[k] - ts, "--", color=c_k, alpha=0.45, linewidth=1.0, zorder=2)
        ax2.plot(ts, trajs[:, k], "-", color=c_k, linewidth=2.3, zorder=5, label=(r"真实谱轨迹 $\lambda_k(\mathbf{A}+t\mathbf{E})$（共 5 支）" if k == 0 else None))
        ax2.scatter([0.0], [base_eigs[k]], color=c_k, s=50, zorder=7)
        ax2.text(-0.04, base_eigs[k], rf"$\lambda_{k+1}$", ha="right", va="center", fontsize=8.8, fontweight="bold", color=c_k)

    ax2.axvline(0.0, color="#64748b", linewidth=1.2, zorder=3)
    ax2.scatter(np.full(4, -0.115), eigs_sub, marker="D", color=PALETTE["orange"], s=58, edgecolors="#9a3412", linewidths=0.9, zorder=8,
                label=r"$4\times 4$ 主子阵特征值 $\mu_1,\dots,\mu_4$（Cauchy 交错！）")
    for m_idx, mu_val in enumerate(eigs_sub):
        ax2.plot([-0.115, 0.0], [mu_val, mu_val], color=PALETTE["orange"], linestyle=":", linewidth=1.0, alpha=0.75)
        ax2.text(-0.155, mu_val, rf"$\mu_{m_idx+1}$", ha="right", va="center", fontsize=8.4, fontweight="bold", color="#c2410c")
    ax2.fill_between([], [], [], color=PALETTE["gray"], alpha=0.22, label=r"Weyl 扰动护栏带 $\lambda_k(\mathbf{A}) \pm t\|\mathbf{E}\|_2$")
    ax2.text(0.98, 0.04, r"Weyl 护栏：$|\lambda_k(\mathbf{A}+t\mathbf{E}) - \lambda_k(\mathbf{A})| \leq t\|\mathbf{E}\|_2$" + "\n" +
             r"Cauchy 拉链：$\lambda_1 \geq \mu_1 \geq \lambda_2 \geq \mu_2 \geq \cdots \geq \mu_4 \geq \lambda_5$",
             transform=ax2.transAxes, ha="right", va="bottom", fontsize=8.1, color=PALETTE["dark"], linespacing=1.42,
             bbox=dict(boxstyle="round,pad=0.26", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.96))
    ax2.set_xlim(-0.24, 1.04); ax2.set_ylim(-5.1, 10.6)
    ax2.set_xlabel(r"对称扰动强度 $t$（固定 $\|\mathbf{E}\|_2 = 1$；左侧 $t<0$ 标尺示 Cauchy 交错）", fontsize=10.0)
    ax2.set_ylabel("实特征值", fontsize=10.3)
    ax2.legend(loc="upper left", fontsize=7.9, framealpha=0.95)
    ax2.set_title("Weyl 扰动护栏实测与 Cauchy 特征值交错拉链（$5\\times 5$ 对称阵）", fontsize=10.5, fontweight="bold", pad=8)

    fig.suptitle(r"第 16 章核心直觉（二）：Rayleigh 商极值刻画、Weyl 谱扰动护栏与 Cauchy 交错定理", fontsize=13.4, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch16_rayleigh_weyl_interlacing.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_quadratic_forms_gallery()
    plot_rayleigh_weyl_interlacing()
```

---

## 7. 本章小结与分级刻意练习

### 核心脉络与 4 条记忆锚点
1. **对称/Hermitian = 完美谱世界**：只需 $\mathbf{A}^* = \mathbf{A}$，Ch 15 Schur 酉三角化立刻坍缩成实对角阵——特征值全实、不同特征子空间正交、永不亏损、可拆为正交投影秩-1 和 $\mathbf{A} = \sum \lambda_i \mathbf{q}_i\mathbf{q}_i^\top$。
2. **合同保惯性，六路锁正定**：可逆换元 $\mathbf{S}^\top\mathbf{A}\mathbf{S}$ 虽会改动特征值大小，但 **Sylvester 惯性定理**死死守住 $(n_+, n_-, n_0)$ 不变；实对称阵正定（碗）等价于特征值全正、顺序主子式全正、唯一正定平方根 $\mathbf{A}^{1/2}$、列满秩 Gram 阵与无须选主元即可稳健计算的 **Cholesky 分解 $\mathbf{A} = \mathbf{L}\mathbf{L}^\top$**（切记半正定不可只看顺序主子式！）。
3. **Schur 补与 Loewner 偏序律**：对称分块正定等价于左上块正定且其 Schur 补正定；Loewner 偏序 $\mathbf{A} \succeq \mathbf{B} \succ \mathbf{O}$ 保证逆反序 $\mathbf{B}^{-1} \succeq \mathbf{A}^{-1}$ 与逐阶特征值单调 $\lambda_k(\mathbf{A}) \ge \lambda_k(\mathbf{B})$，但**绝不保证平方保序 $\mathbf{A}^2 \succeq \mathbf{B}^2$**！
4. **变分刻画是谱不等式的核反应堆**：借助 **Rayleigh 商** 与 **Courant-Fischer 极小极大定理**，摆脱多项式求根的枷锁，仅靠维数碰撞便 5 行拿下 **Weyl 扰动护栏 $|\lambda_k(\mathbf{A}+\mathbf{E}) - \lambda_k(\mathbf{A})| \le \|\mathbf{E}\|_2$** 与 **Cauchy 主子阵交错拉链**！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题
1. **五大高频陷阱体检**（判断正误，假命题必须给出具体反例！）：
   - （a）只要实对称矩阵 $\mathbf{A} \in \mathbb{S}^n$ 的全部 $n$ 个顺序主子式满足 $\Delta_k \ge 0$，则 $\mathbf{A}$ 必定半正定；
   - （b）若两实对称矩阵 $\mathbf{A}, \mathbf{B} \in \mathbb{S}^n$ 合同（$\mathbf{B} = \mathbf{S}^\top\mathbf{A}\mathbf{S}$），则它们拥有完全相同的特征值；
   - （c）若实对称正定矩阵满足 $\mathbf{A} \succ \mathbf{B} \succ \mathbf{O}$，则对一切 $k = 1, \dots, n$ 必有 $\lambda_k(\mathbf{A}) > \lambda_k(\mathbf{B})$；
   - （d）若 $\mathbf{A} \in \mathbb{S}_{++}^n$ 正定，则其任意主对角元素必严格大于 $0$（$a_{ii} > 0$），且整张矩阵中绝对值最大的元素必定落在主对角线上！
   - （e）若 $\mathbf{A}, \mathbf{B} \in \mathbb{S}_{++}^n$ 都是正定矩阵，则它们的乘积 $\mathbf{A}\mathbf{B}$ 也必是对称正定矩阵！
2. **用 Cauchy 交错定理秒判迹与极值**：设实对称矩阵 $\mathbf{A} \in \mathbb{S}^n$ 的对角元为 $a_{11}, \dots, a_{nn}$。证明对任意 $i \in \{1, \dots, n\}$，恒有 $\lambda_n(\mathbf{A}) \le a_{ii} \le \lambda_1(\mathbf{A})$！（*提示：1 行用 Rayleigh 商取标准基 $\mathbf{e}_i$！*）

#### 🟡 计算与手推证明题
3. **证明练习 1（d）中正定矩阵的“对角元统治定理”**：
   设 $\mathbf{A} = (a_{ij}) \in \mathbb{S}_{++}^n$。证明：
   - （a）对一切 $i \in \{1, \dots, n\}$，$a_{ii} > 0$；
   - （b）对一切 $i \neq j$，严格满足 **$|a_{ij}| < \sqrt{a_{ii} a_{jj}} \le \max(a_{ii}, a_{jj})$**，从而 $\mathbf{A}$ 中绝对值最大的元素必定位于主对角线上！
   *(提示：考察 $2 \times 2$ 主子阵 $\begin{bmatrix}a_{ii} & a_{ij} \\ a_{ij} & a_{jj}\end{bmatrix}$ 的正定性！)*
4. **广义特征值与两对称矩阵的同时合同对角化！**
   设 $\mathbf{A} \in \mathbb{S}_{++}^n$（正定！）且 $\mathbf{B} \in \mathbb{S}^n$（任意实对称！）。证明存在可逆矩阵 $\mathbf{S} \in GL(n, \mathbb{R})$（通常非正交！），使得 $\mathbf{S}$ **同时**将 $\mathbf{A}$ 合同化为单位阵、将 $\mathbf{B}$ 合同化为实对角阵：
   $$\mathbf{S}^\top \mathbf{A} \mathbf{S} = \mathbf{I}_n, \qquad \mathbf{S}^\top \mathbf{B} \mathbf{S} = \boldsymbol{\Lambda}$$
   *(提示：先用 $\mathbf{A}^{-1/2}$ 合同变换把 $\mathbf{A}$ 白化为 $\mathbf{I}_n$，再对对称阵 $\mathbf{A}^{-1/2}\mathbf{B}\mathbf{A}^{-1/2}$ 套用谱定理！此定理正是多元统计**广义 Rayleigh 商 $\frac{\mathbf{x}^\top\mathbf{B}\mathbf{x}}{\mathbf{x}^\top\mathbf{A}\mathbf{x}}$**与判别分析的纯数学引擎！)*
5. **用谱定理证明正定矩阵的 Frobenius 迹不等式与行列式下界**：
   设 $\mathbf{A} \in \mathbb{S}_{++}^n$。借助 $\mathbf{A}$ 的特征值 $\lambda_1, \dots, \lambda_n > 0$ 与算术-几何均值不等式（AM-GM）证明：
   $$\det(\mathbf{A}) \le \left(\frac{\mathrm{tr}(\mathbf{A})}{n}\right)^n, \qquad \mathrm{tr}(\mathbf{A})\,\mathrm{tr}(\mathbf{A}^{-1}) \ge n^2$$
   并给出两条不等式分别取等的充要条件！

#### 🔵 Python 探索与验证题
6. 打开 [`scripts/ch16_spectral_theorem_psd_variational.py`](../scripts/ch16_spectral_theorem_psd_variational.py)：
   - 自己手写一个 10 行循环的纯 NumPy Cholesky 分解函数 `my_cholesky(A)`（按例题 16.2 的递推公式 $\ell_{jj} = \sqrt{a_{jj} - \sum_{k<j}\ell_{jk}^2},\; \ell_{ij} = \frac{1}{\ell_{jj}}(a_{ij} - \sum_{k<j}\ell_{ik}\ell_{jk})$），在随机正定矩阵 $\mathbf{A} = \mathbf{B}^\top\mathbf{B} + \mathbf{I}_{50}$ 上校验与 `np.linalg.cholesky(A)` 的误差 $< 10^{-14}$，再实测对比它与 `scipy.linalg.lu` 在 $n = 1500$ 下的耗时优势（理论约快 2 倍！）；
   - 随机生成 $1000$ 组满足 $\mathbf{A} \succeq \mathbf{B} \succ \mathbf{O}$ 的 $4 \times 4$ 矩阵，验证 **Löwner-Heinz 算子单调性** $\mathbf{A}^{1/2} \succeq \mathbf{B}^{1/2}$ 100% 成立，同时统计 $\mathbf{A}^2 \succeq \mathbf{B}^2$ 失效的比例！

---

<details>
<summary><strong>点击查看全部练习的分步参考解答（请先独立思考后再展开）</strong></summary>

#### 练习 1 解答
- **（a）假！** 反例：$\mathbf{A} = \begin{bmatrix}0 & 0 \\ 0 & -1\end{bmatrix}$，$\Delta_1 = 0 \ge 0,\; \Delta_2 = 0 \ge 0$，但 $\mathbf{A}$ 是半负定而非半正定！
- **（b）假！** 合同仅保正/负/零惯性个数，不保特征值数值！反例：$\mathbf{A} = \mathbf{I}_2$（特征值 $1, 1$）与 $\mathbf{B} = (2\mathbf{I}_2)^\top \mathbf{I}_2 (2\mathbf{I}_2) = 4\mathbf{I}_2$（特征值 $4, 4$）合同但特征值不同！
- **（c）真！** 令 $\mathbf{E} := \mathbf{A} - \mathbf{B} \succ \mathbf{O}$，故 $\lambda_n(\mathbf{E}) > 0$！由 Weyl 下界（定理 16.6（3）），$\lambda_k(\mathbf{A}) = \lambda_k(\mathbf{B} + \mathbf{E}) \ge \lambda_k(\mathbf{B}) + \lambda_n(\mathbf{E}) > \lambda_k(\mathbf{B})$！
- **（d）真！** 详见练习 3 的完整证明！
- **（e）假！** 正定矩阵乘积甚至**未必对称**（除非 $\mathbf{AB} = \mathbf{BA}$）！反例：$\mathbf{A} = \begin{bmatrix}2 & 1 \\ 1 & 2\end{bmatrix},\; \mathbf{B} = \begin{bmatrix}1 & 0 \\ 0 & 2\end{bmatrix}$ 均正定，但 $\mathbf{AB} = \begin{bmatrix}2 & 2 \\ 1 & 4\end{bmatrix}$ 根本不对称！（*附注：尽管 $\mathbf{AB}$ 未必对称，但因 $\mathbf{AB}$ 相似于对称正定阵 $\mathbf{A}^{1/2}\mathbf{B}\mathbf{A}^{1/2}$，$\mathbf{AB}$ 的特征值仍必然全部为严格正实数！*）

#### 练习 2 解答
将第 $i$ 个标准基单位向量 $\mathbf{e}_i$ 代入 Rayleigh 商：$R_{\mathbf{A}}(\mathbf{e}_i) = \mathbf{e}_i^\top\mathbf{A}\mathbf{e}_i = a_{ii}$。直接由 Rayleigh-Ritz 极值定理（定理 16.5（1）），立得 $\lambda_n(\mathbf{A}) \le R_{\mathbf{A}}(\mathbf{e}_i) = a_{ii} \le \lambda_1(\mathbf{A})$！$\blacksquare$

#### 练习 3 解答
- **（a）**：取非零标准基向量 $\mathbf{e}_i$，由正定性立得 $a_{ii} = \mathbf{e}_i^\top\mathbf{A}\mathbf{e}_i > 0$！
- **（b）**：对任意 $i \neq j$，把 $\mathbf{x}$ 限制为仅在第 $i, j$ 位取非零实数 $t_1, t_2$ 的向量，得 $2 \times 2$ 主子阵 $\mathbf{M}_{ij} = \begin{bmatrix}a_{ii} & a_{ij} \\ a_{ij} & a_{jj}\end{bmatrix}$ 必正定！故其行列式严格为正：
  $$\det(\mathbf{M}_{ij}) = a_{ii}a_{jj} - a_{ij}^2 > 0 \implies |a_{ij}| < \sqrt{a_{ii}a_{jj}} \le \max(a_{ii}, a_{jj})$$
  由此任何非对角元绝对值均**严格小于**至少一个对角元，故整张矩阵中绝对值最大的元素必位于主对角线上！$\blacksquare$

#### 练习 4 解答
因 $\mathbf{A} \in \mathbb{S}_{++}^n$ 正定，由定理 16.3（4）存在唯一对称正定平方根 $\mathbf{A}^{1/2}$ 及其对称正定逆 $\mathbf{A}^{-1/2}$！
构造矩阵 $\tilde{\mathbf{B}} := \mathbf{A}^{-1/2}\mathbf{B}\mathbf{A}^{-1/2}$：验证对称性 $\tilde{\mathbf{B}}^\top = (\mathbf{A}^{-1/2})^\top\mathbf{B}^\top(\mathbf{A}^{-1/2})^\top = \mathbf{A}^{-1/2}\mathbf{B}\mathbf{A}^{-1/2} = \tilde{\mathbf{B}}$！
对实对称阵 $\tilde{\mathbf{B}} \in \mathbb{S}^n$ 套用谱定理，存在实正交矩阵 $\mathbf{Q} \in O(n)$ 与实对角阵 $\boldsymbol{\Lambda}$ 使 $\mathbf{Q}^\top\tilde{\mathbf{B}}\mathbf{Q} = \boldsymbol{\Lambda}$！
令可逆矩阵 **$\mathbf{S} := \mathbf{A}^{-1/2}\mathbf{Q}$**，直接验证两条合同变换：
$$\mathbf{S}^\top\mathbf{A}\mathbf{S} = \mathbf{Q}^\top\mathbf{A}^{-1/2}\mathbf{A}\mathbf{A}^{-1/2}\mathbf{Q} = \mathbf{Q}^\top\mathbf{I}_n\mathbf{Q} = \mathbf{I}_n, \qquad \mathbf{S}^\top\mathbf{B}\mathbf{S} = \mathbf{Q}^\top(\mathbf{A}^{-1/2}\mathbf{B}\mathbf{A}^{-1/2})\mathbf{Q} = \mathbf{Q}^\top\tilde{\mathbf{B}}\mathbf{Q} = \boldsymbol{\Lambda} \qquad \blacksquare$$

#### 练习 5 解答
设 $\mathbf{A} \in \mathbb{S}_{++}^n$ 的特征值为 $\lambda_1, \dots, \lambda_n > 0$，则 $\mathrm{tr}(\mathbf{A}) = \sum \lambda_i,\; \det(\mathbf{A}) = \prod \lambda_i,\; \mathrm{tr}(\mathbf{A}^{-1}) = \sum \frac{1}{\lambda_i}$！
1. 由 $n$ 元 AM-GM 不等式：$\bigl(\prod_{i=1}^n \lambda_i\bigr)^{1/n} \le \frac{1}{n}\sum_{i=1}^n \lambda_i$，两边取 $n$ 次方即得 $\det(\mathbf{A}) \le \left(\frac{\mathrm{tr}(\mathbf{A})}{n}\right)^n$；
2. 对正向量 $(\sqrt{\lambda_1}, \dots, \sqrt{\lambda_n})^\top$ 与 $(1/\sqrt{\lambda_1}, \dots, 1/\sqrt{\lambda_n})^\top$ 套用 Ch 14 Cauchy-Schwarz 不等式：
   $$\mathrm{tr}(\mathbf{A})\,\mathrm{tr}(\mathbf{A}^{-1}) = \left(\sum_{i=1}^n \lambda_i\right)\left(\sum_{i=1}^n \frac{1}{\lambda_i}\right) \ge \left(\sum_{i=1}^n \sqrt{\lambda_i}\cdot\frac{1}{\sqrt{\lambda_i}}\right)^2 = n^2$$
3. **取等充要条件**：两式均当且仅当全部特征值相等 $\lambda_1 = \cdots = \lambda_n = c > 0$ 时取等，由谱定理 $\mathbf{A} = \mathbf{Q}(c\mathbf{I}_n)\mathbf{Q}^\top = c\mathbf{I}_n$（即 $\mathbf{A}$ 是正数量矩阵）！$\blacksquare$

#### 练习 6 解答
在 $n = 1500$ 的随机对称正定矩阵上，底层 BLAS/LAPACK 的 Cholesky 分解（`scipy.linalg.cholesky`，约 $\frac{1}{3}n^3$ 运算）实测通常比一般 PLU 分解（约 $\frac{2}{3}n^3$ 运算 + 行置换访存开销）快 **2~3 倍**！在 1000 组非交换正定随机对 $\mathbf{A} \succeq \mathbf{B} \succ \mathbf{O}$ 实验中，平方根算子单调 $\mathbf{A}^{1/2} \succeq \mathbf{B}^{1/2}$ 的通过率精准为 **100%**，而平方 $\mathbf{A}^2 \succeq \mathbf{B}^2$ 在高概率下会产生负特征值而失效！

</details>
