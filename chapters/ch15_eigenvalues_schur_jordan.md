# 第 15 章：特征值、特征向量、Schur 分解与 Jordan 标准型

> **第 3 卷 · 线性代数与矩阵论（6 / 9）**

---

## 1. 章节导读与知识坐标

- **前置依赖**：[第 04 章：复数代数、欧拉公式与三角/双曲函数](./ch04_complex_euler_hyperbolic.md)（代数基本定理与实多项式共轭成对）、[第 05 章：数列极限、级数收敛与自然常数 $e$](./ch05_sequences_series_e.md)（无穷级数绝对收敛）、[第 11 章：线性映射、矩阵表示、基变换与对偶空间](./ch11_linear_maps_matrices_dual.md)（相似变换 $\mathbf{P}^{-1}\mathbf{A}\mathbf{P}$ 与迹循环不变性）、[第 13 章：行列式、分块矩阵、Schur 补与 Woodbury 恒等式](./ch13_determinants_schur_woodbury.md)（分块三角行列式与 Sylvester 恒等式），以及 [第 14 章：内积空间、正交投影与 QR 分解](./ch14_inner_product_orthogonality_qr.md)（正交/酉矩阵与 Gram-Schmidt）。
- **本章核心问题**：
  1. 一个 $n \times n$ 线性变换 $\mathbf{A}$ 会把空间里绝大多数向量拧弯、甩偏，但它往往暗藏着几根极其珍贵的“定海神针”方向——**特征向量（Eigenvector）**——沿着它们方向丝毫不偏转，只作纯粹标量缩放（**特征值，Eigenvalue**）。为什么实矩阵有时必须跨进复数域 $\mathbb{C}$ 才能看全它的谱？为什么迹等于全部特征值之和、行列式等于全部特征值之积？
  2. 并非每个方阵都有足够多的特征向量来拼成基底（比如剪切矩阵 $\begin{bmatrix}1&1\\0&1\end{bmatrix}$ 只有一条不变直线！）。当相似对角化失效时，哪两座丰碑能**无条件统御一切复方阵**——既能用保长酉矩阵把任何方阵化为上三角（**Schur 酉三角化分解**，顺手 5 行零漏洞秒证 **Cayley-Hamilton 定理**！），又能用广义特征向量链把任意矩阵压成最简洁的分块阶梯（**Jordan 标准型**）？
  3. 如何精准刻画任意方阵高次幂 $\mathbf{A}^k$ 的长期命运（谱半径 $\rho(\mathbf{A}) < 1$）、亏损块引发的短期**瞬态暴涨**，以及连续演化核心工具**矩阵指数 $e^{t\mathbf{A}}$**？为什么元素严格为正的矩阵（如马尔可夫转移与网络中心性算子）必然拥有一个**唯一单重、严格为正、模长独占鳌头**的主特征值（**Perron-Frobenius 定理**）？
- **本章知识清单**：
  - **特征值、特征向量与特征多项式**：定义、特征子空间、谱与谱半径、特征多项式相似不变性、**迹与行列式的特征值表达**，以及由 Ch 13 Sylvester 恒等式推出的**$\mathbf{UV}$ 与 $\mathbf{VU}$ 同非零谱定理**；
  - **重数与相似对角化**：代数重数 $m_a(\lambda)$ 与几何重数 $m_g(\lambda)$、互异特征值特征向量线性无关、**$1 \le m_g(\lambda) \le m_a(\lambda)$**、相似对角化充要条件与亏损矩阵反例；
  - **Schur 酉三角化分解与 Cayley-Hamilton 定理**：$\mathbf{A} = \mathbf{U}\mathbf{T}\mathbf{U}^*$ 归纳构造证明、戳穿“代入 $\lambda=\mathbf{A}$”伪证陷阱，并用 Schur 分解 5 行严证 **$p_{\mathbf{A}}(\mathbf{A}) = \mathbf{O}$**；
  - **Jordan 标准型**：Jordan 块 $\mathbf{J}_m(\lambda) = \lambda\mathbf{I}_m + \mathbf{N}_m$、广义特征向量链、广义特征子空间直和与幂零核升链分解、**Jordan 块尺寸精准计数公式**，以及 Jordan 的数值病态性 vs Schur 的工业稳健性；
  - **矩阵幂次与矩阵指数 $e^{t\mathbf{A}}$**：谱半径收敛充要定理（$\mathbf{A}^k \to \mathbf{O} \iff \rho(\mathbf{A}) < 1$）、亏损块瞬态增长、Frobenius 范数次乘性证 $e^{\mathbf{A}}$ 普遍收敛、可交换加法律（附非交换反例）、**Jacobi 行列式公式 $\det(e^{\mathbf{A}}) = e^{\mathrm{tr}(\mathbf{A})}$** 与 Jordan 块矩阵指数闭式；
  - **Perron-Frobenius 定理**：严格正矩阵的主正特征值存在性（Collatz-Wielandt 证明脉络）、正左/右特征向量、严格谱隙 $|\lambda| < r$、秩-1 归一化极限 $(\mathbf{A}/r)^k \to \mathbf{v}\mathbf{w}^\top$，以及不可约周期非负矩阵反例。

---

## 2. 从已知出发：寻找线性变换的“天然主轴”

回想第 11 章学过的**相似矩阵 $\mathbf{B} = \mathbf{P}^{-1}\mathbf{A}\mathbf{P}$**：它告诉我们，同一个线性算子在不同基底下会呈现出截然不同的矩阵面貌！当时我们就在追问一个核心问题：**面对一个满眼非零数字、错综复杂的 $n \times n$ 矩阵 $\mathbf{A}$，能不能换一套最聪明的坐标系 $\mathbf{P}$，让 $\mathbf{A}$ 在这套新坐标系下彻底“解耦”，化成一个干干净净的对角矩阵 $\boldsymbol{\Lambda}$？**

一旦找到这样的坐标系 $\mathbf{A} = \mathbf{P}\boldsymbol{\Lambda}\mathbf{P}^{-1}$，一切让人头疼的高次幂、递推与微分方程瞬间沦为小学算术：
$$\mathbf{A}^k = \mathbf{P}\boldsymbol{\Lambda}^k\mathbf{P}^{-1}, \qquad e^{t\mathbf{A}} = \mathbf{P}\,\mathrm{diag}(e^{\lambda_1 t}, \dots, e^{\lambda_n t})\,\mathbf{P}^{-1}$$
而这套神奇坐标系的每一根坐标轴 $\mathbf{v}_i$，正是满足 **$\mathbf{A}\mathbf{v}_i = \lambda_i \mathbf{v}_i$** 的特征向量！本章将带你走完从“理想对角化”到“一般上三角化（Schur）”再到“亏损块剖析（Jordan）”与“正矩阵单极统治（Perron-Frobenius）”的完整谱理论大厦。

---

## 3. 核心直觉与几何图像

### 直觉 1：特征向量 = 变换下绝不偏转的“主干轴”，谱比决定幂次统治速度
请凝视后文**图 1**：
- **左图（不变方向 vs 偏转方向）**：矩阵 $\mathbf{A} = \begin{bmatrix}4 & 1 \\ 2 & 3\end{bmatrix}$ 把灰虚线单位圆拉伸压扁成蓝色倾斜椭圆。普通橙色单位向量 $\mathbf{u}$ 经 $\mathbf{A}$ 作用变成紫色向量 $\mathbf{Au}$，方向被明显甩偏了一个大角度；唯独落在红色直线 $\mathrm{span}\{\mathbf{v}_1\}$ 与绿色直线 $\mathrm{span}\{\mathbf{v}_2\}$ 上的箭头**方向丝毫未偏**，仅仅顺着原直线纯拉长了 $5$ 倍和 $2$ 倍！
- **右图（幂迭代的指数湮灭）**：如果反复把 $\mathbf{A}$ 乘在任意初始向量 $\mathbf{x}_0 = c_1\mathbf{v}_1 + c_2\mathbf{v}_2$ 上，第 $k$ 步结果为 $\mathbf{A}^k\mathbf{x}_0 = \lambda_1^k\bigl[c_1\mathbf{v}_1 + c_2(\lambda_2/\lambda_1)^k\mathbf{v}_2\bigr]$。只要最大模特征值占优（$|\lambda_1| > |\lambda_2|$）且初值含主分量（$c_1 \neq 0$），副分量就被**谱比 $|\lambda_2/\lambda_1|^k$** 以指数级碾压归零！图 1 右图清楚印证：谱比 $0.40$ 的蓝线像激光一样 25 步直逼 $10^{-11}$，而谱比 $0.85$ 的橙线爬行缓慢。

### 直觉 2：亏损 Jordan 块的“短期暴涨陷阱”与 Perron-Frobenius 的“圆周孤星”
再看后文**图 2**：
- **左图（同为 $\rho = 0.90 < 1$，命运却天差地别！）**：虽然三个 $3 \times 3$ 矩阵的谱半径都是 $0.90 < 1$（长期必然都归零！），但可对角化纯缩放阵 $0.9\mathbf{I}_3$ 从第一步起就老老实实单调指数衰减；而亏损 Jordan 块 $\mathbf{J}_3(0.9)$ 因为超对角线的耦合移位项 $\mathbf{N}$ 催生了二项式多项式因子 $\frac{k(k-1)}{2}0.9^{k-2}$，短期内竟然先**暴涨到 28.8 倍（强耦合版更是飙升至 114.4 倍！）**，直到 $k = 19$ 之后才被 $0.9^k$ 压死！这是读懂动力系统与优化收敛论文中“非正规矩阵瞬态增长”的关键直觉！
- **右图（Perron-Frobenius 复平面谱图景）**：把一个 $6 \times 6$ 严格正矩阵的全部特征值点在复平面上，唯一的红色大五角星 $r = \rho(\mathbf{A}) > 0$ 孤傲地站在外圆正实轴顶点，其余 5 个特征值全部乖乖缩在内圆里，中间留出宽阔的**严格谱隙 $\Delta = 0.77$**；反观仅仅非负但带有周期性的循环置换阵（橙色空心菱形），6 个特征值均匀贴满外圆周，谱隙归零，幂次永远震荡不收敛！

---

## 4. 严谨定义、核心定理与无跳步推导

### 4.1 特征值、特征向量、特征多项式与迹/行列式表达

因为实系数多项式在 $\mathbb{R}$ 上未必有实根，而在 $\mathbb{C}$ 上由代数基本定理（Ch 04）必能完全分解为 $n$ 个一次因式，**研究一般方阵的特征值理论天然在复数域 $\mathbb{C}$ 上展开**（实方阵视为 $\mathbb{R}^{n\times n} \subset \mathbb{C}^{n\times n}$ 的特例）。

**定义 15.1（特征值、特征向量、特征子空间、谱与谱半径）**
设方阵 $\mathbf{A} \in \mathbb{C}^{n \times n}$。
1. 若存在标量 $\lambda \in \mathbb{C}$ 与**非零列向量** $\mathbf{v} \in \mathbb{C}^n \setminus \{\mathbf{0}\}$ 满足：
   $$\mathbf{A}\mathbf{v} = \lambda\mathbf{v} \iff (\lambda\mathbf{I}_n - \mathbf{A})\mathbf{v} = \mathbf{0}$$
   则称 $\lambda$ 为 $\mathbf{A}$ 的**特征值（Eigenvalue）**，$\mathbf{v}$ 为对应于 $\lambda$ 的**特征向量（Eigenvector）**；
2. 对每个特征值 $\lambda$，称非零子空间 **$E_\lambda(\mathbf{A}) := \ker(\lambda\mathbf{I}_n - \mathbf{A})$** 为 $\lambda$ 对应的**特征子空间（Eigenspace）**；
3. $\mathbf{A}$ 的全部特征值集合称为 $\mathbf{A}$ 的**谱（Spectrum）**，记作 $\sigma(\mathbf{A})$；其中最大模长称为 $\mathbf{A}$ 的**谱半径（Spectral Radius）**：
   $$\rho(\mathbf{A}) := \max_{\lambda \in \sigma(\mathbf{A})} |\lambda|$$
4. 由 Ch 13 可逆性判据，$\ker(\lambda\mathbf{I}_n - \mathbf{A}) \neq \{\mathbf{0}\} \iff \det(\lambda\mathbf{I}_n - \mathbf{A}) = 0$。称首一 $n$ 次多项式：
   $$p_{\mathbf{A}}(\lambda) := \det(\lambda\mathbf{I}_n - \mathbf{A})$$
   为 $\mathbf{A}$ 的**特征多项式（Characteristic Polynomial）**。

> 💡 **论文符号对照**：部分教材将特征多项式写作 $\det(\mathbf{A} - \lambda\mathbf{I}_n) = (-1)^n p_{\mathbf{A}}(\lambda)$。两者仅仅相差常数因子 $(-1)^n$，根与重数完全相同；本教程统一采用首一形式 $p_{\mathbf{A}}(\lambda) = \det(\lambda\mathbf{I}_n - \mathbf{A}) = \lambda^n + c_{n-1}\lambda^{n-1} + \cdots + c_0$（最高次项系数恒为 $+1$）。

> ⚠️ **两大初学必防陷阱**：
> 1. **特征向量绝不可以是零向量 $\mathbf{0}$**（因为 $\mathbf{A}\mathbf{0} = \lambda\mathbf{0}$ 对任意 $\lambda$ 恒成立，毫无筛选信息！）；但**特征值 $\lambda = 0$ 完全合法**——事实上，$0 \in \sigma(\mathbf{A}) \iff \ker(\mathbf{A}) \neq \{\mathbf{0}\} \iff \det(\mathbf{A}) = 0 \iff \mathbf{A}$ 奇异不可逆！
> 2. **实矩阵在 $\mathbb{R}$ 上可能一个实特征值都没有！** 最简反例：$90^\circ$ 旋转矩阵 $\mathbf{R}(\frac{\pi}{2}) = \begin{bmatrix}0 & -1 \\ 1 & 0\end{bmatrix}$，实平面上每条直线都被转过 $90^\circ$，无任何不变实直线；其 $p(\lambda) = \lambda^2 + 1 = 0$ 在 $\mathbb{C}$ 中解出一对共轭复特征值 $\lambda = \pm i$（一般实矩阵的复特征值及复特征向量必共轭成对出现：$\mathbf{Av} = \lambda\mathbf{v} \implies \mathbf{A}\bar{\mathbf{v}} = \bar{\lambda}\bar{\mathbf{v}}$！）。

---

**定理 15.1（特征多项式相似不变性、迹/行列式公式与 $\mathbf{UV}/\mathbf{VU}$ 同非零谱）**
设 $\mathbf{A} \in \mathbb{C}^{n \times n}$ 的 $n$ 个复特征值（按代数重数重复计）为 $\lambda_1, \dots, \lambda_n$：
1. **（相似不变性）** 若 $\mathbf{B} = \mathbf{P}^{-1}\mathbf{A}\mathbf{P}$，则 $p_{\mathbf{B}}(\lambda) \equiv p_{\mathbf{A}}(\lambda)$，故相似矩阵拥有完全相同的特征值（含重数）；且 $\mathbf{v}$ 是 $\mathbf{A}$ 的特征向量 $\iff \mathbf{P}^{-1}\mathbf{v}$ 是 $\mathbf{B}$ 对应同一特征值的特征向量！
2. **（迹与行列式的特征值表达）**
   $$\mathrm{tr}(\mathbf{A}) = \sum_{i=1}^{n} \lambda_i, \qquad \det(\mathbf{A}) = \prod_{i=1}^{n} \lambda_i$$
3. **（跨章闭环 Ch 13：$\mathbf{UV}$ 与 $\mathbf{VU}$ 拥有完全相同的非零特征值！）** 对任意长方形矩阵 $\mathbf{U} \in \mathbb{C}^{n \times k},\; \mathbf{V} \in \mathbb{C}^{k \times n}$，恒有：
   $$\lambda^k\, p_{\mathbf{UV}}(\lambda) = \lambda^n\, p_{\mathbf{VU}}(\lambda)$$
   即 $\mathbf{UV}$ 与 $\mathbf{VU}$ 的所有**非零特征值及各自代数重数完全一致**！

**完整无跳步证明**：
1. **证（1）**：利用 Ch 13 乘积法则：
   $$p_{\mathbf{B}}(\lambda) = \det\bigl(\lambda\mathbf{I}_n - \mathbf{P}^{-1}\mathbf{A}\mathbf{P}\bigr) = \det\bigl(\mathbf{P}^{-1}(\lambda\mathbf{I}_n - \mathbf{A})\mathbf{P}\bigr) = \det(\mathbf{P}^{-1})\det(\lambda\mathbf{I}_n - \mathbf{A})\det(\mathbf{P}) = p_{\mathbf{A}}(\lambda)$$
   且 $\mathbf{Av} = \lambda\mathbf{v} \iff (\mathbf{P}^{-1}\mathbf{A}\mathbf{P})(\mathbf{P}^{-1}\mathbf{v}) = \lambda(\mathbf{P}^{-1}\mathbf{v})$！
2. **证（2）**：由代数基本定理，首一多项式完全分解为：
   $$p_{\mathbf{A}}(\lambda) = \prod_{i=1}^{n} (\lambda - \lambda_i) = \lambda^n - \left(\sum_{i=1}^{n}\lambda_i\right)\lambda^{n-1} + \cdots + (-1)^n \prod_{i=1}^{n}\lambda_i$$
   另一方面，把矩阵 $\lambda\mathbf{I}_n - \mathbf{A}$ 代入 Ch 13 Leibniz 展开公式 $\sum_{\sigma \in S_n} \mathrm{sgn}(\sigma) \prod_{i=1}^n (\lambda\delta_{i,\sigma(i)} - a_{i,\sigma(i)})$：
   - **比对常数项（令 $\lambda = 0$）**：$(-1)^n \prod_{i=1}^n \lambda_i = p_{\mathbf{A}}(0) = \det(-\mathbf{A}) = (-1)^n \det(\mathbf{A}) \implies \det(\mathbf{A}) = \prod_{i=1}^n \lambda_i$！
   - **比对 $\lambda^{n-1}$ 系数**：在 Leibniz 求和中，任何非恒等排列 $\sigma \neq \mathrm{id}$ 至少有**两个**下标满足 $\sigma(i) \neq i$（一个下标不可能单独错位！），故它最多含 $n - 2$ 个对角因子 $(\lambda - a_{ii})$，关于 $\lambda$ 的次数至多为 $n - 2$！因此 $\lambda^{n-1}$ 项**唯一来自恒等排列 $\sigma = \mathrm{id}$** 的乘积 $\prod_{i=1}^n (\lambda - a_{ii}) = \lambda^n - (\sum_{i=1}^n a_{ii})\lambda^{n-1} + \cdots$！对比系数立得 $\sum_{i=1}^n \lambda_i = \sum_{i=1}^n a_{ii} = \mathrm{tr}(\mathbf{A})$！
3. **证（3）**：对任意 $\lambda \neq 0$，把 $\mathbf{U}$ 换为 $-\frac{1}{\lambda}\mathbf{U}$ 套用 Ch 13 定理 13.9（3）**Sylvester 行列式恒等式** $\det(\mathbf{I}_n - \frac{1}{\lambda}\mathbf{UV}) = \det(\mathbf{I}_k - \frac{1}{\lambda}\mathbf{VU})$！两端同乘 $\lambda^{n+k}$ 立得：
   $$\lambda^k \det(\lambda\mathbf{I}_n - \mathbf{UV}) = \lambda^n \det(\lambda\mathbf{I}_k - \mathbf{VU})$$
   两端均为关于 $\lambda$ 的多项式且在一切非零复数处相等，故恒等式对一切 $\lambda \in \mathbb{C}$ 成立！$\blacksquare$

#### 矩阵基本运算下的特征值变化速查（及非交换警告！）
若 $\mathbf{Av} = \lambda\mathbf{v}$，则逐行递推立得：
- **$q(\mathbf{A})\mathbf{v} = q(\lambda)\mathbf{v}$**（对任意多项式 $q$，特别是 $\mathbf{A}^k$ 特征值为 $\lambda^k$，$\mathbf{A} + c\mathbf{I}_n$ 为 $\lambda + c$）；
- 若 $\mathbf{A}$ 可逆，**$\mathbf{A}^{-1}\mathbf{v} = \lambda^{-1}\mathbf{v}$**；
- 由 $\det(\lambda\mathbf{I}_n - \mathbf{A}^\top) = \det((\lambda\mathbf{I}_n - \mathbf{A})^\top) = \det(\lambda\mathbf{I}_n - \mathbf{A})$，**$\mathbf{A}^\top$ 与 $\mathbf{A}$ 特征值完全相同**（但特征向量一般不同！），而 $\mathbf{A}^*$ 的特征值是 $\bar{\lambda}$！

> ⚠️ **严防巨坑**：一般地，**$\sigma(\mathbf{A} + \mathbf{B}) \neq \sigma(\mathbf{A}) + \sigma(\mathbf{B})$** 且 **$\sigma(\mathbf{AB}) \neq \sigma(\mathbf{A})\sigma(\mathbf{B})$**！最简反例：取 $\mathbf{A} = \begin{bmatrix}0 & 1 \\ 0 & 0\end{bmatrix},\; \mathbf{B} = \begin{bmatrix}0 & 0 \\ 1 & 0\end{bmatrix}$，两者特征值都全是 $\{0, 0\}$，但 $\mathbf{A} + \mathbf{B} = \begin{bmatrix}0 & 1 \\ 1 & 0\end{bmatrix}$ 特征值是 $\{+1, -1\}$，而 $\mathbf{AB} = \begin{bmatrix}1 & 0 \\ 0 & 0\end{bmatrix}$ 特征值是 $\{1, 0\}$！

---

### 4.2 代数重数、几何重数与相似对角化充要条件

**定义 15.2（代数重数与几何重数）**
对 $\mathbf{A} \in \mathbb{C}^{n \times n}$ 的每个特征值 $\lambda_0 \in \sigma(\mathbf{A})$：
- **代数重数（Algebraic Multiplicity）** $m_a(\lambda_0)$：$(\lambda - \lambda_0)$ 在特征多项式 $p_{\mathbf{A}}(\lambda)$ 因式分解中的最高幂次；
- **几何重数（Geometric Multiplicity）** $m_g(\lambda_0)$：特征子空间的维数 $\dim E_{\lambda_0}(\mathbf{A}) = \dim\ker(\lambda_0\mathbf{I}_n - \mathbf{A}) = n - \mathrm{rank}(\lambda_0\mathbf{I}_n - \mathbf{A})$。

**定理 15.2（特征向量无关性、双重视数不等式与相似对角化充要条件）**
1. **（互异特征值的特征向量必线性无关）** 若 $\lambda_1, \dots, \lambda_k \in \sigma(\mathbf{A})$ 两两互异，对应的非零特征向量 $\mathbf{v}_1, \dots, \mathbf{v}_k$ 必线性无关！（更强地，不同特征子空间构成直和：$E_{\lambda_1} \oplus \cdots \oplus E_{\lambda_k}$！）
2. **（双重视数基本不等式）** 对任意特征值 $\lambda_0 \in \sigma(\mathbf{A})$，恒有：
   $$1 \le m_g(\lambda_0) \le m_a(\lambda_0)$$
3. **（相似对角化充要定理）** 称 $\mathbf{A} \in \mathbb{C}^{n \times n}$ **可对角化（Diagonalizable）**，若存在可逆矩阵 $\mathbf{P}$ 与对角矩阵 $\boldsymbol{\Lambda}$ 使 $\mathbf{P}^{-1}\mathbf{A}\mathbf{P} = \boldsymbol{\Lambda}$（等价于 $\mathbf{A} = \mathbf{P}\boldsymbol{\Lambda}\mathbf{P}^{-1}$）。以下三条件等价：
   - （i）$\mathbf{A}$ 可对角化；
   - （ii）$\mathbb{C}^n$ 存在一组完全由 $\mathbf{A}$ 的特征向量组成的基；
   - （iii）对 $\mathbf{A}$ 的每一个互异特征值 $\mu_j$，都有 **$m_g(\mu_j) = m_a(\mu_j)$**（即 $\sum_j m_g(\mu_j) = n$）！

**完整无跳步证明**：
1. **证（1）（最小反例法！）**：反设它们线性相关。在所有非平凡线性相关关系中，挑选**非零系数个数 $r$ 最少**的一条（重编号后记作 $\sum_{i=1}^r c_i \mathbf{v}_i = \mathbf{0}$，全 $c_i \neq 0$；因特征向量非零，必有 $r \ge 2$）。
   - 将等式两边左乘 $\mathbf{A}$：$\sum_{i=1}^r c_i \lambda_i \mathbf{v}_i = \mathbf{0}$；
   - 将原等式两边同乘标量 $\lambda_r$：$\sum_{i=1}^r c_i \lambda_r \mathbf{v}_i = \mathbf{0}$；
   两式相减，第 $r$ 项精准消去：
   $$\sum_{i=1}^{r-1} c_i (\lambda_i - \lambda_r)\,\mathbf{v}_i = \mathbf{0}$$
   因 $c_i \neq 0$ 且特征值互异（$\lambda_i - \lambda_r \neq 0$），这是一条仅有 $r - 1$ 项的非平凡相关关系，与 $r$ 的最小性矛盾！故必线性无关！（同法把单向量换为各 $E_{\lambda_i}$ 中的非零向量，瞬间得直和 $E_{\lambda_1} \oplus \cdots \oplus E_{\lambda_k}$！）
2. **证（2）（基扩充 + 分块三角行列式！）**：设 $d := m_g(\lambda_0) = \dim E_{\lambda_0} \ge 1$。取 $E_{\lambda_0}$ 的一组基 $\mathbf{v}_1, \dots, \mathbf{v}_d$，用 Ch 10 基扩充定理补足为 $\mathbb{C}^n$ 的基，拼成可逆阵 $\mathbf{P} = [\mathbf{v}_1, \dots, \mathbf{v}_d, \mathbf{w}_{d+1}, \dots, \mathbf{w}_n]$。
   因为对 $j = 1, \dots, d$ 有 $\mathbf{A}\mathbf{v}_j = \lambda_0\mathbf{v}_j = \mathbf{P}(\lambda_0\mathbf{e}_j)$，故 $\mathbf{P}^{-1}\mathbf{A}\mathbf{P}$ 的前 $d$ 列精准等于 $\lambda_0\mathbf{e}_1, \dots, \lambda_0\mathbf{e}_d$，呈现分块上三角结构：
   $$\mathbf{P}^{-1}\mathbf{A}\mathbf{P} = \begin{bmatrix} \lambda_0\mathbf{I}_d & \mathbf{B} \\ \mathbf{O} & \mathbf{C} \end{bmatrix}$$
   用定理 15.1（1）相似不变性与 Ch 13 引理 13.2（分块三角行列式引理）立得：
   $$p_{\mathbf{A}}(\lambda) = \det\begin{bmatrix} (\lambda - \lambda_0)\mathbf{I}_d & -\mathbf{B} \\ \mathbf{O} & \lambda\mathbf{I}_{n-d} - \mathbf{C} \end{bmatrix} = (\lambda - \lambda_0)^d \det(\lambda\mathbf{I}_{n-d} - \mathbf{C})$$
   可见 $(\lambda - \lambda_0)^d$ 必整除 $p_{\mathbf{A}}(\lambda)$，即 **$d = m_g(\lambda_0) \le m_a(\lambda_0)$**！
3. **证（3）**：
   - （i）$\iff$（ii）：$\mathbf{A}\mathbf{P} = \mathbf{P}\boldsymbol{\Lambda}$ 按列展开恰为 $\mathbf{A}\mathbf{p}_j = \lambda_j \mathbf{p}_j$（$j=1,\dots,n$），且 $\mathbf{P}$ 可逆 $\iff$ 其 $n$ 列构成 $\mathbb{C}^n$ 的基！
   - （ii）$\iff$（iii）：由（1），各特征子空间的直和维数为 $\sum_j m_g(\mu_j)$；又由（2），每一项均满足 $m_g(\mu_j) \le m_a(\mu_j)$，而 $\sum_j m_a(\mu_j) = \deg p_{\mathbf{A}} = n$！故 $\sum_j m_g(\mu_j) = n \iff$ **每一项都不许严格小于，必须逐个取等 $m_g(\mu_j) = m_a(\mu_j)$**！$\blacksquare$

*(经典**亏损矩阵 / Defective Matrix** 反例：剪切矩阵 $\mathbf{S} = \begin{bmatrix}1 & 1 \\ 0 & 1\end{bmatrix}$ 满足 $p_{\mathbf{S}}(\lambda) = (\lambda - 1)^2$，故 $m_a(1) = 2$；但 $\mathbf{S} - \mathbf{I}_2 = \begin{bmatrix}0 & 1 \\ 0 & 0\end{bmatrix}$ 秩为 $1$，故 $m_g(1) = 2 - 1 = 1 < 2$！特征向量永远凑不齐两个线性无关方向，绝不可对角化！)*

---

### 4.3 Schur 酉三角化分解与 Cayley-Hamilton 定理

虽然不是所有矩阵都能对角化，但如果稍微放宽一点点目标——只要求化为**上三角矩阵**——奇迹发生了：**不仅一切复方阵都无条件做得到，而且相似变换矩阵还能选成严格保长度的酉矩阵 $\mathbf{U}$！**

**定理 15.3（Schur 酉三角化分解，Schur Decomposition）**
对**任意**复方阵 $\mathbf{A} \in \mathbb{C}^{n \times n}$，存在**酉矩阵** $\mathbf{U} \in U(n)$（$\mathbf{U}^*\mathbf{U} = \mathbf{I}_n$）与**上三角矩阵** $\mathbf{T} \in \mathbb{C}^{n \times n}$，使得：
$$\mathbf{A} = \mathbf{U}\mathbf{T}\mathbf{U}^* \qquad (\text{即 }\mathbf{U}^*\mathbf{A}\mathbf{U} = \mathbf{T})$$
其中 $\mathbf{T}$ 的主对角线恰好由 $\mathbf{A}$ 的全部 $n$ 个特征值 $\lambda_1, \dots, \lambda_n$ 构成（且可按任意预定次序排列！）。

**完整无跳步证明（对阶数 $n$ 数学归纳，无缝调用 Ch 14 Gram-Schmidt！）**：
- **归纳基（$n = 1$）**：取 $\mathbf{U} = [1],\; \mathbf{T} = \mathbf{A}$，显然成立！
- **归纳步（设对 $n - 1$ 阶成立，证 $n$ 阶）**：
  1. 任选 $\mathbf{A}$ 的一个特征值 $\lambda_1 \in \sigma(\mathbf{A})$（代数基本定理保证存在！）及其单位长特征向量 $\mathbf{u}_1 \in \mathbb{C}^n$（$\|\mathbf{u}_1\|_2 = 1,\; \mathbf{A}\mathbf{u}_1 = \lambda_1\mathbf{u}_1$）；
  2. 利用 Ch 14 Gram-Schmidt 正交化将 $\mathbf{u}_1$ 扩充为 $\mathbb{C}^n$ 的完整标准正交基 $\{\mathbf{u}_1, \mathbf{v}_2, \dots, \mathbf{v}_n\}$，拼成酉矩阵 $\mathbf{U}_1 := [\mathbf{u}_1,\; \mathbf{V}_1] \in U(n)$（其中 $\mathbf{V}_1 \in \mathbb{C}^{n \times (n-1)}$ 满足 $\mathbf{V}_1^*\mathbf{u}_1 = \mathbf{0}$）；
  3. 计算分块相似变换 $\mathbf{U}_1^* \mathbf{A} \mathbf{U}_1$：
     $$\mathbf{U}_1^* \mathbf{A} \mathbf{U}_1 = \begin{bmatrix} \mathbf{u}_1^* \\ \mathbf{V}_1^* \end{bmatrix} \bigl[\lambda_1\mathbf{u}_1,\; \mathbf{A}\mathbf{V}_1\bigr] = \begin{bmatrix} \lambda_1 \overbrace{\mathbf{u}_1^*\mathbf{u}_1}^{=\,1} & \mathbf{u}_1^*\mathbf{A}\mathbf{V}_1 \\ \lambda_1 \underbrace{\mathbf{V}_1^*\mathbf{u}_1}_{=\,\mathbf{0}} & \mathbf{V}_1^*\mathbf{A}\mathbf{V}_1 \end{bmatrix} = \begin{bmatrix} \lambda_1 & \mathbf{w}^* \\ \mathbf{0} & \mathbf{A}_1 \end{bmatrix}$$
  4. 对 $(n - 1) \times (n - 1)$ 矩阵 $\mathbf{A}_1$ 套用归纳假设：存在酉矩阵 $\tilde{\mathbf{U}}_2 \in U(n - 1)$ 与上三角矩阵 $\mathbf{T}_1$ 使 $\tilde{\mathbf{U}}_2^* \mathbf{A}_1 \tilde{\mathbf{U}}_2 = \mathbf{T}_1$；
  5. 构造块对角酉矩阵 $\mathbf{U}_2 := \begin{bmatrix} 1 & \mathbf{0}^* \\ \mathbf{0} & \tilde{\mathbf{U}}_2 \end{bmatrix} \in U(n)$，令总变换矩阵 $\mathbf{U} := \mathbf{U}_1\mathbf{U}_2$（两个酉阵之积仍为酉阵：$\mathbf{U}^*\mathbf{U} = \mathbf{U}_2^*\mathbf{U}_1^*\mathbf{U}_1\mathbf{U}_2 = \mathbf{I}_n$！），分块相乘立得上三角矩阵：
     $$\mathbf{U}^* \mathbf{A} \mathbf{U} = \mathbf{U}_2^* (\mathbf{U}_1^* \mathbf{A} \mathbf{U}_1) \mathbf{U}_2 = \begin{bmatrix} 1 & \mathbf{0}^* \\ \mathbf{0} & \tilde{\mathbf{U}}_2^* \end{bmatrix}\begin{bmatrix} \lambda_1 & \mathbf{w}^* \\ \mathbf{0} & \mathbf{A}_1 \end{bmatrix}\begin{bmatrix} 1 & \mathbf{0}^* \\ \mathbf{0} & \tilde{\mathbf{U}}_2 \end{bmatrix} = \begin{bmatrix} \lambda_1 & \mathbf{w}^*\tilde{\mathbf{U}}_2 \\ \mathbf{0} & \mathbf{T}_1 \end{bmatrix} =: \mathbf{T}$$
  由相似不变性，$p_{\mathbf{A}}(\lambda) = p_{\mathbf{T}}(\lambda) = \prod_{i=1}^n (\lambda - t_{ii})$，故主对角元恰好是全部 $n$ 个特征值！$\blacksquare$

*(💡 跨章预告与实 Schur 附注：如果 $\mathbf{A}$ 是实矩阵且全部特征值均为实数，上述每一步都在 $\mathbb{R}$ 内完成，得到实正交 Schur 分解 $\mathbf{A} = \mathbf{Q}\mathbf{T}\mathbf{Q}^\top$；如果实矩阵有共轭复特征值，**实 Schur 分解**保持 $\mathbf{Q} \in O(n)$ 为纯实正交矩阵，仅允许 $\mathbf{T}$ 对角线上出现 $2 \times 2$ 实块！而下一章 Ch 16 的**Hermitian / 实对称矩阵谱定理**，只需把 $\mathbf{A} = \mathbf{A}^*$ 代进 Schur 分解，瞬间看出 $\mathbf{T}^* = \mathbf{T}$ 必为实对角阵！)*

---

**定理 15.4（Cayley-Hamilton 定理——矩阵必满足自身的特征方程！）**
设方阵 $\mathbf{A} \in \mathbb{C}^{n \times n}$ 的特征多项式为 $p_{\mathbf{A}}(\lambda) = \det(\lambda\mathbf{I}_n - \mathbf{A}) = \lambda^n + c_{n-1}\lambda^{n-1} + \cdots + c_1\lambda + c_0$。将矩阵 $\mathbf{A}$ 代入该多项式（常数项 $c_0$ 写为 $c_0\mathbf{I}_n$），必恒为零矩阵：
$$p_{\mathbf{A}}(\mathbf{A}) = \mathbf{A}^n + c_{n-1}\mathbf{A}^{n-1} + \cdots + c_1\mathbf{A} + c_0\mathbf{I}_n = \mathbf{O}$$

> ⚠️ **必防史上最经典伪证陷阱！**
> 千万不可写：“把 $\lambda = \mathbf{A}$ 直接代入 $p_{\mathbf{A}}(\lambda) = \det(\lambda\mathbf{I}_n - \mathbf{A})$ 得到 $\det(\mathbf{A}\mathbf{I}_n - \mathbf{A}) = \det(\mathbf{O}) = 0$，证毕！”
> **错在哪儿？** 第一，类型彻底错位——$p_{\mathbf{A}}(\mathbf{A})$ 是一个 **$n \times n$ 矩阵**，而 $\det(\mathbf{O}) = 0$ 是一个**标量数**！第二，行列式函数 $\det(\cdot)$ 吃进去的是“标量矩阵”，若把标量变元 $\lambda$ 偷换成矩阵 $\mathbf{A}$，原多项式展开与矩阵分块行列式风马牛不相及！

**无漏洞 5 行神证（直接基于 Schur 分解，彻底绝杀一切矩阵含亏损矩阵！）**：
由定理 15.3 写 $\mathbf{A} = \mathbf{U}\mathbf{T}\mathbf{U}^*$, 上三角矩阵 $\mathbf{T}$ 对角元为 $\lambda_1, \dots, \lambda_n$，故 $p_{\mathbf{A}}(\lambda) = \prod_{k=1}^n (\lambda - \lambda_k)$。
因相似变换与多项式可交换（$(\mathbf{U}\mathbf{T}\mathbf{U}^*)^m = \mathbf{U}\mathbf{T}^m\mathbf{U}^*$），立得：
$$p_{\mathbf{A}}(\mathbf{A}) = \mathbf{U}\,p_{\mathbf{A}}(\mathbf{T})\,\mathbf{U}^* = \mathbf{U}\Bigl[(\mathbf{T} - \lambda_1\mathbf{I}_n)(\mathbf{T} - \lambda_2\mathbf{I}_n)\cdots(\mathbf{T} - \lambda_n\mathbf{I}_n)\Bigr]\mathbf{U}^*$$
记前缀连乘积 $\mathbf{M}_k := (\mathbf{T} - \lambda_1\mathbf{I}_n)\cdots(\mathbf{T} - \lambda_k\mathbf{I}_n)$（$k = 1, \dots, n$），对 $k$ 归纳证明 **$\mathbf{M}_k$ 的前 $k$ 列全部为零向量**：
- **归纳基（$k = 1$）**：$\mathbf{T} - \lambda_1\mathbf{I}_n$ 是上三角阵且左上角 $t_{11} - \lambda_1 = 0$，故第 $1$ 列全零！
- **归纳步（设 $\mathbf{M}_{k-1}$ 前 $k-1$ 列全零）**：观察上三角阵 $\mathbf{T} - \lambda_k\mathbf{I}_n$ 的前 $k$ 列——由于对角元 $t_{kk} - \lambda_k = 0$ 且主对角线下方全零，其前 $k$ 列的非零元**只能出现在前 $k - 1$ 行**！由 Ch 11 矩阵乘法列组合视角，计算 $\mathbf{M}_k = \mathbf{M}_{k-1}(\mathbf{T} - \lambda_k\mathbf{I}_n)$ 的前 $k$ 列时，仅仅线性组合了 $\mathbf{M}_{k-1}$ 的前 $k - 1$ 列——它们按归纳假设全为零！故 $\mathbf{M}_k$ 的前 $k$ 列全为零！
取 $k = n$ 得 $\mathbf{M}_n = p_{\mathbf{A}}(\mathbf{T}) = \mathbf{O}$，故 $p_{\mathbf{A}}(\mathbf{A}) = \mathbf{U}\mathbf{O}\mathbf{U}^* = \mathbf{O}$！$\blacksquare$

*(立即可摘两大推论：① 任何 $n$ 阶矩阵的高次幂 $\mathbf{A}^m$（$m \ge n$）均可递归降阶为 $\mathbf{I}, \mathbf{A}, \dots, \mathbf{A}^{n-1}$ 的线性组合；② 若 $\mathbf{A}$ 可逆（$c_0 = (-1)^n\det\mathbf{A} \neq 0$），移项除以 $c_0$ 即得 **$\mathbf{A}^{-1} = -\frac{1}{c_0}(\mathbf{A}^{n-1} + c_{n-1}\mathbf{A}^{n-2} + \cdots + c_1\mathbf{I}_n)$**，逆矩阵必是 $\mathbf{A}$ 的多项式！)*

---

### 4.4 亏损矩阵的终极解剖：Jordan 标准型（Jordan Canonical Form）

Schur 分解虽放之四海皆准，但上三角矩阵 $\mathbf{T}$ 右上角可能密密麻麻塞满杂项。如果我们放弃“$\mathbf{U}$ 必须是酉矩阵”的约束，允许使用任意可逆相似变换 $\mathbf{P}^{-1}\mathbf{A}\mathbf{P}$，能把右上角清空到什么极限？答案就是线性代数最精妙的分类定理——**Jordan 标准型**！

**定义 15.3（Jordan 块、幂零移位矩阵与广义特征向量链）**
1. 称 $m \times m$ 双对角上三角矩阵为特征值 $\lambda$ 的 **$m$ 阶 Jordan 块（Jordan Block）**：
   $$\mathbf{J}_m(\lambda) := \begin{bmatrix} \lambda & 1 & 0 & \cdots & 0 \\ 0 & \lambda & 1 & \cdots & 0 \\ \vdots & \vdots & \ddots & \ddots & \vdots \\ 0 & 0 & \cdots & \lambda & 1 \\ 0 & 0 & \cdots & 0 & \lambda \end{bmatrix} = \lambda\mathbf{I}_m + \mathbf{N}_m$$
   其中超对角线全为 $1$ 的 $\mathbf{N}_m$ 称为**移位幂零矩阵（Nilpotent Shift Matrix）**：每乘一次 $\mathbf{N}_m$ 就把 $1$ 斜线往右上方推一格，故 **$\mathbf{N}_m^m = \mathbf{O}$**（满足 $\mathbf{N}^d = \mathbf{O}$ 的矩阵统称**幂零矩阵**）！注意单个 $\mathbf{J}_m(\lambda)$ 仅有一维特征子空间 $\mathrm{span}\{\mathbf{e}_1\}$（$m_a = m,\; m_g = 1$）。
2. 对矩阵 $\mathbf{A} \in \mathbb{C}^{n \times n}$，满足 $(\mathbf{A} - \lambda\mathbf{I}_n)^k \mathbf{v} = \mathbf{0}$（对某正整数 $k \ge 1$）的非零向量 $\mathbf{v}$ 称为**广义特征向量（Generalized Eigenvector）**。若 $\mathbf{v}_m$ 满足 $(\mathbf{A} - \lambda\mathbf{I}_n)^m \mathbf{v}_m = \mathbf{0}$ 但 $(\mathbf{A} - \lambda\mathbf{I}_n)^{m-1} \mathbf{v}_m \neq \mathbf{0}$，依次向下生成长度为 $m$ 的 **Jordan 链（Jordan Chain）**：
   $$\mathbf{v}_{m-1} := (\mathbf{A}-\lambda\mathbf{I})\mathbf{v}_m,\;\; \mathbf{v}_{m-2} := (\mathbf{A}-\lambda\mathbf{I})\mathbf{v}_{m-1},\;\; \dots,\;\; \mathbf{v}_1 := (\mathbf{A}-\lambda\mathbf{I})^{m-1}\mathbf{v}_m \neq \mathbf{0}$$
   *(倒写立见 $\mathbf{Av}_1 = \lambda\mathbf{v}_1$ 且 $\mathbf{Av}_j = \lambda\mathbf{v}_j + \mathbf{v}_{j-1}$（$j=2,\dots,m$）——在这组线性无关链向量下，$\mathbf{A}$ 的矩阵表示分毫不差就是 $\mathbf{J}_m(\lambda)$！)*

---

**定理 15.5（Jordan 标准型存在唯一性定理与尺寸计数公式）**
1. **（存在性与唯一性）** 任意复方阵 $\mathbf{A} \in \mathbb{C}^{n \times n}$ 必存在可逆矩阵 $\mathbf{P} \in GL(n, \mathbb{C})$，使得：
   $$\mathbf{P}^{-1}\mathbf{A}\mathbf{P} = \mathbf{J} = \mathrm{diag}\bigl(\mathbf{J}_{m_1}(\lambda_1),\; \mathbf{J}_{m_2}(\lambda_2),\; \dots,\; \mathbf{J}_{m_s}(\lambda_s)\bigr)$$
   且该分块对角阵 $\mathbf{J}$（称 **Jordan 标准型**）在**不计 Jordan 块排列次序的意义下唯一确定**！特别地，$\mathbf{A}$ 可对角化 $\iff$ 所有 Jordan 块尺寸全是 $1 \times 1$！
2. **（Jordan 块尺寸精准计数 X 光公式！）** 记 $\mathbf{B}_\lambda := \mathbf{A} - \lambda\mathbf{I}_n$，记各次幂核空间维数为：
   $$\nu_k(\lambda) := \dim\ker(\mathbf{B}_\lambda^k) = n - \mathrm{rank}(\mathbf{B}_\lambda^k) \qquad (\nu_0(\lambda) := 0)$$
   则：
   - 特征值 $\lambda$ 对应的 Jordan 块**总个数** $= \nu_1(\lambda) = m_g(\lambda)$；
   - 特征值 $\lambda$ 对应尺寸 **$\ge k$** 的 Jordan 块个数 $= \nu_k(\lambda) - \nu_{k-1}(\lambda)$；
   - 特征值 $\lambda$ 对应尺寸**恰好等于 $k$** 的 Jordan 块个数 $= 2\nu_k(\lambda) - \nu_{k-1}(\lambda) - \nu_{k+1}(\lambda)$！

**核心证明脉络与计数公式完整推演**：
- **第一步（初级分解：拆成各特征值的纯幂零子问题）**：
  设 $p_{\mathbf{A}}(\lambda) = \prod_{j=1}^r (\lambda - \mu_j)^{a_j}$（$\mu_1, \dots, \mu_r$ 两两互异），定义广义特征子空间 $G_{\mu_j} := \ker\bigl((\mathbf{A} - \mu_j\mathbf{I})^{a_j}\bigr)$。记 $q_j(\lambda) := p_{\mathbf{A}}(\lambda) / (\lambda - \mu_j)^{a_j}$。因 $q_1, \dots, q_r$ 没有公共复根（最大公因式为 $1$），由多项式 Bézout 定理存在多项式 $u_1, \dots, u_r$ 使 $\sum_{j=1}^r u_j(\lambda)q_j(\lambda) \equiv 1$！
  把矩阵 $\mathbf{A}$ 代入该恒等式得 $\mathbf{I}_n = \sum_{j=1}^r u_j(\mathbf{A})q_j(\mathbf{A})$。对任意 $\mathbf{x} \in \mathbb{C}^n$，令 $\mathbf{x}_j := u_j(\mathbf{A})q_j(\mathbf{A})\mathbf{x}$，由 Cayley-Hamilton 立验：
  $$(\mathbf{A} - \mu_j\mathbf{I})^{a_j}\mathbf{x}_j = u_j(\mathbf{A})\underbrace{p_{\mathbf{A}}(\mathbf{A})}_{=\,\mathbf{O}}\mathbf{x} = \mathbf{0} \implies \mathbf{x}_j \in G_{\mu_j}$$
  再证交为零（直和）：若 $\mathbf{x} \in G_{\mu_i} \cap \sum_{j\neq i} G_{\mu_j}$，对 $(\lambda-\mu_i)^{a_i}$ 与 $q_i(\lambda)$ 互素再写 $s(\lambda)(\lambda-\mu_i)^{a_i} + t(\lambda)q_i(\lambda) = 1$ 代入 $\mathbf{x}$，两项分别把 $\mathbf{x}$ 湮灭为零，故 $\mathbf{x} = \mathbf{0}$！于是 **$\mathbb{C}^n = G_{\mu_1} \oplus \cdots \oplus G_{\mu_r}$**，且每个 $G_{\mu_j}$ 是 $\mathbf{A}$-不变子空间，其上限制算子 $\mathbf{N}_j := (\mathbf{A} - \mu_j\mathbf{I})|_{G_{\mu_j}}$ 是**纯幂零算子**（$\mathbf{N}_j^{a_j} = \mathbf{O}$）！
- **第二步（幂零算子的自顶向下链分解）**：
  对任意幂零算子 $\mathbf{N}$（设最小零化幂次为 $d$），形成严格嵌套的核空间升链：
  $$\{\mathbf{0}\} = \ker(\mathbf{N}^0) \subsetneq \ker(\mathbf{N}^1) \subsetneq \ker(\mathbf{N}^2) \subsetneq \cdots \subsetneq \ker(\mathbf{N}^d) = V$$
  从最顶层 $\ker(\mathbf{N}^d)$ 相对于 $\ker(\mathbf{N}^{d-1})$ 的补子空间选出第一批链头向量，反复左乘 $\mathbf{N}$ 拉出长度为 $d$ 的独立 Jordan 链；再到第 $d - 1$ 层补齐剩余不在已拉链像中的补基向量作为长度 $d - 1$ 的新链头，一路自顶向下直拉到 $\ker(\mathbf{N})$ 结束——全部链向量互不重叠且恰好张成整个空间 $V$！
- **第三步（直接验算计数公式与唯一性！）**：
  因为相似变换保持 $\nu_k(\lambda) = \dim\ker((\mathbf{A}-\lambda\mathbf{I})^k)$ 不变，只需对单个 $m$ 阶 Jordan 块 $\mathbf{J}_m(\lambda)$ 计算 $\mathbf{N}_m^k$ 的核维数：每升一阶幂次，$\mathbf{N}_m^k$ 秩减 $1$（核维数加 $1$），直到 $k = m$ 封顶归零！即单块对 $\nu_k(\lambda)$ 的贡献恰好是 **$\min(k, m)$**！
  于是跨过 $k - 1 \to k$ 时，一块尺寸为 $m$ 的块对差分 $\nu_k(\lambda) - \nu_{k-1}(\lambda)$ 的贡献恰好是：
  $$\min(k, m) - \min(k - 1, m) = \begin{cases} 1, & m \ge k \\ 0, & m < k \end{cases}$$
  对所有块求和立得：**$\nu_k(\lambda) - \nu_{k-1}(\lambda) = \#\{\text{尺寸} \ge k\text{ 的 }\lambda\text{-Jordan 块}\}$**！再做一次前后差分即得尺寸恰等于 $k$ 的块数 $= (\nu_k - \nu_{k-1}) - (\nu_{k+1} - \nu_k) = 2\nu_k - \nu_{k-1} - \nu_{k+1}$！由于 $\nu_k(\lambda)$ 是纯粹的相似不变量，块数分布被唯一锁死，Jordan 标准型唯一性随之证毕！$\blacksquare$

> ⚠️ **理论瑰宝 vs 数值禁区（为何工业界计算特征结构用 Schur 而绝不用 Jordan？）**：
> 考虑 $2 \times 2$ 矩阵 $\mathbf{A}(\varepsilon) = \begin{bmatrix}0 & 1 \\ \varepsilon & 0\end{bmatrix}$。当 $\varepsilon = 0$ 时它是单一 $2 \times 2$ 亏损 Jordan 块 $\mathbf{J}_2(0)$；只要浮点舍入引入一颗微不足道的 $\varepsilon = 10^{-16}$，特征值瞬间分裂成 $\pm 10^{-8}$，Jordan 标准型**不连续地跳变**为两个 $1 \times 1$ 对角块，且过渡矩阵 $\mathbf{P} = \begin{bmatrix}1 & 1 \\ 10^{-8} & -10^{-8}\end{bmatrix}$ 的条件数飙至 $10^8$！相反，**Schur 酉三角化分解 $\mathbf{A} = \mathbf{U}\mathbf{T}\mathbf{U}^*$** 变换矩阵恒为条件数等于 $1$ 的酉矩阵，数值稳健如磐石！

---

### 4.5 矩阵幂次、谱半径收敛准则与矩阵指数 $e^{t\mathbf{A}}$

#### 1. Jordan 块高次幂与谱半径收敛充要定理

对于任意 $m$ 阶 Jordan 块 $\mathbf{J}_m(\lambda) = \lambda\mathbf{I}_m + \mathbf{N}_m$，因为数量阵 $\lambda\mathbf{I}_m$ 与 $\mathbf{N}_m$ **可交换**，且 $\mathbf{N}_m^m = \mathbf{O}$，直接套用高中二项式定理即可写死任意 $k$ 次幂（仅有至多 $m$ 项！）：
$$\mathbf{J}_m(\lambda)^k = \sum_{j=0}^{\min(k,\, m-1)} \binom{k}{j}\,\lambda^{k-j}\,\mathbf{N}_m^j = \begin{bmatrix} \lambda^k & \binom{k}{1}\lambda^{k-1} & \binom{k}{2}\lambda^{k-2} & \cdots & \binom{k}{m-1}\lambda^{k-m+1} \\ & \lambda^k & \binom{k}{1}\lambda^{k-1} & \cdots & \binom{k}{m-2}\lambda^{k-m+2} \\ & & \ddots & \ddots & \vdots \\ & & & & \lambda^k \end{bmatrix}$$

**定理 15.6（矩阵幂次归零充要准则——谱半径定理）**
对任意方阵 $\mathbf{A} \in \mathbb{C}^{n \times n}$：
$$\lim_{k \to \infty} \mathbf{A}^k = \mathbf{O} \iff \rho(\mathbf{A}) < 1$$

**完整无跳步证明**：
由 Jordan 标准型 $\mathbf{A} = \mathbf{P}\mathbf{J}\mathbf{P}^{-1}$，因矩阵乘法连续，有 $\mathbf{A}^k = \mathbf{P}\mathbf{J}^k\mathbf{P}^{-1} \to \mathbf{O} \iff \mathbf{J}^k \to \mathbf{O} \iff$ 每个 Jordan 块 $\mathbf{J}_m(\lambda)^k \to \mathbf{O}$！
- **（$\implies$）**：若 $\mathbf{J}_m(\lambda)^k \to \mathbf{O}$，其主对角元 $\lambda^k \to 0 \implies |\lambda| < 1$！对一切特征值成立故 $\rho(\mathbf{A}) < 1$！
- **（$\Longleftarrow$）**：若 $\rho(\mathbf{A}) < 1$，则对每个块 $|\lambda| < 1$。考察超对角元 $\binom{k}{j}\lambda^{k-j}$（$0 \le j \le m - 1$ 固定）：当 $\lambda = 0$ 时 $k \ge m$ 直接恒零；当 $0 < |\lambda| < 1$ 时，$\left|\binom{k}{j}\lambda^{k-j}\right| \le k^j |\lambda|^{k-j}$，由 Ch 05 比值判别法（多项式敌不过指数衰减！），$\lim_{k\to\infty} k^j |\lambda|^{k-j} = 0$！故每块全部元素归零，$\mathbf{A}^k \to \mathbf{O}$！$\blacksquare$

*(⚠️ 勿忘前文图 2 左图的**瞬态增长警示**：尽管 $\rho(\mathbf{A}) < 1$ 必然保证最终归零，但对于尺寸 $m \ge 2$ 的亏损块，多项式因子 $\binom{k}{j}$ 在前期会短暂战胜 $|\lambda|^k$，导致 $\|\mathbf{A}^k\|_2$ 先暴涨数十上百倍再衰减！)*

---

#### 2. 矩阵指数 $e^{\mathbf{A}}$ 的严格定义与五大黄金性质

**引理 15.1（Frobenius 范数的次乘性）**
对任意相容矩阵 $\mathbf{A} \in \mathbb{C}^{m \times k},\; \mathbf{B} \in \mathbb{C}^{k \times n}$，Frobenius 范数 $\|\mathbf{A}\|_F = \sqrt{\sum |a_{ij}|^2}$ 满足**次乘性（Submultiplicativity）**：
$$\|\mathbf{A}\mathbf{B}\|_F \le \|\mathbf{A}\|_F\,\|\mathbf{B}\|_F$$
*2 行证明*：由 Ch 14 Cauchy-Schwarz 不等式，$|(\mathbf{AB})_{ij}|^2 = \left|\sum_{r=1}^k a_{ir}b_{rj}\right|^2 \le \left(\sum_{r=1}^k |a_{ir}|^2\right)\left(\sum_{s=1}^k |b_{sj}|^2\right)$；对所有 $i, j$ 求和立得 $\|\mathbf{AB}\|_F^2 \le \|\mathbf{A}\|_F^2 \|\mathbf{B}\|_F^2$！$\blacksquare$

**定义 15.4（矩阵指数，Matrix Exponential）**
对任意方阵 $\mathbf{A} \in \mathbb{C}^{n \times n}$，定义其**矩阵指数**为幂级数：
$$e^{\mathbf{A}} = \exp(\mathbf{A}) := \sum_{k=0}^{\infty} \frac{1}{k!}\,\mathbf{A}^k = \mathbf{I}_n + \mathbf{A} + \frac{1}{2!}\mathbf{A}^2 + \frac{1}{3!}\mathbf{A}^3 + \cdots$$
**普遍绝对收敛性证明**：对每个矩阵位置 $(i, j)$，由引理 15.1 归纳得 $|(\mathbf{A}^k)_{ij}| \le \|\mathbf{A}^k\|_F \le \|\mathbf{A}\|_F^k$（$k \ge 1$）。故每个分量级数均被正项收敛级数 $\sum_{k=0}^\infty \frac{\|\mathbf{A}\|_F^k}{k!} = e^{\|\mathbf{A}\|_F} < \infty$（Ch 05）绝对一致控制，从而 $e^{\mathbf{A}}$ 对**一切**方阵严格良定义且关于参数 $t$ 可逐项求导！

**定理 15.7（矩阵指数五大黄金性质与 Jordan 闭式）**
对任意方阵 $\mathbf{A}, \mathbf{B} \in \mathbb{C}^{n \times n}$ 与实/复参数 $t$：
1. **（相似透传）** 对任意可逆阵 $\mathbf{P}$，$e^{\mathbf{P}\mathbf{A}\mathbf{P}^{-1}} = \mathbf{P}\,e^{\mathbf{A}}\,\mathbf{P}^{-1}$；
2. **（可交换加法律与恒可逆性）** 若 **$\mathbf{A}\mathbf{B} = \mathbf{B}\mathbf{A}$**，则：
   $$e^{\mathbf{A} + \mathbf{B}} = e^{\mathbf{A}}\,e^{\mathbf{B}}$$
   特别地，因 $\mathbf{A}$ 与 $-\mathbf{A}$ 恒可交换，$e^{\mathbf{A}}e^{-\mathbf{A}} = e^{\mathbf{O}} = \mathbf{I}_n$，故 **$e^{\mathbf{A}}$ 永远可逆且 $(e^{\mathbf{A}})^{-1} = e^{-\mathbf{A}}$**！
3. **（微分性质——线性 ODE 基石！）** $\frac{d}{dt}\,e^{t\mathbf{A}} = \mathbf{A}\,e^{t\mathbf{A}} = e^{t\mathbf{A}}\,\mathbf{A}$；
4. **（Jacobi 行列式公式）**
   $$\det\bigl(e^{\mathbf{A}}\bigr) = e^{\mathrm{tr}(\mathbf{A})}$$
5. **（Jordan 块矩阵指数精确闭式）**
   $$e^{t\mathbf{J}_m(\lambda)} = e^{\lambda t} \sum_{j=0}^{m-1} \frac{t^j}{j!}\,\mathbf{N}_m^j = e^{\lambda t}\begin{bmatrix} 1 & t & \frac{t^2}{2!} & \cdots & \frac{t^{m-1}}{(m-1)!} \\ & 1 & t & \cdots & \frac{t^{m-2}}{(m-2)!} \\ & & \ddots & \ddots & \vdots \\ & & & 1 & t \\ & & & & 1 \end{bmatrix}$$

**完整无跳步证明**：
1. 相似透传：把 $(\mathbf{P}\mathbf{A}\mathbf{P}^{-1})^k = \mathbf{P}\mathbf{A}^k\mathbf{P}^{-1}$ 代入部分和并令 $N \to \infty$ 即得。
2. 可交换加法律：因级数绝对收敛，允许按 Cauchy 乘积重排，且由 $\mathbf{AB} = \mathbf{BA}$ 二项式定理成立：
   $$e^{\mathbf{A}}e^{\mathbf{B}} = \sum_{p=0}^{\infty}\sum_{q=0}^{\infty}\frac{\mathbf{A}^p\mathbf{B}^q}{p!\,q!} \stackrel{k:=p+q}{=} \sum_{k=0}^{\infty}\frac{1}{k!}\sum_{p=0}^{k}\binom{k}{p}\mathbf{A}^p\mathbf{B}^{k-p} = \sum_{k=0}^{\infty}\frac{(\mathbf{A}+\mathbf{B})^k}{k!} = e^{\mathbf{A}+\mathbf{B}}$$
   *(⚠️ **非交换巨坑反例**：当 $\mathbf{AB} \neq \mathbf{BA}$ 时，上述二项式定理彻底失效！取 $\mathbf{X} = \begin{bmatrix}0 & 1 \\ 0 & 0\end{bmatrix},\; \mathbf{Y} = \begin{bmatrix}0 & 0 \\ 1 & 0\end{bmatrix}$，因 $\mathbf{X}^2 = \mathbf{Y}^2 = \mathbf{O}$ 得 $e^{\mathbf{X}}e^{\mathbf{Y}} = (\mathbf{I}+\mathbf{X})(\mathbf{I}+\mathbf{Y}) = \begin{bmatrix}2 & 1 \\ 1 & 1\end{bmatrix}$，而 $e^{\mathbf{X}+\mathbf{Y}} = \begin{bmatrix}\cosh 1 & \sinh 1 \\ \sinh 1 & \cosh 1\end{bmatrix} \approx \begin{bmatrix}1.543 & 1.175 \\ 1.175 & 1.543\end{bmatrix} \neq e^{\mathbf{X}}e^{\mathbf{Y}}$！)*
3. 微分性质：在任意有界区间 $|t| \le R$ 上，逐项求导后的级数 $\sum_{k=1}^\infty \frac{t^{k-1}}{(k-1)!}\mathbf{A}^k$ 被 $\sum \frac{R^{k-1}\|\mathbf{A}\|_F^k}{(k-1)!}$ 一致控制，故允许逐项求导得 $\mathbf{A}\sum_{m=0}^\infty \frac{t^m}{m!}\mathbf{A}^m = \mathbf{A}e^{t\mathbf{A}} = e^{t\mathbf{A}}\mathbf{A}$！
4. **Jacobi 行列式公式（Schur 分解 2 行封神！）**：由定理 15.3 写 $\mathbf{A} = \mathbf{U}\mathbf{T}\mathbf{U}^*$（上三角 $\mathbf{T}$ 对角元为 $\lambda_1, \dots, \lambda_n$）。于是上三角矩阵幂次 $\mathbf{T}^k$ 对角元为 $\lambda_i^k$，从而 $e^{\mathbf{T}}$ 也是上三角矩阵且对角元为 $e^{\lambda_1}, \dots, e^{\lambda_n}$！由相似透传与行列式相似不变性：
   $$\det(e^{\mathbf{A}}) = \det(\mathbf{U}e^{\mathbf{T}}\mathbf{U}^*) = \det(e^{\mathbf{T}}) = \prod_{i=1}^{n} e^{\lambda_i} = e^{\sum_{i=1}^n \lambda_i} = e^{\mathrm{tr}(\mathbf{A})}$$
5. **Jordan 块闭式**：因为 $t\lambda\mathbf{I}_m$ 与 $t\mathbf{N}_m$ 可交换且 $\mathbf{N}_m^m = \mathbf{O}$，由性质（2）立得 $e^{t\mathbf{J}_m(\lambda)} = e^{t\lambda\mathbf{I}_m}e^{t\mathbf{N}_m} = e^{\lambda t}\sum_{j=0}^{m-1}\frac{t^j}{j!}\mathbf{N}_m^j$！$\blacksquare$

---

### 4.6 正矩阵的定海神针：Perron-Frobenius 定理

在马尔可夫链稳态分布（Ch 39）、图网络中心性（Ch 55）与人口生态动力学中，我们经常面对所有元素非负甚至严格为正的矩阵（记作 $\mathbf{A} > \mathbf{O}$ 表示 $\forall i,j,\; a_{ij} > 0$；$\mathbf{x} \ge \mathbf{0}$ 表示各分量非负）。1907 年 Oskar Perron 发现了正矩阵惊人的“单极主宰”现象，随后 Frobenius 将其推广到不可约非负矩阵。

**定理 15.8（Perron 定理 · 严格正矩阵版）**
设 $\mathbf{A} \in \mathbb{R}^{n \times n}$ 为**严格正矩阵**（$\mathbf{A} > \mathbf{O}$，即所有 $a_{ij} > 0$）。则以下四条全部严格成立：
1. **（正 Perron 根存在且受行和夹逼）** 谱半径 $r := \rho(\mathbf{A}) > 0$ 本身就是 $\mathbf{A}$ 的一个实正特征值，且满足：
   $$\min_{1\le i\le n} \sum_{j=1}^{n} a_{ij} \;\le\; r \;\le\; \max_{1\le i\le n} \sum_{j=1}^{n} a_{ij}$$
2. **（严格正的左、右特征向量）** 存在分量严格全正的右特征向量 $\mathbf{v} > \mathbf{0}$ 与左特征向量 $\mathbf{w} > \mathbf{0}$，满足 $\mathbf{Av} = r\mathbf{v}$ 与 $\mathbf{A}^\top\mathbf{w} = r\mathbf{w}$；
3. **（单重性与严格谱隙！）** $r$ 的代数重数与几何重数均为 $1$（$m_a(r) = m_g(r) = 1$），且**一切其他特征值 $\lambda \in \sigma(\mathbf{A}) \setminus \{r\}$ 均严格落在开圆盘内**：
   $$|\lambda| < r$$
4. **（归一化高次幂的秩-1 极限统治！）** 将正特征向量归一化使 $\mathbf{w}^\top\mathbf{v} = 1$，则：
   $$\lim_{k \to \infty} \left(\frac{\mathbf{A}}{r}\right)^k = \mathbf{v}\mathbf{w}^\top$$

**严谨核心证明（Collatz-Wielandt 极值法 + 三角不等式，无拓扑黑盒！）**：
1. **先证行和上界与单点紧构造（存在正特征对 $(\mu, \mathbf{v})$！）**：
   - 在紧单纯形 $\Delta := \{\mathbf{x} \in \mathbb{R}^n : \mathbf{x} \ge \mathbf{0},\; \sum_{i=1}^n x_i = 1\}$ 上定义 **Collatz-Wielandt 函数**：
     $$f(\mathbf{x}) := \min_{\substack{1\le i\le n \\ x_i > 0}} \frac{(\mathbf{Ax})_i}{x_i} = \max\bigl\{\alpha \ge 0 : \mathbf{Ax} \ge \alpha\mathbf{x}\bigr\}$$
   - 令 $S := \{\mathbf{y} = \mathbf{Ax} : \mathbf{x} \in \Delta\}$。因为 $\mathbf{A} > \mathbf{O}$，对每个 $\mathbf{x} \in \Delta$ 都有 $\mathbf{Ax} > \mathbf{0}$（每个分量严格大于零！），且 $S$ 作为紧集 $\Delta$ 的连续像必紧致；又若 $\mathbf{Ax} \ge \alpha\mathbf{x}$，两端左乘 $\mathbf{A} > \mathbf{O}$ 立得 $\mathbf{A}(\mathbf{Ax}) \ge \alpha(\mathbf{Ax}) \implies f(\mathbf{Ax}) \ge f(\mathbf{x})$！
   - 在紧集 $S$ 上，$f(\mathbf{y}) = \min_i \frac{(\mathbf{Ay})_i}{y_i}$ 是**连续正函数**（因所有 $y_i > 0$ 无零分母！），由极值定理（Ch 06 / Ch 19）必在某正向量 $\mathbf{v} \in S$（$\mathbf{v} > \mathbf{0}$）处达到全局最大值 $\mu := \max_{\mathbf{x}\in\Delta} f(\mathbf{x}) = f(\mathbf{v}) > 0$！
   - **关键反证**：必有 **$\mathbf{Av} = \mu\mathbf{v}$**！因为按定义有 $\mathbf{Av} - \mu\mathbf{v} \ge \mathbf{0}$；倘若 $\mathbf{Av} - \mu\mathbf{v} \neq \mathbf{0}$，因矩阵 $\mathbf{A}$ 全严格正，左乘 $\mathbf{A}$ 会把非零非负向量变成**全严格正向量**：$\mathbf{A}(\mathbf{Av} - \mu\mathbf{v}) > \mathbf{0}$，令 $\mathbf{z} := \mathbf{Av} > \mathbf{0}$，即 $\mathbf{Az} > \mu\mathbf{z}$！于是存在 $\varepsilon > 0$ 使 $\mathbf{Az} \ge (\mu + \varepsilon)\mathbf{z} \implies f(\mathbf{z}) \ge \mu + \varepsilon > \mu$，与 $\mu$ 的最大性矛盾！故 $\mathbf{Av} = \mu\mathbf{v}$ 必成立！
   - 同理对严格正矩阵 $\mathbf{A}^\top > \mathbf{O}$ 也存在正左特征对 $\mathbf{A}^\top\mathbf{w} = \mu'\mathbf{w}$（$\mathbf{w} > \mathbf{0}$）；由 $\mu(\mathbf{w}^\top\mathbf{v}) = \mathbf{w}^\top\mathbf{Av} = (\mathbf{A}^\top\mathbf{w})^\top\mathbf{v} = \mu'(\mathbf{w}^\top\mathbf{v})$ 且 $\mathbf{w}^\top\mathbf{v} > 0$，必有 $\mu' = \mu$！
2. **证 $\mu = \rho(\mathbf{A})$、严格谱隙 $|\lambda| < \mu$ 与几何单重 $m_g(\mu) = 1$**：
   任取 $\mathbf{A}$ 的任意特征对 $\mathbf{Az} = \lambda\mathbf{z}$（$\mathbf{z} \in \mathbb{C}^n \setminus \{\mathbf{0}\}$），记逐分量取绝对值向量 $|\mathbf{z}| := (|z_1|, \dots, |z_n|)^\top \ge \mathbf{0}$。由复数三角不等式：
   $$|\lambda|\,|z_i| = \left|\sum_{j=1}^n a_{ij} z_j\right| \le \sum_{j=1}^n a_{ij} |z_j| \qquad (i = 1, \dots, n) \qquad (*)$$
   即 $\mathbf{A}|\mathbf{z}| \ge |\lambda|\,|\mathbf{z}|$！由最大值定义立得 $|\lambda| \le f(|\mathbf{z}|) \le \mu$！因此 $\mu = \rho(\mathbf{A}) =: r$！
   - 若某特征值满足 **$|\lambda| = r$**：则由上一步反证技巧，$\mathbf{A}|\mathbf{z}| = r|\mathbf{z}|$（否则 $\mathbf{A}(\mathbf{A}|\mathbf{z}| - r|\mathbf{z}|) > \mathbf{0}$ 会造出 $> r$ 的 Collatz 值，矛盾！），从而 $|\mathbf{z}| > \mathbf{0}$ 且 $(*)$ 式对所有 $i$ **必须全部取等**！
   - 回想复数三角不等式取等充要条件（Ch 04）：因为所有 $a_{ij} > 0$ 且 $|z_j| > 0$，要使 $\left|\sum_j a_{ij} z_j\right| = \sum_j a_{ij}|z_j|$，**所有复数 $z_1, \dots, z_n$ 必须具有完全相同的辐角** $e^{i\theta}$！即 $\mathbf{z} = e^{i\theta}|\mathbf{z}|$！消去公共相位 $e^{i\theta}$ 立得 $\mathbf{A}|\mathbf{z}| = \lambda|\mathbf{z}|$；与 $\mathbf{A}|\mathbf{z}| = r|\mathbf{z}|$ 对比，**只能是 $\lambda = r$**！这瞬间证完了**严格谱隙 $|\lambda| < r$**（圆周上别无分店！）！
   - 再证几何单重 $m_g(r) = 1$：若另有与 $\mathbf{v}$ 线性无关的实特征向量 $\mathbf{u}$ 满足 $\mathbf{Au} = r\mathbf{u}$，适当取实数 $c$ 让 $\mathbf{y} = \mathbf{v} - c\mathbf{u}$ 非零且至少有一个分量为 $0$；但作为 $r$-特征向量，刚证过 $|\mathbf{y}| > \mathbf{0}$ 所有分量必须严格非零，矛盾！
3. **证代数单重 $m_a(r) = 1$ 与秩-1 极限 $(\mathbf{A}/r)^k \to \mathbf{v}\mathbf{w}^\top$**：
   倘若 $m_a(r) \ge 2$，因 $m_g(r) = 1$，必存在长度 $\ge 2$ 的 Jordan 链满足 $(\mathbf{A} - r\mathbf{I})\mathbf{u} = \mathbf{v}$！两端左乘正左特征向量 $\mathbf{w}^\top > \mathbf{0}$：
   $$0 = (\mathbf{A}^\top\mathbf{w} - r\mathbf{w})^\top\mathbf{u} = \mathbf{w}^\top(\mathbf{A} - r\mathbf{I})\mathbf{u} = \mathbf{w}^\top\mathbf{v} > 0$$
   矛盾！故 **$m_a(r) = 1$**！
   将 $\mathbf{A}$ 化为 Jordan 标准型，左上角独占一个 $1 \times 1$ 块 $[r]$（对应列 $\mathbf{v}$、逆阵第一行 $\mathbf{w}^\top$，恰满足 $\mathbf{w}^\top\mathbf{v} = 1$！），右下角块 $\tilde{\mathbf{J}}$ 全部特征值满足 $|\lambda|/r < 1$！由定理 15.6 知 $(\tilde{\mathbf{J}}/r)^k \to \mathbf{O}$，故：
   $$\left(\frac{\mathbf{A}}{r}\right)^k = \mathbf{P}\begin{bmatrix} 1 & \mathbf{0}^\top \\ \mathbf{0} & (\tilde{\mathbf{J}}/r)^k \end{bmatrix}\mathbf{P}^{-1} \xrightarrow{k \to \infty} \mathbf{P}\begin{bmatrix} 1 & \mathbf{0}^\top \\ \mathbf{0} & \mathbf{O} \end{bmatrix}\mathbf{P}^{-1} = \mathbf{v}\mathbf{w}^\top$$
   最后，对 $\mathbf{v} > \mathbf{0}$ 取最大/最小分量 $v_{\max}, v_{\min}$：由 $r v_{\max} = \sum_j a_{i^* j} v_j \le (\sum_j a_{i^* j}) v_{\max}$ 立得 $r \le \max_i \sum_j a_{ij}$，同理 $r \ge \min_i \sum_j a_{ij}$！$\blacksquare$

> 💡 **Frobenius 非负矩阵推广与两大边界反例（条件敏感度训练！）**：
> 如果把严格正 $\mathbf{A} > \mathbf{O}$ 放宽到非负矩阵 $\mathbf{A} \ge \mathbf{O}$：
> 1. **必须要求“不可约（Irreducible）”**（即对应的有向图强连通，不能经置换化成块上三角）：否则可约阵 $\mathbf{I}_2$ 主特征值 $r=1$ 重数为 $2$，不唯一；
> 2. **即便不可约，若带“周期性 $h > 1$”**：例如 $2 \times 2$ 置换阵 $\begin{bmatrix}0 & 1 \\ 1 & 0\end{bmatrix}$ 或图 2 右图的 $6 \times 6$ 循环阵，虽然仍有单重正主特征值 $r = 1$ 及正特征向量 $\mathbf{1}$，但**严格谱隙 $|\lambda| < r$ 失效**（外圆周上出现 $h$ 个模为 $r$ 的特征值，幂次循环震荡不收敛！）；
> 3. **充要边界**：非负矩阵享有上述全部强 Perron 结论（包括严格谱隙与秩-1 极限）**当且仅当**它是**本原矩阵（Primitive Matrix）**——即存在某个正整数 $m \ge 1$ 使得 **$\mathbf{A}^m > \mathbf{O}$**！

---

## 5. 经典手算例题精讲

### 例题 15.1（可对角化实阵的完整特征分解、通项 $\mathbf{A}^k$ 与 Cayley-Hamilton 校验）
给定矩阵 $\mathbf{A} = \begin{bmatrix} 4 & 1 \\ 2 & 3 \end{bmatrix}$：
1. 求全部特征值、特征向量，验证迹与行列式公式以及 Cayley-Hamilton 定理；
2. 写出相似对角化 $\mathbf{A} = \mathbf{P}\boldsymbol{\Lambda}\mathbf{P}^{-1}$，并求出任意正整数次幂 $\mathbf{A}^k$ 的闭式通项！

**无跳步解答**：
1. **求特征多项式与特征值**：
   $$p_{\mathbf{A}}(\lambda) = \det\begin{bmatrix} \lambda - 4 & -1 \\ -2 & \lambda - 3 \end{bmatrix} = (\lambda - 4)(\lambda - 3) - 2 = \lambda^2 - 7\lambda + 10 = (\lambda - 5)(\lambda - 2)$$
   特征值为 **$\lambda_1 = 5,\; \lambda_2 = 2$**（互异，必可对角化！）。
   - 核验迹与行列式：$\mathrm{tr}(\mathbf{A}) = 4 + 3 = 7 = 5 + 2$，$\det(\mathbf{A}) = 12 - 2 = 10 = 5 \times 2$！
   - 核验 Cayley-Hamilton：$\mathbf{A}^2 - 7\mathbf{A} + 10\mathbf{I}_2 = \begin{bmatrix}18 & 7 \\ 14 & 11\end{bmatrix} - \begin{bmatrix}28 & 7 \\ 14 & 21\end{bmatrix} + \begin{bmatrix}10 & 0 \\ 0 & 10\end{bmatrix} = \mathbf{O}$！
2. **求特征向量并拼装 $\mathbf{P}\boldsymbol{\Lambda}\mathbf{P}^{-1}$**：
   - 对 $\lambda_1 = 5$：$(5\mathbf{I}_2 - \mathbf{A}) = \begin{bmatrix}1 & -1 \\ -2 & 2\end{bmatrix} \implies v_1 - v_2 = 0$，取基向量 **$\mathbf{v}_1 = (1, 1)^\top$**；
   - 对 $\lambda_2 = 2$：$(2\mathbf{I}_2 - \mathbf{A}) = \begin{bmatrix}-2 & -1 \\ -2 & -1\end{bmatrix} \implies 2v_1 + v_2 = 0$，取基向量 **$\mathbf{v}_2 = (1, -2)^\top$**！
   令 $\mathbf{P} = \begin{bmatrix}1 & 1 \\ 1 & -2\end{bmatrix}$（$\det\mathbf{P} = -3$），求逆得 $\mathbf{P}^{-1} = -\frac{1}{3}\begin{bmatrix}-2 & -1 \\ -1 & 1\end{bmatrix} = \frac{1}{3}\begin{bmatrix}2 & 1 \\ 1 & -1\end{bmatrix}$！
3. **一步写出任意次幂 $\mathbf{A}^k$**：
   $$\mathbf{A}^k = \mathbf{P}\begin{bmatrix}5^k & 0 \\ 0 & 2^k\end{bmatrix}\mathbf{P}^{-1} = \frac{1}{3}\begin{bmatrix}1 & 1 \\ 1 & -2\end{bmatrix}\begin{bmatrix} 2\cdot 5^k & 5^k \\ 2^k & -2^k \end{bmatrix} = \frac{1}{3}\begin{bmatrix} 2\cdot 5^k + 2^k & 5^k - 2^k \\ 2\cdot 5^k - 2\cdot 2^k & 5^k + 2\cdot 2^k \end{bmatrix}$$
   *(取 $k = 1$ 验算：$\frac{1}{3}\begin{bmatrix}12 & 3 \\ 6 & 9\end{bmatrix} = \begin{bmatrix}4 & 1 \\ 2 & 3\end{bmatrix} = \mathbf{A}$，精准无误！当 $k$ 很大时，$5^k$ 绝对统治，矩阵迅速逼近 $\frac{5^k}{3}\begin{bmatrix}1\\1\end{bmatrix}\begin{bmatrix}2 & 1\end{bmatrix}$！)* $\blacksquare$

---

### 例题 15.2（$3 \times 3$ 亏损矩阵 Jordan 标准型与矩阵指数 $e^{t\mathbf{A}}$ 完整手推）
求下述 $3 \times 3$ 亏损矩阵的 Jordan 标准型 $\mathbf{J}$、过渡矩阵 $\mathbf{P}$ 以及精确矩阵指数 $e^{t\mathbf{A}}$：
$$\mathbf{A} = \begin{bmatrix} 3 & 1 & 0 \\ -1 & 1 & 1 \\ 0 & 0 & 2 \end{bmatrix}$$

**无跳步解答**：
1. **求特征值与重数**：按第 3 行做 Laplace 展开：
   $$p_{\mathbf{A}}(\lambda) = (\lambda - 2)\det\begin{bmatrix}\lambda - 3 & -1 \\ 1 & \lambda - 1\end{bmatrix} = (\lambda - 2)(\lambda^2 - 4\lambda + 4) = (\lambda - 2)^3$$
   仅有唯一三重特征值 $\lambda = 2$（$m_a(2) = 3$）！
2. **用核维数 X 光公式确定 Jordan 块结构**：令 $\mathbf{B} := \mathbf{A} - 2\mathbf{I}_3$ 并逐次求幂：
   $$\mathbf{B} = \begin{bmatrix} 1 & 1 & 0 \\ -1 & -1 & 1 \\ 0 & 0 & 0 \end{bmatrix}, \qquad \mathbf{B}^2 = \begin{bmatrix} 0 & 0 & 1 \\ 0 & 0 & -1 \\ 0 & 0 & 0 \end{bmatrix}, \qquad \mathbf{B}^3 = \mathbf{O}$$
   - $\mathrm{rank}(\mathbf{B}) = 2 \implies \nu_1(2) = 3 - 2 = 1$（几何重数仅为 $1$，**仅有一个完整的 $3 \times 3$ Jordan 块 $\mathbf{J}_3(2)$**！）；
   - $\mathrm{rank}(\mathbf{B}^2) = 1 \implies \nu_2(2) = 2$；$\nu_3(2) = 3$。
   验证尺寸计数公式：尺寸 $=3$ 的块数 $= 2\nu_3 - \nu_2 - \nu_4 = 6 - 2 - 3 = 1$！
3. **自顶向下拉出完整 Jordan 链与过渡阵 $\mathbf{P}$**：
   - 挑选任意不在 $\ker(\mathbf{B}^2)$ 中的链头 $\mathbf{v}_3$：显然 $\mathbf{B}^2 \mathbf{e}_3 = (1, -1, 0)^\top \neq \mathbf{0}$，故取最清爽的 **$\mathbf{v}_3 = (0, 0, 1)^\top$**！
   - 向下连乘 $\mathbf{B}$：
     $$\mathbf{v}_2 = \mathbf{B}\mathbf{v}_3 = \begin{bmatrix} 0 \\ 1 \\ 0 \end{bmatrix}, \qquad \mathbf{v}_1 = \mathbf{B}\mathbf{v}_2 = \begin{bmatrix} 1 \\ -1 \\ 0 \end{bmatrix}, \qquad \bigl(\text{核验 }\mathbf{B}\mathbf{v}_1 = \mathbf{0}!\bigr)$$
   - 拼成过渡阵 $\mathbf{P} = [\mathbf{v}_1, \mathbf{v}_2, \mathbf{v}_3]$ 及一眼立得的逆矩阵：
     $$\mathbf{P} = \begin{bmatrix} 1 & 0 & 0 \\ -1 & 1 & 0 \\ 0 & 0 & 1 \end{bmatrix}, \qquad \mathbf{P}^{-1} = \begin{bmatrix} 1 & 0 & 0 \\ 1 & 1 & 0 \\ 0 & 0 & 1 \end{bmatrix}, \qquad \mathbf{J} = \mathbf{P}^{-1}\mathbf{A}\mathbf{P} = \begin{bmatrix} 2 & 1 & 0 \\ 0 & 2 & 1 \\ 0 & 0 & 2 \end{bmatrix}$$
4. **一步计算矩阵指数 $e^{t\mathbf{A}}$**：代入定理 15.7（5）的 $3 \times 3$ Jordan 块闭式：
   $$\begin{aligned}
   e^{t\mathbf{A}} = \mathbf{P}\,e^{t\mathbf{J}_3(2)}\,\mathbf{P}^{-1}
   &= e^{2t}\begin{bmatrix} 1 & 0 & 0 \\ -1 & 1 & 0 \\ 0 & 0 & 1 \end{bmatrix}\begin{bmatrix} 1 & t & \frac{t^2}{2} \\ 0 & 1 & t \\ 0 & 0 & 1 \end{bmatrix}\begin{bmatrix} 1 & 0 & 0 \\ 1 & 1 & 0 \\ 0 & 0 & 1 \end{bmatrix} \\
   &= e^{2t}\begin{bmatrix} 1 & t & \frac{t^2}{2} \\ -1 & 1-t & t-\frac{t^2}{2} \\ 0 & 0 & 1 \end{bmatrix}\begin{bmatrix} 1 & 0 & 0 \\ 1 & 1 & 0 \\ 0 & 0 & 1 \end{bmatrix}
   = e^{2t}\begin{bmatrix} 1 + t & t & \frac{t^2}{2} \\ -t & 1 - t & t - \frac{t^2}{2} \\ 0 & 0 & 1 \end{bmatrix}
   \end{aligned}$$
   *(顺手校验 Jacobi 公式：$\det(e^{t\mathbf{A}}) = e^{6t}[(1+t)(1-t) + t^2] = e^{6t} = e^{t\,\mathrm{tr}(\mathbf{A})}$，精准吻合！)* $\blacksquare$

---

### 例题 15.3（Perron-Frobenius 正随机矩阵谱分解与稳态极限）
已知严格正矩阵 $\mathbf{M} = \begin{bmatrix} 0.7 & 0.2 \\ 0.3 & 0.8 \end{bmatrix}$（每一列元素之和均为 $1$，是典型的正列随机转移矩阵）：
1. 求出 Perron 根 $r$、归一化左/右正特征向量 $\mathbf{w}, \mathbf{v}$（满足 $\mathbf{w}^\top\mathbf{v} = 1$）与次特征值 $\lambda_2$；
2. 写出 $\mathbf{M}^k$ 的谱分解表达式，并验证 $\lim_{k\to\infty} \mathbf{M}^k = \mathbf{v}\mathbf{w}^\top$！

**无跳步解答**：
1. 观察 $\mathbf{M}^\top$ 的每行和全等于 $1$（即 $\mathbf{M}^\top\mathbf{1}_2 = 1\cdot\mathbf{1}_2$），由 Perron-Frobenius 行和夹逼界 $1 \le r \le 1$ 立得 **Perron 根 $r = 1$** 与严格正左特征向量 **$\mathbf{w} = (1, 1)^\top$**！
   - 再由迹公式立得次特征值：$\lambda_2 = \mathrm{tr}(\mathbf{M}) - r = (0.7 + 0.8) - 1 = \mathbf{0.5}$（严格满足 $|\lambda_2| = 0.5 < 1$！）；
   - 解 $(\mathbf{I}_2 - \mathbf{M})\mathbf{v} = \begin{bmatrix}0.3 & -0.2 \\ -0.3 & 0.2\end{bmatrix}\mathbf{v} = \mathbf{0}$ 且归一化使 $\mathbf{w}^\top\mathbf{v} = v_1 + v_2 = 1$，立得严格正右特征向量 **$\mathbf{v} = (0.4,\; 0.6)^\top$**！
2. 类似求得 $\lambda_2 = 0.5$ 的右/左特征向量 $\mathbf{v}_2 = (1, -1)^\top,\; \mathbf{w}_2 = (0.6, -0.4)^\top$（满足 $\mathbf{w}_2^\top\mathbf{v}_2 = 1$ 且交叉正交 $\mathbf{w}^\top\mathbf{v}_2 = \mathbf{w}_2^\top\mathbf{v} = 0$！），故：
   $$\mathbf{M}^k = 1^k\,\mathbf{v}\mathbf{w}^\top + (0.5)^k\,\mathbf{v}_2\mathbf{w}_2^\top = \begin{bmatrix} 0.4 & 0.4 \\ 0.6 & 0.6 \end{bmatrix} + 0.5^k\begin{bmatrix} 0.6 & -0.4 \\ -0.6 & 0.4 \end{bmatrix} \xrightarrow{k \to \infty} \begin{bmatrix} 0.4 & 0.4 \\ 0.6 & 0.6 \end{bmatrix} = \mathbf{v}\mathbf{w}^\top$$
   可见从任意概率分布初值 $\mathbf{p}^{(0)} = (p_1, p_2)^\top$（$p_1 + p_2 = 1$）出发，系统状态 $\mathbf{M}^k\mathbf{p}^{(0)}$ 均以 $0.5^k$ 的指数速率收敛到唯一的正平稳分布 **$(0.4, 0.6)^\top$**！$\blacksquare$

---

## 6. Python 可视化与数值/符号验证

本节配套脚本 [`scripts/ch15_eigenvalues_schur_jordan.py`](../scripts/ch15_eigenvalues_schur_jordan.py) 在 `mathexpert` Conda 环境中实跑生成两张核心配图，并用 SymPy 与 SciPy 全量核验了本章所有定理与例题：
- **图 1** 左图对比一般向量 $\mathbf{u}$ 的明显偏转与两条不变特征主轴 $\mathbf{v}_1, \mathbf{v}_2$ 的零偏转纯拉伸；右图采用 Ch 14 正交投影残差 $\|\mathbf{x}^{(k)} - (\mathbf{v}_1^\top\mathbf{x}^{(k)})\mathbf{v}_1\|_2$ 计算方向正弦误差（彻底避免 $\sqrt{1-\cos^2\theta}$ 在 $10^{-8}$ 处的半精度抵消！），精准呈现三条笔直的指数收敛速率对比射线；
- **图 2** 左图展示同谱半径 $\rho = 0.90 < 1$ 下标准亏损块 $\mathbf{J}_3(0.9)$ 先冲高至 $28.8$ 倍（强耦合块达 $114.4$ 倍）再归零的瞬态增长奇观；右图在复平面上直观呈现 $6 \times 6$ 严格正矩阵的唯一 Perron 孤星与谱隙 $\Delta = 0.77$，并与 $6 \times 6$ 周期循环非负矩阵的 6 个外圆同模根形成鲜明对照！

![第 15 章核心直觉（一）：特征向量的几何不变性与矩阵幂次的谱隙收敛机制](../assets/ch15_eigen_geometry_and_power_iter.png)

![第 15 章核心直觉（二）：Jordan 亏损块瞬态动力学与 Perron-Frobenius 谱隙定理](../assets/ch15_jordan_transient_and_perron.png)

### 完整可独立运行的 Python 脚本（逐行注释对应数学公式）

```python
"""
第 15 章配套脚本：特征值与不变特征方向、幂迭代收敛速率、Schur 酉三角化、
Cayley-Hamilton、亏损 Jordan 块瞬态增长与矩阵指数，以及 Perron-Frobenius 谱分布验证。
保存路径：scripts/ch15_eigenvalues_schur_jordan.py
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch
import sympy as sp
from scipy import linalg

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
MAT_EX1 = np.array([[4.0, 1.0], [2.0, 3.0]])   # 图 1 与例题 15.1：2×2 矩阵 (λ1=5, λ2=2)
POWER_ITER_STEPS = 28                          # 图 1 右图：幂迭代步数
RHO_TRANSIENT = 0.90                           # 图 2 左图：同谱半径 ρ < 1
TRANSIENT_STEPS = 85                           # 图 2 左图：幂次观察上限
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 15 章特征分解、Schur、Cayley-Hamilton、Jordan 矩阵指数与 Perron-Frobenius 校验。"""
    print("=" * 84)
    print("第 15 章核心数学命题：SymPy 精确符号与 SciPy / NumPy 数值验证")
    print("=" * 84)

    # 1. 例题 15.1：2×2 相似对角化与 Cayley-Hamilton 检验
    A1 = sp.Matrix([[4, 1], [2, 3]])
    P1, D1 = A1.diagonalize()
    lam = sp.Symbol("lambda")
    print("[1] 例题 15.1：2×2 相似对角化与 Cayley-Hamilton 精确符号检验:")
    print(f"    特征多项式 = {sp.factor(A1.charpoly(lam).as_expr())} | tr={A1.trace()} | det={A1.det()}")
    print(f"    P Λ P^-1 == A ? -> {P1 * D1 * P1.inv() == A1} | Cayley-Hamilton == O ? -> {A1**2 - 7*A1 + 10*sp.eye(2) == sp.zeros(2)}")

    # 2. 复矩阵 Schur 酉三角化与 Jacobi 公式 det(e^A) == e^{tr A}
    rng = np.random.default_rng(15)
    A_rand = rng.standard_normal((4, 4)) + 1j * rng.standard_normal((4, 4))
    T_schur, U_schur = linalg.schur(A_rand, output="complex")
    rec_err = np.linalg.norm(A_rand - U_schur @ T_schur @ U_schur.conj().T, "fro")
    unit_err = np.linalg.norm(U_schur.conj().T @ U_schur - np.eye(4), "fro")
    jacobi_rel = abs(np.linalg.det(linalg.expm(A_rand)) - np.exp(np.trace(A_rand))) / abs(np.exp(np.trace(A_rand)))
    print("\n[2] 复矩阵 Schur 酉三角化与 Jacobi 矩阵指数行列式公式验证 (4×4 随机复矩阵):")
    print(f"    ||A - U T U*||_F = {rec_err:.2e} | ||U* U - I||_F = {unit_err:.2e} | Jacobi 误差 = {jacobi_rel:.2e}")

    # 3. 例题 15.2：3×3 亏损矩阵 Jordan 标准型 J_3(2) 与矩阵指数 e^{tA}
    t = sp.Symbol("t", real=True)
    A2 = sp.Matrix([[3, 1, 0], [-1, 1, 1], [0, 0, 2]])
    P2 = sp.Matrix([[1, 0, 0], [-1, 1, 0], [0, 0, 1]])
    J2 = sp.Matrix([[2, 1, 0], [0, 2, 1], [0, 0, 2]])
    exp_tA2_manual = sp.simplify(P2 * (sp.exp(2 * t) * sp.Matrix([[1, t, t**2 / 2], [0, 1, t], [0, 0, 1]])) * P2.inv())
    print("\n[3] 例题 15.2：3×3 亏损矩阵 Jordan 标准型与矩阵指数 e^{tA} 精确符号验证:")
    print(f"    P^-1 A P == J_3(2) ? -> {P2.inv() * A2 * P2 == J2} | 手工闭式 == SymPy exp ? -> {sp.simplify(exp_tA2_manual - (t * A2).exp()) == sp.zeros(3)}")

    # 4. 非交换矩阵 exp(X+Y) != exp(X) exp(Y) 反例
    X_nc, Y_nc = np.array([[0., 1.], [0., 0.]]), np.array([[0., 0.], [1., 0.]])
    print(f"\n[4] 非交换反例 ||e^(X+Y) - e^X e^Y||_F = {np.linalg.norm(linalg.expm(X_nc + Y_nc) - linalg.expm(X_nc) @ linalg.expm(Y_nc), 'fro'):.6f}")

    # 5. 例题 15.3：严格正矩阵 Perron-Frobenius 秩-1 极限校验
    M3 = np.array([[0.7, 0.2], [0.3, 0.8]])
    v_pf, w_pf = np.array([[0.4], [0.6]]), np.array([[1.0], [1.0]])
    print(f"\n[5] 例题 15.3：||M^30 - v w^T||_F = {np.linalg.norm(np.linalg.matrix_power(M3, 30) - v_pf @ w_pf.T, 'fro'):.2e}")
    print("=" * 84)


def plot_eigen_geometry_and_power_iter() -> None:
    """绘制图 1：左图 2D 不变特征方向几何 + 右图幂迭代收敛速率与谱隙对比。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.4), gridspec_kw={"width_ratios": [1.02, 1.05]})

    A = MAT_EX1.copy()
    theta = np.linspace(0.0, 2.0 * np.pi, 300)
    unit_circle = np.vstack([np.cos(theta), np.sin(theta)])
    mapped_ellipse = A @ unit_circle

    ax1.axhline(0, color="#cbd5e1", linewidth=1.0, zorder=1); ax1.axvline(0, color="#cbd5e1", linewidth=1.0, zorder=1)
    ax1.plot(unit_circle[0], unit_circle[1], color="#64748b", linestyle="--", linewidth=1.6, label=r"单位圆 $\|\mathbf{x}\|_2 = 1$", zorder=2)
    ax1.plot(mapped_ellipse[0], mapped_ellipse[1], color=PALETTE["blue"], linewidth=2.2, alpha=0.82, label=r"线性变换像 $\{\mathbf{Ax} : \|\mathbf{x}\|_2=1\}$", zorder=3)

    v1 = np.array([1.0, 1.0]) / np.sqrt(2.0)
    v2 = np.array([1.0, -2.0]) / np.sqrt(5.0)
    t_ax = np.array([-5.6, 5.6])
    ax1.plot(t_ax * v1[0], t_ax * v1[1], color=PALETTE["red"], linestyle=":", linewidth=1.4, alpha=0.65, zorder=2)
    ax1.plot(t_ax * v2[0], t_ax * v2[1], color=PALETTE["green"], linestyle=":", linewidth=1.4, alpha=0.65, zorder=2)

    Av1, Av2 = A @ v1, A @ v2
    ax1.annotate("", xy=Av1, xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=2.6, mutation_scale=15), zorder=6)
    ax1.annotate("", xy=v1, xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color="#991b1b", lw=3.2, mutation_scale=14), zorder=7)
    ax1.annotate("", xy=Av2, xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["green"], lw=2.6, mutation_scale=15), zorder=6)
    ax1.annotate("", xy=v2, xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color="#166534", lw=3.2, mutation_scale=14), zorder=7)

    u_gen = np.array([-0.92, np.sqrt(1.0 - 0.92**2)])
    Au_gen = A @ u_gen
    ax1.annotate("", xy=u_gen, xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.6, mutation_scale=14), zorder=7)
    ax1.annotate("", xy=Au_gen, xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["purple"], lw=2.6, mutation_scale=14), zorder=6)
    ax1.add_patch(FancyArrowPatch(1.30 * u_gen, 1.30 * Au_gen / np.linalg.norm(Au_gen), connectionstyle="arc3,rad=0.28",
                                  arrowstyle="-|>", mutation_scale=12, color=PALETTE["purple"], lw=2.0, zorder=7))

    ax1.text(v1[0] + 0.22, v1[1] - 0.25, r"$\mathbf{v}_1$", color="#991b1b", fontsize=9.8, fontweight="bold")
    ax1.text(Av1[0] - 0.15, Av1[1] + 0.38, r"$\mathbf{Av}_1 = 5\mathbf{v}_1$" + "\n（方向零偏转！）", color=PALETTE["red"],
             fontsize=8.8, fontweight="bold", ha="center", bbox=dict(boxstyle="round,pad=0.16", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95))
    ax1.text(v2[0] + 0.24, v2[1] - 0.02, r"$\mathbf{v}_2$", color="#166534", fontsize=9.8, fontweight="bold")
    ax1.text(Av2[0] + 0.26, Av2[1] - 0.25, r"$\mathbf{Av}_2 = 2\mathbf{v}_2$" + "\n（另一不变轴！）", color="#15803d",
             fontsize=8.8, fontweight="bold", ha="left", bbox=dict(boxstyle="round,pad=0.16", facecolor="#f0fdf4", edgecolor=PALETTE["green"], alpha=0.95))
    ax1.text(u_gen[0] - 0.25, u_gen[1] + 0.42, r"普通 $\mathbf{u}$", color="#c2410c", fontsize=9.2, fontweight="bold", ha="center")
    ax1.text(Au_gen[0] + 0.25, Au_gen[1] - 0.72, r"$\mathbf{Au}$ 发生明显偏转！", color=PALETTE["purple"], fontsize=8.7,
             fontweight="bold", ha="center", bbox=dict(boxstyle="round,pad=0.16", facecolor="#faf5ff", edgecolor=PALETTE["purple"], alpha=0.95))
    ax1.set_xlim(-5.2, 5.2); ax1.set_ylim(-5.2, 5.2); ax1.set_aspect("equal")
    ax1.set_xlabel("$x_1$", fontsize=10.3); ax1.set_ylabel("$x_2$", fontsize=10.3)
    ax1.legend(loc="lower left", fontsize=8.2, framealpha=0.95)
    ax1.set_title(r"几何直觉：特征向量 = 变换 $\mathbf{A}=\left[4,1;\;2,3\right]$ 下的不变主干方向", fontsize=10.4, fontweight="bold", pad=8)

    def _power_iter_errors(M: np.ndarray, x0: np.ndarray, v_dom: np.ndarray, steps: int) -> np.ndarray:
        """用正交投影残差 ||x - (v^T x)v||_2 精准算 sin(theta_k)，彻底避开 sqrt(1-cos^2) 在 1e-8 处的半精度抵消！"""
        v_dom_u = v_dom / np.linalg.norm(v_dom)
        x = x0 / np.linalg.norm(x0)
        errs = []
        for _ in range(steps + 1):
            errs.append(max(float(np.linalg.norm(x - np.dot(x, v_dom_u) * v_dom_u)), 1e-16))
            x = M @ x
            x = x / np.linalg.norm(x)
        return np.array(errs)

    ks = np.arange(POWER_ITER_STEPS + 1)
    x0_a = np.array([1.0, -0.5])
    err_fast = _power_iter_errors(A, x0_a, v1, POWER_ITER_STEPS)
    P_basis = np.array([[1.0, 1.0], [1.0, -2.0]])
    err_slow = _power_iter_errors(P_basis @ np.diag([5.0, 4.25]) @ np.linalg.inv(P_basis), x0_a, v1, POWER_ITER_STEPS)
    err_pf = _power_iter_errors(np.array([[0.7, 0.2], [0.3, 0.8]]), np.array([1.0, 0.0]), np.array([0.4, 0.6]), POWER_ITER_STEPS)

    ax2.semilogy(ks, err_fast, "o-", color=PALETTE["blue"], linewidth=2.4, markersize=5.2, label=r"例题 15.1 矩阵 $\mathbf{A}$：谱比 $|\lambda_2/\lambda_1| = 2/5 = 0.40$")
    ax2.semilogy(ks, err_pf, "s-", color=PALETTE["green"], linewidth=2.3, markersize=5.0, label=r"例题 15.3 正矩阵 $\mathbf{M}$：谱比 $|\lambda_2/\lambda_1| = 0.50$")
    ax2.semilogy(ks, err_slow, "^-", color=PALETTE["orange"], linewidth=2.4, markersize=5.2, label=r"小谱隙对比矩阵：谱比 $|\lambda_2/\lambda_1| = 0.85$")
    ax2.semilogy(ks, np.maximum(err_fast[3] * (0.40 ** (ks - 3)) * 1.9, 1e-16), "--", color=PALETTE["blue"], alpha=0.42, linewidth=1.4, label=r"理论几何斜率 $\propto |\lambda_2/\lambda_1|^k$")
    ax2.semilogy(ks, err_slow[3] * (0.85 ** (ks - 3)) * 1.6, "--", color=PALETTE["orange"], alpha=0.45, linewidth=1.4)
    ax2.axhline(1e-15, color=PALETTE["gray"], linestyle=":", linewidth=1.2)
    ax2.text(0.4, 2.2e-16, r"双精度机器精度底线（约 $10^{-16}$）", fontsize=8.0, color="#475569")
    ax2.text(0.03, 0.09, r"核心机理：$\mathbf{A}^k\mathbf{x}_0 = \lambda_1^k [c_1\mathbf{v}_1 + c_2(\lambda_2/\lambda_1)^k\mathbf{v}_2]$" + "\n" +
             r"只要 $c_1\neq 0$ 且 $|\lambda_1|>|\lambda_2|$，副分量以 $|\lambda_2/\lambda_1|^k$ 指数湮灭！",
             transform=ax2.transAxes, ha="left", va="bottom", fontsize=8.2, color=PALETTE["dark"], linespacing=1.42,
             bbox=dict(boxstyle="round,pad=0.28", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.96))
    ax2.set_xlim(-0.5, POWER_ITER_STEPS + 0.5); ax2.set_ylim(1e-16, 4.0)
    ax2.set_xlabel("幂迭代步数 $k$", fontsize=10.4); ax2.set_ylabel(r"与主特征方向夹角正弦误差 $\sin\theta_k$（对数尺度）", fontsize=10.3)
    ax2.legend(loc="upper right", fontsize=8.0, framealpha=0.95)
    ax2.set_title(r"幂次迭代的指数统治：谱比 $|\lambda_2/\lambda_1|$ 精确控制收敛速度", fontsize=10.4, fontweight="bold", pad=8)

    fig.suptitle(r"第 15 章核心直觉（一）：特征向量的几何不变性与矩阵幂次的谱隙收敛机制", fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch15_eigen_geometry_and_power_iter.png")
    plt.close(fig)


def plot_jordan_transient_and_perron() -> None:
    """绘制图 2：左图亏损 Jordan 块瞬态暴涨 vs 对角衰减 + 右图 Perron-Frobenius 复平面谱分布。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.4), gridspec_kw={"width_ratios": [1.05, 1.0]})

    rho, ks = RHO_TRANSIENT, np.arange(TRANSIENT_STEPS + 1)
    A_diag = rho * np.eye(3)
    J_unit = np.array([[rho, 1.0, 0.0], [0.0, rho, 1.0], [0.0, 0.0, rho]])
    J_strong = np.array([[rho, 2.0, 0.0], [0.0, rho, 2.0], [0.0, 0.0, rho]])

    n_d, n_u, n_s = [], [], []
    M_d, M_u, M_s = np.eye(3), np.eye(3), np.eye(3)
    for _ in ks:
        n_d.append(float(np.linalg.norm(M_d, 2))); n_u.append(float(np.linalg.norm(M_u, 2))); n_s.append(float(np.linalg.norm(M_s, 2)))
        M_d, M_u, M_s = M_d @ A_diag, M_u @ J_unit, M_s @ J_strong

    n_d, n_u, n_s = np.array(n_d), np.array(n_u), np.array(n_s)
    peak_u_k, peak_u_val = int(np.argmax(n_u)), float(np.max(n_u))
    peak_s_k, peak_s_val = int(np.argmax(n_s)), float(np.max(n_s))

    ax1.semilogy(ks, n_s, "-", color=PALETTE["red"], linewidth=2.6, label=r"强耦合亏损块 $\mathbf{J}_3(0.9;\, 2)$（$\rho = 0.90$）")
    ax1.semilogy(ks, n_u, "-", color=PALETTE["orange"], linewidth=2.5, label=r"标准亏损 Jordan 块 $\mathbf{J}_3(0.9)$（$\rho = 0.90$）")
    ax1.semilogy(ks, n_d, "--", color=PALETTE["blue"], linewidth=2.4, label=r"可对角化纯缩阵 $0.9\,\mathbf{I}_3$（$\rho = 0.90$）")
    ax1.scatter([peak_s_k, peak_u_k], [peak_s_val, peak_u_val], color=[PALETTE["red"], PALETTE["orange"]], s=62, zorder=7)
    ax1.axhline(1.0, color=PALETTE["gray"], linestyle=":", linewidth=1.2)
    ax1.annotate(f"瞬态暴涨峰值！\n$k={peak_s_k}$ 时达 ${peak_s_val:.1f}$ 倍", xy=(peak_s_k, peak_s_val), xytext=(32, peak_s_val * 1.15),
                 fontsize=8.3, fontweight="bold", color=PALETTE["red"], bbox=dict(boxstyle="round,pad=0.22", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.6))
    ax1.annotate(f"标准块先冲至 ${peak_u_val:.1f}$ 倍\n随后才被 $0.9^k$ 压灭", xy=(peak_u_k, peak_u_val), xytext=(28, 0.16),
                 fontsize=8.2, fontweight="bold", color="#c2410c", bbox=dict(boxstyle="round,pad=0.22", facecolor="#fff7ed", edgecolor=PALETTE["orange"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=1.6))
    ax1.text(0.03, 0.05, r"代数本质：$\mathbf{J}_3(\lambda)^k = \lambda^k\mathbf{I} + k\lambda^{k-1}\mathbf{N} + \frac{k(k-1)}{2}\lambda^{k-2}\mathbf{N}^2$" + "\n" +
             r"即使 $\rho(\mathbf{A}) < 1$ 必保证 $\mathbf{A}^k \to \mathbf{O}$，多项式因子 $\frac{k(k-1)}{2}$ 仍在短期引发剧烈暴涨！",
             transform=ax1.transAxes, ha="left", va="bottom", fontsize=8.1, color=PALETTE["dark"], linespacing=1.42,
             bbox=dict(boxstyle="round,pad=0.26", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.96))
    ax1.set_xlim(0, TRANSIENT_STEPS); ax1.set_ylim(8e-5, peak_s_val * 3.8)
    ax1.set_xlabel("幂次 $k$", fontsize=10.4); ax1.set_ylabel(r"矩阵谱范数 $\|\mathbf{A}^k\|_2$（对数尺度）", fontsize=10.4)
    ax1.legend(loc="upper right", fontsize=8.1, framealpha=0.95)
    ax1.set_title(r"亏损矩阵的警示：同为 $\rho = 0.90 < 1$，Jordan 幂零项引发短期瞬态暴涨", fontsize=10.4, fontweight="bold", pad=8)

    rng_pf = np.random.default_rng(1515)
    A_pos = rng_pf.uniform(0.08, 1.0, size=(6, 6)) + 0.65 * np.roll(np.eye(6), 1, axis=1)
    A_pos = A_pos / A_pos.sum(axis=1, keepdims=True)
    eigs_pos = np.linalg.eigvals(A_pos)
    idx_r = int(np.argmax(np.real(eigs_pos)))
    r_val = float(np.real(eigs_pos[idx_r]))
    other_eigs = np.delete(eigs_pos, idx_r)
    r2_val = float(np.max(np.abs(other_eigs)))
    eigs_cyc = np.linalg.eigvals(np.roll(np.eye(6), 1, axis=1))

    ax2.add_patch(Circle((0, 0), r_val, fill=False, edgecolor=PALETTE["dark"], linestyle="--", linewidth=1.6, zorder=2))
    ax2.add_patch(Circle((0, 0), r2_val, facecolor="#dbeafe", edgecolor=PALETTE["blue"], linestyle=":", linewidth=1.5, alpha=0.35, zorder=1))
    ax2.axhline(0, color="#cbd5e1", linewidth=1.0, zorder=1); ax2.axvline(0, color="#cbd5e1", linewidth=1.0, zorder=1)
    ax2.scatter(np.real(eigs_cyc), np.imag(eigs_cyc), marker="D", s=64, facecolors="none", edgecolors=PALETTE["orange"], linewidths=2.0, zorder=5,
                label=r"周期非负矩阵（循环阵）：6 根贴满外圆 $|\lambda|=r$")
    ax2.scatter(np.real(other_eigs), np.imag(other_eigs), color=PALETTE["blue"], s=65, zorder=6,
                label=rf"严格正矩阵其余 5 根（全落内圆 $|\lambda|\leq {r2_val:.2f}$）")
    ax2.scatter([r_val], [0.0], marker="*", color=PALETTE["red"], s=250, edgecolors="#7f1d1d", linewidths=0.8, zorder=8,
                label=r"唯一正 Perron 根 $r = \rho(\mathbf{A}) = 1$（单重独占！）")
    ax2.annotate("", xy=(r_val - 0.03, 0.0), xytext=(r2_val + 0.01, 0.0), arrowprops=dict(arrowstyle="<->", color=PALETTE["red"], lw=2.3), zorder=7)
    ax2.text(0.5 * (r2_val + r_val), 0.14, f"严格谱隙\n$\\Delta={r_val - r2_val:.2f}$", ha="center", va="bottom", fontsize=8.4,
             fontweight="bold", color=PALETTE["red"], bbox=dict(boxstyle="round,pad=0.16", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95))
    ax2.text(0.50, 0.03, r"严格正（或本原）保证 $r$ 是圆周上唯一特征值 $\Rightarrow (\mathbf{A}/r)^k \to \mathbf{v}\mathbf{w}^\top$；" + "\n" +
             r"若仅非负不可约但具周期 $h$，外圆现 $h$ 个同模根，幂次永不收敛！",
             transform=ax2.transAxes, ha="center", va="bottom", fontsize=7.8, color=PALETTE["dark"], linespacing=1.38,
             bbox=dict(boxstyle="round,pad=0.24", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.96))
    ax2.set_xlim(-1.35, 1.35); ax2.set_ylim(-1.66, 1.50); ax2.set_aspect("equal")
    ax2.set_xlabel(r"实部 $\mathrm{Re}(\lambda)$", fontsize=10.3); ax2.set_ylabel(r"虚部 $\mathrm{Im}(\lambda)$", fontsize=10.3)
    ax2.legend(loc="upper left", fontsize=7.7, framealpha=0.95)
    ax2.set_title("Perron-Frobenius 复平面谱结构：严格正矩阵 vs 周期非负反例", fontsize=10.4, fontweight="bold", pad=8)

    fig.suptitle(r"第 15 章核心直觉（二）：Jordan 亏损块瞬态动力学与 Perron-Frobenius 谱隙定理", fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch15_jordan_transient_and_perron.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_eigen_geometry_and_power_iter()
    plot_jordan_transient_and_perron()
```

---

## 7. 本章小结与分级刻意练习

### 核心脉络与 4 条记忆锚点
1. **特征结构 = 算子固有谱指纹**：特征多项式 $p_{\mathbf{A}}(\lambda)=\det(\lambda\mathbf{I}_n-\mathbf{A})$ 在相似变换下纹丝不动，自动锁死 $\mathrm{tr}(\mathbf{A})=\sum\lambda_i$、$\det(\mathbf{A})=\prod\lambda_i$ 与 $\mathbf{UV}/\mathbf{VU}$ 同非零谱；能否对角化的充要分水岭在于每个特征值是否都满足 **$m_g(\lambda)=m_a(\lambda)$**。
2. **Schur 酉三角化是万能且数值稳健的母定理**：任意复方阵皆可酉相似于上三角 $\mathbf{A}=\mathbf{U}\mathbf{T}\mathbf{U}^*$；由此 5 行零漏洞拿下 **Cayley-Hamilton 定理**（彻底杜绝“代入 $\lambda=\mathbf{A}$”伪证）、2 行秒证 **Jacobi 公式 $\det(e^{\mathbf{A}})=e^{\mathrm{tr}(\mathbf{A})}$**，并将在下一章 1 行秒杀对称矩阵谱定理！
3. **Jordan 标准型、谱半径与矩阵指数**：任意复方阵均可按广义特征向量链唯一拆成 Jordan 块 $\lambda\mathbf{I}_m+\mathbf{N}_m$；$\mathbf{A}^k \to \mathbf{O} \iff \rho(\mathbf{A})<1$，但亏损块的幂零项 $\mathbf{N}_m$ 会在 $e^{t\mathbf{A}}$ 中催生 $t^j e^{\lambda t}$、在幂次中催生先暴涨再归零的瞬态增长；牢记 **$e^{\mathbf{A}+\mathbf{B}}=e^{\mathbf{A}}e^{\mathbf{B}}$ 必须以 $\mathbf{AB}=\mathbf{BA}$ 为前提**！
4. **Perron-Frobenius 单极统治**：严格正（或本原）矩阵必拥有单重、严格为正、模长独占外圆周的 Perron 根 $r = \rho(\mathbf{A})$ 及正左/右特征向量，驱使 $(\mathbf{A}/r)^k \to \mathbf{v}\mathbf{w}^\top$；一旦放松到周期非负矩阵，外圆同模多根出现、严格谱隙消失！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题
1. **五大高频陷阱体检**（判断正误，假命题必须给出具体反例！）：
   - （a）若方阵 $\mathbf{A}$ 与 $\mathbf{B}$ 拥有完全相同的特征多项式，则 $\mathbf{A}$ 与 $\mathbf{B}$ 必定相似；
   - （b）对任意 $n \times n$ 矩阵 $\mathbf{A}$ 与 $\mathbf{B}$，恒有 $e^{\mathbf{A}+\mathbf{B}} = e^{\mathbf{A}}e^{\mathbf{B}}$；
   - （c）若方阵 $\mathbf{A}$ 的谱半径满足 $\rho(\mathbf{A}) < 1$，则对所有正整数 $k \ge 1$ 必有 $\|\mathbf{A}^k\|_2 < 1$（单调缩小）；
   - （d）任何实对称矩阵都不可能存在 $\det(e^{\mathbf{A}}) \le 0$ 的情形（实际上对一切实方阵均如此！）；
   - （e）若非负矩阵 $\mathbf{A} \ge \mathbf{O}$ 是不可约的，则其主特征值 $r = \rho(\mathbf{A})$ 之外的一切特征值必严格满足 $|\lambda| < r$！
2. **不展开多项式 3 秒读谱**：求秩-1 矩阵 $\mathbf{A} = \mathbf{u}\mathbf{v}^\top \in \mathbb{R}^{n \times n}$（$\mathbf{u}, \mathbf{v} \neq \mathbf{0}$）的全部 $n$ 个特征值，并给出 $\mathbf{A}$ 可对角化的充要条件！（*提示：对 $n \times 1$ 与 $1 \times n$ 套用定理 15.1（3）的 $\mathbf{UV}/\mathbf{VU}$ 同非零谱！*）

#### 🟡 计算与手推证明题
3. **用 Cayley-Hamilton 降阶求逆与高次幂**：
   已知 $\mathbf{A} = \begin{bmatrix} 2 & 1 \\ -1 & 4 \end{bmatrix}$（注意它是一个亏损矩阵，$m_a(3)=2, m_g(3)=1$！）。不通过 Jordan 分解，直接利用 Cayley-Hamilton 定理求出 $\mathbf{A}^{-1}$ 与 $\mathbf{A}^5$！*(提示：把 $\lambda^5$ 除以 $(\lambda - 3)^2$ 求余式 $a\lambda + b$，或写 $\mathbf{A} = 3\mathbf{I} + \mathbf{N}$ 利用 $\mathbf{N}^2 = \mathbf{O}$！)*
4. **幂零矩阵的全部特征值必全为零（双向充要证明！）**：
   证明方阵 $\mathbf{A} \in \mathbb{C}^{n \times n}$ 是幂零矩阵（存在 $k \ge 1$ 使 $\mathbf{A}^k = \mathbf{O}$）**当且仅当** $\mathbf{A}$ 的全部 $n$ 个特征值皆为 $0$！（*提示：反向直接套用 Cayley-Hamilton 定理 1 行证毕，并顺手推出任何 $n$ 阶幂零矩阵必满足 $\mathbf{A}^n = \mathbf{O}$！*）
5. **证明正规矩阵（$\mathbf{A}^*\mathbf{A} = \mathbf{A}\mathbf{A}^*$）经 Schur 分解必成对角阵！**
   设复方阵 $\mathbf{A} \in \mathbb{C}^{n \times n}$ 满足**正规条件（Normal Matrix）** $\mathbf{A}^*\mathbf{A} = \mathbf{A}\mathbf{A}^*$。利用 Schur 酉三角化 $\mathbf{A} = \mathbf{U}\mathbf{T}\mathbf{U}^*$ 完整证明：**上三角阵 $\mathbf{T}$ 必为对角阵**！（*此题提前一箭双雕证完实对称、复 Hermitian、正交、酉、实反对称五大类矩阵的酉对角化定理，直接为下一章 Ch 16 谱定理吹响号角！*）

#### 🔵 Python 探索与验证题
6. 打开 [`scripts/ch15_eigenvalues_schur_jordan.py`](../scripts/ch15_eigenvalues_schur_jordan.py)：
   - 构造正文提到的数值病态微扰矩阵 $\mathbf{A}(\varepsilon) = \begin{bmatrix}0 & 1 \\ \varepsilon & 0\end{bmatrix}$，让 $\varepsilon$ 从 $10^{-2}$ 降到 $10^{-16}$，用 `np.linalg.eig` 计算特征向量矩阵 $\mathbf{P}(\varepsilon)$ 的条件数 $\kappa(\mathbf{P}(\varepsilon))$（观察它按 $\varepsilon^{-1/2}$ 飙向无穷！），并对比 `scipy.linalg.schur` 的酉阵条件数始终精确等于 `1.000000`！
   - 利用矩阵指数验证 2D 反对称旋转生成元：对 $\boldsymbol{\Omega} = \begin{bmatrix}0 & -\theta \\ \theta & 0\end{bmatrix}$，用 SymPy 计算 `exp(Omega)`，亲眼见证它精准等于 2D 旋转矩阵 $\begin{bmatrix}\cos\theta & -\sin\theta \\ \sin\theta & \cos\theta\end{bmatrix}$（第 56 章李代数 $\mathfrak{so}(2) \xrightarrow{\exp} SO(2)$ 的提前剧透！）。

---

<details>
<summary><strong>点击查看全部练习的分步参考解答（请先独立思考后再展开）</strong></summary>

#### 练习 1 解答
- **（a）假！** 特征多项式相同仅保证特征值与代数重数相同，不保证 Jordan 块结构相同！最简反例：$\mathbf{A} = \mathbf{I}_2$ 与 $\mathbf{B} = \begin{bmatrix}1 & 1 \\ 0 & 1\end{bmatrix}$ 特征多项式均为 $(\lambda - 1)^2$，但 $\mathbf{P}^{-1}\mathbf{I}_2\mathbf{P} = \mathbf{I}_2 \neq \mathbf{B}$，绝不相似！
- **（b）假！** 必须要求 $\mathbf{AB} = \mathbf{BA}$！反例见正文 4.5 节：$\mathbf{X} = \begin{bmatrix}0&1\\0&0\end{bmatrix},\; \mathbf{Y} = \begin{bmatrix}0&0\\1&0\end{bmatrix}$，$\|e^{\mathbf{X}+\mathbf{Y}} - e^{\mathbf{X}}e^{\mathbf{Y}}\|_F \approx 0.752 \neq 0$！
- **（c）假！** 反例见图 2 左图：$\mathbf{A} = \mathbf{J}_3(0.9)$ 谱半径 $\rho = 0.9 < 1$，但第 1 步 $\|\mathbf{A}\|_2 > 1$，第 19 步更冲高达 $28.8$！
- **（d）真！** 对任意实方阵 $\mathbf{A} \in \mathbb{R}^{n \times n}$，$\mathrm{tr}(\mathbf{A}) \in \mathbb{R}$，由 Jacobi 公式 $\det(e^{\mathbf{A}}) = e^{\mathrm{tr}(\mathbf{A})} > 0$（恒严格为正）！
- **（e）假！** 反例：不可约但周期 $h = 2$ 的非负置换阵 $\mathbf{A} = \begin{bmatrix}0 & 1 \\ 1 & 0\end{bmatrix}$，特征值为 $+1$ 与 $-1$，有 $|-1| = 1 = r$，无严格谱隙！

#### 练习 2 解答
把 $\mathbf{A} = \mathbf{u}\mathbf{v}^\top$ 视为 $(n \times 1) \times (1 \times n)$ 乘积，反过来乘得 $1 \times 1$ 标量 $\mathbf{v}^\top\mathbf{u}$！由定理 15.1（3）（$\mathbf{UV}$ 与 $\mathbf{VU}$ 同非零谱），立得 $\mathbf{A}$ 的全部 $n$ 个特征值为：**$\lambda_1 = \mathbf{v}^\top\mathbf{u}$ 以及 $n - 1$ 个 $0$**！
- **可对角化充要条件**：
  - 当 **$\mathbf{v}^\top\mathbf{u} \neq 0$** 时：$m_a(0) = n - 1$，又因 $\mathrm{rank}(\mathbf{A}) = 1 \implies m_g(0) = n - 1 = m_a(0)$，且 $m_g(\mathbf{v}^\top\mathbf{u}) = 1 = m_a(\mathbf{v}^\top\mathbf{u})$，故**必可对角化**！
  - 当 **$\mathbf{v}^\top\mathbf{u} = 0$** 时：全部 $n$ 个特征值都为 $0$（$m_a(0) = n$），但 $\mathrm{rank}(\mathbf{A}) = 1 \implies m_g(0) = n - 1 < n$，故**不可对角化**（事实上此时 $\mathbf{A}^2 = \mathbf{u}(\mathbf{v}^\top\mathbf{u})\mathbf{v}^\top = \mathbf{O}$ 为非零幂零阵）！
  结论：非零秩-1 矩阵 $\mathbf{u}\mathbf{v}^\top$ 可对角化 **$\iff \mathbf{v}^\top\mathbf{u} \neq 0$**！$\blacksquare$

#### 练习 3 解答
特征多项式 $p_{\mathbf{A}}(\lambda) = (\lambda - 2)(\lambda - 4) + 1 = \lambda^2 - 6\lambda + 9 = (\lambda - 3)^2$。
由 Cayley-Hamilton 定理：$\mathbf{A}^2 - 6\mathbf{A} + 9\mathbf{I}_2 = \mathbf{O}$，等价于 $(\mathbf{A} - 3\mathbf{I}_2)^2 = \mathbf{O}$！
- **求 $\mathbf{A}^{-1}$**：移项得 $\mathbf{A}(6\mathbf{I}_2 - \mathbf{A}) = 9\mathbf{I}_2 \implies \mathbf{A}^{-1} = \frac{1}{9}(6\mathbf{I}_2 - \mathbf{A}) = \frac{1}{9}\begin{bmatrix} 4 & -1 \\ 1 & 2 \end{bmatrix}$！
- **求 $\mathbf{A}^5$**：令 $\mathbf{N} := \mathbf{A} - 3\mathbf{I}_2 = \begin{bmatrix}-1 & 1 \\ -1 & 1\end{bmatrix}$（满足 $\mathbf{N}^2 = \mathbf{O}$！），故：
  $$\mathbf{A}^5 = (3\mathbf{I}_2 + \mathbf{N})^5 = 3^5\mathbf{I}_2 + 5\cdot 3^4\mathbf{N} = 243\mathbf{I}_2 + 405\mathbf{N} = \begin{bmatrix} 243 - 405 & 405 \\ -405 & 243 + 405 \end{bmatrix} = \begin{bmatrix} -162 & 405 \\ -405 & 648 \end{bmatrix} \qquad \blacksquare$$

#### 练习 4 解答
- **（$\implies$）**：设 $\mathbf{A}^k = \mathbf{O}$。对 $\mathbf{A}$ 的任意特征对 $\mathbf{Av} = \lambda\mathbf{v}$（$\mathbf{v} \neq \mathbf{0}$），递推得 $\mathbf{0} = \mathbf{A}^k\mathbf{v} = \lambda^k\mathbf{v} \implies \lambda^k = 0 \implies \lambda = 0$！故所有特征值全为 $0$。
- **（$\Longleftarrow$）**：若 $\mathbf{A}$ 的全部 $n$ 个特征值皆为 $0$，则特征多项式精准为 $p_{\mathbf{A}}(\lambda) = \lambda^n$！直接套用 Cayley-Hamilton 定理（定理 15.4），立即得出 **$\mathbf{A}^n = p_{\mathbf{A}}(\mathbf{A}) = \mathbf{O}$**！故 $\mathbf{A}$ 必为幂零矩阵（且幂零指数不超过 $n$）！$\blacksquare$

#### 练习 5 解答
由 Schur 分解写 $\mathbf{A} = \mathbf{U}\mathbf{T}\mathbf{U}^*$（$\mathbf{U}^*\mathbf{U} = \mathbf{I}_n$，$\mathbf{T}$ 上三角）。
1. 先证 $\mathbf{T}$ 也是正规矩阵：$\mathbf{T}^*\mathbf{T} = (\mathbf{U}^*\mathbf{A}^*\mathbf{U})(\mathbf{U}^*\mathbf{A}\mathbf{U}) = \mathbf{U}^*\mathbf{A}^*\mathbf{A}\mathbf{U} = \mathbf{U}^*\mathbf{A}\mathbf{A}^*\mathbf{U} = \mathbf{T}\mathbf{T}^*$！
2. 逐个比对 $\mathbf{T}^*\mathbf{T}$ 与 $\mathbf{T}\mathbf{T}^*$ 的第 $i$ 个主对角元（即 $\mathbf{T}$ 的第 $i$ 列模平方 $=$ 第 $i$ 行模平方！）：
   - **取 $i = 1$**：第 $1$ 列只有 $t_{11}$ 非零，故左侧 $(\mathbf{T}^*\mathbf{T})_{11} = |t_{11}|^2$；右侧 $(\mathbf{T}\mathbf{T}^*)_{11} = |t_{11}|^2 + \sum_{j=2}^n |t_{1j}|^2$！
     两边消去 $|t_{11}|^2$ 得 $\sum_{j=2}^n |t_{1j}|^2 = 0 \implies$ **第 1 行严格上三角元 $t_{12} = \cdots = t_{1n} = 0$**！
   - **对 $i = 2, \dots, n - 1$ 依次归纳**：假设前 $i - 1$ 行的严格上三角元全为零，于是第 $i$ 列在主对角线以上的元素 $t_{1i}, \dots, t_{i-1,i}$ 全为零！从而左侧 $(\mathbf{T}^*\mathbf{T})_{ii} = |t_{ii}|^2$，右侧 $(\mathbf{T}\mathbf{T}^*)_{ii} = |t_{ii}|^2 + \sum_{j=i+1}^n |t_{ij}|^2$，消去 $|t_{ii}|^2$ 立得第 $i$ 行严格上三角元全为零！
   归纳完成，$\mathbf{T}$ 必为**对角矩阵**！$\blacksquare$

#### 练习 6 解答
在 $\mathbf{A}(\varepsilon) = \begin{bmatrix}0 & 1 \\ \varepsilon & 0\end{bmatrix}$ 中，归一化特征向量列为 $(1, \pm\sqrt{\varepsilon})^\top / \sqrt{1+\varepsilon}$，两列夹角以 $2\sqrt{\varepsilon}$ 趋零，故 $\kappa(\mathbf{P}(\varepsilon)) = 1/\sqrt{\varepsilon}$（当 $\varepsilon = 10^{-16}$ 时条件数高达 $10^8$！）；而 Schur 酉阵条件数恒为 $1$！
对 $\boldsymbol{\Omega} = \theta\mathbf{J}$（$\mathbf{J} = \begin{bmatrix}0 & -1 \\ 1 & 0\end{bmatrix}$，满足 $\mathbf{J}^2 = -\mathbf{I}_2$，与虚数单位 $i$ 同构！），直接按幂级数拆奇偶项立得 $e^{\boldsymbol{\Omega}} = (\sum \frac{(-1)^m\theta^{2m}}{(2m)!})\mathbf{I}_2 + (\sum \frac{(-1)^m\theta^{2m+1}}{(2m+1)!})\mathbf{J} = (\cos\theta)\mathbf{I}_2 + (\sin\theta)\mathbf{J} = \begin{bmatrix}\cos\theta & -\sin\theta \\ \sin\theta & \cos\theta\end{bmatrix}$！

</details>
