# 全书纯数学深度大纲与编写计划（SYLLABUS）

> **定位**：面向具备高中数学基础、希望彻底攻克科研论文中繁杂数学概念与公式的读者。
>
> **铁律**：**100% 纯数学体系、不涉及机器学习/深度学习算法本身、绝不因篇幅省去关键数学基础**。严格按照数学内在逻辑，从集合逻辑与极限出发，一步步构建完整、扎实、可直面任何前沿论文的现代应用数学大厦。

---

## 一、为什么规划这 13 卷 57 章？（系统性自检）

读科研论文时让人望而却步的，往往不是单个孤立公式，而是**底层数学语言的断裂**。本大纲经过严格反推与逐域排查，确保以下 13 个核心纯数学板块**无一遗漏、前后严密咬合**：

1. **数学语言与离散基础（卷 1）**：攻克 $\forall, \exists, \sup/\inf, \limsup, \tilde{O}$、等价关系、证明套路、渐近与复数基础；
2. **一元微积分与实分析基础（卷 2）**：攻克 $\varepsilon$-$\delta$、Lipschitz 连续、中值定理、泰勒余项、分部积分、$\Gamma/B/\mathrm{erf}$ 特殊函数、Leibniz 积分求导与 $\delta$ 函数；
3. **线性代数与矩阵论完整体系（卷 3）**：攻克向量空间与对偶空间、四大子空间、Schur 补与 Woodbury、正交投影与 QR、Jordan 标准型与矩阵指数、谱定理与 Courant-Fischer、SVD 与矩阵范数、Kronecker/Hadamard 与张量代数；
4. **多元微积分、向量分析与矩阵微积分（卷 4）**：攻克 $\mathbb{R}^n$ 紧集与高维几何、Fréchet 微分与隐函数定理、Fubini 与雅可比变量代换、散度/拉普拉斯与高维分部积分、完整矩阵微分法；
5. **微分方程与动力系统（卷 5）**：攻克 Picard-Lindelöf 存在唯一性、线性系统矩阵指数解、Lyapunov 稳定性、RK4 数值求解、连续性方程与扩散热核 PDE；
6. **傅里叶分析与积分变换（卷 6）**：攻克傅里叶级数/变换、卷积定理、Parseval 恒等式、DFT/FFT 酉矩阵分解、拉普拉斯与 Z 变换；
7. **泛函分析与再生核空间（卷 7）**：攻克完备度量/Banach 空间、Banach 不动点定理、$L^p$ 与 Hilbert 空间、自伴算子、正定核、Mercer 定理与 RKHS；
8. **测度直觉与现代概率论（卷 8）**：攻克 $\sigma$-代数、Lebesgue 积分与控制收敛定理、Radon-Nikodym 导数、多维变量代换、条件期望投影、特征函数、完整分布图谱与指数族、**亚高斯与集中不等式**、四种收敛与 CLT 严格证明；
9. **随机过程与随机微积分（卷 9）**：攻克马尔可夫链与细致平衡、鞅与 Azuma-Hoeffding、布朗运动与二次变差、**Itô 引理、Fokker-Planck 与 Girsanov 定理**；
10. **数理统计与蒙特卡洛数学（卷 10）**：攻克 Fisher 信息与 Cramér-Rao 下界、MLE 渐近正态与 EM 收敛理论、Neyman-Pearson 与 DKW 不等式、拒绝/重要性采样与 MCMC/HMC 数学；
11. **信息论与最优传输（卷 11）**：攻克熵/互信息/DPI/Fano、微分熵与 $f$-散度、Pinsker 不等式、最大熵原理、**Wasserstein 距离、Kantorovich-Rubinstein 对偶与 Sinkhorn**；
12. **数学最优化理论（卷 12）**：攻克凸分析、强凸与 $L$-光滑、次梯度、**Fenchel 共轭与 Bregman 散度**、拉格朗日对偶与 KKT、Sion 极小极大、一阶/加速/镜像/近端/二阶/BFGS/共轭梯度与随机优化收敛证明；
13. **图论、微分几何、李群与数值分析（卷 13）**：攻克图拉普拉斯谱论、光滑流形与黎曼度量、测地线与自然梯度、矩阵李群 $SO(n)$ 与李代数 $\mathfrak{so}(n)$、IEEE-754 浮点误差、稳定归约算法与随机化数值线代。

---

## 二、全书 13 卷 57 章详细目录与进度追踪

> 状态图例：`⬜ 待编写` | `🚧 编写中` | `✅ 已完成`

### 第 1 卷：数学语言、逻辑与离散基础（4 章）
*彻底打通读懂数学证明与论文记号的第一道关卡。*

| 章节 | 标题 | 核心数学知识点 | Python 可视化 / 数值实验 | 状态 |
| :---: | :--- | :--- | :--- | :---: |
| **Ch 01** | [数理逻辑、证明方法与集合论语言](./chapters/ch01_logic_proofs_sets.md) | 命题与量词（$\forall, \exists, \exists!$）、充分/必要条件与逆否命题、直接证明/反证法/数学归纳法（弱与强）、集合运算与 De Morgan 律、笛卡尔积、指示函数 $\mathbf{1}_A$、二元关系、等价关系与偏序 | 真值表与集合运算符号验证、量词顺序几何对比、无穷指标族交集与指示函数/划分/Hasse 图 | ✅ |
| **Ch 02** | [映射、函数、实数完备性与上下确界](./chapters/ch02_maps_reals_sup_inf.md) | 映射与定义域/陪域/值域、单射/满射/双射、像与原像 $f^{-1}(B)$、函数复合与逆映射、实数完备性公理、上下界、**$\sup$（上确界）与 $\inf$（下确界）**、$\limsup$ 与 $\liminf$、绝对值与三角不等式 | 映射类型与前像/原像几何对比、有理数空洞与 $\sup$ 的 $\varepsilon$-刻画、震荡数列 $\sup/\inf/\limsup/\liminf$ 包络演化 | ✅ |
| **Ch 03** | [求和、连乘、渐近分析与组合计数](./chapters/ch03_sums_asymptotics_combinatorics.md) | $\sum$ 与 $\prod$ 运算法则、双重求和换序与 Abel 分部求和、渐近记号（$O, \Omega, \Theta, o, \omega, \tilde{O}, \sim$）、排列组合、二项式与多项式定理、容斥原理、鸽巢原理、Stirling 阶乘近似、线性递推与主定理 | 常见增长率函数双对数对比图与 $\Theta$ 双包络夹逼、三角双重求和换序网格、Stirling 近似相对误差曲线 | ✅ |
| **Ch 04** | [复数代数、欧拉公式与三角/双曲函数](./chapters/ch04_complex_euler_hyperbolic.md) | 复数域 $\mathbb{C}$、复平面与模/辐角、共轭运算、**欧拉公式 $e^{i\theta}=\cos\theta+i\sin\theta$**、De Moivre 定理、$n$ 次单位根、复指数乘法即旋转缩放、双曲函数（$\sinh, \cosh, \tanh$）与反双曲函数恒等式 | 复平面旋转乘法、$n$ 次单位根正多边形、单位圆 vs 双曲线等面积扇形与双曲/三角函数对比图 | ✅ |

---

### 第 2 卷：一元微积分与实分析基础（5 章）
*从高中直观计算升级为严格的分析工具箱，补齐所有“缺角的定理”。*

| 章节 | 标题 | 核心数学知识点 | Python 可视化 / 数值实验 | 状态 |
| :---: | :--- | :--- | :--- | :---: |
| **Ch 05** | [数列极限、级数收敛与自然常数 $e$](./chapters/ch05_sequences_series_e.md) | $\varepsilon$-$N$ 严格定义、夹逼定理、单调有界定理、Bolzano-Weierstrass 定理、Cauchy 收敛准则、自然常数 $e=\lim(1+1/n)^n$、无穷级数敛散性判别法（比较/比值/根值/积分/交错）、绝对与条件收敛（黎曼重排）、幂级数与收敛半径 | $\varepsilon$-$N$ 双层管状带、自然常数 $e$ 双路径逼近、调和级数 vs $p$-级数分水岭与黎曼重排轨迹 | ✅ |
| **Ch 06** | [函数极限、连续性与 Lipschitz 连续](./chapters/ch06_limits_continuity_lipschitz.md) | $\varepsilon$-$\delta$ 定义与去心邻域、Heine 归结定理、左右极限与间断点分类（含 Dirichlet/Thomae）、连续性运算与复合、闭区间四大定理（有界/EVT/IVT/Heine-Cantor，含一维不动点）、一致连续、**Lipschitz 连续与 $\alpha$-Hölder 连续**及其几何双锥与严格包含阶梯 | $\varepsilon$-$\delta$ 去心邻域通道、闭区间 EVT/IVT 全景、$1/x$ 非一致连续窗口与 Lipschitz 双锥 vs $\sqrt{x}$ 越界图 | ✅ |
| **Ch 07** | [一元微分学、中值定理与泰勒展开](./chapters/ch07_differentiation_mvt_taylor.md) | 导数与微分本质（局部线性逼近与 Carathéodory 刻画）、完整求导法则与零漏洞链式/反函数/隐函数/Leibniz 高阶求导、Fermat/Rolle/Lagrange/Cauchy 四大中值定理与微分版 Lipschitz 判别、洛必达法则及四大失效反例、**带 Peano 与 Lagrange 余项的泰勒定理**与 $C^\infty$ 非解析反例 $e^{-1/x^2}$、一元凸性与一二/高阶极值判别 | Lagrange 中值定理平行切线、一元凸函数弦切双界、$\sin x$ 多阶泰勒多项式逼近与 Cauchy $e^{-1/x^2}$ 全零泰勒反例图 | ✅ |
| **Ch 08** | [一元积分学、反常积分与微积分基本定理](./chapters/ch08_integration_improper_ftc.md) | Darboux 上下和与 Riemann 可积准则（连续/单调必可积与 Dirichlet 不可积）、积分 Cauchy-Schwarz 与积分中值定理、微积分基本定理（FTC I & II）、换元积分法、**分部积分法**与带积分余项泰勒公式、Wallis 乘积跨章闭环 Stirling $\sqrt{2\pi}$、两类反常积分双向 $p$-分水岭与 Dirichlet 条件收敛积分 | Darboux 上下和夹逼与 FTC I 前沿增量图、反常积分 $1/x^p$ 双向分水岭与 Dirichlet 积分条件收敛图 | ✅ |
| **Ch 09** | [特殊函数、含参变量积分与 Dirac $\delta$](./chapters/ch09_special_functions_leibniz_dirac.md) | 闭矩形一致连续与**变限/无穷区间 Leibniz 积分号下求导法则**（含控制函数与反例）、纯一维严证高斯积分 $\sqrt{\pi}$ 与 **Dirichlet 积分 $\frac{\pi}{2}$**、**Gamma 函数 $\Gamma(z)$**（负轴极点延拓、对数凸性与 **Bohr-Mollerup 唯一性定理**）、**Beta 函数 $B(\alpha,\beta)$** 与纯一维 Beta-Gamma 桥梁、**Digamma $\psi(z)$**（严证 $\psi(1)=-\gamma$ 与 Trigamma 级数）、**误差函数 $\mathrm{erf}(x)$** 与 Mill's Ratio/Chernoff 尾界、**Dirac $\delta(x)$ 广义函数**（测试函数、恒等逼近筛选定理、复合零点与 $H'(x)=\delta(x)$） | $\Gamma(x)$ 全实轴延拓与 $\psi(x)$ 零点对应、$\mathrm{erfc}(x)$ 的 Mill's Ratio 尾界夹逼、高斯窄峰逼近 $\delta(x)$ 与筛选卷积收敛图 | ✅ |

---

### 第 3 卷：线性代数与矩阵论（完整深度版，9 章）
*彻底重塑空间与算子视角，涵盖论文级全部核心矩阵分解、不等式与高级乘法。*

| 章节 | 标题 | 核心数学知识点 | Python 可视化 / 数值实验 | 状态 |
| :---: | :--- | :--- | :--- | :---: |
| **Ch 10** | [向量空间、子空间、基与维数](./chapters/ch10_vector_spaces_subspaces_basis.md) | 实/复向量空间八公理与标量域维数翻倍、子空间一步判别法与并集封闭充要定理、线性组合与张成空间 $\mathrm{span}$、线性无关与线性相关引理、基的四大等价刻画与唯一坐标 $[\mathbf{v}]_{\mathcal{B}}$、**Steinitz 替换定理**与维数良定义/扩充/缩减/满维数判别、子空间的交/和与 **Grassmann 维数公式**、**直和 $U\oplus W$**（含三子空间两两交零反例）与补子空间、**商空间 $V/U$**（陪集、良定义性证明、平行塌缩几何与 $\dim(V/U)=\dim V-\dim U$） | $\mathbb{R}^3$ 子空间交和退化与不同基底坐标网格对比图、三子空间非直和反例与商空间 $\mathbb{R}^2/U$ 陪集塌缩图 | ✅ |
| **Ch 11** | [线性映射、矩阵表示、基变换与对偶空间](./chapters/ch11_linear_maps_matrices_dual.md) | 线性映射定义与基上唯一延拓定理、核 $\ker T$ 与像 $\mathrm{im}\,T$、单射核判别与线性同构、**秩-零化度定理**与**第一同构定理（$V/\ker T \cong \mathrm{im}\,T$）**、有限维单满等价与无穷维移位反例、矩阵表示与**映射复合 $\leftrightarrow$ 矩阵乘法**、**矩阵乘法四种等价视角**（内积/列组合/行组合/秩-1 外积求和）、过渡矩阵与**相似矩阵 $\mathbf{P}^{-1}\mathbf{A}\mathbf{P}$** 及迹循环不变性、**对偶空间 $V^*$**、对偶基（等高线标尺与 Lagrange 插值基）、**对偶映射转置定理 $[T^*]=[T]^\top$**、零化子（纯对偶证 $\mathrm{rank}(\mathbf{A}^\top)=\mathrm{rank}(\mathbf{A})$）与二次对偶典范同构 $V \cong V^{**}$ | 2D 网格在旋转/缩放/剪切/投影矩阵下的 2×2 变换画廊、同算子相似对角化与对偶基等高线标尺图 | ✅ |
| **Ch 12** | [线性方程组、高斯消元、LU 分解与四大子空间](./chapters/ch12_linear_systems_lu_four_subspaces.md) | 初等行变换与可逆初等矩阵、**行最简形 RREF 唯一性定理**与行变换守恒/破坏清单、Rouché-Capelli 相容性与解空间仿射陪集 $\mathbf{x}_p+\ker(\mathbf{A})$、Gauss-Jordan 求逆、矩阵秩等价定义与**满秩分解 $\mathbf{A}=\mathbf{CR}_0$**、四大秩不等式（次可加性/乘积上界/**Sylvester 下界**/**Frobenius 三矩阵不等式**）与实/复 Gram 保秩律、**LU 乘数零串扰奇迹**与**部分选主元 PLU（$\mathbf{PA}=\mathbf{LU}$）**数值稳定性、**线性代数基本定理：Strang 四大基本子空间维数、行/列双射核心、两组正交补直和与 Fredholm 择一** | Strang 四大基本子空间正交全景图与 $\mathbb{R}^3$ 仿射解线 3D 实景、小主元无选主元 LU 崩盘 vs PLU 稳健对数误差图与 $\mathbf{PA}=\mathbf{LU}$ 结构解剖图 | ✅ |
| **Ch 13** | [行列式、分块矩阵、Schur 补与 Woodbury 恒等式](./chapters/ch13_determinants_schur_woodbury.md) | 行列式有向体积/定向几何与 Weierstrass 三大公理、范德蒙德多项式严证排列符号 $\mathrm{sgn}(\sigma)$ 与 **Leibniz 存在唯一性**、可逆性/乘积法则/转置不变性/PLU 计算法与**矩阵秩第 5 等价定义（最高阶非零子式）**、Laplace 展开与错行归零、伴随矩阵 $\mathbf{A}\,\mathrm{adj}(\mathbf{A})=\det(\mathbf{A})\mathbf{I}_n$、Cramer 法则与 Vandermonde 行列式、分块三角引理与 **Aitken 分块 LDU**、**Schur 补**四大定理（分块行列式与非交换陷阱/Guttman 秩可加/Banachiewicz 分块逆）与**顺序主子式无行交换 LU 充要条件**、双路 Schur 消元一箭双雕严证**矩阵行列式引理**/**Sylvester 恒等式**与 **Sherman-Morrison-Woodbury 恒等式**（含 Push-through） | 2D 四象限有向面积/定向翻转画廊与 3D 平行六面体体积图、双路 Schur 消元结构图与 Woodbury 百倍加速实测双对数图 | ✅ |
| **Ch 14** | [内积空间、正交投影与 QR 分解](./chapters/ch14_inner_product_orthogonality_qr.md) | 实/复内积公理（第二变量线性 $\mathbf{u}^*\mathbf{v}$ 约定与论文对照）、五大内积模型与诱导范数、**Cauchy-Schwarz 不等式**、三角不等式、勾股定理（含复数逆命题反例）、**平行四边形法则与实/复极化恒等式**（证 $L_1/L_\infty$ 非内积诱导）、标准正交基与 Parseval/Bessel、**Gram-Schmidt 正交化**与 $L^2[-1,1]$ Legendre 正交多项式、正交补 $W^\perp$ 与**唯一最佳逼近定理**、**正交投影矩阵（$\mathbf{P}^2=\mathbf{P}, \mathbf{P}^*=\mathbf{P}$）**与斜投影反例、**线性最小二乘与正规方程**双证、正交群 $O(n)$/旋转群 $SO(n)$/酉群 $U(n)$ 五大等价刻画、**QR 分解唯一性**与 **CGS/MGS/Householder 反射（防抵消符号法则）/Givens 旋转**四大算法 | 3D 空间向列空间平面正交投影与 2D 最小二乘对偶实景图、Householder 双镜面反射几何与 CGS/MGS/Householder 正交稳定性双对数大对决图 | ✅ |
| **Ch 15** | [特征值、特征向量、Schur 分解与 Jordan 标准型](./chapters/ch15_eigenvalues_schur_jordan.md) | 特征值/特征向量/谱与谱半径（含无实特征值反例）、特征多项式相似不变性与迹/行列式特征值表达、跨章用 Sylvester 证 $\mathbf{UV}/\mathbf{VU}$ 同非零谱、代数重数与几何重数（$1\le m_g\le m_a$）、相似对角化充要条件与亏损矩阵、**Schur 酉三角化分解 $\mathbf{A}=\mathbf{U}\mathbf{T}\mathbf{U}^*$**、戳穿伪证并用 Schur 5 行严证 **Cayley-Hamilton 定理**、**Jordan 标准型**（广义特征向量链、初级/幂零分解、核维数块数 X 光公式与数值病态对比）、谱半径收敛准则（$\mathbf{A}^k\to\mathbf{O}\iff\rho(\mathbf{A})<1$）与亏损块瞬态暴涨、**矩阵指数 $e^{t\mathbf{A}}$**（收敛性、可交换加法律与反例、Jacobi 公式 $\det(e^{\mathbf{A}})=e^{\mathrm{tr}(\mathbf{A})}$ 与 Jordan 闭式）、**Perron-Frobenius 定理**（Collatz-Wielandt 证法、严格谱隙、秩-1 极限与周期非负反例） | 2D 不变特征轴零偏转与幂迭代谱比收敛速率射线图、同谱半径亏损 Jordan 块瞬态暴涨曲线与 Perron-Frobenius 复平面谱隙全景图 | ✅ |
| **Ch 16** | [谱定理、二次型、正定矩阵与变分刻画](./chapters/ch16_spectral_theorem_psd_variational.md) | 实对称 $\mathbb{S}^n$/复 Hermitian $\mathbb{H}^n$ **有限维谱定理**（特征值全实、异特征子空间正交、借 Ch 15 Schur 3 行严证酉/实正交对角化与秩-1 投影和）、二次型无损对称化与合同变换（对比相似）、**Sylvester 惯性定理**（子空间维数碰撞证明）、**正定矩阵六大等价判别定理**（二次型/全正谱/Sylvester 顺序主子式/唯一正定平方根 $\mathbf{A}^{1/2}$/列满秩 Gram/**Cholesky 唯一分解 $\mathbf{A}=\mathbf{LL}^\top$**）、半正定顺序主子式失效反例、**Schur 补正定充要条件**与 **Loewner 偏序 $\mathbf{A}\succeq\mathbf{B}$**（严证逆反序律 $\mathbf{B}^{-1}\succeq\mathbf{A}^{-1}$ 并附平方不保序反例）、**Rayleigh 商**与 **Courant-Fischer 极小极大定理**、**Weyl 特征值扰动不等式**与 **Cauchy 特征值交错定理** | 正定碗/半正定槽/不定马鞍三联 3D 二次型与正交主轴图、单位圆 Rayleigh 商峰谷波浪与 $5\times 5$ Weyl 扰动护栏及 Cauchy 交错拉链图 | ✅ |
| **Ch 17** | [奇异值分解（SVD）、极分解、伪逆与矩阵范数](./chapters/ch17_svd_pseudoinverse_matrix_norms.md) | **SVD 构造性存在定理**（由 Ch 16 谱定理作用 $\mathbf{A}^*\mathbf{A}$ 严证、旋转→缩放→旋转三步几何、完全/经济/紧凑三版对照）、Strang 四大基本子空间显式标准正交基与非正规阵 $\sigma_i\neq|\lambda_i|$ 反例、**极分解 $\mathbf{A}=\mathbf{QP}$** 与**正交 Procrustes 最近正交矩阵定理**、**Moore-Penrose 伪逆 $\mathbf{A}^+$**（四大公理、5 行唯一性严证、SVD 闭式、秩亏最小范数最小二乘定理与 $(\mathbf{AB})^+\neq\mathbf{B}^+\mathbf{A}^+$ 反例）、**诱导算子范数**（$\|\cdot\|_2/\|\cdot\|_1/\|\cdot\|_\infty$ 闭式证明与 $\rho(\mathbf{A})\le\|\mathbf{A}\|$）、**Schatten $p$-范数**（谱/Frobenius/核范数）与**对偶范数**（谱范数 $\leftrightarrow$ 核范数互偶严证）、奇异值 Weyl 引理与 **Eckart-Young-Mirsky 最佳低秩逼近定理**（谱范数+Frobenius 范数双证）、**条件数 $\kappa(\mathbf{A})$** 扰动界与 $\kappa_2(\mathbf{A}^*\mathbf{A})=\kappa_2(\mathbf{A})^2$（闭环 Ch 14 伏笔）、**Gershgorin 圆盘定理**（行列圆盘交集、连通分支计数与严格对角占优可逆/正定推论） | 2D 单位圆经非对称阵 SVD 三步映射为椭圆图 + $60\times 60$ 核矩阵 Eckart-Young 低秩逼近谱/Frobenius 双曲线验证、Gershgorin 复平面圆盘特征值定位图 + 病态方程扰动放大与正规方程 $\kappa_2^2$ 恶化双对数图 | ✅ |
| **Ch 18** | [高级矩阵乘积与多重线性代数（张量）](./chapters/ch18_kronecker_hadamard_tensors.md) | **Hadamard 逐元素积**（对角/迹桥梁、**Schur 乘积定理**双证与升秩反例）、**Kronecker 积 $\mathbf{A}\otimes\mathbf{B}$**（混合乘积律、Schur 三角化严证谱/迹/交叉指数行列式、Kronecker 和指数 $e^{\mathbf{A}\oplus\mathbf{B}}=e^{\mathbf{A}}\otimes e^{\mathbf{B}}$、主子阵特征值双边夹逼）、**Roth 向量化恒等式 $\mathrm{vec}(\mathbf{AXB})=(\mathbf{B}^\top\otimes\mathbf{A})\mathrm{vec}(\mathbf{X})$** 与 Sylvester/Lyapunov 唯一解定理、**Khatri-Rao 积**（Gram 坍缩为 Hadamard 积与伪逆闭式）、多重线性映射与张量积空间泛性质、**爱因斯坦求和约定**、张量缩并/模式展开/模式-$n$ 乘积闭环、CP 秩四大反直觉奇观（**边境秩灾难完整反证**）、CP 矩阵化/Kruskal 唯一性与 **Tucker/截断 HOSVD $\sqrt{N}$-准最优误差界完整证明** | $3\times 3\otimes 3\times 3$ Kronecker 自相似块结构热力图 + $6\times 6$ 正定阵 Schur 特征值走廊夹逼图、$2\times 2\times 2$ 边境秩残差趋零/分量爆炸双曲线图 + $16\times 16\times 16$ 三阶张量 HOSVD 准最优界实证与 `np.einsum` 全校验 | ✅ |

---

### 第 4 卷：多元微积分、向量分析与矩阵微积分（5 章）
*彻底打通从一维到高维拓扑、积分换元、散度定理与矩阵求导的全部任督二脉。*

| 章节 | 标题 | 核心数学知识点 | Python 可视化 / 数值实验 | 状态 |
| :---: | :--- | :--- | :--- | :---: |
| **Ch 19** | [$\mathbb{R}^n$ 的度量拓扑与高维反直觉几何](./chapters/ch19_rn_topology_high_dim_geometry.md) | 范数三公理与 $L_p$ 范数家族（$1\le p\le\infty$，严证 $p\to\infty$ 极限与 $0<p<1$ 非凸非范数反例）、借 Ch 07 Young 不等式严证有限维 **Hölder 与 Minkowski 不等式**及 $L_p$ 单调嵌套换算、开球/开集/闭集/内点/闭包/边界与序列刻画（正式闭环 Ch 18 矩阵低秩集闭 vs 高阶张量低秩集非闭！）、坐标等价收敛/完备性与多维 Bolzano-Weierstrass、**紧集与 Heine-Borel 定理（完整零跳步闭环证明）**、多元连续开闭原像刻画与多元 EVT/Heine-Cantor、**有限维范数等价性定理完整证明**、连通性与道路连通性（多元 IVT 与拓扑学家正弦曲线反例）、**高维球体积公式 $V_d(1)=\pi^{d/2}/\Gamma(d/2+1)$（$d=5$ 唯一峰值与 Stirling 坍缩）**、“薄壳集中”、球面赤道集中与高斯薄壳半径 $r^*=\sqrt{d-1}$、以及随机向量近似正交（$\mathrm{RMS}(\cos\theta)=1/\sqrt{d}$） | $\mathbb{R}^2$ 中 $L_p$ 单位球演变与 $p=0.5$ 非凸反例图 + 高维单位球体积 $d=5$ 达峰后坍缩图、$d \in [2, 2000]$ 薄壳集中曲线 + $50,000$ 对随机向量夹角分布与精确 $(\sin\theta)^{d-2}$ 理论曲线对比图 | ✅ |
| **Ch 20** | [多元微分学、雅可比、海森与隐函数定理](./chapters/ch20_multivariate_calculus_jacobian_hessian_ift.md) | 偏导数与方向导数、**Fréchet 全微分**（唯一性、雅可比矩阵 $\mathbf{J}_{\mathbf{f}}$、三大经典反例阶梯含 $x^2 y/(x^2+y^2)$ 方向导数全存在却不可微、$C^1 \implies$ 可微折线中值证明）、梯度向量（分母布局、最快上升方向与等值面正交严证）、**雅可比矩阵版多元链式法则（零除零漏洞证明）**、向量值中值等式失效螺旋线反例与**多元中值不等式**、**Schwarz 混合偏导对称定理**完整双路径证明与 Peano 反例 $xy(x^2-y^2)/(x^2+y^2)$、实对称**海森矩阵 $\mathbf{H}_f$**、多元二阶（及多重指标高阶）泰勒展开、无约束局部极值/严格鞍点/半正定退化全分类判别、**反函数定理**（$\frac{1}{2}$-压缩迭代 + $\mathbb{R}^n$ 完备性完整自洽证明与局部可逆非全局单射反例）与**隐函数定理**（分块三角行列式 5 行推导及隐导数公式） | $f(x,y)=x^3-3xy+y^3$ 3D 鞍点/局部极小曲面与 2D 等高线/梯度向量场/海森主轴图、$f(x,y)=x^2y/(x^2+y^2)$ 3D 褶皱不可微反例与单位圆隐函数正则/奇异点几何对比图 | ✅ |
| **Ch 21** | [重积分、变量代换与高斯积分](./chapters/ch21_multiple_integrals_jacobian_gaussian.md) | $n$ 维超矩形 Darboux 上下和与零内容/Jordan 可测集、累次积分与 **Fubini-Tonelli 换序定理**（Riemann 紧盒完整证明 + 绝对可积/非负广义版及经典不可换序反例 $\frac{x^2-y^2}{(x^2+y^2)^2}$）、**多元变量代换定理与雅可比行列式 $|\det\mathbf{J}_{\boldsymbol{\Phi}}|$**（初等矩阵线性变换 $\to$ 局部 Fréchet 夹逼完整证明脉络及三大陷阱）、2D 极坐标/3D 柱球坐标与 **$n$ 维超球坐标雅可比复合映射归纳严证**（双路正式闭环 Ch 19 高维球体积公式 $V_n(R)=\frac{\pi^{n/2}R^n}{\Gamma(n/2+1)}$）、**一维与多元高斯积分完整推导**（极坐标圆盘夹逼证 $\sqrt{\pi}$、4 行证 Beta-Gamma、谱分解与 Cholesky 双证齐次多元高斯、多元配方含线性项、无复变实分析严证复指数傅里叶变换、Schur 补边际化，以及含参求导严证二阶矩 $\mathbf{A}^{-1}$ 与四阶 Isserlis/Wick 配对律；练习 4 零跳步归纳严证 Dirichlet 积分与 $L_1$ 球体积 $\frac{2^n}{n!}$） | 双曲非线性变量代换弯曲微元与雅可比切平行四边形对比图 + Fubini 反例截断极限 $\pm\frac{\pi}{4}$ 分叉与绝对积分对数发散图、2D 耦合高斯谱分解解耦几何图 + $d=3, 8$ 维非齐次高斯积分解析解 vs 蒙特卡洛 $O(N^{-1/2})$ 收敛对比图 | ✅ |
| **Ch 22** | [向量分析、散度、拉普拉斯与高维分部积分](./chapters/ch22_vector_calculus_divergence_laplacian_ibp.md) | 标量场与向量场、第一/二型曲线积分与**曲线积分基本定理**（保守场等价刻画与挖孔平面无旋非保守反例 $\mathbf{F}=(-y/r^2, x/r^2)^\top$）、参数曲面与第一/二型曲面积分（通量）、**散度 $\nabla\cdot\mathbf{F}=\mathrm{tr}(\mathbf{J}_{\mathbf{F}})$**、**旋度 $\nabla\times\mathbf{F}$**、**拉普拉斯算子 $\Delta u=\mathrm{tr}(\mathbf{H}_u)$**（乘积法则、两大零恒等式与**球面邻域均值偏差极限定理**无跳步泰勒严证、调和函数严格平均值定理及 $n$ 维径向拉普拉斯）、**格林公式**（$x$/$y$-简单域无跳步证明、复连通挖孔推广与 2D 散度化身）与 **Kelvin-Stokes 定理**、**一般 $n$ 维高斯散度定理**（简单区域无跳步证明 + 逆平方场挖球通量定律 $S_{n-1}(1)$）、**高维分部积分公式**（有界域边界项 + 全空间快速衰减无边界版 + 3 行严证**高维 Stein 引理**）与 **Green 第一/第二恒等式**（Dirichlet 能量、$-\Delta$ 半正定对称性与 Poisson Dirichlet/Neumann 边值问题唯一性） | 源/汇场（无旋有散）+ Taylor-Green 涡旋（无散有旋）+ 挖孔奇异涡旋三联图鉴、拉普拉斯圆周均值极限（含调和函数宏观恒零验证）与三大积分定理 $O(N^{-2})$ 数值网格收敛对比图 | ✅ |
| **Ch 23** | [矩阵微积分完全指南（系统微分法）](./chapters/ch23_matrix_calculus_differential_method.md) | 分子布局 vs 分母布局完整对照与统一约定、**Magnus-Neudecker 系统微分法第一识别定理 $df=\mathrm{tr}(\mathbf{G}^\top d\mathbf{X})$**、十大矩阵微分黄金法则零跳步证明（乘积、转置、迹、**逆矩阵 $d\mathbf{X}^{-1}=-\mathbf{X}^{-1}(d\mathbf{X})\mathbf{X}^{-1}$**、**Jacobi 对数行列式 $d\ln|\det\mathbf{X}|=\mathrm{tr}(\mathbf{X}^{-1}d\mathbf{X})$ 正式闭环 Ch 21 伏笔**、Hadamard 积与迹互换、逐元素函数、Kronecker 积、矩阵幂）、**对称矩阵约束陷阱（自由求导 $\mathbf{X}^{-\top}$ vs 强行消元 $2\mathbf{X}^{-1}-\mathrm{diag}(\mathbf{X}^{-1})$）**、标量对向量/矩阵求导速查表、**矩阵对矩阵求导（`vec` 向量化 + Roth 恒等式 + 交换矩阵 $\mathbf{K}_{m,n}$）**、**二阶微分与海森矩阵第二识别定理**（深度剖析 $-\ln\det\mathbf{X}$ 在一般方阵 $GL(n)$ 上因 $\mathbf{K}_{n,n}(\mathbf{X}^{-1}\otimes\mathbf{X}^{-1})$ 不定非凸而在对称正定锥 $\mathbb{S}_{++}^n$ 上坍缩为 $\mathbf{X}^{-1}\otimes\mathbf{X}^{-1}$ 严格凸！）、**计算图 DAG 前向微分（JVP）vs 反向微分（VJP）链式累积与复杂度分水岭**，以及**前向差分 vs 中心差分 vs 复步微分（Complex-Step 直达 $10^{-15}$ 机器精度）**；练习 5 零跳步严证 Hellmann-Feynman 特征值微分公式 | 例题 23.1 前向/中心/复步微分步长误差双对数 V 形图 + 前向 JVP vs 反向 VJP 计算复杂度对比图、例题 23.2 复合矩阵泛函 DAG 前向与反向伴随流示意图 + 例题 23.3 对称锥海森 $\mathbf{X}^{-1}\otimes\mathbf{X}^{-1}$ 块结构热力图 | ✅ |

---

### 第 5 卷：微分方程与动力系统基础（3 章）
*读懂所有连续时间演化、梯度流、输运方程与扩散方程的必备基石。*

| 章节 | 标题 | 核心数学知识点 | Python 可视化 / 数值实验 | 状态 |
| :---: | :--- | :--- | :--- | :---: |
| **Ch 24** | [常微分方程（ODE）基础与存在唯一性](./chapters/ch24_ode_basics_picard_lindelof.md) | ODE 基础概念与方向场、四类一阶 ODE 经典解析解法（可分离含平衡解检查、齐次、**一阶线性与积分因子法**、**Bernoulli 方程与 Logistic 模型**）、**Grönwall 不等式**（微分版与积分版零跳步严证）、**Lipschitz 条件与 Picard-Lindelöf 局部/全局存在唯一性定理**（Volterra 积分方程 + Picard 迭代阶乘收敛 + Weierstrass $M$-判别法 + 初值指数稳定界完整自洽证明）、三大条件破裂反例（**非 Lipschitz Peano 扫帚多解分叉 $y'=\sqrt{y}$**、**有限时间爆破 $y'=y^2$**、不连续无解）、高阶常系数线性 ODE（**Wronskian 与 Abel 恒等式**零跳步证明及 Peano 陷阱、解空间维数 $=n$、**指数算子移位恒等式 $P(D)[e^{rt}u]=e^{rt}P(D+r)[u]$** 严证 $m$ 重根与共轭复根结构、待定系数共振修正与 **Lagrange 常数变易法**） | Logistic 方程方向场与积分曲线族 + 非 Lipschitz $y'=\sqrt{y}$ Peano 扫帚多解分叉图、例题 24.2 Picard 迭代超指数 $1/k!$ 收敛全景与有限时间爆破 $y'=y^2$ 渐近逃逸图 | ✅ |
| **Ch 25** | [线性与非线性动力系统、稳定性与数值求解](./chapters/ch25_dynamical_systems_lyapunov_rk4.md) | 高阶 ODE 伴随矩阵降阶、线性系统 $\dot{\mathbf{x}}=\mathbf{A}\mathbf{x}+\mathbf{b}(t)$ 的**矩阵指数解 $e^{t\mathbf{A}}\mathbf{x}_0$** 与 Duhamel 公式、**线性谱稳定性定理（Hurwitz 判据 + 虚轴亏损 Jordan 块失稳）**、二维相平面 6 大平衡点与**迹-行列式 $(\tau,\Delta)$ 全分类图谱**、Lyapunov 稳定/渐近稳定严格 $\varepsilon$-$\delta$ 定义、**Lyapunov 直接法（第二法）完整紧球面 EVT 证明**与 LaSalle 原理、**连续时间 Lyapunov 矩阵方程定理**（显式闭式 $\mathbf{P}=\int_0^\infty e^{t\mathbf{A}^\top}\mathbf{Q}e^{t\mathbf{A}}\,dt$ 正式闭环 Ch 18）、**雅可比线性化定理（第一法）无跳步证明**与非双曲中心失灵反例、单步数值求解器（LTE $\to$ GTE 离散 Grönwall、显/隐式 Euler、中点 RK2 泰勒证明、**经典 RK4**）及**刚性方程与复平面绝对稳定性区域 $|R(z)|\le 1$（显式受限 vs 隐式 A-稳定/L-稳定）** | 6 大二维线性经典相平面全景（节点/焦点/鞍点/中心与实特征轴）、例题 25.3 刚性方程 $\dot{y}=-50(y-\cos t)$ 显式 Euler/RK4 爆炸 vs 隐式 Euler 稳健对比图 + 复平面绝对稳定性区域 $|R(z)|\le 1$ 全景图 | ✅ |
| **Ch 26** | [偏微分方程（PDE）导论——输运与扩散](./chapters/ch26_pde_transport_and_diffusion.md) | PDE 阶数/线性层级与**二阶线性 PDE 分类**（二维 $B^2-AC$ 与高维主部对称矩阵惯性指数：椭圆/抛物/双曲）、**Hadamard 适定性与反向热方程高频爆炸反例**、**一阶输运方程与特征线法**（常速/带源阻尼/变系数流映射 $\Phi_t$）、**拟线性 Burgers 方程有限时间激波破裂时刻 $t_b=-1/\inf g'(x)$**、**连续性方程 $\partial_t\rho+\nabla\cdot(\rho\mathbf{v})=0$ 质量守恒零跳步推导**（对比纯输运与不可压缩条件、瞬时对数密度演化与 **Liouville 体积流公式 $\frac{d}{dt}\ln|\det\mathbf{J}_{\Phi_t}|=\nabla\cdot\mathbf{v}$**）、**热传导/扩散方程 $\partial_t u=D\Delta u$**（Fick 第一定律与对流-扩散方程）、**抛物标度对称性与 $n$ 维高斯热核基本解 $\Phi_n(\mathbf{x},t)$** 零跳步推导、Cauchy 卷积解（跨章闭环 Ch 09 Dirac $\delta$ 初值收敛、瞬间 $C^\infty$ 光滑化与无限传播速度）、有界区域 **$L^2$ 能量耗散唯一性（Ch 22 Green I）与弱极值原理**（附无界 Tychonoff 预警）、**有限杆分离变量法**与高频模态 $e^{-D(n\pi/L)^2 t}$ 平方级衰减（含例题 26.2 `erf` 阶跃解、例题 26.3 巴塞尔奇倒数和及练习 3–5 d'Alembert/Neumann/Gibbs-Boltzmann 稳态！） | 常速输运时空热图与平行特征线 + 例题 26.1 收缩流连续性 vs 纯输运对比 + Burgers 特征线撞车与激波破裂全景图；1D 高斯热核演化 + 例题 26.2 阶跃 `erf` 瞬间光滑化 + 例题 26.3 有限杆时空热图 + 高频 $n^2$ 模态衰减与 $L^2$ 能量耗散校验图 | ✅ |

---

### 第 6 卷：傅里叶分析、调和分析与积分变换（3 章）
*从时域/空域切换到频域的透视镜，打通卷积、谱分解与离散系统的统一数学。*

| 章节 | 标题 | 核心数学知识点 | Python 可视化 / 数值实验 | 状态 |
| :---: | :--- | :--- | :--- | :---: |
| **Ch 27** | [傅里叶级数与连续傅里叶变换](./chapters/ch27_fourier_series_and_transform.md) | 复指数系 $\{e^{int}\}$ 与实三角系正交性、复/实傅里叶级数系数互转与共轭对称性、**有限部分和 $L^2$ 最佳逼近与 Bessel 不等式**、**Riemann-Lebesgue 引理**、**Dirichlet 核 $D_N(u)$ 闭式与 Dirichlet 逐点收敛定理完整零跳步证明**、**Wilbraham-Gibbs 精确过冲常数 $\frac{2}{\pi}\mathrm{Si}(\pi)\approx 1.1790$（~8.95% 永不消失）**与**光滑度 $\leftrightarrow$ 系数衰减阶梯**（方波 $O(n^{-1})$ / 三角波 $O(n^{-2})$ / 实解析指数衰减）、**连续傅里叶变换（FT）**三大归一化流派对照表、**高斯自对偶定理（纯实分析 4 行 ODE 证法）**、**傅里叶反演定理（高斯正则化 + Fubini + Ch 09 Dirac $\delta$ 恒等逼近完整证明）**、FT 六大核心性质（含微分变乘法 3 行复现 Ch 26 高斯热核、对偶性、广义 $\delta$ 变换）与 **Heisenberg-Pauli-Weyl 时频不确定性原理 $\Delta x\cdot\Delta\omega\ge\frac{1}{2}$（完整零跳步证明与调制高斯唯一取等条件）** | 奇方波部分和逼近 + $t=0^+$ 局部放大 Gibbs 过冲极限 + 系数衰减阶双对数阶梯 + Dirichlet 核负旁瓣图；高斯波包时频反比缩放对比 + 矩形/双边指数/三角/高斯高频尾巴半对数比拼 + 不确定性原理相图与禁区边界 | ✅ |
| **Ch 28** | [卷积定理、Parseval 恒等式与 FFT](./chapters/ch28_convolution_parseval_fft.md) | 连续/离散线性/离散循环三类卷积定义、交换/结合/分配律、**Young $L^1$ 卷积不等式**与微分光滑化遗传（辨析卷积 vs 互相关与 Wiener-Khinchin 功率谱定理）、**连续卷积定理 $\mathcal{F}\{f*g\}=\hat{f}\hat{g}$ 与乘积定理 $\mathcal{F}\{fg\}=\frac{1}{2\pi}(\hat{f}*\hat{g})$ 完整 Fubini 证明**（正式闭环 Ch 26 热核卷积与两高斯方差相加半群律）、**Fejér 一致逼近引理 + 傅里叶级数 Parseval 恒等式（正式闭环 Ch 27 Bessel 不等式！）**与 **Plancherel 能量守恒定理**（例题秒杀 $\int(\sin u/u)^4 du=\frac{2\pi}{3}$ 与四次巴塞尔和 $\frac{\pi^4}{90}$）、**DFT 对称酉 Vandermonde 矩阵 $\mathbf{U}_N=\frac{1}{\sqrt{N}}\mathbf{F}_N$**、**循环矩阵 $\mathrm{circ}(\mathbf{c})$ 的 DFT 酉对角化与离散循环卷积定理**（含零填充 $N\ge L+M-1$ 防循环混叠法则与 $O(N\log N)$ 解循环线性方程组），以及 **Cooley-Tukey 基-2 FFT 蝶形分治、$\frac{1}{2}N\log_2 N$ 复杂度推导与 $\log_2 N$ 级稀疏矩阵分解** | 矩形-指数卷积翻转滑动三帧扫描与面积映射 + 矩形自卷积 B-样条逐级光滑逼近高斯 + 无零填充循环混叠对比图；$16\times 16$ DFT 实/虚部热图 + $N=8$ 基-2 蝶形数据流图 + 朴素 $O(N^2)$ DFT vs 自写基-2 FFT（23.5×）vs `np.fft.fft`（15123×）双对数计时图 | ✅ |
| **Ch 29** | [拉普拉斯变换与 Z 变换](./chapters/ch29_laplace_and_z_transform.md) | **单边拉普拉斯变换**定义、**指数阶充分存在定理与右半平面 ROC**（含 $e^{t^2}$ 无变换反例、跨章联动 Ch 09 $\mathcal{L}\{t^\alpha\}=\Gamma(\alpha+1)/s^{\alpha+1}$ 与 **Bromwich 反演积分**）、六大核心性质（含**微分自动吃初值公式 $\mathcal{L}\{f^{(n)}\}$**、**因果卷积定理** Fubini 证明、**初值/终值定理**及虚轴/右半平面极点失效反例）、代数传递函数 $H(s)=B(s)/A(s)$ 解 ODE、**因果连续系统 BIBO 稳定性的左半平面充要判据**与**矩阵预解公式 $\mathcal{L}\{e^{t\mathbf{A}}\}=(s\mathbf{I}-\mathbf{A})^{-1}$（跨章闭环 Ch 25 Hurwitz！）**、**双边/单边 Z 变换**与圆环 ROC 唯一性辨析（同一分式 $\frac{z}{z-a}$ 与例题 29.2 三大环域对应不同序列）、单边位移吃初值与离散因果卷积、**离散系统单位圆内 BIBO 稳定充要判据（$|p_k|<1$）**、**共形映射 $z=e^{sT}$** 连续-离散全景对照及 Z 变换解线性差分方程（Fibonacci 通项、阻尼振荡与单位圆二重极点线性共振） | 拉普拉斯 $s$-平面 5 组典型极点与时域脉冲响应对应 + 例题 29.1 ODE 解析解 vs `solve_ivp` 校验 + $z=e^{sT}$ 映射图；Z 变换 $z$-平面单位圆 5 组极点与离散响应 + 例题 29.2 三大 ROC 环域 + 例题 29.3 阻尼差分方程校验图 | ✅ |

---

### 第 7 卷：泛函分析基础——度量空间、希尔伯特空间与再生核（3 章）
*从有限维 $\mathbb{R}^n$ 优雅跃迁到无穷维函数空间，看懂算子、不动点与核方法论文的严格语言。*

| 章节 | 标题 | 核心数学知识点 | Python 可视化 / 数值实验 | 状态 |
| :---: | :--- | :--- | :--- | :---: |
| **Ch 30** | [度量空间、巴拿赫空间与压缩映射定理](./chapters/ch30_metric_banach_fixed_point.md) | 抽象度量空间四公理、六大经典模型、开闭集/序列连续/Lipschitz/等距与完备子空间 $\iff$ 闭子空间、赋范线性空间与 **Banach 空间**（级数绝对收敛充要判据及 $(C[a,b],\|\cdot\|_\infty)$、$(\ell^p,\|\cdot\|_p)$ 零跳步完备性证明）、**无穷维空间三大颠覆**（$f_n(x)=x^n$ 范数不等价、$(C[0,1],\|\cdot\|_1)$ 连续斜坡列非完备漏洞、$\ell^2$ 闭单位球非紧正式闭环 Ch 19 伏笔）、**Banach 不动点定理完整证明**（先验/后验双误差界、四大条件缺一不可反例、迭代压缩 $T^m$ 推论，及**迭代阶乘压缩 + Bielecki 加权范数**双路升华 Ch 24 Picard-Lindelöf；例题 30.2 Fredholm 积分方程与例题 30.3 等价加权范数变压缩）、**$L^p$ 函数空间**（商去零测集、本质上确界、积分版 Hölder/Minkowski 零跳步严证及 $\ell^p$ vs $L^p(a,b)$ 反向嵌套铁律） | $T(x)=\cos x$ 压缩蛛网 + 先验/后验/真实误差对数对比 + 严格弱压缩 $\ln(1+e^x)$ 无不动点反例 + 2D 等价加权范数变压缩对比图；$x^n$ 范数分裂 + 连续斜坡非完备 + Fredholm 积分方程 Picard 迭代一致收敛 + $L^p(0,1)$ vs $\ell^p$ 反向嵌套实证图 | ✅ |
| **Ch 31** | [希尔伯特空间与线性算子初探](./chapters/ch31_hilbert_space_and_operators.md) | 希尔伯特空间定义与经典正反模型对照（完备内积空间 vs 非完备/非内积空间）、内积联合连续性、**闭凸集唯一最近点定理（平行四边形法则 + 完备性绕开紧性！）**与**闭子空间正交投影定理 $\mathcal{H}=M\oplus M^\perp$**（含 $(M^\perp)^\perp=\overline{M}$ 及非闭 $c_{00}\subset\ell^2$ 反例）、**有界线性算子（连续 $\iff$ 原点连续 $\iff$ 有界）**与算子 Banach 空间 $\mathcal{B}(X,Y)$（含微分算子 $d/dx$ 与 $L^2$ 点求值 $\delta_0$ 无界反例）、**Riesz 表示定理完整证明**（闭核 + 一维正交补与共轭线性等距同构）、无穷维标准正交基/Bessel/正交级数收敛充要条件与**完全标准正交系五大等价刻画（Parseval 与 $\ell^2$ 酉同构）**、$L^2[-1,1]$ Legendre 基实战、**伴随算子 $T^*$**（保范数/$C^*$-恒等式 $\|T^*T\|=\|T\|^2$/$\ker T^*=(\mathrm{im}\,T)^\perp$ 与移位算子非酉等距/谱奇观）、非紧乘法算子无特征值反例，以及**紧自伴算子谱定理（Hilbert-Schmidt 定理）完整证明**（含例题 31.3 $\min(x,y)$ 谱分解直通 Ch 32 Mercer 定理与练习 5 Volterra 范数 $2/\pi$！） | Legendre 前 5 阶标准正交基 + $|x|$ 与 $\mathrm{sgn}(x)$ 最佳 $L^2$ 投影 + Parseval 光滑度误差阶梯双对数图；$L^2$ 点求值 $\delta_0$ 尖峰爆破反例 + $\min(x,y)$ 特征函数 + 紧算子 $O(1/n^2)$ 归零谱 vs 乘法算子连续谱 + 核切片谱重构（Mercer 前奏） | ✅ |
| **Ch 32** | [正定核、Mercer 定理与再生核希尔伯特空间（RKHS）](./chapters/ch32_positive_definite_kernels_mercer_rkhs.md) | **RKHS 双定义等价性**（点求值连续性 + Ch 31 Riesz 表示定理 $\iff$ 再生核 $k(\cdot, x)$ 与**再生性 $f(x)=\langle k(\cdot,x),f\rangle_{\mathcal{H}}$**）、唯一性与**核逐点控制界 $|f(x)|\le\sqrt{k(x,x)}\|f\|_{\mathcal{H}}$**（RKHS 强收敛推逐点/一致收敛）、**正定核**定义与**七大构造封闭律**（跨章调用 Ch 18 Schur 乘积定理证核乘积正定与 $\exp(k)$ 正定）、六大经典核家族（多项式核、**高斯 RBF 核双路正定性严证与无穷维性证明**、Laplace 核、**Sobolev/Brownian 核 $\min(x,y)$ 与 $H_0^1[0,1]$**、**带限 $\mathrm{sinc}$ 核 3 行证 Whittaker-Shannon 采样定理**）及顶帽核非正定负特征值反例、**Moore-Aronszajn 定理完整四步零跳步构造性证明**、**Mercer 特征函数展开定理（Dini 一致收敛）**与 **RKHS 椭圆体范数公式 $\|f\|_{\mathcal{H}_k}^2=\sum |c_n|^2/\lambda_n$**，以及**广义表示定理（Representer Theorem）纯泛函 5 行完整证明**与二次变分闭式解 $(\mathbf{K}+\lambda\mathbf{I}_n)\boldsymbol{\alpha}=\mathbf{y}$（例题 32.3 Sobolev 折线样条三对角逆阵实证！） | 高斯 RBF 核 Mercer 前 5 阶特征函数 + 四大核特征值衰减阶梯 + 不同核 RKHS 单位球面函数光滑度对比 + 顶帽核负特征值反例图；核截面拼图 + Sobolev 折线样条 + 高斯核表示定理最优解演化 + 正交分量 $f_\perp$ 观测点归零且严增范数实证图 | ✅ |

---

### 第 8 卷：概率论与测度基础（从公理到集中不等式，6 章）
*彻底补全现代概率论的严谨语言、分布图谱与高维集中不等式兵器库。*

| 章节 | 标题 | 核心数学知识点 | Python 可视化 / 数值实验 | 状态 |
| :---: | :--- | :--- | :--- | :---: |
| **Ch 33** | [测度论直觉与概率公理体系](./chapters/ch33_measure_theory_and_probability_axioms.md) | 为什么需要测度论（**Vitali 不可测集悖论**零跳步反证）、**$\sigma$-代数（$\mathcal{F}$）**与 Borel 集 $\mathcal{B}(\mathbb{R})$ 四类等价生成元、**Kolmogorov 概率空间 $(\Omega,\mathcal{F},P)$** 与四大测度模型（计数/Dirac $\delta_{x_0}$ 闭环 Ch 09/Lebesgue 与零测集/康托集）、Union Bound 与**测度上下连续性定理**（附无穷测度反例）、条件概率/全概率/贝叶斯/独立性（含三硬币两两独立 $\neq$ 相互独立反例）、可测函数/随机变量/推前分布律与**二进简单函数单调逼近定理**、**Lebesgue 积分四步构造**（正式闭环 Ch 08 Dirichlet 积分为 $0$ 与 Ch 30 $L^1$ 完备性！）与**三大收敛定理（MCT $\implies$ Fatou $\implies$ DCT 全链路零跳步严证及缺失条件反例，含练习 3 DCT 秒证 Leibniz 求导！）**、绝对连续 $P\ll Q$、奇异测度 $P\perp Q$ 与 **Radon-Nikodym 导数 $\frac{dP}{dQ}$**（四大微积分法则、混合分布统一与期望换测度公式） | Riemann 横切 vs Lebesgue 沿 $y$ 轴分层聚拢原像彩带 + 二进简单阶梯单调逼近 + Dirichlet 闭环对比图；DCT 天花板护盾 + Fatou 严格不等式尖峰逃逸 + 混合测度 $P=\frac{2}{3}\mathrm{Exp}(1)+\frac{1}{3}\delta_0$ 统一密度 + Radon-Nikodym 导数 $\frac{dP}{dQ}=2e^{-x}$ 重加权图 | ✅ |
| **Ch 34** | [随机变量分布、多维变换与条件期望](./chapters/ch34_distributions_transformations_cond_exp.md) | **CDF 四大公理性质（càdlàg）与跳跃原子公式**（调用 Ch 33 测度上下连续性）、PMF/PDF（Radon-Nikodym 视角与密度 $>1$ 预警）、**广义分位数函数 $F_X^{-1}(u)$ 核心等价引理**、**逆变换采样定理（任意分布普适）**与连续 **PIT**（附离散反例）、联合 CDF 二阶差分非负反例、边缘化/条件密度与独立性（附非矩形支撑集反例）、**一维单调/多对一变换公式（$\chi_1^2$）**与**多维微分同胚雅可比变量代换定理**（联动 Ch 20–21，推导 **Box-Muller 变换**、例题 34.1 **Gamma-Beta 和/比独立性奇迹**、辅助变量法导出**独立和卷积公式**与**比值 Cauchy 密度**）、**次序统计量分布**（$X_{(k)}$ 二项尾和求导裂项严证、联合次序密度、均匀 $\mathrm{Beta}(k,n-k+1)$ 与例题 34.2 指数 Rényi 独立间距）、Borel-Kolmogorov 零概率悖论预警、**Kolmogorov 条件期望 $\mathbb{E}[X\mid\mathcal{G}]$ 公理化定义**（调用 Ch 33 Radon-Nikodym 严证存在唯一性并验证离散/连续退化）、**$L^2$ 希尔伯特空间正交投影定理（联动 Ch 31！）**与最佳均方逼近（例题 34.3 非矩形域抛物线条件期望 vs 最佳线性回归）、条件期望七大核心运算律（含“已知信息提出来”四步机严证、**重期望塔性质**、条件 Jensen）以及**全方差/全协方差公式双路严证（勾股定理 + 代数展开）** | 混合分布右连续 CDF 与广义分位数映射 + 独立 Gamma 经 $(X+Y, X/(X+Y))$ 变换前后等高线对比 + 高斯比值重尾 Cauchy 图；$n=5$ 均匀次序统计量 $\mathrm{Beta}$ 家族 + 非矩形域条件期望曲线 vs 线性逼近 + $L^2$ 扰动勾股抛物线 + 全方差能量分解图 | ✅ |
| **Ch 35** | [数字特征、矩母函数与特征函数](./chapters/ch35_moments_mgf_characteristic_functions.md) | 期望线性性（无须独立 + 指示函数拆解）、LOTUS 与**非负随机变量尾积分公式**（Ch 21 Tonelli 严证）、协方差矩阵半正定性 $\boldsymbol{\Sigma}\in\mathbb{S}_+^d$、仿射律、**二次型期望公式 $\mathrm{tr}(\mathbf{M}\boldsymbol{\Sigma})+\boldsymbol{\mu}^\top\mathbf{M}\boldsymbol{\mu}$** 与 Pearson $|\rho|\le 1$（Cauchy-Schwarz 严证）、高阶矩嵌套存在性、偏度 $\gamma_1$ 与超额峰度 $\gamma_2$（严证下界 $\gamma_2\ge\gamma_1^2-2$）、**Heyde (1963) 对数正态矩非唯一性反例**（同矩不同分布）、**矩母函数 MGF**（凸收敛域、DCT 求导产矩、独立和乘法与三大重尾失效短板）、**特征函数 $\varphi_X(t)=\mathbb{E}[e^{itX}]$**（六大黄金性质：普遍存在/共轭对称/全实轴一致连续/正定核联动 Ch 32 Bochner/独立乘法/原点光滑度 $\leftrightarrow$ 矩与泰勒展开；附练习 5 Fatou 严证 $\varphi''(0)$ 存在 $\implies\mathbb{E}[X^2]<\infty$！）、**Lévy 密度反演公式**（高斯平滑正则化严证）、**Lévy 一般反演公式与分布唯一性定理**（Ch 09 Dirichlet 积分 $\frac{\pi}{2}$ + DCT 零跳步严证）、多维 **Cramér-Wold 装置**与独立性 Kac 判据、五大经典分布特征函数（零留数反演秒推 Cauchy $e^{-\gamma|t|}$ 及样本均值永不收缩奇观），以及**累积量（Cumulants）**（$\kappa_4=\mu_4-3\sigma^4$ 起源、独立和全阶严格可加性、高阶累积量 $m^{1-n/2}\to 0$ 透视 CLT 与练习 3 PGF 随机和复合公式！） | 五大分布特征函数全景 + 原点抛物顶 vs Cauchy 尖角放大 + Heyde 对数正态同矩波浪密度与分离特征函数图；Lévy 反演还原 $\mathrm{Unif}(-1,1)$ 多阶卷积 + $(\sin t/t)^n$ 频域压瓣 + Cauchy 均值永不收缩 + 高阶累积量 $m^{1-n/2}$ 双对数归零阶梯图 | ✅ |
| **Ch 36** | [核心概率分布图谱与指数族](./chapters/ch36_distributions_gallery_and_exponential_family.md) | 六大离散族（Bernoulli/Binomial/Categorical/Multinomial/Geometric/Poisson，含负协方差与**离散/连续无记忆性唯一充要定理**）；11 大连续族（Uniform/Exponential/Gamma/$\chi_\nu^2$/Beta/**Dirichlet** 独立 Gamma 归一化严证与聚合性质/Laplace/Cauchy/**学生 $t_\nu$** 变量代换严证/**Wishart $\mathcal{W}_d(\nu,\mathbf{V})$**/**Gumbel** 极值起源、均值 $\gamma$/方差 $\frac{\pi^2}{6}$ 与 **Gumbel-Max 独立性恒等式**）；**多元高斯分布完整推导**（特征函数/Cramér-Wold/仿射等价定义、边缘高斯非联合高斯反例、Cholesky 密度与马氏 $\chi_d^2$、仿射/边际/独立性、**Schur 补条件分布双路零跳步严证**、**精度矩阵零元 $\Lambda_{ij}=0 \iff X_i\perp X_j\mid\mathbf{X}_{-\{i,j\}}$**，以及练习 3 Cochran 样本均值与方差独立 5 行严证！）；**指数族统一框架**（规范形式、Ch 30 Hölder 严证 $\Omega_{\text{nat}}$ 与 $A(\boldsymbol{\eta})$ 凸性、**$\nabla A=\mathbb{E}[\mathbf{T}]$ 与 $\nabla^2 A=\mathrm{Cov}(\mathbf{T})$ 严证**、七大分布规范速查表与非指数族反例，以及**共轭先验超参数加法闭合定理**） | Gamma/Beta/学生 $t$ 重尾对数阶梯 + 指数最大值收敛于 Gumbel 图谱；二维高斯马氏椭圆/特征主轴 + Schur 补条件切片 + 三维 AR(1) 稠密 $\mathbf{\Sigma}$ vs 稀疏精度阵 $\mathbf{\Lambda}$ 热图 + Beta-Binomial 共轭后验演化图 | ✅ |
| **Ch 37** | [概率不等式与测度集中理论](./chapters/ch37_concentration_inequalities_and_jl.md) | Markov、Chebyshev（附练习 3 **Cantelli 单边不等式**严证）、Cauchy-Schwarz、**Jensen 不等式**（支撑直线严证与等号条件）、Union Bound 与 **Chernoff 指数技巧**（Fenchel 共轭伏笔）；**亚高斯（Sub-Gaussian）**独立和封闭性、Popoviciu 方差界、**Hoeffding 引理（指数族倾斜测度极简严证）**与 **Hoeffding 不等式**（附练习 1 两两独立反例与练习 2 亚高斯最大值 $\sigma\sqrt{2\ln M}$ 界）；**亚指数（Sub-Exponential）**双态相变尾界、$\chi_1^2-1\in\mathrm{SE}(4,4)$ 严证与方差感知 **Bernstein 不等式**完整推导（例题 37.1 稀疏二项领先 Hoeffding 超 $4.2\times 10^4$ 倍！）；**McDiarmid 有界差分不等式**（Doob 鞅差分分解 + 塔性质 + 条件 Hoeffding 零跳步严证，例题 37.2 空箱数与练习 4 KS 统计量）；**Johnson-Lindenstrauss 引理完整 4 步零跳步证明**（高斯投影 $\to\chi_k^2/k\to$ 精确双尾 Chernoff $\to$ Union Bound，附练习 5 Rademacher 亚高斯版）与**矩阵集中初探（迹指数 Markov + Golden-Thompson + Matrix Bernstein）** | 对称/稀疏二项五大尾界对数大比拼 + $\frac{1}{k}\chi_k^2-1$ 双态相变 + McDiarmid 空箱集中图；JL 保距直方图（$11,175$ 对距离）+ $d=500$ vs $d=5000$ 维度无关重合曲线 + $\chi_k^2/k$ 失真界 + $20\times 20$ Matrix Bernstein 谱范数收敛图 | ✅ |
| **Ch 38** | [随机变量收敛模式与极限定理](./chapters/ch38_convergence_modes_lln_clt.md) | 几乎必然（a.s.）、$L^p$、依概率（$P$）、依分布（$d$，含 Portmanteau 等价刻画与连续点豁免反例）四大收敛模式完整蕴含图与全链路零跳步证明（含常数极限逆袭 $d\iff P$、Riesz 子列抽取定理与一致有界逆袭）及五大经典不可逆反例（打字机序列/窄高尖峰/对称取负）；**第一与第二 Borel-Cantelli 引理**完整证明（含缺独立性反例与练习 2 严证 $\limsup Z_n/\sqrt{2\ln n}=1$ a.s.！）；**弱大数定律（WLLN：Chebyshev 两两不相关版 & Khinchin 特征函数版）**与**强大数定律（SLLN：Cantelli 四阶矩完整严证 & Kolmogorov 必要方向由第二 BC 证破！）**；**Lévy 连续性定理**（含质量逃逸反例）、**经典中心极限定理（CLT）完整无跳步特征函数证明（望远镜复连乘引理绝不乱取复对数！）**、多维 CLT（Cramér-Wold 3 行秒证）、Lindeberg-Feller/Lyapunov 推广与 **Berry-Esseen 收敛速率定理**；**连续映射定理（CMT）**、**Slutsky 定理**（含收敛等价引理与非定常极限反例，例题 38.2 学生化均值）与**一阶、二阶（$g'(\theta)=0$ 卡方相变！）及多维 Delta 方法**（例题 38.3 Logit/Fisher 反正弦稳定方差变换与练习 4 Scheffé 引理、练习 5 比值渐近方差） | 打字机序列时空热图 + 例题 38.1 独立尖峰 $(\alpha,\beta)$ 收敛相图 + Exp(1) SLLN vs Cauchy 崩溃 + Riesz $2^{-k}$ 抽稀触发 BC 图；偏态 Exp(1) CLT 密度演化 + Berry-Esseen $O(n^{-1/2})$ 与 Gil-Pelaez 零噪声反演 Unif $O(n^{-1})$ 双对数图 + Slutsky 学生化均值 + 二阶 Delta 卡方相变与 Fisher 稳定方差图 | ✅ |

---

### 第 9 卷：随机过程与随机微积分（4 章）
*打通离散马尔可夫链、鞅论到连续布朗运动与 Itô SDE 的现代随机分析全链路。*

| 章节 | 标题 | 核心数学知识点 | Python 可视化 / 数值实验 | 状态 |
| :---: | :--- | :--- | :--- | :---: |
| **Ch 39** | [离散时间马尔可夫链与遍历理论](./chapters/ch39_markov_chains_and_ergodicity.md) | 齐次马尔可夫性、行随机转移概率矩阵 $\mathbf{P}$（附列随机矩阵对照）、**Chapman-Kolmogorov 方程**与谱半径界 $|\lambda|\le 1$；互通类等价划分、不可约性、周期性与延迟链 $\frac{1}{2}(\mathbf{I}+\mathbf{P})$（练习 2）、**常返/瞬过格林函数充要判据**（有限不可约链全正常返、练习 3 吸收链基本矩阵 $\mathbf{N}=(\mathbf{I}-\mathbf{Q})^{-1}$ 与练习 4 **Pólya 醉汉定理 1D/2D 常返 vs 3D 瞬过** Stirling 严证！）；平稳分布 $\boldsymbol{\pi}^\top\mathbf{P}=\boldsymbol{\pi}^\top$ 存在唯一性与回归时间倒数公式 $\pi_i=1/\mathbb{E}_i[T_i^+]$、**细致平衡条件（可逆性）**与时间反演对称性（附非可逆环流反例与 Kolmogorov 环路判据，练习 6 Metropolis 构造前奏）；全变差距离 $\|\cdot\|_{\mathrm{TV}}$ 与变分刻画、**有限链遍历定理**（Doeblin 矩阵收缩 + 回归周期 SLLN 双证）、**可逆链对称相似化 $\mathbf{S}=\mathbf{D}_\pi^{1/2}\mathbf{P}\mathbf{D}_\pi^{-1/2}$**（召唤 Ch 16 实对称谱定理）、**绝对谱隙 $\gamma_*$ 与混合时间精确双边夹逼公式**（例题 39.2 双团瓶颈链 $t_{\mathrm{mix}}=\Theta(1/\varepsilon)$ 精确谱解）；带折扣回报的线性与非线性 **Bellman 算子**、Blackwell 单调平移证 **$L_\infty$-压缩与 Ch 30 Banach 唯一不动点**（深度剖析无权 $L_2$ 膨胀反例 $\gamma\|\mathbf{P}\|_2=0.8\sqrt{2}>1$ 与练习 5 平稳加权 $L^2(\pi)$ 压缩！） | 反射生灭链分布收敛 + 单轨道遍历定理 vs 周期翻转链 + 双团瓶颈链 TV 衰减 + 可逆全实谱 vs 非可逆复谱图；混合时间双边夹逼走廊 + Pólya 1D/2D/3D 返回概率双对数图 + 非线性 Bellman Picard 先验/后验界 + $L_\infty$ 压缩 vs $L_2$ 膨胀几何图 | ✅ |
| **Ch 40** | [鞅论、停时与相依序列集中](./chapters/ch40_martingales_stopping_times_azuma.md) | 信息流（Filtration $\{\mathcal{F}_n\}$）、适配与可预测过程、鞅/下鞅/上鞅公理与 $L^2$ 鞅差分正交性；五大核心构造（独立和与二次鞅、De Moivre/Wald 指数鞅、Doob 信息揭晓鞅、凸函数下鞅、**鞅变换 / 离散随机积分定理**）与 **Doob 唯一分解定理**；停时（正反例与封闭运算，正式闭环 Ch 39 强马尔可夫性伏笔！）、停止鞅引理与 **Doob 可选停时定理（OST 三大护栏零跳步完整证明 + 无下界首中 $+1$/倍投法破产反例 + 例题 40.1 赌徒破产 & 例题 40.2 ABRACADABRA 公平赌场鞅魔法 + 练习 3 Wald 第一/第二恒等式！）**；**Doob 极大值不等式**（及 Kolmogorov 极大值推论）与 **Azuma-Hoeffding 相依集中不等式完整证明**（正式统一 Ch 37 Hoeffding 与 McDiarmid，例题 40.3 Pólya 罐子鞅与随机图色数曝光鞅 + 练习 5 **Freedman 鞅版 Bernstein 不等式**！）；**Doob 上穿不等式**、**鞅收敛定理**与非一致可积乘积鞅 $M_n\xrightarrow{\text{a.s.}}0$ 却 $\mathbb{E}[M_n]\equiv 1$ 反例（正式闭环 Ch 38 一致可积性 UI 伏笔！） | 公平随机游走停时吸收边界轨迹 + 有限本金倍投法期望归零图 + Pólya 罐子鞅收敛与 $\mathrm{Beta}(2,2)$ 极限 + 乘积鞅非 $L^1$ 尖峰逃逸图；强相依鞅终点/运行最大值 Azuma 指数护栏 + Doob/Kolmogorov vs 指数最大值界 + ABRACADABRA 6 模式对比 + Pólya 永久集中带图 | ✅ |
| **Ch 41** | 泊松过程、连续时间链与布朗运动 | 计数过程与泊松过程（指数到达间隔与无记忆性）、连续时间马尔可夫链（生成元矩阵 $\mathbf{Q}$ 与 Kolmogorov 方程）、**布朗运动（维纳过程 $W_t$）** 严格定义、尺度不变性、处处连续处处不可微、**总变差无穷与二次变差 $(dW_t)^2=dt$** | 布朗运动多尺度放大自相似图 + 二次变差随网格加密收敛到 $T$ 的数值验证图 | ⬜ |
| **Ch 42** | Itô 随机微积分与随机微分方程（SDE） | 普通微积分为何对布朗运动失效、**Itô 随机积分**与 Itô 等距、**Itô 引理（一维与多维）完整推导**、Itô vs Stratonovich、几何布朗运动与 **Ornstein-Uhlenbeck（OU）过程**精确解、**Fokker-Planck 前向与 Kolmogorov 后向 PDE**、**Girsanov 测度变换定理**与时间反演 SDE（Anderson 公式） | Euler-Maruyama 模拟 OU 过程多条路径与解析 Fokker-Planck 密度包络对比图 | ⬜ |

---

### 第 10 卷：数理统计与蒙特卡洛计算（4 章）
*从概率模型反推未知参数的严谨理论，加上高维积分与采样的完整数学引擎。*

| 章节 | 标题 | 核心数学知识点 | Python 可视化 / 数值实验 | 状态 |
| :---: | :--- | :--- | :--- | :---: |
| **Ch 43** | 点估计理论、Fisher 信息与 Cramér-Rao 下界 | 统计量与抽样分布、估计量的偏差/方差/均方误差（MSE）分解、无偏性/一致性/充分性（Neyman 因子分解定理）、Rao-Blackwell 定理、**Score 函数、Fisher 信息量与信息矩阵 $\mathbf{F}(\boldsymbol{\theta})$**、**Cramér-Rao 下界完整证明** | 不同样本量下估计量分布收窄与 Cramér-Rao 方差下界包络图 | ⬜ |
| **Ch 44** | 最大似然、贝叶斯推断与 EM 收敛理论 | 矩估计、**最大似然估计（MLE）** 的一致性与渐近正态性（$\sqrt{n}(\hat{\theta}-\theta^*)\xrightarrow{d}\mathcal{N}(0,\mathcal{I}^{-1})$）推导、贝叶斯推断（先验/似然/后验/MAP/后验均值与中位数的决策论最优性）、**EM 算法数学理论**（基于 Jensen 不等式的变分下界与单调不减收敛证明） | 贝叶斯共轭后验随数据演化图 + EM 迭代中下界函数紧贴对数似然上升的几何图 | ⬜ |
| **Ch 45** | 假设检验、置信区间与非参数统计基础 | 原假设/备择假设、第一类与第二类错误、显著性水平、功效函数与 $p$ 值本质、**Neyman-Pearson 引理证明**、广义似然比检验与 Wilks 定理、枢轴量与置信区间、经验分布函数、**Glivenko-Cantelli 与 DKW 不等式**、核密度估计（KDE）渐近偏差-方差分析 | 拒绝域与两类错误面积图、经验 CDF 与 DKW 一致置信带可视化 | ⬜ |
| **Ch 46** | 蒙特卡洛积分与采样数学 | 蒙特卡洛积分与维数无关 $O(1/\sqrt{N})$ 收敛、方差缩减（对偶变量/控制变量/分层）、逆变换采样、**拒绝采样（Rejection Sampling）无偏性证明**、**重要性采样（IS）**与自归一化 IS 及有效样本量 ESS、**MCMC**：**Metropolis-Hastings** 细致平衡证明、Gibbs 采样、Langevin（ULA/MALA）与哈密顿蒙特卡洛（HMC）相空间守恒直觉 | 拒绝采样/重要性采样权重退化对比图 + Metropolis-Hastings 在双峰分布上的采样轨迹图 | ⬜ |

---

### 第 11 卷：信息论与最优传输数学（3 章）
*度量不确定性、信息量与概率分布之间“几何距离”的三大现代框架。*

| 章节 | 标题 | 核心数学知识点 | Python 可视化 / 数值实验 | 状态 |
| :---: | :--- | :--- | :--- | :---: |
| **Ch 47** | 离散信息论——熵、互信息与核心不等式 | 香农信息量公理、自信息、**香农熵 $H(X)$**、联合熵与条件熵、链式法则、交叉熵 $H(p,q)$、**KL 散度 $D_{\mathrm{KL}}(p\|q)$**（Gibbs 不等式、非对称性、链式法则、联合凸性）、**互信息 $I(X;Y)$**、**数据处理不等式（DPI）**、**Fano 不等式**、渐近均分性（AEP）与典型集 | 二元熵曲线、前向 KL（均值覆盖）vs 反向 KL（模式锁定）拟合双峰分布对比图 | ⬜ |
| **Ch 48** | 微分熵、$f$-散度家族与最大熵原理 | 连续**微分熵 $h(X)$**（非负性失效与缩放变换律）、固定方差下高斯分布最大化微分熵严格证明、**$f$-散度统一理论**（TV、$\chi^2$、Squared Hellinger、JS、KL）与变分对偶表示、**Pinsker 不等式完整证明**、Rényi 散度、**最大熵原理**（用拉格朗日乘子推导均匀/指数/高斯/Gibbs 分布） | 多种 $f$-散度生成函数 $f(t)$ 曲线对比与同一分布族的散度数值对照图 | ⬜ |
| **Ch 49** | 最优传输（OT）与 Wasserstein 距离 | Monge 传输问题与 **Kantorovich 松弛**、耦合矩阵/测度空间 $\Pi(\mu,\nu)$、**$p$-Wasserstein 距离**（几何直觉：为什么支持集不重叠时 KL 无穷而 $W_p$ 连续平滑？）、**Kantorovich-Rubinstein 对偶定理**、一维 Wasserstein 分位数闭式解、**熵正则化最优传输与 Sinkhorn-Knopp 迭代** | KL 散度 vs Wasserstein 距离随分布平移变化对比图 + 2D 最优传输耦合计划图 | ⬜ |

---

### 第 12 卷：数学最优化理论（凸、约束、非凸与随机，5 章）
*彻底掌握读懂一切优化定理、对偶推导与算法收敛率证明的核心骨架。*

| 章节 | 标题 | 核心数学知识点 | Python 可视化 / 数值实验 | 状态 |
| :---: | :--- | :--- | :--- | :---: |
| **Ch 50** | 无约束优化与凸分析核心 | 局部/全局极小点、强制性与解存在性、一二阶最优性条件与严格鞍点、仿射集/凸集/凸锥（含半正定锥 $\mathbb{S}_+^n$）、**分离与支撑超平面定理**、凸函数 0/1/2 阶刻画与上境图、保凸运算、**$\mu$-强凸与 $L$-光滑性（下降引理）**、非光滑**次微分 $\partial f$**、**Fenchel 共轭 $f^*$ 与 Fenchel-Young 不等式**、**Bregman 散度** | 凸函数上境图与支撑超平面、$L$-光滑二次上界与 $\mu$-强凸二次下界包络图、Fenchel 共轭几何图 | ⬜ |
| **Ch 51** | 约束优化、拉格朗日对偶、KKT 与极小极大 | 等式约束拉格朗日乘子几何与隐函数证明、一般约束与拉格朗日函数 $\mathcal{L}(\mathbf{x},\boldsymbol{\lambda},\boldsymbol{\nu})$、**对偶函数（恒凹性证明）与对偶问题**、弱对偶与强对偶、**Slater 条件**、**KKT 四大条件完整推导**与经典求解（二次规划、概率单纯形投影）、鞍点与 **Sion 极小极大定理** | 等高线与约束边界相切（梯度共线）几何图、原问题最优值与对偶间隙几何图 | ⬜ |
| **Ch 52** | 一阶优化算法与收敛率证明 | 梯度下降（GD）在 $L$-光滑非凸（$O(1/T)$）、凸（$O(1/T)$）、$\mu$-强凸（线性收敛 $(1-1/\kappa)^T$）与 **Polyak-Łojasiewicz（PL）条件**下的完整收敛证明、条件数 $\kappa$ 的几何本质、次梯度法、**近端算子与近端梯度法**（含 $L_1$ 软阈值闭式推导）、Polyak 动量谱分析、**Nesterov 加速梯度（NAG，$O(1/T^2)$）**、**镜像下降（Mirror Descent）**与 Frank-Wolfe | GD / Heavy-Ball / NAG 在病态椭圆峡谷中的轨迹与对数误差收敛率曲线对比图 | ⬜ |
| **Ch 53** | 二阶优化、拟牛顿与共轭梯度法 | **牛顿法**（仿射不变性与局部二次收敛完整证明）、阻尼牛顿与信赖域方法、非线性最小二乘与 Gauss-Newton / Levenberg-Marquardt、**共轭梯度法（CG）**与 Krylov 子空间有限步收敛定理、**拟牛顿法（BFGS 与 L-BFGS）** 割线方程与秩-2 正定更新推导 | GD vs Newton vs BFGS vs CG 在 Rosenbrock 谷与高条件数二次型上的收敛对比图 | ⬜ |
| **Ch 54** | 随机优化理论与预处理数学 | 随机梯度预言机假设（无偏性与有界方差）、**Robbins-Monro 步长条件**、随机梯度下降（SGD）在强凸/凸/非凸情形的收敛率与方差下界分析、方差缩减（控制变量视角）、对角与矩阵**预处理（Preconditioning）**如何改善有效条件数、指数滑动平均（EMA）偏差修正推导 | 固定步长（噪声球震荡）vs 衰减步长 SGD 轨迹与方差收敛曲线对比图 | ⬜ |

---

### 第 13 卷：图论、微分几何、李群与数值计算数学（3 章）
*补齐前沿论文最后三块“高阶拦路虎”：图谱、流形与底层浮点稳定数值理论。*

| 章节 | 标题 | 核心数学知识点 | Python 可视化 / 数值实验 | 状态 |
| :---: | :--- | :--- | :--- | :---: |
| **Ch 55** | 图论与谱图理论 | 无向/有向/加权图、路径/连通性/树与**有向无环图（DAG）**拓扑序、邻接矩阵 $\mathbf{A}$ 与度矩阵 $\mathbf{D}$、**图拉普拉斯矩阵 $\mathbf{L}=\mathbf{D}-\mathbf{A}$** 与归一化拉普拉斯、半正定性（$\mathbf{x}^\top\mathbf{L}\mathbf{x}=\sum w_{ij}(x_i-x_j)^2$）、零特征值重数等于连通分量数、Fiedler 特征值与 Cheeger 不等式直觉、图上的随机游走 | 双团图（Two-Cluster Graph）的 Fiedler 特征向量着色与图拉普拉斯谱分布图 | ⬜ |
| **Ch 56** | 微分几何、黎曼流形与矩阵李群入门 | 空间曲线与曲率、光滑曲面第一基本形式、**光滑流形 $\mathcal{M}$**（坐标卡与图册）、**切空间 $T_p\mathcal{M}$**、**黎曼度量张量 $g_p$**、测地线与测地距离、指数映射 $\exp_p$ 与对数映射 $\log_p$、**黎曼梯度 $\mathbf{G}^{-1}\nabla f$** 与统计流形上的 Fisher-Rao 度量、**矩阵李群（$GL(n), O(n), SO(n)$）与李代数（反对称矩阵 $\mathfrak{so}(n)$）**及矩阵指数映射 | 球面 $S^2$ 上的切平面、大圆测地线与 $\exp_p$ 映射 3D 可视化图 | ⬜ |
| **Ch 57** | 数值分析与科学计算数学 | **IEEE-754 浮点数表示**（符号/指数/尾数、机器精度 $\epsilon_{\text{mach}}$、规格化与次正规数、上溢/下溢）、舍入误差与**灾难性抵消**、数值稳定等价重构（**Log-Sum-Exp 技巧**、**Welford 在线均值方差递推**、**在线分块归一化递推**）、问题条件数 vs 算法前/后向稳定性、数值求根（二分/牛顿/割线）与数值积分（梯形/Simpson/高斯求积）、数值线代迭代（幂法、Lanczos、**随机化 SVD**） | 不同浮点精度表示间距对数图、朴素公式 vs Log-Sum-Exp / Welford 误差崩溃对比图 | ⬜ |

---

## 三、附录工具箱（随全书推进持续沉淀）

- **附录 A**：`NOTATION.md` — 全书统一数学符号速查表（已建立）
- **附录 B**：`chapters/appendix_b_identities.md` — 经典微积分、矩阵微分、分布与不等式一页速查手册（完成卷 4、卷 8、卷 12 时分阶段扩充）
- **附录 C**：`chapters/appendix_c_paper_symbols.md` — 科研论文高频陌生数学记号“字典式反查表”（看到 $\sup, \succeq, \perp, \ll, \partial f, \otimes, \mathrm{vec}, \mathbb{S}_+^n, \tilde{O}$ 一秒定位到对应章节）
