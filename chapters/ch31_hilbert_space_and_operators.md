# 第 31 章：希尔伯特空间与线性算子初探

---

## 1. 章节导读与知识坐标

- **前置依赖**：
  - [第 11 章：线性映射、矩阵表示、基变换与对偶空间](./ch11_linear_maps_matrices_dual.md)（线性泛函、对偶空间 $V^*$ 与转置对偶映射 $T^*$）
  - [第 14 章：内积空间、正交投影与 QR 分解](./ch14_inner_product_orthogonality_qr.md)（实/复内积公理、Cauchy-Schwarz 不等式、平行四边形法则、极化恒等式与有限维正交投影）
  - [第 16 章：谱定理、二次型、正定矩阵与变分刻画](./ch16_spectral_theorem_psd_variational.md)（有限维实对称/Hermitian 谱定理与 Rayleigh 商）
  - [第 17 章：奇异值分解（SVD）、极分解、伪逆与矩阵范数](./ch17_svd_pseudoinverse_matrix_norms.md)（诱导算子范数）
  - [第 27 章：傅里叶级数与连续傅里叶变换](./ch27_fourier_series_and_transform.md) 与 [第 28 章：卷积定理、Parseval 恒等式与 FFT](./ch28_convolution_parseval_fft.md)（三角正交系、Bessel 不等式与 Parseval 能量守恒）
  - [第 30 章：度量空间、巴拿赫空间与压缩映射定理](./ch30_metric_banach_fixed_point.md)（完备性、Banach 空间、$\ell^2$ 与 $L^2$ 空间、以及无穷维闭单位球非紧的震撼反例）
- **本章核心问题**：
  1. 在 Ch 30 里我们刚刚亲眼目睹：无穷维闭单位球不再紧致，有限维那一套“靠紧集拿极值”或“有限步 Gram-Schmidt 找基”全部失灵！那么在无穷维内积空间（**希尔伯特空间**）里，为什么依然能对任意**闭凸集**（尤其是任意闭子空间）严格保证**存在且唯一最近点（正交投影）**？如果子空间不是闭集，投影会如何惨烈消失？
  2. 在无穷维空间里，线性映射不再自动连续（比如微分算子 $d/dx$ 竟然处处不连续！），甚至连最普通的“在 $x=0$ 处取函数值 $f(0)$”在 $L^2[0,1]$ 上都是无界爆破的！什么样的线性算子才良态？为什么每个连续线性泛函都等价于与唯一向量的内积（**Riesz 表示定理**），并由此将 Ch 16 的矩阵对称谱定理成功移植到无穷维——**紧自伴算子谱定理（Hilbert-Schmidt 定理）**？
- **本章知识清单**：
  - **希尔伯特空间（Hilbert Space）**：完备内积空间定义、经典正反模型对比（$\mathbb{C}^n, \ell^2, L^2(\Omega)$ vs 非完备 $(C[0,1],\|\cdot\|_2)$ 与非内积 Banach 空间 $\ell^1, C[0,1]$）、内积联合连续性；
  - **闭凸集最近点定理与闭子空间正交投影定理**：不靠紧性，**纯靠平行四边形法则 + 完备性**零跳步严证唯一最近点；导出正交分解 $\mathcal{H} = M \oplus M^\perp$、正交投影算子四性质、**$(M^\perp)^\perp = \overline{M}$**，以及非闭子空间 $c_{00} \subset \ell^2$ 的投影失效反例；
  - **有界线性算子与算子范数**：零跳步严证**线性算子连续 $\iff$ 原点连续 $\iff$ 有界**；算子范数 $\|T\|_{\mathrm{op}}$、次乘性与算子 Banach 空间 $\mathcal{B}(X, Y)$；无穷维无界算子两大经典反例（微分算子 $d/dx$ 与 $L^2[0,1]$ 点求值泛函 $\delta_0$）；
  - **Riesz 表示定理（Riesz Representation Theorem）**：拓扑对偶空间 $\mathcal{H}^*$、利用闭核与一维正交补零跳步严证 $\varphi(x) = \langle y_\varphi, x\rangle$ 与等距 $\|\varphi\|_{\mathcal{H}^*}=\|y_\varphi\|_{\mathcal{H}}$（清晰对照复空间共轭线性槽约定！）；
  - **无穷维标准正交基与 Parseval 定理**：Bessel 不等式、无穷正交级数收敛充要条件（$\sum c_n e_n$ 收敛 $\iff (c_n)\in\ell^2$）、**完全标准正交系（Hilbert 基）五大等价刻画定理**、可分 Hilbert 空间全与 $\ell^2$ 等距同构，以及 $L^2[-1, 1]$ 上的 **Legendre 正交多项式基**实战；
  - **伴随算子 $T^*$、自伴算子与紧自伴算子谱定理**：由 Riesz 构造唯一伴随 $T^*$、严证 $\|T^*\|=\|T\|$ 与 **$C^*$-恒等式 $\|T^*T\|=\|T\|^2$**、无穷维四大子空间关系 $\ker(T^*)=(\mathrm{im}\,T)^\perp$；剖析非紧自伴乘法算子 $(Mf)(x)=xf(x)$ **毫无特征值**的震撼反例；引入**紧算子（Compact Operator）**与 Hilbert-Schmidt 积分算子，零跳步严证**紧自伴算子谱定理（最大特征值变分存在性 $\to$ 逐层正交剥离 $\to$ 特征值归零 $\lambda_n\to 0$ 与无穷秩-1 谱展开）**——直接架桥 Ch 32 Mercer 定理与 RKHS！

---

## 2. 从已知出发（平滑过渡）

在上一章（Ch 30），我们刚刚把有限维欧氏空间 $\mathbb{R}^n$ 解放到了任意完备赋范空间——**巴拿赫空间（Banach Space）**。但你有没有发现，一般的巴拿赫空间（比如 $\ell^1$、$L^1$、$(C[0,1], \|\cdot\|_\infty)$）虽然有“长度”和“完备性”，却丢失了欧氏几何最珍贵的灵魂——**夹角与垂直**！

没有了垂直，就会立刻遇到两个令人抓狂的困境：
1. **最佳逼近可能不唯一！** 在平面 $(\mathbb{R}^2, \|\cdot\|_\infty)$（一个货真价实的 Banach 空间！）中，点 $(0, 1)$ 到水平轴 $M = \{(t, 0) : t\in\mathbb{R}\}$ 的距离是 $1$，但整条线段 $[-1, 1]\times\{0\}$ 上的**无穷多个点**到 $(0, 1)$ 的 $L_\infty$ 距离全都等于 $1$——根本没有唯一的“垂足”！
2. **无法做正交分解与谱分解！** 没有内积，就没有 $\mathbf{v} = \sum c_k \mathbf{e}_k$ 的免解方程坐标公式，也没有对称矩阵正交对角化 $\mathbf{A} = \mathbf{Q}\boldsymbol{\Lambda}\mathbf{Q}^\top$ 的无穷维继任者！

怎么把欧氏空间里最完美的“垂足唯一”“勾股定理”“正交基展开”“对偶自同构”“对称谱分解”全部无损复活到无穷维世界？
答案只有一个：**给完备性装上内积！** 这就是泛函分析皇冠上最璀璨的宝石——**希尔伯特空间（Hilbert Space）**！

---

## 3. 核心直觉与几何图像（Intuition First）

先把四幅极具穿透力的几何直觉锚定在脑海里：

1. **为什么希尔伯特空间“没有紧性，却照样有唯一垂足”？——平行四边形的“严格圆润挤压”！**
   - 试想在圆润的欧氏平面里，点 $x$ 到一个闭凸集 $K$ 的最短距离是 $d$。如果存在一列候选点 $y_n \in K$ 越来越逼近这个最短距离（$\|x - y_n\| \to d$），它们会不会在半径为 $d$ 的圆弧上到处乱晃、互相离得很远？
   - **绝不可能！** 任取两个贴近底线的点 $y_n, y_m \in K$，因为 $K$ 是凸集，它们的中点 $\frac{y_n + y_m}{2}$ 也必须留在 $K$ 内，从而离 $x$ 至少远 $d$！把平行四边形法则写出来，两条边都挤向 $d$、中线又被 $K$ 死死顶在 $\ge d$，**留给另一条对角线 $\|y_n - y_m\|$ 的余量瞬间被挤成 $0$！**
   - 也就是说，**平行四边形法则强行把极小化序列压成了柯西列**，再靠希尔伯特空间的**完备性**一举托住极限——完美绕开了“无穷维闭球不紧”的死结！

2. **Riesz 表示定理 = “无穷维里，每个连续线性测量仪本质上都是一把内积投影尺”**：
   - 在 Ch 11 中我们见过：有限维空间 $V$ 的对偶空间 $V^*$ 里的线性泛函 $\varphi$ 是一组等高线标尺；有了内积后，每个标尺不过是“先往某根固定方向向量 $\mathbf{y}$ 上作内积 $\mathbf{y}^*\mathbf{x}$”。
   - **Riesz 表示定理**宣称：哪怕在无穷维希尔伯特空间里，只要线性测量仪 $\varphi$ 是**连续（有界）的**，就一定在空间内部藏着一根**唯一且等长**的向量 $y_\varphi \in \mathcal{H}$，使得 $\varphi(x) = \langle y_\varphi, x\rangle$！
   - 反过来，如果一个测量仪不是连续的——比如在 $L^2[0,1]$ 里直接读函数在 $x=0$ 的单点高度 $\delta_0(f) = f(0)$——你可以把 $L^2$ 能量恒为 $1$ 的函数捏成一根底宽 $1/n$、高 $\sqrt{3n}$ 的极细针刺，把读数炸到无穷大！**所以 $L^2[0,1]$ 里根本不存在代表 $\delta_0$ 的函数**（直到 Ch 32 我们缩小空间，构造出连点求值都连续的**再生核希尔伯特空间 RKHS**！）。

3. **紧自伴算子 = “无限维空间里的降噪压缩器”**：
   - 为什么 Ch 16 的对称矩阵一定有特征值和正交特征基，可无穷维自伴算子 $(Mf)(x) = x f(x)$ 却连一个特征值都没有？
   - 因为乘法算子 $M$ 把 $x \in [0, 1]$ 每个频率分量按 $x$ 倍原样放过，**没有把高维无限自由度“压扁”**！
   - 而**紧算子（Compact Operator）**——最典型的就是积分平滑算子 $(Tf)(x) = \int_0^1 K(x,y)f(y)\,dy$——天生是个**强力平滑压缩器**：它把单位球里乱抖的高频振荡全部积光滑、按 $1/n^2$ 疯狂衰减，把无穷维闭单位球“压瘪”成一个近乎有限维的紧椭球（半轴长度 $\lambda_1 \ge \lambda_2 \ge \cdots \to 0$）！只要把无穷多个轴的长度压到趋于 $0$，最大的那根主轴必然露头被抓到，于是 Ch 16 的谱分解便原汁原味地复活了！

4. **Hilbert 基与 $\ell^2$ 同构 = “无穷维里，所有可分希尔伯特空间其实长着同一张脸”**：
   - 一旦在 $L^2[-1,1]$ 上装上 Legendre 标准正交多项式 $\{e_n\}$（或在 $L^2[-\pi,\pi]$ 装上傅里叶复指数 $\{e^{int}/\sqrt{2\pi}\}$），每个连续甚至带断崖的函数 $f$ 都被无损翻译成了一列平方可和的坐标 $(c_0, c_1, c_2, \dots) \in \ell^2$，而且能量严格守恒 $\|f\|_{L^2}^2 = \sum |c_n|^2$（Parseval 恒等式）——函数空间与序列空间 $\ell^2$ 在几何上彻底合二为一！

---

## 4. 严谨定义、核心定理与无跳步推导（Rigorous Core）

> 💡 **复内积槽位统一声明（与 Ch 14、`NOTATION.md` 100% 保持一致！）**：
> 全书统一采用物理与矩阵论标准约定：**内积 $\langle u, v\rangle$ 对第二变量线性、对第一变量共轭线性**，即：
> $$\langle u, \alpha v + \beta w\rangle = \alpha\langle u, v\rangle + \beta\langle u, w\rangle, \qquad \langle \alpha u + \beta v, w\rangle = \overline{\alpha}\langle u, w\rangle + \overline{\beta}\langle v, w\rangle$$
> 从而 $\mathbb{C}^n$ 内积为 $\mathbf{u}^*\mathbf{v}$，$\ell^2$ 内积为 $\sum_{k=1}^\infty \overline{u_k} v_k$，$L^2(\Omega)$ 内积为 $\int_\Omega \overline{f(x)} g(x)\,dx$。在实数域 $\mathbb{R}$ 上，左右两槽完全对称，所有共轭符号自动消失！

### 4.1 希尔伯特空间的定义、核心模型与内积连续性

#### 定义 31.1（希尔伯特空间，Hilbert Space）
设 $(\mathcal{H}, \langle\cdot,\cdot\rangle)$ 是数域 $\mathbb{F}$（$\mathbb{R}$ 或 $\mathbb{C}$）上的内积空间，赋予其由内积诱导的范数 $\|x\| := \sqrt{\langle x, x\rangle}$ 与度量 $d(x, y) := \|x - y\|$。如果 $(\mathcal{H}, \|\cdot\|)$ 是**完备的**（即同时是 Banach 空间），则称 $\mathcal{H}$ 为一个**希尔伯特空间（Hilbert Space）**——一句话本质：**完备的内积空间**！

#### 核心空间谱系全景对照（切勿张冠李戴！）

| 空间 | 是内积空间？ | 是完备（Banach）空间？ | 是 Hilbert 空间？ | 关键说明 |
| :--- | :---: | :---: | :---: | :--- |
| $(\mathbb{R}^n, \langle\cdot,\cdot\rangle_2)$ / $(\mathbb{C}^n, \mathbf{u}^*\mathbf{v})$ | ✅ | ✅ | ✅ | 有限维欧氏/酉空间，最基础的 Hilbert 空间 |
| $(\ell^2, \sum_{k=1}^\infty \overline{x_k}y_k)$ | ✅ | ✅（Ch 30 定理 30.2） | ✅ | 无穷维可分 Hilbert 空间的“标准原型” |
| $(L^2(\Omega), \int_\Omega \overline{f}g\,d\mathbf{x})$ | ✅ | ✅（Riesz-Fischer，Ch 33） | ✅ | 傅里叶分析、PDE 与量子力学的主战场 |
| $(C[0, 1], \int_0^1 \overline{f}g\,dx)$ | ✅ | ❌（Ch 30 斜坡列反例！） | ❌ | 仅为**准希尔伯特空间（Pre-Hilbert）**，缺完备性 |
| $(\ell^p, \|\cdot\|_p)$ / $(L^p, \|\cdot\|_p)$（$p\neq 2$） | ❌（违背平行四边形法则） | ✅ | ❌ | 是 Banach 空间，但绝非 Hilbert 空间 |
| $(C[0, 1], \|\cdot\|_\infty)$ | ❌（违背平行四边形法则） | ✅ | ❌ | 是 Banach 空间，但无内积结构 |

#### 引理 31.1（内积的联合连续性）
在任意内积空间中，若 $x_n \to x$ 且 $y_n \to y$（按诱导范数收敛），则内积数列必收敛于 $\langle x, y\rangle$：
$$\lim_{n\to\infty} \langle x_n, y_n\rangle \;=\; \langle x, y\rangle \tag{31.1}$$
**【零跳步证明】**
插项拆桥并套用三角不等式与 Ch 14 Cauchy-Schwarz 不等式：
$$\begin{aligned}
\big|\langle x_n, y_n\rangle - \langle x, y\rangle\big| &\;=\; \big|\langle x_n - x, y_n\rangle + \langle x, y_n - y\rangle\big| \\
&\;\le\; \big|\langle x_n - x, y_n\rangle\big| + \big|\langle x, y_n - y\rangle\big| \\
&\;\le\; \|x_n - x\|\,\|y_n\| + \|x\|\,\|y_n - y\|
\end{aligned}$$
因收敛列 $\{y_n\}$ 必有界（存在 $M > 0$ 使 $\|y_n\| \le M$），而 $\|x_n - x\|\to 0$ 且 $\|y_n - y\|\to 0$，故右端趋于 $0$！$\blacksquare$

---

### 4.2 闭凸集最近点定理与闭子空间正交投影定理

这是希尔伯特空间几何威力的第一次大爆发：**无需任何紧性假设，仅凭平行四边形法则 + 完备性，直接征服无穷维最佳逼近问题！**

#### 定理 31.1（希尔伯特空间闭凸集最近点定理）
设 $\mathcal{H}$ 是希尔伯特空间，$K \subseteq \mathcal{H}$ 是**非空、闭、凸**子集（凸性指：$\forall y, z \in K,\; \forall t \in [0, 1],\; (1-t)y + tz \in K$）。则对任意 $x \in \mathcal{H}$，在 $K$ 中存在**唯一**一点 $y^* \in K$ 离 $x$ 最近：
$$\|x - y^*\| \;=\; d(x, K) \;:=\; \inf_{y \in K} \|x - y\| \tag{31.2}$$
且在实希尔伯特空间中（复空间取 $\mathrm{Re}$），$y^* \in K$ 为最近点**当且仅当**满足**变分不等式（钝角条件）**：
$$\forall y \in K, \qquad \mathrm{Re}\langle x - y^*,\; y - y^*\rangle \;\le\; 0 \tag{31.3}$$

**【零跳步完整证明】**
记 $d := \inf_{y\in K} \|x - y\| \ge 0$。
1. **存在性（平行四边形法则把极小化列压成柯西列！）**：
   由下确界定义（Ch 02），存在极小化序列 $\{y_n\}_{n=1}^\infty \subseteq K$ 使 $\lim_{n\to\infty}\|x - y_n\| = d$。
   对任意 $m, n \ge 1$，令 $u := x - y_n,\; v := x - y_m$，则：
   $$u - v = y_m - y_n, \qquad u + v = 2\left(x - \frac{y_n + y_m}{2}\right)$$
   套用 **Ch 14 平行四边形法则** $\|u - v\|^2 + \|u + v\|^2 = 2\|u\|^2 + 2\|v\|^2$：
   $$\|y_m - y_n\|^2 + 4\left\|x - \frac{y_n + y_m}{2}\right\|^2 \;=\; 2\|x - y_n\|^2 + 2\|x - y_m\|^2 \tag{31.4}$$
   **关键一击（动用凸性！）**：因为 $K$ 是凸集且 $y_n, y_m \in K$，中点 $\frac{y_n + y_m}{2} \in K$！由 $d$ 是下确界，必有 $\left\|x - \frac{y_n + y_m}{2}\right\| \ge d$。代入（31.4）移项放缩：
   $$0 \;\le\; \|y_m - y_n\|^2 \;=\; 2\|x - y_n\|^2 + 2\|x - y_m\|^2 - 4\left\|x - \frac{y_n + y_m}{2}\right\|^2 \;\le\; 2\|x - y_n\|^2 + 2\|x - y_m\|^2 - 4d^2$$
   当 $m, n \to \infty$ 时，右端趋于 $2d^2 + 2d^2 - 4d^2 = 0$！因此 $\{y_n\}$ 是 $\mathcal{H}$ 中的**柯西列**！
   **关键二击（动用完备性与闭性！）**：由 $\mathcal{H}$ 完备，存在极限 $y^* \in \mathcal{H}$ 使 $y_n \to y^*$；由 $K$ 是**闭集**，必有 $y^* \in K$！由范数连续性立得 $\|x - y^*\| = \lim_{n\to\infty}\|x - y_n\| = d$！
2. **唯一性**：若 $y^*, z^* \in K$ 均满足 $\|x - y^*\| = \|x - z^*\| = d$，直接把 $y_n = y^*,\; y_m = z^*$ 代入上述不等式：
   $$0 \;\le\; \|z^* - y^*\|^2 \;\le\; 2d^2 + 2d^2 - 4d^2 \;=\; 0 \;\implies\; z^* = y^*$$
3. **变分不等式（31.3）充要证明**：
   - $(\Rightarrow)$ 设 $y^*$ 为最近点，任取 $y \in K$ 及 $t \in (0, 1]$。由凸性，$y_t := (1 - t)y^* + ty = y^* + t(y - y^*) \in K$，故 $\|x - y^*\|^2 \le \|x - y_t\|^2$。展开右端：
     $$\|x - y^*\|^2 \;\le\; \big\|(x - y^*) - t(y - y^*)\big\|^2 \;=\; \|x - y^*\|^2 - 2t\,\mathrm{Re}\langle x - y^*, y - y^*\rangle + t^2\|y - y^*\|^2$$
     消去 $\|x - y^*\|^2$ 并同除 $t > 0$ 得 $2\,\mathrm{Re}\langle x - y^*, y - y^*\rangle \le t\|y - y^*\|^2$。令 $t \to 0^+$ 立证 $\mathrm{Re}\langle x - y^*, y - y^*\rangle \le 0$！
   - $(\Leftarrow)$ 若（31.3）成立，则对任意 $y \in K$：
     $$\|x - y\|^2 = \|(x - y^*) - (y - y^*)\|^2 = \|x - y^*\|^2 - 2\underbrace{\mathrm{Re}\langle x - y^*, y - y^*\rangle}_{\le\, 0} + \|y - y^*\|^2 \;\ge\; \|x - y^*\|^2 \qquad \blacksquare$$

#### 定理 31.2（希尔伯特空间闭子空间正交投影定理）
设 $M \subseteq \mathcal{H}$ 是希尔伯特空间 $\mathcal{H}$ 的**闭线性子空间**，定义其**正交补（Orthogonal Complement）**为：
$$M^\perp \;:=\; \big\{z \in \mathcal{H} : \forall m \in M,\; \langle m, z\rangle = 0\big\}$$
则：
1. **$M^\perp$ 自动是闭线性子空间**（对任意子集 $S \subseteq \mathcal{H}$，$S^\perp$ 皆是闭子空间！）；
2. **正交直和分解**：每个 $x \in \mathcal{H}$ 都可以**唯一**分解为：
   $$x \;=\; P_M x + (x - P_M x), \qquad P_M x \in M,\quad x - P_M x \in M^\perp \tag{31.5}$$
   即 $\mathcal{H} = M \oplus M^\perp$，且 $P_M x$ 恰是 $M$ 中离 $x$ 唯一的最近点（垂足）；
3. **二次正交补等于闭包**：对任意线性子空间 $S \subseteq \mathcal{H}$，恒有 $(S^\perp)^\perp = \overline{S}$；特别地，当 $M$ 闭时 **$(M^\perp)^\perp = M$**！

**【零跳步证明】**
1. 设 $z_n \in S^\perp$ 且 $z_n \to z$。对任意 $s \in S$，由内积连续性（引理 31.1）得 $\langle s, z\rangle = \lim_{n\to\infty}\langle s, z_n\rangle = 0$，故 $z \in S^\perp$，即 $S^\perp$ 闭（线性性由内积第二变量线性立得）。
2. 因为 $M$ 是闭线性子空间，它自然是非空闭凸集！由定理 31.1，存在唯一最近点 $y^* := P_M x \in M$，满足对一切 $y \in M$ 有 $\mathrm{Re}\langle x - y^*, y - y^*\rangle \le 0$。
   任取 $m \in M$ 与任意非零标量 $\alpha \in \mathbb{F}$，因 $M$ 是线性子空间，令 $y := y^* + \alpha m \in M$ 代入变分不等式得 $\mathrm{Re}\big(\alpha\langle x - y^*, m\rangle\big) \le 0$！
   把 $\alpha$ 取遍 $\pm 1$（复空间再取 $\pm i$），迫使实部和虚部同时 $\le 0$ 且 $\ge 0$，立得 **$\langle x - y^*, m\rangle = 0$（$\forall m \in M$）**，即 $x - y^* \in M^\perp$！
   - **唯一性**：若 $x = m_1 + z_1 = m_2 + z_2$（$m_i\in M,\; z_i\in M^\perp$），则 $m_1 - m_2 = z_2 - z_1 \in M \cap M^\perp$。任何元素 $w \in M \cap M^\perp$ 满足 $\langle w, w\rangle = 0 \implies w = 0$，故 $m_1 = m_2,\; z_1 = z_2$！
3. 显然 $S \subseteq (S^\perp)^\perp$，又因 $(S^\perp)^\perp$ 是闭子空间，故 $\overline{S} \subseteq (S^\perp)^\perp$。反向任取 $x \in (S^\perp)^\perp$，对闭子空间 $M := \overline{S}$ 作正交分解 $x = m + z$（$m \in \overline{S},\; z \in (\overline{S})^\perp$）。易见 $(\overline{S})^\perp = S^\perp$（由内积连续性），故 $z \in S^\perp$；但 $x \in (S^\perp)^\perp$ 且 $m \in \overline{S} \subseteq (S^\perp)^\perp$，故 $z = x - m \in S^\perp \cap (S^\perp)^\perp = \{0\}$！因此 $x = m \in \overline{S}$！$\blacksquare$

> ⚠️ **必避无穷维陷阱：为什么“子空间 $M$ 必须闭”一步不能省？（经典反例 $c_{00} \subset \ell^2$！）**
> 在 Ch 14 有限维空间里，一切子空间自动闭，所以我们从未操心过“闭性”。但在无穷维 $\mathcal{H} = \ell^2$ 中，取子空间 $S = c_{00}$（仅有有限个非零项的序列）：
> - $S$ 在 $\ell^2$ 中**稠密**（$\overline{S} = \ell^2$），但 **$S$ 不闭**！
> - 因此 $S^\perp = \{0\}$，从而 $S \oplus S^\perp = c_{00} \oplus \{0\} = c_{00} \subsetneq \ell^2$！
> - 取向量 $\mathbf{x} = (1, \frac{1}{2}, \frac{1}{3}, \dots) \in \ell^2 \setminus c_{00}$：$\inf_{\mathbf{y}\in c_{00}}\|\mathbf{x} - \mathbf{y}\|_2 = 0$（截断前 $N$ 项就能任意逼近），但 $\mathbf{x} \notin c_{00}$，**$c_{00}$ 中根本不存在离 $\mathbf{x}$ 最近的点！** 并且 $(S^\perp)^\perp = \{0\}^\perp = \ell^2 \neq c_{00}$！

---

### 4.3 有界线性算子、算子范数与无界算子反例

在有限维空间 $\mathbb{R}^n \to \mathbb{R}^m$ 中，任何线性映射都可以写成矩阵乘法，天生自动连续。但踏入无穷维空间，**“线性”和“连续”彻底分道扬镳**！

#### 定义 31.2（有界线性算子与算子范数，Bounded Linear Operator & Operator Norm）
设 $(X, \|\cdot\|_X)$ 与 $(Y, \|\cdot\|_Y)$ 为数域 $\mathbb{F}$ 上的赋范线性空间，$T: X \to Y$ 为线性映射（泛函分析习惯称作**线性算子，Linear Operator**；特别当 $Y = \mathbb{F}$ 时称作**线性泛函，Linear Functional**）。
- 若存在常数 $C \ge 0$，使得对一切 $x \in X$ 恒有：
  $$\|Tx\|_Y \;\le\; C\,\|x\|_X \tag{31.6}$$
  则称 $T$ 为**有界线性算子（Bounded Linear Operator）**（注意：此处“有界”不是指像集 $T(X)$ 有界，而是指**把单位球映成有界集**！）。
- 所有从 $X$ 到 $Y$ 的有界线性算子之集记为 $\mathcal{B}(X, Y)$（简记 $\mathcal{B}(X) := \mathcal{B}(X, X)$），赋予**算子范数（Operator Norm）**：
  $$\|T\|_{\mathrm{op}} \;:=\; \sup_{\|x\|_X \le 1} \|Tx\|_Y \;=\; \sup_{\|x\|_X = 1} \|Tx\|_Y \;=\; \sup_{x \neq 0} \frac{\|Tx\|_Y}{\|x\|_X} \;=\; \inf\big\{C \ge 0 : \forall x\in X,\; \|Tx\|_Y \le C\|x\|_X\big\} \tag{31.7}$$
  *(由定义立得最常用不等式 $\|Tx\|_Y \le \|T\|_{\mathrm{op}}\|x\|_X$，以及复合**次乘性** $\|ST\|_{\mathrm{op}} \le \|S\|_{\mathrm{op}}\|T\|_{\mathrm{op}}$！)*

#### 定理 31.3（线性算子的“连续 $\iff$ 有界”等价定理与 $\mathcal{B}(X, Y)$ 完备性）
设 $T: X \to Y$ 是赋范空间之间的线性算子，则以下四条件两两等价：
1. $T$ 在 $X$ 上**一致连续**（且为 Lipschitz 连续）；
2. $T$ 在 $X$ 上**处处连续**；
3. $T$ 在**原点 $0 \in X$ 处连续**；
4. $T$ 是**有界线性算子**（$\|T\|_{\mathrm{op}} < \infty$）。

进一步，**若靶空间 $Y$ 是 Banach 空间，则 $(\mathcal{B}(X, Y), \|\cdot\|_{\mathrm{op}})$ 必是 Banach 空间**（无需 $X$ 完备！）。

**【零跳步完整证明】**
- **$(4) \implies (1)$**：若 $\|Tx\|_Y \le C\|x\|_X$，由线性性 $\|Tx_1 - Tx_2\|_Y = \|T(x_1 - x_2)\|_Y \le C\|x_1 - x_2\|_X$，即 $C$-Lipschitz，自动一致连续！
- **$(1) \implies (2) \implies (3)$**：平凡成立。
- **$(3) \implies (4)$**：设 $T$ 在 $0$ 处连续（注意 $T(0) = 0$）。对 $\varepsilon = 1$，存在 $\delta > 0$ 使 $\|u\|_X \le \delta \implies \|Tu\|_Y \le 1$。现对任意非零 $x \in X$，缩放向量 $u := \frac{\delta}{\|x\|_X}\,x$ 恰好满足 $\|u\|_X = \delta$！于是：
  $$\left\|T\!\left(\frac{\delta}{\|x\|_X}\,x\right)\right\|_Y \;\le\; 1 \;\xRightarrow{\text{线性性与绝对齐次性}}\; \frac{\delta}{\|x\|_X}\,\|Tx\|_Y \;\le\; 1 \;\implies\; \|Tx\|_Y \;\le\; \frac{1}{\delta}\,\|x\|_X$$
  取 $C = 1/\delta < \infty$，故 $T$ 有界！
- **$\mathcal{B}(X, Y)$ 完备性（经典三板斧！）**：设 $\{T_n\} \subseteq \mathcal{B}(X, Y)$ 为算子范数柯西列。对每个固定 $x \in X$，$\|T_n x - T_m x\|_Y \le \|T_n - T_m\|_{\mathrm{op}}\|x\|_X \to 0$，故 $\{T_n x\}$ 是 Banach 空间 $Y$ 的柯西列，存在极限 $Tx := \lim_{n\to\infty} T_n x$。易验 $T$ 线性。再对任意 $\varepsilon > 0$，存在 $N$ 使 $n, m \ge N \implies \|T_n - T_m\|_{\mathrm{op}} < \varepsilon$，即对一切 $\|x\|_X \le 1$ 有 $\|T_n x - T_m x\|_Y < \varepsilon$；固定 $n \ge N$ 与 $x$ 令 $m \to \infty$ 得 $\|T_n x - Tx\|_Y \le \varepsilon$，从而 $\|T_n - T\|_{\mathrm{op}} \le \varepsilon$（同时推出 $\|T\|_{\mathrm{op}} \le \|T_N\|_{\mathrm{op}} + \varepsilon < \infty$，即 $T \in \mathcal{B}(X, Y)$）！$\blacksquare$

> ⚠️ **无穷维震撼反例：为什么微分算子 $D = \frac{d}{dx}$ 处处不连续？**
> 考察赋范空间 $X = (C^1[0, 1], \|\cdot\|_\infty)$（连续可微函数配一致范数）到 $Y = (C[0, 1], \|\cdot\|_\infty)$ 的微分算子 $(Df)(x) := f'(x)$。它无疑是线性的！但测试单位球面上的幂函数 $f_n(x) = x^n$（或高频正弦波 $\sin(n\pi x)$）：
> $$\|f_n\|_\infty = 1, \qquad \|D f_n\|_\infty = \max_{x\in[0,1]} |n x^{n-1}| = n \;\xrightarrow{n\to\infty}\; +\infty$$
> 比值 $\frac{\|D f_n\|_\infty}{\|f_n\|_\infty} = n$ 无上界！由定理 31.3 立判：**微分算子是无界线性算子，在每一点都不连续**（这也从泛函根源上解释了为何数值微分对高频微小噪声极度敏感，而积分算子恰好相反——是个超级平滑的有界甚至紧算子！）。

---

### 4.4 Riesz 表示定理（拓扑对偶空间与自同构）

在 Ch 11 中我们学过代数对偶空间 $V^*$；在赋范空间中，我们只关心连续（有界）的线性泛函，定义**拓扑对偶空间（Topological Dual Space）**为 $\mathcal{H}^* := \mathcal{B}(\mathcal{H}, \mathbb{F})$（由定理 31.3，因 $\mathbb{F}$ 完备，$\mathcal{H}^*$ 自动是 Banach 空间！）。

#### 定理 31.4（Riesz 表示定理，Riesz Representation Theorem）
设 $\mathcal{H}$ 是数域 $\mathbb{F}$（$\mathbb{R}$ 或 $\mathbb{C}$）上的**希尔伯特空间**。对任意有界线性泛函 $\varphi \in \mathcal{H}^*$，存在**唯一**的向量 $y_\varphi \in \mathcal{H}$，使得：
$$\forall x \in \mathcal{H}, \qquad \varphi(x) \;=\; \langle y_\varphi,\; x\rangle \tag{31.8}$$
并且该对应严格保范（等距）：
$$\|\varphi\|_{\mathcal{H}^*} \;=\; \|y_\varphi\|_{\mathcal{H}} \tag{31.9}$$
*(注：映射 $\Phi: \mathcal{H} \to \mathcal{H}^*,\; y \mapsto \langle y, \cdot\rangle$ 在实希尔伯特空间下是**线性等距同构**；在复希尔伯特空间下因第一槽共轭线性，满足 $\Phi(\alpha y) = \overline{\alpha}\Phi(y)$，是**共轭线性等距同构**！)*

**【零跳步完整证明（利用闭核与一维正交补的传世杰作！）】**
1. **唯一性（2 行！）**：若 $y_1, y_2 \in \mathcal{H}$ 皆满足 $\forall x\in\mathcal{H},\; \langle y_1, x\rangle = \langle y_2, x\rangle$，则 $\langle y_1 - y_2, x\rangle = 0$。令 $x = y_1 - y_2$ 立得 $\|y_1 - y_2\|^2 = 0 \implies y_1 = y_2$！
2. **存在性**：
   - 若 $\varphi \equiv 0$（零泛函），直接取 $y_\varphi = 0$ 即可。
   - 设 $\varphi \not\equiv 0$。考察核子空间 $M := \ker\varphi = \varphi^{-1}(\{0\})$。因为 $\varphi$ **连续**且 $\{0\}\subseteq\mathbb{F}$ 是闭集，故 **$M = \ker\varphi$ 是 $\mathcal{H}$ 的真闭线性子空间**（$M \neq \mathcal{H}$）！
   - 由**正交投影定理（定理 31.2）**，必存在非零向量 $z_0 \in M^\perp$（因为若 $M^\perp = \{0\}$ 则 $M = (M^\perp)^\perp = \mathcal{H}$，矛盾！）。显然 $\varphi(z_0) \neq 0$（否则 $z_0 \in M \cap M^\perp = \{0\}$）。
   - **构造巧思（消掉泛函值把任意 $x$ 送进核 $M$！）**：对任意 $x \in \mathcal{H}$，构造辅助向量：
     $$u \;:=\; x - \frac{\varphi(x)}{\varphi(z_0)}\,z_0$$
     直接验证它在核里：$\varphi(u) = \varphi(x) - \frac{\varphi(x)}{\varphi(z_0)}\varphi(z_0) = 0 \implies u \in M = \ker\varphi$！
   - 因为 $z_0 \in M^\perp$ 且 $u \in M$，必有 $\langle z_0, u\rangle = 0$！利用内积第二变量线性展开：
     $$0 \;=\; \left\langle z_0,\; x - \frac{\varphi(x)}{\varphi(z_0)}\,z_0\right\rangle \;=\; \langle z_0, x\rangle - \frac{\varphi(x)}{\varphi(z_0)}\,\|z_0\|^2$$
     移项解出 $\varphi(x)$，并把标量因子拖进内积**第一变量槽（牢记要取共轭！）**：
     $$\varphi(x) \;=\; \frac{\varphi(z_0)}{\|z_0\|^2}\,\langle z_0, x\rangle \;=\; \left\langle \frac{\overline{\varphi(z_0)}}{\|z_0\|^2}\,z_0,\; x\right\rangle$$
     令 $y_\varphi := \dfrac{\overline{\varphi(z_0)}}{\|z_0\|^2}\,z_0 \in \mathcal{H}$，则对一切 $x \in \mathcal{H}$ 精准成立 $\varphi(x) = \langle y_\varphi, x\rangle$！
3. **等距保范（31.9）**：
   - 上界：对一切 $x \in \mathcal{H}$，由 Cauchy-Schwarz，$|\varphi(x)| = |\langle y_\varphi, x\rangle| \le \|y_\varphi\|\,\|x\| \implies \|\varphi\|_{\mathcal{H}^*} \le \|y_\varphi\|$；
   - 下界：若 $y_\varphi = 0$ 显然成立；若 $y_\varphi \neq 0$，代入测试单位向量 $x = y_\varphi / \|y_\varphi\|$ 得 $|\varphi(x)| = \frac{\langle y_\varphi, y_\varphi\rangle}{\|y_\varphi\|} = \|y_\varphi\| \implies \|\varphi\|_{\mathcal{H}^*} \ge \|y_\varphi\|$！
   双向夹逼立证 $\|\varphi\|_{\mathcal{H}^*} = \|y_\varphi\|$！$\blacksquare$

*(⚠️ 关键反思：证明中哪一步用到了“$\mathcal{H}$ 完备”和“$\varphi$ 连续”？**缺一不可！** 只有 $\varphi$ 连续才能保证 $\ker\varphi$ 是**闭**子空间；只有 $\mathcal{H}$ 完备才能调用定理 31.2 保证真闭子空间 $M$ 的正交补 $M^\perp$ 非零！如果 $\varphi$ 无界——例如 $L^2[0,1]$ 上的点求值 $\delta_0$——它的核在 $L^2$ 中稠密导致 $M^\perp=\{0\}$，定理当场失效！)*

---

### 4.5 无穷维标准正交基、Bessel 不等式与 Parseval 恒等式

在 Ch 27–28 的傅里叶级数里，我们在特定空间 $L^2[-\pi, \pi]$ 见过 Bessel 不等式与 Parseval 恒等式。现在我们在**任意希尔伯特空间**里一口气给出其最普适、最纯粹的证明！

#### 定理 31.5（无穷维 Bessel 不等式与正交级数收敛定理）
设 $\{e_n\}_{n=1}^\infty$ 是希尔伯特空间 $\mathcal{H}$ 中的任意可数标准正交系（$\langle e_j, e_k\rangle = \delta_{jk}$）。则：
1. **Bessel 不等式**：对任意 $x \in \mathcal{H}$，傅里叶系数列 $(\langle e_n, x\rangle)_{n=1}^\infty$ 必属于 $\ell^2$，且：
   $$\sum_{n=1}^\infty \big|\langle e_n, x\rangle\big|^2 \;\le\; \|x\|^2 \tag{31.10}$$
2. **正交级数收敛充要定理（完备性的直接赠礼！）**：对任意标量数列 $(c_n)_{n=1}^\infty \subseteq \mathbb{F}$：
   $$\text{无穷级数 } \sum_{n=1}^\infty c_n e_n \text{ 在 } \mathcal{H} \text{ 中收敛} \;\iff\; \sum_{n=1}^\infty |c_n|^2 < \infty \quad (\text{即 } (c_n) \in \ell^2)$$
   且收敛时极限 $y = \sum_{n=1}^\infty c_n e_n$ 满足 $c_k = \langle e_k, y\rangle$ 与 $\|y\|^2 = \sum_{n=1}^\infty |c_n|^2$！

**【零跳步证明】**
1. 对任意有限项 $N \ge 1$，令 $P_N x := \sum_{n=1}^N \langle e_n, x\rangle e_n$。易验残差 $x - P_N x$ 与每个 $e_k$（$1\le k\le N$）正交，故 $(x - P_N x) \perp P_N x$。由勾股定理：
   $$\|x\|^2 \;=\; \|P_N x\|^2 + \|x - P_N x\|^2 \;=\; \sum_{n=1}^N |\langle e_n, x\rangle|^2 + \|x - P_N x\|^2 \;\ge\; \sum_{n=1}^N |\langle e_n, x\rangle|^2 \tag{31.11}$$
   右端部分和单调递增且受 $\|x\|^2$ 一致有界，令 $N \to \infty$ 即证（31.10）！
2. 记部分和 $S_N := \sum_{n=1}^N c_n e_n$。对任意 $M > N$，由正交系勾股定理精确保等：
   $$\|S_M - S_N\|^2 \;=\; \left\|\sum_{n=N+1}^M c_n e_n\right\|^2 \;=\; \sum_{n=N+1}^M |c_n|^2$$
   因此 $\{S_N\}$ 是 $\mathcal{H}$ 中的柯西列 $\iff$ 实数部分和 $\{\sum_{n=1}^N |c_n|^2\}$ 是 $\mathbb{R}$ 中的柯西列 $\iff \sum_{n=1}^\infty |c_n|^2 < \infty$！由于 **$\mathcal{H}$ 完备**，$\{S_N\}$ 收敛 $\iff \{S_N\}$ 柯西，充要性一击即破！最后由内积连续性（引理 31.1）对 $S_N \to y$ 取 $\langle e_k, S_N\rangle \to \langle e_k, y\rangle$ 与 $\|S_N\|^2 \to \|y\|^2$ 立得系数与能量公式！$\blacksquare$

#### 定理 31.6（完全标准正交系 / Hilbert 基的五大等价刻画）
设 $\{e_n\}_{n=1}^\infty$ 是希尔伯特空间 $\mathcal{H}$ 中的标准正交系。则以下五条两两等价（满足时称 $\{e_n\}$ 为 $\mathcal{H}$ 的**标准正交基 / Hilbert 基**）：
1. **（极大性 / 正交补为零）** $\{e_n\}_{n=1}^\infty{}^\perp = \{0\}$（即若 $\forall n,\; \langle e_n, x\rangle = 0$，必有 $x = 0$）；
2. **（线性张成稠密）** $\overline{\mathrm{span}\{e_n : n\ge 1\}} = \mathcal{H}$；
3. **（广义傅里叶展开）** 对每个 $x \in \mathcal{H}$，恒有范数收敛展开 $x = \sum_{n=1}^\infty \langle e_n, x\rangle e_n$；
4. **（Parseval 能量恒等式）** 对每个 $x \in \mathcal{H}$，恒有 $\|x\|^2 = \sum_{n=1}^\infty |\langle e_n, x\rangle|^2$；
5. **（广义 Parseval 内积恒等式）** 对任意 $x, y \in \mathcal{H}$，恒有 $\langle x, y\rangle = \sum_{n=1}^\infty \overline{\langle e_n, x\rangle}\,\langle e_n, y\rangle$。

**【零跳步闭环证明：$(1)\iff(2)\implies(3)\implies(4)\implies(5)\implies(1)$】**
- **$(1) \iff (2)$**：令 $S := \mathrm{span}\{e_n\}$。显然 $S^\perp = \{e_n\}^\perp$。由定理 31.2（3），$\overline{S} = (S^\perp)^\perp$，故 $\overline{S} = \mathcal{H} \iff S^\perp = \{0\}$！
- **$(1) \implies (3)$**：对任意 $x \in \mathcal{H}$，由 Bessel 不等式 $(\langle e_n, x\rangle) \in \ell^2$，再由定理 31.5（2），级数 $y := \sum_{n=1}^\infty \langle e_n, x\rangle e_n$ 在 $\mathcal{H}$ 中必收敛，且满足 $\langle e_k, y\rangle = \langle e_k, x\rangle$（$\forall k$）。于是 $\langle e_k, x - y\rangle = 0$（$\forall k$），即 $x - y \in \{e_n\}^\perp \stackrel{(1)}{=} \{0\} \implies x = y$！
- **$(3) \implies (4)$**：直接由式（31.11）$\|x - P_N x\|^2 = \|x\|^2 - \sum_{n=1}^N |\langle e_n, x\rangle|^2 \to 0$ 立得！
- **$(4) \implies (5)$**：把 Ch 14 的**实/复极化恒等式**同时作用在左端 $\langle x, y\rangle$ 与右端 $\ell^2$ 内积上，每项平方范数均由（4）精确相等，直接立证（5）！
- **$(5) \implies (1)$**：若 $\forall n,\; \langle e_n, x\rangle = 0$，在（5）中令 $y = x$ 立得 $\|x\|^2 = 0 \implies x = 0$！$\blacksquare$

> 💡 **可分希尔伯特空间同构分类定理（震撼美学结论！）**：
> 如果一个无穷维希尔伯特空间拥有可数稠密子集（称作**可分，Separable**——绝大多数论文空间如 $\ell^2, L^2[a,b], L^2(\mathbb{R})$ 都是可分的！），通过可数版 Gram-Schmidt 必存在可数 Hilbert 基 $\{e_n\}_{n=1}^\infty$。于是映射 $U: \mathcal{H} \to \ell^2,\; x \mapsto (\langle e_n, x\rangle)_{n=1}^\infty$ 是**保内积、保范数的双射（酉同构）**！换句话说：**在同构意义下，宇宙中所有无穷维可分希尔伯特空间其实只有一个，就是 $\ell^2$！**
> - **$L^2[-1, 1]$ 的经典 Hilbert 基——Legendre 正交多项式**：
>   由 Weierstrass 多项式逼近定理（多项式在 $C[-1,1]$ 进而 $L^2[-1,1]$ 中稠密），对单项式 $\{1, x, x^2, \dots\}$ 在 $L^2[-1,1]$ 中做 Gram-Schmidt 正交化即得 **Legendre 多项式**（Rodrigues 闭式）：
>   $$P_n(x) \;=\; \frac{1}{2^n n!}\frac{d^n}{dx^n}\big[(x^2 - 1)^n\big], \qquad \|P_n\|_{L^2[-1,1]}^2 \;=\; \frac{2}{2n + 1}$$
>   因此归一化族 **$e_n(x) := \sqrt{\frac{2n + 1}{2}}\,P_n(x)$（$n = 0, 1, 2, \dots$）** 构成 $L^2[-1, 1]$ 的完全标准正交基！

---

### 4.6 伴随算子 $T^*$、自伴算子与紧自伴算子谱定理（Hilbert-Schmidt 定理）

在有限维矩阵世界（Ch 14–16），任何矩阵 $\mathbf{A}$ 都有共轭转置 $\mathbf{A}^*$，满足 $\langle \mathbf{A}^*\mathbf{y}, \mathbf{x}\rangle = \langle \mathbf{y}, \mathbf{A}\mathbf{x}\rangle$。在无穷维希尔伯特空间里，怎么复活它？——**直接请出 Riesz 表示定理！**

#### 定理 31.7（伴随算子 $T^*$ 的存在唯一性与核心代数性质）
设 $T \in \mathcal{B}(\mathcal{H}_1, \mathcal{H}_2)$ 是两希尔伯特空间之间的有界线性算子。则存在**唯一**的有界线性算子 $T^* \in \mathcal{B}(\mathcal{H}_2, \mathcal{H}_1)$——称为 $T$ 的**伴随算子（Adjoint Operator）**——满足：
$$\forall x \in \mathcal{H}_1,\;\forall y \in \mathcal{H}_2, \qquad \langle T^* y,\; x\rangle_{\mathcal{H}_1} \;=\; \langle y,\; Tx\rangle_{\mathcal{H}_2} \tag{31.12}$$
并且伴随算子满足六大黄金性质（$S, T \in \mathcal{B}(\mathcal{H})$）：
1. $(S + T)^* = S^* + T^*$，$(\alpha T)^* = \overline{\alpha}\,T^*$，$(ST)^* = T^* S^*$，$(T^*)^* = T$；
2. **保算子范数**：$\|T^*\|_{\mathrm{op}} = \|T\|_{\mathrm{op}}$；
3. **$C^*$-恒等式（极其神圣！）**：$\|T^* T\|_{\mathrm{op}} = \|T\|_{\mathrm{op}}^2$；
4. **无穷维四大基本子空间关系（Ch 12 的无穷维升级版！）**：
   $$\ker(T^*) \;=\; (\mathrm{im}\,T)^\perp, \qquad \overline{\mathrm{im}\,T} \;=\; (\ker T^*)^\perp \tag{31.13}$$

**【零跳步证明（构造 + 范数 + $C^*$-恒等式 + 子空间）】**
- **构造与唯一性**：固定 $y \in \mathcal{H}_2$，定义线性泛函 $\varphi_y(x) := \langle y, Tx\rangle_{\mathcal{H}_2}$。因 $|\varphi_y(x)| \le \|y\|\|Tx\| \le (\|y\|\|T\|_{\mathrm{op}})\|x\|$，故 $\varphi_y \in \mathcal{H}_1^*$ 且 $\|\varphi_y\| \le \|T\|_{\mathrm{op}}\|y\|$。由 **Riesz 表示定理（定理 31.4）**，存在唯一向量记为 $T^* y \in \mathcal{H}_1$ 使 $\langle T^* y, x\rangle = \langle y, Tx\rangle$ 且 $\|T^* y\| = \|\varphi_y\| \le \|T\|_{\mathrm{op}}\|y\|$！
  易由唯一性验得 $T^*$ 线性（$\langle T^*(\alpha y_1 + \beta y_2), x\rangle = \langle \alpha y_1 + \beta y_2, Tx\rangle = \overline{\alpha}\langle y_1, Tx\rangle + \overline{\beta}\langle y_2, Tx\rangle = \overline{\alpha}\langle T^*y_1, x\rangle + \overline{\beta}\langle T^*y_2, x\rangle = \langle \alpha T^*y_1 + \beta T^*y_2, x\rangle$！），且刚刚已顺手证出 **$\|T^*\|_{\mathrm{op}} \le \|T\|_{\mathrm{op}}$**！
- **保范数（2）**：由 $(T^*)^* = T$ 把上式里的 $T$ 换成 $T^*$ 立得 $\|T\|_{\mathrm{op}} = \|(T^*)^*\|_{\mathrm{op}} \le \|T^*\|_{\mathrm{op}}$，双向夹逼证出 $\|T^*\|_{\mathrm{op}} = \|T\|_{\mathrm{op}}$！
- **$C^*$-恒等式（3）**：一侧由次乘性与（2），$\|T^*T\|_{\mathrm{op}} \le \|T^*\|_{\mathrm{op}}\|T\|_{\mathrm{op}} = \|T\|_{\mathrm{op}}^2$。另一侧对任意 $\|x\| \le 1$，由 Cauchy-Schwarz：
  $$\|Tx\|^2 \;=\; \langle Tx, Tx\rangle \;=\; \langle T^* T x, x\rangle \;\le\; \|T^*Tx\|\,\|x\| \;\le\; \|T^*T\|_{\mathrm{op}}\,\|x\|^2 \;\le\; \|T^*T\|_{\mathrm{op}}$$
  对所有 $\|x\|\le 1$ 取上确界得 $\|T\|_{\mathrm{op}}^2 \le \|T^*T\|_{\mathrm{op}}$，双向夹逼完证！
- **四大子空间（4）**：$y \in \ker(T^*) \iff T^*y = 0 \iff \forall x,\; \langle T^*y, x\rangle = 0 \iff \forall x,\; \langle y, Tx\rangle = 0 \iff y \in (\mathrm{im}\,T)^\perp$！两边再取一次正交补并调用定理 31.2（3）立得 $\overline{\mathrm{im}\,T} = (\ker T^*)^\perp$！（注意多出的**闭包横杠**——无穷维中 $\mathrm{im}\,T$ 未必闭！）$\blacksquare$

#### 定义 31.3（三大明星算子与紧算子，Compact Operator）
对 $T \in \mathcal{B}(\mathcal{H})$：
- **自伴算子（Self-Adjoint / Hermitian Operator）**：满足 $T^* = T$（即 $\langle Tx, y\rangle = \langle x, Ty\rangle$）；
- **酉算子（Unitary Operator）**：满足 $U^*U = UU^* = I$（即双射等距算子！注意在无穷维里，$U^*U = I$ 不再能推出 $UU^* = I$，见例题 31.2 右移位反例！）；
- **紧算子（Compact Operator）**：若 $T$ 把 $\mathcal{H}$ 中任意**有界序列** $\{x_n\}$ 映射成**拥有收敛子列**的序列 $\{T x_n\}$（等价于：把闭单位球映成相对紧集——闭包为紧集的集合），称 $T$ 为**紧算子**！

> ⚠️ **震撼反例：为什么无穷维自伴算子缺少“紧性”就会彻底丧失特征值？**
> 在 $\mathcal{H} = L^2[0, 1]$ 上定义**乘法算子** $(Mf)(x) := x\,f(x)$。
> - 显然有界（$\|Mf\|_2^2 = \int_0^1 x^2|f(x)|^2\,dx \le \|f\|_2^2 \implies \|M\|_{\mathrm{op}} = 1$）且严格自伴（$\langle Mf, g\rangle = \int_0^1 x\overline{f(x)}g(x)\,dx = \langle f, Mg\rangle$）！
> - **寻找它的特征值**：设 $Mf = \lambda f$，即对几乎所有 $x \in [0, 1]$ 有 $(x - \lambda)f(x) = 0$。因为除了单点 $x = \lambda$（零测集！）之外处处 $x - \lambda \neq 0$，故必有 **$f(x) = 0\;\text{a.e.}$**（即 $f = 0 \in L^2[0,1]$）！
> - **惊人结论**：$M$ 是货真价实的有界自伴算子，但它的**特征值集合是空集 $\emptyset$**！它没有一根特征向量，却拥有铺满整个闭区间 $[0, 1]$ 的**连续谱**！（根源在于 $M$ **不紧**——单位球经 $M$ 压缩后在 $[0.5, 1]$ 上仍保留了无穷维非紧球！）

相反，哪类算子几乎天然都是**紧算子**？——论文里无处不在的**Hilbert-Schmidt 积分算子**！
- 若核函数 $K \in L^2([a, b]\times[a, b])$（即 $\|K\|_{\mathrm{HS}}^2 := \int_a^b\int_a^b |K(x,y)|^2\,dx\,dy < \infty$），则积分算子 $(Tf)(x) := \int_a^b K(x, y) f(y)\,dy$ 不仅有界（$\|T\|_{\mathrm{op}} \le \|K\|_{\mathrm{HS}}$），而且必是**紧算子**！（因为 $K(x,y)$ 可被有限项可分离核 $\sum_{j=1}^N u_j(x)v_j(y)$ 在 $L^2$ 中任意逼近，有限秩算子的算子范数极限必为紧算子！）
- 若核函数还满足共轭对称 $K(x, y) = \overline{K(y, x)}$（实核即对称 $K(x, y) = K(y, x)$），由 Fubini 换序立知 $T$ 就是**紧自伴算子**！

#### 定理 31.8（紧自伴算子谱定理 / Hilbert-Schmidt 定理）
设 $T \in \mathcal{B}(\mathcal{H})$ 是希尔伯特空间 $\mathcal{H}$ 上的**非零紧自伴算子**（$T^* = T$ 且紧）。则：
1. **实谱与正交性**：$T$ 的所有特征值必为**实数**，且属于不同特征值的特征向量必**互相正交**；
2. **最大特征值的变分存在性（紧性救场！）**：算子范数必等于 Rayleigh 商的上确界，且 **$\|T\|_{\mathrm{op}}$ 与 $-\|T\|_{\mathrm{op}}$ 之中至少有一个是 $T$ 的特征值**：
   $$\|T\|_{\mathrm{op}} \;=\; \sup_{\|x\| = 1} \big|\langle x, Tx\rangle\big| \;=\; |\lambda_1| \tag{31.14}$$
3. **无穷维谱分解（Ch 16 谱定理的终极无穷维跃迁！）**：$T$ 的全部非零特征值至多可数（记为 $\lambda_1, \lambda_2, \dots$，按 $|\lambda_1| \ge |\lambda_2| \ge \cdots > 0$ 排列，按有限重数重复），若为无穷序列则必**归零 $\lim_{n\to\infty}\lambda_n = 0$**；存在对应的标准正交特征向量系 $\{e_n\}$（$T e_n = \lambda_n e_n$），使得对**任意** $x \in \mathcal{H}$ 成立范数收敛的**秩-1 谱分解**：
   $$Tx \;=\; \sum_{n} \lambda_n\,\langle e_n, x\rangle\,e_n \tag{31.15}$$

**【零跳步核心证明（最精华的三步：变分抓头 $\to$ 构造特征向量 $\to$ 正交剥离归零！）】**
- **第 1 步（实谱与正交性，与 Ch 16 一模一样！）**：若 $Tx = \lambda x$（$x \neq 0$），则 $\lambda\|x\|^2 = \langle x, Tx\rangle = \langle Tx, x\rangle = \overline{\lambda}\|x\|^2 \implies \lambda \in \mathbb{R}$。若 $Tx_1=\lambda_1 x_1,\; Tx_2=\lambda_2 x_2$ 且 $\lambda_1\neq\lambda_2$，则 $\lambda_2\langle x_1, x_2\rangle = \langle x_1, Tx_2\rangle = \langle Tx_1, x_2\rangle = \lambda_1\langle x_1, x_2\rangle \implies \langle x_1, x_2\rangle = 0$。
- **第 2 步（证 $\|T\|_{\mathrm{op}} = \sup_{\|x\|=1}|\langle x, Tx\rangle| =: M$）**：
  - 由 Cauchy-Schwarz，$|\langle x, Tx\rangle| \le \|x\|\|Tx\| \le \|T\|_{\mathrm{op}}$（$\|x\|=1$），故 $M \le \|T\|_{\mathrm{op}}$。
  - 反向对任意单位向量 $x, y$，因为 $T^*=T$，利用极化恒等式变形（对任意 $u, v$ 有 $\langle u\pm v, T(u\pm v)\rangle = \langle u, Tu\rangle + \langle v, Tv\rangle \pm 2\mathrm{Re}\langle u, Tv\rangle$）：
    $$4\,\mathrm{Re}\langle u, Tv\rangle \;=\; \langle u+v, T(u+v)\rangle - \langle u-v, T(u-v)\rangle \;\le\; M\big(\|u+v\|^2 + \|u-v\|^2\big) \;=\; 2M\big(\|u\|^2 + \|v\|^2\big)$$
    （最后一步动用了平行四边形法则！）对任意 $\|x\|=1$ 且 $Tx\neq 0$，取单位向量 $u = x$ 及 $v = \frac{Tx}{\|Tx\|}$（此时 $\langle u, Tv\rangle$ 换成 $\langle v, Tu\rangle = \langle \frac{Tx}{\|Tx\|}, Tx\rangle = \|Tx\| \in \mathbb{R}_+$！），立得：
    $$4\|Tx\| \;\le\; 2M(1^2 + 1^2) \;=\; 4M \;\implies\; \|Tx\| \;\le\; M \;\implies\; \|T\|_{\mathrm{op}} \;\le\; M$$
    双向夹逼证出 $\|T\|_{\mathrm{op}} = M$！
- **第 3 步（借紧性抓出第一根真实特征向量 $e_1$！）**：
  由 $M = \|T\|_{\mathrm{op}} > 0$，存在单位向量列 $\{x_k\}$（$\|x_k\|=1$）使 $|\langle x_k, Tx_k\rangle| \to M$。因为 $\langle x_k, Tx_k\rangle \in \mathbb{R}$，抽子列可使 $\langle x_k, Tx_k\rangle \to \lambda_1 \in \{+M, -M\}$（即 $|\lambda_1| = \|T\|_{\mathrm{op}} > 0$）。
  计算残差平方并展开（惊人的平方配方法！）：
  $$0 \;\le\; \|Tx_k - \lambda_1 x_k\|^2 \;=\; \|Tx_k\|^2 - 2\lambda_1\langle x_k, Tx_k\rangle + \lambda_1^2\|x_k\|^2 \;\le\; \|T\|_{\mathrm{op}}^2 - 2\lambda_1\langle x_k, Tx_k\rangle + \lambda_1^2 \;\xrightarrow{k\to\infty}\; \lambda_1^2 - 2\lambda_1^2 + \lambda_1^2 \;=\; 0$$
  因此 **$Tx_k - \lambda_1 x_k \to 0$**！
  **紧性决胜一击**：因为 $\{x_k\}$ 有界且 $T$ 是**紧算子**，$\{Tx_k\}$ 必有收敛子列 $Tx_{k_j} \to w \in \mathcal{H}$！再结合 $Tx_{k_j} - \lambda_1 x_{k_j} \to 0$（且 $\lambda_1 \neq 0$），立刻逼出 $x_{k_j} \to e_1 := w/\lambda_1$（满足 $\|e_1\| = \lim\|x_{k_j}\| = 1$），两边施以连续算子 $T$ 即得 **$T e_1 = w = \lambda_1 e_1$**！
- **第 4 步（正交剥离归纳与 $\lambda_n \to 0$）**：
  考察闭子空间 $\mathcal{H}_2 := (\mathrm{span}\{e_1\})^\perp$。因为 $T$ 自伴，对任意 $y \in \mathcal{H}_2$ 有 $\langle e_1, Ty\rangle = \langle Te_1, y\rangle = \lambda_1\langle e_1, y\rangle = 0$，即 **$T(\mathcal{H}_2) \subseteq \mathcal{H}_2$（不变闭子空间！）**。因此限制算子 $T|_{\mathcal{H}_2}$ 依然是紧自伴算子，若非零则重复第 3 步抓出第二根单位特征向量 $e_2 \perp e_1$ 与 $|\lambda_2| = \|T|_{\mathcal{H}_2}\|_{\mathrm{op}} \le |\lambda_1|$……
  - 若此过程无限继续，为什么必有 $\lambda_n \to 0$？反证：若存在 $\delta > 0$ 使 $|\lambda_n| \ge \delta$，则有界标准正交列 $\{e_n\}$ 的像满足 $\|Te_j - Te_k\|^2 = \|\lambda_j e_j - \lambda_k e_k\|^2 = \lambda_j^2 + \lambda_k^2 \ge 2\delta^2$，**绝无收敛子列**，直接与 $T$ 是紧算子矛盾！
  - 最后任取 $x \in \mathcal{H}$，令 $r_N := x - \sum_{n=1}^N \langle e_n, x\rangle e_n \in (\mathrm{span}\{e_1,\dots,e_N\})^\perp = \mathcal{H}_{N+1}$。则 $\|r_N\| \le \|x\|$（勾股定理），故：
    $$\left\|Tx - \sum_{n=1}^N \lambda_n\langle e_n, x\rangle e_n\right\| \;=\; \|T r_N\| \;\le\; \|T|_{\mathcal{H}_{N+1}}\|_{\mathrm{op}}\,\|r_N\| \;=\; |\lambda_{N+1}|\,\|r_N\| \;\le\; |\lambda_{N+1}|\,\|x\| \;\xrightarrow{N\to\infty}\; 0$$
    谱分解（31.15）零漏洞大功告成！$\blacksquare$

---

## 5. 经典手算例题精讲（Worked Examples）

### 例题 31.1（$L^2[-1, 1]$ 中用 Legendre 正交基逼近非光滑函数 $f(x) = |x|$！）
在希尔伯特空间 $L^2[-1, 1]$ 中，目标函数 $f(x) = |x|$ 在 $x = 0$ 处**不可微**，因此根本没有泰勒多项式展开！但借助 $L^2$ 正交投影，我们可以轻松求出它的最佳 $N$ 阶多项式逼近：
1. 写出前 $5$ 阶归一化 Legendre 标准正交基 $e_0, e_1, e_2, e_3, e_4$；
2. 零跳步计算前 $5$ 个广义傅里叶系数 $c_k = \langle e_k, |x|\rangle$，拼出**最佳 $2$ 阶**与**最佳 $4$ 阶** $L^2$ 投影多项式 $P_2(x)$ 与 $P_4(x)$；
3. 用 Parseval 勾股公式精确计算逼近残差平方 $\|f - P_2\|_2^2$ 与 $\|f - P_4\|_2^2$！

**【零跳步详解】**
1. 由 Rodrigues 公式 $P_n(x) = \frac{1}{2^n n!}\frac{d^n}{dx^n}(x^2-1)^n$ 与归一化因子 $\sqrt{\frac{2n+1}{2}}$ 立得：
   $$\begin{aligned}
   e_0(x) &= \frac{1}{\sqrt{2}}, & e_1(x) &= \sqrt{\frac{3}{2}}\,x, & e_2(x) &= \sqrt{\frac{5}{2}}\cdot\frac{3x^2 - 1}{2}, \\
   e_3(x) &= \sqrt{\frac{7}{2}}\cdot\frac{5x^3 - 3x}{2}, & e_4(x) &= \sqrt{\frac{9}{2}}\cdot\frac{35x^4 - 30x^2 + 3}{8}
   \end{aligned}$$
2. **利用奇偶对称性秒杀奇数项**：$|x|$ 是偶函数，而 $e_1, e_3$ 是奇函数，故在对称区间 $[-1, 1]$ 上积分立得 **$c_1 = c_3 = 0$**！
   对偶数项 $k = 0, 2, 4$，利用偶对称化为 $2\int_0^1 e_k(x)\,x\,dx$：
   - $c_0 = 2\int_0^1 \frac{1}{\sqrt{2}}\,x\,dx = \sqrt{2}\cdot\frac{1}{2} = \dfrac{\sqrt{2}}{2}$；
   - $c_2 = 2\cdot\frac{1}{2}\sqrt{\frac{5}{2}}\int_0^1 (3x^3 - x)\,dx = \sqrt{\frac{5}{2}}\left(\frac{3}{4} - \frac{1}{2}\right) = \dfrac{\sqrt{10}}{8}$；
   - $c_4 = 2\cdot\frac{3}{8\sqrt{2}}\int_0^1 (35x^5 - 30x^3 + 3x)\,dx = \frac{3}{4\sqrt{2}}\left(\frac{35}{6} - \frac{30}{4} + \frac{3}{2}\right) = \frac{3}{4\sqrt{2}}\left(-\frac{1}{6}\right) = -\dfrac{\sqrt{2}}{16}$！
   拼出最佳投影多项式：
   - **最佳 $2$ 阶投影**：
     $$P_2(x) = c_0 e_0(x) + c_2 e_2(x) = \frac{1}{2} + \frac{5}{16}(3x^2 - 1) \;=\; \mathbf{\frac{3}{16} + \frac{15}{16}x^2}$$
   - **最佳 $4$ 阶投影**：在 $P_2(x)$ 上直接叠加 $c_4 e_4(x) = -\frac{3}{128}(35x^4 - 30x^2 + 3)$（正交投影的**增量独立神威**：升阶无需重算旧系数！）：
     $$P_4(x) = \left(\frac{3}{16} - \frac{9}{128}\right) + \left(\frac{15}{16} + \frac{90}{128}\right)x^2 - \frac{105}{128}x^4 \;=\; \mathbf{\frac{15}{128} + \frac{105}{64}x^2 - \frac{105}{128}x^4}$$
3. **Parseval 勾股精准算误差**：先算总能量 $\|f\|_2^2 = \int_{-1}^1 x^2\,dx = \frac{2}{3}$。由式（31.11）：
   - $\|f - P_2\|_2^2 = \frac{2}{3} - \left(c_0^2 + c_2^2\right) = \frac{2}{3} - \left(\frac{1}{2} + \frac{10}{64}\right) = \frac{2}{3} - \frac{21}{32} = \mathbf{\frac{1}{96}} \approx 1.042\times 10^{-2}$（$\|f - P_2\|_2 \approx 0.1021$）；
   - $\|f - P_4\|_2^2 = \frac{1}{96} - c_4^2 = \frac{1}{96} - \frac{2}{256} = \frac{1}{96} - \frac{1}{128} = \mathbf{\frac{1}{384}} \approx 2.604\times 10^{-3}$（$\|f - P_4\|_2 \approx 0.0510$）！
   多加一项 $c_4 e_4$，能量误差直接精准砍成原来的 $\frac{1}{4}$！$\blacksquare$

---

### 例题 31.2（Riesz 表示元求解、点求值无界诊断与 $\ell^2$ 移位算子的伴随与谱奇观！）
1. 在 $L^2[0, 1]$ 中定义线性泛函 $\varphi(f) := \int_0^{1/2} x\,f(x)\,dx$。求其唯一 Riesz 代表元 $g \in L^2[0, 1]$ 及精确算子范数 $\|\varphi\|$；再证明点求值泛函 $\delta_0(f) := f(0)$ 在 $(C[0,1], \|\cdot\|_{L^2})$ 上**无界**（从而不存在任何 Riesz 代表元！）。
2. 在复希尔伯特空间 $\ell^2$ 上定义**右移位算子 $R$** 与**左移位算子 $L$**：
   $$R(x_1, x_2, x_3, \dots) := (0, x_1, x_2, \dots), \qquad L(x_1, x_2, x_3, \dots) := (x_2, x_3, x_4, \dots)$$
   零跳步证明：(a) $R^* = L$；(b) $R^*R = I$ 但 $RR^* \neq I$（无穷维保距算子非酉！）；(c) **$R$ 没有任何特征值，而 $L$ 的特征值塞满整个开单位圆盘 $\{|\lambda| < 1\}$**！

**【零跳步详解】**
1. **Riesz 代表元与点求值反例**：
   - 将 $\varphi(f)$ 写成标准 $L^2[0, 1]$ 内积形式 $\varphi(f) = \int_0^1 \big(x\,\mathbf{1}_{[0, 1/2]}(x)\big)\,f(x)\,dx = \langle g, f\rangle_{L^2}$，其中代表元 **$g(x) := x\,\mathbf{1}_{[0, 1/2]}(x) \in L^2[0, 1]$**（注意 $g$ 并不连续，这丝毫不影响它安稳地待在完备空间 $L^2[0, 1]$ 里！）。由 Riesz 等距公式（31.9）：
     $$\|\varphi\| \;=\; \|g\|_{L^2} \;=\; \left(\int_0^{1/2} x^2\,dx\right)^{1/2} \;=\; \sqrt{\frac{1}{24}} \;=\; \mathbf{\frac{\sqrt{6}}{12}} \;\approx\; 0.2041$$
   - **证 $\delta_0$ 无界**：对每个正整数 $n \ge 1$，构造连续三角脉冲 $u_n(x) := \sqrt{3n}\,\max(1 - nx, 0) \in C[0, 1]$。先验单位能量：
     $$\|u_n\|_{L^2}^2 \;=\; \int_0^{1/n} 3n(1 - nx)^2\,dx \;=\; 3n\left[-\frac{(1 - nx)^3}{3n}\right]_0^{1/n} \;=\; \mathbf{1}$$
     然而原点取值 $\delta_0(u_n) = u_n(0) = \mathbf{\sqrt{3n}} \xrightarrow{n\to\infty} +\infty$！因此 $\sup_{\|u\|_2=1}|\delta_0(u)| = +\infty$，$\delta_0$ 彻底无界！*(记下这一幕：Ch 32 的**再生核希尔伯特空间 RKHS**，定义就只有一句话——**“让每个点求值泛函 $\delta_x$ 都连续有界的希尔伯特函数空间”**！)*

2. **移位算子的伴随与谱奇观**：
   - **(a) 证 $R^* = L$**：对任意 $\mathbf{x}, \mathbf{y} \in \ell^2$，直接展开内积并换下标 $j = k - 1$：
     $$\langle \mathbf{y},\; R\mathbf{x}\rangle \;=\; \overline{y_1}\cdot 0 + \sum_{k=2}^\infty \overline{y_k}\,x_{k-1} \;=\; \sum_{j=1}^\infty \overline{y_{j+1}}\,x_j \;=\; \langle L\mathbf{y},\; \mathbf{x}\rangle$$
     由伴随唯一性立得 **$R^* = L$**（同理 $L^* = R$）！
   - **(b) 非酉等距**：对任意 $\mathbf{x} \in \ell^2$，$R^*R\mathbf{x} = L(0, x_1, x_2, \dots) = (x_1, x_2, \dots) = \mathbf{x} \implies R^*R = I$（且 $\|R\mathbf{x}\|_2 = \|\mathbf{x}\|_2$，严格等距！）。然而 $RR^*\mathbf{x} = R(x_2, x_3, \dots) = (0, x_2, x_3, \dots) \neq \mathbf{x}$（把首分量抹零了！），故 $RR^* \neq I$！有限维里“保长方阵必可逆必酉”，无穷维里**单射保距照样可以不满射**！
   - **(c) 特征值极端反差**：
     - 设 $R\mathbf{x} = \lambda\mathbf{x}$，即 $(0, x_1, x_2, \dots) = (\lambda x_1, \lambda x_2, \lambda x_3, \dots)$。若 $\lambda = 0$ 则 $x_1 = x_2 = \cdots = 0$；若 $\lambda \neq 0$，由首分量 $0 = \lambda x_1 \implies x_1 = 0$，继而 $\lambda x_2 = x_1 = 0 \implies x_2 = 0$，数学归纳得 $\mathbf{x} = \mathbf{0}$！故 **$R$ 毫无特征值**！
     - 设 $L\mathbf{x} = \lambda\mathbf{x}$，即 $x_{k+1} = \lambda x_k$，通解为几何数列 $\mathbf{x} = x_1(1, \lambda, \lambda^2, \lambda^3, \dots)$！该非零向量落在 $\ell^2$ 中 $\iff \sum_{k=0}^\infty |\lambda|^{2k} < \infty \iff \mathbf{|\lambda| < 1}$！故 $L$ 的特征值塞满了整个开单位圆盘 $\{|\lambda| < 1\}$！$\blacksquare$

---

### 例题 31.3（紧自伴积分算子 $(Tf)(x) = \int_0^1 \min(x, y)f(y)\,dy$ 的显式谱分解——直通 Ch 32！）
考察 $L^2[0, 1]$ 上的对称积分算子（它恰是标准布朗运动的协方差核算子，也是二阶微分算子 $-\frac{d^2}{dx^2}$ 的逆算子！）：
$$(Tf)(x) \;=\; \int_0^1 \min(x, y)\,f(y)\,dy \;=\; \int_0^x y\,f(y)\,dy + x\int_x^1 f(y)\,dy, \qquad x \in [0, 1] \tag{31.16}$$
1. 证明 $T$ 是紧自伴算子，并精确算出 Hilbert-Schmidt 范数平方 $\|K\|_{\mathrm{HS}}^2$；
2. 零跳步求 $T$ 的**全部非零特征值 $\lambda_n$** 与**标准正交特征函数 $e_n(x)$**，写出精确算子范数 $\|T\|_{\mathrm{op}}$；
3. 利用迹公式与 Hilbert-Schmidt 平方和公式，一箭双雕顺手秒推两大奇次巴塞尔级数精确值！

**【零跳步详解】**
1. **紧自伴性与 $\|K\|_{\mathrm{HS}}^2$**：
   核函数 $K(x, y) = \min(x, y)$ 实值对称（$K(x,y)=K(y,x)$），故 $T^* = T$。计算平方积分：
   $$\|K\|_{\mathrm{HS}}^2 \;=\; \int_0^1 \left(\int_0^x y^2\,dy + \int_x^1 x^2\,dy\right)dx \;=\; \int_0^1 \left(\frac{x^3}{3} + x^2(1 - x)\right)dx \;=\; \int_0^1 \left(x^2 - \frac{2}{3}x^3\right)dx \;=\; \frac{1}{3} - \frac{1}{6} \;=\; \mathbf{\frac{1}{6}} < \infty$$
   因此 $T$ 是 Hilbert-Schmidt **紧自伴算子**！

2. **求全部特征值与特征函数（积分方程 $\to$ ODE 边值问题！）**：
   设 $Tf = \lambda f$（$f \neq 0,\; \lambda \in \mathbb{R}$）。
   - 先验 $\lambda = 0$ 不是特征值：若 $Tf = 0$，由（31.16）求导得 $(Tf)'(x) = \int_x^1 f(y)\,dy = 0$，再求导得 $-f(x) = 0$ a.e.！故 $0$ 不是特征值，从而 $\ker T = \{0\}$，所有特征函数将张成整个 $L^2[0, 1]$！
   - 设 $\lambda \neq 0$。由（31.16）知 $f = \frac{1}{\lambda}Tf$ 连续且自动二次可微！逐次求导并读取两端边界条件：
     - 代入 $x = 0$：$\lambda f(0) = (Tf)(0) = 0 \implies \mathbf{f(0) = 0}$；
     - 一次求导（用 Ch 08 FTC I 与乘积法则）：
       $$\lambda f'(x) \;=\; x f(x) + \int_x^1 f(y)\,dy + x\big(-f(x)\big) \;=\; \int_x^1 f(y)\,dy$$
       代入 $x = 1$：$\lambda f'(1) = 0 \implies \mathbf{f'(1) = 0}$！
     - 二次求导：$\lambda f''(x) = -f(x) \implies \mathbf{f''(x) + \frac{1}{\lambda}f(x) = 0}$！
   - **排除 $\lambda < 0$**：若 $\lambda < 0$，令 $\mu := \sqrt{-1/\lambda} > 0$，通解 $f(x) = A\sinh(\mu x) + B\cosh(\mu x)$。$f(0)=0 \implies B=0$；$f'(1) = A\mu\cosh(\mu) = 0 \implies A = 0$（因 $\cosh\mu \ge 1$），无非零解！（这也顺手证明了 **$T$ 是严格正算子 $\langle f, Tf\rangle > 0$**！）
   - **求解 $\lambda > 0$**：令 $\omega := \frac{1}{\sqrt{\lambda}} > 0$，通解 $f(x) = A\sin(\omega x) + B\cos(\omega x)$。
     - $f(0) = 0 \implies B = 0$；
     - $f'(1) = A\omega\cos\omega = 0$（因 $A\neq 0,\;\omega > 0$）$\iff \cos\omega = 0 \iff \omega_n = \left(n - \frac{1}{2}\right)\pi$（$n = 1, 2, 3, \dots$）！
   - 回代 $\lambda_n = 1/\omega_n^2$ 并归一化 $\int_0^1 \sin^2(\omega_n x)\,dx = \frac{1}{2} - \frac{\sin(2\omega_n)}{4\omega_n} = \frac{1}{2}$，立得完整精确谱：
     $$\lambda_n \;=\; \frac{1}{\left(n - \frac{1}{2}\right)^2\pi^2} \;=\; \frac{4}{(2n - 1)^2\pi^2}, \qquad e_n(x) \;=\; \sqrt{2}\,\sin\!\left(\left(n - \frac{1}{2}\right)\pi x\right) \qquad (n = 1, 2, 3, \dots) \tag{31.17}$$
   - 由紧自伴算子谱定理（31.14），精确算子范数即最大特征值：
     $$\|T\|_{\mathrm{op}} \;=\; \lambda_1 \;=\; \mathbf{\frac{4}{\pi^2}} \;\approx\; 0.405285$$

3. **一箭双雕秒推两大级数和（紧自伴算子的惊艳副产品！）**：
   - 算子迹公式（预告 Ch 32 Mercer 展开 $K(x, y) = \sum_{n=1}^\infty \lambda_n e_n(x) e_n(y)$ 令 $y = x$ 积分！）：
     $$\sum_{n=1}^\infty \lambda_n \;=\; \int_0^1 K(x, x)\,dx \;=\; \int_0^1 x\,dx \;=\; \frac{1}{2} \;\implies\; \sum_{n=1}^\infty \frac{1}{(2n - 1)^2} \;=\; \mathbf{\frac{\pi^2}{8}}$$
   - Hilbert-Schmidt 平方和恒等式（对 $K(x,y)$ 在 $L^2([0,1]^2)$ 中直接套用二维 Parseval 恒等式！）：
     $$\sum_{n=1}^\infty \lambda_n^2 \;=\; \|K\|_{\mathrm{HS}}^2 \;=\; \frac{1}{6} \;\implies\; \sum_{n=1}^\infty \frac{16}{(2n - 1)^4\pi^4} \;=\; \frac{1}{6} \;\implies\; \sum_{n=1}^\infty \frac{1}{(2n - 1)^4} \;=\; \mathbf{\frac{\pi^4}{96}} \qquad \blacksquare$$

---

## 6. Python 可视化与数值/符号验证（Code & Visualization）

我们在 `mathexpert` 环境中运行 [`scripts/ch31_hilbert_space_and_operators.py`](../scripts/ch31_hilbert_space_and_operators.py)，利用 `SymPy` 零误差验证了例题 31.1 的全部 Legendre 正交基、最佳 $2/4$ 阶投影多项式与 Parseval 残差平方（精确差为 `0`），并利用 `NumPy/SciPy` 验证了例题 31.3 离散核矩阵特征值（相对误差 `2.765e-4`）、迹和与 Hilbert-Schmidt 平方和，生成两张高清全景图：

1. **图 1（`assets/ch31_legendre_projection_and_parseval.png`）**：直观呈现 $L^2[-1,1]$ 的前 5 阶归一化 Legendre 标准正交基、非光滑 $|x|$ 与断崖阶跃 $\mathrm{sgn}(x)$ 的最佳多项式正交投影，以及不同光滑度函数（$e^x$ 超指数坠落 vs $|x|$ $O(N^{-3/2})$ vs $\mathrm{sgn}(x)$ $O(N^{-1/2})$）的 Parseval 能量误差阶梯！
2. **图 2（`assets/ch31_riesz_unbounded_and_compact_spectrum.png`）**：直观对比 $L^2[0,1]$ 点求值泛函 $\delta_0$ 的单位球尖峰爆破（直指 Ch 32 RKHS 动机！）、例题 31.3 紧自伴算子前 4 阶特征函数、紧算子 $O(1/n^2)$ 归零离散谱 vs 非紧乘法算子铺满 $[0,1]$ 的连续谱，以及仅 20 个光滑正弦模态即可把折线核 $K(x, 0.6)=\min(x, 0.6)$ 精准拼出的 Mercer 展开前奏！

![第 31 章核心直觉（一）：希尔伯特空间正交投影、Legendre 基与 Parseval 能量守恒](../assets/ch31_legendre_projection_and_parseval.png)

![第 31 章核心直觉（二）：Riesz 无界反例、紧自伴算子谱分解与 Mercer 前奏](../assets/ch31_riesz_unbounded_and_compact_spectrum.png)

完整可独立运行的 Python 脚本如下（已实测通过，零报错、零乱码）：

```python
"""
第 31 章：希尔伯特空间与线性算子初探 — 符号/数值验证与高清可视化脚本

生成图像：
1. assets/ch31_legendre_projection_and_parseval.png
2. assets/ch31_riesz_unbounded_and_compact_spectrum.png

运行环境：conda activate mathexpert
"""

import numpy as np
import sympy as sp
from scipy.special import eval_legendre
import matplotlib.pyplot as plt

from plot_style import apply_style, save_fig, PALETTE

# ===================== 可调参数区 =====================
LEG_X_POINTS = 600
LEG_MAX_DEG = 32
DISC_N = 100       # 离散化核矩阵维数，检验紧算子 vs 乘法算子谱分布
SLICE_Y0 = 0.6     # 核函数 K(x, y0) = min(x, y0) 的切片位置
# =====================================================


def legendre_orthonormal(k: int, x: np.ndarray) -> np.ndarray:
    """返回 L^2[-1, 1] 上第 k 阶归一化 Legendre 标准正交多项式 e_k(x) = sqrt((2k+1)/2) P_k(x)。"""
    return np.sqrt((2.0 * k + 1.0) / 2.0) * eval_legendre(k, x)


def compute_legendre_coeffs_gauss(func, max_deg: int, n_quad: int = 200) -> np.ndarray:
    """分段 Gauss-Legendre 求积计算广义傅里叶系数 c_k = <e_k, f>（精准跨越 x=0 奇点）。"""
    nodes, weights = np.polynomial.legendre.leggauss(n_quad)
    xs = np.concatenate([0.5 * (nodes - 1.0), 0.5 * (nodes + 1.0)])
    ws = np.concatenate([0.5 * weights, 0.5 * weights])
    fvals = func(xs)
    return np.array([float(np.sum(ws * legendre_orthonormal(k, xs) * fvals)) for k in range(max_deg + 1)])


def run_symbolic_and_numeric_verifications() -> None:
    """对本章核心例题与定理结论执行 SymPy 符号与 NumPy 数值双校验。"""
    print("=" * 74)
    print("第 31 章：希尔伯特空间与线性算子初探 — 符号与数值验证")
    print("=" * 74)

    x, y = sp.symbols("x y", real=True)

    # 1. 例题 31.1：符号构造 e_0 ~ e_4 并求 |x| 的精确 Legendre 投影多项式 P_2(x), P_4(x)
    e_syms = [sp.sqrt(sp.Rational(2 * k + 1, 2)) * sp.legendre(k, x) for k in range(5)]
    gram_err = sum(
        1 for i in range(5) for j in range(5)
        if sp.integrate(e_syms[i] * e_syms[j], (x, -1, 1)) != (1 if i == j else 0)
    )
    print(f"[例题 31.1] Legendre 标准正交基 e_0~e_4 正交检验错误数 = {gram_err}")

    c_syms = [
        sp.Integer(0) if k % 2 == 1 else sp.simplify(2 * sp.integrate(e_syms[k] * x, (x, 0, 1)))
        for k in range(5)
    ]
    for k, ck in enumerate(c_syms):
        print(f"  c_{k} = <e_{k}, |x|> = {ck}")

    P2_sym = sp.expand(sum(c_syms[k] * e_syms[k] for k in range(3)))
    P4_sym = sp.expand(sum(c_syms[k] * e_syms[k] for k in range(5)))
    norm_f_sq = sp.integrate(x**2, (x, -1, 1))
    err2_sq = sp.simplify(norm_f_sq - sum(c_syms[k] ** 2 for k in range(3)))
    err4_sq = sp.simplify(norm_f_sq - sum(c_syms[k] ** 2 for k in range(5)))
    err4_direct = sp.simplify(2 * sp.integrate((x - P4_sym) ** 2, (x, 0, 1)))
    print(f"  最佳 2 阶投影 P_2(x) = {P2_sym}")
    print(f"  最佳 4 阶投影 P_4(x) = {P4_sym}")
    print(f"  ||f||_2^2 = {norm_f_sq}, Parseval 残差平方：N=2 -> {err2_sq}, N=4 -> {err4_sq}")
    print(f"  直接积分验证 ||f - P_4||_2^2 - Parseval残差 = {sp.simplify(err4_direct - err4_sq)}")

    # 2. 例题 31.2：Riesz 代表元 g(x) = x * 1_{[0, 1/2]}(x) 范数
    norm_g = sp.sqrt(sp.integrate(x**2, (x, 0, sp.Rational(1, 2))))
    print(f"\n[例题 31.2] Riesz 代表元 ||g||_L2 = {sp.simplify(norm_g)} = {float(norm_g):.6f}")

    # 3. 例题 31.3：紧自伴积分算子 K(x, y) = min(x, y)
    hs_sq = sp.integrate(sp.integrate(y**2, (y, 0, x)) + sp.integrate(x**2, (y, x, 1)), (x, 0, 1))
    n_disc = 300
    h = 1.0 / n_disc
    grid = (np.arange(n_disc) + 0.5) * h
    eigs_num = np.sort(np.linalg.eigvalsh(np.minimum(grid[:, None], grid[None, :]) * h))[::-1]
    eigs_exact = 1.0 / (((np.arange(1, 7) - 0.5) * np.pi) ** 2)
    lam_all = 1.0 / (((np.arange(1, 20001) - 0.5) * np.pi) ** 2)
    print(f"\n[例题 31.3] K(x,y) = min(x,y):")
    print(f"  迹 = 1/2, 谱和 (前20000项) = {np.sum(lam_all):.8f}; "
          f"||K||_HS^2 = {hs_sq}, 谱平方和 = {np.sum(lam_all**2):.8f}")
    print(f"  ||T||_op = 4/pi^2 = {eigs_exact[0]:.8f}, N=300 离散前 6 阶特征值相对误差 = "
          f"{np.max(np.abs(eigs_num[:6] - eigs_exact) / eigs_exact):.3e}")
    print("=" * 74)


def plot_legendre_projection_and_parseval() -> None:
    """绘制图 1：Legendre 标准正交基、|x| 与 sgn(x) 的正交投影逼近及 Parseval 误差衰减。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(15.0, 11.4))
    ax1, ax2, ax3, ax4 = axes.ravel()
    xg = np.linspace(-1.0, 1.0, LEG_X_POINTS)

    # (a) 前 5 阶归一化 Legendre 标准正交基 e_0 ~ e_4
    for k, col in enumerate([PALETTE["gray"], PALETTE["blue"], PALETTE["green"], PALETTE["orange"], PALETTE["red"]]):
        ax1.plot(xg, legendre_orthonormal(k, xg), color=col, linewidth=2.3,
                 label=rf"$e_{k}(x) = \sqrt{{\frac{{{2*k+1}}}{{2}}}}\,P_{k}(x)$")
    ax1.axhline(0.0, color="#94a3b8", linewidth=1.0, linestyle=":")
    ax1.annotate(
        r"标准正交性：$\langle e_j, e_k\rangle = \int_{-1}^1 e_j(x)e_k(x)\,dx = \delta_{jk}$" + "\n"
        + r"构成无穷维可分 Hilbert 空间 $L^2[-1,1]$ 的完全标准正交基！",
        xy=(0.0, legendre_orthonormal(2, np.array([0.0]))[0]), xytext=(-0.95, -1.88),
        fontsize=8.3, fontweight="bold", color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#f8fafc", edgecolor="#64748b", alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["green"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax1.set_xlim(-1.03, 1.03); ax1.set_ylim(-2.15, 2.35)
    ax1.set_xlabel("$x \\in [-1, 1]$", fontsize=10.5); ax1.set_ylabel("$e_k(x)$", fontsize=10.5)
    ax1.legend(loc="upper center", ncol=2, fontsize=8.0, framealpha=0.95)
    ax1.set_title(r"(a) $L^2[-1,1]$ 中的前 5 阶归一化 Legendre 标准正交基", fontsize=11.0, fontweight="bold", pad=8)

    # (b) 例题 31.1：f(x) = |x| 的正交投影逼近
    c_abs = compute_legendre_coeffs_gauss(np.abs, LEG_MAX_DEG)
    ax2.plot(xg, np.abs(xg), color=PALETTE["dark"], linewidth=2.8, label=r"目标函数 $f(x) = |x|$（原点不可微！）", zorder=5)
    for deg, col, ls in [(0, PALETTE["gray"], ":"), (2, PALETTE["orange"], "--"),
                         (4, PALETTE["blue"], "-."), (10, PALETTE["red"], "-")]:
        approx = sum(c_abs[k] * legendre_orthonormal(k, xg) for k in range(deg + 1))
        err_l2 = np.sqrt(max(2.0 / 3.0 - float(np.sum(c_abs[:deg + 1] ** 2)), 0.0))
        ax2.plot(xg, approx, color=col, linestyle=ls, linewidth=2.1,
                 label=rf"$N={deg}$ 阶最佳 $L^2$ 投影（$\|f - P_N f\|_2 = {err_l2:.4f}$）")
    ax2.annotate(
        r"最佳 2 阶：$P_2(x)=\frac{3}{16}+\frac{15}{16}x^2$" + "\n"
        + r"最佳 4 阶：$P_4(x)=\frac{15}{128}+\frac{105}{64}x^2-\frac{105}{128}x^4$" + "\n"
        + r"原点无泰勒展开，但 $L^2$ 投影稳如泰山！",
        xy=(0.0, 15.0 / 128.0), xytext=(-0.50, 0.72),
        fontsize=8.0, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax2.set_xlim(-1.03, 1.03); ax2.set_ylim(-0.08, 1.56)
    ax2.set_xlabel("$x \\in [-1, 1]$", fontsize=10.5); ax2.set_ylabel("$P_N f(x)$", fontsize=10.5)
    ax2.legend(loc="upper center", ncol=2, fontsize=7.6, framealpha=0.95)
    ax2.set_title(r"(b) 例题 31.1：$f(x)=|x|$ 在 $L^2[-1,1]$ 上的最佳多项式投影", fontsize=11.0, fontweight="bold", pad=8)

    # (c) 阶跃函数 sgn(x) 的 Legendre L^2 正交投影
    c_sgn = compute_legendre_coeffs_gauss(lambda t: np.where(t >= 0.0, 1.0, -1.0), LEG_MAX_DEG)
    ax3.plot([-1.0, 0.0], [-1.0, -1.0], color=PALETTE["dark"], linewidth=2.6, label=r"阶跃函数 $f(x)=\mathrm{sgn}(x)$（$x=0$ 断崖）")
    ax3.plot([0.0, 1.0], [1.0, 1.0], color=PALETTE["dark"], linewidth=2.6)
    for deg, col, ls in [(1, PALETTE["gray"], ":"), (5, PALETTE["orange"], "--"),
                         (15, PALETTE["teal"], "-."), (31, PALETTE["purple"], "-")]:
        approx = sum(c_sgn[k] * legendre_orthonormal(k, xg) for k in range(deg + 1))
        err_l2 = np.sqrt(max(2.0 - float(np.sum(c_sgn[:deg + 1] ** 2)), 0.0))
        ax3.plot(xg, approx, color=col, linestyle=ls, linewidth=2.0,
                 label=rf"$N={deg}$ 阶投影（$\|f - P_N f\|_2 = {err_l2:.3f}$）")
    ax3.annotate(
        r"即使存在跳变间断，多项式在 $L^2$ 意义下" + "\n"
        + r"仍强收敛：$\|f - P_N f\|_{L^2} \to 0$！" + "\n"
        + r"（断崖旁重现类似 Ch 27 的 Gibbs 过冲）",
        xy=(0.06, 1.16), xytext=(0.18, -0.58),
        fontsize=8.1, fontweight="bold", color=PALETTE["purple"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#faf5ff", edgecolor=PALETTE["purple"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["purple"], lw=1.4, connectionstyle="arc3,rad=-0.16"),
    )
    ax3.set_xlim(-1.03, 1.03); ax3.set_ylim(-1.42, 1.48)
    ax3.set_xlabel("$x \\in [-1, 1]$", fontsize=10.5); ax3.set_ylabel("$P_N f(x)$", fontsize=10.5)
    ax3.legend(loc="upper left", fontsize=7.9, framealpha=0.95)
    ax3.set_title(r"(c) 不连续阶跃函数 $\mathrm{sgn}(x)$ 的 Legendre $L^2$ 正交投影", fontsize=11.0, fontweight="bold", pad=8)

    # (d) Parseval 勾股残差双对数阶梯
    c_exp = compute_legendre_coeffs_gauss(np.exp, LEG_MAX_DEG)
    ns = np.arange(1, LEG_MAX_DEG + 1)
    err_sgn = np.array([np.sqrt(max(2.0 - float(np.sum(c_sgn[:n + 1] ** 2)), 1e-16)) for n in ns])
    err_abs = np.array([np.sqrt(max(2.0 / 3.0 - float(np.sum(c_abs[:n + 1] ** 2)), 1e-16)) for n in ns])
    nodes_e, weights_e = np.polynomial.legendre.leggauss(120)
    err_exp = np.array([
        max(np.sqrt(float(np.sum(weights_e * (np.exp(nodes_e) - sum(c_exp[k] * legendre_orthonormal(k, nodes_e) for k in range(n + 1))) ** 2))), 1e-16)
        for n in ns
    ])
    ax4.loglog(ns, err_sgn, "s-", color=PALETTE["purple"], markersize=4.5, linewidth=2.2,
               label=r"$\mathrm{sgn}(x)$（跳变间断）：$\|f - P_N f\|_2 \sim O(N^{-1/2})$")
    ax4.loglog(ns, err_abs, "o-", color=PALETTE["blue"], markersize=4.5, linewidth=2.3,
               label=r"$|x|$（连续有尖角）：$\|f - P_N f\|_2 \sim O(N^{-3/2})$")
    ax4.loglog(ns[:14], err_exp[:14], "^-", color=PALETTE["green"], markersize=5.2, linewidth=2.4,
               label=r"$e^x$（整函数解析）：超指数坠落，$N=12$ 即达 $10^{-13}$！")
    ax4.loglog(ns[2:], 1.15 * ns[2:] ** (-0.5), ":", color=PALETTE["purple"], linewidth=1.4, alpha=0.7)
    ax4.loglog(ns[2:], 0.45 * ns[2:] ** (-1.5), ":", color=PALETTE["blue"], linewidth=1.4, alpha=0.7)
    ax4.annotate(
        r"Parseval 勾股误差定律：" + "\n" + r"$\|f - P_N f\|_2^2 = \|f\|_2^2 - \sum_{k=0}^N |\langle e_k, f\rangle|^2$" + "\n"
        + r"函数越光滑，正交投影能量收敛越快！",
        xy=(10, err_abs[9]), xytext=(1.2, 2.0e-8),
        fontsize=8.2, fontweight="bold", color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#f8fafc", edgecolor="#64748b", alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.4, connectionstyle="arc3,rad=0.16"),
    )
    ax4.set_xlim(0.9, LEG_MAX_DEG + 4); ax4.set_ylim(1e-16, 3.0)
    ax4.set_xlabel("投影多项式阶数 $N$（对数尺度）", fontsize=10.5)
    ax4.set_ylabel(r"$L^2$ 最佳逼近误差 $\|f - P_N f\|_{L^2}$（对数尺度）", fontsize=10.5)
    ax4.legend(loc="lower left", fontsize=7.9, framealpha=0.95)
    ax4.set_title(r"(d) Parseval 能量误差阶梯：不同光滑度函数的投影收敛速度", fontsize=11.0, fontweight="bold", pad=8)

    fig.suptitle(r"第 31 章核心直觉（一）：希尔伯特空间正交投影、Legendre 基与 Parseval 能量守恒",
                 fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch31_legendre_projection_and_parseval.png")
    plt.close(fig)


def plot_riesz_unbounded_and_compact_spectrum() -> None:
    """绘制图 2：点求值无界反例、紧自伴算子特征函数、紧谱归零 vs 连续谱、以及核谱重构。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(15.0, 11.4))
    ax1, ax2, ax3, ax4 = axes.ravel()

    # (a) 点求值泛函 delta_0(f) = f(0) 在 L^2[0, 1] 上无界反例
    x01 = np.linspace(0.0, 1.0, 1000)
    for n_val, col in zip([2, 8, 32, 128], [PALETTE["blue"], PALETTE["teal"], PALETTE["orange"], PALETTE["red"]]):
        u_n = np.sqrt(3.0 * n_val) * np.maximum(1.0 - n_val * x01, 0.0)
        ax1.plot(x01, u_n, color=col, linewidth=2.3,
                 label=rf"$u_{{{n_val}}}(x)$：$\|u_n\|_{{L^2}} \equiv 1$，但 $\delta_0(u_n)=u_n(0)=\sqrt{{{3*n_val}}}\approx {np.sqrt(3*n_val):.1f}$")
        ax1.fill_between(x01, 0.0, u_n, color=col, alpha=0.10)
    ax1.annotate(
        r"单位 $L^2$ 球面上的尖峰爆破：" + "\n" + r"$\int_0^1 |u_n(x)|^2\,dx = 1$ 始终不变，" + "\n"
        + r"但原点取值 $\delta_0(u_n) = \sqrt{3n} \to +\infty$！" + "\n"
        + r"$\Rightarrow$ $L^2[0,1]$ 中点求值无界，绝无 Riesz 代表元！" + "\n" + r"（这正是 Ch 32 构造 RKHS 的直接动因！）",
        xy=(0.012, np.sqrt(3.0 * 128) * 0.85), xytext=(0.24, 9.2),
        fontsize=8.2, fontweight="bold", color=PALETTE["red"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5, connectionstyle="arc3,rad=0.14"),
    )
    ax1.set_xlim(-0.02, 0.65); ax1.set_ylim(-0.5, 22.0)
    ax1.set_xlabel("$x \\in [0, 1]$（局部放大至 $[0, 0.65]$）", fontsize=10.5); ax1.set_ylabel("$u_n(x)$", fontsize=10.5)
    ax1.legend(loc="upper right", fontsize=7.9, framealpha=0.95)
    ax1.set_title(r"(a) 无穷维惊奇：点求值泛函 $\delta_0(f)=f(0)$ 在 $L^2[0,1]$ 上无界", fontsize=11.0, fontweight="bold", pad=8)

    # (b) 例题 31.3 紧自伴积分算子前 4 阶特征函数
    x_e = np.linspace(0.0, 1.0, 500)
    for n, col in zip([1, 2, 3, 4], [PALETTE["blue"], PALETTE["green"], PALETTE["orange"], PALETTE["purple"]]):
        om = (n - 0.5) * np.pi
        ax2.plot(x_e, np.sqrt(2.0) * np.sin(om * x_e), color=col, linewidth=2.3,
                 label=rf"$e_{n}(x)=\sqrt{{2}}\sin\!\left(\frac{{{2*n-1}\pi}}{{2}}x\right)$，$\lambda_{n} \approx {1/(om**2):.4f}$")
    ax2.axhline(0.0, color="#94a3b8", linewidth=1.0, linestyle=":")
    ax2.annotate(
        r"边界条件 $e_n(0)=0,\; e_n'(1)=0$：" + "\n" + r"特征值 $\lambda_n = \frac{1}{(n-\frac{1}{2})^2\pi^2} \to 0$，" + "\n"
        + r"阶数越高振荡越剧烈、能量权越微弱！",
        xy=(1.0, np.sqrt(2.0)), xytext=(0.04, -2.08),
        fontsize=8.1, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.4, connectionstyle="arc3,rad=0.18"),
    )
    ax2.set_xlim(-0.02, 1.03); ax2.set_ylim(-2.22, 2.28)
    ax2.set_xlabel("$x \\in [0, 1]$", fontsize=10.5); ax2.set_ylabel("$e_n(x)$", fontsize=10.5)
    ax2.legend(loc="upper center", ncol=2, fontsize=7.6, framealpha=0.95)
    ax2.set_title(r"(b) 例题 31.3：紧自伴算子 $(Tf)(x)=\int_0^1 \min(x,y)f(y)\,dy$ 特征函数", fontsize=11.0, fontweight="bold", pad=8)

    # (c) 紧算子离散归零谱 vs 非紧乘法算子连续谱
    h = 1.0 / DISC_N
    grid = (np.arange(DISC_N) + 0.5) * h
    eigs_K = np.sort(np.linalg.eigvalsh(np.minimum(grid[:, None], grid[None, :]) * h))[::-1]
    idx = np.arange(1, DISC_N + 1)
    ax3.semilogy(idx, np.sort(grid)[::-1], "s", color=PALETTE["red"], markersize=3.6, alpha=0.80,
                 label=r"非紧自伴乘法算子 $(Mf)(x)=xf(x)$（离散谱铺满 $[0,1]$，不归零！）")
    ax3.semilogy(idx, 1.0 / (((idx - 0.5) * np.pi) ** 2), "--", color=PALETTE["dark"], linewidth=1.8,
                 label=r"紧算子理论谱 $\lambda_n = \frac{1}{(n-1/2)^2\pi^2} \sim O(n^{-2})$")
    ax3.semilogy(idx, eigs_K, "o", color=PALETTE["blue"], markersize=4.0, alpha=0.88,
                 label=rf"紧算子 $N={DISC_N}$ 离散化特征值（快速俯冲至 $0$）")
    ax3.annotate(
        r"紧自伴算子谱定理的核心特征：" + "\n" + r"非零特征值必为可数离散点列且唯一聚点为 $0$！" + "\n"
        + r"（最大特征值 $\lambda_1 = \frac{4}{\pi^2} \approx 0.4053 = \|T\|_{\mathrm{op}}$）",
        xy=(1, eigs_K[0]), xytext=(18, 2.5e-2),
        fontsize=8.1, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax3.set_xlim(0, DISC_N + 3); ax3.set_ylim(1.2e-6, 3.0)
    ax3.set_xlabel("特征值排序下标 $n$（按从大到小）", fontsize=10.5); ax3.set_ylabel("特征值大小 $\\lambda_n$（对数尺度）", fontsize=10.5)
    ax3.legend(loc="lower left", fontsize=7.8, framealpha=0.95)
    ax3.set_title(r"(c) 紧算子离散归零谱 vs 非紧乘法算子连续谱大对比", fontsize=11.0, fontweight="bold", pad=8)

    # (d) 核函数切片 K(x, 0.6) = min(x, 0.6) 的谱分解重构
    k_true = np.minimum(x_e, SLICE_Y0)
    ax4.plot(x_e, k_true, color=PALETTE["dark"], linewidth=2.9, label=rf"真实核切片 $K(x, {SLICE_Y0}) = \min(x, {SLICE_Y0})$", zorder=5)
    for m_trunc, col, ls in [(1, PALETTE["gray"], ":"), (2, PALETTE["orange"], "--"),
                             (5, PALETTE["teal"], "-."), (20, PALETTE["red"], "-")]:
        k_rec = sum(
            (1.0 / (((n - 0.5) * np.pi) ** 2)) * 2.0 * np.sin((n - 0.5) * np.pi * x_e) * np.sin((n - 0.5) * np.pi * SLICE_Y0)
            for n in range(1, m_trunc + 1)
        )
        ax4.plot(x_e, k_rec, color=col, linestyle=ls, linewidth=2.1,
                 label=rf"截断 $m={m_trunc}$ 项展开（最大误差 ${np.max(np.abs(k_rec - k_true)):.4f}$）")
    ax4.axvline(SLICE_Y0, color="#94a3b8", linestyle=":", linewidth=1.2)
    ax4.annotate(
        r"紧自伴算子谱展开预告 Ch 32 Mercer 定理：" + "\n" + r"$K(x, y) = \sum_{n=1}^\infty \lambda_n\,e_n(x)\,e_n(y)$" + "\n"
        + r"仅 20 个光滑正弦模态即可把折线核一致精准拼出！",
        xy=(SLICE_Y0, SLICE_Y0), xytext=(0.04, 0.56),
        fontsize=8.1, fontweight="bold", color=PALETTE["red"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.4, connectionstyle="arc3,rad=-0.12"),
    )
    ax4.set_xlim(-0.02, 1.02); ax4.set_ylim(-0.04, 0.78)
    ax4.set_xlabel("$x \\in [0, 1]$", fontsize=10.5); ax4.set_ylabel(rf"$K(x, {SLICE_Y0})$", fontsize=10.5)
    ax4.legend(loc="lower right", fontsize=7.9, framealpha=0.95)
    ax4.set_title(rf"(d) 核函数切片 $K(x,{SLICE_Y0})=\min(x,{SLICE_Y0})$ 的谱分解重构", fontsize=11.0, fontweight="bold", pad=8)

    fig.suptitle(r"第 31 章核心直觉（二）：Riesz 无界反例、紧自伴算子谱分解与 Mercer 前奏",
                 fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch31_riesz_unbounded_and_compact_spectrum.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_legendre_projection_and_parseval()
    plot_riesz_unbounded_and_compact_spectrum()
```

---

## 7. 本章小结与分级刻意练习（Summary & Exercises）

### 核心脉络与 4 条记忆锚点
1. **希尔伯特空间 = 完备内积空间，纯靠平行四边形法则绕开紧性！**：不必依赖有限维 Heine-Borel，只凭**平行四边形法则 + 完备性**就严证了闭凸集唯一最近点定理与闭子空间正交直和 $\mathcal{H} = M \oplus M^\perp$（切记 $M$ 必须闭，否则像 $c_{00}\subset\ell^2$ 会丢失投影！）。
2. **无穷维算子与泛函的分水岭**：线性算子**连续 $\iff$ 有界**；微分算子 $d/dx$ 与 $L^2[0,1]$ 点求值泛函 $\delta_0$ 都是无界怪兽；而一切**有界线性泛函**都由 **Riesz 表示定理**等距锁死为唯一内积 $\varphi(x) = \langle y_\varphi, x\rangle$！
3. **Parseval 与 $\ell^2$ 统一论**：无穷维标准正交基的五大等价刻画把一切可分希尔伯特空间（如 $L^2[-1,1]$ 配 Legendre 基、$L^2[-\pi,\pi]$ 配傅里叶基）都酉同构到了 $\ell^2$，投影误差严格服从勾股公式 $\|f - P_N f\|^2 = \|f\|^2 - \sum_{k=0}^N |\langle e_k, f\rangle|^2$。
4. **伴随算子与紧自伴谱定理**：Riesz 定理复活了伴随算子 $T^*$（保范数、$C^*$-恒等式 $\|T^*T\|=\|T\|^2$、$\ker T^* = (\mathrm{im}\,T)^\perp$）；一般自伴算子（如乘法算子 $Mf = xf$）可以完全没有特征值，唯有**紧自伴算子**（如对称 Hilbert-Schmidt 积分算子）完美继承有限维谱定理：$Tx = \sum_n \lambda_n\langle e_n, x\rangle e_n$ 且 $\lambda_n \to 0$！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题

**练习 1（希尔伯特空间五大核心真伪诊断）**
判断以下命题正误，假命题必须给出严格反例：
1. 在任意希尔伯特空间 $\mathcal{H}$ 中，对任意线性子空间 $M \subseteq \mathcal{H}$（未必闭），恒有 $\mathcal{H} = M \oplus M^\perp$；
2. 若 $T \in \mathcal{B}(\mathcal{H})$ 满足 $T^*T = I$（即等距算子），则 $T$ 必是酉算子（即自动满足 $TT^* = I$）；
3. 若 $T \in \mathcal{B}(\mathcal{H})$ 是自伴算子且 $\mathcal{H}$ 是无限维希尔伯特空间，则 $T$ 至少存在一个实特征值；
4. 若 $T \in \mathcal{B}(\mathcal{H})$ 既是紧算子又是可逆算子（存在 $T^{-1}\in\mathcal{B}(\mathcal{H})$），则希尔伯特空间 $\mathcal{H}$ 必然是**有限维**的！*(提示：紧算子与有界算子的乘积 $I = T^{-1}T$ 仍是紧算子，结合 Ch 30 闭单位球紧性定理 2 行立断！)*
5. 任意希尔伯特空间上的有限秩（$\dim(\mathrm{im}\,T) < \infty$）有界线性算子必定是紧算子。

**练习 2（正交投影算子 $P_M$ 的完整代数特征与斜投影反例）**
设 $M \subseteq \mathcal{H}$ 为闭子空间，$P_M: \mathcal{H} \to \mathcal{H}$ 为正交投影算子。
1. 零跳步证明：$P_M$ 是有界线性算子，满足幂等性 $P_M^2 = P_M$、自伴性 $P_M^* = P_M$，且当 $M \neq \{0\}$ 时精确满足 $\|P_M\|_{\mathrm{op}} = 1$；
2. 反之，设 $P \in \mathcal{B}(\mathcal{H})$ 满足 $P^2 = P$ 且 $P^* = P$，零跳步证明 $M := \mathrm{im}\,P$ 必为闭子空间且 $P = P_M$！

---

#### 🟡 计算与手推证明题

**练习 3（用正交投影定理秒求 $L^2[0, 1]$ 中的函数最小二乘极值！）**
求实数 $a, b \in \mathbb{R}$，使得积分：
$$J(a, b) \;:=\; \int_0^1 \big(e^x - a - bx\big)^2\,dx$$
达到全局最小值！请用**两种方法**（先构造 $M = \mathrm{span}\{1, x\}$ 的 $L^2[0,1]$ 标准正交基作正交投影，再验算残差 $e^x - (a^* + b^* x)$ 同时垂直于 $1$ 与 $x$！）零跳步求出精确的 $(a^*, b^*)$ 与最小积分值！

**练习 4（Lax-Milgram 雏形 / 正交化证 $I + T^*T$ 必有界可逆！）**
设 $T \in \mathcal{B}(\mathcal{H})$ 是希尔伯特空间 $\mathcal{H}$ 上的任意有界线性算子。零跳步证明算子 $A := I + T^*T$ 在 $\mathcal{H}$ 上必有**有界逆算子 $A^{-1} \in \mathcal{B}(\mathcal{H})$** 且 $\|A^{-1}\|_{\mathrm{op}} \le 1$！
*(提示：分三步——(1) 证强制不等式 $\langle x, Ax\rangle \ge \|x\|^2 \implies \|Ax\| \ge \|x\|$，立刻推出单射性与 $\mathrm{im}\,A$ 闭！；(2) 用 $A^* = A$ 与式 31.13 证 $(\mathrm{im}\,A)^\perp = \ker A = \{0\}$，立知满射！；(3) 由 $\|Ax\| \ge \|x\|$ 直接读出 $\|A^{-1}\|_{\mathrm{op}} \le 1$！这条定理是 Tikhonov 正则化与椭圆 PDE 适定性的纯泛函核心！)*

**练习 5（Volterra 积分算子伴随与对称化核）**
在 $L^2[0, 1]$ 上定义 **Volterra 积分算子** $(Vf)(x) := \int_0^x f(y)\,dy$。
1. 利用 Ch 21 Fubini 换序零跳步求出其伴随算子 $V^*$ 的显式积分表达式：$(V^* g)(x) = \int_x^1 g(y)\,dy$；
2. 零跳步计算自伴乘积算子 $(V V^* f)(x)$，**惊人地发现它恰好等于例题 31.3 的紧自伴算子 $(Tf)(x) = \int_0^1 \min(x, y)f(y)\,dy$**！由此调用 **$C^*$-恒等式（定理 31.7（3））**一行秒杀 Volterra 积分算子的精确算子范数 **$\|V\|_{\mathrm{op}} = \dfrac{2}{\pi}$**！（经典到令人起鸡皮疙瘩的泛函名题！）

---

#### 🔵 Python 探索与验证题

**练习 6（布朗桥核 $K(x,y)=\min(x,y)-xy$ 的数值谱分解与高精度检验）**
复制并修改 [`scripts/ch31_hilbert_space_and_operators.py`](../scripts/ch31_hilbert_space_and_operators.py)：
1. 将例题 31.3 的核换为**布朗桥（Brownian Bridge）协方差核** $K_{\mathrm{BB}}(x, y) := \min(x, y) - xy$（对应两端齐次 Dirichlet 边界条件 $e_n(0) = e_n(1) = 0$！）。
2. 手推（或 SymPy 求解）其精确特征值 $\lambda_n = \dfrac{1}{n^2\pi^2}$ 与标准正交特征函数 $e_n(x) = \sqrt{2}\sin(n\pi x)$（$n = 1, 2, 3, \dots$），再用 $N = 300$ 离散化核矩阵数值验收前 $6$ 阶特征值，顺手用迹公式 $\int_0^1 (x - x^2)\,dx = \frac{1}{6}$ 优雅复现欧拉巴塞尔和 $\sum_{n=1}^\infty \frac{1}{n^2} = \frac{\pi^2}{6}$ 与 $\|K_{\mathrm{BB}}\|_{\mathrm{HS}}^2 = \frac{1}{90}$ 复现四次巴塞尔和 $\sum_{n=1}^\infty \frac{1}{n^4} = \frac{\pi^4}{90}$！

---

<details>
<summary>查看分步参考解答（严禁跳步）</summary>

#### 练习 1 解答
1. **假！** 反例：$M = c_{00} \subset \ell^2$（不闭但稠密），$M^\perp = \{0\}$，故 $M \oplus M^\perp = c_{00} \subsetneq \ell^2$！
2. **假！** 反例：例题 31.2 中 $\ell^2$ 的右移位算子 $R$ 满足 $R^*R = I$，但 $RR^* \neq I$（非满射，绝非酉算子！）。
3. **假！** 反例：$L^2[0, 1]$ 上的乘法算子 $(Mf)(x) = x f(x)$ 有界自伴，但点谱为空集 $\emptyset$，没有任何特征值！
4. **真！** 若 $T$ 紧且 $T^{-1} \in \mathcal{B}(\mathcal{H})$ 有界，则对任意有界序列 $\{x_n\}$，$\{T^{-1} x_n\}$ 仍有界；由 $T$ 紧，序列 $\{T(T^{-1} x_n)\} = \{x_n\}$ 必有收敛子列！这说明 $\mathcal{H}$ 的闭单位球序列紧，由 Ch 30 Riesz 紧致性定理立知 $\dim\mathcal{H} < \infty$！$\blacksquare$
5. **真！** 对任意有界列 $\{x_n\}$，因 $T$ 有界，$\{T x_n\}$ 是**有限维**子空间 $\mathrm{im}\,T$ 中的有界列；由 Ch 19 多维 Bolzano-Weierstrass 定理，它必存在收敛子列，故 $T$ 必为紧算子！$\blacksquare$

#### 练习 2 解答
1. 任取 $x, y \in \mathcal{H}$ 与 $\alpha, \beta \in \mathbb{F}$，将 $x = P_M x + z_x,\; y = P_M y + z_y$（$z_x, z_y \in M^\perp$）线性组合得 $\alpha x + \beta y = (\alpha P_M x + \beta P_M y) + (\alpha z_x + \beta z_y)$；由分解唯一性即证 $P_M$ 线性！
   - 对任意 $m \in M$，分解为 $m = m + 0 \implies P_M m = m$，故 $P_M^2 x = P_M(P_M x) = P_M x$（幂等）；
   - 自伴性：对任意 $x, y \in \mathcal{H}$，利用 $(x - P_M x) \perp P_M y$ 与 $P_M x \perp (y - P_M y)$：
     $$\langle P_M x, y\rangle = \langle P_M x, P_M y + (y - P_M y)\rangle = \langle P_M x, P_M y\rangle = \langle P_M x + (x - P_M x), P_M y\rangle = \langle x, P_M y\rangle$$
   - 算子范数：由勾股定理 $\|x\|^2 = \|P_M x\|^2 + \|x - P_M x\|^2 \ge \|P_M x\|^2 \implies \|P_M\|_{\mathrm{op}} \le 1$；当 $M \neq \{0\}$ 时取单位元 $m \in M$ 有 $\|P_M m\| = \|m\| = 1 \implies \|P_M\|_{\mathrm{op}} = 1$！
2. 设 $P^2 = P, P^* = P$。先证 $M := \mathrm{im}\,P = \ker(I - P)$：若 $y = Px$，则 $(I - P)y = Px - P^2 x = 0$；反之若 $y = Py$ 则 $y \in \mathrm{im}\,P$！因为 $I - P$ 连续，其核 $M = \ker(I - P)$ 必是**闭子空间**！
   最后对任意 $x \in \mathcal{H}$，写作 $x = Px + (x - Px)$，其中 $Px \in M$；对任意 $m = Py \in M$，计算内积：
   $$\langle m,\; x - Px\rangle \;=\; \langle Py,\; (I - P)x\rangle \;=\; \langle y,\; P^*(I - P)x\rangle \;=\; \langle y,\; (P - P^2)x\rangle \;=\; 0$$
   故 $x - Px \in M^\perp$！由正交分解唯一性立得 $P = P_M$！$\blacksquare$

#### 练习 3 解答
在 $L^2[0, 1]$ 中对 $\{1, x\}$ 做 Gram-Schmidt：
- $e_0(x) = 1$（$\|1\|_2 = 1$）；
- $v_1(x) = x - \langle 1, x\rangle\cdot 1 = x - \frac{1}{2}$，其范数平方 $\int_0^1 (x - \frac{1}{2})^2\,dx = \frac{1}{12}$，故 $e_1(x) = \sqrt{12}\left(x - \frac{1}{2}\right)$！
计算广义傅里叶系数（用分部积分 $\int_0^1 x e^x\,dx = [xe^x - e^x]_0^1 = 1$）：
- $c_0 = \int_0^1 1\cdot e^x\,dx = e - 1$；
- $c_1 = \sqrt{12}\int_0^1 \left(x - \frac{1}{2}\right)e^x\,dx = \sqrt{12}\left(1 - \frac{e - 1}{2}\right) = \sqrt{3}\,(3 - e)$！
拼出最佳一次投影多项式：
$$p^*(x) = c_0 e_0(x) + c_1 e_1(x) = (e - 1) + 6(3 - e)\left(x - \frac{1}{2}\right) = \mathbf{(4e - 10) + (18 - 6e)x}$$
即 $a^* = 4e - 10 \approx 0.8731$，$b^* = 18 - 6e \approx 1.6903$！
由 Parseval 勾股定理，最小积分值（$\|e^x\|_2^2 = \frac{e^2 - 1}{2}$）：
$$J(a^*, b^*) \;=\; \frac{e^2 - 1}{2} - (e - 1)^2 - 3(3 - e)^2 \;=\; \frac{-7e^2 + 40e - 57}{2} \;\approx\; \mathbf{0.00394}$$
*(校验正交性：$\int_0^1 (e^x - a^* - b^* x)\,dx = (e-1) - (4e-10) - (9-3e) = 0$，完全吻合！)* $\blacksquare$

#### 练习 4 解答
1. **强制下界与闭像**：对任意 $x \in \mathcal{H}$，利用自伴性与 Cauchy-Schwarz：
   $$\|x\|^2 \;\le\; \|x\|^2 + \|Tx\|^2 \;=\; \langle x, x\rangle + \langle Tx, Tx\rangle \;=\; \langle x, (I + T^*T)x\rangle \;=\; \langle x, Ax\rangle \;\le\; \|x\|\,\|Ax\|$$
   约去 $\|x\|$ 立得 **$\|Ax\| \ge \|x\|$（$\forall x \in \mathcal{H}$）**！
   - 立刻推出 $\ker A = \{0\}$（**单射**）；
   - 证 **$\mathrm{im}\,A$ 闭**：设 $Ax_n \to y$，则 $\{Ax_n\}$ 柯西；由 $\|x_n - x_m\| \le \|A(x_n - x_m)\| \to 0$ 知 $\{x_n\}$ 也是 $\mathcal{H}$ 中的柯西列！由 $\mathcal{H}$ 完备，$x_n \to x \in \mathcal{H}$；再由 $A$ 连续得 $y = \lim Ax_n = Ax \in \mathrm{im}\,A$，故 $\mathrm{im}\,A$ 闭！
2. **满射性**：显然 $A^* = I^* + (T^*T)^* = I + T^*T = A$。由式（31.13）及 $\mathrm{im}\,A$ 闭：
   $$\mathrm{im}\,A \;=\; \overline{\mathrm{im}\,A} \;=\; (\ker A^*)^\perp \;=\; (\ker A)^\perp \;=\; \{0\}^\perp \;=\; \mathcal{H}$$
   故 $A$ 是双射，存在线性逆算子 $A^{-1}: \mathcal{H} \to \mathcal{H}$！
3. **逆算子有界界**：对任意 $y \in \mathcal{H}$，令 $x = A^{-1}y$ 代入 $\|Ax\| \ge \|x\|$ 得 $\|A^{-1}y\| \le \|y\|$，即 **$\|A^{-1}\|_{\mathrm{op}} \le 1$**！$\blacksquare$

#### 练习 5 解答
1. 对任意 $f, g \in L^2[0, 1]$，展开内积并用 Fubini 定理交换三角形区域 $0 \le y \le x \le 1$ 的积分次序：
   $$\langle g, Vf\rangle \;=\; \int_0^1 \overline{g(x)}\left(\int_0^x f(y)\,dy\right)dx \;=\; \int_0^1 \left(\int_y^1 \overline{g(x)}\,dx\right)f(y)\,dy \;=\; \left\langle \int_\cdot^1 g(x)\,dx,\; f\right\rangle$$
   由伴随唯一性立得 **$(V^* g)(y) = \int_y^1 g(x)\,dx$**！
2. 计算复合算子 $(V V^* f)(x)$ 并再次按区域 $0 \le s \le x,\; s \le y \le 1$ 换序（等价于 $0 \le y \le 1,\; 0 \le s \le \min(x, y)$！）：
   $$(V V^* f)(x) \;=\; \int_0^x (V^* f)(s)\,ds \;=\; \int_0^x \left(\int_s^1 f(y)\,dy\right)ds \;=\; \int_0^1 \left(\int_0^{\min(x, y)} ds\right)f(y)\,dy \;=\; \int_0^1 \min(x, y)\,f(y)\,dy \;=\; (Tf)(x)$$
   即 **$V V^* = T$**！由定理 31.7（2）（3）的 $C^*$-恒等式与例题 31.3 结果：
   $$\|V\|_{\mathrm{op}}^2 \;=\; \|V^*\|_{\mathrm{op}}^2 \;=\; \|V V^*\|_{\mathrm{op}} \;=\; \|T\|_{\mathrm{op}} \;=\; \frac{4}{\pi^2} \;\implies\; \mathbf{\|V\|_{\mathrm{op}} \;=\; \frac{2}{\pi}} \qquad \blacksquare$$

#### 练习 6 解答
对 $K_{\mathrm{BB}}(x, y) = \min(x, y) - xy$，求导得 $(T_{\mathrm{BB}} f)'(x) = \int_x^1 f(y)\,dy - \int_0^1 y f(y)\,dy$，二次求导得 $(T_{\mathrm{BB}} f)''(x) = -f(x)$，且两端点自动满足 $f(0) = 0$ 与 $f(1) = 0$！于是特征方程 $f'' + \frac{1}{\lambda}f = 0$ 解出 $\omega_n = n\pi$，即 $\lambda_n = \frac{1}{n^2\pi^2}$、$e_n(x) = \sqrt{2}\sin(n\pi x)$（$n = 1, 2, 3, \dots$）！迹公式 $\sum \frac{1}{n^2\pi^2} = \int_0^1 (x - x^2)\,dx = \frac{1}{6}$ 瞬间得 $\sum \frac{1}{n^2} = \frac{\pi^2}{6}$；平方和 $\sum \frac{1}{n^4\pi^4} = \int_0^1\int_0^1 (\min(x,y) - xy)^2\,dy\,dx = \frac{1}{90}$ 瞬间得 $\sum \frac{1}{n^4} = \frac{\pi^4}{90}$！

</details>
