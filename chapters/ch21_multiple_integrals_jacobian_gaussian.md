# 第 21 章 重积分、变量代换与高斯积分

---

## 1. 章节导读与知识坐标

### 前置依赖
- **第 08 章**：Darboux 上下和与 Riemann 可积准则、微积分基本定理、一元换元与反常积分；
- **第 09 章**：含参变量积分与 Leibniz 积分号下求导法则、纯一维高斯积分 $\sqrt{\pi}$、Gamma $\Gamma(z)$ 与 Beta $B(\alpha,\beta)$ 函数；
- **第 12–13 章**：初等矩阵分解、行列式的有向体积几何、分块三角行列式与乘积法则 $\det(\mathbf{AB})=\det(\mathbf{A})\det(\mathbf{B})$、Schur 补；
- **第 16 章**：实对称正定矩阵谱分解 $\mathbf{A}=\mathbf{Q}\boldsymbol{\Lambda}\mathbf{Q}^\top$ 与 Cholesky 分解 $\mathbf{A}=\mathbf{L}\mathbf{L}^\top$；
- **第 19 章**：$\mathbb{R}^n$ 紧集与 Heine-Borel 定理、多元一致连续、高维单位球体积公式 $V_d(1)=\frac{\pi^{d/2}}{\Gamma(d/2+1)}$ 的遗留伏笔；
- **第 20 章**：Fréchet 全微分、雅可比矩阵 $\mathbf{J}_{\boldsymbol{\Phi}}$、多元链式法则、多元中值不等式与反函数定理（$C^1$ 微分同胚）。

### 本章核心问题
1. **高维累加怎么算？顺序能随便换吗？** 如何把一维区间上的 Riemann 积分推广为 $\mathbb{R}^n$ 中的高维重积分？把一个 $n$ 维重积分拆成 $n$ 层一维累次积分并任意交换次序（**Fubini-Tonelli 定理**）究竟需要什么安全护盾？什么时候换序会算出一正一负两个截然不同的结果？
2. **弯曲的积分区域怎么拉直？** 当我们用光滑非线性映射 $\mathbf{x}=\boldsymbol{\Phi}(\mathbf{u})$ 做变量代换时，为什么高维体积微元必须乘上雅可比行列式的**绝对值** $|\det\mathbf{J}_{\boldsymbol{\Phi}}(\mathbf{u})|$？它和第 08 章一维换元不加绝对值有什么本质区别？
3. **高维几何与高斯积分如何彻底打通？** 如何优雅推导出 $n$ 维超球坐标的雅可比行列式，**正式严格闭环第 19 章遗留的高维球体积公式**？又如何一口气推导出一般正定二次型（含线性位移项与复指数项）的**多元高斯积分**及其二阶/四阶矩闭式公式？

### 本章知识清单
- $n$ 维超矩形上的 Darboux 上下和、Riemann 可积准则、零内容（Content Zero）与一般有界 Jordan 可测集上的重积分；
- 累次积分与 **Fubini-Tonelli 换序定理**（Riemann 紧盒严格证法 + 绝对可积/非负广义版）及经典不可换序反例 $\frac{x^2-y^2}{(x^2+y^2)^2}$；
- **多元变量代换定理**与雅可比行列式 $|\det\mathbf{J}_{\boldsymbol{\Phi}}|$（初等矩阵线性变换 $\to$ 局部 Fréchet 夹逼的完整证明脉络）及三大易错陷阱；
- 2D 极坐标、3D 柱/球坐标与 **$n$ 维超球坐标雅可比行列式的复合映射归纳严证**，以及**高维球面积与球体积公式的双路闭环证明**；
- **一维与多元高斯积分全家族**：极坐标截断严格证明 $\int_{-\infty}^\infty e^{-x^2}\,dx=\sqrt{\pi}$、二维极坐标 4 行证 Beta-Gamma 桥梁、齐次多元高斯积分双证（谱分解与 Cholesky）、含线性项配方公式、复指数高斯傅里叶变换，以及含参求导法推导高斯二阶矩 $\mathbf{A}^{-1}$ 与四阶 Wick 配对律。

---

## 2. 从已知出发（平滑过渡）

在前面的旅途中，我们已经攒齐了攻克高维积分的全部零件，现在只需要把它们拼装成一台精密的机器：
- **第 08 章**教会我们在区间 $[a,b]$ 上用小长条面积 $f(x_k)\Delta x_k$ 逼近曲线下面积，并用换元法 $\int_{\phi(\alpha)}^{\phi(\beta)} f(x)\,dx = \int_\alpha^\beta f(\phi(u))\phi'(u)\,du$ 把复杂积分变简单；
- **第 13 章**揭示了线性变换 $\mathbf{x}=\mathbf{A}\mathbf{u}$ 对 $\mathbb{R}^n$ 体积的统一缩放倍率恰好是 $|\det\mathbf{A}|$；
- **第 20 章**的 Fréchet 全微分告诉我们：哪怕是一个弯弯曲曲的非线性光滑映射 $\mathbf{x}=\boldsymbol{\Phi}(\mathbf{u})$，只要把显微镜放大到极小局部，它看起来就和线性变换 $\mathbf{J}_{\boldsymbol{\Phi}}(\mathbf{u})$ 几乎一模一样！

然而，一旦从一维直线迈入多维空间 $\mathbb{R}^n$，三个崭新的挑战立刻迎面而来：
1. **区域不再只是 $[a,b]$**：积分区域可能是三角形、双曲扇形、椭球甚至无界全空间 $\mathbb{R}^n$，边界本身可能弯曲甚至“处处带洞”（如第 19 章例题 19.2 的圆盘内有理点集 $S_3$）；
2. **一维换元有方向，高维重积分无方向**：在一维我们习惯写 $\int_1^0 f(x)\,dx = -\int_0^1 f(x)\,dx$，所以令 $x=1-u$ 时 $dx=-du$ 产生的负号正好用来把下限 $1$、上限 $0$ 翻回 $[0,1]$；但高维重积分是对**无向集合 $E\subset\mathbb{R}^n$** 累加体积（微元体积永远非负！），如果换元后忘了给雅可比行列式套上**绝对值**，一个正函数的体积竟然会被算成负数！
3. **高维耦合无法直接拆开**：像 $\int_{\mathbb{R}^n} \exp\!\left(-\frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{x}+\mathbf{b}^\top\mathbf{x}\right)d\mathbf{x}$ 这样的积分，交叉项 $A_{ij}x_i x_j$ 把所有坐标死死缠在一起，必须借助线性代数的**谱分解 / Cholesky 分解**配合**多元变量代换**，才能把纠缠的坐标彻底解耦成彼此独立的一维积分！

---

## 3. 核心直觉与几何图像（Intuition First）

在进入严格符号定义之前，请先在脑海中锚定本章最核心的三幅几何画面：

### 画面一：切面包机与正负无穷抵消（Fubini-Tonelli 直觉）
把二元非负函数 $z = f(x,y) \ge 0$ 想象成摆在桌面矩形 $[a,b]\times[c,d]$ 上的一条不规则面包。要求它的总体积：
- 你可以**先沿 $y$ 方向切出一片片薄片**（每片截面积是 $A(x)=\int_c^d f(x,y)\,dy$），再沿 $x$ 轴把所有薄片加起来 $\int_a^b A(x)\,dx$；
- 也可以**先沿 $x$ 方向切片**，再沿 $y$ 轴把所有薄片加起来。

只要面包全是实打实的“正质量”（$f \ge 0$，**Tonelli 定理**），或者哪怕有正有负但“正质量总额 + 负质量总额”有限（$\iint |f| < \infty$，**Fubini 定理**），横切和竖切的总量必然完全一致。可如果这块“面包”在某个角落里同时藏着一座**体积为 $+\infty$ 的尖峰**和一道**体积为 $-\infty$ 的深渊**，那么“先横切抵消”与“先竖切抵消”就如同第 05 章条件收敛级数的黎曼重排一样——换个顺序，答案就会瞬间变脸！

### 画面二：拉伸弹性方格纸（变量代换与 $|\det\mathbf{J}_{\boldsymbol{\Phi}}|$ 的几何本质）
假设你要在一个弯曲的双曲扇形区域 $D$ 上做积分。在 $(x,y)$ 平面里直接用横平竖直的方格去铺它，边缘会锯齿参差、积分上下限极其丑陋。
怎么办？我们反过来在 $(u,v)$ 平面拿一块整齐的**弹性橡胶方格纸** $U = [1,4]\times[1,4]$，通过光滑双射 $\boldsymbol{\Phi}: U \to D$ 把橡胶纸平滑地拉伸、弯曲，严丝合缝地铺满整个 $D$！
此时，橡胶纸上任意一个微小正方格 $Q_0$（边长 $\Delta u, \Delta v$，原始面积 $\Delta u\Delta v$）被拉成了 $D$ 里的一个微小弯曲四边形 $\boldsymbol{\Phi}(Q_0)$。根据第 20 章 Fréchet 可微的几何本质，只要微元足够小，这个弯曲四边形的两条邻边几乎精确等于雅可比矩阵的两列乘以步长：
$$\Delta\mathbf{x}_1 \approx \frac{\partial\boldsymbol{\Phi}}{\partial u}\Delta u, \qquad \Delta\mathbf{x}_2 \approx \frac{\partial\boldsymbol{\Phi}}{\partial v}\Delta v$$
而由第 13 章行列式的几何本质，这两条向量张成的切线平行四边形面积**恰好等于**
$$\mathrm{Area}(\boldsymbol{\Phi}(Q_0)) \;\approx\; \left|\det\!\begin{bmatrix}\dfrac{\partial\boldsymbol{\Phi}}{\partial u} & \dfrac{\partial\boldsymbol{\Phi}}{\partial v}\end{bmatrix}\right|\Delta u\,\Delta v \;=\; |\det\mathbf{J}_{\boldsymbol{\Phi}}(u,v)|\,\Delta u\,\Delta v$$
这就是变量代换公式中**局部体积缩放因子（Volume Distortion Factor）**的全部秘密！

### 画面三：把倾斜椭球“扶正并吹成正球”（多元高斯积分的解耦本质）
面对多元高斯被积函数 $\exp\!\left(-\frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{x}+\mathbf{b}^\top\mathbf{x}\right)$（$\mathbf{A}\succ\mathbf{O}$），它的等高面在 $\mathbb{R}^n$ 中是一族偏离原点、斜着摆放的同心椭球（中心在 $\boldsymbol{\mu}=\mathbf{A}^{-1}\mathbf{b}$，主轴方向是 $\mathbf{A}$ 的标准正交特征向量 $\mathbf{q}_i$，半轴长正比于 $\lambda_i^{-1/2}$）。
只需三步刚柔并济的几何动作：
1. **平移**（把中心移回原点，雅可比 $=1$）；
2. **正交旋转** $\mathbf{Q}^\top$（把倾斜主轴对齐坐标轴，刚体旋转保体积，雅可比 $=|\det\mathbf{Q}|=1$）；
3. **沿主轴伸缩** $\boldsymbol{\Lambda}^{1/2}$（把椭球捏成标准正球，体积缩小 $\prod\lambda_i^{1/2}=\sqrt{\det\mathbf{A}}$ 倍，故逆换元把原始微元放大了 $(\det\mathbf{A})^{-1/2}$ 倍！）。

三步之后，纠缠在一起的 $n$ 维高斯积分瞬间碎裂成 $n$ 个互不相干的标准一维高斯积分 $\int_{-\infty}^\infty e^{-y_i^2/2}\,dy_i = \sqrt{2\pi}$ 的连乘！

---

## 4. 严谨定义、核心定理与无跳步推导（Rigorous Core）

### 4.1 $n$ 维超矩形与一般有界集上的 Riemann 重积分

**定义 21.1（闭超矩形与网格划分）**
$\mathbb{R}^n$ 中的**闭超矩形（Closed Hyperrectangle / Box）**是指 $n$ 个闭区间的笛卡尔积
$$R = [a_1, b_1] \times [a_2, b_2] \times \cdots \times [a_n, b_n] \subset \mathbb{R}^n \qquad (a_i < b_i)$$
其 **$n$ 维体积（Volume / Content）**定义为 $\mathrm{vol}(R) := \prod_{i=1}^n (b_i - a_i)$。
对每个坐标区间 $[a_i, b_i]$ 取有限分割 $P_i = \{a_i = t_{i,0} < t_{i,1} < \cdots < t_{i,m_i} = b_i\}$，则笛卡尔积 $P := P_1 \times P_2 \times \cdots \times P_n$ 称为 $R$ 的一个**网格划分（Partition）**，它把 $R$ 切分成 $m_1 m_2 \cdots m_n$ 个内部互不相交的小闭子矩形 $R_k$。

**定义 21.2（$n$ 维 Darboux 上下和与 Riemann 可积）**
设函数 $f: R \to \mathbb{R}$ 在闭超矩形 $R$ 上**有界**。对划分 $P$ 中的每个子矩形 $R_k$，记
$$m_k := \inf_{\mathbf{x}\in R_k} f(\mathbf{x}), \qquad M_k := \sup_{\mathbf{x}\in R_k} f(\mathbf{x})$$
定义对应的 **Darboux 下和**与 **Darboux 上和**为
$$L(f, P) := \sum_{k} m_k\,\mathrm{vol}(R_k), \qquad U(f, P) := \sum_{k} M_k\,\mathrm{vol}(R_k)$$
与第 08 章一维情形完全平行，加细划分使下和不减、上和不增，且任意两个划分都满足 $L(f, P) \le U(f, Q)$。由此定义**下积分**与**上积分**：
$$\underline{\int_R} f(\mathbf{x})\,d\mathbf{x} := \sup_P L(f, P) \;\le\; \inf_P U(f, P) =: \overline{\int_R} f(\mathbf{x})\,d\mathbf{x}$$
若下积分等于上积分，则称 $f$ 在 $R$ 上 **Riemann 可积（Riemann Integrable）**，记作 $f \in \mathcal{R}(R)$，共同的值称为 $f$ 在 $R$ 上的 **$n$ 维重积分**，记作 $\int_R f(\mathbf{x})\,d\mathbf{x}$。

与第 08 章一样，立刻得到 **Darboux 可积充要准则**：
$$f \in \mathcal{R}(R) \;\iff\; \forall \varepsilon > 0,\;\exists\text{ 划分 } P,\; U(f, P) - L(f, P) = \sum_k (M_k - m_k)\,\mathrm{vol}(R_k) < \varepsilon \tag{21.1}$$
**直接推论**：若 $f \in C(R)$（闭超矩形 $R$ 上连续），由第 19 章定理 19.3（Heine-Borel）知 $R$ 紧致，故由多元 Heine-Cantor 定理知 $f$ 在 $R$ 上**一致连续**：对任意 $\varepsilon > 0$，存在 $\delta > 0$ 使得子矩形直径 $<\delta$ 时 $M_k - m_k < \frac{\varepsilon}{\mathrm{vol}(R)}$，从而 $U(f,P)-L(f,P) < \varepsilon$，因此**闭超矩形上任何连续函数必 Riemann 可积**！

> **从方盒子到弯曲区域：什么集合才能做重积分？**
> 在实际问题中，积分区域 $E \subset \mathbb{R}^n$ 往往是圆盘、三角形或椭球，而非方盒子。我们采用“装进大盒子 + 外部补零”的指示函数延拓法：

**定义 21.3（零内容集、零测集与一般有界集上的重积分）**
1. **零内容集（Set of Content Zero / Jordan 零测集）**：子集 $S \subset \mathbb{R}^n$ 称为零内容集，如果对任意 $\varepsilon > 0$，都存在**有限个**闭超矩形 $R_1, \dots, R_m$ 覆盖 $S$（即 $S \subseteq \bigcup_{j=1}^m R_j$）且总体积 $\sum_{j=1}^m \mathrm{vol}(R_j) < \varepsilon$。
2. **Lebesgue 零测集（Set of Measure Zero）**：若上述定义中的“有限个”放宽为“**可数个**”（$S \subseteq \bigcup_{j=1}^\infty R_j$ 且 $\sum_{j=1}^\infty \mathrm{vol}(R_j) < \varepsilon$），则称 $S$ 为零测集（第 33 章测度论的核心基石）。
   - 显然“零内容 $\implies$ 零测”，反之不成立（例如 $\mathbb{Q}\cap[0,1]$ 可数故零测，但任意有限个闭区间盖住它必盖住整个 $[0,1]$，总长 $\ge 1$，故非零内容）；但借助 Heine-Borel 紧致性容易证明：**任何紧致的零测集必然是零内容集**！
   - 特别地，任何低维连续函数图像 $\{(x_1,\dots,x_{n-1}, g(x_1,\dots,x_{n-1}))\}$（紧域上）或光滑超曲面边界在 $\mathbb{R}^n$ 中均为**零内容集**。
3. **一般有界集 $E \subset \mathbb{R}^n$ 上的重积分**：选取任意包含 $E$ 的闭超矩形 $R \supseteq E$，定义延拓函数 $\tilde{f}(\mathbf{x}) := f(\mathbf{x})\mathbf{1}_E(\mathbf{x})$（在 $E$ 外取 $0$）。若 $\tilde{f} \in \mathcal{R}(R)$，则称 $f$ 在 $E$ 上 Riemann 可积，并定义
   $$\int_E f(\mathbf{x})\,d\mathbf{x} := \int_R f(\mathbf{x})\mathbf{1}_E(\mathbf{x})\,d\mathbf{x}$$
   （容易验证该值与外接大矩形 $R$ 的选取无关）。
4. **Jordan 可测集**：称有界集 $E$ 为 **Jordan 可测的**，若常函数 $1$ 在 $E$ 上 Riemann 可积，此时定义其体积 $\mathrm{vol}(E) := \int_E 1\,d\mathbf{x}$。可以证明：**有界集 $E$ Jordan 可测 $\iff$ 其边界 $\partial E$ 是零内容集**！

> **经典判据（Lebesgue-Vitali 可积定理，陈述供参考，严格证法留待第 33 章）**：闭超矩形 $R$ 上的有界函数 $f$ Riemann 可积，当且仅当 $f$ 的不连续点集在 $\mathbb{R}^n$ 中是 Lebesgue 零测集。由此立得极其好用的日常推论：**若 $E$ 是有界 Jordan 可测集（边界 $\partial E$ 零内容），$f$ 在 $E$ 上有界且连续（甚至允许在某个零测子集上不连续），则 $f$ 在 $E$ 上必 Riemann 可积；并且修改 $f$ 在任意零内容集（如边界 $\partial E$）上的取值，重积分值丝毫不变！**

> ⚠️ **易错陷阱 1：有界集合未必能做 Riemann 重积分！**
> 回想第 19 章例题 19.2 的老熟人——单位开圆盘内的有理格点集 $S_3 = \{(x,y)\in\mathbb{Q}^2 : x^2+y^2 < 1\}$。它明明被关在 $[-1,1]^2$ 里（有界！），但我们已经证明过它的边界 $\partial S_3 = \bar{B}(\mathbf{0},1)$ 是整个实心闭圆盘（面积 $\pi > 0$，绝非零内容！）。于是对指示函数 $\mathbf{1}_{S_3}$，任何网格子矩形内部只要与圆盘相交就同时含有有理点与无理点，导致下和恒为 $0$、上和恒 $\ge \pi$，彻底不可 Riemann 积分！（要给 $S_3$ 赋面积 $0$，必须等到第 33 章的 Lebesgue 积分。）

---

### 4.2 累次积分与 Fubini-Tonelli 换序定理

定义好高维重积分后，直接用 Darboux 上下和去算显然不现实——我们必须把 $n$ 维重积分降维成一维**累次积分（Iterated Integrals）**来算。

**定理 21.1（Riemann 版 Fubini 定理）**
设 $A \subset \mathbb{R}^p$ 与 $B \subset \mathbb{R}^q$ 为闭超矩形，$R = A \times B \subset \mathbb{R}^{p+q}$，且 $f: A \times B \to \mathbb{R}$ 在 $R$ 上 Riemann 可积。对每个固定的 $\mathbf{x} \in A$，记切片函数 $f_{\mathbf{x}}(\mathbf{y}) := f(\mathbf{x}, \mathbf{y})$ 的下/上积分为
$$\underline{I}(\mathbf{x}) := \underline{\int_B} f(\mathbf{x}, \mathbf{y})\,d\mathbf{y}, \qquad \overline{I}(\mathbf{x}) := \overline{\int_B} f(\mathbf{x}, \mathbf{y})\,d\mathbf{y}$$
则 $\underline{I}$ 与 $\overline{I}$ 都在 $A$ 上 Riemann 可积，且
$$\int_{A\times B} f(\mathbf{x}, \mathbf{y})\,d(\mathbf{x}, \mathbf{y}) \;=\; \int_A \underline{I}(\mathbf{x})\,d\mathbf{x} \;=\; \int_A \overline{I}(\mathbf{x})\,d\mathbf{x} \tag{21.2}$$
特别地，若对每个 $\mathbf{x}\in A$（或除去零内容集外），切片 $f_{\mathbf{x}} \in \mathcal{R}(B)$（例如 $f \in C(A\times B)$），则对称地有：
$$\int_{A\times B} f(\mathbf{x}, \mathbf{y})\,d(\mathbf{x}, \mathbf{y}) \;=\; \int_A \left(\int_B f(\mathbf{x}, \mathbf{y})\,d\mathbf{y}\right) d\mathbf{x} \;=\; \int_B \left(\int_A f(\mathbf{x}, \mathbf{y})\,d\mathbf{x}\right) d\mathbf{y} \tag{21.3}$$

**【无跳步完整证明】**
任取 $A$ 的划分 $P_A$（子矩形记作 $\{A_i\}$）和 $B$ 的划分 $P_B$（子矩形记作 $\{B_j\}$），则 $P := P_A \times P_B$ 是 $R = A\times B$ 的一个划分，子矩形为 $A_i \times B_j$，且显然 $\mathrm{vol}(A_i\times B_j) = \mathrm{vol}(A_i)\,\mathrm{vol}(B_j)$。
1. **对固定 $\mathbf{x} \in A_i$ 做切片上下和夹逼**：
   记 $m_{ij} := \inf_{A_i\times B_j} f$、$M_{ij} := \sup_{A_i\times B_j} f$。当 $\mathbf{x}\in A_i$ 固定时，$\{\mathbf{x}\}\times B_j \subseteq A_i\times B_j$，由下/上确界单调性知：
   $$m_{ij} \;\le\; \inf_{\mathbf{y}\in B_j} f(\mathbf{x}, \mathbf{y}) \;\le\; \sup_{\mathbf{y}\in B_j} f(\mathbf{x}, \mathbf{y}) \;\le\; M_{ij}$$
   两边同乘 $\mathrm{vol}(B_j)$ 并对所有 $j$ 求和，注意到中间项恰是切片函数 $f_{\mathbf{x}}$ 在 $P_B$ 上的 Darboux 下和与上和：
   $$\sum_j m_{ij}\,\mathrm{vol}(B_j) \;\le\; L(f_{\mathbf{x}}, P_B) \;\le\; \underline{I}(\mathbf{x}) \;\le\; \overline{I}(\mathbf{x}) \;\le\; U(f_{\mathbf{x}}, P_B) \;\le\; \sum_j M_{ij}\,\mathrm{vol}(B_j)$$
2. **对 $\mathbf{x} \in A_i$ 取下确界与上确界，再按 $i$ 求和**：
   由于最左端与最右端均不依赖于 $\mathbf{x}\in A_i$，对 $\mathbf{x}\in A_i$ 分别取 $\inf$ 和 $\sup$ 得：
   $$\sum_j m_{ij}\,\mathrm{vol}(B_j) \;\le\; \inf_{\mathbf{x}\in A_i}\underline{I}(\mathbf{x}) \;\le\; \sup_{\mathbf{x}\in A_i}\underline{I}(\mathbf{x}) \;\le\; \sum_j M_{ij}\,\mathrm{vol}(B_j)$$
   对每个 $i$ 同乘 $\mathrm{vol}(A_i)$ 并对 $i$ 求和，立刻得到一串惊人的全链路不等式：
   $$L(f, P_A\times P_B) \;\le\; L(\underline{I}, P_A) \;\le\; \underline{\int_A}\underline{I} \;\le\; \overline{\int_A}\underline{I} \;\le\; U(\underline{I}, P_A) \;\le\; U(f, P_A\times P_B)$$
   把 $\underline{I}$ 换成 $\overline{I}$，整串不等式原封不动成立！
3. **利用 $f \in \mathcal{R}(A\times B)$ 收网夹逼**：
   因为 $f$ 在 $A\times B$ 上 Riemann 可积，对任意 $\varepsilon > 0$，存在划分 $P = P_A\times P_B$ 使 $U(f,P) - L(f,P) < \varepsilon$，且 $L(f,P) \le \int_{A\times B} f \le U(f,P)$。
   于是上面不等式链中 $U(\underline{I}, P_A) - L(\underline{I}, P_A) \le U(f,P)-L(f,P) < \varepsilon$，由 Darboux 准则（21.1）立刻证明 $\underline{I} \in \mathcal{R}(A)$ 且 $\left|\int_A \underline{I} - \int_{A\times B} f\right| < \varepsilon$。由 $\varepsilon > 0$ 的任意性得 $\int_A \underline{I} = \int_{A\times B} f$！同理 $\overline{I} \in \mathcal{R}(A)$ 且 $\int_A \overline{I} = \int_{A\times B} f$。
   当切片可积时 $\underline{I}(\mathbf{x}) = \overline{I}(\mathbf{x}) = \int_B f(\mathbf{x},\mathbf{y})\,d\mathbf{y}$，交换 $A, B$ 角色即得式（21.3）！$\blacksquare$

---

#### 从有界闭盒迈向无界空间与广义积分：Fubini-Tonelli 现代版

在分析与概率中，我们面对的绝大多数积分都定义在无界区域（如 $\mathbb{R}^n$）或带奇点的开区域（如 $(0,1]^2$）上。此时有界闭盒的 Fubini 定理不再自动生效，你必须紧握下面**两把绝对安全护盾**（其最一般测度论证明将在第 33 章 Lebesgue 积分中彻底完成，但我们在本章即可严格掌握其精确条件与实战用法）：

**定理 21.2（Fubini-Tonelli 换序定理——实用完整版）**
设 $E_1 \subseteq \mathbb{R}^p,\; E_2 \subseteq \mathbb{R}^q$ 为（允许无界的）区域，$f: E_1 \times E_2 \to \mathbb{R}$ 连续（或可测）：
1. **Tonelli 定理（非负护盾，无条件换序）**：若 $f(\mathbf{x},\mathbf{y}) \ge 0$ 处处成立，则**无需提前检查积分是否收敛**，下式永远成立（允许两边同时等于 $+\infty$）：
   $$\int_{E_1\times E_2} f(\mathbf{x},\mathbf{y})\,d(\mathbf{x},\mathbf{y}) \;=\; \int_{E_1}\!\left(\int_{E_2} f(\mathbf{x},\mathbf{y})\,d\mathbf{y}\right)d\mathbf{x} \;=\; \int_{E_2}\!\left(\int_{E_1} f(\mathbf{x},\mathbf{y})\,d\mathbf{x}\right)d\mathbf{y} \tag{21.4}$$
2. **Fubini 定理（绝对可积护盾）**：对任意可正可负的函数 $f$，若**绝对值重积分有限**——实战中往往先对非负函数 $|f|$ 应用 Tonelli 定理验证任意一个累次积分有限：
   $$\int_{E_1}\!\left(\int_{E_2} |f(\mathbf{x},\mathbf{y})|\,d\mathbf{y}\right)d\mathbf{x} < \infty \quad \text{或} \quad \int_{E_2}\!\left(\int_{E_1} |f(\mathbf{x},\mathbf{y})|\,d\mathbf{x}\right)d\mathbf{y} < \infty$$
   则 $f$ 在 $E_1\times E_2$ 上绝对可积，且两个累次积分均存在、有限，并严格相等（式 21.4 成立）！

> **黄金实战两步法（Tonelli + Fubini 联合拳）**：碰到带符号的广义重积分想换序时，**先套绝对值 $|f|\ge 0$ 用 Tonelli 算一遍任意顺序**；只要算出结果 $< \infty$，Fubini 就立刻发给“换序通行证”！

---

#### ⚠️ 经典翻车反例：撕掉绝对可积护盾，换序直接从 $+\frac{\pi}{4}$ 变成 $-\frac{\pi}{4}$！

考察 $(0, 1] \times (0, 1]$ 上的反对称函数
$$f(x, y) := \frac{x^2 - y^2}{(x^2 + y^2)^2}$$
它在 $(0,1]^2$ 内无穷次光滑，唯一奇点在原点 $(0,0)$。我们来无跳步手算它的两个累次积分：
1. **先对 $y$ 积分，再对 $x$ 积分**：
   注意到对固定 $x > 0$，关于 $y$ 求导恰好撞上商法则的奇迹：
   $$\frac{\partial}{\partial y}\!\left(\frac{y}{x^2 + y^2}\right) = \frac{1\cdot(x^2+y^2) - y\cdot 2y}{(x^2+y^2)^2} = \frac{x^2 - y^2}{(x^2+y^2)^2} = f(x, y)$$
   因此由微积分基本定理（第 08 章），对任意 $x \in (0, 1]$：
   $$\int_0^1 \frac{x^2 - y^2}{(x^2 + y^2)^2}\,dy = \left[\frac{y}{x^2 + y^2}\right]_{y=0}^{y=1} = \frac{1}{x^2 + 1} - 0 = \frac{1}{x^2 + 1}$$
   再对外层 $x \in (0, 1]$ 积分：
   $$\int_0^1 \left(\int_0^1 f(x,y)\,dy\right) dx = \int_0^1 \frac{1}{x^2 + 1}\,dx = \big[\arctan x\big]_0^1 = +\frac{\pi}{4}$$
2. **先对 $x$ 积分，再对 $y$ 积分**：
   观察到 $f(y, x) = \frac{y^2 - x^2}{(y^2+x^2)^2} = -f(x, y)$，只需把刚才推导里的 $x, y$ 名称互换并添个负号：
   $$\int_0^1 \left(\int_0^1 f(x,y)\,dx\right) dy = -\int_0^1 \left(\int_0^1 f(y,x)\,dx\right) dy = -\frac{\pi}{4}$$
   **两个累次积分都优雅收敛，却给出 $+\frac{\pi}{4} \neq -\frac{\pi}{4}$！**
3. **法医解剖死因（检查绝对可积性）**：
   对任意截断 $\varepsilon \in (0, 1)$，利用 $f$ 关于对角线 $y=x$ 的反对称性，把正方形 $[\varepsilon, 1]^2$ 沿 $y=x$ 切成两个对称三角形，取下三角 $T_\varepsilon = \{\varepsilon \le y \le x \le 1\}$（其上 $x^2-y^2 \ge 0$）：
   $$\begin{aligned}
   \iint_{[\varepsilon, 1]^2} |f(x, y)|\,dx\,dy &= 2 \int_\varepsilon^1 \left(\int_\varepsilon^x \frac{x^2-y^2}{(x^2+y^2)^2}\,dy\right) dx = 2\int_\varepsilon^1 \left[\frac{y}{x^2+y^2}\right]_{y=\varepsilon}^{y=x} dx \\
   &= 2\int_\varepsilon^1 \left(\frac{1}{2x} - \frac{\varepsilon}{x^2+\varepsilon^2}\right) dx = \Big[\ln x - 2\arctan\!\left(\frac{x}{\varepsilon}\right)\Big]_{x=\varepsilon}^{x=1} \\
   &= \ln\!\left(\frac{1}{\varepsilon}\right) - 2\arctan\!\left(\frac{1}{\varepsilon}\right) + \frac{\pi}{2} = \ln\!\left(\frac{1}{\varepsilon}\right) - \frac{\pi}{2} + 2\arctan\varepsilon
   \end{aligned}$$
   （最后一步用恒等式 $\arctan(1/\varepsilon) + \arctan\varepsilon = \frac{\pi}{2}$。）当 $\varepsilon \to 0^+$ 时，$\ln(1/\varepsilon) \to +\infty$，所以
   $$\iint_{(0,1]^2} |f(x, y)|\,dx\,dy = +\infty$$
   **Fubini 的绝对可积护盾彻底破碎！** 在原点附近，下三角藏着 $+\infty$ 体积，上三角藏着 $-\infty$ 体积，横切与竖切迫使正负无穷按不同节奏对冲，自然生出两个截然相反的有限值！

> 💡 **论文符号对照**
> 1. 体积微元常见等价写法：$\int_E f(\mathbf{x})\,d\mathbf{x} \equiv \int_E f(\mathbf{x})\,d^n x \equiv \int_E f\,dV \equiv \int_E f\,d\lambda_n$（测度论用 $\lambda_n$ 表示 $n$ 维 Lebesgue 测度）；
> 2. **算子前置写法**：物理与概率统计前沿论文中，经常把微分号写在**前面**，如 $\int_0^1 dx \int_0^x dy\, f(x, y)$。此时切记：**写在前面的 $dx$ 配最外层积分号，后面整块 $\int_0^x dy\,f(x,y)$ 都是它的被积函数**！这种写法的好处是“一眼对齐每个变量和它的上下限”，绝不会像传统写法那样把变量名与上下限隔开老远。

---

### 4.3 多元变量代换定理与雅可比行列式 $|\det\mathbf{J}_{\boldsymbol{\Phi}}|$

回忆第 20 章对 $C^1$-微分同胚的定义：设 $U, V \subseteq \mathbb{R}^n$ 是开集，映射 $\boldsymbol{\Phi}: U \to V$ 称为 **$C^1$-微分同胚（$C^1$-Diffeomorphism）**，如果 $\boldsymbol{\Phi}$ 是双射，且 $\boldsymbol{\Phi}$ 与其逆映射 $\boldsymbol{\Phi}^{-1}$ 均连续可微（由反函数定理，若 $\boldsymbol{\Phi} \in C^1(U)$ 为双射且在 $U$ 上处处满足 $\det\mathbf{J}_{\boldsymbol{\Phi}}(\mathbf{u}) \neq 0$，则 $\boldsymbol{\Phi}^{-1}$ 自动 $C^1$！）。

**定理 21.3（多元变量代换定理，Change of Variables Theorem）**
设 $U, V \subseteq \mathbb{R}^n$ 为开集，$\boldsymbol{\Phi}: U \to V$ 为 $C^1$-微分同胚（记 $\mathbf{x} = \boldsymbol{\Phi}(\mathbf{u})$），$\mathbf{J}_{\boldsymbol{\Phi}}(\mathbf{u}) = \left[\frac{\partial \Phi_i}{\partial u_j}(\mathbf{u})\right]_{n\times n}$ 为其雅可比矩阵。若 $f: V \to \mathbb{R}$ 在 $V$ 上可积（或 $f \ge 0$），则函数 $\mathbf{u} \mapsto f(\boldsymbol{\Phi}(\mathbf{u}))\,|\det\mathbf{J}_{\boldsymbol{\Phi}}(\mathbf{u})|$ 在 $U$ 上可积，且
$$\int_V f(\mathbf{x})\,d\mathbf{x} \;=\; \int_U f(\boldsymbol{\Phi}(\mathbf{u}))\,|\det\mathbf{J}_{\boldsymbol{\Phi}}(\mathbf{u})|\,d\mathbf{u} \tag{21.5}$$
**零测边界放宽版（实战最常用）**：若存在零测闭子集 $Z_U \subset \overline{U}$ 与 $Z_V \subset \overline{V}$ 使得 $\boldsymbol{\Phi}$ 在除去零测集后的开集 $U\setminus Z_U \to V\setminus Z_V$ 上是 $C^1$-微分同胚（例如极坐标在 $r=0$ 退化、在 $\theta=0$ 射线切开），式（21.5）依然完全成立！

#### 长公式（21.5）符号解剖表

| 符号 | 维度 / 类型 | 精确含义 |
| :--- | :--- | :--- |
| $\mathbf{x} = \boldsymbol{\Phi}(\mathbf{u})$ | $\mathbb{R}^n \to \mathbb{R}^n$ | 从**新坐标** $\mathbf{u}\in U$ 映到**旧坐标** $\mathbf{x}\in V$ 的 $C^1$-微分同胚 |
| $\mathbf{J}_{\boldsymbol{\Phi}}(\mathbf{u}) = \frac{\partial\mathbf{x}}{\partial\mathbf{u}}$ | $n\times n$ 矩阵 | 第 $(i,j)$ 元为 $\frac{\partial x_i}{\partial u_j}$（**旧坐标对新坐标求偏导**！） |
| $|\det\mathbf{J}_{\boldsymbol{\Phi}}(\mathbf{u})|$ | 非负标量 | 局部微元体积放大倍率，必须取**绝对值**以保持无向体积非负 |
| $d\mathbf{x} = |\det\mathbf{J}_{\boldsymbol{\Phi}}(\mathbf{u})|\,d\mathbf{u}$ | 体积微元换算 | 记忆口诀：旧体积微元 $=$ 雅可比绝对值 $\times$ 新体积微元 |

---

#### 严格证明脉络（三步打通：初等矩阵 $\to$ 局部 Fréchet 夹逼 $\to$ 极限收网）

很多教材把定理 21.3 当黑盒一笔带过，但我们手握第 12 章初等矩阵、第 13 章行列式乘积与第 20 章 Fréchet 微分，完全可以把它的底层逻辑**无跳步地拆解到纤毫毕现**：

**第一步：先严格证明任意可逆仿射变换 $\mathbf{T}(\mathbf{u}) = \mathbf{A}\mathbf{u} + \mathbf{c}$（$\det\mathbf{A}\neq 0$）**
先看平移 $\mathbf{u}\mapsto \mathbf{u}+\mathbf{c}$：每个超矩形平移后边长不变，体积不变，故 $\mathrm{vol}(E+\mathbf{c})=\mathrm{vol}(E)$。
再看可逆线性变换 $\mathbf{A}\in GL(n,\mathbb{R})$。由**第 12 章定理 12.1**，任何可逆矩阵均可写成有限个**三类初等矩阵**的乘积 $\mathbf{A} = \mathbf{E}_1 \mathbf{E}_2 \cdots \mathbf{E}_k$。只需对每一类初等矩阵验证：对任何可积（或紧支集连续）函数 $g$，均有 $\int_{\mathbb{R}^n} g(\mathbf{x})\,d\mathbf{x} = |\det\mathbf{E}|\int_{\mathbb{R}^n} g(\mathbf{E}\mathbf{u})\,d\mathbf{u}$：
1. **类型 I（第 $i$ 行乘非零常数 $c \neq 0$，$\det\mathbf{E}=c$）**：固定其余 $n-1$ 个变量，由 Fubini 定理先对第 $i$ 维做一维换元 $x_i = c u_i$：
   - 若 $c > 0$，$\int_{-\infty}^\infty g(\dots, x_i, \dots)\,dx_i = c\int_{-\infty}^\infty g(\dots, c u_i, \dots)\,du_i$；
   - 若 $c < 0$，上下限从 $(-\infty,+\infty)$ 翻成 $(+\infty,-\infty)$，翻回来恰好抵消 $c$ 的负号，变成 $(-c)\int_{-\infty}^\infty g(\dots, c u_i, \dots)\,du_i = |c|\int_{-\infty}^\infty g(\dots, c u_i, \dots)\,du_i$！
   两种符号统一给出因子 $|c| = |\det\mathbf{E}|$！
2. **类型 II（交换第 $i, j$ 两行，$\det\mathbf{E}=-1$）**：仅交换两个坐标变量名，由 Fubini 定理积次序可换，积分值不变，因子恰好为 $1 = |-1| = |\det\mathbf{E}|$！
3. **类型 III（第 $j$ 行的 $\alpha$ 倍加到第 $i$ 行，$x_i = u_i + \alpha u_j$，$i\neq j$，$\det\mathbf{E}=1$）**：由 Fubini 定理把第 $i$ 维放最内层，此时 $u_j$ 被当成**常数**！一维平移换元 $x_i = u_i + \alpha u_j$ 保持 $\int_{-\infty}^\infty$ 积分值完全不变，因子恰好为 $1 = |\det\mathbf{E}|$！

把 $k$ 个初等矩阵逐次复合，并调用**第 13 章行列式乘积法则** $|\det\mathbf{E}_1|\cdots|\det\mathbf{E}_k| = |\det(\mathbf{E}_1\cdots\mathbf{E}_k)| = |\det\mathbf{A}|$，立得对**任意可逆仿射映射** $\mathbf{T}(\mathbf{u})=\mathbf{A}\mathbf{u}+\mathbf{c}$ 与任意可测集 $S$：
$$\mathrm{vol}(\mathbf{A}S + \mathbf{c}) \;=\; |\det\mathbf{A}|\,\mathrm{vol}(S), \qquad \int_{\mathbf{T}(U)} f(\mathbf{x})\,d\mathbf{x} \;=\; |\det\mathbf{A}|\int_U f(\mathbf{A}\mathbf{u}+\mathbf{c})\,d\mathbf{u} \tag{21.6}$$

**第二步：一般非线性 $C^1$-微分同胚 $\boldsymbol{\Phi}$ 的局部立方体夹逼定理**
取任意紧集 $K \subset U$，把 $K$ 拆分成极小的闭立方体网格 $\{Q_k\}$，每个小立方体 $Q_k$ 中心为 $\mathbf{u}_k$、边长为 $h$（即 $Q_k = \{\mathbf{u} : \|\mathbf{u}-\mathbf{u}_k\|_\infty \le h/2\}$）。
记中心处的线性化雅可比矩阵 $\mathbf{A}_k := \mathbf{J}_{\boldsymbol{\Phi}}(\mathbf{u}_k)$（因 $\boldsymbol{\Phi}$ 是微分同胚，$\mathbf{A}_k$ 可逆）。定义“去掉线性变形后的纯非线性残差映射”：
$$\boldsymbol{\Psi}_k(\mathbf{u}) := \mathbf{A}_k^{-1}\big(\boldsymbol{\Phi}(\mathbf{u}) - \boldsymbol{\Phi}(\mathbf{u}_k)\big)$$
直接求它的雅可比矩阵：$\mathbf{J}_{\boldsymbol{\Psi}_k}(\mathbf{u}) = \mathbf{A}_k^{-1}\mathbf{J}_{\boldsymbol{\Phi}}(\mathbf{u})$，特别在中心处 $\mathbf{J}_{\boldsymbol{\Psi}_k}(\mathbf{u}_k) = \mathbf{I}_n$！
现在对差值函数 $\mathbf{r}_k(\mathbf{u}) := \boldsymbol{\Psi}_k(\mathbf{u}) - (\mathbf{u} - \mathbf{u}_k)$ 应用**第 20 章多元中值不等式**（换成无穷算子范数 $\|\cdot\|_{\infty\to\infty}$）：
$$\|\mathbf{r}_k(\mathbf{u})\|_\infty \;\le\; \left(\sup_{\mathbf{w}\in Q_k}\left\|\mathbf{A}_k^{-1}\mathbf{J}_{\boldsymbol{\Phi}}(\mathbf{w}) - \mathbf{I}_n\right\|_{\infty\to\infty}\right)\cdot \|\mathbf{u} - \mathbf{u}_k\|_\infty$$
由于 $\mathbf{J}_{\boldsymbol{\Phi}}$ 与 $\mathbf{J}_{\boldsymbol{\Phi}}^{-1}$ 在紧集 $K$ 上连续，由第 19 章多元 Heine-Cantor 定理它们在 $K$ 上**一致连续**！因此存在仅依赖网格边长 $h$ 的统一小量 $\varepsilon_h \to 0$（当 $h\to 0$），使得对所有小立方体 $Q_k$ 与所有 $\mathbf{u}\in Q_k$ 都有
$$\|\boldsymbol{\Psi}_k(\mathbf{u}) - (\mathbf{u}-\mathbf{u}_k)\|_\infty \;\le\; \varepsilon_h\cdot \frac{h}{2}$$
这句不等式的几何威力惊人：
- **外包络（上界）**：对任意 $\mathbf{u}\in Q_k$，$\|\boldsymbol{\Psi}_k(\mathbf{u})\|_\infty \le \|\mathbf{u}-\mathbf{u}_k\|_\infty + \varepsilon_h\frac{h}{2} \le (1+\varepsilon_h)\frac{h}{2}$！也就是说，像集 $\boldsymbol{\Psi}_k(Q_k)$ 完全被装进以原点为中心、边长 $(1+\varepsilon_h)h$ 的大立方体里！
- **内包络（下界）**：对 $\boldsymbol{\Phi}^{-1}$ 在 $\boldsymbol{\Phi}(Q_k)$ 上做完全对称的估计（或由拓扑度/边界距离），$\boldsymbol{\Psi}_k(Q_k)$ 必然完全包住边长 $(1-\varepsilon_h)h$ 的同心小立方体！

两边左乘可逆线性变换 $\mathbf{A}_k$ 并平移 $\boldsymbol{\Phi}(\mathbf{u}_k)$，立刻把真实弯曲像 $\boldsymbol{\Phi}(Q_k)$ 夹在两个平行多面体之间，调用第一步的式（21.6）得：
$$(1-\varepsilon_h)^n\,|\det\mathbf{J}_{\boldsymbol{\Phi}}(\mathbf{u}_k)|\,\mathrm{vol}(Q_k) \;\le\; \mathrm{vol}\big(\boldsymbol{\Phi}(Q_k)\big) \;\le\; (1+\varepsilon_h)^n\,|\det\mathbf{J}_{\boldsymbol{\Phi}}(\mathbf{u}_k)|\,\mathrm{vol}(Q_k) \tag{21.7}$$

**第三步：对全部网格求和并令 $h \to 0$ 收网**
对非负连续函数 $f$（一般可积函数拆为正负部 $f = f^+ - f^-$），在每个小像块 $\boldsymbol{\Phi}(Q_k)$ 上取最大/最小值 $M_k, m_k$，将式（21.7）两边同乘 $m_k$ 或 $M_k$ 并对所有 $k$ 求和。当网格尺度 $h\to 0$ 时：
- $(1\pm\varepsilon_h)^n \to 1$；
- 由 $f\circ\boldsymbol{\Phi}$ 与 $|\det\mathbf{J}_{\boldsymbol{\Phi}}|$ 的一致连续性，上下黎曼和共同夹逼收敛至 $\int_K f(\boldsymbol{\Phi}(\mathbf{u}))|\det\mathbf{J}_{\boldsymbol{\Phi}}(\mathbf{u})|\,d\mathbf{u}$；
- 左侧各块求和（互不相交，因为 $\boldsymbol{\Phi}$ 是单射！）精确等于 $\int_{\boldsymbol{\Phi}(K)} f(\mathbf{x})\,d\mathbf{x}$！
最后用递增紧集 $K_m \uparrow U$ 逼近整个开集 $U$，即完成全定理的核心逻辑闭环！$\blacksquare$

---

#### ⚠️ 多元变量代换三大经典易错陷阱

1. **陷阱 1（忘加绝对值）**：一维微积分常写 $\int_0^1 x\,dx$ 令 $x = 1 - u$ 得 $\int_1^0 (1-u)(-du) = +\int_0^1 (1-u)\,du$，这里负号用来反转定向区间 $[1,0]\to[0,1]$。但在**重积分**中，集合 $U=[0,1]^2$ 没有“正负方向”，若对 $x = 1-u,\; y = v$ 算出 $\det\mathbf{J} = -1$ 却忘了取绝对值，就会算出正函数的面积为负！
2. **陷阱 2（漏检单射性导致重复积分）**：定理 21.3 要求 $\boldsymbol{\Phi}$ 是**单射**（至多在零测边界上重叠）。例如平面极坐标 $\Phi(r,\theta)=(r\cos\theta, r\sin\theta)$ 在 $r>0$ 处处有 $\det\mathbf{J}=r>0$，但如果粗心把角度上限写成 $\theta\in[0,4\pi]$，映射把圆盘包了两圈，积分值直接翻倍！
3. **陷阱 3（雅可比求反了：$\frac{\partial\mathbf{x}}{\partial\mathbf{u}}$ vs $\frac{\partial\mathbf{u}}{\partial\mathbf{x}}$）**：公式（21.5）里乘的是**旧变量 $\mathbf{x}$ 对新变量 $\mathbf{u}$ 求导**的行列式 $|\det\frac{\partial\mathbf{x}}{\partial\mathbf{u}}|$。实战中常常顺手写出的是“新变量用旧变量表示”（比如例题 21.2 的 $u = xy,\; v = y/x$），此时不必费力反解 $\mathbf{x}(\mathbf{u})$ 再求导，直接利用**第 20 章反函数定理**：
   $$\left|\det\frac{\partial\mathbf{x}}{\partial\mathbf{u}}\right| \;=\; \left|\det\frac{\partial\mathbf{u}}{\partial\mathbf{x}}\right|^{-1} \tag{21.8}$$
   一秒倒数出结果！

---

### 4.4 极坐标、球坐标与 $n$ 维超球坐标（正式闭环 Ch 19 高维球体积！）

现在我们用定理 21.3 打造高维分析最锋利的坐标系武器，并彻底兑现在第 19 章许下的承诺——严格证明 $d$ 维单位球体积公式！

#### 1. 低维三大主力坐标系（必背且秒推）
- **2D 极坐标（Polar Coordinates）**：$x = r\cos\theta,\; y = r\sin\theta$（$r>0,\; \theta\in(0,2\pi)$）：
  $$\det\mathbf{J} = \det\begin{bmatrix}\cos\theta & -r\sin\theta \\ \sin\theta & r\cos\theta\end{bmatrix} = r(\cos^2\theta+\sin^2\theta) = r \;\implies\; dx\,dy = r\,dr\,d\theta$$
- **3D 柱坐标（Cylindrical Coordinates）**：$x = r\cos\theta,\; y = r\sin\theta,\; z = z$，雅可比为分块对角阵，立得 $dx\,dy\,dz = r\,dr\,d\theta\,dz$。
- **3D 球坐标（Spherical Coordinates）**：记极角（与 $z$ 轴夹角）$\varphi\in(0,\pi)$、方位角 $\theta\in(0,2\pi)$，
  $$x = r\sin\varphi\cos\theta,\qquad y = r\sin\varphi\sin\theta,\qquad z = r\cos\varphi$$
  直接按第 3 行展开 $3\times 3$ 行列式：
  $$\begin{aligned}
  \det\mathbf{J} &= \det\begin{bmatrix}
  \sin\varphi\cos\theta & r\cos\varphi\cos\theta & -r\sin\varphi\sin\theta \\
  \sin\varphi\sin\theta & r\cos\varphi\sin\theta & r\sin\varphi\cos\theta \\
  \cos\varphi & -r\sin\varphi & 0
  \end{bmatrix} \\
  &= \cos\varphi\big(r^2\cos\varphi\sin\varphi\cos^2\theta + r^2\cos\varphi\sin\varphi\sin^2\theta\big) + r\sin\varphi\big(r\sin^2\varphi\cos^2\theta + r\sin^2\varphi\sin^2\theta\big) \\
  &= r^2\sin\varphi(\cos^2\varphi + \sin^2\varphi) = r^2\sin\varphi
  \end{aligned}$$
  因为 $\varphi\in(0,\pi)$ 时 $\sin\varphi > 0$，故 $dx\,dy\,dz = r^2\sin\varphi\,dr\,d\varphi\,d\theta$！

---

#### 2. $n$ 维超球坐标及其雅可比行列式（复合映射归纳无跳步神证！）

对任意维度 $n \ge 2$，定义**$n$ 维超球坐标（$n$-Dimensional Hyperspherical Coordinates）**映射 $\boldsymbol{\Phi}_n: (0,\infty) \times (0,\pi)^{n-2} \times (0,2\pi) \to \mathbb{R}^n$：
$$\begin{aligned}
x_1 &= r\cos\phi_1 \\
x_2 &= r\sin\phi_1\cos\phi_2 \\
x_3 &= r\sin\phi_1\sin\phi_2\cos\phi_3 \\
&\;\;\vdots \\
x_{n-1} &= r\sin\phi_1\sin\phi_2\cdots\sin\phi_{n-2}\cos\phi_{n-1} \\
x_n &= r\sin\phi_1\sin\phi_2\cdots\sin\phi_{n-2}\sin\phi_{n-1}
\end{aligned} \tag{21.9}$$
容易逐项倒推检验 $x_1^2 + x_2^2 + \cdots + x_n^2 = r^2$（从最后两项合并 $x_{n-1}^2+x_n^2 = r^2\sin^2\phi_1\cdots\sin^2\phi_{n-2}$ 一路向上多米诺骨牌式坍缩为 $r^2$！），且在去掉半超平面 $\{x_{n-1}\ge 0, x_n = 0\}$（零测集！）后是严格的 $C^1$-微分同胚。

**定理 21.4（$n$ 维超球坐标雅可比公式）**
对任意整数 $n \ge 2$，超球坐标映射 $\boldsymbol{\Phi}_n$ 的雅可比行列式绝对值为：
$$\left|\det \mathbf{J}_{\boldsymbol{\Phi}_n}(r, \phi_1, \dots, \phi_{n-1})\right| \;=\; r^{n-1}\,\prod_{k=1}^{n-2} (\sin\phi_k)^{n-1-k} \;=\; r^{n-1}\sin^{n-2}\phi_1\,\sin^{n-3}\phi_2\cdots\sin\phi_{n-2} \tag{21.10}$$
（约定 $n=2$ 时空乘积为 $1$，即 $r$。）

**【无跳步复合映射归纳证明——拒绝暴力展开 $n\times n$ 行列式！】**
对维度 $n$ 施用数学归纳法：
- **奠基（$n=2$）**：即 2D 极坐标，$|\det\mathbf{J}_{\boldsymbol{\Phi}_2}| = r = r^{2-1}\cdot 1$，成立！
- **归纳假设**：设公式（21.10）对 $n-1$ 维（$n \ge 3$）成立。
- **归纳递推（从 $n-1$ 维跃升到 $n$ 维）**：
  仔细观察式（21.9）的递归结构——令中间径向变量 $\rho := r\sin\phi_1 > 0$，则整个 $n$ 维映射 $\boldsymbol{\Phi}_n$ 恰好可以拆成**两步分块映射的复合** $\boldsymbol{\Phi}_n = \boldsymbol{\Psi}_2 \circ \boldsymbol{\Psi}_1$：
  1. **第一步 $\boldsymbol{\Psi}_1$**：$(r, \phi_1, \phi_2, \dots, \phi_{n-1}) \;\longmapsto\; (x_1, \rho, \phi_2, \dots, \phi_{n-1})$，其中 $x_1 = r\cos\phi_1,\; \rho = r\sin\phi_1$，其余 $n-2$ 个角度完全不动！
     它的雅可比矩阵是一个**分块对角阵**：左上角是 2D 极坐标雅可比（行列式为 $r$），右下角是单位阵 $\mathbf{I}_{n-2}$！由第 13 章分块行列式：
     $$|\det\mathbf{J}_{\boldsymbol{\Psi}_1}| = r \cdot \det(\mathbf{I}_{n-2}) = r$$
  2. **第二步 $\boldsymbol{\Psi}_2$**：$(x_1, \rho, \phi_2, \dots, \phi_{n-1}) \;\longmapsto\; (x_1, x_2, \dots, x_n)$，其中第 1 个坐标 $x_1$ 完全不动，后 $n-1$ 个坐标 $(x_2,\dots,x_n)$ **一字不差正是 $(\rho, \phi_2, \dots, \phi_{n-1})$ 的 $(n-1)$ 维超球坐标 $\boldsymbol{\Phi}_{n-1}$**！
     它的雅可比矩阵也是**分块对角阵**：左上角是 $[1]$，右下角是 $\mathbf{J}_{\boldsymbol{\Phi}_{n-1}}(\rho, \phi_2, \dots, \phi_{n-1})$！由归纳假设：
     $$|\det\mathbf{J}_{\boldsymbol{\Psi}_2}| = 1 \cdot \rho^{n-2}\prod_{j=1}^{n-3}(\sin\phi_{j+1})^{(n-1)-1-j} = \rho^{n-2}\prod_{k=2}^{n-2}(\sin\phi_k)^{n-1-k}$$
     （令索引 $k = j+1$。）
  3. **联手收网**：调用**第 20 章多元链式法则**与**第 13 章行列式乘积法则**，并代回 $\rho = r\sin\phi_1$：
     $$\begin{aligned}
     |\det\mathbf{J}_{\boldsymbol{\Phi}_n}| &= |\det\mathbf{J}_{\boldsymbol{\Psi}_2}|\cdot|\det\mathbf{J}_{\boldsymbol{\Psi}_1}| \\
     &= \Big((r\sin\phi_1)^{n-2}\prod_{k=2}^{n-2}(\sin\phi_k)^{n-1-k}\Big)\cdot r \\
     &= r^{n-1}\,(\sin\phi_1)^{n-2}\prod_{k=2}^{n-2}(\sin\phi_k)^{n-1-k} = r^{n-1}\prod_{k=1}^{n-2}(\sin\phi_k)^{n-1-k}
     \end{aligned}$$
  三行收工，滴水不漏！$\blacksquare$

---

#### 3. 正式严格闭环第 19 章伏笔：高维球面积与球体积公式双路证明！

**推论 21.5（径向积分分离公式与 $n$ 维球体积/球面积精确闭式）**
对任意径向非负（或可积）函数 $g(\|\mathbf{x}\|_2)$，应用定理 21.3、定理 21.4 与 Tonelli 定理，径向变量 $r$ 与所有角度变量完全分离：
$$\int_{\mathbb{R}^n} g(\|\mathbf{x}\|_2)\,d\mathbf{x} \;=\; S_{n-1}(1)\int_0^\infty g(r)\,r^{n-1}\,dr \tag{21.11}$$
其中单位超球面 $S^{n-1} = \{\mathbf{x}\in\mathbb{R}^n : \|\mathbf{x}\|_2 = 1\}$ 的 $(n-1)$ 维表面积 $S_{n-1}(1)$ 与半径 $R$ 的 $n$ 维实心球体积 $V_n(R)$ 严格等于：
$$S_{n-1}(1) \;=\; \frac{2\pi^{n/2}}{\Gamma(n/2)}, \qquad V_n(R) \;=\; \frac{S_{n-1}(1)}{n}\,R^n \;=\; \frac{\pi^{n/2}}{\Gamma(n/2+1)}\,R^n \tag{21.12}$$

**【双路严格闭环证明】**
- **路线 A（直接计算超球角向积分——Beta-Gamma 望远镜裂项相消！）**：
  由式（21.10）和 Tonelli 定理，所有角向积分完全分离：
  $$S_{n-1}(1) = \left(\int_0^{2\pi} d\phi_{n-1}\right)\prod_{k=1}^{n-2}\int_0^\pi (\sin\phi_k)^{n-1-k}\,d\phi_k = 2\pi \prod_{m=1}^{n-2} \int_0^\pi \sin^m\phi\,d\phi$$
  （令倒序指标 $m = n-1-k$ 从 $1$ 跑到 $n-2$。）回忆第 09 章 Beta 函数的三角表示 $B(p,q) = 2\int_0^{\pi/2}\sin^{2p-1}\phi\cos^{2q-1}\phi\,d\phi$ 与对称性 $\int_0^\pi \sin^m\phi\,d\phi = 2\int_0^{\pi/2}\sin^m\phi\,d\phi$，取 $2p-1 = m \implies p=\frac{m+1}{2}$、$2q-1=0 \implies q=\frac{1}{2}$：
  $$\int_0^\pi \sin^m\phi\,d\phi = B\!\left(\frac{m+1}{2},\,\frac{1}{2}\right) = \frac{\Gamma\!\left(\frac{m+1}{2}\right)\Gamma\!\left(\frac{1}{2}\right)}{\Gamma\!\left(\frac{m+2}{2}\right)} = \sqrt{\pi}\,\frac{\Gamma\!\left(\frac{m+1}{2}\right)}{\Gamma\!\left(\frac{m+2}{2}\right)}$$
  把 $m = 1, 2, \dots, n-2$ 全部连乘，奇迹般的**望远镜裂项相消**（分子分母斜向抵消！）立刻爆发：
  $$S_{n-1}(1) = 2\pi\cdot \pi^{\frac{n-2}{2}}\cdot\frac{\Gamma(1)}{\cancel{\Gamma(3/2)}}\cdot\frac{\cancel{\Gamma(3/2)}}{\cancel{\Gamma(2)}}\cdot\frac{\cancel{\Gamma(2)}}{\cancel{\Gamma(5/2)}}\cdots\frac{\cancel{\Gamma((n-1)/2)}}{\Gamma(n/2)} = \frac{2\pi^{n/2}\,\Gamma(1)}{\Gamma(n/2)} = \frac{2\pi^{n/2}}{\Gamma(n/2)}$$
  最后对实心球 $B(\mathbf{0}, R)$ 取 $g(r) = \mathbf{1}_{[0, R]}(r)$，利用 $\Gamma(z+1)=z\Gamma(z)$：
  $$V_n(R) = S_{n-1}(1)\int_0^R r^{n-1}\,dr = \frac{2\pi^{n/2}}{\Gamma(n/2)}\cdot\frac{R^n}{n} = \frac{\pi^{n/2}}{\frac{n}{2}\Gamma(n/2)}\,R^n = \frac{\pi^{n/2}}{\Gamma(n/2+1)}\,R^n$$
- **路线 B（高斯积分双算法——正式严格补全第 19 章的巧妙推导）**：
  对非负函数 $e^{-\|\mathbf{x}\|_2^2}$ 在 $\mathbb{R}^n$ 上做重积分：
  1. **笛卡尔坐标 + Tonelli**：$\int_{\mathbb{R}^n} e^{-\sum_{i=1}^n x_i^2}\,d\mathbf{x} = \prod_{i=1}^n\int_{-\infty}^\infty e^{-x_i^2}\,dx_i = (\sqrt{\pi})^n = \pi^{n/2}$；
  2. **超球坐标 + 式（21.11）**：令 $t = r^2$（$dr = \frac{1}{2}t^{-1/2}dt$），
     $$\int_{\mathbb{R}^n} e^{-\|\mathbf{x}\|_2^2}\,d\mathbf{x} = S_{n-1}(1)\int_0^\infty e^{-r^2}r^{n-1}\,dr = S_{n-1}(1)\cdot\frac{1}{2}\int_0^\infty t^{\frac{n}{2}-1}e^{-t}\,dt = \frac{1}{2}S_{n-1}(1)\,\Gamma\!\left(\frac{n}{2}\right)$$
  令两者相等，一步解出 $S_{n-1}(1) = \frac{2\pi^{n/2}}{\Gamma(n/2)}$！两条独立证明路线严丝合缝，第 19 章的高维球体积悬念至此 100% 彻底闭环！$\blacksquare$

---

### 4.5 高斯积分完整体系（从 1D Poisson 绝技到一般 $n$ 维二次型与矩公式）

第 09 章我们用纯一维 Leibniz 求导法证明过一维高斯积分 $\sqrt{\pi}$。现在有了重积分与极坐标，我们不仅能给出它最传奇的二维极坐标严格证明，更能一路横扫一般 $n$ 维耦合高斯积分！

#### 1. 一维高斯积分的极坐标严格证法（杜绝“无界域直接换元”漏洞）

**定理 21.6（一维高斯积分——Poisson 极坐标截断严格证法）**
$$\int_{-\infty}^\infty e^{-x^2}\,dx = \sqrt{\pi} \tag{21.13}$$

**【无漏洞严格证明】**
记截断积分 $I_R := \int_{-R}^R e^{-x^2}\,dx$（$R > 0$）。因为 $e^{-x^2} > 0$ 且当 $|x|\ge 1$ 时 $e^{-x^2}\le e^{-|x|}$，可知极限 $I := \lim_{R\to\infty} I_R \in (0,\infty)$ 存在有限。
很多速成教程直接写 $I^2 = \iint_{\mathbb{R}^2} e^{-(x^2+y^2)}dx\,dy = \int_0^{2\pi}\int_0^\infty e^{-r^2}r\,dr\,d\theta$，但这里隐含了把有界域变量代换推广到无界域的合法性问题。我们可以用**有界圆盘夹逼正方形**彻底封死漏洞！
记以原点为中心、半径为 $a$ 的闭圆盘 $D_a := \{(x,y): x^2+y^2 \le a^2\}$。对任意 $R > 0$，正方形 $[-R, R]^2$ 严格夹在两个同心圆盘之间：
$$D_R \;\subset\; [-R, R]^2 \;\subset\; D_{\sqrt{2}R}$$
（因为 $|x|\le R,\; |y|\le R \implies x^2+y^2 \le 2R^2$。）由于被积函数 $e^{-(x^2+y^2)} > 0$ 恒正，重积分保单调性：
$$\iint_{D_R} e^{-(x^2+y^2)}\,dx\,dy \;\le\; \iint_{[-R, R]^2} e^{-(x^2+y^2)}\,dx\,dy \;\le\; \iint_{D_{\sqrt{2}R}} e^{-(x^2+y^2)}\,dx\,dy$$
- 中间项由有界矩形 Fubini 定理（定理 21.1）直接分离为 $I_R^2$；
- 左右两项在**有界圆盘**上合法套用极坐标变量代换（定理 21.3）：
  $$\iint_{D_a} e^{-(x^2+y^2)}\,dx\,dy = \int_0^{2\pi} d\theta \int_0^a e^{-r^2} r\,dr = 2\pi\left[-\frac{1}{2}e^{-r^2}\right]_0^a = \pi(1 - e^{-a^2})$$
于是得到对一切 $R > 0$ 严格成立的夹逼不等式：
$$\pi(1 - e^{-R^2}) \;\le\; I_R^2 \;\le\; \pi(1 - e^{-2R^2})$$
令 $R \to \infty$，左右两端同时收敛于 $\pi$，由夹逼定理得 $I^2 = \pi$。又因 $I > 0$，故 $I = \sqrt{\pi}$！$\blacksquare$

> **顺手附赠：极坐标 4 行秒证 Beta-Gamma 桥梁（对比第 09 章纯一维证法）**
> 对任意 $\alpha, \beta > 0$，在 $\Gamma(\alpha) = \int_0^\infty t^{\alpha-1}e^{-t}\,dt$ 中作一维换元 $t = u^2$（$dt = 2u\,du$）得 $\Gamma(\alpha) = 2\int_0^\infty u^{2\alpha-1}e^{-u^2}\,du$。由 Tonelli 定理（非负！）乘以 $\Gamma(\beta)$ 并对第一象限切换极坐标 $u=r\cos\theta,\; v=r\sin\theta$（$r\in(0,\infty),\;\theta\in(0,\pi/2)$）：
> $$\begin{aligned}
> \Gamma(\alpha)\Gamma(\beta) &= 4\int_0^\infty\!\int_0^\infty u^{2\alpha-1}v^{2\beta-1}e^{-(u^2+v^2)}\,du\,dv \\
> &= 4\int_0^{\pi/2}\!\int_0^\infty (r\cos\theta)^{2\alpha-1}(r\sin\theta)^{2\beta-1}e^{-r^2}\,r\,dr\,d\theta \\
> &= \underbrace{\left(2\int_0^\infty r^{2(\alpha+\beta)-1}e^{-r^2}\,dr\right)}_{\Gamma(\alpha+\beta)}\cdot \underbrace{\left(2\int_0^{\pi/2} (\cos\theta)^{2\alpha-1}(\sin\theta)^{2\beta-1}\,d\theta\right)}_{B(\alpha,\,\beta)}
> \end{aligned}$$
> 两边同除 $\Gamma(\alpha+\beta)$，瞬间得到 $B(\alpha,\beta) = \frac{\Gamma(\alpha)\Gamma(\beta)}{\Gamma(\alpha+\beta)}$！优雅得令人窒息！

**缩放与配方推论（一维通用公式）**：对任意 $a > 0,\; b \in \mathbb{R}$，配方 $-ax^2+bx = -a\!\left(x-\frac{b}{2a}\right)^2 + \frac{b^2}{4a}$，令 $y = \sqrt{a}(x - \frac{b}{2a})$ 立得：
$$\int_{-\infty}^\infty e^{-ax^2 + bx}\,dx \;=\; \sqrt{\frac{\pi}{a}}\,\exp\!\left(\frac{b^2}{4a}\right) \tag{21.14}$$
特别取 $a = \frac{1}{2},\; b = 0$ 得概率标准形式 $\int_{-\infty}^\infty e^{-x^2/2}\,dx = \sqrt{2\pi}$。

---

#### 2. 齐次多元高斯积分（谱分解 + Cholesky 双路严证）

**定理 21.7（齐次多元高斯积分公式）**
设 $\mathbf{A} \in \mathbb{S}_{++}^n$ 为 $n\times n$ **实对称正定矩阵**，则
$$Z(\mathbf{A}) \;:=\; \int_{\mathbb{R}^n} \exp\!\left(-\frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{x}\right)d\mathbf{x} \;=\; \sqrt{\frac{(2\pi)^n}{\det\mathbf{A}}} \;=\; (2\pi)^{n/2}(\det\mathbf{A})^{-1/2} \tag{21.15}$$

**【双路无跳步严格证明】**
- **证法 1（第 16 章谱分解正交化 + 主轴缩放）**：
  因为 $\mathbf{A} \in \mathbb{S}_{++}^n$，由第 16 章谱定理，存在正交矩阵 $\mathbf{Q} \in O(n)$（$\mathbf{Q}^\top\mathbf{Q}=\mathbf{I}_n,\; |\det\mathbf{Q}|=1$）与严格正特征值对角阵 $\boldsymbol{\Lambda} = \mathrm{diag}(\lambda_1,\dots,\lambda_n)$（$\lambda_i > 0$），使得 $\mathbf{A} = \mathbf{Q}\boldsymbol{\Lambda}\mathbf{Q}^\top$。
  构造全局线性微分同胚 $\mathbf{x} = \boldsymbol{\Phi}(\mathbf{y}) := \mathbf{Q}\boldsymbol{\Lambda}^{-1/2}\mathbf{y}$（其中 $\boldsymbol{\Lambda}^{-1/2} := \mathrm{diag}(\lambda_1^{-1/2},\dots,\lambda_n^{-1/2})$）：
  1. **二次型彻底解耦**：
     $$\mathbf{x}^\top\mathbf{A}\mathbf{x} = \mathbf{y}^\top\boldsymbol{\Lambda}^{-1/2}\underbrace{\mathbf{Q}^\top\mathbf{Q}}_{\mathbf{I}_n}\boldsymbol{\Lambda}\underbrace{\mathbf{Q}^\top\mathbf{Q}}_{\mathbf{I}_n}\boldsymbol{\Lambda}^{-1/2}\mathbf{y} = \mathbf{y}^\top\mathbf{I}_n\mathbf{y} = \sum_{i=1}^n y_i^2$$
  2. **计算雅可比行列式绝对值**（调用第 13 章乘积法则与 $\det\mathbf{A}=\prod\lambda_i$）：
     $$|\det\mathbf{J}_{\boldsymbol{\Phi}}| = |\det(\mathbf{Q}\boldsymbol{\Lambda}^{-1/2})| = |\det\mathbf{Q}|\cdot\prod_{i=1}^n \lambda_i^{-1/2} = 1\cdot(\det\mathbf{A})^{-1/2}$$
  3. **套用变量代换（21.5）与 Tonelli 定理（21.4）**：
     $$Z(\mathbf{A}) = (\det\mathbf{A})^{-1/2}\int_{\mathbb{R}^n} \exp\!\left(-\frac{1}{2}\sum_{i=1}^n y_i^2\right)d\mathbf{y} = (\det\mathbf{A})^{-1/2}\prod_{i=1}^n \left(\int_{-\infty}^\infty e^{-y_i^2/2}\,dy_i\right) = \sqrt{\frac{(2\pi)^n}{\det\mathbf{A}}}$$
- **证法 2（第 16 章 Cholesky 分解下三角换元——计算科学最爱）**：
  由第 16 章正定矩阵等价定理，存在唯一对角元全正的下三角矩阵 $\mathbf{L}$ 使得 $\mathbf{A} = \mathbf{L}\mathbf{L}^\top$（且 $\det\mathbf{A} = (\det\mathbf{L})^2 \implies \det\mathbf{L} = \sqrt{\det\mathbf{A}} > 0$）。
  令 $\mathbf{y} = \mathbf{L}^\top\mathbf{x} \iff \mathbf{x} = \mathbf{L}^{-\top}\mathbf{y}$，则 $\mathbf{x}^\top\mathbf{A}\mathbf{x} = (\mathbf{L}^\top\mathbf{x})^\top(\mathbf{L}^\top\mathbf{x}) = \|\mathbf{y}\|_2^2$，雅可比绝对值为 $|\det(\mathbf{L}^{-\top})| = (\det\mathbf{L})^{-1} = (\det\mathbf{A})^{-1/2}$，立得式（21.15）！$\blacksquare$

> **条件敏感度剖析（为什么必须要求 $\mathbf{A}\succ\mathbf{O}$？）**
> 1. **若存在特征值 $\lambda_k \le 0$（非正定）**：在正交旋转坐标 $\mathbf{z} = \mathbf{Q}^\top\mathbf{x}$ 下，被积函数是 $\prod_{i=1}^n e^{-\frac{1}{2}\lambda_i z_i^2} > 0$。第 $k$ 个因子在 $z_k\in(-\infty,\infty)$ 上满足 $e^{-\frac{1}{2}\lambda_k z_k^2} \ge 1$，积分直接等于 $+\infty$，由 Tonelli 定理整体积分发散至 $+\infty$！
> 2. **若给定矩阵 $\mathbf{M}$ 非对称**：回忆第 16 章二次型无损对称化恒等式 $\mathbf{x}^\top\mathbf{M}\mathbf{x} = \mathbf{x}^\top\left(\frac{\mathbf{M}+\mathbf{M}^\top}{2}\right)\mathbf{x}$！套用公式（21.15）前**必须先把 $\mathbf{M}$ 替换为对称部 $\mathbf{A} = \frac{1}{2}(\mathbf{M}+\mathbf{M}^\top)$** 再算 $\det\mathbf{A}$（切勿直接算 $\det\mathbf{M}$！例如 $\mathbf{M}=\begin{bmatrix}1&1\\-1&1\end{bmatrix}$ 有 $\det\mathbf{M}=2$，但 $\mathbf{x}^\top\mathbf{M}\mathbf{x}=x_1^2+x_2^2$ 对应 $\mathbf{A}=\mathbf{I}_2,\;\det\mathbf{A}=1$！）。

---

#### 3. 含线性项的一般多元高斯积分与复指数傅里叶变换

**定理 21.8（含线性项的一般多元高斯积分——多元配方法）**
设 $\mathbf{A} \in \mathbb{S}_{++}^n$，$\mathbf{b} \in \mathbb{R}^n$，则：
$$\int_{\mathbb{R}^n} \exp\!\left(-\frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{x} + \mathbf{b}^\top\mathbf{x}\right)d\mathbf{x} \;=\; \sqrt{\frac{(2\pi)^n}{\det\mathbf{A}}}\,\exp\!\left(\frac{1}{2}\mathbf{b}^\top\mathbf{A}^{-1}\mathbf{b}\right) \tag{21.16}$$

**【无跳步证明】**
记偏移中心 $\boldsymbol{\mu} := \mathbf{A}^{-1}\mathbf{b}$。利用对称性 $\mathbf{A}^\top=\mathbf{A}$ 与 $(\mathbf{A}^{-1})^\top = \mathbf{A}^{-1}$，直接展开配方式：
$$\begin{aligned}
-\frac{1}{2}(\mathbf{x}-\boldsymbol{\mu})^\top\mathbf{A}(\mathbf{x}-\boldsymbol{\mu}) &= -\frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{x} + \frac{1}{2}\mathbf{x}^\top\mathbf{A}\boldsymbol{\mu} + \frac{1}{2}\boldsymbol{\mu}^\top\mathbf{A}\mathbf{x} - \frac{1}{2}\boldsymbol{\mu}^\top\mathbf{A}\boldsymbol{\mu} \\
&= -\frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{x} + \mathbf{b}^\top\mathbf{x} - \frac{1}{2}\mathbf{b}^\top\mathbf{A}^{-1}\mathbf{b}
\end{aligned}$$
（其中标量 $\mathbf{x}^\top\mathbf{A}\boldsymbol{\mu} = \mathbf{x}^\top\mathbf{b} = \mathbf{b}^\top\mathbf{x}$，且 $\boldsymbol{\mu}^\top\mathbf{A}\mathbf{x} = (\mathbf{A}\boldsymbol{\mu})^\top\mathbf{x} = \mathbf{b}^\top\mathbf{x}$！）
移项得精确恒等式：
$$-\frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{x} + \mathbf{b}^\top\mathbf{x} \;=\; -\frac{1}{2}(\mathbf{x}-\boldsymbol{\mu})^\top\mathbf{A}(\mathbf{x}-\boldsymbol{\mu}) + \frac{1}{2}\mathbf{b}^\top\mathbf{A}^{-1}\mathbf{b}$$
把与 $\mathbf{x}$ 无关的常数因子 $\exp\!\left(\frac{1}{2}\mathbf{b}^\top\mathbf{A}^{-1}\mathbf{b}\right)$ 提出积分号，再对剩下部分作平移换元 $\mathbf{z} = \mathbf{x} - \boldsymbol{\mu}$（雅可比矩阵为 $\mathbf{I}_n$，行列式为 $1$），调用定理 21.7 即得式（21.16）！$\blacksquare$

> **推论 21.9（纯虚线性项——多元高斯傅里叶变换 / 特征函数，无复变函数严格证明！）**
> 对任意 $\mathbf{A}\in\mathbb{S}_{++}^n$ 与实向量 $\mathbf{t} \in \mathbb{R}^n$：
> $$\int_{\mathbb{R}^n} \exp\!\left(-\frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{x} + i\mathbf{t}^\top\mathbf{x}\right)d\mathbf{x} \;=\; \sqrt{\frac{(2\pi)^n}{\det\mathbf{A}}}\,\exp\!\left(-\frac{1}{2}\mathbf{t}^\top\mathbf{A}^{-1}\mathbf{t}\right) \tag{21.17}$$
> **【避开复平面留数陷阱的严格实分析证法】**：
> 不能草率地把“实平移 $\mathbf{z}=\mathbf{x}-i\mathbf{A}^{-1}\mathbf{t}$”当实换元（那是在复空间里挪动积分路径，需要 Cauchy 积分定理背书！）。用我们的工具完全可以严格实分析证出：
> 1. 先作实变量代换 $\mathbf{x} = \mathbf{Q}\boldsymbol{\Lambda}^{-1/2}\mathbf{y}$，并记实向量 $\mathbf{s} := \boldsymbol{\Lambda}^{-1/2}\mathbf{Q}^\top\mathbf{t} \in \mathbb{R}^n$（注意到 $\|\mathbf{s}\|_2^2 = \mathbf{t}^\top\mathbf{Q}\boldsymbol{\Lambda}^{-1}\mathbf{Q}^\top\mathbf{t} = \mathbf{t}^\top\mathbf{A}^{-1}\mathbf{t}$！）。
> 2. 因 $|e^{-\frac{1}{2}\|\mathbf{y}\|_2^2 + i\mathbf{s}^\top\mathbf{y}}| = e^{-\frac{1}{2}\|\mathbf{y}\|_2^2}$ 绝对可积，由 Fubini 定理拆成 $n$ 个一维积分之积：$(\det\mathbf{A})^{-1/2}\prod_{k=1}^n g(s_k)$，其中 $g(s) := \int_{-\infty}^\infty e^{-y^2/2 + isy}\,dy$。
> 3. 对实部与虚部分别应用第 09 章 **Leibniz 积分号下求导法则**（导数绝对值 $|iy e^{-y^2/2+isy}| = |y|e^{-y^2/2}$ 可积作控制函数），再对 $y e^{-y^2/2}\,dy = -d(e^{-y^2/2})$ 做一次分部积分：
>    $$g'(s) = \int_{-\infty}^\infty i y e^{-y^2/2} e^{isy}\,dy = \Big[-i e^{-y^2/2}e^{isy}\Big]_{-\infty}^\infty + i\int_{-\infty}^\infty e^{-y^2/2}(is e^{isy})\,dy = -s\,g(s)$$
> 4. 于是 $\frac{d}{ds}\big(e^{s^2/2} g(s)\big) = e^{s^2/2}(g'(s) + s g(s)) \equiv 0 \implies g(s) = g(0)e^{-s^2/2} = \sqrt{2\pi}e^{-s^2/2}$！连乘 $k=1,\dots,n$ 精准得到式（21.17）！（第 27 章傅里叶分析与第 35 章概率特征函数会直接把这条公式奉为圭臬！）$\blacksquare$

---

#### 4. 含参求导法：一举算出多元高斯二阶矩与四阶 Wick 配对律！

定义关于对称正定矩阵 $\mathbf{A} \in \mathbb{S}_{++}^n$ 的**归一化高斯均值算子**（纯分析视角，无需引入概率公理）：
$$\langle h(\mathbf{x}) \rangle_{\mathbf{A}} \;:=\; \frac{1}{Z(\mathbf{A})}\int_{\mathbb{R}^n} h(\mathbf{x})\exp\!\left(-\frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{x}\right)d\mathbf{x}$$
把式（21.16）两边同除以 $Z(\mathbf{A}) = \sqrt{(2\pi)^n/\det\mathbf{A}}$，得到**高斯矩生成函数（Moment Generating Identity）**：
$$M(\mathbf{b}) \;:=\; \left\langle e^{\mathbf{b}^\top\mathbf{x}} \right\rangle_{\mathbf{A}} \;=\; \exp\!\left(\frac{1}{2}\mathbf{b}^\top\mathbf{A}^{-1}\mathbf{b}\right) \tag{21.18}$$
由于对任意紧邻域 $\|\mathbf{b}\|_2 \le r$，任意多项式乘 $e^{-\frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{x}+\mathbf{b}^\top\mathbf{x}}$ 均受 $C e^{-\frac{1}{4}\lambda_{\min}(\mathbf{A})\|\mathbf{x}\|_2^2}$ 控制可积，反复调用第 09 章 Leibniz 积分号下求导法则，对 $M(\mathbf{b})$ 关于 $b_i, b_j$ 求偏导再令 $\mathbf{b}=\mathbf{0}$：
1. **一阶偏导**（记 $\boldsymbol{\Sigma} := \mathbf{A}^{-1}$ 为对称逆矩阵）：
   $$\frac{\partial M}{\partial b_i}(\mathbf{b}) = (\boldsymbol{\Sigma}\mathbf{b})_i\,M(\mathbf{b}) \;\xrightarrow{\;\mathbf{b}=\mathbf{0}\;}\; \langle x_i \rangle_{\mathbf{A}} = 0$$
2. **二阶偏导**（乘积法则）：
   $$\frac{\partial^2 M}{\partial b_i \partial b_j}(\mathbf{b}) = \Big(\Sigma_{ij} + (\boldsymbol{\Sigma}\mathbf{b})_i(\boldsymbol{\Sigma}\mathbf{b})_j\Big)M(\mathbf{b}) \;\xrightarrow{\;\mathbf{b}=\mathbf{0}\;}\; \langle x_i x_j \rangle_{\mathbf{A}} = \Sigma_{ij} = (\mathbf{A}^{-1})_{ij}$$
   写成紧凑的矩阵等式，就是贯通整个多维分析与统计物理的核心恒等式：
   $$\big\langle \mathbf{x}\mathbf{x}^\top \big\rangle_{\mathbf{A}} \;=\; \mathbf{A}^{-1} \tag{21.19}$$
3. **四阶偏导（Isserlis / Wick 完美配对定理）**：继续对上式求 $\frac{\partial^2}{\partial b_k \partial b_l}$ 再令 $\mathbf{b}=\mathbf{0}$（详细推导见本章练习 5），得到惊人对称的三项两两配对之和：
   $$\langle x_i x_j x_k x_l \rangle_{\mathbf{A}} \;=\; (\mathbf{A}^{-1})_{ij}(\mathbf{A}^{-1})_{kl} + (\mathbf{A}^{-1})_{ik}(\mathbf{A}^{-1})_{jl} + (\mathbf{A}^{-1})_{il}(\mathbf{A}^{-1})_{jk} \tag{21.20}$$

> **提前剧透第 23 章矩阵微积分**：如果你对式（21.15）取对数 $\ln Z(\mathbf{A}) = \frac{n}{2}\ln(2\pi) - \frac{1}{2}\ln\det\mathbf{A}$，再把两边关于矩阵元素 $A_{ij}$ 应用 Leibniz 积分号下求导，左边给出 $-\frac{1}{2}\langle x_i x_j\rangle_{\mathbf{A}} = -\frac{1}{2}(\mathbf{A}^{-1})_{ij}$，右边给出 $-\frac{1}{2}\frac{\partial\ln\det\mathbf{A}}{\partial A_{ij}}$——两者一对照，你竟然用纯高斯积分提前窥见了矩阵微积分第一神公式 $\frac{\partial\ln\det\mathbf{A}}{\partial\mathbf{A}} = \mathbf{A}^{-1}$！

---

## 5. 经典手算例题精讲（Worked Examples）

### 例题 21.1（换序救命术：把“不可积”变成秒杀题）
计算以下两个二重积分的精确闭式解：
1. $I_1 = \displaystyle\int_0^1 \left(\int_y^1 e^{x^2}\,dx\right) dy$；
2. $I_2 = \displaystyle\int_0^1 \left(\int_{\sqrt{y}}^1 \sin(x^3)\,dx\right) dy$。

**【分步手推解答】**
两道题的内层被积函数 $e^{x^2}$ 与 $\sin(x^3)$ 都没有初等原函数，硬算内层寸步难行！但由于被积函数在紧域上连续，由定理 21.1（Fubini）可放心交换积分次序！
1. **求解 $I_1$**：
   - 原积分区域 $D_1 = \{(x,y): 0\le y \le 1,\; y \le x \le 1\}$，正是直线 $y=0,\; x=1,\; y=x$ 围成的下三角形；
   - 改写为“先 $y$ 后 $x$”的垂直切片描述：$0 \le x \le 1,\; 0 \le y \le x$；
   - 换序计算：
     $$I_1 = \int_0^1 \left(\int_0^x e^{x^2}\,dy\right)dx = \int_0^1 x\,e^{x^2}\,dx = \left[\frac{1}{2}e^{x^2}\right]_0^1 = \frac{e - 1}{2} \approx 0.85914$$
   （外层多出来的 $x$ 正好凑出 $d(x^2)=2x\,dx$！）
2. **求解 $I_2$**：
   - 原积分区域 $D_2 = \{(x,y): 0\le y\le 1,\; \sqrt{y}\le x\le 1\}$。由于 $x, y \ge 0$，不等式 $\sqrt{y} \le x \iff y \le x^2$！
   - 故 $D_2$ 是抛物线 $y = x^2$ 下方、$x$ 轴上方、$x=1$ 左侧的曲边三角形，重刻画为 $0\le x\le 1,\; 0\le y\le x^2$；
   - 换序计算：
     $$I_2 = \int_0^1 \left(\int_0^{x^2} \sin(x^3)\,dy\right)dx = \int_0^1 x^2\sin(x^3)\,dx = \left[-\frac{1}{3}\cos(x^3)\right]_0^1 = \frac{1 - \cos 1}{3} \approx 0.15323$$
   （内层积出来的 $x^2$ 精准凑出 $d(x^3) = 3x^2\,dx$！）$\blacksquare$

---

### 例题 21.2（弯曲双曲域非线性变量代换 + 一般 $n$ 维椭球体积公式）
1. 设平面第一象限内弯曲区域 $D = \{(x,y)\in\mathbb{R}_{++}^2 : 1 \le xy \le 4,\; x \le y \le 4x\}$，计算 $\displaystyle\iint_D \frac{y}{x}\,dx\,dy$；
2. 设 $\mathbf{A} \in \mathbb{S}_{++}^n,\; R > 0$，利用变量代换与第 4.4 节球体积公式（21.12），推导一般 $n$ 维椭球 $\mathcal{E}(\mathbf{A}, R) := \{\mathbf{x}\in\mathbb{R}^n : \mathbf{x}^\top\mathbf{A}\mathbf{x} \le R^2\}$ 的精确体积，并写出三维三轴椭球 $\frac{x^2}{a^2}+\frac{y^2}{b^2}+\frac{z^2}{c^2}\le 1$ 的体积特例。

**【分步手推解答】**
1. **双曲-射线区域拉直**：
   - 观察区域 $D$ 的四条弯曲边界：$xy = 1,\; xy = 4$ 与 $y/x = 1,\; y/x = 4$。自然引入新坐标：
     $$u = xy, \qquad v = \frac{y}{x}$$
   - 它把弯曲的 $D$ 一举拉直成标准正方形 $U = [1, 4]\times[1, 4]$！
   - 检验单射性并反解（因为 $x, y > 0$）：由 $uv = y^2$ 和 $u/v = x^2$ 得唯一光滑逆映射
     $$x = \sqrt{\frac{u}{v}}, \qquad y = \sqrt{uv}$$
   - **巧用反函数雅可比捷径（21.8）**避免根号求导：先算简单的“新对旧”雅可比 $\frac{\partial(u,v)}{\partial(x,y)}$：
     $$\det\frac{\partial(u,v)}{\partial(x,y)} = \det\begin{bmatrix}y & x \\ -\frac{y}{x^2} & \frac{1}{x}\end{bmatrix} = \frac{y}{x} - \left(-\frac{y}{x}\right) = \frac{2y}{x} = 2v > 0$$
     立刻取倒数得所需雅可比绝对值：
     $$\left|\det\frac{\partial(x,y)}{\partial(u,v)}\right| = \frac{1}{2v}$$
     （有兴趣也可用根号逆映射直接手算 $\det\begin{bmatrix}\frac{1}{2\sqrt{uv}} & -\frac{\sqrt{u}}{2v^{3/2}}\\ \frac{\sqrt{v}}{2\sqrt{u}} & \frac{\sqrt{u}}{2\sqrt{v}}\end{bmatrix} = \frac{1}{4v}+\frac{1}{4v}=\frac{1}{2v}$，严丝合缝！）
   - 套用定理 21.3（被积函数 $\frac{y}{x} = v$ 与雅可比 $\frac{1}{2v}$ 的 $v$ 奇迹般约掉了！）：
     $$\iint_D \frac{y}{x}\,dx\,dy = \int_1^4\!\int_1^4 v\cdot\frac{1}{2v}\,du\,dv = \frac{1}{2}\int_1^4 du\int_1^4 dv = \frac{1}{2}\cdot 3\cdot 3 = \frac{9}{2}$$
2. **一般 $n$ 维椭球体积**：
   - 由第 16 章正定矩阵唯一正定平方根，存在 $\mathbf{A}^{1/2} \in \mathbb{S}_{++}^n$ 满足 $(\mathbf{A}^{1/2})^2 = \mathbf{A}$ 且 $\det(\mathbf{A}^{1/2}) = \sqrt{\det\mathbf{A}}$；
   - 作线性变量代换 $\mathbf{y} = \mathbf{A}^{1/2}\mathbf{x} \iff \mathbf{x} = \mathbf{A}^{-1/2}\mathbf{y}$，雅可比 $|\det(\mathbf{A}^{-1/2})| = (\det\mathbf{A})^{-1/2}$；
   - 椭球约束 $\mathbf{x}^\top\mathbf{A}\mathbf{x} = \|\mathbf{A}^{1/2}\mathbf{x}\|_2^2 = \|\mathbf{y}\|_2^2 \le R^2$ 完美化为半径 $R$ 的标准欧氏球 $B(\mathbf{0}, R)$！
   - 由式（21.6）与式（21.12）：
     $$\mathrm{vol}\big(\mathcal{E}(\mathbf{A}, R)\big) = (\det\mathbf{A})^{-1/2}\int_{B(\mathbf{0}, R)} 1\,d\mathbf{y} = \frac{V_n(R)}{\sqrt{\det\mathbf{A}}} = \frac{\pi^{n/2} R^n}{\Gamma(n/2+1)\sqrt{\det\mathbf{A}}}$$
   - 特例：三维三轴椭球对应 $n=3,\; R=1,\; \mathbf{A}=\mathrm{diag}(a^{-2}, b^{-2}, c^{-2})$，故 $\sqrt{\det\mathbf{A}} = (abc)^{-1}$，结合 $V_3(1)=\frac{4}{3}\pi$ 立即得经典体积 $\frac{4}{3}\pi abc$！$\blacksquare$

---

### 例题 21.3（三维耦合非齐次高斯积分与分块边际化——Schur 补惊喜返场！）
设三对角对称矩阵与列向量为
$$\mathbf{A} = \begin{bmatrix} 2 & -1 & 0 \\ -1 & 2 & -1 \\ 0 & -1 & 2 \end{bmatrix}, \qquad \mathbf{b} = \begin{bmatrix} 1 \\ 0 \\ -1 \end{bmatrix}$$
1. 检验 $\mathbf{A} \in \mathbb{S}_{++}^3$，求出 $\det\mathbf{A}$ 与 $\mathbf{A}^{-1}$，计算三维非齐次高斯积分 $I = \displaystyle\int_{\mathbb{R}^3} \exp\!\left(-\frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{x} + \mathbf{b}^\top\mathbf{x}\right)d\mathbf{x}$；
2. 考察齐次情形下只对最后一个变量 $x_3$ 积分（边际化）：
   $$g(x_1, x_2) := \int_{-\infty}^\infty \exp\!\left(-\frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{x}\right)dx_3$$
   手推证明 $g(x_1, x_2)$ 仍是关于 $(x_1, x_2)$ 的二维高斯函数，且其指数二次型矩阵**恰好是第 13 章定义的 Schur 补** $\mathbf{S} = \mathbf{A}_{11} - \mathbf{A}_{12}\mathbf{A}_{22}^{-1}\mathbf{A}_{21}$！

**【分步手推解答】**
1. **验证正定性、求逆并套用公式（21.16）**：
   - 计算顺序主子式（第 16 章 Sylvester 判据）：
     $$\Delta_1 = 2 > 0, \qquad \Delta_2 = \det\begin{bmatrix}2&-1\\-1&2\end{bmatrix} = 3 > 0, \qquad \Delta_3 = \det\mathbf{A} = 2(4-1) - (-1)(-2) = 4 > 0$$
     三个顺序主子式全正，故 $\mathbf{A} \in \mathbb{S}_{++}^3$ 严格正定！
   - 求解 $\mathbf{A}\boldsymbol{\mu} = \mathbf{b}$：由方程组 $2\mu_1 - \mu_2 = 1,\; -\mu_1 + 2\mu_2 - \mu_3 = 0,\; -\mu_2 + 2\mu_3 = -1$，把第一、三式相加得 $2(\mu_1+\mu_3) - 2\mu_2 = 0$，联立第二式立得 $\mu_2 = 0,\; \mu_1 = \frac{1}{2},\; \mu_3 = -\frac{1}{2}$！
     （也可直接用伴随矩阵求出完整逆矩阵 $\mathbf{A}^{-1} = \frac{1}{4}\begin{bmatrix}3&2&1\\2&4&2\\1&2&3\end{bmatrix}$，核验 $\mathbf{A}^{-1}\mathbf{b} = \left(\frac{1}{2}, 0, -\frac{1}{2}\right)^\top$！）
   - 于是二次位移项：
     $$\mathbf{b}^\top\mathbf{A}^{-1}\mathbf{b} = \mathbf{b}^\top\boldsymbol{\mu} = 1\cdot\frac{1}{2} + 0\cdot 0 + (-1)\cdot\!\left(-\frac{1}{2}\right) = 1$$
   - 代入式（21.16）：
     $$I = \sqrt{\frac{(2\pi)^3}{4}}\,\exp\!\left(\frac{1}{2}\cdot 1\right) = \sqrt{2\pi^3}\,e^{1/2} = \sqrt{2}\,\pi^{3/2}e^{1/2} \approx 12.98336$$
2. **一般分块边际化惊现 Schur 补（附本例显式验证）**：
   把任意分块正定矩阵 $\mathbf{A} = \begin{bmatrix}\mathbf{A}_{11} & \mathbf{A}_{12}\\ \mathbf{A}_{21} & \mathbf{A}_{22}\end{bmatrix}$（$\mathbf{A}_{21}=\mathbf{A}_{12}^\top,\; \mathbf{A}_{22}\succ\mathbf{O}$）与向量 $\mathbf{x} = \begin{bmatrix}\mathbf{x}_1\\ \mathbf{x}_2\end{bmatrix}$ 展开：
   $$-\frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{x} = -\frac{1}{2}\mathbf{x}_1^\top\mathbf{A}_{11}\mathbf{x}_1 + \left(-\frac{1}{2}\mathbf{x}_2^\top\mathbf{A}_{22}\mathbf{x}_2 + (-\mathbf{A}_{21}\mathbf{x}_1)^\top\mathbf{x}_2\right)$$
   把 $\mathbf{x}_1$ 视为常数，对 $\mathbf{x}_2$ 直接套用定理 21.8（其中线性项向量 $\mathbf{b}_{\text{eff}} := -\mathbf{A}_{21}\mathbf{x}_1$）：
   $$\begin{aligned}
   \int_{\mathbb{R}^{n_2}} \exp\!\left(-\frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{x}\right)d\mathbf{x}_2
   &= \exp\!\left(-\frac{1}{2}\mathbf{x}_1^\top\mathbf{A}_{11}\mathbf{x}_1\right)\cdot\sqrt{\frac{(2\pi)^{n_2}}{\det\mathbf{A}_{22}}}\,\exp\!\left(\frac{1}{2}\mathbf{x}_1^\top\mathbf{A}_{12}\mathbf{A}_{22}^{-1}\mathbf{A}_{21}\mathbf{x}_1\right) \\
   &= \sqrt{\frac{(2\pi)^{n_2}}{\det\mathbf{A}_{22}}}\,\exp\!\left(-\frac{1}{2}\mathbf{x}_1^\top\underbrace{\big(\mathbf{A}_{11}-\mathbf{A}_{12}\mathbf{A}_{22}^{-1}\mathbf{A}_{21}\big)}_{\text{Schur 补 }\mathbf{S}\text{！}}\mathbf{x}_1\right)
   \end{aligned}$$
   代入本例 $\mathbf{A}_{11} = \begin{bmatrix}2&-1\\-1&2\end{bmatrix},\; \mathbf{A}_{12} = \begin{bmatrix}0\\-1\end{bmatrix},\; \mathbf{A}_{22}=[2]$，立得：
   $$\mathbf{S} = \begin{bmatrix}2&-1\\-1&2\end{bmatrix} - \frac{1}{2}\begin{bmatrix}0\\-1\end{bmatrix}\begin{bmatrix}0 & -1\end{bmatrix} = \begin{bmatrix}2 & -1 \\ -1 & \frac{3}{2}\end{bmatrix}, \qquad g(x_1, x_2) = \sqrt{\pi}\,\exp\!\left(-\frac{1}{2}\begin{bmatrix}x_1 & x_2\end{bmatrix}\mathbf{S}\begin{bmatrix}x_1\\x_2\end{bmatrix}\right)$$
   顺手验算对 $(x_1,x_2)$ 再积分一次：$\det\mathbf{S} = 2\cdot\frac{3}{2}-1 = 2$，得 $\sqrt{\pi}\cdot\sqrt{\frac{(2\pi)^2}{2}} = \sqrt{2\pi^3} = \sqrt{\frac{(2\pi)^3}{\det\mathbf{A}}}$——这恰是第 13 章 Schur 分块行列式公式 $\det\mathbf{A} = \det\mathbf{A}_{22}\det\mathbf{S}$ 在积分世界的华丽投影！$\blacksquare$

---

## 6. Python 可视化与数值/符号验证（Code & Visualization）

在 `mathexpert` Conda 环境中实跑配套脚本 [`scripts/ch21_multiple_integrals_jacobian_gaussian.py`](../scripts/ch21_multiple_integrals_jacobian_gaussian.py)，利用 SymPy、SciPy 和 NumPy 全量核验例题 21.1–21.3、Fubini 反例、$n=2,3,4$ 超球坐标雅可比行列式、Schur 补边际化恒等式、二阶/四阶 Wick 矩与蒙特卡洛收敛性，并生成两幅高清配图：

![非线性变量代换的局部雅可比切平行四边形与 Fubini 不可换序反例解剖](../assets/ch21_jacobian_deformation_and_fubini.png)

> **图 1 解读**：
> - **左图**：直观呈现例题 21.2 的双曲变量代换 $\boldsymbol{\Phi}(u,v)=(\sqrt{u/v},\sqrt{uv})$ 如何将 $[1,4]\times[1,4]$ 的均匀网格平滑映射为弯曲区域 $D$。选中单个微元 $Q_0=[2.0,2.5]\times[2.0,2.5]$（$\Delta u\Delta v=0.25$），其真实弯曲像 $\boldsymbol{\Phi}(Q_0)$（橙色填充，精确面积 $0.05579$）与中心处的雅可比切线平行四边形（红虚线，面积 $|\det\mathbf{J}_{\boldsymbol{\Phi}}(u_c,v_c)|\Delta u\Delta v = \frac{1}{2v_c}\Delta u\Delta v = 0.05556$）几乎严丝合缝贴合，一阶误差仅 $0.41\%$，且随着微元缩小趋于 $0$；
> - **右图**：将 Fubini 翻车反例 $f(x,y)=\frac{x^2-y^2}{(x^2+y^2)^2}$ 的原点截断阈值 $\varepsilon$ 从 $1$ 向右压低至 $10^{-4}$。蓝线（先 $y$ 后 $x$）稳稳冲向 $+\frac{\pi}{4}\approx +0.7854$，红线（先 $x$ 后 $y$）镜像跌向 $-\frac{\pi}{4}\approx -0.7854$；而右轴的紫色虚线 $\iint_{[\varepsilon,1]^2}|f|\,dx\,dy = \ln(1/\varepsilon)-\frac{\pi}{2}+2\arctan\varepsilon$ 呈一条笔直的斜线冲向 $+\infty$——一图看穿“绝对可积护盾破裂导致正负无穷失控抵消”的几何真相！

![多元高斯积分的谱分解几何解耦与高维解析解 vs 蒙特卡洛收敛验证](../assets/ch21_gaussian_decoupling_and_mc.png)

> **图 2 解读**：
> - **左图**：二维耦合非齐次高斯函数 $\exp(-\frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{x}+\mathbf{b}^\top\mathbf{x})$ 的倾斜椭圆等高线（蓝实线），偏移中心在 $\boldsymbol{\mu}=\mathbf{A}^{-1}\mathbf{b}$（红点），两条互相正交的谱分解主轴（橙/紫箭头，特征值 $\lambda_1=0.63,\;\lambda_2=2.97$）指明椭圆伸展方向。经白化变换 $\mathbf{y}=\boldsymbol{\Lambda}^{1/2}\mathbf{Q}^\top(\mathbf{x}-\boldsymbol{\mu})$ 后，所有椭圆精准回正并重塑为标准同心正圆（绿虚线），体积按 $|\det\mathbf{J}|=(\det\mathbf{A})^{-1/2}$ 缩放，彻底解耦为独立一维高斯之积；
> - **右图**：对 $d=3$ 维（例题 21.3，精确 $Z_3 = \sqrt{2}\pi^{3/2}e^{1/2}\approx 12.9834$）与 $d=8$ 维（精确 $Z_8 \approx 70.7046$）两个强耦合非齐次多元高斯积分，使用重要性采样蒙特卡洛估计随样本量 $N\in[10^2, 10^6]$ 的相对误差曲线。无论维度是 $3$ 还是 $8$，误差曲线均稳健贴合 $O(N^{-1/2})$ 理论斜率参考线，至 $N=10^6$ 时相对误差分别收敛至 $1.41\times 10^{-3}$ 与 $3.00\times 10^{-4}$（同时终端验证 $N=2\times 10^6$ 下三维二阶矩最大误差 $4.77\times 10^{-4}$、四阶 Wick 矩 $\langle x_1^2 x_2 x_3\rangle = 0.6250$ 实测 $0.6259$！）。

完整可独立运行代码（与 [`scripts/ch21_multiple_integrals_jacobian_gaussian.py`](../scripts/ch21_multiple_integrals_jacobian_gaussian.py) 完全同步）：

```python
"""
第 21 章配套脚本：Fubini 不可换序反例、非线性变量代换的雅可比微元变形、
n 维超球坐标雅可比与球体积闭环验证、以及多元高斯积分（含线性项、Schur 补边际化与
Wick 矩公式）的 SymPy 符号校验、数值积分与蒙特卡洛对比可视化。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from scipy import integrate, linalg, special
import sympy as sp

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
U_RANGE = (1.0, 4.0)
V_RANGE = (1.0, 4.0)
N_GRID_LINES = 7
CELL_U0, CELL_V0 = 2.0, 2.0
CELL_DU, CELL_DV = 0.5, 0.5
FUBINI_EPS_GRID = np.logspace(-4, -0.05, 160)
A_2D = np.array([[2.2, -1.1], [-1.1, 1.4]], dtype=float)
B_2D = np.array([1.2, 0.8], dtype=float)
MC_N_GRID = np.unique(np.round(np.logspace(2, 6, 25)).astype(int))
RNG_SEED = 21
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """用 SymPy、SciPy 和 NumPy 全量核验第 21 章所有核心定理与例题。"""
    print("=" * 88)
    print("第 21 章核心定理与经典例题：SymPy 精确符号 + SciPy 数值双重验证")
    print("=" * 88)

    x, y, u, v = sp.symbols("x y u v", positive=True)

    # 1. 例题 21.1：两道换序救命术二重积分精确核验
    I_ex1_a = sp.integrate(sp.integrate(sp.exp(x**2), (y, 0, x)), (x, 0, 1))
    I_ex1_b = sp.integrate(sp.integrate(sp.sin(x**3), (y, 0, x**2)), (x, 0, 1))
    num_ex1_a, _ = integrate.dblquad(lambda x_v, y_v: np.exp(x_v**2), 0.0, 1.0, lambda y_v: y_v, lambda y_v: 1.0)
    num_ex1_b, _ = integrate.dblquad(
        lambda x_v, y_v: np.sin(x_v**3), 0.0, 1.0, lambda y_v: np.sqrt(y_v), lambda y_v: 1.0
    )
    print("[1] 例题 21.1（换序救命术）:")
    print(f"    (a) ∫_0^1 ∫_y^1 e^(x^2) dx dy = {sp.simplify(I_ex1_a)} = {float(I_ex1_a):.10f} "
          f"(dblquad 误差: {abs(float(I_ex1_a) - num_ex1_a):.2e})")
    print(f"    (b) ∫_0^1 ∫_√y^1 sin(x^3) dx dy = {sp.simplify(I_ex1_b)} = {float(I_ex1_b):.10f} "
          f"(dblquad 误差: {abs(float(I_ex1_b) - num_ex1_b):.2e})")

    # 2. Fubini 不可换序经典反例：f(x, y) = (x^2 - y^2) / (x^2 + y^2)^2
    f_fub = (x**2 - y**2) / (x**2 + y**2)**2
    I_xy = sp.integrate(sp.simplify(sp.integrate(f_fub, (y, 0, 1))), (x, 0, 1))
    I_yx = sp.integrate(sp.simplify(sp.integrate(f_fub, (x, 0, 1))), (y, 0, 1))
    f_exer1 = (x - y) / (x + y)**3
    J_xy = sp.integrate(sp.integrate(f_exer1, (y, 0, 1)), (x, 0, 1))
    J_yx = sp.integrate(sp.integrate(f_exer1, (x, 0, 1)), (y, 0, 1))
    print("\n[2] Fubini 不可换序经典反例验证:")
    print(f"    f=(x^2-y^2)/(x^2+y^2)^2: 先 y 后 x = {I_xy}, 先 x 后 y = {I_yx}（严格不等！）")
    print(f"    练习 1 反例 (x-y)/(x+y)^3: 先 y 后 x = {J_xy}, 先 x 后 y = {J_yx}（严格不等！）")

    # 3. 例题 21.2：双曲弯曲域非线性变量代换 u = xy, v = y/x -> x = sqrt(u/v), y = sqrt(uv)
    Phi_ex2 = sp.Matrix([sp.sqrt(u / v), sp.sqrt(u * v)])
    det_J_ex2 = sp.simplify(Phi_ex2.jacobian([u, v]).det())
    I_ex2 = sp.integrate(sp.integrate(v * sp.Abs(det_J_ex2), (u, 1, 4)), (v, 1, 4))
    print("\n[3] 例题 21.2（弯曲双曲区域非线性变量代换）:")
    print(f"    逆变换雅可比行列式 det J_Φ(u, v) = {det_J_ex2} -> |det J_Φ| = {sp.Abs(det_J_ex2)}")
    print(f"    ∬_D (y/x) dx dy = ∫_1^4 ∫_1^4 v * (1/(2v)) du dv = {I_ex2}")

    # 4. n = 2, 3, 4 维超球坐标雅可比行列式直接符号验证（对应公式 21.10）
    r, p1, p2, p3 = sp.symbols("r phi1 phi2 phi3", positive=True)
    sph2 = sp.Matrix([r * sp.cos(p1), r * sp.sin(p1)])
    sph3 = sp.Matrix([r * sp.cos(p1), r * sp.sin(p1) * sp.cos(p2), r * sp.sin(p1) * sp.sin(p2)])
    sph4 = sp.Matrix([
        r * sp.cos(p1),
        r * sp.sin(p1) * sp.cos(p2),
        r * sp.sin(p1) * sp.sin(p2) * sp.cos(p3),
        r * sp.sin(p1) * sp.sin(p2) * sp.sin(p3),
    ])
    print("\n[4] 超球坐标雅可比行列式 SymPy 直算核验:")
    print(f"    n=2: det J = {sp.trigsimp(sph2.jacobian([r, p1]).det())}")
    print(f"    n=3: det J = {sp.trigsimp(sph3.jacobian([r, p1, p2]).det())}")
    print(f"    n=4: det J = {sp.trigsimp(sph4.jacobian([r, p1, p2, p3]).det())}")

    # 5. 例题 21.3：三维耦合多元非齐次高斯积分（公式 21.16）、Schur 补边际化与 Wick 矩（21.19–21.20）
    A3_sym = sp.Matrix([[2, -1, 0], [-1, 2, -1], [0, -1, 2]])
    b3_sym = sp.Matrix([1, 0, -1])
    detA3 = A3_sym.det()
    A3_inv = A3_sym.inv()
    quad_shift = (b3_sym.T * A3_inv * b3_sym)[0, 0]
    Z3_exact = sp.sqrt((2 * sp.pi)**3 / detA3) * sp.exp(sp.Rational(1, 2) * quad_shift)

    x1, x2, x3 = sp.symbols("x1 x2 x3", real=True)
    x_vec = sp.Matrix([x1, x2, x3])
    quad_3d = sp.expand((x_vec.T * A3_sym * x_vec)[0, 0])
    marg_x1x2 = sp.simplify(sp.integrate(sp.exp(-sp.Rational(1, 2) * quad_3d), (x3, -sp.oo, sp.oo)))
    A11, A12, A22 = A3_sym[:2, :2], A3_sym[:2, 2:], A3_sym[2:, 2:]
    S_schur = A11 - A12 * A22.inv() * A12.T
    x12 = sp.Matrix([x1, x2])
    expected_marg = sp.sqrt(2 * sp.pi / A22[0, 0]) * sp.exp(-sp.Rational(1, 2) * (x12.T * S_schur * x12)[0, 0])

    A3_np = np.array(A3_sym.tolist(), dtype=float)
    A3_inv_np = np.linalg.inv(A3_np)
    rng = np.random.default_rng(RNG_SEED)
    L_chol = np.linalg.cholesky(A3_np)  # Cholesky 分解 A = L L^T => x = L^{-T} z
    z_samples = rng.standard_normal((3, 2_000_000))
    x_samples = linalg.solve_triangular(L_chol.T, z_samples, lower=False)
    cov_emp = (x_samples @ x_samples.T) / x_samples.shape[1]
    wick_emp = float(np.mean(x_samples[0]**2 * x_samples[1] * x_samples[2]))
    wick_exact = A3_inv_np[0, 0] * A3_inv_np[1, 2] + 2.0 * A3_inv_np[0, 1] * A3_inv_np[0, 2]

    print("\n[5] 例题 21.3（三维耦合高斯积分、Schur 补边际化与 Wick 矩验证）:")
    print(f"    det(A) = {detA3},  A^(-1) = {A3_inv.tolist()},  b^T A^(-1) b = {quad_shift}")
    print(f"    精确闭式 Z_3 = {sp.simplify(Z3_exact)} ≈ {float(Z3_exact):.10f}")
    print(f"    对 x3 边际化得到 Schur 补 S = {S_schur.tolist()}, 符号差 = {sp.simplify(marg_x1x2 - expected_marg)}")
    print(f"    二阶矩 <x x^T> vs A^(-1) 最大误差 (N=2e6) = {np.max(np.abs(cov_emp - A3_inv_np)):.3e}")
    print(f"    四阶 Wick 矩 <x1^2 x2 x3>: 精确值 = {wick_exact:.6f}, 实测值 = {wick_emp:.6f}")

    # 6. 练习 3 精确符号核验
    I_p3a = sp.integrate(sp.integrate(sp.cos(x) * sp.sqrt(1 + sp.cos(x)**2), (y, 0, sp.sin(x))), (x, 0, sp.pi / 2))
    theta = sp.symbols("theta", real=True)
    I_p3b = sp.integrate(sp.integrate(r**2, (r, 0, 2 * sp.cos(theta))), (theta, -sp.pi / 2, sp.pi / 2))
    print("\n[6] 练习 3 精确符号核验:")
    print(f"    (a) = {sp.simplify(I_p3a)} ≈ {float(I_p3a):.8f},  (b) = {sp.simplify(I_p3b)} ≈ {float(I_p3b):.8f}")
    print("=" * 88)


def plot_jacobian_and_fubini() -> None:
    """生成图 1：非线性变量代换的雅可比微元变形图 + Fubini 不可换序反例解剖图。"""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.6))

    def phi(u_val: np.ndarray | float, v_val: np.ndarray | float) -> tuple[np.ndarray, np.ndarray]:
        return np.sqrt(u_val / v_val), np.sqrt(u_val * v_val)

    u_lines = np.linspace(U_RANGE[0], U_RANGE[1], N_GRID_LINES)
    v_lines = np.linspace(V_RANGE[0], V_RANGE[1], N_GRID_LINES)
    dense = np.linspace(0.0, 1.0, 250)

    u_top = np.linspace(U_RANGE[0], U_RANGE[1], 120)
    v_side = np.linspace(V_RANGE[0], V_RANGE[1], 120)
    bx = np.concatenate([phi(u_top, V_RANGE[0])[0], phi(U_RANGE[1], v_side)[0],
                         phi(u_top[::-1], V_RANGE[1])[0], phi(U_RANGE[0], v_side[::-1])[0]])
    by = np.concatenate([phi(u_top, V_RANGE[0])[1], phi(U_RANGE[1], v_side)[1],
                         phi(u_top[::-1], V_RANGE[1])[1], phi(U_RANGE[0], v_side[::-1])[1]])
    ax1.fill(bx, by, color=PALETTE["blue"], alpha=0.07, zorder=1)

    for i, uv in enumerate(u_lines):
        vv = V_RANGE[0] + (V_RANGE[1] - V_RANGE[0]) * dense
        xx, yy = phi(uv, vv)
        ax1.plot(xx, yy, color=PALETTE["blue"], lw=1.8 if i in (0, N_GRID_LINES - 1) else 0.9,
                 alpha=0.9 if i in (0, N_GRID_LINES - 1) else 0.45,
                 label="等 $u$ 曲线 ($xy=u$)" if i == 0 else None, zorder=2)

    for i, vv in enumerate(v_lines):
        uu = U_RANGE[0] + (U_RANGE[1] - U_RANGE[0]) * dense
        xx, yy = phi(uu, vv)
        ax1.plot(xx, yy, color=PALETTE["teal"], lw=1.8 if i in (0, N_GRID_LINES - 1) else 0.9,
                 alpha=0.9 if i in (0, N_GRID_LINES - 1) else 0.45,
                 label="等 $v$ 射线 ($y=vx$)" if i == 0 else None, zorder=2)

    u0, v0, du, dv = CELL_U0, CELL_V0, CELL_DU, CELL_DV
    u_seg = np.linspace(u0, u0 + du, 60)
    v_seg = np.linspace(v0, v0 + dv, 60)
    cx = np.concatenate([phi(u_seg, v0)[0], phi(u0 + du, v_seg)[0],
                         phi(u_seg[::-1], v0 + dv)[0], phi(u0, v_seg[::-1])[0]])
    cy = np.concatenate([phi(u_seg, v0)[1], phi(u0 + du, v_seg)[1],
                         phi(u_seg[::-1], v0 + dv)[1], phi(u0, v_seg[::-1])[1]])
    ax1.fill(cx, cy, color=PALETTE["orange"], alpha=0.42, edgecolor=PALETTE["orange"], lw=2.0,
             label=r"真实弯曲像 $\boldsymbol{\Phi}(Q_0)$", zorder=4)

    uc, vc = u0 + 0.5 * du, v0 + 0.5 * dv
    xc, yc = phi(uc, vc)
    vec_u = np.array([1.0 / (2.0 * np.sqrt(uc * vc)), np.sqrt(vc) / (2.0 * np.sqrt(uc))]) * du
    vec_v = np.array([-np.sqrt(uc) / (2.0 * vc**1.5), np.sqrt(uc) / (2.0 * np.sqrt(vc))]) * dv
    p0 = np.array([xc, yc]) - 0.5 * vec_u - 0.5 * vec_v
    poly_para = Polygon(np.array([p0, p0 + vec_u, p0 + vec_u + vec_v, p0 + vec_v]),
                        closed=True, fill=False, edgecolor=PALETTE["red"], lw=2.1, linestyle="--",
                        label=r"雅可比切平行四边形 $|\det \mathbf{J}|\Delta u\Delta v$", zorder=5)
    ax1.add_patch(poly_para)
    ax1.annotate("", xy=p0 + vec_u, xytext=p0, arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.8), zorder=6)
    ax1.annotate("", xy=p0 + vec_v, xytext=p0, arrowprops=dict(arrowstyle="-|>", color=PALETTE["purple"], lw=1.8), zorder=6)

    true_area = 0.5 * du * np.log((v0 + dv) / v0)
    jac_area = (1.0 / (2.0 * vc)) * du * dv
    rel_err = abs(true_area - jac_area) / true_area * 100.0
    ax1.text(
        0.97, 0.97,
        f"微元 $Q_0=[{u0:.1f},{u0+du:.1f}]\\times[{v0:.1f},{v0+dv:.1f}]$ ($\\Delta u\\Delta v={du*dv:.2f}$)\n"
        f"真实弯曲面积 $= {true_area:.5f}$\n"
        f"$|\\det\\mathbf{{J}}_{{\\boldsymbol{{\\Phi}}}}(u_c,v_c)|\\Delta u\\Delta v = \\frac{{1}}{{2v_c}}\\Delta u\\Delta v = {jac_area:.5f}$\n"
        f"一阶线性局部误差仅 ${rel_err:.2f}\\%$（随 $\\Delta u,\\Delta v\\to 0$ 趋零）",
        transform=ax1.transAxes, va="top", ha="right", fontsize=8.8,
        bbox=dict(boxstyle="round,pad=0.38", facecolor="white", edgecolor="#cccccc", alpha=0.95), zorder=7,
    )
    ax1.set_title("非线性变量代换：弯曲微元与雅可比切平行四边形", pad=10)
    ax1.set_xlabel("$x = \\sqrt{u/v}$")
    ax1.set_ylabel("$y = \\sqrt{uv}$")
    ax1.set_xlim(0.25, 2.55)
    ax1.set_ylim(0.75, 4.35)
    ax1.legend(loc="lower right", fontsize=8.6)

    eps = FUBINI_EPS_GRID
    I_xy_eps = np.pi / 4.0 - np.arctan(eps)
    I_yx_eps = -(np.pi / 4.0 - np.arctan(eps))
    abs_int_eps = np.log(1.0 / eps) - np.pi / 2.0 + 2.0 * np.arctan(eps)

    l1, = ax2.plot(eps, I_xy_eps, color=PALETTE["blue"], lw=2.5,
                   label=r"先 $y$ 后 $x$：$\int_\varepsilon^1\!\left(\int_0^1 f\,dy\right)dx \to +\frac{\pi}{4}$")
    l2, = ax2.plot(eps, I_yx_eps, color=PALETTE["red"], lw=2.5,
                   label=r"先 $x$ 后 $y$：$\int_\varepsilon^1\!\left(\int_0^1 f\,dx\right)dy \to -\frac{\pi}{4}$")
    ax2.axhline(np.pi / 4.0, color=PALETTE["blue"], ls=":", lw=1.3, alpha=0.8)
    ax2.axhline(-np.pi / 4.0, color=PALETTE["red"], ls=":", lw=1.3, alpha=0.8)
    ax2.axhline(0.0, color=PALETTE["gray"], ls="-", lw=0.8, alpha=0.6)
    ax2.set_xscale("log")
    ax2.invert_xaxis()
    ax2.set_ylim(-1.15, 1.25)
    ax2.set_xlabel(r"原点截断阈值 $\varepsilon$（向右 $\varepsilon \to 0^+$）")
    ax2.set_ylabel("带符号累次积分值", color=PALETTE["dark"])

    ax2_r = ax2.twinx()
    l3, = ax2_r.plot(eps, abs_int_eps, color=PALETTE["purple"], lw=2.2, ls="--",
                     label=r"绝对积分 $\iint_{[\varepsilon,1]^2}|f|\,dx\,dy \sim \ln(1/\varepsilon) \to +\infty$")
    ax2_r.set_ylabel(r"绝对值重积分 $\iint_{[\varepsilon,1]^2}|f|\,dx\,dy$", color=PALETTE["purple"])
    ax2_r.tick_params(axis="y", labelcolor=PALETTE["purple"])
    ax2_r.set_ylim(0.0, 9.5)
    ax2_r.grid(False)

    ax2.annotate(r"$+\frac{\pi}{4} \approx +0.7854$", xy=(2e-4, np.pi / 4.0), xytext=(2.5e-3, 0.96),
                 color=PALETTE["blue"], fontsize=9.8, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.2))
    ax2.annotate(r"$-\frac{\pi}{4} \approx -0.7854$", xy=(2e-4, -np.pi / 4.0), xytext=(2.5e-3, -1.03),
                 color=PALETTE["red"], fontsize=9.8, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.2))

    lines_all = [l1, l2, l3]
    ax2.legend(lines_all, [ln.get_label() for ln in lines_all], loc="center left",
               bbox_to_anchor=(0.08, 0.50), fontsize=8.5, framealpha=0.94)
    ax2.set_title(r"Fubini 翻车反例：$f(x,y)=\frac{x^2-y^2}{(x^2+y^2)^2}$ 换序分叉", pad=10)

    fig.tight_layout(w_pad=2.4)
    save_fig(fig, "ch21_jacobian_deformation_and_fubini.png")
    plt.close(fig)


def plot_gaussian_decoupling_and_mc() -> None:
    """生成图 2：二维耦合高斯谱分解解耦几何图 + d=3, 8 维高斯积分 MC 收敛对比图。"""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.6))

    mu = np.linalg.solve(A_2D, B_2D)
    eigvals, Q = np.linalg.eigh(A_2D)

    xg = np.linspace(-2.6, 3.6, 260)
    yg = np.linspace(-2.5, 3.7, 260)
    X, Y = np.meshgrid(xg, yg)
    dX, dY = X - mu[0], Y - mu[1]
    quad_orig = A_2D[0, 0] * dX**2 + 2.0 * A_2D[0, 1] * dX * dY + A_2D[1, 1] * dY**2
    quad_std = X**2 + Y**2

    levels = [1.0, 4.0, 8.0]
    cs1 = ax1.contour(X, Y, quad_orig, levels=levels, colors=[PALETTE["blue"]], linewidths=[2.3, 1.7, 1.2])
    ax1.clabel(cs1, fmt={1.0: r"$r_A=1$", 4.0: r"$r_A=2$", 8.0: r"$r_A=2\sqrt{2}$"}, fontsize=8.5, inline=True)
    ax1.contour(X, Y, quad_std, levels=levels, colors=[PALETTE["green"]],
                linestyles="--", linewidths=[2.0, 1.5, 1.1], alpha=0.85)

    ax1.scatter([mu[0]], [mu[1]], color=PALETTE["red"], s=58, zorder=6,
                label=r"偏移中心 $\boldsymbol{\mu}=\mathbf{A}^{-1}\mathbf{b}$")
    ax1.scatter([0.0], [0.0], color=PALETTE["green"], marker="s", s=50, zorder=6,
                label=r"白化标准圆心 $\mathbf{0}$（$\mathbf{y}=\boldsymbol{\Lambda}^{1/2}\mathbf{Q}^\top(\mathbf{x}-\boldsymbol{\mu})$）")

    for idx in range(2):
        semi_len = 1.0 / np.sqrt(eigvals[idx])
        q_vec = Q[:, idx].copy()
        if idx == 0 and q_vec[0] < 0:
            q_vec = -q_vec
        if idx == 1 and q_vec[1] < 0:
            q_vec = -q_vec
        axis_vec = semi_len * q_vec
        col = PALETTE["orange"] if idx == 0 else PALETTE["purple"]
        lbl = rf"主轴 {idx+1}：$\lambda_{idx+1}^{{-1/2}}\mathbf{{q}}_{idx+1}$ ($\lambda_{idx+1}={eigvals[idx]:.2f}$)"
        ax1.annotate("", xy=mu + axis_vec, xytext=mu,
                     arrowprops=dict(arrowstyle="-|>", color=col, lw=2.4), zorder=7)
        ax1.plot([], [], color=col, lw=2.4, label=lbl)

    ax1.annotate("", xy=(0.08, 0.14), xytext=(mu[0] - 0.10, mu[1] - 0.14),
                 arrowprops=dict(arrowstyle="->,head_width=0.35,head_length=0.45",
                                 color=PALETTE["dark"], lw=1.7, ls=":", connectionstyle="arc3,rad=0.28"), zorder=5)
    ax1.annotate("平移 + 旋转 + 伸缩\n$|\\det\\mathbf{J}|=(\\det\\mathbf{A})^{-1/2}$",
                 xy=(0.42, 0.92), xytext=(-2.35, 2.65), fontsize=8.8, color=PALETTE["dark"],
                 bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#cccccc", alpha=0.95),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["gray"], lw=1.2, connectionstyle="arc3,rad=-0.12"),
                 zorder=8)

    ax1.plot([], [], color=PALETTE["blue"], lw=2.0, label=r"耦合椭圆 $(\mathbf{x}-\boldsymbol{\mu})^\top\mathbf{A}(\mathbf{x}-\boldsymbol{\mu})=c^2$")
    ax1.plot([], [], color=PALETTE["green"], lw=1.8, ls="--", label=r"解耦正圆 $\|\mathbf{y}\|_2^2=c^2$（独立乘积）")
    ax1.set_aspect("equal", adjustable="box")
    ax1.set_xlim(-2.5, 3.5)
    ax1.set_ylim(-2.4, 3.6)
    ax1.set_xlabel("$x_1$ / $y_1$")
    ax1.set_ylabel("$x_2$ / $y_2$")
    ax1.set_title("多元高斯积分的谱分解几何解耦（耦合椭圆 $\\to$ 标准正圆）", pad=10)
    ax1.legend(loc="lower right", fontsize=8.1, framealpha=0.93)

    rng = np.random.default_rng(RNG_SEED)

    def build_spd_case(d: int) -> tuple[np.ndarray, np.ndarray, float]:
        if d == 3:
            A = np.array([[2.0, -1.0, 0.0], [-1.0, 2.0, -1.0], [0.0, -1.0, 2.0]], dtype=float)
            b = np.array([1.0, 0.0, -1.0], dtype=float)
        else:
            A = 2.4 * np.eye(d) - 0.5 * np.eye(d, k=1) - 0.5 * np.eye(d, k=-1)
            b = np.linspace(-0.5, 0.5, d)
        _, logdet = np.linalg.slogdet(A)
        quad = float(b @ np.linalg.solve(A, b))
        Z_exact = float(np.exp(0.5 * d * np.log(2.0 * np.pi) - 0.5 * logdet + 0.5 * quad))
        return A, b, Z_exact

    max_N = int(MC_N_GRID[-1])
    for d, sigma, col, mk in [(3, 1.35, PALETTE["blue"], "o"), (8, 0.90, PALETTE["orange"], "s")]:
        A, b, Z_exact = build_spd_case(d)
        X_mc = rng.normal(loc=0.0, scale=sigma, size=(max_N, d))
        quad_A = np.einsum("ij,ij->i", X_mc, X_mc @ A)
        norm2 = np.einsum("ij,ij->i", X_mc, X_mc)
        log_w = 0.5 * d * np.log(2.0 * np.pi * sigma**2) - 0.5 * quad_A + X_mc @ b + 0.5 * norm2 / (sigma**2)
        Z_est = np.cumsum(np.exp(log_w))[MC_N_GRID - 1] / MC_N_GRID
        rel_errs = np.abs(Z_est - Z_exact) / Z_exact
        ax2.loglog(MC_N_GRID, rel_errs, color=col, marker=mk, markersize=4.8, lw=2.0,
                   label=f"d={d} 维（精确 $Z_{d}={Z_exact:.2f}$，终值误差 ${rel_errs[-1]:.2e}$）")

    ax2.loglog(MC_N_GRID, 1.6 * (MC_N_GRID.astype(float) ** (-0.5)), color=PALETTE["dark"],
               ls="--", lw=1.8, alpha=0.85, label=r"理论收敛斜率 $O(N^{-1/2})$")
    ax2.set_xlabel("重要性采样蒙特卡洛样本数 $N$（对数尺度）")
    ax2.set_ylabel(r"相对误差 $|Z_{\mathrm{MC}}(N) - Z_{\mathrm{exact}}| / Z_{\mathrm{exact}}$")
    ax2.set_title("多元非齐次高斯积分：解析闭式解 vs 蒙特卡洛数值验证", pad=10)
    ax2.legend(loc="lower left", fontsize=8.8, framealpha=0.93)
    ax2.grid(True, which="both", linestyle="--", alpha=0.5)

    fig.tight_layout(w_pad=2.4)
    save_fig(fig, "ch21_gaussian_decoupling_and_mc.png")
    plt.close(fig)


if __name__ == "__main__":
    apply_style()
    run_symbolic_and_numeric_verifications()
    plot_jacobian_and_fubini()
    plot_gaussian_decoupling_and_mc()
```

---

## 7. 本章小结与分级刻意练习（Summary & Exercises）

### 核心脉络与记忆锚点
1. **换序的双重护盾（Tonelli + Fubini）**：有界闭盒上的连续函数随便换序；碰到无界区域或奇点函数，**非负函数直接靠 Tonelli 护航**，**变号函数必须先查 $\iint |f| < \infty$**，否则正负无穷会在不同切法下给出不同有限值（如 $+\frac{\pi}{4}$ vs $-\frac{\pi}{4}$）。
2. **变量代换的灵魂是“局部线性体积缩放”**：$C^1$-微分同胚把小方格拉成弯曲小块，其体积与原方格之比在极限下精确等于 $|\det\mathbf{J}_{\boldsymbol{\Phi}}(\mathbf{u})|$；高维集合积分无方向，**绝对值绝不可省**，且反函数雅可比倒数法 $|\det\frac{\partial\mathbf{x}}{\partial\mathbf{u}}|=|\det\frac{\partial\mathbf{u}}{\partial\mathbf{x}}|^{-1}$ 常能化繁为简。
3. **超球坐标与高维球体积闭环**：把 $n$ 维超球坐标拆成“2D 极坐标 $\circ$ $(n-1)$ 维超球坐标”，3 行归纳立得 $|\det\mathbf{J}_n| = r^{n-1}\prod_{k=1}^{n-2}(\sin\phi_k)^{n-1-k}$，由此彻底闭环 $S_{n-1}(1)=\frac{2\pi^{n/2}}{\Gamma(n/2)}$ 与 $V_n(R)=\frac{\pi^{n/2}R^n}{\Gamma(n/2+1)}$。
4. **多元高斯积分的万用母式**：所有高斯积分的本质都是“配方平移 $\to$ 谱分解/Cholesky 解耦 $\to$ 乘以 $(\det\mathbf{A})^{-1/2}$”，不仅直接给出 $\sqrt{\frac{(2\pi)^n}{\det\mathbf{A}}}\exp(\frac{1}{2}\mathbf{b}^\top\mathbf{A}^{-1}\mathbf{b})$，还通过**含参求导**一举生成二阶矩 $\mathbf{A}^{-1}$ 与四阶 Wick 配对律，并在分块边际化时与 **Schur 补**无缝会师！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题

**练习 1（Fubini 翻车再诊与绝对可积判别）**
考察定义在 $(0,1]\times(0,1]$ 上的函数 $h(x, y) := \dfrac{x - y}{(x + y)^3}$：
1. 分别手算两个累次积分 $\displaystyle\int_0^1\!\left(\int_0^1 h(x,y)\,dy\right)dx$ 与 $\displaystyle\int_0^1\!\left(\int_0^1 h(x,y)\,dx\right)dy$，验证二者不相等；
2. 无需完整算出精确值，用一个简单的下界估计证明 $\displaystyle\iint_{(0,1]^2} |h(x,y)|\,dx\,dy = +\infty$；
3. 若把 $h(x,y)$ 换作 $k(x,y) = e^{-xy}$ 定义在 $[0,\infty)\times[0,\infty)$ 上，可以直接交换积分次序吗？为什么？

**练习 2（变量代换条件陷阱：绝对值与非单射重数）**
1. 在一维区间 $[0,1]$ 上，若把 $\int_0^1 x^2\,dx$ 当作集合 $V=[0,1]$ 上的重积分并作 $C^1$-微分同胚 $x = \Phi(u) = 1 - u$（$U=[0,1]$），为什么必须乘 $|\Phi'(u)|=1$ 而不是 $\Phi'(u)=-1$？
2. 考察二维映射 $\boldsymbol{\Psi}(u, v) = (u^2 - v^2,\, 2uv)$（本质是复平方 $z \mapsto z^2$）：
   - 计算它的雅可比行列式 $\det\mathbf{J}_{\boldsymbol{\Psi}}(u,v)$，说明除原点外它处处非零；
   - 设 $U = \{u^2+v^2 < 1\}$ 为单位开圆盘，则像集 $V = \boldsymbol{\Psi}(U)$ 仍是单位开圆盘。如果我们粗心直接套用公式（21.5）计算 $\iint_U |\det\mathbf{J}_{\boldsymbol{\Psi}}(u,v)|\,du\,dv$，算出来的结果与 $\mathrm{vol}(V) = \pi$ 相比会相差几倍？原因何在？

---

#### 🟡 计算与手推证明题

**练习 3（换序 + 极坐标双剑合璧）**
精确计算以下两个二重积分：
1. $\displaystyle\int_0^1 \int_{\arcsin y}^{\pi/2} \cos x\sqrt{1+\cos^2 x}\,dx\,dy$；
2. $\displaystyle\iint_{D} \sqrt{x^2+y^2}\,dx\,dy$，其中 $D = \{(x,y)\in\mathbb{R}^2 : x^2 + y^2 \le 2x\}$（提示：先配方画圆，写出极坐标下 $\theta$ 与 $r(\theta)$ 的精确范围！）。

**练习 4（单纯形体积、$L_1$ 球体积与 Dirichlet 积分严格归纳证明！）**
记 $n$ 维标准单纯形 $\Delta_n := \left\{\mathbf{x}\in\mathbb{R}^n : x_i \ge 0,\; \sum_{i=1}^n x_i \le 1\right\}$。
1. 对任意 $\alpha_1,\dots,\alpha_n,\alpha_{n+1} > 0$，利用数学归纳法、Fubini 定理与一维线性缩放换元 $x_i = (1-x_1)y_i$，**零跳步严格证明 Dirichlet 积分公式**：
   $$D_n(\alpha_1,\dots,\alpha_n;\,\alpha_{n+1}) \;:=\; \int_{\Delta_n} x_1^{\alpha_1-1}\cdots x_n^{\alpha_n-1}\!\left(1-\sum_{i=1}^n x_i\right)^{\alpha_{n+1}-1} d\mathbf{x} \;=\; \frac{\prod_{k=1}^{n+1}\Gamma(\alpha_k)}{\Gamma\!\left(\sum_{k=1}^{n+1}\alpha_k\right)}$$
   （注：这就是第 36 章 Dirichlet 概率分布的精确归一化常数！）
2. 取 $\alpha_1=\cdots=\alpha_{n+1}=1$，立得 $\mathrm{vol}(\Delta_n) = \frac{1}{n!}$，并由此通过 $2^n$ 个卦限对称性证明第 19 章中的 $n$ 维 $L_1$ 单位球 $B_1^n(1) = \{\mathbf{x}\in\mathbb{R}^n : \|\mathbf{x}\|_1 \le 1\}$ 体积为 $\dfrac{2^n}{n!}$！

**练习 5（多元高斯四阶 Wick 定理与一维 $2m$ 阶双阶乘矩）**
1. 从式（21.18）$M(\mathbf{b}) = \exp\!\left(\frac{1}{2}\mathbf{b}^\top\boldsymbol{\Sigma}\mathbf{b}\right)$（其中 $\boldsymbol{\Sigma} = \mathbf{A}^{-1} \in \mathbb{S}_{++}^n$）出发，逐步写出三阶偏导 $\frac{\partial^3 M}{\partial b_i\partial b_j\partial b_k}$ 与四阶偏导 $\frac{\partial^4 M}{\partial b_i\partial b_j\partial b_k\partial b_l}$，令 $\mathbf{b}=\mathbf{0}$ 严格证明 $\langle x_i x_j x_k\rangle_{\mathbf{A}} = 0$ 及四阶 **Isserlis / Wick 完美配对公式（21.20）**：
   $$\langle x_i x_j x_k x_l \rangle_{\mathbf{A}} = \Sigma_{ij}\Sigma_{kl} + \Sigma_{ik}\Sigma_{jl} + \Sigma_{il}\Sigma_{jk}$$
2. 取 $n=1,\; \mathbf{A}=[1]$（标准一维高斯），先由 Wick 公式秒算出 $\langle x^4\rangle = 3$，再用 $M(b) = e^{b^2/2} = \sum_{m=0}^\infty \frac{b^{2m}}{2^m m!}$ 对比泰勒系数，严格证明所有奇数阶矩为 $0$，而任意 $2m$ 阶偶数矩为双阶乘：
   $$\langle x^{2m} \rangle = \frac{1}{\sqrt{2\pi}}\int_{-\infty}^\infty x^{2m} e^{-x^2/2}\,dx = \frac{(2m)!}{2^m m!} = (2m-1)!!$$

---

#### 🔵 Python 探索与验证题

**练习 6（高维数值积分的维数灾难 vs 蒙特卡洛与 Wick 矩高维实测）**
复制并修改脚本 [`scripts/ch21_multiple_integrals_jacobian_gaussian.py`](../scripts/ch21_multiple_integrals_jacobian_gaussian.py)：
1. 生成一个随机 $d=10$ 维对称正定矩阵 $\mathbf{A} = \mathbf{B}^\top\mathbf{B} + \mathbf{I}_{10}$（$\mathbf{B}$ 为随机矩阵），用 Cholesky 分解采样 $N=10^6$ 个点，同时检验全部 $10\times 10$ 二阶矩 $\langle\mathbf{x}\mathbf{x}^\top\rangle_{\mathbf{A}} = \mathbf{A}^{-1}$ 及任意抽取的 10 组四阶矩 $\langle x_i x_j x_k x_l\rangle_{\mathbf{A}}$ 与 Wick 公式（21.20）的最大误差；
2. 对简单可分离积分 $\int_{[-3,3]^d} (2\pi)^{-d/2}e^{-\|\mathbf{x}\|_2^2/2}\,d\mathbf{x}$ 在 $d = 1, 2, 3, 4, 5, 6$ 下对比“每维仅取 $m=10$ 个中点张量网格（总求值次数 $10^d$）”与“固定总求值次数 $N=10^5$ 的蒙特卡洛”，观察计算量与精度的戏剧性逆转（为第 46 章蒙特卡洛数学提前热身！）。

---

<details>
<summary>查看分步参考解答（严禁跳步）</summary>

#### 练习 1 解答
1. **手算两个累次积分**：
   将分子改写为 $x - y = 2x - (x+y)$，对固定 $x > 0$ 关于 $y$ 凑微分：
   $$h(x, y) = \frac{2x}{(x+y)^3} - \frac{1}{(x+y)^2} = \frac{\partial}{\partial y}\!\left(-\frac{x}{(x+y)^2} + \frac{1}{x+y}\right) = \frac{\partial}{\partial y}\!\left(\frac{y}{(x+y)^2}\right)$$
   （直接验算求导：$\frac{\partial}{\partial y}\!\left(\frac{y}{(x+y)^2}\right) = \frac{(x+y)^2 - 2y(x+y)}{(x+y)^4} = \frac{x - y}{(x+y)^3}$，严丝合缝！）
   - 先对 $y\in[0,1]$ 积分：$\int_0^1 h(x,y)\,dy = \left[\frac{y}{(x+y)^2}\right]_0^1 = \frac{1}{(x+1)^2}$；
     再对 $x\in[0,1]$ 积分：$\int_0^1 \frac{1}{(x+1)^2}\,dx = \left[-\frac{1}{x+1}\right]_0^1 = -\frac{1}{2} + 1 = +\frac{1}{2}$！
   - 由反对称性 $h(y,x) = -h(x,y)$，交换顺序立刻得到 $\int_0^1\left(\int_0^1 h(x,y)\,dx\right)dy = -\frac{1}{2}$！
   二者严格不等（$+\frac{1}{2} \neq -\frac{1}{2}$）。
2. **证明绝对积分发散**：
   把积分缩小到下三角扇形子区域 $E := \{(x,y): 0 < x \le 1,\; 0 \le y \le \frac{x}{2}\}$（其上 $x-y \ge \frac{x}{2} > 0$ 且 $x+y \le \frac{3}{2}x$），由非负函数单调性与 Tonelli 定理：
   $$\iint_{(0,1]^2} |h(x,y)|\,dx\,dy \;\ge\; \int_0^1\!\int_0^{x/2} \frac{x/2}{(3x/2)^3}\,dy\,dx = \int_0^1 \left(\frac{x}{2}\cdot\frac{4}{27 x^2}\right) dx = \frac{2}{27}\int_0^1 \frac{1}{x}\,dx = +\infty$$
   绝对可积护盾彻底破碎！
3. **判别 $k(x,y)=e^{-xy}$ 在 $[0,\infty)^2$ 上**：
   **可以无条件交换！** 因为 $e^{-xy} > 0$ 处处非负，直接受 **Tonelli 定理（21.4）** 保护（当然，此处两个累次积分同时发散至 $+\infty$：$\int_0^\infty (\int_0^\infty e^{-xy}\,dy)dx = \int_0^\infty \frac{1}{x}\,dx = +\infty$，Tonelli 定理依然保证了“$+\infty = +\infty$”的严格等式！）。$\blacksquare$

#### 练习 2 解答
1. **为何必须取绝对值**：在集合 $V=[0,1]$ 上，$f(x)=x^2 \ge 0$ 的重积分衡量的是非负曲面下方的面积 $\frac{1}{3} > 0$。当用双射 $\Phi(u)=1-u$ 把集合 $U=[0,1]$ 映到集合 $V=[0,1]$ 时，微小线段 $[u, u+\Delta u]$ 被映为 $[1-u-\Delta u, 1-u]$，其**长度依然是正数 $\Delta u = |\Phi'(u)|\Delta u$**（只是左右方向颠倒了）。一维定向积分 $\int_0^1 = -\int_1^0$ 的负号来自上下限自动翻转；而在不带方向的集合重积分 $\int_U$ 中没有“从 $1$ 积到 $0$”的符号翻转，若不取绝对值就会把面积误算成 $-\frac{1}{3}$！
2. **复平方映射 $\boldsymbol{\Psi}(u,v)=(u^2-v^2, 2uv)$**：
   - 雅可比矩阵 $\mathbf{J}_{\boldsymbol{\Psi}} = \begin{bmatrix}2u & -2v \\ 2v & 2u\end{bmatrix}$，行列式 $\det\mathbf{J}_{\boldsymbol{\Psi}} = 4(u^2+v^2)$，确实仅在原点 $(0,0)$ 为零，其余各点严格为正！
   - 若粗心直接算 $\iint_{u^2+v^2<1} 4(u^2+v^2)\,du\,dv$，切极坐标 $u=r\cos\theta,\; v=r\sin\theta$ 得：
     $$\int_0^{2\pi} d\theta \int_0^1 4r^2\cdot r\,dr = 2\pi\cdot\Big[r^4\Big]_0^1 = 2\pi = 2\,\mathrm{vol}(V)$$
   - **恰好相差 $2$ 倍！** 原因在于 $\boldsymbol{\Psi}$ **不是单射**：除原点外，任意两点 $(u,v)$ 与 $(-u,-v)$ 映到完全相同的像（复数 $z^2 = (-z)^2$），是一个 $2$-对-$1$ 覆盖映射，因此把目标圆盘 $V$ 的面积不多不少重算了两遍！（如果把定义域限制在上半开圆盘 $v>0$，单射性恢复，积分就精准等于 $\pi$。）$\blacksquare$

#### 练习 3 解答
1. **换序计算 $\int_0^1 \int_{\arcsin y}^{\pi/2} \cos x\sqrt{1+\cos^2 x}\,dx\,dy$**：
   原区域 $D_1 = \{(x,y): 0\le y\le 1,\; \arcsin y \le x \le \frac{\pi}{2}\}$。在 $x\in[0,\frac{\pi}{2}]$ 上 $\sin x$ 严格递增，故 $\arcsin y \le x \iff y \le \sin x$！
   区域重刻画为 $0\le x\le\frac{\pi}{2},\; 0\le y\le \sin x$。换序积分：
   $$\begin{aligned}
   I &= \int_0^{\pi/2}\!\left(\int_0^{\sin x} \cos x\sqrt{1+\cos^2 x}\,dy\right)dx = \int_0^{\pi/2} \sin x\cos x\sqrt{1+\cos^2 x}\,dx
   \end{aligned}$$
   令 $t = 1 + \cos^2 x$（则 $dt = -2\cos x\sin x\,dx \implies \sin x\cos x\,dx = -\frac{1}{2}dt$；$x=0\implies t=2$，$x=\frac{\pi}{2}\implies t=1$）：
   $$I = -\frac{1}{2}\int_2^1 t^{1/2}\,dt = \frac{1}{2}\int_1^2 t^{1/2}\,dt = \frac{1}{2}\left[\frac{2}{3}t^{3/2}\right]_1^2 = \frac{2\sqrt{2} - 1}{3} \approx 0.60948$$
2. **极坐标计算 $\iint_{x^2+y^2\le 2x}\sqrt{x^2+y^2}\,dx\,dy$**：
   配方得 $(x-1)^2 + y^2 \le 1$，这是一个圆心在 $(1,0)$、半径为 $1$ 且全位于右半平面 $x\ge 0$ 的闭圆盘。
   代入极坐标 $x = r\cos\theta,\; y = r\sin\theta$：不等式 $r^2 \le 2r\cos\theta \iff 0 \le r \le 2\cos\theta$，要求 $\cos\theta \ge 0 \iff \theta \in [-\frac{\pi}{2}, \frac{\pi}{2}]$！
   注意雅可比 $r$ 乘上被积函数 $\sqrt{x^2+y^2} = r$ 变成 $r^2$：
   $$\begin{aligned}
   J &= \int_{-\pi/2}^{\pi/2}\!\int_0^{2\cos\theta} r^2\,dr\,d\theta = \int_{-\pi/2}^{\pi/2} \frac{8}{3}\cos^3\theta\,d\theta = \frac{16}{3}\int_0^{\pi/2} (1 - \sin^2\theta)\cos\theta\,d\theta \\
   &= \frac{16}{3}\left[\sin\theta - \frac{\sin^3\theta}{3}\right]_0^{\pi/2} = \frac{16}{3}\left(1 - \frac{1}{3}\right) = \frac{32}{9} \approx 3.55556
   \end{aligned}$$
   证毕！$\blacksquare$

#### 练习 4 解答
1. **数学归纳法零跳步证明 Dirichlet 积分公式**：
   - **奠基（$n=1$）**：$\Delta_1 = [0, 1]$，
     $$D_1(\alpha_1;\,\alpha_2) = \int_0^1 x_1^{\alpha_1-1}(1-x_1)^{\alpha_2-1}\,dx_1 = B(\alpha_1,\alpha_2) = \frac{\Gamma(\alpha_1)\Gamma(\alpha_2)}{\Gamma(\alpha_1+\alpha_2)}$$
     （直接调用 Beta-Gamma 桥梁！）成立。
   - **归纳假设**：设对 $n-1$ 维（$n\ge 2$），公式对一切正参数成立。
   - **归纳递推（$n-1 \to n$）**：
     在 $\Delta_n$ 中固定 $x_1 \in (0, 1)$，剩余坐标 $\tilde{\mathbf{x}} := (x_2,\dots,x_n)$ 满足 $x_i \ge 0$ 且 $\sum_{i=2}^n x_i \le 1 - x_1$，即 $\tilde{\mathbf{x}} \in (1-x_1)\Delta_{n-1}$！
     因为被积函数非负，由 Tonelli 定理分离 $x_1$ 并在内层作 $(n-1)$ 维均匀缩放换元 $\tilde{\mathbf{x}} = (1-x_1)\mathbf{y}$（$\mathbf{y} = (y_2,\dots,y_n) \in \Delta_{n-1}$，雅可比行列式为 $(1-x_1)^{n-1}$！）：
     - 注意每个因子抽出 $1-x_1$ 的幂次：$x_i^{\alpha_i-1} = (1-x_1)^{\alpha_i-1} y_i^{\alpha_i-1}$（$i=2,\dots,n$），且 $\left(1 - x_1 - \sum_{i=2}^n x_i\right)^{\alpha_{n+1}-1} = (1-x_1)^{\alpha_{n+1}-1}\left(1 - \sum_{i=2}^n y_i\right)^{\alpha_{n+1}-1}$；
     - 汇总所有 $(1-x_1)$ 的指数（加上雅可比的 $n-1$ 项！）：
       $$\sum_{i=2}^n (\alpha_i - 1) + (\alpha_{n+1} - 1) + (n - 1) = \left(\sum_{k=2}^{n+1}\alpha_k\right) - n + (n - 1) = \left(\sum_{k=2}^{n+1}\alpha_k\right) - 1$$
     - 于是 $x_1$ 与 $\mathbf{y}$ 彻底分离，调用归纳假设和 $n=1$ 奠基 Beta 积分：
       $$\begin{aligned}
       D_n(\alpha_1,\dots,\alpha_n;\,\alpha_{n+1})
       &= \left(\int_0^1 x_1^{\alpha_1-1}(1-x_1)^{\left(\sum_{k=2}^{n+1}\alpha_k\right)-1}\,dx_1\right)\cdot D_{n-1}(\alpha_2,\dots,\alpha_n;\,\alpha_{n+1}) \\
       &= \frac{\Gamma(\alpha_1)\,\cancel{\Gamma\!\left(\sum_{k=2}^{n+1}\alpha_k\right)}}{\Gamma\!\left(\sum_{k=1}^{n+1}\alpha_k\right)}\cdot\frac{\prod_{k=2}^{n+1}\Gamma(\alpha_k)}{\cancel{\Gamma\!\left(\sum_{k=2}^{n+1}\alpha_k\right)}} = \frac{\prod_{k=1}^{n+1}\Gamma(\alpha_k)}{\Gamma\!\left(\sum_{k=1}^{n+1}\alpha_k\right)}
       \end{aligned}$$
     归纳闭环！
2. **单纯形与 $L_1$ 单位球体积**：
   - 取 $\alpha_1=\cdots=\alpha_{n+1}=1$，利用 $\Gamma(1)=1,\;\Gamma(n+1)=n!$ 立得 $\mathrm{vol}(\Delta_n) = D_n(1,\dots,1;\,1) = \frac{1}{n!}$；
   - $n$ 维 $L_1$ 单位球 $B_1^n(1) = \{\sum_{i=1}^n |x_i| \le 1\}$ 被 $n$ 个坐标超平面（零测集！）对称切分成 $2^n$ 个全等卦限，第一卦限恰好就是 $\Delta_n$，每切换一个坐标符号的反射变换雅可比绝对值为 $1$，故 $\mathrm{vol}(B_1^n(1)) = 2^n\mathrm{vol}(\Delta_n) = \dfrac{2^n}{n!}$！$\blacksquare$

#### 练习 5 解答
1. **逐阶求导严证三阶矩为 $0$ 与四阶 Wick 公式**：
   记 $u_p(\mathbf{b}) := (\boldsymbol{\Sigma}\mathbf{b})_p = \sum_q \Sigma_{pq} b_q$，显然 $\frac{\partial u_p}{\partial b_q} = \Sigma_{pq}$ 且 $u_p(\mathbf{0}) = 0$；由链式法则 $\frac{\partial M}{\partial b_i} = u_i M$。
   - **二阶偏导**：$\frac{\partial^2 M}{\partial b_i\partial b_j} = (\Sigma_{ij} + u_i u_j)M$；
   - **三阶偏导**：对上式关于 $b_k$ 用乘积法则：
     $$\frac{\partial^3 M}{\partial b_i\partial b_j\partial b_k} = \Big(\Sigma_{ik} u_j + u_i \Sigma_{jk} + (\Sigma_{ij} + u_i u_j) u_k\Big)M = \Big(\Sigma_{ij} u_k + \Sigma_{ik} u_j + \Sigma_{jk} u_i + u_i u_j u_k\Big)M$$
     令 $\mathbf{b}=\mathbf{0}$，因 $u_p(\mathbf{0})=0$，每一项皆归零，故 $\langle x_i x_j x_k\rangle_{\mathbf{A}} = 0$！
   - **四阶偏导**：对上式关于 $b_l$ 求导并令 $\mathbf{b}=\mathbf{0}$。由于 $M(\mathbf{0})=1$ 且凡是留有至少一个 $u_p$ 的项在 $\mathbf{b}=\mathbf{0}$ 时全部消失，只有**把括号里唯一残存的 $u$ 导成 $\Sigma$** 的三项活了下来：
     $$\left.\frac{\partial^4 M}{\partial b_i\partial b_j\partial b_k\partial b_l}\right|_{\mathbf{b}=\mathbf{0}} = \Sigma_{ij}\frac{\partial u_k}{\partial b_l} + \Sigma_{ik}\frac{\partial u_j}{\partial b_l} + \Sigma_{jk}\frac{\partial u_i}{\partial b_l} + 0 = \Sigma_{ij}\Sigma_{kl} + \Sigma_{ik}\Sigma_{jl} + \Sigma_{il}\Sigma_{jk}$$
     （最后一项利用了对称性 $\Sigma_{jk}\Sigma_{il} = \Sigma_{il}\Sigma_{jk}$。）证毕！
2. **一维 $2m$ 阶双阶乘矩**：
   - 取 $n=1,\; \Sigma_{11}=1,\; i=j=k=l=1$，Wick 公式立得 $\langle x^4\rangle = 1\cdot 1 + 1\cdot 1 + 1\cdot 1 = 3$；
   - 一般地，$M(b) = \langle e^{bx}\rangle = \sum_{r=0}^\infty \frac{\langle x^r\rangle}{r!} b^r$，而 $e^{b^2/2} = \sum_{m=0}^\infty \frac{1}{m!}\left(\frac{b^2}{2}\right)^m = \sum_{m=0}^\infty \frac{1}{2^m m!} b^{2m}$。对比 $b^r$ 的泰勒系数（多项式/幂级数唯一性）：
     - 奇数次项 $r = 2m+1$ 系数为 $0 \implies \langle x^{2m+1}\rangle = 0$；
     - 偶数次项 $r = 2m$ 系数满足 $\frac{\langle x^{2m}\rangle}{(2m)!} = \frac{1}{2^m m!} \implies \langle x^{2m}\rangle = \frac{(2m)!}{2^m m!} = \frac{2m(2m-1)(2m-2)\cdots 2\cdot 1}{(2m)(2m-2)\cdots 2} = (2m-1)!!$！
     证毕！$\blacksquare$

#### 练习 6 解答
1. 对于任意 $d=10$ 维随机 SPD 矩阵 $\mathbf{A}=\mathbf{B}^\top\mathbf{B}+\mathbf{I}_{10}$，用 Cholesky 分解 $\mathbf{A}=\mathbf{LL}^\top$ 采样 $\mathbf{x}=\mathbf{L}^{-\top}\mathbf{z}$（$\mathbf{z}\sim\mathcal{N}(\mathbf{0},\mathbf{I}_{10})$），$N=10^6$ 时经验二阶矩与 $\mathbf{A}^{-1}$ 的最大误差通常在 $10^{-3}$ 量级，随机四阶矩与 Wick 公式（21.20）吻合度同样稳定在 $10^{-3}$ 量级；
2. 网格求积在 $d=6$ 时仅每维 $10$ 点就暴涨至 $10^6$ 次函数求值（若每维取 $20$ 点高达 $6.4\times 10^7$ 次，彻底指数爆炸——**维数灾难**），而蒙特卡洛固定 $N=10^5$ 的相对误差始终稳定在 $\sim O(1/\sqrt{N}) \approx 10^{-3}$ 左右，与维度 $d$ 无关！

</details>
