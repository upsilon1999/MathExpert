# 第 19 章：$\mathbb{R}^n$ 的度量拓扑与高维反直觉几何

---

## 1. 章节导读与知识坐标

- **前置依赖**：
  - [第 03 章：求和、连乘、渐近分析与组合计数](./ch03_sums_asymptotics_combinatorics.md)（Stirling 阶乘近似）
  - [第 05 章：数列极限、级数收敛与自然常数 $e$](./ch05_sequences_series_e.md)（Bolzano-Weierstrass 定理、Cauchy 准则与 Cantor 区间套）
  - [第 06 章：函数极限、连续性与 Lipschitz 连续](./ch06_limits_continuity_lipschitz.md)（一维闭区间三大定理：有界/EVT/IVT/Heine-Cantor 一致连续）
  - [第 07 章：一元微分学、中值定理与泰勒展开](./ch07_differentiation_mvt_taylor.md)（Young 不等式 $ab \le \frac{a^p}{p} + \frac{b^q}{q}$）
  - [第 09 章：特殊函数、含参变量积分与 Dirac $\delta$](./ch09_special_functions_leibniz_dirac.md)（高斯积分 $\int_{-\infty}^\infty e^{-x^2}dx=\sqrt{\pi}$、Gamma 函数 $\Gamma(z)$ 与 Beta-Gamma 桥梁）
  - [第 14 章：内积空间、正交投影与 QR 分解](./ch14_inner_product_orthogonality_qr.md)（Cauchy-Schwarz 不等式与 $L_2$ 范数）
  - [第 18 章：高级矩阵乘积与多重线性代数（张量）](./ch18_kronecker_hadamard_tensors.md)（低秩张量集合不封闭引发边境秩灾难的拓扑伏笔）
- **本章核心问题**：
  1. 当我们从一维实轴 $\mathbb{R}$ 跃迁到高维欧氏空间 $\mathbb{R}^n$，“开区间/闭区间”的严格高维继任者是什么？为什么读论文时定理开头总是雷打不动地写着“**设 $\mathcal{X} \subset \mathbb{R}^n$ 为非空紧凸集（Compact Convex Set），$f: \mathcal{X}\to\mathbb{R}$ 连续**”？而且在 $\mathbb{R}^n$ 里换一把尺子（从 $L_2$ 换成 $L_1$ 或 $L_\infty$）为什么丝毫不改变收敛、开闭与紧性？
  2. 当空间维度 $d$ 从二维平面一路飙升到 $d = 2000$，我们的三维视觉直觉会惨遭怎样的粉碎？**为什么 $d$ 维单位球的体积在 $d = 5$ 达到顶峰后竟然坍缩归零？为什么高维球体几乎是“全空心肥皂泡”，且在其中随便挑两个方向几乎必然互相垂直？**
- **本章知识清单**：
  - **$L_p$ 范数家族（$1 \le p \le \infty$）与核心不等式**：范数三公理、$0<p<1$ 非凸/非范数反例、借 Ch 07 Young 不等式严证**有限维 Hölder 不等式**与 **Minkowski 不等式**、$L_p$ 范数单调嵌套与精确维度换算；
  - **$\mathbb{R}^n$ 度量拓扑基石**：开球/闭球、内点/内部、开集与闭集（正式闭环 Ch 18 矩阵低秩集闭 vs 高阶张量低秩集非闭！）、闭包与边界、坐标等价收敛、$\mathbb{R}^n$ 完备性与**多维 Bolzano-Weierstrass 定理**；
  - **紧集与三大核心定理**：序列紧与开覆盖紧、**Heine-Borel 定理（紧 $\iff$ 有界闭）完整零跳步证明**、多元连续性的开/闭原像刻画、**多元极值定理（EVT）**与**多元 Heine-Cantor 一致连续定理**，以及**有限维范数等价性定理完整证明**；
  - **连通性与道路连通性**：连通/道路连通定义、凸 $\implies$ 道路连通 $\implies$ 连通、**多元介值定理（IVT）**及拓扑学家正弦曲线反例；
  - **高维反直觉几何四重奏**：用 Ch 09 高斯积分与 $\Gamma(z)$ 严证 **$d$ 维单位球体积精确公式 $V_d(1) = \frac{\pi^{d/2}}{\Gamma(d/2+1)}$**、$d=5$ 达峰与 Stirling 超指数坍缩、**薄壳集中效应（$1-(1-\varepsilon)^d \to 1$）**、**赤道集中与高斯薄壳半径 $r^*=\sqrt{d-1}$**，以及**高维随机向量几乎正交（$\mathrm{RMS}(\cos\theta)=1/\sqrt{d}$）**。

---

## 2. 从已知出发（平滑过渡）

欢迎来到 **第 4 卷《多元微积分、向量分析与矩阵微积分》**！

在前三卷里，我们已经把“一维实分析”（卷 2）与“有限维线性代数”（卷 3）磨砺成了两把极其锋利的宝剑。然而，只要把函数自变量从一元 $x \in \mathbb{R}$ 换成多元向量 $\mathbf{x} \in \mathbb{R}^n$，立刻会撞上两堵必须先打通的墙：

1. **一维“区间”失效了**：在 Ch 06 中，极值定理（EVT）、介值定理（IVT）和一致连续定理全靠“**闭区间 $[a, b]$**”撑腰。可在三维空间 $\mathbb{R}^3$ 里，集合可以是圆盘、球面、双曲线、甜甜圈，甚至是 Ch 18 见过的“所有秩 $\le 2$ 的 $2\times 2\times 2$ 张量集合”！究竟哪一类高维集合配得上接过“闭区间 $[a, b]$”的衣钵，保证连续函数必有最大最小值？——答案就是**紧集（Compact Set）**，而“一刀切”判定紧集的利器就是 **Heine-Borel 定理**！
2. **三维直觉在高维彻底背叛了我们**：我们对圆、球体、立方体、夹角的全部直觉都长在 $d = 2, 3$ 的摇篮里。当你在 $d = 1000$ 维空间里想象一个“单位球”时，如果你还把它脑补成一颗实心苹果，那你将会对现代概率、高维统计和优化论文里的所有现象满头雾水——事实上，高维球体不仅体积小到几乎为零，而且质量几乎全部挤在表面 $1\%$ 的薄皮里，且任意两个随机方向几乎都夹着 $90^\circ$ 直角！

本章的任务，就是先用最严谨的拓扑语言给 $\mathbb{R}^n$ 搭好分析地基，再带你亲手推演高维空间的四大震撼奇观。

---

## 3. 核心直觉与几何图像（Intuition First）

先在脑海里刻下四幅极具穿透力的几何图像：

1. **$L_p$ 单位球 = 随 $p$ 充气膨胀的几何家族**：
   - 在平面 $\mathbb{R}^2$ 上，把所有满足 $\|\mathbf{x}\|_p \le 1$ 的点涂黑：
     - $p = 1$ 是一个尖角朝坐标轴的**菱形**（曼哈顿街区能走 1 公里到达的范围）；
     - $p = 2$ 鼓成大家最熟悉的**圆形**；
     - $p = 4, 10, \dots$ 越吹越胖，四角越来越方；
     - $p = \infty$ 彻底贴满正方形 $[-1,1]^2$！
   - 反过来，如果往回放气让 $p < 1$（例如 $p = 0.5$），四条边会**向内凹陷成四角星**——任意连起两个顶点 $(1,0)$ 和 $(0,1)$，连线中点 $(0.5, 0.5)$ 竟然跑到了星形外面！**失去凸性，三角不等式瞬间崩塌，它就不再是范数！**
2. **开集 = “处处留有安全缓冲区”，闭集 = “不让任何极限溜走”**：
   - 站在**开集**里任何一点，你往四周伸开双臂画一个足够小的泡泡，整个泡泡都稳稳留在集合内（绝不会踩在悬崖边上）。
   - 站在**闭集**里，无论你沿着集合里的点列怎么无限逼近某个目的地，终点永远被死死关在集合里（绝对不会像 Ch 18 的秩 $\le 2$ 张量序列那样，无限逼近一个秩-3 目标却一脚踩空在集合外！）。
   - **紧集（$\mathbb{R}^n$ 中的有界闭集）** = “既关得住门（闭），又跑不远（有界）”的铁牢笼：任何点列困在里面都无处可逃，必定在某处扎堆聚拢（存在收敛子列）！
3. **有限维范数等价 = “方泡泡里总能套圆泡泡，圆泡泡里总能套方泡泡”**：
   - 在 $\mathbb{R}^2$ 上，正方形（$L_\infty$ 球）里总能塞进一个圆（$L_2$ 球），圆里总能塞进一个小正方形。既然“是否靠得足够近”只关心能不能塞进足够小的泡泡，那么不管你用方泡泡、菱形泡泡还是圆泡泡，判断出来的开集、闭集、极限与连续性**100% 完全相同**！
4. **高维空间 = “长满尖刺的海胆”与“几乎全空心的肥皂泡”**：
   - 想象一个边长为 $2$ 的外接正方形 $[-1,1]^2$ 与内切单位圆：原点到圆边界距离 $1$，到正方形尖角距离 $\sqrt{2}\approx 1.41$，尖角只是小小边角料。
   - 升到 $d = 100$ 维：内切球半径依然是 $1$，但外接超立方体 $[-1,1]^{100}$ 有 $2^{100}$ 个尖角，每个尖角离原点远达 $\sqrt{100} = 10$！体积按长度的 $100$ 次方暴涨，于是几乎 $100\%$ 的体积全都涌向了那 $2^{100}$ 个遥远的尖角，中心的单位球小得像一粒尘埃；同时在单位球自身内部，越靠外半径 $r$ 的 $r^{d-1}$ 权重越恐怖，哪怕削掉表面 $1\%$ 的厚度，核心体积也只剩 $0.99^{1000}\approx 0.004\%$——高维球体彻底变成了一只**极薄的肥皂泡**！

---

## 4. 严谨定义、核心定理与无跳步推导（Rigorous Core）

### 4.1 范数公理、$L_p$ 范数家族与有限维 Hölder / Minkowski 不等式

#### 定义 19.1（范数，Norm）
设 $V$ 为数域 $\mathbb{F}$（$\mathbb{R}$ 或 $\mathbb{C}$）上的向量空间。映射 $\|\cdot\|: V \to [0, \infty)$ 称为 $V$ 上的一个**范数（Norm）**——即抽象化的“向量长度尺子”——当且仅当对任意 $\mathbf{x}, \mathbf{y} \in V$ 与 $\alpha \in \mathbb{F}$ 满足三条公理：
1. **正定性（Positive Definiteness）**：$\|\mathbf{x}\| \ge 0$，且 $\|\mathbf{x}\| = 0 \iff \mathbf{x} = \mathbf{0}$；
2. **绝对齐次性（Absolute Homogeneity）**：$\|\alpha\mathbf{x}\| = |\alpha|\,\|\mathbf{x}\|$；
3. **三角不等式（Triangle Inequality）**：$\|\mathbf{x} + \mathbf{y}\| \le \|\mathbf{x}\| + \|\mathbf{y}\|$。

由此立得**反三角不等式（Reverse Triangle Inequality）**：由 $\|\mathbf{x}\| = \|(\mathbf{x}-\mathbf{y})+\mathbf{y}\| \le \|\mathbf{x}-\mathbf{y}\| + \|\mathbf{y}\|$ 得 $\|\mathbf{x}\|-\|\mathbf{y}\| \le \|\mathbf{x}-\mathbf{y}\|$，交换 $\mathbf{x}, \mathbf{y}$ 并合即证：
$$\big|\|\mathbf{x}\| - \|\mathbf{y}\|\big| \;\le\; \|\mathbf{x} - \mathbf{y}\| \tag{19.1}$$

#### 定义 19.2（$L_p$ 范数家族，又称 $\ell_p$ 范数）
对向量 $\mathbf{x} = (x_1, \dots, x_n)^\top \in \mathbb{R}^n$（或 $\mathbb{C}^n$）：
- 当 $1 \le p < \infty$ 时，定义 **$L_p$ 范数**为：
  $$\|\mathbf{x}\|_p := \left(\sum_{i=1}^n |x_i|^p\right)^{1/p}$$
- 当 $p = \infty$ 时，定义 **$L_\infty$ 范数（切比雪夫范数 / 最大值范数）**为：
  $$\|\mathbf{x}\|_\infty := \max_{1 \le i \le n} |x_i|$$

> 💡 **为什么把最大分量记作 $p = \infty$？（极限闭环证明！）**
> 对任意非零 $\mathbf{x} \in \mathbb{R}^n$，设 $M := \|\mathbf{x}\|_\infty = \max_i |x_i| > 0$。因至少有一个分量等于 $M$，而所有 $n$ 个分量均 $\le M$，故对一切 $p > 0$ 恒有双边夹逼：
> $$M = (M^p)^{1/p} \;\le\; \left(\sum_{i=1}^n |x_i|^p\right)^{1/p} \;\le\; (n M^p)^{1/p} = n^{1/p}\,M$$
> 当 $p \to \infty$ 时，$n^{1/p} = e^{(\ln n)/p} \to e^0 = 1$！由 Ch 06 夹逼定理立得 $\lim_{p\to\infty}\|\mathbf{x}\|_p = \|\mathbf{x}\|_\infty$！$\blacksquare$

> ⚠️ **易错陷阱：为什么 $0 < p < 1$（以及所谓的 “$L_0$ 范数”）都不是真正的范数？**
> 1. 当 $0 < p < 1$ 时（如 $p = 0.5$），取 $\mathbf{u} = (1, 0)^\top,\; \mathbf{v} = (0, 1)^\top \in \mathbb{R}^2$，直接计算：
>    $$\|\mathbf{u}\|_p = 1,\quad \|\mathbf{v}\|_p = 1, \qquad \|\mathbf{u} + \mathbf{v}\|_p = (1^p + 1^p)^{1/p} = 2^{1/p} > 2 = \|\mathbf{u}\|_p + \|\mathbf{v}\|_p$$
>    （例如 $p = 0.5$ 时 $\|\mathbf{u}+\mathbf{v}\|_{0.5} = 4 > 2$！）。**三角不等式彻底失效！** 几何上，中点 $\frac{1}{2}(\mathbf{u}+\mathbf{v}) = (\frac{1}{2}, \frac{1}{2})^\top$ 满足 $\|\frac{1}{2}(\mathbf{u}+\mathbf{v})\|_{0.5} = 2 > 1$，直接跑出单位球之外，导致单位球向内凹陷非凸！
> 2. 论文里常俗称的“$\|\mathbf{x}\|_0 := |\{i : x_i \neq 0\}|$（非零元素个数）”违背**绝对齐次性**（$\|2\mathbf{x}\|_0 = \|\mathbf{x}\|_0 \neq 2\|\mathbf{x}\|_0$），它只是一个计数函数，严格数学上绝不是范数！

对 $p = 1$ 和 $p = \infty$，三角不等式由实数绝对值三角不等式逐项相加或取 $\max$ 立刻成立；对 $p = 2$，我们已在 Ch 14 用 Cauchy-Schwarz 证完。但对一般 $1 < p < \infty$，如何严格证明 $\|\mathbf{x}\|_p$ 确实满足三角不等式？这就需要两座核心不等式里程碑：**Hölder 不等式**与 **Minkowski 不等式**！

#### 定理 19.1（有限维 Hölder 不等式，Hölder's Inequality）
设 $1 \le p, q \le \infty$ 是一对**共轭指数（Conjugate Exponents）**，即满足 $\frac{1}{p} + \frac{1}{q} = 1$（约定 $p=1$ 时 $q=\infty$，$p=\infty$ 时 $q=1$）。则对任意 $\mathbf{x}, \mathbf{y} \in \mathbb{C}^n$（或 $\mathbb{R}^n$），恒有：
$$\left|\sum_{i=1}^n x_i y_i\right| \;\le\; \sum_{i=1}^n |x_i|\,|y_i| \;\le\; \|\mathbf{x}\|_p\,\|\mathbf{y}\|_q \tag{19.2}$$
当 $1 < p, q < \infty$ 且 $\mathbf{x}, \mathbf{y}$ 非零时，右侧取等当且仅当存在常数 $c > 0$ 使 $|y_i|^q = c\,|x_i|^p$（$\forall i=1,\dots,n$）；进一步，最左侧也同时取等当且仅当所有 $x_i y_i$ 具有相同的复辐角（实向量下即同号）。

**【零跳步完整证明】**
- **情形 1（端点 $p=1, q=\infty$，对称情形同理）**：因每个 $|y_i| \le \max_k |y_k| = \|\mathbf{y}\|_\infty$，直接放大：
  $$\sum_{i=1}^n |x_i|\,|y_i| \le \sum_{i=1}^n |x_i|\,\|\mathbf{y}\|_\infty = \|\mathbf{x}\|_1\,\|\mathbf{y}\|_\infty$$
- **情形 2（$1 < p, q < \infty$）**：若 $\mathbf{x}=\mathbf{0}$ 或 $\mathbf{y}=\mathbf{0}$，两边皆为 $0$ 平凡成立。下设 $\|\mathbf{x}\|_p > 0,\; \|\mathbf{y}\|_q > 0$。做无量纲归一化：
  $$a_i := \frac{|x_i|}{\|\mathbf{x}\|_p} \ge 0, \qquad b_i := \frac{|y_i|}{\|\mathbf{y}\|_q} \ge 0 \qquad (i = 1, \dots, n)$$
  显然 $\sum_{i=1}^n a_i^p = 1$ 且 $\sum_{i=1}^n b_i^q = 1$。
  对每一项 $(a_i, b_i)$ 调用 **Ch 07 已严证的 Young 不等式** $a_i b_i \le \frac{a_i^p}{p} + \frac{b_i^q}{q}$（取等 $\iff a_i^p = b_i^q$），再从 $i=1$ 到 $n$ 求和：
  $$\frac{\sum_{i=1}^n |x_i|\,|y_i|}{\|\mathbf{x}\|_p\,\|\mathbf{y}\|_q} = \sum_{i=1}^n a_i b_i \;\le\; \frac{1}{p}\sum_{i=1}^n a_i^p + \frac{1}{q}\sum_{i=1}^n b_i^q = \frac{1}{p}\cdot 1 + \frac{1}{q}\cdot 1 = 1$$
  两侧同乘 $\|\mathbf{x}\|_p\|\mathbf{y}\|_q$ 即证式（19.2）！
  取等条件：求和项项取等 $\iff \forall i,\; a_i^p = b_i^q \iff \frac{|x_i|^p}{\|\mathbf{x}\|_p^p} = \frac{|y_i|^q}{\|\mathbf{y}\|_q^q} \iff |y_i|^q = c\,|x_i|^p$（取 $c = \|\mathbf{y}\|_q^q/\|\mathbf{x}\|_p^p > 0$）！$\blacksquare$

*(注：当 $p = q = 2$ 时，Hölder 不等式瞬间退化回 Ch 14 熟悉的 **Cauchy-Schwarz 不等式**！此外，由取等条件立得 $L_p$ 范数的**对偶变分表示**：$\|\mathbf{x}\|_p = \max_{\|\mathbf{y}\|_q \le 1} \mathbf{x}^\top\mathbf{y}$！)*

#### 定理 19.2（有限维 Minkowski 不等式——证明 $L_p$ 确为范数！）
对任意 $1 \le p \le \infty$ 与任意 $\mathbf{x}, \mathbf{y} \in \mathbb{C}^n$（或 $\mathbb{R}^n$），恒满足三角不等式：
$$\|\mathbf{x} + \mathbf{y}\|_p \;\le\; \|\mathbf{x}\|_p + \|\mathbf{y}\|_p \tag{19.3}$$

**【零跳步完整证明】**
$p=1$ 与 $p=\infty$ 已证，现设 $1 < p < \infty$，令 $q := \frac{p}{p-1}$ 为其共轭指数（注意关键代数恒等式 $(p-1)q = p$！）。若 $\mathbf{x}+\mathbf{y}=\mathbf{0}$，左侧为 $0$ 平凡成立；下设 $\|\mathbf{x}+\mathbf{y}\|_p > 0$。
将每一项拆成 $|x_i+y_i|^p = |x_i+y_i|\cdot|x_i+y_i|^{p-1}$，利用绝对值三角不等式 $|x_i+y_i| \le |x_i|+|y_i|$ 并求和：
$$\|\mathbf{x}+\mathbf{y}\|_p^p = \sum_{i=1}^n |x_i+y_i|\,|x_i+y_i|^{p-1} \;\le\; \sum_{i=1}^n |x_i|\,|x_i+y_i|^{p-1} + \sum_{i=1}^n |y_i|\,|x_i+y_i|^{p-1}$$
对右侧两项分别套用 Hölder 不等式（19.2）（第一项为 $|x_i|$，第二项为 $|x_i+y_i|^{p-1}$）：
$$\sum_{i=1}^n |x_i|\,|x_i+y_i|^{p-1} \;\le\; \|\mathbf{x}\|_p \left(\sum_{i=1}^n \big(|x_i+y_i|^{p-1}\big)^q\right)^{1/q} = \|\mathbf{x}\|_p \left(\sum_{i=1}^n |x_i+y_i|^p\right)^{\frac{p-1}{p}} = \|\mathbf{x}\|_p\,\|\mathbf{x}+\mathbf{y}\|_p^{p-1}$$
同理第二项 $\le \|\mathbf{y}\|_p\,\|\mathbf{x}+\mathbf{y}\|_p^{p-1}$。合并两项得：
$$\|\mathbf{x}+\mathbf{y}\|_p^p \;\le\; \big(\|\mathbf{x}\|_p + \|\mathbf{y}\|_p\big)\,\|\mathbf{x}+\mathbf{y}\|_p^{p-1}$$
两边同除以正数 $\|\mathbf{x}+\mathbf{y}\|_p^{p-1}$ 即证 $\|\mathbf{x}+\mathbf{y}\|_p \le \|\mathbf{x}\|_p + \|\mathbf{y}\|_p$！$\blacksquare$

#### 命题 19.1（$L_p$ 范数的单调递减性与紧致维度换算）
对任意 $1 \le p \le r \le \infty$ 与任意 $\mathbf{x} \in \mathbb{R}^n$，必有**最优双边不等式**：
$$\|\mathbf{x}\|_r \;\le\; \|\mathbf{x}\|_p \;\le\; n^{\frac{1}{p} - \frac{1}{r}}\,\|\mathbf{x}\|_r \tag{19.4}$$
（约定 $\frac{1}{\infty} = 0$。常用特例：$\|\mathbf{x}\|_\infty \le \|\mathbf{x}\|_2 \le \|\mathbf{x}\|_1 \le \sqrt{n}\|\mathbf{x}\|_2 \le n\|\mathbf{x}\|_\infty$！）

**【零跳步证明】**
- 若 $\mathbf{x}=\mathbf{0}$ 或 $p=r$ 平凡成立，下设 $\mathbf{x}\neq\mathbf{0}$ 且 $1 \le p < r < \infty$（$r=\infty$ 情形对结果令 $r\to\infty$ 即得）。
- **左侧（$p$ 越大范数越小！）**：令 $u_i := |x_i|/\|\mathbf{x}\|_p$，则每个 $u_i \in [0, 1]$ 且 $\sum_{i=1}^n u_i^p = 1$。因 $r > p$ 且 $u_i \in [0, 1]$，必有 $u_i^r \le u_i^p$！求和得 $\sum_{i=1}^n u_i^r \le \sum_{i=1}^n u_i^p = 1$，两边开 $r$ 次方即得 $\|\mathbf{x}\|_r / \|\mathbf{x}\|_p \le 1 \implies \|\mathbf{x}\|_r \le \|\mathbf{x}\|_p$！（在标准基向量 $\mathbf{e}_1$ 处精确取等！）
- **右侧（维度缩放因子 $n^{\frac{1}{p}-\frac{1}{r}}$）**：令新共轭指数 $s := \frac{r}{p} > 1$，其共轭 $t := \frac{s}{s-1} = \frac{r}{r-p}$（验证 $\frac{1}{s}+\frac{1}{t}=1$）。对向量 $(|x_1|^p,\dots,|x_n|^p)^\top$ 与全 $1$ 向量 $(1,\dots,1)^\top$ 套用 Hölder 不等式（19.2）：
  $$\sum_{i=1}^n |x_i|^p \cdot 1 \;\le\; \left(\sum_{i=1}^n (|x_i|^p)^{r/p}\right)^{p/r} \left(\sum_{i=1}^n 1^{r/(r-p)}\right)^{(r-p)/r} = \left(\sum_{i=1}^n |x_i|^r\right)^{p/r} \cdot n^{1 - \frac{p}{r}}$$
  两边同取 $1/p$ 次幂，即证 $\|\mathbf{x}\|_p \le \|\mathbf{x}\|_r \cdot n^{\frac{1}{p} - \frac{1}{r}}$！（在全 $1$ 向量 $\mathbf{1}_n$ 处精确取等！）$\blacksquare$

---

### 4.2 $\mathbb{R}^n$ 的度量拓扑：开球、开集、闭集、内点、闭包、边界与完备性

在 $\mathbb{R}^n$ 上，我们先采用标准欧氏度量 $d(\mathbf{x}, \mathbf{y}) := \|\mathbf{x} - \mathbf{y}\|_2$（4.3 节将严格证明：换用任何其他范数，下面定义的拓扑完全不变！）。

#### 定义 19.3（开球、闭球与五大拓扑概念）
对任意中心 $\mathbf{x}_0 \in \mathbb{R}^n$ 与半径 $r > 0$：
- **开球（Open Ball）**：$B(\mathbf{x}_0, r) := \{\mathbf{x} \in \mathbb{R}^n : \|\mathbf{x} - \mathbf{x}_0\|_2 < r\}$；
- **闭球（Closed Ball）**：$\bar{B}(\mathbf{x}_0, r) := \{\mathbf{x} \in \mathbb{R}^n : \|\mathbf{x} - \mathbf{x}_0\|_2 \le r\}$。

设 $S \subseteq \mathbb{R}^n$ 为任意子集，其补集记为 $S^c := \mathbb{R}^n \setminus S$：
1. **内点与内部（Interior）**：若存在 $r > 0$ 使 $B(\mathbf{x}, r) \subseteq S$，称 $\mathbf{x}$ 为 $S$ 的内点；所有内点之集称为 $S$ 的**内部**，记作 $\mathrm{int}(S)$（或 $S^\circ$）；
2. **开集（Open Set）**：若 $S$ 的每一点都是内点（即 $S = \mathrm{int}(S)$），称 $S$ 为**开集**；
3. **极限点（聚点，Limit / Accumulation Point）与闭集（Closed Set）**：
   - 若对任意 $r > 0$，去心开球 $B(\mathbf{x}, r)\setminus\{\mathbf{x}\}$ 都与 $S$ 相交（等价于存在 $S$ 中两两异于 $\mathbf{x}$ 的点列收敛于 $\mathbf{x}$），称 $\mathbf{x}$ 为 $S$ 的极限点；
   - 若补集 $S^c$ 是开集，称 $S$ 为**闭集**；
4. **闭包（Closure）**：$S$ 并上它的全部极限点称为 $S$ 的**闭包**，记作 $\overline{S}$（等价于包含 $S$ 的最小闭集，也等价于 $\{\mathbf{x}\in\mathbb{R}^n : \forall r>0,\; B(\mathbf{x},r)\cap S \neq \emptyset\}$）；
5. **边界（Boundary）**：既碰得到 $S$ 又碰得到 $S^c$ 的点的集合，记作 $\partial S$：
   $$\partial S := \big\{\mathbf{x}\in\mathbb{R}^n : \forall r > 0,\; B(\mathbf{x}, r)\cap S \neq \emptyset \text{ 且 } B(\mathbf{x}, r)\cap S^c \neq \emptyset\big\} = \overline{S} \cap \overline{S^c} = \overline{S} \setminus \mathrm{int}(S)$$

#### 命题 19.2（开集、闭集的运算律与序列刻画）
1. **开集公理**：$\emptyset$ 和 $\mathbb{R}^n$ 是开集；**任意多个开集的并仍是开集**；**有限多个开集的交仍是开集**；
2. **闭集对偶律（由 Ch 01 De Morgan 律直接得出！）**：$\emptyset$ 和 $\mathbb{R}^n$ 是闭集；**任意多个闭集的交仍是闭集**；**有限多个闭集的并仍是闭集**；
3. **闭集的序列刻画（读论文最常用判据！）**：
   $$S \text{ 是闭集} \iff \text{对任意收敛于 } \mathbf{x}\in\mathbb{R}^n \text{ 的序列 } \{\mathbf{x}^{(k)}\} \subseteq S,\; \text{必有 } \mathbf{x} \in S$$

**【无跳步证明（以序列刻画与开球开性为例）】**
- **开球 $B(\mathbf{x}_0, R)$ 是开集**：任取 $\mathbf{y} \in B(\mathbf{x}_0, R)$，令安全缓冲半径 $\delta := R - \|\mathbf{y}-\mathbf{x}_0\|_2 > 0$。对任意 $\mathbf{z} \in B(\mathbf{y}, \delta)$，由三角不等式 $\|\mathbf{z}-\mathbf{x}_0\|_2 \le \|\mathbf{z}-\mathbf{y}\|_2 + \|\mathbf{y}-\mathbf{x}_0\|_2 < \delta + \|\mathbf{y}-\mathbf{x}_0\|_2 = R$，故 $B(\mathbf{y}, \delta) \subseteq B(\mathbf{x}_0, R)$！
- **闭集序列刻画**：
  - $(\Rightarrow)$ 设 $S$ 闭（$S^c$ 开），且 $\{\mathbf{x}^{(k)}\}\subseteq S$ 满足 $\mathbf{x}^{(k)} \to \mathbf{x}$。反设 $\mathbf{x} \in S^c$，因 $S^c$ 开，存在 $r>0$ 使 $B(\mathbf{x}, r) \subseteq S^c$，从而 $B(\mathbf{x}, r)\cap S = \emptyset$，但这与“充分大的 $k$ 必有 $\mathbf{x}^{(k)} \in B(\mathbf{x}, r)\cap S$”矛盾！故 $\mathbf{x} \in S$。
  - $(\Leftarrow)$ 反证法：若 $S$ 不闭（$S^c$ 不开），则存在 $\mathbf{x} \in S^c$ 不是 $S^c$ 的内点，即对每个 $k \in \mathbb{N}_+$，开球 $B(\mathbf{x}, 1/k)$ 都不完全含于 $S^c$，故必存在 $\mathbf{x}^{(k)} \in B(\mathbf{x}, 1/k) \cap S$！于是 $\{\mathbf{x}^{(k)}\} \subseteq S$ 且 $\|\mathbf{x}^{(k)}-\mathbf{x}\|_2 < 1/k \to 0$，即 $\mathbf{x}^{(k)} \to \mathbf{x} \notin S$，违背序列封闭性！$\blacksquare$

> ⚠️ **三大必避拓扑陷阱**：
> 1. **“非开即闭”大错特错！** 半开区间 $[0, 1) \subset \mathbb{R}$ **既不是开集，也不是闭集**；而 $\emptyset$ 与 $\mathbb{R}^n$ **既是开集又是闭集**（数学上称作 Clopen 集）。
> 2. **无穷多个开集的交未必开！** 跨章呼应 Ch 01：$\bigcap_{k=1}^\infty \left(-\frac{1}{k}, \frac{1}{k}\right) = \{0\}$ 是单点闭集而非开集！（对偶地，无穷多个闭集的并未必闭：$\bigcup_{k=1}^\infty \left[\frac{1}{k}, 1\right] = (0, 1]$。）
> 3. **正式跨章闭环 Ch 18 的边境秩伏笔！**
>    - 对矩阵集合 $\mathcal{M}_{\le r} := \{\mathbf{A} \in \mathbb{R}^{m\times n} : \mathrm{rank}(\mathbf{A}) \le r\}$：由 Ch 13 矩阵秩第 5 定义，$\mathrm{rank}(\mathbf{A}) \le r \iff \mathbf{A}$ 的所有 $(r+1)\times(r+1)$ 子式（全是矩阵元素的连续多项式！）同时等于 $0$。每个零点集是闭集，有限个闭集的交仍是闭集——因此 **$\mathcal{M}_{\le r}$ 是闭集**！
>    - 反观 Ch 18 定理 18.7 中的 $2\times 2\times 2$ 秩 $\le 2$ 张量集合 $\mathcal{T}_{\le 2}$：我们亲手构造了序列 $\mathcal{T}_k \in \mathcal{T}_{\le 2}$ 满足 $\mathcal{T}_k \to \mathcal{T}$，但极限 $\mathcal{T}$ 的秩跃升为 $3$（$\mathcal{T} \notin \mathcal{T}_{\le 2}$）！由命题 19.2（3）立判：**$\mathcal{T}_{\le 2}$ 不是闭集！** 这就是高阶张量最佳低秩逼近不存在的拓扑根源！

#### 命题 19.3（$\mathbb{R}^n$ 的坐标等价收敛、完备性与多维 Bolzano-Weierstrass 定理）
设 $\{\mathbf{x}^{(k)}\}_{k=1}^\infty$ 为 $\mathbb{R}^n$ 中的向量列，$\mathbf{x}^{(k)} = (x_1^{(k)}, \dots, x_n^{(k)})^\top$，$\mathbf{x} = (x_1, \dots, x_n)^\top$。则：
1. **逐坐标等价收敛**：$\lim_{k\to\infty}\|\mathbf{x}^{(k)} - \mathbf{x}\|_2 = 0 \iff \forall j \in \{1,\dots,n\},\; \lim_{k\to\infty} x_j^{(k)} = x_j$；
2. **完备性（Cauchy 准则）**：$\{\mathbf{x}^{(k)}\}$ 在 $\mathbb{R}^n$ 中收敛 $\iff$ $\{\mathbf{x}^{(k)}\}$ 是 Cauchy 列（即 $\forall \varepsilon>0,\;\exists N$ 使 $k,m>N \implies \|\mathbf{x}^{(k)}-\mathbf{x}^{(m)}\|_2 < \varepsilon$）；
3. **多维 Bolzano-Weierstrass 定理**：$\mathbb{R}^n$ 中任何**有界**向量列（存在 $M>0$ 使 $\forall k,\; \|\mathbf{x}^{(k)}\|_2 \le M$）必存在收敛子列！

**【零跳步证明】**
- （1）由不等式（19.4）的 $p=2, r=\infty$ 情形，对任意 $j$ 有 $|x_j^{(k)}-x_j| \le \|\mathbf{x}^{(k)}-\mathbf{x}\|_\infty \le \|\mathbf{x}^{(k)}-\mathbf{x}\|_2 \le \sqrt{n}\max_{1\le j\le n}|x_j^{(k)}-x_j|$，两边夹逼即证等价！
- （2）同上不等式立知 $\{\mathbf{x}^{(k)}\}$ 是 $\mathbb{R}^n$ 中的 Cauchy 列 $\iff$ 每个坐标实数列 $\{x_j^{(k)}\}$ 是 $\mathbb{R}$ 中的 Cauchy 列 $\xLeftrightarrow{\text{Ch 05}}$ 每个坐标收敛 $\xLeftrightarrow{(1)}$ 向量列收敛！
- （3，**嵌套提取 $n$ 次子列法**）：因 $\|\mathbf{x}^{(k)}\|_2 \le M$，故第 $1$ 坐标数列 $\{x_1^{(k)}\}$ 有界（$|x_1^{(k)}| \le M$）。由 Ch 05 一维 BW 定理，存在下标子列 $\{k_m^{(1)}\}$ 使第 $1$ 坐标收敛于某 $x_1^*$；接着考察该子列的第 $2$ 坐标 $\{x_2^{(k_m^{(1)})}\}$，仍受 $M$ 界定，再从中抽出子子列 $\{k_m^{(2)}\}$ 使第 $2$ 坐标收敛于 $x_2^*$（而第 $1$ 坐标因是收敛列的子列，依然收敛于 $x_1^*$！）。有限次重复 $n$ 步，得到的第 $n$ 层子列 $\{\mathbf{x}^{(k_m^{(n)})}\}$ 全部 $n$ 个坐标同时收敛于 $\mathbf{x}^* = (x_1^*,\dots,x_n^*)^\top$，由（1）知它在 $\mathbb{R}^n$ 中收敛！$\blacksquare$

---

### 4.3 紧集、Heine-Borel 定理、多元连续极值与有限维范数等价性

#### 定义 19.4（开覆盖与紧集，Open Cover & Compact Set）
设 $K \subseteq \mathbb{R}^n$。
- 一族开集 $\{U_\alpha\}_{\alpha \in I}$（指标集 $I$ 可为任意无限集甚至不可数集）若满足 $K \subseteq \bigcup_{\alpha\in I} U_\alpha$，称为 $K$ 的一个**开覆盖（Open Cover）**；
- 若 $K$ 的**每一个**开覆盖都存在有限个成员 $U_{\alpha_1}, \dots, U_{\alpha_m}$ 仍能覆盖 $K$（即 $K \subseteq \bigcup_{j=1}^m U_{\alpha_j}$），称 $K$ 为**（开覆盖）紧集（Compact Set）**；
- 若 $K$ 中的**每一个**序列都存在子列收敛于 $K$ **内部**的某一点，称 $K$ 为**序列紧集（Sequentially Compact Set）**。

#### 定理 19.3（Heine-Borel 定理——$\mathbb{R}^n$ 紧性的完整等价刻画！）
对任意子集 $K \subseteq \mathbb{R}^n$，以下三个命题完全等价：
$$(1)\; K \text{ 是开覆盖紧集} \quad\iff\quad (2)\; K \text{ 是有界闭集（Closed and Bounded）} \quad\iff\quad (3)\; K \text{ 是序列紧集}$$

**【零跳步完整闭环证明】**
- **$(2) \iff (3)$（有界闭 $\iff$ 序列紧）**：
  - $(2)\Rightarrow(3)$：任取序列 $\{\mathbf{x}^{(k)}\}\subseteq K$。因 $K$ 有界，由多维 BW 定理（命题 19.3）存在收敛子列 $\mathbf{x}^{(k_m)} \to \mathbf{x}^* \in \mathbb{R}^n$；再因 $K$ 是闭集，由命题 19.2（3）必有 $\mathbf{x}^* \in K$！故 $K$ 序列紧。
  - $(3)\Rightarrow(2)$：先证有界——反设 $K$ 无界，则对每个 $m \in \mathbb{N}_+$ 可挑出 $\mathbf{x}^{(m)} \in K$ 使 $\|\mathbf{x}^{(m)}\|_2 > m$，其任何子列模长皆趋于 $+\infty$，不可能收敛，矛盾！再证闭——任取收敛序列 $\{\mathbf{x}^{(k)}\}\subseteq K$ 满足 $\mathbf{x}^{(k)} \to \mathbf{x}$，由序列紧性存在子列收敛于某 $\mathbf{y} \in K$；因收敛序列的任何子列必收敛于同一极限，故 $\mathbf{x} = \mathbf{y} \in K$，由命题 19.2（3）知 $K$ 闭！
- **$(1) \Rightarrow (2)$（开覆盖紧 $\implies$ 有界闭）**：
  - **证有界**：构造以原点为心的递增开球族 $\{B(\mathbf{0}, m)\}_{m=1}^\infty$，其并集为整个 $\mathbb{R}^n$，因而是 $K$ 的开覆盖。由（1）存在有限子覆盖 $K \subseteq \bigcup_{j=1}^s B(\mathbf{0}, m_j) = B(\mathbf{0}, M)$（取 $M = \max_j m_j$），故 $K$ 有界！
  - **证闭（即证 $K^c$ 开）**：任取 $\mathbf{y} \in K^c$。对每个 $\mathbf{x} \in K$，因 $\mathbf{x} \neq \mathbf{y}$，令 $r_{\mathbf{x}} := \frac{1}{2}\|\mathbf{x} - \mathbf{y}\|_2 > 0$，则两个开球 $U_{\mathbf{x}} := B(\mathbf{x}, r_{\mathbf{x}})$ 与 $V_{\mathbf{x}} := B(\mathbf{y}, r_{\mathbf{x}})$ 严格不相交（反证：若 $\mathbf{z} \in U_{\mathbf{x}}\cap V_{\mathbf{x}}$，则 $\|\mathbf{x}-\mathbf{y}\|_2 \le \|\mathbf{x}-\mathbf{z}\|_2 + \|\mathbf{z}-\mathbf{y}\|_2 < r_{\mathbf{x}} + r_{\mathbf{x}} = \|\mathbf{x}-\mathbf{y}\|_2$，矛盾！）。显然 $\{U_{\mathbf{x}}\}_{\mathbf{x}\in K}$ 是 $K$ 的开覆盖，由（1）存在有限个点 $\mathbf{x}_1,\dots,\mathbf{x}_s \in K$ 使 $K \subseteq \bigcup_{j=1}^s U_{\mathbf{x}_j}$。现在令 $r := \min_{1\le j\le s} r_{\mathbf{x}_j} > 0$，则开球 $B(\mathbf{y}, r) \subseteq \bigcap_{j=1}^s V_{\mathbf{x}_j}$ 与每一个 $U_{\mathbf{x}_j}$ 都不相交，从而 $B(\mathbf{y}, r) \cap K = \emptyset \implies B(\mathbf{y}, r) \subseteq K^c$！故 $K^c$ 是开集，即 $K$ 是闭集！
- **$(2) \Rightarrow (1)$（有界闭 $\implies$ 开覆盖紧，经典 $2^n$-二分嵌套闭箱反证法！）**：
  - **第一步（先证闭超长方体 $Q_0 = \prod_{j=1}^n [-M, M]$ 是开覆盖紧集）**：反设存在 $Q_0$ 的某个开覆盖 $\mathcal{U} = \{U_\alpha\}$ **没有任何有限子覆盖**。将 $Q_0$ 每一条边（长 $2M$）一分为二，把 $Q_0$ 均匀切割成 $2^n$ 个边长为 $M$ 的小闭箱。若每个小闭箱都能被 $\mathcal{U}$ 的有限个开集覆盖，那么把这 $2^n$ 份有限覆盖拼起来就构成了 $Q_0$ 的有限子覆盖，矛盾！因此至少存在一个小闭箱 $Q_1 \subseteq Q_0$ 也**不能**被 $\mathcal{U}$ 有限覆盖。
  - 不断二分递归，得到一列嵌套闭箱 $Q_0 \supseteq Q_1 \supseteq Q_2 \supseteq \cdots$，其中 $Q_k$ 每边长为 $2M/2^k$（故其内部任意两点距离不超过对角线长 $\mathrm{diam}(Q_k) = \frac{2M\sqrt{n}}{2^k} \to 0$），且每个 $Q_k$ 均无法被 $\mathcal{U}$ 有限覆盖！
  - 在每个 $Q_k$ 中任取一点 $\mathbf{x}^{(k)} \in Q_k$。对任意 $m \ge k$，因 $\mathbf{x}^{(m)}, \mathbf{x}^{(k)} \in Q_k$，故 $\|\mathbf{x}^{(m)}-\mathbf{x}^{(k)}\|_2 \le \frac{2M\sqrt{n}}{2^k} \to 0$，即 $\{\mathbf{x}^{(k)}\}$ 为 Cauchy 列！由 $\mathbb{R}^n$ 完备性（命题 19.3）它收敛于某 $\mathbf{x}^* \in \mathbb{R}^n$；因每个 $Q_k$ 是闭集且含尾部 $\{\mathbf{x}^{(m)}\}_{m\ge k}$，故 $\mathbf{x}^* \in \bigcap_{k=0}^\infty Q_k \subseteq Q_0$！
  - 既知 $\mathbf{x}^* \in Q_0$，必存在开覆盖中的某一个开集 $U_{\alpha_0} \in \mathcal{U}$ 包含 $\mathbf{x}^*$。因 $U_{\alpha_0}$ 开，存在 $\delta > 0$ 使 $B(\mathbf{x}^*, \delta) \subseteq U_{\alpha_0}$。取 $k$ 充分大令 $\frac{2M\sqrt{n}}{2^k} < \delta$，则对任意 $\mathbf{y} \in Q_k$ 均有 $\|\mathbf{y}-\mathbf{x}^*\|_2 \le \mathrm{diam}(Q_k) < \delta$，从而整个 $Q_k \subseteq B(\mathbf{x}^*, \delta) \subseteq U_{\alpha_0}$——$Q_k$ 竟被**单个**开集 $U_{\alpha_0}$ 覆盖了，与构造彻底矛盾！故 $Q_0$ 必为开覆盖紧集！
  - **第二步（推广到任意有界闭集 $K$）**：因 $K$ 有界，存在 $M > 0$ 使 $K \subseteq Q_0 = [-M, M]^n$。任给 $K$ 的一个开覆盖 $\mathcal{U} = \{U_\alpha\}$，因 $K$ 闭，补集 $K^c$ 是开集！于是 $\mathcal{U} \cup \{K^c\}$ 构成了整个闭箱 $Q_0$ 的一个开覆盖。由第一步，存在有限个 $U_{\alpha_1}, \dots, U_{\alpha_m} \in \mathcal{U}$ 使 $Q_0 \subseteq U_{\alpha_1}\cup\cdots\cup U_{\alpha_m}\cup K^c$。因为 $K \cap K^c = \emptyset$，扔掉 $K^c$ 后立得 $K \subseteq \bigcup_{j=1}^m U_{\alpha_j}$！证毕！$\blacksquare$

> ⚠️ **无限维失效重要预告（通往 Ch 30~31 泛函分析）**：
> Heine-Borel 定理是**有限维空间 $\mathbb{R}^n$ 的专属红利**！在无穷维 Hilbert 空间 $\ell^2 = \{(x_1,x_2,\dots): \sum x_k^2 < \infty\}$ 中，闭单位球 $\bar{B}(\mathbf{0}, 1)$ 既闭合又有界，但标准正交基序列 $\mathbf{e}_1, \mathbf{e}_2, \dots \in \bar{B}(\mathbf{0},1)$ 任意两项距离恒为 $\|\mathbf{e}_i - \mathbf{e}_j\|_2 = \sqrt{2}$，绝不可能有任何收敛子列！因此无穷维闭单位球**不紧**！

---

#### 定理 19.4（多元连续映射的拓扑刻画与紧集三大基石定理）
设 $D \subseteq \mathbb{R}^n$，映射 $\mathbf{f}: D \to \mathbb{R}^m$ 在点 $\mathbf{x}_0 \in D$ 连续定义为：$\forall \varepsilon>0,\;\exists \delta>0$ 使 $\mathbf{x}\in D$ 且 $\|\mathbf{x}-\mathbf{x}_0\|_2<\delta \implies \|\mathbf{f}(\mathbf{x})-\mathbf{f}(\mathbf{x}_0)\|_2<\varepsilon$。
1. **开/闭原像拓扑刻画**（对全局定义映射 $\mathbf{f}: \mathbb{R}^n \to \mathbb{R}^m$）：
   $$\mathbf{f} \text{ 处处连续} \iff \text{任意开集 } U \subseteq \mathbb{R}^m \text{ 的原像 } \mathbf{f}^{-1}(U) \text{ 是开集} \iff \text{任意闭集 } F \subseteq \mathbb{R}^m \text{ 的原像 } \mathbf{f}^{-1}(F) \text{ 是闭集}$$
   *(一秒推论：对任意连续函数 $g: \mathbb{R}^n\to\mathbb{R}$，约束集 $\{\mathbf{x}: g(\mathbf{x}) \le c\} = g^{-1}((-\infty, c])$ 与等式集 $\{\mathbf{x}: g(\mathbf{x})=c\} = g^{-1}(\{c\})$ 必为**闭集**；严格不等式集 $\{\mathbf{x}: g(\mathbf{x}) < c\} = g^{-1}((-\infty, c))$ 必为**开集**！)*
2. **连续映射保紧性**：若 $K \subseteq \mathbb{R}^n$ 紧且 $\mathbf{f}: K \to \mathbb{R}^m$ 连续，则像集 $\mathbf{f}(K) \subseteq \mathbb{R}^m$ 仍为紧集！
3. **多元极值定理（Multivariate EVT）**：若 $K \subseteq \mathbb{R}^n$ 非空紧集且 $f: K \to \mathbb{R}$ 连续，则存在 $\mathbf{x}_{\min}, \mathbf{x}_{\max} \in K$ 使 $f(\mathbf{x}_{\min}) \le f(\mathbf{x}) \le f(\mathbf{x}_{\max})$ 对一切 $\mathbf{x}\in K$ 成立！
4. **多元 Heine-Cantor 一致连续定理**：若 $K \subseteq \mathbb{R}^n$ 紧且 $\mathbf{f}: K \to \mathbb{R}^m$ 连续，则 $\mathbf{f}$ 在 $K$ 上**一致连续**！

**【零跳步精炼证明】**
- **证（1）**：$(\Rightarrow)$ 任取开集 $U \subseteq \mathbb{R}^m$ 与 $\mathbf{x}_0 \in \mathbf{f}^{-1}(U)$。因 $\mathbf{f}(\mathbf{x}_0)\in U$ 且 $U$ 开，存在 $\varepsilon>0$ 使 $B(\mathbf{f}(\mathbf{x}_0), \varepsilon) \subseteq U$。由连续性存在 $\delta>0$ 使 $\mathbf{f}(B(\mathbf{x}_0, \delta)) \subseteq B(\mathbf{f}(\mathbf{x}_0), \varepsilon) \subseteq U$，即 $B(\mathbf{x}_0, \delta) \subseteq \mathbf{f}^{-1}(U)$，故 $\mathbf{f}^{-1}(U)$ 开！$(\Leftarrow)$ 任给 $\mathbf{x}_0$ 与 $\varepsilon>0$，开球 $U = B(\mathbf{f}(\mathbf{x}_0), \varepsilon)$ 是开集，故原像 $\mathbf{f}^{-1}(U)$ 开且含 $\mathbf{x}_0$，必存在 $\delta>0$ 使 $B(\mathbf{x}_0,\delta)\subseteq \mathbf{f}^{-1}(U)$，即证连续！闭集等价由 Ch 02 原像保补集 $\mathbf{f}^{-1}(F^c) = (\mathbf{f}^{-1}(F))^c$ 一步得出！
- **证（2，序列紧 3 行秒证！）**：任取像集中序列 $\{\mathbf{y}^{(k)}\} \subseteq \mathbf{f}(K)$，则存在 $\mathbf{x}^{(k)} \in K$ 使 $\mathbf{y}^{(k)} = \mathbf{f}(\mathbf{x}^{(k)})$。因 $K$ 序列紧，存在子列 $\mathbf{x}^{(k_j)} \to \mathbf{x}^* \in K$；由连续性立得 $\mathbf{y}^{(k_j)} = \mathbf{f}(\mathbf{x}^{(k_j)}) \to \mathbf{f}(\mathbf{x}^*) \in \mathbf{f}(K)$！故 $\mathbf{f}(K)$ 序列紧，由定理 19.3 即紧！
- **证（3）**：由（2），$f(K) \subset \mathbb{R}$ 是非空紧集，由 Heine-Borel 知 $f(K)$ 有界且闭，故其上确界 $M = \sup f(K)$ 与下确界 $m = \inf f(K)$ 均有限且属于闭集 $f(K)$ 本身，存在 $\mathbf{x}_{\max}, \mathbf{x}_{\min} \in K$ 取到！
- **证（4，反证法！）**：反设 $\mathbf{f}$ 在 $K$ 上非一致连续，则存在 $\varepsilon_0 > 0$ 与两列点 $\mathbf{x}^{(k)}, \mathbf{y}^{(k)} \in K$ 使 $\|\mathbf{x}^{(k)}-\mathbf{y}^{(k)}\|_2 < 1/k$ 但 $\|\mathbf{f}(\mathbf{x}^{(k)})-\mathbf{f}(\mathbf{y}^{(k)})\|_2 \ge \varepsilon_0$。因 $K$ 序列紧，抽出子列使 $\mathbf{x}^{(k_j)} \to \mathbf{x}^* \in K$，则 $\mathbf{y}^{(k_j)} = \mathbf{x}^{(k_j)} + (\mathbf{y}^{(k_j)}-\mathbf{x}^{(k_j)}) \to \mathbf{x}^*$！由 $\mathbf{f}$ 在 $\mathbf{x}^*$ 处连续，两侧极限差为 $\|\mathbf{f}(\mathbf{x}^*)-\mathbf{f}(\mathbf{x}^*)\|_2 = 0$，与 $\ge \varepsilon_0 > 0$ 彻底矛盾！$\blacksquare$

---

#### 定理 19.5（有限维范数等价性定理，Equivalence of All Norms on $\mathbb{R}^n$）
设 $\|\cdot\|_a$ 与 $\|\cdot\|_b$ 是 $\mathbb{R}^n$ 上的**任意两个范数**。则必定存在仅依赖两范数及维度 $n$ 的正常数 $0 < c \le C < \infty$，使得对**一切** $\mathbf{x} \in \mathbb{R}^n$ 恒有：
$$c\,\|\mathbf{x}\|_a \;\le\; \|\mathbf{x}\|_b \;\le\; C\,\|\mathbf{x}\|_a \tag{19.5}$$

**【零循环完整证明（Heine-Borel + 多元 EVT 的巅峰演出！）】**
等价关系具有传递性（Ch 01），故只需证明：**任意范数 $\|\cdot\|$ 都与欧氏范数 $\|\cdot\|_2$ 等价**（即存在 $0 < m \le M < \infty$ 使 $m\|\mathbf{x}\|_2 \le \|\mathbf{x}\| \le M\|\mathbf{x}\|_2$）！
1. **构造上界常数 $M$（纯代数 + Cauchy-Schwarz）**：将 $\mathbf{x} = \sum_{i=1}^n x_i \mathbf{e}_i$ 用标准基展开，反复应用范数三角不等式、绝对齐次性与 Cauchy-Schwarz 不等式：
   $$\|\mathbf{x}\| = \left\|\sum_{i=1}^n x_i \mathbf{e}_i\right\| \;\le\; \sum_{i=1}^n |x_i|\,\|\mathbf{e}_i\| \;\le\; \left(\sum_{i=1}^n \|\mathbf{e}_i\|^2\right)^{1/2} \left(\sum_{i=1}^n |x_i|^2\right)^{1/2} = M\,\|\mathbf{x}\|_2$$
   其中常数 $M := \sqrt{\sum_{i=1}^n \|\mathbf{e}_i\|^2} > 0$（与 $\mathbf{x}$ 无关！）。
2. **证明函数 $\varphi(\mathbf{x}) := \|\mathbf{x}\|$ 在 $(\mathbb{R}^n, \|\cdot\|_2)$ 上连续**：由反三角不等式（19.1）与第一步上界：
   $$\big|\varphi(\mathbf{x}) - \varphi(\mathbf{y})\big| = \big|\|\mathbf{x}\| - \|\mathbf{y}\|\big| \;\le\; \|\mathbf{x} - \mathbf{y}\| \;\le\; M\,\|\mathbf{x} - \mathbf{y}\|_2$$
   它不仅是连续的，更是全局 **$M$-Lipschitz 连续**的！
3. **借助紧球面 $S^{n-1}$ 构造正下界常数 $m$**：考虑欧氏单位球面 $S^{n-1} := \{\mathbf{u} \in \mathbb{R}^n : \|\mathbf{u}\|_2 = 1\}$。它是连续函数 $\mathbf{u}\mapsto\|\mathbf{u}\|_2$ 的单点闭原像（故闭），且被半径 $1$ 界定（故有界）；由 **Heine-Borel 定理（定理 19.3）**，$S^{n-1}$ 是非空**紧集**！
   由 **多元极值定理（定理 19.4）**，连续函数 $\varphi(\mathbf{u}) = \|\mathbf{u}\|$ 在紧集 $S^{n-1}$ 上必在某点 $\mathbf{u}^* \in S^{n-1}$ 达到全局最小值：
   $$m := \min_{\mathbf{u} \in S^{n-1}} \|\mathbf{u}\| = \|\mathbf{u}^*\|$$
   因为 $\|\mathbf{u}^*\|_2 = 1 \implies \mathbf{u}^* \neq \mathbf{0}$，由范数的正定性公理必有 **$m > 0$**！
4. **齐次伸缩至全空间**：当 $\mathbf{x} = \mathbf{0}$ 时不等式平凡成立；对任意 $\mathbf{x} \neq \mathbf{0}$，令单位向量 $\mathbf{u} := \frac{\mathbf{x}}{\|\mathbf{x}\|_2} \in S^{n-1}$，则 $m \le \left\|\frac{\mathbf{x}}{\|\mathbf{x}\|_2}\right\| = \frac{\|\mathbf{x}\|}{\|\mathbf{x}\|_2} \le M$，两侧同乘 $\|\mathbf{x}\|_2$ 即证 $m\|\mathbf{x}\|_2 \le \|\mathbf{x}\| \le M\|\mathbf{x}\|_2$！$\blacksquare$

> 💡 **定理 19.5 的深远拓扑意义 vs 高维警示**：
> - **拓扑大一统**：对任何固定维度 $n$，你在 $\mathbb{R}^n$ 中使用 $L_1$、$L_2$、$L_\infty$ 还是正定二次型范数 $\|\mathbf{x}\|_{\mathbf{A}} = \sqrt{\mathbf{x}^\top\mathbf{A}\mathbf{x}}$，所定义的开集、闭集、紧集、收敛性与连续性**全部一模一样**！
> - **⚠️ 维度警钟**：常数 $c, C$ **严重依赖维度 $n$**（例如 $\|\mathbf{x}\|_1 \le \sqrt{n}\|\mathbf{x}\|_2$）！当 $n \to \infty$ 时，不同范数之间的比值可以发散到无穷大——这既解释了为何无穷维空间中范数不再等价，也直接引爆了 4.5 节的高维反直觉几何！

---

### 4.4 连通性（Connectedness）与道路连通性（Path-Connectedness）

一维闭区间 $[a, b]$ 还有一个魔力：没有断裂（介值定理 IVT 的根基）。推广到 $\mathbb{R}^n$，我们有两个精细的“不分裂”概念：

#### 定义 19.5（连通与道路连通）
设 $S \subseteq \mathbb{R}^n$：
1. **不连通与连通（Connected）**：若存在两个开集 $U, V \subseteq \mathbb{R}^n$ 满足 $(S\cap U)\neq\emptyset$、$(S\cap V)\neq\emptyset$、$(S\cap U)\cap(S\cap V)=\emptyset$ 且 $S \subseteq U \cup V$（即能把 $S$ 干净利落地切成两个互不粘连的非空碎片），称 $S$ 为**不连通集**；否则称 $S$ 为**连通集（Connected Set）**。
2. **道路连通（Path-Connected）**：若对任意两点 $\mathbf{a}, \mathbf{b} \in S$，都存在连续曲线（道路）$\gamma: [0, 1] \to S$ 使得 $\gamma(0) = \mathbf{a}$ 且 $\gamma(1) = \mathbf{b}$，称 $S$ 为**道路连通集**。

#### 命题 19.4（蕴含阶梯与多元介值定理）
1. **蕴含阶梯**：**凸集 $\implies$ 道路连通集 $\implies$ 连通集**（对凸集，直接取直线段 $\gamma(t) = (1-t)\mathbf{a} + t\mathbf{b} \subseteq S$ 即证道路连通！）；
2. **连续映射保连通性与多元介值定理（Generalized IVT）**：若 $S \subseteq \mathbb{R}^n$ 连通且 $f: S \to \mathbb{R}$ 连续，则像集 $f(S) \subseteq \mathbb{R}$ 仍连通（即 $f(S)$ 必为一个实数区间！）：对任意 $\mathbf{a}, \mathbf{b} \in S$ 与任意介于 $f(\mathbf{a})$ 和 $f(\mathbf{b})$ 之间的实数 $c$，必存在 $\mathbf{z} \in S$ 使 $f(\mathbf{z}) = c$！

**【零跳步证明】**
- **道路连通 $\implies$ 连通**：反设道路连通集 $S$ 被开集 $U, V$ 切成了两个非空互不相交碎片 $S\cap U$ 与 $S\cap V$。任取 $\mathbf{a}\in S\cap U$ 与 $\mathbf{b}\in S\cap V$，由道路连通存在连续道路 $\gamma:[0,1]\to S$ 连接 $\mathbf{a}$ 与 $\mathbf{b}$。定义集合 $A := \{t\in[0,1] : \gamma(t)\in U\} = \gamma^{-1}(U)$ 与 $B := \gamma^{-1}(V)$。由连续性，两原像在 $[0,1]$ 中皆为相对开集、互不相交、非空（$0\in A, 1\in B$）且并集为 $[0,1]$。令 $t^* := \sup A \in [0,1]$：若 $t^* \in A$，因 $A$ 相对开且 $t^*<1$，右侧还有点在 $A$ 内，违背上确界定义；若 $t^* \in B$，因 $B$ 相对开且 $t^*>0$，左侧一小段全在 $B$ 内不含 $A$ 的点，同样违背上确界 $\varepsilon$-刻画（Ch 02）！矛盾！故必连通！
- **多元 IVT**：反设 $f(\mathbf{a}) < c < f(\mathbf{b})$ 但 $c \notin f(S)$。取开集 $U := f^{-1}((-\infty, c))$ 与 $V := f^{-1}((c, +\infty))$（实为在 $S$ 上的相对开集，因 $f$ 连续，由定理 19.4（1）），二者非空（分别含 $\mathbf{a}, \mathbf{b}$）、互不相交且覆盖 $S$，与 $S$ 连通矛盾！$\blacksquare$

> ⚠️ **经典反例（连通 $\not\implies$ 道路连通！）**：
> **拓扑学家的正弦曲线（Topologist's Sine Curve）** $S = \{(x, \sin(1/x)) : 0 < x \le 1\} \cup \{(0, y) : -1 \le y \le 1\}$ 是**连通集**（因它是连通曲线的闭包），却**不是道路连通集**（任何试图从右侧曲线走到纵轴 $(0,0)$ 的连续道路都会在 $x\to 0^+$ 处遭遇 $\sin(1/x)$ 剧烈震荡而断裂！）。好消息是：**对 $\mathbb{R}^n$ 中的开集而言，连通 $\iff$ 道路连通！**（因为任意点的可达集及其补集都可用局部开球圆盘内的直线段延拓，皆为开集！）

---

### 4.5 高维反直觉几何：球体积公式、薄壳集中、赤道集中与近似正交

现在，让我们用前面积累的全部纯数学武器（Ch 03 Stirling 近似、Ch 07 微分极值、Ch 09 高斯积分与 $\Gamma(z)$），亲手掀开高维几何令人屏息的四大奇观！

#### 定理 19.6（$d$ 维欧氏球体积与超球面面积精确公式）
记 $d$ 维欧氏空间中半径为 $R$ 的闭球 $\bar{B}_d(R) := \{\mathbf{x}\in\mathbb{R}^d : \|\mathbf{x}\|_2 \le R\}$ 的 $d$ 维体积为 $V_d(R)$，单位超球面 $S^{d-1} := \{\mathbf{x}\in\mathbb{R}^d : \|\mathbf{x}\|_2 = 1\}$ 的 $(d-1)$ 维表面积为 $S_{d-1}(1)$。则：
$$V_d(R) = V_d(1)\,R^d, \qquad V_d(1) = \frac{\pi^{d/2}}{\Gamma\!\left(\frac{d}{2} + 1\right)}, \qquad S_{d-1}(1) = \frac{2\pi^{d/2}}{\Gamma\!\left(\frac{d}{2}\right)} \tag{19.6}$$

**【零跳步优雅推导（巧用 Ch 09 高斯积分与 $\Gamma(z)$，无循环！）】**
*(注：关于多元重积分的严格 Fubini 换序与球坐标雅可比基础将在 Ch 21 完整补全，这里利用径向同心球壳切片直觉即可给出无比凝练精确的推导！)*
1. **伸缩齐次律**：将每个坐标拉伸 $R$ 倍，超立方体微元体积缩放 $R^d$ 倍，故必有 $V_d(R) = V_d(1)R^d$，且半径 $r$ 处极薄球壳 $[r, r+dr]$ 的体积微元为 $dV = V_d'(r)\,dr = d\,V_d(1)\,r^{d-1}\,dr = S_{d-1}(1)\,r^{d-1}\,dr$，立得基本关系：
   $$S_{d-1}(1) = d\,V_d(1) \tag{19.7}$$
2. **用两种方法计算 $d$ 维高斯积分 $I_d := \int_{\mathbb{R}^d} e^{-\|\mathbf{x}\|_2^2}\,d\mathbf{x}$**：
   - **方法一（按直角坐标分离变量，调用 Ch 09 高斯积分 $\int_{-\infty}^\infty e^{-x^2}dx = \sqrt{\pi}$）**：
     $$I_d = \int_{\mathbb{R}^d} e^{-(x_1^2 + x_2^2 + \cdots + x_d^2)}\,dx_1\cdots dx_d = \prod_{j=1}^d \left(\int_{-\infty}^\infty e^{-x_j^2}\,dx_j\right) = (\sqrt{\pi})^d = \pi^{d/2}$$
   - **方法二（按径向同心球壳积分，调用 Ch 09 Gamma 函数定义！）**：因被积函数 $e^{-\|\mathbf{x}\|_2^2} = e^{-r^2}$ 仅依赖半径 $r = \|\mathbf{x}\|_2$，故在半径 $r$ 的薄球壳上恒定：
     $$I_d = \int_0^\infty e^{-r^2}\,S_{d-1}(1)\,r^{d-1}\,dr$$
     作换元 $t = r^2$（则 $r = t^{1/2},\; dr = \frac{1}{2}t^{-1/2}\,dt$）：
     $$I_d = S_{d-1}(1) \int_0^\infty e^{-t}\,t^{\frac{d-1}{2}}\cdot\frac{1}{2}t^{-\frac{1}{2}}\,dt = \frac{1}{2}S_{d-1}(1)\int_0^\infty t^{\frac{d}{2}-1}e^{-t}\,dt = \frac{1}{2}S_{d-1}(1)\,\Gamma\!\left(\frac{d}{2}\right)$$
3. **两式联立秒出闭式**：令 $\frac{1}{2}S_{d-1}(1)\Gamma(d/2) = \pi^{d/2}$，立刻解出 $S_{d-1}(1) = \frac{2\pi^{d/2}}{\Gamma(d/2)}$！再代入式（19.7）与 Ch 09 Gamma 递推律 $\frac{d}{2}\Gamma(\frac{d}{2}) = \Gamma(\frac{d}{2}+1)$：
   $$V_d(1) = \frac{S_{d-1}(1)}{d} = \frac{\pi^{d/2}}{\frac{d}{2}\Gamma\!\left(\frac{d}{2}\right)} = \frac{\pi^{d/2}}{\Gamma\!\left(\frac{d}{2}+1\right)}$$
   检验低维锚点：$V_1(1)=\frac{\sqrt{\pi}}{\Gamma(3/2)}=\frac{\sqrt{\pi}}{\sqrt{\pi}/2}=2$（线段 $[-1,1]$ 长）；$V_2(1)=\frac{\pi}{\Gamma(2)}=\pi$（圆面积）；$V_3(1)=\frac{\pi^{3/2}}{\Gamma(5/2)}=\frac{4}{3}\pi$（球体积）——分毫不差！$\blacksquare$

---

#### 高维反直觉几何的四大定量奇观

##### 奇观一：单位球体积 $d = 5$ 达峰后超指数坍缩归零！
将 Ch 03 & Ch 08 已严证的 **Stirling 渐近公式** $\Gamma(z+1) \sim \sqrt{2\pi z}\left(\frac{z}{e}\right)^z$ 代入 $z = d/2$：
$$V_d(1) \;\sim\; \frac{\pi^{d/2}}{\sqrt{\pi d}\left(\frac{d}{2e}\right)^{d/2}} = \frac{1}{\sqrt{\pi d}}\left(\frac{2\pi e}{d}\right)^{d/2} \;\xrightarrow{d \to \infty}\; 0 \tag{19.8}$$
因为底数 $\frac{2\pi e}{d} \approx \frac{17.08}{d}$ 一旦 $d \ge 18$ 就小于 $1$，再取 $d/2$ 次方呈**超指数级崩塌**！
更惊人的是单位球与外接超立方体 $[-1, 1]^d$（体积 $2^d$）的占比：
$$\frac{V_d(1)}{2^d} \;\sim\; \frac{1}{\sqrt{\pi d}}\left(\frac{\pi e}{2d}\right)^{d/2} \qquad \left(d=20\text{ 时仅为 } 2.46\times 10^{-8}!\right)$$
高维超立方体的体积几乎 $100\%$ 逃逸到了离原点远达 $\sqrt{d}$ 的 $2^d$ 个遥远尖角之中！

##### 奇观二：球体“薄壳集中（Soap-Bubble Concentration）”
在半径 $R = 1$ 的 $d$ 维球中，紧贴表面、厚度仅为 $\varepsilon \in (0, 1)$ 的外层薄壳（半径介于 $1-\varepsilon$ 与 $1$ 之间）所占体积比例为：
$$\frac{V_d(1) - V_d(1 - \varepsilon)}{V_d(1)} = 1 - (1 - \varepsilon)^d \tag{19.9}$$
利用我们在 Ch 07 凸性中熟知的基本不等式 $1 - \varepsilon \le e^{-\varepsilon}$（因为 $e^{-x}$ 凸，切线 $1-x$ 在下方！），立得内核剩余体积的指数级衰减上界：
$$\frac{V_d(1-\varepsilon)}{V_d(1)} = (1 - \varepsilon)^d \;\le\; e^{-\varepsilon d} \;\xrightarrow{d \to \infty}\; 0$$
哪怕只剥下最外层 **$\varepsilon = 1\%$** 的极薄表皮，只要维度达到 $d = 1000$，内核体积就萎缩到不足 $0.99^{1000} \approx 4.32\times 10^{-5}$——**超过 $99.995\%$ 的体积全部贴在 $1\%$ 厚的肥皂泡表皮上！**

##### 奇观三：球面“赤道集中”与高维标准高斯“薄壳环”
1. **球面赤道集中**：把单位超球面 $S^{d-1}$ 按第 $1$ 坐标 $x_1 = t \in [-1, 1]$ 横切成无限薄的纬度圈切片！在高度 $x_1 = t$ 处，截面是半径 $r(t) = \sqrt{1-t^2}$ 的 $(d-2)$ 维超球面（面积 $\propto (1-t^2)^{(d-2)/2}$），而球面弧长倾斜微元为 $ds = \frac{dt}{\sqrt{1-t^2}}$，相乘得到纬度带微元面积 $\propto (1-t^2)^{(d-3)/2}\,dt$！归一化（令 $u = t^2$ 化为 Ch 09 Beta 函数 $B\!\left(\frac{1}{2}, \frac{d-1}{2}\right) = \frac{\sqrt{\pi}\,\Gamma((d-1)/2)}{\Gamma(d/2)}$）即得 $S^{d-1}$ 上均匀随机点第 $1$ 坐标 $x_1$ 的**精确边缘密度**：
   $$p_d(t) = \frac{\Gamma(d/2)}{\sqrt{\pi}\,\Gamma\!\left(\frac{d-1}{2}\right)}\,(1 - t^2)^{\frac{d-3}{2}}, \qquad t \in [-1, 1] \tag{19.10}$$
   因为 $1 - t^2 \le e^{-t^2}$，所以 $(1-t^2)^{\frac{d-3}{2}} \le e^{-\frac{d-3}{2}t^2}$——只要离开赤道 $t = 0$ 超过 $O(1/\sqrt{d})$ 的微小距离，球面面积密度立刻呈高斯级断崖暴跌！整个高维球面的表面积几乎全部锁死在任意赤道周围宽度仅 $O(1/\sqrt{d})$ 的极窄腰带上！
2. **高维标准高斯“空心薄壳环”**：考察 $d$ 维标准高斯密度 $p(\mathbf{x}) = (2\pi)^{-d/2}e^{-\|\mathbf{x}\|_2^2/2}$。虽然密度函数在原点 $\mathbf{x}=\mathbf{0}$ 处取到全局最高峰，但把所有半径为 $r$ 的球壳累加后，半径分布的径向质量密度正比于：
   $$g_d(r) := r^{d-1} e^{-r^2/2} \qquad (r > 0)$$
   取对数求导找极大值：$(\ln g_d(r))' = \frac{d-1}{r} - r = 0 \implies$ 唯一全局峰值位于 **$r^* = \sqrt{d-1} \approx \sqrt{d}$**！（原点附近虽然密度高，但球壳面积 $r^{d-1}$ 几乎为零，根本装不下任何质量！见例题 19.3，该薄壳厚度恒为 $O(1)$，与维度 $d$ 无关！）

##### 奇观四：高维随机向量几乎处处相互正交（Almost-Orthogonality）
在单位超球面 $S^{d-1}$ 上独立均匀随机抽取两个单位向量 $\mathbf{u}, \mathbf{v}$，它们的夹角 $\theta = \arccos(\mathbf{u}^\top\mathbf{v}) \in [0, \pi]$ 满足怎样的分布？
1. **旋转对称降维**：由于均匀分布具有旋转不变性，不妨先固定 $\mathbf{u} = \mathbf{e}_1 = (1, 0, \dots, 0)^\top$，于是夹角余弦 $\cos\theta = \mathbf{u}^\top\mathbf{v} = v_1$ 恰好完全服从赤道密度式（19.10）！
2. **两行零积分秒算精确二阶矩（对称性魔术！）**：因 $\mathbf{v} = (v_1,\dots,v_d)^\top \in S^{d-1}$ 满足 $\sum_{i=1}^d v_i^2 \equiv 1$，且 $d$ 个坐标的分布完全对称，故所有 $\mathbb{E}[v_i^2]$ 相等：
   $$1 = \mathbb{E}\!\left[\sum_{i=1}^d v_i^2\right] = \sum_{i=1}^d \mathbb{E}[v_i^2] = d\,\mathbb{E}[v_1^2] \;\implies\; \mathbb{E}[\cos^2\theta] = \frac{1}{d}, \qquad \mathrm{RMS}(\cos\theta) = \frac{1}{\sqrt{d}} \tag{19.11}$$
3. **夹角 $\theta$ 本身的精确密度**：作代换 $t = \cos\theta$（$|dt| = \sin\theta\,d\theta$），注意到 $(1 - \cos^2\theta)^{(d-3)/2}\sin\theta = (\sin\theta)^{d-2}$！立得无比优雅的闭式：
   $$p_\Theta(\theta) = \frac{\Gamma(d/2)}{\sqrt{\pi}\,\Gamma\!\left(\frac{d-1}{2}\right)}\,(\sin\theta)^{d-2}, \qquad \theta \in [0, \pi] \tag{19.12}$$
   当 $d = 2000$ 时，$(\sin\theta)^{1998}$ 在 $\theta = 90^\circ$ 处巍峨矗立如一根针，只要偏离直角仅仅 $5^\circ$，$\sin(85^\circ)^{1998} \approx (0.99619)^{1998} \approx 4.9\times 10^{-4}$——**高维空间里随便抓两个随机方向，几乎 $100\%$ 相互垂直！**

---

## 5. 经典手算例题精讲（Worked Examples）

### 例题 19.1（$L_p$ 范数链计算与 Hölder 不等式精确取等对偶向量构造）
设三维实向量 $\mathbf{x} = (1, -2, 2)^\top \in \mathbb{R}^3$：
1. 计算 $\|\mathbf{x}\|_\infty,\; \|\mathbf{x}\|_3,\; \|\mathbf{x}\|_2,\; \|\mathbf{x}\|_1$，验证单调嵌套链与紧致维度换算（19.4）；
2. 对 $p = 3$（共轭指数 $q = 3/2$），显式构造满足 $\|\mathbf{y}^*\|_{3/2} = 1$ 的单位对偶向量 $\mathbf{y}^*$，使内积 $\langle \mathbf{x}, \mathbf{y}^*\rangle$ 精准取满 Hölder 上界 $\|\mathbf{x}\|_3$。

**【分步手推解答】**
1. **逐一计算各阶范数**：
   - $\|\mathbf{x}\|_\infty = \max\{1, 2, 2\} = 2$；
   - $\|\mathbf{x}\|_3 = (1^3 + 2^3 + 2^3)^{1/3} = 17^{1/3} \approx 2.5713$；
   - $\|\mathbf{x}\|_2 = \sqrt{1^2 + (-2)^2 + 2^2} = \sqrt{9} = 3$；
   - $\|\mathbf{x}\|_1 = 1 + 2 + 2 = 5$。
   核验式（19.4）（$n = 3$）：
   $$2 = \|\mathbf{x}\|_\infty \le 2.5713 = \|\mathbf{x}\|_3 \le 3 = \|\mathbf{x}\|_2 \le 5 = \|\mathbf{x}\|_1 \le 3\sqrt{3} \approx 5.1962 = \sqrt{3}\|\mathbf{x}\|_2 \le 6 = 3\|\mathbf{x}\|_\infty$$
   全部严格成立！
2. **构造 Hölder 精确取等向量 $\mathbf{y}^*$**：
   由定理 19.1 取等充要条件：
   - 符号须与 $x_i$ 一致（使 $x_i y_i^* \ge 0$）：$\mathrm{sgn}(\mathbf{y}^*) = (+1, -1, +1)^\top$；
   - 幅值须满足 $|y_i^*|^q = c\,|x_i|^p \implies |y_i^*| \propto |x_i|^{p/q} = |x_i|^{p-1} = |x_i|^2$！
   先写未归一化向量 $\mathbf{z} := (\mathrm{sgn}(x_i)|x_i|^2)_{i=1}^3 = (1, -4, 4)^\top$。计算其 $L_{3/2}$ 范数：
   $$\|\mathbf{z}\|_{3/2} = \left(1^{3/2} + 4^{3/2} + 4^{3/2}\right)^{2/3} = (1 + 8 + 8)^{2/3} = 17^{2/3}$$
   （妙极了！正好等于 $\|\mathbf{x}\|_3^{p-1} = (17^{1/3})^2 = 17^{2/3}$！）归一化得唯一最优对偶向量：
   $$\mathbf{y}^* = \frac{1}{17^{2/3}}\begin{bmatrix} 1 \\ -4 \\ 4 \end{bmatrix}$$
   检验内积：$\langle \mathbf{x}, \mathbf{y}^*\rangle = \frac{1\cdot 1 + (-2)(-4) + 2\cdot 4}{17^{2/3}} = \frac{17}{17^{2/3}} = 17^{1/3} = \|\mathbf{x}\|_3$，丝毫不差！$\blacksquare$

---

### 例题 19.2（$\mathbb{R}^2$ 三个经典集合的拓扑全科体检）
分别求出下列三个平面集合的内部 $\mathrm{int}(S)$、闭包 $\overline{S}$ 与边界 $\partial S$，并逐项判定它们是否为开集、闭集、有界集、紧集、连通集、道路连通集：
1. $S_1 = \{(x, y) \in \mathbb{R}^2 : 0 < x^2 + y^2 \le 1\}$（挖去原点的单位闭圆盘）；
2. $S_2 = \{(x, y) \in \mathbb{R}^2 : xy = 1\}$（标准双曲线）；
3. $S_3 = \{(x, y) \in \mathbb{R}^2 : x, y \in \mathbb{Q},\; x^2 + y^2 < 1\}$（开圆盘内的有理格点）。

**【分步手推解答】**
1. **剖析 $S_1$（挖孔闭圆盘）**：
   - $\mathrm{int}(S_1) = \{(x,y): 0 < x^2+y^2 < 1\}$（圆周上的点没有全含于 $S_1$ 的开球）；
   - $\overline{S_1} = \bar{B}(\mathbf{0}, 1)$（点列 $(1/k, 0) \in S_1$ 收敛于原点 $\mathbf{0}$，故原点是极限点须补回！）；
   - $\partial S_1 = \overline{S_1}\setminus\mathrm{int}(S_1) = S^1 \cup \{\mathbf{0}\}$（外圆周加上孤零零的圆心！）；
   - **体检结论**：非开（含圆周）、非闭（漏掉极限点 $\mathbf{0}$）、有界、**非紧**（不闭！）、**道路连通且连通**（绕过原点走半圆弧即可连接任意两点！）。
2. **剖析 $S_2$（双曲线 $xy=1$）**：
   - 因 $g(x,y) = xy$ 连续，由定理 19.4（1）知 $S_2 = g^{-1}(\{1\})$ 必为**闭集**，故 $\overline{S_2} = S_2$；
   - 任何以曲线上点为心的开球都会偏离曲线，故 $\mathrm{int}(S_2) = \emptyset$，从而 $\partial S_2 = S_2$；
   - **体检结论**：非开、**闭集**、**无界**（$(k, 1/k)\in S_2$ 模长 $\to\infty$）、**非紧**（无界！）、**不连通**（开集 $U=\{x>0\}$ 与 $V=\{x<0\}$ 把两支双曲线彻底切开！）、自然也不道路连通。
3. **剖析 $S_3$（圆内有理点集）**：
   - 任何微小开球内都含有无理坐标点（Ch 02 无理数稠密性），故没有任何内点：**$\mathrm{int}(S_3) = \emptyset$**；
   - 另一方面，由有理数稠密性，闭圆盘 $\bar{B}(\mathbf{0}, 1)$ 内任意点都可被 $S_3$ 中的有理点列逼近，故 **$\overline{S_3} = \bar{B}(\mathbf{0}, 1)$**；
   - 于是 **$\partial S_3 = \overline{S_3}\setminus\emptyset = \bar{B}(\mathbf{0}, 1)$**（整个实心闭圆盘全是它的边界！）；
   - **体检结论**：非开、非闭、有界、非紧、**完全不连通**（用垂直无理直线 $x = \alpha \notin \mathbb{Q}$ 可轻松把任意两个横坐标不同的点切开！）。$\blacksquare$

---

### 例题 19.3（高维球体积唯一峰值证明、薄壳阈值与高斯薄壳厚度解析计算）
1. 用式（19.6）精确计算 $d = 1, 2, 3, 4, 5, 6$ 的单位球体积 $V_d(1)$，并通过相邻比值严格证明 $d = 5$ 是所有正整数维度中 $V_d(1)$ 的**唯一全局极大值**；
2. 求最小正整数维度 $d$，使得 $d$ 维单位球最外层 $\varepsilon = 5\%$ 厚度薄壳包含至少 $99\%$ 的总体积；
3. 对 $d$ 维高斯径向质量密度 $g_d(r) = r^{d-1}e^{-r^2/2}$，求其精确峰值 $r^*$ 及峰值处对数二阶导数，由此用泰勒展开定量说明高维高斯薄壳宽度恒为 $O(1)$（与维度 $d$ 无关！）。

**【分步手推解答】**
1. **精确计算前 6 维体积并证 $d = 5$ 唯一峰值**：
   利用 $\Gamma(n+1)=n!$ 与 $\Gamma(n+\frac{1}{2})=\frac{(2n-1)!!}{2^n}\sqrt{\pi}$（Ch 09）：
   $$V_1 = 2,\quad V_2 = \pi \approx 3.142,\quad V_3 = \frac{4\pi}{3} \approx 4.189,\quad V_4 = \frac{\pi^2}{2} \approx 4.935,\quad V_5 = \frac{8\pi^2}{15} \approx 5.264,\quad V_6 = \frac{\pi^3}{6} \approx 5.168$$
   为证明 $d \ge 5$ 后严格单调递减，考察**隔两维比值**（消去半整数 $\Gamma$，极其干净！）：
   $$\frac{V_{d+2}(1)}{V_d(1)} = \frac{\pi^{(d+2)/2} / \Gamma(\frac{d}{2}+2)}{\pi^{d/2} / \Gamma(\frac{d}{2}+1)} = \frac{\pi}{\frac{d}{2} + 1} = \frac{2\pi}{d + 2}$$
   - 当 $d \ge 5$ 时，$d + 2 \ge 7 > 2\pi \approx 6.283 \implies V_{d+2}(1) < V_d(1)$！
   - 于是奇数链 $V_5 > V_7 > V_9 > \cdots$ 严格递减，偶数链 $V_6 > V_8 > V_{10} > \cdots$ 也严格递减！
   - 比较两链之首：$V_5 = \frac{8\pi^2}{15} \approx 5.2638 > V_6 = \frac{\pi^3}{6} \approx 5.1677 > V_4 \approx 4.9348$！
   由此彻底严证：**$d = 5$ 是正整数维单位球体积的唯一全局最大值！**
2. **求 $5\%$ 薄壳包揽 $99\%$ 体积的最小维度**：
   令 $1 - (1 - 0.05)^d \ge 0.99 \iff (0.95)^d \le 0.01$。两侧取自然对数（注意 $\ln 0.95 < 0$，不等号反方向！）：
   $$d \;\ge\; \frac{\ln 0.01}{\ln 0.95} = \frac{-4.60517}{-0.051293} \approx 89.78 \;\implies\; d_{\min} = 90$$
   检验：$1 - 0.95^{89} \approx 0.9896 < 0.99$，而 $1 - 0.95^{90} \approx 0.99011 \ge 0.99$！
3. **高维高斯薄壳宽度恒为 $O(1)$ 的微积分证明**：
   令 $\phi(r) := \ln g_d(r) = (d-1)\ln r - \frac{r^2}{2}$（$d \ge 2,\; r > 0$）。求一阶与二阶导数：
   $$\phi'(r) = \frac{d-1}{r} - r, \qquad \phi''(r) = -\frac{d-1}{r^2} - 1 < 0$$
   令 $\phi'(r^*)=0$ 得唯一全局极大值点 **$r^* = \sqrt{d-1}$**！代入二阶导数，奇迹发生——维度 $d$ 被精准约分掉：
   $$\phi''(r^*) = -\frac{d-1}{d-1} - 1 = -2 \qquad (\text{与维度 } d \text{ 毫无关系的常数！})$$
   在 $r^*$ 附近做 Ch 07 二阶泰勒展开（$\phi'(r^*)=0$）：
   $$\phi(r) \approx \phi(r^*) + \frac{1}{2}(-2)(r - r^*)^2 = \phi(r^*) - (r - r^*)^2 \;\implies\; g_d(r) \approx g_d(r^*)\,e^{-(r - \sqrt{d-1})^2}$$
   这正是一个以 $r^* = \sqrt{d-1}$ 为中心、标准差恒为 $\sigma = \frac{1}{\sqrt{2}} \approx 0.707 = O(1)$ 的一维高斯钟形带！哪怕升到 $d = 10^6$ 维（球壳半径高达 $1000$），绝大部分概率质量依然死死挤在半径 $1000 \pm 2$ 这一层相对厚度仅为 $0.2\%$ 的极薄圆环里！$\blacksquare$

---

## 6. Python 可视化与数值/符号验证（Code & Visualization）

在 `mathexpert` 环境中运行配套脚本 [`scripts/ch19_rn_topology_high_dim_geometry.py`](../scripts/ch19_rn_topology_high_dim_geometry.py)，用 SymPy、NumPy 与 SciPy 全量核验例题 19.1 & 19.3、1000 组随机 Hölder/Minkowski 不等式以及 $50,000$ 对随机单位向量夹角实测，并生成两幅高清配图：

![R^2 中 L_p 单位球演变与高维单位球体积 d=5 达峰后坍缩归零](../assets/ch19_lp_balls_and_volume.png)

> **图 1 解读**：
> - **左图**：$\mathbb{R}^2$ 中 $L_p$ 单位球从 $p=0.5$（红虚线四角星）一路充气至 $p=1$（菱形）、$p=2$（圆）、$p=\infty$（正方形）。图中明确画出了 $p=0.5$ 时顶点 $(1,0)$ 与 $(0,1)$ 连线的中点 $(0.5, 0.5)$ 越出红星之外的反例（$\|(0.5,0.5)\|_{0.5}=2>1$），一眼看穿 $p<1$ 失凸导致三角不等式崩塌的几何本质；
> - **右图**：蓝色实线（左轴线性）清晰呈现 $V_d(1)$ 在 $d=5$ 攀上唯一整数维高峰 $8\pi^2/15\approx 5.264$ 后迅速跌落，至 $d=20$ 已萎缩至 $0.0258$；红色虚线（右轴对数）则直观展示球/外接超立方体体积比 $V_d(1)/2^d$ 的超指数级自由落体（$d=24$ 已跌破 $10^{-10}$）！

![高维薄壳集中曲线（d=2..2000）与高维随机单位向量近似正交实证](../assets/ch19_high_dim_shell_and_orthogonality.png)

> **图 2 解读**：
> - **左图**：对数横轴 $d \in [2, 2000]$ 上，无论外层薄壳厚度取 $\varepsilon=10\%$、$5\%$ 还是极薄的 $1\%$，薄壳体积占比 $1-(1-\varepsilon)^d$ 都无可阻挡地冲向 $100\%$；例题 19.3 的精准锚点 $d=90$（$5\%$ 薄皮占 $99.01\%$）与 $d=1000$（$1\%$ 薄皮占 $99.996\%$）一目了然；
> - **右图**：四个维度下各随机采样 $50,000$ 对独立均匀单位向量，实测直方图与理论赤道密度曲线 $p_\Theta(\theta) \propto (\sin\theta)^{d-2}$ 严丝合缝重合！从 $d=3$ 宽阔的 $\frac{1}{2}\sin\theta$ 平缓弧线，到 $d=2000$ 锐化成扎在 $90^\circ$ 红线上的纤细银针（$99.99\%$ 的样本全落在 $90^\circ\pm 5^\circ$ 内，实测 $\mathrm{RMS}(\cos\theta)=0.02240$ 精准吻合理论值 $1/\sqrt{2000}=0.02236$！）。

完整可独立运行代码（与 [`scripts/ch19_rn_topology_high_dim_geometry.py`](../scripts/ch19_rn_topology_high_dim_geometry.py) 完全同步）：

```python
"""
第 19 章配套脚本：L_p 范数与 Hölder / Minkowski 不等式、有限维范数等价性、
高维单位球体积精确公式（d=5 峰值坍缩）、薄壳集中现象（Shell Concentration）
以及高维随机向量近似正交（Almost-Orthogonality）的理论密度与蒙特卡洛实证。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import sympy as sp
from scipy import special

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
LP_LIST = [0.5, 1.0, 1.5, 2.0, 4.0, np.inf]
VOL_D_MAX = 24
SHELL_EPS_LIST = [0.10, 0.05, 0.01]
SHELL_D_GRID = np.unique(np.round(np.logspace(np.log10(2), np.log10(2000), 180)).astype(int))
ANGLE_DIMS = [3, 20, 200, 2000]
ANGLE_SAMPLES = 50000
RNG_SEED = 19
# ==============================================================================


def unit_ball_volume(d: np.ndarray | int) -> np.ndarray | float:
    """精确计算公式 (19.6)：V_d(1) = π^{d/2} / Γ(d/2 + 1)（对数伽马防高维溢出）。"""
    d_arr = np.asarray(d, dtype=float)
    res = np.exp(0.5 * d_arr * np.log(np.pi) - special.gammaln(0.5 * d_arr + 1.0))
    return float(res) if np.ndim(d) == 0 else res


def exact_angle_pdf_deg(theta_deg: np.ndarray, d: int) -> np.ndarray:
    """精确计算公式 (19.12)：p_Θ(θ_deg) ∝ (sin θ)^{d-2} * (π / 180)。"""
    theta_rad = np.deg2rad(theta_deg)
    sin_t = np.sin(theta_rad)
    sin_safe = np.clip(sin_t, 1e-300, 1.0)
    log_norm = special.gammaln(0.5 * d) - 0.5 * np.log(np.pi) - special.gammaln(0.5 * (d - 1))
    pdf_deg = np.exp(log_norm + (d - 2) * np.log(sin_safe)) * (np.pi / 180.0)
    return np.where(sin_t > 0, pdf_deg, 0.0)


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 19 章核心不等式、例题与高维几何公式的 SymPy / NumPy 全量校验。"""
    print("=" * 86)
    print("第 19 章核心数学命题：SymPy 精确符号与 NumPy / SciPy 数值验证")
    print("=" * 86)

    # 1. 例题 19.1：x = (1, -2, 2)^T 的 L_p 范数与 Hölder 精确取等向量 y*
    x1 = np.array([1.0, -2.0, 2.0])
    n1, n2, n3, ninf = [np.linalg.norm(x1, p) for p in (1, 2, 3, np.inf)]
    p_val, q_val = 3.0, 1.5
    y_star = np.sign(x1) * (np.abs(x1) ** (p_val - 1.0)) / (n3 ** (p_val - 1.0))
    y_q_norm = float(np.sum(np.abs(y_star) ** q_val) ** (1.0 / q_val))
    inner_xy = float(np.dot(x1, y_star))
    print("[1] 例题 19.1：L_p 范数链与 p=3, q=3/2 Hölder 精确取等验证:")
    print(f"    ||x||_∞ = {ninf:.4f} <= ||x||_3 = {n3:.6f} <= ||x||_2 = {n2:.4f} <= ||x||_1 = {n1:.4f}")
    print(f"    构造对偶向量 y* = {np.round(y_star, 6).tolist()} -> ||y*||_{{3/2}} = {y_q_norm:.10f}")
    print(f"    精确取等：<x, y*> = {inner_xy:.10f} == ||x||_3 = {n3:.10f} (误差 {abs(inner_xy - n3):.2e})")

    # 2. p = 0.5 非范数反例 + 1000 次随机 Hölder / Minkowski 验证
    u_ce, v_ce = np.array([1.0, 0.0]), np.array([0.0, 1.0])
    lp05 = lambda z: float((np.sum(np.abs(z) ** 0.5)) ** 2.0)
    rng = np.random.default_rng(RNG_SEED)
    X_r, Y_r = rng.standard_normal((1000, 12)), rng.standard_normal((1000, 12))
    p_t, q_t = 4.0, 4.0 / 3.0
    lhs_h = np.abs(np.sum(X_r * Y_r, axis=1))
    rhs_h = (np.sum(np.abs(X_r) ** p_t, axis=1) ** (1 / p_t)) * (np.sum(np.abs(Y_r) ** q_t, axis=1) ** (1 / q_t))
    lhs_m = np.sum(np.abs(X_r + Y_r) ** p_t, axis=1) ** (1 / p_t)
    rhs_m = (np.sum(np.abs(X_r) ** p_t, axis=1) ** (1 / p_t)) + (np.sum(np.abs(Y_r) ** p_t, axis=1) ** (1 / p_t))
    print("\n[2] p = 0.5 非范数反例与 1000 次随机 Hölder / Minkowski 验证:")
    print(f"    反例：||u+v||_0.5 = {lp05(u_ce + v_ce):.1f} > ||u||_0.5 + ||v||_0.5 = {lp05(u_ce) + lp05(v_ce):.1f}")
    print(f"    1000 组随机 12 维向量 Hölder 全部成立: {bool(np.all(lhs_h <= rhs_h + 1e-12))} | "
          f"Minkowski 全部成立: {bool(np.all(lhs_m <= rhs_m + 1e-12))}")

    # 3. 例题 19.3：SymPy 精确高维球体积 + 薄壳最小维度 + 高斯薄壳峰值与宽度
    print("\n[3] 例题 19.3：SymPy 精确高维球体积、d=5 唯一峰值、薄壳阈值与高斯薄壳半径:")
    for d_i in range(1, 7):
        v_sym = sp.simplify(sp.pi ** sp.Rational(d_i, 2) / sp.gamma(sp.Rational(d_i, 2) + 1))
        print(f"    V_{d_i}(1) = {v_sym} ≈ {float(v_sym.evalf()):.4f}")
    d_min_99 = int(np.ceil(np.log(0.01) / np.log(0.95)))
    r_sym, d_sym = sp.symbols("r d", positive=True)
    log_g = (d_sym - 1) * sp.log(r_sym) - r_sym**2 / 2
    r_peak = sp.solve(sp.diff(log_g, r_sym), r_sym)[0]
    d2_peak = sp.simplify(sp.diff(log_g, r_sym, 2).subs(r_sym, r_peak))
    print(f"    5% 薄壳 >=99% 最小维度 d_min = {d_min_99} | 高斯径向峰值 r* = {r_peak}, 峰值二阶导 = {d2_peak}")

    # 4. 蒙特卡洛验证公式 (19.11)：RMS(cos θ) == 1/√d
    print("\n[4] 高维随机单位向量近似正交实测（每维采样 50,000 对）:")
    for d_i in ANGLE_DIMS:
        U = rng.standard_normal((ANGLE_SAMPLES, d_i))
        V = rng.standard_normal((ANGLE_SAMPLES, d_i))
        U /= np.linalg.norm(U, axis=1, keepdims=True)
        V /= np.linalg.norm(V, axis=1, keepdims=True)
        cos_vals = np.sum(U * V, axis=1)
        ang_deg = np.rad2deg(np.arccos(np.clip(cos_vals, -1.0, 1.0)))
        print(f"    d = {d_i:4d}: 实测 RMS(cos θ) = {np.sqrt(np.mean(cos_vals**2)):.5f} vs 理论 1/√d = {1/np.sqrt(d_i):.5f} | "
              f"落入 90°±5° = {np.mean(np.abs(ang_deg - 90.0) <= 5.0) * 100:.2f}%")
    print("=" * 86)


def plot_lp_balls_and_volume() -> None:
    """绘制图 1：2D L_p 单位球演变与非凸反例 + 高维单位球体积 d=5 达峰后坍缩。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.4), gridspec_kw={"width_ratios": [1.0, 1.08]})

    theta = np.linspace(0.0, 2.0 * np.pi, 1200)
    ux, uy = np.cos(theta), np.sin(theta)
    styles = [
        (0.5,    PALETTE["red"],    "--", 2.2, r"$p = 0.5$（非凸，非范数！）"),
        (1.0,    PALETTE["orange"], "-",  2.4, r"$p = 1$（菱形 $L_1$ 球）"),
        (1.5,    PALETTE["purple"], "-.", 1.9, r"$p = 1.5$"),
        (2.0,    PALETTE["blue"],   "-",  2.6, r"$p = 2$（欧氏单位圆）"),
        (4.0,    PALETTE["teal"],   "-.", 1.9, r"$p = 4$"),
        (np.inf, PALETTE["green"],  "-",  2.4, r"$p = \infty$（正方形 $L_\infty$ 球）"),
    ]
    ax1.axhline(0, color="#cbd5e1", linewidth=1.0, zorder=1)
    ax1.axvline(0, color="#cbd5e1", linewidth=1.0, zorder=1)
    for p_val, col, ls, lw, lbl in styles:
        r = (1.0 / np.maximum(np.abs(ux), np.abs(uy))) if np.isinf(p_val) else (np.abs(ux) ** p_val + np.abs(uy) ** p_val) ** (-1.0 / p_val)
        ax1.plot(r * ux, r * uy, color=col, linestyle=ls, linewidth=lw, label=lbl, zorder=4 if p_val in (0.5, 1, 2, np.inf) else 3)

    ax1.plot([1.0, 0.0], [0.0, 1.0], color=PALETTE["dark"], linestyle=":", linewidth=1.5, zorder=5)
    ax1.scatter([0.5], [0.5], color=PALETTE["red"], s=58, zorder=7, edgecolors="white", linewidth=0.9)
    ax1.annotate("中点 $(0.5, 0.5)$ 越出 $B_{0.5}$：\n" + r"$\|(0.5,0.5)\|_{0.5} = 2 > 1$",
                 xy=(0.5, 0.5), xytext=(0.48, 1.08), fontsize=8.0, fontweight="bold", color=PALETTE["red"], ha="center",
                 bbox=dict(boxstyle="round,pad=0.20", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.96),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5))
    ax1.text(0.03, 0.03, r"有限维嵌套：$B_1 \subset B_2 \subset B_\infty \subset \sqrt{2}B_2$" + "\n" + r"（$p \geq 1$ 皆凸；$p < 1$ 凹陷失凸！）",
             transform=ax1.transAxes, ha="left", va="bottom", fontsize=7.9, color=PALETTE["dark"], linespacing=1.38,
             bbox=dict(boxstyle="round,pad=0.22", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.95))
    ax1.set_xlim(-1.28, 2.28); ax1.set_ylim(-1.46, 1.48); ax1.set_aspect("equal")
    ax1.set_xlabel("$x_1$", fontsize=10.3); ax1.set_ylabel("$x_2$", fontsize=10.3)
    ax1.legend(loc="center right", fontsize=7.6, framealpha=0.96)
    ax1.set_title(r"$\mathbb{R}^2$ 中 $L_p$ 单位球演变全景与 $p<1$ 非凸反例", fontsize=10.5, fontweight="bold", pad=8)

    dims = np.arange(1, VOL_D_MAX + 1)
    vols = unit_ball_volume(dims)
    ratios = vols / (2.0 ** dims)
    l1, = ax2.plot(dims, vols, "o-", color=PALETTE["blue"], linewidth=2.5, markersize=5.6,
                   label=r"单位球体积 $V_d(1) = \pi^{d/2}/\Gamma(\frac{d}{2}+1)$（左轴，线性）", zorder=5)
    ax2.scatter([5], [vols[4]], s=110, color=PALETTE["orange"], edgecolors="#9a3412", linewidth=1.2, zorder=7)
    ax2.annotate(f"唯一整数维峰值 $d=5$：\n$V_5(1) = \\frac{{8\\pi^2}}{{15}} \\approx {vols[4]:.3f}$",
                 xy=(5, vols[4]), xytext=(2.8, 2.35), fontsize=8.2, fontweight="bold", color="#c2410c",
                 bbox=dict(boxstyle="round,pad=0.23", facecolor="#fff7ed", edgecolor=PALETTE["orange"], alpha=0.96),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=1.6))
    ax2_r = ax2.twinx()
    l2, = ax2_r.semilogy(dims, ratios, "s--", color=PALETTE["red"], linewidth=2.1, markersize=4.6, alpha=0.90,
                         label=r"球/超立方体体积比 $V_d(1)/2^d$（右轴，对数）", zorder=4)
    ax2_r.grid(False); ax2_r.set_ylabel(r"体积比 $V_d(1) / 2^d$（对数尺度）", fontsize=10.1, color=PALETTE["red"])
    ax2_r.tick_params(axis="y", colors=PALETTE["red"]); ax2_r.set_ylim(1e-13, 3.0)
    ax2.set_zorder(ax2_r.get_zorder() + 1); ax2.patch.set_visible(False)
    ax2.annotate(f"$d=20$ 时 $V_{{20}}(1) \\approx {vols[19]:.4f}$\n" + r"体积比跌至 $2.5\times 10^{-8}$！",
                 xy=(20, vols[19]), xytext=(12.2, 1.85), fontsize=8.0, fontweight="bold", color=PALETTE["blue"],
                 bbox=dict(boxstyle="round,pad=0.22", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.5))
    ax2.set_xlim(0.5, VOL_D_MAX + 0.5); ax2.set_ylim(-0.25, 6.25); ax2.set_xticks(np.arange(2, VOL_D_MAX + 1, 2))
    ax2.set_xlabel("空间维度 $d$", fontsize=10.3); ax2.set_ylabel(r"单位球体积 $V_d(1)$（线性尺度）", fontsize=10.1, color=PALETTE["blue"])
    ax2.tick_params(axis="y", colors=PALETTE["blue"]); ax2.legend(handles=[l1, l2], loc="upper right", fontsize=7.6, framealpha=0.95)
    ax2.set_title(r"高维单位球体积奇观：$d=5$ 达峰后坍缩归零", fontsize=10.5, fontweight="bold", pad=8)

    fig.suptitle(r"第 19 章核心直觉（一）：$L_p$ 范数几何演变与高维单位球体积坍缩", fontsize=13.4, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch19_lp_balls_and_volume.png")
    plt.close(fig)


def plot_shell_and_orthogonality() -> None:
    """绘制图 2：薄壳集中曲线（d=2..2000）+ 高维随机向量夹角分布锐化实证。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.4), gridspec_kw={"width_ratios": [1.02, 1.06]})

    shell_colors = [PALETTE["green"], PALETTE["blue"], PALETTE["red"]]
    for eps, col in zip(SHELL_EPS_LIST, shell_colors):
        ax1.semilogx(SHELL_D_GRID, 100.0 * (1.0 - (1.0 - eps) ** SHELL_D_GRID), linewidth=2.6, color=col,
                     label=rf"外层厚度 $\varepsilon = {int(eps*100)}\%$ 薄壳体积占比 $1 - (1-\varepsilon)^d$")
    ax1.axhline(99.0, color="#64748b", linestyle="--", linewidth=1.3, label="99% 体积集中参考线")
    ax1.scatter([90], [100.0 * (1.0 - 0.95 ** 90)], s=76, color=PALETTE["blue"], edgecolors="white", linewidth=1.0, zorder=7)
    ax1.annotate("例题 19.3 精准锚点：\n$d = 90$ 时仅 $5\\%$ 薄皮\n就包揽 $99.01\\%$ 总体积！",
                 xy=(90, 99.01), xytext=(95, 62.0), fontsize=8.2, fontweight="bold", color=PALETTE["blue"],
                 bbox=dict(boxstyle="round,pad=0.24", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.96),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.6, connectionstyle="arc3,rad=0.14"))
    ax1.scatter([1000], [100.0 * (1.0 - 0.99 ** 1000)], s=70, color=PALETTE["red"], edgecolors="white", linewidth=1.0, zorder=7)
    ax1.annotate("$d = 1000$ 时 $1\\%$ 极薄表皮\n含 $99.996\\%$ 体积（几乎全空心！）",
                 xy=(1000, 99.996), xytext=(150, 29.0), fontsize=8.1, fontweight="bold", color=PALETTE["red"],
                 bbox=dict(boxstyle="round,pad=0.23", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.96),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5, connectionstyle="arc3,rad=-0.12"))
    ax1.set_xlim(1.8, 2300); ax1.set_ylim(-3.0, 107.0)
    ax1.set_xlabel("空间维度 $d$（对数尺度）", fontsize=10.3); ax1.set_ylabel("外层薄壳所占总体积百分比（%）", fontsize=10.3)
    ax1.legend(loc="lower right", fontsize=7.6, framealpha=0.95)
    ax1.set_title(r"高维“薄壳集中”现象：$d \in [2, 2000]$ 肥皂泡效应实证", fontsize=10.5, fontweight="bold", pad=8)

    rng = np.random.default_rng(RNG_SEED + 1)
    dim_colors = [PALETTE["gray"], PALETTE["teal"], PALETTE["orange"], PALETTE["blue"]]
    theta_grid = np.linspace(0.5, 179.5, 1200)
    for d_i, col in zip(ANGLE_DIMS, dim_colors):
        U = rng.standard_normal((ANGLE_SAMPLES, d_i))
        V = rng.standard_normal((ANGLE_SAMPLES, d_i))
        U /= np.linalg.norm(U, axis=1, keepdims=True)
        V /= np.linalg.norm(V, axis=1, keepdims=True)
        ang_deg = np.rad2deg(np.arccos(np.clip(np.sum(U * V, axis=1), -1.0, 1.0)))
        ax2.hist(ang_deg, bins=90 if d_i >= 200 else 55, range=(0, 180), density=True, color=col, alpha=0.22, edgecolor="none", zorder=2)
        ax2.plot(theta_grid, exact_angle_pdf_deg(theta_grid, d_i), color=col, linewidth=2.3, zorder=5,
                 label=rf"$d = {d_i}$（理论 $\mathrm{{RMS}}(\cos\theta)=1/\sqrt{{{d_i}}}\approx {1/np.sqrt(d_i):.3f}$）")

    ax2.axvline(90.0, color=PALETTE["red"], linestyle="--", linewidth=1.5, zorder=4, label=r"严格正交线 $\theta = 90^\circ$")
    ax2.annotate(r"$d = 2000$：银针般锁死在 $90^\circ$" + "\n99.8% 样本落入 $90^\\circ \\pm 4^\\circ$ 内！",
                 xy=(90.0, exact_angle_pdf_deg(np.array([90.0]), 2000)[0] * 0.88), xytext=(108.0, 0.23),
                 fontsize=8.1, fontweight="bold", color=PALETTE["blue"],
                 bbox=dict(boxstyle="round,pad=0.23", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.96),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.6))
    ax2.text(0.03, 0.56, "赤道集中定律：\n" + r"$p(\theta) \propto (\sin\theta)^{d-2}$" + "\n随维度 $d$ 增大，高维空间\n中任意两随机方向几乎必\n然相互垂直！",
             transform=ax2.transAxes, ha="left", va="top", fontsize=7.9, color=PALETTE["dark"], linespacing=1.40,
             bbox=dict(boxstyle="round,pad=0.24", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.95))
    ax2.set_xlim(0, 180); ax2.set_ylim(0, 0.345)
    ax2.set_xticks([0, 30, 60, 90, 120, 150, 180]); ax2.set_xticklabels(["0°", "30°", "60°", "90°", "120°", "150°", "180°"])
    ax2.set_xlabel(r"两随机单位向量的夹角 $\theta = \arccos(\mathbf{u}^\top\mathbf{v})$", fontsize=10.3)
    ax2.set_ylabel("概率密度（度$^{-1}$）", fontsize=10.3)
    ax2.legend(loc="upper left", fontsize=7.5, framealpha=0.95)
    ax2.set_title(r"高维随机向量夹角分布（50,000 对实测 vs 精确理论密度）", fontsize=10.5, fontweight="bold", pad=8)

    fig.suptitle(r"第 19 章核心直觉（二）：高维反直觉几何——薄壳集中与随机向量近似正交", fontsize=13.4, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch19_high_dim_shell_and_orthogonality.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_lp_balls_and_volume()
    plot_shell_and_orthogonality()
```

---

## 7. 本章小结与分级刻意练习

### 核心脉络与 4 条记忆锚点
1. **$L_p$ 范数家族的边界与骨架**：$p \ge 1$ 借助 Young $\to$ Hölder $\to$ Minkowski 三连击稳立为范数且单位球皆凸，$p < 1$ 凹陷失凸违背三角不等式；范数随 $p$ 增大单调递减，严格满足紧致换算 $\|\mathbf{x}\|_r \le \|\mathbf{x}\|_p \le n^{\frac{1}{p}-\frac{1}{r}}\|\mathbf{x}\|_r$。
2. **$\mathbb{R}^n$ 拓扑的三大定海神针**：闭集等价于对极限序列封闭（彻底解释 Ch 18 矩阵低秩集闭 vs 高阶张量低秩集非闭！）；**Heine-Borel 定理**把抽象紧性化为极简的“有界且闭”，一举撑起多元极值定理（EVT）与一致连续定理；**有限维范数等价性定理**证明在固定维度下所有范数共享完全相同的拓扑结构！
3. **连通性与多元 IVT**：凸 $\implies$ 道路连通 $\implies$ 连通（开集上后两者等价）；连通集上的连续实值函数像必为区间，绝不跳跃遗漏中间值。
4. **高维空间的四大反直觉铁律**：单位球体积 $V_d(1)=\pi^{d/2}/\Gamma(d/2+1)$ 在 $d=5$ 达峰后超指数坍缩归零；球体体积按 $1-(1-\varepsilon)^d\to 1$ 挤成肥皂泡薄壳；高维高斯质量锁死在半径 $\sqrt{d-1}$、厚度恒为 $O(1)$ 的空心环内；两独立随机单位向量夹角密度 $p_\Theta(\theta)\propto(\sin\theta)^{d-2}$ 锐化成 $90^\circ$ 银针，$\mathrm{RMS}(\cos\theta) = 1/\sqrt{d} \to 0$！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题
1. **五大拓扑与范数高频陷阱体检**（判断正误，假命题必须给出反例！）：
   - （a）在 $\mathbb{R}^n$ 中，任何不是开集的子集必然是闭集；
   - （b）所有实数对构成的集合 $S = \{(x, y)\in\mathbb{R}^2 : x^2 + y^2 \ge 1\}$ 是闭集，因此由 Heine-Borel 定理它是紧集；
   - （c）若实值函数 $f: \mathbb{R}^n \to \mathbb{R}$ 连续，则集合 $K = \{\mathbf{x}\in\mathbb{R}^n : f(\mathbf{x}) = 0\}$ 必定是闭集；
   - （d）所有 $n\times n$ 实正交矩阵组成的正交群 $O(n) = \{\mathbf{Q}\in\mathbb{R}^{n\times n} : \mathbf{Q}^\top\mathbf{Q} = \mathbf{I}_n\}$ 作为 $\mathbb{R}^{n^2}$ 的子集，是一个**紧集**！（提示：用 Frobenius 范数与连续映射闭原像 2 行判断！）；
   - （e）在 $d = 500$ 维空间中，若两个向量 $\mathbf{x}, \mathbf{y}$ 的 $L_2$ 范数均为 $1$，则它们的 $L_1$ 范数必定介于 $1$ 和 $2$ 之间。
2. **闭集与边界的直觉考验**：写出集合 $A = \mathbb{Z} \subset \mathbb{R}$（全体整数集）的内部 $\mathrm{int}(A)$、闭包 $\overline{A}$、极限点集以及边界 $\partial A$，并判断 $A$ 是否为闭集、是否紧集、是否连通？

#### 🟡 计算与手推证明题
3. **广义三项 Hölder 不等式**：
   设 $p, q, r \in (1, \infty)$ 满足 $\frac{1}{p} + \frac{1}{q} + \frac{1}{r} = 1$。用定理 19.1 连续套用两次（或直接构造三元 Young 不等式），零跳步证明对任意 $\mathbf{x}, \mathbf{y}, \mathbf{z} \in \mathbb{R}^n$ 恒有：
   $$\sum_{i=1}^n |x_i\,y_i\,z_i| \;\le\; \|\mathbf{x}\|_p\,\|\mathbf{y}\|_q\,\|\mathbf{z}\|_r$$
4. **用紧性与多元 EVT 严证“强制连续函数必有全局最小值”**（最优化理论 Ch 50 存在性基石！）：
   设连续函数 $f: \mathbb{R}^n \to \mathbb{R}$ 是**强制的（Coercive）**，即当 $\|\mathbf{x}\|_2 \to \infty$ 时 $f(\mathbf{x}) \to +\infty$（严格表述：$\forall M > 0,\;\exists R > 0$ 使 $\|\mathbf{x}\|_2 > R \implies f(\mathbf{x}) > M$）。零跳步证明：**$f$ 在整个无界空间 $\mathbb{R}^n$ 上必定存在全局最小值点 $\mathbf{x}^* \in \mathbb{R}^n$！**
   *(提示：取 $M = f(\mathbf{0})$ 划出一个闭球 $\bar{B}(\mathbf{0}, R)$，证明球外点绝不可能比 $\mathbf{0}$ 更优，再对紧闭球调用多元 EVT！)*
5. **高维 $L_1$ 球（正八面体推广）体积闭式与对比**：
   已知 $d$ 维单位 $L_1$ 球 $B_1^d := \{\mathbf{x}\in\mathbb{R}^d : \sum_{i=1}^d |x_i| \le 1\}$ 的精确体积为 $V_{1,d} = \frac{2^d}{d!}$（第一卦限标准单纯形体积 $\frac{1}{d!}$ 乘以 $2^d$ 个卦限）。
   - （a）对 $d = 1, 2, 3$ 验算公式 $V_{1,d} = \frac{2^d}{d!}$；
   - （b）利用 Stirling 近似比较 $V_{1,d}$ 与欧氏单位球体积 $V_{2,d} = V_d(1)$ 的比值渐近阶，解释为何在高维空间中 $L_1$ 球比 $L_2$ 球还要“瘦削”得多（$V_{1,d} / V_{2,d} \sim (\text{const}/\sqrt{d})^d \to 0$）！

#### 🔵 Python 探索与验证题
6. 打开 [`scripts/ch19_rn_topology_high_dim_geometry.py`](../scripts/ch19_rn_topology_high_dim_geometry.py)：
   - **高维“最近邻距离崩溃”数值实验**：在 $d = 2, 10, 50, 200, 1000$ 维的超立方体 $[0, 1]^d$ 中均匀随机撒 $N = 1000$ 个点，计算原点到这 $1000$ 个点的最小距离 $d_{\min}$ 与最大距离 $d_{\max}$，画出相对差距比 $\frac{d_{\max} - d_{\min}}{d_{\min}}$ 随维度 $d$ 坍缩趋零的曲线！亲眼见证为什么高维空间里“最近点与最远点几乎一样远”！
   - **球面赤道集中实测**：在 $d = 1000$ 维单位球面 $S^{999}$ 上随机采 $100,000$ 个点，统计有多少比例的点落在赤道带 $|x_1| \le 0.1$ 内（你会惊讶地发现哪怕只占南北极跨度 $[-1,1]$ 的 $10\%$ 宽度，却囊括了超过 $99.8\%$ 的球面点！）。

---

<details>
<summary><strong>点击查看全部练习的分步参考解答（请先独立思考后再展开）</strong></summary>

#### 练习 1 解答
- **（a）假！** 反例：半开区间 $[0, 1) \subset \mathbb{R}$ 既不是开集也不是闭集。
- **（b）假！** $S = \{\|\mathbf{x}\|_2 \ge 1\}$ 确是闭集，但它**无界**！由 Heine-Borel 定理（定理 19.3），紧集必须同时满足有界且闭，故 $S$ 不紧！
- **（c）真！** 单点集 $\{0\} \subset \mathbb{R}$ 是闭集，由定理 19.4（1），连续函数下闭集的原像 $f^{-1}(\{0\})$ 必为闭集！
- **（d）真！** 映射 $F(\mathbf{Q}) := \mathbf{Q}^\top\mathbf{Q}$ 是矩阵元素的多项式（连续映射），故 $O(n) = F^{-1}(\{\mathbf{I}_n\})$ 是闭集；同时对任意 $\mathbf{Q}\in O(n)$，其 Frobenius 范数恒为 $\|\mathbf{Q}\|_F = \sqrt{\mathrm{tr}(\mathbf{Q}^\top\mathbf{Q})} = \sqrt{n}$（有界！）。由 Heine-Borel 定理立知 $O(n)$ 是紧集！（这也提前解释了 Ch 17 正交 Procrustes 问题为何必然存在最优解！）
- **（e）假！** 由命题 19.1，$\|\mathbf{x}\|_2 = 1$ 时 $\|\mathbf{x}\|_1$ 可高达 $\sqrt{500} \approx 22.36$（在 $\mathbf{x} = \frac{1}{\sqrt{500}}\mathbf{1}_{500}$ 处取到！）。

#### 练习 2 解答
- 任意整数 $m \in \mathbb{Z}$ 的任何开区间 $(m-r, m+r)$ 都含非整数，故 **$\mathrm{int}(\mathbb{Z}) = \emptyset$**；
- 任意两点距离至少为 $1$，故 $\mathbb{Z}$ **没有任何极限点**（极限点集为 $\emptyset$），从而它平凡地包含其全部极限点，是**闭集**（$\overline{\mathbb{Z}} = \mathbb{Z}$），边界 **$\partial \mathbb{Z} = \mathbb{Z}$**；
- $\mathbb{Z}$ 无界故**不紧**，且可拆为 $(-\infty, 0.5)$ 与 $(0.5, +\infty)$ 故**不连通**。

#### 练习 3 解答
由 $\frac{1}{p} + \frac{1}{q} + \frac{1}{r} = 1$，令 $s := \frac{r}{r-1} > 1$（即 $s$ 与 $r$ 互为共轭：$\frac{1}{s}+\frac{1}{r}=1$），则 $\frac{1}{p} + \frac{1}{q} = 1 - \frac{1}{r} = \frac{1}{s} \implies \frac{s}{p} + \frac{s}{q} = 1$（即 $\frac{p}{s}$ 与 $\frac{q}{s}$ 互为共轭且均 $>1$！）。
先将 $|x_i y_i z_i| = (|x_i y_i|)\cdot |z_i|$ 套用指数对 $(s, r)$ 的 Hölder 不等式（19.2）：
$$\sum_{i=1}^n |x_i y_i z_i| \;\le\; \left(\sum_{i=1}^n |x_i|^s |y_i|^s\right)^{1/s} \|\mathbf{z}\|_r$$
再对括号内的和式套用指数对 $(p/s,\; q/s)$ 的 Hölder 不等式：
$$\sum_{i=1}^n |x_i|^s |y_i|^s \;\le\; \left(\sum_{i=1}^n (|x_i|^s)^{p/s}\right)^{s/p}\left(\sum_{i=1}^n (|y_i|^s)^{q/s}\right)^{s/q} = \left(\sum_{i=1}^n |x_i|^p\right)^{s/p}\left(\sum_{i=1}^n |y_i|^q\right)^{s/q}$$
两边取 $1/s$ 次幂并代回前式，立即得到 $\sum |x_i y_i z_i| \le \|\mathbf{x}\|_p\,\|\mathbf{y}\|_q\,\|\mathbf{z}\|_r$！$\blacksquare$

#### 练习 4 解答
取测试阈值 $M := f(\mathbf{0})$。由 $f$ 的强制性，存在半径 $R > 0$，使得对一切满足 $\|\mathbf{x}\|_2 > R$ 的点均有 $f(\mathbf{x}) > f(\mathbf{0})$。
考虑闭球 $K := \bar{B}(\mathbf{0}, R) = \{\mathbf{x}\in\mathbb{R}^n : \|\mathbf{x}\|_2 \le R\}$。$K$ 非空（含 $\mathbf{0}$）、有界且闭，由 **Heine-Borel 定理（定理 19.3）** 知 $K$ 为紧集！
由 **多元极值定理（定理 19.4）**，连续函数 $f$ 在紧集 $K$ 上必在某点 $\mathbf{x}^* \in K$ 达到最小值，即 $\forall \mathbf{x}\in K,\; f(\mathbf{x}^*) \le f(\mathbf{x})$。
特别地，因 $\mathbf{0}\in K$，有 $f(\mathbf{x}^*) \le f(\mathbf{0})$；而对任意球外点 $\mathbf{x} \notin K$（即 $\|\mathbf{x}\|_2 > R$），又有 $f(\mathbf{x}) > f(\mathbf{0}) \ge f(\mathbf{x}^*)$！
综合球内与球外，对**一切** $\mathbf{x} \in \mathbb{R}^n$ 均有 $f(\mathbf{x}^*) \le f(\mathbf{x})$，故 $\mathbf{x}^*$ 是全局最小值点！$\blacksquare$

#### 练习 5 解答
- （a）$d=1$: $2/1 = 2$（线段 $[-1,1]$）；$d=2$: $4/2 = 2$（对角线长 $2$ 的菱形面积 $\frac{1}{2}\cdot 2\cdot 2=2$）；$d=3$: $8/6 = 4/3$（对角线长 $2$ 的正八面体体积 $2\times\frac{1}{3}\cdot 2\cdot 1 = 4/3$）——完全吻合！
- （b）由 Stirling 近似 $d! \sim \sqrt{2\pi d}(d/e)^d$，故 $V_{1,d} = \frac{2^d}{d!} \sim \frac{1}{\sqrt{2\pi d}}\left(\frac{2e}{d}\right)^d$。与式（19.8）欧氏球体积 $V_{2,d} \sim \frac{1}{\sqrt{\pi d}}\left(\frac{2\pi e}{d}\right)^{d/2}$ 作比：
  $$\frac{V_{1,d}}{V_{2,d}} \;\sim\; \frac{1}{\sqrt{2}}\left(\frac{2e/d}{\sqrt{2\pi e/d}}\right)^d = \frac{1}{\sqrt{2}}\left(\sqrt{\frac{2e}{\pi d}}\right)^d \;\xrightarrow{d\to\infty}\; 0$$
  可见在高维空间里，$L_1$ 球相对于 $L_2$ 球更是以 $(\text{const}/\sqrt{d})^d$ 疯狂萎缩成几乎只有坐标轴尖刺的极细骨架！$\blacksquare$

#### 练习 6 解答
在 $[0, 1]^d$ 中随机点 $\mathbf{x}$ 到原点的平方距离 $\|\mathbf{x}\|_2^2 = \sum_{i=1}^d x_i^2$ 均值为 $d/3$、标准差仅 $\sqrt{4d/45} \propto \sqrt{d}$，故开方后距离集中在 $\sqrt{d/3} \pm O(1)$，相对离散度 $(d_{\max}-d_{\min})/d_{\min} = O(1/\sqrt{d}) \to 0$（$d=1000$ 时缩至不足 $15\%$）！在 $S^{999}$ 赤道实验里，因标准差 $1/\sqrt{1000}\approx 0.0316$，阈值 $|x_1|\le 0.1$ 相当于 $\pm 3.16\sigma$，囊括约 $99.84\%$ 的球面点！

</details>
