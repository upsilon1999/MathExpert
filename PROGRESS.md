# PROGRESS.md — 跨会话进度与断点记录

> 每次完成一章的撰写、绘图验证与自查后，AI 导师必须同步更新本文件，确保下一次开启新对话时能够 100% 无缝续写。

---

## 当前工程状态

- **工程定位**：100% 纯数学完全教程（从高中数学出发，覆盖 13 卷 57 章，不涉及机器学习/深度学习算法本身，绝不因篇幅省略基础）。
- **Conda 环境**：`mathexpert`（路径：`C:\Users\Upsil\.conda\envs\mathexpert\python.exe`，已验证通过 `scripts/plot_style.py`，中文字体自动匹配 `Microsoft YaHei`，内置 `python=3.11`, `numpy`, `matplotlib`, `scipy`, `sympy`）。
- **已完成章节数**：`8 / 57`（第 1 卷完结，第 2 卷 `4 / 5`）
- **最近完成章节**：**Ch 08 — 一元积分学、反常积分与微积分基本定理**（`chapters/ch08_integration_improper_ftc.md`）
- **下一章目标**：**Ch 09 — 特殊函数、含参变量积分与 Dirac $\delta$**（`chapters/ch09_special_functions_leibniz_dirac.md`）

---

## 已完成章节日志

| 章节 | 文件路径 | 配套脚本与图片 | 衔接备忘 |
| :---: | :--- | :--- | :--- |
| **Ch 01** | `chapters/ch01_logic_proofs_sets.md` | `scripts/ch01_logic_sets.py`<br>`assets/ch01_quantifiers_and_sets.png`<br>`assets/ch01_indicator_and_relations.png` | 已严格引入偏序、上界与最小上界，并在无穷交集 $\bigcap(0, 1/n)=\emptyset$ 中预先引用了实数阿基米德性质；Ch 02 已无缝承接并闭环。 |
| **Ch 02** | `chapters/ch02_maps_reals_sup_inf.md` | `scripts/ch02_maps_reals_sup_inf.py`<br>`assets/ch02_maps_and_preimages.png`<br>`assets/ch02_sup_inf_limsup.png` | 已严格建立映射/双射/原像运算法则、实数完备性公理与 $\sup/\inf/\limsup/\liminf$（纯确界定义及 $\varepsilon$-刻画）、严格证明阿基米德性质（封堵 Ch 01 缺口）、稠密性、$\sqrt{2}$ 存在性、极小极大不等式与绝对值/上确界反三角不等式。 |
| **Ch 03** | `chapters/ch03_sums_asymptotics_combinatorics.md` | `scripts/ch03_sums_asymptotics_combinatorics.py`<br>`assets/ch03_asymptotic_growth.png`<br>`assets/ch03_stirling_and_summation.png` | 已严格建立 $\sum/\prod$ 换序（含指示函数证明）、Abel 分部求和、七大渐近记号及 $\limsup/\liminf$ 等价刻画、组合恒等式与多项式定理、容斥原理（指示函数证法）与错位排列、Stirling 近似积分夹逼与误差验证（常数 $\sqrt{2\pi}$ 将在第 08 章 Wallis 乘积中补齐）、特征方程法与主定理。 |
| **Ch 04** | `chapters/ch04_complex_euler_hyperbolic.md` | `scripts/ch04_complex_euler_hyperbolic.py`<br>`assets/ch04_complex_rotation_and_roots.png`<br>`assets/ch04_trig_vs_hyperbolic.png` | 第 1 卷圆满收官！已严格构造复数域 $\mathbb{C}$ 并证其不可排序、推导复数三角不等式与平行四边形恒等式、欧拉公式 $e^{i\theta}=\cos\theta+i\sin\theta$、De Moivre 定理、$n$ 次单位根正交求和律、实系数共轭成对定理、双曲扇形等面积推导、复平面统一桥梁与三大反双曲对数闭式。 |
| **Ch 05** | `chapters/ch05_sequences_series_e.md` | `scripts/ch05_sequences_series_e.py`<br>`assets/ch05_epsilon_n_and_e.png`<br>`assets/ch05_series_and_rearrangement.png` | 第 2 卷开篇！已严格建立 $\varepsilon$-$N$ 极限与 $\limsup/\liminf$ 闭环、单调有界/BW（山峰元素法）/Cauchy 三大支柱、自然常数 $e = \lim(1+1/n)^n = \sum 1/k!$ 双定义等价证明、Cauchy 凝聚判别法与 $p$-级数分水岭、五大级数判别法（含欧拉常数 $\gamma$ 与 Leibniz 误差界）、绝对/条件收敛与交错调和级数重排砍半证明，以及 Cauchy-Hadamard 幂级数收敛半径（正式闭环 Ch 04 欧拉公式幂级数收敛性！）；Ch 06 将把离散项号 $n \to \infty$ 升级为连续变量 $x \to x_0$，讲透 $\varepsilon$-$\delta$ 函数极限、闭区间三大定理（IVT/有界/EVT，直接调用 BW 定理！）、一致连续与 Lipschitz/Hölder 连续。 |
| **Ch 06** | `chapters/ch06_limits_continuity_lipschitz.md` | `scripts/ch06_limits_continuity_lipschitz.py`<br>`assets/ch06_epsilon_delta_and_ivt_evt.png`<br>`assets/ch06_uniform_holder_lipschitz.png` | 已严格建立聚点与去心邻域 $\varepsilon$-$\delta$ 函数极限、Heine 归结定理、局部保号性与无循环几何夹逼证明 $\lim_{x\to 0}\frac{\sin x}{x}=1$ 及 $\lim_{x\to 0}\frac{1-\cos x}{x^2}=\frac{1}{2}$、复合极限失效反例、连续性运算与四大间断点（含 Dirichlet/Thomae 函数）、闭区间四大基石定理全套零跳步证明（有界性/EVT/IVT 含一维 Brouwer 不动点与反函数连续/Heine-Cantor 一致连续）及四缺一反例表、一致连续保柯西列、**Lipschitz 连续（双锥几何、代数与复合/最值封闭）与 $\alpha$-Hölder 连续（含 $\alpha>1$ 坍缩常函数无导数证法）**、五大正则性严格包含阶梯（含 $-\frac{1}{\ln x}$、$\sqrt{x}$、$x^2$ 全套反例）及连续模 $\omega_f(\delta)$；Ch 07 将在此基础上严格引入导数与微分（局部线性逼近）、直接用 Ch 06 的 $\frac{\sin x}{x}\to 1$ 与反函数连续性推导全部初等导数、用 EVT 证明 Fermat/Rolle/Lagrange/Cauchy 四大中值定理（顺手给 Lipschitz 连续补上 $|f'|\le L$ 的微分判别法！）、洛必达法则与带 Peano/Lagrange 余项的泰勒定理及一元凸性。 |
| **Ch 07** | `chapters/ch07_differentiation_mvt_taylor.md` | `scripts/ch07_differentiation_mvt_taylor.py`<br>`assets/ch07_mvt_and_convexity.png`<br>`assets/ch07_taylor_and_cauchy_counterexample.png` | 已严格建立导数与微分的最佳局部线性逼近本质及 Carathéodory 等价刻画、无循环证明 $(\sin x)'=\cos x$ 与 $(e^x)'=e^x$、零除零漏洞链式法则、反函数求导、Leibniz 高阶乘积求导与导数不连续反例 $x^2\sin(1/x)$；完整串联 **Fermat $\to$ Rolle $\to$ Lagrange $\to$ Cauchy 四大中值定理**并正式闭环 Ch 06 的**微分版 Lipschitz 判别定理（$L$-Lipschitz $\iff |f'|\le L$）**；严证 $\frac{0}{0}$ 与 $\frac{\infty}{\infty}$ 洛必达法则并剖析四大失效陷阱；严证 **Peano 余项**（精确止步于 $n-1$ 次洛必达）与 **Lagrange 余项（Rolle 裂项相消法）泰勒定理**及 Cauchy 光滑非解析反例 $e^{-1/x^2}$；闭环证完**一元凸函数的 0/1/2 阶等价刻画**、驻点即全局最优、高阶极值判别与 Young 不等式；Ch 08 将在此基础上构建 Darboux 上下和与 Riemann 积分、微积分基本定理（FTC I & II，彻底打通微分与积分）、换元与分部积分（顺手用 Wallis 乘积正式闭环 Ch 03 Stirling 近似中的精确常数 $\sqrt{2\pi}$！）以及反常积分敛散判别。 |
| **Ch 08** | `chapters/ch08_integration_improper_ftc.md` | `scripts/ch08_integration_improper_ftc.py`<br>`assets/ch08_darboux_and_ftc.png`<br>`assets/ch08_improper_p_and_dirichlet.png` | 已严格建立分割加细、Darboux 上下和与可积充要准则、闭区间连续（调用 Heine-Cantor）与单调函数必可积、Dirichlet 不可积（预告 Ch 33 Lebesgue 积分）与 Thomae 可积；严证积分版 Cauchy-Schwarz、基础与加权积分中值定理、**微积分基本定理 FTC I（仅需单点连续）与 FTC II（仅需 $f$ 可积）**、换元与分部积分及带积分余项泰勒公式；**通过 Wallis 积分与 Wallis 乘积正式跨章闭环第 03 章 Stirling 近似精确常数 $\sqrt{2\pi}$ 与 Robbins 上界 $e^{1/(12n)}$**；建立两类反常积分双向 $p$-分水岭（无穷远 $p>1$ vs 原点 $p<1$）、柯西主值辨析与 Dirichlet 判别法（证 $\int_0^\infty \frac{\sin x}{x}\,dx$ 条件收敛而绝对值发散）；Ch 09 将作为第 2 卷收官章，讲透 Gamma $\Gamma(z)$ / Beta $B(\alpha,\beta)$ / Digamma $\psi(z)$ / 误差函数 $\mathrm{erf}(x)$、Leibniz 积分号下求导法则（顺手算出 Dirichlet 积分精确值 $\frac{\pi}{2}$！）与 Dirac $\delta(x)$ 广义函数及高斯逼近序列。 |
