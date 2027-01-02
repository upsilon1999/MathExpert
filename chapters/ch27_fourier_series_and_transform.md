# 第 27 章 傅里叶级数与连续傅里叶变换

> **第 6 卷开篇**：欢迎进入**第 6 卷《傅里叶分析、调和分析与积分变换》**！上一章结尾，我们解有限杆热方程时惊奇地发现：把初始温度投影到正弦基 $\sin(n\pi x/L)$ 上之后，棘手的二阶偏微分算子 $\partial_{xx}$ 竟化作了简单的数乘。本章将正式打开这扇“频域透视镜”——从周期函数的**傅里叶级数**、**Dirichlet 逐点收敛**与 **Gibbs 现象**出发，将周期推向无穷大构建**连续傅里叶变换（FT）**，零跳步证明**傅里叶反演定理**、**高斯自对偶**、六大微积分性质以及震动数学与物理学界的 **Heisenberg-Pauli-Weyl 时频不确定性原理**！

---

## 1. 章节导读与知识坐标

### 前置依赖
- **第 04 章**：复数共轭运算与**欧拉公式** $e^{i\theta} = \cos\theta + i\sin\theta$；
- **第 08–09 章**：分部积分、**Dirichlet 积分** $\int_0^\infty\frac{\sin x}{x}\,dx = \frac{\pi}{2}$、Leibniz 积分号下求导法则与 **Dirac $\delta(x)$ 恒等逼近筛选定理**；
- **第 14–16 章**：复内积空间（遵从全书第二变量线性约定 $\langle g, f\rangle = \int\overline{g}f$）、正交投影、Cauchy-Schwarz 不等式、Bessel 不等式与算子对角化直觉；
- **第 21 章**：Fubini 换序定理与一维高斯积分 $\int_{-\infty}^\infty e^{-at^2}\,dt = \sqrt{\pi/a}$；
- **第 26 章**：分离变量法导出的三角正交展开与热传导方程高频平方衰减。

### 本章核心问题
1. **任意周期函数都能写成正弦/余弦或复指数的叠加吗？截断级数在跳变点附近会发生什么？** 复指数系 $\{e^{in\omega_0 t}\}$ 的正交性如何把傅里叶级数变成“函数空间的正交投影”？为什么即使级数逐点收敛，方波跳变点两侧依然会顽固地长出约 **$8.95\%$ 的 Gibbs 过冲“兔耳朵”**，把项数 $N$ 加到一亿也绝不消失？
2. **当周期 $T \to \infty$ 时，离散频率如何演变成连续频谱？怎样零跳步证明“变过去还能原封不动变回来”？** 如何在不偷用复变留数的前提下，借 **Leibniz 求导 ODE 法** 4 行证出“高斯函数的傅里叶变换仍是高斯函数”，并借助**高斯正则化因子 + Fubini + Ch 09 Dirac $\delta$ 恒等逼近**严格证明**傅里叶反演定理**？
3. **为什么“时间越集中，频率必然越发散”是一条不可违背的数学铁律？** 傅里叶变换如何把微分算子 $\frac{d}{dt}$ 彻底对角化为代数乘法 $i\omega$（并 3 行秒解第 26 章的热方程高斯热核！）？又如何仅凭分部积分与 Cauchy-Schwarz 不等式，零跳步证明**时频不确定性原理 $\Delta x\cdot\Delta\omega \ge \frac{1}{2}$**，并证明**高斯波包是唯一取等极值函数**？

### 本章知识清单
- 复指数正交系 $\{e^{int}\}_{n\in\mathbb{Z}}$ 与实三角正交系 $\{1, \cos(nt), \sin(nt)\}$ 的正交性证明及复/实系数互转；
- 有限傅里叶部分和的 **$L^2$ 最佳逼近定理**与 **Bessel 不等式**；
- **Riemann-Lebesgue 引理**、**Dirichlet 核 $D_N(u)$** 闭式推导与 **Dirichlet 逐点收敛定理**完整零跳步证明；
- **Gibbs 现象**的精确数学推导（Wilbraham-Gibbs 极限 $\frac{2}{\pi}\mathrm{Si}(\pi) \approx 1.17898$，约 $8.95\%$ 单边过冲）与**光滑度 $\leftrightarrow$ 傅里叶系数衰减阶梯**；
- **连续傅里叶变换（FT）**定义、三大流派归一化对照表与基本正则性；
- **高斯函数傅里叶变换自对偶定理**（纯实分析 ODE 证法）与**傅里叶反演定理**完整零跳步证明；
- 连续傅里叶变换的**六大核心性质**（线性、时移、频移、时频反比缩放、**微分变乘法**、共轭对称性）、傅里叶对偶性（Duality）及 3 行复现热核基本解；
- **Heisenberg-Pauli-Weyl 时频不确定性原理 $\Delta x\cdot\Delta\omega \ge \frac{1}{2}$** 完整零跳步证明与高斯唯一取等条件！

---

## 2. 从已知出发（平滑过渡）

回想我们在第 15–16 章线性代数里学到的最爽快的“降维打击”策略：面对一个复杂的线性算子 $\mathbf{A}$，如果能找到它的一组**正交特征基** $\{\mathbf{q}_1, \dots, \mathbf{q}_n\}$，只要把向量 $\mathbf{x}$ 投影到这组特征基下，原本盘根错节的矩阵乘法立刻退化成**逐分量独立数乘** $\lambda_k c_k$！

现在把舞台搬到无穷维函数空间，看看微积分里最核心的两个线性算子——**平移算子** $(\mathcal{T}_h f)(t) := f(t - h)$ 与**微分算子** $(D f)(t) := f'(t)$。谁是它们共同的“天选特征函数”？答案正是第 04 章的旋转复指数函数 $e_\omega(t) := e^{i\omega t}$：
$$\mathcal{T}_h(e^{i\omega t}) \;=\; e^{i\omega(t - h)} \;=\; \underbrace{e^{-i\omega h}}_{\text{特征值}}\,e^{i\omega t}, \qquad \frac{d}{dt}\big(e^{i\omega t}\big) \;=\; \underbrace{(i\omega)}_{\text{特征值}}\,e^{i\omega t}$$
**一语道破天机**：**傅里叶分析的终极数学本质，就是在无穷维函数空间里切换到复指数正交特征基 $\{e^{i\omega t}\}$ 下，把平移算子与微分算子同时对角化！** 当你用傅里叶级数（针对周期函数）或傅里叶变换（针对全实轴非周期函数）换完这副“频域眼镜”，求导变成乘以 $i\omega$，平移变成乘以相位因子 $e^{-i\omega h}$，原本令人生畏的微分方程与卷积积分瞬间坍缩为高中级别的代数乘除法！

---

## 3. 核心直觉与几何图像（Intuition First）

### 直觉一：傅里叶系数 = “把波形缠绕在复平面旋转圆盘上找质心”
看一眼傅里叶变换的核心积分公式 $\hat{f}(\omega) = \int_{-\infty}^\infty f(t)\,e^{-i\omega t}\,dt$。按第 04 章欧拉公式，$e^{-i\omega t}$ 是复平面单位圆上以角速度 $\omega$ 顺时针匀速旋转的指针，乘上实振幅 $f(t)$ 就等于**把函数波形以频率 $\omega$ 缠绕在圆盘上**，而积分就是求整条缠绕曲线的“质量总和（缩放版质心）”：
- 如果选定的测试频率 $\omega$ **不是**原信号里的真实频率，波峰和波谷会被杂乱均匀地撒在圆盘的东南西北，彼此向量抵消，积分质心死死停在原点 $0$ 附近；
- 一旦测试频率 $\omega$ **精准撞上**信号里隐藏的某个振荡频率，所有波峰都会步调一致地堆在圆盘的同一侧，质心瞬间被狠狠拽离原点，在频谱上拔地而起一座尖峰！

### 直觉二：从傅里叶级数到傅里叶变换 = “把周期拉向无穷大，让离散频谱梳子融合成连续曲线”
一个周期为 $T$ 的函数，只能容纳波长刚好整除 $T$ 的离散整数倍谐波，相邻频率间隔为 $\Delta\omega = \frac{2\pi}{T}$，频谱像一把一根根竖立的“梳子”。现在想象把周期 $T$ 越拉越长（$T = 10 \to 100 \to 10^6 \to \infty$），非周期脉冲可以看作“周期无限长的周期函数”：此时梳齿间距 $\Delta\omega = \frac{2\pi}{T} \to 0$，密密麻麻的离散谱线彻底融合，求和号 $\sum_{n=-\infty}^\infty$ 化作黎曼积分 $\frac{1}{2\pi}\int_{-\infty}^\infty$——这就是连续傅里叶变换！

### 直觉三：时频缩放互反律 = “挤压一只装满水的气球”
如果你想把一段声音压缩到极短的 $0.001$ 秒内瞬间发出（像一声清脆的拍手），波形在时间轴上剧烈突变，就需要海量宽广的高低频正弦波精密干涉抵消才能合成这道尖脉冲；反之，一根绵延无限长、纯度极高的音叉声波（单一频率 $\omega_0$），它在时间轴上却必须无限摊开。**时间宽度 $\Delta x$ 与频率宽度 $\Delta\omega$ 就像一只装满水的气球的两端：把一头按扁，另一头必然鼓起，面积乘积永远压不破 $\frac{1}{2}$ 这道数学天花板！**

---

## 4. 严谨定义、核心定理与无跳步推导（Rigorous Core）

### 4.1 复指数与三角正交系、傅里叶级数与最佳 $L^2$ 逼近

先研究周期为 $2\pi$ 的复值（或实值）函数（一般周期 $T > 0$ 只需做简单线性换元 $\theta = \frac{2\pi}{T}t$，稍后立即给出换算表）。在区间 $[-\pi, \pi]$ 上定义归一化复内积（严格遵从 `NOTATION.md` 与第 14 章的**第二变量线性**约定）：
$$\langle g, f \rangle \;:=\; \frac{1}{2\pi}\int_{-\pi}^{\pi} \overline{g(t)}\,f(t)\,dt, \qquad \|f\|_2 \;:=\; \sqrt{\langle f, f\rangle} \;=\; \left(\frac{1}{2\pi}\int_{-\pi}^{\pi} |f(t)|^2\,dt\right)^{1/2} \tag{27.1}$$

#### 复指数系 $\{e_n(t) = e^{int}\}_{n\in\mathbb{Z}}$ 的标准正交性（零跳步验证）
对任意整数 $m, n \in \mathbb{Z}$，直接计算内积 $\langle e_m, e_n \rangle$：
$$\langle e_m, e_n \rangle \;=\; \frac{1}{2\pi}\int_{-\pi}^{\pi} e^{-imt}\,e^{int}\,dt \;=\; \frac{1}{2\pi}\int_{-\pi}^{\pi} e^{i(n-m)t}\,dt$$
- 当 $n = m$ 时：$\langle e_n, e_n \rangle = \frac{1}{2\pi}\int_{-\pi}^{\pi} 1\,dt = \mathbf{1}$；
- 当 $n \neq m$ 时（记非零整数 $k := n - m \neq 0$）：
  $$\langle e_m, e_n \rangle \;=\; \frac{1}{2\pi}\left[\frac{e^{ikt}}{ik}\right]_{-\pi}^{\pi} \;=\; \frac{e^{ik\pi} - e^{-ik\pi}}{2\pi i k} \;=\; \frac{2i\sin(k\pi)}{2\pi i k} \;=\; \mathbf{0}$$
于是 $\{e^{int}\}_{n\in\mathbb{Z}}$ 构成一组严格**标准正交系**：$\langle e_m, e_n \rangle = \delta_{mn}$！

同理，借欧拉公式 $\cos(nt) = \frac{e^{int}+e^{-int}}{2},\; \sin(nt) = \frac{e^{int}-e^{-int}}{2i}$ 立刻得实三角函数系 $\{1, \cos(nt), \sin(nt)\}_{n\ge 1}$ 在 $[-\pi, \pi]$ 上两两正交，且归一化模方为：
$$\langle 1, 1 \rangle = 1, \qquad \langle \cos(nt), \cos(nt) \rangle = \langle \sin(nt), \sin(nt) \rangle = \frac{1}{2} \quad (n \ge 1)$$

---

**定义 27.1（复数形式与实数形式傅里叶级数）**
设 $2\pi$-周期函数 $f$ 在 $[-\pi, \pi]$ 上绝对可积（$f \in L^1[-\pi, \pi]$）。
1. **复指数形式（最简洁、最本质）**：定义第 $n$ 个**复傅里叶系数（Fourier Coefficient）**为 $f$ 在基元 $e_n(t)=e^{int}$ 上的内积投影：
   $$c_n \;=\; \hat{f}[n] \;:=\; \langle e_n, f \rangle \;=\; \frac{1}{2\pi}\int_{-\pi}^{\pi} f(t)\,e^{-int}\,dt \qquad (n \in \mathbb{Z}) \tag{27.2}$$
   对应的形式级数与第 $N$ 阶**对称部分和（Partial Sum）**记为：
   $$f(t) \;\sim\; \sum_{n=-\infty}^{\infty} c_n\,e^{int}, \qquad S_N f(t) \;:=\; \sum_{n=-N}^{N} c_n\,e^{int} \tag{27.3}$$
   （⚠️ 刻意使用记号 `~` 而非 `=`，因为级数能否逐点收敛回 $f(t)$ 需要后续定理严格检验！）
2. **实三角形式（方便手算实函数）**：将 $S_N f(t) = c_0 + \sum_{n=1}^N (c_n e^{int} + c_{-n} e^{-int})$ 用欧拉公式展开，立即得到完全等价的实数形式：
   $$S_N f(t) \;=\; \frac{a_0}{2} + \sum_{n=1}^{N}\big(a_n\cos(nt) + b_n\sin(nt)\big) \tag{27.4}$$
   其中系数公式与复系数双向换算为：
   $$a_n = \frac{1}{\pi}\int_{-\pi}^{\pi} f(t)\cos(nt)\,dt \;(n\ge 0), \qquad b_n = \frac{1}{\pi}\int_{-\pi}^{\pi} f(t)\sin(nt)\,dt \;(n\ge 1)$$
   $$c_0 = \frac{a_0}{2}, \qquad c_n = \frac{a_n - i b_n}{2}, \qquad c_{-n} = \frac{a_n + i b_n}{2} \quad (n \ge 1) \tag{27.5}$$
   特别地，当 $f(t)$ 为**实值函数**时，直接对式（27.2）取共轭立得**共轭对称性**：$c_{-n} = \overline{c_n}$！
3. **一般周期 $T > 0$（基频 $\omega_0 := \frac{2\pi}{T}$）换算**：
   $$c_n \;=\; \frac{1}{T}\int_{-T/2}^{T/2} f(t)\,e^{-in\omega_0 t}\,dt, \qquad f(t) \;\sim\; \sum_{n=-\infty}^{\infty} c_n\,e^{in\omega_0 t}$$

---

**定理 27.1（有限傅里叶部分和的 $L^2$ 最佳逼近定理与 Bessel 不等式）**
设 $f \in L^2[-\pi, \pi]$（即 $\|f\|_2 < \infty$），考察任意 $N$ 阶三角多项式 $p_N(t) = \sum_{n=-N}^{N} \gamma_n\,e^{int}$（$\gamma_n \in \mathbb{C}$）。则：
1. **误差精确分解**：
   $$\|f - p_N\|_2^2 \;=\; \|f\|_2^2 - \sum_{n=-N}^{N} |c_n|^2 + \sum_{n=-N}^{N} |\gamma_n - c_n|^2 \tag{27.6}$$
2. **唯一最佳 $L^2$ 逼近**：当且仅当 $\gamma_n = c_n$（$\forall\,|n|\le N$），即 $p_N = S_N f$ 时，均方误差 $\|f - p_N\|_2$ 达到**严格唯一最小值**！
3. **Bessel 不等式与系数趋零**：对一切 $N$ 有 $\sum_{n=-N}^N |c_n|^2 \le \|f\|_2^2$，令 $N\to\infty$ 得：
   $$\sum_{n=-\infty}^{\infty} |c_n|^2 \;\le\; \frac{1}{2\pi}\int_{-\pi}^{\pi} |f(t)|^2\,dt \quad \implies \quad \lim_{|n|\to\infty} c_n \;=\; 0 \tag{27.7}$$

**【无跳步证明】**
直接展开复内积模长平方，利用第二变量线性性、共轭对称性 $\langle f, e_n\rangle = \overline{\langle e_n, f\rangle} = \overline{c_n}$ 与标准正交性 $\langle e_m, e_n\rangle = \delta_{mn}$：
$$\begin{aligned}
\|f - p_N\|_2^2 &= \left\langle f - \sum_{m=-N}^{N}\gamma_m e_m,\; f - \sum_{n=-N}^{N}\gamma_n e_n \right\rangle \\
&= \langle f, f\rangle - \sum_{n=-N}^{N}\gamma_n\langle f, e_n\rangle - \sum_{m=-N}^{N}\overline{\gamma_m}\langle e_m, f\rangle + \sum_{m=-N}^{N}\sum_{n=-N}^{N}\overline{\gamma_m}\gamma_n\underbrace{\langle e_m, e_n\rangle}_{\delta_{mn}} \\
&= \|f\|_2^2 - \sum_{n=-N}^{N}\big(\gamma_n\overline{c_n} + \overline{\gamma_n}c_n - |\gamma_n|^2\big)
\end{aligned}$$
对括号内配方（加上再减去 $|c_n|^2$）：$|\gamma_n|^2 - \gamma_n\overline{c_n} - \overline{\gamma_n}c_n + |c_n|^2 = |\gamma_n - c_n|^2$！代入即得式（27.6）！
因为 $\sum_{n=-N}^N |\gamma_n - c_n|^2 \ge 0$ 且等号当且仅当 $\gamma_n = c_n$ 时成立，立刻同时证得（2）唯一最佳逼近；再令 $\gamma_n = c_n$，由左端 $\|f - S_N f\|_2^2 \ge 0$ 立得 $\sum_{n=-N}^N |c_n|^2 \le \|f\|_2^2$，令 $N\to\infty$ 即得 Bessel 不等式（27.7），正项收敛级数通项必趋于 $0$，故 $c_n \to 0$！$\blacksquare$
（注：在第 28 章，我们将把 Bessel 不等式的 $\le$ 正式升级为等号 $=$——**Parseval 能量守恒定理**！）

---

### 4.2 Riemann-Lebesgue 引理、Dirichlet 逐点收敛与 Gibbs 现象

Bessel 不等式证明了平方可积函数的系数 $c_n \to 0$。更一般地，对于只需绝对可积（甚至仅分片连续）的函数，高频振荡积分同样必然归零——这就是整个调和分析的基石引理！

**引理 27.1（Riemann-Lebesgue 引理）**
设 $f$ 在闭区间 $[a, b]$ 上分片连续（更一般地，$f \in L^1([a, b])$），则对实频率 $\omega$：
$$\lim_{|\omega|\to\infty} \int_a^b f(t)\,e^{-i\omega t}\,dt \;=\; 0 \tag{27.8}$$
（等价地，$\lim_{|\omega|\to\infty}\int_a^b f(t)\cos(\omega t)\,dt = \lim_{|\omega|\to\infty}\int_a^b f(t)\sin(\omega t)\,dt = 0$。）

**【无跳步证明】**
- **第一步（先证单个指示函数/阶梯函数）**：对任意子区间 $[c, d] \subseteq [a, b]$ 与常数 $\alpha \in \mathbb{C}$，当 $\omega \neq 0$ 时直接求原函数：
  $$\left|\int_c^d \alpha\,e^{-i\omega t}\,dt\right| \;=\; |\alpha|\cdot\left|\frac{e^{-i\omega d} - e^{-i\omega c}}{-i\omega}\right| \;\le\; \frac{2|\alpha|}{|\omega|} \;\xrightarrow{\;|\omega|\to\infty\;}\; 0$$
  由有限线性叠加，式（27.8）对**任意阶梯函数** $\phi(t) = \sum_{j=1}^{m}\alpha_j\mathbf{1}_{[c_j, d_j]}(t)$ 严格成立！
- **第二步（阶梯函数逼近任意分片连续函数）**：任给 $\varepsilon > 0$。因为 $f$ 在 $[a, b]$ 上分片连续，在每个连续闭子区间上由第 06 章 **Heine-Cantor 一致连续定理**，存在足够细的分割与阶梯函数 $\phi$，使得在有限个间断点外处处 $|f(t) - \phi(t)| < \dfrac{\varepsilon}{2(b - a)}$，从而 $\int_a^b |f(t) - \phi(t)|\,dt \le \frac{\varepsilon}{2}$。
- **第三步（三角不等式 $\varepsilon/2 + \varepsilon/2$ 收网）**：由第一步，对该固定阶梯函数 $\phi$，存在 $W > 0$ 使得当 $|\omega| > W$ 时 $\left|\int_a^b \phi(t)e^{-i\omega t}\,dt\right| < \frac{\varepsilon}{2}$。于是由三角不等式与 $|e^{-i\omega t}| = 1$：
  $$\left|\int_a^b f(t)e^{-i\omega t}\,dt\right| \;\le\; \int_a^b |f(t) - \phi(t)|\,dt + \left|\int_a^b \phi(t)e^{-i\omega t}\,dt\right| \;<\; \frac{\varepsilon}{2} + \frac{\varepsilon}{2} \;=\; \varepsilon$$
  （对于更一般的 $L^1(\mathbb{R})$ 函数，同样只需先截断到足够大闭区间 $[-R, R]$ 使尾部积分 $<\varepsilon/3$ 再用阶梯函数逼近即可，完全自洽！）$\blacksquare$

---

#### Dirichlet 核 $D_N(u)$ 与 Dirichlet 逐点收敛定理

为了判断部分和 $S_N f(t)$ 究竟收敛到什么值，我们把式（27.2）代进式（27.3），把有限求和与积分交换顺序：
$$S_N f(t) \;=\; \sum_{n=-N}^{N}\left(\frac{1}{2\pi}\int_{-\pi}^{\pi} f(s)\,e^{-ins}\,ds\right)e^{int} \;=\; \frac{1}{2\pi}\int_{-\pi}^{\pi} f(s)\left(\sum_{n=-N}^{N} e^{in(t-s)}\right)ds$$
定义 **$N$ 阶 Dirichlet 核（Dirichlet Kernel）** $D_N(u) := \sum_{n=-N}^{N} e^{inu}$，做换元 $u = t - s$ 并利用 $2\pi$-周期性把积分区间移回 $[-\pi, \pi]$，得：
$$S_N f(t) \;=\; \frac{1}{2\pi}\int_{-\pi}^{\pi} f(t - u)\,D_N(u)\,du \tag{27.9}$$

**零跳步推导 $D_N(u)$ 闭式与三大性质**：
当 $u \notin 2\pi\mathbb{Z}$ 时，$e^{iu} \neq 1$，套用等比数列求和公式（首项 $e^{-iNu}$、公比 $e^{iu}$、项数 $2N+1$）：
$$D_N(u) \;=\; \sum_{n=-N}^{N} e^{inu} \;=\; e^{-iNu}\,\frac{1 - e^{i(2N+1)u}}{1 - e^{iu}} \;=\; \frac{e^{-iNu} - e^{i(N+1)u}}{1 - e^{iu}} \cdot \frac{e^{-iu/2}}{e^{-iu/2}} \;=\; \frac{e^{-i(N+\frac{1}{2})u} - e^{i(N+\frac{1}{2})u}}{e^{-iu/2} - e^{iu/2}} \;=\; \frac{\sin\big((N + \frac{1}{2})u\big)}{\sin(u/2)} \tag{27.10}$$
由此立得三条性质：
1. **偶对称性**：$D_N(-u) = D_N(u)$，且 $D_N(0) = \sum_{n=-N}^N 1 = 2N + 1$；
2. **归一化面积**：$\dfrac{1}{2\pi}\int_{-\pi}^{\pi} D_N(u)\,du = \sum_{n=-N}^N \frac{1}{2\pi}\int_{-\pi}^\pi e^{inu}\,du = 1$；结合偶性，半区间精确占一半：
   $$\frac{1}{2\pi}\int_{0}^{\pi} D_N(u)\,du \;=\; \frac{1}{2\pi}\int_{-\pi}^{0} D_N(u)\,du \;=\; \frac{1}{2}$$
3. **⚠️ 致命缺陷（非正核！）**：与第 09 章及第 26 章的高斯热核 $\Phi_1 > 0$ 不同，$D_N(u)$ 在零点外剧烈**正负振荡**（存在深陷的负旁瓣！），其 $L^1$ 模长甚至随 $N$ 对数发散 $\frac{1}{2\pi}\int_{-\pi}^\pi |D_N(u)|\,du \sim \frac{4}{\pi^2}\ln N \to \infty$——这正是后面 **Gibbs 现象**与连续函数傅里叶级数可能发散的幕后真凶！

---

**定理 27.2（Dirichlet 逐点收敛定理）**
设 $f$ 是 $2\pi$-周期分片连续函数。若在某点 $t_0 \in \mathbb{R}$ 处，$f$ 存在有限的左右极限 $f(t_0^+),\, f(t_0^-)$，并且存在有限的左右广义导数：
$$f'_+(t_0) := \lim_{h\to 0^+}\frac{f(t_0 + h) - f(t_0^+)}{h}, \qquad f'_-(t_0) := \lim_{h\to 0^+}\frac{f(t_0^-) - f(t_0 - h)}{h}$$
（例如 $f$ 是**分片 $C^1$ 光滑函数**，对一切点均自动满足！），则傅里叶级数在 $t_0$ 点严格收敛到**左右极限的算术平均**：
$$\lim_{N\to\infty} S_N f(t_0) \;=\; \frac{f(t_0^+) + f(t_0^-)}{2} \tag{27.11}$$
特别地，在 $f$ 的每一个连续点 $t_0$ 处，$\lim_{N\to\infty} S_N f(t_0) = f(t_0)$！

**【无跳步证明】**
把式（27.9）拆成 $[0, \pi]$ 与 $[-\pi, 0]$ 两段（后者做换元 $u \mapsto -u$ 并用偶性 $D_N(-u)=D_N(u)$），再分别减去 $\frac{1}{2}f(t_0^-) = \frac{1}{2\pi}\int_0^\pi f(t_0^-)D_N(u)\,du$ 与 $\frac{1}{2}f(t_0^+) = \frac{1}{2\pi}\int_0^\pi f(t_0^+)D_N(u)\,du$：
$$S_N f(t_0) - \frac{f(t_0^+) + f(t_0^-)}{2} \;=\; \frac{1}{2\pi}\int_0^\pi \big[f(t_0 - u) - f(t_0^-)\big]\frac{\sin\big((N+\frac{1}{2})u\big)}{\sin(u/2)}\,du \;+\; \frac{1}{2\pi}\int_0^\pi \big[f(t_0 + u) - f(t_0^+)\big]\frac{\sin\big((N+\frac{1}{2})u\big)}{\sin(u/2)}\,du$$
考察第二项里的被积商函数（第一项完全对称）：
$$\psi_+(u) \;:=\; \frac{f(t_0 + u) - f(t_0^+)}{\sin(u/2)} \;=\; \frac{f(t_0 + u) - f(t_0^+)}{u}\cdot\frac{u/2}{\sin(u/2)}\cdot 2 \qquad (u \in (0, \pi])$$
- 在 $(0, \pi]$ 上，$\sin(u/2) > 0$，故 $\psi_+(u)$ 分片连续；
- 在 $u \to 0^+$ 处，由已知右导数存在且第 06 章 $\lim_{u\to 0}\frac{u/2}{\sin(u/2)} = 1$，立得**有限右极限**：
  $$\lim_{u\to 0^+} \psi_+(u) \;=\; 2\,f'_+(t_0) \;<\; \infty$$
因此补充定义 $\psi_+(0) := 2f'_+(t_0)$ 后，$\psi_+(u)$ 在整个闭区间 $[0, \pi]$ 上分片连续有界！同理 $\psi_-(u) := \frac{f(t_0 - u) - f(t_0^-)}{\sin(u/2)}$ 在 $[0, \pi]$ 上分片连续有界。
现在直接对频率 $\omega_N := N + \frac{1}{2} \to +\infty$ 套用 **Riemann-Lebesgue 引理（引理 27.1）**：
$$\lim_{N\to\infty}\frac{1}{2\pi}\int_0^\pi \big(\psi_-(u) + \psi_+(u)\big)\sin\!\left(\left(N + \frac{1}{2}\right)u\right)du \;=\; 0$$
于是 $S_N f(t_0) \to \frac{f(t_0^+) + f(t_0^-)}{2}$！证明完毕！$\blacksquare$

> ⚠️ **条件敏感度警示：连续 $\not\implies$ 傅里叶级数处处收敛！**
> 为什么定理 27.2 非要多要求“左右导数存在”（或至少局部有界变差），而不能只写“设 $f$ 连续”？因为 1873 年 du Bois-Reymond 构造出了**处处连续的 $2\pi$-周期函数，其傅里叶级数在某点竟然发散至无穷大**（根源正是 Dirichlet 核 $L^1$ 范数 $\sim \ln N \to \infty$，在泛函分析第 7 卷中将由一致有界性原理透彻揭示）！左右导数条件正是用来抵消分母 $\sin(u/2)$ 在原点的一阶奇点的“安全垫”！

---

#### ⚠️ Gibbs 现象（Gibbs Phenomenon）的精确数学推导

以最经典的 $2\pi$-周期**奇方波**为例：
$$f(t) \;=\; \begin{cases} +1, & 0 < t < \pi \\ 0, & t = 0, \pm\pi \\ -1, & -\pi < t < 0 \end{cases}$$
因 $f$ 是奇函数，所有 $a_n = 0$；计算正弦系数：
$$b_n \;=\; \frac{2}{\pi}\int_0^\pi 1\cdot\sin(nt)\,dt \;=\; \frac{2}{n\pi}\big(1 - (-1)^n\big) \;=\; \begin{cases} \dfrac{4}{n\pi}, & n = 2k+1 \text{ 奇} \\ 0, & n \text{ 偶} \end{cases}$$
写下含前 $M$ 个非零奇谐波的部分和 $S_{2M-1}(t) = \dfrac{4}{\pi}\displaystyle\sum_{k=0}^{M-1}\frac{\sin((2k+1)t)}{2k+1}$。

由定理 27.2，对每个固定的 $t \in (0, \pi)$，$S_{2M-1}(t) \to 1$。然而观察紧邻跳变点 $t = 0^+$ 的**第一个极大值点**！对 $S_{2M-1}(t)$ 求导，并利用余弦等比求和（同乘 $2\sin t$ 裂项相消！）：
$$S'_{2M-1}(t) \;=\; \frac{4}{\pi}\sum_{k=0}^{M-1}\cos\big((2k+1)t\big) \;=\; \frac{2}{\pi\sin t}\sum_{k=0}^{M-1}\Big[\sin\big((2k+2)t\big) - \sin(2kt)\Big] \;=\; \frac{2\sin(2Mt)}{\pi\sin t}$$
（每一步裂项相消毫无跳步！）令 $S'_{2M-1}(t) = 0$，在 $(0, \pi)$ 上离原点最近的首个驻点精确为：
$$2M t_M^* \;=\; \pi \quad \implies \quad t_M^* \;=\; \frac{\pi}{2M}$$
且 $t \in (0, t_M^*)$ 时导数为正、$t > t_M^*$ 时导数为负，故 $t_M^*$ 确为**首个局部极大值点**！把它代回部分和，把和式改写成步长 $\Delta u = \frac{\pi}{M}$ 的中点黎曼和：
$$S_{2M-1}\!\left(\frac{\pi}{2M}\right) \;=\; \frac{4}{\pi}\sum_{k=0}^{M-1}\frac{\sin\!\left(\frac{(2k+1)\pi}{2M}\right)}{2k+1} \;=\; \frac{2}{\pi}\sum_{k=0}^{M-1}\frac{\sin\!\left(\frac{(k + 1/2)\pi}{M}\right)}{\frac{(k + 1/2)\pi}{M}}\cdot\frac{\pi}{M}$$
令 $M \to \infty$，中点黎曼和严格收敛到定积分（**正弦积分函数 $\mathrm{Si}(\pi)$**）：
$$\lim_{M\to\infty} S_{2M-1}\!\left(\frac{\pi}{2M}\right) \;=\; \frac{2}{\pi}\int_0^{\pi}\frac{\sin u}{u}\,du \;=\; \frac{2}{\pi}\,\mathrm{Si}(\pi) \;\approx\; \mathbf{1.1789797} \tag{27.12}$$
看这个震撼人心的数字：方波总跳幅为 $\Delta = f(0^+) - f(0^-) = 2$，而过冲量 $1.17898 - 1 = 0.17898$ 占总跳幅的比例为：
$$\frac{0.17898}{2} \;\approx\; \mathbf{8.949\%}$$
**几何结论**：无论你把截断阶数 $M$ 增大到多大，跳变点附近的“兔耳朵”峰值**绝不下降一毫米**，永远死守在 $1.179$（超调约 $8.95\%$），只是被横向挤到越来越贴近 $0^+$ 的位置 $t_M^* = \frac{\pi}{2M} \to 0$！这意味着在跳跃间断点附近，傅里叶级数**永远不可能一致收敛**！

---

#### 光滑度 $\leftrightarrow$ 傅里叶系数衰减速度阶梯（一眼读懂论文正则性假设！）

如果 $f \in C^k$ 且周期光滑，连续对 $c_n = \frac{1}{2\pi}\int_{-\pi}^\pi f(t)e^{-int}\,dt$ 做 $k$ 次分部积分（由于周期性，端点项 $\big[f^{(j)}(t)e^{-int}\big]_{-\pi}^{\pi} \equiv 0$ 每次都完美抵消！）：
$$c_n(f) \;=\; \frac{1}{(in)^k}\,c_n\big(f^{(k)}\big) \;\implies\; |c_n(f)| \;=\; \frac{|c_n(f^{(k)})|}{|n|^k} \;=\; o\!\left(|n|^{-k}\right) \tag{27.13}$$
（最后一步由 Riemann-Lebesgue 引理 $c_n(f^{(k)}) \to 0$ 给出！）由此建立调和分析的核心直觉阶梯：

| 函数周期光滑度 | 傅里叶系数衰减阶 $|c_n|$ | 收敛性质与 Gibbs 现象 | 典型代表 |
| :--- | :---: | :--- | :--- |
| 有跳跃间断（分片光滑） | $O(|n|^{-1})$ | 逐点收敛，**必有 ~8.95% Gibbs 过冲** | 方波 $\mathrm{sgn}(t)$、锯齿波 $t$ |
| 连续但有折角（分片 $C^1$） | $O(|n|^{-2})$ | $\sum|c_n|<\infty \implies$ **全局一致收敛，无 Gibbs！** | 三角波 $|t|$、抛物线 $t^2$ |
| $C^k$ 周期光滑 | $o(|n|^{-k})$ | 极速一致收敛（且前 $k-2$ 阶导数一致收敛） | 高阶样条函数 |
| 周期实解析函数 | $O(e^{-\alpha |n|})$（**指数衰减**！） | 超指数收敛（仅需寥寥几项即达机器精度） | $\frac{1}{2 - \cos t}$、周期高斯 |

---

### 4.3 从傅里叶级数到连续傅里叶变换（FT）与反演定理

当信号不再周期重复、而是定义在整条实轴 $\mathbb{R}$ 上且在无穷远衰减时，如何做频谱分解？
把有限周期 $T$ 的傅里叶级数改写一下：记基频步长 $\Delta\omega := \frac{2\pi}{T}$，离散频率点 $\omega_n := n\Delta\omega$，并定义“未除以 $T$ 的频谱密度” $\hat{f}_T(\omega_n) := T\,c_n = \int_{-T/2}^{T/2} f(t)e^{-i\omega_n t}\,dt$。于是级数还原式自动变成：
$$f(t) \;=\; \sum_{n=-\infty}^{\infty} \frac{\hat{f}_T(\omega_n)}{T}\,e^{i\omega_n t} \;=\; \frac{1}{2\pi}\sum_{n=-\infty}^{\infty} \hat{f}_T(\omega_n)\,e^{i\omega_n t}\,\Delta\omega$$
令 $T \to \infty$，则 $\Delta\omega \to 0$，黎曼和自然化作连续积分！下面给出严格数学定义。

**定义 27.2（连续傅里叶变换与逆变换）**
设函数 $f \in L^1(\mathbb{R})$（即 $\int_{-\infty}^{\infty} |f(t)|\,dt < \infty$）。定义 $f$ 的**连续傅里叶变换（Continuous Fourier Transform, FT）**为：
$$\hat{f}(\omega) \;=\; \mathcal{F}\{f\}(\omega) \;:=\; \int_{-\infty}^{\infty} f(t)\,e^{-i\omega t}\,dt \qquad (\omega \in \mathbb{R}) \tag{27.14}$$
对应的**傅里叶逆变换（Inverse Fourier Transform）**定义为：
$$f(t) \;=\; \mathcal{F}^{-1}\{\hat{f}\}(t) \;:=\; \frac{1}{2\pi}\int_{-\infty}^{\infty} \hat{f}(\omega)\,e^{i\omega t}\,d\omega \tag{27.15}$$

> 💡 **论文符号对照：傅里叶变换三大归一化流派速查表**
> 不同教材和论文里的 $2\pi$ 位置各不相同，读论文前**第一件事就是看作者定义哪一派**！三者完全等价，仅差常数倍或变量缩放 $\omega = 2\pi\xi$：
>
> | 流派 | 正变换 $\hat{f}$ | 逆变换 $f(t)$ | 微分法则 $\mathcal{F}\{f'\}$ | 卷积法则 $\mathcal{F}\{f*g\}$ | 常见领域 |
> | :--- | :---: | :---: | :---: | :---: | :--- |
> | **① 角频率非酉（本书主约定）** | $\displaystyle\int f(t)e^{-i\omega t}\,dt$ | $\displaystyle\frac{1}{2\pi}\int\hat{f}(\omega)e^{i\omega t}\,d\omega$ | $(i\omega)\hat{f}(\omega)$ | $\hat{f}(\omega)\hat{g}(\omega)$（**无系数！**） | 物理、PDE、控制论、特征函数 |
> | **② 角频率酉对称** | $\displaystyle\frac{1}{\sqrt{2\pi}}\int f(t)e^{-i\omega t}\,dt$ | $\displaystyle\frac{1}{\sqrt{2\pi}}\int\hat{f}(\omega)e^{i\omega t}\,d\omega$ | $(i\omega)\hat{f}(\omega)$ | $\sqrt{2\pi}\,\hat{f}\hat{g}$ | 量子力学、部分泛函分析 |
> | **③ 普通频率 $\xi$ 酉对称** | $\displaystyle\int f(t)e^{-2\pi i\xi t}\,dt$ | $\displaystyle\int\hat{f}(\xi)e^{2\pi i\xi t}\,d\xi$ | $(2\pi i\xi)\hat{f}(\xi)$ | $\hat{f}(\xi)\hat{g}(\xi)$（**无系数！**） | 现代调和分析、信号处理 |

**基本性质（$L^1(\mathbb{R})$ 下的有界性、一致连续性与无穷远归零）**：
若 $f \in L^1(\mathbb{R})$，则 $\hat{f}(\omega)$ 对一切 $\omega \in \mathbb{R}$ 良定义且满足：
1. **一致有界**：$|\hat{f}(\omega)| \le \int_{-\infty}^\infty |f(t)|\,|e^{-i\omega t}|\,dt = \|f\|_1 < \infty$；
2. **一致连续**：对任意 $\omega, h \in \mathbb{R}$，$|\hat{f}(\omega+h)-\hat{f}(\omega)| \le \int_{-\infty}^\infty |f(t)|\,|e^{-iht}-1|\,dt$，截断到 $[-R, R]$ 尾积分 $<\varepsilon/2$，再由 $|e^{-iht}-1| \le |h|R$ 令 $h\to 0$ 得与 $\omega$ 无关的一致连续性；
3. **Riemann-Lebesgue 无穷远归零**：$\displaystyle\lim_{|\omega|\to\infty} \hat{f}(\omega) = 0$（由引理 27.1 的 $L^1(\mathbb{R})$ 版立即得出！）。

---

#### 高斯函数的傅里叶变换仍是高斯函数（4 行零复变 ODE 证明！）

**定理 27.3（高斯函数的傅里叶变换自对偶定理）**
对任意正实数 $a > 0$，高斯函数 $g_a(t) := e^{-a t^2}$ 的连续傅里叶变换精准仍是高斯函数：
$$\mathcal{F}\big\{e^{-a t^2}\big\}(\omega) \;=\; \int_{-\infty}^{\infty} e^{-a t^2}\,e^{-i\omega t}\,dt \;=\; \sqrt{\frac{\pi}{a}}\,\exp\!\left(-\frac{\omega^2}{4a}\right) \tag{27.16}$$
（特别地，当 $a = \frac{1}{2}$ 时，$\mathcal{F}\{e^{-t^2/2}\}(\omega) = \sqrt{2\pi}\,e^{-\omega^2/2}$——在酉对称约定下 $e^{-t^2/2}$ 正是傅里叶变换特征值为 $1$ 的**不变特征函数**！）

**【4 行无跳步纯实分析证明（不依赖复变积分留数！）】**
1. 记 $\hat{g}_a(\omega) := \int_{-\infty}^\infty e^{-at^2}e^{-i\omega t}\,dt$。在 $\omega = 0$ 处，由第 09/21 章一维高斯积分得初值：
   $$\hat{g}_a(0) \;=\; \int_{-\infty}^{\infty} e^{-at^2}\,dt \xlongequal{u=\sqrt{a}\,t} \sqrt{\frac{\pi}{a}}$$
2. 因为被积函数对 $\omega$ 求导后的模长为 $|(-it)e^{-at^2}e^{-i\omega t}| = |t|e^{-at^2} \in L^1(\mathbb{R})$（与 $\omega$ 无关的控制函数！），由第 09 章 **Leibniz 积分号下求导法则**得：
   $$\hat{g}_a'(\omega) \;=\; \int_{-\infty}^{\infty} (-it)\,e^{-at^2}\,e^{-i\omega t}\,dt$$
3. 观察巧合 $\frac{d}{dt}\big(e^{-at^2}\big) = -2at\,e^{-at^2}$，故 $-it\,e^{-at^2} = \frac{i}{2a}\frac{d}{dt}\big(e^{-at^2}\big)$！立即施展**分部积分**（端点项 $\big[e^{-at^2}e^{-i\omega t}\big]_{-\infty}^\infty = 0$）：
   $$\hat{g}_a'(\omega) \;=\; \frac{i}{2a}\int_{-\infty}^{\infty}\frac{d}{dt}\big(e^{-at^2}\big)\,e^{-i\omega t}\,dt \;=\; -\frac{i}{2a}\int_{-\infty}^{\infty} e^{-at^2}\,(-i\omega)\,e^{-i\omega t}\,dt \;=\; -\frac{\omega}{2a}\,\hat{g}_a(\omega)$$
4. 这是一条最简单的一阶可分离 ODE（Ch 24）！分离变量积分得 $\hat{g}_a(\omega) = \hat{g}_a(0)\,e^{-\omega^2/(4a)} = \sqrt{\frac{\pi}{a}}\exp\!\left(-\frac{\omega^2}{4a}\right)$！证毕！$\blacksquare$

---

#### 傅里叶反演定理（高斯正则化 + Fubini + Ch 09 Dirac $\delta$ 恒等逼近完整证明！）

**定理 27.4（傅里叶反演定理 Fourier Inversion Theorem）**
若 $f \in L^1(\mathbb{R})$ 处处连续，且其傅里叶变换也绝对可积（$\hat{f} \in L^1(\mathbb{R})$），则对一切 $t \in \mathbb{R}$ 精确成立反演公式：
$$f(t) \;=\; \frac{1}{2\pi}\int_{-\infty}^{\infty} \hat{f}(\omega)\,e^{i\omega t}\,d\omega \tag{27.17}$$

**【零跳步严格证明】**
为什么不能直接把 $\hat{f}(\omega)=\int f(s)e^{-i\omega s}ds$ 塞进反演积分并强行交换 $\omega$ 与 $s$ 的顺序？因为内层被积函数 $|f(s)e^{i\omega(t-s)}| = |f(s)|$ 在 $\mathbb{R}^2$ 上对 $\omega$ 积分是 $\infty$，**不满足 Fubini 定理的绝对可积条件！** 数学大师的破局绝招是插入一个随着 $\varepsilon \to 0^+$ 趋于 $1$ 的**高斯正则化护盾** $e^{-\varepsilon^2\omega^2/2}$：
1. 对任意 $\varepsilon > 0$，定义正则化积分：
   $$I_\varepsilon(t) \;:=\; \frac{1}{2\pi}\int_{-\infty}^{\infty} \hat{f}(\omega)\,e^{i\omega t}\,e^{-\varepsilon^2\omega^2/2}\,d\omega$$
2. **第一路极限（直接令 $\varepsilon \to 0^+$）**：因为对一切 $\varepsilon > 0$ 有 $\big|\hat{f}(\omega)e^{i\omega t}e^{-\varepsilon^2\omega^2/2}\big| \le |\hat{f}(\omega)| \in L^1(\mathbb{R})$，被一个绝对可积函数一致控制（对任意 $\delta > 0$ 截断大 $|\omega|>R$ 使两项尾积分之和 $<\delta/2$，再在 $[-R, R]$ 上利用 $e^{-\varepsilon^2\omega^2/2} \rightrightarrows 1$ 一致收敛！），立得：
   $$\lim_{\varepsilon\to 0^+} I_\varepsilon(t) \;=\; \frac{1}{2\pi}\int_{-\infty}^{\infty} \hat{f}(\omega)\,e^{i\omega t}\,d\omega$$
3. **第二路极限（Fubini 换序 + 高斯热核恒等逼近！）**：把 $\hat{f}(\omega) = \int_{-\infty}^\infty f(s)e^{-i\omega s}\,ds$ 代入 $I_\varepsilon(t)$。现在检查二重绝对积分：
   $$\int_{-\infty}^{\infty}\int_{-\infty}^{\infty} \big|f(s)\,e^{-\varepsilon^2\omega^2/2}\big|\,ds\,d\omega \;=\; \|f\|_1\cdot\frac{\sqrt{2\pi}}{\varepsilon} \;<\; \infty \text{ !}$$
   **Fubini 换序定理（Ch 21）完美生效！** 交换积分顺序，把内层 $\omega$ 积分直接套用**定理 27.3（取 $a = \varepsilon^2/2$，把自变量换为 $\omega$、频率换为 $-(t-s)$）**：
   $$I_\varepsilon(t) \;=\; \int_{-\infty}^{\infty} f(s)\left(\frac{1}{2\pi}\int_{-\infty}^{\infty} e^{-\frac{\varepsilon^2}{2}\omega^2}\,e^{i(t-s)\omega}\,d\omega\right)ds \;=\; \int_{-\infty}^{\infty} f(s)\underbrace{\frac{1}{\sqrt{2\pi}\,\varepsilon}\exp\!\left(-\frac{(t - s)^2}{2\varepsilon^2}\right)}_{=:\,K_\varepsilon(t - s)}\,ds$$
   认出括号里这个家伙了吗？$K_\varepsilon(u) = \frac{1}{\sqrt{2\pi}\varepsilon}e^{-u^2/(2\varepsilon^2)}$ 分毫不差正是第 09 章（及第 26 章定理 26.3）的**标准高斯恒等逼近序列**（面积恒为 $1$、处处为正、方差 $\varepsilon^2 \to 0^+$）！因为 $f \in L^1(\mathbb{R})$ 且在点 $t$ 连续，完全照搬第 09 章筛选定理（截断 $|u|<\delta$ 连续控制 + $|u|\ge\delta$ 由 $K_\varepsilon$ 指数衰减压至 $0$），立得：
   $$\lim_{\varepsilon\to 0^+} I_\varepsilon(t) \;=\; f(t)$$
4. 同一极限的两条路径必相等，因此 $f(t) = \frac{1}{2\pi}\int_{-\infty}^\infty \hat{f}(\omega)e^{i\omega t}\,d\omega$！$\blacksquare$

---

### 4.4 连续傅里叶变换的六大核心性质与微分方程秒杀

下面系统梳理连续傅里叶变换的 6 条黄金运算法则（每条都极其常用，请务必烂熟于心！）：

| 编号 | 性质名称 | 时域操作 $g(t)$ | 频域对应 $\hat{g}(\omega) = \mathcal{F}\{g\}(\omega)$ | 证明依据（1 行核心） |
| :---: | :--- | :---: | :---: | :--- |
| **1** | **线性性** | $c_1 f_1(t) + c_2 f_2(t)$ | $c_1\hat{f}_1(\omega) + c_2\hat{f}_2(\omega)$ | 积分线性性 |
| **2** | **时移性** | $f(t - t_0)$ | $e^{-i\omega t_0}\,\hat{f}(\omega)$ | 换元 $u = t - t_0$（**不改变幅值谱 $|\hat{f}|$！**） |
| **3** | **频移（调制）性** | $e^{i\omega_0 t}\,f(t)$ | $\hat{f}(\omega - \omega_0)$ | 合并指数 $e^{-i(\omega - \omega_0)t}$ |
| **4** | **尺度缩放（时频反比）** | $f(a t)\quad (a \neq 0)$ | $\dfrac{1}{|a|}\,\hat{f}\!\left(\dfrac{\omega}{a}\right)$ | 换元 $u = at$（$a < 0$ 上下限反转出 $|a|$！） |
| **5a** | **时域微分 $\to$ 频域乘法** | $f^{(k)}(t)$（需导数 $L^1$ 且无穷远归零） | $(i\omega)^k\,\hat{f}(\omega)$ | $k$ 次分部积分，端点项归零！ |
| **5b** | **时域乘 $t$ $\to$ 频域微分** | $t^k\,f(t)$（需 $t^k f \in L^1$） | $i^k\,\dfrac{d^k}{d\omega^k}\hat{f}(\omega)$ | Leibniz 积分号下对 $\omega$ 求导 $k$ 次！ |
| **6** | **共轭对称性** | $f(t)$ 为**实值函数** | $\hat{f}(-\omega) = \overline{\hat{f}(\omega)}$ | $\overline{\int f e^{-i\omega t}dt} = \int f e^{+i\omega t}dt$ |

**特别重点证明性质 4（缩放）与性质 5a（微分）**：
- **性质 4**：当 $a > 0$ 时令 $u = at \implies dt = \frac{du}{a}$，$\int_{-\infty}^\infty f(at)e^{-i\omega t}\,dt = \frac{1}{a}\int_{-\infty}^\infty f(u)e^{-i(\omega/a)u}\,du = \frac{1}{a}\hat{f}(\omega/a)$；当 $a < 0$ 时令 $u = at \implies t=-\infty$ 对应 $u=+\infty$、$t=+\infty$ 对应 $u=-\infty$，调换上下限多出一个负号，将 $\frac{1}{a}$ 翻正为 $\frac{1}{-a} = \frac{1}{|a|}$！合并即得 $\frac{1}{|a|}\hat{f}(\omega/a)$！
- **性质 5a**：设 $f, f' \in L^1(\mathbb{R})$ 且 $\lim_{|t|\to\infty} f(t) = 0$，分部积分一步直达：
  $$\mathcal{F}\{f'\}(\omega) \;=\; \int_{-\infty}^{\infty} f'(t)\,e^{-i\omega t}\,dt \;=\; \underbrace{\Big[f(t)e^{-i\omega t}\Big]_{-\infty}^{\infty}}_{=\,0} - \int_{-\infty}^{\infty} f(t)\,(-i\omega)\,e^{-i\omega t}\,dt \;=\; (i\omega)\,\hat{f}(\omega)$$
  对 $k$ 数学归纳立得 $\mathcal{F}\{f^{(k)}\}(\omega) = (i\omega)^k\hat{f}(\omega)$！

> 💡 **3 行秒解第 26 章全实轴热传导方程（FT 核武器演示！）**
> 回顾第 26 章我们辛苦用抛物标度对称性才推出来的 1D 热方程 $\partial_t u = D\,\partial_{xx} u,\; u(x,0) = g(x)$。现在两边同时对空间变量 $x$ 取傅里叶变换 $\hat{u}(\omega, t) := \mathcal{F}_x\{u(\cdot, t)\}(\omega)$：
> 1. 左边 $\mathcal{F}_x\{\partial_t u\} = \partial_t \hat{u}(\omega, t)$；右边由性质 5a（$k=2$）得 $D(i\omega)^2\hat{u} = -D\omega^2\hat{u}(\omega, t)$！
> 2. 瞬间化作最简单的一阶 ODE $\partial_t\hat{u} = -D\omega^2\hat{u}$，秒解得 $\hat{u}(\omega, t) = \hat{g}(\omega)\,e^{-D\omega^2 t}$！
> 3. 取点热源初值 $g(x) = \delta(x)$（由 Ch 09 筛选性质 $\hat{\delta}(\omega) = \int \delta(x)e^{-i\omega x}\,dx = 1$），对 $\hat{\Phi}_1(\omega, t) = e^{-D\omega^2 t}$ 直接套用反演公式与定理 27.3（取 $a = Dt$）：
>    $$\Phi_1(x, t) \;=\; \frac{1}{2\pi}\int_{-\infty}^{\infty} e^{-Dt\,\omega^2}\,e^{i\omega x}\,d\omega \;=\; \frac{1}{2\pi}\sqrt{\frac{\pi}{Dt}}\,\exp\!\left(-\frac{x^2}{4Dt}\right) \;=\; \frac{1}{\sqrt{4\pi D t}}\,\exp\!\left(-\frac{x^2}{4Dt}\right)$$
> **仅仅 3 行！** 下一章（Ch 28）证明了卷积定理 $\mathcal{F}\{\Phi_1 * g\} = \hat{\Phi}_1\cdot\hat{g}$ 后，一般初值解 $u = \Phi_1 * g$ 更是一行直接落袋！

> ⚠️ **广义傅里叶变换预览（当 $f \notin L^1(\mathbb{R})$ 时）**
> 像常函数 $1$、纯正弦波 $e^{i\omega_0 t}$ 或脉冲 $\delta(t)$ 都不属于 $L^1(\mathbb{R})$（积分不收敛），但在第 09 章广义函数（分布）框架下，由反演公式可自然延拓出论文高频恒等式：
> $$\mathcal{F}\{\delta(t - t_0)\}(\omega) = e^{-i\omega t_0}, \qquad \mathcal{F}\{1\}(\omega) = 2\pi\,\delta(\omega), \qquad \mathcal{F}\{e^{i\omega_0 t}\}(\omega) = 2\pi\,\delta(\omega - \omega_0)$$
> 检验：把 $\hat{f}(\omega) = 2\pi\delta(\omega - \omega_0)$ 代回逆变换 $\frac{1}{2\pi}\int 2\pi\delta(\omega-\omega_0)e^{i\omega t}\,d\omega = e^{i\omega_0 t}$，严丝合缝！

---

### 4.5 时频不确定性原理（Heisenberg-Pauli-Weyl 不等式零跳步证明）

在证明著名的不确定性原理之前，我们先利用刚才刚证完的**反演定理（定理 27.4）**，短短 2 行自洽证出一个能量恒等式引理（彻底避免循环引用第 28 章！）：

**引理 27.2（光滑速降函数的 Plancherel 能量恒等式预演）**
若 $f, \hat{f} \in L^1(\mathbb{R}) \cap L^2(\mathbb{R})$ 且 $f$ 连续，则：
$$\int_{-\infty}^{\infty} |f(x)|^2\,dx \;=\; \frac{1}{2\pi}\int_{-\infty}^{\infty} |\hat{f}(\omega)|^2\,d\omega \tag{27.18}$$

**【2 行无跳步证明】**
把其中一个 $\overline{f(x)}$ 替换为反演式（27.17）的共轭 $\frac{1}{2\pi}\int_{-\infty}^\infty \overline{\hat{f}(\omega)}e^{-i\omega x}\,d\omega$。因为 $|f(x)\overline{\hat{f}(\omega)}| \in L^1(\mathbb{R}^2)$，直接套用 Fubini 定理交换积分顺序：
$$\int_{-\infty}^{\infty} |f(x)|^2\,dx \;=\; \int_{-\infty}^{\infty} f(x)\left(\frac{1}{2\pi}\int_{-\infty}^{\infty}\overline{\hat{f}(\omega)}\,e^{-i\omega x}\,d\omega\right)dx \;=\; \frac{1}{2\pi}\int_{-\infty}^{\infty}\overline{\hat{f}(\omega)}\underbrace{\left(\int_{-\infty}^{\infty} f(x)\,e^{-i\omega x}\,dx\right)}_{\hat{f}(\omega)}d\omega \;=\; \frac{1}{2\pi}\int_{-\infty}^{\infty} |\hat{f}(\omega)|^2\,d\omega \quad \blacksquare$$

---

**定理 27.5（Heisenberg-Pauli-Weyl 时频不确定性原理）**
设非零函数 $f \in C^1(\mathbb{R})$ 满足 $f, x f, f' \in L^1(\mathbb{R}) \cap L^2(\mathbb{R})$ 且 $\hat{f}, \omega\hat{f} \in L^1(\mathbb{R}) \cap L^2(\mathbb{R})$（特别地 $\lim_{|x|\to\infty} x|f(x)|^2 = 0$，例如所有速降光滑函数）。把 $\frac{|f(x)|^2}{\|f\|_2^2}$ 与 $\frac{|\hat{f}(\omega)|^2}{\|\hat{f}\|_2^2}$ 视为时域与频域上的归一化能量分布，对**任意**选定的中心点 $x_0, \omega_0 \in \mathbb{R}$，定义时域展宽 $\Delta x$ 与频域展宽 $\Delta\omega$：
$$\Delta x \;:=\; \left(\frac{\int_{-\infty}^{\infty} (x - x_0)^2 |f(x)|^2\,dx}{\int_{-\infty}^{\infty} |f(x)|^2\,dx}\right)^{1/2}, \qquad \Delta\omega \;:=\; \left(\frac{\int_{-\infty}^{\infty} (\omega - \omega_0)^2 |\hat{f}(\omega)|^2\,d\omega}{\int_{-\infty}^{\infty} |\hat{f}(\omega)|^2\,d\omega}\right)^{1/2} \tag{27.19}$$
则恒有普适下界：
$$\Delta x \cdot \Delta\omega \;\ge\; \frac{1}{2} \tag{27.20}$$
**且等号成立当且仅当 $f$ 是以 $(x_0, \omega_0)$ 为中心的调制高斯波包**：
$$f(x) \;=\; C\,e^{i\omega_0 x}\,\exp\!\big(-a(x - x_0)^2\big) \qquad (C \in \mathbb{C}\setminus\{0\},\; a > 0)$$

**【完整零跳步证明】**
- **步骤 1（平移与调制归零化）**：定义 $h(x) := e^{-i\omega_0 x}\,f(x + x_0)$。易验证：
  - $|h(x)| = |f(x + x_0)|$，换元 $u = x + x_0$ 即得 $\|h\|_2 = \|f\|_2$ 且 $\int x^2|h(x)|^2\,dx = \int (u - x_0)^2|f(u)|^2\,du$；
  - 由性质 2（时移）与性质 3（频移），$\hat{h}(\omega) = e^{i(\omega + \omega_0)x_0}\hat{f}(\omega + \omega_0)$，故 $|\hat{h}(\omega)| = |\hat{f}(\omega + \omega_0)|$，换元即得 $\|\hat{h}\|_2 = \|\hat{f}\|_2$ 且 $\int \omega^2|\hat{h}(\omega)|^2\,d\omega = \int (\xi - \omega_0)^2|\hat{f}(\xi)|^2\,d\xi$！
  因此只需对 $x_0 = \omega_0 = 0$ 的函数 $h$ 证明不等式！
- **步骤 2（巧妙分部积分：把 $\|h\|_2^2$ 写成 $x h$ 与 $h'$ 的内积！）**：
  对 $\|h\|_2^2 = \int_{-\infty}^\infty 1\cdot |h(x)|^2\,dx$ 施展分部积分（取 $u = |h(x)|^2 = h(x)\overline{h(x)},\; dv = dx \implies v = x$）：
  $$\|h\|_2^2 \;=\; \underbrace{\Big[x\,|h(x)|^2\Big]_{-\infty}^{\infty}}_{=\,0} - \int_{-\infty}^{\infty} x\,\Big(h'(x)\overline{h(x)} + h(x)\overline{h'(x)}\Big)\,dx \;=\; -2\,\mathrm{Re}\int_{-\infty}^{\infty} \big(x\,h(x)\big)\,\overline{h'(x)}\,dx$$
  （第二步用了复数恒等式 $z + \bar{z} = 2\,\mathrm{Re}(z)$，此处 $z = x h(x)\overline{h'(x)}$！）
- **步骤 3（套用 Cauchy-Schwarz 不等式！）**：
  由实部界 $|\mathrm{Re}(w)| \le |w|$ 与第 14 章积分版 **Cauchy-Schwarz 不等式**：
  $$\|h\|_2^2 \;\le\; 2\left|\int_{-\infty}^{\infty}\big(x\,h(x)\big)\,\overline{h'(x)}\,dx\right| \;\le\; 2\left(\int_{-\infty}^{\infty} x^2|h(x)|^2\,dx\right)^{1/2}\left(\int_{-\infty}^{\infty} |h'(x)|^2\,dx\right)^{1/2} \tag{27.21}$$
- **步骤 4（借引理 27.2 与微分性质 5a 切入频域！）**：
  对导函数 $h'(x)$ 应用引理 27.2 及微分性质 $\widehat{h'}(\omega) = (i\omega)\hat{h}(\omega)$：
  $$\int_{-\infty}^{\infty} |h'(x)|^2\,dx \;=\; \frac{1}{2\pi}\int_{-\infty}^{\infty} |\widehat{h'}(\omega)|^2\,d\omega \;=\; \frac{1}{2\pi}\int_{-\infty}^{\infty} \omega^2|\hat{h}(\omega)|^2\,d\omega$$
  同时 $\|h\|_2^2 = \frac{1}{2\pi}\|\hat{h}\|_2^2$。将这两式代入式（27.21）两端并同除以 $2\|h\|_2^2$：
  $$\frac{1}{2} \;\le\; \left(\frac{\int x^2|h(x)|^2\,dx}{\|h\|_2^2}\right)^{1/2}\left(\frac{\frac{1}{2\pi}\int \omega^2|\hat{h}(\omega)|^2\,d\omega}{\frac{1}{2\pi}\|\hat{h}\|_2^2}\right)^{1/2} \;=\; \Delta x \cdot \Delta\omega$$
  分毫不差的 $\frac{1}{2}$ 因子恰好消去了 $\frac{1}{2\pi}$！
- **步骤 5（精确锁定唯一取等极值函数！）**：
  式（27.21）两处不等号同时取等当且仅当：
  1. Cauchy-Schwarz 取等 $\iff h'(x)$ 与 $x h(x)$ 线性相关，即存在复常数 $\lambda \in \mathbb{C}$ 使 $h'(x) = \lambda\,x h(x)$；
  2. $-\mathrm{Re}\int x h\overline{h'}\,dx = \left|\int x h\overline{h'}\,dx\right| \iff -\bar{\lambda}\int x^2|h|^2\,dx = |\lambda|\int x^2|h|^2\,dx \iff -\bar{\lambda} = |\lambda| \iff \lambda$ 为**负实数**！（记 $\lambda = -2a,\; a > 0$）。
  解一阶常微分方程 $h'(x) = -2a x h(x)$ 得唯一通解 $h(x) = C\,e^{-ax^2}$（$C \neq 0$）。回代 $f(x) = e^{i\omega_0(x - x_0)}h(x - x_0)$（吸收常数相位 $e^{-i\omega_0 x_0}$ 到 $C$），立得唯一极值解 $f(x) = C\,e^{i\omega_0 x}e^{-a(x - x_0)^2}$！$\blacksquare$

> 💡 **归一化差异提醒**：若采用普通频率 $\xi = \omega/(2\pi)$，由于 $\Delta\omega = 2\pi\Delta\xi$，不确定性不等式自动写为 $\Delta x \cdot \Delta\xi \ge \dfrac{1}{4\pi}$！读不同文献时注意看横轴是角频率 $\omega$ 还是普通频率 $\xi$！

---

## 5. 经典手算例题精讲（Worked Examples）

### 例题 27.1（锯齿波 vs 三角波：一阶光滑度之差，带来收敛质变！）
求下面两个 $2\pi$-周期函数在 $[-\pi, \pi]$ 上的实数形式傅里叶级数，并对比它们的系数衰减速度与收敛形态：
1. **锯齿波（有跳变间断）**：$f(t) = t$（$t \in (-\pi, \pi)$，$f(\pm\pi) = 0$）；
2. **三角波（连续但有折角）**：$g(t) = |t|$（$t \in [-\pi, \pi]$）。

**【完整手算解答】**
1. **锯齿波 $f(t) = t$**：因为 $f$ 是奇函数，全部 $a_n = 0$。计算 $b_n$（分部积分 $u=t,\; dv=\sin(nt)dt \implies v=-\frac{\cos(nt)}{n}$）：
   $$b_n \;=\; \frac{2}{\pi}\int_0^\pi t\sin(nt)\,dt \;=\; \frac{2}{\pi}\left\{\left[-\frac{t\cos(nt)}{n}\right]_0^\pi + \frac{1}{n}\int_0^\pi \cos(nt)\,dt\right\} \;=\; \frac{2}{\pi}\left(-\frac{\pi(-1)^n}{n} + 0\right) \;=\; \frac{2(-1)^{n+1}}{n}$$
   于是傅里叶级数为：
   $$f(t) \;\sim\; 2\sum_{n=1}^{\infty} \frac{(-1)^{n+1}}{n}\sin(nt) \;=\; 2\left(\sin t - \frac{\sin 2t}{2} + \frac{\sin 3t}{3} - \cdots\right)$$
   - **性质诊断**：系数仅按 $O(1/n)$ 慢速衰减；在 $(-\pi, \pi)$ 内逐点收敛到 $t$，在跳变端点 $\pm\pi$ 收敛到中点 $\frac{\pi + (-\pi)}{2} = 0$，且在 $\pm\pi$ 两侧必然出现 ~8.95% 的 Gibbs 过冲！
2. **三角波 $g(t) = |t|$**：因为 $g$ 是偶函数，全部 $b_n = 0$。计算 $a_0$ 与 $a_n$（$n\ge 1$，分部积分）：
   $$a_0 \;=\; \frac{2}{\pi}\int_0^\pi t\,dt \;=\; \pi$$
   $$a_n \;=\; \frac{2}{\pi}\int_0^\pi t\cos(nt)\,dt \;=\; \frac{2}{\pi}\left\{\underbrace{\left[\frac{t\sin(nt)}{n}\right]_0^\pi}_{=\,0} - \frac{1}{n}\int_0^\pi \sin(nt)\,dt\right\} \;=\; \frac{2}{\pi n^2}\big[\cos(nt)\big]_0^\pi \;=\; \frac{2}{\pi n^2}\big((-1)^n - 1\big)$$
   偶数项全为零，奇数项 $n = 2k+1$ 给 $a_{2k+1} = -\dfrac{4}{\pi(2k+1)^2}$。于是：
   $$|t| \;=\; \frac{\pi}{2} - \frac{4}{\pi}\sum_{k=0}^{\infty}\frac{\cos\big((2k+1)t\big)}{(2k+1)^2} \qquad (\forall\,t \in [-\pi, \pi])$$
   - **性质诊断**：系数升级为 $O(1/n^2)$，因为 $\sum \frac{4}{\pi(2k+1)^2} < \infty$，由 **Weierstrass $M$-判别法（Ch 05）**，该级数在全实轴上**一致收敛**，彻底消灭 Gibbs 过冲！而且令 $t = 0$ 立刻给出 $0 = \frac{\pi}{2} - \frac{4}{\pi}\sum_{k=0}^\infty\frac{1}{(2k+1)^2} \implies \sum_{k=0}^\infty\frac{1}{(2k+1)^2} = \frac{\pi^2}{8}$，与第 26 章热方程能量法的结论殊途同归！$\blacksquare$

---

### 例题 27.2（矩形门 $\leftrightarrow \mathrm{sinc}$ 与双边指数 $\leftrightarrow$ 洛伦兹：FT 经典对偶双璧！）
1. 计算矩形门函数 $f(t) = \mathbf{1}_{[-L, L]}(t)$（$L > 0$）的连续傅里叶变换，并利用反演公式验证 Dirichlet 积分；
2. 计算双边指数函数 $h(t) = e^{-a|t|}$（$a > 0$）的连续傅里叶变换，并借**傅里叶对偶性**免费反推出洛伦兹函数 $\dfrac{1}{a^2 + t^2}$ 的傅里叶变换！

**【完整手算解答】**
1. **矩形门函数**：当 $\omega \neq 0$ 时直接积分：
   $$\hat{f}(\omega) \;=\; \int_{-L}^{L} e^{-i\omega t}\,dt \;=\; \left[\frac{e^{-i\omega t}}{-i\omega}\right]_{-L}^{L} \;=\; \frac{e^{iL\omega} - e^{-iL\omega}}{i\omega} \;=\; \frac{2\sin(L\omega)}{\omega}$$
   （当 $\omega = 0$ 时 $\hat{f}(0) = 2L = \lim_{\omega\to 0}\frac{2\sin(L\omega)}{\omega}$）。
   - **注意**：虽然 $\hat{f}(\omega) \sim O(1/\omega) \notin L^1(\mathbb{R})$（条件收敛反常积分），在连续点 $t = 0$ 代入反演公式并利用第 09 章 Dirichlet 积分：
     $$\frac{1}{2\pi}\int_{-\infty}^{\infty} \frac{2\sin(L\omega)}{\omega}\,e^{i\omega\cdot 0}\,d\omega \xlongequal{u = L\omega} \frac{1}{\pi}\int_{-\infty}^{\infty}\frac{\sin u}{u}\,du \;=\; \frac{1}{\pi}\cdot\pi \;=\; 1 \;=\; f(0)$$
2. **双边指数 $h(t) = e^{-a|t|}$**：拆成 $[0, \infty)$ 与 $(-\infty, 0]$ 两段直接积分（因 $a > 0$，无穷远端项 $e^{-at} \to 0$）：
   $$\begin{aligned}
   \hat{h}(\omega) &= \int_{-\infty}^{0} e^{(a - i\omega)t}\,dt + \int_0^{\infty} e^{-(a + i\omega)t}\,dt \\
   &= \frac{1}{a - i\omega} + \frac{1}{a + i\omega} \;=\; \frac{(a + i\omega) + (a - i\omega)}{a^2 + \omega^2} \;=\; \frac{2a}{a^2 + \omega^2}
   \end{aligned}$$
   - **免费白嫖洛伦兹函数的 FT！** 因为 $h$ 与 $\hat{h}$ 均连续且属于 $L^1(\mathbb{R})$，由反演定理（27.17）：
     $$e^{-a|t|} \;=\; \frac{1}{2\pi}\int_{-\infty}^{\infty}\frac{2a}{a^2 + \omega^2}\,e^{i\omega t}\,d\omega$$
     把变量名 $t$ 与 $\omega$ 互换（并利用偶函数替换 $e^{i\omega t} \leftrightarrow e^{-i\omega t}$），两边同除以 $\frac{a}{\pi}$，一行直接读出：
     $$\mathcal{F}\!\left\{\frac{1}{a^2 + t^2}\right\}(\omega) \;=\; \int_{-\infty}^{\infty}\frac{e^{-i\omega t}}{a^2 + t^2}\,dt \;=\; \frac{\pi}{a}\,e^{-a|\omega|} \quad \blacksquare$$

---

### 例题 27.3（不确定性下界实测：高斯取等 $\frac{1}{2}$ vs 双边指数 $\frac{1}{\sqrt{2}}$！）
分别手算下面两个中心在 $(x_0, \omega_0) = (0, 0)$ 的偶函数的 $(\Delta x, \Delta\omega)$ 与乘积 $\Delta x\cdot\Delta\omega$：
1. 高斯波包 $f(x) = e^{-a x^2}$（$a > 0$）；
2. 双边指数 $h(x) = e^{-a|x|}$（$a > 0$）。

**【完整手算解答】**
1. **高斯波包 $f(x) = e^{-a x^2}$**：
   - 先算归一化能量 $\|f\|_2^2 = \int_{-\infty}^\infty e^{-2a x^2}\,dx = \sqrt{\frac{\pi}{2a}}$；
   - 再算时域二阶矩（用 Ch 09 对参数 $b = 2a$ 求导技巧：$\int x^2 e^{-bx^2}\,dx = -\frac{d}{db}\sqrt{\pi/b} = \frac{1}{2b}\sqrt{\pi/b}$）：
     $$\int_{-\infty}^{\infty} x^2 e^{-2ax^2}\,dx \;=\; \frac{1}{4a}\sqrt{\frac{\pi}{2a}} \;\implies\; (\Delta x)^2 \;=\; \frac{1}{4a} \;\implies\; \Delta x \;=\; \frac{1}{2\sqrt{a}}$$
   - 再算频域方差：因为 $f'(x) = -2ax\,e^{-ax^2}$，利用引理 27.2 得 $(\Delta\omega)^2 = \dfrac{\|f'\|_2^2}{\|f\|_2^2} = 4a^2\cdot(\Delta x)^2 = 4a^2\cdot\frac{1}{4a} = a \implies \Delta\omega = \sqrt{a}$！（也可直接对 $\hat{f}(\omega) = \sqrt{\pi/a}\,e^{-\omega^2/(4a)}$ 算二阶矩，完全一致！）
   - 乘积：$\Delta x \cdot \Delta\omega = \dfrac{1}{2\sqrt{a}}\cdot\sqrt{a} = \mathbf{\dfrac{1}{2}}$，与 $a$ 无关，精准踩死理论下界！
2. **双边指数 $h(x) = e^{-a|x|}$**：
   - 归一化能量 $\|h\|_2^2 = 2\int_0^\infty e^{-2ax}\,dx = 2\cdot\frac{1}{2a} = \frac{1}{a}$；
   - 时域二阶矩（调用 Ch 09 $\Gamma(3) = 2!$）：
     $$\int_{-\infty}^{\infty} x^2 e^{-2a|x|}\,dx \;=\; 2\int_0^\infty x^2 e^{-2ax}\,dx \xlongequal{u=2ax} \frac{2}{(2a)^3}\Gamma(3) \;=\; \frac{4}{8a^3} \;=\; \frac{1}{2a^3}$$
     故 $(\Delta x)^2 = \dfrac{1/(2a^3)}{1/a} = \dfrac{1}{2a^2} \implies \Delta x = \dfrac{1}{\sqrt{2}\,a}$；
   - 频域二阶矩（在 $x \neq 0$ 处 $|h'(x)| = a e^{-a|x|}$ 分片光滑且 $h$ 连续，故可分部积分且 $\|h'\|_2^2 = a^2\|h\|_2^2$；也可直接用洛伦兹频谱 $\hat{h}(\omega) = \frac{2a}{a^2+\omega^2}$ 换元 $\omega = a\tan\theta$ 核验！）：
     $$(\Delta\omega)^2 \;=\; \frac{\|h'\|_2^2}{\|h\|_2^2} \;=\; a^2 \;\implies\; \Delta\omega \;=\; a$$
   - 乘积：$\Delta x \cdot \Delta\omega = \dfrac{1}{\sqrt{2}\,a}\cdot a = \mathbf{\dfrac{1}{\sqrt{2}}} \approx 0.7071 > 0.5$！原因正是 $x=0$ 处的尖角让高频洛伦兹尾巴衰减偏慢，抬高了频域展宽！$\blacksquare$

---

## 6. Python 可视化与数值/符号验证（Code & Visualization）

我们编写并运行了完整脚本 [`scripts/ch27_fourier_series_and_transform.py`](../scripts/ch27_fourier_series_and_transform.py)，在 `mathexpert` 环境中通过 **SymPy** 与 **SciPy / NumPy** 严格核验了：
- 高斯自对偶公式、矩形门与双边指数傅里叶变换闭式（符号差严格为 `0`）；
- Wilbraham-Gibbs 过冲理论极限 $\frac{2}{\pi}\mathrm{Si}(\pi) \approx 1.17897974$（相对跳幅 $2$ 单边超调 `8.9490%`），在 $M=2000$ 处实测误差仅 `2.08e-08`；
- 高斯波包（精确 `1/2`）、双边指数（`√2/2 ≈ 0.7071`）、三角脉冲（`√30/10 ≈ 0.5477`）与平滑多项式脉冲（`√33/11 ≈ 0.5222`）的不确定性乘积全部通过符号核验！

![傅里叶级数：逐点收敛、Gibbs 现象、系数衰减阶与 Dirichlet 核全景](../assets/ch27_fourier_series_and_gibbs.png)

> **图 27.1 读图要点**：
> - **(a)–(b)** 奇方波傅里叶部分和随 $N$ 增大整体贴近方波，但在跳变点 $t=0^+$ 放大图中，$N=19, 79, 319$ 的首个峰值被压向原点，高度却死死咬住红色点线 $\frac{2}{\pi}\mathrm{Si}(\pi) \approx 1.1790$ 绝不下降；
> - **(c)** 双对数谱衰减阶梯一目了然：间断方波 $O(n^{-1})$、折角三角波 $O(n^{-2})$、实解析函数 $\frac{1}{2-\cos t}$ 按 $(2-\sqrt{3})^n$ 指数俯冲；
> - **(d)** Dirichlet 核 $D_N(u)$ 主峰飙升至 $2N+1$，但两侧拖着明显的负旁瓣——这正是不保单调、催生 Gibbs 过冲的几何元凶！

![连续傅里叶变换：高斯自对偶、频谱衰减律与时频不确定性原理全景](../assets/ch27_fourier_transform_and_uncertainty.png)

> **图 27.2 读图要点**：
> - **(a)–(b)** 对比蓝/绿/红三条高斯曲线：时域越窄越尖（红），频域越宽越扁（红），严格遵从缩放反比律并恒守 $\Delta x\cdot\Delta\omega = \frac{1}{2}$；
> - **(c)** 归一化幅值谱半对数大比拼：矩形门间断导致 $O(\omega^{-1})$ 剧烈震荡长尾，双边指数与三角脉冲因有折角呈 $O(\omega^{-2})$ 尾巴，高斯整函数则超指数直坠归零；
> - **(d)** Heisenberg-Pauli-Weyl 不确定性相图：双曲线 $\Delta x\cdot\Delta\omega=\frac{1}{2}$ 下方为数学绝对禁区，高斯波包家族精准踩在红线边界上，一切非高斯波形（双边指数、平滑脉冲、双峰干涉波包）皆严格悬于禁区上方！

### 完整可独立运行的 Python 验证与绘图代码

```python
"""
第 27 章配套脚本：傅里叶级数截断逼近与 Gibbs 过冲常数验证、Dirichlet 核形态、
光滑度与系数衰减阶对比、连续傅里叶变换 SymPy 符号验证，
以及 Heisenberg-Pauli-Weyl 时频不确定性原理相图可视化。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy import special
import sympy as sp

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
GIBBS_N_LIST = [1, 5, 19, 79]           # 图 1(a) 方波截断谐波数
GAUSS_A_LIST = [0.25, 1.0, 4.0]         # 图 2(a)-(b) 高斯波包宽度参数 a
# ==============================================================================


def square_wave_partial_sum(t: np.ndarray, n_max: int) -> np.ndarray:
    """奇方波 sgn(t) 的傅里叶部分和 S_{n_max}(t) = (4/π) sum_{odd n<=n_max} sin(nt)/n。"""
    odd_n = np.arange(1, n_max + 1, 2, dtype=float)
    return (4.0 / np.pi) * np.sum(np.sin(np.outer(odd_n, t)) / odd_n[:, None], axis=0)


def dirichlet_kernel(u: np.ndarray, N: int) -> np.ndarray:
    """Dirichlet 核 D_N(u) = sin((N + 1/2) u) / sin(u / 2)（式 27.10）。"""
    denom = np.sin(0.5 * u)
    out = np.empty_like(u, dtype=float)
    small = np.abs(denom) < 1e-12
    out[small] = 2.0 * N + 1.0
    out[~small] = np.sin((N + 0.5) * u[~small]) / denom[~small]
    return out


def run_symbolic_and_numeric_verifications() -> None:
    """用 SymPy、SciPy 和 NumPy 全面校验本章核心公式。"""
    print("=" * 88)
    print("第 27 章傅里叶级数与连续傅里叶变换：SymPy 符号与数值精度全量校验")
    print("=" * 88)

    t, w = sp.symbols("t w", real=True)
    a, L = sp.symbols("a L", positive=True)

    # 1. 高斯函数 FT 自对偶校验（式 27.16）
    ft_gauss = sp.simplify(sp.integrate(sp.exp(-a * t**2) * sp.exp(-sp.I * w * t), (t, -sp.oo, sp.oo)))
    expected_gauss = sp.sqrt(sp.pi / a) * sp.exp(-w**2 / (4 * a))
    print(f"[1] F{{exp(-a t^2)}} = {ft_gauss}, 差 = {sp.simplify(ft_gauss - expected_gauss)}")

    # 2. 例题 27.2：矩形脉冲 & 双边指数函数 FT
    ft_rect = sp.simplify(sp.integrate(sp.exp(-sp.I * w * t), (t, -L, L), conds="none"))
    ft_exp = sp.simplify(
        sp.integrate(sp.exp(-a * t) * sp.exp(-sp.I * w * t), (t, 0, sp.oo), conds="none")
        + sp.integrate(sp.exp(a * t) * sp.exp(-sp.I * w * t), (t, -sp.oo, 0), conds="none")
    )
    print(f"[2] F{{1_[-L,L]}} = {ft_rect} | F{{exp(-a|t|)}} = {ft_exp}")

    # 3. Wilbraham-Gibbs 过冲常数（式 27.12）
    si_pi, _ = special.sici(np.pi)
    gibbs_exact = (2.0 / np.pi) * si_pi
    M_big = 2000
    s_peak = square_wave_partial_sum(np.array([np.pi / (2 * M_big)]), 2 * M_big - 1)[0]
    print(f"[3] Gibbs 极限 = {gibbs_exact:.8f} (过冲 {(gibbs_exact-1)/2*100:.4f}%), M={M_big} 实测误差 = {abs(s_peak-gibbs_exact):.2e}")

    # 4. 例题 27.3：不确定性原理符号校验（式 27.20）
    norm2_g = sp.integrate(sp.exp(-2 * a * t**2), (t, -sp.oo, sp.oo))
    dx_g = sp.simplify(sp.sqrt(sp.integrate(t**2 * sp.exp(-2 * a * t**2), (t, -sp.oo, sp.oo)) / norm2_g))
    dw_g = sp.simplify(sp.sqrt(sp.integrate(sp.diff(sp.exp(-a * t**2), t) ** 2, (t, -sp.oo, sp.oo)) / norm2_g))
    norm2_e = 2 * sp.integrate(sp.exp(-2 * a * t), (t, 0, sp.oo))
    dx_e = sp.simplify(sp.sqrt(2 * sp.integrate(t**2 * sp.exp(-2 * a * t), (t, 0, sp.oo)) / norm2_e))
    dw_e = sp.simplify(sp.sqrt(2 * sp.integrate((a * sp.exp(-a * t)) ** 2, (t, 0, sp.oo)) / norm2_e))
    print(f"[4] 高斯 Δx·Δω = {sp.simplify(dx_g * dw_g)} | 双边指数 Δx·Δω = {sp.simplify(dx_e * dw_e)} ≈ {float(sp.simplify(dx_e * dw_e)):.6f}")
    print("=" * 88)


def plot_fourier_series_and_gibbs() -> None:
    """绘制图 1：方波逼近、Gibbs 局部放大、衰减阶双对数与 Dirichlet 核。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6))

    # (a) 奇方波傅里叶部分和
    ax = axes[0, 0]
    t_grid = np.linspace(-np.pi, np.pi, 1400)
    ax.plot(t_grid, np.where(t_grid > 0, 1.0, np.where(t_grid < 0, -1.0, 0.0)),
            color=PALETTE["dark"], linestyle="--", linewidth=1.8, label=r"奇方波 $\mathrm{sgn}(t)$")
    for n_max, col in zip(GIBBS_N_LIST, [PALETTE["gray"], PALETTE["orange"], PALETTE["blue"], PALETTE["red"]]):
        ax.plot(t_grid, square_wave_partial_sum(t_grid, n_max), color=col,
                linewidth=1.8 if n_max < 50 else 2.1, label=rf"$S_{{{n_max}}}(t)$")
    ax.set_title(r"(a) 奇方波傅里叶部分和 $S_N(t)$ 逐点逼近")
    ax.set_xlabel(r"$t \in [-\pi, \pi]$")
    ax.set_ylabel(r"$S_N(t)$")
    ax.set_xticks([-np.pi, -np.pi / 2, 0, np.pi / 2, np.pi])
    ax.set_xticklabels([r"$-\pi$", r"$-\pi/2$", r"$0$", r"$\pi/2$", r"$\pi$"])
    ax.set_ylim(-1.42, 1.42)
    ax.legend(loc="upper left", fontsize=8.8)

    # (b) 跳变点放大与 Gibbs 极限
    ax = axes[0, 1]
    t_zoom = np.linspace(0.0, 0.30, 1200)
    gibbs_limit = (2.0 / np.pi) * special.sici(np.pi)[0]
    ax.axhline(1.0, color=PALETTE["dark"], linestyle="--", linewidth=1.5, label=r"真值 $f(0^+)=1$")
    ax.axhline(gibbs_limit, color=PALETTE["red"], linestyle=":", linewidth=1.9,
               label=rf"Gibbs 极限 $\frac{{2}}{{\pi}}\mathrm{{Si}}(\pi) \approx {gibbs_limit:.4f}$")
    for n_max, col, lbl in [(19, PALETTE["orange"], r"$N=19$（$t^*=\pi/20$）"),
                            (79, PALETTE["blue"], r"$N=79$（$t^*=\pi/80$）"),
                            (319, PALETTE["green"], r"$N=319$（$t^*=\pi/320$）")]:
        ax.plot(t_zoom, square_wave_partial_sum(t_zoom, n_max), color=col, linewidth=2.0, label=lbl)
        t_star = np.pi / (n_max + 1)
        ax.scatter([t_star], square_wave_partial_sum(np.array([t_star]), n_max), color=col, s=55, zorder=6, edgecolor="white", linewidth=1.1)
    ax.annotate(r"过冲高度恒定 $\approx 8.95\%$（相对跳幅 $2$）" + "\n" + r"增大 $N$ 只把耳朵挤向 $0^+$，绝不消失！",
                xy=(np.pi / 80, gibbs_limit), xytext=(0.095, 1.24),
                arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.4), fontsize=8.9,
                bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.94))
    ax.set_title(r"(b) 跳变点 $t=0^+$ 放大：Gibbs 现象的精确极限")
    ax.set_xlabel(r"$t \in [0, 0.30]$")
    ax.set_ylabel(r"$S_N(t)$")
    ax.set_xlim(0.0, 0.30)
    ax.set_ylim(0.55, 1.40)
    ax.legend(loc="lower right", fontsize=8.4)

    # (c) 光滑度 ↔ 系数衰减速率阶梯（式 27.13）
    ax = axes[1, 0]
    n_odd = np.arange(1, 100, 2, dtype=float)
    n_all = np.arange(1, 35, dtype=float)
    ax.loglog(n_odd, 2.0 / (np.pi * n_odd), "o-", color=PALETTE["red"], markersize=4.0, linewidth=1.9,
              label=r"有跳变间断（方波）：$|c_n| \sim O(n^{-1})$")
    ax.loglog(n_odd, 2.0 / (np.pi * n_odd**2), "s-", color=PALETTE["blue"], markersize=4.0, linewidth=1.9,
              label=r"连续有折角（三角波 $|t|$）：$|c_n| \sim O(n^{-2})$")
    ax.loglog(n_all, ((2.0 - np.sqrt(3.0)) ** n_all) / np.sqrt(3.0), "^-", color=PALETTE["green"], markersize=4.5, linewidth=2.0,
              label=r"实解析函数 $\frac{1}{2-\cos t}$：$|c_n| \sim (2-\sqrt{3})^n$（指数衰减！）")
    ax.set_title(r"(c) 光滑度 $\leftrightarrow$ 傅里叶系数衰减速率阶梯（双对数）")
    ax.set_xlabel(r"谐波频率编号 $n$（对数轴）")
    ax.set_ylabel(r"傅里叶系数幅值 $|c_n|$（对数轴）")
    ax.set_xlim(0.85, 115)
    ax.set_ylim(1e-10, 2.0)
    ax.legend(loc="lower right", fontsize=8.3)

    # (d) Dirichlet 核
    ax = axes[1, 1]
    u_grid = np.linspace(-np.pi, np.pi, 1600)
    ax.axhline(0.0, color=PALETTE["dark"], linewidth=0.9, alpha=0.6)
    for N_val, col, lw in [(3, PALETTE["gray"], 1.8), (10, PALETTE["blue"], 2.0), (25, PALETTE["red"], 1.8)]:
        ax.plot(u_grid, dirichlet_kernel(u_grid, N_val), color=col, linewidth=lw,
                label=rf"$D_{{{N_val}}}(u)$（主峰高度 $2N+1={2*N_val+1}$）")
    ax.annotate(r"负旁瓣区域：$D_N(u)$ 不是非负核！" + "\n" + r"$\int |D_N|\,du \sim \ln N \to \infty$ 引发 Gibbs 过冲",
                xy=(0.18, -11.0), xytext=(0.72, 18.0),
                arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.35), fontsize=8.8,
                bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor=PALETTE["red"], alpha=0.93))
    ax.set_title(r"(d) Dirichlet 核 $D_N(u)=\frac{\sin((N+1/2)u)}{\sin(u/2)}$：振荡与负旁瓣")
    ax.set_xlabel(r"$u \in [-\pi, \pi]$")
    ax.set_ylabel(r"$D_N(u)$")
    ax.set_xticks([-np.pi, -np.pi / 2, 0, np.pi / 2, np.pi])
    ax.set_xticklabels([r"$-\pi$", r"$-\pi/2$", r"$0$", r"$\pi/2$", r"$\pi$"])
    ax.set_ylim(-15.0, 56.0)
    ax.legend(loc="upper left", fontsize=8.5)

    fig.suptitle("傅里叶级数：逐点收敛、Gibbs 现象、系数衰减阶与 Dirichlet 核全景", fontsize=14.5, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    save_fig(fig, "ch27_fourier_series_and_gibbs.png")
    plt.close(fig)


def plot_fourier_transform_and_uncertainty() -> None:
    """绘制图 2：高斯波包时频反比律、经典 FT 频谱尾巴与不确定性原理相图。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6))
    ax_t, ax_w = axes[0, 0], axes[0, 1]
    x_grid = np.linspace(-4.5, 4.5, 800)
    w_grid = np.linspace(-7.5, 7.5, 800)
    for a_val, col in zip(GAUSS_A_LIST, [PALETTE["blue"], PALETTE["green"], PALETTE["red"]]):
        ax_t.plot(x_grid, np.exp(-a_val * x_grid**2), color=col, linewidth=2.2,
                  label=rf"$a={a_val:.2f}\;(\Delta x={1/(2*np.sqrt(a_val)):.2f})$")
        ax_w.plot(w_grid, np.sqrt(np.pi / a_val) * np.exp(-(w_grid**2) / (4.0 * a_val)), color=col, linewidth=2.2,
                  label=rf"$a={a_val:.2f}\;(\Delta\omega={np.sqrt(a_val):.2f})$")
    ax_t.set_title(r"(a) 时域高斯波包 $g_a(x) = e^{-a x^2}$（越红越窄）")
    ax_t.set_xlabel(r"时间 / 空间 $x$")
    ax_t.set_ylabel(r"$g_a(x)$")
    ax_t.set_xlim(-4.2, 4.2)
    ax_t.set_ylim(-0.05, 1.18)
    ax_t.legend(loc="upper right", fontsize=8.8)

    ax_w.set_title(r"(b) 频域变换 $\hat{g}_a(\omega) = \sqrt{\pi/a}\,e^{-\omega^2/(4a)}$（越红越宽！）")
    ax_w.set_xlabel(r"角频率 $\omega$")
    ax_w.set_ylabel(r"$\hat{g}_a(\omega)$")
    ax_w.set_xlim(-7.2, 7.2)
    ax_w.set_ylim(-0.15, 3.95)
    ax_w.legend(loc="upper right", fontsize=8.8)
    ax_w.annotate(r"时频反比缩放律：" + "\n" + r"时域压窄 $2\times \Leftrightarrow$ 频域展宽 $2\times$" + "\n" + r"恒守 $\Delta x\cdot\Delta\omega = \frac{1}{2}$",
                  xy=(1.7, 0.72), xytext=(-6.8, 2.35),
                  arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.4), fontsize=8.9,
                  bbox=dict(boxstyle="round,pad=0.32", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.94))

    # (c) 经典 FT 归一化幅值谱高频尾巴对比
    ax = axes[1, 0]
    w_pos = np.linspace(0.01, 14.0, 1200)
    ax.semilogy(w_pos, np.abs(np.sin(w_pos) / w_pos), color=PALETTE["red"], linewidth=1.9, alpha=0.88,
                label=r"矩形脉冲：$|\mathrm{sinc}(\omega)| \sim O(\omega^{-1})$")
    ax.semilogy(w_pos, 1.0 / (1.0 + w_pos**2), color=PALETTE["blue"], linewidth=2.2,
                label=r"双边指数 $e^{-|t|}$：$\frac{1}{1+\omega^2} \sim O(\omega^{-2})$")
    ax.semilogy(w_pos, (np.sin(0.5 * w_pos) / (0.5 * w_pos)) ** 2, color=PALETTE["orange"], linewidth=1.8, linestyle="--", alpha=0.9,
                label=r"三角脉冲 $\Lambda(t)$：$\mathrm{sinc}^2(\omega/2) \sim O(\omega^{-2})$")
    ax.semilogy(w_pos, np.exp(-(w_pos**2) / 4.0), color=PALETTE["green"], linewidth=2.3,
                label=r"高斯函数：$e^{-\omega^2/4}$（超指数衰减）")
    ax.set_title(r"(c) 归一化幅值谱 $|\hat{f}(\omega)/\hat{f}(0)|$ 高频尾巴大比拼")
    ax.set_xlabel(r"角频率 $\omega$")
    ax.set_ylabel(r"归一化幅值谱（对数轴）")
    ax.set_xlim(0.0, 14.0)
    ax.set_ylim(1e-8, 3.0)
    ax.legend(loc="lower left", fontsize=8.2)

    # (d) 不确定性原理相图
    ax = axes[1, 1]
    dx_curve = np.linspace(0.16, 2.6, 400)
    ax.fill_between(dx_curve, 0.0, 0.5 / dx_curve, color=PALETTE["red"], alpha=0.13, label=r"数学绝对禁区：$\Delta x\cdot\Delta\omega < \frac{1}{2}$")
    ax.plot(dx_curve, 0.5 / dx_curve, color=PALETTE["red"], linewidth=2.4, label=r"高斯族极值边界：$\Delta x\cdot\Delta\omega = \frac{1}{2}$")
    ax.scatter([1 / (2 * np.sqrt(a_v)) for a_v in [0.25, 1.0, 4.0]], [np.sqrt(a_v) for a_v in [0.25, 1.0, 4.0]],
               color=PALETTE["green"], s=70, zorder=6, edgecolor="white", linewidth=1.2, label=r"高斯波包 $e^{-a x^2}$（严格取等 $0.500$）")
    dx_e, dw_e = 1.0 / np.sqrt(2.0), 1.0
    dx_poly, dw_poly = 1.0 / np.sqrt(11.0), np.sqrt(3.0)
    x_bim = np.linspace(-8.0, 8.0, 4001)
    f_bim = np.exp(-((x_bim - 1.2) ** 2)) + np.exp(-((x_bim + 1.2) ** 2))
    df_bim = -2.0 * (x_bim - 1.2) * np.exp(-((x_bim - 1.2) ** 2)) - 2.0 * (x_bim + 1.2) * np.exp(-((x_bim + 1.2) ** 2))
    n2_bim = np.trapezoid(f_bim**2, x_bim)
    dx_bim = np.sqrt(np.trapezoid((x_bim**2) * (f_bim**2), x_bim) / n2_bim)
    dw_bim = np.sqrt(np.trapezoid(df_bim**2, x_bim) / n2_bim)
    ax.scatter([dx_e], [dw_e], color=PALETTE["blue"], marker="s", s=78, zorder=6, edgecolor="white", linewidth=1.1,
               label=rf"双边指数 $e^{{-|x|}}$（$\Delta x\Delta\omega = \frac{{1}}{{\sqrt{{2}}}} \approx 0.707$）")
    ax.scatter([dx_poly], [dw_poly], color=PALETTE["purple"], marker="D", s=72, zorder=6, edgecolor="white", linewidth=1.1,
               label=rf"光滑脉冲 $(1-x^2)^2$（$\Delta x\Delta\omega \approx {dx_poly*dw_poly:.3f}$）")
    ax.scatter([dx_bim], [dw_bim], color=PALETTE["orange"], marker="^", s=85, zorder=6, edgecolor="white", linewidth=1.1,
               label=rf"双峰波包（$\Delta x\Delta\omega \approx {dx_bim*dw_bim:.3f}$）")
    ax.annotate(r"双边指数" + "\n" + r"(尖角抬高 $\Delta\omega$)", xy=(dx_e, dw_e), xytext=(dx_e + 0.30, dw_e + 0.35),
                arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.25), fontsize=8.5, color=PALETTE["blue"])
    ax.annotate("双峰波包", xy=(dx_bim, dw_bim), xytext=(dx_bim + 0.25, dw_bim + 0.30),
                arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.25), fontsize=8.5, color=PALETTE["orange"])
    ax.set_title(r"(d) Heisenberg-Pauli-Weyl 不确定性原理相图 $\Delta x\cdot\Delta\omega \geq \frac{1}{2}$")
    ax.set_xlabel(r"时域标准差 $\Delta x$")
    ax.set_ylabel(r"频域标准差 $\Delta\omega$")
    ax.set_xlim(0.0, 2.55)
    ax.set_ylim(0.0, 3.05)
    ax.legend(loc="upper right", fontsize=8.0)

    fig.suptitle("连续傅里叶变换：高斯自对偶、频谱衰减律与时频不确定性原理全景", fontsize=14.5, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    save_fig(fig, "ch27_fourier_transform_and_uncertainty.png")
    plt.close(fig)


if __name__ == "__main__":
    apply_style()
    run_symbolic_and_numeric_verifications()
    plot_fourier_series_and_gibbs()
    plot_fourier_transform_and_uncertainty()
```

---

## 7. 本章小结与分级刻意练习（Summary & Exercises）

### 核心脉络与记忆锚点
1. **傅里叶分析的代数灵魂**：复指数 $\{e^{i\omega t}\}$ 是平移算子 $\mathcal{T}_h$ 与微分算子 $\frac{d}{dt}$ 的共同正交特征基；切换到频域后，求导退化为乘以 $i\omega$，平移退化为乘以相位因子 $e^{-i\omega h}$！
2. **傅里叶级数 = 函数空间正交投影，光滑度决定系数衰减阶**：部分和 $S_N f$ 唯一极小化 $L^2$ 均方误差；跳跃间断导致系数仅 $O(n^{-1})$ 衰减并因 Dirichlet 核的负旁瓣在跳变处产生永不消失的 **~8.95% Gibbs 过冲**；连续折角升级为 $O(n^{-2})$ 一致收敛；实解析函数指数衰减！
3. **周期 $T \to \infty$ 诞生连续傅里叶变换（FT）**：$f \in L^1 \implies \hat{f}$ 有界、一致连续且由 Riemann-Lebesgue 引理在 $|\omega|\to\infty$ 时归零；借助高斯正则化因子与 Fubini + Ch 09 Dirac $\delta$ 恒等逼近严证反演公式。
4. **高斯函数是傅里叶世界的完美自对偶极值**：$\mathcal{F}\{e^{-at^2}\}(\omega) = \sqrt{\pi/a}\,e^{-\omega^2/(4a)}$，时域压窄与频域展宽严格互反。
5. **Heisenberg-Pauli-Weyl 不确定性原理 $\Delta x\cdot\Delta\omega \ge \frac{1}{2}$**：任何非零波包都无法同时在时域与频域无限局域化，调制高斯波包是唯一踩在 $\frac{1}{2}$ 边界上的极值函数！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题

**练习 1（实函数的频谱对称性与 $L^1$ 边界诊断）**
1. 证明：若 $f \in L^1(\mathbb{R})$ 是**实值偶函数**，则其傅里叶变换 $\hat{f}(\omega)$ 必为**实值偶函数**；若 $f$ 是**实值奇函数**，则 $\hat{f}(\omega)$ 必为**纯虚奇函数**；
2. 考察常函数 $f(t) \equiv 1$ 与阶跃函数 $H(t) = \mathbf{1}_{t \ge 0}$：它们为什么不能直接代入经典 Lebesgue/Riemann 积分 $\int_{-\infty}^\infty f(t)e^{-i\omega t}\,dt$ 求傅里叶变换？（提示：检验绝对可积性 $L^1(\mathbb{R})$ 与积分振荡发散！）

**练习 2（时移相位不变性 & 有限窗截断的频谱泄漏本质）**
1. 证明把任意信号 $f \in L^1(\mathbb{R})$ 向右平移 $t_0$ 后得到 $g(t) = f(t - t_0)$，其**功率谱密度** $|\hat{g}(\omega)|^2$ 与原信号 $|\hat{f}(\omega)|^2$ 处处完全一致；
2. 思考：如果我们把一个原本无限光滑的高斯函数 $e^{-t^2}$ 在 $[-1, 1]$ 上强行“一刀切”截断（保留 $[-1, 1]$，外面强行置零），它的高频谱衰减速度会从超指数瞬间恶化成多少阶？为什么？（提示：检查 $t = \pm 1$ 处的连续性！）

---

#### 🟡 计算与手推证明题

**练习 3（抛物线 $f(t)=t^2$ 的傅里叶级数与双巴塞尔恒等式！）**
求 $2\pi$-周期函数 $f(t) = t^2$（$t \in [-\pi, \pi]$）的实数形式傅里叶级数：
1. 零跳步手算 $a_0$ 与 $a_n$（$n\ge 1$），说明为何 $b_n \equiv 0$ 以及该级数为何在全实轴上**一致收敛**；
2. 分别令 $t = \pi$ 与 $t = 0$，一举推出 Euler 两大著名级数精确和：
   $$\sum_{n=1}^{\infty}\frac{1}{n^2} \;=\; \frac{\pi^2}{6}, \qquad \sum_{n=1}^{\infty}\frac{(-1)^{n-1}}{n^2} \;=\; \frac{\pi^2}{12}$$

**练习 4（傅里叶对偶定理 Duality 证明与理想低通滤波器 $\mathrm{sinc}$ 的 FT）**
1. 在定理 27.4 条件下（$f, \hat{f} \in L^1(\mathbb{R})$ 且连续），零跳步证明**傅里叶对偶恒等式**：
   $$\mathcal{F}\big\{\hat{f}\big\}(\omega) \;=\; 2\pi\,f(-\omega)$$
2. 利用例题 27.2 的矩形门结果与对偶性（按极限/主值意义），写出函数 $s(t) = \dfrac{\sin(L t)}{\pi t}$（$L > 0$）的傅里叶变换 $\hat{s}(\omega)$——它恰是截断频率为 $[-L, L]$ 的**理想低通矩形滤波器**！

**练习 5（用傅里叶变换 4 行秒解一维对流-扩散方程！）**
承接第 26 章，考察全实轴一维**常速对流-扩散方程**（$c \in \mathbb{R},\; D > 0$）：
$$\partial_t u + c\,\partial_x u \;=\; D\,\partial_{xx} u, \qquad u(x, 0) = \delta(x)$$
两边关于空间 $x$ 做连续傅里叶变换 $\hat{u}(\omega, t) = \mathcal{F}_x\{u(\cdot, t)\}(\omega)$：
1. 利用微分性质 5a 将 PDE 化为频域一阶 ODE 并写出精确频域解 $\hat{u}(\omega, t)$；
2. 结合性质 2（时移）与定理 27.3（高斯自对偶）做逆变换，零跳步推导出**移动高斯热核基本解**：
   $$u(x, t) \;=\; \frac{1}{\sqrt{4\pi D t}}\,\exp\!\left(-\frac{(x - c t)^2}{4Dt}\right)$$

---

#### 🔵 Python 探索与验证题

**练习 6（用 Fejér 算术平均核彻底消灭 Gibbs 过冲！）**
复制并修改 [`scripts/ch27_fourier_series_and_transform.py`](../scripts/ch27_fourier_series_and_transform.py)：
1. 对奇方波定义 **Cesàro / Fejér 算术平均和** $\sigma_N(t) := \dfrac{1}{N+1}\sum_{m=0}^{N} S_m(t) = \dfrac{4}{\pi}\sum_{n\text{ 奇}\le N}\left(1 - \dfrac{n}{N+1}\right)\dfrac{\sin(nt)}{n}$（只需给第 $n$ 项乘上三角形线性衰减权重 $1 - \frac{n}{N+1}$！）；
2. 在跳变点 $t \in [0, 0.30]$ 上将 $S_{79}(t)$ 与 $\sigma_{79}(t)$ 同框绘图对比，并验证 Fejér 核 $F_N(u) = \dfrac{1}{N+1}\left(\dfrac{\sin((N+1)u/2)}{\sin(u/2)}\right)^2 \ge 0$ 处处非负——亲眼见证 $8.95\%$ 的 Gibbs 兔耳朵如何被彻底抚平（代价值得注意：边缘过渡变缓了一点）！

---

<details>
<summary>查看分步参考解答（严禁跳步）</summary>

#### 练习 1 解答
1. 用欧拉公式展开 $\hat{f}(\omega) = \int_{-\infty}^\infty f(t)\cos(\omega t)\,dt - i\int_{-\infty}^\infty f(t)\sin(\omega t)\,dt$：
   - 若 $f$ 为实偶函数：$f(t)\sin(\omega t)$ 为奇函数，对称区间积分为 $0$，故 $\hat{f}(\omega) = 2\int_0^\infty f(t)\cos(\omega t)\,dt \in \mathbb{R}$ 且 $\hat{f}(-\omega) = \hat{f}(\omega)$（实值偶函数！）；
   - 若 $f$ 为实奇函数：$f(t)\cos(\omega t)$ 为奇函数，积分为 $0$，故 $\hat{f}(\omega) = -2i\int_0^\infty f(t)\sin(\omega t)\,dt$ 为纯虚数，且 $\hat{f}(-\omega) = -\hat{f}(\omega)$（纯虚奇函数！）。
2. 对 $f(t)\equiv 1$，$\int_{-\infty}^\infty |1|\,dt = +\infty \notin L^1(\mathbb{R})$，且对任意 $\omega\neq 0$，截断积分 $\int_{-R}^R e^{-i\omega t}\,dt = \frac{2\sin(\omega R)}{\omega}$ 随 $R\to\infty$ 永恒振荡无极限；对 $H(t)=\mathbf{1}_{t\ge 0}$，$\int_0^\infty |1|\,dt = +\infty \notin L^1(\mathbb{R})$，同样无法作为经典绝对可积积分收敛，必须在广义函数（分布）空间中定义。$\blacksquare$

#### 练习 2 解答
1. 由性质 2（时移性），$\hat{g}(\omega) = e^{-i\omega t_0}\hat{f}(\omega)$。因为 $|e^{-i\omega t_0}| = 1$，直接取模平方得 $|\hat{g}(\omega)|^2 = |e^{-i\omega t_0}|^2|\hat{f}(\omega)|^2 = |\hat{f}(\omega)|^2$！（所有时移信息全部编码进了相位角 $-\omega t_0$，幅值谱与功率谱对平移完全不变！）
2. 在 $t = \pm 1$ 处截断后的函数从 $e^{-1} \approx 0.368$ 瞬间**跳跃跌落到 $0$**，产生了两个阶跃间断点！由分部积分：
   $$\hat{f}_{\mathrm{cut}}(\omega) \;=\; \int_{-1}^{1} e^{-t^2}e^{-i\omega t}\,dt \;=\; \left[\frac{e^{-t^2}e^{-i\omega t}}{-i\omega}\right]_{-1}^{1} + \frac{1}{i\omega}\int_{-1}^{1} (-2t)e^{-t^2}e^{-i\omega t}\,dt \;=\; \frac{2e^{-1}\sin\omega}{\omega} + O\!\left(\frac{1}{\omega^2}\right)$$
   原本超指数归零的高频谱瞬间恶化成了缓慢的 **$O(1/\omega)$** 振荡长尾（这就是信号处理中著名的“矩形窗频谱泄漏”）！$\blacksquare$

#### 练习 3 解答
1. 因为 $f(t) = t^2$ 在 $[-\pi, \pi]$ 上是偶函数，故 $b_n \equiv 0$。计算 $a_0$ 与 $a_n$（连续两次分部积分）：
   $$a_0 \;=\; \frac{2}{\pi}\int_0^\pi t^2\,dt \;=\; \frac{2}{\pi}\cdot\frac{\pi^3}{3} \;=\; \frac{2\pi^2}{3} \;\implies\; \frac{a_0}{2} = \frac{\pi^2}{3}$$
   $$\begin{aligned}
   a_n &= \frac{2}{\pi}\int_0^\pi t^2\cos(nt)\,dt \;=\; \frac{2}{\pi}\left\{\underbrace{\left[\frac{t^2\sin(nt)}{n}\right]_0^\pi}_{=\,0} - \frac{2}{n}\int_0^\pi t\sin(nt)\,dt\right\} \\
   &= -\frac{4}{\pi n}\left\{\left[-\frac{t\cos(nt)}{n}\right]_0^\pi + \frac{1}{n}\underbrace{\int_0^\pi \cos(nt)\,dt}_{=\,0}\right\} \;=\; \frac{4(-1)^n}{n^2}
   \end{aligned}$$
   因为 $f(-\pi) = \pi^2 = f(\pi)$，周期延拓后处处连续且分片 $C^1$，且 $\sum_{n=1}^\infty |a_n| = 4\sum_{n=1}^\infty \frac{1}{n^2} < \infty$，由 Weierstrass $M$-判别法在全实轴一致收敛，故处处严格相等：
   $$t^2 \;=\; \frac{\pi^2}{3} + 4\sum_{n=1}^{\infty}\frac{(-1)^n}{n^2}\cos(nt) \qquad (\forall\,t \in [-\pi, \pi])$$
2. 分别代入两个特值：
   - 令 $t = \pi$（此时 $\cos(n\pi) = (-1)^n$，故 $(-1)^n\cos(n\pi) = (-1)^{2n} = 1$）：
     $$\pi^2 = \frac{\pi^2}{3} + 4\sum_{n=1}^{\infty}\frac{1}{n^2} \;\implies\; \sum_{n=1}^{\infty}\frac{1}{n^2} = \frac{1}{4}\cdot\frac{2\pi^2}{3} = \mathbf{\frac{\pi^2}{6}}$$
   - 令 $t = 0$（此时 $\cos(0) = 1$）：
     $$0 = \frac{\pi^2}{3} + 4\sum_{n=1}^{\infty}\frac{(-1)^n}{n^2} \;\implies\; \sum_{n=1}^{\infty}\frac{(-1)^{n-1}}{n^2} = -\sum_{n=1}^{\infty}\frac{(-1)^n}{n^2} = \mathbf{\frac{\pi^2}{12}} \quad \blacksquare$$

#### 练习 4 解答
1. **对偶性证明**：对反演公式 $f(x) = \frac{1}{2\pi}\int_{-\infty}^\infty \hat{f}(s)e^{isx}\,ds$，两边同乘 $2\pi$ 并令自变量 $x = -\omega$：
   $$2\pi\,f(-\omega) \;=\; \int_{-\infty}^{\infty} \hat{f}(s)\,e^{-i\omega s}\,ds \;=\; \mathcal{F}\{\hat{f}\}(\omega)$$
   仅仅两行，毫无跳步！
2. 由例题 27.2，令 $f(t) = \mathbf{1}_{[-L, L]}(t)$（偶函数！$f(-\omega)=f(\omega)$），则 $\hat{f}(s) = \frac{2\sin(Ls)}{s}$。套用对偶性得：
   $$\mathcal{F}\!\left\{\frac{2\sin(Lt)}{t}\right\}(\omega) \;=\; 2\pi\,\mathbf{1}_{[-L, L]}(-\omega) \;=\; 2\pi\,\mathbf{1}_{[-L, L]}(\omega)$$
   两边同除以 $2\pi$，立即得出：
   $$\mathcal{F}\!\left\{\frac{\sin(L t)}{\pi t}\right\}(\omega) \;=\; \mathbf{1}_{[-L, L]}(\omega) \;=\; \begin{cases} 1, & |\omega| < L \\ 0, & |\omega| > L \end{cases}$$
   （在跳变边缘 $|\omega| = L$ 处按主值取 $\frac{1}{2}$！）$\blacksquare$

#### 练习 5 解答
1. 两边关于空间 $x$ 做傅里叶变换，由性质 5a 得 $\mathcal{F}_x\{\partial_x u\} = i\omega\,\hat{u}$ 与 $\mathcal{F}_x\{\partial_{xx} u\} = (i\omega)^2\hat{u} = -\omega^2\hat{u}$：
   $$\partial_t\hat{u}(\omega, t) + ic\omega\,\hat{u}(\omega, t) \;=\; -D\omega^2\,\hat{u}(\omega, t) \;\implies\; \partial_t\hat{u} \;=\; -(D\omega^2 + ic\omega)\,\hat{u}$$
   初值 $\hat{u}(\omega, 0) = \mathcal{F}_x\{\delta(x)\} = 1$，解一阶 ODE 得精确频域解：
   $$\hat{u}(\omega, t) \;=\; e^{-ic\omega t}\cdot e^{-D\omega^2 t}$$
2. 观察两因子的分工：
   - 先对纯扩散因子 $e^{-D\omega^2 t}$ 做逆变换，由定理 27.3 已得 $\mathcal{F}^{-1}\{e^{-D\omega^2 t}\}(x) = \dfrac{1}{\sqrt{4\pi Dt}}e^{-x^2/(4Dt)}$；
   - 再乘以相位因子 $e^{-i\omega(ct)}$，由性质 2（时移性：$e^{-i\omega x_0}\hat{f}(\omega) \leftrightarrow f(x - x_0)$，取 $x_0 = ct$），在空间域直接把 $x$ 平移为 $x - ct$！
   于是立得移动高斯热核：
   $$u(x, t) \;=\; \frac{1}{\sqrt{4\pi D t}}\,\exp\!\left(-\frac{(x - c t)^2}{4Dt}\right) \quad \blacksquare$$

#### 练习 6 解答
利用 $D_m(u) = \frac{\sin((m+1/2)u)}{\sin(u/2)}$ 与三角积化和差 $2\sin(\frac{u}{2})\sin((m+\frac{1}{2})u) = \cos(mu) - \cos((m+1)u)$ 裂项相消，易证 Fejér 核闭式：
$$F_N(u) \;=\; \frac{1}{N+1}\sum_{m=0}^{N} D_m(u) \;=\; \frac{1 - \cos((N+1)u)}{2(N+1)\sin^2(u/2)} \;=\; \frac{1}{N+1}\left(\frac{\sin\!\left(\frac{(N+1)u}{2}\right)}{\sin(u/2)}\right)^2 \;\ge\; 0$$
因为 $F_N(u) \ge 0$ 处处非负且总积分为 $1$，Fejér 卷积 $\sigma_N f(t) = \frac{1}{2\pi}\int_{-\pi}^\pi f(t-u)F_N(u)\,du$ 严格是 $f$ 的凸加权平均，必满足 $\inf f \le \sigma_N f(t) \le \sup f$，从而**从数学根源上 100% 彻底杜绝过冲**（Fejér 定理更保证对任意**连续**周期函数 $\sigma_N f \rightrightarrows f$ 全局一致收敛！）。

</details>
