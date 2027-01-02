# 第 28 章 卷积定理、Parseval 恒等式与 FFT

---

## 1. 章节导读与知识坐标

### 前置依赖
- **第 03 章**：递归复杂度与**主定理（Master Theorem）** $T(N) = 2T(N/2) + \Theta(N) \implies \Theta(N\log N)$；
- **第 04 章**：复数单位根 $\omega_N = e^{-2\pi i/N}$ 的周期性、对称性与**$N$ 次单位根正交求和律**；
- **第 09 章**：Dirac $\delta(x)$ 广义函数与筛选性质；
- **第 13–15 章**：Vandermonde 矩阵、酉矩阵 $\mathbf{U}^*\mathbf{U} = \mathbf{I}_N$、复极化恒等式与矩阵谱对角化；
- **第 18 章**：Hadamard 逐元素积 $\odot$；
- **第 21 章**：Fubini-Tonelli 积分换序定理；
- **第 26–27 章**：热核卷积解、Bessel 不等式、非负 Fejér 核、连续傅里叶变换（FT）与傅里叶反演定理。

### 本章核心问题
1. **卷积到底是什么？为什么“翻转、滑动、相乘再积分”看似别扭，却是连续分析、线性系统与概率论的通用乘法？** 卷积为何满足交换律、结合律、Young $L^1$ 不等式与“光滑性遗传”？它和长得很像的**互相关（Cross-Correlation）**究竟差在哪一步？
2. **为什么切到频域之后，复杂的卷积积分瞬间退化成逐点乘法，而且时域与频域的总能量一分不差严格守恒？** 如何借 Fubini 定理零跳步证明**卷积定理** $\mathcal{F}\{f*g\} = \hat{f}\cdot\hat{g}$ 与**频域卷积定理**？如何借 Fejér 核把第 27 章的 Bessel 不等式正式升级为 **Parseval 恒等式**，并打通连续的 **Plancherel 能量守恒定理**？
3. **计算机做长度为 $N$ 的离散傅里叶变换（DFT）为何能把 $O(N^2)$ 矩阵乘法碾压成 $O(N\log N)$？** 如何从线性代数视角把 DFT 写成对称**酉 Vandermonde 矩阵** $\mathbf{F}_N$、证明一切**循环矩阵都被 DFT 同步酉对角化**并导出**零填充无损线性卷积法则**，再零跳步推出改变现代计算科学的 **Cooley-Tukey 基-2 快速傅里叶变换（FFT）**蝶形分解？

### 本章知识清单
- **连续卷积、离散线性卷积与离散循环卷积**的精确定义，交换律、结合律、分配律、**Young $L^1$ 卷积不等式**、微分转移与光滑化升级；
- **⚠️ 卷积 vs 互相关（Cross-Correlation）**辨析与 Wiener-Khinchin 功率谱定理；
- **连续傅里叶卷积定理** $\mathcal{F}\{f*g\} = \hat{f}\cdot\hat{g}$ 与**乘积定理** $\mathcal{F}\{f\cdot g\} = \frac{1}{2\pi}(\hat{f}*\hat{g})$ 完整零跳步证明（附两高斯卷积方差相加与 Ch 26 热核闭环）；
- **傅里叶级数 Parseval 恒等式**（借非负 Fejér 核完整闭环 Ch 27 Bessel 不等式！）与**连续 Plancherel 能量守恒定理**；
- **离散傅里叶变换（DFT）作为对称酉 Vandermonde 矩阵** $\mathbf{U}_N = \frac{1}{\sqrt{N}}\mathbf{F}_N$、逆变换（IDFT）与离散 Parseval 守恒；
- **循环矩阵 $\mathbf{C} = \mathrm{circ}(\mathbf{c})$ 的 DFT 酉对角化定理**、**离散循环卷积定理** $\mathbf{F}_N(\mathbf{c}\circledast_N\mathbf{x}) = (\mathbf{F}_N\mathbf{c})\odot(\mathbf{F}_N\mathbf{x})$ 及**零填充（$N \ge L+M-1$）防循环混叠法则**；
- **Cooley-Tukey 基-2 快速傅里叶变换（FFT）**：单位根折半与反号引理、蝶形算式、$\frac{1}{2}N\log_2 N$ 递归复杂度推导与 $\log_2 N$ 级稀疏矩阵分解视角！

---

## 2. 从已知出发（平滑过渡）

其实你早就跟**卷积（Convolution）**打过三次照面了，只是之前还没给它起统一的大名：
1. **高中多项式乘法**：把 $P(z) = \sum_{k=0}^{L-1} a_k z^k$ 与 $Q(z) = \sum_{m=0}^{M-1} b_m z^m$ 乘起来，乘积多项式 $z^n$ 项的系数恰是所有满足 $k + m = n$ 的成对乘积之和：
   $$c_n \;=\; \sum_{k} a_k\,b_{n - k}$$
   这分毫不差就是**离散线性卷积**！
2. **第 26 章全实轴热传导解**：给定初始温度 $g$，时刻 $t$ 的温度 $u(x, t) = \int_{-\infty}^\infty \Phi_1(x - y, t)\,g(y)\,dy$ 恰是热核与初值的**连续卷积**；
3. **第 27 章傅里叶部分和**：$S_N f(t) = \frac{1}{2\pi}\int_{-\pi}^\pi f(t - u)\,D_N(u)\,du$ 恰是原函数与 Dirichlet 核的**周期循环卷积**！

今天我们要把这套散落在代数、微分方程与调和分析里的“配对累加”升格为完整的纯数学理论，并彻底打通它与傅里叶变换的终极桥梁——**卷积定理、Parseval/Plancherel 能量守恒、循环矩阵谱对角化与 $O(N\log N)$ 快速傅里叶变换（FFT）**！

---

## 3. 核心直觉与几何图像（Intuition First）

### 直觉一：卷积为什么要“翻转再滑动”？——过去回声的叠加总账
把 $f(\tau)$ 想象成你在每个时刻 $\tau$ 敲击一面大鼓的力度，把 $g(s)$ 想象成敲一下鼓后经过 $s$ 秒时的余音衰减曲线。现在站在时刻 $t$ 竖起耳朵听总音量：
- 刚刚（$\tau = t - 0.1$）敲的那一下，只过去了 $0.1$ 秒，贡献力度 $f(t-0.1)\,g(0.1)$；
- 两秒前（$\tau = t - 2$）敲的那一下，已经衰减了 $2$ 秒，贡献力度 $f(t-2)\,g(2)$；
- 把历史上所有时刻 $\tau$ 留下的余音积分累加，就得到 $\int_{-\infty}^\infty f(\tau)\,g(t - \tau)\,d\tau$！
**你看，根本不是数学家故意刁难才把 $g$ 翻转成 $g(t-\tau)$**——仅仅是因为“发生时刻 $\tau$”加上“已流逝时长 $s = t - \tau$”必须恒等于“当前时刻 $t$”！在图像上把哑变量 $\tau$ 作为横轴时，$g(t-\tau)$ 恰好呈现为把 $g$ 左右翻转后向右平移到 $t$，与 $f(\tau)$ 逐点相乘再算阴影重叠面积。

### 直觉二：Parseval / Plancherel 能量守恒 = 高维函数空间的“刚体旋转（酉变换）”
在第 14 章我们证明过：把一个向量 $\mathbf{x} \in \mathbb{C}^N$ 乘以一个**酉矩阵** $\mathbf{U} \in U(N)$，本质上只是在空间里做了一次刚体旋转/反射，**绝不会改变向量的欧氏长度**（$\|\mathbf{U}\mathbf{x}\|_2 = \|\mathbf{x}\|_2$）与向量间的夹角内积！
傅里叶变换——无论是周期的傅里叶级数、全实轴的连续 FT，还是离散的归一化 DFT 矩阵 $\mathbf{U}_N = \frac{1}{\sqrt{N}}\mathbf{F}_N$——**全部都是各自函数/向量空间里的标准正交基刚体旋转（酉等距同构）**！因此，在时域把信号平方积分算总能量，和在频域把各频率分量的幅值平方累加算总能量，结果必然分毫不差！

### 直觉三：FFT 的绝杀技 = “奇偶一劈为二，借单位根对称性把一半工作白嫖到手”
直接算长度 $N$ 的 DFT 矩阵向量乘 $\mathbf{F}_N\mathbf{x}$ 需要 $N^2$ 次乘加；若 $N = 10^6$，$N^2 = 10^{12}$ 次运算连现代 CPU 都要算很久。
Cooley-Tukey 的天才洞察极其简单：把输入 $\mathbf{x}$ 按**偶数位**和**奇数位**劈成两半，各自做长度 $N/2$ 的小 DFT，分别得 $E_k$ 和 $O_k$。由于 $N$ 次单位根的平方 $\omega_N^{2k} = \omega_{N/2}^k$ 完美降阶，且半圈对面的单位根恰好只差一个负号（$\omega_N^{k+N/2} = -\omega_N^k$），**每算一次旋转因子乘积 $\omega_N^k O_k$，做一次加法吐出前半频点 $X_k$，顺手做一次减法立刻吐出后半频点 $X_{k+N/2}$！** 递归砍半 $\log_2 N$ 层，直接把 $N^2$ 碾成 $\frac{1}{2}N\log_2 N$！

---

## 4. 严谨定义、核心定理与无跳步推导（Rigorous Core）

### 4.1 连续卷积与离散卷积的定义、代数律与 Young 不等式

**定义 28.1（三类核心卷积）**
1. **连续卷积（Continuous Convolution）**：对 $f, g \in L^1(\mathbb{R})$，定义其卷积 $f * g$ 为：
   $$(f * g)(t) \;:=\; \int_{-\infty}^{\infty} f(\tau)\,g(t - \tau)\,d\tau \tag{28.1}$$
2. **离散线性卷积（Discrete Linear Convolution）**：对双边绝对可和序列 $a, b \in \ell^1(\mathbb{Z})$（或有限长序列补零视作双边序列），定义：
   $$(a * b)[n] \;:=\; \sum_{k=-\infty}^{\infty} a[k]\,b[n - k] \qquad (n \in \mathbb{Z}) \tag{28.2}$$
3. **离散 $N$ 点循环卷积（Circular Convolution）**：对长度均为 $N$ 的复向量 $\mathbf{a}, \mathbf{b} \in \mathbb{C}^N$，定义下标按模 $N$ 周期折返的循环卷积 $\mathbf{a} \circledast_N \mathbf{b} \in \mathbb{C}^N$：
   $$(\mathbf{a} \circledast_N \mathbf{b})[n] \;:=\; \sum_{k=0}^{N-1} a[k]\,b\big[(n - k) \bmod N\big] \qquad (n = 0, 1, \dots, N - 1) \tag{28.3}$$

---

**定理 28.1（连续卷积的五大性质与 Young $L^1$ 卷积不等式）**
设 $f, g, h \in L^1(\mathbb{R})$，则：
1. **Young $L^1$ 不等式（良定义与 $L^1$ 封闭性）**：卷积 $(f * g)(t)$ 对几乎所有 $t \in \mathbb{R}$ 绝对收敛，$f * g \in L^1(\mathbb{R})$，且严格满足：
   $$\|f * g\|_1 \;\le\; \|f\|_1\,\|g\|_1 \tag{28.4}$$
2. **交换律**：$f * g = g * f$；
3. **结合律**：$(f * g) * h = f * (g * h)$；
4. **分配律与双线性**：$f * (c_1 g + c_2 h) = c_1(f * g) + c_2(f * h)$（$\forall\,c_1, c_2\in\mathbb{C}$）；
5. **广义单位元与光滑性遗传**：在分布意义下 $f * \delta = f$；若 $g \in C^1(\mathbb{R})$ 且 $g, g'$ 有界并属于 $L^1(\mathbb{R})$，则 $f * g \in C^1(\mathbb{R})$ 且**微分只需作用在光滑的那一方**：
   $$\frac{d}{dt}(f * g)(t) \;=\; (f * g')(t) \tag{28.5}$$

**【无跳步证明】**
1. **证明 Young 不等式（Tonelli 非负换序护盾！）**：因为 $|f(\tau)\,g(t-\tau)| \ge 0$ 非负，直接套用第 21 章 **Tonelli 定理**交换积分顺序，并在内层对 $t$ 做平移换元 $u = t - \tau$（$du = dt$）：
   $$\int_{-\infty}^{\infty}\left(\int_{-\infty}^{\infty} |f(\tau)\,g(t-\tau)|\,d\tau\right)dt \;=\; \int_{-\infty}^{\infty} |f(\tau)|\left(\int_{-\infty}^{\infty} |g(t-\tau)|\,dt\right)d\tau \;=\; \int_{-\infty}^{\infty} |f(\tau)|\,\|g\|_1\,d\tau \;=\; \|f\|_1\,\|g\|_1 \;<\; \infty$$
   由此既知内层积分 $\int |f(\tau)g(t-\tau)|\,d\tau$ 对几乎所有 $t$ 有限（$f*g$ 良定义），又由三角不等式 $|(f*g)(t)| \le \int |f(\tau)g(t-\tau)|\,d\tau$ 立刻得 $\|f * g\|_1 \le \|f\|_1\|g\|_1$！
2. **证明交换律**：在 $\int_{-\infty}^\infty f(\tau)g(t-\tau)\,d\tau$ 中令 $s := t - \tau$，则 $\tau = t - s,\; d\tau = -ds$，上下限由 $(-\infty, +\infty)$ 翻转为 $(+\infty, -\infty)$ 恰好抵消负号：
   $$(f * g)(t) \;=\; \int_{-\infty}^{\infty} f(t - s)\,g(s)\,ds \;=\; (g * f)(t)$$
3. **证明结合律**：类似第 1 步，由 Tonelli 易证三重非负积分 $\iiint |f(u)g(v)h(t-u-v)|\,du\,dv\,dt = \|f\|_1\|g\|_1\|h\|_1 < \infty$，从而对几乎所有 $t$ 可在二重积分上安全套用 **Fubini 换序定理**！直接展开并做平移换元 $s = \tau - u$：
   $$\begin{aligned}
   \big((f * g) * h\big)(t) &= \int_{-\infty}^{\infty}\left(\int_{-\infty}^{\infty} f(u)\,g(\tau - u)\,du\right)h(t - \tau)\,d\tau \\
   &\xlongequal{\text{Fubini}} \int_{-\infty}^{\infty} f(u)\left(\int_{-\infty}^{\infty} g(\tau - u)\,h(t - \tau)\,d\tau\right)du \\
   &\xlongequal{s = \tau - u} \int_{-\infty}^{\infty} f(u)\left(\int_{-\infty}^{\infty} g(s)\,h\big((t - u) - s\big)\,ds\right)du \;=\; \big(f * (g * h)\big)(t)
   \end{aligned}$$
4. **分配律**由积分线性性显然成立；**微分转移律（28.5）**中，因 $|f(\tau)\,g'(t-\tau)| \le M|f(\tau)| \in L^1(\mathbb{R})$（与 $t$ 无关的绝对可积控制函数！），直接调用第 09 章 **Leibniz 积分号下求导法则**将 $\frac{d}{dt}$ 移入积分号内即得 $(f * g')(t)$！$\blacksquare$

> ⚠️ **易错陷阱：卷积（Convolution） vs 互相关（Cross-Correlation）！**
> 读工程与信号论文时常碰到**互相关**运算 $(f \star g)(t) := \displaystyle\int_{-\infty}^{\infty} \overline{f(\tau)}\,g(\tau + t)\,d\tau$（注意里面是 $\tau + t$ 而**没有翻转**！）。请牢记三点本质区别：
> 1. **是否翻转**：卷积翻转一个因子（$t - \tau$），互相关不翻转（$\tau + t$）；
> 2. **是否满足交换律**：卷积严格可交换（$f * g = g * f$），但**互相关一般不可交换**！换元易见 $(g \star f)(t) = \overline{(f \star g)(-t)}$；
> 3. **频域对应**：记翻转共轭函数 $\tilde{f}(s) := \overline{f(-s)}$，易验 $(f \star g)(t) = (\tilde{f} * g)(t)$ 且 $\widehat{\tilde{f}}(\omega) = \overline{\hat{f}(\omega)}$，由下节卷积定理立得 $\mathcal{F}\{f \star g\}(\omega) = \overline{\hat{f}(\omega)}\,\hat{g}(\omega)$！特别地，令 $g = f$ 得**Wiener-Khinchin 恒等式**：自相关函数的傅里叶变换正是实非负**功率谱** $\mathcal{F}\{f \star f\}(\omega) = |\hat{f}(\omega)|^2 \ge 0$！

---

### 4.2 卷积定理完整零跳步证明（时域卷积 $\leftrightarrow$ 频域乘法！）

下面揭晓整个傅里叶分析最耀眼的皇冠明珠——它把昂贵繁琐的卷积积分变成了小学级别的逐点乘法！

**定理 28.2（连续傅里叶卷积定理与乘积定理）**
遵从第 27 章确立的角频率非酉傅里叶变换约定 $\hat{f}(\omega) = \int_{-\infty}^\infty f(t)e^{-i\omega t}\,dt$：
1. **时域卷积 $\leftrightarrow$ 频域逐点乘积（零额外系数！）**：设 $f, g \in L^1(\mathbb{R})$，则 $f * g \in L^1(\mathbb{R})$，且对一切 $\omega \in \mathbb{R}$：
   $$\mathcal{F}\{f * g\}(\omega) \;=\; \hat{f}(\omega)\,\hat{g}(\omega) \tag{28.6}$$
2. **时域逐点乘积 $\leftrightarrow$ 频域卷积（带系数 $\frac{1}{2\pi}$！）**：设 $f, g \in L^1(\mathbb{R})$ 连续，且 $\hat{f}, \hat{g} \in L^1(\mathbb{R})$，则：
   $$\mathcal{F}\{f \cdot g\}(\omega) \;=\; \frac{1}{2\pi}\,(\hat{f} * \hat{g})(\omega) \;=\; \frac{1}{2\pi}\int_{-\infty}^{\infty} \hat{f}(\xi)\,\hat{g}(\omega - \xi)\,d\xi \tag{28.7}$$

**【无跳步证明】**
- **证明（1）**：首先核验 Fubini 绝对可积条件！因为 $|e^{-i\omega t}| = 1$，由定理 28.1 第 1 步已证：
  $$\int_{-\infty}^{\infty}\int_{-\infty}^{\infty} \big|f(\tau)\,g(t - \tau)\,e^{-i\omega t}\big|\,d\tau\,dt \;=\; \|f\|_1\,\|g\|_1 \;<\; \infty$$
  完全合法地套用第 21 章 **Fubini 换序定理**！然后把指数项巧妙裂项为 $e^{-i\omega t} = e^{-i\omega\tau}\cdot e^{-i\omega(t - \tau)}$，并在内层做平移换元 $u := t - \tau$（$du = dt$）：
  $$\begin{aligned}
  \mathcal{F}\{f * g\}(\omega) &= \int_{-\infty}^{\infty}\left(\int_{-\infty}^{\infty} f(\tau)\,g(t - \tau)\,d\tau\right)e^{-i\omega t}\,dt \\
  &\xlongequal{\text{Fubini}} \int_{-\infty}^{\infty} f(\tau)\,e^{-i\omega\tau}\left(\int_{-\infty}^{\infty} g(t - \tau)\,e^{-i\omega(t - \tau)}\,dt\right)d\tau \\
  &\xlongequal{u = t - \tau} \left(\int_{-\infty}^{\infty} f(\tau)\,e^{-i\omega\tau}\,d\tau\right)\left(\int_{-\infty}^{\infty} g(u)\,e^{-i\omega u}\,du\right) \;=\; \hat{f}(\omega)\,\hat{g}(\omega)
  \end{aligned}$$
- **证明（2）**：因为 $f$ 满足第 27 章傅里叶反演定理（定理 27.4）条件，将 $f(t)$ 替换为反演积分 $f(t) = \frac{1}{2\pi}\int_{-\infty}^\infty \hat{f}(\xi)e^{i\xi t}\,d\xi$。检查二重绝对积分：
  $$\int_{-\infty}^{\infty}\int_{-\infty}^{\infty} \big|\hat{f}(\xi)\,g(t)\,e^{-i(\omega - \xi)t}\big|\,d\xi\,dt \;=\; \|\hat{f}\|_1\,\|g\|_1 \;<\; \infty$$
  再次合法套用 Fubini 换序：
  $$\begin{aligned}
  \mathcal{F}\{f \cdot g\}(\omega) &= \int_{-\infty}^{\infty}\left(\frac{1}{2\pi}\int_{-\infty}^{\infty} \hat{f}(\xi)\,e^{i\xi t}\,d\xi\right)g(t)\,e^{-i\omega t}\,dt \\
  &\xlongequal{\text{Fubini}} \frac{1}{2\pi}\int_{-\infty}^{\infty} \hat{f}(\xi)\left(\int_{-\infty}^{\infty} g(t)\,e^{-i(\omega - \xi)t}\,dt\right)d\xi \;=\; \frac{1}{2\pi}\int_{-\infty}^{\infty} \hat{f}(\xi)\,\hat{g}(\omega - \xi)\,d\xi \;=\; \frac{1}{2\pi}(\hat{f} * \hat{g})(\omega) \quad \blacksquare
  \end{aligned}$$

> 💡 **即时威力演示（跨章正式闭环第 26 章热方程！）**
> 在第 27 章 4.4 节中，我们对热方程 $\partial_t u = D\partial_{xx} u,\; u(x,0)=g(x)$ 取傅里叶变换得到了 $\hat{u}(\omega, t) = \hat{\Phi}_1(\omega, t)\,\hat{g}(\omega)$（其中 $\hat{\Phi}_1(\omega, t) = e^{-D\omega^2 t}$）。现在祭出**卷积定理（28.6）**，右端频域乘积的逆变换**一行直接吐出全空间热方程卷积通解** $u(x, t) = (\Phi_1(\cdot, t) * g)(x)$！同样地，两个归一化高斯密度 $p_{\sigma_1} * p_{\sigma_2}$ 在频域相乘为 $e^{-\sigma_1^2\omega^2/2}e^{-\sigma_2^2\omega^2/2} = e^{-(\sigma_1^2+\sigma_2^2)\omega^2/2}$，一步证明**两高斯卷积仍是高斯且方差直接相加**（练习 4 将由此顺手证出热核半群律）！

---

### 4.3 Parseval 恒等式与 Plancherel 能量守恒定理

在第 27 章定理 27.1 中，我们用正交展开证出了傅里叶级数的 **Bessel 不等式** $\sum_{n=-\infty}^\infty |c_n|^2 \le \frac{1}{2\pi}\int_{-\pi}^\pi |f(t)|^2\,dt$。当时留了一个悬念：这个不等号 $\le$ 什么时候变成严格的等号 $=$？也就是说，复指数系 $\{e^{int}\}_{n\in\mathbb{Z}}$ 会不会漏掉某些函数空间里的“隐形分量”？

答案是**绝不漏掉任何一个分量**！为了零跳步证明这一里程碑定理，我们先用短短 5 行证出第 27 章练习 6 预告的 **Fejér 一致逼近定理**。

**引理 28.1（Fejér 算术平均一致逼近定理）**
对任意连续 $2\pi$-周期函数 $f \in C(\mathbb{T})$，定义其第 $N$ 阶 **Cesàro / Fejér 算术平均和** $\sigma_N f(t) := \dfrac{1}{N+1}\sum_{m=0}^{N} S_m f(t)$，则 $\sigma_N f$ 在全实轴上**一致收敛**于 $f$（$\lim_{N\to\infty}\sup_t |\sigma_N f(t) - f(t)| = 0$）。

**【5 行无跳步证明】**
由第 27 章式（27.9）与练习 6 已验证的 **Fejér 核**闭式：
$$\sigma_N f(t) \;=\; \frac{1}{2\pi}\int_{-\pi}^{\pi} f(t - u)\,F_N(u)\,du, \qquad F_N(u) \;=\; \frac{1}{N+1}\left(\frac{\sin\big((N+1)u/2\big)}{\sin(u/2)}\right)^2$$
Fejér 核满足三条完美的**恒等逼近核（Approximation to the Identity）**性质：
1. **处处非负**：$F_N(u) \ge 0$（彻底克服了 Dirichlet 核负旁瓣的致命缺陷！）；
2. **单位面积**：$\frac{1}{2\pi}\int_{-\pi}^\pi F_N(u)\,du = \frac{1}{N+1}\sum_{m=0}^N 1 = 1$；
3. **原点外一致坍缩**：对任意 $\delta \in (0, \pi)$，当 $\delta \le |u| \le \pi$ 时有 $\sin(u/2) \ge \sin(\delta/2) > 0$，故 $0 \le F_N(u) \le \dfrac{1}{(N+1)\sin^2(\delta/2)} \to 0$！

任给 $\varepsilon > 0$。因 $f$ 是紧圆周上的连续函数，由 Ch 06 **Heine-Cantor 定理**它一致连续且有界（$|f| \le M$），存在 $\delta > 0$ 使 $|u| < \delta \implies |f(t-u) - f(t)| < \frac{\varepsilon}{2}$（与 $t$ 无关！）。拆分 $|u| < \delta$ 与 $\delta \le |u| \le \pi$：
$$|\sigma_N f(t) - f(t)| \;\le\; \frac{1}{2\pi}\int_{|u|<\delta} \frac{\varepsilon}{2}\,F_N(u)\,du \;+\; \frac{1}{2\pi}\int_{\delta\le |u|\le\pi} 2M\,F_N(u)\,du \;\le\; \frac{\varepsilon}{2} + \frac{2M}{(N+1)\sin^2(\delta/2)}$$
取充分大的 $N$ 使右端第二项 $< \frac{\varepsilon}{2}$，立得对一切 $t$ 一致有 $|\sigma_N f(t) - f(t)| < \varepsilon$！$\blacksquare$

---

**定理 28.3（傅里叶级数的 Parseval 恒等式——正式闭环 Ch 27 Bessel 不等式！）**
设 $f, g$ 为 $2\pi$-周期分片连续（更一般地，$f, g \in L^2[-\pi, \pi]$）函数，复傅里叶系数分别为 $c_n, d_n$，则：
1. **能量守恒（Parseval 恒等式）**：
   $$\frac{1}{2\pi}\int_{-\pi}^{\pi} |f(t)|^2\,dt \;=\; \sum_{n=-\infty}^{\infty} |c_n|^2 \tag{28.8}$$
   （对应实系数 $a_n, b_n$ 写法：$\dfrac{1}{\pi}\displaystyle\int_{-\pi}^{\pi} f(t)^2\,dt = \frac{a_0^2}{2} + \sum_{n=1}^{\infty}(a_n^2 + b_n^2)$！）
2. **内积守恒（广义 Parseval 恒等式）**：
   $$\frac{1}{2\pi}\int_{-\pi}^{\pi} \overline{g(t)}\,f(t)\,dt \;=\; \sum_{n=-\infty}^{\infty} \overline{d_n}\,c_n \tag{28.9}$$

**【无跳步证明】**
- **步骤 1（先证连续周期函数）**：任给 $\varepsilon > 0$。由引理 28.1，存在充分大的 $N_0$ 使 $\sup_t |f(t) - \sigma_{N_0} f(t)| < \varepsilon$，从而 $\|f - \sigma_{N_0} f\|_2 \le \sup_t |f(t) - \sigma_{N_0} f(t)| < \varepsilon$。
  **神来之笔**：因为 $\sigma_{N_0} f(t) = \sum_{n=-N_0}^{N_0}\left(1 - \frac{|n|}{N_0+1}\right)c_n e^{int}$ 本身就是一个 **$N_0$ 阶三角多项式**，直接调用第 27 章**定理 27.1（$S_N f$ 是所有 $N$ 阶三角多项式中的唯一 $L^2$ 最佳逼近！）**：对一切 $N \ge N_0$，
  $$0 \;\le\; \|f\|_2^2 - \sum_{n=-N}^{N} |c_n|^2 \;=\; \|f - S_N f\|_2^2 \;\le\; \|f - \sigma_{N_0} f\|_2^2 \;<\; \varepsilon^2$$
  因 $\varepsilon > 0$ 任意，令 $N \to \infty$ 立得 $\sum_{n=-\infty}^\infty |c_n|^2 = \|f\|_2^2$！（同时证明了 $S_N f \xrightarrow{L^2} f$ 均方收敛！）
- **步骤 2（推广至分片连续 / 一般 $L^2$ 函数）**：若 $f$ 仅有有限个跳跃间断点（或一般 $L^2$），可在每个间断点极窄邻域用斜线段线性抹平，构造连续周期函数 $h$ 使 $\|f - h\|_2 < \varepsilon/3$。对连续函数 $h$ 存在 $N$ 阶三角多项式 $p_N$ 使 $\|h - p_N\|_2 < \varepsilon/3$，再由三角不等式与最佳逼近定理 $\|f - S_N f\|_2 \le \|f - p_N\|_2 \le \|f - h\|_2 + \|h - p_N\|_2 < \varepsilon$，同样得 $\|f\|_2^2 = \sum |c_n|^2$！
- **步骤 3（用 Ch 14 复极化恒等式 1 行推出内积守恒式 28.9）**：回忆第 14 章复内积空间极化恒等式：
  $$\langle g, f\rangle \;=\; \frac{1}{4}\Big(\|g + f\|_2^2 - \|g - f\|_2^2 - i\|g + i f\|_2^2 + i\|g - i f\|_2^2\Big)$$
  对右端四项分别套用已证的模长平方守恒式（28.8），再反向合并回 $\ell^2(\mathbb{Z})$ 内积，立即得 $\langle g, f\rangle = \sum_{n=-\infty}^\infty \overline{d_n} c_n$！$\blacksquare$

---

**定理 28.4（连续傅里叶变换的 Plancherel 能量守恒定理）**
对任意满足 $f, g \in L^1(\mathbb{R}) \cap L^2(\mathbb{R})$ 的函数，成立：
$$\int_{-\infty}^{\infty} |f(t)|^2\,dt \;=\; \frac{1}{2\pi}\int_{-\infty}^{\infty} |\hat{f}(\omega)|^2\,d\omega, \qquad \int_{-\infty}^{\infty} \overline{g(t)}\,f(t)\,dt \;=\; \frac{1}{2\pi}\int_{-\infty}^{\infty} \overline{\hat{g}(\omega)}\,\hat{f}(\omega)\,d\omega \tag{28.10}$$
且归一化算子 $\frac{1}{\sqrt{2\pi}}\mathcal{F}$ 可以唯一连续延拓为整个无穷维 Hilbert 空间 $L^2(\mathbb{R})$ 上的**酉等距同构**（第 7 卷 Ch 31 将深入展开）！

**【利用卷积定理的极简第二证法（与 Ch 27 引理 27.2 双路互证！）】**
对光滑速降函数 $f, g$，构造翻转共轭函数 $\tilde{g}(s) := \overline{g(-s)}$。先验其傅里叶变换：
$$\widehat{\tilde{g}}(\omega) \;=\; \int_{-\infty}^{\infty} \overline{g(-s)}\,e^{-i\omega s}\,ds \xlongequal{u = -s} \int_{-\infty}^{\infty} \overline{g(u)}\,e^{+i\omega u}\,du \;=\; \overline{\int_{-\infty}^{\infty} g(u)\,e^{-i\omega u}\,du} \;=\; \overline{\hat{g}(\omega)}$$
再看卷积 $(f * \tilde{g})$ 在原点 $t = 0$ 的取值：
$$(f * \tilde{g})(0) \;=\; \int_{-\infty}^{\infty} f(\tau)\,\tilde{g}(0 - \tau)\,d\tau \;=\; \int_{-\infty}^{\infty} f(\tau)\,\overline{g(\tau)}\,d\tau$$
另一方面，由**卷积定理（28.6）**，$\mathcal{F}\{f * \tilde{g}\}(\omega) = \hat{f}(\omega)\,\widehat{\tilde{g}}(\omega) = \hat{f}(\omega)\,\overline{\hat{g}(\omega)}$。对该式套用第 27 章**傅里叶反演定理（27.17）**并令 $t = 0$：
$$(f * \tilde{g})(0) \;=\; \frac{1}{2\pi}\int_{-\infty}^{\infty} \hat{f}(\omega)\,\overline{\hat{g}(\omega)}\,e^{i\omega\cdot 0}\,d\omega \;=\; \frac{1}{2\pi}\int_{-\infty}^{\infty} \overline{\hat{g}(\omega)}\,\hat{f}(\omega)\,d\omega$$
两式联立立得内积守恒式（28.10），取 $g = f$ 即得 Plancherel 能量守恒！$\blacksquare$

---

### 4.4 离散傅里叶变换（DFT）作为酉 Vandermonde 矩阵与循环卷积对角化

计算机无法直接存储连续实轴上的无穷多个点，它面对的是长度为 $N$ 的有限采样向量 $\mathbf{x} = (x_0, x_1, \dots, x_{N-1})^\top \in \mathbb{C}^N$。把连续傅里叶变换在等距节点上离散化，就诞生了**离散傅里叶变换（Discrete Fourier Transform, DFT）**——站在第 3 卷线性代数的高度看，它其实就是一次优雅的**酉矩阵乘法**！

**定义 28.2（DFT 与对称酉 Vandermonde 矩阵）**
固定正整数 $N \ge 1$，记主 $N$ 次单位根（注意指数取负号，与连续 FT $e^{-i\omega t}$ 严丝合缝对齐！）：
$$\omega_N \;:=\; e^{-2\pi i / N}$$
对输入向量 $\mathbf{x} = (x_0, \dots, x_{N-1})^\top \in \mathbb{C}^N$，其 **$N$ 点离散傅里叶变换** $\mathbf{X} = (X_0, \dots, X_{N-1})^\top \in \mathbb{C}^N$ 定义为：
$$X_k \;=\; \sum_{n=0}^{N-1} x_n\,\omega_N^{k n} \;=\; \sum_{n=0}^{N-1} x_n\,e^{-2\pi i k n / N} \qquad (k = 0, 1, \dots, N - 1) \tag{28.11}$$
写成矩阵乘法即 $\mathbf{X} = \mathbf{F}_N \mathbf{x}$，其中 **$N$ 阶 DFT 矩阵** $\mathbf{F}_N \in \mathbb{C}^{N\times N}$ 是一个以单位根各次幂 $(1, \omega_N, \omega_N^2, \dots, \omega_N^{N-1})$ 生成的 **Vandermonde 矩阵**（Ch 13）：
$$\mathbf{F}_N \;=\; \begin{bmatrix}
1 & 1 & 1 & \cdots & 1 \\
1 & \omega_N & \omega_N^2 & \cdots & \omega_N^{N-1} \\
1 & \omega_N^2 & \omega_N^4 & \cdots & \omega_N^{2(N-1)} \\
\vdots & \vdots & \vdots & \ddots & \vdots \\
1 & \omega_N^{N-1} & \omega_N^{2(N-1)} & \cdots & \omega_N^{(N-1)^2}
\end{bmatrix}, \qquad (\mathbf{F}_N)_{kn} \;=\; \omega_N^{kn} \tag{28.12}$$

---

**定理 28.5（DFT 矩阵的酉性、逆变换 IDFT 与离散 Parseval 守恒）**
定义归一化 DFT 矩阵 $\mathbf{U}_N := \dfrac{1}{\sqrt{N}}\mathbf{F}_N$。则：
1. **复对称且严格酉矩阵**：$\mathbf{F}_N^\top = \mathbf{F}_N$，且 $\mathbf{F}_N^*\mathbf{F}_N = N\,\mathbf{I}_N \iff \mathbf{U}_N^*\mathbf{U}_N = \mathbf{I}_N$（即 $\mathbf{U}_N \in U(N)$！）；
2. **逆离散傅里叶变换（IDFT）**：$\mathbf{F}_N^{-1} = \dfrac{1}{N}\mathbf{F}_N^* = \dfrac{1}{N}\overline{\mathbf{F}_N}$，按分量写出即：
   $$x_n \;=\; \frac{1}{N}\sum_{k=0}^{N-1} X_k\,\omega_N^{-kn} \;=\; \frac{1}{N}\sum_{k=0}^{N-1} X_k\,e^{+2\pi i k n / N} \tag{28.13}$$
3. **离散 Parseval 能量与内积守恒**：对任意 $\mathbf{x}, \mathbf{y} \in \mathbb{C}^N$（$\mathbf{X}=\mathbf{F}_N\mathbf{x},\; \mathbf{Y}=\mathbf{F}_N\mathbf{y}$）：
   $$\mathbf{y}^*\mathbf{x} \;=\; \frac{1}{N}\,\mathbf{Y}^*\mathbf{X}, \qquad \sum_{n=0}^{N-1} |x_n|^2 \;=\; \frac{1}{N}\sum_{k=0}^{N-1} |X_k|^2 \tag{28.14}$$

**【无跳步证明（直接调用 Ch 04 单位根正交求和律！）】**
因为 $(\mathbf{F}_N)_{kn} = \omega_N^{kn} = \omega_N^{nk} = (\mathbf{F}_N)_{nk}$，故 $\mathbf{F}_N^\top = \mathbf{F}_N$，从而共轭转置 $\mathbf{F}_N^* = \overline{\mathbf{F}_N^\top} = \overline{\mathbf{F}_N}$，元素为 $(\mathbf{F}_N^*)_{mk} = \overline{\omega_N^{mk}} = \omega_N^{-mk}$。计算乘积 $\mathbf{F}_N^*\mathbf{F}_N$ 的 $(m, j)$ 元（$0 \le m, j \le N - 1$）：
$$(\mathbf{F}_N^*\mathbf{F}_N)_{mj} \;=\; \sum_{k=0}^{N-1} \omega_N^{-mk}\,\omega_N^{kj} \;=\; \sum_{k=0}^{N-1} \Big(\omega_N^{j - m}\Big)^k$$
- 若 $j = m$：公比 $\omega_N^0 = 1$，和等于 $N$；
- 若 $j \neq m$：因 $1 \le |j - m| \le N - 1$，公比 $q := \omega_N^{j-m} \neq 1$ 但满足 $q^N = \omega_N^{N(j-m)} = 1$，由等比求和得 $\dfrac{1 - q^N}{1 - q} = 0$！
综上 $\mathbf{F}_N^*\mathbf{F}_N = N\,\mathbf{I}_N$，即 $\mathbf{U}_N^*\mathbf{U}_N = \mathbf{I}_N$ 与 $\mathbf{F}_N^{-1} = \frac{1}{N}\mathbf{F}_N^*$！再算 $\mathbf{Y}^*\mathbf{X} = (\mathbf{F}_N\mathbf{y})^*(\mathbf{F}_N\mathbf{x}) = \mathbf{y}^*(\mathbf{F}_N^*\mathbf{F}_N)\mathbf{x} = N\,\mathbf{y}^*\mathbf{x}$，除以 $N$ 立得式（28.14）！$\blacksquare$

---

#### 循环矩阵的 DFT 酉对角化与离散循环卷积定理（线性代数 × 傅里叶终极合体！）

给定第一列向量 $\mathbf{c} = (c_0, c_1, \dots, c_{N-1})^\top \in \mathbb{C}^N$，把每一列依次向下循环平移一格排成的 $N\times N$ 矩阵称为**循环矩阵（Circulant Matrix）**：
$$\mathbf{C} \;=\; \mathrm{circ}(\mathbf{c}) \;:=\; \begin{bmatrix}
c_0 & c_{N-1} & c_{N-2} & \cdots & c_1 \\
c_1 & c_0 & c_{N-1} & \cdots & c_2 \\
c_2 & c_1 & c_0 & \cdots & c_3 \\
\vdots & \vdots & \vdots & \ddots & \vdots \\
c_{N-1} & c_{N-2} & c_{N-3} & \cdots & c_0
\end{bmatrix}, \qquad C_{nm} \;=\; c_{(n - m)\bmod N} \tag{28.15}$$
一眼验证矩阵向量乘法的第 $n$ 个分量：$(\mathbf{C}\mathbf{x})_n = \sum_{m=0}^{N-1} c_{(n-m)\bmod N}\,x_m = (\mathbf{c} \circledast_N \mathbf{x})[n]$——**乘以循环矩阵，就是做 $N$ 点循环卷积！**

**定理 28.6（循环矩阵谱分解与离散循环卷积定理）**
任意 $N$ 阶循环矩阵 $\mathbf{C} = \mathrm{circ}(\mathbf{c})$ 均可被同一个与 $\mathbf{c}$ 无关的归一化 DFT 酉矩阵 $\mathbf{U}_N = \frac{1}{\sqrt{N}}\mathbf{F}_N$ **同时酉对角化**，其 $N$ 个特征值恰为第一列 $\mathbf{c}$ 的 DFT 向量 $\hat{\mathbf{c}} := \mathbf{F}_N\mathbf{c}$：
$$\mathbf{C} \;=\; \mathbf{U}_N^*\,\mathrm{diag}(\mathbf{F}_N\mathbf{c})\,\mathbf{U}_N \;=\; \mathbf{F}_N^{-1}\,\mathrm{diag}(\mathbf{F}_N\mathbf{c})\,\mathbf{F}_N \tag{28.16}$$
由此立即推出**离散循环卷积定理**（使用 Ch 18 Hadamard 逐元素积 $\odot$）：
$$\mathbf{F}_N(\mathbf{c} \circledast_N \mathbf{x}) \;=\; (\mathbf{F}_N\mathbf{c}) \odot (\mathbf{F}_N\mathbf{x}) \tag{28.17}$$

**【无跳步证明】**
1. 引入基本**循环下移位矩阵** $\mathbf{S} := \mathrm{circ}(\mathbf{e}_1)$（把向量每个元素向下挪一格，末尾挪回顶部：$(\mathbf{S}\mathbf{v})_n = v_{(n-1)\bmod N}$）。易验 $\mathbf{S}^m$ 把元素向下循环移 $m$ 格，因此任意循环矩阵精准写成 $\mathbf{S}$ 的矩阵多项式：
   $$\mathbf{C} \;=\; \sum_{m=0}^{N-1} c_m\,\mathbf{S}^m$$
2. 考察 $\mathbf{U}_N^*$ 的第 $k$ 列向量 $\mathbf{u}_k := \dfrac{1}{\sqrt{N}}\big(1,\, \omega_N^{-k},\, \omega_N^{-2k},\, \dots,\, \omega_N^{-(N-1)k}\big)^\top$（因为 $\mathbf{U}_N$ 是酉矩阵，这 $N$ 条列向量构成 $\mathbb{C}^N$ 的标准正交基！）。计算 $\mathbf{S}\mathbf{u}_k$ 的第 $n$ 个分量（注意 $\omega_N^{N k} = 1$，故下标可直接按模 $N$ 计算）：
   $$(\mathbf{S}\mathbf{u}_k)_n \;=\; (\mathbf{u}_k)_{(n-1)\bmod N} \;=\; \frac{1}{\sqrt{N}}\,\omega_N^{-(n-1)k} \;=\; \omega_N^{k}\cdot\left(\frac{1}{\sqrt{N}}\,\omega_N^{-nk}\right) \;=\; \omega_N^{k}\,(\mathbf{u}_k)_n$$
   因此 $\mathbf{S}\mathbf{u}_k = \omega_N^{k}\,\mathbf{u}_k$！进而对多项式 $\mathbf{C} = \sum_{m=0}^{N-1} c_m\mathbf{S}^m$ 作用在 $\mathbf{u}_k$ 上：
   $$\mathbf{C}\mathbf{u}_k \;=\; \left(\sum_{m=0}^{N-1} c_m\,(\omega_N^k)^m\right)\mathbf{u}_k \;=\; \left(\sum_{m=0}^{N-1} c_m\,\omega_N^{km}\right)\mathbf{u}_k \;=\; (\mathbf{F}_N\mathbf{c})_k\,\mathbf{u}_k$$
3. 把全部 $N$ 列 $\mathbf{u}_0, \dots, \mathbf{u}_{N-1}$ 拼回矩阵 $\mathbf{U}_N^*$，即得 $\mathbf{C}\mathbf{U}_N^* = \mathbf{U}_N^*\,\mathrm{diag}(\mathbf{F}_N\mathbf{c})$！两边同右乘 $\mathbf{U}_N$ 立得式（28.16）！
4. 最后对 $\mathbf{c}\circledast_N\mathbf{x} = \mathbf{C}\mathbf{x}$ 两边左乘 $\mathbf{F}_N$，代入式（28.16）：
   $$\mathbf{F}_N(\mathbf{c}\circledast_N\mathbf{x}) \;=\; \mathbf{F}_N\big(\mathbf{F}_N^{-1}\,\mathrm{diag}(\mathbf{F}_N\mathbf{c})\,\mathbf{F}_N\mathbf{x}\big) \;=\; \mathrm{diag}(\mathbf{F}_N\mathbf{c})\,(\mathbf{F}_N\mathbf{x}) \;=\; (\mathbf{F}_N\mathbf{c})\odot(\mathbf{F}_N\mathbf{x}) \quad \blacksquare$$

> ⚠️ **高频计算陷阱：用 FFT 做线性卷积必须“零填充（Zero-Padding）”！**
> 设有限序列 $\mathbf{a} \in \mathbb{C}^L$ 与 $\mathbf{b} \in \mathbb{C}^M$，其精确**线性卷积** $\mathbf{a} * \mathbf{b}$ 的非零有效长度为 **$L + M - 1$**。
> - 如果你偷懒直接取长度 $N < L + M - 1$（比如 $N = \max(L, M)$）做 DFT 相乘再 IDFT，算出来的是**循环卷积**——索引 $N, N+1, \dots, L+M-2$ 的尾部项会被强行按 $\bmod N$ 折返叠加到头部索引 $0, 1, \dots$ 上，造成严重的**循环混叠失真（Wrap-Around Aliasing）**！
> - **唯一无损法则**：先把 $\mathbf{a}, \mathbf{b}$ 各自末尾补零延拓至共同长度 **$N \ge L + M - 1$**（实战中常取不小于 $L+M-1$ 的最小 $2$ 的幂 $2^r$ 以全速运行基-2 FFT），再计算 $\mathrm{IFFT}\big(\mathrm{FFT}(\tilde{\mathbf{a}})\odot\mathrm{FFT}(\tilde{\mathbf{b}})\big)$ 并截取前 $L+M-1$ 项，结果与精确线性卷积分毫不差，却把复杂度从 $O(LM)$ 暴降为 $O\big((L+M)\log(L+M)\big)$！

---

### 4.5 快速傅里叶变换（FFT）：Cooley-Tukey 基-2 分治算法推导

如果老老实实拿矩阵 $\mathbf{F}_N$ 乘向量 $\mathbf{x}$，每算一个 $X_k$ 需要 $N$ 次复数乘法，总计 **$N^2$ 次复数乘法**（复杂度 $\Theta(N^2)$）。1965 年，James Cooley 与 John Tukey 重新发现并推广了高斯早在 1805 年就手写过的分治算法——**快速傅里叶变换（Fast Fourier Transform, FFT）**，它被《科学计算》杂志评为“20 世纪十大算法之首”！

#### 核心推导（设 $N = 2^m$ 为 $2$ 的整数次幂，记半长 $M := N / 2$）

1. **奇偶下标拆分**：把求和 $\sum_{n=0}^{N-1}$ 拆成偶数项 $n = 2r$ 与奇数项 $n = 2r + 1$（$r = 0, 1, \dots, M - 1$）：
   $$X_k \;=\; \sum_{n=0}^{N-1} x_n\,\omega_N^{kn} \;=\; \sum_{r=0}^{M-1} x_{2r}\,\omega_N^{k(2r)} \;+\; \sum_{r=0}^{M-1} x_{2r+1}\,\omega_N^{k(2r+1)} \;=\; \sum_{r=0}^{M-1} x_{2r}\,(\omega_N^2)^{kr} \;+\; \omega_N^k\sum_{r=0}^{M-1} x_{2r+1}\,(\omega_N^2)^{kr}$$
2. **单位根折半引理（Halving Lemma）**：计算主单位根的平方：
   $$\omega_N^2 \;=\; \left(e^{-2\pi i / N}\right)^2 \;=\; e^{-2\pi i / (N/2)} \;=\; \omega_M$$
   代入上式！前后两项求和瞬间变身成两个长度为 $M = N/2$ 的小 DFT：
   - $E_k := \displaystyle\sum_{r=0}^{M-1} x_{2r}\,\omega_M^{kr}$（偶数子序列 $\mathbf{x}_{\mathrm{even}}$ 的 $M$ 点 DFT）；
   - $O_k := \displaystyle\sum_{r=0}^{M-1} x_{2r+1}\,\omega_M^{kr}$（奇数子序列 $\mathbf{x}_{\mathrm{odd}}$ 的 $M$ 点 DFT）。
   于是对一切 $k \in \{0, 1, \dots, N-1\}$ 均有 **Danielson-Lanczos 恒等式**：
   $$X_k \;=\; E_{k \bmod M} + \omega_N^k\,O_{k \bmod M}$$
3. **单位根半圈反号引理（Cancellation Lemma）**：对前半频点 $k \in \{0, 1, \dots, M - 1\}$，考察与它相隔半圈的后半频点 $k + M$：
   - 因为 $E, O$ 以 $M$ 为周期，故 $E_{k+M} = E_k,\; O_{k+M} = O_k$；
   - 而**旋转因子（Twiddle Factor）** $\omega_N^{k+M}$ 满足：
     $$\omega_N^{k + M} \;=\; \omega_N^k\cdot\omega_N^{N/2} \;=\; \omega_N^k\cdot e^{-2\pi i (N/2)/N} \;=\; \omega_N^k\cdot e^{-i\pi} \;=\; -\,\omega_N^k$$
   由此一锤定音得到每对频点共享一次乘法的**基-2 蝶形算式（Butterfly Operation）**：
   $$\begin{cases}
   X_k \;=\; E_k + \omega_N^k\,O_k \\
   X_{k + N/2} \;=\; E_k - \omega_N^k\,O_k
   \end{cases} \qquad \left(k = 0, 1, \dots, \frac{N}{2} - 1\right) \tag{28.18}$$

#### 精准复杂度证明与稀疏矩阵分解视角（跨章呼应 Ch 03 主定理！）

- **精确乘法次数递推**：设 $T(N)$ 为计算 $N$ 点 FFT 所需的复数乘法次数。算出 $E, O$ 各需 $T(N/2)$ 次，合并全部 $N/2$ 对蝶形只需算 $N/2$ 次 $\omega_N^k O_k$ 乘法：
  $$T(N) \;=\; 2\,T\!\left(\frac{N}{2}\right) + \frac{N}{2}, \qquad T(1) = 0$$
  对 $N = 2^m$ 逐层展开递推（或者直接套用第 03 章主定理 $a=2, b=2, f(N)=\Theta(N)$）：
  $$T(2^m) \;=\; 2\left(2\,T(2^{m-2}) + \frac{2^{m-1}}{2}\right) + \frac{2^m}{2} \;=\; 2^2 T(2^{m-2}) + 2\cdot\frac{2^m}{2} \;=\; \cdots \;=\; 2^m T(1) + m\cdot\frac{2^m}{2} \;=\; \mathbf{\frac{1}{2}\,N\log_2 N} \tag{28.19}$$
  同样可得复数加减法精确为 $N\log_2 N$ 次！当 $N = 2^{20} \approx 10^6$ 时，复数乘法从朴素的 $10^{12}$ 暴降至 $10^7$——**狂省 $100,000$ 倍算力！**
- **线性代数矩阵分解视角（$\log_2 N$ 层稀疏分解！）**：令 $\mathbf{D}_M := \mathrm{diag}(1, \omega_N, \omega_N^2, \dots, \omega_N^{M-1})$，令 $\mathbf{P}_{\text{eo}}$ 为把偶数位排在前、奇数位排在后的置换矩阵。式（28.18）写成块矩阵分毫不差正是：
  $$\mathbf{F}_N \;=\; \begin{bmatrix} \mathbf{I}_M & \mathbf{D}_M \\ \mathbf{I}_M & -\mathbf{D}_M \end{bmatrix} \begin{bmatrix} \mathbf{F}_M & \mathbf{O} \\ \mathbf{O} & \mathbf{F}_M \end{bmatrix} \mathbf{P}_{\text{eo}} \tag{28.20}$$
  把右侧两个 $\mathbf{F}_M$ 递归拆到底，就相当于把原本稠密的 $N\times N$ 矩阵 $\mathbf{F}_N$ 拆成了 **$\log_2 N$ 个每行仅有 $2$ 个非零元的稀疏矩阵连乘**（配合最右端一次总置换——即把输入下标的二进制比特左右翻转的**位反转置换 Bit-Reversal Permutation**）！顺带一提：要算逆变换 IDFT，由 $\mathbf{F}_N^{-1}\mathbf{X} = \frac{1}{N}\overline{\mathbf{F}_N\,\overline{\mathbf{X}}}$，**只需把输入取共轭、跑一次同一个正向 FFT、输出再取共轭并除以 $N$**，完全复用同一份 $O(N\log N)$ 代码！

---

## 5. 经典手算例题精讲（Worked Examples）

### 例题 28.1（两矩形门自卷积出三角波 & Plancherel 秒算四次 $\mathrm{sinc}$ 积分！）
设单位宽度矩形门函数 $f(t) = \mathbf{1}_{[-1/2, 1/2]}(t)$。
1. 直接按卷积定义手算自卷积 $\Lambda(t) := (f * f)(t)$；
2. 利用卷积定理一行写出 $\widehat{\Lambda}(\omega)$；
3. 套用 **Plancherel 能量守恒定理（28.10）**，零跳步算出经典反常积分精确值 $\displaystyle\int_{-\infty}^{\infty}\left(\frac{\sin u}{u}\right)^4 du$！

**【完整手算解答】**
1. **手算自卷积**：被积函数 $f(\tau)f(t-\tau) = 1$ 当且仅当同时满足 $-\frac{1}{2} \le \tau \le \frac{1}{2}$ 与 $-\frac{1}{2} \le t - \tau \le \frac{1}{2}$（即 $t - \frac{1}{2} \le \tau \le t + \frac{1}{2}$）。两闭区间交集为 $\big[\max(-\frac{1}{2}, t - \frac{1}{2}),\; \min(\frac{1}{2}, t + \frac{1}{2})\big]$：
   - 当 $|t| > 1$ 时交集为空，积分 $= 0$；
   - 当 $0 \le t \le 1$ 时交集为 $[t - \frac{1}{2}, \frac{1}{2}]$，长度 $= \frac{1}{2} - (t - \frac{1}{2}) = 1 - t$；
   - 当 $-1 \le t < 0$ 时交集为 $[-\frac{1}{2}, t + \frac{1}{2}]$，长度 $= 1 + t$。
   合并得连续单位**三角脉冲**：$\Lambda(t) = (f * f)(t) = \max(1 - |t|, 0)$！（两个间断矩形一卷积，跳变立刻消失变成连续函数！）
2. **卷积定理秒求 $\widehat{\Lambda}(\omega)$**：由 Ch 27 例题 27.2（取 $L = \frac{1}{2}$），$\hat{f}(\omega) = \dfrac{2\sin(\omega/2)}{\omega} = \dfrac{\sin(\omega/2)}{\omega/2}$。直接套用定理 28.2（1）：
   $$\widehat{\Lambda}(\omega) \;=\; \mathcal{F}\{f * f\}(\omega) \;=\; \big[\hat{f}(\omega)\big]^2 \;=\; \left(\frac{\sin(\omega/2)}{\omega/2}\right)^2$$
3. **Plancherel 恒等式秒算四次 $\mathrm{sinc}$ 积分**：
   - 先算时域总能量：
     $$\int_{-\infty}^{\infty} |\Lambda(t)|^2\,dt \;=\; 2\int_0^1 (1 - t)^2\,dt \;=\; 2\left[-\frac{(1-t)^3}{3}\right]_0^1 \;=\; \frac{2}{3}$$
   - 代入 Plancherel 恒等式（28.10），并在右端做换元 $u := \frac{\omega}{2}$（$d\omega = 2\,du$）：
     $$\frac{2}{3} \;=\; \frac{1}{2\pi}\int_{-\infty}^{\infty}\left(\frac{\sin(\omega/2)}{\omega/2}\right)^4 d\omega \xlongequal{u = \omega/2} \frac{1}{2\pi}\cdot 2\int_{-\infty}^{\infty}\left(\frac{\sin u}{u}\right)^4 du \;=\; \frac{1}{\pi}\int_{-\infty}^{\infty}\left(\frac{\sin u}{u}\right)^4 du$$
   两边同乘 $\pi$，一行得精确闭式：
   $$\int_{-\infty}^{\infty}\left(\frac{\sin u}{u}\right)^4 du \;=\; \mathbf{\frac{2\pi}{3}} \quad \blacksquare$$

---

### 例题 28.2（Parseval 恒等式 5 行秒杀四次巴塞尔和 $\sum_{n=1}^\infty \frac{1}{n^4} = \frac{\pi^4}{90}$！）
利用第 27 章练习 3 已求出的 $2\pi$-周期抛物线 $f(t) = t^2$（$t\in[-\pi, \pi]$）的实数傅里叶级数：
$$t^2 \;=\; \frac{\pi^2}{3} + \sum_{n=1}^{\infty} \frac{4(-1)^n}{n^2}\cos(nt) \qquad \left(a_0 = \frac{2\pi^2}{3},\; a_n = \frac{4(-1)^n}{n^2},\; b_n = 0\right)$$
计算精确级数和 $\displaystyle\sum_{n=1}^{\infty}\frac{1}{n^4}$。

**【完整手算解答】**
1. 套用实系数 Parseval 恒等式（定理 28.3）：
   $$\frac{1}{\pi}\int_{-\pi}^{\pi} f(t)^2\,dt \;=\; \frac{a_0^2}{2} + \sum_{n=1}^{\infty} \big(a_n^2 + b_n^2\big)$$
2. 计算左端时域能量：
   $$\frac{1}{\pi}\int_{-\pi}^{\pi} t^4\,dt \;=\; \frac{2}{\pi}\left[\frac{t^5}{5}\right]_0^\pi \;=\; \frac{2\pi^4}{5}$$
3. 计算右端频域能量和：
   $$\frac{a_0^2}{2} + \sum_{n=1}^{\infty} a_n^2 \;=\; \frac{1}{2}\left(\frac{2\pi^2}{3}\right)^2 + \sum_{n=1}^{\infty}\frac{16}{n^4} \;=\; \frac{2\pi^4}{9} + 16\sum_{n=1}^{\infty}\frac{1}{n^4}$$
4. 联立移项通分：
   $$16\sum_{n=1}^{\infty}\frac{1}{n^4} \;=\; \frac{2\pi^4}{5} - \frac{2\pi^4}{9} \;=\; \frac{18 - 10}{45}\,\pi^4 \;=\; \frac{8\pi^4}{45} \;\implies\; \sum_{n=1}^{\infty}\frac{1}{n^4} \;=\; \frac{8\pi^4}{16\times 45} \;=\; \mathbf{\frac{\pi^4}{90}} \quad \blacksquare$$

---

### 例题 28.3（4 点基-2 FFT 蝶形手算 + 离散 Parseval 与循环卷积全链路实战）
给定 $N = 4$ 维向量 $\mathbf{x} = (1, 2, 3, 4)^\top$ 与循环核 $\mathbf{c} = (1, 0, -1, 0)^\top$。
1. 用 **Cooley-Tukey 基-2 蝶形算式（28.18）**零跳步手算 $\mathbf{X} = \mathbf{F}_4\mathbf{x}$，并检验离散 Parseval 守恒；
2. 利用离散循环卷积定理（28.17）算出 $\mathbf{c}\circledast_4\mathbf{x}$，并与直接矩阵乘 $\mathbf{C}\mathbf{x}$ 核对。

**【完整手算解答】**
1. **4 点基-2 FFT 蝶形手算**（主单位根 $\omega_4 = e^{-2\pi i/4} = -i$，旋转因子 $\omega_4^0 = 1,\; \omega_4^1 = -i$；子问题 2 点 DFT 主单位根 $\omega_2 = -1$）：
   - **奇偶拆分**：$\mathbf{x}_{\mathrm{even}} = (x_0, x_2) = (1, 3)$，$\mathbf{x}_{\mathrm{odd}} = (x_1, x_3) = (2, 4)$；
   - **第 1 级（两个 2 点 DFT）**：
     $$E_0 = 1 + 3 = 4, \quad E_1 = 1 - 3 = -2; \qquad O_0 = 2 + 4 = 6, \quad O_1 = 2 - 4 = -2$$
   - **第 2 级（两对 4 点蝶形合并）**：
     - $k = 0$（旋转因子 $\omega_4^0 = 1$）：$X_0 = E_0 + 1\cdot O_0 = 4 + 6 = \mathbf{10}$，$\quad X_2 = E_0 - 1\cdot O_0 = 4 - 6 = \mathbf{-2}$；
     - $k = 1$（旋转因子 $\omega_4^1 = -i$）：$t_1 = (-i)(-2) = 2i$，故 $X_1 = E_1 + t_1 = \mathbf{-2 + 2i}$，$\quad X_3 = E_1 - t_1 = \mathbf{-2 - 2i}$！
     汇总得 $\mathbf{X} = (10,\; -2+2i,\; -2,\; -2-2i)^\top$（实信号满足共轭对称 $X_3 = \overline{X_1}$！）。
   - **验证离散 Parseval 守恒**：
     $$\|\mathbf{x}\|_2^2 = 1^2 + 2^2 + 3^2 + 4^2 = 30; \qquad \frac{1}{4}\|\mathbf{X}\|_2^2 = \frac{1}{4}\big(10^2 + (4+4) + 4 + (4+4)\big) = \frac{120}{4} = \mathbf{30} \text{ !}$$
2. **循环卷积定理计算 $\mathbf{c}\circledast_4\mathbf{x}$**：
   - 先算 $\hat{\mathbf{c}} = \mathbf{F}_4(1, 0, -1, 0)^\top$：因 $\omega_4^{2k} = (-1)^k$，故 $\hat{c}_k = 1 - (-1)^k$，立得 $\hat{\mathbf{c}} = (0, 2, 0, 2)^\top$；
   - 频域逐点相乘（Hadamard 积）：$\hat{\mathbf{y}} = \hat{\mathbf{c}}\odot\mathbf{X} = (0,\; -4 + 4i,\; 0,\; -4 - 4i)^\top$；
   - IDFT 还原 $y_n = \frac{1}{4}\sum_{k=0}^3 \hat{y}_k\,i^{kn}$（注意 $\omega_4^{-1} = +i$）：
     - $y_0 = \frac{1}{4}\big((-4+4i) + (-4-4i)\big) = \mathbf{-2}$；
     - $y_1 = \frac{1}{4}\big((-4+4i)(i) + (-4-4i)(-i)\big) = \frac{1}{4}\big((-4-4i) + (-4+4i)\big) = \mathbf{-2}$；
     - $y_2 = \frac{1}{4}\big((-4+4i)(-1) + (-4-4i)(-1)\big) = \mathbf{+2}$；
     - $y_3 = \frac{1}{4}\big((-4+4i)(-i) + (-4-4i)(i)\big) = \mathbf{+2}$！
   - **直接循环矩阵核对**：
     $$\mathbf{C}\mathbf{x} \;=\; \begin{bmatrix} 1 & 0 & -1 & 0 \\ 0 & 1 & 0 & -1 \\ -1 & 0 & 1 & 0 \\ 0 & -1 & 0 & 1 \end{bmatrix}\begin{bmatrix} 1 \\ 2 \\ 3 \\ 4 \end{bmatrix} \;=\; \begin{bmatrix} 1 - 3 \\ 2 - 4 \\ -1 + 3 \\ -2 + 4 \end{bmatrix} \;=\; \begin{bmatrix} -2 \\ -2 \\ 2 \\ 2 \end{bmatrix}$$
     逐分量分毫不差完全一致！$\blacksquare$

---

## 6. Python 可视化与数值/符号验证（Code & Visualization）

我们编写并运行了完整脚本 [`scripts/ch28_convolution_parseval_fft.py`](../scripts/ch28_convolution_parseval_fft.py)，在 `mathexpert` 环境中全面验收了：
- **SymPy 精确符号验证**：例题 28.1 $\int (\sin u/u)^4\,du = \frac{2\pi}{3}$、例题 28.2 四次巴塞尔和 $\frac{\pi^4}{90}$、练习 3 洛伦兹平方积分 $\frac{\pi}{2a^3}$ 全部严格相等；
- **数值精度验收**：16×16 归一化 DFT 矩阵酉性误差 `1.88e-15`；例题 28.3 循环卷积误差 `1.11e-16`；长度 $N = 1024$ 随机复向量自写基-2 递归 FFT 与 `np.fft.fft` 最大误差 `7.55e-14`；
- **真实加速比实测**：在 $N = 4096$ 时，纯 Python 递归基-2 FFT 相对朴素 $O(N^2)$ 矩阵乘法提速 **`23.5×`**，C 语言底层 `np.fft.fft` 提速高达 **`15,123×`**！

![卷积的几何本质、逐级光滑化奇迹与零填充防循环混叠全景](../assets/ch28_convolution_sliding_and_parseval.png)

> **图 28.1 读图要点**：
> - **(a)–(b)** 把翻转滑动核 $g(t-\tau)$ 在 $t=-0.2, 0.3, 1.1$ 三个时刻与矩形门的重叠阴影面积一一对应到右侧卷积曲线的三颗锚点上，原矩形两处跳变经卷积瞬间变连续；
> - **(c)** 矩形门反复自卷积的逐级光滑魔法：$B_0$（间断）$\to B_1$（$C^0$ 三角）$\to B_2$（$C^1$）$\to B_3$（$C^2$ 三次 B-样条）仅仅卷了三次就已经与同方差高斯曲线 $\mathcal{N}(0, 1/3)$ 几乎严丝合缝重合（这正是第 8 卷中心极限定理的几何预演！）；
> - **(d)** 长度 $L=M=6$ 序列不补零直接做 $N=6$ 循环卷积，尾部索引 $6\sim 10$ 折返叠到头部 $0\sim 4$ 引发严重混叠（红柱）；零填充至 $N=16 \ge 11$ 后（绿点）与精确线性卷积（蓝柱）分毫不差！

![DFT 酉矩阵结构、Cooley-Tukey 蝶形分治与 O(N log N) 极速加速全景](../assets/ch28_dft_matrix_and_fft_benchmark.png)

> **图 28.2 读图要点**：
> - **(a)–(b)** $16\times 16$ DFT 矩阵实部与虚部呈现极其对称的网格干涉波纹，任意两列复内积严格为零；
> - **(c)** $N = 8$ 基-2 Cooley-Tukey 蝶形数据流图：输入按位反转序 $(x_0, x_4, x_2, x_6, x_1, x_5, x_3, x_7)$ 排布后，仅需 $\log_2 8 = 3$ 级稀疏蝶形、总计 $12$ 次复乘即输出自然序频谱（朴素法需 $64$ 次）；
> - **(d)** 双对数计时对比图精准验证斜率：红线紧贴 $O(N^2)$，蓝线与绿线紧贴 $O(N\log N)$，尺寸越大差距越悬殊！

### 完整可独立运行的 Python 验证与绘图代码

```python
"""
第 28 章配套脚本：连续卷积滑动扫描、B-样条卷积光滑化升阶、零填充防循环混叠、
Parseval / Plancherel 恒等式 SymPy 精确验证、DFT 酉 Vandermonde 矩阵热图、
8 点 Cooley-Tukey 蝶形架构图，以及朴素 O(N^2) DFT vs 自写基-2 O(N log N) FFT 计时实测。
"""

import sys
import time
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy import linalg
import sympy as sp

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
DFT_VIS_N = 16                      # 图 2(a)-(b) DFT 矩阵阶数
BENCH_POWERS = list(range(4, 13))   # 图 2(d) 计时测试尺寸 N = 2^4 ~ 2^12
# ==============================================================================


def naive_dft(x: np.ndarray) -> np.ndarray:
    """朴素 O(N^2) 矩阵乘法实现 DFT：X = F_N x（式 28.11–28.12）。"""
    x = np.asarray(x, dtype=np.complex128)
    N = x.shape[0]
    n = np.arange(N, dtype=float)
    return np.exp(-2j * np.pi * n[:, None] * n / N) @ x


def cooley_tukey_fft(x: np.ndarray) -> np.ndarray:
    """自写纯 NumPy 递归基-2 Cooley-Tukey FFT O(N log N)（式 28.18）。"""
    x = np.asarray(x, dtype=np.complex128)
    N = x.shape[0]
    if N <= 1:
        return x.copy()
    if N % 2 != 0:
        raise ValueError("基-2 FFT 要求输入长度 N 为 2 的整数次幂。")
    # 奇偶拆分（Danielson-Lanczos 引理）
    E = cooley_tukey_fft(x[0::2])
    O = cooley_tukey_fft(x[1::2])
    # 旋转因子 ω_N^k = exp(-2πi k / N) + 半圈反号蝶形合并
    half = N // 2
    twiddle = np.exp(-2j * np.pi * np.arange(half) / N) * O
    return np.concatenate([E + twiddle, E - twiddle])


def run_symbolic_and_numeric_verifications() -> None:
    """全面校验例题 28.1–28.3、DFT 酉性与自写 FFT 机器精度。"""
    print("=" * 88)
    print("第 28 章卷积定理、Parseval 恒等式与 FFT：SymPy 符号与数值精度全量校验")
    print("=" * 88)

    t, u = sp.symbols("t u", real=True)
    a = sp.symbols("a", positive=True)
    n_sym = sp.symbols("n", integer=True, positive=True)

    # 1. 例题 28.1 & 28.2 & 练习 3 符号校验
    sinc4 = sp.simplify(sp.integrate((sp.sin(u) / u) ** 4, (u, -sp.oo, sp.oo)))
    basel4 = sp.summation(1 / n_sym**4, (n_sym, 1, sp.oo))
    lorentz2 = sp.simplify(sp.integrate(1 / (a**2 + t**2) ** 2, (t, -sp.oo, sp.oo)))
    print(f"[1] ∫(sin u/u)^4 du = {sinc4} | sum 1/n^4 = {basel4} | ∫dx/(a^2+x^2)^2 = {lorentz2}")

    # 2. 例题 28.3：4 点 FFT、循环卷积与 16×16 酉性验证
    x4 = np.array([1.0, 2.0, 3.0, 4.0], dtype=np.complex128)
    c4 = np.array([1.0, 0.0, -1.0, 0.0], dtype=np.complex128)
    X4 = cooley_tukey_fft(x4)
    conv_direct = linalg.circulant(c4) @ x4
    conv_fft = np.fft.ifft(cooley_tukey_fft(c4) * X4)
    idx = np.arange(16)
    U16 = np.exp(-2j * np.pi * np.outer(idx, idx) / 16) / np.sqrt(16)
    print(f"[2] 循环卷积误差 = {np.max(np.abs(conv_direct - conv_fft)):.2e}, U16 酉性误差 = {np.max(np.abs(U16.conj().T @ U16 - np.eye(16))):.2e}")

    # 3. N = 1024 随机复向量自写 FFT vs np.fft.fft 精度验收
    rng = np.random.default_rng(42)
    x_rand = rng.standard_normal(1024) + 1j * rng.standard_normal(1024)
    print(f"[3] N=1024 自写基-2 FFT vs np.fft.fft 最大误差 = {np.max(np.abs(cooley_tukey_fft(x_rand) - np.fft.fft(x_rand))):.2e}")
    print("=" * 88)


def plot_convolution_sliding_and_parseval() -> None:
    """绘制图 1：连续卷积滑动扫描、B-样条逐级光滑化与零填充防循环混叠。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6))

    # (a)-(b) 矩形门与单边指数核卷积扫描
    tau = np.linspace(-1.5, 2.5, 1000)
    f_rect = ((tau >= -0.5) & (tau <= 0.5)).astype(float)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_a.plot(tau, f_rect, color=PALETTE["dark"], linewidth=2.3, label=r"固定函数 $f(\tau)=\mathbf{1}_{[-0.5, 0.5]}(\tau)$")
    t_snaps = [(-0.2, PALETTE["orange"], r"$t=-0.2$（刚切入）"),
               (0.3, PALETTE["blue"], r"$t=0.3$（大面积重叠）"),
               (1.1, PALETTE["green"], r"$t=1.1$（尾波滑出）")]
    for t_s, col, lbl in t_snaps:
        g_shift = np.where(tau <= t_s, np.exp(-(t_s - tau)), 0.0)
        ax_a.plot(tau, g_shift, color=col, linestyle="--", linewidth=1.9, label=rf"$g({t_s}-\tau)$：{lbl}")
        ax_a.fill_between(tau, 0.0, f_rect * g_shift, color=col, alpha=0.22)
    ax_a.set_title(r"(a) 卷积的几何本质：翻转、滑动、相乘再求重叠面积")
    ax_a.set_xlabel(r"积分哑变量 $\tau$")
    ax_a.set_ylabel(r"函数值")
    ax_a.set_xlim(-1.2, 2.1)
    ax_a.set_ylim(-0.05, 1.32)
    ax_a.legend(loc="upper right", fontsize=8.1)

    def rect_exp_conv(t_arr: np.ndarray) -> np.ndarray:
        out = np.zeros_like(t_arr, dtype=float)
        mid = (t_arr > -0.5) & (t_arr <= 0.5)
        right = t_arr > 0.5
        out[mid] = 1.0 - np.exp(-(t_arr[mid] + 0.5))
        out[right] = np.exp(-(t_arr[right] - 0.5)) - np.exp(-(t_arr[right] + 0.5))
        return out

    t_conv = np.linspace(-1.2, 3.2, 900)
    ax_b.plot(t_conv, rect_exp_conv(t_conv), color=PALETTE["red"], linewidth=2.4, label=r"精确卷积 $(f * g)(t) = \int f(\tau)g(t-\tau)\,d\tau$")
    for t_s, col, _ in t_snaps:
        y_s = rect_exp_conv(np.array([t_s]))[0]
        ax_b.scatter([t_s], [y_s], color=col, s=85, zorder=6, edgecolor="white", linewidth=1.3, label=rf"$t={t_s:.1f} \Rightarrow (f*g)={y_s:.3f}$")
        ax_b.vlines(t_s, 0.0, y_s, color=col, linestyle=":", linewidth=1.4)
    ax_b.annotate(r"峰值位于 $t=0.5$：$1 - e^{-1} \approx 0.632$" + "\n" + r"原矩形两处跳变经卷积全变连续！",
                  xy=(0.5, 1.0 - np.exp(-1.0)), xytext=(-1.02, 0.72),
                  arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.4), fontsize=8.6,
                  bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.94))
    ax_b.set_title(r"(b) 完整卷积曲线 $(f * g)(t)$ 与三时刻面积映射")
    ax_b.set_xlabel(r"输出时刻 $t$")
    ax_b.set_ylabel(r"$(f * g)(t)$")
    ax_b.set_xlim(-1.1, 3.1)
    ax_b.set_ylim(-0.04, 0.92)
    ax_b.legend(loc="upper right", fontsize=8.3)

    # (c) B-样条逐级光滑化
    ax_c = axes[1, 0]
    dx = 0.005
    x_s = np.arange(-2.5, 2.5 + dx, dx)
    b0 = (np.abs(x_s) <= 0.5).astype(float)
    b1 = np.convolve(b0, b0, mode="same") * dx
    b2 = np.convolve(b1, b0, mode="same") * dx
    b3 = np.convolve(b2, b0, mode="same") * dx
    gauss_ref = np.exp(-0.5 * x_s**2 / (1.0 / 3.0)) / np.sqrt(2.0 * np.pi / 3.0)
    ax_c.plot(x_s, b0, color=PALETTE["gray"], linestyle="--", linewidth=1.8, label=r"$B_0 = \mathbf{1}_{[-0.5,0.5]}$（有跳变间断）")
    ax_c.plot(x_s, b1, color=PALETTE["blue"], linewidth=2.1, label=r"$B_1 = B_0 * B_0$（$C^0$ 三角脉冲）")
    ax_c.plot(x_s, b2, color=PALETTE["orange"], linewidth=2.1, label=r"$B_2 = B_1 * B_0$（$C^1$ 二次 B-样条）")
    ax_c.plot(x_s, b3, color=PALETTE["green"], linewidth=2.3, label=r"$B_3 = B_2 * B_0$（$C^2$ 三次 B-样条）")
    ax_c.plot(x_s, gauss_ref, color=PALETTE["red"], linestyle=":", linewidth=2.2, label=r"同方差高斯 $\mathcal{N}(0, 1/3)$（几乎重合！）")
    ax_c.set_title(r"(c) 卷积的光滑化升级：每卷一次，光滑阶 $+1$（趋近高斯！）")
    ax_c.set_xlabel(r"$t$")
    ax_c.set_ylabel(r"密度值")
    ax_c.set_xlim(-2.2, 2.2)
    ax_c.set_ylim(-0.05, 1.25)
    ax_c.legend(loc="upper right", fontsize=8.0)

    # (d) 离散线性卷积 vs 循环混叠陷阱
    ax_d = axes[1, 1]
    a_seq = np.array([1.0, 1.2, 1.0, 0.8, 0.6, 0.4])
    b_seq = np.array([1.0, 0.9, 0.8, 0.7, 0.5, 0.3])
    lin_conv = np.convolve(a_seq, b_seq)
    circ_alias = np.fft.ifft(np.fft.fft(a_seq, 6) * np.fft.fft(b_seq, 6)).real
    fft_exact = np.fft.ifft(np.fft.fft(a_seq, 16) * np.fft.fft(b_seq, 16)).real[:11]
    idx_lin, idx_alias, width = np.arange(11), np.arange(6), 0.34
    ax_d.bar(idx_lin - width / 2, lin_conv, width=width, color=PALETTE["blue"], alpha=0.82, label=r"精确线性卷积（长度 $L+M-1=11$）")
    ax_d.bar(idx_alias + width / 2, circ_alias, width=width, color=PALETTE["red"], alpha=0.78, label=r"无零填充 $N=6$ 循环卷积（尾部折返混叠！）")
    ax_d.scatter(idx_lin - width / 2, fft_exact, color=PALETTE["green"], s=52, zorder=6, edgecolor="white", linewidth=1.0, label=r"零填充 $N=16$ FFT 卷积（与精确解重合）")
    ax_d.annotate(r"索引 $6\sim 10$ 被按 $\mathrm{mod}\;6$" + "\n" + r"折返叠到头部 $0\sim 4$！",
                  xy=(1.17, circ_alias[1]), xytext=(5.85, 2.75),
                  arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.4), fontsize=8.7, color=PALETTE["red"], fontweight="bold",
                  bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor=PALETTE["red"], alpha=0.94))
    ax_d.set_title(r"(d) 离散线性卷积 vs 循环混叠陷阱（零填充 $N \geq L+M-1$）")
    ax_d.set_xlabel(r"输出序列下标 $n$")
    ax_d.set_ylabel(r"卷积值")
    ax_d.set_xticks(range(11))
    ax_d.set_ylim(0.0, 5.6)
    ax_d.legend(loc="upper right", fontsize=8.0)

    fig.suptitle("卷积的几何本质、逐级光滑化奇迹与零填充防循环混叠全景", fontsize=14.5, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    save_fig(fig, "ch28_convolution_sliding_and_parseval.png")
    plt.close(fig)


def plot_dft_matrix_and_fft_benchmark() -> None:
    """绘制图 2：16×16 DFT 热图、8 点蝶形数据流图与 O(N^2) vs O(N log N) 耗时对比。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6))
    idx = np.arange(DFT_VIS_N)
    F_vis = np.exp(-2j * np.pi * np.outer(idx, idx) / DFT_VIS_N)

    for ax_m, data, lbl, title in [
        (axes[0, 0], F_vis.real, r"$\cos(2\pi kn / 16)$", r"(a) $16\times 16$ DFT 矩阵实部 $\mathrm{Re}(\mathbf{F}_{16})$（复对称）"),
        (axes[0, 1], F_vis.imag, r"$-\sin(2\pi kn / 16)$", r"(b) $16\times 16$ DFT 矩阵虚部 $\mathrm{Im}(\mathbf{F}_{16})$（列两两正交）"),
    ]:
        im = ax_m.imshow(data, cmap="RdBu_r", vmin=-1.0, vmax=1.0, aspect="equal")
        fig.colorbar(im, ax=ax_m, pad=0.02, fraction=0.046).set_label(lbl)
        ax_m.set_title(title)
        ax_m.set_xlabel(r"时间下标 $n$")
        ax_m.set_ylabel(r"频率下标 $k$")
        ax_m.set_xticks([0, 4, 8, 12, 15])
        ax_m.set_yticks([0, 4, 8, 12, 15])

    # (c) 8 点蝶形数据流图
    ax_bf = axes[1, 0]
    ax_bf.set_xlim(-0.7, 3.7)
    ax_bf.set_ylim(-0.85, 7.85)
    ax_bf.axis("off")
    bit_rev = [0, 4, 2, 6, 1, 5, 3, 7]
    y_pos = np.arange(7, -1, -1, dtype=float)
    x_stages = [0.0, 1.0, 2.0, 3.0]
    for s, col in enumerate([PALETTE["blue"], PALETTE["orange"], PALETTE["green"]]):
        span = 1 << s
        for start in range(0, 8, 2 * span):
            for j in range(span):
                yt, yb = y_pos[start + j], y_pos[start + j + span]
                ax_bf.plot([x_stages[s], x_stages[s + 1]], [yt, yt], color=col, linewidth=1.5, alpha=0.85)
                ax_bf.plot([x_stages[s], x_stages[s + 1]], [yb, yb], color=col, linewidth=1.5, alpha=0.55, linestyle="--")
                ax_bf.plot([x_stages[s], x_stages[s + 1]], [yb, yt], color=col, linewidth=1.4, alpha=0.85)
                ax_bf.plot([x_stages[s], x_stages[s + 1]], [yt, yb], color=col, linewidth=1.4, alpha=0.55, linestyle="--")
    for xs in x_stages:
        ax_bf.scatter([xs] * 8, y_pos, color="white", edgecolor=PALETTE["dark"], s=45, zorder=6, linewidth=1.2)
    for i in range(8):
        ax_bf.text(-0.14, y_pos[i], rf"$x_{{{bit_rev[i]}}}$", ha="right", va="center", fontsize=10.5, fontweight="bold")
        ax_bf.text(3.14, y_pos[i], rf"$X_{{{i}}}$", ha="left", va="center", fontsize=10.5, fontweight="bold", color=PALETTE["red"])
    for pos_x, txt, col in [(0.5, "第 1 级\n(2 点蝶形)", PALETTE["blue"]), (1.5, "第 2 级\n(4 点蝶形)", PALETTE["orange"]), (2.5, "第 3 级\n(8 点蝶形)", PALETTE["green"])]:
        ax_bf.text(pos_x, 7.55, txt, ha="center", va="center", fontsize=8.8, color=col, fontweight="bold")
    ax_bf.text(1.5, -0.58, r"仅需 $\log_2 8 = 3$ 级稀疏蝶形，每级 4 次复乘（总计 $\frac{N}{2}\log_2 N = 12$ 次 vs 朴素 $N^2=64$ 次！）",
               ha="center", va="center", fontsize=8.6, bbox=dict(boxstyle="round,pad=0.28", facecolor="#f8f9fa", edgecolor=PALETTE["gray"]))
    ax_bf.set_title(r"(c) $N=8$ 基-2 Cooley-Tukey FFT 蝶形数据流架构")

    # (d) 计时对比
    ax_t = axes[1, 1]
    Ns = [1 << p for p in BENCH_POWERS]
    t_naive, t_myfft, t_npfft = [], [], []
    rng = np.random.default_rng(123)
    for N in Ns:
        vec = rng.standard_normal(N) + 1j * rng.standard_normal(N)
        rep = 5 if N <= 512 else (3 if N <= 2048 else 2)
        t0 = time.perf_counter()
        for _ in range(rep):
            _ = naive_dft(vec)
        t_naive.append((time.perf_counter() - t0) / rep)
        t0 = time.perf_counter()
        for _ in range(rep):
            _ = cooley_tukey_fft(vec)
        t_myfft.append((time.perf_counter() - t0) / rep)
        np_rep = max(50, rep * 20)
        t0 = time.perf_counter()
        for _ in range(np_rep):
            _ = np.fft.fft(vec)
        t_npfft.append((time.perf_counter() - t0) / np_rep)

    Ns_arr, t_naive, t_myfft, t_npfft = np.array(Ns, float), np.array(t_naive), np.array(t_myfft), np.array(t_npfft)
    ax_t.loglog(Ns_arr, t_naive, "o-", color=PALETTE["red"], linewidth=2.2, markersize=5.5, label=r"朴素矩阵乘法 DFT（实测 $O(N^2)$）")
    ax_t.loglog(Ns_arr, t_naive[-1] * (Ns_arr / Ns_arr[-1]) ** 2, ":", color=PALETTE["red"], linewidth=1.4, alpha=0.75, label=r"理论斜率参考 $\propto N^2$")
    ax_t.loglog(Ns_arr, t_myfft, "s-", color=PALETTE["blue"], linewidth=2.2, markersize=5.5, label=r"自写纯 Python 基-2 FFT（实测 $O(N\log N)$）")
    ax_t.loglog(Ns_arr, t_myfft[-1] * (Ns_arr * np.log2(Ns_arr)) / (Ns_arr[-1] * np.log2(Ns_arr[-1])), "--", color=PALETTE["blue"], linewidth=1.3, alpha=0.7, label=r"理论斜率参考 $\propto N\log_2 N$")
    ax_t.loglog(Ns_arr, t_npfft, "^-", color=PALETTE["green"], linewidth=2.1, markersize=5.5, label=r"np.fft.fft（C 语言工业版）")
    sp_my, sp_np = t_naive[-1] / t_myfft[-1], t_naive[-1] / t_npfft[-1]
    ax_t.annotate(rf"$N={Ns[-1]}$ 时：" + "\n" + rf"自写 FFT 提速 ${sp_my:.1f}\times$" + "\n" + rf"NumPy FFT 提速 ${sp_np:.0f}\times$！",
                  xy=(Ns_arr[-1], t_naive[-1]), xytext=(160, t_naive[-1] * 0.28),
                  arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.4), fontsize=8.6,
                  bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.94))
    ax_t.set_title(r"(d) $O(N^2)$ 朴素 DFT vs $O(N\log N)$ FFT 真实耗时双对数对比")
    ax_t.set_xlabel(r"信号长度 $N$（对数轴）")
    ax_t.set_ylabel(r"单次计算耗时（秒，对数轴）")
    ax_t.legend(loc="lower right", fontsize=7.9)

    fig.suptitle("DFT 酉矩阵结构、Cooley-Tukey 蝶形分治与 $O(N\\log N)$ 极速加速全景", fontsize=14.5, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    save_fig(fig, "ch28_dft_matrix_and_fft_benchmark.png")
    plt.close(fig)


if __name__ == "__main__":
    apply_style()
    run_symbolic_and_numeric_verifications()
    plot_convolution_sliding_and_parseval()
    plot_dft_matrix_and_fft_benchmark()
```

---

## 7. 本章小结与分级刻意练习（Summary & Exercises）

### 核心脉络与记忆锚点
1. **卷积的代数与分析本质**：连续/离散卷积满足交换、结合、分配律与 Young 不等式 $\|f*g\|_1 \le \|f\|_1\|g\|_1$，并把较光滑一方的可微性遗传给结果（每与矩形门卷积一次，光滑阶 $+1$）；切勿将其与不翻转、不可交换的**互相关**混为一谈！
2. **卷积定理 = 傅里叶变换的终极杀手锏**：时域卷积在频域变成逐点乘积 $\mathcal{F}\{f*g\} = \hat{f}\cdot\hat{g}$；时域逐点乘积在频域变成带系数卷积 $\mathcal{F}\{f\cdot g\} = \frac{1}{2\pi}(\hat{f}*\hat{g})$。
3. **Parseval 与 Plancherel 能量守恒 = 酉刚体旋转不变性**：借非负 Fejér 核把第 27 章 Bessel 不等式正式升级为等式 $\frac{1}{2\pi}\int_{-\pi}^\pi|f|^2 = \sum|c_n|^2$；连续版 $\int|f|^2 = \frac{1}{2\pi}\int|\hat{f}|^2$ 不仅揭示能量守恒，更成了秒杀复杂反常积分与高次巴塞尔和的神器。
4. **DFT 是对称酉 Vandermonde 矩阵，且同步酉对角化一切循环矩阵**：$\mathbf{U}_N = \frac{1}{\sqrt{N}}\mathbf{F}_N \in U(N)$；任何循环矩阵 $\mathbf{C} = \mathrm{circ}(\mathbf{c})$ 的特征值就是 $\mathbf{F}_N\mathbf{c}$；用 FFT 精确算线性卷积务必零填充至 $N \ge L + M - 1$ 以彻底杜绝循环混叠！
5. **Cooley-Tukey FFT 的算力奇迹**：靠单位根折半律 $\omega_N^2 = \omega_{N/2}$ 与半圈反号律 $\omega_N^{k+N/2} = -\omega_N^k$，将稠密 $\mathbf{F}_N$ 拆为 $\log_2 N$ 层稀疏蝶形连乘，精准将复乘次数从 $N^2$ 压到 $\frac{1}{2}N\log_2 N$！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题

**练习 1（互相关不可交换反例 & Wiener-Khinchin 功率谱定理）**
定义实值 $L^1(\mathbb{R})$ 函数的互相关 $(f \star g)(t) := \displaystyle\int_{-\infty}^{\infty} f(\tau)\,g(\tau + t)\,d\tau$。
1. 构造最简显式反例（如非对称阶跃/指示函数），证明一般情形下 $f \star g \neq g \star f$；
2. 零跳步证明 $(f \star g)(t) = (\tilde{f} * g)(t)$（其中 $\tilde{f}(s) := f(-s)$），并套用卷积定理严证 **Wiener-Khinchin 定理**：自相关函数的傅里叶变换等于非负功率谱 $\mathcal{F}\{f \star f\}(\omega) = |\hat{f}(\omega)|^2 \ge 0$！

**练习 2（实信号 DFT 共轭对称性 & 零填充最小长度判定）**
1. 设输入向量 $\mathbf{x} \in \mathbb{R}^N$ 全为实数，零跳步证明其 DFT 输出 $\mathbf{X} = \mathbf{F}_N\mathbf{x}$ 满足**共轭对称性**：$X_{N - k} = \overline{X_k}$（$k = 1, 2, \dots, N - 1$），且直流分量 $X_0 \in \mathbb{R}$、偶数 $N$ 时 Nyquist 频点 $X_{N/2} \in \mathbb{R}$！
2. 现有两个长度分别为 $L = 100$ 与 $M = 35$ 的实数组，欲借助基-2 FFT 精确无损地计算它们的线性卷积，最小应零填充到哪个 $2$ 的幂次 $N = 2^r$？

---

#### 🟡 计算与手推证明题

**练习 3（用 Plancherel 恒等式 3 行秒杀洛伦兹平方积分！）**
利用第 27 章例题 27.2 已证的双边指数变换对 $h(t) = e^{-a|t|} \longleftrightarrow \hat{h}(\omega) = \dfrac{2a}{a^2 + \omega^2}$（$a > 0$），套用 **Plancherel 能量守恒定理（28.10）**，零跳步算出经典有理函数反常积分的精确值：
$$\int_{-\infty}^{\infty}\frac{dx}{(a^2 + x^2)^2} \;=\; \frac{\pi}{2a^3}$$

**练习 4（两高斯卷积方差相加 & 第 26 章高斯热核半群性质！）**
设归一化一维高斯密度 $p_\sigma(x) := \dfrac{1}{\sqrt{2\pi}\,\sigma}\exp\!\left(-\dfrac{x^2}{2\sigma^2}\right)$（$\sigma > 0$）。
1. 由 Ch 27 定理 27.3 直接写出 $\widehat{p_\sigma}(\omega)$；
2. 利用卷积定理（28.6）零跳步证明：
   $$(p_{\sigma_1} * p_{\sigma_2})(x) \;=\; p_{\sqrt{\sigma_1^2 + \sigma_2^2}}(x)$$
3. 令 $\sigma_1 = \sqrt{2 D t_1},\; \sigma_2 = \sqrt{2 D t_2}$，立即推出第 26 章一维高斯热核的**半群性质（Chapman-Kolmogorov 恒等式）**：
   $$\big(\Phi_1(\cdot, t_1) * \Phi_1(\cdot, t_2)\big)(x) \;=\; \Phi_1(x, t_1 + t_2) \qquad (\forall\,t_1, t_2 > 0)$$
   （物理意义：先扩散 $t_1$ 秒、再接着扩散 $t_2$ 秒，结果与一口气扩散 $t_1 + t_2$ 秒分毫不差！）

**练习 5（循环矩阵的正规性、行列式公式与 $O(N\log N)$ 极速解线性方程组！）**
设 $\mathbf{C} = \mathrm{circ}(\mathbf{c}) \in \mathbb{C}^{N\times N}$ 为任意循环矩阵，记 $\hat{\mathbf{c}} = \mathbf{F}_N\mathbf{c} = (\hat{c}_0, \dots, \hat{c}_{N-1})^\top$。直接利用定理 28.6（$\mathbf{C} = \mathbf{U}_N^*\,\mathrm{diag}(\hat{\mathbf{c}})\,\mathbf{U}_N$）：
1. 证明任意循环矩阵都是**正规矩阵**（$\mathbf{C}^*\mathbf{C} = \mathbf{C}\mathbf{C}^*$），且任意两个同阶循环矩阵乘法严格**可交换**（$\mathbf{C}_1\mathbf{C}_2 = \mathbf{C}_2\mathbf{C}_1$）；
2. 推导循环矩阵行列式闭式 $\det(\mathbf{C}) = \prod_{k=0}^{N-1} \hat{c}_k$，并给出 $\mathbf{C}$ 可逆的充要条件；
3. 当 $\mathbf{C}$ 可逆时，写出求解循环线性方程组 $\mathbf{C}\mathbf{x} = \mathbf{b}$ 的 **$O(N\log N)$ FFT 精确算法**（对比第 12 章一般稠密方程组的 $O(N^3)$ 高斯消元！）。

---

#### 🔵 Python 探索与验证题

**练习 6（非递归位反转原位 FFT & 用 FFT 极速乘两个万次多项式！）**
复制并修改 [`scripts/ch28_convolution_parseval_fft.py`](../scripts/ch28_convolution_parseval_fft.py)：
1. 将递归版 `cooley_tukey_fft` 改写为无递归函数调用开销的**原位迭代位反转基-2 FFT（Iterative Bit-Reversal FFT）**，对照图 28.2(c) 的 3 级蝶形流验证输出与 `np.fft.fft` 误差 $< 10^{-13}$；
2. 利用零填充 FFT 卷积实现两个 $10,000$ 次随机系数多项式的乘法，实测它与朴素双重循环 $O(N^2)$ 多项式乘法的耗时对比！

---

<details>
<summary>查看分步参考解答（严禁跳步）</summary>

#### 练习 1 解答
1. **反例**：取 $f(\tau) = \mathbf{1}_{[0, 1]}(\tau)$，$g(\tau) = \mathbf{1}_{[1, 2]}(\tau)$。在 $t = 1$ 处：
   - $(f \star g)(1) = \int_{-\infty}^\infty \mathbf{1}_{[0,1]}(\tau)\,\mathbf{1}_{[1,2]}(\tau + 1)\,d\tau = \int_0^1 1\,d\tau = 1$；
   - $(g \star f)(1) = \int_{-\infty}^\infty \mathbf{1}_{[1,2]}(\tau)\,\mathbf{1}_{[0,1]}(\tau + 1)\,d\tau = 0$（因为 $\tau \in [1,2] \implies \tau+1 \in [2,3]$，与 $[0,1]$ 无交集！）。
   故 $(f \star g)(1) = 1 \neq 0 = (g \star f)(1)$，互相关不可交换！
2. **Wiener-Khinchin 证明**：在 $(f \star g)(t) = \int_{-\infty}^\infty f(\tau)g(\tau + t)\,d\tau$ 中令 $s := -\tau$（$d\tau = -ds$，上下限翻转消去负号）：
   $$(f \star g)(t) \;=\; \int_{-\infty}^{\infty} f(-s)\,g(t - s)\,ds \;=\; \int_{-\infty}^{\infty} \tilde{f}(s)\,g(t - s)\,ds \;=\; (\tilde{f} * g)(t)$$
   又因 $f$ 实值，$\widehat{\tilde{f}}(\omega) = \int_{-\infty}^\infty f(-s)e^{-i\omega s}\,ds = \int_{-\infty}^\infty f(u)e^{+i\omega u}\,du = \overline{\hat{f}(\omega)}$。套用卷积定理（28.6）并令 $g = f$：
   $$\mathcal{F}\{f \star f\}(\omega) \;=\; \widehat{\tilde{f}}(\omega)\,\hat{f}(\omega) \;=\; \overline{\hat{f}(\omega)}\,\hat{f}(\omega) \;=\; |\hat{f}(\omega)|^2 \;\ge\; 0 \quad \blacksquare$$

#### 练习 2 解答
1. 因为 $x_n \in \mathbb{R}$（$\overline{x_n} = x_n$）且 $\omega_N^{Nn} = e^{-2\pi i n} = 1$，直接计算 $X_{N-k}$：
   $$X_{N-k} \;=\; \sum_{n=0}^{N-1} x_n\,\omega_N^{(N - k)n} \;=\; \sum_{n=0}^{N-1} x_n\,\underbrace{\omega_N^{Nn}}_{=\,1}\,\omega_N^{-kn} \;=\; \sum_{n=0}^{N-1} \overline{x_n}\,\overline{\omega_N^{kn}} \;=\; \overline{\sum_{n=0}^{N-1} x_n\,\omega_N^{kn}} \;=\; \overline{X_k}$$
   当 $k = 0$ 时 $X_0 = \sum x_n \in \mathbb{R}$；当 $N$ 为偶数且 $k = N/2$ 时 $\omega_N^{(N/2)n} = (-1)^n \in \mathbb{R}$，故 $X_{N/2} = \sum (-1)^n x_n \in \mathbb{R}$！
2. 线性卷积精确长度为 $L + M - 1 = 100 + 35 - 1 = 134$。大于等于 $134$ 的最小 $2$ 的整数次幂是 **$N = 2^8 = 256$**！（若只补到 $128 < 134$，最后 $6$ 项会折返污染头部前 $6$ 项！）$\blacksquare$

#### 练习 3 解答
1. 先算时域总能量：
   $$\int_{-\infty}^{\infty} |h(t)|^2\,dt \;=\; \int_{-\infty}^{\infty} e^{-2a|t|}\,dt \;=\; 2\int_0^{\infty} e^{-2at}\,dt \;=\; 2\cdot\frac{1}{2a} \;=\; \frac{1}{a}$$
2. 代入 Plancherel 恒等式（28.10），注意 $|\hat{h}(\omega)|^2 = \dfrac{4a^2}{(a^2 + \omega^2)^2}$：
   $$\frac{1}{a} \;=\; \frac{1}{2\pi}\int_{-\infty}^{\infty}\frac{4a^2}{(a^2 + \omega^2)^2}\,d\omega \;=\; \frac{2a^2}{\pi}\int_{-\infty}^{\infty}\frac{d\omega}{(a^2 + \omega^2)^2}$$
3. 两边同乘 $\dfrac{\pi}{2a^2}$ 并把积分哑变量记作 $x$，一行立得：
   $$\int_{-\infty}^{\infty}\frac{dx}{(a^2 + x^2)^2} \;=\; \frac{\pi}{2a^3} \quad \blacksquare$$

#### 练习 4 解答
1. 令 $a = \frac{1}{2\sigma^2}$ 套用 Ch 27 定理 27.3（$\mathcal{F}\{e^{-ax^2}\} = \sqrt{\pi/a}\,e^{-\omega^2/(4a)}$）：
   $$\widehat{p_\sigma}(\omega) \;=\; \frac{1}{\sqrt{2\pi}\,\sigma}\cdot\sqrt{2\pi\sigma^2}\,\exp\!\left(-\frac{\omega^2}{4\cdot\frac{1}{2\sigma^2}}\right) \;=\; \exp\!\left(-\frac{\sigma^2\omega^2}{2}\right)$$
2. 由卷积定理（28.6）：
   $$\mathcal{F}\{p_{\sigma_1} * p_{\sigma_2}\}(\omega) \;=\; \widehat{p_{\sigma_1}}(\omega)\,\widehat{p_{\sigma_2}}(\omega) \;=\; \exp\!\left(-\frac{(\sigma_1^2 + \sigma_2^2)\omega^2}{2}\right) \;=\; \widehat{p_{\sqrt{\sigma_1^2 + \sigma_2^2}}}(\omega)$$
   因为两侧高斯函数及傅里叶变换均连续且属于 $L^1(\mathbb{R})$，由反演定理（唯一性）立得 $(p_{\sigma_1} * p_{\sigma_2})(x) = p_{\sqrt{\sigma_1^2+\sigma_2^2}}(x)$！
3. 注意第 26 章热核 $\Phi_1(x, t) = \frac{1}{\sqrt{4\pi Dt}}e^{-x^2/(4Dt)} = p_{\sqrt{2Dt}}(x)$！直接代入 $\sigma_1^2 = 2Dt_1,\; \sigma_2^2 = 2Dt_2$，故 $\sigma_1^2 + \sigma_2^2 = 2D(t_1 + t_2)$，一行证毕 $\Phi_1(\cdot, t_1) * \Phi_1(\cdot, t_2) = \Phi_1(\cdot, t_1 + t_2)$！$\blacksquare$

#### 练习 5 解答
1. **正规性与可交换性**：记 $\boldsymbol{\Lambda} := \mathrm{diag}(\hat{\mathbf{c}})$，因 $\mathbf{U}_N\mathbf{U}_N^* = \mathbf{U}_N^*\mathbf{U}_N = \mathbf{I}_N$ 且对角阵与共轭对角阵可交换：
   $$\mathbf{C}^*\mathbf{C} = (\mathbf{U}_N^*\boldsymbol{\Lambda}^*\mathbf{U}_N)(\mathbf{U}_N^*\boldsymbol{\Lambda}\mathbf{U}_N) = \mathbf{U}_N^*(\boldsymbol{\Lambda}^*\boldsymbol{\Lambda})\mathbf{U}_N = \mathbf{U}_N^*(\boldsymbol{\Lambda}\boldsymbol{\Lambda}^*)\mathbf{U}_N = \mathbf{C}\mathbf{C}^*$$
   同理，任意两循环矩阵 $\mathbf{C}_1 = \mathbf{U}_N^*\boldsymbol{\Lambda}_1\mathbf{U}_N$ 与 $\mathbf{C}_2 = \mathbf{U}_N^*\boldsymbol{\Lambda}_2\mathbf{U}_N$ 共享同一组酉特征基，故 $\mathbf{C}_1\mathbf{C}_2 = \mathbf{U}_N^*(\boldsymbol{\Lambda}_1\boldsymbol{\Lambda}_2)\mathbf{U}_N = \mathbf{U}_N^*(\boldsymbol{\Lambda}_2\boldsymbol{\Lambda}_1)\mathbf{U}_N = \mathbf{C}_2\mathbf{C}_1$！
2. **行列式与可逆性**：由相似不变性（Ch 13）得 $\det(\mathbf{C}) = \det(\boldsymbol{\Lambda}) = \prod_{k=0}^{N-1} \hat{c}_k$。故 $\mathbf{C}$ 可逆 $\iff \det(\mathbf{C}) \neq 0 \iff$ **第一列的全部 $N$ 个 DFT 频点均非零**（$\forall\,k,\; \hat{c}_k \neq 0$）！
3. **$O(N\log N)$ FFT 解循环方程组 $\mathbf{C}\mathbf{x} = \mathbf{b}$**：两边左乘 $\mathbf{F}_N$ 并应用定理 28.6：
   $$(\mathbf{F}_N\mathbf{c}) \odot (\mathbf{F}_N\mathbf{x}) \;=\; \mathbf{F}_N\mathbf{b} \;\implies\; \mathbf{x} \;=\; \mathrm{IFFT}\!\left(\frac{\mathrm{FFT}(\mathbf{b})}{\mathrm{FFT}(\mathbf{c})}\right)$$
   （此处除法为逐分量除法！）仅需 2 次正向 FFT + $N$ 次复数除法 + 1 次逆向 IFFT，总复杂度骤降为 **$O(N\log N)$**！$\blacksquare$

#### 练习 6 解答
原位迭代位反转 FFT 核心仅需三步：① 把数组按位反转重排（若 $i < \mathrm{bitrev}(i)$ 则交换 `a[i], a[bitrev(i)]`）；② 外层循环块长 `m = 2, 4, 8, ..., N`（共 $\log_2 N$ 级），中层循环块起点 `start = 0, m, 2m, ...`，内层循环 `k = 0..m/2-1` 用旋转因子 `w = exp(-2j*pi*k/m)` 原位更新 `u, v = a[start+k], w * a[start+k+m//2]` 为 `u + v` 与 `u - v`！对于两个 $10,000$ 次多项式（$L=M=10001$，零填充至 $N = 32768 = 2^{15}$），FFT 卷积仅耗时数毫秒，而朴素双重循环需 $10^8$ 次乘加耗时数秒至数十秒，加速数百至数千倍且最大系数误差在 $10^{-11}$ 量级！

</details>
