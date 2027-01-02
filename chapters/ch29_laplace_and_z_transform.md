# 第 29 章 拉普拉斯变换与 Z 变换

> **卷末收官章**：本章作为**第 6 卷《傅里叶分析、调和分析与积分变换》**的压轴终章，把前两章局限于纯虚轴 $i\omega$ 与绝对可积信号 $L^1(\mathbb{R})$ 的傅里叶分析，一举延拓到整个复平面——在连续时间域建立**单边拉普拉斯变换（Laplace Transform）**与 **$s$-平面左半平面稳定判据**，在离散时间域建立**Z 变换（Z-Transform）**与 **$z$-平面单位圆稳定判据**，通过共形映射 $z = e^{sT}$ 将连续 ODE、离散差分方程与第 25 章动力系统稳定性彻底融为一体！

---

## 1. 章节导读与知识坐标

### 前置依赖
- **第 03–04 章**：常系数线性递推关系、复平面极坐标与欧拉公式 $e^{st} = e^{\sigma t}(\cos\omega t + i\sin\omega t)$；
- **第 05 章**：幂级数收敛半径（Cauchy-Hadamard 定理，支撑 Z 变换的收敛圆环）；
- **第 08–09 章**：反常积分收敛比较法、分部积分、**Gamma 函数 $\Gamma(z)$** 与 **Dirac $\delta(t)$**；
- **第 15 & 24–25 章**：常系数高阶线性 ODE、**矩阵指数 $e^{t\mathbf{A}}$**、**Hurwitz 左半平面稳定性**与谱半径 $\rho(\mathbf{A}) < 1$ 收敛准则；
- **第 27–28 章**：连续傅里叶变换、反演定理与连续/离散卷积定理。

### 本章核心问题
1. **像阶跃函数 $1$、斜坡 $t$ 或指数增长 $e^{at}$ 这样不衰减、不在 $L^1(\mathbb{R})$ 里的函数，傅里叶变换直接发散，怎样照样把它们送进频域？** 给因果函数套上指数衰减护盾 $e^{-\sigma t}$ 后，为何收敛域（ROC）天然是复平面上的右半平面 $\mathrm{Re}(s) > \sigma_0$？为什么超指数函数 $e^{t^2}$ 连拉普拉斯变换也不存在？
2. **拉普拉斯变换怎样把带任意非零初值的 ODE 和积分-微分方程统统碾成有理分式代数，并一眼读出稳定性？** 单边微分性质为何能自动把初值 $f(0^-), f'(0^-)$ 吃进方程？因果系统的 **BIBO 稳定性**为何分毫不差等价于“传递函数全部极点严格落在左半平面 $\mathrm{Re}(p_k) < 0$”？用**终值定理**时为什么常常翻车？
3. **离散序列的 Z 变换为何必须连同收敛环域（ROC）一起声明？连续的“左半平面稳定”与离散的“单位圆内稳定”之间存在什么精确的几何映射？** 为什么同一个代数分式 $\frac{z}{z - a}$ 竟然同时对应因果增长序列与反因果序列？如何用单边 Z 变换零跳步求解任意线性差分方程（含 Fibonacci 通项与重极点共振）？

### 本章知识清单
- **单边拉普拉斯变换**定义、**指数阶充分存在定理**、右半平面 ROC 与常用变换对（跨章联动 Ch 09 $\mathcal{L}\{t^\alpha\}=\Gamma(\alpha+1)/s^{\alpha+1}$）及 **Bromwich 复积分反演公式**；
- 单边拉普拉斯六大核心性质：线性、$s$-域频移、时域延迟、**微分自动吃初值公式 $\mathcal{L}\{f^{(n)}\}$**、积分、$s$-域微分与**因果卷积定理 $\mathcal{L}\{f*g\}=F(s)G(s)$** 完整证明；
- **初值定理（IVT）与终值定理（FVT）**严格条件及经典失效反例剖析；
- **代数传递函数 $H(s) = B(s)/A(s)$**、极点/零点、**因果 LTI 系统 BIBO 稳定性的左半平面充要定理**，以及**矩阵预解公式 $\mathcal{L}\{e^{t\mathbf{A}}\} = (s\mathbf{I} - \mathbf{A})^{-1}$**（正式跨章闭环 Ch 25 Hurwitz 稳定！）；
- **双边与单边 Z 变换**、圆环收敛域（ROC）唯一性辨析（同一有理式在三大 ROC 下对应截然不同的序列！）、单边位移吃初值公式、离散因果卷积定理；
- **离散因果系统 BIBO 稳定性的单位圆充要定理（$|p_k| < 1$）**、**共形映射 $z = e^{sT}$** 连续-离散全景对照表，以及用单边 Z 变换解线性差分方程！

---

## 2. 从已知出发（平滑过渡）

在前两章，连续傅里叶变换展现了把微分与卷积瞬间变乘法的神奇威力，但它的定义域 $L^1(\mathbb{R})$ 却有一块明显的短板：
- 最常见的阶跃信号 $u(t) = \mathbf{1}_{t \ge 0}$、斜坡信号 $t$、正弦波 $\sin(\omega_0 t)$ 乃至指数增长 $e^{2t}$，积分 $\int_{-\infty}^\infty |f(t)|\,dt = \infty$，经典傅里叶变换全部发散；
- 更棘手的是，物理与工程中大量的微分方程都是从 $t = 0$ 启动的**初值问题（IVP）**，带着非零初始状态 $y(0^-),\, y'(0^-)$，双边傅里叶变换很难优雅地把初始条件直接融合进去。

破局思路干净利落到令人拍案叫绝：对于定义在 $t \ge 0$ 上的**因果函数（Causal Function）**，我们主动乘上一个强力指数衰减“镇定服” $e^{-\sigma t}$（挑足够大的实数 $\sigma$ 把函数增长狠狠压死成绝对可积！），再对其做傅里叶变换：
$$\mathcal{F}\big\{f(t)\,e^{-\sigma t}\,\mathbf{1}_{t\ge 0}\big\}(\omega) \;=\; \int_{0^-}^{\infty} f(t)\,e^{-\sigma t}\,e^{-i\omega t}\,dt \;=\; \int_{0^-}^{\infty} f(t)\,e^{-(\sigma + i\omega)t}\,dt$$
把衰减率 $\sigma$ 与角频率 $\omega$ 合并为一个复频率变量 **$s := \sigma + i\omega \in \mathbb{C}$**——**单边拉普拉斯变换**就此诞生！原本的傅里叶变换只是取 $\sigma = 0$、沿着复平面**纯虚轴 $s = i\omega$** 切出来的一条特殊剖面！

---

## 3. 核心直觉与几何图像（Intuition First）

### 直觉一：$s$-平面 = “衰减率 $\sigma$ × 振荡频率 $\omega$”的二维基因地图
拉普拉斯变换把任意连续信号拆解成复指数模态 $e^{st} = e^{\sigma t}(\cos\omega t + i\sin\omega t)$ 的线性组合。每一个极点 $p = \sigma + i\omega$ 在复平面上的坐标直接写死了系统响应的命运：
- **越往左（$\sigma \ll 0$）**：指数衰减越迅猛，系统瞬间平静归零（**稳定左半平面**）；
- **踩在虚轴（$\sigma = 0$）**：不衰减也不爆炸，永恒等幅正弦振荡（**临界稳定线**）；
- **越往右（$\sigma > 0$）**：指数包络 $e^{\sigma t}$ 狂飙发散，系统失控爆炸（**不稳定右半平面**）；
- **离实轴越远（$|\omega|$ 越大）**：振荡频率越急促；精准落在实轴（$\omega = 0$）则完全不振荡！

### 直觉二：收敛域（ROC）= “镇定服 $e^{-\sigma t}$ 压得住信号不爆炸的安全地带”
对于拉普拉斯变换，信号增长越快，所需 $\sigma$ 的门槛就越高（例如 $e^{3t}$ 要求 $\mathrm{Re}(s) > 3$）。而到了离散世界的双边 **Z 变换**，收敛域变成以原点为中心的圆环 $R_+ < |z| < R_-$——**千万不要以为只写一个代数分式 $X(z)$ 就唯一确定了时域序列！** 同一个有理分式 $\frac{z}{z-a}$，配外部圆环 $|z| > |a|$ 是向右展开的因果序列 $a^n u[n]$，配内部圆盘 $|z| < |a|$ 却是向左展开的反因果序列 $-a^n u[-n-1]$！**代数表达式 + ROC 才是完整的身份证。**

### 直觉三：映射 $z = e^{sT}$ 把无限宽的左半 $s$-平面精准“卷”进了单位圆内部！
如果每隔采样周期 $T > 0$ 给连续模态 $e^{st}$ 拍一张快照，离散序列就变成 $(e^{sT})^n = z^n$，其中 **$z := e^{sT} = e^{\sigma T}\,e^{i\omega T}$**：
- 连续稳定左半平面 $\sigma < 0 \iff |z| = e^{\sigma T} < 1$（被严丝合缝地卷进**单位圆内部**！）；
- 连续临界虚轴 $\sigma = 0 \iff |z| = 1$（恰好缠绕在**单位圆周**上——这正是离散时间傅里叶变换 DTFT！）；
- 连续不稳定右半平面 $\sigma > 0 \iff |z| > 1$（被甩到**单位圆外部**！）。
明白了这幅共形映射，拉普拉斯变换与 Z 变换在你眼里就不再是两套孤立的规则，而是同一枚硬币的连续与离散两面！

---

## 4. 严谨定义、核心定理与无跳步推导（Rigorous Core）

### 4.1 单边拉普拉斯变换、指数阶存在定理与收敛域（ROC）

**定义 29.1（单边拉普拉斯变换与收敛域）**
设 $f : [0, \infty) \to \mathbb{C}$ 在每个有限区间 $[0, T]$ 上分片连续。其**单边拉普拉斯变换（Unilateral Laplace Transform）**定义为反常积分：
$$F(s) \;=\; \mathcal{L}\{f\}(s) \;:=\; \int_{0^-}^{\infty} f(t)\,e^{-st}\,dt \qquad (s = \sigma + i\omega \in \mathbb{C}) \tag{29.1}$$
使该积分收敛的所有复数 $s$ 的集合称为**收敛域（Region of Convergence, ROC）**。
（注：积分下限记作 $0^- := \lim_{\varepsilon\to 0^+}(-\varepsilon)$，目的是在遇到原点脉冲 $\delta(t)$ 时能将其质量 $1$ 完整包入积分区间，确保 $\mathcal{L}\{\delta\} = 1$ 与微分公式无缝兼容。）

---

**定理 29.1（指数阶充分存在定理与右半平面 ROC）**
称 $f : [0, \infty) \to \mathbb{C}$ 具有**指数阶 $\sigma_0 \in \mathbb{R}$（Exponential Order $\sigma_0$）**，若存在常数 $M > 0$ 与 $T \ge 0$，使得对一切 $t \ge T$ 满足：
$$|f(t)| \;\le\; M\,e^{\sigma_0 t}$$
若 $f$ 在每个有限区间上分片连续且具有指数阶 $\sigma_0$，则：
1. 对一切满足 **$\mathrm{Re}(s) > \sigma_0$** 的复数 $s$，积分（29.1）**绝对收敛**，故 ROC 必包含开右半平面 $\{s \in \mathbb{C} : \mathrm{Re}(s) > \sigma_0\}$；
2. 当实部趋于正无穷时变换归零：$\displaystyle\lim_{\mathrm{Re}(s)\to+\infty} F(s) = 0$。

**【无跳步证明】**
1. 设 $s = \sigma + i\omega$ 且 $\sigma > \sigma_0$。把绝对值积分拆成 $[0, T]$ 与 $[T, \infty)$ 两段：
   - 在有限闭区间 $[0, T]$ 上，$f$ 分片连续从而有界（$|f(t)| \le K$），且 $|e^{-st}| = e^{-\sigma t} \le \max(1, e^{-\sigma T})$，故 $\int_0^T |f(t)e^{-st}|\,dt \le C_T < \infty$；
   - 在无穷区间 $[T, \infty)$ 上，利用 $|e^{-st}| = e^{-\sigma t}$ 与指数阶上界：
     $$\int_T^{\infty} |f(t)\,e^{-st}|\,dt \;\le\; M\int_T^{\infty} e^{-(\sigma - \sigma_0)t}\,dt \;=\; M\left[\frac{e^{-(\sigma - \sigma_0)t}}{-(\sigma - \sigma_0)}\right]_T^{\infty} \;=\; \frac{M\,e^{-(\sigma - \sigma_0)T}}{\sigma - \sigma_0} \;<\; \infty$$
   （因 $\sigma - \sigma_0 > 0$，上界积分严格收敛！）由第 08 章反常积分绝对收敛判别法，式（29.1）在开右半平面 $\mathrm{Re}(s) > \sigma_0$ 上处处绝对收敛！
2. 当 $\sigma = \mathrm{Re}(s) > \max(\sigma_0, 0)$ 时，对 $[0, T]$ 段同样有 $\int_0^T K e^{-\sigma t}\,dt \le \frac{K}{\sigma} \to 0$，结合第二段上界 $\frac{M e^{-(\sigma-\sigma_0)T}}{\sigma - \sigma_0} \to 0$，夹逼立得 $\lim_{\sigma\to+\infty} |F(\sigma + i\omega)| = 0$！$\blacksquare$

> ⚠️ **条件敏感度反例：并非一切光滑函数都有拉普拉斯变换！**
> 考察光滑整函数 $f(t) = e^{t^2}$。对**任何**实数 $\sigma \in \mathbb{R}$，当 $t > \max(|\sigma|, 1)$ 时 $t^2 - \sigma t = t(t - \sigma) \to +\infty$，故被积函数 $e^{t^2 - \sigma t} \to +\infty$，积分对全复平面一切 $s\in\mathbb{C}$ 全部发散（ROC 为空集）！因为 $e^{t^2}$ 的增长超越了任何指数函数 $e^{\sigma_0 t}$，**不满足指数阶条件**！

---

#### 常用基础单边拉普拉斯变换对速查表（现场零跳步核验核心项！）

| 时域因果函数 $f(t)\;(t \ge 0)$ | 拉普拉斯变换 $F(s) = \mathcal{L}\{f\}(s)$ | 收敛域（ROC） | 1 行核心推导依据 |
| :--- | :---: | :---: | :--- |
| $\delta(t)$（原点脉冲） | $1$ | 全平面 $\mathbb{C}$ | Ch 09 Dirac $\delta$ 筛选性质 |
| $u(t) = 1$（单位阶跃） | $\dfrac{1}{s}$ | $\mathrm{Re}(s) > 0$ | $\left[\frac{e^{-st}}{-s}\right]_0^\infty = \frac{1}{s}$ |
| $t^\alpha\;(\alpha > -1)$ | $\dfrac{\Gamma(\alpha + 1)}{s^{\alpha + 1}}$（整数 $n$: $\dfrac{n!}{s^{n+1}}$） | $\mathrm{Re}(s) > 0$ | 换元 $u=st \implies s^{-\alpha-1}\int_0^\infty u^\alpha e^{-u}\,du$（**Ch 09 Gamma！**） |
| $e^{at}\;(a \in \mathbb{C})$ | $\dfrac{1}{s - a}$ | $\mathrm{Re}(s) > \mathrm{Re}(a)$ | $\left[\frac{e^{-(s-a)t}}{-(s-a)}\right]_0^\infty = \frac{1}{s-a}$ |
| $t^n e^{at}\;(n\in\mathbb{N})$ | $\dfrac{n!}{(s - a)^{n + 1}}$ | $\mathrm{Re}(s) > \mathrm{Re}(a)$ | $t^n$ 配 $s$-域频移 $s \mapsto s - a$ |
| $\cos(\omega_0 t)$ | $\dfrac{s}{s^2 + \omega_0^2}$ | $\mathrm{Re}(s) > 0$ | 欧拉公式 $\frac{1}{2}\big(\frac{1}{s-i\omega_0} + \frac{1}{s+i\omega_0}\big)$ |
| $\sin(\omega_0 t)$ | $\dfrac{\omega_0}{s^2 + \omega_0^2}$ | $\mathrm{Re}(s) > 0$ | 欧拉公式 $\frac{1}{2i}\big(\frac{1}{s-i\omega_0} - \frac{1}{s+i\omega_0}\big)$ |
| $e^{-\alpha t}\cos(\omega_0 t)$ | $\dfrac{s + \alpha}{(s + \alpha)^2 + \omega_0^2}$ | $\mathrm{Re}(s) > -\alpha$ | $\cos(\omega_0 t)$ 配 $s$-域频移 $s \mapsto s + \alpha$ |
| $e^{-\alpha t}\sin(\omega_0 t)$ | $\dfrac{\omega_0}{(s + \alpha)^2 + \omega_0^2}$ | $\mathrm{Re}(s) > -\alpha$ | $\sin(\omega_0 t)$ 配 $s$-域频移 $s \mapsto s + \alpha$ |

> 💡 **单边拉普拉斯逆变换——Bromwich 复积分公式（直连 Ch 27 傅里叶反演！）**
> 取任意实数 $\sigma > \sigma_0$（确保垂直线 $\mathrm{Re}(s) = \sigma$ 严格位于 ROC 内），则 $F(\sigma + i\omega) = \mathcal{F}\{f(t)e^{-\sigma t}\mathbf{1}_{t\ge 0}\}(\omega)$。由第 27 章傅里叶反演定理（27.17）：
> $$f(t)\,e^{-\sigma t} \;=\; \frac{1}{2\pi}\int_{-\infty}^{\infty} F(\sigma + i\omega)\,e^{i\omega t}\,d\omega \qquad (t > 0)$$
> 两边同乘 $e^{\sigma t}$ 并做复直线换元 $s = \sigma + i\omega$（$ds = i\,d\omega \implies d\omega = \frac{ds}{i}$），立得著名的 **Bromwich 反演公式**：
> $$f(t) \;=\; \mathcal{L}^{-1}\{F\}(t) \;=\; \frac{1}{2\pi i}\int_{\sigma - i\infty}^{\sigma + i\infty} F(s)\,e^{st}\,ds \tag{29.2}$$
> 在求解有理分式 $F(s) = \frac{B(s)}{A(s)}$ 的实战中，最简洁高效的反演法是**部分分式分解（Partial Fraction Decomposition）+ 查上表**（它与复分析中的留数求和完全等价！）。

---

### 4.2 单边拉普拉斯变换的核心性质（微分、卷积与初/终值定理）

下面逐条零跳步证明解微分方程最关键的五大性质：

1. **$s$-域频移与时域延迟**：
   - $\mathcal{L}\{e^{at}f(t)\}(s) = \int_{0^-}^\infty f(t)e^{-(s-a)t}\,dt = F(s - a)$（ROC 平移为 $\mathrm{Re}(s) > \sigma_0 + \mathrm{Re}(a)$）；
   - 对延迟 $t_0 > 0$ 与单位阶跃 $u(t - t_0) = \mathbf{1}_{t \ge t_0}$，换元 $\tau = t - t_0$ 得：
     $$\mathcal{L}\big\{f(t - t_0)\,u(t - t_0)\big\}(s) \;=\; \int_{t_0}^{\infty} f(t - t_0)\,e^{-st}\,dt \;=\; e^{-st_0}\int_0^{\infty} f(\tau)\,e^{-s\tau}\,d\tau \;=\; e^{-st_0}\,F(s)$$

2. **时域微分性质（自动吃进初值——解 ODE 的超级引擎！）**：
   设 $f$ 在 $[0, \infty)$ 连续、$f'$ 分片连续且二者均为指数阶 $\sigma_0$。当 $\mathrm{Re}(s) > \sigma_0$ 时直接施展分部积分（因 $|f(t)e^{-st}| \le M e^{-(\sigma-\sigma_0)t} \to 0$，无穷远端项归零！）：
   $$\mathcal{L}\{f'\}(s) \;=\; \int_{0^-}^{\infty} f'(t)\,e^{-st}\,dt \;=\; \Big[f(t)\,e^{-st}\Big]_{0^-}^{\infty} + s\int_{0^-}^{\infty} f(t)\,e^{-st}\,dt \;=\; s\,F(s) - f(0^-) \tag{29.3}$$
   对 $n$ 阶导数反复套用式（29.3）数学归纳（例如 $\mathcal{L}\{f''\} = s\mathcal{L}\{f'\} - f'(0^-) = s^2 F(s) - s f(0^-) - f'(0^-)$），立得一般通式：
   $$\mathcal{L}\{f^{(n)}\}(s) \;=\; s^n F(s) - s^{n-1}f(0^-) - s^{n-2}f'(0^-) - \cdots - f^{(n-1)}(0^-) \tag{29.4}$$

3. **时域积分性质与 $s$-域微分**：
   - 设 $g(t) := \int_0^t f(\tau)\,d\tau$，则 $g'(t) = f(t)$ 且 $g(0^-) = 0$。对 $g$ 套用式（29.3）得 $F(s) = s\,G(s) - 0 \implies \mathcal{L}\!\left\{\int_0^t f(\tau)\,d\tau\right\}(s) = \dfrac{F(s)}{s}$（$\mathrm{Re}(s) > \max(\sigma_0, 0)$）；
   - 在 $\mathrm{Re}(s) > \sigma_0$ 内，由 Ch 09 Leibniz 积分号下对 $s$ 求导 $n$ 次得 $\dfrac{d^n}{ds^n}F(s) = \int_{0^-}^\infty (-t)^n f(t)e^{-st}\,dt \implies \mathcal{L}\{t^n f(t)\}(s) = (-1)^n F^{(n)}(s)$！

4. **单边因果卷积定理（零跳步 Fubini 证明！）**：
   对因果函数 $f, g$（$t < 0$ 时为零），一般卷积 $\int_{-\infty}^\infty f(\tau)g(t-\tau)\,d\tau$ 的上下限自动截断为 $[0, t]$，定义**因果卷积**：
   $$(f * g)(t) \;:=\; \int_0^t f(\tau)\,g(t - \tau)\,d\tau \qquad (t \ge 0)$$
   若 $f, g$ 分别具有指数阶 $\sigma_f, \sigma_g$，则对一切 $\mathrm{Re}(s) > \max(\sigma_f, \sigma_g)$，在三角形区域 $\mathcal{D} = \{(\tau, t) : 0 \le \tau \le t < \infty\}$ 上绝对可积：
   $$\iint_{\mathcal{D}} |f(\tau)\,g(t-\tau)\,e^{-st}|\,d\tau\,dt \;=\; \int_0^\infty |f(\tau)|e^{-\sigma\tau}\left(\int_\tau^\infty |g(t-\tau)|e^{-\sigma(t-\tau)}\,dt\right)d\tau \;<\; \infty$$
   合法调用 Ch 21 **Fubini 换序**（先对 $t$ 从 $\tau$ 积到 $\infty$，再对 $\tau$ 从 $0$ 积到 $\infty$）并令 $u = t - \tau$：
   $$\mathcal{L}\{f * g\}(s) \;=\; \int_0^\infty f(\tau)\,e^{-s\tau}\left(\int_\tau^\infty g(t - \tau)\,e^{-s(t-\tau)}\,dt\right)d\tau \xlongequal{u = t - \tau} \left(\int_0^\infty f(\tau)e^{-s\tau}\,d\tau\right)\left(\int_0^\infty g(u)e^{-su}\,du\right) \;=\; F(s)\,G(s) \tag{29.5}$$

5. **初值定理（IVT）与终值定理（FVT）**：
   - **初值定理**：若 $f, f'$ 指数阶且 $f$ 在原点无 $\delta$ 脉冲，对式（29.3）令实数 $s \to +\infty$，由定理 29.1（2）知 $\lim_{s\to+\infty}\mathcal{L}\{f'\}(s) = 0$，立得：
     $$\lim_{t\to 0^+} f(t) \;=\; \lim_{s\to+\infty} s\,F(s) \tag{29.6}$$
   - **终值定理**：**假设极限 $\lim_{t\to+\infty} f(t)$ 存在且有限**（对于有理分式 $F(s)$，其充要条件是 **$s\,F(s)$ 的全部极点严格位于开左半平面 $\mathrm{Re}(p_k) < 0$**，即 $F(s)$ 至多在原点 $s=0$ 有一个单极点，其余极点全在严格左半平面！）。对式（29.3）令实数 $s \to 0^+$，左边 $\int_{0^-}^\infty f'(t)\,dt = \lim_{t\to\infty} f(t) - f(0^-)$，两边消去 $-f(0^-)$ 立得：
     $$\lim_{t\to+\infty} f(t) \;=\; \lim_{s\to 0^+} s\,F(s) \tag{29.7}$$

> ⚠️ **极高频易错陷阱：盲目套用终值定理的三大翻车现场！**
> 终值定理**绝不保证极限存在**——它只是“若极限存在，则必等于 $\lim_{s\to 0^+}sF(s)$”！
> - **反例 A（虚轴极点永续振荡）**：$f(t) = \sin t \implies F(s) = \frac{1}{s^2+1}$。$sF(s)$ 极点为 $\pm i$（不在严格左半平面！）。盲算 $\lim_{s\to 0}\frac{s}{s^2+1} = 0$，但 $\lim_{t\to\infty}\sin t$ 根本不存在！
> - **反例 B（右半平面极点爆炸）**：$f(t) = e^{t} \implies F(s) = \frac{1}{s-1}$。$sF(s)$ 极点为 $+1 > 0$！盲算 $\lim_{s\to 0}\frac{s}{s-1} = 0$，但真值狂飙至 $+\infty$！
> - **口诀**：**动笔算 $\lim_{s\to 0^+} sF(s)$ 之前，必须先验 $sF(s)$ 的全部极点是否严格落在左半平面！**

---

### 4.3 代数传递函数解 ODE 与极点位置-稳定性定理（闭环 Ch 25！）

考察一般 $n$ 阶常系数线性时不变（LTI）微分方程（$t \ge 0$）：
$$a_n y^{(n)} + a_{n-1} y^{(n-1)} + \cdots + a_1 y' + a_0 y \;=\; b_m x^{(m)} + \cdots + b_1 x' + b_0 x \qquad (a_n \neq 0,\; m \le n)$$
两边取单边拉普拉斯变换并套用式（29.4），立刻变为纯代数方程：
$$A(s)\,Y(s) - P_{\mathrm{ic}}(s) \;=\; B(s)\,X(s) \;\implies\; Y(s) \;=\; \underbrace{\frac{B(s)}{A(s)}}_{=:\,H(s)}\,X(s) \;+\; \frac{P_{\mathrm{ic}}(s)}{A(s)} \tag{29.8}$$
其中 $A(s) = \sum_{k=0}^n a_k s^k$ 为特征多项式，$P_{\mathrm{ic}}(s)$ 完全由初始条件 $y(0^-),\dots,y^{(n-1)}(0^-)$ 决定；而 **$H(s) := \dfrac{B(s)}{A(s)}$** 称为系统的**传递函数（Transfer Function）**！当所有初值为零时，$Y(s) = H(s)X(s)$；由卷积定理（29.5），对应的时域输入-输出关系就是 $y(t) = (h * x)(t)$，其中 $h(t) = \mathcal{L}^{-1}\{H\}(t)$ 是系统对 $\delta(t)$ 的**脉冲响应（Impulse Response）**！
约去公因子后，分母 $A(s) = 0$ 的根称为 $H(s)$ 的**极点（Poles）**，分子 $B(s) = 0$ 的根称为**零点（Zeros）**。

---

**定理 29.2（因果连续系统 BIBO 稳定性的左半平面充要判据）**
称一个因果 LTI 系统是 **BIBO 稳定（Bounded-Input Bounded-Output Stable）**的，若对任意有界输入 $\sup_{t\ge 0}|x(t)| \le M_x < \infty$，其零初始状态输出 $y(t) = \int_0^t h(\tau)x(t-\tau)\,d\tau$ 必有界（$\sup_{t\ge 0}|y(t)| \le M_y < \infty$）。对于有理真分式传递函数 $H(s) = \frac{B(s)}{A(s)}$（已约公因式，$\deg B \le \deg A$），下列四个命题**严格等价**：
1. 系统 **BIBO 稳定**；
2. 脉冲响应绝对可积：**$h \in L^1([0, \infty))$**（即 $\int_0^\infty |h(\tau)|\,d\tau < \infty$）；
3. $H(s)$ 的收敛域 ROC **包含整个虚轴** $\mathrm{Re}(s) = 0$（从而频率响应 $H(i\omega)$ 良定义！）；
4. $H(s)$ 的**全部极点 $p_1, \dots, p_n$ 严格位于开左半复平面**：$\mathbf{\mathrm{Re}(p_k) < 0}$！

**【无跳步证明】**
- **$(2) \implies (1)$**：若 $\|h\|_1 = \int_0^\infty |h(\tau)|\,d\tau < \infty$，则对任意有界输入 $|x| \le M_x$：
  $$|y(t)| \;=\; \left|\int_0^t h(\tau)\,x(t-\tau)\,d\tau\right| \;\le\; M_x\int_0^t |h(\tau)|\,d\tau \;\le\; M_x\,\|h\|_1 \;<\; \infty$$
  故系统 BIBO 稳定！
- **$(1) \implies (2)$（逆否反证构造最坏测试输入！）**：若 $\int_0^\infty |h(\tau)|\,d\tau = +\infty$，任给大数 $K > 0$，必存在时刻 $T > 0$ 使 $\int_0^T |h(\tau)|\,d\tau > K$。构造有界输入（$|x_T(t)| \le 1$）：
  $$x_T(t) \;:=\; \begin{cases} \dfrac{\overline{h(T - t)}}{|h(T - t)|}, & 0 \le t \le T \text{ 且 } h(T - t) \neq 0 \\ 0, & \text{其他} \end{cases}$$
  计算时刻 $T$ 的输出：$y(T) = \int_0^T h(\tau)\,x_T(T - \tau)\,d\tau = \int_0^T |h(\tau)|\,d\tau > K$！因 $K$ 任意大，有界输入无法产生一致有界输出，系统非 BIBO 稳定！
- **$(4) \iff (2) \iff (3)$**：将真分式 $H(s)$ 做部分分式展开（含常数项 $d_0\delta(t)$ 当 $\deg B = \deg A$），其逆变换 $h(t)$ 为有限个模态 $c_{kj}\,t^{j-1}e^{p_k t}$ 的线性组合（$j \ge 1$ 为重数）。
  - 若所有 $\mathrm{Re}(p_k) < 0$，记 $\alpha := \min_k |\mathrm{Re}(p_k)| > 0$，指数衰减 $e^{-\alpha t}$ 碾压任何多项式 $t^{j-1}$，立得 $h \in L^1([0, \infty))$，且 ROC $\mathrm{Re}(s) > -\alpha$ 严格包含虚轴 $\mathrm{Re}(s) = 0$！
  - 反之，若存在某个极点 $\mathrm{Re}(p_k) \ge 0$（哪怕是虚轴单极点 $p = i\omega_0$，对应不衰减正弦波 $\cos(\omega_0 t)$，其 $\int_0^\infty |\cos(\omega_0 t)|\,dt = +\infty$！），则 $h \notin L^1([0, \infty))$ 且最大极点实部 $\sigma_0 \ge 0$ 使开右半平面 ROC $\mathrm{Re}(s) > \sigma_0$ 不含虚轴！证毕！$\blacksquare$

> 💡 **跨章大闭环（直接连通 Ch 25 矩阵指数与 Hurwitz 判据！）**
> 对第 25 章的一阶线性向量动力系统 $\dot{\mathbf{x}}(t) = \mathbf{A}\mathbf{x}(t) + \mathbf{b}(t),\; \mathbf{x}(0^-) = \mathbf{x}_0$ 两边逐分量取单边拉普拉斯变换：
> $$s\,\mathbf{X}(s) - \mathbf{x}_0 \;=\; \mathbf{A}\mathbf{X}(s) + \mathbf{B}(s) \;\implies\; \mathbf{X}(s) \;=\; (s\mathbf{I}_n - \mathbf{A})^{-1}\mathbf{x}_0 + (s\mathbf{I}_n - \mathbf{A})^{-1}\mathbf{B}(s)$$
> 与第 25 章 Duhamel 公式 $\mathbf{x}(t) = e^{t\mathbf{A}}\mathbf{x}_0 + (e^{t\mathbf{A}} * \mathbf{b})(t)$ 一对照，立刻读出**矩阵预解公式（Resolvent Formula）**：
> $$\mathcal{L}\big\{e^{t\mathbf{A}}\big\}(s) \;=\; (s\mathbf{I}_n - \mathbf{A})^{-1} \;=\; \frac{\mathrm{adj}(s\mathbf{I}_n - \mathbf{A})}{\det(s\mathbf{I}_n - \mathbf{A})} \tag{29.9}$$
> 分母 $\det(s\mathbf{I}_n - \mathbf{A}) = 0$ 的根分毫不差就是矩阵 $\mathbf{A}$ 的特征值！因此拉普拉斯极点左半平面条件 $\mathrm{Re}(p_k) < 0$ 与第 25 章定理 25.2 的 **Hurwitz 渐近稳定判据**完全是同一个数学真理的两种表达！

---

### 4.4 离散序列的 Z 变换、收敛环域（ROC）与核心性质

现在把时间轴从连续的 $t \in \mathbb{R}$ 切换成离散整数步 $n \in \mathbb{Z}$，把积分换成级数，把 $e^{-st}$ 换成 $z^{-n}$！

**定义 29.2（双边与单边 Z 变换）**
设离散复序列 $x : \mathbb{Z} \to \mathbb{C}$：
1. **双边 Z 变换（Bilateral Z-Transform）**：
   $$X(z) \;=\; \mathcal{Z}\{x\}(z) \;:=\; \sum_{n=-\infty}^{\infty} x[n]\,z^{-n} \qquad (z \in \mathbb{C}) \tag{29.10}$$
2. **单边 Z 变换（Unilateral Z-Transform，专解 $n \ge 0$ 因果初值差分方程）**：
   $$X_+(z) \;=\; \mathcal{Z}_+\{x\}(z) \;:=\; \sum_{n=0}^{\infty} x[n]\,z^{-n} \tag{29.11}$$
使级数绝对收敛的复数 $z$ 的集合称为 **Z 变换收敛域（ROC）**。

#### 为什么 Z 变换的 ROC 必然是复平面上的圆环 $R_+ < |z| < R_-$？（调用 Ch 05 Cauchy-Hadamard！）
把双边级数（29.10）拆成非负部分与负部分：
$$X(z) \;=\; \underbrace{\sum_{n=0}^{\infty} x[n]\,(z^{-1})^n}_{\text{关于 } w = z^{-1} \text{ 的幂级数}} \;+\; \underbrace{\sum_{m=1}^{\infty} x[-m]\,z^m}_{\text{关于 } z \text{ 的幂级数}}$$
由第 05 章 **Cauchy-Hadamard 幂级数收敛半径定理**：
- 第一项在 $|z^{-1}| < 1/R_+ \iff \mathbf{|z| > R_+}$ 绝对收敛（其中 $R_+ = \limsup_{n\to\infty}|x[n]|^{1/n}$，称为某圆的**外部**）；
- 第二项在 $\mathbf{|z| < R_-}$ 绝对收敛（其中 $R_- = 1/\limsup_{m\to\infty}|x[-m]|^{1/m}$，称为某圆的**内部**）；
- 二者同时收敛当且仅当 $R_+ < R_-$，其交集正是**以原点为中心的开圆环 $R_+ < |z| < R_-$**！特别地：
  - **纯因果序列**（$x[n] = 0,\; \forall\,n < 0$）：无第二项，ROC 为圆外 $|z| > R_+$；
  - **纯反因果序列**（$x[n] = 0,\; \forall\,n \ge 0$）：无第一项，ROC 为圆内 $|z| < R_-$；
  - **有限长序列**：全平面 $\mathbb{C}$ 除去可能的 $z=0$ 或 $z=\infty$。

> ⚠️ **必考经典警示：同一代数分式 + 不同 ROC = 截然不同的序列！**
> 对比以下两条序列的双边 Z 变换（记离散单位阶跃 $u[n] := \mathbf{1}_{n \ge 0}$）：
> 1. **因果指数序列** $x_1[n] = a^n\,u[n]$（$a \neq 0$）：
>    $$X_1(z) \;=\; \sum_{n=0}^{\infty} a^n z^{-n} \;=\; \sum_{n=0}^{\infty} (a z^{-1})^n \;=\; \frac{1}{1 - a z^{-1}} \;=\; \frac{z}{z - a}, \qquad \text{ROC: } \mathbf{|z| > |a|}$$
> 2. **反因果指数序列** $x_2[n] = -a^n\,u[-n - 1]$（仅在 $n = -1, -2, -3, \dots$ 非零！令 $m = -n \ge 1$）：
>    $$X_2(z) \;=\; -\sum_{m=1}^{\infty} a^{-m} z^m \;=\; -\frac{a^{-1}z}{1 - a^{-1}z} \;=\; \frac{z}{z - a}, \qquad \text{ROC: } \mathbf{|z| < |a|}$$
> **睁大眼睛看**：$X_1(z)$ 与 $X_2(z)$ 的代数表达式分毫不差都是 $\dfrac{z}{z - a}$！离开 ROC，你根本无法判断它到底是向右走还是向左走！

---

#### 常用单边 Z 变换对与核心运算性质（零跳步推导）

| 因果离散序列 $x[n]\;(n \ge 0)$ | Z 变换 $X(z)$ | 收敛域（ROC） |
| :--- | :---: | :---: |
| $\delta[n]$（单位脉冲：$n=0$ 为 $1$，余为 $0$） | $1$ | 全平面 $\mathbb{C}$ |
| $u[n] = 1$（单位阶跃） | $\dfrac{1}{1 - z^{-1}} = \dfrac{z}{z - 1}$ | $|z| > 1$ |
| $a^n\,u[n]$ | $\dfrac{1}{1 - a z^{-1}} = \dfrac{z}{z - a}$ | $|z| > |a|$ |
| $n\,a^n\,u[n]$ | $\dfrac{a z^{-1}}{(1 - a z^{-1})^2} = \dfrac{a z}{(z - a)^2}$ | $|z| > |a|$ |
| $(n + 1)\,a^n\,u[n]$ | $\dfrac{1}{(1 - a z^{-1})^2} = \dfrac{z^2}{(z - a)^2}$ | $|z| > |a|$ |
| $r^n\cos(\omega_0 n)\,u[n]$ | $\dfrac{1 - r\cos(\omega_0)\,z^{-1}}{1 - 2r\cos(\omega_0)\,z^{-1} + r^2 z^{-2}}$ | $|z| > r$ |
| $r^n\sin(\omega_0 n)\,u[n]$ | $\dfrac{r\sin(\omega_0)\,z^{-1}}{1 - 2r\cos(\omega_0)\,z^{-1} + r^2 z^{-2}}$ | $|z| > r$ |

**单边 Z 变换的四大黄金性质（全部零跳步证明！）**：
1. **单边右移（延迟）吃初值**：计算 $\mathcal{Z}_+\{x[n - 1]\}(z)$，令 $m = n - 1$：
   $$\mathcal{Z}_+\{x[n - 1]\}(z) \;=\; \sum_{n=0}^{\infty} x[n - 1]\,z^{-n} \;=\; x[-1]\cdot z^0 + \sum_{m=0}^{\infty} x[m]\,z^{-(m+1)} \;=\; z^{-1}X_+(z) + x[-1] \tag{29.12}$$
   同理推得一般延迟 $k$ 步：
   $$\mathcal{Z}_+\{x[n - k]\}(z) \;=\; z^{-k}X_+(z) + z^{-(k-1)}x[-1] + \cdots + z^{-1}x[-k+1] + x[-k]$$
   而**单边左移（前移）**同样一步推出：
   $$\mathcal{Z}_+\{x[n + 1]\}(z) \;=\; \sum_{n=0}^{\infty} x[n+1]z^{-n} \;=\; z\sum_{m=1}^{\infty} x[m]z^{-m} \;=\; z\,X_+(z) - z\,x[0] \tag{29.13}$$
   $$\mathcal{Z}_+\{x[n + 2]\}(z) \;=\; z^2 X_+(z) - z^2 x[0] - z\,x[1]$$
   （对比单边拉普拉斯的式 29.3–29.4，结构如出一辙！）
2. **$z$-域半径缩放**：$\mathcal{Z}\{a^n x[n]\}(z) = \sum x[n](z/a)^{-n} = X(z / a)$（ROC 按 $|a|$ 倍缩放）；
3. **$z$-域微分**：在收敛圆环内幂级数逐项求导得 $\dfrac{d}{dz}X(z) = \sum (-n)x[n]z^{-n-1} \implies \mathcal{Z}\{n\,x[n]\}(z) = -z\,\dfrac{d}{dz}X(z)$！（由它一行就能从 $\frac{z}{z-a}$ 推出表中的 $n a^n \leftrightarrow \frac{az}{(z-a)^2}$！）
4. **离散因果卷积定理**：对因果序列 $(x * h)[n] = \sum_{k=0}^n x[k]\,h[n-k]$，在公共 ROC 内绝对可和，交换求和次序并令 $m = n - k$：
   $$\mathcal{Z}_+\{x * h\}(z) \;=\; \sum_{n=0}^{\infty}\sum_{k=0}^{n} x[k]\,h[n-k]\,z^{-n} \;=\; \sum_{k=0}^{\infty} x[k]\,z^{-k}\sum_{m=0}^{\infty} h[m]\,z^{-m} \;=\; X_+(z)\,H_+(z) \tag{29.14}$$

---

### 4.5 单位圆稳定性判据与连续-离散全景对照

**定理 29.3（离散因果 LTI 系统 BIBO 稳定性的单位圆充要判据）**
对于有理传递函数 $H(z) = \dfrac{B(z)}{A(z)}$（已约公因式，$\deg B \le \deg A$）的离散因果系统，下列四个命题**严格等价**：
1. 系统 **BIBO 稳定**（任意有界输入 $|x[n]| \le M_x$ 产生有界输出 $|y[n]| \le M_y$）；
2. 脉冲响应绝对可和：**$h \in \ell^1(\mathbb{N})$**（即 $\sum_{n=0}^\infty |h[n]| < \infty$）；
3. $H(z)$ 的收敛域 ROC **包含单位圆周 $|z| = 1$**（从而离散频率响应 $H(e^{i\omega})$ 即 DTFT 良定义！）；
4. $H(z)$ 的**全部极点 $p_1, \dots, p_n$ 严格位于开单位圆内部**：$\mathbf{|p_k| < 1}$！

**【证明要点（与定理 29.2 完全平行）】**
- $(2) \iff (1)$：充分性 $|y[n]| \le M_x\sum_{k=0}^n |h[k]| \le M_x\|h\|_1$；必要性在 $\|h\|_1 = \infty$ 时同样取有界反相输入 $x_N[k] = \overline{h[N-k]}/|h[N-k]|$ 使 $y[N] = \sum_{k=0}^N |h[k]| \to \infty$！
- $(4) \iff (2) \iff (3)$：将 $H(z)$ 按 $z^{-1}$ 做部分分式展开，每一项对应模态 $\binom{n+j-1}{j-1} p_k^n u[n]$。当且仅当全部极点模长 $|p_k| < 1$ 时，几何衰减 $|p_k|^n$ 压制任何多项式 $n^{j-1}$，从而 $\sum_{n=0}^\infty |h[n]| < \infty$ 且因果 ROC $|z| > \max_k |p_k|$ 严格包入单位圆 $|z| = 1$！$\blacksquare$
（再次完美闭环第 15 章谱半径收敛定理 $\mathbf{A}^n \to \mathbf{O} \iff \rho(\mathbf{A}) < 1$！）

---

#### 连续拉普拉斯变换 $\longleftrightarrow$ 离散 Z 变换终极对照表（借 $z = e^{sT}$ 一网打尽！）

| 维度 | 连续时间：拉普拉斯变换 $\mathcal{L}$ | 离散时间：Z 变换 $\mathcal{Z}$ | 共形映射桥梁 $z = e^{sT}$ |
| :--- | :---: | :---: | :---: |
| **基本基元** | $e^{st} = e^{\sigma t}e^{i\omega t}$ | $z^n = r^n e^{i\omega n}$ | $r = e^{\sigma T},\; \omega_{\text{d}} = \omega T$ |
| **傅里叶切片** | 纯虚轴 $\mathrm{Re}(s) = 0$（连续 FT） | 单位圆周 $|z| = 1$（DTFT） | $\sigma = 0 \mapsto |z| = 1$ |
| **因果 ROC 形态** | 开右半平面 $\mathrm{Re}(s) > \sigma_0$ | 开圆外部 $|z| > R_+$ | 右半平面 $\mapsto$ 圆外 |
| **核心算子代数化** | 微分 $\frac{d}{dt} \leftrightarrow \times\,s$ | 延迟 $n-1 \leftrightarrow \times\,z^{-1}$（前移 $\times\,z$） | 微分方程 $\leftrightarrow$ 差分方程 |
| **因果卷积定理** | $\mathcal{L}\{f * g\} = F(s)G(s)$ | $\mathcal{Z}_+\{x * h\} = X_+(z)H_+(z)$ | 卷积皆化作乘法 |
| **因果 BIBO 稳定** | 极点全在**左半平面 $\mathrm{Re}(p_k) < 0$** | 极点全在**单位圆内 $|p_k| < 1$** | $\sigma < 0 \iff |z| < 1$ |

---

## 5. 经典手算例题精讲（Worked Examples）

### 例题 29.1（用拉普拉斯变换零跳步求解带非零初值的二阶欠阻尼 ODE！）
求解二阶常系数非齐次线性初值问题：
$$y''(t) + 2y'(t) + 5y(t) \;=\; 10\,e^{-t} \quad (t \ge 0), \qquad y(0^-) = 1, \quad y'(0^-) = 3$$

**【完整手算解答】**
1. **两边取单边拉普拉斯变换（自动吃进初值！）**：应用式（29.3）–（29.4）与 $\mathcal{L}\{e^{-t}\} = \frac{1}{s+1}$：
   $$\big(s^2 Y(s) - s\cdot 1 - 3\big) + 2\big(s Y(s) - 1\big) + 5 Y(s) \;=\; \frac{10}{s + 1}$$
   合并同类项：
   $$(s^2 + 2s + 5)\,Y(s) \;=\; s + 5 + \frac{10}{s + 1} \;=\; \frac{(s + 5)(s + 1) + 10}{s + 1} \;=\; \frac{s^2 + 6s + 15}{s + 1}$$
   因 $s^2 + 2s + 5 = (s + 1)^2 + 2^2$，立得代数精确解：
   $$Y(s) \;=\; \frac{s^2 + 6s + 15}{(s + 1)\big((s + 1)^2 + 4\big)}$$
   （一眼体检极点：$s = -1$ 与 $s = -1 \pm 2i$ 全部严格位于左半平面，稳态极限 $\lim_{t\to\infty} y(t) = 0$！）
2. **部分分式精准分解**：设
   $$\frac{s^2 + 6s + 15}{(s + 1)\big((s + 1)^2 + 4\big)} \;=\; \frac{A}{s + 1} + \frac{B(s + 1) + 2C}{(s + 1)^2 + 2^2}$$
   - **求 $A$（盖住法 / 留数法）**：两边同乘 $(s + 1)$ 并令 $s = -1$：
     $$A \;=\; \left.\frac{s^2 + 6s + 15}{(s + 1)^2 + 4}\right|_{s = -1} \;=\; \frac{1 - 6 + 15}{0 + 4} \;=\; \frac{10}{4} \;=\; \frac{5}{2}$$
   - **求 $B, C$（通分对比分子！）**：$A(s^2 + 2s + 5) + (s + 1)\big(B(s + 1) + 2C\big) = s^2 + 6s + 15$。把 $A = \frac{5}{2}$ 移到右端：
     $$(s + 1)\big(B(s + 1) + 2C\big) \;=\; (s^2 + 6s + 15) - \frac{5}{2}(s^2 + 2s + 5) \;=\; -\frac{3}{2}s^2 + s + \frac{5}{2} \;=\; (s + 1)\left(-\frac{3}{2}s + \frac{5}{2}\right)$$
     两边约去 $(s + 1)$，再把 $-\frac{3}{2}s + \frac{5}{2}$ 改写为以 $(s + 1)$ 为中心：
     $$-\frac{3}{2}s + \frac{5}{2} \;=\; -\frac{3}{2}(s + 1) + 4 \;=\; -\frac{3}{2}(s + 1) + 2\cdot 2 \;\implies\; B = -\frac{3}{2},\quad C = 2$$
3. **查表逐项反演**：
   $$Y(s) \;=\; \frac{5}{2}\cdot\frac{1}{s + 1} - \frac{3}{2}\cdot\frac{s + 1}{(s + 1)^2 + 2^2} + 2\cdot\frac{2}{(s + 1)^2 + 2^2}$$
   $$\implies\; y(t) \;=\; \frac{5}{2}\,e^{-t} - \frac{3}{2}\,e^{-t}\cos(2t) + 2\,e^{-t}\sin(2t) \qquad (t \ge 0)$$
4. **快速自检初值**：$y(0) = \frac{5}{2} - \frac{3}{2} + 0 = 1$；$y'(0) = -\frac{5}{2} + \frac{3}{2} + 2\cdot 2 = 3$，分毫不差！$\blacksquare$

---

### 例题 29.2（同一 Z 变换代数式在三大 ROC 下的不同时域真身！）
给定双边 Z 变换有理表达式 $X(z) = \dfrac{z}{(z - \frac{1}{2})(z - 2)}$（极点位于 $p_1 = \frac{1}{2}$ 与 $p_2 = 2$）。写出它的全部 3 个合法 ROC，并分别零跳步求出对应的时域序列！

**【完整手算解答】**
1. **先按 $z^{-1}$ 做标准部分分式分解**：令 $\frac{X(z)}{z} = \frac{1}{(z - 1/2)(z - 2)} = \frac{2/3}{z - 2} - \frac{2/3}{z - 1/2}$，两边乘回 $z$ 并同除以 $z$ 写成 $z^{-1}$ 形式：
   $$X(z) \;=\; \frac{2}{3}\cdot\frac{1}{1 - 2z^{-1}} \;-\; \frac{2}{3}\cdot\frac{1}{1 - \frac{1}{2}z^{-1}}$$
2. **两个极点半径 $|p_1| = \frac{1}{2}$ 与 $|p_2| = 2$ 将复平面划分为 3 个不含极点的合法环域**：
   - **情形 1（因果区 ROC 1：$|z| > 2$）**：两项均满足 $|z| > |p_k|$，**全部向右按因果序列展开**：
     $$x_1[n] \;=\; \frac{2}{3}\left[2^n - \left(\frac{1}{2}\right)^n\right]u[n]$$
     （因果，但因 ROC 不含单位圆 $|z| = 1$，$2^n \to \infty$ **不稳定爆炸**！）
   - **情形 2（稳定圆环 ROC 2：$\frac{1}{2} < |z| < 2$）**：这是**唯一包含单位圆 $|z| = 1$** 的 ROC！其中极点 $p_1 = \frac{1}{2}$ 在圆环内侧（$|z| > \frac{1}{2} \implies$ 因果右展），极点 $p_2 = 2$ 在圆环外侧（$|z| < 2 \implies$ 反因果左展，注意自带负号 $-\left(2^n u[-n-1]\right)$！）：
     $$x_2[n] \;=\; -\frac{2}{3}\cdot 2^n\,u[-n - 1] \;-\; \frac{2}{3}\left(\frac{1}{2}\right)^n u[n]$$
     （检查衰减：$n \to +\infty$ 时 $(\frac{1}{2})^n \to 0$；$n \to -\infty$ 时 $2^n \to 0$！它是**双边绝对可和稳定但非因果**的序列！）
   - **情形 3（反因果区 ROC 3：$|z| < \frac{1}{2}$）**：两项均满足 $|z| < |p_k|$，**全部向左按反因果序列展开**：
     $$x_3[n] \;=\; \frac{2}{3}\left[\left(\frac{1}{2}\right)^n - 2^n\right]u[-n - 1]$$
     （当 $n \to -\infty$ 时 $(\frac{1}{2})^n = 2^{|n|} \to +\infty$，同样不稳定！）$\blacksquare$

---

### 例题 29.3（单边 Z 变换秒杀线性差分方程：Fibonacci 通项 & 单位圆内阻尼振荡！）
用单边 Z 变换分别求解以下两条经典二阶离散差分方程（$n \ge 0$）：
1. **Fibonacci 递推**：$y[n + 2] - y[n + 1] - y[n] = 0$，初值 $y[0] = 0,\; y[1] = 1$；
2. **阻尼离散滤波器脉冲响应**：$y[n] - y[n - 1] + \dfrac{1}{2}y[n - 2] = \delta[n]$，零初值 $y[-1] = y[-2] = 0$。

**【完整手算解答】**
1. **Fibonacci 通项（跨章秒杀 Ch 03！）**：
   对 $y[n+2] - y[n+1] - y[n] = 0$ 两边取单边 Z 变换，套用前移性质（29.13）：
   $$\big(z^2 Y_+(z) - z^2 y[0] - z y[1]\big) - \big(z Y_+(z) - z y[0]\big) - Y_+(z) \;=\; 0$$
   代入 $y[0] = 0,\; y[1] = 1$ 得 $(z^2 - z - 1)Y_+(z) = z \implies Y_+(z) = \dfrac{z}{z^2 - z - 1}$。
   记黄金比例两根 $\varphi = \frac{1 + \sqrt{5}}{2},\; \psi = \frac{1 - \sqrt{5}}{2}$（满足 $\varphi - \psi = \sqrt{5}$），部分分式分解：
   $$Y_+(z) \;=\; \frac{z}{(z - \varphi)(z - \psi)} \;=\; \frac{1}{\sqrt{5}}\left(\frac{z}{z - \varphi} - \frac{z}{z - \psi}\right) \qquad (|z| > \varphi)$$
   查表反演立得 Binet 精确通项：
   $$y[n] \;=\; \frac{1}{\sqrt{5}}\left[\left(\frac{1 + \sqrt{5}}{2}\right)^n - \left(\frac{1 - \sqrt{5}}{2}\right)^n\right] \qquad (n \ge 0)$$
2. **阻尼离散系统 $y[n] - y[n-1] + \frac{1}{2}y[n-2] = \delta[n]$**：
   两边取单边 Z 变换，零初值下由右移性质（29.12）得：
   $$\left(1 - z^{-1} + \frac{1}{2}z^{-2}\right)Y_+(z) \;=\; 1 \;\implies\; Y_+(z) \;=\; \frac{1}{1 - z^{-1} + \frac{1}{2}z^{-2}}$$
   检查极点：$z^2 - z + \frac{1}{2} = 0 \implies z_{1,2} = \dfrac{1 \pm i}{2} = \dfrac{1}{\sqrt{2}}\,e^{\pm i\pi/4}$！极点模长 $r = \dfrac{1}{\sqrt{2}} \approx 0.7071 < 1$，严格落在**单位圆内部**，故系统 **BIBO 稳定**！
   对照标准余弦/正弦 Z 变换表（此处 $r = \frac{1}{\sqrt{2}},\; \omega_0 = \frac{\pi}{4}$，恰好满足 $2r\cos\omega_0 = 2\cdot\frac{1}{\sqrt{2}}\cdot\frac{\sqrt{2}}{2} = 1$ 与 $r^2 = \frac{1}{2}$！）：
   $$Y_+(z) \;=\; \frac{\left(1 - \frac{1}{2}z^{-1}\right) + \left(\frac{1}{2}z^{-1}\right)}{1 - z^{-1} + \frac{1}{2}z^{-2}} \;=\; \frac{1 - r\cos(\frac{\pi}{4})z^{-1}}{1 - 2r\cos(\frac{\pi}{4})z^{-1} + r^2 z^{-2}} + \frac{r\sin(\frac{\pi}{4})z^{-1}}{1 - 2r\cos(\frac{\pi}{4})z^{-1} + r^2 z^{-2}}$$
   直接查表反演得精确闭式解：
   $$y[n] \;=\; \left(\frac{1}{\sqrt{2}}\right)^n\left(\cos\frac{n\pi}{4} + \sin\frac{n\pi}{4}\right) \;=\; \sqrt{2}\left(\frac{1}{\sqrt{2}}\right)^n\cos\!\left(\frac{n\pi}{4} - \frac{\pi}{4}\right) \qquad (n \ge 0) \quad \blacksquare$$

---

## 6. Python 可视化与数值/符号验证（Code & Visualization）

我们编写并运行了完整脚本 [`scripts/ch29_laplace_and_z_transform.py`](../scripts/ch29_laplace_and_z_transform.py)，在 `mathexpert` 环境中通过 **SymPy**、**SciPy** 与 **NumPy** 完成了 6 项全量校验：
- **例题 29.1 ODE 解析解**：SymPy 验证 ODE 残差与 $Y(s)$ 符号差全为严格 `0`，`solve_ivp` 数值验算最大误差仅 `4.3e-11`；
- **练习 3 Volterra 积分-微分方程**与**练习 4 矩阵预解公式 $\mathcal{L}\{e^{t\mathbf{A}}\} = (s\mathbf{I}-\mathbf{A})^{-1}$**：SymPy 符号差全部严格为 `0`；
- **例题 29.3 与练习 5 离散差分方程**：Z 变换闭式与逐步递推对比误差分别为 `1.71e-13`、`1.11e-16` 与 `0.00e+00`！

![拉普拉斯变换：s-平面极点稳定性、ODE 代数求解与 z=exp(sT) 共形桥梁](../assets/ch29_laplace_splane_and_responses.png)

> **图 29.1 读图要点**：
> - **(a)–(b)** 五组同色极点与时域脉冲响应精准一一对应：左半平面（绿/蓝）衰减归零、虚轴（橙）等幅永续振荡、右半平面（紫/红）失控爆炸；
> - **(c)** 例题 29.1 拉普拉斯解析解（蓝线）与 `solve_ivp` 数值积分（红点）严丝合缝重合至 $10^{-11}$，清晰呈现初始斜率 $y'(0)=3$ 与左半平面全极点决定的稳态衰减；
> - **(d)** 共形映射 $z = e^{sT}$ 把无限宽左半 $s$-平面垂线 $\sigma < 0$ 优雅卷入单位圆内部同心圆，把虚轴 $\sigma = 0$ 精准贴合在单位圆周 $|z| = 1$！

![Z 变换：单位圆稳定性全景、ROC 唯一性环域与线性差分方程求解](../assets/ch29_zplane_roc_and_responses.png)

> **图 29.2 读图要点**：
> - **(a)–(b)** 单位圆内极点全部衰减（正实极点单调衰减、负实极点 $-0.8$ 呈现正负锯齿交替衰减、圆内共轭对阻尼振荡），单位圆周等幅振荡，单位圆外增幅爆炸；
> - **(c)** 例题 29.2 直观展示同一代数式 $X(z)$ 的三大 ROC 环域——唯有中间绿环 $0.5 < |z| < 2$ 包入单位圆 $|z| = 1$ 对应双边稳定序列；
> - **(d)** 例题 29.3(b) 阻尼差分方程递推值与 Z 变换解析解精准重合（误差 $<10^{-15}$），振幅严格受控于包络线 $\pm\sqrt{2}(1/\sqrt{2})^n$！

### 完整可独立运行的 Python 验证与绘图代码

```python
"""
第 29 章配套脚本：拉普拉斯变换 s-平面极点与时域响应对应、例题 29.1 二阶 ODE 精确解校验、
连续-离散共形映射 z = exp(sT)、Z 变换单位圆极点与离散响应、例题 29.2 三大 ROC 环域，
以及例题 29.3 二阶差分方程解析解 vs 递推模拟与 SymPy 全量符号核验。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from scipy import integrate
import sympy as sp

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
S_T_MAX = 5.5       # 图 1(b) 连续响应时间上限
Z_N_MAX = 18        # 图 2(b), (d) 离散响应最大步数
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """用 SymPy、SciPy 和 NumPy 全面验证本章例题与练习公式。"""
    print("=" * 88)
    print("第 29 章拉普拉斯变换与 Z 变换：SymPy 符号与数值精度全量校验")
    print("=" * 88)

    s_c = sp.symbols("s_c")
    t_pos = sp.symbols("t_pos", positive=True)

    # 1. 例题 29.1：y'' + 2y' + 5y = 10 exp(-t), y(0)=1, y'(0)=3
    y_ex1 = (
        sp.Rational(5, 2) * sp.exp(-t_pos)
        - sp.Rational(3, 2) * sp.exp(-t_pos) * sp.cos(2 * t_pos)
        + 2 * sp.exp(-t_pos) * sp.sin(2 * t_pos)
    )
    ode_res = sp.simplify(sp.diff(y_ex1, t_pos, 2) + 2 * sp.diff(y_ex1, t_pos) + 5 * y_ex1 - 10 * sp.exp(-t_pos))
    Y_sym = sp.laplace_transform(y_ex1, t_pos, s_c, noconds=True)
    Y_expected = (s_c**2 + 6 * s_c + 15) / ((s_c + 1) * ((s_c + 1) ** 2 + 4))
    print(f"[1] 例题 29.1: ODE 残差 = {ode_res}, y(0) = {y_ex1.subs(t_pos, 0)}, y'(0) = {sp.diff(y_ex1, t_pos).subs(t_pos, 0)}, Y(s) 差 = {sp.simplify(Y_sym - Y_expected)}")

    # 2. 练习 3：Volterra 积分-微分方程校验
    w7 = sp.sqrt(7) / 2
    y_vol = sp.Rational(1, 2) + sp.exp(-t_pos / 2) * (
        -sp.Rational(1, 2) * sp.cos(w7 * t_pos) + sp.Rational(3, 2) / sp.sqrt(7) * sp.sin(w7 * t_pos)
    )
    Y_vol_sym = sp.laplace_transform(y_vol, t_pos, s_c, noconds=True)
    print(f"[2] 练习 3 Volterra Y(s) 差 = {sp.simplify(Y_vol_sym - (s_c + 1) / (s_c * (s_c**2 + s_c + 2)))}")

    # 3. 练习 4：矩阵预解公式 L{exp(tA)} = (sI - A)^{-1}（式 29.9）
    A_mat = sp.Matrix([[0, 1], [-2, -3]])
    resolvent = sp.simplify((s_c * sp.eye(2) - A_mat).inv())
    L_exp_tA = sp.simplify(sp.exp(t_pos * A_mat)).applyfunc(lambda e: sp.laplace_transform(e, t_pos, s_c, noconds=True))
    print(f"[3] 练习 4 L{{exp(tA)}} - (sI - A)^(-1) = {sp.simplify(L_exp_tA - resolvent).tolist()}")

    # 4. 例题 29.3(b) 阻尼离散差分方程解析 vs 递推
    N_check = 25
    y_rec = np.zeros(N_check)
    for n in range(N_check):
        y_rec[n] = (1.0 if n == 0 else 0.0) + (y_rec[n - 1] if n >= 1 else 0.0) - 0.5 * (y_rec[n - 2] if n >= 2 else 0.0)
    n_idx = np.arange(N_check)
    y_closed = (1.0 / np.sqrt(2.0)) ** n_idx * (np.cos(n_idx * np.pi / 4.0) + np.sin(n_idx * np.pi / 4.0))
    print(f"[4] 例题 29.3(b) 离散解析 vs 递推误差 = {np.max(np.abs(y_rec - y_closed)):.2e}")
    print("=" * 88)


def plot_laplace_splane_and_responses() -> None:
    """绘制图 1：s-平面极点分区、5 类时域响应、例题 29.1 ODE 验收与 z=exp(sT) 映射。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6))
    poles_cfg = [
        ("实负极点 $s=-1.2$", [-1.2 + 0j], PALETTE["green"], "o", lambda t: np.exp(-1.2 * t)),
        ("左半共轭 $-0.5\\pm 3i$", [-0.5 + 3j, -0.5 - 3j], PALETTE["blue"], "s", lambda t: np.exp(-0.5 * t) * np.cos(3.0 * t)),
        ("虚轴纯虚 $\\pm 3i$", [3j, -3j], PALETTE["orange"], "^", lambda t: np.cos(3.0 * t)),
        ("实正极点 $s=+0.45$", [0.45 + 0j], PALETTE["purple"], "D", lambda t: 0.25 * np.exp(0.45 * t)),
        ("右半共轭 $+0.28\\pm 3i$", [0.28 + 3j, 0.28 - 3j], PALETTE["red"], "X", lambda t: 0.45 * np.exp(0.28 * t) * np.cos(3.0 * t)),
    ]

    # (a) s-平面极点
    ax = axes[0, 0]
    ax.axvspan(-2.2, 0.0, color=PALETTE["green"], alpha=0.10)
    ax.axvspan(0.0, 1.4, color=PALETTE["red"], alpha=0.10)
    ax.axvline(0.0, color=PALETTE["orange"], linestyle="--", linewidth=2.0, label=r"虚轴 $\mathrm{Re}(s)=0$（FT 切片 / 临界）")
    ax.axhline(0.0, color=PALETTE["gray"], linewidth=0.9, alpha=0.7)
    for lbl, plist, col, mk, _ in poles_cfg:
        ax.scatter([p.real for p in plist], [p.imag for p in plist], color=col, marker=mk, s=90, zorder=6, edgecolor="white", linewidth=1.1, label=lbl)
    ax.text(-1.15, 4.15, "稳定左半平面\n" + r"$\mathrm{Re}(s) < 0$（指数衰减）", ha="center", va="center", fontsize=8.9, color=PALETTE["green"], fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=PALETTE["green"], alpha=0.9))
    ax.text(0.72, 4.15, "不稳定右半平面\n" + r"$\mathrm{Re}(s) > 0$（爆炸）", ha="center", va="center", fontsize=8.9, color=PALETTE["red"], fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=PALETTE["red"], alpha=0.9))
    ax.set_title(r"(a) 拉普拉斯 $s$-平面极点位置与稳定性全景")
    ax.set_xlabel(r"实部 $\sigma = \mathrm{Re}(s)$（衰减 / 增长率）")
    ax.set_ylabel(r"虚部 $\omega = \mathrm{Im}(s)$（振荡角频率）")
    ax.set_xlim(-2.2, 1.4)
    ax.set_ylim(-4.6, 4.9)
    ax.legend(loc="lower left", fontsize=7.8)

    # (b) 对应时域响应
    ax = axes[0, 1]
    t_s = np.linspace(0.0, S_T_MAX, 800)
    ax.axhline(0.0, color=PALETTE["gray"], linewidth=0.9, alpha=0.6)
    for lbl, _, col, _, fn in poles_cfg:
        ax.plot(t_s, fn(t_s), color=col, linewidth=2.0, label=lbl)
    ax.set_title(r"(b) 与左图同色极点对应的连续时域响应 $h(t)$")
    ax.set_xlabel(r"时间 $t \geq 0$")
    ax.set_ylabel(r"响应值 $h(t)$")
    ax.set_xlim(0.0, S_T_MAX)
    ax.set_ylim(-2.4, 2.8)
    ax.legend(loc="upper left", fontsize=8.0)

    # (c) 例题 29.1 ODE 解析解 vs solve_ivp
    ax = axes[1, 0]
    t_ex = np.linspace(0.0, 6.0, 600)
    y_exact = 2.5 * np.exp(-t_ex) - 1.5 * np.exp(-t_ex) * np.cos(2.0 * t_ex) + 2.0 * np.exp(-t_ex) * np.sin(2.0 * t_ex)
    sol = integrate.solve_ivp(lambda tt, st: [st[1], 10.0 * np.exp(-tt) - 2.0 * st[1] - 5.0 * st[0]],
                              (0.0, 6.0), [1.0, 3.0], t_eval=np.linspace(0.0, 6.0, 26), rtol=1e-10, atol=1e-12)
    err_ode = np.max(np.abs(sol.y[0] - (2.5 * np.exp(-sol.t) - 1.5 * np.exp(-sol.t) * np.cos(2.0 * sol.t) + 2.0 * np.exp(-sol.t) * np.sin(2.0 * sol.t))))
    ax.plot(t_ex, y_exact, color=PALETTE["blue"], linewidth=2.4, label=r"拉普拉斯解析解 $y(t)$")
    ax.scatter(sol.t, sol.y[0], color=PALETTE["red"], s=34, zorder=6, edgecolor="white", linewidth=0.9, label=f"solve_ivp 数值验算（误差 {err_ode:.1e}）")
    t_tan = np.linspace(0.0, 0.45, 50)
    ax.plot(t_tan, 1.0 + 3.0 * t_tan, color=PALETTE["green"], linestyle="--", linewidth=1.8, label=r"初始切线 $y(0)=1,\;y'(0)=3$")
    ax.axhline(0.0, color=PALETTE["gray"], linewidth=0.8, alpha=0.6)
    ax.annotate(r"全部极点 $s=-1,\;-1\pm 2i$" + "\n" + r"均在左半平面 $\Rightarrow \lim_{t\to\infty} y(t)=0$",
                xy=(2.2, y_exact[220]), xytext=(2.45, 1.55), arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.35),
                fontsize=8.6, bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor=PALETTE["blue"], alpha=0.94))
    ax.set_title(r"(c) 例题 29.1：$y''+2y'+5y=10e^{-t}$ 代数求解校验")
    ax.set_xlabel(r"时间 $t$")
    ax.set_ylabel(r"$y(t)$")
    ax.set_xlim(0.0, 6.0)
    ax.set_ylim(-0.25, 2.55)
    ax.legend(loc="upper right", fontsize=8.1)

    # (d) 映射 z = exp(sT)
    ax = axes[1, 1]
    ax.set_aspect("equal")
    theta = np.linspace(0.0, 2.0 * np.pi, 400)
    ax.add_patch(Circle((0, 0), 1.0, facecolor=PALETTE["green"], alpha=0.12, edgecolor="none"))
    for sv, col, ls, lbl in [(-1.0, PALETTE["teal"], "-", r"$\sigma T = -1.0 \mapsto |z| = e^{-1} \approx 0.37$"),
                             (-0.4, PALETTE["blue"], "-", r"$\sigma T = -0.4 \mapsto |z| = e^{-0.4} \approx 0.67$"),
                             (0.0, PALETTE["orange"], "--", r"虚轴 $\sigma=0 \mapsto$ 单位圆 $|z|=1$"),
                             (0.35, PALETTE["red"], ":", r"$\sigma T = +0.35 \mapsto |z| \approx 1.42$（不稳定）")]:
        r = np.exp(sv)
        ax.plot(r * np.cos(theta), r * np.sin(theta), color=col, linestyle=ls, linewidth=2.0, label=lbl)
    for ang in [30, 90, 150, 210, 270, 330]:
        rad = np.deg2rad(ang)
        ax.plot([0.0, 1.52 * np.cos(rad)], [0.0, 1.52 * np.sin(rad)], color=PALETTE["gray"], linewidth=0.75, alpha=0.55)
    ax.axhline(0.0, color=PALETTE["gray"], linewidth=0.8)
    ax.axvline(0.0, color=PALETTE["gray"], linewidth=0.8)
    ax.set_title(r"(d) 映射 $z = e^{sT}$：左半 $s$-平面卷入单位圆内部")
    ax.set_xlabel(r"$\mathrm{Re}(z)$")
    ax.set_ylabel(r"$\mathrm{Im}(z)$")
    ax.set_xlim(-1.68, 1.68)
    ax.set_ylim(-1.68, 1.68)
    ax.legend(loc="lower right", fontsize=7.5)

    fig.suptitle("拉普拉斯变换：$s$-平面极点稳定性、ODE 代数求解与 $z=e^{sT}$ 共形桥梁", fontsize=14.5, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    save_fig(fig, "ch29_laplace_splane_and_responses.png")
    plt.close(fig)


def plot_zplane_roc_and_responses() -> None:
    """绘制图 2：z-平面单位圆极点与离散响应、例题 29.2 三大 ROC 环域与例题 29.3 校验。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6))
    theta = np.linspace(0.0, 2.0 * np.pi, 400)
    z_poles_cfg = [
        ("正实圆内 $z=0.75$", [0.75 + 0j], PALETTE["green"], "o", lambda n: 0.75**n),
        ("负实圆内 $z=-0.80$（锯齿）", [-0.80 + 0j], PALETTE["purple"], "D", lambda n: (-0.80) ** n),
        ("圆内共轭 $0.85e^{\\pm i\\pi/4}$", [0.85 * np.exp(1j * np.pi / 4), 0.85 * np.exp(-1j * np.pi / 4)], PALETTE["blue"], "s", lambda n: (0.85**n) * np.cos(n * np.pi / 4)),
        ("单位圆周 $e^{\\pm i\\pi/4}$", [np.exp(1j * np.pi / 4), np.exp(-1j * np.pi / 4)], PALETTE["orange"], "^", lambda n: np.cos(n * np.pi / 4)),
        ("圆外共轭 $1.10e^{\\pm i\\pi/4}$", [1.10 * np.exp(1j * np.pi / 4), 1.10 * np.exp(-1j * np.pi / 4)], PALETTE["red"], "X", lambda n: 0.35 * (1.10**n) * np.cos(n * np.pi / 4)),
    ]

    # (a) z-平面单位圆
    ax = axes[0, 0]
    ax.set_aspect("equal")
    ax.set_facecolor("#fff5f5")
    ax.add_patch(Circle((0, 0), 1.0, facecolor="#eef9f0", edgecolor="none", zorder=1))
    ax.plot(np.cos(theta), np.sin(theta), color=PALETTE["orange"], linestyle="--", linewidth=2.2, zorder=3, label=r"单位圆 $|z|=1$（DTFT 临界线）")
    ax.axhline(0.0, color=PALETTE["gray"], linewidth=0.8, zorder=2)
    ax.axvline(0.0, color=PALETTE["gray"], linewidth=0.8, zorder=2)
    for lbl, plist, col, mk, _ in z_poles_cfg:
        ax.scatter([p.real for p in plist], [p.imag for p in plist], color=col, marker=mk, s=90, zorder=6, edgecolor="white", linewidth=1.1, label=lbl)
    ax.text(0.0, -0.45, "因果稳定区\n" + r"$|z| < 1$", ha="center", va="center", fontsize=9.0, color=PALETTE["green"], fontweight="bold")
    ax.set_title(r"(a) Z 变换 $z$-平面单位圆稳定性与极点分布")
    ax.set_xlabel(r"$\mathrm{Re}(z)$")
    ax.set_ylabel(r"$\mathrm{Im}(z)$")
    ax.set_xlim(-1.55, 1.55)
    ax.set_ylim(-1.55, 1.55)
    ax.legend(loc="upper left", fontsize=7.4)

    # (b) 离散响应
    ax = axes[0, 1]
    n_grid = np.arange(0, Z_N_MAX + 1)
    ax.axhline(0.0, color=PALETTE["gray"], linewidth=0.8)
    for lbl, _, col, mk, fn in z_poles_cfg:
        ax.plot(n_grid, fn(n_grid), color=col, marker=mk, markersize=4.8, linewidth=1.7, alpha=0.9, label=lbl)
    ax.set_title(r"(b) 与左图同色极点对应的离散脉冲响应 $h[n]$")
    ax.set_xlabel(r"离散步数 $n$")
    ax.set_ylabel(r"响应值 $h[n]$")
    ax.set_xlim(0, Z_N_MAX)
    ax.set_ylim(-2.15, 2.35)
    ax.legend(loc="upper left", fontsize=7.8)

    # (c) 例题 29.2 三大 ROC
    ax = axes[1, 0]
    ax.set_aspect("equal")
    ax.set_facecolor("#e8f1fa")
    ax.add_patch(Circle((0, 0), 2.0, facecolor="#e6f7ea", edgecolor=PALETTE["blue"], linewidth=1.8, linestyle="--", zorder=2))
    ax.add_patch(Circle((0, 0), 0.5, facecolor="#fff0e0", edgecolor=PALETTE["orange"], linewidth=1.8, linestyle="--", zorder=3))
    ax.plot(np.cos(theta), np.sin(theta), color=PALETTE["green"], linewidth=2.4, zorder=4, label=r"单位圆 $|z|=1$（落在中间绿环内！）")
    ax.scatter([0.5, 2.0], [0.0, 0.0], color=PALETTE["red"], marker="X", s=110, zorder=7, edgecolor="white", linewidth=1.1, label=r"极点 $p_1 = 0.5,\; p_2 = 2.0$")
    ax.axhline(0.0, color=PALETTE["gray"], linewidth=0.7, zorder=3)
    ax.axvline(0.0, color=PALETTE["gray"], linewidth=0.7, zorder=3)
    ax.text(0.0, 2.38, r"ROC 1: $|z| > 2$（因果，但 $2^n$ 爆炸）", ha="center", va="center", fontsize=8.4, color=PALETTE["blue"], fontweight="bold")
    ax.text(0.0, 1.38, r"ROC 2: $0.5 < |z| < 2$" + "\n" + r"（双边稳定！）", ha="center", va="center", fontsize=8.4, color=PALETTE["green"], fontweight="bold")
    ax.annotate(r"ROC 3: $|z|<0.5$" + "\n" + "（反因果）", xy=(-0.30, -0.22), xytext=(-2.62, -1.55),
                arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.3), fontsize=8.1, color=PALETTE["orange"], fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=PALETTE["orange"], alpha=0.94))
    ax.set_title(r"(c) 例题 29.2：同一 $X(z)$ 的三大 ROC 对应三种序列")
    ax.set_xlabel(r"$\mathrm{Re}(z)$")
    ax.set_ylabel(r"$\mathrm{Im}(z)$")
    ax.set_xlim(-2.75, 2.75)
    ax.set_ylim(-2.75, 2.75)
    ax.legend(loc="lower right", fontsize=7.6)

    # (d) 例题 29.3(b)
    ax = axes[1, 1]
    n_ex = np.arange(0, Z_N_MAX + 1)
    y_rec = np.zeros(len(n_ex))
    for n in range(len(n_ex)):
        y_rec[n] = (1.0 if n == 0 else 0.0) + (y_rec[n - 1] if n >= 1 else 0.0) - 0.5 * (y_rec[n - 2] if n >= 2 else 0.0)
    y_closed = (1.0 / np.sqrt(2.0)) ** n_ex * (np.cos(n_ex * np.pi / 4.0) + np.sin(n_ex * np.pi / 4.0))
    n_fine = np.linspace(0, Z_N_MAX, 300)
    env = np.sqrt(2.0) * (1.0 / np.sqrt(2.0)) ** n_fine
    ax.plot(n_fine, env, color=PALETTE["gray"], linestyle="--", linewidth=1.4, label=r"指数衰减包络 $\pm\sqrt{2}\,(1/\sqrt{2})^n$")
    ax.plot(n_fine, -env, color=PALETTE["gray"], linestyle="--", linewidth=1.4)
    ax.axhline(0.0, color=PALETTE["gray"], linewidth=0.8)
    markerline, stemlines, _ = ax.stem(n_ex, y_rec, linefmt="-", markerfmt="o", basefmt=" ")
    plt.setp(stemlines, color=PALETTE["blue"], linewidth=1.8)
    plt.setp(markerline, color=PALETTE["blue"], markersize=6.2, label="递推模拟 $y[n]$")
    ax.scatter(n_ex, y_closed, color=PALETTE["red"], marker="x", s=58, zorder=6, linewidths=1.8, label=r"Z 变换解析解（误差 $<10^{-15}$）")
    ax.annotate(r"极点 $z = \frac{1\pm i}{2},\;|z|=\frac{1}{\sqrt{2}} < 1$" + "\n" + r"$\Rightarrow$ 指数衰减振荡，稳定！",
                xy=(4, y_closed[4]), xytext=(6.2, 0.78), arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.35),
                fontsize=8.5, bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor=PALETTE["blue"], alpha=0.94))
    ax.set_title(r"(d) 例题 29.3(b)：$y[n]-y[n-1]+\frac{1}{2}y[n-2]=\delta[n]$")
    ax.set_xlabel(r"离散步数 $n$")
    ax.set_ylabel(r"$y[n]$")
    ax.set_xlim(-0.6, Z_N_MAX + 0.6)
    ax.set_xticks(range(0, Z_N_MAX + 1, 2))
    ax.set_ylim(-1.25, 1.55)
    ax.legend(loc="lower right", fontsize=8.0)

    fig.suptitle("Z 变换：单位圆稳定性全景、ROC 唯一性环域与线性差分方程求解", fontsize=14.5, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    save_fig(fig, "ch29_zplane_roc_and_responses.png")
    plt.close(fig)


if __name__ == "__main__":
    apply_style()
    run_symbolic_and_numeric_verifications()
    plot_laplace_splane_and_responses()
    plot_zplane_roc_and_responses()
```

---

## 7. 本章小结与分级刻意练习（Summary & Exercises）

### 核心脉络与记忆锚点
1. **拉普拉斯变换 = 给因果信号穿衰减服 $e^{-\sigma t}$ 后做傅里叶变换**：把虚轴 $i\omega$ 延拓到复平面 $s = \sigma + i\omega$，只要满足指数阶条件 $|f(t)| \le M e^{\sigma_0 t}$ 就在右半平面 $\mathrm{Re}(s) > \sigma_0$ 绝对收敛（但 $e^{t^2}$ 无变换！）。
2. **微分自动吃初值 + 因果卷积变乘法 = 万能 ODE 代数粉碎机**：$\mathcal{L}\{f'\}=sF(s)-f(0^-)$ 与 $\mathcal{L}\{f*g\}=F(s)G(s)$ 把带任意初值的微分方程、积分-微分方程统统压成有理分式；使用**终值定理**前务必先查 $sF(s)$ 全部极点是否严格在左半平面！
3. **因果稳定性一眼看穿极点**：连续系统 BIBO 稳定 $\iff h \in L^1 \iff$ 全部极点在**左半平面 $\mathrm{Re}(p_k) < 0$**（与 Ch 25 矩阵指数 $\mathcal{L}\{e^{t\mathbf{A}}\}=(s\mathbf{I}-\mathbf{A})^{-1}$ 的 Hurwitz 判据完全合一）；离散系统 BIBO 稳定 $\iff h \in \ell^1 \iff$ 全部极点在**单位圆内 $|p_k| < 1$**。
4. **Z 变换的 ROC 是唯一性生命线**：双边 Z 变换 ROC 必是以原点为中心的圆环 $R_+ < |z| < R_-$；同一分式配圆外 ROC 是因果序列，配圆内 ROC 是反因果序列；只有 ROC **包含单位圆 $|z| = 1$** 的系统才是稳定的！
5. **共形映射 $z = e^{sT}$ 一桥飞架连续与离散**：左半平面 $\leftrightarrow$ 单位圆内、虚轴 $\leftrightarrow$ 单位圆周（FT $\leftrightarrow$ DTFT）、右半平面 $\leftrightarrow$ 单位圆外——第 6 卷傅里叶、拉普拉斯与 Z 变换三大变换体系至此严丝合缝圆满合龙！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题

**练习 1（终值定理失灵诊断 & 既因果又稳定的 Z 变换）**
1. 检验以下两个拉普拉斯变换能否套用终值定理（29.7），若不能请指出违反的条件及真实时域行为：
   $$F_1(s) \;=\; \frac{1}{s(s^2 + 4)}, \qquad F_2(s) \;=\; \frac{2s + 3}{s(s^2 + 2s + 5)}$$
2. 某离散系统传递函数为 $H(z) = \dfrac{z}{(z - 0.4)(z - 0.8)}$。它能否**同时满足因果性与 BIBO 稳定性**？请写出对应的 ROC！

**练习 2（负实极点锯齿衰减与 Nyquist 频率对应）**
考虑离散因果极点 $p = -r$（$0 < r < 1$），对应脉冲响应 $h[n] = (-r)^n u[n]$。
1. 说明为何 $h[n]$ 正负交替振荡却依然 BIBO 稳定；
2. 利用映射 $z = e^{sT}$，写出极点 $z = -r = r\,e^{i\pi}$ 对应到连续 $s$-平面上的实部 $\sigma$ 与最低正角频率 $\omega$（这正是采样定理中的 **Nyquist 频率** $\omega = \pi/T$！）。

---

#### 🟡 计算与手推证明题

**练习 3（用拉普拉斯变换秒杀 Volterra 积分-微分方程！）**
求解 $t \ge 0$ 上的线性 Volterra 积分-微分方程（注意积分项恰是因果卷积！）：
$$y'(t) + 2\int_0^t y(\tau)\,e^{-(t - \tau)}\,d\tau \;=\; 1, \qquad y(0^-) = 0$$
1. 两边取单边拉普拉斯变换，同时运用微分性质（29.3）与卷积定理（29.5）求出 $Y(s)$；
2. 先用终值定理预测 $\lim_{t\to\infty} y(t)$（别忘了检查极点位置！），再通过部分分式反演写出完整精确解 $y(t)$！

**练习 4（矩阵拉普拉斯预解公式求 $e^{t\mathbf{A}}$——跨章闭环 Ch 25！）**
给定矩阵 $\mathbf{A} = \begin{bmatrix} 0 & 1 \\ -2 & -3 \end{bmatrix}$。
1. 直接计算预解矩阵 $(s\mathbf{I}_2 - \mathbf{A})^{-1}$ 的四个有理分式元素；
2. 逐元素部分分式反演求出 $e^{t\mathbf{A}} = \mathcal{L}^{-1}\{(s\mathbf{I}_2 - \mathbf{A})^{-1}\}(t)$，并检验 $t = 0$ 时等于 $\mathbf{I}_2$ 且 $\frac{d}{dt}e^{t\mathbf{A}} = \mathbf{A}e^{t\mathbf{A}}$！

**练习 5（离散阶跃共振：单位圆上二重极点催生线性增长！）**
用单边 Z 变换求解零初值（$y[-1] = y[-2] = 0$）二阶差分方程：
$$y[n] - \frac{3}{2}y[n - 1] + \frac{1}{2}y[n - 2] \;=\; u[n] \qquad (n \ge 0)$$
零跳步推导 $Y_+(z)$ 的部分分式展开与精确通项 $y[n] = 2n + \left(\frac{1}{2}\right)^n$，并说明为何出现 $2n$ 线性无界增长！

---

#### 🔵 Python 探索与验证题

**练习 6（双线性变换 / Tustin 离散化验证：把左半 $s$-平面无损塞进单位圆！）**
复制并修改 [`scripts/ch29_laplace_and_z_transform.py`](../scripts/ch29_laplace_and_z_transform.py)：
1. 回忆 Ch 25 练习 5 的梯形法（Crank-Nicolson），对应的连续-离散替换即**双线性变换（Bilinear / Tustin Transform）** $z = \dfrac{1 + sT/2}{1 - sT/2} \iff s = \dfrac{2}{T}\dfrac{1 - z^{-1}}{1 + z^{-1}}$。在复平面上随机撒 500 个严格左半平面极点 $\mathrm{Re}(s) < 0$，画图验证经双线性变换后**100% 精准落入单位圆内部 $|z| < 1$**，且整个虚轴 $\omega \in (-\infty, +\infty)$ 无混叠地单射压缩到单位圆周上！

---

<details>
<summary>查看分步参考解答（严禁跳步）</summary>

#### 练习 1 解答
1. - **$F_1(s) = \frac{1}{s(s^2+4)}$**：$s F_1(s) = \frac{1}{s^2+4}$ 的极点为虚轴纯虚根 $s = \pm 2i$（**不在严格左半平面！**），**严禁套用终值定理**！实际部分分式反演得 $f_1(t) = \frac{1}{4}(1 - \cos 2t)$，在 $[0, \frac{1}{2}]$ 间永恒振荡无极限！
   - **$F_2(s) = \frac{2s+3}{s(s^2+2s+5)}$**：$s F_2(s) = \frac{2s+3}{(s+1)^2+4}$ 的极点为 $s = -1 \pm 2i$，**全部严格位于左半平面**！合法套用终值定理：$\lim_{t\to\infty} f_2(t) = \lim_{s\to 0^+} \frac{2s+3}{s^2+2s+5} = \mathbf{\frac{3}{5}}$！
2. **可以同时满足因果性与 BIBO 稳定！** 两个极点 $0.4, 0.8$ 全部严格位于单位圆内部（$\max|p_k| = 0.8 < 1$）。取因果 ROC：**$|z| > 0.8$**，该区域既向外延伸至 $\infty$（保证因果性），又严格包含了单位圆周 $|z| = 1$（保证 BIBO 稳定性）！$\blacksquare$

#### 练习 2 解答
1. 虽然 $(-r)^n$ 在每一步都翻转符号产生最高频率的正负锯齿震荡，但因 $0 < r < 1$，绝对和 $\sum_{n=0}^\infty |(-r)^n| = \sum_{n=0}^\infty r^n = \frac{1}{1 - r} < \infty$，故满足 $h \in \ell^1(\mathbb{N})$，严格 BIBO 稳定！
2. 由 $z = e^{(\sigma + i\omega)T} = e^{\sigma T}e^{i\omega T} = r\,e^{i\pi}$，对比模长与辐角立得：
   $$\sigma \;=\; \frac{\ln r}{T} \;<\; 0, \qquad \omega \;=\; \frac{\pi}{T} \quad (\text{最低正频率即 Nyquist 角频率！}) \quad \blacksquare$$

#### 练习 3 解答
1. 认出积分项 $\int_0^t y(\tau)e^{-(t-\tau)}\,d\tau = (y * e^{-t})(t)$！两边取单边拉普拉斯变换（$y(0^-)=0$，$\mathcal{L}\{e^{-t}\} = \frac{1}{s+1}$，$\mathcal{L}\{1\} = \frac{1}{s}$）：
   $$s\,Y(s) + 2\,Y(s)\cdot\frac{1}{s + 1} \;=\; \frac{1}{s} \;\implies\; \frac{s^2 + s + 2}{s + 1}\,Y(s) \;=\; \frac{1}{s} \;\implies\; Y(s) \;=\; \frac{s + 1}{s(s^2 + s + 2)}$$
2. **先验极点与终值定理**：$s Y(s) = \dfrac{s+1}{s^2+s+2}$ 的极点为 $s = \dfrac{-1 \pm i\sqrt{7}}{2}$，实部 $-\frac{1}{2} < 0$ 全在严格左半平面！故稳态极限存在且等于 $\lim_{s\to 0^+} s Y(s) = \mathbf{\frac{1}{2}}$！
   **部分分式反演**：设 $\dfrac{s+1}{s(s^2+s+2)} = \dfrac{A}{s} + \dfrac{B(s+\frac{1}{2}) + C\frac{\sqrt{7}}{2}}{(s+\frac{1}{2})^2 + \frac{7}{4}}$。
   - 令 $s = 0$ 得 $A = \frac{1}{2}$；
   - 相减得分子 $(s + 1) - \frac{1}{2}(s^2 + s + 2) = s\left(-\frac{1}{2}s + \frac{1}{2}\right)$，约去 $s$ 后改写：
     $$-\frac{1}{2}s + \frac{1}{2} \;=\; -\frac{1}{2}\left(s + \frac{1}{2}\right) + \frac{3}{4} \;=\; -\frac{1}{2}\left(s + \frac{1}{2}\right) + \frac{3}{2\sqrt{7}}\cdot\frac{\sqrt{7}}{2}$$
   查表反演立得精确解：
   $$y(t) \;=\; \frac{1}{2} + e^{-t/2}\left[-\frac{1}{2}\cos\!\left(\frac{\sqrt{7}}{2}t\right) + \frac{3}{2\sqrt{7}}\sin\!\left(\frac{\sqrt{7}}{2}t\right)\right] \qquad (t \ge 0)$$
   易验 $y(0) = \frac{1}{2} - \frac{1}{2} = 0$，$\lim_{t\to\infty} y(t) = \frac{1}{2}$！$\blacksquare$

#### 练习 4 解答
1. $s\mathbf{I}_2 - \mathbf{A} = \begin{bmatrix} s & -1 \\ 2 & s + 3 \end{bmatrix}$，行列式 $\det(s\mathbf{I}_2 - \mathbf{A}) = s^2 + 3s + 2 = (s + 1)(s + 2)$。由 $2\times 2$ 伴随矩阵公式直接写出逆阵：
   $$(s\mathbf{I}_2 - \mathbf{A})^{-1} \;=\; \frac{1}{(s + 1)(s + 2)}\begin{bmatrix} s + 3 & 1 \\ -2 & s \end{bmatrix}$$
2. 逐元素做部分分式分解：
   - $\dfrac{s + 3}{(s+1)(s+2)} = \dfrac{2}{s+1} - \dfrac{1}{s+2} \xrightarrow{\mathcal{L}^{-1}} 2e^{-t} - e^{-2t}$；
   - $\dfrac{1}{(s+1)(s+2)} = \dfrac{1}{s+1} - \dfrac{1}{s+2} \xrightarrow{\mathcal{L}^{-1}} e^{-t} - e^{-2t}$；
   - $\dfrac{-2}{(s+1)(s+2)} = \dfrac{-2}{s+1} + \dfrac{2}{s+2} \xrightarrow{\mathcal{L}^{-1}} -2e^{-t} + 2e^{-2t}$；
   - $\dfrac{s}{(s+1)(s+2)} = \dfrac{-1}{s+1} + \dfrac{2}{s+2} \xrightarrow{\mathcal{L}^{-1}} -e^{-t} + 2e^{-2t}$！
   拼回矩阵得：
   $$e^{t\mathbf{A}} \;=\; \begin{bmatrix} 2e^{-t} - e^{-2t} & e^{-t} - e^{-2t} \\ -2e^{-t} + 2e^{-2t} & -e^{-t} + 2e^{-2t} \end{bmatrix}$$
   检验 $t = 0$ 时 $\begin{bmatrix}1&0\\0&1\end{bmatrix} = \mathbf{I}_2$，且导数精准等于 $\mathbf{A}e^{t\mathbf{A}}$！$\blacksquare$

#### 练习 5 解答
两边取单边 Z 变换（零初值 $y[-1]=y[-2]=0$，$\mathcal{Z}_+\{u[n]\} = \frac{1}{1 - z^{-1}}$）：
$$\left(1 - \frac{3}{2}z^{-1} + \frac{1}{2}z^{-2}\right)Y_+(z) \;=\; \frac{1}{1 - z^{-1}}$$
因式分解左端：$1 - \frac{3}{2}z^{-1} + \frac{1}{2}z^{-2} = (1 - z^{-1})\left(1 - \frac{1}{2}z^{-1}\right)$，从而：
$$Y_+(z) \;=\; \frac{1}{(1 - z^{-1})^2\left(1 - \frac{1}{2}z^{-1}\right)} \qquad (|z| > 1)$$
设 $w := z^{-1}$，做部分分式分解 $\dfrac{1}{(1-w)^2(1 - w/2)} = \dfrac{A}{(1-w)^2} + \dfrac{B}{1-w} + \dfrac{C}{1 - w/2}$：
- 令 $w = 1$ 得 $A = \frac{1}{1 - 1/2} = 2$；
- 令 $w = 2$ 得 $C = \frac{1}{(1 - 2)^2} = 1$；
- 令 $w = 0$ 得 $1 = A + B + C = 2 + B + 1 \implies B = -2$！
回代 $w = z^{-1}$ 并查表反演（$\mathcal{Z}^{-1}\{(1-z^{-1})^{-2}\} = (n+1)u[n]$）：
$$y[n] \;=\; 2(n + 1) - 2 + \left(\frac{1}{2}\right)^n \;=\; 2n + \left(\frac{1}{2}\right)^n \qquad (n \ge 0)$$
**共振机理**：系统自身极点恰有一个落在单位圆周的 $z = 1$（纯积分累加器！），阶跃外源 $u[n]$ 的极点也在 $z = 1$，二者叠加形成单位圆上的**二重极点 $(1 - z^{-1})^{-2}$**，催生出无界线性斜坡增长 $2n$——这与连续系统虚轴重极点（如 $\frac{1}{s^2} \leftrightarrow t$）完全一一对应！$\blacksquare$

#### 练习 6 解答
设 $s = \sigma + i\omega$，代入 $z = \dfrac{1 + sT/2}{1 - sT/2}$ 直接比较分子分母模长平方（与 Ch 25 练习 5 的证明完全同构！）：
$$|z|^2 \;=\; \frac{(1 + \sigma T/2)^2 + (\omega T/2)^2}{(1 - \sigma T/2)^2 + (\omega T/2)^2} \;<\; 1 \;\iff\; \sigma T < -\sigma T \;\iff\; \mathbf{\sigma = \mathrm{Re}(s) < 0}$$
并且当 $\sigma = 0$（虚轴 $s = i\omega$）时，$|z| \equiv 1$ 且相位 $\theta = 2\arctan(\omega T / 2) \in (-\pi, \pi)$，将整条无限长虚轴无混叠地严格双射压缩到单位圆周上！

</details>
