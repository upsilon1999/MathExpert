# 第 32 章：正定核、Mercer 定理与再生核希尔伯特空间（RKHS）

---

## 1. 章节导读与知识坐标

- **前置依赖**：
  - [第 14 章：内积空间、正交投影与 QR 分解](./ch14_inner_product_orthogonality_qr.md)（内积空间公理、Cauchy-Schwarz 不等式与 Gram 矩阵）
  - [第 16 章：谱定理、二次型、正定矩阵与变分刻画](./ch16_spectral_theorem_psd_variational.md)（对称半正定矩阵 $\mathbb{S}_+^n$ 与谱定理）
  - [第 18 章：高级矩阵乘积与多重线性代数（张量）](./ch18_kronecker_hadamard_tensors.md)（Hadamard 积与 **Schur 乘积定理**——证明核函数相乘仍正定的绝密武器！）
  - [第 27 章：傅里叶级数与连续傅里叶变换](./ch27_fourier_series_and_transform.md)（高斯傅里叶自对偶与平移不变核的 Bochner 频谱直觉）
  - [第 30 章：度量空间、巴拿赫空间与压缩映射定理](./ch30_metric_banach_fixed_point.md)（完备性与等价类）
  - [第 31 章：希尔伯特空间与线性算子初探](./ch31_hilbert_space_and_operators.md)（闭子空间正交投影定理、**Riesz 表示定理**、$L^2[0,1]$ 点求值 $\delta_0$ 无界反例，以及**紧自伴算子谱定理**与核 $\min(x,y)$ 谱分解）
- **本章核心问题**：
  1. 在 Ch 31 里我们撞见了一件极具冲击力的事实：在 $L^2[0,1]$ 中，仅仅“读取函数在某一点的取值” $\delta_x(f) = f(x)$ 不仅是**无界不连续**的（能造出单位 $L^2$ 范数却在 $x=0$ 炸向无穷的尖峰脉冲！），而且 $L^2$ 元素是“几乎处处相等”的等价类，单点取值甚至没有意义！那么，如果我们专门挑出一类**每个点求值泛函 $\delta_x$ 都连续有界**的希尔伯特函数空间（即 **RKHS**），它为什么必然自带一把独一无二的**再生核 $k(x, y)$**？反过来，任意给定一个满足对称半正定条件的二元函数 $k(x, y)$，为什么总能从零构造出唯一以它为再生核的 RKHS（**Moore-Aronszajn 定理**）？
  2. 为什么我们在无穷维希尔伯特函数空间 $\mathcal{H}_k$ 中求解带范数惩罚的变分极小化问题 $\min_{f\in\mathcal{H}_k}\,L(f(x_1),\dots,f(x_n)) + \Omega(\|f\|_{\mathcal{H}_k})$ 时，最优解竟然**自动塌缩**进一个仅由 $n$ 个核截面张成的有限维子空间 $f^*(x) = \sum_{i=1}^n \alpha_i k(x, x_i)$（**表示定理 Representer Theorem**）？
- **本章知识清单**：
  - **再生核希尔伯特空间（RKHS）的公理体系与四大推论**：从点求值连续性 + Ch 31 **Riesz 表示定理**自然诞生**再生核 $k(x,y)$** 与**再生性 $f(x) = \langle k(\cdot, x), f\rangle_{\mathcal{H}}$**；唯一性、对称正定性、**核逐点控制界 $|f(x)| \le \sqrt{k(x,x)}\|f\|_{\mathcal{H}}$**（RKHS 范数收敛 $\implies$ 逐点收敛！）与特征映射 $\Phi(x)=k(\cdot, x)$；
  - **正定核（Positive Definite Kernel）与七大构造封闭律**：Gram 矩阵半正定定义（辨析论文术语“正定核”与严格正定核）；零跳步证明非负线性组合、**逐点乘积（跨章直接调用 Ch 18 Schur 乘积定理！）**、直和/张量积、映射拉回、外积缩放、逐点极限与**指数复合 $\exp(k)$** 七大封闭律；六大经典核家族（多项式核、**高斯 RBF 核双路正定性严证与无穷维性证明**、Laplace 核、**Sobolev/Brownian 核 $\min(x,y)$**、**带限 $\mathrm{sinc}$ 核与 Whittaker-Shannon 采样定理 3 行泛函证明**），以及非正定顶帽核 $\mathbf{1}_{|x-y|\le 1}$ 负特征值反例；
  - **Moore-Aronszajn 定理完整零跳步构造性证明**：从任意抽象集合 $\mathcal{X}$ 上的正定核 $k$ 出发，严格攻克预内积良定义性检验与正定性，并利用逐点控制界直接以真正函数完备化得到唯一的 RKHS $\mathcal{H}_k$；
  - **Mercer 定理与 RKHS 椭圆体刻画**：无缝承接 Ch 31 紧自伴算子谱定理，借 Dini 单调一致收敛定理严证 $k(x,y)=\sum_{n=1}^\infty \lambda_n e_n(x) e_n(y)$ 绝对一致收敛，导出 RKHS 的**高频惩罚范数公式 $\|f\|_{\mathcal{H}_k}^2 = \sum_{n=1}^\infty |c_n|^2/\lambda_n$**，一眼看透核特征值衰减速度如何主宰函数的光滑度；
  - **表示定理（Representer Theorem）纯泛函完整证明**：仅用 Ch 31 正交分解 + 再生性 5 行零跳步严证任意单调惩罚下最优解的有限维塌缩，并将二次变分极小化一键化为正定线性方程组 $(\mathbf{K} + \lambda\mathbf{I}_n)\boldsymbol{\alpha} = \mathbf{y}$！

---

## 2. 从已知出发（平滑过渡）

欢迎来到 **第 7 卷《泛函分析基础》的压轴收官章**！

回想我们在上一章（Ch 31）留下的两颗最迷人的种子：
1. **点求值的“失落与重寻”**：在 $L^2[0, 1]$ 里，哪怕两个函数范数极其接近（$\|f_n - f\|_{L^2} \to 0$），它们在单个点 $x = 0$ 的函数值却可以天差地别（Ch 31 图 2a 中那根能量恒为 $1$、原点高度炸成 $\sqrt{3n}\to\infty$ 的针刺！）。原因很简单：$L^2$ 空间**太大、太粗糙了**，允许任意尖锐的高频毛刺混在单位球里！如果我们把函数空间收紧，只留下那些足够光滑、能用范数稳稳摁住每一点函数值 $|f(x)| \le C_x \|f\|_{\mathcal{H}}$ 的函数，Riesz 表示定理就会立刻施展魔法——把“在 $x$ 点读值”变成和某个专属函数 $k_x$ 做内积：**$f(x) = \langle k_x, f\rangle_{\mathcal{H}}$**！
2. **核函数谱分解的“未完待续”**：在 Ch 31 例题 31.3 中，我们解出了积分算子 $(Tf)(x) = \int_0^1 \min(x, y)f(y)\,dy$ 的全部特征值 $\lambda_n = \frac{4}{(2n-1)^2\pi^2}$ 与特征函数 $e_n(x)$，并且在图 2d 中惊奇地看到 $\sum_{n=1}^{20} \lambda_n e_n(x) e_n(y)$ 竟然几乎完美还原了核函数 $\min(x, y)$ 本身！

本章，我们将把这两条线索彻底汇合，铸就现代应用数学、偏微分方程样条理论、高斯过程与统计分析论文中出镜率最高的三大泛函支柱：**Moore-Aronszajn 定理**、**Mercer 定理**与**表示定理**！

---

## 3. 核心直觉与几何图像（Intuition First）

先把四幅极具穿透力的纯数学几何直觉刻进脑海：

1. **再生核 $k_x = k(\cdot, x)$ = “合法化的光滑版 Dirac $\delta_x$ 探针”**：
   - 回忆 Ch 09 中那个神奇的广义函数 Dirac $\delta(t - x)$：它想实现筛选特性 $\int \delta(t - x) f(t)\,dt = f(x)$，但它根本不是 $L^2$ 里的真正函数！
   - 而在一个 **RKHS $\mathcal{H}_k$** 里，因为空间里的函数天生受限光滑，我们**不再需要奇异的无限高尖峰 $\delta$**！只需要一根安安静静躺在 $\mathcal{H}_k$ 内部、完全光滑的真正函数 $k_x := k(\cdot, x)$（比如以 $x$ 为中心的高斯钟形曲线），就能通过内积一模一样地把 $f$ 在 $x$ 点的精确取值“筛”出来：
     $$\langle k(\cdot, x),\; f\rangle_{\mathcal{H}_k} \;=\; f(x)$$
   - 这就像是用一支**自带低通柔光滤镜的探针**去探测平滑曲面——探针本身也是曲面族里的合法一员，绝不炸穿空间！

2. **RKHS 的 Mercer 椭圆体图像 = “给高频振荡挂上天价罚单的筛子”**：
   - 在 $L^2[-1, 1]$ 中，每个正交基模态 $e_n$ 地位平等，单位球满足 $\sum_{n=1}^\infty |c_n|^2 \le 1$（所有方向半轴长都是 $1$），所以你可以把全部能量 $1$ 孤注一掷押在第一亿号超高频毛刺 $e_{10^8}$ 上，造出吓人的锯齿尖峰！
   - 而在以核 $k$ 生成的 RKHS $\mathcal{H}_k$ 中，单位球变成了 $\sum_{n=1}^\infty \frac{|c_n|^2}{\lambda_n} \le 1$——一个**第 $n$ 轴半轴长仅为 $\sqrt{\lambda_n} \to 0$ 的无穷维极扁椭球**！
   - 高斯 RBF 核的 $\lambda_n$ 呈超指数暴跌（$10^{-1}, 10^{-4}, 10^{-10}, \dots$），想往高频塞一丁点锯齿，分母上的 $1/\lambda_n$ 立刻开出天文数字罚单，直接把函数踢出单位球——于是留在高斯 RKHS 里的函数统统是 $C^\infty$ 丝滑波浪；而 Laplace 核的 $\lambda_n \sim O(n^{-2})$ 衰减慢得多，对高频宽容，于是单位球里允许出现连续但带细碎锯齿的粗糙函数！

3. **核技巧的纯粹几何本质 = “只算内积，无需把无穷维坐标写出来”**：
   - 当我们说 $k(x, y) = \langle \Phi(x), \Phi(y)\rangle_{\mathcal{H}_k}$ 时，特征映射 $\Phi(x) = k(\cdot, x)$ 可以把区区一维实数 $x \in \mathbb{R}$ 送进**无穷维**希尔伯特空间 $\mathcal{H}_k$；但想要算两根无穷维向量的内积、夹角或距离 $\|\Phi(x) - \Phi(y)\|_{\mathcal{H}_k}^2 = k(x,x) + k(y,y) - 2k(x,y)$，**根本不用算无穷级数，代入一次封闭初等函数 $k(x, y)$ 一秒即得！**

4. **表示定理 = “高维空间的垂直分量在观测点处集体隐身，却在范数里原形毕露”**：
   - 假设你只在 $n$ 个点 $x_1, \dots, x_n$ 上考察函数取值，同时希望函数自身的 RKHS 范数 $\|f\|_{\mathcal{H}_k}$ 尽可能小。
   - 把无穷维空间拆成“由这 $n$ 个核探针张成的 $n$ 维大厅 $M = \mathrm{span}\{k_{x_1},\dots,k_{x_n}\}$”和“与所有探针垂直的无穷维地下室 $M^\perp$”。任何藏在地下室里的分量 $f_\perp \in M^\perp$，按再生性在全部 $n$ 个观测点上取值都是 $f_\perp(x_i) = \langle k_{x_i}, f_\perp\rangle = 0$——**对观测点取值毫无贡献，却按勾股定理白白撑大了总范数 $\|f\|^2 = \|f_\parallel\|^2 + \|f_\perp\|^2$！** 所以任何最优解都会毫不留情地把地下室分量一脚踢清（$f_\perp \equiv 0$），无穷维变分难题瞬间坍缩为 $n$ 维有限代数方程！

---

## 4. 严谨定义、核心定理与无跳步推导（Rigorous Core）

*(注：为了贴合现代论文最主流习惯，本章默认在**实数域 $\mathbb{R}$** 上展开全部推导；复数域情形仅需把对称性 $k(x, y) = k(y, x)$ 改为共轭对称 $k(x, y) = \overline{k(y, x)}$，把二次型改为 Hermitian 二次型 $\sum \overline{c_i} c_j k(x_i, x_j) \ge 0$，内积遵循全书第二变量线性约定，全部定理与证明一字不差地无缝平移！)*

### 4.1 再生核希尔伯特空间（RKHS）的等价定义与四大推论

设 $\mathcal{X}$ 是**任意非空集合**（可以是 $\mathbb{R}^d$、区间 $[0,1]$、流形、图节点集乃至字符串集合——**连拓扑和度量都不需要先有！**），$\mathcal{H}$ 是由定义在 $\mathcal{X}$ 上的实值函数 $f: \mathcal{X} \to \mathbb{R}$ 构成的希尔伯特空间（配备逐点加法 $(f+g)(x) = f(x)+g(x)$ 与逐点数乘 $(\alpha f)(x) = \alpha f(x)$）。

对每个固定点 $x \in \mathcal{X}$，定义**点求值泛函（Evaluation Functional）** $\delta_x: \mathcal{H} \to \mathbb{R}$ 为：
$$\delta_x(f) \;:=\; f(x) \qquad (\forall f \in \mathcal{H})$$

#### 定义 32.1（再生核希尔伯特空间，RKHS）
若函数希尔伯特空间 $\mathcal{H}$ 满足以下两条（立刻将证其完全等价！）之一，称 $\mathcal{H}$ 为 **$\mathcal{X}$ 上的再生核希尔伯特空间（Reproducing Kernel Hilbert Space，简称 RKHS）**：
- **定义版本 A（算子连续性定义）**：对每一个 $x \in \mathcal{X}$，点求值泛函 $\delta_x: \mathcal{H} \to \mathbb{R}$ 都是**有界（连续）线性泛函**，即存在仅依赖 $x$ 的常数 $M_x \ge 0$ 使：
  $$\forall f \in \mathcal{H}, \qquad |f(x)| \;=\; |\delta_x(f)| \;\le\; M_x\,\|f\|_{\mathcal{H}} \tag{32.1}$$
- **定义版本 B（再生核定义）**：存在二元函数 $k: \mathcal{X} \times \mathcal{X} \to \mathbb{R}$（称为 $\mathcal{H}$ 的**再生核，Reproducing Kernel**），满足两条公理：
  1. **（核截面隶属空间）** 对任意 $x \in \mathcal{X}$，固定一个变量得到的一元函数 $k_x(\cdot) := k(\cdot, x)$ 属于 $\mathcal{H}$；
  2. **（再生性，Reproducing Property）** 对任意 $x \in \mathcal{X}$ 与任意 $f \in \mathcal{H}$：
     $$f(x) \;=\; \langle k(\cdot, x),\; f\rangle_{\mathcal{H}} \tag{32.2}$$

#### 定理 32.1（RKHS 双定义等价性与四大基本推论）
1. **定义 A $\iff$ 定义 B**：函数希尔伯特空间 $\mathcal{H}$ 存在再生核 $\iff$ 所有点求值泛函 $\delta_x$ 均有界连续；
2. **再生核唯一性**：每个 RKHS 的再生核 $k(x, y)$ **唯一**；
3. **自再生、对称性与半正定性**：再生核必满足：
   $$k(x, y) \;=\; \langle k(\cdot, x),\; k(\cdot, y)\rangle_{\mathcal{H}} \;=\; k(y, x), \qquad \|k(\cdot, x)\|_{\mathcal{H}} \;=\; \sqrt{k(x, x)} \;\ge\; 0 \tag{32.3}$$
   且对任意有限点集 $x_1, \dots, x_n \in \mathcal{X}$ 与任意系数 $c_1, \dots, c_n \in \mathbb{R}$ 恒有 $\sum_{i,j=1}^n c_i c_j k(x_i, x_j) \ge 0$；
4. **核逐点控制界与强收敛推逐点收敛**：对任意 $f \in \mathcal{H}$ 与 $x \in \mathcal{X}$：
   $$|f(x)| \;\le\; \sqrt{k(x, x)}\,\|f\|_{\mathcal{H}}, \qquad |f(x) - g(x)| \;\le\; \sqrt{k(x, x)}\,\|f - g\|_{\mathcal{H}} \tag{32.4}$$
   特别地，**$\|f_n - f\|_{\mathcal{H}} \to 0 \implies \forall x\in\mathcal{X},\; f_n(x) \to f(x)$**（且若 $\sup_{x\in\mathcal{X}} k(x, x) \le C < \infty$，则 RKHS 范数收敛直接推出**一致收敛**！）。

**【零跳步完整证明】**
1. **证 A $\implies$ B**：设对每个 $x \in \mathcal{X}$，$\delta_x \in \mathcal{H}^*$ 有界连续。直接调用 **Ch 31 定理 31.4（Riesz 表示定理）**，存在**唯一**元素 $k_x \in \mathcal{H}$ 使得 $\forall f \in \mathcal{H},\; f(x) = \delta_x(f) = \langle k_x, f\rangle_{\mathcal{H}}$！定义二元函数 $k(y, x) := k_x(y)$，则 $k(\cdot, x) = k_x \in \mathcal{H}$ 且满足再生性（32.2）！
   **证 B $\implies$ A**：若存在再生核 $k$，由 Cauchy-Schwarz 不等式立得：
   $$|\delta_x(f)| \;=\; |f(x)| \;=\; |\langle k(\cdot, x), f\rangle_{\mathcal{H}}| \;\le\; \|k(\cdot, x)\|_{\mathcal{H}}\,\|f\|_{\mathcal{H}}$$
   取 $M_x := \|k(\cdot, x)\|_{\mathcal{H}} < \infty$，故 $\delta_x$ 有界连续！
2. **唯一性**：若 $k, \tilde{k}$ 都是再生核，则对任意 $x, y \in \mathcal{X}$ 兼有 $\langle k(\cdot, x) - \tilde{k}(\cdot, x), f\rangle_{\mathcal{H}} = f(x) - f(x) = 0$（$\forall f\in\mathcal{H}$），令 $f = k(\cdot, x) - \tilde{k}(\cdot, x)$ 立得 $k(\cdot, x) = \tilde{k}(\cdot, x)$！
3. **对称性与半正定性**：在（32.2）中令 $f := k(\cdot, y) \in \mathcal{H}$，立得 $k(x, y) = k_y(x) = \langle k_x, k_y\rangle_{\mathcal{H}}$（这就是“再生”二字的来源——核和自己做内积“再生”出了核自己！）。实内积对称立知 $k(x, y) = k(y, x)$，且令 $y = x$ 得 $k(x, x) = \|k_x\|_{\mathcal{H}}^2 \ge 0$。最后对任意 $c_1,\dots,c_n\in\mathbb{R}$：
   $$\sum_{i=1}^n \sum_{j=1}^n c_i c_j k(x_i, x_j) \;=\; \sum_{i,j=1}^n c_i c_j \langle k_{x_i}, k_{x_j}\rangle_{\mathcal{H}} \;=\; \left\langle \sum_{i=1}^n c_i k_{x_i},\; \sum_{j=1}^n c_j k_{x_j}\right\rangle_{\mathcal{H}} \;=\; \left\|\sum_{i=1}^n c_i k_{x_i}\right\|_{\mathcal{H}}^2 \;\ge\; 0$$
4. **逐点控制界（32.4）**：直接把 $\|k(\cdot, x)\|_{\mathcal{H}} = \sqrt{k(x, x)}$ 代入第 1 步的 Cauchy-Schwarz 即证！同时还能顺推**核的 2×2 Cauchy-Schwarz 不等式**：$|k(x, y)| = |\langle k_x, k_y\rangle_{\mathcal{H}}| \le \sqrt{k(x, x)\,k(y, y)}$！$\blacksquare$

*(注：若定义**典范特征映射** $\Phi: \mathcal{X} \to \mathcal{H},\; \Phi(x) := k(\cdot, x)$，则式（32.3）写成了论文里如雷贯耳的**核内积恒等式 $k(x, y) = \langle \Phi(x), \Phi(y)\rangle_{\mathcal{H}}$**！)*

---

### 4.2 正定核、七大构造封闭律与六大经典核家族

#### 定义 32.2（正定核 / 半正定核，Positive Definite Kernel）
设 $\mathcal{X}$ 为非空集合。对称二元函数 $k: \mathcal{X}\times\mathcal{X} \to \mathbb{R}$（满足 $k(x, y) = k(y, x)$）称为**正定核（Positive Definite Kernel，部分文献更精细地称为半正定核 Positive Semidefinite Kernel）**，如果对任意正整数 $n \in \mathbb{N}_+$ 及任意有限点集 $\{x_1, \dots, x_n\} \subseteq \mathcal{X}$，对应的 $n\times n$ **Gram 矩阵（核矩阵）** $\mathbf{K} := \big[k(x_i, x_j)\big]_{i,j=1}^n$ 均为**半正定矩阵**（$\mathbf{K} \in \mathbb{S}_+^n$），即：
$$\forall \mathbf{c} = (c_1,\dots,c_n)^\top \in \mathbb{R}^n, \qquad \mathbf{c}^\top \mathbf{K} \mathbf{c} \;=\; \sum_{i=1}^n \sum_{j=1}^n c_i c_j k(x_i, x_j) \;\ge\; 0 \tag{32.5}$$
若对任意**两两互异**的点集 $\{x_1,\dots,x_n\}$，Gram 矩阵 $\mathbf{K}$ 皆为**严格正定矩阵**（$\mathbf{K} \succ \mathbf{O}$，即非零 $\mathbf{c}$ 必使 $\mathbf{c}^\top\mathbf{K}\mathbf{c} > 0$），则称 $k$ 为**严格正定核（Strictly Positive Definite Kernel）**。

> 💡 **论文术语防坑提示**：
> 核理论与泛函分析界沿袭 Aronszajn (1950) 传统，把满足 $\mathbf{K} \succeq \mathbf{O}$（允许 $\mathbf{c}^\top\mathbf{K}\mathbf{c} = 0$，例如最普通的线性核 $k(\mathbf{x},\mathbf{y})=\mathbf{x}^\top\mathbf{y}$ 在 $n > d$ 个点上 Gram 阵必秩亏！）统称为**正定核（Positive Definite Kernel）**；只有需要 $\mathbf{K}$ 可逆时才会特意加上“严格（Strictly）”。阅读论文时千万不要把线性核误判成“不正定”！

#### 定理 32.2（正定核的七大构造封闭律——核代数的积木工厂！）
设 $k, k_1, k_2$ 是 $\mathcal{X}$ 上的正定核，$k_{\mathcal{Z}}$ 是 $\mathcal{Z}$ 上的正定核，则以下构造出来的二元函数**全部依然是正定核**：
1. **非负线性组合**：$\alpha k_1(x, y) + \beta k_2(x, y)$（任意 $\alpha, \beta \ge 0$）；
2. **逐点乘积（跨章直接调用 Ch 18 Schur 乘积定理！）**：$k(x, y) := k_1(x, y)\,k_2(x, y)$；
3. **外积缩放（共形变换）**：$k_{\text{scaled}}(x, y) := g(x)\,k(x, y)\,g(y)$（对**任意**函数 $g: \mathcal{X}\to\mathbb{R}$，无需非负或连续！）；
4. **任意映射拉回（Pullback）**：对任意映射 $\psi: \mathcal{W} \to \mathcal{X}$，$k_\psi(w, w') := k(\psi(w), \psi(w'))$ 是 $\mathcal{W}$ 上的正定核；
5. **张量积与直和（乘积空间 $\mathcal{X}\times\mathcal{Z}$ 上）**：$k_1(x, x') + k_{\mathcal{Z}}(z, z')$ 与 $k_1(x, x')\,k_{\mathcal{Z}}(z, z')$；
6. **逐点极限封闭**：若正定核列 $k_m(x, y) \xrightarrow{m\to\infty} k(x, y)$（$\forall x, y \in \mathcal{X}$），则极限 $k$ 仍是正定核；
7. **非负系数幂级数复合（特别是 $\exp(k)$！）**：若幂级数 $p(t) = \sum_{m=0}^\infty a_m t^m$ 满足所有系数 **$a_m \ge 0$** 且在 $k$ 的值域上收敛，则 $p(k(x, y)) = \sum_{m=0}^\infty a_m [k(x, y)]^m$ 仍是正定核！特别地，**$\exp\big(k(x, y)\big) = \sum_{m=0}^\infty \frac{1}{m!}[k(x, y)]^m$ 必为正定核！**

**【零跳步极简证明】**
任取有限点集 $\{x_1,\dots,x_n\}$ 及系数向量 $\mathbf{c} \in \mathbb{R}^n$：
- （1）$\mathbf{c}^\top(\alpha\mathbf{K}_1 + \beta\mathbf{K}_2)\mathbf{c} = \alpha\mathbf{c}^\top\mathbf{K}_1\mathbf{c} + \beta\mathbf{c}^\top\mathbf{K}_2\mathbf{c} \ge 0$；
- （2）核乘积的 Gram 矩阵恰为 **Hadamard 逐元素积 $\mathbf{K}_1 \odot \mathbf{K}_2$**！由 **Ch 18 定理 18.1（Schur 乘积定理）**，两半正定矩阵的 Hadamard 积必半正定，即 $\mathbf{K}_1 \odot \mathbf{K}_2 \succeq \mathbf{O}$！
- （3）记 $\mathbf{g} := (g(x_1),\dots,g(x_n))^\top$，则新 Gram 矩阵为 $\mathrm{diag}(\mathbf{g})\,\mathbf{K}\,\mathrm{diag}(\mathbf{g})$，故 $\mathbf{c}^\top\mathbf{K}_{\text{scaled}}\mathbf{c} = (\mathbf{c}\odot\mathbf{g})^\top\mathbf{K}(\mathbf{c}\odot\mathbf{g}) \ge 0$！（或看作秩-1 正定核 $g(x)g(y)$ 与 $k(x,y)$ 的乘积！）
- （4）$\sum_{i,j} c_i c_j k(\psi(w_i), \psi(w_j)) \ge 0$，因为 $\{\psi(w_1),\dots,\psi(w_n)\}$ 只是 $\mathcal{X}$ 中的一组有限点集！
- （5）由（4）将 $k_1, k_{\mathcal{Z}}$ 拉回至 $\mathcal{X}\times\mathcal{Z}$ 后再套用（1）与（2）立得！
- （6）对任意固定有限点集与 $\mathbf{c}$，有限和取极限保 $\ge 0$：$\sum_{i,j} c_i c_j k(x_i, x_j) = \lim_{m\to\infty}\sum_{i,j} c_i c_j k_m(x_i, x_j) \ge 0$！
- （7）由（2）归纳知 $[k(x,y)]^m$ 皆正定（$m=0$ 为常核 $1 = 1\cdot 1$ 正定），由（1）知有限部分和 $\sum_{m=0}^N a_m k^m$ 正定，再由（6）令 $N\to\infty$ 立证！$\blacksquare$

#### 六大经典正定核家族与严格正定性证明

1. **线性核（Linear Kernel）**：$k(\mathbf{x}, \mathbf{y}) = \mathbf{x}^\top\mathbf{y}$（$\mathbb{R}^d$ 上）。$\mathbf{c}^\top\mathbf{K}\mathbf{c} = \big\|\sum c_i\mathbf{x}_i\big\|_2^2 \ge 0$；其 RKHS 即有限维线性函数空间 $\mathcal{H} = \{f_{\mathbf{w}}(\mathbf{x}) = \mathbf{w}^\top\mathbf{x}\}$，$\|f_{\mathbf{w}}\|_{\mathcal{H}} = \|\mathbf{w}\|_2$！
2. **多项式核（Polynomial Kernel）**：$k(\mathbf{x}, \mathbf{y}) = (c + \mathbf{x}^\top\mathbf{y})^m$（$c \ge 0,\; m \in \mathbb{N}$）。由常核 $c$ 与线性核相加（封闭律 1）再自乘 $m$ 次（封闭律 2）直接正定！其 RKHS 为全体次数 $\le m$ 的多元多项式空间（维数 $\binom{d+m}{m}$）。
3. **高斯 RBF 核（Gaussian / Squared-Exponential Kernel）**：
   $$k(\mathbf{x}, \mathbf{y}) \;=\; \exp\!\left(-\frac{\|\mathbf{x} - \mathbf{y}\|_2^2}{2\sigma^2}\right) \qquad (\sigma > 0,\;\mathbf{x}, \mathbf{y} \in \mathbb{R}^d) \tag{32.6}$$
   **【双路零跳步正定性证明！】**
   - **路径 A（核代数三步秒杀！）**：展开指数上的平方：
     $$\exp\!\left(-\frac{\|\mathbf{x} - \mathbf{y}\|_2^2}{2\sigma^2}\right) \;=\; \underbrace{\exp\!\left(-\frac{\|\mathbf{x}\|_2^2}{2\sigma^2}\right)}_{g(\mathbf{x})} \cdot \underbrace{\exp\!\left(\frac{\mathbf{x}^\top\mathbf{y}}{\sigma^2}\right)}_{\text{封闭律 7 正定！}} \cdot \underbrace{\exp\!\left(-\frac{\|\mathbf{y}\|_2^2}{2\sigma^2}\right)}_{g(\mathbf{y})}$$
     再套用外积缩放封闭律（3），**一行直接证完正定性**！
   - **路径 B（Ch 27 傅里叶变换 + Bochner 视角，顺手证出严格正定性！）**：回忆 Ch 27 高斯傅里叶自对偶公式（升级到 $d$ 维由 Ch 21 分离乘积立得）：
     $$\exp\!\left(-\frac{\|\mathbf{x} - \mathbf{y}\|_2^2}{2\sigma^2}\right) \;=\; \left(\frac{\sigma}{\sqrt{2\pi}}\right)^d \int_{\mathbb{R}^d} e^{-\frac{\sigma^2}{2}\|\boldsymbol{\omega}\|_2^2}\,e^{i\boldsymbol{\omega}^\top(\mathbf{x} - \mathbf{y})}\,d\boldsymbol{\omega}$$
     代入任意有限二次型 $\mathbf{c}^\top\mathbf{K}\mathbf{c}$ 并交换有限求和与积分：
     $$\sum_{j,l=1}^n c_j c_l\,k(\mathbf{x}_j, \mathbf{x}_l) \;=\; \left(\frac{\sigma}{\sqrt{2\pi}}\right)^d \int_{\mathbb{R}^d} e^{-\frac{\sigma^2}{2}\|\boldsymbol{\omega}\|_2^2}\left|\sum_{j=1}^n c_j e^{i\boldsymbol{\omega}^\top\mathbf{x}_j}\right|^2 d\boldsymbol{\omega} \;\ge\; 0 \tag{32.7}$$
     **额外大礼（严格正定性 $\implies$ 高斯 RKHS 必为无穷维！）**：当 $\mathbf{x}_1,\dots,\mathbf{x}_n$ 两两互异时，复指数函数 $\{e^{i\boldsymbol{\omega}^\top\mathbf{x}_j}\}_{j=1}^n$ 在 $\mathbb{R}^d$ 上线性无关且连续，而被积权重 $e^{-\sigma^2\|\boldsymbol{\omega}\|^2/2} > 0$ 处处严格为正！故若非零 $\mathbf{c}$ 使积分（32.7）等于 $0$，必有 $\sum c_j e^{i\boldsymbol{\omega}^\top\mathbf{x}_j} \equiv 0$，导出 $\mathbf{c} = \mathbf{0}$ 矛盾！因此**高斯 RBF 核严格正定**——对任意大的 $n$，核截面 $\{k(\cdot, \mathbf{x}_1),\dots,k(\cdot, \mathbf{x}_n)\}$ 线性无关，立证**高斯 RKHS 必是无穷维空间**！$\blacksquare$
   *(顺便点亮著名的 **Bochner 定理**：连续平移不变核 $k(\mathbf{x}-\mathbf{y})$ 正定 $\iff$ 它是某个有限非负 Borel 测度的傅里叶变换！)*
4. **Laplace / 指数核**：$k(x, y) = e^{-|x - y|/\sigma}$（$x, y \in \mathbb{R}$）。由 Ch 27 例题 27.2 双边指数的傅里叶变换为处处为正的洛伦兹密度 $\hat{k}(\omega) = \frac{2\sigma}{1 + \sigma^2\omega^2} > 0$，由完全相同的 Bochner 积分式立证严格正定！
5. **Sobolev / Brownian 核**：$k(x, y) = \min(x, y)$（$x, y \in [0, 1]$）。注意 $\min(x, y) = \int_0^1 \mathbf{1}_{[0, x]}(t)\,\mathbf{1}_{[0, y]}(t)\,dt$ 恰是 $L^2[0,1]$ 中指示函数的内积，故立知严格正定（在 $(0, 1]$ 上）！见例题 32.1 完整解剖其 $H_0^1[0, 1]$ 导数内积！
6. **带限 $\mathrm{sinc}$ 核与 Whittaker-Shannon 采样定理（跨章梦幻闭环 Ch 27–28！）**：
   $$k_\Omega(x, y) \;:=\; \frac{\sin\big(\Omega(x - y)\big)}{\pi(x - y)} \;=\; \frac{1}{2\pi}\int_{-\Omega}^{\Omega} e^{i\omega(x - y)}\,d\omega$$
   显然正定！其 RKHS 恰是 **Paley-Wiener 带限空间 $PW_\Omega$**（傅里叶变换支集落在 $[-\Omega, \Omega]$ 内的 $L^2(\mathbb{R})$ 函数，配备普通 $L^2(\mathbb{R})$ 内积！）。由 Ch 28 Plancherel 定理，对任意 $f \in PW_\Omega$ 立刻验出再生性：
   $$\langle k_\Omega(\cdot, x), f\rangle_{L^2} \;=\; \frac{1}{2\pi}\int_{-\Omega}^\Omega \overline{e^{-i\omega x}}\,\hat{f}(\omega)\,d\omega \;=\; \frac{1}{2\pi}\int_{-\Omega}^\Omega \hat{f}(\omega)e^{i\omega x}\,d\omega \;=\; f(x)$$
   而且当采样步长 $T = \frac{\pi}{\Omega}$ 时，移位核序列 $e_n(x) := \sqrt{T}\,k_\Omega(x, nT)$ 构成 $PW_\Omega$ 的标准正交基（对应 $[-\Omega, \Omega]$ 上的标准傅里叶复指数基！），套用 Ch 31 希尔伯特基展开式 $f = \sum \langle e_n, f\rangle e_n$，**3 行直接导出信号处理第一圣杯——Whittaker-Shannon 采样定理**：
   $$f(x) \;=\; \sum_{n=-\infty}^\infty f(nT)\,\frac{\sin\big(\frac{\pi}{T}(x - nT)\big)}{\frac{\pi}{T}(x - nT)}$$

---

### 4.3 Moore-Aronszajn 定理（完整零跳步构造性证明！）

我们在定理 32.1 中已经看到：每个 RKHS 必诱导出唯一的正定核。现在回答最深刻的逆问题：**随便拿来一个满足定义 32.2 的正定核 $k$，是否一定能为它造出专属的 RKHS，且唯一？**

#### 定理 32.3（Moore-Aronszajn 定理）
设 $\mathcal{X}$ 是任意非空集合，$k: \mathcal{X} \times \mathcal{X} \to \mathbb{R}$ 是 $\mathcal{X}$ 上的任意**正定核**。则存在**唯一**一个定义在 $\mathcal{X}$ 上的函数希尔伯特空间 $\mathcal{H}_k$，使得 $k$ 恰好是 $\mathcal{H}_k$ 的再生核！

**【零跳步四步完整构造性证明——不藏任何细节！】**

- **第 1 步（建造砖块：有限线性组合预希尔伯特空间 $\mathcal{H}_0$）**：
  定义 $\mathcal{H}_0$ 为所有核截面的有限线性张成：
  $$\mathcal{H}_0 \;:=\; \mathrm{span}\big\{k(\cdot, x) : x \in \mathcal{X}\big\} \;=\; \left\{f(\cdot) = \sum_{i=1}^n a_i\,k(\cdot, x_i) \;:\; n \in \mathbb{N}_+,\; a_i \in \mathbb{R},\; x_i \in \mathcal{X}\right\}$$
  对两个元素 $f = \sum_{i=1}^n a_i k(\cdot, x_i)$ 与 $g = \sum_{j=1}^m b_j k(\cdot, y_j)$，尝试定义双线性形式：
  $$\langle f,\; g\rangle_0 \;:=\; \sum_{i=1}^n \sum_{j=1}^m a_i b_j\,k(x_i, y_j) \tag{32.8}$$

- **第 2 步（生死攸关的良定义性与正定内积检验！）**：
  *陷阱预警*：同一个函数 $f \in \mathcal{H}_0$ 可能有**多种不同的线性展开写法**（例如核截面之间线性相关时，$f = \sum a_i k_{x_i} = \sum \tilde{a}_l k_{\tilde{x}_l}$），怎么证明式（32.8）算出来的值不随展开写法改变？
  **绝妙观察**：改写式（32.8）为两种等价表达：
  $$\sum_{i=1}^n \sum_{j=1}^m a_i b_j\,k(x_i, y_j) \;=\; \sum_{i=1}^n a_i \underbrace{\left(\sum_{j=1}^m b_j k(x_i, y_j)\right)}_{=\; g(x_i)} \;=\; \sum_{j=1}^m b_j \underbrace{\left(\sum_{i=1}^n a_i k(y_j, x_i)\right)}_{=\; f(y_j)} \tag{32.9}$$
  - 如果换用 $g$ 的另一种展开写法 $\tilde{g} \equiv g$，中间式 $\sum_{i=1}^n a_i g(x_i)$ **只依赖函数 $g$ 的逐点取值**，与 $g$ 的展开系数毫无关系！
  - 同理，如果换用 $f$ 的另一种展开写法 $\tilde{f} \equiv f$，最右式 $\sum_{j=1}^m b_j f(y_j)$ **只依赖函数 $f$ 的逐点取值**，与 $f$ 的展开系数毫无关系！
  **因此 $\langle f, g\rangle_0$ 100% 良定义！** 且由（32.9）直接免费收获**预再生性**：对任意 $f \in \mathcal{H}_0$ 与 $x \in \mathcal{X}$，$\langle k(\cdot, x), f\rangle_0 = f(x)$！
  - **再证正定性**（$\langle f, f\rangle_0 = 0 \implies f \equiv 0$）：由 $k$ 是正定核，必有 $\langle f, f\rangle_0 = \sum_{i,j} a_i a_j k(x_i, x_j) \ge 0$（这是一个半内积，对任意实数 $t$ 展开 $\langle f + t k_x, f + t k_x\rangle_0 \ge 0$ 同样严格成立 Cauchy-Schwarz 不等式 $|\langle k_x, f\rangle_0|^2 \le \langle k_x, k_x\rangle_0 \langle f, f\rangle_0$！）。
    代入预再生性 $\langle k_x, f\rangle_0 = f(x)$ 立得：
    $$\forall x \in \mathcal{X}, \qquad |f(x)|^2 \;=\; |\langle k(\cdot, x), f\rangle_0|^2 \;\le\; k(x, x)\,\langle f, f\rangle_0 \tag{32.10}$$
    因此若 $\langle f, f\rangle_0 = 0$，则对**每一个** $x \in \mathcal{X}$ 必有 $f(x) = 0$，即 $f \equiv 0$！于是 $(\mathcal{H}_0, \langle\cdot,\cdot\rangle_0)$ 是货真价实的**内积空间**！

- **第 3 步（用真正的逐点极限函数做完备化，诞生 $\mathcal{H}_k$！）**：
  任取 $\mathcal{H}_0$ 中的柯西列 $\{f_n\}_{n=1}^\infty$。对每个固定点 $x \in \mathcal{X}$，把式（32.10）套在 $f_n - f_m \in \mathcal{H}_0$ 上：
  $$|f_n(x) - f_m(x)| \;\le\; \sqrt{k(x, x)}\,\|f_n - f_m\|_0 \;\xrightarrow{n,m\to\infty}\; 0 \tag{32.11}$$
  因此实数列 $\{f_n(x)\}$ 是 $\mathbb{R}$ 中的柯西列，存在**逐点极限函数** $f(x) := \lim_{n\to\infty} f_n(x)$！
  把所有这类来自 $\mathcal{H}_0$ 柯西列的逐点极限函数收集起来构成集合 $\mathcal{H}_k$：
  - 若两列 $\{f_n\}, \{g_n\} \subseteq \mathcal{H}_0$ 都是柯西列且收敛到同一个逐点函数 $f$，先检验其范数差极限：记 $h_n := f_n - g_n \in \mathcal{H}_0$（仍为柯西列且逐点趋于 $0$）。对任意固定 $m$，由式（32.9）展开 $\langle h_m, h_n\rangle_0 = \sum_{i} c_i^{(m)} h_n(x_i^{(m)}) \xrightarrow{n\to\infty} 0$！于是：
    $$\lim_{m\to\infty}\|h_m\|_0^2 \;=\; \lim_{m\to\infty}\lim_{n\to\infty}\big(\langle h_m, h_m - h_n\rangle_0 + \langle h_m, h_n\rangle_0\big) \;=\; \lim_{m\to\infty}\lim_{n\to\infty}\langle h_m, h_m - h_n\rangle_0 \;=\; 0$$
    （最后一步因 $| \langle h_m, h_m - h_n\rangle_0 | \le \|h_m\|_0 \|h_m - h_n\|_0$，其中 $\|h_m\|_0$ 有界而 $\|h_m - h_n\|_0 \to 0$！）
  - 这瞬间证明了：在 $\mathcal{H}_k$ 上定义内积 $\langle f, g\rangle_{\mathcal{H}_k} := \lim_{n\to\infty}\langle f_n, g_n\rangle_0$ **完全良定义、满足正定内积公理、且对每个 $f \in \mathcal{H}_k$ 完美继承再生性**：
    $$\langle k(\cdot, x), f\rangle_{\mathcal{H}_k} \;=\; \lim_{n\to\infty}\langle k(\cdot, x), f_n\rangle_0 \;=\; \lim_{n\to\infty} f_n(x) \;=\; f(x)$$
  - **证完备性**：$\mathcal{H}_0$ 在 $\mathcal{H}_k$ 中稠密，故对 $\mathcal{H}_k$ 中任意柯西列 $\{u_n\}$，可对每个 $n$ 挑 $f_n \in \mathcal{H}_0$ 使 $\|u_n - f_n\|_{\mathcal{H}_k} < 1/n$；于是 $\{f_n\}$ 是 $\mathcal{H}_0$ 柯西列，按定义在 $\mathcal{H}_k$ 中收敛于某 $u \in \mathcal{H}_k$，从而 $u_n \to u \in \mathcal{H}_k$！故 $\mathcal{H}_k$ 是以 $k$ 为再生核的希尔伯特空间！

- **第 4 步（唯一性）**：
  设 $\tilde{\mathcal{H}}$ 是另一个以 $k$ 为再生核的 RKHS。首先 $\mathcal{H}_0 \subseteq \tilde{\mathcal{H}}$，且由再生性在 $\mathcal{H}_0$ 上两套内积完全相等（$\langle f, g\rangle_{\tilde{\mathcal{H}}} = \sum a_i b_j k(x_i, y_j) = \langle f, g\rangle_0$）。于是 $\mathcal{H}_k = \overline{\mathcal{H}_0}^{\tilde{\mathcal{H}}} \subseteq \tilde{\mathcal{H}}$ 是 $\tilde{\mathcal{H}}$ 的闭子空间！最后对任意 $h \in \mathcal{H}_k^\perp \subseteq \tilde{\mathcal{H}}$ 与任意 $x \in \mathcal{X}$，因 $k(\cdot, x) \in \mathcal{H}_0 \subseteq \mathcal{H}_k$，由再生性立得 $h(x) = \langle k(\cdot, x), h\rangle_{\tilde{\mathcal{H}}} = 0 \implies h \equiv 0$！由 Ch 31 定理 31.2，**$\tilde{\mathcal{H}} = \mathcal{H}_k \oplus \{0\} = \mathcal{H}_k$**，集合与内积 100% 同一！$\blacksquare$

---

### 4.4 Mercer 定理与 RKHS 的特征函数椭圆体刻画

Moore-Aronszajn 定理从抽象集合出发建好了 RKHS，但当 $\mathcal{X} \subset \mathbb{R}^d$ 是**紧集**且 $k$ 是**连续对称正定核**时，我们可以借助 **Ch 31 的紧自伴算子谱定理**打开 RKHS 的内部引擎盖，看见它最震撼的谱几何结构！

设 $\mathcal{X} \subset \mathbb{R}^d$ 为非空紧集（例如闭区间 $[a, b]$），$k \in C(\mathcal{X}\times\mathcal{X})$ 是连续对称正定核。在 $L^2(\mathcal{X})$ 上定义积分算子：
$$(T_k f)(x) \;:=\; \int_{\mathcal{X}} k(x, y)\,f(y)\,dy \tag{32.12}$$
因为 $k$ 在紧集 $\mathcal{X}\times\mathcal{X}$ 上连续必有界，故 $k \in L^2(\mathcal{X}\times\mathcal{X})$，$T_k$ 是 **Hilbert-Schmidt 紧自伴算子**！且对任意 $f \in C(\mathcal{X})$，将积分写成 Riemann 和极限并套用 $k$ 的正定性，立知 $\langle f, T_k f\rangle_{L^2} = \iint_{\mathcal{X}\times\mathcal{X}} f(x)k(x,y)f(y)\,dx\,dy \ge 0$（正算子！）。
由 **Ch 31 定理 31.8（紧自伴算子谱定理）**，$T_k$ 拥有至多可数个严格正特征值 $\lambda_1 \ge \lambda_2 \ge \cdots > 0$（若无穷个则 $\lambda_n \to 0$）及对应的 $L^2(\mathcal{X})$ 标准正交特征函数 $\{e_n\}$，且每个特征函数 $e_n(x) = \frac{1}{\lambda_n}\int_{\mathcal{X}} k(x, y)e_n(y)\,dy$ **自动连续**（$e_n \in C(\mathcal{X})$）！

#### 定理 32.4（Mercer 特征函数展开定理）
在上述条件下，正定核 $k(x, y)$ 具有如下特征函数展开：
$$k(x, y) \;=\; \sum_{n=1}^\infty \lambda_n\,e_n(x)\,e_n(y) \tag{32.13}$$
且右端级数在紧集 $\mathcal{X} \times \mathcal{X}$ 上**绝对且一致收敛**！

**【核心无跳步证明脉络（Dini 单调一致收敛 + Cauchy-Schwarz！）】**
1. **残余核依然连续正定**：对任意 $N \ge 1$，记残余核 $r_N(x, y) := k(x, y) - \sum_{n=1}^N \lambda_n e_n(x) e_n(y)$。由 Ch 31 谱分解，对应的积分算子 $T_{r_N} = T_k - \sum_{n=1}^N \lambda_n e_n\langle e_n, \cdot\rangle$ 限制在残余特征空间上仍具有非负特征值 $\lambda_{N+1}, \lambda_{N+2}, \dots \ge 0$，故对一切 $f \in C(\mathcal{X})$ 有 $\iint f(x) r_N(x, y) f(y)\,dx\,dy \ge 0$！
2. **对角线非负（$r_N(x, x) \ge 0$）**：反证！若某点 $x_0$ 满足 $r_N(x_0, x_0) < 0$，由连续性存在 $x_0$ 的邻域 $U$ 使 $r_N(x, y) < 0$（$\forall x, y \in U$）；取支集在 $U$ 内的非负非零连续函数 $f$ 代入即得 $\iint f(x)r_N(x, y)f(y)\,dx\,dy < 0$，矛盾！因此对一切 $x \in \mathcal{X}$ 与 $N \ge 1$ 恒有：
   $$\sum_{n=1}^N \lambda_n e_n(x)^2 \;\le\; k(x, x) \tag{32.14}$$
3. **对角线逐点收敛 + Dini 定理秒证一致收敛**：记单调非减的非负连续函数列 $s_N(x) := \sum_{n=1}^N \lambda_n e_n(x)^2 \le k(x, x)$。对任意 $x, y$，先用实数 Cauchy-Schwarz 控住非对角尾和：
   $$\sum_{n=N+1}^M \lambda_n |e_n(x)\,e_n(y)| \;\le\; \left(\sum_{n=N+1}^M \lambda_n e_n(x)^2\right)^{1/2}\left(\sum_{n=N+1}^M \lambda_n e_n(y)^2\right)^{1/2} \;\le\; \sqrt{k(x, x)}\left(\sum_{n=N+1}^M \lambda_n e_n(y)^2\right)^{1/2} \tag{32.15}$$
   这立即说明级数 $\sum_{n=1}^\infty \lambda_n e_n(x) e_n(y)$ 绝对收敛，且对固定 $y$ 关于 $x$ 一致收敛于连续函数 $h_y(x)$；同时在 $L^2(\mathcal{X})$ 中它与 $k(\cdot, y)$ 有完全相同的正交展开系数 $\lambda_n e_n(y)$（在 $(\ker T_k)^\perp$ 上吻合，且若 $r_\infty(x,x) := k(x,x) - \sum \lambda_n e_n(x)^2 > 0$ 则会与 $\int r_\infty(x,x)\,dx = \mathrm{tr}(T_k) - \sum\lambda_n = 0$ 或残余算子恒零矛盾），故逐点精确成立 $s_N(x) \uparrow k(x, x)$！
   **关键一击（Dini 定理）**：在紧集 $\mathcal{X}$ 上，单调递增的连续函数列 $s_N(x)$ 逐点收敛于连续函数 $k(x, x)$，则**必然一致收敛**！最后再把对角线一致收敛 $\sup_{y\in\mathcal{X}} \sum_{n=N+1}^M \lambda_n e_n(y)^2 \to 0$ 代回（32.15），即证 $\sum \lambda_n e_n(x) e_n(y)$ 在整个紧集 $\mathcal{X}\times\mathcal{X}$ 上**绝对且一致收敛**于 $k(x, y)$！$\blacksquare$

#### 定理 32.5（Mercer 视角下的 RKHS 精确构造与椭圆体范数公式！）
在 Mercer 定理条件下，以 $k$ 为再生核的唯一 RKHS $\mathcal{H}_k$ 精确等于：
$$\mathcal{H}_k \;=\; \left\{f(x) = \sum_{n=1}^\infty c_n e_n(x) \;:\; \sum_{n=1}^\infty \frac{c_n^2}{\lambda_n} < \infty\right\} \tag{32.16}$$
配备内积与范数：
$$\langle f,\; g\rangle_{\mathcal{H}_k} \;=\; \sum_{n=1}^\infty \frac{c_n d_n}{\lambda_n}, \qquad \|f\|_{\mathcal{H}_k}^2 \;=\; \sum_{n=1}^\infty \frac{c_n^2}{\lambda_n} \tag{32.17}$$
*(其中 $f = \sum c_n e_n,\; g = \sum d_n e_n$。一秒验完再生性：因 $k(\cdot, x) = \sum_{n=1}^\infty \big(\lambda_n e_n(x)\big) e_n(\cdot)$，先验它确实落在 $\mathcal{H}_k$ 内：$\|k(\cdot, x)\|_{\mathcal{H}_k}^2 = \sum \frac{(\lambda_n e_n(x))^2}{\lambda_n} = \sum \lambda_n e_n(x)^2 = k(x, x) < \infty$！再算内积：$\langle k(\cdot, x), f\rangle_{\mathcal{H}_k} = \sum_{n=1}^\infty \frac{(\lambda_n e_n(x))\,c_n}{\lambda_n} = \sum_{n=1}^\infty c_n e_n(x) = f(x)$——$\lambda_n$ 分子分母完美约消，再配合 Moore-Aronszajn 唯一性直接封神！)* $\blacksquare$

---

### 4.5 表示定理（Representer Theorem — 纯泛函完整证明！）

现在迎来第 7 卷的最高潮！为什么无穷维函数空间上的带惩罚变分优化，竟然能无损塌缩成有限维线性组合？

#### 定理 32.6（广义表示定理，Generalized Representer Theorem — Kimeldorf-Wahba / Schölkopf-Herbrich-Smola）
设 $\mathcal{H}_k$ 是任意非空集合 $\mathcal{X}$ 上以正定核 $k$ 为再生核的 RKHS，给定任意有限点集 $\{x_1, \dots, x_n\} \subseteq \mathcal{X}$：
- 设 $L: \mathbb{R}^n \to \mathbb{R} \cup \{+\infty\}$ 是**任意**只依赖函数在这 $n$ 个点上取值的目标泛函（**完全不需要凸性、连续性或可微性！**）；
- 设 $\Omega: [0, \infty) \to \mathbb{R}$ 是**严格单调递增**函数（例如 $\Omega(r) = \lambda r^2$，其中 $\lambda > 0$）。

考察无穷维希尔伯特空间 $\mathcal{H}_k$ 上的变分极小化问题：
$$\min_{f \in \mathcal{H}_k} \; J(f) \;:=\; L\big(f(x_1), f(x_2), \dots, f(x_n)\big) + \Omega\big(\|f\|_{\mathcal{H}_k}\big) \tag{32.18}$$
则：**式（32.18）的每一个全局极小值解 $f^* \in \mathcal{H}_k$（只要存在）必然具有如下有限线性组合形式**：
$$f^*(x) \;=\; \sum_{i=1}^n \alpha_i\,k(x, x_i) \qquad (\alpha_1, \dots, \alpha_n \in \mathbb{R}) \tag{32.19}$$
*(注：若 $\Omega$ 仅是单调非减而非严格递增，则“至少存在一个”极小值解具有式 32.19 形式！)*

**【零跳步 5 行传世证明（Ch 31 正交投影 + RKHS 再生性的完美合奏！）】**
1. 定义有限维线性子空间：
   $$M \;:=\; \mathrm{span}\big\{k(\cdot, x_1),\; k(\cdot, x_2),\; \dots,\; k(\cdot, x_n)\big\} \;\subseteq\; \mathcal{H}_k$$
   因为 $\dim M \le n < \infty$，有限维子空间必完备，由 Ch 30 命题 30.1 知 **$M$ 必是 $\mathcal{H}_k$ 的闭子空间**！
2. 任取 $f \in \mathcal{H}_k$。由 **Ch 31 定理 31.2（闭子空间正交投影定理）**，存在唯一正交分解：
   $$f \;=\; f_\parallel + f_\perp, \qquad f_\parallel \in M,\quad f_\perp \in M^\perp$$
3. **检验第一项 $L$（观测点取值纹丝不动！）**：对每一个 $i \in \{1, \dots, n\}$，因为 $k(\cdot, x_i) \in M$ 且 $f_\perp \in M^\perp$，利用 **再生性（32.2）** 立得：
   $$f_\perp(x_i) \;=\; \big\langle k(\cdot, x_i),\; f_\perp\big\rangle_{\mathcal{H}_k} \;=\; 0 \;\implies\; f(x_i) \;=\; f_\parallel(x_i) + f_\perp(x_i) \;=\; f_\parallel(x_i)$$
   因此 $L\big(f(x_1),\dots,f(x_n)\big) = L\big(f_\parallel(x_1),\dots,f_\parallel(x_n)\big)$ 完全相等！
4. **检验第二项 $\Omega$（正交分量白白抬高范数！）**：因 $f_\parallel \perp f_\perp$，由勾股定理：
   $$\|f\|_{\mathcal{H}_k}^2 \;=\; \|f_\parallel\|_{\mathcal{H}_k}^2 + \|f_\perp\|_{\mathcal{H}_k}^2 \;\ge\; \|f_\parallel\|_{\mathcal{H}_k}^2$$
   当 $f_\perp \neq 0$ 时严格有 $\|f\|_{\mathcal{H}_k} > \|f_\parallel\|_{\mathcal{H}_k}$；结合 $\Omega$ **严格单调递增**，立得：
   $$f_\perp \neq 0 \;\implies\; \Omega\big(\|f_\parallel\|_{\mathcal{H}_k}\big) \;<\; \Omega\big(\|f\|_{\mathcal{H}_k}\big) \;\implies\; J(f_\parallel) \;<\; J(f)$$
5. 因此，任何极小值解 $f^*$ 绝不可能含有非零垂直分量，必有 $f^*_\perp = 0$，即 $f^* = f^*_\parallel \in M = \mathrm{span}\{k(\cdot, x_1),\dots,k(\cdot, x_n)\}$！$\blacksquare$

#### 推论 32.1（二次变分极小化的一键闭式解）
特别地，给定观测值向量 $\mathbf{y} = (y_1, \dots, y_n)^\top \in \mathbb{R}^n$ 与惩罚参数 $\lambda > 0$，考察无穷维二次变分问题：
$$\min_{f \in \mathcal{H}_k}\; \left\{\sum_{i=1}^n \big(f(x_i) - y_i\big)^2 + \lambda\,\|f\|_{\mathcal{H}_k}^2\right\} \tag{32.20}$$
记 Gram 矩阵 $\mathbf{K} = [k(x_i, x_j)] \in \mathbb{S}_+^n$。将式（32.19）$f = \sum_{j=1}^n \alpha_j k(\cdot, x_j)$ 代入，注意函数在 $n$ 点的取值向量即 $\mathbf{K}\boldsymbol{\alpha}$，而 RKHS 范数平方即 $\|f\|_{\mathcal{H}_k}^2 = \boldsymbol{\alpha}^\top\mathbf{K}\boldsymbol{\alpha}$！于是无穷维问题（32.20）**100% 无损等价于** $n$ 维二次函数极小化：
$$\min_{\boldsymbol{\alpha}\in\mathbb{R}^n}\; \tilde{J}(\boldsymbol{\alpha}) \;=\; \|\mathbf{K}\boldsymbol{\alpha} - \mathbf{y}\|_2^2 + \lambda\,\boldsymbol{\alpha}^\top\mathbf{K}\boldsymbol{\alpha}$$
对 $\boldsymbol{\alpha}$ 求梯度并令其为零（Ch 23 矩阵微积分！）：
$$\nabla_{\boldsymbol{\alpha}} \tilde{J}(\boldsymbol{\alpha}) \;=\; 2\mathbf{K}(\mathbf{K}\boldsymbol{\alpha} - \mathbf{y}) + 2\lambda\mathbf{K}\boldsymbol{\alpha} \;=\; 2\mathbf{K}\big((\mathbf{K} + \lambda\mathbf{I}_n)\boldsymbol{\alpha} - \mathbf{y}\big) \;=\; \mathbf{0}$$
因为 $\mathbf{K} \succeq \mathbf{O}$ 且 $\lambda > 0$，矩阵 **$\mathbf{K} + \lambda\mathbf{I}_n \succ \mathbf{O}$ 严格正定必可逆！** 从而唯一最优解 $f^*(x) = \sum_{i=1}^n \alpha_i^* k(x, x_i)$ 的系数闭式解为：
$$\boldsymbol{\alpha}^* \;=\; (\mathbf{K} + \lambda\mathbf{I}_n)^{-1}\mathbf{y} \tag{32.21}$$
*(注：即便 $\mathbf{K}$ 奇异，$\mathbf{K}(\mathbf{K}+\lambda\mathbf{I})^{-1}\mathbf{y}$ 与函数 $f^*$ 依然严格唯一！)*

---

## 5. 经典手算例题精讲（Worked Examples）

### 例题 32.1（证明 Sobolev 空间 $H_0^1[0, 1]$ 是以 $k(x, y) = \min(x, y)$ 为再生核的 RKHS，并与 Mercer 谱完美闭环！）
考察定义在 $[0, 1]$ 上、满足左端点钉零 $f(0) = 0$ 且导数平方可积的绝对连续函数空间：
$$H_0^1[0, 1] \;:=\; \left\{f: [0, 1] \to \mathbb{R} \;\big|\; f(0) = 0,\; f(x) = \int_0^x f'(t)\,dt,\; f' \in L^2[0, 1]\right\}$$
赋予导数内积 $\langle f, g\rangle_{H_0^1} := \int_0^1 f'(t)\,g'(t)\,dt$（因 $f(0)=0$，易验它与 $L^2[0,1]$ 等距同构，故必完备为 Hilbert 空间！）。
1. 零跳步验证二元函数 $k(x, y) = \min(x, y)$ 精确满足 $H_0^1[0, 1]$ 的两条再生核公理，并顺手读出逐点上界 $|f(x)| \le \sqrt{x}\,\|f'\|_{L^2}$；
2. 结合 Ch 31 例题 31.3 中 $\min(x, y)$ 的 Mercer 特征对 $\lambda_n = \omega_n^{-2},\; e_n(t) = \sqrt{2}\sin(\omega_n t)$（$\omega_n = (n-\frac{1}{2})\pi$），交叉验证 Mercer 范数公式（32.17）$\sum c_n^2/\lambda_n$ 与导数能量 $\int_0^1 (f'(t))^2\,dt$ 完全相等！

**【零跳步详解】**
1. **直接验再生核公理**：
   - 固定 $x \in [0, 1]$，考察核截面函数 $k_x(t) := \min(t, x) = \begin{cases} t, & 0 \le t \le x \\ x, & x < t \le 1\end{cases}$。显然 $k_x(0) = 0$，且它在 $[0, 1]$ 上几乎处处可微，导数为阶跃指示函数：
     $$k_x'(t) \;=\; \mathbf{1}_{[0, x]}(t) \;\in\; L^2[0, 1]$$
     验证恢复：$k_x(s) = \int_0^s \mathbf{1}_{[0, x]}(t)\,dt = \min(s, x)$，故 $k_x \in H_0^1[0, 1]$！
   - **验再生性**：对任意 $f \in H_0^1[0, 1]$，直接代入内积并调用微积分基本定理：
     $$\langle k_x,\; f\rangle_{H_0^1} \;=\; \int_0^1 k_x'(t)\,f'(t)\,dt \;=\; \int_0^1 \mathbf{1}_{[0, x]}(t)\,f'(t)\,dt \;=\; \int_0^x f'(t)\,dt \;=\; f(x) - \underbrace{f(0)}_{=\,0} \;=\; f(x)$$
     两条公理 100% 精准满足！由式（32.4）免费收获逐点控制界 $|f(x)| \le \sqrt{k(x, x)}\|f\|_{H_0^1} = \sqrt{x}\,\|f'\|_{L^2}$！
2. **与 Mercer 谱公式的梦幻闭环**：
   对任意 $f = \sum_{n=1}^\infty c_n e_n \in H_0^1[0, 1]$，逐项求导得 $f'(t) = \sum_{n=1}^\infty c_n \omega_n\,\sqrt{2}\cos(\omega_n t)$。注意 $\{\sqrt{2}\cos(\omega_n t)\}_{n=1}^\infty$ 同样构成 $L^2[0, 1]$ 的标准正交基！由 Ch 31 Parseval 恒等式：
   $$\|f\|_{H_0^1}^2 \;=\; \int_0^1 |f'(t)|^2\,dt \;=\; \sum_{n=1}^\infty |c_n\,\omega_n|^2 \;=\; \sum_{n=1}^\infty \frac{|c_n|^2}{1/\omega_n^2} \;=\; \sum_{n=1}^\infty \frac{|c_n|^2}{\lambda_n}$$
   **微分几何的“导数平方能量”与 Mercer 谱定理的“$\sum c_n^2/\lambda_n$”竟然是同一枚硬币的正反两面！** $\blacksquare$

---

### 例题 32.2（二次多项式核显式特征映射 vs 非正定顶帽核反例！）
1. 写出 $\mathbb{R}^2$ 上非齐次二次多项式核 $k(\mathbf{x}, \mathbf{y}) = (1 + \mathbf{x}^\top\mathbf{y})^2$ 的显式有限维特征映射 $\Phi: \mathbb{R}^2 \to \mathbb{R}^6$，验证 $k(\mathbf{x}, \mathbf{y}) = \Phi(\mathbf{x})^\top\Phi(\mathbf{y})$；
2. 某人凭直觉定义了一维“截断邻域相似性核”（顶帽核）：$k_{\text{box}}(x, y) := \mathbf{1}_{|x - y| \le 1}$（两点距离不超过 $1$ 记相似度为 $1$，否则记 $0$）。请证明它**不是正定核**！

**【零跳步详解】**
1. 直接展开平方：
   $$\begin{aligned}
   (1 + x_1 y_1 + x_2 y_2)^2 &\;=\; 1 + 2x_1 y_1 + 2x_2 y_2 + x_1^2 y_1^2 + 2x_1 x_2 y_1 y_2 + x_2^2 y_2^2 \\
   &\;=\; \big(1, \sqrt{2}x_1, \sqrt{2}x_2, x_1^2, \sqrt{2}x_1 x_2, x_2^2\big) \cdot \big(1, \sqrt{2}y_1, \sqrt{2}y_2, y_1^2, \sqrt{2}y_1 y_2, y_2^2\big)^\top
   \end{aligned}$$
   故显式特征映射为 $\Phi(\mathbf{x}) = (1,\; \sqrt{2}x_1,\; \sqrt{2}x_2,\; x_1^2,\; \sqrt{2}x_1 x_2,\; x_2^2)^\top \in \mathbb{R}^6$！（注意混合项里的 $\sqrt{2}$ 因子万万不能丢！）
2. **一击戳穿顶帽核非正定**：取三个有序实数点 $x_1 = 0,\; x_2 = 0.8,\; x_3 = 1.6$。两两间距：$|x_1 - x_2| = 0.8 \le 1$，$|x_2 - x_3| = 0.8 \le 1$，但 $|x_1 - x_3| = 1.6 > 1$！于是 $3\times 3$ Gram 矩阵为：
   $$\mathbf{K} \;=\; \begin{bmatrix} 1 & 1 & 0 \\ 1 & 1 & 1 \\ 0 & 1 & 1 \end{bmatrix}$$
   求特征多项式：$\det(\lambda\mathbf{I}_3 - \mathbf{K}) = (\lambda - 1)\big[(\lambda - 1)^2 - 2\big] = 0$，三个特征值为 $\lambda = 1,\; 1 + \sqrt{2},\; \mathbf{1 - \sqrt{2} \approx -0.4142 < 0}$！
   *(直接验二次型：取 $\mathbf{c} = (1, -1, 1)^\top$，得 $\mathbf{c}^\top\mathbf{K}\mathbf{c} = 1 + 1 + 1 - 2 - 2 = \mathbf{-1 < 0}$！)*
   **教训**：对称且非负的相似性函数**绝不自动是正定核**！原因直观上对应着 Bochner 定理：顶帽函数 $\mathbf{1}_{|t|\le 1}$ 的傅里叶变换是 $\frac{2\sin\omega}{\omega}$，它在高频段剧烈震荡取**负值**！$\blacksquare$

---

### 例题 32.3（无穷维 RKHS 变分极小化实战：三点精确 Sobolev 插值竟是折线样条！）
在例题 32.1 的 Sobolev RKHS $\mathcal{H}_k = H_0^1[0, 1]$（再生核 $k(x, y) = \min(x, y)$）中，给定三个观测点 $(x_1, y_1) = (0.2, 0.5)$、$(x_2, y_2) = (0.5, 1.2)$、$(x_3, y_3) = (0.8, 0.4)$，求解最小范数精确插值问题：
$$\min_{f \in H_0^1[0, 1]} \int_0^1 \big(f'(t)\big)^2\,dt \qquad \text{s.t.}\quad f(0.2)=0.5,\; f(0.5)=1.2,\; f(0.8)=0.4$$
1. 写出 $3\times 3$ Gram 矩阵 $\mathbf{K}$ 并手算其精确逆矩阵 $\mathbf{K}^{-1}$（发现惊人的三对角结构！）；
2. 求出表示定理系数 $\boldsymbol{\alpha}^* = \mathbf{K}^{-1}\mathbf{y}$ 与显式函数 $f^*(x) = \sum_{i=1}^3 \alpha_i^* \min(x, x_i)$，画出并阐明其几何形状与最小范数平方 $\|f^*\|_{H_0^1}^2$！

**【零跳步详解】**
1. 写出 Gram 矩阵 $\mathbf{K} = [\min(x_i, x_j)]$：
   $$\mathbf{K} \;=\; \begin{bmatrix} 0.2 & 0.2 & 0.2 \\ 0.2 & 0.5 & 0.5 \\ 0.2 & 0.5 & 0.8 \end{bmatrix} \;=\; \frac{1}{10}\begin{bmatrix} 2 & 2 & 2 \\ 2 & 5 & 5 \\ 2 & 5 & 8 \end{bmatrix}$$
   做简单行消元（$R_3 \leftarrow R_3 - R_2,\; R_2 \leftarrow R_2 - R_1$）瞬间化为上三角并反解逆矩阵：
   $$\mathbf{K}^{-1} \;=\; \begin{bmatrix} \frac{1}{0.2} + \frac{1}{0.3} & -\frac{1}{0.3} & 0 \\[4pt] -\frac{1}{0.3} & \frac{1}{0.3} + \frac{1}{0.3} & -\frac{1}{0.3} \\[4pt] 0 & -\frac{1}{0.3} & \frac{1}{0.3} \end{bmatrix} \;=\; \begin{bmatrix} \frac{25}{3} & -\frac{10}{3} & 0 \\[4pt] -\frac{10}{3} & \frac{20}{3} & -\frac{10}{3} \\[4pt] 0 & -\frac{10}{3} & \frac{10}{3} \end{bmatrix}$$
   *(震撼洞察：$\mathbf{K}^{-1}$ 竟然是一个**严格三对角二阶有限差分矩阵**——恰印证了核 $\min(x,y)$ 是二阶微分算子 $-\frac{d^2}{dx^2}$ 的 Green 逆核！)*
2. 计算系数 $\boldsymbol{\alpha}^* = \mathbf{K}^{-1}\begin{bmatrix}0.5\\ 1.2\\ 0.4\end{bmatrix}$：
   - $\alpha_1^* = \frac{25}{3}\cdot\frac{1}{2} - \frac{10}{3}\cdot\frac{6}{5} = \frac{25}{6} - 4 = \mathbf{\frac{1}{6}}$；
   - $\alpha_2^* = -\frac{10}{3}\cdot\frac{1}{2} + \frac{20}{3}\cdot\frac{6}{5} - \frac{10}{3}\cdot\frac{2}{5} = -\frac{5}{3} + 8 - \frac{4}{3} = \mathbf{5}$；
   - $\alpha_3^* = -\frac{10}{3}\cdot\frac{6}{5} + \frac{10}{3}\cdot\frac{2}{5} = -4 + \frac{4}{3} = \mathbf{-\frac{8}{3}}$！
   检查 $f^*(x) = \frac{1}{6}\min(x, 0.2) + 5\min(x, 0.5) - \frac{8}{3}\min(x, 0.8)$ 在四个区间的斜率：
   - $x \in [0, 0.2]$：斜率 $= \frac{1}{6} + 5 - \frac{8}{3} = \frac{5}{2} = \frac{0.5 - 0}{0.2 - 0}$（直连 $(0,0)$ 到 $(0.2, 0.5)$！）；
   - $x \in [0.2, 0.5]$：斜率 $= 5 - \frac{8}{3} = \frac{7}{3} = \frac{1.2 - 0.5}{0.5 - 0.2}$（直连 $(0.2, 0.5)$ 到 $(0.5, 1.2)$！）；
   - $x \in [0.5, 0.8]$：斜率 $= -\frac{8}{3} = \frac{0.4 - 1.2}{0.8 - 0.5}$（直连 $(0.5, 1.2)$ 到 $(0.8, 0.4)$！）；
   - $x \in [0.8, 1.0]$：斜率 $= \mathbf{0}$（保持水平常数 $f^*(x) \equiv 0.4$，一毫多余导数能量也不浪费！）。
   最后核验最小 RKHS 范数平方：
   $$\|f^*\|_{H_0^1}^2 \;=\; (\boldsymbol{\alpha}^*)^\top\mathbf{K}\boldsymbol{\alpha}^* \;=\; (\boldsymbol{\alpha}^*)^\top\mathbf{y} \;=\; \frac{1}{6}\cdot\frac{1}{2} + 5\cdot\frac{6}{5} - \frac{8}{3}\cdot\frac{2}{5} \;=\; \frac{1}{12} + 6 - \frac{16}{15} \;=\; \mathbf{\frac{301}{60}} \;\approx\; 5.0167$$
   与分段斜率积分 $\left(\frac{5}{2}\right)^2(0.2) + \left(\frac{7}{3}\right)^2(0.3) + \left(-\frac{8}{3}\right)^2(0.3) = \frac{5}{4} + \frac{49}{30} + \frac{64}{30} = \frac{301}{60}$ 严丝合缝零误差！$\blacksquare$

---

## 6. Python 可视化与数值/符号验证（Code & Visualization）

我们在 `mathexpert` 环境中运行 [`scripts/ch32_positive_definite_kernels_mercer_rkhs.py`](../scripts/ch32_positive_definite_kernels_mercer_rkhs.py)，通过 `SymPy` 与 `NumPy` 完成了全章符号与数值双校验（多项式核展开残差 `0`、Sobolev 三对角逆阵与折线导数能量差 `0`、高斯 RBF 核 22 项 Mercer 展开一致重构最大误差 `3.125e-13` 且迹和精确吻合 `2.000000000000`、表示定理垂直分量 $f_\perp$ 观测点最大偏差 `1.110e-16`！），生成两张全景教学配图：

1. **图 1（`assets/ch32_mercer_spectrum_and_kernel_gallery.png`）**：清晰呈现高斯 RBF 核的前 5 阶 Mercer 正交特征函数、四大核函数特征值衰减阶梯对决（超指数 vs $O(n^{-4})$ vs $O(n^{-2})$）、不同核 RKHS 单位球面（$\|f\|_{\mathcal{H}}=1$）函数的光滑度视觉对比（且全部稳稳锁在 $[-1, 1]$ 逐点包络内！），以及正定高斯核与非正定顶帽核 $\mathbf{1}_{|x-y|\le 1}$ Gram 特征值谱的鲜明对照！
2. **图 2（`assets/ch32_reproducing_property_and_representer.png`）**：直观展现 RKHS 核截面拼图几何、例题 32.3 Sobolev 核最优折线样条与正则化演化、高斯 RBF 核表示定理闭式解随 $\lambda$ 的平滑演化，以及表示定理 5 行证明的肉眼实景——垂直分量 $f_\perp \in M^\perp$ 精准穿过全部观测点零位却严格抬高 RKHS 范数！

![第 32 章核心直觉（一）：正定核、Mercer 特征分解与 RKHS 函数光滑度谱系](../assets/ch32_mercer_spectrum_and_kernel_gallery.png)

![第 32 章核心直觉（二）：再生性、Sobolev 样条与表示定理的纯泛函几何](../assets/ch32_reproducing_property_and_representer.png)

完整可独立运行的 Python 脚本如下（已实测通过，零报错、零乱码）：

```python
"""
第 32 章：正定核、Mercer 定理与再生核希尔伯特空间（RKHS）— 符号/数值验证与高清可视化脚本

生成图像：
1. assets/ch32_mercer_spectrum_and_kernel_gallery.png
2. assets/ch32_reproducing_property_and_representer.png

运行环境：conda activate mathexpert
"""

import numpy as np
import sympy as sp
import matplotlib.pyplot as plt

from plot_style import apply_style, save_fig, PALETTE

# ===================== 可调参数区 =====================
RNG_SEED = 2027
MERCER_N_QUAD = 160     # Gauss-Legendre Nyström 离散节点数
RBF_SIGMA = 0.35        # 高斯 RBF 核尺度参数 sigma
LAPLACE_SIGMA = 0.50    # Laplace 核尺度参数
MATERN_L = 0.35         # Matérn-3/2 核尺度参数
# =====================================================


def k_rbf(x: np.ndarray, y: np.ndarray, sigma: float = RBF_SIGMA) -> np.ndarray:
    """高斯 RBF 核：k(x, y) = exp(-(x - y)^2 / (2 * sigma^2))。"""
    return np.exp(-0.5 * ((x[:, None] - y[None, :]) / sigma) ** 2)


def k_matern32(x: np.ndarray, y: np.ndarray, ell: float = MATERN_L) -> np.ndarray:
    """Matérn-3/2 核：k(x, y) = (1 + sqrt(3)|x-y|/ell) * exp(-sqrt(3)|x-y|/ell)。"""
    r = np.sqrt(3.0) * np.abs(x[:, None] - y[None, :]) / ell
    return (1.0 + r) * np.exp(-r)


def k_laplace(x: np.ndarray, y: np.ndarray, sigma: float = LAPLACE_SIGMA) -> np.ndarray:
    """Laplace / 指数核：k(x, y) = exp(-|x - y| / sigma)。"""
    return np.exp(-np.abs(x[:, None] - y[None, :]) / sigma)


def k_sobolev(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Sobolev H_0^1[0, 1] / Brownian 核：k(x, y) = min(x, y)。"""
    return np.minimum(x[:, None], y[None, :])


def mercer_nystrom(kernel_fn, a: float, b: float, n_quad: int = MERCER_N_QUAD):
    """Gauss-Legendre 对称加权 Nyström 法求解紧自伴积分算子 Mercer 特征值与标准正交特征函数。"""
    nodes_ref, weights_ref = np.polynomial.legendre.leggauss(n_quad)
    xs = 0.5 * (b - a) * nodes_ref + 0.5 * (a + b)
    ws = 0.5 * (b - a) * weights_ref
    K = kernel_fn(xs, xs)
    sw = np.sqrt(ws)
    A = 0.5 * (((sw[:, None] * K) * sw[None, :]) + ((sw[:, None] * K) * sw[None, :]).T)
    eigvals, eigvecs = np.linalg.eigh(A)
    idx = np.argsort(eigvals)[::-1]
    eigvals, eigvecs = eigvals[idx], eigvecs[:, idx]
    efuncs = eigvecs / sw[:, None]
    for j in range(efuncs.shape[1]):
        if efuncs[-1, j] < 0:
            efuncs[:, j] *= -1.0
    return xs, ws, eigvals, efuncs


def run_symbolic_and_numeric_verifications() -> None:
    """运行本章核心例题与定理的 SymPy 符号与 NumPy 数值双校验。"""
    print("=" * 74)
    print("第 32 章：正定核、Mercer 定理与再生核希尔伯特空间（RKHS）— 符号与数值验证")
    print("=" * 74)

    # 1. 例题 32.2(a)：二次多项式核展开校验
    x1, x2, y1, y2 = sp.symbols("x1 x2 y1 y2", real=True)
    phi_x = sp.Matrix([1, sp.sqrt(2) * x1, sp.sqrt(2) * x2, x1**2, sp.sqrt(2) * x1 * x2, x2**2])
    phi_y = sp.Matrix([1, sp.sqrt(2) * y1, sp.sqrt(2) * y2, y1**2, sp.sqrt(2) * y1 * y2, y2**2])
    print(f"[例题 32.2(a)] (1+x^T y)^2 - <Phi(x), Phi(y)> = {sp.simplify(sp.expand((1 + x1*y1 + x2*y2)**2) - (phi_x.T*phi_y)[0])}")

    # 2. 例题 32.2(b)：顶帽核 3x3 Gram 矩阵特征值
    K_box = sp.Matrix([[1, 1, 0], [1, 1, 1], [0, 1, 1]])
    print(f"[例题 32.2(b)] 顶帽核 3x3 特征值 = {K_box.eigenvals()}（含负特征值 1 - sqrt(2) < 0！）")

    # 3. 例题 32.3：Sobolev RKHS 三点精确插值与三对角逆阵校验
    pts = [sp.Rational(1, 5), sp.Rational(1, 2), sp.Rational(4, 5)]
    vals = sp.Matrix([sp.Rational(1, 2), sp.Rational(6, 5), sp.Rational(2, 5)])
    K_sob = sp.Matrix([[min(xi, xj) for xj in pts] for xi in pts])
    alpha_exact = K_sob.inv() * vals
    rkhs_norm_sq = sp.simplify((alpha_exact.T * K_sob * alpha_exact)[0])
    slope_energy = (
        (vals[0] / pts[0]) ** 2 * pts[0]
        + ((vals[1] - vals[0]) / (pts[1] - pts[0])) ** 2 * (pts[1] - pts[0])
        + ((vals[2] - vals[1]) / (pts[2] - pts[1])) ** 2 * (pts[2] - pts[1])
    )
    print(f"\n[例题 32.3] K_sob^(-1) = {K_sob.inv().tolist()}, alpha* = {alpha_exact.T.tolist()[0]}")
    print(f"  ||f*||_H^2 = {rkhs_norm_sq} vs 折线导数能量 = {sp.simplify(slope_energy)}, 差 = {sp.simplify(rkhs_norm_sq - slope_energy)}")

    # 4. 高斯 RBF 核 Mercer 展开迹验证与一致重构误差
    xs, _, eigvals_rbf, efuncs_rbf = mercer_nystrom(lambda a, b: k_rbf(a, b, RBF_SIGMA), -1.0, 1.0)
    pos = eigvals_rbf > 1e-15
    K_rec = (efuncs_rbf[:, pos] * eigvals_rbf[pos][None, :]) @ efuncs_rbf[:, pos].T
    print(f"\n[Mercer 检验] 迹 sum lambda_n = {np.sum(eigvals_rbf[pos]):.12f} vs 2.0, "
          f"前 {int(np.sum(pos))} 项一致误差 = {np.max(np.abs(k_rbf(xs, xs, RBF_SIGMA) - K_rec)):.3e}")

    # 5. 表示定理正交分量 f_perp 观测点归零与正交校验
    x_obs = np.array([-0.7, -0.2, 0.35, 0.8])
    y_obs = np.array([0.4, 1.1, -0.3, 0.8])
    K_oo = k_rbf(x_obs, x_obs, RBF_SIGMA)
    alpha_rbf = np.linalg.solve(K_oo + 0.1 * np.eye(len(x_obs)), y_obs)
    k_oz = k_rbf(x_obs, np.array([0.05]), RBF_SIGMA)[:, 0]
    f_perp_at_obs = k_oz - K_oo @ np.linalg.solve(K_oo, k_oz)
    print(f"\n[表示定理正交检验] max_i |f_perp(x_i)| = {np.max(np.abs(f_perp_at_obs)):.3e}, "
          f"<f*, f_perp>_H = {float(alpha_rbf @ f_perp_at_obs):.3e}")
    print("=" * 74)


def plot_mercer_spectrum_and_kernel_gallery() -> None:
    """绘制图 1：高斯 RBF 核 Mercer 特征函数、特征值衰减对决、不同核 RKHS 单位球函数与非正定反例。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(15.0, 11.4))
    ax1, ax2, ax3, ax4 = axes.ravel()

    # (a) 高斯 RBF 核 Mercer 前 5 阶特征函数
    xs, _, eigs_rbf, ef_rbf = mercer_nystrom(lambda a, b: k_rbf(a, b, RBF_SIGMA), -1.0, 1.0)
    for j, col in enumerate([PALETTE["blue"], PALETTE["green"], PALETTE["orange"], PALETTE["purple"], PALETTE["red"]]):
        ax1.plot(xs, ef_rbf[:, j], color=col, linewidth=2.3,
                 label=rf"$e_{{{j+1}}}(x)$，$\lambda_{{{j+1}}} = {eigs_rbf[j]:.4f}$")
    ax1.axhline(0.0, color="#94a3b8", linewidth=1.0, linestyle=":")
    ax1.annotate(
        rf"高斯 RBF 核（$\sigma={RBF_SIGMA}$）的紧自伴积分算子：" + "\n"
        + r"特征函数光滑且在 $L^2[-1,1]$ 中两两正交，" + "\n"
        + rf"特征值急速萎缩（$\lambda_1\approx {eigs_rbf[0]:.2f} \to \lambda_5\approx {eigs_rbf[4]:.2f}$）！",
        xy=(0.0, ef_rbf[len(xs) // 2, 0]), xytext=(-0.96, -1.78),
        fontsize=8.1, fontweight="bold", color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#f8fafc", edgecolor="#64748b", alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax1.set_xlim(-1.03, 1.03); ax1.set_ylim(-1.95, 2.05)
    ax1.set_xlabel("$x \\in [-1, 1]$", fontsize=10.5); ax1.set_ylabel("$e_n(x)$", fontsize=10.5)
    ax1.legend(loc="upper center", ncol=2, fontsize=7.8, framealpha=0.95)
    ax1.set_title(r"(a) 高斯 RBF 核在 $[-1,1]$ 上的 Mercer 前 5 阶特征函数", fontsize=11.0, fontweight="bold", pad=8)

    # (b) 四种核函数 Mercer 特征值衰减阶梯
    _, _, eigs_rbf_wide, _ = mercer_nystrom(lambda a, b: k_rbf(a, b, 0.55), -1.0, 1.0)
    _, _, eigs_mat, _ = mercer_nystrom(lambda a, b: k_matern32(a, b, MATERN_L), -1.0, 1.0)
    _, _, eigs_lap, _ = mercer_nystrom(lambda a, b: k_laplace(a, b, LAPLACE_SIGMA), -1.0, 1.0)
    n_show = 28
    idx = np.arange(1, n_show + 1)
    ax2.semilogy(idx, np.maximum(eigs_lap[:n_show], 1e-16), "s-", color=PALETTE["orange"], markersize=4.5, linewidth=2.2,
                 label=r"Laplace 核 $e^{-|x-y|/\sigma}$：$\lambda_n \sim O(n^{-2})$（较粗糙，$H^1$ 级）")
    ax2.semilogy(idx, np.maximum(eigs_mat[:n_show], 1e-16), "^-", color=PALETTE["teal"], markersize=4.8, linewidth=2.2,
                 label=r"Matérn-3/2 核：$\lambda_n \sim O(n^{-4})$（一次可微，$H^2$ 级）")
    ax2.semilogy(idx[:22], np.maximum(eigs_rbf[:22], 1e-16), "o-", color=PALETTE["blue"], markersize=4.6, linewidth=2.3,
                 label=rf"高斯 RBF 核（$\sigma={RBF_SIGMA}$）：超指数暴跌（$C^\infty$ 极光滑！）")
    ax2.semilogy(idx[:15], np.maximum(eigs_rbf_wide[:15], 1e-16), "D--", color=PALETTE["red"], markersize=4.4, linewidth=2.1,
                 label=r"宽尺度高斯核（$\sigma=0.55$）：14 阶即坠至 $10^{-15}$！")
    ax2.annotate(
        r"Mercer RKHS 范数公式：" + "\n" + r"$\|f\|_{\mathcal{H}_k}^2 = \sum_{n=1}^\infty \frac{|c_n|^2}{\lambda_n}$" + "\n"
        + r"$\lambda_n$ 衰减越快 $\Rightarrow$ 高频惩罚 $\frac{1}{\lambda_n}$ 越狠" + "\n" + r"$\Rightarrow$ RKHS 内的函数越极端光滑！",
        xy=(14, eigs_rbf[13]), xytext=(16.5, 4.0e-9),
        fontsize=8.1, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.4, connectionstyle="arc3,rad=0.18"),
    )
    ax2.set_xlim(0.5, n_show + 0.5); ax2.set_ylim(1e-16, 4.0)
    ax2.set_xlabel("Mercer 模态序号 $n$", fontsize=10.5); ax2.set_ylabel("特征值 $\\lambda_n$（对数尺度）", fontsize=10.5)
    ax2.legend(loc="lower left", fontsize=7.6, framealpha=0.95)
    ax2.set_title(r"(b) Mercer 特征值衰减阶梯：决定 RKHS 函数光滑度的密码", fontsize=11.0, fontweight="bold", pad=8)

    # (c) 不同核 RKHS 单位球面（||f||_H = 1）内的典型函数形态对比
    rng = np.random.default_rng(RNG_SEED)
    _, _, eigs_l_full, ef_l_full = mercer_nystrom(lambda a, b: k_laplace(a, b, 0.45), -1.0, 1.0)
    _, _, eigs_m_full, ef_m_full = mercer_nystrom(lambda a, b: k_matern32(a, b, 0.35), -1.0, 1.0)

    def sample_unit_rkhs(eigs, ef, z_raw, k_max=100):
        pos = eigs[:k_max] > 1e-14
        ev, ef_sub = eigs[:k_max][pos], ef[:, :k_max][:, pos]
        z = z_raw[:len(ev)]
        return ef_sub @ (np.sqrt(ev) * (z / np.linalg.norm(z)))

    z_shared = rng.standard_normal(120) / (np.arange(1, 121) ** 0.55)
    f_rbf_u = sample_unit_rkhs(eigs_rbf, ef_rbf, z_shared)
    f_mat_u = sample_unit_rkhs(eigs_m_full, ef_m_full, z_shared)
    f_lap_u = sample_unit_rkhs(eigs_l_full, ef_l_full, z_shared)

    ax3.plot(xs, f_rbf_u, color=PALETTE["blue"], linewidth=2.5, label=r"高斯 RBF 核 RKHS 单位元（$\|f\|_{\mathcal{H}}=1$，$C^\infty$ 丝滑无折角）")
    ax3.plot(xs, f_mat_u, color=PALETTE["teal"], linewidth=2.2, linestyle="--", label=r"Matérn-3/2 核 RKHS 单位元（$\|f\|_{\mathcal{H}}=1$，$C^1$ 柔和微曲）")
    ax3.plot(xs, f_lap_u, color=PALETTE["orange"], linewidth=1.8, alpha=0.92, label=r"Laplace 核 RKHS 单位元（$\|f\|_{\mathcal{H}}=1$，连续但锯齿微颤）")
    ax3.axhline(1.0, color=PALETTE["red"], linestyle=":", linewidth=1.3, label=r"核逐点包络上界 $|f(x)| \leq \sqrt{k(x,x)}\|f\|_{\mathcal{H}} = 1$")
    ax3.axhline(-1.0, color=PALETTE["red"], linestyle=":", linewidth=1.3)
    ax3.annotate(
        r"同用相同 $\ell^2$ 单位坐标 $z_n$，仅换核函数：" + "\n" + r"三条曲线全部严格锁在 $[-1, 1]$ 包络内，" + "\n"
        + r"绝不出现 Ch 31 $L^2$ 的尖峰爆破！",
        xy=(0.15, f_lap_u[int(0.575 * len(xs))]), xytext=(-0.95, -0.94),
        fontsize=8.0, fontweight="bold", color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.24", facecolor="#f8fafc", edgecolor="#64748b", alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax3.set_xlim(-1.03, 1.03); ax3.set_ylim(-1.18, 1.48)
    ax3.set_xlabel("$x \\in [-1, 1]$", fontsize=10.5); ax3.set_ylabel("$f(x)$", fontsize=10.5)
    ax3.legend(loc="upper left", fontsize=7.6, framealpha=0.95)
    ax3.set_title(r"(c) 不同核函数 RKHS 单位球面（$\|f\|_{\mathcal{H}}=1$）典型函数对比", fontsize=11.0, fontweight="bold", pad=8)

    # (d) 正定核 vs 非正定顶帽核 Gram 矩阵特征值对比
    pts_g = np.linspace(0.0, 4.0, 12)
    ev_rbf_g = np.sort(np.linalg.eigvalsh(k_rbf(pts_g, pts_g, 0.8)))[::-1]
    ev_box_g = np.sort(np.linalg.eigvalsh((np.abs(pts_g[:, None] - pts_g[None, :]) <= 1.0).astype(float)))[::-1]
    bar_x = np.arange(1, len(pts_g) + 1)
    ax4.bar(bar_x - 0.19, ev_rbf_g, width=0.38, color=PALETTE["blue"], alpha=0.88, label=r"正定高斯核 Gram 矩阵特征值（全部 $\geq 0$！）")
    ax4.bar(bar_x + 0.19, ev_box_g, width=0.38, color=PALETTE["red"], alpha=0.85, label=r"非正定顶帽核 $\mathbf{1}_{|x-y|\leq 1}$ Gram 特征值（惊现负值！）")
    ax4.axhline(0.0, color=PALETTE["dark"], linewidth=1.2)
    ax4.annotate(
        rf"顶帽核出现多个负特征值（最小 $\approx {ev_box_g[-1]:.2f} < 0$）！" + "\n"
        + r"$\Rightarrow$ 存在 $\mathbf{c}$ 使 $\mathbf{c}^\top\mathbf{K}\mathbf{c} < 0$，" + "\n" + r"破坏内积正定性，绝无对应 RKHS！",
        xy=(int(np.argmin(ev_box_g)) + 1.19, ev_box_g[-1]), xytext=(3.8, -1.05),
        fontsize=8.1, fontweight="bold", color=PALETTE["red"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5, connectionstyle="arc3,rad=0.14"),
    )
    ax4.set_xlim(0.3, len(pts_g) + 0.7); ax4.set_ylim(-1.45, 5.2); ax4.set_xticks(bar_x)
    ax4.set_xlabel("Gram 矩阵特征值序号（$n=12$ 均匀采样点）", fontsize=10.5); ax4.set_ylabel("特征值大小", fontsize=10.5)
    ax4.legend(loc="upper right", fontsize=8.0, framealpha=0.95)
    ax4.set_title(r"(d) 正定核判定试金石：Gram 矩阵全非负 vs 顶帽核负特征值反例", fontsize=11.0, fontweight="bold", pad=8)

    fig.suptitle(r"第 32 章核心直觉（一）：正定核、Mercer 特征分解与 RKHS 函数光滑度谱系", fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch32_mercer_spectrum_and_kernel_gallery.png")
    plt.close(fig)


def plot_reproducing_property_and_representer() -> None:
    """绘制图 2：再生核拼图、例题 32.3 Sobolev 样条、高斯核表示定理及正交分量严增惩罚实证。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(15.0, 11.4))
    ax1, ax2, ax3, ax4 = axes.ravel()
    xg = np.linspace(-1.2, 1.2, 500)

    # (a) 再生核截面基函数拼图
    anchors = np.array([-0.8, -0.3, 0.2, 0.75])
    alphas = np.array([0.85, -0.55, 1.05, -0.40])
    sig_a = 0.26
    f_comb = np.zeros_like(xg)
    for i, (xi, ai, col) in enumerate(zip(anchors, alphas, [PALETTE["teal"], PALETTE["orange"], PALETTE["green"], PALETTE["purple"]])):
        comp = ai * np.exp(-0.5 * ((xg - xi) / sig_a) ** 2)
        f_comb += comp
        ax1.plot(xg, comp, "--", color=col, linewidth=1.7, alpha=0.85, label=rf"$\alpha_{i+1} k(\cdot, {xi:+.1f})$（$\alpha_{i+1}={ai:+.2f}$）")
    ax1.plot(xg, f_comb, color=PALETTE["blue"], linewidth=2.8, label=r"合成函数 $f(x)=\sum_{i=1}^4 \alpha_i k(x, x_i) \in \mathcal{H}_k$")
    f_at_anchors = k_rbf(anchors, anchors, sig_a) @ alphas
    ax1.scatter(anchors, f_at_anchors, s=75, color=PALETTE["red"], edgecolor="white", linewidth=1.1, zorder=6)
    ax1.axhline(0.0, color="#94a3b8", linewidth=1.0, linestyle=":")
    ax1.annotate(
        r"再生性：$f(x_j) = \langle k(\cdot, x_j),\; f\rangle_{\mathcal{H}_k}$" + "\n"
        + r"且 RKHS 范数直接由 Gram 矩阵算出：" + "\n" + r"$\|f\|_{\mathcal{H}_k}^2 = \boldsymbol{\alpha}^\top \mathbf{K} \boldsymbol{\alpha}$！",
        xy=(anchors[2], f_at_anchors[2]), xytext=(-1.15, 0.85),
        fontsize=8.1, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.4, connectionstyle="arc3,rad=-0.12"),
    )
    ax1.set_xlim(-1.22, 1.22); ax1.set_ylim(-0.90, 1.48)
    ax1.set_xlabel("$x$", fontsize=10.5); ax1.set_ylabel("$f(x)$", fontsize=10.5)
    ax1.legend(loc="lower left", ncol=2, fontsize=7.5, framealpha=0.95)
    ax1.set_title(r"(a) RKHS 核截面拼图：任意有限组合 $f = \sum \alpha_i k(\cdot, x_i)$", fontsize=11.0, fontweight="bold", pad=8)

    # (b) 例题 32.3：Sobolev 核最优解
    x01 = np.linspace(0.0, 1.0, 500)
    pts_s, vals_s = np.array([0.2, 0.5, 0.8]), np.array([0.5, 1.2, 0.4])
    K_ss, K_xs = k_sobolev(pts_s, pts_s), k_sobolev(x01, pts_s)
    for lam_s, col, ls, lbl in [
        (0.0, PALETTE["blue"], "-", r"精确最小范数插值（$\lambda=0$）：分段直线样条，$x>0.8$ 恒平！"),
        (0.02, PALETTE["orange"], "--", r"正则化解（$\lambda=0.02$）：拉平尖角，降低导数能量 $\int (f')^2 dx$"),
        (0.12, PALETTE["green"], "-.", r"强正则化解（$\lambda=0.12$）：整体压向零函数"),
    ]:
        ax2.plot(x01, K_xs @ np.linalg.solve(K_ss + lam_s * np.eye(3), vals_s), color=col, linestyle=ls, linewidth=2.4, label=lbl)
    ax2.scatter(pts_s, vals_s, s=85, color=PALETTE["red"], edgecolor="white", linewidth=1.2, zorder=7,
                label=r"观测点 $(0.2, 0.5),\;(0.5, 1.2),\;(0.8, 0.4)$")
    ax2.annotate(
        r"$x \in [0.8, 1]$ 上 $f'(x)\equiv 0$！" + "\n" + r"任何非零斜率只会白白增加" + "\n" + r"$\|f\|_{H_0^1}^2 = \int_0^1 (f'(t))^2\,dt$！",
        xy=(0.90, 0.40), xytext=(0.48, 0.08), fontsize=8.1, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.4, connectionstyle="arc3,rad=0.18"),
    )
    ax2.set_xlim(-0.02, 1.02); ax2.set_ylim(-0.05, 1.62)
    ax2.set_xlabel("$x \\in [0, 1]$", fontsize=10.5); ax2.set_ylabel("$f^*(x)$", fontsize=10.5)
    ax2.legend(loc="upper left", fontsize=7.6, framealpha=0.95)
    ax2.set_title(r"(b) 例题 32.3：Sobolev 核 $k(x,y)=\min(x,y)$ 的表示定理最优解", fontsize=11.0, fontweight="bold", pad=8)

    # (c) 高斯 RBF 核表示定理最优解随 lambda 演化
    x_obs = np.array([-0.8, -0.45, -0.1, 0.25, 0.6, 0.85])
    y_obs = np.array([-0.3, 0.85, 0.25, -0.65, 0.55, 0.90])
    K_cc, K_xc = k_rbf(x_obs, x_obs, 0.28), k_rbf(xg, x_obs, 0.28)
    for lam_c, col, ls in [(1e-4, PALETTE["blue"], "-"), (0.05, PALETTE["orange"], "--"), (0.40, PALETTE["purple"], "-.")]:
        al_c = np.linalg.solve(K_cc + lam_c * np.eye(len(x_obs)), y_obs)
        ax3.plot(xg, K_xc @ al_c, color=col, linestyle=ls, linewidth=2.3,
                 label=rf"$\lambda={lam_c:g}$（最优解 $\|f^*\|_{{\mathcal{{H}}}}={np.sqrt(float(al_c @ K_cc @ al_c)):.2f}$）")
    ax3.scatter(x_obs, y_obs, s=80, color=PALETTE["red"], edgecolor="white", linewidth=1.2, zorder=7, label="6 个给定观测点 $(x_i, y_i)$")
    ax3.annotate(
        r"无穷维变分极小化一键降维：" + "\n" + r"$\min_{f\in\mathcal{H}_k}\sum (f(x_i)-y_i)^2 + \lambda\|f\|_{\mathcal{H}_k}^2$" + "\n"
        + r"$\Leftrightarrow (\mathbf{K} + \lambda\mathbf{I}_n)\boldsymbol{\alpha} = \mathbf{y}$！",
        xy=(0.25, -0.65), xytext=(-1.14, -1.08), fontsize=8.1, fontweight="bold", color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#f8fafc", edgecolor="#64748b", alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax3.set_xlim(-1.18, 1.18); ax3.set_ylim(-1.25, 1.48)
    ax3.set_xlabel("$x$", fontsize=10.5); ax3.set_ylabel("$f^*(x)$", fontsize=10.5)
    ax3.legend(loc="upper left", fontsize=7.9, framealpha=0.95)
    ax3.set_title(r"(c) 高斯 RBF RKHS 中表示定理闭式解随惩罚系数 $\lambda$ 的平滑演化", fontsize=11.0, fontweight="bold", pad=8)

    # (d) 表示定理核心几何实证：正交分量 f_perp 归零且抬高范数
    x_d, y_d = np.array([-0.7, -0.2, 0.35, 0.8]), np.array([0.4, 1.1, -0.3, 0.8])
    K_dd = k_rbf(x_d, x_d, RBF_SIGMA)
    al_d = np.linalg.solve(K_dd + 0.15 * np.eye(len(x_d)), y_d)
    f_star_d = k_rbf(xg, x_d, RBF_SIGMA) @ al_d
    z0 = np.array([0.05])
    k_dz = k_rbf(x_d, z0, RBF_SIGMA)[:, 0]
    beta_p = np.linalg.solve(K_dd, k_dz)
    f_perp_grid = (k_rbf(xg, z0, RBF_SIGMA)[:, 0] - k_rbf(xg, x_d, RBF_SIGMA) @ beta_p) / np.sqrt(float(1.0 - k_dz @ beta_p))

    ax4.plot(xg, f_star_d, color=PALETTE["blue"], linewidth=2.6, label=r"最优解 $f^* \in M$（$J(f^*)$ 达到全局最小）")
    ax4.plot(xg, f_star_d + 1.2 * f_perp_grid, "--", color=PALETTE["red"], linewidth=2.2, label=r"扰动函数 $f^* + 1.2 f_\perp$（$f_\perp \in M^\perp,\; \|f_\perp\|_{\mathcal{H}}=1$）")
    ax4.plot(xg, 1.2 * f_perp_grid, ":", color=PALETTE["teal"], linewidth=2.1, label=r"纯正交分量 $1.2 f_\perp(x)$（在 4 个观测点全部精准归零！）")
    ax4.scatter(x_d, K_dd @ al_d, s=80, color=PALETTE["orange"], edgecolor="white", linewidth=1.2, zorder=7,
                label=r"观测点取值完全重合：$(f^* + t f_\perp)(x_i) \equiv f^*(x_i)$")
    ax4.scatter(x_d, np.zeros_like(x_d), s=55, facecolors="white", edgecolors=PALETTE["teal"], linewidth=1.8, zorder=7)
    ax4.axhline(0.0, color="#94a3b8", linewidth=1.0, linestyle=":")
    ax4.annotate(
        r"表示定理 5 行证明的几何肉眼版：" + "\n" + r"1. 再生性 $\Rightarrow f_\perp(x_i) = \langle k_{x_i}, f_\perp\rangle = 0$" + "\n"
        + r"   （数据损失项纹丝不动！）" + "\n" + r"2. 勾股定理 $\Rightarrow \|f^*+tf_\perp\|_{\mathcal{H}}^2 = \|f^*\|_{\mathcal{H}}^2 + t^2$" + "\n"
        + r"   （正则项白白增大，故最优解必有 $f_\perp \equiv 0$！）",
        xy=(0.05, float(f_star_d[np.argmin(np.abs(xg - 0.05))] + 1.2 * f_perp_grid[np.argmin(np.abs(xg - 0.05))])),
        xytext=(-1.15, -1.06), fontsize=7.9, fontweight="bold", color=PALETTE["red"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax4.set_xlim(-1.18, 1.18); ax4.set_ylim(-1.22, 1.85)
    ax4.set_xlabel("$x$", fontsize=10.5); ax4.set_ylabel("函数值", fontsize=10.5)
    ax4.legend(loc="upper left", fontsize=7.6, framealpha=0.95)
    ax4.set_title(r"(d) 表示定理核心几何：$f_\perp \in M^\perp$ 过零点且严格抬高范数", fontsize=11.0, fontweight="bold", pad=8)

    fig.suptitle(r"第 32 章核心直觉（二）：再生性、Sobolev 样条与表示定理的纯泛函几何", fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch32_reproducing_property_and_representer.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_mercer_spectrum_and_kernel_gallery()
    plot_reproducing_property_and_representer()
```

---

## 7. 本章小结与分级刻意练习（Summary & Exercises）

### 核心脉络与 4 条记忆锚点
1. **RKHS = 点求值泛函全部连续的希尔伯特函数空间**：靠 Ch 31 Riesz 表示定理诞生唯一再生核 $k(\cdot, x)$，满足 $f(x) = \langle k(\cdot, x), f\rangle_{\mathcal{H}}$ 与逐点包络 $|f(x)| \le \sqrt{k(x,x)}\|f\|_{\mathcal{H}}$——彻底消灭 $L^2$ 尖峰爆破，让范数收敛自动保证逐点（乃至一致）收敛！
2. **正定核代数与 Moore-Aronszajn 双射**：对称核 $k$ 正定 $\iff$ 一切有限 Gram 矩阵 $\mathbf{K}\succeq\mathbf{O}$（对非负组合、Schur Hadamard 乘积、缩放、拉回、极限、$\exp(k)$ 全部封闭）；**Moore-Aronszajn 定理**确立了“正定核 $k$ $\xleftrightarrow{1:1}$ 唯一 RKHS $\mathcal{H}_k$”的完美对应！
3. **Mercer 定理揭开光滑度密码**：紧集上连续正定核按紧自伴算子谱展开 $k(x,y)=\sum\lambda_n e_n(x)e_n(y)$ 一致收敛，且 $\|f\|_{\mathcal{H}_k}^2 = \sum |c_n|^2/\lambda_n$——**特征值 $\lambda_n$ 衰减越快，对高频振荡的惩罚 $1/\lambda_n$ 越狠，RKHS 中的函数越光滑！**
4. **表示定理 5 行征服无穷维变分**：凡是“仅看有限点取值 + 严格递增范数惩罚”的无穷维优化，垂直分量 $f_\perp \in M^\perp$ 必在观测点集体归零却按勾股定理白白撑大范数，故最优解必塌缩为 $f^*(x) = \sum_{i=1}^n \alpha_i k(x, x_i)$！第 7 卷《泛函分析基础》至此完美收官！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题

**练习 1（正定核构造判断与反例体检）**
判断以下定义在 $\mathbb{R}$ 或 $\mathbb{R}^d$ 上的二元函数是否是正定核（真者用定理 32.2 给出 2 行证明，假者构造 $2\times 2$ 或 $3\times 3$ 负特征值反例！）：
1. $k_1(x, y) = \cos(x - y)$（$x, y \in \mathbb{R}$）；
2. $k_2(\mathbf{x}, \mathbf{y}) = \dfrac{1}{1 - \mathbf{x}^\top\mathbf{y}}$（定义在开单位球 $\mathcal{X} = \{\mathbf{x}\in\mathbb{R}^d : \|\mathbf{x}\|_2 < 1\}$ 上）；
3. $k_3(\mathbf{x}, \mathbf{y}) = -\|\mathbf{x} - \mathbf{y}\|_2^2$（$\mathbf{x}, \mathbf{y} \in \mathbb{R}^d$）；
4. $k_4(x, y) = \mathbf{1}_{x = y}$（任意非空集 $\mathcal{X}$ 上的 Kronecker 核），并指出它的 RKHS 对应什么熟悉空间！

**练习 2（当 $\Omega$ 不是严格递增时，表示定理会发生什么？）**
在定理 32.6 中，若取常数惩罚 $\Omega(r) \equiv 0$（即无正则项，仅最小化 $\sum_{i=1}^n (f(x_i) - y_i)^2$），而在无穷维高斯 RKHS $\mathcal{H}_k$ 中有 $n = 3$ 个观测点。说明此时全局极小值解是否唯一？是否所有极小值解都落在 $M = \mathrm{span}\{k_{x_1}, k_{x_2}, k_{x_3}\}$ 内？

---

#### 🟡 计算与手推证明题

**练习 3（用再生核证明 RKHS 函数的连续性传递定理！）**
设 $\mathcal{X}$ 是度量空间，$k: \mathcal{X}\times\mathcal{X}\to\mathbb{R}$ 是正定核。零跳步证明：
1. 对任意 $x, y \in \mathcal{X}$，核截面之差的范数平方满足 $\|k(\cdot, x) - k(\cdot, y)\|_{\mathcal{H}_k}^2 = k(x, x) + k(y, y) - 2k(x, y)$；
2. 若 $k: \mathcal{X}\times\mathcal{X}\to\mathbb{R}$ 连续，则 **$\mathcal{H}_k$ 中的每一个函数 $f$ 都自动是连续函数**（$\mathcal{H}_k \subseteq C(\mathcal{X})$）！

**练习 4（核函数相加 = 两个 RKHS 的和空间及其“极小能量拆分范数”！）**
设 $k_1, k_2$ 是 $\mathcal{X}$ 上的两个正定核，对应 RKHS 为 $\mathcal{H}_1, \mathcal{H}_2$，令 $k := k_1 + k_2$。定义函数空间 $\mathcal{H} := \{f_1 + f_2 : f_1 \in \mathcal{H}_1,\; f_2 \in \mathcal{H}_2\}$，赋予范数平方：
$$\|f\|_{\mathcal{H}}^2 \;:=\; \inf\Big\{\|f_1\|_{\mathcal{H}_1}^2 + \|f_2\|_{\mathcal{H}_2}^2 \;:\; f_1 \in \mathcal{H}_1,\; f_2 \in \mathcal{H}_2,\; f_1 + f_2 = f\Big\}$$
*(特别当 $\mathcal{H}_1 \cap \mathcal{H}_2 = \{0\}$ 时，拆分唯一，即正交直和 $\|f_1 + f_2\|_{\mathcal{H}}^2 = \|f_1\|_{\mathcal{H}_1}^2 + \|f_2\|_{\mathcal{H}_2}^2$！)*
请你零跳步验证：对 $\mathcal{H}_1 \cap \mathcal{H}_2 = \{0\}$ 的情形，配备内积 $\langle f_1 + f_2,\; g_1 + g_2\rangle_{\mathcal{H}} := \langle f_1, g_1\rangle_{\mathcal{H}_1} + \langle f_2, g_2\rangle_{\mathcal{H}_2}$ 后，$\mathcal{H}$ 恰好是以 $k_1 + k_2$ 为再生核的 RKHS！

**练习 5（两核差的正定性等价于 RKHS 包含与范数控制——Aronszajn 包含定理特例！）**
设 $k_1, k_2$ 是 $\mathcal{X}$ 上两个紧集连续正定核，共享同一组标准正交特征函数 $\{e_n\}$，特征值满足 $0 < \lambda_n^{(1)} \le C\,\lambda_n^{(2)}$（$\forall n \ge 1$，常数 $C > 0$）。
1. 证明差核 $C k_2 - k_1$ 是正定核；
2. 利用 Mercer 范数公式（32.17）零跳步证明：$\mathcal{H}_{k_1} \subseteq \mathcal{H}_{k_2}$ 且对一切 $f \in \mathcal{H}_{k_1}$ 恒有 $\|f\|_{\mathcal{H}_{k_2}} \le \sqrt{C}\,\|f\|_{\mathcal{H}_{k_1}}$！

---

#### 🔵 Python 探索与验证题

**练习 6（高斯核“长度尺度 $\sigma$ 缩放”对 Gram 矩阵条件数与 Mercer 谱的影响实验）**
复制并修改 [`scripts/ch32_positive_definite_kernels_mercer_rkhs.py`](../scripts/ch32_positive_definite_kernels_mercer_rkhs.py)：
1. 在 $[-1, 1]$ 上取 $n = 25$ 个均匀采样点，扫描高斯 RBF 核的尺度参数 $\sigma \in [0.05, 1.5]$，绘制 $25\times 25$ Gram 矩阵条件数 $\kappa_2(\mathbf{K}(\sigma))$ 随 $\sigma$ 暴涨的对数曲线！
2. 结合本章 Mercer 特征值衰减机制，用一句话解释为什么**$\sigma$ 越大（核越宽越光滑），无正则化的核矩阵 $\mathbf{K}$ 反而越极端病态（$\kappa_2$ 瞬间突破 $10^{16}$）**，以及为什么加上一点点正则项 $\lambda\mathbf{I}_n$（即 Ch 31 练习 4 与式 32.21！）能瞬间把条件数拉回安全区！

---

<details>
<summary>查看分步参考解答（严禁跳步）</summary>

#### 练习 1 解答
1. **真！** 用和差角公式展开：$\cos(x - y) = \cos x\cos y + \sin x\sin y = \langle \Phi(x), \Phi(y)\rangle_{\mathbb{R}^2}$，其中 $\Phi(x) = (\cos x, \sin x)^\top$！它恰是两个秩-1 正定核之和（封闭律 1 + 3），对应 2 维三角 RKHS $\mathrm{span}\{\cos x, \sin x\}$！
2. **真！** 在开单位球 $\|\mathbf{x}\|_2 < 1$ 上，由 Cauchy-Schwarz 有 $|\mathbf{x}^\top\mathbf{y}| < 1$，故几何级数绝对收敛：
   $$\frac{1}{1 - \mathbf{x}^\top\mathbf{y}} \;=\; \sum_{m=0}^\infty (\mathbf{x}^\top\mathbf{y})^m$$
   所有系数 $a_m = 1 > 0$，由定理 32.2 封闭律 7（非负系数幂级数复合）立证正定！
3. **假！** 取任意非零单点（甚至两点 $x_1 = 0, x_2 = 1$）：$2\times 2$ Gram 矩阵 $\mathbf{K} = \begin{bmatrix}0 & -1 \\ -1 & 0\end{bmatrix}$，特征值为 $+1$ 与 **$-1 < 0$**（取 $\mathbf{c} = (1, 1)^\top$ 得 $\mathbf{c}^\top\mathbf{K}\mathbf{c} = -2 < 0$）！*(注：它虽不是正定核，但满足 $\sum c_i = 0 \implies \mathbf{c}^\top\mathbf{K}\mathbf{c} \ge 0$，称为**条件正定核**，这正是 $\exp(-\|\mathbf{x}-\mathbf{y}\|^2/(2\sigma^2))$ 竟能正定的深层原因！)*
4. **真！** 对任意两两互异的 $n$ 个点，Gram 矩阵就是单位矩阵 $\mathbf{I}_n \succ \mathbf{O}$！其 RKHS 恰是集合 $\mathcal{X}$ 上的平方可和空间 $\ell^2(\mathcal{X}) = \{f: \mathcal{X}\to\mathbb{R} : \sum_{x\in\mathcal{X}} f(x)^2 < \infty\}$，配备标准 $\ell^2$ 内积 $\langle f, g\rangle = \sum_{x\in\mathcal{X}} f(x)g(x)$（此时核截面 $k_x = \mathbf{e}_x$ 正是标准正交基，再生性 $\langle \mathbf{e}_x, f\rangle = f(x)$ 一目了然！）。$\blacksquare$

#### 练习 2 解答
当 $\Omega \equiv 0$ 时，任何把 $3$ 个观测点插值准确的 $f \in \mathcal{H}_k$（即 $f(x_i) = y_i$）都让目标值达到全局最小 $0$。设 $f^* \in M$ 是唯一的最小范数插值解（属于 3 维子空间 $M$），因为高斯 RKHS 是**无穷维**的，$M^\perp \neq \{0\}$！任取非零 $f_\perp \in M^\perp$，函数 $f^* + t f_\perp$（$\forall t \in \mathbb{R}$）在全部 $3$ 个观测点取值仍精准等于 $y_i$，故全局极小值解有**无穷多个**，且只要 $t \neq 0$ 就不在 $M$ 内！（这精准说明了为什么定理 32.6 中“每个极小值解都在 $M$ 内”必须要求 $\Omega$ **严格递增**，而仅要求非减时只能保证“至少存在一个”在 $M$ 内——即把 $f_\perp$ 扔掉后的 $f_\parallel$！）。$\blacksquare$

#### 练习 3 解答
1. 直接展开内积并三次套用再生性 $k(u, v) = \langle k_u, k_v\rangle_{\mathcal{H}_k}$：
   $$\|k_x - k_y\|_{\mathcal{H}_k}^2 \;=\; \langle k_x, k_x\rangle_{\mathcal{H}_k} + \langle k_y, k_y\rangle_{\mathcal{H}_k} - 2\langle k_x, k_y\rangle_{\mathcal{H}_k} \;=\; k(x, x) + k(y, y) - 2k(x, y)$$
2. 任取 $f \in \mathcal{H}_k$ 与 $x_0 \in \mathcal{X}$。利用再生性与 Cauchy-Schwarz 不等式：
   $$|f(x) - f(x_0)| \;=\; |\langle k_x - k_{x_0},\; f\rangle_{\mathcal{H}_k}| \;\le\; \|k_x - k_{x_0}\|_{\mathcal{H}_k}\,\|f\|_{\mathcal{H}_k} \;=\; \sqrt{k(x, x) + k(x_0, x_0) - 2k(x, x_0)}\,\|f\|_{\mathcal{H}_k}$$
   因为 $k$ 在 $\mathcal{X}\times\mathcal{X}$ 上连续，当 $x \to x_0$ 时，$k(x, x) \to k(x_0, x_0)$ 且 $k(x, x_0) \to k(x_0, x_0)$，根号内趋于 $0$，从而 $f(x) \to f(x_0)$！故每个 $f \in \mathcal{H}_k$ 必连续！$\blacksquare$

#### 练习 4 解答
因 $\mathcal{H}_1 \cap \mathcal{H}_2 = \{0\}$，每个 $f \in \mathcal{H}$ 有唯一拆分 $f = f_1 + f_2$（$f_i \in \mathcal{H}_i$），故内积良定义且映射 $(f_1, f_2) \mapsto f_1 + f_2$ 是从乘积希尔伯特空间 $\mathcal{H}_1 \oplus \mathcal{H}_2$ 到 $\mathcal{H}$ 的等距同构，自动保证 $\mathcal{H}$ 完备为希尔伯特空间！
检验再生核 $k(x, y) := k_1(x, y) + k_2(x, y)$：
- 核截面 $k(\cdot, x) = k_1(\cdot, x) + k_2(\cdot, x) \in \mathcal{H}_1 + \mathcal{H}_2 = \mathcal{H}$；
- 再生性：对任意 $f = f_1 + f_2 \in \mathcal{H}$，
  $$\langle k(\cdot, x),\; f\rangle_{\mathcal{H}} \;=\; \langle k_1(\cdot, x),\; f_1\rangle_{\mathcal{H}_1} + \langle k_2(\cdot, x),\; f_2\rangle_{\mathcal{H}_2} \;=\; f_1(x) + f_2(x) \;=\; f(x)$$
由 Moore-Aronszajn 唯一性定理，$\mathcal{H}$ 恰是以 $k_1 + k_2$ 为再生核的唯一 RKHS！$\blacksquare$

#### 练习 5 解答
1. 由 Mercer 展开（32.13），差核等于：
   $$(C k_2 - k_1)(x, y) \;=\; \sum_{n=1}^\infty \underbrace{\big(C\lambda_n^{(2)} - \lambda_n^{(1)}\big)}_{\ge\, 0}\,e_n(x)\,e_n(y)$$
   对任意有限点集 $\{x_i\}$ 与系数 $c_i$，二次型 $\sum_{i,j} c_i c_j (C k_2 - k_1)(x_i, x_j) = \sum_{n=1}^\infty (C\lambda_n^{(2)} - \lambda_n^{(1)})\big(\sum_i c_i e_n(x_i)\big)^2 \ge 0$，故 $C k_2 - k_1$ 必为正定核！
2. 对任意 $f = \sum c_n e_n \in \mathcal{H}_{k_1}$，由 $\lambda_n^{(1)} \le C\lambda_n^{(2)} \implies \frac{1}{\lambda_n^{(2)}} \le \frac{C}{\lambda_n^{(1)}}$ 直接逐项放大：
   $$\|f\|_{\mathcal{H}_{k_2}}^2 \;=\; \sum_{n=1}^\infty \frac{|c_n|^2}{\lambda_n^{(2)}} \;\le\; C\sum_{n=1}^\infty \frac{|c_n|^2}{\lambda_n^{(1)}} \;=\; C\,\|f\|_{\mathcal{H}_{k_1}}^2 \;<\; \infty$$
   故 $f \in \mathcal{H}_{k_2}$ 且 $\|f\|_{\mathcal{H}_{k_2}} \le \sqrt{C}\,\|f\|_{\mathcal{H}_{k_1}}$！$\blacksquare$

#### 练习 6 解答
随着 $\sigma$ 增大，高斯核的 Mercer 特征值 $\lambda_n$ 呈更剧烈的超指数暴跌（例如图 1b 中 $\sigma = 0.55$ 时第 $14$ 阶特征值已跌破 $10^{-15}$！）。采样 $n = 25$ 个点的 Gram 矩阵 $\mathbf{K}$ 忠实复刻了前 $25$ 阶 Mercer 谱，其最小特征值 $\lambda_{\min}(\mathbf{K})$ 迅速坠落到机器精度 $10^{-16}$ 以下，导致条件数 $\kappa_2(\mathbf{K}) = \lambda_{\max}/\lambda_{\min} > 10^{16}$ 彻底病态！加上正则项 $\lambda\mathbf{I}_n$ 后，所有特征值整体平移为 $\lambda_i + \lambda$，条件数立刻被硬性封顶在 $\kappa_2(\mathbf{K} + \lambda\mathbf{I}_n) \le \frac{\lambda_{\max} + \lambda}{\lambda}$ 的安全区内！

</details>
