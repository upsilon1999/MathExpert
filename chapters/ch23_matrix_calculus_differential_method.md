# 第 23 章 矩阵微积分完全指南（系统微分法）

---

## 1. 章节导读与知识坐标

### 前置依赖
- **第 11 章**：矩阵迹的循环不变性 $\mathrm{tr}(\mathbf{XY})=\mathrm{tr}(\mathbf{YX})$ 与转置不变性 $\mathrm{tr}(\mathbf{X}^\top)=\mathrm{tr}(\mathbf{X})$；
- **第 13 章**：拉普拉斯展开、伴随矩阵主恒等式 $\mathbf{X}\,\mathrm{adj}(\mathbf{X})=\det(\mathbf{X})\mathbf{I}_n$；
- **第 14 章**：矩阵 Frobenius 内积 $\langle\mathbf{A},\mathbf{B}\rangle_F = \mathrm{tr}(\mathbf{A}^\top\mathbf{B})$；
- **第 18 章**：Hadamard 逐元素积 $\odot$、Kronecker 积 $\otimes$ 与 **Roth 向量化恒等式 $\mathrm{vec}(\mathbf{AXB})=(\mathbf{B}^\top\otimes\mathbf{A})\mathrm{vec}(\mathbf{X})$**；
- **第 20 章**：Fréchet 全微分唯一性、雅可比矩阵 $\mathbf{J}_{\mathbf{f}}$、链式法则与海森矩阵 $\mathbf{H}_f$。

### 本章核心问题
1. **分子布局还是分母布局？为什么论文里的转置总让人抓狂？** 不同文献对 $\frac{\partial (\mathbf{A}\mathbf{x})}{\partial \mathbf{x}}$ 有的写 $\mathbf{A}$、有的写 $\mathbf{A}^\top$，根源是什么？如何建立一套永不混淆的形状规范？
2. **如何彻底摆脱噩梦般的下标求和 $\sum_{i,j,k,l}$？** 面对嵌套着逆矩阵 $\mathbf{X}^{-1}$、对数行列式 $\ln\det(\mathbf{X})$、迹、Hadamard 积与逐元素非线性 $\sigma(\mathbf{X})$ 的复杂矩阵函数，如何用 **Magnus-Neudecker 系统微分法（$df = \mathrm{tr}(\mathbf{G}^\top d\mathbf{X})$）** 几行推出精确且天然保形状的导数，同时避开“对称矩阵约束”的隐蔽陷阱？
3. **输出本身是矩阵、需要求二阶海森，或是面对多层嵌套复合函数怎么办？** 如何借助 `vec` 向量化与**交换矩阵 $\mathbf{K}_{m,n}$** 统一处理矩阵对矩阵求导与二阶微分海森矩阵识别，并把有向无环图（DAG）上的**前向微分（JVP）与反向微分（VJP）**还原成纯粹的矩阵链式法则？

### 本章知识清单
- **分子布局（Numerator / Jacobian Layout）vs 分母布局（Denominator / Gradient Layout）** 完整对照与本书统一约定；
- **矩阵微分法第一识别定理**：$df = \langle\mathbf{G}, d\mathbf{X}\rangle_F = \mathrm{tr}(\mathbf{G}^\top d\mathbf{X}) \iff \frac{\partial f}{\partial\mathbf{X}} = \mathbf{G}$（借 Fréchet 微分唯一性严证）；
- **十大矩阵微分黄金法则（全套无跳步证明）**：线性性、矩阵乘积、转置、迹、**逆矩阵 $d(\mathbf{X}^{-1})=-\mathbf{X}^{-1}(d\mathbf{X})\mathbf{X}^{-1}$**、**行列式与对数行列式 Jacobi 公式 $d\ln|\det\mathbf{X}|=\mathrm{tr}(\mathbf{X}^{-1}d\mathbf{X})$（正式跨章闭环 Ch 21 伏笔！）**、Hadamard 积与迹互换律、逐元素标量函数、Kronecker 积与矩阵幂；
- **对称矩阵约束求导陷阱**：自由方阵求导 $\mathbf{X}^{-\top}$ vs 强制对称独立分量求导 $2\mathbf{X}^{-1}-\mathrm{diag}(\mathbf{X}^{-1})$ 的彻底辨析；
- **标量对向量 / 矩阵求导核心速查表**；
- **矩阵对矩阵求导（`vec` 向量化法 + 交换矩阵 $\mathbf{K}_{m,n}$）**：$\frac{\partial\,\mathrm{vec}(\mathbf{AXB})}{\partial\,\mathrm{vec}(\mathbf{X})}=\mathbf{B}^\top\otimes\mathbf{A}$、$\frac{\partial\,\mathrm{vec}(\mathbf{X}^{-1})}{\partial\,\mathrm{vec}(\mathbf{X})}=-(\mathbf{X}^{-\top}\otimes\mathbf{X}^{-1})$ 与对称/转置求导；
- **二阶微分与海森矩阵第二识别定理**：$d^2 f = (d\mathbf{x})^\top\mathbf{B}(d\mathbf{x})\implies \mathbf{H}_f = \frac{1}{2}(\mathbf{B}+\mathbf{B}^\top)$，以及 **$f(\mathbf{X})=-\ln\det(\mathbf{X})$ 在一般方阵 $GL(n)$ 上不定（$\mathbf{K}_{n,n}(\mathbf{X}^{-1}\otimes\mathbf{X}^{-1})$）而在正定对称锥 $\mathbb{S}_{++}^n$ 上严格凸（$\mathbf{X}^{-1}\otimes\mathbf{X}^{-1}$）** 的惊艳剖析！
- **复合映射计算图（DAG）上的前向（JVP）与反向（VJP）微分链式累积**，以及**前向差分 vs 中心差分 vs 复步微分（Complex-Step，直达 $10^{-15}$ 机器精度！）**数值梯度校验框架。

---

## 2. 从已知出发（平滑过渡）

在前面几章中，我们已经反复体验过多元微积分的威力，但也一定隐隐感到过一种“维数越高、下标越乱”的摩擦：
- 当自变量是列向量 $\mathbf{x}\in\mathbb{R}^n$ 时，我们可以写分量 $\frac{\partial f}{\partial x_i}$；
- 一旦自变量升级成矩阵 $\mathbf{X}\in\mathbb{R}^{m\times n}$，如果有人请你求 $f(\mathbf{X}) = \mathrm{tr}(\mathbf{A}\mathbf{X}^{-1}\mathbf{B}\mathbf{X}^\top)$ 对 $\mathbf{X}$ 的导数，直接拆成 $\sum_{i,j,k,l,p,q}$ 的下标噩梦不仅极易算错，更糟糕的是：**若想直接套用一维链式法则“外导乘内导”，在矩阵乘法不可交换的世界里根本不知道该左乘还是右乘、该不该转置！**

好消息是：Jan Magnus 与 Heinz Neudecker 早在 1988 年就为矩阵微积分找到了**一招通杀的银弹——系统微分法（Differential Approach）**。它的核心思想竟简单到令人拍案叫绝：
> **永远不要直接求“导数矩阵” $\frac{\partial f}{\partial \mathbf{X}}$！先求保持原始形状、永不乱序的“全微分” $df$，用迹的循环不变性把 $d\mathbf{X}$ 孤零零地挪到最右边，变成标准形 $df = \mathrm{tr}(\mathbf{G}^\top d\mathbf{X})$，然后直接一眼读出导数 $\frac{\partial f}{\partial \mathbf{X}} = \mathbf{G}$！**

一旦学会这套微分法，所有矩阵求导手册（如著名的 *The Matrix Cookbook*）里上百条需要死记硬背的公式，你都能在 10 秒钟内现场零失误推出来！

---

## 3. 核心直觉与几何图像（Intuition First）

### 直觉一：把矩阵看成欧氏空间里的“长向量”，内积就是 $\mathrm{tr}(\mathbf{A}^\top\mathbf{B})$
在第 14 章我们已经发现，所有 $m\times n$ 实矩阵构成的空间 $\mathbb{R}^{m\times n}$ 与普通向量空间 $\mathbb{R}^{mn}$ 在几何上完全同构，只需把普通点积 $\mathbf{g}^\top d\mathbf{x} = \sum_i g_i\,dx_i$ 换成矩阵的 **Frobenius 内积**：
$$\langle \mathbf{G},\, d\mathbf{X} \rangle_F \;=\; \sum_{i=1}^m\sum_{j=1}^n G_{ij}\,dX_{ij} \;=\; \mathrm{tr}\big(\mathbf{G}^\top d\mathbf{X}\big)$$
回顾一维微积分：$df = g\,dx \implies f' = g$；回顾向量微积分（第 20 章）：$df = \mathbf{g}^\top d\mathbf{x} \implies \nabla f = \mathbf{g}$。
升维到矩阵空间后，什么都没有变——**全微分 $df$ 依然是梯度 $\mathbf{G}$ 与微小矩阵增量 $d\mathbf{X}$ 的内积**！
$$\underbrace{df = g\cdot dx}_{\text{标量}} \;\longrightarrow\; \underbrace{df = \mathbf{g}^\top d\mathbf{x}}_{\text{向量}} \;\longrightarrow\; \underbrace{df = \mathrm{tr}(\mathbf{G}^\top d\mathbf{X})}_{\text{矩阵}}$$
因为 $d\mathbf{X}$ 始终保持和 $\mathbf{X}$ 一模一样的 $m\times n$ 形状，做微分推导时你可以像普通矩阵代数一样自然地乘、加、转置、求逆，彻底告别一切布局打架与维数错位！

### 直觉二：矩阵微分就像“从外往里剥洋葱”，反向微分（VJP）只是把剥洋葱写成流程图
考虑多层嵌套函数 $L(\mathbf{W}) = f_3(f_2(f_1(\mathbf{W})))$：
- 用系统微分法，你写 $dL = \mathrm{tr}(\bar{\mathbf{Z}}_3^\top d\mathbf{Z}_3)$，再把 $d\mathbf{Z}_3$ 用 $d\mathbf{Z}_2$ 展开并把系数统统挪到 $d\mathbf{Z}_2$ 左边得到 $\mathrm{tr}(\bar{\mathbf{Z}}_2^\top d\mathbf{Z}_2)$，再剥一层得到 $\mathrm{tr}(\bar{\mathbf{Z}}_1^\top d\mathbf{Z}_1)$，最后剥出 $\mathrm{tr}(\bar{\mathbf{W}}^\top d\mathbf{W})$；
- 你每往里剥一层所产生的新系数矩阵 $\bar{\mathbf{Z}}_k := \frac{\partial L}{\partial \mathbf{Z}_k}$，**一字不差正是计算图反向微分（VJP / 伴随法）回传的伴随矩阵**！
- 反过来，如果输入维度 $n$ 很小而输出维度 $m$ 极大（比如 1 个时间标量参数控制 10000 维状态向量），则从输入端往输出端“推着增量走”（**前向微分 JVP**）更省力；而输入维度 $n$ 极大、输出只有 $m=1$ 个标量泛函时，反向剥洋葱只需 1 趟就能同时拿到所有 $n$ 个偏导数，比前向快上成千上万倍！

---

## 4. 严谨定义、核心定理与无跳步推导（Rigorous Core）

### 4.1 分子布局 vs 分母布局：彻底扫清论文符号雷区

当分子是向量 $\mathbf{y}\in\mathbb{R}^m$、分母是向量 $\mathbf{x}\in\mathbb{R}^n$ 时，偏导数一共有 $mn$ 个，排成 $m\times n$ 还是 $n\times m$ 就产生了学术界两大阵营：

| 求导类型 | **分子布局（Numerator / Jacobian）** | **分母布局（Denominator / Gradient）** | 本书统一规范（见 `NOTATION.md`） |
| :--- | :--- | :--- | :--- |
| 标量 $y$ 对列向量 $\mathbf{x}\in\mathbb{R}^n$ | 行向量 $1\times n$：$\left[\frac{\partial y}{\partial x_1},\dots,\frac{\partial y}{\partial x_n}\right]$ | **列向量 $n\times 1$**：$\nabla_{\mathbf{x}} y = \left[\frac{\partial y}{\partial x_1},\dots,\frac{\partial y}{\partial x_n}\right]^\top$ | **分母布局（保形状！）** |
| 标量 $y$ 对矩阵 $\mathbf{X}\in\mathbb{R}^{m\times n}$ | 转置形状 $n\times m$：$\left[\frac{\partial y}{\partial X_{ji}}\right]$ | **保形状 $m\times n$**：$\left(\frac{\partial y}{\partial\mathbf{X}}\right)_{ij} = \frac{\partial y}{\partial X_{ij}}$ | **分母布局（保形状！）** |
| 列向量 $\mathbf{y}\in\mathbb{R}^m$ 对列向量 $\mathbf{x}\in\mathbb{R}^n$ | **$m\times n$ 雅可比矩阵**：$(\mathbf{J}_{\mathbf{y}})_{ij} = \frac{\partial y_i}{\partial x_j}$ | $n\times m$ 矩阵：$\left[\frac{\partial y_j}{\partial x_i}\right] = \mathbf{J}_{\mathbf{y}}^\top$ | **雅可比用分子布局 $\mathbf{J}_{\mathbf{y}}\in\mathbb{R}^{m\times n}$** |
| 列向量 $\mathbf{y}\in\mathbb{R}^m$ 对标量 $t$ | **列向量 $m\times 1$**：$\frac{d\mathbf{y}}{dt}$ | 行向量 $1\times m$ | **分子布局（保形状！）** |

> 💡 **为什么本书（以及绝大多数现代应用数学与最优化论文）采用“标量保形状分母布局 + 向量对向量雅可比分子布局”？**
> 1. $\nabla_{\mathbf{x}} f$ 与 $\mathbf{x}$ 同为 $n\times 1$ 列向量，$\frac{\partial f}{\partial \mathbf{X}}$ 与 $\mathbf{X}$ 同为 $m\times n$ 矩阵，迭代更新 $\mathbf{X} - \eta\frac{\partial f}{\partial\mathbf{X}}$ 形状严丝合缝，绝不用莫名其妙加转置；
> 2. 向量映射 $\mathbf{f}:\mathbb{R}^n\to\mathbb{R}^m$ 的导数 $\mathbf{J}_{\mathbf{f}}\in\mathbb{R}^{m\times n}$ 完美匹配线性映射作用习惯 $d\mathbf{f} = \mathbf{J}_{\mathbf{f}}\,d\mathbf{x}$ 与链式法则 $\mathbf{J}_{\mathbf{f}\circ\mathbf{g}} = \mathbf{J}_{\mathbf{f}}\mathbf{J}_{\mathbf{g}}$（第 20 章）！
> 3. **终极防混口诀**：读任何论文时，先偷看一眼它对最简单的线性函数 $\frac{\partial(\mathbf{A}\mathbf{x})}{\partial\mathbf{x}}$ 写的是 $\mathbf{A}$ 还是 $\mathbf{A}^\top$——写 $\mathbf{A}$ 就是分子布局，写 $\mathbf{A}^\top$ 就是分母布局；至于**微分表达式 $d\mathbf{y} = \mathbf{A}\,d\mathbf{x}$ 与 $df = \mathrm{tr}(\mathbf{G}^\top d\mathbf{X})$，在全世界所有阵营里 100% 绝对统一，完全不受布局约定干扰！**

---

### 4.2 系统微分法第一识别定理与十大矩阵微分黄金法则

设 $\Omega\subseteq\mathbb{R}^{m\times n}$ 为开集，$f:\Omega\to\mathbb{R}$ 在 $\mathbf{X}\in\Omega$ 处 Fréchet 可微（把 $\mathbb{R}^{m\times n}$ 赋予 Frobenius 范数 $\|\cdot\|_F$，等价于 $\mathbb{R}^{mn}$ 欧氏范数）。

**定理 23.1（矩阵微分法第一识别定理，Magnus-Neudecker First Identification Theorem）**
标量矩阵函数 $f:\Omega\subseteq\mathbb{R}^{m\times n}\to\mathbb{R}$ 在 $\mathbf{X}$ 处的保形状梯度矩阵 $\frac{\partial f}{\partial\mathbf{X}} \in \mathbb{R}^{m\times n}$（即 $\left(\frac{\partial f}{\partial\mathbf{X}}\right)_{ij} := \frac{\partial f}{\partial X_{ij}}$）等于矩阵 $\mathbf{G}\in\mathbb{R}^{m\times n}$，**当且仅当**对一切增量矩阵 $d\mathbf{X}\in\mathbb{R}^{m\times n}$，其一阶 Fréchet 微分满足：
$$df(\mathbf{X};\, d\mathbf{X}) \;=\; \mathrm{tr}\big(\mathbf{G}^\top d\mathbf{X}\big) \;=\; \langle \mathbf{G},\, d\mathbf{X} \rangle_F \tag{23.1}$$
**【无跳步 3 行证明】**
按第 20 章 Fréchet 微分展开式，对所有 $d\mathbf{X}\in\mathbb{R}^{m\times n}$：
$$df(\mathbf{X};\, d\mathbf{X}) = \sum_{i=1}^m\sum_{j=1}^n \frac{\partial f}{\partial X_{ij}}\,dX_{ij} = \sum_{i=1}^m\sum_{j=1}^n \left(\frac{\partial f}{\partial\mathbf{X}}\right)^\top_{ji} dX_{ij} = \mathrm{tr}\!\left(\left(\frac{\partial f}{\partial\mathbf{X}}\right)^\top d\mathbf{X}\right)$$
若同时有 $df = \mathrm{tr}(\mathbf{G}^\top d\mathbf{X})$，两式相减得对一切 $d\mathbf{X}\in\mathbb{R}^{m\times n}$ 均有 $\mathrm{tr}((\mathbf{G}-\frac{\partial f}{\partial\mathbf{X}})^\top d\mathbf{X}) = 0$。取 $d\mathbf{X} = \mathbf{G}-\frac{\partial f}{\partial\mathbf{X}}$，得 $\|\mathbf{G}-\frac{\partial f}{\partial\mathbf{X}}\|_F^2 = 0 \implies \mathbf{G} = \frac{\partial f}{\partial\mathbf{X}}$！$\blacksquare$

> **迹的四大搬运神技（把 $d\mathbf{X}$ 孤立到最右端的全套工具）**：
> 1. **线性拆解**：$\mathrm{tr}(\alpha\mathbf{A}+\beta\mathbf{B}) = \alpha\,\mathrm{tr}(\mathbf{A})+\beta\,\mathrm{tr}(\mathbf{B})$；
> 2. **标量套迹**：任何标量 $c\in\mathbb{R}$ 都满足 $c = \mathrm{tr}(c)$（比如 $\mathbf{a}^\top\mathbf{X}\mathbf{b} = \mathrm{tr}(\mathbf{a}^\top\mathbf{X}\mathbf{b}) = \mathrm{tr}(\mathbf{b}\mathbf{a}^\top\mathbf{X})$！）；
> 3. **循环轮换**：$\mathrm{tr}(\mathbf{ABC}) = \mathrm{tr}(\mathbf{CAB}) = \mathrm{tr}(\mathbf{BCA})$（只需每次相乘维度合法，**绝不可任意两两对调**，如 $\mathrm{tr}(\mathbf{ABC})\neq\mathrm{tr}(\mathbf{ACB})$！）；
> 4. **转置救场**：遇到 $d\mathbf{X}^\top$ 别慌！由 $\mathrm{tr}(\mathbf{M}^\top) = \mathrm{tr}(\mathbf{M})$，永远有 **$\mathrm{tr}(\mathbf{A}\,d\mathbf{X}^\top) = \mathrm{tr}((d\mathbf{X})\mathbf{A}^\top) = \mathrm{tr}(\mathbf{A}^\top d\mathbf{X})$**！
> 5. **迹-Hadamard 互换**：对任意三个同形状矩阵 $\mathbf{A},\mathbf{B},\mathbf{C}\in\mathbb{R}^{m\times n}$，逐元素展开即得
>    $$\mathrm{tr}\big(\mathbf{A}^\top(\mathbf{B}\odot\mathbf{C})\big) \;=\; \sum_{i,j} A_{ij}B_{ij}C_{ij} \;=\; \mathrm{tr}\big((\mathbf{A}\odot\mathbf{B})^\top\mathbf{C}\big) \tag{23.2}$$

---

#### 十大矩阵微分黄金运算法则（全部无跳步严格证明！）

以下 $\mathbf{X}, \mathbf{Y}$ 为矩阵变量，$\mathbf{A}, \mathbf{B}$ 为常数矩阵（与自变量无关，故 $d\mathbf{A}=\mathbf{O}$），$\alpha,\beta\in\mathbb{R}$ 为常数：

1. **线性法则**：$d(\alpha\mathbf{X} + \beta\mathbf{Y}) = \alpha\,d\mathbf{X} + \beta\,d\mathbf{Y}$。（由线性映射 Fréchet 微分等于自身立得。）
2. **矩阵乘法法则**：
   $$d(\mathbf{XY}) \;=\; (d\mathbf{X})\mathbf{Y} + \mathbf{X}(d\mathbf{Y}) \tag{23.3}$$
   **证明**：考察 $(\mathbf{X}+d\mathbf{X})(\mathbf{Y}+d\mathbf{Y}) - \mathbf{XY} = (d\mathbf{X})\mathbf{Y} + \mathbf{X}(d\mathbf{Y}) + (d\mathbf{X})(d\mathbf{Y})$。由次乘性 $\|(d\mathbf{X})(d\mathbf{Y})\|_F \le \|d\mathbf{X}\|_F\|d\mathbf{Y}\|_F = o(\|d\mathbf{X}\|_F + \|d\mathbf{Y}\|_F)$，线性主部即式（23.3）。**切记绝不可交换左右顺序！**
3. **转置法则**：$d(\mathbf{X}^\top) = (d\mathbf{X})^\top$。（线性映射的微分即自身。）
4. **迹法则**：$d\big(\mathrm{tr}(\mathbf{X})\big) = \mathrm{tr}(d\mathbf{X})$。（迹是线性泛函，微分即自身。）
5. **逆矩阵微分法则**（设 $\mathbf{X}\in GL(n,\mathbb{R})$ 可逆）：
   $$d(\mathbf{X}^{-1}) \;=\; -\mathbf{X}^{-1}\,(d\mathbf{X})\,\mathbf{X}^{-1} \tag{23.4}$$
   **无跳步证明**：由恒等式 $\mathbf{X}\mathbf{X}^{-1} = \mathbf{I}_n$ 两边同时取微分，左侧应用乘法法则（23.3）、右侧常数微分得 $\mathbf{O}$：
   $$(d\mathbf{X})\mathbf{X}^{-1} + \mathbf{X}\,d(\mathbf{X}^{-1}) = \mathbf{O} \;\implies\; \mathbf{X}\,d(\mathbf{X}^{-1}) = -(d\mathbf{X})\mathbf{X}^{-1}$$
   两边同时**左乘** $\mathbf{X}^{-1}$，立得 $d(\mathbf{X}^{-1}) = -\mathbf{X}^{-1}(d\mathbf{X})\mathbf{X}^{-1}$！$\blacksquare$
   （对照一维 $d(x^{-1}) = -x^{-2}dx$：只是因为矩阵不交换，两个 $\mathbf{X}^{-1}$ 必须一左一右夹住 $d\mathbf{X}$！）
6. **行列式与对数行列式微分法则（Jacobi 公式，正式跨章闭环 Ch 21 伏笔！）**：
   对任意方阵 $\mathbf{X}\in\mathbb{R}^{n\times n}$，记其伴随矩阵为 $\mathrm{adj}(\mathbf{X})$（满足 $\mathbf{X}\,\mathrm{adj}(\mathbf{X}) = \det(\mathbf{X})\mathbf{I}_n$，见第 13 章）：
   $$d(\det\mathbf{X}) \;=\; \mathrm{tr}\big(\mathrm{adj}(\mathbf{X})\,d\mathbf{X}\big) \tag{23.5}$$
   特别地，当 $\mathbf{X}$ 可逆时 $\mathrm{adj}(\mathbf{X}) = \det(\mathbf{X})\mathbf{X}^{-1}$，于是：
   $$d(\det\mathbf{X}) \;=\; \det(\mathbf{X})\,\mathrm{tr}(\mathbf{X}^{-1}d\mathbf{X}), \qquad d\big(\ln|\det\mathbf{X}|\big) \;=\; \mathrm{tr}(\mathbf{X}^{-1}d\mathbf{X}) \tag{23.6}$$
   **无跳步证明**：由第 13 章拉普拉斯第 $i$ 行展开 $\det(\mathbf{X}) = \sum_{j=1}^n X_{ij} C_{ij}$（其中代数余子式 $C_{ij}$ 完全不含第 $i$ 行任何元素，特别不含 $X_{ij}$！）。因此关于 $X_{ij}$ 求偏导立得 $\frac{\partial \det(\mathbf{X})}{\partial X_{ij}} = C_{ij}$！
   回忆第 13 章伴随矩阵的定义：$\mathrm{adj}(\mathbf{X}) = \mathbf{C}^\top$（即 $\mathbf{C} = (\mathrm{adj}(\mathbf{X}))^\top$）。直接代入第一识别定理（23.1）：
   $$d(\det\mathbf{X}) = \sum_{i,j} C_{ij}\,dX_{ij} = \mathrm{tr}\big(\mathbf{C}^\top d\mathbf{X}\big) = \mathrm{tr}\big(\mathrm{adj}(\mathbf{X})\,d\mathbf{X}\big)$$
   当 $\det(\mathbf{X})\neq 0$ 时，由链式法则 $d\ln|\det\mathbf{X}| = \frac{d(\det\mathbf{X})}{\det(\mathbf{X})} = \mathrm{tr}(\mathbf{X}^{-1}d\mathbf{X})$！再将 $\mathbf{X}^{-1} = (\mathbf{X}^{-\top})^\top$ 塞进识别定理（23.1），一举读出：
   $$\frac{\partial \ln|\det\mathbf{X}|}{\partial \mathbf{X}} \;=\; \mathbf{X}^{-\top} \qquad (\text{当 }\mathbf{X}\in\mathbb{S}_{++}^n\text{ 时自由求导得 }\mathbf{X}^{-1}\text{！}) \tag{23.7}$$
   证毕！$\blacksquare$
7. **Hadamard 积法则**：$d(\mathbf{X}\odot\mathbf{Y}) = (d\mathbf{X})\odot\mathbf{Y} + \mathbf{X}\odot(d\mathbf{Y})$。（逐分量乘积法则立得。）
8. **逐元素标量函数法则**：设 $\sigma:\mathbb{R}\to\mathbb{R}$ 可微且逐元素作用于矩阵，$(\sigma(\mathbf{X}))_{ij} := \sigma(X_{ij})$，则
   $$d\big(\sigma(\mathbf{X})\big) \;=\; \sigma'(\mathbf{X})\odot d\mathbf{X} \tag{23.8}$$
9. **Kronecker 积法则**：$d(\mathbf{X}\otimes\mathbf{Y}) = (d\mathbf{X})\otimes\mathbf{Y} + \mathbf{X}\otimes(d\mathbf{Y})$。（因每个元素皆为 $X_{ij}Y_{kl}$ 双线性乘积。）
10. **矩阵正整数幂法则**：反复应用乘法法则（23.3）并注意不可交换：
    $$d(\mathbf{X}^k) \;=\; \sum_{j=0}^{k-1} \mathbf{X}^j\,(d\mathbf{X})\,\mathbf{X}^{k-1-j}$$
    （⚠️ 特别警醒：$d(\mathbf{X}^2) = (d\mathbf{X})\mathbf{X} + \mathbf{X}(d\mathbf{X})$，一般**绝不等于** $2\mathbf{X}\,d\mathbf{X}$！只有在放进**迹**内部时，利用 $\mathrm{tr}((d\mathbf{X})\mathbf{X}) = \mathrm{tr}(\mathbf{X}\,d\mathbf{X})$ 才合并为 $d\,\mathrm{tr}(\mathbf{X}^2) = 2\,\mathrm{tr}(\mathbf{X}\,d\mathbf{X})$！）

---

#### ⚠️ 论文最隐蔽的陷阱：对称矩阵求导的两种截然不同含义！

读最优化与统计学论文时，你会经常见到两本权威资料对同一个对称正定矩阵 $\mathbf{X}\in\mathbb{S}_{++}^n$ 的 $\frac{\partial \ln\det(\mathbf{X})}{\partial \mathbf{X}}$ 给出**两个长得完全不一样的答案**：
- **答案 A（大多数优化论文）**：$\dfrac{\partial \ln\det(\mathbf{X})}{\partial \mathbf{X}} = \mathbf{X}^{-1}$；
- **答案 B（*The Matrix Cookbook* 第 2.8 节）**：$\dfrac{\partial \ln\det(\mathbf{X})}{\partial \mathbf{X}} = 2\mathbf{X}^{-1} - \mathrm{diag}(\mathbf{X}^{-1})$！

到底谁对？**两个都对，只是求导变量的定义不同！** 用一个 $2\times 2$ 矩阵一眼戳穿真相：
- **视角 A（无约束自由求导 / 欧氏梯度，最推荐）**：先把 $X_{12}$ 和 $X_{21}$ 当成两个**彼此独立的变量**求导，得到 $\mathbf{G} = \mathbf{X}^{-\top}$；求完后再把对称性 $\mathbf{X}^\top=\mathbf{X}$ 代入，得 $\mathbf{G} = \mathbf{X}^{-1}$。此时对任意对称增量 $d\mathbf{X}\in\mathbb{S}^n$，微分公式 $df = \mathrm{tr}(\mathbf{G}^\top d\mathbf{X}) = \langle\mathbf{G}, d\mathbf{X}\rangle_F$ **丝毫不差完全成立**（且若 $\mathbf{G}$ 非对称，只需正交投影到对称子空间 $\mathbb{S}^n$ 上：$\mathrm{Proj}_{\mathbb{S}^n}(\mathbf{G}) = \frac{1}{2}(\mathbf{G}+\mathbf{G}^\top)$，因为对任意对称 $d\mathbf{X}$ 有 $\mathrm{tr}(\mathbf{G}^\top d\mathbf{X}) = \mathrm{tr}(\frac{\mathbf{G}+\mathbf{G}^\top}{2} d\mathbf{X})$！）。
- **视角 B（强行把 $X_{21}$ 替换成 $X_{12}$ 再求普通偏导）**：把 $\det\mathbf{X} = X_{11}X_{22} - X_{12}^2$ 写成只含三个独立变量 $(X_{11}, X_{12}, X_{22})$ 的函数！此时改动非对角元 $X_{12}$ 会**同时触发 $(1,2)$ 和 $(2,1)$ 两个位置的变动**，链式法则把两份偏导叠在一起：
  $$\left(\frac{\partial f}{\partial \mathbf{X}_{\text{sym}}}\right)_{ij} = \begin{cases} G_{ii}, & i = j \\ G_{ij} + G_{ji}, & i \neq j \end{cases} \;\Longrightarrow\; \mathbf{G}_{\text{sym}} = \mathbf{G} + \mathbf{G}^\top - \mathrm{diag}(\mathbf{G})$$
  对 $\mathbf{G} = \mathbf{X}^{-1}$ 代入立得 $2\mathbf{X}^{-1} - \mathrm{diag}(\mathbf{X}^{-1})$！（第 6 节 SymPy 已 100% 精确验证！）
  **黄金忠告**：做梯度下降、最优化 KKT 或写微分 $df=\mathrm{tr}(\mathbf{G}^\top d\mathbf{X})$ 时，**永远使用视角 A（自由求导 + 必要时对称化 $\frac{\mathbf{G}+\mathbf{G}^\top}{2}$）**！因为视角 B 把非对角元多算了 2 倍，如果盲目直接套用 $\mathrm{tr}(\mathbf{G}_{\text{sym}}^\top d\mathbf{X})$ 会把非对角项算错成 2 倍！

---

### 4.3 标量对向量 / 矩阵求导核心速查表（均由系统微分法 2 行即出）

| 函数 $f$ | 微分推导核心步骤（无跳步） | 保形状导数（分母布局） |
| :--- | :--- | :--- |
| $\mathbf{a}^\top\mathbf{x}$ | $df = \mathbf{a}^\top d\mathbf{x}$ | $\nabla_{\mathbf{x}} f = \mathbf{a}$ |
| $\mathbf{x}^\top\mathbf{A}\mathbf{x}$ | $df = (d\mathbf{x})^\top\mathbf{A}\mathbf{x} + \mathbf{x}^\top\mathbf{A}\,d\mathbf{x} = \mathbf{x}^\top(\mathbf{A}^\top+\mathbf{A})\,d\mathbf{x}$ | $\nabla_{\mathbf{x}} f = (\mathbf{A}+\mathbf{A}^\top)\mathbf{x}$ |
| $\frac{1}{2}\|\mathbf{A}\mathbf{x}-\mathbf{b}\|_2^2$ | $df = (\mathbf{A}\mathbf{x}-\mathbf{b})^\top\mathbf{A}\,d\mathbf{x}$ | $\nabla_{\mathbf{x}} f = \mathbf{A}^\top(\mathbf{A}\mathbf{x}-\mathbf{b})$ |
| $\mathbf{a}^\top\mathbf{X}\mathbf{b}$ | $df = \mathrm{tr}(\mathbf{a}^\top(d\mathbf{X})\mathbf{b}) = \mathrm{tr}(\mathbf{b}\mathbf{a}^\top d\mathbf{X})$ | $\dfrac{\partial f}{\partial\mathbf{X}} = \mathbf{a}\mathbf{b}^\top$ |
| $\mathrm{tr}(\mathbf{A}\mathbf{X})$ | $df = \mathrm{tr}(\mathbf{A}\,d\mathbf{X}) = \mathrm{tr}((\mathbf{A}^\top)^\top d\mathbf{X})$ | $\dfrac{\partial f}{\partial\mathbf{X}} = \mathbf{A}^\top$ |
| $\mathrm{tr}(\mathbf{A}\mathbf{X}^\top)$ | $df = \mathrm{tr}(\mathbf{A}\,d\mathbf{X}^\top) = \mathrm{tr}(\mathbf{A}^\top d\mathbf{X})$ | $\dfrac{\partial f}{\partial\mathbf{X}} = \mathbf{A}$ |
| $\frac{1}{2}\|\mathbf{X}\|_F^2 = \frac{1}{2}\mathrm{tr}(\mathbf{X}^\top\mathbf{X})$ | $df = \frac{1}{2}\mathrm{tr}((d\mathbf{X}^\top)\mathbf{X} + \mathbf{X}^\top d\mathbf{X}) = \mathrm{tr}(\mathbf{X}^\top d\mathbf{X})$ | $\dfrac{\partial f}{\partial\mathbf{X}} = \mathbf{X}$ |
| $\mathrm{tr}(\mathbf{A}\mathbf{X}\mathbf{B}\mathbf{X}^\top)$ | $df = \mathrm{tr}(\mathbf{B}\mathbf{X}^\top\mathbf{A}\,d\mathbf{X}) + \mathrm{tr}(\mathbf{B}^\top\mathbf{X}^\top\mathbf{A}^\top d\mathbf{X})$ | $\dfrac{\partial f}{\partial\mathbf{X}} = \mathbf{A}^\top\mathbf{X}\mathbf{B}^\top + \mathbf{A}\mathbf{X}\mathbf{B}$ |
| $\mathbf{a}^\top\mathbf{X}^{-1}\mathbf{b}$ | $df = -\mathrm{tr}(\mathbf{a}^\top\mathbf{X}^{-1}(d\mathbf{X})\mathbf{X}^{-1}\mathbf{b}) = -\mathrm{tr}(\mathbf{X}^{-1}\mathbf{b}\mathbf{a}^\top\mathbf{X}^{-1}d\mathbf{X})$ | $\dfrac{\partial f}{\partial\mathbf{X}} = -\mathbf{X}^{-\top}\mathbf{a}\mathbf{b}^\top\mathbf{X}^{-\top}$ |
| $\mathrm{tr}(\mathbf{S}\mathbf{X}^{-1})$ | $df = -\mathrm{tr}(\mathbf{S}\mathbf{X}^{-1}(d\mathbf{X})\mathbf{X}^{-1}) = -\mathrm{tr}(\mathbf{X}^{-1}\mathbf{S}\mathbf{X}^{-1}d\mathbf{X})$ | $\dfrac{\partial f}{\partial\mathbf{X}} = -\mathbf{X}^{-\top}\mathbf{S}^\top\mathbf{X}^{-\top}$ |
| $\ln|\det\mathbf{X}|$ | $df = \mathrm{tr}(\mathbf{X}^{-1}d\mathbf{X}) = \mathrm{tr}((\mathbf{X}^{-\top})^\top d\mathbf{X})$ | $\dfrac{\partial f}{\partial\mathbf{X}} = \mathbf{X}^{-\top}$ |

---

### 4.4 矩阵对矩阵求导（`vec` 向量化法）与二阶微分海森识别

#### 1. 矩阵对矩阵求导：用 `vec` 降维成标准雅可比矩阵！
如果函数本身输出的是一个矩阵 $\mathbf{F}(\mathbf{X}) \in \mathbb{R}^{p\times q}$（自变量 $\mathbf{X}\in\mathbb{R}^{m\times n}$），直接把所有偏导摆成四阶张量既难写又难乘。Magnus 与 Neudecker 给出的**唯一工业标准解法**是：利用第 18 章的按列拉直算子 $\mathrm{vec}(\cdot)$，将 $\mathbf{F}(\mathbf{X})$ 转化为标准向量映射 $\mathrm{vec}(\mathbf{F}): \mathbb{R}^{mn}\to\mathbb{R}^{pq}$，其 $(pq)\times(mn)$ **雅可比矩阵**由下式唯一识别：
$$d\,\mathrm{vec}(\mathbf{F}) \;=\; \mathbf{J}_{\mathbf{F}}(\mathbf{X})\,d\,\mathrm{vec}(\mathbf{X}) \;\iff\; \frac{\partial\,\mathrm{vec}(\mathbf{F})}{\partial\,\mathrm{vec}(\mathbf{X})} \;=\; \mathbf{J}_{\mathbf{F}}(\mathbf{X}) \in \mathbb{R}^{pq\times mn} \tag{23.9}$$
（注：按分子布局与第 20 章 $\mathbf{J}_{\mathbf{f}}$ 严格统一，所以链式法则直接相乘 $\mathbf{J}_{\mathbf{G}\circ\mathbf{F}} = \mathbf{J}_{\mathbf{G}}\mathbf{J}_{\mathbf{F}}$，完全不用猜转置！）

配合第 18 章 **Roth 向量化恒等式** $\mathrm{vec}(\mathbf{AXB}) = (\mathbf{B}^\top\otimes\mathbf{A})\mathrm{vec}(\mathbf{X})$ 与**交换矩阵（Commutation Matrix）$\mathbf{K}_{m,n}\in\mathbb{R}^{mn\times mn}$**（唯一满足 $\mathrm{vec}(\mathbf{X}^\top) = \mathbf{K}_{m,n}\mathrm{vec}(\mathbf{X})$ 的置换正交阵，满足 $\mathbf{K}_{m,n}^\top = \mathbf{K}_{m,n}^{-1} = \mathbf{K}_{n,m}$ 及交换律 $\mathbf{K}_{p,m}(\mathbf{A}\otimes\mathbf{B}) = (\mathbf{B}\otimes\mathbf{A})\mathbf{K}_{q,n}$），立刻零跳步秒杀四大矩阵对矩阵导数：
1. **双边线性映射 $\mathbf{F}(\mathbf{X}) = \mathbf{AXB}$**：
   $$d\,\mathrm{vec}(\mathbf{AXB}) = \mathrm{vec}(\mathbf{A}(d\mathbf{X})\mathbf{B}) = (\mathbf{B}^\top\otimes\mathbf{A})\,d\,\mathrm{vec}(\mathbf{X}) \;\implies\; \frac{\partial\,\mathrm{vec}(\mathbf{AXB})}{\partial\,\mathrm{vec}(\mathbf{X})} = \mathbf{B}^\top\otimes\mathbf{A}$$
2. **矩阵求逆映射 $\mathbf{F}(\mathbf{X}) = \mathbf{X}^{-1}$**：
   $$d\,\mathrm{vec}(\mathbf{X}^{-1}) = \mathrm{vec}\big(-\mathbf{X}^{-1}(d\mathbf{X})\mathbf{X}^{-1}\big) = -\big(\mathbf{X}^{-\top}\otimes\mathbf{X}^{-1}\big)\,d\,\mathrm{vec}(\mathbf{X}) \;\implies\; \frac{\partial\,\mathrm{vec}(\mathbf{X}^{-1})}{\partial\,\mathrm{vec}(\mathbf{X})} = -\mathbf{X}^{-\top}\otimes\mathbf{X}^{-1} \tag{23.10}$$
3. **矩阵转置映射 $\mathbf{F}(\mathbf{X}) = \mathbf{X}^\top$**：
   $$d\,\mathrm{vec}(\mathbf{X}^\top) = \mathbf{K}_{m,n}\,d\,\mathrm{vec}(\mathbf{X}) \;\implies\; \frac{\partial\,\mathrm{vec}(\mathbf{X}^\top)}{\partial\,\mathrm{vec}(\mathbf{X})} = \mathbf{K}_{m,n}$$
4. **矩阵二次映射 $\mathbf{F}(\mathbf{X}) = \mathbf{X}^\top\mathbf{A}\mathbf{X}$**（$\mathbf{X}\in\mathbb{R}^{m\times n},\;\mathbf{A}\in\mathbb{R}^{m\times m}$）：
   $$d\,\mathrm{vec}(\mathbf{X}^\top\mathbf{A}\mathbf{X}) = \mathrm{vec}\big((d\mathbf{X})^\top\mathbf{A}\mathbf{X}\big) + \mathrm{vec}\big(\mathbf{X}^\top\mathbf{A}(d\mathbf{X})\big) = \Big[((\mathbf{A}\mathbf{X})^\top\otimes\mathbf{I}_n)\mathbf{K}_{m,n} + (\mathbf{I}_n\otimes\mathbf{X}^\top\mathbf{A})\Big]d\,\mathrm{vec}(\mathbf{X})$$

---

#### 2. 二阶微分与海森矩阵识别定理

要把一阶微分 $df(\mathbf{X}; d\mathbf{X})$ 继续再求一次微分得到**二阶微分 $d^2 f$**，牢记一条铁律：**对第一次求出的 $df$ 再次应用算子 $d$ 时，增量矩阵 $d\mathbf{X}$ 本身被视为固定不变的常数方向**（即 $d(d\mathbf{X}) = \mathbf{O}$，正如第 20 章二阶方向导数沿固定方向 $\mathbf{v}$ 两次求导！）！

**定理 23.2（Magnus-Neudecker 第二识别定理——二阶微分识别海森矩阵）**
设标量函数 $f:\Omega\subseteq\mathbb{R}^{m\times n}\to\mathbb{R}$ 二阶连续可微（$C^2$），记 $\mathbf{x} := \mathrm{vec}(\mathbf{X})\in\mathbb{R}^{mn}$。如果其二阶微分可以写成二次型形式
$$d^2 f(\mathbf{X};\, d\mathbf{X}) \;=\; (d\mathbf{x})^\top \mathbf{B}\,(d\mathbf{x})$$
（其中 $\mathbf{B}\in\mathbb{R}^{mn\times mn}$ 是仅依赖于 $\mathbf{X}$、不依赖于 $d\mathbf{X}$ 的方阵），则 $f$ 关于 $\mathbf{x}=\mathrm{vec}(\mathbf{X})$ 的对称**海森矩阵** $\mathbf{H}_f(\mathbf{X}) := \frac{\partial^2 f}{\partial \mathbf{x}\,\partial\mathbf{x}^\top}$ 唯一由**对称化公式**给出：
$$\mathbf{H}_f(\mathbf{X}) \;=\; \frac{1}{2}\big(\mathbf{B} + \mathbf{B}^\top\big) \tag{23.11}$$
**【无跳步证明】**
由第 20 章二阶泰勒展开，$f(\mathbf{x}+d\mathbf{x}) = f(\mathbf{x}) + \nabla f(\mathbf{x})^\top d\mathbf{x} + \frac{1}{2}(d\mathbf{x})^\top\mathbf{H}_f(\mathbf{x})(d\mathbf{x}) + o(\|d\mathbf{x}\|_2^2)$，故精确二阶微分 $d^2 f = (d\mathbf{x})^\top\mathbf{H}_f(\mathbf{x})(d\mathbf{x})$。而由第 16 章二次型无损对称化恒等式，$(d\mathbf{x})^\top\mathbf{B}(d\mathbf{x}) = (d\mathbf{x})^\top\frac{\mathbf{B}+\mathbf{B}^\top}{2}(d\mathbf{x})$ 对一切 $d\mathbf{x}\in\mathbb{R}^{mn}$ 成立。因为对称矩阵由其二次型唯一决定（第 16 章极化恒等式），立得 $\mathbf{H}_f = \frac{1}{2}(\mathbf{B}+\mathbf{B}^\top)$！$\blacksquare$

> ⚠️ **关键提醒**：把 $\mathrm{tr}(\mathbf{U}\,d\mathbf{X}\,\mathbf{V}\,d\mathbf{X})$ 化为 $\mathrm{vec}$ 二次型时，千万不要漏掉**转置与交换矩阵 $\mathbf{K}_{m,n}$**！记住通用连接恒等式（由 $\mathrm{tr}(\mathbf{P}^\top\mathbf{Q}) = \mathrm{vec}(\mathbf{P})^\top\mathrm{vec}(\mathbf{Q})$ 与 Roth 恒等式 2 行立证）：
> $$\mathrm{tr}\big(\mathbf{A}\,(d\mathbf{X})^\top\,\mathbf{B}\,(d\mathbf{X})\big) \;=\; \mathrm{vec}(d\mathbf{X})^\top\big(\mathbf{A}^\top\otimes\mathbf{B}\big)\,\mathrm{vec}(d\mathbf{X}) \tag{23.12}$$
> $$\mathrm{tr}\big(\mathbf{A}\,(d\mathbf{X})\,\mathbf{B}\,(d\mathbf{X})\big) \;=\; \mathrm{vec}(d\mathbf{X})^\top\mathbf{K}_{n,m}\big(\mathbf{A}^\top\otimes\mathbf{B}\big)\,\mathrm{vec}(d\mathbf{X}) \tag{23.13}$$
> 对比式（23.12）和（23.13）的微妙差别——有没有转置，决定着交换矩阵 $\mathbf{K}_{n,m}$ 是否现身！我们在例题 23.3 中将看到这个“$\mathbf{K}_{n,n}$ 密码”如何一举揭开 $-\ln\det(\mathbf{X})$ 凸性的全部真相！

---

### 4.5 计算图上的前向微分（JVP）与反向微分（VJP）链式累积

在现代科学计算中，多元复合函数 $\mathbf{y} = \mathbf{f}(\mathbf{x})$（$\mathbf{x}\in\mathbb{R}^n,\;\mathbf{y}\in\mathbb{R}^m$）往往由大量初等运算按**有向无环图（DAG，Directed Acyclic Graph）**连接而成。为简化记号，先看链式复合 $\mathbf{x} = \mathbf{v}_0 \xrightarrow{\mathbf{g}_1} \mathbf{v}_1 \xrightarrow{\mathbf{g}_2} \cdots \xrightarrow{\mathbf{g}_L} \mathbf{v}_L = \mathbf{y}$，记每一步的局部雅可比矩阵为 $\mathbf{J}_k := \mathbf{J}_{\mathbf{g}_k}(\mathbf{v}_{k-1})$。由第 20 章多元链式法则，总雅可比矩阵是长连乘积：
$$\mathbf{J}_{\mathbf{f}}(\mathbf{x}) \;=\; \mathbf{J}_L\,\mathbf{J}_{L-1}\cdots\mathbf{J}_2\,\mathbf{J}_1 \in \mathbb{R}^{m\times n}$$
虽然矩阵乘法满足结合律，但**从右往左加括号**还是**从左往右加括号**，会导致计算复杂度天差地别！

#### 1. 前向模式微分（Forward-Mode / 雅可比-向量积 JVP）
给定一个输入切方向 $\dot{\mathbf{x}} \in \mathbb{R}^n$，定义各节点的前向切向量 $\dot{\mathbf{v}}_k := d\mathbf{v}_k = \frac{\partial\mathbf{v}_k}{\partial\mathbf{x}}\dot{\mathbf{x}}$，**从输入到输出（$k=1 \to L$）顺序推进**：
$$\dot{\mathbf{v}}_0 = \dot{\mathbf{x}}, \qquad \dot{\mathbf{v}}_k \;=\; \mathbf{J}_k\,\dot{\mathbf{v}}_{k-1} \qquad (k = 1, \dots, L) \tag{23.14}$$
- **单趟产出**：1 趟前向扫描计算出总雅可比与 $\dot{\mathbf{x}}$ 的乘积 **$\mathbf{J}_{\mathbf{f}}\dot{\mathbf{x}}$（JVP）**，即方向导数；特别取 $\dot{\mathbf{x}} = \mathbf{e}_j$ 即可得到总雅可比 $\mathbf{J}_{\mathbf{f}}$ 的**第 $j$ 列**！
- **全雅可比总代价**：须依次代入 $n$ 个标准基向量 $\mathbf{e}_1,\dots,\mathbf{e}_n$ 跑 **$n$ 趟**，总耗时 $O(n)\cdot C_{\mathrm{fwd}}$；优点是无需缓存中间激活状态（内存 $O(1)$）！

#### 2. 反向模式微分（Reverse-Mode / 向量-雅可比积 VJP / 伴随法）
给定一个输出余切向量（对偶权重）$\bar{\mathbf{y}} \in \mathbb{R}^m$，定义各节点的**伴随向量（Adjoint Vector）** $\bar{\mathbf{v}}_k := \left(\frac{\partial\mathbf{y}}{\partial\mathbf{v}_k}\right)^\top\bar{\mathbf{y}}$（当输出为标量 $m=1$ 且取 $\bar{y}=1$ 时，$\bar{\mathbf{v}}_k \equiv \nabla_{\mathbf{v}_k} y$ 正是保形状梯度！），**先正向求值并缓存所有中间值 $\mathbf{v}_k$，再从输出到输入（$k=L \to 1$）逆向回传**：
$$\bar{\mathbf{v}}_L = \bar{\mathbf{y}}, \qquad \bar{\mathbf{v}}_{k-1} \;=\; \mathbf{J}_k^\top\,\bar{\mathbf{v}}_k \qquad (k = L, \dots, 1) \tag{23.15}$$
在一般含分叉的 DAG 中，若节点 $\mathbf{v}_u$ 同时馈入多个下游后继节点 $w \in \mathrm{succ}(u)$，由多路径链式法则，反向伴随精准累加所有出边回传贡献：
$$\bar{\mathbf{v}}_u \;=\; \sum_{w\in\mathrm{succ}(u)} \left(\frac{\partial\mathbf{v}_w}{\partial\mathbf{v}_u}\right)^\top \bar{\mathbf{v}}_w \tag{23.16}$$
（对于矩阵节点 $\mathbf{U}$，伴随法则等价于：若局部微分 $d\mathbf{W} = \mathcal{L}_u(d\mathbf{U})$，则由 Frobenius 内积伴随定义 $\langle \bar{\mathbf{W}}, \mathcal{L}_u(d\mathbf{U})\rangle_F = \langle \mathcal{L}_u^*(\bar{\mathbf{W}}), d\mathbf{U}\rangle_F$ 直接给出 $\bar{\mathbf{U}} = \mathcal{L}_u^*(\bar{\mathbf{W}})$——这正是我们前面用 $\mathrm{tr}(\bar{\mathbf{W}}^\top d\mathbf{W})$ 挪动 $d\mathbf{U}$ 到最右端所做的事情！）
- **单趟产出**：1 趟反向扫描计算出 **$\mathbf{J}_{\mathbf{f}}^\top\bar{\mathbf{y}}$（VJP）**，即总雅可比的**第 $i$ 行**（取 $\bar{\mathbf{y}}=\mathbf{e}_i$）；
- **全雅可比总代价**：只需跑 **$m$ 趟**，总耗时 $O(m)\cdot C_{\mathrm{fwd}}$！特别地，当输出是单个标量（$m = 1$）而输入维数高达 $n = 10^6$ 时，**反向模式仅用 1 趟（约 $3\times$ 前向耗时）就一次性精确算出全部一百万个偏导数**，代价是必须存储前向中间状态（空间换时间）！

---

#### 3. 终极工程自查武器：中心差分与复步微分（Complex-Step Differentiation）

手推出复杂的矩阵梯度 $\mathbf{G} = \frac{\partial f}{\partial\mathbf{X}}$ 后，如何 100% 确保自己没有丢掉一个转置或负号？除了中心差分（截断误差 $O(h^2)$，最佳步长 $h\approx \epsilon_{\text{mach}}^{1/3}\approx 6\times 10^{-6}$ 下精度约 $10^{-10}$），纯数学还藏着一件令人惊叹的黑科技——**复步微分（Complex-Step Differentiation）**！
设实矩阵函数 $f(\mathbf{X})$ 在 $\mathbf{X}$ 附近可解析延拓到复平面。对任意位置 $(i, j)$ 施加纯虚微小扰动 $i h\mathbf{E}_{ij}$（$h > 0$ 极小），作复泰勒展开：
$$f(\mathbf{X} + i h\mathbf{E}_{ij}) \;=\; f(\mathbf{X}) + i h\,\frac{\partial f}{\partial X_{ij}} - \frac{h^2}{2}\frac{\partial^2 f}{\partial X_{ij}^2} - i\frac{h^3}{6}\frac{\partial^3 f}{\partial X_{ij}^3} + O(h^4)$$
两边同时**取虚部再除以 $h$**（实部全部自动过滤，完全没有两个相近数相减！）：
$$\frac{\partial f}{\partial X_{ij}} \;=\; \frac{\mathrm{Im}\big(f(\mathbf{X} + i h\mathbf{E}_{ij})\big)}{h} + O(h^2) \tag{23.17}$$
因为公式里**零减法操作，彻底免疫浮点灾难性抵消（第 57 章）**，你可以大胆把步长压到 $h = 10^{-12}$ 甚至 $10^{-30}$，直接以 $10^{-15}\sim 10^{-16}$ 的双精度机器极限验出任何一丁点符号错误！（⚠️ 唯一注意：复数代码中不能用会取共轭的 `np.vdot` 或共轭转置 `.conj().T`，须保持纯解析运算如 `np.sum(R * R)` 与 `.T`！）

---

## 5. 经典手算例题精讲（Worked Examples）

### 例题 23.1（三重嵌套标量矩阵求导与唯一驻点秒解）
设 $\mathbf{S}\in\mathbb{S}_{++}^n$ 与 $\mathbf{A}\in\mathbb{R}^{n\times n}$ 为常数矩阵，对一般可逆矩阵 $\mathbf{X}\in GL(n,\mathbb{R})$（在 $\det\mathbf{X} > 0$ 区域内）定义：
$$f(\mathbf{X}) \;=\; \mathrm{tr}\big(\mathbf{S}\mathbf{X}^{-1}\big) + \ln\det(\mathbf{X}) + \frac{1}{2}\big\|\mathbf{A}\mathbf{X} - \mathbf{I}_n\big\|_F^2$$
1. 用系统微分法零跳步求出精确保形状梯度 $\dfrac{\partial f}{\partial\mathbf{X}}$；
2. 考察前两项组成的函数 $g(\mathbf{X}) := \mathrm{tr}(\mathbf{S}\mathbf{X}^{-1}) + \ln\det(\mathbf{X})$（常见于多元高斯最大似然估计），令 $\frac{\partial g}{\partial\mathbf{X}} = \mathbf{O}$，求其在 $\mathbb{S}_{++}^n$ 上的唯一驻点 $\mathbf{X}^*$。

**【分步手推解答】**
1. **逐项取微分，统一化为 $\mathrm{tr}((\cdots)^\top d\mathbf{X})$ 标准形**：
   - **第一项**（迹法则 + 逆矩阵微分 23.4 + 迹循环移位）：
     $$d\,\mathrm{tr}(\mathbf{S}\mathbf{X}^{-1}) = \mathrm{tr}\big(\mathbf{S}\,d(\mathbf{X}^{-1})\big) = -\mathrm{tr}\big(\mathbf{S}\mathbf{X}^{-1}(d\mathbf{X})\mathbf{X}^{-1}\big) = -\mathrm{tr}\big(\mathbf{X}^{-1}\mathbf{S}\mathbf{X}^{-1}\,d\mathbf{X}\big)$$
     把 $d\mathbf{X}$ 左侧整块转置，得梯度贡献 $-\big(\mathbf{X}^{-1}\mathbf{S}\mathbf{X}^{-1}\big)^\top = -\mathbf{X}^{-\top}\mathbf{S}^\top\mathbf{X}^{-\top}$！
   - **第二项**（Jacobi 对数行列式公式 23.6）：
     $$d\ln\det(\mathbf{X}) = \mathrm{tr}(\mathbf{X}^{-1}\,d\mathbf{X}) = \mathrm{tr}\big((\mathbf{X}^{-\top})^\top d\mathbf{X}\big)$$
     梯度贡献为 $+\mathbf{X}^{-\top}$！
   - **第三项**（记残差 $\mathbf{R} := \mathbf{A}\mathbf{X}-\mathbf{I}_n$，故 $d\mathbf{R} = \mathbf{A}\,d\mathbf{X}$）：
     $$d\!\left(\frac{1}{2}\mathrm{tr}(\mathbf{R}^\top\mathbf{R})\right) = \frac{1}{2}\mathrm{tr}\big((d\mathbf{R})^\top\mathbf{R} + \mathbf{R}^\top d\mathbf{R}\big) = \mathrm{tr}(\mathbf{R}^\top d\mathbf{R}) = \mathrm{tr}\big(\mathbf{R}^\top\mathbf{A}\,d\mathbf{X}\big) = \mathrm{tr}\big((\mathbf{A}^\top\mathbf{R})^\top d\mathbf{X}\big)$$
     梯度贡献为 $+\mathbf{A}^\top(\mathbf{A}\mathbf{X}-\mathbf{I}_n)$！
   - **合并三项并调用第一识别定理（23.1）**：
     $$\frac{\partial f}{\partial\mathbf{X}} \;=\; -\mathbf{X}^{-\top}\mathbf{S}^\top\mathbf{X}^{-\top} + \mathbf{X}^{-\top} + \mathbf{A}^\top(\mathbf{A}\mathbf{X} - \mathbf{I}_n)$$
     （当 $\mathbf{S}$ 与 $\mathbf{X}$ 均对称时，前两项自动简化为 $-\mathbf{X}^{-1}\mathbf{S}\mathbf{X}^{-1} + \mathbf{X}^{-1}$！）
2. **秒解驻点 $\mathbf{X}^*$**：
   由上述前两项，对 $\mathbf{X}\in\mathbb{S}_{++}^n$ 令自由梯度为零：
   $$\frac{\partial g}{\partial\mathbf{X}} = -\mathbf{X}^{-1}\mathbf{S}\mathbf{X}^{-1} + \mathbf{X}^{-1} = \mathbf{O} \;\xrightarrow{\;\text{左右同乘 }\mathbf{X}\;}\; -\mathbf{S} + \mathbf{X} = \mathbf{O} \;\implies\; \mathbf{X}^* = \mathbf{S}$$
   （若改用对称约束视角 B，由于 $\mathbf{G}=\mathbf{O}\iff 2\mathbf{G}-\mathrm{diag}(\mathbf{G})=\mathbf{O}$，驻点方程解出**完全相同的唯一解 $\mathbf{X}^*=\mathbf{S}$**！）$\blacksquare$

---

### 例题 23.2（复合矩阵泛函的无下标反向剥洋葱推导）
设 $\mathbf{W}\in\mathbb{R}^{m\times d},\; \mathbf{V}\in\mathbb{R}^{k\times m}$ 为矩阵变量，$\mathbf{X}\in\mathbb{R}^{d\times N},\; \mathbf{Y}\in\mathbb{R}^{k\times N}$ 为常数矩阵，$\sigma:\mathbb{R}\to\mathbb{R}$ 为光滑标量函数逐元素作用。定义纯数学复合泛函：
$$L(\mathbf{W}, \mathbf{V}) \;=\; \frac{1}{2}\big\|\mathbf{V}\,\sigma(\mathbf{W}\mathbf{X}) - \mathbf{Y}\big\|_F^2$$
用系统微分法一气呵成求出 $\dfrac{\partial L}{\partial\mathbf{V}}$ 与 $\dfrac{\partial L}{\partial\mathbf{W}}$，并写出每层节点的反向 VJP 伴随回传链条。

**【分步手推解答】**
先按计算图顺序命名中间矩阵节点，让每一步清清爽爽：
$$\mathbf{Z} := \mathbf{W}\mathbf{X} \in \mathbb{R}^{m\times N}, \qquad \mathbf{H} := \sigma(\mathbf{Z}) \in \mathbb{R}^{m\times N}, \qquad \mathbf{R} := \mathbf{V}\mathbf{H} - \mathbf{Y} \in \mathbb{R}^{k\times N}, \qquad L = \frac{1}{2}\mathrm{tr}(\mathbf{R}^\top\mathbf{R})$$
现在开始**从最外层往里剥洋葱**（每一步只用一条黄金法则！）：
1. **剥第 1 层（$L \to \mathbf{R}$）**：
   $$dL = \mathrm{tr}\big(\underbrace{\mathbf{R}^\top}_{\bar{\mathbf{R}}^\top} d\mathbf{R}\big) \qquad\text{（记 }\bar{\mathbf{R}} := \frac{\partial L}{\partial\mathbf{R}} = \mathbf{R}\text{）}$$
2. **剥第 2 层（$\mathbf{R}=\mathbf{V}\mathbf{H}-\mathbf{Y} \to \mathbf{V}, \mathbf{H}$）**：由乘法法则 $d\mathbf{R} = (d\mathbf{V})\mathbf{H} + \mathbf{V}(d\mathbf{H})$，代入并用迹循环移位：
   $$\begin{aligned}
   dL &= \mathrm{tr}\big(\bar{\mathbf{R}}^\top (d\mathbf{V})\mathbf{H}\big) + \mathrm{tr}\big(\bar{\mathbf{R}}^\top \mathbf{V}\,d\mathbf{H}\big) \\
   &= \mathrm{tr}\big((\mathbf{H}\bar{\mathbf{R}}^\top)\,d\mathbf{V}\big) + \mathrm{tr}\big((\mathbf{V}^\top\bar{\mathbf{R}})^\top d\mathbf{H}\big) \\
   &= \mathrm{tr}\big(\underbrace{(\bar{\mathbf{R}}\mathbf{H}^\top)^\top}_{\bar{\mathbf{V}}^\top} d\mathbf{V}\big) + \mathrm{tr}\big(\underbrace{(\mathbf{V}^\top\bar{\mathbf{R}})^\top}_{\bar{\mathbf{H}}^\top} d\mathbf{H}\big)
   \end{aligned}$$
   第一把果实瞬间落袋：**$\dfrac{\partial L}{\partial\mathbf{V}} = \bar{\mathbf{V}} = \mathbf{R}\mathbf{H}^\top \in \mathbb{R}^{k\times m}$**，同时获得下游传来的伴随矩阵 $\bar{\mathbf{H}} = \mathbf{V}^\top\bar{\mathbf{R}} \in \mathbb{R}^{m\times N}$！
3. **剥第 3 层（$\mathbf{H}=\sigma(\mathbf{Z}) \to \mathbf{Z}$）**：由逐元素法则（23.8）$d\mathbf{H} = \sigma'(\mathbf{Z})\odot d\mathbf{Z}$ 与迹-Hadamard 互换恒等式（23.2）：
   $$\mathrm{tr}\big(\bar{\mathbf{H}}^\top (\sigma'(\mathbf{Z})\odot d\mathbf{Z})\big) \;=\; \mathrm{tr}\Big(\underbrace{\big(\bar{\mathbf{H}}\odot\sigma'(\mathbf{Z})\big)^\top}_{\bar{\mathbf{Z}}^\top} d\mathbf{Z}\Big)$$
   立刻得到伴随矩阵 $\bar{\mathbf{Z}} = \bar{\mathbf{H}}\odot\sigma'(\mathbf{Z}) \in \mathbb{R}^{m\times N}$！
4. **剥第 4 层（$\mathbf{Z}=\mathbf{W}\mathbf{X} \to \mathbf{W}$）**：由 $d\mathbf{Z} = (d\mathbf{W})\mathbf{X}$ 与迹循环移位：
   $$\mathrm{tr}\big(\bar{\mathbf{Z}}^\top(d\mathbf{W})\mathbf{X}\big) = \mathrm{tr}\big(\mathbf{X}\bar{\mathbf{Z}}^\top d\mathbf{W}\big) = \mathrm{tr}\big((\bar{\mathbf{Z}}\mathbf{X}^\top)^\top d\mathbf{W}\big)$$
   第二把果实同样精确落袋：
   $$\frac{\partial L}{\partial\mathbf{W}} \;=\; \bar{\mathbf{W}} \;=\; \bar{\mathbf{Z}}\mathbf{X}^\top \;=\; \Big(\big(\mathbf{V}^\top(\mathbf{V}\sigma(\mathbf{WX})-\mathbf{Y})\big)\odot\sigma'(\mathbf{WX})\Big)\mathbf{X}^\top \in \mathbb{R}^{m\times d}$$
全过程**零下标、零维数错位、自动保形状**，每一步都与计算图反向 VJP 回传丝毫不差！$\blacksquare$

---

### 例题 23.3（二阶微分深度解剖：$-\ln\det(\mathbf{X})$ 的真实海森与凸性边界！）
考察实数域上的对数障碍函数 $f(\mathbf{X}) := -\ln\det(\mathbf{X})$（在 $\det\mathbf{X}>0$ 处定义）：
1. 由一阶微分 $df = -\mathrm{tr}(\mathbf{X}^{-1}d\mathbf{X})$ 出发，再求一次微分得到精确二阶微分 $d^2 f(\mathbf{X}; d\mathbf{X})$；
2. 借助式（23.13）求出在**一般无约束可逆矩阵空间 $GL(n,\mathbb{R})$** 上关于 $\mathbf{x}=\mathrm{vec}(\mathbf{X})$ 的精确 $n^2\times n^2$ 海森矩阵 $\mathbf{H}_{\text{gen}}(\mathbf{X})$，并证明即使在正定阵 $\mathbf{X}\in\mathbb{S}_{++}^n$ 处，$\mathbf{H}_{\text{gen}}(\mathbf{X})$ 也是**不定的**（沿任何非零反对称扰动 $\mathbf{H}^\top=-\mathbf{H}$ 严格取负！），因此 $-\ln\det(\mathbf{X})$ 在 $GL(n)$ 上**绝非凸函数**；
3. 当把定义域限制在**对称正定锥 $\mathbb{S}_{++}^n$**（所有切方向增量满足对称条件 $d\mathbf{X}=(d\mathbf{X})^\top\in\mathbb{S}^n$）时，证明二阶微分恒满足 $d^2 f(\mathbf{X}; d\mathbf{X}) = \|\mathbf{X}^{-1/2}(d\mathbf{X})\mathbf{X}^{-1/2}\|_F^2 > 0$（对一切 $d\mathbf{X}\in\mathbb{S}^n\setminus\{\mathbf{O}\}$），且二次型矩阵坍缩为严格正定的 $\mathbf{X}^{-1}\otimes\mathbf{X}^{-1}$，从而彻底严证 **$-\ln\det(\mathbf{X})$ 在正定锥 $\mathbb{S}_{++}^n$ 上严格凸！**

**【分步手推解答】**
1. **求精确二阶微分 $d^2 f$**：
   牢记第二次求微分时 $d\mathbf{X}$ 视为常数（$d(d\mathbf{X})=\mathbf{O}$）。对 $df = -\mathrm{tr}(\mathbf{X}^{-1}d\mathbf{X})$ 两边取 $d$，应用迹法则与逆矩阵微分法则（23.4）：
   $$d^2 f \;=\; -\mathrm{tr}\big(d(\mathbf{X}^{-1})\,d\mathbf{X}\big) \;=\; -\mathrm{tr}\big(-\mathbf{X}^{-1}(d\mathbf{X})\mathbf{X}^{-1}(d\mathbf{X})\big) \;=\; \mathrm{tr}\big(\mathbf{X}^{-1}(d\mathbf{X})\mathbf{X}^{-1}(d\mathbf{X})\big)$$
2. **揭示无约束空间 $GL(n)$ 上的真实海森矩阵与非凸反例**：
   对比公式（23.13）（取 $\mathbf{A}=\mathbf{X}^{-1},\; \mathbf{B}=\mathbf{X}^{-1}$），立刻把 $d^2 f$ 写成精确的 $\mathrm{vec}$ 二次型：
   $$d^2 f \;=\; \mathrm{vec}(d\mathbf{X})^\top\,\mathbf{K}_{n,n}\big(\mathbf{X}^{-\top}\otimes\mathbf{X}^{-1}\big)\,\mathrm{vec}(d\mathbf{X})$$
   检验对称性（利用 $\mathbf{K}_{n,n}^\top=\mathbf{K}_{n,n}$ 与交换律 $\mathbf{K}_{n,n}(\mathbf{P}\otimes\mathbf{Q})=(\mathbf{Q}\otimes\mathbf{P})\mathbf{K}_{n,n}$）：
   $$\big[\mathbf{K}_{n,n}(\mathbf{X}^{-\top}\otimes\mathbf{X}^{-1})\big]^\top = (\mathbf{X}^{-1}\otimes\mathbf{X}^{-\top})\mathbf{K}_{n,n} = \mathbf{K}_{n,n}(\mathbf{X}^{-\top}\otimes\mathbf{X}^{-1})$$
   它天然已经严格对称！由第二识别定理（23.11），无约束精确海森矩阵就是：
   $$\mathbf{H}_{\text{gen}}(\mathbf{X}) \;=\; \mathbf{K}_{n,n}\big(\mathbf{X}^{-\top}\otimes\mathbf{X}^{-1}\big) \in \mathbb{S}^{n^2}$$
   现在固定任意 $\mathbf{X}\in\mathbb{S}_{++}^n$，任取一个非零**反对称**扰动 $\mathbf{H}\in\mathcal{A}^n$（$\mathbf{H}^\top = -\mathbf{H}\neq\mathbf{O}$）。代入二阶微分并利用 $\mathbf{X}^{-1}=\mathbf{X}^{-1/2}\mathbf{X}^{-1/2}$ 与迹循环移位：
   $$\begin{aligned}
   d^2 f(\mathbf{X}; \mathbf{H}) &= \mathrm{tr}(\mathbf{X}^{-1}\mathbf{H}\mathbf{X}^{-1}\mathbf{H}) = -\mathrm{tr}(\mathbf{X}^{-1}\mathbf{H}\mathbf{X}^{-1}\mathbf{H}^\top) \\
   &= -\mathrm{tr}\Big(\big(\mathbf{X}^{-1/2}\mathbf{H}\mathbf{X}^{-1/2}\big)\big(\mathbf{X}^{-1/2}\mathbf{H}\mathbf{X}^{-1/2}\big)^\top\Big) = -\big\|\mathbf{X}^{-1/2}\mathbf{H}\mathbf{X}^{-1/2}\big\|_F^2 \;<\; 0
   \end{aligned}$$
   （例如取 $\mathbf{X}=\mathbf{I}_2,\; \mathbf{H}=\begin{bmatrix}0&-1\\1&0\end{bmatrix}$，$\det(\mathbf{I}_2+t\mathbf{H}) = 1+t^2 \implies -\ln(1+t^2)$ 在 $t=0$ 处二阶导为 $-2 < 0$，是个向下凹的峰！）故在一般方阵空间 $GL(n)$ 上 $-\ln\det(\mathbf{X})$ **绝非凸函数**！
3. **限制在对称正定锥 $\mathbb{S}_{++}^n$ 上秒证严格凸！**：
   在对称正定锥内任意移动，切增量必然满足**对称性** $d\mathbf{X} = (d\mathbf{X})^\top \in \mathbb{S}^n$！于是：
   - **从矩阵迹直接证明**：记对称阵 $\mathbf{M} := \mathbf{X}^{-1/2}(d\mathbf{X})\mathbf{X}^{-1/2} = \mathbf{M}^\top$，则只要 $d\mathbf{X}\neq\mathbf{O}$ 必有 $\mathbf{M}\neq\mathbf{O}$，故
     $$d^2 f(\mathbf{X}; d\mathbf{X}) = \mathrm{tr}\big(\mathbf{X}^{-1/2}(d\mathbf{X})\mathbf{X}^{-1/2}\cdot\mathbf{X}^{-1/2}(d\mathbf{X})\mathbf{X}^{-1/2}\big) = \mathrm{tr}(\mathbf{M}^\top\mathbf{M}) = \|\mathbf{M}\|_F^2 > 0$$
   - **从 Kronecker 矩阵视角**：因为 $d\mathbf{X}$ 对称，交换矩阵作用在它身上变成恒等映射 $\mathbf{K}_{n,n}\,\mathrm{vec}(d\mathbf{X}) = \mathrm{vec}((d\mathbf{X})^\top) = \mathrm{vec}(d\mathbf{X})$！于是二次型无缝坍缩为
     $$d^2 f = \mathrm{vec}(d\mathbf{X})^\top\big(\mathbf{X}^{-1}\otimes\mathbf{X}^{-1}\big)\mathrm{vec}(d\mathbf{X}) > 0$$
     其中 $\mathbf{X}^{-1}\otimes\mathbf{X}^{-1}$ 的全部特征值正是 $\lambda_i^{-1}\lambda_j^{-1} > 0$（第 18 章 Kronecker 谱定理！），彻底严证 $-\ln\det(\mathbf{X})$ 在 $\mathbb{S}_{++}^n$ 上严格凸！$\blacksquare$

---

## 6. Python 可视化与数值/符号验证（Code & Visualization）

在 `mathexpert` 环境中实跑配套脚本 [`scripts/ch23_matrix_calculus_differential_method.py`](../scripts/ch23_matrix_calculus_differential_method.py)，通过 SymPy 与 NumPy 全量核验：
- 自由方阵 vs 对称约束 $\ln\det(\mathbf{X})$ 求导陷阱（SymPy 差全零）；
- 矩阵对矩阵雅可比 $\frac{\partial\,\mathrm{vec}(\mathbf{X}^{-1})}{\partial\,\mathrm{vec}(\mathbf{X})} = -(\mathbf{X}^{-\top}\otimes\mathbf{X}^{-1})$ 与交换矩阵 $\mathbf{K}_{2,3}$（精确零误差）；
- 例题 23.1（复步微分最大误差 `3.55e-15`）、例题 23.2（反向 VJP 误差 `1.76e-09` & `2.81e-09`）；
- 例题 23.3 无约束海森 $\mathbf{K}_{3,3}(\mathbf{X}^{-1}\otimes\mathbf{X}^{-1})$（数值差分误差 `1.06e-10`，含 3 个反对称负特征值 `[-0.3967, 0.5785]`）vs 对称锥海森 $\mathbf{X}^{-1}\otimes\mathbf{X}^{-1}$（全正谱 `[0.0997, 0.5785]`）！

生成两幅高清配图如下：

![例题 23.1 矩阵梯度数值检验（前向/中心/复步微分）与计算图前向 JVP vs 反向 VJP 复杂度对比](../assets/ch23_finite_diff_vs_complex_step.png)

> **图 1 解读**：
> - **左图**：在例题 23.1 的 $4\times 4$ 综合矩阵函数上，随着扰动步长 $h$ 从 $10^{-1}$ 缩小至 $10^{-15}$，前向差分（红）按 $O(h)$ 下降至 $h\approx 10^{-7}$ 后受减法灾难性抵消反弹，最佳精度卡在 $\sim 10^{-7}$；中心差分（蓝）按 $O(h^2)$ 俯冲至 $h\approx 10^{-4}$ 触底 $\sim 10^{-10}$ 后同样反弹；而**复步微分（绿）**完全无减法抵消，一路笔直沿 $O(h^2)$ 冲到底部双精度极限 $\sim 3.5\times 10^{-15}$ 并纹丝不动！
> - **右图**：直观对比复合映射计算图求完整雅可比的计算开销。前向模式（JVP，红线）随输入维数 $n$ 线性飙升；反向模式（VJP，蓝线 $m=1$、紫虚线 $m=10$）完全不受输入维数 $n$ 影响，仅正比于输出维数 $m$！以 $n\approx m$ 为分水岭（橙点），多输入单输出场景下（如 $n=10^4, m=1$），反向模式比前向模式快逾 $6000$ 倍！

![例题 23.2 复合泛函计算图前向与反向伴随流及例题 23.3 对称锥海森矩阵结构热力图](../assets/ch23_dag_forward_reverse_and_hessian.png)

> **图 2 解读**：
> - **左图**：把例题 23.2 的复合矩阵泛函 $L(\mathbf{W},\mathbf{V}) = \frac{1}{2}\|\mathbf{V}\sigma(\mathbf{WX})-\mathbf{Y}\|_F^2$ 完整绘制为纯数学有向无环图（DAG）。蓝实线为前向求值流，红虚线为反向 VJP 伴随回传流，下方的四张红色伴随公式卡片与我们在例题 23.2 中用矩阵微分法一步步“剥洋葱”写出的结果一字不差完全等价！
> - **右图**：展示例题 23.3 中 $3\times 3$ 正定阵 $\mathbf{X}$ 处 $-\ln\det(\mathbf{X})$ 在对称锥上的 $9\times 9$ 海森矩阵 $\mathbf{X}^{-1}\otimes\mathbf{X}^{-1}$。黑色粗网格清晰标出 Kronecker 积的 $3\times 3$ 自相似块结构，最小特征值 $\lambda_{\min}=0.100 > 0$（全严格正），直观展现其严格凸性！

完整可独立运行代码（与 [`scripts/ch23_matrix_calculus_differential_method.py`](../scripts/ch23_matrix_calculus_differential_method.py) 完全同步）：

```python
"""
第 23 章配套脚本：矩阵微积分系统微分法（Magnus-Neudecker 框架）、
SymPy 精确符号核验（逆矩阵/对数行列式/对称约束陷阱/vec 雅可比与交换矩阵）、
前向差分 vs 中心差分 vs 复步微分（Complex-Step）数值梯度检验，以及
计算图前向（JVP）/反向（VJP）伴随回传与 -ln det(X) 海森矩阵可视化。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import sympy as sp

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
RNG_SEED = 23
STEP_H_GRID = np.logspace(-15, -1, 55)
COMPLEXITY_DIM_GRID = np.logspace(0, 4, 80)
# ==============================================================================


def vec_col(M: np.ndarray) -> np.ndarray:
    """按列拉直矩阵为 1D 向量（Fortran 列优先顺序，严格匹配第 18 章 vec 定义）。"""
    return M.reshape(-1, order="F")


def commutation_matrix(m: int, n: int) -> np.ndarray:
    """构造交换矩阵 K_{m,n} ∈ R^{mn × mn}，满足 K_{m,n} vec(X) = vec(X^T)（X ∈ R^{m×n}）。"""
    K = np.zeros((m * n, m * n), dtype=float)
    for i in range(m):
        for j in range(n):
            K[i * n + j, j * m + i] = 1.0
    return K


def run_symbolic_and_numeric_verifications() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """用 SymPy 与 NumPy 全量核验第 23 章全部核心法则、陷阱、例题与练习题。"""
    print("=" * 88)
    print("第 23 章矩阵微积分系统微分法：SymPy 精确符号 + NumPy 数值双重验证")
    print("=" * 88)

    # 1. SymPy 2×2 自由矩阵 vs 对称约束矩阵对 ln det(X) 的精确符号核验
    x11, x12, x21, x22 = sp.symbols("x11 x12 x21 x22", real=True)
    X_gen = sp.Matrix([[x11, x12], [x21, x22]])
    f_logdet_gen = sp.log(X_gen.det())
    grad_logdet_gen = sp.Matrix([[sp.diff(f_logdet_gen, x11), sp.diff(f_logdet_gen, x12)],
                                 [sp.diff(f_logdet_gen, x21), sp.diff(f_logdet_gen, x22)]])
    X_sym = sp.Matrix([[x11, x12], [x12, x22]])
    f_logdet_sym = sp.log(X_sym.det())
    grad_sym_raw = sp.Matrix([[sp.diff(f_logdet_sym, x11), sp.diff(f_logdet_sym, x12)],
                              [sp.diff(f_logdet_sym, x12), sp.diff(f_logdet_sym, x22)]])
    X_sym_inv = X_sym.inv()
    expected_sym = 2 * X_sym_inv - sp.diag(X_sym_inv[0, 0], X_sym_inv[1, 1])
    print("[1] SymPy 精确校验 ln det(X) 求导与对称约束陷阱:")
    print(f"    自由方阵差 = {sp.simplify(grad_logdet_gen - X_gen.inv().T).tolist()}")
    print(f"    对称约束差 = {sp.simplify(grad_sym_raw - expected_sym).tolist()}")

    # 2. SymPy 校验 ∂vec(X^{-1})/∂vec(X) == -(X^{-T} ⊗ X^{-1})（式 23.10）与交换矩阵
    X_inv_vec = sp.Matrix([X_gen.inv()[0, 0], X_gen.inv()[1, 0], X_gen.inv()[0, 1], X_gen.inv()[1, 1]])
    X_vec = sp.Matrix([x11, x21, x12, x22])
    diff_vec_inv = sp.simplify(X_inv_vec.jacobian(X_vec) + sp.kronecker_product(X_gen.inv().T, X_gen.inv()))
    rng = np.random.default_rng(RNG_SEED)
    M_test = rng.standard_normal((2, 3))
    print(f"\n[2] ∂vec(X^(-1))/∂vec(X) 符号差 = {diff_vec_inv.tolist()}, "
          f"交换矩阵误差 = {np.max(np.abs(commutation_matrix(2, 3) @ vec_col(M_test) - vec_col(M_test.T))):.2e}")

    # 3. 例题 23.1：f(X) = tr(S X^{-1}) + ln det(X) + 1/2 ||A X - I||_F^2 复步微分核验
    n = 4
    B1, B2 = rng.standard_normal((n, n)), rng.standard_normal((n, n))
    S, X_ex1 = B1.T @ B1 + 1.5 * np.eye(n), B2.T @ B2 + 1.2 * np.eye(n)
    A_ex1 = rng.standard_normal((n, n)) * 0.6

    def f_ex1(X_mat: np.ndarray) -> complex | float:
        R = A_ex1 @ X_mat - np.eye(n)
        return np.trace(S @ np.linalg.inv(X_mat)) + np.log(np.linalg.det(X_mat)) + 0.5 * np.sum(R * R)

    X_inv_ex1 = np.linalg.inv(X_ex1)
    grad_ex1_exact = -X_inv_ex1.T @ S.T @ X_inv_ex1.T + X_inv_ex1.T + A_ex1.T @ (A_ex1 @ X_ex1 - np.eye(n))
    h_cs = 1e-12
    grad_ex1_cs = np.zeros_like(X_ex1)
    for i in range(n):
        for j in range(n):
            E_ij = np.zeros((n, n), dtype=complex); E_ij[i, j] = 1j * h_cs
            grad_ex1_cs[i, j] = np.imag(f_ex1(X_ex1 + E_ij)) / h_cs
    print(f"\n[3] 例题 23.1 解析梯度 vs 复步微分（h=1e-12）最大绝对误差 = {np.max(np.abs(grad_ex1_cs - grad_ex1_exact)):.3e}")

    # 4. 例题 23.2：复合泛函 L(W, V) = 1/2 ||V tanh(WX) - Y||_F^2 反向 VJP 核验
    k, m, d, N = 3, 5, 4, 6
    W, V = rng.standard_normal((m, d)) * 0.5, rng.standard_normal((k, m)) * 0.5
    X_in, Y_tgt = rng.standard_normal((d, N)), rng.standard_normal((k, N))
    L_ex2 = lambda Wm, Vm: 0.5 * float(np.sum((Vm @ np.tanh(Wm @ X_in) - Y_tgt)**2))

    H = np.tanh(W @ X_in)
    R = V @ H - Y_tgt
    dL_dV = R @ H.T
    dL_dW = ((V.T @ R) * (1.0 - H**2)) @ X_in.T
    h_cd = 1e-6
    dL_dW_num = np.array([[(L_ex2(W + h_cd * np.eye(m, d, j - i), V) if False else 0.0) for j in range(d)] for i in range(m)])
    for i in range(m):
        for j in range(d):
            dW = np.zeros_like(W); dW[i, j] = h_cd
            dL_dW_num[i, j] = (L_ex2(W + dW, V) - L_ex2(W - dW, V)) / (2.0 * h_cd)
    dL_dV_num = np.zeros_like(V)
    for i in range(k):
        for j in range(m):
            dV = np.zeros_like(V); dV[i, j] = h_cd
            dL_dV_num[i, j] = (L_ex2(W, V + dV) - L_ex2(W, V - dV)) / (2.0 * h_cd)
    print(f"\n[4] 例题 23.2 反向 VJP 误差: ∂L/∂V = {np.max(np.abs(dL_dV - dL_dV_num)):.3e}, "
          f"∂L/∂W = {np.max(np.abs(dL_dW - dL_dW_num)):.3e}")

    # 5. 例题 23.3：无约束海森 K_{3,3}(X^{-1}⊗X^{-1}) vs 对称锥海森 X^{-1}⊗X^{-1}
    X_ex3 = np.array([[2.4, -0.7, 0.3], [-0.7, 1.9, -0.5], [0.3, -0.5, 2.1]], dtype=float)
    X3_inv = np.linalg.inv(X_ex3)
    H_spd_sym = np.kron(X3_inv, X3_inv)
    H_gen_exact = commutation_matrix(3, 3) @ H_spd_sym
    h_hess = 1e-6
    H_num = np.zeros((9, 9))
    for col in range(9):
        e_vec = np.zeros(9); e_vec[col] = h_hess
        E_mat = e_vec.reshape((3, 3), order="F")
        H_num[:, col] = (vec_col(-np.linalg.inv(X_ex3 + E_mat).T) - vec_col(-np.linalg.inv(X_ex3 - E_mat).T)) / (2.0 * h_hess)
    eig_gen, eig_sym = np.linalg.eigvalsh(H_gen_exact), np.linalg.eigvalsh(H_spd_sym)
    print(f"\n[5] 例题 23.3 无约束海森差分误差 = {np.max(np.abs(H_gen_exact - H_num)):.3e}")
    print(f"    无约束谱 = [{eig_gen.min():.4f}, {eig_gen.max():.4f}]（不定），对称锥谱 = [{eig_sym.min():.4f}, {eig_sym.max():.4f}]（严格正定！）")
    print("=" * 88)
    return S, X_ex1, A_ex1, X_ex3


def plot_diff_methods_and_ad_cost(S: np.ndarray, X_ex1: np.ndarray, A_ex1: np.ndarray) -> None:
    """生成图 1：前向/中心/复步微分步长误差 V 形图 + 计算图前向 JVP vs 反向 VJP 复杂度对比图。"""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.5))
    n = X_ex1.shape[0]
    X_inv = np.linalg.inv(X_ex1)
    grad_exact = -X_inv.T @ S.T @ X_inv.T + X_inv.T + A_ex1.T @ (A_ex1 @ X_ex1 - np.eye(n))
    f_eval = lambda M: np.trace(S @ np.linalg.inv(M)) + np.log(np.linalg.det(M)) + 0.5 * np.sum((A_ex1 @ M - np.eye(n))**2)
    f0 = float(np.real(f_eval(X_ex1)))
    err_fwd, err_cen, err_cs = [], [], []

    for h in STEP_H_GRID:
        g_f, g_c, g_s = np.zeros((n, n)), np.zeros((n, n)), np.zeros((n, n))
        for i in range(n):
            for j in range(n):
                E = np.zeros((n, n)); E[i, j] = h
                fp, fm = float(np.real(f_eval(X_ex1 + E))), float(np.real(f_eval(X_ex1 - E)))
                g_f[i, j], g_c[i, j] = (fp - f0) / h, (fp - fm) / (2.0 * h)
                g_s[i, j] = np.imag(f_eval(X_ex1 + 1j * E)) / h
        err_fwd.append(np.max(np.abs(g_f - grad_exact)))
        err_cen.append(np.max(np.abs(g_c - grad_exact)))
        err_cs.append(max(np.max(np.abs(g_s - grad_exact)), 1.2e-16))

    ax1.loglog(STEP_H_GRID, err_fwd, color=PALETTE["red"], marker="o", ms=3.8, lw=2.1,
               label=r"前向差分 $\frac{f(\mathbf{X}+h\mathbf{E})-f(\mathbf{X})}{h}$（最佳 $\sim 10^{-7}$）")
    ax1.loglog(STEP_H_GRID, err_cen, color=PALETTE["blue"], marker="s", ms=3.8, lw=2.1,
               label=r"中心差分 $\frac{f(\mathbf{X}+h\mathbf{E})-f(\mathbf{X}-h\mathbf{E})}{2h}$（最佳 $\sim 10^{-10}$）")
    ax1.loglog(STEP_H_GRID, err_cs, color=PALETTE["green"], marker="^", ms=4.2, lw=2.3,
               label=r"复步微分 $\mathrm{Im}(f(\mathbf{X}+ih\mathbf{E}))/h$（无抵消，直达 $10^{-15}$！）")
    h_ref = np.array([1e-4, 1e-1])
    ax1.loglog(h_ref, 8.0 * h_ref, color=PALETTE["red"], ls=":", lw=1.4, alpha=0.8)
    ax1.loglog(h_ref, 12.0 * h_ref**2, color=PALETTE["blue"], ls=":", lw=1.4, alpha=0.8)
    ax1.text(2.2e-2, 1.4e0, "$O(h)$", color=PALETTE["red"], fontsize=9.0, fontweight="bold")
    ax1.text(2.5e-2, 1.2e-3, "$O(h^2)$", color=PALETTE["blue"], fontsize=9.0, fontweight="bold")
    ax1.axhline(np.finfo(float).eps, color=PALETTE["gray"], ls="--", lw=1.2, alpha=0.8)
    ax1.text(1.5e-15, 4.8e-16, r"双精度机器精度 $\epsilon_{\mathrm{mach}}\approx 2.2\times 10^{-16}$", color=PALETTE["gray"], fontsize=8.4)
    ax1.annotate("减法灾难性抵消\n主导误差反弹！", xy=(2e-11, 2e-3), xytext=(4e-10, 1.8e-1), color=PALETTE["dark"], fontsize=8.5,
                 arrowprops=dict(arrowstyle="->", color=PALETTE["dark"], lw=1.2),
                 bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor="#cccccc", alpha=0.94))
    ax1.set_ylim(5e-17, 1e2); ax1.set_xlabel("扰动步长 $h$（对数尺度）")
    ax1.set_ylabel(r"最大元素梯度误差 $\|\hat{\mathbf{G}} - \partial f/\partial\mathbf{X}\|_{\max}$")
    ax1.set_title("例题 23.1 矩阵梯度数值检验：有限差分 vs 复步微分", pad=10)
    ax1.legend(loc="lower left", bbox_to_anchor=(0.01, 0.14), fontsize=8.1, framealpha=0.95)
    ax1.grid(True, which="both", linestyle="--", alpha=0.45)

    dims = COMPLEXITY_DIM_GRID
    cost_fwd, cost_rev1, cost_rev10 = 2.0 * dims, np.full_like(dims, 3.0), np.full_like(dims, 30.0)
    ax2.loglog(dims, cost_fwd, color=PALETTE["red"], lw=2.5, label=r"前向微分（JVP）求全雅可比：成本 $\approx 2n \cdot C_{\mathrm{fwd}}$")
    ax2.loglog(dims, cost_rev1, color=PALETTE["blue"], lw=2.6, label=r"反向微分（VJP，$m=1$ 标量输出）：成本 $\approx 3 \cdot C_{\mathrm{fwd}}$（与 $n$ 无关！）")
    ax2.loglog(dims, cost_rev10, color=PALETTE["purple"], ls="--", lw=2.2, label=r"反向微分（VJP，$m=10$ 向量输出）：成本 $\approx 3m \cdot C_{\mathrm{fwd}}$")
    ax2.fill_between(dims, cost_rev1, cost_fwd, where=(cost_fwd > cost_rev1), color=PALETTE["blue"], alpha=0.08)
    ax2.scatter([15.0], [30.0], color=PALETTE["orange"], s=65, zorder=6)
    ax2.annotate("盈亏分水岭：$n \\approx m$\n左区选前向（$n \\ll m$）\n右区选反向（$n \\gg m$）",
                 xy=(15.0, 30.0), xytext=(45.0, 5.5), fontsize=8.7, color=PALETTE["dark"],
                 bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#cccccc", alpha=0.95),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.5), zorder=7)
    ax2.annotate("当 $n=10^4, m=1$：\n反向比前向快 $6000\\times$+", xy=(1e4, 3.0), xytext=(5.5e2, 4.5e2),
                 fontsize=8.7, color=PALETTE["blue"], fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#b0c8e8", alpha=0.95),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.4), zorder=7)
    ax2.set_xlim(1, 1.2e4); ax2.set_ylim(1.0, 3.5e4)
    ax2.set_xlabel("输入变量总维度 $n$（对数尺度）")
    ax2.set_ylabel(r"完整雅可比 / 梯度计算开销（单位：单次前向求值 $C_{\mathrm{fwd}}$）")
    ax2.set_title("计算图微分的维度抉择：前向 JVP vs 反向 VJP 复杂度", pad=10)
    ax2.legend(loc="upper left", fontsize=8.1, framealpha=0.94)
    ax2.grid(True, which="both", linestyle="--", alpha=0.45)

    fig.tight_layout(w_pad=2.4)
    save_fig(fig, "ch23_finite_diff_vs_complex_step.png")
    plt.close(fig)


def plot_dag_and_hessian(X_ex3: np.ndarray) -> None:
    """生成图 2：例题 23.2 计算图前向/反向伴随流 + 例题 23.3 对称锥海森矩阵 X^{-1} ⊗ X^{-1} 热力图。"""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.4), gridspec_kw={"width_ratios": [1.22, 1.0]})
    ax1.set_xlim(0.0, 10.2); ax1.set_ylim(0.0, 6.2); ax1.axis("off")

    def draw_node(cx, cy, w, h, title, sub, face, edge):
        ax1.add_patch(FancyBboxPatch((cx - w / 2, cy - h / 2), w, h, boxstyle="round,pad=0.14",
                                     facecolor=face, edgecolor=edge, linewidth=1.8, zorder=4))
        ax1.text(cx, cy + 0.17, title, ha="center", va="center", fontsize=10.0, fontweight="bold", color=PALETTE["dark"], zorder=5)
        ax1.text(cx, cy - 0.22, sub, ha="center", va="center", fontsize=8.3, color="#444444", zorder=5)

    draw_node(1.0, 3.2, 1.35, 1.05, r"$\mathbf{W}$", r"$\mathbb{R}^{m\times d}$", "#e8f1fa", PALETTE["blue"])
    draw_node(3.15, 3.2, 1.55, 1.05, r"$\mathbf{Z}=\mathbf{WX}$", r"$\mathbb{R}^{m\times N}$", "#f4f6f8", "#555555")
    draw_node(5.45, 3.2, 1.65, 1.05, r"$\mathbf{H}=\sigma(\mathbf{Z})$", r"$\mathbb{R}^{m\times N}$", "#f4f6f8", "#555555")
    draw_node(7.75, 3.2, 1.65, 1.05, r"$\mathbf{R}=\mathbf{VH}-\mathbf{Y}$", r"$\mathbb{R}^{k\times N}$", "#f4f6f8", "#555555")
    draw_node(9.55, 3.2, 1.05, 1.05, r"$L$", r"$\frac{1}{2}\|\mathbf{R}\|_F^2$", "#fff3e6", PALETTE["orange"])
    draw_node(7.75, 5.25, 1.35, 0.95, r"$\mathbf{V}$", r"$\mathbb{R}^{k\times m}$", "#e8f1fa", PALETTE["blue"])

    for ps, pe in [((1.72, 3.38), (2.32, 3.38)), ((3.98, 3.38), (4.58, 3.38)),
                   ((6.33, 3.38), (6.88, 3.38)), ((8.63, 3.38), (8.98, 3.38)), ((7.58, 4.72), (7.58, 3.78))]:
        ax1.annotate("", xy=pe, xytext=ps, arrowprops=dict(arrowstyle="-|>,head_width=0.28,head_length=0.4", color=PALETTE["blue"], lw=2.0), zorder=3)
    for ps, pe in [((8.98, 2.98), (8.63, 2.98)), ((6.88, 2.98), (6.33, 2.98)),
                   ((4.58, 2.98), (3.98, 2.98)), ((2.32, 2.98), (1.72, 2.98)), ((7.92, 3.78), (7.92, 4.72))]:
        ax1.annotate("", xy=pe, xytext=ps, arrowprops=dict(arrowstyle="-|>,head_width=0.28,head_length=0.4", color=PALETTE["red"], lw=2.0, ls="--"), zorder=3)

    for lx, ly, txt in [(8.85, 1.55, r"$\bar{\mathbf{R}} = \mathbf{R}$"), (6.60, 1.55, r"$\bar{\mathbf{H}} = \mathbf{V}^\top\bar{\mathbf{R}}$"),
                        (4.30, 1.55, r"$\bar{\mathbf{Z}} = \bar{\mathbf{H}}\odot\sigma'(\mathbf{Z})$"), (1.80, 1.55, r"$\bar{\mathbf{W}} = \bar{\mathbf{Z}}\mathbf{X}^\top$"),
                        (9.08, 4.35, r"$\bar{\mathbf{V}}=\bar{\mathbf{R}}\mathbf{H}^\top$")]:
        ax1.text(lx, ly, txt, ha="center", va="center", fontsize=8.8, color=PALETTE["red"], fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.26", facecolor="#fff6f6", edgecolor="#f2b8b8", lw=1.1), zorder=6)

    ax1.text(0.35, 5.55, "蓝实线：前向求值流（保留中间状态 $\\mathbf{Z},\\mathbf{H},\\mathbf{R}$）", fontsize=8.8, color=PALETTE["blue"], fontweight="bold")
    ax1.text(0.35, 5.05, "红虚线：反向伴随回传流（$\\bar{\\mathbf{U}} := \\partial L/\\partial\\mathbf{U}$）", fontsize=8.8, color=PALETTE["red"], fontweight="bold")
    ax1.text(5.10, 0.45, r"矩阵微分法一步剥洋葱：$dL = \mathrm{tr}(\bar{\mathbf{R}}^\top d\mathbf{R}) = \mathrm{tr}(\bar{\mathbf{V}}^\top d\mathbf{V}) + \mathrm{tr}(\bar{\mathbf{W}}^\top d\mathbf{W})$",
             ha="center", va="center", fontsize=9.1, color=PALETTE["dark"], bbox=dict(boxstyle="round,pad=0.35", facecolor="#f8f9fa", edgecolor="#cccccc"))
    ax1.set_title("例题 23.2：复合矩阵泛函 DAG 的前向求值与反向 VJP 回传", pad=8)

    X3_inv = np.linalg.inv(X_ex3)
    H_exact = np.kron(X3_inv, X3_inv)
    eigs, vmax = np.linalg.eigvalsh(H_exact), np.max(np.abs(H_exact))
    im = ax2.imshow(H_exact, cmap="RdBu_r", vmin=-vmax, vmax=vmax, origin="upper")
    for split in [2.5, 5.5]:
        ax2.axhline(split, color="#222222", lw=1.6); ax2.axvline(split, color="#222222", lw=1.6)
    vec_ticks = [r"$x_{11}$", r"$x_{21}$", r"$x_{31}$", r"$x_{12}$", r"$x_{22}$", r"$x_{32}$", r"$x_{13}$", r"$x_{23}$", r"$x_{33}$"]
    ax2.set_xticks(range(9)); ax2.set_xticklabels(vec_ticks, fontsize=8.5)
    ax2.set_yticks(range(9)); ax2.set_yticklabels(vec_ticks, fontsize=8.5)
    fig.colorbar(im, ax=ax2, fraction=0.046, pad=0.04).set_label(r"海森元素 $(\mathbf{X}^{-1}\otimes\mathbf{X}^{-1})_{pq}$", fontsize=9.2)
    ax2.set_title(f"例题 23.3：对称锥上 $-\\ln\\det(\\mathbf{{X}})$ 的海森 $\\mathbf{{X}}^{{-1}}\\otimes\\mathbf{{X}}^{{-1}}$\n"
                  f"（限制 $d\\mathbf{{X}}=d\\mathbf{{X}}^\\top$ 严格正定：$\\lambda_{{\\min}}={eigs.min():.3f}>0$）", pad=10)
    ax2.set_xlabel(r"$\mathrm{vec}(\mathbf{X})$ 分量索引"); ax2.set_ylabel(r"$\mathrm{vec}(\mathbf{X})$ 分量索引")

    fig.tight_layout(w_pad=2.0)
    save_fig(fig, "ch23_dag_forward_reverse_and_hessian.png")
    plt.close(fig)


if __name__ == "__main__":
    apply_style()
    S_m, X1_m, A1_m, X3_m = run_symbolic_and_numeric_verifications()
    plot_diff_methods_and_ad_cost(S_m, X1_m, A1_m)
    plot_dag_and_hessian(X3_m)
```

---

## 7. 本章小结与分级刻意练习（Summary & Exercises）

### 核心脉络与记忆锚点
1. **布局防混铁律**：标量对向量/矩阵用**保形状分母布局**，向量对向量用**雅可比分子布局**；而**全微分式 $df = \mathrm{tr}(\mathbf{G}^\top d\mathbf{X})$ 彻底超越布局之争**，在全球所有文献中完全唯一！
2. **系统微分法三步通杀**：写全微分 $df$（善用 $d(\mathbf{X}^{-1})=-\mathbf{X}^{-1}(d\mathbf{X})\mathbf{X}^{-1}$ 与 $d\ln|\det\mathbf{X}|=\mathrm{tr}(\mathbf{X}^{-1}d\mathbf{X})$）$\to$ 用迹的循环不变性、转置不变性与 Hadamard 互换把 $d\mathbf{X}$ 孤立到最右端 $\to$ 直接读出保形状梯度 $\mathbf{G}$！
3. **两大高阶陷阱务必牢记**：其一，对称矩阵自由求导 $\mathbf{G}$（配合对称投影 $\frac{\mathbf{G}+\mathbf{G}^\top}{2}$）与强行消元对称求导 $\mathbf{G}+\mathbf{G}^\top-\mathrm{diag}(\mathbf{G})$ 含义不同；其二，二阶微分转 `vec` 海森时，**$\mathrm{tr}(\mathbf{A}\,d\mathbf{X}\,\mathbf{B}\,d\mathbf{X})$ 必带交换矩阵 $\mathbf{K}_{n,m}$**，这正是 $-\ln\det(\mathbf{X})$ 在 $GL(n)$ 上非凸、却在正定对称锥 $\mathbb{S}_{++}^n$ 上严格凸的根本原因！
4. **计算图微分 = 矩阵链式法则的括号顺序**：输入维数 $n\ll m$ 选前向 JVP（$O(n)$ 趟），输出维数 $m\ll n$（尤其是标量泛函 $m=1$）选反向 VJP（$O(m)$ 趟，与 $n$ 无关！）；所有手推矩阵梯度最终都可用**复步微分 $\mathrm{Im}(f(\mathbf{X}+ih\mathbf{E}_{ij}))/h$** 在 $10^{-15}$ 机器精度下零失误验收！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题

**练习 1（不可交换陷阱与对称矩阵求导辨析）**
1. 举一个具体的 $2\times 2$ 矩阵 $\mathbf{X}$ 与增量 $d\mathbf{X}$，验证 $d(\mathbf{X}^2) = (d\mathbf{X})\mathbf{X} + \mathbf{X}(d\mathbf{X}) \neq 2\mathbf{X}\,d\mathbf{X}$；并说明为什么 $f(\mathbf{X}) = \mathrm{tr}(\mathbf{X}^2)$ 的梯度却恰是 $\frac{\partial f}{\partial\mathbf{X}} = 2\mathbf{X}^\top$（而不是 $2\mathbf{X}$！）？
2. 对二次型 $f(\mathbf{X}) = \mathbf{a}^\top\mathbf{X}\mathbf{a}$（$\mathbf{a}\in\mathbb{R}^n$ 为常列向量），分别按“自由方阵求导（视角 A）”与“强行将 $\mathbf{X}$ 视作仅含上三角独立元的对称矩阵求导（视角 B）”求出 $\frac{\partial f}{\partial\mathbf{X}}$，并核验它们何时给出相同的微分 $df = \mathrm{tr}(\mathbf{G}^\top d\mathbf{X})$？

**练习 2（复步微分的适用边界与陷阱）**
考察标量函数 $f(x) = |x|^2$（实数域上即 $x^2$，导数为 $2x$）。如果在 Python 中粗心写成 `np.abs(x + 1j * h)**2` 再套用复步微分公式 $\mathrm{Im}(f(x+ih))/h$，会算出什么结果？为什么会惨败？正确的复解析写法是什么？

---

#### 🟡 计算与手推证明题

**练习 3（三大高频矩阵函数系统微分法精算）**
用系统微分法零跳步求出以下三个标量函数关于实矩阵 $\mathbf{X}$ 的保形状梯度 $\dfrac{\partial f}{\partial\mathbf{X}}$：
1. $f_1(\mathbf{X}) = \mathrm{tr}\big(\mathbf{X}^k\big)$（$\mathbf{X}\in\mathbb{R}^{n\times n},\; k\in\mathbb{N}_+$）；
2. $f_2(\mathbf{X}) = \ln\det\big(\mathbf{X}^\top\mathbf{A}\mathbf{X}\big)$（$\mathbf{X}\in\mathbb{R}^{m\times n}$ 列满秩，$\mathbf{A}\in\mathbb{S}_{++}^m$）；
3. $f_3(\mathbf{X}) = \det\big(\mathbf{A} + \mathbf{B}\mathbf{X}\mathbf{C}\big)$（设括号内矩阵可逆，$\mathbf{A}\in\mathbb{R}^{p\times p},\;\mathbf{B}\in\mathbb{R}^{p\times m},\;\mathbf{X}\in\mathbb{R}^{m\times n},\;\mathbf{C}\in\mathbb{R}^{n\times p}$）。

**练习 4（广义矩阵最小二乘与岭正则闭式解——无下标推导）**
设 $\mathbf{A}\in\mathbb{R}^{p\times m},\; \mathbf{B}\in\mathbb{R}^{n\times q},\; \mathbf{Y}\in\mathbb{R}^{p\times q}$ 且正则系数 $\lambda > 0$。定义泛函：
$$J(\mathbf{X}) \;=\; \frac{1}{2}\big\|\mathbf{A}\mathbf{X}\mathbf{B} - \mathbf{Y}\big\|_F^2 + \frac{\lambda}{2}\big\|\mathbf{X}\big\|_F^2 \qquad (\mathbf{X}\in\mathbb{R}^{m\times n})$$
1. 用系统微分法零跳步求出梯度 $\frac{\partial J}{\partial\mathbf{X}}$ 与二阶微分 $d^2 J(\mathbf{X}; d\mathbf{X})$；
2. 利用第 18 章 Roth 恒等式把驻点方程 $\frac{\partial J}{\partial\mathbf{X}} = \mathbf{O}$ 写成关于 $\mathrm{vec}(\mathbf{X})$ 的线性方程组，并证明其系数矩阵 $\big((\mathbf{B}\mathbf{B}^\top)\otimes(\mathbf{A}^\top\mathbf{A}) + \lambda\mathbf{I}_{mn}\big)$ 严格正定，因此存在唯一全局极小解！

**练习 5（对称阵简单特征值的精确微分——Hellmann-Feynman 公式！）**
设 $\mathbf{X} \in \mathbb{S}^n$ 为实对称矩阵，$\lambda(\mathbf{X})$ 是它的一个**单重（简单）特征值**，对应的单位特征向量为 $\mathbf{u}(\mathbf{X})$（满足 $\mathbf{X}\mathbf{u} = \lambda\mathbf{u}$ 与 $\mathbf{u}^\top\mathbf{u} = 1$，由隐函数定理在邻域内光滑）。
对恒等式 $\mathbf{X}\mathbf{u} = \lambda\mathbf{u}$ 两边取全微分再左乘 $\mathbf{u}^\top$，**3 行零跳步证明**：
$$d\lambda \;=\; \mathbf{u}^\top(d\mathbf{X})\mathbf{u} \;=\; \mathrm{tr}\big(\mathbf{u}\mathbf{u}^\top d\mathbf{X}\big) \;\implies\; \frac{\partial\lambda}{\partial\mathbf{X}} \;=\; \mathbf{u}\mathbf{u}^\top$$
（注：这是量子力学与随机矩阵理论中大名鼎鼎的 **Hellmann-Feynman 特征值微扰公式**！）

---

#### 🔵 Python 探索与验证题

**练习 6（用复步微分验证练习 3 & 练习 5，并实现迷你双数前向 JVP）**
复制并修改脚本 [`scripts/ch23_matrix_calculus_differential_method.py`](../scripts/ch23_matrix_calculus_differential_method.py)：
1. 对练习 3 的三个函数 $f_1, f_2, f_3$ 与练习 5 的对称阵最大特征值 $\lambda_{\max}(\mathbf{X})$ 编写数值验证代码（其中 $f_1, f_2, f_3$ 用复步微分检验至 $10^{-15}$，$\lambda_{\max}(\mathbf{X})$ 用中心差分检验其梯度精确等于 $\mathbf{u}_{\max}\mathbf{u}_{\max}^\top$！）；
2. 用不到 20 行 Python 写一个**双数（Dual Number，$a + b\varepsilon,\; \varepsilon^2=0$）**类，亲手实现纯数学的前向模式微分（JVP），并用它在任意复合初等函数上对比与中心差分、复步微分的精度与速度！

---

<details>
<summary>查看分步参考解答（严禁跳步）</summary>

#### 练习 1 解答
1. **不可交换反例与 $\mathrm{tr}(\mathbf{X}^2)$ 的转置陷阱**：
   - 取 $\mathbf{X}=\begin{bmatrix}1&1\\0&0\end{bmatrix},\; d\mathbf{X}=\begin{bmatrix}0&0\\1&0\end{bmatrix}$，直接相乘：
     $$(d\mathbf{X})\mathbf{X} + \mathbf{X}(d\mathbf{X}) = \begin{bmatrix}0&0\\1&1\end{bmatrix} + \begin{bmatrix}1&0\\0&0\end{bmatrix} = \begin{bmatrix}1&0\\1&1\end{bmatrix} \;\neq\; 2\mathbf{X}\,d\mathbf{X} = \begin{bmatrix}2&0\\0&0\end{bmatrix}$$
   - 对 $f(\mathbf{X}) = \mathrm{tr}(\mathbf{X}^2)$，利用迹的线性与循环不变性：
     $$df = \mathrm{tr}\big((d\mathbf{X})\mathbf{X} + \mathbf{X}(d\mathbf{X})\big) = \mathrm{tr}(\mathbf{X}\,d\mathbf{X}) + \mathrm{tr}(\mathbf{X}\,d\mathbf{X}) = 2\,\mathrm{tr}(\mathbf{X}\,d\mathbf{X}) = \mathrm{tr}\big((2\mathbf{X}^\top)^\top d\mathbf{X}\big)$$
     由第一识别定理（23.1）立得 $\frac{\partial\,\mathrm{tr}(\mathbf{X}^2)}{\partial\mathbf{X}} = 2\mathbf{X}^\top$！（验算：$\mathrm{tr}(\mathbf{X}^2) = X_{11}^2 + 2X_{12}X_{21} + X_{22}^2$，对 $X_{12}$ 求导得 $2X_{21} = (2\mathbf{X}^\top)_{12}$！千万别和 $\mathrm{tr}(\mathbf{X}^\top\mathbf{X})$ 的梯度 $2\mathbf{X}$ 弄混！）
2. **二次型 $f(\mathbf{X})=\mathbf{a}^\top\mathbf{X}\mathbf{a}$ 的双视角求导**：
   - 视角 A（自由求导）：$df = \mathrm{tr}(\mathbf{a}^\top(d\mathbf{X})\mathbf{a}) = \mathrm{tr}(\mathbf{a}\mathbf{a}^\top d\mathbf{X}) \implies \mathbf{G} = \mathbf{a}\mathbf{a}^\top$（天然对称）；
   - 视角 B（对称独立元求导）：展开 $f = \sum_i a_i^2 X_{ii} + 2\sum_{i<j} a_i a_j X_{ij}$，故 $\mathbf{G}_{\text{sym}} = 2\mathbf{a}\mathbf{a}^\top - \mathrm{diag}(a_1^2,\dots,a_n^2)$；
   - 检验微分：视角 A 满足 $\mathrm{tr}(\mathbf{G}^\top d\mathbf{X}) = \mathbf{a}^\top(d\mathbf{X})\mathbf{a} = df$（精确成立！），而视角 B 把非对角元算了两遍，只有只对上三角求和 $\sum_{i\le j} (\mathbf{G}_{\text{sym}})_{ij} dX_{ij}$ 才等于 $df$！$\blacksquare$

#### 练习 2 解答
在复平面上，`|z|^2 = z * conj(z)` 永远是**纯实数**（虚部恒为 $0$！）且不是全纯（复解析）函数。因此 `np.imag(np.abs(x + 1j * h)**2) / h` 永远严格返回 **$0$**（彻底错得离谱！）。
正确的复解析延拓写法是直接写 `z * z`（即 `(x + 1j * h)**2 = (x^2 - h^2) + i(2xh)`），取虚部除以 $h$ 立得精确导数 $2x$！$\blacksquare$

#### 练习 3 解答
1. **$f_1(\mathbf{X}) = \mathrm{tr}(\mathbf{X}^k)$**：
   由矩阵幂微分法则 10 及迹循环不变性（把每项里的 $d\mathbf{X}$ 全部循环轮换到最右端！）：
   $$df_1 = \mathrm{tr}\!\left(\sum_{j=0}^{k-1}\mathbf{X}^j(d\mathbf{X})\mathbf{X}^{k-1-j}\right) = \sum_{j=0}^{k-1}\mathrm{tr}\big(\mathbf{X}^{k-1-j}\mathbf{X}^j\,d\mathbf{X}\big) = k\,\mathrm{tr}\big(\mathbf{X}^{k-1}d\mathbf{X}\big) = \mathrm{tr}\Big(\big(k(\mathbf{X}^{k-1})^\top\big)^\top d\mathbf{X}\Big)$$
   由定理 23.1 立得 **$\dfrac{\partial\,\mathrm{tr}(\mathbf{X}^k)}{\partial\mathbf{X}} = k\,(\mathbf{X}^{k-1})^\top = k\,(\mathbf{X}^\top)^{k-1}$**！
2. **$f_2(\mathbf{X}) = \ln\det(\mathbf{X}^\top\mathbf{A}\mathbf{X})$**：
   记 $\mathbf{M} := \mathbf{X}^\top\mathbf{A}\mathbf{X} \in \mathbb{S}_{++}^n$（对称正定！），则 $d\mathbf{M} = (d\mathbf{X})^\top\mathbf{A}\mathbf{X} + \mathbf{X}^\top\mathbf{A}(d\mathbf{X})$。应用 Jacobi 公式（23.6）、转置不变性与 $\mathbf{M}^\top=\mathbf{M},\; \mathbf{A}^\top=\mathbf{A}$：
   $$\begin{aligned}
   df_2 &= \mathrm{tr}(\mathbf{M}^{-1}d\mathbf{M}) = \mathrm{tr}\big(\mathbf{M}^{-1}(d\mathbf{X})^\top\mathbf{A}\mathbf{X}\big) + \mathrm{tr}\big(\mathbf{M}^{-1}\mathbf{X}^\top\mathbf{A}(d\mathbf{X})\big) \\
   &= \mathrm{tr}\big(\mathbf{X}^\top\mathbf{A}^\top(d\mathbf{X})\mathbf{M}^{-\top}\big) + \mathrm{tr}\big(\mathbf{M}^{-1}\mathbf{X}^\top\mathbf{A}\,d\mathbf{X}\big) \\
   &= 2\,\mathrm{tr}\big(\mathbf{M}^{-1}\mathbf{X}^\top\mathbf{A}\,d\mathbf{X}\big) = \mathrm{tr}\Big(\big(2\mathbf{A}\mathbf{X}\mathbf{M}^{-1}\big)^\top d\mathbf{X}\Big)
   \end{aligned}$$
   立得 **$\dfrac{\partial f_2}{\partial\mathbf{X}} = 2\mathbf{A}\mathbf{X}\big(\mathbf{X}^\top\mathbf{A}\mathbf{X}\big)^{-1}$**！
3. **$f_3(\mathbf{X}) = \det(\mathbf{A}+\mathbf{B}\mathbf{X}\mathbf{C})$**：
   记 $\mathbf{M} := \mathbf{A}+\mathbf{B}\mathbf{X}\mathbf{C}$（$d\mathbf{M} = \mathbf{B}(d\mathbf{X})\mathbf{C}$）。套用式（23.6）与迹循环移位：
   $$df_3 = \det(\mathbf{M})\,\mathrm{tr}\big(\mathbf{M}^{-1}\mathbf{B}(d\mathbf{X})\mathbf{C}\big) = \det(\mathbf{M})\,\mathrm{tr}\big(\mathbf{C}\mathbf{M}^{-1}\mathbf{B}\,d\mathbf{X}\big)$$
   转置左侧整块即得 **$\dfrac{\partial f_3}{\partial\mathbf{X}} = \det(\mathbf{A}+\mathbf{B}\mathbf{X}\mathbf{C})\,\mathbf{B}^\top(\mathbf{A}+\mathbf{B}\mathbf{X}\mathbf{C})^{-\top}\mathbf{C}^\top$**！$\blacksquare$

#### 练习 4 解答
1. **梯度与二阶微分**：
   记残差 $\mathbf{R} := \mathbf{A}\mathbf{X}\mathbf{B}-\mathbf{Y}$（$d\mathbf{R} = \mathbf{A}(d\mathbf{X})\mathbf{B}$）。由迹法则与循环移位：
   $$dJ = \mathrm{tr}\big(\mathbf{R}^\top\mathbf{A}(d\mathbf{X})\mathbf{B}\big) + \lambda\,\mathrm{tr}(\mathbf{X}^\top d\mathbf{X}) = \mathrm{tr}\Big(\big(\mathbf{A}^\top\mathbf{R}\mathbf{B}^\top + \lambda\mathbf{X}\big)^\top d\mathbf{X}\Big)$$
   立得梯度 $\dfrac{\partial J}{\partial\mathbf{X}} = \mathbf{A}^\top(\mathbf{A}\mathbf{X}\mathbf{B}-\mathbf{Y})\mathbf{B}^\top + \lambda\mathbf{X}$！
   再取一次微分（$d(d\mathbf{X})=\mathbf{O}$）：
   $$d^2 J = \mathrm{tr}\Big(\big(\mathbf{A}^\top\mathbf{A}(d\mathbf{X})\mathbf{B}\mathbf{B}^\top + \lambda\,d\mathbf{X}\big)^\top d\mathbf{X}\Big) = \big\|\mathbf{A}(d\mathbf{X})\mathbf{B}\big\|_F^2 + \lambda\|d\mathbf{X}\|_F^2 > 0 \quad (\forall\,d\mathbf{X}\neq\mathbf{O})$$
2. **Roth 向量化与全局唯一性**：
   将驻点方程 $\mathbf{A}^\top\mathbf{A}\mathbf{X}\mathbf{B}\mathbf{B}^\top + \lambda\mathbf{X} = \mathbf{A}^\top\mathbf{Y}\mathbf{B}^\top$ 两边取 $\mathrm{vec}$ 并应用第 18 章 Roth 恒等式：
   $$\Big((\mathbf{B}\mathbf{B}^\top)\otimes(\mathbf{A}^\top\mathbf{A}) + \lambda\mathbf{I}_{mn}\Big)\,\mathrm{vec}(\mathbf{X}) = \mathrm{vec}(\mathbf{A}^\top\mathbf{Y}\mathbf{B}^\top)$$
   由于 $\mathbf{B}\mathbf{B}^\top \succeq \mathbf{O}$ 且 $\mathbf{A}^\top\mathbf{A} \succeq \mathbf{O}$，由第 18 章 Kronecker 谱定理知 $(\mathbf{B}\mathbf{B}^\top)\otimes(\mathbf{A}^\top\mathbf{A}) \succeq \mathbf{O}$；加上 $\lambda\mathbf{I}_{mn} \succ \mathbf{O}$（$\lambda > 0$），系数矩阵（恰为 $J$ 的海森矩阵！）所有特征值皆 $\ge \lambda > 0$，严格正定可逆，故存在唯一全局极小解！$\blacksquare$

#### 练习 5 解答
对 $\mathbf{X}\mathbf{u} = \lambda\mathbf{u}$ 两边同时取一阶微分（乘法法则 23.3）：
$$(d\mathbf{X})\mathbf{u} + \mathbf{X}(d\mathbf{u}) = (d\lambda)\mathbf{u} + \lambda(d\mathbf{u})$$
两边同时**左乘 $\mathbf{u}^\top$**：
$$\mathbf{u}^\top(d\mathbf{X})\mathbf{u} + \mathbf{u}^\top\mathbf{X}(d\mathbf{u}) = (d\lambda)\underbrace{(\mathbf{u}^\top\mathbf{u})}_{=\,1} + \lambda\,\mathbf{u}^\top(d\mathbf{u})$$
最关键的一步——利用 $\mathbf{X}$ 的**对称性** $\mathbf{X}^\top=\mathbf{X}$：
$$\mathbf{u}^\top\mathbf{X} = (\mathbf{X}^\top\mathbf{u})^\top = (\mathbf{X}\mathbf{u})^\top = (\lambda\mathbf{u})^\top = \lambda\mathbf{u}^\top$$
于是左端的 $\mathbf{u}^\top\mathbf{X}(d\mathbf{u}) = \lambda\mathbf{u}^\top(d\mathbf{u})$ 与右端的 $\lambda\mathbf{u}^\top(d\mathbf{u})$ **一字不差精准抵消**，剩下：
$$d\lambda = \mathbf{u}^\top(d\mathbf{X})\mathbf{u} = \mathrm{tr}\big(\mathbf{u}^\top(d\mathbf{X})\mathbf{u}\big) = \mathrm{tr}\big((\mathbf{u}\mathbf{u}^\top)^\top d\mathbf{X}\big) \;\implies\; \frac{\partial\lambda}{\partial\mathbf{X}} = \mathbf{u}\mathbf{u}^\top$$
三行零跳步证毕！（顺手验证：对归一化条件 $\mathbf{u}^\top\mathbf{u}=1$ 取微分得 $\mathbf{u}^\top d\mathbf{u}=0$，其实那两项各自都直接等于 $0$！）$\blacksquare$

#### 练习 6 解答
1. 对 $f_1, f_2, f_3$ 运行复步微分（$h=10^{-12}$），解析梯度与复步微分的最大误差均稳定在 $10^{-15}\sim 10^{-14}$；对实对称随机阵的最大特征值 $\lambda_{\max}(\mathbf{X})$ 用中心差分（$h=10^{-6}$），梯度矩阵与 $\mathbf{u}_{\max}\mathbf{u}_{\max}^\top$ 的最大误差在 $10^{-10}$ 量级；
2. 双数类 `Dual(val, der)` 重载加、乘（`(a,a')*(b,b')=(ab, a'b+ab')`）与初等函数（`sin(a,a')=(sin a, a' cos a)` 等），对任何初等复合函数传入 `Dual(x, 1.0)` 即可在单次前向求值中精确（零截断误差！）同时输出 $f(x)$ 与 $f'(x)$。

</details>
