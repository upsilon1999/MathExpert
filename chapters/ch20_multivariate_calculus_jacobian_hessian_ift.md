# 第 20 章：多元微分学、雅可比、海森与隐函数定理

---

## 1. 章节导读与知识坐标

- **前置依赖**：
  - [第 07 章：一元微分学、中值定理与泰勒展开](./ch07_differentiation_mvt_taylor.md)（局部线性逼近、Lagrange 中值定理与一元泰勒展开）
  - [第 11 章：线性映射、矩阵表示、基变换与对偶空间](./ch11_linear_maps_matrices_dual.md)（线性映射复合 $\leftrightarrow$ 矩阵乘法）
  - [第 13 章：行列式、分块矩阵、Schur 补与 Woodbury 恒等式](./ch13_determinants_schur_woodbury.md)（分块三角行列式与矩阵可逆判据）
  - [第 14 章：内积空间、正交投影与 QR 分解](./ch14_inner_product_orthogonality_qr.md)（Cauchy-Schwarz 不等式）
  - [第 16 章：谱定理、二次型、正定矩阵与变分刻画](./ch16_spectral_theorem_psd_variational.md)（实对称矩阵谱定理、正定/负定/不定二次型与 Sylvester 顺序主子式）
  - [第 17 章：奇异值分解（SVD）、极分解、伪逆与矩阵范数](./ch17_svd_pseudoinverse_matrix_norms.md)（谱范数 $\|\mathbf{A}\|_2$ 算子界）
  - [第 19 章：$\mathbb{R}^n$ 的度量拓扑与高维反直觉几何](./ch19_rn_topology_high_dim_geometry.md)（开集、闭球、$\mathbb{R}^n$ 完备性与多元连续性）
- **本章核心问题**：
  1. 在一元微积分中，“可导”和“可微”几乎是一回事；但一旦升到多元函数 $\mathbf{f}: \mathbb{R}^n \to \mathbb{R}^m$，为什么**即便一个函数在某点连续、且沿着所有 $360^\circ$ 方向的方向导数全部存在，它依然可能不可微**？多维“可微”真正的几何与代数本质（**Fréchet 全微分**与**雅可比矩阵**）究竟是什么？
  2. 为什么梯度 $\nabla f$ 永远指向最快上升方向且处处垂直于等高线？为什么混合偏导通常可以互换（$f_{xy}=f_{yx}$）从而保证**海森矩阵 $\mathbf{H}_f$ 必然实对称**，却又在缺条件时翻车？以及如何借助线性代数的**雅可比矩阵可逆条件（$\det\mathbf{J}\neq 0$）**，一举破解非线性方程组的局部可逆性与局部可解性（**反函数定理与隐函数定理**）？
- **本章知识清单**：
  - **偏导数、方向导数与 Fréchet 全微分**：最佳局部线性逼近、导数唯一性与**雅可比矩阵 $\mathbf{J}_{\mathbf{f}}$**、可微 $\implies$ 连续且一切方向导数线性、**三大经典反例阶梯**（偏导存在却不连续 / 所有方向导数存在却不可微 / 可微却偏导不连续）、以及 **$C^1 \implies$ Fréchet 可微**完整无跳步证明；
  - **梯度向量、多元链式法则与多元中值不等式**：梯度（分母布局）、最快上升方向与等值面正交性严证、**雅可比矩阵乘积版多元链式法则**零漏洞证明、向量值中值等式失效螺旋线反例与**多元中值不等式**；
  - **Schwarz 混合偏导对称、海森矩阵、多元泰勒与局部极值/鞍点判别**：**Schwarz 定理**完整双路径二阶差分证明与 **Peano 反例 $xy\frac{x^2-y^2}{x^2+y^2}$**、实对称海森矩阵 $\mathbf{H}_f$、**多元二阶（及高阶多重指标）泰勒定理**、一阶 Fermat 与**二阶正定/负定/不定（严格鞍点）/半正定失效全分类判别定理**；
  - **反函数定理与隐函数定理**：**反函数定理**完整自洽证明（借助多元中值不等式构造 $\frac{1}{2}$-压缩迭代 + Ch 19 $\mathbb{R}^n$ 完备性！）、局部可逆 $\neq$ 全局单射反例，以及由反函数定理 + Ch 13 分块三角行列式 5 行导出**隐函数定理与隐导数矩阵公式 $\mathbf{J}_{\mathbf{g}} = -[\partial_{\mathbf{y}}\mathbf{F}]^{-1}\partial_{\mathbf{x}}\mathbf{F}$**。

---

## 2. 从已知出发（平滑过渡）

回忆 Ch 07 我们对一元导数 $f'(x_0)$ 最本质的揭示：**导数不是“除以 $\Delta x$”，而是用一条线性切线 $f(x_0) + a(x - x_0)$ 在局部以高阶精度 $o(|x-x_0|)$ 逼近弯曲函数！**

一旦踏入多元世界 $\mathbf{f}: U \subseteq \mathbb{R}^n \to \mathbb{R}^m$，你会立刻发现“除以增量向量 $\mathbf{h} \in \mathbb{R}^n$”彻底失去了意义——**向量不能做除法！** 然而，“局部线性逼近”的思想却以惊人的威力原地复活了：
- 标量斜率 $a \in \mathbb{R}$ 升级为线性映射（$m\times n$ **雅可比矩阵** $\mathbf{A} = \mathbf{J}_{\mathbf{f}}(\mathbf{x}_0)$）；
- 误差衡量标尺 $|h|$ 升级为 Ch 19 的欧氏范数 $\|\mathbf{h}\|_2$；
- 逼近条件一步写就：$\mathbf{f}(\mathbf{x}_0 + \mathbf{h}) = \mathbf{f}(\mathbf{x}_0) + \mathbf{A}\mathbf{h} + o(\|\mathbf{h}\|_2)$！

这正是**多元微积分与线性代数伟大合流**的时刻：
- **一阶局部结构** = 线性映射（雅可比矩阵 $\mathbf{J}_{\mathbf{f}}$ / 梯度向量 $\nabla f$），复合函数求导瞬间退化为 Ch 11 的矩阵乘法；
- **二阶局部弯曲** = 实对称二次型（海森矩阵 $\mathbf{H}_f \in \mathbb{S}^n$），极小/极大/鞍点地形分类瞬间退化为 Ch 16 的正定/负定/不定特征值判定；
- **非线性方程组局部求解** = 线性化方程组是否可逆（$\det\mathbf{J} \neq 0$），这正是反函数定理与隐函数定理的灵魂！

---

## 3. 核心直觉与几何图像（Intuition First）

先用四幅清晰的几何画面为本章定调：

1. **偏导数 = “盲人摸象只看坐标轴切片”，Fréchet 全微分 = “放得平一块真正的切平面”**：
   - 偏导数只沿着 $x$ 轴和 $y$ 轴两条细线切开曲面看斜率；即便你沿着原点出发的 $360^\circ$ 每一条射线都切开来看，每条截面曲线在原点都是直的（所有方向导数都存在！），整张曲面在原点依然可能像一张被捏皱的折纸（见图 2 左图），**根本放不平一块统一贴合曲面的硬纸板（切平面）**！
   - Fréchet 全微分要求的是：当你拿显微镜无限放大曲面在 $\mathbf{x}_0$ 附近的局部时，无论从哪个角度靠近，曲面都彻底拉平、紧贴在同一张线性切平面上！
2. **梯度 $\nabla f$ = 地形图上“永远垂直等高线、直指上坡最陡处”的罗盘指针**：
   - 等高线是高度不变的路径（沿着它走，高度变化率为 $0$）。既然方向导数等于梯度与行走方向的内积 $\nabla f^\top \mathbf{u}$，沿着等高线走变化率为 $0$，恰说明 $\nabla f$ 与等高线切线垂直；而由 Cauchy-Schwarz，只有顺着 $\nabla f$ 自身方向迈步，内积才打满最大值 $\|\nabla f\|_2$——这就是最快爬坡方向！
3. **海森矩阵 $\mathbf{H}_f$ = 驻点处的“局部碗型/马鞍型曲率体检仪”**：
   - 在平地驻点（$\nabla f = \mathbf{0}$，切平面水平），往哪儿走是上坡还是下坡全看二阶项 $\frac{1}{2}\mathbf{h}^\top\mathbf{H}_f\mathbf{h}$。
   - 正如 Ch 16 谱定理揭示的，对称矩阵 $\mathbf{H}_f$ 的特征向量给出了曲面的 $n$ 条正交主轴：所有特征值全正 = 四面八方全上坡（碗底极小）；全负 = 四面八方全下坡（山顶极大）；有正有负 = 沿红轴上山、沿蓝轴下谷（马鞍山口——**严格鞍点**！）。
4. **隐函数定理 = “只要曲线不垂直折返，局部放大就能看成函数图像”**：
   - 想象一个圆 $x^2 + y^2 = 1$：在北偏东的点 $(0.6, 0.8)$ 处切线是斜的（$F_y \neq 0$），拿放大镜套一个小矩形盒，盒内那段圆弧严格满足“一个 $x$ 只对应唯一一个 $y$”，可以光滑解出 $y = g(x)$；但在最右端 $(1, 0)$ 处切线竖直（$F_y = 0$），圆弧掉头折返，任何小盒里一个 $x$ 都会撞出上下两个 $y$，单值函数 $y(x)$ 彻底失败！

---

## 4. 严谨定义、核心定理与无跳步推导（Rigorous Core）

### 4.1 偏导数、方向导数与 Fréchet 全微分

设 $U \subseteq \mathbb{R}^n$ 为**开集**（为什么必须是开集？因为求导需要在点 $\mathbf{x}_0$ 周围留有完整开球缓冲，确保沿任何方向迈出微小步长 $\mathbf{h}$ 仍落在定义域 $U$ 内！），$\mathbf{f} = (f_1, \dots, f_m)^\top: U \to \mathbb{R}^m$。

#### 定义 20.1（偏导数与方向导数）
对任意内点 $\mathbf{x}_0 \in U$ 与非零方向向量 $\mathbf{v} \in \mathbb{R}^n$：
1. **方向导数（Directional Derivative / Gâteaux 导数）**：若下述极限存在，定义 $\mathbf{f}$ 在 $\mathbf{x}_0$ 处沿方向 $\mathbf{v}$ 的方向导数为：
   $$D_{\mathbf{v}}\mathbf{f}(\mathbf{x}_0) := \lim_{t \to 0} \frac{\mathbf{f}(\mathbf{x}_0 + t\mathbf{v}) - \mathbf{f}(\mathbf{x}_0)}{t} \in \mathbb{R}^m$$
   *(💡 **论文符号对照**：部分微积分教材要求方向导数的 $\mathbf{v}$ 必须为单位向量 $\|\mathbf{v}\|_2 = 1$；优化与分析论文中常允许任意 $\mathbf{v}\in\mathbb{R}^n$，称作 Gâteaux 方向导数，并满足正齐次性 $D_{c\mathbf{v}}\mathbf{f} = c\,D_{\mathbf{v}}\mathbf{f}$。在讨论“最快上升方向”时我们显式限定 $\|\mathbf{u}\|_2=1$！)*
2. **偏导数（Partial Derivative）**：取 $\mathbf{v} = \mathbf{e}_j$（第 $j$ 个标准基向量），即为对第 $j$ 个变量的偏导数：
   $$\frac{\partial \mathbf{f}}{\partial x_j}(\mathbf{x}_0) := D_{\mathbf{e}_j}\mathbf{f}(\mathbf{x}_0) = \lim_{t \to 0} \frac{\mathbf{f}(\mathbf{x}_0 + t\mathbf{e}_j) - \mathbf{f}(\mathbf{x}_0)}{t}$$
   第 $i$ 个分量记作 $\frac{\partial f_i}{\partial x_j}(\mathbf{x}_0)$ 或 $\partial_j f_i(\mathbf{x}_0)$。

#### 定义 20.2（Fréchet 全微分与雅可比矩阵，Fréchet Derivative & Jacobian Matrix）
映射 $\mathbf{f}: U \subseteq \mathbb{R}^n \to \mathbb{R}^m$ 称为在 $\mathbf{x}_0 \in U$ 处 **（Fréchet）可微（Differentiable）**，如果存在一个线性映射（矩阵）$\mathbf{A} \in \mathbb{R}^{m\times n}$，使得：
$$\lim_{\mathbf{h} \to \mathbf{0}} \frac{\|\mathbf{f}(\mathbf{x}_0 + \mathbf{h}) - \mathbf{f}(\mathbf{x}_0) - \mathbf{A}\mathbf{h}\|_2}{\|\mathbf{h}\|_2} = 0 \tag{20.1}$$
等价地，记余项 $\mathbf{r}(\mathbf{h}) := \mathbf{f}(\mathbf{x}_0+\mathbf{h}) - \mathbf{f}(\mathbf{x}_0) - \mathbf{A}\mathbf{h}$，满足 $\mathbf{r}(\mathbf{h}) = o(\|\mathbf{h}\|_2)$（当 $\mathbf{h}\to\mathbf{0}$）。
*(注：由 Ch 19 有限维范数等价性定理，式（20.1）中的 $\|\cdot\|_2$ 换成任意范数均完全等价！)*

#### 命题 20.1（全微分的唯一性、雅可比矩阵表达与四大推论）
若 $\mathbf{f}: U \subseteq \mathbb{R}^n \to \mathbb{R}^m$ 在 $\mathbf{x}_0 \in U$ 处 Fréchet 可微，则：
1. **连续性**：$\mathbf{f}$ 在 $\mathbf{x}_0$ 处必定连续；
2. **方向导数全存在且线性**：对**一切**方向 $\mathbf{v} \in \mathbb{R}^n$，方向导数 $D_{\mathbf{v}}\mathbf{f}(\mathbf{x}_0)$ 均存在且精确等于线性映射输出：
   $$D_{\mathbf{v}}\mathbf{f}(\mathbf{x}_0) = \mathbf{A}\mathbf{v} \tag{20.2}$$
3. **唯一性与雅可比矩阵（Jacobian Matrix）**：满足式（20.1）的矩阵 $\mathbf{A}$ **唯一**，其第 $(i, j)$ 个元素必定等于偏导数 $\frac{\partial f_i}{\partial x_j}(\mathbf{x}_0)$，即：
   $$\mathbf{A} = \mathbf{J}_{\mathbf{f}}(\mathbf{x}_0) = D\mathbf{f}(\mathbf{x}_0) := \begin{bmatrix} \frac{\partial f_1}{\partial x_1}(\mathbf{x}_0) & \frac{\partial f_1}{\partial x_2}(\mathbf{x}_0) & \cdots & \frac{\partial f_1}{\partial x_n}(\mathbf{x}_0) \\ \vdots & \vdots & \ddots & \vdots \\ \frac{\partial f_m}{\partial x_1}(\mathbf{x}_0) & \frac{\partial f_m}{\partial x_2}(\mathbf{x}_0) & \cdots & \frac{\partial f_m}{\partial x_n}(\mathbf{x}_0) \end{bmatrix} \in \mathbb{R}^{m\times n} \tag{20.3}$$

**【零跳步证明】**
- **证（1）**：由式（20.1），存在 $\delta > 0$ 使 $0 < \|\mathbf{h}\|_2 < \delta$ 时 $\|\mathbf{f}(\mathbf{x}_0+\mathbf{h}) - \mathbf{f}(\mathbf{x}_0) - \mathbf{A}\mathbf{h}\|_2 \le \|\mathbf{h}\|_2$。由三角不等式与 Ch 17 谱范数界 $\|\mathbf{A}\mathbf{h}\|_2 \le \|\mathbf{A}\|_2\|\mathbf{h}\|_2$：
  $$\|\mathbf{f}(\mathbf{x}_0+\mathbf{h}) - \mathbf{f}(\mathbf{x}_0)\|_2 \le \|\mathbf{A}\mathbf{h}\|_2 + \|\mathbf{h}\|_2 \le (\|\mathbf{A}\|_2 + 1)\|\mathbf{h}\|_2 \xrightarrow{\mathbf{h}\to\mathbf{0}} 0$$
  故 $\mathbf{f}$ 在 $\mathbf{x}_0$ 连续！
- **证（2）**：对任意非零 $\mathbf{v}\in\mathbb{R}^n$，令 $\mathbf{h} = t\mathbf{v}$（$t \neq 0$），则 $\|\mathbf{h}\|_2 = |t|\,\|\mathbf{v}\|_2$。代入式（20.1）：
  $$\left\|\frac{\mathbf{f}(\mathbf{x}_0 + t\mathbf{v}) - \mathbf{f}(\mathbf{x}_0)}{t} - \mathbf{A}\mathbf{v}\right\|_2 = \frac{\|\mathbf{f}(\mathbf{x}_0 + t\mathbf{v}) - \mathbf{f}(\mathbf{x}_0) - \mathbf{A}(t\mathbf{v})\|_2}{|t|\,\|\mathbf{v}\|_2} \cdot \|\mathbf{v}\|_2 \;\xrightarrow{t\to 0}\; 0 \cdot \|\mathbf{v}\|_2 = 0$$
  立得 $D_{\mathbf{v}}\mathbf{f}(\mathbf{x}_0) = \mathbf{A}\mathbf{v}$！（$\mathbf{v}=\mathbf{0}$ 时平凡成立。）
- **证（3）**：在式（20.2）中取 $\mathbf{v} = \mathbf{e}_j$，立知矩阵 $\mathbf{A}$ 的第 $j$ 列必定等于 $\mathbf{A}\mathbf{e}_j = D_{\mathbf{e}_j}\mathbf{f}(\mathbf{x}_0) = \frac{\partial \mathbf{f}}{\partial x_j}(\mathbf{x}_0)$！每个元素全部被偏导数唯一锁死，故 $\mathbf{A}$ 存在则必唯一且等于 $\mathbf{J}_{\mathbf{f}}(\mathbf{x}_0)$！$\blacksquare$

> ⚠️ **三大经典反例阶梯（彻底厘清“偏导存在 $\neq$ 方向导数存在 $\neq$ 连续 $\neq$ 可微”！）**：
> 1. **偏导存在但甚至不连续**：$f_1(x, y) = \frac{xy}{x^2+y^2}$（$(x,y)\neq(0,0)$），$f_1(0,0)=0$。在坐标轴上 $f_1(x,0)=f_1(0,y)\equiv 0$，故偏导数 $\partial_x f_1(0,0) = \partial_y f_1(0,0) = 0$ 皆存在！但沿直线 $y=x$ 趋于原点，$f_1(t,t) = \frac{t^2}{2t^2} = \frac{1}{2} \neq 0$，连连续都没有！
> 2. **连续且所有 $360^\circ$ 方向导数全存在，却依然不可微！**：$f_2(x, y) = \frac{x^2 y}{x^2+y^2}$（$(x,y)\neq(0,0)$），$f_2(0,0)=0$（详见例题 20.2 与图 2 左图！）。它处处连续，沿任意方向 $\mathbf{v}=(v_1,v_2)^\top$ 都有方向导数 $D_{\mathbf{v}}f_2(0,0) = \frac{v_1^2 v_2}{v_1^2+v_2^2}$，但该式**不是 $\mathbf{v}$ 的线性函数**，直接违背式（20.2），故在原点**不可微**！
> 3. **Fréchet 可微但偏导不连续**：$f_3(x, y) = (x^2+y^2)\sin\!\left(\frac{1}{\sqrt{x^2+y^2}}\right)$（$f_3(0,0)=0$）。因 $\frac{|f_3(\mathbf{h}) - 0 - \mathbf{0}^\top\mathbf{h}|}{\|\mathbf{h}\|_2} \le \|\mathbf{h}\|_2 \to 0$，故在原点可微（$\nabla f_3(0,0)=\mathbf{0}$）；但偏导含 $\cos(1/\|\mathbf{h}\|_2)$ 在原点附近剧烈震荡，不连续！

既然“偏导存在”推不出“可微”，那么读论文时我们怎么最省心地判定一个多元函数确实 Fréchet 可微呢？答案是加一个温和而强力的条件——**偏导数连续（$C^1$ 类）**！

#### 定理 20.1（可微充分条件：$C^1 \implies$ Fréchet 可微！）
设 $U \subseteq \mathbb{R}^n$ 为开集，$\mathbf{f}: U \to \mathbb{R}^m$ 的全部偏导数 $\frac{\partial f_i}{\partial x_j}$ 在 $\mathbf{x}_0$ 的某开邻域 $B(\mathbf{x}_0, r) \subseteq U$ 内均存在，且**在 $\mathbf{x}_0$ 处连续**。则 $\mathbf{f}$ 在 $\mathbf{x}_0$ 处必定 Fréchet 可微！

**【零跳步证明（沿坐标轴折线裂项 + Ch 07 Lagrange 中值定理！）】**
因向量映射可微等价于每个标量分量 $f_i$ 可微，不妨设 $m = 1$（标量函数 $f: U \to \mathbb{R}$），记 $\mathbf{a} := (\partial_1 f(\mathbf{x}_0), \dots, \partial_n f(\mathbf{x}_0))^\top$。
对任意满足 $0 < \|\mathbf{h}\|_2 < r$ 的增量 $\mathbf{h} = (h_1, \dots, h_n)^\top$，定义从 $\mathbf{x}_0$ 沿坐标轴一步步走到 $\mathbf{x}_0 + \mathbf{h}$ 的 $n+1$ 个折线顶点：
$$\mathbf{p}_0 := \mathbf{x}_0, \qquad \mathbf{p}_k := \mathbf{x}_0 + \sum_{j=1}^k h_j \mathbf{e}_j \quad (k = 1, \dots, n), \qquad \mathbf{p}_n = \mathbf{x}_0 + \mathbf{h}$$
注意每个顶点都落在开球内：$\|\mathbf{p}_k - \mathbf{x}_0\|_2 = \sqrt{h_1^2+\cdots+h_k^2} \le \|\mathbf{h}\|_2 < r$！于是将总增量裂项为 $n$ 个单变量步长：
$$f(\mathbf{x}_0 + \mathbf{h}) - f(\mathbf{x}_0) = \sum_{k=1}^n \Big(f(\mathbf{p}_k) - f(\mathbf{p}_{k-1})\Big)$$
对第 $k$ 项，$\mathbf{p}_k$ 与 $\mathbf{p}_{k-1}$ 仅在第 $k$ 个坐标相差 $h_k$。直接套用 **Ch 07 一元 Lagrange 中值定理**，存在 $\theta_k \in (0, 1)$，记中间点 $\boldsymbol{\xi}_k := \mathbf{p}_{k-1} + \theta_k h_k \mathbf{e}_k$（同样满足 $\|\boldsymbol{\xi}_k - \mathbf{x}_0\|_2 \le \|\mathbf{h}\|_2 < r$！），使得：
$$f(\mathbf{p}_k) - f(\mathbf{p}_{k-1}) = \frac{\partial f}{\partial x_k}(\boldsymbol{\xi}_k)\,h_k$$
将 $n$ 项加回并减去线性项 $\mathbf{a}^\top\mathbf{h} = \sum_{k=1}^n \frac{\partial f}{\partial x_k}(\mathbf{x}_0) h_k$：
$$\big|f(\mathbf{x}_0 + \mathbf{h}) - f(\mathbf{x}_0) - \mathbf{a}^\top\mathbf{h}\big| = \left|\sum_{k=1}^n \left(\frac{\partial f}{\partial x_k}(\boldsymbol{\xi}_k) - \frac{\partial f}{\partial x_k}(\mathbf{x}_0)\right) h_k\right| \;\le\; \left(\sum_{k=1}^n \left|\frac{\partial f}{\partial x_k}(\boldsymbol{\xi}_k) - \frac{\partial f}{\partial x_k}(\mathbf{x}_0)\right|\right) \|\mathbf{h}\|_2$$
（上式利用了 $|h_k| \le \|\mathbf{h}\|_2$。）两侧同除以 $\|\mathbf{h}\|_2$：当 $\mathbf{h} \to \mathbf{0}$ 时，因 $\|\boldsymbol{\xi}_k - \mathbf{x}_0\|_2 \le \|\mathbf{h}\|_2 \to 0$，由每个偏导数 $\partial_k f$ 在 $\mathbf{x}_0$ 处的**连续性**，每一项差值都趋于 $0$，有限和必趋于 $0$！故 $f$ 在 $\mathbf{x}_0$ 处 Fréchet 可微！$\blacksquare$

---

### 4.2 梯度向量、多元链式法则与多元中值不等式

#### 梯度（Gradient）的两大几何定理
对可微标量函数 $f: U \subseteq \mathbb{R}^n \to \mathbb{R}$，其雅可比矩阵 $\mathbf{J}_f(\mathbf{x}_0)$ 是一个 $1\times n$ 行向量。遵从全书 `NOTATION.md` **分母布局**，定义**梯度向量（Gradient Vector）**为其转置（列向量）：
$$\nabla f(\mathbf{x}_0) := \mathbf{J}_f(\mathbf{x}_0)^\top = \begin{bmatrix} \frac{\partial f}{\partial x_1}(\mathbf{x}_0) \\ \vdots \\ \frac{\partial f}{\partial x_n}(\mathbf{x}_0) \end{bmatrix} \in \mathbb{R}^n \implies D_{\mathbf{v}} f(\mathbf{x}_0) = \nabla f(\mathbf{x}_0)^\top \mathbf{v} = \langle \nabla f(\mathbf{x}_0), \mathbf{v}\rangle$$
1. **最快上升/下降方向定理**：若 $\nabla f(\mathbf{x}_0) \neq \mathbf{0}$，对任意单位方向 $\|\mathbf{u}\|_2 = 1$，由 **Ch 14 Cauchy-Schwarz 不等式**：
   $$-\|\nabla f(\mathbf{x}_0)\|_2 \;\le\; D_{\mathbf{u}} f(\mathbf{x}_0) = \langle \nabla f(\mathbf{x}_0), \mathbf{u}\rangle \;\le\; +\|\nabla f(\mathbf{x}_0)\|_2$$
   - 右端取等（最大方向导数 $+\|\nabla f(\mathbf{x}_0)\|_2$）当且仅当 **$\mathbf{u} = +\frac{\nabla f(\mathbf{x}_0)}{\|\nabla f(\mathbf{x}_0)\|_2}$**（最快上升方向）；
   - 左端取等（最小方向导数 $-\|\nabla f(\mathbf{x}_0)\|_2$）当且仅当 **$\mathbf{u} = -\frac{\nabla f(\mathbf{x}_0)}{\|\nabla f(\mathbf{x}_0)\|_2}$**（最快下降方向）。
2. **梯度正交于等值面定理**：设 $S_c = \{\mathbf{x}\in U : f(\mathbf{x}) = c\}$ 为水平集（等值面），$\gamma: (-\delta, \delta) \to S_c$ 为任意过 $\gamma(0)=\mathbf{x}_0$ 的可微曲线。对恒等式 $f(\gamma(t)) \equiv c$ 应用下述多元链式法则在 $t=0$ 求导，得 $0 = \frac{d}{dt}f(\gamma(t))\big|_{t=0} = \nabla f(\mathbf{x}_0)^\top \gamma'(0)$，即 **$\nabla f(\mathbf{x}_0) \perp \gamma'(0)$**！

#### 定理 20.2（多元链式法则，Multivariate Chain Rule——零跳步矩阵证明！）
设 $U\subseteq\mathbb{R}^n,\; V\subseteq\mathbb{R}^m$ 皆为开集，$\mathbf{g}: U \to V$ 在 $\mathbf{x}_0 \in U$ 可微，$\mathbf{f}: V \to \mathbb{R}^p$ 在 $\mathbf{y}_0 := \mathbf{g}(\mathbf{x}_0) \in V$ 可微。则复合映射 $\mathbf{f} \circ \mathbf{g}: U \to \mathbb{R}^p$ 在 $\mathbf{x}_0$ 处必定 Fréchet 可微，且其雅可比矩阵精确为两雅可比矩阵的乘积：
$$\mathbf{J}_{\mathbf{f} \circ \mathbf{g}}(\mathbf{x}_0) = \mathbf{J}_{\mathbf{f}}(\mathbf{g}(\mathbf{x}_0))\,\mathbf{J}_{\mathbf{g}}(\mathbf{x}_0) \in \mathbb{R}^{p\times n} \tag{20.4}$$

**【零除零漏洞完整证明】**
简记 $\mathbf{B} := \mathbf{J}_{\mathbf{g}}(\mathbf{x}_0) \in \mathbb{R}^{m\times n}$，$\mathbf{A} := \mathbf{J}_{\mathbf{f}}(\mathbf{y}_0) \in \mathbb{R}^{p\times m}$。
定义两个逼近误差函数：
$$\mathbf{r}_{\mathbf{g}}(\mathbf{h}) := \mathbf{g}(\mathbf{x}_0 + \mathbf{h}) - \mathbf{g}(\mathbf{x}_0) - \mathbf{B}\mathbf{h}, \qquad \mathbf{r}_{\mathbf{f}}(\mathbf{k}) := \mathbf{f}(\mathbf{y}_0 + \mathbf{k}) - \mathbf{f}(\mathbf{y}_0) - \mathbf{A}\mathbf{k}$$
为了完全避开“$\mathbf{k}=\mathbf{0}$ 不能做分母”的经典漏洞，引入**分段辅助函数** $\boldsymbol{\varepsilon}_{\mathbf{f}}(\mathbf{k}) := \begin{cases} \mathbf{r}_{\mathbf{f}}(\mathbf{k}) / \|\mathbf{k}\|_2, & \mathbf{k}\neq\mathbf{0} \\ \mathbf{0}, & \mathbf{k}=\mathbf{0} \end{cases}$。由 $\mathbf{f}$ 在 $\mathbf{y}_0$ 可微，恒有 $\mathbf{r}_{\mathbf{f}}(\mathbf{k}) = \|\mathbf{k}\|_2\,\boldsymbol{\varepsilon}_{\mathbf{f}}(\mathbf{k})$ 且 $\lim_{\mathbf{k}\to\mathbf{0}} \boldsymbol{\varepsilon}_{\mathbf{f}}(\mathbf{k}) = \mathbf{0}$！
现对充分小的 $\mathbf{h} \neq \mathbf{0}$，记 $\mathbf{k}(\mathbf{h}) := \mathbf{g}(\mathbf{x}_0 + \mathbf{h}) - \mathbf{g}(\mathbf{x}_0) = \mathbf{B}\mathbf{h} + \mathbf{r}_{\mathbf{g}}(\mathbf{h})$。直接展开复合增量：
$$\begin{aligned}
\mathbf{f}(\mathbf{g}(\mathbf{x}_0+\mathbf{h})) - \mathbf{f}(\mathbf{g}(\mathbf{x}_0)) - \mathbf{A}\mathbf{B}\mathbf{h}
&= \mathbf{f}(\mathbf{y}_0 + \mathbf{k}(\mathbf{h})) - \mathbf{f}(\mathbf{y}_0) - \mathbf{A}\mathbf{B}\mathbf{h} \\
&= \big(\mathbf{A}\mathbf{k}(\mathbf{h}) + \mathbf{r}_{\mathbf{f}}(\mathbf{k}(\mathbf{h}))\big) - \mathbf{A}\mathbf{B}\mathbf{h} \\
&= \mathbf{A}\big(\mathbf{B}\mathbf{h} + \mathbf{r}_{\mathbf{g}}(\mathbf{h})\big) + \|\mathbf{k}(\mathbf{h})\|_2\,\boldsymbol{\varepsilon}_{\mathbf{f}}(\mathbf{k}(\mathbf{h})) - \mathbf{A}\mathbf{B}\mathbf{h} \\
&= \mathbf{A}\mathbf{r}_{\mathbf{g}}(\mathbf{h}) + \|\mathbf{k}(\mathbf{h})\|_2\,\boldsymbol{\varepsilon}_{\mathbf{f}}(\mathbf{k}(\mathbf{h}))
\end{aligned}$$
两边取欧氏范数并除以 $\|\mathbf{h}\|_2$（借助 Ch 17 谱范数界 $\|\mathbf{A}\mathbf{u}\|_2 \le \|\mathbf{A}\|_2\|\mathbf{u}\|_2$）：
$$\frac{\|\mathbf{f}(\mathbf{g}(\mathbf{x}_0+\mathbf{h})) - \mathbf{f}(\mathbf{g}(\mathbf{x}_0)) - \mathbf{A}\mathbf{B}\mathbf{h}\|_2}{\|\mathbf{h}\|_2} \;\le\; \|\mathbf{A}\|_2\,\frac{\|\mathbf{r}_{\mathbf{g}}(\mathbf{h})\|_2}{\|\mathbf{h}\|_2} + \left(\|\mathbf{B}\|_2 + \frac{\|\mathbf{r}_{\mathbf{g}}(\mathbf{h})\|_2}{\|\mathbf{h}\|_2}\right)\|\boldsymbol{\varepsilon}_{\mathbf{f}}(\mathbf{k}(\mathbf{h}))\|_2$$
当 $\mathbf{h}\to\mathbf{0}$ 时：第一项因 $\mathbf{r}_{\mathbf{g}}(\mathbf{h})/\|\mathbf{h}\|_2 \to \mathbf{0}$ 而趋于 $0$；第二项中括号收敛于常数 $\|\mathbf{B}\|_2$，同时 $\mathbf{k}(\mathbf{h}) \to \mathbf{0} \implies \|\boldsymbol{\varepsilon}_{\mathbf{f}}(\mathbf{k}(\mathbf{h}))\|_2 \to 0$，乘积同样趋于 $0$！故复合映射在 $\mathbf{x}_0$ 处可微，且导数矩阵为 $\mathbf{A}\mathbf{B} = \mathbf{J}_{\mathbf{f}}(\mathbf{g}(\mathbf{x}_0))\mathbf{J}_{\mathbf{g}}(\mathbf{x}_0)$！$\blacksquare$

#### 推论 20.1（多元中值定理与向量值中值不等式）
设 $U \subseteq \mathbb{R}^n$ 为开集，包含连接 $\mathbf{a}$ 与 $\mathbf{b}$ 的闭线段 $[\mathbf{a}, \mathbf{b}] := \{(1-t)\mathbf{a} + t\mathbf{b} : t\in[0,1]\}$。
1. **标量值中值等式**：若 $f: U \to \mathbb{R}$ 可微，则存在 $\theta \in (0, 1)$ 使 $f(\mathbf{b}) - f(\mathbf{a}) = \nabla f(\mathbf{a} + \theta(\mathbf{b}-\mathbf{a}))^\top(\mathbf{b}-\mathbf{a})$！（对一元函数 $\phi(t) = f(\mathbf{a}+t(\mathbf{b}-\mathbf{a}))$ 套用 Ch 07 Lagrange MVT 1 行证毕！）
2. **⚠️ 向量值中值等式失效反例**：对 $\mathbf{f}: \mathbb{R} \to \mathbb{R}^2,\; \mathbf{f}(t) = (\cos t, \sin t)^\top$，在 $[0, 2\pi]$ 上 $\mathbf{f}(2\pi)-\mathbf{f}(0) = \mathbf{0}$，但对一切 $t$ 均有 $\|\mathbf{f}'(t)\|_2 = \sqrt{\sin^2 t+\cos^2 t} = 1 \neq 0$，**不存在任何 $\xi$ 使 $\mathbf{f}(2\pi)-\mathbf{f}(0) = 2\pi\mathbf{f}'(\xi)$！**
3. **向量值多元中值不等式（后文证明反函数定理的关键引擎！）**：若 $\mathbf{f}: U \to \mathbb{R}^m$ 可微且沿线段满足 $\sup_{t\in[0,1]} \|\mathbf{J}_{\mathbf{f}}(\mathbf{a}+t(\mathbf{b}-\mathbf{a}))\|_2 \le M$，则必有：
   $$\|\mathbf{f}(\mathbf{b}) - \mathbf{f}(\mathbf{a})\|_2 \;\le\; M\,\|\mathbf{b} - \mathbf{a}\|_2 \tag{20.5}$$
   **【4 行零跳步证明】**：若 $\mathbf{f}(\mathbf{b}) = \mathbf{f}(\mathbf{a})$ 平凡成立；否则令单位向量 $\mathbf{u} := \frac{\mathbf{f}(\mathbf{b})-\mathbf{f}(\mathbf{a})}{\|\mathbf{f}(\mathbf{b})-\mathbf{f}(\mathbf{a})\|_2} \in \mathbb{R}^m$，构造标量函数 $\psi(t) := \mathbf{u}^\top \mathbf{f}(\mathbf{a} + t(\mathbf{b}-\mathbf{a}))$（$t\in[0,1]$）。套用一元 Lagrange MVT，存在 $\theta\in(0,1)$ 使得：
   $$\|\mathbf{f}(\mathbf{b})-\mathbf{f}(\mathbf{a})\|_2 = \psi(1) - \psi(0) = \psi'(\theta) = \mathbf{u}^\top \mathbf{J}_{\mathbf{f}}(\mathbf{a}+\theta(\mathbf{b}-\mathbf{a}))(\mathbf{b}-\mathbf{a}) \;\le\; \|\mathbf{u}\|_2\,\|\mathbf{J}_{\mathbf{f}}\|_2\,\|\mathbf{b}-\mathbf{a}\|_2 \le M\|\mathbf{b}-\mathbf{a}\|_2$$
   完美闭环！$\blacksquare$

---

### 4.3 Schwarz 混合偏导对称、海森矩阵、多元泰勒展开与局部极值/鞍点判别

#### 定理 20.3（Schwarz / Clairaut 混合偏导对称定理）
设 $U \subseteq \mathbb{R}^2$ 为开集，函数 $f: U \to \mathbb{R}$ 在点 $(x_0, y_0) \in U$ 的某开邻域内存在二阶混合偏导数 $f_{xy} := \frac{\partial}{\partial y}\!\left(\frac{\partial f}{\partial x}\right)$ 与 $f_{yx} := \frac{\partial}{\partial x}\!\left(\frac{\partial f}{\partial y}\right)$，且二者**在 $(x_0, y_0)$ 处连续**。则求导次序可交换：
$$\frac{\partial^2 f}{\partial y\,\partial x}(x_0, y_0) = \frac{\partial^2 f}{\partial x\,\partial y}(x_0, y_0) \tag{20.6}$$

**【零跳步证明（矩形二阶差分双路 Lagrange MVT）】**
对充分小的非零 $h, k$（使闭矩形 $[x_0, x_0+h]\times[y_0, y_0+k] \subset U$），构造对称的**二阶矩形差分**：
$$\Delta(h, k) := f(x_0+h, y_0+k) - f(x_0+h, y_0) - f(x_0, y_0+k) + f(x_0, y_0)$$
- **路径一（先沿 $x$ 再沿 $y$）**：引入一元函数 $\phi(x) := f(x, y_0+k) - f(x, y_0)$，则 $\Delta(h, k) = \phi(x_0+h) - \phi(x_0)$。对 $\phi$ 应用 Lagrange MVT，存在 $\theta_1 \in (0, 1)$ 使：
  $$\Delta(h, k) = h\,\phi'(x_0 + \theta_1 h) = h\Big(f_x(x_0+\theta_1 h,\, y_0+k) - f_x(x_0+\theta_1 h,\, y_0)\Big)$$
  再对变量 $y$ 上的函数 $y \mapsto f_x(x_0+\theta_1 h, y)$ 应用 Lagrange MVT，存在 $\theta_2 \in (0, 1)$ 使：
  $$\Delta(h, k) = h k\,f_{xy}(x_0 + \theta_1 h,\; y_0 + \theta_2 k)$$
- **路径二（先沿 $y$ 再沿 $x$）**：完全对称地引入 $\psi(y) := f(x_0+h, y) - f(x_0, y)$，两次应用 Lagrange MVT，存在 $\eta_1, \eta_2 \in (0, 1)$ 使：
  $$\Delta(h, k) = h k\,f_{yx}(x_0 + \eta_1 h,\; y_0 + \eta_2 k)$$
将两路径结果画等号并同除以 $hk \neq 0$，得 $f_{xy}(x_0+\theta_1 h, y_0+\theta_2 k) = f_{yx}(x_0+\eta_1 h, y_0+\eta_2 k)$。令 $(h, k) \to (0, 0)$，由两个混合偏导数在 $(x_0, y_0)$ 处的**连续性**，左右两端分别收敛至 $f_{xy}(x_0, y_0)$ 与 $f_{yx}(x_0, y_0)$，故二者必定相等！$\blacksquare$

> ⚠️ **条件敏感度剖析（缺连续性必翻车——Peano 经典反例）**：
> 详见例题 20.2：对 $g(x, y) = xy\frac{x^2-y^2}{x^2+y^2}$（$g(0,0)=0$），二阶混合偏导 $g_{xy}$ 与 $g_{yx}$ 在原点虽然都存在，但在原点不连续，导致 **$g_{xy}(0,0) = -1 \neq +1 = g_{yx}(0,0)$**！

#### 定义 20.3（海森矩阵，Hessian Matrix）与定理 20.4（多元泰勒展开）
设 $f: U \subseteq \mathbb{R}^n \to \mathbb{R}$ 在开集 $U$ 上二阶连续可微（记作 $f \in C^2(U)$）。定义 $f$ 在 $\mathbf{x}_0$ 处的**海森矩阵（Hessian Matrix）** $\mathbf{H}_f(\mathbf{x}_0) = \nabla^2 f(\mathbf{x}_0) \in \mathbb{R}^{n\times n}$ 为所有二阶偏导组成的方阵：
$$\big(\mathbf{H}_f(\mathbf{x}_0)\big)_{ij} := \frac{\partial^2 f}{\partial x_i\,\partial x_j}(\mathbf{x}_0)$$
由 **Schwarz 定理（定理 20.3）**，对一切 $C^2$ 函数，海森矩阵**恒为实对称矩阵（$\mathbf{H}_f(\mathbf{x}_0) \in \mathbb{S}^n$）**！

**定理 20.4（多元二阶与高阶泰勒定理）**：
设 $f \in C^2(U)$，闭线段 $[\mathbf{x}_0, \mathbf{x}_0+\mathbf{h}] \subset U$。则：
1. **带 Lagrange 中值余项的二阶泰勒公式**：存在 $\theta \in (0, 1)$ 使得：
   $$f(\mathbf{x}_0 + \mathbf{h}) = f(\mathbf{x}_0) + \nabla f(\mathbf{x}_0)^\top \mathbf{h} + \frac{1}{2}\mathbf{h}^\top \mathbf{H}_f(\mathbf{x}_0 + \theta\mathbf{h})\,\mathbf{h} \tag{20.7}$$
2. **带 Peano 余项的二阶泰勒公式**：
   $$f(\mathbf{x}_0 + \mathbf{h}) = f(\mathbf{x}_0) + \nabla f(\mathbf{x}_0)^\top \mathbf{h} + \frac{1}{2}\mathbf{h}^\top \mathbf{H}_f(\mathbf{x}_0)\,\mathbf{h} + o(\|\mathbf{h}\|_2^2) \tag{20.8}$$
3. **一般 $k$ 阶多重指标泰勒展开**（对 $f \in C^{k+1}(U)$，采用论文高频的**多重指标记号** $\boldsymbol{\alpha}=(\alpha_1,\dots,\alpha_n)\in\mathbb{N}^n$，$|\boldsymbol{\alpha}|:=\sum\alpha_j$，$\boldsymbol{\alpha}!:=\prod\alpha_j!$，$\mathbf{h}^{\boldsymbol{\alpha}}:=\prod h_j^{\alpha_j}$，$\partial^{\boldsymbol{\alpha}}f := \frac{\partial^{|\boldsymbol{\alpha}|} f}{\partial x_1^{\alpha_1}\cdots\partial x_n^{\alpha_n}}$）：
   $$f(\mathbf{x}_0 + \mathbf{h}) = \sum_{|\boldsymbol{\alpha}| \le k} \frac{\partial^{\boldsymbol{\alpha}} f(\mathbf{x}_0)}{\boldsymbol{\alpha}!}\,\mathbf{h}^{\boldsymbol{\alpha}} + \sum_{|\boldsymbol{\alpha}| = k+1} \frac{\partial^{\boldsymbol{\alpha}} f(\mathbf{x}_0 + \theta\mathbf{h})}{\boldsymbol{\alpha}!}\,\mathbf{h}^{\boldsymbol{\alpha}}$$

**【零跳步证明（一元切片降维法）】**
定义一元切片函数 $\varphi(t) := f(\mathbf{x}_0 + t\mathbf{h})$（$t \in [0, 1]$）。连续两次应用多元链式法则（定理 20.2）：
$$\varphi'(t) = \sum_{i=1}^n \frac{\partial f}{\partial x_i}(\mathbf{x}_0+t\mathbf{h})\,h_i = \nabla f(\mathbf{x}_0+t\mathbf{h})^\top\mathbf{h}$$
$$\varphi''(t) = \sum_{i=1}^n \sum_{j=1}^n \frac{\partial^2 f}{\partial x_j \partial x_i}(\mathbf{x}_0+t\mathbf{h})\,h_i h_j = \mathbf{h}^\top \mathbf{H}_f(\mathbf{x}_0+t\mathbf{h})\,\mathbf{h}$$
对 $\varphi$ 在 $[0, 1]$ 上直接应用 **Ch 07 一元 Lagrange 余项泰勒定理** $\varphi(1) = \varphi(0) + \varphi'(0) + \frac{1}{2}\varphi''(\theta)$，瞬间得到式（20.7）！
将式（20.7）改写为 $f(\mathbf{x}_0+\mathbf{h}) - f(\mathbf{x}_0) - \nabla f(\mathbf{x}_0)^\top\mathbf{h} - \frac{1}{2}\mathbf{h}^\top\mathbf{H}_f(\mathbf{x}_0)\mathbf{h} = \frac{1}{2}\mathbf{h}^\top\big(\mathbf{H}_f(\mathbf{x}_0+\theta\mathbf{h}) - \mathbf{H}_f(\mathbf{x}_0)\big)\mathbf{h}$。由谱范数上界，该余项绝对值 $\le \frac{1}{2}\|\mathbf{H}_f(\mathbf{x}_0+\theta\mathbf{h})-\mathbf{H}_f(\mathbf{x}_0)\|_2\,\|\mathbf{h}\|_2^2$；由 $f \in C^2(U)$，当 $\mathbf{h}\to\mathbf{0}$ 时括号内海森矩阵差范数 $\to 0$，故余项严格为 $o(\|\mathbf{h}\|_2^2)$，式（20.8）证毕！（高阶多项式展开只需对 $\varphi^{(m)}(t) = \left(\sum h_j \partial_j\right)^m f$ 用 Ch 03 多项式定理展开系数 $\frac{m!}{\boldsymbol{\alpha}!}$ 除以 $m!$ 即可！）$\blacksquare$

---

#### 定理 20.5（无约束局部极值与严格鞍点全分类判别定理）
设 $U \subseteq \mathbb{R}^n$ 开，$f \in C^2(U)$，$\mathbf{x}_0 \in U$ 为内点。
1. **一阶必要条件（多维 Fermat）**：若 $\mathbf{x}_0$ 为局部极值点，则必为驻点 $\nabla f(\mathbf{x}_0) = \mathbf{0}$；
2. **二阶必要条件**：若 $\mathbf{x}_0$ 为局部极小点，则 $\mathbf{H}_f(\mathbf{x}_0) \succeq \mathbf{O}$（半正定）；若为局部极大点，则 $\mathbf{H}_f(\mathbf{x}_0) \preceq \mathbf{O}$（半负定）；
3. **二阶充分条件与严格鞍点（设 $\nabla f(\mathbf{x}_0) = \mathbf{0}$）**：
   - 若 $\mathbf{H}_f(\mathbf{x}_0) \succ \mathbf{O}$（全部特征值 $> 0$，或由 Ch 16 Sylvester 顺序主子式全正），则 $\mathbf{x}_0$ 必为**严格局部极小点**；
   - 若 $\mathbf{H}_f(\mathbf{x}_0) \prec \mathbf{O}$（全部特征值 $< 0$），则 $\mathbf{x}_0$ 必为**严格局部极大点**；
   - 若 $\mathbf{H}_f(\mathbf{x}_0)$ **不定**（既有正特征值 $\lambda_+ > 0$，又有负特征值 $\lambda_- < 0$），则 $\mathbf{x}_0$ 必为**严格鞍点（Strict Saddle Point）**（既非极小又非极大！）；
   - 若 $\mathbf{H}_f(\mathbf{x}_0)$ 退化（半正定/半负定但奇异，最小或最大特征值为 $0$），**二阶判据无法判定**！

**【零跳步证明（衔接 Ch 16 谱定理与 Rayleigh 商！）】**
- **证（1）与（2）**：对任意方向 $\mathbf{v}\in\mathbb{R}^n$，一元切片 $\varphi(t) = f(\mathbf{x}_0+t\mathbf{v})$ 在 $t=0$ 取局部极小，由 Ch 07 一元必要条件得 $\varphi'(0) = \nabla f(\mathbf{x}_0)^\top\mathbf{v} = 0$（对一切 $\mathbf{v}$ 成立故 $\nabla f(\mathbf{x}_0)=\mathbf{0}$）且 $\varphi''(0) = \mathbf{v}^\top\mathbf{H}_f(\mathbf{x}_0)\mathbf{v} \ge 0$（对一切 $\mathbf{v}$ 成立故 $\mathbf{H}_f(\mathbf{x}_0)\succeq\mathbf{O}$）！
- **证（3，正定 $\implies$ 严格局部极小）**：设 $\mathbf{H}_f(\mathbf{x}_0) \succ \mathbf{O}$，其最小特征值 $\lambda_{\min} > 0$。由 Ch 16 Rayleigh 商下界，对一切 $\mathbf{h}$ 有 $\mathbf{h}^\top\mathbf{H}_f(\mathbf{x}_0)\mathbf{h} \ge \lambda_{\min}\|\mathbf{h}\|_2^2$。由 Peano 泰勒式（20.8）（此时 $\nabla f(\mathbf{x}_0)=\mathbf{0}$），取精度 $\varepsilon := \frac{1}{4}\lambda_{\min} > 0$，必存在 $\delta > 0$ 使 $0 < \|\mathbf{h}\|_2 < \delta$ 时余项 $|r(\mathbf{h})| \le \frac{1}{4}\lambda_{\min}\|\mathbf{h}\|_2^2$！于是：
  $$f(\mathbf{x}_0+\mathbf{h}) - f(\mathbf{x}_0) = \frac{1}{2}\mathbf{h}^\top\mathbf{H}_f(\mathbf{x}_0)\mathbf{h} + r(\mathbf{h}) \;\ge\; \frac{1}{2}\lambda_{\min}\|\mathbf{h}\|_2^2 - \frac{1}{4}\lambda_{\min}\|\mathbf{h}\|_2^2 = \frac{1}{4}\lambda_{\min}\|\mathbf{h}\|_2^2 > 0$$
  故 $\mathbf{x}_0$ 为严格局部极小点！（负定只需对 $-f$ 套用即证！）
- **证（3，不定 $\implies$ 严格鞍点）**：取对应特征值 $\lambda_+ > 0$ 与 $\lambda_- < 0$ 的单位特征向量 $\mathbf{q}_+, \mathbf{q}_-$。沿 $\mathbf{h} = t\mathbf{q}_+$，由（20.8）得 $f(\mathbf{x}_0+t\mathbf{q}_+) - f(\mathbf{x}_0) = \frac{1}{2}\lambda_+ t^2 + o(t^2) > 0$（对充分小非零 $t$）；而沿 $\mathbf{h} = t\mathbf{q}_-$，得 $f(\mathbf{x}_0+t\mathbf{q}_-) - f(\mathbf{x}_0) = \frac{1}{2}\lambda_- t^2 + o(t^2) < 0$！故在 $\mathbf{x}_0$ 任意小邻域内既有严格高于 $f(\mathbf{x}_0)$ 的点，又有严格低于 $f(\mathbf{x}_0)$ 的点，必为严格鞍点！$\blacksquare$

> ⚠️ **半正定退化失效三胞胎反例**：在原点 $(0,0)$ 处，三个函数 $f_a(x,y)=x^2+y^4$（海森 $\mathrm{diag}(2,0)\succeq\mathbf{O}$）、$f_b(x,y)=x^2-y^4$（海森同样为 $\mathrm{diag}(2,0)\succeq\mathbf{O}$）与 $f_c(x,y)=x^2+y^3$（海森仍为 $\mathrm{diag}(2,0)\succeq\mathbf{O}$）拥有**完全相同的梯度 $\mathbf{0}$ 与半正定海森阵**，但 $f_a$ 是严格局部极小，$f_b$ 与 $f_c$ 却是鞍点！

---

### 4.4 反函数定理与隐函数定理

如果一个非线性映射 $\mathbf{f}: \mathbb{R}^n\to\mathbb{R}^n$ 在点 $\mathbf{x}_0$ 附近的最佳线性逼近 $\mathbf{J}_{\mathbf{f}}(\mathbf{x}_0)$ 是**可逆矩阵**，那么原非线性映射本身在局部是否也一定可逆？**反函数定理**给出了肯定的答案！

#### 定理 20.6（反函数定理，Inverse Function Theorem）
设 $U \subseteq \mathbb{R}^n$ 为开集，$\mathbf{f}: U \to \mathbb{R}^n$ 属于 $C^1(U)$，且在 $\mathbf{x}_0 \in U$ 处其雅可比矩阵可逆（**$\det \mathbf{J}_{\mathbf{f}}(\mathbf{x}_0) \neq 0$**）。记 $\mathbf{y}_0 := \mathbf{f}(\mathbf{x}_0)$。则存在 $\mathbf{x}_0$ 的开邻域 $V \subseteq U$ 与 $\mathbf{y}_0$ 的开邻域 $W \subseteq \mathbb{R}^n$，使得：
1. 限制映射 $\mathbf{f}: V \to W$ 是**双射**；
2. 局部逆映射 $\mathbf{f}^{-1}: W \to V$ 也属于 $C^1(W)$（二者构成局部 $C^1$-**微分同胚 Diffeomorphism**）；
3. 对一切 $\mathbf{y} \in W$，逆映射的雅可比矩阵精确等于原雅可比矩阵的逆矩阵：
   $$\mathbf{J}_{\mathbf{f}^{-1}}(\mathbf{y}) = \Big[\mathbf{J}_{\mathbf{f}}\!\big(\mathbf{f}^{-1}(\mathbf{y})\big)\Big]^{-1} \tag{20.9}$$

**【零跳步自洽证明（$\frac{1}{2}$-压缩迭代 + Ch 19 $\mathbb{R}^n$ 完备性！）】**
记 $\mathbf{A} := \mathbf{J}_{\mathbf{f}}(\mathbf{x}_0)$（可逆），记 $C := \|\mathbf{A}^{-1}\|_2 > 0$。
1. **构造不动点压缩算子**：对任意给定目标点 $\mathbf{y} \in \mathbb{R}^n$，求解方程 $\mathbf{f}(\mathbf{x}) = \mathbf{y}$ 完全等价于寻找映射：
   $$\boldsymbol{\Phi}_{\mathbf{y}}(\mathbf{x}) := \mathbf{x} + \mathbf{A}^{-1}\big(\mathbf{y} - \mathbf{f}(\mathbf{x})\big)$$
   的不动点 $\boldsymbol{\Phi}_{\mathbf{y}}(\mathbf{x}) = \mathbf{x}$！计算它的雅可比矩阵：
   $$\mathbf{J}_{\boldsymbol{\Phi}_{\mathbf{y}}}(\mathbf{x}) = \mathbf{I}_n - \mathbf{A}^{-1}\mathbf{J}_{\mathbf{f}}(\mathbf{x}) = \mathbf{A}^{-1}\big(\mathbf{A} - \mathbf{J}_{\mathbf{f}}(\mathbf{x})\big)$$
   在 $\mathbf{x}=\mathbf{x}_0$ 处该矩阵恰为零矩阵 $\mathbf{O}$！由 $\mathbf{f} \in C^1(U)$（雅可比矩阵元素连续，且行列式连续），存在足够小的闭球 $K := \bar{B}(\mathbf{x}_0, \delta) \subset U$，使得球内一切点 $\mathbf{x} \in K$ 同时满足：
   $$\|\mathbf{J}_{\boldsymbol{\Phi}_{\mathbf{y}}}(\mathbf{x})\|_2 \;\le\; \frac{1}{2} \qquad \text{且} \qquad \det\mathbf{J}_{\mathbf{f}}(\mathbf{x}) \neq 0 \tag{20.10}$$
2. **用多元中值不等式严证 $\frac{1}{2}$-压缩性与单射性**：
   因闭球 $K$ 是凸集，连接任意 $\mathbf{x}_1, \mathbf{x}_2 \in K$ 的线段全在 $K$ 内。套用推论 20.1 式（20.5）立即得：
   $$\|\boldsymbol{\Phi}_{\mathbf{y}}(\mathbf{x}_1) - \boldsymbol{\Phi}_{\mathbf{y}}(\mathbf{x}_2)\|_2 \;\le\; \frac{1}{2}\|\mathbf{x}_1 - \mathbf{x}_2\|_2, \qquad \forall\, \mathbf{x}_1, \mathbf{x}_2 \in K \tag{20.11}$$
   顺手立证 $\mathbf{f}$ 在 $K$ 上**严格单射且逆映射 $2C$-Lipschitz**：注意到 $\mathbf{x}_1-\mathbf{x}_2 = (\boldsymbol{\Phi}_{\mathbf{y}}(\mathbf{x}_1)-\boldsymbol{\Phi}_{\mathbf{y}}(\mathbf{x}_2)) + \mathbf{A}^{-1}(\mathbf{f}(\mathbf{x}_1)-\mathbf{f}(\mathbf{x}_2))$，由三角不等式与（20.11）得：
   $$\|\mathbf{x}_1-\mathbf{x}_2\|_2 \le \frac{1}{2}\|\mathbf{x}_1-\mathbf{x}_2\|_2 + C\|\mathbf{f}(\mathbf{x}_1)-\mathbf{f}(\mathbf{x}_2)\|_2 \implies \|\mathbf{x}_1-\mathbf{x}_2\|_2 \;\le\; 2C\,\|\mathbf{f}(\mathbf{x}_1)-\mathbf{f}(\mathbf{x}_2)\|_2 \tag{20.12}$$
3. **构造目标开球 $W$ 并借 Ch 19 $\mathbb{R}^n$ 完备性解出唯一逆像**：
   令 $W := B\!\left(\mathbf{y}_0,\, \frac{\delta}{2C}\right)$。对任意 $\mathbf{y} \in W$ 与任意 $\mathbf{x} \in K = \bar{B}(\mathbf{x}_0, \delta)$，利用 $\boldsymbol{\Phi}_{\mathbf{y}}(\mathbf{x}_0) - \mathbf{x}_0 = \mathbf{A}^{-1}(\mathbf{y}-\mathbf{y}_0)$ 与（20.11）：
   $$\|\boldsymbol{\Phi}_{\mathbf{y}}(\mathbf{x}) - \mathbf{x}_0\|_2 \le \|\boldsymbol{\Phi}_{\mathbf{y}}(\mathbf{x}) - \boldsymbol{\Phi}_{\mathbf{y}}(\mathbf{x}_0)\|_2 + \|\mathbf{A}^{-1}(\mathbf{y}-\mathbf{y}_0)\|_2 < \frac{1}{2}\delta + C\cdot\frac{\delta}{2C} = \delta$$
   不仅映回闭球 $K$，更严格落在**开球内部** $B(\mathbf{x}_0, \delta)$！
   现在固定 $\mathbf{y}\in W$，从 $\mathbf{z}^{(0)} := \mathbf{x}_0$ 出发迭代 $\mathbf{z}^{(k+1)} := \boldsymbol{\Phi}_{\mathbf{y}}(\mathbf{z}^{(k)}) \in K$。由（20.11）归纳得 $\|\mathbf{z}^{(k+1)}-\mathbf{z}^{(k)}\|_2 \le 2^{-k}\|\mathbf{z}^{(1)}-\mathbf{z}^{(0)}\|_2$，由几何级数尾和知 $\{\mathbf{z}^{(k)}\}$ 为 Cauchy 列！调用 **Ch 19 $\mathbb{R}^n$ 完备性**，极限 $\mathbf{z}^* = \lim_{k\to\infty}\mathbf{z}^{(k)} \in K$ 必存在（实际上落在开球 $B(\mathbf{x}_0,\delta)$ 内），且由连续性 $\mathbf{z}^* = \boldsymbol{\Phi}_{\mathbf{y}}(\mathbf{z}^*) \iff \mathbf{f}(\mathbf{z}^*) = \mathbf{y}$！结合（20.12）单射性，解**唯一**！
   于是令 $V := B(\mathbf{x}_0, \delta) \cap \mathbf{f}^{-1}(W)$（两个开集之交，由 Ch 19 仍是含 $\mathbf{x}_0$ 的**开集**！），$\mathbf{f}: V \to W$ 即为双射，且逆映射 $\mathbf{f}^{-1}: W \to V$ 由式（20.12）知是 $2C$-Lipschitz 连续的！
4. **严格证明 $\mathbf{f}^{-1}$ 可微与 $C^1$ 连续性**：
   任取 $\mathbf{y} \in W$，令 $\mathbf{x} := \mathbf{f}^{-1}(\mathbf{y}) \in V$，记 $\mathbf{M} := \mathbf{J}_{\mathbf{f}}(\mathbf{x})$（由（20.10）可逆！）。对微小 $\mathbf{k}$ 使 $\mathbf{y}+\mathbf{k} \in W$，令 $\mathbf{h} := \mathbf{f}^{-1}(\mathbf{y}+\mathbf{k}) - \mathbf{f}^{-1}(\mathbf{y})$，则 $\mathbf{k} = \mathbf{f}(\mathbf{x}+\mathbf{h}) - \mathbf{f}(\mathbf{x}) = \mathbf{M}\mathbf{h} + \mathbf{r}(\mathbf{h})$（其中 $\mathbf{r}(\mathbf{h}) = o(\|\mathbf{h}\|_2)$），且由（20.12）有 $\|\mathbf{h}\|_2 \le 2C\|\mathbf{k}\|_2$！
   左乘 $\mathbf{M}^{-1}$ 移项得 $\mathbf{h} - \mathbf{M}^{-1}\mathbf{k} = -\mathbf{M}^{-1}\mathbf{r}(\mathbf{h})$，除以 $\|\mathbf{k}\|_2$：
   $$\frac{\|\mathbf{f}^{-1}(\mathbf{y}+\mathbf{k}) - \mathbf{f}^{-1}(\mathbf{y}) - \mathbf{M}^{-1}\mathbf{k}\|_2}{\|\mathbf{k}\|_2} = \frac{\|\mathbf{M}^{-1}\mathbf{r}(\mathbf{h})\|_2}{\|\mathbf{k}\|_2} \;\le\; 2C\,\|\mathbf{M}^{-1}\|_2\,\frac{\|\mathbf{r}(\mathbf{h})\|_2}{\|\mathbf{h}\|_2} \;\xrightarrow{\mathbf{k}\to\mathbf{0}}\; 0$$
   立证 $\mathbf{f}^{-1}$ 在 $W$ 处处可微且 $\mathbf{J}_{\mathbf{f}^{-1}}(\mathbf{y}) = [\mathbf{J}_{\mathbf{f}}(\mathbf{f}^{-1}(\mathbf{y}))]^{-1}$！最后，由于 $\mathbf{f}^{-1}$ 连续、$\mathbf{J}_{\mathbf{f}}$ 连续、且矩阵求逆 $\mathbf{M}\mapsto\mathbf{M}^{-1} = \mathrm{adj}(\mathbf{M})/\det(\mathbf{M})$（Ch 13）是有理连续映射，复合起来即证 $\mathbf{f}^{-1} \in C^1(W)$！$\blacksquare$

> ⚠️ **必记警示：局部可逆 $\neq$ 全局单射！**
> 考虑映射 $\mathbf{f}(x, y) = (e^x\cos y,\; e^x\sin y)^\top$。其雅可比行列式 $\det\mathbf{J}_{\mathbf{f}}(x, y) = \det\begin{bmatrix}e^x\cos y & -e^x\sin y \\ e^x\sin y & e^x\cos y\end{bmatrix} = e^{2x} > 0$ 在整个 $\mathbb{R}^2$ 上**处处非零**！它在每一点附近都局部可逆，但由于 $\mathbf{f}(x, y + 2\pi) = \mathbf{f}(x, y)$，在全局 $\mathbb{R}^2$ 上根本不是单射！

---

#### 定理 20.7（隐函数定理，Implicit Function Theorem）
将 $\mathbb{R}^{n+m}$ 中的点写成 $(\mathbf{x}, \mathbf{y}) \in \mathbb{R}^n \times \mathbb{R}^m$。设 $U \subseteq \mathbb{R}^{n+m}$ 为开集，$\mathbf{F} \in C^1(U;\, \mathbb{R}^m)$，点 $(\mathbf{x}_0, \mathbf{y}_0) \in U$ 满足：
1. 方程成立：$\mathbf{F}(\mathbf{x}_0, \mathbf{y}_0) = \mathbf{0}$；
2. 关于待解变量 $\mathbf{y}$ 的 $m\times m$ 分块雅可比矩阵**可逆**：
   $$\det \frac{\partial \mathbf{F}}{\partial \mathbf{y}}(\mathbf{x}_0, \mathbf{y}_0) \neq 0 \qquad \left(\text{其中 }\frac{\partial \mathbf{F}}{\partial \mathbf{y}} := \begin{bmatrix}\frac{\partial F_i}{\partial y_j}\end{bmatrix}_{m\times m}\right)$$
则存在 $\mathbf{x}_0$ 的开邻域 $V\subseteq\mathbb{R}^n$、$\mathbf{y}_0$ 的开邻域 $W\subseteq\mathbb{R}^m$，以及**唯一**的 $C^1$ 映射 $\mathbf{g}: V \to W$，使得：
- $\mathbf{g}(\mathbf{x}_0) = \mathbf{y}_0$；
- 在开盒 $V \times W$ 内，隐方程与显函数完全等价：$\mathbf{F}(\mathbf{x}, \mathbf{y}) = \mathbf{0} \iff \mathbf{y} = \mathbf{g}(\mathbf{x})$；
- 对一切 $\mathbf{x} \in V$，隐函数的雅可比矩阵由下式精确给出：
  $$\mathbf{J}_{\mathbf{g}}(\mathbf{x}) = -\left[\frac{\partial \mathbf{F}}{\partial \mathbf{y}}\big(\mathbf{x}, \mathbf{g}(\mathbf{x})\big)\right]^{-1}\,\frac{\partial \mathbf{F}}{\partial \mathbf{x}}\big(\mathbf{x}, \mathbf{g}(\mathbf{x})\big) \in \mathbb{R}^{m\times n} \tag{20.13}$$

**【零跳步证明（增广映射 + Ch 13 分块三角行列式 + 反函数定理，5 行秒杀！）】**
1. 构造从 $U \subseteq \mathbb{R}^{n+m}$ 到 $\mathbb{R}^{n+m}$ 的**增广 $C^1$ 映射**：
   $$\boldsymbol{\Psi}(\mathbf{x}, \mathbf{y}) := \begin{bmatrix} \mathbf{x} \\ \mathbf{F}(\mathbf{x}, \mathbf{y}) \end{bmatrix} \in \mathbb{R}^{n+m}$$
   显然 $\boldsymbol{\Psi}(\mathbf{x}_0, \mathbf{y}_0) = (\mathbf{x}_0, \mathbf{0})$。写出其 $(n+m)\times(n+m)$ 分块雅可比矩阵（分块下三角阵！）：
   $$\mathbf{J}_{\boldsymbol{\Psi}}(\mathbf{x}_0, \mathbf{y}_0) = \begin{bmatrix} \mathbf{I}_n & \mathbf{O}_{n\times m} \\ \frac{\partial \mathbf{F}}{\partial \mathbf{x}}(\mathbf{x}_0, \mathbf{y}_0) & \frac{\partial \mathbf{F}}{\partial \mathbf{y}}(\mathbf{x}_0, \mathbf{y}_0) \end{bmatrix}$$
2. 调用 **Ch 13 分块三角行列式引理**：$\det\mathbf{J}_{\boldsymbol{\Psi}}(\mathbf{x}_0, \mathbf{y}_0) = \det(\mathbf{I}_n)\det\!\left(\frac{\partial \mathbf{F}}{\partial \mathbf{y}}(\mathbf{x}_0,\mathbf{y}_0)\right) \neq 0$！
3. 直接对 $\boldsymbol{\Psi}$ 套用**反函数定理（定理 20.6）**，存在包含 $(\mathbf{x}_0, \mathbf{y}_0)$ 的开盒 $V_0\times W$（缩小邻域即可取为乘积开盒）与包含 $(\mathbf{x}_0, \mathbf{0})$ 的开邻域 $\widetilde{W}$，使 $\boldsymbol{\Psi}$ 有 $C^1$ 局部逆 $\boldsymbol{\Psi}^{-1}(\mathbf{x}, \mathbf{z}) = (\mathbf{x}, \mathbf{h}(\mathbf{x}, \mathbf{z}))$（前 $n$ 分量必恒为 $\mathbf{x}$！）。
4. 取足够小开邻域 $V \subseteq V_0$ 使 $V\times\{\mathbf{0}\} \subseteq \widetilde{W}$，直接定义 **$\mathbf{g}(\mathbf{x}) := \mathbf{h}(\mathbf{x}, \mathbf{0}) \in C^1(V; W)$**！验证等价性：对 $(\mathbf{x}, \mathbf{y}) \in V\times W$，
   $$\mathbf{F}(\mathbf{x}, \mathbf{y}) = \mathbf{0} \iff \boldsymbol{\Psi}(\mathbf{x}, \mathbf{y}) = (\mathbf{x}, \mathbf{0}) \iff (\mathbf{x}, \mathbf{y}) = \boldsymbol{\Psi}^{-1}(\mathbf{x}, \mathbf{0}) = (\mathbf{x}, \mathbf{g}(\mathbf{x})) \iff \mathbf{y} = \mathbf{g}(\mathbf{x})$$
5. **导出隐导数公式（20.13）**：对恒等式 $\mathbf{F}(\mathbf{x}, \mathbf{g}(\mathbf{x})) \equiv \mathbf{0}$ 两侧应用多元链式法则（定理 20.2）：
   $$\frac{\partial \mathbf{F}}{\partial \mathbf{x}}(\mathbf{x}, \mathbf{g}(\mathbf{x})) + \frac{\partial \mathbf{F}}{\partial \mathbf{y}}(\mathbf{x}, \mathbf{g}(\mathbf{x}))\,\mathbf{J}_{\mathbf{g}}(\mathbf{x}) = \mathbf{O}_{m\times n}$$
   左乘可逆阵 $\left[\frac{\partial \mathbf{F}}{\partial \mathbf{y}}(\mathbf{x}, \mathbf{g}(\mathbf{x}))\right]^{-1}$ 移项即证式（20.13）！$\blacksquare$

---

## 5. 经典手算例题精讲（Worked Examples）

### 例题 20.1（二元函数驻点全分类与海森主轴解剖）
求二元光滑函数 $f(x, y) = x^3 - 3xy + y^3$ 的全部实驻点，用海森矩阵的特征值严格判定每个驻点的几何类型，并写出鞍点处的正交上升/下降主轴方向。

**【分步手推解答】**
1. **求一阶梯度与全部实驻点**：
   $$\nabla f(x, y) = \begin{bmatrix} 3x^2 - 3y \\ 3y^2 - 3x \end{bmatrix} = \begin{bmatrix} 0 \\ 0 \end{bmatrix} \iff \begin{cases} y = x^2 \\ x = y^2 \end{cases}$$
   代入得 $x = x^4 \implies x(x^3 - 1) = 0$。在实数域上解得 $x = 0$ 或 $x = 1$，对应两个实驻点：**$\mathbf{p}_1 = (0, 0)^\top$** 与 **$\mathbf{p}_2 = (1, 1)^\top$**。
2. **求一般海森矩阵**：
   $$\mathbf{H}_f(x, y) = \begin{bmatrix} f_{xx} & f_{xy} \\ f_{yx} & f_{yy} \end{bmatrix} = \begin{bmatrix} 6x & -3 \\ -3 & 6y \end{bmatrix}$$
3. **逐一做海森谱体检**：
   - **在 $\mathbf{p}_1 = (0, 0)^\top$（$f = 0$）**：$\mathbf{H}_f(0, 0) = \begin{bmatrix}0 & -3 \\ -3 & 0\end{bmatrix}$，迹为 $0$，行列式为 $-9 < 0$，特征值为 **$\lambda_1 = +3 > 0,\; \lambda_2 = -3 < 0$**（严格不定）！由定理 20.5，**$(0, 0)$ 是严格鞍点**！
     - 对应 $\lambda_1 = +3$ 的单位特征向量 $\mathbf{q}_+ = \frac{1}{\sqrt{2}}(1, -1)^\top$（沿此轴 $f(t,-t) = 3t^2 > 0$，向上弯曲！）；
     - 对应 $\lambda_2 = -3$ 的单位特征向量 $\mathbf{q}_- = \frac{1}{\sqrt{2}}(1, 1)^\top$（沿此轴 $f(t,t) = -3t^2 + 2t^3 < 0$，向下弯曲！）。
   - **在 $\mathbf{p}_2 = (1, 1)^\top$（$f = -1$）**：$\mathbf{H}_f(1, 1) = \begin{bmatrix}6 & -3 \\ -3 & 6\end{bmatrix}$，迹为 $12$，行列式为 $36 - 9 = 27 > 0$，特征值为 **$\lambda_1 = 9 > 0,\; \lambda_2 = 3 > 0$**（严格正定 $\mathbf{H}_f \succ \mathbf{O}$）！由定理 20.5，**$(1, 1)$ 是严格局部极小点**（但非全局极小，因 $f(-t, -t) = -2t^3 - 3t^2 \to -\infty$！）。$\blacksquare$

---

### 例题 20.2（两大必背反例的完整手推证明：全方向导数存在却不可微 + Peano 混合偏导不等）
1. 证明 $f(x, y) = \begin{cases} \frac{x^2 y}{x^2 + y^2}, & (x, y) \neq (0, 0) \\ 0, & (x, y) = (0, 0) \end{cases}$ 在原点连续且沿**一切**方向的方向导数全存在，但在原点**不可微**；
2. 证明 Peano 反例 $g(x, y) = \begin{cases} xy\frac{x^2 - y^2}{x^2 + y^2}, & (x, y) \neq (0, 0) \\ 0, & (x, y) = (0, 0) \end{cases}$ 在原点满足 $g_{xy}(0, 0) = -1 \neq +1 = g_{yx}(0, 0)$。

**【分步手推解答】**
1. **剖析 $f(x, y)$**：
   - **连续性**：对 $(x,y)\neq(0,0)$，因 $x^2 \le x^2+y^2$，故 $|f(x,y) - 0| = \frac{x^2}{x^2+y^2}|y| \le |y| \le \sqrt{x^2+y^2} \to 0$，立证连续！
   - **一切方向导数全存在**：对任意非零方向 $\mathbf{v}=(v_1, v_2)^\top$：
     $$D_{\mathbf{v}}f(0, 0) = \lim_{t\to 0} \frac{f(tv_1, tv_2) - 0}{t} = \lim_{t\to 0} \frac{t^3 v_1^2 v_2}{t \cdot t^2(v_1^2+v_2^2)} = \frac{v_1^2 v_2}{v_1^2 + v_2^2}$$
     处处有限存在！特别取 $\mathbf{e}_1=(1,0)^\top, \mathbf{e}_2=(0,1)^\top$ 得偏导数 $f_x(0,0) = 0,\; f_y(0,0) = 0$。
   - **证明不可微**：若 $f$ 在原点可微，由命题 20.1（3），唯一候选线性映射必为 $\mathbf{a}^\top\mathbf{h} = 0\cdot h_1 + 0\cdot h_2 \equiv 0$。检验沿 $y = x$（即 $\mathbf{h} = (h, h)^\top,\; h > 0$）的 Fréchet 商：
     $$\frac{|f(h, h) - f(0, 0) - 0|}{\|\mathbf{h}\|_2} = \frac{h^3 / (2h^2)}{\sqrt{2}\,h} = \frac{1}{2\sqrt{2}} = \frac{\sqrt{2}}{4} \neq 0$$
     极限非零（或更直接地：方向导数 $D_{\mathbf{v}}f(0,0) = \frac{v_1^2 v_2}{v_1^2+v_2^2}$ 根本不是 $\mathbf{v}$ 的线性函数！），故 $f$ 在原点**不可微**！
2. **剖析 Peano 反例 $g(x, y)$**：
   - 先算原点偏导：$g(x, 0) \equiv 0 \implies g_x(0, 0) = 0$；$g(0, y) \equiv 0 \implies g_y(0, 0) = 0$。
   - 对非零点 $(x, y)\neq(0,0)$ 用商求导法则算一阶偏导：
     $$g_x(x, y) = y\frac{(3x^2-y^2)(x^2+y^2) - (x^3-xy^2)(2x)}{(x^2+y^2)^2} = \frac{y(x^4 + 4x^2y^2 - y^4)}{(x^2+y^2)^2}$$
     令 $x = 0$（对任意 $y \neq 0$）得 **$g_x(0, y) = \frac{y(-y^4)}{y^4} = -y$**！
   - 对称地（注意 $g(y, x) = -g(x, y)$ 反对称！），对任意 $x \neq 0$ 有 **$g_y(x, 0) = +x$**！
   - 现在按二阶偏导的极限定义在原点求导：
     $$g_{xy}(0, 0) = \lim_{y\to 0}\frac{g_x(0, y) - g_x(0, 0)}{y} = \lim_{y\to 0}\frac{-y - 0}{y} = -1$$
     $$g_{yx}(0, 0) = \lim_{x\to 0}\frac{g_y(x, 0) - g_y(0, 0)}{x} = \lim_{x\to 0}\frac{+x - 0}{x} = +1$$
     故 $g_{xy}(0, 0) = -1 \neq +1 = g_{yx}(0, 0)$！$\blacksquare$

---

### 例题 20.3（隐函数定理实战：二元非线性方程组局部解与隐导数矩阵计算）
已知非线性方程组：
$$\mathbf{F}(x, y, u, v) = \begin{bmatrix} F_1(x, y, u, v) \\ F_2(x, y, u, v) \end{bmatrix} = \begin{bmatrix} x u + y v - 2 \\ x^2 + u^2 - v^2 - 1 \end{bmatrix} = \begin{bmatrix} 0 \\ 0 \end{bmatrix}$$
1. 验证点 $(x_0, y_0, u_0, v_0) = (1, 1, 1, 1)$ 是方程的解，并用隐函数定理证明在 $(1, 1)$ 的某邻域内可唯一解出 $C^1$ 隐函数 $(u, v)^\top = \mathbf{g}(x, y)$；
2. 利用隐导数矩阵公式（20.13）精确求出 $\mathbf{J}_{\mathbf{g}}(1, 1) = \begin{bmatrix} u_x & u_y \\ v_x & v_y \end{bmatrix}_{(1,1)}$。

**【分步手推解答】**
1. **核验方程与分块雅可比可逆性**：
   - 代入 $(1,1,1,1)$：$F_1 = 1\cdot 1 + 1\cdot 1 - 2 = 0$，$F_2 = 1 + 1 - 1 - 1 = 0$，确为解，且 $\mathbf{F}$ 为多项式故处处 $C^\infty$。
   - 计算两个分块雅可比矩阵并在 $(1, 1, 1, 1)$ 处取值：
     $$\frac{\partial \mathbf{F}}{\partial (x, y)} = \begin{bmatrix} u & v \\ 2x & 0 \end{bmatrix} \Big|_{(1,1,1,1)} = \begin{bmatrix} 1 & 1 \\ 2 & 0 \end{bmatrix}, \qquad \frac{\partial \mathbf{F}}{\partial (u, v)} = \begin{bmatrix} x & y \\ 2u & -2v \end{bmatrix} \Big|_{(1,1,1,1)} = \begin{bmatrix} 1 & 1 \\ 2 & -2 \end{bmatrix}$$
   - 计算待解变量分块行列式：$\det\!\left(\frac{\partial \mathbf{F}}{\partial (u, v)}\Big|_{(1,1,1,1)}\right) = 1(-2) - 1(2) = -4 \neq 0$！由**隐函数定理（定理 20.7）**，在 $(1,1)$ 的某邻域内存在唯一的 $C^1$ 隐函数 $\mathbf{g}(x, y) = (u(x,y), v(x,y))^\top$ 满足 $\mathbf{g}(1,1) = (1,1)^\top$！
2. **一步套用公式（20.13）求隐导数矩阵**：
   先求 $2\times 2$ 逆矩阵 $\begin{bmatrix}1 & 1 \\ 2 & -2\end{bmatrix}^{-1} = -\frac{1}{4}\begin{bmatrix}-2 & -1 \\ -2 & 1\end{bmatrix} = \frac{1}{4}\begin{bmatrix}2 & 1 \\ 2 & -1\end{bmatrix}$。代入式（20.13）：
   $$\mathbf{J}_{\mathbf{g}}(1, 1) = -\begin{bmatrix}1 & 1 \\ 2 & -2\end{bmatrix}^{-1}\begin{bmatrix}1 & 1 \\ 2 & 0\end{bmatrix} = -\frac{1}{4}\begin{bmatrix}2 & 1 \\ 2 & -1\end{bmatrix}\begin{bmatrix}1 & 1 \\ 2 & 0\end{bmatrix} = -\frac{1}{4}\begin{bmatrix}4 & 2 \\ 0 & 2\end{bmatrix} = \begin{bmatrix} -1 & -\frac{1}{2} \\ 0 & -\frac{1}{2} \end{bmatrix}$$
   即在 $(1, 1)$ 处有 $\frac{\partial u}{\partial x} = -1,\; \frac{\partial u}{\partial y} = -\frac{1}{2},\; \frac{\partial v}{\partial x} = 0,\; \frac{\partial v}{\partial y} = -\frac{1}{2}$！$\blacksquare$

---

## 6. Python 可视化与数值/符号验证（Code & Visualization）

在 `mathexpert` 环境中运行配套脚本 [`scripts/ch20_multivariate_calculus_jacobian_hessian_ift.py`](../scripts/ch20_multivariate_calculus_jacobian_hessian_ift.py)，用 SymPy 精确验证例题 20.1~20.3、Peano 极限反例、多元链式法则以及牛顿迭代中心差分校验隐导数（误差 $2.88\times 10^{-11}$！），并绘制两幅高清教学配图：

![梯度向量场正交于等高线与海森矩阵刻画驻点 3D 鞍点/局部极小地形](../assets/ch20_gradient_contours_and_saddle.png)

> **图 1 解读**：
> - **左图**：例题 20.1 函数 $f(x,y)=x^3-3xy+y^3$ 的 3D 地形全景——原点 $(0,0,0)$ 处清晰可见沿红轴 $\mathbf{q}_+\propto(1,-1)^\top$ 向上弯曲（$\lambda_1=+3$）、沿蓝轴 $\mathbf{q}_-\propto(1,1)^\top$ 向下跌落（$\lambda_2=-3$）的典型马鞍山口，而 $(1,1,-1)$ 处四周皆上坡，形成正定碗底；
> - **右图**：同一函数的 2D 等高线与梯度向量场——蓝色梯度箭头在每一处都严格垂直于等高线切线并直指数值增大方向；原点处零等高线（黑虚线）呈十字交叉分水岭，而 $(1,1)$ 附近等高线收缩为同心椭圆、梯度全部向外辐射！

![方向导数全存在却不可微的 3D 褶皱反例与隐函数定理正则/奇异点几何对比](../assets/ch20_nondiff_counterexample_and_ift.png)

> **图 2 解读**：
> - **左图**：经典反例 $f(x,y)=\frac{x^2 y}{x^2+y^2}$ 在原点处的 3D 褶皱曲面——两条坐标轴（黑实线）完全贴在唯一候选切平面 $z=0$（淡灰平面）内，但沿斜射线 $y=x$ 的截面（红实线）却以恒定斜率 $\frac{1}{2}$ 笔直刺穿了平面 $z=0$，直观印证“所有方向导数都存在，仍可能根本放不平一块切平面”；
> - **右图**：隐函数定理在单位圆 $x^2+y^2-1=0$ 上的直观对照——在正则点 $(0.6, 0.8)$ 处 $F_y=1.6\neq 0$，绿盒内唯一切出光滑单值函数 $y=\sqrt{1-x^2}$ 与精确切线斜率 $-F_x/F_y = -3/4$；而在奇异点 $(1, 0)$ 处 $F_y = 0$，切线竖直，红盒内上下双分支 $y=\pm\sqrt{1-x^2}$ 必然折返重叠，单值函数 $y(x)$ 彻底失效！

完整可独立运行代码（与 [`scripts/ch20_multivariate_calculus_jacobian_hessian_ift.py`](../scripts/ch20_multivariate_calculus_jacobian_hessian_ift.py) 完全同步）：

```python
"""
第 20 章配套脚本：偏导/方向导数与 Fréchet 全微分反例、梯度正交等高线与鞍点海森谱分析、
Schwarz 混合偏导对称（含 Peano 反例）、多元链式法则以及隐函数定理的 SymPy 符号校验与高清可视化。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import sympy as sp

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
SURF_LIM = (-1.15, 2.05)
GRID_N = 90
NONDIFF_NR = 45
NONDIFF_NT = 140
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 20 章全部例题、经典反例、链式法则与隐函数定理的 SymPy / NumPy 精确验证。"""
    print("=" * 86)
    print("第 20 章核心数学命题：SymPy 精确符号与 NumPy 数值验证")
    print("=" * 86)

    x, y, u, v, h = sp.symbols("x y u v h", real=True)

    # 1. 例题 20.1：f(x, y) = x^3 - 3xy + y^3 驻点与海森谱分析
    f1 = x**3 - 3 * x * y + y**3
    grad1 = sp.Matrix([sp.diff(f1, x), sp.diff(f1, y)])
    hess1 = sp.hessian(f1, (x, y))
    crit_pts = [pt for pt in sp.solve([grad1[0], grad1[1]], (x, y)) if pt[0].is_real and pt[1].is_real]
    print("[1] 例题 20.1：f(x, y) = x^3 - 3xy + y^3 实驻点与海森谱全剖析:")
    for pt in crit_pts:
        H_pt = hess1.subs({x: pt[0], y: pt[1]})
        eigs = sorted([float(k) for k, m in H_pt.eigenvals().items() for _ in range(m)])
        kind = "严格局部极小 (正定)" if min(eigs) > 0 else ("严格局部极大 (负定)" if max(eigs) < 0 else "严格鞍点 (不定)")
        print(f"    驻点 {pt}: f = {f1.subs({x: pt[0], y: pt[1]})}, H = {H_pt.tolist()}, 特征值 = {eigs} -> {kind}")

    # 2. 例题 20.2：非可微反例与 Peano 混合偏导反例精确极限校验
    g_peano = x * y * (x**2 - y**2) / (x**2 + y**2)
    gx_on_y = sp.simplify(sp.diff(g_peano, x).subs(x, 0))
    gy_on_x = sp.simplify(sp.diff(g_peano, y).subs(y, 0))
    g_xy_0 = sp.limit(gx_on_y / y, y, 0)
    g_yx_0 = sp.limit(gy_on_x / x, x, 0)
    f_nd = x**2 * y / (x**2 + y**2)
    frechet_quot = sp.limit(f_nd.subs({x: h, y: h}) / sp.sqrt(2 * h**2), h, 0, dir="+")
    print("\n[2] 例题 20.2：两大经典反例 SymPy 精确极限校验:")
    print(f"    非可微反例 f=x^2y/(x^2+y^2): 沿 y=x 的 Fréchet 商极限 = {frechet_quot} ≠ 0")
    print(f"    Peano 反例 g=xy(x^2-y^2)/(x^2+y^2): g_xy(0,0) = {g_xy_0} ≠ g_yx(0,0) = {g_yx_0}")

    # 3. 例题 20.3：隐函数定理方程组 F(x, y, u, v) = 0 在 (1,1,1,1) 的公式 (20.13) + 数值验证
    F_sys = sp.Matrix([x * u + y * v - 2, x**2 + u**2 - v**2 - 1])
    pt0 = {x: 1, y: 1, u: 1, v: 1}
    Fx0, Fu0 = F_sys.jacobian([x, y]).subs(pt0), F_sys.jacobian([u, v]).subs(pt0)
    Jg_sym = -Fu0.inv() * Fx0

    def solve_uv(xv: float, yv: float) -> np.ndarray:
        uv = np.array([1.0, 1.0], dtype=float)
        for _ in range(12):
            F_val = np.array([xv * uv[0] + yv * uv[1] - 2.0, xv**2 + uv[0]**2 - uv[1]**2 - 1.0])
            J_val = np.array([[xv, yv], [2.0 * uv[0], -2.0 * uv[1]]])
            uv -= np.linalg.solve(J_val, F_val)
        return uv

    eps = 1e-6
    Jg_num = np.column_stack([
        (solve_uv(1.0 + eps, 1.0) - solve_uv(1.0 - eps, 1.0)) / (2.0 * eps),
        (solve_uv(1.0, 1.0 + eps) - solve_uv(1.0, 1.0 - eps)) / (2.0 * eps),
    ])
    print("\n[3] 例题 20.3：隐函数定理方程组校验:")
    print(f"    det(∂F/∂(u,v)) = {Fu0.det()} ≠ 0 | J_g(1,1) = {Jg_sym.tolist()} | 牛顿中心差分误差 = {np.max(np.abs(Jg_num - np.array(Jg_sym.tolist(), dtype=float))):.2e}")

    # 4. 多元链式法则公式 (20.4) 符号校验
    z1, z2, z3 = sp.symbols("z1 z2 z3", real=True)
    g_map = sp.Matrix([x * y, x**2 - y, sp.exp(x + y)])
    f_map = sp.Matrix([z1**2 + z2 * z3, sp.sin(z1) + z3**2])
    h_comp = f_map.subs({z1: g_map[0], z2: g_map[1], z3: g_map[2]})
    Jh_chain = f_map.jacobian([z1, z2, z3]).subs({z1: g_map[0], z2: g_map[1], z3: g_map[2]}) * g_map.jacobian([x, y])
    print(f"\n[4] 多元链式法则 J_(f∘g)(x) == J_f(g(x)) J_g(x) 校验: {sp.simplify(h_comp.jacobian([x, y]) - Jh_chain) == sp.zeros(2, 2)}")
    print("=" * 86)


def plot_gradient_contours_and_saddle() -> None:
    """绘制图 1：f(x,y)=x^3-3xy+y^3 的 3D 曲面（鞍点+谷底）+ 2D 等高线与梯度场。"""
    apply_style()
    fig = plt.figure(figsize=(15.4, 6.5))
    ax1 = fig.add_subplot(1, 2, 1, projection="3d")
    ax2 = fig.add_subplot(1, 2, 2)

    xs3 = np.linspace(-0.75, 1.68, 85)
    ys3 = np.linspace(-0.75, 1.68, 85)
    X3, Y3 = np.meshgrid(xs3, ys3)
    Z3 = X3**3 - 3.0 * X3 * Y3 + Y3**3
    Z3_mask = np.where((Z3 >= -1.6) & (Z3 <= 3.4), Z3, np.nan)
    ax1.plot_surface(X3, Y3, Z3_mask, cmap="coolwarm", alpha=0.76, rstride=2, cstride=2,
                     edgecolor="#475569", linewidth=0.18, antialiased=True, vmin=-1.3, vmax=3.0)

    t_up = np.linspace(-0.72, 0.72, 100)
    ax1.plot(t_up, -t_up, 3.0 * t_up**2 + 0.03, color=PALETTE["red"], linewidth=3.0,
             label=r"鞍点上升主轴 $\mathbf{q}_+ \propto (1,-1)^\top$ ($\lambda_1=+3$)", zorder=10)
    t_dn = np.linspace(-0.35, 1.32, 120)
    ax1.plot(t_dn, t_dn, 2.0 * t_dn**3 - 3.0 * t_dn**2 + 0.03, color=PALETTE["blue"], linewidth=3.0,
             label=r"鞍点下降主轴 $\mathbf{q}_- \propto (1,1)^\top$ ($\lambda_2=-3$)", zorder=10)
    ax1.scatter([0.0], [0.0], [0.04], color="#dc2626", s=88, edgecolors="white", linewidth=1.2, zorder=15)
    ax1.scatter([1.0], [1.0], [-0.96], color="#15803d", s=92, edgecolors="white", linewidth=1.2, zorder=15)
    ax1.plot([0.0, 0.0], [0.0, 0.0], [0.04, 2.35], color="#dc2626", linestyle=":", linewidth=1.6, zorder=14)
    ax1.plot([1.0, 1.0], [1.0, 1.0], [-0.96, 1.55], color="#15803d", linestyle=":", linewidth=1.6, zorder=14)
    ax1.text(0.0, 0.0, 2.48, "严格鞍点 $(0,0,0)$\n（海森不定 $\\lambda=\\pm 3$）", color="#b91c1c", fontsize=8.2,
             fontweight="bold", ha="center", va="bottom",
             bbox=dict(boxstyle="round,pad=0.20", facecolor="#fef2f2", edgecolor="#dc2626", alpha=0.95), zorder=20)
    ax1.text(1.05, 1.05, 1.68, "严格局部极小 $(1,1,-1)$\n（海森正定 $\\lambda=3,9$）", color="#15803d", fontsize=8.2,
             fontweight="bold", ha="center", va="bottom",
             bbox=dict(boxstyle="round,pad=0.20", facecolor="#f0fdf4", edgecolor="#16a34a", alpha=0.95), zorder=20)
    ax1.set_xlim(-0.80, 1.72); ax1.set_ylim(-0.80, 1.72); ax1.set_zlim(-1.5, 3.6)
    ax1.set_xlabel("$x$", fontsize=10, labelpad=6); ax1.set_ylabel("$y$", fontsize=10, labelpad=6); ax1.set_zlabel("$f(x, y)$", fontsize=10, labelpad=6)
    ax1.view_init(elev=28, azim=-36); ax1.legend(loc="upper left", fontsize=7.6, framealpha=0.95)
    ax1.set_title(r"3D 地形全景：$f(x,y)=x^3-3xy+y^3$ 的鞍点与极小谷底", fontsize=10.5, fontweight="bold", pad=6)

    xs, ys = np.linspace(SURF_LIM[0], SURF_LIM[1], GRID_N), np.linspace(SURF_LIM[0], SURF_LIM[1], GRID_N)
    X, Y = np.meshgrid(xs, ys)
    Z = X**3 - 3.0 * X * Y + Y**3
    levels = np.array([-0.92, -0.75, -0.5, -0.25, -0.08, 0.0, 0.15, 0.4, 0.8, 1.4, 2.2, 3.3])
    ax2.contourf(X, Y, Z, levels=levels, cmap="coolwarm", alpha=0.38, extend="both")
    cs = ax2.contour(X, Y, Z, levels=levels, colors="#334155", linewidths=1.05, alpha=0.82)
    ax2.clabel(cs, levels=[-0.75, -0.25, 0.0, 0.4, 1.4], inline=True, fontsize=7.8, fmt="%.2g")
    ax2.contour(X, Y, Z, levels=[0.0], colors=["#0f172a"], linewidths=2.0, linestyles="--")

    xq, yq = np.linspace(-0.95, 1.85, 13), np.linspace(-0.95, 1.85, 13)
    XQ, YQ = np.meshgrid(xq, yq)
    GX, GY = 3.0 * XQ**2 - 3.0 * YQ, 3.0 * YQ**2 - 3.0 * XQ
    G_norm = np.hypot(GX, GY)
    mask = G_norm > 0.25
    scale_len = np.where(mask, np.log1p(G_norm) / (G_norm + 1e-12), 0.0)
    ax2.quiver(XQ[mask], YQ[mask], GX[mask] * scale_len[mask], GY[mask] * scale_len[mask],
               color="#1d4ed8", alpha=0.72, scale=22.0, width=0.0042, headwidth=3.6, zorder=4,
               label=r"梯度向量场 $\nabla f(x,y)$（处处垂直等高线！）")
    q_up, q_dn = np.array([1.0, -1.0]) / np.sqrt(2.0) * 0.42, np.array([1.0, 1.0]) / np.sqrt(2.0) * 0.42
    for v_vec, col in [(q_up, PALETTE["red"]), (-q_up, PALETTE["red"]), (q_dn, PALETTE["blue"]), (-q_dn, PALETTE["blue"])]:
        ax2.annotate("", xy=v_vec, xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=col, lw=2.4), zorder=8)
    ax2.scatter([0.0], [0.0], color="#dc2626", s=82, edgecolors="white", linewidth=1.2, zorder=9, label="严格鞍点 $(0,0)$（等高线交叉）")
    ax2.scatter([1.0], [1.0], color="#15803d", s=88, edgecolors="white", linewidth=1.2, zorder=9, label="严格局部极小 $(1,1)$（椭圆闭合圈）")
    ax2.text(0.03, 0.03,
             "几何铁律：\n"
             r"1. 梯度 $\nabla f$ 处处垂直等高线且指向最快上升方向；" + "\n"
             r"2. 鞍点处等高线呈交叉分水岭，红轴上升($\lambda=+3$)、蓝轴下降($\lambda=-3$)；" + "\n"
             r"3. 局部极小处 $\mathbf{H}_f \succ \mathbf{O}$，等高线收缩为同心椭圆，梯度全向外辐射！",
             transform=ax2.transAxes, ha="left", va="bottom", fontsize=7.6, color=PALETTE["dark"], linespacing=1.38,
             bbox=dict(boxstyle="round,pad=0.22", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.95), zorder=10)
    ax2.set_xlim(SURF_LIM); ax2.set_ylim(SURF_LIM); ax2.set_aspect("equal")
    ax2.set_xlabel("$x$", fontsize=10.3); ax2.set_ylabel("$y$", fontsize=10.3); ax2.legend(loc="upper left", fontsize=7.5, framealpha=0.95)
    ax2.set_title(r"2D 等高线、梯度向量场与驻点海森特征主轴", fontsize=10.5, fontweight="bold", pad=8)

    fig.suptitle(r"第 20 章核心直觉（一）：梯度正交于等高线与海森矩阵刻画驻点局部地形", fontsize=13.4, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch20_gradient_contours_and_saddle.png")
    plt.close(fig)


def plot_nondiff_and_ift() -> None:
    """绘制图 2：非可微 3D 反例 + 隐函数定理在单位圆上的正则/奇异点几何对比。"""
    apply_style()
    fig = plt.figure(figsize=(15.4, 6.4))
    ax1 = fig.add_subplot(1, 2, 1, projection="3d")
    ax2 = fig.add_subplot(1, 2, 2)

    R, TH = np.meshgrid(np.linspace(0.0, 1.15, NONDIFF_NR), np.linspace(0.0, 2.0 * np.pi, NONDIFF_NT))
    X_nd, Y_nd, Z_nd = R * np.cos(TH), R * np.sin(TH), R * (np.cos(TH) ** 2) * np.sin(TH)
    ax1.plot_surface(X_nd, Y_nd, Z_nd, cmap="viridis", alpha=0.80, rstride=3, cstride=2, edgecolor="#334155", linewidth=0.18, antialiased=True)
    xp, yp = np.meshgrid([-1.05, 1.05], [-1.05, 1.05])
    ax1.plot_surface(xp, yp, np.zeros_like(xp), color="#cbd5e1", alpha=0.28, edgecolor="#64748b", linewidth=0.8)
    t_ax = np.linspace(-1.05, 1.05, 60)
    ax1.plot(t_ax, np.zeros_like(t_ax), np.zeros_like(t_ax), color="#0f172a", linewidth=2.4,
             label=r"坐标轴 $x,y$：$f\equiv 0 \Rightarrow f_x(0,0)=f_y(0,0)=0$", zorder=9)
    ax1.plot(np.zeros_like(t_ax), t_ax, np.zeros_like(t_ax), color="#0f172a", linewidth=2.4, zorder=9)
    t_diag = np.linspace(-0.82, 0.82, 60)
    ax1.plot(t_diag, t_diag, 0.5 * t_diag, color=PALETTE["red"], linewidth=3.2,
             label=r"沿 $y=x$ 直线：$f(t,t)=\frac{1}{2}t$ 刺穿平面 $z=0$！", zorder=11)
    ax1.scatter([0.0], [0.0], [0.0], color=PALETTE["red"], s=75, edgecolors="white", linewidth=1.1, zorder=12)
    ax1.text(0.65, 0.72, 0.58, "虽处处方向导数存在，\n但曲面在原点捏成褶皱，\n绝无统一切平面！",
             color="#b91c1c", fontsize=8.0, fontweight="bold", ha="center",
             bbox=dict(boxstyle="round,pad=0.20", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.94))
    ax1.set_xlim(-1.15, 1.15); ax1.set_ylim(-1.15, 1.15); ax1.set_zlim(-0.55, 0.65)
    ax1.set_xticks([-1.0, -0.5, 0.0, 0.5, 1.0]); ax1.set_yticks([-1.0, -0.5, 0.0, 0.5, 1.0])
    ax1.set_xlabel("$x$", fontsize=10, labelpad=5); ax1.set_ylabel("$y$", fontsize=10, labelpad=5); ax1.set_zlabel("$f(x, y)$", fontsize=10, labelpad=5)
    ax1.view_init(elev=27, azim=-58); ax1.legend(loc="upper left", fontsize=7.5, framealpha=0.94)
    ax1.set_title(r"经典反例 $f(x,y)=\frac{x^2 y}{x^2+y^2}$：方向导数全存在却不可微", fontsize=10.3, fontweight="bold", pad=6)

    ang = np.linspace(0.0, 2.0 * np.pi, 400)
    ax2.axhline(0, color="#cbd5e1", linewidth=1.0, zorder=1); ax2.axvline(0, color="#cbd5e1", linewidth=1.0, zorder=1)
    ax2.plot(np.cos(ang), np.sin(ang), color="#64748b", linewidth=2.0, linestyle="--", label=r"隐式方程水平集 $F(x,y)=x^2+y^2-1=0$", zorder=2)
    px, py = 0.6, 0.8
    ax2.add_patch(Rectangle((0.30, 0.48), 0.56, 0.56, facecolor="#dcfce7", edgecolor=PALETTE["green"], linewidth=1.8, alpha=0.55, zorder=3))
    x_loc = np.linspace(0.30, 0.86, 120)
    ax2.plot(x_loc, np.sqrt(1.0 - x_loc**2), color=PALETTE["green"], linewidth=3.2, zorder=5, label=r"正则点邻域内唯一隐函数 $y = g(x) = \sqrt{1-x^2}$")
    t_tan = np.linspace(0.18, 1.02, 40)
    ax2.plot(t_tan, py - 0.75 * (t_tan - px), color=PALETTE["blue"], linewidth=2.0, linestyle="-.", zorder=6, label=r"隐导数切线 $g'(x_0) = -F_x/F_y = -3/4$")
    ax2.scatter([px], [py], color="#15803d", s=85, edgecolors="white", linewidth=1.2, zorder=8)

    ax2.add_patch(Rectangle((0.80, -0.52), 0.34, 1.04, facecolor="#fee2e2", edgecolor=PALETTE["red"], linewidth=1.8, linestyle="--", alpha=0.55, zorder=3))
    ang_sing = np.linspace(-0.50, 0.50, 120)
    ax2.plot(np.cos(ang_sing), np.sin(ang_sing), color=PALETTE["red"], linewidth=3.2, zorder=5, label=r"奇异点邻域双分支折返（$y=\pm\sqrt{1-x^2}$ 不单值！）")
    ax2.plot([1.0, 1.0], [-0.58, 0.58], color="#991b1b", linewidth=1.9, linestyle=":", zorder=6)
    ax2.scatter([1.0], [0.0], color=PALETTE["red"], s=85, edgecolors="white", linewidth=1.2, zorder=8)

    ax2.annotate("正则点 $(0.6, 0.8)$：$F_y = 1.6 \\neq 0$\n存在唯一 $C^1$ 隐函数 $y=g(x)$",
                 xy=(0.55, 0.81), xytext=(-0.84, 0.18), fontsize=8.0, fontweight="bold", color="#15803d",
                 bbox=dict(boxstyle="round,pad=0.22", facecolor="#f0fdf4", edgecolor=PALETTE["green"], alpha=0.96),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["green"], lw=1.6, connectionstyle="arc3,rad=-0.12"))
    ax2.annotate("奇异点 $(1, 0)$：$F_y = 0$！\n垂直切线导致上下折返，\n$y$ 无法表为 $x$ 的单值函数！\n（但 $F_x=2\\neq 0$，可解 $x=\\sqrt{1-y^2}$）",
                 xy=(1.0, -0.15), xytext=(-0.98, -1.24), fontsize=7.9, fontweight="bold", color="#b91c1c",
                 bbox=dict(boxstyle="round,pad=0.22", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.96),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.6, connectionstyle="arc3,rad=0.14"))
    ax2.set_xlim(-1.32, 1.36); ax2.set_ylim(-1.42, 1.72); ax2.set_aspect("equal")
    ax2.set_xlabel("$x$", fontsize=10.3); ax2.set_ylabel("$y$", fontsize=10.3); ax2.legend(loc="upper left", fontsize=7.3, framealpha=0.96)
    ax2.set_title(r"隐函数定理几何本质：正则点 ($F_y \neq 0$) vs 奇异点 ($F_y = 0$)", fontsize=10.3, fontweight="bold", pad=8)

    fig.suptitle(r"第 20 章核心直觉（二）：多维可微的严格门槛（非可微反例）与隐函数定理几何图解", fontsize=13.4, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch20_nondiff_counterexample_and_ift.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_gradient_contours_and_saddle()
    plot_nondiff_and_ift()
```

---

## 7. 本章小结与分级刻意练习

### 核心脉络与 4 条记忆锚点
1. **Fréchet 全微分 = 最佳局部线性逼近**：偏导存在、甚至所有 $360^\circ$ 方向导数全存在均**不能**推出可微（必背反例 $f(x,y)=\frac{x^2 y}{x^2+y^2}$！）；$C^1$（偏导连续）是工程与论文里最稳妥的充分条件，其线性逼近矩阵唯一锁定为**雅可比矩阵 $\mathbf{J}_{\mathbf{f}}$**。
2. **梯度与链式法则**：梯度 $\nabla f = \mathbf{J}_f^\top$ 处处垂直等值面且直指最快上升方向（Cauchy-Schwarz 取等）；多元链式法则把复合函数求导化为纯粹的雅可比矩阵乘法 $\mathbf{J}_{\mathbf{f}\circ\mathbf{g}} = \mathbf{J}_{\mathbf{f}}\mathbf{J}_{\mathbf{g}}$；向量值映射不存在中值等式，必须使用谱范数版**多元中值不等式**（20.5）。
3. **Schwarz 对称与海森地形体检**：二阶偏导连续保证海森矩阵 $\mathbf{H}_f$ 恒为**实对称矩阵**（缺连续性有 Peano 反例 $g_{xy}=-1\neq +1=g_{yx}$！）；在驻点 $\nabla f=\mathbf{0}$ 处，正定 $\implies$ 严格极小、负定 $\implies$ 严格极大、不定 $\implies$ 严格鞍点、奇异半正定则二阶判据失效！
4. **反函数与隐函数定理 = 线性化可逆 $\implies$ 非线性局部可逆/可解**：只要 $\det\mathbf{J}_{\mathbf{f}}(\mathbf{x}_0)\neq 0$，借助 $\frac{1}{2}$-压缩迭代与 $\mathbb{R}^n$ 完备性必存在局部 $C^1$ 逆映射；由此 5 行即导出隐函数定理与万能隐导数公式 $\mathbf{J}_{\mathbf{g}} = -[\partial_{\mathbf{y}}\mathbf{F}]^{-1}\partial_{\mathbf{x}}\mathbf{F}$（切记：局部可逆不保证全局单射！）。

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题
1. **五大多元微积分高频陷阱体检**（判断正误，假命题必须给出反例！）：
   - （a）若二元函数 $f(x, y)$ 在 $(0, 0)$ 处连续，且两个偏导数 $f_x(0,0), f_y(0,0)$ 均存在，则 $f$ 在 $(0, 0)$ 必可微；
   - （b）若 $f \in C^2(\mathbb{R}^n)$ 在驻点 $\mathbf{x}_0$ 满足海森矩阵 $\mathbf{H}_f(\mathbf{x}_0) \succeq \mathbf{O}$（半正定），则 $\mathbf{x}_0$ 必定是 $f$ 的局部极小点；
   - （c）若 $C^1$ 映射 $\mathbf{f}: \mathbb{R}^n \to \mathbb{R}^n$ 在 $\mathbb{R}^n$ 上每一点都满足 $\det\mathbf{J}_{\mathbf{f}}(\mathbf{x}) \neq 0$，则 $\mathbf{f}$ 在全局 $\mathbb{R}^n$ 上必定是单射；
   - （d）若 $C^1$ 标量函数 $f: \mathbb{R}^n \to \mathbb{R}$ 在全空间满足 $\|\nabla f(\mathbf{x})\|_2 \le L$，则 $f$ 在 $\mathbb{R}^n$ 上必为全局 $L$-Lipschitz 连续函数；
   - （e）若可微映射 $\mathbf{f}: \mathbb{R}^n \to \mathbb{R}^n$ 在开集 $U$ 上满足 $\mathbf{J}_{\mathbf{f}}(\mathbf{x}) \equiv \mathbf{O}$ 且 $U$ 连通，则 $\mathbf{f}$ 在 $U$ 上必为常值映射！
2. **偏导与梯度布局自查**：对标量二次型 $f(\mathbf{x}) = \frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{x} + \mathbf{b}^\top\mathbf{x} + c$（$\mathbf{A}\in\mathbb{R}^{n\times n}$ **不一定对称！**），直接利用 Fréchet 定义展开 $f(\mathbf{x}+\mathbf{h}) - f(\mathbf{x})$，一口气导出 $\nabla f(\mathbf{x})$ 与 $\mathbf{H}_f(\mathbf{x})$，特别注意当 $\mathbf{A}$ 非对称时的正确形式！

#### 🟡 计算与手推证明题
3. **多元链式法则实战（极坐标拉普拉斯算子预告 Ch 22！）**：
   设 $u(x, y) \in C^2(\mathbb{R}^2)$，作极坐标代换 $x = r\cos\theta,\; y = r\sin\theta$（$r > 0$），记 $v(r, \theta) := u(r\cos\theta, r\sin\theta)$。严格使用多元链式法则推导：
   $$\frac{\partial^2 u}{\partial x^2} + \frac{\partial^2 u}{\partial y^2} = \frac{\partial^2 v}{\partial r^2} + \frac{1}{r}\frac{\partial v}{\partial r} + \frac{1}{r^2}\frac{\partial^2 v}{\partial \theta^2}$$
4. **Euler 齐次函数定理（Euler's Homogeneous Function Theorem）**：
   称可微函数 $f: \mathbb{R}^n \setminus \{\mathbf{0}\} \to \mathbb{R}$ 为 **$k$ 次正齐次函数**，若对一切 $t > 0$ 与 $\mathbf{x} \neq \mathbf{0}$ 均有 $f(t\mathbf{x}) = t^k f(\mathbf{x})$。利用多元链式法则证明：
   $$\mathbf{x}^\top \nabla f(\mathbf{x}) = k\,f(\mathbf{x})$$
   并验证其逆命题在 $f\in C^1$ 时同样成立（提示：对 $\psi(t) := t^{-k}f(t\mathbf{x})$ 求导！）。
5. **反函数定理求局部逆导数矩阵**：
   考虑映射 $\mathbf{f}(x, y) = (x^2 - y^2,\; 2xy)^\top$（本质是复平方 $z\mapsto z^2$！）。验证在 $(x_0, y_0) = (2, 1)$ 处 $\det\mathbf{J}_{\mathbf{f}}(2, 1) \neq 0$，无需显式解出根式逆函数，直接调用反函数定理式（20.9）精确求出 $\mathbf{J}_{\mathbf{f}^{-1}}(3, 4)$！

#### 🔵 Python 探索与验证题
6. 打开 [`scripts/ch20_multivariate_calculus_jacobian_hessian_ift.py`](../scripts/ch20_multivariate_calculus_jacobian_hessian_ift.py)：
   - 在代码中实现**一阶和二阶有限中心差分验证器**：对任意 $f(\mathbf{x}) = \ln(\sum_{i=1}^n e^{x_i})$（Log-Sum-Exp 函数，Ch 57 主角），用中心差分数值计算梯度 $\nabla f$ 与海森矩阵 $\mathbf{H}_f$，与解析公式 $\nabla f = \mathbf{p}$（其中 $p_i = e^{x_i}/\sum e^{x_j}$）及 $\mathbf{H}_f = \mathrm{diag}(\mathbf{p}) - \mathbf{p}\mathbf{p}^\top$ 对比误差，并验证该海森矩阵恒为半正定（预示 $f$ 全局凸！）；
   - 将例题 20.3 的二维牛顿求解器从点 $(1, 1)$ 出发在网格 $[0.6, 1.4]\times[0.6, 1.4]$ 上逐点求解，绘制出隐函数 $u(x, y)$ 与 $v(x, y)$ 的 3D 光滑曲面，并在切平面处验证解析隐导数矩阵 $\mathbf{J}_{\mathbf{g}}(1,1)$ 的局部一阶逼近精度！

---

<details>
<summary><strong>点击查看全部练习的分步参考解答（请先独立思考后再展开）</strong></summary>

#### 练习 1 解答
- **（a）假！** 反例正是例题 20.2 中的 $f(x, y) = \frac{x^2 y}{x^2+y^2}$（$f(0,0)=0$）：原点连续、所有方向导数全存在，依然不可微！
- **（b）假！** 反例见 4.3 节：$f(x, y) = x^2 - y^4$ 或 $x^2 + y^3$ 在原点皆有 $\nabla f = \mathbf{0}$ 且 $\mathbf{H}_f = \mathrm{diag}(2, 0) \succeq \mathbf{O}$，但原点都是鞍点而非局部极小！
- **（c）假！** 反例见 4.4 节：$\mathbf{f}(x, y) = (e^x\cos y, e^x\sin y)^\top$ 处处满足 $\det\mathbf{J}_{\mathbf{f}} = e^{2x} > 0$，但 $\mathbf{f}(x, y+2\pi) = \mathbf{f}(x, y)$ 非全局单射！
- **（d）真！** 整个 $\mathbb{R}^n$ 是凸集，对任意 $\mathbf{a}, \mathbf{b}\in\mathbb{R}^n$ 套用推论 20.1（1）标量中值定理与 Cauchy-Schwarz：$|f(\mathbf{b})-f(\mathbf{a})| = |\nabla f(\boldsymbol{\xi})^\top(\mathbf{b}-\mathbf{a})| \le \|\nabla f(\boldsymbol{\xi})\|_2\|\mathbf{b}-\mathbf{a}\|_2 \le L\|\mathbf{b}-\mathbf{a}\|_2$！
- **（e）真！** 因为开集连通 $\iff$ 道路连通（实际上局部开球内用折线段连通！），沿任意开球内的线段套用多元中值不等式（20.5）知 $\mathbf{f}$ 在每个开球内局部常值；取 $\mathbf{x}_0\in U$，集合 $\{\mathbf{x}\in U : \mathbf{f}(\mathbf{x})=\mathbf{f}(\mathbf{x}_0)\}$ 与其补集均为开集，由 $U$ 连通必等于整个 $U$！

#### 练习 2 解答
直接按 Fréchet 定义展开：
$$f(\mathbf{x}+\mathbf{h}) - f(\mathbf{x}) = \frac{1}{2}(\mathbf{x}+\mathbf{h})^\top\mathbf{A}(\mathbf{x}+\mathbf{h}) + \mathbf{b}^\top(\mathbf{x}+\mathbf{h}) - \frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{x} - \mathbf{b}^\top\mathbf{x} = \frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{h} + \frac{1}{2}\mathbf{h}^\top\mathbf{A}\mathbf{x} + \mathbf{b}^\top\mathbf{h} + \frac{1}{2}\mathbf{h}^\top\mathbf{A}\mathbf{h}$$
因标量转置不变，$\frac{1}{2}\mathbf{x}^\top\mathbf{A}\mathbf{h} = \frac{1}{2}\mathbf{h}^\top\mathbf{A}^\top\mathbf{x}$；同时二次项无损对称化（Ch 16）为 $\frac{1}{2}\mathbf{h}^\top\!\left(\frac{\mathbf{A}+\mathbf{A}^\top}{2}\right)\mathbf{h}$。整理得：
$$f(\mathbf{x}+\mathbf{h}) - f(\mathbf{x}) = \left(\frac{\mathbf{A}+\mathbf{A}^\top}{2}\mathbf{x} + \mathbf{b}\right)^\top\mathbf{h} + \frac{1}{2}\mathbf{h}^\top\!\left(\frac{\mathbf{A}+\mathbf{A}^\top}{2}\right)\mathbf{h}$$
立得 **$\nabla f(\mathbf{x}) = \frac{1}{2}(\mathbf{A}+\mathbf{A}^\top)\mathbf{x} + \mathbf{b}$**，**$\mathbf{H}_f(\mathbf{x}) = \frac{1}{2}(\mathbf{A}+\mathbf{A}^\top)$**！（唯有当 $\mathbf{A}$ 对称时才简化为 $\mathbf{A}\mathbf{x}+\mathbf{b}$ 与 $\mathbf{A}$！）$\blacksquare$

#### 练习 3 解答
由多元链式法则，一阶偏导为：
$$v_r = u_x\cos\theta + u_y\sin\theta, \qquad v_\theta = -r u_x\sin\theta + r u_y\cos\theta$$
继续求二阶偏导：
$$v_{rr} = u_{xx}\cos^2\theta + 2u_{xy}\sin\theta\cos\theta + u_{yy}\sin^2\theta$$
$$v_{\theta\theta} = (-r u_x\cos\theta - r u_y\sin\theta) + r^2(u_{xx}\sin^2\theta - 2u_{xy}\sin\theta\cos\theta + u_{yy}\cos^2\theta) = -r v_r + r^2(u_{xx}\sin^2\theta - 2u_{xy}\sin\theta\cos\theta + u_{yy}\cos^2\theta)$$
将第二式除以 $r^2$ 并与第一式相加，交叉项 $2u_{xy}\sin\theta\cos\theta$ 精确抵消，$\cos^2\theta+\sin^2\theta=1$，立得：
$$v_{rr} + \frac{1}{r}v_r + \frac{1}{r^2}v_{\theta\theta} = u_{xx} + u_{yy}$$
证毕！$\blacksquare$

#### 练习 4 解答
- **$(\Rightarrow)$**：固定 $\mathbf{x}\neq\mathbf{0}$，对恒等式 $f(t\mathbf{x}) = t^k f(\mathbf{x})$ 两边关于 $t > 0$ 求导（左侧应用多元链式法则），得 $\nabla f(t\mathbf{x})^\top\mathbf{x} = k t^{k-1} f(\mathbf{x})$。令 $t = 1$ 立得 $\mathbf{x}^\top\nabla f(\mathbf{x}) = k f(\mathbf{x})$！
- **$(\Leftarrow)$**：设对一切非零点满足 $\mathbf{y}^\top\nabla f(\mathbf{y}) = k f(\mathbf{y})$。对固定 $\mathbf{x}\neq\mathbf{0}$，令 $\psi(t) := t^{-k}f(t\mathbf{x})$（$t>0$），求导：
  $$\psi'(t) = -k t^{-k-1} f(t\mathbf{x}) + t^{-k}\nabla f(t\mathbf{x})^\top\mathbf{x} = t^{-k-1}\Big((t\mathbf{x})^\top\nabla f(t\mathbf{x}) - k f(t\mathbf{x})\Big) \equiv 0$$
  故 $\psi(t) \equiv \psi(1) = f(\mathbf{x}) \implies f(t\mathbf{x}) = t^k f(\mathbf{x})$！$\blacksquare$

#### 练习 5 解答
$\mathbf{f}(2, 1) = (4 - 1, 2\cdot 2\cdot 1)^\top = (3, 4)^\top$。一般雅可比矩阵为 $\mathbf{J}_{\mathbf{f}}(x, y) = \begin{bmatrix}2x & -2y \\ 2y & 2x\end{bmatrix}$，在 $(2, 1)$ 处取值 $\mathbf{J}_{\mathbf{f}}(2, 1) = \begin{bmatrix}4 & -2 \\ 2 & 4\end{bmatrix}$，行列式 $\det = 16 + 4 = 20 \neq 0$！由反函数定理式（20.9）：
$$\mathbf{J}_{\mathbf{f}^{-1}}(3, 4) = \big[\mathbf{J}_{\mathbf{f}}(2, 1)\big]^{-1} = \frac{1}{20}\begin{bmatrix}4 & 2 \\ -2 & 4\end{bmatrix} = \begin{bmatrix} \frac{1}{5} & \frac{1}{10} \\ -\frac{1}{10} & \frac{1}{5} \end{bmatrix}$$
证毕！$\blacksquare$

#### 练习 6 解答
对任意 $\mathbf{v}\in\mathbb{R}^n$，Log-Sum-Exp 的海森二次型为 $\mathbf{v}^\top(\mathrm{diag}(\mathbf{p}) - \mathbf{p}\mathbf{p}^\top)\mathbf{v} = \sum p_i v_i^2 - (\sum p_i v_i)^2 = \sum p_i(v_i - \bar{v})^2 \ge 0$（其中 $\bar{v} = \sum p_i v_i$），严格半正定（且零空间仅为一维全 $1$ 直线 $\mathrm{span}\{\mathbf{1}\}$）！中心差分（步长 $h=10^{-5}$）与解析梯度/海森的误差通常低于 $10^{-9}$。

</details>
