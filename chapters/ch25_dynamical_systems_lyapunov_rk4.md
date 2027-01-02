# 第 25 章 线性与非线性动力系统、稳定性与数值求解

---

## 1. 章节导读与知识坐标

### 前置依赖
- **第 07 章**：一元泰勒展开与余项估计（支撑数值求解器的局部截断误差分析）；
- **第 15 章**：特征值、**Jordan 标准型**与**矩阵指数 $e^{t\mathbf{A}}$** 的收敛、求导与群性质；
- **第 16 章**：实对称正定矩阵 $\mathbb{S}_{++}^n$、二次型与 Rayleigh 商界；
- **第 18 章**：连续时间 **Lyapunov 矩阵方程 $\mathbf{A}^\top\mathbf{P}+\mathbf{P}\mathbf{A}=-\mathbf{Q}$** 的唯一解条件；
- **第 19–20 章**：紧球面极值定理（EVT）与雅可比矩阵 $\mathbf{J}_{\mathbf{f}}$ 的局部线性化；
- **第 24 章**：Picard-Lindelöf 存在唯一性、Grönwall 不等式与高阶 ODE。

### 本章核心问题
1. **如何用线性代数一次性看穿所有线性动力系统？** 任意高阶 ODE 都等价于一阶向量组 $\dot{\mathbf{x}} = \mathbf{A}\mathbf{x}$。它的唯一解 $e^{t\mathbf{A}}\mathbf{x}_0$ 在二维相平面上为何仅靠**迹 $\tau=\mathrm{tr}(\mathbf{A})$ 与行列式 $\Delta=\det(\mathbf{A})$** 就能精准划分出节点、焦点、中心、鞍点 6 大相图？为什么出现纯虚特征值的亏损 Jordan 块会破坏稳定性？
2. **解不出解析解的非线性系统，如何严格证明它“稳得住”？** 面对复杂的非线性自治系统 $\dot{\mathbf{x}}=\mathbf{f}(\mathbf{x})$，如何既用**雅可比线性化（Lyapunov 第一法）**做局部体检，又用**广义能量碗（Lyapunov 第二法 / 直接法）**在根本不解方程的情况下铁板钉钉地证明稳定性与渐近稳定性？（以及何时线性化会彻底撒谎？）
3. **计算机步进解 ODE，为什么步子迈大一点连 4 阶 RK4 也会爆炸？** 显式 Euler、中点 RK2、经典四阶 **Runge-Kutta（RK4）** 与隐式 Euler 的局部与全局精度是如何推导的？在面对多时间尺度的**刚性方程（Stiff ODE）**时，复平面**绝对稳定性区域 $|R(z)|\le 1$** 究竟怎样决定了求解器的生死？

### 本章知识清单
- 高阶标量 ODE 降阶为一阶伴随矩阵向量组；
- 线性系统 $\dot{\mathbf{x}}=\mathbf{A}\mathbf{x}+\mathbf{b}(t)$ 的**矩阵指数解 $e^{t\mathbf{A}}\mathbf{x}_0$**、Duhamel 非齐次公式与**谱稳定性定理（Hurwitz 判据 + 亏损 Jordan 块边界）**；
- 二维相平面 6 大平衡点全景分类与**迹-行列式 $(\tau, \Delta)$ 判别图谱**；
- **Lyapunov 稳定性严格 $\varepsilon$-$\delta$ 定义**（稳定 / 渐近稳定 / 指数稳定 / 不稳定）；
- **Lyapunov 直接法（第二法）完整 $\varepsilon$-$\delta$ 紧球面证明**、LaSalle 不变集直觉与**线性系统 Lyapunov 方程定理**（显式积分构造 $\mathbf{P}=\int_0^\infty e^{t\mathbf{A}^\top}\mathbf{Q}e^{t\mathbf{A}}\,dt$，**正式闭环 Ch 18 伏笔！**）；
- **雅可比线性化定理（Lyapunov 第一法）完整无跳步证明**及**非双曲中心失灵经典反例**；
- 单步数值求解器完整剖析：**局部截断误差（LTE）$\to$ 全局误差（GTE）**、显式 Euler（$O(h)$）、隐式 Euler（$O(h)$）、中点 RK2（$O(h^2)$ 完整泰勒证明）、经典 **RK4（$O(h^4)$）**，以及**刚性方程与复平面绝对稳定性区域 $|R(z)|\le 1$（显式受限 vs 隐式 A-稳定/L-稳定）**！

---

## 2. 从已知出发（平滑过渡）

在第 24 章，我们学会了解单条标量方程 $y'=f(t,y)$ 与高阶常系数方程。但真实世界里的变量几乎总是**成群结队、彼此耦合演化**的：捕食者与猎物相互牵制、多体弹簧振子彼此拉扯、连续时间梯度流 $\dot{\mathbf{x}}(t) = -\nabla f(\mathbf{x}(t))$ 在 $\mathbb{R}^n$ 高维空间里同步更新所有坐标。

不仅如此，哪怕是一条孤零零的 $n$ 阶标量 ODE $y^{(n)} = F(t, y, y', \dots, y^{(n-1)})$，只要引入状态向量 $\mathbf{x}(t) := \big(y(t),\, y'(t),\, \dots,\, y^{(n-1)}(t)\big)^\top \in \mathbb{R}^n$，它立刻无缝降阶为**一阶 $n$ 维向量动力系统**：
$$\dot{\mathbf{x}}(t) \;:=\; \frac{d\mathbf{x}}{dt} \;=\; \begin{bmatrix} x_2 \\ x_3 \\ \vdots \\ F(t, x_1, \dots, x_n) \end{bmatrix} \;=\; \mathbf{f}\big(t,\, \mathbf{x}(t)\big)$$
（当原方程为常系数线性齐次方程时，$\mathbf{f}(\mathbf{x}) = \mathbf{A}\mathbf{x}$ 中的 $\mathbf{A}$ 正是熟悉的**伴随矩阵 Companion Matrix**！）
正因如此，**一阶自治向量系统 $\dot{\mathbf{x}} = \mathbf{f}(\mathbf{x})$** 成为了整个现代动力系统理论的统一标准舞台。而我们在第 15 章提前锻造好的**矩阵指数 $e^{t\mathbf{A}}$** 与第 18 章的 **Lyapunov 矩阵方程**，今天终于迎来了它们大放异彩的主战场！

---

## 3. 核心直觉与几何图像（Intuition First）

### 直觉一：相平面（Phase Plane）是“把时间藏进箭头，直接俯瞰状态空间的流场”
对于二维自治系统 $\dot{x}_1 = f_1(x_1, x_2),\; \dot{x}_2 = f_2(x_1, x_2)$，状态点 $\mathbf{x}(t)=(x_1(t), x_2(t))^\top$ 像一艘小船，在以 $(x_1, x_2)$ 为坐标的**相平面**上随水流 $\mathbf{f}(\mathbf{x})$ 漂移。
- 速度为零的点 $\mathbf{f}(\mathbf{x}^*)=\mathbf{0}$ 称为**平衡点（Equilibrium / Fixed Point）**——小船停在那里就纹丝不动；
- 当把微小的初始扰动扔在平衡点周围时，如果水流把小船全吸回中心，它就是**汇（稳定节点/焦点）**；全推走就是**源（不稳定节点/焦点）**；一个方向吸进来、另一个方向甩出去就是**鞍点**；绕着中心转永恒封闭圈就是**中心**！

### 直觉二：Lyapunov 直接法 = 在平衡点四周造一只“只下不上的能量碗”
物理学家早就发现：把一颗玻璃珠放在一只光滑大碗的碗底（平衡点），只要存在哪怕一丝摩擦阻力，珠子的总机械能 $V(\mathbf{x})$ 就只会严格单调递减（$\dot{V} < 0$），**你根本不需要解出玻璃珠扭来扭去的精确运动方程**，就能拍胸脯保证：珠子既不可能翻出碗沿（稳定！），而且最终一定乖乖停在碗底（渐近稳定！）！
俄国数学家 Aleksandr Lyapunov 把这个物理洞察提炼成了纯数学的**广义能量定理（Lyapunov 直接法）**：哪怕你的系统根本不是物理力学系统，只要你能亲手构造出一个在平衡点取唯一零最小值、且沿轨迹时间导数 $\dot{V}(\mathbf{x}) = \nabla V(\mathbf{x})^\top\mathbf{f}(\mathbf{x}) \le 0$（或 $< 0$）的正定“碗函数” $V(\mathbf{x})$，就能零求解直接锁死全局或局部稳定性！

### 直觉三：显式数值法是“闭着眼按当前坡度迈步”，刚性方程里迈大步就会左右撞墙爆炸
假设你在一条陡峭狭窄的山谷里（对应大负特征值 $\lambda = -50$，哪怕稍微偏离谷底就会被巨大的恢复力狠狠拉回去）：
- **显式 Euler** 站在当前点，只看脚下的切线斜率 $\mathbf{f}(\mathbf{x}_n)$ 就大步迈出 $h$。步子稍大，一步就直接跨过谷底冲到对面更高的半山腰，下一步斜率更大、被甩回这边更高的山顶……振幅呈几何级数正负翻飞爆炸！哪怕升级到 4 阶精度极高的 **RK4**，只要步长 $h$ 越过稳定极限 $2.785/|\lambda|$，同样躲不过爆炸命运！
- **隐式 Euler** 则强制要求“下一步落脚点 $\mathbf{x}_{n+1}$ 处的斜率回头指向我当前的位置”（$\mathbf{x}_{n+1} = \mathbf{x}_n + h\mathbf{f}(\mathbf{x}_{n+1})$）。这相当于先探测落脚点的回拉力再迈步，它像一套强力阻尼减震器，把任意大负特征值全都稳稳压缩在 $\left|\frac{1}{1-h\lambda}\right| < 1$ 内，这就是**无条件 A-稳定性**的几何奇迹！

---

## 4. 严谨定义、核心定理与无跳步推导（Rigorous Core）

### 4.1 线性动力系统、矩阵指数解与二维相平面全分类

考虑 $n$ 维常系数线性动力系统初值问题：
$$\dot{\mathbf{x}}(t) = \mathbf{A}\mathbf{x}(t) + \mathbf{b}(t), \qquad \mathbf{x}(0) = \mathbf{x}_0 \in \mathbb{R}^n \tag{25.1}$$
其中 $\mathbf{A}\in\mathbb{R}^{n\times n}$，$\mathbf{b}\in C(\mathbb{R}; \mathbb{R}^n)$。

**定理 25.1（矩阵指数解与 Duhamel 非齐次常数变易公式）**
1. 齐次系统 $\dot{\mathbf{x}} = \mathbf{A}\mathbf{x},\; \mathbf{x}(0)=\mathbf{x}_0$ 在全实轴 $t\in\mathbb{R}$ 上的**唯一解**是：
   $$\mathbf{x}(t) \;=\; e^{t\mathbf{A}}\mathbf{x}_0 \tag{25.2}$$
2. 一般非齐次系统（25.1）在 $t\in\mathbb{R}$ 上的**唯一解**由 **Duhamel 公式**给出：
   $$\mathbf{x}(t) \;=\; e^{t\mathbf{A}}\mathbf{x}_0 + \int_0^t e^{(t-s)\mathbf{A}}\mathbf{b}(s)\,ds \tag{25.3}$$

**【无跳步证明】**
回顾第 15 章矩阵指数性质：$\frac{d}{dt}(e^{t\mathbf{A}}) = \mathbf{A}e^{t\mathbf{A}} = e^{t\mathbf{A}}\mathbf{A}$，$(e^{t\mathbf{A}})^{-1} = e^{-t\mathbf{A}}$，且 $e^{\mathbf{O}}=\mathbf{I}_n$。
- **验证齐次解**：$\frac{d}{dt}(e^{t\mathbf{A}}\mathbf{x}_0) = \mathbf{A}(e^{t\mathbf{A}}\mathbf{x}_0)$ 且 $e^{0\mathbf{A}}\mathbf{x}_0 = \mathbf{x}_0$。因 $\mathbf{f}(\mathbf{x})=\mathbf{A}\mathbf{x}$ 全局 $\|\mathbf{A}\|_2$-Lipschitz，由第 24 章 Picard-Lindelöf 全局唯一性定理，解严格唯一！
- **推导 Duhamel 公式（矩阵积分因子！）**：把式（25.1）写成 $\dot{\mathbf{x}} - \mathbf{A}\mathbf{x} = \mathbf{b}(t)$，两边同时**左乘矩阵积分因子 $e^{-t\mathbf{A}}$**：
  $$\frac{d}{dt}\big(e^{-t\mathbf{A}}\mathbf{x}(t)\big) = e^{-t\mathbf{A}}\dot{\mathbf{x}}(t) - e^{-t\mathbf{A}}\mathbf{A}\mathbf{x}(t) = e^{-t\mathbf{A}}\mathbf{b}(t)$$
  两边从 $0$ 积分到 $t$，得 $e^{-t\mathbf{A}}\mathbf{x}(t) - \mathbf{x}_0 = \int_0^t e^{-s\mathbf{A}}\mathbf{b}(s)\,ds$。最后两边同左乘 $e^{t\mathbf{A}}$，并利用第 15 章同底可交换律 $e^{t\mathbf{A}}e^{-s\mathbf{A}} = e^{(t-s)\mathbf{A}}$，立得式（25.3）！$\blacksquare$

---

#### 线性系统的谱稳定性判据（正式调用 Ch 15 Jordan 标准型！）

**定理 25.2（线性系统稳定性完整谱判据）**
对于齐次线性系统 $\dot{\mathbf{x}} = \mathbf{A}\mathbf{x}$（平衡点 $\mathbf{x}^* = \mathbf{0}$）：
1. **全局渐近稳定（且指数稳定）**（即对一切 $\mathbf{x}_0$ 有 $\lim_{t\to+\infty}\mathbf{x}(t)=\mathbf{0}$）$\iff$ **$\mathbf{A}$ 是 Hurwitz 矩阵**：所有特征值严格位于复左半平面，即
   $$\forall\, i \in \{1,\dots,n\}, \qquad \mathrm{Re}(\lambda_i) < 0 \tag{25.4}$$
2. **Lyapunov 稳定（一切轨道有界：$\sup_{t\ge 0}\|e^{t\mathbf{A}}\|_2 < \infty$）** $\iff$ 所有特征值满足 $\mathrm{Re}(\lambda_i) \le 0$，**并且每一个落在虚轴上（$\mathrm{Re}(\lambda_i) = 0$）的特征值都是半单的**（即其几何重数等于代数重数 $m_g(\lambda_i) = m_a(\lambda_i)$，对应的 Jordan 块阶数全为 $1$！）。
3. **不稳定** $\iff$ 存在特征值 $\mathrm{Re}(\lambda_i) > 0$，**或者**存在虚轴特征值 $\mathrm{Re}(\lambda_i) = 0$ 带有阶数 $m \ge 2$ 的亏损 Jordan 块！

**【证明要点（直接衔接 Ch 15）】**
由第 15 章 Jordan 标准型 $\mathbf{A} = \mathbf{P}\mathbf{J}\mathbf{P}^{-1}$，有 $e^{t\mathbf{A}} = \mathbf{P}e^{t\mathbf{J}}\mathbf{P}^{-1}$，而 $m$ 阶 Jordan 块 $J_m(\lambda)$ 的矩阵指数闭式为：
$$e^{t J_m(\lambda)} = e^{\lambda t}\begin{bmatrix} 1 & t & \frac{t^2}{2!} & \cdots & \frac{t^{m-1}}{(m-1)!} \\ & 1 & t & \cdots & \frac{t^{m-2}}{(m-2)!} \\ & & \ddots & \ddots & \vdots \\ & & & 1 & t \\ & & & & 1 \end{bmatrix}$$
- 若所有 $\mathrm{Re}(\lambda_i) < 0$，指数衰减 $|e^{\lambda t}| = e^{\mathrm{Re}(\lambda)t}$ 碾压任何多项式因子 $t^k$，故存在 $C, \alpha > 0$ 使 $\|e^{t\mathbf{A}}\|_2 \le C e^{-\alpha t} \to 0$；
- 若存在虚轴特征值 $\mathrm{Re}(\lambda) = 0$（此时 $|e^{\lambda t}| \equiv 1$）：当且仅当 $m = 1$（无非对角 $t$ 项）时保持有界；一旦 $m \ge 2$，非对角元 $t e^{\lambda t}$ 模长为 $t \to +\infty$，轨道线性发散至无穷大（**临界亏损失稳**）！
- 若存在 $\mathrm{Re}(\lambda) > 0$，沿对应特征向量（或实部）轨道按 $e^{\mathrm{Re}(\lambda)t} \to +\infty$ 指数逃逸！$\blacksquare$

---

#### 二维线性相平面全分类：迹-行列式 $(\tau, \Delta)$ 黄金图谱

当 $n = 2$ 时，特征多项式完全由矩阵的**迹 $\tau := \mathrm{tr}(\mathbf{A}) = \lambda_1 + \lambda_2$** 与**行列式 $\Delta := \det(\mathbf{A}) = \lambda_1\lambda_2$** 唯一确定：
$$\lambda^2 - \tau\lambda + \Delta = 0 \;\implies\; \lambda_{1,2} = \frac{\tau \pm \sqrt{\tau^2 - 4\Delta}}{2}$$
仅需心算 $\tau$、$\Delta$ 与判别式 $D := \tau^2 - 4\Delta$ 的符号，即可 1 秒定位二维平衡点的全部几何相图：

| 相图类型 | $(\tau, \Delta)$ 充要条件 | 特征值形态 | 稳定性判定 |
| :--- | :--- | :--- | :--- |
| **1. 稳定节点（Sink）** | $\tau < 0,\; 0 < \Delta < \tau^2/4$ | 两个互异负实根 $\lambda_1 < \lambda_2 < 0$ | **渐近稳定**（沿慢轴切入原点） |
| **2. 不稳定节点（Source）** | $\tau > 0,\; 0 < \Delta < \tau^2/4$ | 两个互异正实根 $0 < \lambda_1 < \lambda_2$ | **不稳定**（沿快轴冲离原点） |
| **3. 鞍点（Saddle）** | $\Delta < 0$（$\tau$ 任意） | 一正一负实根 $\lambda_1 < 0 < \lambda_2$ | **不稳定**（沿稳定轴吸入、不稳定轴甩出） |
| **4. 稳定焦点（Stable Spiral）** | $\tau < 0,\; \Delta > \tau^2/4$ | 共轭复根 $\alpha\pm i\beta\;(\alpha < 0)$ | **渐近稳定**（向内螺旋盘绕收敛） |
| **5. 不稳定焦点（Unstable Spiral）** | $\tau > 0,\; \Delta > \tau^2/4$ | 共轭复根 $\alpha\pm i\beta\;(\alpha > 0)$ | **不稳定**（向外螺旋发散） |
| **6. 中心（Center）** | $\tau = 0,\; \Delta > 0$ | 纯虚共轭根 $\pm i\beta\;(\beta > 0)$ | **Lyapunov 稳定，但不渐近稳定**（封闭椭圆族） |
| *边界退化型* | $\Delta = \tau^2/4$ 或 $\Delta = 0$ | 重实根（星形节点 / 亏损退化节点）或零根（整条平衡线） | $\tau<0$ 渐近稳定；$\tau>0$ 不稳定 |

---

### 4.2 非线性系统稳定性：Lyapunov 直接法与雅可比线性化定理

现在考察一般非线性自治系统 $\dot{\mathbf{x}} = \mathbf{f}(\mathbf{x})$（$\mathbf{f}\in C^1(\Omega; \mathbb{R}^n)$），设 $\mathbf{x}^* \in \Omega$ 是其平衡点（$\mathbf{f}(\mathbf{x}^*) = \mathbf{0}$）。通过平移坐标 $\mathbf{z} := \mathbf{x} - \mathbf{x}^*$，不失一般性总可假定**平衡点位于原点 $\mathbf{x}^* = \mathbf{0}$**（$\mathbf{f}(\mathbf{0}) = \mathbf{0}$）。

**定义 25.1（Lyapunov 稳定、渐近稳定与不稳定——严格 $\varepsilon$-$\delta$ 语言）**
1. **Lyapunov 稳定（Stable）**：对任意给定的安全球半径 $\varepsilon > 0$，总存在一个初始收缩球半径 $\delta = \delta(\varepsilon) > 0$，使得只要初值满足 $\|\mathbf{x}(0)\|_2 < \delta$，解就对所有未来时刻 $t \ge 0$ 存在且**永远不逃出 $\varepsilon$-球**：
   $$\forall\, \varepsilon > 0,\;\exists\,\delta > 0,\quad \|\mathbf{x}(0)\|_2 < \delta \;\implies\; \|\mathbf{x}(t)\|_2 < \varepsilon \quad (\forall\, t \ge 0) \tag{25.5}$$
2. **渐近稳定（Asymptotically Stable）**：首先在原点 **Lyapunov 稳定**，并且存在吸引域半径 $r_0 > 0$ 使得只要 $\|\mathbf{x}(0)\|_2 < r_0$，必有 $\lim_{t\to+\infty}\mathbf{x}(t) = \mathbf{0}$！
   （⚠️ **易错陷阱 1**：“吸引 $\lim\mathbf{x}(t)=\mathbf{0}$”单独**不能**推出 Lyapunov 稳定！存在奇异非线性平面系统，所有轨道最终都回到原点，但靠近原点出发的轨道先绕一个半径为 $1$ 的巨圈才回来，故不满足 $\varepsilon$-$\delta$ 稳定！因此渐近稳定定义中“Lyapunov 稳定”不可省略！）
3. **不稳定（Unstable）**：不满足 Lyapunov 稳定。

---

#### 核武器一：Lyapunov 直接法（第二法）——无需求解的广义能量定理

设 $U\subseteq\Omega$ 是包含原点的开邻域，$V\in C^1(U; \mathbb{R})$ 称为**局部正定函数（Locally Positive Definite）**，如果：
$$V(\mathbf{0}) = 0, \qquad V(\mathbf{x}) > 0 \quad (\forall\,\mathbf{x}\in U\setminus\{\mathbf{0}\})$$
定义 $V$ 沿动力系统 $\dot{\mathbf{x}} = \mathbf{f}(\mathbf{x})$ 轨道的**轨道导数（Lie 导数 / Orbital Derivative）**——注意由第 20 章多元链式法则，根本无需解出 $\mathbf{x}(t)$ 就能直接算出来：
$$\dot{V}(\mathbf{x}) \;:=\; \left.\frac{d}{dt}V\big(\mathbf{x}(t)\big)\right|_{\mathbf{x}(t)=\mathbf{x}} \;=\; \nabla V(\mathbf{x})^\top\mathbf{f}(\mathbf{x}) \tag{25.6}$$

**定理 25.3（Lyapunov 直接法稳定性定理）**
设原点 $\mathbf{0}$ 是 $\dot{\mathbf{x}} = \mathbf{f}(\mathbf{x})$ 的平衡点，存在含原点的开邻域 $U$ 及局部正定函数 $V \in C^1(U; \mathbb{R})$（称为 **Lyapunov 函数**）：
1. **稳定判据**：若在 $U$ 内处处满足 $\dot{V}(\mathbf{x}) \le 0$，则原点是 **Lyapunov 稳定**的；
2. **渐近稳定判据**：若在 $U\setminus\{\mathbf{0}\}$ 内处处严格满足 $\dot{V}(\mathbf{x}) < 0$，则原点是**渐近稳定**的；
3. **全局渐近稳定**：若 $U = \mathbb{R}^n$、$\dot{V}(\mathbf{x}) < 0\;(\forall\,\mathbf{x}\neq\mathbf{0})$ 且 $V$ **径向无界**（$\|\mathbf{x}\|_2\to\infty \implies V(\mathbf{x})\to+\infty$），则原点**全局渐近稳定**！

**【零跳步完整 $\varepsilon$-$\delta$ 紧球面证明】**
1. **证 Lyapunov 稳定（$\dot{V} \le 0$）**：
   任给 $\varepsilon > 0$（不妨缩小 $\varepsilon$ 使闭球 $\overline{B_\varepsilon(\mathbf{0})} \subset U$）。
   考虑球面 $S_\varepsilon := \{\mathbf{x} : \|\mathbf{x}\|_2 = \varepsilon\}$。由第 19 章 Heine-Borel 定理，$S_\varepsilon$ 是有界闭集（**紧集**），$V$ 在其上连续且处处严格正，由多元极值定理（EVT）必达严格正最小值：
   $$m := \min_{\|\mathbf{x}\|_2 = \varepsilon} V(\mathbf{x}) > 0$$
   再由 $V$ 在原点连续且 $V(\mathbf{0}) = 0$，存在 $\delta \in (0, \varepsilon)$ 使得对一切 $\|\mathbf{x}\|_2 < \delta$ 均有 $V(\mathbf{x}) < m$！
   现在任取初值 $\|\mathbf{x}(0)\|_2 < \delta$。假设存在某时刻 $t_1 > 0$ 轨道首次撞上外球面 $S_\varepsilon$（即 $\|\mathbf{x}(t_1)\|_2 = \varepsilon$ 且在 $[0, t_1]$ 内全在 $\overline{B_\varepsilon(\mathbf{0})}\subset U$ 中）。因为 $\frac{d}{dt}V(\mathbf{x}(t)) = \dot{V}(\mathbf{x}(t)) \le 0$，$V(\mathbf{x}(t))$ 单调不增，立生矛盾：
   $$m \;\le\; V(\mathbf{x}(t_1)) \;\le\; V(\mathbf{x}(0)) \;<\; m \qquad (\text{矛盾！})$$
   故轨道永远不可能撞上 $S_\varepsilon$，对一切 $t \ge 0$ 恒满足 $\|\mathbf{x}(t)\|_2 < \varepsilon$！（而且因轨迹永远留在紧球 $\overline{B_\varepsilon(\mathbf{0})}$ 内，不会有限时间爆破，故对所有 $t\ge 0$ 存在！）
2. **证渐近稳定（$\dot{V} < 0$）**：
   固定一个 $\varepsilon_0 > 0$（$\overline{B_{\varepsilon_0}(\mathbf{0})}\subset U$），取对应 $r_0 := \delta(\varepsilon_0)$。对任意 $\|\mathbf{x}(0)\|_2 < r_0$，已证对一切 $t\ge 0$ 有 $\|\mathbf{x}(t)\|_2 < \varepsilon_0$，且 $t \mapsto V(\mathbf{x}(t))$ 单调递减有下界 $0$，由第 05 章单调有界定理必存在极限 $L := \lim_{t\to+\infty} V(\mathbf{x}(t)) \ge 0$。
   **反证法证 $L = 0$**：若 $L > 0$，由 $V(\mathbf{0})=0$ 及连续性，存在小半径 $\eta \in (0, \varepsilon_0)$ 使 $\|\mathbf{x}\|_2 < \eta \implies V(\mathbf{x}) < L$。因为对一切 $t\ge 0$ 都有 $V(\mathbf{x}(t)) \ge L$，轨道**永远被挡在紧环形域 $K := \{\mathbf{x} : \eta \le \|\mathbf{x}\|_2 \le \varepsilon_0\}$ 里**！
   在紧环形域 $K$ 上，连续函数 $\dot{V}(\mathbf{x}) < 0$ 必达严格负最大值：$-\gamma := \max_{\mathbf{x}\in K}\dot{V}(\mathbf{x}) < 0$（$\gamma > 0$）。对 $\frac{d}{dt}V(\mathbf{x}(t)) \le -\gamma$ 从 $0$ 积分到 $t$：
   $$V(\mathbf{x}(t)) \;\le\; V(\mathbf{x}(0)) - \gamma t \;\xrightarrow{\;t\to+\infty\;}\; -\infty$$
   与 $V(\mathbf{x}(t)) \ge 0$ 尖锐矛盾！因此必有 $L = \lim_{t\to+\infty}V(\mathbf{x}(t)) = 0$！
   最后用紧球面反证即得 $\mathbf{x}(t) \to \mathbf{0}$：若存在 $\rho > 0$ 与 $t_k\to\infty$ 使 $\|\mathbf{x}(t_k)\|_2 \ge \rho$，则 $V(\mathbf{x}(t_k)) \ge \min_{\rho\le\|\mathbf{x}\|\le\varepsilon_0} V(\mathbf{x}) > 0$，与 $V(\mathbf{x}(t_k))\to 0$ 矛盾！$\blacksquare$

> **实用加强版（LaSalle 不变集原理直觉）**：很多物理系统（如例题 25.2 的阻尼单摆）只有 $\dot{V} = -c\dot{\theta}^2 \le 0$（速度为零的位置 $\dot{V}=0$，不够严格负定！）。**LaSalle 不变集原理**告诉我们：只要集合 $\{\mathbf{x}\in U : \dot{V}(\mathbf{x})=0\}$ 内部**除了原点本身外不包含任何整条系统轨道**（比如单摆在非底部静止瞬间会立刻受重力加速滑下，留不住！），那么轨道照样必然收敛到原点——依然渐近稳定！

---

#### 跨章闭环 Ch 18 伏笔：连续时间 Lyapunov 矩阵方程定理

**引理 25.4（Hurwitz 矩阵 $\iff$ 正定二次型 Lyapunov 方程有唯一正定解）**
矩阵 $\mathbf{A}\in\mathbb{R}^{n\times n}$ 是 Hurwitz 矩阵（所有特征值 $\mathrm{Re}(\lambda_i) < 0$），**当且仅当**对任意对称正定阵 $\mathbf{Q} \in \mathbb{S}_{++}^n$，**连续时间 Lyapunov 方程**
$$\mathbf{A}^\top\mathbf{P} + \mathbf{P}\mathbf{A} \;=\; -\mathbf{Q} \tag{25.7}$$
存在唯一对称正定解 $\mathbf{P} \in \mathbb{S}_{++}^n$，且其显式闭式解为：
$$\mathbf{P} \;=\; \int_0^\infty e^{t\mathbf{A}^\top}\mathbf{Q}\,e^{t\mathbf{A}}\,dt \tag{25.8}$$

**【无跳步证明】**
- **$(\Leftarrow)$**：若存在 $\mathbf{P}\succ\mathbf{O}$ 满足式（25.7），取二次型 Lyapunov 函数 $V(\mathbf{x}) := \mathbf{x}^\top\mathbf{P}\mathbf{x} > 0$（$\mathbf{x}\neq\mathbf{0}$）。沿 $\dot{\mathbf{x}}=\mathbf{A}\mathbf{x}$ 求导：
  $$\dot{V}(\mathbf{x}) = \dot{\mathbf{x}}^\top\mathbf{P}\mathbf{x} + \mathbf{x}^\top\mathbf{P}\dot{\mathbf{x}} = \mathbf{x}^\top(\mathbf{A}^\top\mathbf{P} + \mathbf{P}\mathbf{A})\mathbf{x} = -\mathbf{x}^\top\mathbf{Q}\mathbf{x} < 0 \qquad (\forall\,\mathbf{x}\neq\mathbf{0})$$
  由定理 25.3 知 $\dot{\mathbf{x}}=\mathbf{A}\mathbf{x}$ 全局渐近稳定，再由定理 25.2 立得 $\mathbf{A}$ 是 Hurwitz 矩阵！
- **$(\Rightarrow)$**：若 $\mathbf{A}$ 是 Hurwitz 矩阵，由定理 25.2 存在 $C, \alpha > 0$ 使 $\|e^{t\mathbf{A}}\|_2 \le C e^{-\alpha t}$，故被积矩阵范数 $\le C^2\|\mathbf{Q}\|_2 e^{-2\alpha t}$ 在 $[0,\infty)$ 上绝对可积，积分（25.8）收敛且显然 $\mathbf{P}^\top = \mathbf{P}$！
  - 验证正定：对任意 $\mathbf{x}\neq\mathbf{0}$，因 $e^{t\mathbf{A}}$ 可逆，$e^{t\mathbf{A}}\mathbf{x}\neq\mathbf{0}$，故 $\mathbf{x}^\top\mathbf{P}\mathbf{x} = \int_0^\infty (e^{t\mathbf{A}}\mathbf{x})^\top\mathbf{Q}(e^{t\mathbf{A}}\mathbf{x})\,dt > 0$；
  - 验证满足方程（25.7）：直接调用第 08 章微积分基本定理（因为 $t\to\infty$ 时 $e^{t\mathbf{A}}\to\mathbf{O}$）：
    $$\mathbf{A}^\top\mathbf{P} + \mathbf{P}\mathbf{A} = \int_0^\infty \big(\mathbf{A}^\top e^{t\mathbf{A}^\top}\mathbf{Q}e^{t\mathbf{A}} + e^{t\mathbf{A}^\top}\mathbf{Q}e^{t\mathbf{A}}\mathbf{A}\big)\,dt = \int_0^\infty \frac{d}{dt}\big(e^{t\mathbf{A}^\top}\mathbf{Q}e^{t\mathbf{A}}\big)\,dt = \Big[e^{t\mathbf{A}^\top}\mathbf{Q}e^{t\mathbf{A}}\Big]_0^\infty = \mathbf{O} - \mathbf{Q} = -\mathbf{Q}$$
  - 唯一性直接由第 18 章定理（$\lambda_i(\mathbf{A})+\lambda_j(\mathbf{A})\neq 0$，因为所有特征值实部严格负，两两相加实部也严格负绝不为 $0$！）锁定！$\blacksquare$

---

#### 核武器二：雅可比线性化稳定性定理（Lyapunov 第一法 / 间接法）

**定理 25.5（非线性系统局部线性化稳定性定理）**
设 $\mathbf{f} \in C^1(\Omega; \mathbb{R}^n)$，$\mathbf{f}(\mathbf{0}) = \mathbf{0}$，记平衡点处的雅可比矩阵 $\mathbf{A} := \mathbf{J}_{\mathbf{f}}(\mathbf{0})$：
1. 若 $\mathbf{A}$ 是 **Hurwitz 矩阵**（所有特征值 $\mathrm{Re}(\lambda_i) < 0$），则原非线性系统 $\dot{\mathbf{x}} = \mathbf{f}(\mathbf{x})$ 的原点必是**局部渐近稳定**的；
2. 若 $\mathbf{A}$ 存在至少一个特征值满足 $\mathrm{Re}(\lambda_k) > 0$，则原非线性系统的原点必是**不稳定**的；
3. **⚠️ 临界非双曲情形**：若 $\max_i \mathrm{Re}(\lambda_i) = 0$（例如存在纯虚特征值 $\pm i\beta$ 或零特征值），**线性化彻底失效**——系统的真实稳定性完全由高阶非线性项决定！

**【第 (1) 条零跳步绝妙证明（把引理 25.4 与 Ch 20 泰勒余项合体！）】**
因为 $\mathbf{f}\in C^1$ 且 $\mathbf{f}(\mathbf{0})=\mathbf{0}$，写成局部线性化加高阶余项：$\mathbf{f}(\mathbf{x}) = \mathbf{A}\mathbf{x} + \mathbf{r}(\mathbf{x})$，其中 $\lim_{\mathbf{x}\to\mathbf{0}} \frac{\|\mathbf{r}(\mathbf{x})\|_2}{\|\mathbf{x}\|_2} = 0$。
由于 $\mathbf{A}$ 是 Hurwitz 矩阵，由引理 25.4（取 $\mathbf{Q}=\mathbf{I}_n$），存在唯一正定矩阵 $\mathbf{P}\in\mathbb{S}_{++}^n$ 满足 $\mathbf{A}^\top\mathbf{P} + \mathbf{P}\mathbf{A} = -\mathbf{I}_n$。
直接借用该线性系统的二次碗 $V(\mathbf{x}) := \mathbf{x}^\top\mathbf{P}\mathbf{x}$ 作为**非线性系统**的 Lyapunov 函数！计算沿非线性轨道的导数：
$$\begin{aligned}
\dot{V}(\mathbf{x}) &= (\mathbf{A}\mathbf{x} + \mathbf{r}(\mathbf{x}))^\top\mathbf{P}\mathbf{x} + \mathbf{x}^\top\mathbf{P}(\mathbf{A}\mathbf{x} + \mathbf{r}(\mathbf{x})) \\
&= \mathbf{x}^\top(\mathbf{A}^\top\mathbf{P} + \mathbf{P}\mathbf{A})\mathbf{x} + 2\mathbf{x}^\top\mathbf{P}\mathbf{r}(\mathbf{x}) \\
&= -\|\mathbf{x}\|_2^2 + 2\mathbf{x}^\top\mathbf{P}\mathbf{r}(\mathbf{x})
\end{aligned}$$
对第二项用 Cauchy-Schwarz 与谱范数界：$2|\mathbf{x}^\top\mathbf{P}\mathbf{r}(\mathbf{x})| \le 2\|\mathbf{P}\|_2\|\mathbf{x}\|_2\|\mathbf{r}(\mathbf{x})\|_2$。
由于 $\|\mathbf{r}(\mathbf{x})\|_2/\|\mathbf{x}\|_2 \to 0$，存在足够小半径 $\rho > 0$，使得对一切 $0 < \|\mathbf{x}\|_2 < \rho$ 都有 $\|\mathbf{r}(\mathbf{x})\|_2 \le \frac{1}{4\|\mathbf{P}\|_2}\|\mathbf{x}\|_2$！代入立得：
$$\dot{V}(\mathbf{x}) \;\le\; -\|\mathbf{x}\|_2^2 + \frac{1}{2}\|\mathbf{x}\|_2^2 \;=\; -\frac{1}{2}\|\mathbf{x}\|_2^2 \;<\; 0 \qquad (\forall\,0 < \|\mathbf{x}\|_2 < \rho)$$
立刻套用 Lyapunov 直接法定理 25.3（2），原非线性系统在原点严格局部渐近稳定！$\blacksquare$

> ⚠️ **易错陷阱 2（非双曲中心线性化失灵经典反例）**
> 考察二维非线性系统 $\dot{x} = -y + \alpha x(x^2+y^2),\; \dot{y} = x + \alpha y(x^2+y^2)$（参数 $\alpha\in\mathbb{R}$）。
> 无论 $\alpha$ 取正、零还是负，原点处的雅可比矩阵全都是 $\mathbf{A} = \begin{bmatrix}0 & -1 \\ 1 & 0\end{bmatrix}$，特征值全为纯虚数 $\pm i$（线性化预测全是“稳定中心”）！
> 然而令极径平方 $r^2 = x^2+y^2$，一行求导得 $\frac{1}{2}\frac{d(r^2)}{dt} = x\dot{x}+y\dot{y} = \alpha r^4$：
> - 当 $\alpha < 0$ 时，$r(t)\to 0$（真实为**渐近稳定焦点**！）；
> - 当 $\alpha = 0$ 时，$r(t)\equiv r_0$（真实为**稳定中心**！）；
> - 当 $\alpha > 0$ 时，$r(t)\to +\infty$ 甚至有限时间爆破（真实为**剧烈不稳定焦点**！）。
> 同一个线性化矩阵，生出三种截然相反的命运！

---

### 4.3 ODE 数值求解器：局部截断误差、RK4 与刚性绝对稳定性

绝大多数非线性 ODE 都没有初等解析解，必须用步长 $h > 0$ 在网格 $t_n = t_0 + n h$ 上步进构造数值近似 $\mathbf{y}_n \approx \mathbf{y}(t_n)$。

#### 1. 局部截断误差（LTE）与全局误差（GTE）的阶数法则
对一步递推格式 $\mathbf{y}_{n+1} = \mathbf{y}_n + h\,\boldsymbol{\Phi}(t_n, \mathbf{y}_n, h)$：
- **局部截断误差（Local Truncation Error, LTE）**：假设第 $n$ 步恰好落在真实解 $\mathbf{y}(t_n)$ 上，走完一步后与真实解 $\mathbf{y}(t_{n+1})$ 的单步偏差：
  $$\boldsymbol{\tau}_{n+1}(h) \;:=\; \mathbf{y}(t_{n+1}) - \Big(\mathbf{y}(t_n) + h\,\boldsymbol{\Phi}\big(t_n, \mathbf{y}(t_n), h\big)\Big)$$
  若 $\|\boldsymbol{\tau}_{n+1}(h)\| = O(h^{p+1})$，则称该格式具有 **$p$ 阶精度**！
- **为什么单步 $O(h^{p+1})$ 累积出全局 $O(h^p)$？** 设全局误差 $\mathbf{e}_n := \mathbf{y}(t_n) - \mathbf{y}_n$。若增量函数 $\boldsymbol{\Phi}$ 关于 $\mathbf{y}$ 满足 $L$-Lipschitz 条件，则两式相减立得递推不等式 $\|\mathbf{e}_{n+1}\| \le (1 + h L)\|\mathbf{e}_n\| + C h^{p+1}$。用 $(1+hL)^k \le e^{k h L}$ 逐项展开并求等比级数和（**离散 Grönwall 引理**！），走完 $N = T/h$ 步后总误差满足：
  $$\|\mathbf{e}_N\| \;\le\; \frac{C h^{p+1}}{h L}\big(e^{L T} - 1\big) \;=\; O(h^p) \tag{25.9}$$
  每步丢失的 $h^{p+1}$ 乘以总步数 $T/h$，精确降一阶成全局误差 $O(h^p)$！

#### 2. 四大核心数值求解器及其精度推导

1. **显式 Euler 法（Explicit / Forward Euler，1 阶 $O(h)$）**：
   $$\mathbf{y}_{n+1} = \mathbf{y}_n + h\,\mathbf{f}(t_n, \mathbf{y}_n)$$
   由二阶泰勒展开 $\mathbf{y}(t_n+h) = \mathbf{y}(t_n) + h\mathbf{y}'(t_n) + \frac{h^2}{2}\mathbf{y}''(\xi)$，LTE 为 $\frac{h^2}{2}\mathbf{y}''(\xi) = O(h^2)$，故全局精度为 **$O(h)$**。
2. **隐式 Euler 法（Implicit / Backward Euler，1 阶 $O(h)$）**：
   $$\mathbf{y}_{n+1} = \mathbf{y}_n + h\,\mathbf{f}(t_{n+1}, \mathbf{y}_{n+1}) \tag{25.10}$$
   未知量 $\mathbf{y}_{n+1}$ 同时出现在方程两端（线性方程直接解线性方程组，非线性方程用牛顿迭代求解）。同样由泰勒展开得 LTE 为 $-\frac{h^2}{2}\mathbf{y}''(\xi) = O(h^2)$，全局精度 **$O(h)$**，但其稳定性碾压一切显式法！
3. **显式中点法（Explicit Midpoint / RK2，2 阶 $O(h^2)$——无跳步证明二阶精确消元！）**：
   $$\mathbf{k}_1 = \mathbf{f}(t_n, \mathbf{y}_n), \qquad \mathbf{k}_2 = \mathbf{f}\!\left(t_n + \frac{h}{2},\; \mathbf{y}_n + \frac{h}{2}\mathbf{k}_1\right), \qquad \mathbf{y}_{n+1} = \mathbf{y}_n + h\,\mathbf{k}_2 \tag{25.11}$$
   **二阶精度严格校验（以标量自治/非自治为例）**：
   - 真实解二阶导由全微分链式法则得 $y'' = f_t + f_y y' = f_t + f_y f$，故 $y(t_n+h) = y_n + h f + \frac{h^2}{2}(f_t + f_y f) + O(h^3)$；
   - 对中点斜率 $k_2 = f(t_n+\frac{h}{2}, y_n+\frac{h}{2}f)$ 做二元一阶泰勒展开：$k_2 = f + \frac{h}{2}f_t + \frac{h}{2}f_y f + O(h^2)$；
   - 代入 $y_n + h k_2 = y_n + h f + \frac{h^2}{2}(f_t + f_y f) + O(h^3)$——**$h^1$ 项与 $h^2$ 项一字不差完全抵消**，LTE $= O(h^3) \implies$ 全局 **$O(h^2)$**！
4. **经典四阶 Runge-Kutta 法（Classical RK4，4 阶 $O(h^4)$——科学计算黄金主力！）**：
   $$\begin{aligned}
   \mathbf{k}_1 &= \mathbf{f}(t_n,\, \mathbf{y}_n) & &\text{（起点斜率）} \\
   \mathbf{k}_2 &= \mathbf{f}\!\left(t_n + \frac{h}{2},\; \mathbf{y}_n + \frac{h}{2}\mathbf{k}_1\right) & &\text{（第 1 次中点预估斜率）} \\
   \mathbf{k}_3 &= \mathbf{f}\!\left(t_n + \frac{h}{2},\; \mathbf{y}_n + \frac{h}{2}\mathbf{k}_2\right) & &\text{（用 } \mathbf{k}_2 \text{ 修正后的中点斜率）} \\
   \mathbf{k}_4 &= \mathbf{f}\big(t_n + h,\; \mathbf{y}_n + h\,\mathbf{k}_3\big) & &\text{（终点预估斜率）} \\
   \mathbf{y}_{n+1} &= \mathbf{y}_n + \frac{h}{6}\big(\mathbf{k}_1 + 2\mathbf{k}_2 + 2\mathbf{k}_3 + \mathbf{k}_4\big) & &\text{（Simpson 1:2:2:1 黄金加权！）}
   \end{aligned} \tag{25.12}$$
   （直觉理解：当 $\mathbf{f}(t, \mathbf{y}) = \mathbf{g}(t)$ 不依赖 $\mathbf{y}$ 时，$\mathbf{k}_2 = \mathbf{k}_3 = \mathbf{g}(t_n+h/2)$，式（25.12）瞬间化为经典的 **Simpson 抛物线求积公式** $\frac{h}{6}(\mathbf{g}(t_n)+4\mathbf{g}(t_n+h/2)+\mathbf{g}(t_{n+1}))$！）完整多元泰勒展开可证其精确匹配直到 $h^4$ 的全部导数项，LTE $= O(h^5) \implies$ 全局精度 **$O(h^4)$**（步长减半，误差直接狂降 $16$ 倍！）。

---

#### 3. 刚性方程（Stiff ODE）与复平面绝对稳定性区域

精度高并不等于算得稳！为了体检一个数值求解器在固定步长 $h$ 下会不会失控爆炸，瑞典数值分析大师 Dahlquist 提出了经典的 **Dahlquist 测试方程**：
$$\dot{y} = \lambda y \qquad (\lambda \in \mathbb{C},\; \mathrm{Re}(\lambda) < 0)$$
（真实解 $y(t) = y_0 e^{\lambda t} \to 0$ 严格衰减；对高维线性系统 $\dot{\mathbf{x}}=\mathbf{A}\mathbf{x}$，对角化后就是每个模态的测试方程！）
令无量纲复数步长 $z := h\lambda \in \mathbb{C}$，上述四种单步法一步推进后都写成 $y_{n+1} = R(z)\,y_n$，其中 **$R(z)$ 称为稳定性函数（放大因子）**。为了保证数值解 $y_n = R(z)^n y_0$ 不发散（保持有界或衰减），必须要求 $z$ 落在**绝对稳定性区域（Region of Absolute Stability）**
$$\mathcal{S} \;:=\; \big\{z \in \mathbb{C} : |R(z)| \le 1\big\}$$

| 数值求解器 | 稳定性放大因子 $R(z)$ | 负实轴稳定区间（$\lambda < 0$） | 是否 **A-稳定**（覆盖全左半平面 $\mathrm{Re}(z)\le 0$）？ |
| :--- | :--- | :--- | :--- |
| **显式 Euler** | $1 + z$ | $-2 \le h\lambda \le 0 \implies h \le \frac{2}{|\lambda|}$ | ❌ 仅限以 $-1$ 为心半径 $1$ 的小圆盘 |
| **中点 RK2** | $1 + z + \frac{z^2}{2}$ | $-2 \le h\lambda \le 0 \implies h \le \frac{2}{|\lambda|}$ | ❌ 有限有界区 |
| **经典 RK4** | $1 + z + \frac{z^2}{2} + \frac{z^3}{6} + \frac{z^4}{24}$ | $-2.7853 \le h\lambda \le 0 \implies h \le \frac{2.7853}{|\lambda|}$ | ❌ 有限有界区（**任何显式 RK 法都不可能 A-稳定**，因为多项式 $R(z)$ 当 $|z|\to\infty$ 必发散！） |
| **隐式 Euler** | $\dfrac{1}{1 - z}$ | **$(-\infty,\, 0]$（步长无上限！）** | ✅ **A-稳定**，且 $\lim_{z\to\infty} R(z)=0$（**L-稳定**，强力扼杀高频刚性噪声！） |

> **什么是刚性方程（Stiff ODE）？**
> 当一个系统同时包含“极快衰减的瞬态模态”（如 $\lambda_{\text{fast}} = -1000$，不到 $0.01$ 秒就归零）与“缓慢演化的宏观模态”（如 $\lambda_{\text{slow}} = -1$ 或 $\cos t$）时，称为**刚性系统（刚性比 $|\lambda_{\max}|/|\lambda_{\min}| \gg 1$）**。
> 致命悖论在于：哪怕瞬态早已消失、真实解像平滑丝绸一样缓慢起伏，任何显式法（哪怕 4 阶 RK4！）的步长依然被死死铐在 $h \le 2.785/|\lambda_{\text{fast}}|$ 的极小镣铐里——步子但凡大一丁点，数值舍入误差就会激发出快模态的爆炸振荡！唯有**隐式方法**能彻底挣脱刚性步长枷锁！

---

## 5. 经典手算例题精讲（Worked Examples）

### 例题 25.1（二维线性系统矩阵指数闭式解与相平面几何解剖）
分别对以下两个二维线性系统，先用迹 $\tau$ 与行列式 $\Delta$ 快速判定平衡点类型与稳定性，再精确手算出矩阵指数 $e^{t\mathbf{A}}$：
1. $\mathbf{A}_1 = \begin{bmatrix}-1 & -2 \\ 2 & -1\end{bmatrix}$；
2. $\mathbf{A}_2 = \begin{bmatrix}1 & 2 \\ 2 & 1\end{bmatrix}$。

**【分步手推解答】**
1. **剖析 $\mathbf{A}_1$（稳定焦点）**：
   - 迹 $\tau = -2 < 0$，行列式 $\Delta = 1 + 4 = 5 > 0$，判别式 $\tau^2 - 4\Delta = 4 - 20 = -16 < 0$（特征值 $\lambda = -1 \pm 2i$），立刻判定为**渐近稳定的焦点（Stable Spiral）**！
   - **巧用可交换分解秒算 $e^{t\mathbf{A}_1}$**（呼应第 15 章！）：把 $\mathbf{A}_1$ 拆成数量阵与反对称阵之和：
     $$\mathbf{A}_1 = -\mathbf{I}_2 + 2\mathbf{J}, \qquad \mathbf{J} := \begin{bmatrix}0 & -1 \\ 1 & 0\end{bmatrix}$$
     因为 $-\mathbf{I}_2$ 与 $2\mathbf{J}$ 可交换（且 $\mathbf{J}^2 = -\mathbf{I}_2$，行为酷似虚数单位 $i$！）：
     $$e^{t\mathbf{A}_1} = e^{-t\mathbf{I}_2}\,e^{2t\mathbf{J}} = e^{-t}\Big(\cos(2t)\mathbf{I}_2 + \sin(2t)\mathbf{J}\Big) = e^{-t}\begin{bmatrix}\cos 2t & -\sin 2t \\ \sin 2t & \cos 2t\end{bmatrix}$$
     一眼看穿其几何动作：以角速度 $2$ 逆时针旋转，同时半径按 $e^{-t}$ 指数收缩至原点！
2. **剖析 $\mathbf{A}_2$（对称鞍点）**：
   - 迹 $\tau = 2$，行列式 $\Delta = 1 - 4 = -3 < 0$，立刻判定为**不稳定鞍点（Saddle）**！
   - 因 $\mathbf{A}_2$ 实对称，由第 16 章谱定理正交对角化：特征值 $\lambda_1 = 3$（单位特征向量 $\mathbf{q}_1 = \frac{1}{\sqrt{2}}(1,1)^\top$，不稳定逃逸轴）、$\lambda_2 = -1$（单位特征向量 $\mathbf{q}_2 = \frac{1}{\sqrt{2}}(1,-1)^\top$，稳定吸引轴）！
   - 用谱分解 $\mathbf{A}_2 = 3\mathbf{q}_1\mathbf{q}_1^\top + (-1)\mathbf{q}_2\mathbf{q}_2^\top$ 直接写出矩阵指数：
     $$e^{t\mathbf{A}_2} = e^{3t}\mathbf{q}_1\mathbf{q}_1^\top + e^{-t}\mathbf{q}_2\mathbf{q}_2^\top = \frac{e^{3t}}{2}\begin{bmatrix}1&1\\1&1\end{bmatrix} + \frac{e^{-t}}{2}\begin{bmatrix}1&-1\\-1&1\end{bmatrix} = \frac{1}{2}\begin{bmatrix}e^{3t}+e^{-t} & e^{3t}-e^{-t} \\ e^{3t}-e^{-t} & e^{3t}+e^{-t}\end{bmatrix}$$
   （直观验算：初值落在稳定轴 $x_1+x_2=0$ 上时，$e^{3t}$ 项抵消为 $0$，轨道沿直线按 $e^{-t}\to\mathbf{0}$；哪怕偏离一丝，最终都被 $e^{3t}$ 沿 $x_1=x_2$ 甩飞！）$\blacksquare$

---

### 例题 25.2（非线性阻尼单摆与非双曲中心的 Lyapunov 严格稳定性证明）
1. 考察带黏性阻尼的非线性单摆方程 $\ddot{\theta} + c\dot{\theta} + \sin\theta = 0$（阻尼系数 $c > 0$），写为一阶二维系统 $\dot{x}_1 = x_2,\; \dot{x}_2 = -\sin x_1 - c x_2$。
   - 用机械能 Lyapunov 函数 $V(x_1, x_2) = (1 - \cos x_1) + \frac{1}{2}x_2^2$ 严格证明下垂平衡点 $(0, 0)$ 是 **Lyapunov 稳定**的，并结合雅可比线性化（定理 25.5）严格证明它是**局部渐近稳定**的；
2. 对非线性非双曲系统 $\dot{x} = -y - x(x^2+y^2),\; \dot{y} = x - y(x^2+y^2)$，说明为何雅可比线性化无法给出结论，并构造 Lyapunov 函数一行严格证明原点**全局渐近稳定**！

**【分步手推解答】**
1. **阻尼单摆的双重体检**：
   - **Lyapunov 能量碗**：在开邻域 $U = (-\pi, \pi) \times \mathbb{R}$ 上，$1 - \cos x_1 \ge 0$（仅在 $x_1=0$ 取 $0$），故 $V(x_1, x_2) = (1-\cos x_1)+\frac{1}{2}x_2^2$ 在 $U$ 上严格局部正定（$V(0,0)=0$，其余点 $>0$）。计算轨道导数：
     $$\dot{V} = (\sin x_1)\dot{x}_1 + x_2\dot{x}_2 = (\sin x_1)x_2 + x_2(-\sin x_1 - c x_2) = -c\,x_2^2 \;\le\; 0$$
     由定理 25.3（1），原点立刻被锁定为 **Lyapunov 稳定**！（注：在 $x_2=0, x_1\neq 0$ 处 $\dot{V}=0$，但此时 $\dot{x}_2 = -\sin x_1 \neq 0$，摆锤绝不可能停在半空，故由 LaSalle 原理即得渐近稳定！）
   - **雅可比线性化验证渐近稳定**：计算原点处雅可比矩阵：
     $$\mathbf{J}_{\mathbf{f}}(0, 0) = \left.\begin{bmatrix}0 & 1 \\ -\cos x_1 & -c\end{bmatrix}\right|_{(0,0)} = \begin{bmatrix}0 & 1 \\ -1 & -c\end{bmatrix}$$
     其迹 $\tau = -c < 0$、行列式 $\Delta = +1 > 0$，两个特征值 $\lambda = \frac{-c\pm\sqrt{c^2-4}}{2}$ 的实部**全部严格为负**（Hurwitz 矩阵！）。由定理 25.5（1），原点严格**局部渐近稳定**！（反之，倒立顶点 $(\pi, 0)$ 处 $\cos\pi=-1 \implies \Delta=-1<0$，是个不稳定鞍点！）
2. **非双曲中心用 Lyapunov 直接法一招秒杀**：
   - 原点处雅可比矩阵 $\mathbf{J}_{\mathbf{f}}(0,0) = \begin{bmatrix}0&-1\\1&0\end{bmatrix}$，特征值为纯虚数 $\pm i$（$\mathrm{Re}(\lambda)=0$），属于非双曲临界情形，定理 25.5 彻底无能为力；
   - 构造全局正定且径向无界的碗函数 $V(x, y) := \frac{1}{2}(x^2+y^2)$（显然 $\|\mathbf{x}\|_2\to\infty \implies V\to\infty$）。直接算轨道导数：
     $$\dot{V}(x, y) = x\big(-y - x(x^2+y^2)\big) + y\big(x - y(x^2+y^2)\big) = -(x^2 + y^2)^2 < 0 \qquad (\forall\,(x,y)\neq(0,0))$$
     由定理 25.3（3），无需任何求解直接严格证得原点**全局渐近稳定**！$\blacksquare$

---

### 例题 25.3（刚性方程显式爆炸 vs 隐式稳健的阈值精确手算）
考察经典刚性方程初值问题 $\dot{y} = -50(y - \cos t),\; y(0) = 0$（精确解析解 $y^*(t) = \frac{2500\cos t + 50\sin t - 2500 e^{-50t}}{2501}$）：
1. 分别计算显式 Euler 与经典 RK4 保持绝对稳定的最大允许步长 $h_{\max}$；
2. 选取步长 $h = 0.06$（此时 $z = h\lambda = -3.0$），手算显式 Euler 与隐式 Euler 的前两步数值 $y_1, y_2$，并由放大因子 $R(-3)$ 解释为何显式 Euler 瞬间翻飞爆炸而隐式 Euler 稳健紧贴！

**【分步手推解答】**
1. **稳定步长上限**：
   齐次衰减模态的特征值为 $\lambda = -50$。
   - **显式 Euler**：要求 $|1 + h\lambda| = |1 - 50h| \le 1 \iff h \le \frac{2}{50} = \mathbf{0.04}$；
   - **经典 RK4**：负实轴稳定极限 $z_{\text{crit}} \approx -2.785294$（满足 $1+z+\frac{z^2}{2}+\frac{z^3}{6}+\frac{z^4}{24}=1$），故要求 $h \le \frac{2.785294}{50} \approx \mathbf{0.0557}$！
2. **步长 $h = 0.06$（$h\lambda = -3.0$）手算对比**：
   注意到 $h\cdot 50 = 3$，$\cos(0)=1,\; \cos(0.06)\approx 0.9982,\; \cos(0.12)\approx 0.9928$：
   - **显式 Euler**：递推式 $y_{n+1} = y_n - 3(y_n - \cos t_n) = -2 y_n + 3\cos t_n$（齐次放大因子 **$R(-3) = 1 - 3 = -2$**，每步误差反号放大 **2 倍**！）：
     $$y_1 = -2(0) + 3(1) = \mathbf{3.000}, \qquad y_2 = -2(3.0) + 3(0.9982) = \mathbf{-3.005}, \qquad y_3 \approx +9.0 \to \pm\infty$$
     才走两步就已经飞到 $+3.0$ 和 $-3.0$（真实解只有 $\approx 0.95$ 与 $0.99$！）！
   - **隐式 Euler**：$y_{n+1} = y_n - 3(y_{n+1} - \cos t_{n+1}) \iff 4 y_{n+1} = y_n + 3\cos t_{n+1} \implies y_{n+1} = \frac{1}{4}y_n + \frac{3}{4}\cos t_{n+1}$（齐次放大因子 **$R(-3) = \frac{1}{1-(-3)} = \frac{1}{4} \in (0, 1)$**，每步把瞬态误差强力压扁到原来的 $\frac{1}{4}$！）：
     $$y_1 = \frac{0 + 3(0.9982)}{4} \approx \mathbf{0.749}, \qquad y_2 = \frac{0.749 + 3(0.9928)}{4} \approx \mathbf{0.932}, \qquad y_3 \approx \mathbf{0.970}$$
     三步之内就稳稳贴上真实平滑解，丝毫没有振荡爆炸！$\blacksquare$

---

## 6. Python 可视化与数值/符号验证（Code & Visualization）

在 `mathexpert` 环境中实跑配套脚本 [`scripts/ch25_dynamical_systems_lyapunov_rk4.py`](../scripts/ch25_dynamical_systems_lyapunov_rk4.py)，利用 SymPy、SciPy 与 NumPy 全量核验：
- 例题 25.1 两个矩阵指数闭式解（SymPy 差全零）；
- 连续时间 Lyapunov 方程 $\mathbf{A}^\top\mathbf{P}+\mathbf{P}\mathbf{A}=-\mathbf{I}_3$（残差 `1.11e-15`，$\mathbf{P}$ 特征值全正 `[0.2316, 0.6983]`）；
- 非刚性基准方程 $\dot{y}=-2y+\sin(3t)$ 全局误差收敛阶实测：**显式 Euler $p=1.007$、中点 RK2 $p=2.007$、经典 RK4 $p=4.015$**（在 $h=0.0125$ 下 RK4 误差低至 `1.32e-09`！）；
- 例题 25.3 刚性方程解析解与 RK4 稳定边界 $z_{\text{crit}} = -2.785294$，并生成两幅高清配图：

![二维线性动力系统六大经典相平面全景](../assets/ch25_2d_linear_phase_portraits.png)

> **图 1 解读**：
> 一图全景纵览二维线性系统 $\dot{\mathbf{x}}=\mathbf{A}\mathbf{x}$ 的 6 大经典相平面：
> - 上排（实特征值家族）：**稳定节点**（双负实根，绿虚线特征轴全向原点汇集）、**不稳定节点**（双正实根，红虚线向外喷射）、**鞍点**（一负一正实根，绿实线稳定轴吸入、红实线不稳定轴甩出）；
> - 下排（复特征值家族）：**稳定焦点**（负实部内旋收敛）、**不稳定焦点**（正实部外旋发散）、**中心**（纯虚根，封闭椭圆周期轨道族，稳定但永不收敛至原点）。

![例题 25.3 刚性方程数值爆炸大对决与复平面绝对稳定性区域全景](../assets/ch25_stiff_solvers_and_stability.png)

> **图 2 解读**：
> - **左图**：在例题 25.3 刚性方程 $\dot{y}=-50(y-\cos t)$ 上取步长 $h=0.06$（无量纲测试点 $z = h\lambda = -3.0$）。显式 Euler（红点划线）在 $0.2$ 秒内就正负翻飞冲出画框；哪怕是 4 阶高精度的经典 **RK4**（橙虚线），因为步长刚越过临界值 $0.0557$，同样笔直失控跌出屏幕底部；而**隐式 Euler**（绿实线）大步流星稳稳紧贴黑色真实解析解！
> - **右图**：彻底揭开左图现象的复平面真相！绘制了四种求解器的绝对稳定性区域 $|R(z)|\le 1$：显式 Euler（小红圆）、中点 RK2（橙色花生）与经典 RK4（蓝色腰果，最左止步于 $-2.785$）全被困在原点附近的有限小岛上；唯有**隐式 Euler**（浅绿区，单位圆 $|z-1|\le 1$ 的外部）吞下整个左半复平面（**A-稳定**）！紫色五角星精准锚定了测试点 $z=-3.0$——严格落在显式 Euler 和 RK4 的小岛之外，却稳坐隐式 Euler 的无垠绿海之中！

完整可独立运行代码（与 [`scripts/ch25_dynamical_systems_lyapunov_rk4.py`](../scripts/ch25_dynamical_systems_lyapunov_rk4.py) 完全同步）：

```python
"""
第 25 章配套脚本：二维线性动力系统 6 大典型相图全景、矩阵指数与 Lyapunov 方程符号/数值校验、
显式 Euler / RK2 中点 / 经典 RK4 / 隐式 Euler 的全局收敛阶实测，以及
刚性方程（Stiff ODE）数值爆炸对比与复平面绝对稳定性区域 |R(z)| <= 1 可视化。
"""

import sys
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
PHASE_LIM = 2.5
LAMBDA_STIFF = 50.0
STIFF_H = 0.06
STIFF_T_MAX = 1.2
# ==============================================================================


def solve_explicit_euler(f, y0: float, t_grid: np.ndarray) -> np.ndarray:
    y = np.empty_like(t_grid, dtype=float); y[0] = y0
    for n in range(len(t_grid) - 1):
        h = t_grid[n + 1] - t_grid[n]
        y[n + 1] = y[n] + h * f(t_grid[n], y[n])
    return y


def solve_rk2_midpoint(f, y0: float, t_grid: np.ndarray) -> np.ndarray:
    y = np.empty_like(t_grid, dtype=float); y[0] = y0
    for n in range(len(t_grid) - 1):
        h = t_grid[n + 1] - t_grid[n]
        k1 = f(t_grid[n], y[n])
        k2 = f(t_grid[n] + 0.5 * h, y[n] + 0.5 * h * k1)
        y[n + 1] = y[n] + h * k2
    return y


def solve_rk4(f, y0: float, t_grid: np.ndarray) -> np.ndarray:
    y = np.empty_like(t_grid, dtype=float); y[0] = y0
    for n in range(len(t_grid) - 1):
        h = t_grid[n + 1] - t_grid[n]
        t_n, y_n = t_grid[n], y[n]
        k1 = f(t_n, y_n)
        k2 = f(t_n + 0.5 * h, y_n + 0.5 * h * k1)
        k3 = f(t_n + 0.5 * h, y_n + 0.5 * h * k2)
        k4 = f(t_n + h, y_n + h * k3)
        y[n + 1] = y_n + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return y


def run_symbolic_and_numeric_verifications() -> None:
    """用 SymPy、SciPy 与 NumPy 全面校验例题 25.1–25.3、Lyapunov 方程与求解器收敛阶。"""
    print("=" * 88)
    print("第 25 章动力系统、Lyapunov 稳定性与数值求解器：SymPy + 数值精度全量校验")
    print("=" * 88)
    t = sp.symbols("t", real=True)

    # 1. 例题 25.1 矩阵指数核验
    A_rot = sp.Matrix([[-1, -2], [2, -1]])
    expected_rot = sp.exp(-t) * sp.Matrix([[sp.cos(2 * t), -sp.sin(2 * t)], [sp.sin(2 * t), sp.cos(2 * t)]])
    A_sad = sp.Matrix([[1, 2], [2, 1]])
    expected_sad = sp.Rational(1, 2) * sp.Matrix([[sp.exp(3 * t) + sp.exp(-t), sp.exp(3 * t) - sp.exp(-t)],
                                                  [sp.exp(3 * t) - sp.exp(-t), sp.exp(3 * t) + sp.exp(-t)]])
    print(f"[1] 例题 25.1 手推差: 旋转阵 = {sp.simplify(sp.exp(t * A_rot) - expected_rot).tolist()}, "
          f"鞍点阵 = {sp.simplify(sp.exp(t * A_sad) - expected_sad).tolist()}")

    # 2. 连续时间 Lyapunov 方程 A^T P + P A = -I 核验
    A_hur = np.array([[-1.5, 2.0, -0.5], [-1.0, -0.8, 1.2], [0.3, -0.4, -2.0]], dtype=float)
    P_lyap = linalg.solve_continuous_lyapunov(A_hur.T, -np.eye(3))
    print(f"\n[2] Lyapunov 方程残差 = {np.max(np.abs(A_hur.T @ P_lyap + P_lyap @ A_hur + np.eye(3))):.2e}, "
          f"P 特征值 = [{np.linalg.eigvalsh(P_lyap).min():.4f}, {np.linalg.eigvalsh(P_lyap).max():.4f}]")

    # 3. RK4 负实轴稳定极限校验
    z_roots = np.roots([1.0 / 24.0, 1.0 / 6.0, 0.5, 1.0, 0.0])
    z_rk4_real = min(r.real for r in z_roots if abs(r.imag) < 1e-10 and r.real < -1e-6)
    print(f"\n[3] RK4 负实轴稳定边界 z_crit = {z_rk4_real:.6f} => h_max(λ=-50) = {-z_rk4_real / 50.0:.6f}")

    # 4. 非刚性方程实测全局收敛阶
    f_ns = lambda tv, yv: -2.0 * yv + np.sin(3.0 * tv)
    y_ex_ns = lambda tv: (2.0 * np.sin(3.0 * tv) - 3.0 * np.cos(3.0 * tv) + 16.0 * np.exp(-2.0 * tv)) / 13.0
    T_end, hs = 2.0, np.array([0.1, 0.05, 0.025, 0.0125])
    e_eu, e_rk2, e_rk4 = [], [], []
    for h in hs:
        tg = np.linspace(0.0, T_end, int(round(T_end / h)) + 1)
        e_eu.append(abs(solve_explicit_euler(f_ns, 1.0, tg)[-1] - y_ex_ns(T_end)))
        e_rk2.append(abs(solve_rk2_midpoint(f_ns, 1.0, tg)[-1] - y_ex_ns(T_end)))
        e_rk4.append(abs(solve_rk4(f_ns, 1.0, tg)[-1] - y_ex_ns(T_end)))
    print(f"\n[4] 全局收敛阶实测: Euler p={np.log2(e_eu[-2]/e_eu[-1]):.3f}, "
          f"RK2 p={np.log2(e_rk2[-2]/e_rk2[-1]):.3f}, RK4 p={np.log2(e_rk4[-2]/e_rk4[-1]):.3f} (h=0.0125 误差={e_rk4[-1]:.2e})")
    print("=" * 88)


def plot_6_linear_phase_portraits() -> None:
    """生成图 1：2×3 二维线性动力系统 6 大经典相图全景。"""
    cases = [
        ("1. 稳定节点 (Sink)", np.array([[-2.2, 0.8], [0.8, -2.2]]), r"$\lambda_1=-3.0,\;\lambda_2=-1.4$ ($\tau<0,\,\Delta>0$)", "sink"),
        ("2. 不稳定节点 (Source)", np.array([[2.0, 0.7], [0.7, 2.0]]), r"$\lambda_1=1.3,\;\lambda_2=2.7$ ($\tau>0,\,\Delta>0$)", "source"),
        ("3. 鞍点 (Saddle)", np.array([[1.0, 2.0], [2.0, 1.0]]), r"$\lambda_1=-1,\;\lambda_2=+3$ ($\Delta=-3<0$)", "saddle"),
        ("4. 稳定焦点 (Stable Spiral)", np.array([[-0.5, -2.0], [2.0, -0.5]]), r"$\lambda=-0.5\pm 2i$ ($\tau<0,\,\Delta>\tau^2/4$)", "spiral_s"),
        ("5. 不稳定焦点 (Unstable Spiral)", np.array([[0.45, -2.0], [2.0, 0.45]]), r"$\lambda=+0.45\pm 2i$ ($\tau>0,\,\Delta>\tau^2/4$)", "spiral_u"),
        ("6. 中心 (Center)", np.array([[0.0, -2.0], [1.2, 0.0]]), r"$\lambda=\pm i\sqrt{2.4}$ ($\tau=0,\,\Delta>0$)", "center"),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(14.6, 9.0))
    xg = np.linspace(-PHASE_LIM, PHASE_LIM, 140)
    X, Y = np.meshgrid(xg, xg)
    for ax, (title, A, subtitle, kind) in zip(axes.flat, cases):
        U, V = A[0, 0] * X + A[0, 1] * Y, A[1, 0] * X + A[1, 1] * Y
        ax.streamplot(xg, xg, U, V, color=np.hypot(U, V), cmap="winter" if kind in ("sink", "spiral_s") else "viridis",
                      linewidth=1.25, density=1.15, arrowsize=1.05, zorder=2)
        if kind in ("sink", "source", "saddle"):
            vals, vecs = np.linalg.eig(A)
            s_line = np.linspace(-PHASE_LIM, PHASE_LIM, 100)
            for lam_v, v_col in zip(vals.real, vecs.T.real):
                v_u = v_col / np.linalg.norm(v_col)
                ax.plot(s_line * v_u[0], s_line * v_u[1], color=(PALETTE["green"] if lam_v < 0 else PALETTE["red"]),
                        ls=("-" if kind == "saddle" else "--"), lw=2.1, alpha=0.88, zorder=4)
        pt_col = PALETTE["green"] if kind in ("sink", "spiral_s") else (PALETTE["orange"] if kind == "center" else PALETTE["red"])
        ax.scatter([0.0], [0.0], color=pt_col, s=75, edgecolor="white", linewidth=1.5, zorder=6)
        ax.set_xlim(-PHASE_LIM, PHASE_LIM); ax.set_ylim(-PHASE_LIM, PHASE_LIM); ax.set_aspect("equal")
        ax.set_title(f"{title}\n{subtitle}", fontsize=10.8, pad=7); ax.set_xlabel("$x_1$", fontsize=9.8); ax.set_ylabel("$x_2$", fontsize=9.8)
    fig.suptitle(r"二维线性动力系统 $\dot{\mathbf{x}} = \mathbf{A}\mathbf{x}$ 六大经典相平面全景（$\tau=\mathrm{tr}(\mathbf{A}),\;\Delta=\det(\mathbf{A})$）",
                 fontsize=13.5, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96], h_pad=1.6, w_pad=1.6)
    save_fig(fig, "ch25_2d_linear_phase_portraits.png")
    plt.close(fig)


def plot_stiff_comparison_and_stability_regions() -> None:
    """生成图 2：例题 25.3 刚性方程数值爆炸对比 + 复平面绝对稳定性区域 |R(z)| <= 1 全景。"""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.6))
    lam = LAMBDA_STIFF
    f_stiff = lambda tv, yv: -lam * (yv - np.cos(tv))
    y_stiff_exact = lambda tv: (lam**2 * np.cos(tv) + lam * np.sin(tv) - lam**2 * np.exp(-lam * tv)) / (lam**2 + 1.0)
    t_fine = np.linspace(0.0, STIFF_T_MAX, 600)
    t_steps = np.arange(0.0, STIFF_T_MAX + 1e-12, STIFF_H)
    y_eu, y_rk4 = solve_explicit_euler(f_stiff, 0.0, t_steps), solve_rk4(f_stiff, 0.0, t_steps)
    y_imp = np.empty_like(t_steps); y_imp[0] = 0.0
    for n in range(len(t_steps) - 1):
        y_imp[n + 1] = (y_imp[n] + STIFF_H * lam * np.cos(t_steps[n + 1])) / (1.0 + STIFF_H * lam)

    ax1.plot(t_fine, y_stiff_exact(t_fine), color=PALETTE["dark"], lw=2.8, label="精确解析解 $y^*(t)$", zorder=5)
    ax1.plot(t_steps, y_imp, color=PALETTE["green"], marker="o", ms=5.0, lw=2.2, label=rf"隐式 Euler（$h={STIFF_H}$，A-稳定，稳健紧贴！）", zorder=6)
    ax1.plot(t_steps[:12], y_rk4[:12], color=PALETTE["orange"], marker="s", ms=4.5, lw=2.1, ls="--", label=rf"经典 RK4（$h={STIFF_H} > 0.0557$，越界振荡爆炸！）", zorder=4)
    ax1.plot(t_steps[:6], y_eu[:6], color=PALETTE["red"], marker="^", ms=5.0, lw=2.1, ls="-.", label=rf"显式 Euler（$h={STIFF_H} > 0.04$，瞬间翻飞发散！）", zorder=4)
    ax1.set_xlim(0.0, STIFF_T_MAX); ax1.set_ylim(-3.2, 3.6); ax1.set_xlabel("时间 $t$"); ax1.set_ylabel("$y(t)$")
    ax1.set_title(rf"例题 25.3 刚性方程 $\dot{{y}}=-50(y-\cos t)$（$h={STIFF_H},\; z=-3.0$）", pad=10)
    ax1.legend(loc="lower right", fontsize=8.3, framealpha=0.95)
    ax1.annotate("隐式 Euler 放大因子\n$R(-3)=1/4\\in(0,1)$\n大步流星绝不发散！", xy=(0.78, y_stiff_exact(0.78)), xytext=(0.66, 2.05),
                 fontsize=8.5, color=PALETTE["green"], fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#b8e0b8", alpha=0.95),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=1.4), zorder=7)

    re_g, im_g = np.linspace(-4.2, 2.4, 420), np.linspace(-3.4, 3.4, 420)
    RE, IM = np.meshgrid(re_g, im_g); Z = RE + 1j * IM
    R_eu, R_rk2 = np.abs(1.0 + Z), np.abs(1.0 + Z + 0.5 * Z**2)
    R_rk4 = np.abs(1.0 + Z + 0.5 * Z**2 + (Z**3) / 6.0 + (Z**4) / 24.0)
    R_imp = np.abs(1.0 / np.where(np.abs(1.0 - Z) < 1e-9, 1e-9, 1.0 - Z))

    ax2.contourf(RE, IM, R_imp, levels=[0.0, 1.0], colors=[PALETTE["green"]], alpha=0.14, zorder=1)
    ax2.contour(RE, IM, R_imp, levels=[1.0], colors=[PALETTE["green"]], linewidths=2.0, linestyles="--", zorder=3)
    for R_m, col, al, lw in [(R_rk4, PALETTE["blue"], 0.22, 2.2), (R_rk2, PALETTE["orange"], 0.22, 1.9), (R_eu, PALETTE["red"], 0.28, 2.1)]:
        ax2.contourf(RE, IM, R_m, levels=[0.0, 1.0], colors=[col], alpha=al, zorder=2)
        ax2.contour(RE, IM, R_m, levels=[1.0], colors=[col], linewidths=lw, zorder=4)
    ax2.axvline(0.0, color=PALETTE["dark"], lw=1.1, alpha=0.65); ax2.axhline(0.0, color=PALETTE["dark"], lw=1.1, alpha=0.65)
    ax2.scatter([-3.0], [0.0], color=PALETTE["purple"], marker="*", s=180, edgecolor="white", lw=0.8, zorder=8)
    ax2.annotate("例题 25.3 测试点 $z=-3.0$\n落在 RK4 $(-2.785)$ 之外，\n稳在隐式 Euler 绿区之内！", xy=(-3.0, 0.08), xytext=(-4.05, 1.85),
                 fontsize=8.4, color=PALETTE["purple"], fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#d5bce8", alpha=0.95),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["purple"], lw=1.5), zorder=9)
    ax2.plot([], [], color=PALETTE["red"], lw=2.2, label=r"显式 Euler：$|1+z|\leq 1$（实轴 $[-2, 0]$）")
    ax2.plot([], [], color=PALETTE["orange"], lw=2.0, label=r"中点 RK2（实轴 $[-2, 0]$）")
    ax2.plot([], [], color=PALETTE["blue"], lw=2.2, label=r"经典 RK4（实轴 $[-2.785, 0]$）")
    ax2.plot([], [], color=PALETTE["green"], lw=2.0, ls="--", label=r"隐式 Euler：$|z-1|\geq 1$（全左半平面 A-稳定！）")
    ax2.set_xlim(-4.2, 2.4); ax2.set_ylim(-3.4, 3.4); ax2.set_aspect("equal")
    ax2.set_xlabel(r"$\mathrm{Re}(z) = \mathrm{Re}(h\lambda)$"); ax2.set_ylabel(r"$\mathrm{Im}(z) = \mathrm{Im}(h\lambda)$")
    ax2.set_title(r"复平面绝对稳定性区域 $|R(z)| \leq 1$（显式受限 vs 隐式 A-稳定）", pad=10)
    ax2.legend(loc="lower right", fontsize=8.0, framealpha=0.95)
    fig.tight_layout(w_pad=2.2)
    save_fig(fig, "ch25_stiff_solvers_and_stability.png")
    plt.close(fig)


if __name__ == "__main__":
    apply_style()
    run_symbolic_and_numeric_verifications()
    plot_6_linear_phase_portraits()
    plot_stiff_comparison_and_stability_regions()
```

---

## 7. 本章小结与分级刻意练习（Summary & Exercises）

### 核心脉络与记忆锚点
1. **线性系统一切尽在谱与 Jordan 块**：$\dot{\mathbf{x}}=\mathbf{A}\mathbf{x}$ 的唯一解为 $e^{t\mathbf{A}}\mathbf{x}_0$（非齐次由 Duhamel 公式给出）；渐近稳定 $\iff \mathbf{A}$ Hurwitz（全左半平面特征值），Lyapunov 稳定允许虚轴特征值但**严禁出现亏损 Jordan 块**；2D 相平面靠 $(\tau,\Delta)$ 一眼切分节点、焦点、鞍点、中心 6 大形态。
2. **非线性稳定性双翼（线性化 + Lyapunov 直接法）**：双曲平衡点（$\mathrm{Re}(\lambda_i)\neq 0$）局部命运由雅可比 $\mathbf{J}_{\mathbf{f}}(\mathbf{x}^*)$ 决定（用 Lyapunov 方程造二次能量碗即可无跳步严证！）；一旦出现纯虚/零特征值，线性化彻底失灵，必须诉诸构造广义能量碗 $V(\mathbf{x})>0$ 与轨道导数 $\dot{V}=\nabla V^\top\mathbf{f}\le 0$（或 $<0$）的 **Lyapunov 直接法**！
3. **数值求解器的核心矛盾是“精度阶 vs 刚性稳定区”**：单步截断误差 $O(h^{p+1})$ 经离散 Grönwall 累积为全局 $O(h^p)$（Euler $O(h)$、RK2 $O(h^2)$、RK4 $O(h^4)$）；但任何显式 RK 法的绝对稳定区 $|R(z)|\le 1$ 皆有界，遇到刚性方程（大负特征值）必遭步长锁死，唯有隐式法（如 A-稳定且 L-稳定的隐式 Euler）可大步稳健求解！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题

**练习 1（临界虚轴 Jordan 块失稳与线性化边界辨析）**
1. 考察二维线性系统 $\dot{\mathbf{x}} = \begin{bmatrix}0 & 1 \\ 0 & 0\end{bmatrix}\mathbf{x}$。它的两个特征值都是 $\lambda_1 = \lambda_2 = 0$（$\mathrm{Re}(\lambda_i) \le 0$！），请显式求出 $e^{t\mathbf{A}}\mathbf{x}_0$，说明原点为什么**不是 Lyapunov 稳定的**，并用定理 25.2 点破原因；
2. 考察一维非线性方程 $\dot{x} = -x^3$ 与 $\dot{x} = +x^3$。两者在原点 $x^*=0$ 处的线性化导数都是 $0$（完全相同！），分别用 Lyapunov 函数 $V(x)=\frac{1}{2}x^2$（或直接求解）判定它们截然相反的稳定性。

**练习 2（显式法为何永远不可能 A-稳定？）**
任意 $s$ 阶显式 Runge-Kutta 方法作用在 Dahlquist 测试方程 $\dot{y}=\lambda y$ 上时，其稳定性放大因子 $R(z)$ 必然是一个次数 $\ge 1$ 的多项式 $R(z) = 1 + z + \cdots + c_s z^s$（$c_s \neq 0$）。用第 05–06 章极限性质说明：为什么不存在任何显式 Runge-Kutta 方法是 A-稳定的？

---

#### 🟡 计算与手推证明题

**练习 3（二维非线性系统全部平衡点与局部相图体检）**
考察经典竞争物种（Lotka-Volterra 竞争模型）二维非线性系统：
$$\dot{x} = x(3 - x - 2y), \qquad \dot{y} = y(2 - x - y)$$
1. 求出该系统的全部 4 个平衡点；
2. 逐一计算每个平衡点处的雅可比矩阵 $\mathbf{J}_{\mathbf{f}}$、特征值，并用迹-行列式准则判定它们的局部相图类型与稳定性（特别找出共存平衡点 $(1, 1)$ 是吸引点还是鞍点！）。

**练习 4（构造非线性梯度流与阻尼系统的 Lyapunov 函数）**
1. **梯度流（Gradient Flow）**：设 $f \in C^2(\mathbb{R}^n)$ 在原点 $\mathbf{0}$ 取严格局部极小值（$f(\mathbf{0})=0$，且在某邻域 $U$ 内 $f(\mathbf{x})>0$、$\nabla f(\mathbf{x})\neq\mathbf{0}$ 对一切 $\mathbf{x}\in U\setminus\{\mathbf{0}\}$ 成立）。证明连续时间梯度流动力系统 $\dot{\mathbf{x}} = -\nabla f(\mathbf{x})$ 的原点必是**局部渐近稳定**的！（为第 52 章梯度下降奠基！）
2. 考察二维非线性系统 $\dot{x} = -x + 2y^3,\; \dot{y} = -x y^2 - y$。尝试构造形如 $V(x, y) = a x^2 + b y^m$（$a, b > 0$，正偶数 $m$）的 Lyapunov 函数，通过精准对齐并消去交叉项严证原点**全局渐近稳定**！

**练习 5（梯形法 / Crank-Nicolson 方法：2 阶且 A-稳定但非 L-稳定！）**
考虑隐式**梯形法（Trapezoidal Rule / Crank-Nicolson）**：
$$y_{n+1} = y_n + \frac{h}{2}\Big(f(t_n, y_n) + f(t_{n+1}, y_{n+1})\Big)$$
1. 代入测试方程 $\dot{y}=\lambda y$，推导其稳定性放大因子 $R(z) = \dfrac{1 + z/2}{1 - z/2}$；
2. **零跳步证明** $|R(z)| \le 1 \iff \mathrm{Re}(z) \le 0$（即其绝对稳定性区域**分毫不差恰好等于整个左半复平面**，严格 A-稳定！）；
3. 计算 $\lim_{\mathrm{Re}(z)\to -\infty} R(z) = -1$，说明与隐式 Euler（$R(-\infty)=0$）相比，梯形法在极大刚性步长 $|h\lambda|\gg 1$ 下会出现什么数值现象？

---

#### 🔵 Python 探索与验证题

**练习 6（Lorenz 混沌吸引子 / Van der Pol 极限环的 RK4 数值实验）**
复制并修改脚本 [`scripts/ch25_dynamical_systems_lyapunov_rk4.py`](../scripts/ch25_dynamical_systems_lyapunov_rk4.py)：
1. 将 `solve_rk4` 扩展为向量版，对经典非线性 **Van der Pol 振子** $\dot{x}_1 = x_2,\; \dot{x}_2 = \mu(1 - x_1^2)x_2 - x_1$（取 $\mu=1.5$）从圆内 $(0.1, 0)$ 与圆外 $(3.0, 2.0)$ 两个初值出发积分至 $t=25$，在相平面上直观见证所有轨道共同收敛至同一条封闭**极限环（Limit Cycle）**；
2. 当把刚性参数拉大到 $\mu = 50$ 时，亲自实测固定步长 $h=0.05$ 的 RK4 何时崩溃，以及需要多小的步长才能稳住（体验非线性刚性系统的真实威力！）。

---

<details>
<summary>查看分步参考解答（严禁跳步）</summary>

#### 练习 1 解答
1. 因为 $\mathbf{A}^2 = \mathbf{O}$（二阶幂零 Jordan 块！），矩阵指数精准截断为两项：
   $$e^{t\mathbf{A}} = \mathbf{I}_2 + t\mathbf{A} = \begin{bmatrix}1 & t \\ 0 & 1\end{bmatrix} \;\implies\; \mathbf{x}(t) = \begin{bmatrix}x_1(0) + t\,x_2(0) \\ x_2(0)\end{bmatrix}$$
   只要初值取在离原点任意近的点 $(0, \delta/2)^\top$（$x_2(0)\neq 0$），则 $x_1(t) = \frac{\delta}{2}t \to +\infty$，必然逃出任何有界 $\varepsilon$-球，故**不稳定**！原因正是定理 25.2 指出的：虚轴特征值 $\lambda=0$ 出现了阶数 $m=2$ 的**亏损 Jordan 块**（$m_g(0)=1 < 2=m_a(0)$）！
2. 对 $\dot{x} = -x^3$，取全局正定径向无界 Lyapunov 函数 $V(x)=\frac{1}{2}x^2$，则 $\dot{V} = x(-x^3) = -x^4 < 0\;(\forall x\neq 0)$，由定理 25.3（3）知原点**全局渐近稳定**；而对 $\dot{x}=+x^3$，解为 $x(t) = \frac{x_0}{\sqrt{1 - 2 x_0^2 t}}$，任意非零初值不仅逃离原点，甚至在有限时刻 $t^* = \frac{1}{2x_0^2}$ 爆破至无穷，故**剧烈不稳定**！$\blacksquare$

#### 练习 2 解答
设 $R(z) = 1 + z + \cdots + c_s z^s$（$s\ge 1,\; c_s\neq 0$）。当沿负实轴取 $z = -x \to -\infty$（$x > 0$）时，最高次项主导极限：
$$\lim_{x\to+\infty} |R(-x)| = \lim_{x\to+\infty} |c_s| x^s \left|1 + \frac{c_{s-1}}{c_s(-x)} + \cdots + \frac{1}{c_s(-x)^s}\right| = +\infty$$
因此必然存在足够大的 $x_0 > 0$ 使 $|R(-x_0)| > 1$，故左半复平面不可能全包含在稳定区 $|R(z)|\le 1$ 内——**任何显式 RK 方法都绝不可能 A-稳定！**$\blacksquare$

#### 练习 3 解答
1. **求全部 4 个平衡点**：解 $x(3-x-2y)=0,\; y(2-x-y)=0$，按 $x, y$ 是否为零分四种情况：
   - $x=0, y=0 \implies \mathbf{p}_1 = (0, 0)$；
   - $x=0, y\neq 0 \implies 2-y=0 \implies \mathbf{p}_2 = (0, 2)$；
   - $x\neq 0, y=0 \implies 3-x=0 \implies \mathbf{p}_3 = (3, 0)$；
   - $x\neq 0, y\neq 0 \implies \begin{cases}x+2y=3\\ x+y=2\end{cases} \implies \mathbf{p}_4 = (1, 1)$。
2. **雅可比矩阵与逐点体检**：一般雅可比矩阵为
   $$\mathbf{J}_{\mathbf{f}}(x, y) = \begin{bmatrix}3 - 2x - 2y & -2x \\ -y & 2 - x - 2y\end{bmatrix}$$
   - **$\mathbf{p}_1=(0,0)$**：$\mathbf{J} = \begin{bmatrix}3&0\\0&2\end{bmatrix}$，特征值 $3, 2 > 0 \implies$ **不稳定节点（Source）**；
   - **$\mathbf{p}_2=(0,2)$**：$\mathbf{J} = \begin{bmatrix}-1&0\\-2&-2\end{bmatrix}$，下三角阵特征值 $-1, -2 < 0 \implies$ **局部渐近稳定节点（Sink）**；
   - **$\mathbf{p}_3=(3,0)$**：$\mathbf{J} = \begin{bmatrix}-3&-6\\0&-1\end{bmatrix}$，上三角阵特征值 $-3, -1 < 0 \implies$ **局部渐近稳定节点（Sink）**；
   - **$\mathbf{p}_4=(1,1)$**：$\mathbf{J} = \begin{bmatrix}-1&-2\\-1&-1\end{bmatrix}$，迹 $\tau = -2$，行列式 $\Delta = 1 - 2 = -1 < 0$（特征值 $-1 \pm \sqrt{2}$，一正一负！）$\implies$ **不稳定鞍点（Saddle）**！（生态学含义：两个物种不能稳定共存，根据初值落入哪一侧吸引域，最终必有一方胜出独占！）$\blacksquare$

#### 练习 4 解答
1. **梯度流局部渐近稳定证明**：直接取目标函数自身作为 Lyapunov 函数 $V(\mathbf{x}) := f(\mathbf{x})$！由已知条件 $V(\mathbf{0}) = 0$ 且在 $U\setminus\{\mathbf{0}\}$ 上严格正定。计算沿梯度流 $\dot{\mathbf{x}} = -\nabla f(\mathbf{x})$ 的轨道导数：
   $$\dot{V}(\mathbf{x}) = \nabla f(\mathbf{x})^\top\big(-\nabla f(\mathbf{x})\big) = -\|\nabla f(\mathbf{x})\|_2^2 < 0 \qquad (\forall\,\mathbf{x}\in U\setminus\{\mathbf{0}\})$$
   由定理 25.3（2）立得原点严格局部渐近稳定！
2. **精准配平构造 $V(x, y) = a x^2 + b y^4$**：计算轨道导数：
   $$\dot{V} = 2ax(-x + 2y^3) + 4by^3(-x y^2 - y) = -2ax^2 - 4by^4 + (4a\,x y^3 - 4b\,x y^5)$$
   哦，仔细看！$4a x y^3$ 与 $-4b x y^5$ 的幂次不同（分别是 $xy^3$ 与 $xy^5$），所以 $y^4$ 消不掉交叉项——必须把 $y$ 的幂次降成 **$y^2$**！试试 $V(x, y) = a x^2 + b y^2$：
   $$\dot{V} = 2ax(-x + 2y^3) + 2by(-x y^2 - y) = -2a x^2 - 2b y^2 + (4a - 2b)\,x y^3$$
   **完美对齐成同一个交叉项 $x y^3$！** 只需令 $4a - 2b = 0 \iff b = 2a$（取 $a = \frac{1}{2},\; b = 1$，即 **$V(x, y) = \frac{1}{2}x^2 + y^2$**），交叉项瞬间灰飞烟灭：
   $$\dot{V}(x, y) = -x^2 - 2y^2 < 0 \qquad (\forall\,(x,y)\neq(0,0))$$
   又因为 $V$ 在全平面 $\mathbb{R}^2$ 上正定且径向无界，由定理 25.3（3），原点严格**全局渐近稳定**！（注意这同时展示了选试探幂次时“对齐交叉项次数”的经典技巧！）$\blacksquare$

#### 练习 5 解答
1. 代入 $\dot{y}=\lambda y$ 得 $y_{n+1} = y_n + \frac{h\lambda}{2}(y_n + y_{n+1}) \implies \left(1 - \frac{z}{2}\right)y_{n+1} = \left(1 + \frac{z}{2}\right)y_n \implies R(z) = \dfrac{1 + z/2}{1 - z/2}$。
2. 设 $z = u + iv$（$u, v \in \mathbb{R}$），直接比较分子分母模长平方（当 $u \le 0$ 时分母 $1-z/2 \neq 0$）：
   $$|R(z)| \le 1 \;\iff\; \left|1 + \frac{z}{2}\right|^2 \le \left|1 - \frac{z}{2}\right|^2 \;\iff\; \left(1 + \frac{u}{2}\right)^2 + \frac{v^2}{4} \le \left(1 - \frac{u}{2}\right)^2 + \frac{v^2}{4}$$
   两边展开消去 $1 + \frac{u^2}{4} + \frac{v^2}{4}$，等价于 $u \le -u \iff 2u \le 0 \iff \mathbf{u = \mathrm{Re}(z) \le 0}$！因此绝对稳定区精确等于整个左半复平面（**A-稳定**）！
3. 当 $\mathrm{Re}(z)\to-\infty$ 时，$\lim R(z) = \lim \frac{1/z + 1/2}{1/z - 1/2} = -1$（故**非 L-稳定**）。这意味着在极大刚性步长 $|h\lambda|\gg 1$ 下，虽然误差不会发散爆炸（$|R(z)|<1$），但快模态误差按 $(-0.99)^n$ 拖着长长的**正负交替锯齿振铃（Spurious Oscillations）**极慢衰减；而隐式 Euler 拥有 $R(-\infty)=0$（L-稳定），一步就把刚性高频噪声碾成 $0$！$\blacksquare$

#### 练习 6 解答
1. 对于 $\mu=1.5$，原点处线性化 $\mathbf{J}=\begin{bmatrix}0&1\\-1&\mu\end{bmatrix}$ 有 $\tau=\mu>0,\;\Delta=1>0$，是不稳定源，但远离原点时阻尼项 $-\mu x_1^2 x_2$ 转为正耗散把轨道压回，于是内外所有轨道被死死夹进同一条唯一的孤立封闭周期轨道（**稳定极限环**）！
2. 当 $\mu=50$ 时，系统成为经典非线性刚性弛豫振子（在慢流形上缓行、到达折点时瞬间剧烈跳变，局部瞬时特征值高达 $-\mu x_1^2 \sim -200$），固定步长 $h=0.05$ 的 RK4 瞬间溢出 NaN，必须把步长压至 $h \lesssim 0.01$ 或换用隐式求解器（如 `scipy.integrate.solve_ivp(..., method="Radau")`）才能稳定精确通关！

</details>
