# 第 40 章：鞅论、停时与相依序列集中

> **从“无记忆”跃升到“公平守恒”**：在 Ch 39 中，马尔可夫链要求系统的未来只依赖当下状态。但在更广阔的数学世界里，很多动态过程带着沉重的全历史记忆（例如每一步都受过去所有观测影响的 Pólya 罐子、信息逐步揭晓的条件期望序列、动态调整下注额的随机积分）——它们既不独立，也不是马尔可夫链！本章引入由 Paul Lévy 与 Joseph Doob 奠基的现代随机分析核心柱石——**鞅（Martingale）**：只要一个过程在“给定至今全部历史信息”的条件下保持期望守恒，我们就能动用**可选停时定理**、**Doob 极大值不等式**、**Azuma-Hoeffding 集中不等式**与**鞅收敛定理**，以极简的优雅手笔横扫强相依随机过程！

---

## 1. 章节导读与知识坐标

### 前置依赖
- **Ch 33（测度论与三大收敛定理）**：$\sigma$-代数（信息的数学化身）、MCT、Fatou 引理与控制收敛定理（DCT）；
- **Ch 34（Kolmogorov 条件期望）**：$\mathbb{E}[X\mid\mathcal{G}]$ 的七大运算律（尤其是“已知信息提出来”、塔性质与条件 Jensen 不等式）；
- **Ch 36（Beta 分布）**：Pólya 罐子鞅的随机极限分布；
- **Ch 37（概率不等式）**：Chernoff 技巧、Hoeffding 引理（定理 37.3）与 McDiarmid 有界差分伏笔；
- **Ch 38（随机变量收敛模式）**：几乎必然收敛、$L^1$ 收敛与一致可积性（UI）伏笔；
- **Ch 39（离散马尔可夫链）**：随机游走常返性与强马尔可夫性中的停时伏笔。

### 本章核心问题
1. **如何用严格测度语言描述“时间流动与不许偷看未来”？** 信息流 $\{\mathcal{F}_t\}$、适配过程、可预测过程与停时 $\tau$ 究竟是如何用 $\sigma$-代数精确刻画的？
2. **真的存在靠“倍投策略”或“见好就收”打败公平赌场的必胜法吗？** 可选停时定理（OST）何时成立、何时悄然失效？为什么它能用 3 行代数秒杀原本要解复杂差分方程的赌徒破产概率、期望游戏时长，甚至掷硬币首次出现 `HTH` 的期望步数？
3. **没有独立性时，如何证明强相依序列的指数级集中与几乎必然收敛？** Azuma-Hoeffding 不等式如何一步将 Ch 37 的 Hoeffding 与 McDiarmid 收入囊中？为什么非负鞅几乎必然收敛，却可能永不 $L^1$ 收敛？

### 本章知识清单
- 信息流 $\{\mathcal{F}_n\}$、适配过程与可预测过程、鞅 / 下鞅 / 上鞅的公理化定义及 $L^2$ 鞅差分正交性；
- 五大核心鞅构造（独立和与二次鞅、De Moivre 指数鞅、Doob 信息揭晓鞅、凸函数下鞅、**鞅变换 / 离散随机积分**）与 **Doob 唯一分解定理**；
- 停时 $\tau$（正反例与封闭运算）、停止鞅 $M_{n \wedge \tau}$ 与 **Doob 可选停时定理（OST 三大护栏零跳步完整证明 + 倍投/首中 $+1$ 失效剖析）**；
- **Doob 极大值不等式**（及 Kolmogorov 极大值推论）与 **Azuma-Hoeffding 相依集中不等式完整证明**（正式统一 Ch 37 Hoeffding 与 McDiarmid！）；
- **Doob 上穿不等式直觉**、**鞅收敛定理**及非一致可积乘积鞅 $M_n \xrightarrow{\text{a.s.}} 0$ 却 $\mathbb{E}[M_n] \equiv 1$ 反例（闭环 Ch 38 一致可积性 UI 伏笔！）。

---

## 2. 从已知出发（平滑过渡）

回顾我们在 Ch 37 证明 McDiarmid 不等式时用过的一个神奇手法：面对非线性函数 $Z = f(X_1, \dots, X_n)$，我们构造了逐步揭晓条件期望的序列 $M_k := \mathbb{E}[Z \mid X_1, \dots, X_k]$，发现每一步的增量 $D_k = M_k - M_{k-1}$ 虽然彼此**并不独立**，却统统满足**条件零均值** $\mathbb{E}[D_k \mid X_1, \dots, X_{k-1}] = 0$！借助 Ch 34 的塔性质与条件 Hoeffding 引理，我们居然一层层“剥洋葱”般把指数期望压了下去！

事实上，你当时已经亲手握住了一把威力远超独立和的通用钥匙——**鞅**！
- 在 Ch 38 中，独立和 $S_n = \sum_{k=1}^n X_k$（$\mathbb{E}[X_k]=0$）要求 $X_{k}$ 与整个过去**完全独立**；
- 而在本章，我们彻底抛弃独立性、甚至抛弃 Ch 39 的马尔可夫性，只保留最核心的一条底线：**给定截至第 $n$ 步的全部历史信息 $\mathcal{F}_n$，下一步的平均变化为 $0$**（$\mathbb{E}[M_{n+1} - M_n \mid \mathcal{F}_n] = 0$）。正是这一条看似轻盈的条件，撑起了从离散组合集中到连续时间 Itô 随机微积分（Ch 42）的整座摩天大楼！

---

## 3. 核心直觉与几何图像（Intuition First）

读懂鞅论，只需要先牢牢立起三幅极其鲜活的直觉画面：

1. **信息流 $\{\mathcal{F}_n\}$ ＝ 不断清晰化的账本**：
   在 Ch 33 中我们建立过直觉：一个子 $\sigma$-代数 $\mathcal{F}_n \subseteq \mathcal{F}$ 就是“截至第 $n$ 步你已经知道哪些事件发生了、哪些没发生”的**信息分辨率**。随着时间 $n = 0, 1, 2, \dots$ 往前走，信息只增不减（绝不会失忆），于是形成一列嵌套增大的 $\sigma$-代数 $\mathcal{F}_0 \subseteq \mathcal{F}_1 \subseteq \mathcal{F}_2 \subseteq \cdots$。
   - **适配（Adapted）**：$M_n$ 在第 $n$ 步开牌后就能读出数值（例如此刻的账户余额）；
   - **可预测（Predictable）**：$H_n$ 在第 $n$ 步**开牌之前**（仅凭 $\mathcal{F}_{n-1}$）就必须敲定（例如你在第 $n$ 局开牌前推上赌桌的筹码额——赌场绝不允许你看完牌面再改注！）。

2. **鞅、下鞅、上鞅 ＝ 公平、有利、不利的动态游戏**：
   - **鞅（Martingale）**：$\mathbb{E}[M_{n+1} \mid \mathcal{F}_n] = M_n$（**公平游戏**——无论前面连赢还是连输，对明天余额的最佳理性预测正好等于今天余额）；
   - **下鞅（Submartingale）**：$\mathbb{E}[X_{n+1} \mid \mathcal{F}_n] \ge X_n$（**有利游戏**——平均来看被底部托着往上漂）；
   - **上鞅（Supermartingale）**：$\mathbb{E}[X_{n+1} \mid \mathcal{F}_n] \le X_n$（**不利游戏**——平均来看被顶部压着往下掉）。
   *(记法口诀：“下”托着往上涨，“上”压着往下掉；正好对应偏微分方程中下调和/上调和函数的几何上下界！)*

3. **停时（Stopping Time）＝ 不带时光机的止损指令**：
   什么是停时 $\tau$？它是一个随机的“收手离场时刻”，铁律只有一条：**在任何时刻 $n$，你只凭截至当天的历史账本 $\mathcal{F}_n$，就必须能百分之百判定“此刻是不是已经该收手了”（即 $\{\tau \le n\} \in \mathcal{F}_n$）**！
   - ✅ **是停时**：“第一次余额涨到 $+10$ 元或跌破 $-6$ 元就离场”、“第三次掷出正面就停止”；
   - ❌ **不是停时**：“在全天余额达到最高峰的那一刻离场”——你站在中午 12 点，怎么可能不偷看下午的走势就知道此刻是不是全天最高峰呢？！

---

## 4. 严谨定义、核心定理与无跳步推导（Rigorous Core）

### 4.1 信息流、适配/可预测过程与鞅体系

#### 定义 40.1（信息流、适配过程与可预测过程）
设 $(\Omega, \mathcal{F}, P)$ 为概率空间。
1. **信息流（Filtration）**：一列单调递增的子 $\sigma$-代数 $\{\mathcal{F}_n\}_{n=0}^\infty$，满足 $\mathcal{F}_0 \subseteq \mathcal{F}_1 \subseteq \mathcal{F}_2 \subseteq \cdots \subseteq \mathcal{F}$。给定随机过程 $\{X_n\}_{n=0}^\infty$，其**自然信息流（Natural Filtration）**定义为 $\mathcal{F}_n^X := \sigma(X_0, X_1, \dots, X_n)$（由前 $n$ 步观测生成的最小 $\sigma$-代数）。
2. **适配过程（Adapted Process）**：随机过程 $\{M_n\}_{n=0}^\infty$ 称为关于 $\{\mathcal{F}_n\}$ **适配的**，若对每个 $n \ge 0$，$M_n$ 都是 $\mathcal{F}_n$-可测的。
3. **可预测过程（Predictable Process）**：随机过程 $\{H_n\}_{n=1}^\infty$ 称为关于 $\{\mathcal{F}_n\}$ **可预测的**，若对每个 $n \ge 1$，$H_n$ 都是 **$\mathcal{F}_{n-1}$-可测的**。

#### 定义 40.2（鞅、下鞅与上鞅）
设 $\{M_n\}_{n=0}^\infty$ 是关于信息流 $\{\mathcal{F}_n\}_{n=0}^\infty$ 的随机过程。若满足以下三条公理：
1. **适配性**：对一切 $n \ge 0$，$M_n$ 是 $\mathcal{F}_n$-可测的；
2. **可积性**：对一切 $n \ge 0$，$\mathbb{E}[|M_n|] < \infty$（保证条件期望良定义！）；
3. **条件期望演化律**：对一切 $n \ge 0$，
   - 若 $\mathbb{E}[M_{n+1} \mid \mathcal{F}_n] \;=\; M_n \ \text{a.s.}$，称 $\{M_n\}$ 为**鞅（Martingale）**；
   - 若 $\mathbb{E}[M_{n+1} \mid \mathcal{F}_n] \;\ge\; M_n \ \text{a.s.}$，称 $\{M_n\}$ 为**下鞅（Submartingale）**；
   - 若 $\mathbb{E}[M_{n+1} \mid \mathcal{F}_n] \;\le\; M_n \ \text{a.s.}$，称 $\{M_n\}$ 为**上鞅（Supermartingale）**。

*(注：显然 $\{M_n\}$ 是上鞅 $\iff \{-M_n\}$ 是下鞅；$\{M_n\}$ 是鞅 $\iff$ 它既是下鞅又是上鞅！)*

**两条立竿见影的推论（塔性质 2 行严证！）**：
1. **多步期望守恒**：由 **Ch 34 条件期望塔性质**，对任意 $m \le n$ 反复迭代得 $\mathbb{E}[M_n \mid \mathcal{F}_m] = M_m$ a.s.（下鞅为 $\ge$，上鞅为 $\le$）；再取全期望得：鞅满足 **$\mathbb{E}[M_n] = \mathbb{E}[M_0]$ 恒定不变**（下鞅单调不减，上鞅单调不增）！
2. **$L^2$ 鞅差分正交性（广义勾股定理！）**：记**鞅差分（Martingale Difference）** $D_k := M_k - M_{k-1}$（满足 $\mathbb{E}[D_k \mid \mathcal{F}_{k-1}] = 0$ a.s.）。若 $\mathbb{E}[M_n^2] < \infty$，则对任意 $1 \le j < k \le n$，因 $D_j$ 是 $\mathcal{F}_{k-1}$-可测的，由 Ch 34 塔性质与“已知信息提出来”：
   $$\mathbb{E}[D_j D_k] \;=\; \mathbb{E}\big[\mathbb{E}[D_j D_k \mid \mathcal{F}_{k-1}]\big] \;=\; \mathbb{E}\big[D_j\,\mathbb{E}[D_k \mid \mathcal{F}_{k-1}]\big] \;=\; \mathbb{E}[D_j \cdot 0] \;=\; 0$$
   因此任意不同时刻的鞅差分**两两正交（不相关）**！即使它们高度相依，总方差依然严格可加：
   $$\mathrm{Var}(M_n) \;=\; \mathrm{Var}(M_0) + \sum_{k=1}^n \mathbb{E}[D_k^2]$$

---

#### 五大经典鞅构造（零跳步验算清单）

| 构造家族 | 数学定义（设 $\mathcal{F}_n = \sigma(X_1, \dots, X_n)$） | 鞅性一步验算核心 |
| :--- | :--- | :--- |
| **1. 独立和与二次鞅** | 设 $X_k$ 独立，均值 $0$、方差 $\sigma_k^2$。令 $S_n = \sum_{k=1}^n X_k$，以及 $Q_n := S_n^2 - \sum_{k=1}^n \sigma_k^2$ | $\mathbb{E}[S_{n+1}^2 \mid \mathcal{F}_n] = S_n^2 + 2S_n\underbrace{\mathbb{E}[X_{n+1}]}_{0} + \sigma_{n+1}^2$，移去 $\sigma_{n+1}^2$ 即得 $Q_n$ 为鞅！ |
| **2. De Moivre / Wald 指数鞅** | 设 $X_k$ i.i.d.，$M_X(\lambda) = \mathbb{E}[e^{\lambda X_1}] < \infty$。令 $Z_n(\lambda) := \dfrac{e^{\lambda S_n}}{[M_X(\lambda)]^n}$ | $\mathbb{E}[Z_{n+1} \mid \mathcal{F}_n] = Z_n \cdot \dfrac{\mathbb{E}[e^{\lambda X_{n+1}}]}{M_X(\lambda)} = Z_n$！（非对称游走取 $e^\lambda = q/p$ 恰好令 $M_X(\lambda)=1$ 得 $(q/p)^{S_n}$！） |
| **3. Doob 信息揭晓鞅** | 任给可积变量 $Z \in L^1$ 与任意信息流 $\{\mathcal{F}_n\}$，令 $M_n := \mathbb{E}[Z \mid \mathcal{F}_n]$ | 可积性由条件 Jensen $\mathbb{E}[|M_n|] \le \mathbb{E}[|Z|] < \infty$；鞅性由塔性质 $\mathbb{E}[\mathbb{E}[Z\mid\mathcal{F}_{n+1}]\mid\mathcal{F}_n] = \mathbb{E}[Z\mid\mathcal{F}_n] = M_n$！ |
| **4. 凸函数造下鞅** | 若 $M_n$ 是鞅、$\phi$ 为凸函数且 $\mathbb{E}[|\phi(M_n)|] < \infty$，则 $\phi(M_n)$ 是下鞅 | 直接由 Ch 34 条件 Jensen：$\mathbb{E}[\phi(M_{n+1})\mid\mathcal{F}_n] \ge \phi(\mathbb{E}[M_{n+1}\mid\mathcal{F}_n]) = \phi(M_n)$！（如 $|M_n|, M_n^2, e^{\lambda M_n}$ 皆下鞅！） |
| **5. 鞅变换（离散随机积分）** | 设 $H_k$ 有界可预测，定义 $(H \bullet M)_0 := 0$，$(H \bullet M)_n := \sum_{k=1}^n H_k(M_k - M_{k-1})$ | 见下方定理 40.1——它是 Ch 42 连续时间 Itô 随机积分 $\int_0^t H_s\,dW_s$ 的精确离散原型！ |

---

#### 定理 40.1（鞅变换定理：“你无法靠下注策略打败公平赌场！”）
设 $\{M_n\}_{n=0}^\infty$ 是关于 $\{\mathcal{F}_n\}$ 的鞅，$\{H_n\}_{n=1}^\infty$ 是**有界可预测过程**（即对每个 $n \ge 1$，$H_n$ 是 $\mathcal{F}_{n-1}$-可测且存在常数 $C_n < \infty$ 使 $|H_n| \le C_n$ a.s.）。则鞅变换过程 $(H \bullet M)_n := \sum_{k=1}^n H_k (M_k - M_{k-1})$ 仍是关于 $\{\mathcal{F}_n\}$ 的**鞅**！（特别地，若 $M$ 是上鞅且 $H_n \ge 0$ 有界可预测，则 $(H \bullet M)$ 仍是上鞅！）

**零跳步证明（3 行！）**：
1. 适配性与可积性：$H_k \in \mathcal{F}_{k-1} \subseteq \mathcal{F}_n$ 且 $M_k \in \mathcal{F}_n$（$k \le n$），故 $(H\bullet M)_n$ 适配；由有界性 $\mathbb{E}[|(H\bullet M)_n|] \le \sum_{k=1}^n C_k(\mathbb{E}[|M_k|] + \mathbb{E}[|M_{k-1}|]) < \infty$；
2. 鞅性：考察单步增量 $(H\bullet M)_{n+1} - (H\bullet M)_n = H_{n+1}(M_{n+1} - M_n)$。因为 **$H_{n+1}$ 是 $\mathcal{F}_n$-可测的**，调用 Ch 34 “已知信息提出来”法则：
   $$\mathbb{E}\big[(H\bullet M)_{n+1} - (H\bullet M)_n \mid \mathcal{F}_n\big] \;=\; H_{n+1}\,\mathbb{E}\big[M_{n+1} - M_n \mid \mathcal{F}_n\big] \;=\; H_{n+1} \cdot 0 \;=\; 0 \quad \text{a.s.}$$
   移项即得 $\mathbb{E}[(H\bullet M)_{n+1} \mid \mathcal{F}_n] = (H\bullet M)_n$ a.s.！$\blacksquare$

---

#### 定理 40.2（Doob 分解定理：剥离“纯噪声鞅”与“可预测趋势”）
设 $\{X_n\}_{n=0}^\infty$ 是关于 $\{\mathcal{F}_n\}$ 的任意适配可积过程。则存在**（几乎必然意义下）唯一**的分解：
$$X_n \;=\; M_n + A_n \qquad (n \ge 0)$$
其中 $\{M_n\}$ 是鞅，$\{A_n\}$ 是满足 $A_0 = 0$ 的**可预测过程**（称 $A_n$ 为**补偿器，Compensator**）。而且：$\{X_n\}$ 是下鞅 $\iff \{A_n\}$ 几乎必然单调不减（$0 = A_0 \le A_1 \le A_2 \le \cdots$ a.s.）！

**零跳步证明（存在 + 唯一，各 3 行！）**：
- **存在性（直接构造！）**：令 $A_0 := 0$，对每个 $n \ge 1$ 逐项累加每一步的条件预期漂移：
  $$A_n \;:=\; \sum_{k=1}^n \mathbb{E}\big[X_k - X_{k-1} \mid \mathcal{F}_{k-1}\big], \qquad M_n \;:=\; X_n - A_n$$
  显然 $A_n$ 中每一项皆 $\mathcal{F}_{k-1} \subseteq \mathcal{F}_{n-1}$-可测，故 $A_n$ 可预测；检验 $M_n$ 的单步条件增量：
  $$\mathbb{E}[M_n - M_{n-1} \mid \mathcal{F}_{n-1}] \;=\; \mathbb{E}[X_n - X_{n-1} \mid \mathcal{F}_{n-1}] - (A_n - A_{n-1}) \;=\; 0 \quad \text{a.s.}$$
  故 $M_n$ 是鞅！且 $X$ 为下鞅 $\iff$ 每步增量 $A_n - A_{n-1} = \mathbb{E}[X_n - X_{n-1} \mid \mathcal{F}_{n-1}] \ge 0$ a.s. $\iff A_n$ 单调不减！
- **唯一性**：若存在两组分解 $M_n + A_n = M_n' + A_n'$，则差值 $A_n - A_n' = M_n' - M_n$ 既是鞅又是可预测过程！于是 $A_n - A_n' - (A_{n-1} - A_{n-1}')$ 本身 $\mathcal{F}_{n-1}$-可测，取关于 $\mathcal{F}_{n-1}$ 的条件期望一方面等于它自己，另一方面因是鞅差分等于 $0$！归纳结合 $A_0 = A_0' = 0$ 立得 $A_n = A_n'$ 且 $M_n = M_n'$ a.s.！$\blacksquare$

*(例：对 $L^2$ 鞅 $M_n$，下鞅 $X_n = M_n^2$ 的 Doob 补偿器正是著名的**可预测二次变差** $\langle M \rangle_n := \sum_{k=1}^n \mathbb{E}[(M_k - M_{k-1})^2 \mid \mathcal{F}_{k-1}]$——它将成为 Ch 41–42 布朗运动二次变差 $(dW_t)^2 = dt$ 的直接先驱！)*

---

### 4.2 停时与可选停时定理（Optional Stopping Theorem, OST）

#### 定义 40.3（停时，Stopping Time）
设 $\{\mathcal{F}_n\}_{n=0}^\infty$ 为信息流。取值于 $\{0, 1, 2, \dots\} \cup \{\infty\}$ 的随机变量 $\tau$ 称为关于 $\{\mathcal{F}_n\}$ 的**停时**，若对一切整数 $n \ge 0$，均有
$$\{\tau \le n\} \;\in\; \mathcal{F}_n \qquad \Big(\text{等价于}\;\forall n \ge 0,\; \{\tau = n\} \in \mathcal{F}_n\Big)$$
- **两式等价验证**：若 $\{\tau \le n\} \in \mathcal{F}_n$，则 $\{\tau = n\} = \{\tau \le n\} \setminus \{\tau \le n-1\} \in \mathcal{F}_n$（因为 $\mathcal{F}_{n-1} \subseteq \mathcal{F}_n$）；反之，若 $\{\tau = k\} \in \mathcal{F}_k$，则 $\{\tau \le n\} = \bigcup_{k=0}^n \{\tau = k\} \in \mathcal{F}_n$！
- **基本停时与封闭性**：
  - 任意确定非负整数 $N$ 都是停时（$\{N \le n\}$ 为 $\emptyset$ 或 $\Omega$）；
  - 适配过程 $\{X_n\}$ 对任意 Borel 集 $A$ 的**首中时间** $T_A := \inf\{n \ge 0 : X_n \in A\}$ 是停时，因为 $\{T_A \le n\} = \bigcup_{k=0}^n \{X_k \in A\} \in \mathcal{F}_n$！（正式闭环 Ch 39 强马尔可夫性中的首次返回时刻 $T_i^+$！）；
  - 若 $\tau, \sigma$ 为停时，则 **$\tau \wedge \sigma := \min(\tau, \sigma)$**、**$\tau \vee \sigma := \max(\tau, \sigma)$** 与 **$\tau + \sigma$** 皆为停时（详见练习 2 严证）。

#### 引理 40.1（停止鞅定理：任意截断停过程 $M_{n \wedge \tau}$ 必是鞅！）
设 $\{M_n\}$ 是鞅（/下鞅/上鞅），$\tau$ 是任意停时。定义**停止过程（Stopped Process）** $M_n^\tau := M_{n \wedge \tau}$。则 $\{M_{n \wedge \tau}\}_{n=0}^\infty$ 仍是鞅（/下鞅/上鞅），特别对一切确定 $n \ge 0$ 恒有
$$\mathbb{E}[M_{n \wedge \tau}] \;=\; \mathbb{E}[M_0] \qquad (\text{下鞅为}\;\ge,\;\text{上鞅为}\;\le)$$

**1 行秒证（鞅变换定理的神来之笔！）**：
定义指示过程 $H_k := \mathbf{1}_{\{\tau \ge k\}} = 1 - \mathbf{1}_{\{\tau \le k-1\}}$（$k \ge 1$）。因为 $\tau$ 是停时，$\{\tau \le k-1\} \in \mathcal{F}_{k-1}$，所以 **$H_k \in \{0, 1\}$ 是一个非负有界可预测过程**！精确展开裂项和：
$$M_{n \wedge \tau} - M_0 \;=\; \sum_{k=1}^n \mathbf{1}_{\{\tau \ge k\}}\,(M_k - M_{k-1}) \;=\; (H \bullet M)_n$$
（当 $k \le \tau$ 时开关为 $1$ 照常累加；一旦跨过 $\tau$，开关永久切为 $0$ 冻结余额！）。直接套用**定理 40.1（鞅变换定理）**，立得 $M_{n \wedge \tau} = M_0 + (H \bullet M)_n$ 是鞅（且对下鞅/上鞅因 $H_k \ge 0$ 保持不等号方向）！$\blacksquare$

---

#### 定理 40.3（Doob 可选停时定理，Optional Stopping Theorem, OST）
引理 40.1 只保证了确定截断时刻 $n \wedge \tau$ 下 $\mathbb{E}[M_{n \wedge \tau}] = \mathbb{E}[M_0]$。什么时候才能安全令 $n \to \infty$，把极限移进期望号得到 $\mathbb{E}[M_\tau] = \mathbb{E}[M_0]$？

设 $\{M_n\}_{n=0}^\infty$ 是关于 $\{\mathcal{F}_n\}$ 的鞅，$\tau$ 是停时。若以下**三条护栏条件之一**成立：
- **(a) 有界停时**：存在确定整数 $N < \infty$ 使得 $\tau \le N$ a.s.；
- **(b) 停过程一致有界 + 几乎必然停止**：$P(\tau < \infty) = 1$ 且存在常数 $K < \infty$ 使得对一切 $n \ge 0$ 有 $|M_{n \wedge \tau}| \le K$ a.s.；
- **(c) 期望停时有限 + 条件增量有界**：$\mathbb{E}[\tau] < \infty$ 且存在常数 $C < \infty$ 使得对一切 $n \ge 0$ 有 $\mathbb{E}[|M_{n+1} - M_n| \mid \mathcal{F}_n] \le C$ a.s.；

则 $M_\tau \in L^1$ 且严格成立：
$$\mathbb{E}[M_\tau] \;=\; \mathbb{E}[M_0]$$
*(若 $\{M_n\}$ 为下鞅则改为 $\mathbb{E}[M_\tau] \ge \mathbb{E}[M_0]$，上鞅改为 $\mathbb{E}[M_\tau] \le \mathbb{E}[M_0]$！)*

#### 三条护栏完整无跳步证明
- **证 (a)**：因为 $\tau \le N$ a.s.，直接取 $n = N$ 得 $M_\tau = M_{N \wedge \tau}$ a.s.，由引理 40.1 立得 $\mathbb{E}[M_\tau] = \mathbb{E}[M_{N \wedge \tau}] = \mathbb{E}[M_0]$！
- **证 (b)**：因为 $P(\tau < \infty) = 1$，对几乎每条轨道 $\omega$，只要 $n \ge \tau(\omega)$ 就有 $M_{n \wedge \tau}(\omega) = M_\tau(\omega)$，故 $M_{n \wedge \tau} \xrightarrow{\text{a.s.}} M_\tau$。又已知存在常数天花板 $|M_{n \wedge \tau}| \le K \in L^1$，直接套用 **Ch 33 控制收敛定理（DCT）**：
  $$\mathbb{E}[M_\tau] \;=\; \mathbb{E}\!\left[\lim_{n\to\infty} M_{n \wedge \tau}\right] \;=\; \lim_{n\to\infty} \mathbb{E}[M_{n \wedge \tau}] \;=\; \mathbb{E}[M_0]$$
- **证 (c)**：因 $\mathbb{E}[\tau] < \infty \implies P(\tau < \infty) = 1$，同样有 $M_{n \wedge \tau} \xrightarrow{\text{a.s.}} M_\tau$。关键在于构造一个**与 $n$ 无关的 $L^1$ 控制变量 $Y$**：对任意 $n \ge 0$，由三角不等式得
  $$|M_{n \wedge \tau}| \;=\; \left|M_0 + \sum_{k=1}^{n \wedge \tau} (M_k - M_{k-1})\right| \;\le\; |M_0| + \sum_{k=1}^\tau |M_k - M_{k-1}| \;=:\; Y$$
  验证 $Y \in L^1$！把随机上界 $\tau$ 改写成指示函数无穷和，套用 **Ch 33 单调收敛定理（MCT）** 交换期望与求和，再用 $\{\tau \ge k\} \in \mathcal{F}_{k-1}$ 与“已知信息提出来”：
  $$\begin{aligned}
  \mathbb{E}[Y] &\;=\; \mathbb{E}[|M_0|] + \mathbb{E}\!\left[\sum_{k=1}^\infty \mathbf{1}_{\{\tau \ge k\}}\,|M_k - M_{k-1}|\right] \;=\; \mathbb{E}[|M_0|] + \sum_{k=1}^\infty \mathbb{E}\!\left[\mathbf{1}_{\{\tau \ge k\}}\,\mathbb{E}[|M_k - M_{k-1}| \mid \mathcal{F}_{k-1}]\right] \\
  &\;\le\; \mathbb{E}[|M_0|] + C \sum_{k=1}^\infty P(\tau \ge k) \;=\; \mathbb{E}[|M_0|] + C\,\mathbb{E}[\tau] \;<\; \infty
  \end{aligned}$$
  （最后一步用了非负整数期望的尾和公式 $\sum_{k=1}^\infty P(\tau \ge k) = \mathbb{E}[\tau]$！）。现在 $|M_{n\wedge\tau}| \le Y \in L^1$，直接套用 **Ch 33 DCT** 即得 $\mathbb{E}[M_\tau] = \lim_{n\to\infty}\mathbb{E}[M_{n\wedge\tau}] = \mathbb{E}[M_0]$！$\blacksquare$

---

#### ⚠️ 易错陷阱与两大经典失效反例（彻底破译“倍投必胜骗局”！）

为什么三条护栏缺一不可？看看只满足 $P(\tau < \infty) = 1$ 却不满足任何一条护栏时会发生什么荒谬奇迹：

1. **反例 1（对称随机游走首次触及 $+1$）**：
   设 $S_0 = 0,\; S_n = \sum_{k=1}^n \xi_k$（$\xi_k \stackrel{\text{i.i.d.}}{\sim} \mathrm{Rademacher}(\pm 1)$），令停时 $\tau := \inf\{n \ge 1 : S_n = +1\}$。
   - 由 Ch 39 一维对称随机游走常返性知 $P(\tau < \infty) = 1$，而且停下时必然 $S_\tau \equiv 1$，故 **$\mathbb{E}[S_\tau] = 1 \neq 0 = \mathbb{E}[S_0]$**！
   - **哪条护栏破了？** (a) $\tau$ 无界；(b) $S_{n\wedge\tau}$ 在负半轴**没有下界**（跌到 $-10000$ 也没人拦你！）；(c) 由于 $|S_{n+1} - S_n| = 1 \le 1$ 增量有界，**反证立得 $\mathbb{E}[\tau] = +\infty$**（否则护栏 (c) 就会强行推出 $1 = 0$ 矛盾！）。
2. **反例 2（经典倍投策略 Martingale Betting）**：
   每局公平赌博输赢概率各 $\frac{1}{2}$：第 1 局押 $1$ 元，只要赢就立刻收手净赚 $+1$ 元；若输则下一局翻倍押 $2, 4, 8, \dots, 2^{k-1}$ 元（可预测赌注 $H_k = 2^{k-1}\mathbf{1}_{\{\tau \ge k\}}$）。直到首次赢球停下时，净收益恰好为 $2^{k-1} - (1 + 2 + \cdots + 2^{k-2}) = +1$ 元！
   - 它看似以概率 $1$ 稳赚 $+1$ 元、打破了公平赌场守恒！**真相是什么？** 第 $k$ 步连输时累计亏损高达 $-(2^k - 1)$，无下界（需要**无限本金**且赌场不设单注上限）！一旦现实中有有限本金 $B = 2^K - 1$（最多允许连输 $K$ 局，停时变为有界 $\tau \le K$！），护栏 (a) 立刻激活：你有 $1 - 2^{-K}$ 的惊人胜率赢走 $+1$ 元，却有 $2^{-K}$ 的概率瞬间爆仓亏掉 $-(2^K - 1)$ 元——期望净收益 $(1 - 2^{-K})\cdot 1 - 2^{-K}\cdot(2^K - 1) \equiv \mathbf{0}$ 精准归零！（见图 1(b) 的残酷实证！）

---

### 4.3 Doob 极大值不等式与 Azuma-Hoeffding 相依集中不等式

普通 Markov/Chebyshev/Hoeffding 只管**终点 $n$ 这一个瞬间**；而鞅论的停时武器能让我们免费管住**从 $0$ 到 $n$ 整条轨迹的最高峰值**！

#### 定理 40.4（Doob 非负下鞅极大值不等式）
设 $\{X_n\}_{n=0}^\infty$ 是**非负下鞅**（$X_n \ge 0$ a.s.），记前 $n$ 步运行最大值 $X_n^* := \max_{0 \le k \le n} X_k$。则对任意 $\lambda > 0$ 与 $n \ge 0$：
$$\lambda\, P(X_n^* \ge \lambda) \;\le\; \mathbb{E}\big[X_n\,\mathbf{1}_{\{X_n^* \ge \lambda\}}\big] \;\le\; \mathbb{E}[X_n]$$

**极简 4 行零跳步证明（有界停时神威！）**：
定义有界停时 $\tau := \inf\{k \ge 0 : X_k \ge \lambda\} \wedge n$（显然 $\tau \le n$！）。记事件 $A := \{X_n^* \ge \lambda\}$。
1. 首先注意到：对任意下鞅 $\{X_k\}$ 与有界停时 $\tau \le n$，有 $\mathbb{E}[X_\tau] \le \mathbb{E}[X_n]$！（1 行严证：$X_n - X_\tau = \sum_{k=1}^n \mathbf{1}_{\{\tau < k\}}(X_k - X_{k-1})$，因 $\{\tau < k\} = \{\tau \le k-1\} \in \mathcal{F}_{k-1}$ 可预测且非负，由下鞅性每项期望 $\ge 0$！）
2. 按事件 $A$ 与补集 $A^c$ 拆分 $\mathbb{E}[X_\tau] \le \mathbb{E}[X_n]$：
   $$\mathbb{E}\big[X_\tau \mathbf{1}_A\big] + \mathbb{E}\big[X_\tau \mathbf{1}_{A^c}\big] \;\le\; \mathbb{E}\big[X_n \mathbf{1}_A\big] + \mathbb{E}\big[X_n \mathbf{1}_{A^c}\big]$$
3. 在补集 $A^c = \{X_n^* < \lambda\}$ 上，前 $n$ 步从未达到 $\lambda$，故必有 $\tau = n$，于是 **$X_\tau \mathbf{1}_{A^c} = X_n \mathbf{1}_{A^c}$ 两边精准抵消！**
4. 在事件 $A = \{X_n^* \ge \lambda\}$ 上，首次越线时必有 $X_\tau \ge \lambda$，立得：
   $$\lambda\,P(A) \;\le\; \mathbb{E}[X_\tau \mathbf{1}_A] \;\le\; \mathbb{E}[X_n \mathbf{1}_A] \;\le\; \mathbb{E}[X_n] \qquad (\text{最后一步用了 } X_n \ge 0\text{！}) \quad \blacksquare$$

> **💡 两大免费大礼**：
> 1. **Kolmogorov 极大值不等式**：对任意 $L^2$ 鞅 $M_n$（特别地零均值独立和 $S_n$），$X_n = M_n^2$ 是非负下鞅，代入 $\lambda = t^2$ 立得 **$P(\max_{0 \le k \le n} |M_k| \ge t) \le \dfrac{\mathbb{E}[M_n^2]}{t^2}$**——与 Chebyshev 付出一模一样的方差代价，却锁死了整条历史轨道的最大偏差！
> 2. **Doob $L^p$ 极大值不等式（预告）**：利用中段精巧不等式 $\lambda P(X_n^* \ge \lambda) \le \mathbb{E}[X_n \mathbf{1}_{\{X_n^* \ge \lambda\}}]$ 乘上 $p\lambda^{p-2}$ 积分并套用 Hölder，可推出对一切 $p > 1$ 有 $\|X_n^*\|_{L^p} \le \dfrac{p}{p-1}\|X_n\|_{L^p}$（对 $p=2$ 即 $\mathbb{E}[(X_n^*)^2] \le 4\,\mathbb{E}[X_n^2]$！）。

---

#### 定理 40.5（Azuma-Hoeffding 不等式——相依鞅差分的指数集中巅峰！）
设 $\{M_k\}_{k=0}^n$ 是关于信息流 $\{\mathcal{F}_k\}$ 的鞅。假设对每个 $k = 1, \dots, n$，存在 $\mathcal{F}_{k-1}$-可测的随机端点 $A_k \le B_k$ 以及**确定常数宽度 $w_k \ge 0$**，使得
$$A_k \;\le\; M_k - M_{k-1} \;\le\; B_k \quad \text{且} \quad B_k - A_k \;\le\; w_k \quad \text{a.s.}$$
（最常见对称特例：$|M_k - M_{k-1}| \le c_k$ a.s.，此时 $A_k = -c_k,\; B_k = c_k,\; w_k = 2c_k$！）。则对任意 $t > 0$，不仅终点偏差，连**整条轨道运行最大值**都同步满足指数集中界：
$$P\!\left(\max_{1 \le k \le n} (M_k - M_0) \ge t\right) \;\le\; \exp\!\left(-\frac{2t^2}{\sum_{k=1}^n w_k^2}\right), \qquad P\!\left(\max_{1 \le k \le n} |M_k - M_0| \ge t\right) \;\le\; 2\exp\!\left(-\frac{2t^2}{\sum_{k=1}^n w_k^2}\right)$$
特别在对称界 $|M_k - M_{k-1}| \le c_k$ 下，分母 $\sum w_k^2 = 4\sum c_k^2$，即得论文高频形态：
$$P\big(|M_n - M_0| \ge t\big) \;\le\; P\!\left(\max_{1 \le k \le n} |M_k - M_0| \ge t\right) \;\le\; 2\exp\!\left(-\frac{t^2}{2\sum_{k=1}^n c_k^2}\right)$$

#### 完整无跳步证明（Doob 极大值 + 逐层剥洋葱 + 条件 Hoeffding 引理！）
1. **将运行最大值转化为指数下鞅**：固定任意 $\lambda > 0$。因为指数函数 $x \mapsto e^{\lambda x}$ 严格递增且为正凸函数，由 4.1 节构造 4 知 $X_k := \exp\big(\lambda(M_k - M_0)\big)$ 是一个**非负下鞅**！直接套用**定理 40.4（Doob 极大值不等式）**于阈值 $e^{\lambda t}$：
   $$P\!\left(\max_{1 \le k \le n}(M_k - M_0) \ge t\right) \;=\; P\!\left(\max_{0 \le k \le n} X_k \ge e^{\lambda t}\right) \;\le\; e^{-\lambda t}\,\mathbb{E}\big[\exp\big(\lambda(M_n - M_0)\big)\big]$$
2. **逐层剥洋葱（塔性质 + 条件 Hoeffding 引理）**：记鞅差分 $D_k := M_k - M_{k-1}$。把第 $n$ 层剥出来，利用 $M_{n-1} - M_0$ 的 $\mathcal{F}_{n-1}$-可测性（Ch 34 塔性质与“已知信息提出来”）：
   $$\mathbb{E}\big[e^{\lambda(M_n - M_0)}\big] \;=\; \mathbb{E}\!\left[e^{\lambda(M_{n-1} - M_0)}\,\mathbb{E}\big[e^{\lambda D_n} \mid \mathcal{F}_{n-1}\big]\right]$$
   现在盯住内层条件期望 $\mathbb{E}[e^{\lambda D_n} \mid \mathcal{F}_{n-1}]$：给定 $\mathcal{F}_{n-1}$ 后，$A_n, B_n$ 均是已知数，且 $D_n$ 满足条件零均值 $\mathbb{E}[D_n \mid \mathcal{F}_{n-1}] = 0$ 并落入长为 $B_n - A_n \le w_n$ 的有界区间 $[A_n, B_n]$！直接套用 **Ch 37 定理 37.3（Hoeffding 引理的条件版）**：
   $$\mathbb{E}\big[e^{\lambda D_n} \mid \mathcal{F}_{n-1}\big] \;\le\; \exp\!\left(\frac{\lambda^2 (B_n - A_n)^2}{8}\right) \;\le\; \exp\!\left(\frac{\lambda^2 w_n^2}{8}\right) \qquad \text{a.s.}$$
   因为 $\exp(\lambda^2 w_n^2 / 8)$ 是**纯确定常数**，直接提出外层期望之外！对 $k = n, n-1, \dots, 1$ 重复上述剥洋葱操作 $n$ 次，立得：
   $$\mathbb{E}\big[e^{\lambda(M_n - M_0)}\big] \;\le\; \exp\!\left(\frac{\lambda^2}{8}\sum_{k=1}^n w_k^2\right)$$
3. **优化 $\lambda > 0$ 与双尾收网**：代回第 1 步，记 $W := \sum_{k=1}^n w_k^2 > 0$（若 $W = 0$ 则 $M_k \equiv M_0$ 平凡成立）：
   $$P\!\left(\max_{1 \le k \le n}(M_k - M_0) \ge t\right) \;\le\; \exp\!\left(-\lambda t + \frac{\lambda^2 W}{8}\right)$$
   对二次函数 $-\lambda t + \frac{W}{8}\lambda^2$ 求极小点 $\lambda^* = \dfrac{4t}{W} > 0$，代入得精确单尾界 $\exp\!\left(-\dfrac{2t^2}{W}\right)$！最后对反向鞅 $\tilde{M}_k := -M_k$（区间为 $[-B_k, -A_k]$，宽度依然 $\le w_k$！）再套一次并由 Union Bound 合并，双尾最大值界彻底告破！$\blacksquare$

> **💡 跨章大一统**：回顾 Ch 37 的两大王牌不等式——
> - **Hoeffding 不等式**就是独立和鞅 $M_k = \sum_{j=1}^k (X_j - \mu_j)$ 套用定理 40.5；
> - **McDiarmid 有界差分不等式**就是 Doob 曝光鞅 $M_k = \mathbb{E}[f(X_1,\dots,X_n) \mid X_1,\dots,X_k]$ 套用定理 40.5（注意其每步条件区间宽恰好 $\le c_k$，故系数是 $2t^2 / \sum c_k^2$ 而不是松了 4 倍的 $t^2 / (2\sum c_k^2)$！）！

---

### 4.4 鞅收敛定理与 Doob 上穿不等式直觉

最后回答一个极为深刻的长期动力学问题：**一个没有漂移的“公平随机游走” $S_n$ 会在 $(-\infty, +\infty)$ 上永不停歇地来回震荡，绝不收敛；但如果我们强行规定余额永远不许跌破 $0$（非负鞅 $M_n \ge 0$），会发生什么奇迹？**

答案令人拍案叫绝：**只要鞅在下方（或整体 $L^1$ 意义下）被托住，它就不可能永远在任何区间 $[a, b]$ 上反复震荡，最终必然几乎必然收敛到一个有限随机变量 $M_\infty$！**

#### 引理 40.2（Doob 上穿不等式，Upcrossing Inequality）
给定实区间 $[a, b]$（$a < b$）和任意下鞅 $\{X_k\}_{k=0}^n$，定义前 $n$ 步内轨道从 $\le a$ 完整爬升到 $\ge b$ 的**上穿次数（Number of Upcrossings）**为 $U_n([a, b]; X)$。则：
$$\mathbb{E}\big[U_n([a, b]; X)\big] \;\le\; \frac{\mathbb{E}\big[(X_n - a)^+\big] - \mathbb{E}\big[(X_0 - a)^+\big]}{b - a} \;\le\; \frac{\mathbb{E}[X_n^+] + |a|}{b - a}$$

**绝妙直觉与证明骨架（“低买高卖”可预测交易员！）**：
1. 令 $Y_k := (X_k - a)^+ = \max(X_k - a, 0)$。因为 $x \mapsto (x - a)^+$ 是**单调不减凸函数**，对下鞅 $X_k$ 套用条件 Jensen 立知 $\{Y_k\}$ 是**非负下鞅**！而且 $X_k$ 上穿 $[a, b]$ 的次数完全等于 $Y_k$ 上穿 $[0, b - a]$ 的次数！
2. 雇佣一个按严格可预测策略买卖 $Y_k$ 的交易员：每当 $Y$ 跌到 $0$ 时以 $1$ 单位仓位买入（$H_k = 1$），一直持有直到 $Y$ 涨破 $b - a$ 时立刻清空离场（$H_k = 0$），等它下次再跌回 $0$ 再买入……
   - 交易员的总收益 $(H \bullet Y)_n$ 包含两部分：每一次**完整上穿**稳赚至少 $(b - a)$ 元（贡献 $\ge (b - a)\,U_n$）；最后一次如果还没卖出就到了终点 $n$，因买入价是 $0$ 且 $Y_n \ge 0$，这部分持仓盈利依然 $\ge 0$！故 **$(H \bullet Y)_n \ge (b - a)\,U_n([a, b]; X)$**！
   - 另一方面，由于 $0 \le 1 - H_k \le 1$ 也是非负有界可预测过程，而 $Y_k$ 是下鞅，故反方向变换 $((1 - H) \bullet Y)_n$ 的期望 $\ge 0$！而 $(H \bullet Y)_n + ((1 - H)\bullet Y)_n = Y_n - Y_0$，移项取期望立得：
     $$(b - a)\,\mathbb{E}\big[U_n([a, b]; X)\big] \;\le\; \mathbb{E}[(H \bullet Y)_n] \;\le\; \mathbb{E}[Y_n - Y_0] \;=\; \mathbb{E}[(X_n - a)^+] - \mathbb{E}[(X_0 - a)^+]$$
   两边除以 $b - a > 0$，震撼百年的 Doob 上穿不等式 5 行证毕！$\blacksquare$

---

#### 定理 40.6（Doob 鞅收敛定理，Martingale Convergence Theorem）
设 $\{X_n\}_{n=0}^\infty$ 是关于 $\{\mathcal{F}_n\}$ 的下鞅，且满足**正部 $L^1$ 一致有界**：
$$\sup_{n \ge 0} \mathbb{E}[X_n^+] \;<\; \infty$$
（特别地：**任意非负上鞅** $Y_n \ge 0$ 取负 $X_n = -Y_n \le 0$ 满足 $X_n^+ \equiv 0$，以及**任意非负鞅** $M_n \ge 0$ 满足 $\mathbb{E}[M_n^+] = \mathbb{E}[M_0] < \infty$，全部自动满足条件！）。
则存在一个几乎必然有限的可积随机变量 $X_\infty \in L^1$，使得
$$X_n \;\xrightarrow{\text{a.s.}}\; X_\infty \qquad (n \to \infty)$$

**零跳步完整证明（4 行收网！）**：
1. 固定任意一对有理数 $a < b$。因上穿次数 $U_n([a, b]; X)$ 随 $n$ 单调不减趋于总上穿次数 $U_\infty([a, b]; X)$，由 **Ch 33 MCT** 与引理 40.2：
   $$\mathbb{E}\big[U_\infty([a, b]; X)\big] \;=\; \lim_{n\to\infty} \mathbb{E}\big[U_n([a, b]; X)\big] \;\le\; \frac{\sup_{n\ge 0}\mathbb{E}[X_n^+] + |a|}{b - a} \;<\; \infty$$
   期望有限的随机变量必几乎必然有限，故 $P\big(U_\infty([a, b]; X) = \infty\big) = 0$！
2. 注意“轨道震荡不收敛”事件 $\{\liminf X_n < \limsup X_n\}$ 精确等于可数并：
   $$\big\{\liminf_{n\to\infty} X_n < \limsup_{n\to\infty} X_n\big\} \;=\; \bigcup_{\substack{a < b \\ a, b \in \mathbb{Q}}} \big\{\liminf_{n\to\infty} X_n < a < b < \limsup_{n\to\infty} X_n\big\} \;\subseteq\; \bigcup_{\substack{a < b \\ a, b \in \mathbb{Q}}} \big\{U_\infty([a, b]; X) = \infty\big\}$$
   由可数次可加性（$\mathbb{Q}^2$ 可数！）立得 $P(\liminf X_n < \limsup X_n) = 0$！因此极限 $X_\infty := \lim_{n\to\infty} X_n \in [-\infty, +\infty]$ 几乎必然存在！
3. 最后排除 $\pm\infty$：由恒等式 $|X_n| = 2X_n^+ - X_n$ 及下鞅期望不减 $\mathbb{E}[X_n] \ge \mathbb{E}[X_0]$，得 $\sup_n \mathbb{E}[|X_n|] \le 2\sup_n \mathbb{E}[X_n^+] - \mathbb{E}[X_0] < \infty$。对非负序列 $|X_n|$ 应用 **Ch 33 Fatou 引理**：
   $$\mathbb{E}[|X_\infty|] \;=\; \mathbb{E}\!\left[\liminf_{n\to\infty} |X_n|\right] \;\le\; \liminf_{n\to\infty} \mathbb{E}[|X_n|] \;<\; \infty$$
   故 $X_\infty \in L^1$ 且 $P(|X_\infty| < \infty) = 1$！$\blacksquare$

> **⚠️ 易错陷阱：非负鞅虽然几乎必然收敛，却绝不一定 $L^1$ 收敛！（正式闭环 Ch 38 一致可积性 UI 伏笔！）**
> 考察极简乘积鞅 $M_0 = 1,\; M_n = \prod_{k=1}^n Y_k$，其中 $Y_1, Y_2, \dots$ 独立且等概率取 $0$ 或 $2$（$\mathbb{E}[Y_k]=1$）。
> - 因为 $M_n \ge 0$ 是非负鞅，由定理 40.6 必几乎必然收敛——实际上只要出一次 $0$ 就永久清零，故 $P(M_n > 0) = 2^{-n} \to 0$，于是 **$M_n \xrightarrow{\text{a.s.}} 0 = M_\infty$**！
> - 然而对一切 $n$ 恒有 $\mathbb{E}[M_n] = 2^{-n}\cdot 2^n = 1$！于是 **$\mathbb{E}[M_\infty] = 0 \neq 1 = \lim_{n\to\infty}\mathbb{E}[M_n]$**（见图 1(d) 全部能量逃进概率 $2^{-n}$ 的 $2^n$ 尖峰里！）。
> - **何时升级为 $L^1$ 收敛并保持 $\mathbb{E}[M_\infty] = \mathbb{E}[M_0]$？** 当且仅当 $\{M_n\}$ **一致可积（Uniformly Integrable, UI）**（最常用的充分条件是 $L^2$ 有界 $\sup_n \mathbb{E}[M_n^2] < \infty$ 或一致有界 $|M_n| \le K$，如下方例题 40.3 的 Pólya 罐子比例 $M_n \in [0, 1]$！）。

---

## 5. 经典手算例题精讲（Worked Examples）

### 例题 40.1（可选停时定理神威：对称与非对称赌徒破产概率与期望时长）
一维随机游走从 $S_0 = 0$ 出发，每步独立以概率 $p \in (0, 1)$ 跳 $+1$、概率 $q = 1 - p$ 跳 $-1$。设止盈边界 $+a$ 与破产边界 $-b$（$a, b \in \mathbb{N}_+$），停时 $\tau := \inf\{n \ge 0 : S_n \in \{-b, +a\}\}$。请用鞅与 OST 零跳步求出：
1. 公平情形 $p = q = \frac{1}{2}$ 时的获胜概率 $P(S_\tau = a)$ 与精确期望游戏时长 $\mathbb{E}[\tau]$；
2. 非对称情形 $p \neq q$ 时的精确获胜概率 $P(S_\tau = a)$！

#### 完整手推解答
先证一条对一切 $p \in (0, 1)$ 皆成立的共同前提：**$P(\tau < \infty) = 1$ 且 $\mathbb{E}[\tau] < \infty$**！
- 只需观察：不管当前处于 $(-b, a)$ 里的哪个位置，只要接下来连续 $m := a + b$ 步全跳 $+1$（发生概率 $p^m > 0$！），就必然撞出边界！将时间每 $m$ 步分一块，每块未结束概率 $\le 1 - p^m$，由独立性得 $P(\tau > km) \le (1 - p^m)^k$，几何衰减求和有限，立得 $\mathbb{E}[\tau] < \infty$ 且 $P(\tau < \infty) = 1$！

1. **公平情形（$p = q = \frac{1}{2}$）**：
   - **求胜率（鞅 $S_n$）**：$S_n$ 是鞅，且截断过程一致有界 $|S_{n\wedge\tau}| \le \max(a, b)$！完美触发 **OST 护栏 (b)**，得
     $$0 \;=\; \mathbb{E}[S_0] \;=\; \mathbb{E}[S_\tau] \;=\; a\,P(S_\tau = a) + (-b)\big(1 - P(S_\tau = a)\big) \;\implies\; \mathbf{P(S_\tau = a) \;=\; \frac{b}{a + b}}$$
   - **求期望时长（二次鞅 $M_n := S_n^2 - n$）**：由 4.1 节构造 1 知 $M_n = S_n^2 - n$ 是鞅！对任意确定 $n$ 套用停止鞅引理 40.1：
     $$0 \;=\; \mathbb{E}[M_0] \;=\; \mathbb{E}[M_{n\wedge\tau}] \;=\; \mathbb{E}[S_{n\wedge\tau}^2] - \mathbb{E}[n \wedge \tau] \;\implies\; \mathbb{E}[n \wedge \tau] \;=\; \mathbb{E}[S_{n\wedge\tau}^2]$$
     令 $n \to \infty$：左端因 $0 \le n \wedge \tau \uparrow \tau$ 由 **Ch 33 MCT** 收敛于 $\mathbb{E}[\tau]$；右端因 $|S_{n\wedge\tau}^2| \le \max(a,b)^2$ 有界由 **Ch 33 DCT** 收敛于 $\mathbb{E}[S_\tau^2]$！代入刚算出的胜率立得：
     $$\mathbb{E}[\tau] \;=\; \mathbb{E}[S_\tau^2] \;=\; a^2 \cdot \frac{b}{a + b} + (-b)^2 \cdot \frac{a}{a + b} \;=\; \frac{ab(a + b)}{a + b} \;=\; \mathbf{a b}$$
     *(当 $a=10, b=6$ 时，$P(\text{赢}) = 0.375,\; \mathbb{E}[\tau] = 60$，20,000 次模拟实测 `0.37480` 与 `59.869`！)*

2. **非对称情形（$p \neq q$）**：
   - 构造 **De Moivre 指数鞅** $Z_n := \left(\frac{q}{p}\right)^{S_n}$！检验鞅性：
     $$\mathbb{E}[Z_{n+1} \mid \mathcal{F}_n] \;=\; Z_n \cdot \left[p\cdot\frac{q}{p} + q\cdot\frac{p}{q}\right] \;=\; Z_n \cdot (q + p) \;=\; Z_n$$
   - 因为对一切 $n$ 均有 $S_{n\wedge\tau} \in [-b, a]$，故 $Z_{n\wedge\tau}$ 被常数 $\max\!\big((q/p)^a, (q/p)^{-b}\big)$ 一致有界控制！触发 **OST 护栏 (b)**，记 $r := q/p \neq 1$：
     $$1 \;=\; \mathbb{E}[Z_0] \;=\; \mathbb{E}[Z_\tau] \;=\; r^a\,P(S_\tau = a) + r^{-b}\big(1 - P(S_\tau = a)\big)$$
     移项解得精确非对称胜率闭式：
     $$\mathbf{P(S_\tau = a) \;=\; \frac{1 - r^{-b}}{r^a - r^{-b}} \;=\; \frac{(q/p)^b - 1}{(q/p)^{a+b} - 1}}$$
     *(当 $p=0.45, q=0.55, a=b=10$ 时，理论值仅 $\frac{1}{(11/9)^{10}+1} \approx \mathbf{0.11850}$，实测 `0.11960`——哪怕只偏 $5\%$ 劣势，赢率也会被指数级碾压到 $11.85\%$！)* $\blacksquare$

---

### 例题 40.2（ABRACADABRA 公平赌场鞅魔法：3 行零矩阵算硬币模式首中期望时间！）
连续独立抛一枚均匀硬币（$H/T$ 各概率 $\frac{1}{2}$），记首次出现连续指定模式 $W = w_1 w_2 \cdots w_L$ 的步数为停时 $\tau_W$。请用 Li (1980) 构造的“新赌徒接力鞅”+ OST 证明通用公式：
$$\mathbb{E}[\tau_W] \;=\; \sum_{k \in \mathcal{O}(W)} 2^k, \qquad \text{其中 }\mathcal{O}(W) := \big\{1 \le k \le L : W[1..k] = W[L-k+1..L]\big\}$$
并立刻口算出 `HT`、`HH` 与 `HTH` 的精确期望步数！

#### 完整手推解答（堪称全概率论最拍案叫绝的构造！）
想象一家绝对公平的赌场（押中 $H$ 或 $T$ 翻倍赔付，押错本金清零）。在第 $j = 1, 2, 3, \dots$ 步开始前，都有一名**新赌徒 $j$** 带着 $1$ 元本金入场，执行极其死板的计划：
- 第 $j$ 步全押 $1$ 元赌硬币出现 $w_1$；若赢了手里变 $2$ 元，第 $j+1$ 步全押 $2$ 元赌 $w_2$；若再赢变 $4$ 元，继续全押赌 $w_3$……一旦哪步押错输光立刻离场，或者成功连赢 $L$ 步（手里变 $2^L$ 元，此时模式 $W$ 恰好首次完整出现！）全体立刻停手！

记 $M_n$ 为截至第 $n$ 步**所有已入场赌徒累计净赢利的总和**（总拿回奖金减去总投入本金 $n$ 元）：
1. **验算鞅性**：每名赌徒的每笔下注都是公平游戏，故单名赌徒净赢利过程是鞅；前 $n$ 步总净赢利 $M_n$ 是有限个鞅之和，必是初值 $M_0 = 0$ 的**鞅**！
2. **检查 OST 护栏 (c)**：
   - 类似例题 40.1，每 $L$ 步至少有 $2^{-L} > 0$ 概率直接打出 $W$，故 $\mathbb{E}[\tau_W] < \infty$；
   - 在任何时刻 $n < \tau_W$，场上活着（还没输光）的赌徒至多只有 $L - 1$ 名（各自余额最高不超过 $2^{L-1}$），故单步最大增量一致有界 $|M_{n+1} - M_n| \le \sum_{k=0}^{L-1} 2^k < 2^L$！
   完美触发 **OST 护栏 (c)**，立得 **$\mathbb{E}[M_{\tau_W}] = \mathbb{E}[M_0] = 0$**！
3. **核算停时 $\tau_W$ 瞬间的总账单**：
   - 到 $\tau_W$ 步结束时，一共入场了 $\tau_W$ 名赌徒，总投入本金恰好是 **$\tau_W$ 元**；
   - 此刻刚打出完整模式 $W = w_1\cdots w_L$，哪些赌徒手里还握着现金？
     - 第 $\tau_W - L + 1$ 号赌徒刚好押中了全部 $L$ 步，手里握着 **$2^L$ 元**；
     - 更晚入场的第 $\tau_W - k + 1$ 号赌徒（$1 \le k \le L - 1$），他入场后看到的最后 $k$ 枚硬币是 $W$ 的后缀 $W[L-k+1..L]$，而他一路押的是 $W$ 的前缀 $W[1..k]$！**他没输光且握着 $2^k$ 元现金 $\iff W$ 的长 $k$ 前缀恰好等于长 $k$ 后缀（$k \in \mathcal{O}(W)$）！**
     - 其余所有赌徒皆已输光，余额为 $0$！
   - 于是 $M_{\tau_W} = \left(\sum_{k \in \mathcal{O}(W)} 2^k\right) - \tau_W$！两边取期望并代入 $\mathbb{E}[M_{\tau_W}] = 0$，一步绝杀：
     $$\mathbb{E}[\tau_W] \;=\; \sum_{k \in \mathcal{O}(W)} 2^k$$
4. **3 秒口算三大模式（与 Ch 39 练习 3 矩阵法及图 2(c) 模拟完美合拢！）**：
   - `HT`：长 1 前缀 `H` $\neq$ 后缀 `T`，仅 $k=2$ 匹配 $\implies \mathbf{2^2 = 4}$；
   - `HH`：$k=1$（`H`=`H`）与 $k=2$ 均匹配 $\implies \mathbf{2^1 + 2^2 = 6}$；
   - `HTH`：$k=1$（`H`=`H`）与 $k=3$ 匹配（$k=2$: `HT`$\neq$`TH`）$\implies \mathbf{2^1 + 2^3 = 10}$！$\blacksquare$

---

### 例题 40.3（Azuma-Hoeffding 强相依实战：Pólya 罐子鞅与随机图色数集中）
**(a)（Pólya 罐子强相依比例鞅）** 罐中初始有 $r_0$ 个红球与 $b_0$ 个蓝球（总数 $N_0 = r_0 + b_0$）。每步随机摸出 1 球看颜色后放回，**再额外放入 1 个同色球**。记第 $n$ 步后罐中红球数为 $R_n$，红球比例为 $M_n := \dfrac{R_n}{N_0 + n}$。请证明：
1. $\{M_n\}$ 是关于自然信息流的有界鞅，并由鞅收敛定理得出 $M_n \xrightarrow{\text{a.s.},\,L^1} M_\infty$；
2. 精确计算每步条件区间宽度 $w_k$，并套用 Azuma-Hoeffding 证明对一切 $n \ge 1$ 与 $t > 0$：
   $$P(|M_n - M_0| \ge t) \;\le\; 2\exp\!\left(-\frac{2t^2}{\sum_{k=1}^n (N_0 + k)^{-2}}\right) \;\le\; 2\exp\big(-2 N_0 t^2\big)$$

**(b)（随机图 $G(n, p)$ 色数 $\chi(G)$ 曝光鞅）** 在 $n$ 个顶点的 Erdős-Rényi 随机图 $G(n, p)$ 中，每对顶点独立以概率 $p$ 连边。记图的最小合法着色数（色数）为 $\chi(G)$。证明无需知道 $\mathbb{E}[\chi(G)]$ 的解析公式，即可导出 $P(|\chi(G) - \mathbb{E}[\chi(G)]| \ge t) \le 2e^{-t^2/(2n)}$！

#### 完整手推解答
**解答 (a)**：
1. **验算鞅性与收敛**：给定 $\mathcal{F}_{n-1}$（即已知 $R_{n-1}$ 与总数 $N_{n-1} = N_0 + n - 1$），第 $n$ 步摸红球概率为 $\frac{R_{n-1}}{N_{n-1}}$（新比例变为 $\frac{R_{n-1}+1}{N_{n-1}+1}$），摸蓝球概率为 $\frac{N_{n-1}-R_{n-1}}{N_{n-1}}$（新比例变为 $\frac{R_{n-1}}{N_{n-1}+1}$）。算条件期望：
   $$\mathbb{E}[M_n \mid \mathcal{F}_{n-1}] \;=\; \frac{R_{n-1}}{N_{n-1}}\cdot\frac{R_{n-1} + 1}{N_{n-1} + 1} + \frac{N_{n-1} - R_{n-1}}{N_{n-1}}\cdot\frac{R_{n-1}}{N_{n-1} + 1} \;=\; \frac{R_{n-1}(R_{n-1} + 1 + N_{n-1} - R_{n-1})}{N_{n-1}(N_{n-1} + 1)} \;=\; \frac{R_{n-1}}{N_{n-1}} \;=\; M_{n-1}$$
   故 $\{M_n\}$ 是严格鞅！且因为 $0 \le M_n \le 1$ 一致有界，既满足**定理 40.6（Doob 鞅收敛定理）**得 $M_n \xrightarrow{\text{a.s.}} M_\infty$，又满足 Ch 38 一致有界护盾自动升级为 $L^1$ 收敛！（进阶组合计算可证 $M_\infty \sim \mathrm{Beta}(r_0, b_0)$，图 1(c) 已直观实证！）。
2. **精确条件步宽与 Azuma 护栏**：在第 $k$ 步，给定 $\mathcal{F}_{k-1}$ 后，$M_k - M_{k-1}$ 仅有两个可能取值：
   $$B_k = \frac{R_{k-1} + 1}{N_0 + k} - M_{k-1}, \qquad A_k = \frac{R_{k-1}}{N_0 + k} - M_{k-1}$$
   两者之差恰好是确定常数 **$B_k - A_k = \dfrac{1}{N_0 + k} =: w_k$**！直接套用**定理 40.5（Azuma-Hoeffding）**即得前一个不等式！
   再用裂项放缩估总方差和：$\frac{1}{(N_0 + k)^2} < \frac{1}{(N_0 + k - 1)(N_0 + k)} = \frac{1}{N_0 + k - 1} - \frac{1}{N_0 + k}$，对 $k=1\dots n$ 望远镜求和立得：
   $$\sum_{k=1}^n \frac{1}{(N_0 + k)^2} \;<\; \sum_{k=1}^\infty \left(\frac{1}{N_0 + k - 1} - \frac{1}{N_0 + k}\right) \;=\; \frac{1}{N_0}$$
   代入分母即证对一切步数 $n$（乃至 $n \to \infty$ 的随机极限 $M_\infty$！）均满足 $P(|M_n - M_0| \ge t) \le 2e^{-2N_0 t^2}$！（图 2(d) 完美印证！）

**解答 (b)**：
按顶点编号逐个揭晓随机图的所有连边：令 $\mathcal{F}_k$ 为“前 $k$ 个顶点 $\{v_1, \dots, v_k\}$ 之间全部 $\binom{k}{2}$ 条边是否存在”生成的 $\sigma$-代数（$\mathcal{F}_0 = \{\emptyset, \Omega\}$，故 $M_0 = \mathbb{E}[\chi(G)]$；$\mathcal{F}_n$ 含整张图信息，故 $M_n = \chi(G)$）。
构造 **Doob 顶点曝光鞅** $M_k := \mathbb{E}[\chi(G) \mid \mathcal{F}_k]$。
考察单步差分 $M_k - M_{k-1}$：从 $\mathcal{F}_{k-1}$ 到 $\mathcal{F}_k$，仅仅揭晓了顶点 $v_k$ 与 $\{v_1, \dots, v_{k-1}\}$ 之间的连边向量 $\mathbf{e}_k$。因为不同顶点的边彼此独立，对任何两种不同的连边配置 $\mathbf{e}_k$ 与 $\mathbf{e}_k'$，哪怕把 $v_k$ 的所有连边全改掉，只需给顶点 $v_k$ 单独分配一种**全新颜色**就能合法着色——因此图色数的变动绝对不超过 $1$：$|\chi(G) - \chi(G')| \le 1$！于是 $|M_k - M_{k-1}| \le 1$ a.s.（取 $c_k = 1$）。
直接套用 **Azuma-Hoeffding 不等式（定理 40.5 对称版）**，立得：
$$P\big(|\chi(G) - \mathbb{E}[\chi(G)]| \ge t\big) \;\le\; 2\exp\!\left(-\frac{t^2}{2n}\right) \qquad \blacksquare$$

---

## 6. Python 可视化与数值/符号验证（Code & Visualization）

本节配套脚本 [`scripts/ch40_martingales_stopping_times_azuma.py`](../scripts/ch40_martingales_stopping_times_azuma.py) 在 `mathexpert` 环境中实跑验证了全部 SymPy 符号鞅性与高精度蒙特卡洛实验，并生成两张高清四联图：

![公平随机游走停时、倍投陷阱、Pólya 鞅收敛与非 L1 乘积鞅反例](../assets/ch40_martingales_and_optional_stopping.png)

![Azuma-Hoeffding 相依集中、Doob 极大值、ABRACADABRA 鞅与 Pólya 集中护栏](../assets/ch40_azuma_hoeffding_and_doob_ineq.png)

### 图像与实测结果深度解读
1. **图 1(a) 与 1(b)（OST 精准预测与倍投法骗局破译）**：
   - 图 1(a) 直观展示公平随机游走在 $-b=-6$ 与 $+a=+10$ 吸收边界内的停时轨道，$20,000$ 次模拟实测胜率 `0.37480`（理论 `0.37500`）、平均时长 `59.869` 步（理论 `60` 步）；非对称 $p=0.45, a=b=10$ 实测胜率 `0.11960`（理论 `0.11850`）；
   - 图 1(b) 彻底撕下倍投法的面纱：随着允许最大连输次数 $K$ 增大，赢 $+1$ 元的胜率 $1 - 2^{-K}$ 贴近 $100\%$，但单次爆仓亏损额 $2^K - 1$ 按指数直线飙升；在 $K=6$（本金 $63$ 元）$40,000$ 局实测中，高达 `98.36%` 的胜率被少数 `-63` 元爆仓彻底抹平，实测总均值为 `-0.0528` 元（围绕理论值 `0` 统计涨落）！
2. **图 1(c) 与 1(d)（Doob 鞅收敛与非一致可积反例）**：
   - 图 1(c) 展示 12 条初始 $r_0=b_0=2$ 的 Pólya 罐子轨道各自收敛到不同的随机常数 $M_\infty(\omega)$，内嵌的 $15,000$ 次终点直方图严丝合缝贴合 $\mathrm{Beta}(2, 2)$ 理论密度；
   - 图 1(d) 展示非负乘积鞅 $M_n = \prod Y_k$（$Y_k \in \{0, 2\}$）：存活概率 $2^{-n}$ 垂直俯冲归零（a.s. 收敛于 $0$），而唯一幸存峰 $2^n$ 对称冲天，牢牢锁住 $\mathbb{E}[M_n] \equiv 1 \neq 0 = \mathbb{E}[M_\infty]$！
3. **图 2(a) 与 2(b)（Azuma-Hoeffding 与 Doob 极大值不等式实证）**：
   - 图 2(a) 构造每步条件分布随历史余额 $M_{k-1}$ 符号翻转的强相依变幅鞅（条件区间宽恒为 $w_k = \frac{4}{3}$），实测不仅终点 $M_n$，连整条轨道运行最大值 $\max_{k\le n} M_k$ 都稳稳压在精确区间宽 Azuma 指数护栏 $\exp(-2t^2 / (n(4/3)^2))$ 下方（比粗略对称界 $\exp(-t^2/(2n))$ 紧致数个数量级！）；
   - 图 2(b) 在 $n=100$ 步对称随机游走上对比多项式 Doob/Kolmogorov 界 $n/t^2$ 与指数 Doob-Azuma 最大值界 $2e^{-t^2/(2n)}$，清晰呈现指数界的碾压优势与轨道最大值约为终点尾概率 $2$ 倍的反射原理！
4. **图 2(c) 与 2(d)（ABRACADABRA 鞅魔法与 Pólya 永久集中带）**：
   - 图 2(c) 全面验证了 `HT / HH / HTH / HHH / HTHT / HHHH` 六大模式的期望步数，模拟均值 `4.025 / 5.979 / 10.010 / 13.896 / 20.078 / 29.840` 与鞅公式精确值 `4 / 6 / 10 / 14 / 20 / 30` 严丝合缝！
   - 图 2(d) 在初值 $r_0 = b_0 = 25$ 的 Pólya 罐子中实证：尽管过程强相依且无穷步不停止，因为 $\sum_{k=1}^\infty (50+k)^{-2} < \frac{1}{50}$ 收敛，Azuma 99% 集中护栏迅速水平封顶，把整个无穷随机极限 $M_\infty$ 永久锁定在 $0.5 \pm 0.230$ 走廊内！

### 完整可独立运行的 Python 脚本

```python
"""
Ch 40: 鞅论、停时与相依序列集中 — Python 可视化与数值/符号验证脚本
运行命令：C:\Users\Upsil\.conda\envs\mathexpert\python.exe scripts\ch40_martingales_stopping_times_azuma.py
"""

from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import apply_style, save_fig, PALETTE

# ==================== 顶层可调超参数 ====================
SEED = 20270102
GR_A, GR_B = 10, 6          # 例题 40.1 吸收边界 +a 与 -b
N_MC_GR = 20000             # 赌徒破产模拟次数
N_MC_PATTERN = 30000        # 例题 40.2 硬币模式模拟次数
N_MC_POLYA = 15000          # 例题 40.3 Pólya 罐子模拟次数
N_MC_AZUMA = 40000          # Azuma-Hoeffding 与 Doob 极大值模拟次数
N_AZUMA_STEPS = 80          # 相依鞅步数
# ========================================================


def simulate_pattern_hitting_time(rng: np.random.Generator, pattern: str, n_trials: int) -> np.ndarray:
    """用 KMP 自动机向量化高效模拟独立均匀硬币首次出现 pattern 的停时步数。"""
    L = len(pattern)
    target = np.array([1 if ch == "H" else 0 for ch in pattern], dtype=np.int8)
    trans = np.zeros((L + 1, 2), dtype=np.int8)
    for s in range(L):
        for bit in (0, 1):
            cand = np.append(target[:s], bit)
            nxt = 0
            for k in range(min(L, len(cand)), 0, -1):
                if np.array_equal(cand[-k:], target[:k]):
                    nxt = k
                    break
            trans[s, bit] = nxt
    trans[L, 0] = trans[L, 1] = L

    states = np.zeros(n_trials, dtype=np.int8)
    times = np.zeros(n_trials, dtype=np.int32)
    active = np.ones(n_trials, dtype=bool)
    step = 0
    while np.any(active):
        step += 1
        idx = np.flatnonzero(active)
        flips = rng.integers(0, 2, size=idx.size, dtype=np.int8)
        new_s = trans[states[idx], flips]
        states[idx] = new_s
        hit = new_s == L
        if np.any(hit):
            times[idx[hit]] = step
            active[idx[hit]] = False
    return times


def abracadabra_expected_time(pattern: str) -> int:
    """Li (1980) 公平赌场鞅公式：sum_{k: 前后缀匹配} 2^k。"""
    L = len(pattern)
    return sum(2**k for k in range(1, L + 1) if pattern[:k] == pattern[L - k:])


def verify_symbolic_and_numeric(rng: np.random.Generator) -> None:
    """SymPy 符号验证与蒙特卡洛核验。"""
    # 1. De Moivre 指数鞅乘子与 Pólya 罐子鞅性 SymPy 零差校验
    p, R, N_tot = sp.symbols("p R N", positive=True)
    assert sp.simplify(p * ((1 - p) / p) + (1 - p) * (p / (1 - p))) == 1
    assert sp.simplify((R / N_tot) * ((R + 1) / (N_tot + 1)) + ((N_tot - R) / N_tot) * (R / (N_tot + 1)) - R / N_tot) == 0

    # 2. 对称与非对称赌徒破产模拟
    pos = np.zeros(N_MC_GR, dtype=np.int32); act = np.ones(N_MC_GR, dtype=bool); taus = np.zeros(N_MC_GR, dtype=np.int32)
    t_s = 0
    while np.any(act):
        t_s += 1; idx = np.flatnonzero(act)
        pos[idx] += rng.choice(np.array([-1, 1], dtype=np.int32), size=idx.size)
        done = (pos[idx] >= GR_A) | (pos[idx] <= -GR_B)
        if np.any(done): taus[idx[done]] = t_s; act[idx[done]] = False
    print(f"[MC 例题 40.1 对称] P(赢)={np.mean(pos >= GR_A):.5f} (0.37500), E[tau]={np.mean(taus):.3f} (60)")

    # 3. 模式首中期望步数核验
    for pat in ["HT", "HH", "HTH", "HHH", "HTHT", "HHHH"]:
        th = abracadabra_expected_time(pat)
        mc = float(np.mean(simulate_pattern_hitting_time(rng, pat, N_MC_PATTERN)))
        print(f"[MC 例题 40.2] 模式 {pat:<4s}: 模拟={mc:6.3f} (理论精确值={th})")


if __name__ == "__main__":
    verify_symbolic_and_numeric(np.random.default_rng(SEED))
```
*(完整包含全部两张高清四联图绘制细节的脚本已保存至 [`scripts/ch40_martingales_stopping_times_azuma.py`](../scripts/ch40_martingales_stopping_times_azuma.py)，可直接一键运行复现！)*

---

## 7. 本章小结与分级刻意练习（Summary & Exercises）

### 核心脉络与记忆锚点
1. **鞅是“公平动态守恒律”的纯数学提纯**：信息流 $\{\mathcal{F}_n\}$ 刻画时间分辨率，可预测过程刻画开牌前决策，鞅 $\mathbb{E}[M_{n+1}\mid\mathcal{F}_n] = M_n$ 剥离了独立性与马尔可夫性假设，却完整保留了期望恒定、$L^2$ 差分正交与鞅变换封闭性（“无法靠下注策略打败公平赌场”）。
2. **可选停时定理（OST）是有护栏的守恒律**：任何停时截断 $M_{n \wedge \tau}$ 必是鞅；但把确定 $n$ 放行到无穷 $n \to \infty$ 必须有护栏（有界停时、一致有界停过程，或 $\mathbb{E}[\tau]<\infty$ 配条件有界增量），否则就会出现“首中 $+1$”与“无限本金倍投”的假象！一旦护栏齐全，OST 便能 3 行代数秒杀赌徒破产概率、期望游戏时长与 ABRACADABRA 模式首次出现步数。
3. **Doob 极大值 + 条件 Hoeffding ＝ Azuma-Hoeffding 相依集中**：借助非负指数下鞅与逐层剥洋葱，只要每步鞅差分落入宽度 $\le w_k$ 的条件区间，无论过程多么强相依，终点与整条运行最大值均服从 $\exp(-2t^2/\sum w_k^2)$ 指数集中（正式统一 Ch 37 Hoeffding 与 McDiarmid）。
4. **鞅收敛定理与一致可积性（UI）分水岭**：下界托住（或 $L^1$ 正部一致有界）的下鞅总上穿次数期望有限，故几乎必然收敛到有限 $X_\infty \in L^1$；但若缺少一致可积性，质量可能逃进极小概率的爆炸尖峰（如 $M_n = \prod Y_k$），导致 a.s. 归零却不 $L^1$ 收敛！

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题

**练习 1（鞅论高频陷阱排雷）**
判断以下 4 个命题的真假；真命题给出简短严证，假命题给出显式反例：
1. 若 $\{M_n\}$ 与 $\{N_n\}$ 是关于同一信息流 $\{\mathcal{F}_n\}$ 的两个平方可积鞅，则它们的乘积 $\{M_n N_n\}$ 必仍是鞅。
2. 若 $\{M_n\}$ 是 $L^2$ 鞅，则 $\{M_n^2\}$ 是下鞅，且其 Doob 分解中的单调递增补偿器为 $A_n = \sum_{k=1}^n \mathbb{E}[(M_k - M_{k-1})^2 \mid \mathcal{F}_{k-1}]$。
3. 若 $\tau$ 与 $\sigma$ 均为关于 $\{\mathcal{F}_n\}$ 的停时且 $\tau \ge \sigma$，则差值 $\tau - \sigma$ 必仍是停时。
4. 任意常数过程 $M_n \equiv c$ 既是鞅、又是下鞅、又是上鞅。

**练习 2（停时封闭性与“最大值时刻不是停时”反例严证）**
1. 设 $\tau, \sigma$ 为关于 $\{\mathcal{F}_n\}$ 的两个停时，请零跳步证明：$\tau \wedge \sigma := \min(\tau, \sigma)$、$\tau \vee \sigma := \max(\tau, \sigma)$ 以及 $\tau + \sigma$ 均为停时！
2. 设独立均匀抛两次硬币（$X_1, X_2 \in \{-1, +1\}$），$S_0 = 0, S_1 = X_1, S_2 = X_1 + X_2$，自然信息流 $\mathcal{F}_n = \sigma(X_1, \dots, X_n)$。定义 $\tau_{\max} := \arg\max_{0 \le k \le 2} S_k$（若有并列取首次达到最大值的时刻）。请显式写出事件 $\{\tau_{\max} \le 1\}$ 包含的样本点集合，证明 $\{\tau_{\max} \le 1\} \notin \mathcal{F}_1$，坐实它**不是停时**！

---

#### 🟡 计算与手推证明题

**练习 3（用可选停时定理零跳步严证 Wald 第一与第二恒等式！）**
设 $X_1, X_2, \dots$ 独立同分布，具有有限均值 $\mathbb{E}[X_1] = \mu$ 与有限方差 $\mathrm{Var}(X_1) = \sigma^2 < \infty$，自然信息流 $\mathcal{F}_n = \sigma(X_1, \dots, X_n)$，部分和 $S_n = \sum_{k=1}^n X_k$（$S_0 = 0$）。设 $\tau$ 为满足 **$\mathbb{E}[\tau] < \infty$** 的停时（注意 $\tau$ 可任意依赖历史 $X_1, \dots, X_\tau$，不再要求如 Ch 34 练习 5 那样与 $\{X_i\}$ 独立！）。请证明：
1. **Wald 第一恒等式**：利用鞅 $M_n := S_n - n\mu$ 核验 OST 护栏 (c)，严证 $\mathbb{E}[S_\tau] = \mu\,\mathbb{E}[\tau]$；
2. **Wald 第二恒等式**（在进一步假设 $\tau \le N$ 有界或 $\mathbb{E}[\tau] < \infty$ 配 $X_i$ 有界时）：利用二次鞅 $Q_n := (S_n - n\mu)^2 - n\sigma^2$，严证 $\mathbb{E}\big[(S_\tau - \tau\mu)^2\big] = \sigma^2\,\mathbb{E}[\tau]$！

**练习 4（ABRACADABRA 鞅再出击：口算 4 步模式期望时间！）**
套用例题 40.2 的公平赌场鞅公式，计算独立均匀抛硬币首次出现 `HTHT`、`HHHH`、`HHTT` 与 `HTTH` 四个长度同为 $4$ 的模式的精确期望步数，并按大小排序，直观体会“自重叠前缀”如何推高期望等待时间！

**练习 5（Freedman / 鞅版 Bernstein 集中不等式核心一步！）**
如果鞅差分 $D_k = M_k - M_{k-1}$ 虽然幅值界 $|D_k| \le M$ 很大，但每步的条件方差 $\sigma_k^2 := \mathbb{E}[D_k^2 \mid \mathcal{F}_{k-1}]$ 非常小（类似 Ch 37 稀疏二项情形），Azuma-Hoeffding 会过于保守！请结合 **Ch 37 定理 37.5（Bernstein 指数矩引理）**，假设 $|D_k| \le M$ a.s. 且累计可预测二次变差几乎必然受控：$\sum_{k=1}^n \mathbb{E}[D_k^2 \mid \mathcal{F}_{k-1}] \le v$ a.s.。证明对一切 $\lambda \in (0, 3/M)$，过程
$$L_k(\lambda) \;:=\; \exp\!\left(\lambda (M_k - M_0) - \frac{\lambda^2 / 2}{1 - \lambda M / 3}\sum_{j=1}^k \mathbb{E}[D_j^2 \mid \mathcal{F}_{j-1}]\right)$$
是一个**非负上鞅**（从而 $\mathbb{E}[L_n(\lambda)] \le 1$），并一步导出方差感知的 **Freedman 相依集中不等式**：
$$P(M_n - M_0 \ge t) \;\le\; \exp\!\left(-\frac{t^2 / 2}{v + M t / 3}\right)$$

---

#### 🔵 Python 探索与验证题

**练习 6（非对称赌徒破产验证与倍投最大回撤统计）**
基于 [`scripts/ch40_martingales_stopping_times_azuma.py`](../scripts/ch40_martingales_stopping_times_azuma.py) 完成两项小实验：
1. 固定边界 $a = b = 10$，扫描单步胜率 $p \in \{0.40, 0.45, 0.48, 0.49, 0.50, 0.51, 0.52, 0.55\}$，对比模拟胜率与 De Moivre 解析公式 $\frac{(q/p)^b - 1}{(q/p)^{a+b} - 1}$ 曲线，亲眼见证 $p = 0.50$ 附近的急剧 S 形相变；
2. 模拟 $10,000$ 次“无下界对称随机游走首次触及 $+1$”的停时 $\tau$（设截断上限 $T_{\max} = 50,000$），观察样本均值如何随 $T_{\max}$ 增大而持续发散（验证 $\mathbb{E}[\tau] = +\infty$！）。

---

<details>
<summary>查看分步参考解答（严禁跳步）</summary>

#### 练习 1 解答
1. **假！** 反例：取标准对称随机游走 $M_n = N_n = S_n$（均是鞅），但乘积 $M_n N_n = S_n^2$ 满足 $\mathbb{E}[S_{n+1}^2 \mid \mathcal{F}_n] = S_n^2 + 1 > S_n^2$，是严格下鞅而非鞅！（两鞅之积为鞅当且仅当条件协方差 $\mathbb{E}[\Delta M_k \Delta N_k \mid \mathcal{F}_{k-1}] = 0$！）
2. **真！** 由条件 Jensen 立知 $M_n^2$ 是下鞅。计算其一步条件漂移增量：
   $$\mathbb{E}[M_k^2 - M_{k-1}^2 \mid \mathcal{F}_{k-1}] \;=\; \mathbb{E}\big[(M_k - M_{k-1})^2 + 2M_{k-1}(M_k - M_{k-1}) \mid \mathcal{F}_{k-1}\big] \;=\; \mathbb{E}[(M_k - M_{k-1})^2 \mid \mathcal{F}_{k-1}] + 0$$
   由定理 40.2 Doob 分解公式立得补偿器 $A_n = \sum_{k=1}^n \mathbb{E}[(M_k - M_{k-1})^2 \mid \mathcal{F}_{k-1}]$！
3. **假！** 反例：抛一次硬币 $X_1 \in \{-1, +1\}$，令确定停时 $\sigma \equiv 1$，令停时 $\tau := 1$（若 $X_1 = +1$）或 $\tau := 2$（若 $X_1 = -1$）——注意 $\{\tau \le 1\} = \{X_1 = +1\} \in \mathcal{F}_1$ 且 $\{\tau \le 2\} = \Omega \in \mathcal{F}_2$，故 $\tau \ge \sigma$ 确是停时！然而看差值 $\tau - \sigma$：事件 $\{\tau - \sigma \le 0\} = \{\tau = 1\} = \{X_1 = +1\} \notin \mathcal{F}_0 = \{\emptyset, \Omega\}$！在时刻 $0$ 无法预知 $X_1$ 的结果，故 $\tau - \sigma$ **绝不是停时**！
4. **真！** 常值随机变量对任何 $\sigma$-代数均可测、绝对可积，且 $\mathbb{E}[c \mid \mathcal{F}_n] = c$ 同时满足 $=, \ge, \le$！$\blacksquare$

---

#### 练习 2 解答
1. 固定任意非负整数 $n \ge 0$：
   - **$\tau \wedge \sigma$**：$\{\tau \wedge \sigma \le n\} = \{\tau \le n\} \cup \{\sigma \le n\} \in \mathcal{F}_n$（两个 $\mathcal{F}_n$-可测集的并集仍在 $\mathcal{F}_n$ 内！）；
   - **$\tau \vee \sigma$**：$\{\tau \vee \sigma \le n\} = \{\tau \le n\} \cap \{\sigma \le n\} \in \mathcal{F}_n$（交集仍在 $\mathcal{F}_n$ 内！）；
   - **$\tau + \sigma$**：因为 $\tau, \sigma$ 取非负整数值，把和 $\le n$ 按 $\tau$ 的取值逐项拆分：
     $$\{\tau + \sigma \le n\} \;=\; \bigcup_{k=0}^n \big(\{\tau = k\} \cap \{\sigma \le n - k\}\big)$$
     对每个 $0 \le k \le n$，有 $\{\tau = k\} \in \mathcal{F}_k \subseteq \mathcal{F}_n$ 与 $\{\sigma \le n - k\} \in \mathcal{F}_{n-k} \subseteq \mathcal{F}_n$，有限并交仍在 $\mathcal{F}_n$ 中，故 $\tau + \sigma$ 是停时！
2. 4 个基本样本点为 $\Omega = \{++, +-, -+, --\}$。信息流 $\mathcal{F}_1 = \sigma(X_1)$ 只有 4 个事件：$\emptyset,\; \{++, +-\},\; \{-+, --\},\; \Omega$（它只能分辨第一枚硬币，绝不能切开 $\{++, +-\}$！）。逐点计算 $S = (S_0, S_1, S_2)$ 与首次达峰时刻 $\tau_{\max}$：
   - $++$：$S = (0, 1, 2) \implies \tau_{\max} = 2$；
   - $+-$：$S = (0, 1, 0) \implies \tau_{\max} = 1$；
   - $-+$：$S = (0, -1, 0) \implies \tau_{\max} = 0$（$0$ 首次达到最大值 $0$）；
   - $--$：$S = (0, -1, -2) \implies \tau_{\max} = 0$。
   于是 $\{\tau_{\max} \le 1\} = \{+-, -+, --\}$，它把原子 $\{++, +-\}$ 拦腰斩断，绝不在 $\mathcal{F}_1$ 中！故 $\tau_{\max}$ **不是停时**！$\blacksquare$

---

#### 练习 3 解答
1. **Wald 第一恒等式**：令 $M_n := S_n - n\mu = \sum_{k=1}^n (X_k - \mu)$，显然是初值 $M_0 = 0$ 的鞅。检查 **OST 护栏 (c)**：已知 $\mathbb{E}[\tau] < \infty$，且因为 $X_{n+1}$ 与 $\mathcal{F}_n$ 独立，条件绝对增量是常数：
   $$\mathbb{E}\big[|M_{n+1} - M_n| \mid \mathcal{F}_n\big] \;=\; \mathbb{E}\big[|X_{n+1} - \mu|\big] \;\le\; \mathbb{E}[|X_1|] + |\mu| \;=:\; C \;<\; \infty$$
   完全满足护栏 (c)！直接套用定理 40.3 得 $0 = \mathbb{E}[M_0] = \mathbb{E}[M_\tau] = \mathbb{E}[S_\tau - \tau\mu]$，移项即证 $\mathbb{E}[S_\tau] = \mu\,\mathbb{E}[\tau]$！
2. **Wald 第二恒等式**：令零均值中心化变量 $Y_k := X_k - \mu$（$\mathbb{E}[Y_k] = 0,\; \mathbb{E}[Y_k^2] = \sigma^2$），则 $S_n - n\mu = \sum_{k=1}^n Y_k =: \tilde{S}_n$。构造二次鞅 $Q_n := \tilde{S}_n^2 - n\sigma^2$（$Q_0 = 0$）。
   - 若 $\tau \le N$ 有界，直接套用 OST 护栏 (a) 立得 $0 = \mathbb{E}[Q_\tau] = \mathbb{E}[\tilde{S}_\tau^2] - \sigma^2\mathbb{E}[\tau]$！
   - 对一般 $\mathbb{E}[\tau] < \infty$（无需有界假设，用 $L^2$ 截断法一步到位！）：对任意整数 $m < n$，由停止鞅差分正交性得：
     $$\mathbb{E}\big[(\tilde{S}_{n\wedge\tau} - \tilde{S}_{m\wedge\tau})^2\big] \;=\; \sum_{k=m+1}^n \mathbb{E}\big[\mathbf{1}_{\{\tau \ge k\}} Y_k^2\big] \;=\; \sigma^2 \sum_{k=m+1}^n P(\tau \ge k) \;=\; \sigma^2 \mathbb{E}\big[(n\wedge\tau) - (m\wedge\tau)\big]$$
     因 $\mathbb{E}[\tau] < \infty$，当 $m, n \to \infty$ 时右端趋于 $0$！这说明 $\{\tilde{S}_{n\wedge\tau}\}$ 是完备空间 $L^2(\Omega)$（Ch 30–31！）中的**柯西列**！又因 $\tilde{S}_{n\wedge\tau} \xrightarrow{\text{a.s.}} \tilde{S}_\tau$，故 $\tilde{S}_{n\wedge\tau} \xrightarrow{L^2} \tilde{S}_\tau$！在等式 $\mathbb{E}[\tilde{S}_{n\wedge\tau}^2] = \sigma^2\mathbb{E}[n\wedge\tau]$ 两边令 $n \to \infty$（左端由 $L^2$ 收敛，右端由 MCT），立证 $\mathbb{E}[(S_\tau - \tau\mu)^2] = \sigma^2\,\mathbb{E}[\tau]$！$\blacksquare$

---

#### 练习 4 解答
逐一检查所有长度 $k \in \{1, 2, 3, 4\}$ 的前后缀匹配：
- `HHTT`：前缀 `H / HH / HHT` vs 后缀 `T / TT / HTT`，无任何真匹配！仅 $k=4 \implies \mathbb{E}[\tau] = 2^4 = \mathbf{16}$；
- `HTTH`：仅 $k=1$（`H`=`H`）与 $k=4$ 匹配 $\implies 2^1 + 2^4 = \mathbf{18}$；
- `HTHT`：$k=2$（`HT`=`HT`）与 $k=4$ 匹配 $\implies 2^2 + 2^4 = \mathbf{20}$；
- `HHHH`：$k=1, 2, 3, 4$ 全部匹配 $\implies 2^1 + 2^2 + 2^3 + 2^4 = \mathbf{30}$！
排序：$16 < 18 < 20 < 30$！自重叠越多，一旦中断前功尽弃的概率结构让尾部等待越漫长！$\blacksquare$

---

#### 练习 5 解答
记 $g(\lambda) := \dfrac{\lambda^2 / 2}{1 - \lambda M / 3} > 0$（对 $\lambda \in (0, 3/M)$）以及条件方差 $\sigma_k^2 := \mathbb{E}[D_k^2 \mid \mathcal{F}_{k-1}]$。
1. 检验非负上鞅性：注意到 $L_k(\lambda) = L_{k-1}(\lambda) \cdot \exp\big(\lambda D_k - g(\lambda)\sigma_k^2\big)$。因为 $L_{k-1}(\lambda) > 0$ 与 $\sigma_k^2$ 均是 $\mathcal{F}_{k-1}$-可测的，调用“已知信息提出来”与 Ch 37 Bernstein 指数矩引理（给定 $\mathcal{F}_{k-1}$，$\mathbb{E}[D_k \mid \mathcal{F}_{k-1}] = 0$ 且 $|D_k| \le M \implies \mathbb{E}[e^{\lambda D_k} \mid \mathcal{F}_{k-1}] \le \exp(g(\lambda)\sigma_k^2)$ a.s.）：
   $$\mathbb{E}\big[L_k(\lambda) \mid \mathcal{F}_{k-1}\big] \;=\; L_{k-1}(\lambda)\,e^{-g(\lambda)\sigma_k^2}\,\mathbb{E}\big[e^{\lambda D_k} \mid \mathcal{F}_{k-1}\big] \;\le\; L_{k-1}(\lambda)\,e^{-g(\lambda)\sigma_k^2}\,e^{g(\lambda)\sigma_k^2} \;=\; L_{k-1}(\lambda) \quad \text{a.s.}$$
   故 $L_k(\lambda)$ 确为非负上鞅，初值 $L_0(\lambda) = 1$，从而 $\mathbb{E}[L_n(\lambda)] \le 1$！
2. 导出 Freedman 不等式：因为累计二次变差 $V_n := \sum_{j=1}^n \sigma_j^2 \le v$ a.s.，故 $e^{-g(\lambda)V_n} \ge e^{-g(\lambda)v}$ a.s.！套用 Markov 不等式：
   $$P(M_n - M_0 \ge t) \;=\; P\!\left(e^{\lambda(M_n - M_0) - g(\lambda)v} \ge e^{\lambda t - g(\lambda)v}\right) \;\le\; e^{-\lambda t + g(\lambda)v}\,\mathbb{E}\big[e^{\lambda(M_n - M_0) - g(\lambda)V_n}\big] \;\le\; e^{-\lambda t + g(\lambda)v}$$
   代入 Ch 37 Bernstein 最优参数 $\lambda^* = \dfrac{t}{v + M t / 3} \in (0, 3/M)$，立刻化简得 $\exp\!\left(-\dfrac{t^2/2}{v + Mt/3}\right)$！$\blacksquare$

---

#### 练习 6 解答要点
1. 在 $a=b=10$ 时，De Moivre 曲线 $\frac{1}{(q/p)^{10}+1}$ 在 $p=0.50$ 处斜率最陡：仅从 $p=0.45$ 升到 $0.55$，胜率就从 `11.85%` 剧烈跳升至 `88.15%`；
2. 实测无下界游走首次触及 $+1$ 的截断样本均值随截断上限 $T_{\max}$ 呈 $\Theta(\sqrt{T_{\max}})$ 持续发散（因 $P(\tau > t) \sim \sqrt{\frac{2}{\pi t}}$ 重尾，积分 $\int t^{-1/2} dt = \infty$！），直证 $\mathbb{E}[\tau] = +\infty$！

</details>
