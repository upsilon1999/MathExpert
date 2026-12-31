# 第 02 章：映射、函数、实数完备性与上下确界

> **第 1 卷 · 数学语言、逻辑与离散基础（2 / 4）**

---

## 1. 章节导读与知识坐标

- **前置依赖**：[第 01 章：数理逻辑、证明方法与集合论语言](./ch01_logic_proofs_sets.md)（特别是量词与嵌套量词否定、逆否法与反证法、良序原理、任意指标族交并、二元关系与偏序上界）。
- **本章核心问题**：
  1. 我们在高中把函数当成“一条解析式 $y = f(x)$”，但现代数学为什么坚持把函数（映射）定义为“定义域、陪域与对应法则”三元组？为什么连根本不可逆的函数 $f(x) = x^2$，论文里也敢大摇大摆地写 $f^{-1}(B)$？
  2. 我们在第 01 章已经证明了 $\sqrt{2} \notin \mathbb{Q}$。这意味着有理数轴上其实布满了密密麻麻的“针孔”。实数 $\mathbb{R}$ 到底靠哪一条公理把这些针孔全部焊死？又如何兑现我们在第 01 章留下的承诺——严格证明实数的**阿基米德性质**？
  3. 面对没有最大值的开区间 $(0, 1)$，以及永不收敛的震荡数列 $a_n = (-1)^n(1 + 3/n)$，普通的 $\max$、$\min$ 和 $\lim$ 全部失灵。数学家发明的 **$\sup$（上确界）、$\inf$（下确界）、$\limsup$（上极限）与 $\liminf$（下极限）** 究竟如何优雅地接管一切？
- **本章知识清单**：
  - 映射的严格定义（定义域、陪域、值域）、单射/满射/双射、复合映射的结合律与单满射反推律、左逆/右逆与双边逆映射定理；
  - 前像 $f(A)$ 与原像 $f^{-1}(B)$ 的完整运算律（原像完美保交/并/补/差，前像只保并、交集仅单向包含 $\subseteq$）及往返嵌套关系；
  - 实数有序域公理、有理数 $\mathbb{Q}$ 不完备的严格构造性证明、**实数完备性公理（确界公理）**；
  - 上下界、**上确界 $\sup$ 与下确界 $\inf$ 的 $\varepsilon$-刻画定理**、广义实数轴 $\overline{\mathbb{R}}$ 与空集约定、$\sup/\inf$ 六大运算法则（含集合和可加性、函数和次可加性与**极小极大不等式**）；
  - 完备性的三大经典推论（无跳步证明）：**阿基米德性质**、有理数/无理数稠密性、$\sqrt{2} \in \mathbb{R}$ 的存在唯一性；
  - 仅由 $\sup/\inf$ 严格定义的**上极限 $\limsup$ 与下极限 $\liminf$**、四界排序定理、$\varepsilon$-刻画定理与次可加性；
  - 绝对值、实数轴距离与 $\varepsilon$-邻域、**三角不等式、反三角不等式**、$\max/\min$ 绝对值公式与**上确界反三角不等式**。

---

## 2. 从已知出发：高中直觉的三大“卡壳瞬间”

在高中数学中，你已经熟练掌握了初等函数图像、反函数求法、以及闭区间上的最大值/最小值。可一旦翻开大学分析教材或现代科研论文，下面三个日常习惯立刻会让你撞墙：

1. **习惯一：“解析式相同，就是同一个函数。”**
   看看 $f(x) = x^2$。如果定义域和目标空间都是 $\mathbb{R}$，它既非单射也非满射，根本不可逆；如果把目标空间缩成 $\mathbb{R}_+ = [0, \infty)$，它立刻变成满射；如果把定义域也缩成 $\mathbb{R}_+$，它瞬间变成完美可逆的双射！**只写公式不写定义域与陪域，在现代数学里就像只给菜谱不说食材和份量**。
2. **习惯二：“函数不可逆，就不能写 $f^{-1}$。”**
   你在论文里肯定见过对完全不可逆的函数 $f$ 写 $f^{-1}([1, 4])$ 或概率论里写 $X^{-1}((-\infty, t])$。其实这里的 $f^{-1}$ 根本不是“反函数”，而是把目标集合拉回定义域的**原像（Preimage）**——它对**任何**映射永远存在，而且代数性质好到令人发指！
3. **习惯三：“有上界就一定有最大值；数列不收敛就没法谈极限。”**
   集合 $S = (0, 1)$ 明显有上界（比如 $1, 2, 100$），但它有最大值吗？你报出任何 $x \in (0, 1)$，中点 $\frac{x+1}{2}$ 还在 $(0, 1)$ 里且比 $x$ 更大，所以 $\max S$ 根本不存在！同样，数列 $a_n = (-1)^n(1 + 3/n)$ 在 $+1$ 与 $-1$ 之间来回震荡，普通极限 $\lim_{n\to\infty} a_n$ 不存在，但我们一眼就能看出它长期的“顶棚”在 $+1$、“地板”在 $-1$。为了把这种直觉变成可推导、可证明的精确工具，数学家打造了 **$\sup, \inf, \limsup, \liminf$** 四把利刃。

---

## 3. 核心直觉与几何图像

进入严格定义之前，先用三幅鲜活的几何图像把本章的骨架立在脑海里。

### 直觉 1：单射、满射与双射——“投箭靶”的三种状态
把映射 $f : X \to Y$ 想象成从定义域 $X$ 向陪域 $Y$ 射箭，要求 $X$ 中的每个点必须射出**恰好一支箭**（不能不射，也不能一支分叉成两支）：
- **单射（Injective / One-to-One）＝“绝不撞靶”**：$Y$ 中的每个目标最多被射中一次（允许有些靶子没被射中，见图 1a）；
- **满射（Surjective / Onto）＝“靶场全覆盖”**：$Y$ 中的每个目标至少被射中一次，没有任何空靶（允许多个箭头扎在同一个靶子上，见图 1b）；
- **双射（Bijective）＝“完美一一配对”**：既不撞靶、也不留空靶（图 1c）。只有此时，你把每一支箭的箭头掉转方向，才恰好构成从 $Y$ 回到 $X$ 的合法映射 $f^{-1}$！

### 直觉 2：为什么原像 $f^{-1}(B)$ 永远“不丢信息”，而前像 $f(A)$ 却会“撞车”？
把映射 $f$ 想象成给人群按“出生年份”归档（$x \mapsto \text{出生年份}$）：
- **前像（顺推）的隐患**：两个毫无交集的小组 $A_1$（北京员工）和 $A_2$（上海员工），$A_1 \cap A_2 = \emptyset$。但分别查询两组的出生年份集合，却可能都是 $\{1995, 1998\}$，交集非空！这就是为什么**多对一的“碰撞”会破坏前像的交集运算**：$f(A_1 \cap A_2) \subseteq f(A_1) \cap f(A_2)$，一般不能画等号（见图 1 右图 $f(x) = x^2$）。
- **原像（逆查）的奇迹**：原像不问“某个结果由谁产生”，而是逐个检查定义域里的每一个人 $x$：“你的出生年份落在年份集合 $B$ 里吗？”因为每个人**有且仅有一个**出生年份，所以：
  - $x$ 的年份落在 $B_1 \cap B_2$ 里 $\iff$ 既落在 $B_1$ 里，又落在 $B_2$ 里！
  - $x$ 的年份不在 $B$ 里 $\iff$ 它落在补集 $B^c$ 里！
  不需要任何可逆性，单靠“每个 $x$ 有唯一函数值 $f(x)$”这条定义，原像就自动完美保持交、并、补、差一切集合运算！

### 直觉 3：$\sup$ 是“贴得最紧的天花板”，$\limsup$ 是“长期的天花板”
- **$\sup S$（上确界）**：把非空有上界集合 $S$ 想象成数轴上的一排点。所有比 $S$ 中每个点都大（或相等）的数都是“天花板”（上界）。现在你把天花板从无穷远缓缓往下压，压到再往下压哪怕一丝丝 $\varepsilon > 0$ 就会撞到集合里的点——这个**卡死在最紧位置的最低天花板**就是 $\sup S$（图 2 左下）。至于集合本身有没有碰上这块天花板（有没有最大值），压根无所谓！
- **$\limsup_{n\to\infty} a_n$（上极限）**：如果一个数列开头几项猛冲到一个极高的尖峰（例如 $a_2 = 2.5$），但后面很快回落，永远只在 $[-1, +1]$ 附近震荡（图 2 右图）。全局上确界 $\sup_k a_k = 2.5$ 会被早期那一次“年少轻狂的冲高”永久锁死；而**上极限**的做法极其聪明：它从第 $n$ 项开始只看尾巴 $\{a_n, a_{n+1}, \dots\}$ 的天花板 $u_n = \sup_{k \ge n} a_k$。随着 $n$ 增大，旧的尖峰一项项被踢出视野，天花板 $u_n$ 一级一级往下落，最终沉降到的最低极限高度 $\inf_n u_n = +1$，就是数列“经久不衰的长期天花板” $\limsup a_n$！

---

## 4. 严谨定义、核心定理与无跳步推导

### 4.1 映射、单射、满射、双射、复合与逆映射

在第 01 章我们定义了笛卡尔积 $X \times Y$。现在，用完全严格的集合论语言给出映射（函数）的定义。

**定义 2.1（映射 / 函数、定义域、陪域与值域）**
设 $X, Y$ 是两个非空集合。从 $X$ 到 $Y$ 的一个**映射（Map / Mapping）**（或称**函数，Function**）是一个三元组 $(X, Y, \Gamma_f)$，记作 $f : X \to Y$，其中 $\Gamma_f \subseteq X \times Y$（称为 $f$ 的**图像，Graph**）满足**存在唯一性条件**：
$$\forall x \in X,\quad \exists!\, y \in Y,\quad (x, y) \in \Gamma_f$$
对每个 $x \in X$，这个唯一对应的 $y$ 记作 $f(x)$，称为 $x$ 在 $f$ 下的**像（Image）**。
- **$X$** 称为 $f$ 的**定义域（Domain）**，记作 $\mathrm{dom}(f)$；
- **$Y$** 称为 $f$ 的**陪域（Codomain）**（目标集合，声明函数值“允许落在哪里”）；
- **$f(X) := \{f(x) \mid x \in X\} \subseteq Y$** 称为 $f$ 的**值域（Range）**或**像集（Image Set）**，也常记作 $\mathrm{im}(f)$（函数值“实际踩到了哪些点”）。
- **映射相等**：两个映射 $f: X_1 \to Y_1$ 与 $g: X_2 \to Y_2$ 相等（$f = g$），当且仅当三者全同：$X_1 = X_2$、$Y_1 = Y_2$，且 $\forall x \in X_1,\; f(x) = g(x)$。

> 💡 **论文符号对照**：
> 论文常同时使用两类箭头，含义严格不同：
> - **普通箭头 $\to$** 用于连接**集合**：$f : \mathbb{R} \to \mathbb{R}_+$（声明定义域与陪域）；
> - **带竖杠箭头 $\mapsto$**（`\mapsto`，读作 maps to）用于连接**具体元素**：$x \mapsto x^2$（声明单个元素的计算规则）。
> 把两者合写在同一行，就是论文里极其凝练的标准写法：$f : \mathbb{R} \to \mathbb{R}_+,\ x \mapsto x^2$。

**定义 2.2（单射、满射与双射）**
设 $f : X \to Y$ 为映射：
1. **单射（Injective / One-to-One）**：不同的输入必产生不同的输出：
   $$\forall x_1, x_2 \in X,\quad x_1 \neq x_2 \implies f(x_1) \neq f(x_2)$$
   **实战中最常用的逆否等价形式**（由第 01 章逆否等价律，证明单射时几乎总是用这一条！）：
   $$\forall x_1, x_2 \in X,\quad f(x_1) = f(x_2) \implies x_1 = x_2$$
2. **满射（Surjective / Onto）**：陪域中的每个元素都被至少命中一次（即值域恰好等于陪域 $f(X) = Y$）：
   $$\forall y \in Y,\quad \exists x \in X,\quad f(x) = y$$
3. **双射（Bijective / One-to-One Correspondence）**：$f$ **既是单射又是满射**。由单射（至多一个原像）与满射（至少一个原像）合体，双射等价于：
   $$\forall y \in Y,\quad \exists!\, x \in X,\quad f(x) = y$$

> ⚠️ **易错陷阱 1：改陪域不改公式，映射的性质天翻地覆！**
> 考察同一个计算公式 $x \mapsto x^2$ 的四个不同映射：
> - $f_1 : \mathbb{R} \to \mathbb{R}$：非单射（$(-1)^2 = 1^2$），非满射（$-1$ 无原像）；
> - $f_2 : \mathbb{R} \to \mathbb{R}_+$：非单射，但**是满射**（对任意 $y \ge 0$，取 $x = \sqrt{y}$ 即得 $x^2 = y$）；
> - $f_3 : \mathbb{R}_+ \to \mathbb{R}$：**是单射**（$x_1, x_2 \ge 0$ 且 $x_1^2 = x_2^2 \implies x_1 = x_2$），但非满射；
> - $f_4 : \mathbb{R}_+ \to \mathbb{R}_+$：**双射**！
> 所以问“$x^2$ 是不是满射？”是一个**病态问题**——不指明定义域与陪域，单满射根本无从谈起！

**定义 2.3（恒等映射与映射复合）**
1. 集合 $X$ 上的**恒等映射（Identity Map）** $\mathrm{id}_X : X \to X$ 定义为 $\forall x \in X,\; \mathrm{id}_X(x) := x$。
2. 设 $f : X \to Y$ 与 $g : Y \to Z$（注意 $f$ 的陪域与 $g$ 的定义域衔接！）。它们的**复合映射（Composition）** $g \circ f : X \to Z$ 定义为：
   $$\forall x \in X,\quad (g \circ f)(x) := g\bigl(f(x)\bigr)$$
   *注意阅读顺序*：$g \circ f$ 是**从右向左**依次作用——先用 $f$ 把 $x$ 送到 $Y$，再用 $g$ 把结果送到 $Z$。
3. **复合的结合律**：若 $f : X \to Y,\; g : Y \to Z,\; h : Z \to W$，则对任意 $x \in X$，
   $$\bigl((h \circ g) \circ f\bigr)(x) = (h \circ g)(f(x)) = h(g(f(x))) = h\bigl((g \circ f)(x)\bigr) = \bigl(h \circ (g \circ f)\bigr)(x)$$
   故 $(h \circ g) \circ f = h \circ (g \circ f)$（可放心省略括号写作 $h \circ g \circ f$）。但**映射复合一般不满足交换律**（$g \circ f \neq f \circ g$，甚至一方根本无定义；即使 $X = Y = Z = \mathbb{R}$，取 $f(x) = x + 1, g(x) = x^2$，则 $(g \circ f)(x) = (x+1)^2 \neq x^2 + 1 = (f \circ g)(x)$）。

**定理 2.1（复合映射的单射/满射传递与反推定理）**
设 $f : X \to Y$ 与 $g : Y \to Z$ 为两个映射，则：
1. 若 $f$ 和 $g$ 都是单射，则 $g \circ f$ 是单射；
2. 若 $f$ 和 $g$ 都是满射，则 $g \circ f$ 是满射；
3. **（反推单射）** 若 $g \circ f$ 是单射，则**内层映射 $f$ 必为单射**（但外层 $g$ 未必单射！）；
4. **（反推满射）** 若 $g \circ f$ 是满射，则**外层映射 $g$ 必为满射**（但内层 $f$ 未必满射！）。

**完整无跳步证明**：
1. **证（1）**：任取 $x_1, x_2 \in X$，设 $(g \circ f)(x_1) = (g \circ f)(x_2)$，即 $g(f(x_1)) = g(f(x_2))$。
   - 因为 $g$ 是单射，由定义 2.2 的逆否形式得 $f(x_1) = f(x_2)$；
   - 又因为 $f$ 是单射，再由单射定义得 $x_1 = x_2$。故 $g \circ f$ 是单射。
2. **证（2）**：任取 $z \in Z$。
   - 因为 $g : Y \to Z$ 是满射，存在 $y \in Y$ 使得 $g(y) = z$；
   - 又因为 $f : X \to Y$ 是满射，对此 $y \in Y$ 存在 $x \in X$ 使得 $f(x) = y$；
   - 代入得 $(g \circ f)(x) = g(f(x)) = g(y) = z$。故 $g \circ f$ 是满射。
3. **证（3）**：任取 $x_1, x_2 \in X$，设 $f(x_1) = f(x_2)$。
   - 因为 $g$ 是映射（相等的输入必有相等的输出），等式两边同时作用 $g$ 得 $g(f(x_1)) = g(f(x_2))$，即 $(g \circ f)(x_1) = (g \circ f)(x_2)$；
   - 因为 $g \circ f$ 是单射，立即推出 $x_1 = x_2$。故 $f$ 必为单射！
4. **证（4）**：任取 $z \in Z$。
   - 因为 $g \circ f : X \to Z$ 是满射，存在 $x \in X$ 使得 $(g \circ f)(x) = z$，即 $g(f(x)) = z$；
   - 令 $y := f(x)$，显然 $y \in Y$ 且满足 $g(y) = z$。故对任意 $z \in Z$ 都找到了 $y \in Y$ 使 $g(y) = z$，即 $g$ 必为满射！$\blacksquare$

> *一句话记忆反推方向（超级好用）*：流水线 $X \xrightarrow{f} Y \xrightarrow{g} Z$：
> - 如果整条线不撞车（$g \circ f$ 单射），那**第一关 $f$ 绝对不能撞车**（一旦第一关把两个不同元素合并成一个，第二关神仙也拆不开！），但第二关 $g$ 可以在 $f$ 根本没踩到的闲置区域 $Y \setminus f(X)$ 上随便撞车！
> - 如果整条线覆盖了整个终点 $Z$（$g \circ f$ 满射），那**最后一关 $g$ 必须能覆盖全部 $Z$**，但第一关 $f$ 只要踩中 $Y$ 中足够让 $g$ 覆盖 $Z$ 的一小块就行，不必踩满整个 $Y$！

**定义 2.4（左逆、右逆与双边逆映射）**
设 $f : X \to Y$：
- 若存在 $g : Y \to X$ 使 $g \circ f = \mathrm{id}_X$，称 $g$ 为 $f$ 的**左逆（Left Inverse）**；
- 若存在 $h : Y \to X$ 使 $f \circ h = \mathrm{id}_Y$，称 $h$ 为 $f$ 的**右逆（Right Inverse）**；
- 若存在 $f^{-1} : Y \to X$ **同时**满足 $f^{-1} \circ f = \mathrm{id}_X$ 与 $f \circ f^{-1} = \mathrm{id}_Y$，则称 $f$ **可逆（Invertible）**，称 $f^{-1}$ 为 $f$ 的**逆映射（Inverse Map）**。

**定理 2.2（可逆性充要定理与复合逆序律）**
1. 映射 $f : X \to Y$ 可逆 $\iff$ $f$ 是双射；且当逆映射存在时，它**必唯一**（而且若 $f$ 同时有左逆 $g$ 和右逆 $h$，则必有 $g = h = f^{-1}$）。
2. 若 $f : X \to Y$ 与 $g : Y \to Z$ 皆为双射，则 $g \circ f$ 也是双射，且其逆映射满足**穿袜穿鞋逆序律**：
   $$(g \circ f)^{-1} = f^{-1} \circ g^{-1}$$

**完整无跳步证明**：
1. **先证（1）的必要性（可逆 $\implies$ 双射）**：设存在 $f^{-1} : Y \to X$ 满足 $f^{-1} \circ f = \mathrm{id}_X$ 且 $f \circ f^{-1} = \mathrm{id}_Y$。
   - 因为恒等映射 $\mathrm{id}_X$ 是单射，对 $f^{-1} \circ f = \mathrm{id}_X$ 应用定理 2.1（3），得 $f$ 是单射；
   - 因为恒等映射 $\mathrm{id}_Y$ 是满射，对 $f \circ f^{-1} = \mathrm{id}_Y$ 应用定理 2.1（4），得 $f$ 是满射。故 $f$ 是双射。
2. **再证（1）的充分性（双射 $\implies$ 存在逆映射）**：设 $f$ 是双射。
   - 由定义 2.2，对每个 $y \in Y$，**存在唯一**的 $x_y \in X$ 使得 $f(x_y) = y$。定义映射 $g : Y \to X$ 为 $g(y) := x_y$（存在唯一性保证了 $g$ 是良定义的映射！）。
   - 验证 $f \circ g = \mathrm{id}_Y$：对任意 $y \in Y$，$(f \circ g)(y) = f(g(y)) = f(x_y) = y = \mathrm{id}_Y(y)$。
   - 验证 $g \circ f = \mathrm{id}_X$：对任意 $x \in X$，令 $y = f(x)$。由 $g$ 的定义，$g(y)$ 是满足 $f(\cdot) = y$ 的唯一元素；而 $x$ 本身满足 $f(x) = y$，由唯一性必有 $g(f(x)) = g(y) = x = \mathrm{id}_X(x)$。故 $g$ 是 $f$ 的双边逆映射。
3. **证唯一性（兼证左逆 = 右逆）**：设 $g$ 是 $f$ 的任意左逆（$g \circ f = \mathrm{id}_X$），$h$ 是 $f$ 的任意右逆（$f \circ h = \mathrm{id}_Y$）。利用复合结合律，两行秒杀：
   $$g = g \circ \mathrm{id}_Y = g \circ (f \circ h) = (g \circ f) \circ h = \mathrm{id}_X \circ h = h$$
   若有两个双边逆 $g_1, g_2$，则 $g_1$ 是左逆、$g_2$ 是右逆，立得 $g_1 = g_2$，唯一性得证！
4. **证（2）复合逆序律**：由定理 2.1（1）（2），双射的复合 $g \circ f$ 仍是双射。下面直接检验 $f^{-1} \circ g^{-1}$ 同时是 $g \circ f$ 的左逆与右逆（利用结合律）：
   $$(f^{-1} \circ g^{-1}) \circ (g \circ f) = f^{-1} \circ (g^{-1} \circ g) \circ f = f^{-1} \circ \mathrm{id}_Y \circ f = f^{-1} \circ f = \mathrm{id}_X$$
   $$(g \circ f) \circ (f^{-1} \circ g^{-1}) = g \circ (f \circ f^{-1}) \circ g^{-1} = g \circ \mathrm{id}_Y \circ g^{-1} = g \circ g^{-1} = \mathrm{id}_Z$$
   由逆映射唯一性，必有 $(g \circ f)^{-1} = f^{-1} \circ g^{-1}$。$\blacksquare$
   *(直觉：早上先穿袜子 $f$ 再穿鞋 $g$，晚上脱的时候必须先脱鞋 $g^{-1}$ 再脱袜子 $f^{-1}$！这条规律未来在矩阵求逆 $(\mathbf{AB})^{-1} = \mathbf{B}^{-1}\mathbf{A}^{-1}$ 中会原封不动重现！)*

---

### 4.2 像集 $f(A)$ 与原像集 $f^{-1}(B)$ 的完整代数法则

**定义 2.5（前像集与原像集，Image & Preimage）**
设 $f : X \to Y$ 是**任意映射（完全不要求单射、满射或可逆！）**，设子集 $A \subseteq X$、$B \subseteq Y$：
- $A$ 在 $f$ 下的**像 / 前像（Forward Image）**定义为 $Y$ 的子集：
  $$f(A) := \{f(x) \mid x \in A\} = \{y \in Y \mid \exists x \in A,\; f(x) = y\}$$
- $B$ 在 $f$ 下的**原像（Preimage / Inverse Image）**定义为 $X$ 的子集：
  $$f^{-1}(B) := \{x \in X \mid f(x) \in B\}$$

> ⚠️ **易错陷阱 2：符号重载辨析——$f^{-1}(B)$ vs $f^{-1}(y)$**
> 历史原因导致数学里用同一个记号 $f^{-1}$ 承担了两种角色：
> - 当括号里是一个**子集 $B \subseteq Y$** 时，$f^{-1}(B)$ 表示**原像集合**（它是 $X$ 的一个子集，对**任意**映射 $f$ 都合法，哪怕 $f$ 是常函数 $f(x) \equiv 0$！此时 $f^{-1}(\{0\}) = X$，$f^{-1}(\{1\}) = \emptyset$）；
> - 当括号里是一个**单个元素 $y \in Y$** 且 $f$ 是**双射**时，$f^{-1}(y)$ 表示逆映射给出的单个元素 $x \in X$（当然有时论文也会偷懒把单点集原像 $f^{-1}(\{y\})$ 简记成 $f^{-1}(y)$，务必结合上下文看它是一个点还是一个集合！）。

下面这两条定理是整个拓扑学、实分析与测度论（第 19 章与第 33 章）的幕后基石，务必逐行看清每一步为什么成立或为什么失效！

**定理 2.3（原像的完美保运算性）**
设 $f : X \to Y$ 是**任意映射**，$B, B_1, B_2 \subseteq Y$，且 $\{B_i\}_{i \in I}$ 为 $Y$ 的任意非空子集指标族，则以下四条等式**无条件恒成立**：
1. **保任意并**：$\displaystyle f^{-1}\!\left(\bigcup_{i \in I} B_i\right) = \bigcup_{i \in I} f^{-1}(B_i)$
2. **保任意交**：$\displaystyle f^{-1}\!\left(\bigcap_{i \in I} B_i\right) = \bigcap_{i \in I} f^{-1}(B_i)$
3. **保补集**：$\displaystyle f^{-1}(Y \setminus B) = X \setminus f^{-1}(B)$（简写为 $f^{-1}(B^c) = \bigl(f^{-1}(B)\bigr)^c$）
4. **保差集**：$\displaystyle f^{-1}(B_1 \setminus B_2) = f^{-1}(B_1) \setminus f^{-1}(B_2)$

**完整无跳步证明**（利用第 01 章的双包含等价链，对任意 $x \in X$ 逐行展开）：
- **证（1）**：
  $$\begin{aligned}
  x \in f^{-1}\!\left(\bigcup_{i \in I} B_i\right)
  &\iff f(x) \in \bigcup_{i \in I} B_i && \text{（原像定义）} \\
  &\iff \exists i \in I,\; f(x) \in B_i && \text{（任意并集定义）} \\
  &\iff \exists i \in I,\; x \in f^{-1}(B_i) && \text{（原像定义）} \\
  &\iff x \in \bigcup_{i \in I} f^{-1}(B_i) && \text{（任意并集定义）}
  \end{aligned}$$
- **证（2）**：
  $$\begin{aligned}
  x \in f^{-1}\!\left(\bigcap_{i \in I} B_i\right)
  &\iff f(x) \in \bigcap_{i \in I} B_i && \text{（原像定义）} \\
  &\iff \forall i \in I,\; f(x) \in B_i && \text{（任意交集定义）} \\
  &\iff \forall i \in I,\; x \in f^{-1}(B_i) && \text{（原像定义）} \\
  &\iff x \in \bigcap_{i \in I} f^{-1}(B_i) && \text{（任意交集定义）}
  \end{aligned}$$
- **证（3）**：
  $$x \in f^{-1}(Y \setminus B) \iff f(x) \in Y \setminus B \iff f(x) \notin B \iff x \notin f^{-1}(B) \iff x \in X \setminus f^{-1}(B)$$
- **证（4）**：由 $B_1 \setminus B_2 = B_1 \cap B_2^c$，直接套用刚刚证完的（2）与（3）：
  $$f^{-1}(B_1 \setminus B_2) = f^{-1}(B_1 \cap B_2^c) = f^{-1}(B_1) \cap f^{-1}(B_2^c) = f^{-1}(B_1) \cap \bigl(f^{-1}(B_2)\bigr)^c = f^{-1}(B_1) \setminus f^{-1}(B_2) \quad \blacksquare$$

**定理 2.4（前像的运算律与往返嵌套关系）**
设 $f : X \to Y$ 是任意映射，$A \subseteq X,\; B \subseteq Y$，$\{A_i\}_{i \in I}$ 为 $X$ 的任意非空子集指标族，则：
1. **保任意并（严格相等）**：$\displaystyle f\!\left(\bigcup_{i \in I} A_i\right) = \bigcup_{i \in I} f(A_i)$；
2. **交集仅单向包含**：$\displaystyle f\!\left(\bigcap_{i \in I} A_i\right) \subseteq \bigcap_{i \in I} f(A_i)$（当 $f$ 为**单射**时，必取等号）；
3. **先去再回会膨胀**：$A \subseteq f^{-1}\bigl(f(A)\bigr)$（对一切 $A \subseteq X$ 取等 $\iff f$ 为**单射**）；
4. **先回再去会收缩**：$f\bigl(f^{-1}(B)\bigr) \subseteq B$（对一切 $B \subseteq Y$ 取等 $\iff f$ 为**满射**）。

**完整无跳步证明**：
- **证（1）**：对任意 $y \in Y$，
  $$\begin{aligned}
  y \in f\!\left(\bigcup_{i \in I} A_i\right)
  &\iff \exists x \in \bigcup_{i \in I} A_i,\; f(x) = y && \text{（前像定义）} \\
  &\iff \exists x \in X,\; \bigl((\exists i \in I,\; x \in A_i) \land f(x) = y\bigr) && \text{（并集定义）} \\
  &\iff \exists i \in I,\; \bigl(\exists x \in A_i,\; f(x) = y\bigr) && \text{（同为存在量词 }\exists\text{，顺序可交换！）} \\
  &\iff \exists i \in I,\; y \in f(A_i) \iff y \in \bigcup_{i \in I} f(A_i) && \text{（前像与并集定义）}
  \end{aligned}$$
- **证（2）**：任取 $y \in f\!\left(\bigcap_{i \in I} A_i\right)$。由前像定义，存在 $x \in \bigcap_{i \in I} A_i$ 使得 $f(x) = y$。因为 $x$ 同时属于每一个 $A_i$（$\forall i \in I,\; x \in A_i$），于是对每个 $i \in I$ 均有 $y = f(x) \in f(A_i)$，即 $y \in \bigcap_{i \in I} f(A_i)$！
  - *为什么反向包含一般不成立？* 看量词本质！右边 $y \in \bigcap_i f(A_i)$ 写开来是 $\forall i \in I,\; \exists x_i \in A_i,\; f(x_i) = y$（不同指标 $i$ 可以用**不同**的 $x_i$ 撞到同一个 $y$！），而左边要求 $\exists x \in X,\; \forall i \in I,\; (x \in A_i \land f(x) = y)$（必须用**同一个** $x$！）。回顾第 01 章核心结论：$\exists\forall$ 推得出 $\forall\exists$，反向绝不成立！
  - *反例*：取 $f : \mathbb{R} \to \mathbb{R},\; f(x) = x^2$，$A_1 = [-2, -0.5],\; A_2 = [0.5, 2]$（见图 1 右图）。此时 $A_1 \cap A_2 = \emptyset \implies f(A_1 \cap A_2) = \emptyset$；但 $f(A_1) = f(A_2) = [0.25, 4] \implies f(A_1) \cap f(A_2) = [0.25, 4] \neq \emptyset$！
  - *若 $f$ 为单射为何取等？* 若 $y \in \bigcap_i f(A_i)$，任取一个 $i_0 \in I$，存在 $x_0 \in A_{i_0}$ 使 $f(x_0) = y$。对任意 $i \in I$，也存在 $x_i \in A_i$ 使 $f(x_i) = y = f(x_0)$；由 **$f$ 单射**立得 $x_i = x_0$，从而 $x_0 \in A_i$ 对所有 $i \in I$ 成立！即 $x_0 \in \bigcap_i A_i$，故 $y = f(x_0) \in f(\bigcap_i A_i)$！
- **证（3）**：任取 $x \in A$，则由前像定义 $f(x) \in f(A)$，再由原像定义即得 $x \in f^{-1}(f(A))$，故 $A \subseteq f^{-1}(f(A))$。
  - *真包含反例*：对 $f(x) = x^2$，$A = [1, 2]$，则 $f(A) = [1, 4]$，拉回原像得 $f^{-1}([1, 4]) = [-2, -1] \cup [1, 2] \supsetneq A$（对称的负支“凭空长出来了”！）。
- **证（4）**：任取 $y \in f(f^{-1}(B))$。由前像定义，存在 $x \in f^{-1}(B)$ 使得 $y = f(x)$；又由原像定义，$x \in f^{-1}(B)$ 意味着 $f(x) \in B$，即 $y \in B$！故 $f(f^{-1}(B)) \subseteq B$。
  - *真包含反例*：对 $f : \mathbb{R} \to \mathbb{R},\; f(x) = x^2$，取 $B = [-4, 4]$。因为实数平方非负，$f^{-1}(B) = [-2, 2]$，再推回去 $f(f^{-1}(B)) = [0, 4] \subsetneq [-4, 4] = B$（落出值域 $f(X)$ 之外的负半截 $[-4, 0)$ 永远被切掉了！——事实上容易验证 $f(f^{-1}(B)) = B \cap f(X)$）。$\blacksquare$

> 💡 **前瞻洞察（纯数学）**：为什么到了第 19 章拓扑学中，连续函数定义成“开集的**原像**是开集”（而不是前像）；到了第 33 章测度论中，随机变量定义成“Borel 集的**原像**是事件”（而不是前像）？正是因为定理 2.3 保证了**原像在任何映射下都完美保持交、并、补结构**，而前像连交集都保不住！

---

### 4.3 实数公理体系与完备性公理

既然我们已经打通了集合与映射的语言，现在来搭建整个微积分与数学分析的舞台——**实数系 $\mathbb{R}$**。

在高中我们觉得实数“就是数轴上的所有点”。但在现代数学里，实数系 $(\mathbb{R}, +, \cdot, \le)$ 被严格刻画为满足以下三组公理的**完备有序域（Complete Ordered Field）**：

1. **域公理（Field Axioms）**：实数集配加法 $+$ 与乘法 $\cdot$ 满足封闭性、结合律、交换律、乘法对加法的分配律，存在加法单位元 $0$、乘法单位元 $1$（$1 \neq 0$），每个 $x$ 有加法逆元 $-x$，每个 $x \neq 0$ 有乘法逆元 $x^{-1}$。
2. **序公理（Order Axioms）**：实数集上的全序关系 $\le$ 与运算相容：
   - **加法保序**：$a \le b \implies a + c \le b + c$（对任意 $c \in \mathbb{R}$）；
   - **正数乘法保序**：$a \le b \land c \ge 0 \implies ac \le bc$（由此立刻推得：$c < 0$ 时乘以 $c$ 必翻转不等号！以及任意实数 $x^2 \ge 0$、$1 = 1^2 > 0$）。
3. **完备性公理（Completeness Axiom）**：这一条才是把实数 $\mathbb{R}$ 和有理数 $\mathbb{Q}$ 彻底拉开代差的灵魂！

等等——有理数 $\mathbb{Q}$ 也完完全全满足上面第 1 组域公理和第 2 组序公理！那 $\mathbb{Q}$ 到底缺了什么？用我们第 01 章刚证完的 $\sqrt{2} \notin \mathbb{Q}$，下面给出最震撼的诊断书！

**定理 2.5（有理数集 $\mathbb{Q}$ 的不完备性）**
考察有理数集合：
$$S_{\mathbb{Q}} := \bigl\{q \in \mathbb{Q} \;\big|\; q > 0 \text{ 且 } q^2 < 2\bigr\}$$
则 $S_{\mathbb{Q}}$ 在 $(\mathbb{Q}, \le)$ 中非空且有上界（例如 $2$ 就是它的有理上界），但 **$S_{\mathbb{Q}}$ 在 $\mathbb{Q}$ 中既没有最大元，也没有最小上界（上确界）**！

**完整无跳步证明（经典的 Rudin 构造法）**：
首先，因 $1 \in \mathbb{Q}$ 且 $1 > 0,\; 1^2 = 1 < 2$，故 $1 \in S_{\mathbb{Q}}$，$S_{\mathbb{Q}}$ 非空；对任意 $q \in S_{\mathbb{Q}}$，若 $q \ge 2$ 则 $q^2 \ge 4 > 2$ 矛盾，故 $q < 2$，即 $2 \in \mathbb{Q}$ 是 $S_{\mathbb{Q}}$ 的上界。

现在我们对任意正有理数 $p \in \mathbb{Q}_{++}$ 构造新的有理数：
$$p' := p - \frac{p^2 - 2}{p + 2} = \frac{p(p + 2) - (p^2 - 2)}{p + 2} = \frac{2p + 2}{p + 2}$$
显见当 $p \in \mathbb{Q}_{++}$ 时，分子 $2p + 2 > 0$、分母 $p + 2 > 0$，故 $p' \in \mathbb{Q}_{++}$！我们来计算 $(p')^2 - 2$：
$$\begin{aligned}
(p')^2 - 2
&= \left(\frac{2p + 2}{p + 2}\right)^2 - 2
= \frac{4(p^2 + 2p + 1) - 2(p^2 + 4p + 4)}{(p + 2)^2} \\
&= \frac{4p^2 + 8p + 4 - 2p^2 - 8p - 8}{(p + 2)^2}
= \frac{2(p^2 - 2)}{(p + 2)^2}
\end{aligned}$$
神奇的事情发生了——**$(p')^2 - 2$ 与 $p^2 - 2$ 永远同号**！由此一举推出两条致命结论：
1. **证明 $S_{\mathbb{Q}}$ 无最大元**：任取 $p \in S_{\mathbb{Q}}$，则 $p > 0$ 且 $p^2 - 2 < 0$。代入构造公式：
   - $p' - p = -\frac{p^2 - 2}{p + 2} = \frac{2 - p^2}{p + 2} > 0 \implies p' > p$；
   - $(p')^2 - 2 = \frac{2(p^2 - 2)}{(p + 2)^2} < 0 \implies (p')^2 < 2$，即 $p' \in S_{\mathbb{Q}}$！
   因此对集合里任意元素 $p$，总能构造出比它**严格更大**的集合内有理数 $p'$，故 $S_{\mathbb{Q}}$ 没有最大元！
2. **证明 $S_{\mathbb{Q}}$ 在 $\mathbb{Q}$ 中没有最小上界**：假设存在 $u \in \mathbb{Q}$ 是 $S_{\mathbb{Q}}$ 在 $\mathbb{Q}$ 中的任意一个上界。因 $1 \in S_{\mathbb{Q}}$，必有 $u \ge 1 > 0$。由第 01 章定理 1.4 知 $\sqrt{2} \notin \mathbb{Q}$，故 $u^2 \neq 2$：
   - $u^2 < 2$ 不可能（否则 $u \in S_{\mathbb{Q}}$，由第 1 步存在 $u' \in S_{\mathbb{Q}}$ 使 $u' > u$，与 $u$ 是上界矛盾！）；
   - 因此必有 $u^2 > 2$！此时对 $u$ 代入**同一个公式** $u' = u - \frac{u^2 - 2}{u + 2} \in \mathbb{Q}_{++}$：
     - 因为 $u^2 - 2 > 0$ 且 $u + 2 > 0$，故 $u' < u$（严格更小！）；
     - 且 $(u')^2 - 2 = \frac{2(u^2 - 2)}{(u + 2)^2} > 0 \implies (u')^2 > 2$。于是对任意 $q \in S_{\mathbb{Q}}$，均有 $q^2 < 2 < (u')^2$，由于 $q > 0, u' > 0$，必有 $q < u'$！
     - 这说明 **$u'$ 也是一个比 $u$ 严格更小的有理上界**！
   因此 $S_{\mathbb{Q}}$ 的有理上界集合中**没有最小元**，即 $S_{\mathbb{Q}}$ 在 $\mathbb{Q}$ 中没有最小上界！$\blacksquare$

几何上看，有理数轴在 $\sqrt{2}$ 的位置硬生生裂开了一个看不见的洞（见图 2 左上）：左侧的 $S_{\mathbb{Q}}$ 无限逼近它却摸不到，右侧的上界集合无限下压它却永远落空！**为了把数轴上所有这样的空洞全部填平，数学家写下了分析学最核心的一条公理：**

**公理 2.1（实数完备性公理 / 上确界公理，Completeness / Least Upper Bound Axiom）**
实数集 $\mathbb{R}$ 的**任意非空且有上界的子集** $S \subseteq \mathbb{R}$，在 $\mathbb{R}$ 中**必存在最小上界**（即上确界 $\sup S \in \mathbb{R}$）。

---

### 4.4 上确界 $\sup$ 与下确界 $\inf$：$\varepsilon$-刻画与运算法则

**定义 2.6（上界、下界、有界集、上确界与下确界）**
设 $S \subseteq \mathbb{R}$ 为非空实数子集：
1. **上界（Upper Bound）**：若存在 $M \in \mathbb{R}$ 使得 $\forall x \in S,\; x \le M$，称 $M$ 为 $S$ 的一个上界，并称 $S$ **有上界（Bounded Above）**。
2. **下界（Lower Bound）**：若存在 $m \in \mathbb{R}$ 使得 $\forall x \in S,\; x \ge m$，称 $m$ 为 $S$ 的一个下界，并称 $S$ **有下界（Bounded Below）**。
3. **有界集（Bounded Set）**：$S$ 同时有上界和下界（等价于 $\exists K > 0,\; \forall x \in S,\; |x| \le K$）。
4. **上确界（Supremum，最小上界）**：实数 $\alpha \in \mathbb{R}$ 称为 $S$ 的上确界，记作 $\alpha = \sup S$，当且仅当同时满足两条：
   - **（S1 上界性）** $\forall x \in S,\; x \le \alpha$（$\alpha$ 是一块合格的天花板）；
   - **（S2 最小性）** 若 $M \in \mathbb{R}$ 是 $S$ 的任意上界（即 $\forall x \in S,\; x \le M$），则必有 $\alpha \le M$（没有任何一块合格天花板能比 $\alpha$ 更低）。
5. **下确界（Infimum，最大下界）**：实数 $\beta \in \mathbb{R}$ 称为 $S$ 的下确界，记作 $\beta = \inf S$，当且仅当同时满足两条：
   - **（I1 下界性）** $\forall x \in S,\; x \ge \beta$（$\beta$ 是一块合格的地板）；
   - **（I2 最大性）** 若 $m \in \mathbb{R}$ 是 $S$ 的任意下界（即 $\forall x \in S,\; x \ge m$），则必有 $\beta \ge m$（没有任何一块合格地板能比 $\beta$ 更高）。

> **唯一性小验证**：若 $\alpha_1, \alpha_2$ 都是 $S$ 的上确界，由（S1）知两者都是上界，再由（S2）互换角色得 $\alpha_1 \le \alpha_2$ 且 $\alpha_2 \le \alpha_1$，由序的反对称性立得 $\alpha_1 = \alpha_2$！因此**上确界与下确界一旦存在必唯一**。
>
> **$\max / \min$ 与 $\sup / \inf$ 的关系**：若 $\sup S \in S$，则 $\sup S$ 就是最大值 $\max S$（反之若最大值存在，则必等于 $\sup S$）；若 $\sup S \notin S$，则 $S$ **无最大值**，但 $\sup S$ 依然稳如泰山！例如对 $S = (0, 1)$，$\max S$ 与 $\min S$ 都不存在，而 $\sup S = 1,\; \inf S = 0$。

**推论 2.1（下确界存在定理——从上确界公理推出）**
任意非空且有下界的子集 $S \subseteq \mathbb{R}$，在 $\mathbb{R}$ 中必存在下确界 $\inf S \in \mathbb{R}$，且满足 $\inf S = -\sup(-S)$，其中 $-S := \{-x \mid x \in S\}$。

**完整无跳步证明**：
1. 设 $S$ 非空且有下界 $m \in \mathbb{R}$（即 $\forall x \in S,\; x \ge m$）。
2. 考察对称集合 $-S = \{-x \mid x \in S\}$。因为 $S$ 非空，$-S$ 也非空；对任意 $y \in -S$，可写作 $y = -x$（$x \in S$），由 $x \ge m$ 两边乘以 $-1$ 翻转不等号得 $-x \le -m$，即 $y \le -m$。这说明 $-S$ 有上界 $-m$！
3. 由完备性公理 2.1，$-S$ 必有上确界，记作 $\alpha := \sup(-S) \in \mathbb{R}$。下面证 $\beta := -\alpha$ 就是 $\inf S$：
   - **验（I1）**：对任意 $x \in S$，有 $-x \in -S$，故 $-x \le \alpha$，两边乘 $-1$ 得 $x \ge -\alpha = \beta$。故 $\beta$ 是 $S$ 的下界。
   - **验（I2）**：设 $m'$ 是 $S$ 的任意下界（$\forall x \in S,\; x \ge m'$）。同第 2 步，$-m'$ 是 $-S$ 的上界。由 $\alpha = \sup(-S)$ 的最小性得 $\alpha \le -m'$，两边乘 $-1$ 得 $m' \le -\alpha = \beta$。故 $\beta$ 是 $S$ 的最大下界，即 $\inf S = -\sup(-S)$。$\blacksquare$

下面这条定理是**全分析学做 $\sup/\inf$ 证明的第一神兵**——几乎每十篇理论论文就能见到一次它的身影！

**定理 2.6（上/下确界的 $\varepsilon$-刻画定理）**
设 $S \subseteq \mathbb{R}$ 非空：
1. 实数 $\alpha = \sup S$ $\iff$ 同时满足：
   - **（a）** $\forall x \in S,\; x \le \alpha$；
   - **（b）** $\forall \varepsilon > 0,\; \exists x \in S,\; x > \alpha - \varepsilon$（天花板往下压任意一点点 $\varepsilon > 0$，必有集合内的元素戳破它！见图 2 左下）。
2. 实数 $\beta = \inf S$ $\iff$ 同时满足：
   - **（a'）** $\forall x \in S,\; x \ge \beta$；
   - **（b'）** $\forall \varepsilon > 0,\; \exists x \in S,\; x < \beta + \varepsilon$（地板往上抬任意一点点 $\varepsilon > 0$，必有集合内的元素掉在它下面！）。

**完整无跳步证明（以（1）为例，（2）同理）**：
- 条件（a）与定义 2.6 中的（S1）完全相同，只需证在（a）成立的前提下，**（S2）$\iff$（b）**。
- **（S2 $\implies$ b）**：设 $\alpha = \sup S$，任给 $\varepsilon > 0$。令 $M := \alpha - \varepsilon$。因为 $\varepsilon > 0$，显然 $M < \alpha$。
  - 若 $M$ 是 $S$ 的上界，由（S2）必有 $\alpha \le M$，与 $M < \alpha$ 矛盾！
  - 因此 $M = \alpha - \varepsilon$ **不是** $S$ 的上界。把“$M$ 是上界”（$\forall x \in S,\; x \le M$）按第 01 章量词否定法则取反，立刻得：$\exists x \in S,\; x > M = \alpha - \varepsilon$！
- **（b $\implies$ S2）**：假设（b）成立，用反证法证（S2）。设 $M$ 是 $S$ 的一个上界，假设（S2）不成立，即 $M < \alpha$。
  - 令 $\varepsilon := \alpha - M$，则 $\varepsilon > 0$。
  - 对这个正数 $\varepsilon$ 应用条件（b），存在 $x_0 \in S$ 使得 $x_0 > \alpha - \varepsilon = \alpha - (\alpha - M) = M$。
  - 这与“$M$ 是 $S$ 的上界（$\forall x \in S,\; x \le M$）”直接矛盾！故必有 $\alpha \le M$，即（S2）成立。$\blacksquare$

> **广义实数轴 $\overline{\mathbb{R}} := \mathbb{R} \cup \{-\infty, +\infty\}$ 与空集的精妙约定**：
> 为了让**任何**子集 $S \subseteq \mathbb{R}$（哪怕无界甚至为空集！）都总能无障碍地写 $\sup S$ 和 $\inf S$，现代分析学在实数轴两端添上两个理想端点 $-\infty, +\infty$（满足 $\forall x \in \mathbb{R},\; -\infty < x < +\infty$），并规定：
> - 若 $S$ 非空且无上界，记 $\sup S := +\infty$；若 $S$ 非空且无下界，记 $\inf S := -\infty$；
> - **若 $S = \emptyset$（空集），约定 $\sup \emptyset := -\infty$，且 $\inf \emptyset := +\infty$！**
>
> *为什么空集的 $\sup$ 竟然比 $\inf$ 还小？千万别死背，用第 01 章的**空真性**一秒悟透！*
> 问：哪些实数 $M$ 满足“$\forall x \in \emptyset,\; x \le M$”？答案是**所有实数（甚至 $-\infty$）都空真地满足**！既然全体 $\overline{\mathbb{R}}$ 都是 $\emptyset$ 的上界，那么所有上界中最小的那个自然就是 $-\infty$！同理，全体 $\overline{\mathbb{R}}$ 都是 $\emptyset$ 的下界，最大的下界就是 $+\infty$！更重要的是，这个约定完美保住了单调性：$A \subseteq B \implies \sup A \le \sup B$（当 $A = \emptyset$ 时，$-\infty \le \sup B$ 永远成立！）与 $\inf A \ge \inf B$（$+\infty \ge \inf B$ 永远成立！）。

**定理 2.7（$\sup$ 与 $\inf$ 的六大核心运算法则）**
设 $A, B \subseteq \mathbb{R}$ 为非空有界实数集，$c \in \mathbb{R}$，定义 $A + c := \{a + c \mid a \in A\}$，$\lambda A := \{\lambda a \mid a \in A\}$，集合和（Minkowski 和）$A + B := \{a + b \mid a \in A,\; b \in B\}$；另设 $f, g : D \to \mathbb{R}$ 与 $h : X \times Y \to \mathbb{R}$ 为有界函数。则：
1. **单调性**：若 $A \subseteq B$，则 $\sup A \le \sup B$，且 $\inf A \ge \inf B$（集合越大，天花板越高、地板越低）。
2. **平移与正缩放**：$\sup(A + c) = \sup A + c$，$\inf(A + c) = \inf A + c$；对 $\lambda \ge 0$，$\sup(\lambda A) = \lambda \sup A$，$\inf(\lambda A) = \lambda \inf A$。
3. **负号翻转律**：对 $\lambda < 0$，**$\sup$ 与 $\inf$ 互换**：
   $$\sup(\lambda A) = \lambda \inf A, \qquad \inf(\lambda A) = \lambda \sup A$$
   特别地（$\lambda = -1$）：$\sup(-A) = -\inf A$，$\inf(-A) = -\sup A$。
4. **独立集合和精确可加律**：
   $$\sup(A + B) = \sup A + \sup B, \qquad \inf(A + B) = \inf A + \inf B$$
5. **同变量函数和的次可加性（注意是不等号！）**：
   $$\sup_{x \in D}\bigl(f(x) + g(x)\bigr) \;\le\; \sup_{x \in D} f(x) + \sup_{x \in D} g(x), \qquad \inf_{x \in D}\bigl(f(x) + g(x)\bigr) \;\ge\; \inf_{x \in D} f(x) + \inf_{x \in D} g(x)$$
6. **极小极大不等式（Max-Min Inequality）**：
   $$\sup_{x \in X} \inf_{y \in Y} h(x, y) \;\le\; \inf_{y \in Y} \sup_{x \in X} h(x, y)$$

**关键法则的完整无跳步证明**：
- **证（1）单调性**：因 $A \subseteq B$，对任意 $x \in A$ 必有 $x \in B$，故 $x \le \sup B$。这说明 $\sup B$ 是 $A$ 的一个上界。由 $\sup A$ 是 $A$ 的**最小**上界，得 $\sup A \le \sup B$。（同理 $\inf B$ 是 $A$ 的下界，故 $\inf A \ge \inf B$。）
- **证（4）集合和精确可加律 $\sup(A + B) = \sup A + \sup B$**：
  令 $\alpha = \sup A,\; \beta = \sup B$，用定理 2.6 的 $\varepsilon$-刻画证 $\sup(A+B) = \alpha + \beta$：
  1. **验（a）上界性**：任取 $z \in A + B$，则存在 $a \in A, b \in B$ 使 $z = a + b$。因 $a \le \alpha$ 且 $b \le \beta$，两式相加得 $z = a + b \le \alpha + \beta$。故 $\alpha + \beta$ 是 $A + B$ 的上界。
  2. **验（b）$\varepsilon$-逼近性**：任给 $\varepsilon > 0$，将预算对半分给 $\frac{\varepsilon}{2} > 0$！
     - 对 $A$ 应用定理 2.6，存在 $a_0 \in A$ 使得 $a_0 > \alpha - \frac{\varepsilon}{2}$；
     - 对 $B$ 应用定理 2.6，存在 $b_0 \in B$ 使得 $b_0 > \beta - \frac{\varepsilon}{2}$；
     - 两式相加，令 $z_0 := a_0 + b_0 \in A + B$，立得 $z_0 > (\alpha - \frac{\varepsilon}{2}) + (\beta - \frac{\varepsilon}{2}) = (\alpha + \beta) - \varepsilon$！
  由定理 2.6，得 $\sup(A + B) = \alpha + \beta = \sup A + \sup B$！（$\inf$ 版本由负号翻转律立得：$\inf(A+B) = -\sup(-(A+B)) = -\sup((-A)+(-B)) = -(\sup(-A)+\sup(-B)) = \inf A + \inf B$。）
- **证（5）函数和次可加性**：
  定义点态集合 $C := \{f(x) + g(x) \mid x \in D\}$，显然它是独立集合和 $f(D) + g(D) = \{f(x_1) + g(x_2) \mid x_1, x_2 \in D\}$ 的子集（$C \subseteq f(D) + g(D)$，因为 $C$ 强迫 $x_1 = x_2$！）。直接联合（1）与（4），一步秒杀：
  $$\sup_{x \in D}\bigl(f(x) + g(x)\bigr) = \sup C \le \sup\bigl(f(D) + g(D)\bigr) = \sup f(D) + \sup g(D) = \sup_{x \in D} f(x) + \sup_{x \in D} g(x)$$
  - *严格不等反例*：取 $D = [0, 1]$，$f(x) = x,\; g(x) = -x$。则 $f(x) + g(x) \equiv 0$，左边 $\sup(f+g) = 0$；而右边 $\sup f + \sup g = 1 + 0 = 1$，$0 < 1$！
- **证（6）极小极大不等式（4 行零跳步经典神证）**：
  1. 固定任意 $x_0 \in X$ 和任意 $y_0 \in Y$，由下确界与上确界定义直接有：
     $$\inf_{y \in Y} h(x_0, y) \;\le\; h(x_0, y_0) \;\le\; \sup_{x \in X} h(x, y_0)$$
  2. 注意最左侧 $\inf_{y \in Y} h(x_0, y)$ 不含变量 $y_0$，最右侧 $\sup_{x \in X} h(x, y_0)$ 不含变量 $x_0$！
  3. 先固定 $x_0$，对所有 $y_0 \in Y$ 都有 $\inf_{y \in Y} h(x_0, y) \le \sup_{x \in X} h(x, y_0)$，说明左侧是集合 $\{\sup_{x \in X} h(x, y_0) \mid y_0 \in Y\}$ 的一个**下界**；由最大下界定义，必有：
     $$\inf_{y \in Y} h(x_0, y) \;\le\; \inf_{y_0 \in Y} \sup_{x \in X} h(x, y_0)$$
  4. 上式对**所有** $x_0 \in X$ 成立，说明右侧是集合 $\{\inf_{y \in Y} h(x_0, y) \mid x_0 \in X\}$ 的一个**上界**；由最小上界定义，必有：
     $$\sup_{x_0 \in X} \inf_{y \in Y} h(x_0, y) \;\le\; \inf_{y_0 \in Y} \sup_{x \in X} h(x, y_0) \quad \blacksquare$$

> **与第 01 章量词顺序的震撼共鸣**：
> 极小极大不等式本质上是第 01 章“先定后选 vs 先选后定”（$\exists x\,\forall y \implies \forall y\,\exists x$）的**定量版本**！
> - 左边 $\sup_x \inf_y h(x, y)$：你先亮出底牌 $x$，对手看穿你的 $x$ 后再挑最恶毒的 $y$ 把你压到最低（后手占优）；
> - 右边 $\inf_y \sup_x h(x, y)$：对手先亮出底牌 $y$，你看完 $y$ 后再挑最爽的 $x$ 冲到最高（你后手占优）！
> - **严格不等反例**：取 $X = Y = \{1, 2\}$，$h$ 由 $2 \times 2$ 单位矩阵 $\begin{pmatrix} 1 & 0 \\ 0 & 1 \end{pmatrix}$ 给出：每行最小值都是 $0 \implies \max_i \min_j = 0$；每列最大值都是 $1 \implies \min_j \max_i = 1$，$0 < 1$！
> - **取等例子（鞍点）**：$h(x, y) = x^2 - y^2$（$x, y \in [-1, 1]$）：$\sup_x \inf_y (x^2 - y^2) = \sup_x (x^2 - 1) = 0$，而 $\inf_y \sup_x (x^2 - y^2) = \inf_y (1 - y^2) = 0$，两侧在原点 $(0, 0)$ 精准取等！

---

### 4.5 实数完备性的三大经典推论（封堵第 01 章缺口！）

现在，我们用完备性公理 2.1 一口气严格证明分析学的三块基石——**绝无任何循环论证，绝无任何跳步**！

**定理 2.8（阿基米德性质，Archimedean Property）**
1. 自然数集 $\mathbb{N}$ 在 $\mathbb{R}$ 中**没有上界**：$\forall x \in \mathbb{R},\; \exists n \in \mathbb{N},\; n > x$；
2. 对任意正实数 $x > 0$ 与任意实数 $y \in \mathbb{R}$，存在正整数 $n \in \mathbb{Z}_+$ 使得 $nx > y$（“再小的水滴 $x$，滴足够多次 $n$ 总能漫过任何高墙 $y$！”）；
3. 对任意正实数 $\varepsilon > 0$，存在正整数 $n \in \mathbb{Z}_+$ 使得 $0 < \frac{1}{n} < \varepsilon$。

**完整无跳步证明**：
1. **证（1）（反证法）**：假设 $\mathbb{N}$ 在 $\mathbb{R}$ 中有上界。
   - 因为 $0 \in \mathbb{N}$，$\mathbb{N}$ 非空且有上界。由**实数完备性公理 2.1**，$\mathbb{N}$ 必存在上确界 $\alpha := \sup \mathbb{N} \in \mathbb{R}$。
   - 取 $\varepsilon = 1 > 0$，由定理 2.6（$\sup$ 的 $\varepsilon$-刻画），必存在某个自然数 $m \in \mathbb{N}$ 使得 $m > \alpha - 1$。
   - 不等式两边同时加 $1$，得 $m + 1 > \alpha$。
   - 然而 $m \in \mathbb{N} \implies m + 1 \in \mathbb{N}$，这就找到了一个比上确界 $\alpha$ 严格更大的自然数，与 $\alpha$ 是 $\mathbb{N}$ 的上界直接矛盾！
   - 故 $\mathbb{N}$ 无上界，即对任意 $x \in \mathbb{R}$，必存在 $n \in \mathbb{N}$ 使 $n > x$。
2. **证（2）**：给定 $x > 0$ 与 $y \in \mathbb{R}$，令 $z := \max\!\left\{\frac{y}{x},\; 0\right\} \in \mathbb{R}$。由（1），存在 $n \in \mathbb{N}$ 使得 $n > z \ge 0$，故 $n \ge 1$（即 $n \in \mathbb{Z}_+$）且 $n > \frac{y}{x}$；两边同乘正数 $x$，立得 $nx > y$！
3. **证（3）**：在（2）中取 $x = \varepsilon > 0,\; y = 1$，存在 $n \in \mathbb{Z}_+$ 使得 $n\varepsilon > 1$；两边同除正数 $n$，立得 $0 < \frac{1}{n} < \varepsilon$！$\blacksquare$

> 🎉 **跨章闭环**：回想我们在 [第 01 章 §4.4](./ch01_logic_proofs_sets.md) 证明 $\bigcap_{n=1}^\infty (0, \frac{1}{n}) = \emptyset$ 时，曾暂时借用了“对任意 $x > 0$ 存在正整数 $N$ 使 $\frac{1}{N} < x$”。刚才的定理 2.8（3）已经把它从实数完备性公理严丝合缝地证了出来——至此，第 01 章留下的唯一前置缺口彻底闭合！

**定理 2.9（有理数与无理数在实数中的稠密性，Density）**
对任意两个不等实数 $a < b$：
1. 必存在有理数 $q \in \mathbb{Q}$ 使得 $a < q < b$；
2. 必存在无理数 $r \in \mathbb{R} \setminus \mathbb{Q}$ 使得 $a < r < b$。

**完整无跳步证明**：
1. **证（1）（有理数稠密）**：因为 $a < b$，有 $b - a > 0$。
   - **第一步（找足够细的刻度 $1/n$）**：对正实数 $\varepsilon = b - a > 0$ 应用阿基米德性质定理 2.8（3），存在正整数 $n \in \mathbb{Z}_+$ 使得 $\frac{1}{n} < b - a$，即 $nb - na > 1$（把区间 $[a, b]$ 放大 $n$ 倍，宽度严格超过 $1$，里面必能兜住一个整数！）。
   - **第二步（严格找到整数 $m \in (na, nb)$）**：由阿基米德性质（1），存在正整数 $k_1 > na$ 与 $k_2 > -na$（即 $-k_2 < na$）。考察非空整数子集 $T := \{k \in \mathbb{Z} \mid k > na\}$（因 $k_1 \in T$ 非空，且所有元素严格大于下界 $-k_2$，平移 $k + k_2$ 落入 $\mathbb{N}$）。由第 01 章良序原理，$T$ 存在**最小整数** $m := \min T$。
   - **第三步（验证 $na < m < nb$）**：
     - 因为 $m \in T$，直接有 $m > na$；
     - 因为 $m$ 是 $T$ 中最小元，故 $m - 1 \notin T$，即 $m - 1 \le na \implies m \le na + 1$；
     - 结合第一步的 $na + 1 < nb$，传递得 $na < m \le na + 1 < nb$！
   - **第四步（缩回原尺度）**：将 $na < m < nb$ 两边同除以正整数 $n$，记 $q := \frac{m}{n} \in \mathbb{Q}$，立得 $a < q < b$！
2. **证（2）（无理数稠密）**：先在下面定理 2.10 中证得 $\sqrt{2} \in \mathbb{R}$ 且第 01 章已证 $\sqrt{2} \notin \mathbb{Q}$。对实数 $\frac{a}{\sqrt{2}} < \frac{b}{\sqrt{2}}$ 应用刚证完的（1），存在有理数 $q \in \mathbb{Q}$ 使得 $\frac{a}{\sqrt{2}} < q < \frac{b}{\sqrt{2}}$。
   - 若 $q = 0$，则 $0 \in (\frac{a}{\sqrt{2}}, \frac{b}{\sqrt{2}})$，只需再对开区间 $(0, \frac{b}{\sqrt{2}})$ 应用一次（1），即可保证找到**非零**有理数 $q_0 \neq 0$ 满足 $\frac{a}{\sqrt{2}} < q_0 < \frac{b}{\sqrt{2}}$。
   - 令 $r := q_0 \sqrt{2}$。两边同乘正数 $\sqrt{2}$ 得 $a < r < b$。
   - 用反证法验证 $r \notin \mathbb{Q}$：若 $r \in \mathbb{Q}$，因 $q_0 \in \mathbb{Q} \setminus \{0\}$，则 $\sqrt{2} = \frac{r}{q_0} \in \mathbb{Q}$（有理数对非零除法封闭），与 $\sqrt{2} \notin \mathbb{Q}$ 矛盾！故 $r$ 是落入 $(a, b)$ 的无理数。$\blacksquare$

**定理 2.10（$\sqrt{2}$ 在 $\mathbb{R}$ 中的存在唯一性）**
存在唯一的正实数 $s \in \mathbb{R}_{++}$ 使得 $s^2 = 2$（即 $\sqrt{2} \in \mathbb{R}$ 严格存在）。

**完整无跳步证明**：
1. **构造集合并调用完备性**：定义实数集 $S := \{x \in \mathbb{R} \mid x \ge 0 \text{ 且 } x^2 < 2\}$。
   - $1 \in S$（因 $1 \ge 0, 1^2 = 1 < 2$），故 $S$ 非空；
   - 对任意 $x \in S$，必有 $x < 2$（若 $x \ge 2$ 则 $x^2 \ge 4 > 2$ 矛盾），故 $2$ 是 $S$ 的上界。
   - 由**实数完备性公理 2.1**，$S$ 存在上确界，记作 $s := \sup S \in \mathbb{R}$。因 $1 \in S$，故 $s \ge 1 > 0$。
2. **三分律逐一排除 $s^2 < 2$ 与 $s^2 > 2$**：
   - **排除 $s^2 < 2$**：假设 $s^2 < 2$。精心选取正数：
     $$\varepsilon := \min\!\left\{1,\; \frac{2 - s^2}{2s + 2}\right\} > 0$$
     因为 $0 < \varepsilon \le 1$，有 $\varepsilon^2 \le \varepsilon$，于是计算 $(s + \varepsilon)^2$：
     $$\begin{aligned}
     (s + \varepsilon)^2
     &= s^2 + 2s\varepsilon + \varepsilon^2 \\
     &\le s^2 + 2s\varepsilon + \varepsilon = s^2 + (2s + 1)\varepsilon && \text{（利用 } \varepsilon^2 \le \varepsilon\text{）} \\
     &< s^2 + (2s + 2)\varepsilon && \text{（利用 } \varepsilon > 0\text{）} \\
     &\le s^2 + (2s + 2)\cdot \frac{2 - s^2}{2s + 2} = s^2 + (2 - s^2) = 2 && \text{（利用 } \varepsilon \le \frac{2-s^2}{2s+2}\text{）}
     \end{aligned}$$
     同时 $s + \varepsilon > s > 0$，故 $s + \varepsilon \in S$！但这找到了比上确界 $s$ 严格更大的集合元素，矛盾！
   - **排除 $s^2 > 2$**：假设 $s^2 > 2$。精心选取正数：
     $$\varepsilon := \frac{s^2 - 2}{2s} > 0$$
     先验证 $s - \varepsilon > 0$：$s - \varepsilon = s - \frac{s^2 - 2}{2s} = \frac{s^2 + 2}{2s} > 0$。再计算 $(s - \varepsilon)^2$：
     $$(s - \varepsilon)^2 = s^2 - 2s\varepsilon + \varepsilon^2 = s^2 - (s^2 - 2) + \varepsilon^2 = 2 + \varepsilon^2 > 2$$
     于是对任意 $x \in S$，均有 $x^2 < 2 < (s - \varepsilon)^2$。因 $x \ge 0$ 且 $s - \varepsilon > 0$，必有 $x < s - \varepsilon$（若 $x \ge s - \varepsilon > 0$，平方得 $x^2 \ge (s-\varepsilon)^2$ 矛盾）。这表明 $s - \varepsilon$ 是 $S$ 的一个上界，且严格小于 $s$，与 $s = \sup S$ 的最小性矛盾！
3. **结论与唯一性**：综上只能有 $s^2 = 2$。若另有一正实数 $t > 0$ 满足 $t^2 = 2$，则 $s^2 - t^2 = (s - t)(s + t) = 0$；因 $s + t > 0$，必有 $s = t$。存在性与唯一性全部得证！$\blacksquare$

> *回头品味一下*：为什么第 4.3 节在 $\mathbb{Q}$ 上走不通的证明，到了 $\mathbb{R}$ 上却严丝合缝走通了？全靠第 1 步那一句“由实数完备性公理，$s = \sup S$ 存在”！在 $\mathbb{Q}$ 中 $s$ 压根不存在，所以连反证的锚点都立不住！

---

### 4.6 数列的上极限 $\limsup$ 与下极限 $\liminf$

很多教材把 $\limsup$ 和 $\liminf$ 放到数列极限之后才讲，导致初学者误以为“必须先懂 $\varepsilon$-$N$ 极限才能定义它们”。其实恰恰相反——**只用刚学完的 $\sup$ 和 $\inf$，就可以 100% 严格定义 $\limsup$ 与 $\liminf$，而且它们对任何实数列永远存在**！

**定义 2.7（实数列、尾部确界包络、上极限与下极限）**
一个**实数列（Real Sequence）**本质上是一个定义域为正整数集的映射 $a : \mathbb{Z}_+ \to \mathbb{R}$，把像 $a(n)$ 简记作 $a_n$，整个数列记作 $\{a_n\}_{n=1}^{\infty}$ 或 $(a_n)$。

对任意给定的项号 $n \ge 1$，把前 $n-1$ 项全部扔掉，只看从第 $n$ 项起的**尾部集合** $T_n := \{a_k \mid k \ge n\}$，在广义实数轴 $\overline{\mathbb{R}}$ 上定义：
- **尾部上确界（上包络）**：$u_n := \sup T_n = \sup_{k \ge n} a_k \in \overline{\mathbb{R}}$；
- **尾部下确界（下包络）**：$v_n := \inf T_n = \inf_{k \ge n} a_k \in \overline{\mathbb{R}}$。

注意随着 $n$ 增大，尾部集合一层层嵌套缩小：$T_1 \supseteq T_2 \supseteq T_3 \supseteq \cdots$。由定理 2.7（1）的单调性，立刻自动获得两条**天然单调的包络序列**：
$$u_1 \ge u_2 \ge u_3 \ge \cdots \quad \text{（上天花板单调不增）}, \qquad v_1 \le v_2 \le v_3 \le \cdots \quad \text{（下地板单调不减）}$$

据此，严格定义数列的**上极限（Limit Superior）**与**下极限（Limit Inferior）**为：
$$\limsup_{n\to\infty} a_n := \inf_{n \ge 1} u_n = \inf_{n \ge 1}\!\left(\sup_{k \ge n} a_k\right), \qquad \liminf_{n\to\infty} a_n := \sup_{n \ge 1} v_n = \sup_{n \ge 1}\!\left(\inf_{k \ge n} a_k\right)$$

**长公式符号解剖表**：

| 符号组件 | 读法 / 名称 | 直观含义 |
| :--- | :--- | :--- |
| $\sup_{k \ge n} a_k$（即 $u_n$） | 第 $n$ 步的尾部上确界 | 丢掉前 $n-1$ 项后，余下无穷多项的天花板高度 |
| $\inf_{n \ge 1} u_n$ | 上包络的下确界（即 $\limsup$） | 天花板随 $n$ 增大一路下降，最终沉降到的最低高度 |
| $\inf_{k \ge n} a_k$（即 $v_n$） | 第 $n$ 步的尾部下确界 | 丢掉前 $n-1$ 项后，余下无穷多项的地板高度 |
| $\sup_{n \ge 1} v_n$ | 下包络的上确界（即 $\liminf$） | 地板随 $n$ 增大一路抬升，最终托举到的最高高度 |

> 💡 **论文符号对照**：
> 经典分析教材和很多数学论文也会把 $\limsup_{n\to\infty} a_n$ 简写为 **$\varlimsup_{n\to\infty} a_n$**（顶部加横线），把 $\liminf_{n\to\infty} a_n$ 简写为 **$\varliminf_{n\to\infty} a_n$**（底部加横线），两者 100% 等价！

**定理 2.11（四界基本排序定理）**
对任意实数列 $\{a_n\}_{n=1}^\infty$（在 $\overline{\mathbb{R}}$ 中），恒有：
$$\inf_{k \ge 1} a_k \;\le\; \liminf_{n\to\infty} a_n \;\le\; \limsup_{n\to\infty} a_n \;\le\; \sup_{k \ge 1} a_k$$

**完整无跳步证明**：
1. **左端不等式**：$\inf_{k \ge 1} a_k$ 恰好就是 $v_1$。因为 $\liminf a_n = \sup_{n \ge 1} v_n$ 是所有 $v_n$ 的上界，特别地对 $n=1$ 有 $v_1 \le \sup_{n \ge 1} v_n = \liminf a_n$。
2. **右端不等式**：$\sup_{k \ge 1} a_k$ 恰好就是 $u_1$。因为 $\limsup a_n = \inf_{n \ge 1} u_n$ 是所有 $u_n$ 的下界，特别地对 $n=1$ 有 $\limsup a_n = \inf_{n \ge 1} u_n \le u_1$。
3. **中间最核心的不等式（$\liminf a_n \le \limsup a_n$）**：
   - 任取两个正整数 $m \ge 1$ 与 $n \ge 1$，令 $K := \max\{m, n\}$。
   - 因为 $K \ge m$，故项 $a_K$ 属于尾部 $T_m$，于是 $v_m = \inf_{k \ge m} a_k \le a_K$；
   - 又因为 $K \ge n$，故项 $a_K$ 同时属于尾部 $T_n$，于是 $a_K \le \sup_{k \ge n} a_k = u_n$；
   - 传递得：**对任意 $m, n \ge 1$，恒有 $v_m \le u_n$！**
   - 先固定 $n$：上式对所有 $m \ge 1$ 成立，说明 $u_n$ 是集合 $\{v_m\}_{m \ge 1}$ 的上界，故 $\liminf a_n = \sup_{m \ge 1} v_m \le u_n$；
   - 上式又对所有 $n \ge 1$ 成立，说明 $\liminf a_n$ 是集合 $\{u_n\}_{n \ge 1}$ 的下界，故 $\liminf a_n \le \inf_{n \ge 1} u_n = \limsup a_n$！$\blacksquare$

下面这条刻画定理是读论文证明收敛性、处理渐近上界时的**核心工具**——看懂它，你看到论文里写 $\limsup_{n\to\infty} a_n \le L$ 就能一秒翻译成“对任意 $\varepsilon > 0$，从某一步 $N$ 以后统统满足 $a_n < L + \varepsilon$”！

**定理 2.12（$\limsup$ 与 $\liminf$ 的 $\varepsilon$-特征刻画）**
设 $\{a_n\}$ 是有界实数列，$L \in \mathbb{R}$。则 $L = \limsup_{n\to\infty} a_n$ **当且仅当**对任意 $\varepsilon > 0$，同时满足以下两条性质：
- **（P1 最终压制性）** 存在 $N \in \mathbb{Z}_+$，使得对**所有** $n \ge N$，均有 $a_n < L + \varepsilon$（即仅有**有限多项**满足 $a_n \ge L + \varepsilon$）；
- **（P2 无穷次逼近性）** 对任意 $M \in \mathbb{Z}_+$，存在 $n \ge M$ 使得 $a_n > L - \varepsilon$（即有**无穷多项**满足 $a_n > L - \varepsilon$）。

*（对称地，$\ell = \liminf_{n\to\infty} a_n$ 当且仅当对任意 $\varepsilon > 0$：① 仅有限多项满足 $a_n \le \ell - \varepsilon$；② 有无穷多项满足 $a_n < \ell + \varepsilon$。）*

**完整无跳步证明**：
- **（$\implies$ 方向）** 设 $L = \limsup_{n\to\infty} a_n = \inf_{n \ge 1} u_n$，任给 $\varepsilon > 0$：
  1. **证（P1）**：对 $L = \inf_{n \ge 1} u_n$ 应用下确界的 $\varepsilon$-刻画（定理 2.6（2）），必存在某个项号 $N \in \mathbb{Z}_+$ 使得 $u_N < L + \varepsilon$。
     - 又因为 $u_N = \sup_{k \ge N} a_k$ 是所有 $k \ge N$ 的 $a_k$ 的上界，故对**一切** $n \ge N$ 均有 $a_n \le u_N < L + \varepsilon$！（P1）得证！
  2. **证（P2）**：任给 $M \in \mathbb{Z}_+$。因 $L = \inf_{n \ge 1} u_n$ 是所有 $u_n$ 的下界，特别地有 $L \le u_M = \sup_{k \ge M} a_k$。
     - 于是 $u_M - \varepsilon \ge L - \varepsilon$。对 $u_M = \sup_{k \ge M} a_k$ 应用上确界的 $\varepsilon$-刻画（定理 2.6（1）），存在某个下标 $n \ge M$ 使得 $a_n > u_M - \varepsilon \ge L - \varepsilon$！（P2）得证！
- **（$\Longleftarrow$ 方向）** 设 $L \in \mathbb{R}$ 对任意 $\varepsilon > 0$ 同时满足（P1）与（P2），记 $U := \limsup_{n\to\infty} a_n = \inf_{n \ge 1} u_n$，只需证对任意 $\varepsilon > 0$ 都有 $U \le L + \varepsilon$ 且 $U \ge L - \varepsilon$：
  1. 任给 $\varepsilon > 0$，先对正数 $\frac{\varepsilon}{2}$ 用（P1）：存在 $N$ 使对所有 $k \ge N$ 均有 $a_k < L + \frac{\varepsilon}{2}$。这说明 $L + \frac{\varepsilon}{2}$ 是尾部 $T_N$ 的上界，从而 $u_N = \sup_{k \ge N} a_k \le L + \frac{\varepsilon}{2}$。又因 $U = \inf_{n \ge 1} u_n \le u_N$，故 $U \le L + \frac{\varepsilon}{2} < L + \varepsilon$。
  2. 对正数 $\varepsilon$ 用（P2）：对任意 $M \ge 1$，存在 $n \ge M$ 使 $a_n > L - \varepsilon$，于是 $u_M = \sup_{k \ge M} a_k \ge a_n > L - \varepsilon$。上式对**所有** $M \ge 1$ 成立，说明 $L - \varepsilon$ 是 $\{u_M\}_{M \ge 1}$ 的下界，故 $U = \inf_{M \ge 1} u_M \ge L - \varepsilon$。
  3. 综合两步：对任意 $\varepsilon > 0$，均有 $|U - L| \le \varepsilon$！这强迫 $U = L$（反证：若 $U \neq L$，取 $\varepsilon = \frac{|U - L|}{2} > 0$，立得 $|U - L| \le \frac{|U - L|}{2}$，矛盾！）。$\blacksquare$

> 💡 **提前剧透（衔接第 05 章）**：仔细看上面定理 2.12！如果 $\liminf_{n\to\infty} a_n = \limsup_{n\to\infty} a_n = L \in \mathbb{R}$，那么对任意 $\varepsilon > 0$，从某一步 $N_1$ 以后全部 $a_n < L + \varepsilon$，从某一步 $N_2$ 以后全部 $a_n > L - \varepsilon$，取 $N = \max\{N_1, N_2\}$，就有 $\forall n \ge N,\; |a_n - L| < \varepsilon$——**这恰恰就是第 05 章数列收敛 $\lim_{n\to\infty} a_n = L$ 的 $\varepsilon$-$N$ 定义**！所以**数列收敛 $\iff$ 长期天花板与长期地板严丝合缝地撞在同一个有限实数上**！

**定理 2.13（$\limsup / \liminf$ 的对称性与次可加性）**
设 $\{a_n\}, \{b_n\}$ 为有界实数列，则：
1. **负号翻转**：$\limsup_{n\to\infty}(-a_n) = -\liminf_{n\to\infty} a_n$，$\liminf_{n\to\infty}(-a_n) = -\limsup_{n\to\infty} a_n$；
2. **次可加性与超可加性**：
   $$\liminf_{n\to\infty} a_n + \liminf_{n\to\infty} b_n \;\le\; \liminf_{n\to\infty}(a_n + b_n) \;\le\; \limsup_{n\to\infty}(a_n + b_n) \;\le\; \limsup_{n\to\infty} a_n + \limsup_{n\to\infty} b_n$$

**完整无跳步证明**：
1. **证（1）**：连续应用两次定理 2.7（3）负号翻转律：
   $$\limsup_{n\to\infty}(-a_n) = \inf_{n \ge 1}\!\left(\sup_{k \ge n}(-a_k)\right) = \inf_{n \ge 1}\!\left(-\inf_{k \ge n} a_k\right) = -\sup_{n \ge 1}\!\left(\inf_{k \ge n} a_k\right) = -\liminf_{n\to\infty} a_n$$
2. **证（2）最右端次可加性 $\limsup(a_n + b_n) \le \limsup a_n + \limsup b_n$**：
   记 $A := \limsup_{n\to\infty} a_n,\; B := \limsup_{n\to\infty} b_n$。任给 $\varepsilon > 0$，对 $\frac{\varepsilon}{2} > 0$ 分别套用定理 2.12 的（P1）：
   - 存在 $N_1 \in \mathbb{Z}_+$，使 $\forall k \ge N_1,\; a_k < A + \frac{\varepsilon}{2}$；
   - 存在 $N_2 \in \mathbb{Z}_+$，使 $\forall k \ge N_2,\; b_k < B + \frac{\varepsilon}{2}$。
   - 取 $N := \max\{N_1, N_2\}$，则对所有 $k \ge N$ 两式同时成立，相加得：$a_k + b_k < A + B + \varepsilon$。
   - 故对 $N$ 处的尾部上确界有 $\sup_{k \ge N}(a_k + b_k) \le A + B + \varepsilon$，从而 $\limsup_{n\to\infty}(a_n + b_n) = \inf_{n \ge 1}\sup_{k \ge n}(a_k + b_k) \le \sup_{k \ge N}(a_k + b_k) \le A + B + \varepsilon$。
   - 因为上式对**任意** $\varepsilon > 0$ 成立，故必有 $\limsup_{n\to\infty}(a_n + b_n) \le A + B$！（反证：若左边 $> A+B$，取 $\varepsilon = \frac{\text{左} - (A+B)}{2} > 0$ 立即矛盾！）
   - *同理*，对 $\{-a_n\}, \{-b_n\}$ 应用刚才的次可加性并套用（1）翻转符号，即得最左端超可加性；中间的 $\liminf \le \limsup$ 就是定理 2.11。$\blacksquare$

> ⚠️ **易错陷阱 3：千万别把 $\limsup(a_n + b_n)$ 当成可拆的等号！**
> 经典严格不等反例：取 $a_n = (-1)^n,\; b_n = (-1)^{n+1}$。
> - 两者之和恒为 $a_n + b_n \equiv 0$，故 $\limsup(a_n + b_n) = 0$；
> - 但各自的上极限都是 $+1$，故 $\limsup a_n + \limsup b_n = 1 + 1 = 2$！
> - $0 < 2$（因为 $a_n$ 冲顶的偶数步，恰好是 $b_n$ 探底的时刻，两者完美错峰抵消！）。

---

### 4.7 绝对值、距离与三角不等式家族

为了顺滑对接下一卷的极限分析，我们把实数轴上度量“远近”的核心工具——绝对值与三角不等式家族——一次性打牢！

**定义 2.8（绝对值、距离与 $\varepsilon$-邻域）**
对任意实数 $x \in \mathbb{R}$，定义其**绝对值（Absolute Value）**：
$$|x| := \max\{x, -x\} = \begin{cases} x, & x \ge 0, \\ -x, & x < 0. \end{cases}$$
称 $d(x, y) := |x - y|$ 为实数 $x, y$ 之间的**欧氏距离（Euclidean Distance）**；对 $x_0 \in \mathbb{R}$ 与 $\varepsilon > 0$，称开区间
$$B_\varepsilon(x_0) := \{x \in \mathbb{R} \mid |x - x_0| < \varepsilon\} = (x_0 - \varepsilon,\; x_0 + \varepsilon)$$
为点 $x_0$ 的**$\varepsilon$-邻域（$\varepsilon$-Neighborhood）**。

**定理 2.14（绝对值、三角不等式与上确界反三角不等式）**
对任意 $x, y, a, b \in \mathbb{R}$ 与任意有界函数 $f, g : D \to \mathbb{R}$：
1. **基础四律**：$|x| \ge 0$（$|x| = 0 \iff x = 0$）；$-|x| \le x \le |x|$；$|xy| = |x|\cdot|y|$；对 $c \ge 0$，$|x| \le c \iff -c \le x \le c$。
2. **三角不等式（Triangle Inequality）**：
   $$|x + y| \le |x| + |y|$$
   且等号成立 $\iff xy \ge 0$（两数同号或至少一个为零）。
3. **反三角不等式（Reverse Triangle Inequality）**：
   $$\bigl||x| - |y|\bigr| \le |x - y|$$
4. **$\max / \min$ 的绝对值闭式表达**：
   $$\max\{a, b\} = \frac{a + b + |a - b|}{2}, \qquad \min\{a, b\} = \frac{a + b - |a - b|}{2}$$
5. **上确界的反三角不等式（论文高频引理！）**：
   $$\left|\sup_{x \in D} f(x) - \sup_{x \in D} g(x)\right| \;\le\; \sup_{x \in D} |f(x) - g(x)|$$

**完整无跳步证明**：
- **证（2）三角不等式及取等条件**：
  - *不等式（夹逼法）*：由基础四律有 $-|x| \le x \le |x|$ 与 $-|y| \le y \le |y|$。两不等式同向相加得：
    $$-(|x| + |y|) \le x + y \le |x| + |y|$$
    因 $|x| + |y| \ge 0$，由基础四律“$|u| \le c \iff -c \le u \le c$”立得 $|x + y| \le |x| + |y|$！
  - *取等充要条件（平方差法）*：因为等式两边均非负，故
    $$|x + y| = |x| + |y| \iff (x + y)^2 = (|x| + |y|)^2 \iff x^2 + 2xy + y^2 = x^2 + 2|xy| + y^2 \iff xy = |xy| \iff xy \ge 0$$
- **证（3）反三角不等式**：
  - 把 $x$ 巧妙拆写成 $x = (x - y) + y$，应用三角不等式（2）：
    $$|x| = |(x - y) + y| \le |x - y| + |y| \implies |x| - |y| \le |x - y|$$
  - 对称地，把 $y$ 拆写成 $y = (y - x) + x$，应用三角不等式（2）并利用 $|y - x| = |x - y|$：
    $$|y| = |(y - x) + x| \le |y - x| + |x| = |x - y| + |x| \implies |y| - |x| \le |x - y| \implies -|x - y| \le |x| - |y|$$
  - 合并两条不等式：$-|x - y| \le |x| - |y| \le |x - y|$，由基础四律立得 $\bigl||x| - |y|\bigr| \le |x - y|$！
- **证（4）$\max / \min$ 绝对值公式**：分两种情形检验（零技巧但 100% 严密）：
  - 若 $a \ge b$，则 $a - b \ge 0 \implies |a - b| = a - b$，代入得 $\frac{a+b+(a-b)}{2} = a = \max\{a,b\}$，$\frac{a+b-(a-b)}{2} = b = \min\{a,b\}$；
  - 若 $a < b$，则 $a - b < 0 \implies |a - b| = b - a$，代入得 $\frac{a+b+(b-a)}{2} = b = \max\{a,b\}$，$\frac{a+b-(b-a)}{2} = a = \min\{a,b\}$。
- **证（5）上确界的反三角不等式（把本章两大工具完美合璧！）**：
  1. 对任意 $x \in D$，恒等变形 $f(x) = g(x) + \bigl(f(x) - g(x)\bigr) \le g(x) + |f(x) - g(x)|$。
  2. 对上式两边在 $x \in D$ 上取 $\sup$（利用定理 2.7（1）单调性与（5）次可加性）：
     $$\sup_{x \in D} f(x) \le \sup_{x \in D}\bigl(g(x) + |f(x) - g(x)|\bigr) \le \sup_{x \in D} g(x) + \sup_{x \in D} |f(x) - g(x)|$$
     移项得：$\displaystyle \sup_{x \in D} f(x) - \sup_{x \in D} g(x) \le \sup_{x \in D} |f(x) - g(x)|$。
  3. 交换 $f$ 与 $g$ 的角色，并利用 $|g(x) - f(x)| = |f(x) - g(x)|$，同理得：
     $$\sup_{x \in D} g(x) - \sup_{x \in D} f(x) \le \sup_{x \in D} |f(x) - g(x)|$$
  4. 合并两条不等式，由绝对值基础四律立得：
     $$\left|\sup_{x \in D} f(x) - \sup_{x \in D} g(x)\right| \;\le\; \sup_{x \in D} |f(x) - g(x)| \quad \blacksquare$$

---

## 5. 经典手算例题精讲

### 例题 2.1（双射证明、逆映射求法与前像/原像精算）
**题目**：
1. 证明映射 $f : \mathbb{R} \setminus \{1\} \to \mathbb{R} \setminus \{2\}$，$f(x) = \frac{2x + 1}{x - 1}$ 是双射，并求出其逆映射 $f^{-1}$；
2. 设映射 $g : \mathbb{R} \to \mathbb{R}$，$g(x) = x^2 - 2x$，计算前像集 $g([-1, 2])$ 与原像集 $g^{-1}([0, 3])$。

**完整手推解答**：
1. **先确认良定义**：对任意 $x \in \mathbb{R}\setminus\{1\}$，分母 $x - 1 \neq 0$；且假若 $f(x) = 2$，则 $2x + 1 = 2(x - 1) = 2x - 2 \implies 1 = -2$ 矛盾，故 $f(x) \in \mathbb{R} \setminus \{2\}$，映射良定义！
   - **证单射**：设 $x_1, x_2 \in \mathbb{R}\setminus\{1\}$ 满足 $f(x_1) = f(x_2)$，即 $\frac{2x_1 + 1}{x_1 - 1} = \frac{2x_2 + 1}{x_2 - 1}$。
     - 先用分离常数法化简，运算量瞬间减半：
       $$f(x) = \frac{2(x - 1) + 3}{x - 1} = 2 + \frac{3}{x - 1}$$
     - 于是 $f(x_1) = f(x_2) \iff 2 + \frac{3}{x_1 - 1} = 2 + \frac{3}{x_2 - 1} \iff \frac{3}{x_1 - 1} = \frac{3}{x_2 - 1} \iff x_1 - 1 = x_2 - 1 \iff x_1 = x_2$。故 $f$ 是单射！
   - **证满射并求逆**：任取 $y \in \mathbb{R} \setminus \{2\}$，解方程 $f(x) = y$：
     $$2 + \frac{3}{x - 1} = y \iff \frac{3}{x - 1} = y - 2 \iff x - 1 = \frac{3}{y - 2} \quad (\text{合法，因 } y \neq 2)$$
     $$\iff x = 1 + \frac{3}{y - 2} = \frac{y + 1}{y - 2}$$
     必须检验这个解 $x$ 是否落在定义域 $\mathbb{R} \setminus \{1\}$ 中！因 $\frac{3}{y - 2} \neq 0$，显然 $x = 1 + \frac{3}{y - 2} \neq 1$，确实落在定义域内！且直接代回验证：
     $$f\!\left(1 + \frac{3}{y - 2}\right) = 2 + \frac{3}{\frac{3}{y - 2}} = 2 + (y - 2) = y$$
     故 $f$ 也是满射，从而是**双射**；唯一逆映射为 $f^{-1} : \mathbb{R} \setminus \{2\} \to \mathbb{R} \setminus \{1\},\; f^{-1}(y) = \frac{y + 1}{y - 2}$。$\blacksquare$
2. **计算 $g(x) = x^2 - 2x = (x - 1)^2 - 1$ 的前像与原像**：
   - **前像 $g([-1, 2])$**：当 $x \in [-1, 2]$ 时，令 $t = x - 1$，则 $t \in [-2, 1]$。
     - $t^2$ 在 $t \in [-2, 1]$ 上的取值范围是 $[0, 4]$（在 $t = 0$ 取最小 $0$，在 $t = -2$ 取最大 $4$，且连续覆盖中间所有值！*切忌只代两端点 $-1$ 和 $2$ 而漏掉顶点 $x = 1$！*）；
     - 因此 $g(x) = t^2 - 1$ 的值域为 $[0 - 1,\; 4 - 1] = [-1, 3]$，即 $g([-1, 2]) = [-1, 3]$。
   - **原像 $g^{-1}([0, 3])$**：按定义解双边不等式：
     $$\begin{aligned}
     x \in g^{-1}([0, 3])
     &\iff 0 \le (x - 1)^2 - 1 \le 3 \\
     &\iff 1 \le (x - 1)^2 \le 4 && \text{（三边同时加 } 1\text{）} \\
     &\iff 1 \le |x - 1| \le 2 && \text{（三边非负开平方）} \\
     &\iff (-2 \le x - 1 \le -1) \;\lor\; (1 \le x - 1 \le 2) && \text{（去绝对值）} \\
     &\iff (-1 \le x \le 0) \;\lor\; (2 \le x \le 3) && \text{（加 } 1\text{）}
     \end{aligned}$$
     故原像集为两个不相交闭区间的并：$g^{-1}([0, 3]) = [-1, 0] \cup [2, 3]$！$\blacksquare$

---

### 例题 2.2（用 $\varepsilon$-刻画严格证明集合的上确界与下确界）
**题目**：设集合
$$S := \left\{\frac{2n - 1}{n + 1} \;\middle|\; n \in \mathbb{Z}_+\right\}$$
严格证明 $\inf S = \min S = \frac{1}{2}$，$\sup S = 2$，且 $S$ 没有最大值。

**完整手推解答**：
先做代数分离常数变形，看清通项结构：
$$x_n := \frac{2n - 1}{n + 1} = \frac{2(n + 1) - 3}{n + 1} = 2 - \frac{3}{n + 1} \qquad (n = 1, 2, 3, \dots)$$
1. **证明 $\inf S = \min S = \frac{1}{2}$**：
   - 对任意 $n \in \mathbb{Z}_+$，有 $n \ge 1 \implies n + 1 \ge 2 \implies \frac{3}{n + 1} \le \frac{3}{2} \implies 2 - \frac{3}{n + 1} \ge 2 - \frac{3}{2} = \frac{1}{2}$。
   - 故 $\frac{1}{2}$ 是 $S$ 的一个下界。又当 $n = 1$ 时，$x_1 = 2 - \frac{3}{2} = \frac{1}{2} \in S$！
   - 既是下界又属于集合本身，因此 $\frac{1}{2}$ 是 $S$ 的最小值，从而必等于下确界：$\inf S = \min S = \frac{1}{2}$。
2. **用定理 2.6（$\varepsilon$-刻画）严格证明 $\sup S = 2$**：
   - **验（a）上界性**：对任意 $n \in \mathbb{Z}_+$，因 $n + 1 > 0$，有 $\frac{3}{n + 1} > 0$，从而 $x_n = 2 - \frac{3}{n + 1} < 2$。
     - 注意这里得到了**严格小于 $2$**！这不仅证明了 $2$ 是 $S$ 的上界，还顺手证明了 $2 \notin S$。
   - **验（b）$\varepsilon$-逼近性**：任给 $\varepsilon > 0$，我们要寻找正整数 $n \in \mathbb{Z}_+$ 使得 $x_n > 2 - \varepsilon$。先在草稿纸上反向求解：
     $$2 - \frac{3}{n + 1} > 2 - \varepsilon \iff \frac{3}{n + 1} < \varepsilon \iff n + 1 > \frac{3}{\varepsilon} \iff n > \frac{3}{\varepsilon} - 1$$
     现在正式书写正向证明：对正实数 $\frac{3}{\varepsilon}$ 应用阿基米德性质（定理 2.8（1）），必存在正整数 $n \in \mathbb{Z}_+$ 使得 $n > \frac{3}{\varepsilon}$（显然也有 $n + 1 > \frac{3}{\varepsilon}$）。
     - 两边同乘正数 $\frac{\varepsilon}{n + 1}$，得 $\varepsilon > \frac{3}{n + 1}$，移项即得 $x_n = 2 - \frac{3}{n + 1} > 2 - \varepsilon$！
   - 由定理 2.6，$\sup S = 2$ 严格得证！
3. **证明 $S$ 没有最大值**：假设 $S$ 有最大值 $M = \max S \in S$，则 $M$ 必等于唯一的上确界 $\sup S = 2$，即 $2 \in S$；但这与第 2 步已证的“对所有 $n$ 有 $x_n < 2$（即 $2 \notin S$）”矛盾！故 $S$ 无最大值。$\blacksquare$

---

### 例题 2.3（精确剖析震荡数列的尾部包络与 $\limsup / \liminf$）
**题目**：考察图 2 右图中的震荡数列：
$$a_n = (-1)^n \left(1 + \frac{3}{n}\right), \qquad n = 1, 2, 3, \dots$$
1. 精确求出所有尾部上确界 $u_n = \sup_{k \ge n} a_k$ 与尾部下确界 $v_n = \inf_{k \ge n} a_k$ 的解析表达式；
2. 由此严格证明：$\inf_k a_k = -4 < \liminf a_n = -1 < \limsup a_n = +1 < \sup_k a_k = 2.5$。

**完整手推解答**：
先把数列按奇偶项切分，特征瞬间一目了然：
- **偶数项**（$k = 2m,\; m \ge 1$）：$a_{2m} = +\left(1 + \frac{3}{2m}\right) > 1 > 0$，且随着 $m$ 增大**严格递减**：
  $$a_2 = 2.5 > a_4 = 1.75 > a_6 = 1.5 > \cdots > 1$$
- **奇数项**（$k = 2m - 1,\; m \ge 1$）：$a_{2m-1} = -\left(1 + \frac{3}{2m - 1}\right) < -1 < 0$，且随着 $m$ 增大**严格递增**：
  $$a_1 = -4 < a_3 = -2 < a_5 = -1.6 < \cdots < -1$$

1. **精确求 $u_n = \sup_{k \ge n} a_k$ 与 $v_n = \inf_{k \ge n} a_k$**：
   - 在尾部 $T_n = \{a_k \mid k \ge n\}$ 中，所有奇数项均为负，所有偶数项均大于 $1$，故上确界一定取在尾部中**最靠前的那个偶数项**（因为偶数项严格递减！）：
     - 若 $n$ 是偶数，最靠前的偶数项就是 $k = n$，故 $u_n = a_n = 1 + \frac{3}{n}$；
     - 若 $n$ 是奇数，最靠前的偶数项是 $k = n + 1$，故 $u_n = a_{n+1} = 1 + \frac{3}{n+1}$。
     - 统一写成闭合形式（图 2 右图红色阶梯线）：
       $$u_n = \begin{cases} 1 + \dfrac{3}{n}, & n \text{ 为偶数}, \\ 1 + \dfrac{3}{n+1}, & n \text{ 为奇数}. \end{cases}$$
   - 对称地，下确界一定取在尾部中**最靠前的那个奇数项**（因为奇数项严格递增且恒为负！），统一写成闭合形式（图 2 右图紫色阶梯线）：
     $$v_n = \begin{cases} -\left(1 + \dfrac{3}{n}\right), & n \text{ 为奇数}, \\ -\left(1 + \dfrac{3}{n+1}\right), & n \text{ 为偶数}. \end{cases}$$
2. **严格计算四界**：
   - 全局上确界 $\sup_{k \ge 1} a_k = u_1 = 1 + \frac{3}{2} = 2.5$（在 $n = 2$ 取到）；
   - 全局下确界 $\inf_{k \ge 1} a_k = v_1 = -(1 + \frac{3}{1}) = -4$（在 $n = 1$ 取到）；
   - **用 $\varepsilon$-刻画证 $\limsup_{n\to\infty} a_n = \inf_{n \ge 1} u_n = 1$**：
     - （a'）对任意 $n \ge 1$，显然 $\frac{3}{n} > 0$ 且 $\frac{3}{n+1} > 0$，故 $u_n > 1$，$1$ 是 $\{u_n\}$ 的下界；
     - （b'）任给 $\varepsilon > 0$，由阿基米德性质存在正整数 $m$ 使 $m > \frac{3}{2\varepsilon}$，取偶数 $n = 2m$，则 $u_{2m} = 1 + \frac{3}{2m} < 1 + \varepsilon$！
     - 由定理 2.6（2），严格得 $\limsup_{n\to\infty} a_n = \inf_{n \ge 1} u_n = 1$！
   - **同理证 $\liminf_{n\to\infty} a_n = \sup_{n \ge 1} v_n = -1$**：
     - （a）对任意 $n \ge 1$，均有 $v_n < -1$，$-1$ 是 $\{v_n\}$ 的上界；
     - （b）任给 $\varepsilon > 0$，取正整数 $n = 2m - 1 > \frac{3}{\varepsilon}$，则 $v_n = -1 - \frac{3}{n} > -1 - \varepsilon$！
     - 由定理 2.6（1），严格得 $\liminf_{n\to\infty} a_n = \sup_{n \ge 1} v_n = -1$！
   - 汇总即得四界严格不等式：$-4 < -1 < +1 < 2.5$。$\blacksquare$

---

## 6. Python 可视化与数值/符号验证

本节配套脚本 [`scripts/ch02_maps_reals_sup_inf.py`](../scripts/ch02_maps_reals_sup_inf.py) 已在 `mathexpert` 环境中实测运行，完成以下两项工作：
1. 生成两张高清几何直觉对照图，分别可视化“映射类型与前像/原像差异”以及“实数完备性、$\sup$ 的 $\varepsilon$-刻画与震荡数列 $\limsup/\liminf$ 包络演化”；
2. 利用 `SymPy` 与 `NumPy` 对像/原像集合律、四界数值收敛、$\limsup$ 次可加性严格反例、极小极大不等式、$\max/\min$ 绝对值恒等式与 1000 组随机函数的上确界反三角不等式进行全量校验。

![第 02 章核心直觉（一）：单射/满射/双射与前像/原像的本质差异](../assets/ch02_maps_and_preimages.png)

![第 02 章核心直觉（二）：实数完备性、上确界 ε-刻画与上下极限的包络视角](../assets/ch02_sup_inf_limsup.png)

**脚本终端符号/数值验证实跑摘要**：
```text
[1] 像集 f(A) 与原像集 f^{-1}(B) 集合运算对比（f(x) = x^2）:
    A1 ∩ A2 = set()  =>  f(A1 ∩ A2) = set()
    f(A1) ∩ f(A2) = {1, 4}  (严格真包含: True)
    A2 = {1, 2},  f^{-1}(f(A2)) = {1, 2, -1, -2}  (A2 ⊊ f^{-1}(f(A2)): True)
    原像保交: f^{-1}(B1 ∩ B2) == f^{-1}(B1) ∩ f^{-1}(B2) -> True
    原像保补: f^{-1}(Y \ B1) == X \ f^{-1}(B1)            -> True
[2] 震荡数列 a_n = (-1)^n (1 + C/n) 的四界数值检验 (N = 20000):
    全局 inf a_n     = -4.000000  (理论精确值: -4.000000)
    尾部估计 liminf  = -1.000167  (理论精确值: -1.000000)
    尾部估计 limsup  = +1.000167  (理论精确值: +1.000000)
    全局 sup a_n     = +2.500000  (理论精确值: +2.500000)
[3] limsup 次可加性严格不等反例 a_n=(-1)^n, b_n=(-1)^{n+1}:
    limsup(a_n + b_n) = 0.0  <  limsup(a_n) + limsup(b_n) = 2.0
[4] 极小极大不等式 sup_x inf_y f(x,y) <= inf_y sup_x f(x,y) 检验:
    单位阵 I_2 (严格不等): max_x min_y = 0.00 < min_y max_x = 1.00
    鞍面 x^2 - y^2 (取等): max_x min_y = 0.00 = min_y max_x = 0.00
[5] 绝对值与上确界反三角不等式检验:
    max/min 绝对值公式验证通过: max=True, min=True
    1000 组随机函数 |sup f - sup g| <= sup |f - g| 全部成立: True
```

### 完整可运行 Python 源码（`scripts/ch02_maps_reals_sup_inf.py`）

```python
"""
第 02 章配套脚本：映射与原像、实数完备性、上下确界 (sup/inf) 与上下极限 (limsup/liminf) 可视化及数值/符号验证。

生成图像：
1. assets/ch02_maps_and_preimages.png
   - 左图：单射、满射、双射、非单非满的映射箭头对照图（展示陪域与可逆性的几何本质）
   - 右图：以 f(x) = x^2 为例，对比前像 f(A1 ∩ A2) ⊊ f(A1) ∩ f(A2) 与原像 f^{-1}(B)
2. assets/ch02_sup_inf_limsup.png
   - 左图：有理数 Q 的 √2 空洞 vs 实数完备性，以及 sup S 的 ε-刻画几何直觉
   - 右图：震荡数列 a_n = (-1)^n (1 + C/n) 的尾部包络 u_n = sup_{k>=n} a_k、v_n = inf_{k>=n} a_k 与 limsup / liminf 演化
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, FancyArrowPatch
import sympy as sp

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
SEQ_N_MAX = 40              # 震荡数列展示的最大项数 N
SEQ_AMP_DECAY = 3.0         # 数列 a_n = (-1)^n * (1 + SEQ_AMP_DECAY / n) 中的衰减系数 C
EPS_BAND = 0.25             # 右图中用于演示 limsup ε-刻画的带宽 ε
EPS_SUP_DEMO = 0.35         # 左图中用于演示 sup S 的 ε-窗口宽度
PREIMAGE_B = (1.0, 4.0)     # 图 1 右图中原像测试区间 B = [1, 4]
IMAGE_A1 = (-2.0, -0.5)     # 图 1 右图中左区间 A1
IMAGE_A2 = (0.5, 2.0)       # 图 1 右图中右区间 A2
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 02 章全部核心命题的符号与数值验证。"""
    print("=" * 72)
    print("第 02 章核心数学命题：SymPy 符号与 NumPy 数值验证")
    print("=" * 72)

    # 1. 验证像与原像在交集/并集/补集上的行为（对应定理 2.3 与定理 2.4）
    X = set(range(-3, 4))
    Y = set(range(0, 10))
    f = lambda x: x ** 2
    img = lambda A: {f(x) for x in A}
    preimg = lambda B: {x for x in X if f(x) in B}

    A1, A2 = {-2, -1}, {1, 2}
    B1, B2 = {0, 1, 4}, {4, 9}
    print("[1] 像集 f(A) 与原像集 f^{-1}(B) 集合运算对比（f(x) = x^2）:")
    print(f"    A1 ∩ A2 = {A1 & A2}  =>  f(A1 ∩ A2) = {img(A1 & A2)}")
    print(f"    f(A1) ∩ f(A2) = {img(A1) & img(A2)}  (严格真包含: {img(A1 & A2) < (img(A1) & img(A2))})")
    print(f"    A2 = {A2},  f^{{-1}}(f(A2)) = {preimg(img(A2))}  (A2 ⊊ f^{{-1}}(f(A2)): {A2 < preimg(img(A2))})")
    print(f"    原像保交: f^{{-1}}(B1 ∩ B2) == f^{{-1}}(B1) ∩ f^{{-1}}(B2) -> {preimg(B1 & B2) == (preimg(B1) & preimg(B2))}")
    print(f"    原像保补: f^{{-1}}(Y \\ B1) == X \\ f^{{-1}}(B1)            -> {preimg(Y - B1) == (X - preimg(B1))}")

    # 2. 验证震荡数列 a_n = (-1)^n (1 + C/n) 的四界关系（对应定理 2.11 与例题 2.3）
    n_big = np.arange(1, 20001, dtype=float)
    a_big = ((-1.0) ** n_big) * (1.0 + SEQ_AMP_DECAY / n_big)
    print("\n[2] 震荡数列 a_n = (-1)^n (1 + C/n) 的四界数值检验 (N = 20000):")
    print(f"    全局 inf a_n     = {np.min(a_big):+.6f}  (理论精确值: {-(1.0 + SEQ_AMP_DECAY):+.6f})")
    print(f"    尾部估计 liminf  = {np.min(a_big[-2000:]):+.6f}  (理论精确值: -1.000000)")
    print(f"    尾部估计 limsup  = {np.max(a_big[-2000:]):+.6f}  (理论精确值: +1.000000)")
    print(f"    全局 sup a_n     = {np.max(a_big):+.6f}  (理论精确值: {+(1.0 + SEQ_AMP_DECAY / 2.0):+.6f})")

    # 3. 验证 limsup 次可加性严格反例（对应定理 2.13）
    a_alt = (-1.0) ** n_big
    b_alt = (-1.0) ** (n_big + 1.0)
    print("\n[3] limsup 次可加性严格不等反例 a_n=(-1)^n, b_n=(-1)^{n+1}:")
    print(f"    limsup(a_n + b_n) = {np.max((a_alt + b_alt)[-1000:]):.1f}  <  "
          f"limsup(a_n) + limsup(b_n) = {np.max(a_alt[-1000:]) + np.max(b_alt[-1000:]):.1f}")

    # 4. 验证极小极大不等式 sup_x inf_y f(x,y) <= inf_y sup_x f(x,y)（对应定理 2.7(6)）
    M_strict = np.array([[1.0, 0.0], [0.0, 1.0]])
    xs = np.linspace(-1.0, 1.0, 201)
    XX, YY = np.meshgrid(xs, xs, indexing="ij")
    F_saddle = XX ** 2 - YY ** 2
    print("\n[4] 极小极大不等式 sup_x inf_y f(x,y) <= inf_y sup_x f(x,y) 检验:")
    print(f"    单位阵 I_2 (严格不等): max_x min_y = {np.max(np.min(M_strict, axis=1)):.2f} < "
          f"min_y max_x = {np.min(np.max(M_strict, axis=0)):.2f}")
    print(f"    鞍面 x^2 - y^2 (取等): max_x min_y = {np.max(np.min(F_saddle, axis=1)):.2f} = "
          f"min_y max_x = {np.min(np.max(F_saddle, axis=0)):.2f}")

    # 5. SymPy 验证 max/min 绝对值公式 & NumPy 验证 |sup f - sup g| <= sup |f - g|（对应定理 2.14）
    a_sym, b_sym = sp.symbols("a b", real=True)
    max_formula = (a_sym + b_sym + sp.Abs(a_sym - b_sym)) / 2
    min_formula = (a_sym + b_sym - sp.Abs(a_sym - b_sym)) / 2
    test_pairs = [(-3, 5), (4, 4), (7, -2), (-8, -1)]
    ok_max = all(max_formula.subs({a_sym: u, b_sym: v}) == max(u, v) for u, v in test_pairs)
    ok_min = all(min_formula.subs({a_sym: u, b_sym: v}) == min(u, v) for u, v in test_pairs)

    rng = np.random.default_rng(42)
    f_vals = rng.normal(size=(1000, 50))
    g_vals = rng.normal(size=(1000, 50))
    lhs_sup = np.abs(np.max(f_vals, axis=1) - np.max(g_vals, axis=1))
    rhs_sup = np.max(np.abs(f_vals - g_vals), axis=1)
    print("\n[5] 绝对值与上确界反三角不等式检验:")
    print(f"    max/min 绝对值公式验证通过: max={ok_max}, min={ok_min}")
    print(f"    1000 组随机函数 |sup f - sup g| <= sup |f - g| 全部成立: {bool(np.all(lhs_sup <= rhs_sup + 1e-12))}")
    print("=" * 72)


def _draw_mapping_diagram(ax, title: str, x_labels, y_labels, edges, subtitle: str, highlight_color: str) -> None:
    """绘制单个标准映射箭头示意图（含定义域 X、陪域 Y 与值域 f(X) 标示）。"""
    ax.axis("off")
    ax.set_xlim(0.0, 10.0)
    ax.set_ylim(0.0, 6.4)

    ax.add_patch(Ellipse((2.4, 3.25), width=2.5, height=4.4, facecolor=PALETTE["blue"], alpha=0.10, edgecolor=PALETTE["blue"], linewidth=1.6))
    ax.add_patch(Ellipse((7.6, 3.25), width=2.5, height=4.4, facecolor=highlight_color, alpha=0.10, edgecolor=highlight_color, linewidth=1.6))
    ax.text(2.4, 5.75, r"定义域 $X$", ha="center", va="center", fontsize=9.6, fontweight="bold", color=PALETTE["blue"])
    ax.text(7.6, 5.75, r"陪域 $Y$", ha="center", va="center", fontsize=9.6, fontweight="bold", color=highlight_color)

    x_pos = {lbl: (2.4, y) for lbl, y in zip(x_labels, np.linspace(4.55, 1.95, len(x_labels)))}
    y_pos = {lbl: (7.6, y) for lbl, y in zip(y_labels, np.linspace(4.55, 1.95, len(y_labels)))}
    hit_targets = {v for _, v in edges}

    for lbl, (px, py) in x_pos.items():
        ax.scatter([px], [py], s=48, color=PALETTE["blue"], zorder=5)
        ax.text(px - 0.45, py, lbl, ha="right", va="center", fontsize=9.5, fontweight="bold", color=PALETTE["dark"])

    for lbl, (px, py) in y_pos.items():
        if lbl in hit_targets:
            ax.scatter([px], [py], s=48, color=highlight_color, zorder=5)
        else:
            ax.scatter([px], [py], s=52, facecolors="white", edgecolors=PALETTE["red"], linewidths=1.8, zorder=5)
        ax.text(px + 0.45, py, lbl, ha="left", va="center", fontsize=9.5, fontweight="bold",
                color=PALETTE["dark"] if lbl in hit_targets else PALETTE["red"])

    for u, v in edges:
        x1, y1 = x_pos[u]
        x2, y2 = y_pos[v]
        ax.add_patch(FancyArrowPatch((x1 + 0.16, y1), (x2 - 0.18, y2),
                                     arrowstyle="-|>,head_length=6,head_width=3.5",
                                     color=PALETTE["dark"], linewidth=1.45, zorder=4))

    ax.set_title(title, fontsize=10.5, fontweight="bold", pad=2, color=PALETTE["dark"])
    ax.text(5.0, 0.35, subtitle, ha="center", va="center", fontsize=8.8, color=highlight_color, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=highlight_color, alpha=0.92, lw=1.0))


def plot_maps_and_preimages() -> None:
    """绘制图 1：四种映射类型对比 + 前像与原像几何差异（f(x) = x^2）。"""
    apply_style()
    fig = plt.figure(figsize=(14.2, 6.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.12, 1.0], wspace=0.18)

    left_gs = gs[0].subgridspec(2, 2, wspace=0.10, hspace=0.26)
    _draw_mapping_diagram(fig.add_subplot(left_gs[0, 0]), "(a) 单射但非满射", ["1", "2", "3"], ["a", "b", "c", "d"],
                          [("1", "a"), ("2", "b"), ("3", "d")], r"无碰撞，但 $c \notin f(X)$（空心未命中）", PALETTE["orange"])
    _draw_mapping_diagram(fig.add_subplot(left_gs[0, 1]), "(b) 满射但非单射", ["1", "2", "3", "4"], ["a", "b", "c"],
                          [("1", "a"), ("2", "b"), ("3", "b"), ("4", "c")], r"$f(X)=Y$ 全覆盖，但 $f(2)=f(3)=b$", PALETTE["purple"])
    _draw_mapping_diagram(fig.add_subplot(left_gs[1, 0]), "(c) 双射（单射 + 满射）", ["1", "2", "3"], ["a", "b", "c"],
                          [("1", "b"), ("2", "a"), ("3", "c")], r"完美一一配对 $\Leftrightarrow$ 存在唯一逆映射 $f^{-1}$", PALETTE["green"])
    _draw_mapping_diagram(fig.add_subplot(left_gs[1, 1]), "(d) 既非单射也非满射", ["1", "2", "3"], ["a", "b", "c"],
                          [("1", "a"), ("2", "a"), ("3", "b")], r"既有碰撞 $f(1)=f(2)$，又漏掉 $c$", PALETTE["red"])

    ax_r = fig.add_subplot(gs[1])
    x_grid = np.linspace(-2.65, 2.65, 500)
    b_lo, b_hi = PREIMAGE_B
    pre_left = (-np.sqrt(b_hi), -np.sqrt(b_lo))
    pre_right = (np.sqrt(b_lo), np.sqrt(b_hi))

    ax_r.axhspan(b_lo, b_hi, color=PALETTE["teal"], alpha=0.14, label=rf"目标集 $B = [{b_lo:.0f}, {b_hi:.0f}]$（$y$ 轴）")
    ax_r.fill_between([pre_left[0], pre_left[1]], 0.0, b_hi, color=PALETTE["teal"], alpha=0.15)
    ax_r.fill_between([pre_right[0], pre_right[1]], 0.0, b_hi, color=PALETTE["teal"], alpha=0.15)
    ax_r.plot(x_grid, x_grid ** 2, color=PALETTE["dark"], linewidth=2.3, label=r"$f(x) = x^2$（非单射、不可逆）")

    ax_r.plot([IMAGE_A1[0], IMAGE_A1[1]], [-0.30, -0.30], color=PALETTE["blue"], linewidth=5.0, solid_capstyle="butt",
              label=rf"$A_1=[{IMAGE_A1[0]:.1f},{IMAGE_A1[1]:.1f}]$ 与 $A_2=[{IMAGE_A2[0]:.1f},{IMAGE_A2[1]:.1f}]$ 不相交")
    ax_r.plot([IMAGE_A2[0], IMAGE_A2[1]], [-0.30, -0.30], color=PALETTE["orange"], linewidth=5.0, solid_capstyle="butt")
    ax_r.text(-1.25, -0.60, r"$A_1$", ha="center", va="top", fontsize=9.8, fontweight="bold", color=PALETTE["blue"])
    ax_r.text(1.25, -0.60, r"$A_2$", ha="center", va="top", fontsize=9.8, fontweight="bold", color=PALETTE["orange"])

    ax_r.plot([pre_left[0], pre_left[1]], [0.09, 0.09], color=PALETTE["teal"], linewidth=5.0, solid_capstyle="butt",
              label=r"原像 $f^{-1}(B) = [-2,-1]\cup[1,2]$（无需可逆！）")
    ax_r.plot([pre_right[0], pre_right[1]], [0.09, 0.09], color=PALETTE["teal"], linewidth=5.0, solid_capstyle="butt")

    ax_r.plot([-2.46, -2.46], [0.25, 4.0], color=PALETTE["blue"], linewidth=4.5, solid_capstyle="butt")
    ax_r.plot([-2.35, -2.35], [0.25, 4.0], color=PALETTE["orange"], linewidth=4.5, solid_capstyle="butt")
    ax_r.text(-2.40, 4.14, r"$f(A_1)$" + "\n" + r"$=f(A_2)$", ha="center", va="bottom",
              fontsize=8.3, fontweight="bold", color=PALETTE["red"], linespacing=1.15)

    ax_r.annotate(r"$A_1 \cap A_2 = \emptyset$，但 $f(A_1) \cap f(A_2) = [0.25, 4]$！" + "\n" +
                  r"故前像一般仅满足 $f(A_1\cap A_2) \subseteq f(A_1)\cap f(A_2)$",
                  xy=(-2.30, 2.35), xytext=(-1.35, 3.05),
                  arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.5),
                  fontsize=8.6, color=PALETTE["dark"], linespacing=1.42,
                  bbox=dict(boxstyle="round,pad=0.35", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.95))
    ax_r.annotate(r"原像 $f^{-1}(B)$ 自动拉回" + "\n" + "左右两支！",
                  xy=(1.50, 0.14), xytext=(0.42, 1.55),
                  arrowprops=dict(arrowstyle="->", color=PALETTE["teal"], lw=1.6),
                  fontsize=8.9, color=PALETTE["teal"], fontweight="bold",
                  bbox=dict(boxstyle="round,pad=0.30", facecolor="white", edgecolor=PALETTE["teal"], alpha=0.95))

    ax_r.axhline(0.0, color=PALETTE["gray"], linewidth=0.9)
    ax_r.axvline(0.0, color=PALETTE["gray"], linewidth=0.9)
    ax_r.set_xlim(-2.68, 2.68)
    ax_r.set_ylim(-1.02, 7.15)
    ax_r.set_xlabel("$x$（定义域）")
    ax_r.set_ylabel("$y = f(x)$（陪域）")
    ax_r.set_title(r"前像 $f(A)$ 不保交集 vs 原像 $f^{-1}(B)$ 恒存在且保一切运算", fontsize=11.3, fontweight="bold")
    ax_r.legend(loc="upper center", fontsize=8.3, framealpha=0.95)

    fig.suptitle("第 02 章核心直觉（一）：单射/满射/双射与前像/原像的本质差异", fontsize=13.8, fontweight="bold", y=0.99)
    save_fig(fig, "ch02_maps_and_preimages.png")
    plt.close(fig)


def plot_sup_inf_and_limsup() -> None:
    """绘制图 2：实数完备性与 sup ε-刻画 + 震荡数列的尾部包络与 limsup/liminf 演化。"""
    apply_style()
    fig = plt.figure(figsize=(14.4, 6.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[0.95, 1.25], wspace=0.22)
    left_gs = gs[0].subgridspec(2, 1, hspace=0.45)

    # 左上：Q 的 √2 空洞 vs R 的完备性
    ax_q = fig.add_subplot(left_gs[0])
    ax_q.axhline(0.0, color=PALETTE["dark"], linewidth=1.4, zorder=1)
    sqrt2 = np.sqrt(2.0)
    q_left = np.array([0.2, 0.5, 0.8, 1.0, 1.15, 1.25, 1.32, 1.37, 1.395, 1.408])
    q_right = np.array([1.425, 1.45, 1.50, 1.60, 1.75, 1.95])
    ax_q.plot([0.0, sqrt2], [0.0, 0.0], color=PALETTE["blue"], linewidth=4.5, alpha=0.35, zorder=2)
    ax_q.plot([sqrt2, 2.15], [0.0, 0.0], color=PALETTE["orange"], linewidth=4.5, alpha=0.30, zorder=2)
    ax_q.scatter(q_left, np.zeros_like(q_left), color=PALETTE["blue"], s=36, zorder=4, label=r"$S_{\mathbb{Q}}=\{q\in\mathbb{Q}_+ : q^2 < 2\}$")
    ax_q.scatter(q_right, np.zeros_like(q_right), color=PALETTE["orange"], s=36, zorder=4, label=r"$\mathbb{Q}$ 中的上界（总能再向左挪！）")
    ax_q.scatter([sqrt2], [0.0], s=110, facecolors="white", edgecolors=PALETTE["red"], linewidths=2.4, zorder=6,
                 label=r"$\sqrt{2} \notin \mathbb{Q}$（$\mathbb{Q}$ 轴在此漏出一个洞！）")
    ax_q.annotate(r"$\sqrt{2} \approx 1.4142$" + "\n" + r"在 $\mathbb{Q}$ 中不存在，在 $\mathbb{R}$ 中补全为 $\sup S_{\mathbb{Q}}$！",
                  xy=(sqrt2, 0.05), xytext=(0.42, 0.56),
                  arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.5),
                  fontsize=9.0, color=PALETTE["red"], fontweight="bold",
                  bbox=dict(boxstyle="round,pad=0.32", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.95))
    ax_q.set_xlim(-0.05, 2.18)
    ax_q.set_ylim(-1.05, 1.05)
    ax_q.set_yticks([])
    ax_q.set_xlabel("数轴位置")
    ax_q.set_title(r"为何需要完备性公理？有理数集 $\mathbb{Q}$ 在 $\sqrt{2}$ 处断裂", fontsize=11.0, fontweight="bold")
    ax_q.legend(loc="lower left", fontsize=8.1, framealpha=0.94)

    # 左下：sup S 的 ε-刻画几何直觉
    ax_s = fig.add_subplot(left_gs[1])
    ax_s.axhline(0.0, color=PALETTE["dark"], linewidth=1.4, zorder=1)
    s_pts = 2.0 - 2.0 / np.arange(1, 25)
    sup_val, inf_val = 2.0, 0.0
    ax_s.axvspan(sup_val, 2.75, color=PALETTE["red"], alpha=0.12, label=r"全体上界 $[2, +\infty)$")
    ax_s.axvspan(sup_val - EPS_SUP_DEMO, sup_val, color=PALETTE["green"], alpha=0.22,
                 label=rf"$\varepsilon$-窗口 $(\sup S - \varepsilon,\, \sup S]$（$\varepsilon={EPS_SUP_DEMO}$）")
    ax_s.scatter(s_pts, np.zeros_like(s_pts), color=PALETTE["blue"], s=34, zorder=4, label=r"集合 $S=\{2 - 2/n : n \in \mathbb{Z}_+\}$")
    ax_s.scatter([inf_val], [0.0], color=PALETTE["purple"], s=85, zorder=5)
    ax_s.scatter([sup_val], [0.0], facecolors="white", edgecolors=PALETTE["red"], s=110, linewidths=2.4, zorder=6)
    ax_s.axvline(sup_val, color=PALETTE["red"], linestyle="--", linewidth=1.8)
    ax_s.axvline(sup_val - EPS_SUP_DEMO, color=PALETTE["green"], linestyle=":", linewidth=1.8)
    ax_s.annotate(r"$\inf S = \min S = 0$" + "\n（可取到）", xy=(0.0, 0.05), xytext=(-0.12, 0.56),
                  arrowprops=dict(arrowstyle="->", color=PALETTE["purple"], lw=1.4),
                  fontsize=8.5, color=PALETTE["purple"], fontweight="bold",
                  bbox=dict(boxstyle="round,pad=0.24", facecolor="white", edgecolor=PALETTE["purple"], alpha=0.92))
    ax_s.annotate(r"天花板下压任意 $\varepsilon>0$，" + "\n" + r"必撞到 $S$ 内元素！",
                  xy=(sup_val - EPS_SUP_DEMO * 0.45, 0.05), xytext=(0.76, 0.56),
                  arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=1.5),
                  fontsize=8.5, color=PALETTE["green"], fontweight="bold",
                  bbox=dict(boxstyle="round,pad=0.24", facecolor="#f4fbf4", edgecolor=PALETTE["green"], alpha=0.95))
    ax_s.text(sup_val + 0.06, 0.68, r"$\sup S = 2$" + "\n（无最大值！）", fontsize=8.9, color=PALETTE["red"], fontweight="bold")
    ax_s.set_xlim(-0.20, 2.78)
    ax_s.set_ylim(-0.72, 1.15)
    ax_s.set_yticks([])
    ax_s.set_xlabel("实数轴 $x$")
    ax_s.set_title(r"上确界的 $\varepsilon$-刻画：贴得最紧的天花板", fontsize=11.0, fontweight="bold")
    ax_s.legend(loc="lower left", fontsize=7.9, ncol=2, framealpha=0.94)

    # 右图：震荡数列 a_n = (-1)^n (1 + C/n) 的尾部包络与 limsup/liminf
    ax_r = fig.add_subplot(gs[1])
    ns = np.arange(1, SEQ_N_MAX + 1)
    a_n = ((-1.0) ** ns) * (1.0 + SEQ_AMP_DECAY / ns)
    u_n = np.array([1.0 + SEQ_AMP_DECAY / (k if k % 2 == 0 else k + 1) for k in ns])
    v_n = np.array([-(1.0 + SEQ_AMP_DECAY / (k if k % 2 == 1 else k + 1)) for k in ns])

    ax_r.axhspan(1.0 - EPS_BAND, 1.0 + EPS_BAND, color=PALETTE["green"], alpha=0.14,
                 label=rf"$\limsup$ 的 $\varepsilon$-带 $[1-\varepsilon,\, 1+\varepsilon]$（$\varepsilon={EPS_BAND}$）")
    ax_r.axhline(1.0 + EPS_BAND, color=PALETTE["green"], linestyle=":", linewidth=1.2, alpha=0.85)
    ax_r.axhline(1.0 - EPS_BAND, color=PALETTE["green"], linestyle=":", linewidth=1.2, alpha=0.85)
    ax_r.plot(ns, a_n, color=PALETTE["gray"], linewidth=0.9, alpha=0.45, zorder=2)
    ax_r.scatter(ns, a_n, color=PALETTE["blue"], s=28, zorder=4,
                 label=rf"震荡数列 $a_n = (-1)^n\left(1 + \frac{{{SEQ_AMP_DECAY:.0f}}}{{n}}\right)$")
    ax_r.step(ns, u_n, where="post", color=PALETTE["red"], linewidth=2.3, zorder=5,
              label=r"尾部上确界 $u_n = \mathrm{sup}_{k \geq n}\, a_k \;\downarrow\; \limsup = +1$")
    ax_r.step(ns, v_n, where="post", color=PALETTE["purple"], linewidth=2.3, zorder=5,
              label=r"尾部下确界 $v_n = \mathrm{inf}_{k \geq n}\, a_k \;\uparrow\; \liminf = -1$")
    ax_r.axhline(1.0, color=PALETTE["red"], linestyle="--", linewidth=1.7, zorder=3)
    ax_r.axhline(-1.0, color=PALETTE["purple"], linestyle="--", linewidth=1.7, zorder=3)

    ax_r.scatter([2], [a_n[1]], color=PALETTE["orange"], s=90, marker="D", zorder=6)
    ax_r.scatter([1], [a_n[0]], color=PALETTE["orange"], s=90, marker="D", zorder=6)
    ax_r.annotate(rf"全局 $\mathrm{{sup}}\, a_n = a_2 = {a_n[1]:.2f}$" + "\n（瞬时冲高，不影响长期上极限）",
                  xy=(2, a_n[1]), xytext=(6.0, 2.55),
                  arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.5),
                  fontsize=8.8, color=PALETTE["dark"],
                  bbox=dict(boxstyle="round,pad=0.30", facecolor="#fff8ee", edgecolor=PALETTE["orange"], alpha=0.95))
    ax_r.annotate(rf"全局 $\mathrm{{inf}}\, a_n = a_1 = {a_n[0]:.2f}$",
                  xy=(1, a_n[0]), xytext=(5.5, -4.02),
                  arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.5),
                  fontsize=8.8, color=PALETTE["dark"],
                  bbox=dict(boxstyle="round,pad=0.28", facecolor="#fff8ee", edgecolor=PALETTE["orange"], alpha=0.95))

    n_cut = int(np.ceil(SEQ_AMP_DECAY / EPS_BAND))
    ax_r.annotate(r"仅有限项 $> 1+\varepsilon$；" + "\n" + rf"$n \geq {n_cut}$ 后全压在 $1+\varepsilon$ 下方，" + "\n" + r"且无穷多项 $> 1-\varepsilon$！",
                  xy=(min(n_cut + 2, SEQ_N_MAX - 2), 1.0 + EPS_BAND), xytext=(20.0, 1.65),
                  arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=1.5),
                  fontsize=8.6, color=PALETTE["green"], fontweight="bold",
                  bbox=dict(boxstyle="round,pad=0.30", facecolor="#f4fbf4", edgecolor=PALETTE["green"], alpha=0.95))
    ax_r.text(20.5, -2.35, "四界严格排序：\n" +
              rf"$\mathrm{{inf}}_k\, a_k = {a_n[0]:.1f} < \liminf\, a_n = -1 < \limsup\, a_n = +1 < \mathrm{{sup}}_k\, a_k = {a_n[1]:.1f}$",
              ha="center", va="center", fontsize=8.8, fontweight="bold", color=PALETTE["dark"],
              bbox=dict(boxstyle="round,pad=0.38", facecolor="white", edgecolor=PALETTE["blue"], linewidth=1.3, alpha=0.95))

    ax_r.set_xlim(0, SEQ_N_MAX + 1.5)
    ax_r.set_ylim(-4.48, 3.35)
    ax_r.set_xlabel("项号 $n$")
    ax_r.set_ylabel("数列取值 $a_n$")
    ax_r.set_title(r"震荡数列的尾部包络演化：$\limsup = \mathrm{inf}_n\, u_n$ 与 $\liminf = \mathrm{sup}_n\, v_n$", fontsize=11.2, fontweight="bold")
    ax_r.legend(loc="lower right", fontsize=8.2, framealpha=0.95)

    fig.suptitle("第 02 章核心直觉（二）：实数完备性、上确界 ε-刻画与上下极限的包络视角", fontsize=13.8, fontweight="bold", y=0.99)
    save_fig(fig, "ch02_sup_inf_limsup.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_maps_and_preimages()
    plot_sup_inf_and_limsup()
```

---

## 7. 本章小结与分级刻意练习

### 核心脉络与 4 条记忆锚点
1. **映射三要素与原像奇迹**：映射由“定义域 + 陪域 + 对应法则”共同定义；双射 $\iff$ 存在唯一双边逆映射；而**原像 $f^{-1}(B)$ 对任何映射恒有定义且完美保持任意交、并、补、差**，前像 $f(A)$ 只保并集，交集一般仅满足 $f(A_1 \cap A_2) \subseteq f(A_1) \cap f(A_2)$。
2. **实数完备性焊死了数轴空洞**：有理数集 $\mathbb{Q}$ 在 $\sqrt{2}$ 处断裂；完备性公理（非空有上界集必有 $\sup$）一次性催生了**阿基米德性质、有理/无理数稠密性与正实数开方存在性**。
3. **$\sup / \inf$ 与 $\limsup / \liminf$ 的 $\varepsilon$-视角**：$\alpha = \sup S$ 就是“压死所有元素、往下退任意 $\varepsilon > 0$ 必撞点”；$L = \limsup a_n$ 就是“丢掉早期尖峰后，长期天花板沉降到 $L$——仅有限项越过 $L + \varepsilon$，无穷多项冲破 $L - \varepsilon$”。
4. **核心不等式兵器库**：独立集合和 $\sup(A+B) = \sup A + \sup B$，同变量函数和只有次可加性 $\sup(f+g) \le \sup f + \sup g$；双变量永远满足**极小极大不等式** $\sup_x \inf_y h \le \inf_y \sup_x h$；绝对值三角/反三角不等式直接导出高频引理 $|\sup f - \sup g| \le \sup |f - g|$。

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题
1. **复合映射反推与反例构造**：
   - （a）已知 $f : X \to Y,\; g : Y \to Z$ 满足 $g \circ f$ 是**单射**。我们已证 $f$ 必为单射，请构造一组最简单的有限集映射 $(f, g)$，使得 $g \circ f$ 是单射，但 **$g$ 不是单射**！
   - （b）类似地，构造一组最简单的有限集映射 $(f, g)$，使得 $g \circ f$ 是**满射**，但 **$f$ 不是满射**！
2. **上确界边界与直觉体检**：
   - （a）判断正误并说明理由：若非空有界集 $A, B \subseteq \mathbb{R}$ 满足“对一切 $a \in A,\; b \in B$ 均有 $a < b$”（严格小于！），那么一定有 $\sup A < \inf B$（严格小于）吗？请给出证明或反例！
   - （b）解释为什么若把两个集合 $A, B$ 定义为 $A \cdot B := \{ab \mid a \in A, b \in B\}$，公式 $\sup(A \cdot B) = (\sup A) \cdot (\sup B)$ 在允许负数时是**错的**？给出最简反例，并说明加上什么非负条件后公式才成立！

#### 🟡 计算与手推证明题
3. **前像保交 $\iff$ 单射（双向充要证明）**：
   设 $f : X \to Y$。我们在定理 2.4（2）已证明“若 $f$ 单射，则对任意 $A_1, A_2 \subseteq X$ 均有 $f(A_1 \cap A_2) = f(A_1) \cap f(A_2)$”。请你严格证明**逆命题**：若对**任意** $A_1, A_2 \subseteq X$ 均有 $f(A_1 \cap A_2) = f(A_1) \cap f(A_2)$，则 $f$ 必为单射！（*提示：取两个单点集 $A_1 = \{x_1\},\; A_2 = \{x_2\}$！*）
4. **$\varepsilon$-刻画与阿基米德性质实战**：
   设非空实数集 $S := \left\{\frac{1}{m} - \frac{1}{n} \;\middle|\; m, n \in \mathbb{Z}_+\right\}$。严格求出 $\sup S$ 与 $\inf S$，并用 $\varepsilon$-刻画定理完整证明你的结论，同时判断 $S$ 是否有最大值或最小值。
5. **下确界的反三角不等式与 $\limsup$ 精算**：
   - （a）设 $f, g : D \to \mathbb{R}$ 为有界函数。利用定理 2.14（5）与负号翻转律 $\inf(-h) = -\sup h$，仅用 3 行推导出**下确界的反三角不等式**：
     $$\left|\inf_{x \in D} f(x) - \inf_{x \in D} g(x)\right| \;\le\; \sup_{x \in D} |f(x) - g(x)|$$
   - （b）精确求出数列 $b_n = \cos\!\left(\frac{n\pi}{2}\right) + \frac{1}{n}$（$n = 1, 2, 3, \dots$）的四个界：$\inf b_n$、$\liminf b_n$、$\limsup b_n$ 与 $\sup b_n$（需给出无跳步推理，注意按 $n \bmod 4$ 分类！）。

#### 🔵 Python 探索与验证题
6. 打开 [`scripts/ch02_maps_reals_sup_inf.py`](../scripts/ch02_maps_reals_sup_inf.py)，把第 31 行的衰减系数改为负值：`SEQ_AMP_DECAY = -0.8`（即考察数列 $a_n = (-1)^n(1 - \frac{0.8}{n})$）：
   - 先用纸笔预测：此时偶数项变成**严格递增**趋近 $+1$，奇数项变成**严格递减**趋近 $-1$！那么尾部上确界 $u_n = \sup_{k \ge n} a_k$ 与尾部下确界 $v_n = \inf_{k \ge n} a_k$ 会变成什么样子？四个界（$\inf, \liminf, \limsup, \sup$）还会严格不等吗？
   - 修改代码（注意顺便把脚本中解析计算 `u_n`, `v_n` 的公式改成通用的 `np.maximum.accumulate(a_n[::-1])[::-1]` 反向后缀极值，以适配正负衰减系数！），重跑脚本并查看新生成的图，亲眼验证你的预测！

---

<details>
<summary><strong>点击查看全部练习的分步参考解答（请先独立思考后再展开）</strong></summary>

#### 练习 1 解答
- **（a）$g \circ f$ 单射但 $g$ 不单射**：
  取 $X = \{1\}$，$Y = \{a, b\}$，$Z = \{z\}$。定义 $f(1) = a$，且 $g(a) = z,\; g(b) = z$。
  - 检验 $g \circ f : \{1\} \to \{z\}$：定义域只有 1 个元素，空真地满足单射；
  - 检验 $g$：$g(a) = g(b) = z$ 但 $a \neq b$，故 **$g$ 不是单射**！（$g$ 在未落入 $f(X) = \{a\}$ 的闲置元素 $b$ 处发生了碰撞。）
- **（b）$g \circ f$ 满射但 $f$ 不满射**：
  直接沿用上面完全同一组映射！$X = \{1\},\; Y = \{a, b\},\; Z = \{z\}$，$f(1) = a$，$g(a) = g(b) = z$。
  - 检验 $g \circ f$：唯一目标 $z = (g \circ f)(1)$ 被命中，故 $g \circ f$ 是满射；
  - 检验 $f$：$b \in Y$ 没有原像，故 **$f$ 不是满射**！

#### 练习 2 解答
- **（a）结论为假！只能保证非严格不等号 $\sup A \le \inf B$！**
  - *反例*：取 $A = (0, 1),\; B = (1, 2)$。对一切 $a \in A, b \in B$，显然有 $a < 1 < b$（严格小于！）；但 $\sup A = 1 = \inf B$，严格小于号在取确界后**塌缩成了等号**！
  - *附赠证明 $\sup A \le \inf B$*：固定任意 $b \in B$，因 $\forall a \in A,\; a < b \le b$，故 $b$ 是 $A$ 的上界，从而 $\sup A \le b$；上式对一切 $b \in B$ 成立，说明 $\sup A$ 是 $B$ 的下界，从而 $\sup A \le \inf B$。
- **（b）负号翻转会导致乘积公式失效！**
  - *反例*：取 $A = B = \{-2, -1\}$。则 $\sup A = \sup B = -1$，故 $(\sup A)(\sup B) = (-1)(-1) = 1$；但 $A \cdot B = \{1, 2, 4\}$，其上确界 $\sup(A \cdot B) = 4 \neq 1$！
  - *成立条件*：当 **$A, B \subseteq [0, +\infty)$**（两个集合所有元素均非负！）时，恒有 $\sup(A \cdot B) = (\sup A)(\sup B)$（因为非负数的不等式 $0 \le a \le \alpha,\; 0 \le b \le \beta$ 可以同向相乘得 $ab \le \alpha\beta$，且对任意逼近 $a_0 > \alpha - \delta,\; b_0 > \beta - \delta$，可借乘积连续地逼近 $\alpha\beta$）。

#### 练习 3 解答
用逆否证明法（或直接证明）：任取 $x_1, x_2 \in X$，假设 $f(x_1) = f(x_2)$，我们要证 $x_1 = x_2$。
1. 构造两个单点子集 $A_1 := \{x_1\},\; A_2 := \{x_2\}$。
2. 计算右侧交集：$f(A_1) = \{f(x_1)\}$，$f(A_2) = \{f(x_2)\}$。因为已知 $f(x_1) = f(x_2)$，故：
   $$f(A_1) \cap f(A_2) = \{f(x_1)\} \cap \{f(x_1)\} = \{f(x_1)\} \neq \emptyset$$
3. 代入题设等式 $f(A_1 \cap A_2) = f(A_1) \cap f(A_2)$，得 $f(A_1 \cap A_2) = \{f(x_1)\} \neq \emptyset$。
4. 因为空集的前像 $f(\emptyset) = \emptyset$，所以 $f(A_1 \cap A_2) \neq \emptyset$ 迫使 $A_1 \cap A_2 \neq \emptyset$，即 $\{x_1\} \cap \{x_2\} \neq \emptyset$！
5. 两个单点集的交集非空，当且仅当这两个元素相等：$x_1 = x_2$！故 $f$ 必为单射。$\blacksquare$

#### 练习 4 解答
**结论**：$\sup S = 1$，$\inf S = -1$，$S$ 既无最大值也无最小值。
- **证明 $\sup S = 1$（定理 2.6）**：
  1. **（a）上界性**：对任意 $m, n \in \mathbb{Z}_+$，有 $\frac{1}{m} \le 1$ 且 $\frac{1}{n} > 0$，故 $\frac{1}{m} - \frac{1}{n} < 1 - 0 = 1$。这同时说明 $1$ 是 $S$ 的上界且 $1 \notin S$（故无最大值）。
  2. **（b）$\varepsilon$-逼近性**：任给 $\varepsilon > 0$，由阿基米德性质（定理 2.8（3）），存在 $n_0 \in \mathbb{Z}_+$ 使得 $\frac{1}{n_0} < \varepsilon$。此时取 $m_0 = 1$，得元素 $x_0 = \frac{1}{1} - \frac{1}{n_0} = 1 - \frac{1}{n_0} \in S$，且满足 $x_0 > 1 - \varepsilon$！
  由定理 2.6（1），$\sup S = 1$。
- **证明 $\inf S = -1$**：
  注意 $S$ 关于原点完全对称！任取 $x = \frac{1}{m} - \frac{1}{n} \in S$，交换 $m, n$ 即得 $-x = \frac{1}{n} - \frac{1}{m} \in S$，因此 $-S = S$！
  由负号翻转律（定理 2.7（3）），一步直接得：
  $$\inf S = -\sup(-S) = -\sup S = -1$$
  且由 $-S = S$ 与 $1 \notin S$ 立得 $-1 \notin S$，故 $S$ 也无最小值。$\blacksquare$

#### 练习 5 解答
- **（a）下确界反三角不等式（3 行无跳步推导）**：
  $$\begin{aligned}
  \left|\inf_{x \in D} f(x) - \inf_{x \in D} g(x)\right|
  &= \left|\Bigl(-\sup_{x \in D}(-f(x))\Bigr) - \Bigl(-\sup_{x \in D}(-g(x))\Bigr)\right| && \text{（负号翻转律）} \\
  &= \left|\sup_{x \in D}(-g(x)) - \sup_{x \in D}(-f(x))\right| && \text{（整理符号）} \\
  &\le \sup_{x \in D}\bigl|(-g(x)) - (-f(x))\bigr| = \sup_{x \in D} |f(x) - g(x)| && \text{（定理 2.14（5）及 } |a-b|=|b-a|\text{）}\blacksquare
  \end{aligned}$$
- **（b）数列 $b_n = \cos\!\left(\frac{n\pi}{2}\right) + \frac{1}{n}$ 的四界精算**：
  按 $n$ 除以 $4$ 的余数分为 4 条子列（$k = 0, 1, 2, \dots$）：
  - $n = 4k + 1$（$1, 5, 9, \dots$）：$\cos = 0 \implies b_{4k+1} = \frac{1}{4k+1} \in (0, 1]$（递减趋近 $0$，首项 $b_1 = 1$）；
  - $n = 4k + 2$（$2, 6, 10, \dots$）：$\cos = -1 \implies b_{4k+2} = -1 + \frac{1}{4k+2} \in (-1, -\frac{1}{2}]$（严格递减趋近 $-1$，首项 $b_2 = -\frac{1}{2}$）；
  - $n = 4k + 3$（$3, 7, 11, \dots$）：$\cos = 0 \implies b_{4k+3} = \frac{1}{4k+3} \in (0, \frac{1}{3}]$（递减趋近 $0$）；
  - $n = 4k + 4$（$4, 8, 12, \dots$）：$\cos = +1 \implies b_{4k+4} = 1 + \frac{1}{4k+4} \in (1, \frac{5}{4}]$（严格递减趋近 $+1$，首项 $b_4 = \frac{5}{4}$）。

  对比这 4 条子列的全部数值：
  - **全局上确界 $\sup_k b_k = \max_k b_k = b_4 = \frac{5}{4} = 1.25$**（因为 $n = 4$ 支严格递减最大为 $1.25$，其余三支均 $\le 1$）；
  - **全局下确界 $\inf_k b_k = -1$**（注意取不到最小值！因为 $4k+2$ 支是 $-1 + \frac{1}{4k+2} > -1$，严格递减且对任意 $\varepsilon > 0$ 存在 $4k+2 > \frac{1}{\varepsilon}$ 使 $b_{4k+2} < -1 + \varepsilon$！）；
  - **上极限 $\limsup b_n = +1$**：对任意 $\varepsilon > 0$，由于 $\frac{1}{n} < \varepsilon$ 对所有 $n > \frac{1}{\varepsilon}$ 成立，故所有 $n > \frac{1}{\varepsilon}$ 满足 $b_n \le 1 + \frac{1}{n} < 1 + \varepsilon$（满足 P1）；同时所有 $n = 4k+4$ 满足 $b_n = 1 + \frac{1}{n} > 1 > 1 - \varepsilon$（无穷多项，满足 P2）！由定理 2.12，得 $\limsup b_n = 1$；
  - **下极限 $\liminf b_n = -1$**：因所有项满足 $b_n > -1 > -1 - \varepsilon$（满足下极限版 P1）；且对所有满足 $4k+2 > \frac{1}{\varepsilon}$ 的无穷多项有 $b_{4k+2} = -1 + \frac{1}{4k+2} < -1 + \varepsilon$（满足下极限版 P2）！由定理 2.12，得 $\liminf b_n = -1$！
  - 汇总：$\inf_k b_k = \liminf b_n = -1 \;<\; \limsup b_n = 1 \;<\; \sup_k b_k = \frac{5}{4}$！

#### 练习 6 解答
当 `SEQ_AMP_DECAY = -0.8` 时，数列变为 $a_n = (-1)^n\left(1 - \frac{0.8}{n}\right)$：
- 偶数项 $a_{2m} = 1 - \frac{0.8}{2m}$ 从 $0.6$ **严格递增**趋近 $+1$，永远小于 $1$ 但无限逼近 $1$；
- 奇数项 $a_{2m-1} = -\left(1 - \frac{0.8}{2m-1}\right)$ 从 $-0.2$ **严格递减**趋近 $-1$，永远大于 $-1$ 但无限逼近 $-1$；
- **惊人现象**：对**任意** $n \ge 1$，尾部上确界 $u_n = \sup_{k \ge n} a_k$ **恒等于 $+1$**（变成一条水平直线！），尾部下确界 $v_n = \inf_{k \ge n} a_k$ **恒等于 $-1$**（也变成一条水平直线！）！
- 因此四界中两对重合：
  $$\inf_k a_k = \liminf_{n\to\infty} a_n = -1 \;<\; \limsup_{n\to\infty} a_n = \sup_k a_k = +1$$
  而且此时全局 $\sup$ 和 $\inf$ 都**取不到最大/最小值**！

</details>
