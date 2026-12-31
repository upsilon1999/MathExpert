# 第 01 章：数理逻辑、证明方法与集合论语言

> **第 1 卷 · 数学语言、逻辑与离散基础（1 / 4）**

---

## 1. 章节导读与知识坐标

- **前置依赖**：高中数学基础（基本整数性质、不等式与基础集合直觉）。本章是整部教程的地基起点，不需要任何大学数学前置知识。
- **本章核心问题**：
  1. 为什么我们在日常自然语言里觉得“显而易见”的推理，一旦写进现代数学定理就常常出错？数学如何用一套毫无歧义的符号文法来精确陈述命题、构造严密证明？
  2. 现代数学的几乎所有对象——实数、向量空间、函数、概率事件、拓扑流形——底层都是用“集合”与“关系”搭起来的。我们如何把集合之间的复杂逻辑运算，转化成可以像数字一样加减乘除的代数对象，又如何用“等价关系”与“偏序关系”给世界做分类和排序？
- **本章知识清单**：
  - 命题逻辑、五大联结词与真值表、蕴含 $P \implies Q$ 的本质与空真性、充分/必要条件与逆否等价律；
  - 谓词逻辑、量词 $\forall, \exists, \exists!$、**多重量词顺序不可交换的几何本质**、嵌套量词的逐层否定法则；
  - 四大核心数学证明法：直接证明、逆否证明、反证法、弱数学归纳法与强数学归纳法（及良序原理）；
  - 集合论语言：空集辨析、双包含证明法、幂集、**任意指标族的交与并**、任意指标族 De Morgan 律、笛卡尔积、**指示函数 $\mathbf{1}_A$ 的代数化威力**；
  - 二元关系四大性质、**等价关系与集合划分的一一对应定理（商集）**、偏序集（Hasse 图）、最大元与极大元辨析。

---

## 2. 从已知出发：为什么高中直觉不够用了？

在高中阶段，你早已见过集合 $\{1, 2, 3\}$、充分必要条件、以及“假设不成立推出矛盾”的反证法。那么，为什么到了大学数学和现代科研论文里，仅仅把这几件东西写得更规范，就能让很多人望而却步呢？

看看下面三个在现代数学定理中随处可见的句子，感受一下它们与高中日常表达的落差：

1. **量词嵌套**：
   $$\forall \varepsilon > 0,\ \exists \delta > 0,\ \forall x, y \in D,\ |x - y| < \delta \implies |f(x) - f(y)| < \varepsilon$$
   如果把前面的 $\forall x, y \in D$ 挪到 $\exists \delta > 0$ 前面，整个命题的含义就会从“一致连续”退化成“普通连续”——**仅仅调换两个符号的位置，整条定理的强弱就天差地别**。
2. **无穷集合的交与并**：
   高中我们只算两个或三个集合的交集 $A \cap B \cap C$。但如果面对无穷多个非空开区间 $A_n = (0, \frac{1}{n})$（$n = 1, 2, 3, \dots$），每一个集合里都有无穷多个实数，那它们全部取交集 $\bigcap_{n=1}^{\infty} A_n$ 里面还剩几个数？答案竟然是**一个都不剩（空集 $\emptyset$）**！
3. **非全序的比较关系**：
   高中比大小的对象只有实数轴上的数字：任意两个实数 $a, b$，要么 $a \le b$，要么 $b \le a$。但现代数学经常要比较集合的包含关系（$\{a\}$ 和 $\{b\}$ 谁大？）、比较两个矩阵的“大小”（后面第 16 章会学到 Loewner 偏序 $\mathbf{A} \succeq \mathbf{B}$）——这时候**两个对象完全可能“互不可比”**。

本章的任务，就是把这套贯穿未来全部 57 章的**“数学通用语法”**彻底打通，让你今后看到任何一条复杂的定义或定理，都能像拆解乐高一样逐层看穿它的骨架。

---

## 3. 核心直觉与几何图像

在进入严格符号之前，我们先用三幅清晰的脑内图像锚定本章最容易让人迷糊的三个难点。

### 直觉 1：为什么“假前提 $\implies$ 假结论”竟然算真话？
把蕴含命题 $P \implies Q$（“如果 $P$，那么 $Q$”）想象成一份**具有法律效力的商业合同**：
> 老板承诺：“**如果**你本月业绩突破 100 万（$P$），**那么**我给你发 10 万奖金（$Q$）。”

什么时候老板**违约（合同为假）**？只有唯一一种情况：你真的完成了 100 万业绩（$P$ 为真），老板却赖账不发奖金（$Q$ 为假）。
如果你本月只做了 60 万（$P$ 为假），那么不管老板最后心情好发了奖金（$Q$ 为真），还是按规矩没发奖金（$Q$ 为假），老板都**没有违约**——这份合同依然是**守信（真）**的！

在数学里，这种“前提本身从未满足，因而承诺不可能被打破”的情形，称为**空真（Vacuous Truth）**。它不是文字游戏，而是保证逻辑系统严密自洽的唯一合理定义。

### 直觉 2：$\forall x\, \exists y$ 与 $\exists y\, \forall x$ 的几何天堑
想象一个二维平面上的蓝色阴影区域 $R$（图 1 左图），点 $(x, y)$ 落在阴影里就代表谓词 $P(x, y)$ 为真：
- **$\forall x,\, \exists y,\, P(x, y)$（先任选 $x$，再配一个 $y$）**：相当于你可以**根据对手给的横坐标 $x$ 临场应变**。几何上就是：**你画的每一条竖直线，都至少与蓝色区域碰到一个点**。只要对每个 $x$ 都能选出依赖 $x$ 的 $y(x)$，命题就为真。
- **$\exists y,\, \forall x,\, P(x, y)$（先锁定一个统一的 $y$，再面对所有 $x$）**：相当于你必须**提前报出一个死板的固定高度 $y_0$，且它要通吃所有 $x$**。几何上就是：**平面上必须存在一条笔直的水平线 $y = y_0$，从左到右全程待在蓝色区域里，一步都不许出界**！

显而易见，“存在一条水平线全程通吃”的要求比“每条竖线都能找到一个落脚点”**严苛得多**！这就是为什么：
$$\bigl(\exists y,\, \forall x,\, P(x, y)\bigr) \implies \bigl(\forall x,\, \exists y,\, P(x, y)\bigr)$$
永远成立，但反过来绝对不成立！

### 直觉 3：指示函数——把“集合逻辑”翻译成“0-1 开关代数”
面对复杂的集合等式（比如三四个集合反复取交、并、补、差），画韦恩图超过 3 个集合就会彻底糊成一团。数学家发明了一个极其犀利的武器——**指示函数（Indicator Function）** $\mathbf{1}_A(x)$：
- 它就像每个集合在数轴上安装的**电灯开关**：点 $x$ 在集合 $A$ 里，灯就亮（取 $1$）；点 $x$ 不在集合 $A$ 里，灯就灭（取 $0$）。
- 一旦换成开关值，**交集变成乘法**（两盏灯同时亮 $\iff \mathbf{1}_A \cdot \mathbf{1}_B = 1$），**补集变成 $1$ 减自身**（亮变灭、灭变亮 $\iff 1 - \mathbf{1}_A$）。于是，所有令人头疼的集合恒等式瞬间降维成了初中水平的多项式展开！

---

## 4. 严谨定义、核心定理与无跳步推导

### 4.1 命题逻辑与等价演算

**定义 1.1（命题，Proposition）**
一个**命题**是一个能够明确判断“真（True，记作 $\mathrm{T}$ 或 $1$）”或“假（False，记作 $\mathrm{F}$ 或 $0$）”的陈述句，且不能同时既真又假。

> 例如：“$2 + 3 = 5$”（真命题）、“存在最大素数”（假命题）都是命题；而“$x > 1$”（真假依赖未知数 $x$，它是**谓词**而非命题）或“请把门关上”（祈使句）不是命题。

由简单命题通过五大**逻辑联结词（Logical Connectives）**可以组合出复合命题：

| 符号 | 名称 | 读法 | 一句话本质 |
| :---: | :--- | :--- | :--- |
| $\neg P$ | 否定（Negation） | 非 $P$ | 真假翻转 |
| $P \land Q$ | 合取（Conjunction） | $P$ 且 $Q$ | 两者**同时为真**才为真 |
| $P \lor Q$ | 析取（Disjunction） | $P$ 或 $Q$ | **至少一个为真**即为真（数学中的“或”默认是**相容或**，两者皆真时也为真） |
| $P \implies Q$ | 蕴含（Implication） | 若 $P$ 则 $Q$ | **唯一为假**的情形：$P$ 真且 $Q$ 假 |
| $P \iff Q$ | 双条件（Biconditional） | $P$ 当且仅当 $Q$ | $P$ 与 $Q$ **真假完全一致** |

**完整真值表（Truth Table）**：

| $P$ | $Q$ | $\neg P$ | $P \land Q$ | $P \lor Q$ | $P \implies Q$ | $P \iff Q$ | $\neg P \lor Q$ | $\neg Q \implies \neg P$ |
| :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| $\mathrm{T}$ | $\mathrm{T}$ | $\mathrm{F}$ | $\mathrm{T}$ | $\mathrm{T}$ | $\mathrm{T}$ | $\mathrm{T}$ | $\mathrm{T}$ | $\mathrm{T}$ |
| $\mathrm{T}$ | $\mathrm{F}$ | $\mathrm{F}$ | $\mathrm{F}$ | $\mathrm{T}$ | $\mathrm{F}$ | $\mathrm{F}$ | $\mathrm{F}$ | $\mathrm{F}$ |
| $\mathrm{F}$ | $\mathrm{T}$ | $\mathrm{T}$ | $\mathrm{F}$ | $\mathrm{T}$ | $\mathrm{T}$ | $\mathrm{F}$ | $\mathrm{T}$ | $\mathrm{T}$ |
| $\mathrm{F}$ | $\mathrm{F}$ | $\mathrm{T}$ | $\mathrm{F}$ | $\mathrm{F}$ | $\mathrm{T}$ | $\mathrm{T}$ | $\mathrm{T}$ | $\mathrm{T}$ |

**定义 1.2（重言式、矛盾式与逻辑等价）**
- 无论其中命题变元取何真值，结果**恒为真**的复合命题称为**重言式（Tautology）**；结果**恒为假**的称为**矛盾式（Contradiction）**。
- 若两个复合命题 $A, B$ 在所有真值赋值下真假完全相同（即 $A \iff B$ 是重言式），称它们**逻辑等价（Logically Equivalent）**，记作 $A \equiv B$。

仔细观察上面真值表的最后三列，我们可以直接读出贯穿所有数学推导的四条**核心等价律**：

1. **蕴含改写律**：
   $$(P \implies Q) \equiv (\neg P \lor Q)$$
2. **蕴含否定律（反证法与举反例的唯一合法入口）**：
   $$\neg(P \implies Q) \equiv \neg(\neg P \lor Q) \equiv (P \land \neg Q)$$
   *解读*：要推翻“如果 $P$ 则 $Q$”，你必须找到一个**既满足前提 $P$，又违背结论 $Q$** 的反例！
3. **逆否等价律（Contrapositive Equivalence）**：
   $$(P \implies Q) \equiv (\neg Q \implies \neg P)$$
   - 原命题：$P \implies Q$（“$P$ 是 $Q$ 的**充分条件**，$Q$ 是 $P$ 的**必要条件**”）
   - **逆命题（Converse）**：$Q \implies P$（**与原命题不等价！** 例如 $x = 2 \implies x^2 = 4$ 为真，但逆命题 $x^2 = 4 \implies x = 2$ 在 $x=-2$ 时为假）
   - **否命题（Inverse）**：$\neg P \implies \neg Q$（**与原命题不等价**，它其实是逆命题的逆否命题！）
   - **逆否命题（Contrapositive）**：$\neg Q \implies \neg P$（**与原命题完全等价**！）
4. **逻辑 De Morgan 律（德·摩根律）**：
   $$\neg(P \land Q) \equiv (\neg P) \lor (\neg Q), \qquad \neg(P \lor Q) \equiv (\neg P) \land (\neg Q)$$
   *一句话记住*：否定号冲进括号里，“且”变“或”，“或”变“且”，每个子命题各顶一个否定号。

> 💡 **论文符号对照**：
> - 论文中常见缩写 **iff** 就是 **if and only if**（当且仅当，$\iff$）；
> - 缩写 **s.t.** 表示 **such that**（使得，有时写作冒号 `:` 或竖线 `|`）；
> - 缩写 **w.l.o.g.** 表示 **without loss of generality**（不失一般性），意思是利用对称性只证其中一种情形，其余情形换个字母完全同理。

---

### 4.2 谓词逻辑与量词操作

**定义 1.3（谓词与量词，Predicates & Quantifiers）**
含有一个或多个自由变量的陈述句 $P(x)$ 称为**谓词（Predicate）**，其中 $x$ 的取值集合 $U$ 称为**论域（Domain of Discourse）**。加上量词约束变量后，谓词才变成有明确真假的命题：
- **全称量词（Universal Quantifier）**：$\forall x \in U,\, P(x)$，意为“对论域 $U$ 中的**每一个**元素 $x$，$P(x)$ 都成立”。
- **存在量词（Existential Quantifier）**：$\exists x \in U,\, P(x)$，意为“在论域 $U$ 中**至少存在一个**元素 $x$，使得 $P(x)$ 成立”。
- **唯一存在量词（Unique Existential Quantifier）**：$\exists!\, x \in U,\, P(x)$，意为“在 $U$ 中**恰有且仅有唯一一个**元素 $x$ 使 $P(x)$ 成立”。严格展开即为：
  $$\bigl(\exists x \in U,\, P(x)\bigr) \;\land\; \bigl(\forall x_1, x_2 \in U,\, (P(x_1) \land P(x_2)) \implies x_1 = x_2\bigr)$$
  注意这两半缺一不可：前半句保证**存在性（Existence）**，后半句保证**唯一性（Uniqueness）**！

**定理 1.1（量词的否定法则 / 广义 De Morgan 律）**
对任意论域 $U$ 与谓词 $P(x)$，有：
$$\neg\bigl(\forall x \in U,\, P(x)\bigr) \equiv \exists x \in U,\, \neg P(x)$$
$$\neg\bigl(\exists x \in U,\, P(x)\bigr) \equiv \forall x \in U,\, \neg P(x)$$

*直觉理解*：如果论域是有限集 $U = \{x_1, x_2, \dots, x_n\}$，那么 $\forall x,\, P(x)$ 本质上就是一长串“且”：$P(x_1) \land P(x_2) \land \dots \land P(x_n)$；而 $\exists x,\, P(x)$ 本质上是一长串“或”：$P(x_1) \lor P(x_2) \lor \dots \lor P(x_n)$。因此，否定号冲过量词时，不过是把 De Morgan 律推广到了无穷多项——**$\forall$ 翻转为 $\exists$，$\exists$ 翻转为 $\forall$，最后把否定号推给最内层的谓词**！

> ⚠️ **易错陷阱 1：否定“带蕴含的全称命题”时，千万别把蕴含错改成另一个蕴含！**
> 论文定理几乎都长这样：$\forall x \in U,\; A(x) \implies B(x)$。
> 它的正确否定步骤必须一环扣一环：
> $$\begin{aligned}
> \neg\bigl(\forall x \in U,\, A(x) \implies B(x)\bigr)
> &\equiv \exists x \in U,\, \neg\bigl(A(x) \implies B(x)\bigr) && \text{（量词否定法则）} \\
> &\equiv \exists x \in U,\, \bigl(A(x) \land \neg B(x)\bigr) && \text{（蕴含否定律）}
> \end{aligned}$$
> 千万不能错写成 $\exists x,\; A(x) \implies \neg B(x)$！后者只要随便挑一个不满足 $A(x)$ 的 $x$ 就空真了，根本推翻不了原命题！

> ⚠️ **易错陷阱 2：空集上的全称量词恒真（空真），存在量词恒假！**
> - 命题 $\forall x \in \emptyset,\, P(x)$ 永远为**真**（因为空集里根本找不到让你抓包违约的反例 $x \in \emptyset$）；
> - 命题 $\exists x \in \emptyset,\, P(x)$ 永远为**假**（因为空集里没有任何元素可供挑选）。
> 这也是后面证明“空集是任何集合的子集 $\emptyset \subseteq A$”的严格逻辑根基。

**多重量词的逐层否定示范（读分析学论文的必备童子功）**：
回顾第 2 节开头那条令人生畏的命题（暂时把它当作一条纯逻辑公式，不必管几何含义）：
$$S:\quad \forall \varepsilon > 0,\; \exists \delta > 0,\; \forall x \in D,\; \bigl(|x - x_0| < \delta \implies |f(x) - L| < \varepsilon\bigr)$$
我们来机械、精准地写出它的否定 $\neg S$，每一步只把否定号往里推进一层：
$$\begin{aligned}
\neg S &\equiv \exists \varepsilon > 0,\; \neg\Bigl[\exists \delta > 0,\; \forall x \in D,\; \bigl(|x - x_0| < \delta \implies |f(x) - L| < \varepsilon\bigr)\Bigr] && \text{（}\forall \text{ 变 } \exists\text{）} \\
&\equiv \exists \varepsilon > 0,\; \forall \delta > 0,\; \neg\Bigl[\forall x \in D,\; \bigl(|x - x_0| < \delta \implies |f(x) - L| < \varepsilon\bigr)\Bigr] && \text{（}\exists \text{ 变 } \forall\text{）} \\
&\equiv \exists \varepsilon > 0,\; \forall \delta > 0,\; \exists x \in D,\; \neg\bigl(|x - x_0| < \delta \implies |f(x) - L| < \varepsilon\bigr) && \text{（}\forall \text{ 变 } \exists\text{）} \\
&\equiv \exists \varepsilon > 0,\; \forall \delta > 0,\; \exists x \in D,\; \bigl(|x - x_0| < \delta \;\land\; |f(x) - L| \ge \varepsilon\bigr) && \text{（蕴含否定律）}
\end{aligned}$$
你看，不需要任何死记硬背，按照机械的逻辑律推进四步，就 100% 准确地得到了“函数在 $x_0$ 处极限不是 $L$”的严格判据！

---

### 4.3 四大核心数学证明方法（含完整无跳步示范）

要证明命题 $P \implies Q$，数学家最常用的武器有四把。下面逐一剖析它们的逻辑依据，并给出完整的无跳步证明。

#### 方法一：直接证明法（Direct Proof）
- **逻辑骨架**：假设前提 $P$ 为真，利用已知定义、公理和已证定理一步步推演出 $Q$ 为真。
- **示范定理 1.2**：对任意整数 $n \in \mathbb{Z}$，若 $n$ 是奇数，则 $n^2$ 也是奇数。
  - **证明**：
    1. 假设 $n$ 是奇数。根据奇数的定义，存在整数 $k \in \mathbb{Z}$，使得 $n = 2k + 1$。
    2. 对等式两边平方，展开得：
       $$n^2 = (2k + 1)^2 = 4k^2 + 4k + 1 = 2(2k^2 + 2k) + 1$$
    3. 因为整数集对加法和乘法封闭，令 $m = 2k^2 + 2k$，则 $m \in \mathbb{Z}$。
    4. 于是 $n^2 = 2m + 1$（$m \in \mathbb{Z}$），由奇数定义可知 $n^2$ 是奇数。$\blacksquare$

#### 方法二：逆否证明法（Proof by Contrapositive）
- **逻辑骨架**：依据逆否等价律 $(P \implies Q) \equiv (\neg Q \implies \neg P)$，当从 $P$ 出发很难拆解（例如已知 $n^2$ 是偶数，直接开根号会出现无理数麻烦），但从 $\neg Q$ 出发非常顺手时，转而直接证明 $\neg Q \implies \neg P$。
- **示范定理 1.3**：对任意整数 $n \in \mathbb{Z}$，若 $n^2$ 是偶数，则 $n$ 是偶数。
  - **证明**：
    1. 原命题的逆否命题为：“若 $n$ 不是偶数（即 $n$ 是奇数），则 $n^2$ 不是偶数（即 $n^2$ 是奇数）。”
    2. 我们刚刚在定理 1.2 中已经严格证明了该逆否命题为真。
    3. 由逆否等价律 $(P \implies Q) \equiv (\neg Q \implies \neg P)$，原命题得证。$\blacksquare$

#### 方法三：反证法（Proof by Contradiction）
- **逻辑骨架**：依据重言式 $(P \implies Q) \equiv \neg(P \land \neg Q)$。先假设前提 $P$ 为真**同时**结论的否定 $\neg Q$ 也为真，由此严谨推出一个**逻辑矛盾（如 $R \land \neg R$，或违背已知公理/最简假设）**，从而说明 $P \land \neg Q$ 不可能成立，故 $Q$ 必为真。
- **示范定理 1.4（无理数的诞生）**：$\sqrt{2}$ 不是有理数（即 $\sqrt{2} \notin \mathbb{Q}$）。
  - **证明**：
    1. （反设）假设 $\sqrt{2} \in \mathbb{Q}$。根据有理数定义，存在整数 $a, b \in \mathbb{Z}$（$b \neq 0$）使得 $\sqrt{2} = \frac{a}{b}$。
    2. （约分至最简——这一步是整篇证明的暗门！）不断约去 $a, b$ 的公因数，不妨设 $\frac{a}{b}$ 已是**最简分数**，即 $\gcd(a, b) = 1$（$a$ 与 $b$ 互素，没有大于 $1$ 的公因数，特别地，$a, b$ **不能同时为偶数**）。
    3. 将 $\sqrt{2} = \frac{a}{b}$ 两边平方并同乘 $b^2$，得：
       $$a^2 = 2b^2$$
    4. 因为 $b \in \mathbb{Z}$，故 $b^2 \in \mathbb{Z}$，从而 $a^2$ 是 $2$ 的倍数，即 $a^2$ 为偶数。
    5. 由定理 1.3 可知，$a$ 必为偶数。因此存在整数 $k \in \mathbb{Z}$，使得 $a = 2k$。
    6. 将 $a = 2k$ 代入第 3 步的等式 $a^2 = 2b^2$：
       $$(2k)^2 = 2b^2 \implies 4k^2 = 2b^2 \implies b^2 = 2k^2$$
    7. 因为 $k^2 \in \mathbb{Z}$，故 $b^2$ 为偶数；再次应用定理 1.3，可知 $b$ 也是偶数。
    8. 综合第 5 步与第 7 步，$a$ 与 $b$ 都是偶数，从而 $2$ 是它们的公因数，这与第 2 步“$\gcd(a, b) = 1$”产生矛盾！
    9. 故反设不成立，即 $\sqrt{2} \notin \mathbb{Q}$。$\blacksquare$

- **示范定理 1.5（欧几里得素数无穷多定理）**：素数有无穷多个。
  - **证明**：
    1. （反设）假设素数只有有限多个，将全部素数记为 $p_1, p_2, \dots, p_m$（其中 $m \ge 1$，因为至少有素数 $2$）。
    2. 构造正整数：
       $$N = p_1 p_2 \cdots p_m + 1$$
       由于每个 $p_i \ge 2$，显然 $N \ge 3 > 1$。
    3. （调用后面定理 1.7 的存在性结论）任何大于 $1$ 的整数都至少有一个素因数，设 $q$ 是 $N$ 的一个素因数（即 $q \mid N$）。
    4. 因为假设 $p_1, \dots, p_m$ 已经包含了**所有**素数，所以 $q$ 必然等于其中某一个 $p_k$（$1 \le k \le m$）。
    5. 既然 $q = p_k$，那么 $q$ 必然整除乘积 $M = p_1 p_2 \cdots p_m$（即存在整数 $r$ 使 $M = qr$）。又由第 3 步 $q \mid N$（即存在整数 $s$ 使 $N = qs$）。
    6. 两式相减：
       $$1 = N - M = qs - qr = q(s - r)$$
       这表明 $q \mid 1$。但素数满足 $q \ge 2$，任何大于等于 $2$ 的整数都不可能整除 $1$，产生矛盾！
    7. 因此，素数不可能只有有限多个，素数必有无穷多个。$\blacksquare$

> ⚠️ **易错陷阱 3**：很多同学误以为上面构造出的 $N = p_1 \cdots p_m + 1$ **本身一定是个素数**！**这是错的！**
> 反例：$2 \times 3 \times 5 \times 7 \times 11 \times 13 + 1 = 30031 = 59 \times 509$，它是合数！欧几里得证明的高明之处在于它**根本不需要 $N$ 本身是素数**，只需要 $N$ 的任意一个素因数 $q$ 不在已知列表里即可！

#### 方法四：数学归纳法（弱归纳、强归纳与良序原理）

**公理 / 原理 1.1（自然数的良序原理，Well-Ordering Principle）**
自然数集 $\mathbb{N} = \{0, 1, 2, \dots\}$（或正整数集 $\mathbb{Z}_+$）的**任意非空子集**，都必定存在一个最小元素。

> *注意*：这个看似平平无奇的性质在实数集 $\mathbb{R}$ 或正有理数集 $\mathbb{Q}_{++}$ 上是**彻底不成立**的（例如 $(0, 1)$ 非空却没有最小元素）。正是因为自然数离散且有底，才支撑起了整个数学归纳法！

**定理 1.6（弱数学归纳法，Weak Mathematical Induction）**
设 $P(n)$ 是关于整数 $n \ge n_0$ 的谓词。如果同时满足：
1. **奠基步（Base Case）**：$P(n_0)$ 为真；
2. **归纳步（Inductive Step）**：对任意整数 $k \ge n_0$，$P(k) \implies P(k + 1)$ 为真；

那么，对一切整数 $n \ge n_0$，$P(n)$ 均为真。

**由良序原理严格证明弱归纳法（零跳步）**：
1. （反证法）假设结论不成立，即存在某些整数 $n \ge n_0$ 使 $P(n)$ 为假。定义“反例集合”：
   $$S = \{n \in \mathbb{Z} \mid n \ge n_0 \text{ 且 } P(n) \text{ 为假}\}$$
2. 由反设，$S$ 是非空集合，且其元素都有下界 $n_0$（平移 $n - n_0$ 即得 $\mathbb{N}$ 的非空子集）。由良序原理，$S$ 存在唯一最小元素，记作 $m = \min S$。
3. 因为奠基步保证 $P(n_0)$ 为真，所以 $n_0 \notin S$，从而 $m > n_0$，即 $m - 1 \ge n_0$。
4. 又因为 $m$ 是 $S$ 中**最小**的反例，比它小的 $m - 1$ 必然不在 $S$ 中，故 $P(m - 1)$ 为真。
5. 令归纳步中的 $k = m - 1 \ge n_0$，由 $P(m-1) \implies P(m)$ 可得 $P(m)$ 为真，这与 $m \in S$（$P(m)$ 为假）矛盾！
6. 故 $S = \emptyset$，即对一切 $n \ge n_0$，$P(n)$ 为真。$\blacksquare$

**定理 1.7（强数学归纳法，Strong Mathematical Induction）**
设 $P(n)$ 是关于整数 $n \ge n_0$ 的谓词。如果同时满足：
1. **奠基步**：$P(n_0)$ 为真；
2. **强归纳步**：对任意整数 $k \ge n_0$，若对**所有满足 $n_0 \le j \le k$ 的整数 $j$**，$P(j)$ 都为真，则可推出 $P(k+1)$ 为真（即 $\bigl(\forall j \in \{n_0, \dots, k\},\, P(j)\bigr) \implies P(k+1)$）；

那么，对一切整数 $n \ge n_0$，$P(n)$ 均为真。

*为什么强归纳在逻辑上并不比弱归纳“更难成立”？* 只需把辅助谓词定义为 $Q(k) := \bigl(\forall j \in \{n_0,\dots,k\},\, P(j)\bigr)$，强归纳立即等价于对 $Q(k)$ 使用弱归纳！但在写证明时，强归纳威力巨大——比如要把一个合数 $n = ab$ 拆成两个比它小的因数 $a, b$，你不知道 $a, b$ 具体是不是 $n-1$，只知道 $2 \le a, b < n$，这时候弱归纳毫无办法，**强归纳一锤定音**！

**强归纳经典完整证明（算术基本定理存在性）**：任何整数 $n \ge 2$ 都可以表示为若干个（一个或多个）素数的乘积。
- **证明**：
  1. **奠基步（$n = 2$）**：$2$ 本身是素数，可视为 $1$ 个素数的乘积，命题对 $n=2$ 成立。
  2. **强归纳假设**：设 $k \ge 2$，假设对**所有**满足 $2 \le j \le k$ 的整数 $j$，都能表示为若干素数之积。现在考察整数 $k + 1$。
  3. **分情况讨论 $k + 1$**：
     - **情形 1**：$k + 1$ 本身是素数。则它就是 $1$ 个素数的乘积，命题成立。
     - **情形 2**：$k + 1$ 是合数。由合数定义，存在整数 $a, b$ 使得 $k + 1 = a \cdot b$ 且 $2 \le a \le k$、$2 \le b \le k$。
     - 因为 $a$ 和 $b$ 都落在了区间 $[2, k]$ 内，**同时应用强归纳假设**，可知 $a$ 可写成若干素数之积 $a = p_1 \cdots p_r$，$b$ 可写成若干素数之积 $b = q_1 \cdots q_s$。
     - 两式相乘：$k + 1 = a \cdot b = p_1 \cdots p_r q_1 \cdots q_s$，依然是若干素数之积！
  4. 由强数学归纳法，对一切整数 $n \ge 2$，命题成立。$\blacksquare$

> ⚠️ **条件敏感度剖析：著名假证明——“世界上所有的马都是同一种颜色”！**
> 请亲自找出下面“归纳证明”藏在哪一行的致命漏洞：
> - *声称*：$P(n)$ = “任意 $n$ 匹马组成的集合里，所有马颜色相同”（$n \ge 1$）。
> - *奠基步（$n=1$）*：$1$ 匹马自己当然只有一种颜色，$P(1)$ 为真！
> - *“归纳步”*：假设 $P(k)$ 为真。现在任取 $k+1$ 匹马 $\{h_1, h_2, \dots, h_k, h_{k+1}\}$：
>   - 前 $k$ 匹马 $\{h_1, \dots, h_k\}$ 由归纳假设同色；
>   - 后 $k$ 匹马 $\{h_2, \dots, h_{k+1}\}$ 由归纳假设也同色；
>   - 两组共有的中间马匹 $\{h_2, \dots, h_k\}$ 把前后粘在了一起，所以 $h_1$ 和 $h_{k+1}$ 同色，全组同色！
>
> **漏洞解剖**：归纳步要求对**所有 $k \ge 1$** 都要能推到 $k+1$。但当 $k = 1$（从 $1$ 匹推到 $2$ 匹 $\{h_1, h_2\}$）时，前 $1$ 匹是 $\{h_1\}$，后 $1$ 匹是 $\{h_2\}$，**中间的交集 $\{h_2, \dots, h_k\}$ 其实是空集 $\emptyset$**！两拨马根本没有“公共的桥梁马”！
> **深刻教训**：归纳步必须对**从 $n_0$ 开始的每一个 $k$** 都无缝衔接，只要在 $k = n_0 \to n_0 + 1$ 断了一张骨牌，整条多米诺骨牌链就会彻底瘫痪！

---

### 4.4 集合论语言、任意指标族与指示函数

**定义 1.4（集合、子集、相等与幂集）**
- 集合通过**列举法**（如 $\{1, 2, 3\}$）或**描述法** $\{x \in U \mid P(x)\}$ 给出。
  > *为什么要显式声明全集 $U$？* 如果允许无限制写 $R = \{x \mid x \notin x\}$，问 $R \in R$ 是否成立就会导致 $R \in R \iff R \notin R$ 的**罗素悖论（Russell's Paradox）**。现代公理化集合论要求新集合必须从已有大集合 $U$ 中通过性质筛选出来。
- **空集（Empty Set）** $\emptyset = \{\}$ 是不含任何元素的唯一集合。
- **子集（Subset）**：$A \subseteq B \iff (\forall x,\; x \in A \implies x \in B)$。特别地，由空真性，对任意集合 $A$ 恒有 $\emptyset \subseteq A$。
- **真子集（Proper Subset）**：$A \subsetneq B \iff (A \subseteq B \land A \neq B)$。
- **集合相等（外延公理）**：
  $$A = B \iff (A \subseteq B) \land (B \subseteq A)$$
  这是证明两个集合相等的黄金标准——**双包含证明法（Double Inclusion）**：先证“任取 $x \in A$ 推出 $x \in B$”，再证“任取 $x \in B$ 推出 $x \in A$”。
- **幂集（Power Set）**：集合 $A$ 的**所有子集**构成的集合，记作 $\mathcal{P}(A) = \{S \mid S \subseteq A\}$（也常记作 $2^A$）。若有限集 $|A| = n$，则 $|\mathcal{P}(A)| = 2^n$（因为构造一个子集时，每个元素独立有“选 / 不选”$2$ 种选择，共 $2^n$ 种）。

> ⚠️ **易错陷阱 4：$\emptyset$、$\{\emptyset\}$ 与 $\{\emptyset, \{\emptyset\}\}$ 绝不是一回事！**
> - $\emptyset$ 是一个**空盒子**，里面的元素个数 $|\emptyset| = 0$；
> - $\{\emptyset\}$ 是一个**装着一个空盒子的盒子**，里面的元素个数 $|\{\emptyset\}| = 1$（它的唯一元素是 $\emptyset$）；
> - 由此可见：$\emptyset \in \{\emptyset\}$ 为**真**，$\emptyset \subseteq \{\emptyset\}$ 也为**真**（空集是任何集合的子集），但 $\emptyset = \{\emptyset\}$ 为**假**！
> - 幂集小测试：$\mathcal{P}(\emptyset) = \{\emptyset\}$（$2^0 = 1$ 个元素），$\mathcal{P}(\{\emptyset\}) = \{\emptyset, \{\emptyset\}\}$（$2^1 = 2$ 个元素）。

**定义 1.5（基本集合运算与任意指标族交并）**
设全集为 $U$，$A, B \subseteq U$：
- **并集**：$A \cup B = \{x \in U \mid x \in A \lor x \in B\}$
- **交集**：$A \cap B = \{x \in U \mid x \in A \land x \in B\}$
- **差集（相对补）**：$A \setminus B = \{x \in U \mid x \in A \land x \notin B\}$
- **补集**：$A^c = U \setminus A = \{x \in U \mid x \notin A\}$（有时记作 $\bar{A}$）
- **对称差（Symmetric Difference）**：$A \triangle B = (A \setminus B) \cup (B \setminus A) = (A \cup B) \setminus (A \cap B)$（“只在其中一个集合里的元素”）
- **笛卡尔积（Cartesian Product）**：$A \times B = \{(a, b) \mid a \in A \land b \in B\}$，元素是有序对（$(a, b) \neq (b, a)$ 当 $a \neq b$）。一般地，$n$ 重笛卡尔积 $\mathbb{R}^n = \underbrace{\mathbb{R} \times \cdots \times \mathbb{R}}_{n\text{ 次}} = \{(x_1, \dots, x_n) \mid x_i \in \mathbb{R}\}$。

现代论文中，常常需要对**无穷多个甚至不可数多个集合**同时取交、并。为此引入**指标集（Index Set）** $I$（$I$ 可以是 $\{1,\dots,n\}$、可以是 $\mathbb{N}$、甚至可以是实数区间 $(0,1)$），对每个 $i \in I$ 对应一个集合 $A_i \subseteq U$，称 $\{A_i\}_{i \in I}$ 为一个**集合族（Family of Sets）**，定义：
$$\bigcup_{i \in I} A_i := \bigl\{x \in U \;\big|\; \exists i \in I,\; x \in A_i\bigr\}$$
$$\bigcap_{i \in I} A_i := \bigl\{x \in U \;\big|\; \forall i \in I,\; x \in A_i\bigr\}$$

看一眼这两个定义！**任意并 $\bigcup$ 的灵魂是存在量词 $\exists$（只要进了一个房间就算进去）；任意交 $\bigcap$ 的灵魂是全称量词 $\forall$（必须同时待在所有房间里才算进去）！**

**定理 1.8（任意指标族的 De Morgan 律）**
设 $\{A_i\}_{i \in I}$ 是全集 $U$ 的任意非空指标族子集，则：
$$\left(\bigcup_{i \in I} A_i\right)^c = \bigcap_{i \in I} A_i^c, \qquad \left(\bigcap_{i \in I} A_i\right)^c = \bigcup_{i \in I} A_i^c$$

**完整无跳步证明（以第一式为例）**：
对任意元素 $x \in U$，我们做一系列充要等价变形（从而一次性同时完成双包含的双向证明！）：
$$\begin{aligned}
x \in \left(\bigcup_{i \in I} A_i\right)^c
&\iff \neg\left(x \in \bigcup_{i \in I} A_i\right) && \text{（补集定义）} \\
&\iff \neg\bigl(\exists i \in I,\; x \in A_i\bigr) && \text{（任意并集定义）} \\
&\iff \forall i \in I,\; \neg(x \in A_i) && \text{（定理 1.1：量词否定法则）} \\
&\iff \forall i \in I,\; x \in A_i^c && \text{（补集定义）} \\
&\iff x \in \bigcap_{i \in I} A_i^c && \text{（任意交集定义）}
\end{aligned}$$
由此对所有 $x \in U$ 都有 $x \in \text{左边} \iff x \in \text{右边}$，故两集合相等。第二式将上述步骤中的 $\exists$ 与 $\forall$ 互换，逐行同理得证。$\blacksquare$

**无穷指标族的经典惊奇——严格证明 $\bigcap_{n=1}^{\infty} (0, \frac{1}{n}) = \emptyset$**：
1. 显然 $\emptyset \subseteq \bigcap_{n=1}^{\infty} (0, \frac{1}{n})$。
2. 反向使用反证法：假设存在实数 $x \in \bigcap_{n=1}^{\infty} (0, \frac{1}{n})$。
3. 由任意交集定义，对**所有**正整数 $n \ge 1$，都有 $0 < x < \frac{1}{n}$。特别地，$x > 0$。
4. 既然 $x > 0$，则 $\frac{1}{x}$ 是一个正实数。取比 $\frac{1}{x}$ 更大的正整数 $N = \lfloor \frac{1}{x} \rfloor + 1$（实数的阿基米德性质，第 2 章会严格证明），于是 $N > \frac{1}{x}$。
5. 因为 $N > 0$ 且 $x > 0$，不等式两边同乘 $\frac{x}{N}$ 得 $x > \frac{1}{N}$，即 $x \notin (0, \frac{1}{N})$，与第 3 步“对所有 $n$ 均有 $x \in (0, \frac{1}{n})$”矛盾！
6. 故交集中不存在任何实数，即 $\bigcap_{n=1}^{\infty} (0, \frac{1}{n}) = \emptyset$。$\blacksquare$

*对比思考*：如果把开区间改为**闭区间** $B_n = [0, \frac{1}{n}]$，则 $0$ 属于每一个 $B_n$，而任何 $x < 0$ 不属于任何 $B_n$、任何 $x > 0$ 按上述完全相同的步骤必被某个 $N$ 排除，因此 $\bigcap_{n=1}^{\infty} [0, \frac{1}{n}] = \{0\}$！开闭端点一字之差，无穷交集从“非空单点”坍缩成了“空集”（这正是未来第 19 章“紧集闭区间套定理”的伏笔，详见图 1 右图）！

---

**定义 1.6（指示函数，Indicator Function）**
设 $A \subseteq U$。集合 $A$ 的**指示函数** $\mathbf{1}_A : U \to \{0, 1\}$ 定义为：
$$\mathbf{1}_A(x) := \begin{cases} 1, & x \in A, \\ 0, & x \notin A. \end{cases}$$

> 💡 **论文符号对照**：不同领域的论文可能把同一个指示函数写成 $\mathbf{1}_A(x)$、$\mathbb{I}[x \in A]$、$\mathbb{1}\{x \in A\}$ 或 $\chi_A(x)$（特征函数，在实分析中常见，注意不要与概率论中的特征函数 $\varphi_X(t)$ 混淆）。

**定理 1.9（指示函数的代数化恒等式）**
对全集 $U$ 的任意子集 $A, B$ 及任意 $x \in U$，恒有：
1. **幂等性**：$(\mathbf{1}_A(x))^2 = \mathbf{1}_A(x)$（因为 $0^2=0, 1^2=1$）；
2. **补集**：$\mathbf{1}_{A^c}(x) = 1 - \mathbf{1}_A(x)$；
3. **交集**：$\mathbf{1}_{A \cap B}(x) = \mathbf{1}_A(x) \cdot \mathbf{1}_B(x) = \min\{\mathbf{1}_A(x), \mathbf{1}_B(x)\}$；
4. **并集**：$\mathbf{1}_{A \cup B}(x) = \mathbf{1}_A(x) + \mathbf{1}_B(x) - \mathbf{1}_A(x)\mathbf{1}_B(x) = \max\{\mathbf{1}_A(x), \mathbf{1}_B(x)\}$；
5. **差集**：$\mathbf{1}_{A \setminus B}(x) = \mathbf{1}_A(x)\bigl(1 - \mathbf{1}_B(x)\bigr)$；
6. **对称差**：$\mathbf{1}_{A \triangle B}(x) = \mathbf{1}_A(x) + \mathbf{1}_B(x) - 2\mathbf{1}_A(x)\mathbf{1}_B(x) = \bigl|\mathbf{1}_A(x) - \mathbf{1}_B(x)\bigr|$。

**验证第 4 式（无需穷举表，仅用第 2、3 式与 De Morgan 律的代数演示）**：
$$\begin{aligned}
\mathbf{1}_{A \cup B}
&= 1 - \mathbf{1}_{(A \cup B)^c} && \text{（补集公式）} \\
&= 1 - \mathbf{1}_{A^c \cap B^c} && \text{（De Morgan 律）} \\
&= 1 - \mathbf{1}_{A^c}\mathbf{1}_{B^c} && \text{（交集公式）} \\
&= 1 - (1 - \mathbf{1}_A)(1 - \mathbf{1}_B) && \text{（再次应用补集公式）} \\
&= 1 - (1 - \mathbf{1}_A - \mathbf{1}_B + \mathbf{1}_A\mathbf{1}_B) && \text{（多项式展开）} \\
&= \mathbf{1}_A + \mathbf{1}_B - \mathbf{1}_A\mathbf{1}_B && \text{（化简得证）}\blacksquare
\end{aligned}$$
注意：如果对有限全集 $U$ 的所有 $x \in U$ 求和，由于 $\sum_{x \in U} \mathbf{1}_S(x) = |S|$，对上式两边同时求和立刻一步免费送出容斥原理 $|A \cup B| = |A| + |B| - |A \cap B|$！后面概率论中取数学期望 $\mathbb{E}[\mathbf{1}_A] = P(A)$ 时，这组公式更是无往不利！

---

### 4.5 二元关系、等价关系与偏序结构

在日常数学里，我们常说“$a$ 等于 $b$”“$a$ 小于等于 $b$”“$a$ 与 $b$ 模 $m$ 同余”“集合 $A$ 包含于 $B$”。所有这些“两个元素之间的关联”，在集合论里都可以用极其干净的语言统一定义。

**定义 1.7（二元关系及其四大性质）**
集合 $A$ 上的一个**二元关系（Binary Relation）** $R$，严格来说就是笛卡尔积 $A \times A$ 的一个子集：$R \subseteq A \times A$。若有序对 $(a, b) \in R$，我们常采用更直观的中缀记法，写作 $a R b$（或 $a \sim b$、$a \preceq b$）。

| 性质名称 | 严格逻辑定义（$\forall a, b, c \in A$） | 一句话大白话 |
| :--- | :--- | :--- |
| **自反性（Reflexive）** | $a R a$ | 每个元素都和自己有关系 |
| **对称性（Symmetric）** | $a R b \implies b R a$ | 双向奔赴：只要 $a$ 连着 $b$，$b$ 必连着 $a$ |
| **反对称性（Antisymmetric）** | $(a R b \land b R a) \implies a = b$ | **禁止不同元素互相指认**：若互相关联，只能是同一个元素 |
| **传递性（Transitive）** | $(a R b \land b R c) \implies a R c$ | 关系可以接力传导 |

> ⚠️ **易错陷阱 5：“反对称”绝不是“不对称”！**
> 这是初学者最高频的概念混淆点：
> - 恒等关系 $=$（即 $R = \{(a, a) \mid a \in A\}$）**既是对称的，又是反对称的**！（为什么？因为 $a = b \land b = a$ 确实能推出 $a = b$！）
> - 在集合 $\{1, 2, 3\}$ 上的关系 $R = \{(1, 2), (2, 1), (1, 3)\}$ **既不对称**（有 $(1,3)$ 无 $(3,1)$），**又不反对称**（有 $(1,2)$ 和 $(2,1)$ 但 $1 \neq 2$）！

把上面四种性质做两种最黄金的组合，就诞生了现代数学里最重要的两类结构：**等价关系**（用于“归类”）与**偏序关系**（用于“排大小”）。

#### 结构一：等价关系、等价类与商集

**定义 1.8（等价关系、等价类与商集）**
1. 若集合 $A$ 上的关系 $\sim$ 同时满足**自反性、对称性、传递性**，则称 $\sim$ 为**等价关系（Equivalence Relation）**。
2. 对任意元素 $a \in A$，所有与 $a$ 等价的元素构成的集合称为 $a$ 的**等价类（Equivalence Class）**：
   $$[a] := \{x \in A \mid x \sim a\}$$
3. 所有互异等价类构成的集合称为 $A$ 关于 $\sim$ 的**商集（Quotient Set）**，记作 $A / \!\sim \; := \{[a] \mid a \in A\}$。
4. 若集合 $A$ 的一族**非空**子集 $\{P_i\}_{i \in I}$ 满足：① **两两不相交**（$i \neq j \implies P_i \cap P_j = \emptyset$）；② **并集还原全集**（$\bigcup_{i \in I} P_i = A$），则称 $\{P_i\}_{i \in I}$ 是 $A$ 的一个**划分（Partition）**。

**定理 1.10（等价关系与集合划分基本定理）**
设 $\sim$ 是非空集合 $A$ 上的等价关系，则对任意 $a, b \in A$，有如下核心性质，且商集 $A/\!\sim$ 构成 $A$ 的一个划分：
1. $a \in [a]$（每个等价类非空）；
2. $a \sim b \iff [a] = [b]$；
3. 任意两个等价类要么**完全重合**，要么**完全不相交**（$[a] \cap [b] \neq \emptyset \implies [a] = [b]$）；
4. $\bigcup_{a \in A} [a] = A$。

**完整无跳步证明**：
1. **证明（1）**：由 $\sim$ 的**自反性**，对任意 $a \in A$ 均有 $a \sim a$，故 $a \in [a]$，从而每个等价类非空。
2. **证明（2）**：
   - （$\implies$ 方向）设 $a \sim b$，用双包含证 $[a] = [b]$：
     - 任取 $x \in [a]$，则 $x \sim a$。结合已知 $a \sim b$，由**传递性**得 $x \sim b$，即 $x \in [b]$。故 $[a] \subseteq [b]$。
     - 反向：由 $a \sim b$ 及**对称性**得 $b \sim a$。任取 $y \in [b]$，则 $y \sim b$，由**传递性**得 $y \sim a$，即 $y \in [a]$。故 $[b] \subseteq [a]$。
     - 综上，$[a] = [b]$。
   - （$\Longleftarrow$ 方向）设 $[a] = [b]$。由（1）知 $a \in [a]$，因 $[a]=[b]$ 故 $a \in [b]$，由等价类定义即得 $a \sim b$。
3. **证明（3）**：设 $[a] \cap [b] \neq \emptyset$，则存在共同元素 $c \in [a] \cap [b]$。
   - 由 $c \in [a]$ 得 $c \sim a$；由 $c \in [b]$ 得 $c \sim b$。
   - 对 $c \sim a$ 应用**对称性**得 $a \sim c$。再与 $c \sim b$ 结合应用**传递性**，得 $a \sim b$。
   - 由已证的（2），立即得 $[a] = [b]$！换言之，只要 $[a] \neq [b]$，必有 $[a] \cap [b] = \emptyset$（两两不相交）。
4. **证明（4）**：一方面每个 $[a] \subseteq A$，故 $\bigcup_{a\in A}[a] \subseteq A$；另一方面对任意 $x \in A$，由（1）知 $x \in [x] \subseteq \bigcup_{a\in A}[a]$，故 $A \subseteq \bigcup_{a\in A}[a]$。由双包含得 $\bigcup_{a\in A}[a] = A$。
5. 结合（1）（3）（4），所有互异等价类非空、两两不相交且并集等于 $A$，因此商集 $A/\!\sim$ 恰好是 $A$ 的一个划分。$\blacksquare$

> **经典例子（模 $m$ 同余）**：固定正整数 $m \ge 1$，在整数集 $\mathbb{Z}$ 上定义 $a \equiv b \pmod m \iff m \mid (a - b)$（即 $a - b$ 是 $m$ 的整数倍）。你可以验证它满足自反、对称、传递三大条件！当 $m = 3$ 时，整个无穷整数集被毫无遗漏、毫无重叠地切成 3 个“抽屉”：$[0] = \{\dots,-3,0,3,6,\dots\}$、$[1] = \{\dots,-2,1,4,7,\dots\}$、$[2] = \{\dots,-1,2,5,8,\dots\}$，商集记作 $\mathbb{Z}/3\mathbb{Z} = \{[0], [1], [2]\}$（见图 2 右上）。

#### 结构二：偏序关系、全序与最大/极大元

**定义 1.9（偏序与全序）**
1. 若集合 $A$ 上的关系 $\preceq$ 同时满足**自反性、反对称性、传递性**，则称 $\preceq$ 为**偏序关系（Partial Order）**，称二元组 $(A, \preceq)$ 为**偏序集（Partially Ordered Set，简称 Poset）**。
2. 若在偏序的基础上还满足**完全性（Totality）**：$\forall a, b \in A,\; (a \preceq b) \lor (b \preceq a)$（即任意两个元素都能分出大小），则称 $\preceq$ 为**全序（Total Order / Linear Order）**。

- **全序例子**：$(\mathbb{R}, \le)$。
- **典型偏序（非全序）例子**：
  1. 幂集上的包含关系 $(\mathcal{P}(\{a, b, c\}), \subseteq)$：$\{a\}$ 与 $\{b\}$ 既不满足 $\{a\}\subseteq\{b\}$，也不满足 $\{b\}\subseteq\{a\}$，称为**不可比（Incomparable）**（见图 2 右下 Hasse 图）；
  2. 正整数集上的整除关系 $(\mathbb{Z}_+, \mid)$：$2 \mid 6$ 但 $2$ 与 $3$ 不可比；
  3. （未来预告）对称矩阵空间上的 Loewner 偏序 $\mathbf{A} \succeq \mathbf{B}$（定义为 $\mathbf{A} - \mathbf{B}$ 半正定），两个矩阵同样经常互不可比！

**定义 1.10（最大元、极大元、上界与最小上界）**
设 $(A, \preceq)$ 是偏序集，$S \subseteq A$ 是其子集：
- **最大元（Greatest / Maximum Element）** $g \in S$：对**所有** $x \in S$，均有 $x \preceq g$（它是 $S$ 里绝对的“武林盟主”，若存在必唯一，由反对称性直接保证！）。
- **极大元（Maximal Element）** $m \in S$：$S$ 中**没有比它严格更大的元素**，即 $\forall x \in S,\; (m \preceq x \implies x = m)$（它是“山大王”：没人能压过它，但可能和别的山大王互不可比！）。
- **上界（Upper Bound）** $u \in A$：对所有 $x \in S$，均有 $x \preceq u$（注意 $u$ **不要求属于 $S$**，只要在大集合 $A$ 里即可！）。
- **最小上界（Least Upper Bound）**：所有上界组成的集合中的最小元——下一章它在实数集 $(\mathbb{R}, \le)$ 中就会闪亮登场，它的名字正是论文里无处不在的 **上确界 $\sup S$**！

> ⚠️ **易错陷阱 6：最大元 vs 极大元的经典反例**
> 在偏序集 $(\mathcal{P}(\{a,b,c\}), \subseteq)$ 中，取子集 $S = \{\emptyset, \{a\}, \{b\}, \{c\}, \{a,b\}, \{a,c\}\}$（故意挖掉 $\{b,c\}$ 和 $\{a,b,c\}$）：
> - $S$ 中有**两个极大元**：$\{a,b\}$ 和 $\{a,c\}$（$S$ 里没人真包含它们）；
> - 但 $S$ **没有最大元**（因为 $\{a,b\}$ 并没有包含 $\{a,c\}$，反之亦然）！
> 在全序集（如 $\mathbb{R}$）中，最大元与极大元完全等价；但在一般偏序集里，**最大元必唯一且必为极大元，但极大元可以有多个且未必是最大元**！

---

## 5. 经典手算例题精讲

### 例题 1.1（数学归纳法完整推导与代数检验）
**题目**：用数学归纳法严格证明，对任意正整数 $n \ge 1$，平方和公式成立：
$$1^2 + 2^2 + \dots + n^2 = \frac{n(n+1)(2n+1)}{6}$$

**完整手推解答**：
设谓词 $P(n)$ 为“$\sum_{i=1}^n i^2 = \frac{n(n+1)(2n+1)}{6}$”。
1. **奠基步（$n = 1$）**：
   - 左边 $= 1^2 = 1$；
   - 右边 $= \frac{1 \times (1+1) \times (2\times 1 + 1)}{6} = \frac{1 \times 2 \times 3}{6} = 1$。
   - 左边 $=$ 右边，故 $P(1)$ 成立。
2. **归纳假设**：任取正整数 $k \ge 1$，假设 $P(k)$ 成立，即：
   $$\sum_{i=1}^k i^2 = \frac{k(k+1)(2k+1)}{6}$$
3. **归纳步（证明 $P(k+1)$ 成立）**：
   从 $P(k+1)$ 的左边出发，拆出最后一项 $(k+1)^2$，再代入归纳假设：
   $$\begin{aligned}
   \sum_{i=1}^{k+1} i^2
   &= \left(\sum_{i=1}^{k} i^2\right) + (k+1)^2 && \text{（拆出第 } k+1 \text{ 项）} \\
   &= \frac{k(k+1)(2k+1)}{6} + (k+1)^2 && \text{（代入归纳假设 } P(k)\text{）} \\
   &= \frac{(k+1)\bigl[k(2k+1) + 6(k+1)\bigr]}{6} && \text{（提取公因式 } \frac{k+1}{6}\text{）} \\
   &= \frac{(k+1)(2k^2 + 7k + 6)}{6} && \text{（展开中括号内二次式）} \\
   &= \frac{(k+1)(k+2)(2k+3)}{6} && \text{（十字相乘因式分解）} \\
   &= \frac{(k+1)\bigl((k+1)+1\bigr)\bigl(2(k+1)+1\bigr)}{6} && \text{（写成 } n=k+1 \text{ 的标准形式）}
   \end{aligned}$$
   故 $P(k+1)$ 成立。
4. 由弱数学归纳法，公式对一切正整数 $n \ge 1$ 成立。$\blacksquare$

---

### 例题 1.2（用指示函数代数法三行秒杀复杂集合等式）
**题目**：利用指示函数严格证明对称差的结合律：对任意集合 $A, B, C \subseteq U$，有
$$(A \triangle B) \triangle C = A \triangle (B \triangle C)$$
*（提示：若硬拆集合定义或画 8 块区域的韦恩图会非常繁琐，看看指示函数有多优雅！）*

**完整手推解答**：
只需证明对任意 $x \in U$，两边的指示函数恒相等：$\mathbf{1}_{(A \triangle B) \triangle C}(x) = \mathbf{1}_{A \triangle (B \triangle C)}(x)$。
由定理 1.9 第 6 式，任意两个集合 $X, Y$ 的对称差满足：
$$\mathbf{1}_{X \triangle Y} = \mathbf{1}_X + \mathbf{1}_Y - 2\mathbf{1}_X\mathbf{1}_Y$$
为书写清晰，简记 $a = \mathbf{1}_A(x),\; b = \mathbf{1}_B(x),\; c = \mathbf{1}_C(x)$。
1. **展开左边**（先令 $X = A \triangle B,\; Y = C$）：
   $$\begin{aligned}
   \mathbf{1}_{(A \triangle B) \triangle C}(x)
   &= \mathbf{1}_{A \triangle B}(x) + c - 2\,\mathbf{1}_{A \triangle B}(x) \cdot c \\
   &= (a + b - 2ab) + c - 2(a + b - 2ab)c \\
   &= a + b + c - 2ab - 2ac - 2bc + 4abc
   \end{aligned}$$
2. **观察结果对称性（或直接展开右边）**：
   同理令 $X = A,\; Y = B \triangle C$：
   $$\begin{aligned}
   \mathbf{1}_{A \triangle (B \triangle C)}(x)
   &= a + (b + c - 2bc) - 2a(b + c - 2bc) \\
   &= a + b + c - 2ab - 2ac - 2bc + 4abc
   \end{aligned}$$
3. 对一切 $x \in U$，左右两边的指示函数完全相等，故对任意 $x \in U$ 有 $x \in (A \triangle B) \triangle C \iff x \in A \triangle (B \triangle C)$，即 $(A \triangle B) \triangle C = A \triangle (B \triangle C)$。$\blacksquare$

*进阶洞察*：如果你注意到 $a, b, c \in \{0, 1\}$ 时，$a + b - 2ab \equiv (a + b) \pmod 2$（正是模 2 加法 / 异或 XOR！），那么对称差的结合律本质上就是“整数加法在模 2 意义下的结合律”！

---

### 例题 1.3（验证抽象等价关系并求商集的几何意义）
**题目**：在挖去原点的二维平面 $A = \mathbb{R}^2 \setminus \{(0, 0)\}$ 上定义关系 $\sim$：
$$(x_1, y_1) \sim (x_2, y_2) \iff \exists \lambda \in \mathbb{R} \setminus \{0\},\; (x_2, y_2) = (\lambda x_1, \lambda y_1)$$
（1）严格证明 $\sim$ 是 $A$ 上的等价关系；
（2）如果把条件中“$\lambda \in \mathbb{R} \setminus \{0\}$”改成“$\lambda \in \mathbb{R}$”（允许 $\lambda = 0$），还是等价关系吗？
（3）描述等价类 $[(x, y)]$ 与商集 $A/\!\sim$ 的几何图像。

**完整手推解答**：
1. **逐条检验等价关系三公理**（设 $\mathbf{u}=(x_1,y_1), \mathbf{v}=(x_2,y_2), \mathbf{w}=(x_3,y_3) \in A$）：
   - **自反性**：取 $\lambda = 1 \in \mathbb{R}\setminus\{0\}$，显然 $(x_1, y_1) = (1\cdot x_1, 1\cdot y_1)$，故 $\mathbf{u} \sim \mathbf{u}$。
   - **对称性**：设 $\mathbf{u} \sim \mathbf{v}$，则存在 $\lambda \in \mathbb{R}\setminus\{0\}$ 使 $(x_2, y_2) = (\lambda x_1, \lambda y_1)$。因为 $\lambda \neq 0$，其倒数 $\lambda^{-1} = \frac{1}{\lambda} \in \mathbb{R}\setminus\{0\}$ 存在，两边同乘 $\lambda^{-1}$ 得 $(x_1, y_1) = (\lambda^{-1} x_2, \lambda^{-1} y_2)$，故 $\mathbf{v} \sim \mathbf{u}$。
   - **传递性**：设 $\mathbf{u} \sim \mathbf{v}$ 且 $\mathbf{v} \sim \mathbf{w}$，则存在 $\lambda, \mu \in \mathbb{R}\setminus\{0\}$ 使 $\mathbf{v} = \lambda \mathbf{u}$ 且 $\mathbf{w} = \mu \mathbf{v}$。代入得 $\mathbf{w} = \mu(\lambda \mathbf{u}) = (\mu\lambda)\mathbf{u}$。因为两非零实数之积 $\mu\lambda \neq 0$，故 $\mathbf{u} \sim \mathbf{w}$。
   - 三条全部满足，$\sim$ 是等价关系！$\blacksquare$
2. **条件敏感度剖析（若允许 $\lambda = 0$ 且全集含原点）**：
   若 $\lambda$ 可取 $0$，则对任意非零点 $(1, 0)$ 与原点 $(0, 0)$，取 $\lambda = 0$ 有 $(0,0) = 0\cdot(1,0)$，即 $(1,0) \sim (0,0)$；但不存在任何实数 $\mu$ 使 $(1,0) = \mu\cdot(0,0)$，故 $(0,0) \not\sim (1,0)$，**对称性彻底崩塌**！若把原点也放进来且要求 $\lambda\neq 0$，原点只能独自成一个孤立类；只有挖去原点并要求 $\lambda \neq 0$，才能构造出优美的几何商空间！
3. **几何图像**：固定非零点 $(x, y)$，集合 $\{(\lambda x, \lambda y) \mid \lambda \neq 0\}$ 恰好是**穿过原点与 $(x, y)$ 的整条直线（挖去原点）**！因此商集 $A/\!\sim$ 的每一个“点”，就是平面上穿过原点的一条**方向直线**（在几何学中，这个商集大名鼎鼎，叫做**一维实射影空间 $\mathbb{R}P^1$**！）。

---

## 6. Python 可视化与数值/符号验证

本节使用 `mathexpert` 环境中的 `matplotlib` 与 `sympy`，做两件极其直观的事：
1. **符号验证**：用 `SymPy` 逻辑引擎穷举验证逆否律、De Morgan 律、蕴含转化、反证法依据，并自动找出“原命题与逆命题不等价”的反例赋值；
2. **双图可视化**：
   - 图 1 直观呈现**量词顺序陷阱**（$\forall x\,\exists y$ 每条竖线选点 vs $\exists y\,\forall x$ 水平线通吃越界）与**无穷指标族开/闭区间交集坍缩**；
   - 图 2 直观呈现**指示函数 0-1 代数波形**、**等价关系的无重叠划分（$\mathbb{Z}/3\mathbb{Z}$）**以及**偏序集 $(\mathcal{P}(\{a,b,c\}),\subseteq)$ 的 Hasse 图**。

![第 01 章核心直觉（一）：量词顺序与无穷集合族](../assets/ch01_quantifiers_and_sets.png)

![第 01 章核心直觉（二）：指示函数与等价/偏序关系](../assets/ch01_indicator_and_relations.png)

完整可运行代码已保存至 [`scripts/ch01_logic_sets.py`](../scripts/ch01_logic_sets.py)，你可以在本地运行并修改顶部的 `BAND_HALF_WIDTH`、`INTERVAL_A`、`INTERVAL_B` 等参数亲自实验：

```python
"""
第 01 章配套脚本：数理逻辑、量词顺序、无穷指标族、指示函数与二元关系可视化及符号验证。
运行命令：conda run -n mathexpert python scripts/ch01_logic_sets.py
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
BAND_HALF_WIDTH = 0.40      # 谓词 |y - x| <= BAND_HALF_WIDTH 的带状半宽（试试改成 1.2！）
X_DOMAIN = (-1.0, 1.0)      # x 的论域区间 [-1, 1]
Y_DOMAIN = (-1.5, 1.5)      # y 的论域区间 [-1.5, 1.5]
NUM_INTERVALS = 8           # 右图展示的指标族前 N 个区间
INTERVAL_A = (1.0, 4.0)     # 指示函数示例集合 A = [1.0, 4.0]
INTERVAL_B = (2.5, 5.0)     # 指示函数示例集合 B = [2.5, 5.0]
# ==============================================================================


def verify_logic_with_sympy() -> None:
    """使用 SymPy 符号逻辑引擎穷举验证核心逻辑等价律。"""
    P, Q, R = sp.symbols("P Q R")

    identities = [
        ("蕴含等价式: (P -> Q) <=> (~P | Q)", sp.Equivalent(sp.Implies(P, Q), sp.Not(P) | Q)),
        ("逆否等价律: (P -> Q) <=> (~Q -> ~P)", sp.Equivalent(sp.Implies(P, Q), sp.Implies(sp.Not(Q), sp.Not(P)))),
        ("De Morgan 律 1: ~(P & Q) <=> (~P | ~Q)", sp.Equivalent(sp.Not(P & Q), sp.Not(P) | sp.Not(Q))),
        ("De Morgan 律 2: ~(P | Q) <=> (~P & ~Q)", sp.Equivalent(sp.Not(P | Q), sp.Not(P) & sp.Not(Q))),
        ("反证法依据: (P -> Q) <=> ~((P & ~Q))", sp.Equivalent(sp.Implies(P, Q), sp.Not(P & sp.Not(Q)))),
        ("分配律: P & (Q | R) <=> (P & Q) | (P & R)", sp.Equivalent(P & (Q | R), (P & Q) | (P & R))),
    ]

    print("=" * 68)
    print("SymPy 逻辑重言式（Tautology）穷举符号验证：")
    print("=" * 68)
    for name, expr in identities:
        # 若 ~(expr) 不可满足（无任何反例赋值），则 expr 必为重言式
        is_tautology = not sp.satisfiable(sp.Not(expr))
        status = "恒真 (Tautology)" if is_tautology else "非恒真"
        print(f"  [OK] {name:<44s} -> {status}")

    # 验证反例：逆命题 (Q -> P) 与原命题 (P -> Q) 不等价
    converse_eq = sp.Equivalent(sp.Implies(P, Q), sp.Implies(Q, P))
    counterexample = sp.satisfiable(sp.Not(converse_eq))
    print("-" * 68)
    print(f"  [反例验证] 原命题 (P -> Q) 与逆命题 (Q -> P) 等价吗？否！反例赋值: {counterexample}")
    print("=" * 68)


def plot_quantifiers_and_indexed_sets() -> None:
    """绘制图 1：量词顺序几何直觉 & 无穷指标族交集对比。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.6))

    # ---------- 左图：∀x∃y vs ∃y∀x ----------
    xs = np.linspace(X_DOMAIN[0], X_DOMAIN[1], 300)
    y_lower = xs - BAND_HALF_WIDTH
    y_upper = xs + BAND_HALF_WIDTH

    # 满足谓词 P(x, y): |y - x| <= BAND_HALF_WIDTH 的区域
    ax1.fill_between(
        xs, y_lower, y_upper,
        color=PALETTE["blue"], alpha=0.22,
        label=rf"满足区域 $P(x,y): |y - x| \leq {BAND_HALF_WIDTH}$"
    )
    ax1.plot(xs, y_lower, color=PALETTE["blue"], linewidth=1.6)
    ax1.plot(xs, y_upper, color=PALETTE["blue"], linewidth=1.6)

    # ∀x ∃y：每条竖线 x0 上总能选到 y = x0 落在蓝色区域内
    for i, x0 in enumerate([-0.8, -0.25, 0.35, 0.85]):
        ax1.axvline(x0, color=PALETTE["green"], linestyle=":", linewidth=1.3, alpha=0.85)
        ax1.scatter(
            [x0], [x0], color=PALETTE["green"], s=58, zorder=5,
            label=r"$\forall x\,\exists y$：每条竖线都能找到 $y=x$（真）" if i == 0 else None
        )

    # ∃y ∀x：固定水平线 y=0 在左右两侧越界（事实上当半宽 < 1 时任何水平线都会越界！）
    y_const = 0.0
    ax1.axhline(
        y_const, color=PALETTE["red"], linestyle="--", linewidth=2.0,
        label=r"$\exists y\,\forall x$：固定水平线 $y=0$ 在两侧越界（假）"
    )
    ax1.scatter([-0.85, 0.85], [y_const, y_const], color=PALETTE["red"], marker="x", s=95, linewidths=2.4, zorder=6)
    ax1.annotate(
        "越界反例\n$|-0.85 - 0| > 0.4$",
        xy=(-0.85, 0.0), xytext=(-0.97, 0.82),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.4),
        fontsize=9.5, color=PALETTE["red"],
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor=PALETTE["red"], alpha=0.9)
    )

    ax1.set_xlim(X_DOMAIN[0] - 0.12, X_DOMAIN[1] + 0.12)
    ax1.set_ylim(Y_DOMAIN[0], Y_DOMAIN[1])
    ax1.set_xlabel("$x \\in [-1, 1]$")
    ax1.set_ylabel("$y \\in [-1.5, 1.5]$")
    ax1.set_title("量词顺序的几何本质：竖线选点 vs 水平通吃")
    ax1.legend(loc="lower right", fontsize=9.0)

    # ---------- 右图：无穷指标族交集对比 ∩(0, 1/n) = ∅ vs ∩[0, 1/n] = {0} ----------
    ns = np.arange(1, NUM_INTERVALS + 1)
    y_positions = [NUM_INTERVALS - idx for idx in range(NUM_INTERVALS)]

    for y_pos, n in zip(y_positions, ns):
        ax2.plot([0.0, 1.0 / n], [y_pos, y_pos], color=PALETTE["blue"], linewidth=3.4, solid_capstyle="butt")
        ax2.scatter([0.0, 1.0 / n], [y_pos, y_pos], facecolors="white", edgecolors=PALETTE["blue"], s=56, linewidths=1.9, zorder=5)

    ax2.set_yticks(y_positions)
    ax2.set_yticklabels([rf"$A_{{{n}}} = (0, \frac{{1}}{{{n}}})$" for n in ns], fontsize=9.8)

    ax2.axvline(0.0, color=PALETTE["red"], linestyle="--", linewidth=1.6, alpha=0.85)
    ax2.annotate(
        r"任意 $x > 0$ 终将被 $1/n < x$ 甩在外面！" + "\n" +
        r"开区间族：$\cap_{n=1}^{\infty}(0, \frac{1}{n}) = \emptyset$" + "\n" +
        r"若含端点 $0$：$\cap_{n=1}^{\infty}[0, \frac{1}{n}] = \{0\}$",
        xy=(0.0, 1.0), xytext=(0.42, 1.35),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.6),
        fontsize=9.6, color=PALETTE["dark"], linespacing=1.55,
        bbox=dict(boxstyle="round,pad=0.45", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.96)
    )

    x_test = 0.22
    ax2.axvline(x_test, color=PALETTE["orange"], linestyle=":", linewidth=1.8)
    ax2.scatter([x_test], [NUM_INTERVALS - 4], color=PALETTE["orange"], marker="x", s=95, linewidths=2.4, zorder=6)
    ax2.annotate(
        "$x_0 = 0.22$\n($n\\geq 5$ 即被甩出区间外)",
        xy=(x_test, NUM_INTERVALS - 4), xytext=(0.48, NUM_INTERVALS - 3.6),
        arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.5),
        fontsize=9.3, color=PALETTE["orange"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="white", edgecolor=PALETTE["orange"], alpha=0.95)
    )

    ax2.set_xlim(-0.06, 1.12)
    ax2.set_ylim(0.3, NUM_INTERVALS + 0.7)
    ax2.set_xlabel("实数轴 $x$")
    ax2.set_title("无穷指标族交集：每个集合非空，交集却可为空！")

    fig.suptitle("第 01 章核心直觉（一）：量词不可任意交换与无穷集合族的陷阱", fontsize=14, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch01_quantifiers_and_sets.png")
    plt.close(fig)


def plot_indicator_and_relations() -> None:
    """绘制图 2：指示函数代数化集合运算 & 等价划分 vs 偏序 Hasse 图。"""
    apply_style()
    fig = plt.figure(figsize=(13.8, 6.0))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.08, 1.0], wspace=0.22)

    # ---------- 左半部分：指示函数五层波形 ----------
    sub_gs = gs[0].subgridspec(5, 1, hspace=0.38)
    x = np.linspace(0.0, 6.0, 1200)
    ind_a = ((x >= INTERVAL_A[0]) & (x <= INTERVAL_A[1])).astype(float)
    ind_b = ((x >= INTERVAL_B[0]) & (x <= INTERVAL_B[1])).astype(float)

    # 严格按定理 1.9 的代数恒等式计算
    ind_inter = ind_a * ind_b                    # 1_{A ∩ B} = 1_A * 1_B
    ind_union = ind_a + ind_b - ind_a * ind_b    # 1_{A ∪ B} = 1_A + 1_B - 1_A * 1_B
    ind_symdiff = np.abs(ind_a - ind_b)          # 1_{A △ B} = |1_A - 1_B|

    panels = [
        (ind_a, PALETTE["blue"], rf"$\mathbf{{1}}_A(x)$，$A = [{INTERVAL_A[0]}, {INTERVAL_A[1]}]$"),
        (ind_b, PALETTE["orange"], rf"$\mathbf{{1}}_B(x)$，$B = [{INTERVAL_B[0]}, {INTERVAL_B[1]}]$"),
        (ind_inter, PALETTE["green"], r"交集 $\mathbf{1}_{A\cap B} = \mathbf{1}_A \cdot \mathbf{1}_B$"),
        (ind_union, PALETTE["purple"], r"并集 $\mathbf{1}_{A\cup B} = \mathbf{1}_A + \mathbf{1}_B - \mathbf{1}_A\mathbf{1}_B$"),
        (ind_symdiff, PALETTE["red"], r"对称差 $\mathbf{1}_{A\triangle B} = |\mathbf{1}_A - \mathbf{1}_B|$"),
    ]

    for i, (y_vals, color, title) in enumerate(panels):
        ax = fig.add_subplot(sub_gs[i])
        ax.step(x, y_vals, where="mid", color=color, linewidth=2.2)
        ax.fill_between(x, 0, y_vals, step="mid", color=color, alpha=0.22)
        ax.set_ylim(-0.15, 1.52)
        ax.set_xlim(0.0, 6.0)
        ax.set_yticks([0, 1])
        ax.text(0.12, 1.15, title, fontsize=9.8, fontweight="bold", color=PALETTE["dark"])
        if i < len(panels) - 1:
            ax.set_xticklabels([])
        else:
            ax.set_xlabel("实数轴 $x$")
        if i == 0:
            ax.set_title("指示函数：把集合逻辑翻译为 0-1 代数运算", fontsize=12, fontweight="bold", pad=10)

    # ---------- 右半部分：等价划分 & 偏序 Hasse 图 ----------
    right_gs = gs[1].subgridspec(2, 1, height_ratios=[0.80, 1.38], hspace=0.28)

    ax_eq = fig.add_subplot(right_gs[0])
    ax_eq.axis("off")
    ax_eq.set_xlim(0, 9.8)
    ax_eq.set_ylim(0, 3.3)
    ax_eq.set_title("等价关系（模 3 同余）：集合被无重叠地切分为等价类", fontsize=11.5, fontweight="bold", pad=6)

    for label, sub, x0, col in [
        ("[0] = {0, 3, 6}", "余数 0", 0.25, PALETTE["blue"]),
        ("[1] = {1, 4, 7}", "余数 1", 3.55, PALETTE["orange"]),
        ("[2] = {2, 5, 8}", "余数 2", 6.85, PALETTE["green"]),
    ]:
        ax_eq.add_patch(FancyBboxPatch((x0, 0.85), 2.70, 1.85, boxstyle="round,pad=0.10,rounding_size=0.20", facecolor=col, edgecolor=col, alpha=0.16, linewidth=1.8))
        ax_eq.add_patch(FancyBboxPatch((x0, 0.85), 2.70, 1.85, boxstyle="round,pad=0.10,rounding_size=0.20", facecolor="none", edgecolor=col, linewidth=1.8))
        ax_eq.text(x0 + 1.35, 2.02, label, ha="center", va="center", fontsize=10.3, fontweight="bold", color=PALETTE["dark"])
        ax_eq.text(x0 + 1.35, 1.28, sub, ha="center", va="center", fontsize=9.2, color=col)

    ax_eq.text(4.9, 0.22, r"商集 $\mathbb{Z}/3\mathbb{Z} = \{[0], [1], [2]\}$：两两不相交，并集还原全集", ha="center", fontsize=9.3, color=PALETTE["gray"])

    ax_po = fig.add_subplot(right_gs[1])
    ax_po.axis("off")
    ax_po.set_xlim(-2.45, 2.45)
    ax_po.set_ylim(-0.48, 3.72)
    ax_po.set_title(r"偏序关系 $(\mathcal{P}(\{a,b,c\}), \subseteq)$ 的 Hasse 图（含不可比元素）", fontsize=11.5, fontweight="bold", pad=6)

    nodes = {
        "empty": (0.0, 0.0, r"$\emptyset$"),
        "a": (-1.55, 1.05, r"$\{a\}$"),
        "b": (0.0, 1.05, r"$\{b\}$"),
        "c": (1.55, 1.05, r"$\{c\}$"),
        "ab": (-1.55, 2.15, r"$\{a,b\}$"),
        "ac": (0.0, 2.15, r"$\{a,c\}$"),
        "bc": (1.55, 2.15, r"$\{b,c\}$"),
        "abc": (0.0, 3.25, r"$\{a,b,c\}$"),
    }
    edges = [
        ("empty", "a"), ("empty", "b"), ("empty", "c"),
        ("a", "ab"), ("a", "ac"), ("b", "ab"), ("b", "bc"), ("c", "ac"), ("c", "bc"),
        ("ab", "abc"), ("ac", "abc"), ("bc", "abc"),
    ]
    for u, v in edges:
        ax_po.plot([nodes[u][0], nodes[v][0]], [nodes[u][1], nodes[v][1]], color=PALETTE["gray"], linewidth=1.5, zorder=1)

    ax_po.plot([-1.12, -0.40], [1.05, 1.05], color=PALETTE["red"], linestyle=":", linewidth=2.0, zorder=2)
    ax_po.text(-0.76, 1.17, "不可比!", ha="center", va="bottom", fontsize=8.8, color=PALETTE["red"], fontweight="bold",
               bbox=dict(boxstyle="round,pad=0.18", facecolor="#fff5f5", edgecolor=PALETTE["red"], lw=0.9))

    for key, (nx, ny, text) in nodes.items():
        node_color = PALETTE["teal"] if key in ("empty", "abc") else PALETTE["blue"]
        ax_po.text(nx, ny, text, ha="center", va="center", fontsize=9.2, fontweight="bold", color=PALETTE["dark"], zorder=4,
                   bbox=dict(boxstyle="round,pad=0.35,rounding_size=0.45", facecolor="white", edgecolor=node_color, linewidth=1.9))

    fig.suptitle("第 01 章核心直觉（二）：指示函数代数化与等价划分 / 偏序结构", fontsize=14, fontweight="bold", y=0.99)
    save_fig(fig, "ch01_indicator_and_relations.png")
    plt.close(fig)


if __name__ == "__main__":
    verify_logic_with_sympy()
    plot_quantifiers_and_indexed_sets()
    plot_indicator_and_relations()
```

---

## 7. 本章小结与分级刻意练习

### 核心脉络与 4 条记忆锚点
1. **逻辑是无歧义的文法**：$P \implies Q$ 仅在“真前提出假结论”时为假；它的等价替身是逆否命题 $\neg Q \implies \neg P$，而它的否定（举反例）则是 $P \land \neg Q$。
2. **量词顺序决定生死**：$\forall x\,\exists y$ 允许 $y$ 随 $x$ 应变（每条竖线选一点），$\exists y\,\forall x$ 要求固定 $y$ 通吃全部 $x$（一条水平线横穿全程）；否定号穿过量词时 $\forall \leftrightarrow \exists$ 逐层翻转。
3. **无穷集合与指示函数**：$\bigcup$ 是存在量词 $\exists$，$\bigcap$ 是全称量词 $\forall$；每个非空集合取无穷交仍可能变成空集；指示函数 $\mathbf{1}_A$ 把一切集合运算转成了 0-1 代数运算。
4. **分类靠等价，排序靠偏序**：自反+对称+传递 = 等价关系（把集合无重叠切分成商集划分）；自反+反对称+传递 = 偏序（允许不可比元素，必须严格区分“唯一的最大元”与“可以不唯一的极大元”）。

---

### 分级刻意练习

#### 🟢 概念辨析与反例构造题
1. **量词否定实战**：写出下面命题的严格否定（不要在最外层留 $\neg$ 符号），并判断原命题在实数域 $\mathbb{R}$ 上是真还是假：
   $$\exists M > 0,\; \forall x \in \mathbb{R},\; \bigl(x^2 > M \implies x > 10\bigr)$$
2. **集合与反例**：
   - （a）判断正误并说明理由：若 $A \cup B = A \cup C$，则一定有 $B = C$ 吗？若同时还知道 $A \cap B = A \cap C$ 呢？
   - （b）构造一个非空集合 $A$ 上的二元关系 $R$，使其**同时满足对称性与传递性，但不满足自反性**！（*提示：别被那句常见的伪证明“由 $aRb$ 和对称得 $bRa$，再由传递得 $aRa$”骗了——仔细看那个伪证明偷偷假设了什么前提！*）

#### 🟡 计算与手推证明题
3. **反证法硬核练习**：模仿 $\sqrt{2} \notin \mathbb{Q}$ 的证明，完整、无跳步地证明 $\sqrt{3} \notin \mathbb{Q}$。（*提示：先用逆否法证引理“若 $3 \mid n^2$，则 $3 \mid n$”，讨论 $n = 3k+1$ 与 $n = 3k+2$！*）
4. **强归纳法（邮票 / 整数分解经典题）**：证明对任意整数 $n \ge 8$，总存在非负整数 $a, b \in \mathbb{N}$ 使得 $n = 3a + 5b$。（*思考：奠基步需要验证几个连续的初始值？为什么？*）
5. **集合分布与指示函数证明**：使用指示函数代数法，证明三集合容斥公式的指示函数恒等式：
   $$\mathbf{1}_{A \cup B \cup C} = \mathbf{1}_A + \mathbf{1}_B + \mathbf{1}_C - \mathbf{1}_{A\cap B} - \mathbf{1}_{B\cap C} - \mathbf{1}_{A\cap C} + \mathbf{1}_{A\cap B\cap C}$$

#### 🔵 Python 探索与验证题
6. 修改 [`scripts/ch01_logic_sets.py`](../scripts/ch01_logic_sets.py) 中的 `BAND_HALF_WIDTH`：
   - 当论域为 $x \in [-1, 1]$ 且谓词为 $|y - x| \le c$ 时，求**临界半宽 $c^*$**，使得当 $c \ge c^*$ 时，“$\exists y \in [-1.5, 1.5],\, \forall x \in [-1, 1],\, |y - x| \le c$”恰好由**假**翻转为**真**？
   - 把 `BAND_HALF_WIDTH` 改成你的临界值 $c^*$ 重跑脚本，从几何图像上亲眼确认那条“通吃水平线”恰好出现！

---

<details>
<summary><strong>点击查看全部练习的分步参考解答（请先独立思考后再展开）</strong></summary>

#### 练习 1 解答
- **逐层否定**：
  $$\begin{aligned}
  &\neg\Bigl[\exists M > 0,\; \forall x \in \mathbb{R},\; \bigl(x^2 > M \implies x > 10\bigr)\Bigr] \\
  &\equiv \forall M > 0,\; \exists x \in \mathbb{R},\; \neg\bigl(x^2 > M \implies x > 10\bigr) && \text{（}\exists\text{ 变 }\forall,\ \forall\text{ 变 }\exists\text{）} \\
  &\equiv \forall M > 0,\; \exists x \in \mathbb{R},\; \bigl(x^2 > M \;\land\; x \le 10\bigr) && \text{（蕴含否定律）}
  \end{aligned}$$
- **判断真假**：**否定命题为真，故原命题为假！**
  - *严格证明否定命题为真*：任给 $M > 0$，取负数 $x = -\sqrt{M} - 1$。因为 $\sqrt{M} > 0$，显然 $x < 0 \le 10$；且 $x^2 = (\sqrt{M}+1)^2 = M + 2\sqrt{M} + 1 > M$。因此对任意 $M > 0$ 都找到了满足 $x^2 > M \land x \le 10$ 的 $x$，原命题为假。$\blacksquare$

#### 练习 2 解答
- **（a）前问为假，后问为真！**
  - *反例（前问）*：取 $A = \{1, 2\}, B = \{1\}, C = \{2\}$，则 $A \cup B = \{1, 2\} = A \cup C$，但 $B \neq C$。
  - *证明（后问）*：利用指示函数最干脆！已知 $A \cup B = A \cup C$ 且 $A \cap B = A \cap C$，故对任意 $x$ 有：
    $$\mathbf{1}_A + \mathbf{1}_B - \mathbf{1}_{A\cap B} = \mathbf{1}_{A\cup B} = \mathbf{1}_{A\cup C} = \mathbf{1}_A + \mathbf{1}_C - \mathbf{1}_{A\cap C}$$
    将等式两边相同的 $\mathbf{1}_A$ 与 $-\mathbf{1}_{A\cap B} = -\mathbf{1}_{A\cap C}$ 消去，立即得 $\mathbf{1}_B = \mathbf{1}_C$，从而 $B = C$！$\blacksquare$
- **（b）对称 + 传递但不自反的反例**：
  - 取 $A = \{1, 2\}$，$R = \{(1, 1)\}$（或者干脆取空关系 $R = \emptyset$！）。
  - 检验 $R = \{(1, 1)\}$：对称性成立（仅需检 $(1,1)\implies(1,1)$）；传递性成立（仅需检 $(1,1)\land(1,1)\implies(1,1)$）；但元素 $2$ 不满足 $(2,2)\in R$，故**不自反**！
  - *伪证明漏洞所在*：伪证明说“任取 $a \in A$，由 $aRb$ 与对称得 $bRa$……”——它偷偷假设了**“对每个 $a$ 都至少存在一个 $b$ 使 $aRb$”**，而集合里完全可以存在“孤立元素”（如上面的 $2$），它和谁都没关系！

#### 练习 3 解答
1. **先证引理**：对任意 $n \in \mathbb{Z}$，若 $3 \mid n^2$，则 $3 \mid n$。
   - *逆否证明*：假设 $3 \nmid n$。由带余除法，存在 $k \in \mathbb{Z}$ 使 $n = 3k + 1$ 或 $n = 3k + 2$。
     - 若 $n = 3k+1$，则 $n^2 = 9k^2 + 6k + 1 = 3(3k^2+2k) + 1$，除以 $3$ 余 $1$，故 $3 \nmid n^2$；
     - 若 $n = 3k+2$，则 $n^2 = 9k^2 + 12k + 4 = 3(3k^2+4k+1) + 1$，除以 $3$ 仍余 $1$，故 $3 \nmid n^2$。
   - 两种情形均推出 $3 \nmid n^2$。由逆否等价律，引理得证。
2. **反证主定理**：假设 $\sqrt{3} = \frac{a}{b}$（$a,b\in\mathbb{Z}, b\neq 0$）且已约至最简 $\gcd(a,b)=1$。
   - 两边平方得 $a^2 = 3b^2$，故 $3 \mid a^2$。由引理得 $3 \mid a$，设 $a = 3k$（$k \in \mathbb{Z}$）。
   - 代回得 $9k^2 = 3b^2 \implies b^2 = 3k^2$，故 $3 \mid b^2$。再由引理得 $3 \mid b$。
   - 于是 $3$ 是 $a, b$ 的公因数，与 $\gcd(a,b)=1$ 矛盾！故 $\sqrt{3} \notin \mathbb{Q}$。$\blacksquare$

#### 练习 4 解答
- **为什么需要 3 个奠基值？** 因为我们要利用步长为 $3$ 的递推 $n = (n-3) + 3$，要保证 $n-3 \ge 8$，所以必须从 $n \ge 11$ 才开始用归纳步，因此奠基步需要验证 $n = 8, 9, 10$！
- **奠基步**：
  - $n = 8 = 3(1) + 5(1)$（成立）；
  - $n = 9 = 3(3) + 5(0)$（成立）；
  - $n = 10 = 3(0) + 5(2)$（成立）。
- **强归纳步**：设 $k \ge 10$，假设对所有满足 $8 \le j \le k$ 的整数 $j$ 命题均成立。现在考虑 $k + 1$：
  - 因为 $k \ge 10$，故 $j_0 := (k + 1) - 3 = k - 2$ 满足 $8 \le j_0 \le k$。
  - 对 $j_0$ 应用强归纳假设，存在 $a_0, b_0 \in \mathbb{N}$ 使 $k - 2 = 3a_0 + 5b_0$。
  - 两边同时加 $3$：$k + 1 = 3(a_0 + 1) + 5b_0$，其中 $a_0 + 1 \in \mathbb{N}, b_0 \in \mathbb{N}$。
- 由强数学归纳法，命题对一切整数 $n \ge 8$ 成立。$\blacksquare$

#### 练习 5 解答
简记 $a = \mathbf{1}_A, b = \mathbf{1}_B, c = \mathbf{1}_C$。利用补集、De Morgan 律与交集公式：
$$\begin{aligned}
\mathbf{1}_{A \cup B \cup C}
&= 1 - \mathbf{1}_{(A \cup B \cup C)^c} = 1 - \mathbf{1}_{A^c \cap B^c \cap C^c} \\
&= 1 - (1 - a)(1 - b)(1 - c) \\
&= 1 - (1 - a - b - c + ab + bc + ac - abc) \\
&= a + b + c - ab - bc - ac + abc \\
&= \mathbf{1}_A + \mathbf{1}_B + \mathbf{1}_C - \mathbf{1}_{A\cap B} - \mathbf{1}_{B\cap C} - \mathbf{1}_{A\cap C} + \mathbf{1}_{A\cap B\cap C} \quad \blacksquare
\end{aligned}$$

#### 练习 6 解答
要存在固定的 $y_0 \in [-1.5, 1.5]$ 使对**所有** $x \in [-1, 1]$ 均有 $|y_0 - x| \le c$，等价于：
$$\forall x \in [-1, 1],\; y_0 - c \le x \le y_0 + c \iff y_0 - c \le -1 \;\land\; y_0 + c \ge 1$$
两不等式相减（或直接看区间 $[-1, 1]$ 的半径）得 $2c \ge 2 \implies c \ge 1$！
因此临界半宽为 **$c^* = 1.0$**。当 $c = 1.0$ 时，唯一通吃水平线为 $y_0 = 0$（对所有 $x \in [-1,1]$ 均有 $|0 - x| = |x| \le 1$）；而当 $c < 1$ 时（如默认的 $0.4$），任何水平线必在左端 $-1$ 或右端 $+1$ 至少一侧越界。

</details>
