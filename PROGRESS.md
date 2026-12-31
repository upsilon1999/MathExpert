# PROGRESS.md — 跨会话进度与断点记录

> 每次完成一章的撰写、绘图验证与自查后，AI 导师必须同步更新本文件，确保下一次开启新对话时能够 100% 无缝续写。

---

## 当前工程状态

- **工程定位**：100% 纯数学完全教程（从高中数学出发，覆盖 13 卷 57 章，不涉及机器学习/深度学习算法本身，绝不因篇幅省略基础）。
- **Conda 环境**：`mathexpert`（路径：`C:\Users\Upsil\.conda\envs\mathexpert\python.exe`，已验证通过 `scripts/plot_style.py`，中文字体自动匹配 `Microsoft YaHei`，内置 `python=3.11`, `numpy`, `matplotlib`, `scipy`, `sympy`）。
- **已完成章节数**：`3 / 57`
- **最近完成章节**：**Ch 03 — 求和、连乘、渐近分析与组合计数**（`chapters/ch03_sums_asymptotics_combinatorics.md`）
- **下一章目标**：**Ch 04 — 复数代数、欧拉公式与三角/双曲函数**（`chapters/ch04_complex_euler_hyperbolic.md`）

---

## 已完成章节日志

| 章节 | 文件路径 | 配套脚本与图片 | 衔接备忘 |
| :---: | :--- | :--- | :--- |
| **Ch 01** | `chapters/ch01_logic_proofs_sets.md` | `scripts/ch01_logic_sets.py`<br>`assets/ch01_quantifiers_and_sets.png`<br>`assets/ch01_indicator_and_relations.png` | 已严格引入偏序、上界与最小上界，并在无穷交集 $\bigcap(0, 1/n)=\emptyset$ 中预先引用了实数阿基米德性质；Ch 02 已无缝承接并闭环。 |
| **Ch 02** | `chapters/ch02_maps_reals_sup_inf.md` | `scripts/ch02_maps_reals_sup_inf.py`<br>`assets/ch02_maps_and_preimages.png`<br>`assets/ch02_sup_inf_limsup.png` | 已严格建立映射/双射/原像运算法则、实数完备性公理与 $\sup/\inf/\limsup/\liminf$（纯确界定义及 $\varepsilon$-刻画）、严格证明阿基米德性质（封堵 Ch 01 缺口）、稠密性、$\sqrt{2}$ 存在性、极小极大不等式与绝对值/上确界反三角不等式。 |
| **Ch 03** | `chapters/ch03_sums_asymptotics_combinatorics.md` | `scripts/ch03_sums_asymptotics_combinatorics.py`<br>`assets/ch03_asymptotic_growth.png`<br>`assets/ch03_stirling_and_summation.png` | 已严格建立 $\sum/\prod$ 换序（含指示函数证明）、Abel 分部求和、七大渐近记号及 $\limsup/\liminf$ 等价刻画、组合恒等式与多项式定理、容斥原理（指示函数证法）与错位排列、Stirling 近似积分夹逼与误差验证（常数 $\sqrt{2\pi}$ 将在第 08 章 Wallis 乘积中补齐）、特征方程法与主定理；Ch 04 将收官第 1 卷，讲透复数域 $\mathbb{C}$、欧拉公式 $e^{i\theta}=\cos\theta+i\sin\theta$、$n$ 次单位根与双曲函数。 |
