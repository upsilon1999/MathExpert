# MathExpert：《从高中数学到前沿论文的纯数学完全教程》

> 一本面向**高中数学起点、立志彻底吃透现代科研论文背后全部数学基础**的纯数学系统教程。
>
> **核心原则**：
> 1. **100% 纯数学**：不混讲机器学习/深度学习算法本身，按数学自身逻辑循序渐进、彻底吃透；
> 2. **绝不省篇幅**：不跳过任何现代论文高频出现的底层概念、定理条件与证明步骤；
> 3. **直觉 + 严谨 + 可视化**：先用几何画面与大白话建立直觉，再做零跳步推导，最后用 Python 绘图与符号/数值代码亲手验证。

---

## 📚 工程核心文档

- **[AGENTS.md](./AGENTS.md)** — AI 导师人设、纯数学边界、七段式章节模板与写作规范
- **[SYLLABUS.md](./SYLLABUS.md)** — 全书 **13 卷 57 章** 纯数学完整大纲与编写进度表
- **[PROGRESS.md](./PROGRESS.md)** — 跨会话精准进度与断点档案
- **[CONTINUATION_PROMPT.md](./CONTINUATION_PROMPT.md)** — 新开对话时的标准接续模板（一键复制即可无缝续写）
- **[NOTATION.md](./NOTATION.md)** — 全书统一数学符号速查表
- **`chapters/`** — 各章正文（`ch01_*.md` ~ `ch57_*.md`）
- **`scripts/`** — 配套可运行的 Python 可视化与数值/符号验证脚本（统一样式见 [`scripts/plot_style.py`](./scripts/plot_style.py)）
- **`assets/`** — 脚本自动生成的高清教学配图

---

## 🗺️ 13 卷纯数学知识全景

```text
[卷 01] 数学语言、逻辑与离散基础（Ch 01–04）
   ↓  逻辑证明、集合映射、sup/inf、渐近记号、组合、复数与欧拉公式
[卷 02] 一元微积分与实分析基础（Ch 05–09）
   ↓  ε-δ极限、Lipschitz、中值定理、泰勒余项、分部积分、Γ/B/erf、Leibniz求导、δ函数
[卷 03] 线性代数与矩阵论完整体系（Ch 10–18）
   ↓  向量空间与对偶、四大子空间、Schur补/Woodbury、正交/QR、Jordan/矩阵指数、谱定理/Courant-Fischer、SVD/矩阵范数、Kronecker与张量
[卷 04] 多元微积分、向量分析与矩阵微积分（Ch 19–23）
   ↓  ℝⁿ紧集与高维几何、Fréchet微分/隐函数、Fubini/雅可比换元、散度/高维分部积分、完整矩阵微分法
[卷 05] 微分方程与动力系统（Ch 24–26）
   ↓  Picard-Lindelöf、矩阵指数解与Lyapunov稳定、RK4数值求解、连续性方程与扩散热核PDE
[卷 06] 傅里叶分析与积分变换（Ch 27–29）
   ↓  傅里叶级数/变换、卷积定理、Parseval、DFT/FFT、拉普拉斯与Z变换
[卷 07] 泛函分析与再生核空间（Ch 30–32）
   ↓  完备度量/Banach空间、Banach不动点定理、Lᵖ与Hilbert空间、正定核/Mercer/RKHS
[卷 08] 概率论与测度基础（Ch 33–38）
   ↓  σ-代数/Lebesgue/Radon-Nikodym、多维变换/条件期望、特征函数、分布图谱与指数族、集中不等式、收敛模式与CLT
[卷 09] 随机过程与随机微积分（Ch 39–42）
   ↓  马尔可夫链/细致平衡、鞅与Azuma-Hoeffding、布朗运动与二次变差、Itô引理/Fokker-Planck/Girsanov
[卷 10] 数理统计与蒙特卡洛计算（Ch 43–46）
   ↓  Fisher信息/Cramér-Rao、MLE渐近/贝叶斯/EM理论、Neyman-Pearson/DKW、拒绝/重要性采样与MCMC/HMC
[卷 11] 信息论与最优传输（Ch 47–49）
   ↓  熵/KL/互信息/DPI/Fano、微分熵/f-散度/Pinsker/最大熵、Wasserstein距离/KR对偶/Sinkhorn
[卷 12] 数学最优化理论（Ch 50–54）
   ↓  凸分析/强凸与光滑/次梯度/Fenchel共轭/Bregman、拉格朗日/KKT/Sion、一阶/加速/镜像/近端/二阶/BFGS/随机优化收敛证明
[卷 13] 图论、微分几何、李群与数值计算（Ch 55–57）
      谱图拉普拉斯、光滑流形/黎曼度量/测地线/矩阵李群SO(n)、IEEE-754浮点误差/稳定归约/随机化数值线代
```

---

## 🐍 专用 Conda 环境

本工程使用独立的 Conda 环境 `mathexpert`（Python 3.11 + `numpy` + `matplotlib` + `scipy` + `sympy`）：

```powershell
# 激活环境
conda activate mathexpert

# 测试绘图样式模块
python scripts/plot_style.py
```
