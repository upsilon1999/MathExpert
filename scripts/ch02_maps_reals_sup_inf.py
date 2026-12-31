"""
第 02 章配套脚本：映射与原像、实数完备性、上下确界 (sup/inf) 与上下极限 (limsup/liminf) 可视化及数值/符号验证。

生成图像：
1. assets/ch02_maps_and_preimages.png
   - 左图：单射、满射、双射、非单非满的映射箭头对照图（展示陪域与可逆性的几何本质）
   - 右图：以 f(x) = x^2 为例，对比前像 f(A1 ∩ A2) ⊊ f(A1) ∩ f(A2) 与原像 f^{-1}(B)
2. assets/ch02_sup_inf_limsup.png
   - 左图：有理数 Q 的 √2 空洞 vs 实数完备性，以及 sup S 的 ε-刻画几何直觉
   - 右图：震荡数列 a_n = (-1)^n (1 + C/n) 的尾部包络 u_n = sup_{k>=n} a_k、v_n = inf_{k>=n} a_k 与 limsup / liminf 演化

终端输出：
- 使用 SymPy 与 NumPy 验证：像与原像的集合运算法则、sup/inf 与 limsup/liminf 数值包络、
  极小极大不等式 sup_x inf_y <= inf_y sup_x、以及三角/反三角/上确界反三角不等式。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, FancyArrowPatch
import sympy as sp

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
SEQ_N_MAX = 40              # 震荡数列展示的最大项数 N
SEQ_AMP_DECAY = 3.0         # 数列 a_n = (-1)^n * (1 + SEQ_AMP_DECAY / n) 中的衰减系数 C
EPS_BAND = 0.25             # 右图中用于演示 limsup ε-刻画的带宽 ε
EPS_SUP_DEMO = 0.35         # 左图中用于演示 sup S 的 ε-窗口宽度
PREIMAGE_B = (1.0, 4.0)     # 右图（图 1）中原像测试区间 B = [1, 4]
IMAGE_A1 = (-2.0, -0.5)     # 右图（图 1）中左区间 A1
IMAGE_A2 = (0.5, 2.0)       # 右图（图 1）中右区间 A2
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 02 章全部核心命题的符号与数值验证。"""
    print("=" * 72)
    print("第 02 章核心数学命题：SymPy 符号与 NumPy 数值验证")
    print("=" * 72)

    # 1. 验证像与原像在交集/并集/补集上的行为（以离散网格上的 f(x) = x^2 为例）
    X = set(range(-3, 4))                   # 定义域 X = {-3, -2, -1, 0, 1, 2, 3}
    Y = set(range(0, 10))                   # 陪域 Y = {0, 1, ..., 9}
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

    # 2. 验证震荡数列 a_n = (-1)^n * (1 + C / n) 的 sup, inf, limsup, liminf
    n_big = np.arange(1, 20001, dtype=float)
    a_big = ((-1.0) ** n_big) * (1.0 + SEQ_AMP_DECAY / n_big)
    tail_sup_last = np.max(a_big[-2000:])
    tail_inf_last = np.min(a_big[-2000:])
    print("\n[2] 震荡数列 a_n = (-1)^n (1 + C/n) 的四界数值检验 (N = 20000):")
    print(f"    全局 inf a_n     = {np.min(a_big):+.6f}  (理论精确值: {-(1.0 + SEQ_AMP_DECAY):+.6f})")
    print(f"    尾部估计 liminf  = {tail_inf_last:+.6f}  (理论精确值: -1.000000)")
    print(f"    尾部估计 limsup  = {tail_sup_last:+.6f}  (理论精确值: +1.000000)")
    print(f"    全局 sup a_n     = {np.max(a_big):+.6f}  (理论精确值: {+(1.0 + SEQ_AMP_DECAY / 2.0):+.6f})")

    # 3. 验证 limsup 次可加性的严格不等号反例：a_n = (-1)^n, b_n = (-1)^{n+1}
    a_alt = (-1.0) ** n_big
    b_alt = (-1.0) ** (n_big + 1.0)
    limsup_sum = np.max((a_alt + b_alt)[-1000:])
    sum_limsup = np.max(a_alt[-1000:]) + np.max(b_alt[-1000:])
    print("\n[3] limsup 次可加性严格不等反例 a_n=(-1)^n, b_n=(-1)^{n+1}:")
    print(f"    limsup(a_n + b_n) = {limsup_sum:.1f}  <  limsup(a_n) + limsup(b_n) = {sum_limsup:.1f}")

    # 4. 验证极小极大不等式 sup_x inf_y f(x,y) <= inf_y sup_x f(x,y)
    M_strict = np.array([[1.0, 0.0], [0.0, 1.0]])
    lhs_strict = np.max(np.min(M_strict, axis=1))   # max_i min_j M_{ij}
    rhs_strict = np.min(np.max(M_strict, axis=0))   # min_j max_i M_{ij}
    xs = np.linspace(-1.0, 1.0, 201)
    ys = np.linspace(-1.0, 1.0, 201)
    XX, YY = np.meshgrid(xs, ys, indexing="ij")
    F_saddle = XX ** 2 - YY ** 2                    # 鞍点曲面 f(x, y) = x^2 - y^2
    lhs_saddle = np.max(np.min(F_saddle, axis=1))
    rhs_saddle = np.min(np.max(F_saddle, axis=0))
    print("\n[4] 极小极大不等式 sup_x inf_y f(x,y) <= inf_y sup_x f(x,y) 检验:")
    print(f"    单位阵 I_2 (严格不等): max_x min_y = {lhs_strict:.2f} < min_y max_x = {rhs_strict:.2f}")
    print(f"    鞍面 x^2 - y^2 (取等): max_x min_y = {lhs_saddle:.2f} = min_y max_x = {rhs_saddle:.2f}")

    # 5. SymPy 符号验证 max/min 绝对值公式 & NumPy 验证上确界反三角不等式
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
    ok_sup_tri = bool(np.all(lhs_sup <= rhs_sup + 1e-12))
    print("\n[5] 绝对值与上确界反三角不等式检验:")
    print(f"    max/min 绝对值公式验证通过: max={ok_max}, min={ok_min}")
    print(f"    1000 组随机函数 |sup f - sup g| <= sup |f - g| 全部成立: {ok_sup_tri}")
    print("=" * 72)


def _draw_mapping_diagram(ax, title: str, x_labels, y_labels, edges, subtitle: str, highlight_color: str) -> None:
    """绘制单个标准映射箭头示意图（含定义域 X、陪域 Y 与值域 f(X) 标示）。"""
    ax.axis("off")
    ax.set_xlim(0.0, 10.0)
    ax.set_ylim(0.0, 6.4)

    # 绘制定义域 X 与陪域 Y 椭圆容器
    dom_ellipse = Ellipse((2.4, 3.25), width=2.5, height=4.4, facecolor=PALETTE["blue"], alpha=0.10, edgecolor=PALETTE["blue"], linewidth=1.6)
    cod_ellipse = Ellipse((7.6, 3.25), width=2.5, height=4.4, facecolor=highlight_color, alpha=0.10, edgecolor=highlight_color, linewidth=1.6)
    ax.add_patch(dom_ellipse)
    ax.add_patch(cod_ellipse)

    ax.text(2.4, 5.75, r"定义域 $X$", ha="center", va="center", fontsize=9.6, fontweight="bold", color=PALETTE["blue"])
    ax.text(7.6, 5.75, r"陪域 $Y$", ha="center", va="center", fontsize=9.6, fontweight="bold", color=highlight_color)

    # 计算元素竖直坐标
    x_ys = np.linspace(4.55, 1.95, len(x_labels))
    y_ys = np.linspace(4.55, 1.95, len(y_labels))
    x_pos = {lbl: (2.4, y) for lbl, y in zip(x_labels, x_ys)}
    y_pos = {lbl: (7.6, y) for lbl, y in zip(y_labels, y_ys)}

    hit_targets = {v for _, v in edges}

    # 绘制定义域节点
    for lbl, (px, py) in x_pos.items():
        ax.scatter([px], [py], s=48, color=PALETTE["blue"], zorder=5)
        ax.text(px - 0.45, py, lbl, ha="right", va="center", fontsize=9.5, fontweight="bold", color=PALETTE["dark"])

    # 绘制陪域节点（区分是否在值域 f(X) 内）
    for lbl, (px, py) in y_pos.items():
        if lbl in hit_targets:
            ax.scatter([px], [py], s=48, color=highlight_color, zorder=5)
        else:
            ax.scatter([px], [py], s=52, facecolors="white", edgecolors=PALETTE["red"], linewidths=1.8, zorder=5)
        ax.text(px + 0.45, py, lbl, ha="left", va="center", fontsize=9.5, fontweight="bold",
                color=PALETTE["dark"] if lbl in hit_targets else PALETTE["red"])

    # 绘制映射箭头
    for u, v in edges:
        x1, y1 = x_pos[u]
        x2, y2 = y_pos[v]
        arr = FancyArrowPatch(
            (x1 + 0.16, y1), (x2 - 0.18, y2),
            arrowstyle="-|>,head_length=6,head_width=3.5",
            color=PALETTE["dark"], linewidth=1.45, zorder=4
        )
        ax.add_patch(arr)

    ax.set_title(title, fontsize=10.5, fontweight="bold", pad=2, color=PALETTE["dark"])
    ax.text(5.0, 0.35, subtitle, ha="center", va="center", fontsize=8.8, color=highlight_color, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=highlight_color, alpha=0.92, lw=1.0))


def plot_maps_and_preimages() -> None:
    """绘制图 1：四种映射类型对比 + 前像与原像几何差异（f(x) = x^2）。"""
    apply_style()
    fig = plt.figure(figsize=(14.2, 6.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.12, 1.0], wspace=0.18)

    # ---------- 左半部分：2x2 映射类型对比 ----------
    left_gs = gs[0].subgridspec(2, 2, wspace=0.10, hspace=0.26)

    ax_inj = fig.add_subplot(left_gs[0, 0])
    _draw_mapping_diagram(
        ax_inj,
        title="(a) 单射但非满射",
        x_labels=["1", "2", "3"],
        y_labels=["a", "b", "c", "d"],
        edges=[("1", "a"), ("2", "b"), ("3", "d")],
        subtitle=r"无碰撞，但 $c \notin f(X)$（空心未命中）",
        highlight_color=PALETTE["orange"],
    )

    ax_surj = fig.add_subplot(left_gs[0, 1])
    _draw_mapping_diagram(
        ax_surj,
        title="(b) 满射但非单射",
        x_labels=["1", "2", "3", "4"],
        y_labels=["a", "b", "c"],
        edges=[("1", "a"), ("2", "b"), ("3", "b"), ("4", "c")],
        subtitle=r"$f(X)=Y$ 全覆盖，但 $f(2)=f(3)=b$",
        highlight_color=PALETTE["purple"],
    )

    ax_bij = fig.add_subplot(left_gs[1, 0])
    _draw_mapping_diagram(
        ax_bij,
        title="(c) 双射（单射 + 满射）",
        x_labels=["1", "2", "3"],
        y_labels=["a", "b", "c"],
        edges=[("1", "b"), ("2", "a"), ("3", "c")],
        subtitle=r"完美一一配对 $\Leftrightarrow$ 存在唯一逆映射 $f^{-1}$",
        highlight_color=PALETTE["green"],
    )

    ax_neither = fig.add_subplot(left_gs[1, 1])
    _draw_mapping_diagram(
        ax_neither,
        title="(d) 既非单射也非满射",
        x_labels=["1", "2", "3"],
        y_labels=["a", "b", "c"],
        edges=[("1", "a"), ("2", "a"), ("3", "b")],
        subtitle=r"既有碰撞 $f(1)=f(2)$，又漏掉 $c$",
        highlight_color=PALETTE["red"],
    )

    # ---------- 右半部分：前像 f(A) vs 原像 f^{-1}(B)，以 f(x)=x^2 为例 ----------
    ax_r = fig.add_subplot(gs[1])
    x_grid = np.linspace(-2.65, 2.65, 500)
    y_grid = x_grid ** 2

    # 1. 原像示例：B = [1, 4] 在 y 轴上的水平带，拉回至 x 轴两个对称区间 [-2, -1] ∪ [1, 2]
    b_lo, b_hi = PREIMAGE_B
    ax_r.axhspan(b_lo, b_hi, color=PALETTE["teal"], alpha=0.14, label=rf"目标集 $B = [{b_lo:.0f}, {b_hi:.0f}]$（$y$ 轴）")
    pre_left = (-np.sqrt(b_hi), -np.sqrt(b_lo))
    pre_right = (np.sqrt(b_lo), np.sqrt(b_hi))
    # 精确在 y ∈ [0, b_hi] 范围内竖直拉回阴影（避免越界到 y < 0）
    ax_r.fill_between([pre_left[0], pre_left[1]], 0.0, b_hi, color=PALETTE["teal"], alpha=0.15)
    ax_r.fill_between([pre_right[0], pre_right[1]], 0.0, b_hi, color=PALETTE["teal"], alpha=0.15)

    # 主曲线 f(x) = x^2
    ax_r.plot(x_grid, y_grid, color=PALETTE["dark"], linewidth=2.3, label=r"$f(x) = x^2$（非单射、不可逆）")

    # 2. 前像交集反例：不相交的 A1, A2 映射到完全相同的像区间 [0.25, 4]
    ax_r.plot([IMAGE_A1[0], IMAGE_A1[1]], [-0.30, -0.30], color=PALETTE["blue"], linewidth=5.0, solid_capstyle="butt",
              label=rf"$A_1=[{IMAGE_A1[0]:.1f},{IMAGE_A1[1]:.1f}]$ 与 $A_2=[{IMAGE_A2[0]:.1f},{IMAGE_A2[1]:.1f}]$ 不相交")
    ax_r.plot([IMAGE_A2[0], IMAGE_A2[1]], [-0.30, -0.30], color=PALETTE["orange"], linewidth=5.0, solid_capstyle="butt")
    ax_r.text(-1.25, -0.60, r"$A_1$", ha="center", va="top", fontsize=9.8, fontweight="bold", color=PALETTE["blue"])
    ax_r.text(1.25, -0.60, r"$A_2$", ha="center", va="top", fontsize=9.8, fontweight="bold", color=PALETTE["orange"])

    # 在 x 轴上方标出原像 f^{-1}(B)
    ax_r.plot([pre_left[0], pre_left[1]], [0.09, 0.09], color=PALETTE["teal"], linewidth=5.0, solid_capstyle="butt",
              label=r"原像 $f^{-1}(B) = [-2,-1]\cup[1,2]$（无需可逆！）")
    ax_r.plot([pre_right[0], pre_right[1]], [0.09, 0.09], color=PALETTE["teal"], linewidth=5.0, solid_capstyle="butt")

    # 在左侧竖直方向画出完全重叠的前像 f(A1) = f(A2) = [0.25, 4]
    ax_r.plot([-2.46, -2.46], [0.25, 4.0], color=PALETTE["blue"], linewidth=4.5, solid_capstyle="butt")
    ax_r.plot([-2.35, -2.35], [0.25, 4.0], color=PALETTE["orange"], linewidth=4.5, solid_capstyle="butt")
    ax_r.text(-2.40, 4.14, r"$f(A_1)$" + "\n" + r"$=f(A_2)$", ha="center", va="bottom", fontsize=8.3, fontweight="bold", color=PALETTE["red"], linespacing=1.15)

    # 关键说明框 1：安放在抛物线中部的空旷区，彻底避开顶部图例与曲线
    ax_r.annotate(
        r"$A_1 \cap A_2 = \emptyset$，但 $f(A_1) \cap f(A_2) = [0.25, 4]$！" + "\n" +
        r"故前像一般仅满足 $f(A_1\cap A_2) \subseteq f(A_1)\cap f(A_2)$",
        xy=(-2.30, 2.35), xytext=(-1.35, 3.05),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.5),
        fontsize=8.6, color=PALETTE["dark"], linespacing=1.42,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.95)
    )

    # 关键说明框 2：右下方提示原像自动拉回两支
    ax_r.annotate(
        r"原像 $f^{-1}(B)$ 自动拉回" + "\n" + "左右两支！",
        xy=(1.50, 0.14), xytext=(0.42, 1.55),
        arrowprops=dict(arrowstyle="->", color=PALETTE["teal"], lw=1.6),
        fontsize=8.9, color=PALETTE["teal"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.30", facecolor="white", edgecolor=PALETTE["teal"], alpha=0.95)
    )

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

    # ---------- 左图：上下两个数轴，展示 Q 的空洞与 sup 的 ε-刻画 ----------
    left_gs = gs[0].subgridspec(2, 1, hspace=0.45)

    # 左上：Q 的 √2 空洞 vs R 的完备性
    ax_q = fig.add_subplot(left_gs[0])
    ax_q.axhline(0.0, color=PALETTE["dark"], linewidth=1.4, zorder=1)

    sqrt2 = np.sqrt(2.0)
    # 构造逼近 √2 的有理数集合样本点
    q_left = np.array([0.2, 0.5, 0.8, 1.0, 1.15, 1.25, 1.32, 1.37, 1.395, 1.408])
    q_right = np.array([1.425, 1.45, 1.50, 1.60, 1.75, 1.95])

    ax_q.plot([0.0, sqrt2], [0.0, 0.0], color=PALETTE["blue"], linewidth=4.5, alpha=0.35, zorder=2)
    ax_q.plot([sqrt2, 2.15], [0.0, 0.0], color=PALETTE["orange"], linewidth=4.5, alpha=0.30, zorder=2)
    ax_q.scatter(q_left, np.zeros_like(q_left), color=PALETTE["blue"], s=36, zorder=4, label=r"$S_{\mathbb{Q}}=\{q\in\mathbb{Q}_+ : q^2 < 2\}$")
    ax_q.scatter(q_right, np.zeros_like(q_right), color=PALETTE["orange"], s=36, zorder=4, label=r"$\mathbb{Q}$ 中的上界（总能再向左挪！）")

    # 在 √2 处画空心红圆表示有理数轴上的“空洞”
    ax_q.scatter([sqrt2], [0.0], s=110, facecolors="white", edgecolors=PALETTE["red"], linewidths=2.4, zorder=6,
                 label=r"$\sqrt{2} \notin \mathbb{Q}$（$\mathbb{Q}$ 轴在此漏出一个洞！）")
    ax_q.annotate(
        r"$\sqrt{2} \approx 1.4142$" + "\n" + r"在 $\mathbb{Q}$ 中不存在，在 $\mathbb{R}$ 中补全为 $\sup S_{\mathbb{Q}}$！",
        xy=(sqrt2, 0.05), xytext=(0.42, 0.56),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.5),
        fontsize=9.0, color=PALETTE["red"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.95)
    )

    ax_q.set_xlim(-0.05, 2.18)
    ax_q.set_ylim(-1.05, 1.05)
    ax_q.set_yticks([])
    ax_q.set_xlabel("数轴位置")
    ax_q.set_title(r"为何需要完备性公理？有理数集 $\mathbb{Q}$ 在 $\sqrt{2}$ 处断裂", fontsize=11.0, fontweight="bold")
    ax_q.legend(loc="lower left", fontsize=8.1, ncol=1, framealpha=0.94)

    # 左下：sup S 的 ε-刻画几何直觉（S = {2 - 2/n : n >= 1}）
    ax_s = fig.add_subplot(left_gs[1])
    ax_s.axhline(0.0, color=PALETTE["dark"], linewidth=1.4, zorder=1)

    ns_demo = np.arange(1, 25)
    s_pts = 2.0 - 2.0 / ns_demo
    sup_val = 2.0
    inf_val = 0.0

    # 上界射线 [2, 2.8]
    ax_s.axvspan(sup_val, 2.75, color=PALETTE["red"], alpha=0.12, label=r"全体上界 $[2, +\infty)$")
    # ε-窗口 (2 - ε, 2]
    ax_s.axvspan(sup_val - EPS_SUP_DEMO, sup_val, color=PALETTE["green"], alpha=0.22,
                 label=rf"$\varepsilon$-窗口 $(\sup S - \varepsilon,\, \sup S]$（$\varepsilon={EPS_SUP_DEMO}$）")

    ax_s.scatter(s_pts, np.zeros_like(s_pts), color=PALETTE["blue"], s=34, zorder=4, label=r"集合 $S=\{2 - 2/n : n \in \mathbb{Z}_+\}$")
    # 标出最小值 inf S = min S = 0（实心）与取不到的 sup S = 2（空心）
    ax_s.scatter([inf_val], [0.0], color=PALETTE["purple"], s=85, zorder=5)
    ax_s.scatter([sup_val], [0.0], facecolors="white", edgecolors=PALETTE["red"], s=110, linewidths=2.4, zorder=6)

    ax_s.axvline(sup_val, color=PALETTE["red"], linestyle="--", linewidth=1.8)
    ax_s.axvline(sup_val - EPS_SUP_DEMO, color=PALETTE["green"], linestyle=":", linewidth=1.8)

    ax_s.annotate(
        r"$\inf S = \min S = 0$" + "\n（可取到）",
        xy=(0.0, 0.05), xytext=(-0.12, 0.56),
        arrowprops=dict(arrowstyle="->", color=PALETTE["purple"], lw=1.4),
        fontsize=8.5, color=PALETTE["purple"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.24", facecolor="white", edgecolor=PALETTE["purple"], alpha=0.92)
    )
    ax_s.annotate(
        r"天花板下压任意 $\varepsilon>0$，" + "\n" + r"必撞到 $S$ 内元素！",
        xy=(sup_val - EPS_SUP_DEMO * 0.45, 0.05), xytext=(0.76, 0.56),
        arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=1.5),
        fontsize=8.5, color=PALETTE["green"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.24", facecolor="#f4fbf4", edgecolor=PALETTE["green"], alpha=0.95)
    )
    ax_s.text(sup_val + 0.06, 0.68, r"$\sup S = 2$" + "\n（无最大值！）", fontsize=8.9, color=PALETTE["red"], fontweight="bold")

    ax_s.set_xlim(-0.20, 2.78)
    ax_s.set_ylim(-0.72, 1.15)
    ax_s.set_yticks([])
    ax_s.set_xlabel("实数轴 $x$")
    ax_s.set_title(r"上确界的 $\varepsilon$-刻画：贴得最紧的天花板", fontsize=11.0, fontweight="bold")
    ax_s.legend(loc="lower left", fontsize=7.9, ncol=2, framealpha=0.94)

    # ---------- 右图：震荡数列 a_n = (-1)^n (1 + C/n) 的尾部包络与 limsup/liminf ----------
    ax_r = fig.add_subplot(gs[1])
    ns = np.arange(1, SEQ_N_MAX + 1)
    a_n = ((-1.0) ** ns) * (1.0 + SEQ_AMP_DECAY / ns)

    # 精确解析尾部包络：u_n = sup_{k>=n} a_k（单调不增），v_n = inf_{k>=n} a_k（单调不减）
    u_n = np.array([1.0 + SEQ_AMP_DECAY / (k if k % 2 == 0 else k + 1) for k in ns])
    v_n = np.array([-(1.0 + SEQ_AMP_DECAY / (k if k % 2 == 1 else k + 1)) for k in ns])

    # 在 limsup = +1 周围绘制 ε-检验带
    ax_r.axhspan(1.0 - EPS_BAND, 1.0 + EPS_BAND, color=PALETTE["green"], alpha=0.14,
                 label=rf"$\limsup$ 的 $\varepsilon$-带 $[1-\varepsilon,\, 1+\varepsilon]$（$\varepsilon={EPS_BAND}$）")
    ax_r.axhline(1.0 + EPS_BAND, color=PALETTE["green"], linestyle=":", linewidth=1.2, alpha=0.85)
    ax_r.axhline(1.0 - EPS_BAND, color=PALETTE["green"], linestyle=":", linewidth=1.2, alpha=0.85)

    # 绘制原始震荡数列
    ax_r.plot(ns, a_n, color=PALETTE["gray"], linewidth=0.9, alpha=0.45, zorder=2)
    ax_r.scatter(ns, a_n, color=PALETTE["blue"], s=28, zorder=4,
                 label=rf"震荡数列 $a_n = (-1)^n\left(1 + \frac{{{SEQ_AMP_DECAY:.0f}}}{{n}}\right)$")

    # 绘制单调不增上包络 u_n 与单调不减下包络 v_n（统一用 \mathrm{sup}/\mathrm{inf} 保持下标基线整齐）
    ax_r.step(ns, u_n, where="post", color=PALETTE["red"], linewidth=2.3, zorder=5,
              label=r"尾部上确界 $u_n = \mathrm{sup}_{k \geq n}\, a_k \;\downarrow\; \limsup = +1$")
    ax_r.step(ns, v_n, where="post", color=PALETTE["purple"], linewidth=2.3, zorder=5,
              label=r"尾部下确界 $v_n = \mathrm{inf}_{k \geq n}\, a_k \;\uparrow\; \liminf = -1$")

    # 绘制 limsup 与 liminf 水平渐近线
    ax_r.axhline(1.0, color=PALETTE["red"], linestyle="--", linewidth=1.7, zorder=3)
    ax_r.axhline(-1.0, color=PALETTE["purple"], linestyle="--", linewidth=1.7, zorder=3)

    # 高亮全局 sup (n=2) 与全局 inf (n=1)
    ax_r.scatter([2], [a_n[1]], color=PALETTE["orange"], s=90, marker="D", zorder=6)
    ax_r.scatter([1], [a_n[0]], color=PALETTE["orange"], s=90, marker="D", zorder=6)
    ax_r.annotate(
        rf"全局 $\mathrm{{sup}}\, a_n = a_2 = {a_n[1]:.2f}$" + "\n（瞬时冲高，不影响长期上极限）",
        xy=(2, a_n[1]), xytext=(6.0, 2.55),
        arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.5),
        fontsize=8.8, color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#fff8ee", edgecolor=PALETTE["orange"], alpha=0.95)
    )
    ax_r.annotate(
        rf"全局 $\mathrm{{inf}}\, a_n = a_1 = {a_n[0]:.2f}$",
        xy=(1, a_n[0]), xytext=(5.5, -4.02),
        arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.5),
        fontsize=8.8, color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#fff8ee", edgecolor=PALETTE["orange"], alpha=0.95)
    )

    # 标出只有有限项超出 1 + ε，而无穷多项落入 (1 - ε, 1 + ε]
    n_cut = int(np.ceil(SEQ_AMP_DECAY / EPS_BAND))
    ax_r.annotate(
        r"仅有限项 $> 1+\varepsilon$；" + "\n" + rf"$n \geq {n_cut}$ 后全压在 $1+\varepsilon$ 下方，" + "\n" + r"且无穷多项 $> 1-\varepsilon$！",
        xy=(min(n_cut + 2, SEQ_N_MAX - 2), 1.0 + EPS_BAND), xytext=(20.0, 1.65),
        arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=1.5),
        fontsize=8.6, color=PALETTE["green"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#f4fbf4", edgecolor=PALETTE["green"], alpha=0.95)
    )

    # 标出四界严格不等式汇总条
    ax_r.text(
        20.5, -2.35,
        "四界严格排序：\n" +
        rf"$\mathrm{{inf}}_k\, a_k = {a_n[0]:.1f} < \liminf\, a_n = -1 < \limsup\, a_n = +1 < \mathrm{{sup}}_k\, a_k = {a_n[1]:.1f}$",
        ha="center", va="center", fontsize=8.8, fontweight="bold", color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.38", facecolor="white", edgecolor=PALETTE["blue"], linewidth=1.3, alpha=0.95)
    )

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
