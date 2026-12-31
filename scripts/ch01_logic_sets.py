"""
第 01 章配套脚本：数理逻辑、量词顺序、无穷指标族、指示函数与二元关系可视化及符号验证。

生成图像：
1. assets/ch01_quantifiers_and_sets.png
   - 左图：量词顺序的几何直觉（∀x∃y vs ∃y∀x）
   - 右图：无穷指标族交集对比 ∩(0, 1/n) = ∅ 与 ∩[0, 1/n] = {0}
2. assets/ch01_indicator_and_relations.png
   - 左图：指示函数将集合运算转化为 0-1 代数运算
   - 右图：等价关系的集合划分（模 3 同余）与偏序集的 Hasse 图（幂集包含序）

终端输出：
- 使用 SymPy 对核心逻辑等价式（逆否律、De Morgan 律、蕴含转化）进行穷举符号验证。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import sympy as sp

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
BAND_HALF_WIDTH = 0.40      # 谓词 |y - x| <= BAND_HALF_WIDTH 的带状半宽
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
        # simplify_logic 或 satisfiable(~expr) 为 False 表示永真式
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

    # 展示 ∀x ∃y：对任意竖线 x0，都能选出一个对应的 y(x0) 落在区域内
    sample_xs = [-0.8, -0.25, 0.35, 0.85]
    for i, x0 in enumerate(sample_xs):
        ax1.axvline(x0, color=PALETTE["green"], linestyle=":", linewidth=1.3, alpha=0.85)
        ax1.scatter(
            [x0], [x0], color=PALETTE["green"], s=58, zorder=5,
            label=r"$\forall x\,\exists y$：每条竖线都能找到 $y=x$（真）" if i == 0 else None
        )

    # 展示 ∃y ∀x：尝试找一条固定水平线 y = y_const 横穿整个 [-1, 1]
    y_const = 0.0
    ax1.axhline(
        y_const, color=PALETTE["red"], linestyle="--", linewidth=2.0,
        label=r"$\exists y\,\forall x$：固定水平线 $y=0$ 在两侧越界（假）"
    )
    # 标出水平线 y=0 落到区域外的反例点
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
        # 开区间 A_n = (0, 1/n)
        ax2.plot([0.0, 1.0 / n], [y_pos, y_pos], color=PALETTE["blue"], linewidth=3.4, solid_capstyle="butt")
        # 空心端点表示不包含 0 和 1/n
        ax2.scatter([0.0, 1.0 / n], [y_pos, y_pos], facecolors="white", edgecolors=PALETTE["blue"], s=56, linewidths=1.9, zorder=5)

    ax2.set_yticks(y_positions)
    ax2.set_yticklabels([rf"$A_{{{n}}} = (0, \frac{{1}}{{{n}}})$" for n in ns], fontsize=9.8)

    # 标出 x=0 竖直参考线，解释开/闭区间本质差异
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

    # 标出一个具体的正数 x0 = 0.22 在 n >= 5 时被排除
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

    # 严格用代数公式而非集合逻辑来计算后三者，印证恒等式
    ind_inter = ind_a * ind_b                          # 1_{A ∩ B} = 1_A * 1_B
    ind_union = ind_a + ind_b - ind_a * ind_b          # 1_{A ∪ B} = 1_A + 1_B - 1_A*1_B
    ind_symdiff = np.abs(ind_a - ind_b)                # 1_{A △ B} = |1_A - 1_B|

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

    # ---------- 右半部分：上为等价划分（模 3 同余），下为偏序 Hasse 图 ----------
    right_gs = gs[1].subgridspec(2, 1, height_ratios=[0.80, 1.38], hspace=0.28)

    # 右上：等价关系（模 3 同余）把 {0..8} 切为 3 个互不相交的等价类
    ax_eq = fig.add_subplot(right_gs[0])
    ax_eq.axis("off")
    ax_eq.set_xlim(0, 9.8)
    ax_eq.set_ylim(0, 3.3)
    ax_eq.set_title("等价关系（模 3 同余）：集合被无重叠地切分为等价类", fontsize=11.5, fontweight="bold", pad=6)

    classes = [
        ("[0] = {0, 3, 6}", "余数 0", 0.25, PALETTE["blue"]),
        ("[1] = {1, 4, 7}", "余数 1", 3.55, PALETTE["orange"]),
        ("[2] = {2, 5, 8}", "余数 2", 6.85, PALETTE["green"]),
    ]
    for label, sub, x0, col in classes:
        box = FancyBboxPatch(
            (x0, 0.85), 2.70, 1.85,
            boxstyle="round,pad=0.10,rounding_size=0.20",
            facecolor=col, edgecolor=col, alpha=0.16, linewidth=1.8
        )
        ax_eq.add_patch(box)
        box_border = FancyBboxPatch(
            (x0, 0.85), 2.70, 1.85,
            boxstyle="round,pad=0.10,rounding_size=0.20",
            facecolor="none", edgecolor=col, linewidth=1.8
        )
        ax_eq.add_patch(box_border)
        ax_eq.text(x0 + 1.35, 2.02, label, ha="center", va="center", fontsize=10.3, fontweight="bold", color=PALETTE["dark"])
        ax_eq.text(x0 + 1.35, 1.28, sub, ha="center", va="center", fontsize=9.2, color=col)

    ax_eq.text(4.9, 0.22, r"商集 $\mathbb{Z}/3\mathbb{Z} = \{[0], [1], [2]\}$：两两不相交，并集还原全集", ha="center", fontsize=9.3, color=PALETTE["gray"])

    # 右下：偏序集 (P({a,b,c}), ⊆) 的 Hasse 图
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
        ("a", "ab"), ("a", "ac"),
        ("b", "ab"), ("b", "bc"),
        ("c", "ac"), ("c", "bc"),
        ("ab", "abc"), ("ac", "abc"), ("bc", "abc"),
    ]

    for u, v in edges:
        x1, y1, _ = nodes[u]
        x2, y2, _ = nodes[v]
        ax_po.plot([x1, x2], [y1, y2], color=PALETTE["gray"], linewidth=1.5, zorder=1)

    # 强调 {a} 与 {b} 不可比（放在水平虚线正上方空旷处，不与斜边交叉）
    ax_po.plot([-1.12, -0.40], [1.05, 1.05], color=PALETTE["red"], linestyle=":", linewidth=2.0, zorder=2)
    ax_po.text(
        -0.76, 1.17, "不可比!", ha="center", va="bottom",
        fontsize=8.8, color=PALETTE["red"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.18", facecolor="#fff5f5", edgecolor=PALETTE["red"], lw=0.9)
    )

    for key, (nx, ny, text) in nodes.items():
        node_color = PALETTE["teal"] if key in ("empty", "abc") else PALETTE["blue"]
        ax_po.text(
            nx, ny, text, ha="center", va="center",
            fontsize=9.2, fontweight="bold", color=PALETTE["dark"], zorder=4,
            bbox=dict(boxstyle="round,pad=0.35,rounding_size=0.45", facecolor="white", edgecolor=node_color, linewidth=1.9)
        )

    fig.suptitle("第 01 章核心直觉（二）：指示函数代数化与等价划分 / 偏序结构", fontsize=14, fontweight="bold", y=0.99)
    save_fig(fig, "ch01_indicator_and_relations.png")
    plt.close(fig)


if __name__ == "__main__":
    verify_logic_with_sympy()
    plot_quantifiers_and_indexed_sets()
    plot_indicator_and_relations()
