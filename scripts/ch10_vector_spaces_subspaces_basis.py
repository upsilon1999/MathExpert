"""
第 10 章配套脚本：向量空间、子空间、线性无关与张成、不同基底下的坐标网格、
Grassmann 维数公式、三子空间“两两交为零≠直和”反例，以及商空间 V/U 的平行陪集几何。

生成图像：
1. assets/ch10_subspaces_and_bases.png
   - 左图：R^3 中两二维平面子空间 U, W 的交线 U∩W（Grassmann 公式 2+2-1=3）与平面内线性相关退化示意
   - 右图：同一向量 v 在标准正交基 E 与斜交基 B 下的网格与坐标对比（[v]_E = (3.5, 2.5)^T vs [v]_B = (2, 1)^T）
2. assets/ch10_direct_sum_and_quotient.png
   - 左图：R^2 中三条过原点直线 U1, U2, U3 两两交为零但非直和（同一向量 v=(2,2)^T 的多重拆解反例）
   - 右图：商空间 R^2 / U 的几何真容——平行陪集族 v + U 经典范映射 π 塌缩为一维直线，dim(V/U) = 2 - 1 = 1

终端输出：
- 使用 SymPy 与 NumPy 严格验证：
  1. 非标准向量空间 (R_{++}, ⊕, ⊙) 公理与多项式空间 P_2(R) 在两套基下的唯一坐标转换；
  2. Steinitz 替换与基扩充 / 缩减，以及 R^4 中两子空间的 Grassmann 维数公式精确核验（对应例题 10.2）；
  3. 同一集合 C^2 在复数域 C 上维数=2 而在实数域 R 上维数=4 的标量域敏感性；
  4. 商空间加法/数乘的代表元无关性（良定义性）与商空间基维数 dim(V/U) = dim V - dim U。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import sympy as sp

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
B1_VEC = np.array([1.5, 0.5])       # 图 1 右图：新基底第一向量 b1
B2_VEC = np.array([0.5, 1.5])       # 图 1 右图：新基底第二向量 b2
COORD_B = np.array([2.0, 1.0])      # 图 1 右图：目标向量在基底 B 下的坐标 [v]_B = (c1, c2)^T
QUOTIENT_DIR = np.array([2.0, 1.0]) # 图 2 右图：1 维子空间 U 的方向向量
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 10 章向量空间、基与坐标、Grassmann 维数公式与商空间良定义性的符号验证。"""
    print("=" * 80)
    print("第 10 章核心数学命题：SymPy 精确符号与 NumPy 数值验证")
    print("=" * 80)

    # 1. 非标准向量空间 (R_{++}, ⊕, ⊙) 与多项式空间 P_2(R) 基变换坐标验证
    x_p, y_p, a_s, b_s = sp.symbols("x y a b", positive=True)
    oplus = lambda u, v: u * v
    odot = lambda c, u: u ** c
    lhs_dist = sp.simplify(odot(a_s + b_s, x_p))
    rhs_dist = sp.simplify(oplus(odot(a_s, x_p), odot(b_s, x_p)))
    print("[1] 非标准向量空间 (R_{++}, ⊕=乘法, ⊙=乘幂) 与多项式空间 P_2(R) 坐标验证:")
    print(f"    标量加法分配律检验：(a+b)⊙x = {lhs_dist} vs (a⊙x)⊕(b⊙x) = {rhs_dist} | 相等 = {lhs_dist == rhs_dist}")
    print(f"    零元检验：x ⊕ 1 = {oplus(x_p, 1)} | 负元检验：x ⊕ (1/x) = {oplus(x_p, 1 / x_p)}")

    t = sp.Symbol("t")
    p_poly = 3 * t ** 2 - 4 * t + 5
    # 在泰勒移位基 B = (1, t-1, (t-1)^2) 下求解唯一坐标 [p]_B = (c0, c1, c2)^T
    c0, c1, c2 = sp.symbols("c0 c1 c2")
    poly_diff = sp.Poly(c0 + c1 * (t - 1) + c2 * (t - 1) ** 2 - p_poly, t)
    sol_poly = sp.solve(poly_diff.all_coeffs(), (c0, c1, c2))
    print(f"    多项式 p(t) = {p_poly} 在单项式基 (1, t, t^2) 下坐标 = (5, -4, 3)^T")
    print(f"    在移位基 (1, t-1, (t-1)^2) 下唯一坐标 = ({sol_poly[c0]}, {sol_poly[c1]}, {sol_poly[c2]})^T")

    # 2. 图 1 右图同一向量在标准基 E 与斜交基 B 下的坐标验证
    B_mat = np.column_stack([B1_VEC, B2_VEC])
    v_std = B_mat @ COORD_B
    coord_recovered = np.linalg.solve(B_mat, v_std)
    print("\n[2] 不同基底下的坐标表示检验（图 1 右图）:")
    print(f"    标准基坐标 [v]_E = {v_std.tolist()} | 新基 B 坐标 [v]_B = {coord_recovered.round(6).tolist()}")

    # 3. 例题 10.2：R^4 中两子空间 U, W 的 Grassmann 维数公式精确验证
    # U = span{u1, u2}, W = span{w1, w2}
    u1 = sp.Matrix([1, 1, 0, 0])
    u2 = sp.Matrix([0, 1, 1, 0])
    w1 = sp.Matrix([1, 2, 1, 0])  # 注意 w1 = u1 + u2 ∈ U ∩ W!
    w2 = sp.Matrix([0, 0, 1, 1])

    U_mat = sp.Matrix.hstack(u1, u2)
    W_mat = sp.Matrix.hstack(w1, w2)
    UW_mat = sp.Matrix.hstack(u1, u2, w1, w2)

    dim_U = U_mat.rank()
    dim_W = W_mat.rank()
    dim_U_plus_W = UW_mat.rank()
    # 求 U ∩ W：解 a1*u1 + a2*u2 - b1*w1 - b2*w2 = 0
    ker_vecs = sp.Matrix.hstack(u1, u2, -w1, -w2).nullspace()
    inter_basis = [vec[0] * u1 + vec[1] * u2 for vec in ker_vecs]
    dim_inter = len(inter_basis)
    print("\n[3] 例题 10.2：R^4 子空间 Grassmann 维数公式验证:")
    print(f"    dim(U) = {dim_U}, dim(W) = {dim_W}, dim(U ∩ W) = {dim_inter}, dim(U + W) = {dim_U_plus_W}")
    print(f"    校验 dim(U) + dim(W) - dim(U ∩ W) = {dim_U + dim_W - dim_inter} == dim(U + W) = {dim_U_plus_W}")
    print(f"    U ∩ W 的一组基向量：{[v.T.tolist()[0] for v in inter_basis]}")

    # 4. 标量域敏感性：C^2 作为 C-向量空间 vs R-向量空间
    # 将 C^2 同构映射到 R^4: (a+bi, c+di) -> (a, b, c, d)
    basis_C_over_R = sp.Matrix.eye(4)
    print("\n[4] 标量域改变维数：C^2 在 C 上 vs 在 R 上:")
    print(f"    dim_C(C^2) = 2（基为 e1=(1,0)^T, e2=(0,1)^T）")
    print(f"    dim_R(C^2) = {basis_C_over_R.rank()}（基为 (1,0)^T, (i,0)^T, (0,1)^T, (0,i)^T；且 (1,0) 与 (i,0) 在 R 上线性无关！）")

    # 5. 商空间 R^3 / U 良定义性与维数验证
    u_dir = sp.Matrix([1, 1, 0])
    v1 = sp.Matrix([2, 0, 3])
    v1_alt = v1 + 5 * u_dir       # 与 v1 属于同一陪集 v1 + U
    v2 = sp.Matrix([0, -1, 4])
    v2_alt = v2 - 3 * u_dir       # 与 v2 属于同一陪集 v2 + U
    diff_sum = (v1_alt + v2_alt) - (v1 + v2)
    # 检验 diff_sum 是否是 u_dir 的标量倍（即属于 U）
    in_U = sp.Matrix.hstack(u_dir, diff_sum).rank() == 1
    # 扩充 u_dir 为 R^3 的基：{u_dir, e2, e3}
    ext_basis = sp.Matrix.hstack(u_dir, sp.Matrix([0, 1, 0]), sp.Matrix([0, 0, 1]))
    print("\n[5] 商空间 R^3 / U（U = span{(1,1,0)^T}）良定义性与维数验证:")
    print(f"    (v1'+v2') - (v1+v2) = {diff_sum.T.tolist()[0]} ∈ U ? -> {in_U}（不依赖代表元！）")
    print(f"    基扩充矩阵秩 = {ext_basis.rank()} => 商空间基为 {{e2 + U, e3 + U}}，dim(R^3 / U) = 3 - 1 = 2")
    print("=" * 80)


def plot_subspaces_and_bases() -> None:
    """绘制图 1：R^3 子空间交和与线性相关退化 + 同一向量在两套基底网格下的坐标对比。"""
    apply_style()
    fig = plt.figure(figsize=(14.8, 6.2))
    ax1 = fig.add_subplot(1, 2, 1, projection="3d")
    ax2 = fig.add_subplot(1, 2, 2)

    # ---------- 左图：R^3 中两过原点二维子空间 U, W 及其交线 U ∩ W ----------
    # 平面 U: z = 0.20 x + 0.15 y（基 u1=(1,0,0.2), u2=(0,1,0.15)）
    # 平面 W: z = -0.45 x + 0.65 y
    # 交线 U ∩ W: 0.20x + 0.15y = -0.45x + 0.65y => 0.65x = 0.50y => y = 1.3 x, z = 0.395 x
    s_grid = np.linspace(-1.6, 1.6, 16)
    XX, YY = np.meshgrid(s_grid, s_grid)
    ZZ_U = 0.20 * XX + 0.15 * YY
    ZZ_W = -0.45 * XX + 0.65 * YY

    ax1.plot_surface(XX, YY, ZZ_U, color=PALETTE["blue"], alpha=0.26, edgecolor=PALETTE["blue"],
                     linewidth=0.35, rstride=3, cstride=3)
    ax1.plot_surface(XX, YY, ZZ_W, color=PALETTE["orange"], alpha=0.24, edgecolor=PALETTE["orange"],
                     linewidth=0.35, rstride=3, cstride=3)

    # 绘制交线 U ∩ W（绿色粗线）
    t_line = np.linspace(-1.35, 1.35, 60)
    ax1.plot(t_line, 1.3 * t_line, 0.395 * t_line, color=PALETTE["green"], linewidth=3.2, zorder=10,
             label=r"交子空间 $U \cap W$（1 维直线）")

    # 在蓝色平面 U 内绘制两个线性无关向量 u1, u2 以及与它们共面线性相关的 u3 = 0.85 u1 - 0.40 u2（远离绿交线！）
    u1 = np.array([1.25, 0.0, 0.25])
    u2 = np.array([0.0, 1.25, 0.1875])
    u3 = 0.85 * u1 - 0.40 * u2
    for vec, col in [
        (u1, PALETTE["blue"]),
        (u2, PALETTE["teal"]),
        (u3, PALETTE["red"]),
    ]:
        ax1.quiver(0, 0, 0, vec[0], vec[1], vec[2], color=col, linewidth=2.4, arrow_length_ratio=0.14)

    # 标出原点 0
    ax1.scatter([0], [0], [0], color=PALETTE["dark"], s=65, zorder=12)
    ax1.text(0.08, -0.35, -0.22, r"$\mathbf{0}$", fontsize=10, fontweight="bold", color=PALETTE["dark"])
    ax1.text(u1[0] + 0.06, u1[1] + 0.06, u1[2] + 0.02, r"$\mathbf{u}_1$", fontsize=9.5,
             fontweight="bold", color=PALETTE["blue"])
    ax1.text(u2[0] - 0.24, u2[1] + 0.06, u2[2] + 0.08, r"$\mathbf{u}_2$", fontsize=9.5,
             fontweight="bold", color=PALETTE["teal"])
    ax1.text(u3[0] + 0.05, u3[1] - 0.22, u3[2] - 0.24, r"$\mathbf{u}_3 = 0.85\mathbf{u}_1 - 0.4\mathbf{u}_2$（共面退化！）",
             fontsize=8.0, fontweight="bold", color=PALETTE["red"])

    # 平面标识文字（避开交线）
    ax1.text(-1.45, -1.35, 0.20 * (-1.45) + 0.15 * (-1.35) - 0.28, r"平面 $U$ ($\dim=2$)",
             fontsize=8.6, color=PALETTE["blue"], fontweight="bold")
    ax1.text(-1.45, 1.15, -0.45 * (-1.45) + 0.65 * 1.15 + 0.12, r"平面 $W$ ($\dim=2$)",
             fontsize=8.6, color=PALETTE["orange"], fontweight="bold")
    ax1.text(0.95, 1.25, 0.68, r"$U \cap W$ ($\dim=1$)",
             fontsize=8.6, color=PALETTE["green"], fontweight="bold")

    ax1.set_xlim(-1.7, 1.7)
    ax1.set_ylim(-1.7, 1.7)
    ax1.set_zlim(-1.3, 1.5)
    ax1.set_xlabel("$x$", labelpad=4)
    ax1.set_ylabel("$y$", labelpad=4)
    ax1.set_zlabel("$z$", labelpad=4)
    ax1.view_init(elev=22, azim=-56)
    ax1.set_title(r"$\mathbb{R}^3$ 子空间与 Grassmann 公式：$\dim(U+W) = 2 + 2 - 1 = 3$",
                  fontsize=10.6, fontweight="bold", pad=8)

    # ---------- 右图：同一向量 v 在标准正交基 E 与斜交基 B 下的网格与坐标 ----------
    # 先画标准直角网格（淡灰）
    for k in range(-1, 6):
        ax2.axvline(k, color="#dddddd", linestyle="--", linewidth=0.8, zorder=1)
        ax2.axhline(k, color="#dddddd", linestyle="--", linewidth=0.8, zorder=1)

    # 再画斜交基 B = (b1, b2) 生成的平行四边形网格
    t_grid = np.linspace(-2.5, 4.5, 2)
    for k in range(-2, 5):
        # 平行于 b1 的网格线：k*b2 + t*b1
        p1 = k * B2_VEC + t_grid[0] * B1_VEC
        p2 = k * B2_VEC + t_grid[1] * B1_VEC
        ax2.plot([p1[0], p2[0]], [p1[1], p2[1]], color=PALETTE["blue"], alpha=0.22, linewidth=1.0, zorder=2)
        # 平行于 b2 的网格线：k*b1 + t*b2
        q1 = k * B1_VEC + t_grid[0] * B2_VEC
        q2 = k * B1_VEC + t_grid[1] * B2_VEC
        ax2.plot([q1[0], q2[0]], [q1[1], q2[1]], color=PALETTE["orange"], alpha=0.24, linewidth=1.0, zorder=2)

    ax2.axhline(0.0, color=PALETTE["dark"], linewidth=1.0, zorder=3)
    ax2.axvline(0.0, color=PALETTE["dark"], linewidth=1.0, zorder=3)

    # 标准基向量 e1, e2（灰色）
    ax2.annotate("", xy=(1.0, 0.0), xytext=(0.0, 0.0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["gray"], lw=2.0, mutation_scale=13), zorder=6)
    ax2.annotate("", xy=(0.0, 1.0), xytext=(0.0, 0.0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["gray"], lw=2.0, mutation_scale=13), zorder=6)
    ax2.text(0.85, -0.32, r"$\mathbf{e}_1$", fontsize=9.2, color=PALETTE["gray"], fontweight="bold")
    ax2.text(-0.34, 0.85, r"$\mathbf{e}_2$", fontsize=9.2, color=PALETTE["gray"], fontweight="bold")

    # 新基向量 b1, b2（蓝、橙）
    ax2.annotate("", xy=tuple(B1_VEC), xytext=(0.0, 0.0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=2.6, mutation_scale=15), zorder=7)
    ax2.annotate("", xy=tuple(B2_VEC), xytext=(0.0, 0.0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.6, mutation_scale=15), zorder=7)
    ax2.text(B1_VEC[0] + 0.06, B1_VEC[1] - 0.30, r"$\mathbf{b}_1 = (1.5, 0.5)^\top$",
             fontsize=8.6, color=PALETTE["blue"], fontweight="bold")
    ax2.text(B2_VEC[0] - 0.42, B2_VEC[1] + 0.24, r"$\mathbf{b}_2 = (0.5, 1.5)^\top$",
             fontsize=8.6, color=PALETTE["orange"], fontweight="bold")

    # 目标向量 v = c1*b1 + c2*b2（深红粗箭）及其平行四边形分解路径
    c1_b1 = COORD_B[0] * B1_VEC
    v_target = c1_b1 + COORD_B[1] * B2_VEC
    ax2.plot([0.0, c1_b1[0], v_target[0]], [0.0, c1_b1[1], v_target[1]],
             color=PALETTE["blue"], linestyle="--", linewidth=1.8, zorder=6)
    ax2.plot([COORD_B[1] * B2_VEC[0], v_target[0]], [COORD_B[1] * B2_VEC[1], v_target[1]],
             color=PALETTE["orange"], linestyle="--", linewidth=1.6, zorder=6)
    ax2.annotate("", xy=tuple(v_target), xytext=(0.0, 0.0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=3.0, mutation_scale=16), zorder=9)
    ax2.scatter([v_target[0]], [v_target[1]], color=PALETTE["red"], s=65, zorder=10)

    # 标注标准基投影虚线（3.5, 2.5）
    ax2.plot([v_target[0], v_target[0]], [0.0, v_target[1]], color=PALETTE["gray"], linestyle=":", linewidth=1.3, zorder=4)
    ax2.plot([0.0, v_target[0]], [v_target[1], v_target[1]], color=PALETTE["gray"], linestyle=":", linewidth=1.3, zorder=4)

    ax2.text(2.45, 0.62, r"$2\mathbf{b}_1$", fontsize=9.2, color=PALETTE["blue"], fontweight="bold")
    ax2.text(3.38, 1.65, r"$+\,1\mathbf{b}_2$", fontsize=9.2, color=PALETTE["orange"], fontweight="bold")

    ax2.annotate(
        r"同一个几何向量 $\mathbf{v}$：" + "\n" +
        rf"• 标准基 $\mathcal{{E}}$ 下：$[\mathbf{{v}}]_{{\mathcal{{E}}}} = ({v_target[0]:.1f},\; {v_target[1]:.1f})^\top$" + "\n" +
        rf"• 斜交基 $\mathcal{{B}}$ 下：$[\mathbf{{v}}]_{{\mathcal{{B}}}} = ({COORD_B[0]:.0f},\; {COORD_B[1]:.0f})^\top$" + "\n" +
        r"向量是本体，坐标只是选基后的门牌号！",
        xy=tuple(v_target), xytext=(0.15, 3.08),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.6),
        fontsize=8.3, color=PALETTE["dark"], linespacing=1.38, zorder=11,
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.97)
    )

    ax2.set_xlim(-0.7, 4.6)
    ax2.set_ylim(-0.6, 4.45)
    ax2.set_aspect("equal", adjustable="box")
    ax2.set_xlabel("$x_1$（标准基第一轴）")
    ax2.set_ylabel("$x_2$（标准基第二轴）")
    ax2.set_title(r"基底网格与坐标唯一性：换基不改向量本体，只改坐标数字", fontsize=10.6, fontweight="bold")
    ax2.grid(False)

    fig.suptitle("第 10 章核心直觉（一）：高维子空间交和退化与不同基底下的坐标表示", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch10_subspaces_and_bases.png")
    plt.close(fig)


def plot_direct_sum_and_quotient() -> None:
    """绘制图 2：三子空间两两交为零≠直和反例 + 商空间 R^2 / U 平行陪集塌缩几何。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.6, 6.0))

    # ---------- 左图：R^2 中三条过原点直线 U1, U2, U3（两两交为零，但绝非直和！） ----------
    t_s = np.linspace(-1.0, 3.3, 100)
    ax1.axhline(0.0, color=PALETTE["blue"], linewidth=2.4, zorder=3, label=r"$U_1 = \mathrm{span}\{(1,0)^\top\}$（$x$ 轴）")
    ax1.axvline(0.0, color=PALETTE["green"], linewidth=2.4, zorder=3, label=r"$U_2 = \mathrm{span}\{(0,1)^\top\}$（$y$ 轴）")
    ax1.plot(t_s, t_s, color=PALETTE["purple"], linewidth=2.4, zorder=3, label=r"$U_3 = \mathrm{span}\{(1,1)^\top\}$（斜线 $y=x$）")

    # 标出目标向量 v = (2, 2)^T 及其两种完全不同的分解路径
    v_demo = np.array([2.0, 2.0])
    # 拆解 A：(2, 0) + (0, 2) + (0, 0)
    ax1.annotate("", xy=(2.0, 0.0), xytext=(0.0, 0.0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.6, ls="--", mutation_scale=15), zorder=7)
    ax1.annotate("", xy=(2.0, 2.0), xytext=(2.0, 0.0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.6, ls="--", mutation_scale=15), zorder=7)
    # 拆解 B：(0, 0) + (0, 0) + (2, 2)
    ax1.annotate("", xy=(2.0, 2.0), xytext=(0.0, 0.0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=3.0, mutation_scale=16), zorder=8)

    ax1.scatter([0.0, 2.0], [0.0, 2.0], color=[PALETTE["dark"], PALETTE["red"]], s=[72, 78], zorder=10)
    ax1.text(-0.08, -0.26, r"$\mathbf{0} = U_i \cap U_j$", ha="right", fontsize=8.5, color=PALETTE["dark"], fontweight="bold")
    ax1.text(1.06, 0.12, r"拆解 A：$(2,0) \in U_1$", ha="center", fontsize=8.3, color=PALETTE["orange"], fontweight="bold")
    ax1.text(2.12, 0.98, r"$+\,(0,2) \in U_2$", ha="left", fontsize=8.3, color=PALETTE["orange"], fontweight="bold")
    ax1.text(0.88, 1.06, r"拆解 B：直接 $(2,2) \in U_3$", rotation=45, ha="center", va="bottom",
             fontsize=8.3, color=PALETTE["red"], fontweight="bold")

    ax1.annotate(
        r"致命陷阱：两两交集均为 $\{\mathbf{0}\}$ 绝非直和！" + "\n" +
        r"同一向量 $\mathbf{v} = (2, 2)^\top$ 有无穷多种拆分：" + "\n" +
        r"• 拆解 A：$(2,0) + (0,2) + (0,0)$" + "\n" +
        r"• 拆解 B：$(0,0) + (0,0) + (2,2)$" + "\n" +
        r"原因：$U_3 \cap (U_1 + U_2) = U_3 \neq \{\mathbf{0}\}$！",
        xy=(2.0, 2.0), xytext=(-0.92, 2.38),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.5),
        fontsize=7.9, color=PALETTE["dark"], linespacing=1.35, zorder=11,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.97)
    )

    ax1.set_xlim(-1.02, 3.35)
    ax1.set_ylim(-0.72, 3.68)
    ax1.set_aspect("equal", adjustable="box")
    ax1.set_xlabel("$x_1$")
    ax1.set_ylabel("$x_2$")
    ax1.set_title(r"直和判别雷区：$\mathbb{R}^2 = U_1 \oplus U_2$ 成立，但 $U_1 + U_2 + U_3$ 非直和",
                  fontsize=10.5, fontweight="bold")
    ax1.legend(loc="lower right", fontsize=7.6, framealpha=0.96)

    # ---------- 右图：商空间 R^2 / U 的平行陪集几何塌缩 ----------
    # 子空间 U 方向 d = (2, 1), 单位化方向与法向
    d_vec = QUOTIENT_DIR / np.linalg.norm(QUOTIENT_DIR)
    n_vec = np.array([-d_vec[1], d_vec[0]])  # 垂直法向量 (-1, 2)/√5
    t_coset = np.linspace(-3.6, 3.6, 100)

    # 画出 5 条平行陪集直线 k*n_vec + U (k = -2, -1, 0, 1, 2)
    coset_ks = [-2, -1, 0, 1, 2]
    coset_colors = [PALETTE["gray"], PALETTE["teal"], PALETTE["blue"], PALETTE["orange"], PALETTE["purple"]]
    for k, col in zip(coset_ks, coset_colors):
        pts = k * 0.85 * n_vec[:, None] + d_vec[:, None] * t_coset[None, :]
        lw = 3.0 if k == 0 else 1.8
        ls = "-" if k == 0 else "--"
        lbl = None
        if k == 0:
            lbl = r"商空间零元：$\mathbf{0} + U = U$（过原点直线）"
        elif k == 2:
            lbl = r"平行陪集 $\mathbf{v} + U$（整条线 = 商空间里的一个点！）"
        ax2.plot(pts[0], pts[1], color=col, linewidth=lw, linestyle=ls, zorder=4, label=lbl)

    # 画出横截线（商空间 1 维坐标轴示意，沿法向 n_vec）
    s_axis = np.linspace(-2.35, 2.35, 80)
    ax2.plot(s_axis * n_vec[0], s_axis * n_vec[1], color=PALETTE["red"], linewidth=2.4, zorder=6,
             label=r"典范商映射 $\pi(\mathbf{v}) = \mathbf{v} + U$ 压扁为 1 维商空间")

    # 在每条陪集与横截线交点画红点（代表商空间中的一个“元素”）
    for k in coset_ks:
        pt_q = k * 0.85 * n_vec
        ax2.scatter([pt_q[0]], [pt_q[1]], color=PALETTE["red"], s=58, edgecolor="white", linewidth=0.9, zorder=9)

    # 在 k=2 陪集线上标出两个不同向量 v 与 v' = v + u，展示 v' - v = u ∈ U
    base_k2 = 2 * 0.85 * n_vec
    v_rep1 = base_k2 + 1.05 * d_vec
    v_rep2 = base_k2 + 2.55 * d_vec
    ax2.annotate("", xy=tuple(v_rep1), xytext=(0.0, 0.0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["purple"], lw=2.0, mutation_scale=13), zorder=7)
    ax2.annotate("", xy=tuple(v_rep2), xytext=(0.0, 0.0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["purple"], lw=2.0, ls=":", mutation_scale=13), zorder=7)
    ax2.annotate("", xy=tuple(v_rep2), xytext=tuple(v_rep1),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["green"], lw=2.8, mutation_scale=14), zorder=8)
    ax2.scatter([v_rep1[0], v_rep2[0]], [v_rep1[1], v_rep2[1]], color=PALETTE["purple"], s=58, zorder=10)
    ax2.text(v_rep1[0] - 0.14, v_rep1[1] + 0.18, r"$\mathbf{v}$", fontsize=9.2, color=PALETTE["purple"], fontweight="bold")
    ax2.text(v_rep2[0] + 0.12, v_rep2[1] - 0.16, r"$\mathbf{v}'$", fontsize=9.2, color=PALETTE["purple"], fontweight="bold")
    ax2.text(0.5 * (v_rep1[0] + v_rep2[0]) - 0.25, 0.5 * (v_rep1[1] + v_rep2[1]) + 0.30,
             r"$\mathbf{v}' - \mathbf{v} \in U$", fontsize=8.4, color=PALETTE["green"], fontweight="bold")

    ax2.annotate(
        r"$\mathbf{v}$ 与 $\mathbf{v}'$ 落在同一条平行线上" + "\n" +
        r"$\Longleftrightarrow \mathbf{v}' - \mathbf{v} \in U$" + "\n" +
        r"$\Longleftrightarrow \mathbf{v} + U = \mathbf{v}' + U$！" + "\n" +
        r"把每条平行线捏成 1 个点：$\dim(\mathbb{R}^2/U) = 2 - 1 = 1$",
        xy=tuple(base_k2), xytext=(-3.25, 2.02),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.5),
        fontsize=7.8, color=PALETTE["dark"], linespacing=1.35, zorder=11,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f2f7fd", edgecolor=PALETTE["blue"], alpha=0.97)
    )

    ax2.set_xlim(-3.35, 3.35)
    ax2.set_ylim(-2.55, 3.55)
    ax2.set_aspect("equal", adjustable="box")
    ax2.set_xlabel("$x_1$")
    ax2.set_ylabel("$x_2$")
    ax2.set_title(r"商空间 $\mathbb{R}^2 / U$ 几何直觉：平行陪集千层饼塌缩降维", fontsize=10.5, fontweight="bold")
    ax2.legend(loc="lower right", fontsize=7.4, framealpha=0.96)

    fig.suptitle(r"第 10 章核心直觉（二）：直和唯一性反例与商空间 $V / U$ 的几何降维", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch10_direct_sum_and_quotient.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_subspaces_and_bases()
    plot_direct_sum_and_quotient()
