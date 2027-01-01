"""
第 12 章配套脚本：线性方程组 RREF 解空间结构、秩不等式（Sylvester / Frobenius）、
LU 与部分选主元 PLU 分解数值稳定性对比，以及 Strang 四大基本子空间维度与正交全景。

生成图像：
1. assets/ch12_four_fundamental_subspaces.png
   - 左图：线性代数基本定理（Strang 四大基本子空间正交双蝶图：行/零空间在 R^n 正交，列/左零空间在 R^m 正交，行空间 <-> 列空间双射）
   - 右图：3D 实矩阵 A 的行空间平面 C(A^T) ⊥ 零空间直线 N(A) 与仿射解线 x_p + N(A) 几何实景
2. assets/ch12_lu_pivoting_stability.png
   - 左图：小主元 ε -> 10^{-17} 时朴素无选主元 LU 相对误差冲向 100% 崩盘 vs 部分选主元 PLU 稳守机器精度
   - 右图：4×4 实例矩阵的 PLU 分解 PA = L U 精确元素色块解剖（直观展示单位下三角乘数与上三角主元）

终端输出：
- 使用 SymPy、NumPy 与 SciPy 验证：
  1. 例题 12.1：RREF、主元列、特解 + 零空间通解结构，以及行变换保行/零空间却改变列空间的实证；
  2. Sylvester 与 Frobenius 秩不等式校验，及实矩阵 rank(A^T A)=rank(A) vs 复矩阵反例 A=[1, i]；
  3. 例题 12.2：PLU 分解 SymPy 精确有理校验、SciPy lu 对齐及 ε=1e-16 选主元误差实测；
  4. Strang 四大基本子空间全套基向量、维数守恒、两组精确正交性与 Fredholm 择一相容性校验。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon
import sympy as sp
from scipy import linalg

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
EPS_EXPONENTS = np.linspace(-1.0, -17.0, 65)  # 图 2 左图：测试小主元 ε = 10^k 范围
# 图 2 右图所用的 4×4 整数矩阵（第 1 列首元为 0，强制触发部分选主元交换！）
DEMO_LU_MAT = np.array([
    [0.0,  2.0,  1.0, -1.0],
    [2.0, -2.0,  4.0,  2.0],
    [1.0,  1.0,  5.0,  1.0],
    [-2.0, 4.0, -1.0,  3.0],
], dtype=float)
# ==============================================================================


def _solve_2x2_no_pivot(eps: float) -> np.ndarray:
    """朴素无选主元高斯消元求解 [[eps, 1], [1, 1]] x = [1, 2]^T（展示浮点灾难性消去）。"""
    # 乘数 l21 = 1 / eps
    l21 = 1.0 / eps
    u22 = 1.0 - l21 * 1.0
    y2 = 2.0 - l21 * 1.0
    x2 = y2 / u22
    x1 = (1.0 - 1.0 * x2) / eps
    return np.array([x1, x2], dtype=float)


def _solve_2x2_partial_pivot(eps: float) -> np.ndarray:
    """部分选主元（交换两行，使较大主元 1 居上）求解 [[eps, 1], [1, 1]] x = [1, 2]^T。"""
    # 交换后系统为 [[1, 1], [eps, 1]] x = [2, 1]^T
    l21 = eps / 1.0
    u22 = 1.0 - l21 * 1.0
    y2 = 1.0 - l21 * 2.0
    x2 = y2 / u22
    x1 = (2.0 - 1.0 * x2) / 1.0
    return np.array([x1, x2], dtype=float)


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 12 章 RREF、秩不等式、PLU 分解与四大基本子空间的精确符号与数值验证。"""
    print("=" * 82)
    print("第 12 章核心数学命题：SymPy 精确符号与 SciPy / NumPy 数值验证")
    print("=" * 82)

    # 1. 例题 12.1：3×4 矩阵 RREF、解空间仿射结构与四大基本子空间全校验
    A1 = sp.Matrix([
        [1, 2, -1, 3],
        [2, 4,  1, 9],
        [1, 2,  2, 6],
    ])
    b1 = sp.Matrix([4, 11, 7])
    R1, pivots1 = A1.rref()
    Aug1_rref, _ = A1.row_join(b1).rref()
    null_basis = A1.nullspace()
    col_basis = A1.columnspace()
    row_basis = A1.rowspace()
    left_null_basis = A1.T.nullspace()

    print("[1] 例题 12.1：RREF、四大基本子空间基与正交性全校验（A 为 3×4，秩 r=2）:")
    print(f"    主元列下标（0-based）= {pivots1} | RREF R = {R1.tolist()}")
    print(f"    增广阵 RREF = {Aug1_rref.tolist()} (相容性：rank(A)={A1.rank()} == rank([A|b])={A1.row_join(b1).rank()})")
    print(f"    列空间 C(A) 基（取原阵 A 主元列！）= {[v.T.tolist()[0] for v in col_basis]}")
    print(f"    行空间 C(A^T) 基                   = {[v.tolist()[0] for v in row_basis]}")
    print(f"    零空间 N(A) 基                     = {[v.T.tolist()[0] for v in null_basis]}")
    print(f"    左零空间 N(A^T) 基                 = {[v.T.tolist()[0] for v in left_null_basis]}")
    # 验证两组精确正交性
    orth_row_null = all((r_vec * n_vec)[0] == 0 for r_vec in row_basis for n_vec in null_basis)
    orth_col_lnull = all((c_vec.T * ln_vec)[0] == 0 for c_vec in col_basis for ln_vec in left_null_basis)
    fredholm_ok = all((ln_vec.T * b1)[0] == 0 for ln_vec in left_null_basis)
    print(f"    正交校验：C(A^T) ⊥ N(A) -> {orth_row_null} | C(A) ⊥ N(A^T) -> {orth_col_lnull}")
    print(f"    Fredholm 择一校验：b ⊥ N(A^T) -> {fredholm_ok}（故 Ax=b 必有解！）")
    # 验证特解 x_p = (5, 0, 1, 0)^T 满足 Ax_p = b
    x_p = sp.Matrix([5, 0, 1, 0])
    print(f"    特解检验：A * x_p = {(A1 * x_p).T.tolist()[0]} == b = {b1.T.tolist()[0]}")

    # 2. Sylvester 与 Frobenius 秩不等式校验（构造真秩亏矩阵！）+ 复矩阵 A^T A 不保秩反例
    rng = np.random.default_rng(12)
    Ar = rng.integers(-2, 3, size=(4, 3)) @ rng.integers(-2, 3, size=(3, 4))
    Br = rng.integers(-2, 3, size=(4, 3)) @ rng.integers(-2, 3, size=(3, 4))
    Cr = rng.integers(-2, 3, size=(4, 3)) @ rng.integers(-2, 3, size=(3, 4))
    rA, rB, rAB, rBC, rABC = (
        np.linalg.matrix_rank(Ar), np.linalg.matrix_rank(Br),
        np.linalg.matrix_rank(Ar @ Br), np.linalg.matrix_rank(Br @ Cr),
        np.linalg.matrix_rank(Ar @ Br @ Cr),
    )
    print("\n[2] 秩不等式与实/复 Gram 保秩反例检验:")
    print(f"    Sylvester: rank(A)+rank(B)-k = {rA}+{rB}-4 = {rA+rB-4} <= rank(AB) = {rAB} <= min({rA},{rB})")
    print(f"    Frobenius: rank(AB)+rank(BC) = {rAB}+{rBC} = {rAB+rBC} <= rank(B)+rank(ABC) = {rB}+{rABC} = {rB+rABC}")
    A_complex = sp.Matrix([[1], [sp.I]])
    print(f"    复矩阵反例 A = [1, i]^T (2×1, rank=1)：rank(A^T A) = {(A_complex.T * A_complex).rank()}（失秩！） vs "
          f"rank(A* A) = {(A_complex.H * A_complex).rank()}（共轭转置保秩！）")

    # 3. 例题 12.2：PLU 分解精确符号与 SciPy 数值校验 + 小主元稳定性实测
    A_lu = sp.Matrix(DEMO_LU_MAT.astype(int))
    L_sym, U_sym, perm_list = A_lu.LUdecomposition()
    # 构造置换矩阵 P 使 P A = L U
    P_sym = sp.eye(4).permute_rows(perm_list)
    P_sc, L_sc, U_sc = linalg.lu(DEMO_LU_MAT)
    # 注意 scipy 返回 A = P_sc L_sc U_sc，故 P_sc^T A = L_sc U_sc
    res_sc = np.max(np.abs(P_sc.T @ DEMO_LU_MAT - L_sc @ U_sc))
    print("\n[3] 例题 12.2：4×4 矩阵 PLU 分解精确验证与部分选主元稳定性测试:")
    print(f"    SymPy 精确校验 P*A == L*U ? -> {P_sym * A_lu == L_sym * U_sym}")
    print(f"    SciPy PLU 重构残差 ||P^T A - L U||_max = {res_sc:.2e}")
    eps_bad = 1e-16
    x_exact = np.array([1.0 / (1.0 - eps_bad), (1.0 - 2.0 * eps_bad) / (1.0 - eps_bad)])
    x_np = _solve_2x2_no_pivot(eps_bad)
    x_pp = _solve_2x2_partial_pivot(eps_bad)
    err_np = np.linalg.norm(x_np - x_exact, np.inf) / np.linalg.norm(x_exact, np.inf)
    err_pp = np.linalg.norm(x_pp - x_exact, np.inf) / np.linalg.norm(x_exact, np.inf)
    print(f"    小主元 ε=1e-16 数值实验：真解 ≈ [1, 1]^T")
    print(f"      无选主元 LU 解 = {x_np.tolist()} | 相对误差 = {err_np:.2e}（彻底崩盘！）")
    print(f"      部分选主元 PLU 解 = {x_pp.tolist()} | 相对误差 = {err_pp:.2e}（精确到机器精度！）")
    print("=" * 82)


def plot_four_fundamental_subspaces() -> None:
    """绘制图 1：左图 Strang 四大基本子空间正交双蝶图 + 右图 R^3 具体秩-2 矩阵行/零空间正交实景。"""
    apply_style()
    fig = plt.figure(figsize=(15.0, 6.4))
    ax1 = fig.add_subplot(1, 2, 1)
    ax2 = fig.add_subplot(1, 2, 2, projection="3d")

    # ---------- 左图：Strang 四大基本子空间全景图 ----------
    ax1.set_xlim(0.0, 10.0)
    ax1.set_ylim(0.0, 7.6)
    ax1.axis("off")

    # 左侧母空间 R^n 外框 与 右侧母空间 R^m 外框
    ax1.add_patch(FancyBboxPatch((0.25, 0.70), 3.45, 6.05, boxstyle="round,pad=0.14",
                                 facecolor="#f8fafc", edgecolor="#cbd5e1", linewidth=1.4, zorder=1))
    ax1.add_patch(FancyBboxPatch((6.30, 0.70), 3.45, 6.05, boxstyle="round,pad=0.14",
                                 facecolor="#f8fafc", edgecolor="#cbd5e1", linewidth=1.4, zorder=1))
    ax1.text(1.98, 7.05, r"输入空间 $\mathbb{R}^n$（维数 $n$）", ha="center", va="center",
             fontsize=11.0, fontweight="bold", color=PALETTE["dark"])
    ax1.text(8.02, 7.05, r"输出空间 $\mathbb{R}^m$（维数 $m$）", ha="center", va="center",
             fontsize=11.0, fontweight="bold", color=PALETTE["dark"])

    # 左侧两个正交子空间斜框：原点 O_L = (2.15, 3.65)
    # 沿 (+cos 28°, +sin 28°) 与 (-sin 28°, +cos 28°) 构成严密 90° 直角！
    o_l = np.array([2.15, 3.65])
    u_dir = np.array([-0.82, 0.57])   # 行空间方向（左上）
    v_dir = np.array([0.57, 0.82])    # 行空间宽向（右上，严格垂直于 u_dir！）
    # 行空间矩形（蓝）：从 o_l 沿 u_dir 长 1.85、沿 v_dir 长 1.45
    poly_row = np.array([o_l, o_l + 1.80 * u_dir, o_l + 1.80 * u_dir + 1.45 * v_dir, o_l + 1.45 * v_dir])
    # 零空间矩形（橙红）：与行空间严格 90° 正交！从 o_l 沿 -v_dir 长 1.75、沿 -u_dir 长 1.35
    poly_null = np.array([o_l, o_l - 1.75 * v_dir, o_l - 1.75 * v_dir - 1.35 * u_dir, o_l - 1.35 * u_dir])
    ax1.add_patch(Polygon(poly_row, closed=True, facecolor="#dbeafe", edgecolor=PALETTE["blue"], linewidth=2.1, zorder=3))
    ax1.add_patch(Polygon(poly_null, closed=True, facecolor="#ffedd5", edgecolor=PALETTE["orange"], linewidth=2.1, zorder=3))

    # 左侧直角标记 ⊥（在 o_l 处介于 u_dir 与 -v_dir 之间）
    sz = 0.24
    rt_l = np.array([o_l + sz * u_dir, o_l + sz * u_dir - sz * v_dir, o_l - sz * v_dir])
    ax1.plot(rt_l[:, 0], rt_l[:, 1], color=PALETTE["dark"], linewidth=1.4, zorder=6)
    ax1.scatter([o_l[0]], [o_l[1]], color=PALETTE["dark"], s=52, zorder=8)
    ax1.text(o_l[0] + 0.16, o_l[1] + 0.05, r"$\mathbf{0}$", fontsize=9.2, fontweight="bold", zorder=9)

    c_row = np.mean(poly_row, axis=0)
    c_null = np.mean(poly_null, axis=0)
    ax1.text(c_row[0], c_row[1] + 0.12, r"行空间 $\mathcal{C}(\mathbf{A}^\top)$", ha="center", va="center",
             fontsize=9.2, fontweight="bold", color=PALETTE["blue"], zorder=7)
    ax1.text(c_row[0], c_row[1] - 0.30, r"$\dim = r$", ha="center", va="center",
             fontsize=8.6, color=PALETTE["blue"], zorder=7)
    ax1.text(c_null[0], c_null[1] + 0.12, r"零空间 $\mathcal{N}(\mathbf{A})$", ha="center", va="center",
             fontsize=9.2, fontweight="bold", color="#c2410c", zorder=7)
    ax1.text(c_null[0], c_null[1] - 0.30, r"$\dim = n - r$", ha="center", va="center",
             fontsize=8.6, color="#c2410c", zorder=7)
    ax1.text(1.98, 1.02, r"$\mathcal{C}(\mathbf{A}^\top) \perp \mathcal{N}(\mathbf{A})$，$\mathbb{R}^n = \mathcal{C}(\mathbf{A}^\top)\oplus\mathcal{N}(\mathbf{A})$",
             ha="center", va="center", fontsize=8.0, fontweight="bold", color=PALETTE["dark"])

    # 右侧两个正交子空间斜框：原点 O_R = (7.85, 3.65)
    o_r = np.array([7.85, 3.65])
    u_r = np.array([0.82, 0.57])
    v_r = np.array([-0.57, 0.82])
    poly_col = np.array([o_r, o_r + 1.80 * u_r, o_r + 1.80 * u_r + 1.45 * v_r, o_r + 1.45 * v_r])
    poly_lnull = np.array([o_r, o_r - 1.75 * v_r, o_r - 1.75 * v_r - 1.35 * u_r, o_r - 1.35 * u_r])
    ax1.add_patch(Polygon(poly_col, closed=True, facecolor="#dcfce7", edgecolor=PALETTE["green"], linewidth=2.1, zorder=3))
    ax1.add_patch(Polygon(poly_lnull, closed=True, facecolor="#f3e8ff", edgecolor=PALETTE["purple"], linewidth=2.1, zorder=3))

    rt_r = np.array([o_r + sz * u_r, o_r + sz * u_r - sz * v_r, o_r - sz * v_r])
    ax1.plot(rt_r[:, 0], rt_r[:, 1], color=PALETTE["dark"], linewidth=1.4, zorder=6)
    ax1.scatter([o_r[0]], [o_r[1]], color=PALETTE["dark"], s=52, zorder=8)
    ax1.text(o_r[0] - 0.30, o_r[1] + 0.05, r"$\mathbf{0}$", fontsize=9.2, fontweight="bold", zorder=9)

    c_col = np.mean(poly_col, axis=0)
    c_lnull = np.mean(poly_lnull, axis=0)
    ax1.text(c_col[0], c_col[1] + 0.12, r"列空间 $\mathcal{C}(\mathbf{A})$", ha="center", va="center",
             fontsize=9.2, fontweight="bold", color="#15803d", zorder=7)
    ax1.text(c_col[0], c_col[1] - 0.30, r"$\dim = r$", ha="center", va="center",
             fontsize=8.6, color="#15803d", zorder=7)
    ax1.text(c_lnull[0], c_lnull[1] + 0.12, r"左零空间 $\mathcal{N}(\mathbf{A}^\top)$", ha="center", va="center",
             fontsize=9.0, fontweight="bold", color=PALETTE["purple"], zorder=7)
    ax1.text(c_lnull[0], c_lnull[1] - 0.30, r"$\dim = m - r$", ha="center", va="center",
             fontsize=8.6, color=PALETTE["purple"], zorder=7)
    ax1.text(8.02, 1.02, r"$\mathcal{C}(\mathbf{A}) \perp \mathcal{N}(\mathbf{A}^\top)$，$\mathbb{R}^m = \mathcal{C}(\mathbf{A})\oplus\mathcal{N}(\mathbf{A}^\top)$",
             ha="center", va="center", fontsize=8.0, fontweight="bold", color=PALETTE["dark"])

    # 中间映射箭头：1) 行空间 <-> 列空间严格双射（上蓝弧）；2) 零空间 -> 右原点（橙虚弧）；3) 左零空间 -> 左原点（紫虚弧）
    ax1.annotate("", xy=(7.35, 5.42), xytext=(2.65, 5.42),
                 arrowprops=dict(arrowstyle="<->", color=PALETTE["blue"], lw=2.6, connectionstyle="arc3,rad=-0.22"), zorder=8)
    ax1.text(5.0, 6.22, r"$\mathbf{A}$：行空间 $\leftrightarrow$ 列空间 严格双射！" + "\n" +
             r"$\mathbf{x}_r \mapsto \mathbf{A}\mathbf{x}_r = \mathbf{b}$（可逆核心！）",
             ha="center", va="center", fontsize=8.2, fontweight="bold", color=PALETTE["blue"], linespacing=1.35,
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.96))

    ax1.annotate("", xy=(7.72, 3.66), xytext=(2.90, 2.75),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.1, ls="--", connectionstyle="arc3,rad=-0.18"), zorder=7)
    ax1.text(5.0, 4.30, r"$\mathbf{A}\mathbf{x}_n = \mathbf{0}$" + "\n" + r"（零空间全压成 $\mathbf{0}$）",
             ha="center", va="center", fontsize=7.9, fontweight="bold", color="#c2410c", linespacing=1.28, zorder=11,
             bbox=dict(boxstyle="round,pad=0.22", facecolor="#fff7ed", edgecolor=PALETTE["orange"], alpha=0.97))

    ax1.annotate("", xy=(2.28, 3.56), xytext=(7.10, 2.48),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["purple"], lw=1.9, ls=":", connectionstyle="arc3,rad=-0.20"), zorder=7)
    ax1.text(5.0, 1.72, r"$\mathbf{A}^\top \mathbf{y} = \mathbf{0}$（左零空间被 $\mathbf{A}^\top$ 压成 $\mathbf{0}$）",
             ha="center", va="center", fontsize=7.8, color=PALETTE["purple"], fontweight="bold", zorder=11,
             bbox=dict(boxstyle="round,pad=0.22", facecolor="#faf5ff", edgecolor=PALETTE["purple"], alpha=0.97))

    ax1.set_title("线性代数基本定理：Strang 四大基本子空间全景架构", fontsize=11.0, fontweight="bold", pad=6)

    # ---------- 右图：R^3 实矩阵 A=[[1,0,1],[0,1,1],[1,1,2]] 的行空间平面 ⊥ 零空间直线 ----------
    # 行空间平面: x + y - z = 0 => z = x + y；零空间直线: span{(1, 1, -1)}
    g = np.linspace(-1.45, 1.45, 14)
    XX, YY = np.meshgrid(g, g)
    ZZ = XX + YY
    ax2.plot_surface(XX, YY, ZZ, color=PALETTE["blue"], alpha=0.24, edgecolor=PALETTE["blue"],
                     linewidth=0.35, rstride=3, cstride=3)

    # 零空间直线 N(A) = span{(1, 1, -1)}（橙红粗线，严格垂直于平面！）
    t_n = np.linspace(-1.25, 1.25, 50)
    ax2.plot(t_n, t_n, -t_n, color=PALETTE["orange"], linewidth=3.2, zorder=8)

    # 标出唯一行空间特解 x_r = (0.55, 0.65, 1.20) ∈ 平面 (x+y-z=0) 与 仿射解直线 x_r + N(A)（高空平行绿虚线！）
    x_r = np.array([0.55, 0.65, 1.20])    # 0.55 + 0.65 - 1.20 = 0 ∈ 行空间！
    n_vec = np.array([1.0, 1.0, -1.0])
    x_n = 0.72 * n_vec
    x_full = x_r + x_n                    # 一般解 x = x_r + x_n
    t_sol = np.linspace(-0.75, 1.15, 50)
    ax2.plot(x_r[0] + t_sol, x_r[1] + t_sol, x_r[2] - t_sol, color=PALETTE["green"], linestyle="--", linewidth=2.5, zorder=9)

    # 画出向量 x_r（蓝箭）、x_n（橙箭）与一般解 x = x_r + x_n（深红粗箭），及矩形补边
    ax2.quiver(0, 0, 0, x_r[0], x_r[1], x_r[2], color=PALETTE["blue"], linewidth=2.6, arrow_length_ratio=0.14)
    ax2.quiver(0, 0, 0, x_n[0], x_n[1], x_n[2], color=PALETTE["orange"], linewidth=2.6, arrow_length_ratio=0.15)
    ax2.quiver(0, 0, 0, x_full[0], x_full[1], x_full[2], color=PALETTE["red"], linewidth=2.8, arrow_length_ratio=0.12)
    ax2.plot([x_n[0], x_full[0]], [x_n[1], x_full[1]], [x_n[2], x_full[2]],
             color=PALETTE["blue"], linestyle=":", linewidth=1.4, zorder=7)
    ax2.scatter([0, x_r[0], x_full[0]], [0, x_r[1], x_full[1]], [0, x_r[2], x_full[2]],
                color=[PALETTE["dark"], PALETTE["blue"], PALETTE["red"]], s=[60, 64, 68], zorder=12)

    ax2.text(-0.12, -0.35, -0.34, r"$\mathbf{0}$", fontsize=9.5, fontweight="bold")
    ax2.text(x_r[0] - 0.52, x_r[1] + 0.15, x_r[2] + 0.25, r"$\mathbf{x}_r \in \mathcal{C}(\mathbf{A}^\top)$",
             fontsize=8.6, color=PALETTE["blue"], fontweight="bold")
    ax2.text(0.42, 0.72, -1.25, r"$\mathcal{N}(\mathbf{A}) \perp$ 平面", fontsize=8.6, color="#c2410c", fontweight="bold")
    ax2.text(x_full[0] + 0.08, x_full[1] + 0.08, x_full[2] + 0.18, r"一般解 $\mathbf{x} = \mathbf{x}_r + \mathbf{x}_n$",
             fontsize=8.5, color=PALETTE["red"], fontweight="bold")
    ax2.text(x_r[0] - 0.95, x_r[1] - 0.75, x_r[2] + 0.72, r"仿射解线 $\mathbf{x}_r + \mathcal{N}(\mathbf{A})$",
             fontsize=8.3, color="#15803d", fontweight="bold")
    ax2.text(-1.25, -1.20, -1.85, r"行空间平面 $\mathcal{C}(\mathbf{A}^\top)$" + "\n" + r"$x + y - z = 0$（$\dim=2$）",
             fontsize=8.1, color=PALETTE["blue"], fontweight="bold")

    ax2.set_xlim(-1.6, 1.95); ax2.set_ylim(-1.6, 1.85); ax2.set_zlim(-2.2, 2.3)
    ax2.set_xlabel("$x_1$", labelpad=4); ax2.set_ylabel("$x_2$", labelpad=4); ax2.set_zlabel("$x_3$", labelpad=4)
    ax2.view_init(elev=20, azim=-44)
    ax2.set_title(r"$\mathbb{R}^3$ 实景：行空间平面 $\perp$ 零空间直线与仿射解线 $\mathbf{x}_r + \mathcal{N}(\mathbf{A})$",
                  fontsize=10.4, fontweight="bold", pad=8)

    fig.suptitle("第 12 章核心直觉（一）：线性代数基本定理与解空间仿射正交几何", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch12_four_fundamental_subspaces.png")
    plt.close(fig)


def plot_lu_pivoting_stability() -> None:
    """绘制图 2：左图无选主元 LU vs 部分选主元 PLU 数值稳定性对数误差图 + 右图 PA = L U 精确色块解剖。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.6, 5.9))

    # ---------- 左图：小主元 ε 触发的无选主元 LU 崩盘 vs 部分选主元 PLU 稳定 ----------
    eps_vals = 10.0 ** EPS_EXPONENTS
    err_no_piv = np.empty_like(eps_vals)
    err_piv = np.empty_like(eps_vals)
    for i, ev in enumerate(eps_vals):
        # 用高精度公式算真解 x1 = 1/(1-eps), x2 = (1-2*eps)/(1-eps)
        x_true = np.array([1.0 / (1.0 - ev), (1.0 - 2.0 * ev) / (1.0 - ev)])
        x_np = _solve_2x2_no_pivot(float(ev))
        x_pp = _solve_2x2_partial_pivot(float(ev))
        err_no_piv[i] = max(np.linalg.norm(x_np - x_true, np.inf) / np.linalg.norm(x_true, np.inf), 1e-17)
        err_piv[i] = max(np.linalg.norm(x_pp - x_true, np.inf) / np.linalg.norm(x_true, np.inf), 1e-17)

    ax1.loglog(eps_vals, err_no_piv, color=PALETTE["red"], linewidth=2.6, marker="o", markersize=3.8, zorder=5,
               label=r"朴素无选主元 LU：误差 $\approx \epsilon_{\mathrm{mach}} / \varepsilon$，一路飙升至 $100\%$！")
    ax1.loglog(eps_vals, err_piv, color=PALETTE["green"], linewidth=2.6, linestyle="--", marker="s", markersize=3.4, zorder=6,
               label=r"部分选主元 PLU：全程稳压在机器精度 $\lesssim 10^{-16}$！")
    ax1.axhline(1.0, color=PALETTE["orange"], linestyle=":", linewidth=1.6, zorder=3, label="相对误差 = 100%（解彻底报废）")
    ax1.axhline(np.finfo(float).eps, color=PALETTE["gray"], linestyle="-.", linewidth=1.3, zorder=3,
                label=r"IEEE-754 双精度机器精度 $\epsilon_{\mathrm{mach}} \approx 2.22 \times 10^{-16}$")

    ax1.annotate(
        r"灾难性抵消临界点 $\varepsilon \lesssim 10^{-16}$：" + "\n" +
        r"大乘数 $1/\varepsilon$ 直接吞掉小数 $1$，" + "\n" +
        r"把真解 $(1, 1)^\top$ 算成荒唐的 $(0, 1)^\top$！",
        xy=(1e-16, 1.0), xytext=(1e-11, 2e-3),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.6),
        fontsize=8.1, color=PALETTE["dark"], linespacing=1.36, zorder=10,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.96)
    )
    ax1.invert_xaxis()  # 从大 ε=10^{-1} 到极小 ε=10^{-17}，直观展现主元变小引发的雪崩
    ax1.set_xlim(2e-1, 4e-18)
    ax1.set_ylim(5e-18, 6.0)
    ax1.set_xlabel(r"左上角主元尺度 $\varepsilon$（从左到右越来越接近 $0$）")
    ax1.set_ylabel(r"求解相对误差 $\|\hat{\mathbf{x}} - \mathbf{x}^*\|_\infty / \|\mathbf{x}^*\|_\infty$")
    ax1.set_title(r"为什么必须部分选主元（PLU）？$\left[\varepsilon, 1;\; 1, 1\right]\mathbf{x} = [1, 2]^\top$ 数值实测",
                  fontsize=10.5, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=7.4, framealpha=0.96)

    # ---------- 右图：4×4 实例矩阵 PLU 分解 PA = L U 精确元素色块解剖 ----------
    P_sc, L_sc, U_sc = linalg.lu(DEMO_LU_MAT)
    PA_mat = P_sc.T @ DEMO_LU_MAT
    ax2.set_xlim(0.0, 15.2)
    ax2.set_ylim(0.0, 6.4)
    ax2.axis("off")

    def _draw_mat_grid(x0: float, y0: float, M: np.ndarray, title_m: str, mode: str) -> None:
        cell = 1.02
        n_sz = M.shape[0]
        ax2.text(x0 + 0.5 * n_sz * cell, y0 + n_sz * cell + 0.34, title_m,
                 ha="center", va="bottom", fontsize=9.8, fontweight="bold", color=PALETTE["dark"])
        for r in range(n_sz):
            for c in range(n_sz):
                val = M[r, c]
                cx = x0 + c * cell
                cy = y0 + (n_sz - 1 - r) * cell
                if mode == "L":
                    if r == c:
                        fc, tc = "#dbeafe", PALETTE["blue"]
                    elif r > c:
                        fc, tc = "#ffedd5", "#c2410c"
                    else:
                        fc, tc = "#f8fafc", "#bbbbbb"
                elif mode == "U":
                    if r == c:
                        fc, tc = "#dcfce7", "#15803d"
                    elif r < c:
                        fc, tc = "#f0f9ff", PALETTE["dark"]
                    else:
                        fc, tc = "#f8fafc", "#bbbbbb"
                else:  # PA
                    fc, tc = ("#f1f5f9", PALETTE["dark"]) if abs(val) > 1e-12 else ("#f8fafc", "#aaaaaa")
                ax2.add_patch(FancyBboxPatch((cx + 0.04, cy + 0.04), cell - 0.08, cell - 0.08,
                                             boxstyle="round,pad=0.02", facecolor=fc, edgecolor="#94a3b8", linewidth=0.9))
                val_str = "0" if abs(val) < 1e-12 else (f"{val:.0f}" if abs(val - round(val)) < 1e-9 else f"{val:.2f}")
                fw = "bold" if (mode == "L" and r >= c) or (mode == "U" and r == c) else "normal"
                ax2.text(cx + 0.5 * cell, cy + 0.5 * cell, val_str, ha="center", va="center",
                         fontsize=8.6, color=tc, fontweight=fw)

    _draw_mat_grid(0.25, 1.55, PA_mat, r"行置换后 $\mathbf{P}\mathbf{A}$", "PA")
    ax2.text(4.78, 3.55, "=", ha="center", va="center", fontsize=15, fontweight="bold", color=PALETTE["dark"])
    _draw_mat_grid(5.25, 1.55, L_sc, r"单位下三角 $\mathbf{L}$", "L")
    ax2.text(9.78, 3.55, r"$\times$", ha="center", va="center", fontsize=14, fontweight="bold", color=PALETTE["dark"])
    _draw_mat_grid(10.25, 1.55, U_sc, r"上三角 $\mathbf{U}$", "U")

    # 底部色块图例说明，直观解释各区域数学身份
    ax2.text(
        7.60, 0.72,
        r"• 橙格（$\mathbf{L}$ 严格下三角）：精确保存每步前向消元乘数 $\ell_{ij}$，彼此零串扰直接落座！" + "\n" +
        r"• 蓝格（$\mathbf{L}$ 对角线恒为 $1$）与绿格（$\mathbf{U}$ 对角主元 $2, 2, 2, 5$）：选大主元确保数值稳健！",
        ha="center", va="center", fontsize=8.0, color=PALETTE["dark"], linespacing=1.42,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.96)
    )
    ax2.set_title(r"$\mathbf{PA} = \mathbf{LU}$ 三角分解解剖（例题 12.2：首元为 $0$ 触发自动选主元！）",
                  fontsize=10.5, fontweight="bold")

    fig.suptitle(r"第 12 章核心直觉（二）：部分选主元 $\mathbf{PA} = \mathbf{LU}$ 的数值稳健性与结构解剖",
                 fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch12_lu_pivoting_stability.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_four_fundamental_subspaces()
    plot_lu_pivoting_stability()
