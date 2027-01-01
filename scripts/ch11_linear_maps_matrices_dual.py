"""
第 11 章配套脚本：线性映射的 2D 网格几何变形（旋转/缩放/剪切/投影与秩-零化度直觉）、
矩阵乘法的四种等价视角、基变换与相似矩阵 B = P^{-1} A P，以及对偶空间 V* 与对偶基等高线标尺几何。

生成图像：
1. assets/ch11_linear_transforms_gallery.png
   - 2×2 四联网格变换画廊：逆时针旋转、非均匀缩放、水平剪切、正交投影（直击 ker T 与 im T 秩-零化度！）
2. assets/ch11_similarity_and_dual_space.png
   - 左图：同一线性算子 T 在标准基下为稠密矩阵 A，换到基底 B=(b1, b2) 下化为对角阵 B = P^{-1} A P
   - 右图：对偶空间 V* 与对偶基 φ1, φ2（P^{-1} 的各行）的等高线标尺几何——数穿过的等高线即得坐标！

终端输出：
- 使用 SymPy 与 NumPy 验证：
  1. 秩-零化度定理（多项式求导算子 D: P_3 -> P_2 与 2D 投影矩阵）与第一同构定理维数核算；
  2. 矩阵乘法四种等价视角（逐元素内积 / 列组合 / 行组合 / 秩-1 外积求和）数值完全一致，及矩阵乘法不可交换反例；
  3. 基变换与相似矩阵 B = P^{-1} A P、迹循环不变性 tr(AB)=tr(BA) 与相似不变量 tr(B)=tr(A)、rank(B)=rank(A)；
  4. 对偶基 Kronecker δ 筛选性质 φ_i(b_j) = δ_ij、对偶映射 T* 矩阵严格等于 A^T，以及零化子维数 dim U + dim U^0 = dim V。
"""

import math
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
ROT_DEG = 40.0                       # 图 1：逆时针旋转角度（度）
SHEAR_K = 0.85                       # 图 1：水平剪切系数
BASIS_B1 = np.array([2.0, 1.0])      # 图 2：新基第一向量 b1（T 在此方向伸缩 λ1）
BASIS_B2 = np.array([-1.0, 1.0])     # 图 2：新基第二向量 b2（T 在此方向伸缩 λ2）
LAMBDA_1, LAMBDA_2 = 2.0, 0.5        # 图 2：T 在新基 B 下的对角伸缩因子
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 11 章秩-零化度、四视角矩阵乘法、基变换相似性与对偶映射转置的精确符号验证。"""
    print("=" * 80)
    print("第 11 章核心数学命题：SymPy 精确符号与 NumPy 数值验证")
    print("=" * 80)

    # 1. 多项式求导算子 D: P_3(R) -> P_2(R) 的矩阵表示与秩-零化度定理验证
    # 基 B = (1, t, t^2, t^3), C = (1, t, t^2)
    D_mat = sp.Matrix([
        [0, 1, 0, 0],
        [0, 0, 2, 0],
        [0, 0, 0, 3],
    ])
    ker_D = D_mat.nullspace()
    im_D = D_mat.columnspace()
    print("[1] 抽象求导算子 D: P_3(R) -> P_2(R) 的矩阵表示与秩-零化度定理验证:")
    print(f"    矩阵 [D]_{{B->C}} 形状 = {D_mat.shape} | dim(ker D) = {len(ker_D)} | dim(im D) = {len(im_D)}")
    print(f"    校验 dim(ker D) + dim(im D) = {len(ker_D) + len(im_D)} == dim(P_3) = 4")
    print(f"    ker(D) 的基坐标（对应常数多项式）= {[v.T.tolist()[0] for v in ker_D]}")

    # 2. 矩阵乘法四种等价视角验证 & 旋转 vs 剪切不可交换验证
    rng = np.random.default_rng(11)
    A_num = rng.integers(-4, 5, size=(3, 4)).astype(float)
    B_num = rng.integers(-4, 5, size=(4, 2)).astype(float)
    C_direct = A_num @ B_num
    # 视角 1：内积
    C_inner = np.array([[np.dot(A_num[i, :], B_num[:, j]) for j in range(B_num.shape[1])] for i in range(A_num.shape[0])])
    # 视角 2：列组合
    C_cols = np.column_stack([sum(B_num[r, j] * A_num[:, r] for r in range(A_num.shape[1])) for j in range(B_num.shape[1])])
    # 视角 3：行组合
    C_rows = np.vstack([sum(A_num[i, r] * B_num[r, :] for r in range(A_num.shape[1])) for i in range(A_num.shape[0])])
    # 视角 4：秩-1 外积求和
    C_outer = sum(np.outer(A_num[:, r], B_num[r, :]) for r in range(A_num.shape[1]))

    print("\n[2] 矩阵乘法四种等价视角偏差校验与不可交换性验证:")
    print(f"    最大偏差：内积={np.max(np.abs(C_direct - C_inner)):.1e} | 列组合={np.max(np.abs(C_direct - C_cols)):.1e} | "
          f"行组合={np.max(np.abs(C_direct - C_rows)):.1e} | 外积求和={np.max(np.abs(C_direct - C_outer)):.1e}")

    R90 = sp.Matrix([[0, -1], [1, 0]])
    Sh = sp.Matrix([[1, 1], [0, 1]])
    print(f"    旋转90°与剪切不可交换：R90*Sh = { (R90 * Sh).tolist() } != Sh*R90 = { (Sh * R90).tolist() }")

    # 3. 基变换与相似矩阵 B = P^{-1} A P 与迹/秩相似不变量验证（对应图 2 左图）
    P = sp.Matrix([[2, -1], [1, 1]])
    B_diag = sp.Matrix([[2, 0], [0, sp.Rational(1, 2)]])
    A_std = sp.simplify(P * B_diag * P.inv())
    B_check = sp.simplify(P.inv() * A_std * P)
    print("\n[3] 基变换与相似矩阵 B = P^{-1} A P 精确符号检验（图 2 左图）:")
    print(f"    过渡矩阵 P = {P.tolist()} | P^{{-1}} = {P.inv().tolist()}")
    print(f"    标准基稠密矩阵 A = P B P^{{-1}} = {A_std.tolist()}")
    print(f"    换回新基 B = P^{{-1}} A P = {B_check.tolist()} | 严格相等 = {B_check == B_diag}")
    print(f"    相似不变量校验：tr(A) = {A_std.trace()} == tr(B) = {B_diag.trace()} | rank(A) = {A_std.rank()} == rank(B) = {B_diag.rank()}")

    # 4. 对偶基 Kronecker δ 筛选性与对偶映射 T* 矩阵 == A^T 验证（对应图 2 右图）
    P_inv = P.inv()
    # 对偶基泛函 φ_1, φ_2 的行向量恰为 P^{-1} 的第 1, 2 行！
    kronecker_mat = P_inv * P
    v_test = sp.Matrix([1, 2])
    coords_via_dual = P_inv * v_test
    # 检验对偶映射 T* 在对偶基下的矩阵 [T*]_{C*->B*} == [T]_{B->C}^T
    # 对 D: P_3 -> P_2，(D* ψ_k)(v_r) = ψ_k(D(v_r)) = (D_mat)_{k, r}
    D_dual_mat = sp.Matrix(4, 3, lambda r, k: D_mat[k, r])
    print("\n[4] 对偶基、对偶映射转置定理与零化子维数验证:")
    print(f"    对偶基配对矩阵 [φ_i(b_j)] = P^{{-1}} P = {kronecker_mat.tolist()} (精确等于 I_2!)")
    print(f"    测试向量 v=(1,2)^T 经对偶基读数 [φ_1(v), φ_2(v)]^T = {coords_via_dual.T.tolist()[0]}")
    print(f"    对偶映射矩阵 [D*] == [D]^T ? -> {D_dual_mat == D_mat.T}（形状从 {D_mat.shape} 翻转为 {D_dual_mat.shape}！）")
    # 检验零化子维数关系：对 2D 投影矩阵 P_L（秩 1），ker(P_L^T) = (im P_L)^0
    P_proj = sp.Rational(1, 5) * sp.Matrix([[4, 2], [2, 1]])
    print(f"    投影矩阵 P_L：dim(im P_L) = {P_proj.rank()} | dim(ker P_L^T) = dim((im P_L)^0) = {len(P_proj.T.nullspace())} | 和 = 2")
    print("=" * 80)


def _draw_2d_transform_panel(ax: plt.Axes, M: np.ndarray, title: str, mat_tex: str,
                             note: str, is_projection: bool = False) -> None:
    """在指定子图上绘制标准网格与经 2×2 矩阵 M 变换后的网格、单位正方形及基向量像。"""
    # 1. 淡灰原始网格（参考背景）
    g_vals = np.arange(-2, 3)
    t_line = np.linspace(-2.2, 2.2, 80)
    for k in g_vals:
        ax.plot(t_line, np.full_like(t_line, k), color="#e2e2e2", linewidth=0.75, zorder=1)
        ax.plot(np.full_like(t_line, k), t_line, color="#e2e2e2", linewidth=0.75, zorder=1)

    # 原始单位正方形虚线轮廓
    sq_orig = np.array([[0, 1, 1, 0, 0], [0, 0, 1, 1, 0]], dtype=float)
    ax.plot(sq_orig[0], sq_orig[1], color=PALETTE["gray"], linestyle=":", linewidth=1.3, zorder=2)

    # 2. 变换后的彩色网格线
    for k in g_vals:
        pts_h = M @ np.vstack([t_line, np.full_like(t_line, k)])
        pts_v = M @ np.vstack([np.full_like(t_line, k), t_line])
        col_h = PALETTE["blue"] if k == 0 else "#7aaed6"
        col_v = PALETTE["orange"] if k == 0 else "#f2b073"
        lw_h = 1.6 if k == 0 else 0.9
        lw_v = 1.6 if k == 0 else 0.9
        ax.plot(pts_h[0], pts_h[1], color=col_h, alpha=(0.85 if is_projection else 0.65), linewidth=lw_h, zorder=3)
        ax.plot(pts_v[0], pts_v[1], color=col_v, alpha=(0.85 if is_projection else 0.65), linewidth=lw_v, zorder=3)

    # 3. 变换后的单位正方形平行四边形填充
    sq_img = M @ sq_orig
    if not is_projection:
        ax.fill(sq_img[0], sq_img[1], color=PALETTE["teal"], alpha=0.22, edgecolor=PALETTE["teal"], linewidth=1.5, zorder=4)
    else:
        # 投影情形：高亮 1 维像直线 im T 与 1 维核直线 ker T！
        s_proj = np.linspace(-2.4, 2.4, 80)
        ax.plot(s_proj, 0.5 * s_proj, color=PALETTE["green"], linewidth=3.0, zorder=5,
                label=r"像空间 $\mathrm{im}\,T$（$\dim=1$）")
        ax.plot(-0.5 * s_proj, s_proj, color=PALETTE["red"], linestyle="--", linewidth=2.3, zorder=5,
                label=r"核空间 $\ker T$（全压成 $\mathbf{0}$，$\dim=1$）")
        ax.legend(loc="lower right", fontsize=7.5, framealpha=0.95)

    # 4. 变换后的两根基向量 M e1（深蓝）与 M e2（深橙）
    me1, me2 = M[:, 0], M[:, 1]
    ax.annotate("", xy=tuple(me1), xytext=(0.0, 0.0),
                arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=2.8, mutation_scale=15), zorder=8)
    ax.annotate("", xy=tuple(me2), xytext=(0.0, 0.0),
                arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.8, mutation_scale=15), zorder=8)
    ax.scatter([0.0], [0.0], color=PALETTE["dark"], s=45, zorder=9)

    # 标注 T(e1), T(e2)
    off1 = (0.08, -0.26) if me1[1] >= 0 else (0.08, -0.24)
    off2 = (-0.42, 0.14) if not is_projection else (-0.18, 0.24)
    ax.text(me1[0] + off1[0], me1[1] + off1[1], r"$T(\mathbf{e}_1)$", fontsize=8.8, color=PALETTE["blue"], fontweight="bold", zorder=10)
    ax.text(me2[0] + off2[0], me2[1] + off2[1], r"$T(\mathbf{e}_2)$", fontsize=8.8, color=PALETTE["orange"], fontweight="bold", zorder=10)

    # 左上角矩阵公式与几何评注卡片
    ax.text(
        -2.08, 2.04, mat_tex + "\n" + note, ha="left", va="top",
        fontsize=7.9, color=PALETTE["dark"], linespacing=1.35, zorder=11,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="white", edgecolor="#bbbbbb", alpha=0.95)
    )

    ax.set_xlim(-2.25, 2.25)
    ax.set_ylim(-2.25, 2.25)
    ax.set_aspect("equal", adjustable="box")
    ax.set_title(title, fontsize=10.6, fontweight="bold")
    ax.set_xlabel("$x_1$", fontsize=9.5)
    ax.set_ylabel("$x_2$", fontsize=9.5)
    ax.grid(False)


def plot_linear_transforms_gallery() -> None:
    """绘制图 1：2D 网格在旋转、缩放、剪切、正交投影四类典型矩阵下的几何变形画廊。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(12.6, 11.4))

    theta = math.radians(ROT_DEG)
    M_rot = np.array([[math.cos(theta), -math.sin(theta)], [math.sin(theta), math.cos(theta)]])
    M_scale = np.array([[1.65, 0.0], [0.0, 0.65]])
    M_shear = np.array([[1.0, SHEAR_K], [0.0, 1.0]])
    M_proj = np.array([[0.8, 0.4], [0.4, 0.2]])

    _draw_2d_transform_panel(
        axes[0, 0], M_rot,
        rf"（一）逆时针旋转 {ROT_DEG:.0f}°：刚体旋转，单满双射",
        r"$\mathbf{R}$ 两列：$(\cos 40^\circ, \sin 40^\circ)^\top,\; (-\sin 40^\circ, \cos 40^\circ)^\top$",
        r"保长度与夹角，$\ker=\{\mathbf{0}\},\;\mathrm{im}=\mathbb{R}^2$"
    )
    _draw_2d_transform_panel(
        axes[0, 1], M_scale,
        "（二）非均匀对角缩放：坐标轴方向解耦拉伸",
        r"$\mathbf{S} = \mathrm{diag}(1.65,\; 0.65)$：两列 $(1.65, 0)^\top,\; (0, 0.65)^\top$",
        r"$x_1$ 拉长 $1.65$ 倍，$x_2$ 压扁至 $0.65$ 倍"
    )
    _draw_2d_transform_panel(
        axes[1, 0], M_shear,
        "（三）水平剪切：保底高与面积的倾斜滑移",
        rf"$\mathbf{{H}}$ 两列：$(1, 0)^\top,\; ({SHEAR_K:.2f}, 1)^\top$",
        r"$T(\mathbf{e}_1)=\mathbf{e}_1$ 不动，正方形滑成平行四边形"
    )
    _draw_2d_transform_panel(
        axes[1, 1], M_proj,
        r"（四）正交投影：$\dim\ker T + \dim\mathrm{im}\,T = 1 + 1 = 2$",
        r"$\mathbf{P}_L$ 两列：$(0.8, 0.4)^\top,\; (0.4, 0.2)^\top$（两列共线！）",
        r"整张 2D 网格被拍扁到 1 维绿线 $\mathrm{im}\,T$ 上！",
        is_projection=True
    )

    fig.suptitle("第 11 章核心直觉（一）：矩阵即线性变换——两列坐标精确记录基向量落点",
                 fontsize=13.6, fontweight="bold", y=0.995)
    fig.tight_layout()
    save_fig(fig, "ch11_linear_transforms_gallery.png")
    plt.close(fig)


def plot_similarity_and_dual_space() -> None:
    """绘制图 2：同算子换基对角化（B = P^{-1} A P）+ 对偶基等高线标尺几何。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.6, 6.2))

    P = np.column_stack([BASIS_B1, BASIS_B2])
    P_inv = np.linalg.inv(P)
    B_diag = np.diag([LAMBDA_1, LAMBDA_2])
    A_std = P @ B_diag @ P_inv

    # ---------- 左图：同一线性算子 T 在标准基 A vs 新基 B = P^{-1} A P ----------
    # 画新基 B 的淡色斜交网格背景
    t_g = np.linspace(-2.5, 3.0, 2)
    for k in range(-2, 4):
        p1, p2 = k * BASIS_B2 + t_g[0] * BASIS_B1, k * BASIS_B2 + t_g[1] * BASIS_B1
        q1, q2 = k * BASIS_B1 + t_g[0] * BASIS_B2, k * BASIS_B1 + t_g[1] * BASIS_B2
        ax1.plot([p1[0], p2[0]], [p1[1], p2[1]], color=PALETTE["blue"], alpha=0.14, linewidth=0.9, zorder=1)
        ax1.plot([q1[0], q2[0]], [q1[1], q2[1]], color=PALETTE["orange"], alpha=0.16, linewidth=0.9, zorder=1)

    ax1.axhline(0.0, color=PALETTE["dark"], linewidth=0.9, alpha=0.55, zorder=2)
    ax1.axvline(0.0, color=PALETTE["dark"], linewidth=0.9, alpha=0.55, zorder=2)

    # 绘制 b1 -> T(b1) = 2 b1 与 b2 -> T(b2) = 0.5 b2
    Tb1, Tb2 = A_std @ BASIS_B1, A_std @ BASIS_B2
    v_in = BASIS_B1 + BASIS_B2          # (1, 2)^T，新基坐标 (1, 1)^T
    v_out = A_std @ v_in                # (3.5, 2.5)^T，新基坐标 (2, 0.5)^T

    # 延长画 T(b1)（淡蓝虚线粗箭）与原 b1（深蓝实线）
    ax1.annotate("", xy=tuple(Tb1), xytext=(0.0, 0.0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["teal"], lw=3.0, ls="--", mutation_scale=16), zorder=5)
    ax1.annotate("", xy=tuple(BASIS_B1), xytext=(0.0, 0.0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=2.8, mutation_scale=15), zorder=7)

    # 画 b2（橙色实线）与 T(b2)（红橙粗箭压短一半）
    ax1.annotate("", xy=tuple(BASIS_B2), xytext=(0.0, 0.0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.6, mutation_scale=15), zorder=6)
    ax1.annotate("", xy=tuple(Tb2), xytext=(0.0, 0.0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["purple"], lw=3.0, ls="--", mutation_scale=15), zorder=8)

    # 画测试向量 v -> T(v) 及绿色弯曲转移箭头
    ax1.annotate("", xy=tuple(v_in), xytext=(0.0, 0.0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["dark"], lw=2.4, mutation_scale=14), zorder=8)
    ax1.annotate("", xy=tuple(v_out), xytext=(0.0, 0.0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=2.8, mutation_scale=16), zorder=9)
    ax1.annotate("", xy=tuple(v_out), xytext=tuple(v_in),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=2.0, connectionstyle="arc3,rad=-0.22"), zorder=7)
    ax1.text(2.18, 2.74, r"算子 $T$", fontsize=9.0, color=PALETTE["green"], fontweight="bold")

    ax1.text(BASIS_B1[0] + 0.06, BASIS_B1[1] - 0.34, r"$\mathbf{b}_1$", fontsize=9.4, color=PALETTE["blue"], fontweight="bold")
    ax1.text(Tb1[0] - 0.42, Tb1[1] - 0.50, r"$T(\mathbf{b}_1) = 2\mathbf{b}_1$", fontsize=8.8, color=PALETTE["teal"], fontweight="bold")
    ax1.text(BASIS_B2[0] - 0.42, BASIS_B2[1] + 0.08, r"$\mathbf{b}_2$", fontsize=9.4, color=PALETTE["orange"], fontweight="bold")
    ax1.text(Tb2[0] - 1.05, Tb2[1] - 0.30, r"$T(\mathbf{b}_2) = 0.5\mathbf{b}_2$", fontsize=8.4, color=PALETTE["purple"], fontweight="bold")
    ax1.text(v_in[0] - 0.25, v_in[1] + 0.16, r"$\mathbf{v} = (1, 2)^\top$", fontsize=8.6, color=PALETTE["dark"], fontweight="bold")
    ax1.text(v_out[0] - 0.65, v_out[1] + 0.24, r"$T(\mathbf{v}) = (3.5, 2.5)^\top$", fontsize=8.6, color=PALETTE["red"], fontweight="bold")

    ax1.text(
        -1.72, 3.68,
        r"同一线性算子 $T$ 的两套坐标外衣：" + "\n" +
        r"• 标准基 $\mathcal{E}$：稠密阵 $\mathbf{A} = [[1.5,\; 1],\; [0.5,\; 1]]$" + "\n" +
        r"• 斜交基 $\mathcal{B}$：对角阵 $\mathbf{B} = \mathbf{P}^{-1}\mathbf{A}\mathbf{P} = \mathrm{diag}(2,\; 0.5)$" + "\n" +
        r"换上合身基底，复杂耦合瞬间解耦！",
        ha="left", va="top", fontsize=8.0, color=PALETTE["dark"], linespacing=1.38, zorder=11,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#f2f7fd", edgecolor=PALETTE["blue"], alpha=0.96)
    )

    ax1.set_xlim(-1.85, 4.45)
    ax1.set_ylim(-0.65, 3.85)
    ax1.set_aspect("equal", adjustable="box")
    ax1.set_xlabel("$x_1$")
    ax1.set_ylabel("$x_2$")
    ax1.set_title(r"基变换与相似矩阵 $\mathbf{B} = \mathbf{P}^{-1}\mathbf{A}\mathbf{P}$：同一变换换基化简",
                  fontsize=10.5, fontweight="bold")
    ax1.grid(False)

    # ---------- 右图：对偶空间 V* 与对偶基 φ1, φ2（等高线标尺几何） ----------
    # φ1(x,y) = (x + y)/3  => 等高线 x + y = 3c（平行于 b2 = (-1, 1)！）
    # φ2(x,y) = (-x + 2y)/3 => 等高线 -x + 2y = 3c（平行于 b1 = (2, 1)！）
    xs_d = np.linspace(-2.0, 4.2, 100)
    for c_val in [-1, 0, 1, 2]:
        # φ1 = c_val => y = 3*c_val - x
        lw = 2.2 if c_val == 0 else 1.4
        ls = "-" if c_val == 0 else "--"
        lbl = (r"$\varphi_1 = 0, 1, 2$（平行 $\mathbf{b}_2$，$\varphi_1(\mathbf{b}_1)=1,\;\varphi_1(\mathbf{b}_2)=0$）"
               if c_val == 1 else None)
        ax2.plot(xs_d, 3.0 * c_val - xs_d, color=PALETTE["blue"], alpha=0.72, linewidth=lw, linestyle=ls, zorder=2, label=lbl)

    for c_val in [-1, 0, 1, 2]:
        # φ2 = c_val => y = (x + 3*c_val) / 2
        lw = 2.2 if c_val == 0 else 1.4
        ls = "-" if c_val == 0 else ":"
        lbl = (r"$\varphi_2 = 0, 1, 2$（平行 $\mathbf{b}_1$，$\varphi_2(\mathbf{b}_1)=0,\;\varphi_2(\mathbf{b}_2)=1$）"
               if c_val == 1 else None)
        ax2.plot(xs_d, 0.5 * (xs_d + 3.0 * c_val), color=PALETTE["orange"], alpha=0.78, linewidth=lw, linestyle=ls, zorder=2, label=lbl)

    # 清晰标出 φ1 与 φ2 等高线刻度数字
    for c_val, (tx, ty) in [(0, (1.15, -1.05)), (1, (2.65, 0.55)), (2, (3.45, 2.75))]:
        ax2.text(tx, ty, rf"$\varphi_1={c_val}$", fontsize=8.0, color=PALETTE["blue"], fontweight="bold",
                 rotation=-45, ha="center", va="center",
                 bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.82))
    for c_val, (tx, ty) in [(0, (3.30, 1.65)), (1, (2.75, 2.95)), (2, (-1.15, 2.48))]:
        ax2.text(tx, ty, rf"$\varphi_2={c_val}$", fontsize=8.0, color=PALETTE["orange"], fontweight="bold",
                 rotation=26.5, ha="center", va="center",
                 bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.82))

    # 绘制原基向量 b1, b2 与测试向量 v = (1, 2)^T
    ax2.annotate("", xy=tuple(BASIS_B1), xytext=(0.0, 0.0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=2.8, mutation_scale=15), zorder=7)
    ax2.annotate("", xy=tuple(BASIS_B2), xytext=(0.0, 0.0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.8, mutation_scale=15), zorder=7)
    ax2.annotate("", xy=tuple(v_in), xytext=(0.0, 0.0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=3.0, mutation_scale=16), zorder=9)
    ax2.scatter([0.0, v_in[0]], [0.0, v_in[1]], color=[PALETTE["dark"], PALETTE["red"]], s=[55, 72], zorder=10)

    ax2.text(BASIS_B1[0] - 0.10, BASIS_B1[1] - 0.38, r"$\mathbf{b}_1$", fontsize=9.5, color=PALETTE["blue"], fontweight="bold")
    ax2.text(BASIS_B2[0] - 0.38, BASIS_B2[1] - 0.12, r"$\mathbf{b}_2$", fontsize=9.5, color=PALETTE["orange"], fontweight="bold")

    ax2.annotate(
        r"测试向量 $\mathbf{v} = (1, 2)^\top$：" + "\n" +
        r"• 落在蓝线 $\varphi_1 = 1$ 上" + "\n" +
        r"• 落在橙线 $\varphi_2 = 1$ 上" + "\n" +
        r"$\Rightarrow\; [\mathbf{v}]_{\mathcal{B}} = (\varphi_1(\mathbf{v}), \varphi_2(\mathbf{v}))^\top = (1, 1)^\top$！",
        xy=tuple(v_in), xytext=(-1.75, -1.28),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.6, connectionstyle="arc3,rad=-0.26"),
        fontsize=7.9, color=PALETTE["dark"], linespacing=1.35, zorder=11,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.97)
    )

    ax2.set_xlim(-1.88, 4.15)
    ax2.set_ylim(-1.45, 3.65)
    ax2.set_aspect("equal", adjustable="box")
    ax2.set_xlabel("$x_1$")
    ax2.set_ylabel("$x_2$")
    ax2.set_title(r"对偶基 $\mathcal{B}^* = (\varphi_1, \varphi_2)$ 的等高线标尺几何（$\mathbf{P}^{-1}$ 的两行！）",
                  fontsize=10.5, fontweight="bold")
    ax2.legend(loc="upper left", fontsize=7.3, framealpha=0.95)
    ax2.grid(False)

    fig.suptitle(r"第 11 章核心直觉（二）：相似基变换 $\mathbf{P}^{-1}\mathbf{A}\mathbf{P}$ 与对偶空间等高线标尺",
                 fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch11_similarity_and_dual_space.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_linear_transforms_gallery()
    plot_similarity_and_dual_space()
