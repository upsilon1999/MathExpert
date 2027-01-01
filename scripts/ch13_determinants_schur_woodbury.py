"""
第 13 章配套脚本：行列式有向体积与定向几何、分块矩阵 Schur 补、
矩阵行列式引理与 Sherman-Morrison-Woodbury 恒等式的符号校验与数值加速实验。

生成图像：
1. assets/ch13_determinant_volume_and_orientation.png
   - 左图：2D 单位正方形在正行列式（拉伸保定向）、剪切（面积守恒 det=1）、
           负行列式（面积缩放 + 定向翻转）与奇异矩阵（坍缩为线段 det=0）下的几何变换对比
   - 右图：3D 单位立方体在 3×3 矩阵作用下的平行六面体有向体积缩放（|det B| 倍体积）
2. assets/ch13_schur_and_woodbury_speedup.png
   - 左图：同一 2×2 分块矩阵 M = [[A, U], [-V, C^{-1}]] 的双路 Schur 消元结构图解
           （一箭双雕推导出矩阵行列式引理与 Sherman-Morrison-Woodbury 求逆恒等式）
   - 右图：求解 (D + U C V) x = b 时直接稠密求解 O(n^3) vs Woodbury 恒等式 O(n k^2 + k^3)
           的双对数实测耗时对比与机器精度验证

终端输出：
- 使用 SymPy 与 NumPy 验证：
  1. 例题 13.1：4×4 矩阵行列式（PLU / Leibniz / SymPy 一致性）与 4×4 Vandermonde 符号因式分解；
  2. 例题 13.2：非交换分块矩阵的 Schur 补行列式、Banachiewicz 分块逆与 det(AD-BC) 陷阱证伪；
  3. 跨章闭环 Ch 12：顺序主子式非零判别无行交换 LU 存在性正反例验证；
  4. 例题 13.3：α I_n + β 1 1^T 的矩阵行列式引理与 Sherman-Morrison 符号闭式逆验证；
  5. Sylvester 行列式恒等式 det(I_n + U V) = det(I_k + V U) 与 Woodbury 恒等式实测精度/加速比。
"""

import sys
import time
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, FancyArrowPatch
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import sympy as sp
from scipy import linalg

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
# 图 1 右图：3×3 体积缩放演示矩阵（各列为平行六面体的三条棱向量）
MAT_3D_VOL = np.array([
    [1.6, 0.5, 0.3],
    [0.2, 1.4, 0.4],
    [0.1, 0.2, 1.3],
], dtype=float)

# 图 2 右图：Woodbury 基准计时实验参数
WOODBURY_RANK_K = 10                                  # 低秩微扰的秩 k（满足 k << n）
WOODBURY_N_LIST = [100, 200, 400, 700, 1100, 1600, 2200]  # 矩阵维度 n 梯度
BENCH_REPEATS = 5                                     # 每个维度重复计时取中位数，消除偶发抖动
# ==============================================================================


def solve_woodbury_diag(diag_a: np.ndarray, U: np.ndarray, C: np.ndarray,
                        V: np.ndarray, b: np.ndarray) -> np.ndarray:
    """
    利用 Sherman-Morrison-Woodbury 恒等式精确求解 (diag(a) + U C V) x = b：
        (A + U C V)^{-1} b = A^{-1} b - A^{-1} U (C^{-1} + V A^{-1} U)^{-1} V A^{-1} b
    其中 A = diag(diag_a) 为可逆对角阵，全程仅需 O(n k^2 + k^3) 运算，绝不显式构造 n×n 稠密矩阵！
    """
    # 第 1 步：计算 A^{-1} b 与 A^{-1} U（对角阵求逆只需逐行相除，耗时 O(n k)）
    inv_a = 1.0 / diag_a
    a_inv_b = inv_a * b                          # 形状 (n,)
    a_inv_u = inv_a[:, None] * U                 # 形状 (n, k)

    # 第 2 步：构造 k×k 小矩阵（电容矩阵）M_cap = C^{-1} + V A^{-1} U，耗时 O(n k^2 + k^3)
    c_inv = np.linalg.inv(C)
    m_cap = c_inv + V @ a_inv_u                  # 形状 (k, k)

    # 第 3 步：求解 k 维小线性方程组 M_cap w = V (A^{-1} b)，耗时 O(k^3)
    rhs_small = V @ a_inv_b                      # 形状 (k,)
    w = np.linalg.solve(m_cap, rhs_small)        # 形状 (k,)

    # 第 4 步：合并低秩修正项，耗时 O(n k)
    return a_inv_b - a_inv_u @ w


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 13 章行列式、Vandermonde、Schur 补与 Woodbury 恒等式的完整符号与数值校验。"""
    print("=" * 84)
    print("第 13 章核心数学命题：SymPy 精确符号与 NumPy / SciPy 数值验证")
    print("=" * 84)

    # 1. 例题 13.1：4×4 矩阵行列式（PLU 乘积 vs SymPy 精确值）+ Vandermonde 符号分解
    A_ex1 = sp.Matrix([
        [2,  1,  0, -1],
        [4,  3,  2,  1],
        [2,  2,  5,  3],
        [-2, 0,  3,  4],
    ])
    det_sym = A_ex1.det()
    P_sc, L_sc, U_sc = linalg.lu(np.array(A_ex1.tolist(), dtype=float))
    # 注意：scipy.linalg.lu 返回 A = P_sc L_sc U_sc，故 det(A) = det(P_sc) * prod(diag(U_sc))
    det_plu = np.linalg.det(P_sc) * np.prod(np.diag(U_sc))
    print("[1] 例题 13.1：4×4 矩阵行列式与 Vandermonde 行列式符号校验:")
    print(f"    SymPy 精确 det(A) = {det_sym} | PLU 主元连乘 (-1)^s ∏ u_ii = {det_plu:.6f}")

    x1, x2, x3, x4 = sp.symbols("x1 x2 x3 x4")
    V_mat = sp.Matrix([
        [1, x1, x1**2, x1**3],
        [1, x2, x2**2, x2**3],
        [1, x3, x3**2, x3**3],
        [1, x4, x4**2, x4**3],
    ])
    v_det_factored = sp.factor(V_mat.det())
    v_expected = (x2 - x1) * (x3 - x1) * (x4 - x1) * (x3 - x2) * (x4 - x2) * (x4 - x3)
    print(f"    4×4 Vandermonde 符号展开因式分解 == ∏(x_j - x_i) ? -> {sp.simplify(v_det_factored - v_expected) == 0}")

    # 2. 例题 13.2：非交换分块矩阵 Schur 补、分块求逆与 det(AD-BC) 陷阱证伪
    A_blk = sp.Matrix([[1, 2], [0, 1]])
    B_blk = sp.Matrix([[1, 0], [2, 1]])
    C_blk = sp.Matrix([[0, 1], [1, 1]])
    D_blk = sp.Matrix([[3, 2], [0, 1]])
    M_blk = sp.BlockMatrix([[A_blk, B_blk], [C_blk, D_blk]]).as_explicit()

    A_inv = A_blk.inv()
    S_schur = D_blk - C_blk * A_inv * B_blk
    S_inv = S_schur.inv()

    # 按 Banachiewicz 分块逆公式手工拼装
    M_inv_formula = sp.BlockMatrix([
        [A_inv + A_inv * B_blk * S_inv * C_blk * A_inv, -A_inv * B_blk * S_inv],
        [-S_inv * C_blk * A_inv,                         S_inv],
    ]).as_explicit()

    det_M = M_blk.det()
    det_schur = A_blk.det() * S_schur.det()
    det_wrong_ad_bc = (A_blk * D_blk - B_blk * C_blk).det()
    det_wrong_ad_cb = (A_blk * D_blk - C_blk * B_blk).det()

    print("\n[2] 例题 13.2：非交换 4×4 分块矩阵 Schur 补与分块求逆全校验:")
    print(f"    Schur 补 S = D - C A^{{-1}} B = {S_schur.tolist()}")
    print(f"    真 det(M) = {det_M} | det(A)·det(S) = {det_schur}（完全一致！）")
    print(f"    ⚠️ 非交换反例：det(AD - BC) = {det_wrong_ad_bc}，det(AD - CB) = {det_wrong_ad_cb}（全错！）")
    print(f"    Banachiewicz 分块逆 == M.inv() 逐元精确相等 ? -> {M_inv_formula == M_blk.inv()}")
    print(f"    M^{-1} 精确整数矩阵 = {M_blk.inv().tolist()}")
    print(f"    伴随矩阵检验 M * adj(M) == det(M) * I_4 ? -> {M_blk * M_blk.adjugate() == det_M * sp.eye(4)}")

    # 3. 跨章闭环 Ch 12：顺序主子式与无行交换 LU 存在条件校验
    A_nolup = sp.Matrix([[1, 2, 3], [2, 4, 7], [3, 5, 8]])  # 2 阶顺序主子式 = 1*4 - 2*2 = 0，但 det(A) != 0！
    print("\n[3] 跨章闭环 Ch 12：顺序主子式判定无行交换 LU 存在性:")
    print(f"    反例矩阵 A = {A_nolup.tolist()} | det(A) = {A_nolup.det()} (可逆！)")
    print(f"    顺序主子式 Δ_1 = {A_nolup[:1, :1].det()}, Δ_2 = {A_nolup[:2, :2].det()} (=0 -> 必触发行交换！)")

    # 4. 例题 13.3：α I_n + β 1 1^T 的行列式引理与 Sherman-Morrison 符号验证
    alpha, beta = sp.symbols("alpha beta", nonzero=True)
    n_sm = 4
    ones = sp.ones(n_sm, 1)
    M_sm = alpha * sp.eye(n_sm) + beta * (ones * ones.T)
    det_sm_formula = alpha**(n_sm - 1) * (alpha + n_sm * beta)
    inv_sm_formula = (sp.eye(n_sm) / alpha) - (beta / (alpha * (alpha + n_sm * beta))) * (ones * ones.T)
    print("\n[4] 例题 13.3：M = α I_4 + β 1 1^T 矩阵行列式引理与 Sherman-Morrison 符号校验:")
    print(f"    det(M) == α^3 (α + 4β) ? -> {sp.simplify(M_sm.det() - det_sm_formula) == 0}")
    print(f"    M * M_inv_SM == I_4 ?    -> {sp.simplify(M_sm * inv_sm_formula - sp.eye(n_sm)) == sp.zeros(n_sm)}")

    # 5. Sylvester 行列式恒等式与一般长方形矩阵的 Woodbury 恒等式数值高精度验证
    rng = np.random.default_rng(13)
    n_test, k_test = 120, 6
    A_num = rng.standard_normal((n_test, n_test)) + 4.0 * np.eye(n_test)
    U_num = rng.standard_normal((n_test, k_test))
    V_num = rng.standard_normal((k_test, n_test))
    C_num = rng.standard_normal((k_test, k_test)) + 3.0 * np.eye(k_test)

    # Sylvester: det(I_n + U V) == det(I_k + V U)
    sylv_lhs = np.linalg.det(np.eye(n_test) + 0.1 * U_num @ V_num)
    sylv_rhs = np.linalg.det(np.eye(k_test) + 0.1 * V_num @ U_num)
    sylv_rel = abs(sylv_lhs - sylv_rhs) / abs(sylv_lhs)

    # 广义矩阵行列式引理（用 slogdet 防止高维溢出）
    _, logdet_lhs = np.linalg.slogdet(A_num + U_num @ C_num @ V_num)
    A_inv_num = np.linalg.inv(A_num)
    C_inv_num = np.linalg.inv(C_num)
    _, ld_A = np.linalg.slogdet(A_num)
    _, ld_C = np.linalg.slogdet(C_num)
    _, ld_cap = np.linalg.slogdet(C_inv_num + V_num @ A_inv_num @ U_num)
    logdet_rhs = ld_A + ld_C + ld_cap

    # Woodbury 完整矩阵求逆相对误差
    inv_direct = np.linalg.inv(A_num + U_num @ C_num @ V_num)
    inv_woodbury = A_inv_num - A_inv_num @ U_num @ np.linalg.inv(C_inv_num + V_num @ A_inv_num @ U_num) @ V_num @ A_inv_num
    wood_rel_err = np.linalg.norm(inv_direct - inv_woodbury, "fro") / np.linalg.norm(inv_direct, "fro")

    print("\n[5] Sylvester 行列式恒等式、矩阵行列式引理与 Woodbury 数值精度校验 (n=120, k=6):")
    print(f"    Sylvester 相对误差 |det(I_n+UV) - det(I_k+VU)| / |lhs| = {sylv_rel:.2e}")
    print(f"    对数行列式引理残差 |ln|A+UCV| - (ln|A|+ln|C|+ln|C^{{-1}}+VA^{{-1}}U|)| = {abs(logdet_lhs - logdet_rhs):.2e}")
    print(f"    Woodbury 逆矩阵 Frobenius 相对误差 = {wood_rel_err:.2e}")
    print("=" * 84)


def _draw_parallelogram(ax: plt.Axes, M: np.ndarray, origin: np.ndarray,
                        fc: str, ec: str, label_title: str, det_str: str,
                        orient_mode: str) -> None:
    """在指定偏移中心绘制 2×2 矩阵作用在单位正方形上的像（含列向量箭头与定向弯曲箭头）。"""
    c1 = M[:, 0]
    c2 = M[:, 1]
    pts = np.array([origin, origin + c1, origin + c1 + c2, origin + c2])

    # 原始参考单位正方形（浅灰虚线）
    u_pts = np.array([origin, origin + [1.0, 0.0], origin + [1.0, 1.0], origin + [0.0, 1.0]])
    ax.add_patch(Polygon(u_pts, closed=True, facecolor="#f1f5f9", edgecolor="#94a3b8",
                         linestyle="--", linewidth=1.1, alpha=0.75, zorder=2))

    # 变换后的平行四边形（或退化线段）
    if orient_mode != "zero":
        ax.add_patch(Polygon(pts, closed=True, facecolor=fc, edgecolor=ec,
                             linewidth=2.0, alpha=0.35, zorder=3))
        ax.add_patch(Polygon(pts, closed=True, facecolor="none", edgecolor=ec,
                             linewidth=1.9, zorder=4))
    else:
        ax.plot([origin[0], origin[0] + c1[0] + c2[0]],
                [origin[1], origin[1] + c1[1] + c2[1]],
                color=ec, linewidth=3.4, zorder=5)

    # 绘制列向量 a_1（实线深色）与 a_2（橙色/紫色区分第一列与第二列顺序！）
    ax.annotate("", xy=origin + c1, xytext=origin,
                arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=2.3, mutation_scale=13), zorder=6)
    ax.annotate("", xy=origin + c2, xytext=origin,
                arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.3, mutation_scale=13), zorder=6)

    # 标注 a_1, a_2（按四种几何形态精细定位，避免与箭头和文字框重叠）
    if orient_mode == "pos":
        ax.text(origin[0] + c1[0] * 0.62, origin[1] + c1[1] * 0.62 - 0.24, r"$\mathbf{a}_1$",
                color=PALETTE["blue"], fontsize=9.2, fontweight="bold", zorder=8)
        ax.text(origin[0] + c2[0] * 0.56 - 0.28, origin[1] + c2[1] * 0.56 + 0.06, r"$\mathbf{a}_2$",
                color="#c2410c", fontsize=9.2, fontweight="bold", zorder=8)
    elif orient_mode == "shear":
        ax.text(origin[0] + 0.52, origin[1] - 0.24, r"$\mathbf{a}_1$",
                color=PALETTE["blue"], fontsize=9.2, fontweight="bold", zorder=8)
        ax.text(origin[0] + c2[0] * 0.45 - 0.26, origin[1] + c2[1] * 0.58 + 0.08, r"$\mathbf{a}_2$",
                color="#c2410c", fontsize=9.2, fontweight="bold", zorder=8)
    elif orient_mode == "neg":
        ax.text(origin[0] + c1[0] * 0.52 - 0.28, origin[1] + c1[1] * 0.62 + 0.04, r"$\mathbf{a}_1$",
                color=PALETTE["blue"], fontsize=9.2, fontweight="bold", zorder=8)
        ax.text(origin[0] + c2[0] * 0.62 + 0.04, origin[1] + c2[1] * 0.62 - 0.26, r"$\mathbf{a}_2$",
                color="#c2410c", fontsize=9.2, fontweight="bold", zorder=8)
    else:
        ax.text(origin[0] + c1[0] * 0.80 - 0.16, origin[1] + c1[1] * 0.80 + 0.24, r"$\mathbf{a}_1$",
                color=PALETTE["blue"], fontsize=9.2, fontweight="bold", zorder=8)
        ax.text(origin[0] + c2[0] * 0.45 - 0.20, origin[1] + c2[1] * 0.45 + 0.20, r"$\mathbf{a}_2$",
                color="#c2410c", fontsize=9.2, fontweight="bold", zorder=8)

    # 定向小弧线：从 a_1 方向扫向 a_2 方向
    if orient_mode in ("pos", "shear", "neg"):
        p_start = origin + 0.36 * c1 / (np.linalg.norm(c1) + 1e-12)
        p_end = origin + 0.36 * c2 / (np.linalg.norm(c2) + 1e-12)
        rad = 0.32 if orient_mode != "neg" else -0.32
        arc = FancyArrowPatch(
            p_start, p_end,
            connectionstyle=f"arc3,rad={rad}",
            arrowstyle="-|>", mutation_scale=11,
            color=ec, linewidth=1.8, zorder=7
        )
        ax.add_patch(arc)
        # 在平行四边形重心标注定向文字
        center = origin + 0.5 * (c1 + c2)
        orient_txt = "逆时针 (+)" if orient_mode != "neg" else "顺时针 (−)"
        ax.text(center[0], center[1], orient_txt, ha="center", va="center",
                fontsize=8.2, fontweight="bold", color=ec, zorder=9,
                bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor=ec, alpha=0.90))
    else:
        ax.text(origin[0] + 1.42, origin[1] + 0.22, "压扁共线！\n面积 = 0",
                ha="center", va="center", fontsize=8.0, fontweight="bold", color=ec, zorder=9,
                bbox=dict(boxstyle="round,pad=0.18", facecolor="#faf5ff", edgecolor=ec, alpha=0.95))

    # 子卡片标题与 det 值
    ax.text(origin[0] + 0.85, origin[1] + 2.02, f"{label_title}\n{det_str}",
            ha="center", va="center", fontsize=8.8, fontweight="bold", color=PALETTE["dark"],
            linespacing=1.30,
            bbox=dict(boxstyle="round,pad=0.22", facecolor="#f8fafc", edgecolor="#cbd5e1", alpha=0.95))


def plot_determinant_volume_and_orientation() -> None:
    """绘制图 1：左图 2D 四象限有向面积与定向翻转画廊 + 右图 3D 平行六面体有向体积缩放。"""
    apply_style()
    fig = plt.figure(figsize=(15.2, 6.6))
    ax1 = fig.add_subplot(1, 2, 1)
    ax2 = fig.add_subplot(1, 2, 2, projection="3d")

    # ---------- 左图：2D 行列式 = 有向面积缩放 + 定向指示器 ----------
    ax1.set_xlim(-0.55, 6.35)
    ax1.set_ylim(-0.55, 5.65)
    ax1.set_aspect("equal")
    ax1.axis("off")

    # 四个典型 2×2 矩阵在 2×2 网格展示（每格带浅灰虚线参考单位正方形）
    # (1) 左上：一般拉伸保定向 det = +2.2
    A_pos = np.array([[1.6, 0.4], [0.3, 1.45]])
    _draw_parallelogram(ax1, A_pos, np.array([0.10, 3.00]),
                        PALETTE["blue"], PALETTE["blue"],
                        "① 拉伸变形（保逆时针定向）", r"$\det(\mathbf{A}_1) = +2.20$", "pos")

    # (2) 右上：初等剪切 det = +1.0（倍加行/列不改有向面积！）
    A_shear = np.array([[1.0, 0.85], [0.0, 1.0]])
    _draw_parallelogram(ax1, A_shear, np.array([3.50, 3.00]),
                        PALETTE["green"], "#15803d",
                        "② 剪切变换（底高不变，面积守恒）", r"$\det(\mathbf{E}) = +1.00$", "shear")

    # (3) 左下：负行列式翻转定向 det = -1.60（精确值 0.4*0.5 - 1.5*1.2 = -1.60！）
    A_neg = np.array([[0.40, 1.50], [1.20, 0.50]])
    _draw_parallelogram(ax1, A_neg, np.array([0.10, 0.05]),
                        PALETTE["red"], PALETTE["red"],
                        "③ 镜像翻转（逆时针 → 顺时针！）", r"$\det(\mathbf{A}_2) = -1.60$", "neg")

    # (4) 右下：奇异退化 det = 0（两列共线，面积塌缩归零）
    A_zero = np.array([[1.20, 0.60], [0.80, 0.40]])
    _draw_parallelogram(ax1, A_zero, np.array([3.50, 0.05]),
                        PALETTE["purple"], PALETTE["purple"],
                        "④ 奇异退化（两列线性相关）", r"$\det(\mathbf{A}_0) = 0$", "zero")

    # 底部图例说明
    ax1.text(2.90, -0.42,
             r"灰虚线方框 = 原始单位正方形（面积 $+1$）；蓝箭头 = 第一列 $\mathbf{a}_1$，橙箭头 = 第二列 $\mathbf{a}_2$",
             ha="center", va="center", fontsize=8.4, color="#475569", fontweight="bold")
    ax1.set_title(r"2D 几何本质：$\det(\mathbf{A})$ = 平行四边形的有向面积（绝对值缩放 + 符号记定向）",
                  fontsize=10.6, fontweight="bold", pad=8)

    # ---------- 右图：3D 平行六面体有向体积缩放 ----------
    B = MAT_3D_VOL
    b1, b2, b3 = B[:, 0], B[:, 1], B[:, 2]
    det_B = np.linalg.det(B)

    def _box_faces(v1: np.ndarray, v2: np.ndarray, v3: np.ndarray) -> list[list[np.ndarray]]:
        o = np.zeros(3)
        p000, p100, p010, p001 = o, v1, v2, v3
        p110, p101, p011, p111 = v1 + v2, v1 + v3, v2 + v3, v1 + v2 + v3
        return [
            [p000, p100, p110, p010],  # 底面
            [p001, p101, p111, p011],  # 顶面
            [p000, p100, p101, p001],
            [p010, p110, p111, p011],
            [p000, p010, p011, p001],
            [p100, p110, p111, p101],
        ]

    # 1) 原始单位立方体（浅灰透明线框）
    unit_faces = _box_faces(np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]), np.array([0.0, 0.0, 1.0]))
    poly_unit = Poly3DCollection(unit_faces, facecolors="#e2e8f0", edgecolors="#64748b",
                                 linewidths=1.0, linestyles="--", alpha=0.18)
    ax2.add_collection3d(poly_unit)

    # 2) 变换后的 3D 平行六面体（半透明淡蓝）
    trans_faces = _box_faces(b1, b2, b3)
    poly_trans = Poly3DCollection(trans_faces, facecolors="#93c5fd", edgecolors=PALETTE["blue"],
                                  linewidths=1.35, alpha=0.22)
    ax2.add_collection3d(poly_trans)

    # 高亮底面平行四边形（b1, b2 张成，绿色斜底面）
    base_face = Poly3DCollection([[np.zeros(3), b1, b1 + b2, b2]],
                                 facecolors="#86efac", edgecolors="#15803d", linewidths=1.8, alpha=0.40)
    ax2.add_collection3d(base_face)

    # 画三条主棱向量 b1, b2, b3
    ax2.quiver(0, 0, 0, b1[0], b1[1], b1[2], color=PALETTE["blue"], linewidth=2.6, arrow_length_ratio=0.11)
    ax2.quiver(0, 0, 0, b2[0], b2[1], b2[2], color=PALETTE["orange"], linewidth=2.6, arrow_length_ratio=0.11)
    ax2.quiver(0, 0, 0, b3[0], b3[1], b3[2], color=PALETTE["red"], linewidth=2.6, arrow_length_ratio=0.11)

    # 绘制垂直高度虚线（从 b3 顶点向 span(b1, b2) 底面投影的垂足）
    n_vec = np.cross(b1, b2)
    n_unit = n_vec / np.linalg.norm(n_vec)
    h_val = float(np.dot(b3, n_unit))
    foot = b3 - h_val * n_unit
    ax2.plot([b3[0], foot[0]], [b3[1], foot[1]], [b3[2], foot[2]],
             color=PALETTE["purple"], linestyle=":", linewidth=2.2)
    ax2.scatter([foot[0]], [foot[1]], [foot[2]], color=PALETTE["purple"], s=34)

    # 文字标注（将“高 h”放置在多面体左侧前外方并引向高度虚线，避免被 3D 透明面遮挡）
    ax2.text(b1[0] + 0.08, b1[1] - 0.14, b1[2], r"$\mathbf{b}_1$", color=PALETTE["blue"], fontsize=10.5, fontweight="bold")
    ax2.text(b2[0] + 0.06, b2[1] + 0.14, b2[2] + 0.08, r"$\mathbf{b}_2$", color="#c2410c", fontsize=10.5, fontweight="bold")
    ax2.text(b3[0] - 0.16, b3[1], b3[2] + 0.12, r"$\mathbf{b}_3$", color=PALETTE["red"], fontsize=10.5, fontweight="bold")
    mid_h = 0.5 * (b3 + foot)
    ax2.text(mid_h[0] - 0.25, mid_h[1] - 0.55, mid_h[2] + 0.05, f"高 $h={h_val:.2f}$",
             color=PALETTE["purple"], fontsize=9.0, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor=PALETTE["purple"], alpha=0.96))

    # 角落信息盒
    base_area = float(np.linalg.norm(n_vec))
    ax2.text2D(0.03, 0.94,
               f"单位立方体体积（灰虚线）= $1.00$\n"
               f"绿底面积 $\\|\\mathbf{{b}}_1 \\times \\mathbf{{b}}_2\\| = {base_area:.2f}$，高 $h = {h_val:.2f}$\n"
               f"平行六面体有向体积 $\\det(\\mathbf{{B}}) = {det_B:.2f} > 0$（右手系）",
               transform=ax2.transAxes, fontsize=8.5, va="top", color=PALETTE["dark"], linespacing=1.42,
               bbox=dict(boxstyle="round,pad=0.30", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.95))

    ax2.set_xlim(0.0, 2.45)
    ax2.set_ylim(0.0, 2.25)
    ax2.set_zlim(0.0, 1.95)
    ax2.set_xlabel("$x$", fontsize=10, labelpad=4)
    ax2.set_ylabel("$y$", fontsize=10, labelpad=4)
    ax2.set_zlabel("$z$", fontsize=10, labelpad=4)
    ax2.view_init(elev=22, azim=-56)
    ax2.set_title(r"3D 几何本质：$\det(\mathbf{B})$ = 平行六面体有向体积（底面积 $\times$ 高）",
                  fontsize=10.6, fontweight="bold", pad=8)

    fig.suptitle(r"第 13 章核心直觉（一）：行列式的几何灵魂——有向体积缩放因子与空间定向指示器",
                 fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch13_determinant_volume_and_orientation.png")
    plt.close(fig)


def plot_schur_and_woodbury_speedup() -> None:
    """绘制图 2：左图分块矩阵双路 Schur 消元推导图解 + 右图 Woodbury 求解实测耗时对比。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.4), gridspec_kw={"width_ratios": [1.08, 1.0]})

    # ---------- 左图：同一块矩阵 M 的双路 Schur 消元一箭双雕图解 ----------
    ax1.set_xlim(0.0, 10.0)
    ax1.set_ylim(0.0, 8.2)
    ax1.axis("off")

    # 顶部母矩阵盒子（含 2×2 彩色分块结构示意：清晰标出 n×n 大块 A 与 k×k 小块 C^{-1}）
    ax1.add_patch(FancyBboxPatch((1.35, 5.95), 7.30, 2.05, boxstyle="round,pad=0.14",
                                 facecolor="#f8fafc", edgecolor="#64748b", linewidth=1.8))
    ax1.text(5.00, 7.72, r"同一个分块母矩阵 $\mathbf{M} \in \mathbb{F}^{(n+k)\times(n+k)}$（设 $\mathbf{A},\; \mathbf{C}$ 皆可逆）",
             ha="center", va="center", fontsize=9.4, fontweight="bold", color=PALETTE["dark"])

    # 绘制矢量 2×2 分块矩阵 M = [ [A, U], [-V, C^{-1}] ]
    ax1.text(2.45, 6.80, r"$\mathbf{M} =$", ha="center", va="center", fontsize=11.0, fontweight="bold", color=PALETTE["dark"])
    # 左方括号
    ax1.plot([3.12, 2.98, 2.98, 3.12], [7.42, 7.42, 6.18, 6.18], color=PALETTE["dark"], lw=1.8)
    # 右方括号
    ax1.plot([6.10, 6.24, 6.24, 6.10], [7.42, 7.42, 6.18, 6.18], color=PALETTE["dark"], lw=1.8)
    # 四个子块格子（左上 A 为大蓝块，右下 C^{-1} 为小橙块，直观体现 n >> k！）
    ax1.add_patch(FancyBboxPatch((3.16, 6.66), 1.72, 0.70, boxstyle="round,pad=0.02",
                                 facecolor="#dbeafe", edgecolor=PALETTE["blue"], lw=1.4))
    ax1.text(4.02, 7.01, r"$\mathbf{A}\;(n\times n)$", ha="center", va="center",
             fontsize=8.8, fontweight="bold", color=PALETTE["blue"])
    ax1.add_patch(FancyBboxPatch((4.96, 6.66), 1.08, 0.70, boxstyle="round,pad=0.02",
                                 facecolor="#f1f5f9", edgecolor="#94a3b8", lw=1.2))
    ax1.text(5.50, 7.01, r"$\mathbf{U}\;(n\times k)$", ha="center", va="center",
             fontsize=8.3, color=PALETTE["dark"])
    ax1.add_patch(FancyBboxPatch((3.16, 6.22), 1.72, 0.38, boxstyle="round,pad=0.02",
                                 facecolor="#f1f5f9", edgecolor="#94a3b8", lw=1.2))
    ax1.text(4.02, 6.41, r"$-\mathbf{V}\;(k\times n)$", ha="center", va="center",
             fontsize=8.3, color=PALETTE["dark"])
    ax1.add_patch(FancyBboxPatch((4.96, 6.22), 1.08, 0.38, boxstyle="round,pad=0.02",
                                 facecolor="#ffedd5", edgecolor=PALETTE["orange"], lw=1.4))
    ax1.text(5.50, 6.41, r"$\mathbf{C}^{-1}\;(k\times k)$", ha="center", va="center",
             fontsize=8.3, fontweight="bold", color="#c2410c")
    ax1.text(7.42, 6.80, "两种块消元顺序\n必得同一个\n行列式与逆矩阵！", ha="center", va="center",
             fontsize=8.0, color="#475569", linespacing=1.35)

    # 左右分支箭头
    ax1.annotate("", xy=(2.48, 5.25), xytext=(3.85, 5.92),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=2.2))
    ax1.annotate("", xy=(7.52, 5.25), xytext=(6.15, 5.92),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.2))
    ax1.text(1.95, 5.62, r"路径 A：先消左上 $\mathbf{A}$", ha="center", va="center",
             fontsize=8.3, fontweight="bold", color=PALETTE["blue"])
    ax1.text(8.05, 5.62, r"路径 B：先消右下 $\mathbf{C}^{-1}$", ha="center", va="center",
             fontsize=8.3, fontweight="bold", color="#c2410c")

    # 左分支盒（LDU，以 A 为主元）
    ax1.add_patch(FancyBboxPatch((0.20, 2.95), 4.52, 2.24, boxstyle="round,pad=0.12",
                                 facecolor="#f0f9ff", edgecolor=PALETTE["blue"], linewidth=1.6))
    ax1.text(2.46, 4.90, r"$\mathbf{A}$ 的 Schur 补（仅 $k\times k$ 小块！）",
             ha="center", va="center", fontsize=8.6, fontweight="bold", color=PALETTE["blue"])
    ax1.text(2.46, 4.35, r"$\mathbf{S}_{\mathbf{A}} = \mathbf{C}^{-1} + \mathbf{V}\mathbf{A}^{-1}\mathbf{U}$",
             ha="center", va="center", fontsize=9.6, fontweight="bold", color=PALETTE["dark"])
    ax1.text(2.46, 3.52,
             r"$\det(\mathbf{M}) = \det(\mathbf{A})\,\det(\mathbf{S}_{\mathbf{A}})$" + "\n" +
             r"$(\mathbf{M}^{-1})_{11} = \mathbf{A}^{-1} - \mathbf{A}^{-1}\mathbf{U}\mathbf{S}_{\mathbf{A}}^{-1}\mathbf{V}\mathbf{A}^{-1}$",
             ha="center", va="center", fontsize=8.2, color=PALETTE["dark"], linespacing=1.48)

    # 右分支盒（UDL，以 C^{-1} 为主元）
    ax1.add_patch(FancyBboxPatch((5.28, 2.95), 4.52, 2.24, boxstyle="round,pad=0.12",
                                 facecolor="#fff7ed", edgecolor=PALETTE["orange"], linewidth=1.6))
    ax1.text(7.54, 4.90, r"$\mathbf{C}^{-1}$ 的 Schur 补（目标 $n\times n$ 大阵！）",
             ha="center", va="center", fontsize=8.6, fontweight="bold", color="#c2410c")
    ax1.text(7.54, 4.35, r"$\mathbf{S}_{\mathbf{C}^{-1}} = \mathbf{A} + \mathbf{U}\mathbf{C}\mathbf{V}$",
             ha="center", va="center", fontsize=9.6, fontweight="bold", color=PALETTE["dark"])
    ax1.text(7.54, 3.52,
             r"$\det(\mathbf{M}) = \det(\mathbf{C}^{-1})\,\det(\mathbf{A} + \mathbf{U}\mathbf{C}\mathbf{V})$" + "\n" +
             r"$(\mathbf{M}^{-1})_{11} = (\mathbf{A} + \mathbf{U}\mathbf{C}\mathbf{V})^{-1}$",
             ha="center", va="center", fontsize=8.2, color=PALETTE["dark"], linespacing=1.48)

    # 汇合箭头（留足中间文字缓冲空间，杜绝重叠）
    ax1.annotate("", xy=(2.46, 2.15), xytext=(2.46, 2.92),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["green"], lw=2.2))
    ax1.annotate("", xy=(7.54, 2.15), xytext=(7.54, 2.92),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["green"], lw=2.2))
    ax1.text(5.00, 2.54, "比对两边结果，瞬间锁定两大神公式！",
             ha="center", va="center", fontsize=8.4, fontweight="bold", color="#15803d",
             bbox=dict(boxstyle="round,pad=0.18", facecolor="#f0fdf4", edgecolor="#86efac", alpha=0.95))

    # 底部两大巅峰公式
    ax1.add_patch(FancyBboxPatch((0.20, 0.20), 9.60, 1.90, boxstyle="round,pad=0.14",
                                 facecolor="#f0fdf4", edgecolor=PALETTE["green"], linewidth=2.0))
    ax1.text(5.00, 1.62,
             r"① 矩阵行列式引理：$\det(\mathbf{A}+\mathbf{UCV}) = \det(\mathbf{A})\,\det(\mathbf{C})\,\det(\mathbf{C}^{-1}+\mathbf{V}\mathbf{A}^{-1}\mathbf{U})$",
             ha="center", va="center", fontsize=8.5, fontweight="bold", color="#15803d")
    ax1.text(5.00, 0.76,
             r"② Woodbury 逆恒等式：$(\mathbf{A}+\mathbf{UCV})^{-1} = \mathbf{A}^{-1} - \mathbf{A}^{-1}\mathbf{U}(\mathbf{C}^{-1}+\mathbf{V}\mathbf{A}^{-1}\mathbf{U})^{-1}\mathbf{V}\mathbf{A}^{-1}$",
             ha="center", va="center", fontsize=8.4, fontweight="bold", color=PALETTE["dark"])

    ax1.set_title("双路 Schur 补消元：一箭双雕推演行列式引理与 Woodbury 恒等式",
                  fontsize=10.5, fontweight="bold", pad=8)

    # ---------- 右图：Woodbury 实测加速对比与相对精度校验 ----------
    rng = np.random.default_rng(2027)
    n_arr = np.array(WOODBURY_N_LIST, dtype=int)
    t_direct = []
    t_woodbury = []
    max_rel_err = 0.0

    # 先热身一次 NumPy/BLAS 避免首次调用编译/线程初始化偏差
    _w = np.linalg.solve(np.eye(64) + 0.01 * rng.standard_normal((64, 64)), np.ones(64))

    for n_val in n_arr:
        diag_a = rng.uniform(1.5, 4.0, size=n_val)
        U = rng.standard_normal((n_val, WOODBURY_RANK_K)) / np.sqrt(n_val)
        V = rng.standard_normal((WOODBURY_RANK_K, n_val)) / np.sqrt(n_val)
        C = np.eye(WOODBURY_RANK_K) + 0.2 * rng.standard_normal((WOODBURY_RANK_K, WOODBURY_RANK_K))
        b = rng.standard_normal(n_val)

        # 计时 1：直接构造稠密矩阵 M = diag(a) + U C V 并调用 np.linalg.solve（O(n^3)）
        dt_d = []
        x_d = None
        for _ in range(BENCH_REPEATS):
            t0 = time.perf_counter()
            M_dense = np.diag(diag_a) + (U @ C) @ V
            x_d = np.linalg.solve(M_dense, b)
            dt_d.append((time.perf_counter() - t0) * 1e3)  # 毫秒
        t_direct.append(float(np.median(dt_d)))

        # 计时 2：Woodbury 恒等式求解（O(n k^2 + k^3)；对每次测量内循环 25 次以精准测出微秒级稳定耗时）
        inner_loops = 25
        dt_w = []
        x_w = None
        for _ in range(BENCH_REPEATS):
            t0 = time.perf_counter()
            for _ in range(inner_loops):
                x_w = solve_woodbury_diag(diag_a, U, C, V, b)
            dt_w.append((time.perf_counter() - t0) * 1e3 / inner_loops)
        t_woodbury.append(float(np.median(dt_w)))

        rel_err = float(np.linalg.norm(x_w - x_d, np.inf) / np.linalg.norm(x_d, np.inf))
        max_rel_err = max(max_rel_err, rel_err)

    t_direct_arr = np.array(t_direct)
    t_wood_arr = np.array(t_woodbury)
    speedup_max = t_direct_arr[-1] / t_wood_arr[-1]
    print(f"[Benchmark] n={n_arr[-1]}, k={WOODBURY_RANK_K}: 直接求解={t_direct_arr[-1]:.2f} ms | "
          f"Woodbury={t_wood_arr[-1]:.3f} ms | 实测加速比={speedup_max:.1f}x | 最大相对误差={max_rel_err:.2e}")

    ax2.loglog(n_arr, t_direct_arr, "o-", color=PALETTE["red"], linewidth=2.4, markersize=6.5,
               label=r"直接稠密求解 $(\mathbf{D}+\mathbf{UCV})\mathbf{x}=\mathbf{b}$ [$O(n^3)$]")
    ax2.loglog(n_arr, t_wood_arr, "s-", color=PALETTE["green"], linewidth=2.4, markersize=6.5,
               label=rf"Woodbury 恒等式求解 ($k={WOODBURY_RANK_K}$) [$O(nk^2 + k^3)$]")

    # 理论渐近参考斜率线 O(n^3) 与 O(n)
    ref_n3 = t_direct_arr[-2] * (n_arr / n_arr[-2])**3 * 1.45
    ref_n1 = t_wood_arr[-2] * (n_arr / n_arr[-2])**1 * 0.68
    ax2.loglog(n_arr, ref_n3, "--", color=PALETTE["red"], alpha=0.45, linewidth=1.3, label=r"参考斜率 $\propto n^3$")
    ax2.loglog(n_arr, ref_n1, ":", color=PALETTE["green"], alpha=0.65, linewidth=1.5, label=r"参考斜率 $\propto n$")

    # 在最大 n 处画双向竖直加速比标注
    ax2.annotate(
        "", xy=(n_arr[-1], t_wood_arr[-1] * 1.18), xytext=(n_arr[-1], t_direct_arr[-1] * 0.85),
        arrowprops=dict(arrowstyle="<->", color=PALETTE["blue"], lw=2.0)
    )
    mid_y = np.sqrt(t_direct_arr[-1] * t_wood_arr[-1])
    ax2.text(n_arr[-1] * 0.88, mid_y,
             f"实测加速\n{speedup_max:.0f} 倍！",
             ha="right", va="center", fontsize=9.2, fontweight="bold", color=PALETTE["blue"],
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95))

    # 格式化科学计数法为优雅的 LaTeX a × 10^b，并将精度徽章置于右下底部空白区（拉低 y 下限绝不遮挡数据点）
    exp_err = int(np.floor(np.log10(max_rel_err)))
    mant_err = max_rel_err / (10.0 ** exp_err)
    ax2.set_ylim(min(t_wood_arr.min(), ref_n1.min()) * 0.16, max(t_direct_arr.max(), ref_n3.max()) * 2.2)
    ax2.text(0.96, 0.04,
             "全维度实测最大解误差：\n"
             rf"$\|\mathbf{{x}}_{{\mathrm{{Woodbury}}}} - \mathbf{{x}}_{{\mathrm{{direct}}}}\|_\infty / \|\mathbf{{x}}_{{\mathrm{{direct}}}}\|_\infty = {mant_err:.2f} \times 10^{{{exp_err}}}$" + "\n"
             "（精确到机器精度，零近似误差！）",
             transform=ax2.transAxes, ha="right", va="bottom", fontsize=8.2, color=PALETTE["dark"], linespacing=1.42,
             bbox=dict(boxstyle="round,pad=0.28", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.96))

    ax2.set_xlabel(r"矩阵维度 $n$（对数尺度）", fontsize=10.5)
    ax2.set_ylabel("单次求解中位耗时（毫秒 ms，对数尺度）", fontsize=10.5)
    ax2.set_xlim(85, 2800)
    ax2.legend(loc="upper left", fontsize=8.2, framealpha=0.95)
    ax2.set_title(rf"Woodbury 数值实测（固定低秩 $k={WOODBURY_RANK_K}$）：精确降维百倍提速",
                  fontsize=10.5, fontweight="bold", pad=8)

    fig.suptitle(r"第 13 章核心直觉（二）：Schur 补双路消元母原理与 Woodbury 低秩求逆加速实证",
                 fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch13_schur_and_woodbury_speedup.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_determinant_volume_and_orientation()
    plot_schur_and_woodbury_speedup()
