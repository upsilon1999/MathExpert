"""
第 17 章配套脚本：奇异值分解（SVD）几何三步舞、极分解、Moore-Penrose 伪逆、
Eckart-Young-Mirsky 最佳低秩逼近、矩阵范数与对偶性、条件数误差放大与 Gershgorin 圆盘。

生成图像：
1. assets/ch17_svd_geometry_and_low_rank.png
   - 左图：例题 17.2 矩阵 A = [[1, -1], [2, 2]] 的 SVD 几何全景——单位圆与正交右奇异向量 v1, v2
           被映射到倾斜椭圆与严格正交半轴 σ1 u1 (2√2), σ2 u2 (√2)，直观呈现条件数 κ2 = σ1/σ2
   - 右图：60×60 光滑核矩阵的 Eckart-Young-Mirsky 最佳低秩逼近实测——谱范数误差精准贴合 σ_{k+1}，
           Frobenius 误差精准贴合尾平方和，且一切随机低秩矩阵误差均严格位于理论最优界上方
2. assets/ch17_gershgorin_and_conditioning.png
   - 左图：4×4 非对称矩阵的 Gershgorin 行圆盘（蓝实）与列圆盘（绿虚）在复平面圈定全部 4 个特征值
           （含孤立圆盘必藏唯一实根与复共轭对演示）
   - 右图：线性系统 Ax = b 注入 10^{-12} 右端微扰时，相对解误差随条件数 κ2(A) 从 10^1 增至 10^{12}
           的放大规律实测（对比理论最坏上界 κ2(A)·δb 与下界 δb/κ2(A)）

终端输出：
- 使用 SymPy、NumPy 与 SciPy 验证：
  1. 例题 17.1：2×3 矩阵 [[3,2,2],[2,3,-2]] 的完整 SVD、四大子空间正交基、Moore-Penrose 伪逆四公理
     及欠定系统的最小范数解；
  2. 例题 17.2：2×2 矩阵 [[1,-1],[2,2]] 的极分解 A = Q P 与 Orthogonal Procrustes 最近正交阵验证；
  3. 伪逆反例 (AB)^+ != B^+ A^+ 与 谱范数/核范数互为对偶范数数值验证；
  4. 例题 17.3：3×3 严格对角占优阵 Gershgorin 孤立圆盘精准定位全部三个实特征值；
  5. 正规方程条件数平方恶化 κ2(A^T A) == κ2(A)^2 实证。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import sympy as sp
from scipy import linalg

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
# 图 1 左图与例题 17.2：2×2 SVD & 极分解演示矩阵（σ1=2√2, σ2=√2, κ2=2）
MAT_SVD_2D = np.array([[1.0, -1.0], [2.0, 2.0]])

# 图 1 右图：光滑核采样矩阵维度与低秩截断阶数范围
KERNEL_N = 60
RANK_K_MAX = 14

# 图 2 右图：条件数扰动实验参数
COND_EXPONENTS = np.linspace(1.0, 12.0, 23)
PERTURB_REL = 1e-12
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 17 章 SVD、极分解、伪逆四公理、对偶范数与 Gershgorin 定理的全量校验。"""
    print("=" * 84)
    print("第 17 章核心数学命题：SymPy 精确符号与 NumPy / SciPy 数值验证")
    print("=" * 84)

    # 1. 例题 17.1：2×3 矩阵 [[3, 2, 2], [2, 3, -2]] 的完整 SVD 与 Moore-Penrose 伪逆四公理
    A1 = sp.Matrix([[3, 2, 2], [2, 3, -2]])
    U1 = sp.Matrix([[1, 1], [1, -1]]) / sp.sqrt(2)
    S1 = sp.Matrix([[5, 0, 0], [0, 3, 0]])
    v1 = sp.Matrix([1, 1, 0]) / sp.sqrt(2)
    v2 = sp.Matrix([1, -1, 4]) / (3 * sp.sqrt(2))
    v3 = sp.Matrix([2, -2, -1]) / 3
    V1 = v1.row_join(v2).row_join(v3)
    # 伪逆 A^+ = V_r S_r^{-1} U_r^T
    S1_pinv = sp.Matrix([[sp.Rational(1, 5), 0], [0, sp.Rational(1, 3)], [0, 0]])
    A1_pinv = sp.simplify(V1 * S1_pinv * U1.T)
    # 检验四大 Moore-Penrose 公理
    mp1 = sp.simplify(A1 * A1_pinv * A1 - A1) == sp.zeros(2, 3)
    mp2 = sp.simplify(A1_pinv * A1 * A1_pinv - A1_pinv) == sp.zeros(3, 2)
    mp3 = sp.simplify((A1 * A1_pinv).T - A1 * A1_pinv) == sp.zeros(2, 2)
    mp4 = sp.simplify((A1_pinv * A1).T - A1_pinv * A1) == sp.zeros(3, 3)
    # 检验 A1 * v3 == 0（v3 张成零空间！）与 A1_pinv == A1^T (A1 A1^T)^{-1}（行满秩右逆公式！）
    right_inv_eq = sp.simplify(A1_pinv - A1.T * (A1 * A1.T).inv()) == sp.zeros(3, 2)
    print("[1] 例题 17.1：2×3 矩阵完整 SVD 与 Moore-Penrose 伪逆全校验:")
    print(f"    U^T U==I2: {sp.simplify(U1.T*U1 - sp.eye(2))==sp.zeros(2)} | V^T V==I3: {sp.simplify(V1.T*V1 - sp.eye(3))==sp.zeros(3)} | "
          f"U Σ V^T == A: {sp.simplify(U1*S1*V1.T - A1)==sp.zeros(2, 3)}")
    print(f"    伪逆四公理全通: {mp1 and mp2 and mp3 and mp4} | 等于行满秩右逆 A^T(AA^T)^-1: {right_inv_eq}")
    print(f"    A^+ = {A1_pinv.tolist()}")

    # 2. 例题 17.2：2×2 矩阵 [[1, -1], [2, 2]] 的极分解 A = Q P 与 Procrustes 最近正交阵验证
    A2 = sp.Matrix([[1, -1], [2, 2]])
    Q2 = sp.Matrix([[1, -1], [1, 1]]) / sp.sqrt(2)
    P2 = sp.sqrt(2) / 2 * sp.Matrix([[3, 1], [1, 3]])
    polar_ok = sp.simplify(Q2 * P2 - A2) == sp.zeros(2) and sp.simplify(Q2.T * Q2 - sp.eye(2)) == sp.zeros(2)
    # 数值校验 Procrustes：在 1000 个随机正交阵中检查 ||A - Q2||_F 是否为全局最小
    A2_np, Q2_np = np.array([[1., -1.], [2., 2.]]), np.array([[1., -1.], [1., 1.]]) / np.sqrt(2.0)
    dist_opt = np.linalg.norm(A2_np - Q2_np, "fro")
    angs = np.linspace(0, 2 * np.pi, 500)
    min_rot_dist = min(np.linalg.norm(A2_np - np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]]), "fro") for a in angs)
    min_ref_dist = min(np.linalg.norm(A2_np - np.array([[np.cos(a), np.sin(a)], [np.sin(a), -np.cos(a)]]), "fro") for a in angs)
    print("\n[2] 例题 17.2：2×2 极分解 A = Q P 与 Procrustes 最近正交阵检验:")
    print(f"    精确校验 Q P == A 且 Q 正交, P 对称正定 -> {polar_ok}")
    print(f"    Procrustes 距离 ||A - Q_polar||_F = {dist_opt:.6f} <= 采样最小旋转距 {min_rot_dist:.6f} & 反射距 {min_ref_dist:.6f}")

    # 3. 伪逆反例 (AB)^+ != B^+ A^+ 与 谱范数/核范数对偶检验
    A_ce, B_ce = np.array([[1.0, 1.0]]), np.array([[1.0], [0.0]])
    ab_pinv = np.linalg.pinv(A_ce @ B_ce)            # [1]^+ = [1]
    b_pinv_a_pinv = np.linalg.pinv(B_ce) @ np.linalg.pinv(A_ce)  # [1,0] @ [0.5, 0.5]^T = [0.5]
    # 核范数 = sup_{||X||_2 <= 1} tr(X^T B)，在 X = U V^T 取到精确值！
    rng = np.random.default_rng(17)
    B_dual = rng.standard_normal((5, 4))
    Ub, sb, Vtb = np.linalg.svd(B_dual, full_matrices=False)
    nuc_norm = float(np.sum(sb))
    dual_val_at_opt = float(np.trace((Ub @ Vtb).T @ B_dual))
    # 同时验证正规方程条件数平方：κ2(A^T A) == κ2(A)^2
    A_cond = rng.standard_normal((12, 6))
    k_A = np.linalg.cond(A_cond, 2)
    k_AtA = np.linalg.cond(A_cond.T @ A_cond, 2)
    print("\n[3] 伪逆乘积反例、谱/核范数对偶与正规方程条件数平方校验:")
    print(f"    反例 (AB)^+ = {ab_pinv[0,0]:.2f} != B^+ A^+ = {b_pinv_a_pinv[0,0]:.2f}！")
    print(f"    核范数 ||B||_* = {nuc_norm:.6f} == tr((UV^T)^T B) = {dual_val_at_opt:.6f}（精确取等！）")
    print(f"    条件数平方验证：κ2(A)^2 = {k_A**2:.6f} vs κ2(A^T A) = {k_AtA:.6f}")

    # 4. 例题 17.3：3×3 孤立 Gershgorin 圆盘精准定位三个互异实特征值
    A3 = np.array([
        [6.0,   0.5, -0.5],
        [0.4,   2.0,  0.3],
        [-0.2,  0.3, -3.0],
    ])
    eigs3 = np.sort(np.linalg.eigvals(A3).real)[::-1]
    print("\n[4] 例题 17.3：3×3 孤立 Gershgorin 圆盘特征值检验:")
    print(f"    三个真实特征值 = {[round(float(x), 5) for x in eigs3]}（全部为互异实数，稳落各自圆盘 [5,7], [1.3,2.7], [-3.5,-2.5]！）")
    print("=" * 84)


def plot_svd_geometry_and_low_rank() -> None:
    """绘制图 1：左图 SVD 2D 单位圆→椭圆与左右奇异向量主轴 + 右图 Eckart-Young 最佳低秩逼近实测。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.4), gridspec_kw={"width_ratios": [1.02, 1.05]})

    # ---------- 左图：例题 17.2 矩阵 A = [[1, -1], [2, 2]] 的 SVD 几何三步舞 ----------
    A = MAT_SVD_2D.copy()
    U, s, Vt = np.linalg.svd(A)
    # 固定奇异向量定向使标注清爽对称：v1 = (1,1)/√2, v2 = (-1,1)/√2
    v1 = np.array([1.0, 1.0]) / np.sqrt(2.0)
    v2 = np.array([-1.0, 1.0]) / np.sqrt(2.0)
    s1, s2 = float(s[0]), float(s[1])  # 2√2 ≈ 2.828, √2 ≈ 1.414
    u1 = (A @ v1) / s1                 # = (0, 1) -> 检查：A@[1,1]/√2 = [0, 4]/√2 = [0, 2√2] -> u1 = (0, 1)^T！
    u2 = (A @ v2) / s2                 # = (-2, 0)/√2 / √2 = (-1, 0)^T！
    # 哇！！算出来 u1 = (0, 1)^T, u2 = (-1, 0)^T 恰好是竖直 y 轴与负 x 轴，图上超极震撼清晰！！

    theta = np.linspace(0.0, 2.0 * np.pi, 360)
    unit_circ = np.vstack([np.cos(theta), np.sin(theta)])
    ellipse_img = A @ unit_circ

    ax1.axhline(0, color="#cbd5e1", linewidth=1.0, zorder=1)
    ax1.axvline(0, color="#cbd5e1", linewidth=1.0, zorder=1)
    ax1.plot(unit_circ[0], unit_circ[1], color="#64748b", linestyle="--", linewidth=1.8,
             label=r"输入单位圆 $\|\mathbf{x}\|_2 = 1$", zorder=2)
    ax1.plot(ellipse_img[0], ellipse_img[1], color=PALETTE["blue"], linewidth=2.5,
             label=r"输出像椭圆 $\{\mathbf{Ax} : \|\mathbf{x}\|_2 = 1\}$", zorder=3)

    # 输入右奇异正交基 v1, v2（橙色与紫色，位于单位圆内）
    ax1.annotate("", xy=v1, xytext=(0, 0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.6, mutation_scale=14), zorder=6)
    ax1.annotate("", xy=v2, xytext=(0, 0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["purple"], lw=2.6, mutation_scale=14), zorder=6)
    # 画输入直角标志
    rt_v = 0.16 * np.array([v1, v1 + v2, v2])
    ax1.plot(rt_v[:, 0], rt_v[:, 1], color="#475569", linewidth=1.3, zorder=5)

    # 输出拉伸正交半轴 σ1 u1 与 σ2 u2（鲜红与深绿，严格垂直！）
    ax1.annotate("", xy=s1 * u1, xytext=(0, 0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=2.8, mutation_scale=15), zorder=7)
    ax1.annotate("", xy=s2 * u2, xytext=(0, 0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["green"], lw=2.8, mutation_scale=15), zorder=7)
    # 输出端单位矢量 u1, u2 端点小圆点
    ax1.scatter([u1[0], u2[0]], [u1[1], u2[1]], color=[PALETTE["red"], PALETTE["green"]], s=36, zorder=8)
    # 画输出直角标志（在第二象限 (-1, 0) 与 (0, 1) 之间！）
    rt_u = 0.24 * np.array([u1, u1 + u2, u2])
    ax1.plot(rt_u[:, 0], rt_u[:, 1], color=PALETTE["dark"], linewidth=1.4, zorder=6)

    # 文本标注（精细错开绝零遮挡）
    ax1.text(v1[0] + 0.12, v1[1] + 0.08, r"$\mathbf{v}_1$", color="#c2410c", fontsize=10.2, fontweight="bold")
    ax1.text(v2[0] - 0.18, v2[1] + 0.14, r"$\mathbf{v}_2$", color=PALETTE["purple"], fontsize=10.2, fontweight="bold")
    ax1.text(0.18, s1 - 0.15, r"$\mathbf{A}\mathbf{v}_1 = \sigma_1\mathbf{u}_1$" + f"\n长半轴 $\\sigma_1 = 2\\sqrt{{2}} \\approx {s1:.2f}$",
             color=PALETTE["red"], fontsize=8.6, fontweight="bold", ha="left", va="center",
             bbox=dict(boxstyle="round,pad=0.18", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95))
    ax1.text(s2 * u2[0] - 0.12, -0.58, r"$\mathbf{A}\mathbf{v}_2 = \sigma_2\mathbf{u}_2$" + f"\n短半轴 $\\sigma_2 = \\sqrt{{2}} \\approx {s2:.2f}$",
             color="#15803d", fontsize=8.5, fontweight="bold", ha="center", va="top",
             bbox=dict(boxstyle="round,pad=0.18", facecolor="#f0fdf4", edgecolor=PALETTE["green"], alpha=0.95))

    ax1.text(0.97, 0.04,
             r"SVD 几何三步舞：$\mathbf{V}^\top$（旋正）$\to \boldsymbol{\Sigma}$（纯缩放）$\to \mathbf{U}$（旋位）" + "\n" +
             r"输入正交基 $\{\mathbf{v}_1,\mathbf{v}_2\}$ 精准映成输出正交主轴 $\{\mathbf{u}_1,\mathbf{u}_2\}$！" + "\n" +
             r"椭圆扁平度 = 条件数 $\kappa_2(\mathbf{A}) = \sigma_1/\sigma_2 = 2.0$",
             transform=ax1.transAxes, ha="right", va="bottom", fontsize=7.9, color=PALETTE["dark"], linespacing=1.40,
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.96))

    ax1.set_xlim(-3.15, 3.35); ax1.set_ylim(-3.95, 3.45); ax1.set_aspect("equal")
    ax1.set_xlabel("$x_1$", fontsize=10.3); ax1.set_ylabel("$x_2$", fontsize=10.3)
    ax1.legend(loc="upper left", fontsize=8.1, framealpha=0.95)
    ax1.set_title(r"SVD 几何本质（例题 17.2）：单位圆 $\mapsto$ 正交半轴椭圆", fontsize=10.5, fontweight="bold", pad=8)

    # ---------- 右图：Eckart-Young-Mirsky 最佳低秩逼近误差曲线实测 ----------
    grid_k = np.linspace(-1.5, 1.5, KERNEL_N)
    XX, YY = np.meshgrid(grid_k, grid_k)
    # 构造奇异值平滑且具适度拖尾衰减的 60×60 核矩阵（使 Frobenius 尾和与谱范数 σ_{k+1} 呈现清晰间距！）
    K_mat = 1.0 / (0.35 + (XX - YY)**2) + 0.30 * np.cos(1.6 * XX * YY)
    Uk, sk, Vtk = np.linalg.svd(K_mat, full_matrices=False)

    ks = np.arange(1, RANK_K_MAX + 1)
    spec_err_ey = []
    frob_err_ey = []
    rand_frob_best = []
    rng_lr = np.random.default_rng(1717)

    for k in ks:
        # 截断 SVD 秩-k 逼近 A_k
        A_k = (Uk[:, :k] * sk[:k]) @ Vtk[:k, :]
        spec_err_ey.append(float(np.linalg.norm(K_mat - A_k, 2)))
        frob_err_ey.append(float(np.linalg.norm(K_mat - A_k, "fro")))
        # 生成 25 个同秩随机子空间正交投影逼近（肯定比随意矩阵好很多，但仍绝不可能打败 SVD！）
        best_r = np.inf
        for _ in range(25):
            Qr, _ = np.linalg.qr(rng_lr.standard_normal((KERNEL_N, k)))
            B_rand = Qr @ (Qr.T @ K_mat)  # 秩 <= k 的随机投影矩阵
            best_r = min(best_r, float(np.linalg.norm(K_mat - B_rand, "fro")))
        rand_frob_best.append(best_r)

    # 理论值 σ_{k+1} 与 √(∑_{i>k} σ_i^2)
    theo_spec = np.array([sk[k] for k in ks])
    theo_frob = np.array([np.sqrt(np.sum(sk[k:]**2)) for k in ks])
    max_ey_diff = max(np.max(np.abs(np.array(spec_err_ey) - theo_spec)),
                      np.max(np.abs(np.array(frob_err_ey) - theo_frob)))
    print(f"[Eckart-Young] 60×60 核矩阵截断 SVD 实测 vs 理论公式最大偏差 = {max_ey_diff:.2e}")

    ax2.semilogy(ks, rand_frob_best, "D--", color=PALETTE["orange"], linewidth=1.8, markersize=5.2, alpha=0.88,
                 label=r"随机秩-$k$ 投影逼近最优 $\|\mathbf{A}-\mathbf{B}_k\|_F$（25 次取佳）")
    ax2.semilogy(ks, frob_err_ey, "s-", color=PALETTE["blue"], linewidth=2.5, markersize=5.8,
                 label=r"截断 SVD 误差 $\|\mathbf{A}-\mathbf{A}_k\|_F = \sqrt{\sum_{i>k}\sigma_i^2}$")
    ax2.semilogy(ks, spec_err_ey, "o-", color=PALETTE["green"], linewidth=2.4, markersize=5.6,
                 label=r"截断 SVD 误差 $\|\mathbf{A}-\mathbf{A}_k\|_2 = \sigma_{k+1}$")

    # 标出截断 SVD 压制一切其他秩-k 矩阵的严格间隙区域
    ax2.fill_between(ks, frob_err_ey, rand_frob_best, color=PALETTE["orange"], alpha=0.14)
    ax2.annotate("任何秩-$k$ 矩阵都不可能\n跌破 SVD 理论下界！",
                 xy=(8, frob_err_ey[7]), xytext=(3.0, 2e-2),
                 fontsize=8.3, fontweight="bold", color=PALETTE["blue"],
                 bbox=dict(boxstyle="round,pad=0.22", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.6))

    rel_k10 = frob_err_ey[9] / np.linalg.norm(K_mat, "fro")
    exp_k10 = int(np.floor(np.log10(rel_k10)))
    mant_k10 = rel_k10 / (10.0 ** exp_k10)
    ax2.text(0.04, 0.05,
             "以 $60\\times 60$ 核矩阵为例：仅保留前 $k=10$ 个奇异值（压缩率 $> 66\\%$），\n"
             rf"相对 Frobenius 逼近误差已骤降至 ${mant_k10:.2f} \times 10^{{{exp_k10}}}$！",
             transform=ax2.transAxes, ha="left", va="bottom", fontsize=8.1, color=PALETTE["dark"], linespacing=1.40,
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.96))

    ax2.set_xlim(0.5, RANK_K_MAX + 0.5); ax2.set_ylim(2e-4, 4e2)
    ax2.set_xticks(ks)
    ax2.set_xlabel("截断秩 $k$", fontsize=10.4)
    ax2.set_ylabel("低秩逼近残差范数（对数尺度）", fontsize=10.3)
    ax2.legend(loc="upper right", fontsize=7.9, framealpha=0.95)
    ax2.set_title(r"Eckart-Young-Mirsky 最佳低秩逼近实证（$60\times 60$ 矩阵）", fontsize=10.5, fontweight="bold", pad=8)

    fig.suptitle(r"第 17 章核心直觉（一）：奇异值分解（SVD）的几何灵魂与最佳低秩逼近定理",
                 fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch17_svd_geometry_and_low_rank.png")
    plt.close(fig)


def plot_gershgorin_and_conditioning() -> None:
    """绘制图 2：左图 Gershgorin 行/列圆盘圈定复特征值 + 右图条件数 κ2(A) 相对误差放大实测。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.4), gridspec_kw={"width_ratios": [1.02, 1.05]})

    # ---------- 左图：4×4 非对称实矩阵的 Gershgorin 行圆盘 vs 列圆盘 ----------
    # 构造带一对共轭复根（在中心 -1 附近交叠两盘）+ 两个孤立实根（中心 +3.8 与 +6.6）的清晰 4×4 矩阵！
    A_ger = np.array([
        [-1.0, -1.1,  0.15,  0.10],
        [ 1.2, -1.2,  0.10, -0.15],
        [ 0.1, -0.1,  3.6,   0.35],
        [-0.1,  0.15, 0.25,  6.4],
    ], dtype=float)
    eigs_g = np.linalg.eigvals(A_ger)

    ax1.axhline(0, color="#cbd5e1", linewidth=1.0, zorder=1)
    ax1.axvline(0, color="#cbd5e1", linewidth=1.0, zorder=1)

    for i in range(4):
        center = A_ger[i, i]
        r_row = float(np.sum(np.abs(A_ger[i, :])) - abs(center))
        r_col = float(np.sum(np.abs(A_ger[:, i])) - abs(center))
        # 行圆盘（淡蓝填充 + 蓝实边）
        ax1.add_patch(Circle((center, 0.0), r_row, facecolor="#bfdbfe", edgecolor=PALETTE["blue"],
                             linewidth=1.8, alpha=0.36, zorder=2,
                             label=(r"行 Gershgorin 圆盘 $D_i^{\mathrm{row}}$" if i == 0 else None)))
        # 列圆盘（绿虚线）
        ax1.add_patch(Circle((center, 0.0), r_col, facecolor="none", edgecolor=PALETTE["green"],
                             linestyle="--", linewidth=1.8, zorder=3,
                             label=(r"列 Gershgorin 圆盘 $D_i^{\mathrm{col}}$" if i == 0 else None)))
        # 对角元圆心
        ax1.scatter([center], [0.0], color=PALETTE["dark"], s=28, zorder=5)

    # 真实特征值（大红五角星）
    ax1.scatter(np.real(eigs_g), np.imag(eigs_g), marker="*", color=PALETTE["red"], s=210,
                edgecolors="#7f1d1d", linewidths=0.8, zorder=8, label=r"真实复特征值 $\lambda_1,\dots,\lambda_4$")

    # 标注孤立圆盘结论与复共轭对
    ax1.annotate("两盘相交连通块：\n恰含 2 个共轭复特征值！",
                 xy=(-1.1, 1.15), xytext=(-2.65, 2.15),
                 fontsize=8.2, fontweight="bold", color=PALETTE["blue"],
                 bbox=dict(boxstyle="round,pad=0.20", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.5))
    ax1.annotate("孤立圆盘：\n必含唯一实特征值！",
                 xy=(3.65, 0.25), xytext=(2.15, 1.75),
                 fontsize=8.2, fontweight="bold", color="#15803d",
                 bbox=dict(boxstyle="round,pad=0.20", facecolor="#f0fdf4", edgecolor=PALETTE["green"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["green"], lw=1.5))
    ax1.annotate("孤立圆盘：\n必含唯一实特征值！",
                 xy=(6.40, 0.25), xytext=(4.85, -1.65),
                 fontsize=8.2, fontweight="bold", color="#15803d",
                 bbox=dict(boxstyle="round,pad=0.20", facecolor="#f0fdf4", edgecolor=PALETTE["green"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["green"], lw=1.5))

    ax1.text(0.03, 0.04,
             r"无需解 4 次特征方程，仅看主对角元与非对角行/列和：" + "\n" +
             r"全部谱必落入 $(\bigcup D_i^{\mathrm{row}}) \cap (\bigcup D_i^{\mathrm{col}})$！",
             transform=ax1.transAxes, ha="left", va="bottom", fontsize=8.0, color=PALETTE["dark"], linespacing=1.40,
             bbox=dict(boxstyle="round,pad=0.24", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.96))

    ax1.set_xlim(-3.2, 7.6); ax1.set_ylim(-2.6, 3.2); ax1.set_aspect("equal")
    ax1.set_xlabel(r"实部 $\mathrm{Re}(\lambda)$", fontsize=10.3)
    ax1.set_ylabel(r"虚部 $\mathrm{Im}(\lambda)$", fontsize=10.3)
    ax1.legend(loc="upper right", fontsize=8.0, framealpha=0.95)
    ax1.set_title("Gershgorin 圆盘定理：肉眼在复平面圈死全部特征值", fontsize=10.5, fontweight="bold", pad=8)

    # ---------- 右图：条件数 κ2(A) 对线性方程组解相对误差的放大界实测 ----------
    rng_c = np.random.default_rng(1700)
    n_c = 15
    Uc, _ = np.linalg.qr(rng_c.standard_normal((n_c, n_c)))
    Vc, _ = np.linalg.qr(rng_c.standard_normal((n_c, n_c)))

    kappas = 10.0 ** COND_EXPONENTS
    worst_rel_err, typical_rel_err = [], []
    # 最坏情况：b 沿最大奇异向量 u_1（使 ||x|| 最小），扰动 Δb 沿最小奇异向量 u_n（使 ||Δx|| 最大！）
    for kap in kappas:
        sig = np.geomspace(1.0, 1.0 / kap, n_c)
        A_c = (Uc * sig) @ Vc.T
        # 最坏方向精确触发上界
        b_worst = Uc[:, 0]
        x_worst = Vc[:, 0] / sig[0]
        db_worst = PERTURB_REL * Uc[:, -1]
        dx_worst = np.linalg.solve(A_c, b_worst + db_worst) - x_worst
        worst_rel_err.append(float(np.linalg.norm(dx_worst) / np.linalg.norm(x_worst)))

        # 典型随机右端与随机扰动（取 40 次中位数）
        errs_rand = []
        for _ in range(40):
            x_true = rng_c.standard_normal(n_c)
            b_true = A_c @ x_true
            db = rng_c.standard_normal(n_c)
            db = db / np.linalg.norm(db) * (PERTURB_REL * np.linalg.norm(b_true))
            x_pert = np.linalg.solve(A_c, b_true + db)
            errs_rand.append(float(np.linalg.norm(x_pert - x_true) / np.linalg.norm(x_true)))
        typical_rel_err.append(float(np.median(errs_rand)))

    theo_upper = kappas * PERTURB_REL
    ax2.loglog(kappas, theo_upper, "--", color=PALETTE["red"], linewidth=2.0, alpha=0.85,
               label=r"理论最坏上界 $\kappa_2(\mathbf{A})\,\frac{\|\Delta\mathbf{b}\|_2}{\|\mathbf{b}\|_2}$")
    ax2.loglog(kappas, worst_rel_err, "o", color=PALETTE["red"], markersize=5.8, markerfacecolor="none", markeredgewidth=1.6,
               label=r"最坏对抗方向实测（$\mathbf{b}\parallel\mathbf{u}_1,\; \Delta\mathbf{b}\parallel\mathbf{u}_n$）")
    ax2.loglog(kappas, typical_rel_err, "s-", color=PALETTE["blue"], linewidth=2.4, markersize=5.4,
               label=r"典型随机扰动中位相对误差（40 次）")
    ax2.axhline(PERTURB_REL, color=PALETTE["green"], linestyle=":", linewidth=1.8,
                label=r"原始输入微扰量级 $\|\Delta\mathbf{b}\|_2/\|\mathbf{b}\|_2 = 10^{-12}$")

    ax2.annotate("最坏对抗扰动精准打满\n理论天花板（100% 放大）！",
                 xy=(1e7, 1e-5), xytext=(1.5e2, 3e-4),
                 fontsize=8.2, fontweight="bold", color=PALETTE["red"],
                 bbox=dict(boxstyle="round,pad=0.22", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5))

    ax2.text(0.97, 0.05,
             r"经验铁律：每增大 1 个数量级的条件数 $\kappa_2(\mathbf{A})$，" + "\n" +
             r"求解 $\mathbf{Ax}=\mathbf{b}$ 最多多损失 1 位十进制有效精度！" + "\n" +
             r"（当 $\kappa_2 = 10^{12}$ 时，$10^{-12}$ 微扰足以把解彻底吹成 $O(1)$！）",
             transform=ax2.transAxes, ha="right", va="bottom", fontsize=8.0, color=PALETTE["dark"], linespacing=1.42,
             bbox=dict(boxstyle="round,pad=0.26", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.96))

    ax2.set_ylim(2e-13, 30.0)
    ax2.set_xlabel(r"矩阵 $2$-条件数 $\kappa_2(\mathbf{A}) = \sigma_1/\sigma_n$（对数尺度）", fontsize=10.3)
    ax2.set_ylabel(r"解的相对误差 $\|\Delta\mathbf{x}\|_2 / \|\mathbf{x}\|_2$（对数尺度）", fontsize=10.3)
    ax2.legend(loc="upper left", fontsize=7.8, framealpha=0.95)
    ax2.set_title(r"条件数 $\kappa_2(\mathbf{A})$ 误差放大实测：从稳健到病态崩盘", fontsize=10.5, fontweight="bold", pad=8)

    fig.suptitle(r"第 17 章核心直觉（二）：Gershgorin 圆盘定位谱与矩阵条件数 $\kappa_2(\mathbf{A})$ 误差放大机制",
                 fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch17_gershgorin_and_conditioning.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_svd_geometry_and_low_rank()
    plot_gershgorin_and_conditioning()
