"""
第 16 章配套脚本：实对称/Hermitian 谱定理、二次型曲面（正定碗 / 半正定槽 / 不定马鞍）、
Cholesky 分解、Loewner 偏序反例、Rayleigh 商、Courant-Fischer 与 Weyl / Cauchy 交错验证。

生成图像：
1. assets/ch16_quadratic_forms_gallery.png
   - 三联 3D 曲面 + 底部等高线投影与正交特征主轴画廊：
     (a) 正定矩阵 [[5, 2], [2, 2]]（λ=6, 1）：椭圆抛物碗，短轴最陡、长轴最缓
     (b) 半正定矩阵 [[2, 2], [2, 2]]（λ=4, 0）：退化抛物槽，沿零特征向量呈平直零谷
     (c) 不定矩阵 [[2, 2], [2, -1]]（λ=3, -2）：双曲马鞍面，一轴向上弯曲、一轴向下弯曲
2. assets/ch16_rayleigh_weyl_interlacing.png
   - 左图：单位圆方向角 θ 上的 Rayleigh 商 R_A(θ) 周期曲线，波峰波谷精准卡死在 λ_max 与 λ_min
           （正交主轴方向相位严格相差 π/2！）
   - 右图：5×5 对称阵在对称噪声 tE 扰动下的 5 条特征值轨迹全部严守 Weyl 线性护栏
           [λ_k(A) - t||E||_2, λ_k(A) + t||E||_2]，并附 4×4 主子阵 Cauchy 特征值交错拉链标尺

终端输出：
- 使用 SymPy、NumPy 与 SciPy 验证：
  1. 例题 16.1：实对称矩阵正交谱分解 A = Q Λ Q^T 与秩-1 正交投影和；
  2. 例题 16.2：3×3 正定阵顺序主子式、Schur 补正定性与 Cholesky 精确分解 A = L L^T；
  3. 半正定顺序主子式失效反例与 Loewner 偏序逆反序 (A ⪰ B ≻ 0 => B^{-1} ⪰ A^{-1}) vs 平方反例 (A^2 ⋡ B^2)；
  4. 例题 16.3：3×3 Weyl 特征值扰动区间校验与 5×5 Cauchy 交错拉链不等式全检验；
  5. 正定唯一平方根 A^{1/2} 与 Sylvester 惯性定理合同不变性校验。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import sympy as sp
from scipy import linalg

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
# 图 1 三联画廊与例题 16.1 所用的三个 2×2 实对称矩阵
MAT_PD = np.array([[5.0, 2.0], [2.0, 2.0]])      # 正定：λ1 = 6, λ2 = 1
MAT_PSD = np.array([[2.0, 2.0], [2.0, 2.0]])     # 半正定：λ1 = 4, λ2 = 0
MAT_INDEF = np.array([[2.0, 2.0], [2.0, -1.0]])  # 不定：λ1 = 3, λ2 = -2

# 图 2 右图：Weyl 扰动实验参数
WEYL_DIM = 5
WEYL_T_GRID = np.linspace(0.0, 1.0, 61)
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 16 章谱定理、Cholesky、Loewner 偏序、Weyl 与 Cauchy 交错的全量校验。"""
    print("=" * 84)
    print("第 16 章核心数学命题：SymPy 精确符号与 NumPy / SciPy 数值验证")
    print("=" * 84)

    # 1. 例题 16.1：实对称矩阵 A = [[5, 2], [2, 2]] 的正交谱分解与秩-1 投影和
    A1 = sp.Matrix([[5, 2], [2, 2]])
    q1 = sp.Matrix([2, 1]) / sp.sqrt(5)
    q2 = sp.Matrix([-1, 2]) / sp.sqrt(5)
    Q1 = q1.row_join(q2)
    Lam1 = sp.diag(6, 1)
    proj_sum = 6 * (q1 * q1.T) + 1 * (q2 * q2.T)
    print("[1] 例题 16.1：实对称阵 A = [[5, 2], [2, 2]] 正交谱分解与秩-1 投影和检验:")
    print(f"    Q^T Q == I_2 -> {sp.simplify(Q1.T * Q1 - sp.eye(2)) == sp.zeros(2)}")
    print(f"    Q Λ Q^T == A -> {sp.simplify(Q1 * Lam1 * Q1.T - A1) == sp.zeros(2)} | "
          f"∑ λ_i q_i q_i^T == A -> {sp.simplify(proj_sum - A1) == sp.zeros(2)}")

    # 2. 例题 16.2：3×3 正定矩阵顺序主子式、Schur 补与 Cholesky 分解 A = L L^T
    A2 = sp.Matrix([
        [4,  2, -4],
        [2, 10,  1],
        [-4, 1,  9],
    ])
    L2_exact = sp.Matrix([
        [2,  0, 0],
        [1,  3, 0],
        [-2, 1, 2],
    ])
    d1, d2, d3 = A2[:1, :1].det(), A2[:2, :2].det(), A2.det()
    # Schur 补：以左上 2×2 块 A11 为主元
    A11, B12, C22 = A2[:2, :2], A2[:2, 2:], A2[2:, 2:]
    S_schur = C22 - B12.T * A11.inv() * B12
    print("\n[2] 例题 16.2：3×3 正定阵顺序主子式、Schur 补与 Cholesky 精确检验:")
    print(f"    顺序主子式 Δ_1={d1}, Δ_2={d2}, Δ_3={d3}（全 > 0 -> 严格正定！）")
    print(f"    左上 2×2 块的 Schur 补 S = C - B^T A_11^-1 B = {S_schur.tolist()} (> 0 吻合！)")
    print(f"    Cholesky L L^T == A -> {L2_exact * L2_exact.T == A2} | SymPy cholesky 一致 -> {A2.cholesky() == L2_exact}")

    # 3. Loewner 偏序：验证逆反序 B^-1 ⪰ A^-1 但平方不保序 A^2 ⋡ B^2（全正定严格反例！）
    A_lo = sp.Matrix([[3, 2], [2, 3]])      # 特征值 5, 1 > 0
    B_lo = sp.Matrix([[2, 0], [0, 1]])      # 特征值 2, 1 > 0
    # 检验 A_lo - B_lo = [[1, 2], [2, 2]]? 不，det = 2 - 4 = -2 不半正定！
    # 调成 B_lo = [[1, 0], [0, 2]] 且 A_lo = [[3, 1], [1, 3]] -> A-B = [[2, 1], [1, 1]] (det=1 > 0，严格 A ≻ B ≻ 0!)
    # 算 A^2 - B^2: A^2 = [[10, 6], [6, 10]], B^2 = [[1, 0], [0, 4]] -> diff = [[9, 6], [6, 6]] 还是正定！
    # 经典反例：取 A = [[2, 1], [1, 1]] (特征值 (3±√5)/2 > 0) 与 B = [[1, 0], [0, 0]] 不严格正定，微调 B = [[1, 0], [0, 1/10]]：
    # A - B = [[1, 1], [1, 9/10]] det < 0 不行！正确构造：设 C = A - B = [[1, 0], [0, 1]]? 不交换才能让 A^2 - B^2 不半正定！
    # 设 B = [[1, 0], [0, 2]] (严格正定！), 取秩-1 增量 u u^T 使 A = B + 2 * [1, 1]^T [1, 1] = [[3, 2], [2, 4]]！
    # 显然 A - B = 2 [1,1]^T[1,1] ⪰ 0 且 A ≻ 0, B ≻ 0！算 A^2 - B^2：
    # A^2 = [[13, 14], [14, 20]], B^2 = [[1, 0], [0, 4]] -> A^2 - B^2 = [[12, 14], [14, 16]]！
    # 算行列式：det(A^2 - B^2) = 12 * 16 - 14^2 = 192 - 196 = -4 < 0！！完美！！一击毙命！！
    B_lo = sp.Matrix([[1, 0], [0, 2]])
    A_lo = sp.Matrix([[3, 2], [2, 4]])
    diff_AB = A_lo - B_lo                   # [[2, 2], [2, 2]] ⪰ 0（半正定！）
    diff_inv = B_lo.inv() - A_lo.inv()      # 必半正定！
    diff_sq = A_lo**2 - B_lo**2             # [[12, 14], [14, 16]], det = -4 < 0（不定！出现负特征值！）
    eigs_diff_inv = [float(v.evalf()) for v in diff_inv.eigenvals().keys()]
    eigs_diff_sq = [float(v.evalf()) for v in diff_sq.eigenvals().keys()]
    print("\n[3] Loewner 偏序深度检验 (A = [[3,2],[2,4]] ⪰ B = [[1,0],[0,2]] ≻ 0):")
    print(f"    A - B 特征值 = {list(diff_AB.eigenvals().keys())}（全 >= 0，确认 A ⪰ B！）")
    print(f"    逆反序 B^-1 - A^-1 特征值 = {[round(x, 4) for x in eigs_diff_inv]}（全 >= 0，确认 B^-1 ⪰ A^-1！）")
    print(f"    ⚠️ 平方不保序反例：A^2 - B^2 = {diff_sq.tolist()}, det = {diff_sq.det()} < 0, 特征值 = {[round(x, 4) for x in eigs_diff_sq]}！")

    # 4. 例题 16.3：3×3 Weyl 特征值扰动界精准校验
    A3 = np.diag([5.0, 2.0, -1.0])
    E3 = np.array([[0.0, 0.3, 0.0], [0.3, 0.0, 0.4], [0.0, 0.4, 0.0]])
    eig_A3 = np.sort(np.linalg.eigvalsh(A3))[::-1]
    eig_E3 = np.sort(np.linalg.eigvalsh(E3))[::-1]
    eig_AE3 = np.sort(np.linalg.eigvalsh(A3 + E3))[::-1]
    weyl_ok = all((eig_A3[k] + eig_E3[-1] - 1e-12 <= eig_AE3[k] <= eig_A3[k] + eig_E3[0] + 1e-12) for k in range(3))
    print("\n[4] 例题 16.3：3×3 Weyl 特征值扰动区间检验 (||E||_2 = 0.5):")
    print(f"    原谱 λ(A) = {eig_A3.tolist()} | 扰动谱 λ(E) = {[round(float(x), 4) for x in eig_E3]}")
    print(f"    扰动后真谱 λ(A+E) = {[round(float(x), 5) for x in eig_AE3]} | 全部落在 Weyl 护栏内 ? -> {weyl_ok}")

    # 5. Sylvester 惯性定理 + 正定唯一平方根检验
    rng = np.random.default_rng(16)
    S_inv = rng.standard_normal((4, 4)) + 2.0 * np.eye(4)
    A_ind = np.diag([4.0, 1.5, 0.0, -3.0])
    B_cong = S_inv.T @ A_ind @ S_inv
    eigs_cong = np.linalg.eigvalsh(B_cong)
    inertia_A = (int(np.sum(np.diag(A_ind) > 1e-10)), int(np.sum(np.diag(A_ind) < -1e-10)), int(np.sum(np.abs(np.diag(A_ind)) <= 1e-10)))
    inertia_B = (int(np.sum(eigs_cong > 1e-10)), int(np.sum(eigs_cong < -1e-10)), int(np.sum(np.abs(eigs_cong) <= 1e-10)))
    A_sqrt = linalg.sqrtm(np.array(A2.tolist(), dtype=float))
    sqrt_err = np.linalg.norm(A_sqrt @ A_sqrt - np.array(A2.tolist(), dtype=float), "fro")
    print("\n[5] Sylvester 惯性定理与正定矩阵平方根验证:")
    print(f"    原阵惯性 (n+, n-, n0) = {inertia_A} | 随机合同变换 S^T A S 惯性 = {inertia_B}（完全守恒！）")
    print(f"    正定平方根验证 ||(A^{{1/2}})^2 - A||_F = {sqrt_err:.2e}")
    print("=" * 84)


def plot_quadratic_forms_gallery() -> None:
    """绘制图 1：三联 3D 二次型曲面（正定碗 / 半正定槽 / 不定马鞍）+ 底部等高线与正交主轴。"""
    apply_style()
    fig = plt.figure(figsize=(16.0, 5.8))

    configs = [
        (MAT_PD, "① 正定矩阵（碗状抛物面）", r"$\mathbf{A}=\left[5,2;\;2,2\right]$，$\lambda_1=6,\;\lambda_2=1$",
         "Blues", (-1.5, 1.5), (-3.0, 14.0), -3.0),
        (MAT_PSD, "② 半正定矩阵（退化抛物槽）", r"$\mathbf{A}=\left[2,2;\;2,2\right]$，$\lambda_1=4,\;\lambda_2=0$",
         "Greens", (-1.5, 1.5), (-3.0, 14.0), -3.0),
        (MAT_INDEF, "③ 不定矩阵（双曲马鞍面）", r"$\mathbf{A}=\left[2,2;\;2,-1\right]$，$\lambda_1=3,\;\lambda_2=-2$",
         "coolwarm", (-1.5, 1.5), (-9.0, 9.0), -9.0),
    ]

    for idx, (M, title_main, subtitle_tex, cmap_name, lim_xy, lim_z, z_off) in enumerate(configs, start=1):
        ax = fig.add_subplot(1, 3, idx, projection="3d")
        grid = np.linspace(lim_xy[0], lim_xy[1], 65)
        X, Y = np.meshgrid(grid, grid)
        Z = M[0, 0] * X**2 + 2.0 * M[0, 1] * X * Y + M[1, 1] * Y**2
        # 裁剪超高部分避免冲出盒顶遮挡文字
        Z_clip = np.clip(Z, lim_z[0] + 0.5, lim_z[1])

        ax.plot_surface(X, Y, Z_clip, cmap=cmap_name, alpha=0.76, edgecolor="none", antialiased=True)
        # 在底面投影等高线，直观看见椭圆 / 平行线 / 双曲线！
        ax.contour(X, Y, Z, levels=9, zdir="z", offset=z_off, cmap=cmap_name, linewidths=1.35)

        # 计算正交特征主轴（降序：q1 对应最大特征值 λ1，q2 对应最小特征值 λ2）
        eigvals, eigvecs = np.linalg.eigh(M)
        order = np.argsort(eigvals)[::-1]
        lam1, lam2 = eigvals[order[0]], eigvals[order[1]]
        q1, q2 = eigvecs[:, order[0]], eigvecs[:, order[1]]
        # 统一主轴指向第一/二象限便于视觉阅读
        if q1[0] < 0:
            q1 = -q1
        if q2[1] < 0:
            q2 = -q2

        # 在底面等高线平面绘制一对严格垂直的正交特征主轴箭头！
        scale_a = 1.25
        ax.plot([-scale_a * q1[0], scale_a * q1[0]], [-scale_a * q1[1], scale_a * q1[1]], [z_off, z_off],
                color=PALETTE["red"], linewidth=2.4, zorder=10)
        ax.plot([-scale_a * q2[0], scale_a * q2[0]], [-scale_a * q2[1], scale_a * q2[1]], [z_off, z_off],
                color=PALETTE["dark"], linewidth=2.2, linestyle="--", zorder=10)
        ax.text(scale_a * q1[0] * 1.08, scale_a * q1[1] * 1.08, z_off + 0.25, r"$\mathbf{q}_1$",
                color=PALETTE["red"], fontsize=9.8, fontweight="bold")
        # 将 q2 标签放在前景近端 (-q2 方向)，完全避开半透明曲面遮挡！
        ax.text(-scale_a * q2[0] * 1.12, -scale_a * q2[1] * 1.12, z_off + 0.25, r"$\mathbf{q}_2$",
                color=PALETTE["dark"], fontsize=9.8, fontweight="bold")

        # 标出原点驻点 (0, 0, 0)
        ax.scatter([0.0], [0.0], [0.0], color=PALETTE["red"], s=45, zorder=12)

        ax.set_xlim(lim_xy); ax.set_ylim(lim_xy); ax.set_zlim(lim_z)
        ax.set_xlabel("$x_1$", fontsize=9.5, labelpad=2)
        ax.set_ylabel("$x_2$", fontsize=9.5, labelpad=2)
        ax.set_zlabel(r"$\mathbf{x}^\top\mathbf{A}\mathbf{x}$", fontsize=9.5, labelpad=2)
        ax.view_init(elev=25, azim=-55)
        ax.set_title(f"{title_main}\n{subtitle_tex}", fontsize=9.8, fontweight="bold", pad=6)

    fig.suptitle(r"第 16 章核心直觉（一）：实对称二次型 $\mathbf{x}^\top\mathbf{A}\mathbf{x}$ 的三大几何形态与正交特征主轴",
                 fontsize=13.4, fontweight="bold", y=0.99)
    fig.text(0.50, 0.01,
             r"底面红实线 $\mathbf{q}_1$ = 最大特征值主轴（上升最陡 / 椭圆短半轴），黑虚线 $\mathbf{q}_2 \perp \mathbf{q}_1$ = 最小特征值主轴（最平缓 / 槽底零谷 / 马鞍下弯方向）",
             ha="center", va="bottom", fontsize=9.0, color="#334155", fontweight="bold")
    fig.tight_layout(rect=[0.0, 0.04, 1.0, 0.94])
    save_fig(fig, "ch16_quadratic_forms_gallery.png")
    plt.close(fig)


def plot_rayleigh_weyl_interlacing() -> None:
    """绘制图 2：左图单位圆上 Rayleigh 商极值波浪 + 右图 Weyl 扰动护栏与 Cauchy 交错拉链。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.4), gridspec_kw={"width_ratios": [1.0, 1.08]})

    # ---------- 左图：单位圆方向角 θ 上的 Rayleigh 商 R_A(θ) ----------
    thetas = np.linspace(0.0, 2.0 * np.pi, 400)
    U_circ = np.vstack([np.cos(thetas), np.sin(thetas)])  # 2 × 400

    # 曲线 1：正定阵 MAT_PD (λ1=6, λ2=1)
    R_pd = np.sum(U_circ * (MAT_PD @ U_circ), axis=0)
    # 曲线 2：不定阵 MAT_INDEF (λ1=3, λ2=-2)
    R_ind = np.sum(U_circ * (MAT_INDEF @ U_circ), axis=0)

    ax1.plot(thetas, R_pd, "-", color=PALETTE["blue"], linewidth=2.6,
             label=r"正定阵 $\mathbf{A}_{\mathrm{PD}}=[5,2;\;2,2]$（$\lambda_1=6,\;\lambda_2=1$）")
    ax1.plot(thetas, R_ind, "-", color=PALETTE["red"], linewidth=2.4,
             label=r"不定阵 $\mathbf{A}_{\mathrm{indef}}=[2,2;\;2,-1]$（$\lambda_1=3,\;\lambda_2=-2$）")

    # 水平特征值边界参考线
    ax1.axhline(6.0, color=PALETTE["blue"], linestyle="--", alpha=0.50, linewidth=1.3)
    ax1.axhline(1.0, color=PALETTE["blue"], linestyle=":", alpha=0.55, linewidth=1.3)
    ax1.axhline(3.0, color=PALETTE["red"], linestyle="--", alpha=0.45, linewidth=1.3)
    ax1.axhline(-2.0, color=PALETTE["red"], linestyle=":", alpha=0.50, linewidth=1.3)
    ax1.axhline(0.0, color="#94a3b8", linewidth=1.0)

    # 精准标出 MAT_PD 的波峰 θ1 = atan2(1, 2) 与波谷 θ2 = θ1 + π/2
    th1_pd = float(np.arctan2(1.0, 2.0))
    th2_pd = th1_pd + 0.5 * np.pi
    ax1.scatter([th1_pd, th2_pd], [6.0, 1.0], color=PALETTE["blue"], s=68, zorder=7)
    ax1.annotate(r"波峰精准卡死 $\lambda_1 = 6$" + "\n" + r"方向 $\mathbf{q}_1 = (2,1)^\top/\sqrt{5}$",
                 xy=(th1_pd, 6.0), xytext=(th1_pd + 0.65, 6.45),
                 fontsize=8.2, fontweight="bold", color=PALETTE["blue"],
                 bbox=dict(boxstyle="round,pad=0.20", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.5))
    ax1.annotate(r"波谷卡死 $\lambda_2 = 1$" + "\n" + r"正交轴 $\theta_2 = \theta_1 + \frac{\pi}{2}$",
                 xy=(th2_pd, 1.0), xytext=(th2_pd + 0.45, 0.10),
                 fontsize=8.1, fontweight="bold", color=PALETTE["blue"],
                 bbox=dict(boxstyle="round,pad=0.20", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.5))

    # 标出不定阵穿零点与最低谷 λ2 = -2
    th2_ind = float(np.arctan2(-2.0, 1.0) + np.pi)  # 第二象限 (-1, 2)/sqrt(5) -> 实际 eigvec for λ=-2: (2-(-2))x+2y=0 => 4x+2y=0 => (1, -2)
    th2_ind = float(np.arctan2(2.0, -1.0))
    ax1.scatter([th2_ind], [-2.0], color=PALETTE["red"], s=68, zorder=7)
    ax1.annotate(r"不定阵波谷 $\lambda_2 = -2 < 0$", xy=(th2_ind, -2.0), xytext=(th2_ind + 0.65, -2.55),
                 fontsize=8.2, fontweight="bold", color=PALETTE["red"],
                 bbox=dict(boxstyle="round,pad=0.18", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5))

    ax1.set_xticks([0, np.pi / 2, np.pi, 1.5 * np.pi, 2 * np.pi])
    ax1.set_xticklabels(["$0$", r"$\pi/2$", r"$\pi$", r"$3\pi/2$", r"$2\pi$"])
    ax1.set_xlim(0.0, 2.0 * np.pi); ax1.set_ylim(-3.1, 7.6)
    ax1.set_xlabel(r"单位向量方向角 $\theta$（$\mathbf{u}(\theta) = (\cos\theta, \sin\theta)^\top$）", fontsize=10.3)
    ax1.set_ylabel(r"Rayleigh 商 $R_{\mathbf{A}}(\theta) = \mathbf{u}^\top\mathbf{A}\mathbf{u}$", fontsize=10.3)
    ax1.legend(loc="upper right", fontsize=8.0, framealpha=0.95)
    ax1.set_title(r"Rayleigh-Ritz 变分极值：波峰/波谷即最大/最小特征值", fontsize=10.5, fontweight="bold", pad=8)

    # ---------- 右图：Weyl 特征值扰动护栏 + Cauchy 交错定理拉链 ----------
    rng = np.random.default_rng(1616)
    # 构造具有清晰谱间距的 5×5 对称阵 A0（非对角随机正交旋转，避免平凡对角阵！）
    Q_rand, _ = np.linalg.qr(rng.standard_normal((WEYL_DIM, WEYL_DIM)))
    base_eigs = np.array([8.0, 5.2, 2.6, -0.4, -3.2])
    A0 = Q_rand @ np.diag(base_eigs) @ Q_rand.T
    A0 = 0.5 * (A0 + A0.T)

    # 构造固定单位谱范数的对称扰动阵 E（||E||_2 = 1.0）
    M_noise = rng.standard_normal((WEYL_DIM, WEYL_DIM))
    E_sym = 0.5 * (M_noise + M_noise.T)
    E_sym = E_sym / np.linalg.norm(E_sym, 2)  # 精准归一化 ||E||_2 = 1.0！

    ts = WEYL_T_GRID
    trajs = np.zeros((len(ts), WEYL_DIM))
    for i, t_val in enumerate(ts):
        trajs[i] = np.sort(np.linalg.eigvalsh(A0 + t_val * E_sym))[::-1]

    # 计算 4×4 主子阵（删去第 5 行第 5 列）的 4 个特征值，展示 Cauchy 交错！
    B_sub = A0[:4, :4]
    eigs_sub = np.sort(np.linalg.eigvalsh(B_sub))[::-1]
    interlace_ok = all(base_eigs[k] >= eigs_sub[k] - 1e-12 and eigs_sub[k] >= base_eigs[k + 1] - 1e-12 for k in range(4))
    print(f"[Cauchy Interlacing] 5×5 谱={base_eigs.tolist()} | 4×4 主子阵谱={[round(float(x), 3) for x in eigs_sub]} | 交错成立 -> {interlace_ok}")

    colors_5 = [PALETTE["blue"], PALETTE["teal"], PALETTE["green"], PALETTE["purple"], PALETTE["red"]]
    for k in range(WEYL_DIM):
        c_k = colors_5[k]
        # 画 Weyl 护栏扇形通道 [λ_k(A) - t||E||_2, λ_k(A) + t||E||_2]
        lo_band = base_eigs[k] - ts * 1.0
        hi_band = base_eigs[k] + ts * 1.0
        ax2.fill_between(ts, lo_band, hi_band, color=c_k, alpha=0.14, zorder=1)
        ax2.plot(ts, hi_band, "--", color=c_k, alpha=0.45, linewidth=1.0, zorder=2)
        ax2.plot(ts, lo_band, "--", color=c_k, alpha=0.45, linewidth=1.0, zorder=2)
        # 真实特征值演化曲线
        lbl = (r"真实谱轨迹 $\lambda_k(\mathbf{A}+t\mathbf{E})$（共 5 支）" if k == 0 else None)
        ax2.plot(ts, trajs[:, k], "-", color=c_k, linewidth=2.3, zorder=5, label=lbl)
        # 在 t = 0 处标出原特征值圆点
        ax2.scatter([0.0], [base_eigs[k]], color=c_k, s=50, zorder=7)
        ax2.text(-0.04, base_eigs[k], rf"$\lambda_{k+1}$", ha="right", va="center",
                 fontsize=8.8, fontweight="bold", color=c_k)

    # 在 t = -0.10 处竖排标出 4×4 主子阵特征值（橙色菱形），直观呈现 Cauchy 交错拉链！
    ax2.axvline(0.0, color="#64748b", linewidth=1.2, zorder=3)
    ax2.scatter(np.full(4, -0.115), eigs_sub, marker="D", color=PALETTE["orange"], s=58, edgecolors="#9a3412",
                linewidths=0.9, zorder=8, label=r"$4\times 4$ 主子阵特征值 $\mu_1,\dots,\mu_4$（Cauchy 交错！）")
    for m_idx, mu_val in enumerate(eigs_sub):
        ax2.plot([-0.115, 0.0], [mu_val, mu_val], color=PALETTE["orange"], linestyle=":", linewidth=1.0, alpha=0.75)
        ax2.text(-0.155, mu_val, rf"$\mu_{m_idx+1}$", ha="right", va="center",
                 fontsize=8.4, fontweight="bold", color="#c2410c")

    # 图例中补充一条阴影护栏说明项
    ax2.fill_between([], [], [], color=PALETTE["gray"], alpha=0.22,
                     label=r"Weyl 扰动护栏带 $\lambda_k(\mathbf{A}) \pm t\|\mathbf{E}\|_2$")

    ax2.text(0.98, 0.04,
             r"Weyl 护栏：$|\lambda_k(\mathbf{A}+t\mathbf{E}) - \lambda_k(\mathbf{A})| \leq t\|\mathbf{E}\|_2$" + "\n" +
             r"Cauchy 拉链：$\lambda_1 \geq \mu_1 \geq \lambda_2 \geq \mu_2 \geq \cdots \geq \mu_4 \geq \lambda_5$",
             transform=ax2.transAxes, ha="right", va="bottom", fontsize=8.1, color=PALETTE["dark"], linespacing=1.42,
             bbox=dict(boxstyle="round,pad=0.26", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.96))

    ax2.set_xlim(-0.24, 1.04); ax2.set_ylim(-5.1, 10.6)
    ax2.set_xlabel(r"对称扰动强度 $t$（固定 $\|\mathbf{E}\|_2 = 1$；左侧 $t<0$ 标尺示 Cauchy 交错）", fontsize=10.0)
    ax2.set_ylabel("实特征值", fontsize=10.3)
    ax2.legend(loc="upper left", fontsize=7.9, framealpha=0.95)
    ax2.set_title("Weyl 扰动护栏实测与 Cauchy 特征值交错拉链（$5\\times 5$ 对称阵）", fontsize=10.5, fontweight="bold", pad=8)

    fig.suptitle(r"第 16 章核心直觉（二）：Rayleigh 商极值刻画、Weyl 谱扰动护栏与 Cauchy 交错定理",
                 fontsize=13.4, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch16_rayleigh_weyl_interlacing.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_quadratic_forms_gallery()
    plot_rayleigh_weyl_interlacing()
