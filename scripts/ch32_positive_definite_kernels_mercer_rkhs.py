"""
第 32 章：正定核、Mercer 定理与再生核希尔伯特空间（RKHS）— 符号/数值验证与高清可视化脚本

生成图像：
1. assets/ch32_mercer_spectrum_and_kernel_gallery.png
   - (a) 高斯 RBF 核在 [-1, 1] 上的 Mercer 前 5 阶标准正交特征函数（Gauss-Legendre Nyström 高精度求解）
   - (b) 四种核心核函数的 Mercer 特征值衰减速度对数大对决（超指数 vs O(n^-4) vs O(n^-2)）
   - (c) 不同核 RKHS 单位球面（||f||_H = 1）内的典型函数形态对比（RBF 光滑 vs Matérn-3/2 vs Laplace 粗糙）
   - (d) 正定核 vs 非正定顶帽核 1_{|x-y|<=1} 的 Gram 矩阵特征值谱对比
2. assets/ch32_reproducing_property_and_representer.png
   - (a) RKHS 核截面基函数 k(·, x_i) 与线性组合 f(x) = sum alpha_i k(x, x_i) 的拼图几何
   - (b) 例题 32.3：Sobolev RKHS（k(x,y)=min(x,y)）中的表示定理最优解（折线样条与正则化曲线）
   - (c) 高斯 RBF RKHS 中的表示定理变分最优解随参数 lambda 的演化
   - (d) 表示定理核心几何实证：垂直分量 f_perp 在观测点全为零且严格抬高泛函值 J(f* + t f_perp)

运行环境：conda activate mathexpert
"""

import numpy as np
import sympy as sp
import matplotlib.pyplot as plt

from plot_style import apply_style, save_fig, PALETTE

# ===================== 可调参数区 =====================
RNG_SEED = 2027
MERCER_N_QUAD = 160     # Gauss-Legendre Nyström 离散节点数
RBF_SIGMA = 0.35        # 高斯 RBF 核尺度参数 sigma
LAPLACE_SIGMA = 0.50    # Laplace 核尺度参数
MATERN_L = 0.35         # Matérn-3/2 核尺度参数
# =====================================================


def k_rbf(x: np.ndarray, y: np.ndarray, sigma: float = RBF_SIGMA) -> np.ndarray:
    """高斯 RBF 核：k(x, y) = exp(-(x - y)^2 / (2 * sigma^2))。"""
    diff = x[:, None] - y[None, :]
    return np.exp(-0.5 * (diff / sigma) ** 2)


def k_matern32(x: np.ndarray, y: np.ndarray, ell: float = MATERN_L) -> np.ndarray:
    """Matérn-3/2 核：k(x, y) = (1 + sqrt(3)|x-y|/ell) * exp(-sqrt(3)|x-y|/ell)。"""
    r = np.sqrt(3.0) * np.abs(x[:, None] - y[None, :]) / ell
    return (1.0 + r) * np.exp(-r)


def k_laplace(x: np.ndarray, y: np.ndarray, sigma: float = LAPLACE_SIGMA) -> np.ndarray:
    """Laplace / 指数核（1D Matérn-1/2）：k(x, y) = exp(-|x - y| / sigma)。"""
    return np.exp(-np.abs(x[:, None] - y[None, :]) / sigma)


def k_sobolev(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Sobolev H_0^1[0, 1] / Brownian 核：k(x, y) = min(x, y)。"""
    return np.minimum(x[:, None], y[None, :])


def mercer_nystrom(kernel_fn, a: float, b: float, n_quad: int = MERCER_N_QUAD):
    """
    利用 Gauss-Legendre 对称加权 Nyström 方法高精度求解积分算子
    (T_k e)(x) = \int_a^b k(x, y) e(y) dy = lambda e(x) 的特征值与标准正交特征函数。
    记 W = diag(w_i)，则对称阵 W^{1/2} K W^{1/2} v = lambda v 给出精确标准正交 e(x_i) = v_i / sqrt(w_i)。
    """
    nodes_ref, weights_ref = np.polynomial.legendre.leggauss(n_quad)
    xs = 0.5 * (b - a) * nodes_ref + 0.5 * (a + b)
    ws = 0.5 * (b - a) * weights_ref
    K = kernel_fn(xs, xs)
    sw = np.sqrt(ws)
    A = (sw[:, None] * K) * sw[None, :]
    A = 0.5 * (A + A.T)
    eigvals, eigvecs = np.linalg.eigh(A)
    idx = np.argsort(eigvals)[::-1]
    eigvals = eigvals[idx]
    eigvecs = eigvecs[:, idx]
    # 还原为 L^2[a, b] 标准正交特征函数在节点上的取值：sum w_i e_k(x_i)^2 = 1
    efuncs = eigvecs / sw[:, None]
    # 统一符号约定（令每个特征函数在最右端附近或最大峰值为正，便于美观作图）
    for j in range(efuncs.shape[1]):
        if efuncs[-1, j] < 0:
            efuncs[:, j] *= -1.0
    return xs, ws, eigvals, efuncs


def run_symbolic_and_numeric_verifications() -> None:
    """运行本章核心例题与定理的 SymPy 符号与 NumPy 数值双校验。"""
    print("=" * 74)
    print("第 32 章：正定核、Mercer 定理与再生核希尔伯特空间（RKHS）— 符号与数值验证")
    print("=" * 74)

    # 1. 例题 32.2(a)：二次多项式核 (1 + x^T y)^2 展开与 6 维显式特征映射校验
    x1, x2, y1, y2 = sp.symbols("x1 x2 y1 y2", real=True)
    k_poly = sp.expand((1 + x1 * y1 + x2 * y2) ** 2)
    phi_x = sp.Matrix([1, sp.sqrt(2) * x1, sp.sqrt(2) * x2, x1**2, sp.sqrt(2) * x1 * x2, x2**2])
    phi_y = sp.Matrix([1, sp.sqrt(2) * y1, sp.sqrt(2) * y2, y1**2, sp.sqrt(2) * y1 * y2, y2**2])
    diff_poly = sp.simplify(k_poly - (phi_x.T * phi_y)[0])
    print(f"[例题 32.2(a)] 二次多项式核 (1+x^T y)^2 - <Phi(x), Phi(y)> = {diff_poly}")

    # 2. 例题 32.2(b)：非正定顶帽核 1_{|x-y|<=1} 在 {0, 0.8, 1.6} 的 3x3 Gram 矩阵特征值
    K_box = sp.Matrix([[1, 1, 0], [1, 1, 1], [0, 1, 1]])
    eigs_box = K_box.eigenvals()
    print(f"[例题 32.2(b)] 顶帽核 3x3 Gram 矩阵精确特征值 = {eigs_box}（含负特征值 1 - sqrt(2) ≈ {1 - np.sqrt(2):.6f} < 0！）")

    # 3. 例题 32.3：Sobolev RKHS k(x,y)=min(x,y) 三点精确插值与三对角逆阵校验
    pts = [sp.Rational(1, 5), sp.Rational(1, 2), sp.Rational(4, 5)]
    vals = sp.Matrix([sp.Rational(1, 2), sp.Rational(6, 5), sp.Rational(2, 5)])
    K_sob = sp.Matrix([[min(xi, xj) for xj in pts] for xi in pts])
    K_sob_inv = K_sob.inv()
    alpha_exact = K_sob_inv * vals
    # 计算最小 RKHS 范数平方 alpha^T K alpha == sum (Delta y)^2 / (Delta x)（分段折线导数 L^2 能量！）
    rkhs_norm_sq = sp.simplify((alpha_exact.T * K_sob * alpha_exact)[0])
    # 直接用斜率积分验证：\int_0^{0.2} (0.5/0.2)^2 + \int_{0.2}^{0.5} (0.7/0.3)^2 + \int_{0.5}^{0.8} (-0.8/0.3)^2
    slope_energy = (
        (vals[0] / pts[0]) ** 2 * pts[0]
        + ((vals[1] - vals[0]) / (pts[1] - pts[0])) ** 2 * (pts[1] - pts[0])
        + ((vals[2] - vals[1]) / (pts[2] - pts[1])) ** 2 * (pts[2] - pts[1])
    )
    print(f"\n[例题 32.3] Sobolev RKHS 三点插值 (0.2, 0.5), (0.5, 1.2), (0.8, 0.4):")
    print(f"  K_sob^(-1) = {K_sob_inv.tolist()}（惊现严格三对角结构！）")
    print(f"  alpha* = {alpha_exact.T.tolist()[0]}")
    print(f"  最小 RKHS 范数平方 alpha^T K alpha = {rkhs_norm_sq} = {float(rkhs_norm_sq):.6f}")
    print(f"  折线导数能量 int_0^1 (f'(t))^2 dt = {sp.simplify(slope_energy)}, 二者之差 = {sp.simplify(rkhs_norm_sq - slope_energy)}")

    # 4. 检验高斯 RBF 核 Mercer 展开重构精度与迹恒等式 \sum \lambda_n == \int_{-1}^1 k(x, x) dx = 2
    xs, ws, eigvals_rbf, efuncs_rbf = mercer_nystrom(lambda a, b: k_rbf(a, b, RBF_SIGMA), -1.0, 1.0)
    pos_eigs = eigvals_rbf[eigvals_rbf > 1e-15]
    K_true = k_rbf(xs, xs, RBF_SIGMA)
    K_rec = (efuncs_rbf[:, :len(pos_eigs)] * pos_eigs[None, :]) @ efuncs_rbf[:, :len(pos_eigs)].T
    print(f"\n[Mercer 定理数值检验] 高斯 RBF 核 (sigma={RBF_SIGMA}) 在 [-1, 1] 上：")
    print(f"  迹验证：sum lambda_n = {np.sum(pos_eigs):.12f} vs int_{-1}^1 k(x,x)dx = 2.000000000000")
    print(f"  Mercer 展开一致重构最大误差（仅需前 {len(pos_eigs)} 项）：{np.max(np.abs(K_true - K_rec)):.3e}")

    # 5. 检验表示定理中的正交分量 f_perp 在观测点全为零且满足勾股定理
    x_obs = np.array([-0.7, -0.2, 0.35, 0.8])
    y_obs = np.array([0.4, 1.1, -0.3, 0.8])
    lam_reg = 0.1
    K_oo = k_rbf(x_obs, x_obs, RBF_SIGMA)
    alpha_rbf = np.linalg.solve(K_oo + lam_reg * np.eye(len(x_obs)), y_obs)
    # 构造 f_perp = k(·, z0) - P_M k(·, z0)，其中 z0 = 0.05 不在观测点中
    z0 = np.array([0.05])
    k_oz = k_rbf(x_obs, z0, RBF_SIGMA)[:, 0]
    beta_proj = np.linalg.solve(K_oo, k_oz)
    # f_perp(x_i) = k(x_i, z0) - sum_j beta_j k(x_i, x_j)
    f_perp_at_obs = k_oz - K_oo @ beta_proj
    # <f*, f_perp>_H = alpha^T (k_oz - K_oo beta_proj) == 0!
    inner_star_perp = float(alpha_rbf @ f_perp_at_obs)
    norm_perp_sq = float(1.0 - k_oz @ beta_proj)
    print(f"\n[表示定理正交检验] f_perp = k(·, 0.05) - P_M k(·, 0.05):")
    print(f"  max_i |f_perp(x_i)| = {np.max(np.abs(f_perp_at_obs)):.3e}（观测点处精准为零！）")
    print(f"  <f*, f_perp>_H = {inner_star_perp:.3e}, ||f_perp||_H^2 = {norm_perp_sq:.6f}")
    print("=" * 74)


def plot_mercer_spectrum_and_kernel_gallery() -> None:
    """绘制图 1：高斯 RBF 核 Mercer 特征函数、特征值衰减对决、不同核 RKHS 单位球函数与非正定反例。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(15.0, 11.4))
    ax1, ax2, ax3, ax4 = axes.ravel()

    # ---------- (a) 高斯 RBF 核的 Mercer 前 5 阶特征函数 ----------
    xs, _, eigs_rbf, ef_rbf = mercer_nystrom(lambda a, b: k_rbf(a, b, RBF_SIGMA), -1.0, 1.0)
    cols_a = [PALETTE["blue"], PALETTE["green"], PALETTE["orange"], PALETTE["purple"], PALETTE["red"]]
    for j, col in enumerate(cols_a):
        ax1.plot(xs, ef_rbf[:, j], color=col, linewidth=2.3,
                 label=rf"$e_{{{j+1}}}(x)$，$\lambda_{{{j+1}}} = {eigs_rbf[j]:.4f}$")
    ax1.axhline(0.0, color="#94a3b8", linewidth=1.0, linestyle=":")
    ax1.annotate(
        rf"高斯 RBF 核（$\sigma={RBF_SIGMA}$）的紧自伴积分算子：" + "\n"
        + r"特征函数光滑且在 $L^2[-1,1]$ 中两两正交，" + "\n"
        + rf"特征值急速萎缩（$\lambda_1\approx {eigs_rbf[0]:.2f} \to \lambda_5\approx {eigs_rbf[4]:.2f}$）！",
        xy=(0.0, ef_rbf[len(xs) // 2, 0]), xytext=(-0.96, -1.78),
        fontsize=8.1, fontweight="bold", color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#f8fafc", edgecolor="#64748b", alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax1.set_xlim(-1.03, 1.03); ax1.set_ylim(-1.95, 2.05)
    ax1.set_xlabel("$x \\in [-1, 1]$", fontsize=10.5); ax1.set_ylabel("$e_n(x)$", fontsize=10.5)
    ax1.legend(loc="upper center", ncol=2, fontsize=7.8, framealpha=0.95)
    ax1.set_title(r"(a) 高斯 RBF 核在 $[-1,1]$ 上的 Mercer 前 5 阶特征函数", fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (b) 四种核函数的 Mercer 特征值衰减速度对数大对决 ----------
    _, _, eigs_rbf_wide, _ = mercer_nystrom(lambda a, b: k_rbf(a, b, 0.55), -1.0, 1.0)
    _, _, eigs_mat, _ = mercer_nystrom(lambda a, b: k_matern32(a, b, MATERN_L), -1.0, 1.0)
    _, _, eigs_lap, _ = mercer_nystrom(lambda a, b: k_laplace(a, b, LAPLACE_SIGMA), -1.0, 1.0)

    n_show = 28
    idx = np.arange(1, n_show + 1)
    ax2.semilogy(idx, np.maximum(eigs_lap[:n_show], 1e-16), "s-", color=PALETTE["orange"], markersize=4.5, linewidth=2.2,
                 label=r"Laplace 核 $e^{-|x-y|/\sigma}$：$\lambda_n \sim O(n^{-2})$（较粗糙，$H^1$ 级）")
    ax2.semilogy(idx, np.maximum(eigs_mat[:n_show], 1e-16), "^-", color=PALETTE["teal"], markersize=4.8, linewidth=2.2,
                 label=r"Matérn-3/2 核：$\lambda_n \sim O(n^{-4})$（一次可微，$H^2$ 级）")
    ax2.semilogy(idx[:22], np.maximum(eigs_rbf[:22], 1e-16), "o-", color=PALETTE["blue"], markersize=4.6, linewidth=2.3,
                 label=rf"高斯 RBF 核（$\sigma={RBF_SIGMA}$）：超指数暴跌（$C^\infty$ 极光滑！）")
    ax2.semilogy(idx[:15], np.maximum(eigs_rbf_wide[:15], 1e-16), "D--", color=PALETTE["red"], markersize=4.4, linewidth=2.1,
                 label=r"宽尺度高斯核（$\sigma=0.55$）：14 阶即坠至 $10^{-15}$！")
    ax2.annotate(
        r"Mercer RKHS 范数公式：" + "\n"
        + r"$\|f\|_{\mathcal{H}_k}^2 = \sum_{n=1}^\infty \frac{|c_n|^2}{\lambda_n}$" + "\n"
        + r"$\lambda_n$ 衰减越快 $\Rightarrow$ 高频惩罚 $\frac{1}{\lambda_n}$ 越狠" + "\n"
        + r"$\Rightarrow$ RKHS 内的函数越极端光滑！",
        xy=(14, eigs_rbf[13]), xytext=(16.5, 4.0e-9),
        fontsize=8.1, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.4, connectionstyle="arc3,rad=0.18"),
    )
    ax2.set_xlim(0.5, n_show + 0.5); ax2.set_ylim(1e-16, 4.0)
    ax2.set_xlabel("Mercer 模态序号 $n$", fontsize=10.5); ax2.set_ylabel("特征值 $\\lambda_n$（对数尺度）", fontsize=10.5)
    ax2.legend(loc="lower left", fontsize=7.6, framealpha=0.95)
    ax2.set_title(r"(b) Mercer 特征值衰减阶梯：决定 RKHS 函数光滑度的密码", fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (c) 不同核 RKHS 单位球面（||f||_H = 1）内的典型函数形态对比 ----------
    # 用 Mercer 特征基合成单位 RKHS 范数函数：f = sum (sqrt(lambda_n) * z_n) e_n，满足 ||f||_H^2 = sum z_n^2 = 1！
    rng = np.random.default_rng(RNG_SEED)
    _, _, eigs_l_full, ef_l_full = mercer_nystrom(lambda a, b: k_laplace(a, b, 0.45), -1.0, 1.0)
    _, _, eigs_m_full, ef_m_full = mercer_nystrom(lambda a, b: k_matern32(a, b, 0.35), -1.0, 1.0)

    def sample_unit_rkhs(eigs, ef, z_raw, k_max=100):
        pos = eigs[:k_max] > 1e-14
        ev = eigs[:k_max][pos]
        ef_sub = ef[:, :k_max][:, pos]
        z = z_raw[:len(ev)]
        z = z / np.linalg.norm(z)  # 精确满足 ||f||_H = sqrt(sum c_n^2 / lam_n) = ||z||_2 = 1!
        return ef_sub @ (np.sqrt(ev) * z)

    # 共享同一组递减随机权重 z_raw（高频保留足够振幅以充分展现粗糙度差异）
    z_shared = rng.standard_normal(120) / (np.arange(1, 121) ** 0.55)
    f_rbf_u = sample_unit_rkhs(eigs_rbf, ef_rbf, z_shared, 100)
    f_mat_u = sample_unit_rkhs(eigs_m_full, ef_m_full, z_shared, 100)
    f_lap_u = sample_unit_rkhs(eigs_l_full, ef_l_full, z_shared, 100)

    ax3.plot(xs, f_rbf_u, color=PALETTE["blue"], linewidth=2.5,
             label=r"高斯 RBF 核 RKHS 单位元（$\|f\|_{\mathcal{H}}=1$，$C^\infty$ 丝滑无折角）")
    ax3.plot(xs, f_mat_u, color=PALETTE["teal"], linewidth=2.2, linestyle="--",
             label=r"Matérn-3/2 核 RKHS 单位元（$\|f\|_{\mathcal{H}}=1$，$C^1$ 柔和微曲）")
    ax3.plot(xs, f_lap_u, color=PALETTE["orange"], linewidth=1.8, alpha=0.92,
             label=r"Laplace 核 RKHS 单位元（$\|f\|_{\mathcal{H}}=1$，连续但锯齿微颤）")
    ax3.axhline(1.0, color=PALETTE["red"], linestyle=":", linewidth=1.3, label=r"核逐点包络上界 $|f(x)| \leq \sqrt{k(x,x)}\|f\|_{\mathcal{H}} = 1$")
    ax3.axhline(-1.0, color=PALETTE["red"], linestyle=":", linewidth=1.3)
    ax3.annotate(
        r"同用相同 $\ell^2$ 单位坐标 $z_n$，仅换核函数：" + "\n"
        + r"三条曲线全部严格锁在 $[-1, 1]$ 包络内，" + "\n"
        + r"绝不出现 Ch 31 $L^2$ 的尖峰爆破！",
        xy=(0.15, f_lap_u[int(0.575 * len(xs))]), xytext=(-0.95, -0.94),
        fontsize=8.0, fontweight="bold", color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.24", facecolor="#f8fafc", edgecolor="#64748b", alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax3.set_xlim(-1.03, 1.03); ax3.set_ylim(-1.18, 1.48)
    ax3.set_xlabel("$x \\in [-1, 1]$", fontsize=10.5); ax3.set_ylabel("$f(x)$", fontsize=10.5)
    ax3.legend(loc="upper left", fontsize=7.6, framealpha=0.95)
    ax3.set_title(r"(c) 不同核函数 RKHS 单位球面（$\|f\|_{\mathcal{H}}=1$）典型函数对比", fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (d) 正定核 vs 非正定顶帽核 1_{|x-y|<=1} 的 Gram 矩阵特征值对比 ----------
    pts_g = np.linspace(0.0, 4.0, 12)
    K_g_rbf = k_rbf(pts_g, pts_g, 0.8)
    K_g_box = (np.abs(pts_g[:, None] - pts_g[None, :]) <= 1.0).astype(float)
    ev_rbf_g = np.sort(np.linalg.eigvalsh(K_g_rbf))[::-1]
    ev_box_g = np.sort(np.linalg.eigvalsh(K_g_box))[::-1]
    bar_x = np.arange(1, len(pts_g) + 1)
    width = 0.38
    ax4.bar(bar_x - width / 2, ev_rbf_g, width=width, color=PALETTE["blue"], alpha=0.88,
            label=r"正定高斯核 Gram 矩阵特征值（全部 $\geq 0$！）")
    ax4.bar(bar_x + width / 2, ev_box_g, width=width, color=PALETTE["red"], alpha=0.85,
            label=r"非正定顶帽核 $\mathbf{1}_{|x-y|\leq 1}$ Gram 特征值（惊现负值！）")
    ax4.axhline(0.0, color=PALETTE["dark"], linewidth=1.2)
    min_box_idx = int(np.argmin(ev_box_g)) + 1
    ax4.annotate(
        rf"顶帽核出现多个负特征值（最小 $\approx {ev_box_g[-1]:.2f} < 0$）！" + "\n"
        + r"$\Rightarrow$ 存在 $\mathbf{c}$ 使 $\mathbf{c}^\top\mathbf{K}\mathbf{c} < 0$，" + "\n"
        + r"破坏内积正定性，绝无对应 RKHS！",
        xy=(min_box_idx + width / 2, ev_box_g[-1]), xytext=(3.8, -1.05),
        fontsize=8.1, fontweight="bold", color=PALETTE["red"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5, connectionstyle="arc3,rad=0.14"),
    )
    ax4.set_xlim(0.3, len(pts_g) + 0.7); ax4.set_ylim(-1.45, 5.2)
    ax4.set_xticks(bar_x)
    ax4.set_xlabel("Gram 矩阵特征值序号（$n=12$ 均匀采样点）", fontsize=10.5)
    ax4.set_ylabel("特征值大小", fontsize=10.5)
    ax4.legend(loc="upper right", fontsize=8.0, framealpha=0.95)
    ax4.set_title(r"(d) 正定核判定试金石：Gram 矩阵全非负 vs 顶帽核负特征值反例", fontsize=11.0, fontweight="bold", pad=8)

    fig.suptitle(r"第 32 章核心直觉（一）：正定核、Mercer 特征分解与 RKHS 函数光滑度谱系",
                 fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch32_mercer_spectrum_and_kernel_gallery.png")
    plt.close(fig)


def plot_reproducing_property_and_representer() -> None:
    """绘制图 2：再生核拼图、例题 32.3 Sobolev 样条、高斯核表示定理及正交分量严增惩罚实证。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(15.0, 11.4))
    ax1, ax2, ax3, ax4 = axes.ravel()

    # ---------- (a) 再生核截面基函数拼图 ----------
    xg = np.linspace(-1.2, 1.2, 500)
    anchors = np.array([-0.8, -0.3, 0.2, 0.75])
    alphas = np.array([0.85, -0.55, 1.05, -0.40])
    sig_a = 0.26
    f_comb = np.zeros_like(xg)
    cols_k = [PALETTE["teal"], PALETTE["orange"], PALETTE["green"], PALETTE["purple"]]
    for i, (xi, ai, col) in enumerate(zip(anchors, alphas, cols_k)):
        comp = ai * np.exp(-0.5 * ((xg - xi) / sig_a) ** 2)
        f_comb += comp
        ax1.plot(xg, comp, "--", color=col, linewidth=1.7, alpha=0.85,
                 label=rf"$\alpha_{i+1} k(\cdot, {xi:+.1f})$（$\alpha_{i+1}={ai:+.2f}$）")
    ax1.plot(xg, f_comb, color=PALETTE["blue"], linewidth=2.8, label=r"合成函数 $f(x)=\sum_{i=1}^4 \alpha_i k(x, x_i) \in \mathcal{H}_k$")
    f_at_anchors = k_rbf(anchors, anchors, sig_a) @ alphas
    ax1.scatter(anchors, f_at_anchors, s=75, color=PALETTE["red"], edgecolor="white", linewidth=1.1, zorder=6)
    ax1.axhline(0.0, color="#94a3b8", linewidth=1.0, linestyle=":")
    ax1.annotate(
        r"再生性：$f(x_j) = \langle k(\cdot, x_j),\; f\rangle_{\mathcal{H}_k}$" + "\n"
        + r"且 RKHS 范数直接由 Gram 矩阵算出：" + "\n"
        + r"$\|f\|_{\mathcal{H}_k}^2 = \boldsymbol{\alpha}^\top \mathbf{K} \boldsymbol{\alpha}$！",
        xy=(anchors[2], f_at_anchors[2]), xytext=(-1.15, 0.85),
        fontsize=8.1, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.4, connectionstyle="arc3,rad=-0.12"),
    )
    ax1.set_xlim(-1.22, 1.22); ax1.set_ylim(-0.90, 1.48)
    ax1.set_xlabel("$x$", fontsize=10.5); ax1.set_ylabel("$f(x)$", fontsize=10.5)
    ax1.legend(loc="lower left", ncol=2, fontsize=7.5, framealpha=0.95)
    ax1.set_title(r"(a) RKHS 核截面拼图：任意有限组合 $f = \sum \alpha_i k(\cdot, x_i)$", fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (b) 例题 32.3：Sobolev RKHS（k(x,y)=min(x,y)）中的表示定理最优解 ----------
    x01 = np.linspace(0.0, 1.0, 500)
    pts_s = np.array([0.2, 0.5, 0.8])
    vals_s = np.array([0.5, 1.2, 0.4])
    K_ss = k_sobolev(pts_s, pts_s)
    K_xs = k_sobolev(x01, pts_s)
    for lam_s, col, ls, lbl in [
        (0.0, PALETTE["blue"], "-", r"精确最小范数插值（$\lambda=0$）：分段直线样条，$x>0.8$ 恒平！"),
        (0.02, PALETTE["orange"], "--", r"正则化解（$\lambda=0.02$）：拉平尖角，降低导数能量 $\int (f')^2 dx$"),
        (0.12, PALETTE["green"], "-.", r"强正则化解（$\lambda=0.12$）：整体压向零函数"),
    ]:
        al = np.linalg.solve(K_ss + lam_s * np.eye(3), vals_s)
        ax2.plot(x01, K_xs @ al, color=col, linestyle=ls, linewidth=2.4, label=lbl)
    ax2.scatter(pts_s, vals_s, s=85, color=PALETTE["red"], edgecolor="white", linewidth=1.2, zorder=7,
                label=r"观测点 $(0.2, 0.5),\;(0.5, 1.2),\;(0.8, 0.4)$")
    ax2.annotate(
        r"$x \in [0.8, 1]$ 上 $f'(x)\equiv 0$！" + "\n"
        + r"任何非零斜率只会白白增加" + "\n"
        + r"$\|f\|_{H_0^1}^2 = \int_0^1 (f'(t))^2\,dt$！",
        xy=(0.90, 0.40), xytext=(0.48, 0.08),
        fontsize=8.1, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.4, connectionstyle="arc3,rad=0.18"),
    )
    ax2.set_xlim(-0.02, 1.02); ax2.set_ylim(-0.05, 1.62)
    ax2.set_xlabel("$x \\in [0, 1]$", fontsize=10.5); ax2.set_ylabel("$f^*(x)$", fontsize=10.5)
    ax2.legend(loc="upper left", fontsize=7.6, framealpha=0.95)
    ax2.set_title(r"(b) 例题 32.3：Sobolev 核 $k(x,y)=\min(x,y)$ 的表示定理最优解", fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (c) 高斯 RBF RKHS 中的表示定理最优解随 lambda 演化 ----------
    x_obs = np.array([-0.8, -0.45, -0.1, 0.25, 0.6, 0.85])
    y_obs = np.array([-0.3, 0.85, 0.25, -0.65, 0.55, 0.90])
    sig_c = 0.28
    K_cc = k_rbf(x_obs, x_obs, sig_c)
    K_xc = k_rbf(xg, x_obs, sig_c)
    for lam_c, col, ls in [(1e-4, PALETTE["blue"], "-"), (0.05, PALETTE["orange"], "--"), (0.40, PALETTE["purple"], "-.")]:
        al_c = np.linalg.solve(K_cc + lam_c * np.eye(len(x_obs)), y_obs)
        norm_c = np.sqrt(float(al_c @ K_cc @ al_c))
        ax3.plot(xg, K_xc @ al_c, color=col, linestyle=ls, linewidth=2.3,
                 label=rf"$\lambda={lam_c:g}$（最优解 $\|f^*\|_{{\mathcal{{H}}}}={norm_c:.2f}$）")
    ax3.scatter(x_obs, y_obs, s=80, color=PALETTE["red"], edgecolor="white", linewidth=1.2, zorder=7, label="6 个给定观测点 $(x_i, y_i)$")
    ax3.annotate(
        r"无穷维变分极小化一键降维：" + "\n"
        + r"$\min_{f\in\mathcal{H}_k}\sum (f(x_i)-y_i)^2 + \lambda\|f\|_{\mathcal{H}_k}^2$" + "\n"
        + r"$\Leftrightarrow (\mathbf{K} + \lambda\mathbf{I}_n)\boldsymbol{\alpha} = \mathbf{y}$！",
        xy=(0.25, -0.65), xytext=(-1.14, -1.08),
        fontsize=8.1, fontweight="bold", color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#f8fafc", edgecolor="#64748b", alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax3.set_xlim(-1.18, 1.18); ax3.set_ylim(-1.25, 1.48)
    ax3.set_xlabel("$x$", fontsize=10.5); ax3.set_ylabel("$f^*(x)$", fontsize=10.5)
    ax3.legend(loc="upper left", fontsize=7.9, framealpha=0.95)
    ax3.set_title(r"(c) 高斯 RBF RKHS 中表示定理闭式解随惩罚系数 $\lambda$ 的平滑演化", fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (d) 表示定理核心几何实证：正交分量 f_perp 在观测点归零且严格抬高 J ----------
    x_d = np.array([-0.7, -0.2, 0.35, 0.8])
    y_d = np.array([0.4, 1.1, -0.3, 0.8])
    lam_d = 0.15
    K_dd = k_rbf(x_d, x_d, RBF_SIGMA)
    al_d = np.linalg.solve(K_dd + lam_d * np.eye(len(x_d)), y_d)
    f_star_d = k_rbf(xg, x_d, RBF_SIGMA) @ al_d

    # 构造严格属于 M^perp 的非零函数 f_perp = (k(·, 0.05) - P_M k(·, 0.05))，归一化至 ||f_perp||_H = 1
    z0 = np.array([0.05])
    k_dz = k_rbf(x_d, z0, RBF_SIGMA)[:, 0]
    beta_p = np.linalg.solve(K_dd, k_dz)
    norm_p = np.sqrt(float(1.0 - k_dz @ beta_p))
    f_perp_grid = (k_rbf(xg, z0, RBF_SIGMA)[:, 0] - k_rbf(xg, x_d, RBF_SIGMA) @ beta_p) / norm_p

    ax4.plot(xg, f_star_d, color=PALETTE["blue"], linewidth=2.6, label=r"最优解 $f^* \in M$（$J(f^*)$ 达到全局最小）")
    ax4.plot(xg, f_star_d + 1.2 * f_perp_grid, "--", color=PALETTE["red"], linewidth=2.2,
             label=r"扰动函数 $f^* + 1.2 f_\perp$（$f_\perp \in M^\perp,\; \|f_\perp\|_{\mathcal{H}}=1$）")
    ax4.plot(xg, 1.2 * f_perp_grid, ":", color=PALETTE["teal"], linewidth=2.1,
             label=r"纯正交分量 $1.2 f_\perp(x)$（在 4 个观测点全部精准归零！）")
    ax4.scatter(x_d, k_rbf(x_d, x_d, RBF_SIGMA) @ al_d, s=80, color=PALETTE["orange"], edgecolor="white", linewidth=1.2, zorder=7,
                label=r"观测点取值完全重合：$(f^* + t f_\perp)(x_i) \equiv f^*(x_i)$")
    ax4.scatter(x_d, np.zeros_like(x_d), s=55, facecolors="white", edgecolors=PALETTE["teal"], linewidth=1.8, zorder=7)
    ax4.axhline(0.0, color="#94a3b8", linewidth=1.0, linestyle=":")
    ax4.annotate(
        r"表示定理 5 行证明的几何肉眼版：" + "\n"
        + r"1. 再生性 $\Rightarrow f_\perp(x_i) = \langle k_{x_i}, f_\perp\rangle = 0$" + "\n"
        + r"   （数据损失项纹丝不动！）" + "\n"
        + r"2. 勾股定理 $\Rightarrow \|f^*+tf_\perp\|_{\mathcal{H}}^2 = \|f^*\|_{\mathcal{H}}^2 + t^2$" + "\n"
        + r"   （正则项白白增大，故最优解必有 $f_\perp \equiv 0$！）",
        xy=(0.05, float(f_star_d[np.argmin(np.abs(xg - 0.05))] + 1.2 * f_perp_grid[np.argmin(np.abs(xg - 0.05))])),
        xytext=(-1.15, -1.06),
        fontsize=7.9, fontweight="bold", color=PALETTE["red"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax4.set_xlim(-1.18, 1.18); ax4.set_ylim(-1.22, 1.85)
    ax4.set_xlabel("$x$", fontsize=10.5); ax4.set_ylabel("函数值", fontsize=10.5)
    ax4.legend(loc="upper left", fontsize=7.6, framealpha=0.95)
    ax4.set_title(r"(d) 表示定理核心几何：$f_\perp \in M^\perp$ 过零点且严格抬高范数", fontsize=11.0, fontweight="bold", pad=8)

    fig.suptitle(r"第 32 章核心直觉（二）：再生性、Sobolev 样条与表示定理的纯泛函几何",
                 fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch32_reproducing_property_and_representer.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_mercer_spectrum_and_kernel_gallery()
    plot_reproducing_property_and_representer()
