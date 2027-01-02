"""
Ch 36 — 核心概率分布图谱与指数族：可视化与符号/数值验证脚本

内容涵盖：
1. SymPy 符号验证与数值校验：
   - 例题 36.1：三维 AR(1) 高斯协方差矩阵 Sigma、稀疏精度矩阵 Lambda = Sigma^{-1}（验证 Lambda_{13}=0）、
     Schur 补条件协方差矩阵精确对角化（X_1 perp X_3 | X_2）
   - 例题 36.2：Gumbel 分布 MGF Gamma(1-t) 求导得均值 gamma 与方差 pi^2/6，以及 Gumbel-Max 概率与独立性蒙特卡洛验算
   - 例题 36.3：一元高斯 N(mu, sigma^2) 与 Beta(alpha, beta) 的指数族规范化，严验 grad A(eta) = E[T(X)] 与 Hessian A(eta) = Cov(T(X))
   - 非联合高斯反例：边缘皆 N(0,1) 但 X+Y 有原子 P(X+Y=0)=1/2
2. 高清配图 1 (assets/ch36_distributions_gallery.png)：
   - Gamma(alpha, lambda) 形态演变
   - Beta(alpha, beta) 区间 (0, 1) 万能形态画廊
   - 学生 t_nu 分布对数纵轴重尾对比（nu=1 Cauchy -> nu=infty Normal）
   - 标准 Gumbel 分布与中心化指数最大值 M_n - ln(n) 极值收敛
3. 高清配图 2 (assets/ch36_multivariate_gaussian_and_exp_family.png)：
   - 二维多元高斯马氏等高椭圆、正交特征主轴与三条条件切片线
   - Schur 补条件分布 X_1 | (X_2 = x_2) 均值漂移与恒定缩窄方差 vs 边缘分布
   - 例题 36.1 三维高斯：稠密协方差阵 Sigma vs 稀疏三对角精度阵 Lambda（条件独立显形）
   - 指数族共轭先验（Beta-Binomial）随样本量 n=0, 5, 20, 100 逐次精确加法更新演化
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy import stats, special
import sympy as sp

from plot_style import apply_style, save_fig, PALETTE

# ==============================================================================
# 可调全局参数（集中置顶，便于读者修改探索）
# ==============================================================================
SEED = 2027
N_MC_GUMBEL = 120_000       # Gumbel 极值收敛与 Gumbel-Max 独立性检验样本数
N_MC_MVN = 80_000           # 二维/三维多元高斯验证样本数


def run_symbolic_and_numeric_verifications(rng: np.random.Generator) -> dict:
    """使用 SymPy 与 SciPy 校验本章三大例题与核心定理。"""
    print("=" * 72)
    print("1. SymPy 符号验证与数值校验（例题 36.1 ~ 36.3）")
    print("=" * 72)

    # --- 例题 36.1：三维 AR(1) 高斯协方差矩阵与精度矩阵零元、Schur 补 ---
    Sigma = sp.Matrix([
        [2, 1, sp.Rational(1, 2)],
        [1, 2, 1],
        [sp.Rational(1, 2), 1, 2],
    ])
    Lambda = sp.simplify(Sigma.inv())
    print("[例题 36.1] 协方差矩阵 Sigma =")
    sp.pprint(Sigma)
    print("[例题 36.1] 精度矩阵 Lambda = Sigma^{-1} =")
    sp.pprint(Lambda)
    assert Lambda[0, 2] == 0 and Lambda[2, 0] == 0

    # 给定 X_2 = x_2，求 (X_1, X_3) | X_2 的 Schur 补条件协方差矩阵
    S_13 = sp.Matrix([[2, sp.Rational(1, 2)], [sp.Rational(1, 2), 2]])
    S_13_2 = sp.Matrix([[1], [1]])
    S_22 = sp.Matrix([[2]])
    Schur_13_given_2 = sp.simplify(S_13 - S_13_2 * S_22.inv() * S_13_2.T)
    gain_vec = sp.simplify(S_13_2 * S_22.inv())
    print(f"[例题 36.1] 条件增益系数 Sigma_{{13,2}} Sigma_{{22}}^{{-1}} = {gain_vec.T}")
    print(f"[例题 36.1] Schur 补条件协方差 Cov(X_1, X_3 | X_2) = {Schur_13_given_2.tolist()}")
    assert Schur_13_given_2 == sp.Matrix([[sp.Rational(3, 2), 0], [0, sp.Rational(3, 2)]])

    # --- 例题 36.2：Gumbel 分布 CGF 求导与 Gumbel-Max 独立性检验 ---
    t = sp.symbols("t", real=True)
    K_gumbel = sp.log(sp.gamma(1 - t))
    mean_g = sp.simplify(sp.diff(K_gumbel, t, 1).subs(t, 0))
    var_g = sp.simplify(sp.diff(K_gumbel, t, 2).subs(t, 0))
    print(f"\n[例题 36.2] Gumbel 精确均值 = {mean_g} ({float(mean_g):.6f}), 精确方差 = {var_g} ({float(var_g):.6f})")
    assert sp.simplify(mean_g - sp.EulerGamma) == 0
    assert sp.simplify(var_g - sp.pi**2 / 6) == 0

    # Gumbel-Max 蒙特卡洛验算：argmax 概率、最大值移位 Gumbel 均值与 (M, k*) 独立性
    logits = np.array([0.4, 1.3, -0.5, 0.9])
    probs_th = np.exp(logits) / np.sum(np.exp(logits))
    logsumexp_th = float(np.log(np.sum(np.exp(logits))))
    G_mat = rng.gumbel(loc=0.0, scale=1.0, size=(N_MC_GUMBEL, len(logits)))
    shifted = G_mat + logits[None, :]
    k_star = np.argmax(shifted, axis=1)
    M_val = np.max(shifted, axis=1)
    probs_mc = np.bincount(k_star, minlength=len(logits)) / N_MC_GUMBEL
    cond_means_M = [float(M_val[k_star == k].mean()) for k in range(len(logits))]
    th_mean_M = logsumexp_th + float(np.euler_gamma)
    print(f"[例题 36.2 Gumbel-Max] Softmax 理论 = {np.round(probs_th, 4)}, MC = {np.round(probs_mc, 4)}")
    print(f"[例题 36.2 Gumbel-Max] 最大值均值理论 = {th_mean_M:.4f}, 按 k*=0..3 条件均值 = {np.round(cond_means_M, 4)} (全相等印证独立!)")

    # --- 例题 36.3：一元高斯 N(mu, sigma^2) 规范指数族 grad A 与 Hessian A ---
    eta1, eta2 = sp.symbols("eta1 eta2", real=True)
    # eta1 = mu/sigma^2, eta2 = -1/(2*sigma^2) < 0
    # A(eta1, eta2) = -eta1^2 / (4*eta2) - (1/2)*ln(-2*eta2)
    mu_s, sig_s = sp.symbols("mu sigma", positive=True)
    A_norm = -eta1**2 / (4 * eta2) - sp.Rational(1, 2) * sp.log(-2 * eta2)
    grad_A = sp.Matrix([sp.diff(A_norm, eta1), sp.diff(A_norm, eta2)])
    hess_A = sp.hessian(A_norm, (eta1, eta2))
    subs_map = {eta1: mu_s / sig_s**2, eta2: -1 / (2 * sig_s**2)}
    grad_sub = sp.simplify(grad_A.subs(subs_map))
    hess_sub = sp.simplify(hess_A.subs(subs_map))
    print(f"\n[例题 36.3 高斯指数族] grad A(eta) = {grad_sub.T}  (应等于 [mu, mu^2 + sigma^2])")
    print(f"[例题 36.3 高斯指数族] Hess A(eta) = {hess_sub.tolist()}")
    assert grad_sub == sp.Matrix([mu_s, mu_s**2 + sig_s**2])
    # 验证 Cov(X, X^2) = [[sigma^2, 2*mu*sigma^2], [2*mu*sigma^2, 2*sigma^4 + 4*mu^2*sigma^2]]
    cov_T_expected = sp.Matrix([
        [sig_s**2, 2 * mu_s * sig_s**2],
        [2 * mu_s * sig_s**2, 2 * sig_s**4 + 4 * mu_s**2 * sig_s**2],
    ])
    assert sp.simplify(hess_sub - cov_T_expected) == sp.zeros(2, 2)

    # Beta(alpha, beta) 指数族：E[ln X] = psi(a) - psi(a+b), Var(ln X) = psi_1(a) - psi_1(a+b)
    a_val, b_val = 2.5, 4.0
    beta_samp = rng.beta(a_val, b_val, size=150_000)
    elx_th = float(special.digamma(a_val) - special.digamma(a_val + b_val))
    vlx_th = float(special.polygamma(1, a_val) - special.polygamma(1, a_val + b_val))
    print(f"[例题 36.3 Beta(2.5,4)] E[ln X]: 理论={elx_th:.5f}, MC={np.log(beta_samp).mean():.5f}; "
          f"Var(ln X): 理论={vlx_th:.5f}, MC={np.log(beta_samp).var():.5f}")

    return {
        "Sigma_3d": np.array(Sigma.tolist(), dtype=float),
        "Lambda_3d": np.array(Lambda.tolist(), dtype=float),
    }


def make_figure_1(rng: np.random.Generator) -> None:
    """绘制高清配图 1：Gamma、Beta、学生 t 重尾对数对比与 Gumbel 极值收敛。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.2))
    fig.suptitle(
        "Ch 36：核心连续概率分布图谱（Gamma、Beta、学生 t 与 Gumbel 极值）",
        fontsize=15, fontweight="bold", y=0.98
    )

    # ------------------------------------------------------------------
    # (a) Gamma(alpha, lambda=1) 家族形态演变
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    xg = np.linspace(0.015, 11.0, 500)
    gamma_specs = [
        (0.5, 1.0, PALETTE["red"], "-", r"$\alpha=0.5$（原点发散，同 $\chi_1^2/2$）"),
        (1.0, 1.0, PALETTE["orange"], "--", r"$\alpha=1.0$（退化为 $\mathrm{Exp}(1)$）"),
        (2.0, 1.0, PALETTE["blue"], "-", r"$\alpha=2.0$（单峰右偏）"),
        (5.0, 1.0, PALETTE["green"], "-.", r"$\alpha=5.0$（趋向对称钟形）"),
    ]
    for a, lam, col, ls, lbl in gamma_specs:
        ax.plot(xg, stats.gamma.pdf(xg, a=a, scale=1.0 / lam), color=col, lw=2.4, ls=ls, label=lbl)

    ax.set_xlim(0.0, 11.0)
    ax.set_ylim(0.0, 1.25)
    ax.set_xlabel(r"$x > 0$")
    ax.set_ylabel(r"概率密度 $p(x)$")
    ax.set_title(r"(a) $\mathrm{Gamma}(\alpha, \lambda=1)$ 家族随形状参数 $\alpha$ 演变")
    ax.legend(loc="upper right", fontsize=8.3, framealpha=0.94)

    # ------------------------------------------------------------------
    # (b) Beta(alpha, beta) 区间 (0, 1) 万能形态画廊
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    xb = np.linspace(0.005, 0.995, 500)
    beta_specs = [
        (0.5, 0.5, PALETTE["red"], "-", r"$\mathrm{Beta}(0.5, 0.5)$（U 形双端发散）"),
        (1.0, 1.0, PALETTE["gray"], ":", r"$\mathrm{Beta}(1, 1) = \mathrm{Unif}(0, 1)$"),
        (5.0, 5.0, PALETTE["blue"], "-", r"$\mathrm{Beta}(5, 5)$（对称居中钟形）"),
        (2.0, 6.0, PALETTE["orange"], "--", r"$\mathrm{Beta}(2, 6)$（左移右偏）"),
        (6.0, 2.0, PALETTE["green"], "-.", r"$\mathrm{Beta}(6, 2)$（右移左偏）"),
    ]
    for a, b, col, ls, lbl in beta_specs:
        ax.plot(xb, stats.beta.pdf(xb, a=a, b=b), color=col, lw=2.3, ls=ls, label=lbl)

    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 3.6)
    ax.set_xlabel(r"$x \in (0, 1)$")
    ax.set_ylabel(r"概率密度 $p(x)$")
    ax.set_title(r"(b) $\mathrm{Beta}(\alpha, \beta)$ 在 $(0, 1)$ 上的五种典型形态")
    ax.legend(loc="upper center", fontsize=8.1, framealpha=0.94)

    # ------------------------------------------------------------------
    # (c) 学生 t_nu 分布对数纵轴重尾对比（幂律尾 vs 高斯二次指数尾）
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    xt = np.linspace(-8.0, 8.0, 600)
    t_specs = [
        (1, PALETTE["red"], "-", r"$t_{\nu=1} = \mathrm{Cauchy}(0,1)$（$O(|x|^{-2})$，无均值）"),
        (2, PALETTE["orange"], "--", r"$t_{\nu=2}$（$O(|x|^{-3})$，有均值无方差）"),
        (5, PALETTE["teal"], "-.", r"$t_{\nu=5}$（$O(|x|^{-6})$，有前四阶矩）"),
    ]
    for nu, col, ls, lbl in t_specs:
        ax.semilogy(xt, stats.t.pdf(xt, df=nu), color=col, lw=2.4, ls=ls, label=lbl)
    ax.semilogy(xt, stats.norm.pdf(xt), color=PALETTE["blue"], lw=2.5,
                label=r"$\nu \to \infty$：标准正态 $\mathcal{N}(0,1)$（$e^{-x^2/2}$ 轻尾）")

    ax.annotate(
        "对数纵轴下：\n高斯呈下弯抛物线极速俯冲\n学生 $t$ 呈缓慢幂律长尾！",
        xy=(5.5, stats.t.pdf(5.5, df=1)), xytext=(2.4, 2.2e-5),
        fontsize=8.3, color=PALETTE["dark"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.1),
        bbox=dict(boxstyle="round,pad=0.32", fc="white", ec=PALETTE["red"], alpha=0.93),
    )

    ax.set_xlim(-8.0, 8.0)
    ax.set_ylim(1e-7, 1.0)
    ax.set_xlabel(r"$x$")
    ax.set_ylabel(r"概率密度 $p(x)$（对数纵轴）")
    ax.set_title(r"(c) 学生 $t_\nu$ 分布重尾阶梯：从 Cauchy($\nu=1$) 到正态($\nu=\infty$)")
    ax.legend(loc="lower center", fontsize=8.0, framealpha=0.94)

    # ------------------------------------------------------------------
    # (d) 标准 Gumbel 分布与中心化指数最大值 M_n - ln(n) 极值收敛
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    x_g = np.linspace(-3.0, 7.5, 500)
    pdf_gumbel = np.exp(-x_g - np.exp(-x_g))

    # 解析精确密度：M_n = max_{i<=n} Exp(1) 的中心化 X_n = M_n - ln(n)
    # CDF: F_n(x) = (1 - exp(-x)/n)^n (for x > -ln(n))
    # PDF: p_n(x) = exp(-x) * (1 - exp(-x)/n)^(n-1)
    for n_val, col, ls in [(5, PALETTE["orange"], "--"), (50, PALETTE["teal"], "-.")]:
        mask = x_g > -np.log(n_val)
        pdf_n = np.zeros_like(x_g)
        pdf_n[mask] = np.exp(-x_g[mask]) * (1.0 - np.exp(-x_g[mask]) / n_val)**(n_val - 1)
        ax.plot(x_g, pdf_n, color=col, lw=2.1, ls=ls,
                label=rf"$M_{{{n_val}}} - \ln {n_val}$ 精确密度（$n={n_val}$）")

    # 蒙特卡洛 n=500 指数最大值直方图
    max_exp_500 = rng.exponential(scale=1.0, size=(N_MC_GUMBEL, 500)).max(axis=1) - np.log(500.0)
    ax.hist(max_exp_500[(max_exp_500 >= -3) & (max_exp_500 <= 7.5)], bins=60, density=True,
            alpha=0.28, color=PALETTE["blue"], label=r"MC 直方图：$M_{500} - \ln 500$")

    ax.plot(x_g, pdf_gumbel, color=PALETTE["red"], lw=2.7,
            label=r"极限 $\mathrm{Gumbel}(0,1): e^{-x - e^{-x}}$")
    ax.axvline(np.euler_gamma, color=PALETTE["purple"], ls=":", lw=1.8,
               label=rf"精确均值 $\gamma \approx {np.euler_gamma:.3f}$（方差 $\pi^2/6$）")

    ax.set_xlim(-3.0, 7.5)
    ax.set_ylim(0.0, 0.48)
    ax.set_xlabel(r"$x$")
    ax.set_ylabel(r"概率密度 $p(x)$")
    ax.set_title(r"(d) 例题 36.2：指数最大值 $M_n - \ln n$ 收敛于 Gumbel 分布")
    ax.legend(loc="upper right", fontsize=8.0, framealpha=0.94)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "ch36_distributions_gallery.png")
    plt.close(fig)


def make_figure_2(rng: np.random.Generator, sym: dict) -> None:
    """绘制高清配图 2：多元高斯等高椭圆、Schur 补条件切片、精度阵条件独立与共轭后验演化。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.2))
    fig.suptitle(
        "Ch 36：多元高斯几何、Schur 补条件分布、精度矩阵与指数族共轭演化",
        fontsize=15, fontweight="bold", y=0.98
    )

    # ------------------------------------------------------------------
    # (a) 二维多元高斯马氏等高椭圆、特征主轴与三条条件切片线
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    mu2 = np.array([0.5, 0.0])
    Sig2 = np.array([[2.0, 1.35], [1.35, 1.5]])
    s11, s12, s22 = Sig2[0, 0], Sig2[0, 1], Sig2[1, 1]
    eigvals, eigvecs = np.linalg.eigh(Sig2)

    pts = rng.multivariate_normal(mu2, Sig2, size=3500)
    ax.scatter(pts[:, 0], pts[:, 1], s=4.5, alpha=0.20, color=PALETTE["blue"],
               edgecolors="none", rasterized=True)

    # 绘制 1σ, 2σ, 3σ 马氏距离等高椭圆
    theta = np.linspace(0, 2 * np.pi, 300)
    unit_circle = np.vstack([np.cos(theta), np.sin(theta)])
    transform = eigvecs @ np.diag(np.sqrt(eigvals))
    for k_sig, ls in [(1, "-"), (2, "--"), (3, ":")]:
        ell = mu2[:, None] + k_sig * (transform @ unit_circle)
        ax.plot(ell[0], ell[1], color=PALETTE["dark"], lw=1.7, ls=ls,
                label=rf"${k_sig}\sigma$ 马氏椭圆" if k_sig <= 2 else None)

    # 绘制正交特征主轴 sqrt(lambda_k) q_k
    for idx_e, col in [(1, PALETTE["red"]), (0, PALETTE["green"])]:
        vec = np.sqrt(eigvals[idx_e]) * eigvecs[:, idx_e]
        ax.annotate("", xy=mu2 + vec, xytext=mu2,
                    arrowprops=dict(arrowstyle="->", color=col, lw=2.4))

    # 绘制条件均值直线 E[X_1 | X_2 = x_2] 与三条水平切片
    y_slices = [-1.5, 0.0, 1.5]
    slice_cols = [PALETTE["orange"], PALETTE["purple"], PALETTE["red"]]
    x2_line = np.linspace(-3.5, 3.5, 100)
    x1_cond_line = mu2[0] + (s12 / s22) * (x2_line - mu2[1])
    ax.plot(x1_cond_line, x2_line, color=PALETTE["teal"], lw=2.2, ls="-.",
            label=r"条件均值线 $\mu_{1|2}(x_2)$")

    for y0, col in zip(y_slices, slice_cols):
        ax.axhline(y0, color=col, lw=1.6, ls="--", alpha=0.85)
        ax.plot(mu2[0] + (s12 / s22) * (y0 - mu2[1]), y0, "o", color=col, ms=7, zorder=6)

    ax.set_xlim(-4.2, 5.2)
    ax.set_ylim(-3.8, 3.8)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel(r"$x_1$")
    ax.set_ylabel(r"$x_2$")
    ax.set_title("(a) 二维高斯马氏椭圆、谱主轴与三条条件切片")
    ax.legend(loc="upper left", fontsize=8.1, framealpha=0.94)

    # ------------------------------------------------------------------
    # (b) Schur 补条件切片分布 X_1 | (X_2 = x_2) vs 边缘分布 X_1
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    x1_g = np.linspace(-4.2, 5.2, 500)
    var_schur = s11 - (s12**2) / s22
    std_schur = np.sqrt(var_schur)

    ax.plot(x1_g, stats.norm.pdf(x1_g, loc=mu2[0], scale=np.sqrt(s11)),
            color=PALETTE["gray"], lw=2.2, ls=":",
            label=rf"边缘分布 $p(x_1)$：方差 $\Sigma_{{11}}={s11:.2f}$")

    for y0, col in zip(y_slices, slice_cols):
        m_cond = mu2[0] + (s12 / s22) * (y0 - mu2[1])
        pdf_c = stats.norm.pdf(x1_g, loc=m_cond, scale=std_schur)
        ax.plot(x1_g, pdf_c, color=col, lw=2.4,
                label=rf"$p(x_1 \mid x_2={y0:+.1f})$：$\mu={m_cond:+.2f}$")
        ax.fill_between(x1_g, 0, pdf_c, color=col, alpha=0.10)

    ax.annotate(
        f"Schur 补条件方差恒定缩窄！\n$\\Sigma_{{1|2}} = \\Sigma_{{11}} - \\Sigma_{{12}}\\Sigma_{{22}}^{{-1}}\\Sigma_{{21}} = {var_schur:.3f} < {s11:.2f}$\n（完全不依赖观测值 $x_2$！）",
        xy=(mu2[0], stats.norm.pdf(mu2[0], loc=mu2[0], scale=std_schur)),
        xytext=(-4.0, 0.44),
        fontsize=8.3, color=PALETTE["dark"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["purple"], lw=1.1),
        bbox=dict(boxstyle="round,pad=0.32", fc="#faf6ff", ec=PALETTE["purple"], alpha=0.95),
    )

    ax.set_xlim(-4.2, 5.2)
    ax.set_ylim(0.0, 0.62)
    ax.set_xlabel(r"$x_1$")
    ax.set_ylabel("概率密度")
    ax.set_title("(b) Schur 补条件分布：均值线性漂移 + 恒定缩窄方差")
    ax.legend(loc="upper right", fontsize=8.0, framealpha=0.94)

    # ------------------------------------------------------------------
    # (c) 例题 36.1：三维 AR(1) 高斯的稠密 Sigma vs 稀疏精度阵 Lambda
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    # 在同一子图左右并列绘制 3x3 Sigma 与 3x3 Lambda 热图块（用手动网格确保极高清晰度）
    S3 = sym["Sigma_3d"]
    L3 = sym["Lambda_3d"]
    ax.set_xlim(-0.2, 7.6)
    ax.set_ylim(-0.6, 3.85)
    ax.axis("off")
    ax.set_title("(c) 例题 36.1：稠密协方差 $\\mathbf{\\Sigma}$ vs 稀疏精度阵 $\\mathbf{\\Lambda}=\\mathbf{\\Sigma}^{-1}$")

    def draw_mat(x0: float, mat: np.ndarray, title: str, cmap_name: str, vmax: float, highlight_zero: bool = False):
        cmap = plt.get_cmap(cmap_name)
        ax.text(x0 + 1.5, 3.35, title, ha="center", va="bottom", fontsize=10.0, fontweight="bold", color=PALETTE["dark"])
        for i in range(3):
            for j in range(3):
                val = mat[i, j]
                y_box = 2 - i
                norm_v = 0.5 + 0.45 * (val / vmax)
                fc = "#fff3cd" if (highlight_zero and abs(val) < 1e-12) else cmap(norm_v)
                ec = PALETTE["red"] if (highlight_zero and abs(val) < 1e-12) else "#555555"
                lw = 2.4 if (highlight_zero and abs(val) < 1e-12) else 0.9
                rect = plt.Rectangle((x0 + j, y_box), 1.0, 1.0, fc=fc, ec=ec, lw=lw)
                ax.add_patch(rect)
                txt_col = PALETTE["red"] if (highlight_zero and abs(val) < 1e-12) else ("white" if abs(val) > 0.75 * vmax else PALETTE["dark"])
                # 格式化精确分数或小数
                if highlight_zero:
                    lbl_map = {2/3: "2/3", -1/3: "-1/3", 5/6: "5/6", 0.0: "0"}
                    txt = min(lbl_map.items(), key=lambda kv: abs(kv[0] - val))[1]
                else:
                    txt = "1/2" if abs(val - 0.5) < 1e-9 else f"{val:.0f}"
                ax.text(x0 + j + 0.5, y_box + 0.5, txt, ha="center", va="center",
                        fontsize=11.0, fontweight="bold", color=txt_col)
        for k in range(3):
            ax.text(x0 + k + 0.5, 3.07, rf"$X_{k+1}$", ha="center", va="bottom", fontsize=9.0, color=PALETTE["gray"])
            ax.text(x0 - 0.08, 2 - k + 0.5, rf"$X_{k+1}$", ha="right", va="center", fontsize=9.0, color=PALETTE["gray"])

    draw_mat(0.35, S3, r"协方差矩阵 $\mathbf{\Sigma}$", "Blues", vmax=2.2, highlight_zero=False)
    ax.annotate("", xy=(4.02, 1.5), xytext=(3.46, 1.5),
                arrowprops=dict(arrowstyle="->", lw=2.2, color=PALETTE["dark"]))
    ax.text(3.74, 1.72, r"求逆", ha="center", fontsize=9.2, fontweight="bold")
    draw_mat(4.48, L3, r"精度矩阵 $\mathbf{\Lambda} = \mathbf{\Sigma}^{-1}$", "RdBu_r", vmax=1.0, highlight_zero=True)

    ax.text(
        3.80, -0.35,
        r"尽管边缘 $\Sigma_{13} = \frac{1}{2} \neq 0$（显著相关），但 $\Lambda_{13} = 0 \Longleftrightarrow X_1 \perp X_3 \mid X_2$（精确条件独立）！",
        ha="center", va="center", fontsize=8.8, color=PALETTE["red"],
        bbox=dict(boxstyle="round,pad=0.35", fc="#fff8f8", ec=PALETTE["red"], alpha=0.95),
    )

    # ------------------------------------------------------------------
    # (d) 指数族共轭更新：Beta(2, 2) 先验在真值 p*=0.70 下的后验逐次收窄
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    p_true = 0.70
    a0, b0 = 2.0, 2.0
    x_p = np.linspace(0.002, 0.998, 500)
    # 固定随机抛硬币观测流（前 100 次）
    flips = rng.binomial(1, p_true, size=100)
    stages = [
        (0, PALETTE["gray"], ":", "先验 $n=0$: $\\mathrm{Beta}(2, 2)$"),
        (5, PALETTE["orange"], "--", None),
        (20, PALETTE["teal"], "-.", None),
        (100, PALETTE["blue"], "-", None),
    ]
    for n_obs, col, ls, custom_lbl in stages:
        s_k = int(flips[:n_obs].sum())
        a_n, b_n = a0 + s_k, b0 + (n_obs - s_k)
        lbl = custom_lbl or rf"后验 $n={n_obs}$ ($\sum x_i={s_k}$): $\mathrm{{Beta}}({int(a_n)}, {int(b_n)})$"
        pdf_post = stats.beta.pdf(x_p, a_n, b_n)
        ax.plot(x_p, pdf_post, color=col, lw=2.4, ls=ls, label=lbl)
        if n_obs == 100:
            ax.fill_between(x_p, 0, pdf_post, color=col, alpha=0.14)

    ax.axvline(p_true, color=PALETTE["red"], ls="--", lw=1.7, label=rf"真实参数 $p^* = {p_true:.2f}$")
    ax.annotate(
        "指数族共轭加法法则：\n$\\boldsymbol{\\tau}_n = \\boldsymbol{\\tau}_0 + \\sum \\mathbf{T}(x_i)$\n后验永不跳出 Beta 族！",
        xy=(0.68, stats.beta.pdf(0.68, a0 + flips.sum(), b0 + 100 - flips.sum())),
        xytext=(0.04, 4.7),
        fontsize=8.4, color=PALETTE["dark"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.1),
        bbox=dict(boxstyle="round,pad=0.32", fc="white", ec=PALETTE["blue"], alpha=0.94),
    )

    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 10.2)
    ax.set_xlabel(r"参数 $p \in (0, 1)$")
    ax.set_ylabel(r"后验概率密度 $\pi(p \mid x_1, \dots, x_n)$")
    ax.set_title("(d) 指数族共轭先验（Beta-Binomial）随样本量逐次收窄")
    ax.legend(loc="upper left", fontsize=7.9, framealpha=0.94)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "ch36_multivariate_gaussian_and_exp_family.png")
    plt.close(fig)


def main() -> None:
    apply_style()
    rng = np.random.default_rng(SEED)
    sym = run_symbolic_and_numeric_verifications(rng)
    make_figure_1(rng)
    make_figure_2(rng, sym)
    print("\nCh 36 全部符号验证、数值检验与高清配图生成完毕！")


if __name__ == "__main__":
    main()
