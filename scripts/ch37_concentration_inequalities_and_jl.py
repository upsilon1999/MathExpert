"""
Ch 37 — 概率不等式与测度集中理论：可视化与符号/数值验证脚本

内容涵盖：
1. SymPy 符号验证与精确数值计算：
   - Bernstein 关键级数界 2/k! <= 1/3^(k-2) (k >= 2) 与最优参数 lambda* = t / (v + M*t/3) 验证
   - 亚指数 chi_1^2 - 1 的 MGF 上界检验 & 精确 chi_k^2 Chernoff 上/下尾最优参数验证
   - 例题 37.1：对称 (p=0.5) 与稀疏 (p=0.02) 二项分布下 Markov / Chebyshev / Hoeffding / Bernstein / 精确尾概率数值对比
   - 例题 37.2：McDiarmid 空箱问题 (m=100 球, n=100 箱) 理论均值与蒙特卡洛验算
2. 高清配图 1 (assets/ch37_tail_bounds_comparison.png)：
   - (a) Binomial(100, 0.5) 五大尾界对数尺度对比
   - (b) Binomial(500, 0.02) 稀疏小方差下 Bernstein 碾压 Hoeffding 对比
   - (c) 亚指数 chi_k^2/k - 1 (k=20) 双态相变（小偏差高斯二次段 vs 大偏差指数线性段）
   - (d) McDiarmid 空箱数分布直方图与尾概率指数包络
3. 高清配图 2 (assets/ch37_jl_lemma_and_matrix_concentration.png)：
   - (a) JL 随机投影 (d=2000, N=150 点) 在 k=50, 200, 600 维下的成对距离平方比直方图
   - (b) JL 最大相对失真随 k 衰减：d=500 vs d=5000 两条曲线重合（印证与环境维度 d 无关！）
   - (c) JL 单对 chi_k^2/k 失真尾概率 vs 定理 37.7 精确 Chernoff 理论界
   - (d) 矩阵集中初探：20x20 随机对称矩阵均值谱范数收敛与 Matrix Bernstein 理论界
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy import stats
import sympy as sp

from plot_style import apply_style, save_fig, PALETTE

# ==============================================================================
# 可调全局参数（集中置顶，便于读者修改探索）
# ==============================================================================
SEED = 2027
N_MC_BALLS = 80_000         # 例题 37.2 空箱问题蒙特卡洛次数
N_JL_POINTS = 150           # JL 保距实验点数 N（共 11,175 对距离）
D_JL_SMALL = 500            # 对比环境维度 1
D_JL_LARGE = 5000           # 对比环境维度 2
MAT_DIM = 20                # Matrix Bernstein 矩阵维数 d


def run_symbolic_and_numeric_verifications(rng: np.random.Generator) -> None:
    """用 SymPy 和 SciPy 精确校验 Bernstein、Chernoff-chi2 与三大例题数据。"""
    print("=" * 72)
    print("1. SymPy 符号验证与数值校验（例题 37.1 ~ 37.3）")
    print("=" * 72)

    # --- 1) SymPy 验证 Bernstein 指数界最优 lambda* ---
    lam, t_s, v_s, M_s = sp.symbols("lambda t v M", positive=True)
    # 最小化 f(lam) = (v/2)*lam^2 / (1 - M*lam/3) - lam*t
    # 直接在简化上界：取 lam = t / (v + M*t/3) 代入检查精确值
    f_bern = (v_s / 2) * lam**2 / (1 - M_s * lam / 3) - lam * t_s
    lam_star = t_s / (v_s + M_s * t_s / 3)
    val_star = sp.simplify(f_bern.subs(lam, lam_star))
    print(f"[Bernstein 代入验证] f(t/(v + Mt/3)) = {val_star}")
    assert sp.simplify(val_star + t_s**2 / (2 * (v_s + M_s * t_s / 3))) == 0

    # --- 2) SymPy 验证 JL 中精确 chi_k^2 上尾与下尾 Chernoff 最优点 ---
    eps = sp.symbols("epsilon", positive=True)
    # 上尾：psi_+(lam) = -lam*(1+eps) - (1/2)*ln(1 - 2*lam)
    psi_up = -lam * (1 + eps) - sp.Rational(1, 2) * sp.log(1 - 2 * lam)
    lam_up = sp.solve(sp.diff(psi_up, lam), lam)[0]
    val_up = sp.simplify(psi_up.subs(lam, lam_up))
    # 下尾：psi_-(lam) = lam*(1-eps) - (1/2)*ln(1 + 2*lam) (对应 P(-chi^2 >= -(1-eps)k))
    psi_lo = lam * (1 - eps) - sp.Rational(1, 2) * sp.log(1 + 2 * lam)
    lam_lo = sp.solve(sp.diff(psi_lo, lam), lam)[0]
    val_lo = sp.simplify(psi_lo.subs(lam, lam_lo))
    print(f"[JL chi2 上尾] lam* = {lam_up}, 最优指数 = {val_up}")
    print(f"[JL chi2 下尾] lam* = {lam_lo}, 最优指数 = {val_lo}")
    u_pos = sp.symbols("u", positive=True)  # 令 u = 1 - epsilon > 0
    assert sp.simplify(val_up - sp.Rational(1, 2) * (sp.log(1 + eps) - eps)) == 0
    assert sp.simplify((val_lo - sp.Rational(1, 2) * (sp.log(1 - eps) + eps)).subs(eps, 1 - u_pos)) == 0

    # --- 3) 例题 37.1 精确数值对比表 ---
    print("\n[例题 37.1] Binomial(n, p) 单边上尾 P(X_bar - p >= t) 对比:")
    for n, p, t_val in [(100, 0.5, 0.15), (500, 0.02, 0.04)]:
        exact_p = float(stats.binom.sf(int(np.ceil(n * (p + t_val))) - 1, n, p))
        markov_p = p / (p + t_val)
        cheb_p = (p * (1 - p)) / (n * t_val**2)
        hoeff_p = float(np.exp(-2 * n * t_val**2))
        # Bernstein: X_i - p in [-p, 1-p], M = max(p, 1-p), v = n*p*(1-p), sum偏差 = n*t
        M_b = max(p, 1.0 - p)
        v_b = n * p * (1.0 - p)
        bern_p = float(np.exp(-(n * t_val)**2 / (2.0 * (v_b + M_b * (n * t_val) / 3.0))))
        print(f"  n={n}, p={p}, t={t_val}: Exact={exact_p:.3e} | Bernstein={bern_p:.3e} | "
              f"Hoeffding={hoeff_p:.3e} | Chebyshev={cheb_p:.3e} | Markov={markov_p:.3e}")

    # --- 4) 例题 37.2 McDiarmid 空箱数校验 ---
    m_balls, n_bins = 100, 100
    exact_mean_empty = n_bins * (1.0 - 1.0 / n_bins)**m_balls
    throws = rng.integers(0, n_bins, size=(N_MC_BALLS, m_balls))
    # 高效统计每次实验的空箱数
    empty_counts = np.empty(N_MC_BALLS, dtype=int)
    for i in range(N_MC_BALLS):
        empty_counts[i] = n_bins - len(np.unique(throws[i]))
    print(f"\n[例题 37.2 空箱问题] m={m_balls}, n={n_bins}: 精确均值={exact_mean_empty:.4f}, MC均值={empty_counts.mean():.4f}")
    for t_e in [5, 10, 15]:
        p_emp = float(np.mean(np.abs(empty_counts - exact_mean_empty) >= t_e))
        p_mcd = float(2.0 * np.exp(-2.0 * t_e**2 / m_balls))
        print(f"  t={t_e:2d}: P(|Z-E[Z]| >= {t_e}) MC={p_emp:.5f} <= McDiarmid={p_mcd:.5f}")


def make_figure_1(rng: np.random.Generator) -> None:
    """绘制高清配图 1：五大尾界对比（对称/稀疏）、亚指数双态相变与 McDiarmid 空箱集中。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.2))
    fig.suptitle(
        "Ch 37：概率尾界大比拼、亚指数双态相变与 McDiarmid 非线性集中",
        fontsize=15, fontweight="bold", y=0.98
    )

    # ------------------------------------------------------------------
    # (a) 对称二项分布 n=100, p=0.5 单边上尾对比（对数纵轴）
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    n1, p1 = 100, 0.5
    t1 = np.linspace(0.03, 0.32, 200)
    k_thresh1 = np.ceil(n1 * (p1 + t1)).astype(int)
    p_exact1 = stats.binom.sf(k_thresh1 - 1, n1, p1)
    p_markov1 = p1 / (p1 + t1)
    p_cheb1 = np.minimum(1.0, (p1 * (1 - p1)) / (n1 * t1**2))
    p_hoeff1 = np.exp(-2.0 * n1 * t1**2)
    M1, v1 = 0.5, n1 * 0.25
    p_bern1 = np.exp(-(n1 * t1)**2 / (2.0 * (v1 + M1 * n1 * t1 / 3.0)))

    ax.semilogy(t1, p_markov1, color=PALETTE["gray"], lw=2.0, ls=":", label=r"Markov 界 $\frac{p}{p+t}$")
    ax.semilogy(t1, p_cheb1, color=PALETTE["purple"], lw=2.1, ls="-.", label=r"Chebyshev 界 $\frac{p(1-p)}{nt^2}$")
    ax.semilogy(t1, p_bern1, color=PALETTE["orange"], lw=2.3, ls="--", label="Bernstein 界")
    ax.semilogy(t1, p_hoeff1, color=PALETTE["blue"], lw=2.4, label=r"Hoeffding 界 $e^{-2nt^2}$")
    ax.semilogy(t1, p_exact1, color=PALETTE["red"], lw=2.5, label=r"精确尾概率 $P(\bar{X}_n - 0.5 \geq t)$")

    ax.set_xlim(0.03, 0.32)
    ax.set_ylim(1e-11, 1.8)
    ax.set_xlabel(r"偏差阈值 $t$")
    ax.set_ylabel(r"上尾概率（对数纵轴）")
    ax.set_title(r"(a) 例题 37.1：对称 $\mathrm{Binomial}(100, 0.5)$ 五大尾界对比")
    ax.legend(loc="lower left", fontsize=8.0, framealpha=0.94)

    # ------------------------------------------------------------------
    # (b) 稀疏小方差二项分布 n=500, p=0.02：Bernstein 碾压 Hoeffding！
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    n2, p2 = 500, 0.02
    t2 = np.linspace(0.005, 0.065, 220)
    k_thresh2 = np.ceil(n2 * (p2 + t2)).astype(int)
    p_exact2 = stats.binom.sf(k_thresh2 - 1, n2, p2)
    p_cheb2 = np.minimum(1.0, (p2 * (1 - p2)) / (n2 * t2**2))
    p_hoeff2 = np.exp(-2.0 * n2 * t2**2)
    M2, v2 = 1.0 - p2, n2 * p2 * (1.0 - p2)
    p_bern2 = np.exp(-(n2 * t2)**2 / (2.0 * (v2 + M2 * n2 * t2 / 3.0)))

    ax.semilogy(t2, p_hoeff2, color=PALETTE["blue"], lw=2.3, ls="--",
                label=r"Hoeffding 界 $e^{-2nt^2}$（无视微小方差！）")
    ax.semilogy(t2, p_cheb2, color=PALETTE["purple"], lw=2.0, ls="-.",
                label=r"Chebyshev 界（小 $t$ 反而比 Hoeffding 紧！）")
    ax.semilogy(t2, p_bern2, color=PALETTE["green"], lw=2.6,
                label="Bernstein 界（方差感知，紧贴真尾！）")
    ax.semilogy(t2, p_exact2, color=PALETTE["red"], lw=2.4,
                label=r"精确尾概率 $P(\bar{X}_n - 0.02 \geq t)$")

    p_h_04 = float(np.exp(-2.0 * n2 * 0.04**2))
    p_b_04 = float(np.exp(-(n2 * 0.04)**2 / (2.0 * (v2 + M2 * n2 * 0.04 / 3.0))))
    ax.annotate(
        f"$t=0.04$ 处：\nHoeffding = {p_h_04:.2e}\nBernstein = {p_b_04:.2e}\n差距超 $4\\times 10^4$ 倍！",
        xy=(0.04, p_b_04), xytext=(0.013, 2e-10),
        fontsize=8.3, color=PALETTE["green"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=1.2),
        bbox=dict(boxstyle="round,pad=0.32", fc="#f4fbf4", ec=PALETTE["green"], alpha=0.95),
    )

    ax.set_xlim(0.005, 0.065)
    ax.set_ylim(1e-12, 1.8)
    ax.set_xlabel(r"偏差阈值 $t$")
    ax.set_ylabel(r"上尾概率（对数纵轴）")
    ax.set_title(r"(b) 稀疏小方差 $\mathrm{Binomial}(500, 0.02)$：Bernstein 碾压 Hoeffding")
    ax.legend(loc="upper right", fontsize=7.9, framealpha=0.94)

    # ------------------------------------------------------------------
    # (c) 亚指数双态相变：chi_k^2 / k - 1 (k=20)
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    k_chi = 20
    t_chi = np.linspace(0.05, 2.5, 250)
    p_chi_exact = stats.chi2.sf(k_chi * (1.0 + t_chi), df=k_chi)
    # 精确 Chernoff 上尾：exp(-(k/2)*(t - ln(1+t)))
    p_chi_chernoff = np.exp(-0.5 * k_chi * (t_chi - np.log(1.0 + t_chi)))
    # 亚指数 SE(nu^2=4/k, alpha=4/k) 双态界：exp(-k*min(t^2, t)/8)
    # 分界点 t = nu^2 / alpha = 1.0！
    p_chi_se = np.exp(-k_chi * np.minimum(t_chi**2, t_chi) / 8.0)
    p_chi_gauss_only = np.exp(-k_chi * t_chi**2 / 8.0)

    ax.semilogy(t_chi, p_chi_se, color=PALETTE["orange"], lw=2.6,
                label=r"亚指数双态界 $\exp\!\left(-\frac{k}{8}\min(t^2, t)\right)$")
    ax.semilogy(t_chi, p_chi_chernoff, color=PALETTE["blue"], lw=2.3, ls="--",
                label=r"精确 Chernoff 界 $\exp\!\left(-\frac{k}{2}(t-\ln(1+t))\right)$")
    ax.semilogy(t_chi, p_chi_exact, color=PALETTE["red"], lw=2.5,
                label=r"精确上尾 $P(\frac{1}{k}\chi_k^2 - 1 \geq t)$")
    ax.semilogy(t_chi, p_chi_gauss_only, color=PALETTE["gray"], lw=1.6, ls=":",
                label=r"若误套纯高斯尾 $e^{-kt^2/8}$（大 $t$ 失效越界！）")
    ax.axvline(1.0, color=PALETTE["purple"], ls="--", lw=1.6)

    ax.text(0.47, 1.8e-4, "小偏差区 $t \\leq 1$\n高斯二次衰减\n$e^{-kt^2/8}$",
            ha="center", fontsize=8.3, color=PALETTE["purple"],
            bbox=dict(boxstyle="round,pad=0.28", fc="white", ec=PALETTE["purple"], alpha=0.92))
    ax.text(1.85, 5e-2, "大偏差区 $t > 1$\n相变为线性指数衰减\n$e^{-kt/8}$",
            ha="center", fontsize=8.3, color=PALETTE["orange"],
            bbox=dict(boxstyle="round,pad=0.28", fc="white", ec=PALETTE["orange"], alpha=0.92))

    ax.set_xlim(0.05, 2.5)
    ax.set_ylim(1e-8, 1.5)
    ax.set_xlabel(r"偏差 $t$（$k=20$，相变临界点 $t = \nu^2/\alpha = 1$）")
    ax.set_ylabel(r"上尾概率（对数纵轴）")
    ax.set_title(r"(c) 亚指数分布的双态相变：$\frac{1}{k}\chi_k^2 - 1$ 尾界剖析")
    ax.legend(loc="lower left", fontsize=7.8, framealpha=0.94)

    # ------------------------------------------------------------------
    # (d) 例题 37.2：McDiarmid 非线性集中——100 球扔进 100 箱空箱数分布
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    m_b, n_b = 100, 100
    mu_empty = n_b * (1.0 - 1.0 / n_b)**m_b
    throws = rng.integers(0, n_b, size=(N_MC_BALLS, m_b))
    empty_c = np.array([n_b - len(np.unique(row)) for row in throws])

    t_grid = np.arange(1, 16)
    p_emp_e = np.array([np.mean(np.abs(empty_c - mu_empty) >= tt) for tt in t_grid])
    p_mcd_e = np.minimum(1.0, 2.0 * np.exp(-2.0 * t_grid**2 / m_b))
    # 顺手画出理论准确方差下 Chebyshev 界对比（空箱方差 exact = n(1-1/n)^m + n(n-1)(1-2/n)^m - mu^2）
    var_empty = (n_b * (1 - 1/n_b)**m_b + n_b * (n_b - 1) * (1 - 2/n_b)**m_b - mu_empty**2)
    p_cheb_e = np.minimum(1.0, var_empty / t_grid**2)

    ax.semilogy(t_grid, p_cheb_e, color=PALETTE["purple"], lw=2.0, ls="-.",
                label=rf"精确方差 Chebyshev 界（$\mathrm{{Var}} \approx {var_empty:.2f}$）")
    ax.semilogy(t_grid, p_mcd_e, color=PALETTE["blue"], lw=2.5,
                label=r"McDiarmid 有界差分界 $2e^{-2t^2/m}$（仅需 $c_i=1$！）")
    valid = p_emp_e > 0
    ax.semilogy(t_grid[valid], p_emp_e[valid], "o-", color=PALETTE["red"], lw=2.2, ms=5.5,
                label=f"蒙特卡洛实测 $P(|Z - {mu_empty:.2f}| \\geq t)$（$N=80\\mathrm{{k}}$）")

    ax.text(
        1.5, 5e-5,
        f"强相关非线性函数 $Z$：\n无需算协方差，只看改扔 1 球\n空箱数变动 $|\\Delta Z| \\leq 1$\n即刻秒得指数集中界！",
        fontsize=8.3,
        bbox=dict(boxstyle="round,pad=0.32", fc="#f4f8ff", ec=PALETTE["blue"], alpha=0.94),
    )

    ax.set_xlim(1, 15)
    ax.set_ylim(1e-5, 1.8)
    ax.set_xlabel(r"偏离均值幅度 $t$（空箱数）")
    ax.set_ylabel(r"双边尾概率（对数纵轴）")
    ax.set_title(r"(d) 例题 37.2：McDiarmid 空箱集中（$m=100$ 球, $n=100$ 箱）")
    ax.legend(loc="upper right", fontsize=7.9, framealpha=0.94)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "ch37_tail_bounds_comparison.png")
    plt.close(fig)


def make_figure_2(rng: np.random.Generator) -> None:
    """绘制高清配图 2：JL 随机投影保距实景、维度无关性、chi2 失真界与 Matrix Bernstein 初探。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.2))
    fig.suptitle(
        "Ch 37：Johnson-Lindenstrauss 随机投影保距奇迹与矩阵集中初探",
        fontsize=15, fontweight="bold", y=0.98
    )

    # ------------------------------------------------------------------
    # (a) JL 保距直方图：d=2000 维的 N=150 点投影到 k=50, 200, 600 维
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    X_hi = rng.standard_normal((N_JL_POINTS, 2000))
    # 计算全部 N(N-1)/2 对原始距离平方
    diff_sq_orig = np.sum((X_hi[:, None, :] - X_hi[None, :, :])**2, axis=-1)
    iu = np.triu_indices(N_JL_POINTS, k=1)
    d2_orig = diff_sq_orig[iu]

    for k_proj, col in [(50, PALETTE["red"]), (200, PALETTE["orange"]), (600, PALETTE["blue"])]:
        G = rng.standard_normal((2000, k_proj)) / np.sqrt(k_proj)
        X_proj = X_hi @ G
        d2_proj = np.sum((X_proj[:, None, :] - X_proj[None, :, :])**2, axis=-1)[iu]
        ratios = d2_proj / d2_orig
        max_distort = float(np.max(np.abs(ratios - 1.0)))
        print(f"[JL 实验 d=2000, N={N_JL_POINTS}] k={k_proj:3d}: 最大相对失真 = {max_distort:.4f}")
        ax.hist(ratios, bins=55, density=True, alpha=0.35, color=col,
                label=rf"$k={k_proj}$（最大失真 $\varepsilon_{{\max}}={max_distort:.2f}$）")
        # 叠加理论 chi_k^2 / k 密度
        rg = np.linspace(0.35, 1.75, 300)
        ax.plot(rg, k_proj * stats.chi2.pdf(k_proj * rg, df=k_proj), color=col, lw=2.0)

    ax.axvline(1.0, color=PALETTE["dark"], ls="--", lw=1.5, label="完美保距比 $= 1$")
    ax.set_xlim(0.35, 1.75)
    ax.set_ylim(0.0, 8.2)
    ax.set_xlabel(r"投影后距离平方比 $\|\mathbf{f}(\mathbf{x}_i)-\mathbf{f}(\mathbf{x}_j)\|_2^2 \;/\; \|\mathbf{x}_i-\mathbf{x}_j\|_2^2$")
    ax.set_ylabel("概率密度")
    ax.set_title(rf"(a) JL 随机投影（$d=2000,\; N={N_JL_POINTS}$ 点，共 {len(d2_orig):,} 对距离）")
    ax.legend(loc="upper right", fontsize=8.0, framealpha=0.94)

    # ------------------------------------------------------------------
    # (b) JL 最大失真随 k 衰减：d=500 vs d=5000 完全重合（与 d 无关！）
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    ks_sweep = np.array([30, 60, 120, 250, 500, 1000, 2000])
    n_pts_b = 100
    iu_b = np.triu_indices(n_pts_b, k=1)

    for d_env, col, marker, ls in [(D_JL_SMALL, PALETTE["blue"], "o", "-"),
                                   (D_JL_LARGE, PALETTE["red"], "s", "--")]:
        X_env = rng.standard_normal((n_pts_b, d_env))
        d2_o = np.sum((X_env[:, None, :] - X_env[None, :, :])**2, axis=-1)[iu_b]
        max_errs = []
        for kp in ks_sweep:
            # 重复 5 次取平均最大失真以平滑曲线
            e_runs = []
            for _ in range(5):
                Gp = rng.standard_normal((d_env, kp)) / np.sqrt(kp)
                Xp = X_env @ Gp
                d2_p = np.sum((Xp[:, None, :] - Xp[None, :, :])**2, axis=-1)[iu_b]
                e_runs.append(float(np.max(np.abs(d2_p / d2_o - 1.0))))
            max_errs.append(np.mean(e_runs))
        ax.loglog(ks_sweep, max_errs, marker=marker, color=col, lw=2.3, ls=ls, ms=6,
                  label=rf"原始维度 $d={d_env}$（$N={n_pts_b}$ 点）")

    # 参考斜率 O(sqrt(ln(N)/k))
    ref_curve = np.sqrt(8.0 * np.log(n_pts_b) / ks_sweep)
    ax.loglog(ks_sweep, ref_curve, color=PALETTE["dark"], lw=1.8, ls=":",
              label=r"理论标度参考 $\sqrt{8\ln N / k}$")

    ax.text(
        33, 0.135,
        "核心奇迹：\n$d=500$ 与 $d=5000$ 曲线严丝合缝重合！\n保距维度 $k=O(\\varepsilon^{-2}\\ln N)$\n完全不依赖原始环境维度 $d$！",
        fontsize=8.3,
        bbox=dict(boxstyle="round,pad=0.35", fc="#fffaf0", ec=PALETTE["orange"], alpha=0.95),
    )

    ax.set_ylim(0.11, 1.45)
    ax.set_xlabel(r"投影目标维度 $k$（对数坐标）")
    ax.set_ylabel(r"全点对最大相对失真 $\varepsilon_{\max}$")
    ax.set_title(r"(b) JL 维度无关性实证：$d=500$ vs $d=5000$ 曲线重合")
    ax.legend(loc="upper right", fontsize=8.1, framealpha=0.94)

    # ------------------------------------------------------------------
    # (c) JL 单对 chi_k^2/k 失真尾概率 vs 定理 37.7 精确 Chernoff 理论界
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    k_single = 100
    eps_g = np.linspace(0.05, 0.48, 200)
    # 精确双边失真概率：P(chi_k^2/k >= 1+eps) + P(chi_k^2/k <= 1-eps)
    p_jl_exact = stats.chi2.sf(k_single * (1 + eps_g), df=k_single) + stats.chi2.cdf(k_single * (1 - eps_g), df=k_single)
    # 定理 37.7 精确 Chernoff 界：2 * exp(-k*(eps^2 - eps^3)/4)
    p_jl_thm = np.minimum(1.0, 2.0 * np.exp(-k_single * (eps_g**2 - eps_g**3) / 4.0))
    # 更紧的精确非简化 Chernoff 界
    p_jl_tight = np.exp(-0.5 * k_single * (eps_g - np.log(1 + eps_g))) + np.exp(-0.5 * k_single * (-eps_g - np.log(1 - eps_g)))

    ax.semilogy(eps_g, p_jl_thm, color=PALETTE["orange"], lw=2.5,
                label=r"定理 37.7 简化界 $2\exp\!\left(-\frac{k(\varepsilon^2-\varepsilon^3)}{4}\right)$")
    ax.semilogy(eps_g, p_jl_tight, color=PALETTE["blue"], lw=2.2, ls="--",
                label="未简化精确 $\\chi_k^2$ Chernoff 界")
    ax.semilogy(eps_g, p_jl_exact, color=PALETTE["red"], lw=2.5,
                label=rf"精确单对失真概率（$k={k_single}$）")

    ax.set_xlim(0.05, 0.48)
    ax.set_ylim(1e-6, 1.8)
    ax.set_xlabel(r"保距容差 $\varepsilon$")
    ax.set_ylabel(r"单对失真概率（对数纵轴）")
    ax.set_title(rf"(c) JL 证明核心引擎：单对 $\chi_k^2/k$ 指数集中界（$k={k_single}$）")
    ax.legend(loc="lower left", fontsize=8.0, framealpha=0.94)

    # ------------------------------------------------------------------
    # (d) 矩阵集中初探：Matrix Bernstein（20x20 随机对称矩阵均值谱范数）
    # 构造独立零均值对称阵 X_i = u_i u_i^T - (1/d) I_d，其中 u_i 均匀在单位球面 S^{d-1}
    # 易算：||X_i||_2 <= 1 - 1/d = L，且 E[X_i^2] = (1/d)(1 - 1/d) I_d => v_mat = n*(1/d)(1-1/d)
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    d_m = MAT_DIM
    ns_mat = np.array([10, 20, 40, 80, 160, 320, 640, 1280])
    n_trials_m = 60
    mean_norms, q95_norms = [], []

    for n_m in ns_mat:
        norms_trial = np.empty(n_trials_m)
        for tr in range(n_trials_m):
            U = rng.standard_normal((n_m, d_m))
            U /= np.linalg.norm(U, axis=1, keepdims=True)
            # 样本均值阵 (1/n) sum u_i u_i^T - (1/d) I_d
            S_avg = (U.T @ U) / n_m - np.eye(d_m) / d_m
            norms_trial[tr] = np.linalg.norm(S_avg, ord=2)
        mean_norms.append(float(np.mean(norms_trial)))
        q95_norms.append(float(np.quantile(norms_trial, 0.95)))

    # Matrix Bernstein 95% 置信理论界：解 2*d*exp(-n*t^2 / (2*(sigma2 + L*t/3))) = 0.05
    # sigma2 = (1/d)*(1 - 1/d), L = 1 - 1/d, c_log = ln(2*d/0.05)
    sig2_m = (1.0 / d_m) * (1.0 - 1.0 / d_m)
    L_m = 1.0 - 1.0 / d_m
    c_log = np.log(2.0 * d_m / 0.05)
    # 解二次方程 n*t^2 - (2*L*c_log/3)*t - 2*sig2*c_log = 0
    mb_bound_95 = (L_m * c_log / 3.0 + np.sqrt((L_m * c_log / 3.0)**2 + 2.0 * ns_mat * sig2_m * c_log)) / ns_mat

    ax.loglog(ns_mat, mb_bound_95, color=PALETTE["blue"], lw=2.5, ls="--",
              label=r"Matrix Bernstein 95% 理论上界 $O\!\left(\sqrt{\frac{\ln d}{n}}\right)$")
    ax.loglog(ns_mat, q95_norms, "s-", color=PALETTE["orange"], lw=2.2, ms=5.5,
              label="实测 95% 分位谱范数（60 次试验）")
    ax.loglog(ns_mat, mean_norms, "o-", color=PALETTE["red"], lw=2.3, ms=5.5,
              label=r"实测平均谱范数 $\mathbb{E}\|\frac{1}{n}\sum \mathbf{X}_i\|_2$")

    ax.text(
        14, 0.045,
        f"对称阵 $\\mathbf{{X}}_i = \\mathbf{{u}}_i\\mathbf{{u}}_i^\\top - \\frac{{1}}{{d}}\\mathbf{{I}}_d$ ($d={d_m}$)\n"
        "维度代价仅在对数项 $\\ln(2d)$ 中！",
        fontsize=8.3,
        bbox=dict(boxstyle="round,pad=0.32", fc="#f4f8ff", ec=PALETTE["blue"], alpha=0.94),
    )

    ax.set_xlabel(r"独立随机矩阵个数 $n$（对数坐标）")
    ax.set_ylabel(r"平均矩阵谱范数 $\|\frac{1}{n}\sum \mathbf{X}_i\|_2$")
    ax.set_title(rf"(d) 矩阵集中初探：Matrix Bernstein 谱范数收敛（$d={d_m}$）")
    ax.legend(loc="upper right", fontsize=7.9, framealpha=0.94)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "ch37_jl_lemma_and_matrix_concentration.png")
    plt.close(fig)


def main() -> None:
    apply_style()
    rng = np.random.default_rng(SEED)
    run_symbolic_and_numeric_verifications(rng)
    make_figure_1(rng)
    make_figure_2(rng)
    print("\nCh 37 全部符号验证、数值检验与高清配图生成完毕！")


if __name__ == "__main__":
    main()
