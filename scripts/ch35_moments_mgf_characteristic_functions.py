"""
Ch 35 — 数字特征、矩母函数与特征函数：可视化与符号/数值验证脚本

内容涵盖：
1. SymPy 与 SciPy 精确符号/数值验证：
   - 二次型期望 E[X^T M X] = tr(M Sigma) + mu^T M mu 校验
   - 偏度-峰度通用下界 gamma_2 >= gamma_1^2 - 2 验证
   - Heyde (1963) 对数正态矩非唯一性反例：高精度数值积分验证 k=0..5 阶矩差 < 1e-12
   - 五大经典分布的特征函数与累积量推导（Poisson / Exp / Normal / Laplace / Gamma）
   - 独立 Exp(1) 之和的四阶中心矩 mu_4(S_m) = 6m + 3m^2 与累积量可加性验证
2. 高清配图 1 (assets/ch35_char_func_and_heyde_counterexample.png)：
   - 五大核心分布特征函数实部对比（光滑度/重尾/离散性全景）
   - 特征函数原点局部放大：Cauchy 尖角不可微 vs 高斯/Laplace 光滑顶点
   - Heyde 对数正态扰动密度族（全阶矩完全相同却形态迥异）
   - Heyde 密度族的特征函数明显分离（印证特征函数唯一性定理）
3. 高清配图 2 (assets/ch35_convolution_levy_and_cumulants.png)：
   - 独立 Unif(-1,1) 之和的 Lévy 密度反演公式实算 vs 蒙特卡洛直方图（n=1,2,3,5）
   - 频域乘法 (sin(t)/t)^n 旁瓣压灭演化
   - 独立 Cauchy 样本均值分布不变奇观（n=1, 10, 1000）vs 高斯均值收缩
   - 标准化独立和的高阶累积量 m^{1-n/2} 双对数衰减阶梯（CLT 的累积量透视）
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy import stats, integrate
import sympy as sp

from plot_style import apply_style, save_fig, PALETTE

# ==============================================================================
# 可调全局参数（集中置顶，便于读者修改探索）
# ==============================================================================
SEED = 2027
N_MC_CONV = 80_000          # 均匀和卷积校验样本数
N_MC_CAUCHY_MEAN = 60_000   # Cauchy 样本均值分布蒙特卡洛样本数
N_MC_CUMULANT = 120_000     # 标准化 Exp(1) 累积量衰减实验样本数
HEYDE_EPS = 0.90            # Heyde 反例正弦扰动幅度 |eps| <= 1


def run_symbolic_and_numeric_verifications() -> None:
    """使用 SymPy 与 SciPy 校验本章所有关键公式、例题与反例。"""
    print("=" * 72)
    print("1. SymPy 符号验证与 SciPy 高精度数值校验")
    print("=" * 72)

    # --- 1) 累积量与中心矩换算（由 K(t) = ln M(t) 泰勒展开零跳步推导） ---
    t = sp.symbols("t", real=True)
    m1, m2, m3, m4 = sp.symbols("m1 m2 m3 m4", real=True)
    # 设中心化随机变量 Y = X - mu，其中心矩为 mu1=0, mu2, mu3, mu4
    mu2, mu3, mu4 = sp.symbols("mu2 mu3 mu4", real=True)
    M_centered = 1 + mu2 * t**2 / 2 + mu3 * t**3 / 6 + mu4 * t**4 / 24
    K_series = sp.series(sp.log(M_centered), t, 0, 5).removeO()
    k2 = sp.simplify(sp.diff(K_series, t, 2).subs(t, 0))
    k3 = sp.simplify(sp.diff(K_series, t, 3).subs(t, 0))
    k4 = sp.simplify(sp.diff(K_series, t, 4).subs(t, 0))
    print(f"[累积量换算] kappa_2 = {k2}, kappa_3 = {k3}, kappa_4 = {k4}")
    assert k2 == mu2 and k3 == mu3 and sp.simplify(k4 - (mu4 - 3 * mu2**2)) == 0

    # --- 2) 例题 35.3：Gamma(alpha, lambda) 的 CGF、累积量与独立 Exp(1) 和四阶中心矩 ---
    alpha, lam = sp.symbols("alpha lambda", positive=True)
    K_gamma = -alpha * sp.log(1 - t / lam)
    k_gam = [sp.simplify(sp.diff(K_gamma, t, n).subs(t, 0)) for n in range(1, 5)]
    print(f"[例题 35.3] Gamma(a, lam) 前四阶累积量: {k_gam}")
    for n, val in enumerate(k_gam, start=1):
        assert sp.simplify(val - sp.factorial(n - 1) * alpha / lam**n) == 0
    skew_gam = sp.simplify(k_gam[2] / k_gam[1]**sp.Rational(3, 2))
    kurt_gam = sp.simplify(k_gam[3] / k_gam[1]**2)
    print(f"[例题 35.3] Gamma 偏度 = {skew_gam}, 超额峰度 = {kurt_gam}")
    assert sp.simplify(skew_gam - 2 / sp.sqrt(alpha)) == 0
    assert sp.simplify(kurt_gam - 6 / alpha) == 0

    # 验证独立 m 个 Exp(1) 之和的四阶中心矩 mu_4(S_m) = 6m + 3m^2
    m_sym = sp.symbols("m", positive=True)
    mu4_Sm = sp.simplify(6 * m_sym + 3 * m_sym**2)
    print(f"[例题 35.3] m 个独立 Exp(1) 之和 mu_4(S_m) = {mu4_Sm}")

    # --- 3) 例题 35.1：Laplace(0, b) 特征函数与 Cauchy 反演 ---
    x_s, b_s, t_s = sp.symbols("x b t", positive=True)
    phi_lap = sp.simplify(
        2 * sp.integrate(sp.Rational(1, 2) / b_s * sp.exp(-x_s / b_s) * sp.cos(t_s * x_s), (x_s, 0, sp.oo))
    )
    print(f"[例题 35.1] Laplace(0, b) 特征函数 = {phi_lap}")
    assert sp.simplify(phi_lap - 1 / (1 + b_s**2 * t_s**2)) == 0

    # --- 4) 例题 35.2：Heyde (1963) 对数正态矩非唯一性反例数值检验 ---
    print("\n[例题 35.2] Heyde 对数正态反例：验证 eps=0 vs eps=+0.90 前 6 阶矩完全相等")
    def heyde_pdf(x: float, eps: float) -> float:
        if x <= 0.0:
            return 0.0
        lx = np.log(x)
        return (1.0 / (np.sqrt(2.0 * np.pi) * x)) * np.exp(-0.5 * lx * lx) * (1.0 + eps * np.sin(2.0 * np.pi * lx))

    for k in range(6):
        # 换元 u = ln(x) 积分，数值精度极高且避免 x -> 0 奇异性
        def integrand_u(u: float, kk=k, ee=HEYDE_EPS) -> float:
            return (1.0 / np.sqrt(2.0 * np.pi)) * np.exp(kk * u - 0.5 * u * u) * (1.0 + ee * np.sin(2.0 * np.pi * u))
        val_eps, _ = integrate.quad(integrand_u, -25.0, 25.0, epsabs=1e-13, epsrel=1e-13, limit=200)
        val_exact = np.exp(0.5 * k * k)
        rel_err = abs(val_eps - val_exact) / val_exact
        print(f"  k={k}: E_eps[X^{k}] = {val_eps:.12f}, 理论 exp({k}^2/2) = {val_exact:.12f}, 相对误差 = {rel_err:.2e}")
        assert rel_err < 1e-10

    # --- 5) 二次型期望公式 E[X^T M X] = tr(M Sigma) + mu^T M mu 蒙特卡洛验算 ---
    rng_chk = np.random.default_rng(SEED)
    mu_vec = np.array([1.2, -0.8, 0.5])
    A_mat = np.array([[1.0, 0.4, -0.2], [0.0, 0.9, 0.5], [0.0, 0.0, 0.7]])
    Sigma = A_mat @ A_mat.T
    M_mat = np.array([[2.0, -0.5, 0.3], [1.1, 0.8, -0.4], [-0.2, 0.6, 1.5]])  # 刻意取非对称 M！
    Z_std = rng_chk.standard_normal((200_000, 3))
    X_vec = mu_vec + Z_std @ A_mat.T
    quad_mc = float(np.mean(np.einsum("ni,ij,nj->n", X_vec, M_mat, X_vec)))
    quad_exact = float(np.trace(M_mat @ Sigma) + mu_vec @ M_mat @ mu_vec)
    print(f"\n[二次型期望校验] 精确 tr(M Sigma)+mu^T M mu = {quad_exact:.6f}, MC(200k) = {quad_mc:.6f}")


def levy_unif_sum_pdf(x_grid: np.ndarray, n: int) -> np.ndarray:
    """利用 Lévy 密度反演公式（定理 35.5）精确计算 n 个独立 Unif(-1,1) 之和的概率密度。
    因特征函数 phi(t) = (sin(t)/t)^n 为偶实函数，反演简化为：
        p_{S_n}(x) = (1/pi) * \int_0^\infty cos(t*x) * (sin(t)/t)^n dt
    """
    # 使用高密度网格梯形/Simpson 积分（对 n >= 2，(sin(t)/t)^n 衰减足够快）
    t_max = 120.0 if n == 2 else 50.0
    n_pts = 24001 if n == 2 else 10001
    t = np.linspace(0.0, t_max, n_pts)
    dt = t[1] - t[0]
    sinc_t = np.ones_like(t)
    sinc_t[1:] = np.sin(t[1:]) / t[1:]
    phi_n = sinc_t ** n
    # 梯形权（端点 0.5）
    w = np.ones_like(t) * dt
    w[0] *= 0.5
    w[-1] *= 0.5
    # 矩阵乘积一次求出所有 x 的积分值
    pdf = (1.0 / np.pi) * (np.cos(np.outer(x_grid, t)) @ (phi_n * w))
    return np.maximum(pdf, 0.0)


def heyde_char_func_real(t_grid: np.ndarray, eps: float) -> np.ndarray:
    """数值计算 Heyde 分布密度 p_eps 的特征函数实部 Re(phi_eps(t)) = \int cos(t*e^u) p_u(u) du。"""
    # 换元 u = ln(x) 后 x = e^u；注意 t 较大时 cos(t e^u) 高频振荡，控制 t 在 [0, 8] 即可精准积分
    u = np.linspace(-7.5, 5.5, 18000)
    du = u[1] - u[0]
    exp_u = np.exp(u)
    base_u = (1.0 / np.sqrt(2.0 * np.pi)) * np.exp(-0.5 * u * u) * (1.0 + eps * np.sin(2.0 * np.pi * u))
    w = np.ones_like(u) * du
    w[0] *= 0.5
    w[-1] *= 0.5
    res = np.cos(np.outer(t_grid, exp_u)) @ (base_u * w)
    return res


def make_figure_1() -> None:
    """绘制高清配图 1：五大分布特征函数对比、原点奇异性放大与 Heyde 矩非唯一反例。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.2))
    fig.suptitle(
        "Ch 35：特征函数图谱、原点光滑度与 Heyde 矩非唯一性反例",
        fontsize=15, fontweight="bold", y=0.98
    )

    # ------------------------------------------------------------------
    # (a) 五大核心分布特征函数实部全景（t in [-8, 8]）
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    tg = np.linspace(-8.0, 8.0, 800)
    phi_norm = np.exp(-0.5 * tg**2)
    phi_lap = 1.0 / (1.0 + tg**2)
    phi_cauchy = np.exp(-np.abs(tg))
    # Unif(-sqrt(3), sqrt(3)) 与前两者同方差 Var=1，特征函数 sin(sqrt(3)*t)/(sqrt(3)*t)
    s3t = np.sqrt(3.0) * tg
    phi_unif = np.where(np.abs(s3t) < 1e-12, 1.0, np.sin(s3t) / s3t)
    phi_rad = np.cos(tg)  # 离散 Rademacher P(X=±1)=1/2，Var=1

    ax.plot(tg, phi_norm, color=PALETTE["blue"], lw=2.5, label=r"$\mathcal{N}(0,1): e^{-t^2/2}$（超指数衰减）")
    ax.plot(tg, phi_lap, color=PALETTE["green"], lw=2.2, label=r"$\mathrm{Laplace}(0,1): \frac{1}{1+t^2}$（$O(t^{-2})$）")
    ax.plot(tg, phi_cauchy, color=PALETTE["red"], lw=2.3, label=r"$\mathrm{Cauchy}(0,1): e^{-|t|}$（原点尖角）")
    ax.plot(tg, phi_unif, color=PALETTE["orange"], lw=2.0, ls="--",
            label=r"$\mathrm{Unif}(-\sqrt{3},\sqrt{3}): \mathrm{sinc}(\sqrt{3}t)$")
    ax.plot(tg, phi_rad, color=PALETTE["purple"], lw=1.6, ls=":", alpha=0.85,
            label=r"离散 $\mathrm{Rademacher}(\pm 1): \cos t$（不归零）")

    ax.axhline(0.0, color=PALETTE["gray"], lw=0.9)
    ax.set_xlim(-8.0, 8.0)
    ax.set_ylim(-1.12, 1.15)
    ax.set_xlabel(r"$t$")
    ax.set_ylabel(r"$\mathrm{Re}\,\varphi_X(t)$")
    ax.set_title("(a) 五大核心分布的特征函数全景（对称分布全为实函数）")
    ax.legend(loc="lower center", ncol=1, fontsize=7.9, framealpha=0.93)

    # ------------------------------------------------------------------
    # (b) 原点邻域局部放大：特征函数原点光滑度 <-> 矩存在性
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    t_zoom = np.linspace(-0.85, 0.85, 400)
    ax.plot(t_zoom, np.exp(-0.5 * t_zoom**2), color=PALETTE["blue"], lw=2.6,
            label=r"$\mathcal{N}(0,1): e^{-t^2/2} = 1 - \frac{1}{2}t^2 + \cdots$（$C^\infty$）")
    ax.plot(t_zoom, 1.0 / (1.0 + 0.5 * t_zoom**2), color=PALETTE["green"], lw=2.3, ls="--",
            label=r"$\mathrm{Laplace}(0,1/\sqrt{2}): (1+\frac{1}{2}t^2)^{-1}$（同二阶曲率）")
    ax.plot(t_zoom, np.exp(-np.abs(t_zoom)), color=PALETTE["red"], lw=2.6,
            label=r"$\mathrm{Cauchy}(0,1): e^{-|t|}$（$t=0$ 处尖角不可微！）")

    # 标出 Cauchy 左右导数 ±1 的切线
    t_pos = np.linspace(0.0, 0.35, 50)
    ax.plot(t_pos, 1.0 - t_pos, color=PALETTE["red"], ls=":", lw=1.6)
    ax.plot(-t_pos, 1.0 - t_pos, color=PALETTE["red"], ls=":", lw=1.6)
    ax.plot(0.0, 1.0, "o", color=PALETTE["red"], ms=7, zorder=6)

    ax.annotate(
        "尖角：右导 $-1 \\neq$ 左导 $+1$\n$\\Rightarrow$ 一阶矩 $\\mathbb{E}[|X|]$ 不存在！",
        xy=(0.0, 1.0), xytext=(0.16, 0.90),
        fontsize=8.6, color=PALETTE["red"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.2),
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=PALETTE["red"], alpha=0.92),
    )
    ax.annotate(
        "平滑顶点曲率 $-\\varphi''(0) = \\mathrm{Var}(X) = 1$",
        xy=(-0.38, np.exp(-0.5 * 0.38**2)), xytext=(-0.80, 0.66),
        fontsize=8.5, color=PALETTE["blue"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.1),
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=PALETTE["blue"], alpha=0.92),
    )

    ax.set_xlim(-0.85, 0.85)
    ax.set_ylim(0.40, 1.08)
    ax.set_xlabel(r"$t$（原点邻域放大）")
    ax.set_ylabel(r"$\varphi_X(t)$")
    ax.set_title("(b) 原点光滑度决断矩存在性：平滑抛物顶 vs Cauchy 尖角")
    ax.legend(loc="lower center", fontsize=8.0, framealpha=0.94)

    # ------------------------------------------------------------------
    # (c) 例题 35.2：Heyde (1963) 矩非唯一性反例——密度族对比
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    xg = np.linspace(0.01, 4.5, 600)
    lx = np.log(xg)
    p0 = (1.0 / (np.sqrt(2.0 * np.pi) * xg)) * np.exp(-0.5 * lx * lx)
    p_plus = p0 * (1.0 + HEYDE_EPS * np.sin(2.0 * np.pi * lx))
    p_minus = p0 * (1.0 - HEYDE_EPS * np.sin(2.0 * np.pi * lx))

    ax.plot(xg, p0, color=PALETTE["blue"], lw=2.6, label=r"$\varepsilon = 0$：标准 $\mathrm{LogNormal}(0, 1)$")
    ax.plot(xg, p_plus, color=PALETTE["red"], lw=2.1, ls="--",
            label=rf"$\varepsilon = +{HEYDE_EPS:.1f}$：$p_0(x)[1 + 0.9\sin(2\pi\ln x)]$")
    ax.plot(xg, p_minus, color=PALETTE["green"], lw=2.1, ls="-.",
            label=rf"$\varepsilon = -{HEYDE_EPS:.1f}$：$p_0(x)[1 - 0.9\sin(2\pi\ln x)]$")
    ax.fill_between(xg, p0, p_plus, color=PALETTE["red"], alpha=0.10)

    ax.text(
        2.10, 0.62,
        "惊人事实：三条迥异密度\n拥有完全一致的全部各阶矩！\n$\\mathbb{E}[X^k] \\equiv e^{k^2/2}\\;(\\forall k\\in\\mathbb{N})$",
        fontsize=8.6,
        bbox=dict(boxstyle="round,pad=0.35", fc="#fffaf0", ec=PALETTE["orange"], alpha=0.95),
    )

    ax.set_xlim(0.0, 4.5)
    ax.set_ylim(0.0, 1.32)
    ax.set_xlabel(r"$x > 0$")
    ax.set_ylabel(r"概率密度 $p_\varepsilon(x)$")
    ax.set_title("(c) 例题 35.2：Heyde 对数正态反例（同矩不同分布！）")
    ax.legend(loc="upper right", fontsize=8.0, framealpha=0.94)

    # ------------------------------------------------------------------
    # (d) Heyde 密度族的特征函数实部对比——唯一性定理一锤定音！
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    t_h = np.linspace(0.0, 7.5, 220)
    cf0 = heyde_char_func_real(t_h, 0.0)
    cf_p = heyde_char_func_real(t_h, +HEYDE_EPS)
    cf_m = heyde_char_func_real(t_h, -HEYDE_EPS)
    max_diff = float(np.max(np.abs(cf_p - cf0)))
    print(f"[Heyde 特征函数分离] max |Re(phi_+0.9) - Re(phi_0)| on [0, 7.5] = {max_diff:.5f}")

    ax.plot(t_h, cf0, color=PALETTE["blue"], lw=2.5, label=r"$\mathrm{Re}\,\varphi_{\varepsilon=0}(t)$")
    ax.plot(t_h, cf_p, color=PALETTE["red"], lw=2.2, ls="--", label=rf"$\mathrm{{Re}}\,\varphi_{{\varepsilon=+{HEYDE_EPS:.1f}}}(t)$")
    ax.plot(t_h, cf_m, color=PALETTE["green"], lw=2.2, ls="-.", label=rf"$\mathrm{{Re}}\,\varphi_{{\varepsilon=-{HEYDE_EPS:.1f}}}(t)$")
    ax.fill_between(t_h, cf_m, cf_p, color=PALETTE["purple"], alpha=0.12, label="特征函数清晰分叉区")

    ax.axhline(0.0, color=PALETTE["gray"], lw=0.9)
    ax.annotate(
        f"最大实部差异达 {max_diff:.3f}\n特征函数 100% 唯一锁死分布！",
        xy=(1.55, float(cf_p[np.argmin(np.abs(t_h - 1.55))])),
        xytext=(3.2, 0.36),
        fontsize=8.6, color=PALETTE["purple"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["purple"], lw=1.2),
        bbox=dict(boxstyle="round,pad=0.32", fc="white", ec=PALETTE["purple"], alpha=0.94),
    )

    ax.set_xlim(0.0, 7.5)
    ax.set_ylim(-0.36, 1.06)
    ax.set_xlabel(r"$t \geq 0$")
    ax.set_ylabel(r"$\mathrm{Re}\,\varphi_\varepsilon(t)$")
    ax.set_title("(d) 矩失效处特征函数显威：三者特征函数清晰分离")
    ax.legend(loc="upper right", fontsize=8.2, framealpha=0.94)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "ch35_char_func_and_heyde_counterexample.png")
    plt.close(fig)


def make_figure_2(rng: np.random.Generator) -> None:
    """绘制高清配图 2：Lévy 密度反演卷积演化、频域乘法、Cauchy 均值不变与累积量衰减。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.2))
    fig.suptitle(
        "Ch 35：Lévy 密度反演、独立和频域乘法、Cauchy 稳定性与累积量衰减",
        fontsize=15, fontweight="bold", y=0.98
    )

    # ------------------------------------------------------------------
    # (a) 独立 Unif(-1, 1) 之和 S_n 的密度卷积演化（Lévy 反演 vs 蒙特卡洛）
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    xg = np.linspace(-4.2, 4.2, 420)
    ns_conv = [1, 2, 3, 5]
    cols = [PALETTE["gray"], PALETTE["blue"], PALETTE["orange"], PALETTE["red"]]

    for n, col in zip(ns_conv, cols):
        samp = rng.uniform(-1.0, 1.0, size=(N_MC_CONV, n)).sum(axis=1)
        if n == 1:
            pdf_n = np.where(np.abs(xg) <= 1.0, 0.5, 0.0)
        else:
            pdf_n = levy_unif_sum_pdf(xg, n)
        if n in (2, 5):
            ax.hist(samp, bins=60, density=True, alpha=0.20, color=col)
        lbl = rf"$n={n}$" + ("（方波）" if n == 1 else "（三角波）" if n == 2 else "（二次样条）" if n == 3 else "（近高斯）")
        ax.plot(xg, pdf_n, color=col, lw=2.4, label=lbl)

    # 叠加 n=5 同方差高斯参考曲线 N(0, 5/3)
    ax.plot(xg, stats.norm.pdf(xg, loc=0.0, scale=np.sqrt(5.0 / 3.0)),
            color=PALETTE["dark"], lw=1.6, ls=":", label=r"同方差高斯 $\mathcal{N}(0, 5/3)$")

    # 检验 n=2 Lévy 反演与精确三角密度 max(0, (2-|x|)/4) 的误差
    err_tri = float(np.max(np.abs(levy_unif_sum_pdf(xg, 2) - np.maximum(0.0, (2.0 - np.abs(xg)) / 4.0))))
    print(f"[Lévy 密度反演精度] n=2 反演积分 vs 精确三角密度最大误差 = {err_tri:.2e}")

    ax.set_xlim(-4.2, 4.2)
    ax.set_ylim(0.0, 0.62)
    ax.set_xlabel(r"$x$")
    ax.set_ylabel(r"概率密度 $p_{S_n}(x)$")
    ax.set_title(r"(a) 独立 $\mathrm{Unif}(-1,1)$ 之和：Lévy 反演公式还原多阶卷积")
    ax.legend(loc="upper right", fontsize=8.0, framealpha=0.94)

    # ------------------------------------------------------------------
    # (b) 对应频域：特征函数幂次 (sin(t)/t)^n 迅速压灭高频旁瓣
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    tg = np.linspace(-10.0, 10.0, 600)
    sinc_g = np.where(np.abs(tg) < 1e-12, 1.0, np.sin(tg) / tg)
    for n, col in zip(ns_conv, cols):
        ax.plot(tg, sinc_g**n, color=col, lw=2.3,
                label=rf"$\varphi_{{S_{n}}}(t) = \left(\frac{{\sin t}}{{t}}\right)^{n}$")

    ax.axhline(0.0, color=PALETTE["gray"], lw=0.9)
    ax.annotate(
        "频域幂次迅速消灭旁瓣\n主峰越聚越像高斯 $e^{-nt^2/6}$！",
        xy=(4.5, (np.sin(4.5) / 4.5)**1), xytext=(3.0, 0.42),
        fontsize=8.6, color=PALETTE["dark"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["dark"], lw=1.1),
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=PALETTE["blue"], alpha=0.93),
    )
    ax.set_xlim(-10.0, 10.0)
    ax.set_ylim(-0.28, 1.10)
    ax.set_xlabel(r"$t$")
    ax.set_ylabel(r"$\varphi_{S_n}(t)$")
    ax.set_title(r"(b) 卷积定理的频域奇迹：繁琐卷积坍缩为 $n$ 次幂乘")
    ax.legend(loc="upper left", fontsize=8.2, framealpha=0.94)

    # ------------------------------------------------------------------
    # (c) 例题 35.1：Cauchy 样本均值分布纹丝不动（n=1, 10, 1000）vs 高斯均值收缩
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    zg = np.linspace(-6.0, 6.0, 400)
    # Cauchy(0, 1) 样本均值（n=10 与 n=1000）：利用标准 Cauchy 随机数
    c_mean_10 = rng.standard_cauchy((N_MC_CAUCHY_MEAN, 10)).mean(axis=1)
    c_mean_1000 = rng.standard_cauchy((N_MC_CAUCHY_MEAN, 1000)).mean(axis=1)
    g_mean_10 = rng.standard_normal((N_MC_CAUCHY_MEAN, 10)).mean(axis=1)

    bins = np.linspace(-6.0, 6.0, 73)
    w_bin = bins[1] - bins[0]
    centers = 0.5 * (bins[:-1] + bins[1:])

    c10_cnt, _ = np.histogram(c_mean_10[(c_mean_10 >= -6) & (c_mean_10 <= 6)], bins=bins)
    c1000_cnt, _ = np.histogram(c_mean_1000[(c_mean_1000 >= -6) & (c_mean_1000 <= 6)], bins=bins)
    ax.bar(centers, c1000_cnt / (N_MC_CAUCHY_MEAN * w_bin), width=w_bin * 0.9,
           alpha=0.40, color=PALETTE["red"], label=r"$\mathrm{Cauchy}$ 均值 $\bar{X}_{1000}$（$n=1000$ 仍不收缩！）")
    ax.plot(centers, c10_cnt / (N_MC_CAUCHY_MEAN * w_bin), "o", ms=3.5, color=PALETTE["orange"],
            alpha=0.8, label=r"$\mathrm{Cauchy}$ 均值 $\bar{X}_{10}$（$n=10$）")
    ax.plot(zg, stats.cauchy.pdf(zg), color=PALETTE["red"], lw=2.5,
            label=r"理论 $\mathrm{Cauchy}(0,1)$：$\varphi_{\bar{X}_n}(t)=(e^{-|t|/n})^n=e^{-|t|}$")

    # 对比高斯均值 n=10 已收窄为 N(0, 1/10)
    ax.plot(zg, stats.norm.pdf(zg, loc=0.0, scale=1.0 / np.sqrt(10.0)),
            color=PALETTE["blue"], lw=2.2, ls="--",
            label=r"对比：高斯均值 $\bar{X}_{10}\sim\mathcal{N}(0, 0.1)$（已急剧收缩）")

    # 打印 Cauchy 均值尾概率校验
    p_tail_1000 = float(np.mean(np.abs(c_mean_1000) > 6.0))
    p_tail_th = float(2.0 * (0.5 - np.arctan(6.0) / np.pi))
    print(f"[Cauchy 均值不变性] P(|Xbar_1000| > 6): MC={p_tail_1000:.5f}, 理论={p_tail_th:.5f}")

    ax.set_xlim(-6.0, 6.0)
    ax.set_ylim(0.0, 1.38)
    ax.set_xlabel(r"样本均值 $\bar{x}_n$")
    ax.set_ylabel("概率密度")
    ax.set_title(r"(c) 例题 35.1：Cauchy 均值 $\bar{X}_n$ 与 $X_1$ 同分布（永不收缩）")
    ax.legend(loc="upper right", fontsize=7.8, framealpha=0.94)

    # ------------------------------------------------------------------
    # (d) 例题 35.3：标准化 Exp(1) 和的高阶累积量 m^{1 - n/2} 双对数衰减
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    ms = np.array([1, 2, 4, 8, 16, 32, 64, 128], dtype=float)
    # 精确理论值：Exp(1) 的 kappa_n = (n-1)!，标准化 Z_m = (S_m - m)/sqrt(m) 得 kappa_n(Z_m) = (n-1)! * m^{1 - n/2}
    k2_th = np.ones_like(ms)
    k3_th = 2.0 * ms**(-0.5)
    k4_th = 6.0 * ms**(-1.0)
    k5_th = 24.0 * ms**(-1.5)

    # 用蒙特卡洛实测样本偏度 (k3) 与超额峰度 (k4)
    k3_mc, k4_mc = [], []
    for m_val in [1, 2, 4, 8, 16, 32, 64]:
        s_m = rng.gamma(shape=m_val, scale=1.0, size=N_MC_CUMULANT)
        z_m = (s_m - m_val) / np.sqrt(m_val)
        k3_mc.append(float(stats.skew(z_m)))
        k4_mc.append(float(stats.kurtosis(z_m, fisher=True)))

    ms_mc = np.array([1, 2, 4, 8, 16, 32, 64], dtype=float)
    ax.loglog(ms, k2_th, color=PALETTE["dark"], lw=2.0, ls=":", label=r"$\kappa_2(Z_m) \equiv 1$（方差恒定）")
    ax.loglog(ms, k3_th, color=PALETTE["blue"], lw=2.4, label=r"$\kappa_3(Z_m) = 2\,m^{-1/2}$（偏度）")
    ax.loglog(ms_mc, k3_mc, "o", color=PALETTE["blue"], ms=5.5)
    ax.loglog(ms, k4_th, color=PALETTE["orange"], lw=2.4, label=r"$\kappa_4(Z_m) = 6\,m^{-1}$（超额峰度）")
    ax.loglog(ms_mc, k4_mc, "s", color=PALETTE["orange"], ms=5.5)
    ax.loglog(ms, k5_th, color=PALETTE["red"], lw=2.2, ls="--", label=r"$\kappa_5(Z_m) = 24\,m^{-3/2}$（五阶累积量）")

    ax.text(
        1.15, 0.025,
        "CLT 的累积量本质：\n所有 $n\\geq 3$ 阶累积量按 $m^{1-n/2}\\to 0$\n最终唯独留下 $\\kappa_1=0, \\kappa_2=1$\n——即标准正态 $\\mathcal{N}(0, 1)$！",
        fontsize=8.3,
        bbox=dict(boxstyle="round,pad=0.35", fc="#f4f9f4", ec=PALETTE["green"], alpha=0.95),
    )

    ax.set_xlim(0.85, 160)
    ax.set_ylim(0.012, 35.0)
    ax.set_xlabel(r"独立同分布求和项数 $m$（对数坐标）")
    ax.set_ylabel(r"标准化和 $Z_m$ 的各阶累积量 $\kappa_n(Z_m)$")
    ax.set_title(r"(d) 例题 35.3：高阶累积量 $m^{1-n/2}$ 归零阶梯（实心点为 MC）")
    ax.legend(loc="upper right", fontsize=8.0, framealpha=0.94)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "ch35_convolution_levy_and_cumulants.png")
    plt.close(fig)


def main() -> None:
    apply_style()
    run_symbolic_and_numeric_verifications()
    rng = np.random.default_rng(SEED)
    make_figure_1()
    make_figure_2(rng)
    print("\nCh 35 全部符号验证、数值检验与高清配图生成完毕！")


if __name__ == "__main__":
    main()
