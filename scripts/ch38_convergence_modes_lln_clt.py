"""
Ch 38: 随机变量收敛模式与极限定理 — Python 可视化与数值/符号验证脚本

验证与可视化内容：
1. SymPy 符号校验：
   - 例题 38.3 一维 Delta 方法：Logit 与 Fisher 反正弦稳定方差变换 g(p) = 2*arcsin(sqrt(p))
   - 例题 38.3 二阶 Delta 方法与练习 5 多维 Delta 方法比值估计量渐近方差
2. 数值模拟与高清配图 1 (ch38_convergence_modes_and_lln.png)：
   - (a) 打字机序列（Typewriter Sequence）时空脉冲突扫图：L^p & P 收敛但处处不收敛
   - (b) 例题 38.1 独立版 Y_n = n^alpha * B_n (P(B_n=1)=n^{-beta}) 的 (alpha, beta) 收敛相图
   - (c) 强大数定律（Exp(1) 路径锁定 mu=1）vs Cauchy 样本均值剧烈跳变永不收敛
   - (d) Riesz 子列抽取实战：完整打字机序列处处不收敛 vs 抽取子列 n_k = 2^k 几乎必然归零
3. 数值模拟与高清配图 2 (ch38_clt_berry_esseen_and_delta.png)：
   - (a) 高度偏态 Exp(1) 标准化和的 CLT 密度演化（n = 1, 5, 30, 200 -> N(0,1)）
   - (b) Berry-Esseen 定理 O(n^{-1/2}) 收敛速率双对数实证（Unif / Exp / Bernoulli(0.05)）
   - (c) 例题 38.2 Slutsky 学生化均值 T_n = sqrt(n)*(Xbar_n - mu)/S_n 渐近标准正态实证
   - (d) 例题 38.3 一阶稳定方差变换（Fisher 反正弦）与二阶 Delta 相变（n*Xbar_n^2 -> sigma^2*chi2_1）
"""

from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy import stats
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import apply_style, save_fig, PALETTE

# ==================== 顶层可调超参数 ====================
SEED = 20270102
N_LLN_STEPS = 10000          # SLLN 路径长度
N_LLN_PATHS = 8              # SLLN 展示的独立轨道数
N_CLT_SAMPLES = 40000        # CLT 密度与 Slutsky / Delta 蒙特卡洛重复次数
N_BE_SAMPLES = 60000         # Berry-Esseen 最大 KS 误差估计重复次数
BE_C_CONST = 0.4748          # Shevtsova (2011) 精确 Berry-Esseen 常数上界
N_SLUTSKY = 500              # 例题 38.2 学生化均值样本量
N_DELTA = 400                # 例题 38.3 Delta 方法样本量
# ========================================================


def verify_symbolic_and_numeric(rng: np.random.Generator) -> None:
    """用 SymPy 和高精度蒙特卡洛验证本章核心定理与例题公式。"""
    print("=" * 72)
    print("Ch 38 符号推导与数值核验")
    print("=" * 72)

    # 1. 例题 38.3(a): Logit 与 Fisher 反正弦稳定方差变换
    p = sp.symbols("p", positive=True)
    # 设 p in (0, 1)，sigma^2(p) = p*(1-p)
    var_p = p * (1 - p)
    g_logit = sp.log(p / (1 - p))
    g_asin = 2 * sp.asin(sp.sqrt(p))

    asym_var_logit = sp.simplify(sp.diff(g_logit, p) ** 2 * var_p)
    asym_var_asin = sp.simplify(sp.diff(g_asin, p) ** 2 * var_p)
    print(f"[SymPy 例题 38.3(a)] Logit 渐近方差 [g'(p)]^2 * p(1-p) = {asym_var_logit}")
    print(f"[SymPy 例题 38.3(a)] Fisher 2*arcsin(sqrt(p)) 渐近方差 = {asym_var_asin}")
    assert sp.simplify(asym_var_logit - 1 / (p * (1 - p))) == 0
    assert sp.simplify(asym_var_asin - 1) == 0

    # 2. 练习 5: 多维 Delta 方法比值估计量 g(x, y) = x / y
    mx, my, sx2, sy2, sxy = sp.symbols("mu_x mu_y sigma_x^2 sigma_y^2 sigma_xy", real=True)
    x, y = sp.symbols("x y", real=True)
    g_ratio = x / y
    J_ratio = sp.Matrix([[sp.diff(g_ratio, x), sp.diff(g_ratio, y)]]).subs({x: mx, y: my})
    Sigma = sp.Matrix([[sx2, sxy], [sxy, sy2]])
    asym_var_ratio = sp.simplify((J_ratio * Sigma * J_ratio.T)[0, 0])
    expected_ratio = (sx2 * my**2 - 2 * sxy * mx * my + sy2 * mx**2) / my**4
    assert sp.simplify(asym_var_ratio - expected_ratio) == 0
    print(f"[SymPy 练习 5] 多维 Delta 比值估计量渐近方差 = {asym_var_ratio}")

    # 3. 验证例题 38.2 Slutsky 学生化均值 T_n (Exp(1), mu=1, sigma=1)
    X_exp = rng.exponential(scale=1.0, size=(N_CLT_SAMPLES, N_SLUTSKY))
    xbar = X_exp.mean(axis=1)
    s_n = X_exp.std(axis=1, ddof=1)
    t_stat = np.sqrt(N_SLUTSKY) * (xbar - 1.0) / s_n
    ks_t = stats.kstest(t_stat, "norm")
    print(f"[MC 例题 38.2] Exp(1), n={N_SLUTSKY}: mean(S_n)={s_n.mean():.5f} (理论 1.0), "
          f"mean(T_n)={t_stat.mean():.5f}, std(T_n)={t_stat.std():.5f}, "
          f"KS(T_n vs N(0,1))={ks_t.statistic:.5f} (p={ks_t.pvalue:.4f})")

    # 4. 验证例题 38.3(a) Fisher 反正弦稳定方差 (p = 0.10, 0.50, 0.85)
    for p_val in [0.10, 0.50, 0.85]:
        phat = rng.binomial(N_DELTA, p_val, size=N_CLT_SAMPLES) / N_DELTA
        z_asin = np.sqrt(N_DELTA) * (2.0 * np.arcsin(np.sqrt(phat)) - 2.0 * np.arcsin(np.sqrt(p_val)))
        print(f"[MC 例题 38.3(a)] p={p_val:.2f}, n={N_DELTA}: "
              f"std(sqrt(n)*(g(phat)-g(p))) = {z_asin.std():.5f} (理论恒为 1.00000)")

    # 5. 验证例题 38.3(b) 二阶 Delta 方法 n * Xbar_n^2 -> sigma^2 * chi2_1 (Rademacher, mu=0, sigma^2=1)
    rad_sum = (2 * rng.binomial(N_DELTA, 0.5, size=N_CLT_SAMPLES) - N_DELTA) / N_DELTA
    w_stat = N_DELTA * (rad_sum ** 2)
    ks_w = stats.kstest(w_stat, "chi2", args=(1,))
    print(f"[MC 例题 38.3(b)] n*Xbar_n^2 (mu=0, sigma^2=1): "
          f"mean={w_stat.mean():.5f} (理论 1.0), var={w_stat.var():.5f} (理论 2.0), "
          f"KS(vs chi2_1)={ks_w.statistic:.5f}")

    # 6. 验证练习 6 非 Lindeberg 独立和 sum_{k=1}^n 2^{-k} R_k -> Unif(-1, 1)
    K_terms = 30
    weights = 2.0 ** (-np.arange(1, K_terms + 1))
    R_mat = rng.choice([-1.0, 1.0], size=(N_CLT_SAMPLES, K_terms))
    S_non_lind = R_mat @ weights
    ks_unif = stats.kstest(S_non_lind, "uniform", args=(-1.0, 2.0))
    print(f"[MC 练习 6] sum 2^(-k) R_k: std={S_non_lind.std():.5f} (理论 1/sqrt(3)={1/np.sqrt(3):.5f}), "
          f"KS(vs Unif(-1,1))={ks_unif.statistic:.5f} (p={ks_unif.pvalue:.4f})")


def typewriter_interval(n: int) -> tuple[float, float, int]:
    """返回第 n 项打字机脉冲的支撑区间 [j/2^k, (j+1)/2^k] 及层级 k (n >= 1)。"""
    k = int(np.floor(np.log2(n)))
    j = n - (1 << k)
    width = 1.0 / (1 << k)
    return j * width, (j + 1) * width, k


def make_figure_1(rng: np.random.Generator) -> None:
    """绘制配图 1：打字机序列、例题 38.1 收敛相图、SLLN vs Cauchy、Riesz 子列抽取。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(14.4, 10.6))
    fig.suptitle("Ch 38 核心直觉（一）：四种收敛模式差异、收敛相图、大数定律与 Riesz 子列",
                 fontsize=14.5, fontweight="bold", y=0.985)

    # ---------- (a) 打字机序列时空热图 ----------
    ax = axes[0, 0]
    N_tw = 63  # k = 0, 1, 2, 3, 4, 5 (共 1+2+4+8+16+32 = 63 项)
    n_grid_omega = 512
    omega_vals = np.linspace(0.0, 1.0, n_grid_omega, endpoint=False)
    Z_tw = np.zeros((N_tw, n_grid_omega), dtype=float)
    for idx in range(N_tw):
        a, b, _ = typewriter_interval(idx + 1)
        Z_tw[idx, (omega_vals >= a) & (omega_vals < b)] = 1.0

    ax.imshow(
        Z_tw, aspect="auto", origin="lower", extent=[0.0, 1.0, 0.5, N_tw + 0.5],
        cmap="RdBu_r", vmin=-0.15, vmax=1.15, interpolation="nearest"
    )
    # 标注一条固定样本点 omega_0 = 0.62 竖线，证明其无穷次命中 1
    w0 = 0.62
    ax.axvline(w0, color=PALETTE["green"], lw=2.0, ls="--", label=rf"固定样本点 $\omega_0={w0}$")
    hits = [n for n in range(1, N_tw + 1)
            if typewriter_interval(n)[0] <= w0 < typewriter_interval(n)[1]]
    ax.scatter([w0] * len(hits), hits, color=PALETTE["green"], edgecolor="white", s=46, zorder=6,
               label=r"$X_n(\omega_0)=1$（每层必命中！）")

    # 标出层级分界线 n = 2^k - 0.5
    for k in [1, 2, 3, 4, 5]:
        y_sep = (1 << k) - 0.5
        ax.axhline(y_sep, color="#444444", lw=0.8, ls=":", alpha=0.7)
        ax.text(0.015, y_sep + 0.35, rf"第 $k={k}$ 层（宽 $2^{{-{k}}}$）", fontsize=7.6, color="#222222",
                bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.78))

    ax.set_xlabel(r"样本点 $\omega \in [0, 1]$")
    ax.set_ylabel(r"序号 $n$（$1 \leq n \leq 63$）")
    ax.set_title(r"(a) 打字机序列：$X_n \to 0$（$L^p, P$ 皆成立），却处处不收敛！")
    ax.legend(loc="upper right", fontsize=8.0, framealpha=0.95)

    # ---------- (b) 例题 38.1 独立版 Y_n = n^alpha * B_n 收敛相图 ----------
    ax = axes[0, 1]
    a_min, a_max = -0.3, 1.5
    b_min, b_max = 0.0, 2.6
    aa = np.linspace(a_min, a_max, 400)

    # 全图 beta > 0 均满足依概率收敛（淡灰底）
    ax.fill_between(aa, 0.0, b_max, color="#eef2f7", alpha=0.95)
    # a.s. 区域：beta > 1（独立 Borel-Cantelli 精确分水岭）
    ax.fill_between(aa, 1.0, b_max, color=PALETTE["green"], alpha=0.16)
    # L^2 区域：beta > 2*alpha
    y_l2_line = np.clip(2.0 * aa, 0.0, b_max)
    ax.fill_between(aa, y_l2_line, b_max, color=PALETTE["blue"], alpha=0.18)

    # 边界线
    ax.axhline(1.0, color=PALETTE["green"], lw=2.4, ls="-", label=r"a.s. 边界 $\beta = 1$（第二 BC 引理）")
    ax.plot(aa, 2.0 * aa, color=PALETTE["blue"], lw=2.4, ls="--", label=r"$L^2$ 边界 $\beta = 2\alpha$（$\mathbb{E}[Y_n^2]=n^{2\alpha-\beta}$）")
    ax.plot(aa, aa, color=PALETTE["orange"], lw=1.8, ls=":", label=r"$L^1$ 边界 $\beta = \alpha$（$\mathbb{E}[|Y_n|]=n^{\alpha-\beta}$）")

    # 标出四大象限经典样本点
    pts = [
        (0.25, 0.55, PALETTE["red"], "仅 $P$ 与 $L^1$（非 $L^2$、非 a.s.）\n例：$(0.25, 0.55)$", (0.10, 0.16)),
        (0.15, 0.72, PALETTE["purple"], "$L^2$ 且 $P$，却不 a.s.！\n例：$(0.15, 0.72)$", (-0.25, 0.62)),
        (1.05, 1.45, PALETTE["dark"], "a.s. 且 $P$，却不 $L^2$！\n例：$(1.05, 1.45)$", (0.76, 0.72)),
        (0.45, 2.05, PALETTE["green"], "全能区：a.s. + $L^2$ + $P$\n例：$(0.45, 2.05)$", (0.62, 1.96)),
    ]
    for px, py, col, txt, txy in pts:
        ax.scatter([px], [py], s=65, color=col, edgecolor="white", lw=1.2, zorder=7)
        ax.annotate(txt, xy=(px, py), xytext=txy, fontsize=7.9, fontweight="bold", color=col,
                    arrowprops=dict(arrowstyle="->", color=col, lw=1.2),
                    bbox=dict(boxstyle="round,pad=0.24", fc="white", ec=col, alpha=0.94))

    ax.set_xlim(a_min, a_max); ax.set_ylim(b_min, b_max)
    ax.set_xlabel(r"振幅指数 $\alpha$（$Y_n = n^\alpha B_n$）")
    ax.set_ylabel(r"稀疏指数 $\beta$（$P(B_n=1) = n^{-\beta}$）")
    ax.set_title(r"(b) 例题 38.1：独立尖峰族 $Y_n = n^\alpha B_n$ 的 $(\alpha, \beta)$ 收敛相图")
    ax.legend(loc="upper left", fontsize=7.8, framealpha=0.95)

    # ---------- (c) 强大数定律 SLLN vs Cauchy 永不收敛 ----------
    ax = axes[1, 0]
    ns = np.arange(1, N_LLN_STEPS + 1)
    # 采样索引对数均匀，保持曲线清晰又含全部跳点
    idx_plot = np.unique(np.concatenate([
        np.arange(1, 200),
        np.geomspace(200, N_LLN_STEPS, 700).astype(int)
    ])) - 1

    for p_i in range(N_LLN_PATHS):
        samples_exp = rng.exponential(scale=1.0, size=N_LLN_STEPS)
        cum_mean = np.cumsum(samples_exp) / ns
        lbl = r"$\mathrm{Exp}(1)$ 样本均值 $\bar{X}_n$（8 条轨道）" if p_i == 0 else None
        ax.plot(ns[idx_plot], cum_mean[idx_plot], color=PALETTE["blue"], alpha=0.58, lw=1.35, label=lbl)

    # +/- 3*sigma/sqrt(n) 理论 CLT 包络
    env = 3.0 / np.sqrt(ns[idx_plot])
    ax.plot(ns[idx_plot], 1.0 + env, color=PALETTE["dark"], lw=1.7, ls="--",
            label=r"$\mu \pm 3\sigma/\sqrt{n}$ 理论收缩漏斗")
    ax.plot(ns[idx_plot], 1.0 - env, color=PALETTE["dark"], lw=1.7, ls="--")
    ax.axhline(1.0, color=PALETTE["green"], lw=2.0, ls="-", label=r"真实期望 $\mu = 1$（a.s. 极限）")

    # Cauchy 反例轨道（选一条在图内跳动极具代表性的轨道）
    cauchy_samples = rng.standard_cauchy(size=N_LLN_STEPS)
    cauchy_mean = np.cumsum(cauchy_samples) / ns
    ax.plot(ns[idx_plot], np.clip(cauchy_mean[idx_plot], -2.8, 4.8), color=PALETTE["red"],
            lw=1.7, alpha=0.88, label=r"$\mathrm{Cauchy}(0,1)$ 样本均值（缺 $\mathbb{E}|X|<\infty$，永不收敛！）")

    ax.set_xscale("log")
    ax.set_xlim(1, N_LLN_STEPS); ax.set_ylim(-2.4, 4.6)
    ax.set_xlabel(r"样本量 $n$（对数坐标）")
    ax.set_ylabel(r"累积样本均值 $\bar{X}_n$")
    ax.set_title(r"(c) 强大数定律：$\mathrm{Exp}(1)$ 全轨道 a.s. 锁死 $\mu=1$ vs $\mathrm{Cauchy}$ 崩盘")
    ax.legend(loc="upper right", fontsize=7.8, framealpha=0.95)

    # ---------- (d) Riesz 子列抽取实战 ----------
    ax = axes[1, 1]
    N_riesz = 127
    ns_r = np.arange(1, N_riesz + 1)
    # 完整序列的 L^2 范数平方 = P(|X_n| > 0.5) = 2^{-k}
    p_vals = np.array([1.0 / (1 << int(np.floor(np.log2(n)))) for n in ns_r])
    sub_idx = np.array([1 << k for k in range(0, 7)])  # n_k = 1, 2, 4, 8, 16, 32, 64
    sub_p = np.array([1.0 / (1 << k) for k in range(0, 7)])

    ax.semilogy(ns_r, p_vals, color=PALETTE["blue"], lw=2.3,
                label=r"全序列 $P(|X_n|>\frac{1}{2})=\mathbb{E}[X_n^2]=2^{-\lfloor\log_2 n\rfloor}$")
    ax.semilogy(sub_idx, sub_p, "o-", color=PALETTE["red"], lw=2.2, ms=7.0, zorder=6,
                label=r"Riesz 子列 $n_k = 2^k$：$P(|X_{n_k}|>\frac{1}{2}) = 2^{-k}$")

    # 阴影标出级数和发散 vs 收敛
    ax.annotate(
        "全序列尾概率之和：\n"
        r"$\sum_{n=1}^\infty P(|X_n|>\frac{1}{2}) = \sum_{k=0}^\infty 2^k\cdot 2^{-k} = \infty$" + "\n"
        "→ 无法触发第一 Borel-Cantelli，全序列处处不收敛！",
        xy=(48, 1.0 / 32.0), xytext=(22, 0.28), fontsize=8.0, color=PALETTE["blue"], fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.2),
        bbox=dict(boxstyle="round,pad=0.28", fc="#eff6ff", ec=PALETTE["blue"], alpha=0.95)
    )
    ax.annotate(
        "抽取 Riesz 加速子列 $n_k = 2^k$：\n"
        r"$\sum_{k=0}^\infty P(|X_{n_k}|>\frac{1}{2}) = \sum_{k=0}^\infty 2^{-k} = 2 < \infty$" + "\n"
        r"→ 触发第一 BC 引理 $\Rightarrow X_{n_k} \to 0\ (\mathrm{a.s.})$！",
        xy=(64, 1.0 / 64.0), xytext=(56, 0.0022), fontsize=7.9, color=PALETTE["red"], fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.2),
        bbox=dict(boxstyle="round,pad=0.26", fc="#fef2f2", ec=PALETTE["red"], alpha=0.95)
    )
    ax.set_xlim(1, N_riesz); ax.set_ylim(1.1e-3, 1.8)
    ax.set_xlabel(r"序号 $n$")
    ax.set_ylabel(r"出轨概率 $P(|X_n| > 1/2)$（对数坐标）")
    ax.set_title(r"(d) Riesz 子列定理：用 $2^{-k}$ 抽稀强行触发第一 Borel-Cantelli")
    ax.legend(loc="lower left", fontsize=8.0, framealpha=0.95)

    plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch38_convergence_modes_and_lln.png")
    plt.close(fig)


def make_figure_2(rng: np.random.Generator) -> None:
    """绘制配图 2：CLT 密度演化、Berry-Esseen 速率、Slutsky 学生化均值与 Delta 相变。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(14.4, 10.6))
    fig.suptitle("Ch 38 核心直觉（二）：中心极限定理、Berry-Esseen 速率、Slutsky 与 Delta 方法",
                 fontsize=14.5, fontweight="bold", y=0.985)

    # ---------- (a) 偏态 Exp(1) 标准化和 CLT 演化 ----------
    ax = axes[0, 0]
    zg = np.linspace(-3.8, 4.6, 500)
    # 精确标准化 Gamma(n, 1) 密度：Z_n = (S_n - n)/sqrt(n), S_n = n + sqrt(n)*z > 0
    for nv, col, ls in [(1, PALETTE["red"], ":"), (5, PALETTE["orange"], "-."),
                        (30, PALETTE["teal"], "--"), (200, PALETTE["blue"], "-")]:
        s_val = nv + np.sqrt(nv) * zg
        pdf_z = np.where(s_val > 0, np.sqrt(nv) * stats.gamma.pdf(s_val, a=nv, scale=1.0), 0.0)
        ax.plot(zg, pdf_z, color=col, ls=ls, lw=2.3, label=rf"$n={nv}$（偏度 $2/\sqrt{{n}}={2/np.sqrt(nv):.2f}$）")
        if nv == 200:
            # 叠加模拟直方图
            z_mc = (rng.gamma(nv, 1.0, size=N_CLT_SAMPLES) - nv) / np.sqrt(nv)
            ax.hist(z_mc, bins=65, range=(-3.8, 4.6), density=True, color=col, alpha=0.18)

    ax.plot(zg, stats.norm.pdf(zg), color=PALETTE["dark"], lw=2.2, ls=(0, (4, 2)),
            label=r"CLT 极限：标准正态 $\mathcal{N}(0, 1)$")
    ax.annotate(
        r"$n=1$ 时高度右偏且在 $z=-1$ 断崖截断，" + "\n"
        r"仅需 $n=30 \sim 200$ 即被 $\sqrt{n}$ 缩放揉成完美钟形！",
        xy=(0.0, 0.399), xytext=(1.15, 0.56), fontsize=8.1, fontweight="bold", color=PALETTE["dark"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["dark"], lw=1.2),
        bbox=dict(boxstyle="round,pad=0.28", fc="#f8fafc", ec=PALETTE["blue"], alpha=0.95)
    )
    ax.set_xlim(-3.8, 4.6); ax.set_ylim(0.0, 0.88)
    ax.set_xlabel(r"标准化和 $Z_n = \frac{S_n - n}{\sqrt{n}}$（i.i.d. $X_i \sim \mathrm{Exp}(1)$）")
    ax.set_ylabel("概率密度")
    ax.set_title(r"(a) 经典 CLT：高度偏态 $\mathrm{Exp}(1)$ 标准化和坍缩至 $\mathcal{N}(0,1)$")
    ax.legend(loc="upper right", fontsize=7.8, framealpha=0.95)

    # ---------- (b) Berry-Esseen O(n^{-1/2}) 收敛速率双对数图 ----------
    ax = axes[0, 1]
    n_be_list = np.array([2, 5, 10, 20, 50, 100, 250, 600], dtype=int)

    # 1. Exp(1): Exact Gamma CDF vs Normal CDF (零蒙特卡洛噪声！)
    # 精确三阶绝对中心矩 E[|X-1|^3] = int_0^1 (1-x)^3 e^{-x} dx + int_1^infty (x-1)^3 e^{-x} dx = 12/e - 2 ≈ 2.41455
    rho_exp = 12.0 / np.e - 2.0
    ks_exp = []
    xg_be = np.linspace(-5.5, 6.5, 4000)
    phi_be = stats.norm.cdf(xg_be)
    for nv in n_be_list:
        cdf_zn = stats.gamma.cdf(nv + np.sqrt(nv) * xg_be, a=nv, scale=1.0)
        ks_exp.append(float(np.max(np.abs(cdf_zn - phi_be))))

    # 2. Bernoulli(0.05): Exact Binomial CDF vs Normal CDF (零蒙特卡洛噪声！)
    p_b = 0.05
    sig_b = np.sqrt(p_b * (1.0 - p_b))
    rho_b = p_b * (1.0 - p_b) ** 3 + (1.0 - p_b) * p_b ** 3
    ratio_b = rho_b / (sig_b ** 3)
    ks_bern = []
    for nv in n_be_list:
        k_vals = np.arange(0, nv + 1)
        z_jumps = (k_vals - nv * p_b) / (sig_b * np.sqrt(nv))
        cdf_right = stats.binom.cdf(k_vals, nv, p_b)
        cdf_left = np.concatenate([[0.0], cdf_right[:-1]])
        phi_jumps = stats.norm.cdf(z_jumps)
        # 阶梯函数与连续函数最大差必在跳跃点左右极限处取得！
        err = float(max(np.max(np.abs(cdf_right - phi_jumps)), np.max(np.abs(cdf_left - phi_jumps))))
        ks_bern.append(err)

    # 3. Unif(-1, 1): 利用特征函数 Gil-Pelaez 反演（Ch 35）零噪声精确计算 CDF 偏差！
    # 对称分布 var = 1/3, phi_{Z_n}(t) = (sin(t*sqrt(3/n)) / (t*sqrt(3/n)))^n (实偶函数)
    # Gil-Pelaez: F_{Z_n}(x) = 1/2 + (1/pi) * int_0^infty [sin(t*x)/t] * phi_{Z_n}(t) dt
    t_gp = np.linspace(1e-5, 25.0, 2500)
    dt_gp = t_gp[1] - t_gp[0]
    w_gp = np.full_like(t_gp, dt_gp)
    w_gp[0] *= 0.5
    w_gp[-1] *= 0.5
    xg_u = np.linspace(0.0, 4.0, 400)  # 对称分布只需测 x >= 0
    phi_u_ref = stats.norm.cdf(xg_u)
    sin_tx_over_t = np.sin(np.outer(xg_u, t_gp)) / t_gp[None, :]
    ks_unif = []
    for nv in n_be_list:
        arg = t_gp * np.sqrt(3.0 / nv)
        phi_zn = (np.sin(arg) / arg) ** nv
        cdf_u = 0.5 + (1.0 / np.pi) * (sin_tx_over_t @ (phi_zn * w_gp))
        ks_unif.append(float(np.max(np.abs(cdf_u - phi_u_ref))))

    # 绘图
    ax.loglog(n_be_list, ks_bern, "s-", color=PALETTE["red"], lw=2.3, ms=5.8,
              label=rf"$\mathrm{{Bernoulli}}(0.05)$（$\rho/\sigma^3={ratio_b:.2f}$）")
    ax.loglog(n_be_list, BE_C_CONST * ratio_b / np.sqrt(n_be_list), "--", color=PALETTE["red"], lw=1.4, alpha=0.72,
              label=r"Berry-Esseen 上界（$\mathrm{Bern}(0.05)$）")

    ax.loglog(n_be_list, ks_exp, "o-", color=PALETTE["blue"], lw=2.3, ms=5.8,
              label=rf"$\mathrm{{Exp}}(1)$（$\rho/\sigma^3={rho_exp:.2f}$）")
    ax.loglog(n_be_list, BE_C_CONST * rho_exp / np.sqrt(n_be_list), "--", color=PALETTE["blue"], lw=1.4, alpha=0.72,
              label=r"Berry-Esseen 上界（$\mathrm{Exp}(1)$）")

    ax.loglog(n_be_list, ks_unif, "^-", color=PALETTE["green"], lw=2.2, ms=5.8,
              label=r"$\mathrm{Unif}(-1,1)$（对称无偏，实达 $O(n^{-1})$！）")

    # 斜率参考标尺
    n_ref = np.array([25.0, 250.0])
    ax.loglog(n_ref, 0.35 * (n_ref / 25.0) ** (-0.5), ":", color=PALETTE["dark"], lw=1.8,
              label=r"基准斜率 $O(n^{-1/2})$")

    ax.set_xlim(1.6, 800); ax.set_ylim(2e-5, 1.8)
    ax.set_xlabel(r"样本量 $n$（对数坐标）")
    ax.set_ylabel(r"最大 CDF 偏差 $\sup_x |F_{Z_n}(x) - \Phi(x)|$")
    ax.set_title(r"(b) Berry-Esseen 定理：$O(n^{-1/2})$ 速率与偏态因子 $\rho/\sigma^3$")
    ax.legend(loc="lower left", fontsize=7.6, framealpha=0.95)

    # ---------- (c) 例题 38.2 Slutsky 学生化均值 T_n ----------
    ax = axes[1, 0]
    X_sl = rng.exponential(scale=1.0, size=(N_CLT_SAMPLES, N_SLUTSKY))
    xbar_sl = X_sl.mean(axis=1)
    s_sl = X_sl.std(axis=1, ddof=1)
    t_sl = np.sqrt(N_SLUTSKY) * (xbar_sl - 1.0) / s_sl
    z_oracle = np.sqrt(N_SLUTSKY) * (xbar_sl - 1.0) / 1.0

    zg2 = np.linspace(-4.2, 4.2, 400)
    ax.hist(t_sl, bins=70, range=(-4.2, 4.2), density=True, color=PALETTE["teal"], alpha=0.45,
            edgecolor="white", lw=0.4, label=rf"未知 $\sigma$ 学生化 $T_n = \frac{{\sqrt{{n}}(\bar{{X}}_n-\mu)}}{{S_n}}$（$n={N_SLUTSKY}$）")
    # 核密度对比 oracle Z_n
    kde_z = stats.gaussian_kde(z_oracle)
    ax.plot(zg2, kde_z(zg2), color=PALETTE["orange"], lw=2.1, ls="--",
            label=r"已知真 $\sigma$ 的 $Z_n = \frac{\sqrt{n}(\bar{X}_n-\mu)}{\sigma}$")
    ax.plot(zg2, stats.norm.pdf(zg2), color=PALETTE["dark"], lw=2.4,
            label=r"Slutsky 理论极限 $\mathcal{N}(0, 1)$")

    ks_sl = stats.kstest(t_sl, "norm").statistic
    ax.annotate(
        r"Slutsky 替身定理威力：" + "\n"
        r"• $Z_n \to \mathcal{N}(0,1)$（依分布，CLT）" + "\n"
        r"• $S_n \to \sigma=1$（依概率，LLN+CMT）" + "\n"
        r"$\Rightarrow T_n = \frac{\sigma}{S_n}Z_n \to \mathcal{N}(0,1)$（依分布）！" + "\n"
        rf"实测 KS 误差仅 {ks_sl:.4f}",
        xy=(0.9, stats.norm.pdf(0.9)), xytext=(1.55, 0.25), fontsize=8.0, fontweight="bold",
        color=PALETTE["dark"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["teal"], lw=1.3),
        bbox=dict(boxstyle="round,pad=0.28", fc="#f0fdfa", ec=PALETTE["teal"], alpha=0.95)
    )
    ax.set_xlim(-4.2, 4.2); ax.set_ylim(0.0, 0.48)
    ax.set_xlabel(r"标准化统计量取值")
    ax.set_ylabel("概率密度")
    ax.set_title(r"(c) 例题 38.2：非正态 $\mathrm{Exp}(1)$ 下 Slutsky 学生化均值逼近 $\mathcal{N}(0,1)$")
    ax.legend(loc="upper left", fontsize=7.8, framealpha=0.95)

    # ---------- (d) 例题 38.3 一阶稳定方差变换 & 二阶 Delta 卡方相变 ----------
    ax = axes[1, 1]
    # 右半主展示二阶 Delta 卡方相变 + 内嵌展示一阶 Fisher 反正弦三曲线重合
    rad_bar = (2 * rng.binomial(N_DELTA, 0.5, size=N_CLT_SAMPLES) - N_DELTA) / N_DELTA
    w_chi2 = N_DELTA * (rad_bar ** 2)
    xw = np.linspace(0.03, 7.5, 400)
    ax.hist(w_chi2, bins=75, range=(0.0, 7.5), density=True, color=PALETTE["purple"], alpha=0.38,
            edgecolor="white", lw=0.4, label=rf"二阶 Delta：$n\bar{{X}}_n^2$（$\mu=0, n={N_DELTA}$）")
    ax.plot(xw, stats.chi2.pdf(xw, df=1), color=PALETTE["purple"], lw=2.5,
            label=r"二阶理论极限：$\sigma^2 \chi_1^2$（因 $h'(0)=0$！）")

    # 对比一阶未退化情形（mu = 1, h(x)=x^2 => sqrt(n)*(Xbar^2 - 1) -> N(0, 4*sigma^2)）
    xbar_mu1 = 1.0 + rad_bar
    u_norm = np.sqrt(N_DELTA) * (xbar_mu1 ** 2 - 1.0)
    xu = np.linspace(-6.0, 7.5, 400)
    ax.plot(xu, stats.norm.pdf(xu, loc=0.0, scale=2.0), color=PALETTE["orange"], lw=2.2, ls="--",
            label=r"对比一阶未退化：$\mu=1$ 时 $\sqrt{n}(\bar{X}_n^2-1)\to\mathcal{N}(0, 4)$（依分布）")

    # 嵌入式小图：Fisher 反正弦稳定方差变换在 p=0.1, 0.5, 0.85 三条密度完美重合于 N(0,1)
    inset = ax.inset_axes([0.48, 0.43, 0.49, 0.45])
    zi = np.linspace(-3.4, 3.4, 250)
    for p_v, col, ls in [(0.10, PALETTE["red"], "--"), (0.50, PALETTE["blue"], "-."), (0.85, PALETTE["green"], ":")]:
        ph = rng.binomial(N_DELTA, p_v, size=20000) / N_DELTA
        za = np.sqrt(N_DELTA) * (2.0 * np.arcsin(np.sqrt(ph)) - 2.0 * np.arcsin(np.sqrt(p_v)))
        inset.plot(zi, stats.gaussian_kde(za)(zi), color=col, ls=ls, lw=1.7, label=rf"$p={p_v:.2f}$")
    inset.plot(zi, stats.norm.pdf(zi), color=PALETTE["dark"], lw=1.6, label=r"$\mathcal{N}(0,1)$")
    inset.set_title(r"Fisher 稳定方差 $2\arcsin\sqrt{\hat{p}_n}$", fontsize=8.2, fontweight="bold")
    inset.set_xlim(-3.4, 3.4); inset.set_ylim(0, 0.47)
    inset.tick_params(labelsize=7.2)
    inset.legend(loc="upper right", fontsize=6.6, ncol=2, framealpha=0.92)

    ax.set_xlim(-4.2, 7.5); ax.set_ylim(0.0, 1.38)
    ax.set_xlabel(r"变换后统计量取值")
    ax.set_ylabel("概率密度")
    ax.set_title(r"(d) 例题 38.3：二阶 Delta 卡方相变（$h'(0)=0$）与 Fisher 稳定方差")
    ax.legend(loc="upper left", fontsize=7.6, framealpha=0.95)

    plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch38_clt_berry_esseen_and_delta.png")
    plt.close(fig)


def main() -> None:
    rng = np.random.default_rng(SEED)
    verify_symbolic_and_numeric(rng)
    make_figure_1(rng)
    make_figure_2(rng)
    print("Ch 38 全部符号校验、数值检验与高清配图生成完毕！")


if __name__ == "__main__":
    main()
