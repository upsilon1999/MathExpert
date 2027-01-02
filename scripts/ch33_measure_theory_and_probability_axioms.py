"""
第 33 章：测度论直觉与概率公理体系 — 符号/数值验证与高清可视化脚本

生成图像：
1. assets/ch33_riemann_vs_lebesgue_and_simple_approx.png
   - (a) Riemann 积分视角：沿定义域 x 轴等距横切竖直矩形
   - (b) Lebesgue 积分视角：沿值域 y 轴竖切水平高度层并聚合原像集合 E_k 测度
   - (c) 非负可测函数的二进简单阶梯函数单调递增逼近 s_n(x) ↑ f(x)
   - (d) Dirichlet 函数 1_Q：Riemann 上下和恒裂 (1 vs 0) vs Lebesgue 积分精准归零
2. assets/ch33_dct_fatou_and_radon_nikodym.png
   - (a) 例题 33.2 DCT 控制收敛实景：f_n(x) = n*sin(x/n)/(x(1+x^2)) 严受 g(x)=1/(1+x^2) 压制
   - (b) Fatou 严格不等号反例：h_n(x) = n^2 x e^{-nx} 面积趋于 1 却逐点归零（无 L^1 控制函数！）
   - (c) 例题 33.3(a) 混合概率测度 P = (2/3)Exp(1) + (1/3)delta_0 的 CDF 跳变与 Radon-Nikodym 导数
   - (d) 例题 33.3(b) Radon-Nikodym 导数 dP/dQ = 2e^{-x} 重加权与换测度期望蒙特卡洛检验

运行环境：conda activate mathexpert
"""

import numpy as np
import sympy as sp
from scipy import integrate
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from plot_style import apply_style, save_fig, PALETTE

# ===================== 可调参数区 =====================
RNG_SEED = 2027
MC_SAMPLES = 50000
# =====================================================


def bimodal_func(x: np.ndarray) -> np.ndarray:
    """光滑非负双峰测试函数（用于直观对比 Riemann 横切与 Lebesgue 竖切）。"""
    return 0.25 + 1.45 * np.exp(-18.0 * (x - 0.30) ** 2) + 1.05 * np.exp(-22.0 * (x - 0.74) ** 2)


def dyadic_simple_approx(y: np.ndarray, n: int) -> np.ndarray:
    """经典二进简单函数单调逼近 s_n(x) = sum_{k=0}^{n*2^n-1} (k/2^n) 1_{k/2^n <= y < (k+1)/2^n} + n 1_{y>=n}。"""
    step = 2.0 ** (-n)
    return np.minimum(np.floor(y / step) * step, float(n))


def run_symbolic_and_numeric_verifications() -> None:
    """运行本章核心例题与定理的 SymPy 符号与 SciPy/Monte Carlo 数值双校验。"""
    print("=" * 74)
    print("第 33 章：测度论直觉与概率公理体系 — 符号与数值验证")
    print("=" * 74)

    x, n_sym = sp.symbols("x n", positive=True)

    # 1. 例题 33.2(a)：DCT 检验 \int_0^\infty n*sin(x/n)/(x*(1+x^2)) dx -> pi/2
    exact_limit = sp.integrate(1 / (1 + x**2), (x, 0, sp.oo))
    print(f"[例题 33.2(a)] DCT 极限积分值 int_0^oo 1/(1+x^2) dx = {exact_limit} ≈ {float(exact_limit):.8f}")
    for nv in [1, 5, 20, 100]:
        # 分 [0, 1] 常规积分 + [1, oo) 正弦振荡加权积分，零警告且直达 15 位精度！
        v1, _ = integrate.quad(lambda t: nv * np.sin(t / nv) / (t * (1.0 + t**2)), 0.0, 1.0)
        v2, _ = integrate.quad(lambda t: nv / (t * (1.0 + t**2)), 1.0, np.inf, weight="sin", wvar=1.0 / nv)
        val_n = v1 + v2
        exact_n = (np.pi / 2.0) * nv * (1.0 - np.exp(-1.0 / nv))
        print(f"  n = {nv:3d}: 数值积分 = {val_n:.8f}（解析闭式 = {exact_n:.8f}, 距 pi/2 差 {abs(val_n - np.pi/2):.3e}）")

    # 2. 例题 33.2(b)：Fatou 严格不等号反例 h_n(x) = n^2 x e^{-nx} on [0, 1]
    int_hn = sp.simplify(sp.integrate(n_sym**2 * x * sp.exp(-n_sym * x), (x, 0, 1)))
    lim_int_hn = sp.limit(int_hn, n_sym, sp.oo)
    print(f"\n[例题 33.2(b)] Fatou 反例 h_n(x) = n^2 x e^(-nx) on [0, 1]:")
    print(f"  int_0^1 h_n(x) dx = {int_hn} -> {lim_int_hn}（而逐点极限恒为 0，积分 = 0 < 1！）")

    # 3. 例题 33.3(a)：混合分布 P = (2/3)Exp(1) + (1/3)delta_0 下 E_P[e^{-X}]
    ep_mix = sp.Rational(2, 3) * sp.integrate(sp.exp(-x) * sp.exp(-x), (x, 0, sp.oo)) + sp.Rational(1, 3) * sp.exp(0)
    print(f"\n[例题 33.3(a)] 混合测度 P = (2/3)Exp(1) + (1/3)delta_0:")
    print(f"  E_P[e^(-X)] = (2/3)*int_0^oo e^(-2x) dx + (1/3)*1 = {sp.simplify(ep_mix)} ≈ {float(ep_mix):.6f}")

    # 4. 例题 33.3(b)：Radon-Nikodym 导数 dP/dQ = 2e^{-x}（P=Exp(2), Q=Exp(1)）换测度期望验证
    # E_P[X] = int_0^oo x * 2 e^{-2x} dx == E_Q[X * (2 e^{-X})] = int_0^oo x * (2 e^{-x}) * e^{-x} dx
    ep_x_direct = sp.integrate(x * 2 * sp.exp(-2 * x), (x, 0, sp.oo))
    eq_rn = sp.integrate(x * (2 * sp.exp(-x)) * sp.exp(-x), (x, 0, sp.oo))
    rng = np.random.default_rng(RNG_SEED)
    q_samples = rng.exponential(scale=1.0, size=MC_SAMPLES)  # 从 Q = Exp(1) 采样！
    rn_weights = 2.0 * np.exp(-q_samples)                    # dP/dQ(X) = 2 e^{-X}
    mc_est = float(np.mean(q_samples * rn_weights))
    mc_norm = float(np.mean(rn_weights))                     # E_Q[dP/dQ] 理论上严格等于 1！
    print(f"\n[例题 33.3(b)] Radon-Nikodym 换测度检验（P=Exp(2), Q=Exp(1), dP/dQ=2e^-x）:")
    print(f"  解析：E_P[X] = {ep_x_direct}, E_Q[X * dP/dQ] = {eq_rn}")
    print(f"  蒙特卡洛（从 Q 采样 {MC_SAMPLES} 点）：E_Q[dP/dQ] = {mc_norm:.5f} (理论 1.0), "
          f"E_Q[X * dP/dQ] = {mc_est:.5f} (理论 0.5)")
    print("=" * 74)


def plot_riemann_vs_lebesgue_and_simple_approx() -> None:
    """绘制图 1：Riemann 横切 vs Lebesgue 竖切、二进简单逼近与 Dirichlet 不可积对比。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(15.0, 11.4))
    ax1, ax2, ax3, ax4 = axes.ravel()

    xg = np.linspace(0.0, 1.0, 600)
    yg = bimodal_func(xg)

    # ---------- (a) Riemann 视角：沿定义域 x 轴等距切分 ----------
    ax1.plot(xg, yg, color=PALETTE["dark"], linewidth=2.6, label=r"目标函数 $f(x)$（双峰光滑非负曲线）", zorder=5)
    n_riem = 10
    dx = 1.0 / n_riem
    for k in range(n_riem):
        x_l = k * dx
        x_r = (k + 1) * dx
        x_sub = np.linspace(x_l, x_r, 40)
        h_low = float(np.min(bimodal_func(x_sub)))
        rect = Rectangle((x_l, 0.0), dx, h_low, facecolor=PALETTE["blue"], edgecolor="#1e3a8a",
                         alpha=0.35, linewidth=1.2, zorder=3)
        ax1.add_patch(rect)
        ax1.axvline(x_l, color="#94a3b8", linestyle=":", linewidth=0.8, zorder=1)
    ax1.annotate(
        r"Riemann 积分思维（沿定义域 $x$ 轴切）：" + "\n"
        + r"把底边 $[0,1]$ 等宽切成 $n$ 份，$m_k \cdot \Delta x_k$" + "\n"
        + r"$\Rightarrow$ 一旦函数高频震荡跳变（如 Dirichlet），" + "\n"
        + r"每个小区间内上下确界差恒为 $1$，当场崩溃！",
        xy=(0.35, bimodal_func(np.array([0.35]))[0] * 0.80), xytext=(0.45, 1.72),
        fontsize=8.0, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax1.set_xlim(-0.02, 1.02); ax1.set_ylim(-0.08, 2.42)
    ax1.set_xlabel("$x \\in [0, 1]$（定义域等分切条）", fontsize=10.5)
    ax1.set_ylabel("$f(x)$", fontsize=10.5)
    ax1.legend(loc="upper left", fontsize=8.0, framealpha=0.95)
    ax1.set_title(r"(a) Riemann 积分：按位置（$x$ 轴）竖直切矩形", fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (b) Lebesgue 视角：沿值域 y 轴分层并聚拢原像集合 E_k ----------
    ax2.plot(xg, yg, color=PALETTE["dark"], linewidth=2.6, label=r"同一函数 $f(x)$", zorder=6)
    y_levels = [0.25, 0.55, 0.85, 1.15, 1.45, 1.75]
    band_cols = ["#93c5fd", "#6ee7b7", "#fcd34d", "#fca5a5", "#c4b5fd"]
    for idx_b in range(len(y_levels) - 1):
        y0, y1 = y_levels[idx_b], y_levels[idx_b + 1]
        col_b = band_cols[idx_b]
        ax2.axhline(y0, color="#64748b", linestyle="--", linewidth=0.9, alpha=0.75, zorder=2)
        mask = (yg >= y0) & (yg < y1)
        # 在曲线下方按水平阶梯填充所属高度层
        ax2.fill_between(xg, 0.0, y0, where=mask, color=col_b, alpha=0.45, zorder=3)
        # 特别高亮 y 轴水平切片在曲线上对应的区域
        ax2.fill_between(xg, y0, np.minimum(yg, y1), where=(yg >= y0), color=col_b, alpha=0.30, zorder=2)
        # 在底部 x 轴上用粗彩带标出原像集合 E_k = {x : y0 <= f(x) < y1}
        ax2.fill_between(xg, -0.11, -0.02, where=mask, color=col_b, edgecolor="#334155", linewidth=0.4, zorder=5)
    ax2.axhline(y_levels[-1], color="#64748b", linestyle="--", linewidth=0.9, alpha=0.75)
    ax2.annotate(
        r"Lebesgue 积分思维（沿值域 $y$ 轴分层）：" + "\n"
        + r"先把高度近似相同的点聚成原像集 $E_k=f^{-1}([y_{k-1},y_k))$，" + "\n"
        + r"再算 $\sum y_{k-1}\cdot \mu(E_k)$（像按面额数硬币！）" + "\n"
        + r"注意：同一色带 $E_k$ 可以由多段离散区间拼成！",
        xy=(0.74, 1.08), xytext=(0.38, 1.78),
        fontsize=7.9, fontweight="bold", color="#0f766e", zorder=10,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#f0fdfa", edgecolor=PALETTE["teal"], alpha=0.96),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["teal"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax2.text(0.50, -0.185, r"底部彩带 = 原像可测集 $E_k = \{x : y_{k-1} \leq f(x) < y_k\}$（同色归为一堆量总测度 $\mu(E_k)$！）",
             ha="center", va="center", fontsize=8.0, fontweight="bold", color=PALETTE["dark"])
    ax2.set_xlim(-0.02, 1.02); ax2.set_ylim(-0.26, 2.48)
    ax2.set_xlabel("$x \\in [0, 1]$", fontsize=10.5)
    ax2.set_ylabel("$y$（值域等高分层）", fontsize=10.5)
    ax2.legend(loc="upper left", fontsize=8.0, framealpha=0.95)
    ax2.set_title(r"(b) Lebesgue 积分：按高度（$y$ 轴）分层聚拢原像测度", fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (c) 二进简单阶梯函数单调递增逼近 s_n(x) ↑ f(x) ----------
    ax3.plot(xg, yg, color=PALETTE["dark"], linewidth=2.6, label=r"目标非负可测函数 $f(x)$", zorder=6)
    for n_step, col, ls in [(1, PALETTE["orange"], "--"), (2, PALETTE["teal"], "-."), (3, PALETTE["blue"], "-")]:
        sn = dyadic_simple_approx(yg, n_step)
        ax3.step(xg, sn, where="mid", color=col, linestyle=ls, linewidth=1.9, alpha=0.92,
                 label=rf"简单函数 $s_{n_step}(x)$（值域步长 $2^{{-{n_step}}}={2**(-n_step):.3f}$）")
    ax3.annotate(
        r"二进阶梯单调逼近定理：" + "\n"
        + r"$0 \leq s_1(x) \leq s_2(x) \leq \cdots \uparrow f(x)$" + "\n"
        + r"且 $\int f\,d\mu = \lim_{n\to\infty}\int s_n\,d\mu$（MCT）！",
        xy=(0.30, dyadic_simple_approx(bimodal_func(np.array([0.30])), 3)[0]), xytext=(0.51, 1.82),
        fontsize=8.1, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.4, connectionstyle="arc3,rad=0.16"),
    )
    ax3.set_xlim(-0.02, 1.02); ax3.set_ylim(-0.05, 2.48)
    ax3.set_xlabel("$x \\in [0, 1]$", fontsize=10.5); ax3.set_ylabel("$s_n(x)$", fontsize=10.5)
    ax3.legend(loc="upper left", fontsize=7.9, framealpha=0.95)
    ax3.set_title(r"(c) 非负可测函数的简单函数单调逼近构造 $s_n \uparrow f$", fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (d) Dirichlet 函数 1_Q：Riemann 崩溃 vs Lebesgue 精准归零 ----------
    # 收集 [0, 1] 中所有分母 <= 28 的既约有理数可视化
    rats = sorted({p / q for q in range(1, 29) for p in range(0, q + 1)})
    rats = np.array(rats)
    # 画背景红框代表 Riemann 上和 = 1（死活包住顶盖），底线蓝代表下和 = 0
    ax4.axhspan(0.0, 1.0, color=PALETTE["red"], alpha=0.08, label=r"Riemann 上和 $U(f,P) \equiv 1$ vs 下和 $L(f,P) \equiv 0$（不可积！）")
    ax4.plot([0.0, 1.0], [0.0, 0.0], color=PALETTE["blue"], linewidth=3.2, label=r"无理数集 $[0,1]\setminus\mathbb{Q}$：取 $0$，测度 $\lambda = 1$")
    ax4.vlines(rats, 0.0, 1.0, color=PALETTE["red"], linewidth=0.55, alpha=0.45)
    ax4.scatter(rats, np.ones_like(rats), s=14, color=PALETTE["red"], zorder=5,
                label=r"有理数集 $\mathbb{Q}\cap[0,1]$：取 $1$，可数集测度 $\lambda(\mathbb{Q}) = 0$！")
    ax4.annotate(
        r"跨章闭环 Ch 08 悬案（Dirichlet 函数）：" + "\n"
        + r"• Riemann 切 $x$ 轴：每块含理/无理点 $\Rightarrow$ 不可积！" + "\n"
        + r"• Lebesgue 切 $y$ 轴：仅两层值域 $0$ 与 $1$：" + "\n"
        + r"  $\int_{[0,1]} \mathbf{1}_{\mathbb{Q}}\,d\lambda = 1\cdot\lambda(\mathbb{Q}\cap[0,1]) + 0\cdot 1 = \mathbf{0}$！",
        xy=(0.50, 1.0), xytext=(0.06, 0.34),
        fontsize=8.1, fontweight="bold", color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#ffffff", edgecolor=PALETTE["red"], alpha=0.96),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax4.set_xlim(-0.02, 1.02); ax4.set_ylim(-0.12, 1.48)
    ax4.set_xlabel("$x \\in [0, 1]$（示意：分母 $\\leq 28$ 的有理点脉冲）", fontsize=10.5)
    ax4.set_ylabel(r"$\mathbf{1}_{\mathbb{Q}}(x)$", fontsize=10.5)
    ax4.legend(loc="upper center", fontsize=7.6, framealpha=0.96)
    ax4.set_title(r"(d) Dirichlet 函数 $\mathbf{1}_{\mathbb{Q}}$：Riemann 崩溃 vs Lebesgue 归零", fontsize=11.0, fontweight="bold", pad=8)

    fig.suptitle(r"第 33 章核心直觉（一）：Riemann 横切 vs Lebesgue 竖切、阶梯逼近与 Dirichlet 闭环",
                 fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch33_riemann_vs_lebesgue_and_simple_approx.png")
    plt.close(fig)


def plot_dct_fatou_and_radon_nikodym() -> None:
    """绘制图 2：DCT 控制收敛、Fatou 严格不等式反例、混合分布测度与 Radon-Nikodym 换测度重加权。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(15.0, 11.4))
    ax1, ax2, ax3, ax4 = axes.ravel()

    # ---------- (a) 例题 33.2(a)：DCT 控制收敛实景 ----------
    xd = np.linspace(1e-4, 6.0, 600)
    g_dom = 1.0 / (1.0 + xd ** 2)
    ax1.plot(xd, g_dom, color=PALETTE["red"], linewidth=2.8, linestyle="--",
             label=r"$L^1$ 控制天花板 $g(x) = \frac{1}{1+x^2}$（$\int_0^\infty g = \frac{\pi}{2} < \infty$）", zorder=6)
    ax1.fill_between(xd, 0.0, g_dom, color=PALETTE["red"], alpha=0.09)
    for nv, col, ls in [(1, PALETTE["gray"], ":"), (2, PALETTE["orange"], "-."),
                        (5, PALETTE["teal"], "--"), (20, PALETTE["blue"], "-")]:
        fn = nv * np.sin(xd / nv) / (xd * (1.0 + xd ** 2))
        ax1.plot(xd, fn, color=col, linestyle=ls, linewidth=2.1,
                 label=rf"$f_{{{nv}}}(x) = \frac{{{nv}\sin(x/{nv})}}{{x(1+x^2)}}$（严格 $|f_n| \leq g$！）")
    ax1.axhline(0.0, color="#94a3b8", linewidth=1.0, linestyle=":")
    ax1.annotate(
        r"控制收敛定理（DCT）护航：" + "\n"
        + r"所有 $f_n(x)$ 被同一个可积天花板 $g(x)$ 牢牢压住，" + "\n"
        + r"质量无法逃往无穷远或挤成尖峰 $\Rightarrow$" + "\n"
        + r"$\lim_{n\to\infty}\int_0^\infty f_n\,dx = \int_0^\infty \frac{dx}{1+x^2} = \frac{\pi}{2}$！",
        xy=(1.0, 0.5), xytext=(1.95, 0.42),
        fontsize=8.1, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax1.set_xlim(0.0, 6.0); ax1.set_ylim(-0.18, 1.25)
    ax1.set_xlabel("$x \\in (0, \\infty)$", fontsize=10.5); ax1.set_ylabel("$f_n(x)$", fontsize=10.5)
    ax1.legend(loc="upper right", fontsize=7.6, framealpha=0.95)
    ax1.set_title(r"(a) 例题 33.2(a)：控制收敛定理（DCT）的 $L^1$ 天花板护盾", fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (b) 例题 33.2(b)：Fatou 严格不等号反例 h_n(x) = n^2 x e^{-nx} ----------
    xf = np.linspace(0.0, 1.0, 800)
    for nv, col in zip([4, 10, 25, 60], [PALETTE["blue"], PALETTE["teal"], PALETTE["orange"], PALETTE["red"]]):
        hn = (nv ** 2) * xf * np.exp(-nv * xf)
        area_n = 1.0 - (nv + 1.0) * np.exp(-nv)
        ax2.plot(xf, hn, color=col, linewidth=2.3,
                 label=rf"$h_{{{nv}}}(x)={nv}^2 x e^{{-{nv}x}}$（面积 $\int_0^1 h_n = {area_n:.4f}$）")
        ax2.fill_between(xf, 0.0, hn, color=col, alpha=0.10)
    ax2.plot(xf, np.zeros_like(xf), "--", color=PALETTE["dark"], linewidth=2.2,
             label=r"逐点极限 $h(x) = \lim_{n\to\infty} h_n(x) \equiv 0$（面积 $= 0$！）")
    ax2.annotate(
        r"无 $L^1$ 控制函数时的经典翻车：" + "\n"
        + r"峰值高度 $h_n(1/n) = n/e \to +\infty$，" + "\n"
        + r"总面积 $1$ 全逃进了原点 $0^+$ 缝隙里！" + "\n"
        + r"验证 Fatou 严格不等式：" + "\n"
        + r"$0 = \int_0^1 \liminf h_n < \liminf \int_0^1 h_n = 1$！",
        xy=(1.0 / 60.0, 60.0 / np.e), xytext=(0.25, 11.2),
        fontsize=8.1, fontweight="bold", color=PALETTE["red"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5, connectionstyle="arc3,rad=0.14"),
    )
    ax2.set_xlim(-0.02, 0.72); ax2.set_ylim(-0.6, 25.0)
    ax2.set_xlabel("$x \\in [0, 1]$（放大至 $[0, 0.72]$ 展示尖峰逃逸）", fontsize=10.5); ax2.set_ylabel("$h_n(x)$", fontsize=10.5)
    ax2.legend(loc="upper right", fontsize=7.8, framealpha=0.95)
    ax2.set_title(r"(b) 例题 33.2(b)：缺 $L^1$ 控制函数与 Fatou 严格不等式实景", fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (c) 例题 33.3(a)：混合概率测度 P = (2/3)Exp(1) + (1/3)delta_0 ----------
    xm_neg = np.linspace(-0.8, 0.0, 120)
    xm_pos = np.linspace(0.0, 4.0, 400)
    cdf_pos = (1.0 / 3.0) + (2.0 / 3.0) * (1.0 - np.exp(-xm_pos))
    pdf_pos = (2.0 / 3.0) * np.exp(-xm_pos)

    ax3.plot(xm_neg, np.zeros_like(xm_neg), color=PALETTE["blue"], linewidth=2.6, label=r"混合分布 CDF $F_P(x) = P((-\infty, x])$")
    ax3.plot(xm_pos, cdf_pos, color=PALETTE["blue"], linewidth=2.6)
    ax3.scatter([0.0], [0.0], s=60, facecolors="white", edgecolors=PALETTE["blue"], linewidth=1.8, zorder=7)
    ax3.scatter([0.0], [1.0 / 3.0], s=65, color=PALETTE["blue"], zorder=7)
    ax3.vlines([0.0], 0.0, 1.0 / 3.0, colors=PALETTE["blue"], linestyles=":", linewidth=1.8)

    # 叠画关于参考测度 nu = lambda + delta_0 的 Radon-Nikodym 导数 dP/dnu
    ax3.plot(xm_pos, pdf_pos, "--", color=PALETTE["orange"], linewidth=2.4,
             label=r"连续部分密度 $\frac{dP}{d\nu}(x)=\frac{2}{3}e^{-x}$（$x > 0$，关于 $\lambda$）")
    ax3.vlines([0.0], 0.0, 1.0 / 3.0, colors=PALETTE["red"], linewidth=5.0, alpha=0.88,
               label=r"离散原子质量 $\frac{dP}{d\nu}(0)=\frac{1}{3}$（$x = 0$，关于 $\delta_0$！）", zorder=8)
    ax3.scatter([0.0], [1.0 / 3.0], s=85, color=PALETTE["red"], edgecolor="white", linewidth=1.0, zorder=9)
    ax3.annotate(
        r"原点 $x=0$ 藏着 $\frac{1}{3}$ 离散质量（$P \not\ll \lambda$！）" + "\n"
        + r"但换参考测度 $\nu = \lambda + \delta_0$ 后 $P \ll \nu$，" + "\n"
        + r"Radon-Nikodym 导数一举统一连续与离散！",
        xy=(0.0, 1.0 / 3.0), xytext=(0.75, 0.34),
        fontsize=8.0, fontweight="bold", color=PALETTE["red"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5, connectionstyle="arc3,rad=-0.16"),
    )
    ax3.set_xlim(-0.65, 3.8); ax3.set_ylim(-0.06, 1.28)
    ax3.set_xlabel("$x$", fontsize=10.5); ax3.set_ylabel("CDF / Radon-Nikodym 导数值", fontsize=10.5)
    ax3.legend(loc="upper right", fontsize=7.6, framealpha=0.95)
    ax3.set_title(r"(c) 例题 33.3(a)：混合测度 $P = \frac{2}{3}\mathrm{Exp}(1)+\frac{1}{3}\delta_0$ 统一表示", fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (d) 例题 33.3(b)：Radon-Nikodym 导数 dP/dQ = 2e^{-x} 测度重加权 ----------
    xr = np.linspace(0.0, 3.5, 500)
    q_pdf = np.exp(-xr)
    p_pdf = 2.0 * np.exp(-2.0 * xr)
    rn_ratio = 2.0 * np.exp(-xr)  # dP/dQ(x) = p(x)/q(x) = 2 e^{-x}

    ax4.plot(xr, q_pdf, color=PALETTE["blue"], linewidth=2.4, label=r"参考测度 $Q=\mathrm{Exp}(1)$ 密度 $q(x)=e^{-x}$")
    ax4.plot(xr, p_pdf, color=PALETTE["green"], linewidth=2.6, label=r"目标测度 $P=\mathrm{Exp}(2)$ 密度 $p(x)=2e^{-2x}$")
    ax4.plot(xr, rn_ratio, "--", color=PALETTE["purple"], linewidth=2.5,
             label=r"Radon-Nikodym 导数 $\frac{dP}{dQ}(x) = \frac{p(x)}{q(x)} = 2e^{-x}$")
    ax4.axhline(1.0, color=PALETTE["gray"], linestyle=":", linewidth=1.3)
    x_cross = np.log(2.0)
    ax4.axvline(x_cross, color=PALETTE["gray"], linestyle=":", linewidth=1.3)
    ax4.fill_between(xr, q_pdf, p_pdf, where=(xr <= x_cross), color=PALETTE["green"], alpha=0.14)
    ax4.fill_between(xr, p_pdf, q_pdf, where=(xr >= x_cross), color=PALETTE["blue"], alpha=0.12)
    ax4.scatter([x_cross], [1.0], s=70, color=PALETTE["purple"], edgecolor="white", linewidth=1.1, zorder=7)
    ax4.annotate(
        r"临界点 $x = \ln 2 \approx 0.693$：$\frac{dP}{dQ} = 1$" + "\n"
        + r"• $x < \ln 2$：放大权重（$\frac{dP}{dQ} > 1$）" + "\n"
        + r"• $x > \ln 2$：压低权重（$\frac{dP}{dQ} < 1$）" + "\n"
        + r"换测度公式：$\mathbb{E}_P[g] = \mathbb{E}_Q\!\left[g\cdot\frac{dP}{dQ}\right]$",
        xy=(x_cross, 1.0), xytext=(1.15, 0.85),
        fontsize=8.0, fontweight="bold", color=PALETTE["purple"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#faf5ff", edgecolor=PALETTE["purple"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["purple"], lw=1.4, connectionstyle="arc3,rad=-0.12"),
    )
    ax4.set_xlim(0.0, 3.5); ax4.set_ylim(-0.06, 2.38)
    ax4.set_xlabel("$x \\in [0, \\infty)$", fontsize=10.5); ax4.set_ylabel("密度 / 导数比值", fontsize=10.5)
    ax4.legend(loc="upper right", fontsize=7.8, framealpha=0.95)
    ax4.set_title(r"(d) 例题 33.3(b)：Radon-Nikodym 导数 $\frac{dP}{dQ}$ 的测度重加权本质", fontsize=11.0, fontweight="bold", pad=8)

    fig.suptitle(r"第 33 章核心直觉（二）：控制收敛定理、Fatou 引理与 Radon-Nikodym 导数",
                 fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch33_dct_fatou_and_radon_nikodym.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_riemann_vs_lebesgue_and_simple_approx()
    plot_dct_fatou_and_radon_nikodym()
