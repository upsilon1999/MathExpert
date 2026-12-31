"""
第 08 章配套脚本：Darboux 上下和双向夹逼、微积分基本定理（FTC I）前沿推进几何、
反常积分 1/x^p 双向临界分水岭、Dirichlet 积分条件收敛，以及 Wallis 乘积闭环 Stirling 常数 √(2π)。

生成图像：
1. assets/ch08_darboux_and_ftc.png
   - 左图：Darboux 上和 U(f, P) 与下和 L(f, P) 的双向矩形夹逼（直观展示上下夹缝 U - L -> 0）
   - 右图：微积分基本定理（FTC I）的前沿面积增量 ΔF = ∫_x^{x+h} f(t)dt ≈ f(x)·h 几何直觉
2. assets/ch08_improper_p_and_dirichlet.png
   - 左图：反常积分 1/x^p 在奇点 (0, 1]（p<1 收敛）与无穷远 [1, ∞)（p>1 收敛）的镜像临界曲线
   - 右图：Dirichlet 积分 ∫_0^R sin(x)/x dx 震荡收敛至 π/2 vs 绝对值积分 ∫_0^R |sin x|/x dx 发散至 +∞

终端输出：
- 使用 SymPy、NumPy 与 SciPy 验证：
  1. Darboux 上下和随分割数 N 加密以 O(1/N) 精准夹逼真实定积分；
  2. SymPy 符号积分校验分部积分回环例题、半圆三角换元与双端混合反常积分 ∫_0^∞ ln(1+x)/x^(3/2) dx；
  3. Wallis 乘积逼近 √π 与 Stirling 常数 a_n = n!/(√n (n/e)^n) 单调递减精准逼近 √(2π)（正式闭环 Ch 03！）；
  4. Dirichlet 积分条件收敛（Si(R) -> π/2）与绝对值积分受调和级数 (2/π)H_n 托底发散验证。
"""

import math
import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import sympy as sp
from scipy import integrate, special

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
DARBOUX_A = 0.2            # 图 1 左图：积分左端点 a
DARBOUX_B = 2.8            # 图 1 左图：积分右端点 b
DARBOUX_N = 8              # 图 1 左图：可视化展示的等分矩形个数 N（可改为 16、32 观察夹缝缩窄！）
FTC_X = 1.65               # 图 1 右图：累积面积前沿位置 x
FTC_H = 0.36               # 图 1 右图：向右推进的小步长 h
DIRICHLET_R_MAX = 36.0     # 图 2 右图：Dirichlet 积分上限 R 展示范围
# ==============================================================================


def _demo_integrand(x: np.ndarray | float) -> np.ndarray | float:
    """图 1 所用的光滑正函数 f(x) = 0.28 x^2 + 0.55 sin(1.5x) + 0.95。"""
    return 0.28 * x ** 2 + 0.55 * np.sin(1.5 * x) + 0.95


def _darboux_sums(func, a: float, b: float, n_bins: int, samples_per_bin: int = 80) -> tuple[float, float, np.ndarray, np.ndarray, np.ndarray]:
    """计算 n_bins 等分分割下的 Darboux 下和 L(f, P) 与上和 U(f, P)。"""
    edges = np.linspace(a, b, n_bins + 1)
    dx = (b - a) / n_bins
    lows = np.empty(n_bins)
    highs = np.empty(n_bins)
    for i in range(n_bins):
        sub = np.linspace(edges[i], edges[i + 1], samples_per_bin)
        vals = func(sub)
        lows[i] = float(np.min(vals))
        highs[i] = float(np.max(vals))
    lower_sum = float(np.sum(lows) * dx)
    upper_sum = float(np.sum(highs) * dx)
    return lower_sum, upper_sum, edges, lows, highs


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 08 章 Darboux 夹逼、FTC/分部积分、Wallis-Stirling √(2π) 闭环与反常积分验证。"""
    print("=" * 78)
    print("第 08 章核心数学命题：SymPy 符号与 NumPy / SciPy 数值验证")
    print("=" * 78)

    # 1. Darboux 上下和夹逼验证
    exact_val, _ = integrate.quad(_demo_integrand, DARBOUX_A, DARBOUX_B, epsabs=1e-13, epsrel=1e-13)
    print(f"[1] Darboux 上下和双向夹逼验证（真实积分值 = {exact_val:.10f}）:")
    for n_bins in [8, 32, 128, 512]:
        low_s, up_s, _, _, _ = _darboux_sums(_demo_integrand, DARBOUX_A, DARBOUX_B, n_bins)
        print(f"    N={n_bins:>3d}: L(f,P) = {low_s:.8f} <= I <= U(f,P) = {up_s:.8f} | 夹缝 U - L = {up_s - low_s:.6f}")

    # 2. SymPy 符号积分检验经典例题与反常积分
    x, a = sp.symbols("x a", real=True, positive=True)
    int_ibp = sp.simplify(sp.integrate(sp.exp(x) * sp.sin(x), (x, 0, sp.pi)))
    int_semicircle = sp.simplify(sp.integrate(sp.sqrt(a ** 2 - x ** 2), (x, -a, a)))
    int_mixed = sp.simplify(sp.integrate(sp.log(1 + x) / x ** sp.Rational(3, 2), (x, 0, sp.oo)))
    int_dirichlet = sp.integrate(sp.sin(x) / x, (x, 0, sp.oo))
    print("\n[2] SymPy 经典定积分与反常积分符号验证:")
    print(f"    回环分部积分 ∫_0^π e^x sin(x) dx          = {int_ibp}  (≈ {float(int_ibp):.8f})")
    print(f"    三角换元半圆 ∫_-a^a √(a^2 - x^2) dx       = {int_semicircle}")
    print(f"    双端混合反常 ∫_0^∞ ln(1+x)/x^(3/2) dx     = {int_mixed}  (≈ {float(int_mixed):.8f})")
    print(f"    Dirichlet 反常积分 ∫_0^∞ sin(x)/x dx      = {int_dirichlet}  (≈ {float(int_dirichlet):.8f})")

    # 3. Wallis 乘积与第 03 章 Stirling 精确常数 √(2π) 跨章闭环数值验证
    print(f"\n[3] Wallis 乘积与 Stirling 常数 √(2π) = {math.sqrt(2 * math.pi):.10f} 闭环验证:")
    # 用对数 Gamma（math.lgamma）精确避免大阶乘溢出
    for m in [10, 100, 1000, 10000]:
        # log(2^(2m) * (m!)^2 / ((2m)! * sqrt(m))) -> log(sqrt(pi))
        log_wallis = 2 * m * math.log(2.0) + 2 * math.lgamma(m + 1) - math.lgamma(2 * m + 1) - 0.5 * math.log(m)
        wallis_val = math.exp(log_wallis)
        # a_m = m! / (sqrt(m) * (m/e)^m) -> sqrt(2*pi)
        log_am = math.lgamma(m + 1) - (m + 0.5) * math.log(m) + m
        am_val = math.exp(log_am)
        print(f"    m={m:>5d}: Wallis 比值 = {wallis_val:.8f} (√π={math.sqrt(math.pi):.8f}) | "
              f"Stirling a_m = {am_val:.8f} (偏差 {am_val - math.sqrt(2 * math.pi):.2e})")

    # 4. Dirichlet 绝对值积分下界 (2/π) H_n 发散验证
    print("\n[4] Dirichlet 积分条件收敛 vs 绝对值积分受调和级数托底发散:")
    for n_pi in [5, 20, 50]:
        R = n_pi * math.pi
        si_val, _ = special.sici(R)
        # 分段精确积分 ∫_0^{nπ} |sin x|/x dx，避免高频振荡 quad 失准
        abs_int = sum(
            integrate.quad(lambda t: abs(math.sin(t)) / t, (k - 1) * math.pi, k * math.pi)[0]
            for k in range(1, n_pi + 1)
        )
        harm_lb = (2.0 / math.pi) * sum(1.0 / k for k in range(1, n_pi + 1))
        print(f"    R={n_pi:>2d}π: ∫sin(x)/x = {si_val:.6f} (逼近 π/2={math.pi/2:.6f}) | "
              f"∫|sin x|/x = {abs_int:.6f} >= (2/π)H_{n_pi} = {harm_lb:.6f}")
    print("=" * 78)


def plot_darboux_and_ftc() -> None:
    """绘制图 1：Darboux 上下和双向夹逼 + 微积分基本定理（FTC I）前沿增量几何。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 5.9))

    # ---------- 左图：Darboux 上和 U(f, P) 与下和 L(f, P) ----------
    xs = np.linspace(DARBOUX_A, DARBOUX_B, 500)
    ys = _demo_integrand(xs)
    low_s, up_s, edges, lows, highs = _darboux_sums(_demo_integrand, DARBOUX_A, DARBOUX_B, DARBOUX_N)
    low_64, up_64, _, _, _ = _darboux_sums(_demo_integrand, DARBOUX_A, DARBOUX_B, 64)
    dx = (DARBOUX_B - DARBOUX_A) / DARBOUX_N
    exact_val, _ = integrate.quad(_demo_integrand, DARBOUX_A, DARBOUX_B)

    # 先画上下夹缝（U - L：高度 highs - lows，底边 lows）与下和矩形（高度 lows）
    ax1.bar(edges[:-1], lows, width=dx, align="edge", color=PALETTE["blue"], alpha=0.28,
            edgecolor=PALETTE["blue"], linewidth=1.1, zorder=2,
            label=rf"Darboux 下和 $L(f, P) = \sum m_i \Delta x_i \approx {low_s:.3f}$")
    ax1.bar(edges[:-1], highs - lows, bottom=lows, width=dx, align="edge", color=PALETTE["orange"], alpha=0.35,
            edgecolor=PALETTE["orange"], linewidth=1.2, hatch="///", zorder=3,
            label=rf"上下差值夹缝 $U - L = \sum (M_i - m_i)\Delta x_i \approx {up_s - low_s:.3f}$")
    ax1.plot(xs, ys, color=PALETTE["dark"], linewidth=2.6, zorder=5,
             label=rf"$f(x)$（真实积分 $\int_a^b f = {exact_val:.3f}$）")

    # 重点标注第 6 个小区间上的 M_i 与 m_i
    idx_hi = 5
    xc_box = edges[idx_hi] + 0.5 * dx
    ax1.annotate(
        rf"第 {idx_hi+1} 小段 $[x_{idx_hi}, x_{idx_hi+1}]$：" + "\n" +
        r"顶边 $M_i = \sup f$，底边 $m_i = \inf f$" + "\n" +
        r"加细分割 $\Rightarrow$ 橙色夹缝面积 $\to 0$！",
        xy=(xc_box, 0.5 * (lows[idx_hi] + highs[idx_hi])), xytext=(0.32, 2.38),
        arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.6),
        fontsize=8.2, color=PALETTE["dark"], linespacing=1.36,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#fff8ee", edgecolor=PALETTE["orange"], alpha=0.95)
    )
    ax1.text(
        1.52, 0.42,
        rf"加密收敛对照：" + "\n" +
        rf"$N = {DARBOUX_N}$：$U - L = {up_s - low_s:.3f}$" + "\n" +
        rf"$N = 64$：$U - L = {up_64 - low_64:.3f}$",
        ha="center", va="center", fontsize=8.3, color=PALETTE["blue"], fontweight="bold", linespacing=1.36,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f2f7fd", edgecolor=PALETTE["blue"], alpha=0.95)
    )

    ax1.set_xlim(0.05, 2.95)
    ax1.set_ylim(0.0, 3.85)
    ax1.set_xlabel(r"分割区间 $x \in [0.2,\; 2.8]$（当前 $N = 8$ 等分）")
    ax1.set_ylabel("函数值 $f(x)$")
    ax1.set_title(r"Darboux 上下和的双向夹逼：夹缝可任意小 $\Leftrightarrow$ Riemann 可积", fontsize=10.9, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=7.8, framealpha=0.95)

    # ---------- 右图：微积分基本定理（FTC I）前沿推进直觉 ----------
    x_ftc = np.linspace(0.0, 2.95, 500)
    y_ftc = _demo_integrand(x_ftc)
    ax2.plot(x_ftc, y_ftc, color=PALETTE["dark"], linewidth=2.6, zorder=5, label=r"连续被积函数 $f(t)$")

    # 已累积面积 F(x) = ∫_a^x f(t)dt（蓝）与前沿增量 ΔF = ∫_x^{x+h} f(t)dt（绿）
    x_cum = np.linspace(DARBOUX_A, FTC_X, 300)
    x_strip = np.linspace(FTC_X, FTC_X + FTC_H, 120)
    y_strip = _demo_integrand(x_strip)
    m_h, M_h = float(np.min(y_strip)), float(np.max(y_strip))
    fx_val = float(_demo_integrand(FTC_X))

    ax2.fill_between(x_cum, 0.0, _demo_integrand(x_cum), color=PALETTE["blue"], alpha=0.22, zorder=2,
                     label=r"已累积面积 $F(x) = \int_a^x f(t)\,dt$")
    ax2.fill_between(x_strip, 0.0, y_strip, color=PALETTE["green"], alpha=0.38, zorder=3,
                     label=r"前沿增量 $\Delta F = F(x+h) - F(x) = \int_x^{x+h} f(t)\,dt$")

    # 画出夹逼前沿窄条的 m_h 与 M_h 矩形边框
    ax2.plot([FTC_X, FTC_X + FTC_H, FTC_X + FTC_H, FTC_X, FTC_X], [0, 0, M_h, M_h, 0],
             color=PALETTE["red"], linestyle="--", linewidth=1.6, zorder=6,
             label=r"窄条上下夹逼：$m_h \cdot h \leq \Delta F \leq M_h \cdot h$")
    ax2.axhline(m_h, xmin=(FTC_X - 0.0) / 2.95, xmax=(FTC_X + FTC_H) / 2.95,
                color=PALETTE["red"], linestyle=":", linewidth=1.6, zorder=6)
    ax2.scatter([FTC_X], [fx_val], color=PALETTE["green"], s=85, edgecolor="white", linewidth=1.0, zorder=8)
    ax2.axvline(FTC_X, color=PALETTE["green"], linestyle=":", linewidth=1.3, alpha=0.8)

    # 底端标尺显示宽度 h
    ax2.annotate("", xy=(FTC_X + FTC_H, 0.20), xytext=(FTC_X, 0.20),
                 arrowprops=dict(arrowstyle="<->", color=PALETTE["green"], lw=2.0))
    ax2.text(FTC_X + 0.5 * FTC_H, 0.28, r"步长 $h$", ha="center", va="bottom",
             fontsize=8.6, color=PALETTE["green"], fontweight="bold")
    ax2.text(0.5 * (DARBOUX_A + FTC_X), 0.72, r"面积 $F(x)$", ha="center", va="center",
             fontsize=10.5, color=PALETTE["blue"], fontweight="bold")

    ax2.annotate(
        r"前沿水柱高度 $f(x)$！" + "\n" +
        r"$\frac{F(x+h) - F(x)}{h} \in [m_h,\; M_h]$" + "\n" +
        r"当 $h \to 0$ 且 $f$ 在 $x$ 连续：" + "\n" +
        r"$m_h,\; M_h \to f(x) \;\Rightarrow\; F'(x) = f(x)$！",
        xy=(FTC_X + 0.04, fx_val + 0.05), xytext=(0.24, 2.28),
        arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=1.6),
        fontsize=8.3, color=PALETTE["dark"], linespacing=1.38,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#f4fbf4", edgecolor=PALETTE["green"], alpha=0.95)
    )

    ax2.set_xlim(0.0, 2.95)
    ax2.set_ylim(0.0, 3.85)
    ax2.set_xlabel("积分变量 $t$")
    ax2.set_ylabel("被积函数 $f(t)$")
    ax2.set_title("微积分基本定理（FTC I）几何本质：面积增速等于前沿高度", fontsize=10.9, fontweight="bold")
    ax2.legend(loc="upper left", fontsize=7.6, framealpha=0.95)

    fig.suptitle("第 08 章核心直觉（一）：Darboux 上下和双向夹逼与微积分基本定理", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch08_darboux_and_ftc.png")
    plt.close(fig)


def plot_improper_p_and_dirichlet() -> None:
    """绘制图 2：反常积分 1/x^p 双向临界曲线 + Dirichlet 积分条件收敛 vs 绝对发散。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 5.9))

    # ---------- 左图：1/x^p 在 (0, 1] 与 [1, ∞) 上的镜像收敛分水岭 ----------
    x_l = np.linspace(0.06, 1.0, 300)
    x_r = np.linspace(1.0, 5.2, 400)
    x_all = np.concatenate([x_l, x_r[1:]])

    ax1.plot(x_all, x_all ** (-0.6), color=PALETTE["green"], linewidth=2.4, zorder=4,
             label=r"$p = 0.6 < 1$：原点区 $(0, 1]$ 收敛（$=2.5$），无穷尾 $[1, \infty)$ 发散")
    ax1.plot(x_all, x_all ** (-1.0), color=PALETTE["red"], linewidth=2.8, linestyle="--", zorder=5,
             label=r"$p = 1.0$ 临界线 $1/x$：原点与无穷尾两侧全部发散！")
    ax1.plot(x_all, x_all ** (-1.8), color=PALETTE["blue"], linewidth=2.4, zorder=4,
             label=r"$p = 1.8 > 1$：无穷尾 $[1, \infty)$ 收敛（$=1.25$），原点区 $(0, 1]$ 发散")

    # 用绿色填充 p=0.6 的有限原点面积，用蓝色填充 p=1.8 的有限无穷尾面积
    ax1.fill_between(x_l, 0.0, x_l ** (-0.6), color=PALETTE["green"], alpha=0.16, zorder=1)
    ax1.fill_between(x_r, 0.0, x_r ** (-1.8), color=PALETTE["blue"], alpha=0.18, zorder=1)
    ax1.axvline(1.0, color=PALETTE["dark"], linestyle=":", linewidth=1.6, zorder=6)
    ax1.scatter([1.0], [1.0], color=PALETTE["dark"], s=72, zorder=7)

    ax1.annotate(
        r"原点瑕点战场 $(0, 1]$" + "\n" +
        r"要求冲高别太猛：$p < 1$ 收敛！" + "\n" +
        r"（绿色阴影面积 $= \frac{1}{1-0.6} = 2.5$）",
        xy=(0.45, 0.45 ** (-0.6)), xytext=(1.25, 3.05),
        arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=1.5),
        fontsize=8.2, color=PALETTE["dark"], linespacing=1.36,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f4fbf4", edgecolor=PALETTE["green"], alpha=0.95)
    )
    ax1.annotate(
        r"无穷远尾战场 $[1, +\infty)$" + "\n" +
        r"要求衰减得够快：$p > 1$ 收敛！" + "\n" +
        r"（蓝色阴影面积 $= \frac{1}{1.8-1} = 1.25$）",
        xy=(2.35, 2.35 ** (-1.8)), xytext=(2.22, 1.55),
        arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.5),
        fontsize=8.2, color=PALETTE["dark"], linespacing=1.36,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f2f7fd", edgecolor=PALETTE["blue"], alpha=0.95)
    )

    ax1.set_xlim(0.0, 5.2)
    ax1.set_ylim(0.0, 5.35)
    ax1.set_xlabel("自变量 $x$")
    ax1.set_ylabel(r"被积函数 $1/x^p$")
    ax1.set_title(r"反常积分 $1/x^p$ 双向分水岭：原点看 $p < 1$，无穷远看 $p > 1$", fontsize=10.9, fontweight="bold")
    ax1.legend(loc="upper right", fontsize=7.5, framealpha=0.96)

    # ---------- 右图：Dirichlet 积分条件收敛 vs 绝对值积分发散 ----------
    r_grid = np.linspace(0.05, DIRICHLET_R_MAX, 500)
    si_vals, _ = special.sici(r_grid)

    # 用细网格累积梯形精准计算 ∫_0^R |sin x|/x dx
    t_fine = np.linspace(1e-6, DIRICHLET_R_MAX, 12000)
    y_abs_fine = np.abs(np.sin(t_fine)) / t_fine
    cum_abs_fine = integrate.cumulative_trapezoid(y_abs_fine, t_fine, initial=0.0)
    abs_vals = np.interp(r_grid, t_fine, cum_abs_fine)

    # 调和渐近参考曲线 (2/π) ln(R) + C
    ax2.axhline(0.5 * math.pi, color=PALETTE["red"], linestyle="--", linewidth=1.8, zorder=4,
                label=rf"精确极限 $\int_0^\infty \frac{{\sin x}}{{x}}\,dx = \frac{{\pi}}{{2}} \approx {0.5*math.pi:.4f}$")
    ax2.plot(r_grid, si_vals, color=PALETTE["blue"], linewidth=2.5, zorder=5,
             label=r"Dirichlet 积分 $\mathrm{Si}(R) = \int_0^R \frac{\sin x}{x}\,dx$（正负抵消，条件收敛！）")
    ax2.plot(r_grid, abs_vals, color=PALETTE["orange"], linewidth=2.5, zorder=5,
             label=r"绝对值积分 $\int_0^R \frac{|\sin x|}{x}\,dx$（受 $\frac{2}{\pi}H_n$ 托底，发散至 $+\infty$！）")

    # 标出前几个 π 整数倍处的极值波动
    k_pis = np.array([1, 2, 3, 4]) * math.pi
    si_pis, _ = special.sici(k_pis)
    ax2.scatter(k_pis, si_pis, color=PALETTE["blue"], s=45, zorder=7)

    ax2.annotate(
        r"正负波瓣交替抵消：" + "\n" +
        r"振幅 $O(1/R) \to 0$，死死锁在 $\frac{\pi}{2}$！",
        xy=(4 * math.pi, float(si_pis[3])), xytext=(14.0, 0.52),
        arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.5),
        fontsize=8.3, color=PALETTE["blue"], fontweight="bold", linespacing=1.36,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f2f7fd", edgecolor=PALETTE["blue"], alpha=0.95)
    )
    ax2.annotate(
        r"加绝对值后失去抵消：" + "\n" +
        r"每跨一个 $\pi$ 至少增 $\frac{2}{k\pi}$，" + "\n" +
        r"化为调和级数永不封顶！",
        xy=(25.0, float(np.interp(25.0, r_grid, abs_vals))), xytext=(20.2, 3.78),
        arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.5),
        fontsize=8.2, color=PALETTE["dark"], linespacing=1.36,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#fff8ee", edgecolor=PALETTE["orange"], alpha=0.95)
    )

    ax2.set_xlim(0.0, DIRICHLET_R_MAX)
    ax2.set_ylim(0.0, 4.75)
    ax2.set_xlabel("积分上限 $R$")
    ax2.set_ylabel("积分累积值")
    ax2.set_title(r"条件收敛反常积分典范：$\int_0^\infty \frac{\sin x}{x}\,dx$ 收敛但绝非绝对收敛", fontsize=10.8, fontweight="bold")
    ax2.legend(loc="upper left", fontsize=7.6, framealpha=0.96)

    fig.suptitle("第 08 章核心直觉（二）：反常积分的双向临界与条件收敛奇观", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch08_improper_p_and_dirichlet.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_darboux_and_ftc()
    plot_improper_p_and_dirichlet()
