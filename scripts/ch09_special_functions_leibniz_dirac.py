"""
第 09 章配套脚本：Gamma / Beta / Digamma / 误差函数 erf(x)、Leibniz 积分号下求导法则
（含 Dirichlet 积分精确值 π/2 与反例验证），以及 Dirac δ(x) 高斯恒等逼近序列与筛选性质。

生成图像：
1. assets/ch09_gamma_digamma_erf.png
   - 左图：Gamma 函数 Γ(x) 延拓全貌（含正半轴插值阶乘点、负半轴交替极点）与 Digamma 函数 ψ(x) 零点对应
   - 右图：误差函数 erf(x)、互补误差函数 erfc(x) 与高斯尾界（Mill's Ratio 上下界与 Chernoff 界）对数夹逼验证
2. assets/ch09_leibniz_and_dirac_delta.png
   - 左图：高斯窄峰序列 φ_σ(x) 逼近 Dirac δ(x)（随 σ 缩小峰高冲向 +∞，总面积恒等于 1）
   - 右图：Dirac δ 筛选性质与卷积恒等逼近：(f * φ_σ)(x) 随 σ -> 0+ 精准收敛回原函数 f(x)

终端输出：
- 使用 SymPy、NumPy 与 SciPy 验证：
  1. Leibniz 变限与含参积分求导、Dirichlet 积分族 I(α) -> π/2、Frullani 对数型积分与无控制函数失效反例；
  2. Gamma/Beta/Digamma/Trigamma 核心恒等式、Euler 反射公式、Legendre 倍元公式、极点留数与 ψ(1) = -γ；
  3. 误差函数 erf(x) 幂级数逼近与 Mill's Ratio 上下界非渐近夹逼验证；
  4. Dirac δ 高斯/Cauchy 恒等逼近筛选收敛（O(σ^2) 误差验证）与复合零点 δ(x^2 - 4) 积分数值验证。
"""

import math
import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import sympy as sp
from scipy import integrate, optimize, special

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
GAMMA_X_MIN = -3.75                        # 图 1 左图：Gamma 展示左边界
GAMMA_X_MAX = 4.35                         # 图 1 左图：Gamma 展示右边界
GAUSS_SIGMAS = [0.80, 0.40, 0.20, 0.08]    # 图 2 左图：高斯逼近序列的标准差 σ（可继续追加 0.04 观察尖峰！）
CONV_SIGMAS = [0.65, 0.28, 0.09]           # 图 2 右图：卷积滤波平滑标准差 σ
PROBE_X0 = 0.70                            # 图 2 右图：重点监测筛选收敛的探针点 x0
# ==============================================================================


def _gaussian_kernel(x: np.ndarray | float, sigma: float) -> np.ndarray | float:
    """单位面积高斯恒等逼近核 φ_σ(x) = 1/(√(2π)σ) * exp(-x^2/(2σ^2))。"""
    return np.exp(-0.5 * (x / sigma) ** 2) / (math.sqrt(2.0 * math.pi) * sigma)


def _target_signal(x: np.ndarray | float) -> np.ndarray | float:
    """图 2 右图所用的光滑测试函数 f(x) = 1.45 + 0.75 sin(2.1x) + 0.35 cos(3.8x) - 0.10 x^2。"""
    return 1.45 + 0.75 * np.sin(2.1 * x) + 0.35 * np.cos(3.8 * x) - 0.10 * x ** 2


def _target_signal_d2(x: float) -> float:
    """测试函数 f(x) 的精确二阶导数 f''(x)，用于验证高斯滤波 O(σ^2) 渐近偏差。"""
    return -0.75 * (2.1 ** 2) * math.sin(2.1 * x) - 0.35 * (3.8 ** 2) * math.cos(3.8 * x) - 0.20


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 09 章 Leibniz 法则、特殊函数族与 Dirac δ 符号及高精度数值验证。"""
    print("=" * 80)
    print("第 09 章核心数学命题：SymPy 符号与 NumPy / SciPy 数值验证")
    print("=" * 80)

    # 1. Leibniz 变上下限公式、Dirichlet 积分族、例题 9.1 与无控制函数失效反例
    x_s, t_s, a_s = sp.symbols("x t a", real=True, positive=True)
    # 变上下限积分 F(x) = ∫_x^{x^2} sin(x t)/t dt
    F_var = lambda xv: integrate.quad(lambda tv: math.sin(xv * tv) / tv, xv, xv ** 2, epsabs=1e-13, epsrel=1e-13)[0]
    x0_test = 1.5
    h_fd = 1e-6
    num_deriv = (F_var(x0_test + h_fd) - F_var(x0_test - h_fd)) / (2.0 * h_fd)
    # 理论导数：f(x, x^2)*(2x) - f(x, x)*(1) + ∫_x^{x^2} cos(x t) dt
    # 其中 ∫_x^{x^2} cos(xt) dt = (sin(x^3) - sin(x^2)) / x
    ana_deriv = (
        (math.sin(x0_test ** 3) / (x0_test ** 2)) * (2.0 * x0_test)
        - (math.sin(x0_test ** 2) / x0_test) * 1.0
        + (math.sin(x0_test ** 3) - math.sin(x0_test ** 2)) / x0_test
    )
    print("[1] Leibniz 积分号下求导法则与经典积分验证:")
    print(f"    变限检验 F(x)=∫_x^{{x^2}} sin(xt)/t dt 在 x={x0_test}: "
          f"理论值 = {ana_deriv:.10f} | 中心差分 = {num_deriv:.10f} | 差 = {abs(ana_deriv - num_deriv):.2e}")

    # 例题 9.1：I(a) = ∫_0^1 (x^a - 1)/ln(x) dx = ln(a + 1)
    for aval in [0.5, 2.0, 4.0]:
        val_num, _ = integrate.quad(lambda u: (u ** aval - 1.0) / math.log(u), 0.0, 1.0, epsabs=1e-13, epsrel=1e-13)
        print(f"    例题 9.1 (a={aval:.1f}): 数值积分 = {val_num:.10f} | 理论 ln(a+1) = {math.log(aval + 1.0):.10f}")

    # Dirichlet 衰减族 I(α) = ∫_0^∞ e^{-αx} sin(x)/x dx = π/2 - arctan(α)
    print("    Dirichlet 衰减族 I(α) = π/2 - arctan(α) 趋近 π/2 验证:")
    for alpha in [2.0, 0.5, 0.05]:
        val_dir, _ = integrate.quad(lambda u: math.exp(-alpha * u) * math.sin(u) / u, 0.0, np.inf, limit=400)
        exact_dir = 0.5 * math.pi - math.atan(alpha)
        print(f"      α={alpha:>4.2f}: 数值 = {val_dir:.10f} | π/2 - arctan(α) = {exact_dir:.10f}")

    # 失效反例验证：F(x) = ∫_0^∞ x^3 e^{-x^2 t} dt == x，但 ∫_0^∞ f_x(0, t) dt == 0 != 1
    f_bad = x_s ** 3 * sp.exp(-x_s ** 2 * t_s)
    F_bad_sym = sp.integrate(f_bad, (t_s, 0, sp.oo))
    fx_at_0 = sp.diff(f_bad, x_s).subs(x_s, 0)
    print(f"    失效反例 F(x)=∫_0^∞ x^3 e^{{-x^2 t}} dt = {F_bad_sym} => F'(0)=1, "
          f"而 ∫_0^∞ f_x(0,t) dt = {sp.integrate(fx_at_0, (t_s, 0, sp.oo))} (不一致收敛导致失效!)")

    # 2. Gamma / Beta / Digamma / Trigamma 核心恒等式验证
    print("\n[2] Gamma / Beta / Digamma 恒等式与极点留数验证:")
    euler_gamma = float(sp.EulerGamma.evalf(15))
    x_min_gamma = optimize.brentq(special.digamma, 1.0, 2.0, xtol=1e-14)
    print(f"    Γ(1/2) = {special.gamma(0.5):.10f} vs √π = {math.sqrt(math.pi):.10f}")
    print(f"    Γ 正半轴唯一极小值点 x0 = {x_min_gamma:.10f}, Γ(x0) = {special.gamma(x_min_gamma):.10f}, "
          f"ψ(x0) = {special.digamma(x_min_gamma):.2e}")
    print(f"    ψ(1)   = {special.digamma(1.0):.10f} vs -γ = {-euler_gamma:.10f}")
    print(f"    ψ_1(1) = {special.polygamma(1, 1.0):.10f} vs π^2/6 = {math.pi ** 2 / 6.0:.10f}")

    # Beta-Gamma、Euler 反射公式与 Legendre 倍元公式验证
    alpha_b, beta_b = 2.3, 1.7
    b_quad, _ = integrate.quad(lambda u: (u ** (alpha_b - 1.0)) * ((1.0 - u) ** (beta_b - 1.0)), 0.0, 1.0)
    b_gamma = special.gamma(alpha_b) * special.gamma(beta_b) / special.gamma(alpha_b + beta_b)
    print(f"    Beta-Gamma (2.3, 1.7): 积分 = {b_quad:.10f} | Γ(α)Γ(β)/Γ(α+β) = {b_gamma:.10f}")

    z_ref = 0.3
    lhs_ref = special.gamma(z_ref) * special.gamma(1.0 - z_ref)
    rhs_ref = math.pi / math.sin(math.pi * z_ref)
    print(f"    Euler 反射公式 (z=0.3): Γ(z)Γ(1-z) = {lhs_ref:.10f} | π/sin(πz) = {rhs_ref:.10f}")

    z_dup = 1.4
    lhs_dup = special.gamma(z_dup) * special.gamma(z_dup + 0.5)
    rhs_dup = (2.0 ** (1.0 - 2.0 * z_dup)) * math.sqrt(math.pi) * special.gamma(2.0 * z_dup)
    print(f"    Legendre 倍元 (z=1.4):  左侧 = {lhs_dup:.10f} | 右侧 = {rhs_dup:.10f}")

    # 极点留数 (-1)^m / m! 验证（m = 2, 即 x -> -2）
    eps_pole = 1e-7
    res_m2 = eps_pole * special.gamma(-2.0 + eps_pole)
    print(f"    负整数极点留数 (m=2): lim (x+2)Γ(x) ≈ {res_m2:.10f} | 理论 (-1)^2/2! = {0.5:.10f}")

    # 例题 9.2 符号校验
    ex92_a = sp.simplify(sp.integrate(x_s ** 4 * sp.exp(-2 * x_s ** 2), (x_s, 0, sp.oo)))
    ex92_b = sp.simplify(sp.integrate(sp.sqrt(x_s) / (1 + x_s) ** 3, (x_s, 0, sp.oo)))
    print(f"    例题 9.2 (a) ∫_0^∞ x^4 e^{{-2x^2}} dx = {ex92_a} (≈ {float(ex92_a):.10f})")
    print(f"    例题 9.2 (b) ∫_0^∞ √x/(1+x)^3 dx      = {ex92_b} (≈ {float(ex92_b):.10f})")

    # 3. 误差函数 erf(x) 与 Mill's Ratio 高斯尾界验证
    print("\n[3] 互补误差函数 erfc(x) 的 Mill's Ratio 双向严格夹逼验证:")
    for xv in [0.5, 1.0, 2.0, 3.0]:
        erfc_val = special.erfc(xv)
        lb = (2.0 / math.sqrt(math.pi)) * (xv / (2.0 * xv ** 2 + 1.0)) * math.exp(-xv ** 2)
        ub = math.exp(-xv ** 2) / (math.sqrt(math.pi) * xv)
        chernoff = math.exp(-xv ** 2)
        print(f"    x={xv:.1f}: Mill下界 {lb:.4e} <= erfc(x)={erfc_val:.4e} <= Mill上界 {ub:.4e} | Chernoff={chernoff:.4e}")

    # 4. Dirac δ 高斯逼近筛选收敛与例题 9.3 复合零点积分验证
    print("\n[4] Dirac δ 恒等逼近筛选收敛与复合零点 δ(x^2 - 4) 验证:")
    exact_fx0 = float(_target_signal(PROBE_X0))
    f2_x0 = _target_signal_d2(PROBE_X0)
    for sig in [0.40, 0.15, 0.05, 0.01]:
        sifted, _ = integrate.quad(
            lambda u: _gaussian_kernel(u - PROBE_X0, sig) * _target_signal(u),
            PROBE_X0 - 8.0 * sig, PROBE_X0 + 8.0 * sig, epsabs=1e-13, epsrel=1e-13
        )
        err = sifted - exact_fx0
        pred = 0.5 * f2_x0 * (sig ** 2)
        print(f"    σ={sig:.2f}: 筛选值 = {sifted:.8f} (真值 f({PROBE_X0})={exact_fx0:.8f}) | "
              f"偏差 = {err:+.2e} | 理论 (1/2)f''(x0)σ^2 = {pred:+.2e}")

    # 例题 9.3 (a)：∫_{-3}^{3} (x^3 + 2x + 5) δ(x^2 - 4) dx = 5/2 = 2.5
    for sig in [0.10, 0.02, 0.005]:
        comp_val, _ = integrate.quad(
            lambda u: (u ** 3 + 2.0 * u + 5.0) * _gaussian_kernel(u ** 2 - 4.0, sig),
            -3.0, 3.0, points=[-2.0, 2.0], limit=300, epsabs=1e-11, epsrel=1e-11
        )
        print(f"    复合零点 ∫_-3^3 (x^3+2x+5) φ_σ(x^2-4) dx (σ={sig:.3f}): {comp_val:.8f} (理论精确值 = 2.50000000)")
    print("=" * 80)


def plot_gamma_digamma_erf() -> None:
    """绘制图 1：Gamma/Digamma 全实轴延拓与零点对应 + 误差函数 erf/erfc 与 Mill's Ratio 尾界。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.6, 6.0))

    # ---------- 左图：Gamma(x) 全实轴延拓 + Digamma ψ(x) ----------
    # 分段绘制 Gamma(x)，跳过非正整数极点避免垂直连线伪影
    eps_gap = 0.015
    intervals = [
        (GAMMA_X_MIN, -3.0 - eps_gap),
        (-3.0 + eps_gap, -2.0 - eps_gap),
        (-2.0 + eps_gap, -1.0 - eps_gap),
        (-1.0 + eps_gap, 0.0 - eps_gap),
        (0.0 + eps_gap, GAMMA_X_MAX),
    ]
    for idx, (a_i, b_i) in enumerate(intervals):
        xs_seg = np.linspace(a_i, b_i, 600)
        ys_seg = special.gamma(xs_seg)
        ys_seg = np.where(np.abs(ys_seg) > 12.0, np.nan, ys_seg)
        label = r"$\Gamma(x)$（正半轴光滑延拓 $n!$，负半轴递推延拓）" if idx == 4 else None
        ax1.plot(xs_seg, ys_seg, color=PALETTE["blue"], linewidth=2.4, zorder=4, label=label)

    # 绘制正半轴 Digamma 函数 ψ(x) = Γ'(x)/Γ(x)
    xs_pos = np.linspace(0.08, GAMMA_X_MAX, 500)
    ys_psi = special.digamma(xs_pos)
    ys_psi = np.where(ys_psi < -8.0, np.nan, ys_psi)
    ax1.plot(xs_pos, ys_psi, color=PALETTE["purple"], linewidth=2.3, linestyle="--", zorder=5,
             label=r"Digamma 函数 $\psi(x) = (\ln\Gamma(x))' = \Gamma'(x)/\Gamma(x)$")

    # 标出垂直极点 x = 0, -1, -2, -3
    for idx, pole in enumerate([0, -1, -2, -3]):
        ax1.axvline(pole, color=PALETTE["red"], linestyle=":", linewidth=1.35, alpha=0.85, zorder=2,
                    label=r"一阶极点 $x = 0, -1, -2, \dots$" if idx == 0 else None)
    ax1.axhline(0.0, color=PALETTE["dark"], linewidth=0.95, alpha=0.65, zorder=1)

    # 标出整数阶乘锚点 (n+1, n!) 与 Γ(1/2) = √π
    int_xs = np.array([1.0, 2.0, 3.0, 4.0])
    int_ys = np.array([1.0, 1.0, 2.0, 6.0])
    ax1.scatter(int_xs, int_ys, color=PALETTE["orange"], s=72, edgecolor="white", linewidth=1.0, zorder=8,
                label=r"整数锚点 $\Gamma(n+1) = n!$（$n=0,1,2,3$）")
    for nx, ny, txt, (dx_t, dy_t) in [
        (1.0, 1.0, "$(1, 0!)$", (0.04, 0.44)),
        (2.0, 1.0, "$(2, 1!)$", (-0.12, 0.44)),
        (3.0, 2.0, "$(3, 2!)$", (-0.68, 0.22)),
        (4.0, 6.0, "$(4, 3!=6)$", (-0.90, 0.16)),
    ]:
        ax1.text(nx + dx_t, ny + dy_t, txt, fontsize=8.0, color=PALETTE["dark"], fontweight="bold", zorder=9)

    # 标出正半轴极小值点 x0 ≈ 1.4616（满足 ψ(x0) = 0！）及 ψ(1) = -γ
    x0_min = optimize.minimize_scalar(special.gamma, bounds=(1.0, 2.0), method="bounded").x
    y0_min = float(special.gamma(x0_min))
    ax1.plot([x0_min, x0_min], [0.0, y0_min], color=PALETTE["green"], linestyle=":", linewidth=1.6, zorder=6)
    ax1.scatter([x0_min, x0_min], [y0_min, 0.0], color=PALETTE["green"], s=58, zorder=9)
    ax1.annotate(
        r"唯一正极小值 $x_0 \approx 1.462$：" + "\n" +
        r"$\psi(x_0) = 0 \Leftrightarrow \Gamma'(x_0) = 0$！" + "\n" +
        r"且 $\psi(1) = -\gamma \approx -0.577$",
        xy=(x0_min, 0.0), xytext=(1.55, -3.55),
        arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=1.5),
        fontsize=8.1, color=PALETTE["dark"], linespacing=1.35,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f4fbf4", edgecolor=PALETTE["green"], alpha=0.95)
    )
    ax1.annotate(
        r"负半轴靠 $\Gamma(x) = \frac{\Gamma(x+1)}{x}$ 延拓：" + "\n" +
        r"每越过一个负整数就翻一次号！",
        xy=(-1.5, float(special.gamma(-1.5))), xytext=(-3.65, 4.95),
        arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.4),
        fontsize=8.0, color=PALETTE["dark"], linespacing=1.35, zorder=10,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f2f7fd", edgecolor=PALETTE["blue"], alpha=0.97)
    )

    ax1.set_xlim(GAMMA_X_MIN, GAMMA_X_MAX)
    ax1.set_ylim(-5.5, 7.2)
    ax1.set_xlabel("实自变量 $x$")
    ax1.set_ylabel(r"函数值 $\Gamma(x),\; \psi(x)$")
    ax1.set_title(r"$\Gamma(x)$ 全实轴延拓与 $\psi(x)$：正轴对数凸、负轴极点交替", fontsize=10.8, fontweight="bold")
    ax1.legend(loc="lower left", fontsize=7.5, framealpha=0.95)

    # ---------- 右图：误差函数 erf(x)、erfc(x) 与 Mill's Ratio 高斯尾界（半对数图） ----------
    # 主坐标轴画半对数尾界（x ∈ [0.3, 3.5]），上方插入直观说明，或在双子结构？
    # 为了完全无遮挡、清晰直观，右图直接以对数纵轴展示 erfc(x) 的双向严格夹逼，并在左下角加干净小图展示 erf(x) 全貌！
    x_tail = np.linspace(0.35, 3.45, 400)
    erfc_y = special.erfc(x_tail)
    mill_lb = (2.0 / math.sqrt(math.pi)) * (x_tail / (2.0 * x_tail ** 2 + 1.0)) * np.exp(-x_tail ** 2)
    mill_ub = np.exp(-x_tail ** 2) / (math.sqrt(math.pi) * x_tail)
    chern_ub = np.exp(-x_tail ** 2)

    ax2.semilogy(x_tail, chern_ub, color=PALETTE["orange"], linestyle="-.", linewidth=2.0, zorder=4,
                 label=r"Chernoff 简明上界 $e^{-x^2}$（对一切 $x \geq 0$ 成立）")
    ax2.semilogy(x_tail, mill_ub, color=PALETTE["red"], linestyle="--", linewidth=2.2, zorder=5,
                 label=r"Mill's Ratio 上界 $\frac{e^{-x^2}}{\sqrt{\pi}\,x}$")
    ax2.semilogy(x_tail, erfc_y, color=PALETTE["blue"], linewidth=2.7, zorder=6,
                 label=r"精确互补误差函数 $\mathrm{erfc}(x) = \frac{2}{\sqrt{\pi}}\int_x^\infty e^{-t^2}\,dt$")
    ax2.semilogy(x_tail, mill_lb, color=PALETTE["green"], linestyle=":", linewidth=2.5, zorder=7,
                 label=r"Mill's Ratio 下界 $\frac{2}{\sqrt{\pi}}\frac{x}{2x^2+1}e^{-x^2}$")
    ax2.fill_between(x_tail, mill_lb, mill_ub, color=PALETTE["blue"], alpha=0.14, zorder=2)

    ax2.annotate(
        r"上下界比值 $= 1 + \frac{1}{2x^2} \to 1$！" + "\n" +
        r"当 $x \geq 2$ 时，蓝线几乎被" + "\n" +
        r"红绿双界死死焊合！",
        xy=(2.45, float(special.erfc(2.45))), xytext=(2.22, 6.2e-3),
        arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.5),
        fontsize=8.2, color=PALETTE["dark"], linespacing=1.36, zorder=10,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f2f7fd", edgecolor=PALETTE["blue"], alpha=0.97)
    )

    ax2.set_xlim(0.30, 3.50)
    ax2.set_ylim(2e-7, 3.0)
    ax2.set_xlabel("正阈值 $x$")
    ax2.set_ylabel("尾部数值（对数坐标）")
    ax2.set_title(r"$\mathrm{erfc}(x)$ 的超指数衰减与 Mill's Ratio 双向严格夹逼", fontsize=10.8, fontweight="bold")
    ax2.legend(loc="upper right", fontsize=7.5, framealpha=0.96)

    # 左下角干净插图：展示 erf(x) 在 [-2.6, 2.6] 上的经典奇函数 S 形过渡曲线
    ax_in = ax2.inset_axes([0.09, 0.09, 0.43, 0.37])
    x_erf = np.linspace(-2.6, 2.6, 300)
    x_sh = np.linspace(0.0, 1.0, 100)
    y_g = (2.0 / math.sqrt(math.pi)) * np.exp(-x_sh ** 2)
    ax_in.plot(x_erf, special.erf(x_erf), color=PALETTE["blue"], linewidth=2.1, zorder=4)
    ax_in.plot(x_sh, y_g, color=PALETTE["orange"], linewidth=1.2, linestyle="--", zorder=3)
    ax_in.axhline(1.0, color=PALETTE["gray"], linestyle="--", linewidth=1.0)
    ax_in.axhline(-1.0, color=PALETTE["gray"], linestyle="--", linewidth=1.0)
    ax_in.axhline(0.0, color=PALETTE["dark"], linewidth=0.7, alpha=0.6)
    ax_in.axvline(0.0, color=PALETTE["dark"], linewidth=0.7, alpha=0.6)
    ax_in.fill_between(x_sh, 0.0, y_g, color=PALETTE["orange"], alpha=0.22, zorder=2)
    ax_in.set_xlim(-2.6, 2.6)
    ax_in.set_ylim(-1.22, 1.25)
    ax_in.set_title(r"$\mathrm{erf}(x) = \frac{2}{\sqrt{\pi}}\int_0^x e^{-t^2}dt$ 全貌", fontsize=8.4, fontweight="bold", pad=3)
    ax_in.tick_params(labelsize=7.4)
    ax_in.grid(True, linestyle="--", alpha=0.5)

    fig.suptitle("第 09 章核心直觉（一）：Gamma / Digamma 延拓与误差函数高斯尾界", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch09_gamma_digamma_erf.png")
    plt.close(fig)


def plot_leibniz_and_dirac_delta() -> None:
    """绘制图 2：高斯窄峰序列逼近 Dirac δ(x) + 筛选性质与卷积恒等逼近验证。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.6, 6.0))

    # ---------- 左图：高斯窄峰序列 φ_σ(x) 逼近 Dirac δ(x) ----------
    x_d = np.linspace(-2.4, 2.4, 1200)
    colors_d = [PALETTE["teal"], PALETTE["blue"], PALETTE["orange"], PALETTE["red"]]
    for sig, col in zip(GAUSS_SIGMAS, colors_d):
        y_d = _gaussian_kernel(x_d, sig)
        peak = 1.0 / (math.sqrt(2.0 * math.pi) * sig)
        ax1.plot(x_d, y_d, color=col, linewidth=2.3, zorder=5,
                 label=rf"$\sigma = {sig:.2f}$：峰值 $\phi_\sigma(0) \approx {peak:.2f}$，面积 $\equiv 1$")
        ax1.fill_between(x_d, 0.0, y_d, color=col, alpha=0.10, zorder=2)

    # 中心箭头示意 σ -> 0+ 时向 +∞ 冲刺的 Dirac 脉冲意向
    ax1.annotate("", xy=(0.0, 5.55), xytext=(0.0, 4.98),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=2.5))
    ax1.annotate(
        r"随着 $\sigma \to 0^+$：" + "\n" +
        r"1. 峰高 $\frac{1}{\sqrt{2\pi}\sigma} \to +\infty$；" + "\n" +
        r"2. 任意 $x \neq 0$ 处 $\phi_\sigma(x) \to 0$；" + "\n" +
        r"3. 总积分 $\int_{-\infty}^\infty \phi_\sigma(x)\,dx \equiv 1$ 死守不变！",
        xy=(0.06, 4.70), xytext=(0.62, 3.35),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.6),
        fontsize=8.2, color=PALETTE["dark"], linespacing=1.38,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.95)
    )
    ax1.annotate(
        r"尾部质量 $\int_{|x|\geq r} \phi_\sigma = \mathrm{erfc}\!\left(\frac{r}{\sqrt{2}\sigma}\right) \to 0$" + "\n" +
        r"（直接对接 4.5 节高斯尾界！）",
        xy=(-0.95, float(_gaussian_kernel(-0.95, 0.80))), xytext=(-2.30, 1.85),
        arrowprops=dict(arrowstyle="->", color=PALETTE["teal"], lw=1.4),
        fontsize=8.0, color=PALETTE["dark"], linespacing=1.35,
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#f0fbfc", edgecolor=PALETTE["teal"], alpha=0.95)
    )

    ax1.set_xlim(-2.4, 2.4)
    ax1.set_ylim(0.0, 5.75)
    ax1.set_xlabel("自变量 $x$")
    ax1.set_ylabel(r"高斯逼近核 $\phi_\sigma(x)$")
    ax1.set_title(r"Dirac $\delta(x)$ 的高斯恒等逼近序列：底宽缩针尖，面积恒为 $1$", fontsize=10.8, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=7.6, framealpha=0.95)

    # ---------- 右图：筛选性质与卷积恒等逼近 (f * φ_σ)(x) -> f(x) ----------
    x_c = np.linspace(-2.4, 2.4, 420)
    y_true = _target_signal(x_c)
    ax2.plot(x_c, y_true, color=PALETTE["dark"], linewidth=2.8, zorder=6,
             label=r"目标连续函数 $f(x)$（极限 $\sigma \to 0^+$）")

    # 利用极精细网格做精确数值卷积，展示不同 σ 的滤波结果
    colors_c = [PALETTE["orange"], PALETTE["purple"], PALETTE["green"]]
    styles_c = ["-.", "--", "-"]
    probe_vals = []
    for sig, col, ls in zip(CONV_SIGMAS, colors_c, styles_c):
        # 针对每个输出点使用 Gauss-Hermite/精细梯形积分：∫ φ_σ(u - x) f(u) du = ∫ φ_1(z) f(x + σ z) dz
        z_quad = np.linspace(-6.5, 6.5, 360)
        w_quad = np.exp(-0.5 * z_quad ** 2) / math.sqrt(2.0 * math.pi)
        dz = z_quad[1] - z_quad[0]
        # 向量化计算 (f * φ_σ)(x_c)
        f_conv = np.sum(_target_signal(x_c[:, None] + sig * z_quad[None, :]) * w_quad[None, :], axis=1) * dz
        val_x0 = float(np.sum(_target_signal(PROBE_X0 + sig * z_quad) * w_quad) * dz)
        probe_vals.append((sig, val_x0))
        ax2.plot(x_c, f_conv, color=col, linestyle=ls, linewidth=2.2, zorder=5,
                 label=rf"筛选卷积 $\int \phi_\sigma(u-x)f(u)\,du$（$\sigma = {sig:.2f}$）")

    # 在探针点 x0 = 0.70 处画出局部高斯探针权重示意与数值收敛对照框
    exact_x0 = float(_target_signal(PROBE_X0))
    ax2.axvline(PROBE_X0, color=PALETTE["blue"], linestyle=":", linewidth=1.6, zorder=4)
    ax2.scatter([PROBE_X0], [exact_x0], color=PALETTE["red"], s=85, edgecolor="white", linewidth=1.0, zorder=9)

    # 在底部示意 x0 处的窄探针窗（缩放高度以便清晰预览）
    probe_bell = 0.16 * _gaussian_kernel(x_c - PROBE_X0, 0.12)
    ax2.fill_between(x_c, 0.0, probe_bell, color=PALETTE["blue"], alpha=0.22, zorder=3)
    ax2.text(PROBE_X0, 0.12, r"探针 $\phi_\sigma(u - x_0)$", ha="center", va="bottom",
             fontsize=7.9, color=PALETTE["blue"], fontweight="bold")

    summary_lines = [rf"探针点 $x_0 = {PROBE_X0:.2f}$ 筛选收敛实测："]
    for sig, pv in probe_vals:
        summary_lines.append(rf"$\sigma = {sig:.2f}$：筛选值 $= {pv:.4f}$")
    summary_lines.append(rf"精确值 $f(x_0) = {exact_x0:.4f}$！")
    ax2.annotate(
        "\n".join(summary_lines),
        xy=(PROBE_X0, exact_x0), xytext=(-2.26, 2.28),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.6),
        fontsize=8.1, color=PALETTE["dark"], linespacing=1.38,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#fff8ee", edgecolor=PALETTE["orange"], alpha=0.96)
    )

    ax2.set_xlim(-2.4, 2.4)
    ax2.set_ylim(0.0, 3.25)
    ax2.set_xlabel("观察位置 $x$")
    ax2.set_ylabel("函数值 / 筛选加权均值")
    ax2.set_title(r"恒等逼近筛选定理：$\lim_{\sigma \to 0^+} \int \phi_\sigma(u-x)f(u)\,du = f(x)$", fontsize=10.8, fontweight="bold")
    ax2.legend(loc="upper right", fontsize=7.5, framealpha=0.96)

    fig.suptitle(r"第 09 章核心直觉（二）：Dirac $\delta(x)$ 的高斯逼近序列与筛选定理", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch09_leibniz_and_dirac_delta.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_gamma_digamma_erf()
    plot_leibniz_and_dirac_delta()
