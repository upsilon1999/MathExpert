"""
第 27 章配套脚本：傅里叶级数截断逼近与 Gibbs 过冲常数验证、Dirichlet 核形态、
光滑度与系数衰减阶对比、连续傅里叶变换（高斯自对偶、矩形-sinc、双边指数-洛伦兹）
SymPy 符号验证，以及 Heisenberg-Pauli-Weyl 时频不确定性原理相图可视化。

生成图像：
1. assets/ch27_fourier_series_and_gibbs.png
   - (a) 奇方波 sgn(t) 的傅里叶部分和 S_N(t)（N = 1, 5, 19, 79）逐点逼近；
   - (b) 跳变点 t = 0^+ 局部放大：N = 19, 79, 319 首个极大值点左移，
         峰值严格贴死 Wilbraham-Gibbs 极限 (2/π) Si(π) ≈ 1.17898（8.95% 过冲永不消失）；
   - (c) 光滑度决定傅里叶系数衰减阶（双对数图）：方波 O(1/n) vs 三角波 O(1/n^2) vs 周期高斯超快衰减；
   - (d) Dirichlet 核 D_N(u) = sin((N+1/2)u)/sin(u/2)（N = 3, 10, 25）：主瓣窄高但旁瓣取负。
2. assets/ch27_fourier_transform_and_uncertainty.png
   - (a) 高斯波包时域形态 g_a(x) = exp(-a x^2)（a = 0.25, 1.0, 4.0）；
   - (b) 对应频域傅里叶变换 ĝ_a(ω) = sqrt(π/a) exp(-ω^2 / (4a))：时域压窄 ↔ 频域拉宽；
   - (c) 经典 FT 对偶幅值谱对比：矩形门（O(1/ω) sinc 振荡尾）vs 双边指数（O(1/ω^2) 洛伦兹尾）vs 高斯；
   - (d) 时频不确定性原理相图 (Δx, Δω)：精确边界 Δx·Δω = 1/2（下方禁区阴影）、
         高斯族紧贴双曲线，双边指数 (1/√2)、平滑多项式脉冲与三角脉冲均严格位于边界上方。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy import special, integrate
import sympy as sp

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
GIBBS_N_LIST = [1, 5, 19, 79]           # 图 1(a) 方波截断谐波数
GAUSS_A_LIST = [0.25, 1.0, 4.0]         # 图 2(a)-(b) 高斯波包宽度参数 a
# ==============================================================================


def square_wave_partial_sum(t: np.ndarray, n_max: int) -> np.ndarray:
    """奇方波 sgn(t) 在 (-π, π) 上的傅里叶部分和 S_{n_max}(t) = (4/π) sum_{odd n<=n_max} sin(nt)/n。"""
    odd_n = np.arange(1, n_max + 1, 2, dtype=float)
    return (4.0 / np.pi) * np.sum(np.sin(np.outer(odd_n, t)) / odd_n[:, None], axis=0)


def dirichlet_kernel(u: np.ndarray, N: int) -> np.ndarray:
    """Dirichlet 核 D_N(u) = sin((N + 1/2) u) / sin(u / 2)，自动处理 u = 0 可去奇点。"""
    half_u = 0.5 * u
    denom = np.sin(half_u)
    out = np.empty_like(u, dtype=float)
    small = np.abs(denom) < 1e-12
    out[small] = 2.0 * N + 1.0
    out[~small] = np.sin((N + 0.5) * u[~small]) / denom[~small]
    return out


def run_symbolic_and_numeric_verifications() -> None:
    """用 SymPy、SciPy 和 NumPy 全面校验本章所有核心定理、Gibbs 常数、FT 闭式与不确定性界。"""
    print("=" * 88)
    print("第 27 章傅里叶级数与连续傅里叶变换：SymPy 符号与数值精度全量校验")
    print("=" * 88)

    t, w = sp.symbols("t w", real=True)
    a, L = sp.symbols("a L", positive=True)

    # 1. 高斯函数傅里叶变换自对偶校验：F{exp(-a t^2)}(w) = sqrt(pi/a) exp(-w^2/(4a))
    ft_gauss = sp.simplify(sp.integrate(sp.exp(-a * t**2) * sp.exp(-sp.I * w * t), (t, -sp.oo, sp.oo)))
    expected_gauss = sp.sqrt(sp.pi / a) * sp.exp(-w**2 / (4 * a))
    print("[1] 定理 27.3（高斯函数 FT 自对偶闭式校验）:")
    print(f"    F{{exp(-a t^2)}} = {ft_gauss}, 与理论公式差 = {sp.simplify(ft_gauss - expected_gauss)}")

    # 2. 例题 27.2：矩形脉冲 & 双边指数函数 FT 符号校验
    ft_rect = sp.simplify(sp.integrate(sp.exp(-sp.I * w * t), (t, -L, L), conds="none"))
    ft_exp = sp.simplify(
        sp.integrate(sp.exp(-a * t) * sp.exp(-sp.I * w * t), (t, 0, sp.oo), conds="none")
        + sp.integrate(sp.exp(a * t) * sp.exp(-sp.I * w * t), (t, -sp.oo, 0), conds="none")
    )
    print("\n[2] 例题 27.2（矩形脉冲与双边指数 FT 闭式校验）:")
    print(f"    F{{1_[-L,L]}}   = {ft_rect}")
    print(f"    F{{exp(-a|t|)}} = {ft_exp}  (洛伦兹钟形!)")

    # 3. Wilbraham-Gibbs 精确过冲常数 (2/π) Si(π) vs 大截断 M=2000 数值实测
    si_pi, _ = special.sici(np.pi)
    gibbs_exact = (2.0 / np.pi) * si_pi
    M_big = 2000
    t_peak = np.pi / (2 * M_big)
    s_peak = square_wave_partial_sum(np.array([t_peak]), 2 * M_big - 1)[0]
    overshoot_pct = (gibbs_exact - 1.0) / 2.0 * 100.0
    print("\n[3] Wilbraham-Gibbs 过冲常数精确校验:")
    print(f"    理论极限 (2/π)Si(π) = {gibbs_exact:.8f} (相对跳幅 2 的单边过冲 = {overshoot_pct:.4f}%)")
    print(f"    M={M_big} 首个峰值    = {s_peak:.8f}, 误差 = {abs(s_peak - gibbs_exact):.2e}")

    # 4. 例题 27.1：三角波 g(t) = |t| 傅里叶级数与奇巴塞尔和校验
    k_arr = np.arange(0, 1000)
    odd_k = 2 * k_arr + 1
    tri_at_0 = np.pi / 2.0 - (4.0 / np.pi) * np.sum(1.0 / (odd_k**2))
    print("\n[4] 例题 27.1（三角波 |t| 在 t=0 处收敛与巴塞尔奇倒数和校验）:")
    print(f"    g(0) 前 1000 项部分和 = {tri_at_0:.6e} (理论值 0)")

    # 5. 例题 27.3：不确定性原理精确手算值（高斯取等 1/2 vs 双边指数 1/√2 vs 紧支平滑波包）
    # 高斯 exp(-a x^2)（取 a=1.5）
    a_val = 1.5
    norm2_g = sp.integrate(sp.exp(-2 * a * t**2), (t, -sp.oo, sp.oo))
    x2_g = sp.integrate(t**2 * sp.exp(-2 * a * t**2), (t, -sp.oo, sp.oo))
    dx_g = sp.simplify(sp.sqrt(x2_g / norm2_g))
    # ||f'||^2 / ||f||^2 = Δω^2
    df2_g = sp.integrate(sp.diff(sp.exp(-a * t**2), t) ** 2, (t, -sp.oo, sp.oo))
    dw_g = sp.simplify(sp.sqrt(df2_g / norm2_g))
    # 双边指数 exp(-a|t|)
    norm2_e = 2 * sp.integrate(sp.exp(-2 * a * t), (t, 0, sp.oo))
    x2_e = 2 * sp.integrate(t**2 * sp.exp(-2 * a * t), (t, 0, sp.oo))
    dx_e = sp.simplify(sp.sqrt(x2_e / norm2_e))
    df2_e = 2 * sp.integrate((a * sp.exp(-a * t)) ** 2, (t, 0, sp.oo))
    dw_e = sp.simplify(sp.sqrt(df2_e / norm2_e))
    print("\n[5] 例题 27.3（Heisenberg-Pauli-Weyl 不确定性原理符号校验）:")
    print(f"    高斯波包 exp(-a x^2): Δx = {dx_g}, Δω = {dw_g}, Δx·Δω = {sp.simplify(dx_g * dw_g)} (精准取等!)")
    print(f"    双边指数 exp(-a|x|):  Δx = {dx_e}, Δω = {dw_e}, Δx·Δω = {sp.simplify(dx_e * dw_e)} ≈ {float(sp.simplify(dx_e * dw_e)):.6f} > 0.5")

    # 6. 验证对称三角脉冲 Λ(x) = max(1 - |x|, 0) 的不确定性乘积（用于图 2(d)）
    norm2_tri = 2 * sp.integrate((1 - t) ** 2, (t, 0, 1))
    x2_tri = 2 * sp.integrate(t**2 * (1 - t) ** 2, (t, 0, 1))
    df2_tri = 2 * sp.integrate(sp.Integer(1), (t, 0, 1))
    prod_tri = sp.simplify(sp.sqrt(x2_tri / norm2_tri) * sp.sqrt(df2_tri / norm2_tri))
    # 平滑多项式脉冲 (1 - x^2)^2 on [-1, 1]
    norm2_poly = sp.integrate((1 - t**2) ** 4, (t, -1, 1))
    x2_poly = sp.integrate(t**2 * (1 - t**2) ** 4, (t, -1, 1))
    df2_poly = sp.integrate((sp.diff((1 - t**2) ** 2, t)) ** 2, (t, -1, 1))
    prod_poly = sp.simplify(sp.sqrt(x2_poly / norm2_poly) * sp.sqrt(df2_poly / norm2_poly))
    print(f"    三角脉冲 max(1-|x|,0): Δx·Δω = {prod_tri} ≈ {float(prod_tri):.6f} > 0.5")
    print(f"    光滑脉冲 (1-x^2)^2:    Δx·Δω = {prod_poly} ≈ {float(prod_poly):.6f} > 0.5")
    print("=" * 88)


def plot_fourier_series_and_gibbs() -> None:
    """绘制图 1：方波傅里叶级数逼近、Gibbs 局部放大、衰减阶双对数对决与 Dirichlet 核。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6))

    # --- (a) 奇方波 sgn(t) 的傅里叶部分和逼近 ---
    ax = axes[0, 0]
    t_grid = np.linspace(-np.pi, np.pi, 1400)
    f_sq = np.where(t_grid > 0, 1.0, np.where(t_grid < 0, -1.0, 0.0))
    ax.plot(t_grid, f_sq, color=PALETTE["dark"], linestyle="--", linewidth=1.8, label=r"奇方波 $\mathrm{sgn}(t)$")

    cols_a = [PALETTE["gray"], PALETTE["orange"], PALETTE["blue"], PALETTE["red"]]
    for n_max, col in zip(GIBBS_N_LIST, cols_a):
        s_val = square_wave_partial_sum(t_grid, n_max)
        ax.plot(t_grid, s_val, color=col, linewidth=1.8 if n_max < 50 else 2.1, label=rf"$S_{{{n_max}}}(t)$")

    ax.set_title(r"(a) 奇方波傅里叶部分和 $S_N(t)$ 逐点逼近")
    ax.set_xlabel(r"$t \in [-\pi, \pi]$")
    ax.set_ylabel(r"$S_N(t)$")
    ax.set_xticks([-np.pi, -np.pi / 2, 0, np.pi / 2, np.pi])
    ax.set_xticklabels([r"$-\pi$", r"$-\pi/2$", r"$0$", r"$\pi/2$", r"$\pi$"])
    ax.set_ylim(-1.42, 1.42)
    ax.legend(loc="upper left", fontsize=8.8)

    # --- (b) 跳变点 t = 0^+ 局部放大：Gibbs 过冲恒定逼近 (2/π)Si(π) ≈ 1.179 ---
    ax = axes[0, 1]
    t_zoom = np.linspace(0.0, 0.30, 1200)
    si_pi, _ = special.sici(np.pi)
    gibbs_limit = (2.0 / np.pi) * si_pi

    ax.axhline(1.0, color=PALETTE["dark"], linestyle="--", linewidth=1.5, label=r"真值 $f(0^+)=1$")
    ax.axhline(
        gibbs_limit, color=PALETTE["red"], linestyle=":", linewidth=1.9,
        label=rf"Gibbs 极限 $\frac{{2}}{{\pi}}\mathrm{{Si}}(\pi) \approx {gibbs_limit:.4f}$",
    )

    zoom_specs = [
        (19, PALETTE["orange"], r"$N=19$（$t^*=\pi/20$）"),
        (79, PALETTE["blue"], r"$N=79$（$t^*=\pi/80$）"),
        (319, PALETTE["green"], r"$N=319$（$t^*=\pi/320$）"),
    ]
    for n_max, col, lbl in zoom_specs:
        s_z = square_wave_partial_sum(t_zoom, n_max)
        ax.plot(t_zoom, s_z, color=col, linewidth=2.0, label=lbl)
        # 标出首个极大值点 t^* = π / (n_max + 1)
        t_star = np.pi / (n_max + 1)
        s_star = square_wave_partial_sum(np.array([t_star]), n_max)[0]
        ax.scatter([t_star], [s_star], color=col, s=55, zorder=6, edgecolor="white", linewidth=1.1)

    ax.annotate(
        r"过冲高度恒定 $\approx 8.95\%$（相对跳幅 $2$）" + "\n" + r"增大 $N$ 只把耳朵挤向 $0^+$，绝不消失！",
        xy=(np.pi / 80, gibbs_limit), xytext=(0.095, 1.24),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.4),
        fontsize=8.9, color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.94),
    )
    ax.set_title(r"(b) 跳变点 $t=0^+$ 放大：Gibbs 现象的精确极限")
    ax.set_xlabel(r"$t \in [0, 0.30]$")
    ax.set_ylabel(r"$S_N(t)$")
    ax.set_xlim(0.0, 0.30)
    ax.set_ylim(0.55, 1.40)
    ax.legend(loc="lower right", fontsize=8.4)

    # --- (c) 光滑度决定傅里叶系数衰减速度（双对数图） ---
    ax = axes[1, 0]
    n_odd = np.arange(1, 100, 2, dtype=float)
    c_square = 2.0 / (np.pi * n_odd)                   # 奇方波 |c_n| = 2 / (π n) ~ O(1/n)
    c_tri = 2.0 / (np.pi * (n_odd**2))                 # 偶三角波 |c_n| = 2 / (π n^2) ~ O(1/n^2)
    # 周期化平滑函数 f(t) = 1 / (2 - cos t) 的精确解析系数 c_n = (2 - sqrt(3))^|n| / sqrt(3)（指数衰减！）
    n_all = np.arange(1, 35, dtype=float)
    r_pole = 2.0 - np.sqrt(3.0)
    c_analytic = (r_pole**n_all) / np.sqrt(3.0)

    ax.loglog(n_odd, c_square, "o-", color=PALETTE["red"], markersize=4.0, linewidth=1.9,
              label=r"有跳变间断（方波）：$|c_n| \sim O(n^{-1})$")
    ax.loglog(n_odd, c_tri, "s-", color=PALETTE["blue"], markersize=4.0, linewidth=1.9,
              label=r"连续有折角（三角波 $|t|$）：$|c_n| \sim O(n^{-2})$")
    ax.loglog(n_all, c_analytic, "^-", color=PALETTE["green"], markersize=4.5, linewidth=2.0,
              label=r"实解析函数 $\frac{1}{2-\cos t}$：$|c_n| \sim (2-\sqrt{3})^n$（指数衰减！）")

    ax.set_title(r"(c) 光滑度 $\leftrightarrow$ 傅里叶系数衰减速率阶梯（双对数）")
    ax.set_xlabel(r"谐波频率编号 $n$（对数轴）")
    ax.set_ylabel(r"傅里叶系数幅值 $|c_n|$（对数轴）")
    ax.set_xlim(0.85, 115)
    ax.set_ylim(1e-10, 2.0)
    ax.legend(loc="lower right", fontsize=8.3)

    # --- (d) Dirichlet 核 D_N(u) 形态图 ---
    ax = axes[1, 1]
    u_grid = np.linspace(-np.pi, np.pi, 1600)
    ax.axhline(0.0, color=PALETTE["dark"], linewidth=0.9, alpha=0.6)
    for N_val, col, lw in [(3, PALETTE["gray"], 1.8), (10, PALETTE["blue"], 2.0), (25, PALETTE["red"], 1.8)]:
        ax.plot(u_grid, dirichlet_kernel(u_grid, N_val), color=col, linewidth=lw,
                label=rf"$D_{{{N_val}}}(u)$（主峰高度 $2N+1={2*N_val+1}$）")

    ax.annotate(
        r"负旁瓣区域：$D_N(u)$ 不是非负核！" + "\n" + r"$\int |D_N|\,du \sim \ln N \to \infty$ 引发 Gibbs 过冲",
        xy=(0.18, -11.0), xytext=(0.72, 18.0),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.35),
        fontsize=8.8, color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor=PALETTE["red"], alpha=0.93),
    )
    ax.set_title(r"(d) Dirichlet 核 $D_N(u)=\frac{\sin((N+1/2)u)}{\sin(u/2)}$：振荡与负旁瓣")
    ax.set_xlabel(r"$u \in [-\pi, \pi]$")
    ax.set_ylabel(r"$D_N(u)$")
    ax.set_xticks([-np.pi, -np.pi / 2, 0, np.pi / 2, np.pi])
    ax.set_xticklabels([r"$-\pi$", r"$-\pi/2$", r"$0$", r"$\pi/2$", r"$\pi$"])
    ax.set_ylim(-15.0, 56.0)
    ax.legend(loc="upper left", fontsize=8.5)

    fig.suptitle("傅里叶级数：逐点收敛、Gibbs 现象、系数衰减阶与 Dirichlet 核全景", fontsize=14.5, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    save_fig(fig, "ch27_fourier_series_and_gibbs.png")
    plt.close(fig)


def plot_fourier_transform_and_uncertainty() -> None:
    """绘制图 2：高斯波包时频反比律、经典 FT 频谱尾巴对比与不确定性相图。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6))

    # --- (a) 高斯波包时域形态 ---
    ax_t = axes[0, 0]
    ax_w = axes[0, 1]
    x_grid = np.linspace(-4.5, 4.5, 800)
    w_grid = np.linspace(-7.5, 7.5, 800)
    cols_g = [PALETTE["blue"], PALETTE["green"], PALETTE["red"]]

    for a_val, col in zip(GAUSS_A_LIST, cols_g):
        dx = 1.0 / (2.0 * np.sqrt(a_val))
        dw = np.sqrt(a_val)
        gx = np.exp(-a_val * x_grid**2)
        gw = np.sqrt(np.pi / a_val) * np.exp(-(w_grid**2) / (4.0 * a_val))
        ax_t.plot(x_grid, gx, color=col, linewidth=2.2, label=rf"$a={a_val:.2f}\;(\Delta x={dx:.2f})$")
        ax_w.plot(w_grid, gw, color=col, linewidth=2.2, label=rf"$a={a_val:.2f}\;(\Delta\omega={dw:.2f})$")

    ax_t.set_title(r"(a) 时域高斯波包 $g_a(x) = e^{-a x^2}$（越红越窄）")
    ax_t.set_xlabel(r"时间 / 空间 $x$")
    ax_t.set_ylabel(r"$g_a(x)$")
    ax_t.set_xlim(-4.2, 4.2)
    ax_t.set_ylim(-0.05, 1.18)
    ax_t.legend(loc="upper right", fontsize=8.8)

    ax_w.set_title(r"(b) 频域变换 $\hat{g}_a(\omega) = \sqrt{\pi/a}\,e^{-\omega^2/(4a)}$（越红越宽！）")
    ax_w.set_xlabel(r"角频率 $\omega$")
    ax_w.set_ylabel(r"$\hat{g}_a(\omega)$")
    ax_w.set_xlim(-7.2, 7.2)
    ax_w.set_ylim(-0.15, 3.95)
    ax_w.legend(loc="upper right", fontsize=8.8)
    ax_w.annotate(
        r"时频反比缩放律：" + "\n" + r"时域压窄 $2\times \Leftrightarrow$ 频域展宽 $2\times$" + "\n" + r"恒守 $\Delta x\cdot\Delta\omega = \frac{1}{2}$",
        xy=(1.7, 0.72), xytext=(-6.8, 2.35),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.4),
        fontsize=8.9, color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.94),
    )

    # --- (c) 经典 FT 对偶幅值谱尾巴对比（半对数图） ---
    ax = axes[1, 0]
    w_pos = np.linspace(0.01, 14.0, 1200)
    # 全部归一化使 \hat{f}(0) = 1，纯粹对比频域衰减速率！
    spec_rect = np.abs(np.sin(w_pos) / w_pos)                     # 矩形脉冲 1_[-1,1] / 2 -> sinc(ω) ~ O(1/ω)
    spec_exp = 1.0 / (1.0 + w_pos**2)                             # 双边指数 e^{-|t|} / 2 -> 洛伦兹 ~ O(1/ω^2)
    spec_tri = (np.sin(0.5 * w_pos) / (0.5 * w_pos)) ** 2         # 三角脉冲 max(1-|t|,0) -> sinc^2 ~ O(1/ω^2)
    spec_gauss = np.exp(-(w_pos**2) / 4.0)                        # 高斯 e^{-t^2} / sqrt(π) -> 超指数衰减

    ax.semilogy(w_pos, spec_rect, color=PALETTE["red"], linewidth=1.9, alpha=0.88,
                label=r"矩形脉冲：$|\mathrm{sinc}(\omega)| \sim O(\omega^{-1})$")
    ax.semilogy(w_pos, spec_exp, color=PALETTE["blue"], linewidth=2.2,
                label=r"双边指数 $e^{-|t|}$：$\frac{1}{1+\omega^2} \sim O(\omega^{-2})$")
    ax.semilogy(w_pos, spec_tri, color=PALETTE["orange"], linewidth=1.8, linestyle="--", alpha=0.9,
                label=r"三角脉冲 $\Lambda(t)$：$\mathrm{sinc}^2(\omega/2) \sim O(\omega^{-2})$")
    ax.semilogy(w_pos, spec_gauss, color=PALETTE["green"], linewidth=2.3,
                label=r"高斯函数：$e^{-\omega^2/4}$（超指数衰减）")

    ax.set_title(r"(c) 归一化幅值谱 $|\hat{f}(\omega)/\hat{f}(0)|$ 高频尾巴大比拼")
    ax.set_xlabel(r"角频率 $\omega$")
    ax.set_ylabel(r"归一化幅值谱（对数轴）")
    ax.set_xlim(0.0, 14.0)
    ax.set_ylim(1e-8, 3.0)
    ax.legend(loc="lower left", fontsize=8.2)

    # --- (d) Heisenberg-Pauli-Weyl 时频不确定性原理相图 (Δx, Δω) ---
    ax = axes[1, 1]
    dx_curve = np.linspace(0.16, 2.6, 400)
    dw_bound = 0.5 / dx_curve

    ax.fill_between(dx_curve, 0.0, dw_bound, color=PALETTE["red"], alpha=0.13, label=r"数学绝对禁区：$\Delta x\cdot\Delta\omega < \frac{1}{2}$")
    ax.plot(dx_curve, dw_bound, color=PALETTE["red"], linewidth=2.4, label=r"高斯族极值边界：$\Delta x\cdot\Delta\omega = \frac{1}{2}$")

    # 标出几个代表性高斯波包（严格踩在线上！）
    g_pts_x = [1.0 / (2.0 * np.sqrt(a_v)) for a_v in [0.25, 1.0, 4.0]]
    g_pts_w = [np.sqrt(a_v) for a_v in [0.25, 1.0, 4.0]]
    ax.scatter(g_pts_x, g_pts_w, color=PALETTE["green"], s=70, zorder=6, edgecolor="white", linewidth=1.2,
               label=r"高斯波包 $e^{-a x^2}$（严格取等 $0.500$）")

    # 标出非高斯测试函数：双边指数、平滑多项式脉冲 (1-x^2)^2、三角脉冲 Λ(x)
    # (1) 双边指数 exp(-|x|): Δx = 1/sqrt(2) ≈ 0.7071, Δω = 1.0 => 乘积 0.7071
    dx_e, dw_e = 1.0 / np.sqrt(2.0), 1.0
    # (2) 双边指数 exp(-0.5|x|): Δx = sqrt(2) ≈ 1.4142, Δω = 0.5 => 乘积 0.7071
    # (3) 光滑脉冲 (1-x^2)^2 on [-1,1]: Δx = 1/sqrt(11) ≈ 0.3015, Δω = sqrt(3) ≈ 1.7321 => 乘积 sqrt(3/11) ≈ 0.5222
    dx_poly, dw_poly = 1.0 / np.sqrt(11.0), np.sqrt(3.0)
    # (4) 三角脉冲 max(1-|x|, 0): Δx = 1/sqrt(10) ≈ 0.3162, Δω = sqrt(3) ≈ 1.7321 => 乘积 sqrt(3/10) ≈ 0.5477
    dx_tri, dw_tri = 1.0 / np.sqrt(10.0), np.sqrt(3.0)
    # (5) 拉宽三角脉冲 Λ(x/3): Δx = 3/sqrt(10) ≈ 0.9487, Δω = sqrt(3)/3 ≈ 0.5774 => 乘积 0.5477
    # (6) 双峰干涉波包 (e^{-(x-1.2)^2} + e^{-(x+1.2)^2}): 数值算精确 (Δx, Δω)
    x_bim = np.linspace(-8.0, 8.0, 4001)
    f_bim = np.exp(-((x_bim - 1.2) ** 2)) + np.exp(-((x_bim + 1.2) ** 2))
    df_bim = -2.0 * (x_bim - 1.2) * np.exp(-((x_bim - 1.2) ** 2)) - 2.0 * (x_bim + 1.2) * np.exp(-((x_bim + 1.2) ** 2))
    n2_bim = np.trapezoid(f_bim**2, x_bim)
    dx_bim = np.sqrt(np.trapezoid((x_bim**2) * (f_bim**2), x_bim) / n2_bim)
    dw_bim = np.sqrt(np.trapezoid(df_bim**2, x_bim) / n2_bim)

    ax.scatter([dx_e], [dw_e], color=PALETTE["blue"], marker="s", s=78, zorder=6, edgecolor="white", linewidth=1.1,
               label=rf"双边指数 $e^{{-|x|}}$（$\Delta x\Delta\omega = \frac{{1}}{{\sqrt{{2}}}} \approx 0.707$）")
    ax.scatter([dx_poly], [dw_poly], color=PALETTE["purple"], marker="D", s=72, zorder=6, edgecolor="white", linewidth=1.1,
               label=rf"光滑脉冲 $(1-x^2)^2$（$\Delta x\Delta\omega \approx {dx_poly*dw_poly:.3f}$）")
    ax.scatter([dx_bim], [dw_bim], color=PALETTE["orange"], marker="^", s=85, zorder=6, edgecolor="white", linewidth=1.1,
               label=rf"双峰波包（$\Delta x\Delta\omega \approx {dx_bim*dw_bim:.3f}$）")

    ax.annotate(r"双边指数" + "\n" + r"(尖角抬高 $\Delta\omega$)", xy=(dx_e, dw_e), xytext=(dx_e + 0.30, dw_e + 0.35),
                arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.25), fontsize=8.5, color=PALETTE["blue"])
    ax.annotate("双峰波包", xy=(dx_bim, dw_bim), xytext=(dx_bim + 0.25, dw_bim + 0.30),
                arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.25), fontsize=8.5, color=PALETTE["orange"])

    ax.set_title(r"(d) Heisenberg-Pauli-Weyl 不确定性原理相图 $\Delta x\cdot\Delta\omega \geq \frac{1}{2}$")
    ax.set_xlabel(r"时域标准差 $\Delta x$")
    ax.set_ylabel(r"频域标准差 $\Delta\omega$")
    ax.set_xlim(0.0, 2.55)
    ax.set_ylim(0.0, 3.05)
    ax.legend(loc="upper right", fontsize=8.0)

    fig.suptitle("连续傅里叶变换：高斯自对偶、频谱衰减律与时频不确定性原理全景", fontsize=14.5, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    save_fig(fig, "ch27_fourier_transform_and_uncertainty.png")
    plt.close(fig)


if __name__ == "__main__":
    apply_style()
    run_symbolic_and_numeric_verifications()
    plot_fourier_series_and_gibbs()
    plot_fourier_transform_and_uncertainty()
