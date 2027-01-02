"""
第 31 章：希尔伯特空间与线性算子初探 — 符号/数值验证与高清可视化脚本

生成图像：
1. assets/ch31_legendre_projection_and_parseval.png
   - (a) L^2[-1, 1] 中前 5 阶归一化 Legendre 标准正交基 e_0 ~ e_4
   - (b) 例题 31.1：f(x) = |x| 在 [-1, 1] 上的 Legendre 正交投影逼近
   - (c) 不连续阶跃函数 sgn(x) 的 Legendre L^2 正交投影逼近
   - (d) Parseval 勾股残差衰减双对数对比（e^x 超指数 vs |x| O(N^-1.5) vs sgn(x) O(N^-0.5)）
2. assets/ch31_riesz_unbounded_and_compact_spectrum.png
   - (a) L^2[0,1] 中点求值泛函 delta_0 无界反例：单位 L^2 范数尖峰脉冲在 x=0 爆破
   - (b) 例题 31.3 紧自伴积分算子 K(x,y)=min(x,y) 的前 4 个标准正交特征函数
   - (c) 紧自伴算子离散特征值按 O(1/n^2)->0 归零 vs 非紧乘法算子 M 连续谱铺满 [0,1]
   - (d) 紧自伴算子核函数 K(x, 0.6) = min(x, 0.6) 的截断谱展开重构（预告 Ch 32 Mercer 定理！）

运行环境：conda activate mathexpert
"""

import numpy as np
import sympy as sp
from scipy import integrate
from scipy.special import eval_legendre
import matplotlib.pyplot as plt

from plot_style import apply_style, save_fig, PALETTE

# ===================== 可调参数区 =====================
LEG_X_POINTS = 600
LEG_MAX_DEG = 32
DISC_N = 100       # 离散化核矩阵维数，检验紧算子 vs 乘法算子谱分布
SLICE_Y0 = 0.6     # 核函数 K(x, y0) = min(x, y0) 的切片位置
# =====================================================


def legendre_orthonormal(k: int, x: np.ndarray) -> np.ndarray:
    """返回 L^2[-1, 1] 上第 k 阶归一化 Legendre 标准正交多项式 e_k(x) = sqrt((2k+1)/2) P_k(x)。"""
    return np.sqrt((2.0 * k + 1.0) / 2.0) * eval_legendre(k, x)


def compute_legendre_coeffs_gauss(func, max_deg: int, n_quad: int = 200) -> np.ndarray:
    """利用高精度分段 Gauss-Legendre 求积计算 c_k = <e_k, f> = \int_{-1}^1 e_k(x) f(x) dx。"""
    # 分 [-1, 0] 与 [0, 1] 两段积分，精准处理 x=0 处不可微/间断奇点！
    nodes, weights = np.polynomial.legendre.leggauss(n_quad)
    # 映射到 [-1, 0] 与 [0, 1]
    x_left = 0.5 * (nodes - 1.0)
    w_left = 0.5 * weights
    x_right = 0.5 * (nodes + 1.0)
    w_right = 0.5 * weights
    xs = np.concatenate([x_left, x_right])
    ws = np.concatenate([w_left, w_right])
    fvals = func(xs)

    coeffs = np.zeros(max_deg + 1)
    for k in range(max_deg + 1):
        coeffs[k] = float(np.sum(ws * legendre_orthonormal(k, xs) * fvals))
    return coeffs


def run_symbolic_and_numeric_verifications() -> None:
    """对本章所有核心例题与定理结论执行 SymPy 符号与 NumPy/SciPy 数值双校验。"""
    print("=" * 74)
    print("第 31 章：希尔伯特空间与线性算子初探 — 符号与数值验证")
    print("=" * 74)

    x = sp.Symbol("x", real=True)

    # 1. 例题 31.1：符号构造 e_0 ~ e_4 并求 |x| 的精确 Legendre 投影多项式 P_2(x), P_4(x)
    e_syms = [sp.sqrt(sp.Rational(2 * k + 1, 2)) * sp.legendre(k, x) for k in range(5)]
    # 验证正交性矩阵 G_{ij} = <e_i, e_j> == I_5
    gram_err = 0
    for i in range(5):
        for j in range(5):
            val = sp.integrate(e_syms[i] * e_syms[j], (x, -1, 1))
            if val != (1 if i == j else 0):
                gram_err += 1
    print(f"[例题 31.1] Legendre 标准正交基 e_0~e_4 正交检验错误数 = {gram_err}")

    # 计算 c_k = \int_{-1}^1 e_k(x) |x| dx = 2 * \int_0^1 e_k(x) x dx (k 偶), 0 (k 奇)
    c_syms = []
    for k in range(5):
        if k % 2 == 1:
            ck = sp.Integer(0)
        else:
            ck = sp.simplify(2 * sp.integrate(e_syms[k] * x, (x, 0, 1)))
        c_syms.append(ck)
        print(f"  c_{k} = <e_{k}, |x|> = {ck}")

    P2_sym = sp.expand(sum(c_syms[k] * e_syms[k] for k in range(3)))
    P4_sym = sp.expand(sum(c_syms[k] * e_syms[k] for k in range(5)))
    norm_f_sq = sp.integrate(x**2, (x, -1, 1))  # |||x|||_2^2 = 2/3
    err2_sq = sp.simplify(norm_f_sq - sum(c_syms[k] ** 2 for k in range(3)))
    err4_sq = sp.simplify(norm_f_sq - sum(c_syms[k] ** 2 for k in range(5)))
    # 直接积分验证勾股定理 ||f - P4||^2 == ||f||^2 - \sum c_k^2
    err4_direct = sp.simplify(2 * sp.integrate((x - P4_sym) ** 2, (x, 0, 1)))
    print(f"  最佳 2 阶投影 P_2(x) = {P2_sym}")
    print(f"  最佳 4 阶投影 P_4(x) = {P4_sym}")
    print(f"  ||f||_2^2 = {norm_f_sq}, Parseval 残差平方：N=2 -> {err2_sq} ({float(err2_sq):.6e}), "
          f"N=4 -> {err4_sq} ({float(err4_sq):.6e})")
    print(f"  直接积分验证 ||f - P_4||_2^2 - Parseval残差 = {sp.simplify(err4_direct - err4_sq)}")

    # 2. 例题 31.2：Riesz 表示元 g(x) = x * 1_{[0, 1/2]}(x) 范数
    norm_g = sp.sqrt(sp.integrate(x**2, (x, 0, sp.Rational(1, 2))))
    print(f"\n[例题 31.2] Riesz 代表元 ||g||_L2 = {sp.simplify(norm_g)} = {float(norm_g):.6f}")

    # 3. 例题 31.3：紧自伴积分算子 (Tf)(x) = \int_0^1 min(x, y) f(y) dy
    y = sp.Symbol("y", real=True)
    # 计算 Hilbert-Schmidt 范数平方 \int_0^1 \int_0^1 min(x, y)^2 dy dx
    hs_sq = sp.integrate(
        sp.integrate(y**2, (y, 0, x)) + sp.integrate(x**2, (y, x, 1)),
        (x, 0, 1),
    )
    trace_K = sp.integrate(x, (x, 0, 1))
    # 数值中点离散检验前 6 个特征值与理论 lambda_n = 1 / ((n - 0.5)*pi)^2 对比
    n_disc = 300
    h = 1.0 / n_disc
    grid = (np.arange(n_disc) + 0.5) * h
    K_mat = np.minimum(grid[:, None], grid[None, :]) * h
    eigs_num = np.sort(np.linalg.eigvalsh(K_mat))[::-1]
    n_idx = np.arange(1, 7)
    eigs_exact = 1.0 / (((n_idx - 0.5) * np.pi) ** 2)
    rel_err = np.max(np.abs(eigs_num[:6] - eigs_exact) / eigs_exact)
    # 检验 Parseval / Hilbert-Schmidt 谱平方和：sum_{n=1}^\infty 1/((n-0.5)pi)^4 == 1/6
    n_sum = np.arange(1, 20001)
    lam_all = 1.0 / (((n_sum - 0.5) * np.pi) ** 2)
    print(f"\n[例题 31.3] K(x,y) = min(x,y):")
    print(f"  迹 int_0^1 K(x,x) dx = {trace_K}, 谱和 sum lam_n (前20000项) = {np.sum(lam_all):.8f}")
    print(f"  ||K||_HS^2 = {hs_sq} = {float(hs_sq):.8f}, 谱平方和 sum lam_n^2 = {np.sum(lam_all**2):.8f}")
    print(f"  算子范数 ||T||_op = lam_1 = 4/pi^2 = {eigs_exact[0]:.8f}")
    print(f"  N=300 离散矩阵前 6 阶特征值相对误差 = {rel_err:.3e}")
    print("=" * 74)


def plot_legendre_projection_and_parseval() -> None:
    """绘制图 1：Legendre 标准正交基、|x| 与 sgn(x) 的正交投影逼近及 Parseval 误差衰减。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(15.0, 11.4))
    ax1, ax2, ax3, ax4 = axes.ravel()

    xg = np.linspace(-1.0, 1.0, LEG_X_POINTS)

    # ---------- (a) 前 5 阶归一化 Legendre 标准正交基 e_0 ~ e_4 ----------
    cols_a = [PALETTE["gray"], PALETTE["blue"], PALETTE["green"], PALETTE["orange"], PALETTE["red"]]
    for k, col in enumerate(cols_a):
        ax1.plot(xg, legendre_orthonormal(k, xg), color=col, linewidth=2.3,
                 label=rf"$e_{k}(x) = \sqrt{{\frac{{{2*k+1}}}{{2}}}}\,P_{k}(x)$")
    ax1.axhline(0.0, color="#94a3b8", linewidth=1.0, linestyle=":")
    ax1.annotate(
        r"标准正交性：$\langle e_j, e_k\rangle = \int_{-1}^1 e_j(x)e_k(x)\,dx = \delta_{jk}$" + "\n"
        + r"构成无穷维可分 Hilbert 空间 $L^2[-1,1]$ 的完全标准正交基！",
        xy=(0.0, legendre_orthonormal(2, np.array([0.0]))[0]), xytext=(-0.95, -1.88),
        fontsize=8.3, fontweight="bold", color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#f8fafc", edgecolor="#64748b", alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["green"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax1.set_xlim(-1.03, 1.03)
    ax1.set_ylim(-2.15, 2.35)
    ax1.set_xlabel("$x \\in [-1, 1]$", fontsize=10.5)
    ax1.set_ylabel("$e_k(x)$", fontsize=10.5)
    ax1.legend(loc="upper center", ncol=2, fontsize=8.0, framealpha=0.95)
    ax1.set_title(r"(a) $L^2[-1,1]$ 中的前 5 阶归一化 Legendre 标准正交基", fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (b) 例题 31.1：f(x) = |x| 的正交投影逼近 ----------
    c_abs = compute_legendre_coeffs_gauss(np.abs, LEG_MAX_DEG)
    ax2.plot(xg, np.abs(xg), color=PALETTE["dark"], linewidth=2.8, label=r"目标函数 $f(x) = |x|$（原点不可微！）", zorder=5)
    for deg, col, ls in [(0, PALETTE["gray"], ":"), (2, PALETTE["orange"], "--"),
                         (4, PALETTE["blue"], "-."), (10, PALETTE["red"], "-")]:
        approx = sum(c_abs[k] * legendre_orthonormal(k, xg) for k in range(deg + 1))
        err_l2 = np.sqrt(max(2.0 / 3.0 - float(np.sum(c_abs[:deg + 1] ** 2)), 0.0))
        ax2.plot(xg, approx, color=col, linestyle=ls, linewidth=2.1,
                 label=rf"$N={deg}$ 阶最佳 $L^2$ 投影（$\|f - P_N f\|_2 = {err_l2:.4f}$）")
    ax2.annotate(
        r"最佳 2 阶：$P_2(x)=\frac{3}{16}+\frac{15}{16}x^2$" + "\n"
        + r"最佳 4 阶：$P_4(x)=\frac{15}{128}+\frac{105}{64}x^2-\frac{105}{128}x^4$" + "\n"
        + r"原点无泰勒展开，但 $L^2$ 投影稳如泰山！",
        xy=(0.0, 15.0 / 128.0), xytext=(-0.50, 0.72),
        fontsize=8.0, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax2.set_xlim(-1.03, 1.03)
    ax2.set_ylim(-0.08, 1.56)
    ax2.set_xlabel("$x \\in [-1, 1]$", fontsize=10.5)
    ax2.set_ylabel("$P_N f(x)$", fontsize=10.5)
    ax2.legend(loc="upper center", ncol=2, fontsize=7.6, framealpha=0.95)
    ax2.set_title(r"(b) 例题 31.1：$f(x)=|x|$ 在 $L^2[-1,1]$ 上的最佳多项式投影", fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (c) 阶跃函数 sgn(x) 的 Legendre L^2 正交投影 ----------
    sgn_func = lambda t: np.where(t >= 0.0, 1.0, -1.0)
    c_sgn = compute_legendre_coeffs_gauss(sgn_func, LEG_MAX_DEG)
    ax3.plot([-1.0, 0.0], [-1.0, -1.0], color=PALETTE["dark"], linewidth=2.6, label=r"阶跃函数 $f(x)=\mathrm{sgn}(x)$（$x=0$ 断崖）")
    ax3.plot([0.0, 1.0], [1.0, 1.0], color=PALETTE["dark"], linewidth=2.6)
    for deg, col, ls in [(1, PALETTE["gray"], ":"), (5, PALETTE["orange"], "--"),
                         (15, PALETTE["teal"], "-."), (31, PALETTE["purple"], "-")]:
        approx = sum(c_sgn[k] * legendre_orthonormal(k, xg) for k in range(deg + 1))
        err_l2 = np.sqrt(max(2.0 - float(np.sum(c_sgn[:deg + 1] ** 2)), 0.0))
        ax3.plot(xg, approx, color=col, linestyle=ls, linewidth=2.0,
                 label=rf"$N={deg}$ 阶投影（$\|f - P_N f\|_2 = {err_l2:.3f}$）")
    ax3.annotate(
        r"即使存在跳变间断，多项式在 $L^2$ 意义下" + "\n"
        + r"仍强收敛：$\|f - P_N f\|_{L^2} \to 0$！" + "\n"
        + r"（断崖旁重现类似 Ch 27 的 Gibbs 过冲）",
        xy=(0.06, 1.16), xytext=(0.18, -0.58),
        fontsize=8.1, fontweight="bold", color=PALETTE["purple"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#faf5ff", edgecolor=PALETTE["purple"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["purple"], lw=1.4, connectionstyle="arc3,rad=-0.16"),
    )
    ax3.set_xlim(-1.03, 1.03)
    ax3.set_ylim(-1.42, 1.48)
    ax3.set_xlabel("$x \\in [-1, 1]$", fontsize=10.5)
    ax3.set_ylabel("$P_N f(x)$", fontsize=10.5)
    ax3.legend(loc="upper left", fontsize=7.9, framealpha=0.95)
    ax3.set_title(r"(c) 不连续阶跃函数 $\mathrm{sgn}(x)$ 的 Legendre $L^2$ 正交投影", fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (d) Parseval 勾股残差 ||f - P_N f||_2 随阶数 N 衰减对比 ----------
    c_exp = compute_legendre_coeffs_gauss(np.exp, LEG_MAX_DEG)
    norm_exp_sq = float(0.5 * (np.exp(2.0) - np.exp(-2.0)))  # \int_{-1}^1 e^{2x} dx = sinh(2)
    ns = np.arange(1, LEG_MAX_DEG + 1)

    err_sgn = np.array([np.sqrt(max(2.0 - float(np.sum(c_sgn[:n + 1] ** 2)), 1e-16)) for n in ns])
    err_abs = np.array([np.sqrt(max(2.0 / 3.0 - float(np.sum(c_abs[:n + 1] ** 2)), 1e-16)) for n in ns])
    # 对 e^x 用高精度直接误差避免大数相减截断（在 1e-15 附近更精准）
    nodes_e, weights_e = np.polynomial.legendre.leggauss(120)
    err_exp = []
    for n in ns:
        approx_e = sum(c_exp[k] * legendre_orthonormal(k, nodes_e) for k in range(n + 1))
        val_e = np.sqrt(float(np.sum(weights_e * (np.exp(nodes_e) - approx_e) ** 2)))
        err_exp.append(max(val_e, 1e-16))
    err_exp = np.array(err_exp)

    ax4.loglog(ns, err_sgn, "s-", color=PALETTE["purple"], markersize=4.5, linewidth=2.2,
               label=r"$\mathrm{sgn}(x)$（跳变间断）：$\|f - P_N f\|_2 \sim O(N^{-1/2})$")
    ax4.loglog(ns, err_abs, "o-", color=PALETTE["blue"], markersize=4.5, linewidth=2.3,
               label=r"$|x|$（连续有尖角）：$\|f - P_N f\|_2 \sim O(N^{-3/2})$")
    ax4.loglog(ns[:14], err_exp[:14], "^-", color=PALETTE["green"], markersize=5.2, linewidth=2.4,
               label=r"$e^x$（整函数解析）：超指数坠落，$N=12$ 即达 $10^{-13}$！")
    # 辅助斜率参考线
    ax4.loglog(ns[2:], 1.15 * ns[2:] ** (-0.5), ":", color=PALETTE["purple"], linewidth=1.4, alpha=0.7)
    ax4.loglog(ns[2:], 0.45 * ns[2:] ** (-1.5), ":", color=PALETTE["blue"], linewidth=1.4, alpha=0.7)
    ax4.annotate(
        r"Parseval 勾股误差定律：" + "\n"
        + r"$\|f - P_N f\|_2^2 = \|f\|_2^2 - \sum_{k=0}^N |\langle e_k, f\rangle|^2$" + "\n"
        + r"函数越光滑，正交投影能量收敛越快！",
        xy=(10, err_abs[9]), xytext=(1.2, 2.0e-8),
        fontsize=8.2, fontweight="bold", color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#f8fafc", edgecolor="#64748b", alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.4, connectionstyle="arc3,rad=0.16"),
    )
    ax4.set_xlim(0.9, LEG_MAX_DEG + 4)
    ax4.set_ylim(1e-16, 3.0)
    ax4.set_xlabel("投影多项式阶数 $N$（对数尺度）", fontsize=10.5)
    ax4.set_ylabel(r"$L^2$ 最佳逼近误差 $\|f - P_N f\|_{L^2}$（对数尺度）", fontsize=10.5)
    ax4.legend(loc="lower left", fontsize=7.9, framealpha=0.95)
    ax4.set_title(r"(d) Parseval 能量误差阶梯：不同光滑度函数的投影收敛速度", fontsize=11.0, fontweight="bold", pad=8)

    fig.suptitle(r"第 31 章核心直觉（一）：希尔伯特空间正交投影、Legendre 基与 Parseval 能量守恒",
                 fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch31_legendre_projection_and_parseval.png")
    plt.close(fig)


def plot_riesz_unbounded_and_compact_spectrum() -> None:
    """绘制图 2：L^2 点求值无界反例、紧自伴算子特征函数、紧谱归零 vs 连续谱、以及核谱重构。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(15.0, 11.4))
    ax1, ax2, ax3, ax4 = axes.ravel()

    # ---------- (a) L^2[0,1] 中点求值泛函 delta_0(u) = u(0) 无界反例 ----------
    # 构造三角脉冲 u_n(x) = sqrt(3n) * max(1 - n*x, 0)，其 L^2 范数恒等于 1！
    # 验证：\int_0^{1/n} 3n (1 - nx)^2 dx = 3n * (1/(3n)) = 1！但 u_n(0) = sqrt(3n) -> inf！
    x01 = np.linspace(0.0, 1.0, 1000)
    for n_val, col in zip([2, 8, 32, 128], [PALETTE["blue"], PALETTE["teal"], PALETTE["orange"], PALETTE["red"]]):
        u_n = np.sqrt(3.0 * n_val) * np.maximum(1.0 - n_val * x01, 0.0)
        ax1.plot(x01, u_n, color=col, linewidth=2.3,
                 label=rf"$u_{{{n_val}}}(x)$：$\|u_n\|_{{L^2}} \equiv 1$，但 $\delta_0(u_n)=u_n(0)=\sqrt{{{3*n_val}}}\approx {np.sqrt(3*n_val):.1f}$")
        ax1.fill_between(x01, 0.0, u_n, color=col, alpha=0.10)
    ax1.annotate(
        r"单位 $L^2$ 球面上的尖峰爆破：" + "\n"
        + r"$\int_0^1 |u_n(x)|^2\,dx = 1$ 始终不变，" + "\n"
        + r"但原点取值 $\delta_0(u_n) = \sqrt{3n} \to +\infty$！" + "\n"
        + r"$\Rightarrow$ $L^2[0,1]$ 中点求值无界，绝无 Riesz 代表元！" + "\n"
        + r"（这正是 Ch 32 构造 RKHS 的直接动因！）",
        xy=(0.012, np.sqrt(3.0 * 128) * 0.85), xytext=(0.24, 9.2),
        fontsize=8.2, fontweight="bold", color=PALETTE["red"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5, connectionstyle="arc3,rad=0.14"),
    )
    ax1.set_xlim(-0.02, 0.65)
    ax1.set_ylim(-0.5, 22.0)
    ax1.set_xlabel("$x \\in [0, 1]$（局部放大至 $[0, 0.65]$）", fontsize=10.5)
    ax1.set_ylabel("$u_n(x)$", fontsize=10.5)
    ax1.legend(loc="upper right", fontsize=7.9, framealpha=0.95)
    ax1.set_title(r"(a) 无穷维惊奇：点求值泛函 $\delta_0(f)=f(0)$ 在 $L^2[0,1]$ 上无界",
                  fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (b) 例题 31.3 紧自伴积分算子 K(x,y)=min(x,y) 的前 4 阶特征函数 ----------
    x_e = np.linspace(0.0, 1.0, 500)
    cols_b = [PALETTE["blue"], PALETTE["green"], PALETTE["orange"], PALETTE["purple"]]
    for n, col in zip([1, 2, 3, 4], cols_b):
        om = (n - 0.5) * np.pi
        lam = 1.0 / (om ** 2)
        e_n = np.sqrt(2.0) * np.sin(om * x_e)
        ax2.plot(x_e, e_n, color=col, linewidth=2.3,
                 label=rf"$e_{n}(x)=\sqrt{{2}}\sin\!\left(\frac{{{2*n-1}\pi}}{{2}}x\right)$，$\lambda_{n} \approx {lam:.4f}$")
    ax2.axhline(0.0, color="#94a3b8", linewidth=1.0, linestyle=":")
    ax2.annotate(
        r"边界条件 $e_n(0)=0,\; e_n'(1)=0$：" + "\n"
        + r"特征值 $\lambda_n = \frac{1}{(n-\frac{1}{2})^2\pi^2} \to 0$，" + "\n"
        + r"阶数越高振荡越剧烈、能量权越微弱！",
        xy=(1.0, np.sqrt(2.0)), xytext=(0.04, -2.08),
        fontsize=8.1, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.4, connectionstyle="arc3,rad=0.18"),
    )
    ax2.set_xlim(-0.02, 1.03)
    ax2.set_ylim(-2.22, 2.28)
    ax2.set_xlabel("$x \\in [0, 1]$", fontsize=10.5)
    ax2.set_ylabel("$e_n(x)$", fontsize=10.5)
    ax2.legend(loc="upper center", ncol=2, fontsize=7.6, framealpha=0.95)
    ax2.set_title(r"(b) 例题 31.3：紧自伴算子 $(Tf)(x)=\int_0^1 \min(x,y)f(y)\,dy$ 特征函数",
                  fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (c) 紧算子离散谱 O(1/n^2) 归零 vs 非紧乘法算子 M 连续谱铺满 [0,1] ----------
    h = 1.0 / DISC_N
    grid = (np.arange(DISC_N) + 0.5) * h
    K_mat = np.minimum(grid[:, None], grid[None, :]) * h
    eigs_K = np.sort(np.linalg.eigvalsh(K_mat))[::-1]
    eigs_M = np.sort(grid)[::-1]  # 乘法算子 (Mf)(x) = x f(x) 的离散特征值即节点本身
    idx = np.arange(1, DISC_N + 1)
    eigs_K_theory = 1.0 / (((idx - 0.5) * np.pi) ** 2)

    ax3.semilogy(idx, eigs_M, "s", color=PALETTE["red"], markersize=3.6, alpha=0.80,
                 label=r"非紧自伴乘法算子 $(Mf)(x)=xf(x)$（离散谱铺满 $[0,1]$，不归零！）")
    ax3.semilogy(idx, eigs_K_theory, "--", color=PALETTE["dark"], linewidth=1.8,
                 label=r"紧算子理论谱 $\lambda_n = \frac{1}{(n-1/2)^2\pi^2} \sim O(n^{-2})$")
    ax3.semilogy(idx, eigs_K, "o", color=PALETTE["blue"], markersize=4.0, alpha=0.88,
                 label=rf"紧算子 $N={DISC_N}$ 离散化特征值（快速俯冲至 $0$）")
    ax3.annotate(
        r"紧自伴算子谱定理的核心特征：" + "\n"
        + r"非零特征值必为可数离散点列且唯一聚点为 $0$！" + "\n"
        + r"（最大特征值 $\lambda_1 = \frac{4}{\pi^2} \approx 0.4053 = \|T\|_{\mathrm{op}}$）",
        xy=(1, eigs_K[0]), xytext=(18, 2.5e-2),
        fontsize=8.1, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax3.set_xlim(0, DISC_N + 3)
    ax3.set_ylim(1.2e-6, 3.0)
    ax3.set_xlabel("特征值排序下标 $n$（按从大到小）", fontsize=10.5)
    ax3.set_ylabel("特征值大小 $\\lambda_n$（对数尺度）", fontsize=10.5)
    ax3.legend(loc="lower left", fontsize=7.8, framealpha=0.95)
    ax3.set_title(r"(c) 紧算子离散归零谱 vs 非紧乘法算子连续谱大对比", fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (d) 核函数切片 K(x, 0.6) = min(x, 0.6) 的截断谱展开重构 ----------
    k_true = np.minimum(x_e, SLICE_Y0)
    ax4.plot(x_e, k_true, color=PALETTE["dark"], linewidth=2.9, label=rf"真实核切片 $K(x, {SLICE_Y0}) = \min(x, {SLICE_Y0})$", zorder=5)
    for m_trunc, col, ls in [(1, PALETTE["gray"], ":"), (2, PALETTE["orange"], "--"),
                             (5, PALETTE["teal"], "-."), (20, PALETTE["red"], "-")]:
        k_rec = np.zeros_like(x_e)
        for n in range(1, m_trunc + 1):
            om = (n - 0.5) * np.pi
            lam = 1.0 / (om ** 2)
            k_rec += lam * (np.sqrt(2.0) * np.sin(om * x_e)) * (np.sqrt(2.0) * np.sin(om * SLICE_Y0))
        max_err = float(np.max(np.abs(k_rec - k_true)))
        ax4.plot(x_e, k_rec, color=col, linestyle=ls, linewidth=2.1,
                 label=rf"截断 $m={m_trunc}$ 项展开（最大误差 ${max_err:.4f}$）")
    ax4.axvline(SLICE_Y0, color="#94a3b8", linestyle=":", linewidth=1.2)
    ax4.annotate(
        r"紧自伴算子谱展开预告 Ch 32 Mercer 定理：" + "\n"
        + r"$K(x, y) = \sum_{n=1}^\infty \lambda_n\,e_n(x)\,e_n(y)$" + "\n"
        + r"仅 20 个光滑正弦模态即可把折线核一致精准拼出！",
        xy=(SLICE_Y0, SLICE_Y0), xytext=(0.04, 0.56),
        fontsize=8.1, fontweight="bold", color=PALETTE["red"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.4, connectionstyle="arc3,rad=-0.12"),
    )
    ax4.set_xlim(-0.02, 1.02)
    ax4.set_ylim(-0.04, 0.78)
    ax4.set_xlabel("$x \\in [0, 1]$", fontsize=10.5)
    ax4.set_ylabel(rf"$K(x, {SLICE_Y0})$", fontsize=10.5)
    ax4.legend(loc="lower right", fontsize=7.9, framealpha=0.95)
    ax4.set_title(rf"(d) 核函数切片 $K(x,{SLICE_Y0})=\min(x,{SLICE_Y0})$ 的谱分解重构", fontsize=11.0, fontweight="bold", pad=8)

    fig.suptitle(r"第 31 章核心直觉（二）：Riesz 无界反例、紧自伴算子谱分解与 Mercer 前奏",
                 fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch31_riesz_unbounded_and_compact_spectrum.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_legendre_projection_and_parseval()
    plot_riesz_unbounded_and_compact_spectrum()
