"""
第 07 章配套脚本：Lagrange 中值定理几何平行切线、一元凸函数的弦切双界、
不同阶数泰勒多项式逐阶逼近误差、以及 Cauchy 光滑非解析函数 e^(-1/x^2) 可视化与符号/数值验证。

生成图像：
1. assets/ch07_mvt_and_convexity.png
   - 左图：Lagrange 中值定理几何全景（区间两端点割线与中值点 ξ 处严格平行的切线）
   - 右图：一元严格凸函数几何全景（任意割线弦恒在曲线上方，任意支撑切线恒托在曲线下方，驻点即全局最小）
2. assets/ch07_taylor_and_cauchy_counterexample.png
   - 左图：sin(x) 在 x_0 = 0 处的 1/3/5/7 阶 Maclaurin 多项式逐阶逼近对比
   - 右图：C^∞ 非解析反例 f(x) = exp(-1/x^2)（原点任意阶导数为 0，泰勒级数恒为 0 却不等于原函数）

终端输出：
- 使用 SymPy、NumPy 与 SciPy 验证：
  1. 链式/反函数/Leibniz 高阶求导法则与五大 Maclaurin 泰勒展开；
  2. 洛必达法则经典失效反例（原极限存在，但导数比震荡无极限）；
  3. Lagrange 中值点 ξ 精确求解与斜率吻合度；
  4. sin(0.5) 各阶泰勒逼近真实误差 vs Lagrange 余项理论上界；
  5. Cauchy 非解析函数 exp(-1/x^2) 压垮高次幂函数与凸性 Young 不等式数值检验。
"""

import math
import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import sympy as sp
from scipy import optimize

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
MVT_A = 0.35               # 图 1 左图：Lagrange 中值定理左端点 a
MVT_B = 2.65               # 图 1 左图：Lagrange 中值定理右端点 b
CONV_X1 = -0.75            # 图 1 右图：凸函数割线左端点 x_1
CONV_X2 = 1.95             # 图 1 右图：凸函数割线右端点 x_2
CONV_XTAN = 1.35           # 图 1 右图：凸函数支撑切线切点 x_0
TAYLOR_TEST_X = 0.5        # 数值验证：检测 sin(x) 泰勒截断误差的测试点
TAYLOR_X_LIM = 4.2         # 图 2 左图：泰勒多项式可视化横轴范围 [-L, L]
# ==============================================================================


def _mvt_func(x: np.ndarray | float) -> np.ndarray | float:
    """图 1 左图测试光滑函数 f(x) = sin(1.3x) + 0.45x + 0.6。"""
    return np.sin(1.3 * x) + 0.45 * x + 0.6


def _mvt_deriv(x: np.ndarray | float) -> np.ndarray | float:
    """f(x) 的精确导数 f'(x) = 1.3 cos(1.3x) + 0.45。"""
    return 1.3 * np.cos(1.3 * x) + 0.45


def _convex_func(x: np.ndarray | float) -> np.ndarray | float:
    """图 1 右图严格凸函数 g(x) = 0.55 exp(0.75x) - 0.55x + 0.25（二阶导数恒正）。"""
    return 0.55 * np.exp(0.75 * x) - 0.55 * x + 0.25


def _convex_deriv(x: np.ndarray | float) -> np.ndarray | float:
    """g(x) 的一阶导数 g'(x) = 0.4125 exp(0.75x) - 0.55。"""
    return 0.55 * 0.75 * np.exp(0.75 * x) - 0.55


def _cauchy_flat(x: np.ndarray) -> np.ndarray:
    """Cauchy 光滑非解析函数：x != 0 时为 exp(-1/x^2)，x = 0 时为 0。"""
    out = np.zeros_like(x, dtype=float)
    mask = np.abs(x) > 1e-12
    # 防止极小 x 导致 exp(-1/x^2) 数值下溢报警（安全截断）
    inv_sq = np.minimum(1.0 / (x[mask] ** 2), 700.0)
    out[mask] = np.exp(-inv_sq)
    return out


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 07 章导数、洛必达反例、中值定理、泰勒余项与凸性不等式的符号与数值验证。"""
    print("=" * 78)
    print("第 07 章核心数学命题：SymPy 符号与 NumPy / SciPy 数值验证")
    print("=" * 78)

    # 1. SymPy 符号求导、Leibniz 高阶导数与 Maclaurin 展开验证
    x = sp.symbols("x", real=True)
    d_atan = sp.simplify(sp.diff(sp.atan(x), x))
    d_xx = sp.simplify(sp.diff(x ** x, x))
    # 验证 Leibniz 公式：(x^2 * exp(x)) 的 4 阶导数
    d4_direct = sp.expand(sp.diff(x ** 2 * sp.exp(x), x, 4))
    d4_leibniz = sp.expand(
        sum(sp.binomial(4, k) * sp.diff(x ** 2, x, k) * sp.diff(sp.exp(x), x, 4 - k) for k in range(5))
    )
    print("[1] SymPy 导数法则与 Maclaurin 泰勒展开符号验证:")
    print(f"    (arctan x)' = {d_atan},   (x^x)' = {d_xx}")
    print(f"    Leibniz 公式验证 (x^2 e^x)^(4): 直接求导 == 展开求和? -> {sp.simplify(d4_direct - d4_leibniz) == 0}")
    print(f"    sin(x) 7阶 Maclaurin:  {sp.series(sp.sin(x), x, 0, 8)}")
    print(f"    ln(1+x) 5阶 Maclaurin: {sp.series(sp.log(1 + x), x, 0, 6)}")
    lim_peano = sp.limit((sp.tan(x) - sp.sin(x)) / x ** 3, x, 0)
    print(f"    例题 7.2 泰勒秒杀极限: lim_(x->0) (tan x - sin x)/x^3 = {lim_peano}")

    # 2. 洛必达法则经典失效反例（原极限存在，但导数比震荡无极限！）
    lim_orig_inf = sp.limit((x + sp.sin(x)) / x, x, sp.oo)
    lim_lh_inf = sp.limit(sp.diff(x + sp.sin(x), x) / sp.diff(x, x), x, sp.oo)
    lim_orig_zero = sp.limit(x ** 2 * sp.sin(1 / x) / sp.sin(x), x, 0)
    lim_lh_zero = sp.limit(sp.diff(x ** 2 * sp.sin(1 / x), x) / sp.diff(sp.sin(x), x), x, 0)
    print("\n[2] 洛必达法则失效反例验证（导数比无极限 != 原极限不存在！）:")
    print(f"    (x+sin x)/x (x->∞): 原极限 = {lim_orig_inf},  导数比极限 = {lim_lh_inf}")
    print(f"    x^2*sin(1/x)/sin x (x->0): 原极限 = {lim_orig_zero},  导数比极限 = {lim_lh_zero}")

    # 3. Lagrange 中值点 ξ 精确数值求解
    secant_slope = (_mvt_func(MVT_B) - _mvt_func(MVT_A)) / (MVT_B - MVT_A)
    xi = optimize.brentq(lambda t: _mvt_deriv(t) - secant_slope, MVT_A, MVT_B, xtol=1e-15)
    print("\n[3] Lagrange 中值定理数值验证（f(x) = sin(1.3x) + 0.45x + 0.6 在 [0.35, 2.65]）:")
    print(f"    割线斜率 = {secant_slope:.12f},  中值点 ξ = {xi:.12f},  |f'(ξ) - 割线斜率| = {abs(_mvt_deriv(xi) - secant_slope):.2e}")

    # 4. sin(x) 在 x = 0.5 处各阶泰勒截断真实误差 vs Lagrange 余项理论上界
    x0 = TAYLOR_TEST_X
    exact_sin = math.sin(x0)
    print(f"\n[4] sin({x0}) 泰勒多项式截断误差 vs Lagrange 余项上界 |x|^(n+2)/(n+2)!（利用偶次项为 0）:")
    for order in [1, 3, 5, 7]:
        # sin(x) 仅含奇数项：order 阶多项式实际等价于 order+1 阶展开，故 Lagrange 余项阶次为 order+2！
        approx = sum(((-1) ** k) * (x0 ** (2 * k + 1)) / math.factorial(2 * k + 1) for k in range((order + 1) // 2))
        true_err = abs(exact_sin - approx)
        lagrange_bound = (abs(x0) ** (order + 2)) / math.factorial(order + 2)
        print(f"    P_{order}({x0}) = {approx:.12f} | 真实误差 = {true_err:.3e} <= Lagrange 上界 = {lagrange_bound:.3e}")

    # 5. Cauchy 非解析函数 e^(-1/x^2) 压垮 x^10，以及 Young 不等式数值检验
    print("\n[5] Cauchy 光滑非解析函数 e^(-1/x^2) 在原点衰减检验与 Young 不等式:")
    for xv in [0.5, 0.25, 0.15, 0.10]:
        ratio = math.exp(-1.0 / (xv ** 2)) / (xv ** 10)
        print(f"    x = {xv:.2f}: exp(-1/x^2) / x^10 = {ratio:.3e}")
    rng = np.random.default_rng(42)
    a_s, b_s = rng.uniform(0.1, 10.0, size=10000), rng.uniform(0.1, 10.0, size=10000)
    p_exp, q_exp = 3.0, 1.5   # 1/3 + 1/(3/2) = 1
    slack = (a_s ** p_exp) / p_exp + (b_s ** q_exp) / q_exp - a_s * b_s
    print(f"    Young 不等式 (p=3, q=1.5, 10000组随机正数): 最小余量 = {slack.min():.6e} >= 0 (100% 成立)")
    print("=" * 78)


def plot_mvt_and_convexity() -> None:
    """绘制图 1：Lagrange 中值定理切线平行几何 + 一元凸函数弦切双界与全局极小点。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 5.9))

    # ---------- 左图：Lagrange 中值定理几何全景 ----------
    xs = np.linspace(0.0, 3.05, 400)
    ys = _mvt_func(xs)
    fa, fb = float(_mvt_func(MVT_A)), float(_mvt_func(MVT_B))
    sec_slope = (fb - fa) / (MVT_B - MVT_A)
    xi = optimize.brentq(lambda t: _mvt_deriv(t) - sec_slope, MVT_A, MVT_B, xtol=1e-14)
    fxi = float(_mvt_func(xi))

    # 主曲线
    ax1.plot(xs, ys, color=PALETTE["blue"], linewidth=2.6, zorder=4,
             label=r"$f(x) = \sin(1.3x) + 0.45x + 0.6 \in C[a, b]$")

    # 割线（弦线）与中值点 ξ 处的平行切线
    x_sec = np.linspace(MVT_A - 0.15, MVT_B + 0.15, 100)
    y_sec = fa + sec_slope * (x_sec - MVT_A)
    ax1.plot(x_sec, y_sec, color=PALETTE["orange"], linestyle="--", linewidth=2.2, zorder=5,
             label=rf"端点割线斜率 $\frac{{f(b)-f(a)}}{{b-a}} = {sec_slope:.3f}$")

    x_tan = np.linspace(xi - 0.72, xi + 0.72, 100)
    y_tan = fxi + sec_slope * (x_tan - xi)
    ax1.plot(x_tan, y_tan, color=PALETTE["green"], linewidth=2.5, zorder=6,
             label=rf"中值点 $\xi \approx {xi:.2f}$ 处平行切线：$f'(\xi) = {sec_slope:.3f}$")

    # 端点、中值点与竖直投影虚线
    ax1.scatter([MVT_A, MVT_B], [fa, fb], color=PALETTE["orange"], s=78, zorder=7)
    ax1.scatter([xi], [fxi], color=PALETTE["green"], s=92, edgecolor="white", linewidth=1.0, zorder=8)
    for xv, yv, col in [(MVT_A, fa, PALETTE["gray"]), (MVT_B, fb, PALETTE["gray"]), (xi, fxi, PALETTE["green"])]:
        ax1.plot([xv, xv], [0.5, yv], color=col, linestyle=":", linewidth=1.2, alpha=0.8)

    # 画出垂直差值双向箭头展示辅助函数 g(x) = f(x) - L_sec(x) 的极值本质（Rolle 还原！）
    y_sec_at_xi = fa + sec_slope * (xi - MVT_A)
    ax1.annotate("", xy=(xi, fxi - 0.03), xytext=(xi, y_sec_at_xi + 0.03),
                 arrowprops=dict(arrowstyle="<->", color=PALETTE["purple"], lw=1.9))
    ax1.text(xi + 0.06, 0.5 * (fxi + y_sec_at_xi), "竖直差距最大处！\n" + r"$g'(\xi) = 0$（Rolle 归约）",
             fontsize=8.2, color=PALETTE["purple"], fontweight="bold", va="center",
             bbox=dict(boxstyle="round,pad=0.22", facecolor="#f8f3fc", edgecolor=PALETTE["purple"], alpha=0.92))

    # 坐标轴端点标注
    ax1.text(MVT_A, 0.56, r"$a$", ha="center", va="bottom", fontsize=9.5, fontweight="bold", color=PALETTE["dark"])
    ax1.text(MVT_B, 0.56, r"$b$", ha="center", va="bottom", fontsize=9.5, fontweight="bold", color=PALETTE["dark"])
    ax1.text(xi, 0.56, r"$\xi$", ha="center", va="bottom", fontsize=10.2, fontweight="bold", color=PALETTE["green"])

    ax1.annotate(
        r"切线与割线严格平行！" + "\n" + r"$f(b) - f(a) = f'(\xi)(b - a)$",
        xy=(xi + 0.30, fxi + sec_slope * 0.30), xytext=(1.82, 2.52),
        arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=1.5),
        fontsize=8.4, color=PALETTE["green"], fontweight="bold", linespacing=1.36,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f4fbf4", edgecolor=PALETTE["green"], alpha=0.95)
    )

    ax1.set_xlim(0.0, 3.05)
    ax1.set_ylim(0.48, 3.12)
    ax1.set_xlabel("自变量 $x$")
    ax1.set_ylabel("函数值 $f(x)$")
    ax1.set_title("Lagrange 中值定理几何图像：瞬时斜率必在某处等于平均斜率", fontsize=11.0, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=7.8, framealpha=0.95)

    # ---------- 右图：一元凸函数的弦在弧上、切线托底与驻点全局极小 ----------
    xc = np.linspace(-1.25, 2.25, 400)
    yc = _convex_func(xc)
    y1, y2 = float(_convex_func(CONV_X1)), float(_convex_func(CONV_X2))
    ytan = float(_convex_func(CONV_XTAN))
    slope_tan = float(_convex_deriv(CONV_XTAN))

    # 全局唯一驻点（极小值点）：g'(x*) = 0 => 0.4125 exp(0.75 x*) = 0.55 => x* = ln(4/3)/0.75
    x_star = math.log(4.0 / 3.0) / 0.75
    y_star = float(_convex_func(x_star))

    ax2.plot(xc, yc, color=PALETTE["blue"], linewidth=2.7, zorder=5,
             label=r"严格凸函数 $g(x) = 0.55e^{0.75x} - 0.55x + 0.25$（$g''>0$）")

    # 弦线（连接 CONV_X1 与 CONV_X2）及弦与曲线之间的阴影
    x_chord = np.linspace(CONV_X1, CONV_X2, 200)
    y_chord = y1 + (y2 - y1) / (CONV_X2 - CONV_X1) * (x_chord - CONV_X1)
    ax2.fill_between(x_chord, _convex_func(x_chord), y_chord, color=PALETTE["orange"], alpha=0.14, zorder=2)
    ax2.plot(x_chord, y_chord, color=PALETTE["orange"], linestyle="--", linewidth=2.2, zorder=6,
             label=r"0阶定义（弦在弧上）：$g((1-\lambda)x_1 + \lambda x_2) \leq (1-\lambda)g(x_1)+\lambda g(x_2)$")
    ax2.scatter([CONV_X1, CONV_X2], [y1, y2], color=PALETTE["orange"], s=70, zorder=7)

    # 在 x_0 = CONV_XTAN 处的支撑切线（全域托在曲线下方！）
    x_sup = np.linspace(0.15, 2.20, 200)
    y_sup = ytan + slope_tan * (x_sup - CONV_XTAN)
    ax2.plot(x_sup, y_sup, color=PALETTE["green"], linewidth=2.3, zorder=6,
             label=r"1阶等价刻画（切线托底）：$g(y) \geq g(x_0) + g'(x_0)(y - x_0)$")
    ax2.scatter([CONV_XTAN], [ytan], color=PALETTE["green"], s=82, zorder=8)

    # 全局最小点 x* 处的水平切线
    ax2.axhline(y_star, color=PALETTE["purple"], linestyle=":", linewidth=1.6, alpha=0.85)
    ax2.scatter([x_star], [y_star], color=PALETTE["purple"], s=95, marker="*", zorder=9,
                label=rf"驻点即全局极小：$g'(x^*) = 0$（$x^* \approx {x_star:.2f}$）")

    ax2.annotate(
        "任意两点连成的弦\n永远架在弧的上方！",
        xy=(0.55, float(y1 + (y2 - y1) / (CONV_X2 - CONV_X1) * (0.55 - CONV_X1))),
        xytext=(-1.08, 1.86),
        arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.5),
        fontsize=8.3, color=PALETTE["orange"], fontweight="bold", linespacing=1.35,
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#fff8ee", edgecolor=PALETTE["orange"], alpha=0.95)
    )
    ax2.annotate(
        r"水平支撑切线 $g'(x^*)=0$" + "\n" + r"直接锁死 $g(y) \geq g(x^*)$（全局最优）",
        xy=(x_star - 0.04, y_star - 0.03), xytext=(-1.20, 0.14),
        arrowprops=dict(arrowstyle="->", color=PALETTE["purple"], lw=1.5),
        fontsize=8.1, color=PALETTE["purple"], fontweight="bold", linespacing=1.35,
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#f8f3fc", edgecolor=PALETTE["purple"], alpha=0.95)
    )
    ax2.annotate(
        r"切线永远在曲线下方" + "\n" + r"（绝不穿破曲线！）",
        xy=(CONV_XTAN + 0.12, ytan + slope_tan * 0.12 - 0.04), xytext=(0.95, 0.06),
        arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=1.5),
        fontsize=8.2, color=PALETTE["green"], fontweight="bold", linespacing=1.35,
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#f4fbf4", edgecolor=PALETTE["green"], alpha=0.95)
    )

    ax2.set_xlim(-1.25, 2.25)
    ax2.set_ylim(-0.22, 2.85)
    ax2.set_xlabel("自变量 $x$")
    ax2.set_ylabel("函数值 $g(x)$")
    ax2.set_title("一元凸函数的三大等价特征：弦在弧上、切线托底与二阶非负", fontsize=11.0, fontweight="bold")
    ax2.legend(loc="upper left", fontsize=7.5, framealpha=0.95)

    fig.suptitle("第 07 章核心直觉（一）：Lagrange 中值定理的平行切线与一元凸函数几何", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch07_mvt_and_convexity.png")
    plt.close(fig)


def plot_taylor_and_cauchy_counterexample() -> None:
    """绘制图 2：sin(x) 各阶 Maclaurin 泰勒多项式逼近对比 + Cauchy 光滑非解析反例 e^(-1/x^2)。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 5.9))

    # ---------- 左图：sin(x) 的 1/3/5/7 阶 Maclaurin 多项式逐阶贴合 ----------
    xt = np.linspace(-TAYLOR_X_LIM, TAYLOR_X_LIM, 600)
    y_sin = np.sin(xt)
    p1 = xt
    p3 = p1 - (xt ** 3) / math.factorial(3)
    p5 = p3 + (xt ** 5) / math.factorial(5)
    p7 = p5 - (xt ** 7) / math.factorial(7)

    ax1.plot(xt, y_sin, color=PALETTE["dark"], linewidth=3.0, zorder=6, label=r"真实函数 $\sin x$")
    ax1.plot(xt, p1, color=PALETTE["red"], linestyle=":", linewidth=1.9, zorder=3,
             label=r"$P_1(x) = x$（一阶切线逼近）")
    ax1.plot(xt, p3, color=PALETTE["orange"], linestyle="-.", linewidth=2.0, zorder=4,
             label=r"$P_3(x) = x - \frac{x^3}{3!}$（三阶）")
    ax1.plot(xt, p5, color=PALETTE["teal"], linestyle="--", linewidth=2.1, zorder=4,
             label=r"$P_5(x) = x - \frac{x^3}{3!} + \frac{x^5}{5!}$（五阶）")
    ax1.plot(xt, p7, color=PALETTE["blue"], linestyle="-", linewidth=2.1, alpha=0.88, zorder=5,
             label=r"$P_7(x) = \sum_{k=0}^{3} \frac{(-1)^k x^{2k+1}}{(2k+1)!}$（七阶）")

    # 标出 x = π/2 处各阶精度的惊人跃升
    xh = 0.5 * math.pi
    err1 = abs(1.0 - xh)
    err7 = abs(1.0 - (xh - xh ** 3 / 6 + xh ** 5 / 120 - xh ** 7 / 5040))
    ax1.axvline(xh, color=PALETTE["gray"], linestyle=":", linewidth=1.1, alpha=0.75)
    ax1.scatter([xh], [1.0], color=PALETTE["green"], s=70, zorder=8)
    ax1.annotate(
        r"在 $x = \pi/2 \approx 1.57$ 处：" + "\n" +
        rf"$|R_1| \approx {err1:.2f}$（切线已大幅偏离）" + "\n" +
        rf"$|R_7| \approx 1.6 \times 10^{{-4}}$（几乎肉眼重合！）",
        xy=(xh, 1.04), xytext=(1.05, 1.82),
        arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=1.5),
        fontsize=8.1, color=PALETTE["dark"], linespacing=1.36,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f4fbf4", edgecolor=PALETTE["green"], alpha=0.95)
    )

    ax1.axhline(0.0, color=PALETTE["gray"], linewidth=0.8, alpha=0.6)
    ax1.axvline(0.0, color=PALETTE["gray"], linewidth=0.8, alpha=0.6)
    ax1.set_xlim(-TAYLOR_X_LIM, TAYLOR_X_LIM)
    ax1.set_ylim(-2.25, 2.75)
    ax1.set_xlabel("自变量 $x$")
    ax1.set_ylabel("函数值与泰勒多项式值")
    ax1.set_title(r"Maclaurin 泰勒逐阶逼近：阶数越高，紧贴 $\sin x$ 的有效区间越宽", fontsize=10.9, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=7.6, framealpha=0.95)

    # ---------- 右图：Cauchy 经典反例 f(x) = exp(-1/x^2)（C^∞ 但非解析！） ----------
    xc2 = np.linspace(-2.2, 2.2, 800)
    y_flat = _cauchy_flat(xc2)
    y_pow4 = 0.4 * xc2 ** 4

    ax2.plot(xc2, y_flat, color=PALETTE["blue"], linewidth=2.8, zorder=6,
             label=r"Cauchy 反例 $f(x) = e^{-1/x^2}$（$f(0) = 0$，属于 $C^\infty(\mathbb{R})$）")
    ax2.plot(xc2, np.zeros_like(xc2), color=PALETTE["red"], linestyle="--", linewidth=2.4, zorder=5,
             label=r"$x_0 = 0$ 处泰勒级数 $T(x) = \sum_{n=0}^{\infty} \frac{0}{n!} x^n \equiv 0$")
    ax2.plot(xc2, y_pow4, color=PALETTE["orange"], linestyle=":", linewidth=2.0, zorder=4,
             label=r"对比多项式 $0.4 x^4$（原点附近反而远高于 $e^{-1/x^2}$！）")

    # 阴影强调“超平坦井底区” |x| < 0.35
    ax2.axvspan(-0.35, 0.35, color=PALETTE["teal"], alpha=0.12, zorder=1)
    ax2.scatter([0.0], [0.0], color=PALETTE["red"], s=75, zorder=8)

    ax2.annotate(
        r"惊人的“超平坦”原点！" + "\n" +
        r"$\forall n \geq 0,\; f^{(n)}(0) = 0$" + "\n" +
        r"$e^{-1/x^2}$ 贴平横轴比任何 $x^n$ 都快！" + "\n" +
        r"泰勒级数虽处处收敛（$R = \infty$），" + "\n" +
        r"却只在 $x = 0$ 一点等于原函数！",
        xy=(0.0, 0.025), xytext=(0.0, 0.56), ha="center", va="center",
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.6),
        fontsize=8.1, color=PALETTE["dark"], linespacing=1.38,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.95)
    )
    ax2.annotate(
        r"$x \neq 0$ 时 $f(x) > 0 \neq T(x)$" + "\n" +
        r"（余项 $R_n(x) \equiv f(x) \not\to 0$）",
        xy=(1.55, math.exp(-1.0 / (1.55 ** 2))), xytext=(1.08, 0.14),
        arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.5),
        fontsize=8.1, color=PALETTE["blue"], fontweight="bold", linespacing=1.35,
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#f2f7fd", edgecolor=PALETTE["blue"], alpha=0.95)
    )

    ax2.set_xlim(-2.2, 2.2)
    ax2.set_ylim(-0.08, 1.24)
    ax2.set_xlabel("自变量 $x$")
    ax2.set_ylabel("函数值")
    ax2.set_title(r"震撼反例：$C^\infty$ 绝不等于解析函数（$e^{-1/x^2}$ 的全零泰勒级数）", fontsize=10.9, fontweight="bold")
    ax2.legend(loc="upper center", fontsize=7.6, framealpha=0.96)

    fig.suptitle("第 07 章核心直觉（二）：泰勒多项式逐阶逼近与“无穷次可微≠可展开”反例", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch07_taylor_and_cauchy_counterexample.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_mvt_and_convexity()
    plot_taylor_and_cauchy_counterexample()
