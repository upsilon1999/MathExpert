"""
第 06 章配套脚本：ε-δ 函数极限通道与去心邻域、闭区间连续函数三大定理（IVT/EVT）、
连续 vs 一致连续的窗口压扁对比、以及 Lipschitz 几何双锥 vs Hölder 连续可视化与符号/数值验证。

生成图像：
1. assets/ch06_epsilon_delta_and_ivt_evt.png
   - 左图：ε-δ 严格定义与去心邻域几何图像（带可去间断点的函数，展示极限只依赖 0 < |x - x_0| < δ）
   - 右图：闭区间 [a, b] 上连续函数的 Weierstrass 最值定理（EVT）与 Bolzano 介值定理（IVT）全景图
2. assets/ch06_uniform_holder_lipschitz.png
   - 左图：连续但非一致连续的几何根源——f(x) = 1/x 在相同误差带宽 ε 下所需窗口 δ(x_0, ε) 随 x_0 -> 0+ 急剧压扁
   - 右图：Lipschitz 连续的几何双锥（Double Cone）约束对比——sin(x) 永不越界 vs √x（1/2-Hölder）在原点刺穿任意斜率双锥

终端输出：
- 使用 SymPy、NumPy 与 SciPy 验证：
  1. 经典函数极限、单侧跳跃极限与震荡/夹逼极限的 SymPy 符号求值；
  2. 基于介值定理（IVT）的二分法求根并与 SciPy brentq 对照，及闭区间全局最值验证；
  3. 1/x 在 (0,1) 与 x^2 在 R 上破坏一致连续性的显式数列对构造检验；
  4. Lipschitz 最佳常数与 1/2-Hölder 常数及非 Hölder 连续函数 -1/ln(x) 的数值检验。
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
ED_X0 = 1.5                # 图 1 左图：考察函数极限的中心点 x_0
ED_EPS = 0.70              # 图 1 左图：审稿人给定的目标纵轴误差半径 ε
ED_JUMP_VAL = 1.05         # 图 1 左图：人为把 f(x_0) 的取值改掉，以演示去心邻域不看中心点！
UNIF_EPS = 0.45            # 图 2 左图：对 f(x) = 1/x 固定的统一纵轴误差半径 ε
UNIF_X1 = 1.45             # 图 2 左图：平缓处的测试点 x_1
UNIF_X2 = 0.52             # 图 2 左图：陡峭处的测试点 x_2
CONE_SLOPE_L = 1.5         # 图 2 右图：测试双锥斜率 L（|y| <= L|x| 为允许区，|y| > L|x| 为禁止区）
# ==============================================================================


def _poly_ivt_evt(x: np.ndarray | float) -> np.ndarray | float:
    """图 1 右图所用的闭区间连续测试多项式 f(x) = 0.75x^3 - 3.15x^2 + 3.15x - 0.50。"""
    return 0.75 * x ** 3 - 3.15 * x ** 2 + 3.15 * x - 0.50


def _bisection_ivt(func, a: float, b: float, tol: float = 1e-13, max_iter: int = 100) -> tuple[float, int]:
    """完全基于 Bolzano 介值定理（IVT）的二分法求根实现。"""
    fa, fb = func(a), func(b)
    if fa * fb > 0:
        raise ValueError("区间两端点函数值同号，不满足 Bolzano 零点存在定理条件！")
    for step in range(1, max_iter + 1):
        mid = 0.5 * (a + b)
        fmid = func(mid)
        if abs(fmid) == 0.0 or 0.5 * (b - a) < tol:
            return mid, step
        if fa * fmid < 0:
            b, fb = mid, fmid
        else:
            a, fa = mid, fmid
    return 0.5 * (a + b), max_iter


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 06 章核心极限、介值/最值定理、一致连续性与 Lipschitz/Hölder 连续的符号与数值验证。"""
    print("=" * 76)
    print("第 06 章核心数学命题：SymPy 符号与 NumPy / SciPy 数值验证")
    print("=" * 76)

    # 1. SymPy 符号极限与单侧极限 / 震荡极限验证
    x = sp.symbols("x", real=True)
    lim_sinc = sp.limit(sp.sin(x) / x, x, 0)
    lim_cos = sp.limit((1 - sp.cos(x)) / x ** 2, x, 0)
    lim_e = sp.limit((1 + x) ** (1 / x), x, 0)
    lim_jump_r = sp.limit(1 / (1 + sp.exp(-1 / x)), x, 0, dir="+")
    lim_jump_l = sp.limit(1 / (1 + sp.exp(-1 / x)), x, 0, dir="-")
    lim_squeeze = sp.limit(x * sp.sin(1 / x), x, 0)
    lim_osc = sp.limit(sp.sin(1 / x), x, 0)

    print("[1] SymPy 函数极限、单侧跳跃与震荡极限符号验证:")
    print(f"    lim_(x->0) sin(x)/x           = {lim_sinc}")
    print(f"    lim_(x->0) (1 - cos x)/x^2    = {lim_cos}")
    print(f"    lim_(x->0) (1 + x)^(1/x)      = {lim_e}")
    print(f"    跳跃间断 1/(1+e^(-1/x)):  右极限 = {lim_jump_r},  左极限 = {lim_jump_l}  (左右不等 => 极限不存在)")
    print(f"    夹逼可去 x*sin(1/x) (x->0)    = {lim_squeeze}")
    print(f"    震荡间断 sin(1/x)   (x->0)    = {lim_osc}  (在 [-1, 1] 间无限震荡，无极限)")

    # 2. 介值定理二分法求根与最值定理数值验证
    g_root = lambda t: t ** 3 + t - 1.0
    root_bisect, steps = _bisection_ivt(g_root, 0.0, 1.0, tol=1e-13)
    root_brent = optimize.brentq(g_root, 0.0, 1.0, xtol=1e-15)
    print("\n[2] 介值定理（IVT）二分法验证方程 x^3 + x - 1 = 0 在 [0, 1] 上的唯一根:")
    print(f"    二分法 ({steps} 步) = {root_bisect:.13f},  SciPy brentq = {root_brent:.13f},  误差 = {abs(root_bisect - root_brent):.2e}")

    # 验证图 1 右图闭区间 [0, 3] 上测试多项式的精确最值
    res_max = optimize.minimize_scalar(lambda t: -_poly_ivt_evt(t), bounds=(0.0, 3.0), method="bounded")
    res_min = optimize.minimize_scalar(lambda t: _poly_ivt_evt(t), bounds=(0.0, 3.0), method="bounded")
    x_cand = np.array([0.0, 3.0, res_max.x, res_min.x])
    y_cand = _poly_ivt_evt(x_cand)
    i_max, i_min = int(np.argmax(y_cand)), int(np.argmin(y_cand))
    print(f"    EVT 闭区间 [0, 3] 多项式最值: 全局最大 f({x_cand[i_max]:.4f}) = {y_cand[i_max]:.4f}, "
          f"全局最小 f({x_cand[i_min]:.4f}) = {y_cand[i_min]:.4f}")

    # 3. 破坏一致连续性的显式靠近数列对验证
    print("\n[3] 非一致连续反例检验（|x_n - y_n| -> 0 但 |f(x_n) - f(y_n)| 永不归零）:")
    for n in [10, 100, 1000]:
        dx_inv = abs(1.0 / n - 1.0 / (n + 1))
        df_inv = abs(n - (n + 1))
        dx_sq = abs((n + 1.0 / n) - n)
        df_sq = abs((n + 1.0 / n) ** 2 - n ** 2)
        print(f"    n={n:>4d} | 1/x 在 (0,1): Δx={dx_inv:.2e}, Δf={df_inv:.4f} | "
              f"x^2 在 R: Δx={dx_sq:.2e}, Δf={df_sq:.6f}")

    # 4. Lipschitz 常数、1/2-Hölder 常数与“一致连续但非任何 α-Hölder”反例检验
    print("\n[4] Lipschitz 与 Hölder 正则性等级数值检验:")
    xs = np.linspace(-6.0, 6.0, 2001)
    # 估算最大割线斜率（紧致网格上全对偶比对采样相邻与跨点）
    sin_slopes = np.abs(np.diff(np.sin(xs)) / np.diff(xs))
    sig = 1.0 / (1.0 + np.exp(-xs))
    sig_slopes = np.abs(np.diff(sig) / np.diff(xs))
    print(f"    sin(x) 在 R 上的最大割线斜率近似           = {sin_slopes.max():.8f}  (理论 Lipschitz 常数 L* = 1.00000000)")
    print(f"    Logistic 1/(1+e^-x) 最大割线斜率近似       = {sig_slopes.max():.8f}  (理论 Lipschitz 常数 L* = 0.25000000)")

    # 验证 √x 是 1/2-Hölder（常数 C=1）但非 Lipschitz
    hs = np.array([1e-2, 1e-4, 1e-6, 1e-8])
    lip_ratios = np.sqrt(hs) / hs
    holder_ratios = np.sqrt(hs) / (hs ** 0.5)
    print(f"    √x 在原点割线斜率 |√h - 0|/h (h=10^-2..-8) = {[round(float(v), 1) for v in lip_ratios]}  -> +∞ (非 Lipschitz!)")
    print(f"    √x 的 1/2-Hölder 比值 |√h - 0|/h^(1/2)     = {[round(float(v), 4) for v in holder_ratios]}  <= 1.0 (1/2-Hölder!)")

    # 验证 f(x) = -1/ln(x)（f(0)=0）在 [0, 1/2] 一致连续但非 α-Hölder（以 α=0.1 为例）
    alpha_test = 0.1
    xs_log = np.array([1e-4, 1e-8, 1e-16, 1e-32])
    non_holder_ratios = (-1.0 / np.log(xs_log)) / (xs_log ** alpha_test)
    print(f"    -1/ln(x) 对 α={alpha_test} 的 Hölder 比值 (x=10^-4..-32) = {[f'{v:.2f}' for v in non_holder_ratios]} -> +∞ (非任何 α-Hölder!)")
    print("=" * 76)


def plot_epsilon_delta_and_ivt_evt() -> None:
    """绘制图 1：ε-δ 矩形锁死通道（含去心邻域） + 闭区间连续函数 IVT / EVT 全景。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 5.9))

    # ---------- 左图：ε-δ 矩形锁死通道与去心邻域（以带可去间断点的 f(x) = 0.5x^2 + 0.5 为例） ----------
    f_curve = lambda t: 0.5 * t ** 2 + 0.5
    L_val = f_curve(ED_X0)
    # 精确反求两侧满足 |f(x) - L| < ε 的边界，再取对称最小半径 δ
    x_right = math.sqrt(2.0 * (L_val + ED_EPS - 0.5))
    x_left = math.sqrt(max(0.0, 2.0 * (L_val - ED_EPS - 0.5)))
    delta = min(x_right - ED_X0, ED_X0 - x_left)

    xs = np.linspace(0.1, 2.55, 400)
    ys = f_curve(xs)

    # 水平 ε 目标带与竖直 δ 控制通道
    ax1.axhspan(L_val - ED_EPS, L_val + ED_EPS, color=PALETTE["orange"], alpha=0.12,
                label=rf"目标误差带 $L \pm \varepsilon$（$\varepsilon = {ED_EPS:.2f}$）")
    ax1.axvspan(ED_X0 - delta, ED_X0 + delta, color=PALETTE["green"], alpha=0.13,
                label=rf"去心邻域控制窗 $0 < |x - x_0| < \delta$（$\delta \approx {delta:.2f}$）")

    # 交集“锁死矩形”加粗边框
    rect_x = [ED_X0 - delta, ED_X0 + delta, ED_X0 + delta, ED_X0 - delta, ED_X0 - delta]
    rect_y = [L_val - ED_EPS, L_val - ED_EPS, L_val + ED_EPS, L_val + ED_EPS, L_val - ED_EPS]
    ax1.plot(rect_x, rect_y, color=PALETTE["green"], linewidth=2.2, linestyle="-", zorder=5,
             label=r"$\varepsilon$-$\delta$ 锁死矩形：曲线必从此盒左右穿出")

    # 辅助虚线
    ax1.axhline(L_val, color=PALETTE["dark"], linestyle=":", linewidth=1.2, alpha=0.7)
    ax1.axvline(ED_X0, color=PALETTE["dark"], linestyle=":", linewidth=1.2, alpha=0.7)
    ax1.axhline(L_val + ED_EPS, color=PALETTE["orange"], linestyle="--", linewidth=1.1, alpha=0.8)
    ax1.axhline(L_val - ED_EPS, color=PALETTE["orange"], linestyle="--", linewidth=1.1, alpha=0.8)
    ax1.axvline(ED_X0 - delta, color=PALETTE["green"], linestyle="--", linewidth=1.1, alpha=0.8)
    ax1.axvline(ED_X0 + delta, color=PALETTE["green"], linestyle="--", linewidth=1.1, alpha=0.8)

    # 函数曲线（通道内外分别高亮）
    mask_in = (xs > ED_X0 - delta) & (xs < ED_X0 + delta)
    ax1.plot(xs, ys, color=PALETTE["blue"], linewidth=2.3, zorder=4, label=r"$f(x) = \frac{1}{2}x^2 + \frac{1}{2}$（$x \neq x_0$）")
    ax1.plot(xs[mask_in], ys[mask_in], color=PALETTE["green"], linewidth=3.4, zorder=6)

    # 在 x_0 处画空心圈（极限点 (x_0, L)）与偏离实心点（f(x_0) 的孤立取值）
    ax1.scatter([ED_X0], [L_val], facecolor="white", edgecolor=PALETTE["blue"], s=95, linewidth=2.3, zorder=8)
    ax1.scatter([ED_X0], [ED_JUMP_VAL], color=PALETTE["red"], s=78, zorder=9,
                label=rf"孤立取值 $f(x_0) = {ED_JUMP_VAL:.2f} \neq L$（可去间断）")

    ax1.annotate(
        rf"空心圆 $(x_0, L) = ({ED_X0:.1f},\; {L_val:.3f})$" + "\n" +
        r"去心邻域 $0 < |x - x_0| < \delta$ 自动避开 $x_0$！" + "\n" +
        r"故极限仍严格为 $L$，不受 $f(x_0)$ 干扰",
        xy=(ED_X0 - 0.04, L_val + 0.03), xytext=(0.15, 2.02),
        arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.5),
        fontsize=8.3, color=PALETTE["dark"], linespacing=1.38,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f2f7fd", edgecolor=PALETTE["blue"], alpha=0.95)
    )
    ax1.annotate(
        r"$f(x_0)$ 跳到此处：" + "\n" + r"$\lim_{x\to x_0} f(x) = L$ 仍存在，" + "\n" + r"但 $f$ 在 $x_0$ 处不连续！",
        xy=(ED_X0 + 0.03, ED_JUMP_VAL - 0.03), xytext=(1.68, 0.35),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.5),
        fontsize=8.3, color=PALETTE["red"], linespacing=1.38,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.95)
    )

    ax1.set_xlim(0.1, 2.55)
    ax1.set_ylim(0.15, 3.85)
    ax1.set_xlabel("自变量 $x$")
    ax1.set_ylabel("函数值 $f(x)$")
    ax1.set_title(r"$\varepsilon$-$\delta$ 极限的几何图像与“去心邻域”的深意", fontsize=11.3, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=7.6, framealpha=0.95)

    # ---------- 右图：闭区间 [a, b] 上连续函数的最值定理 (EVT) 与介值定理 (IVT) ----------
    a, b = 0.0, 3.0
    t_grid = np.linspace(a, b, 500)
    y_grid = _poly_ivt_evt(t_grid)

    # 精确求解最值点与零点
    res_loc_max = optimize.minimize_scalar(lambda t: -_poly_ivt_evt(t), bounds=(a, 2.0), method="bounded")
    res_loc_min = optimize.minimize_scalar(lambda t: _poly_ivt_evt(t), bounds=(1.0, b), method="bounded")
    cands = [a, b, res_loc_max.x, res_loc_min.x]
    vals = [_poly_ivt_evt(c) for c in cands]
    x_max = cands[int(np.argmax(vals))]
    y_max = max(vals)
    x_min = cands[int(np.argmin(vals))]
    y_min = min(vals)

    # 寻找 [a, b] 上的全部实根（检测符号变化区间）
    roots = []
    for i in range(len(t_grid) - 1):
        if y_grid[i] * y_grid[i + 1] <= 0:
            r, _ = _bisection_ivt(_poly_ivt_evt, float(t_grid[i]), float(t_grid[i + 1]))
            roots.append(r)

    # 画出值域阴影带 [m, M]
    ax2.axhspan(y_min, y_max, color=PALETTE["teal"], alpha=0.09,
                label=rf"值域恰为闭区间 $[m, M] = [{y_min:.2f},\; {y_max:.2f}]$")
    ax2.axhline(0.0, color=PALETTE["dark"], linewidth=1.2, alpha=0.8)
    ax2.axhline(y_max, color=PALETTE["purple"], linestyle="--", linewidth=1.3, alpha=0.85)
    ax2.axhline(y_min, color=PALETTE["orange"], linestyle="--", linewidth=1.3, alpha=0.85)
    ax2.axvline(a, color=PALETTE["gray"], linestyle=":", linewidth=1.2)
    ax2.axvline(b, color=PALETTE["gray"], linestyle=":", linewidth=1.2)

    ax2.plot(t_grid, y_grid, color=PALETTE["blue"], linewidth=2.6, zorder=4,
             label=r"$f \in C[0, 3]$（闭区间上连续）")

    # 端点、全局最值点、零点
    ax2.scatter([a, b], [_poly_ivt_evt(a), _poly_ivt_evt(b)], color=PALETTE["dark"], s=62, zorder=6)
    ax2.scatter([x_max], [y_max], color=PALETTE["purple"], s=100, marker="^", zorder=8,
                label=rf"EVT 全局最大：$M = f({x_max:.2f}) = {y_max:.2f}$")
    ax2.scatter([x_min], [y_min], color=PALETTE["orange"], s=100, marker="v", zorder=8,
                label=rf"EVT 全局最小：$m = f({x_min:.2f}) = {y_min:.2f}$")
    ax2.scatter(roots, [0.0] * len(roots), color=PALETTE["red"], s=82, zorder=9,
                label=rf"IVT 零点：$f(c) = 0$（共 {len(roots)} 处穿轴）")

    # 标出一条非零介值线 y = k_mid 展示一般介值定理
    k_mid = -0.25
    ax2.axhline(k_mid, color=PALETTE["green"], linestyle="-.", linewidth=1.35, alpha=0.85)
    ax2.text(0.18, k_mid - 0.14, r"任意介值 $y_0 \in [m, M]$ 必被命中", fontsize=8.2,
             color=PALETTE["green"], fontweight="bold",
             bbox=dict(facecolor="white", edgecolor="none", pad=1.2, alpha=0.85))

    ax2.annotate(
        rf"边界点即全局最大！" + "\n" + rf"$M = f(3) = {y_max:.2f}$" + "\n" + r"（开区间 $(0, 3)$ 会丢掉它！）",
        xy=(x_max - 0.03, y_max + 0.03), xytext=(1.75, 1.18),
        arrowprops=dict(arrowstyle="->", color=PALETTE["purple"], lw=1.5),
        fontsize=8.3, color=PALETTE["purple"], fontweight="bold", linespacing=1.35,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f8f3fc", edgecolor=PALETTE["purple"], alpha=0.95)
    )
    ax2.annotate(
        rf"内部谷底即全局最小" + "\n" + rf"$m = f({x_min:.2f}) = {y_min:.2f}$",
        xy=(x_min - 0.04, y_min - 0.02), xytext=(0.42, -1.16),
        arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.5),
        fontsize=8.3, color=PALETTE["orange"], fontweight="bold", linespacing=1.35,
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#fff8ee", edgecolor=PALETTE["orange"], alpha=0.95)
    )
    ax2.annotate(
        rf"Bolzano 零点 $c_1 \approx {roots[0]:.2f}$" + "\n" + r"（$f(0)<0<f(3)$，必穿轴）",
        xy=(roots[0] + 0.02, 0.04), xytext=(0.88, 0.56),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.5),
        fontsize=8.2, color=PALETTE["red"], fontweight="bold", linespacing=1.35,
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.95)
    )

    ax2.set_xlim(-0.18, 3.18)
    ax2.set_ylim(-1.32, 1.88)
    ax2.set_xlabel("闭区间 $x \\in [0, 3]$")
    ax2.set_ylabel("函数值 $f(x)$")
    ax2.set_title("闭区间连续函数三大定理全景：有界、必达最值（EVT）与介值（IVT）", fontsize=11.0, fontweight="bold")
    ax2.legend(loc="upper left", fontsize=7.6, framealpha=0.95)

    fig.suptitle("第 06 章核心直觉（一）：ε-δ 去心邻域通道与闭区间连续函数的三大基石定理", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch06_epsilon_delta_and_ivt_evt.png")
    plt.close(fig)


def plot_uniform_holder_lipschitz() -> None:
    """绘制图 2：连续 vs 一致连续窗口压扁对比 + Lipschitz 双锥约束 vs 1/2-Hölder 刺穿双锥。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 5.9))

    # ---------- 左图：f(x) = 1/x 在 (0, 2.2] 上连续但非一致连续 ----------
    xs = np.linspace(0.24, 2.35, 500)
    ys = 1.0 / xs
    ax1.plot(xs, ys, color=PALETTE["blue"], linewidth=2.5, zorder=4, label=r"$f(x) = \frac{1}{x}$（在 $(0, +\infty)$ 处处连续）")

    # 针对同一纵轴误差 ε = UNIF_EPS，精确计算平缓点 x1 与陡峭点 x2 处的最大对称 δ
    def _max_delta_inv(x0: float, eps: float) -> float:
        y0 = 1.0 / x0
        x_left = 1.0 / (y0 + eps)
        x_right = 1.0 / max(1e-6, y0 - eps)
        return min(x0 - x_left, x_right - x0)

    d1 = _max_delta_inv(UNIF_X1, UNIF_EPS)
    d2 = _max_delta_inv(UNIF_X2, UNIF_EPS)
    y1, y2 = 1.0 / UNIF_X1, 1.0 / UNIF_X2

    # 在 x1（平缓）画绿色宽盒，在 x2（陡峭）画红色窄盒
    for x0, y0, d, col, lbl in [
        (UNIF_X1, y1, d1, PALETTE["green"], rf"平缓处 $x_1 = {UNIF_X1:.2f}$：同 $\varepsilon = {UNIF_EPS:.2f}$ 容忍宽窗 $\delta_1 \approx {d1:.2f}$"),
        (UNIF_X2, y2, d2, PALETTE["red"], rf"陡峭处 $x_2 = {UNIF_X2:.2f}$：同 $\varepsilon = {UNIF_EPS:.2f}$ 被压成窄窗 $\delta_2 \approx {d2:.3f}$"),
    ]:
        ax1.fill_between([x0 - d, x0 + d], y0 - UNIF_EPS, y0 + UNIF_EPS, color=col, alpha=0.18, zorder=3)
        rx = [x0 - d, x0 + d, x0 + d, x0 - d, x0 - d]
        ry = [y0 - UNIF_EPS, y0 - UNIF_EPS, y0 + UNIF_EPS, y0 + UNIF_EPS, y0 - UNIF_EPS]
        ax1.plot(rx, ry, color=col, linewidth=2.0, zorder=6, label=lbl)
        ax1.scatter([x0], [y0], color=col, s=62, zorder=7)
        # 在横轴底端画双箭头标尺展示 2δ 宽度差异
        ax1.annotate("", xy=(x0 + d, 0.14), xytext=(x0 - d, 0.14),
                     arrowprops=dict(arrowstyle="<->", color=col, lw=2.0))
        ax1.plot([x0 - d, x0 - d], [0.14, y0 - UNIF_EPS], color=col, linestyle=":", linewidth=1.1, alpha=0.75)
        ax1.plot([x0 + d, x0 + d], [0.14, y0 - UNIF_EPS], color=col, linestyle=":", linewidth=1.1, alpha=0.75)

    ax1.text(UNIF_X1, 0.24, rf"$2\delta_1 \approx {2*d1:.2f}$", ha="center", va="bottom",
             fontsize=8.6, color=PALETTE["green"], fontweight="bold")
    ax1.text(UNIF_X2, 0.24, rf"$2\delta_2 \approx {2*d2:.2f}$", ha="center", va="bottom",
             fontsize=8.6, color=PALETTE["red"], fontweight="bold",
             bbox=dict(facecolor="white", edgecolor="none", pad=1.0, alpha=0.88))

    ax1.annotate(
        r"越靠近 $0^+$，曲线越近乎竖直！" + "\n" +
        rf"相同纵轴误差 $\varepsilon = {UNIF_EPS:.2f}$，" + "\n" +
        r"所需 $\delta(x_0, \varepsilon) \approx \varepsilon x_0^2 \to 0$，" + "\n" +
        r"不存在全局统一的 $\delta(\varepsilon) > 0$！" + "\n" +
        r"$\Rightarrow$ 在 $(0, 1)$ 上非一致连续",
        xy=(UNIF_X2 + d2, y2 + 0.15), xytext=(1.02, 2.38),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.6),
        fontsize=8.4, color=PALETTE["dark"], linespacing=1.40,
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.95)
    )

    ax1.set_xlim(0.05, 2.35)
    ax1.set_ylim(0.0, 4.15)
    ax1.set_xlabel("自变量 $x$")
    ax1.set_ylabel(r"函数值 $f(x) = 1/x$")
    ax1.set_title(r"逐点连续 vs 一致连续：为何 $1/x$ 在 $(0, 1)$ 上没有全局统一 $\delta$", fontsize=11.0, fontweight="bold")
    ax1.legend(loc="upper right", fontsize=7.8, framealpha=0.95)

    # ---------- 右图：Lipschitz 双锥几何约束 vs 1/2-Hölder 刺穿双锥 ----------
    xr = np.linspace(-0.35, 1.35, 600)
    xr_pos = np.linspace(0.0, 1.35, 500)
    y_upper = CONE_SLOPE_L * np.abs(xr)
    y_lower = -CONE_SLOPE_L * np.abs(xr)

    # 阴影标出斜率 ±L 的上下“禁止双锥区”
    ax2.fill_between(xr, y_upper, 1.65, color=PALETTE["red"], alpha=0.11,
                     label=rf"斜率 $\pm L$（$L = {CONE_SLOPE_L:.1f}$）的禁止双锥区 $|y| > L|x|$")
    ax2.fill_between(xr, -0.75, y_lower, color=PALETTE["red"], alpha=0.11)
    ax2.plot(xr, y_upper, color=PALETTE["red"], linestyle="--", linewidth=1.6, alpha=0.85)
    ax2.plot(xr, y_lower, color=PALETTE["red"], linestyle="--", linewidth=1.6, alpha=0.85)

    # 允许的蝴蝶结区域文字标签
    ax2.text(1.06, -0.45, "双锥允许区\n" + r"$|f(x) - f(0)| \leq L|x|$", ha="center", va="center",
             fontsize=8.4, color=PALETTE["green"], fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#f4fbf4", edgecolor=PALETTE["green"], alpha=0.92))

    # 曲线 1：Lipschitz 连续函数 sin(x)（L* = 1 <= 1.5），完美被锁死在双锥允许区内
    ax2.plot(xr, np.sin(xr), color=PALETTE["blue"], linewidth=2.6, zorder=5,
             label=r"$g(x) = \sin x$（$1$-Lipschitz：永不刺入双锥禁区！）")

    # 曲线 2：1/2-Hölder 连续函数 √x（非 Lipschitz），在 (0, 1/L^2) 上狠狠刺穿禁止双锥！
    x_cross = 1.0 / (CONE_SLOPE_L ** 2)   # √x = L*x => x = 1/L^2
    y_cross = 1.0 / CONE_SLOPE_L
    mask_pierce = xr_pos <= x_cross
    ax2.plot(xr_pos, np.sqrt(xr_pos), color=PALETTE["orange"], linewidth=2.5, zorder=5,
             label=r"$h(x) = \sqrt{x}$（$\frac{1}{2}$-Hölder，但非 Lipschitz！）")
    ax2.plot(xr_pos[mask_pierce], np.sqrt(xr_pos[mask_pierce]), color=PALETTE["red"], linewidth=3.8, zorder=6,
             label=rf"刺穿禁区段 $x \in (0,\; 1/L^2) = (0,\; {x_cross:.2f})$")

    ax2.scatter([0.0], [0.0], color=PALETTE["dark"], s=65, zorder=8)
    ax2.scatter([x_cross], [y_cross], color=PALETTE["red"], s=72, edgecolor="white", linewidth=0.9, zorder=8)

    ax2.annotate(
        r"$\sqrt{x}$ 在原点切线竖直！" + "\n" +
        rf"无论 $L$ 选多大，在 $x \in (0, 1/L^2)$" + "\n" +
        r"必然刺穿禁止双锥（$\frac{\sqrt{x}}{x} = \frac{1}{\sqrt{x}} \to +\infty$）",
        xy=(0.14, math.sqrt(0.14)), xytext=(0.48, 1.15),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.6),
        fontsize=8.2, color=PALETTE["red"], fontweight="bold", linespacing=1.38,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.95)
    )
    ax2.annotate(
        r"$\sin x$ 处处满足 $|\sin x - \sin y| \leq 1 \cdot |x - y|$" + "\n" +
        r"把双锥顶点滑到任意点，曲线绝不触碰禁区",
        xy=(0.82, math.sin(0.82)), xytext=(0.25, -0.58),
        arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.5),
        fontsize=8.2, color=PALETTE["blue"], fontweight="bold", linespacing=1.36,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f2f7fd", edgecolor=PALETTE["blue"], alpha=0.95)
    )

    ax2.axhline(0.0, color=PALETTE["gray"], linewidth=0.9, alpha=0.7)
    ax2.axvline(0.0, color=PALETTE["gray"], linewidth=0.9, alpha=0.7)
    ax2.set_xlim(-0.32, 1.35)
    ax2.set_ylim(-0.72, 1.62)
    ax2.set_xlabel("自变量 $x$")
    ax2.set_ylabel("函数值 $y$")
    ax2.set_title(r"Lipschitz 连续的几何双锥（Double Cone）本质 vs $\frac{1}{2}$-Hölder 越界", fontsize=11.0, fontweight="bold")
    ax2.legend(loc="upper left", fontsize=7.5, framealpha=0.95)

    fig.suptitle("第 06 章核心直觉（二）：一致连续的窗口门槛与 Lipschitz 双锥正则性阶梯", fontsize=13.6, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch06_uniform_holder_lipschitz.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_epsilon_delta_and_ivt_evt()
    plot_uniform_holder_lipschitz()
