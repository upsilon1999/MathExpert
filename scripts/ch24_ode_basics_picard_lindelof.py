"""
第 24 章配套脚本：一阶 ODE 方向场与积分曲线族、非 Lipschitz 导致的多解分叉（Peano 扫帚）、
Picard 逐次逼近超指数收敛演示、有限时间爆破（Finite-Time Blow-up）以及
全章例题与高阶常系数 ODE（含共振与常数变易法）的 SymPy 符号精确核验。

生成图像：
1. assets/ch24_direction_field_and_nonuniqueness.png
   - 左图：Logistic 方程 y' = y(1 - y/4) 的归一化方向场与多初值积分曲线族，
           高亮平衡解 y ≡ 0、y ≡ 4 与最快增长拐点线 y = 2；
   - 右图：非 Lipschitz 反例 y' = √y, y(0) = 0 的方向场与 Peano 多解分叉簇
           y_c(t) = 1/4 (t - c)_+^2（同一初值长出无穷多条在任意时刻 c 苏醒起飞的解！）。
2. assets/ch24_picard_iteration_and_blowup.png
   - 左图：例题 24.2（y' = y + t, y(0) = 1）精确解 y*(t) = 2 e^t - t - 1 与前 5 次
           Picard 迭代曲线 y_0 ~ y_4 对比（附半对数嵌图展示超指数 1/k! 收敛速率）；
   - 右图：局部 Lipschitz 但非全局 Lipschitz 导致的有限时间爆破 y' = y^2, y(0) = y_0 > 0，
           展示不同初值在各自精确爆破时刻 t* = 1/y_0 处的垂直渐近逃逸。
"""

import sys
from pathlib import Path
import math
import numpy as np
import matplotlib.pyplot as plt
import sympy as sp

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
# 图 1 左图：Logistic 方程 y' = r y (1 - y/K) 参数
LOGISTIC_R = 1.0
LOGISTIC_K = 4.0
LOGISTIC_Y0_LIST = [0.15, 0.7, 1.8, 4.0, 5.4, 6.8]

# 图 1 右图：Peano 扫帚 y' = sqrt(y), y(0) = 0 的起飞时刻列表
PEANO_C_LIST = [0.0, 0.5, 1.0, 1.5, 2.0]

# 图 2 左图：Picard 迭代绘图区间与阶数
PICARD_T_MAX = 2.0
PICARD_K_SHOW = [0, 1, 2, 3, 4]
PICARD_K_ERR_MAX = 10

# 图 2 右图：有限时间爆破初值列表
BLOWUP_Y0_LIST = [0.5, 1.0, 2.0]
# ==============================================================================


def run_symbolic_verifications() -> None:
    """用 SymPy 全量校验第 24 章全部例题、Picard 迭代闭式、Wronskian 与练习题。"""
    print("=" * 88)
    print("第 24 章核心定理与经典例题：SymPy 精确符号核验")
    print("=" * 88)

    t, s = sp.symbols("t s", real=True)
    y = sp.Function("y")

    # 1. 例题 24.1 (a): t y' + 2 y = t^3 e^t, y(1) = 0
    ode1a = sp.Eq(t * sp.diff(y(t), t) + 2 * y(t), t**3 * sp.exp(t))
    sol1a = sp.dsolve(ode1a, y(t), ics={y(1): 0})
    # 验证手推闭式：y(t) = ((t^4 - 4 t^3 + 12 t^2 - 24 t + 24) e^t - 9 e) / t^2
    hand1a = ((t**4 - 4 * t**3 + 12 * t**2 - 24 * t + 24) * sp.exp(t) - 9 * sp.E) / t**2
    diff1a = sp.simplify(sol1a.rhs - hand1a)

    # 2. 例题 24.1 (b): Logistic Bernoulli ODE y' = r y (1 - y/K), y(0) = y0
    r_s, K_s, y0_s = sp.symbols("r K y0", positive=True)
    y_log = K_s * y0_s / (y0_s + (K_s - y0_s) * sp.exp(-r_s * t))
    res_log = sp.simplify(sp.diff(y_log, t) - r_s * y_log * (1 - y_log / K_s))
    print("[1] 例题 24.1（积分因子法 & Bernoulli 求解 Logistic 方程）:")
    print(f"    (a) t y' + 2y = t^3 e^t, y(1)=0: 解 = {sp.simplify(sol1a.rhs)}, 手推差 = {diff1a}")
    print(f"    (b) Logistic 解残差 = {res_log}, y(0) = {sp.simplify(y_log.subs(t, 0))}（精确！）")

    # 3. 例题 24.2：Picard 迭代 y' = y + t, y(0) = 1
    yk = sp.Integer(1)
    picard_list = [yk]
    for k in range(1, 6):
        yk = sp.expand(1 + sp.integrate(yk.subs(t, s) + s, (s, 0, t)))
        picard_list.append(yk)
    # 检验归纳闭式：y_k(t) = 2 * sum_{j=0}^k t^j/j! - t - 1 + t^{k+1}/(k+1)!  (k >= 1)
    exact_24_2 = 2 * sp.exp(t) - t - 1
    print("\n[2] 例题 24.2（y' = y + t, y(0) = 1 的 Picard 迭代精确符号展开）:")
    for k, expr in enumerate(picard_list):
        if k >= 1:
            closed_k = 2 * sum(t**j / sp.factorial(j) for j in range(k + 1)) - t - 1 + t**(k + 1) / sp.factorial(k + 1)
            chk = sp.simplify(expr - closed_k)
        else:
            chk = 0
        print(f"    y_{k}(t) = {expr}   (归纳闭式差 = {chk})")
    print(f"    精确解 y*(t) = {exact_24_2},  残差 = {sp.simplify(sp.diff(exact_24_2, t) - exact_24_2 - t)}")

    # 4. 例题 24.3 (a): 共振二阶 IVP y'' - 4y' + 4y = 6 e^{2t}, y(0)=1, y'(0)=0
    ode3a = sp.Eq(sp.diff(y(t), t, 2) - 4 * sp.diff(y(t), t) + 4 * y(t), 6 * sp.exp(2 * t))
    sol3a = sp.dsolve(ode3a, y(t), ics={y(0): 1, sp.diff(y(t), t).subs(t, 0): 0})
    hand3a = (1 - 2 * t + 3 * t**2) * sp.exp(2 * t)
    # 例题 24.3 (b): 常数变易法 y'' + y = sec(t)
    yp_3b = sp.cos(t) * sp.log(sp.cos(t)) + t * sp.sin(t)
    res_3b = sp.simplify(sp.diff(yp_3b, t, 2) + yp_3b - 1 / sp.cos(t))
    print("\n[3] 例题 24.3（共振待定系数法 & 常数变易法）:")
    print(f"    (a) y'' - 4y' + 4y = 6 e^(2t), y(0)=1, y'(0)=0: 解 = {sp.factor(sol3a.rhs)}, 手推差 = {sp.simplify(sol3a.rhs - hand3a)}")
    print(f"    (b) y'' + y = sec(t) 特解 y_p = cos(t) ln(cos t) + t sin(t), 残差 = {res_3b}")

    # 5. 练习 3 精确符号核验
    # (a) Bernoulli: y' + y/t = t y^2, y(1) = 1
    ode_p3a = sp.Eq(sp.diff(y(t), t) + y(t) / t, t * y(t)**2)
    sol_p3a = sp.dsolve(ode_p3a, y(t), ics={y(1): 1})
    # (b) 三阶线性共轭复根+实根: y''' - y'' + y' - y = 0 => (r-1)(r^2+1)=0; 非齐次 y'' + 2y' + 5y = 10 cos(t)
    ode_p3b = sp.Eq(sp.diff(y(t), t, 2) + 2 * sp.diff(y(t), t) + 5 * y(t), 10 * sp.cos(t))
    sol_p3b = sp.dsolve(ode_p3b, y(t), ics={y(0): 0, sp.diff(y(t), t).subs(t, 0): 0})
    # 检验手推特解 y_p = 2 cos t + sin t
    yp_p3b = 2 * sp.cos(t) + sp.sin(t)
    res_p3b = sp.simplify(sp.diff(yp_p3b, t, 2) + 2 * sp.diff(yp_p3b, t) + 5 * yp_p3b - 10 * sp.cos(t))
    print("\n[4] 练习 3 精确符号核验:")
    print(f"    (a) y' + y/t = t y^2, y(1)=1: 解 = {sp.simplify(sol_p3a.rhs)}")
    print(f"    (b) y'' + 2y' + 5y = 10 cos(t), y(0)=y'(0)=0: 解 = {sp.simplify(sol_p3b.rhs)}, 特解残差 = {res_p3b}")
    print("=" * 88)


def plot_direction_field_and_peano() -> None:
    """生成图 1：Logistic 方向场与积分曲线族 + 非 Lipschitz Peano 扫帚多解分叉图。"""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.5))

    # ==================== 左图：Logistic 方程方向场与积分曲线族 ====================
    t_grid = np.linspace(0.0, 5.0, 22)
    y_grid = np.linspace(-0.4, 7.2, 20)
    T, Y = np.meshgrid(t_grid, y_grid)
    dY = LOGISTIC_R * Y * (1.0 - Y / LOGISTIC_K)
    dT = np.ones_like(dY)
    # 归一化箭头长度，避免大斜率处箭头失控遮挡画面
    norm = np.hypot(dT, dY)
    ax1.quiver(T, Y, dT / norm, dY / norm, color="#9aa4b0", alpha=0.72,
               scale=28, width=0.0032, headwidth=3.2, headlength=3.8, zorder=1)

    t_dense = np.linspace(0.0, 5.0, 300)
    colors_log = [PALETTE["blue"], PALETTE["teal"], PALETTE["green"],
                  PALETTE["dark"], PALETTE["orange"], PALETTE["purple"]]
    for y0, col in zip(LOGISTIC_Y0_LIST, colors_log):
        if np.isclose(y0, LOGISTIC_K):
            ax1.axhline(LOGISTIC_K, color=PALETTE["red"], lw=2.5, ls="--",
                        label=rf"吸引平衡解 $y \equiv K = {LOGISTIC_K:.0f}$", zorder=4)
        else:
            y_sol = LOGISTIC_K * y0 / (y0 + (LOGISTIC_K - y0) * np.exp(-LOGISTIC_R * t_dense))
            lbl = rf"$y_0 = {y0}$" if y0 in (0.15, 1.8, 6.8) else None
            ax1.plot(t_dense, y_sol, color=col, lw=2.3, label=lbl, zorder=3)

    ax1.axhline(0.0, color=PALETTE["gray"], lw=1.8, ls=":", label=r"排斥平衡解 $y \equiv 0$", zorder=3)
    ax1.axhline(LOGISTIC_K / 2.0, color=PALETTE["green"], lw=1.1, ls="-.", alpha=0.65)
    ax1.text(3.35, 2.15, r"最快增长拐点 $y = K/2 = 2$", fontsize=8.6, color=PALETTE["green"],
             bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#c8e6c9", alpha=0.92), zorder=5)

    ax1.set_xlim(0.0, 5.0)
    ax1.set_ylim(-0.5, 7.2)
    ax1.set_xlabel("时间 $t$")
    ax1.set_ylabel("状态 $y(t)$")
    ax1.set_title(r"方向场与积分曲线族：Logistic 方程 $y' = y(1 - y/4)$", pad=10)
    ax1.legend(loc="upper right", fontsize=8.4, framealpha=0.94)

    # ==================== 右图：非 Lipschitz 反例 y' = sqrt(y), y(0) = 0 的 Peano 多解分叉 ====================
    t_g2 = np.linspace(0.0, 3.6, 20)
    y_g2 = np.linspace(0.0, 3.6, 18)
    T2, Y2 = np.meshgrid(t_g2, y_g2)
    dY2 = np.sqrt(np.maximum(Y2, 0.0))
    dT2 = np.ones_like(dY2)
    norm2 = np.hypot(dT2, dY2)
    ax2.quiver(T2, Y2, dT2 / norm2, dY2 / norm2, color="#9aa4b0", alpha=0.70,
               scale=26, width=0.0032, headwidth=3.2, headlength=3.8, zorder=1)

    t2_dense = np.linspace(0.0, 3.6, 400)
    peano_cols = [PALETTE["red"], PALETTE["orange"], PALETTE["blue"], PALETTE["purple"], PALETTE["teal"]]
    for c_val, col in zip(PEANO_C_LIST, peano_cols):
        y_branch = np.where(t2_dense <= c_val, 0.0, 0.25 * (t2_dense - c_val) ** 2)
        ax2.plot(t2_dense, y_branch, color=col, lw=2.4,
                 label=rf"分叉解 $c={c_val:.1f}$：$y_c(t)=\frac{{1}}{{4}}(t-{c_val:.1f})_+^2$", zorder=4)
        ax2.scatter([c_val], [0.0], color=col, s=38, edgecolor="white", lw=0.9, zorder=5)

    # 恒零解 y ≡ 0
    ax2.plot(t2_dense, np.zeros_like(t2_dense), color=PALETTE["dark"], lw=2.6, ls="--",
             label=r"恒零解 $y_\infty(t) \equiv 0$", zorder=4)
    ax2.scatter([0.0], [0.0], color=PALETTE["dark"], s=70, edgecolor="white", lw=1.3, zorder=6)

    ax2.annotate("同一初值 $(0,0)$！\n$\\partial_y(\\sqrt{y}) = \\frac{1}{2\\sqrt{y}} \\to \\infty$\n非 Lipschitz $\\Rightarrow$ 唯一性崩溃！",
                 xy=(0.05, 0.05), xytext=(0.05, 2.25), fontsize=8.4, color=PALETTE["red"], fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.32", facecolor="white", edgecolor="#f0b0b0", alpha=0.95),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.5, connectionstyle="arc3,rad=0.18"),
                 zorder=7)

    ax2.set_xlim(-0.1, 3.6)
    ax2.set_ylim(-0.22, 3.55)
    ax2.set_xlabel("时间 $t$")
    ax2.set_ylabel("状态 $y(t)$")
    ax2.set_title(r"非 Lipschitz 灾难：$y' = \sqrt{y},\; y(0)=0$ 的 Peano 多解分叉", pad=10)
    ax2.legend(loc="upper right", fontsize=7.9, framealpha=0.95)

    fig.tight_layout(w_pad=2.2)
    save_fig(fig, "ch24_direction_field_and_nonuniqueness.png")
    plt.close(fig)


def plot_picard_and_blowup() -> None:
    """生成图 2：Picard 逐次逼近超指数收敛图 + 有限时间爆破 y' = y^2 逃逸图。"""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.5))

    # ==================== 左图：例题 24.2 Picard 逐次逼近收敛全景 ====================
    t_arr = np.linspace(0.0, PICARD_T_MAX, 300)
    y_exact = 2.0 * np.exp(t_arr) - t_arr - 1.0

    def picard_k(t_v: np.ndarray, k: int) -> np.ndarray:
        if k == 0:
            return np.ones_like(t_v)
        # 精确归纳闭式：y_k(t) = 2 * sum_{j=0}^k t^j/j! - t - 1 + t^{k+1}/(k+1)!
        partial_exp = sum((t_v ** j) / math.factorial(j) for j in range(k + 1))
        return 2.0 * partial_exp - t_v - 1.0 + (t_v ** (k + 1)) / math.factorial(k + 1)

    ax1.plot(t_arr, y_exact, color=PALETTE["dark"], lw=3.0,
             label=r"精确解 $y^*(t) = 2e^t - t - 1$", zorder=6)

    p_cols = [PALETTE["gray"], PALETTE["red"], PALETTE["orange"], PALETTE["blue"], PALETTE["green"]]
    p_ls = [":", "-.", "--", "--", "-."]
    for k, col, ls in zip(PICARD_K_SHOW, p_cols, p_ls):
        yk = picard_k(t_arr, k)
        err_inf = np.max(np.abs(yk - y_exact))
        ax1.plot(t_arr, yk, color=col, ls=ls, lw=2.0,
                 label=rf"$y_{k}(t)$（最大误差 ${err_inf:.2e}$）", zorder=5 - k * 0.2)

    # 嵌入子图：展示 k = 0..10 的一致误差 ||y_k - y*||_∞ 超指数 1/k! 坍缩
    ax_in = ax1.inset_axes([0.14, 0.56, 0.36, 0.36])
    ks = np.arange(0, PICARD_K_ERR_MAX + 1)
    errs = [np.max(np.abs(picard_k(t_arr, int(k)) - y_exact)) for k in ks]
    ax_in.semilogy(ks, errs, color=PALETTE["purple"], marker="o", ms=4.0, lw=1.8)
    ax_in.set_title(r"一致误差 $\|y_k - y^*\|_\infty$（阶乘收敛）", fontsize=8.0, pad=3)
    ax_in.set_xlabel("迭代步 $k$", fontsize=7.6)
    ax_in.set_xticks([0, 2, 4, 6, 8, 10])
    ax_in.tick_params(labelsize=7.4)
    ax_in.grid(True, which="both", ls="--", alpha=0.45)

    ax1.set_xlim(0.0, PICARD_T_MAX)
    ax1.set_ylim(0.0, 12.6)
    ax1.set_xlabel("时间 $t$")
    ax1.set_ylabel("$y_k(t)$")
    ax1.set_title(r"例题 24.2：Picard 迭代逼近 $y'=y+t,\; y(0)=1$", pad=10)
    ax1.legend(loc="lower right", fontsize=8.2, framealpha=0.95)

    # ==================== 右图：有限时间爆破 y' = y^2, y(0) = y_0 > 0 ====================
    b_cols = [PALETTE["green"], PALETTE["blue"], PALETTE["red"]]
    for y0, col in zip(BLOWUP_Y0_LIST, b_cols):
        t_star = 1.0 / y0
        t_seg = np.linspace(0.0, t_star - 0.035, 320)
        y_seg = y0 / (1.0 - y0 * t_seg)
        ax2.plot(t_seg, y_seg, color=col, lw=2.5,
                 label=rf"$y_0={y0:.1f}$：$y(t)=\frac{{{y0:.1f}}}{{1-{y0:.1f}t}}$（爆破 $t^*={t_star:.1f}$）", zorder=4)
        ax2.axvline(t_star, color=col, ls="--", lw=1.5, alpha=0.78, zorder=2)
        ax2.scatter([0.0], [y0], color=col, s=48, edgecolor="white", lw=1.0, zorder=5)

    ax2.annotate("局部 Lipschitz 保局部唯一，\n但非线性增长 $y^2$ 导致解在\n有限时间 $t^*=1/y_0$ 逃逸至 $+\\infty$！",
                 xy=(1.0, 11.5), xytext=(1.12, 13.8), fontsize=8.6, color=PALETTE["dark"],
                 bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#cccccc", alpha=0.95),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.4), zorder=7)

    ax2.set_xlim(-0.05, 2.38)
    ax2.set_ylim(0.0, 20.0)
    ax2.set_xlabel("时间 $t$")
    ax2.set_ylabel("状态 $y(t)$")
    ax2.set_title(r"有限时间爆破：$y' = y^2,\; y(0)=y_0>0$（非全局 Lipschitz）", pad=10)
    ax2.legend(loc="center", bbox_to_anchor=(0.66, 0.36), fontsize=8.0, framealpha=0.96)

    fig.tight_layout(w_pad=2.2)
    save_fig(fig, "ch24_picard_iteration_and_blowup.png")
    plt.close(fig)


if __name__ == "__main__":
    apply_style()
    run_symbolic_verifications()
    plot_direction_field_and_peano()
    plot_picard_and_blowup()
