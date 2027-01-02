"""
第 26 章配套脚本：一阶线性输运与特征线、连续性方程质量守恒（收缩流对比）、
拟线性 Burgers 方程特征线相交与激波破裂、一维/高维高斯热核基本解、
阶跃初值瞬间光滑化（erf 闭式）、有限杆分离变量法与高频模态平方级衰减验证。

生成图像：
1. assets/ch26_transport_continuity_and_burgers.png
   - (a) 常速线性输运方程 u_t + c u_x = 0 的时空热图与平行特征线族 x - c t = x0；
   - (b) 例题 26.1 收缩速度场 v(x) = -α x 下，连续性方程（质量严格守恒 = 1、峰值指数抬高）
         与纯输运方程（峰值不变、总质量指数流失）多时刻剖面对比；
   - (c) 拟线性 Burgers 方程 u_t + u u_x = 0（初值 g(x) = e^{-x^2}）的 (x, t) 特征线撞车图，
         精准标注首个激波破裂时刻 t_b = sqrt(e / 2) ≈ 1.1658；
   - (d) Burgers 方程波形前倾变陡过程（t = 0, 0.5 t_b, t_b）及破裂点切线垂直化展示。
2. assets/ch26_heat_kernel_and_diffusion.png
   - (a) 一维高斯热核 Φ_1(x, t) 随时间扩散演化（总面积恒为 1，标准差 σ(t) = sqrt(2 D t)）；
   - (b) 例题 26.2 全实轴阶跃初值 u(x,0) = 1_{x>0} 的精确解 0.5 * (1 + erf(x / sqrt(4 D t)))
         展示 t > 0 瞬间 C^∞ 光滑化；
   - (c) 例题 26.3 有限杆 [0, π] 齐次 Dirichlet 热方程分离变量精确解的时空热图；
   - (d) 例题 26.3 前四个奇数高频模态振幅按 exp(-D n^2 t) 平方级衰减（半对数图）
         与 L^2 能量 E(t) 解析公式 vs 数值积分对比。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy import special, integrate
import sympy as sp

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
# 图 1 参数：输运速度、收缩率与 Burgers 参数
ADVECTION_C = 1.4       # 常速输运速度 c
CONTRACTION_ALPHA = 0.6 # 例题 26.1 收缩流速率 α（v(x) = -α x）

# 图 2 参数：热扩散系数与有限杆长度
DIFFUSION_D = 0.5       # 扩散系数 D > 0
ROD_LENGTH = np.pi      # 例题 26.3 有限杆长度 L = π
FOURIER_TERMS = 120     # 分离变量级数截断项数（仅奇数项非零）
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """用 SymPy、SciPy 和 NumPy 全面验证本章所有核心定理与例题公式。"""
    print("=" * 88)
    print("第 26 章偏微分方程（输运与扩散）：SymPy 符号推导与数值精度全量校验")
    print("=" * 88)

    x, y, t = sp.symbols("x y t", real=True)
    D, alpha = sp.symbols("D alpha", positive=True)
    t_pos = sp.symbols("t_pos", positive=True)

    # 1. 验证 1D 与 2D 高斯热核严格满足热方程 ∂_t Φ = D ΔΦ
    phi_1d = sp.exp(-x**2 / (4 * D * t_pos)) / sp.sqrt(4 * sp.pi * D * t_pos)
    res_1d = sp.simplify(sp.diff(phi_1d, t_pos) - D * sp.diff(phi_1d, x, 2))
    phi_2d = sp.exp(-(x**2 + y**2) / (4 * D * t_pos)) / (4 * sp.pi * D * t_pos)
    res_2d = sp.simplify(
        sp.diff(phi_2d, t_pos) - D * (sp.diff(phi_2d, x, 2) + sp.diff(phi_2d, y, 2))
    )
    print("[1] 高斯热核基本解严格满足热方程 ∂_t Φ - D ΔΦ = 0:")
    print(f"    1D 热核残差 = {res_1d}")
    print(f"    2D 热核残差 = {res_2d}")

    # 2. 验证例题 26.1：收缩流 v(x) = -α x 下纯输运 vs 连续性方程精确解及总质量
    v_expr = -alpha * x
    u_trans = sp.exp(-((x * sp.exp(alpha * t)) ** 2) / 2) / sp.sqrt(2 * sp.pi)
    rho_cont = sp.exp(alpha * t) * u_trans
    res_trans = sp.simplify(sp.diff(u_trans, t) + v_expr * sp.diff(u_trans, x))
    res_cont = sp.simplify(sp.diff(rho_cont, t) + sp.diff(rho_cont * v_expr, x))
    mass_trans = sp.simplify(sp.integrate(u_trans, (x, -sp.oo, sp.oo)))
    mass_cont = sp.simplify(sp.integrate(rho_cont, (x, -sp.oo, sp.oo)))
    print("\n[2] 例题 26.1（收缩流 v(x) = -α x 下输运方程 vs 连续性方程符号校验）:")
    print(f"    纯输运残差 u_t + v u_x = {res_trans}, 总积分 ∫u dx = {mass_trans} (不守恒!)")
    print(f"    连续性残差 ρ_t + (ρv)_x = {res_cont}, 总积分 ∫ρ dx = {mass_cont} (严格守恒!)")

    # 3. 验证 Burgers 方程初值 g(x) = exp(-x^2) 的精确激波破裂时刻 t_b
    g_burgers = sp.exp(-x**2)
    gp = sp.diff(g_burgers, x)
    gpp = sp.diff(g_burgers, x, 2)
    crit_pts = sp.solve(gpp, x)  # 拐点 x = ±1/sqrt(2)
    x_break_0 = [pt for pt in crit_pts if pt.is_positive][0]
    min_slope = sp.simplify(gp.subs(x, x_break_0))
    t_break = sp.simplify(-1 / min_slope)
    print("\n[3] 拟线性 Burgers 方程 u_t + u u_x = 0（初值 g(x) = exp(-x^2)）破裂时刻校验:")
    print(f"    最陡下降初值点 x0* = {x_break_0}, 最小斜率 g'(x0*) = {min_slope}")
    print(f"    精确首次破裂时刻 t_b = -1 / inf g'(x) = {t_break} ≈ {float(t_break):.6f}")

    # 4. 验证例题 26.2：阶跃初值热扩散闭式解 u(x,t) = 1/2 * (1 + erf(x / sqrt(4Dt)))
    u_step = sp.Rational(1, 2) * (1 + sp.erf(x / sp.sqrt(4 * D * t_pos)))
    res_step = sp.simplify(sp.diff(u_step, t_pos) - D * sp.diff(u_step, x, 2))
    print("\n[4] 例题 26.2（阶跃初值 erf 闭式热扩散解校验）:")
    print(f"    u_t - D u_xx 符号残差 = {res_step}")

    # 5. 验证例题 26.3：有限杆 [0, π] 能量耗散定理 E'(t) = -D ∫_0^π u_x^2 dx 与巴塞尔恒等式
    D_val = DIFFUSION_D
    k_idx = np.arange(0, 500)
    odd_n = 2 * k_idx + 1
    b_n = 4.0 / (odd_n * np.pi)
    t_test = 0.25
    # 解析能量 E(t) = (π/4) * sum b_n^2 * exp(-2 D n^2 t)
    E_exact = (np.pi / 4.0) * np.sum((b_n**2) * np.exp(-2.0 * D_val * (odd_n**2) * t_test))
    dE_exact = -D_val * (np.pi / 2.0) * np.sum((odd_n**2) * (b_n**2) * np.exp(-2.0 * D_val * (odd_n**2) * t_test))
    # 用高精度数值网格直接算 ∫ u^2 / 2 与 -D ∫ u_x^2
    x_num = np.linspace(0.0, np.pi, 4001)
    u_val = np.sum(
        (b_n[:, None] * np.exp(-D_val * (odd_n[:, None] ** 2) * t_test))
        * np.sin(odd_n[:, None] * x_num[None, :]),
        axis=0,
    )
    ux_val = np.sum(
        (odd_n[:, None] * b_n[:, None] * np.exp(-D_val * (odd_n[:, None] ** 2) * t_test))
        * np.cos(odd_n[:, None] * x_num[None, :]),
        axis=0,
    )
    E_num = 0.5 * np.trapezoid(u_val**2, x_num)
    dE_num = -D_val * np.trapezoid(ux_val**2, x_num)
    # 对比 t=0 巴塞尔奇数项倒数平方和 π^2 / 8
    basel_odd_num = np.sum(1.0 / (odd_n**2))
    print(f"\n[5] 例题 26.3（有限杆 [0, π] 能量耗散定理验证，D={D_val}, t={t_test}）:")
    print(f"    E(t) 解析级数 = {E_exact:.10f}, 数值积分 = {E_num:.10f}, 误差 = {abs(E_exact - E_num):.2e}")
    print(f"    E'(t) 解析值  = {dE_exact:.10f}, -D∫u_x^2 = {dE_num:.10f}, 误差 = {abs(dE_exact - dE_num):.2e}")
    print(f"    t=0 奇倒数平方和 (前500项) = {basel_odd_num:.6f} vs 理论值 π^2/8 = {np.pi**2 / 8:.6f}")

    # 6. 验证对流-扩散方程 Gibbs-Boltzmann 稳态解 ρ_eq = Z^{-1} exp(-V(x)/D) 零通量性质（练习 5）
    V_pot = sp.Function("V")(x)
    rho_eq = sp.exp(-V_pot / D)
    flux_eq = sp.simplify(rho_eq * (-sp.diff(V_pot, x)) - D * sp.diff(rho_eq, x))
    print(f"\n[6] 练习 5（势能场对流-扩散稳态 Gibbs-Boltzmann 零通量校验）: J_eq = {flux_eq}")
    print("=" * 88)


def plot_transport_continuity_and_burgers() -> None:
    """绘制图 1：线性输运特征线、连续性 vs 纯输运、Burgers 特征线撞车与激波破裂。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6))

    # --- (a) 常速线性输运方程 u_t + c u_x = 0 的时空热图与平行特征线 ---
    ax = axes[0, 0]
    x_grid = np.linspace(-2.5, 6.5, 450)
    t_grid = np.linspace(0.0, 2.6, 300)
    X, T = np.meshgrid(x_grid, t_grid)

    # 非对称双峰初值 g(x)
    def g_adv(s: np.ndarray) -> np.ndarray:
        return np.exp(-((s - 0.0) / 0.55) ** 2) + 0.55 * np.exp(-((s - 1.15) / 0.35) ** 2)

    U_adv = g_adv(X - ADVECTION_C * T)
    im = ax.imshow(
        U_adv,
        extent=[x_grid.min(), x_grid.max(), t_grid.min(), t_grid.max()],
        origin="lower",
        aspect="auto",
        cmap="viridis",
    )
    # 叠加平行特征线 x = x0 + c t
    for x0 in np.linspace(-2.0, 3.0, 9):
        t_line = np.linspace(0.0, 2.6, 80)
        x_line = x0 + ADVECTION_C * t_line
        mask = (x_line >= x_grid.min()) & (x_line <= x_grid.max())
        ax.plot(x_line[mask], t_line[mask], color="white", linestyle="--", linewidth=1.0, alpha=0.72)

    # 高亮主峰特征线 x = 0 + c t
    t_main = np.linspace(0.0, 2.6, 80)
    ax.plot(ADVECTION_C * t_main, t_main, color=PALETTE["orange"], linewidth=2.3, label=r"主峰特征线 $x = ct$")
    cbar = fig.colorbar(im, ax=ax, pad=0.02, fraction=0.046)
    cbar.set_label(r"$u(x, t)$")
    ax.set_title(rf"(a) 线性输运 $\partial_t u + c\,\partial_x u = 0$（$c={ADVECTION_C}$）时空演化")
    ax.set_xlabel(r"空间位置 $x$")
    ax.set_ylabel(r"时间 $t$")
    ax.legend(loc="upper left", fontsize=9.5)

    # --- (b) 例题 26.1：收缩流 v(x) = -α x 下连续性方程 vs 纯输运方程 ---
    ax = axes[0, 1]
    x_c = np.linspace(-3.2, 3.2, 600)
    times_c = [0.0, 0.7, 1.4]
    colors_c = [PALETTE["gray"], PALETTE["blue"], PALETTE["red"]]

    for idx, t_val in enumerate(times_c):
        scale = np.exp(CONTRACTION_ALPHA * t_val)
        # 纯输运解 u(x, t) = g(x e^{α t})（总质量变为 e^{-α t}）
        u_val = np.exp(-0.5 * (x_c * scale) ** 2) / np.sqrt(2.0 * np.pi)
        # 连续性方程解 ρ(x, t) = e^{α t} g(x e^{α t})（总质量恒为 1）
        rho_val = scale * u_val
        if idx == 0:
            ax.plot(
                x_c, rho_val, color=colors_c[idx], linewidth=2.3,
                label=r"$t=0$ 初始高斯（质量 $=1.00$）"
            )
        else:
            ax.plot(
                x_c, rho_val, color=colors_c[idx], linewidth=2.3,
                label=rf"连续性 $\rho(x,{t_val})$（质量 $=1.00$）"
            )
            ax.plot(
                x_c, u_val, color=colors_c[idx], linestyle="--", linewidth=1.9,
                label=rf"纯输运 $u(x,{t_val})$（质量 $={np.exp(-CONTRACTION_ALPHA * t_val):.2f}$）"
            )

    ax.annotate(
        r"收缩汇聚：$\nabla\cdot v = -\alpha < 0$" + "\n" + r"$\rho$ 峰值按 $e^{\alpha t}$ 抬升保质量",
        xy=(0.05, 0.92), xytext=(1.05, 0.74),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.4),
        fontsize=9.2, color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.92),
    )
    ax.set_title(rf"(b) 例题 26.1 收缩流 $v(x)=-\alpha x$（$\alpha={CONTRACTION_ALPHA}$）对比")
    ax.set_xlabel(r"空间位置 $x$")
    ax.set_ylabel(r"密度 $\rho$ / 标量值 $u$")
    ax.set_xlim(-3.0, 3.0)
    ax.set_ylim(-0.04, 1.08)
    ax.legend(loc="upper left", fontsize=8.4)

    # --- (c) 拟线性 Burgers 方程 u_t + u u_x = 0 的特征线撞车图 ---
    ax = axes[1, 0]
    t_break = np.sqrt(np.e / 2.0)  # ≈ 1.165822
    x0_star = 1.0 / np.sqrt(2.0)   # ≈ 0.707107
    x_break = x0_star + np.exp(-x0_star**2) * t_break  # = sqrt(2) ≈ 1.414214

    t_b_grid = np.linspace(0.0, 1.85, 200)
    x0_samples = np.linspace(-1.6, 2.2, 29)
    for x0 in x0_samples:
        c_local = np.exp(-x0**2)
        x_char = x0 + c_local * t_b_grid
        # 在 [0, 1.1] 区间内的压缩特征线用蓝色高亮，其余淡灰
        is_compress = 0.0 <= x0 <= 1.25
        ax.plot(
            x_char, t_b_grid,
            color=PALETTE["blue"] if is_compress else PALETTE["gray"],
            linewidth=1.25 if is_compress else 0.9,
            alpha=0.82 if is_compress else 0.45,
        )

    ax.axhline(t_break, color=PALETTE["red"], linestyle="--", linewidth=1.6,
               label=rf"首个破裂时刻 $t_b = \sqrt{{e/2}} \approx {t_break:.3f}$")
    ax.scatter([x_break], [t_break], color=PALETTE["red"], s=70, zorder=6, edgecolor="white", linewidth=1.2)
    ax.annotate(
        r"特征线首次撞车！" + "\n" + r"此后经典光滑解不复存在",
        xy=(x_break, t_break), xytext=(-1.35, 1.42),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.5),
        fontsize=9.2, color=PALETTE["red"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor=PALETTE["red"], alpha=0.94),
    )
    ax.set_title(r"(c) Burgers 方程 $\partial_t u + u\,\partial_x u = 0$ 特征线相交")
    ax.set_xlabel(r"空间位置 $x$")
    ax.set_ylabel(r"时间 $t$")
    ax.set_xlim(-1.6, 2.6)
    ax.set_ylim(0.0, 1.85)
    ax.legend(loc="lower right", fontsize=9.0)

    # --- (d) Burgers 方程波形前倾变陡直至垂直激波 ---
    ax = axes[1, 1]
    x0_dense = np.linspace(-2.5, 3.0, 800)
    g0 = np.exp(-x0_dense**2)
    t_snaps = [
        (0.0, r"$t = 0$（初始高斯波）", PALETTE["gray"], "-"),
        (0.5 * t_break, rf"$t = 0.5\,t_b \approx {0.5 * t_break:.2f}$（前坡变陡）", PALETTE["blue"], "-"),
        (t_break, rf"$t = t_b \approx {t_break:.2f}$（切线垂直，激波诞生！）", PALETTE["red"], "-"),
        (1.45 * t_break, r"$t = 1.45\,t_b$（形式多值翻转，非物理）", PALETTE["orange"], "--"),
    ]
    for t_s, lbl, col, ls in t_snaps:
        x_param = x0_dense + g0 * t_s
        ax.plot(x_param, g0, color=col, linestyle=ls, linewidth=2.2, label=lbl)

    # 标出破裂点
    u_break = np.exp(-x0_star**2)
    ax.scatter([x_break], [u_break], color=PALETTE["red"], s=65, zorder=6, edgecolor="white", linewidth=1.1)
    ax.vlines(x_break, u_break - 0.25, u_break + 0.25, color=PALETTE["red"], linestyle=":", linewidth=1.6)
    ax.annotate(
        r"$\partial_x u \to -\infty$",
        xy=(x_break, u_break), xytext=(x_break + 0.62, u_break + 0.14),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.4),
        fontsize=9.5, color=PALETTE["red"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=PALETTE["red"], alpha=0.94),
    )
    ax.set_title(r"(d) Burgers 波峰跑得快、波谷跑得慢：波前变陡破裂")
    ax.set_xlabel(r"空间位置 $x$")
    ax.set_ylabel(r"$u(x, t)$")
    ax.set_xlim(-2.0, 3.0)
    ax.set_ylim(-0.05, 1.32)
    ax.legend(loc="upper left", fontsize=8.4)

    fig.suptitle("一阶输运、连续性质量守恒与非线性 Burgers 激波破裂全景", fontsize=14.5, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    save_fig(fig, "ch26_transport_continuity_and_burgers.png")
    plt.close(fig)


def plot_heat_kernel_and_diffusion() -> None:
    """绘制图 2：高斯热核演化、erf 瞬间光滑化、有限杆热图、模态平方衰减与能量耗散。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6))
    D = DIFFUSION_D

    # --- (a) 一维高斯热核 Φ_1(x, t) 随时间演化 ---
    ax = axes[0, 0]
    x_k = np.linspace(-3.5, 3.5, 700)
    t_list = [0.03, 0.10, 0.30, 1.00]
    cols_k = [PALETTE["red"], PALETTE["orange"], PALETTE["blue"], PALETTE["green"]]
    for t_val, col in zip(t_list, cols_k):
        sigma = np.sqrt(2.0 * D * t_val)
        phi = np.exp(-(x_k**2) / (4.0 * D * t_val)) / np.sqrt(4.0 * np.pi * D * t_val)
        ax.plot(x_k, phi, color=col, linewidth=2.2,
                label=rf"$t={t_val:.2f}\;(\sigma=\sqrt{{2Dt}}={sigma:.2f})$")
    ax.annotate(
        r"$t \to 0^+$ 时收缩为" + "\n" + r"Dirac $\delta(x)$（面积恒 $=1$）",
        xy=(-0.06, 2.22), xytext=(-3.05, 1.82),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.4),
        fontsize=9.2, color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.94),
    )
    ax.set_title(rf"(a) 一维高斯热核 $\Phi_1(x, t)$ 扩散演化（$D={D}$）")
    ax.set_xlabel(r"空间位置 $x$")
    ax.set_ylabel(r"$\Phi_1(x, t)$")
    ax.set_xlim(-3.2, 3.2)
    ax.set_ylim(-0.08, 2.55)
    ax.legend(loc="upper right", fontsize=8.8)

    # --- (b) 例题 26.2：阶跃初值 u(x,0) = 1_{x>0} 瞬间 C^∞ 光滑化 ---
    ax = axes[0, 1]
    x_s = np.linspace(-3.5, 3.5, 700)
    u0_step = (x_s > 0.0).astype(float)
    ax.step(x_s, u0_step, where="mid", color=PALETTE["dark"], linestyle="--", linewidth=2.0,
            label=r"$t = 0$ 阶跃初值 $\mathbf{1}_{x>0}$（在 $0$ 间断）")
    t_steps = [0.01, 0.08, 0.35, 1.50]
    cols_s = [PALETTE["red"], PALETTE["orange"], PALETTE["blue"], PALETTE["purple"]]
    for t_val, col in zip(t_steps, cols_s):
        u_sol = 0.5 * (1.0 + special.erf(x_s / np.sqrt(4.0 * D * t_val)))
        ax.plot(x_s, u_sol, color=col, linewidth=2.2, label=rf"$t = {t_val:.2f}$（处处 $C^\infty$ 光滑）")

    ax.scatter([0.0], [0.5], color=PALETTE["dark"], s=50, zorder=6)
    ax.annotate(
        r"任意 $t>0$ 恒过 $(0, \frac{1}{2})$" + "\n" + r"间断瞬间被抹平！",
        xy=(0.0, 0.5), xytext=(0.95, 0.24),
        arrowprops=dict(arrowstyle="->", color=PALETTE["dark"], lw=1.3),
        fontsize=9.2,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor=PALETTE["gray"], alpha=0.92),
    )
    ax.set_title(r"(b) 例题 26.2 阶跃初值热扩散：$u=\frac{1}{2}[1+\mathrm{erf}(\frac{x}{\sqrt{4Dt}})]$")
    ax.set_xlabel(r"空间位置 $x$")
    ax.set_ylabel(r"温度 $u(x, t)$")
    ax.set_xlim(-3.2, 3.2)
    ax.set_ylim(-0.08, 1.15)
    ax.legend(loc="upper left", fontsize=8.5)

    # --- (c) 例题 26.3：有限杆 [0, π] 齐次 Dirichlet 热传导时空热图 ---
    ax = axes[1, 0]
    x_rod = np.linspace(0.0, ROD_LENGTH, 300)
    t_rod = np.linspace(0.002, 1.5, 250)
    k_arr = np.arange(0, FOURIER_TERMS)
    n_odd = 2 * k_arr + 1
    b_odd = 4.0 / (n_odd * np.pi)

    # 向量化计算 U(t, x) = sum b_n exp(-D n^2 t) sin(n x)
    # 形状: (len(t_rod), len(x_rod))
    decay = np.exp(-D * np.outer(t_rod, n_odd**2))  # (Nt, K)
    basis = np.sin(np.outer(n_odd, x_rod))          # (K, Nx)
    U_rod = (decay * b_odd[None, :]) @ basis

    im2 = ax.imshow(
        U_rod,
        extent=[0.0, ROD_LENGTH, t_rod.min(), t_rod.max()],
        origin="lower",
        aspect="auto",
        cmap="inferno",
        vmin=0.0,
        vmax=1.05,
    )
    # 叠加等温线
    cs = ax.contour(x_rod, t_rod, U_rod, levels=[0.2, 0.4, 0.6, 0.8], colors="white", linewidths=1.1, alpha=0.85)
    ax.clabel(cs, fmt="%.1f", fontsize=8.8)
    cbar2 = fig.colorbar(im2, ax=ax, pad=0.02, fraction=0.046)
    cbar2.set_label(r"温度 $u(x, t)$")
    ax.set_title(rf"(c) 例题 26.3 有限杆 $[0,\pi]$ Dirichlet 热传导时空热图（$D={D}$）")
    ax.set_xlabel(r"杆位置 $x \in [0, \pi]$")
    ax.set_ylabel(r"时间 $t$")
    ax.set_xticks([0, np.pi / 4, np.pi / 2, 3 * np.pi / 4, np.pi])
    ax.set_xticklabels([r"$0$", r"$\pi/4$", r"$\pi/2$", r"$3\pi/4$", r"$\pi$"])

    # --- (d) 高频模态 n^2 平方级秒杀与 L^2 能量耗散（半对数图） ---
    ax = axes[1, 1]
    t_mod = np.linspace(0.0, 1.2, 240)
    modes_show = [
        (1, PALETTE["blue"], r"$n=1$（速率 $-D\cdot 1^2$）"),
        (3, PALETTE["orange"], r"$n=3$（速率 $-D\cdot 9$）"),
        (5, PALETTE["green"], r"$n=5$（速率 $-D\cdot 25$）"),
        (7, PALETTE["red"], r"$n=7$（速率 $-D\cdot 49$）"),
    ]
    for n_val, col, lbl in modes_show:
        amp = (4.0 / (n_val * np.pi)) * np.exp(-D * (n_val**2) * t_mod)
        ax.semilogy(t_mod, amp, color=col, linewidth=2.1, label=lbl)

    # 叠加总 L^2 能量 E(t) = (π/4) sum b_n^2 exp(-2 D n^2 t)（解析 vs 若干点数值积分校验）
    E_curve = (np.pi / 4.0) * np.sum(
        (b_odd[None, :] ** 2) * np.exp(-2.0 * D * np.outer(t_mod, n_odd**2)),
        axis=1,
    )
    ax.semilogy(t_mod, E_curve, color=PALETTE["dark"], linestyle="--", linewidth=2.3,
                label=r"$L^2$ 能量 $E(t)$")

    t_check = np.array([0.05, 0.25, 0.55, 0.85, 1.10])
    E_check = []
    x_int = np.linspace(0.0, ROD_LENGTH, 1201)
    for tc in t_check:
        u_c = np.sum(
            (b_odd[:, None] * np.exp(-D * (n_odd[:, None] ** 2) * tc))
            * np.sin(n_odd[:, None] * x_int[None, :]),
            axis=0,
        )
        E_check.append(0.5 * np.trapezoid(u_c**2, x_int))
    ax.scatter(t_check, E_check, color=PALETTE["dark"], s=36, zorder=6, label="数值积分校验")

    ax.set_title(r"(d) 高频模态 $e^{-Dn^2 t}$ 平方级衰减与 $L^2$ 能量耗散")
    ax.set_xlabel(r"时间 $t$")
    ax.set_ylabel(r"模态振幅 $|c_n(t)|$ / 能量 $E(t)$（对数轴）")
    ax.set_xlim(0.0, 1.2)
    ax.set_ylim(1e-8, 4.0)
    ax.legend(loc="lower left", fontsize=8.2)

    fig.suptitle("热传导/扩散方程：高斯热核基本解、瞬间光滑化与分离变量谱衰减全景", fontsize=14.5, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    save_fig(fig, "ch26_heat_kernel_and_diffusion.png")
    plt.close(fig)


if __name__ == "__main__":
    apply_style()
    run_symbolic_and_numeric_verifications()
    plot_transport_continuity_and_burgers()
    plot_heat_kernel_and_diffusion()
