"""
Ch 34 — 随机变量分布、多维变换与条件期望：可视化与符号/数值验证脚本

内容涵盖：
1. SymPy 符号验证：
   - 例题 34.1：独立 Gamma 变换 (U, V) = (X+Y, X/(X+Y)) 的雅可比行列式与独立分解
   - 例题 34.2：Unif(0,1) 卷积三角密度、高斯比值 Cauchy 密度、Exp 次序统计量期望
   - 例题 34.3：非矩形域 D={0<x<1, x^2<y<1} 边缘密度、条件期望、塔性质、全方差公式与最优线性逼近 MSE
   - 练习 4：极坐标 Box-Muller 逆变换雅可比行列式与高斯分解
2. 高清配图 1 (assets/ch34_cdf_quantile_and_2d_jacobian.png)：
   - 混合分布右连续 CDF 与广义分位数函数 F^{-1}(u) 映射
   - 二维非线性变换 (X, Y) -> (U, V) 变换前/后等高线与散点几何对比
   - 独立标准高斯比值 Y/X 服从标准 Cauchy 分布重尾对比
3. 高清配图 2 (assets/ch34_order_stats_and_cond_exp.png)：
   - n=5 个 i.i.d. Unif(0,1) 次序统计量精确 Beta(k, n-k+1) 密度曲线与直方图
   - 非矩形域条件期望曲线 E[Y|X] vs 最佳线性回归线 + 条件 ±1σ(x) 异方差带
   - 条件期望 L^2 最佳逼近定理（扰动 MSE 抛物线精确验证勾股定理）
   - 全方差公式 Var(Y) = E[Var(Y|X)] + Var(E[Y|X]) 精确分解与蒙特卡洛校验
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
from scipy import stats, integrate
import sympy as sp

from plot_style import apply_style, save_fig, PALETTE

# ==============================================================================
# 可调全局参数（集中置顶，便于读者修改探索）
# ==============================================================================
SEED = 2027
N_MC_JACOBIAN = 40_000      # 二维非线性变换蒙特卡洛样本数
N_MC_CAUCHY = 120_000       # 高斯比值 Cauchy 蒙特卡洛样本数
N_MC_ORDER = 80_000         # 次序统计量蒙特卡洛样本数
N_MC_COND = 150_000         # 条件期望与全方差蒙特卡洛样本数

GAMMA_ALPHA = 2.0           # 例题 34.1: X ~ Gamma(alpha, lam)
GAMMA_BETA = 3.0            # 例题 34.1: Y ~ Gamma(beta, lam)
GAMMA_LAM = 1.0             # 例题 34.1: 速率参数 lambda
ORDER_N = 5                 # 次序统计量样本容量 n


def run_symbolic_verifications() -> dict:
    """使用 SymPy 对本章核心定理、例题与练习进行零误差符号推导校验。"""
    print("=" * 72)
    print("1. SymPy 符号验证（例题 34.1 ~ 34.3 与核心定理）")
    print("=" * 72)

    # --- 例题 34.1：独立 Gamma -> (U, V) = (X+Y, X/(X+Y)) ---
    u, v = sp.symbols("u v", positive=True)
    alpha, beta, lam = sp.symbols("alpha beta lambda", positive=True)
    x_inv = u * v
    y_inv = u * (1 - v)
    J_inv = sp.Matrix([
        [sp.diff(x_inv, u), sp.diff(x_inv, v)],
        [sp.diff(y_inv, u), sp.diff(y_inv, v)],
    ])
    det_J_inv = sp.simplify(J_inv.det())
    abs_det_J_inv = sp.simplify(sp.Abs(det_J_inv))

    p_X = (lam**alpha / sp.gamma(alpha)) * x_inv**(alpha - 1) * sp.exp(-lam * x_inv)
    p_Y = (lam**beta / sp.gamma(beta)) * y_inv**(beta - 1) * sp.exp(-lam * y_inv)
    p_UV = sp.simplify(p_X * p_Y * abs_det_J_inv)

    p_U_target = (lam**(alpha + beta) / sp.gamma(alpha + beta)) * u**(alpha + beta - 1) * sp.exp(-lam * u)
    p_V_target = (sp.gamma(alpha + beta) / (sp.gamma(alpha) * sp.gamma(beta))) * v**(alpha - 1) * (1 - v)**(beta - 1)
    diff_34_1 = sp.simplify(p_UV - p_U_target * p_V_target)
    print(f"[例题 34.1] det(J_{{g^-1}}) = {det_J_inv}, |det| = {abs_det_J_inv}")
    print(f"[例题 34.1] p_UV - p_Gamma(a+b,lam)*p_Beta(a,b) = {diff_34_1}")
    assert diff_34_1 == 0

    # --- 例题 34.2(b)：标准高斯比值 Z = Y/X -> Cauchy(0, 1) ---
    x_s, z_s = sp.symbols("x z", real=True)
    # p_Z(z) = \int_{-\infty}^\infty |x| * (1/(2*pi)) * exp(-x^2*(1+z^2)/2) dx
    # 利用偶函数对称性 = 2 * \int_0^\infty x * (1/(2*pi)) * exp(-x^2*(1+z^2)/2) dx
    integrand_cauchy = 2 * x_s * (1 / (2 * sp.pi)) * sp.exp(-x_s**2 * (1 + z_s**2) / 2)
    p_cauchy = sp.simplify(sp.integrate(integrand_cauchy, (x_s, 0, sp.oo)))
    print(f"[例题 34.2(b)] 标准高斯比值密度 p_Z(z) = {p_cauchy}")
    assert sp.simplify(p_cauchy - 1 / (sp.pi * (1 + z_s**2))) == 0

    # --- 例题 34.3：D = {0 < x < 1, x^2 < y < 1} 均匀分布 ---
    x, y = sp.symbols("x y", real=True)
    area_D = sp.integrate(sp.integrate(1, (y, x**2, 1)), (x, 0, 1))
    p_xy = sp.Rational(1, 1) / area_D  # 3/2
    p_x = sp.simplify(sp.integrate(p_xy, (y, x**2, 1)))
    p_y = sp.simplify(sp.integrate(p_xy, (x, 0, sp.sqrt(y))))

    E_Y_given_X = sp.simplify(sp.integrate(y * (p_xy / p_x), (y, x**2, 1)))
    E_Y2_given_X = sp.simplify(sp.integrate(y**2 * (p_xy / p_x), (y, x**2, 1)))
    Var_Y_given_X = sp.simplify(E_Y2_given_X - E_Y_given_X**2)

    E_X = sp.integrate(x * p_x, (x, 0, 1))
    E_X2 = sp.integrate(x**2 * p_x, (x, 0, 1))
    Var_X = sp.simplify(E_X2 - E_X**2)

    E_Y_direct = sp.integrate(y * p_y, (y, 0, 1))
    E_Y_tower = sp.integrate(E_Y_given_X * p_x, (x, 0, 1))
    E_Y2_direct = sp.integrate(y**2 * p_y, (y, 0, 1))
    Var_Y_direct = sp.simplify(E_Y2_direct - E_Y_direct**2)

    E_Var_Y_given_X = sp.integrate(Var_Y_given_X * p_x, (x, 0, 1))
    Var_E_Y_given_X = sp.simplify(
        sp.integrate(E_Y_given_X**2 * p_x, (x, 0, 1)) - E_Y_tower**2
    )
    diff_total_var = sp.simplify(Var_Y_direct - (E_Var_Y_given_X + Var_E_Y_given_X))

    # 最佳线性逼近 a* + b* X 与其均方误差
    E_XY = sp.integrate(x * E_Y_given_X * p_x, (x, 0, 1))
    Cov_XY = sp.simplify(E_XY - E_X * E_Y_direct)
    b_lin = sp.simplify(Cov_XY / Var_X)
    a_lin = sp.simplify(E_Y_direct - b_lin * E_X)
    mse_const = Var_Y_direct
    mse_lin = sp.simplify(
        sp.integrate(
            sp.integrate((y - (a_lin + b_lin * x))**2 * p_xy, (y, x**2, 1)),
            (x, 0, 1),
        )
    )
    mse_cond_exp = E_Var_Y_given_X  # E[(Y - E[Y|X])^2] = E[Var(Y|X)]

    # 验证残差与任意 h(X) = sin(pi*X) 的正交性 & 扰动均方误差解析式
    E_sin2 = sp.simplify(sp.integrate(sp.sin(sp.pi * x)**2 * p_x, (x, 0, 1)))
    ortho_check = sp.simplify(
        sp.integrate(
            sp.integrate((y - E_Y_given_X) * sp.sin(sp.pi * x) * p_xy, (y, x**2, 1)),
            (x, 0, 1),
        )
    )

    print(f"[例题 34.3] 面积 |D| = {area_D}, p_XY = {p_xy}")
    print(f"[例题 34.3] p_X(x) = {p_x}, p_Y(y) = {p_y}")
    print(f"[例题 34.3] E[Y|X=x] = {E_Y_given_X}, Var(Y|X=x) = {Var_Y_given_X}")
    print(f"[例题 34.3] E[X] = {E_X}, Var(X) = {Var_X}, Cov(X,Y) = {Cov_XY}")
    print(f"[例题 34.3] 塔性质: E[Y] = {E_Y_direct}, E[E[Y|X]] = {E_Y_tower}")
    print(f"[例题 34.3] 全方差: Var(Y) = {Var_Y_direct} = E[Var(Y|X)]({E_Var_Y_given_X}) + Var(E[Y|X])({Var_E_Y_given_X}), 差={diff_total_var}")
    print(f"[例题 34.3] 最佳线性预测: y_lin(x) = {a_lin} + ({b_lin})*x")
    print(f"[例题 34.3] MSE 对比: 常数={float(mse_const):.6f} ({mse_const}), 线性={float(mse_lin):.6f} ({mse_lin}), 条件期望={float(mse_cond_exp):.6f} ({mse_cond_exp})")
    print(f"[例题 34.3] 正交检验 E[(Y-E[Y|X])sin(pi*X)] = {ortho_check}, E[sin^2(pi*X)] = {E_sin2} ({float(E_sin2):.6f})")

    assert E_Y_direct == E_Y_tower
    assert diff_total_var == 0
    assert ortho_check == 0

    # --- Box-Muller 逆变换验证（正文中经典应用） ---
    u1, u2 = sp.symbols("u1 u2", positive=True)
    z1_bm = sp.sqrt(-2 * sp.log(u1)) * sp.cos(2 * sp.pi * u2)
    z2_bm = sp.sqrt(-2 * sp.log(u1)) * sp.sin(2 * sp.pi * u2)
    J_bm = sp.Matrix([
        [sp.diff(z1_bm, u1), sp.diff(z1_bm, u2)],
        [sp.diff(z2_bm, u1), sp.diff(z2_bm, u2)],
    ])
    det_J_bm = sp.simplify(J_bm.det())
    # z1^2 + z2^2 = -2 ln(u1) => u1 = exp(-(z1^2+z2^2)/2)
    # p_{Z1,Z2} = 1 / |det J_bm| = u1 / (2*pi) = (1/(2*pi)) exp(-(z1^2+z2^2)/2)
    print(f"[Box-Muller] det(J_BM) = {det_J_bm} => 1/|det(J_BM)| = u1/(2*pi) = (1/(2*pi))*exp(-(z1^2+z2^2)/2)")
    assert sp.simplify(det_J_bm + 2 * sp.pi / u1) == 0

    return {
        "a_lin": float(a_lin),
        "b_lin": float(b_lin),
        "E_Y": float(E_Y_direct),
        "Var_Y": float(Var_Y_direct),
        "E_Var_Y_given_X": float(E_Var_Y_given_X),
        "Var_E_Y_given_X": float(Var_E_Y_given_X),
        "mse_lin": float(mse_lin),
        "E_sin2": float(E_sin2),
    }


def make_figure_1(rng: np.random.Generator) -> None:
    """绘制高清配图 1：CDF/广义分位数函数、二维非线性雅可比变换、高斯比值 Cauchy 分布。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.2))
    fig.suptitle(
        "Ch 34：广义分位数函数、二维雅可比变量代换与重尾比值分布",
        fontsize=15, fontweight="bold", y=0.98
    )

    # ------------------------------------------------------------------
    # (a) 混合分布 CDF F_X(x) 与广义分位数函数 F_X^{-1}(u)
    # 构造：0.3*delta_0 + 0.35*Unif(0,1) + 0.35*Unif(2,3)
    #   包含：x=0 处跳跃原子（跳幅0.3）、(1,2) 处平坦平台（概率密度0）、连续爬坡段
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    # 分段绘制右连续 CDF，避开跳变点连线
    x_seg1 = np.linspace(-0.6, 0.0, 80, endpoint=False)
    y_seg1 = np.zeros_like(x_seg1)
    x_seg2 = np.linspace(0.0, 1.0, 120)
    y_seg2 = 0.30 + 0.35 * x_seg2
    x_seg3 = np.linspace(1.0, 2.0, 80)
    y_seg3 = np.full_like(x_seg3, 0.65)
    x_seg4 = np.linspace(2.0, 3.0, 120)
    y_seg4 = 0.65 + 0.35 * (x_seg4 - 2.0)
    x_seg5 = np.linspace(3.0, 3.6, 60)
    y_seg5 = np.ones_like(x_seg5)

    for xs, ys in [(x_seg1, y_seg1), (x_seg2, y_seg2), (x_seg3, y_seg3),
                   (x_seg4, y_seg4), (x_seg5, y_seg5)]:
        ax.plot(xs, ys, color=PALETTE["blue"], lw=2.6)

    # 标注右连续实心点与左极限空心点
    ax.plot(0.0, 0.0, "o", mfc="white", mec=PALETTE["blue"], ms=7, mew=2, zorder=5)
    ax.plot(0.0, 0.30, "o", mfc=PALETTE["blue"], mec=PALETTE["blue"], ms=7, zorder=5)
    ax.vlines(0.0, 0.0, 0.30, color=PALETTE["blue"], ls=":", lw=1.4, alpha=0.8)

    # 演示三条关键 u -> F^{-1}(u) 反向映射箭头
    # u1 = 0.18 落在跳变区 -> 全部映射回原子 x=0
    # u2 = 0.65 落在平台高度 -> 取下确界 inf = 1.0（左端点！）
    # u3 = 0.85 落在严格递增段 -> 唯一逆 x = 2 + (0.85-0.65)/0.35 = 2.571
    demos = [
        (0.18, 0.0, PALETTE["red"], r"$u_1=0.18 \mapsto F^{-1}=0$（落入跳点）"),
        (0.65, 1.0, PALETTE["green"], r"$u_2=0.65 \mapsto F^{-1}=1$（平台取下确界）"),
        (0.85, 2.0 + 0.20 / 0.35, PALETTE["orange"], r"$u_3=0.85 \mapsto F^{-1}\approx 2.57$"),
    ]
    for u_val, x_val, col, lbl in demos:
        ax.hlines(u_val, -0.6, x_val, color=col, ls="--", lw=1.5, alpha=0.9)
        ax.vlines(x_val, -0.04, u_val, color=col, ls="--", lw=1.5, alpha=0.9)
        ax.plot(x_val, u_val, "o", color=col, ms=6.5, zorder=6)
        ax.plot(-0.6, u_val, "s", color=col, ms=5.5, zorder=6)
        ax.plot(x_val, -0.04, "v", color=col, ms=6.5, zorder=6, label=lbl)

    ax.annotate("跳跃原子\n$P(X=0)=0.3$", xy=(0.0, 0.15), xytext=(0.32, 0.10),
                fontsize=9.2, color=PALETTE["dark"],
                arrowprops=dict(arrowstyle="->", color=PALETTE["dark"], lw=1.0))
    ax.annotate("零概率平台\n$F_X$ 恒等于 $0.65$", xy=(1.55, 0.65), xytext=(1.25, 0.42),
                fontsize=9.2, color=PALETTE["dark"],
                arrowprops=dict(arrowstyle="->", color=PALETTE["dark"], lw=1.0))

    ax.set_xlim(-0.65, 3.6)
    ax.set_ylim(-0.08, 1.18)
    ax.set_xlabel(r"$x$")
    ax.set_ylabel(r"$F_X(x) = P(X \leq x)$")
    ax.set_title("(a) 混合分布右连续 CDF 与广义分位数 $F_X^{-1}(u)$")
    ax.legend(loc="upper left", fontsize=8.3, framealpha=0.95)

    # ------------------------------------------------------------------
    # (b) & (c) 例题 34.1 二维非线性变换 (X, Y) -> (U, V)
    # X ~ Gamma(2, 1), Y ~ Gamma(3, 1) 独立
    # U = X + Y ~ Gamma(5, 1), V = X/(X+Y) ~ Beta(2, 3) 独立！
    # ------------------------------------------------------------------
    X_samp = rng.gamma(shape=GAMMA_ALPHA, scale=1.0 / GAMMA_LAM, size=N_MC_JACOBIAN)
    Y_samp = rng.gamma(shape=GAMMA_BETA, scale=1.0 / GAMMA_LAM, size=N_MC_JACOBIAN)
    U_samp = X_samp + Y_samp
    V_samp = X_samp / U_samp

    # 检验独立性与边缘分布统计量
    corr_uv = np.corrcoef(U_samp, V_samp)[0, 1]
    print(f"\n[数值验证 例题 34.1] N={N_MC_JACOBIAN}: Corr(U, V) = {corr_uv:.5f} (理论 0)")
    print(f"  E[U]={U_samp.mean():.4f} (理论 {GAMMA_ALPHA+GAMMA_BETA:.4f}), "
          f"E[V]={V_samp.mean():.4f} (理论 {GAMMA_ALPHA/(GAMMA_ALPHA+GAMMA_BETA):.4f})")

    # (b) 变换前 (X, Y) 联合密度等高线 + 等 u / 等 v 坐标网
    ax = axes[0, 1]
    idx_plot = slice(0, 3500)
    ax.scatter(X_samp[idx_plot], Y_samp[idx_plot], s=4, alpha=0.18,
               color=PALETTE["blue"], edgecolors="none", rasterized=True)

    xg = np.linspace(0.02, 7.5, 220)
    yg = np.linspace(0.02, 9.0, 220)
    XX, YY = np.meshgrid(xg, yg)
    pXY_grid = (stats.gamma.pdf(XX, a=GAMMA_ALPHA, scale=1.0 / GAMMA_LAM)
                * stats.gamma.pdf(YY, a=GAMMA_BETA, scale=1.0 / GAMMA_LAM))
    cs1 = ax.contour(XX, YY, pXY_grid, levels=7, cmap="viridis", linewidths=1.5)
    ax.clabel(cs1, inline=True, fontsize=8, fmt="%.3f")

    # 叠加等 u 斜线 (x + y = u0) 和等 v 射线 (y = ((1-v0)/v0) x)
    for u0 in [3.0, 5.0, 7.0]:
        xs_line = np.linspace(0, min(u0, 7.5), 50)
        ax.plot(xs_line, u0 - xs_line, color=PALETTE["red"], ls="--", lw=1.0, alpha=0.65)
    for v0 in [0.25, 0.50, 0.75]:
        xs_ray = np.linspace(0, 7.5, 50)
        ax.plot(xs_ray, ((1 - v0) / v0) * xs_ray, color=PALETTE["orange"], ls=":", lw=1.1, alpha=0.75)

    ax.text(4.8, 2.35, r"等 $u$ 线 $x+y=7$", color=PALETTE["red"], fontsize=8.8, rotation=-40)
    ax.text(5.2, 5.65, r"等 $v$ 射线 $v=0.5$", color=PALETTE["orange"], fontsize=8.8, rotation=40)
    ax.set_xlim(0, 7.5)
    ax.set_ylim(0, 9.0)
    ax.set_xlabel(r"$x \sim \mathrm{Gamma}(2, 1)$")
    ax.set_ylabel(r"$y \sim \mathrm{Gamma}(3, 1)$")
    ax.set_title(r"(b) 变换前：独立 $(X, Y)$ 联合等高线与 $(u, v)$ 斜坐标网")

    # (c) 变换后 (U, V) 联合密度等高线（雅可比拉直为水平垂直独立乘积！）
    ax = axes[1, 0]
    ax.scatter(U_samp[idx_plot], V_samp[idx_plot], s=4, alpha=0.18,
               color=PALETTE["teal"], edgecolors="none", rasterized=True)

    ug = np.linspace(0.05, 13.0, 220)
    vg = np.linspace(0.005, 0.995, 220)
    UU, VV = np.meshgrid(ug, vg)
    pUV_grid = (stats.gamma.pdf(UU, a=GAMMA_ALPHA + GAMMA_BETA, scale=1.0 / GAMMA_LAM)
                * stats.beta.pdf(VV, a=GAMMA_ALPHA, b=GAMMA_BETA))
    cs2 = ax.contour(UU, VV, pUV_grid, levels=7, cmap="plasma", linewidths=1.5)
    ax.clabel(cs2, inline=True, fontsize=8, fmt="%.3f")

    for u0 in [3.0, 5.0, 7.0]:
        ax.axvline(u0, color=PALETTE["red"], ls="--", lw=1.0, alpha=0.65)
    for v0 in [0.25, 0.50, 0.75]:
        ax.axhline(v0, color=PALETTE["orange"], ls=":", lw=1.1, alpha=0.75)

    ax.text(
        7.4, 0.84,
        f"$|\\det\\mathbf{{J}}_{{\\mathbf{{g}}^{{-1}}}}| = u$\n"
        f"$\\widehat{{\\mathrm{{Corr}}}}(U,V) = {corr_uv:+.4f}$",
        fontsize=9.2,
        bbox=dict(boxstyle="round,pad=0.35", fc="white", ec=PALETTE["purple"], alpha=0.92),
    )
    ax.set_xlim(0, 13.0)
    ax.set_ylim(0, 1.0)
    ax.set_xlabel(r"$u = x + y \sim \mathrm{Gamma}(5, 1)$")
    ax.set_ylabel(r"$v = x / (x+y) \sim \mathrm{Beta}(2, 3)$")
    ax.set_title(r"(c) 变换后：$(U, V)$ 雅可比拉直为严格独立乘积密度")

    # ------------------------------------------------------------------
    # (d) 例题 34.2(b)：独立标准高斯比值 Z = Y/X ~ Cauchy(0, 1) 重尾对比
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    Gx = rng.standard_normal(N_MC_CAUCHY)
    Gy = rng.standard_normal(N_MC_CAUCHY)
    Z_ratio = Gy / Gx
    Z_clip = Z_ratio[(Z_ratio >= -8.0) & (Z_ratio <= 8.0)]
    tail_frac_mc = np.mean(np.abs(Z_ratio) > 8.0)
    tail_frac_th = 2.0 * (0.5 - np.arctan(8.0) / np.pi)
    print(f"[数值验证 例题 34.2(b)] P(|Y/X| > 8): MC={tail_frac_mc:.5f}, Cauchy 理论={tail_frac_th:.5f}")

    # 顺手做例题 34.2(a) 三角卷积数值校验
    U1 = rng.random(N_MC_CAUCHY)
    U2 = rng.random(N_MC_CAUCHY)
    S_tri = U1 + U2
    ks_tri = stats.kstest(S_tri, stats.triang(c=0.5, loc=0.0, scale=2.0).cdf)
    print(f"[数值验证 例题 34.2(a)] Unif(0,1)+Unif(0,1) vs 三角分布 KS 检验 p={ks_tri.pvalue:.4f}")

    z_grid = np.linspace(-8.0, 8.0, 400)
    # 注意：直方图按截断区间归一化会除以 (1 - tail_frac)，改为手动按全体样本计算频数密度
    bins = np.linspace(-8.0, 8.0, 81)
    counts, edges = np.histogram(Z_clip, bins=bins)
    dens = counts / (N_MC_CAUCHY * (edges[1] - edges[0]))
    centers = 0.5 * (edges[:-1] + edges[1:])
    ax.bar(centers, dens, width=(edges[1] - edges[0]) * 0.9, alpha=0.45,
           color=PALETTE["teal"], label=f"MC 样本 $Y/X$（$N={N_MC_CAUCHY//1000}\\mathrm{{k}}$）")

    ax.plot(z_grid, stats.cauchy.pdf(z_grid), color=PALETTE["red"], lw=2.5,
            label=r"解析解 $\mathrm{Cauchy}(0,1): \frac{1}{\pi(1+z^2)}$")
    ax.plot(z_grid, stats.norm.pdf(z_grid), color=PALETTE["blue"], lw=2.0, ls="--",
            label=r"对比：标准正态 $\mathcal{N}(0,1)$")

    ax.annotate(
        f"重尾：$P(|Z|>8)={tail_frac_th*100:.2f}\\%$\n（正态仅 $1.2\\times 10^{{-15}}$！）",
        xy=(5.5, stats.cauchy.pdf(5.5)), xytext=(2.1, 0.22),
        fontsize=8.8, color=PALETTE["red"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.1),
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=PALETTE["red"], alpha=0.9),
    )
    ax.set_xlim(-8.0, 8.0)
    ax.set_ylim(0, 0.44)
    ax.set_xlabel(r"$z = y / x$")
    ax.set_ylabel("概率密度 $p_Z(z)$")
    ax.set_title(r"(d) 例题 34.2(b)：标准高斯比值 $Y/X \sim \mathrm{Cauchy}(0,1)$")
    ax.legend(loc="upper left", fontsize=8.5)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "ch34_cdf_quantile_and_2d_jacobian.png")
    plt.close(fig)


def make_figure_2(rng: np.random.Generator, sym: dict) -> None:
    """绘制高清配图 2：次序统计量家族、非矩形域条件期望曲线、L^2 最佳逼近与全方差分解。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.2))
    fig.suptitle(
        "Ch 34：次序统计量分布、条件期望 $L^2$ 正交投影与全方差分解",
        fontsize=15, fontweight="bold", y=0.98
    )

    # ------------------------------------------------------------------
    # (a) n=5 个 i.i.d. Unif(0,1) 的全部次序统计量 X_(1)..X_(5) ~ Beta(k, 6-k)
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    samples_u = rng.random((N_MC_ORDER, ORDER_N))
    samples_sorted = np.sort(samples_u, axis=1)
    x_grid = np.linspace(0.001, 0.999, 300)
    colors = [PALETTE["blue"], PALETTE["teal"], PALETTE["green"], PALETTE["orange"], PALETTE["red"]]

    for k in range(1, ORDER_N + 1):
        col = colors[k - 1]
        ax.hist(samples_sorted[:, k - 1], bins=45, density=True, alpha=0.22, color=col)
        pdf_k = stats.beta.pdf(x_grid, a=k, b=ORDER_N - k + 1)
        ax.plot(x_grid, pdf_k, color=col, lw=2.3,
                label=rf"$X_{{({k})}} \sim \mathrm{{Beta}}({k}, {ORDER_N - k + 1})$")

    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 5.4)
    ax.set_xlabel(r"$x \in (0, 1)$")
    ax.set_ylabel(r"概率密度 $p_{X_{(k)}}(x)$")
    ax.set_title(rf"(a) $n={ORDER_N}$ 个独立 $\mathrm{{Unif}}(0,1)$ 的全部次序统计量")
    ax.legend(loc="upper center", ncol=2, fontsize=8.5, framealpha=0.92)

    # ------------------------------------------------------------------
    # 采样例题 34.3：D = {0 < x < 1, x^2 < y < 1} 均匀分布（拒绝采样精确无偏）
    # ------------------------------------------------------------------
    xs_list, ys_list = [], []
    collected = 0
    while collected < N_MC_COND:
        batch = int((N_MC_COND - collected) * 1.65) + 1000
        xb = rng.random(batch)
        yb = rng.random(batch)
        mask = yb > xb**2
        xs_list.append(xb[mask])
        ys_list.append(yb[mask])
        collected += int(mask.sum())
    X_d = np.concatenate(xs_list)[:N_MC_COND]
    Y_d = np.concatenate(ys_list)[:N_MC_COND]

    # 数值核验例题 34.3 的所有关键指标
    E_Y_given_X_mc = 0.5 * (1.0 + X_d**2)
    Var_Y_given_X_mc = (1.0 - X_d**2)**2 / 12.0
    resid = Y_d - E_Y_given_X_mc

    mc_E_Y = Y_d.mean()
    mc_Var_Y = Y_d.var()
    mc_E_Var = Var_Y_given_X_mc.mean()
    mc_Var_E = E_Y_given_X_mc.var()
    mc_mse_cond = np.mean(resid**2)
    mc_mse_lin = np.mean((Y_d - (sym["a_lin"] + sym["b_lin"] * X_d))**2)
    mc_ortho_sin = np.mean(resid * np.sin(np.pi * X_d))
    mc_ortho_x = np.mean(resid * X_d)

    print(f"\n[数值验证 例题 34.3] N={N_MC_COND}:")
    print(f"  E[Y]: MC={mc_E_Y:.6f}, 精确={sym['E_Y']:.6f}")
    print(f"  Var(Y): MC={mc_Var_Y:.6f}, 精确={sym['Var_Y']:.6f}")
    print(f"  E[Var(Y|X)]: MC={mc_E_Var:.6f}, 精确={sym['E_Var_Y_given_X']:.6f}")
    print(f"  Var(E[Y|X]): MC={mc_Var_E:.6f}, 精确={sym['Var_E_Y_given_X']:.6f}")
    print(f"  MSE(条件期望): MC={mc_mse_cond:.6f} vs 精确={sym['E_Var_Y_given_X']:.6f}")
    print(f"  MSE(最佳线性): MC={mc_mse_lin:.6f} vs 精确={sym['mse_lin']:.6f}")
    print(f"  正交性检验: E[(Y-E[Y|X])X]={mc_ortho_x:+.2e}, E[(Y-E[Y|X])sin(pi*X)]={mc_ortho_sin:+.2e}")

    # ------------------------------------------------------------------
    # (b) 例题 34.3：非矩形域 D、条件期望曲线 E[Y|X] vs 最佳线性回归线
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    ax.scatter(X_d[:4500], Y_d[:4500], s=4.5, alpha=0.22,
               color=PALETTE["blue"], edgecolors="none", rasterized=True,
               label="联合样本 $(X,Y) \\sim \\mathrm{Unif}(D)$")

    xg = np.linspace(0.0, 1.0, 300)
    y_lower = xg**2
    y_cond = 0.5 * (1.0 + xg**2)
    sigma_cond = (1.0 - xg**2) / np.sqrt(12.0)
    y_lin = sym["a_lin"] + sym["b_lin"] * xg

    ax.plot(xg, y_lower, color=PALETTE["dark"], lw=1.6, ls="-", label=r"支撑域下边界 $y = x^2$")
    ax.fill_between(xg, y_cond - sigma_cond, y_cond + sigma_cond,
                    color=PALETTE["red"], alpha=0.14, label=r"条件异方差带 $\mathbb{E}[Y | X]\pm\sigma(X)$")
    ax.plot(xg, y_cond, color=PALETTE["red"], lw=2.8,
            label=r"条件期望 $\mathbb{E}[Y | X=x] = \frac{1+x^2}{2}$")
    ax.plot(xg, y_lin, color=PALETTE["orange"], lw=2.3, ls="--",
            label=r"最佳线性逼近 $\frac{42}{95} + \frac{8}{19}x$")
    ax.axhline(sym["E_Y"], color=PALETTE["gray"], lw=1.4, ls=":",
               label=r"无条件均值 $\mathbb{E}[Y] = \frac{3}{5}$")

    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.04)
    ax.set_xlabel(r"$x$")
    ax.set_ylabel(r"$y$")
    ax.set_title(r"(b) 例题 34.3：非矩形域条件期望曲线 vs 最佳线性逼近")
    ax.legend(loc="lower right", fontsize=8.1, framealpha=0.94)

    # ------------------------------------------------------------------
    # (c) L^2 正交投影与最佳均方逼近：扰动 h_delta(X) = E[Y|X] + delta*sin(pi*X)
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    deltas = np.linspace(-0.25, 0.25, 61)
    mse_theory = sym["E_Var_Y_given_X"] + (deltas**2) * sym["E_sin2"]
    sin_X = np.sin(np.pi * X_d)
    mse_mc = np.array([np.mean((Y_d - (E_Y_given_X_mc + d * sin_X))**2) for d in deltas])

    ax.plot(deltas, mse_theory, color=PALETTE["blue"], lw=2.6,
            label=r"解析勾股曲线 $\mathbb{E}[\mathrm{Var}(Y | X)] + \delta^2\mathbb{E}[\sin^2(\pi X)]$")
    ax.plot(deltas[::4], mse_mc[::4], "o", color=PALETTE["red"], ms=5.2,
            label="蒙特卡洛实测 $\\widehat{\\mathrm{MSE}}(\\delta)$")

    ax.axhline(sym["mse_lin"], color=PALETTE["orange"], ls="--", lw=1.9,
               label=rf"最佳线性逼近 $\mathrm{{MSE}} = \frac{{193}}{{3325}} \approx {sym['mse_lin']:.4f}$")
    ax.axhline(sym["Var_Y"], color=PALETTE["gray"], ls=":", lw=1.8,
               label=rf"常数预测 $\mathrm{{Var}}(Y) = \frac{{12}}{{175}} \approx {sym['Var_Y']:.4f}$")
    ax.plot(0.0, sym["E_Var_Y_given_X"], "*", color=PALETTE["green"], ms=13, zorder=7,
            label=rf"全局唯一极小 $\delta=0$: $\frac{{2}}{{35}} \approx {sym['E_Var_Y_given_X']:.4f}$")

    ax.set_ylim(0.0545, 0.098)
    ax.set_xlabel(r"扰动幅度 $\delta$（预测器 $h_\delta(X) = \mathbb{E}[Y | X] + \delta\sin(\pi X)$）")
    ax.set_ylabel(r"均方误差 $\mathbb{E}[(Y - h_\delta(X))^2]$")
    ax.set_title(r"(c) 条件期望作为 $L^2$ 唯一正交投影的均方误差验证")
    ax.legend(loc="upper center", fontsize=8.0, framealpha=0.94)

    # ------------------------------------------------------------------
    # (d) 全方差公式 Var(Y) = E[Var(Y|X)] + Var(E[Y|X]) 能量分解对比
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    labels = [
        "总方差\n$\\mathrm{Var}(Y)$",
        "组内未解释方差\n$\\mathbb{E}[\\mathrm{Var}(Y | X)]$",
        "组间可解释方差\n$\\mathrm{Var}(\\mathbb{E}[Y | X])$",
        "两项之和\n(勾股验证)",
    ]
    exact_vals = [
        sym["Var_Y"],
        sym["E_Var_Y_given_X"],
        sym["Var_E_Y_given_X"],
        sym["E_Var_Y_given_X"] + sym["Var_E_Y_given_X"],
    ]
    mc_vals = [mc_Var_Y, mc_E_Var, mc_Var_E, mc_E_Var + mc_Var_E]
    frac_strs = ["12/175", "2/35", "2/175", "12/175"]

    x_pos = np.arange(len(labels))
    w = 0.34
    bars1 = ax.bar(x_pos - w / 2, exact_vals, width=w, color=PALETTE["blue"],
                   alpha=0.88, label="解析精确值")
    bars2 = ax.bar(x_pos + w / 2, mc_vals, width=w, color=PALETTE["teal"],
                   alpha=0.85, label=f"蒙特卡洛（$N={N_MC_COND//1000}\\mathrm{{k}}$）")

    for i, (b1, b2, fstr) in enumerate(zip(bars1, bars2, frac_strs)):
        h1 = b1.get_height()
        ax.text(b1.get_x() + b1.get_width() / 2, h1 + 0.0018,
                f"{fstr}\n({h1:.4f})", ha="center", va="bottom", fontsize=8.3, color=PALETTE["dark"])
        h2 = b2.get_height()
        ax.text(b2.get_x() + b2.get_width() / 2, h2 + 0.0018,
                f"{h2:.4f}", ha="center", va="bottom", fontsize=8.0, color=PALETTE["teal"])

    mant, exp_i = f"{mc_ortho_x:+.2e}".split("e")
    ax.text(
        1.12, 0.088,
        f"正交内积检验：$\\widehat{{\\mathbb{{E}}}}[(Y-\\mathbb{{E}}[Y | X])\\cdot X] = {mant}\\times 10^{{{int(exp_i)}}}$",
        ha="center", fontsize=8.5,
        bbox=dict(boxstyle="round,pad=0.35", fc="#f8f9fa", ec=PALETTE["green"], alpha=0.95),
    )

    ax.set_xticks(x_pos)
    ax.set_xticklabels(labels, fontsize=9.2)
    ax.set_ylim(0, 0.105)
    ax.set_ylabel("方差（平方误差能量）")
    ax.set_title("(d) 全方差公式（希尔伯特空间勾股定理）精确分解")
    ax.legend(loc="upper right", fontsize=8.8)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "ch34_order_stats_and_cond_exp.png")
    plt.close(fig)


def main() -> None:
    apply_style()
    sym = run_symbolic_verifications()
    rng = np.random.default_rng(SEED)
    make_figure_1(rng)
    make_figure_2(rng, sym)
    print("\nCh 34 全部符号验证、数值检验与高清配图生成完毕！")


if __name__ == "__main__":
    main()
