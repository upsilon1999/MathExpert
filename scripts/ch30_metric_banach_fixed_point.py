"""
第 30 章：度量空间、巴拿赫空间与压缩映射定理 — 符号/数值验证与高清可视化脚本

生成图像：
1. assets/ch30_banach_contraction_and_counterexamples.png
   - (a) 压缩映射蛛网图：T(x) = cos(x) 在不变闭区间 [0.5, 1.0] 内指数收敛至唯一不动点
   - (b) 半对数收敛速率对比：真实误差 vs 先验误差界 vs 后验误差界
   - (c) 条件缺失反例：严格弱压缩 T(x) = ln(1 + e^x) 无不动点 vs 压缩/发散迭代对比
   - (d) 等价加权范数变压缩：欧氏范数瞬态反弹 vs 加权范数 ||Dx||_inf 严格单调压缩
2. assets/ch30_infinite_dim_and_lp_spaces.png
   - (a) 无穷维范数不等价铁证：f_n(x) = x^n 的 L_inf 恒为 1 而 L_1, L_2 趋于 0
   - (b) (C[0,1], ||·||_1) 非完备漏洞：连续斜坡柯西列收敛到不连续阶跃函数
   - (c) 例题 30.2 Fredholm 积分方程在 Banach 空间 C[0,1] 中的 Picard 迭代一致收敛
   - (d) 有限区间 L^p(0,1) 与序列空间 l^p 的完全反向嵌套对比

运行环境：conda activate mathexpert
"""

import numpy as np
import sympy as sp
from scipy import integrate, optimize
import matplotlib.pyplot as plt

from plot_style import apply_style, save_fig, PALETTE

# ===================== 可调参数区 =====================
# 例题 30.1：T(x) = cos(x)
COS_X0 = 0.1
COS_N_STEPS = 25
COS_Q = float(np.sin(1.0))  # 在 [0.5, 1.0] 上的精确压缩常数 q = sin(1)

# 例题 30.2：Fredholm 积分方程 f(x) = x + lam * \int_0^1 exp(-|x-y|) f(y) dy
FRED_LAM = 0.8
FRED_N_GRID = 401
FRED_ITERS = 16

# 例题 30.3：换尺子变压缩的 2x2 线性迭代 x_{k+1} = B x_k + c
MAT_B = np.array([[0.5, 1.2], [0.0, 0.5]], dtype=float)
VEC_C = np.array([1.0, 1.0], dtype=float)
VEC_X0 = np.array([8.8, 4.0], dtype=float)  # 初始误差 e_0 = x_0 - x* = [2.0, 2.0]，完美触发标准范数瞬态反弹！
WEIGHT_D = np.diag([1.0, 3.0])  # 加权范数 ||x||_D = ||D x||_inf
LIN_STEPS = 22
# =====================================================


def solve_fredholm_exact_nystrom(lam: float, n_grid: int = 401):
    """用高精度复合 Simpson / 梯形 Nyström 法与解析 ODE 约化双重求解例题 30.2。"""
    x = np.linspace(0.0, 1.0, n_grid)
    # 核 K(x, y) = exp(-|x - y|)
    # 注意 f(x) = x + lam * \int_0^1 e^{-|x-y|} f(y) dy
    # 求两次导数：令 g(x) = \int_0^1 e^{-|x-y|} f(y) dy，则 g''(x) = g(x) - 2 f(x)
    # 且边界条件 g'(0) = g(0), g'(1) = -g(1)。
    # 因为 f(x) = x + lam * g(x)，故 g''(x) - (1 - 2*lam)*g(x) = -2x！
    # 当 lam = 0.8 时，2*lam - 1 = 0.6 > 0，令 omega = sqrt(2*lam - 1)：
    # g''(x) + omega^2 g(x) = -2x => g(x) = A cos(omega x) + B sin(omega x) - (2/omega^2) x
    omega = np.sqrt(2.0 * lam - 1.0)
    # g'(x) = -A omega sin(omega x) + B omega cos(omega x) - 2/omega^2
    # 边界条件 1：g'(0) - g(0) = 0 => (B omega - 2/omega^2) - A = 0 => -A + omega B = 2/omega^2
    # 边界条件 2：g'(1) + g(1) = 0 =>
    #   A (cos(w) - w sin(w)) + B (sin(w) + w cos(w)) = 2/w^2 + 2/w^2 = 4/w^2
    M = np.array([
        [-1.0, omega],
        [np.cos(omega) - omega * np.sin(omega), np.sin(omega) + omega * np.cos(omega)],
    ])
    rhs = np.array([2.0 / omega**2, 4.0 / omega**2])
    A, B = np.linalg.solve(M, rhs)
    g_exact = A * np.cos(omega * x) + B * np.sin(omega * x) - (2.0 / omega**2) * x
    f_exact = x + lam * g_exact

    # 独立校验：将 f_exact 代回积分算子右端计算残差
    K = np.exp(-np.abs(x[:, None] - x[None, :]))
    # 梯形权
    w = np.ones(n_grid) * (1.0 / (n_grid - 1))
    w[0] *= 0.5
    w[-1] *= 0.5
    f_rhs = x + lam * (K @ (w * f_exact))
    residual = float(np.max(np.abs(f_exact - f_rhs)))
    return x, f_exact, residual, (A, B, omega)


def run_symbolic_and_numeric_verifications() -> None:
    """运行本章核心定理、例题与不等式的符号与数值全面校验。"""
    print("=" * 72)
    print("第 30 章：度量空间、巴拿赫空间与压缩映射定理 — 符号与数值验证")
    print("=" * 72)

    # 1. 验证例题 30.1：T(x) = cos(x)
    x_star = optimize.brentq(lambda t: np.cos(t) - t, 0.0, 1.0, xtol=1e-15)
    # 从 x_0 = 0.5 启动在不变区间 [0.5, 1.0] 内检验先验/后验界
    xs = [0.5]
    for _ in range(30):
        xs.append(float(np.cos(xs[-1])))
    xs = np.array(xs)
    q = float(np.sin(1.0))
    d10 = abs(xs[1] - xs[0])
    # 保证先验误差 <= 1e-6 所需最小步数 N
    n_req = int(np.ceil(np.log(1e-6 * (1.0 - q) / d10) / np.log(q)))
    print(f"[例题 30.1] Dottie 数 x* = cos(x*) = {x_star:.12f}")
    print(f"  在 [0.5, 1.0] 上 q = sin(1) = {q:.6f}, |x_1 - x_0| = {d10:.6f}")
    print(f"  先验界保证误差 < 1e-6 需步数 N = {n_req}")
    print(f"  第 10 步：真实误差 = {abs(xs[10]-x_star):.3e}, "
          f"后验界 = {q/(1-q)*abs(xs[10]-xs[9]):.3e}, "
          f"先验界 = {q**10/(1-q)*d10:.3e}")

    # 验证方程 x^3 - x - 1 = 0 的压缩形式 g1(x)=(x+1)^(1/3)
    r_cube = optimize.brentq(lambda t: t**3 - t - 1.0, 1.0, 2.0, xtol=1e-15)
    q_g1 = (1.0 / 3.0) * (2.0 ** (-2.0 / 3.0))  # 在 [1, 2] 上 |g1'(x)| <= (1/3)*2^(-2/3)
    print(f"  x^3 - x - 1 = 0 实根 r* = {r_cube:.10f}, g1(x)=(x+1)^(1/3) 在 [1,2] 上 q = {q_g1:.6f}")

    # 2. 验证例题 30.2：Fredholm 积分方程
    t_sym, y_sym = sp.symbols("x y", real=True, nonnegative=True)
    # 核积分最大值：对 x in [0, 1], I(x) = \int_0^x e^{-(x-y)} dy + \int_x^1 e^{-(y-x)} dy = 2 - e^{-x} - e^{-(1-x)}
    I_expr = sp.integrate(sp.exp(-(t_sym - y_sym)), (y_sym, 0, t_sym)) + \
             sp.integrate(sp.exp(-(y_sym - t_sym)), (y_sym, t_sym, 1))
    I_simp = sp.simplify(I_expr)
    I_max_sym = sp.simplify(I_simp.subs(t_sym, sp.Rational(1, 2)))
    lam_crit = float(1.0 / float(I_max_sym))
    # L^2 Hilbert-Schmidt 范数 ||K||_HS = sqrt(\int_0^1 \int_0^1 e^{-2|x-y|} dy dx)
    hs_sq = sp.integrate(
        sp.integrate(sp.exp(-2 * (t_sym - y_sym)), (y_sym, 0, t_sym))
        + sp.integrate(sp.exp(-2 * (y_sym - t_sym)), (y_sym, t_sym, 1)),
        (t_sym, 0, 1),
    )
    hs_val = float(sp.sqrt(sp.simplify(hs_sq)))
    x_grid, f_exact, fred_res, (A_c, B_c, om_c) = solve_fredholm_exact_nystrom(FRED_LAM, FRED_N_GRID)
    # 计算一步迭代 f_1(x) = x 与 f_2(x) = x + lam * \int_0^1 e^{-|x-y|} y dy 的精确闭式
    f2_sym = sp.simplify(
        t_sym
        + sp.Rational(4, 5)
        * (
            sp.integrate(y_sym * sp.exp(-(t_sym - y_sym)), (y_sym, 0, t_sym))
            + sp.integrate(y_sym * sp.exp(-(y_sym - t_sym)), (y_sym, t_sym, 1))
        )
    )
    print(f"\n[例题 30.2] Fredholm 核积分 I(x) = {I_simp}")
    print(f"  max I(x) = I(1/2) = {I_max_sym} = {float(I_max_sym):.6f}, "
          f"L_inf 压缩临界 |lam| < {lam_crit:.6f}")
    print(f"  当 lam = {FRED_LAM} 时 q_inf = {FRED_LAM * float(I_max_sym):.6f} < 1; "
          f"||K||_HS = sqrt({sp.simplify(hs_sq)}) = {hs_val:.6f}, q_L2 = {FRED_LAM * hs_val:.6f}")
    print(f"  解析 ODE 约化解校验：A={A_c:.6f}, B={B_c:.6f}, omega={om_c:.6f}, 离散积分残差 = {fred_res:.3e}")
    print(f"  f_2(x) 闭式 = {f2_sym}")

    # 3. 验证例题 30.3：加权范数变压缩
    eigvals = np.linalg.eigvals(MAT_B)
    rho_B = float(np.max(np.abs(eigvals)))
    norm1_B = float(np.linalg.norm(MAT_B, 1))
    norminf_B = float(np.linalg.norm(MAT_B, np.inf))
    norm2_B = float(np.linalg.norm(MAT_B, 2))
    B_weighted = WEIGHT_D @ MAT_B @ np.linalg.inv(WEIGHT_D)
    normD_B = float(np.linalg.norm(B_weighted, np.inf))
    x_star_lin = np.linalg.solve(np.eye(2) - MAT_B, VEC_C)
    print(f"\n[例题 30.3] 矩阵 B 谱半径 rho(B) = {rho_B:.4f} < 1")
    print(f"  标准诱导范数全超标：||B||_1 = {norm1_B:.4f}, ||B||_inf = {norminf_B:.4f}, ||B||_2 = {norm2_B:.4f}")
    print(f"  加权诱导范数 ||D B D^-1||_inf = {normD_B:.4f} < 1（严格压缩！）")
    print(f"  唯一不动点 x* = (I - B)^-1 c = {x_star_lin}")

    # 4. 验证积分版 Hölder / Minkowski 不等式（p=3, q=3/2）
    p_val, q_val = 3.0, 1.5
    f_h = lambda t: np.sqrt(t)
    g_h = lambda t: 1.0 + t
    lhs_h, _ = integrate.quad(lambda t: abs(f_h(t) * g_h(t)), 0.0, 1.0)
    nf_p = integrate.quad(lambda t: abs(f_h(t)) ** p_val, 0.0, 1.0)[0] ** (1.0 / p_val)
    ng_q = integrate.quad(lambda t: abs(g_h(t)) ** q_val, 0.0, 1.0)[0] ** (1.0 / q_val)
    nfg_p = integrate.quad(lambda t: abs(f_h(t) + g_h(t)) ** p_val, 0.0, 1.0)[0] ** (1.0 / p_val)
    ng_p = integrate.quad(lambda t: abs(g_h(t)) ** p_val, 0.0, 1.0)[0] ** (1.0 / p_val)
    print(f"\n[积分 Hölder & Minkowski 检验] p=3, q=3/2, f(x)=sqrt(x), g(x)=1+x on [0,1]:")
    print(f"  Hölder:    ||fg||_1 = {lhs_h:.6f} <= ||f||_3 ||g||_(3/2) = {nf_p * ng_q:.6f}")
    print(f"  Minkowski: ||f+g||_3 = {nfg_p:.6f} <= ||f||_3 + ||g||_3 = {nf_p + ng_p:.6f}")

    # 5. 验证无穷维闭单位球非紧：l^2 标准基两两距离 sqrt(2)
    print(f"\n[无穷维非紧检验] l^2 标准基任意两异元距离 ||e^(j) - e^(k)||_2 = {np.sqrt(2.0):.6f}（无柯西子列！）")
    print("=" * 72)


def plot_banach_contraction_and_counterexamples() -> None:
    """绘制图 1：Banach 压缩映射定理几何蛛网、误差界、反例与等价范数变压缩。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(15.0, 11.4))
    ax1, ax2, ax3, ax4 = axes.ravel()

    # ---------- (a) 压缩映射蛛网图：T(x) = cos(x) ----------
    t = np.linspace(0.0, 1.25, 400)
    x_star = optimize.brentq(lambda s: np.cos(s) - s, 0.0, 1.0, xtol=1e-15)
    # 标出不变闭区间 [0.5, 1.0]
    ax1.axvspan(0.5, 1.0, color="#dbeafe", alpha=0.35, zorder=1, label=r"不变闭区间 $I=[0.5, 1.0]$")
    ax1.axhspan(0.5, 1.0, color="#dbeafe", alpha=0.20, zorder=1)
    ax1.plot(t, t, "--", color=PALETTE["gray"], linewidth=1.6, label=r"恒等线 $y = x$", zorder=2)
    ax1.plot(t, np.cos(t), color=PALETTE["blue"], linewidth=2.6, label=r"压缩映射 $y = \cos x$", zorder=3)

    # 绘制蛛网轨迹（从 x_0 = 0.1 出发）
    x_cur = COS_X0
    cx, cy = [x_cur], [0.0]
    for _ in range(12):
        y_nxt = float(np.cos(x_cur))
        cx.extend([x_cur, y_nxt])
        cy.extend([y_nxt, y_nxt])
        x_cur = y_nxt
    ax1.plot(cx, cy, color=PALETTE["orange"], linewidth=1.8, alpha=0.92, zorder=4,
             label=rf"Picard 迭代蛛网（$x_0={COS_X0}$）")
    ax1.scatter([COS_X0], [0.0], s=60, color=PALETTE["orange"], edgecolor="white", linewidth=1.0, zorder=6)
    ax1.scatter([x_star], [x_star], s=95, color=PALETTE["red"], edgecolor="white", linewidth=1.2, zorder=7)
    ax1.annotate(
        rf"唯一不动点 $x^* \approx {x_star:.5f}$" + "\n" + r"在 $[0.5,1]$ 上 $|T'(x)| \leq \sin 1 \approx 0.841 < 1$",
        xy=(x_star, x_star), xytext=(0.18, 0.24),
        fontsize=8.6, fontweight="bold", color=PALETTE["red"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5, connectionstyle="arc3,rad=0.16"),
    )
    ax1.annotate(
        r"$x_0 = 0.1$", xy=(COS_X0, 0.0), xytext=(0.16, 0.07),
        fontsize=8.6, fontweight="bold", color="#c2410c",
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=1.3),
    )
    ax1.set_xlim(0.0, 1.22)
    ax1.set_ylim(0.0, 1.22)
    ax1.set_aspect("equal")
    ax1.set_xlabel("$x$", fontsize=10.5)
    ax1.set_ylabel("$y$", fontsize=10.5)
    ax1.legend(loc="upper right", fontsize=8.3, framealpha=0.95)
    ax1.set_title(r"(a) Banach 压缩映射几何蛛网：$x_{n+1} = \cos(x_n)$", fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (b) 真实误差 vs 先验界 vs 后验界（从 x_0 = 0.5 起） ----------
    xs = [0.5]
    for _ in range(COS_N_STEPS):
        xs.append(float(np.cos(xs[-1])))
    xs = np.array(xs)
    n_idx = np.arange(1, COS_N_STEPS + 1)
    true_err = np.abs(xs[1:] - x_star)
    apriori_err = (COS_Q ** n_idx) / (1.0 - COS_Q) * abs(xs[1] - xs[0])
    apost_err = (COS_Q / (1.0 - COS_Q)) * np.abs(xs[1:] - xs[:-1])

    ax2.semilogy(n_idx, apriori_err, "s--", color=PALETTE["purple"], markersize=4.8, linewidth=2.0,
                 label=r"先验误差界 $\frac{q^n}{1-q}|x_1 - x_0|$（无需迭代即可预估步数）")
    ax2.semilogy(n_idx, apost_err, "^-.", color=PALETTE["orange"], markersize=5.0, linewidth=2.1,
                 label=r"后验误差界 $\frac{q}{1-q}|x_n - x_{n-1}|$（停机判据更紧致）")
    ax2.semilogy(n_idx, true_err, "o-", color=PALETTE["blue"], markersize=5.2, linewidth=2.4,
                 label=r"真实误差 $|x_n - x^*|$（局部斜率 $|T'(x^*)|=\sin x^*\approx 0.674$）")
    ax2.axhline(1e-6, color=PALETTE["gray"], linestyle=":", linewidth=1.3, label=r"目标精度 $10^{-6}$")
    ax2.annotate(
        "真实误差严格受两道铁壁夹控：\n" + r"$|x_n - x^*| \leq$ 后验界 $\leq$ 先验界",
        xy=(14, true_err[13]), xytext=(3.0, 2.0e-5),
        fontsize=8.5, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.4, connectionstyle="arc3,rad=0.14"),
    )
    ax2.set_xlim(0.5, COS_N_STEPS + 0.5)
    ax2.set_ylim(1e-7, 10.0)
    ax2.set_xlabel("迭代步数 $n$（起点 $x_0 = 0.5$）", fontsize=10.5)
    ax2.set_ylabel("绝对误差（对数尺度）", fontsize=10.5)
    ax2.legend(loc="lower left", fontsize=8.0, framealpha=0.95)
    ax2.set_title(r"(b) 指数收敛速率验证：先验界、后验界与真实误差", fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (c) 反例：严格弱压缩 T(x)=ln(1+e^x) 无不动点 vs 非压缩对比 ----------
    u = np.linspace(-2.5, 4.0, 400)
    T_weak = np.log1p(np.exp(u))
    ax3.plot(u, u, "--", color=PALETTE["gray"], linewidth=1.7, label=r"对角线 $y = x$")
    ax3.plot(u, T_weak, color=PALETTE["red"], linewidth=2.6,
             label=r"反例 $T(x)=\ln(1+e^x)$：处处 $0 < T'(x) < 1$ 却永不相交！")
    ax3.plot(u, u + 0.55, ":", color=PALETTE["purple"], linewidth=2.1,
             label=r"非扩张平移 $S(x) = x + 0.55$（$q=1$ 无不动点）")

    # 演示从 x_0 = -1.5 出发的迭代一路逃向 +inf
    xw = -1.5
    wx, wy = [xw], [xw]
    for _ in range(5):
        yw = float(np.log1p(np.exp(xw)))
        wx.extend([xw, yw])
        wy.extend([yw, yw])
        xw = yw
    ax3.plot(wx, wy, color=PALETTE["orange"], linewidth=1.9, label=r"$T(x)=\ln(1+e^x)$ 迭代阶梯（逃向 $+\infty$！）")
    ax3.annotate(
        "严格弱压缩失败铁证：\n"
        + r"$|T(x)-T(y)| < |x-y|$ 处处成立，" + "\n"
        + r"但 $\sup T'(x) = 1$（无一致 $q<1$），" + "\n"
        + r"因 $e^x < 1+e^x \Rightarrow T(x) > x$，绝无不动点！",
        xy=(2.2, np.log1p(np.exp(2.2))), xytext=(-2.35, 2.35),
        fontsize=8.3, fontweight="bold", color=PALETTE["red"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5, connectionstyle="arc3,rad=-0.12"),
    )
    ax3.set_xlim(-2.5, 4.0)
    ax3.set_ylim(-2.2, 4.5)
    ax3.set_xlabel("$x$", fontsize=10.5)
    ax3.set_ylabel("$y$", fontsize=10.5)
    ax3.legend(loc="lower right", fontsize=8.0, framealpha=0.95)
    ax3.set_title(r"(c) 定理条件敏感性：缺少一致常数 $q<1$ 的经典无解反例", fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (d) 例题 30.3：欧氏范数瞬态反弹 vs 等价加权范数严格压缩 ----------
    x_star_lin = np.linalg.solve(np.eye(2) - MAT_B, VEC_C)
    xk = VEC_X0.copy()
    err_l2 = [float(np.linalg.norm(xk - x_star_lin, 2))]
    err_linf = [float(np.linalg.norm(xk - x_star_lin, np.inf))]
    err_D = [float(np.linalg.norm(WEIGHT_D @ (xk - x_star_lin), np.inf))]
    for _ in range(LIN_STEPS):
        xk = MAT_B @ xk + VEC_C
        diff = xk - x_star_lin
        err_l2.append(float(np.linalg.norm(diff, 2)))
        err_linf.append(float(np.linalg.norm(diff, np.inf)))
        err_D.append(float(np.linalg.norm(WEIGHT_D @ diff, np.inf)))

    steps = np.arange(0, LIN_STEPS + 1)
    # 归一化到初始值 1 以便直观对比是否单调下降
    ax4.semilogy(steps, np.array(err_l2) / err_l2[0], "o-", color=PALETTE["red"], linewidth=2.3, markersize=5.0,
                 label=r"标准欧氏范数 $\|\mathbf{e}_k\|_2/\|\mathbf{e}_0\|_2$（$\|\mathbf{B}\|_2\approx 1.38 > 1$，先反弹！）")
    ax4.semilogy(steps, np.array(err_linf) / err_linf[0], "s--", color=PALETTE["orange"], linewidth=2.0, markersize=4.6,
                 label=r"标准 $L_\infty$ 范数 $\|\mathbf{e}_k\|_\infty/\|\mathbf{e}_0\|_\infty$（$\|\mathbf{B}\|_\infty=1.7 > 1$，先暴涨！）")
    ax4.semilogy(steps, np.array(err_D) / err_D[0], "^-", color=PALETTE["green"], linewidth=2.6, markersize=5.5,
                 label=r"加权范数 $\|\mathbf{D}\mathbf{e}_k\|_\infty/\|\mathbf{D}\mathbf{e}_0\|_\infty$（$q_D = 0.9 < 1$，步步严格压扁！）")
    ax4.axhline(1.0, color=PALETTE["gray"], linestyle=":", linewidth=1.3)
    peak_ratio_inf = err_linf[1] / err_linf[0]
    ax4.annotate(
        rf"$k=1$ 时标准 $L_\infty$ 误差反弹至 ${peak_ratio_inf:.2f}\times$！" + "\n"
        + r"但换用等价加权尺子 $\mathbf{D}=\mathrm{diag}(1,3)$ 后，" + "\n"
        + r"立刻满足 $\|\mathbf{D}\mathbf{B}\mathbf{D}^{-1}\|_\infty = 0.9 < 1$！",
        xy=(1, peak_ratio_inf), xytext=(5.0, 0.35),
        fontsize=8.3, fontweight="bold", color=PALETTE["green"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#f0fdf4", edgecolor=PALETTE["green"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.4, connectionstyle="arc3,rad=0.18"),
    )
    ax4.set_xlim(-0.4, LIN_STEPS + 0.4)
    ax4.set_ylim(1e-5, 4.0)
    ax4.set_xlabel("迭代步数 $k$", fontsize=10.5)
    ax4.set_ylabel("相对初始误差的范数比值（对数尺度）", fontsize=10.5)
    ax4.legend(loc="lower left", fontsize=7.9, framealpha=0.95)
    ax4.set_title(r"(d) 例题 30.3：换一把等价范数让非压缩瞬间变严格压缩", fontsize=11.0, fontweight="bold", pad=8)

    fig.suptitle(r"第 30 章核心直觉（一）：Banach 不动点定理、误差界、条件反例与等价范数技巧",
                 fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch30_banach_contraction_and_counterexamples.png")
    plt.close(fig)


def plot_infinite_dim_and_lp_spaces() -> None:
    """绘制图 2：无穷维范数不等价、C[0,1] L^1 非完备、Fredholm 积分方程迭代与 L^p vs l^p 反向嵌套。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(15.0, 11.4))
    ax1, ax2, ax3, ax4 = axes.ravel()

    # ---------- (a) 无穷维范数不等价铁证：f_n(x) = x^n ----------
    x = np.linspace(0.0, 1.0, 500)
    ns = [1, 3, 10, 50]
    cols_a = [PALETTE["blue"], PALETTE["teal"], PALETTE["orange"], PALETTE["red"]]
    for n, col in zip(ns, cols_a):
        y = x ** n
        ax1.plot(x, y, color=col, linewidth=2.4,
                 label=rf"$f_{{{n}}}(x)=x^{{{n}}}$：$\|f\|_\infty=1$, $\|f\|_1={1/(n+1):.3f}$, $\|f\|_2={1/np.sqrt(2*n+1):.3f}$")
    ax1.fill_between(x, 0, x ** 50, color=PALETTE["red"], alpha=0.14)
    ax1.scatter([1.0], [1.0], s=75, color=PALETTE["dark"], zorder=6)
    ax1.annotate(
        r"端点死钉在 $f_n(1)=1$：$\|f_n\|_\infty \equiv 1$ 纹丝不动！" + "\n"
        + r"面积却以 $\|f_n\|_1 = \frac{1}{n+1} \to 0$ 坍缩为零！" + "\n"
        + r"$\Rightarrow$ 绝无常数 $C$ 使 $\|f\|_\infty \leq C\|f\|_1$！",
        xy=(0.98, 0.45), xytext=(0.06, 0.56),
        fontsize=8.4, fontweight="bold", color=PALETTE["red"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5, connectionstyle="arc3,rad=-0.12"),
    )
    ax1.set_xlim(-0.02, 1.03)
    ax1.set_ylim(-0.04, 1.12)
    ax1.set_xlabel("$x \\in [0, 1]$", fontsize=10.5)
    ax1.set_ylabel("$f_n(x) = x^n$", fontsize=10.5)
    ax1.legend(loc="upper left", fontsize=8.0, framealpha=0.95)
    ax1.set_title(r"(a) 无穷维颠覆一：$C[0,1]$ 上 $\|\cdot\|_\infty$ 与 $\|\cdot\|_1, \|\cdot\|_2$ 不等价",
                  fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (b) (C[0,1], ||·||_1) 非完备漏洞：连续斜坡列逼近阶跃函数 ----------
    x_r = np.linspace(0.0, 1.0, 1000)
    ramp_ns = [2, 5, 20, 100]
    cols_b = [PALETTE["blue"], PALETTE["teal"], PALETTE["orange"], PALETTE["purple"]]
    for n, col in zip(ramp_ns, cols_b):
        # 在 [0.5 - 1/(2n), 0.5 + 1/(2n)] 上从 0 线性攀升到 1
        y_r = np.clip(0.5 + n * (x_r - 0.5), 0.0, 1.0)
        ax2.plot(x_r, y_r, color=col, linewidth=2.2,
                 label=rf"连续斜坡 $f_{{{n}}}(x)$（过渡带宽 $1/{n}$）")
    # 极限阶跃函数（不连续！）
    ax2.plot([0.0, 0.5], [0.0, 0.0], "--", color=PALETTE["red"], linewidth=2.5, label=r"极限阶跃函数 $H(x - \frac{1}{2}) \notin C[0,1]$")
    ax2.plot([0.5, 1.0], [1.0, 1.0], "--", color=PALETTE["red"], linewidth=2.5)
    ax2.scatter([0.5, 0.5], [0.0, 1.0], s=55, facecolors="white", edgecolors=PALETTE["red"], linewidth=1.8, zorder=7)
    ax2.annotate(
        r"$L^1$ 距离 $\|f_n - f_m\|_1 = \frac{1}{4}\left|\frac{1}{n} - \frac{1}{m}\right| \to 0$" + "\n"
        + r"是货真价实的柯西列，但极限出现" + "\n"
        + r"跳变断崖，彻底逃出连续函数空间 $C[0,1]$！",
        xy=(0.50, 0.50), xytext=(0.56, 0.22),
        fontsize=8.3, fontweight="bold", color=PALETTE["red"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5, connectionstyle="arc3,rad=-0.16"),
    )
    ax2.set_xlim(-0.02, 1.02)
    ax2.set_ylim(-0.08, 1.15)
    ax2.set_xlabel("$x \\in [0, 1]$", fontsize=10.5)
    ax2.set_ylabel("$f_n(x)$", fontsize=10.5)
    ax2.legend(loc="upper left", fontsize=8.0, framealpha=0.95)
    ax2.set_title(r"(b) 无穷维颠覆二：$(C[0,1], \|\cdot\|_1)$ 不完备（有洞！）",
                  fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (c) 例题 30.2：Fredholm 积分方程在 C[0,1] 中的 Picard 迭代一致收敛 ----------
    xg, f_exact, _, _ = solve_fredholm_exact_nystrom(FRED_LAM, FRED_N_GRID)
    K = np.exp(-np.abs(xg[:, None] - xg[None, :]))
    w = np.ones(FRED_N_GRID) * (1.0 / (FRED_N_GRID - 1))
    w[0] *= 0.5
    w[-1] *= 0.5

    f_cur = np.zeros_like(xg)  # f_0(x) = 0
    saved = {0: f_cur.copy()}
    errs_inf = [float(np.max(np.abs(f_cur - f_exact)))]
    for k in range(1, FRED_ITERS + 1):
        f_cur = xg + FRED_LAM * (K @ (w * f_cur))
        errs_inf.append(float(np.max(np.abs(f_cur - f_exact))))
        if k in (1, 2, 4, 8, FRED_ITERS):
            saved[k] = f_cur.copy()

    iter_styles = [
        (0, PALETTE["gray"], ":"),
        (1, PALETTE["teal"], "-."),
        (2, PALETTE["orange"], "--"),
        (4, PALETTE["purple"], "-."),
        (8, PALETTE["blue"], "-"),
    ]
    for k, col, ls in iter_styles:
        ax3.plot(xg, saved[k], linestyle=ls, color=col, linewidth=2.1,
                 label=rf"$f_{{{k}}}(x)$（$\|f_{{{k}}}-f^*\|_\infty = {errs_inf[k]:.3e}$）")
    ax3.plot(xg, f_exact, color=PALETTE["red"], linewidth=2.8, alpha=0.90,
             label=rf"精确唯一解 $f^*(x)$（$f_{{{FRED_ITERS}}}$ 误差 ${errs_inf[FRED_ITERS]:.2e}$）")
    ax3.annotate(
        rf"$\lambda = {FRED_LAM}$ 时压缩常数：" + "\n"
        + rf"$q_\infty = 2\lambda(1-e^{{-1/2}}) \approx {2*FRED_LAM*(1-np.exp(-0.5)):.3f} < 1$" + "\n"
        + r"在完备空间 $(C[0,1], \|\cdot\|_\infty)$ 内" + "\n"
        + r"一致收敛到唯一连续解！",
        xy=(0.62, f_exact[int(0.62 * (FRED_N_GRID - 1))]), xytext=(0.04, 1.48),
        fontsize=8.3, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.5, connectionstyle="arc3,rad=-0.12"),
    )
    ax3.set_xlim(-0.02, 1.02)
    ax3.set_ylim(-0.08, 2.15)
    ax3.set_xlabel("$x \\in [0, 1]$", fontsize=10.5)
    ax3.set_ylabel("$f_k(x)$", fontsize=10.5)
    ax3.legend(loc="lower right", fontsize=7.9, framealpha=0.95)
    ax3.set_title(r"(c) 例题 30.2：Fredholm 积分方程在 Banach 空间 $C[0,1]$ 的 Picard 迭代",
                  fontsize=11.0, fontweight="bold", pad=8)

    # ---------- (d) 有限区间 L^p(0,1) 与无穷序列 l^p 的完全反向嵌套对比 ----------
    # 用截断尺度 M = 10^1 .. 10^5 对比：
    # 1) 序列 a_k = 1/k 的前 M 项和：\sum_{k=1}^M (1/k) ~ ln M 发散 vs \sum_{k=1}^M (1/k)^2 -> pi^2/6 收敛 (l^1 \subset l^2)
    # 2) 函数 f(x) = x^{-1/2} 在 [1/M, 1] 上的积分：\int_{1/M}^1 x^{-1/2} dx = 2(1 - 1/sqrt(M)) -> 2 收敛
    #    vs \int_{1/M}^1 (x^{-1/2})^2 dx = ln M 发散 (L^2(0,1) \subset L^1(0,1)!)
    M_grid = np.logspace(0.5, 4.5, 300)
    # 离散部分和（连续解析高精度近似：H_M ~ ln M + gamma + 1/(2M)）
    gamma_em = 0.5772156649
    seq_l1 = np.log(M_grid) + gamma_em + 0.5 / M_grid
    seq_l2 = (np.pi**2 / 6.0) - 1.0 / (M_grid + 0.5)
    # 连续区间 [1/M, 1] 截断积分
    fun_L1 = 2.0 * (1.0 - 1.0 / np.sqrt(M_grid))
    fun_L2 = np.log(M_grid)

    ax4.semilogx(M_grid, seq_l1, color=PALETTE["red"], linewidth=2.5,
                 label=r"序列 $a_k=\frac{1}{k}$ 的 $\ell^1$ 部分和 $\sum_{k=1}^M \frac{1}{k} \sim \ln M \to \infty$（发散！）")
    ax4.semilogx(M_grid, seq_l2, "--", color=PALETTE["orange"], linewidth=2.4,
                 label=r"序列 $a_k=\frac{1}{k}$ 的 $\ell^2$ 平方和 $\sum_{k=1}^M \frac{1}{k^2} \to \frac{\pi^2}{6}$（收敛！）")
    ax4.semilogx(M_grid, fun_L2, color=PALETTE["purple"], linewidth=2.5, linestyle="-.",
                 label=r"函数 $x^{-1/2}$ 的 $L^2$ 截断积分 $\int_{1/M}^1 x^{-1}dx = \ln M \to \infty$（发散！）")
    ax4.semilogx(M_grid, fun_L1, color=PALETTE["green"], linewidth=2.6,
                 label=r"函数 $x^{-1/2}$ 的 $L^1$ 截断积分 $\int_{1/M}^1 x^{-1/2}dx \to 2$（收敛！）")
    ax4.annotate(
        "反向嵌套铁律（切勿混淆！）：\n"
        + r"• 序列空间（防无穷远尾巴）：$\ell^1 \subset \ell^2 \subset \ell^\infty$（严格包含）" + "\n"
        + r"• 有限区间（防局部奇点爆破）：$L^\infty \subset L^2 \subset L^1$（严格包含）",
        xy=(2000, np.log(2000)), xytext=(70.0, 3.0),
        fontsize=8.2, fontweight="bold", color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f8fafc", edgecolor="#64748b", alpha=0.96),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["purple"], lw=1.4, connectionstyle="arc3,rad=-0.14"),
    )
    ax4.set_xlim(3.0, 3.5e4)
    ax4.set_ylim(0.0, 12.2)
    ax4.set_xlabel("截断尺度 $M$（序列前 $M$ 项 / 积分区间 $[1/M, 1]$，对数尺度）", fontsize=10.2)
    ax4.set_ylabel("截断范数幂值（部分和 / 截断积分）", fontsize=10.5)
    ax4.legend(loc="upper left", fontsize=7.6, framealpha=0.95)
    ax4.set_title(r"(d) $L^p(0,1)$ 与 $\ell^p$ 反向嵌套实证：局部奇点 vs 无穷远尾巴",
                  fontsize=11.0, fontweight="bold", pad=8)

    fig.suptitle(r"第 30 章核心直觉（二）：无穷维空间三大颠覆、Fredholm 积分算子与 $L^p/\ell^p$ 嵌套对比",
                 fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch30_infinite_dim_and_lp_spaces.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_banach_contraction_and_counterexamples()
    plot_infinite_dim_and_lp_spaces()
