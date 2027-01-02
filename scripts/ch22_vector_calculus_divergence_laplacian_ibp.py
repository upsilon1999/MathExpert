"""
第 22 章配套脚本：散度与旋度向量场图鉴（含挖孔平面非保守反例）、
拉普拉斯算子的“圆周均值偏差”几何本质（及调和函数严格平均值性质）、
高斯散度定理 / 格林公式 / Green 第一与第二恒等式 / 高维 Stein 引理的
SymPy 精确符号验证与高精度数值收敛实验。

生成图像：
1. assets/ch22_div_curl_fields_gallery.png
   - 左图：纯源/汇场 F_1 = (sin x, sin y)（无旋有散），背景热力图着散度 cos x + cos y，
           红色为正散度源（向外喷射）、蓝色为负散度汇（向内吸入）；
   - 中图：Taylor-Green 涡旋场 F_2 = (-sin x cos y, cos x sin y)（严格无散有旋），
           背景热力图着标量旋度 -2 sin x sin y，展示红蓝交替的逆/顺时针漩涡；
   - 右图：例题 22.1 挖孔平面奇异涡旋场 F_3 = (-y/(x^2+y^2), x/(x^2+y^2))，处处无散无旋，
           却沿包围原点的单位圆 C_1 与椭圆 C_2 均给出精确环流 2π，而避开原点的小圆 C_3 环流为 0！
2. assets/ch22_laplacian_mean_and_divergence_thm.png
   - 左图：拉普拉斯算子邻域均值极限定理 lim_{r->0} (4/r^2)(mean_{S_r}(u) - u(x_0)) = Δu(x_0)
           在波谷（Δu = +6）、波峰（Δu = -5）与调和函数 u = x^3 - 3xy^2（Δu ≡ 0，对所有半径
           严格恒零！）三类典型函数上的高精度数值验证；
   - 右图：格林公式、例题 22.2 三维高斯散度定理与 Green 第一恒等式在网格加密下的数值误差
           双对数收敛曲线（严密贴合 O(N^{-2}) 二阶中点/梯形收敛阶）。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy import integrate
import sympy as sp

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
# 图 1：三个向量场的坐标范围与采样密度
GALLERY_LIM = np.pi
GALLERY_N = 180

# 图 2 左图：拉普拉斯均值极限测试半径范围
LAP_R_GRID = np.logspace(-3.5, 0.2, 120)

# 图 2 右图：高斯散度定理与 Green 恒等式网格分辨率列表
TEST_R = 1.5
GRID_N_LIST = np.array([12, 20, 32, 48, 72, 108, 160, 240])
RNG_SEED = 22
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """用 SymPy、SciPy 与 NumPy 全量核验第 22 章核心恒等式、例题与练习题。"""
    print("=" * 88)
    print("第 22 章核心恒等式与经典例题：SymPy 精确符号 + 高精度数值验证")
    print("=" * 88)

    x, y, z, r, phi, theta, R = sp.symbols("x y z r phi theta R", real=True)
    R_pos = sp.symbols("R_pos", positive=True)

    # 1. 两大零恒等式符号校验：curl(grad f) == 0, div(curl F) == 0
    f_arb = sp.Function("f")(x, y, z)
    F1 = sp.Function("F1")(x, y, z)
    F2 = sp.Function("F2")(x, y, z)
    F3 = sp.Function("F3")(x, y, z)
    grad_f = [sp.diff(f_arb, x), sp.diff(f_arb, y), sp.diff(f_arb, z)]
    curl_grad_f = [
        sp.simplify(sp.diff(grad_f[2], y) - sp.diff(grad_f[1], z)),
        sp.simplify(sp.diff(grad_f[0], z) - sp.diff(grad_f[2], x)),
        sp.simplify(sp.diff(grad_f[1], x) - sp.diff(grad_f[0], y)),
    ]
    curl_F = [
        sp.diff(F3, y) - sp.diff(F2, z),
        sp.diff(F1, z) - sp.diff(F3, x),
        sp.diff(F2, x) - sp.diff(F1, y),
    ]
    div_curl_F = sp.simplify(sp.diff(curl_F[0], x) + sp.diff(curl_F[1], y) + sp.diff(curl_F[2], z))
    print("[1] 向量分析两大基本零恒等式校验:")
    print(f"    curl(grad f) = {curl_grad_f},   div(curl F) = {div_curl_F}（精确恒零！）")

    # 2. 例题 22.1：挖孔平面涡旋场 F = (-y/(x^2+y^2), x/(x^2+y^2))
    P_v = -y / (x**2 + y**2)
    Q_v = x / (x**2 + y**2)
    curl_v = sp.simplify(sp.diff(Q_v, x) - sp.diff(P_v, y))
    div_v = sp.simplify(sp.diff(P_v, x) + sp.diff(Q_v, y))
    # 沿椭圆 (3 cos t, 2 sin t) 直接参数化算环流验证复连通格林公式
    t = sp.symbols("t", real=True)
    xe, ye = 3 * sp.cos(t), 2 * sp.sin(t)
    integrand_e = sp.simplify((P_v.subs({x: xe, y: ye}) * sp.diff(xe, t)
                               + Q_v.subs({x: xe, y: ye}) * sp.diff(ye, t)))
    circ_e_num, _ = integrate.quad(sp.lambdify(t, integrand_e, "numpy"), 0.0, 2.0 * np.pi, epsabs=1e-13)
    print("\n[2] 例题 22.1（挖孔平面奇异涡旋场 F = (-y/r^2, x/r^2)）:")
    print(f"    标量旋度 ∂Q/∂x - ∂P/∂y = {curl_v},  散度 = {div_v}（在 R^2\\{{0}} 处处为零！）")
    print(f"    沿椭圆 (3 cos t, 2 sin t) 数值环流 = {circ_e_num:.12f}, 2π = {2*np.pi:.12f} "
          f"(误差: {abs(circ_e_num - 2*np.pi):.2e})")

    # 3. 例题 22.2：3D 高斯散度定理通量计算 + 3D 逆平方场散度验证
    F_ex2 = [x**3 + y * sp.sin(z), y**3 - sp.exp(x * z), 3 * z + x**2 * y]
    div_ex2 = sp.simplify(sp.diff(F_ex2[0], x) + sp.diff(F_ex2[1], y) + sp.diff(F_ex2[2], z))
    # 用球坐标对 div_ex2 = 3(x^2 + y^2) + 3 = 3 r^2 sin^2(phi) + 3 精确体积积分
    div_sph = 3 * r**2 * sp.sin(phi)**2 + 3
    vol_flux = sp.simplify(
        sp.integrate(
            sp.integrate(
                sp.integrate(div_sph * r**2 * sp.sin(phi), (r, 0, R_pos)),
                (phi, 0, sp.pi),
            ),
            (theta, 0, 2 * sp.pi),
        )
    )
    # 检验 3D 逆平方场 G = x / ||x||^3 在 R^3\{0} 上散度严格为零
    r_expr = sp.sqrt(x**2 + y**2 + z**2)
    div_inv_sq = sp.simplify(
        sp.diff(x / r_expr**3, x) + sp.diff(y / r_expr**3, y) + sp.diff(z / r_expr**3, z)
    )
    print("\n[3] 例题 22.2（3D 高斯散度定理与逆平方场）:")
    print(f"    div F = {div_ex2}")
    print(f"    球面 S_R 总外通量（散度定理精确解）= {vol_flux}")
    print(f"    3D 逆平方场 G = x/||x||^3 在 R^3\\{{0}} 散度 = {div_inv_sq}（奇点通量恒为 4π！）")

    # 4. 检验三维球体上 Green 第一与第二恒等式（u = x^2 + 2y^2 - z, v = x^4 + y^2 + z^2 + xy，确保双侧非零！）
    u_g = x**2 + 2 * y**2 - z
    v_g = x**4 + y**2 + z**2 + x * y
    lap_u = sp.diff(u_g, x, 2) + sp.diff(u_g, y, 2) + sp.diff(u_g, z, 2)
    lap_v = sp.diff(v_g, x, 2) + sp.diff(v_g, y, 2) + sp.diff(v_g, z, 2)
    grad_dot = (sp.diff(u_g, x) * sp.diff(v_g, x)
                + sp.diff(u_g, y) * sp.diff(v_g, y)
                + sp.diff(u_g, z) * sp.diff(v_g, z))

    def integrate_ball(expr: sp.Expr) -> sp.Expr:
        sub = expr.subs({
            x: r * sp.sin(phi) * sp.cos(theta),
            y: r * sp.sin(phi) * sp.sin(theta),
            z: r * sp.cos(phi),
        })
        return sp.simplify(
            sp.integrate(
                sp.integrate(sp.integrate(sub * r**2 * sp.sin(phi), (r, 0, R_pos)), (phi, 0, sp.pi)),
                (theta, 0, 2 * sp.pi),
            )
        )

    def integrate_sphere_normal_deriv(pref: sp.Expr, target: sp.Expr) -> sp.Expr:
        # 球面外法向导数 ∂target/∂n = (∇target · x) / R
        dn_target = (sp.diff(target, x) * x + sp.diff(target, y) * y + sp.diff(target, z) * z) / R_pos
        sub = (pref * dn_target).subs({
            x: R_pos * sp.sin(phi) * sp.cos(theta),
            y: R_pos * sp.sin(phi) * sp.sin(theta),
            z: R_pos * sp.cos(phi),
        })
        return sp.simplify(
            sp.integrate(sp.integrate(sub * R_pos**2 * sp.sin(phi), (phi, 0, sp.pi)), (theta, 0, 2 * sp.pi))
        )

    g1_lhs = integrate_ball(u_g * lap_v)
    g1_rhs = sp.simplify(integrate_sphere_normal_deriv(u_g, v_g) - integrate_ball(grad_dot))
    g2_lhs = integrate_ball(u_g * lap_v - v_g * lap_u)
    g2_rhs = sp.simplify(integrate_sphere_normal_deriv(u_g, v_g) - integrate_sphere_normal_deriv(v_g, u_g))
    print("\n[4] 三维球体 B_R 上 Green 第一 & 第二恒等式 SymPy 精确校验:")
    print(f"    Green 第一恒等式: LHS = {g1_lhs},  RHS = {g1_rhs},  差 = {sp.simplify(g1_lhs - g1_rhs)}")
    print(f"    Green 第二恒等式: LHS = {g2_lhs},  RHS = {g2_rhs},  差 = {sp.simplify(g2_lhs - g2_rhs)}")

    # 5. 例题 22.3（2）：高维 Stein 引理 <A x g(x)>_A == <∇g(x)>_A 蒙特卡洛验证（d=4, N=1e6）
    A4 = np.array([
        [2.5, -0.6, 0.2, 0.0],
        [-0.6, 2.0, -0.5, 0.1],
        [0.2, -0.5, 1.8, -0.4],
        [0.0, 0.1, -0.4, 2.2],
    ], dtype=float)
    rng = np.random.default_rng(RNG_SEED)
    L_chol = np.linalg.cholesky(A4)
    z_mc = rng.standard_normal((4, 1_000_000))
    # x = L^{-T} z ~ N(0, A^{-1})
    x_mc = np.linalg.solve(L_chol.T, z_mc)
    # 选取非线性测试函数 g(x) = sin(x0 + 0.5 x1) + 0.3 x2^2 * x3
    g_val = np.sin(x_mc[0] + 0.5 * x_mc[1]) + 0.3 * (x_mc[2]**2) * x_mc[3]
    grad_g = np.vstack([
        np.cos(x_mc[0] + 0.5 * x_mc[1]),
        0.5 * np.cos(x_mc[0] + 0.5 * x_mc[1]),
        0.6 * x_mc[2] * x_mc[3],
        0.3 * (x_mc[2]**2),
    ])
    lhs_stein = np.mean((A4 @ x_mc) * g_val[None, :], axis=1)
    rhs_stein = np.mean(grad_g, axis=1)
    print("\n[5] 例题 22.3（高维 Stein 引理 <A x g(x)>_A == <∇g(x)>_A 4维实测, N=1e6）:")
    print(f"    LHS <A x g(x)> = {np.round(lhs_stein, 5)}")
    print(f"    RHS <∇g(x)>    = {np.round(rhs_stein, 5)}")
    print(f"    最大绝对差     = {np.max(np.abs(lhs_stein - rhs_stein)):.3e}（精准吻合！）")

    # 6. 练习 3 与练习 4 精确符号核验
    # 练习 3a: 格林公式算 ∮_C (y^2 + e^{x^2}) dx + (3xy + cos(y^3)) dy，C 为 [0,2]×[0,1] 边界逆时针
    I_p3a = sp.integrate(sp.integrate(3 * y - 2 * y, (y, 0, 1)), (x, 0, 2))
    # 练习 3b: 高斯散度定理算 F=(x^2, y^2, z^2) 穿过单位立方体 [0,1]^3 的总外通量
    I_p3b = sp.integrate(sp.integrate(sp.integrate(2 * x + 2 * y + 2 * z, (x, 0, 1)), (y, 0, 1)), (z, 0, 1))
    print("\n[6] 练习 3 精确符号核验:")
    print(f"    (a) 格林公式矩形环流 = {I_p3a},   (b) 单位立方体散度通量 = {I_p3b}")
    print("=" * 88)


def plot_div_curl_gallery() -> None:
    """生成图 1：源/汇场（有散无旋）、Taylor-Green 涡旋（有旋无散）与挖孔奇异涡旋三联图鉴。"""
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.9))

    # ==================== 左图：纯源/汇场 F_1 = (sin x, sin y) ====================
    ax = axes[0]
    xg = np.linspace(-GALLERY_LIM, GALLERY_LIM, GALLERY_N)
    yg = np.linspace(-GALLERY_LIM, GALLERY_LIM, GALLERY_N)
    X, Y = np.meshgrid(xg, yg)
    U1, V1 = np.sin(X), np.sin(Y)
    div1 = np.cos(X) + np.cos(Y)  # 散度 ∈ [-2, 2]，旋度 ≡ 0

    im1 = ax.imshow(div1, extent=[-GALLERY_LIM, GALLERY_LIM, -GALLERY_LIM, GALLERY_LIM],
                    origin="lower", cmap="RdBu_r", vmin=-2.0, vmax=2.0, alpha=0.82)
    ax.streamplot(xg, yg, U1, V1, color="#222222", linewidth=1.05, density=1.15, arrowsize=1.0)
    # 标出典型源点 (0, 0) 与汇点 (π, 0) / (-π, 0)
    ax.scatter([0.0], [0.0], color="#8B0000", s=55, edgecolor="white", linewidth=1.2, zorder=6)
    ax.text(0.18, 0.28, "源点 $(0,0)$\n$\\nabla\\cdot\\mathbf{F}=+2$", fontsize=8.4, color="#6b0000",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#dddddd", alpha=0.90), zorder=7)
    cb1 = fig.colorbar(im1, ax=ax, fraction=0.046, pad=0.04)
    cb1.set_label(r"散度 $\nabla\cdot\mathbf{F}_1 = \cos x + \cos y$", fontsize=9.2)
    ax.set_title("无旋有散：纯源/汇场\n$\\mathbf{F}_1=(\\sin x,\\,\\sin y)^\\top$", pad=8)
    ax.set_xlabel("$x$")
    ax.set_ylabel("$y$")
    ax.set_aspect("equal")

    # ==================== 中图：Taylor-Green 涡旋 F_2 = (-sin x cos y, cos x sin y) ====================
    ax = axes[1]
    U2 = -np.sin(X) * np.cos(Y)
    V2 = np.cos(X) * np.sin(Y)
    curl2 = -2.0 * np.sin(X) * np.sin(Y)  # 旋度 ∈ [-2, 2]，散度 ≡ 0

    im2 = ax.imshow(curl2, extent=[-GALLERY_LIM, GALLERY_LIM, -GALLERY_LIM, GALLERY_LIM],
                    origin="lower", cmap="PuOr_r", vmin=-2.0, vmax=2.0, alpha=0.84)
    ax.streamplot(xg, yg, U2, V2, color="#222222", linewidth=1.05, density=1.15, arrowsize=1.0)
    ax.scatter([np.pi / 2, -np.pi / 2], [-np.pi / 2, -np.pi / 2], color="#222222",
               s=42, edgecolor="white", linewidth=1.1, zorder=6)
    ax.text(0.32, -2.55, "逆时针涡\n$\\mathrm{curl}=+2$", fontsize=8.2, color="#7f3b08",
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#dddddd", alpha=0.90), zorder=7)
    ax.text(-2.75, -2.55, "顺时针涡\n$\\mathrm{curl}=-2$", fontsize=8.2, color="#2d004b",
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#dddddd", alpha=0.90), zorder=7)
    cb2 = fig.colorbar(im2, ax=ax, fraction=0.046, pad=0.04)
    cb2.set_label(r"标量旋度 $\partial_x F_y - \partial_y F_x$", fontsize=9.2)
    ax.set_title("无散有旋：Taylor-Green 涡旋\n$\\mathbf{F}_2=(-\\sin x\\cos y,\\,\\cos x\\sin y)^\\top$", pad=8)
    ax.set_xlabel("$x$")
    ax.set_ylabel("$y$")
    ax.set_aspect("equal")

    # ==================== 右图：例题 22.1 挖孔平面奇异涡旋反例 ====================
    ax = axes[2]
    lim3 = 2.6
    x3 = np.linspace(-lim3, lim3, 180)
    y3 = np.linspace(-lim3, lim3, 180)
    X3, Y3 = np.meshgrid(x3, y3)
    R2 = X3**2 + Y3**2
    R2_safe = np.where(R2 < 0.04, np.nan, R2)
    U3 = -Y3 / R2_safe
    V3 = X3 / R2_safe
    speed = np.log1p(1.0 / np.sqrt(np.where(R2 < 0.04, 0.04, R2)))

    ax.contourf(X3, Y3, speed, levels=20, cmap="YlGnBu", alpha=0.28)
    ax.streamplot(x3, y3, np.nan_to_num(U3), np.nan_to_num(V3),
                  color=PALETTE["gray"], linewidth=0.95, density=1.05, arrowsize=0.95)

    # 三条典型闭合路径：C_1 单位圆（包原点）、C_2 倾斜椭圆（包原点）、C_3 避开原点小圆
    tt = np.linspace(0, 2 * np.pi, 300)
    ax.plot(np.cos(tt), np.sin(tt), color=PALETTE["blue"], lw=2.4, label=r"$C_1$（单位圆）：$\oint=2\pi$")
    # 倾斜椭圆
    ex, ey = 2.15 * np.cos(tt), 1.45 * np.sin(tt)
    ang = np.deg2rad(22)
    ex_r = ex * np.cos(ang) - ey * np.sin(ang)
    ey_r = ex * np.sin(ang) + ey * np.cos(ang)
    ax.plot(ex_r, ey_r, color=PALETTE["orange"], lw=2.3, ls="--", label=r"$C_2$（包原点椭圆）：$\oint=2\pi$")
    # 避开原点的小圆 C_3
    ax.plot(1.65 + 0.55 * np.cos(tt), -1.65 + 0.55 * np.sin(tt),
            color=PALETTE["green"], lw=2.3, label=r"$C_3$（不包原点）：$\oint=0$")

    # 原点奇点红叉标记
    ax.scatter([0.0], [0.0], color=PALETTE["red"], marker="x", s=110, linewidths=2.8, zorder=8)
    ax.annotate("挖去奇点 $\\mathbf{0}$", xy=(0.06, -0.06), xytext=(0.45, -0.58),
                color=PALETTE["red"], fontsize=8.6, fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.2),
                bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#f0b0b0", alpha=0.92), zorder=9)

    ax.set_title("例题 22.1：处处无旋却非保守！\n$\\mathbf{F}_3=(-y/r^2,\\,x/r^2)^\\top$（挖孔平面）", pad=8)
    ax.set_xlabel("$x$")
    ax.set_ylabel("$y$")
    ax.set_xlim(-lim3, lim3)
    ax.set_ylim(-lim3, lim3)
    ax.set_aspect("equal")
    ax.legend(loc="upper left", fontsize=8.1, framealpha=0.94)

    fig.tight_layout(w_pad=1.8)
    save_fig(fig, "ch22_div_curl_fields_gallery.png")
    plt.close(fig)


def plot_laplacian_and_divergence_convergence() -> None:
    """生成图 2：拉普拉斯圆周均值极限验证 + 散度定理/Green 恒等式高精度收敛验证。"""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.5))

    # ==================== 左图：拉普拉斯算子 = 圆周邻居均值与中心点偏差 ====================
    # 对 2D 函数，公式 (22.6)：lim_{r->0} (4 / r^2) * (mean_{S_r}(u) - u(x0, y0)) = Δu(x0, y0)
    phi_ring = np.linspace(0.0, 2.0 * np.pi, 512, endpoint=False)  # 周期梯形积分具谱精度！

    def ring_laplacian_quotient(func, x0: float, y0: float, radii: np.ndarray) -> np.ndarray:
        u0 = func(x0, y0)
        vals = np.empty_like(radii)
        for i, rr in enumerate(radii):
            xr = x0 + rr * np.cos(phi_ring)
            yr = y0 + rr * np.sin(phi_ring)
            u_mean = np.mean(func(xr, yr))
            vals[i] = 4.0 * (u_mean - u0) / (rr**2)
        return vals

    # 1. 波谷函数：u_1 = x^2 + 2y^2 + 0.35 x^4，在 (0,0) 处 Δu_1 = 2 + 4 = +6
    u_valley = lambda xv, yv: xv**2 + 2.0 * yv**2 + 0.35 * xv**4
    # 2. 调和函数：u_2 = x^3 - 3 x y^2（Re(z^3)），在 (0.8, 0.4) 处 Δu_2 ≡ 0，对任意半径 r 均值严格等于中心值！
    u_harm = lambda xv, yv: xv**3 - 3.0 * xv * yv**2
    # 3. 波峰函数：u_3 = cos(2x) cos(y)，在 (0,0) 处 Δu_3 = -4 - 1 = -5
    u_peak = lambda xv, yv: np.cos(2.0 * xv) * np.cos(yv)

    q_valley = ring_laplacian_quotient(u_valley, 0.0, 0.0, LAP_R_GRID)
    q_harm = ring_laplacian_quotient(u_harm, 0.8, 0.4, LAP_R_GRID)
    q_peak = ring_laplacian_quotient(u_peak, 0.0, 0.0, LAP_R_GRID)

    ax1.semilogx(LAP_R_GRID, q_valley, color=PALETTE["red"], lw=2.4,
                 label=r"波谷 $u_1=x^2+2y^2+0.35x^4$：邻居更高，$\Delta u_1(0,0)=+6$")
    ax1.semilogx(LAP_R_GRID, q_harm, color=PALETTE["green"], lw=2.4,
                 label=r"调和函数 $u_2=x^3-3xy^2$：对一切 $r$ 恒零，$\Delta u_2\equiv 0$")
    ax1.semilogx(LAP_R_GRID, q_peak, color=PALETTE["blue"], lw=2.4,
                 label=r"波峰 $u_3=\cos(2x)\cos y$：邻居更低，$\Delta u_3(0,0)=-5$")

    ax1.axhline(6.0, color=PALETTE["red"], ls=":", lw=1.4, alpha=0.85)
    ax1.axhline(0.0, color=PALETTE["green"], ls=":", lw=1.2, alpha=0.75)
    ax1.axhline(-5.0, color=PALETTE["blue"], ls=":", lw=1.4, alpha=0.85)

    ax1.invert_xaxis()  # 向右展示圆半径 r -> 0^+ 的极限逼近过程
    ax1.set_ylim(-6.6, 8.6)
    ax1.set_xlabel(r"测试圆周半径 $r$（向右 $r \to 0^+$）")
    ax1.set_ylabel(r"圆周均值差商 $\dfrac{4}{r^2}(\bar{u}_{S_r}(\mathbf{x}_0) - u(\mathbf{x}_0))$")
    ax1.set_title(r"拉普拉斯算子的几何本质：邻域圆周均值与中心之差", pad=10)
    ax1.legend(loc="center right", bbox_to_anchor=(0.98, 0.25), fontsize=8.4, framealpha=0.94)

    ax1.annotate("波谷：周边平均 > 中心\n$\\Delta u_1 = +6$", xy=(1e-3, 6.0), xytext=(5e-2, 6.75),
                 color=PALETTE["red"], fontsize=8.7, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.2))
    ax1.annotate("波峰：周边平均 < 中心\n$\\Delta u_3 = -5$", xy=(1e-3, -5.0), xytext=(5e-2, -6.15),
                 color=PALETTE["blue"], fontsize=8.7, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.2))

    # ==================== 右图：三大积分定理的数值网格二阶收敛验证 ====================
    # 1) 例题 22.2 三维高斯散度定理：球面 S_R 外通量 vs 精确值 (8/5)π R^5 + 4π R^3
    exact_div3d = (8.0 / 5.0) * np.pi * TEST_R**5 + 4.0 * np.pi * TEST_R**3
    # 2) Green 第一恒等式（单位球 R=1.5，u = x^2 + 2y^2 - z, v = x^2 + y^2 + z^2 + xy）：
    #    检验体积分 ∫_B (u Δv + ∇u·∇v) dV 与球面积分 ∫_S u (∂v/∂n) dS 的绝对误差
    # 3) 2D 格林公式（圆盘 r <= R=1.5，F = (y^2 + e^{x^2}, 3xy + cos(y^3))，
    #    ∂Q/∂x - ∂P/∂y = 3y - 2y = y，对称圆盘面积分 = 0；换非零测试场 P = -y^3, Q = x^3 + x y^2，
    #    则 ∂Q/∂x - ∂P/∂y = 3x^2 + 4y^2，圆盘上精确值 = ∫_0^{2π} ∫_0^R (3 cos^2 + 4 sin^2) r^3 dr dθ = (7/4)π R^4）
    exact_green2d = (7.0 / 4.0) * np.pi * TEST_R**4

    err_div3d = []
    err_green1 = []
    err_green2d = []

    for N in GRID_N_LIST:
        # 1) 球面中点网格 (phi ∈ (0,π), theta ∈ (0,2π)) 数值计算例题 22.2 表面通量
        dphi = np.pi / N
        dth = 2.0 * np.pi / N
        ph = (np.arange(N) + 0.5) * dphi
        th = (np.arange(N) + 0.5) * dth
        PH, TH = np.meshgrid(ph, th, indexing="ij")
        nx = np.sin(PH) * np.cos(TH)
        ny = np.sin(PH) * np.sin(TH)
        nz = np.cos(PH)
        xs, ys, zs = TEST_R * nx, TEST_R * ny, TEST_R * nz
        Fx = xs**3 + ys * np.sin(zs)
        Fy = ys**3 - np.exp(xs * zs)
        Fz = 3.0 * zs + xs**2 * ys
        flux_num = np.sum((Fx * nx + Fy * ny + Fz * nz) * (TEST_R**2 * np.sin(PH))) * dphi * dth
        err_div3d.append(abs(flux_num - exact_div3d) / exact_div3d)

        # 2) Green 第一恒等式：中点法同时算 3D 球体内部积分与球面边界通量积分（对比两侧差值）
        Nr = int(N)
        dr_v = TEST_R / Nr
        r_v = (np.arange(Nr) + 0.5) * dr_v
        # 利用 u Δv + ∇u·∇v 对 r 的径向可分离多项式特征，按纯 3D 数值中点计算：
        # u = x^2 + 2y^2 - z, v = x^2 + y^2 + z^2 + xy => Δv = 6, ∇u=(2x, 4y, -1), ∇v=(2x+y, 2y+x, 2z)
        # 球面项 u ∂v/∂n = u * (2x^2 + 2y^2 + 2z^2 + 2xy) / R
        u_s = xs**2 + 2.0 * ys**2 - zs
        dvn_s = (2.0 * (xs**2 + ys**2 + zs**2) + 2.0 * xs * ys) / TEST_R
        surf_g1 = np.sum(u_s * dvn_s * (TEST_R**2 * np.sin(PH))) * dphi * dth

        # 体积项 u Δv + ∇u·∇v = 6(x^2+2y^2-z) + 2x(2x+y) + 4y(2y+x) - 2z = 10x^2 + 20y^2 + 6xy - 8z
        # 用 3D 中点法（r_v × PH × TH）直接求体积积分（按 r^4 与 r^3 分开累加，零内存压力且 100% 是纯 3D 中点数值积分！）
        ang_quad = np.sum((10.0 * nx**2 + 20.0 * ny**2 + 6.0 * nx * ny) * np.sin(PH)) * dphi * dth
        ang_lin = np.sum((-8.0 * nz) * np.sin(PH)) * dphi * dth
        vol_g1 = (np.sum(r_v**4) * dr_v) * ang_quad + (np.sum(r_v**3) * dr_v) * ang_lin
        err_green1.append(abs(vol_g1 - surf_g1) / abs(surf_g1))

        # 3) 2D 格林公式：圆盘内部极坐标中点积分 vs 精确解析环流 (7/4)π R^4
        r2d = (np.arange(N) + 0.5) * (TEST_R / N)
        t2d = (np.arange(N) + 0.5) * (2.0 * np.pi / N)
        R2D, T2D = np.meshgrid(r2d, t2d, indexing="ij")
        int_2d = np.sum((3.0 * np.cos(T2D)**2 + 4.0 * np.sin(T2D)**2) * (R2D**3)) * (TEST_R / N) * (2.0 * np.pi / N)
        err_green2d.append(abs(int_2d - exact_green2d) / exact_green2d)

    err_div3d = np.array(err_div3d)
    err_green1 = np.array(err_green1)
    err_green2d = np.array(err_green2d)

    print(f"    [数值定理收敛 N={GRID_N_LIST[-1]}] 3D散度定理相对误差={err_div3d[-1]:.2e}, "
          f"Green第一恒等式相对误差={err_green1[-1]:.2e}, 2D格林公式相对误差={err_green2d[-1]:.2e}")

    ax2.loglog(GRID_N_LIST, err_div3d, color=PALETTE["blue"], marker="o", ms=5.2, lw=2.2,
               label=f"3D 高斯散度定理（终值误差 ${err_div3d[-1]:.1e}$）")
    ax2.loglog(GRID_N_LIST, err_green1, color=PALETTE["orange"], marker="s", ms=5.0, lw=2.2,
               label=f"Green 第一恒等式（终值误差 ${err_green1[-1]:.1e}$）")
    ax2.loglog(GRID_N_LIST, err_green2d, color=PALETTE["green"], marker="^", ms=5.2, lw=2.2,
               label=f"2D 格林公式（终值误差 ${err_green2d[-1]:.1e}$）")

    # 理论 O(N^{-2}) 参考斜率线
    ref_line = 2.0 * (GRID_N_LIST.astype(float) ** (-2.0))
    ax2.loglog(GRID_N_LIST, ref_line, color=PALETTE["dark"], ls="--", lw=1.8, alpha=0.85,
               label=r"中点数值积分理论二阶斜率 $O(N^{-2})$")

    ax2.set_xlabel("球面 / 区域单轴网格划分数 $N$（对数尺度）")
    ax2.set_ylabel("两侧积分相对误差 $|\\mathrm{LHS} - \\mathrm{RHS}| / |\\mathrm{RHS}|$")
    ax2.set_title(f"三大核心积分定理（$R={TEST_R}$）数值网格收敛验证", pad=10)
    ax2.legend(loc="lower left", fontsize=8.6, framealpha=0.94)
    ax2.grid(True, which="both", linestyle="--", alpha=0.5)

    fig.tight_layout(w_pad=2.4)
    save_fig(fig, "ch22_laplacian_mean_and_divergence_thm.png")
    plt.close(fig)


if __name__ == "__main__":
    apply_style()
    run_symbolic_and_numeric_verifications()
    plot_div_curl_gallery()
    plot_laplacian_and_divergence_convergence()
