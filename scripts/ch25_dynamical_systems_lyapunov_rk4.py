"""
第 25 章配套脚本：二维线性动力系统 6 大典型相图全景、矩阵指数与 Lyapunov 方程符号/数值校验、
显式 Euler / RK2 中点 / 经典 RK4 / 隐式 Euler 的全局收敛阶实测，以及
刚性方程（Stiff ODE）数值爆炸对比与复平面绝对稳定性区域 |R(z)| <= 1 可视化。

生成图像：
1. assets/ch25_2d_linear_phase_portraits.png
   - 2×3 网格完整呈现二维线性系统 x' = A x 的 6 大典型相图：
     (1) 稳定节点 (Sink)      (2) 不稳定节点 (Source)    (3) 鞍点 (Saddle)
     (4) 稳定焦点 (Spiral-)   (5) 不稳定焦点 (Spiral+)   (6) 中心 (Center)
     清晰标注迹 τ、行列式 Δ、特征值及实特征不变直线。
2. assets/ch25_stiff_solvers_and_stability.png
   - 左图：例题 25.3 刚性方程 y' = -50(y - cos t), y(0) = 0 在步长 h = 0.06（z = hλ = -3.0）下的
           精确解析解 vs 显式 Euler（剧烈爆炸） vs 经典 RK4（越过 2.785 阈值同样发散） vs 隐式 Euler（稳健贴合）；
   - 右图：复平面 z = hλ 上的绝对稳定性区域 |R(z)| <= 1 对比（显式 Euler 圆盘、RK2、RK4、
           以及覆盖整个左半平面的 A-稳定隐式 Euler），精准锚定 z = -3.0 落在显式法之外、隐式法之内！
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy import linalg
import sympy as sp

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
# 图 1：6 大相图绘图范围
PHASE_LIM = 2.5

# 图 2 左图：例题 25.3 刚性方程 y' = -LAMBDA_STIFF * (y - cos t)
LAMBDA_STIFF = 50.0
STIFF_H = 0.06        # z = -50 * 0.06 = -3.0，刚好越过 RK4 稳定极限 -2.7853！
STIFF_T_MAX = 1.2
# ==============================================================================


def solve_explicit_euler(f, y0: float, t_grid: np.ndarray) -> np.ndarray:
    y = np.empty_like(t_grid, dtype=float)
    y[0] = y0
    for n in range(len(t_grid) - 1):
        h = t_grid[n + 1] - t_grid[n]
        y[n + 1] = y[n] + h * f(t_grid[n], y[n])
    return y


def solve_rk2_midpoint(f, y0: float, t_grid: np.ndarray) -> np.ndarray:
    y = np.empty_like(t_grid, dtype=float)
    y[0] = y0
    for n in range(len(t_grid) - 1):
        h = t_grid[n + 1] - t_grid[n]
        k1 = f(t_grid[n], y[n])
        k2 = f(t_grid[n] + 0.5 * h, y[n] + 0.5 * h * k1)
        y[n + 1] = y[n] + h * k2
    return y


def solve_rk4(f, y0: float, t_grid: np.ndarray) -> np.ndarray:
    y = np.empty_like(t_grid, dtype=float)
    y[0] = y0
    for n in range(len(t_grid) - 1):
        h = t_grid[n + 1] - t_grid[n]
        t_n, y_n = t_grid[n], y[n]
        k1 = f(t_n, y_n)
        k2 = f(t_n + 0.5 * h, y_n + 0.5 * h * k1)
        k3 = f(t_n + 0.5 * h, y_n + 0.5 * h * k2)
        k4 = f(t_n + h, y_n + h * k3)
        y[n + 1] = y_n + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return y


def run_symbolic_and_numeric_verifications() -> None:
    """用 SymPy、SciPy 与 NumPy 全面校验例题 25.1–25.3、Lyapunov 方程与求解器收敛阶。"""
    print("=" * 88)
    print("第 25 章动力系统、Lyapunov 稳定性与数值求解器：SymPy + 数值精度全量校验")
    print("=" * 88)

    t = sp.symbols("t", real=True)

    # 1. 例题 25.1：旋转衰减系统与鞍点系统的矩阵指数精确符号核验
    A_rot = sp.Matrix([[-1, -2], [2, -1]])
    exp_rot = sp.simplify(sp.exp(t * A_rot))
    expected_rot = sp.exp(-t) * sp.Matrix([[sp.cos(2 * t), -sp.sin(2 * t)], [sp.sin(2 * t), sp.cos(2 * t)]])
    A_sad = sp.Matrix([[1, 2], [2, 1]])
    exp_sad = sp.simplify(sp.exp(t * A_sad))
    expected_sad = sp.Rational(1, 2) * sp.Matrix([
        [sp.exp(3 * t) + sp.exp(-t), sp.exp(3 * t) - sp.exp(-t)],
        [sp.exp(3 * t) - sp.exp(-t), sp.exp(3 * t) + sp.exp(-t)],
    ])
    print("[1] 例题 25.1（二维线性系统矩阵指数闭式校验）:")
    print(f"    旋转衰减阵 exp(t A_rot) 手推差 = {sp.simplify(exp_rot - expected_rot).tolist()}")
    print(f"    对称鞍点阵 exp(t A_sad) 手推差 = {sp.simplify(exp_sad - expected_sad).tolist()}")

    # 2. 连续时间 Lyapunov 方程 A^T P + P A = -Q（验证 A Hurwitz => 唯一正定解 P = ∫_0^∞ e^{t A^T} Q e^{t A} dt）
    A_hur = np.array([[-1.5, 2.0, -0.5], [-1.0, -0.8, 1.2], [0.3, -0.4, -2.0]], dtype=float)
    Q_spd = np.eye(3)
    P_lyap = linalg.solve_continuous_lyapunov(A_hur.T, -Q_spd)
    res_lyap = np.max(np.abs(A_hur.T @ P_lyap + P_lyap @ A_hur + Q_spd))
    eigs_A = np.linalg.eigvals(A_hur)
    eigs_P = np.linalg.eigvalsh(P_lyap)
    print("\n[2] 连续时间 Lyapunov 矩阵方程 A^T P + P A = -I 校验:")
    print(f"    Re(eig(A)) 最大值 = {np.max(eigs_A.real):.4f} < 0 (Hurwitz!)")
    print(f"    P 特征值范围 = [{eigs_P.min():.4f}, {eigs_P.max():.4f}] (> 0 正定!), 方程残差 = {res_lyap:.2e}")

    # 3. 例题 25.3：刚性测试方程 y' = -50(y - cos t), y(0) = 0 解析解与 RK4 稳定极限精准校验
    lam = sp.Integer(50)
    y_stiff_sym = (lam**2 * sp.cos(t) + lam * sp.sin(t) - lam**2 * sp.exp(-lam * t)) / (lam**2 + 1)
    res_stiff = sp.simplify(sp.diff(y_stiff_sym, t) + lam * (y_stiff_sym - sp.cos(t)))
    # 精确求 RK4 在负实轴上的绝对稳定边界：1 + z + z^2/2 + z^3/6 + z^4/24 = 1 (z < 0)
    z_roots = np.roots([1.0 / 24.0, 1.0 / 6.0, 0.5, 1.0, 0.0])  # R(z) - 1 = 0
    z_rk4_real = min(r.real for r in z_roots if abs(r.imag) < 1e-10 and r.real < -1e-6)
    print("\n[3] 例题 25.3（刚性方程解析解与 RK4 负实轴稳定边界校验）:")
    print(f"    y' = -50(y - cos t) 解析解残差 = {res_stiff}, y(0) = {y_stiff_sym.subs(t, 0)}")
    print(f"    RK4 负实轴稳定临界点 z_crit = {z_rk4_real:.6f} => h_max = {-z_rk4_real / 50.0:.6f}")

    # 4. 非刚性基准方程 y' = -2 y + sin(3t), y(0) = 1 上实测显式 Euler / RK2 / RK4 的真实全局收敛阶！
    f_nonstiff = lambda tv, yv: -2.0 * yv + np.sin(3.0 * tv)
    # 精确解：y(t) = (2/13) sin(3t) - (3/13) cos(3t) + (16/13) e^{-2t}
    y_exact_ns = lambda tv: (2.0 * np.sin(3.0 * tv) - 3.0 * np.cos(3.0 * tv) + 16.0 * np.exp(-2.0 * tv)) / 13.0
    T_end = 2.0
    hs = np.array([0.1, 0.05, 0.025, 0.0125])
    e_eu, e_rk2, e_rk4 = [], [], []
    for h in hs:
        tg = np.linspace(0.0, T_end, int(round(T_end / h)) + 1)
        exact_end = y_exact_ns(T_end)
        e_eu.append(abs(solve_explicit_euler(f_nonstiff, 1.0, tg)[-1] - exact_end))
        e_rk2.append(abs(solve_rk2_midpoint(f_nonstiff, 1.0, tg)[-1] - exact_end))
        e_rk4.append(abs(solve_rk4(f_nonstiff, 1.0, tg)[-1] - exact_end))
    p_eu = np.log2(e_eu[-2] / e_eu[-1])
    p_rk2 = np.log2(e_rk2[-2] / e_rk2[-1])
    p_rk4 = np.log2(e_rk4[-2] / e_rk4[-1])
    print("\n[4] 非刚性方程 y' = -2y + sin(3t)（T=2）全局误差收敛阶实测:")
    print(f"    显式 Euler (h=0.0125 误差={e_eu[-1]:.2e}): 实测阶 p = {p_eu:.3f}（理论 1.0）")
    print(f"    中点 RK2   (h=0.0125 误差={e_rk2[-1]:.2e}): 实测阶 p = {p_rk2:.3f}（理论 2.0）")
    print(f"    经典 RK4   (h=0.0125 误差={e_rk4[-1]:.2e}): 实测阶 p = {p_rk4:.3f}（理论 4.0）")
    print("=" * 88)


def plot_6_linear_phase_portraits() -> None:
    """生成图 1：2×3 二维线性动力系统 6 大经典相图全景。"""
    cases = [
        ("1. 稳定节点 (Sink)",
         np.array([[-2.2, 0.8], [0.8, -2.2]]),
         r"$\lambda_1=-3.0,\;\lambda_2=-1.4$ ($\tau<0,\,\Delta>0$)",
         "sink"),
        ("2. 不稳定节点 (Source)",
         np.array([[2.0, 0.7], [0.7, 2.0]]),
         r"$\lambda_1=1.3,\;\lambda_2=2.7$ ($\tau>0,\,\Delta>0$)",
         "source"),
        ("3. 鞍点 (Saddle)",
         np.array([[1.0, 2.0], [2.0, 1.0]]),
         r"$\lambda_1=-1,\;\lambda_2=+3$ ($\Delta=-3<0$)",
         "saddle"),
        ("4. 稳定焦点 (Stable Spiral)",
         np.array([[-0.5, -2.0], [2.0, -0.5]]),
         r"$\lambda=-0.5\pm 2i$ ($\tau<0,\,\Delta>\tau^2/4$)",
         "spiral_s"),
        ("5. 不稳定焦点 (Unstable Spiral)",
         np.array([[0.45, -2.0], [2.0, 0.45]]),
         r"$\lambda=+0.45\pm 2i$ ($\tau>0,\,\Delta>\tau^2/4$)",
         "spiral_u"),
        ("6. 中心 (Center)",
         np.array([[0.0, -2.0], [1.2, 0.0]]),
         r"$\lambda=\pm i\sqrt{2.4}$ ($\tau=0,\,\Delta>0$)",
         "center"),
    ]

    fig, axes = plt.subplots(2, 3, figsize=(14.6, 9.0))
    xg = np.linspace(-PHASE_LIM, PHASE_LIM, 140)
    yg = np.linspace(-PHASE_LIM, PHASE_LIM, 140)
    X, Y = np.meshgrid(xg, yg)

    for ax, (title, A, subtitle, kind) in zip(axes.flat, cases):
        U = A[0, 0] * X + A[0, 1] * Y
        V = A[1, 0] * X + A[1, 1] * Y
        speed = np.hypot(U, V)

        ax.streamplot(xg, yg, U, V, color=speed, cmap="winter" if kind in ("sink", "spiral_s") else "viridis",
                      linewidth=1.25, density=1.15, arrowsize=1.05, zorder=2)

        # 对实特征值类型画出特征不变直线，凸显稳定/不稳定子空间！
        if kind in ("sink", "source", "saddle"):
            vals, vecs = np.linalg.eig(A)
            s_line = np.linspace(-PHASE_LIM, PHASE_LIM, 100)
            for lam_v, v_col in zip(vals.real, vecs.T.real):
                v_unit = v_col / np.linalg.norm(v_col)
                col_line = PALETTE["green"] if lam_v < 0 else PALETTE["red"]
                ls_line = "--" if kind != "saddle" else "-"
                ax.plot(s_line * v_unit[0], s_line * v_unit[1], color=col_line, ls=ls_line,
                        lw=2.1, alpha=0.88, zorder=4)

        # 平衡点着色：绿=渐近稳定，橙=Lyapunov稳定（中心），红=不稳定
        pt_col = PALETTE["green"] if kind in ("sink", "spiral_s") else (
            PALETTE["orange"] if kind == "center" else PALETTE["red"]
        )
        ax.scatter([0.0], [0.0], color=pt_col, s=75, edgecolor="white", linewidth=1.5, zorder=6)

        ax.set_xlim(-PHASE_LIM, PHASE_LIM)
        ax.set_ylim(-PHASE_LIM, PHASE_LIM)
        ax.set_aspect("equal")
        ax.set_title(f"{title}\n{subtitle}", fontsize=10.8, pad=7)
        ax.set_xlabel("$x_1$", fontsize=9.8)
        ax.set_ylabel("$x_2$", fontsize=9.8)

    fig.suptitle(r"二维线性动力系统 $\dot{\mathbf{x}} = \mathbf{A}\mathbf{x}$ 六大经典相平面全景（$\tau=\mathrm{tr}(\mathbf{A}),\;\Delta=\det(\mathbf{A})$）",
                 fontsize=13.5, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96], h_pad=1.6, w_pad=1.6)
    save_fig(fig, "ch25_2d_linear_phase_portraits.png")
    plt.close(fig)


def plot_stiff_comparison_and_stability_regions() -> None:
    """生成图 2：例题 25.3 刚性方程数值爆炸对比 + 复平面绝对稳定性区域 |R(z)| <= 1 全景。"""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.6))

    # ==================== 左图：刚性方程 y' = -50(y - cos t), y(0) = 0 (h = 0.06) ====================
    lam = LAMBDA_STIFF
    f_stiff = lambda tv, yv: -lam * (yv - np.cos(tv))
    y_stiff_exact = lambda tv: (lam**2 * np.cos(tv) + lam * np.sin(tv) - lam**2 * np.exp(-lam * tv)) / (lam**2 + 1.0)

    t_fine = np.linspace(0.0, STIFF_T_MAX, 600)
    t_steps = np.arange(0.0, STIFF_T_MAX + 1e-12, STIFF_H)

    y_eu = solve_explicit_euler(f_stiff, 0.0, t_steps)
    y_rk4 = solve_rk4(f_stiff, 0.0, t_steps)

    # 隐式 Euler 精确闭式步进：y_{n+1} = (y_n + h λ cos(t_{n+1})) / (1 + h λ)
    y_imp = np.empty_like(t_steps)
    y_imp[0] = 0.0
    for n in range(len(t_steps) - 1):
        y_imp[n + 1] = (y_imp[n] + STIFF_H * lam * np.cos(t_steps[n + 1])) / (1.0 + STIFF_H * lam)

    ax1.plot(t_fine, y_stiff_exact(t_fine), color=PALETTE["dark"], lw=2.8, label="精确解析解 $y^*(t)$", zorder=5)
    ax1.plot(t_steps, y_imp, color=PALETTE["green"], marker="o", ms=5.0, lw=2.2,
             label=rf"隐式 Euler（$h={STIFF_H}$，A-稳定，稳健紧贴！）", zorder=6)
    ax1.plot(t_steps[:12], y_rk4[:12], color=PALETTE["orange"], marker="s", ms=4.5, lw=2.1, ls="--",
             label=rf"经典 RK4（$h={STIFF_H} > 0.0557$，越界振荡爆炸！）", zorder=4)
    ax1.plot(t_steps[:6], y_eu[:6], color=PALETTE["red"], marker="^", ms=5.0, lw=2.1, ls="-.",
             label=rf"显式 Euler（$h={STIFF_H} > 0.04$，瞬间翻飞发散！）", zorder=4)

    ax1.set_xlim(0.0, STIFF_T_MAX)
    ax1.set_ylim(-3.2, 3.6)
    ax1.set_xlabel("时间 $t$")
    ax1.set_ylabel("$y(t)$")
    ax1.set_title(rf"例题 25.3 刚性方程 $\dot{{y}}=-50(y-\cos t)$（$h={STIFF_H},\; z=-3.0$）", pad=10)
    ax1.legend(loc="lower right", fontsize=8.3, framealpha=0.95)

    ax1.annotate("隐式 Euler 放大因子\n$R(-3)=1/4\\in(0,1)$\n大步流星绝不发散！",
                 xy=(0.78, y_stiff_exact(0.78)), xytext=(0.66, 2.05), fontsize=8.5, color=PALETTE["green"], fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#b8e0b8", alpha=0.95),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=1.4), zorder=7)

    # ==================== 右图：复平面 z = hλ 绝对稳定性区域 |R(z)| <= 1 全景 ====================
    re_g = np.linspace(-4.2, 2.4, 420)
    im_g = np.linspace(-3.4, 3.4, 420)
    RE, IM = np.meshgrid(re_g, im_g)
    Z = RE + 1j * IM

    R_eu = np.abs(1.0 + Z)
    R_rk2 = np.abs(1.0 + Z + 0.5 * Z**2)
    R_rk4 = np.abs(1.0 + Z + 0.5 * Z**2 + (Z**3) / 6.0 + (Z**4) / 24.0)
    R_imp = np.abs(1.0 / np.where(np.abs(1.0 - Z) < 1e-9, 1e-9, 1.0 - Z))

    # 填充隐式 Euler 稳定区（|z-1| >= 1，覆盖整个左半平面 Re(z) <= 0！）
    ax2.contourf(RE, IM, R_imp, levels=[0.0, 1.0], colors=[PALETTE["green"]], alpha=0.14, zorder=1)
    ax2.contour(RE, IM, R_imp, levels=[1.0], colors=[PALETTE["green"]], linewidths=2.0, linestyles="--", zorder=3)

    # 填充并描边 RK4、RK2、显式 Euler 的有限稳定区
    ax2.contourf(RE, IM, R_rk4, levels=[0.0, 1.0], colors=[PALETTE["blue"]], alpha=0.22, zorder=2)
    ax2.contour(RE, IM, R_rk4, levels=[1.0], colors=[PALETTE["blue"]], linewidths=2.2, zorder=4)

    ax2.contourf(RE, IM, R_rk2, levels=[0.0, 1.0], colors=[PALETTE["orange"]], alpha=0.22, zorder=2)
    ax2.contour(RE, IM, R_rk2, levels=[1.0], colors=[PALETTE["orange"]], linewidths=1.9, zorder=4)

    ax2.contourf(RE, IM, R_eu, levels=[0.0, 1.0], colors=[PALETTE["red"]], alpha=0.28, zorder=3)
    ax2.contour(RE, IM, R_eu, levels=[1.0], colors=[PALETTE["red"]], linewidths=2.1, zorder=5)

    ax2.axvline(0.0, color=PALETTE["dark"], lw=1.1, ls="-", alpha=0.65)
    ax2.axhline(0.0, color=PALETTE["dark"], lw=1.1, ls="-", alpha=0.65)

    # 精准标出例题 25.3 的刚性测试点 z = -3.0（位于显式 Euler 与 RK4 之外，却稳坐隐式 Euler 之内！）
    ax2.scatter([-3.0], [0.0], color=PALETTE["purple"], marker="*", s=180, edgecolor="white", lw=0.8, zorder=8)
    ax2.annotate("例题 25.3 测试点 $z=-3.0$\n落在 RK4 $(-2.785)$ 之外，\n稳在隐式 Euler 绿区之内！",
                 xy=(-3.0, 0.08), xytext=(-4.05, 1.85), fontsize=8.4, color=PALETTE["purple"], fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#d5bce8", alpha=0.95),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["purple"], lw=1.5), zorder=9)

    # 图例代理句柄
    ax2.plot([], [], color=PALETTE["red"], lw=2.2, label=r"显式 Euler：$|1+z|\leq 1$（实轴 $[-2, 0]$）")
    ax2.plot([], [], color=PALETTE["orange"], lw=2.0, label=r"中点 RK2（实轴 $[-2, 0]$）")
    ax2.plot([], [], color=PALETTE["blue"], lw=2.2, label=r"经典 RK4（实轴 $[-2.785, 0]$）")
    ax2.plot([], [], color=PALETTE["green"], lw=2.0, ls="--", label=r"隐式 Euler：$|z-1|\geq 1$（全左半平面 A-稳定！）")

    ax2.set_xlim(-4.2, 2.4)
    ax2.set_ylim(-3.4, 3.4)
    ax2.set_aspect("equal")
    ax2.set_xlabel(r"$\mathrm{Re}(z) = \mathrm{Re}(h\lambda)$")
    ax2.set_ylabel(r"$\mathrm{Im}(z) = \mathrm{Im}(h\lambda)$")
    ax2.set_title(r"复平面绝对稳定性区域 $|R(z)| \leq 1$（显式受限 vs 隐式 A-稳定）", pad=10)
    ax2.legend(loc="lower right", fontsize=8.0, framealpha=0.95)

    fig.tight_layout(w_pad=2.2)
    save_fig(fig, "ch25_stiff_solvers_and_stability.png")
    plt.close(fig)


if __name__ == "__main__":
    apply_style()
    run_symbolic_and_numeric_verifications()
    plot_6_linear_phase_portraits()
    plot_stiff_comparison_and_stability_regions()
