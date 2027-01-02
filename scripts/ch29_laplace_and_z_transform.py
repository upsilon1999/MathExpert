"""
第 29 章配套脚本：拉普拉斯变换 s-平面极点与时域响应对应、例题 29.1 二阶 ODE 精确解校验、
连续-离散共形映射 z = exp(sT)、Z 变换单位圆极点与离散响应、例题 29.2 三大 ROC 环域，
以及例题 29.3 二阶差分方程解析解 vs 递推模拟与 SymPy 全量符号核验。

生成图像：
1. assets/ch29_laplace_splane_and_responses.png
   - (a) 拉普拉斯 s-平面稳定性分区与 5 组典型极点分布；
   - (b) 上述 5 组极点对应的时域脉冲响应 h(t)（纯衰减 / 阻尼振荡 / 等幅振荡 / 单调爆炸 / 增幅振荡）；
   - (c) 例题 29.1 ODE y''+2y'+5y = 10 e^{-t} 拉普拉斯解析解 vs solve_ivp 数值校验；
   - (d) 映射 z = exp(sT) 将左半 s-平面垂线 σ<0 与虚轴 σ=0 共形卷入单位圆内部与圆周。
2. assets/ch29_zplane_roc_and_responses.png
   - (a) Z 变换 z-平面单位圆稳定性分区与 5 组典型极点分布；
   - (b) 上述 5 组极点对应的离散脉冲响应 h[n]（同色系展示单调衰减/锯齿衰减/阻尼振荡/等幅/发散）；
   - (c) 例题 29.2 同一有理式 X(z) = z / ((z-0.5)(z-2)) 的三大 ROC 环域全景对比；
   - (d) 例题 29.3 阻尼离散差分方程 y[n]-y[n-1]+0.5 y[n-2]=δ[n] 解析闭式 vs 递推数值校验。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Wedge
from scipy import integrate
import sympy as sp

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
S_T_MAX = 5.5       # 图 1(b) 连续响应时间上限
Z_N_MAX = 18        # 图 2(b), (d) 离散响应最大步数
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """用 SymPy、SciPy 和 NumPy 全面验证本章所有例题、练习 3–4 与解析公式。"""
    print("=" * 88)
    print("第 29 章拉普拉斯变换与 Z 变换：SymPy 符号与数值精度全量校验")
    print("=" * 88)

    t, s = sp.symbols("t s", real=True)
    s_c = sp.symbols("s_c")
    t_pos = sp.symbols("t_pos", positive=True)

    # 1. 例题 29.1：y'' + 2y' + 5y = 10 exp(-t), y(0)=1, y'(0)=3
    y_ex1 = (
        sp.Rational(5, 2) * sp.exp(-t_pos)
        - sp.Rational(3, 2) * sp.exp(-t_pos) * sp.cos(2 * t_pos)
        + 2 * sp.exp(-t_pos) * sp.sin(2 * t_pos)
    )
    ode_res = sp.simplify(sp.diff(y_ex1, t_pos, 2) + 2 * sp.diff(y_ex1, t_pos) + 5 * y_ex1 - 10 * sp.exp(-t_pos))
    y0_val = y_ex1.subs(t_pos, 0)
    dy0_val = sp.diff(y_ex1, t_pos).subs(t_pos, 0)
    # 同时核验其拉普拉斯变换是否等于 (s^2 + 6s + 15) / ((s+1)((s+1)^2 + 4))
    Y_sym = sp.laplace_transform(y_ex1, t_pos, s_c, noconds=True)
    Y_expected = (s_c**2 + 6 * s_c + 15) / ((s_c + 1) * ((s_c + 1) ** 2 + 4))
    print("[1] 例题 29.1（拉普拉斯代数解二阶 ODE 校验）:")
    print(f"    ODE 残差 = {ode_res}, y(0) = {y0_val}, y'(0) = {dy0_val}")
    print(f"    Y(s) 符号差 = {sp.simplify(Y_sym - Y_expected)}")

    # 2. 练习 3：Volterra 积分-微分方程 y'(t) + 2 ∫_0^t y(τ)e^{-(t-τ)} dτ = 1, y(0)=0
    # s Y + 2 Y / (s+1) = 1/s => Y(s) = (s+1) / (s (s^2 + s + 2))
    # = 1/(2s) + (-1/2*(s+1/2) + 3/4) / ((s+1/2)^2 + 7/4)
    w7 = sp.sqrt(7) / 2
    y_vol = sp.Rational(1, 2) + sp.exp(-t_pos / 2) * (
        -sp.Rational(1, 2) * sp.cos(w7 * t_pos) + sp.Rational(3, 2) / sp.sqrt(7) * sp.sin(w7 * t_pos)
    )
    Y_vol_sym = sp.laplace_transform(y_vol, t_pos, s_c, noconds=True)
    Y_vol_exp = (s_c + 1) / (s_c * (s_c**2 + s_c + 2))
    print("\n[2] 练习 3（Volterra 积分-微分方程拉普拉斯解校验）:")
    print(f"    Y(s) 符号差 = {sp.simplify(Y_vol_sym - Y_vol_exp)}, y(0) = {sp.simplify(y_vol.subs(t_pos, 0))}")

    # 3. 练习 4：矩阵拉普拉斯 L{exp(t A)} = (s I - A)^{-1}（正式闭环 Ch 25！）
    A_mat = sp.Matrix([[0, 1], [-2, -3]])
    resolvent = sp.simplify((s_c * sp.eye(2) - A_mat).inv())
    exp_tA = sp.simplify(sp.exp(t_pos * A_mat))
    # 逐元素做拉普拉斯变换与预解矩阵对比
    L_exp_tA = exp_tA.applyfunc(lambda expr: sp.laplace_transform(expr, t_pos, s_c, noconds=True))
    print("\n[3] 练习 4（矩阵指数预解公式 L{exp(tA)} = (sI - A)^{-1} 校验）:")
    print(f"    L{{exp(tA)}} - (sI - A)^(-1) = {sp.simplify(L_exp_tA - resolvent).tolist()}")

    # 4. 例题 29.3（a）：Z 变换求 Fibonacci 通项 F_n = (φ^n - ψ^n) / sqrt(5)
    phi = (1 + np.sqrt(5.0)) / 2.0
    psi = (1 - np.sqrt(5.0)) / 2.0
    fib_rec = [0, 1]
    for _ in range(13):
        fib_rec.append(fib_rec[-1] + fib_rec[-2])
    fib_closed = [(phi**n - psi**n) / np.sqrt(5.0) for n in range(15)]
    print("\n[4] 例题 29.3(a)（Z 变换导出 Fibonacci 闭式通项前 15 项误差）:")
    print(f"    最大绝对误差 = {np.max(np.abs(np.array(fib_rec) - np.array(fib_closed))):.2e}")

    # 5. 例题 29.3（b）：阻尼离散方程 y[n] - y[n-1] + 0.5 y[n-2] = δ[n] 解析 vs 递推
    N_check = 25
    y_rec = np.zeros(N_check)
    for n in range(N_check):
        d = 1.0 if n == 0 else 0.0
        y1 = y_rec[n - 1] if n >= 1 else 0.0
        y2 = y_rec[n - 2] if n >= 2 else 0.0
        y_rec[n] = d + y1 - 0.5 * y2
    n_idx = np.arange(N_check)
    y_closed = (1.0 / np.sqrt(2.0)) ** n_idx * (np.cos(n_idx * np.pi / 4.0) + np.sin(n_idx * np.pi / 4.0))
    print("\n[5] 例题 29.3(b)（阻尼二阶差分方程 Z 变换解析解 vs 递推校验）:")
    print(f"    前 {N_check} 项最大误差 = {np.max(np.abs(y_rec - y_closed)):.2e}")

    # 6. 练习 5：y[n] - 1.5 y[n-1] + 0.5 y[n-2] = u[n]（二重极点 z=1 => 线性增长 2n + (0.5)^n）
    y5_rec = np.zeros(15)
    for n in range(15):
        y1 = y5_rec[n - 1] if n >= 1 else 0.0
        y2 = y5_rec[n - 2] if n >= 2 else 0.0
        y5_rec[n] = 1.0 + 1.5 * y1 - 0.5 * y2
    n5 = np.arange(15)
    y5_closed = 2.0 * n5 + (0.5**n5)
    print(f"\n[6] 练习 5（二重极点 z=1 线性共振差分方程误差）= {np.max(np.abs(y5_rec - y5_closed)):.2e}")
    print("=" * 88)


def plot_laplace_splane_and_responses() -> None:
    """绘制图 1：s-平面极点分区、5 类时域响应、例题 29.1 ODE 验收与 z=exp(sT) 映射。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6))

    # 5 组典型极点配置（颜色在 (a) 和 (b) 严格一一对应！）
    poles_cfg = [
        ("实负极点 $s=-1.2$", [-1.2 + 0j], PALETTE["green"], "o", lambda t: np.exp(-1.2 * t)),
        ("左半共轭 $-0.5\\pm 3i$", [-0.5 + 3j, -0.5 - 3j], PALETTE["blue"], "s", lambda t: np.exp(-0.5 * t) * np.cos(3.0 * t)),
        ("虚轴纯虚 $\\pm 3i$", [3j, -3j], PALETTE["orange"], "^", lambda t: np.cos(3.0 * t)),
        ("实正极点 $s=+0.45$", [0.45 + 0j], PALETTE["purple"], "D", lambda t: 0.25 * np.exp(0.45 * t)),
        ("右半共轭 $+0.28\\pm 3i$", [0.28 + 3j, 0.28 - 3j], PALETTE["red"], "X", lambda t: 0.45 * np.exp(0.28 * t) * np.cos(3.0 * t)),
    ]

    # --- (a) 拉普拉斯 s-平面极点与稳定性分区 ---
    ax = axes[0, 0]
    ax.axvspan(-2.2, 0.0, color=PALETTE["green"], alpha=0.10)
    ax.axvspan(0.0, 1.4, color=PALETTE["red"], alpha=0.10)
    ax.axvline(0.0, color=PALETTE["orange"], linestyle="--", linewidth=2.0, label=r"虚轴 $\mathrm{Re}(s)=0$（FT 切片 / 临界）")
    ax.axhline(0.0, color=PALETTE["gray"], linewidth=0.9, alpha=0.7)

    for lbl, plist, col, mk, _ in poles_cfg:
        xs = [p.real for p in plist]
        ys = [p.imag for p in plist]
        ax.scatter(xs, ys, color=col, marker=mk, s=90, zorder=6, edgecolor="white", linewidth=1.1, label=lbl)

    ax.text(-1.15, 4.15, "稳定左半平面\n" + r"$\mathrm{Re}(s) < 0$（指数衰减）", ha="center", va="center",
            fontsize=8.9, color=PALETTE["green"], fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=PALETTE["green"], alpha=0.9))
    ax.text(0.72, 4.15, "不稳定右半平面\n" + r"$\mathrm{Re}(s) > 0$（爆炸）", ha="center", va="center",
            fontsize=8.9, color=PALETTE["red"], fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=PALETTE["red"], alpha=0.9))

    ax.set_title(r"(a) 拉普拉斯 $s$-平面极点位置与稳定性全景")
    ax.set_xlabel(r"实部 $\sigma = \mathrm{Re}(s)$（衰减 / 增长率）")
    ax.set_ylabel(r"虚部 $\omega = \mathrm{Im}(s)$（振荡角频率）")
    ax.set_xlim(-2.2, 1.4)
    ax.set_ylim(-4.6, 4.9)
    ax.legend(loc="lower left", fontsize=7.8)

    # --- (b) 对应时域脉冲响应曲线 ---
    ax = axes[0, 1]
    t_s = np.linspace(0.0, S_T_MAX, 800)
    ax.axhline(0.0, color=PALETTE["gray"], linewidth=0.9, alpha=0.6)
    for lbl, _, col, _, fn in poles_cfg:
        ax.plot(t_s, fn(t_s), color=col, linewidth=2.0, label=lbl)

    ax.set_title(r"(b) 与左图同色极点对应的连续时域响应 $h(t)$")
    ax.set_xlabel(r"时间 $t \geq 0$")
    ax.set_ylabel(r"响应值 $h(t)$")
    ax.set_xlim(0.0, S_T_MAX)
    ax.set_ylim(-2.4, 2.8)
    ax.legend(loc="upper left", fontsize=8.0)

    # --- (c) 例题 29.1 ODE 解析解 vs solve_ivp 数值校验 ---
    ax = axes[1, 0]
    t_ex = np.linspace(0.0, 6.0, 600)
    y_exact = 2.5 * np.exp(-t_ex) - 1.5 * np.exp(-t_ex) * np.cos(2.0 * t_ex) + 2.0 * np.exp(-t_ex) * np.sin(2.0 * t_ex)

    # 用 SciPy solve_ivp 独立数值积分验证
    sol = integrate.solve_ivp(
        lambda tt, state: [state[1], 10.0 * np.exp(-tt) - 2.0 * state[1] - 5.0 * state[0]],
        (0.0, 6.0), [1.0, 3.0], t_eval=np.linspace(0.0, 6.0, 26), rtol=1e-10, atol=1e-12,
    )
    max_ode_err = np.max(np.abs(sol.y[0] - (2.5 * np.exp(-sol.t) - 1.5 * np.exp(-sol.t) * np.cos(2.0 * sol.t) + 2.0 * np.exp(-sol.t) * np.sin(2.0 * sol.t))))

    ax.plot(t_ex, y_exact, color=PALETTE["blue"], linewidth=2.4, label=r"拉普拉斯解析解 $y(t)$")
    ax.scatter(sol.t, sol.y[0], color=PALETTE["red"], s=34, zorder=6, edgecolor="white", linewidth=0.9,
               label=f"solve_ivp 数值验算（误差 {max_ode_err:.1e}）")
    # 绘制初始切线 y(0)=1, y'(0)=3
    t_tan = np.linspace(0.0, 0.45, 50)
    ax.plot(t_tan, 1.0 + 3.0 * t_tan, color=PALETTE["green"], linestyle="--", linewidth=1.8, label=r"初始切线 $y(0)=1,\;y'(0)=3$")
    ax.axhline(0.0, color=PALETTE["gray"], linewidth=0.8, alpha=0.6)

    ax.annotate(
        r"全部极点 $s=-1,\;-1\pm 2i$" + "\n" + r"均在左半平面 $\Rightarrow \lim_{t\to\infty} y(t)=0$",
        xy=(2.2, y_exact[220]), xytext=(2.45, 1.55),
        arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.35),
        fontsize=8.6, bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor=PALETTE["blue"], alpha=0.94),
    )
    ax.set_title(r"(c) 例题 29.1：$y''+2y'+5y=10e^{-t}$ 代数求解校验")
    ax.set_xlabel(r"时间 $t$")
    ax.set_ylabel(r"$y(t)$")
    ax.set_xlim(0.0, 6.0)
    ax.set_ylim(-0.25, 2.55)
    ax.legend(loc="upper right", fontsize=8.1)

    # --- (d) 连续-离散共形映射 z = exp(sT) 几何示意图 ---
    ax = axes[1, 1]
    ax.set_aspect("equal")
    theta = np.linspace(0.0, 2.0 * np.pi, 400)
    # 单位圆内部稳定区填色
    ax.add_patch(Circle((0, 0), 1.0, facecolor=PALETTE["green"], alpha=0.12, edgecolor="none"))
    # 同心圆对应 s-平面垂直线 σ = const
    for sigma_val, col, ls, lbl in [
        (-1.0, PALETTE["teal"], "-", r"$\sigma T = -1.0 \mapsto |z| = e^{-1} \approx 0.37$"),
        (-0.4, PALETTE["blue"], "-", r"$\sigma T = -0.4 \mapsto |z| = e^{-0.4} \approx 0.67$"),
        (0.0, PALETTE["orange"], "--", r"虚轴 $\sigma=0 \mapsto$ 单位圆 $|z|=1$"),
        (0.35, PALETTE["red"], ":", r"$\sigma T = +0.35 \mapsto |z| \approx 1.42$（不稳定）"),
    ]:
        r = np.exp(sigma_val)
        ax.plot(r * np.cos(theta), r * np.sin(theta), color=col, linestyle=ls, linewidth=2.0, label=lbl)

    # 径向射线对应等频率线 ωT = const
    for ang_deg in [30, 90, 150, 210, 270, 330]:
        rad = np.deg2rad(ang_deg)
        ax.plot([0.0, 1.52 * np.cos(rad)], [0.0, 1.52 * np.sin(rad)], color=PALETTE["gray"], linewidth=0.75, alpha=0.55)

    ax.axhline(0.0, color=PALETTE["gray"], linewidth=0.8)
    ax.axvline(0.0, color=PALETTE["gray"], linewidth=0.8)
    ax.set_title(r"(d) 映射 $z = e^{sT}$：左半 $s$-平面卷入单位圆内部")
    ax.set_xlabel(r"$\mathrm{Re}(z)$")
    ax.set_ylabel(r"$\mathrm{Im}(z)$")
    ax.set_xlim(-1.68, 1.68)
    ax.set_ylim(-1.68, 1.68)
    ax.legend(loc="lower right", fontsize=7.5)

    fig.suptitle("拉普拉斯变换：$s$-平面极点稳定性、ODE 代数求解与 $z=e^{sT}$ 共形桥梁", fontsize=14.5, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    save_fig(fig, "ch29_laplace_splane_and_responses.png")
    plt.close(fig)


def plot_zplane_roc_and_responses() -> None:
    """绘制图 2：z-平面单位圆极点与离散响应、例题 29.2 三大 ROC 环域与例题 29.3 校验。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6))
    theta = np.linspace(0.0, 2.0 * np.pi, 400)

    z_poles_cfg = [
        ("正实圆内 $z=0.75$", [0.75 + 0j], PALETTE["green"], "o", lambda n: 0.75**n),
        ("负实圆内 $z=-0.80$（锯齿）", [-0.80 + 0j], PALETTE["purple"], "D", lambda n: (-0.80) ** n),
        ("圆内共轭 $0.85e^{\\pm i\\pi/4}$", [0.85 * np.exp(1j * np.pi / 4), 0.85 * np.exp(-1j * np.pi / 4)], PALETTE["blue"], "s", lambda n: (0.85**n) * np.cos(n * np.pi / 4)),
        ("单位圆周 $e^{\\pm i\\pi/4}$", [np.exp(1j * np.pi / 4), np.exp(-1j * np.pi / 4)], PALETTE["orange"], "^", lambda n: np.cos(n * np.pi / 4)),
        ("圆外共轭 $1.10e^{\\pm i\\pi/4}$", [1.10 * np.exp(1j * np.pi / 4), 1.10 * np.exp(-1j * np.pi / 4)], PALETTE["red"], "X", lambda n: 0.35 * (1.10**n) * np.cos(n * np.pi / 4)),
    ]

    # --- (a) z-平面单位圆稳定性分区与 5 组极点 ---
    ax = axes[0, 0]
    ax.set_aspect("equal")
    ax.set_facecolor("#fff5f5")
    ax.add_patch(Circle((0, 0), 1.0, facecolor="#eef9f0", edgecolor="none", zorder=1))
    ax.plot(np.cos(theta), np.sin(theta), color=PALETTE["orange"], linestyle="--", linewidth=2.2, zorder=3, label=r"单位圆 $|z|=1$（DTFT 临界线）")
    ax.axhline(0.0, color=PALETTE["gray"], linewidth=0.8, zorder=2)
    ax.axvline(0.0, color=PALETTE["gray"], linewidth=0.8, zorder=2)

    for lbl, plist, col, mk, _ in z_poles_cfg:
        ax.scatter([p.real for p in plist], [p.imag for p in plist], color=col, marker=mk, s=90, zorder=6, edgecolor="white", linewidth=1.1, label=lbl)

    ax.text(0.0, -0.45, "因果稳定区\n" + r"$|z| < 1$", ha="center", va="center", fontsize=9.0, color=PALETTE["green"], fontweight="bold")
    ax.set_title(r"(a) Z 变换 $z$-平面单位圆稳定性与极点分布")
    ax.set_xlabel(r"$\mathrm{Re}(z)$")
    ax.set_ylabel(r"$\mathrm{Im}(z)$")
    ax.set_xlim(-1.55, 1.55)
    ax.set_ylim(-1.55, 1.55)
    ax.legend(loc="upper left", fontsize=7.4)

    # --- (b) 对应离散脉冲响应 h[n] ---
    ax = axes[0, 1]
    n_grid = np.arange(0, Z_N_MAX + 1)
    ax.axhline(0.0, color=PALETTE["gray"], linewidth=0.8)
    for lbl, _, col, mk, fn in z_poles_cfg:
        ax.plot(n_grid, fn(n_grid), color=col, marker=mk, markersize=4.8, linewidth=1.7, alpha=0.9, label=lbl)

    ax.set_title(r"(b) 与左图同色极点对应的离散脉冲响应 $h[n]$")
    ax.set_xlabel(r"离散步数 $n$")
    ax.set_ylabel(r"响应值 $h[n]$")
    ax.set_xlim(0, Z_N_MAX)
    ax.set_ylim(-2.15, 2.35)
    ax.legend(loc="upper left", fontsize=7.8)

    # --- (c) 例题 29.2 三大 ROC 环域全景对比 ---
    ax = axes[1, 0]
    ax.set_aspect("equal")
    # 最外层 |z| > 2（蓝色：因果但发散）
    ax.set_facecolor("#e8f1fa")
    # 中间稳定环 0.5 < |z| < 2（绿色：唯一包含单位圆，双边稳定！）
    ax.add_patch(Circle((0, 0), 2.0, facecolor="#e6f7ea", edgecolor=PALETTE["blue"], linewidth=1.8, linestyle="--", zorder=2))
    # 最内层 |z| < 0.5（橙色：反因果发散）
    ax.add_patch(Circle((0, 0), 0.5, facecolor="#fff0e0", edgecolor=PALETTE["orange"], linewidth=1.8, linestyle="--", zorder=3))
    # 单位圆高亮
    ax.plot(np.cos(theta), np.sin(theta), color=PALETTE["green"], linewidth=2.4, zorder=4, label=r"单位圆 $|z|=1$（落在中间绿环内！）")
    # 标出两个极点 z = 0.5 和 z = 2.0
    ax.scatter([0.5, 2.0], [0.0, 0.0], color=PALETTE["red"], marker="X", s=110, zorder=7, edgecolor="white", linewidth=1.1, label=r"极点 $p_1 = 0.5,\; p_2 = 2.0$")
    ax.axhline(0.0, color=PALETTE["gray"], linewidth=0.7, zorder=3)
    ax.axvline(0.0, color=PALETTE["gray"], linewidth=0.7, zorder=3)

    ax.text(0.0, 2.38, r"ROC 1: $|z| > 2$（因果，但 $2^n$ 爆炸）", ha="center", va="center", fontsize=8.4, color=PALETTE["blue"], fontweight="bold")
    ax.text(0.0, 1.38, r"ROC 2: $0.5 < |z| < 2$" + "\n" + r"（双边稳定！）", ha="center", va="center", fontsize=8.4, color=PALETTE["green"], fontweight="bold")
    ax.annotate(r"ROC 3: $|z|<0.5$" + "\n" + "（反因果）", xy=(-0.30, -0.22), xytext=(-2.62, -1.55),
                arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.3), fontsize=8.1, color=PALETTE["orange"], fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=PALETTE["orange"], alpha=0.94))

    ax.set_title(r"(c) 例题 29.2：同一 $X(z)$ 的三大 ROC 对应三种序列")
    ax.set_xlabel(r"$\mathrm{Re}(z)$")
    ax.set_ylabel(r"$\mathrm{Im}(z)$")
    ax.set_xlim(-2.75, 2.75)
    ax.set_ylim(-2.75, 2.75)
    ax.legend(loc="lower right", fontsize=7.6)

    # --- (d) 例题 29.3(b) 阻尼离散差分方程解析解 vs 递推模拟 ---
    ax = axes[1, 1]
    n_ex = np.arange(0, Z_N_MAX + 1)
    y_rec = np.zeros(len(n_ex))
    for n in range(len(n_ex)):
        d = 1.0 if n == 0 else 0.0
        y1 = y_rec[n - 1] if n >= 1 else 0.0
        y2 = y_rec[n - 2] if n >= 2 else 0.0
        y_rec[n] = d + y1 - 0.5 * y2
    y_closed = (1.0 / np.sqrt(2.0)) ** n_ex * (np.cos(n_ex * np.pi / 4.0) + np.sin(n_ex * np.pi / 4.0))

    n_fine = np.linspace(0, Z_N_MAX, 300)
    env = np.sqrt(2.0) * (1.0 / np.sqrt(2.0)) ** n_fine
    ax.plot(n_fine, env, color=PALETTE["gray"], linestyle="--", linewidth=1.4, label=r"指数衰减包络 $\pm\sqrt{2}\,(1/\sqrt{2})^n$")
    ax.plot(n_fine, -env, color=PALETTE["gray"], linestyle="--", linewidth=1.4)
    ax.axhline(0.0, color=PALETTE["gray"], linewidth=0.8)

    markerline, stemlines, _ = ax.stem(n_ex, y_rec, linefmt="-", markerfmt="o", basefmt=" ")
    plt.setp(stemlines, color=PALETTE["blue"], linewidth=1.8)
    plt.setp(markerline, color=PALETTE["blue"], markersize=6.2, label="递推模拟 $y[n]$")
    ax.scatter(n_ex, y_closed, color=PALETTE["red"], marker="x", s=58, zorder=6, linewidths=1.8, label=r"Z 变换解析解（误差 $<10^{-15}$）")

    ax.annotate(
        r"极点 $z = \frac{1\pm i}{2},\;|z|=\frac{1}{\sqrt{2}} < 1$" + "\n" + r"$\Rightarrow$ 指数衰减振荡，稳定！",
        xy=(4, y_closed[4]), xytext=(6.2, 0.78),
        arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.35),
        fontsize=8.5, bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor=PALETTE["blue"], alpha=0.94),
    )
    ax.set_title(r"(d) 例题 29.3(b)：$y[n]-y[n-1]+\frac{1}{2}y[n-2]=\delta[n]$")
    ax.set_xlabel(r"离散步数 $n$")
    ax.set_ylabel(r"$y[n]$")
    ax.set_xlim(-0.6, Z_N_MAX + 0.6)
    ax.set_xticks(range(0, Z_N_MAX + 1, 2))
    ax.set_ylim(-1.25, 1.55)
    ax.legend(loc="lower right", fontsize=8.0)

    fig.suptitle("Z 变换：单位圆稳定性全景、ROC 唯一性环域与线性差分方程求解", fontsize=14.5, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    save_fig(fig, "ch29_zplane_roc_and_responses.png")
    plt.close(fig)


if __name__ == "__main__":
    apply_style()
    run_symbolic_and_numeric_verifications()
    plot_laplace_splane_and_responses()
    plot_zplane_roc_and_responses()
