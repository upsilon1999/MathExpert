"""
第 04 章配套脚本：复平面旋转缩放乘法、n 次单位根正多边形、单位圆 vs 等轴双曲线与三角/双曲函数可视化及符号/数值验证。

生成图像：
1. assets/ch04_complex_rotation_and_roots.png
   - 左图：复数乘法的几何本质（模相乘、辐角相加）、乘以 i 逆时针旋转 90° 与复共轭轴对称
   - 右图：n 次单位根在单位圆上构成正 n 边形，及其对称求和归零（正交性）示意
2. assets/ch04_trig_vs_hyperbolic.png
   - 左图：等面积扇形几何源头对照——单位圆 x^2 + y^2 = 1 与等轴双曲线 x^2 - y^2 = 1
   - 右图：双曲函数（cosh, sinh 指数偶奇分解）与 tanh vs sin/cos 有界形态对比

终端输出：
- 使用 SymPy 与 NumPy 验证：
  1. 复数共轭运算律与平行四边形恒等式 |z1+z2|^2 + |z1-z2|^2 = 2(|z1|^2 + |z2|^2)；
  2. 欧拉公式导出和角公式与 De Moivre 三倍角公式；
  3. n 次单位根正交求和律 ∑_{j=0}^{n-1} (ω_n^k)^j = n·1_{n|k}；
  4. 双曲恒等式、复平面桥梁 cos(ix)=cosh(x) / sin(ix)=i·sinh(x) 与反双曲对数闭式解。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Arc
import sympy as sp

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
Z1_R, Z1_DEG = 1.45, 25.0   # 图 1 左图：复数 z1 的模长与辐角（角度）
Z2_R, Z2_DEG = 1.50, 40.0   # 图 1 左图：复数 z2 的模长与辐角（角度）
N_ROOTS = 8                 # 图 1 右图：n 次单位根的阶数 n（可尝试 5, 6, 7, 12）
SECTOR_T0 = 1.0             # 图 2 左图：圆扇形与双曲扇形的公共参数 t0（面积均为 t0/2）
X_PLOT_LIM = 3.0            # 图 2 右图：函数曲线横轴范围 [-X_PLOT_LIM, X_PLOT_LIM]
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 04 章核心代数恒等式、单位根正交性与双曲/反双曲公式的符号及数值验证。"""
    print("=" * 72)
    print("第 04 章核心数学命题：SymPy 符号与 NumPy 数值验证")
    print("=" * 72)

    # 1. SymPy 验证复数平行四边形恒等式 |z1+z2|^2 + |z1-z2|^2 == 2(|z1|^2 + |z2|^2)
    a, b, c, d = sp.symbols("a b c d", real=True)
    z1 = a + sp.I * b
    z2 = c + sp.I * d
    lhs_para = sp.expand((z1 + z2) * sp.conjugate(z1 + z2) + (z1 - z2) * sp.conjugate(z1 - z2))
    rhs_para = sp.expand(2 * (z1 * sp.conjugate(z1) + z2 * sp.conjugate(z2)))
    print("[1] 复数平行四边形恒等式检验:")
    print(f"    |z1+z2|^2 + |z1-z2|^2 == 2(|z1|^2 + |z2|^2) -> {sp.simplify(lhs_para - rhs_para) == 0}")

    # 2. 欧拉公式导出和角公式 & De Moivre 三倍角公式
    alpha, beta, theta = sp.symbols("alpha beta theta", real=True)
    prod_euler = sp.expand((sp.cos(alpha) + sp.I * sp.sin(alpha)) * (sp.cos(beta) + sp.I * sp.sin(beta)))
    cos_sum_diff = sp.simplify(sp.re(prod_euler) - sp.cos(alpha + beta))
    sin_sum_diff = sp.simplify(sp.im(prod_euler) - sp.sin(alpha + beta))

    demoivre_3 = sp.expand((sp.cos(theta) + sp.I * sp.sin(theta)) ** 3)
    cos3_check = sp.simplify(sp.re(demoivre_3) - (4 * sp.cos(theta) ** 3 - 3 * sp.cos(theta)))
    sin3_check = sp.simplify(sp.im(demoivre_3) - (3 * sp.sin(theta) - 4 * sp.sin(theta) ** 3))
    print("\n[2] 欧拉公式与 De Moivre 定理导出三角恒等式检验:")
    print(f"    和角公式 cos(α+β), sin(α+β) 精确吻合 -> {cos_sum_diff == 0 and sin_sum_diff == 0}")
    print(f"    三倍角公式 cos(3θ), sin(3θ) 精确吻合 -> {cos3_check == 0 and sin3_check == 0}")

    # 3. NumPy 验证 n 次单位根正交求和律 ∑_{j=0}^{n-1} (ω_n^k)^j = n if n|k else 0
    omega = np.exp(2j * np.pi / N_ROOTS)
    j_idx = np.arange(N_ROOTS)
    max_err = 0.0
    for k in range(2 * N_ROOTS + 1):
        val = np.sum((omega ** k) ** j_idx)
        expected = float(N_ROOTS) if (k % N_ROOTS == 0) else 0.0
        max_err = max(max_err, abs(val - expected))
    print(f"\n[3] {N_ROOTS} 次单位根正交求和律检验 (k = 0..{2 * N_ROOTS}):")
    print(f"    最大数值误差 = {max_err:.2e}  (精确满足 n·1_{{n|k}})")

    # 4. 双曲恒等式、复平面统一桥梁与反双曲函数对数闭式验证
    x = sp.symbols("x", real=True)
    hyp_id = sp.simplify(sp.cosh(x) ** 2 - sp.sinh(x) ** 2)
    bridge_cos = sp.simplify(sp.cos(sp.I * x) - sp.cosh(x))
    bridge_sin = sp.simplify(sp.sin(sp.I * x) - sp.I * sp.sinh(x))

    # 验证反双曲函数对数公式：先用 .rewrite(sp.exp) 展开为指数形式再精确化简
    arsinh_log = sp.log(x + sp.sqrt(x ** 2 + 1))
    artanh_log = sp.Rational(1, 2) * sp.log((1 + x) / (1 - x))
    ok_arsinh = sp.simplify(sp.sinh(arsinh_log).rewrite(sp.exp) - x) == 0
    ok_arcosh = all(abs(np.cosh(np.log(v + np.sqrt(v ** 2 - 1))) - v) < 1e-12 for v in [1.0, 1.5, 3.0, 10.0])
    # 对于 artanh(x)，在 |x|<1 时令 u=(1+x)/(1-x)>0，e^{2*artanh(x)} = u => tanh = (u-1)/(u+1) = x
    u_expr = sp.exp(2 * artanh_log)
    ok_artanh = sp.simplify((u_expr - 1) / (u_expr + 1) - x) == 0
    print("\n[4] 双曲恒等式、复平面统一桥梁与反双曲对数公式检验:")
    print(f"    cosh^2(x) - sinh^2(x) = {hyp_id}")
    print(f"    复平面桥梁 cos(ix)=cosh(x), sin(ix)=i·sinh(x) -> {bridge_cos == 0 and bridge_sin == 0}")
    print(f"    反双曲对数闭式验证: arsinh={ok_arsinh}, arcosh={ok_arcosh}, artanh={ok_artanh}")
    print("=" * 72)


def _draw_vec(ax, z: complex, color: str, label: str = "", ls: str = "-", lw: float = 2.2) -> None:
    """在复平面上从原点绘制指向复数 z 的有向箭头。"""
    ax.annotate(
        "", xy=(z.real, z.imag), xytext=(0.0, 0.0),
        arrowprops=dict(arrowstyle="-|>,head_length=0.55,head_width=0.30", color=color, lw=lw, linestyle=ls),
        zorder=5
    )
    ax.scatter([z.real], [z.imag], color=color, s=36, zorder=6)
    if label:
        # 仅用于图例占位
        ax.plot([], [], color=color, linestyle=ls, linewidth=lw, label=label)


def plot_complex_rotation_and_roots() -> None:
    """绘制图 1：复平面旋转缩放乘法 + n 次单位根正多边形。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 6.2))

    # ---------- 左图：复数乘法即旋转 + 缩放 ----------
    th1 = np.deg2rad(Z1_DEG)
    th2 = np.deg2rad(Z2_DEG)
    z1 = Z1_R * np.exp(1j * th1)
    z2 = Z2_R * np.exp(1j * th2)
    z_prod = z1 * z2                      # |z1||z2| exp(i(th1 + th2))
    z_rot90 = 1j * z1                     # 乘以 i：模不变，逆时针旋转 90°
    z1_conj = np.conj(z1)                 # 复共轭：沿实轴镜像翻转

    # 绘制坐标轴与参考单位圆
    ax1.axhline(0.0, color=PALETTE["dark"], linewidth=1.0, zorder=1)
    ax1.axvline(0.0, color=PALETTE["dark"], linewidth=1.0, zorder=1)
    t_circ = np.linspace(0, 2 * np.pi, 300)
    ax1.plot(np.cos(t_circ), np.sin(t_circ), color=PALETTE["gray"], linestyle=":", linewidth=1.3, alpha=0.75,
             label="单位圆 $|z| = 1$")

    # 绘制五个关键向量
    _draw_vec(ax1, z1, PALETTE["blue"], rf"$z_1 = {Z1_R:.2f}\,e^{{i\cdot {Z1_DEG:.0f}^\circ}}$")
    _draw_vec(ax1, z2, PALETTE["orange"], rf"$z_2 = {Z2_R:.2f}\,e^{{i\cdot {Z2_DEG:.0f}^\circ}}$")
    _draw_vec(ax1, z_prod, PALETTE["red"], rf"$z_1 z_2 = {abs(z_prod):.2f}\,e^{{i\cdot {Z1_DEG + Z2_DEG:.0f}^\circ}}$", lw=2.6)
    _draw_vec(ax1, z_rot90, PALETTE["green"], rf"$i\,z_1 = {Z1_R:.2f}\,e^{{i\cdot {Z1_DEG + 90:.0f}^\circ}}$（逆转 $90^\circ$）", ls="--", lw=2.0)
    _draw_vec(ax1, z1_conj, PALETTE["purple"], rf"$\bar{{z}}_1 = {Z1_R:.2f}\,e^{{-i\cdot {Z1_DEG:.0f}^\circ}}$（实轴对称）", ls=":", lw=2.0)

    # 共轭虚线连接 z1 与 conj(z1)
    ax1.plot([z1.real, z1_conj.real], [z1.imag, z1_conj.imag], color=PALETTE["purple"], linestyle=":", linewidth=1.1, alpha=0.7)

    # 绘制角度弧：θ1、θ1+θ2 与 90° 旋转弧
    ax1.add_patch(Arc((0, 0), 0.90, 0.90, angle=0, theta1=0, theta2=Z1_DEG, color=PALETTE["blue"], lw=1.6))
    ax1.add_patch(Arc((0, 0), 1.30, 1.30, angle=0, theta1=0, theta2=Z1_DEG + Z2_DEG, color=PALETTE["red"], lw=1.5, ls="--"))
    ax1.add_patch(Arc((0, 0), 1.70, 1.70, angle=0, theta1=Z1_DEG, theta2=Z1_DEG + 90.0, color=PALETTE["green"], lw=1.5, ls=":"))

    # 清晰定位文本标签，避开线段与图例
    ax1.text(z1.real + 0.08, z1.imag + 0.04, r"$z_1$", fontsize=10.5, fontweight="bold", color=PALETTE["blue"])
    ax1.text(z2.real + 0.08, z2.imag + 0.04, r"$z_2$", fontsize=10.5, fontweight="bold", color=PALETTE["orange"])
    ax1.text(z_prod.real + 0.08, z_prod.imag - 0.02, r"$z_1 z_2$", fontsize=10.8, fontweight="bold", color=PALETTE["red"])
    ax1.text(z_rot90.real - 0.30, z_rot90.imag + 0.08, r"$i z_1$", fontsize=10.5, fontweight="bold", color=PALETTE["green"])
    ax1.text(z1_conj.real + 0.08, z1_conj.imag - 0.14, r"$\bar{z}_1$", fontsize=10.5, fontweight="bold", color=PALETTE["purple"])

    ax1.text(0.70, 0.11, rf"$\theta_1={Z1_DEG:.0f}^\circ$", fontsize=8.4, color=PALETTE["blue"], fontweight="bold")
    ax1.text(0.45, 0.68, rf"$\theta_1+\theta_2$", ha="center", va="center", fontsize=8.2, color=PALETTE["red"], fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.82))
    ax1.text(-0.34, 0.90, r"$+90^\circ$", fontsize=8.6, color=PALETTE["green"], fontweight="bold")

    ax1.text(
        -1.65, -0.98,
        "乘法几何铁律：\n"
        r"$|z_1 z_2| = |z_1|\,|z_2|$（模相乘）" + "\n" +
        r"$\arg(z_1 z_2) = \theta_1 + \theta_2$（角相加）",
        fontsize=8.6, color=PALETTE["dark"], linespacing=1.42,
        bbox=dict(boxstyle="round,pad=0.34", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.95)
    )

    ax1.set_aspect("equal", adjustable="box")
    ax1.set_xlim(-1.75, 2.05)
    ax1.set_ylim(-1.22, 2.68)
    ax1.set_xlabel(r"实轴 $\mathrm{Re}(z)$")
    ax1.set_ylabel(r"虚轴 $\mathrm{Im}(z)$")
    ax1.set_title("复平面上的乘法（旋转+缩放）、乘 $i$ 与共轭翻转", fontsize=11.4, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=8.0, framealpha=0.94)

    # ---------- 右图：n 次单位根正多边形 ----------
    n = N_ROOTS
    ks = np.arange(n)
    angles = 2.0 * np.pi * ks / n
    roots = np.exp(1j * angles)

    ax2.axhline(0.0, color=PALETTE["gray"], linewidth=0.9, zorder=1)
    ax2.axvline(0.0, color=PALETTE["gray"], linewidth=0.9, zorder=1)
    ax2.plot(np.cos(t_circ), np.sin(t_circ), color=PALETTE["blue"], linestyle="--", linewidth=1.6, alpha=0.65,
             label="单位圆 $|z| = 1$")

    # 闭合正 n 边形与淡填充
    poly_x = np.append(roots.real, roots.real[0])
    poly_y = np.append(roots.imag, roots.imag[0])
    ax2.fill(poly_x, poly_y, color=PALETTE["teal"], alpha=0.12, zorder=2)
    ax2.plot(poly_x, poly_y, color=PALETTE["teal"], linewidth=2.1, zorder=3, label=rf"正 ${n}$ 边形（$z^{n} = 1$ 的全部解）")

    # 绘制从原点出发的径向向量与顶点标签
    for k, r in zip(ks, roots):
        col = PALETTE["red"] if k == 1 else PALETTE["blue"]
        lw = 2.3 if k == 1 else 1.4
        ax2.annotate("", xy=(r.real, r.imag), xytext=(0.0, 0.0),
                     arrowprops=dict(arrowstyle="-|>,head_length=0.48,head_width=0.25", color=col, lw=lw, alpha=0.9), zorder=4)
        ax2.scatter([r.real], [r.imag], color=col, s=56 if k == 1 else 44, edgecolor="white", linewidth=1.0, zorder=6)

        # 外推半径摆放顶点公式标签，杜绝与圆周重叠
        r_lbl = 1.24 if k == 0 else (1.22 if n <= 8 else 1.25)
        lx, ly = r_lbl * np.cos(angles[k]), r_lbl * np.sin(angles[k])
        if k == 0:
            lbl_txt = rf"$\omega_{{{n}}}^0 = 1$"
            lx += 0.05
        elif k == 1:
            lbl_txt = rf"$\omega_{{{n}}} = e^{{i\frac{{2\pi}}{{{n}}}}}$"
            lx += 0.14
        else:
            lbl_txt = rf"$\omega_{{{n}}}^{{{k}}}$"
        ax2.text(lx, ly, lbl_txt, ha="center", va="center",
                 fontsize=9.2 if k <= 1 else 8.8, fontweight="bold",
                 color=PALETTE["red"] if k == 1 else PALETTE["dark"])

    # 标出步进角 2π/n
    ax2.add_patch(Arc((0, 0), 0.56, 0.56, angle=0, theta1=0, theta2=360.0 / n, color=PALETTE["red"], lw=1.8))
    mid_ang = np.pi / n
    ax2.text(0.45 * np.cos(mid_ang), 0.45 * np.sin(mid_ang), rf"$\frac{{2\pi}}{{{n}}}$",
             ha="center", va="center", fontsize=8.8, color=PALETTE["red"], fontweight="bold")

    # 中心原点与正交求和归零提示盒
    ax2.scatter([0.0], [0.0], color=PALETTE["dark"], s=38, zorder=7)
    ax2.text(
        0.0, -1.52,
        rf"对称重心在原点：$\sum_{{k=0}}^{{{n-1}}} \omega_{{{n}}}^k = 0$（向量完美抵消！）",
        ha="center", va="center", fontsize=9.0, fontweight="bold", color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.34", facecolor="#f0f6fc", edgecolor=PALETTE["blue"], alpha=0.95)
    )

    ax2.set_aspect("equal", adjustable="box")
    ax2.set_xlim(-1.55, 1.72)
    ax2.set_ylim(-1.75, 1.52)
    ax2.set_xlabel(r"实轴 $\mathrm{Re}(z)$")
    ax2.set_ylabel(r"虚轴 $\mathrm{Im}(z)$")
    ax2.set_title(rf"${n}$ 次单位根：单位圆上均匀分布的正 ${n}$ 边形", fontsize=11.4, fontweight="bold")
    ax2.legend(loc="upper left", fontsize=8.2, framealpha=0.94)

    fig.suptitle("第 04 章核心直觉（一）：复数乘法的旋转缩放几何与 n 次单位根对称性", fontsize=13.8, fontweight="bold", y=1.00)
    fig.tight_layout()
    save_fig(fig, "ch04_complex_rotation_and_roots.png")
    plt.close(fig)


def plot_trig_vs_hyperbolic() -> None:
    """绘制图 2：单位圆 vs 等轴双曲线等面积扇形源头 + 双曲与三角函数曲线形态对照。"""
    apply_style()
    fig = plt.figure(figsize=(14.2, 6.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.02, 1.12], wspace=0.22)

    # ---------- 左图：单位圆 x^2 + y^2 = 1 与等轴双曲线 x^2 - y^2 = 1 等面积扇形 ----------
    ax_l = fig.add_subplot(gs[0])
    t0 = SECTOR_T0

    # 1. 单位圆及其扇形（参数 0 -> t0，面积 = t0/2）
    ang_full = np.linspace(0, 2 * np.pi, 400)
    ax_l.plot(np.cos(ang_full), np.sin(ang_full), color=PALETTE["blue"], linewidth=2.2, label=r"单位圆 $x^2 + y^2 = 1$")

    ang_sec = np.linspace(0, t0, 120)
    cir_x = np.concatenate([[0.0], np.cos(ang_sec), [0.0]])
    cir_y = np.concatenate([[0.0], np.sin(ang_sec), [0.0]])
    ax_l.fill(cir_x, cir_y, color=PALETTE["blue"], alpha=0.20, label=rf"圆扇形面积 $= t_0/2 = {t0/2:.2f}$")

    # 2. 等轴双曲线右支及其双曲扇形（参数 0 -> t0，面积严格等于 t0/2！）
    t_hyp = np.linspace(-1.45, 1.45, 300)
    ax_l.plot(np.cosh(t_hyp), np.sinh(t_hyp), color=PALETTE["orange"], linewidth=2.3, label=r"单位双曲线 $x^2 - y^2 = 1$")
    # 双曲线渐近线 y = ±x
    x_asym = np.linspace(-1.4, 2.5, 100)
    ax_l.plot(x_asym, x_asym, color=PALETTE["gray"], linestyle="--", linewidth=1.1, alpha=0.65, label=r"渐近线 $y = \pm x$")
    ax_l.plot(x_asym, -x_asym, color=PALETTE["gray"], linestyle="--", linewidth=1.1, alpha=0.65)

    t_sec = np.linspace(0, t0, 120)
    hyp_x = np.concatenate([[0.0], np.cosh(t_sec), [0.0]])
    hyp_y = np.concatenate([[0.0], np.sinh(t_sec), [0.0]])
    ax_l.fill(hyp_x, hyp_y, color=PALETTE["orange"], alpha=0.22, label=rf"双曲扇形面积 $= t_0/2 = {t0/2:.2f}$")

    # 标出两个参数点 P_cir 与 P_hyp 及其投影虚线
    px_c, py_c = np.cos(t0), np.sin(t0)
    px_h, py_h = np.cosh(t0), np.sinh(t0)
    ax_l.plot([0, px_c], [0, py_c], color=PALETTE["blue"], linewidth=1.8)
    ax_l.plot([0, px_h], [0, py_h], color=PALETTE["orange"], linewidth=1.8)
    ax_l.plot([px_c, px_c], [0, py_c], color=PALETTE["blue"], linestyle=":", linewidth=1.4)
    ax_l.plot([px_h, px_h], [0, py_h], color=PALETTE["orange"], linestyle=":", linewidth=1.4)
    ax_l.scatter([px_c], [py_c], color=PALETTE["blue"], s=65, zorder=6)
    ax_l.scatter([px_h], [py_h], color=PALETTE["orange"], s=65, zorder=6)

    ax_l.annotate(
        rf"$(\cos t_0, \sin t_0)$" + "\n" + rf"$= ({px_c:.2f}, {py_c:.2f})$",
        xy=(px_c, py_c), xytext=(-1.18, 1.38),
        arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.5),
        fontsize=8.7, fontweight="bold", color=PALETTE["blue"],
        bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor=PALETTE["blue"], alpha=0.95)
    )
    ax_l.annotate(
        rf"$(\cosh t_0, \sinh t_0)$" + "\n" + rf"$= ({px_h:.2f}, {py_h:.2f})$",
        xy=(px_h, py_h), xytext=(1.15, 1.72),
        arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.5),
        fontsize=8.7, fontweight="bold", color=PALETTE["orange"],
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#fffaf0", edgecolor=PALETTE["orange"], alpha=0.95)
    )

    ax_l.axhline(0.0, color=PALETTE["dark"], linewidth=0.9, zorder=1)
    ax_l.axvline(0.0, color=PALETTE["dark"], linewidth=0.9, zorder=1)
    ax_l.set_aspect("equal", adjustable="box")
    ax_l.set_xlim(-1.35, 2.55)
    ax_l.set_ylim(-1.65, 2.25)
    ax_l.set_xlabel("$x$")
    ax_l.set_ylabel("$y$")
    ax_l.set_title(rf"几何同源性（$t_0 = {t0:.1f}$）：圆扇形与双曲扇形面积同为 $t_0/2$", fontsize=11.1, fontweight="bold")
    ax_l.legend(loc="lower left", fontsize=8.0, framealpha=0.94)

    # ---------- 右图：上下双栏，上栏展示 cosh/sinh 指数分解，下栏展示 tanh vs sin/cos ----------
    right_gs = gs[1].subgridspec(2, 1, hspace=0.34)
    xs = np.linspace(-X_PLOT_LIM, X_PLOT_LIM, 400)

    # 右上：cosh(x) 与 sinh(x) 及其指数渐近骨架
    ax_rt = fig.add_subplot(right_gs[0])
    ax_rt.plot(xs, np.cosh(xs), color=PALETTE["orange"], linewidth=2.4, label=r"$\cosh x = \frac{e^x + e^{-x}}{2}$（偶函数，最小值 $1$）")
    ax_rt.plot(xs, np.sinh(xs), color=PALETTE["blue"], linewidth=2.4, label=r"$\sinh x = \frac{e^x - e^{-x}}{2}$（奇函数，单调递增）")
    ax_rt.plot(xs, 0.5 * np.exp(xs), color=PALETTE["gray"], linestyle="--", linewidth=1.3, alpha=0.75, label=r"指数渐近线 $\pm\frac{1}{2}e^x$ 与 $\frac{1}{2}e^{-x}$")
    ax_rt.plot(xs, -0.5 * np.exp(-xs), color=PALETTE["gray"], linestyle="--", linewidth=1.3, alpha=0.75)
    ax_rt.plot(xs, 0.5 * np.exp(-xs), color=PALETTE["gray"], linestyle=":", linewidth=1.2, alpha=0.65)
    ax_rt.axhline(0.0, color=PALETTE["dark"], linewidth=0.8)
    ax_rt.axvline(0.0, color=PALETTE["dark"], linewidth=0.8)
    ax_rt.scatter([0.0, 0.0], [1.0, 0.0], color=[PALETTE["orange"], PALETTE["blue"]], s=48, zorder=5)
    ax_rt.set_xlim(-X_PLOT_LIM, X_PLOT_LIM)
    ax_rt.set_ylim(-6.5, 8.2)
    ax_rt.set_ylabel("函数值")
    ax_rt.set_title(r"指数分解视角：$e^x = \cosh x + \sinh x$（偶部 + 奇部）", fontsize=11.0, fontweight="bold")
    ax_rt.legend(loc="upper center", fontsize=8.0, framealpha=0.94)

    # 右下：tanh(x)（平滑饱和）vs sin(x), cos(x)（周期震荡）
    ax_rb = fig.add_subplot(right_gs[1])
    ax_rb.plot(xs, np.tanh(xs), color=PALETTE["red"], linewidth=2.5, label=r"$\tanh x = \frac{e^x - e^{-x}}{e^x + e^{-x}}$（单调平滑饱和至 $\pm 1$）")
    ax_rb.plot(xs, np.sin(xs), color=PALETTE["teal"], linestyle="--", linewidth=1.9, label=r"$\sin x = \frac{e^{ix} - e^{-ix}}{2i}$（周期震荡）")
    ax_rb.plot(xs, np.cos(xs), color=PALETTE["purple"], linestyle=":", linewidth=2.0, label=r"$\cos x = \frac{e^{ix} + e^{-ix}}{2}$（周期震荡）")
    ax_rb.axhline(1.0, color=PALETTE["red"], linestyle=":", linewidth=1.1, alpha=0.65)
    ax_rb.axhline(-1.0, color=PALETTE["red"], linestyle=":", linewidth=1.1, alpha=0.65)
    ax_rb.axhline(0.0, color=PALETTE["dark"], linewidth=0.8)
    ax_rb.axvline(0.0, color=PALETTE["dark"], linewidth=0.8)
    ax_rb.set_xlim(-X_PLOT_LIM, X_PLOT_LIM)
    ax_rb.set_ylim(-1.42, 1.55)
    ax_rb.set_xlabel("$x$")
    ax_rb.set_ylabel("函数值")
    ax_rb.set_title(r"实指数 $\tanh x$（有界饱和）vs 虚指数 $\sin x, \cos x$（周期震荡）", fontsize=11.0, fontweight="bold")
    ax_rb.legend(loc="lower right", fontsize=8.0, ncol=1, framealpha=0.94)

    fig.suptitle("第 04 章核心直觉（二）：单位圆与双曲线的几何同源性及双曲/三角函数对照", fontsize=13.8, fontweight="bold", y=0.99)
    save_fig(fig, "ch04_trig_vs_hyperbolic.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_complex_rotation_and_roots()
    plot_trig_vs_hyperbolic()
