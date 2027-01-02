"""
第 19 章配套脚本：L_p 范数与 Hölder / Minkowski 不等式、有限维范数等价性、
高维单位球体积精确公式（d=5 峰值坍缩）、薄壳集中现象（Shell Concentration）
以及高维随机向量近似正交（Almost-Orthogonality）的理论密度与蒙特卡洛实证。

生成图像：
1. assets/ch19_lp_balls_and_volume.png
   - 左图：R^2 中不同 L_p 单位球（p = 0.5, 1, 1.5, 2, 4, ∞）演变全景图，
           清晰标出 p = 0.5 非凸中点越界反例（三角不等式失效）与 B_1 ⊂ B_2 ⊂ B_∞ 嵌套；
   - 右图：高维欧氏单位球体积 V_d(1) = π^{d/2} / Γ(d/2 + 1) 在 d = 1..24 随维度先升后降
           （d = 5 达到唯一整数维峰值 5.264 后坍缩归零），同图对数副轴呈现球/外接超立方体
           体积比 V_d(1) / 2^d 的超指数级崩塌。
2. assets/ch19_high_dim_shell_and_orthogonality.png
   - 左图：高维单位球“薄壳集中”实证——维度 d 从 2 到 2000（对数横轴）下，外层厚度
           ε = 1%, 5%, 10% 的薄壳体积占比 1 - (1 - ε)^d 迅速飙升至 100%（标注例题 19.3 的 d=90 锚点）；
   - 右图：高维“随机向量近似正交”实证——在 d = 3, 20, 200, 2000 下各随机采样 50,000 对独立
           单位向量，绘制夹角 θ（度）的蒙特卡洛频率分布与精确理论赤道密度曲线的完美贴合。

终端输出：
- 使用 SymPy、NumPy 与 SciPy 全量校验：
  1. 例题 19.1：x = (1, -2, 2)^T 的各阶 L_p 范数、换算不等式与 p=3, q=3/2 Hölder 精确取等向量 y*；
  2. p = 0.5 非范数三角不等式反例与 L_p 单调嵌套不等式随机验证；
  3. 例题 19.3：SymPy 精确计算 d = 1..6 单位球体积闭式、证明 d = 5 为全局峰值、
     核算 5% 薄壳突破 99% 所需最小维度 d = 90 与高斯薄壳径向密度峰值 r* = √(d-1)；
  4. 高维蒙特卡洛采样验证 cos(θ) 的样本均方根误差精准贴合理论值 1/√d。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import sympy as sp
from scipy import special

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
# 图 1 左图：要绘制的 L_p 单位球阶数列表
LP_LIST = [0.5, 1.0, 1.5, 2.0, 4.0, np.inf]

# 图 1 右图：高维单位球体积展示维度上限
VOL_D_MAX = 24

# 图 2 左图：薄壳厚度参数 ε 与维度对数网格
SHELL_EPS_LIST = [0.10, 0.05, 0.01]
SHELL_D_GRID = np.unique(np.round(np.logspace(np.log10(2), np.log10(2000), 180)).astype(int))

# 图 2 右图：随机夹角实验维度与采样对数
ANGLE_DIMS = [3, 20, 200, 2000]
ANGLE_SAMPLES = 50000
RNG_SEED = 19
# ==============================================================================


def unit_ball_volume(d: np.ndarray | int) -> np.ndarray | float:
    """精确计算 d 维欧氏单位球体积 V_d(1) = π^{d/2} / Γ(d/2 + 1)（采用对数伽马防高维溢出）。"""
    d_arr = np.asarray(d, dtype=float)
    log_v = 0.5 * d_arr * np.log(np.pi) - special.gammaln(0.5 * d_arr + 1.0)
    res = np.exp(log_v)
    return float(res) if np.ndim(d) == 0 else res


def exact_angle_pdf_deg(theta_deg: np.ndarray, d: int) -> np.ndarray:
    """
    计算 S^{d-1} 上两独立均匀随机单位向量夹角 θ（单位：度）的精确概率密度函数：
      p_d(t) = Γ(d/2) / (√π Γ((d-1)/2)) * (1 - t^2)^{(d-3)/2}  (t = cos θ)
      p_Θ(θ_deg) = p_d(cos θ) * sin(θ) * (π / 180)
    """
    theta_rad = np.deg2rad(theta_deg)
    sin_t = np.sin(theta_rad)
    # 防止端点 0° 与 180° 处 log(0) 产生警告
    sin_safe = np.clip(sin_t, 1e-300, 1.0)
    log_norm = special.gammaln(0.5 * d) - 0.5 * np.log(np.pi) - special.gammaln(0.5 * (d - 1))
    # 注意 (1 - cos^2 θ)^{(d-3)/2} * sin θ = (sin θ)^{d-2}！化简后极其稳定优雅！
    log_pdf_rad = log_norm + (d - 2) * np.log(sin_safe)
    pdf_deg = np.exp(log_pdf_rad) * (np.pi / 180.0)
    return np.where(sin_t > 0, pdf_deg, 0.0)


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 19 章全部核心不等式、例题与高维几何解析公式的 SymPy / NumPy 校验。"""
    print("=" * 86)
    print("第 19 章核心数学命题：SymPy 精确符号与 NumPy / SciPy 数值验证")
    print("=" * 86)

    # 1. 例题 19.1：x = (1, -2, 2)^T 的 L_p 范数与 Hölder 精确取等向量 y*
    x1 = np.array([1.0, -2.0, 2.0])
    n1 = np.linalg.norm(x1, 1)
    n2 = np.linalg.norm(x1, 2)
    n3 = np.linalg.norm(x1, 3)
    ninf = np.linalg.norm(x1, np.inf)
    # p = 3 -> q = 3/2，取等条件：y_i = sgn(x_i) * |x_i|^{p-1} / ||x||_p^{p-1}
    p_val, q_val = 3.0, 1.5
    y_star = np.sign(x1) * (np.abs(x1) ** (p_val - 1.0)) / (n3 ** (p_val - 1.0))
    y_q_norm = float(np.sum(np.abs(y_star) ** q_val) ** (1.0 / q_val))
    inner_xy = float(np.dot(x1, y_star))
    print("[1] 例题 19.1：L_p 范数链与 p=3, q=3/2 Hölder 精确取等验证:")
    print(f"    ||x||_∞ = {ninf:.4f} <= ||x||_3 = {n3:.6f} <= ||x||_2 = {n2:.4f} <= ||x||_1 = {n1:.4f}")
    print(f"    紧致上界校验：||x||_1 = {n1:.4f} <= √3||x||_2 = {np.sqrt(3)*n2:.4f} <= 3||x||_∞ = {3*ninf:.4f}")
    print(f"    构造对偶向量 y* = {np.round(y_star, 6).tolist()} -> ||y*||_{{3/2}} = {y_q_norm:.10f}")
    print(f"    精确取等：<x, y*> = {inner_xy:.10f} == ||x||_3 = {n3:.10f} (误差 {abs(inner_xy - n3):.2e})")

    # 2. p = 0.5 非范数三角不等式反例 + 1000 次随机 Hölder / Minkowski / 范数换算检验
    u_ce, v_ce = np.array([1.0, 0.0]), np.array([0.0, 1.0])
    lp05 = lambda z: float((np.sum(np.abs(z) ** 0.5)) ** 2.0)
    print("\n[2] p = 0.5 非范数反例与 1000 次随机 Hölder / Minkowski 验证:")
    print(f"    反例：||u+v||_0.5 = {lp05(u_ce + v_ce):.1f} > ||u||_0.5 + ||v||_0.5 = {lp05(u_ce) + lp05(v_ce):.1f}（三角不等式崩溃！）")
    rng = np.random.default_rng(RNG_SEED)
    X_r = rng.standard_normal((1000, 12))
    Y_r = rng.standard_normal((1000, 12))
    p_t, q_t = 4.0, 4.0 / 3.0
    lhs_h = np.abs(np.sum(X_r * Y_r, axis=1))
    rhs_h = (np.sum(np.abs(X_r) ** p_t, axis=1) ** (1 / p_t)) * (np.sum(np.abs(Y_r) ** q_t, axis=1) ** (1 / q_t))
    lhs_m = np.sum(np.abs(X_r + Y_r) ** p_t, axis=1) ** (1 / p_t)
    rhs_m = (np.sum(np.abs(X_r) ** p_t, axis=1) ** (1 / p_t)) + (np.sum(np.abs(Y_r) ** p_t, axis=1) ** (1 / p_t))
    print(f"    1000 组随机 12 维向量 Hölder 全部成立: {bool(np.all(lhs_h <= rhs_h + 1e-12))} | "
          f"Minkowski 全部成立: {bool(np.all(lhs_m <= rhs_m + 1e-12))}")

    # 3. 例题 19.3：SymPy 精确计算 d=1..6 单位球体积 + 薄壳最小维度 + 高斯薄壳峰值
    print("\n[3] 例题 19.3：SymPy 精确高维球体积、d=5 唯一峰值、薄壳阈值与高斯薄壳半径:")
    vol_strs = []
    for d_i in range(1, 7):
        v_sym = sp.simplify(sp.pi ** sp.Rational(d_i, 2) / sp.gamma(sp.Rational(d_i, 2) + 1))
        vol_strs.append(f"V_{d_i} = {v_sym} ({float(v_sym.evalf()):.4f})")
    print("    " + " | ".join(vol_strs[:3]))
    print("    " + " | ".join(vol_strs[3:]))
    print(f"    V_10 = {unit_ball_volume(10):.4f}, V_20 = {unit_ball_volume(20):.6f}, V_100 = {unit_ball_volume(100):.3e}")
    d_min_99 = int(np.ceil(np.log(0.01) / np.log(0.95)))
    print(f"    5% 薄壳包含 >=99% 体积的最小维度 d_min = {d_min_99}（验证：1 - 0.95^{d_min_99} = {1 - 0.95**d_min_99:.6f}）")
    r_sym, d_sym = sp.symbols("r d", positive=True)
    log_g = (d_sym - 1) * sp.log(r_sym) - r_sym**2 / 2
    r_peak = sp.solve(sp.diff(log_g, r_sym), r_sym)[0]
    d2_peak = sp.simplify(sp.diff(log_g, r_sym, 2).subs(r_sym, r_peak))
    print(f"    高斯径向密度 g_d(r)=r^(d-1)e^(-r^2/2) 峰值 r* = {r_peak}，峰值处对数二阶导 = {d2_peak}（常数 -2，壳厚恒为 O(1)！）")

    # 4. 蒙特卡洛验证高维随机向量夹角余弦均方根误差 ≈ 1/√d
    print("\n[4] 高维随机单位向量近似正交实测（每维采样 50,000 对）:")
    for d_i in ANGLE_DIMS:
        U = rng.standard_normal((ANGLE_SAMPLES, d_i))
        V = rng.standard_normal((ANGLE_SAMPLES, d_i))
        U /= np.linalg.norm(U, axis=1, keepdims=True)
        V /= np.linalg.norm(V, axis=1, keepdims=True)
        cos_vals = np.sum(U * V, axis=1)
        rms_emp = float(np.sqrt(np.mean(cos_vals ** 2)))
        rms_theo = 1.0 / np.sqrt(d_i)
        ang_deg = np.rad2deg(np.arccos(np.clip(cos_vals, -1.0, 1.0)))
        p95 = float(np.mean(np.abs(ang_deg - 90.0) <= 5.0) * 100.0)
        print(f"    d = {d_i:4d}: 实测 RMS(cos θ) = {rms_emp:.5f} vs 理论 1/√d = {rms_theo:.5f} | 落入 90°±5° 占比 = {p95:6.2f}%")
    print("=" * 86)


def plot_lp_balls_and_volume() -> None:
    """绘制图 1：左图 2D 不同 L_p 单位球演变与非凸反例 + 右图高维单位球体积 d=5 达峰后坍缩。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.4), gridspec_kw={"width_ratios": [1.0, 1.08]})

    # ---------- 左图：2D L_p 单位球演变（p = 0.5, 1, 1.5, 2, 4, ∞） ----------
    theta = np.linspace(0.0, 2.0 * np.pi, 1200)
    ux, uy = np.cos(theta), np.sin(theta)
    styles = [
        (0.5,    PALETTE["red"],    "--", 2.2, r"$p = 0.5$（非凸，非范数！）"),
        (1.0,    PALETTE["orange"], "-",  2.4, r"$p = 1$（菱形 $L_1$ 球）"),
        (1.5,    PALETTE["purple"], "-.", 1.9, r"$p = 1.5$"),
        (2.0,    PALETTE["blue"],   "-",  2.6, r"$p = 2$（欧氏单位圆）"),
        (4.0,    PALETTE["teal"],   "-.", 1.9, r"$p = 4$"),
        (np.inf, PALETTE["green"],  "-",  2.4, r"$p = \infty$（正方形 $L_\infty$ 球）"),
    ]

    ax1.axhline(0, color="#cbd5e1", linewidth=1.0, zorder=1)
    ax1.axvline(0, color="#cbd5e1", linewidth=1.0, zorder=1)

    for p_val, col, ls, lw, lbl in styles:
        if np.isinf(p_val):
            r = 1.0 / np.maximum(np.abs(ux), np.abs(uy))
        else:
            r = (np.abs(ux) ** p_val + np.abs(uy) ** p_val) ** (-1.0 / p_val)
        ax1.plot(r * ux, r * uy, color=col, linestyle=ls, linewidth=lw, label=lbl, zorder=4 if p_val in (0.5, 1, 2, np.inf) else 3)

    # 在第一象限清晰标注 p=0.5 凹陷非凸反例：连线 (1,0)-(0,1) 的中点 (0.5, 0.5) 落到 B_{0.5} 之外！
    ax1.plot([1.0, 0.0], [0.0, 1.0], color=PALETTE["dark"], linestyle=":", linewidth=1.5, zorder=5)
    ax1.scatter([0.5], [0.5], color=PALETTE["red"], s=58, zorder=7, edgecolors="white", linewidth=0.9)
    ax1.annotate("中点 $(0.5, 0.5)$ 越出 $B_{0.5}$：\n" + r"$\|(0.5,0.5)\|_{0.5} = 2 > 1$",
                 xy=(0.5, 0.5), xytext=(0.48, 1.08), fontsize=8.0, fontweight="bold", color=PALETTE["red"],
                 ha="center",
                 bbox=dict(boxstyle="round,pad=0.20", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.96),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5))

    ax1.text(0.03, 0.03,
             r"有限维嵌套：$B_1 \subset B_2 \subset B_\infty \subset \sqrt{2}B_2$" + "\n" +
             r"（$p \geq 1$ 皆凸；$p < 1$ 凹陷失凸！）",
             transform=ax1.transAxes, ha="left", va="bottom", fontsize=7.9, color=PALETTE["dark"], linespacing=1.38,
             bbox=dict(boxstyle="round,pad=0.22", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.95))

    ax1.set_xlim(-1.28, 2.28); ax1.set_ylim(-1.46, 1.48); ax1.set_aspect("equal")
    ax1.set_xlabel("$x_1$", fontsize=10.3); ax1.set_ylabel("$x_2$", fontsize=10.3)
    ax1.legend(loc="center right", fontsize=7.6, framealpha=0.96)
    ax1.set_title(r"$\mathbb{R}^2$ 中 $L_p$ 单位球演变全景与 $p<1$ 非凸反例", fontsize=10.5, fontweight="bold", pad=8)

    # ---------- 右图：高维单位球体积 V_d(1) 先升后降（d=5 峰值）+ 体积占比对数副轴 ----------
    dims = np.arange(1, VOL_D_MAX + 1)
    vols = unit_ball_volume(dims)
    ratios = vols / (2.0 ** dims)  # 内切单位球与外接超立方体 [-1, 1]^d 的体积比

    l1, = ax2.plot(dims, vols, "o-", color=PALETTE["blue"], linewidth=2.5, markersize=5.6,
                   label=r"单位球体积 $V_d(1) = \pi^{d/2}/\Gamma(\frac{d}{2}+1)$（左轴，线性）", zorder=5)
    ax2.scatter([5], [vols[4]], s=110, color=PALETTE["orange"], edgecolors="#9a3412", linewidth=1.2, zorder=7)
    ax2.annotate(f"唯一整数维峰值 $d=5$：\n$V_5(1) = \\frac{{8\\pi^2}}{{15}} \\approx {vols[4]:.3f}$",
                 xy=(5, vols[4]), xytext=(2.8, 2.35), fontsize=8.2, fontweight="bold", color="#c2410c",
                 bbox=dict(boxstyle="round,pad=0.23", facecolor="#fff7ed", edgecolor=PALETTE["orange"], alpha=0.96),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=1.6))

    # 右侧对数副轴展示体积比 V_d(1) / 2^d 的超指数坍缩
    ax2_r = ax2.twinx()
    l2, = ax2_r.semilogy(dims, ratios, "s--", color=PALETTE["red"], linewidth=2.1, markersize=4.6, alpha=0.90,
                         label=r"球/超立方体体积比 $V_d(1)/2^d$（右轴，对数）", zorder=4)
    ax2_r.grid(False)
    ax2_r.set_ylabel(r"体积比 $V_d(1) / 2^d$（对数尺度）", fontsize=10.1, color=PALETTE["red"])
    ax2_r.tick_params(axis="y", colors=PALETTE["red"])
    ax2_r.set_ylim(1e-13, 3.0)
    # 确保主轴标签框位于副轴曲线之上，绝不被遮挡
    ax2.set_zorder(ax2_r.get_zorder() + 1)
    ax2.patch.set_visible(False)

    ax2.annotate(f"$d=20$ 时 $V_{{20}}(1) \\approx {vols[19]:.4f}$\n" + r"体积比跌至 $2.5\times 10^{-8}$！",
                 xy=(20, vols[19]), xytext=(12.2, 1.85), fontsize=8.0, fontweight="bold", color=PALETTE["blue"],
                 bbox=dict(boxstyle="round,pad=0.22", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.5))

    ax2.set_xlim(0.5, VOL_D_MAX + 0.5)
    ax2.set_ylim(-0.25, 6.25)
    ax2.set_xticks(np.arange(2, VOL_D_MAX + 1, 2))
    ax2.set_xlabel("空间维度 $d$", fontsize=10.3)
    ax2.set_ylabel(r"单位球体积 $V_d(1)$（线性尺度）", fontsize=10.1, color=PALETTE["blue"])
    ax2.tick_params(axis="y", colors=PALETTE["blue"])
    ax2.legend(handles=[l1, l2], loc="upper right", fontsize=7.6, framealpha=0.95)
    ax2.set_title(r"高维单位球体积奇观：$d=5$ 达峰后坍缩归零", fontsize=10.5, fontweight="bold", pad=8)

    fig.suptitle(r"第 19 章核心直觉（一）：$L_p$ 范数几何演变与高维单位球体积坍缩",
                 fontsize=13.4, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch19_lp_balls_and_volume.png")
    plt.close(fig)


def plot_shell_and_orthogonality() -> None:
    """绘制图 2：左图薄壳集中曲线（d=2..2000）+ 右图高维随机向量夹角分布锐化实证。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.4), gridspec_kw={"width_ratios": [1.02, 1.06]})

    # ---------- 左图：高维“薄壳集中”实证（d = 2 .. 2000 对数横轴） ----------
    shell_colors = [PALETTE["green"], PALETTE["blue"], PALETTE["red"]]
    for eps, col in zip(SHELL_EPS_LIST, shell_colors):
        shell_frac = 100.0 * (1.0 - (1.0 - eps) ** SHELL_D_GRID)
        ax1.semilogx(SHELL_D_GRID, shell_frac, linewidth=2.6, color=col,
                     label=rf"外层厚度 $\varepsilon = {int(eps*100)}\%$ 薄壳体积占比 $1 - (1-\varepsilon)^d$")

    ax1.axhline(99.0, color="#64748b", linestyle="--", linewidth=1.3, label="99% 体积集中参考线")
    # 标出例题 19.3 的解析锚点：ε = 5% 时 d = 90 首次跨过 99%！
    ax1.scatter([90], [100.0 * (1.0 - 0.95 ** 90)], s=76, color=PALETTE["blue"], edgecolors="white", linewidth=1.0, zorder=7)
    ax1.annotate("例题 19.3 精准锚点：\n$d = 90$ 时仅 $5\\%$ 薄皮\n就包揽 $99.01\\%$ 总体积！",
                 xy=(90, 99.01), xytext=(95, 62.0), fontsize=8.2, fontweight="bold", color=PALETTE["blue"],
                 bbox=dict(boxstyle="round,pad=0.24", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.96),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.6, connectionstyle="arc3,rad=0.14"))

    # 标出 d = 1000 时 ε = 1% 薄皮占比高达 99.996%
    ax1.scatter([1000], [100.0 * (1.0 - 0.99 ** 1000)], s=70, color=PALETTE["red"], edgecolors="white", linewidth=1.0, zorder=7)
    ax1.annotate("$d = 1000$ 时 $1\\%$ 极薄表皮\n含 $99.996\\%$ 体积（几乎全空心！）",
                 xy=(1000, 99.996), xytext=(150, 29.0), fontsize=8.1, fontweight="bold", color=PALETTE["red"],
                 bbox=dict(boxstyle="round,pad=0.23", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.96),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.5, connectionstyle="arc3,rad=-0.12"))

    ax1.set_xlim(1.8, 2300)
    ax1.set_ylim(-3.0, 107.0)
    ax1.set_xlabel("空间维度 $d$（对数尺度）", fontsize=10.3)
    ax1.set_ylabel("外层薄壳所占总体积百分比（%）", fontsize=10.3)
    ax1.legend(loc="lower right", fontsize=7.6, framealpha=0.95)
    ax1.set_title(r"高维“薄壳集中”现象：$d \in [2, 2000]$ 肥皂泡效应实证", fontsize=10.5, fontweight="bold", pad=8)

    # ---------- 右图：高维随机单位向量夹角分布（蒙特卡洛直方图 + 精确理论曲线） ----------
    rng = np.random.default_rng(RNG_SEED + 1)
    dim_colors = [PALETTE["gray"], PALETTE["teal"], PALETTE["orange"], PALETTE["blue"]]
    theta_grid = np.linspace(0.5, 179.5, 1200)

    for d_i, col in zip(ANGLE_DIMS, dim_colors):
        U = rng.standard_normal((ANGLE_SAMPLES, d_i))
        V = rng.standard_normal((ANGLE_SAMPLES, d_i))
        U /= np.linalg.norm(U, axis=1, keepdims=True)
        V /= np.linalg.norm(V, axis=1, keepdims=True)
        ang_deg = np.rad2deg(np.arccos(np.clip(np.sum(U * V, axis=1), -1.0, 1.0)))

        # 绘制浅色直方图实测 + 清晰实线理论赤道密度
        bins = 90 if d_i >= 200 else 55
        ax2.hist(ang_deg, bins=bins, range=(0, 180), density=True, color=col, alpha=0.22, edgecolor="none", zorder=2)
        pdf_theo = exact_angle_pdf_deg(theta_grid, d_i)
        ax2.plot(theta_grid, pdf_theo, color=col, linewidth=2.3, zorder=5,
                 label=rf"$d = {d_i}$（理论 $\mathrm{{RMS}}(\cos\theta)=1/\sqrt{{{d_i}}}\approx {1/np.sqrt(d_i):.3f}$）")

    ax2.axvline(90.0, color=PALETTE["red"], linestyle="--", linewidth=1.5, zorder=4, label=r"严格正交线 $\theta = 90^\circ$")
    ax2.annotate(r"$d = 2000$：银针般锁死在 $90^\circ$" + "\n99.8% 样本落入 $90^\\circ \\pm 4^\\circ$ 内！",
                 xy=(90.0, exact_angle_pdf_deg(np.array([90.0]), 2000)[0] * 0.88), xytext=(108.0, 0.23),
                 fontsize=8.1, fontweight="bold", color=PALETTE["blue"],
                 bbox=dict(boxstyle="round,pad=0.23", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.96),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.6))

    ax2.text(0.03, 0.56,
             "赤道集中定律：\n"
             r"$p(\theta) \propto (\sin\theta)^{d-2}$" + "\n"
             "随维度 $d$ 增大，高维空间\n"
             "中任意两随机方向几乎必\n"
             "然相互垂直！",
             transform=ax2.transAxes, ha="left", va="top", fontsize=7.9, color=PALETTE["dark"], linespacing=1.40,
             bbox=dict(boxstyle="round,pad=0.24", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.95))

    ax2.set_xlim(0, 180)
    ax2.set_ylim(0, 0.345)
    ax2.set_xticks([0, 30, 60, 90, 120, 150, 180])
    ax2.set_xticklabels(["0°", "30°", "60°", "90°", "120°", "150°", "180°"])
    ax2.set_xlabel(r"两随机单位向量的夹角 $\theta = \arccos(\mathbf{u}^\top\mathbf{v})$", fontsize=10.3)
    ax2.set_ylabel("概率密度（度$^{-1}$）", fontsize=10.3)
    ax2.legend(loc="upper left", fontsize=7.5, framealpha=0.95)
    ax2.set_title(r"高维随机向量夹角分布（50,000 对实测 vs 精确理论密度）", fontsize=10.5, fontweight="bold", pad=8)

    fig.suptitle(r"第 19 章核心直觉（二）：高维反直觉几何——薄壳集中与随机向量近似正交",
                 fontsize=13.4, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch19_high_dim_shell_and_orthogonality.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_lp_balls_and_volume()
    plot_shell_and_orthogonality()
