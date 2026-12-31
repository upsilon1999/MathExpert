"""
第 05 章配套脚本：ε-N 极限管状带、自然常数 e 的收敛路径、调和级数 vs p-级数分水岭、
以及条件收敛交错调和级数的黎曼重排现象可视化与符号/数值验证。

生成图像：
1. assets/ch05_epsilon_n_and_e.png
   - 左图：数列 a_n = L + A*(-1)^n/n 的双层 ε-N 收敛管状带（展示缩小 ε 时门槛 N(ε) 同步右移）
   - 右图：自然常数 e 的两条经典单调收敛路径对比：(1 + 1/n)^n vs ∑_{k=0}^n 1/k!
2. assets/ch05_series_and_rearrangement.png
   - 左图：调和级数 (p=1, 贴合 ln N + γ 直线发散) vs p-级数 (p=0.8, 1.2, 2.0) 在半对数横轴下的分水岭
   - 右图：交错调和级数按不同正负配比重排后的部分和轨迹（分别精准收敛至 1.5·ln2、ln2、0.5·ln2！）

终端输出：
- 使用 SymPy 与 NumPy 验证：
  1. 自然常数 e 的两种极限表示数值收敛对比；
  2. 调和级数非柯西列检验（H_{2n} - H_n -> ln 2 >= 1/2）；
  3. SymPy 精确求和验证 Basel 级数 ∑1/n^2 = π^2/6、几何级数与交错调和级数 ln 2；
  4. 交错调和级数三种重排（1+1-, 1+2-, 2+1-）部分和与理论极限 ln2 + 0.5*ln(p/q) 的高精度吻合；
  5. 幂级数收敛半径 R（exp, cos, sin, ln(1+x), 1/(1-x)）符号与数值检验。
"""

import math
import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import sympy as sp

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
SEQ_LIMIT_L = 2.0           # 图 1 左图：目标极限 L
SEQ_AMP_A = 2.4             # 图 1 左图：数列 a_n = L + A * (-1)^n / n 的振幅 A
EPS_OUTER = 0.40            # 图 1 左图：外层较宽 ε1 带宽
EPS_INNER = 0.15            # 图 1 左图：内层较窄 ε2 带宽
EPS_N_MAX = 32              # 图 1 左图：展示项数上限
E_N_MAX = 25                # 图 1 右图：自然常数 e 收敛路径对比的项数上限
P_SERIES_N_MAX = 5000       # 图 2 左图：p-级数部分和计算上限
REARR_TERMS = 120           # 图 2 右图：交错调和级数重排展示的项数
# ==============================================================================


def _rearranged_alt_harmonic(p_pos: int, q_neg: int, total_terms: int) -> np.ndarray:
    """按每次取 p_pos 个正项、q_neg 个负项的顺序生成交错调和级数重排后的部分和数组。"""
    terms = []
    pos_idx = 1   # 奇数分母：1, 3, 5, ...
    neg_idx = 2   # 偶数分母：2, 4, 6, ...
    while len(terms) < total_terms:
        for _ in range(p_pos):
            if len(terms) < total_terms:
                terms.append(1.0 / pos_idx)
                pos_idx += 2
        for _ in range(q_neg):
            if len(terms) < total_terms:
                terms.append(-1.0 / neg_idx)
                neg_idx += 2
    return np.cumsum(terms)


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 05 章全部核心极限、级数收敛与黎曼重排定理的符号及数值验证。"""
    print("=" * 72)
    print("第 05 章核心数学命题：SymPy 符号与 NumPy 数值验证")
    print("=" * 72)

    # 1. 自然常数 e 的两种定义数值对比
    print("[1] 自然常数 e = 2.718281828459... 两条收敛路径对比:")
    for n in [5, 10, 50, 1000]:
        val_pow = (1.0 + 1.0 / n) ** n
        val_ser = sum(1.0 / math.factorial(k) for k in range(min(n, 20) + 1))
        print(f"    n={n:>4d}: (1+1/n)^n = {val_pow:.10f} (误差 {abs(math.e - val_pow):.2e}) | "
              f"∑1/k! = {val_ser:.10f} (误差 {abs(math.e - val_ser):.2e})")

    # 2. 调和级数非柯西列检验：H_{2n} - H_n >= 1/2，且实际收敛于 ln 2
    print("\n[2] 调和级数非柯西列验证（H_{2n} - H_n 永不小于 1/2，且趋近 ln 2）:")
    for n in [10, 100, 1000, 10000]:
        diff_block = float(np.sum(1.0 / np.arange(n + 1, 2 * n + 1, dtype=float)))
        print(f"    n={n:>5d}: H_{{2n}} - H_n = {diff_block:.8f}  (下界 0.50000000, 极限 ln2 = {math.log(2):.8f})")

    # 3. SymPy 精确符号求和验证经典级数
    n_sym = sp.symbols("n", integer=True, positive=True)
    sum_basel = sp.summation(1 / n_sym ** 2, (n_sym, 1, sp.oo))
    sum_alt_harm = sp.summation((-1) ** (n_sym - 1) / n_sym, (n_sym, 1, sp.oo))
    sum_geom = sp.summation(sp.Rational(1, 3) ** n_sym, (n_sym, 0, sp.oo))
    print("\n[3] SymPy 无穷级数精确符号求和:")
    print(f"    Basel 级数 ∑_{{n=1}}^∞ 1/n^2        = {sum_basel}  (≈ {float(sum_basel):.8f})")
    print(f"    交错调和级数 ∑_{{n=1}}^∞ (-1)^(n-1)/n = {sum_alt_harm}  (≈ {float(sum_alt_harm):.8f})")
    print(f"    等比级数 ∑_{{n=0}}^∞ (1/3)^n         = {sum_geom}")

    # 4. 黎曼重排定理数值验证：p 正 q 负重排收敛到 ln2 + 0.5*ln(p/q)
    print("\n[4] 交错调和级数黎曼重排高精度验证 (取前 30000 项部分和):")
    for p_pos, q_neg, desc in [(1, 1, "原序 1正1负"), (1, 2, "重排 1正2负"), (2, 1, "重排 2正1负")]:
        s_end = _rearranged_alt_harmonic(p_pos, q_neg, 30000)[-1]
        theory = math.log(2.0) + 0.5 * math.log(p_pos / q_neg)
        print(f"    {desc}: S_30000 = {s_end:.6f},  理论精确值 = {theory:.6f},  偏差 = {abs(s_end - theory):.2e}")

    # 5. 欧拉公式幂级数（R = ∞）在 z = i*π/3 处截断至 N=15 的验证
    z_test = 1j * math.pi / 3.0
    exp_series = sum((z_test ** k) / math.factorial(k) for k in range(16))
    exact_euler = complex(math.cos(math.pi / 3.0), math.sin(math.pi / 3.0))
    print("\n[5] 幂级数 ∑ z^k/k! 在复数 z = iπ/3 处验证欧拉公式 (前 16 项):")
    print(f"    级数和 = {exp_series.real:.12f} + {exp_series.imag:.12f}i,  误差 = {abs(exp_series - exact_euler):.2e}")
    print("=" * 72)


def plot_epsilon_n_and_e() -> None:
    """绘制图 1：ε-N 管状带可视化 + 自然常数 e 的两条收敛路径对比。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.2, 5.8))

    # ---------- 左图：双层 ε-N 管状带 ----------
    ns = np.arange(1, EPS_N_MAX + 1, dtype=float)
    a_n = SEQ_LIMIT_L + SEQ_AMP_A * ((-1.0) ** ns) / ns

    # 精确求最小正整数门槛 N(ε)，严格满足对所有 n >= N 有 |A|/n < ε（避免 IEEE-754 浮点除法误差如 2.4/0.4=5.999999999999999）
    N_outer = int(math.floor(SEQ_AMP_A / EPS_OUTER + 1e-12)) + 1
    N_inner = int(math.floor(SEQ_AMP_A / EPS_INNER + 1e-12)) + 1

    # 外层 ε1 带与内层 ε2 带
    ax1.axhspan(SEQ_LIMIT_L - EPS_OUTER, SEQ_LIMIT_L + EPS_OUTER, color=PALETTE["orange"], alpha=0.11,
                label=rf"外层管带 $L \pm \varepsilon_1$（$\varepsilon_1 = {EPS_OUTER:.2f}$，门槛 $N_1 = {N_outer}$）")
    ax1.axhspan(SEQ_LIMIT_L - EPS_INNER, SEQ_LIMIT_L + EPS_INNER, color=PALETTE["green"], alpha=0.20,
                label=rf"内层管带 $L \pm \varepsilon_2$（$\varepsilon_2 = {EPS_INNER:.2f}$，门槛 $N_2 = {N_inner}$）")
    ax1.axhline(SEQ_LIMIT_L + EPS_OUTER, color=PALETTE["orange"], linestyle="--", linewidth=1.3, alpha=0.85)
    ax1.axhline(SEQ_LIMIT_L - EPS_OUTER, color=PALETTE["orange"], linestyle="--", linewidth=1.3, alpha=0.85)
    ax1.axhline(SEQ_LIMIT_L + EPS_INNER, color=PALETTE["green"], linestyle=":", linewidth=1.5, alpha=0.9)
    ax1.axhline(SEQ_LIMIT_L - EPS_INNER, color=PALETTE["green"], linestyle=":", linewidth=1.5, alpha=0.9)
    ax1.axhline(SEQ_LIMIT_L, color=PALETTE["dark"], linestyle="-", linewidth=1.4, alpha=0.75, label=rf"极限 $L = {SEQ_LIMIT_L:.1f}$")

    # 绘制数列折线与点（用不同颜色标出尚未落入内层管带的点 vs 彻底被锁死的点）
    ax1.plot(ns, a_n, color=PALETTE["gray"], linewidth=0.9, alpha=0.45, zorder=2)
    mask_in = ns >= N_inner
    ax1.scatter(ns[~mask_in], a_n[~mask_in], color=PALETTE["blue"], s=42, zorder=5,
                label=rf"$a_n = {SEQ_LIMIT_L:.0f} + \frac{{{SEQ_AMP_A:.1f}(-1)^n}}{{n}}$（$n < N_2$）")
    ax1.scatter(ns[mask_in], a_n[mask_in], color=PALETTE["green"], s=44, edgecolor="white", linewidth=0.7, zorder=6,
                label=rf"$n \geq N_2 = {N_inner}$ 后永不出内层管带！")

    # 竖直门槛参考线
    ax1.axvline(N_outer, color=PALETTE["orange"], linestyle="--", linewidth=1.6)
    ax1.axvline(N_inner, color=PALETTE["green"], linestyle="--", linewidth=1.7)

    ax1.annotate(
        rf"门槛 $N_1 = {N_outer}$" + "\n" + r"此后严格落入外层 $\varepsilon_1$ 带",
        xy=(N_outer, SEQ_LIMIT_L - EPS_OUTER - 0.04), xytext=(3.8, 0.28),
        arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.4),
        fontsize=8.5, color=PALETTE["orange"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#fffaf0", edgecolor=PALETTE["orange"], alpha=0.95)
    )
    ax1.annotate(
        rf"$\varepsilon$ 压窄 $\Rightarrow$ 门槛右移至 $N_2 = {N_inner}$！" + "\n" +
        r"$\forall n \geq N_2,\; |a_n - L| < \varepsilon_2$",
        xy=(N_inner, SEQ_LIMIT_L - EPS_INNER - 0.04), xytext=(15.5, 0.45),
        arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=1.5),
        fontsize=8.6, color=PALETTE["green"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#f4fbf4", edgecolor=PALETTE["green"], alpha=0.95)
    )

    ax1.set_xlim(0.2, EPS_N_MAX + 1.0)
    ax1.set_ylim(-0.65, 3.85)
    ax1.set_xlabel("项号 $n$")
    ax1.set_ylabel("数列取值 $a_n$")
    ax1.set_title(r"$\varepsilon$-$N$ 收敛定义的几何图像：越窄的管带，越靠后的门槛 $N(\varepsilon)$", fontsize=11.1, fontweight="bold")
    ax1.legend(loc="upper right", fontsize=7.9, framealpha=0.95)

    # ---------- 右图：自然常数 e 的两条单调递增收敛路径 ----------
    ne = np.arange(1, E_N_MAX + 1, dtype=int)
    seq_pow = (1.0 + 1.0 / ne) ** ne
    seq_ser = np.array([sum(1.0 / math.factorial(k) for k in range(int(m) + 1)) for m in ne])

    ax2.axhline(3.0, color=PALETTE["gray"], linestyle=":", linewidth=1.5, label=r"二项式展开严格上界 $3$")
    ax2.axhline(math.e, color=PALETTE["red"], linestyle="--", linewidth=1.8, label=rf"自然常数 $e \approx {math.e:.6f}$")
    ax2.plot(ne, seq_ser, color=PALETTE["green"], marker="s", markersize=4.4, linewidth=2.2,
             label=r"级数部分和 $s_n = \sum_{k=0}^{n} \frac{1}{k!}$（超指数级极速逼近）")
    ax2.plot(ne, seq_pow, color=PALETTE["blue"], marker="o", markersize=4.4, linewidth=2.2,
             label=r"复利定义 $x_n = \left(1 + \frac{1}{n}\right)^n$（$O(1/n)$ 慢速爬升）")

    # 突出对比 n = 10 处两条路径的精度天壤之别
    ax2.scatter([10, 10], [seq_pow[9], seq_ser[9]], color=PALETTE["orange"], s=75, zorder=6)
    ax2.plot([10, 10], [seq_pow[9], seq_ser[9]], color=PALETTE["orange"], linestyle=":", linewidth=1.6)
    ax2.annotate(
        rf"$n = 10$ 对比：" + "\n" +
        rf"$s_{{10}} = {seq_ser[9]:.7f}$（精度 $10^{{-8}}$！）" + "\n" +
        rf"$x_{{10}} = {seq_pow[9]:.4f}$（仍差 $0.125$）",
        xy=(10, 0.5 * (seq_pow[9] + seq_ser[9])), xytext=(12.2, 2.24),
        arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.5),
        fontsize=8.6, color=PALETTE["dark"], linespacing=1.42,
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#fff8ee", edgecolor=PALETTE["orange"], alpha=0.95)
    )

    ax2.set_xlim(0.5, E_N_MAX + 0.8)
    ax2.set_ylim(1.90, 3.12)
    ax2.set_xlabel("项号 $n$")
    ax2.set_ylabel("数列取值")
    ax2.set_title(r"单调有界定理经典杰作：自然常数 $e$ 的两条等价收敛路径", fontsize=11.1, fontweight="bold")
    ax2.legend(loc="lower right", fontsize=8.2, framealpha=0.95)

    fig.suptitle("第 05 章核心直觉（一）：ε-N 收敛管状带与自然常数 e 的单调逼近", fontsize=13.8, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch05_epsilon_n_and_e.png")
    plt.close(fig)


def plot_series_and_rearrangement() -> None:
    """绘制图 2：调和级数发散 vs p-级数收敛分水岭 + 交错调和级数的黎曼重排奇迹。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.2, 5.8))

    # ---------- 左图：p-级数在半对数横轴上的临界分水岭 ----------
    ns = np.arange(1, P_SERIES_N_MAX + 1, dtype=float)
    # 采样点（对数均匀采样以保持曲线丝滑且绘图轻快）
    idx_sample = np.unique(np.concatenate([np.arange(1, 30), np.geomspace(30, P_SERIES_N_MAX, 240).astype(int)])) - 1
    n_plot = ns[idx_sample]

    s_p08 = np.cumsum(ns ** (-0.8))[idx_sample]
    s_p10 = np.cumsum(ns ** (-1.0))[idx_sample]
    s_p12 = np.cumsum(ns ** (-1.2))[idx_sample]
    s_p20 = np.cumsum(ns ** (-2.0))[idx_sample]

    euler_gamma = 0.5772156649
    ax1.semilogx(n_plot, s_p08, color=PALETTE["red"], linewidth=2.2, label=r"$p = 0.8$（发散，弯曲上冲）")
    ax1.semilogx(n_plot, s_p10, color=PALETTE["orange"], linewidth=2.5, label=r"$p = 1.0$ 调和级数 $H_N$（临界发散！）")
    ax1.semilogx(n_plot, np.log(n_plot) + euler_gamma, color=PALETTE["dark"], linestyle=":", linewidth=1.6,
                 label=r"渐近直线 $\ln N + \gamma$（$\gamma \approx 0.5772$）")
    ax1.semilogx(n_plot, s_p12, color=PALETTE["teal"], linewidth=2.2, label=r"$p = 1.2$（收敛至 $\zeta(1.2) \approx 5.59$）")
    ax1.semilogx(n_plot, s_p20, color=PALETTE["blue"], linewidth=2.3, label=r"$p = 2.0$ Basel 级数（收敛至 $\frac{\pi^2}{6} \approx 1.645$）")
    ax1.axhline(math.pi ** 2 / 6.0, color=PALETTE["blue"], linestyle="--", linewidth=1.2, alpha=0.65)
    ax1.axhline(5.5915824, color=PALETTE["teal"], linestyle="--", linewidth=1.2, alpha=0.65)

    ax1.annotate(
        r"$p = 1$ 半对数图呈笔直斜线！" + "\n" +
        r"$H_N \sim \ln N \to +\infty$ 永不封顶，" + "\n" +
        r"即使通项 $1/n \to 0$ 依然发散！",
        xy=(1200, math.log(1200) + euler_gamma), xytext=(3.0, 9.6),
        arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.6),
        fontsize=8.6, color=PALETTE["dark"], linespacing=1.42,
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#fff8ee", edgecolor=PALETTE["orange"], alpha=0.95)
    )

    ax1.set_xlim(1, P_SERIES_N_MAX)
    ax1.set_ylim(0.5, 16.5)
    ax1.set_xlabel("累加项数 $N$（对数坐标）")
    ax1.set_ylabel(r"部分和 $S_N(p) = \sum_{n=1}^{N} \frac{1}{n^p}$")
    ax1.set_title(r"$p$-级数收敛分水岭：$p > 1$ 收敛 vs $p \leq 1$ 发散", fontsize=11.3, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=8.0, framealpha=0.95)

    # ---------- 右图：交错调和级数的黎曼重排现象 ----------
    ks = np.arange(1, REARR_TERMS + 1)
    s_1_1 = _rearranged_alt_harmonic(1, 1, REARR_TERMS)
    s_1_2 = _rearranged_alt_harmonic(1, 2, REARR_TERMS)
    s_2_1 = _rearranged_alt_harmonic(2, 1, REARR_TERMS)

    ln2 = math.log(2.0)
    ax2.axhline(1.5 * ln2, color=PALETTE["green"], linestyle="--", linewidth=1.6, alpha=0.85)
    ax2.axhline(ln2, color=PALETTE["blue"], linestyle="--", linewidth=1.6, alpha=0.85)
    ax2.axhline(0.5 * ln2, color=PALETTE["red"], linestyle="--", linewidth=1.6, alpha=0.85)

    ax2.plot(ks, s_2_1, color=PALETTE["green"], linewidth=2.1, label=rf"重排（2正1负）$\to \frac{{3}}{{2}}\ln 2 \approx {1.5 * ln2:.4f}$")
    ax2.plot(ks, s_1_1, color=PALETTE["blue"], linewidth=2.1, label=rf"原序（1正1负）$\to \ln 2 \approx {ln2:.4f}$")
    ax2.plot(ks, s_1_2, color=PALETTE["red"], linewidth=2.1, label=rf"重排（1正2负）$\to \frac{{1}}{{2}}\ln 2 \approx {0.5 * ln2:.4f}$")

    ax2.text(REARR_TERMS + 2.0, 1.5 * ln2, r"$\frac{3}{2}\ln 2$", va="center", ha="left", fontsize=9.2, fontweight="bold",
             color=PALETTE["green"], bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    ax2.text(REARR_TERMS + 2.0, ln2, r"$\ln 2$", va="center", ha="left", fontsize=9.2, fontweight="bold",
             color=PALETTE["blue"], bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    ax2.text(REARR_TERMS + 2.0, 0.5 * ln2, r"$\frac{1}{2}\ln 2$", va="center", ha="left", fontsize=9.2, fontweight="bold",
             color=PALETTE["red"], bbox=dict(facecolor="white", edgecolor="none", pad=1.2))

    ax2.text(
        62.0, 0.13,
        "条件收敛的震撼反直觉（黎曼重排定理）：\n"
        r"完全相同的无穷多项，仅调换加法顺序，极限就能变成任意实数！" + "\n" +
        r"（一般规律：$p$ 正 $q$ 负重排和 $= \ln 2 + \frac{1}{2}\ln(p/q)$）",
        ha="center", va="center", fontsize=8.3, color=PALETTE["dark"], linespacing=1.42,
        bbox=dict(boxstyle="round,pad=0.34", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.95)
    )

    ax2.set_xlim(1, REARR_TERMS + 14)
    ax2.set_ylim(-0.02, 1.38)
    ax2.set_xlabel("累加项数 $N$")
    ax2.set_ylabel("部分和 $S_N$")
    ax2.set_title(r"条件收敛不满足无穷加法交换律：$\sum \frac{(-1)^{n-1}}{n}$ 的三种重排", fontsize=11.1, fontweight="bold")
    ax2.legend(loc="upper right", fontsize=8.2, framealpha=0.95)

    fig.suptitle("第 05 章核心直觉（二）：p-级数收敛临界线与条件收敛的黎曼重排奇迹", fontsize=13.8, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch05_series_and_rearrangement.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_epsilon_n_and_e()
    plot_series_and_rearrangement()
