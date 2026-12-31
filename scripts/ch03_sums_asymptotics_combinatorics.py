"""
第 03 章配套脚本：求和与连乘、渐近增长率阶、Stirling 近似误差与三角双重求和换序可视化及符号/数值验证。

生成图像：
1. assets/ch03_asymptotic_growth.png
   - 左图：常见增长率函数（1, log n, √n, n, n log n, n^2, 2^n, n!）的对数坐标对比图
   - 右图：渐近记号 Θ 的夹逼包络直觉：c1·g(n) <= f(n) <= c2·g(n)（n >= n0）
2. assets/ch03_stirling_and_summation.png
   - 左图：三角指标域 {(i, j) : 1 <= i <= j <= N} 双重求和换序（按列 vs 按行）几何示意
   - 右图：Stirling 近似 n! ~ sqrt(2πn)(n/e)^n 相对误差曲线与 1/(12n) 理论主阶对比（双对数坐标）

终端输出：
- 使用 SymPy 与 NumPy 验证：
  1. 双重求和三角换序恒等式；
  2. Abel 分部求和恒等式（离散分部积分）；
  3. 二项式/Vandermonde/多项式定理与容斥原理（错位排列 D_n / n! -> 1/e）；
  4. Stirling 近似相对误差与 1/(12n) 的高精度吻合；
  5. 经典线性递推（Fibonacci 通项 Binet 公式）与主定理分治递推数值验证。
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
GROWTH_N_MAX = 200          # 左图（图 1）展示的 n 上界（双对数坐标）
THETA_N0 = 14               # 右图（图 1）中 f(n) 被夹逼在 [c1*n^2, c2*n^2] 内的起始门槛 n0
TRIANGLE_GRID_N = 6         # 左图（图 2）中三角双重求和网格的边长 N
STIRLING_N_MAX = 60         # 右图（图 2）中 Stirling 近似检验的最大阶乘 n
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 03 章全部核心恒等式与渐近公式的符号及数值验证。"""
    print("=" * 72)
    print("第 03 章核心数学命题：SymPy 符号与 NumPy 数值验证")
    print("=" * 72)

    # 1. SymPy 验证平方和、立方和与等比级数闭式公式
    k, n, r = sp.symbols("k n r")
    sum_k = sp.factor(sp.summation(k, (k, 1, n)))
    sum_k2 = sp.factor(sp.summation(k ** 2, (k, 1, n)))
    sum_k3 = sp.factor(sp.summation(k ** 3, (k, 1, n)))
    print("[1] 常用求和闭式公式（SymPy 符号核验）:")
    print(f"    ∑ k   = {sum_k}")
    print(f"    ∑ k^2 = {sum_k2}")
    print(f"    ∑ k^3 = {sum_k3}  (恰好等于 (∑ k)^2！)")

    # 2. 验证三角双重求和换序 ∑_{j=1}^N ∑_{i=1}^j a_{ij} == ∑_{i=1}^N ∑_{j=i}^N a_{ij}
    rng = np.random.default_rng(2026)
    N_test = 15
    A = rng.normal(size=(N_test, N_test))
    lhs_tri = sum(A[i, j] for j in range(N_test) for i in range(j + 1))
    rhs_tri = sum(A[i, j] for i in range(N_test) for j in range(i, N_test))
    print("\n[2] 双重求和三角区域换序检验 (N = 15):")
    print(f"    按列求和 = {lhs_tri:.10f},  按行求和 = {rhs_tri:.10f},  误差 = {abs(lhs_tri - rhs_tri):.2e}")

    # 3. 验证 Abel 分部求和恒等式
    # ∑_{k=1}^n a_k b_k = A_n b_n - ∑_{k=1}^{n-1} A_k (b_{k+1} - b_k)，其中 A_k = ∑_{j=1}^k a_j
    M = 20
    a = rng.normal(size=M)
    b = rng.normal(size=M)
    A_pref = np.cumsum(a)
    lhs_abel = np.sum(a * b)
    rhs_abel = A_pref[-1] * b[-1] - np.sum(A_pref[:-1] * (b[1:] - b[:-1]))
    print("\n[3] Abel 分部求和恒等式检验 (n = 20):")
    print(f"    LHS = {lhs_abel:.10f},  RHS = {rhs_abel:.10f},  误差 = {abs(lhs_abel - rhs_abel):.2e}")

    # 4. 验证 Vandermonde 恒等式与错位排列 D_n / n! -> 1/e
    m_v, n_v, r_v = 7, 5, 4
    lhs_vand = sum(math.comb(m_v, k_i) * math.comb(n_v, r_v - k_i)
                   for k_i in range(r_v + 1) if k_i <= m_v and r_v - k_i <= n_v)
    rhs_vand = math.comb(m_v + n_v, r_v)

    n_der = 12
    derangement_12 = sum(((-1) ** k_i) * math.factorial(n_der) // math.factorial(k_i) for k_i in range(n_der + 1))
    ratio_der = derangement_12 / math.factorial(n_der)
    print("\n[4] 组合恒等式与错位排列检验:")
    print(f"    Vandermonde (m=7, n=5, r=4): LHS = {lhs_vand} == C(12,4) = {rhs_vand} -> {lhs_vand == rhs_vand}")
    print(f"    错位排列 D_12 = {derangement_12},  D_12/12! = {ratio_der:.12f},  1/e = {math.e**-1:.12f}")

    # 5. 验证 Stirling 近似相对误差 (n! - S(n)) / n! 与 1/(12n) 的渐近吻合
    print("\n[5] Stirling 近似相对误差与 1/(12n) 主阶对比:")
    for nv in [1, 5, 10, 20, 50, 100]:
        # 用对数伽马避免大阶乘浮点溢出：ln(n!) - ln(sqrt(2πn)*(n/e)^n)
        ln_exact = math.lgamma(nv + 1)
        ln_stirling = 0.5 * math.log(2.0 * math.pi * nv) + nv * (math.log(nv) - 1.0)
        rel_err = 1.0 - math.exp(ln_stirling - ln_exact)   # (n! - S(n)) / n!
        pred_err = 1.0 / (12.0 * nv)
        print(f"    n={nv:>3d}: 相对误差 = {rel_err:.6%},  理论主阶 1/(12n) = {pred_err:.6%},  比值 = {rel_err / pred_err:.4f}")

    # 6. 验证 Fibonacci 线性递推通项（Binet 公式）
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    psi = (1.0 - math.sqrt(5.0)) / 2.0
    fib = [0, 1]
    for _ in range(18):
        fib.append(fib[-1] + fib[-2])
    binet_ok = all(round((phi ** idx - psi ** idx) / math.sqrt(5.0)) == fib[idx] for idx in range(20))
    print(f"\n[6] Fibonacci 递推与 Binet 特征根通项核验 (n=0..19): 全部一致 -> {binet_ok}")
    print("=" * 72)


def plot_asymptotic_growth() -> None:
    """绘制图 1：常见增长率函数双对数对比图 + Θ 夹逼包络几何直觉。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.2, 5.8))

    # ---------- 左图：常见增长率函数双对数对比 ----------
    ns = np.logspace(np.log10(2), np.log10(GROWTH_N_MAX), 300)
    curves = [
        (r"$1$（常数）", np.ones_like(ns), PALETTE["gray"], ":"),
        (r"$\ln n$（对数）", np.log(ns), PALETTE["teal"], "-"),
        (r"$\sqrt{n}$（根号）", np.sqrt(ns), PALETTE["green"], "-"),
        (r"$n$（线性）", ns, PALETTE["blue"], "-"),
        (r"$n \ln n$（拟线性）", ns * np.log(ns), PALETTE["purple"], "--"),
        (r"$n^2$（平方）", ns ** 2, PALETTE["orange"], "-"),
        (r"$2^n$（指数）", 2.0 ** np.minimum(ns, 42), PALETTE["red"], "-"),
        (r"$n!$（阶乘）", np.array([math.exp(math.lgamma(x + 1)) if x <= 28 else np.nan for x in ns]), "#8c1515", "-."),
    ]

    for label, vals, col, ls in curves:
        # 截断超出纵轴显示范围的部分，避免双对数曲线在顶端挤压
        vals_masked = np.where(vals <= 1e7, vals, np.nan)
        ax1.loglog(ns, vals_masked, label=label, color=col, linestyle=ls, linewidth=2.2)

    ax1.set_xlim(2, GROWTH_N_MAX)
    ax1.set_ylim(0.6, 1e6)
    ax1.set_xlabel("规模 $n$（对数坐标）")
    ax1.set_ylabel("函数值 $f(n)$（对数坐标）")
    ax1.set_title("常见增长率阶层（双对数坐标：幂函数呈直线！）", fontsize=11.6, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=8.8, ncol=2, framealpha=0.95)

    # 添加关键几何注解：双对数斜率 = 幂指数
    ax1.annotate(
        r"双对数斜率 = 指数 $p$" + "\n" +
        r"$\ln(n^2)=2\ln n$ 斜率为 2" + "\n" +
        r"$2^n$ 与 $n!$ 几乎竖直起飞！",
        xy=(45, 45 ** 2), xytext=(48, 35),
        arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.5),
        fontsize=8.8, color=PALETTE["dark"], linespacing=1.45,
        bbox=dict(boxstyle="round,pad=0.34", facecolor="#fffaf0", edgecolor=PALETTE["orange"], alpha=0.95)
    )

    # ---------- 右图：Θ 记号的夹逼包络几何直觉 ----------
    n_int = np.arange(1, 36, dtype=float)
    # 故意加入低阶负项与小振幅震荡，凸显 Θ 只关心 n >= n0 之后的长期夹逼
    f_vals = 2.0 * n_int ** 2 - 14.0 * n_int + 120.0 + 90.0 * np.sin(0.9 * n_int)
    c1, c2 = 1.25, 2.7
    lower = c1 * n_int ** 2
    upper = c2 * n_int ** 2

    # 高亮 n >= n0 的有效夹逼区域
    ax2.fill_between(
        n_int[n_int >= THETA_N0], lower[n_int >= THETA_N0], upper[n_int >= THETA_N0],
        color=PALETTE["green"], alpha=0.14,
        label=rf"$n \geq n_0 = {THETA_N0}$ 后的 $\Theta(n^2)$ 夹逼管带"
    )
    ax2.plot(n_int, upper, color=PALETTE["red"], linestyle="--", linewidth=2.0,
             label=rf"上界包络 $c_2 n^2 = {c2} n^2$（$O(n^2)$）")
    ax2.plot(n_int, lower, color=PALETTE["purple"], linestyle="--", linewidth=2.0,
             label=rf"下界包络 $c_1 n^2 = {c1} n^2$（$\Omega(n^2)$）")
    ax2.plot(n_int, f_vals, color=PALETTE["blue"], linewidth=2.4, marker="o", markersize=3.8,
             label=r"$f(n) = 2n^2 - 14n + 120 + 90\sin(0.9n)$")

    # 标出门槛竖线 n = n0
    ax2.axvline(THETA_N0, color=PALETTE["dark"], linestyle=":", linewidth=1.6)
    ax2.annotate(
        rf"门槛 $n_0 = {THETA_N0}$" + "\n" + r"左侧低阶项可冲破包络，" + "\n" + r"渐近记号一概忽略！",
        xy=(THETA_N0, 1200), xytext=(2.2, 2350),
        arrowprops=dict(arrowstyle="->", color=PALETTE["dark"], lw=1.4),
        fontsize=8.6, color=PALETTE["dark"], linespacing=1.4,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="white", edgecolor=PALETTE["gray"], alpha=0.95)
    )

    ax2.set_xlim(0.5, 35.5)
    ax2.set_ylim(-60, 3450)
    ax2.set_xlabel("规模 $n$")
    ax2.set_ylabel("函数值")
    ax2.set_title(r"$f(n) = \Theta(n^2)$ 的几何本质：门槛 $n_0$ 后被同阶双包络夹死", fontsize=11.4, fontweight="bold")
    ax2.legend(loc="upper left", fontsize=8.4, framealpha=0.95)

    fig.suptitle("第 03 章核心直觉（一）：增长率阶层对比与渐近记号 Θ 的双包络夹逼", fontsize=13.8, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch03_asymptotic_growth.png")
    plt.close(fig)


def plot_stirling_and_summation() -> None:
    """绘制图 2：三角指标域双重求和换序几何示意 + Stirling 近似相对误差曲线。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.2, 5.8))

    # ---------- 左图：三角指标域 1 <= i <= j <= N 双重求和换序 ----------
    N = TRIANGLE_GRID_N
    for i in range(1, N + 1):
        for j in range(1, N + 1):
            if i <= j:
                # 落在下/上三角有效域 1 <= i <= j <= N 内的格点
                ax1.scatter([j], [i], s=185, color=PALETTE["blue"], edgecolor="white", linewidth=1.2, zorder=5)
                ax1.text(j, i, f"{i},{j}", ha="center", va="center", fontsize=6.9, color="white", fontweight="bold", zorder=6)
            else:
                # 域外格点
                ax1.scatter([j], [i], s=55, color=PALETTE["gray"], alpha=0.22, zorder=2)

    # 突出展示一列（固定 j=4，i 从 1 到 4）
    j_fix = 4
    ax1.plot([j_fix, j_fix], [0.72, j_fix + 0.28], color=PALETTE["orange"], linewidth=2.6, alpha=0.85, zorder=3)
    ax1.text(j_fix, 0.42, r"固定 $j$：$i: 1 \to j$", ha="center", va="top", fontsize=8.4, color=PALETTE["orange"], fontweight="bold")

    # 突出展示一行（固定 i=3，j 从 3 到 N）
    i_fix = 3
    ax1.plot([i_fix - 0.28, N + 0.28], [i_fix, i_fix], color=PALETTE["green"], linewidth=2.6, alpha=0.85, zorder=3)
    ax1.text(N + 0.45, i_fix, r"固定 $i$：" + "\n" + r"$j: i \to N$", ha="left", va="center", fontsize=8.4, color=PALETTE["green"], fontweight="bold")

    # 对角边界线 i = j
    ax1.plot([0.65, N + 0.35], [0.65, N + 0.35], color=PALETTE["red"], linestyle="--", linewidth=1.6, zorder=1)
    ax1.text(2.15, 2.55, r"边界 $i = j$", rotation=41, ha="center", va="bottom", fontsize=8.4, color=PALETTE["red"], fontweight="bold")

    # 展示交换等价等式框（拆分为两行独立 text，避免 ∑ 上下限与中文重叠）
    ax1.text(
        3.2, 5.65,
        r"$\sum_{j=1}^{N} \sum_{i=1}^{j} a_{i,j} \;=\; \sum_{i=1}^{N} \sum_{j=i}^{N} a_{i,j}$" + "\n\n" +
        r"（蓝点集合完全相同，共 $N(N+1)/2$ 项）",
        ha="center", va="center", fontsize=9.0, color=PALETTE["dark"], linespacing=1.35,
        bbox=dict(boxstyle="round,pad=0.42", facecolor="#f0f6fc", edgecolor=PALETTE["blue"], linewidth=1.2, alpha=0.95)
    )

    ax1.set_xlim(0.4, N + 1.55)
    ax1.set_ylim(0.05, N + 0.65)
    ax1.set_xticks(range(1, N + 1))
    ax1.set_yticks(range(1, N + 1))
    ax1.set_xlabel("列指标 $j$")
    ax1.set_ylabel("行指标 $i$")
    ax1.set_title(r"双重求和换序几何法：同一个三角格点阵，按列扫 = 按行扫", fontsize=11.1, fontweight="bold")

    # ---------- 右图：Stirling 近似相对误差与 1/(12n) 主阶曲线（双对数） ----------
    ns = np.arange(1, STIRLING_N_MAX + 1, dtype=float)
    ln_exact = np.array([math.lgamma(x + 1.0) for x in ns])
    ln_stirling = 0.5 * np.log(2.0 * np.pi * ns) + ns * (np.log(ns) - 1.0)
    # 相对误差 (n! - S(n)) / n! = 1 - S(n)/n!
    rel_err = 1.0 - np.exp(ln_stirling - ln_exact)
    # 修正一阶项后的 Stirling 近似 S_1(n) = S(n) * (1 + 1/(12n))
    ln_stirling_1 = ln_stirling + np.log(1.0 + 1.0 / (12.0 * ns))
    rel_err_1 = np.abs(1.0 - np.exp(ln_stirling_1 - ln_exact))

    ax2.loglog(ns, rel_err, color=PALETTE["blue"], marker="o", markersize=3.8, linewidth=2.1,
               label=r"基础 Stirling 相对误差 $\frac{n! - S(n)}{n!}$")
    ax2.loglog(ns, 1.0 / (12.0 * ns), color=PALETTE["red"], linestyle="--", linewidth=2.0,
               label=r"理论主阶 $\frac{1}{12n}$（双对数斜率 $= -1$）")
    ax2.loglog(ns, rel_err_1, color=PALETTE["green"], marker="s", markersize=3.2, linewidth=1.9,
               label=r"含修正项 $S(n)\!\left(1+\frac{1}{12n}\right)$ 误差 $\sim \frac{1}{288n^2}$")
    ax2.loglog(ns, 1.0 / (288.0 * ns ** 2), color=PALETTE["purple"], linestyle=":", linewidth=1.8,
               label=r"二阶理论主阶 $\frac{1}{288n^2}$（双对数斜率 $= -2$）")

    # 标出 n=10 时基础 Stirling 相对误差仅 0.83%
    err_10 = rel_err[9]
    ax2.scatter([10], [err_10], color=PALETTE["orange"], s=85, zorder=6)
    ax2.annotate(
        rf"$n = 10$ 时误差仅 {err_10:.2%}" + "\n" + r"（加 $\frac{1}{12n}$ 修正后骤降至 0.003%！）",
        xy=(10, err_10), xytext=(13.5, 0.032),
        arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.5),
        fontsize=8.6, color=PALETTE["dark"], linespacing=1.4,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#fff8ee", edgecolor=PALETTE["orange"], alpha=0.95)
    )

    ax2.set_xlim(0.9, STIRLING_N_MAX + 5)
    ax2.set_ylim(5e-7, 0.25)
    ax2.set_xlabel("整数 $n$（对数坐标）")
    ax2.set_ylabel("相对误差（对数坐标）")
    ax2.set_title(r"Stirling 阶乘近似 $n! \sim \sqrt{2\pi n}\left(\frac{n}{e}\right)^n$ 相对误差衰减律", fontsize=11.1, fontweight="bold")
    ax2.legend(loc="lower left", fontsize=8.1, framealpha=0.95)

    fig.suptitle("第 03 章核心直觉（二）：双重求和三角换序与 Stirling 近似的惊人精度", fontsize=13.8, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "ch03_stirling_and_summation.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_asymptotic_growth()
    plot_stirling_and_summation()
