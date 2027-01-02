"""
第 28 章配套脚本：连续卷积滑动扫描、B-样条卷积光滑化升阶、零填充防循环混叠、
Parseval / Plancherel 恒等式 SymPy 精确验证、DFT 酉 Vandermonde 矩阵热图、
8 点 Cooley-Tukey 蝶形架构图，以及朴素 O(N^2) DFT vs 自写基-2 O(N log N) FFT 计时实测。

生成图像：
1. assets/ch28_convolution_sliding_and_parseval.png
   - (a) 矩形门 f(τ)=1_{[-0.5,0.5]} 与单边指数核 g(τ)=e^{-τ}1_{τ>=0} 在 t=-0.3, 0.3, 1.1 的滑动重叠；
   - (b) 完整解析卷积曲线 (f*g)(t) 及三个扫描时刻的精确纵坐标锚点；
   - (c) 卷积的光滑化魔法：连续自卷积 B_0(矩形) → B_1(三角) → B_2(二次样条) → B_3(三次样条逼近高斯)；
   - (d) 离散线性卷积 vs 无零填充循环混叠 (N=6) vs 零填充 FFT 卷积 (N=16) 杆状对比图。
2. assets/ch28_dft_matrix_and_fft_benchmark.png
   - (a) 16×16 DFT 矩阵实部 Re(F_16) = cos(2πkn/16) 热图；
   - (b) 16×16 DFT 矩阵虚部 Im(F_16) = -sin(2πkn/16) 热图；
   - (c) 8 点基-2 Cooley-Tukey FFT 蝶形数据流图（位反转输入 + 3 级稀疏蝶形分解）；
   - (d) 朴素 O(N^2) DFT vs 自写递归基-2 FFT vs NumPy FFT 真实耗时双对数对比图。
"""

import sys
import time
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy import linalg
import sympy as sp

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
DFT_VIS_N = 16                                # 图 2(a)-(b) DFT 矩阵可视化阶数
BENCH_POWERS = list(range(4, 13))             # 图 2(d) 计时测试尺寸 N = 2^4 ~ 2^12 (16 ~ 4096)
# ==============================================================================


def naive_dft(x: np.ndarray) -> np.ndarray:
    """朴素 O(N^2) 矩阵乘法实现 DFT：X = F_N x。"""
    x = np.asarray(x, dtype=np.complex128)
    N = x.shape[0]
    n = np.arange(N, dtype=float)
    k = n[:, None]
    F = np.exp(-2j * np.pi * k * n / N)
    return F @ x


def cooley_tukey_fft(x: np.ndarray) -> np.ndarray:
    """
    自写纯 NumPy 递归基-2 Cooley-Tukey 快速傅里叶变换 O(N log N)（式 28.9）：
        X[k]       = E[k] + ω_N^k * O[k]
        X[k + N/2] = E[k] - ω_N^k * O[k]
    要求长度 N 为 2 的整数次幂。
    """
    x = np.asarray(x, dtype=np.complex128)
    N = x.shape[0]
    if N <= 1:
        return x.copy()
    if N % 2 != 0:
        raise ValueError("基-2 FFT 要求输入长度 N 为 2 的整数次幂。")

    # 奇偶拆分成两个 N/2 子问题（Danielson-Lanczos 引理）
    E = cooley_tukey_fft(x[0::2])
    O = cooley_tukey_fft(x[1::2])

    # 旋转因子（Twiddle Factors）ω_N^k = exp(-2πi k / N), k = 0..N/2-1
    half = N // 2
    twiddle = np.exp(-2j * np.pi * np.arange(half) / N) * O
    return np.concatenate([E + twiddle, E - twiddle])


def run_symbolic_and_numeric_verifications() -> None:
    """用 SymPy 与 NumPy 全面校验本章核心恒等式、例题 28.1–28.3 与自写 FFT 精度。"""
    print("=" * 88)
    print("第 28 章卷积定理、Parseval 恒等式与 FFT：SymPy 符号与数值精度全量校验")
    print("=" * 88)

    t, u, w = sp.symbols("t u w", real=True)
    a = sp.symbols("a", positive=True)

    # 1. 例题 28.1：Plancherel 恒等式算 ∫ (sin u / u)^4 du = 2π / 3
    tri_energy = 2 * sp.integrate((1 - t) ** 2, (t, 0, 1))  # ∫ |Λ(t)|^2 dt = 2/3
    sinc4_int = sp.simplify(sp.integrate((sp.sin(u) / u) ** 4, (u, -sp.oo, sp.oo)))
    print("[1] 例题 28.1（三角脉冲 Λ = 1_[-1/2,1/2] * 1_[-1/2,1/2] 与 Plancherel 校验）:")
    print(f"    时域能量 ∫|Λ(t)|^2 dt = {tri_energy}, 频域导出 ∫(sin u/u)^4 du = {sinc4_int} (理论 2π/3)")

    # 2. 例题 28.2：Parseval 恒等式推出四次巴塞尔和 sum_{n>=1} 1/n^4 = π^4 / 90
    n_sym = sp.symbols("n", integer=True, positive=True)
    lhs_par = sp.integrate(t**4, (t, -sp.pi, sp.pi)) / sp.pi          # 2π^4 / 5
    a0_term = (2 * sp.pi**2 / 3) ** 2 / 2                             # 2π^4 / 9
    basel4_from_parseval = sp.simplify((lhs_par - a0_term) / 16)
    basel4_direct = sp.summation(1 / n_sym**4, (n_sym, 1, sp.oo))
    print("\n[2] 例题 28.2（抛物线 t^2 Parseval 恒等式导出四次巴塞尔和校验）:")
    print(f"    Parseval 导出 sum 1/n^4 = {basel4_from_parseval}, SymPy 直接求和 = {basel4_direct}")

    # 3. 练习 3：Plancherel 算 ∫ 1/(a^2 + x^2)^2 dx = π / (2 a^3)
    lorentz2 = sp.simplify(sp.integrate(1 / (a**2 + t**2) ** 2, (t, -sp.oo, sp.oo)))
    print(f"\n[3] 练习 3（Plancherel 秒杀洛伦兹平方积分）: ∫ dx/(a^2+x^2)^2 = {lorentz2}")

    # 4. 例题 28.3：4 点基-2 FFT 蝶形手算、酉性、离散 Parseval 与循环矩阵对角化校验
    x4 = np.array([1.0, 2.0, 3.0, 4.0], dtype=np.complex128)
    c4 = np.array([1.0, 0.0, -1.0, 0.0], dtype=np.complex128)
    X4_my = cooley_tukey_fft(x4)
    X4_expected = np.array([10.0, -2.0 + 2j, -2.0, -2.0 - 2j])
    C4 = linalg.circulant(c4)
    conv_direct = C4 @ x4
    conv_fft = np.fft.ifft(cooley_tukey_fft(c4) * X4_my)
    # 检验 DFT 酉矩阵 U_N = F_N / sqrt(N)
    N_u = 16
    idx = np.arange(N_u)
    U16 = np.exp(-2j * np.pi * np.outer(idx, idx) / N_u) / np.sqrt(N_u)
    unitary_err = np.max(np.abs(U16.conj().T @ U16 - np.eye(N_u)))

    print("\n[4] 例题 28.3（4 点 FFT、酉性与循环卷积定理校验）:")
    print(f"    F_4 x 手算误差 = {np.max(np.abs(X4_my - X4_expected)):.2e}, ||X||^2/4 = {np.sum(np.abs(X4_my)**2)/4:.1f} vs ||x||^2 = {np.sum(np.abs(x4)**2):.1f}")
    print(f"    循环卷积 C x = {np.real_if_close(conv_direct)}, IFFT(F c ⊙ F x) 误差 = {np.max(np.abs(conv_direct - conv_fft)):.2e}")
    print(f"    16×16 归一化 DFT 酉性误差 ||U^* U - I||_max = {unitary_err:.2e}")

    # 5. 大尺寸 N = 1024 随机复向量自写基-2 FFT vs NumPy FFT 机器精度验收
    rng = np.random.default_rng(42)
    x_rand = rng.standard_normal(1024) + 1j * rng.standard_normal(1024)
    fft_err = np.max(np.abs(cooley_tukey_fft(x_rand) - np.fft.fft(x_rand)))
    print(f"\n[5] N=1024 随机复向量：自写基-2 FFT vs np.fft.fft 最大绝对误差 = {fft_err:.2e}")
    print("=" * 88)


def plot_convolution_sliding_and_parseval() -> None:
    """绘制图 1：连续卷积滑动扫描、B-样条逐级光滑化与零填充防循环混叠。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6))

    # --- (a)-(b) 矩形门 f(τ)=1_{[-0.5, 0.5]} 与单边指数 g(τ)=e^{-τ}1_{τ>=0} 卷积扫描 ---
    tau = np.linspace(-1.5, 2.5, 1000)
    f_rect = ((tau >= -0.5) & (tau <= 0.5)).astype(float)

    ax_a = axes[0, 0]
    ax_a.plot(tau, f_rect, color=PALETTE["dark"], linewidth=2.3, label=r"固定函数 $f(\tau)=\mathbf{1}_{[-0.5, 0.5]}(\tau)$")

    t_snaps = [(-0.2, PALETTE["orange"], r"$t=-0.2$（刚切入）"),
               (0.3, PALETTE["blue"], r"$t=0.3$（大面积重叠）"),
               (1.1, PALETTE["green"], r"$t=1.1$（尾波滑出）")]
    for t_s, col, lbl in t_snaps:
        g_shift = np.where(tau <= t_s, np.exp(-(t_s - tau)), 0.0)
        ax_a.plot(tau, g_shift, color=col, linestyle="--", linewidth=1.9, label=rf"$g({t_s}-\tau)$：{lbl}")
        overlap = f_rect * g_shift
        ax_a.fill_between(tau, 0.0, overlap, color=col, alpha=0.22)

    ax_a.set_title(r"(a) 卷积的几何本质：翻转、滑动、相乘再求重叠面积")
    ax_a.set_xlabel(r"积分哑变量 $\tau$")
    ax_a.set_ylabel(r"函数值")
    ax_a.set_xlim(-1.2, 2.1)
    ax_a.set_ylim(-0.05, 1.32)
    ax_a.legend(loc="upper right", fontsize=8.1)

    # (b) 精确解析卷积曲线 (f*g)(t)
    ax_b = axes[0, 1]
    t_conv = np.linspace(-1.2, 3.2, 900)

    def rect_exp_conv(t_arr: np.ndarray) -> np.ndarray:
        out = np.zeros_like(t_arr, dtype=float)
        mid = (t_arr > -0.5) & (t_arr <= 0.5)
        right = t_arr > 0.5
        out[mid] = 1.0 - np.exp(-(t_arr[mid] + 0.5))
        out[right] = np.exp(-(t_arr[right] - 0.5)) - np.exp(-(t_arr[right] + 0.5))
        return out

    y_conv = rect_exp_conv(t_conv)
    ax_b.plot(t_conv, y_conv, color=PALETTE["red"], linewidth=2.4, label=r"精确卷积 $(f * g)(t) = \int f(\tau)g(t-\tau)\,d\tau$")
    for t_s, col, lbl in t_snaps:
        y_s = rect_exp_conv(np.array([t_s]))[0]
        ax_b.scatter([t_s], [y_s], color=col, s=85, zorder=6, edgecolor="white", linewidth=1.3,
                     label=rf"$t={t_s:.1f} \Rightarrow (f*g)={y_s:.3f}$")
        ax_b.vlines(t_s, 0.0, y_s, color=col, linestyle=":", linewidth=1.4)

    ax_b.annotate(
        r"峰值位于 $t=0.5$：$1 - e^{-1} \approx 0.632$" + "\n" + r"原矩形两处跳变经卷积全变连续！",
        xy=(0.5, 1.0 - np.exp(-1.0)), xytext=(-1.02, 0.72),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.4),
        fontsize=8.6, bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.94),
    )
    ax_b.set_title(r"(b) 完整卷积曲线 $(f * g)(t)$ 与三时刻面积映射")
    ax_b.set_xlabel(r"输出时刻 $t$")
    ax_b.set_ylabel(r"$(f * g)(t)$")
    ax_b.set_xlim(-1.1, 3.1)
    ax_b.set_ylim(-0.04, 0.92)
    ax_b.legend(loc="upper right", fontsize=8.3)

    # --- (c) 卷积光滑化魔法：矩形 B0 → 三角 B1 → 二次样条 B2 → 三次样条 B3 ---
    ax_c = axes[1, 0]
    dx = 0.005
    x_s = np.arange(-2.5, 2.5 + dx, dx)
    b0 = ((np.abs(x_s) <= 0.5)).astype(float)
    b1 = np.convolve(b0, b0, mode="same") * dx
    b2 = np.convolve(b1, b0, mode="same") * dx
    b3 = np.convolve(b2, b0, mode="same") * dx
    # 与 B3 同方差的高斯参考曲线（单均匀分布方差 1/12，4 个之和方差 4/12 = 1/3）
    gauss_ref = np.exp(-0.5 * x_s**2 / (1.0 / 3.0)) / np.sqrt(2.0 * np.pi / 3.0)

    ax_c.plot(x_s, b0, color=PALETTE["gray"], linestyle="--", linewidth=1.8, label=r"$B_0 = \mathbf{1}_{[-0.5,0.5]}$（有跳变间断）")
    ax_c.plot(x_s, b1, color=PALETTE["blue"], linewidth=2.1, label=r"$B_1 = B_0 * B_0$（$C^0$ 三角脉冲）")
    ax_c.plot(x_s, b2, color=PALETTE["orange"], linewidth=2.1, label=r"$B_2 = B_1 * B_0$（$C^1$ 二次 B-样条）")
    ax_c.plot(x_s, b3, color=PALETTE["green"], linewidth=2.3, label=r"$B_3 = B_2 * B_0$（$C^2$ 三次 B-样条）")
    ax_c.plot(x_s, gauss_ref, color=PALETTE["red"], linestyle=":", linewidth=2.2, label=r"同方差高斯 $\mathcal{N}(0, 1/3)$（几乎重合！）")

    ax_c.set_title(r"(c) 卷积的光滑化升级：每卷一次，光滑阶 $+1$（趋近高斯！）")
    ax_c.set_xlabel(r"$t$")
    ax_c.set_ylabel(r"密度值")
    ax_c.set_xlim(-2.2, 2.2)
    ax_c.set_ylim(-0.05, 1.25)
    ax_c.legend(loc="upper right", fontsize=8.0)

    # --- (d) 离散线性卷积 vs 无零填充循环混叠 vs 零填充 FFT 卷积 ---
    ax_d = axes[1, 1]
    a_seq = np.array([1.0, 1.2, 1.0, 0.8, 0.6, 0.4])   # 长度 L = 6
    b_seq = np.array([1.0, 0.9, 0.8, 0.7, 0.5, 0.3])   # 长度 M = 6，线性卷积长度 L+M-1 = 11
    lin_conv = np.convolve(a_seq, b_seq)               # 长度 11
    # 无零填充 N = 6 循环卷积（严重混叠！）
    circ_alias = np.fft.ifft(np.fft.fft(a_seq, 6) * np.fft.fft(b_seq, 6)).real
    # 零填充至 N = 16 >= 11 的 FFT 卷积（分毫不差！）
    fft_exact = np.fft.ifft(np.fft.fft(a_seq, 16) * np.fft.fft(b_seq, 16)).real[:11]

    idx_lin = np.arange(len(lin_conv))
    idx_alias = np.arange(len(circ_alias))
    width = 0.34
    ax_d.bar(idx_lin - width / 2, lin_conv, width=width, color=PALETTE["blue"], alpha=0.82, label=r"精确线性卷积（长度 $L+M-1=11$）")
    ax_d.bar(idx_alias + width / 2, circ_alias, width=width, color=PALETTE["red"], alpha=0.78, label=r"无零填充 $N=6$ 循环卷积（尾部折返混叠！）")
    ax_d.scatter(idx_lin - width / 2, fft_exact, color=PALETTE["green"], s=52, zorder=6, edgecolor="white", linewidth=1.0,
                 label=r"零填充 $N=16$ FFT 卷积（与精确解重合）")

    ax_d.annotate(
        r"索引 $6\sim 10$ 被按 $\mathrm{mod}\;6$" + "\n" + r"折返叠到头部 $0\sim 4$！",
        xy=(1.17, circ_alias[1]), xytext=(5.85, 2.75),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.4),
        fontsize=8.7, color=PALETTE["red"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor=PALETTE["red"], alpha=0.94),
    )
    ax_d.set_title(r"(d) 离散线性卷积 vs 循环混叠陷阱（零填充 $N \geq L+M-1$）")
    ax_d.set_xlabel(r"输出序列下标 $n$")
    ax_d.set_ylabel(r"卷积值")
    ax_d.set_xticks(range(11))
    ax_d.set_ylim(0.0, 5.6)
    ax_d.legend(loc="upper right", fontsize=8.0)

    fig.suptitle("卷积的几何本质、逐级光滑化奇迹与零填充防循环混叠全景", fontsize=14.5, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    save_fig(fig, "ch28_convolution_sliding_and_parseval.png")
    plt.close(fig)


def plot_dft_matrix_and_fft_benchmark() -> None:
    """绘制图 2：16×16 DFT 实/虚部热图、8 点蝶形数据流图与 O(N^2) vs O(N log N) 耗时对比。"""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6))

    # --- (a)-(b) 16×16 DFT 矩阵实部与虚部热图 ---
    idx = np.arange(DFT_VIS_N)
    F_vis = np.exp(-2j * np.pi * np.outer(idx, idx) / DFT_VIS_N)

    ax_re = axes[0, 0]
    im_re = ax_re.imshow(F_vis.real, cmap="RdBu_r", vmin=-1.0, vmax=1.0, aspect="equal")
    fig.colorbar(im_re, ax=ax_re, pad=0.02, fraction=0.046).set_label(r"$\cos(2\pi kn / 16)$")
    ax_re.set_title(r"(a) $16\times 16$ DFT 矩阵实部 $\mathrm{Re}(\mathbf{F}_{16})$（复对称）")
    ax_re.set_xlabel(r"时间下标 $n$")
    ax_re.set_ylabel(r"频率下标 $k$")
    ax_re.set_xticks([0, 4, 8, 12, 15])
    ax_re.set_yticks([0, 4, 8, 12, 15])

    ax_im = axes[0, 1]
    im_im = ax_im.imshow(F_vis.imag, cmap="RdBu_r", vmin=-1.0, vmax=1.0, aspect="equal")
    fig.colorbar(im_im, ax=ax_im, pad=0.02, fraction=0.046).set_label(r"$-\sin(2\pi kn / 16)$")
    ax_im.set_title(r"(b) $16\times 16$ DFT 矩阵虚部 $\mathrm{Im}(\mathbf{F}_{16})$（列两两正交）")
    ax_im.set_xlabel(r"时间下标 $n$")
    ax_im.set_ylabel(r"频率下标 $k$")
    ax_im.set_xticks([0, 4, 8, 12, 15])
    ax_im.set_yticks([0, 4, 8, 12, 15])

    # --- (c) 8 点基-2 Cooley-Tukey FFT 蝶形数据流图 ---
    ax_bf = axes[1, 0]
    ax_bf.set_xlim(-0.7, 3.7)
    ax_bf.set_ylim(-0.85, 7.85)
    ax_bf.axis("off")

    bit_rev = [0, 4, 2, 6, 1, 5, 3, 7]  # 8 点位反转输入顺序
    y_pos = np.arange(7, -1, -1, dtype=float)  # 上到下排布 0..7
    x_stages = [0.0, 1.0, 2.0, 3.0]

    # 画 3 级蝶形连线（stage 0: span=1, stage 1: span=2, stage 2: span=4）
    stage_colors = [PALETTE["blue"], PALETTE["orange"], PALETTE["green"]]
    for s in range(3):
        span = 1 << s
        block = 2 * span
        x0, x1 = x_stages[s], x_stages[s + 1]
        col = stage_colors[s]
        for start in range(0, 8, block):
            for j in range(span):
                top = start + j
                bot = start + j + span
                yt, yb = y_pos[top], y_pos[bot]
                # 水平直通线 + 交叉蝶形线
                ax_bf.plot([x0, x1], [yt, yt], color=col, linewidth=1.5, alpha=0.85)
                ax_bf.plot([x0, x1], [yb, yb], color=col, linewidth=1.5, alpha=0.55, linestyle="--")
                ax_bf.plot([x0, x1], [yb, yt], color=col, linewidth=1.4, alpha=0.85)
                ax_bf.plot([x0, x1], [yt, yb], color=col, linewidth=1.4, alpha=0.55, linestyle="--")

    # 画各层节点圆点
    for xs in x_stages:
        ax_bf.scatter([xs] * 8, y_pos, color="white", edgecolor=PALETTE["dark"], s=45, zorder=6, linewidth=1.2)

    # 标注输入（位反转序）与输出（自然频率序）
    for i in range(8):
        ax_bf.text(-0.14, y_pos[i], rf"$x_{{{bit_rev[i]}}}$", ha="right", va="center", fontsize=10.5, fontweight="bold", color=PALETTE["dark"])
        ax_bf.text(3.14, y_pos[i], rf"$X_{{{i}}}$", ha="left", va="center", fontsize=10.5, fontweight="bold", color=PALETTE["red"])

    # 顶部标注三级名称
    ax_bf.text(0.5, 7.55, "第 1 级\n(2 点蝶形)", ha="center", va="center", fontsize=8.8, color=PALETTE["blue"], fontweight="bold")
    ax_bf.text(1.5, 7.55, "第 2 级\n(4 点蝶形)", ha="center", va="center", fontsize=8.8, color=PALETTE["orange"], fontweight="bold")
    ax_bf.text(2.5, 7.55, "第 3 级\n(8 点蝶形)", ha="center", va="center", fontsize=8.8, color=PALETTE["green"], fontweight="bold")
    ax_bf.text(1.5, -0.58, r"仅需 $\log_2 8 = 3$ 级稀疏蝶形，每级 4 次复乘（总计 $\frac{N}{2}\log_2 N = 12$ 次 vs 朴素 $N^2=64$ 次！）",
               ha="center", va="center", fontsize=8.6, color=PALETTE["dark"],
               bbox=dict(boxstyle="round,pad=0.28", facecolor="#f8f9fa", edgecolor=PALETTE["gray"], alpha=0.95))
    ax_bf.set_title(r"(c) $N=8$ 基-2 Cooley-Tukey FFT 蝶形数据流架构")

    # --- (d) 朴素 O(N^2) DFT vs 自写基-2 FFT vs NumPy FFT 耗时实测 ---
    ax_t = axes[1, 1]
    Ns = [1 << p for p in BENCH_POWERS]
    t_naive, t_myfft, t_npfft = [], [], []
    rng = np.random.default_rng(123)

    for N in Ns:
        vec = rng.standard_normal(N) + 1j * rng.standard_normal(N)
        repeats = 5 if N <= 512 else (3 if N <= 2048 else 2)

        # 朴素 DFT
        t0 = time.perf_counter()
        for _ in range(repeats):
            _ = naive_dft(vec)
        t_naive.append((time.perf_counter() - t0) / repeats)

        # 自写递归基-2 FFT
        t0 = time.perf_counter()
        for _ in range(repeats):
            _ = cooley_tukey_fft(vec)
        t_myfft.append((time.perf_counter() - t0) / repeats)

        # NumPy 底层 C 实现 FFT（重复更多次确保计时稳定）
        np_rep = max(50, repeats * 20)
        t0 = time.perf_counter()
        for _ in range(np_rep):
            _ = np.fft.fft(vec)
        t_npfft.append((time.perf_counter() - t0) / np_rep)

    Ns_arr = np.array(Ns, dtype=float)
    t_naive = np.array(t_naive)
    t_myfft = np.array(t_myfft)
    t_npfft = np.array(t_npfft)

    # 理论参考斜率线（锚定在较大 N 处）
    ref_n2 = t_naive[-1] * (Ns_arr / Ns_arr[-1]) ** 2
    ref_nlogn = t_myfft[-1] * (Ns_arr * np.log2(Ns_arr)) / (Ns_arr[-1] * np.log2(Ns_arr[-1]))

    ax_t.loglog(Ns_arr, t_naive, "o-", color=PALETTE["red"], linewidth=2.2, markersize=5.5, label=r"朴素矩阵乘法 DFT（实测 $O(N^2)$）")
    ax_t.loglog(Ns_arr, ref_n2, ":", color=PALETTE["red"], linewidth=1.4, alpha=0.75, label=r"理论斜率参考 $\propto N^2$")
    ax_t.loglog(Ns_arr, t_myfft, "s-", color=PALETTE["blue"], linewidth=2.2, markersize=5.5, label=r"自写纯 Python 基-2 FFT（实测 $O(N\log N)$）")
    ax_t.loglog(Ns_arr, ref_nlogn, "--", color=PALETTE["blue"], linewidth=1.3, alpha=0.7, label=r"理论斜率参考 $\propto N\log_2 N$")
    ax_t.loglog(Ns_arr, t_npfft, "^-", color=PALETTE["green"], linewidth=2.1, markersize=5.5, label=r"np.fft.fft（C 语言工业版）")

    speedup_my = t_naive[-1] / t_myfft[-1]
    speedup_np = t_naive[-1] / t_npfft[-1]
    print(f"[6] N={Ns[-1]} 实测加速比：自写 FFT 提速 {speedup_my:.1f}×，np.fft.fft 提速 {speedup_np:.0f}×")

    ax_t.annotate(
        rf"$N={Ns[-1]}$ 时：" + "\n" + rf"自写 FFT 提速 ${speedup_my:.1f}\times$" + "\n" + rf"NumPy FFT 提速 ${speedup_np:.0f}\times$！",
        xy=(Ns_arr[-1], t_naive[-1]), xytext=(160, t_naive[-1] * 0.28),
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.4),
        fontsize=8.6, color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff5f5", edgecolor=PALETTE["red"], alpha=0.94),
    )
    ax_t.set_title(r"(d) $O(N^2)$ 朴素 DFT vs $O(N\log N)$ FFT 真实耗时双对数对比")
    ax_t.set_xlabel(r"信号长度 $N$（对数轴）")
    ax_t.set_ylabel(r"单次计算耗时（秒，对数轴）")
    ax_t.legend(loc="lower right", fontsize=7.9)

    fig.suptitle("DFT 酉矩阵结构、Cooley-Tukey 蝶形分治与 $O(N\\log N)$ 极速加速全景", fontsize=14.5, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    save_fig(fig, "ch28_dft_matrix_and_fft_benchmark.png")
    plt.close(fig)


if __name__ == "__main__":
    apply_style()
    run_symbolic_and_numeric_verifications()
    plot_convolution_sliding_and_parseval()
    plot_dft_matrix_and_fft_benchmark()
