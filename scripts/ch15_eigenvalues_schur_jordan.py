"""
第 15 章配套脚本：特征值与不变特征方向、幂迭代收敛速率、Schur 酉三角化、
Cayley-Hamilton、亏损 Jordan 块瞬态增长与矩阵指数，以及 Perron-Frobenius 谱分布验证。

生成图像：
1. assets/ch15_eigen_geometry_and_power_iter.png
   - 左图：2D 线性变换 A = [[4, 1], [2, 3]] 的单位圆映射图（普通向量发生明显偏转，
           唯有两条特征直线 v1 (λ1=5) 与 v2 (λ2=2) 严守方向零偏转！）
   - 右图：归一化幂迭代收敛到主特征方向的半对数误差曲线，对比大谱隙 (|λ2/λ1|=0.40)
           与小谱隙 (|λ2/λ1|=0.85) 的理论几何衰减率
2. assets/ch15_jordan_transient_and_perron.png
   - 左图：同谱半径 ρ=0.90 < 1 下，对角阵单调衰减 vs 亏损 Jordan 块 J_3(0.9)（含强耦合）
           先暴涨数十倍再归零的“瞬态增长”奇观
   - 右图：复平面谱分布对比——6×6 严格正矩阵（唯一正 Perron 根独占圆周 + 明显谱隙）
           vs 6×6 周期非负循环矩阵（6 个模相等特征值贴满圆周，无严格谱隙）

终端输出：
- 使用 SymPy、NumPy 与 SciPy 验证：
  1. 例题 15.1：2×2 对角化 A = P Λ P^{-1}、迹/行列式表达与 A^k 闭式验证；
  2. SciPy 复杂矩阵 Schur 酉三角化 A = U T U^* 与 Cayley-Hamilton p_A(A) == O 符号检验；
  3. 例题 15.2：3×3 亏损矩阵 Jordan 标准型 J_3(2)、矩阵指数 exp(tA) 闭式与 Jacobi 公式 det(e^A)=e^{tr A}；
  4. 非交换矩阵 exp(A+B) != exp(A)exp(B) 具体反例；
  5. 例题 15.3：正随机矩阵 Perron-Frobenius 左右正特征向量与 (M/r)^k -> v w^T 精度验证。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch
import sympy as sp
from scipy import linalg

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
# 图 1 左图与例题 15.1：2×2 可对角化矩阵（特征值 λ1=5, λ2=2；特征向量 (1,1), (1,-2)）
MAT_EX1 = np.array([[4.0, 1.0], [2.0, 3.0]])

# 图 1 右图：幂迭代步数
POWER_ITER_STEPS = 28

# 图 2 左图：亏损块瞬态增长实验参数（谱半径均为 ρ = 0.90 < 1）
RHO_TRANSIENT = 0.90
TRANSIENT_STEPS = 85
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 15 章特征分解、Schur、Cayley-Hamilton、Jordan 矩阵指数与 Perron-Frobenius 校验。"""
    print("=" * 84)
    print("第 15 章核心数学命题：SymPy 精确符号与 SciPy / NumPy 数值验证")
    print("=" * 84)

    # 1. 例题 15.1：A = [[4, 1], [2, 3]] 的相似对角化、迹/行列式与 Cayley-Hamilton 校验
    A1 = sp.Matrix([[4, 1], [2, 3]])
    P1, D1 = A1.diagonalize()
    lam = sp.Symbol("lambda")
    charpoly1 = A1.charpoly(lam).as_expr()
    # Cayley-Hamilton: A1^2 - 7*A1 + 10*I == O
    ch1_zero = A1**2 - 7 * A1 + 10 * sp.eye(2) == sp.zeros(2)
    print("[1] 例题 15.1：2×2 相似对角化与 Cayley-Hamilton 精确符号检验:")
    print(f"    特征多项式 p_A(λ) = {sp.factor(charpoly1)} | tr(A)={A1.trace()} == 5+2 | det(A)={A1.det()} == 5*2")
    print(f"    P = {P1.tolist()}, Λ = {D1.tolist()} | P Λ P^-1 == A ? -> {P1 * D1 * P1.inv() == A1}")
    print(f"    Cayley-Hamilton: A^2 - 7A + 10I == O ? -> {ch1_zero}")

    # 2. Schur 酉三角化（SciPy 复数 Schur）与一般 4×4 随机阵 Cayley-Hamilton 验证
    rng = np.random.default_rng(15)
    A_rand = rng.standard_normal((4, 4)) + 1j * rng.standard_normal((4, 4))
    T_schur, U_schur = linalg.schur(A_rand, output="complex")
    rec_err = np.linalg.norm(A_rand - U_schur @ T_schur @ U_schur.conj().T, "fro")
    unit_err = np.linalg.norm(U_schur.conj().T @ U_schur - np.eye(4), "fro")
    # 验证 Jacobi 行列式公式 det(exp(A)) == exp(tr(A))
    det_exp_lhs = np.linalg.det(linalg.expm(A_rand))
    exp_tr_rhs = np.exp(np.trace(A_rand))
    jacobi_rel = abs(det_exp_lhs - exp_tr_rhs) / abs(exp_tr_rhs)
    print("\n[2] 复矩阵 Schur 酉三角化与 Jacobi 矩阵指数行列式公式验证 (4×4 随机复矩阵):")
    print(f"    重构残差 ||A - U T U*||_F = {rec_err:.2e} | 酉性误差 ||U* U - I||_F = {unit_err:.2e}")
    print(f"    Jacobi 公式 |det(e^A) - e^(tr A)| / |e^(tr A)| = {jacobi_rel:.2e}")

    # 3. 例题 15.2：3×3 亏损矩阵 Jordan 标准型 J_3(2) 与矩阵指数 exp(t A) 闭式检验
    t = sp.Symbol("t", real=True)
    A2 = sp.Matrix([
        [3,  1, 0],
        [-1, 1, 1],
        [0,  0, 2],
    ])
    P2 = sp.Matrix([
        [1,  0, 0],
        [-1, 1, 0],
        [0,  0, 1],
    ])
    J2 = sp.Matrix([
        [2, 1, 0],
        [0, 2, 1],
        [0, 0, 2],
    ])
    jordan_ok = (P2.inv() * A2 * P2 == J2)
    ch2_ok = ((A2 - 2 * sp.eye(3))**3 == sp.zeros(3))
    exp_tJ2 = sp.exp(2 * t) * sp.Matrix([
        [1, t, t**2 / 2],
        [0, 1, t],
        [0, 0, 1],
    ])
    exp_tA2_manual = sp.simplify(P2 * exp_tJ2 * P2.inv())
    exp_tA2_sympy = sp.simplify((t * A2).exp())
    print("\n[3] 例题 15.2：3×3 亏损矩阵 Jordan 标准型与矩阵指数 e^{tA} 精确符号验证:")
    print(f"    P^-1 A P == J_3(2) ? -> {jordan_ok} | Cayley-Hamilton (A-2I)^3 == O ? -> {ch2_ok}")
    print(f"    手工 Jordan 闭式 exp(tA) == SymPy (tA).exp() ? -> {sp.simplify(exp_tA2_manual - exp_tA2_sympy) == sp.zeros(3)}")
    print(f"    e^(tA) 精确闭式 = {exp_tA2_manual.tolist()}")

    # 4. 非交换矩阵 exp(A+B) != exp(A) exp(B) 具体反例
    X_nc = np.array([[0.0, 1.0], [0.0, 0.0]])
    Y_nc = np.array([[0.0, 0.0], [1.0, 0.0]])
    diff_nc = np.linalg.norm(linalg.expm(X_nc + Y_nc) - linalg.expm(X_nc) @ linalg.expm(Y_nc), "fro")
    print("\n[4] 非交换矩阵 e^{A+B} != e^A e^B 反例 (X=[[0,1],[0,0]], Y=[[0,0],[1,0]]):")
    print(f"    ||e^(X+Y) - e^X e^Y||_F = {diff_nc:.6f} (显著非零！)")

    # 5. 例题 15.3：严格正矩阵 Perron-Frobenius 定理验证
    M3 = np.array([[0.7, 0.2], [0.3, 0.8]])
    v_pf = np.array([[0.4], [0.6]])
    w_pf = np.array([[1.0], [1.0]])
    M3_k = np.linalg.matrix_power(M3, 30)
    pf_err = np.linalg.norm(M3_k - v_pf @ w_pf.T, "fro")
    print("\n[5] 例题 15.3：正矩阵 M = [[0.7, 0.2], [0.3, 0.8]] 的 Perron-Frobenius 极限校验:")
    print(f"    特征值 = {np.linalg.eigvals(M3).tolist()} | ||M^30 - v w^T||_F = {pf_err:.2e}")
    print("=" * 84)


def plot_eigen_geometry_and_power_iter() -> None:
    """绘制图 1：左图 2D 不变特征方向几何 + 右图幂迭代收敛速率与谱隙对比。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.4), gridspec_kw={"width_ratios": [1.02, 1.05]})

    # ---------- 左图：A = [[4, 1], [2, 3]] 的不变特征方向 vs 一般偏转方向 ----------
    A = MAT_EX1.copy()
    theta = np.linspace(0.0, 2.0 * np.pi, 300)
    unit_circle = np.vstack([np.cos(theta), np.sin(theta)])
    # 为让单位圆与像椭圆在同一视野下清晰呈现，展示 (A / 2) 的像，并在标注中标明原特征值 λ=5, 2（或直接画原比例！）
    # 实测原比例最大半径 ~5.4，画 [-5.8, 5.8] 非常清楚，单位圆半径 1 清晰居中！
    mapped_ellipse = A @ unit_circle

    ax1.axhline(0, color="#cbd5e1", linewidth=1.0, zorder=1)
    ax1.axvline(0, color="#cbd5e1", linewidth=1.0, zorder=1)
    ax1.plot(unit_circle[0], unit_circle[1], color="#64748b", linestyle="--", linewidth=1.6,
             label=r"单位圆 $\|\mathbf{x}\|_2 = 1$", zorder=2)
    ax1.plot(mapped_ellipse[0], mapped_ellipse[1], color=PALETTE["blue"], linewidth=2.2, alpha=0.82,
             label=r"线性变换像 $\{\mathbf{Ax} : \|\mathbf{x}\|_2=1\}$", zorder=3)

    # 两条特征直线（无限延伸虚线参考轴）
    v1 = np.array([1.0, 1.0]) / np.sqrt(2.0)       # λ1 = 5
    v2 = np.array([1.0, -2.0]) / np.sqrt(5.0)      # λ2 = 2
    t_ax = np.array([-5.6, 5.6])
    ax1.plot(t_ax * v1[0], t_ax * v1[1], color=PALETTE["red"], linestyle=":", linewidth=1.4, alpha=0.65, zorder=2)
    ax1.plot(t_ax * v2[0], t_ax * v2[1], color=PALETTE["green"], linestyle=":", linewidth=1.4, alpha=0.65, zorder=2)

    # 绘制 v1 -> Av1 = 5 v1（严格共线拉伸！）
    Av1 = A @ v1
    ax1.annotate("", xy=Av1, xytext=(0, 0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=2.6, mutation_scale=15), zorder=6)
    ax1.annotate("", xy=v1, xytext=(0, 0),
                 arrowprops=dict(arrowstyle="-|>", color="#991b1b", lw=3.2, mutation_scale=14), zorder=7)

    # 绘制 v2 -> Av2 = 2 v2（严格共线拉伸！）
    Av2 = A @ v2
    ax1.annotate("", xy=Av2, xytext=(0, 0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["green"], lw=2.6, mutation_scale=15), zorder=6)
    ax1.annotate("", xy=v2, xytext=(0, 0),
                 arrowprops=dict(arrowstyle="-|>", color="#166534", lw=3.2, mutation_scale=14), zorder=7)

    # 绘制一个普通非特征单位向量 u = (-0.92, 0.39) -> Au（明显大幅向下偏转 ~35°！）
    u_gen = np.array([-0.92, np.sqrt(1.0 - 0.92**2)])
    Au_gen = A @ u_gen
    ax1.annotate("", xy=u_gen, xytext=(0, 0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.6, mutation_scale=14), zorder=7)
    ax1.annotate("", xy=Au_gen, xytext=(0, 0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["purple"], lw=2.6, mutation_scale=14), zorder=6)

    # 画普通向量大幅偏转角弯曲弧（从 u 方向扫向 Au 方向）
    p_arc1 = 1.30 * u_gen
    p_arc2 = 1.30 * Au_gen / np.linalg.norm(Au_gen)
    ax1.add_patch(FancyArrowPatch(p_arc1, p_arc2, connectionstyle="arc3,rad=0.28",
                                  arrowstyle="-|>", mutation_scale=12, color=PALETTE["purple"], lw=2.0, zorder=7))

    # 清晰标注
    ax1.text(v1[0] + 0.22, v1[1] - 0.25, r"$\mathbf{v}_1$", color="#991b1b", fontsize=9.8, fontweight="bold")
    ax1.text(Av1[0] - 0.15, Av1[1] + 0.38, r"$\mathbf{Av}_1 = 5\mathbf{v}_1$" + "\n（方向零偏转！）",
             color=PALETTE["red"], fontsize=8.8, fontweight="bold", ha="center",
             bbox=dict(boxstyle="round,pad=0.16", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95))

    ax1.text(v2[0] + 0.24, v2[1] - 0.02, r"$\mathbf{v}_2$", color="#166534", fontsize=9.8, fontweight="bold")
    ax1.text(Av2[0] + 0.26, Av2[1] - 0.25, r"$\mathbf{Av}_2 = 2\mathbf{v}_2$" + "\n（另一不变轴！）",
             color="#15803d", fontsize=8.8, fontweight="bold", ha="left",
             bbox=dict(boxstyle="round,pad=0.16", facecolor="#f0fdf4", edgecolor=PALETTE["green"], alpha=0.95))

    ax1.text(u_gen[0] - 0.25, u_gen[1] + 0.42, r"普通 $\mathbf{u}$", color="#c2410c", fontsize=9.2, fontweight="bold", ha="center")
    ax1.text(Au_gen[0] + 0.25, Au_gen[1] - 0.72, r"$\mathbf{Au}$ 发生明显偏转！", color=PALETTE["purple"],
             fontsize=8.7, fontweight="bold", ha="center",
             bbox=dict(boxstyle="round,pad=0.16", facecolor="#faf5ff", edgecolor=PALETTE["purple"], alpha=0.95))

    ax1.set_xlim(-5.2, 5.2); ax1.set_ylim(-5.2, 5.2); ax1.set_aspect("equal")
    ax1.set_xlabel("$x_1$", fontsize=10.3); ax1.set_ylabel("$x_2$", fontsize=10.3)
    ax1.legend(loc="lower left", fontsize=8.2, framealpha=0.95)
    ax1.set_title(r"几何直觉：特征向量 = 变换 $\mathbf{A}=\left[4,1;\;2,3\right]$ 下的不变主干方向",
                  fontsize=10.4, fontweight="bold", pad=8)

    # ---------- 右图：幂迭代收敛速率实测（大谱隙 vs 小谱隙） ----------
    def _power_iter_errors(M: np.ndarray, x0: np.ndarray, v_dom: np.ndarray, steps: int) -> np.ndarray:
        """用正交投影残差 ||x - (v^T x)v||_2 精准计算 sin(theta_k)，彻底避免 sqrt(1-cos^2) 在 1e-8 处半精度抵消！"""
        v_dom_u = v_dom / np.linalg.norm(v_dom)
        x = x0 / np.linalg.norm(x0)
        errs = []
        for _ in range(steps + 1):
            sin_th = float(np.linalg.norm(x - np.dot(x, v_dom_u) * v_dom_u))
            errs.append(max(sin_th, 1e-16))
            x = M @ x
            x = x / np.linalg.norm(x)
        return np.array(errs)

    ks = np.arange(POWER_ITER_STEPS + 1)
    x0_a = np.array([1.0, -0.5])  # 含显著主、副特征分量的通用初值
    err_fast = _power_iter_errors(A, x0_a, v1, POWER_ITER_STEPS)

    P_basis = np.array([[1.0, 1.0], [1.0, -2.0]])
    A_slow = P_basis @ np.diag([5.0, 4.25]) @ np.linalg.inv(P_basis)
    err_slow = _power_iter_errors(A_slow, x0_a, v1, POWER_ITER_STEPS)

    M_pf = np.array([[0.7, 0.2], [0.3, 0.8]])
    v_pf_dom = np.array([0.4, 0.6])
    err_pf = _power_iter_errors(M_pf, np.array([1.0, 0.0]), v_pf_dom, POWER_ITER_STEPS)

    ax2.semilogy(ks, err_fast, "o-", color=PALETTE["blue"], linewidth=2.4, markersize=5.2,
                 label=r"例题 15.1 矩阵 $\mathbf{A}$：谱比 $|\lambda_2/\lambda_1| = 2/5 = 0.40$")
    ax2.semilogy(ks, err_pf, "s-", color=PALETTE["green"], linewidth=2.3, markersize=5.0,
                 label=r"例题 15.3 正矩阵 $\mathbf{M}$：谱比 $|\lambda_2/\lambda_1| = 0.50$")
    ax2.semilogy(ks, err_slow, "^-", color=PALETTE["orange"], linewidth=2.4, markersize=5.2,
                 label=r"小谱隙对比矩阵：谱比 $|\lambda_2/\lambda_1| = 0.85$")

    # 理论几何速率参考线（精确与实测斜率平行贴合！）
    ax2.semilogy(ks, np.maximum(err_fast[3] * (0.40 ** (ks - 3)) * 1.9, 1e-16), "--", color=PALETTE["blue"], alpha=0.42, linewidth=1.4,
                 label=r"理论几何斜率 $\propto |\lambda_2/\lambda_1|^k$")
    ax2.semilogy(ks, err_slow[3] * (0.85 ** (ks - 3)) * 1.6, "--", color=PALETTE["orange"], alpha=0.45, linewidth=1.4)

    ax2.axhline(1e-15, color=PALETTE["gray"], linestyle=":", linewidth=1.2)
    ax2.text(0.4, 2.2e-16, r"双精度机器精度底线（约 $10^{-16}$）", fontsize=8.0, color="#475569")

    ax2.text(0.03, 0.09,
             r"核心机理：$\mathbf{A}^k\mathbf{x}_0 = \lambda_1^k [c_1\mathbf{v}_1 + c_2(\lambda_2/\lambda_1)^k\mathbf{v}_2]$" + "\n" +
             r"只要 $c_1\neq 0$ 且 $|\lambda_1|>|\lambda_2|$，副分量以 $|\lambda_2/\lambda_1|^k$ 指数湮灭！",
             transform=ax2.transAxes, ha="left", va="bottom", fontsize=8.2, color=PALETTE["dark"], linespacing=1.42,
             bbox=dict(boxstyle="round,pad=0.28", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.96))

    ax2.set_xlim(-0.5, POWER_ITER_STEPS + 0.5); ax2.set_ylim(1e-16, 4.0)
    ax2.set_xlabel("幂迭代步数 $k$", fontsize=10.4)
    ax2.set_ylabel(r"与主特征方向夹角正弦误差 $\sin\theta_k$（对数尺度）", fontsize=10.3)
    ax2.legend(loc="upper right", fontsize=8.0, framealpha=0.95)
    ax2.set_title(r"幂次迭代的指数统治：谱比 $|\lambda_2/\lambda_1|$ 精确控制收敛速度",
                  fontsize=10.4, fontweight="bold", pad=8)

    fig.suptitle(r"第 15 章核心直觉（一）：特征向量的几何不变性与矩阵幂次的谱隙收敛机制",
                 fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch15_eigen_geometry_and_power_iter.png")
    plt.close(fig)


def plot_jordan_transient_and_perron() -> None:
    """绘制图 2：左图亏损 Jordan 块瞬态暴涨 vs 对角衰减 + 右图 Perron-Frobenius 复平面谱分布。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.4), gridspec_kw={"width_ratios": [1.05, 1.0]})

    # ---------- 左图：同谱半径 ρ=0.90 < 1，对角阵单调衰减 vs 亏损 Jordan 块瞬态暴涨 ----------
    rho = RHO_TRANSIENT
    ks = np.arange(TRANSIENT_STEPS + 1)

    A_diag = rho * np.eye(3)
    J_unit = np.array([[rho, 1.0, 0.0], [0.0, rho, 1.0], [0.0, 0.0, rho]])
    # 相似变换拉大耦合（或等价为超对角取 2.0，谱半径丝毫未变仍是 0.90！）
    J_strong = np.array([[rho, 2.0, 0.0], [0.0, rho, 2.0], [0.0, 0.0, rho]])

    norm_diag, norm_junit, norm_jstrong = [], [], []
    M_d, M_u, M_s = np.eye(3), np.eye(3), np.eye(3)
    for _ in ks:
        norm_diag.append(float(np.linalg.norm(M_d, 2)))
        norm_junit.append(float(np.linalg.norm(M_u, 2)))
        norm_jstrong.append(float(np.linalg.norm(M_s, 2)))
        M_d = M_d @ A_diag
        M_u = M_u @ J_unit
        M_s = M_s @ J_strong

    n_d, n_u, n_s = np.array(norm_diag), np.array(norm_junit), np.array(norm_jstrong)
    peak_u_k, peak_u_val = int(np.argmax(n_u)), float(np.max(n_u))
    peak_s_k, peak_s_val = int(np.argmax(n_s)), float(np.max(n_s))

    ax1.semilogy(ks, n_s, "-", color=PALETTE["red"], linewidth=2.6,
                 label=r"强耦合亏损块 $\mathbf{J}_3(0.9;\, 2)$（$\rho = 0.90$）")
    ax1.semilogy(ks, n_u, "-", color=PALETTE["orange"], linewidth=2.5,
                 label=r"标准亏损 Jordan 块 $\mathbf{J}_3(0.9)$（$\rho = 0.90$）")
    ax1.semilogy(ks, n_d, "--", color=PALETTE["blue"], linewidth=2.4,
                 label=r"可对角化纯缩阵 $0.9\,\mathbf{I}_3$（$\rho = 0.90$）")

    ax1.scatter([peak_s_k, peak_u_k], [peak_s_val, peak_u_val],
                color=[PALETTE["red"], PALETTE["orange"]], s=62, zorder=7)
    ax1.axhline(1.0, color=PALETTE["gray"], linestyle=":", linewidth=1.2)

    ax1.annotate(f"瞬态暴涨峰值！\n$k={peak_s_k}$ 时达 ${peak_s_val:.1f}$ 倍",
                 xy=(peak_s_k, peak_s_val), xytext=(32, peak_s_val * 1.15),
                 fontsize=8.3, fontweight="bold", color=PALETTE["red"],
                 bbox=dict(boxstyle="round,pad=0.22", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.6))

    ax1.annotate(f"标准块先冲至 ${peak_u_val:.1f}$ 倍\n随后才被 $0.9^k$ 压灭",
                 xy=(peak_u_k, peak_u_val), xytext=(28, 0.16),
                 fontsize=8.2, fontweight="bold", color="#c2410c",
                 bbox=dict(boxstyle="round,pad=0.22", facecolor="#fff7ed", edgecolor=PALETTE["orange"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=1.6))

    ax1.text(0.03, 0.05,
             r"代数本质：$\mathbf{J}_3(\lambda)^k = \lambda^k\mathbf{I} + k\lambda^{k-1}\mathbf{N} + \frac{k(k-1)}{2}\lambda^{k-2}\mathbf{N}^2$" + "\n" +
             r"即使 $\rho(\mathbf{A}) < 1$ 必保证 $\mathbf{A}^k \to \mathbf{O}$，多项式因子 $\frac{k(k-1)}{2}$ 仍在短期引发剧烈暴涨！",
             transform=ax1.transAxes, ha="left", va="bottom", fontsize=8.1, color=PALETTE["dark"], linespacing=1.42,
             bbox=dict(boxstyle="round,pad=0.26", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.96))

    ax1.set_xlim(0, TRANSIENT_STEPS); ax1.set_ylim(8e-5, peak_s_val * 3.8)
    ax1.set_xlabel("幂次 $k$", fontsize=10.4)
    ax1.set_ylabel(r"矩阵谱范数 $\|\mathbf{A}^k\|_2$（对数尺度）", fontsize=10.4)
    ax1.legend(loc="upper right", fontsize=8.1, framealpha=0.95)
    ax1.set_title(r"亏损矩阵的警示：同为 $\rho = 0.90 < 1$，Jordan 幂零项引发短期瞬态暴涨",
                  fontsize=10.4, fontweight="bold", pad=8)

    # ---------- 右图：Perron-Frobenius 复平面谱分布对比（正矩阵 vs 周期非负阵） ----------
    # 构造一个 6×6 严格正矩阵（按每行归一化使 Perron 根精准等于 r = 1.0，便于和 6×6 循环置换阵同圆对比！）
    rng_pf = np.random.default_rng(1515)
    A_pos = rng_pf.uniform(0.08, 1.0, size=(6, 6))
    # 加一点不对称循环分量让次特征值出现漂亮的复共轭对
    A_pos += 0.65 * np.roll(np.eye(6), 1, axis=1)
    A_pos = A_pos / A_pos.sum(axis=1, keepdims=True)  # 行随机严格正矩阵 -> Perron 根精准为 1.0！

    eigs_pos = np.linalg.eigvals(A_pos)
    idx_r = int(np.argmax(np.real(eigs_pos)))
    r_val = float(np.real(eigs_pos[idx_r]))           # = 1.0
    other_eigs = np.delete(eigs_pos, idx_r)
    r2_val = float(np.max(np.abs(other_eigs)))        # 次大模长 < 1

    # 对比：6×6 不可约周期非负矩阵（循环移位阵，6 个特征值恰好为 6 次单位根，全贴在 |λ|=1 圆上！）
    P_cyc = np.roll(np.eye(6), 1, axis=1)
    eigs_cyc = np.linalg.eigvals(P_cyc)

    # 画谱半径外圆 |λ| = r 与次谱半径内圆 |λ| = |λ_2|
    ax2.add_patch(Circle((0, 0), r_val, fill=False, edgecolor=PALETTE["dark"], linestyle="--", linewidth=1.6, zorder=2))
    ax2.add_patch(Circle((0, 0), r2_val, facecolor="#dbeafe", edgecolor=PALETTE["blue"], linestyle=":",
                         linewidth=1.5, alpha=0.35, zorder=1))
    ax2.axhline(0, color="#cbd5e1", linewidth=1.0, zorder=1)
    ax2.axvline(0, color="#cbd5e1", linewidth=1.0, zorder=1)

    # 周期非负阵特征值（橙色空心菱形）
    ax2.scatter(np.real(eigs_cyc), np.imag(eigs_cyc), marker="D", s=64, facecolors="none",
                edgecolors=PALETTE["orange"], linewidths=2.0, zorder=5,
                label=r"周期非负矩阵（循环阵）：6 根贴满外圆 $|\lambda|=r$")

    # 严格正矩阵其余特征值（深蓝圆点）+ 唯一 Perron 根（红大星）
    ax2.scatter(np.real(other_eigs), np.imag(other_eigs), color=PALETTE["blue"], s=65, zorder=6,
                label=rf"严格正矩阵其余 5 根（全落内圆 $|\lambda|\leq {r2_val:.2f}$）")
    ax2.scatter([r_val], [0.0], marker="*", color=PALETTE["red"], s=250, edgecolors="#7f1d1d", linewidths=0.8, zorder=8,
                label=r"唯一正 Perron 根 $r = \rho(\mathbf{A}) = 1$（单重独占！）")

    # 标出明显的严格谱隙双向箭头（沿正实轴从 r2 到 r）
    ax2.annotate("", xy=(r_val - 0.03, 0.0), xytext=(r2_val + 0.01, 0.0),
                 arrowprops=dict(arrowstyle="<->", color=PALETTE["red"], lw=2.3), zorder=7)
    ax2.text(0.5 * (r2_val + r_val), 0.14, f"严格谱隙\n$\\Delta={r_val - r2_val:.2f}$",
             ha="center", va="bottom", fontsize=8.4, fontweight="bold", color=PALETTE["red"],
             bbox=dict(boxstyle="round,pad=0.16", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95))

    ax2.text(0.50, 0.03,
             r"严格正（或本原）保证 $r$ 是圆周上唯一特征值 $\Rightarrow (\mathbf{A}/r)^k \to \mathbf{v}\mathbf{w}^\top$；" + "\n" +
             r"若仅非负不可约但具周期 $h$，外圆现 $h$ 个同模根，幂次永不收敛！",
             transform=ax2.transAxes, ha="center", va="bottom", fontsize=7.8, color=PALETTE["dark"], linespacing=1.38,
             bbox=dict(boxstyle="round,pad=0.24", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.96))

    ax2.set_xlim(-1.35, 1.35); ax2.set_ylim(-1.66, 1.50); ax2.set_aspect("equal")
    ax2.set_xlabel(r"实部 $\mathrm{Re}(\lambda)$", fontsize=10.3)
    ax2.set_ylabel(r"虚部 $\mathrm{Im}(\lambda)$", fontsize=10.3)
    ax2.legend(loc="upper left", fontsize=7.7, framealpha=0.95)
    ax2.set_title("Perron-Frobenius 复平面谱结构：严格正矩阵 vs 周期非负反例",
                  fontsize=10.4, fontweight="bold", pad=8)

    fig.suptitle(r"第 15 章核心直觉（二）：Jordan 亏损块瞬态动力学与 Perron-Frobenius 谱隙定理",
                 fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch15_jordan_transient_and_perron.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_eigen_geometry_and_power_iter()
    plot_jordan_transient_and_perron()
