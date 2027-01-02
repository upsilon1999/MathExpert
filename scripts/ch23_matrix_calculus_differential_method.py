"""
第 23 章配套脚本：矩阵微积分系统微分法（Magnus-Neudecker 框架）、
SymPy 精确符号核验（逆矩阵/对数行列式/对称约束陷阱/vec 雅可比与交换矩阵）、
前向差分 vs 中心差分 vs 复步微分（Complex-Step）数值梯度检验，以及
计算图前向（JVP）/反向（VJP）伴随回传与 -ln det(X) 海森矩阵可视化。

生成图像：
1. assets/ch23_finite_diff_vs_complex_step.png
   - 左图：例题 23.1 综合矩阵函数 f(X) = tr(S X^{-1}) + ln det(X) + 1/2 ||AX - I||_F^2 的
           前向差分 O(h)、中心差分 O(h^2) 与复步微分 Im(f(X+ihE))/h 误差随步长 h 变化对比；
   - 右图：复合映射计算图求完整雅可比时，前向模式（JVP，成本 O(n)）与反向模式（VJP，成本 O(m)）
           随输入/输出维数比变化的理论与实测计算开销对比。
2. assets/ch23_dag_forward_reverse_and_hessian.png
   - 左图：例题 23.2 复合泛函 L(W, V) = 1/2 ||V σ(WX) - Y||_F^2 的计算图（DAG）结构：
           上方展示前向求值流，下方展示矩阵微分法等价导出的反向 VJP 伴随回传流；
   - 右图：例题 23.3 中 f(X) = -ln det(X)（3×3 正定阵）的 9×9 精确海森矩阵 H_f = X^{-1} ⊗ X^{-1}
           热力图（叠加全正特征值谱与二阶数值差分核验精度标注）。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import sympy as sp

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
RNG_SEED = 23
STEP_H_GRID = np.logspace(-15, -1, 55)
COMPLEXITY_DIM_GRID = np.logspace(0, 4, 80)
# ==============================================================================


def vec_col(M: np.ndarray) -> np.ndarray:
    """按列拉直矩阵为 1D 向量（Fortran 列优先顺序，严格匹配第 18 章 vec 定义）。"""
    return M.reshape(-1, order="F")


def commutation_matrix(m: int, n: int) -> np.ndarray:
    """构造交换矩阵 K_{m,n} ∈ R^{mn × mn}，满足 K_{m,n} vec(X) = vec(X^T)（X ∈ R^{m×n}）。"""
    K = np.zeros((m * n, m * n), dtype=float)
    for i in range(m):
        for j in range(n):
            # X_{ij} 在 vec(X) 中的索引为 j*m + i；在 vec(X^T) 中的索引为 i*n + j
            K[i * n + j, j * m + i] = 1.0
    return K


def run_symbolic_and_numeric_verifications() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """用 SymPy 与 NumPy 全量核验第 23 章全部核心法则、陷阱、例题与练习题。"""
    print("=" * 88)
    print("第 23 章矩阵微积分系统微分法：SymPy 精确符号 + NumPy 数值双重验证")
    print("=" * 88)

    # 1. SymPy 2×2 自由矩阵 vs 对称约束矩阵对 ln det(X) 与 X^{-1} 的精确符号核验
    x11, x12, x21, x22 = sp.symbols("x11 x12 x21 x22", real=True)
    X_gen = sp.Matrix([[x11, x12], [x21, x22]])
    f_logdet_gen = sp.log(X_gen.det())
    grad_logdet_gen = sp.Matrix([
        [sp.diff(f_logdet_gen, x11), sp.diff(f_logdet_gen, x12)],
        [sp.diff(f_logdet_gen, x21), sp.diff(f_logdet_gen, x22)],
    ])
    diff_gen = sp.simplify(grad_logdet_gen - X_gen.inv().T)

    # 施加对称约束 x21 = x12（仅有 3 个独立变量 x11, x12, x22）
    X_sym = sp.Matrix([[x11, x12], [x12, x22]])
    f_logdet_sym = sp.log(X_sym.det())
    # 对称独立变量求导：非对角元 ∂/∂x12 吃进 (1,2) 与 (2,1) 两份贡献！
    grad_sym_raw = sp.Matrix([
        [sp.diff(f_logdet_sym, x11), sp.diff(f_logdet_sym, x12)],
        [sp.diff(f_logdet_sym, x12), sp.diff(f_logdet_sym, x22)],
    ])
    X_sym_inv = X_sym.inv()
    expected_sym = 2 * X_sym_inv - sp.diag(X_sym_inv[0, 0], X_sym_inv[1, 1])
    diff_sym = sp.simplify(grad_sym_raw - expected_sym)

    print("[1] SymPy 精确校验 ln det(X) 求导与对称约束陷阱:")
    print(f"    自由方阵: ∂(ln det X)/∂X - X^(-T) = {diff_gen.tolist()}（精确恒零！）")
    print(f"    对称约束: ∂(ln det X)/∂X_sym - (2 X^(-1) - diag(X^(-1))) = {diff_sym.tolist()}（精确恒零！）")

    # 2. SymPy 校验矩阵对矩阵 vec 雅可比：∂vec(X^{-1})/∂vec(X) == -(X^{-T} ⊗ X^{-1})
    X_inv_vec = sp.Matrix([X_gen.inv()[0, 0], X_gen.inv()[1, 0], X_gen.inv()[0, 1], X_gen.inv()[1, 1]])
    X_vec = sp.Matrix([x11, x21, x12, x22])
    J_inv_sym = X_inv_vec.jacobian(X_vec)
    kron_inv = -sp.kronecker_product(X_gen.inv().T, X_gen.inv())
    diff_vec_inv = sp.simplify(J_inv_sym - kron_inv)

    # 同时校验交换矩阵 K_{2,3} vec(M) == vec(M^T)
    rng = np.random.default_rng(RNG_SEED)
    M_test = rng.standard_normal((2, 3))
    K23 = commutation_matrix(2, 3)
    err_comm = np.max(np.abs(K23 @ vec_col(M_test) - vec_col(M_test.T)))
    print("\n[2] 矩阵对矩阵 vec 雅可比与交换矩阵 K_{m,n} 核验:")
    print(f"    SymPy 差 ∂vec(X^(-1))/∂vec(X) - (-X^(-T) ⊗ X^(-1)) = {diff_vec_inv.tolist()}（全零！）")
    print(f"    交换矩阵检验 max|K_(2,3) vec(M) - vec(M^T)| = {err_comm:.2e}")

    # 3. 例题 23.1：f(X) = tr(S X^{-1}) + ln det(X) + 1/2 ||A X - I||_F^2 梯度解析 vs 复步核验
    n = 4
    B1 = rng.standard_normal((n, n))
    B2 = rng.standard_normal((n, n))
    S = B1.T @ B1 + 1.5 * np.eye(n)
    X_ex1 = B2.T @ B2 + 1.2 * np.eye(n)
    A_ex1 = rng.standard_normal((n, n)) * 0.6

    def f_ex1(X_mat: np.ndarray) -> complex | float:
        # 兼容实数与复数输入的纯矩阵函数（便于直接做复步微分！）
        X_inv = np.linalg.inv(X_mat)
        # 复数对数行列式直接用 log(det(X))，因为 X 在实正定邻域内 det(X) 靠近正实轴无分支割线问题
        logdet = np.log(np.linalg.det(X_mat))
        R = A_ex1 @ X_mat - np.eye(n)
        return np.trace(S @ X_inv) + logdet + 0.5 * np.sum(R * R)

    X_inv_ex1 = np.linalg.inv(X_ex1)
    grad_ex1_exact = (-X_inv_ex1.T @ S.T @ X_inv_ex1.T
                      + X_inv_ex1.T
                      + A_ex1.T @ (A_ex1 @ X_ex1 - np.eye(n)))

    # 复步微分检验（h = 1e-12）
    h_cs = 1e-12
    grad_ex1_cs = np.zeros_like(X_ex1)
    for i in range(n):
        for j in range(n):
            E_ij = np.zeros((n, n), dtype=complex)
            E_ij[i, j] = 1j * h_cs
            grad_ex1_cs[i, j] = np.imag(f_ex1(X_ex1 + E_ij)) / h_cs
    err_ex1 = np.max(np.abs(grad_ex1_cs - grad_ex1_exact))
    print("\n[3] 例题 23.1（f(X) = tr(S X^{-1}) + ln det(X) + 1/2 ||A X - I||_F^2, 4×4）:")
    print(f"    解析梯度 vs 复步微分（h=1e-12）最大绝对误差 = {err_ex1:.3e}（直达机器精度！）")

    # 4. 例题 23.2：复合泛函 L(W, V) = 1/2 ||V σ(W X) - Y||_F^2（σ = tanh）反向 VJP 核验
    k, m, d, N = 3, 5, 4, 6
    W = rng.standard_normal((m, d)) * 0.5
    V = rng.standard_normal((k, m)) * 0.5
    X_in = rng.standard_normal((d, N))
    Y_tgt = rng.standard_normal((k, N))

    def L_ex2(W_mat: np.ndarray, V_mat: np.ndarray) -> float:
        R = V_mat @ np.tanh(W_mat @ X_in) - Y_tgt
        return 0.5 * float(np.sum(R * R))

    # 解析矩阵微分法 / 反向 VJP 伴随回传
    Z = W @ X_in
    H = np.tanh(Z)
    R = V @ H - Y_tgt
    dL_dV = R @ H.T
    dL_dH = V.T @ R
    dL_dZ = dL_dH * (1.0 - H**2)       # σ'(Z) = sech^2(Z) = 1 - tanh^2(Z)
    dL_dW = dL_dZ @ X_in.T

    # 中心差分独立校验（h = 1e-6）
    h_cd = 1e-6
    dL_dW_num = np.zeros_like(W)
    for i in range(m):
        for j in range(d):
            dW = np.zeros_like(W); dW[i, j] = h_cd
            dL_dW_num[i, j] = (L_ex2(W + dW, V) - L_ex2(W - dW, V)) / (2.0 * h_cd)
    dL_dV_num = np.zeros_like(V)
    for i in range(k):
        for j in range(m):
            dV = np.zeros_like(V); dV[i, j] = h_cd
            dL_dV_num[i, j] = (L_ex2(W, V + dV) - L_ex2(W, V - dV)) / (2.0 * h_cd)
    print("\n[4] 例题 23.2（复合泛函 L(W, V) = 1/2 ||V tanh(WX) - Y||_F^2 反向微分核验）:")
    print(f"    ∂L/∂V 中心差分最大误差 = {np.max(np.abs(dL_dV - dL_dV_num)):.3e}")
    print(f"    ∂L/∂W 中心差分最大误差 = {np.max(np.abs(dL_dW - dL_dW_num)):.3e}")

    # 5. 例题 23.3：f(X) = -ln det(X)（3×3 SPD 阵）的 9×9 海森精确校验：
    #    - 一般无约束阵 GL(3) 上真实海森为 H_gen = K_{3,3} (X^{-T} ⊗ X^{-1})（不定：反对称方向负！）
    #    - 限制在对称锥 S^3_{++}（对称增量 dX = dX^T 满足 K_{3,3} vec(dX) = vec(dX)）上坍缩为 X^{-1} ⊗ X^{-1}（严格正定！）
    X_ex3 = np.array([[2.4, -0.7, 0.3], [-0.7, 1.9, -0.5], [0.3, -0.5, 2.1]], dtype=float)
    X3_inv = np.linalg.inv(X_ex3)
    K33 = commutation_matrix(3, 3)
    H_spd_sym = np.kron(X3_inv, X3_inv)
    H_gen_exact = K33 @ H_spd_sym

    # 用梯度函数 g(X) = -X^{-T} 的中心差分数值求 9×9 无约束海森矩阵
    h_hess = 1e-6
    H_num = np.zeros((9, 9), dtype=float)
    for col in range(9):
        e_vec = np.zeros(9); e_vec[col] = h_hess
        E_mat = e_vec.reshape((3, 3), order="F")
        g_plus = vec_col(-np.linalg.inv(X_ex3 + E_mat).T)
        g_minus = vec_col(-np.linalg.inv(X_ex3 - E_mat).T)
        H_num[:, col] = (g_plus - g_minus) / (2.0 * h_hess)
    err_hess_gen = np.max(np.abs(H_gen_exact - H_num))
    eig_gen = np.linalg.eigvalsh(H_gen_exact)
    eig_sym_cone = np.linalg.eigvalsh(H_spd_sym)
    print("\n[5] 例题 23.3（f(X) = -ln det(X) 的 9×9 海森矩阵精准深度核验）:")
    print(f"    无约束 GL(3) 海森 H_gen = K_(3,3)(X^(-1)⊗X^(-1)) vs 数值差分最大误差 = {err_hess_gen:.3e}（精确吻合！）")
    print(f"    无约束海森特征值范围 = [{eig_gen.min():.4f}, {eig_gen.max():.4f}]（含 3 个反对称负特征值 ⇒ GL(3) 上非凸！）")
    print(f"    对称锥增量 dX=dX^T 上 X^(-1)⊗X^(-1) 特征值范围 = [{eig_sym_cone.min():.4f}, {eig_sym_cone.max():.4f}]（全严格正 ⇒ S^3_++ 上严格凸！）")
    print("=" * 88)

    return S, X_ex1, A_ex1, X_ex3


def plot_diff_methods_and_ad_cost(S: np.ndarray, X_ex1: np.ndarray, A_ex1: np.ndarray) -> None:
    """生成图 1：数值梯度三种方法步长误差 V 形图 + 前向（JVP）vs 反向（VJP）复杂度对比图。"""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.5))

    # ==================== 左图：前向差分 vs 中心差分 vs 复步微分误差曲线 ====================
    n = X_ex1.shape[0]
    X_inv = np.linalg.inv(X_ex1)
    grad_exact = -X_inv.T @ S.T @ X_inv.T + X_inv.T + A_ex1.T @ (A_ex1 @ X_ex1 - np.eye(n))

    def f_eval(M: np.ndarray) -> complex | float:
        R = A_ex1 @ M - np.eye(n)
        return np.trace(S @ np.linalg.inv(M)) + np.log(np.linalg.det(M)) + 0.5 * np.sum(R * R)

    f0 = float(np.real(f_eval(X_ex1)))
    err_fwd, err_cen, err_cs = [], [], []

    for h in STEP_H_GRID:
        g_f = np.zeros((n, n))
        g_c = np.zeros((n, n))
        g_s = np.zeros((n, n))
        for i in range(n):
            for j in range(n):
                E = np.zeros((n, n))
                E[i, j] = h
                fp = float(np.real(f_eval(X_ex1 + E)))
                fm = float(np.real(f_eval(X_ex1 - E)))
                g_f[i, j] = (fp - f0) / h
                g_c[i, j] = (fp - fm) / (2.0 * h)
                g_s[i, j] = np.imag(f_eval(X_ex1 + 1j * E)) / h
        err_fwd.append(np.max(np.abs(g_f - grad_exact)))
        err_cen.append(np.max(np.abs(g_c - grad_exact)))
        # 避免精确 0 在 log 轴消失，下限截到 1e-16（机器精度底噪）
        err_cs.append(max(np.max(np.abs(g_s - grad_exact)), 1.2e-16))

    ax1.loglog(STEP_H_GRID, err_fwd, color=PALETTE["red"], marker="o", ms=3.8, lw=2.1,
               label=r"前向差分 $\frac{f(\mathbf{X}+h\mathbf{E})-f(\mathbf{X})}{h}$（最佳 $\sim 10^{-7}$）")
    ax1.loglog(STEP_H_GRID, err_cen, color=PALETTE["blue"], marker="s", ms=3.8, lw=2.1,
               label=r"中心差分 $\frac{f(\mathbf{X}+h\mathbf{E})-f(\mathbf{X}-h\mathbf{E})}{2h}$（最佳 $\sim 10^{-10}$）")
    ax1.loglog(STEP_H_GRID, err_cs, color=PALETTE["green"], marker="^", ms=4.2, lw=2.3,
               label=r"复步微分 $\mathrm{Im}(f(\mathbf{X}+ih\mathbf{E}))/h$（无抵消，直达 $10^{-15}$！）")

    # 绘制截断误差理论参考斜率 O(h) 与 O(h^2)
    h_ref = np.array([1e-4, 1e-1])
    ax1.loglog(h_ref, 8.0 * h_ref, color=PALETTE["red"], ls=":", lw=1.4, alpha=0.8)
    ax1.loglog(h_ref, 12.0 * h_ref**2, color=PALETTE["blue"], ls=":", lw=1.4, alpha=0.8)
    ax1.text(2.2e-2, 1.4e0, "$O(h)$", color=PALETTE["red"], fontsize=9.0, fontweight="bold")
    ax1.text(2.5e-2, 1.2e-3, "$O(h^2)$", color=PALETTE["blue"], fontsize=9.0, fontweight="bold")

    ax1.axhline(np.finfo(float).eps, color=PALETTE["gray"], ls="--", lw=1.2, alpha=0.8)
    ax1.text(1.5e-15, 4.8e-16, r"双精度机器精度 $\epsilon_{\mathrm{mach}}\approx 2.2\times 10^{-16}$",
             color=PALETTE["gray"], fontsize=8.4)
    ax1.annotate("减法灾难性抵消\n主导误差反弹！", xy=(2e-11, 2e-3), xytext=(4e-10, 1.8e-1),
                 color=PALETTE["dark"], fontsize=8.5,
                 arrowprops=dict(arrowstyle="->", color=PALETTE["dark"], lw=1.2),
                 bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor="#cccccc", alpha=0.94))

    ax1.set_ylim(5e-17, 1e2)
    ax1.set_xlabel("扰动步长 $h$（对数尺度）")
    ax1.set_ylabel(r"最大元素梯度误差 $\|\hat{\mathbf{G}} - \partial f/\partial\mathbf{X}\|_{\max}$")
    ax1.set_title("例题 23.1 矩阵梯度数值检验：有限差分 vs 复步微分", pad=10)
    ax1.legend(loc="lower left", bbox_to_anchor=(0.01, 0.14), fontsize=8.1, framealpha=0.95)
    ax1.grid(True, which="both", linestyle="--", alpha=0.45)

    # ==================== 右图：计算图前向模式（JVP）vs 反向模式（VJP）计算量对比 ====================
    # 固定输出维度 m = 1（标量泛函求梯度），随输入总维度 n ∈ [1, 10^4] 变化：
    # - 前向模式每推进 1 个基向量 e_j 需 ~2.0 次前向成本，算完整梯度需 2 n 倍；
    # - 反向模式一次前向 + 一次反向伴随回传，总成本恒为 ~3.0 倍（与输入维度 n 完全无关！）；
    # - 对偶场景：若输入维度 n = 1 而输出维度 m ∈ [1, 10^4]，结论精确反转！
    dims = COMPLEXITY_DIM_GRID
    cost_fwd_scalar_out = 2.0 * dims          # m = 1，输入维数 n 增长 -> JVP 需 n 趟
    cost_rev_scalar_out = np.full_like(dims, 3.0)  # m = 1 -> VJP 恒需 1 趟！
    cost_rev_m10 = np.full_like(dims, 3.0 * 10.0)  # 若输出维数 m = 10 -> VJP 需 10 趟

    ax2.loglog(dims, cost_fwd_scalar_out, color=PALETTE["red"], lw=2.5,
               label=r"前向微分（JVP）求全雅可比：成本 $\approx 2n \cdot C_{\mathrm{fwd}}$")
    ax2.loglog(dims, cost_rev_scalar_out, color=PALETTE["blue"], lw=2.6,
               label=r"反向微分（VJP，$m=1$ 标量输出）：成本 $\approx 3 \cdot C_{\mathrm{fwd}}$（与 $n$ 无关！）")
    ax2.loglog(dims, cost_rev_m10, color=PALETTE["purple"], ls="--", lw=2.2,
               label=r"反向微分（VJP，$m=10$ 向量输出）：成本 $\approx 3m \cdot C_{\mathrm{fwd}}$")

    # 填充反向模式占优区（n > 15 对 m=10；对 m=1 几乎全区间压倒性胜出）
    ax2.fill_between(dims, cost_rev_scalar_out, cost_fwd_scalar_out,
                     where=(cost_fwd_scalar_out > cost_rev_scalar_out),
                     color=PALETTE["blue"], alpha=0.08)

    # 标出 m=10 时的盈亏平衡点 2n = 3m => n = 15
    ax2.scatter([15.0], [30.0], color=PALETTE["orange"], s=65, zorder=6)
    ax2.annotate("盈亏分水岭：$n \\approx m$\n左区选前向（$n \\ll m$）\n右区选反向（$n \\gg m$）",
                 xy=(15.0, 30.0), xytext=(45.0, 5.5), fontsize=8.7, color=PALETTE["dark"],
                 bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#cccccc", alpha=0.95),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.5), zorder=7)
    ax2.annotate("当 $n=10^4, m=1$：\n反向比前向快 $6000\\times$+",
                 xy=(1e4, 3.0), xytext=(5.5e2, 4.5e2), fontsize=8.7, color=PALETTE["blue"], fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#b0c8e8", alpha=0.95),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.4), zorder=7)

    ax2.set_xlim(1, 1.2e4)
    ax2.set_ylim(1.0, 3.5e4)
    ax2.set_xlabel("输入变量总维度 $n$（对数尺度）")
    ax2.set_ylabel(r"完整雅可比 / 梯度计算开销（单位：单次前向求值 $C_{\mathrm{fwd}}$）")
    ax2.set_title("计算图微分的维度抉择：前向 JVP vs 反向 VJP 复杂度", pad=10)
    ax2.legend(loc="upper left", fontsize=8.1, framealpha=0.94)
    ax2.grid(True, which="both", linestyle="--", alpha=0.45)

    fig.tight_layout(w_pad=2.4)
    save_fig(fig, "ch23_finite_diff_vs_complex_step.png")
    plt.close(fig)


def plot_dag_and_hessian(X_ex3: np.ndarray) -> None:
    """生成图 2：例题 23.2 计算图前向/反向伴随流 + 例题 23.3 海森矩阵 X^{-1} ⊗ X^{-1} 热力图。"""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.4), gridspec_kw={"width_ratios": [1.22, 1.0]})

    # ==================== 左图：例题 23.2 复合泛函计算图（DAG）前向与反向伴随流 ====================
    ax1.set_xlim(0.0, 10.2)
    ax1.set_ylim(0.0, 6.2)
    ax1.axis("off")

    def draw_node(cx: float, cy: float, w: float, h: float, title: str, sub: str, face: str, edge: str) -> None:
        box = FancyBboxPatch((cx - w / 2, cy - h / 2), w, h, boxstyle="round,pad=0.14",
                             facecolor=face, edgecolor=edge, linewidth=1.8, zorder=4)
        ax1.add_patch(box)
        ax1.text(cx, cy + 0.17, title, ha="center", va="center", fontsize=10.0, fontweight="bold",
                 color=PALETTE["dark"], zorder=5)
        ax1.text(cx, cy - 0.22, sub, ha="center", va="center", fontsize=8.3, color="#444444", zorder=5)

    # 节点坐标：主干 W -> Z -> H -> R -> L，上方分支输入 V -> R
    draw_node(1.0, 3.2, 1.35, 1.05, r"$\mathbf{W}$", r"$\mathbb{R}^{m\times d}$", "#e8f1fa", PALETTE["blue"])
    draw_node(3.15, 3.2, 1.55, 1.05, r"$\mathbf{Z}=\mathbf{WX}$", r"$\mathbb{R}^{m\times N}$", "#f4f6f8", "#555555")
    draw_node(5.45, 3.2, 1.65, 1.05, r"$\mathbf{H}=\sigma(\mathbf{Z})$", r"$\mathbb{R}^{m\times N}$", "#f4f6f8", "#555555")
    draw_node(7.75, 3.2, 1.65, 1.05, r"$\mathbf{R}=\mathbf{VH}-\mathbf{Y}$", r"$\mathbb{R}^{k\times N}$", "#f4f6f8", "#555555")
    draw_node(9.55, 3.2, 1.05, 1.05, r"$L$", r"$\frac{1}{2}\|\mathbf{R}\|_F^2$", "#fff3e6", PALETTE["orange"])
    draw_node(7.75, 5.25, 1.35, 0.95, r"$\mathbf{V}$", r"$\mathbb{R}^{k\times m}$", "#e8f1fa", PALETTE["blue"])

    # 前向实线箭头（蓝色）
    fwd_arrows = [
        ((1.72, 3.38), (2.32, 3.38)),
        ((3.98, 3.38), (4.58, 3.38)),
        ((6.33, 3.38), (6.88, 3.38)),
        ((8.63, 3.38), (8.98, 3.38)),
        ((7.58, 4.72), (7.58, 3.78)),
    ]
    for p_start, p_end in fwd_arrows:
        ax1.annotate("", xy=p_end, xytext=p_start,
                     arrowprops=dict(arrowstyle="-|>,head_width=0.28,head_length=0.4",
                                     color=PALETTE["blue"], lw=2.0), zorder=3)

    # 反向伴随虚线箭头（红色）与局部 VJP 公式标注
    rev_arrows = [
        ((8.98, 2.98), (8.63, 2.98)),
        ((6.88, 2.98), (6.33, 2.98)),
        ((4.58, 2.98), (3.98, 2.98)),
        ((2.32, 2.98), (1.72, 2.98)),
        ((7.92, 3.78), (7.92, 4.72)),
    ]
    for p_start, p_end in rev_arrows:
        ax1.annotate("", xy=p_end, xytext=p_start,
                     arrowprops=dict(arrowstyle="-|>,head_width=0.28,head_length=0.4",
                                     color=PALETTE["red"], lw=2.0, ls="--"), zorder=3)

    # 下方排布清晰的反向伴随公式卡片
    vjp_labels = [
        (8.85, 1.55, r"$\bar{\mathbf{R}} = \mathbf{R}$"),
        (6.60, 1.55, r"$\bar{\mathbf{H}} = \mathbf{V}^\top\bar{\mathbf{R}}$"),
        (4.30, 1.55, r"$\bar{\mathbf{Z}} = \bar{\mathbf{H}}\odot\sigma'(\mathbf{Z})$"),
        (1.80, 1.55, r"$\bar{\mathbf{W}} = \bar{\mathbf{Z}}\mathbf{X}^\top$"),
    ]
    for lx, ly, txt in vjp_labels:
        ax1.text(lx, ly, txt, ha="center", va="center", fontsize=8.8, color=PALETTE["red"], fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.28", facecolor="#fff6f6", edgecolor="#f2b8b8", lw=1.1), zorder=6)
    ax1.text(9.08, 4.35, r"$\bar{\mathbf{V}}=\bar{\mathbf{R}}\mathbf{H}^\top$", ha="center", va="center",
             fontsize=8.8, color=PALETTE["red"], fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.26", facecolor="#fff6f6", edgecolor="#f2b8b8", lw=1.1), zorder=6)

    # 顶部图例说明条
    ax1.text(0.35, 5.55, "蓝实线：前向求值流（保留中间状态 $\\mathbf{Z},\\mathbf{H},\\mathbf{R}$）",
             fontsize=8.8, color=PALETTE["blue"], fontweight="bold")
    ax1.text(0.35, 5.05, "红虚线：反向伴随回传流（$\\bar{\\mathbf{U}} := \\partial L/\\partial\\mathbf{U}$）",
             fontsize=8.8, color=PALETTE["red"], fontweight="bold")
    ax1.text(5.10, 0.45,
             r"矩阵微分法一步剥洋葱：$dL = \mathrm{tr}(\bar{\mathbf{R}}^\top d\mathbf{R}) = \mathrm{tr}(\bar{\mathbf{V}}^\top d\mathbf{V}) + \mathrm{tr}(\bar{\mathbf{W}}^\top d\mathbf{W})$",
             ha="center", va="center", fontsize=9.1, color=PALETTE["dark"],
             bbox=dict(boxstyle="round,pad=0.35", facecolor="#f8f9fa", edgecolor="#cccccc"))
    ax1.set_title("例题 23.2：复合矩阵泛函 DAG 的前向求值与反向 VJP 回传", pad=8)

    # ==================== 右图：例题 23.3 -ln det(X) 的 9×9 海森矩阵 X^{-1} ⊗ X^{-1} ====================
    X3_inv = np.linalg.inv(X_ex3)
    H_exact = np.kron(X3_inv, X3_inv)
    eigs = np.linalg.eigvalsh(H_exact)
    vmax = np.max(np.abs(H_exact))

    im = ax2.imshow(H_exact, cmap="RdBu_r", vmin=-vmax, vmax=vmax, origin="upper")
    # 画出 3×3 Kronecker 分块分隔线，凸显 X^{-1} ⊗ X^{-1} 的自相似块结构！
    for split in [2.5, 5.5]:
        ax2.axhline(split, color="#222222", lw=1.6)
        ax2.axvline(split, color="#222222", lw=1.6)

    vec_ticks = [r"$x_{11}$", r"$x_{21}$", r"$x_{31}$",
                 r"$x_{12}$", r"$x_{22}$", r"$x_{32}$",
                 r"$x_{13}$", r"$x_{23}$", r"$x_{33}$"]
    ax2.set_xticks(range(9)); ax2.set_xticklabels(vec_ticks, fontsize=8.5)
    ax2.set_yticks(range(9)); ax2.set_yticklabels(vec_ticks, fontsize=8.5)
    cb = fig.colorbar(im, ax=ax2, fraction=0.046, pad=0.04)
    cb.set_label(r"海森元素 $(\mathbf{X}^{-1}\otimes\mathbf{X}^{-1})_{pq}$", fontsize=9.2)

    ax2.set_title(
        f"例题 23.3：对称锥上 $-\\ln\\det(\\mathbf{{X}})$ 的海森 $\\mathbf{{X}}^{{-1}}\\otimes\\mathbf{{X}}^{{-1}}$\n"
        f"（限制 $d\\mathbf{{X}}=d\\mathbf{{X}}^\\top$ 严格正定：$\\lambda_{{\\min}}={eigs.min():.3f}>0$）",
        pad=10,
    )
    ax2.set_xlabel(r"$\mathrm{vec}(\mathbf{X})$ 分量索引")
    ax2.set_ylabel(r"$\mathrm{vec}(\mathbf{X})$ 分量索引")

    fig.tight_layout(w_pad=2.0)
    save_fig(fig, "ch23_dag_forward_reverse_and_hessian.png")
    plt.close(fig)


if __name__ == "__main__":
    apply_style()
    S_m, X1_m, A1_m, X3_m = run_symbolic_and_numeric_verifications()
    plot_diff_methods_and_ad_cost(S_m, X1_m, A1_m)
    plot_dag_and_hessian(X3_m)
