"""
第 18 章配套脚本：Hadamard 积与 Schur 乘积定理、Kronecker 积与 Roth 向量化恒等式、
Khatri-Rao 积、爱因斯坦求和约定（np.einsum）、张量模式展开、边境秩（Border Rank）奇观
与高阶奇异值分解（HOSVD / Tucker 分解）准最优误差界验证。

生成图像：
1. assets/ch18_kronecker_hadamard_products.png
   - 左图：Kronecker 积 A ⊗ B（3×3 ⊗ 3×3 = 9×9）块状自相似热力图解剖，
           清晰标注每个 (i, j) 宏观子块即标量 a_{ij} 对整个矩阵 B 的统一缩放；
   - 右图：Schur 乘积定理与特征值走廊夹逼实证——6×6 正定阵 A, B 的 Kronecker 积 36 个
           乘积特征值与 Hadamard 积 6 个特征值对比，直观展示 Hadamard 积特征值被严丝合缝
           锁死在 [λ_min(A)λ_min(B), λ_max(A)λ_max(B)] 区间内。
2. assets/ch18_tensors_border_rank_hosvd.png
   - 左图：2×2×2 边境秩（Border Rank）经典反例可视化——CP 秩严格为 3 的张量被秩-2 序列
           T_k 任意逼近（残差 ||T_k - T||_F = √(3/k^2 + 1/k^4) → 0），但两个秩-1 分量范数
           同步暴涨至 O(k) → ∞，直观揭示高阶张量“最优低秩逼近不存在”的本质机理；
   - 右图：16×16×16 三阶光滑函数张量的截断 HOSVD 逼近误差实测——真实重构误差精准夹在
           理论下界 max_n √(∑_{i>r} σ_{n,i}^2) 与 √3 倍理论平方和上界 √(∑_n ∑_{i>r} σ_{n,i}^2) 之间。

终端输出：
- 使用 SymPy、NumPy 与 SciPy 全量验证：
  1. 例题 18.1：Hadamard 积、Kronecker 积、谱/迹/交叉指数行列式公式；
  2. 例题 18.2：利用 Roth 恒等式 vec(AXB) = (B^T ⊗ A) vec(X) 精确求解 Sylvester 方程；
  3. Hadamard 积 = Kronecker 积主子阵 J^T (A ⊗ B) J、Khatri-Rao Gram 坍缩恒等式、
     Kronecker 和矩阵指数 exp(A ⊕ B) = exp(A) ⊗ exp(B)；
  4. np.einsum 与显式线性/多重线性代数公式的逐项数值等价校验；
  5. 例题 18.3：边境秩残差解析式、模式-n 展开与 HOSVD 准最优界数值核验。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import sympy as sp
from scipy import linalg

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
# 图 1 左图：Kronecker 积热力图所用的两个 3×3 矩阵
KRON_A = np.array([
    [ 2.0, -1.0,  0.5],
    [ 0.0,  1.5, -2.0],
    [-1.5,  1.0,  2.0],
])
KRON_B = np.array([
    [ 1.0,  0.6, -0.4],
    [-0.5,  1.0,  0.8],
    [ 0.3, -0.7,  0.9],
])

# 图 1 右图：Schur 特征值夹逼实验的矩阵维度与随机种子
SCHUR_N = 6
SCHUR_SEED = 18

# 图 2 左图：边境秩序列 k 的对数采样范围
BORDER_K_VALS = np.logspace(0.3, 4.0, 26)

# 图 2 右图：三阶光滑函数张量尺寸与 HOSVD 截断秩范围
TENSOR_N = 16
HOSVD_R_MAX = 10
# ==============================================================================


def mode_n_unfold(T: np.ndarray, mode: int) -> np.ndarray:
    """
    将 N 阶张量 T 按 Kolda-Bader 标准做模式-n 展开（mode 为 0-indexed：0, 1, ..., N-1）。
    列顺序对应其余模式按 FORTRAN（列优先）顺序排列，与按列拉直 vec() 完全一致。
    """
    n_modes = T.ndim
    # 把目标模式移到第 0 轴，其余模式保持原有相对顺序 (0, ..., mode-1, mode+1, ..., N-1)
    perm = [mode] + [i for i in range(n_modes) if i != mode]
    T_perm = np.transpose(T, perm)
    return np.reshape(T_perm, (T.shape[mode], -1), order="F")


def mode_n_product(T: np.ndarray, U: np.ndarray, mode: int) -> np.ndarray:
    """计算张量 T 与矩阵 U 的模式-n 乘积 T ×_n U（mode 为 0-indexed）。"""
    # tensordot 沿 T 的 mode 轴与 U 的列轴（轴 1）缩并，再把新轴移回 mode 位置
    res = np.tensordot(T, U, axes=([mode], [1]))
    return np.moveaxis(res, -1, mode)


def khatri_rao(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """计算同列数矩阵 A (m×r) 与 B (p×r) 的按列 Khatri-Rao 积 A ♢ B (mp×r)。"""
    assert A.shape[1] == B.shape[1], "Khatri-Rao 积要求两矩阵列数相同！"
    return np.einsum("ir,jr->ijr", A, B).reshape(A.shape[0] * B.shape[0], A.shape[1])


def vec_col(M: np.ndarray) -> np.ndarray:
    """按列拉直矩阵 M 为一维列向量（对应数学记号 vec(M)）。"""
    return M.reshape(-1, order="F")


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 18 章全部核心恒等式、例题、einsum 等价性与张量定理的精确校验。"""
    print("=" * 86)
    print("第 18 章核心数学命题：SymPy 精确符号与 NumPy / SciPy 数值验证")
    print("=" * 86)

    # 1. 例题 18.1：Hadamard 积、Kronecker 积与交叉指数行列式公式
    A1 = sp.Matrix([[2, 1], [1, 2]])
    B1 = sp.Matrix([[3, -1], [-1, 3]])
    H1 = A1.multiply_elementwise(B1)                     # Hadamard 积 A ⊙ B
    K1 = sp.kronecker_product(A1, B1)                    # Kronecker 积 A ⊗ B
    det_K1 = K1.det()
    det_formula = (A1.det() ** B1.rows) * (B1.det() ** A1.rows)
    eigs_A1 = sorted(A1.eigenvals().keys())
    eigs_B1 = sorted(B1.eigenvals().keys())
    eigs_H1 = sorted(H1.eigenvals().keys())
    eigs_K1 = sorted([k for k, m in K1.eigenvals().items() for _ in range(m)])
    pair_prods = sorted([a * b for a in eigs_A1 for b in eigs_B1])
    print("[1] 例题 18.1：Hadamard 积、Kronecker 积与谱/迹/行列式校验:")
    print(f"    A ⊙ B = {H1.tolist()} | 特征值 = {eigs_H1} ∈ [{eigs_A1[0]*eigs_B1[0]}, {eigs_A1[-1]*eigs_B1[-1]}]")
    print(f"    A ⊗ B 特征值 = {eigs_K1} == 成对积 {pair_prods} -> {eigs_K1 == pair_prods}")
    print(f"    tr(A ⊗ B) = {K1.trace()} == tr(A)tr(B) = {A1.trace()*B1.trace()} | "
          f"det(A ⊗ B) = {det_K1} == (det A)^2 (det B)^2 = {det_formula}")

    # 2. 例题 18.2：利用 Roth 恒等式求解 2×2 Sylvester 方程 AX + XB = C
    A2 = sp.Matrix([[2, 1], [0, 3]])
    B2 = sp.Matrix([[1, 0], [2, 4]])
    C2 = sp.Matrix([[7, 13], [2, 7]])
    # 系数矩阵 M = I_2 ⊗ A + B^T ⊗ I_2
    M2 = sp.kronecker_product(sp.eye(2), A2) + sp.kronecker_product(B2.T, sp.eye(2))
    vec_C2 = sp.Matrix([C2[0, 0], C2[1, 0], C2[0, 1], C2[1, 1]])
    vec_X2 = M2.LUsolve(vec_C2)
    X2 = sp.Matrix([[vec_X2[0], vec_X2[2]], [vec_X2[1], vec_X2[3]]])
    sylv_ok = sp.simplify(A2 * X2 + X2 * B2 - C2) == sp.zeros(2)
    print("\n[2] 例题 18.2：Sylvester 方程 AX + XB = C 精确求解:")
    print(f"    Kronecker 和矩阵 M = I⊗A + B^T⊗I（上三角！）行列式 = {M2.det()} ≠ 0")
    print(f"    精确唯一解 X = {X2.tolist()} | 代回 AX + XB == C -> {sylv_ok}")

    # 3. 高级矩阵恒等式：选择阵主子阵、Khatri-Rao Gram 坍缩、Kronecker 和矩阵指数
    rng = np.random.default_rng(1801)
    P_mat = rng.standard_normal((4, 3))
    Q_mat = rng.standard_normal((5, 3))
    # 3a) 选择矩阵 J_m, J_n 验证 A ⊙ B = J_m^T (A ⊗ B) J_n
    A_sub = rng.standard_normal((4, 5))
    B_sub = rng.standard_normal((4, 5))
    Jm = np.zeros((16, 4))
    Jn = np.zeros((25, 5))
    for i in range(4):
        Jm[i * 4 + i, i] = 1.0
    for j in range(5):
        Jn[j * 5 + j, j] = 1.0
    err_sub = np.linalg.norm((A_sub * B_sub) - Jm.T @ np.kron(A_sub, B_sub) @ Jn)

    # 3b) Khatri-Rao Gram 坍缩：(P ♢ Q)^T (P ♢ Q) == (P^T P) ⊙ (Q^T Q)
    KR = khatri_rao(P_mat, Q_mat)
    err_kr_gram = np.linalg.norm((KR.T @ KR) - (P_mat.T @ P_mat) * (Q_mat.T @ Q_mat))
    # 3c) 对角夹心向量化：vec(P diag(d) Q^T) == (Q ♢ P) d
    d_vec = rng.standard_normal(3)
    err_kr_diag = np.linalg.norm(vec_col(P_mat @ np.diag(d_vec) @ Q_mat.T) - khatri_rao(Q_mat, P_mat) @ d_vec)
    # 3d) Kronecker 和矩阵指数：exp(A ⊕ B) == exp(A) ⊗ exp(B)
    Aa = rng.standard_normal((3, 3)) * 0.4
    Bb = rng.standard_normal((4, 4)) * 0.4
    kron_sum = np.kron(Aa, np.eye(4)) + np.kron(np.eye(3), Bb)
    err_exp = np.linalg.norm(linalg.expm(kron_sum) - np.kron(linalg.expm(Aa), linalg.expm(Bb)))
    print("\n[3] 四大核心高级乘积恒等式数值校验（误差应为 ~1e-15）:")
    print(f"    主子阵恒等式 ||A⊙B - J_m^T(A⊗B)J_n||_F        = {err_sub:.2e}")
    print(f"    Khatri-Rao Gram 坍缩 ||(P♢Q)^T(P♢Q)-(P^TP)⊙(Q^TQ)|| = {err_kr_gram:.2e}")
    print(f"    对角夹心向量化 ||vec(P diag(d) Q^T) - (Q♢P)d|| = {err_kr_diag:.2e}")
    print(f"    Kronecker 和指数 ||exp(A⊕B) - exp(A)⊗exp(B)|| = {err_exp:.2e}")

    # 4. 爱因斯坦求和约定 np.einsum 全景数值验证（含 Roth 恒等式与全 Tucker 展开！）
    X_m = rng.standard_normal((3, 4))
    A_m = rng.standard_normal((2, 3))
    B_m = rng.standard_normal((4, 5))
    # Roth: vec(AXB) = (B^T ⊗ A) vec(X) vs einsum
    err_roth = np.linalg.norm(vec_col(np.einsum("ij,jk,kl->il", A_m, X_m, B_m)) - np.kron(B_m.T, A_m) @ vec_col(X_m))
    # 三阶张量全模式乘积 Y = G ×_1 U1 ×_2 U2 ×_3 U3 与展开定理 Y_(1) = U1 G_(1) (U3 ⊗ U2)^T
    G_t = rng.standard_normal((2, 3, 4))
    U1 = rng.standard_normal((5, 2))
    U2 = rng.standard_normal((4, 3))
    U3 = rng.standard_normal((3, 4))
    Y_ein = np.einsum("abc,ia,jb,kc->ijk", G_t, U1, U2, U3)
    Y_mod = mode_n_product(mode_n_product(mode_n_product(G_t, U1, 0), U2, 1), U3, 2)
    Y1_unfold = mode_n_unfold(Y_ein, 0)
    Y1_kron = U1 @ mode_n_unfold(G_t, 0) @ np.kron(U3, U2).T
    err_tucker_ein = np.linalg.norm(Y_ein - Y_mod)
    err_tucker_kron = np.linalg.norm(Y1_unfold - Y1_kron)
    # CP 分解矩阵化公式：T_(1) == A1 diag(lam) (A3 ♢ A2)^T
    R_cp = 4
    lam_cp = np.array([2.5, -1.3, 0.8, 1.7])
    F1 = rng.standard_normal((5, R_cp))
    F2 = rng.standard_normal((4, R_cp))
    F3 = rng.standard_normal((3, R_cp))
    T_cp = np.einsum("r,ir,jr,kr->ijk", lam_cp, F1, F2, F3)
    err_cp_mat = np.linalg.norm(mode_n_unfold(T_cp, 0) - F1 @ np.diag(lam_cp) @ khatri_rao(F3, F2).T)
    print("\n[4] 爱因斯坦求和约定 (np.einsum) 与张量展开/CP 矩阵化校验:")
    print(f"    Roth 向量化恒等式误差                  = {err_roth:.2e}")
    print(f"    Tucker 三模乘积 einsum vs 逐模乘积误差 = {err_tucker_ein:.2e}")
    print(f"    Tucker 展开定理 Y_(1)=U1 G_(1)(U3⊗U2)^T= {err_tucker_kron:.2e}")
    print(f"    CP 矩阵化公式 T_(1)=A1 Λ (A3♢A2)^T     = {err_cp_mat:.2e}")

    # 5. 例题 18.3：2×2×2 边境秩反例精确验证
    e1 = np.array([1.0, 0.0])
    e2 = np.array([0.0, 1.0])
    T_br = (np.einsum("i,j,k->ijk", e1, e1, e2)
            + np.einsum("i,j,k->ijk", e1, e2, e1)
            + np.einsum("i,j,k->ijk", e2, e1, e1))
    ranks_tucker = [int(np.linalg.matrix_rank(mode_n_unfold(T_br, m))) for m in range(3)]
    k_test = 100.0
    v_k = e1 + e2 / k_test
    T_k = k_test * np.einsum("i,j,k->ijk", v_k, v_k, v_k) - k_test * np.einsum("i,j,k->ijk", e1, e1, e1)
    br_num = float(np.linalg.norm(T_k - T_br))
    br_theo = float(np.sqrt(3.0 / k_test**2 + 1.0 / k_test**4))
    print("\n[5] 例题 18.3：2×2×2 边境秩经典张量验证:")
    print(f"    Tucker 多重线性秩 = {tuple(ranks_tucker)}，但 CP 秩 = 3（边境秩 = 2！）")
    print(f"    k = 100 时秩-2 逼近实测残差 = {br_num:.8e} vs 解析公式 √(3/k^2+1/k^4) = {br_theo:.8e}")
    print("=" * 86)


def plot_kronecker_and_hadamard() -> None:
    """绘制图 1：左图 Kronecker 积块状自相似热力图 + 右图 Schur 乘积定理特征值夹逼实证。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.5), gridspec_kw={"width_ratios": [1.02, 1.06]})

    # ---------- 左图：3×3 ⊗ 3×3 = 9×9 Kronecker 积块结构热力图 ----------
    K_mat = np.kron(KRON_A, KRON_B)
    vmax = float(np.max(np.abs(K_mat)))
    im = ax1.imshow(K_mat, cmap="RdBu_r", vmin=-vmax, vmax=vmax, interpolation="nearest")

    # 细网格线分隔单元素，粗黑线分隔 3×3 宏观子块
    for idx in range(1, 9):
        if idx % 3 == 0:
            ax1.axhline(idx - 0.5, color="#0f172a", linewidth=2.3, zorder=5)
            ax1.axvline(idx - 0.5, color="#0f172a", linewidth=2.3, zorder=5)
        else:
            ax1.axhline(idx - 0.5, color="#94a3b8", linewidth=0.6, alpha=0.6, zorder=3)
            ax1.axvline(idx - 0.5, color="#94a3b8", linewidth=0.6, alpha=0.6, zorder=3)

    # 在每个 3×3 子块中心叠加清晰的标签“a_ij B”（半透明圆角胶囊，绝不遮挡格局！）
    for i in range(3):
        for j in range(3):
            a_val = KRON_A[i, j]
            lbl = f"${a_val:+.1f}\\mathbf{{B}}$" if a_val != 0 else r"$0\cdot\mathbf{B}$"
            ax1.text(3 * j + 1.0, 3 * i + 1.0, lbl, ha="center", va="center",
                     fontsize=8.6, fontweight="bold", color="#0f172a",
                     bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#334155", alpha=0.86),
                     zorder=7)

    cbar = fig.colorbar(im, ax=ax1, fraction=0.044, pad=0.03)
    cbar.set_label("矩阵元素数值", fontsize=9.5)
    ax1.set_xticks([1, 4, 7])
    ax1.set_xticklabels([r"列块 $j=1$", r"列块 $j=2$", r"列块 $j=3$"], fontsize=9.5)
    ax1.set_yticks([1, 4, 7])
    ax1.set_yticklabels([r"行块 $i=1$", r"行块 $i=2$", r"行块 $i=3$"], fontsize=9.5)
    ax1.grid(False)
    ax1.set_title(r"Kronecker 积 $\mathbf{A}_{3\times 3}\otimes\mathbf{B}_{3\times 3}$ 的 $9\times 9$ 自相似块结构",
                  fontsize=10.5, fontweight="bold", pad=9)

    # ---------- 右图：Schur 乘积定理与特征值夹逼走廊（6×6 正定阵 A, B） ----------
    rng = np.random.default_rng(SCHUR_SEED)
    # 构造两个具有清晰谱跨度的 6×6 正定矩阵 A, B
    Qa, _ = np.linalg.qr(rng.standard_normal((SCHUR_N, SCHUR_N)))
    Qb, _ = np.linalg.qr(rng.standard_normal((SCHUR_N, SCHUR_N)))
    eigs_A = np.array([0.8, 1.3, 1.9, 2.7, 3.6, 4.5])
    eigs_B = np.array([0.6, 1.1, 1.7, 2.3, 3.1, 4.0])
    A_psd = Qa @ np.diag(eigs_A) @ Qa.T
    B_psd = Qb @ np.diag(eigs_B) @ Qb.T

    H_psd = A_psd * B_psd                          # Hadamard 积 A ⊙ B（6×6）
    K_psd = np.kron(A_psd, B_psd)                  # Kronecker 积 A ⊗ B（36×36）
    eigs_H = np.sort(np.linalg.eigvalsh(H_psd))
    eigs_K = np.sort(np.linalg.eigvalsh(K_psd))

    low_bound = float(eigs_A.min() * eigs_B.min())
    high_bound = float(eigs_A.max() * eigs_B.max())

    # 绘制水平夹逼走廊
    ax2.axhspan(low_bound, high_bound, color="#dbeafe", alpha=0.35, zorder=1,
                label=rf"Schur 夹逼走廊 $[\lambda_{{\min}}(A)\lambda_{{\min}}(B),\,\lambda_{{\max}}(A)\lambda_{{\max}}(B)] = [{low_bound:.2f},\,{high_bound:.2f}]$")
    ax2.axhline(low_bound, color=PALETTE["blue"], linestyle="--", linewidth=1.6, zorder=2)
    ax2.axhline(high_bound, color=PALETTE["blue"], linestyle="--", linewidth=1.6, zorder=2)
    ax2.axhline(0.0, color=PALETTE["red"], linestyle=":", linewidth=1.4, zorder=2, label="正定红线 $\\lambda = 0$")

    # 用 3 个离散横坐标槽位清晰对比：A 的谱、B 的谱、A⊗B 的 36 个谱、A⊙B 的 6 个谱
    x_pos = [0.0, 1.0, 2.2, 3.4]
    jitter_k = rng.uniform(-0.14, 0.14, size=len(eigs_K))
    ax2.scatter(np.full_like(eigs_A, x_pos[0]), eigs_A, s=55, color=PALETTE["teal"],
                edgecolors="white", linewidth=0.8, zorder=5, label=r"$\mathbf{A}\succ\mathbf{O}$ 的特征值（6 个）")
    ax2.scatter(np.full_like(eigs_B, x_pos[1]), eigs_B, s=55, color=PALETTE["purple"],
                edgecolors="white", linewidth=0.8, zorder=5, label=r"$\mathbf{B}\succ\mathbf{O}$ 的特征值（6 个）")
    ax2.scatter(x_pos[2] + jitter_k, eigs_K, s=36, color=PALETTE["orange"], alpha=0.78,
                edgecolors="#9a3412", linewidth=0.6, zorder=4, label=r"$\mathbf{A}\otimes\mathbf{B}$ 全部 36 个积特征值 $\lambda_i\mu_j$")
    ax2.scatter(np.full_like(eigs_H, x_pos[3]), eigs_H, s=82, marker="D", color=PALETTE["green"],
                edgecolors="#064e3b", linewidth=1.0, zorder=6, label=r"$\mathbf{A}\odot\mathbf{B}$ 的 6 个特征值（严格正定！）")

    # 用竖向范围括号线连接 A⊙B 的最小到最大特征值
    ax2.plot([x_pos[3], x_pos[3]], [eigs_H.min(), eigs_H.max()], color=PALETTE["green"], linewidth=2.4, alpha=0.65, zorder=5)

    ax2.annotate(
        f"主子阵定理护航：\n最小特征值 {eigs_H.min():.2f} > {low_bound:.2f} > 0\n最大特征值 {eigs_H.max():.2f} < {high_bound:.2f}",
        xy=(x_pos[3], float(eigs_H.max()) + 0.35), xytext=(2.58, 12.8),
        fontsize=8.2, fontweight="bold", color="#15803d",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#f0fdf4", edgecolor=PALETTE["green"], alpha=0.96),
        arrowprops=dict(arrowstyle="-|>", color=PALETTE["green"], lw=1.6, connectionstyle="arc3,rad=-0.12"),
    )

    ax2.set_xticks(x_pos)
    ax2.set_xticklabels([r"$\mathbf{A}$", r"$\mathbf{B}$", r"$\mathbf{A}\otimes\mathbf{B}$" + "\n(36×36)",
                         r"$\mathbf{A}\odot\mathbf{B}$" + "\n(6×6 主子阵)"], fontsize=9.6)
    ax2.set_xlim(-0.55, 4.05)
    ax2.set_ylim(-1.2, 20.8)
    ax2.set_ylabel("特征值大小 $\\lambda$", fontsize=10.3)
    ax2.legend(loc="upper left", fontsize=7.6, framealpha=0.95)
    ax2.set_title(r"Schur 乘积定理：$\mathbf{A}\odot\mathbf{B}$ 作为 $\mathbf{A}\otimes\mathbf{B}$ 主子阵的特征值夹逼",
                  fontsize=10.5, fontweight="bold", pad=9)

    fig.suptitle(r"第 18 章核心直觉（一）：Kronecker 积的分块自相似性与 Hadamard 积的 Schur 正定夹逼",
                 fontsize=13.4, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch18_kronecker_hadamard_products.png")
    plt.close(fig)


def plot_border_rank_and_hosvd() -> None:
    """绘制图 2：左图 2×2×2 边境秩灾难双曲线 + 右图 16×16×16 三阶张量 HOSVD 准最优界实证。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.4), gridspec_kw={"width_ratios": [1.02, 1.05]})

    # ---------- 左图：边境秩（Border Rank）灾难——残差趋零 vs 秩-1 分量范数爆炸 ----------
    e1 = np.array([1.0, 0.0])
    e2 = np.array([0.0, 1.0])
    T_br = (np.einsum("i,j,k->ijk", e1, e1, e2)
            + np.einsum("i,j,k->ijk", e1, e2, e1)
            + np.einsum("i,j,k->ijk", e2, e1, e1))

    res_norms = []
    comp_norms = []
    for k in BORDER_K_VALS:
        v_k = e1 + e2 / k
        term1 = k * np.einsum("i,j,k->ijk", v_k, v_k, v_k)
        term2 = -k * np.einsum("i,j,k->ijk", e1, e1, e1)
        T_k = term1 + term2
        res_norms.append(float(np.linalg.norm(T_k - T_br)))
        comp_norms.append(float(np.linalg.norm(term1)))

    res_norms = np.array(res_norms)
    comp_norms = np.array(comp_norms)

    ax1.loglog(BORDER_K_VALS, res_norms, "o-", color=PALETTE["blue"], linewidth=2.4, markersize=5.0,
               label=r"秩-2 逼近误差 $\|\mathcal{T}_k - \mathcal{T}\|_F = \sqrt{3/k^2 + 1/k^4} \sim \sqrt{3}/k \to 0$")
    ax1.loglog(BORDER_K_VALS, comp_norms, "s-", color=PALETTE["red"], linewidth=2.4, markersize=4.8,
               label=r"单个秩-1 分量范数 $\|k(\mathbf{e}_1 + \frac{1}{k}\mathbf{e}_2)^{\circ 3}\|_F \sim k \to \infty$")
    ax1.axhline(np.linalg.norm(T_br), color="#64748b", linestyle="--", linewidth=1.5,
                label=r"目标张量自身范数 $\|\mathcal{T}\|_F = \sqrt{3} \approx 1.732$")

    # 清晰标注两个反方向对数趋势（斜率 -1 与斜率 +1）
    ax1.annotate("误差无限逼近 0，\n却永达不到秩-2 极限！\n（低秩集合不是闭集）",
                 xy=(320, np.sqrt(3) / 320), xytext=(12, 3e-3),
                 fontsize=8.2, fontweight="bold", color=PALETTE["blue"],
                 bbox=dict(boxstyle="round,pad=0.23", facecolor="#eff6ff", edgecolor=PALETTE["blue"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=1.6))
    ax1.annotate("两个反向巨无霸分量\n同步暴涨至 $O(k) \\to \\infty$\n靠灾难性抵消造出残差",
                 xy=(400, 400), xytext=(8, 350),
                 fontsize=8.2, fontweight="bold", color=PALETTE["red"],
                 bbox=dict(boxstyle="round,pad=0.23", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.6))

    ax1.set_xlim(1.5, 1.5e4)
    ax1.set_ylim(8e-5, 4e4)
    ax1.set_xlabel("序列指标 $k$（对数尺度）", fontsize=10.3)
    ax1.set_ylabel("Frobenius 范数（对数尺度）", fontsize=10.3)
    ax1.legend(loc="lower left", fontsize=7.6, framealpha=0.95)
    ax1.set_title(r"高阶 CP 秩的边境秩（Border Rank）奇观：$\mathrm{rank}(\mathcal{T})=3$ vs 边境秩 $=2$",
                  fontsize=10.2, fontweight="bold", pad=8)

    # ---------- 右图：16×16×16 光滑三阶张量的截断 HOSVD 准最优误差界实证 ----------
    grid = np.linspace(-1.2, 1.2, TENSOR_N)
    X, Y, Z = np.meshgrid(grid, grid, grid, indexing="ij")
    T_smooth = 1.0 / (0.65 + X**2 + Y**2 + Z**2) + 0.35 * np.sin(1.4 * X * Y) * np.cos(1.3 * Z)

    # 对三个模式分别做 SVD 得到全部左奇异矩阵与模式奇异值
    Us = []
    s_modes = []
    for m in range(3):
        Um, sm, _ = np.linalg.svd(mode_n_unfold(T_smooth, m), full_matrices=False)
        Us.append(Um)
        s_modes.append(sm)

    rs = np.arange(1, HOSVD_R_MAX + 1)
    hosvd_errs = []
    upper_bounds = []
    lower_bounds = []

    for r in rs:
        # 构造截断 HOSVD 重构：T_hat = T ×_1 (U1_r U1_r^T) ×_2 (U2_r U2_r^T) ×_3 (U3_r U3_r^T)
        P1 = Us[0][:, :r] @ Us[0][:, :r].T
        P2 = Us[1][:, :r] @ Us[1][:, :r].T
        P3 = Us[2][:, :r] @ Us[2][:, :r].T
        T_hat = mode_n_product(mode_n_product(mode_n_product(T_smooth, P1, 0), P2, 1), P3, 2)
        hosvd_errs.append(float(np.linalg.norm(T_smooth - T_hat)))

        tail_sq = [float(np.sum(s_modes[m][r:]**2)) for m in range(3)]
        upper_bounds.append(float(np.sqrt(sum(tail_sq))))
        lower_bounds.append(float(np.sqrt(max(tail_sq))))

    hosvd_errs = np.array(hosvd_errs)
    upper_bounds = np.array(upper_bounds)
    lower_bounds = np.array(lower_bounds)

    # 校验不等式下界 <= HOSVD <= 上界在所有 r 上严格成立
    assert np.all(lower_bounds - 1e-12 <= hosvd_errs) and np.all(hosvd_errs <= upper_bounds + 1e-12), "HOSVD 误差界验证失败！"
    print(f"[HOSVD] 16×16×16 光滑张量全部 r=1..{HOSVD_R_MAX} 均严格满足 下界 <= HOSVD 误差 <= √3 倍理论界！")
    print(f"        r=6 时参数压缩比 = {(6**3 + 3*16*6)/(16**3)*100:.1f}%，相对误差 = {hosvd_errs[5]/np.linalg.norm(T_smooth):.2e}")

    ax2.semilogy(rs, upper_bounds, "^--", color=PALETTE["orange"], linewidth=2.0, markersize=5.6,
                 label=r"理论平方和上界 $\sqrt{\sum_{n=1}^3\sum_{i>r}(\sigma_i^{(n)})^2} \leq \sqrt{3}\,e_{\mathrm{opt}}$")
    ax2.semilogy(rs, hosvd_errs, "o-", color=PALETTE["blue"], linewidth=2.6, markersize=6.0,
                 label=r"截断 HOSVD 实测误差 $\|\mathcal{T}-\hat{\mathcal{T}}_{\mathrm{HOSVD}}\|_F$")
    ax2.semilogy(rs, lower_bounds, "v--", color=PALETTE["green"], linewidth=2.0, markersize=5.6,
                 label=r"任意秩-$(r,r,r)$ 逼近理论下界 $\max_n \sqrt{\sum_{i>r}(\sigma_i^{(n)})^2}$")

    ax2.fill_between(rs, lower_bounds, upper_bounds, color=PALETTE["blue"], alpha=0.12)
    rel_r6 = hosvd_errs[5] / np.linalg.norm(T_smooth)
    exp_r6 = int(np.floor(np.log10(rel_r6)))
    mant_r6 = rel_r6 / (10.0 ** exp_r6)
    ax2.text(0.04, 0.05,
             "关键对比（稳健性护城河）：\n"
             r"与 CP 边境秩崩盘截然不同，截断 HOSVD 借助三模式正交投影，" + "\n"
             r"误差永远被严丝合缝夹在 $[e_{\mathrm{opt}},\, \sqrt{3}\,e_{\mathrm{opt}}]$ 狭窄带内！" + "\n"
             rf"$r=6$ 时仅需 $12.3\%$ 存储量，相对误差低至 ${mant_r6:.2f} \times 10^{{{exp_r6}}}$！",
             transform=ax2.transAxes, ha="left", va="bottom", fontsize=7.9, color=PALETTE["dark"], linespacing=1.40,
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.96))

    ax2.set_xlim(0.5, HOSVD_R_MAX + 0.5)
    ax2.set_ylim(2e-8, 30.0)
    ax2.set_xticks(rs)
    ax2.set_xlabel("截断多重线性秩 $r$（即 $(r, r, r)$）", fontsize=10.3)
    ax2.set_ylabel("Frobenius 逼近误差（对数尺度）", fontsize=10.3)
    ax2.legend(loc="upper right", fontsize=7.6, framealpha=0.95)
    ax2.set_title(r"截断 HOSVD（Tucker 分解）准最优误差界实证（$16\times 16\times 16$ 张量）",
                  fontsize=10.2, fontweight="bold", pad=8)

    fig.suptitle(r"第 18 章核心直觉（二）：高阶张量的边境秩深渊（CP）与正交截断稳健护栏（HOSVD）",
                 fontsize=13.4, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch18_tensors_border_rank_hosvd.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_kronecker_and_hadamard()
    plot_border_rank_and_hosvd()
