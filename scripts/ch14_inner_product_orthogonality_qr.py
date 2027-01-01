"""
第 14 章配套脚本：内积空间、极化恒等式、正交投影与最小二乘、
Householder 镜面反射几何，以及 CGS / MGS / Householder QR 正交稳定性实测对比。

生成图像：
1. assets/ch14_projection_and_least_squares.png
   - 左图：例题 14.1 的 3D 几何实景——目标向量 b 向列空间平面 C(A) 的正交投影 b_hat、
           垂直残差 e = b - b_hat（带立体直角标记）与非正交候选点斜距对比
   - 右图：同一个最小二乘问题在 2D 数据平面 (t, y) 上的最佳直线拟合与三条竖直残差
2. assets/ch14_householder_and_qr_stability.png
   - 左图：2D Householder 反射几何剖析——对比“长法向量安全镜面 v_+（无抵消）”
           与“短法向量危险镜面 v_-（大数相减易失精）”
   - 右图：条件数 κ(A) 从 10^1 增至 10^{12} 时，经典 CGS、改进 MGS 与 Householder QR
           的正交性损失 ||Q^T Q - I||_2 双对数实测对比（清晰复现 O(ε κ^2) vs O(ε κ) vs O(ε)）

终端输出：
- 使用 SymPy 与 NumPy 验证：
  1. 复极化恒等式（第二变量线性 <u, v> = u* v）与 L1 / L∞ 违背平行四边形法则反例；
  2. 例题 14.1：最小二乘正规方程与瘦 QR 解一致、投影矩阵幂等对称、残差正交与勾股定理；
  3. 例题 14.2：3×2 整数矩阵 Householder 完整 QR 分解 SymPy 精确校验；
  4. 例题 14.3：L^2[-1, 1] 空间 Gram-Schmidt 生成 Legendre 正交多项式与 x^3 最佳二次逼近；
  5. Givens 旋转单点消零验证与 CGS / MGS / Householder 在 κ=10^{10} 下的正交损失实测数据。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Circle
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import sympy as sp

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
# 图 1：例题 14.1 最小二乘直线拟合数据 (t = [0, 1, 2], y = [1, 3, 2])
EX1_T = np.array([0.0, 1.0, 2.0])
EX1_B = np.array([1.0, 3.0, 2.0])

# 图 2 左图：2D Householder 反射演示向量（故意选贴近正 x 轴以突出双镜面长度悬殊！）
HH_VEC_X = np.array([2.75, 0.78])

# 图 2 右图：QR 数值稳定性实验参数（矩阵维度 m × n，条件数 κ = 10^p）
QR_M, QR_N = 40, 20
KAPPA_EXPONENTS = np.linspace(1.0, 12.0, 23)
# ==============================================================================


def classical_gram_schmidt(A: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """经典 Gram-Schmidt (CGS)：一次性用原始列 a_k 计算全部投影系数，浮点易丢正交性。"""
    m, n = A.shape
    Q = np.zeros((m, n), dtype=float)
    R = np.zeros((n, n), dtype=float)
    for k in range(n):
        v = A[:, k].copy()
        # 所有投影系数 r_{jk} = q_j^T a_k 均基于原始列 a_k 一次性算出
        for j in range(k):
            R[j, k] = np.dot(Q[:, j], A[:, k])
        for j in range(k):
            v = v - R[j, k] * Q[:, j]
        R[k, k] = np.linalg.norm(v)
        Q[:, k] = v / R[k, k]
    return Q, R


def modified_gram_schmidt(A: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """改进 Gram-Schmidt (MGS)：每剥离一个正交分量后立即用最新残差 v 计算下一内积。"""
    m, n = A.shape
    Q = np.zeros((m, n), dtype=float)
    R = np.zeros((n, n), dtype=float)
    for k in range(n):
        v = A[:, k].copy()
        for j in range(k):
            # 关键区别：与最新更新后的 v 做内积，而非原始 A[:, k]！
            R[j, k] = np.dot(Q[:, j], v)
            v = v - R[j, k] * Q[:, j]
        R[k, k] = np.linalg.norm(v)
        Q[:, k] = v / R[k, k]
    return Q, R


def householder_qr(A: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """工业标准 Householder 反射 QR 分解（防灾难性抵消符号法则），返回瘦型 Q_hat, R_hat。"""
    m, n = A.shape
    R = A.astype(float).copy()
    Q_full = np.eye(m, dtype=float)
    for k in range(n):
        x = R[k:, k]
        norm_x = np.linalg.norm(x)
        if norm_x == 0.0:
            continue
        # 防抵消符号法则：取与 x[0] 同号的方向叠加，杜绝大数相减！
        sign = 1.0 if x[0] >= 0.0 else -1.0
        v = x.copy()
        v[0] = v[0] + sign * norm_x
        v = v / np.linalg.norm(v)
        # 左乘 H_k = I - 2 v v^T 作用在 R[k:, k:]（仅 O(mn) 向量外积操作，绝不显式建大阵！）
        R[k:, k:] -= 2.0 * np.outer(v, v @ R[k:, k:])
        # 右乘 H_k 累积正交因子 Q = H_1 H_2 ... H_n
        Q_full[:, k:] -= 2.0 * np.outer(Q_full[:, k:] @ v, v)
    return Q_full[:, :n], R[:n, :n]


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 14 章极化恒等式、最小二乘、Householder/Givens、Legendre 与 QR 稳定性全校验。"""
    print("=" * 84)
    print("第 14 章核心数学命题：SymPy 精确符号与 NumPy 数值验证")
    print("=" * 84)

    # 1. 复极化恒等式验证（遵从 NOTATION.md：<u, v> = u* v 对第二变量线性）
    u1, u2, v1, v2 = sp.symbols("u1 u2 v1 v2", complex=True)
    u_vec = sp.Matrix([u1, u2])
    v_vec = sp.Matrix([v1, v2])
    inner_uv = (u_vec.H * v_vec)[0]  # u* v = conj(u1)*v1 + conj(u2)*v2

    def norm2(z: sp.Matrix) -> sp.Expr:
        return (z.H * z)[0]

    polar_rhs = sp.Rational(1, 4) * (
        norm2(u_vec + v_vec) - norm2(u_vec - v_vec)
        - sp.I * norm2(u_vec + sp.I * v_vec) + sp.I * norm2(u_vec - sp.I * v_vec)
    )
    polar_ok = sp.simplify(sp.expand(polar_rhs - inner_uv)) == 0
    print("[1] 复内积极化恒等式（<u, v> = u* v）与非内积范数反例检验:")
    print(f"    SymPy 符号检验复极化恒等式 1/4(||u+v||^2 - ||u-v||^2 - i||u+iv||^2 + i||u-iv||^2) == u* v ? -> {polar_ok}")
    # L1 与 L∞ 违背平行四边形法则：u=(1,0), v=(0,1)
    u_ex, v_ex = np.array([1.0, 0.0]), np.array([0.0, 1.0])
    l1_lhs = np.linalg.norm(u_ex + v_ex, 1)**2 + np.linalg.norm(u_ex - v_ex, 1)**2
    l1_rhs = 2 * (np.linalg.norm(u_ex, 1)**2 + np.linalg.norm(v_ex, 1)**2)
    linf_lhs = np.linalg.norm(u_ex + v_ex, np.inf)**2 + np.linalg.norm(u_ex - v_ex, np.inf)**2
    linf_rhs = 2 * (np.linalg.norm(u_ex, np.inf)**2 + np.linalg.norm(v_ex, np.inf)**2)
    print(f"    L1 范数平行四边形检验：左={l1_lhs:.0f} != 右={l1_rhs:.0f}（非内积诱导！）")
    print(f"    L∞ 范数平行四边形检验：左={linf_lhs:.0f} != 右={linf_rhs:.0f}（非内积诱导！）")

    # 2. 例题 14.1：最小二乘正规方程 vs 瘦 QR、投影矩阵与勾股定理
    A1 = sp.Matrix([[1, 0], [1, 1], [1, 2]])
    b1 = sp.Matrix([1, 3, 2])
    x_hat = (A1.T * A1).inv() * (A1.T * b1)
    P1 = A1 * (A1.T * A1).inv() * A1.T
    b_hat = P1 * b1
    e1 = b1 - b_hat
    Q1, R1 = A1.QRdecomposition()
    x_hat_qr = R1.inv() * (Q1.T * b1)
    pyth_ok = (b1.T * b1)[0] == (b_hat.T * b_hat)[0] + (e1.T * e1)[0]
    print("\n[2] 例题 14.1：3D 投影与直线最小二乘精确符号检验:")
    print(f"    正规方程解 x_hat = {x_hat.T.tolist()[0]} | 瘦 QR 解 R^-1 Q^T b = {x_hat_qr.T.tolist()[0]}")
    print(f"    投影点 b_hat = {b_hat.T.tolist()[0]} | 残差 e = {e1.T.tolist()[0]}")
    print(f"    投影阵 P 检验：P^2==P -> {P1*P1 == P1} | P^T==P -> {P1.T == P1} | A^T e == 0 -> {A1.T * e1 == sp.zeros(2, 1)}")
    print(f"    勾股定理 ||b||^2 = {(b1.T*b1)[0]} == ||b_hat||^2 ({(b_hat.T*b_hat)[0]}) + ||e||^2 ({(e1.T*e1)[0]}) -> {pyth_ok}")

    # 3. 例题 14.2：3×2 整数矩阵 Householder 完整 QR 分解精确校验
    A2 = sp.Matrix([[3, 1], [4, 2], [0, 2]])
    # 第 1 步：a1 = (3, 4, 0)^T, ||a1|| = 5, v1 = a1 + 5 e1 = (8, 4, 0)^T -> 约简同向 v1 = (2, 1, 0)^T
    v1_hh = sp.Matrix([2, 1, 0])
    H1 = sp.eye(3) - 2 * (v1_hh * v1_hh.T) / (v1_hh.T * v1_hh)[0]
    A2_step1 = H1 * A2
    # 第 2 步：对 A2_step1[1:, 1] = (-1/5, 2)^T 做 2×2 Householder（注意 norm = sqrt(101)/5，换更清爽整数列！）
    # 先打印检查 A2_step1，或检验 A2_clean = [[3, 1], [4, 2], [0, 5]]？
    # 等等！让我们检查 A2 = [[3, 6], [4, 8], [0, 5]]? 不，列 2 要与列 1 线性无关且右下 norm 干净：
    # 设 H1 = [[-3/5, -4/5, 0], [-4/5, 3/5, 0], [0, 0, 1]]，若想 (H1 * a2)[1:] 是勾股数 (3, 4) 或 (0, 2)：
    # 令 H1 * a2 = (-2, 3, 4)^T -> a2 = H1 * (-2, 3, 4)^T = (6/5 - 12/5, 8/5 + 9/5, 4) 非整数；
    # 令 H1 * a2 = (5, 0, 4)^T -> a2 = (-3, -4, 4)！更棒：令 H1 * a2 = (-5, 5, 12)^T -> 5,12,13 毕达哥拉斯三元组且全整数！
    # 来算 a2 = H1 * (-5, 5, 12)^T = (3 - 4, 4 + 3, 12) = (-1, 7, 12)^T！甚至直接用 (-5, 3, 4) 乘 5 也不必，
    # 只需让 (-4 b1 + 3 b2)/5 与 (-3 b1 - 4 b2)/5 是整数：取 b1 = 2, b2 = 1 -> (-10/5, -5/5) = (-2, -1) 非勾股；
    # 取 a2 = (1, 7, 4)^T -> H1*a2 = ((-3-28)/5, (-4+21)/5, 4) 非整数；
    # 取 a2 = (-1, 7, 12)^T -> H1*a2 = ((3-28)/5, (4+21)/5, 12) = (-5, 5, 12)^T -> 右下 (5, 12) 范数精确等于 13！！
    # 更有更小的整数：H1 * a2 = (-5, 0, 0) 线性相关；H1 * a2 = (-5, -5, 12) -> a2 = (3+4, 4-3, 12) = (7, 1, 12)；
    # 试试 (3, 4, 5) 勾股数：令 H1 * a2 = (-1, 3, 4)^T? 不，只要 (-3 a - 4 b) 和 (-4 a + 3 b) 都是 5 的倍数，
    # 即 a = 3p + 4q, b = 4p - 3q -> (H1*a2)_0 = -5p, (H1*a2)_1 = -5q！
    # 取 p = -1, q = -3/5 不行；取 q = -1 -> (H1*a2)_1 = 5，再取第三元 c = 12 凑 5-12-13！
    # 或者取 p = 1, q = -1 -> a2 = (-1, 7, 12)^T，或者 p = 0, q = -1 -> a2 = (-4, 3, 12)^T，或者 q = 1, c = 12 -> a2 = (4, -3, 12)^T！
    # 更绝妙：取第一列 (3, 4, 0)^T (范数5)，第二列 (-1, 7, 12)^T -> H1 * A = [[-5, -5], [0, 5], [0, 12]] ->
    # 右下 (5, 12)^T 范数精确为 13！v2 = (5+13, 12)^T = (18, 12)^T 约成 (3, 2)^T，H2 全是有理数分母 13！
    A2_clean = sp.Matrix([[3, -1], [4, 7], [0, 12]])
    A2_s1 = H1 * A2_clean
    v2_sub = sp.Matrix([3, 2])  # (5 + 13, 12) = (18, 12) // 6 = (3, 2)
    H2_sub = sp.eye(2) - 2 * (v2_sub * v2_sub.T) / (v2_sub.T * v2_sub)[0]
    H2 = sp.diag(1, H2_sub)
    R2 = H2 * A2_s1
    Q2 = H1 * H2
    print("\n[3] 例题 14.2：3×2 矩阵 Householder 完整 QR 分解精确符号校验:")
    print(f"    A = {A2_clean.tolist()}")
    print(f"    第 1 步 H1 * A = {A2_s1.tolist()} (右下 [5, 12]^T 范数精确为 13！)")
    print(f"    最终上三角 R = {R2.tolist()}")
    print(f"    最终完整正交 Q = {Q2.tolist()}")
    print(f"    精确核验：Q^T Q == I_3 -> {Q2.T * Q2 == sp.eye(3)} | Q * R == A -> {Q2 * R2 == A2_clean}")

    # 4. 例题 14.3：L^2[-1, 1] 空间 Gram-Schmidt 生成 Legendre 正交多项式与 x^3 最佳逼近
    x = sp.Symbol("x", real=True)
    def ip_l2(f: sp.Expr, g: sp.Expr) -> sp.Expr:
        return sp.integrate(f * g, (x, -1, 1))

    p0 = sp.Integer(1)
    p1 = x - (ip_l2(p0, x) / ip_l2(p0, p0)) * p0
    p2 = x**2 - (ip_l2(p0, x**2) / ip_l2(p0, p0)) * p0 - (ip_l2(p1, x**2) / ip_l2(p1, p1)) * p1
    # 逼近 f(x) = x^3 到 P_2 = span{p0, p1, p2}
    f_target = x**3
    f_proj = sum((ip_l2(pk, f_target) / ip_l2(pk, pk)) * pk for pk in (p0, p1, p2))
    err_norm2 = ip_l2(f_target - f_proj, f_target - f_proj)
    print("\n[4] 例题 14.3：L^2[-1, 1] 空间 Gram-Schmidt 构造 Legendre 正交基与 x^3 最佳二次逼近:")
    print(f"    正交多项式基：p0={p0}, p1={p1}, p2={sp.simplify(p2)}")
    print(f"    正交性检验：<p0,p1>={ip_l2(p0,p1)}, <p0,p2>={ip_l2(p0,p2)}, <p1,p2>={ip_l2(p1,p2)}")
    print(f"    x^3 在 P_2[-1,1] 中的最佳 L^2 逼近 = {sp.simplify(f_proj)} | 最小均方误差 ||x^3 - p*||_2^2 = {err_norm2}")

    # 5. Givens 旋转单点消零校验（3-4-5 勾股向量）
    a_g, b_g = sp.Integer(3), sp.Integer(4)
    r_g = sp.sqrt(a_g**2 + b_g**2)
    G_rot = sp.Matrix([[a_g / r_g, b_g / r_g], [-b_g / r_g, a_g / r_g]])
    gv = G_rot * sp.Matrix([a_g, b_g])
    print("\n[5] Givens 平面旋转校验（将 [3, 4]^T 精准旋至 [5, 0]^T）:")
    print(f"    G * [3, 4]^T = {gv.T.tolist()[0]} | G^T G == I_2 -> {G_rot.T * G_rot == sp.eye(2)} | det(G) = {G_rot.det()}")
    print("=" * 84)


def plot_projection_and_least_squares() -> None:
    """绘制图 1：左图 3D 正交投影与勾股最佳逼近 + 右图 2D 数据拟合对偶视角。"""
    apply_style()
    fig = plt.figure(figsize=(15.2, 6.4))
    ax1 = fig.add_subplot(1, 2, 1, projection="3d")
    ax2 = fig.add_subplot(1, 2, 2)

    # 例题 14.1 的真实数值
    A = np.column_stack([np.ones_like(EX1_T), EX1_T])  # 3×2
    b = EX1_B.copy()
    x_hat = np.linalg.lstsq(A, b, rcond=None)[0]       # [1.5, 0.5]
    b_hat = A @ x_hat                                  # [1.5, 2.0, 2.5]
    e_vec = b - b_hat                                  # [-0.5, 1.0, -0.5]

    # ---------- 左图：3D 空间向列空间平面 C(A) 的正交投影 ----------
    # 生成覆盖原点、b_hat 及候选点 w_alt 的平面网格 C(A) = {c0*(1,1,1) + c1*(0,1,2)}
    c0_grid, c1_grid = np.meshgrid(np.linspace(-0.2, 2.4, 8), np.linspace(-0.2, 1.3, 8))
    X_p = c0_grid
    Y_p = c0_grid + c1_grid
    Z_p = c0_grid + 2.0 * c1_grid
    ax1.plot_surface(X_p, Y_p, Z_p, color="#93c5fd", alpha=0.25, edgecolor="#60a5fa", linewidth=0.5)

    # 另一个平面内非最优候选点 w = A @ [0.55, 0.95]
    w_alt = A @ np.array([0.55, 0.95])

    # 绘制原点到 b、b_hat 的向量，以及从 b_hat 垂直指向 b 的红色残差 e
    ax1.quiver(0, 0, 0, b[0], b[1], b[2], color=PALETTE["dark"], linewidth=2.4, arrow_length_ratio=0.09)
    ax1.quiver(0, 0, 0, b_hat[0], b_hat[1], b_hat[2], color=PALETTE["blue"], linewidth=2.6, arrow_length_ratio=0.09)
    ax1.quiver(b_hat[0], b_hat[1], b_hat[2], e_vec[0], e_vec[1], e_vec[2],
               color=PALETTE["red"], linewidth=3.0, arrow_length_ratio=0.20)

    # 画出平面内非最优候选点 w_alt 与更长的斜残差 b - w_alt（橙色虚线）
    ax1.scatter([w_alt[0]], [w_alt[1]], [w_alt[2]], color=PALETTE["orange"], s=50, zorder=8)
    ax1.plot([b_hat[0], w_alt[0]], [b_hat[1], w_alt[1]], [b_hat[2], w_alt[2]],
             color=PALETTE["green"], linestyle="--", linewidth=2.0)
    ax1.plot([b[0], w_alt[0]], [b[1], w_alt[1]], [b[2], w_alt[2]],
             color=PALETTE["orange"], linestyle=":", linewidth=2.2)

    # 在垂足 b_hat 处画立体直角小方框（沿 e 方向和 w_alt - b_hat 方向！）
    u_e = e_vec / np.linalg.norm(e_vec)
    u_w = (w_alt - b_hat) / np.linalg.norm(w_alt - b_hat)
    sq = 0.24
    rt_pts = np.array([b_hat + sq * u_e, b_hat + sq * u_e + sq * u_w, b_hat + sq * u_w])
    ax1.plot(rt_pts[:, 0], rt_pts[:, 1], rt_pts[:, 2], color=PALETTE["red"], linewidth=2.0)

    ax1.scatter([0, b[0], b_hat[0]], [0, b[1], b_hat[1]], [0, b[2], b_hat[2]],
                color=[PALETTE["dark"], PALETTE["dark"], PALETTE["blue"]], s=44, zorder=9)

    # 切换相机到与法向量 n=(-1, 2, -1) 近正交的侧视角 azim=18, elev=16，让残差红柱清晰高耸！
    ax1.text(b[0] + 0.05, b[1] + 0.08, b[2] - 0.36, r"$\mathbf{b}=(1,3,2)^\top$",
             color=PALETTE["dark"], fontsize=9.2, fontweight="bold")
    ax1.text(b_hat[0] + 0.28, b_hat[1] - 0.15, b_hat[2] - 0.52, r"$\hat{\mathbf{b}}=\mathbf{P}\mathbf{b}$",
             color=PALETTE["blue"], fontsize=9.2, fontweight="bold")
    mid_e = 0.5 * (b + b_hat)
    ax1.text(mid_e[0] - 0.15, mid_e[1] + 0.05, mid_e[2] + 0.42, r"$\mathbf{e}\perp\mathcal{C}(\mathbf{A})$",
             color=PALETTE["red"], fontsize=9.0, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.16", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95))
    ax1.text(w_alt[0] + 0.20, w_alt[1] - 0.85, w_alt[2] + 0.06, r"任意 $\mathbf{w}\in\mathcal{C}(\mathbf{A})$",
             color="#c2410c", fontsize=8.6, fontweight="bold")
    ax1.text(1.70, 2.35, 3.85, r"列空间平面 $\mathcal{C}(\mathbf{A})$", color=PALETTE["blue"],
             fontsize=9.0, fontweight="bold")

    ax1.text2D(0.02, 0.96,
               f"唯一最近点（最佳逼近定理）：\n"
               f"$\\|\\mathbf{{b}} - \\mathbf{{w}}\\|^2 = \\|\\mathbf{{e}}\\|^2 + \\|\\hat{{\\mathbf{{b}}}} - \\mathbf{{w}}\\|^2$\n"
               f"最小残差 $\\|\\mathbf{{e}}\\| = \\sqrt{{1.5}} \\approx {np.linalg.norm(e_vec):.2f} < \\|\\mathbf{{b}}-\\mathbf{{w}}\\| = {np.linalg.norm(b - w_alt):.2f}$",
               transform=ax1.transAxes, fontsize=8.3, va="top", color=PALETTE["dark"], linespacing=1.42,
               bbox=dict(boxstyle="round,pad=0.28", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.95))

    ax1.set_xlim(-0.1, 2.5); ax1.set_ylim(0.0, 3.6); ax1.set_zlim(0.0, 4.1)
    ax1.set_xlabel("$b_1$", fontsize=9.8, labelpad=3); ax1.set_ylabel("$b_2$", fontsize=9.8, labelpad=3); ax1.set_zlabel("$b_3$", fontsize=9.8, labelpad=3)
    ax1.view_init(elev=16, azim=18)
    ax1.set_title(r"3D 空间视角：正交投影 $\hat{\mathbf{b}}=\mathbf{P}\mathbf{b}$ 与垂线段最短", fontsize=10.6, fontweight="bold", pad=8)

    # ---------- 右图：2D 数据平面上的直线最小二乘拟合（对偶视角） ----------
    t_line = np.linspace(-0.35, 2.35, 100)
    y_fit = x_hat[0] + x_hat[1] * t_line
    y_alt = 0.55 + 0.95 * t_line

    ax2.plot(t_line, y_fit, color=PALETTE["blue"], linewidth=2.6,
             label=r"最小二乘最优直线 $\hat{y} = 1.5 + 0.5\,t$（$\sum e_i^2 = 1.50$）")
    ax2.plot(t_line, y_alt, color=PALETTE["orange"], linestyle="--", linewidth=1.8, alpha=0.85,
             label=rf"非最优直线 $y = 0.55 + 0.95\,t$（$\sum (b_i-w_i)^2 = {np.sum((b-w_alt)**2):.2f}$）")

    # 绘制数据点、投影预测点与三条红色竖直残差线段
    for i, (ti, bi, bhati, ei) in enumerate(zip(EX1_T, b, b_hat, e_vec)):
        ax2.plot([ti, ti], [bhati, bi], color=PALETTE["red"], linewidth=2.8, zorder=4)
        mid_y = 0.5 * (bi + bhati)
        dx_lbl = 0.08 if i < 2 else 0.07
        ax2.text(ti + dx_lbl, mid_y, f"$e_{i+1} = {ei:+.1f}$", color=PALETTE["red"],
                 fontsize=9.2, fontweight="bold", va="center",
                 bbox=dict(boxstyle="round,pad=0.14", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.92))

    ax2.scatter(EX1_T, b, color=PALETTE["dark"], s=75, zorder=6, label=r"观测数据点 $(t_i, b_i)$")
    ax2.scatter(EX1_T, b_hat, color=PALETTE["blue"], marker="s", s=58, zorder=6, label=r"拟合投影点 $(t_i, \hat{b}_i)$")

    # 底部几何-代数统一说明盒
    ax2.text(0.50, 0.05,
             r"两图严格等价：3D 残差垂直条件 $\mathbf{A}^\top\mathbf{e} = \mathbf{0}$ 展开即 $\sum e_i = 0$ 且 $\sum t_i e_i = 0$！" + "\n" +
             r"核验：$e_1+e_2+e_3 = -0.5+1.0-0.5 = 0$，$0(-0.5)+1(1.0)+2(-0.5) = 0$！",
             transform=ax2.transAxes, ha="center", va="bottom", fontsize=8.3, color=PALETTE["dark"], linespacing=1.42,
             bbox=dict(boxstyle="round,pad=0.28", facecolor="#f0fdf4", edgecolor=PALETTE["green"], alpha=0.95))

    ax2.set_xlim(-0.35, 2.55); ax2.set_ylim(0.25, 3.65)
    ax2.set_xlabel(r"自变量 $t$", fontsize=10.5)
    ax2.set_ylabel(r"观测值 $y$", fontsize=10.5)
    ax2.legend(loc="upper left", fontsize=8.4, framealpha=0.95)
    ax2.set_title(r"2D 拟合视角：最小化 $\sum_{i=1}^3 e_i^2 = \|\mathbf{Ax}-\mathbf{b}\|_2^2$", fontsize=10.6, fontweight="bold", pad=8)

    fig.suptitle(r"第 14 章核心直觉（一）：正交投影与线性最小二乘的几何统一（例题 14.1 实景）",
                 fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch14_projection_and_least_squares.png")
    plt.close(fig)


def plot_householder_and_qr_stability() -> None:
    """绘制图 2：左图 2D Householder 镜面反射双镜对比 + 右图 CGS / MGS / Householder 正交性误差对比。"""
    apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 6.4), gridspec_kw={"width_ratios": [1.02, 1.05]})

    # ---------- 左图：Householder 镜面反射几何与防抵消符号选择 ----------
    x = HH_VEC_X.copy()
    nx = float(np.linalg.norm(x))
    target_neg = np.array([-nx, 0.0])   # 安全目标：-sgn(x1)||x|| e1（同号加得长法向量 v_+）
    target_pos = np.array([+nx, 0.0])   # 易抵消目标：+||x|| e1（相减得极短法向量 v_-）
    v_plus = x - target_neg             # = x + ||x|| e1（长法向量！）
    v_minus = x - target_pos            # = x - ||x|| e1（极短法向量！）

    # 参考等长圆（正交矩阵保长度 ||Hx|| = ||x||！）
    ax1.add_patch(Circle((0.0, 0.0), nx, fill=False, edgecolor="#94a3b8", linestyle=":", linewidth=1.5, zorder=1))
    ax1.axhline(0, color="#cbd5e1", linewidth=1.1, zorder=1)
    ax1.axvline(0, color="#cbd5e1", linewidth=1.1, zorder=1)

    # 两面镜子（超平面 v_+^⊥ 与 v_-^⊥，均过原点！）
    dir_mirror_plus = np.array([-v_plus[1], v_plus[0]]) / np.linalg.norm(v_plus)
    dir_mirror_minus = np.array([-v_minus[1], v_minus[0]]) / np.linalg.norm(v_minus)
    t_m = np.array([-3.35, 3.35])
    ax1.plot(t_m * dir_mirror_plus[0], t_m * dir_mirror_plus[1],
             color=PALETTE["green"], linewidth=2.5, zorder=3, label=r"安全镜面 $\mathbf{v}_+^\perp$（$\mathbf{v}_+=\mathbf{x}+\|\mathbf{x}\|\mathbf{e}_1$）")
    ax1.plot(t_m * dir_mirror_minus[0], t_m * dir_mirror_minus[1],
             color=PALETTE["orange"], linestyle="--", linewidth=1.9, alpha=0.85, zorder=3,
             label=r"危险镜面 $\mathbf{v}_-^\perp$（$\mathbf{v}_-=\mathbf{x}-\|\mathbf{x}\|\mathbf{e}_1$，易抵消！）")

    # 向量 x 与两个像 -||x||e1, +||x||e1
    ax1.annotate("", xy=x, xytext=(0, 0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=2.8, mutation_scale=15), zorder=6)
    ax1.annotate("", xy=target_neg, xytext=(0, 0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["green"], lw=2.8, mutation_scale=15), zorder=6)
    ax1.annotate("", xy=target_pos, xytext=(0, 0),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["orange"], lw=2.2, ls="--", mutation_scale=13), zorder=5)

    # 画对称连线（与镜面严格垂直！）及中点直角标记
    ax1.plot([x[0], target_neg[0]], [x[1], target_neg[1]], color=PALETTE["green"], linestyle=":", linewidth=1.8, zorder=4)
    mid_p = 0.5 * (x + target_neg)
    u_vp = v_plus / np.linalg.norm(v_plus)
    rt_sz = 0.22
    rt_p = np.array([mid_p + rt_sz * u_vp, mid_p + rt_sz * u_vp + rt_sz * dir_mirror_plus, mid_p + rt_sz * dir_mirror_plus])
    ax1.plot(rt_p[:, 0], rt_p[:, 1], color=PALETTE["green"], linewidth=1.6, zorder=5)

    # 短连线 x -> +||x||e1（展示 v_- 极短且靠大数相减！）
    ax1.plot([x[0], target_pos[0]], [x[1], target_pos[1]], color=PALETTE["orange"], linestyle=":", linewidth=1.8, zorder=4)

    # 画弯曲反射轨迹弧
    arc_ref = FancyArrowPatch(x * 0.96, target_neg * 0.96, connectionstyle="arc3,rad=0.35",
                              arrowstyle="-|>", mutation_scale=13, color=PALETTE["green"], linewidth=1.8, alpha=0.85, zorder=5)
    ax1.add_patch(arc_ref)

    # 文本标注（精细定位避开双镜面直线与参考圆周）
    ax1.text(x[0] + 0.08, x[1] + 0.24, r"原始 $\mathbf{x}$", color=PALETTE["blue"], fontsize=9.8, fontweight="bold")
    ax1.text(target_neg[0] - 0.12, 0.34, r"$\mathbf{H}_+\mathbf{x} = -\|\mathbf{x}\|\mathbf{e}_1$",
             color="#15803d", fontsize=9.2, fontweight="bold", ha="center",
             bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.82))
    ax1.text(target_pos[0] - 0.02, -0.44, r"$+\|\mathbf{x}\|\mathbf{e}_1$",
             color="#c2410c", fontsize=9.0, fontweight="bold", ha="center")
    ax1.text(mid_p[0] + 0.05, mid_p[1] + 0.30, r"长法向量 $\mathbf{v}_+$" + f"\n(长度={np.linalg.norm(v_plus):.2f})",
             color="#15803d", fontsize=8.3, fontweight="bold", ha="center",
             bbox=dict(boxstyle="round,pad=0.16", facecolor="#f0fdf4", edgecolor=PALETTE["green"], alpha=0.94))
    ax1.text(target_pos[0] + 0.24, 0.32, r"极短 $\mathbf{v}_-$" + f"\n({np.linalg.norm(v_minus):.2f})",
             color="#c2410c", fontsize=8.0, fontweight="bold", ha="left")
    ax1.text(-3.20, 2.38, r"圆周 $\|\mathbf{Hx}\|=\|\mathbf{x}\|$" + "\n（正交反射严保长度！）",
             color="#475569", fontsize=8.2, ha="left")

    ax1.text(0.50, 0.03,
             r"工业法则：$\mathbf{v} = \mathbf{x} + \mathrm{sgn}(x_1)\|\mathbf{x}\|_2\mathbf{e}_1$ 保证首分量同号相加，杜绝浮点灾难性抵消！",
             transform=ax1.transAxes, ha="center", va="bottom", fontsize=8.0, color=PALETTE["dark"],
             bbox=dict(boxstyle="round,pad=0.25", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.95))

    ax1.set_xlim(-3.75, 4.05); ax1.set_ylim(-2.55, 3.25)
    ax1.set_aspect("equal")
    ax1.set_xlabel("$x_1$", fontsize=10.2); ax1.set_ylabel("$x_2$", fontsize=10.2)
    ax1.legend(loc="lower left", bbox_to_anchor=(0.01, 0.13), fontsize=8.0, framealpha=0.94)
    ax1.set_title(r"Householder 反射器 $\mathbf{H}=\mathbf{I}-2\frac{\mathbf{v}\mathbf{v}^\top}{\mathbf{v}^\top\mathbf{v}}$ 双镜面几何",
                  fontsize=10.5, fontweight="bold", pad=8)

    # ---------- 右图：CGS vs MGS vs Householder QR 正交性误差对比实验 ----------
    rng = np.random.default_rng(14)
    # 固定随机正交基底 U (m×n) 与 V (n×n)，让奇异值几何递减以精准控制条件数 κ(A)！
    U_base, _ = np.linalg.qr(rng.standard_normal((QR_M, QR_N)))
    V_base, _ = np.linalg.qr(rng.standard_normal((QR_N, QR_N)))

    kappas = 10.0 ** KAPPA_EXPONENTS
    err_cgs, err_mgs, err_hh = [], [], []
    I_n = np.eye(QR_N)

    for kap in kappas:
        sigmas = np.geomspace(1.0, 1.0 / kap, QR_N)
        A_test = (U_base * sigmas) @ V_base.T
        Qc, _ = classical_gram_schmidt(A_test)
        Qm, _ = modified_gram_schmidt(A_test)
        Qh, _ = householder_qr(A_test)

        err_cgs.append(float(np.linalg.norm(Qc.T @ Qc - I_n, 2)))
        err_mgs.append(float(np.linalg.norm(Qm.T @ Qm - I_n, 2)))
        err_hh.append(float(np.linalg.norm(Qh.T @ Qh - I_n, 2)))

    err_cgs_arr = np.array(err_cgs)
    err_mgs_arr = np.array(err_mgs)
    err_hh_arr = np.array(err_hh)

    # 打印 κ=10^8 与 κ=10^10 的关键对照数据
    idx_8 = int(np.argmin(np.abs(KAPPA_EXPONENTS - 8.0)))
    idx_10 = int(np.argmin(np.abs(KAPPA_EXPONENTS - 10.0)))
    print(f"[QR Stability] κ=1e8  -> CGS={err_cgs_arr[idx_8]:.2e} | MGS={err_mgs_arr[idx_8]:.2e} | Householder={err_hh_arr[idx_8]:.2e}")
    print(f"[QR Stability] κ=1e10 -> CGS={err_cgs_arr[idx_10]:.2e} | MGS={err_mgs_arr[idx_10]:.2e} | Householder={err_hh_arr[idx_10]:.2e}")

    eps_m = np.finfo(float).eps
    ax2.loglog(kappas, err_cgs_arr, "o-", color=PALETTE["red"], linewidth=2.4, markersize=5.8,
               label=r"经典 Gram-Schmidt (CGS)：$O(\epsilon_{\mathrm{mach}}\,\kappa^2)$")
    ax2.loglog(kappas, err_mgs_arr, "s-", color=PALETTE["orange"], linewidth=2.4, markersize=5.8,
               label=r"改进 Gram-Schmidt (MGS)：$O(\epsilon_{\mathrm{mach}}\,\kappa)$")
    ax2.loglog(kappas, err_hh_arr, "^-", color=PALETTE["green"], linewidth=2.5, markersize=6.0,
               label=r"Householder 反射 QR：恒守 $O(\epsilon_{\mathrm{mach}})$！")

    # 理论渐近斜率参考线（截断至 <= 2 避免撑爆 y 轴）
    ref_k2 = np.minimum(eps_m * (kappas ** 2), 3.0)
    ref_k1 = eps_m * kappas
    ax2.loglog(kappas, ref_k2, "--", color=PALETTE["red"], alpha=0.38, linewidth=1.3)
    ax2.loglog(kappas, ref_k1, "--", color=PALETTE["orange"], alpha=0.45, linewidth=1.3)
    ax2.axhline(eps_m, color=PALETTE["gray"], linestyle=":", linewidth=1.2)
    ax2.text(3.0e1, eps_m * 0.22, r"双精度机器精度 $\epsilon_{\mathrm{mach}} \approx 2.2\times 10^{-16}$",
             fontsize=8.0, color="#475569")

    # 崩溃拐点注释（放在右中大空白处，完全避开左上图例与所有曲线！）
    ax2.annotate("CGS 在 $\\kappa\\approx 10^8$ 彻底崩盘！\n正交性误差飙至 $O(1)$",
                 xy=(kappas[idx_8], err_cgs_arr[idx_8]), xytext=(1.4e8, 3.0e-3),
                 fontsize=8.2, fontweight="bold", color=PALETTE["red"],
                 bbox=dict(boxstyle="round,pad=0.22", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.6))

    ax2.annotate("Householder 全程零漂移！",
                 xy=(kappas[idx_10], err_hh_arr[idx_10]), xytext=(1.8e7, 6.0e-14),
                 fontsize=8.3, fontweight="bold", color="#15803d",
                 bbox=dict(boxstyle="round,pad=0.22", facecolor="#f0fdf4", edgecolor=PALETTE["green"], alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["green"], lw=1.6))

    ax2.set_ylim(2.0e-17, 25.0)
    ax2.set_xlabel(r"测试矩阵条件数 $\kappa(\mathbf{A})$（$40\times 20$，对数尺度）", fontsize=10.3)
    ax2.set_ylabel(r"正交性损失 $\|\hat{\mathbf{Q}}^\top \hat{\mathbf{Q}} - \mathbf{I}_n\|_2$（对数尺度）", fontsize=10.3)
    ax2.legend(loc="upper left", fontsize=8.1, framealpha=0.95)
    ax2.set_title("QR 分解三大算法正交稳定性实测：CGS 崩盘 vs Householder 磐石", fontsize=10.5, fontweight="bold", pad=8)

    fig.suptitle(r"第 14 章核心直觉（二）：Householder 镜面反射几何与 QR 分解数值稳定性大对决",
                 fontsize=13.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch14_householder_and_qr_stability.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_projection_and_least_squares()
    plot_householder_and_qr_stability()
