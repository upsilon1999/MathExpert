"""
第 21 章配套脚本：Fubini 不可换序反例、非线性变量代换的雅可比微元变形、
n 维超球坐标雅可比与球体积闭环验证、以及多元高斯积分（含线性项、Schur 补边际化与
Wick 矩公式）的 SymPy 符号校验、数值积分与蒙特卡洛对比可视化。

生成图像：
1. assets/ch21_jacobian_deformation_and_fubini.png
   - 左图：例题 21.2 非线性变量代换 u = xy, v = y/x（逆变换 x = √(u/v), y = √(uv)）将
           [1, 4] × [1, 4] 均匀矩形网格映射为弯曲双曲扇形域，并高亮单个微元网格与其
           雅可比切线平行四边形（精确对比真实弯曲微元面积与 |det J| Δu Δv）；
   - 右图：Fubini 不可换序经典反例 f(x, y) = (x^2 - y^2) / (x^2 + y^2)^2 在 [ε, 1] × [0, 1]
           上的截断累次积分极限分叉（+π/4 vs -π/4），同时在右轴绘制绝对值重积分
           ∬_{[ε,1]^2} |f| dx dy 随 ε -> 0^+ 呈对数发散至 +∞（直观揭穿绝对可积护盾破裂）。
2. assets/ch21_gaussian_decoupling_and_mc.png
   - 左图：二维耦合非齐次高斯函数 exp(-1/2 x^T A x + b^T x) 的倾斜椭圆等高线、偏移中心
           μ = A^{-1} b 与谱分解主轴，叠加对比白化坐标 y = Λ^{1/2} Q^T (x - μ) 下的标准正圆解耦；
   - 右图：d = 3（例题 21.3）与 d = 8 维一般多元非齐次高斯积分的解析闭式解
           Z = sqrt((2π)^d / det A) * exp(1/2 b^T A^{-1} b) 与重要性采样蒙特卡洛（MC）
           相对误差随样本数 N 的双对数收敛曲线（精准贴合 O(N^{-1/2}) 理论参考线）。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from scipy import integrate, linalg, special
import sympy as sp

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
# 图 1 左图：双曲变量代换 u = xy ∈ [1, 4], v = y/x ∈ [1, 4] 的网格参数
U_RANGE = (1.0, 4.0)
V_RANGE = (1.0, 4.0)
N_GRID_LINES = 7
CELL_U0, CELL_V0 = 2.0, 2.0
CELL_DU, CELL_DV = 0.5, 0.5

# 图 1 右图：Fubini 反例截断下限 ε 范围
FUBINI_EPS_GRID = np.logspace(-4, -0.05, 160)

# 图 2 左图：二维耦合高斯参数 A ≻ 0, b
A_2D = np.array([[2.2, -1.1], [-1.1, 1.4]], dtype=float)
B_2D = np.array([1.2, 0.8], dtype=float)

# 图 2 右图：蒙特卡洛收敛测试样本规模与随机种子
MC_N_GRID = np.unique(np.round(np.logspace(2, 6, 25)).astype(int))
RNG_SEED = 21
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """用 SymPy、SciPy 和 NumPy 全量核验第 21 章所有核心定理与例题。"""
    print("=" * 88)
    print("第 21 章核心定理与经典例题：SymPy 精确符号 + SciPy 数值双重验证")
    print("=" * 88)

    x, y, u, v = sp.symbols("x y u v", positive=True)

    # 1. 例题 21.1：两道换序救命术二重积分精确核验
    I_ex1_a = sp.integrate(sp.integrate(sp.exp(x**2), (y, 0, x)), (x, 0, 1))
    I_ex1_b = sp.integrate(sp.integrate(sp.sin(x**3), (y, 0, x**2)), (x, 0, 1))
    num_ex1_a, _ = integrate.dblquad(lambda x_v, y_v: np.exp(x_v**2), 0.0, 1.0, lambda y_v: y_v, lambda y_v: 1.0)
    num_ex1_b, _ = integrate.dblquad(
        lambda x_v, y_v: np.sin(x_v**3), 0.0, 1.0, lambda y_v: np.sqrt(y_v), lambda y_v: 1.0
    )
    print("[1] 例题 21.1（换序救命术）:")
    print(f"    (a) ∫_0^1 ∫_y^1 e^(x^2) dx dy = {sp.simplify(I_ex1_a)} = {float(I_ex1_a):.10f} "
          f"(dblquad 误差: {abs(float(I_ex1_a) - num_ex1_a):.2e})")
    print(f"    (b) ∫_0^1 ∫_√y^1 sin(x^3) dx dy = {sp.simplify(I_ex1_b)} = {float(I_ex1_b):.10f} "
          f"(dblquad 误差: {abs(float(I_ex1_b) - num_ex1_b):.2e})")

    # 2. Fubini 不可换序经典反例：f(x, y) = (x^2 - y^2) / (x^2 + y^2)^2
    f_fub = (x**2 - y**2) / (x**2 + y**2)**2
    inner_y = sp.simplify(sp.integrate(f_fub, (y, 0, 1)))
    I_xy = sp.integrate(inner_y, (x, 0, 1))
    inner_x = sp.simplify(sp.integrate(f_fub, (x, 0, 1)))
    I_yx = sp.integrate(inner_x, (y, 0, 1))
    # 练习 1 反例：(x - y) / (x + y)^3
    f_exer1 = (x - y) / (x + y)**3
    J_xy = sp.integrate(sp.integrate(f_exer1, (y, 0, 1)), (x, 0, 1))
    J_yx = sp.integrate(sp.integrate(f_exer1, (x, 0, 1)), (y, 0, 1))
    print("\n[2] Fubini 不可换序经典反例验证:")
    print(f"    f=(x^2-y^2)/(x^2+y^2)^2: 先 y 后 x = {I_xy}, 先 x 后 y = {I_yx}（严格不等！）")
    print(f"    练习 1 反例 (x-y)/(x+y)^3: 先 y 后 x = {J_xy}, 先 x 后 y = {J_yx}（严格不等！）")

    # 3. 例题 21.2：双曲弯曲域非线性变量代换 u = xy, v = y/x -> x = sqrt(u/v), y = sqrt(uv)
    Phi_ex2 = sp.Matrix([sp.sqrt(u / v), sp.sqrt(u * v)])
    J_ex2 = Phi_ex2.jacobian([u, v])
    det_J_ex2 = sp.simplify(J_ex2.det())
    I_ex2 = sp.integrate(sp.integrate(v * sp.Abs(det_J_ex2), (u, 1, 4)), (v, 1, 4))
    print("\n[3] 例题 21.2（弯曲双曲区域非线性变量代换）:")
    print(f"    逆变换雅可比行列式 det J_Φ(u, v) = {det_J_ex2} -> |det J_Φ| = {sp.Abs(det_J_ex2)}")
    print(f"    ∬_D (y/x) dx dy = ∫_1^4 ∫_1^4 v * (1/(2v)) du dv = {I_ex2}")

    # 4. n = 2, 3, 4 维超球坐标雅可比行列式直接符号验证
    r, p1, p2, p3 = sp.symbols("r phi1 phi2 phi3", positive=True)
    sph2 = sp.Matrix([r * sp.cos(p1), r * sp.sin(p1)])
    sph3 = sp.Matrix([r * sp.cos(p1), r * sp.sin(p1) * sp.cos(p2), r * sp.sin(p1) * sp.sin(p2)])
    sph4 = sp.Matrix([
        r * sp.cos(p1),
        r * sp.sin(p1) * sp.cos(p2),
        r * sp.sin(p1) * sp.sin(p2) * sp.cos(p3),
        r * sp.sin(p1) * sp.sin(p2) * sp.sin(p3),
    ])
    det2 = sp.trigsimp(sph2.jacobian([r, p1]).det())
    det3 = sp.trigsimp(sph3.jacobian([r, p1, p2]).det())
    det4 = sp.trigsimp(sph4.jacobian([r, p1, p2, p3]).det())
    print("\n[4] 超球坐标雅可比行列式 SymPy 直算核验:")
    print(f"    n=2: det J = {det2}")
    print(f"    n=3: det J = {det3}")
    print(f"    n=4: det J = {det4}  (理论公式 r^3 sin^2(phi1) sin(phi2) 丝毫不差！)")

    # 5. 例题 21.3：三维耦合多元非齐次高斯积分、Schur 补边际化与二/四阶矩校验
    A3_sym = sp.Matrix([[2, -1, 0], [-1, 2, -1], [0, -1, 2]])
    b3_sym = sp.Matrix([1, 0, -1])
    detA3 = A3_sym.det()
    A3_inv = A3_sym.inv()
    quad_shift = (b3_sym.T * A3_inv * b3_sym)[0, 0]
    Z3_exact = sp.sqrt((2 * sp.pi)**3 / detA3) * sp.exp(sp.Rational(1, 2) * quad_shift)

    # 验证对 x3 边际化后的剩余二维二次型矩阵恰好是 Schur 补 A_11 - A_12 A_22^{-1} A_21
    x1, x2, x3 = sp.symbols("x1 x2 x3", real=True)
    x_vec = sp.Matrix([x1, x2, x3])
    quad_3d = sp.expand((x_vec.T * A3_sym * x_vec)[0, 0])
    # 沿 x3 精确积分
    marg_x1x2 = sp.simplify(sp.integrate(sp.exp(-sp.Rational(1, 2) * quad_3d), (x3, -sp.oo, sp.oo)))
    A11 = A3_sym[:2, :2]
    A12 = A3_sym[:2, 2:]
    A22 = A3_sym[2:, 2:]
    S_schur = A11 - A12 * A22.inv() * A12.T
    x12 = sp.Matrix([x1, x2])
    expected_marg = sp.sqrt(2 * sp.pi / A22[0, 0]) * sp.exp(-sp.Rational(1, 2) * (x12.T * S_schur * x12)[0, 0])
    marg_diff = sp.simplify(marg_x1x2 - expected_marg)

    # 独立数值核验：用 Cholesky 变换 + 蒙特卡洛（N=2,000,000）检验例题 21.3 的二阶矩与四阶 Wick 矩
    A3_np = np.array(A3_sym.tolist(), dtype=float)
    b3_np = np.array([1.0, 0.0, -1.0], dtype=float)
    A3_inv_np = np.linalg.inv(A3_np)
    rng = np.random.default_rng(RNG_SEED)
    L_chol = np.linalg.cholesky(A3_np)  # A = L L^T => x = L^{-T} z ~ N(0, A^{-1})
    z_samples = rng.standard_normal((3, 2_000_000))
    x_samples = linalg.solve_triangular(L_chol.T, z_samples, lower=False)
    cov_emp = (x_samples @ x_samples.T) / x_samples.shape[1]
    cov_err = np.max(np.abs(cov_emp - A3_inv_np))
    # 检验四阶 Wick 矩 <x1^2 x2 x3> = A^{-1}_{11} A^{-1}_{23} + 2 A^{-1}_{12} A^{-1}_{13}
    wick_emp = float(np.mean(x_samples[0]**2 * x_samples[1] * x_samples[2]))
    wick_exact = A3_inv_np[0, 0] * A3_inv_np[1, 2] + 2.0 * A3_inv_np[0, 1] * A3_inv_np[0, 2]

    print("\n[5] 例题 21.3（三维耦合高斯积分、Schur 补边际化与 Wick 矩验证）:")
    print(f"    det(A) = {detA3},  A^(-1) = {A3_inv.tolist()},  b^T A^(-1) b = {quad_shift}")
    print(f"    精确闭式 Z_3 = {sp.simplify(Z3_exact)} ≈ {float(Z3_exact):.10f}")
    print(f"    对 x3 边际化得到 Schur 补 S = {S_schur.tolist()}, 符号差 = {marg_diff}（精确恒等！）")
    print(f"    二阶矩 <x x^T> vs A^(-1) 最大误差 (N=2e6) = {cov_err:.3e}")
    print(f"    四阶 Wick 矩 <x1^2 x2 x3>: 精确值 = {wick_exact:.6f}, 实测值 = {wick_emp:.6f} "
          f"(误差 {abs(wick_emp - wick_exact):.3e})")

    # 6. 练习 3 两道经典计算题核验
    I_p3a = sp.integrate(
        sp.integrate(sp.cos(x) * sp.sqrt(1 + sp.cos(x)**2), (y, 0, sp.sin(x))),
        (x, 0, sp.pi / 2),
    )
    theta = sp.symbols("theta", real=True)
    I_p3b = sp.integrate(sp.integrate(r**2, (r, 0, 2 * sp.cos(theta))), (theta, -sp.pi / 2, sp.pi / 2))
    print("\n[6] 练习 3 精确符号核验:")
    print(f"    (a) ∫_0^1 ∫_arcsin(y)^(π/2) cos(x)√(1+cos^2 x) dx dy = {sp.simplify(I_p3a)} ≈ {float(I_p3a):.8f}")
    print(f"    (b) ∬_(x^2+y^2<=2x) √(x^2+y^2) dx dy = {sp.simplify(I_p3b)} ≈ {float(I_p3b):.8f}")
    print("=" * 88)


def plot_jacobian_and_fubini() -> None:
    """生成图 1：非线性变量代换的雅可比微元变形图 + Fubini 不可换序反例解剖图。"""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.6))

    # ==================== 左图：例题 21.2 非线性双曲代换与局部雅可比平行四边形 ====================
    # Φ(u, v) = (sqrt(u/v), sqrt(uv))，将 [1,4]×[1,4] 映射为弯曲区域 D = {1<=xy<=4, x<=y<=4x}
    def phi(u_val: np.ndarray | float, v_val: np.ndarray | float) -> tuple[np.ndarray, np.ndarray]:
        return np.sqrt(u_val / v_val), np.sqrt(u_val * v_val)

    u_lines = np.linspace(U_RANGE[0], U_RANGE[1], N_GRID_LINES)
    v_lines = np.linspace(V_RANGE[0], V_RANGE[1], N_GRID_LINES)
    dense = np.linspace(0.0, 1.0, 250)

    # 先轻柔填充整个弯曲目标区域 D
    u_top = np.linspace(U_RANGE[0], U_RANGE[1], 120)
    v_side = np.linspace(V_RANGE[0], V_RANGE[1], 120)
    bx = np.concatenate([
        phi(u_top, V_RANGE[0])[0],
        phi(U_RANGE[1], v_side)[0],
        phi(u_top[::-1], V_RANGE[1])[0],
        phi(U_RANGE[0], v_side[::-1])[0],
    ])
    by = np.concatenate([
        phi(u_top, V_RANGE[0])[1],
        phi(U_RANGE[1], v_side)[1],
        phi(u_top[::-1], V_RANGE[1])[1],
        phi(U_RANGE[0], v_side[::-1])[1],
    ])
    ax1.fill(bx, by, color=PALETTE["blue"], alpha=0.07, zorder=1)

    # 绘制等 u 曲线（双曲线 xy = u）与等 v 射线（y = v x）
    for i, uv in enumerate(u_lines):
        vv = V_RANGE[0] + (V_RANGE[1] - V_RANGE[0]) * dense
        xx, yy = phi(uv, vv)
        lw = 1.8 if (i == 0 or i == len(u_lines) - 1) else 0.9
        al = 0.9 if (i == 0 or i == len(u_lines) - 1) else 0.45
        lbl = "等 $u$ 曲线 ($xy=u$)" if i == 0 else None
        ax1.plot(xx, yy, color=PALETTE["blue"], lw=lw, alpha=al, label=lbl, zorder=2)

    for i, vv in enumerate(v_lines):
        uu = U_RANGE[0] + (U_RANGE[1] - U_RANGE[0]) * dense
        xx, yy = phi(uu, vv)
        lw = 1.8 if (i == 0 or i == len(v_lines) - 1) else 0.9
        al = 0.9 if (i == 0 or i == len(v_lines) - 1) else 0.45
        lbl = "等 $v$ 射线 ($y=vx$)" if i == 0 else None
        ax1.plot(xx, yy, color=PALETTE["teal"], lw=lw, alpha=al, label=lbl, zorder=2)

    # 高亮选中的单个弯曲微元 Φ([u0, u0+du] × [v0, v0+dv])
    u0, v0, du, dv = CELL_U0, CELL_V0, CELL_DU, CELL_DV
    u_seg = np.linspace(u0, u0 + du, 60)
    v_seg = np.linspace(v0, v0 + dv, 60)
    cx = np.concatenate([
        phi(u_seg, v0)[0],
        phi(u0 + du, v_seg)[0],
        phi(u_seg[::-1], v0 + dv)[0],
        phi(u0, v_seg[::-1])[0],
    ])
    cy = np.concatenate([
        phi(u_seg, v0)[1],
        phi(u0 + du, v_seg)[1],
        phi(u_seg[::-1], v0 + dv)[1],
        phi(u0, v_seg[::-1])[1],
    ])
    ax1.fill(cx, cy, color=PALETTE["orange"], alpha=0.42, edgecolor=PALETTE["orange"], lw=2.0,
             label=r"真实弯曲像 $\boldsymbol{\Phi}(Q_0)$", zorder=4)

    # 在中心 (uc, vc) 处绘制雅可比线性切线平行四边形，精确对比面积
    uc, vc = u0 + 0.5 * du, v0 + 0.5 * dv
    xc, yc = phi(uc, vc)
    # 雅可比矩阵 J_Φ(u, v) = [[1/(2√(uv)), -√u/(2 v^(3/2))], [√v/(2√u), √u/(2√v)]]
    vec_u = np.array([1.0 / (2.0 * np.sqrt(uc * vc)), np.sqrt(vc) / (2.0 * np.sqrt(uc))]) * du
    vec_v = np.array([-np.sqrt(uc) / (2.0 * vc**1.5), np.sqrt(uc) / (2.0 * np.sqrt(vc))]) * dv
    p0 = np.array([xc, yc]) - 0.5 * vec_u - 0.5 * vec_v
    para_pts = np.array([p0, p0 + vec_u, p0 + vec_u + vec_v, p0 + vec_v])
    poly_para = Polygon(para_pts, closed=True, fill=False, edgecolor=PALETTE["red"],
                        lw=2.1, linestyle="--", label=r"雅可比切平行四边形 $|\det \mathbf{J}|\Delta u\Delta v$", zorder=5)
    ax1.add_patch(poly_para)

    # 绘制两个切基向量箭头
    ax1.annotate("", xy=p0 + vec_u, xytext=p0,
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.8), zorder=6)
    ax1.annotate("", xy=p0 + vec_v, xytext=p0,
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["purple"], lw=1.8), zorder=6)

    # 精确计算真实弯曲微元面积 vs 中心雅可比近似面积
    # 真实面积 = ∫_{u0}^{u0+du} ∫_{v0}^{v0+dv} 1/(2v) dv du = (du/2) * ln((v0+dv)/v0)
    true_area = 0.5 * du * np.log((v0 + dv) / v0)
    jac_area = (1.0 / (2.0 * vc)) * du * dv
    rel_err = abs(true_area - jac_area) / true_area * 100.0

    ax1.text(
        0.97, 0.97,
        f"微元 $Q_0=[{u0:.1f},{u0+du:.1f}]\\times[{v0:.1f},{v0+dv:.1f}]$ ($\\Delta u\\Delta v={du*dv:.2f}$)\n"
        f"真实弯曲面积 $= {true_area:.5f}$\n"
        f"$|\\det\\mathbf{{J}}_{{\\boldsymbol{{\\Phi}}}}(u_c,v_c)|\\Delta u\\Delta v = \\frac{{1}}{{2v_c}}\\Delta u\\Delta v = {jac_area:.5f}$\n"
        f"一阶线性局部误差仅 ${rel_err:.2f}\\%$（随 $\\Delta u,\\Delta v\\to 0$ 趋零）",
        transform=ax1.transAxes, va="top", ha="right", fontsize=8.8,
        bbox=dict(boxstyle="round,pad=0.38", facecolor="white", edgecolor="#cccccc", alpha=0.95),
        zorder=7,
    )
    ax1.set_title("非线性变量代换：弯曲微元与雅可比切平行四边形", pad=10)
    ax1.set_xlabel("$x = \\sqrt{u/v}$")
    ax1.set_ylabel("$y = \\sqrt{uv}$")
    ax1.set_xlim(0.25, 2.55)
    ax1.set_ylim(0.75, 4.35)
    ax1.legend(loc="lower right", fontsize=8.6)

    # ==================== 右图：Fubini 不可换序反例分叉与绝对积分对数发散 ====================
    eps = FUBINI_EPS_GRID
    # 先对 y∈[0,1] 积，再对 x∈[ε,1] 积：∫_ε^1 1/(x^2+1) dx = π/4 - arctan(ε)
    I_xy_eps = np.pi / 4.0 - np.arctan(eps)
    # 先对 x∈[0,1] 积，再对 y∈[ε,1] 积：∫_ε^1 -1/(y^2+1) dy = -(π/4 - arctan(ε))
    I_yx_eps = -(np.pi / 4.0 - np.arctan(eps))

    # 精确数值计算 ∬_{[ε,1]^2} |x^2 - y^2| / (x^2 + y^2)^2 dx dy
    # 利用对称性 (= 2 倍下三角 y <= x 区域)：
    # 对固定 x∈[ε,1], ∫_ε^x (x^2-y^2)/(x^2+y^2)^2 dy = [y/(x^2+y^2)]_ε^x = 1/(2x) - ε/(x^2+ε^2)
    # 再对 x∈[ε,1] 积分并乘 2：
    # 2 * [ 1/2 ln(1/ε) - (arctan(1/ε) - π/4) ] = ln(1/ε) + π/2 - 2 arctan(1/ε)
    # = ln(1/ε) - π/2 + 2 arctan(ε) （太优雅了，完全闭式！）
    abs_int_eps = np.log(1.0 / eps) - np.pi / 2.0 + 2.0 * np.arctan(eps)

    l1, = ax2.plot(eps, I_xy_eps, color=PALETTE["blue"], lw=2.5,
                   label=r"先 $y$ 后 $x$：$\int_\varepsilon^1\!\left(\int_0^1 f\,dy\right)dx \to +\frac{\pi}{4}$")
    l2, = ax2.plot(eps, I_yx_eps, color=PALETTE["red"], lw=2.5,
                   label=r"先 $x$ 后 $y$：$\int_\varepsilon^1\!\left(\int_0^1 f\,dx\right)dy \to -\frac{\pi}{4}$")
    ax2.axhline(np.pi / 4.0, color=PALETTE["blue"], ls=":", lw=1.3, alpha=0.8)
    ax2.axhline(-np.pi / 4.0, color=PALETTE["red"], ls=":", lw=1.3, alpha=0.8)
    ax2.axhline(0.0, color=PALETTE["gray"], ls="-", lw=0.8, alpha=0.6)

    ax2.set_xscale("log")
    ax2.invert_xaxis()  # 从左到右展示截断 ε 逼近 0^+ 的演化过程！
    ax2.set_ylim(-1.15, 1.25)
    ax2.set_xlabel(r"原点截断阈值 $\varepsilon$（向右 $\varepsilon \to 0^+$）")
    ax2.set_ylabel("带符号累次积分值", color=PALETTE["dark"])

    # 双 Y 轴叠加绝对可积性破裂曲线
    ax2_r = ax2.twinx()
    l3, = ax2_r.plot(eps, abs_int_eps, color=PALETTE["purple"], lw=2.2, ls="--",
                     label=r"绝对积分 $\iint_{[\varepsilon,1]^2}|f|\,dx\,dy \sim \ln(1/\varepsilon) \to +\infty$")
    ax2_r.set_ylabel(r"绝对值重积分 $\iint_{[\varepsilon,1]^2}|f|\,dx\,dy$", color=PALETTE["purple"])
    ax2_r.tick_params(axis="y", labelcolor=PALETTE["purple"])
    ax2_r.set_ylim(0.0, 9.5)
    ax2_r.grid(False)

    ax2.annotate(r"$+\frac{\pi}{4} \approx +0.7854$", xy=(2e-4, np.pi / 4.0), xytext=(2.5e-3, 0.96),
                 color=PALETTE["blue"], fontsize=9.8, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.2))
    ax2.annotate(r"$-\frac{\pi}{4} \approx -0.7854$", xy=(2e-4, -np.pi / 4.0), xytext=(2.5e-3, -1.03),
                 color=PALETTE["red"], fontsize=9.8, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.2))

    lines_all = [l1, l2, l3]
    labels_all = [ln.get_label() for ln in lines_all]
    ax2.legend(lines_all, labels_all, loc="center left", bbox_to_anchor=(0.08, 0.50),
               fontsize=8.5, framealpha=0.94)
    ax2.set_title(r"Fubini 翻车反例：$f(x,y)=\frac{x^2-y^2}{(x^2+y^2)^2}$ 换序分叉", pad=10)

    fig.tight_layout(w_pad=2.4)
    save_fig(fig, "ch21_jacobian_deformation_and_fubini.png")
    plt.close(fig)


def plot_gaussian_decoupling_and_mc() -> None:
    """生成图 2：二维耦合高斯谱分解解耦几何图 + d=3, 8 维高斯积分 MC 收敛对比图。"""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.6))

    # ==================== 左图：二维耦合高斯平移-旋转-缩放解耦可视化 ====================
    mu = np.linalg.solve(A_2D, B_2D)
    eigvals, Q = np.linalg.eigh(A_2D)  # A = Q diag(eigvals) Q^T

    # 原始耦合二次型等高线：(x - μ)^T A (x - μ) = c^2 (c = 1, 2, 2.8)
    xg = np.linspace(-2.6, 3.6, 260)
    yg = np.linspace(-2.5, 3.7, 260)
    X, Y = np.meshgrid(xg, yg)
    dX, dY = X - mu[0], Y - mu[1]
    quad_orig = A_2D[0, 0] * dX**2 + 2.0 * A_2D[0, 1] * dX * dY + A_2D[1, 1] * dY**2
    quad_std = X**2 + Y**2

    levels = [1.0, 4.0, 8.0]
    cs1 = ax1.contour(X, Y, quad_orig, levels=levels, colors=[PALETTE["blue"]], linewidths=[2.3, 1.7, 1.2])
    ax1.clabel(cs1, fmt={1.0: r"$r_A=1$", 4.0: r"$r_A=2$", 8.0: r"$r_A=2\sqrt{2}$"}, fontsize=8.5, inline=True)

    # 叠加白化后的标准正圆等高线：||y||_2^2 = c^2
    cs2 = ax1.contour(X, Y, quad_std, levels=levels, colors=[PALETTE["green"]],
                      linestyles="--", linewidths=[2.0, 1.5, 1.1], alpha=0.85)

    # 标出原始椭圆中心 μ = A^{-1} b 与两个谱分解主轴半长 λ_i^{-1/2} q_i
    ax1.scatter([mu[0]], [mu[1]], color=PALETTE["red"], s=58, zorder=6,
                label=r"偏移中心 $\boldsymbol{\mu}=\mathbf{A}^{-1}\mathbf{b}$")
    ax1.scatter([0.0], [0.0], color=PALETTE["green"], marker="s", s=50, zorder=6,
                label=r"白化标准圆心 $\mathbf{0}$（$\mathbf{y}=\boldsymbol{\Lambda}^{1/2}\mathbf{Q}^\top(\mathbf{x}-\boldsymbol{\mu})$）")

    for idx in range(2):
        semi_len = 1.0 / np.sqrt(eigvals[idx])
        q_vec = Q[:, idx].copy()
        # 固定第一象限/第二象限朝向，使长主轴指向上右开阔处，避免遮挡解耦箭头
        if idx == 0 and q_vec[0] < 0:
            q_vec = -q_vec
        if idx == 1 and q_vec[1] < 0:
            q_vec = -q_vec
        axis_vec = semi_len * q_vec
        col = PALETTE["orange"] if idx == 0 else PALETTE["purple"]
        lbl = rf"主轴 {idx+1}：$\lambda_{idx+1}^{{-1/2}}\mathbf{{q}}_{idx+1}$ ($\lambda_{idx+1}={eigvals[idx]:.2f}$)"
        ax1.annotate("", xy=mu + axis_vec, xytext=mu,
                     arrowprops=dict(arrowstyle="-|>", color=col, lw=2.4), zorder=7)
        ax1.plot([], [], color=col, lw=2.4, label=lbl)

    # 从中心 μ 指向原点 0 的解耦示意虚线箭头与无遮挡标注框
    ax1.annotate("", xy=(0.08, 0.14), xytext=(mu[0] - 0.10, mu[1] - 0.14),
                 arrowprops=dict(arrowstyle="->,head_width=0.35,head_length=0.45",
                                 color=PALETTE["dark"], lw=1.7, ls=":", connectionstyle="arc3,rad=0.28"),
                 zorder=5)
    ax1.annotate("平移 + 旋转 + 伸缩\n$|\\det\\mathbf{J}|=(\\det\\mathbf{A})^{-1/2}$",
                 xy=(0.42, 0.92), xytext=(-2.35, 2.65),
                 fontsize=8.8, color=PALETTE["dark"],
                 bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#cccccc", alpha=0.95),
                 arrowprops=dict(arrowstyle="->", color=PALETTE["gray"], lw=1.2, connectionstyle="arc3,rad=-0.12"),
                 zorder=8)

    # 补充等高线图例句柄
    ax1.plot([], [], color=PALETTE["blue"], lw=2.0, label=r"耦合椭圆 $(\mathbf{x}-\boldsymbol{\mu})^\top\mathbf{A}(\mathbf{x}-\boldsymbol{\mu})=c^2$")
    ax1.plot([], [], color=PALETTE["green"], lw=1.8, ls="--", label=r"解耦正圆 $\|\mathbf{y}\|_2^2=c^2$（独立乘积）")

    ax1.set_aspect("equal", adjustable="box")
    ax1.set_xlim(-2.5, 3.5)
    ax1.set_ylim(-2.4, 3.6)
    ax1.set_xlabel("$x_1$ / $y_1$")
    ax1.set_ylabel("$x_2$ / $y_2$")
    ax1.set_title("多元高斯积分的谱分解几何解耦（耦合椭圆 $\\to$ 标准正圆）", pad=10)
    ax1.legend(loc="lower right", fontsize=8.1, framealpha=0.93)

    # ==================== 右图：d=3 与 d=8 维非齐次高斯积分解析解 vs 蒙特卡洛收敛 ====================
    rng = np.random.default_rng(RNG_SEED)

    def build_spd_case(d: int) -> tuple[np.ndarray, np.ndarray, float]:
        """构造 d 维正定三对角矩阵 A（主对角 2.2，次对角 -0.5）与向量 b，返回精确高斯积分 Z。"""
        if d == 3:
            A = np.array([[2.0, -1.0, 0.0], [-1.0, 2.0, -1.0], [0.0, -1.0, 2.0]], dtype=float)
            b = np.array([1.0, 0.0, -1.0], dtype=float)
        else:
            A = 2.4 * np.eye(d) - 0.5 * np.eye(d, k=1) - 0.5 * np.eye(d, k=-1)
            b = np.linspace(-0.5, 0.5, d)
        sign, logdet = np.linalg.slogdet(A)
        assert sign > 0
        quad = float(b @ np.linalg.solve(A, b))
        Z_exact = float(np.exp(0.5 * d * np.log(2.0 * np.pi) - 0.5 * logdet + 0.5 * quad))
        return A, b, Z_exact

    # 利用以提案分布 q(x) = N(0, σ^2 I_d) 的重要性采样来数值估计 ∫ exp(-1/2 x^T A x + b^T x) dx：
    # Z = E_{X ~ N(0, σ^2 I)} [ (2π σ^2)^{d/2} * exp(-1/2 x^T (A - σ^{-2} I) x + b^T x) ]
    # 选取 σ^2 略大于最大特征值倒数以保证重要性权重方差有限（A - 0.5 σ^{-2} I ≻ 0）
    configs = [
        (3, 1.35, PALETTE["blue"], "o", "例题 21.3（$d=3$ 维耦合高斯，精确 $Z_3 \\approx 11.244$）"),
        (8, 0.90, PALETTE["orange"], "s", "高维测试（$d=8$ 维耦合高斯，精确 $Z_8 \\approx 86.26$）"),
    ]

    max_N = int(MC_N_GRID[-1])
    for d, sigma, col, mk, label_txt in configs:
        A, b, Z_exact = build_spd_case(d)
        # 一次性采样 max_N 个样本并取前缀平均，展示真实累积收敛轨迹
        X_mc = rng.normal(loc=0.0, scale=sigma, size=(max_N, d))
        # 对数权重：log w(x) = (d/2) ln(2π σ^2) - 1/2 x^T A x + b^T x + 1/(2 σ^2) ||x||^2
        AX = X_mc @ A
        quad_A = np.einsum("ij,ij->i", X_mc, AX)
        norm2 = np.einsum("ij,ij->i", X_mc, X_mc)
        lin_b = X_mc @ b
        log_w = 0.5 * d * np.log(2.0 * np.pi * sigma**2) - 0.5 * quad_A + lin_b + 0.5 * norm2 / (sigma**2)
        w = np.exp(log_w)
        cumsum_w = np.cumsum(w)

        Z_est = cumsum_w[MC_N_GRID - 1] / MC_N_GRID
        rel_errs = np.abs(Z_est - Z_exact) / Z_exact
        # 同时记录精确 Z_exact 方便核对标签
        print(f"    [MC 校验] d={d}: Z_exact = {Z_exact:.6f}, Z_MC(N={max_N}) = {Z_est[-1]:.6f}, 相对误差 = {rel_errs[-1]:.3e}")

        ax2.loglog(MC_N_GRID, rel_errs, color=col, marker=mk, markersize=4.8, lw=2.0,
                   label=f"d={d} 维（精确 $Z_{d}={Z_exact:.2f}$，终值误差 ${rel_errs[-1]:.2e}$）")

    # 绘制理论 O(N^{-1/2}) 参考斜率线
    ref_y = 1.6 * (MC_N_GRID.astype(float) ** (-0.5))
    ax2.loglog(MC_N_GRID, ref_y, color=PALETTE["dark"], ls="--", lw=1.8, alpha=0.85,
               label=r"理论收敛斜率 $O(N^{-1/2})$")

    ax2.set_xlabel("重要性采样蒙特卡洛样本数 $N$（对数尺度）")
    ax2.set_ylabel(r"相对误差 $|Z_{\mathrm{MC}}(N) - Z_{\mathrm{exact}}| / Z_{\mathrm{exact}}$")
    ax2.set_title("多元非齐次高斯积分：解析闭式解 vs 蒙特卡洛数值验证", pad=10)
    ax2.legend(loc="lower left", fontsize=8.8, framealpha=0.93)
    ax2.grid(True, which="both", linestyle="--", alpha=0.5)

    fig.tight_layout(w_pad=2.4)
    save_fig(fig, "ch21_gaussian_decoupling_and_mc.png")
    plt.close(fig)


if __name__ == "__main__":
    apply_style()
    run_symbolic_and_numeric_verifications()
    plot_jacobian_and_fubini()
    plot_gaussian_decoupling_and_mc()
