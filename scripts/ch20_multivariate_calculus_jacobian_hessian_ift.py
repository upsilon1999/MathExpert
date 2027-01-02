"""
第 20 章配套脚本：偏导/方向导数与 Fréchet 全微分反例、梯度正交等高线与鞍点海森谱分析、
Schwarz 混合偏导对称（含 Peano 反例）、多元链式法则以及隐函数定理的 SymPy 符号校验与高清可视化。

生成图像：
1. assets/ch20_gradient_contours_and_saddle.png
   - 左图：例题 20.1 函数 f(x, y) = x^3 - 3xy + y^3 的 3D 曲面，清晰呈现原点严格鞍点 (0, 0, 0)
           （沿主轴 (1,-1)/√2 上升、沿 (1,1)/√2 下降）与严格局部极小谷底 (1, 1, -1)；
   - 右图：同一函数的 2D 等高线与梯度向量场，直观展示梯度处处严格垂直于等高线并指向最快上升方向，
           同时标出海森矩阵在鞍点与极小点处的特征主轴。
2. assets/ch20_nondiff_counterexample_and_ift.png
   - 左图：经典反例 f(x, y) = x^2 y / (x^2 + y^2)（原点补 0）的 3D 褶皱曲面——连续且所有方向导数
           皆存在（沿坐标轴全为 0，故唯一候选切平面为 z = 0），但沿 y = x 射线以斜率 1/2 刺穿
           候选切平面，直观粉碎“偏导/方向导数存在 ⇒ 可微”的迷思；
   - 右图：隐函数定理在单位圆 F(x, y) = x^2 + y^2 - 1 = 0 上的几何对比——正则点 (3/5, 4/5) 处
           F_y ≠ 0，盒邻域内唯一存在光滑隐函数 y = g(x) 及精确切线斜率 -F_x/F_y = -3/4；
           奇异点 (1, 0) 处 F_y = 0，任何盒邻域内均出现上下双分支折返，单值函数 y(x) 不存在！

终端输出：
- 使用 SymPy 与 NumPy 全量校验：
  1. 例题 20.1：f(x, y) = x^3 - 3xy + y^3 的驻点、海森矩阵、特征值及二阶泰勒展开局部验证；
  2. 例题 20.2：非可微反例 f(x,y)=x^2y/(x^2+y^2) 的方向导数非线性检验 + Peano 混合偏导反例
     g_xy(0,0) = -1 ≠ +1 = g_yx(0,0) 的 SymPy 精确极限验证；
  3. 例题 20.3：二元隐函数方程组 F(x,y,u,v) = 0 在 (1,1,1,1) 处的分块雅可比与隐导数矩阵 J_g
     符号解 + 牛顿迭代数值差分验证；
  4. 多元链式法则 J_{f∘g}(x0) == J_f(g(x0)) J_g(x0) 数值与符号精确核验。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import sympy as sp

# 确保能正确导入同目录下的 plot_style.py
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_style import apply_style, save_fig, PALETTE

# ==================== 可调参数区（欢迎修改后重新运行探索） ====================
# 图 1：例题 20.1 绘图范围
SURF_LIM = (-1.15, 2.05)
GRID_N = 90

# 图 2 左图：非可微反例 f(x,y)=x^2y/(x^2+y^2) 的极坐标采样密度
NONDIFF_NR = 45
NONDIFF_NT = 140
# ==============================================================================


def run_symbolic_and_numeric_verifications() -> None:
    """运行第 20 章全部例题、经典反例、链式法则与隐函数定理的 SymPy / NumPy 精确验证。"""
    print("=" * 86)
    print("第 20 章核心数学命题：SymPy 精确符号与 NumPy 数值验证")
    print("=" * 86)

    x, y, u, v, h = sp.symbols("x y u v h", real=True)

    # 1. 例题 20.1：f(x, y) = x^3 - 3xy + y^3 的梯度、驻点、海森矩阵与特征值
    f1 = x**3 - 3 * x * y + y**3
    grad1 = sp.Matrix([sp.diff(f1, x), sp.diff(f1, y)])
    hess1 = sp.hessian(f1, (x, y))
    crit_pts = [pt for pt in sp.solve([grad1[0], grad1[1]], (x, y)) if pt[0].is_real and pt[1].is_real]
    print("[1] 例题 20.1：f(x, y) = x^3 - 3xy + y^3 实驻点与海森谱全剖析:")
    for pt in crit_pts:
        H_pt = hess1.subs({x: pt[0], y: pt[1]})
        eigs = sorted([float(k) for k, m in H_pt.eigenvals().items() for _ in range(m)])
        kind = "严格局部极小 (正定)" if min(eigs) > 0 else ("严格局部极大 (负定)" if max(eigs) < 0 else "严格鞍点 (不定)")
        print(f"    驻点 {pt}: f = {f1.subs({x: pt[0], y: pt[1]})}, H = {H_pt.tolist()}, 特征值 = {eigs} -> {kind}")

    # 2. 例题 20.2：Peano 混合偏导不相等反例 g(x, y) = xy(x^2 - y^2) / (x^2 + y^2)
    g_peano = x * y * (x**2 - y**2) / (x**2 + y**2)
    # 先对非零点求偏导，再沿坐标轴计算原点二阶混合偏导精确极限！
    gx_on_y = sp.simplify(sp.diff(g_peano, x).subs(x, 0))   # = -y (y != 0)
    gy_on_x = sp.simplify(sp.diff(g_peano, y).subs(y, 0))   # = +x (x != 0)
    g_xy_0 = sp.limit((gx_on_y - 0) / y, y, 0)              # ∂/∂y (∂g/∂x)|_{(0,0)} = -1
    g_yx_0 = sp.limit((gy_on_x - 0) / x, x, 0)              # ∂/∂x (∂g/∂y)|_{(0,0)} = +1
    # 同时检验非可微反例 f_nd = x^2 y / (x^2 + y^2) 沿方向 (1, 1)/√2 的 Fréchet 商极限
    f_nd = x**2 * y / (x**2 + y**2)
    frechet_quot = sp.limit(f_nd.subs({x: h, y: h}) / sp.sqrt(2 * h**2), h, 0, dir="+")
    print("\n[2] 例题 20.2：两大经典反例 SymPy 精确极限校验:")
    print(f"    非可微反例 f(x,y)=x^2y/(x^2+y^2): 沿 y=x 方向 Fréchet 商极限 = {frechet_quot} ≠ 0（故原点不可微！）")
    print(f"    Peano 反例 g(x,y)=xy(x^2-y^2)/(x^2+y^2): g_x(0,y) = {gx_on_y}, g_y(x,0) = {gy_on_x}")
    print(f"    原点混合偏导：g_xy(0,0) = {g_xy_0} ≠ g_yx(0,0) = {g_yx_0}（不相等！）")

    # 3. 例题 20.3：二元隐函数方程组 F(x, y, u, v) = [xu + yv - 2, x^2 + u^2 - v^2 - 1]^T = 0
    F_sys = sp.Matrix([x * u + y * v - 2, x**2 + u**2 - v**2 - 1])
    pt0 = {x: 1, y: 1, u: 1, v: 1}
    Fx0 = F_sys.jacobian([x, y]).subs(pt0)
    Fu0 = F_sys.jacobian([u, v]).subs(pt0)
    Jg_sym = -Fu0.inv() * Fx0
    # 独立数值校验：给 (x, y) 施加 1e-6 微扰，用二维牛顿迭代精确解出 (u, v) 并算中心差分！
    def solve_uv(xv: float, yv: float) -> np.ndarray:
        uv = np.array([1.0, 1.0], dtype=float)
        for _ in range(12):
            F_val = np.array([xv * uv[0] + yv * uv[1] - 2.0, xv**2 + uv[0]**2 - uv[1]**2 - 1.0])
            J_val = np.array([[xv, yv], [2.0 * uv[0], -2.0 * uv[1]]])
            uv -= np.linalg.solve(J_val, F_val)
        return uv

    eps = 1e-6
    Jg_num = np.column_stack([
        (solve_uv(1.0 + eps, 1.0) - solve_uv(1.0 - eps, 1.0)) / (2.0 * eps),
        (solve_uv(1.0, 1.0 + eps) - solve_uv(1.0, 1.0 - eps)) / (2.0 * eps),
    ])
    err_ift = np.max(np.abs(Jg_num - np.array(Jg_sym.tolist(), dtype=float)))
    print("\n[3] 例题 20.3：隐函数定理方程组 F(x, y, u, v) = 0 在 (1, 1, 1, 1) 校验:")
    print(f"    det(∂F/∂(u,v)) = {Fu0.det()} ≠ 0 -> 局部唯一 C^1 隐函数存在！")
    print(f"    解析隐导数矩阵 J_g(1,1) = {Jg_sym.tolist()}")
    print(f"    牛顿求解 + 中心差分最大误差 = {err_ift:.2e}（精准吻合！）")

    # 4. 多元链式法则精确符号核验：g: R^2 -> R^3, f: R^3 -> R^2
    z1, z2, z3 = sp.symbols("z1 z2 z3", real=True)
    g_map = sp.Matrix([x * y, x**2 - y, sp.exp(x + y)])
    f_map = sp.Matrix([z1**2 + z2 * z3, sp.sin(z1) + z3**2])
    h_comp = f_map.subs({z1: g_map[0], z2: g_map[1], z3: g_map[2]})
    Jh_direct = h_comp.jacobian([x, y])
    Jh_chain = f_map.jacobian([z1, z2, z3]).subs({z1: g_map[0], z2: g_map[1], z3: g_map[2]}) * g_map.jacobian([x, y])
    chain_ok = sp.simplify(Jh_direct - Jh_chain) == sp.zeros(2, 2)
    print(f"\n[4] 多元链式法则 J_(f∘g)(x) == J_f(g(x)) J_g(x) 符号精确校验: {chain_ok}")
    print("=" * 86)


def plot_gradient_contours_and_saddle() -> None:
    """绘制图 1：左图 f(x,y)=x^3-3xy+y^3 的 3D 曲面（鞍点+谷底）+ 右图 2D 等高线与梯度场。"""
    apply_style()
    fig = plt.figure(figsize=(15.4, 6.5))
    ax1 = fig.add_subplot(1, 2, 1, projection="3d")
    ax2 = fig.add_subplot(1, 2, 2)

    # ---------- 左图：3D 曲面 + 鞍点与极小点 + 过鞍点主特征脊线 ----------
    xs3 = np.linspace(-0.75, 1.68, 85)
    ys3 = np.linspace(-0.75, 1.68, 85)
    X3, Y3 = np.meshgrid(xs3, ys3)
    Z3 = X3**3 - 3.0 * X3 * Y3 + Y3**3
    Z3_mask = np.where((Z3 >= -1.6) & (Z3 <= 3.4), Z3, np.nan)

    ax1.plot_surface(X3, Y3, Z3_mask, cmap="coolwarm", alpha=0.76, rstride=2, cstride=2,
                     edgecolor="#475569", linewidth=0.18, antialiased=True, vmin=-1.3, vmax=3.0)

    # 画出过原点鞍点 (0, 0) 的两条海森主特征切面曲线：
    # 沿 q_+ = (1, -1)/√2（λ=+3 向上弯！）：x = t, y = -t -> f = 3t^2
    t_up = np.linspace(-0.72, 0.72, 100)
    ax1.plot(t_up, -t_up, 3.0 * t_up**2 + 0.03, color=PALETTE["red"], linewidth=3.0,
             label=r"鞍点上升主轴 $\mathbf{q}_+ \propto (1,-1)^\top$ ($\lambda_1=+3$)", zorder=10)
    # 沿 q_- = (1, 1)/√2（λ=-3 向下弯！）：x = t, y = t -> f = 2t^3 - 3t^2
    t_dn = np.linspace(-0.35, 1.32, 120)
    ax1.plot(t_dn, t_dn, 2.0 * t_dn**3 - 3.0 * t_dn**2 + 0.03, color=PALETTE["blue"], linewidth=3.0,
             label=r"鞍点下降主轴 $\mathbf{q}_- \propto (1,1)^\top$ ($\lambda_2=-3$)", zorder=10)

    # 标注鞍点 (0,0,0) 与严格局部极小 (1,1,-1)，使用竖直引线+高空标签绝不被曲面遮挡！
    ax1.scatter([0.0], [0.0], [0.04], color="#dc2626", s=88, edgecolors="white", linewidth=1.2, zorder=15)
    ax1.scatter([1.0], [1.0], [-0.96], color="#15803d", s=92, edgecolors="white", linewidth=1.2, zorder=15)
    ax1.plot([0.0, 0.0], [0.0, 0.0], [0.04, 2.35], color="#dc2626", linestyle=":", linewidth=1.6, zorder=14)
    ax1.plot([1.0, 1.0], [1.0, 1.0], [-0.96, 1.55], color="#15803d", linestyle=":", linewidth=1.6, zorder=14)
    ax1.text(0.0, 0.0, 2.48, "严格鞍点 $(0,0,0)$\n（海森不定 $\\lambda=\\pm 3$）", color="#b91c1c", fontsize=8.2,
             fontweight="bold", ha="center", va="bottom",
             bbox=dict(boxstyle="round,pad=0.20", facecolor="#fef2f2", edgecolor="#dc2626", alpha=0.95), zorder=20)
    ax1.text(1.05, 1.05, 1.68, "严格局部极小 $(1,1,-1)$\n（海森正定 $\\lambda=3,9$）", color="#15803d", fontsize=8.2,
             fontweight="bold", ha="center", va="bottom",
             bbox=dict(boxstyle="round,pad=0.20", facecolor="#f0fdf4", edgecolor="#16a34a", alpha=0.95), zorder=20)

    ax1.set_xlim(-0.80, 1.72); ax1.set_ylim(-0.80, 1.72); ax1.set_zlim(-1.5, 3.6)
    ax1.set_xlabel("$x$", fontsize=10, labelpad=6)
    ax1.set_ylabel("$y$", fontsize=10, labelpad=6)
    ax1.set_zlabel("$f(x, y)$", fontsize=10, labelpad=6)
    ax1.view_init(elev=28, azim=-36)
    ax1.legend(loc="upper left", fontsize=7.6, framealpha=0.95)
    ax1.set_title(r"3D 地形全景：$f(x,y)=x^3-3xy+y^3$ 的鞍点与极小谷底", fontsize=10.5, fontweight="bold", pad=6)

    # ---------- 右图：2D 等高线 + 归一化梯度向量场 + 驻点特征主轴 ----------
    xs = np.linspace(SURF_LIM[0], SURF_LIM[1], GRID_N)
    ys = np.linspace(SURF_LIM[0], SURF_LIM[1], GRID_N)
    X, Y = np.meshgrid(xs, ys)
    Z = X**3 - 3.0 * X * Y + Y**3
    levels = np.array([-0.92, -0.75, -0.5, -0.25, -0.08, 0.0, 0.15, 0.4, 0.8, 1.4, 2.2, 3.3])
    cf = ax2.contourf(X, Y, Z, levels=levels, cmap="coolwarm", alpha=0.38, extend="both")
    cs = ax2.contour(X, Y, Z, levels=levels, colors="#334155", linewidths=1.05, alpha=0.82)
    ax2.clabel(cs, levels=[-0.75, -0.25, 0.0, 0.4, 1.4], inline=True, fontsize=7.8, fmt="%.2g")
    # 加粗零等高线 f = 0（在原点十字交叉的经典鞍点分水岭！）
    ax2.contour(X, Y, Z, levels=[0.0], colors=["#0f172a"], linewidths=2.0, linestyles="--")

    # 绘制稀疏而清爽的梯度向量场箭头（长度做温和压缩以便处处看清与等高线垂直！）
    xq = np.linspace(-0.95, 1.85, 13)
    yq = np.linspace(-0.95, 1.85, 13)
    XQ, YQ = np.meshgrid(xq, yq)
    GX = 3.0 * XQ**2 - 3.0 * YQ
    GY = 3.0 * YQ**2 - 3.0 * XQ
    G_norm = np.hypot(GX, GY)
    # 屏蔽驻点极近处的零箭头，并对大梯度做平滑对数缩放
    mask = G_norm > 0.25
    scale_len = np.where(mask, np.log1p(G_norm) / (G_norm + 1e-12), 0.0)
    ax2.quiver(XQ[mask], YQ[mask], GX[mask] * scale_len[mask], GY[mask] * scale_len[mask],
               color="#1d4ed8", alpha=0.72, scale=22.0, width=0.0042, headwidth=3.6, zorder=4,
               label=r"梯度向量场 $\nabla f(x,y)$（处处垂直等高线！）")

    # 标注鞍点 (0, 0) 的正交海森主轴与谷底 (1, 1)
    q_up = np.array([1.0, -1.0]) / np.sqrt(2.0) * 0.42
    q_dn = np.array([1.0,  1.0]) / np.sqrt(2.0) * 0.42
    ax2.annotate("", xy=q_up, xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=2.4), zorder=8)
    ax2.annotate("", xy=-q_up, xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=2.4), zorder=8)
    ax2.annotate("", xy=q_dn, xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=2.4), zorder=8)
    ax2.annotate("", xy=-q_dn, xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue"], lw=2.4), zorder=8)

    ax2.scatter([0.0], [0.0], color="#dc2626", s=82, edgecolors="white", linewidth=1.2, zorder=9, label="严格鞍点 $(0,0)$（等高线交叉）")
    ax2.scatter([1.0], [1.0], color="#15803d", s=88, edgecolors="white", linewidth=1.2, zorder=9, label="严格局部极小 $(1,1)$（椭圆闭合圈）")

    ax2.text(0.03, 0.03,
             "几何铁律：\n"
             r"1. 梯度 $\nabla f$ 处处垂直等高线且指向最快上升方向；" + "\n"
             r"2. 鞍点处等高线呈交叉分水岭，红轴上升($\lambda=+3$)、蓝轴下降($\lambda=-3$)；" + "\n"
             r"3. 局部极小处 $\mathbf{H}_f \succ \mathbf{O}$，等高线收缩为同心椭圆，梯度全向外辐射！",
             transform=ax2.transAxes, ha="left", va="bottom", fontsize=7.6, color=PALETTE["dark"], linespacing=1.38,
             bbox=dict(boxstyle="round,pad=0.22", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.95), zorder=10)

    ax2.set_xlim(SURF_LIM); ax2.set_ylim(SURF_LIM); ax2.set_aspect("equal")
    ax2.set_xlabel("$x$", fontsize=10.3); ax2.set_ylabel("$y$", fontsize=10.3)
    ax2.legend(loc="upper left", fontsize=7.5, framealpha=0.95)
    ax2.set_title(r"2D 等高线、梯度向量场与驻点海森特征主轴", fontsize=10.5, fontweight="bold", pad=8)

    fig.suptitle(r"第 20 章核心直觉（一）：梯度正交于等高线与海森矩阵刻画驻点局部地形",
                 fontsize=13.4, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch20_gradient_contours_and_saddle.png")
    plt.close(fig)


def plot_nondiff_and_ift() -> None:
    """绘制图 2：左图偏导/方向导数全存在却不可微 3D 反例 + 右图隐函数定理在单位圆上的正反对比。"""
    apply_style()
    fig = plt.figure(figsize=(15.4, 6.4))
    ax1 = fig.add_subplot(1, 2, 1, projection="3d")
    ax2 = fig.add_subplot(1, 2, 2)

    # ---------- 左图：f(x, y) = x^2 y / (x^2 + y^2) 的 3D 褶皱曲面（用极坐标网格零奇点精确绘出！） ----------
    r_vals = np.linspace(0.0, 1.15, NONDIFF_NR)
    th_vals = np.linspace(0.0, 2.0 * np.pi, NONDIFF_NT)
    R, TH = np.meshgrid(r_vals, th_vals)
    X_nd = R * np.cos(TH)
    Y_nd = R * np.sin(TH)
    # 极坐标下 f(r cos θ, r sin θ) = r cos^2(θ) sin(θ)！在 r = 0 处平滑连续等于 0！
    Z_nd = R * (np.cos(TH) ** 2) * np.sin(TH)

    ax1.plot_surface(X_nd, Y_nd, Z_nd, cmap="viridis", alpha=0.80, rstride=3, cstride=2,
                     edgecolor="#334155", linewidth=0.18, antialiased=True)

    # 绘制唯一候选切平面 z = 0（淡灰半透明）
    xp, yp = np.meshgrid([-1.05, 1.05], [-1.05, 1.05])
    ax1.plot_surface(xp, yp, np.zeros_like(xp), color="#cbd5e1", alpha=0.28, edgecolor="#64748b", linewidth=0.8)

    # 强调坐标轴（f 恒为 0 -> 偏导全为 0）与斜射线 y = x（f = x/2 刺穿候选切平面！）
    t_ax = np.linspace(-1.05, 1.05, 60)
    ax1.plot(t_ax, np.zeros_like(t_ax), np.zeros_like(t_ax), color="#0f172a", linewidth=2.4,
             label=r"坐标轴 $x,y$：$f\equiv 0 \Rightarrow f_x(0,0)=f_y(0,0)=0$", zorder=9)
    ax1.plot(np.zeros_like(t_ax), t_ax, np.zeros_like(t_ax), color="#0f172a", linewidth=2.4, zorder=9)

    t_diag = np.linspace(-0.82, 0.82, 60)
    ax1.plot(t_diag, t_diag, 0.5 * t_diag, color=PALETTE["red"], linewidth=3.2,
             label=r"沿 $y=x$ 直线：$f(t,t)=\frac{1}{2}t$ 刺穿平面 $z=0$！", zorder=11)
    ax1.scatter([0.0], [0.0], [0.0], color=PALETTE["red"], s=75, edgecolors="white", linewidth=1.1, zorder=12)

    ax1.text(0.65, 0.72, 0.58, "虽处处方向导数存在，\n但曲面在原点捏成褶皱，\n绝无统一切平面！",
             color="#b91c1c", fontsize=8.0, fontweight="bold", ha="center",
             bbox=dict(boxstyle="round,pad=0.20", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.94))

    ax1.set_xlim(-1.15, 1.15); ax1.set_ylim(-1.15, 1.15); ax1.set_zlim(-0.55, 0.65)
    ax1.set_xticks([-1.0, -0.5, 0.0, 0.5, 1.0]); ax1.set_yticks([-1.0, -0.5, 0.0, 0.5, 1.0])
    ax1.set_xlabel("$x$", fontsize=10, labelpad=5)
    ax1.set_ylabel("$y$", fontsize=10, labelpad=5)
    ax1.set_zlabel("$f(x, y)$", fontsize=10, labelpad=5)
    ax1.view_init(elev=27, azim=-58)
    ax1.legend(loc="upper left", fontsize=7.5, framealpha=0.94)
    ax1.set_title(r"经典反例 $f(x,y)=\frac{x^2 y}{x^2+y^2}$：方向导数全存在却不可微", fontsize=10.3, fontweight="bold", pad=6)

    # ---------- 右图：隐函数定理在单位圆 F(x, y) = x^2 + y^2 - 1 = 0 上的几何对比 ----------
    ang = np.linspace(0.0, 2.0 * np.pi, 400)
    ax2.axhline(0, color="#cbd5e1", linewidth=1.0, zorder=1)
    ax2.axvline(0, color="#cbd5e1", linewidth=1.0, zorder=1)
    ax2.plot(np.cos(ang), np.sin(ang), color="#64748b", linewidth=2.0, linestyle="--",
             label=r"隐式方程水平集 $F(x,y)=x^2+y^2-1=0$", zorder=2)

    # 1) 正则点 P = (0.6, 0.8)：F_y = 1.6 ≠ 0 -> 盒邻域内唯一单值光滑函数 y = √(1 - x^2)
    px, py = 0.6, 0.8
    vx_l, vx_r = 0.30, 0.86
    wy_b, wy_t = 0.48, 1.04
    ax2.add_patch(Rectangle((vx_l, wy_b), vx_r - vx_l, wy_t - wy_b,
                            facecolor="#dcfce7", edgecolor=PALETTE["green"], linewidth=1.8, alpha=0.55, zorder=3))
    x_loc = np.linspace(vx_l, vx_r, 120)
    ax2.plot(x_loc, np.sqrt(1.0 - x_loc**2), color=PALETTE["green"], linewidth=3.2, zorder=5,
             label=r"正则点邻域内唯一隐函数 $y = g(x) = \sqrt{1-x^2}$")
    # 正则点精确切线（斜率 -F_x / F_y = -0.6 / 0.8 = -3/4）
    t_tan = np.linspace(0.18, 1.02, 40)
    ax2.plot(t_tan, py - 0.75 * (t_tan - px), color=PALETTE["blue"], linewidth=2.0, linestyle="-.", zorder=6,
             label=r"隐导数切线 $g'(x_0) = -F_x/F_y = -3/4$")
    ax2.scatter([px], [py], color="#15803d", s=85, edgecolors="white", linewidth=1.2, zorder=8)

    # 2) 奇异点 Q = (1.0, 0.0)：F_y = 0 -> 任何小盒内均含上下双分支，单值隐函数 y(x) 失败！
    qx, qy = 1.0, 0.0
    ax2.add_patch(Rectangle((0.80, -0.52), 0.34, 1.04,
                            facecolor="#fee2e2", edgecolor=PALETTE["red"], linewidth=1.8, linestyle="--", alpha=0.55, zorder=3))
    ang_sing = np.linspace(-0.50, 0.50, 120)
    ax2.plot(np.cos(ang_sing), np.sin(ang_sing), color=PALETTE["red"], linewidth=3.2, zorder=5,
             label=r"奇异点邻域双分支折返（$y=\pm\sqrt{1-x^2}$ 不单值！）")
    ax2.plot([1.0, 1.0], [-0.58, 0.58], color="#991b1b", linewidth=1.9, linestyle=":", zorder=6)
    ax2.scatter([qx], [qy], color=PALETTE["red"], s=85, edgecolors="white", linewidth=1.2, zorder=8)

    # 精细标注（错开绝零遮挡：绿框稳落圆心空白区，红框落底部空白区，图例在圆顶上方！）
    ax2.annotate("正则点 $(0.6, 0.8)$：$F_y = 1.6 \\neq 0$\n存在唯一 $C^1$ 隐函数 $y=g(x)$",
                 xy=(0.55, 0.81), xytext=(-0.84, 0.18), fontsize=8.0, fontweight="bold", color="#15803d",
                 bbox=dict(boxstyle="round,pad=0.22", facecolor="#f0fdf4", edgecolor=PALETTE["green"], alpha=0.96),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["green"], lw=1.6, connectionstyle="arc3,rad=-0.12"))
    ax2.annotate("奇异点 $(1, 0)$：$F_y = 0$！\n垂直切线导致上下折返，\n$y$ 无法表为 $x$ 的单值函数！\n（但 $F_x=2\\neq 0$，可解 $x=\\sqrt{1-y^2}$）",
                 xy=(1.0, -0.15), xytext=(-0.98, -1.24), fontsize=7.9, fontweight="bold", color="#b91c1c",
                 bbox=dict(boxstyle="round,pad=0.22", facecolor="#fef2f2", edgecolor=PALETTE["red"], alpha=0.96),
                 arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.6, connectionstyle="arc3,rad=0.14"))

    ax2.set_xlim(-1.32, 1.36); ax2.set_ylim(-1.42, 1.72); ax2.set_aspect("equal")
    ax2.set_xlabel("$x$", fontsize=10.3); ax2.set_ylabel("$y$", fontsize=10.3)
    ax2.legend(loc="upper left", fontsize=7.3, framealpha=0.96)
    ax2.set_title(r"隐函数定理几何本质：正则点 ($F_y \neq 0$) vs 奇异点 ($F_y = 0$)",
                  fontsize=10.3, fontweight="bold", pad=8)

    fig.suptitle(r"第 20 章核心直觉（二）：多维可微的严格门槛（非可微反例）与隐函数定理几何图解",
                 fontsize=13.4, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    save_fig(fig, "ch20_nondiff_counterexample_and_ift.png")
    plt.close(fig)


if __name__ == "__main__":
    run_symbolic_and_numeric_verifications()
    plot_gradient_contours_and_saddle()
    plot_nondiff_and_ift()
