"""
Ch 39: 离散时间马尔可夫链与遍历理论 — Python 可视化与数值/符号验证脚本

验证与可视化内容：
1. SymPy 精确符号校验：
   - 例题 39.1：4 状态反射生灭链的细致平衡平稳分布与相似对称阵 S 实特征值
   - 例题 39.2：4 状态双团瓶颈链 P(eps) 的 4 个精确解析特征值 (1, 1-2*eps, 2*eps, 0)
   - 例题 39.3：3 状态线性 Bellman 方程精确唯一解 (I - gamma*P)^{-1} r
   - 练习 3：吸收马尔可夫链基本矩阵 N = (I - Q)^{-1}（掷硬币首次出现 HT 期望步数 = 4）
2. 高清配图 1 (ch39_markov_convergence_and_ergodicity.png)：
   - (a) 例题 39.1 生灭链分布向量 mu^{(n)} 从 e_0 出发指数收敛到解析平稳分布 pi
   - (b) 遍历定理实战（时间平均 = 空间平均）与 2 状态周期翻转链对比
   - (c) 例题 39.2 双团瓶颈链不同桥宽 eps 下的全变差距离衰减与谱隙斜率 (1-2*eps)^n
   - (d) 可逆链（全实谱 [-1,1]）vs 非可逆环流链（复共轭特征值）复平面谱图对比
3. 高清配图 2 (ch39_spectral_gap_and_bellman_contraction.png)：
   - (a) 双团瓶颈链混合时间 t_mix(0.05) 随桥宽 eps 的反比爆炸与谱隙双边夹逼带
   - (b) Pólya 醉汉定理实证：1D/2D 常返 vs 3D 瞬过的返回概率 P^{(2n)}_{00} 双对数衰减
   - (c) 非线性最优 Bellman 算子 T^* 的 Picard 迭代误差、先验界与后验界对数衰减
   - (d) L_infty 严格压缩（方框收缩）vs L_2 范数非压缩（单位圆越界膨胀）几何对比
"""

from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import apply_style, save_fig, PALETTE

# ==================== 顶层可调超参数 ====================
SEED = 20270102
BD_P = 0.60                 # 例题 39.1 生灭链右跳概率 p (左跳 q = 1 - p = 0.40)
N_ERGODIC_STEPS = 40000     # 遍历定理单轨道模拟长度
BELLMAN_GAMMA = 0.80        # 例题 39.3 折扣因子 gamma in [0, 1)
N_BELLMAN_ITERS = 35        # Bellman Picard 迭代步数
# ========================================================


def build_birth_death_matrix(p: float) -> tuple[np.ndarray, np.ndarray]:
    """构造例题 39.1 的 4 状态反射生灭链转移矩阵 P 与解析平稳分布 pi。"""
    q = 1.0 - p
    P = np.array([
        [q,   p,   0.0, 0.0],
        [q,   0.0, p,   0.0],
        [0.0, q,   0.0, p  ],
        [0.0, 0.0, q,   p  ],
    ], dtype=float)
    r = p / q
    pi = np.array([1.0, r, r**2, r**3], dtype=float)
    pi /= pi.sum()
    return P, pi


def build_bottleneck_matrix(eps: float) -> np.ndarray:
    """构造例题 39.2 的 4 状态双团瓶颈可逆链转移矩阵 P(eps) (0 < eps < 0.5)。"""
    h = 0.5 - eps
    return np.array([
        [0.5, h,   eps, 0.0],
        [h,   0.5, 0.0, eps],
        [eps, 0.0, 0.5, h  ],
        [0.0, eps, h,   0.5],
    ], dtype=float)


def verify_symbolic_and_numeric() -> None:
    """使用 SymPy 精确校验本章核心例题与练习公式。"""
    print("=" * 74)
    print("Ch 39 符号推导与数值核验")
    print("=" * 74)

    # 1. 例题 39.1: 4 状态反射生灭链 (p = 3/5, q = 2/5) 细致平衡与对称化
    p_sym = sp.Rational(3, 5)
    q_sym = 1 - p_sym
    P_bd = sp.Matrix([
        [q_sym, p_sym, 0,     0    ],
        [q_sym, 0,     p_sym, 0    ],
        [0,     q_sym, 0,     p_sym],
        [0,     0,     q_sym, p_sym],
    ])
    ratio = p_sym / q_sym
    pi_bd = sp.Matrix([1, ratio, ratio**2, ratio**3])
    pi_bd = pi_bd / sum(pi_bd)
    assert (pi_bd.T * P_bd == pi_bd.T)
    D_bd = sp.diag(*list(pi_bd))
    # 检验细致平衡 D_pi * P == P^T * D_pi
    assert D_bd * P_bd == P_bd.T * D_bd
    print(f"[SymPy 例题 39.1] 反射生灭链平稳分布 pi = {list(pi_bd)} (sum={sum(pi_bd)}, 细致平衡成立!)")

    # 2. 例题 39.2: 双团瓶颈链 P(eps) 精确 4 个特征值
    eps = sp.Symbol("eps", positive=True)
    h = sp.Rational(1, 2) - eps
    P_bn = sp.Matrix([
        [sp.Rational(1, 2), h, eps, 0],
        [h, sp.Rational(1, 2), 0, eps],
        [eps, 0, sp.Rational(1, 2), h],
        [0, eps, h, sp.Rational(1, 2)],
    ])
    eigs_bn = P_bn.eigenvals()
    print(f"[SymPy 例题 39.2] 双团瓶颈链 P(eps) 精确特征值 = {eigs_bn}")
    expected_eigs = {sp.Integer(1): 1, 1 - 2 * eps: 1, 2 * eps: 1, sp.Integer(0): 1}
    assert eigs_bn == expected_eigs

    # 3. 例题 39.3(a): 3 状态马尔可夫奖励过程线性 Bellman 方程精确唯一解
    g_sym = sp.Rational(4, 5)
    P_mrp = sp.Matrix([
        [sp.Rational(1, 2), sp.Rational(1, 2), 0],
        [0,                 sp.Rational(1, 4), sp.Rational(3, 4)],
        [0,                 sp.Rational(1, 2), sp.Rational(1, 2)],
    ])
    r_mrp = sp.Matrix([1, 2, 0])
    v_star = (sp.eye(3) - g_sym * P_mrp).inv() * r_mrp
    assert r_mrp + g_sym * P_mrp * v_star == v_star
    print(f"[SymPy 例题 39.3(a)] 线性 Bellman 唯一解 v* = {list(v_star)} ≈ {[float(x) for x in v_star]}")

    # 4. 练习 3: 掷均匀硬币首次出现 HT 的吸收链基本矩阵 N = (I - Q)^{-1}
    # 瞬过态: 0 (初始/刚出T), 1 (刚出H); 吸收态: 2 (出现HT)
    Q_ht = sp.Matrix([
        [sp.Rational(1, 2), sp.Rational(1, 2)],
        [0,                 sp.Rational(1, 2)],
    ])
    N_ht = (sp.eye(2) - Q_ht).inv()
    exp_steps = N_ht * sp.Matrix([1, 1])
    print(f"[SymPy 练习 3] 首次出现 HT 基本矩阵 N = {N_ht.tolist()}, 期望步数 = {list(exp_steps)}")
    assert exp_steps == sp.Matrix([4, 2])

    # 5. L_2 膨胀反例检验: P_bad = [[0, 1], [0, 1]], gamma = 0.8
    P_bad = np.array([[0.0, 1.0], [0.0, 1.0]])
    s_max = np.linalg.svd(P_bad, compute_uv=False)[0]
    print(f"[NumPy 4.5 陷阱] P=[[0,1],[0,1]]: ||P||_inf={np.linalg.norm(P_bad, np.inf):.4f}, "
          f"||P||_2={s_max:.5f}, gamma*||P||_2={BELLMAN_GAMMA * s_max:.5f} > 1 (非 L2 压缩!)")

    # 6. 练习 6: Metropolis-Hastings 细致平衡核验
    pi_target = np.array([0.10, 0.30, 0.45, 0.15])
    # 对称提议链：全连接均匀提议 Q_ij = 1/3 (i != j)
    N_m = len(pi_target)
    P_mh = np.zeros((N_m, N_m))
    for i in range(N_m):
        for j in range(N_m):
            if i != j:
                P_mh[i, j] = (1.0 / (N_m - 1)) * min(1.0, pi_target[j] / pi_target[i])
        P_mh[i, i] = 1.0 - P_mh[i].sum()
    db_err = np.max(np.abs(np.diag(pi_target) @ P_mh - P_mh.T @ np.diag(pi_target)))
    print(f"[NumPy 练习 6] Metropolis 转移阵细致平衡最大误差 = {db_err:.3e}")
    assert db_err < 1e-15


def make_figure_1(rng: np.random.Generator) -> None:
    """绘制配图 1：分布收敛、遍历定理 vs 周期链、双团瓶颈 TV 衰减与可逆/非可逆谱图。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(14.4, 10.6))
    fig.suptitle("Ch 39 核心直觉（一）：分布演化、遍历定理、瓶颈链慢混合与复平面特征谱",
                 fontsize=14.5, fontweight="bold", y=0.985)

    # ---------- (a) 例题 39.1：4 状态反射生灭链分布向量收敛 ----------
    ax = axes[0, 0]
    P_bd, pi_bd = build_birth_death_matrix(BD_P)
    n_steps = 25
    mu_hist = np.zeros((n_steps + 1, 4))
    mu_hist[0] = np.array([1.0, 0.0, 0.0, 0.0])  # 从状态 0 确定出发
    for t in range(n_steps):
        mu_hist[t + 1] = mu_hist[t] @ P_bd

    ts = np.arange(n_steps + 1)
    cols_s = [PALETTE["red"], PALETTE["orange"], PALETTE["teal"], PALETTE["blue"]]
    for i in range(4):
        ax.plot(ts, mu_hist[:, i], "o-", color=cols_s[i], lw=2.2, ms=4.2,
                label=rf"$\mu^{{(n)}}({i}) \to \pi_{i} = {pi_bd[i]:.4f}$")
        ax.axhline(pi_bd[i], color=cols_s[i], lw=1.2, ls=":", alpha=0.8)

    # 算精确次大特征值
    eigs_bd = np.sort(np.abs(np.linalg.eigvals(P_bd)))[::-1]
    ax.annotate(
        r"细致平衡 $\pi_k P_{k,k+1}=\pi_{k+1}P_{k+1,k}$" + "\n"
        r"$\Rightarrow \pi_k \propto (p/q)^k = (3/2)^k$" + "\n"
        rf"实测 $|\lambda_2| = {eigs_bd[1]:.4f} < 1$，约 15 步完全稳态！",
        xy=(12, pi_bd[3]), xytext=(8.5, 0.66), fontsize=8.0, fontweight="bold", color=PALETTE["dark"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.2),
        bbox=dict(boxstyle="round,pad=0.28", fc="#eff6ff", ec=PALETTE["blue"], alpha=0.95)
    )
    ax.set_xlim(0, n_steps); ax.set_ylim(-0.04, 1.04)
    ax.set_xlabel(r"离散时间步 $n$")
    ax.set_ylabel(r"状态概率 $\mu^{(n)}(i)$")
    ax.set_title(r"(a) 例题 39.1：反射生灭链（$p=0.6$）从 $\mathbf{e}_0$ 指数收敛至平稳分布")
    ax.legend(loc="center right", fontsize=8.0, framealpha=0.95)

    # ---------- (b) 遍历定理（时间平均 = 空间平均）vs 周期链 ----------
    ax = axes[0, 1]
    # 模拟单条长轨道
    states_sim = np.empty(N_ERGODIC_STEPS, dtype=int)
    cur = 0
    cdf_bd = np.cumsum(P_bd, axis=1)
    u_rand = rng.random(N_ERGODIC_STEPS)
    for t in range(N_ERGODIC_STEPS):
        states_sim[t] = cur
        cur = int(np.searchsorted(cdf_bd[cur], u_rand[t]))

    idx_log = np.unique(np.concatenate([
        np.arange(1, 100),
        np.geomspace(100, N_ERGODIC_STEPS, 500).astype(int)
    ]))
    # 计算各状态累积经验频率
    for i in [0, 3]:
        cum_freq = np.cumsum(states_sim == i) / np.arange(1, N_ERGODIC_STEPS + 1)
        ax.plot(idx_log, cum_freq[idx_log - 1], color=cols_s[i], lw=2.1,
                label=rf"单条轨道时间平均 $\hat{{\pi}}_T({i})$（理论 $\pi_{i}={pi_bd[i]:.4f}$）")
        ax.axhline(pi_bd[i], color=cols_s[i], lw=1.4, ls="--", alpha=0.85)

    # 对比 2 状态周期翻转链 P = [[0,1],[1,0]] 从状态 0 出发
    # 瞬时概率交替 1, 0, 1, 0；时间平均 (ceil(T/2))/T -> 0.5
    t_per_short = np.arange(1, 35)
    inst_per = (t_per_short % 2 == 1).astype(float)
    avg_per = np.cumsum(np.arange(N_ERGODIC_STEPS) % 2 == 0) / np.arange(1, N_ERGODIC_STEPS + 1)
    ax.plot(idx_log, avg_per[idx_log - 1], color=PALETTE["purple"], lw=1.9, ls="-.",
            label=r"周期翻转链 $P=[[0,1],[1,0]]$ 时间平均 $\to 0.5$（虽瞬时震荡！）")
    ax.axhline(0.5, color=PALETTE["purple"], lw=1.1, ls=":", alpha=0.75)

    ax.annotate(
        "遍历定理核心洞见：\n"
        r"• 非周期链：瞬时分布与时间平均双双收敛至 $\boldsymbol{\pi}$" + "\n"
        r"• 周期链：瞬时分布永在 $0/1$ 震荡，但时间平均仍收于 $\boldsymbol{\pi}$！",
        xy=(180, 0.5), xytext=(220, 0.72), fontsize=7.9, fontweight="bold", color=PALETTE["purple"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["purple"], lw=1.2),
        bbox=dict(boxstyle="round,pad=0.26", fc="#faf5ff", ec=PALETTE["purple"], alpha=0.95)
    )
    ax.set_xscale("log"); ax.set_xlim(1, N_ERGODIC_STEPS); ax.set_ylim(-0.04, 1.04)
    ax.set_xlabel(r"步数 $T$（对数坐标）")
    ax.set_ylabel(r"累积经验频率 $\frac{1}{T}\sum_{t=0}^{T-1}\mathbf{1}_{\{X_t=i\}}$")
    ax.set_title(r"(b) 遍历定理：单条长轨道时间平均锁死空间平均 $\boldsymbol{\pi}$")
    ax.legend(loc="lower left", fontsize=7.6, framealpha=0.95)

    # ---------- (c) 例题 39.2：双团瓶颈链不同桥宽 eps 的 TV 衰减 ----------
    ax = axes[1, 0]
    pi_unif = np.full(4, 0.25)
    n_bn = np.arange(0, 121)
    for eps_v, col, ls in [(0.20, PALETTE["green"], "-"),
                           (0.05, PALETTE["blue"], "-."),
                           (0.01, PALETTE["red"], "--")]:
        P_e = build_bottleneck_matrix(eps_v)
        mu = np.array([1.0, 0.0, 0.0, 0.0])
        tvs = []
        for _ in n_bn:
            tvs.append(0.5 * np.sum(np.abs(mu - pi_unif)))
            mu = mu @ P_e
        lam2 = 1.0 - 2.0 * eps_v
        ax.semilogy(n_bn, tvs, color=col, lw=2.4, ls=ls,
                    label=rf"$\varepsilon={eps_v:.2f}$（$\lambda_2=1-2\varepsilon={lam2:.2f}$，谱隙 $\gamma_*={2*eps_v:.2f}$）")
        # 叠加谱理论渐近斜率 0.5 * lam2^n
        ax.semilogy(n_bn, 0.5 * (lam2 ** n_bn), color=col, lw=1.2, ls=":", alpha=0.72)

    ax.axhline(0.05, color=PALETTE["dark"], lw=1.3, ls="--", alpha=0.7)
    ax.text(80, 0.030, r"混合阈值 $\varepsilon_{\mathrm{TV}} = 0.05$", fontsize=8.0, color=PALETTE["dark"], fontweight="bold")
    ax.annotate(
        r"$\varepsilon=0.01$ 细桥瓶颈：$\lambda_2=0.98$" + "\n"
        r"两团间极难穿越，120 步后 TV 仍高达 $0.044$！",
        xy=(80, 0.5 * (0.98 ** 80)), xytext=(32, 0.0020), fontsize=8.0, fontweight="bold", color=PALETTE["red"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.2),
        bbox=dict(boxstyle="round,pad=0.26", fc="#fef2f2", ec=PALETTE["red"], alpha=0.95)
    )
    ax.set_xlim(0, 120); ax.set_ylim(1e-4, 1.2)
    ax.set_xlabel(r"迭代步数 $n$")
    ax.set_ylabel(r"全变差距离 $\|\mathbf{e}_0^\top \mathbf{P}^n - \boldsymbol{\pi}^\top\|_{\mathrm{TV}}$")
    ax.set_title(r"(c) 例题 39.2：瓶颈桥宽 $\varepsilon$ 决断谱隙 $\gamma_*=2\varepsilon$ 与衰减斜率")
    ax.legend(loc="lower left", fontsize=7.8, framealpha=0.95)

    # ---------- (d) 可逆链（全实谱）vs 非可逆环流链（复共轭谱） ----------
    ax = axes[1, 1]
    theta = np.linspace(0, 2 * np.pi, 300)
    ax.plot(np.cos(theta), np.sin(theta), color=PALETTE["gray"], lw=1.6, ls="--", label=r"单位圆 $|\lambda|=1$（所有链谱界）")
    ax.axhline(0, color="#aaaaaa", lw=0.9); ax.axvline(0, color="#aaaaaa", lw=0.9)

    # 1. 可逆生灭链（6 状态）全实特征值
    P_rev6 = np.zeros((6, 6))
    for i in range(6):
        if i == 0:
            P_rev6[i, 0], P_rev6[i, 1] = 0.4, 0.6
        elif i == 5:
            P_rev6[i, 4], P_rev6[i, 5] = 0.4, 0.6
        else:
            P_rev6[i, i - 1], P_rev6[i, i], P_rev6[i, i + 1] = 0.35, 0.15, 0.50
    eigs_rev6 = np.linalg.eigvals(P_rev6)

    # 2. 非可逆带漂移 6 状态环流链: P_ij: 0.70 顺时针, 0.15 自环, 0.15 逆时针
    P_nonrev6 = np.zeros((6, 6))
    for i in range(6):
        P_nonrev6[i, (i + 1) % 6] = 0.70
        P_nonrev6[i, i] = 0.15
        P_nonrev6[i, (i - 1) % 6] = 0.15
    eigs_nonrev6 = np.linalg.eigvals(P_nonrev6)

    ax.scatter(eigs_rev6.real, eigs_rev6.imag, s=85, color=PALETTE["blue"], marker="o", edgecolor="white", lw=1.1, zorder=6,
               label=r"6 态可逆生灭链（相似于实对称 $\mathbf{S}$，全在实轴！）")
    ax.scatter(eigs_nonrev6.real, eigs_nonrev6.imag, s=90, color=PALETTE["red"], marker="D", edgecolor="white", lw=1.1, zorder=7,
               label=r"6 态非可逆环流链（打破细致平衡，跳出实轴！）")

    # 标注谱隙
    lam_star_rev = np.max(np.abs(eigs_rev6[np.abs(eigs_rev6 - 1.0) > 1e-8]))
    ax.annotate("", xy=(1.0, 0.08), xytext=(lam_star_rev, 0.08),
                arrowprops=dict(arrowstyle="<->", color=PALETTE["green"], lw=2.0))
    ax.text(0.5 * (1.0 + lam_star_rev) - 0.15, 0.14, rf"谱隙 $\gamma_*={1-lam_star_rev:.2f}$",
            fontsize=8.2, fontweight="bold", color=PALETTE["green"])

    ax.annotate(
        "环流打破细致平衡 $\\Rightarrow$\n产生复共轭特征值（对应旋转震荡）！",
        xy=(eigs_nonrev6[1].real, abs(eigs_nonrev6[1].imag)), xytext=(-0.96, 0.56),
        fontsize=8.0, fontweight="bold", color=PALETTE["red"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.2),
        bbox=dict(boxstyle="round,pad=0.25", fc="#fef2f2", ec=PALETTE["red"], alpha=0.95)
    )
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-1.18, 1.18); ax.set_ylim(-1.12, 1.12)
    ax.set_xlabel(r"特征值实部 $\mathrm{Re}(\lambda)$")
    ax.set_ylabel(r"特征值虚部 $\mathrm{Im}(\lambda)$")
    ax.set_title(r"(d) 复平面特征谱：可逆链全实谱 vs 非可逆环流链复特征值")
    ax.legend(loc="lower left", fontsize=7.6, framealpha=0.95)

    plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch39_markov_convergence_and_ergodicity.png")
    plt.close(fig)


def make_figure_2() -> None:
    """绘制配图 2：混合时间双边夹逼、Pólya 醉汉常返/瞬过、Bellman 压缩界与 L_inf vs L_2 反例。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(14.4, 10.6))
    fig.suptitle("Ch 39 核心直觉（二）：混合时间夹逼、Pólya 常返分水岭与 Bellman $L_\\infty$ 压缩定理",
                 fontsize=14.5, fontweight="bold", y=0.985)

    # ---------- (a) 双团瓶颈链混合时间 t_mix(0.05) 双边谱隙夹逼 ----------
    ax = axes[0, 0]
    eps_grid = np.geomspace(0.005, 0.20, 18)
    tv_thresh = 0.05
    pi_u = np.full(4, 0.25)
    t_exact, t_lower, t_upper = [], [], []
    for ev in eps_grid:
        P_e = build_bottleneck_matrix(ev)
        mu = np.array([1.0, 0.0, 0.0, 0.0])
        step = 0
        while 0.5 * np.sum(np.abs(mu - pi_u)) > tv_thresh and step < 5000:
            mu = mu @ P_e
            step += 1
        t_exact.append(step)
        gamma_gap = 2.0 * ev  # 严格绝对谱隙 1 - (1 - 2*eps) = 2*eps (for eps <= 0.25)
        t_lower.append((1.0 / gamma_gap - 1.0) * np.log(1.0 / (2.0 * tv_thresh)))
        t_upper.append((1.0 / gamma_gap) * np.log(1.0 / (2.0 * tv_thresh * np.sqrt(0.25))))

    ax.loglog(eps_grid, t_upper, "--", color=PALETTE["red"], lw=2.0,
              label=r"谱隙上界 $\frac{1}{\gamma_*}\ln\!\left(\frac{1}{2\varepsilon_{\mathrm{TV}}\sqrt{\pi_{\min}}}\right)$")
    ax.loglog(eps_grid, t_exact, "o-", color=PALETTE["blue"], lw=2.4, ms=5.5,
              label=r"精确混合时间 $t_{\mathrm{mix}}(0.05)$")
    ax.loglog(eps_grid, t_lower, "-.", color=PALETTE["green"], lw=2.0,
              label=r"谱隙下界 $\left(\frac{1}{\gamma_*}-1\right)\ln\!\left(\frac{1}{2\varepsilon_{\mathrm{TV}}}\right)$")
    ax.fill_between(eps_grid, t_lower, t_upper, color=PALETTE["blue"], alpha=0.11, label="理论夹逼走廊")
    ax.set_xlabel(r"团间瓶颈桥宽 $\varepsilon$（对数坐标）")
    ax.set_ylabel(r"混合时间 $t_{\mathrm{mix}}(0.05)$（步数）")
    ax.set_title(r"(a) 混合时间定理：$t_{\mathrm{mix}} = \Theta(1/\gamma_*) = \Theta(1/\varepsilon)$ 精准夹逼")
    ax.legend(loc="upper right", fontsize=7.8, framealpha=0.95)

    # ---------- (b) Pólya 醉汉定理：1D/2D 常返 vs 3D 瞬过 ----------
    ax = axes[0, 1]
    from scipy.special import gammaln
    ns_polya = np.array([1, 2, 3, 5, 8, 12, 20, 35, 60, 100, 180, 300, 500], dtype=int)
    # 1D: P^{(2n)}_{00} = C(2n, n) * 4^{-n}
    log_c2n = gammaln(2 * ns_polya + 1) - 2 * gammaln(ns_polya + 1)
    p1d = np.exp(log_c2n - ns_polya * np.log(4.0))
    # 2D: 独立旋转 45 度坐标系 => 严格等于 (P1D)^2 !
    p2d = p1d ** 2
    # 3D: 精确三项式和 P^{(2n)}_{00} = 6^{-2n} * sum_{j+k<=n} [(2n)! / (j!k!(n-j-k)!)^2]
    p3d = []
    for nv in ns_polya:
        # 对较大 n 用精细网格精确算（n<=100 精确求和，n>100 用精确渐近 3*sqrt(3)/(2*(pi*n)^(3/2))）
        if nv <= 80:
            j, k = np.meshgrid(np.arange(nv + 1), np.arange(nv + 1), indexing="ij")
            m = nv - j - k
            mask = m >= 0
            # log [ (2n)! / (j! k! m!)^2 ] - 2n ln 6
            log_terms = (gammaln(2 * nv + 1)
                         - 2 * (gammaln(j[mask] + 1) + gammaln(k[mask] + 1) + gammaln(m[mask] + 1))
                         - 2 * nv * np.log(6.0))
            m_max = np.max(log_terms)
            p3d.append(float(np.exp(m_max) * np.sum(np.exp(log_terms - m_max))))
        else:
            # 3D 精确渐近 (d=3): 2 * (d / (4*pi*n))^{d/2} = 3*sqrt(3) / (4 * (pi*n)^{3/2})
            p3d.append(float((3.0 * np.sqrt(3.0)) / (4.0 * (np.pi * nv) ** 1.5) * (1.0 - 0.75 / nv)))
    p3d = np.array(p3d)

    ax.loglog(ns_polya, p1d, "o-", color=PALETTE["blue"], lw=2.3, ms=5.0,
              label=r"1D $\mathbb{Z}$：$P^{(2n)}_{00} \sim (\pi n)^{-1/2}$（级数发散 $\Rightarrow$ 常返！）")
    ax.loglog(ns_polya, p2d, "s-", color=PALETTE["orange"], lw=2.3, ms=5.0,
              label=r"2D $\mathbb{Z}^2$：$P^{(2n)}_{00} \sim (\pi n)^{-1}$（临界发散 $\Rightarrow$ 常返！）")
    ax.loglog(ns_polya, p3d, "^-", color=PALETTE["red"], lw=2.3, ms=5.2,
              label=r"3D $\mathbb{Z}^3$：$P^{(2n)}_{00} \sim \frac{3\sqrt{3}}{4(\pi n)^{3/2}}$（级数收敛 $\Rightarrow$ 瞬过！）")

    # 临界线 n^{-1} 标尺
    n_c = np.array([10.0, 400.0])
    ax.loglog(n_c, 0.7 / n_c, ":", color=PALETTE["dark"], lw=1.7, label=r"常返/瞬过临界斜率 $n^{-1}$")
    ax.annotate(
        "Pólya 醉汉名言：\n“醉汉总能找回家（1D/2D 常返），\n醉鸟却可能永远迷失（3D 瞬过，$f_0\\approx 0.3405$）！”",
        xy=(100, p3d[9]), xytext=(1.2, 4.5e-5), fontsize=7.9, fontweight="bold", color=PALETTE["red"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.2),
        bbox=dict(boxstyle="round,pad=0.26", fc="#fef2f2", ec=PALETTE["red"], alpha=0.95)
    )
    ax.set_xlim(0.85, 650); ax.set_ylim(1.2e-5, 9.0)
    ax.set_xlabel(r"半步数 $n$（共 $2n$ 步，对数坐标）")
    ax.set_ylabel(r"原点返回概率 $P^{(2n)}_{00}$")
    ax.set_title(r"(b) 格林函数判据实证：1D/2D 常返 vs 3D 瞬过（Pólya 定理）")
    ax.legend(loc="upper right", fontsize=7.5, framealpha=0.95)

    # ---------- (c) 非线性最优 Bellman 算子 T^* 的 Picard 迭代与双误差界 ----------
    ax = axes[1, 0]
    # 2 状态 2 动作最优 Bellman 算子（例题 39.3(b)）
    P_a0 = np.array([[0.7, 0.3], [0.4, 0.6]])
    r_a0 = np.array([1.0, 0.0])
    P_a1 = np.array([[0.2, 0.8], [0.1, 0.9]])
    r_a1 = np.array([0.4, 2.0])

    def T_star(v: np.ndarray) -> np.ndarray:
        q0 = r_a0 + BELLMAN_GAMMA * (P_a0 @ v)
        q1 = r_a1 + BELLMAN_GAMMA * (P_a1 @ v)
        return np.maximum(q0, q1)

    # 先跑 300 步求机器精度精确不动点 v*
    v_true = np.zeros(2)
    for _ in range(300):
        v_true = T_star(v_true)

    v_cur = np.array([0.0, 0.0])
    errs_true, errs_priori, errs_post = [], [], []
    v_first = T_star(v_cur)
    d01 = float(np.max(np.abs(v_first - v_cur)))

    for k in range(1, N_BELLMAN_ITERS + 1):
        v_next = T_star(v_cur)
        step_diff = float(np.max(np.abs(v_next - v_cur)))
        errs_true.append(float(np.max(np.abs(v_next - v_true))))
        errs_priori.append((BELLMAN_GAMMA ** k) / (1.0 - BELLMAN_GAMMA) * d01)
        errs_post.append(BELLMAN_GAMMA / (1.0 - BELLMAN_GAMMA) * step_diff)
        v_cur = v_next

    ks = np.arange(1, N_BELLMAN_ITERS + 1)
    ax.semilogy(ks, errs_priori, "--", color=PALETTE["red"], lw=2.0,
                label=r"先验界 $\frac{\gamma^k}{1-\gamma}\|\mathbf{v}^{(1)}-\mathbf{v}^{(0)}\|_\infty$")
    ax.semilogy(ks, errs_post, "-.", color=PALETTE["orange"], lw=2.2,
                label=r"后验界 $\frac{\gamma}{1-\gamma}\|\mathbf{v}^{(k)}-\mathbf{v}^{(k-1)}\|_\infty$")
    ax.semilogy(ks, errs_true, "o-", color=PALETTE["blue"], lw=2.3, ms=4.5,
                label=r"真实误差 $\|\mathbf{v}^{(k)} - \mathbf{v}^*\|_\infty$（严格以 $\gamma^k=0.8^k$ 衰减！）")

    ax.annotate(
        rf"唯一不动点 $\mathbf{{v}}^* \approx ({v_true[0]:.3f},\; {v_true[1]:.3f})^\top$" + "\n"
        r"后验界在迭代中紧贴真实误差，" + "\n"
        r"提供零猜测的实时停机判据！",
        xy=(18, errs_true[17]), xytext=(4.0, 2e-3), fontsize=8.0, fontweight="bold", color=PALETTE["blue"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.2),
        bbox=dict(boxstyle="round,pad=0.26", fc="#eff6ff", ec=PALETTE["blue"], alpha=0.95)
    )
    ax.set_xlim(1, N_BELLMAN_ITERS); ax.set_ylim(2e-4, 25.0)
    ax.set_xlabel(r"Bellman Picard 迭代步数 $k$")
    ax.set_ylabel(r"$L_\infty$ 误差（对数坐标）")
    ax.set_title(r"(c) 例题 39.3：非线性 Bellman 算子 $\mathcal{T}^*$（$\gamma=0.8$）Banach 压缩实证")
    ax.legend(loc="upper right", fontsize=7.6, framealpha=0.95)

    # ---------- (d) L_infty 严格压缩 vs L_2 范数膨胀反例 ----------
    ax = axes[1, 1]
    P_bad = np.array([[0.0, 1.0], [0.0, 1.0]])
    A_bad = BELLMAN_GAMMA * P_bad  # 误差映射 d_{k+1} = gamma * P * d_k

    # 1. 单位 L_inf 正方形 [-1, 1]^2 与其像 (线段 (-0.8,-0.8) -> (0.8, 0.8))
    sq_unit = Rectangle((-1.0, -1.0), 2.0, 2.0, fill=False, edgecolor=PALETTE["blue"], lw=2.0, ls="--",
                        label=r"单位 $L_\infty$ 球 $\|\Delta\mathbf{v}\|_\infty \leq 1$")
    sq_gam = Rectangle((-BELLMAN_GAMMA, -BELLMAN_GAMMA), 2 * BELLMAN_GAMMA, 2 * BELLMAN_GAMMA,
                       facecolor=PALETTE["blue"], edgecolor=PALETTE["blue"], alpha=0.10, lw=1.5, ls=":",
                       label=r"收缩 $L_\infty$ 球 $\|\cdot\|_\infty \leq \gamma=0.8$")
    ax.add_patch(sq_unit); ax.add_patch(sq_gam)

    # 2. 单位 L_2 圆与它在 gamma*P 下的像
    th = np.linspace(0, 2 * np.pi, 300)
    ax.plot(np.cos(th), np.sin(th), color=PALETTE["green"], lw=2.1, label=r"单位 $L_2$ 球 $\|\Delta\mathbf{v}\|_2 \leq 1$")

    # 像：A_bad * [cos, sin]^T = [0.8*sin, 0.8*sin]^T，端点为 (+0.8, +0.8)，其 L_2 范数 = 0.8*sqrt(2) = 1.1314 > 1!
    t_seg = np.linspace(-1.0, 1.0, 100)
    ax.plot(BELLMAN_GAMMA * t_seg, BELLMAN_GAMMA * t_seg, color=PALETTE["red"], lw=3.8, zorder=6,
            label=r"像 $\gamma\mathbf{P}$(单位 $L_2$ 球)（冲出单位圆！）")

    # 标出致命点 e_2 = (0, 1) -> (0.8, 0.8)
    ax.scatter([0.0], [1.0], s=75, color=PALETTE["green"], edgecolor="white", lw=1.2, zorder=8)
    ax.scatter([0.8], [0.8], s=85, color=PALETTE["red"], edgecolor="white", lw=1.2, zorder=8)
    ax.annotate("", xy=(0.77, 0.81), xytext=(0.05, 0.99),
                arrowprops=dict(arrowstyle="-|>", color=PALETTE["red"], lw=1.8, connectionstyle="arc3,rad=-0.18"))

    ax.annotate(
        r"致命点 $\Delta\mathbf{v}=(0,1)^\top \mapsto (0.8, 0.8)^\top$：" + "\n"
        r"• $L_\infty$ 范数：$1 \to 0.8$（严格收缩 $\gamma$ 倍！）" + "\n"
        r"• $L_2$ 范数：$1 \to 0.8\sqrt{2}\approx \mathbf{1.131} > 1$（反而膨胀！）",
        xy=(0.8, 0.77), xytext=(-1.25, -1.32), fontsize=7.9, fontweight="bold", color=PALETTE["red"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.2),
        bbox=dict(boxstyle="round,pad=0.26", fc="#fef2f2", ec=PALETTE["red"], alpha=0.95)
    )
    ax.axhline(0, color="#bbbbbb", lw=0.8); ax.axvline(0, color="#bbbbbb", lw=0.8)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-1.38, 1.38); ax.set_ylim(-1.44, 1.38)
    ax.set_xlabel(r"误差分量 $\Delta v_1$")
    ax.set_ylabel(r"误差分量 $\Delta v_2$")
    ax.set_title(r"(d) 范数选择陷阱：$\mathbf{P}=[[0,1],[0,1]]$ 下 $L_\infty$ 压缩而 $L_2$ 膨胀！")
    ax.legend(loc="upper left", fontsize=7.4, framealpha=0.95)

    plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch39_spectral_gap_and_bellman_contraction.png")
    plt.close(fig)


def main() -> None:
    rng = np.random.default_rng(SEED)
    verify_symbolic_and_numeric()
    make_figure_1(rng)
    make_figure_2()
    print("Ch 39 全部符号校验、数值检验与高清配图生成完毕！")


if __name__ == "__main__":
    main()
