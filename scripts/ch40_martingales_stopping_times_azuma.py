"""
Ch 40: 鞅论、停时与相依序列集中 — Python 可视化与数值/符号验证脚本

验证与可视化内容：
1. SymPy 符号校验与高精度蒙特卡洛核验：
   - 例题 40.1：对称赌徒破产胜率 b/(a+b)、期望时长 a*b，以及非对称 De Moivre 指数鞅胜率闭式
   - 例题 40.2：ABRACADABRA 公平赌场鞅首次出现 HT(4), HH(6), HTH(10), HHH(14), HTHT(20), HHHH(30)
   - 例题 40.3：Pólya 罐子鞅条件期望与 Beta(r0, b0) 极限分布验证
2. 高清配图 1 (ch40_martingales_and_optional_stopping.png)：
   - (a) 公平随机游走吸收边界 (-b=-6, +a=+10) 停时轨迹模拟 + 胜率与期望步数实证
   - (b) 倍投陷阱与 OST 失效实证：有限本金倍投期望精准为 0 vs 无限制最大回撤重尾分布
   - (c) Pólya 罐子红球比例鞅 M_n (r0=2, b0=2) 轨迹 a.s. 收敛 + 终点直方图贴合 Beta(2, 2)
   - (d) 非负乘积鞅 M_n = prod Y_k (Y_k in {0, 2})：a.s. 归零但 E[M_n] = 1 不 L^1 收敛！
3. 高清配图 2 (ch40_azuma_hoeffding_and_doob_ineq.png)：
   - (a) 强相依变幅鞅的终点与运行最大值尾概率 vs Azuma-Hoeffding 指数集中上界
   - (b) Doob/Kolmogorov 极大值不等式 vs 指数 Doob-Azuma 最大值界实证（对称随机游走）
   - (c) 例题 40.2 ABRACADABRA 鞅首次出现模式期望步数：理论精确值 vs 30,000 次模拟
   - (d) 例题 40.3(a) Pólya 罐子 (r0=b0=25) 红球比例轨迹、实测 99% 分位带与 Azuma 护栏
"""

from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plot_style import apply_style, save_fig, PALETTE

# ==================== 顶层可调超参数 ====================
SEED = 20270102
GR_A = 10                   # 例题 40.1 上吸收边界 +a
GR_B = 6                    # 例题 40.1 下吸收边界 -b
N_MC_GR = 20000             # 赌徒破产蒙特卡洛次数
N_MC_PATTERN = 30000        # 例题 40.2 硬币模式首次出现模拟次数
N_MC_POLYA = 15000          # 例题 40.3 Pólya 罐子 Beta 极限模拟次数
N_MC_AZUMA = 40000          # Azuma-Hoeffding 与 Doob 极大值模拟次数
N_AZUMA_STEPS = 80          # 相依鞅步数
# ========================================================


def simulate_pattern_hitting_time(rng: np.random.Generator, pattern: str, n_trials: int) -> np.ndarray:
    """向量化高效模拟独立均匀硬币 (H=1, T=0) 首次出现指定模式 pattern 的步数。"""
    L = len(pattern)
    target = np.array([1 if ch == "H" else 0 for ch in pattern], dtype=np.int8)
    # 预先分配输出，使用状态机自动推进
    # 先构建 KMP/前缀转移表 (状态 0..L, L 为吸收态)
    trans = np.zeros((L + 1, 2), dtype=np.int8)
    for s in range(L):
        for bit in (0, 1):
            cand = np.append(target[:s], bit)
            # 找 cand 的最长后缀匹配 target 的前缀
            nxt = 0
            for k in range(min(L, len(cand)), 0, -1):
                if np.array_equal(cand[-k:], target[:k]):
                    nxt = k
                    break
            trans[s, bit] = nxt
    trans[L, 0] = L
    trans[L, 1] = L

    states = np.zeros(n_trials, dtype=np.int8)
    times = np.zeros(n_trials, dtype=np.int32)
    active = np.ones(n_trials, dtype=bool)
    step = 0
    while np.any(active):
        step += 1
        idx = np.flatnonzero(active)
        flips = rng.integers(0, 2, size=idx.size, dtype=np.int8)
        new_s = trans[states[idx], flips]
        states[idx] = new_s
        hit = new_s == L
        if np.any(hit):
            hit_idx = idx[hit]
            times[hit_idx] = step
            active[hit_idx] = False
    return times


def abracadabra_expected_time(pattern: str) -> int:
    """用 Li (1980) 公平赌场鞅公式计算均匀硬币首次出现 pattern 的精确期望步数。"""
    L = len(pattern)
    total = 0
    for k in range(1, L + 1):
        if pattern[:k] == pattern[L - k:]:
            total += 2 ** k
    return total


def verify_symbolic_and_numeric(rng: np.random.Generator) -> None:
    """使用 SymPy 与高精度蒙特卡洛验证本章核心定理与例题公式。"""
    print("=" * 74)
    print("Ch 40 符号推导与数值核验")
    print("=" * 74)

    # 1. SymPy 校验例题 40.1 非对称 De Moivre 指数鞅 (q/p)^{S_n} 的鞅性
    p = sp.symbols("p", positive=True)
    q = 1 - p
    # E[(q/p)^{S_{n+1}} | F_n] = (q/p)^{S_n} * [p*(q/p) + q*(p/q)]
    factor = sp.simplify(p * (q / p) + q * (p / q))
    assert factor == 1
    print(f"[SymPy 例题 40.1] De Moivre 指数鞅乘子 p*(q/p) + q*(p/q) = {factor} (严格为鞅!)")

    # 2. 蒙特卡洛校验例题 40.1 对称赌徒破产 (-b=-6, +a=+10)
    win_cnt = 0
    tau_sum = 0.0
    # 分批向量化加速
    pos = np.zeros(N_MC_GR, dtype=np.int32)
    active = np.ones(N_MC_GR, dtype=bool)
    taus = np.zeros(N_MC_GR, dtype=np.int32)
    t_step = 0
    while np.any(active):
        t_step += 1
        idx = np.flatnonzero(active)
        pos[idx] += rng.choice(np.array([-1, 1], dtype=np.int32), size=idx.size)
        done = (pos[idx] >= GR_A) | (pos[idx] <= -GR_B)
        if np.any(done):
            d_idx = idx[done]
            taus[d_idx] = t_step
            active[d_idx] = False
    win_prob_mc = float(np.mean(pos >= GR_A))
    tau_mean_mc = float(np.mean(taus))
    print(f"[MC 例题 40.1 对称] a={GR_A}, b={GR_B}: P(赢)={win_prob_mc:.5f} (理论 {GR_B/(GR_A+GR_B):.5f}), "
          f"E[tau]={tau_mean_mc:.3f} (理论 {GR_A*GR_B})")

    # 3. 蒙特卡洛校验非对称赌徒破产 (p=0.45, a=10, b=10)
    p_asym = 0.45
    q_asym = 1.0 - p_asym
    r_asym = q_asym / p_asym
    win_theory_asym = (r_asym**10 - 1.0) / (r_asym**20 - 1.0)
    pos_a = np.zeros(N_MC_GR, dtype=np.int32)
    act_a = np.ones(N_MC_GR, dtype=bool)
    while np.any(act_a):
        idx = np.flatnonzero(act_a)
        steps = np.where(rng.random(idx.size) < p_asym, 1, -1)
        pos_a[idx] += steps
        done = (pos_a[idx] >= 10) | (pos_a[idx] <= -10)
        if np.any(done):
            act_a[idx[done]] = False
    print(f"[MC 练习 6 非对称] p={p_asym}, a=b=10: P(赢)={np.mean(pos_a >= 10):.5f} (理论 {win_theory_asym:.5f})")

    # 4. 例题 40.2 与练习 4: ABRACADABRA 鞅模式期望步数校验
    for pat in ["HT", "HH", "HTH", "HHH", "HTHT", "HHHH"]:
        th_val = abracadabra_expected_time(pat)
        mc_val = float(np.mean(simulate_pattern_hitting_time(rng, pat, N_MC_PATTERN)))
        print(f"[MC 例题 40.2/练习 4] 模式 {pat:<4s}: 模拟均值={mc_val:6.3f} (鞅理论精确值={th_val})")

    # 5. SymPy 校验例题 40.3(a) Pólya 罐子比例鞅性
    R, N_tot = sp.symbols("R N", positive=True)
    # 摸红球概率 R/N -> 新比例 (R+1)/(N+1); 摸蓝球概率 (N-R)/N -> 新比例 R/(N+1)
    cond_exp_polya = sp.simplify((R / N_tot) * ((R + 1) / (N_tot + 1)) + ((N_tot - R) / N_tot) * (R / (N_tot + 1)))
    assert sp.simplify(cond_exp_polya - R / N_tot) == 0
    print(f"[SymPy 例题 40.3(a)] Pólya 罐子条件期望 E[M_{{n+1}}|F_n] = {cond_exp_polya} (严格为鞅!)")


def make_figure_1(rng: np.random.Generator) -> None:
    """绘制配图 1：公平随机游走吸收停时、倍投陷阱、Pólya 罐子鞅收敛与乘积鞅非 L^1 反例。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(14.4, 10.6))
    fig.suptitle("Ch 40 核心直觉（一）：公平随机游走停时、倍投陷阱、Pólya 鞅收敛与非 $L^1$ 反例",
                 fontsize=14.5, fontweight="bold", y=0.985)

    # ---------- (a) 公平随机游走与停时吸收边界轨迹 ----------
    ax = axes[0, 0]
    ax.axhline(GR_A, color=PALETTE["green"], lw=2.3, ls="--", label=rf"止盈吸收墙 $+a = +{GR_A}$")
    ax.axhline(-GR_B, color=PALETTE["red"], lw=2.3, ls="--", label=rf"破产吸收墙 $-b = -{GR_B}$")
    ax.axhline(0, color=PALETTE["gray"], lw=1.0, ls=":")

    # 精心挑选 8 条有代表性且在 t <= 120 结束的轨道展示
    n_show = 8
    shown = 0
    win_shown = 0
    lose_shown = 0
    t_max_show = 0
    while shown < n_show:
        path = [0]
        while -GR_B < path[-1] < GR_A and len(path) < 130:
            path.append(path[-1] + (1 if rng.random() < 0.5 else -1))
        if path[-1] not in (-GR_B, GR_A):
            continue
        is_win = (path[-1] == GR_A)
        if is_win and win_shown >= 3:
            continue
        if (not is_win) and lose_shown >= 5:
            continue
        ts_p = np.arange(len(path))
        col = PALETTE["green"] if is_win else PALETTE["red"]
        ax.step(ts_p, path, where="post", color=col, alpha=0.68, lw=1.5)
        ax.scatter([ts_p[-1]], [path[-1]], s=62, color=col, edgecolor="white", lw=1.1, zorder=6)
        t_max_show = max(t_max_show, int(ts_p[-1]))
        shown += 1
        win_shown += int(is_win)
        lose_shown += int(not is_win)

    ax.annotate(
        r"可选停时定理（OST）精准预测：" + "\n"
        rf"• $S_n$ 鞅 $\Rightarrow P(S_\tau=+a)=\frac{{b}}{{a+b}}=\frac{{{GR_B}}}{{{GR_A+GR_B}}}=0.375$" + "\n"
        rf"• $S_n^2-n$ 鞅 $\Rightarrow \mathbb{{E}}[\tau]=a\cdot b = {GR_A*GR_B}$ 步！",
        xy=(t_max_show * 0.45, GR_A), xytext=(t_max_show * 0.36, 3.2), fontsize=8.0, fontweight="bold",
        color=PALETTE["dark"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["green"], lw=1.2),
        bbox=dict(boxstyle="round,pad=0.28", fc="#f0fdf4", ec=PALETTE["green"], alpha=0.95)
    )
    ax.set_xlim(0, t_max_show + 6); ax.set_ylim(-GR_B - 1.8, GR_A + 2.2)
    ax.set_xlabel(r"离散步数 $n$")
    ax.set_ylabel(r"公平随机游走余额 $S_n$")
    ax.set_title(r"(a) 例题 40.1：对称随机游走吸收边界与停时 $\tau$ 轨迹模拟")
    ax.legend(loc="lower right", fontsize=8.0, framealpha=0.95)

    # ---------- (b) 倍投策略（Martingale Betting）OST 护栏实证 ----------
    ax = axes[0, 1]
    # 有限本金上限 K = 6 次倍投 (本金 2^6 - 1 = 63 元)：
    # 赢 1 元概率 1 - 2^{-6} = 63/64；惨亏 -63 元概率 1/64；期望严格 = 0！
    K_cap = 6
    bankroll = (1 << K_cap) - 1  # 63
    n_bet_trials = 40000
    # 几何分布：连输次数 G ~ Geom(0.5) on {0, 1, 2, ...}
    losses = rng.geometric(0.5, size=n_bet_trials) - 1
    # 有限本金结果
    payoff_cap = np.where(losses < K_cap, 1.0, -float(bankroll))
    # 对比不同连输上限 K = 1..10 的实测累计胜率与破产损失幅度
    ks_cap = np.arange(1, 11)
    p_win_k = 1.0 - 2.0 ** (-ks_cap)
    loss_k = (2.0 ** ks_cap) - 1.0

    ax_r = ax.twinx()
    l1 = ax.plot(ks_cap, p_win_k * 100, "o-", color=PALETTE["blue"], lw=2.3, ms=5.5,
                 label=r"单局赢 $+1$ 元概率 $1 - 2^{-K}$（趋近 100%！）")
    l2 = ax_r.semilogy(ks_cap, loss_k, "s--", color=PALETTE["red"], lw=2.3, ms=5.5,
                       label=r"破产惨亏额 $2^K - 1$（指数爆炸！）")

    ax_r.annotate(
        f"有限本金 $B=63$ ($K=6$) 模拟 {n_bet_trials} 局：\n"
        f"• 胜率 {np.mean(payoff_cap > 0)*100:.2f}%（理论 98.44%）\n"
        f"• 破产亏 $-63$ 元，实测均值 = {np.mean(payoff_cap):+.4f} 元！\n"
        "→ 有界停时护栏下，任何倍投期望严格为 0！",
        xy=(6, 63.0), xytext=(4.5, 4.2), fontsize=7.9, fontweight="bold",
        color=PALETTE["dark"], zorder=12,
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.2),
        bbox=dict(boxstyle="round,pad=0.28", fc="#fef2f2", ec=PALETTE["red"], alpha=0.97)
    )
    ax.set_xlim(0.8, 10.3); ax.set_ylim(45, 104)
    ax_r.set_ylim(0.8, 2500)
    ax.set_xlabel(r"允许最大连输加倍次数 $K$（所需本金 $B = 2^K - 1$）")
    ax.set_ylabel(r"赢 $+1$ 元的胜率（%）", color=PALETTE["blue"])
    ax_r.set_ylabel(r"爆仓单次亏损额 $2^K - 1$（对数）", color=PALETTE["red"])
    ax.set_title(r"(b) 揭秘倍投法骗局：胜率趋 100% 与亏损 $2^K$ 精确抵消（$\mathbb{E}=0$）")
    lines_all = l1 + l2
    ax.legend(lines_all, [l.get_label() for l in lines_all], loc="lower right", fontsize=7.7, framealpha=0.95)

    # ---------- (c) Pólya 罐子红球比例鞅 M_n 轨道收敛 + 终点 Beta(2, 2) ----------
    ax = axes[1, 0]
    r0, b0 = 2, 2
    n_polya_steps = 400
    ts_polya = np.arange(n_polya_steps + 1)
    for idx_p in range(12):
        r_cur, tot = r0, r0 + b0
        props = np.empty(n_polya_steps + 1)
        props[0] = r_cur / tot
        for t in range(1, n_polya_steps + 1):
            if rng.random() < r_cur / tot:
                r_cur += 1
            tot += 1
            props[t] = r_cur / tot
        lbl = r"Pólya 罐子红球比例 $M_n$（12 条轨道）" if idx_p == 0 else None
        ax.plot(ts_polya, props, lw=1.45, alpha=0.78, label=lbl)

    ax.axhline(0.5, color=PALETTE["dark"], lw=1.4, ls="--", label=r"初值均值 $\mathbb{E}[M_n] \equiv 0.5$")

    # 向量化模拟 15,000 个罐子的终点分布，用内嵌小图对比 Beta(2, 2)
    r_vec = np.full(N_MC_POLYA, r0, dtype=np.float64)
    tot_v = float(r0 + b0)
    for _ in range(n_polya_steps):
        draw_red = rng.random(N_MC_POLYA) < (r_vec / tot_v)
        r_vec += draw_red
        tot_v += 1.0
    m_end = r_vec / tot_v

    inset = ax.inset_axes([0.55, 0.52, 0.42, 0.42])
    xg_b = np.linspace(0.0, 1.0, 200)
    inset.hist(m_end, bins=32, range=(0.0, 1.0), density=True, color=PALETTE["teal"], alpha=0.45, edgecolor="white", lw=0.4)
    inset.plot(xg_b, stats.beta.pdf(xg_b, r0, b0), color=PALETTE["red"], lw=2.0, label=r"$\mathrm{Beta}(2,2)$")
    inset.set_title(r"终点 $M_\infty$ 分布", fontsize=8.0, fontweight="bold")
    inset.tick_params(labelsize=7.0)
    inset.legend(loc="upper right", fontsize=6.8, framealpha=0.9)

    ax.set_xlim(0, n_polya_steps); ax.set_ylim(-0.02, 1.04)
    ax.set_xlabel(r"抽球放回加倍步数 $n$")
    ax.set_ylabel(r"红球比例 $M_n = R_n / (r_0 + b_0 + n)$")
    ax.set_title(r"(c) Doob 鞅收敛：Pólya 罐子每条轨道 a.s. 锁死各自随机极限 $M_\infty$")
    ax.legend(loc="lower left", fontsize=7.8, framealpha=0.95)

    # ---------- (d) 非负乘积鞅 M_n = prod Y_k (a.s. -> 0 但 E[M_n] == 1) ----------
    ax = axes[1, 1]
    ns_m = np.arange(0, 26)
    p_survive = 2.0 ** (-ns_m)
    peak_val = 2.0 ** ns_m
    exp_val = np.ones_like(ns_m, dtype=float)

    ax.semilogy(ns_m, peak_val, "s--", color=PALETTE["red"], lw=2.2, ms=4.8,
                label=r"幸存唯一峰振幅 $2^n$（指数暴涨！）")
    ax.semilogy(ns_m, exp_val, "-", color=PALETTE["dark"], lw=2.4,
                label=r"全局期望 $\mathbb{E}[M_n] = 2^{-n}\cdot 2^n \equiv 1$")
    ax.semilogy(ns_m, p_survive, "o-", color=PALETTE["blue"], lw=2.3, ms=4.8,
                label=r"非零存活概率 $P(M_n > 0) = 2^{-n} \to 0$")

    ax.annotate(
        r"惊人反例（非一致可积鞅）：" + "\n"
        r"• $M_n \geq 0$ 是非负鞅 $\Rightarrow M_n \to 0$（a.s.）！" + "\n"
        r"• 但全部期望 $1$ 都藏进概率 $2^{-n}$ 的 $2^n$ 尖峰中，" + "\n"
        r"  导致 $\mathbb{E}[M_\infty] = 0 \neq 1 = \lim \mathbb{E}[M_n]$（不 $L^1$ 收敛）！",
        xy=(15, 2.0**(-15)), xytext=(1.2, 2e-6), fontsize=7.9, fontweight="bold", color=PALETTE["blue"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.2),
        bbox=dict(boxstyle="round,pad=0.26", fc="#eff6ff", ec=PALETTE["blue"], alpha=0.95)
    )
    ax.set_xlim(0, 25); ax.set_ylim(2e-8, 1e8)
    ax.set_xlabel(r"步数 $n$")
    ax.set_ylabel(r"概率 / 振幅 / 期望（对数坐标）")
    ax.set_title(r"(d) 鞅收敛陷阱：$M_n = \prod Y_k$ 几乎必然归零却永不 $L^1$ 收敛")
    ax.legend(loc="upper left", fontsize=7.8, framealpha=0.95)

    plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch40_martingales_and_optional_stopping.png")
    plt.close(fig)


def make_figure_2(rng: np.random.Generator) -> None:
    """绘制配图 2：相依鞅 Azuma-Hoeffding、Doob 极大值界、ABRACADABRA 鞅与 Pólya 集中护栏。"""
    apply_style()
    fig, axes = plt.subplots(2, 2, figsize=(14.4, 10.6))
    fig.suptitle("Ch 40 核心直觉（二）：Azuma-Hoeffding 相依集中、Doob 极大值与模式停时鞅",
                 fontsize=14.5, fontweight="bold", y=0.985)

    # ---------- (a) 强相依鞅差分 vs Azuma-Hoeffding 上界 ----------
    ax = axes[0, 0]
    # 构造强路径相依、非马尔可夫鞅：
    # 给定过去路径 M_{k-1}：若 M_{k-1} >= 0，下步取 +1(概率 1/4) 或 -1/3(概率 3/4)（零均值，宽度 4/3，|D_k| <= 1）；
    # 若 M_{k-1} < 0，下步取 -1(概率 1/4) 或 +1/3(概率 3/4)（零均值，宽度 4/3，|D_k| <= 1）！
    # 每步增量长度 b_k - a_k = 4/3 (随机区间 [A_k, B_k] 宽度恒定 4/3！)
    M_cur = np.zeros(N_MC_AZUMA, dtype=np.float64)
    M_max = np.zeros(N_MC_AZUMA, dtype=np.float64)
    for _ in range(N_AZUMA_STEPS):
        u = rng.random(N_MC_AZUMA)
        pos_mask = M_cur >= 0.0
        D_k = np.where(
            pos_mask,
            np.where(u < 0.25, 1.0, -1.0 / 3.0),
            np.where(u < 0.25, -1.0, 1.0 / 3.0),
        )
        M_cur += D_k
        M_max = np.maximum(M_max, M_cur)

    t_grid = np.linspace(1.0, 26.0, 120)
    p_end = np.array([np.mean(M_cur >= tv) for tv in t_grid])
    p_max = np.array([np.mean(M_max >= tv) for tv in t_grid])
    # 精确宽度 w_k = 4/3 => sum w_k^2 = N * (16/9), Azuma 单边界 exp(-2 t^2 / sum w_k^2)
    azuma_exact = np.exp(-2.0 * (t_grid ** 2) / (N_AZUMA_STEPS * (4.0 / 3.0) ** 2))
    # 粗略对称界 |D_k| <= 1 => exp(-t^2 / (2 N))
    azuma_sym = np.exp(-(t_grid ** 2) / (2.0 * N_AZUMA_STEPS))

    ax.semilogy(t_grid, azuma_sym, "--", color=PALETTE["red"], lw=2.0,
                label=r"对称 Azuma 界 $\exp\!\left(-\frac{t^2}{2n}\right)$（$|D_k|\leq 1$）")
    ax.semilogy(t_grid, azuma_exact, "-.", color=PALETTE["orange"], lw=2.3,
                label=r"精确区间宽 Azuma 界 $\exp\!\left(-\frac{2t^2}{n(4/3)^2}\right)$")
    ax.semilogy(t_grid[p_max > 0], p_max[p_max > 0], "-", color=PALETTE["blue"], lw=2.3,
                label=r"实测运行最大值尾概率 $P(\max_{k\leq n} M_k \geq t)$")
    ax.semilogy(t_grid[p_end > 0], p_end[p_end > 0], ":", color=PALETTE["green"], lw=2.4,
                label=r"实测终点尾概率 $P(M_n \geq t)$")

    ax.annotate(
        r"强相依变幅鞅（每步分布随 $M_{k-1}$ 符号翻转）" + "\n"
        r"不仅终点 $M_n$，连整条轨迹最大值 $\max M_k$" + "\n"
        r"都被 Azuma-Hoeffding 牢牢压在指数护栏之下！",
        xy=(14.0, float(azuma_exact[np.argmin(np.abs(t_grid - 14.0))])), xytext=(1.6, 4e-4),
        fontsize=7.9, fontweight="bold", color=PALETTE["dark"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["orange"], lw=1.2),
        bbox=dict(boxstyle="round,pad=0.26", fc="#fff7ed", ec=PALETTE["orange"], alpha=0.95)
    )
    ax.set_xlim(1.0, 26.0); ax.set_ylim(3e-5, 1.4)
    ax.set_xlabel(r"偏差阈值 $t$（$n=80$ 步相依鞅）")
    ax.set_ylabel(r"尾概率（对数坐标）")
    ax.set_title(r"(a) Azuma-Hoeffding：强相依鞅终点与运行最大值同享指数集中")
    ax.legend(loc="upper right", fontsize=7.5, framealpha=0.95)

    # ---------- (b) Doob/Kolmogorov 极大值不等式 vs 指数 Doob-Azuma ----------
    ax = axes[0, 1]
    N_rw = 100
    steps_rw = rng.choice(np.array([-1.0, 1.0]), size=(N_MC_AZUMA, N_rw))
    S_paths = np.cumsum(steps_rw, axis=1)
    S_abs_max = np.max(np.abs(S_paths), axis=1)
    S_abs_end = np.abs(S_paths[:, -1])

    tg_rw = np.linspace(5.0, 42.0, 100)
    p_rw_max = np.array([np.mean(S_abs_max >= tv) for tv in tg_rw])
    p_rw_end = np.array([np.mean(S_abs_end >= tv) for tv in tg_rw])
    kolm_bound = np.minimum(1.0, N_rw / (tg_rw ** 2))
    doob_azuma = np.minimum(1.0, 2.0 * np.exp(-(tg_rw ** 2) / (2.0 * N_rw)))

    ax.semilogy(tg_rw, kolm_bound, "--", color=PALETTE["purple"], lw=2.2,
                label=r"Doob / Kolmogorov 界 $\frac{\mathrm{Var}(S_n)}{t^2} = \frac{n}{t^2}$")
    ax.semilogy(tg_rw, doob_azuma, "-.", color=PALETTE["red"], lw=2.3,
                label=r"指数 Doob-Azuma 最大值界 $2e^{-t^2/(2n)}$")
    ax.semilogy(tg_rw[p_rw_max > 0], p_rw_max[p_rw_max > 0], "-", color=PALETTE["blue"], lw=2.3,
                label=r"实测轨道最大值 $P(\max_{k\leq 100}|S_k| \geq t)$")
    ax.semilogy(tg_rw[p_rw_end > 0], p_rw_end[p_rw_end > 0], ":", color=PALETTE["teal"], lw=2.2,
                label=r"实测终点 $P(|S_{100}| \geq t)$（反射原理约半数）")
    ax.set_xlim(5.0, 42.0); ax.set_ylim(5e-5, 1.5)
    ax.set_xlabel(r"偏离阈值 $t$（对称随机游走 $n=100$ 步）")
    ax.set_ylabel(r"超越概率（对数坐标）")
    ax.set_title(r"(b) Doob 极大值不等式：多项式 $n/t^2$ vs 指数下鞅 $2e^{-t^2/(2n)}$")
    ax.legend(loc="lower left", fontsize=7.6, framealpha=0.95)

    # ---------- (c) 例题 40.2 ABRACADABRA 鞅模式首中期望步数 ----------
    ax = axes[1, 0]
    pats = ["HT", "HH", "HTH", "HHH", "HTHT", "HHHH"]
    th_vals = [abracadabra_expected_time(p) for p in pats]
    mc_vals = [float(np.mean(simulate_pattern_hitting_time(rng, p, 12000))) for p in pats]

    xpos = np.arange(len(pats))
    w_bar = 0.36
    b1 = ax.bar(xpos - w_bar / 2, th_vals, width=w_bar, color=PALETTE["blue"], alpha=0.88,
                label=r"ABRACADABRA 鞅精确公式 $\sum_{k \in \mathcal{O}} 2^k$（前后缀匹配集）")
    b2 = ax.bar(xpos + w_bar / 2, mc_vals, width=w_bar, color=PALETTE["orange"], alpha=0.88,
                label=r"12,000 次独立硬币模拟样本均值")

    for xi, tv, mv in zip(xpos, th_vals, mc_vals):
        ax.text(xi - w_bar / 2, tv + 0.55, f"{tv}", ha="center", va="bottom", fontsize=8.5, fontweight="bold", color=PALETTE["blue"])
        ax.text(xi + w_bar / 2, mv + 0.55, f"{mv:.2f}", ha="center", va="bottom", fontsize=8.0, color=PALETTE["orange"])

    ax.annotate(
        "同长度模式为何期望步数大不同？\n"
        r"• “HT”无真自重叠 $\Rightarrow 2^2 = 4$" + "\n"
        r"• “HH”含长 1 自重叠“H” $\Rightarrow 2^2 + 2^1 = 6$" + "\n"
        r"• “HHHH”含长 1,2,3 全重叠 $\Rightarrow 2+4+8+16 = 30$！",
        xy=(1, 6.2), xytext=(0.12, 17.5), fontsize=7.9, fontweight="bold", color=PALETTE["dark"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["blue"], lw=1.2),
        bbox=dict(boxstyle="round,pad=0.28", fc="#eff6ff", ec=PALETTE["blue"], alpha=0.95)
    )
    ax.set_xticks(xpos); ax.set_xticklabels(pats, fontsize=10, fontweight="bold")
    ax.set_ylim(0, 35.5)
    ax.set_xlabel("目标硬币序列模式")
    ax.set_ylabel(r"首次出现期望步数 $\mathbb{E}[\tau]$")
    ax.set_title(r"(c) 例题 40.2 & 练习 4：公平赌场鞅 3 行秒算模式首次出现时间")
    ax.legend(loc="upper left", fontsize=7.7, framealpha=0.95)

    # ---------- (d) 例题 40.3(a) Pólya 罐子 (r0=b0=25) Azuma 集中护栏 ----------
    ax = axes[1, 1]
    r0_big, b0_big = 25, 25
    N0_big = r0_big + b0_big
    n_p_steps = 200
    ts_big = np.arange(n_p_steps + 1)

    # 模拟 8,000 条轨道算经验 99% 分位带，并画 10 条样本轨道
    n_big_mc = 8000
    R_hist = np.empty((n_big_mc, n_p_steps + 1), dtype=np.float64)
    r_c = np.full(n_big_mc, r0_big, dtype=np.float64)
    R_hist[:, 0] = r_c / N0_big
    for t in range(1, n_p_steps + 1):
        tot_prev = N0_big + t - 1
        r_c += (rng.random(n_big_mc) < (r_c / tot_prev))
        R_hist[:, t] = r_c / (N0_big + t)

    for j in range(10):
        lbl = r"样本轨道 $M_n$（$r_0=b_0=25$）" if j == 0 else None
        ax.plot(ts_big, R_hist[j], color=PALETTE["blue"], alpha=0.38, lw=1.2, label=lbl)

    q005 = np.quantile(R_hist, 0.005, axis=0)
    q995 = np.quantile(R_hist, 0.995, axis=0)
    ax.plot(ts_big, q995, color=PALETTE["green"], lw=2.2, label="实测 99% 双侧分位带")
    ax.plot(ts_big, q005, color=PALETTE["green"], lw=2.2)

    # 精确 Azuma-Hoeffding 99% 护栏：每步区间宽度为 1/(N0 + k)！
    # (因给定 M_{k-1}=p，下步在 [(N_prev*p)/(N_prev+1), (N_prev*p+1)/(N_prev+1)]，差值严格等于 1/(N0+k)！)
    # 故 P(|M_n - 0.5| >= t) <= 2 * exp(-2 t^2 / sum_{k=1}^n (N0 + k)^{-2}) <= 0.01
    # => t_99(n) = sqrt( 0.5 * sum_{k=1}^n (N0+k)^{-2} * ln(200) )
    ks_big = np.arange(1, n_p_steps + 1, dtype=np.float64)
    sum_w2 = np.concatenate([[0.0], np.cumsum((N0_big + ks_big) ** (-2.0))])
    t_azuma_99 = np.sqrt(0.5 * sum_w2 * np.log(200.0))
    ax.plot(ts_big, 0.5 + t_azuma_99, "--", color=PALETTE["red"], lw=2.3,
            label=r"Azuma 99% 护栏（精确步宽 $w_k=\frac{1}{50+k}$）")
    ax.plot(ts_big, 0.5 - t_azuma_99, "--", color=PALETTE["red"], lw=2.3)
    ax.fill_between(ts_big, 0.5 - t_azuma_99, 0.5 + t_azuma_99, color=PALETTE["red"], alpha=0.07)

    # 标出无穷步渐近护栏极限 sqrt(0.5 * (1/50) * ln(200))
    lim_az = np.sqrt(0.5 * (1.0 / N0_big) * np.log(200.0))
    ax.annotate(
        r"惊人推论：因 $\sum_{k=1}^\infty \frac{1}{(50+k)^2} < \frac{1}{50} < \infty$" + "\n"
        rf"哪怕抽无穷多次，Azuma 仍将 $M_\infty$ 锁死在 $0.5 \pm {lim_az:.3f}$ 内！",
        xy=(160, 0.5 + t_azuma_99[160]), xytext=(36, 0.80), fontsize=7.8, fontweight="bold", color=PALETTE["red"],
        arrowprops=dict(arrowstyle="->", color=PALETTE["red"], lw=1.2),
        bbox=dict(boxstyle="round,pad=0.26", fc="#fef2f2", ec=PALETTE["red"], alpha=0.95)
    )
    ax.set_xlim(0, n_p_steps); ax.set_ylim(0.14, 0.94)
    ax.set_xlabel(r"抽球步数 $n$")
    ax.set_ylabel(r"红球比例 $M_n$")
    ax.set_title(r"(d) 例题 40.3(a)：强相依 Pólya 罐子的 Azuma-Hoeffding 永久集中带")
    ax.legend(loc="lower right", fontsize=7.6, framealpha=0.95)

    plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    save_fig(fig, "ch40_azuma_hoeffding_and_doob_ineq.png")
    plt.close(fig)


def main() -> None:
    rng = np.random.default_rng(SEED)
    verify_symbolic_and_numeric(rng)
    make_figure_1(rng)
    make_figure_2(rng)
    print("Ch 40 全部符号校验、数值检验与高清配图生成完毕！")


if __name__ == "__main__":
    main()
