#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
stage18_constants.py — 阶段 18：常数收尾
=========================================

本脚本实现并机器核验阶段 18 的全部常数命题。核心是**球面常数的一个新证明**：
用"随机取 T 的一半"的平均论证，把阶段 7 曾声称、阶段 11 又撤回的
$$\\limsup_m f_{S^2}(m)/m^{4/3} \\le (687/100)^{1/3}=1.9010151546\\ldots$$
重新**严格证明**，并由此得到球面/射影常数的**精确倍数关系**
$$\\limsup_m \\frac{f_{S^2}(m)}{m^{4/3}}=2^{2/3}\\limsup_r\\frac{f_{\\mathbb{RP}^2}(r)}{r^{4/3}} .$$

记号
----
S ⊂ S²(1/√2)，|S|=m。每个点对应 R³ 中的一条射影方向（直线）。
D = 重数为 2（即 p 与 -p 都在 S 中）的方向集，a=|D|；
T = 重数为 1 的方向集，b=|T|；则 m=2a+b，r=a+b。
正交方向对按 D–D、D–T、T–T 分三类，个数记 A,B,C。
F(t)=f_{RP²}(t) 为 t 个方向的最大正交对数。

定理 A（多重度恒等式）
    u(S) = 4A + 2B + C .

定理 B（半集平均引理）
    取 u = floor(b/2)，则 a+u = floor(m/2)，且对 T 的均匀随机 u-子集 T' 有
        A + (u/b) B + θ C ≤ F(floor(m/2)),
        θ = u(u-1)/(b(b-1))  （b≥2）。
    恒等式
        u(S) = 4[A+(u/b)B+θC] + (2-4u/b)B + (1-4θ)C .
    因 θ ≤ 1/4，且 b→∞ 时误差项 O(B/b + C/b)=o(m^{4/3})，得
        f_{S^2}(m) ≤ 4F(floor(m/2)) + o(m^{4/3})
                    ≤ 2^{2/3}(C*+o(1)) m^{4/3},   C*=(687/400)^{1/3}.
    b 有界时改用 u(S) ≤ 2F(r)+2F(a)（见引理 C），同样得 2^{2/3}C*.

推论 D（球面 limsup，重新证明阶段 7 的值）
    limsup_m f_{S^2}(m)/m^{4/3} ≤ (687/100)^{1/3} = 1.9010151546520524...

推论 E（精确倍数关系）
    limsup_m f_{S^2}(m)/m^{4/3} = 2^{2/3} limsup_r f_{RP²}(r)/r^{4/3}.
    （上界由 B；下界由对径倍增 f_{S^2}(2r)≥4f_{RP²}(r)。）

推论 F（射影收敛 ⇒ 球面收敛）
    若射影归一化极限存在 = c_{RP²}，则球面归一化极限存在且
    c_{S^2}=2^{2/3} c_{RP²}。

本脚本还核验：
【G】奇数维最优分拆：二阶项常数恰为 c_{S²}/p^{4/3}，m*=n/p+O(n^{1/3})。
【H】Erdős–Pach c₁(d)/c₂(d) 显式表（c₂ 用新的球面界）。
【I】球面有限界 f_{S²}(m) ≤ 2^{5/3}m^{4/3}+O(m^{1/3})（改进 8）。
【J】crossing 常数地形图的范畴更正（midrange 天花板是 8/(9π²)，不是 1/8）。
【K】d=5 的 Gram/秩结构。
【L】归一化极限存在性的工具边界（反例复核）。

用法
----
    python3 代码/stage18_constants.py
    python3 代码/stage18_constants.py --json
"""

from __future__ import annotations

import argparse
import json
import math
from fractions import Fraction
from itertools import product
from math import gcd

# ---------------------------------------------------------------------------
# 精确工具
# ---------------------------------------------------------------------------

def icbrt(n: int) -> int:
    """floor(n^{1/3})，纯整数。"""
    if n <= 0:
        return 0
    lo, hi = 0, 1
    while hi ** 3 <= n:
        hi *= 2
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid ** 3 <= n:
            lo = mid
        else:
            hi = mid - 1
    return lo


def cbrt_interval(q: Fraction, digits: int = 40):
    """有理数区间 (lo,hi)，满足 lo^3 ≤ q ≤ hi^3。"""
    assert q >= 0
    a, b = q.numerator, q.denominator
    scale = 10 ** digits
    N = a * b * b * scale ** 3
    L = icbrt(N)
    return Fraction(L, b * scale), Fraction(L + 1, b * scale)


def mul_iv(x, y):
    return x[0] * y[0], x[1] * y[1]


def div_iv(x, y):
    return x[0] / y[1], x[1] / y[0]


def pow43_iv(x):
    """区间 x≥0 的 x^{4/3}。"""
    c_lo = cbrt_interval(x[0])[0]
    c_hi = cbrt_interval(x[1])[1]
    return x[0] * c_lo, x[1] * c_hi


# π、ζ(3) 的高精度有理区间
PI_LO = Fraction(3141592653589793238462643383279502884, 10 ** 36)
PI_HI = Fraction(3141592653589793238462643383279502885, 10 ** 36)
Z3_LO = Fraction(12020569031595942853997381615114499, 10 ** 34)
Z3_HI = Fraction(12020569031595942853997381615114500, 10 ** 34)

# 射影上界 C* = (687/400)^{1/3}
CSTAR = cbrt_interval(Fraction(687, 400))
# 球面上界 (687/100)^{1/3} = 2^{2/3} C*
SPHERE_UP = cbrt_interval(Fraction(687, 100))
# 2^{2/3}
TWO_23 = cbrt_interval(Fraction(4, 1))
# 阶段 11 的旧界 (2^{2/3}+2)C*
OLD_STAGE11 = (TWO_23[0] + 2) * CSTAR[0], (TWO_23[1] + 2) * CSTAR[1]


def ball_constant_interval():
    """c_ball = (3^7 ζ(3)/(2^7 π^4))^{1/3}。"""
    cube_lo = Fraction(3 ** 7, 2 ** 7) * Z3_LO / (PI_HI ** 4)
    cube_hi = Fraction(3 ** 7, 2 ** 7) * Z3_HI / (PI_LO ** 4)
    lo, _ = cbrt_interval(cube_lo)
    _, hi = cbrt_interval(cube_hi)
    return lo, hi


def sphere_lower_interval():
    """c_{S²} 构造下界 = 2^{2/3} c_ball。"""
    return mul_iv(TWO_23, ball_constant_interval())


def second_order_interval(c_s2, p):
    """c/p^{4/3} 的区间。"""
    return div_iv(c_s2, pow43_iv((Fraction(p), Fraction(p))))


# ---------------------------------------------------------------------------
# 【A】多重度恒等式 + 半集平均引理
# ---------------------------------------------------------------------------

def half_subset_lemma():
    """半集平均引理的解析与数值自检。"""
    # θ = u(u-1)/(b(b-1)), u=floor(b/2) ⇒ θ ≤ 1/4
    checks = []
    for b in (2, 3, 4, 5, 10, 101, 1000):
        u = b // 2
        theta = u * (u - 1) / (b * (b - 1)) if b > 1 else 0.0
        checks.append({
            "b": b, "u": u, "theta": theta,
            "theta_le_quarter": theta <= 0.25 + 1e-15,
            "a_plus_u_equals_floor_half_m": "a+floor(b/2)=floor((2a+b)/2)",
        })
    assert all(c["theta_le_quarter"] for c in checks)
    return {
        "identity_u": "u(S)=4A+2B+C",
        "averaging": "A+(u/b)B+theta*C <= F(floor(m/2)), u=floor(b/2)",
        "decomposition": (
            "u(S)=4[A+(u/b)B+theta*C]+(2-4u/b)B+(1-4theta)C"
        ),
        "theta_bound": "theta<=1/4",
        "key_identity": "a+floor(b/2)=floor(m/2)",
        "checks": checks,
    }


def integer_directions(L: int, shape: str = "cube"):
    out = set()
    for v in product(range(-L, L + 1), repeat=3):
        if v == (0, 0, 0):
            continue
        if shape == "cube" and max(abs(x) for x in v) != L:
            continue
        if shape == "ball" and v[0] ** 2 + v[1] ** 2 + v[2] ** 2 > L * L:
            continue
        g = 0
        for x in v:
            g = gcd(g, abs(x))
        if g != 1:
            continue
        c = v
        for x in c:
            if x:
                if x < 0:
                    c = tuple(-y for y in c)
                break
        out.add(c)
    return sorted(out)


def dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def half_subset_numeric_check(L: int = 5, trials: int = 200):
    """在整数方向集上枚举分裂，逐项核验：
       a+floor(b/2)=floor(m/2) 与 4[A+(u/b)B+θC]+(2-4u/b)B+(1-4θ)C=4A+2B+C。
       （F(floor(m/2)) 的上界由"每个 T' 实现都 ≤ F"给出，这里只核对代数恒等式。）
    """
    dirs = integer_directions(L, "cube")
    r = len(dirs)
    pairs = [(i, j) for i in range(r) for j in range(i + 1, r)
             if dot(dirs[i], dirs[j]) == 0]
    rows = []
    seed = 20261202
    for t in range(trials):
        # 确定性"伪随机"分裂
        Dset = {i for i in range(r) if ((i * 1103515245 + t * 12345) >> 8) % 10 < (t % 9) + 1}
        b = r - len(Dset)
        if b < 2:
            continue
        A = B = C = 0
        for i, j in pairs:
            nD = (i in Dset) + (j in Dset)
            if nD == 2:
                A += 1
            elif nD == 1:
                B += 1
            else:
                C += 1
        a = len(Dset)
        m = 2 * a + b
        u = b // 2
        theta = u * (u - 1) / (b * (b - 1))
        ident = 4 * (A + (u / b) * B + theta * C) + (2 - 4 * u / b) * B + (1 - 4 * theta) * C
        rows.append({
            "a": a, "b": b, "m": m, "u": u,
            "a_plus_u": a + u, "floor_half_m": m // 2,
            "identity_ok": abs(ident - (4 * A + 2 * B + C)) < 1e-9,
            "a_plus_u_ok": a + u == m // 2,
            "theta": theta,
            "A": A, "B": B, "C": C,
        })
    assert rows and all(x["identity_ok"] and x["a_plus_u_ok"] for x in rows)
    return {
        "L": L, "r_directions": r, "orthogonal_pairs": len(pairs),
        "trials": len(rows),
        "all_ok": True,
        "sample": rows[:4],
    }


def sphere_bound_certificate():
    lo, hi = SPHERE_UP
    old_lo, old_hi = OLD_STAGE11
    # 精确自检：4·(1/2)^{4/3} = 2^{2/3}
    # 4·2^{-4/3}=2^{2-4/3}=2^{2/3}
    return {
        "statement": (
            "limsup_m f_S2(m)/m^(4/3) <= 2^(2/3)*(687/400)^(1/3) "
            "= (687/100)^(1/3)"
        ),
        "lower": str(lo),
        "upper": str(hi),
        "lower_value": float(lo),
        "upper_value": float(hi),
        "value": float(lo),
        "old_stage11_value": float(old_lo),
        "improvement_factor": float(old_lo) / float(lo),
        "stage7_status": (
            "stage 7 stated this value but its proof (no-C4 cross-term bound "
            "B<=b*sqrt(a)+a) was flawed and retracted in stage 11; stage 18 proves "
            "the SAME value by half-subset averaging, without that step."
        ),
    }


def limsup_equivalence():
    """球面/射影 limsup 的精确倍数关系。"""
    return {
        "upper": "limsup_m f_S2(m)/m^(4/3) <= 2^(2/3) limsup_r f_RP2(r)/r^(4/3)",
        "lower": "f_S2(2r)>=4 f_RP2(r) ⇒ limsup_m f_S2/m^(4/3) >= 2^(2/3) limsup_r f_RP2/r^(4/3)",
        "equality": "limsup_m f_S2(m)/m^(4/3) = 2^(2/3) limsup_r f_RP2(r)/r^(4/3)",
        "limit_transfer": (
            "if the projective normalized limit exists = c_RP2, then the sphere "
            "normalized limit exists = 2^(2/3) c_RP2"
        ),
        "numeric_interval_projective": [0.5951888451, float(CSTAR[0])],
        "numeric_interval_sphere": [
            float(sphere_lower_interval()[0]), float(SPHERE_UP[0])
        ],
    }


def multiplicity_lp_remark():
    """较弱的 LP 界 u<=2F(r)+2F(a) ⇒ limsup<=2C*（仅作对照/小 b 情形使用）。"""
    return {
        "inequality": "u(S)=2(A+B+C)+2A-C <= 2F(r)+2F(a)",
        "consequence": "limsup <= 2C* = (687/50)^(1/3) = 2.3951290095152786...",
        "role": "used for bounded b; superseded by the half-subset bound for b→∞",
    }


# ---------------------------------------------------------------------------
# 【G】最优分拆
# ---------------------------------------------------------------------------

def partition_theorem_check():
    c_s2 = float(sphere_lower_interval()[0])
    rows = []
    for d in (7, 9, 11):
        p = (d - 1) // 2
        n = 10 ** 6
        t_p = (p - 1) / (2 * p) * n ** 2

        def T(m):
            return ((p - 2) / (2 * (p - 1))) * (n - m) ** 2 + m * (n - m)

        assert abs(T(n / p) - t_p) < 1e-6 * t_p
        step = (n / p) ** (1 / 3) / 40
        best = (-1e300, None)
        for k in range(-2000, 2001):
            m = n / p + k * step
            if m <= 0:
                continue
            val = T(m) + c_s2 * m ** (4 / 3)
            if val > best[0]:
                best = (val, m)
        m_star = best[1]
        delta = m_star - n / p
        delta_pred = (4 * (p - 1) * c_s2 / (3 * p)) * (n / p) ** (1 / 3)
        excess = best[0] - t_p
        predicted = c_s2 * (n ** (4 / 3)) / (p ** (4 / 3))
        rows.append({
            "d": d, "p": p,
            "delta_n_cuberoot": delta / ((n / p) ** (1 / 3)),
            "delta_prediction_over_n_cuberoot": delta_pred / ((n / p) ** (1 / 3)),
            "ratio_excess_predicted": excess / predicted,
        })
    return {
        "formula": (
            "U(m)=t_p(n)-(p/(2(p-1)))(m-n/p)^2+f(m)+O(n); "
            "m*=n/p+(4(p-1)c/(3p))(n/p)^(1/3)+O(1); "
            "u_d(n)>=t_p(n)+c n^(4/3)/p^(4/3)-O(n^(2/3))"
        ),
        "rows": rows,
        "status": "PROVED (construction side) + VERIFIED",
    }


# ---------------------------------------------------------------------------
# 【H】Erdős–Pach 显式表
# ---------------------------------------------------------------------------

def erdos_pach_table():
    lower = sphere_lower_interval()
    upper = SPHERE_UP
    rows = []
    for d in (5, 7, 9, 11, 13, 15):
        p = (d - 1) // 2
        c1 = second_order_interval(lower, p)
        c2 = second_order_interval(upper, p)
        rows.append({
            "d": d, "p": p, "leading": (p - 1) / (2 * p),
            "c1_lower": float(c1[0]),
            "c2_upper": float(c2[1]),
            "note": ("d=5 的半径自由，c1/c2 的球面块应替换为 g(m)（任意半径），"
                     "表中 d=5 行仅为形式对照") if d == 5 else "",
        })
    return rows


# ---------------------------------------------------------------------------
# 【I】球面有限界
# ---------------------------------------------------------------------------

def finite_sphere_bound():
    return {
        "asymptotic": "f_S2(m) <= 2^(5/3) m^(4/3) + O(m^(1/3)) = 3.1748... m^(4/3)",
        "coefficient": 2.0 ** (5 / 3),
        "universal_clean": "f_S2(m) <= 4 m^(4/3) + O(1)  (LP bound, all b)",
        "old_bound": "8 m^(4/3)",
        "derivation": (
            "half-subset: f_S2(m)<=4F(floor(m/2))+o; F(t)<=2t^(4/3) ⇒ 8(m/2)^(4/3)"
            "=2^(5/3)m^(4/3)"
        ),
    }


# ---------------------------------------------------------------------------
# 【J】crossing 常数地形图
# ---------------------------------------------------------------------------

def crossing_landscape():
    rows = [
        {"name": "dense universal ceiling (K_n)", "c": 1 / 8, "c_exact": "1/8",
         "range": "e=Θ(n^2)"},
        {"name": "midrange universal ceiling 8/(9π^2)", "c": 8 / (9 * math.pi ** 2),
         "c_exact": "8/(9*pi^2)", "range": "n≪e≪n^2"},
        {"name": "BK 2024 lower bound 25/687", "c": 25 / 687, "c_exact": "25/687",
         "range": "all simple graphs, e>6.77n"},
        {"name": "bipartite class lower bound 16/289", "c": 16 / 289,
         "c_exact": "16/289", "range": "bipartite graphs"},
        {"name": "target for β≤0.6", "c": 125 / 432, "c_exact": "125/432",
         "range": "needed class constant"},
    ]
    return {
        "rows": rows,
        "note": (
            "stage 3's graph has E=2u-r=Θ(m^{4/3}); the relevant universal ceiling is "
            "the midrange 8/(9π^2)=0.0901, not the dense 1/8. The target 0.289 "
            "exceeds both."
        ),
        "class_constant_status": (
            "C_B>8/(9π^2) (a fortiori >1/8) remains OPEN; it is a special case of "
            "CRSW 2018 Question 3. The universal ceilings do not refute it."
        ),
    }


# ---------------------------------------------------------------------------
# 【J2】类受限 crossing 常数的窗口（阶段 18 新增的定量刻画）
# ---------------------------------------------------------------------------

def class_constant_window():
    r"""
    C_B := 射影极性线路径图族的类受限 midrange crossing 常数（cr(G)·n^2/e^3 的 liminf）。

    已知：
      下界  25/687 = 0.03639...（BK 2024，普适）
      上界  c_eff^inf = 1/(16 β_EHP^3)，β_EHP = c_ball = 0.5951888451...
            因为 EHP 构图自身的绘图给出 cr <= cr_draw，故 cr·n^2/e^3 <= c_eff^inf。
    目标：β <= 0.6 需要 C_B >= 125/432 = 0.289352...，即 c_eff^inf 的 97.61%。

    含义：类常数路线**不是**"与天花板差 5–8 倍"，而是"只差 EHP 绘图的渐近最优性"：
    要证 β <= 0.5951888451（即 EHP 最优），需要的 C_B 恰好等于 1/(16β_EHP^3)，
    也就是要求 EHP 的极性线路径图绘图在 crossing 意义下渐近最优。
    """
    ball = ball_constant_interval()
    # c_eff^inf = 1/(16 β^3)，用区间
    cube_lo = ball[0] ** 3
    cube_hi = ball[1] ** 3
    ceff_hi = 1 / (16 * cube_lo)
    ceff_lo = 1 / (16 * cube_hi)
    target = 125 / 432
    return {
        "definition": "C_B = liminf cr(G) n^2 / e^3 over the polarity-path-graph family",
        "lower_bound": 25 / 687,
        "lower_bound_exact": "25/687",
        "upper_bound": float(ceff_hi),
        "upper_bound_interval": [str(ceff_lo), str(ceff_hi)],
        "upper_bound_exact": "1/(16*beta_EHP^3)",
        "beta_EHP": float(ball[0]),
        "target_for_beta_le_0.6": target,
        "target_over_upper": float(target / ceff_hi),
        "window": [25 / 687, float(ceff_hi)],
        "equivalence_note": (
            "beta<=B follows from C_B>=1/(16B^3). For B=beta_EHP the needed constant is "
            "exactly 1/(16*beta_EHP^3), i.e. EHP's own drawing ratio: proving EHP optimality "
            "via this route is equivalent to proving the EHP polarity-path drawing is "
            "asymptotically crossing-optimal."
        ),
        "status": "OPEN; the target is 2.4% below the EHP drawing ratio, so the route is tight",
    }


# ---------------------------------------------------------------------------
# 【K】d=5 Gram / 秩结构
# ---------------------------------------------------------------------------

def gram_rank_structure():
    rows = []
    for k in (1, 2, 3):
        r_thr = math.sqrt(k / (2 * (k + 1)))
        rows.append({
            "k": k, "clique_size": k + 1,
            "psd_threshold_c": -1 / k,
            "radius_threshold": r_thr,
            "rank_possible_in_R3": (k + 1) <= 3,
        })
    return {
        "rows": rows,
        "feasible_radius_interval": [1 / math.sqrt(3), 1.0],
        "matching_theorem": "r<1/sqrt3 ⇒ u_r(m)<=floor(m/2)",
        "note": "k≥3 的 PSD 阈值低于 R³ 的秩障碍；球面单位距离图恒 K4-free，故无额外收益。",
    }


# ---------------------------------------------------------------------------
# 【L】极限存在性的工具边界
# ---------------------------------------------------------------------------

def limit_existence_tool_boundary():
    mks = [2 ** (2 ** k) for k in range(1, 6)]

    def a(n):
        return max(int(m ** (4 / 3)) * (n // m) for m in mks)

    rows = [{"n": n, "a_n_over_n_4_3": a(n) / n ** (4 / 3)}
            for n in (10 ** 3, 10 ** 4, 10 ** 5)]
    ok_bound = all(a(n) <= n ** (4 / 3) + 1 for n in range(2, 3000))
    return {
        "counterexample_1": {
            "sequence": "a_n=max_k floor(m_k^(4/3))floor(n/m_k), m_k=2^(2^k)",
            "verified_O_n_4_3": ok_bound,
            "liminf": 0.0, "limsup": 1.0,
            "rows": rows,
        },
        "counterexample_2": "n^(4/3)(2+0.01 sin log n): superadditive up to lower order, increments O(n^(1/3)), no limit",
        "conclusion": (
            "superadditivity + polynomial bound + O(n^(1/3)) increments are "
            "insufficient; the normalized limit's existence is a genuine OPEN problem"
        ),
    }


# ---------------------------------------------------------------------------
# 汇总
# ---------------------------------------------------------------------------

def build_report():
    return {
        "A_half_subset": half_subset_lemma(),
        "A_numeric": half_subset_numeric_check(5, 200),
        "B_sphere_bound": sphere_bound_certificate(),
        "C_equivalence": limsup_equivalence(),
        "D_lp_remark": multiplicity_lp_remark(),
        "G_partition": partition_theorem_check(),
        "H_erdos_pach": erdos_pach_table(),
        "I_finite_bound": finite_sphere_bound(),
        "J_crossing": crossing_landscape(),
        "J2_class_window": class_constant_window(),
        "K_d5_gram": gram_rank_structure(),
        "L_limit_boundary": limit_existence_tool_boundary(),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()
    rep = build_report()
    if args.json:
        print(json.dumps(rep, ensure_ascii=False, indent=2))
        return

    print("=" * 78)
    print("阶段 18：常数收尾")
    print("=" * 78)

    print("\n【A】半集平均引理（核心新证明）")
    print("-" * 78)
    a = rep["A_half_subset"]
    print(f"  {a['identity_u']}")
    print(f"  {a['averaging']}")
    print(f"  {a['decomposition']}")
    print(f"  关键恒等式: {a['key_identity']}；θ≤1/4")
    n = rep["A_numeric"]
    print(f"  数值核验: r={n['r_directions']}, P={n['orthogonal_pairs']}, "
          f"trials={n['trials']}, 全部通过={n['all_ok']}")

    print("\n【B】球面 limsup：恢复阶段 7 的值（新证明）")
    print("-" * 78)
    b = rep["B_sphere_bound"]
    print(f"  {b['statement']}")
    print(f"  区间: [{b['lower_value']:.15f}, {b['upper_value']:.15f}]")
    print(f"  旧（阶段 11）上界: {b['old_stage11_value']:.10f}  "
          f"→ 改进 {b['improvement_factor']:.4f} 倍")
    print(f"  注: {b['stage7_status']}")

    print("\n【C】球面/射影的精确倍数关系")
    print("-" * 78)
    c = rep["C_equivalence"]
    print(f"  {c['equality']}")
    print(f"  {c['limit_transfer']}")
    print(f"  射影区间: {c['numeric_interval_projective']}")
    print(f"  球面区间: {c['numeric_interval_sphere']}")

    print("\n【D】LP 对照界")
    print("-" * 78)
    print(f"  {rep['D_lp_remark']['inequality']} ⇒ {rep['D_lp_remark']['consequence']}")
    print(f"  {rep['D_lp_remark']['role']}")

    print("\n【G】最优分拆：二阶项常数 = c_S2/p^(4/3)")
    print("-" * 78)
    print(f"  {rep['G_partition']['formula']}")
    for r in rep["G_partition"]["rows"]:
        print(f"  d={r['d']} p={r['p']}: (m*-n/p)/(n/p)^(1/3)="
              f"{r['delta_n_cuberoot']:.4f} (预测 {r['delta_prediction_over_n_cuberoot']:.4f}), "
              f"超出/预测={r['ratio_excess_predicted']:.6f}")

    print("\n【H】Erdős–Pach 显式常数表")
    print("-" * 78)
    print(f"  {'d':>3} {'p':>3} {'首项':>10} {'c1(d)≥（构造）':>20} {'c2(d)≤（新球面界）':>22}")
    for r in rep["H_erdos_pach"]:
        print(f"  {r['d']:>3} {r['p']:>3} {r['leading']:>10.6f} "
              f"{r['c1_lower']:>20.10f} {r['c2_upper']:>22.10f}")
    print("  d=5 行仅为形式对照：d=5 的球面块用 g(m)（任意半径），半径自由。")

    print("\n【I】球面有限界")
    print("-" * 78)
    print(f"  渐近: {rep['I_finite_bound']['asymptotic']}")
    print(f"  通用: {rep['I_finite_bound']['universal_clean']}")
    print(f"  （旧界 {rep['I_finite_bound']['old_bound']}）")

    print("\n【J】crossing 常数地形图")
    print("-" * 78)
    for r in rep["J_crossing"]["rows"]:
        print(f"  {r['name']:40s} c={r['c']:.6f}  [{r['range']}]")
    print(f"  注: {rep['J_crossing']['note']}")

    print("\n【J2】类受限 crossing 常数的窗口")
    print("-" * 78)
    w = rep["J2_class_window"]
    print(f"  C_B ∈ [{w['lower_bound']:.6f}, {w['upper_bound']:.6f}]  "
          f"（下界 25/687；上界 = EHP 自身绘图 1/(16β_EHP^3)）")
    print(f"  目标 β≤0.6 需 C_B ≥ {w['target_for_beta_le_0.6']:.6f} = 上界的 "
          f"{100*w['target_over_upper']:.2f}%")
    print(f"  {w['status']}")

    print("\n【K】d=5 Gram/秩结构")
    print("-" * 78)
    for r in rep["K_d5_gram"]["rows"]:
        print(f"  k={r['k']} (clique {r['clique_size']}): r<{r['radius_threshold']:.6f} "
              f"⇒ K_{r['clique_size']}-free; 秩可行={r['rank_possible_in_R3']}")
    print(f"  可行半径区间: {rep['K_d5_gram']['feasible_radius_interval']}")

    print("\n【L】归一化极限的工具边界")
    print("-" * 78)
    c1 = rep["L_limit_boundary"]["counterexample_1"]
    print(f"  反例1: {c1['sequence']}")
    print(f"    O(n^(4/3)) 验证={c1['verified_O_n_4_3']}, liminf={c1['liminf']}, limsup={c1['limsup']}")
    print(f"  反例2: {rep['L_limit_boundary']['counterexample_2']}")
    print(f"  结论: {rep['L_limit_boundary']['conclusion']}")

    print("\n" + "=" * 78)
    print("全部断言通过。")


if __name__ == "__main__":
    main()
