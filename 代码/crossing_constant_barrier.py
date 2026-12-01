#!/usr/bin/env python3
"""阶段 14：improved crossing lemma 路线的定量可行性判定（本次自查）。

问题：能否对 Class A 绘图（路径共线、每对极线至多一个交点）证明
      cr(G) >= c E^3/m^2 且 c > 25/687，从而把射影常数压到 beta <= 0.6？

结论：不能。四条严格结论（全部为本次自查，非文献定理）：

(14.1) 概率 crossing lemma 通式。若线性界 cr(G) >= A e - B n 对 e >= t n 成立，
       则随机顶点抽样给出 cr(G) >= [4A^3/(27B^2)] e^3/n^2，最优阈值 t = 3B/(2A)。
       验证：A=1,B=3 -> 4/243；A=1,B=5/2 -> 16/675；
             A=5,B=203/9 -> 1500/41209 ≈ 25/687，t=203/30=6.7667（复现 BK 的 6.77）。

(14.2) 结构条件本身不足。仅"路径共线 + 每对支撑直线至多一个交点"允许 r 条
       互不相交路径的并（森林），其 cr(G)=0，故任何 c>0 的通用下界都不成立。
       正 crossing 常数必须依赖自极性导致的"点多极线共享顶点"。

(14.3) 等价性与数量级障碍。Class A 上
       cr >= c E^3/m^2  <=>  beta <= (1/(16c))^(1/3) + o(1)。
       目标 beta <= 0.6 需 c >= 1/(16*0.6^3) = 125/432 = 0.289352。
       普适 crossing constant <= 1/8（K_n, Harary-Hill）=> beta >= 0.793701；
       midrange constant <= 0.09（Toth 综述上界）=> beta >= 0.885549。
       两者都远达不到 0.6。已知 Class A 构造绘图 c_eff = 1/(16*beta_EHP^3)
       = 0.296426，只比 0.289352 高约 2.4%。

(14.4) 决定性结构壁垒。Class A 的"路径共线"只保证存在一棵生成森林使
       交叉受控；但 cr(G) 是 ALL 绘图上的最小值，最小绘图不继承共线结构，
       无法把森林密度界 A=1,B=1 套到 cr(G)。即便能套用，最乐观 c=4/27
       也只给 beta<=0.75。真正需要的是：证明 Class A 的 cr(G) 常数超过
       通用 midrange 上界 0.09（达 0.289），这等于先证明 beta<=0.6 本身，
       且被通用构造上界 1/8（对应 beta>=0.794）从下方阻挡。故该路线循环。

用法：
  python3 代码/crossing_constant_barrier.py
  python3 代码/crossing_constant_barrier.py --json
"""

import argparse
import json
from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 40


def D(x):
    return Decimal(x.numerator) / Decimal(x.denominator)


def probabilistic_constant(A, B):
    """线性界 cr >= A e - B n 的抽样通式常数 4A^3/(27B^2)。"""
    A, B = Fraction(A), Fraction(B)
    return Fraction(4 * A**3, 27 * B**2)


def optimal_threshold(A, B):
    """最优抽样保持概率对应的 e/n 阈值 t = 3B/(2A)。"""
    A, B = Fraction(A), Fraction(B)
    return Fraction(3 * B, 2 * A)


def beta_upper_from_c(c):
    """beta <= (1/(16c))^(1/3)。"""
    c = Fraction(c)
    return (D(1) / (16 * D(c))) ** (D(1) / D(3))


def c_needed_for_beta(beta):
    """beta <= B 所需的 c = 1/(16 B^3)。"""
    beta = Fraction(beta)
    return Fraction(1, 16 * beta**3)


def c_eff_construction(beta):
    """构造的 c_eff = 1/(16 beta^3)（alpha=1 极限）。"""
    beta = Fraction(beta)
    return Fraction(1, 16 * beta**3)


def forest_counterexample(r, k):
    """r 条互不相交、每条 k 点的共线路径：m=rk, E=r(k-1), cr=0。

    绘图交叉数 K=C(r,2)（每对直线的交点落在路径跨度内），但抽象图是森林，
    cr(G)=0。说明"路径共线+每对至多一个交点"不蕴含任何正 crossing 下界。
    """
    m = r * k
    E = r * (k - 1)
    K = r * (r - 1) // 2
    cyclomatic = E - m + r  # = 0
    assert cyclomatic == 0, "该构造必须是森林"
    return {
        "r": r,
        "k": k,
        "m": m,
        "E": E,
        "drawing_crossings_K": K,
        "cr_G": 0,
        "cyclomatic_number": cyclomatic,
        "crossing_ratio_cr_m2_over_E3": 0.0,
        "note": "cr(G)=0 => 任何 c>0 的 cr>=c E^3/m^2 均被违反",
    }


def collect():
    rows = []
    for name, A, B in (
        ("planar", 1, 3),
        ("bipartite_planar", 1, 2),
        ("K4free_planar", 1, Fraction(5, 2)),
        ("classA_forest_optimistic", 1, 1),
        ("BK2024", 5, Fraction(203, 9)),
    ):
        c = probabilistic_constant(A, B)
        rows.append({
            "density_bound": name,
            "A": str(A),
            "B": str(B),
            "c_exact": f"{c.numerator}/{c.denominator}",
            "c_decimal": str(D(c)),
            "optimal_t": str(optimal_threshold(A, B)),
            "beta_upper": str(beta_upper_from_c(c)),
        })
    return rows


def self_test():
    # (14.1) 复现 BK
    c_bk = probabilistic_constant(5, Fraction(203, 9))
    # 公式给 1500/41209 = 1/27.4727...；BK 摘要写 c>1/27.48，
    # 项目用保守有理值 25/687 = 1/27.48（略小）。两者同量级、公式略强。
    assert abs(D(c_bk) - D(Fraction(25, 687))) < Decimal("0.00002")
    assert optimal_threshold(5, Fraction(203, 9)) == Fraction(203, 30)
    assert probabilistic_constant(1, 3) == Fraction(4, 243)
    assert probabilistic_constant(1, Fraction(5, 2)) == Fraction(16, 675)

    # (14.2) 反例：森林
    ex = forest_counterexample(5, 20)
    assert ex["cr_G"] == 0 and ex["cyclomatic_number"] == 0

    # (14.3) 数量级
    c_need = c_needed_for_beta(Fraction(3, 5))
    assert c_need == Fraction(125, 432)
    beta_ehp = Fraction(595188845, 10**9)
    c_ehp = c_eff_construction(beta_ehp)
    assert c_ehp > c_need
    assert c_ehp < Fraction(3, 10)
    beta_from_18 = beta_upper_from_c(Fraction(1, 8))
    beta_from_009 = beta_upper_from_c(Fraction(9, 100))
    assert beta_from_18 > Decimal("0.79")
    assert beta_from_009 > Decimal("0.88")
    assert c_need > Fraction(1, 8) and c_need > Fraction(9, 100)

    # (14.4) 结构壁垒：即使最乐观森林密度 A=1,B=1，也不够
    c_forest = probabilistic_constant(1, 1)
    assert c_forest == Fraction(4, 27)
    beta_forest = beta_upper_from_c(c_forest)
    assert beta_forest > Decimal("0.74") and beta_forest < Decimal("0.76")
    assert c_forest < c_need  # 0.148 < 0.289

    return {
        "14_1_probabilistic_constants": collect(),
        "14_2_structure_insufficient": ex,
        "14_3_scale_barrier": {
            "c_needed_for_beta_0_6": {
                "exact": f"{c_need.numerator}/{c_need.denominator}",
                "decimal": str(D(c_need)),
            },
            "beta_upper_if_c_1_8": str(beta_from_18),
            "beta_upper_if_c_0_09": str(beta_from_009),
            "EHP_c_eff": {
                "exact": f"{c_ehp.numerator}/{c_ehp.denominator}",
                "decimal": str(D(c_ehp)),
            },
            "EHP_margin_over_0_6": str(D(c_ehp) - D(c_need)),
            "verdict": (
                "improved crossing lemma is EQUIVALENT to beta upper bound; "
                "universal constants (1/8, 0.09) force beta>=0.79, far above 0.6"
            ),
        },
        "14_4_structural_barrier": {
            "classA_forest_optimistic_c": f"{c_forest.numerator}/{c_forest.denominator}",
            "classA_forest_optimistic_c_decimal": str(D(c_forest)),
            "beta_upper_even_if_forest": str(beta_forest),
            "verdict": (
                "cr(G) minimizes over ALL drawings and does not inherit the "
                "collinear-path structure; even optimistic forest density gives "
                "only c=4/27 (beta<=0.75), below needed 125/432; route is circular"
            ),
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    data = self_test()
    if args.json:
        print(json.dumps(data, indent=2, ensure_ascii=False))
        return
    print("(14.1) 概率 crossing lemma 通式 c = 4A^3/(27B^2):")
    for r in data["14_1_probabilistic_constants"]:
        print(f"  {r['density_bound']:24s} c={r['c_exact']:14s} = {r['c_decimal'][:12]} "
              f"  t*={r['optimal_t']:8s}  => beta<={r['beta_upper'][:10]}")
    ex = data["14_2_structure_insufficient"]
    print("(14.2) 非自极反例: r=%d k=%d m=%d E=%d K=%d 但 cr(G)=0, cycle=%d"
          % (ex["r"], ex["k"], ex["m"], ex["E"], ex["drawing_crossings_K"],
             ex["cyclomatic_number"]))
    b = data["14_3_scale_barrier"]
    print("(14.3) 数量级障碍:")
    print(f"  beta<=0.6 需 c >= {b['c_needed_for_beta_0_6']['exact']} "
          f"= {b['c_needed_for_beta_0_6']['decimal'][:12]}")
    print(f"  c=1/8    => beta >= {b['beta_upper_if_c_1_8'][:12]}")
    print(f"  c=0.09   => beta >= {b['beta_upper_if_c_0_09'][:12]}")
    print(f"  EHP c_eff = {b['EHP_c_eff']['decimal'][:12]} "
          f"(超出 0.6 阈值仅 {b['EHP_margin_over_0_6'][:10]})")
    print("  判定:", b["verdict"])
    f = data["14_4_structural_barrier"]
    print("(14.4) 结构壁垒:")
    print(f"  最乐观 Class A 森林密度 c={f['classA_forest_optimistic_c']} "
          f"= {f['classA_forest_optimistic_c_decimal'][:12]} "
          f"=> beta<={f['beta_upper_even_if_forest'][:12]}")
    print("  判定:", f["verdict"])


if __name__ == "__main__":
    main()
