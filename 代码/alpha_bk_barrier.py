"""阶段 12 核验：BK crossing lemma 对交叉占比 alpha 的强制下界。

结论（证伪 alpha<=1-eps 路线）：
  alpha = K / C(r,2) >= (25/687) E^3 / (m^2 C(r,2))
        -> (400/687) beta^3 / rho^2 ,   rho = r/m.
故 beta -> beta_max = (687/400)^(1/3) 时 alpha -> 1；
任何固定的 alpha <= 1-eps 都与近极值前提矛盾。

用法：
  python3 代码/alpha_bk_barrier.py
"""

import argparse
import json
from fractions import Fraction
from pathlib import Path

BK = Fraction(25, 687)          # Buchinger-Kaufmann constant
BETA_MAX_CUBED = Fraction(687, 400)
ASYMP_COEFF = Fraction(400, 687)  # = 1 / BETA_MAX_CUBED


def finite_alpha_lower_bound(edges, m, r):
    """alpha >= (25/687) E^3 / (m^2 C(r,2))，精确有理数。"""
    if r < 2 or edges <= 0:
        return Fraction(0)
    return BK * Fraction(edges ** 3, m * m * r * (r - 1) // 2)


def asymptotic_alpha_lower_bound(beta, rho):
    """(400/687) beta^3 / rho^2，beta/rho 为有限小数时精确。"""
    return ASYMP_COEFF * Fraction(beta) ** 3 / Fraction(rho) ** 2


def near_extremal_verdict(delta, eps):
    """beta >= beta_max (1-delta) 时 alpha >= (1-delta)^3；返回是否与 alpha<=1-eps 矛盾。"""
    lower = (1 - Fraction(delta)) ** 3
    return {"alpha_lower": float(lower), "alpha_upper_claim": 1 - eps,
            "contradiction": lower > 1 - Fraction(eps)}


def self_test():
    # L=16 已保存数据
    data_path = Path(__file__).resolve().parent.parent / "数据" / "ehp_affine_ball_L16.json"
    with data_path.open(encoding="utf-8") as handle:
        row = json.load(handle)[0]
    m, r, edges = row["m"], row["r"], row["E"]
    alpha_measured = row["alpha"]["mean"]
    lower = finite_alpha_lower_bound(edges, m, r)
    assert float(lower) < alpha_measured, (float(lower), alpha_measured)

    # 近极值：beta = beta_max(1-delta) 的下界随 delta->0 趋于 1
    assert near_extremal_verdict(0.001, 0.01)["contradiction"]
    assert not near_extremal_verdict(0.01, 0.01)["contradiction"]
    return {
        "L16_alpha_measured": alpha_measured,
        "L16_alpha_bk_lower": float(lower),
        "L16_ratio_lower_over_measured": float(lower) / alpha_measured,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()

    checks = self_test()
    verdicts = [
        near_extremal_verdict(d, 0.01) for d in (0.0, 0.001, 0.005, 0.01)
    ]
    payload = {
        "bk_constant": str(BK),
        "beta_max_cubed": str(BETA_MAX_CUBED),
        "checks": checks,
        "near_extremal_eps_0.01": verdicts,
        "verdict": (
            "REFUTED: alpha<=1-eps cannot hold on near-extremal sequences "
            "with beta -> beta_max; BK forces alpha -> 1 there."
        ),
    }
    if args.json:
        print(json.dumps(payload, indent=2, ensure_ascii=False))
        return
    print("BK 下界核验：L=16 实测 alpha=%.6f，下界=%.6f" % (
        checks["L16_alpha_measured"], checks["L16_alpha_bk_lower"]))
    for delta, item in zip((0.0, 0.001, 0.005, 0.01), verdicts):
        print("  beta=beta_max*(1-%.3f): alpha>=%.6f, alpha<=0.99 %s" % (
            delta, item["alpha_lower"],
            "矛盾" if item["contradiction"] else "不矛盾"))
    print(payload["verdict"])


if __name__ == "__main__":
    main()
