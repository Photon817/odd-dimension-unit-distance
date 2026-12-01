"""EHP 构造的凸体形状探针（当前为数值测量，不是最优性证明）。

对中心对称长方体 K=[-a,a]×[-b,b]×[-c,c]，本脚本用 QMC 估计
    C(K) = 2^(4/3) zeta(3)^(1/3) I(K) / (8 zeta(2) Vol(K)^(4/3)),
其中 I(K)=∫_K A_K(x)/|x| dx。因子 2^(4/3) 来自模 ± 后的
m(K_L) ~ Vol(K)L^3/(2 zeta(3))。立方体公式值与 ehp_asymptotic.py 的严格值一致；
其统一逐点误差引理已封口。一般凸体的逐点公式仍要求额外截面周长控制。
"""

import argparse
import json
import math

import numpy as np
from scipy.stats import qmc


ZETA2 = math.pi ** 2 / 6
ZETA3 = 1.2020569031595942854
CUBE_EXACT = 3 * (33 - math.pi ** 2) * ZETA3 ** (1 / 3) / (
    math.pi ** 2 * 2 ** (11 / 3)
)
BALL_EXACT = (3 ** 7 * ZETA3 / (2 ** 7 * math.pi ** 4)) ** (1 / 3)
NORMALIZATION_FACTOR = 2 ** (4 / 3)


def cube_section_fraction(vectors):
    """向量 x 的 A_cube(x/|x|)/|x|；输入不必归一化。"""
    u = np.sort(np.abs(vectors), axis=1)[:, ::-1]
    a, b, c = u.T
    out = np.empty_like(a)
    rectangle = a >= b + c
    out[rectangle] = 4 / a[rectangle]
    hexagon = ~rectangle
    out[hexagon] = (
        4 - (a[hexagon] + b[hexagon] - c[hexagon]) ** 2
        / (a[hexagon] * b[hexagon])
    ) / c[hexagon]
    return out


def box_constant_qmc(a, b, c, power=18, seed=0):
    """用 Sobol 点估计长方体构造的渐近比值。"""
    if min(a, b, c) <= 0:
        raise ValueError("长方体半边长必须为正")
    sample = qmc.Sobol(3, scramble=True, seed=seed).random_base2(power) * 2 - 1
    # x = D y，且 A_K(x)/|x| = abc * F_cube(Dx)，故 Dx = D^2 y。
    scaled = sample * np.array([a * a, b * b, c * c])
    fraction = cube_section_fraction(scaled)

    # dx = abc dy。
    abc = a * b * c
    integral = (abc ** 2) * 8 * float(fraction.mean())
    volume = 8 * abc
    constant = (
        NORMALIZATION_FACTOR
        * integral
        * ZETA3 ** (1 / 3)
        / (8 * ZETA2 * volume ** (4 / 3))
    )
    standard_error = (
        abc ** 2
        * 8
        * float(fraction.std(ddof=1))
        / math.sqrt(len(fraction))
        * NORMALIZATION_FACTOR
        * ZETA3 ** (1 / 3)
        / (8 * ZETA2 * volume ** (4 / 3))
    )
    return {
        "sides": [a, b, c],
        "constant": constant,
        "qmc_standard_error": standard_error,
        "integral": integral,
        "volume": volume,
    }


def optimize_boxes(power=16, seed=0, maxiter=35):
    """在固定体积 abc=1 的长方体族中做数值搜索。"""
    from scipy.optimize import differential_evolution

    cache = {}

    def objective(x):
        key = tuple(np.round(x, 12))
        if key not in cache:
            a, b = np.exp(x)
            c = 1 / (a * b)
            cache[key] = box_constant_qmc(a, b, c, power=power, seed=seed)["constant"]
        return -cache[key]

    result = differential_evolution(
        objective,
        bounds=[(-1.5, 1.5), (-1.5, 1.5)],
        seed=seed,
        popsize=8,
        maxiter=maxiter,
        polish=True,
        updating="immediate",
        workers=1,
    )
    a, b = np.exp(result.x)
    c = 1 / (a * b)
    return result, box_constant_qmc(a, b, c, power=power + 2, seed=seed + 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--power", type=int, default=18)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--optimize", action="store_true")
    parser.add_argument("--maxiter", type=int, default=35)
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()

    cube = box_constant_qmc(1, 1, 1, power=args.power, seed=args.seed)
    payload = {
        "status": "MEASURED",
        "ball": {"status": "PROVED", "value": BALL_EXACT},
        "cube_theorem": {
            "status": "PROVED",
            "value": CUBE_EXACT,
        },
        "cube_qmc": cube,
        "note": "QMC 误差是统计误差估计，不是严格区间证书。",
    }

    if args.optimize:
        result, best = optimize_boxes(
            power=min(args.power, 16),
            seed=args.seed,
            maxiter=args.maxiter,
        )
        payload["optimization"] = {
            "success": bool(result.success),
            "message": str(result.message),
            "evaluations": int(result.nfev),
            "best": best,
        }

    if args.json:
        print(json.dumps(payload, ensure_ascii=False, indent=2))
    else:
        print("形状探针状态：MEASURED（数值搜索，不构成最优性证明）")
        print(f"球严格值    : {BALL_EXACT:.12f}")
        print(f"立方体严格值: {CUBE_EXACT:.12f}")
        print(
            f"立方体 QMC : {cube['constant']:.12f} "
            f"± {cube['qmc_standard_error']:.2e}"
        )
        if args.optimize:
            best = payload["optimization"]["best"]
            print(
                "长方体搜索最佳: "
                f"{best['constant']:.12f} ± {best['qmc_standard_error']:.2e} "
                f"at {best['sides']}"
            )


if __name__ == "__main__":
    main()
