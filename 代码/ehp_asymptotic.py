"""EHP 本原整数方向构造的严格渐近常数。

立方体构造（逐点误差引理已在研究日志阶段 1C 中封口）：
    m(L) ~ 4 L^3 / zeta(3)
    P(L) ~ I L^4 / (8 zeta(2) zeta(3)),  I = 66 - 2 pi^2
因此
    P(L) / m(L)^(4/3) -> c_cube
    c_cube = 3 (33 - pi^2) zeta(3)^(1/3) / (pi^2 2^(11/3)).

关键统一引理：若 Lambda 为 R^2 中协面积 R>0 的格，Q 为含单位圆盘的
二维凸体，则对 T>=2，
    #{w in Lambda intersect TQ: w 在 Lambda 中本原}
      = area(Q) T^2 / (zeta(2) R) + O(T perimeter(Q)/R + T).
证明只需按线性化后的水平整数行计数，再用 Mobius 反演；详见研究日志。
对立方体中心截面，perimeter(Q)<=2*pi*sqrt(3)，所以对所有本原 v 一致有
    #primitive = area(Q) L^2 / (zeta(2)|v|) + O(L/|v| + 1).

球构造（|v|<=L）给出更大的严格渐近比值。本脚本的输入方向模 ± 去重，
因此基础比值是射影方向版本：
    c_ball_RP2 = (3^7 zeta(3) / (2^7 pi^4))^(1/3)
               = 0.5951888450924668...
把每个方向同时换成球面上的 p、-p，点数与正交对数分别变为 2r、4P，
故真正球面点集版本的构造比值为
    c_ball_S2 = 2^(2/3) c_ball_RP2
              = (3^7 zeta(3) / (2^5 pi^4))^(1/3)
              = 0.9448033988195195...

本脚本只依赖 Python 标准库。数值区间由已知的 pi、zeta(3) 十进制
包围值构造，所有区间运算均使用精确有理数。
"""

import argparse
import json
import math
from decimal import Decimal, localcontext
from fractions import Fraction


# 已知常数的严格十进制包围值；最后一位分别向下、向上取整。
PI_LO = Fraction(
    "3.14159265358979323846264338327950288419716939937510"
)
PI_HI = Fraction(
    "3.14159265358979323846264338327950288419716939937511"
)
ZETA3_LO = Fraction(
    "1.20205690315959428539973816151144999076498629234050"
)
ZETA3_HI = Fraction(
    "1.20205690315959428539973816151144999076498629234051"
)


def mobius_sieve(n):
    """返回 0..n 的 Möbius 函数值。"""
    mu = [1] * (n + 1)
    is_prime = [True] * (n + 1)
    if n >= 0:
        mu[0] = 0
    for p in range(2, n + 1):
        if is_prime[p]:
            for k in range(p, n + 1, p):
                is_prime[k] = False
                mu[k] = -mu[k]
            p2 = p * p
            for k in range(p2, n + 1, p2):
                mu[k] = 0
    return mu


def primitive_signed_count(L):
    """[-L,L]^3 中非零本原整数向量的个数（不模 ±）。"""
    if L < 1:
        return 0
    mu = mobius_sieve(L)
    # 每个 (2 floor(L/d)+1)^3 都包含零向量，其总贡献为 sum mu(d)，需扣除。
    return sum(mu[d] * ((2 * (L // d) + 1) ** 3 - 1) for d in range(1, L + 1))


def primitive_direction_count(L):
    """模 ± 后的本原方向数 m(L)。"""
    return primitive_signed_count(L) // 2


def integer_cube_root(n):
    """非负整数 n 的整数立方根 floor(n^(1/3))。"""
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 2) // 3)
    while True:
        y = (2 * x + n // (x * x)) // 3
        if y >= x:
            break
        x = y
    while (x + 1) ** 3 <= n:
        x += 1
    while x ** 3 > n:
        x -= 1
    return x


def rational_cube_root_bounds(value, digits=60):
    """正有理数的立方根区间，端点为十进制有理数。"""
    if value <= 0:
        raise ValueError("value 必须为正")
    scale = 10 ** digits
    numerator = value.numerator * scale ** 3
    denominator = value.denominator
    k = integer_cube_root(numerator // denominator)

    def cmp_cube(j):
        return j ** 3 * denominator - numerator

    while cmp_cube(k) > 0:
        k -= 1
    while cmp_cube(k + 1) <= 0:
        k += 1

    lower = Fraction(k, scale)
    upper = Fraction(k if cmp_cube(k) == 0 else k + 1, scale)
    return lower, upper


def exact_constant_bounds():
    """返回 I 和立方体构造常数 c_cube 的严格有理数包围区间。"""
    i_lo = 66 - 2 * PI_HI ** 2
    i_hi = 66 - 2 * PI_LO ** 2

    zeta_lo, _ = rational_cube_root_bounds(ZETA3_LO)
    _, zeta_hi = rational_cube_root_bounds(ZETA3_HI)

    # 2^(11/3) = 8 * 2^(2/3) = 8 * cuberoot(4)。
    pow2_lo, pow2_hi = rational_cube_root_bounds(Fraction(4))
    pow2_lo *= 8
    pow2_hi *= 8

    # 33-pi^2 > 0，故 c 随 pi 递减、随 zeta(3)^(1/3) 递增。
    c_lo = 3 * (33 - PI_HI ** 2) * zeta_lo / (PI_HI ** 2 * pow2_hi)
    c_hi = 3 * (33 - PI_LO ** 2) * zeta_hi / (PI_LO ** 2 * pow2_lo)
    return (i_lo, i_hi), (c_lo, c_hi)


def uniform_lattice_audit():
    """核对统一误差引理的几何常数与求和无量纲性。

    这不是自然语言证明的替代品；它把证明中使用的唯一非有理常数
    2*pi*sqrt(3) 替换为严格有理上界 11，并输出汇总误差阶。
    """
    # pi < 22/7，故 (2*pi*sqrt(3))^2 < 3*(44/7)^2 < 121。
    assert PI_HI < Fraction(22, 7)
    assert 3 * 44 ** 2 < 121 * 7 ** 2
    return {
        "status": "PROVED_IN_RESEARCH_LOG",
        "section_perimeter": "P([-1,1]^3 intersect u^perp) <= 2*pi*sqrt(3) < 11",
        "section_perimeter_rational_upper_bound": 11,
        "primitive_count_error": "O(L/|v| + 1)",
        "summed_error": "O(L * sum_{|v|_infinity<=L} 1/|v| + O(L^3)) = O(L^3)",
        "note": "代码核对常数与误差阶；完整证明见研究日志阶段 1C。",
    }


def ball_constant_bounds(sphere_antipodal=False):
    """返回球构造渐近比值的严格有理数包围区间。

    sphere_antipodal=False 是射影方向版本；True 是对径倍增后的球面点集版本。
    """
    denominator_power = 5 if sphere_antipodal else 7
    value_lo = Fraction(3 ** 7, 2 ** denominator_power) * ZETA3_LO / PI_HI ** 4
    value_hi = Fraction(3 ** 7, 2 ** denominator_power) * ZETA3_HI / PI_LO ** 4
    c_lo, _ = rational_cube_root_bounds(value_lo)
    _, c_hi = rational_cube_root_bounds(value_hi)
    return c_lo, c_hi


def fraction_decimal(value, digits=55):
    """把有理数格式化为固定小数位字符串。"""
    with localcontext() as ctx:
        ctx.prec = digits + 20
        return format(Decimal(value.numerator) / Decimal(value.denominator), f".{digits}f")


def adaptive_simpson(func, a, b, tol=1e-13, max_depth=30):
    """自适应 Simpson 求积，用于独立核对解析积分。"""
    fa, fb = func(a), func(b)
    mid = (a + b) / 2
    fm = func(mid)
    whole = (b - a) * (fa + 4 * fm + fb) / 6

    def recurse(a, b, fa, fm, fb, whole, tol, depth):
        mid = (a + b) / 2
        left_mid = (a + mid) / 2
        right_mid = (mid + b) / 2
        flm, frm = func(left_mid), func(right_mid)
        left = (mid - a) * (fa + 4 * flm + fm) / 6
        right = (b - mid) * (fm + 4 * frm + fb) / 6
        delta = left + right - whole
        if depth == 0 or abs(delta) <= 15 * tol:
            return left + right + delta / 15
        return (
            recurse(a, mid, fa, flm, fm, left, tol / 2, depth - 1)
            + recurse(mid, b, fm, frm, fb, right, tol / 2, depth - 1)
        )

    return recurse(a, b, fa, fm, fb, whole, tol, max_depth)


def integral_numeric_check():
    """用一维数值积分独立核对 I = 66 - 2 pi^2。"""
    def integrand(s):
        if s == 1.0:
            return 3.5
        return (
            1
            + 4 * s
            - 3 / (2 * s)
            + ((1 - s) ** 2 / s) * (math.log1p(-s) - math.log(s))
        )

    tail = adaptive_simpson(integrand, 0.5, 1.0)
    return 24 * (1 + tail)


def asymptotic_predictions(L, shape="cube"):
    """返回 m(L)、P(L) 的首项预测和比值极限（浮点展示值）。"""
    zeta2 = math.pi ** 2 / 6
    zeta3 = 1.2020569031595942854
    if shape == "ball":
        m_coefficient = 2 * math.pi / (3 * zeta3)
        p_coefficient = 2 * math.pi ** 2 / (8 * zeta2 * zeta3)
        ratio = (3 ** 7 * zeta3 / (2 ** 7 * math.pi ** 4)) ** (1 / 3)
    elif shape == "cube":
        integral = 66 - 2 * math.pi ** 2
        m_coefficient = 4 / zeta3
        p_coefficient = integral / (8 * zeta2 * zeta3)
        ratio = 3 * (33 - math.pi ** 2) * zeta3 ** (1 / 3) / (
            math.pi ** 2 * 2 ** (11 / 3)
        )
    else:
        raise ValueError("shape 必须为 cube 或 ball")
    return {
        "L": L,
        "version": "projective_directions",
        "m_leading": m_coefficient * L ** 3,
        "P_leading": p_coefficient * L ** 4,
        "ratio_limit": ratio,
        "sphere_antipodal": {
            "version": "sphere_points_all_directions_doubled",
            "m_leading": 2 * m_coefficient * L ** 3,
            "P_leading": 4 * p_coefficient * L ** 4,
            "ratio_limit": 2 ** (2 / 3) * ratio,
            "ratio_limit_cubed": "2^2 * projective_ratio_limit_cubed",
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true")
    parser.add_argument("--check-lattice", action="store_true", help="核对统一本原格点误差引理的常数账本")
    parser.add_argument("--check-counts", action="store_true")
    parser.add_argument("--Ls", type=int, nargs="*", default=[4, 6, 8, 10, 12, 14, 16, 18, 20])
    args = parser.parse_args()

    (i_lo, i_hi), (c_lo, c_hi) = exact_constant_bounds()
    ball_lo, ball_hi = ball_constant_bounds()
    sphere_ball_lo, sphere_ball_hi = ball_constant_bounds(sphere_antipodal=True)
    i_numeric = integral_numeric_check()
    i_exact = 66 - 2 * math.pi ** 2

    payload = {
        "lattice_error_lemma": uniform_lattice_audit(),
        "projective_direction_theorem": {
            "status": "PROVED",
            "version": "projective_directions_modulo_antipodes",
            "m_asymptotic": "2 pi L^3 / (3 zeta(3))",
            "P_asymptotic": "2 pi^2 L^4 / (8 zeta(2) zeta(3))",
            "ratio_limit": "(3^7 zeta(3) / (2^7 pi^4))^(1/3)",
            "ratio_limit_numeric": 0.5951888450924668,
        },
        "sphere_antipodal_theorem": {
            "status": "PROVED",
            "version": "sphere_points_with_every_direction_doubled",
            "m_asymptotic": "4 pi L^3 / (3 zeta(3))",
            "P_asymptotic": "2 pi^2 L^4 / (2 zeta(2) zeta(3))",
            "ratio_limit": "(3^7 zeta(3) / (2^5 pi^4))^(1/3)",
            "ratio_limit_cubed": "3^7 zeta(3) / (2^5 pi^4)",
            "ratio_limit_numeric": 0.9448033988195195,
            "relation": "2^(2/3) times the projective-direction construction ratio",
        },
        "ball_theorem": {
            "status": "PROVED",
            "compatibility_alias_for": "projective_direction_theorem",
            "version": "projective_directions_modulo_antipodes",
            "m_asymptotic": "2 pi L^3 / (3 zeta(3))",
            "P_asymptotic": "2 pi^2 L^4 / (8 zeta(2) zeta(3))",
            "ratio_limit": "(3^7 zeta(3) / (2^7 pi^4))^(1/3)",
        },
        "cube_theorem": {
            "status": "PROVED",
            "dependency": "二维统一本原格点误差引理（阶段 1C）",
            "m_asymptotic": "4 L^3 / zeta(3)",
            "P_asymptotic": "(66 - 2 pi^2) L^4 / (8 zeta(2) zeta(3))",
            "ratio_limit": "3 (33 - pi^2) zeta(3)^(1/3) / (pi^2 2^(11/3))",
        },
        "I": {
            "exact": "66 - 2 pi^2",
            "lower": fraction_decimal(i_lo),
            "upper": fraction_decimal(i_hi),
            "numeric_check": i_numeric,
            "float_exact": i_exact,
        },
        "cube_constant_bounds": {
            "lower": fraction_decimal(c_lo),
            "upper": fraction_decimal(c_hi),
            "float_exact": 3 * (33 - math.pi ** 2) * 1.2020569031595942854 ** (1 / 3)
            / (math.pi ** 2 * 2 ** (11 / 3)),
        },
        "ball": {
            "version": "projective_directions",
            "lower": fraction_decimal(ball_lo),
            "upper": fraction_decimal(ball_hi),
            "float_exact": (3 ** 7 * 1.2020569031595942854 / (2 ** 7 * math.pi ** 4)) ** (1 / 3),
        },
        "sphere_ball_antipodal": {
            "version": "sphere_points_all_directions_doubled",
            "lower": fraction_decimal(sphere_ball_lo),
            "upper": fraction_decimal(sphere_ball_hi),
            "float_exact": (3 ** 7 * 1.2020569031595942854 / (2 ** 5 * math.pi ** 4)) ** (1 / 3),
        },
        "cube_predictions": [asymptotic_predictions(L) for L in args.Ls],
        "ball_predictions": [asymptotic_predictions(L, shape="ball") for L in args.Ls],
    }

    if args.check_counts:
        from ehp_probe import primitive_symmetric_box

        checks = []
        for L in args.Ls:
            exact = len(primitive_symmetric_box(L))
            formula = primitive_direction_count(L)
            checks.append({"L": L, "exact": exact, "mobius": formula, "equal": exact == formula})
        payload["count_checks"] = checks

    if args.json:
        print(json.dumps(payload, ensure_ascii=False, indent=2))
        return

    print("EHP 球构造（PROVED，当前优先路线）：")
    print("  射影方向版本（输入模 ± 去重）：")
    print(f"    c_ball_RP2 严格区间: [{fraction_decimal(ball_lo)}, {fraction_decimal(ball_hi)}]")
    print("  球面点集版本（每个方向同时取 p、-p）：")
    print(f"    c_ball_S2 严格区间: [{fraction_decimal(sphere_ball_lo)}, {fraction_decimal(sphere_ball_hi)}]")
    print("\nEHP 立方体构造（PROVED，统一误差引理见阶段 1C）：")
    print("  I = 66 - 2*pi^2")
    print(f"  I 严格区间: [{fraction_decimal(i_lo)}, {fraction_decimal(i_hi)}]")
    print(f"  数值积分核对: {i_numeric:.15f}")
    print(f"  c_cube 严格区间: [{fraction_decimal(c_lo)}, {fraction_decimal(c_hi)}]")
    print("\n球构造首项预测（有限 L 仍有低阶误差）：")
    for row in payload["ball_predictions"]:
        print(
            f"  L={row['L']:2d}  m(L)~{row['m_leading']:.3f}  "
            f"P(L)~{row['P_leading']:.3f}  ratio->{row['ratio_limit']:.12f}"
        )

    if args.check_lattice:
        audit = uniform_lattice_audit()
        print("\n统一本原格点误差引理常数账本：")
        print(f"  状态: {audit['status']}")
        print(f"  截面周长: {audit['section_perimeter']}")
        print(f"  逐点误差: {audit['primitive_count_error']}")
        print(f"  汇总误差: {audit['summed_error']}")

    if args.check_counts:
        print("\nMöbius 计数核对：")
        for row in payload["count_checks"]:
            print(
                f"  L={row['L']:2d}  exact={row['exact']:6d}  "
                f"mobius={row['mobius']:6d}  equal={row['equal']}"
            )
        if not all(row["equal"] for row in payload["count_checks"]):
            raise SystemExit("计数核对失败")


if __name__ == "__main__":
    main()
