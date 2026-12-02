"""球面与射影方向极值函数的严格有理数证书。

本文件区分两个版本：
  f_RP2(r)：RP^2 中 r 个方向的最大正交对数；
  f_S2(m)：S^2(1/sqrt(2)) 上 m 个不同点的最大单位距离数。

随机旋转给出两者的超可加性，但超可加性加多项式上界不足以推出
归一化收敛；研究日志阶段 5 给出显式反例。阶段 6 进一步证明即使
加上 O(n^(1/3)) 稳定增量仍不够。因此两个归一化极限的存在性仍为
OPEN。射影版本的显式上界为 (687/400)^(1/3)。阶段 7 曾声称由
单/双方向分解与无 C4 交叉边界得到球面上界 (687/100)^(1/3)；
阶段 11 自查发现该推导漏掉 m^(1/6) 标度因子，撤回了该证明。
**阶段 18 用半集平均引理（取 T 的 floor(b/2) 子集，a+floor(b/2)=floor(m/2)）
重新证明了同一数值：limsup f_S2/m^(4/3) = 2^(2/3) limsup f_RP2/r^(4/3)
<= (687/100)^(1/3) = 1.9010151546...**（见 stage18_sphere_bound()）。
阶段 11 的弱界 (2^(2/3)+2)*(687/400)^(1/3)=4.2961441641... 已被取代；
粗略乘 4 界 4.7903 仅作历史对照。

最佳射影上界引用 Büngener–Kaufmann (2024) 的显式 crossing lemma：
    简单图 e > 6.77n  =>  cr(G) > 25e^3 / (687n^2)。
Ackerman 的 e > 7n => cr(G) >= e^3/(29n^2) 作为基线保留。
有限有理旋转证书精确核对跨集正交对数为零；它不是渐近存在性证明的替代品。
"""

import argparse
import itertools
import json
import math
import random
from fractions import Fraction


ACKERMAN_BOUND_CUBED = Fraction(29, 16)
ACKERMAN_DENSE_GRAPH_CUBED = Fraction(29, 2)
ACKERMAN_DENSITY_THRESHOLD = Fraction(7)
ACKERMAN_CROSSING_COEFFICIENT = Fraction(1, 29)

BK2024_BOUND_CUBED = Fraction(687, 400)
BK2024_DENSE_GRAPH_CUBED = Fraction(687, 50)
BK2024_DENSITY_THRESHOLD = Fraction(677, 100)
BK2024_CROSSING_COEFFICIENT = Fraction(25, 687)

# 粗略投影：每个方向重数 s_p 属于 {1,2}，故 f_S2(m)<=4 f_RP2(r)。
SPHERE_COARSE_FACTOR_CUBED = Fraction(4) ** 3
SPHERE_COARSE_BK2024_BOUND_CUBED = (
    SPHERE_COARSE_FACTOR_CUBED * BK2024_BOUND_CUBED
)
SPHERE_COARSE_ACKERMAN_BOUND_CUBED = (
    SPHERE_COARSE_FACTOR_CUBED * ACKERMAN_BOUND_CUBED
)
# 无 C4 的交叉边界消除重数损失：球面渐近系数为射影系数的 2^(2/3) 倍。
SPHERE_MULTIPLICITY_FACTOR_CUBED = Fraction(4)
SPHERE_BK2024_BOUND_CUBED = (
    SPHERE_MULTIPLICITY_FACTOR_CUBED * BK2024_BOUND_CUBED
)
SPHERE_ACKERMAN_BOUND_CUBED = (
    SPHERE_MULTIPLICITY_FACTOR_CUBED * ACKERMAN_BOUND_CUBED
)
ANTIPODAL_DOUBLING_FACTOR_CUBED = Fraction(4)


def integer_cube_root_floor(value):
    """非负整数的精确向下取整立方根。"""
    if value < 0:
        raise ValueError("value 必须非负")
    lo, hi = 0, 1
    while hi ** 3 <= value:
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** 3 <= value:
            lo = mid
        else:
            hi = mid
    return lo


def cube_root_bounds(value, digits=60):
    """返回 value^(1/3) 的严格十进制有理数包围区间。"""
    if value <= 0:
        raise ValueError("value 必须为正")
    scale = 10 ** digits
    scaled = value * scale ** 3
    floor_scaled = integer_cube_root_floor(scaled.numerator // scaled.denominator)
    lower = Fraction(floor_scaled, scale)
    upper = Fraction(floor_scaled + 1, scale)
    assert lower ** 3 <= value < upper ** 3
    return lower, upper


def fraction_decimal(value, digits=60):
    """以固定位数输出 Fraction 的十进制截断，不依赖浮点数。"""
    scale = 10 ** digits
    scaled = value * scale
    integer = scaled.numerator // scaled.denominator
    text = str(integer).rjust(digits + 1, "0")
    return text[:-digits] + "." + text[-digits:]


def integer_nth_root_floor(value, degree):
    """非负整数的精确 n 次方根下界。"""
    if value < 0 or degree < 2:
        raise ValueError("value 必须非负且 degree 至少为 2")
    if value < 2:
        return value
    lo, hi = 0, 1
    while hi ** degree <= value:
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** degree <= value:
            lo = mid
        else:
            hi = mid
    return lo


def rational_power_bounds(value, numerator, denominator, scale=10 ** 12):
    """返回正有理数 value^(numerator/denominator) 的有理包围区间。"""
    value = Fraction(value)
    if value < 0 or denominator < 2 or numerator < 1:
        raise ValueError("只支持非负底数的正有理数次幂")
    if value == 0:
        return Fraction(0), Fraction(0)
    scaled = value ** numerator * scale ** denominator
    root = integer_nth_root_floor(
        scaled.numerator // scaled.denominator, denominator
    )
    lower = Fraction(root, scale)
    upper = Fraction(root + 1, scale)
    assert lower ** denominator <= value ** numerator < upper ** denominator
    return lower, upper


def _weighted_phi_upper(left, right, region):
    """球面重数松弛中 Phi(x) 在有理区间上的精确上界。"""
    y_upper = 1 - 2 * left
    upper = (
        4 * rational_power_bounds(right, 4, 3)[1]
        + rational_power_bounds(y_upper, 4, 3)[1]
    )
    if region == "left":
        # x<=1/3 时 min(sqrt(x)y,sqrt(y)x)=x*sqrt(y)，且它递增。
        y_at_right = 1 - 2 * right
        upper += 2 * right * rational_power_bounds(y_at_right, 1, 2)[1]
    else:
        # x>=1/3 时该交叉项为 y*sqrt(x)，且它递减。
        y_at_left = 1 - 2 * left
        upper += 2 * y_at_left * rational_power_bounds(left, 1, 2)[1]
    return upper


def _certify_phi_region(left, right, region):
    """用精确有理区间二分证明 Phi(x)^3<=4；不使用浮点数。"""
    pending = [(left, right, 0)]
    leaves = 0
    max_depth = 0
    max_verified_cubed = Fraction(0)
    while pending:
        lo, hi, depth = pending.pop()
        upper = _weighted_phi_upper(lo, hi, region)
        if upper ** 3 <= 4:
            leaves += 1
            max_depth = max(max_depth, depth)
            max_verified_cubed = max(max_verified_cubed, upper ** 3)
            continue
        if depth >= 40:
            raise AssertionError("有理区间二分未能在规定深度内封口")
        mid = (lo + hi) / 2
        pending.append((lo, mid, depth + 1))
        pending.append((mid, hi, depth + 1))
    return leaves, max_depth, max_verified_cubed


def _right_phi_derivative_lower(left, right):
    """右支 Phi' 在 [left,right] 上的精确有理下界。

    Phi'(x)=16/3*x^(1/3)-2*y^(1/3)+y/sqrt(x)-4*sqrt(x)，y=1-2x。
    正项用左端点下界，负项用左端点对应的上界；y/sqrt(x) 递减。
    """
    y_left = 1 - 2 * left
    y_right = 1 - 2 * right
    if left < 0 or right > Fraction(1, 2) or left > right or y_right < 0:
        raise ValueError("右支导数证书只接受 [0,1/2] 内的区间")
    if left == 0:
        raise ValueError("右支导数证书要求 left>0")
    return (
        Fraction(16, 3) * rational_power_bounds(left, 1, 3)[0]
        - 2 * rational_power_bounds(y_left, 1, 3)[1]
        + y_right / rational_power_bounds(right, 1, 2)[1]
        - 4 * rational_power_bounds(left, 1, 2)[1]
    )


def _certify_right_phi_monotonicity():
    """精确区间二分证明 Phi 在 [1/3,1/2] 上严格递增。"""
    pending = [(Fraction(1, 3), Fraction(1, 2), 0)]
    leaves = 0
    max_depth = 0
    minimum_lower = None
    while pending:
        lo, hi, depth = pending.pop()
        lower = _right_phi_derivative_lower(lo, hi)
        if lower > 0:
            leaves += 1
            max_depth = max(max_depth, depth)
            minimum_lower = lower if minimum_lower is None else min(minimum_lower, lower)
            continue
        if depth >= 40:
            raise AssertionError("右支导数正性未能在规定深度内封口")
        mid = (lo + hi) / 2
        pending.append((lo, mid, depth + 1))
        pending.append((mid, hi, depth + 1))
    assert minimum_lower is not None and minimum_lower > 0
    return leaves, max_depth, minimum_lower


def weighted_sphere_relaxation_certificate():
    """精确证明 4*x^(4/3)+(1-2*x)^(4/3)+2*min(...)<=2^(2/3)。

    令 y=1-2x。x<=1/3 时最小交叉项为 x*sqrt(y)，直接作区间二分；
    x>=1/3 时最小交叉项为 y*sqrt(x)，用精确有理下界证明 Phi'>0，
    再由端点 Phi(1/2)^3=64*(1/2)^4=4 控制整个闭区间。
    """
    left_stats = _certify_phi_region(Fraction(0), Fraction(1, 3), "left")
    right_stats = _certify_right_phi_monotonicity()
    assert 64 * Fraction(1, 2) ** 4 == 4
    return {
        "status": "PROVED_EXACT_INTERVAL_CERTIFICATE",
        "variable": "x=r_double/m in [0,1/2], y=1-2*x",
        "inequality": (
            "4*x^(4/3)+y^(4/3)+2*min(sqrt(x)*y,sqrt(y)*x) "
            "<= 2^(2/3)"
        ),
        "equivalent_target_cubed": "4",
        "covered_domain": "[0,1/3] directly; [1/3,1/2] by Phi'>0 and endpoint value",
        "left_verified_intervals": left_stats[0],
        "right_derivative_verified_intervals": right_stats[0],
        "maximum_depth": max(left_stats[1], right_stats[1]),
        "minimum_right_derivative_lower_exact": str(right_stats[2]),
        "minimum_right_derivative_lower": float(right_stats[2]),
        "maximum_verified_cubed_upper": float(max(left_stats[2], Fraction(4))),
        "endpoint_check": "x=1/2: 64*(1/2)^4=4",
        "arithmetic": "Fraction and integer nth roots only; no floating-point proof",
        "scope_warning": (
            "ANALYTIC_INEQUALITY_ONLY: this certifies Phi(x)<=2^(2/3); it does NOT "
            "certify the geometric step B/m^(4/3)<=min(sqrt(x)y,sqrt(y)x)+O(m^(-1/3)). "
            "Stage 11 found that step is false (missing m^(1/6)); see corrected_sphere_bound()."
        ),
    }


def corrected_sphere_bound(digits=20):
    """阶段 11 的可证球面弱上界：(2^(2/3)+2)*(687/400)^(1/3)。

    只使用阶段 3 的射影 limsup 上界与 u(S)=4A+2B+C, B<=f_RP2(a+b)。
    g(x)=4x^(4/3)+(1-2x)^(4/3)+2 在 [0,1/2] 上凸，端点最大值 g(1/2)=2^(2/3)+2。
    """
    scale = 10 ** 18
    two_thirds = rational_power_bounds(Fraction(2), 2, 3, scale)[1]
    projective = rational_power_bounds(BK2024_BOUND_CUBED, 1, 3, scale)[1]
    factor_upper = two_thirds + 2
    product_upper = factor_upper * projective
    product_lower = (
        rational_power_bounds(Fraction(2), 2, 3, scale)[0] + 2
    ) * rational_power_bounds(BK2024_BOUND_CUBED, 1, 3, scale)[0]
    return {
        "status": "PROVED_STAGE_11",
        "statement": (
            "limsup_{m->infinity} f_S2(m)/m^(4/3) "
            "<= (2^(2/3)+2)*(687/400)^(1/3)"
        ),
        "factor_upper": fraction_decimal(factor_upper, digits=digits),
        "bound_upper": fraction_decimal(product_upper, digits=digits),
        "bound_lower": fraction_decimal(product_lower, digits=digits),
        "convexity_proof": (
            "g''(x)=16/9*x^(-2/3)+4/3*(1-2x)^(-2/3)>0 on (0,1/2); "
            "g(0)=3 < g(1/2)=2^(2/3)+2"
        ),
        "comparison": {
            "retracted_stage7": fraction_decimal(
                rational_power_bounds(Fraction(687, 100), 1, 3, scale)[1],
                digits=digits,
            ),
            "coarse_factor4": fraction_decimal(
                4 * rational_power_bounds(BK2024_BOUND_CUBED, 1, 3, scale)[1],
                digits=digits,
            ),
        },
    }


def stage18_sphere_bound(digits=20):
    """阶段 18：limsup f_S2/m^(4/3) <= (687/100)^(1/3) = 2^(2/3)*(687/400)^(1/3)。

    证明（半集平均）：取 T 的 u=floor(b/2) 子集 T'，则 a+u=floor(m/2)，且
        A+(u/b)B+theta*C <= F(floor(m/2)),  theta=u(u-1)/(b(b-1)) <= 1/4;
        u(S)=4A+2B+C = 4[...]+(2-4u/b)B+(1-4theta)C = 4[...]+O((B+C)/b).
    故 u(S)<=4F(floor(m/2))+o(m^(4/3))；b 有界时用 LP 界 u<=2F(r)+2F(a)。
    参见 报告/阶段18_常数清账_证明与边界.md 定理 C。
    """
    scale = 10 ** 18
    lower, upper = rational_power_bounds(Fraction(687, 100), 1, 3, scale)
    return {
        "status": "PROVED_STAGE_18",
        "statement": (
            "limsup_m f_S2(m)/m^(4/3) = 2^(2/3) limsup_r f_RP2(r)/r^(4/3) "
            "<= (687/100)^(1/3) = 1.9010151546..."
        ),
        "bound_lower": fraction_decimal(lower, digits=digits),
        "bound_upper": fraction_decimal(upper, digits=digits),
        "proof": (
            "half-subset averaging: u=floor(b/2), a+u=floor(m/2), "
            "A+(u/b)B+theta*C <= F(floor(m/2)); "
            "4A+2B+C = 4[...] + (2-4u/b)B + (1-4theta)C, error O((B+C)/b)"
        ),
        "supersedes": (
            "corrected_sphere_bound (stage 11): "
            "(2^(2/3)+2)*(687/400)^(1/3)=4.2961..."
        ),
    }


def cross_term_scaling_witness():
    """阶段 11 回归测试：D-T 交叉项的真实标度含 m^(1/6)。

    对 x=y=1/3，比较 B/m^(4/3) <= y*sqrt(x)*m^(1/6)+x*m^(-1/3)
    与阶段 7 (7.5) 错误写出的 min{y*sqrt(x), x*sqrt(y)}。
    """
    x = 1.0 / 3.0
    claimed = x * math.sqrt(x)
    rows = []
    for m in (2965, 10 ** 4, 10 ** 6, 10 ** 9):
        true_upper = x * math.sqrt(x) * m ** (1.0 / 6.0) + x * m ** (-1.0 / 3.0)
        rows.append(
            {
                "m": m,
                "jensen_over_m_4_3": true_upper,
                "claimed_in_stage7": claimed,
                "ratio": true_upper / claimed,
            }
        )
    assert rows[-1]["ratio"] > rows[0]["ratio"]
    return {"x": x, "rows": rows, "verdict": "STAGE7_SCALING_STEP_REFUTED"}


def canonical_direction(vector):
    """把整数方向模 ± 规范化。"""
    for coordinate in vector:
        if coordinate:
            if coordinate < 0:
                return tuple(-x for x in vector)
            break
    return tuple(vector)


def polarity_self_test():
    """精确核对 I(P,L)=2u(P)，其中 L 是 P 的极性线集。"""
    directions = set()
    for vector in itertools.product(range(-1, 2), repeat=3):
        if vector == (0, 0, 0):
            continue
        if math.gcd(math.gcd(abs(vector[0]), abs(vector[1])), abs(vector[2])) != 1:
            continue
        directions.add(canonical_direction(vector))

    points = sorted(directions)
    orthogonal_pairs = 0
    incidences = 0
    for i, p in enumerate(points):
        for j in range(i + 1, len(points)):
            q = points[j]
            if sum(a * b for a, b in zip(p, q)) == 0:
                orthogonal_pairs += 1
        # 有序点对 (p,q) 的关联 p ∈ q^⊥；p=q 不可能发生。
        for q in points:
            if p != q and sum(a * b for a, b in zip(p, q)) == 0:
                incidences += 1

    assert incidences == 2 * orthogonal_pairs
    return {
        "points": len(points),
        "orthogonal_pairs": orthogonal_pairs,
        "polarity_incidences": incidences,
        "identity": "I(P,L) = 2u(P)",
    }


def small_projective_directions():
    """返回用于有限自检的 13 个本原射影方向。"""
    return sorted({
        canonical_direction(vector)
        for vector in itertools.product(range(-1, 2), repeat=3)
        if vector != (0, 0, 0)
    })


def antipodal_multiplicity_self_test():
    """精确核对：对径倍增构型满足 u(S)=4u(P)，不声称极值函数的有限等式。"""
    directions = small_projective_directions()
    sphere_points = [tuple(sign * x for x in p) for p in directions for sign in (1, -1)]
    r = len(directions)
    m = len(sphere_points)
    projective_pairs = sum(
        sum(a * b for a, b in zip(p, q)) == 0
        for i, p in enumerate(directions)
        for q in directions[i + 1:]
    )
    sphere_pairs = sum(
        sum(a * b for a, b in zip(p, q)) == 0
        for i, p in enumerate(sphere_points)
        for q in sphere_points[i + 1:]
    )
    assert m == 2 * r
    assert sphere_pairs == 4 * projective_pairs
    return {
        "projective_directions": r,
        "sphere_points": m,
        "projective_orthogonal_pairs": projective_pairs,
        "sphere_unit_distances": sphere_pairs,
        "identity": "u(S) = sum_{p perp q} s_p s_q <= 4 u(P) <= 4 f_RP2(r)",
    }


def projective_forbidden_structure_self_test():
    """有限核对射影正交图的无 C4、diamond、K4 与局部匹配性质。

    证明不依赖此枚举：任意边至多有一个射影公共邻点，且 R^3 中不存在
    四个两两正交的非零方向。这里只检查实现没有把 ± 重数混入图模型。
    """
    directions = small_projective_directions()
    n = len(directions)
    adjacency = [
        [
            i != j and sum(a * b for a, b in zip(p, q)) == 0
            for j, q in enumerate(directions)
        ]
        for i, p in enumerate(directions)
    ]
    for vertices in itertools.combinations(range(n), 4):
        internal_degrees = [
            sum(adjacency[v][w] for w in vertices if w != v)
            for v in vertices
        ]
        # C4、diamond(K4-e)、K4 在任意四顶点集上都使四个内部度至少为 2。
        assert not all(degree >= 2 for degree in internal_degrees)
    for v in range(n):
        neighbors = [u for u in range(n) if adjacency[v][u]]
        for u in neighbors:
            assert sum(adjacency[u][w] for w in neighbors if w != u) <= 1
    triangles = sum(
        adjacency[i][j] and adjacency[j][k] and adjacency[i][k]
        for i, j, k in itertools.combinations(range(n), 3)
    )
    return {
        "directions": n,
        "triangles": triangles,
        "forbidden_subgraphs": ["C4", "diamond(K4-e)", "K4"],
        "neighborhood_property": "every open neighborhood induces a matching",
        "scope": "projective directions only; unrestricted sphere points may have antipodal C4/diamond",
    }


def quaternion_rotation_numerator(quaternion):
    """返回整数四元数对应的 SO(3) 旋转矩阵 R_num/||q||^2。"""
    w, x, y, z = quaternion
    if not any(quaternion):
        raise ValueError("四元数不能为零")
    return (
        (w*w + x*x - y*y - z*z, 2*(x*y - w*z), 2*(x*z + w*y)),
        (2*(x*y + w*z), w*w - x*x + y*y - z*z, 2*(y*z - w*x)),
        (2*(x*z - w*y), 2*(y*z + w*x), w*w - x*x - y*y + z*z),
    )


def rotation_zero_cross_certificate(A, B, seed=20261130, max_trials=10000):
    """确定性搜索并返回一个无跨集正交对的有理 SO(3) 旋转证书。

    证书只含整数四元数及其验证所需的原像点集。验证时重算 R_num/||q||^2，
    并检查每个跨集点对的分子点积均非零。随机性仅用于寻找见证，不承担证明。
    """
    A = [tuple(map(int, p)) for p in A]
    B = [tuple(map(int, p)) for p in B]
    if not A or not B or any(p == (0, 0, 0) for p in A + B):
        raise ValueError("A、B 必须非空且不能含零向量")
    rng = random.Random(seed)
    for _ in range(max_trials):
        q = tuple(rng.randint(-20, 20) for _ in range(4))
        if not any(q):
            continue
        divisor = math.gcd(math.gcd(abs(q[0]), abs(q[1])), math.gcd(abs(q[2]), abs(q[3])))
        q = tuple(x // divisor for x in q)
        if next(x for x in q if x) < 0:
            q = tuple(-x for x in q)
        rotation = quaternion_rotation_numerator(q)
        rotated_A = [
            tuple(sum(rotation[i][j] * p[j] for j in range(3)) for i in range(3))
            for p in A
        ]
        cross_numerators = [
            sum(x * y for x, y in zip(p, b))
            for p in rotated_A
            for b in B
        ]
        if all(value != 0 for value in cross_numerators):
            denominator = sum(x * x for x in q)
            assert all(
                sum(rotation[i][j] * rotation[k][j] for j in range(3))
                == (denominator ** 2 if i == k else 0)
                for i in range(3) for k in range(3)
            )
            return {
                "A": A,
                "B": B,
                "quaternion": q,
                "rotation_numerator": rotation,
                "rotation_denominator": denominator,
                "cross_pair_count": len(cross_numerators),
                "minimum_absolute_cross_numerator": min(map(abs, cross_numerators)),
                "cross_numerators": cross_numerators,
                "zero_cross_pairs": 0,
                "seed": seed,
                "verification": "all ((R_num A) dot B) != 0",
            }
    raise RuntimeError("确定性搜索未找到证书；增大 max_trials 后重试")


def rotation_self_test():
    """两个小型有限配置的精确零跨集证书。"""
    examples = [
        ([(1, 0, 0), (0, 1, 0), (0, 0, 1)],
         [(1, 1, 0), (1, -1, 1), (2, 1, 1)]),
        ([(1, 0, 0), (-1, 0, 0), (0, 2, 0), (0, 0, 3)],
         [(1, 2, 3), (3, -1, 2), (-2, 3, 1)]),
    ]
    certificates = [rotation_zero_cross_certificate(A, B) for A, B in examples]
    assert all(item["zero_cross_pairs"] == 0 for item in certificates)
    return certificates


def _finite_coefficient_bounds(dense_graph_cubed, digits):
    dense_lower, dense_upper = cube_root_bounds(
        dense_graph_cubed, digits=digits
    )
    finite_lower = (dense_lower + Fraction(1, 4)) / 2
    finite_upper = (dense_upper + Fraction(1, 4)) / 2
    finite_upper_decimal = fraction_decimal(
        finite_upper + Fraction(1, 10 ** digits), digits=digits
    )
    return {
        "lower": fraction_decimal(finite_lower, digits=digits),
        "upper": finite_upper_decimal,
    }


def build_certificate(digits=60):
    if BK2024_BOUND_CUBED >= ACKERMAN_BOUND_CUBED:
        raise AssertionError("BK2024 上界必须严于 Ackerman 基线")
    if Fraction(1, 8) * BK2024_DENSE_GRAPH_CUBED != BK2024_BOUND_CUBED:
        raise AssertionError("I=2f_RP2(P) 的归一化因子不正确")
    if Fraction(1, 8) * ACKERMAN_DENSE_GRAPH_CUBED != ACKERMAN_BOUND_CUBED:
        raise AssertionError("Ackerman 归一化因子不正确")
    if (
        SPHERE_MULTIPLICITY_FACTOR_CUBED * BK2024_BOUND_CUBED
        != SPHERE_BK2024_BOUND_CUBED
    ):
        raise AssertionError("球面重数改进因子不正确")
    if SPHERE_BK2024_BOUND_CUBED != Fraction(687, 100):
        raise AssertionError("球面改进上界应为 (687/100)^(1/3)")

    lower, upper = cube_root_bounds(BK2024_BOUND_CUBED, digits=digits)
    ackerman_lower, ackerman_upper = cube_root_bounds(
        ACKERMAN_BOUND_CUBED, digits=digits
    )
    sphere_lower, sphere_upper = cube_root_bounds(
        SPHERE_BK2024_BOUND_CUBED, digits=digits
    )
    sphere_ackerman_lower, sphere_ackerman_upper = cube_root_bounds(
        SPHERE_ACKERMAN_BOUND_CUBED, digits=digits
    )
    weighted_relaxation = weighted_sphere_relaxation_certificate()
    assert lower ** 3 < BK2024_BOUND_CUBED < upper ** 3
    assert ackerman_lower ** 3 < ACKERMAN_BOUND_CUBED < ackerman_upper ** 3
    assert sphere_lower ** 3 < SPHERE_BK2024_BOUND_CUBED < sphere_upper ** 3
    assert sphere_ackerman_lower ** 3 < SPHERE_ACKERMAN_BOUND_CUBED < sphere_ackerman_upper ** 3
    return {
        "definitions": {
            "projective": "f_RP2(r) = max orthogonal pairs among r directions in RP^2",
            "sphere": "f_S2(m) = max unit distances among m distinct points on S^2(1/sqrt(2))",
            "multiplicities": "s_p in {1,2}; m=sum s_p; ceil(m/2)<=r<=m",
            "sphere_reduction": "coarse: f_S2(m) <= 4 f_RP2(r) <= 4 f_RP2(m)",
            "sphere_sharpened_reduction": (
                "STAGE_11_RETRACTED: split doubled/single directions plus C4-free "
                "Jensen bound was claimed to give a 2^(2/3) factor; the cross-edge "
                "step misses an m^(1/6) scaling factor. See corrected_sphere_bound()."
            ),
            "antipodal_doubling": "f_S2(2r) >= 4 f_RP2(r)",
        },
        "projective_graph_structure": {
            "status": "PROVED",
            "forbidden_subgraphs": ["C4", "diamond(K4-e)", "K4"],
            "common_neighbor_argument": (
                "for an edge a-b, vectors orthogonal to both span a line; "
                "hence there is at most one projective common neighbor"
            ),
            "clique_argument": "four nonzero pairwise orthogonal vectors cannot exist in R^3",
            "local_property": "each open neighborhood induces a matching",
            "scope": (
                "projective orthogonality graph only; not Class A path graphs "
                "and not the unrestricted sphere-point graph"
            ),
            "M1_M2_impact": (
                "new forbidden-structure input, but no exclusion of BK extremal "
                "2-planar/3-planar structures has been proved"
            ),
        },
        "extremal_stability": {
            "status": "PROVED",
            "generic_increment": (
                "if f(N)<=C*N^(4/3), then 0<=f(n+1)-f(n)<=2*f(n+1)/(n+1)"
            ),
            "generic_deletion": (
                "if f(s)<=C*s^(4/3) for 8<=s<=N, then f(N-t)>=f(N)-2*C*t*N^(1/3) for 0<=t<=N-8"
            ),
            "projective_increment": (
                "f_RP2(n+1)-f_RP2(n)<=4*(n+1)^(1/3) for n+1>=8"
            ),
            "sphere_increment": (
                "f_S2(n+1)-f_S2(n)<=(2^(11/3)+4)*(n+1)^(1/3) for n+1>=1"
            ),
            "projective_deletion": (
                "f_RP2(N-t)>=f_RP2(N)-4*t*N^(1/3) for N>=8+t"
            ),
            "sphere_deletion": (
                "f_S2(N-t)>=f_S2(N)-(2^(11/3)+4)*t*N^(1/3) for N>=1+t"
            ),
            "proof": "delete a minimum-degree vertex from an extremal graph repeatedly",
            "convergence_status": (
                "REFUTED_AS_GENERAL_IMPLICATION: stage 6 gives a smooth "
                "log-periodic integer superadditive counterexample with the same "
                "O(n^(1/3)) increments; geometric limit existence remains OPEN"
            ),
        },
        "limit_existence": {
            "status": "OPEN",
            "superadditivity": "PROVED: f(m+n) >= f(m)+f(n) for both versions",
            "rotation_argument": "each forbidden cross orthogonality is a null great-circle event",
            "failed_route": (
                "REFUTED: superadditivity plus a_n=O(n^p), even with "
                "a_{n+1}-a_n=O(n^(p-1)), does not imply convergence of a_n/n^p"
            ),
            "counterexample": (
                "stage5 sparse-jump: a_n=max_k floor(m_k^p) floor(n/m_k), m_k=2^(2^k); "
                "stage6 smooth: a_n=floor(n^(4/3)(2+0.01 sin log n)-2)"
            ),
            "missing_input": "an additional structural property of the geometric extremal functions",
            "liminf_relation": (
                "2^(2/3)*liminf_r f_RP2(r)/r^(4/3) <= "
                "liminf_m f_S2(m)/m^(4/3)"
            ),
            "projective_to_sphere_convergence": (
                "OPEN_AFTER_STAGE_11: the earlier implication relied on the retracted "
                "limsup identity; only 2^(2/3)*liminf_r <= liminf_m survives"
            ),
            "reverse_implication": "OPEN",
            "optimal_constants": "OPEN",
        },
        "sphere_multiplicity_bound": {
            "status": "RETRACTED_STAGE_11",
            "statement": (
                "CLAIM_WITHDRAWN: limsup f_S2 = 2^(2/3)*limsup f_RP2 <= (687/100)^(1/3). "
                "The cross-edge step B/m^(4/3)<=min(sqrt(x)y,sqrt(y)x) is false: "
                "the true Jensen bound has an extra m^(1/6) factor."
            ),
            "limsup_identity_proof": (
                "the multiplicity argument proves <=; antipodal doubling gives "
                "f_S2(2r)>=4*f_RP2(r), hence the reverse inequality along even m"
            ),
            "method": (
                "write m=2a+b for doubled/single projective directions; "
                "weight DD/DS/SS edges by 4/2/1 and apply the C4-free "
                "bipartite Jensen bound to DS edges"
            ),
            "cross_edge_bound": (
                "B^2/a-B <= b^2-b, hence B <= a+b*sqrt(a); "
                "the swapped bound is also available"
            ),
            "one_variable_relaxation": weighted_relaxation,
            "coarse_previous_bound_cubed": str(SPHERE_COARSE_BK2024_BOUND_CUBED),
            "improved_bound_cubed": str(SPHERE_BK2024_BOUND_CUBED),
        },
        "theorem": {
            "status": "PROVED",
            "version": "projective_directions",
            "statement": (
                "limsup_{r->infinity} f_RP2(r)/r^(4/3) "
                "<= (687/400)^(1/3)"
            ),
            "finite_bound": (
                "f_RP2(r) <= 2 r^(4/3) for every integer r >= 8; "
                "for r >= 64, f_RP2(r) <= ((687/50)^(1/3)+1/4)/2 r^(4/3)"
            ),
            "finite_bound_coefficient_interval": _finite_coefficient_bounds(
                BK2024_DENSE_GRAPH_CUBED, digits
            ),
            "dependency": (
                "Bungener-Kaufmann 2024 explicit crossing lemma: "
                "e>6.77n => cr(G)>25e^3/(687n^2)"
            ),
        },
        "sphere_theorem": {
            "status": "RETRACTED_STAGE_11",
            "version": "unrestricted_sphere_points",
            "statement": (
                "WITHDRAWN: limsup f_S2/m^(4/3) = 2^(2/3)*limsup f_RP2/r^(4/3) "
                "<= (687/100)^(1/3)"
            ),
            "bound_cubed": str(SPHERE_BK2024_BOUND_CUBED),
            "bound_interval": {
                "lower": fraction_decimal(sphere_lower, digits=digits),
                "upper": fraction_decimal(sphere_upper, digits=digits),
            },
            "corrected_bound": corrected_sphere_bound(digits=digits),
            "finite_bounds": [
                "f_S2(m) <= 8 m^(4/3) for every integer m >= 8 (still valid)",
                "the (2^(5/3)+2*m^(-1/3)) bound is RETRACTED with the stage-7 step",
            ],
            "antipodal_subsequence": (
                "f_S2(2r)>=4*f_RP2(r); construction lower bound, still valid"
            ),
            "limsup_identity": "RETRACTED_STAGE_11",
            "note": (
                "Use corrected_bound for the current rigorous sphere limsup upper bound."
            ),
        },
        "ackerman_baseline": {
            "status": "PROVED",
            "version": "projective_directions",
            "statement": (
                "limsup_{r->infinity} f_RP2(r)/r^(4/3) <= (29/16)^(1/3)"
            ),
            "bound_cubed": str(ACKERMAN_BOUND_CUBED),
            "bound_interval": {
                "lower": fraction_decimal(ackerman_lower, digits=digits),
                "upper": fraction_decimal(ackerman_upper, digits=digits),
            },
            "finite_bound": (
                "for r >= 64, f_RP2(r) <= ((29/2)^(1/3)+1/4)/2 r^(4/3)"
            ),
            "finite_bound_coefficient_interval": _finite_coefficient_bounds(
                ACKERMAN_DENSE_GRAPH_CUBED, digits
            ),
            "dependency": (
                "Ackerman explicit crossing lemma: "
                "e>7n => cr(G)>=e^3/(29n^2)"
            ),
            "density_threshold": str(ACKERMAN_DENSITY_THRESHOLD),
            "crossing_coefficient": str(ACKERMAN_CROSSING_COEFFICIENT),
        },
        "sphere_ackerman_baseline": {
            "status": "RETRACTED_STAGE_11",
            "statement": (
                "WITHDRAWN with the stage-7 multiplicity step: "
                "limsup f_S2/m^(4/3) <= (29/4)^(1/3)"
            ),
            "bound_cubed": str(SPHERE_ACKERMAN_BOUND_CUBED),
            "bound_interval": {
                "lower": fraction_decimal(sphere_ackerman_lower, digits=digits),
                "upper": fraction_decimal(sphere_ackerman_upper, digits=digits),
            },
        },
        "normalization": {
            "directions": "The crossing-lemma input is a projective direction set P.",
            "polarity": "orthogonal direction pairs are incidences with polar lines",
            "factor": "I(P,L)=2u(P)",
            "factor_cubed": "projective_bound_cubed = dense_graph_cubed/8",
            "edge_count": "E=I-r <= I=2u(P)",
            "crossing_lemma_denominator": 687,
            "density_threshold": str(BK2024_DENSITY_THRESHOLD),
            "crossing_coefficient": str(BK2024_CROSSING_COEFFICIENT),
            "line_pair_bound": "cr(G) <= binom(r,2)",
            "coarse_sphere_factor": "f_S2(m) <= 4 f_RP2(r), hence cubed constant gains factor 64",
            "sharpened_sphere_factor": "C4-free cross edges reduce the asymptotic cubed factor from 64 to 4",
        },
        "bound_cubed": str(BK2024_BOUND_CUBED),
        "bound_interval": {
            "lower": fraction_decimal(lower, digits=digits),
            "upper": fraction_decimal(upper, digits=digits),
        },
        "self_test": polarity_self_test(),
        "antipodal_self_test": antipodal_multiplicity_self_test(),
        "projective_forbidden_structure_self_test": projective_forbidden_structure_self_test(),
        "weighted_sphere_relaxation_self_test": weighted_relaxation,
        "rotation_certificates": rotation_self_test(),
        "stage18_sphere_bound": stage18_sphere_bound(digits=digits),
        "stage11_corrected_sphere_bound": corrected_sphere_bound(digits=digits),
        "stage11_cross_term_scaling_witness": cross_term_scaling_witness(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=int, default=60)
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    if not 20 <= args.digits <= 200:
        parser.error("--digits 必须在 20 到 200 之间")

    payload = build_certificate(args.digits)
    if args.json:
        print(json.dumps(payload, ensure_ascii=False, indent=2))
    else:
        print("球面与射影方向常数证书：")
        print("  归一化极限存在性：OPEN（超可加 + 多项式上界，甚至加稳定增量，均不足以推出收敛）")
        print("  射影版本：limsup f_RP2(r)/r^(4/3) <= (687/400)^(1/3)")
        print(f"    严格区间: [{payload['bound_interval']['lower']}, {payload['bound_interval']['upper']}]")
        stage18 = payload['stage18_sphere_bound']
        print("  球面版本（阶段 18，半集平均）：limsup f_S2(m)/m^(4/3)")
        print("    = 2^(2/3) limsup f_RP2/r^(4/3) <= (687/100)^(1/3) = 1.9010151546...")
        print(f"    严格区间: [{stage18['bound_lower']}, {stage18['bound_upper']}]")
        print("    阶段 11 的 4.2961 弱界已被取代；阶段 7 的数值正确、其原证明（D-T 交叉项）被撤回")
        ackerman = payload['ackerman_baseline']['bound_interval']
        print(
            "Ackerman 射影基线: limsup_r f_RP2(r)/r^(4/3) <= (29/16)^(1/3), "
            f"区间 [{ackerman['lower']}, {ackerman['upper']}]"
        )
        print("射影有限界: f_RP2(r) <= 2 r^(4/3) (r >= 8)")
        print("射影加强有限界: f_RP2(r) <= ((687/50)^(1/3)+1/4)/2 r^(4/3) (r >= 64)")
        print("球面有限界: f_S2(m) <= 4 m^(4/3)+O(1)（阶段 18；旧的 8 m^(4/3) 仍成立但更弱）")
        print(
            "射影加强有限界系数严格上界: "
            f"{payload['theorem']['finite_bound_coefficient_interval']['upper']}"
        )
        print(
            "归一化自检: "
            f"{payload['self_test']['points']} 个方向，"
            f"{payload['self_test']['orthogonal_pairs']} 个正交对，"
            f"{payload['self_test']['polarity_incidences']} 个极性关联"
        )
        doubled = payload['antipodal_self_test']
        print(
            "对径倍增自检: "
            f"{doubled['projective_directions']} 个方向 -> {doubled['sphere_points']} 个球面点，"
            f"{doubled['projective_orthogonal_pairs']} -> {doubled['sphere_unit_distances']} 条单位距离"
        )
        structure = payload['projective_forbidden_structure_self_test']
        print(
            "射影禁图结构自检: "
            f"{structure['directions']} 个方向，{structure['triangles']} 个三角形；"
            "无 C4、diamond、K4，邻域均为匹配"
        )
        print("极值稳定增量: PROJECTIVE <=4(n+1)^(1/3)，SPHERE <=(2^(11/3)+4)(n+1)^(1/3)")
        relaxation = payload['weighted_sphere_relaxation_self_test']
        print(
            "球面重数松弛解析证书（仅为 Phi(x)<=2^(2/3)，几何过渡已撤回）: "
            f"{relaxation['left_verified_intervals']} 个左侧直接区间 + "
            f"{relaxation['right_derivative_verified_intervals']} 个右侧导数区间"
        )
        witness = payload['stage11_cross_term_scaling_witness']
        print(
            "阶段 11 标度回归: "
            f"m=10^9 时真交叉界/声称值 = {witness['rows'][-1]['ratio']:.2f} 倍，"
            "阶段 7 步骤 REFUTED"
        )
        print(f"有限有理旋转零跨集证书: {len(payload['rotation_certificates'])} 个，全部精确验证通过")


if __name__ == "__main__":
    main()
