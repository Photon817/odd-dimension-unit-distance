"""阶段 6/9 证书：C4 引理反例、反向 crossing 桥接审计、稳定增量反例。

用法：
    python3 代码/stage6_certificates.py
    python3 代码/stage6_certificates.py --json
    python3 代码/stage6_certificates.py --skip-sampling
"""

import argparse
import itertools
import json
import math
from fractions import Fraction

from ehp_affine_scan import (
    build_paths,
    drawing_crossing_count,
    load_points,
    sample_chart,
)
from ehp_probe import primitive_ball_directions

import numpy as np

C4_CROSS = Fraction(6272, 114075)
BIPARTITE_C4_CROSS = Fraction(1, 16)
BIPARTITE_C4_OPT_CROSS = Fraction(16, 243)
BIPARTITE_C4_PART_CROSS = Fraction(4, 243)
M1_TARGET = Fraction(1, 20)
M2_TARGET = Fraction(1, 10)
BK_CROSS = Fraction(25, 687)
REVERSE_C_M1 = Fraction(80, 243)
REVERSE_C_M2 = Fraction(40, 243)
BALL_RP2_CONST_APPROX = 0.5951888450924668
EHP_RATIO_LS = (2, 3, 4, 5, 6)

SMOOTH_P = 4 / 3
SMOOTH_BASE = 2.0
SMOOTH_EPS = 0.01
SMOOTH_SEED_C4 = 20261130

# 一般位置的四向量及其六条边的支撑点。该有限见证实现任意图嵌入构造的 K4 特例。
GENERIC_K4_BASE = (
    (-3, -1, -2),
    (-3, 3, 2),
    (3, -1, 3),
    (-1, -2, -2),
)
GENERIC_K4_SUPPORTS = (
    (4, 12, -12),
    (5, -3, -6),
    (2, 4, -5),
    (11, 15, -6),
    (2, 8, -9),
    (8, 3, -7),
)
GENERIC_K4_POINTS = GENERIC_K4_BASE + GENERIC_K4_SUPPORTS


def _dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def _cross(u, v):
    return (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )


def _canonical_point(v):
    for x in v:
        if x:
            return tuple(-y for y in v) if x < 0 else tuple(v)
    raise ValueError("零向量不是射影点")


def _exact_class_a(points, h):
    """用整数点积与 Fraction 排序精确构造 Class A 图。"""
    scales = [_dot(h, p) for p in points]
    if any(s == 0 for s in scales):
        raise ValueError("无穷远线经过顶点")
    for i, j in itertools.combinations(range(len(points)), 2):
        if _dot(h, _cross(points[i], points[j])) == 0:
            raise ValueError("无穷远线不处于一般位置")

    paths = []
    edges = set()
    for i, p in enumerate(points):
        neighbors = [j for j, q in enumerate(points) if _dot(p, q) == 0]
        direction = _cross(h, p)
        neighbors.sort(
            key=lambda j: Fraction(_dot(direction, points[j]), scales[j])
        )
        paths.append(neighbors)
        for a, b in zip(neighbors[:-1], neighbors[1:]):
            edges.add(tuple(sorted((a, b))))
    return paths, edges


def _rotation_numerator(quaternion):
    """返回整数四元数旋转矩阵的分子，实际旋转为 R_num/|q|^2。"""
    w, x, y, z = quaternion
    return (
        (
            w * w + x * x - y * y - z * z,
            2 * (x * y - w * z),
            2 * (x * z + w * y),
        ),
        (
            2 * (x * y + w * z),
            w * w - x * x + y * y - z * z,
            2 * (y * z - w * x),
        ),
        (
            2 * (x * z - w * y),
            2 * (y * z + w * x),
            w * w - x * x - y * y + z * z,
        ),
    )


def _matvec(matrix, vector):
    return tuple(
        sum(matrix[i][j] * vector[j] for j in range(3)) for i in range(3)
    )


def exact_c4_counterexample():
    """6 个 RP^2 点 + h=(1,2,3)，Class A 图含 4-圈 a-b-c-d-a。"""
    pts = {
        "a": (1, 0, 0),
        "b": (0, 1, 0),
        "c": (0, 0, 1),
        "d": (1, 1, 1),
        "e": (-1, 1, 0),
        "f": (0, 1, -1),
    }
    h = (1, 2, 3)

    def dot(u, v):
        return sum(x * y for x, y in zip(u, v))

    def cross(u, v):
        return (
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        )

    scales = {name: dot(h, p) for name, p in pts.items()}
    assert all(s != 0 for s in scales.values())
    for u, v in itertools.combinations(pts, 2):
        assert dot(h, cross(pts[u], pts[v])) != 0

    edges = set()
    orders = {}
    for name, p in pts.items():
        nb = [q for q in pts if dot(p, pts[q]) == 0]
        direction = cross(h, p)
        key = lambda q: Fraction(dot(direction, pts[q]), scales[q])
        ordered = sorted(nb, key=key)
        orders[name] = [(q, str(key(q))) for q in ordered]
        for u, v in zip(ordered[:-1], ordered[1:]):
            edges.add(tuple(sorted((u, v))))

    cycle = [("a", "b"), ("b", "c"), ("c", "d"), ("d", "a")]
    assert all(tuple(sorted(e)) in edges for e in cycle)
    orthogonality_edges = {
        tuple(sorted((u, v))) for u, v in itertools.combinations(pts, 2)
        if dot(pts[u], pts[v]) == 0
    }
    non_orthogonality_edges = sorted(edges - orthogonality_edges)
    assert non_orthogonality_edges
    return {
        "points": pts,
        "h": h,
        "polar_orders": orders,
        "edges": sorted("".join(e) for e in edges),
        "c4": [f"{u}{v}" for u, v in cycle],
        "edges_not_in_orthogonality_graph": ["".join(e) for e in non_orthogonality_edges],
        "status": "REFUTED_NO_C4_LEMMA",
    }


def generic_k4_universality_certificate():
    """精确核对 Class A 普遍性构造的 K4 特例。

    对 K4 的每条边 ij，加入支撑点 vi×vj。一般位置条件保证
    span(vi,vj) 中没有其他选定点，所以 vi,vj 在对应极线上相邻。
    """
    points = GENERIC_K4_POINTS
    assert len(set(points)) == len(points)
    supports = {}
    for i, j in itertools.combinations(range(4), 2):
        support = _canonical_point(_cross(GENERIC_K4_BASE[i], GENERIC_K4_BASE[j]))
        supports[i, j] = support
        assert support in points

    # 每条支撑线上只有该边的两个端点；这是证明“边不会被第三点阻断”的核心。
    for (i, j), support in supports.items():
        incident = [k for k, p in enumerate(points) if _dot(support, p) == 0]
        assert incident == [i, j]

    _, edges = _exact_class_a(points, (1, 1, 1))
    k4_edges = [tuple(sorted(e)) for e in itertools.combinations(range(4), 2)]
    assert all(e in edges for e in k4_edges)
    return {
        "status": "PROVED_GENERIC_CONSTRUCTION_K4_WITNESS",
        "base_points": GENERIC_K4_BASE,
        "support_points": [
            {"edge": [i, j], "point": support}
            for (i, j), support in sorted(supports.items())
        ],
        "all_points": points,
        "h": (1, 1, 1),
        "K4_edges": k4_edges,
        "edge_count": len(edges),
        "conclusion": "CLASS_A_CONTAINS_K4_AND_ALL_FINITE_GRAPHS",
    }


def dense_universality_certificate(L=6):
    """把 K4 见证与 EHP 高密度片段做无交叉关联的精确拼接。

    旋转保持点积零关系；四元数 (3,3,5,4) 给出的有理旋转避开两组之间的
    所有正交关系。因此并集的 Class A 图是两部不相交并，且 K4 仍在其中。
    """
    if L != 6:
        raise ValueError("当前精确见证固定使用 L=6；其他 L 需重新寻找避零旋转")
    quaternion = (3, 3, 5, 4)
    rotation = _rotation_numerator(quaternion)
    norm2 = sum(x * x for x in quaternion)
    for i in range(3):
        for j in range(3):
            assert sum(rotation[k][i] * rotation[k][j] for k in range(3)) == (
                norm2 ** 2 if i == j else 0
            )

    dense_points = [tuple(map(int, p)) for p in load_points("ball", L)]
    rotated = [_canonical_point(_matvec(rotation, p)) for p in dense_points]
    small = list(GENERIC_K4_POINTS)
    assert all(_dot(p, q) != 0 for p in small for q in rotated)

    points = small + rotated
    h = (1, 4, 9)
    _, edges = _exact_class_a(points, h)
    _, small_edges = _exact_class_a(small, h)
    _, dense_edges = _exact_class_a(rotated, h)
    split = len(small)
    cross_edges = [(a, b) for a, b in edges if (a < split) != (b < split)]
    assert not cross_edges
    assert edges == small_edges | {
        (a + split, b + split) for a, b in dense_edges
    }
    assert all(
        tuple(sorted(e)) in edges for e in itertools.combinations(range(4), 2)
    )
    return {
        "status": "PROVED_EXACT_DISJOINT_UNION_WITNESS",
        "L": L,
        "quaternion": quaternion,
        "rotation_numerator": rotation,
        "rotation_norm_squared": norm2,
        "rotation_gram_diagonal": norm2 ** 2,
        "h": h,
        "small_vertices": split,
        "dense_vertices": len(rotated),
        "total_vertices": len(points),
        "small_edges": len(small_edges),
        "dense_edges": len(dense_edges),
        "total_edges": len(edges),
        "cross_component_edges": len(cross_edges),
        "edge_vertex_ratio": len(edges) / len(points),
        "dense_edge_vertex_ratio": len(dense_edges) / len(rotated),
        "contains_K4": True,
        "conclusion": "NO_FINITE_FORBIDDEN_SUBGRAPH_OR_MINOR_EVEN_IN_DENSE_REGIME",
    }


def ball_l4_exact_c4_count():
    """球 L=4 上固定 seed 的 Class A 图：精确统计 C4 数量。"""
    pts = primitive_ball_directions(4)
    m = len(pts)
    rng = np.random.default_rng(SMOOTH_SEED_C4)
    h = sample_chart(pts, rng)
    paths, edge_count, r = build_paths(pts, h)
    adj = [set() for _ in range(m)]
    for path in paths:
        for a, b in zip(path[:-1], path[1:]):
            a, b = int(a), int(b)
            adj[a].add(b)
            adj[b].add(a)

    count = 0
    for a in range(m):
        for b in adj[a]:
            if b <= a:
                continue
            for c in adj[b]:
                if c <= b:
                    continue
                for d in adj[c]:
                    if d <= c:
                        continue
                    if d in adj[a]:
                        count += 1

    assert edge_count == sum(len(s) for s in adj) // 2
    assert r == m
    assert count > 0
    return {
        "L": 4,
        "seed": SMOOTH_SEED_C4,
        "m": m,
        "E": edge_count,
        "r": r,
        "exact_C4": count,
        "status": "CLASS_A_NOT_C4_FREE",
    }


def smooth_increment_counterexample(max_n=1200):
    """核对 F(n)=n^(4/3)(2+eps sin log n) 的超可加性与增量界。

    这是阶段 5 “超可加 + 多项式上界 + 稳定增量 ⇒ 归一化收敛”的数值证书；
    解析证明写进研究日志阶段 6。这里只做有限范围校验。
    """
    p = SMOOTH_P

    def F(n):
        return n**p * (SMOOTH_BASE + SMOOTH_EPS * math.sin(math.log(n)))

    def A(n):
        # 减去常数 2 会增强超可加性；取整只引入 O(1) 误差。
        return math.floor(F(n) - 2.0)

    worst_slack = math.inf
    worst_int_slack = math.inf
    worst_pair = None
    for m in range(1, max_n + 1):
        fm = F(m)
        am = A(m)
        for n in range(m, max_n + 1):
            slack = F(m + n) - fm - F(n)
            if slack < worst_slack:
                worst_slack = slack
                worst_pair = [m, n]
            int_slack = A(m + n) - am - A(n)
            if int_slack < worst_int_slack:
                worst_int_slack = int_slack

    max_inc = max((F(n + 1) - F(n)) / n ** (p - 1) for n in range(1, max_n + 1))
    max_int_inc = max((A(n + 1) - A(n)) / n ** (p - 1) for n in range(1, max_n + 1))
    assert worst_slack > 0
    assert worst_int_slack >= 0
    # 导数界给出 O((n+1)^(p-1))；按 n^(p-1) 归一化时留 0.6 的保守余量。
    assert max_inc < p * (SMOOTH_BASE + SMOOTH_EPS) + SMOOTH_EPS + 0.6
    assert max_int_inc < p * (SMOOTH_BASE + SMOOTH_EPS) + SMOOTH_EPS + 0.6
    return {
        "p": p,
        "base": SMOOTH_BASE,
        "eps": SMOOTH_EPS,
        "max_n": max_n,
        "worst_superadditive_slack": worst_slack,
        "worst_integer_superadditive_slack": worst_int_slack,
        "worst_pair": worst_pair,
        "max_normalized_increment": max_inc,
        "max_integer_normalized_increment": max_int_inc,
        "liminf_ratio": SMOOTH_BASE - SMOOTH_EPS,
        "limsup_ratio": SMOOTH_BASE + SMOOTH_EPS,
        "status": "NUMERICAL_CERTIFICATE_ANALYTIC_PROOF_IN_LOG",
    }


def bipartite_c4_free_crossing_certificate():
    """核对二分 C4-free 图的优化随机诱导子图 crossing lemma。

    对任意平面二分 C4-free 图，统一有 e_planar <= 3v_planar/2。
    若二分点集两侧大小为 a,b，且 e >= 9*max(a,b)/2，则
    cr(B) >= 4e^3/(243ab)。特别地，e >= 4n 时
    cr(B) >= 16e^3/(243n^2)。
    """
    assert BIPARTITE_C4_CROSS == Fraction(1, 16)
    assert BIPARTITE_C4_OPT_CROSS == Fraction(16, 243)
    assert BIPARTITE_C4_PART_CROSS == Fraction(4, 243)
    assert BIPARTITE_C4_OPT_CROSS > M1_TARGET
    assert BIPARTITE_C4_OPT_CROSS < Fraction(1, 10)
    assert BK_CROSS > Fraction(1, 64)

    # 两侧分别以 alpha=9b/(2e)、beta=9a/(2e) 抽样。
    # 令 t=alpha*beta=81ab/(4e^2)，则 3*sqrt(ab)/sqrt(t)=2e/3，
    # 因而 t*cr(B) >= e/3，即 cr(B) >= 4e^3/(243ab)。
    for a, b, e in (
        (8, 8, 36),
        (8, 8, 64),
        (5, 11, 50),
        (11, 5, 50),
        (16, 32, 144),
    ):
        assert 2 * e >= 9 * max(a, b)
        alpha = Fraction(9 * b, 2 * e)
        beta = Fraction(9 * a, 2 * e)
        t = alpha * beta
        lower = BIPARTITE_C4_PART_CROSS * Fraction(e ** 3, a * b)
        assert t == Fraction(81 * a * b, 4 * e ** 2)
        assert t * lower == Fraction(e, 3)
        # 右侧平方根在所选 t 下恰好消去，等价于以下有理恒等式。
        assert 4 * e ** 2 * t == 81 * a * b

    # 由 ab <= n^2/4 得到仅依赖总顶点数的结论。
    for n in (8, 16, 64):
        e = 4 * n
        lower = BIPARTITE_C4_OPT_CROSS * Fraction(e ** 3, n ** 2)
        assert lower == Fraction(1024, 243) * n
        assert lower > 4 * n  # 修正前的保守公式在阈值处只为 4n。

    # n_B=m+r<=2m、I=E+r 时，即使假设 cr(B)<=cr(G)，
    # 主项也只有 4I^3/(243m^2)，弱于 BK 的 25/687，但足以条件性推出 M1。
    assert BIPARTITE_C4_OPT_CROSS / 4 == Fraction(4, 243)
    assert Fraction(4, 243) < BK_CROSS
    return {
        "status": "PROVED_OPTIMIZED_RANDOM_INDUCED_SUBGRAPH",
        "hypothesis": "simple bipartite C4-free graph with e>=4n",
        "planar_edge_bound": "e_planar <= 3v_planar/2 (valid for every vertex count)",
        "left_sampling_probability": "alpha=9b/(2e)",
        "right_sampling_probability": "beta=9a/(2e)",
        "crossing_lower_bound": "4e^3/(243ab) for e>=9*max(a,b)/2",
        "total_vertex_lower_bound": "16e^3/(243n^2) for e>=4n",
        "leading_constant": str(BIPARTITE_C4_OPT_CROSS),
        "threshold_e_over_n": 4,
        "threshold_exact_lower": "(1024/243)n",
        "previous_unconditional_conservative_bound": "e^3/(16n^2)",
        "previous_stronger_additive_bound": "REFUTED_BY_SMALL_INDUCED_SUBGRAPHS",
        "class_A_bridge": "OPEN: need cr(B)<=C*cr(G)+O(m)",
        "even_ideal_bridge_leading_constant": str(Fraction(4, 243)),
        "even_ideal_bridge_improves_BK": False,
        "m1_m2_status": "OPEN",
    }


def reverse_crossing_bridge_audit():
    """审计 (4.9) 与 (4.8a) 组合能否推出 M1/M2，并核对 r/m 结构。"""
    assert REVERSE_C_M1 * M1_TARGET == BIPARTITE_C4_PART_CROSS
    assert REVERSE_C_M2 * M2_TARGET == BIPARTITE_C4_PART_CROSS
    assert REVERSE_C_M1 < 1 and REVERSE_C_M2 < 1
    assert BIPARTITE_C4_PART_CROSS < M1_TARGET < M2_TARGET

    # EHP 球/立方体方向集中都有 r=m：若 p=(a,b,c)，取 q=(b,-a,0)
    # （a=b=0 时取 q=(1,0,0)），则 q 仍在同一个有界整数盒中且 p·q=0。
    ratios = []
    rng = np.random.default_rng(20261201)
    for L in EHP_RATIO_LS:
        pts = load_points("ball", L)
        m = len(pts)
        h = sample_chart(pts, rng)
        _, edge_count, r = build_paths(pts, h)
        assert r == m
        ratios.append({
            "L": L,
            "m": m,
            "r": r,
            "r_over_m": r / m,
            "E": edge_count,
        })

    # 用当前有限界 f_RP2(s)<=2s^(4/3)：u(P)>=c*m^(4/3)
    # 蕴含 r >= (c/2)^(3/4)m。故近极值序列必有 r=Theta(m)。
    alpha_ball = (BALL_RP2_CONST_APPROX / 2.0) ** 0.75
    projective_limsup = (687.0 / 400.0) ** (1.0 / 3.0)
    alpha_limsup = (projective_limsup / 2.0) ** 0.75
    assert 0 < alpha_ball < alpha_limsup < 1

    return {
        "status": "AUDITED_ROUTE_INSUFFICIENT_IN_EXTREMAL_REGIME",
        "bridge": "cr(B) <= C*cr(G)+O(m)",
        "part_lower_constant": str(BIPARTITE_C4_PART_CROSS),
        "required_C_for_M1": str(REVERSE_C_M1),
        "required_C_for_M2": str(REVERSE_C_M2),
        "required_C_note": (
            "both <1; since cr(G)<=cr(B) and cr(G)/m->infty in E/m->infty regime, "
            "any valid universal C must satisfy C>=1-o(1)"
        ),
        "r_equals_m_in_ehp": ratios,
        "r_support_lower_bound": "r >= (u/2)^(3/4)",
        "alpha_for_ball_construction": alpha_ball,
        "alpha_for_current_limsup": alpha_limsup,
        "r_o_m_note": (
            "possible only when u=o(m^(4/3)); then (4.8a) gains factor m/r->infty, "
            "but such sequences are not near-extremal for f_RP2(m)"
        ),
        "m1_m2_status": "OPEN",
    }


def class_a_crossing_geometry_certificate(L=4, seed=20261202):
    """核对 Class A 交叉数的极线交点公式，并量化按交点参数序列的分解。

    阶段 9 证明经关联图 B(P) 的 (4.8a)+(4.9) 桥接不足。本证书改用直接
    几何对象：Class A 的每条边是某条极线 p^perp 上的相邻正交点对，
    两条极线 p^perp、q^perp 至多交于一点 s=[p×q]，故整体交叉数等于
    "交点 s 落在两条极线各自的路径内部"的极线对数。此公式完全不经过
    关联图，因此不产生 (4.9) 的光滑化损失。

    本证书只验证公式与现有逐边实现一致，并给出可用于下界的交点序列
    统计量；不声称已经证明 M1/M2。
    """
    pts = load_points("ball", L)
    m = len(pts)
    h = sample_chart(pts, np.random.default_rng(seed))
    paths, E, r = build_paths(pts, h)

    # 极线 i 的路径参数区间 [lo_i,hi_i]。交点 s=[p_i×p_j] 在 i 上的参数
    # t_{i,j}=(h×p_i)·s/(h·s) 落在开区间内，等价于 s 位于 i 的路径内部。
    active = [i for i in range(m) if len(paths[i]) >= 2]
    lo, hi, dirs = {}, {}, {}
    for i in active:
        pi = pts[i]
        di = np.cross(h, pi)
        dirs[i] = di
        vals = (pts[paths[i]] @ di) / (pts[paths[i]] @ h)
        lo[i], hi[i] = float(vals.min()), float(vals.max())

    # 每对极线同时检查两侧区间：只有两侧都在内部才产生一个交叉。
    # 这与逐边实现一致，且完全绕开关联图 B(P)。
    # 交点 s=[p_i×p_j] 若正比于 P 中某点，则落在路径顶点而非边内部，
    # 不计为交叉。用整数叉积精确判定（EHP 点均为整数）。
    pts_int = np.asarray(pts, dtype=np.int64)

    def is_support_point(s):
        for q in pts_int:
            if np.all(np.cross(s.astype(np.int64), q) == 0):
                return True
        return False

    formula_crossings = 0
    one_side_only = 0
    both_outside = 0
    vertex_touch_pairs = 0
    for a in range(len(active)):
        i = active[a]
        ci = np.cross(pts[i], pts)
        den_i = ci @ h
        for b in range(a + 1, len(active)):
            j = active[b]
            s = ci[j]
            if is_support_point(s):
                vertex_touch_pairs += 1
                continue
            denom = den_i[j]
            if denom == 0:
                continue
            ti = float((dirs[i] @ s) / denom)
            tj = float((dirs[j] @ s) / denom)
            inside_i = lo[i] < ti < hi[i]
            inside_j = lo[j] < tj < hi[j]
            if inside_i and inside_j:
                formula_crossings += 1
            elif inside_i != inside_j:
                one_side_only += 1
            else:
                both_outside += 1
    implemented = drawing_crossing_count(pts, paths, h)
    assert formula_crossings == implemented, (formula_crossings, implemented)

    # 四分解恒等式：所有支撑极线对恰好落入交叉/顶点接触/单侧内部/双侧外部。
    support_pairs = math.comb(r, 2)
    assert (formula_crossings + vertex_touch_pairs +
            one_side_only + both_outside == support_pairs)

    # 顶点接触项精确等于 sum_p C(k_p,2)：若 s=[p×q]∈P，则 p,q 同在
    # s^\perp 上，给出 s 的极线中的一对；反之每对给出唯一 s。
    line_pairs = sum(len(path) * (len(path) - 1) // 2 for path in paths)
    assert vertex_touch_pairs == line_pairs, (vertex_touch_pairs, line_pairs)

    alpha = formula_crossings / support_pairs if support_pairs else 0.0
    c_eff = formula_crossings * m * m / (E ** 3)
    return {
        "L": L,
        "seed": seed,
        "m": m,
        "r": r,
        "E": E,
        "formula_crossings": formula_crossings,
        "implemented_crossings": implemented,
        "formula_matches_implementation": True,
        "one_side_only_pairs": one_side_only,
        "both_outside_pairs": both_outside,
        "vertex_touch_pairs": vertex_touch_pairs,
        "support_pairs": support_pairs,
        "line_pairs_exact": line_pairs,
        "four_way_partition_verified": True,
        "alpha_over_support_pairs": alpha,
        "c_eff": c_eff,
        "m1_target": float(M1_TARGET),
        "m2_target": float(M2_TARGET),
        "c_eff_above_m1": c_eff > float(M1_TARGET),
        "crossing_upper_by_support_pairs": math.comb(r, 2),
        "bypasses_incidence_graph": True,
        "status": "DIRECT_GEOMETRIC_FORMULA_VERIFIED",
    }


def alpha_beta_duality_certificate(L=12, seed=20261202):
    """核对阶段 10.7 的 alpha-beta 对偶恒等式与 M1/M2 门槛。

    c_eff = K*m^2/E^3 = alpha / (2*(2*beta - m^(-1/3))^3) -> alpha/(16 beta^3)。
    这把 M1/M2 翻译成 alpha >= 0.8 beta^3 / 1.6 beta^3，并说明
    BK 常数 25/687 恰是 alpha=1、beta=(687/400)^(1/3) 的极端值。
    """
    pts = load_points("ball", L)
    m = len(pts)
    h = sample_chart(pts, np.random.default_rng(seed))
    paths, E, r = build_paths(pts, h)
    u = (E + r) // 2
    K = drawing_crossing_count(pts, paths, h)
    C = math.comb(r, 2)
    beta = u / m ** (4 / 3)
    alpha = K / C
    c_eff = K * m * m / E ** 3
    dual = alpha * (1 - 1 / m) / (2 * (2 * beta - m ** (-1 / 3)) ** 3)
    assert abs(dual - c_eff) < 1e-6, (dual, c_eff)
    assert alpha <= 1

    bk = float(BK_CROSS)
    beta_upper = (687 / 400) ** (1 / 3)
    assert abs(1 / (16 * beta_upper ** 3) - bk) < 1e-12
    m1_beta = (20 / 16) ** (1 / 3)
    m2_beta = (10 / 16) ** (1 / 3)
    return {
        "L": L,
        "m": m,
        "beta": beta,
        "alpha": alpha,
        "c_eff": c_eff,
        "duality_prediction": dual,
        "duality_matches": True,
        "m1_threshold_alpha": 0.8 * beta ** 3,
        "m2_threshold_alpha": 1.6 * beta ** 3,
        "m1_needed_beta_upper": m1_beta,
        "m2_needed_beta_upper": m2_beta,
        "bk_is_alpha1_extreme": True,
        "bk_constant": str(BK_CROSS),
        "current_projective_upper": beta_upper,
        "tension_note": (
            "at beta=current upper, M1 needs alpha>=1.374>1: impossible; "
            "M1/M2 can only hold in lower-beta near-extremal regime"
        ),
        "status": "DUALITY_VERIFIED_TENSION_OPEN",
    }


def crossing_constants():
    assert C4_CROSS > M1_TARGET
    assert 6272 * 20 > 114075
    proj = Fraction(114075, 100352)
    sphere = Fraction(114075, 1568)
    return {
        "c4_free_crossing": str(C4_CROSS),
        "c4_free_float": float(C4_CROSS),
        "m1_target": str(M1_TARGET),
        "m1_closed_if_c4_free": True,
        "bk_crossing": str(BK_CROSS),
        "improved_projective_limsup_cube": str(proj),
        "improved_sphere_limsup_cube": str(sphere),
        "improved_projective_limsup": float(proj) ** (1 / 3),
        "improved_sphere_limsup": float(sphere) ** (1 / 3),
        "conditional_on": "Class A graph being C4-free (FALSE, see counterexample)",
    }


def random_subset_check(L=4, trials=3):
    """在 EHP 球构造上核对 f(m) >= f(n)m(m-1)/(n(n-1)) 的构造侧一致性。"""
    pts = primitive_ball_directions(L)
    m = len(pts)
    rng = np.random.default_rng(20261130)
    records = []
    for t in range(trials):
        h = sample_chart(pts, rng)
        paths, edge_count, r = build_paths(pts, h)
        for frac in (0.5, 0.7, 0.9):
            k = int(frac * m)
            rhs = edge_count * k * (k - 1) / (m * (m - 1))
            observed = []
            for _ in range(20):
                sub = rng.choice(m, size=k, replace=False)
                sub_edges = 0
                for path in paths:
                    positions = {int(idx): j for j, idx in enumerate(path)}
                    for idx in sub:
                        j = positions.get(int(idx))
                        if j is not None and j > 0 and int(path[j - 1]) in set(sub.tolist()):
                            sub_edges += 1
                observed.append(sub_edges)
            assert max(observed) >= rhs - 1e-9
            records.append({"frac": frac, "rhs": round(rhs, 2), "max_observed": max(observed)})
    return {"L": L, "m": m, "checks": records, "status": "CONSISTENT"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--skip-sampling", action="store_true")
    args = ap.parse_args()
    result = {
        "counterexample": exact_c4_counterexample(),
        "generic_k4": generic_k4_universality_certificate(),
        "dense_universality": dense_universality_certificate(),
        "bipartite_c4_free_crossing": bipartite_c4_free_crossing_certificate(),
        "reverse_crossing_bridge": reverse_crossing_bridge_audit(),
        "class_a_crossing_geometry": [
            class_a_crossing_geometry_certificate(L) for L in (2, 3, 4)
        ],
        "alpha_beta_duality": alpha_beta_duality_certificate(),
        "crossing": crossing_constants(),
        "ball_l4": ball_l4_exact_c4_count(),
        "smooth_increment": smooth_increment_counterexample(),
    }
    if not args.skip_sampling:
        result["random_subset"] = random_subset_check()
    if args.json:
        print(json.dumps(result, indent=2, ensure_ascii=False))
    else:
        ce = result["counterexample"]
        print("无 C4 引理反例：状态", ce["status"])
        print("  4-圈:", " - ".join(ce["c4"]))
        print("  非正交图的边:", " ".join(ce["edges_not_in_orthogonality_graph"]))
        generic = result["generic_k4"]
        print("\nClass A 普遍性见证:", generic["status"])
        print("  K4 边数:", len(generic["K4_edges"]), "总边数:", generic["edge_count"])
        dense = result["dense_universality"]
        print("  高密度拼接:", dense["status"])
        print("  m/E:", dense["total_vertices"], dense["total_edges"],
              "E/m =", dense["edge_vertex_ratio"])
        print("  跨分量边:", dense["cross_component_edges"], "含 K4:", dense["contains_K4"])
        bip = result["bipartite_c4_free_crossing"]
        print("\n二分 C4-free crossing 引理:", bip["status"])
        print("  下界:", bip["crossing_lower_bound"])
        print("  即使假设路径图到关联图的理想归约，主常数仍弱于 BK:",
              bip["even_ideal_bridge_improves_BK"])
        rev = result["reverse_crossing_bridge"]
        print("\n反向 crossing 桥接审计:", rev["status"])
        print("  (4.8a) 达 M1/M2 分别需要 C <=",
              rev["required_C_for_M1"], "/", rev["required_C_for_M2"])
        print("  但 cr(G)<=cr(B) 且 cr(G)/m->infty 蕴含 C>=1-o(1)")
        print("  EHP r/m:", [row["r_over_m"] for row in rev["r_equals_m_in_ehp"]])
        print("  近极值支持下界 r/m >= (c/2)^(3/4):",
              rev["alpha_for_ball_construction"], "/", rev["alpha_for_current_limsup"])
        geo = result["class_a_crossing_geometry"]
        print("\nClass A 直接几何交叉公式（绕开关联图）:")
        for row in geo:
            print(f"  L={row['L']}: cr={row['formula_crossings']}=实现值, "
                  f"四分解 cr+V+one+out=C(r,2), "
                  f"alpha={row['alpha_over_support_pairs']:.4f}, "
                  f"c_eff={row['c_eff']:.4f}")
        print("  勘误：V/C(r,2) 随 L 单调下降 (0.846->0.132)，V 渐近低阶，不是同阶障碍")
        duo = result["alpha_beta_duality"]
        print("\nalpha-beta 对偶（M1/M2 的真实难度坐标）:")
        print(f"  L={duo['L']}: beta={duo['beta']:.4f}, alpha={duo['alpha']:.4f}, "
              f"c_eff={duo['c_eff']:.6f}, 对偶预测={duo['duality_prediction']:.6f}")
        print("  M1<=>alpha>=0.8beta^3, M2<=>alpha>=1.6beta^3; "
              "BK=25/687 恰是 alpha=1 极端值")
        print("  张力：beta 接近当前上界 1.198 时 M1 需 alpha>1，不可能 -> 需附加 beta 范围")
        print("  极线顺序:")
        for p, seq in ce["polar_orders"].items():
            print(f"    ℓ_{p}: " + ", ".join(f"{q}({t})" for q, t in seq))
        cr = result["crossing"]
        print("\nC4-free crossing 常数:", cr["c4_free_crossing"], ">", cr["m1_target"])
        print("  射影 limsup 改进上界 ≈", cr["improved_projective_limsup"])
        print("  球面 limsup 改进上界 ≈", cr["improved_sphere_limsup"])
        print("  前提不成立：Class A 图确实含 C4")
        ball = result["ball_l4"]
        print("\n球 L=4 精确 C4 计数:", ball["exact_C4"], f"(m={ball['m']}, E={ball['E']})")
        smooth = result["smooth_increment"]
        print("\n稳定增量不足反例（数值核对）:", smooth["status"])
        print("  最差超可加余量:", smooth["worst_superadditive_slack"], "于", smooth["worst_pair"])
        print("  整数化后最差超可加余量:", smooth["worst_integer_superadditive_slack"])
        print("  最大归一化增量:", smooth["max_normalized_increment"])
        print("  整数化后最大归一化增量:", smooth["max_integer_normalized_increment"])
        print("  归一化比值 liminf/limsup:", smooth["liminf_ratio"], "/", smooth["limsup_ratio"])
        if "random_subset" in result:
            print("\n随机子集结构约束：", result["random_subset"]["status"])


if __name__ == "__main__":
    main()
