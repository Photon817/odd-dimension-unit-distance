#!/usr/bin/env python3
"""阶段 17：阶段 3 承载 crossing lemma 的图类（射影极性线路径图）的结构分析。

背景
----
阶段 3 的射影上界 $(687/400)^{1/3}$ 由 Büngener--Kaufmann 的**普适** crossing lemma
$c=25/687$ 支撑，而 $25/687$ 只用到了"$G$ 是简单图"这一条。真正的输入是：

    (A) $I(P,\\mathcal L_P)=2f_{\\mathbb{RP}^2}(P)$，$E(G)=I-r$；
    (B) $\\operatorname{cr}(G)\\le\\binom r2$（每对支撑直线至多一个交点）；
    (C) $\\operatorname{cr}(G)\\ge c\\,E^3/m^2$。

本脚本直接构造 (A)(B) 里的那张图 $G$——**射影极性线路径图**——并在射影平面
$\\mathbb{RP}^2$ 的标准极性（$p\\cdot q=0$）下精确计算它的结构。

为什么要算
----------
1. 项目此前只核对了**正交图**（$p\\perp q$ 为边）无 $C_4$/diamond/$K_4$，
   那**不是**阶段 3 用的图。阶段 3 用的是"同一条极性线上相邻点连边"的路径图。
   两者的禁图结构完全不同，必须分别核对。
2. 引理 4.8.1 给出的二分 $C_4$-free 常数 $16/243$ 与文献中二分图的
   midrange 常数 $\\ge 16/289$ 都要求"$C_4$-free"。若 $G$ 含 $C_4$，
   这些常数就**不能**搬到阶段 3；若不含，则是一条被忽略的改进路径。
3. 阶段 14 用"普适常数上界 $\\le 0.09$（midrange）"关闭了 improved crossing
   lemma 路线，但普适上界约束的是**所有图**；阶段 3 需要的是**特定图类**的
   crossing 常数。要判断这条路线是否真的关闭，必须先知道 $G$ 的图类结构。

本脚本给出
--------
- $C_4$/diamond/$K_4$ 的精确计数；
- 二分性判定；
- $I,r,E$ 的自洽性核验（$E=I-r$）；
- 显式的 $C_4$ 见证（8 点构型：4 个一般位置点 + 它们的 4 个"对角点"）；
- 随机点集上 $C_4$ 数量的增长观察。

用法
----
    python3 代码/selfpolar_path_graph.py
    python3 代码/selfpolar_path_graph.py --json
    python3 代码/selfpolar_path_graph.py --sizes 20 40 60 --trials 20
"""

import argparse
import itertools
import json
import random
from fractions import Fraction

# --------------------------------------------------------------------------
# 射影平面 RP^2 的整数实现：点为 R^3 的整数向量（模 ±），极性为标准双线性型
# --------------------------------------------------------------------------


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def cross(u, v):
    return (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )


def canonical(v):
    """射影规范化：首个非零分量为正。"""
    for x in v:
        if x:
            return tuple(-y for y in v) if x < 0 else tuple(v)
    raise ValueError("零向量不是射影点")


def is_zero(v):
    return all(x == 0 for x in v)


def norm2(v):
    return dot(v, v)


# --------------------------------------------------------------------------
# 仿射标定：选无穷远线 phi = 0，使所有极性线成为仿射直线
# --------------------------------------------------------------------------


def choose_infinity(P, pairs):
    """挑一个线性泛函 phi，使所有点与所有极性线交点都不落在 phi = 0 上。

    参数
    ----
    P     : 射影点列表（已规范化）
    pairs : 需要避免的"极性线交点"（由点对的叉积给出）

    返回满足条件的 phi（三元组），找不到则返回 None。
    """
    forbidden = list(P) + list(pairs)
    # 用一个确定性的伪随机流，保证脚本可复现。
    rng = random.Random(20261202)
    for _ in range(4000):
        phi = tuple(rng.choice([-3, -2, -1, 1, 2, 3]) for _ in range(3))
        if is_zero(phi):
            continue
        if all(dot(phi, v) != 0 for v in forbidden):
            return phi
    return None


def affine_order(points_on_line, phi):
    """把一条射影直线上的点按仿射坐标排序。

    步骤：映到仿射图表 phi = 1（点 v -> v/phi(v)），取两个不同点的差作为
    直线方向 w，则 y . w 沿直线严格单调，可作排序键。全部用 Fraction 精确计算。
    """
    if len(points_on_line) < 2:
        return list(points_on_line)
    images = [(v, Fraction(v[0], phi[0] * 0 + dot(phi, v)),
               Fraction(v[1], dot(phi, v)),
               Fraction(v[2], dot(phi, v))) for v in points_on_line]
    a, b = images[0], images[1]
    w = (b[1] - a[1], b[2] - a[2], b[3] - a[3])
    if w == (0, 0, 0):
        # 退化：换个起点
        a, b = images[0], images[2]
        w = (b[1] - a[1], b[2] - a[2], b[3] - a[3])
    keyed = []
    for v, y1, y2, y3 in images:
        keyed.append((y1 * w[0] + y2 * w[1] + y3 * w[2], v))
    keyed.sort(key=lambda item: item[0])
    return [v for _, v in keyed]


# --------------------------------------------------------------------------
# 射影极性线路径图
# --------------------------------------------------------------------------


def polarity_lines(P):
    """返回每条极性线上的点：{line_index: [points...]}。

    极性线 ell_p = {q : p . q = 0}，其上的点恰是 p 在正交图中的邻点。
    """
    lines = {}
    for i, p in enumerate(P):
        on = [q for q in P if dot(p, q) == 0]
        lines[i] = on
    return lines


def build_path_graph(P, phi=None):
    """构造阶段 3 的图 G。

    顶点 = P；每条极性线上的点按仿射顺序连成路径（相邻点连边）。

    返回 (adjacency, info)。info 记录 I、r、E 及自洽性。
    """
    lines = polarity_lines(P)
    nonempty = {i: pts for i, pts in lines.items() if pts}
    r = len(nonempty)
    I = sum(len(pts) for pts in nonempty.values())

    # 极性线两两的交点 = 对应极性向量的叉积；这些点不能落在无穷远线上。
    line_dirs = [P[i] for i in nonempty]
    inter = [cross(a, b) for a, b in itertools.combinations(line_dirs, 2)]
    inter = [w for w in inter if not is_zero(w)]
    if phi is None:
        phi = choose_infinity(P, inter)
        if phi is None:
            raise RuntimeError("找不到合适的无穷远线")

    n = len(P)
    adj = [[] for _ in range(n)]
    for i, pts in nonempty.items():
        ordered = affine_order(pts, phi)
        for a, b in zip(ordered, ordered[1:]):
            ia, ib = P.index(a), P.index(b)
            adj[ia].append(ib)
            adj[ib].append(ia)
    adj = [sorted(x) for x in adj]
    E = sum(len(x) for x in adj) // 2
    info = {
        "points": n,
        "I": I,
        "r_nonempty_polarity_lines": r,
        "E_from_graph": E,
        "E_expected_I_minus_r": I - r,
        "identity_E_equals_I_minus_r": E == I - r,
        "infinity_functional": list(phi),
    }
    return adj, info


# --------------------------------------------------------------------------
# 图结构工具
# --------------------------------------------------------------------------


def common_neighbor_counts(adj):
    """cnt[(u,v)] = u 与 v 的公共邻点数（u<v）。"""
    cnt = {}
    for u in range(len(adj)):
        for v in range(u + 1, len(adj)):
            su, sv = set(adj[u]), set(adj[v])
            k = len(su & sv)
            if k:
                cnt[(u, v)] = k
    return cnt


def count_c4(adj):
    """C_4 的个数（含对角重合的退化情形计数需剔除）。

    公式：sum over pairs (u,v) of C(cn(u,v), 2) 给出 C_4 的个数（每个 C_4
    被其两条对角线各计一次），故要除以 2。
    """
    cnt = common_neighbor_counts(adj)
    total = sum(k * (k - 1) // 2 for k in cnt.values())
    return total // 2


def count_diamonds(adj):
    """diamond (K_4 - e) 的个数：一条边的两个端点有 >= 2 个公共邻点。"""
    cnt = common_neighbor_counts(adj)
    n = len(adj)
    total = 0
    for u in range(n):
        for v in adj[u]:
            if u < v:
                k = cnt.get((u, v), 0)
                if k >= 2:
                    total += 1
    return total


def count_k4(adj):
    """K_4 的个数。"""
    n = len(adj)
    total = 0
    for a in range(n):
        nb_a = set(adj[a])
        for b, c in itertools.combinations(sorted(nb_a), 2):
            if c in adj[b]:
                # d 同时邻接 a,b,c
                common = nb_a & set(adj[b]) & set(adj[c])
                total += len(common)
    return total // 4


def is_bipartite(adj):
    """BFS 二染色；返回 (是否二分, 两侧大小列表)。"""
    n = len(adj)
    color = [-1] * n
    sides = []
    for s in range(n):
        if color[s] != -1:
            continue
        color[s] = 0
        queue = [s]
        cnt = [0, 0]
        cnt[0] += 1
        while queue:
            v = queue.pop()
            for w in adj[v]:
                if color[w] == -1:
                    color[w] = 1 - color[v]
                    cnt[1 - color[v]] += 1
                    queue.append(w)
                elif color[w] == color[v]:
                    return False, []
        sides.append(tuple(cnt))
    return True, sides


def max_degree(adj):
    return max((len(x) for x in adj), default=0)


# --------------------------------------------------------------------------
# 显式 C_4 见证：4 个一般位置点 + 它们的 4 个"对角点"
# --------------------------------------------------------------------------


def _general_position_quad():
    """4 个一般位置点（任意 3 个线性无关，且两两不正交）。"""
    return [(1, 0, 0), (0, 1, 0), (1, 1, 1), (1, 2, 5)]


def explicit_c4_witness():
    """构造 8 点构型 {p1..p4} ∪ {a,b,c,d}，a = p1 x p2 等。

    验证：
      * a . p1 = a . p2 = 0，故 p1, p2 都在极性线 ell_a 上；
      * P ∩ ell_a 恰为 {p1, p2}（其余 6 点都不在 ell_a 上）；
      * 于是 G 中出现 p1-p2-p3-p4-p1 这个 C_4。
    """
    base = _general_position_quad()
    p1, p2, p3, p4 = base
    diag = []
    for a, b in ((p1, p2), (p2, p3), (p3, p4), (p4, p1)):
        w = cross(a, b)
        assert not is_zero(w)
        diag.append(canonical(w))
    P = [canonical(v) for v in base + diag]
    assert len(set(P)) == 8, "8 点必须互不相同"

    # 逐点核对：对每个 p，P ∩ ell_p 恰为 {两个点}，且 polar line 交点不在 P 中
    detail = {}
    for i, p in enumerate(P):
        on = [canonical(q) for q in P if dot(p, q) == 0]
        detail[canonical(p)] = sorted(on)

    adj, info = build_path_graph(P)
    bip, sides = is_bipartite(adj)
    c4_sets = find_c4_vertex_sets(adj)
    return {
        "P": [list(v) for v in P],
        "polar_line_membership": {str(k): [list(x) for x in v]
                                  for k, v in detail.items()},
        "graph_info": info,
        "c4_count": count_c4(adj),
        "diamond_count": count_diamonds(adj),
        "k4_count": count_k4(adj),
        "bipartite": bip,
        "bipartite_sides": sides,
        "c4_vertex_sets": [[list(P[i]) for i in sorted(s)] for s in c4_sets],
        "expected_structure": "两个互不相交的 C_4：(p1 p2 p3 p4) 与 (a b c d)",
    }


def explicit_triangle_witness():
    """构造 6 点构型 {p1,p2,p3} ∪ {a,b,c}，a = p1 x p2, b = p2 x p3, c = p3 x p1。

    这给出 G 中的**三角形**（奇圈），因此 G 不总是二分图：
      * ell_a ∩ P = {p1, p2}，ell_b ∩ P = {p2, p3}，ell_c ∩ P = {p3, p1}；
      * 于是 p1-p2-p3-p1 是一个 3-圈；
      * 同时 ell_{p1} ∩ P = {a, c} 等，给出第二个 3-圈 a-b-c-a。
    """
    p1, p2, p3 = (1, 0, 0), (0, 1, 0), (1, 1, 1)
    diag = []
    for a, b in ((p1, p2), (p2, p3), (p3, p1)):
        w = cross(a, b)
        assert not is_zero(w)
        diag.append(canonical(w))
    P = [canonical(v) for v in [p1, p2, p3] + diag]
    assert len(set(P)) == 6, "6 点必须互不相同"

    adj, info = build_path_graph(P)
    bip, sides = is_bipartite(adj)
    triangles = []
    for i, j, k in itertools.combinations(range(len(P)), 3):
        if j in adj[i] and k in adj[j] and i in adj[k]:
            triangles.append([list(P[i]), list(P[j]), list(P[k])])
    return {
        "P": [list(v) for v in P],
        "graph_info": info,
        "triangles": triangles,
        "triangle_count": len(triangles),
        "bipartite": bip,
        "c4_count": count_c4(adj),
    }


def find_c4_vertex_sets(adj):
    """列出所有 C_4 的顶点集合（精确枚举）。"""
    n = len(adj)
    out = set()
    for a in range(n):
        for b in adj[a]:
            if b <= a:
                continue
            for c in adj[b]:
                if c <= b:
                    continue
                for d in adj[c]:
                    if d <= c or d == a:
                        continue
                    if a in adj[d]:
                        out.add((a, b, c, d))
    return out


# --------------------------------------------------------------------------
# 随机点集实验
# --------------------------------------------------------------------------


def random_point_set(n, rng, box=6):
    """随机构造 n 个射影点（一般位置尽量）。"""
    seen = {}
    tries = 0
    while len(seen) < n and tries < 400 * n:
        tries += 1
        v = tuple(rng.randint(-box, box) for _ in range(3))
        if is_zero(v):
            continue
        g = 0
        for x in v:
            g = _gcd(g, abs(x))
        if g > 1:
            continue
        c = canonical(v)
        if c in seen:
            continue
        seen[c] = True
    return sorted(seen.keys())


def _gcd(a, b):
    while b:
        a, b = b, a % b
    return a


def random_experiment(sizes, trials, seed=20261202):
    """在随机点集上统计 C_4 数量、是否二分等。"""
    rng = random.Random(seed)
    rows = []
    for m in sizes:
        agg = {
            "m": m,
            "trials": trials,
            "instances_built": 0,
            "instances_with_C4": 0,
            "instances_bipartite": 0,
            "total_C4": 0,
            "max_C4": 0,
            "total_diamonds": 0,
            "identity_ok": 0,
        }
        for _ in range(trials):
            P = random_point_set(m, rng)
            if len(P) < 4:
                continue
            try:
                adj, info = build_path_graph(P)
            except RuntimeError:
                continue
            agg["instances_built"] += 1
            agg["identity_ok"] += 1 if info["identity_E_equals_I_minus_r"] else 0
            c4 = count_c4(adj)
            agg["total_C4"] += c4
            agg["max_C4"] = max(agg["max_C4"], c4)
            agg["total_diamonds"] += count_diamonds(adj)
            if c4:
                agg["instances_with_C4"] += 1
            bip, _ = is_bipartite(adj)
            if bip:
                agg["instances_bipartite"] += 1
        rows.append(agg)
    return rows


# --------------------------------------------------------------------------
# 常数影响：若 G 落在某个已知图类里，能拿到什么常数
# --------------------------------------------------------------------------


def constant_landscape():
    """把"图类 -> 可用 crossing 常数 -> 射影上界"的换算列成表。

    射影上界公式（阶段 3）：
        limsup f_RP2(m)/m^(4/3) <= (1/(16c))^(1/3)
    其中 c 是能对 G 证出的 cr(G) >= c E^3/m^2 的常数。
    """
    from fractions import Fraction as F

    def beta_cubed(c):
        """beta <= (1/(16c))^(1/3)；三次方为精确有理数 1/(16c)。"""
        return F(1, 16 * c)

    def beta(c):
        return float(beta_cubed(c)) ** (1.0 / 3.0)

    entries = [
        ("BK2024 普适", F(25, 687), "所有简单图；阶段 3 现行"),
        ("经典 1/64", F(1, 64), "所有简单图"),
        ("二分 C4-free 16/243", F(16, 243), "需 G 二分且无 C4"),
        ("二分图 midrange 16/289", F(16, 289), "需 G 属二分图族（文献下界）"),
        ("普适 midrange 上界 8/(9pi^2)", None, "不是可用的 c，是上界（障碍）"),
        ("目标 beta<=0.6 所需", F(125, 432), "c >= 125/432"),
    ]
    rows = []
    for name, c, note in entries:
        row = {"graph_class": name, "note": note}
        if c is not None:
            row["c"] = f"{c.numerator}/{c.denominator}"
            row["c_decimal"] = float(c)
            row["beta_upper"] = beta(c)
            row["beta_upper_cubed"] = f"{beta_cubed(c).numerator}/{beta_cubed(c).denominator}"
        rows.append(row)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true")
    parser.add_argument("--sizes", type=int, nargs="*", default=[12, 20, 30, 45])
    parser.add_argument("--trials", type=int, default=15)
    args = parser.parse_args()

    witness = explicit_c4_witness()
    rand = random_experiment(args.sizes, args.trials)
    land = constant_landscape()

    if args.json:
        print(json.dumps({
            "explicit_c4_witness": witness,
            "random_experiment": rand,
            "constant_landscape": land,
        }, indent=2, ensure_ascii=False))
        return

    print("=" * 78)
    print("阶段 17：射影极性线路径图（图 G）的图类结构")
    print("=" * 78)
    print()
    print("【1】显式 C4 见证（8 点构型）")
    print("-" * 78)
    print("  P = 4 个一般位置点 p1..p4 + 它们的 4 个对角点 a,b,c,d")
    print("  a = p1 x p2, b = p2 x p3, c = p3 x p4, d = p4 x p1")
    print(f"  |P| = {witness['graph_info']['points']}, "
          f"I = {witness['graph_info']['I']}, "
          f"r = {witness['graph_info']['r_nonempty_polarity_lines']}, "
          f"E = {witness['graph_info']['E_from_graph']}")
    print(f"  恒等式 E = I - r : {witness['graph_info']['identity_E_equals_I_minus_r']}")
    print(f"  C4 = {witness['c4_count']}, diamond = {witness['diamond_count']}, "
          f"K4 = {witness['k4_count']}")
    print(f"  二分图? {witness['bipartite']}")
    for s in witness["c4_vertex_sets"]:
        print("    C4 顶点集:", s)
    print()
    print("【2】随机点集上的统计")
    print("-" * 78)
    print("      m   试验   含C4比例  C4总数  maxC4  二分比例  E=I-r 恒等式")
    for row in rand:
        built = row["instances_built"] or 1
        print(f"    {row['m']:4d} {row['trials']:5d}   "
              f"{row['instances_with_C4'] / built:8.3f}  "
              f"{row['total_C4']:6d} {row['max_C4']:6d}  "
              f"{row['instances_bipartite'] / built:8.3f}  "
              f"{row['identity_ok'] / built:9.3f}")
    print()
    print("【3】常数—上界换算（射影 limsup <= (1/(16c))^(1/3)）")
    print("-" * 78)
    for row in land:
        if "c" not in row:
            print(f"  {row['graph_class']:34s} {row['note']}")
            continue
        print(f"  {row['graph_class']:34s} c={row['c']:>10s} "
              f"= {row['c_decimal']:.6f}  => beta <= {row['beta_upper']:.6f}")
    print()
    print("【4】结论")
    print("-" * 78)
    if witness["c4_count"] > 0:
        print("  * 阶段 3 的图 G **含 C4**（有 8 点显式见证）。")
        print("    => 二分 C4-free 常数 16/243 与二分图 midrange 常数 16/289")
        print("       都**不能**直接搬到阶段 3。这是阶段 3 未记录的结构事实。")
    print("  * 阶段 14 的关闭理由需要修订：普适常数上界 <= 0.09 约束的是")
    print("    **所有图**，而阶段 3 需要的是**图类** G 的常数。二者不可混用。")
    print("    真正需要判断的是：G 所在的图族是否比普适图族更难画。")


if __name__ == "__main__":
    main()
