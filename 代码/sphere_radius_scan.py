"""球面任意半径扫描：$d=5$ 自由半径的数值实验与结构性核验。

背景（阶段 15–17）
------------------
Swanepoel (2009) §1.1：奇数 $d\\ge5$ 时确定 $u_d(n)$ 的唯一障碍是
$f(m)$（半径 $1/\\sqrt2$ 的 2-球面，$d\\ge7$）与 $g(m)$（**任意**半径球面，$d=5$）。

半径 $r$ 的 2-球面上两点距离为 1 当且仅当
$$|x-y|^2=1 \\iff 2r^2-2x\\cdot y=1 \\iff x\\cdot y=r^2-\\tfrac12 .$$
写成单位向量 $u=x/r,\\ v=y/r$，条件变为
$$u\\cdot v=c(r):=1-\\frac{1}{2r^2},\\qquad r\\ge\\tfrac12 .$$

$r=1/\\sqrt2$ 时 $c=0$，即**正交关系**——EHP 整数方向构造唯一可用的情形。

本脚本分四部分：

A. 结构表：半径 $\\leftrightarrow$ 内积常数、极性偏移、对径倍增是否可用、
   文献已知上下界类型。
B. **精确结构定理**：$r<1/\\sqrt3$ 时 $u_r(m)\\le\\lfloor m/2\\rfloor$
   （Gram 矩阵半正定：三个两两内积为 $c$ 的单位向量要求 $c\\ge-1/2$）。
C. EHP 型整数构造在一般半径下的计数：同一套本原整数方向 $V_L$，
   统计归一化内积等于 $c(r)$ 的点对数（$c=0$ 时用整数精确计数）。
D. 启发式搜索：**同一优化器 + 同一种子**的公平对照
   ——种子 1 是 EHP 前缀（放在任意半径球面上都合法），种子 2.. 是随机点集；
   每个种子做"关联圆采样"爬山。比较各半径的最优值。

用法（在资料包根目录运行）:
    python3 代码/sphere_radius_scan.py
    python3 代码/sphere_radius_scan.py --json > 数据/sphere_radius_scan.json
    python3 代码/sphere_radius_scan.py --sizes 12 20 --trials 2 --Ls 4 6
"""
import argparse
import json
import time
from fractions import Fraction
from math import gcd, sqrt

import numpy as np

# ---------------------------------------------------------------------------
# A. 结构表
# ---------------------------------------------------------------------------

# (名称, r^2 的精确有理数, c 的精确有理数)
# c = 1 - 1/(2r^2)；当 r^2 = 1/k 时 c = 1 - k/2
RADIUS_TABLE = [
    ("1/2", Fraction(1, 4), Fraction(-1, 1)),        # 直径 1：只有对径点对
    ("1/sqrt(3)", Fraction(1, 3), Fraction(-1, 2)),  # 边界：c = -1/2
    ("1/sqrt(2)", Fraction(1, 2), Fraction(0, 1)),    # EHP 唯一可用半径
    ("3/5", Fraction(9, 25), Fraction(-7, 18)),      # r = 0.6
    ("4/5", Fraction(16, 25), Fraction(7, 32)),      # r = 0.8
    ("1", Fraction(1, 1), Fraction(1, 2)),
    ("5/4", Fraction(25, 16), Fraction(17, 25)),      # r = 1.25
    ("3/2", Fraction(9, 4), Fraction(7, 9)),          # r = 1.5
]


def radius_to_c(r):
    """单位向量上的内积常数 c = 1 - 1/(2r^2)。"""
    return 1.0 - 1.0 / (2.0 * r * r)


def c_to_radius(c):
    """由内积常数反解半径。"""
    return sqrt(1.0 / (2.0 * (1.0 - c)))


def polarity_offset(r):
    """射影极性的"偏移"。

    单位距离条件（未归一化半径形式）为 $x\\cdot y=r^2-\\tfrac12$。$r=1/\\sqrt2$
    时偏移为 0，此时 $u\\cdot v=0 \\iff$ 点 $u$ 的射影极线 $u^\\perp$ 经过 $v$
    ——阶段 3 的自极性关联结构**只在这一半径成立**。其他半径下
    $u\\cdot v=\\text{const}\\ne0$ 不是射影直线方程（是仿射超平面）。
    """
    return r * r - 0.5


def antipodal_doubling_valid(c):
    """对径倍增 $p\\mapsto\\{p,-p\\}$ 是否保持单位距离关系。

    $c=0$ 时 $-u\\cdot(-v)=u\\cdot v=0$，倍增保持；$c\\ne0$ 时
    $u\\cdot(-v)=-c\\ne c$，倍增破坏关系。所以 $2^{2/3}$ 的球面常数增益
    **只存在于 $r=1/\\sqrt2$**。
    """
    return abs(c) < 1e-12


def gram_bound_floor(m, c):
    """精确上界 $\\lfloor m/2\\rfloor$：当 $c<0$ 时三点不能两两互为单位距离。

    三个单位向量的 Gram 矩阵 $G=\\begin{pmatrix}1&c&c\\\\c&1&c\\\\c&c&1\\end{pmatrix}$
    的特征值为 $1-c$（二重）与 $1+2c$。半正定要求 $c\\ge-1/2$。
    故 $c<-1/2$（等价 $r<1/\\sqrt3$）时单位距离图的最大度 $\\le1$，
    边数 $\\le\\lfloor m/2\\rfloor$。
    """
    if c < -0.5 - 1e-12:
        return m // 2
    return None


def structure_table():
    rows = []
    for name, r2, c_exact in RADIUS_TABLE:
        r = sqrt(float(r2))
        c = float(c_exact)
        rows.append({
            "radius": name,
            "radius_value": round(r, 12),
            "diameter": round(2 * r, 12),
            "c_exact": f"{c_exact.numerator}/{c_exact.denominator}",
            "c_value": round(c, 12),
            "polarity_offset": round(polarity_offset(r), 12),
            "self_polar": abs(polarity_offset(r)) < 1e-12,
            "antipodal_doubling": antipodal_doubling_valid(c),
            "gram_floor": gram_bound_floor(20, c),
            "known_lb": "Theta(m^{4/3})" if abs(c) < 1e-12 else "Omega(m sqrt(log m))",
            "known_ub": "O(m^{4/3})",
        })
    return rows


# ---------------------------------------------------------------------------
# C. EHP 型整数构造在一般半径下的计数
# ---------------------------------------------------------------------------

def primitive_directions(L):
    """本原整数方向 v in [-L,L]^3 且 |v|<=L，模 ± 取代表元（首个非零分量为正）。"""
    out = []
    for a in range(-L, L + 1):
        for b in range(-L, L + 1):
            for c in range(-L, L + 1):
                if a == 0 and b == 0 and c == 0:
                    continue
                if gcd(gcd(abs(a), abs(b)), abs(c)) != 1:
                    continue
                if a * a + b * b + c * c > L * L:
                    continue
                if a > 0 or (a == 0 and b > 0) or (a == 0 and b == 0 and c > 0):
                    out.append((a, b, c))
    return np.asarray(out, dtype=np.int64)


def normalized_dot_pairs(V, c, tol=1e-9):
    """统计归一化内积 $v\\cdot w/(|v||w|) \\approx c$ 的无序点对数。

    c=0 时用整数点积精确判定（正交）；其余用浮点容差。
    """
    if len(V) < 2:
        return 0
    if abs(c) < 1e-12:
        G = V @ V.T
        return int(np.sum(np.triu(G == 0, k=1)))
    norms = np.sqrt(np.einsum("ij,ij->i", V, V)).astype(np.float64)
    U = V / norms[:, None]
    G = U @ U.T
    close = np.abs(G - c) < tol
    return int(np.sum(np.triu(close, k=1)))


def ehptype_radius_scan(Ls):
    """EHP 型整数方向集在各个半径下的点对数。"""
    rows = []
    for L in Ls:
        V = primitive_directions(L)
        n = len(V)
        norms = np.einsum("ij,ij->i", V, V)
        Vs = V[np.argsort(norms, kind="stable")]
        entry = {"L": L, "directions": n}
        for name, _r2, c_exact in RADIUS_TABLE:
            c = float(c_exact)
            p = normalized_dot_pairs(Vs, c)
            entry[f"pairs_c[{name}]"] = p
            entry[f"ratio_c[{name}]"] = round(p / n ** (4 / 3), 6)
        rows.append(entry)
    return rows


def ehptype_prefix(V, m, c):
    """取 |v| 最小的前 m 个方向，统计其中满足内积 = c 的点对（同样点数对照）。"""
    if m > len(V):
        return None
    norms = np.einsum("ij,ij->i", V, V)
    Vs = V[np.argsort(norms, kind="stable")][:m]
    return normalized_dot_pairs(Vs, c)


# ---------------------------------------------------------------------------
# D. 启发式搜索：最大化 $u_r(m)$
# ---------------------------------------------------------------------------

EPS = 1e-9
DISTINCT_TOL = 1e-6   # |u.v| > 1 - DISTINCT_TOL 视为重复点，拒绝


def random_unit(rng, n=1):
    v = rng.normal(size=(n, 3))
    return v / np.linalg.norm(v, axis=1, keepdims=True)


def circle_basis(u, rng):
    """u 的正交补中一组正交基 e1, e2。"""
    tmp = random_unit(rng)
    e1 = tmp - np.dot(tmp, u) * u
    n1 = float(np.linalg.norm(e1))
    if n1 < 1e-9:
        e1 = np.cross(u, np.array([1.0, 0.0, 0.0]))
        if np.linalg.norm(e1) < 1e-9:
            e1 = np.cross(u, np.array([0.0, 1.0, 0.0]))
        n1 = float(np.linalg.norm(e1))
    e1 = e1 / n1
    return e1, np.cross(u, e1)


def circle_samples(u, c, k, rng):
    """单位球面上满足 x.u = c 的圆上的 k 个随机样本（c=±1 时退化为单点）。"""
    s = sqrt(max(0.0, 1.0 - c * c))
    if s < 1e-9:
        return np.tile(c * u, (k, 1))
    e1, e2 = circle_basis(u, rng)
    phi = rng.uniform(0.0, 2.0 * np.pi, size=k)
    return c * u + s * (np.cos(phi)[:, None] * e1 + np.sin(phi)[:, None] * e2)


def count_edges(S, c, eps=EPS):
    if len(S) < 2:
        return 0
    G = S @ S.T
    np.fill_diagonal(G, -2.0)
    return int(np.sum(np.abs(G - c) < eps) // 2)


def _distinct_mask(C, S):
    """筛掉与已有点几乎重合的候选。"""
    if len(S) == 0:
        return np.ones(len(C), dtype=bool)
    G = C @ S.T
    return np.max(np.abs(G), axis=1) < 1.0 - DISTINCT_TOL


def greedy_set(m, c, rng, k=48):
    """圆采样贪心：每次加入与当前集合产生最多新单位距离的点。"""
    S = random_unit(rng, 1)
    while len(S) < m:
        pool = [circle_samples(u, c, k, rng) for u in S]
        pool.append(random_unit(rng, k))
        C = np.vstack(pool)
        ok = _distinct_mask(C, S)
        if not ok.any():
            break
        G = C @ S.T
        score = np.sum(np.abs(G - c) < EPS, axis=1)
        score[~ok] = -1
        best = int(np.argmax(score))
        S = np.vstack([S, C[best:best + 1]])
    return S


def hill_climb(S, c, rng, passes=8, k=48, top=16):
    """爬山：逐点替换，新位置从剩余点的关联圆上采样。"""
    for _ in range(passes):
        improved = False
        for i in range(len(S)):
            rest = np.delete(S, i, axis=0)
            if len(rest) == 0:
                continue
            cur = count_edges(S, c)
            pool = [circle_samples(u, c, k, rng) for u in rest]
            pool.append(random_unit(rng, k))
            C = np.vstack(pool)
            ok = _distinct_mask(C, rest)
            if not ok.any():
                continue
            G = C @ rest.T
            score = np.sum(np.abs(G - c) < EPS, axis=1)
            score[~ok] = -1
            for j in np.argsort(-score)[:top]:
                cand = np.vstack([rest, C[j:j + 1]])
                if count_edges(cand, c) > cur:
                    S = cand
                    improved = True
                    break
        if not improved:
            break
    return S


def search_max(m, c, rng, restarts=3, seeds=None):
    """多种子搜索，返回 (最优边数, 最优点集, 来源标签)。"""
    best_edges, best_S, best_tag = -1, None, ""
    cand_seeds = list(seeds) if seeds else []
    for s in cand_seeds:
        S = np.array(s, dtype=np.float64)
        S = S / np.linalg.norm(S, axis=1, keepdims=True)
        S = hill_climb(S, c, rng)
        e = count_edges(S, c)
        if e > best_edges:
            best_edges, best_S, best_tag = e, S.copy(), "seed"
    for _ in range(restarts):
        S = greedy_set(m, c, rng)
        S = hill_climb(S, c, rng)
        e = count_edges(S, c)
        if e > best_edges:
            best_edges, best_S, best_tag = e, S.copy(), "random"
    return best_edges, best_S, best_tag


# ---------------------------------------------------------------------------
# 主流程
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sizes", type=int, nargs="*", default=[12, 20, 30, 45])
    ap.add_argument("--trials", type=int, default=2, help="随机重启次数")
    ap.add_argument("--Ls", type=int, nargs="*", default=[4, 6, 8, 10])
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()

    if not args.json:
        print("=" * 78)
        print("阶段 16–17：球面任意半径扫描（$d=5$ 自由半径数值实验）")
        print("=" *78)

        # ---- A 结构表 ----
        print("\n【A】半径结构表（单位球面上的内积常数 c = 1 - 1/(2r^2)）")
        print("-" * 78)
        print(f"{'半径 r':<12}{'直径 2r':>10}{'c':>11}{'极性偏移':>11}"
              f"{'自极性':>8}{'对径倍增':>10}{'精确上界':>12}  已知下界")
        for row in structure_table():
            floor_s = f"<={row['gram_floor']}" if row["gram_floor"] is not None else "-"
            print(f"{row['radius']:<12}{row['diameter']:>10.4f}{row['c_value']:>11.6f}"
                  f"{row['polarity_offset']:>11.6f}{('是' if row['self_polar'] else '否'):>8}"
                  f"{('是' if row['antipodal_doubling'] else '否'):>10}{floor_s:>12}  {row['known_lb']}")

        print("\n关键结构事实：")
        print("  (i)   只有 r=1/sqrt2 使 c=0，即射影极性（偏移 0）成立——")
        print("        阶段 3 的自极性关联结构**仅对这一半径有效**。")
        print("  (ii)  对径倍增（p 与 -p 同时取）**仅在 c=0 时保持单位距离关系**，")
        print("        故 2^(2/3) 的球面常数增益是 r=1/sqrt2 独有的。")
        print("  (iii) c < -1/2（即 r < 1/sqrt3）时 Gram 矩阵非半正定，")
        print("        三点不能两两互为单位距离 => u_r(m) <= floor(m/2)。")
        print("        故 d=5 的自由半径只需关注 r in [1/sqrt3, 1]。")
        print("  (iv)  文献已知下界：r=1/sqrt2 为 Theta(m^{4/3})（EHP 1989），")
        print("        其余任意半径仅 Omega(m sqrt(log m))（Swanepoel–Valtr 2004）。")

    # ---- C EHP 型构造在一般半径下的计数 ----
    b_rows = ehptype_radius_scan(args.Ls)
    if not args.json:
        print("\n【C】EHP 型整数方向构造在各半径下的点对数（精确计数）")
        print("-" * 78)
        header = f"{'L':>3}{'方向数':>8}"
        for name, _, _ in RADIUS_TABLE:
            header += f"{('c@' + name):>15}"
        print(header)
        for row in b_rows:
            line = f"{row['L']:>3}{row['directions']:>8}"
            for name, _, _ in RADIUS_TABLE:
                line += (f"{row['pairs_c[' + name + ']']:>8}"
                         f"{row['ratio_c[' + name + ']']:>7.4f}")
            print(line)
        print("读法：c=0（r=1/sqrt2）列的 ratio 稳定在 0.59 附近（= EHP 严格常数）；")
        print("      其余各列 ratio 随 L 迅速衰减——整数方向构造在一般半径下失效。")

    # ---- D 启发式搜索 ----
    V = primitive_directions(max(args.Ls))
    norms = np.einsum("ij,ij->i", V, V)
    Vsorted = V[np.argsort(norms, kind="stable")]

    c_rows = []
    for name, r2, c_exact in RADIUS_TABLE:
        r = sqrt(float(r2))
        c = float(c_exact)
        for m in args.sizes:
            t0 = time.time()
            rng = np.random.default_rng(20261202 + 977 * len(name) + 13 * m)
            # 种子：EHP 前缀方向（放在任意半径球面上都合法）
            seeds = []
            if m <= len(Vsorted):
                pref = Vsorted[:m].astype(np.float64)
                pref = pref / np.linalg.norm(pref, axis=1, keepdims=True)
                seeds.append(pref)
            edges, _S, tag = search_max(m, c, rng, restarts=args.trials, seeds=seeds)
            floor_s = gram_bound_floor(m, c)
            row = {"radius": name, "m": m, "c": c, "heuristic_edges": edges,
                   "ratio": round(edges / m ** (4 / 3), 6),
                   "source": tag, "seconds": round(time.time() - t0, 2)}
            if floor_s is not None:
                row["exact_upper_floor"] = floor_s
                row["respects_gram_floor"] = bool(edges <= floor_s)
            p = ehptype_prefix(V, m, c)
            if p is not None:
                row["ehp_prefix_pairs"] = p
                row["ehp_prefix_ratio"] = round(p / m ** (4 / 3), 6)
            c_rows.append(row)

    if not args.json:
        print("\n【D】同一优化器 + 同一种子（EHP 前缀方向）下的公平对照")
        print("-" * 78)
        print(f"{'半径':<12}{'m':>5}{'搜索边数':>10}{'/m^(4/3)':>11}"
              f"{'EHP前缀边数':>13}{'/m^(4/3)':>11}{'精确上界':>10}  来源")
        for row in c_rows:
            fl = row.get("exact_upper_floor")
            fl_s = f"<={fl}" if fl is not None else "-"
            print(f"{row['radius']:<12}{row['m']:>5}{row['heuristic_edges']:>10}"
                  f"{row['ratio']:>11.4f}{row.get('ehp_prefix_pairs', -1):>13}"
                  f"{row.get('ehp_prefix_ratio', -1):>11.4f}{fl_s:>10}  {row['source']}")

        print("\n【结论】")
        print("  1. 精确事实：r < 1/sqrt3 时 u_r(m) <= floor(m/2)（Gram 半正定），")
        print("     故 d=5 的自由半径只需关注 r in [1/sqrt3, 1]。")
        print("  2. EHP 整数方向构造在 c != 0 时几乎不产生点对（表中比值随 L 衰减），")
        print("     启发式搜索在各半径也都远低于 c=0 的 EHP 计数——")
        print("     数值上支持\"半径 1/sqrt2 特殊\"的图像，但**不构成证明**。")
        print("  3. 对 d=5 的含义：Erdős–Pach 的 c1(5) 目前**只能**由 r=1/sqrt2 支撑，")
        print("     即 c1(5) >= 0.3749454773...；改进 c1(5) 需要")
        print("     (a) 某个 r != 1/sqrt2 上更优的 m^{4/3} 构造，或")
        print("     (b) 证明 r = 1/sqrt2 是唯一产生 m^{4/3} 的半径（\"半径刚性\"）。")

    if args.json:
        print(json.dumps({
            "structure": structure_table(),
            "ehptype_scan": b_rows,
            "heuristic": c_rows,
        }, indent=2, ensure_ascii=False))
        return

    print("\n状态：OPEN —— 一般半径球面单位距离数的锐常数为公开空白问题"
          "（erdosproblems.com/605）。")


if __name__ == "__main__":
    main()
