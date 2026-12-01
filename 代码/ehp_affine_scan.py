"""扫描 EHP 自极路径图在不同仿射图中的交叉计数。

Class A（共同仿射图）：
    无穷远线 h 给出仿射坐标 q/(h·q)，极线 p^⊥ 上的点按
    (h×p)·q/(h·q) 排序并连成路径。两条支撑直线至多产生一次
    路径交叉，因此可逐对极线判定。

Class B（独立循环断点，仅作法证对照）：
    每条极线在循环顺序中独立选择一个断点。其 line-pair 计数
    不自动等于平面图 crossing number，不能直接进入现有上界链。

用法：
    python3 代码/ehp_affine_scan.py --shape ball --Ls 4 6 8 --trials 20
    python3 代码/ehp_affine_scan.py --path-model independent-cuts --Ls 4 6 8
"""

import argparse
import json
import time

import numpy as np

from ehp_asymptotic import asymptotic_predictions
from ehp_probe import primitive_ball_directions, primitive_symmetric_box


OLD_BALL_CROSSINGS = {4: 4150, 6: 57422, 8: 308789}


class DegenerateChart(ValueError):
    """无穷远线经过了点或两条支撑线的交点。"""


def load_points(shape, L):
    if shape == "ball":
        return primitive_ball_directions(L)
    return primitive_symmetric_box(L)


def sample_chart(points, rng, max_attempts=1000):
    """随机取一般位置无穷远线；连续取值可避免整数方向的退化覆盖。"""
    m = len(points)
    for _ in range(max_attempts):
        h = rng.normal(size=3)
        scales = points @ h
        if np.min(np.abs(scales)) < 1e-9:
            continue
        valid = True
        for i in range(m - 1):
            intersections = np.cross(points[i], points[i + 1:])
            denominators = intersections @ h
            if np.min(np.abs(denominators)) < 1e-9:
                valid = False
                break
        if valid:
            return h
    raise RuntimeError("未能找到一般位置无穷远线")


def build_paths(points, h):
    """返回每条极线上的有序点指标、边数和非空极线数。"""
    scales = points @ h
    if np.any(scales == 0):
        raise DegenerateChart("仿射图中有顶点落在无穷远")

    paths = []
    edge_count = 0
    for i, p in enumerate(points):
        neighbors = np.flatnonzero(points @ p == 0)
        if len(neighbors) == 0:
            paths.append(neighbors)
            continue
        direction = np.cross(h, p)
        parameters = (points[neighbors] @ direction) / scales[neighbors]
        paths.append(neighbors[np.argsort(parameters)])
        edge_count += max(0, len(neighbors) - 1)
    return paths, edge_count, sum(len(path) > 0 for path in paths)


def _insertion_indices(sorted_values, queries):
    """向量化 searchsorted(sorted_values, queries, side='left')。"""
    k = len(sorted_values)
    lo = np.zeros(len(queries), dtype=np.int64)
    hi = np.full(len(queries), k, dtype=np.int64)
    active = np.flatnonzero(lo < hi)
    while len(active):
        mid = (lo[active] + hi[active]) // 2
        left = sorted_values[mid] < queries[active]
        lo_active = active[left]
        hi_active = active[~left]
        lo[lo_active] = mid[left] + 1
        hi[hi_active] = mid[~left]
        active = np.flatnonzero(lo < hi)
    return lo


def _line_intersection_data(points, i, path, h):
    """返回一条极线上各交点参数、插入位置及顶点接触标记。"""
    k = len(path)
    scales = points @ h
    direction = np.cross(h, points[i])
    values = (points[path] @ direction) / scales[path]

    intersections = np.cross(points[i], points)
    denominators = intersections @ h
    if np.any(denominators[np.arange(len(points)) != i] == 0):
        raise DegenerateChart("仿射图中有两条支撑线平行")
    queries = (intersections @ direction) / np.where(
        denominators == 0, 1, denominators
    )
    queries[i] = np.nan

    positions = _insertion_indices(values, queries)
    lower = values[np.maximum(positions - 1, 0)]
    upper = values[np.minimum(positions, k - 1)]
    near_lower = np.isclose(queries, lower, rtol=1e-10, atol=1e-10)
    near_upper = np.isclose(queries, upper, rtol=1e-10, atol=1e-10)
    return values, queries, positions, near_lower, near_upper


def crossing_matrix(points, paths, h, include_vertices=False):
    """B[i,j] 表示极线 i 的路径是否被极线 j 穿过内部。"""
    m = len(points)
    crossed = np.zeros((m, m), dtype=bool)
    vertices = np.zeros((m, m), dtype=bool) if include_vertices else None
    for i, path in enumerate(paths):
        k = len(path)
        if k < 2:
            continue
        _, queries, positions, near_lower, near_upper = _line_intersection_data(
            points, i, path, h
        )
        crossed[i] = (
            (positions > 0)
            & (positions < k)
            & ~near_lower
            & ~near_upper
        )
        if include_vertices:
            vertices[i] = near_lower | near_upper
    np.fill_diagonal(crossed, False)
    if include_vertices:
        np.fill_diagonal(vertices, False)
        return crossed, vertices
    return crossed


def drawing_crossing_counts(points, paths, h):
    """返回严格交叉数，以及把顶点接触也计入的非严格计数。"""
    crossed, vertices = crossing_matrix(points, paths, h, include_vertices=True)
    strict = int(np.count_nonzero(np.triu(crossed & crossed.T, k=1)))
    closure = crossed | vertices
    nonstrict = int(np.count_nonzero(np.triu(closure & closure.T, k=1)))
    return strict, nonstrict


def drawing_crossing_count(points, paths, h):
    return drawing_crossing_counts(points, paths, h)[0]


def brute_crossing_count(points, paths, h):
    """小规模暴力核对：直接检测所有不同支撑线上的边对。"""
    a = np.array([1, 0, 0], dtype=np.int64)
    if not np.any(np.cross(a, h)):
        a = np.array([0, 1, 0], dtype=np.int64)
    b = np.cross(h, a)
    scales = points @ h
    coordinates = np.column_stack((points @ a, points @ b)) / scales[:, None]
    edges = []
    for line_index, path in enumerate(paths):
        for u, v in zip(path[:-1], path[1:]):
            edges.append((line_index, coordinates[u], coordinates[v]))

    def orient(a, b, c):
        term1 = (b[0] - a[0]) * (c[1] - a[1])
        term2 = (b[1] - a[1]) * (c[0] - a[0])
        value = term1 - term2
        tolerance = 1e-10 * (abs(term1) + abs(term2) + 1.0)
        return 0.0 if abs(value) <= tolerance else value

    count = 0
    for i, (line_a, a, b) in enumerate(edges):
        for line_b, c, d in edges[i + 1:]:
            if line_a == line_b:
                continue
            o1 = orient(a, b, c)
            o2 = orient(a, b, d)
            o3 = orient(c, d, a)
            o4 = orient(c, d, b)
            if o1 * o2 < 0 and o3 * o4 < 0:
                count += 1
    return count


def cyclic_gap_matrix(points, paths, h):
    """g[i,j] 为交点所在循环间隙；-1 表示交点位于顶点或线无边。"""
    m = len(points)
    gaps = np.full((m, m), -1, dtype=np.int16)
    for i, path in enumerate(paths):
        k = len(path)
        if k < 2:
            continue
        values, queries, positions, near_lower, near_upper = _line_intersection_data(
            points, i, path, h
        )
        at_vertex = near_lower | near_upper
        wrap = (positions == 0) | (positions == k)
        gaps[i, ~at_vertex] = np.where(
            wrap[~at_vertex], k - 1, positions[~at_vertex] - 1
        )
    np.fill_diagonal(gaps, -1)
    return gaps


def _cut_count(gaps, cuts, active, closure=False):
    total = 0
    for i in np.flatnonzero(active):
        for j in range(i + 1, len(cuts)):
            if not active[j]:
                continue
            if closure:
                left = gaps[i, j] < 0 or gaps[i, j] != cuts[i]
                right = gaps[j, i] < 0 or gaps[j, i] != cuts[j]
                if left and right:
                    total += 1
            elif gaps[i, j] >= 0 and gaps[j, i] >= 0:
                if gaps[i, j] != cuts[i] and gaps[j, i] != cuts[j]:
                    total += 1
    return total


def _optimize_cuts(gaps, paths, initial, maximize=True, closure=False, max_sweeps=30):
    """对固定其他断点，逐线选择使 strict/closure 计数最大的断点。"""
    m = len(paths)
    active = np.array([len(path) >= 2 for path in paths])
    cuts = initial.copy()
    total = _cut_count(gaps, cuts, active, closure=closure)

    for _ in range(max_sweeps):
        changed = 0
        for i in np.flatnonzero(active):
            k = len(paths[i])
            if closure:
                other_ok = active & (
                    (gaps[:, i] == -1) | (gaps[:, i] != cuts)
                )
            else:
                other_ok = active & (gaps[:, i] >= 0) & (gaps[:, i] != cuts)
            other_ok[i] = False

            valid = (gaps[i] >= 0) & other_ok
            frequency = np.bincount(gaps[i, valid], minlength=k)
            counts = int(np.count_nonzero(valid)) - frequency
            if closure:
                counts += np.count_nonzero((gaps[i] == -1) & other_ok)
            old = int(counts[cuts[i]])
            best = int(np.argmax(counts) if maximize else np.argmin(counts))
            new = int(counts[best])
            if (maximize and new > old) or (not maximize and new < old):
                cuts[i] = best
                total += new - old
                changed += 1
        if changed == 0:
            break

    exact = _cut_count(gaps, cuts, active, closure=closure)
    if exact != total:
        raise AssertionError(f"断点优化计数不一致: {exact} != {total}")
    return exact, cuts


def optimize_cyclic_cuts(points, paths, h, starts=4, seed=20261130):
    """多起点搜索 Class B 的 strict/closure 最大与最小 line-pair 计数。"""
    gaps = cyclic_gap_matrix(points, paths, h)
    m = len(paths)
    active = np.array([len(path) >= 2 for path in paths])
    common = np.array(
        [max(0, len(path) - 1) if len(path) >= 2 else 0 for path in paths],
        dtype=np.int64,
    )
    rng = np.random.default_rng(seed)
    initials = [common]
    for _ in range(max(0, starts - 1)):
        cuts = np.zeros(m, dtype=np.int64)
        for i in np.flatnonzero(active):
            cuts[i] = rng.integers(len(paths[i]))
        initials.append(cuts)

    results = {}
    for closure in (False, True):
        maxima = []
        minima = []
        best_max_cuts = None
        best_min_cuts = None
        for initial in initials:
            value, cuts = _optimize_cuts(
                gaps, paths, initial, maximize=True, closure=closure
            )
            maxima.append(value)
            if best_max_cuts is None or value > max(maxima[:-1], default=-1):
                best_max_cuts = cuts
            value, cuts = _optimize_cuts(
                gaps, paths, initial, maximize=False, closure=closure
            )
            minima.append(value)
            if best_min_cuts is None or value < min(minima[:-1], default=10**18):
                best_min_cuts = cuts
        results["closure" if closure else "strict"] = {
            "max": max(maxima),
            "min": min(minima),
            "max_over_starts": maxima,
            "min_over_starts": minima,
            "best_max_cuts": best_max_cuts.tolist(),
            "best_min_cuts": best_min_cuts.tolist(),
        }
    return results


def summarize(values):
    array = np.asarray(values, dtype=float)
    return {
        "min": float(np.min(array)),
        "mean": float(np.mean(array)),
        "max": float(np.max(array)),
        "std": float(np.std(array)),
    }


def scan_affine(shape, L, trials, seed):
    points = load_points(shape, L)
    m = len(points)
    rng = np.random.default_rng(seed + 1009 * L)
    rows = []
    for trial in range(trials):
        h = sample_chart(points, rng)
        paths, edge_count, line_count = build_paths(points, h)
        crossings, nonstrict = drawing_crossing_counts(points, paths, h)
        alpha = crossings / (line_count * (line_count - 1) / 2)
        c_eff = crossings * m * m / edge_count ** 3
        rows.append({
            "trial": trial,
            "h": h.tolist(),
            "r": line_count,
            "E": edge_count,
            "drawing_crossings": crossings,
            "nonstrict_crossings": nonstrict,
            "alpha": alpha,
            "c_eff": c_eff,
        })
    return {
        "path_model": "common-affine",
        "shape": shape,
        "L": L,
        "m": m,
        "trials": trials,
        "E": rows[0]["E"],
        "r": rows[0]["r"],
        "drawing_crossings": summarize([row["drawing_crossings"] for row in rows]),
        "nonstrict_crossings": summarize([row["nonstrict_crossings"] for row in rows]),
        "alpha": summarize([row["alpha"] for row in rows]),
        "c_eff": summarize([row["c_eff"] for row in rows]),
        "c_eff_over_alpha": summarize([
            row["c_eff"] / row["alpha"] for row in rows
        ]),
        "construction_ratio_limit": asymptotic_predictions(L, shape=shape)["ratio_limit"],
        "old_target": OLD_BALL_CROSSINGS.get(L) if shape == "ball" else None,
        "old_table_status": (
            "UNVERIFIED_DEFINITION"
            if shape == "ball" and L in OLD_BALL_CROSSINGS else None
        ),
        "rows": rows,
    }


def scan_cyclic(shape, L, starts, seed):
    points = load_points(shape, L)
    m = len(points)
    rng = np.random.default_rng(seed + 1009 * L)
    h = sample_chart(points, rng)
    paths, edge_count, line_count = build_paths(points, h)
    optimized = optimize_cyclic_cuts(points, paths, h, starts=starts, seed=seed + L)
    denominator = line_count * (line_count - 1) / 2
    return {
        "path_model": "independent-cuts",
        "shape": shape,
        "L": L,
        "m": m,
        "starts": starts,
        "E": edge_count,
        "r": line_count,
        "h": h.tolist(),
        "strict_max": optimized["strict"]["max"],
        "strict_min": optimized["strict"]["min"],
        "closure_max": optimized["closure"]["max"],
        "closure_min": optimized["closure"]["min"],
        "strict_common_cut": _cut_count(
            cyclic_gap_matrix(points, paths, h),
            np.array([max(0, len(path) - 1) for path in paths]),
            np.array([len(path) >= 2 for path in paths]),
        ),
        "alpha_strict_max": optimized["strict"]["max"] / denominator,
        "c_eff_strict_max": optimized["strict"]["max"] * m * m / edge_count ** 3,
        "construction_ratio_limit": asymptotic_predictions(L, shape=shape)["ratio_limit"],
        "old_target": OLD_BALL_CROSSINGS.get(L) if shape == "ball" else None,
        "old_table_status": (
            "UNVERIFIED_DEFINITION"
            if shape == "ball" and L in OLD_BALL_CROSSINGS else None
        ),
        "optimized": optimized,
    }


def self_test():
    points = load_points("ball", 4)
    m = len(points)
    rng = np.random.default_rng(20261130)
    for _ in range(3):
        h = sample_chart(points, rng)
        paths, edge_count, line_count = build_paths(points, h)
        fast = drawing_crossing_count(points, paths, h)
        brute = brute_crossing_count(points, paths, h)
        if fast != brute:
            raise AssertionError(f"交叉计数不一致: fast={fast}, brute={brute}")

        adjacency = points @ points.T == 0
        np.fill_diagonal(adjacency, False)
        incidences = int(np.count_nonzero(adjacency))
        if incidences != 2 * int(np.count_nonzero(np.triu(adjacency, k=1))):
            raise AssertionError("I=2u 自检失败")
        if edge_count != incidences - line_count:
            raise AssertionError("E=I-r 自检失败")
        if not 0 <= line_count <= m:
            raise AssertionError("r≤m 自检失败")

        gaps = cyclic_gap_matrix(points, paths, h)
        common_cuts = np.array([max(0, len(path) - 1) for path in paths])
        common_strict = _cut_count(
            gaps, common_cuts, np.array([len(path) >= 2 for path in paths])
        )
        if common_strict != fast:
            raise AssertionError("共同断点与 Class A 严格计数不一致")

    values = np.array([-2.0, -1.0, 0.0, 3.0])
    queries = np.array([-3.0, -2.0, -1.5, 0.0, 2.0, 4.0])
    if not np.array_equal(_insertion_indices(values, queries), np.searchsorted(values, queries)):
        raise AssertionError("二分插入位置与 numpy 不一致")


def print_result(result):
    if result["path_model"] == "common-affine":
        stats = result["c_eff"]
        print(
            f"shape={result['shape']:4s} L={result['L']:2d} m={result['m']:5d} "
            f"E={result['E']:6d} r={result['r']:5d} "
            f"c_eff min/mean/max={stats['min']:.6f}/"
            f"{stats['mean']:.6f}/{stats['max']:.6f} "
            f"alpha_mean={result['alpha']['mean']:.6f} "
            f"c_eff/alpha={result['c_eff_over_alpha']['mean']:.6f} "
            f"nonstrict_mean={result['nonstrict_crossings']['mean']:.1f}"
        )
    else:
        print(
            f"shape={result['shape']:4s} L={result['L']:2d} m={result['m']:5d} "
            f"E={result['E']:6d} r={result['r']:5d} "
            f"common_strict={result['strict_common_cut']} "
            f"cyclic_strict_min/max={result['strict_min']}/{result['strict_max']} "
            f"cyclic_closure_min/max={result['closure_min']}/{result['closure_max']} "
            f"old_target={result['old_target']}"
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shape", choices=("ball", "cube"), default="ball")
    parser.add_argument("--Ls", type=int, nargs="*", default=[4, 6, 8])
    parser.add_argument("--trials", type=int, default=20)
    parser.add_argument("--cut-starts", type=int, default=4)
    parser.add_argument("--path-model", choices=("common-affine", "independent-cuts"), default="common-affine")
    parser.add_argument("--seed", type=int, default=20261130)
    parser.add_argument("--json", action="store_true")
    parser.add_argument("--output")
    parser.add_argument("--skip-self-test", action="store_true")
    args = parser.parse_args()
    if args.trials < 1 or args.cut_starts < 1:
        parser.error("--trials 与 --cut-starts 必须为正数")

    if not args.skip_self_test:
        self_test()

    results = []
    for L in args.Ls:
        started = time.time()
        if args.path_model == "common-affine":
            result = scan_affine(args.shape, L, args.trials, args.seed)
        else:
            result = scan_cyclic(args.shape, L, args.cut_starts, args.seed)
        result["seconds"] = round(time.time() - started, 3)
        results.append(result)
        if not args.json:
            print_result(result)
            print(f"  seconds={result['seconds']:.2f}")

    payload = json.dumps(results, ensure_ascii=False, indent=2)
    if args.output:
        with open(args.output, "w", encoding="utf-8") as handle:
            handle.write(payload + "\n")
    if args.json:
        print(payload)


if __name__ == "__main__":
    main()
