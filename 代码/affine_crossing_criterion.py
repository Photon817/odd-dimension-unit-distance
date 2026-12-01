"""阶段 13：(10.1) 极线交点公式的显式仿射参数化与核验。

取一般位置 h，用正交变换把 h 变为 e3（正交性 p·q 不变）。记
    a_p = (p1/p3, p2/p3) ∈ R^2 ,  p3 = h·p ≠ 0 .
则 p·q=0  <=>  a_p · a_q = -1，极线 p^⊥ 为直线 a_p·x = -1。
沿该极线的 (10.1) 参数为 tau_p(x) = det(a_p, x)。

设 a=a_p, b=a_q, D=det(a,b)≠0。两直线交点
    s = J(a-b)/D ,  J(x,y)=(y,-x) ,
且
    tau_p(s) = (a·b - |a|^2)/D ,
    tau_q(s) = (|b|^2 - a·b)/D .
对 p 的邻居 r（a·r=-1）有恒等式
    det(a,r)^2 = |a|^2 |r|^2 - 1 .

令 m_p = min_{r∈N(p)} det(a_p,r), M_p = max_{r∈N(p)} det(a_p,r)。
交叉 iff m_p < tau_p(s) < M_p 且 m_q < tau_q(s) < M_q 且 s∉P。

用法：
  python3 代码/affine_crossing_criterion.py
"""

import argparse
import json
import math

import numpy as np

from ehp_affine_scan import build_paths, drawing_crossing_count
from ehp_probe import primitive_ball_directions, primitive_symmetric_box


def basis_of_chart(h):
    """返回 h^⊥ 的正交基 e1,e2；a_p = (p·e1/(h·p), p·e2/(h·p))。"""
    h = np.asarray(h, dtype=float)
    h = h / np.linalg.norm(h)
    seed = np.array([1.0, 0.0, 0.0])
    if abs(np.dot(seed, h)) > 0.9:
        seed = np.array([0.0, 1.0, 0.0])
    e1 = seed - np.dot(seed, h) * h
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(h, e1)
    return e1, e2


def prepare(shape, L, h):
    P = primitive_ball_directions(L) if shape == "ball" else primitive_symmetric_box(L)
    h = np.asarray(h, dtype=float)
    h = h / np.linalg.norm(h)
    scales = P @ h
    keep = np.abs(scales) > 1e-9
    P = P[keep]
    scales = scales[keep]
    e1, e2 = basis_of_chart(h)
    A = np.column_stack([(P @ e1) / scales, (P @ e2) / scales])
    adj = P @ P.T == 0
    np.fill_diagonal(adj, False)
    return P, A, adj, scales


def crossing_by_formula(A, adj, scales):
    """返回 (K, 每对线的归一化位置 z_i,z_j, 失败类型统计)。"""
    m = len(A)
    spans = []
    for i in range(m):
        neigh = np.flatnonzero(adj[i])
        if len(neigh) < 2:
            spans.append(None)
            continue
        tau = scales[i] * (A[i, 0] * A[neigh, 1] - A[i, 1] * A[neigh, 0])
        spans.append((float(tau.min()), float(tau.max())))
    support = [i for i in range(m) if spans[i] is not None]
    K = 0
    zs = []
    fail = {"D0": 0, "outside_i": 0, "outside_j": 0, "vertex": 0}
    for ii in range(len(support)):
        i = support[ii]
        for j in support[ii + 1:]:
            a, b = A[i], A[j]
            D = float(a[0] * b[1] - a[1] * b[0])
            if abs(D) < 1e-9:
                fail["D0"] += 1
                continue
            adb = float(np.dot(a, b))
            t_i = scales[i] * (adb - float(np.dot(a, a))) / D
            t_j = scales[j] * (float(np.dot(b, b)) - adb) / D
            lo_i, hi_i = spans[i]
            lo_j, hi_j = spans[j]
            if not (lo_i < t_i < hi_i):
                fail["outside_i"] += 1
                continue
            if not (lo_j < t_j < hi_j):
                fail["outside_j"] += 1
                continue
            s = np.array([a[1] - b[1], b[0] - a[0]]) / D
            diff = np.max(np.abs(A - s), axis=1)
            k = int(np.argmin(diff))
            if diff[k] < 1e-7:
                fail["vertex"] += 1
                continue
            K += 1
            zs.append(((t_i - lo_i) / (hi_i - lo_i), (t_j - lo_j) / (hi_j - lo_j)))
    return K, np.asarray(zs), fail, len(support)


def self_test():
    h = np.array([0.07 * math.sqrt(2), 0.11 * math.sqrt(3), 1.0])
    out = {}
    for shape, L in (("ball", 4), ("cube", 4), ("ball", 6)):
        P, A, adj, scales = prepare(shape, L, h)
        K_formula, zs, fail, r = crossing_by_formula(A, adj, scales)
        paths, edges, line_count = build_paths(P, h)
        K_code = drawing_crossing_count(P, paths, h)
        assert K_formula == K_code, (shape, L, K_formula, K_code)
        lo = np.min(zs, axis=0) if len(zs) else np.array([np.nan, np.nan])
        hi = np.max(zs, axis=0) if len(zs) else np.array([np.nan, np.nan])
        out[f"{shape}_{L}"] = {
            "m": len(A), "r": r, "K": K_formula, "K_code": K_code,
            "alpha": K_formula / (r * (r - 1) / 2),
            "z_min": lo.tolist(), "z_max": hi.tolist(), "fail": fail,
        }
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    data = self_test()
    if args.json:
        print(json.dumps(data, indent=2, ensure_ascii=False))
        return
    for key, d in data.items():
        print(f"{key}: m={d['m']} r={d['r']} K={d['K']} alpha={d['alpha']:.4f}")
        print(f"  落点 z 范围: [{d['z_min'][0]:.3f},{d['z_max'][0]:.3f}] x "
              f"[{d['z_min'][1]:.3f},{d['z_max'][1]:.3f}]  失败分类 {d['fail']}")


if __name__ == "__main__":
    main()
