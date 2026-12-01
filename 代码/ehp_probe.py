"""EHP 构造探针：射影方向版本与对径倍增球面点集版本。

构造（Erdős–Hickerson–Pach 1989 的整数方向版本）
------------------------------------------------
取本原整数向量 v = (a,b,c) ∈ [-L,L]^3（模 ± 去重），令
    u_v = v / (sqrt(2) * |v|)  ∈ S^2(1/sqrt2).
--shape cube 使用整个立方体；--shape ball 只取 |v|<=L 的球内方向。
则 |u_v|^2 = 1/2，且
    |u_v - u_w|^2 = 1  <=>  v · w = 0.
默认模式数射影方向 r 与无序方向正交对 P。加 --antipodal 同时取每个
方向的 p、-p，得到 2r 个不同球面点与 4P 条单位距离，故归一化比值
提高 2^(2/3) 倍。两个构造族的严格渐近常数见 ehp_asymptotic.py。

用法（在资料包根目录运行）:
    python3 代码/ehp_probe.py --shape ball
    python3 代码/ehp_probe.py --shape ball --antipodal
    python3 代码/ehp_probe.py --shape ball --json > 数据/ehp_ball_results.json
"""
import argparse
import json
import time
from math import gcd

import numpy as np

from ehp_asymptotic import asymptotic_predictions


def primitive_symmetric_box(L):
    """所有本原 (a,b,c) in [-L,L]^3，模 ± 取代表元（首个非零分量为正）。"""
    pts = []
    for a in range(-L, L + 1):
        for b in range(-L, L + 1):
            for c in range(-L, L + 1):
                if a == 0 and b == 0 and c == 0:
                    continue
                if gcd(gcd(abs(a), abs(b)), abs(c)) != 1:
                    continue
                for x in (a, b, c):
                    if x != 0:
                        if x > 0:
                            pts.append((a, b, c))
                        break
    return np.asarray(pts, dtype=np.int64)


def primitive_ball_directions(L):
    """所有本原整数方向 v in [-L,L]^3 且 |v|<=L，模 ± 取代表元。"""
    P = primitive_symmetric_box(L)
    return P[np.einsum("ij,ij->i", P, P) <= L * L]


def orthogonal_pairs(P, chunk=400):
    n = len(P)
    cnt = 0
    for i in range(0, n, chunk):
        cnt += int(np.sum(P[i:i + chunk] @ P.T == 0))
    return cnt // 2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--Ls", type=int, nargs="*", default=[4, 6, 8, 10, 12, 14, 16, 18, 20])
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--shape", choices=("cube", "ball"), default="cube")
    ap.add_argument("--antipodal", action="store_true", help="每个射影方向同时取 p、-p，输出真正球面点集计数")
    args = ap.parse_args()

    rows = []
    for L in args.Ls:
        t0 = time.time()
        if args.shape == "ball":
            P = primitive_ball_directions(L)
        else:
            P = primitive_symmetric_box(L)
        projective_directions = len(P)
        projective_pairs = orthogonal_pairs(P)
        if args.antipodal:
            m = 2 * projective_directions
            pairs = 4 * projective_pairs
            version = "sphere_points_all_directions_doubled"
        else:
            m = projective_directions
            pairs = projective_pairs
            version = "projective_directions_modulo_antipodes"
        ratio = pairs / m ** (4 / 3)
        row = {
            "L": L,
            "shape": args.shape,
            "version": version,
            "m": m,
            "unit_distances": pairs,
            "ratio_pairs_over_m_4_3": round(ratio, 5),
            "seconds": round(time.time() - t0, 2),
        }
        if args.antipodal:
            row.update({
                "projective_directions": projective_directions,
                "projective_orthogonal_pairs": projective_pairs,
                "doubling_identity": "m=2r, unit_distances=4P",
            })
        rows.append(row)
        if not args.json:
            print(f"shape={args.shape:4s}  L={L:3d}  m={m:7d}  P={pairs:9d}  P/m^(4/3)={ratio:.5f}  [{version}]")

    if args.json:
        print(json.dumps(rows, indent=2))
        return

    # 奇数 d 的构造族下界：对称分拆给出 c_ball / p^(4/3)。
    # 球与立方体两条路线均已证明严格渐近比值。
    # 这不是对未知最优常数 c(d) 的等式，也不是 c_s 的数值估计。
    if args.shape == "ball":
        prediction = asymptotic_predictions(rows[-1]["L"], shape="ball")
        label = "球构造族严格渐近比值"
    else:
        prediction = asymptotic_predictions(rows[-1]["L"])
        label = "立方体构造族严格渐近比值"
    cs = prediction["sphere_antipodal"]["ratio_limit"] if args.antipodal else prediction["ratio_limit"]
    print(f"\n{label} = {cs:.12f}")
    if args.shape == "ball":
        print("对称分拆给出的奇数维第二项严格下界（非最优 c(d)）:")
        relation = ">="
    else:
        print("对称分拆给出的奇数维第二项严格下界（非最优 c(d)）:")
        relation = ">="
    for d in (5, 7, 9, 11):
        p = d // 2
        print(f"  d={d:2d} (p={p}): c1 {relation} {cs / p ** (4 / 3):.4f}")


if __name__ == "__main__":
    main()
