#!/usr/bin/env python3
# 独立校验网格宽相的两条几何引理与扫描结果，不依赖 Go 程序内部实现。
import json
import math
import sys


def build_positions(rep):
    return [(p["x"], p["y"]) for p in rep["positions"]]


def contacts(pos, r):
    d = 2 * r
    out = []
    for i in range(len(pos)):
        xi, yi = pos[i]
        for j in range(i + 1, len(pos)):
            dx = pos[j][0] - xi
            dy = pos[j][1] - yi
            if dx * dx + dy * dy < d * d:
                out.append((i, j, dx, dy))
    return out


def check_geometry(path):
    rep = json.load(open(path))
    r = rep["radius"]
    L = rep["domainL"]
    pos = build_positions(rep)
    cs = contacts(pos, r)
    assert len(cs) == rep["sweep"][0]["contacts"], "真值接触对数不一致"

    # 引理 1：h >= 2r 时，任一接触对每轴格号差 <= 1（只可能同格或相邻格）。
    # 引理 2：相邻格接触对的两球心到共用格边距离都 < 2r（贴边量化）。
    geom_viol_gap = 0
    geom_viol_edge = 0
    checked = 0
    for row in rep["sweep"]:
        h = row["h"]
        if h < 2 * r - 1e-12:
            continue
        checked += 1
        for (i, j, dx, dy) in cs:
            cax, cay = math.floor(pos[i][0] / h), math.floor(pos[i][1] / h)
            cbx, cby = math.floor(pos[j][0] / h), math.floor(pos[j][1] / h)
            gx, gy = abs(cax - cbx), abs(cay - cby)
            if gx > 1 or gy > 1:
                geom_viol_gap += 1
                continue
            # 共用格边贴边检查（只在该轴相邻格时）。
            for ua, ub, ca, cb in ((pos[i][0], pos[j][0], cax, cbx),
                                   (pos[i][1], pos[j][1], cay, cby)):
                if ca != cb:
                    line = math.floor(max(ua, ub) / h) * h
                    if abs(ua - line) >= 2 * r or abs(ub - line) >= 2 * r:
                        geom_viol_edge += 1

    # 引理 1 的一般形式：任意 h，接触对格号差 <= ceil(2r/h)。
    bound_viol = 0
    for row in rep["sweep"]:
        h = row["h"]
        bound = math.ceil(2 * r / h)
        for (i, j, _, _) in cs:
            gx = abs(math.floor(pos[i][0] / h) - math.floor(pos[j][0] / h))
            gy = abs(math.floor(pos[i][1] / h) - math.floor(pos[j][1] / h))
            if gx > bound or gy > bound:
                bound_viol += 1

    # 扫描自洽：粗格段（r/格<=0.5）gap2 必须恒为 0。
    coarse = [x for x in rep["sweep"] if x["rInCells"] <= 0.5 + 1e-12]
    gap2_coarse = sum(x["gap2"] for x in coarse)

    print(f"== r={r} ==")
    print(f"  接触对 {len(cs)}；h>=2r 扫描点 {checked}")
    print(f"  引理1 违反(格号差>1): {geom_viol_gap}")
    print(f"  引理2 违反(相邻但不贴边): {geom_viol_edge}")
    print(f"  一般界 违反(|Δc|>ceil(2r/h)): {bound_viol}")
    print(f"  粗格段 gap2 累计: {gap2_coarse}")
    return geom_viol_gap + geom_viol_edge + bound_viol + gap2_coarse


if __name__ == "__main__":
    total = 0
    for p in sys.argv[1:]:
        total += check_geometry(p)
    print("全部通过" if total == 0 else f"存在违反: {total}")
    sys.exit(1 if total else 0)
