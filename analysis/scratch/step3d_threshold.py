"""加密 R 扫描，精确求长度归一宽度跨过 1.0 的临界 R（厚度始终 <1）。"""
import numpy as np

import model
import invert

ESTAR, DSTAR = 0.80, 0.95


def long_norm(H1, H2, continuous):
    if continuous:
        m1 = float(model.apex_height(H1, ESTAR, DSTAR))
        m2 = float(model.apex_height(H2, ESTAR, DSTAR))
    else:
        m1 = int(round(float(model.apex_height(H1, ESTAR, DSTAR))))
        m2 = int(round(float(model.apex_height(H2, ESTAR, DSTAR))))
    pts, _, _ = invert.feasible_cloud(H1, H2, m1, m2, continuous)
    g = invert.normalized_halfwidths(pts)
    s = g["long_dir"]
    return g["semi_long"] * np.hypot(s[0] / 0.05, s[1] / 0.05), g


for continuous, tag in [(True, "连续±5%"), (False, "格观测")]:
    print("=== %s ===" % tag)
    for H1 in [10.0, 20.0, 40.0]:
        Rs = np.linspace(1.3, 12.0, 108)
        prev = None
        Rcrit = None
        for R in Rs:
            H2 = H1 * R
            ln, g = long_norm(H1, H2, continuous)
            if prev is not None and prev[1] > 1.0 >= ln:
                Rcrit = prev[0] + (1.0 - prev[1]) * (R - prev[0]) / (ln - prev[1])
                break
            prev = (R, ln)
        if Rcrit is None:
            print("  H1=%2.0f: R 扫到 12 仍未达标(长度归一=%.2f)" % (H1, ln))
        else:
            print("  H1=%2.0f: 长度归一<1 的临界 R ≈ %.2f (对应 H2≈%.0f 格)"
                  % (H1, Rcrit, H1 * Rcrit))
