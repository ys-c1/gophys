"""标定线性/网格比例，再用标定线性法密集扫描临界 R。"""
import numpy as np

import model
import invert
from step3e_linear import lin_band

ESTAR, DSTAR = 0.80, 0.95

# 收集比例
ratios = {"long": [], "thick": []}
for continuous in (True, False):
    for H1, H2 in [(10, 20), (20, 40), (10, 40)]:
        ln, tn = lin_band(float(H1), float(H2), continuous)
        if continuous:
            m1 = float(model.apex_height(H1, ESTAR, DSTAR))
            m2 = float(model.apex_height(H2, ESTAR, DSTAR))
        else:
            m1 = int(round(float(model.apex_height(H1, ESTAR, DSTAR))))
            m2 = int(round(float(model.apex_height(H2, ESTAR, DSTAR))))
        pts, _, _ = invert.feasible_cloud(float(H1), float(H2), m1, m2, continuous)
        g = invert.normalized_halfwidths(pts)
        s = g["long_dir"]
        glong = g["semi_long"] * np.hypot(s[0] / .05, s[1] / .05)
        gthick = g["thickness_norm"]
        ratios["long"].append(glong / ln)
        ratios["thick"].append(gthick / tn)
k_long, k_thick = np.mean(ratios["long"]), np.mean(ratios["thick"])


def calib_band(H1, H2, continuous):
    ln, tn = lin_band(H1, H2, continuous)
    return k_long * ln, k_thick * tn


if __name__ == "__main__":
    print("标定系数 长=%.3f 厚=%.3f（离散度 长%.3f 厚%.3f）"
          % (k_long, k_thick, np.std(ratios["long"]), np.std(ratios["thick"])))

    # 密集扫描临界 R（长度归一=1）
    print("\n临界 R（标定后，长度归一=1，厚度始终 <1）")
    for continuous, tag in [(True, "连续±5%"), (False, "格观测")]:
        print("【%s】" % tag)
        for H1 in [10.0, 20.0, 40.0]:
            prev = None
            Rcrit = None
            for R in np.linspace(1.3, 14.0, 400):
                ln, tn = calib_band(H1, H1 * R, continuous)
                if prev is not None and prev[1] > 1.0 >= ln:
                    Rcrit = prev[0] + (1 - prev[1]) * (R - prev[0]) / (ln - prev[1])
                    break
                prev = (R, ln)
            # 报告临界处的厚度
            tn_crit = calib_band(H1, H1 * Rcrit, continuous)[1] if Rcrit else None
            if Rcrit:
                print("  H1=%2.0f: R≥%.2f (H2≥%.0f格) 长度达标；该处厚度归一=%.2f"
                      % (H1, Rcrit, H1 * Rcrit, tn_crit))
            else:
                print("  H1=%2.0f: 扫描范围内未达标" % H1)
