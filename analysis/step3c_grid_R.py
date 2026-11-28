"""
格观测（取整 ±0.5 格，叠加 5%）下的 R 区间。
对多个 H1 扫描 H2，报告带厚度归一值与沿带跨度归一值，
找出厚度 < 5% 的 R 区间，以及沿带跨度 < 5% 的 R 区间。
"""
import numpy as np

import model
import invert

ESTAR, DSTAR = 0.80, 0.95


def band_metrics(H1, H2, continuous):
    if continuous:
        m1 = float(model.apex_height(H1, ESTAR, DSTAR))
        m2 = float(model.apex_height(H2, ESTAR, DSTAR))
    else:
        m1 = int(round(float(model.apex_height(H1, ESTAR, DSTAR))))
        m2 = int(round(float(model.apex_height(H2, ESTAR, DSTAR))))
    pts, _, _ = invert.feasible_cloud(H1, H2, m1, m2, continuous)
    g = invert.normalized_halfwidths(pts)
    s = g["long_dir"]
    short = np.array([-s[1], s[0]])
    thick_n = g["semi_short"] * np.hypot(short[0] / 0.05, short[1] / 0.05)
    long_n = g["semi_long"] * np.hypot(s[0] / 0.05, s[1] / 0.05)
    return thick_n, long_n, g


for continuous, tag in [(True, "连续±5%"), (False, "格观测")]:
    print("=" * 78)
    print(tag)
    for H1 in [10.0, 20.0, 40.0]:
        print(" H1=%2.0f 格" % H1)
        print("   R   H2  厚度归一  长度归一  e归一  d归一  厚度OK 全OK")
        for H2 in [15, 20, 30, 40, 60, 80, 120, 200]:
            if H2 <= H1:
                continue
            thick_n, long_n, g = band_metrics(H1, float(H2), continuous)
            tok = thick_n < 1
            aok = tok and long_n < 1
            print(" %4.1f %4d  %6.3f   %6.2f  %5.2f %5.2f   %s    %s"
                  % (H2 / H1, H2, thick_n, long_n,
                     g["e_norm"], g["d_norm"],
                     "是" if tok else "否", "是" if aok else "否"))
