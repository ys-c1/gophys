"""
第三步：落高比 R=H2/H1 扫描，定出窄带宽度 < 5% 容差的 R 区间。

宽度定义（参数空间，相对真值归一）：
  w_e = e 跨度半宽 / 0.05
  w_d = d 跨度半宽 / 0.05
  w_t = 窄带短轴（厚度）归一值
全部 < 1 才算该组在 5% 容差内可辨识。
连续观测：两次高度均 ±5%；固定 H1=20 格，扫 H2。
"""
import numpy as np

import model
import invert

ESTAR, DSTAR = 0.80, 0.95
H1 = 20.0
h1 = float(model.apex_height(H1, ESTAR, DSTAR))

print("连续 5%% 容差，H1=%.0f 格（h1*=%.3f），扫 H2" % (H1, h1))
print("  R    H2    e半宽  w_e    d半宽  w_d    厚度w_t  全合格")
results = []
for H2 in [24, 28, 30, 35, 40, 50, 60, 80, 100, 140, 200]:
    h2 = float(model.apex_height(float(H2), ESTAR, DSTAR))
    pts, _, _ = invert.feasible_cloud(H1, float(H2), h1, h2, continuous=True)
    g = invert.normalized_halfwidths(pts)
    ok = g["e_norm"] < 1 and g["d_norm"] < 1 and g["thickness_norm"] < 1
    R = H2 / H1
    results.append((R, g, ok))
    print("%4.1f %4d  %.4f %5.2f  %.4f %5.2f  %6.2f   %s"
          % (R, H2, g["e_halfwidth"], g["e_norm"],
             g["d_halfwidth"], g["d_norm"], g["thickness_norm"],
             "是" if ok else "否"))

# 求临界 R：对每个指标二分找 w=1 的 R
print("\n各指标降到 1.0 的临界 R（线性插值）:")
for key, label in [("e_norm", "w_e"), ("d_norm", "w_d"),
                   ("thickness_norm", "w_t")]:
    prev = None
    for R, g, ok in results:
        v = g[key]
        if prev is not None and prev[1] > 1 >= v:
            Rc = prev[0] + (1 - prev[1]) * (R - prev[0]) / (v - prev[1])
            print("  %s: R_crit ≈ %.2f" % (label, Rc))
            break
        prev = (R, v)
    else:
        print("  %s: 扫描范围内未跨过 1" % label)
