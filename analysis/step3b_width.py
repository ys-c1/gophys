"""
窄带"宽度"的两种几何含义，随 R 变化：
  厚度（短轴，垂直带走向）——窄带之所以为窄带的特征量
  长度（长轴，沿带走向）——两参数的相关方向，本身欠定
均按 5% 归一化（除以 0.05）。固定 H1=20，连续 ±5% 容差。
"""
import numpy as np

import model
import invert

ESTAR, DSTAR = 0.80, 0.95
H1 = 20.0
h1 = float(model.apex_height(H1, ESTAR, DSTAR))

print(" R    H2   厚度(2σ) 厚度归一  长度(2σ) 长度归一  e半宽归一 d半宽归一")
for H2 in [24, 28, 32, 40, 50, 60, 80, 100, 140, 200, 300]:
    h2 = float(model.apex_height(float(H2), ESTAR, DSTAR))
    pts, _, _ = invert.feasible_cloud(H1, float(H2), h1, h2, continuous=True)
    g = invert.normalized_halfwidths(pts)
    s = g["long_dir"]
    short = np.array([-s[1], s[0]])
    # 厚度按归一化坐标（e/0.05, d/0.05）的短轴投影
    thick_n = g["semi_short"] * np.hypot(short[0] / 0.05, short[1] / 0.05)
    long_n = g["semi_long"] * np.hypot(s[0] / 0.05, s[1] / 0.05)
    print("%4.1f %4d  %.5f  %6.3f   %.4f  %7.2f   %6.2f   %6.2f"
          % (H2 / H1, H2, g["semi_short"], thick_n,
             g["semi_long"], long_n, g["e_norm"], g["d_norm"]))
