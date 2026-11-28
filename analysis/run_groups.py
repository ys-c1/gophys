import numpy as np

import model
import invert

ESTAR, DSTAR = 0.80, 0.95
GROUPS = {
    "G1 (10,20) R=2": (10, 20),
    "G2 (20,40) R=2": (20, 40),
    "G3 (10,40) R=4": (10, 40),
}
HS = (10, 20, 40)

meas, true_h = invert.measurements(ESTAR, DSTAR, HS)
print("真值 e*=%.2f d*=%.2f (lambda*=%.4f)" % (ESTAR, DSTAR, -np.log(DSTAR)))
print("真实回弹高度与取整观测：")
for H in HS:
    m = meas[H]
    print("  H=%2d  h*=%.3f 格  m=%d 格  量化误差=%.1f%%  容差半宽=%.2f 格"
          % (H, true_h[H], m, 100 * 0.5 / m, invert.halfwidth(m)))

print("\n=== 方案A：格观测 ±max(0.5格, 5%%) ===")
for name, (H1, H2) in GROUPS.items():
    pts, b1, b2 = invert.feasible_cloud(H1, H2, meas[H1], meas[H2])
    g = invert.normalized_halfwidths(pts)
    # 真值是否满足约束（精确判定，不依赖点云分辨率）
    h1 = float(model.apex_height(H1, ESTAR, DSTAR))
    h2 = float(model.apex_height(H2, ESTAR, DSTAR))
    inside = abs(h1 - meas[H1]) <= invert.halfwidth(meas[H1]) and \
             abs(h2 - meas[H2]) <= invert.halfwidth(meas[H2])
    print("\n%s  可行点数=%d  真值在带内=%s" % (name, g["n"], inside))
    print("  e 跨度 [%.3f, %.3f] 半宽 %.4f (归一 %.2f)"
          % (g["e_span"][0], g["e_span"][1], g["e_halfwidth"], g["e_norm"]))
    print("  d 跨度 [%.4f, %.4f] 半宽 %.4f (归一 %.2f)"
          % (g["d_span"][0], g["d_span"][1], g["d_halfwidth"], g["d_norm"]))
    print("  椭圆长半轴 %.4f 短半轴 %.4f 长轴方向 (%.3f,%.3f) 短轴归一厚度 %.2f"
          % (g["semi_long"], g["semi_short"],
             g["long_dir"][0], g["long_dir"][1], g["thickness_norm"]))

print("\n=== 方案B对照：连续观测 ±5%（无取整地板） ===")
for name, (H1, H2) in GROUPS.items():
    m1, m2 = true_h[H1], true_h[H2]
    pts, _, _ = invert.feasible_cloud(H1, H2, m1, m2, continuous=True)
    g = invert.normalized_halfwidths(pts)
    print("%s  e半宽 %.4f (归一%.2f)  d半宽 %.4f (归一%.2f)  短轴归一厚度 %.2f"
          % (name, g["e_halfwidth"], g["e_norm"],
             g["d_halfwidth"], g["d_norm"], g["thickness_norm"]))
