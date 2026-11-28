import numpy as np
import model

print("精确解析偏导 vs 中心差分")
print(" H     e     d     dh/de(解析) dh/de(差分) 相对误差   dh/dd(解析) dh/dd(差分) 相对误差")
for H in (10.0, 20.0, 40.0):
    for e, d in [(0.80, 0.95), (0.70, 0.90), (0.60, 0.99), (0.90, 0.80)]:
        ae, ad = model.apex_partials(H, e, d)
        eps = 1e-7
        ne = (model.apex_height(H, e + eps, d) -
              model.apex_height(H, e - eps, d)) / (2 * eps)
        nd = (model.apex_height(H, e, d + eps) -
              model.apex_height(H, e, d - eps)) / (2 * eps)
        print("%3d  %.2f  %.2f  %10.5f %10.5f  %8.2e  %10.5f %10.5f  %8.2e"
              % (H, e, d, ae, ne, abs(ae - ne) / abs(ne),
                 ad, nd, abs(ad - nd) / abs(nd)))

print("\n双落高 Jacobian 行列式 det = h_e(H1) h_d(H2) - h_d(H1) h_e(H2)")
print("（det 越接近 0，两条等值线越近平行，可辨识区越窄长）")
e, d = 0.80, 0.95
for H1, H2 in [(10, 20), (20, 40), (10, 40)]:
    a1, b1 = model.apex_partials(float(H1), e, d)
    a2, b2 = model.apex_partials(float(H2), e, d)
    det = a1 * b2 - b1 * a2
    # 等值线斜率 dd/de|_h = -h_e/h_d
    s1, s2 = -a1 / b1, -a2 / b2
    ang = np.degrees(np.arctan(abs((s2 - s1) / (1 + s1 * s2))))
    print(" (H1,H2)=(%2d,%2d) det=%.4f  斜率 %.4f vs %.4f  等值线夹角 %.2f 度"
          % (H1, H2, det, s1, s2, ang))
