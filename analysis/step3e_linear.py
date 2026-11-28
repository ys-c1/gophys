"""
线性误差传播法（瞬时）：在真值处用 Jacobian 把高度误差映射到参数误差。
  y=(h1,h2), 噪声协方差 S=diag(delta1^2,delta2^2)
  参数协方差 P = J^{-1} S J^{-T},  J_{ki} = dh_k/d theta_i
窄带 = P 的 2σ 椭圆；长/短轴归一化（除以 0.05）即长度/厚度指标。
再用全网格点云对拍，确认线性近似的偏差。
"""
import numpy as np

import model
import invert

ESTAR, DSTAR = 0.80, 0.95


def lin_band(H1, H2, continuous):
    h1 = float(model.apex_height(H1, ESTAR, DSTAR))
    h2 = float(model.apex_height(H2, ESTAR, DSTAR))
    if continuous:
        d1, d2 = 0.05 * h1, 0.05 * h2
    else:
        m1, m2 = int(round(h1)), int(round(h2))
        d1 = invert.halfwidth(m1)
        d2 = invert.halfwidth(m2)
    a1, b1 = model.apex_partials(float(H1), ESTAR, DSTAR)
    a2, b2 = model.apex_partials(float(H2), ESTAR, DSTAR)
    J = np.array([[a1, b1], [a2, b2]])
    S = np.diag([d1**2, d2**2])
    P = np.linalg.inv(J) @ S @ np.linalg.inv(J).T
    vals, vecs = np.linalg.eigh(P)
    order = np.argsort(vals)[::-1]
    vals, vecs = vals[order], vecs[:, order]
    s_long, s_short = vecs[:, 0], vecs[:, 1]
    long_n = 2 * np.sqrt(vals[0]) * np.hypot(s_long[0] / .05, s_long[1] / .05)
    thick_n = 2 * np.sqrt(vals[1]) * np.hypot(s_short[0] / .05, s_short[1] / .05)
    return long_n, thick_n


print("线性法 vs 全网格（三组固定落高）校验：")
for continuous, tag in [(True, "连续"), (False, "格")]:
    print("【%s】" % tag)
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
        print(" (%2d,%2d) 线性 长%.2f 厚%.2f | 网格 长%.2f 厚%.2f"
              % (H1, H2, ln, tn, glong, gthick))
