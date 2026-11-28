"""
反解与可辨识区域几何。

观测约定：
  高度以格计，回弹顶点取整到最近整数 m = round(h*)，单次观测的不确定半宽
      delta(m) = max(0.5, 0.05 * m)        （格）
  即 5% 相对容差为主，矮于 10 格时取整量化（0.5 格）更粗，取两者较大者。
  另给出纯连续 5% 方案（不加 0.5 格地板）做对照。

一组落高 (H1,H2) 的可行域 = 两个高度条带的交集，是沿负相关方向拉长的窄带。
几何用可行点云的协方差椭圆描述：
  长半轴 a、短半轴 b（参数空间欧氏度量），并报告参数归一化后的半宽。
"""
import numpy as np

import model

E_GRID = np.linspace(0.05, 0.995, 946)          # 恢复系数扫描轴
D_GRID = np.linspace(0.60, 0.999, 800)          # 阻尼保留率扫描轴
EE, DD = np.meshgrid(E_GRID, D_GRID, indexing="ij")


def true_heights(estar, dstar, Hs):
    return {H: float(model.apex_height(H, estar, dstar)) for H in Hs}


def measurements(estar, dstar, Hs):
    hs = true_heights(estar, dstar, Hs)
    return {H: int(round(v)) for H, v in hs.items()}, hs


def halfwidth(m, continuous=False):
    if continuous:
        return 0.05 * m
    return max(0.5, 0.05 * m)


def feasible_cloud(H1, H2, m1, m2, continuous=False):
    """返回可行点 (e, d) 数组及两个高度的边界。"""
    w1 = halfwidth(m1, continuous)
    w2 = halfwidth(m2, continuous)
    h1 = model.apex_height(H1, EE, DD)
    h2 = model.apex_height(H2, EE, DD)
    ok = (np.abs(h1 - m1) <= w1) & (np.abs(h2 - m2) <= w2)
    pts = np.column_stack([EE[ok], DD[ok]])
    return pts, (m1 - w1, m1 + w1), (m2 - w2, m2 + w2)


def ellipse_geometry(pts):
    """点云协方差椭圆：中心、长短半轴（参数空间）、长轴方向。"""
    cen = pts.mean(axis=0)
    cov = np.cov(pts.T)
    vals, vecs = np.linalg.eigh(cov)
    order = np.argsort(vals)[::-1]
    vals, vecs = vals[order], vecs[:, order]
    semia = 2.0 * np.sqrt(max(vals[0], 0.0))     # 2σ 视作条带半宽的稳健代理
    semib = 2.0 * np.sqrt(max(vals[1], 0.0))
    long_dir = vecs[:, 0]
    return {
        "center": cen, "semi_long": semia, "semi_short": semib,
        "long_dir": long_dir, "cov": cov,
        "e_span": (pts[:, 0].min(), pts[:, 0].max()),
        "d_span": (pts[:, 1].min(), pts[:, 1].max()),
        "n": len(pts),
    }


def normalized_halfwidths(pts):
    """按 5% 归一化尺度 (e 半宽/0.05, d 半宽/0.05) 报告，>1 即超差。"""
    g = ellipse_geometry(pts)
    e_hw = 0.5 * (g["e_span"][1] - g["e_span"][0])
    d_hw = 0.5 * (g["d_span"][1] - g["d_span"][0])
    g["e_halfwidth"] = e_hw
    g["d_halfwidth"] = d_hw
    g["e_norm"] = e_hw / 0.05
    g["d_norm"] = d_hw / 0.05
    # 窄带厚度（短轴，2σ）按两个参数方向的归一化投影
    s = g["long_dir"]
    short_dir = np.array([-s[1], s[0]])
    g["thickness_norm"] = g["semi_short"] * np.hypot(
        short_dir[0] / 0.05, short_dir[1] / 0.05)
    return g


def contains(pts, estar, dstar, tol=1e-9):
    """真值是否落在可行点云内（允许网格步长级容差）。"""
    de = np.abs(pts[:, 0] - estar).max()
    if de < tol:
        dd = np.abs(pts[:, 1] - dstar)
        return bool(np.any(dd < max(E_GRID[1] - E_GRID[0],
                                    D_GRID[1] - D_GRID[0]) * 1.5))
    # 退而求其次：找距真值最近的可行点
    dist = np.hypot((pts[:, 0] - estar) / 0.05,
                    (pts[:, 1] - dstar) / 0.05)
    return dist.min(), pts[int(dist.argmin())]
