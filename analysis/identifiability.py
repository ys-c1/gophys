#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
停止距离反演 (mu, gamma) 的可辨识性分析。

模型: 球在水平面滑动, 受库仑摩擦 (减速度 mu*g) 与二次空气阻力 (减速度 gamma*v^2)。
    m dv/dt = -(mu m g + k v^2),  gamma = k/m  [1/格]
    v dv/dx = -(mu g + gamma v^2)
    => 停止距离  s(v0) = (1/(2 gamma)) ln(1 + gamma v0^2 / (mu g))
    极限: gamma -> 0 时 s = v0^2 / (2 mu g)  (纯摩擦)

单位: 距离=格, 时间=秒, g=10 格/s^2。测量误差 eps = 0.5 格。
真值: mu=0.3, gamma=0.03 /格。
"""
import math

G = 10.0          # 格/s^2
MU_T = 0.3        # 真值: 摩擦系数
GAM_T = 0.03      # 真值: 阻力系数 (1/格)
Q_T = MU_T * G    # 摩擦减速度 3 格/s^2
EPS = 0.5         # 测量误差: 半格
V1 = 10.0         # 低速初速 格/s


def stop_dist(v0, mu, gam):
    """停止距离 s(v0); gam->0 时退化为纯摩擦公式。"""
    if gam <= 1e-12:
        return v0 * v0 / (2.0 * mu * G)
    u = gam * v0 * v0 / (mu * G)
    return math.log1p(u) / (2.0 * gam)


def jac(v0, mu, gam):
    """s 对 (mu, gam) 的偏导 (解析)。"""
    q = mu * G
    u = gam * v0 * v0 / q
    ds_dmu = -G * v0 * v0 / (2.0 * q * q * (1.0 + u))
    ds_dgam = -stop_dist(v0, mu, gam) / gam + v0 * v0 / (2.0 * gam * q * (1.0 + u))
    return ds_dmu, ds_dgam


def solve_two(v1, m1, v2, m2, mu0=0.2, gam0=0.02):
    """由两组 (v, s) 反解 (mu, gamma), 在 (ln mu, ln gam) 上做牛顿迭代。"""
    x = [math.log(mu0), math.log(gam0)]
    for _ in range(200):
        mu, gam = math.exp(x[0]), math.exp(x[1])
        f = [stop_dist(v1, mu, gam) - m1, stop_dist(v2, mu, gam) - m2]
        if max(abs(f[0]), abs(f[1])) < 1e-12:
            return mu, gam
        a, b = jac(v1, mu, gam)
        c, d = jac(v2, mu, gam)
        # 链式: ds/dlnmu = mu*ds/dmu, ds/dlngam = gam*ds/dgam
        J = [[mu * a, gam * b], [mu * c, gam * d]]
        det = J[0][0] * J[1][1] - J[0][1] * J[1][0]
        if abs(det) < 1e-300:
            return None
        dx0 = (J[1][1] * f[0] - J[0][1] * f[1]) / det
        dx1 = (-J[1][0] * f[0] + J[0][0] * f[1]) / det
        x[0] -= dx0
        x[1] -= dx1
        if abs(dx0) + abs(dx1) < 1e-14:
            return math.exp(x[0]), math.exp(x[1])
    return None


def worst_case_relerr(v1, v2, mu, gam, eps=EPS):
    """线性化最坏情形相对误差: |dtheta| <= eps * (|J^-1_11|+|J^-1_12|) 等。"""
    a, b = jac(v1, mu, gam)
    c, d = jac(v2, mu, gam)
    det = a * d - b * c
    i11, i12 = d / det, -b / det
    i21, i22 = -c / det, a / det
    dmu = eps * (abs(i11) + abs(i12))
    dgam = eps * (abs(i21) + abs(i22))
    return dmu / mu, dgam / gam, det


def consistent_region(v1, m1, v2, m2, eps=EPS):
    """网格搜索同时满足 |s_i - m_i| <= eps 的 (mu, gamma) 区域, 返回包围盒与面积估计。"""
    mus = [0.005 + 0.005 * i for i in range(400)]          # 0.005 .. 2.0
    gams = [1e-4 * (1.02 ** i) for i in range(900)]        # 1e-4 .. ~5.6
    hit_mu, hit_gam = [], []
    area = 0.0
    for mu in mus:
        for gam in gams:
            if (abs(stop_dist(v1, mu, gam) - m1) <= eps
                    and abs(stop_dist(v2, mu, gam) - m2) <= eps):
                hit_mu.append(mu)
                hit_gam.append(gam)
    if not hit_mu:
        return None
    return min(hit_mu), max(hit_mu), min(hit_gam), max(hit_gam), len(hit_mu)


def r2(x):
    return round(x, 4)


print("=" * 72)
print("第 1 部分: 单次测量不可辨识 —— 同一 s 对应一整条 (mu, gamma) 曲线")
print("=" * 72)
v0 = V1
s0 = stop_dist(v0, MU_T, GAM_T)
print(f"v0 = {v0} 格/s, 真值 mu={MU_T}, gamma={GAM_T} -> s = {s0:.4f} 格")
print("令 mu 取不同值, 反解 gamma 使 s(v0) 完全相同:")
print(f"{'mu':>8} {'gamma':>10} {'s(v0)':>10} {'s(20)':>10} {'s(40)':>10}")
mu_max = v0 * v0 / (2 * G * s0)   # 纯摩擦能达到 s0 的最大 mu
for mu in [0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40]:
    # s 随 gamma 单调递减, 二分求解 stop_dist(v0, mu, gam) = s0
    lo, hi = 1e-9, 10.0
    for _ in range(300):
        mid = math.sqrt(lo * hi)
        if stop_dist(v0, mu, mid) > s0:
            lo = mid
        else:
            hi = mid
    gam = math.sqrt(lo * hi)
    print(f"{mu:8.2f} {gam:10.5f} {stop_dist(v0, mu, gam):10.4f} "
          f"{stop_dist(20, mu, gam):10.3f} {stop_dist(40, mu, gam):10.3f}")
print(f"(mu 须 < mu_max = v0^2/(2 g s0) = {mu_max:.3f}; 区间 (0, {mu_max:.3f}) 内每个 mu")
print(f" 都对应一个 gamma >= 0 给出完全相同的 s(v0) —— 解是一整条曲线, 不是一个点)")
print("-> 单列 s(v0) 完全相同(前 4 位), 但它们在别的初速下预测不同:")
print("   单测无法区分; 第二列起 s(20),s(40) 分散 => 两个不同初速可区分。")

print()
print("=" * 72)
print("第 2 部分: 两组初速联立可解; 可辨识条件是初速比 r 足够大")
print("=" * 72)
print("方程组: 2*gam*s_i = ln(1 + gam*v_i^2/(mu*g)), i=1,2")
print("雅可比行列式 |J| 随 r=v2/v1 -> 1 趋于 0 (两行趋于相同), 误差放大 ~ 1/|J|:")
print(f"{'r':>6} {'|detJ|':>12} {'最坏相对误差 mu':>16} {'最坏相对误差 gamma':>18}")
for r in [1.05, 1.1, 1.2, 1.5, 2.0, 3.0, 4.0]:
    rm, rg, det = worst_case_relerr(V1, r * V1, MU_T, GAM_T)
    print(f"{r:6.2f} {abs(det):12.4f} {rm:16.1%} {rg:18.1%}")

print()
print("=" * 72)
print("第 3 部分: 初速比下限 r* (eps=0.5 格, v1=10 格/s)")
print("=" * 72)
# 扫描 r, 找 max(相对误差) = 100% 的位置
def maxrel(r):
    rm, rg, _ = worst_case_relerr(V1, r * V1, MU_T, GAM_T)
    return max(rm, rg)

lo, hi = 1.0001, 3.0
for _ in range(100):
    mid = (lo + hi) / 2
    if maxrel(mid) > 1.0:
        lo = mid
    else:
        hi = mid
r_star = (lo + hi) / 2
print(f"判据: 最坏情形相对误差 <= 100% (误差棒不超过真值本身, 否则两参数可互换)")
print(f"r* ≈ {r_star:.3f}  (v2 = r* · v1 ≈ {r_star * V1:.1f} 格/s)")
rm, rg, _ = worst_case_relerr(V1, r_star * V1, MU_T, GAM_T)
print(f"r* 处: mu 最坏相对误差 {rm:.0%}, gamma 最坏相对误差 {rg:.0%}")
for r in [1.1, 1.15, r_star, 1.3, 1.5, 2.0]:
    rm, rg, _ = worst_case_relerr(V1, r * V1, MU_T, GAM_T)
    tag = "不可辨识" if max(rm, rg) > 1.0 else ("勉强" if max(rm, rg) > 0.5 else "可辨识")
    print(f"  r={r:5.3f}: mu ±{rm:6.0%}, gamma ±{rg:6.0%}  -> {tag}")

print()
print("=" * 72)
print("第 4 部分: 三组初速比反演对照 (测量值按半格取整)")
print("=" * 72)
def rnd_half(x):
    return round(x / EPS) * EPS

groups = [("A (r=4.0)", 4.0), ("B (r=2.0)", 2.0), ("C (r=1.1)", 1.1)]
for name, r in groups:
    v2 = r * V1
    s1 = stop_dist(V1, MU_T, GAM_T)
    s2 = stop_dist(v2, MU_T, GAM_T)
    m1, m2 = rnd_half(s1), rnd_half(s2)
    sol = solve_two(V1, m1, v2, m2)
    print(f"\n--- 组 {name}: v1={V1}, v2={v2} 格/s ---")
    print(f"真实停止距离: s1={s1:.3f}, s2={s2:.3f} 格; 半格取整后: m1={m1}, m2={m2}")
    if sol:
        mu_h, gam_h = sol
        print(f"反解: mu={mu_h:.4f} (真 {MU_T}, 偏差 {abs(mu_h-MU_T)/MU_T:.1%}), "
              f"gamma={gam_h:.5f} (真 {GAM_T}, 偏差 {abs(gam_h-GAM_T)/GAM_T:.1%})")
    reg = consistent_region(V1, m1, v2, m2)
    if reg:
        mu_lo, mu_hi, g_lo, g_hi, n = reg
        print(f"±0.5 格相容区域: mu ∈ [{mu_lo:.3f}, {mu_hi:.3f}], "
              f"gamma ∈ [{g_lo:.5f}, {g_hi:.5f}]")
        print(f"  区间宽/真值: mu {(mu_hi-mu_lo)/MU_T:.0%}, gamma {(g_hi-g_lo)/GAM_T:.0%}")

print()
print("=" * 72)
print("组 C (不可辨识) 的解重叠程度详查")
print("=" * 72)
r = 1.1
v2 = r * V1
m1 = rnd_half(stop_dist(V1, MU_T, GAM_T))
m2 = rnd_half(stop_dist(v2, MU_T, GAM_T))
reg = consistent_region(V1, m1, v2, m2)
mu_lo, mu_hi, g_lo, g_hi, n = reg
print(f"测量 m1={m1}±0.5, m2={m2}±0.5 格")
print(f"相容区域包围盒: mu ∈ [{mu_lo:.3f}, {mu_hi:.3f}] (跨度 {(mu_hi-mu_lo)/MU_T:.0%} 真值),")
print(f"               gamma ∈ [{g_lo:.5f}, {g_hi:.5f}] (跨度 {(g_hi-g_lo)/GAM_T:.0%} 真值)")
# 沿 s1 = m1 曲线取若干 mu, 解出 gamma, 检查 s2 是否也落在 m2 ± 0.5 内
samples = [0.05, 0.10, 0.20, 0.30, 0.40]
print("沿 s1=m1 的解曲线取点, 检查第二组测量 (|s2-m2|<=0.5 即两条都满足):")
for mu in samples:
    lo, hi = 1e-9, 10.0
    for _ in range(300):
        mid = math.sqrt(lo * hi)
        if stop_dist(V1, mu, mid) > m1:
            lo = mid
        else:
            hi = mid
    gam = math.sqrt(lo * hi)
    r1 = stop_dist(V1, mu, gam) - m1
    r2v = stop_dist(v2, mu, gam) - m2
    ok = "两条都满足" if (abs(r1) <= EPS and abs(r2v) <= EPS) else "仅满足 s1"
    print(f"  mu={mu:5.2f}, gamma={gam:8.5f}: s1 残差 {r1:+.3f}, s2 残差 {r2v:+.3f} 格 -> {ok}")
