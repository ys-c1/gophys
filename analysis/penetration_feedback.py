#!/usr/bin/env python3
"""穿透反馈调步长的稳定性数值核验。

模型: 残余穿透 p = c * v * h^2   (p 以格为单位)
反馈: h_{n+1} = h_n - g * (p_n - p_tol)
线性化: eps_{n+1} = (1 - G) eps_n,  G = 2*g*sqrt(c*v*p_tol)
稳定区间: 0 < G < 2  <=>  0 < g < 1/sqrt(c*v*p_tol) =: g_crit
kappa = g / g_crit; 1 < kappa < sqrt(1.5) 时收敛到稳定二周期轨道
    u± = (1 ± sqrt(kappa^2 - 1)) / kappa,  u = h / h*
"""
import math

C = 1.0          # 拟合常数, 1/s
P_TOL = 0.1      # 穿透容差, 格
KAPPAS = [0.3, 0.8, 1.2]
VELOCITIES = [("低", 2.0), ("高", 20.0)]   # 格/s
N = 200
U0 = 1.4         # 初始步长 h0 = 1.4 * h*

def run(v, kappa):
    h_star = math.sqrt(P_TOL / (C * v))
    g_crit = 1.0 / math.sqrt(C * v * P_TOL)
    g = kappa * g_crit
    h = U0 * h_star
    seq = []
    for _ in range(N):
        seq.append(h)
        p = C * v * h * h
        h = h - g * (p - P_TOL)
        if h <= 0:
            h = 1e-6  # 数值保护, 本组参数不触发
    return h_star, g_crit, g, seq

def fmt(xs):
    return " ".join(f"{x:.6f}" for x in xs)

print(f"模型 p = c*v*h^2, c={C} 1/s, p_tol={P_TOL} 格")
print(f"稳定区间: 0 < g < g_crit = 1/sqrt(c*v*p_tol), 即 0 < kappa < 1")
print(f"二周期存在: kappa>1; 二周期稳定: 1 < kappa < sqrt(1.5) = {math.sqrt(1.5):.4f}")
print()

for label, v in VELOCITIES:
    h_star = math.sqrt(P_TOL / (C * v))
    g_crit = 1.0 / math.sqrt(C * v * P_TOL)
    print(f"=== 入射速度 {label}组 v={v} 格/s ===")
    print(f"    不动点 h* = sqrt(p_tol/(c*v)) = {h_star:.6f} s")
    print(f"    临界增益 g_crit = {g_crit:.6f} s/格   稳定区间 g in (0, {g_crit:.6f})")
    for kappa in KAPPAS:
        hs, gc, g, seq = run(v, kappa)
        lam = 1 - 2 * kappa
        tail = seq[-6:]
        print(f"  [kappa={kappa}] g={g:.6f} s/格, 特征值 lambda=1-2k={lam:+.2f}")
        print(f"    序列前8帧: {fmt(seq[:8])}")
        print(f"    序列末6帧: {fmt(tail)}")
        if kappa <= 1.0:
            err = abs(seq[-1] - hs)
            print(f"    判定: |lambda|<1, 收敛; 末值与 h* 偏差 {err:.2e} -> 与区间预言一致")
        else:
            lo, hi = min(tail), max(tail)
            um = (1 - math.sqrt(kappa**2 - 1)) / kappa
            up = (1 + math.sqrt(kappa**2 - 1)) / kappa
            amp_pp = 2 * hs * math.sqrt(kappa**2 - 1) / kappa
            print(f"    判定: |lambda|>1, 越界 -> 相邻两帧来回跳(二周期)")
            print(f"    振荡区间(实测末6帧): [{lo:.6f}, {hi:.6f}] s")
            print(f"    振荡区间(解析 u±*h*): [{um*hs:.6f}, {up*hs:.6f}] s")
            print(f"    振荡幅度(峰-峰): 实测 {hi-lo:.6f} s, 解析 {amp_pp:.6f} s")
            print(f"    相对幅度: 实测 {(hi-lo)/2/hs*100:.1f}% , 解析 {amp_pp/2/hs*100:.1f}% of h*")
    print()
