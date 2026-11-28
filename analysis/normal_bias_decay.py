# normal_bias_decay.py
#
# 圆形容器内球的反弹：法线偏差引起的切向速度衰减（轨迹变扁）。
#
# 场景：无重力、无摩擦、恢复系数 e = 1。质点球在半径 RHO 的圆内运动。
# 单位：长度 = 格，时间 = 秒，速度 = 格/秒。
#
# ── 法线偏差的浮点误差构造（report.md 中同样记载）──
#   接触角 theta = atan2(y, x) ∈ [0, 2π)。
#   模拟低精度浮点/定点角度存储：theta 按量子 Δ 做"向 +∞ 定向舍入"
#   （IEEE 754 定向舍入模式之一；等价于定点角度寄存器的上舍入）：
#         theta_q = Δ · ⌈theta / Δ⌉
#   接触法线取 ñ = (cos theta_q, sin theta_q)。
#   每次碰撞的偏差 δ_k = theta_q − theta ∈ [0, Δ)。
#   球逆时针环流（theta 单调递增），向 +∞ 舍入使法线恒向运动方向前倾，
#   故每次碰撞都削去一点切向速度 —— 与"轨迹越来越扁"的观察一致。
#
#   格点共振：确定性轨道 + 确定性舍入 ⇒ 接触角相位落在离散格点上，
#   单条轨道的 δ_k 均值一般 ≠ Δ/2，且随 Δ 跳变（跳幅 ~ Δ/碰撞数）。
#   因此每组用 5 条等效轨道（仅初始角位置 theta0 不同，物理全同）做
#   集合平均，并标定 Δ 使集合平均偏差 = 1°/3°/5°。
#
# ── 理论预测（推导见 report.md）──
#   精确映射：α_{k+1} = α_k + 2δ_k   （α = 速度与切线夹角）
#   闭式（δ_k ≈ δ̄）：vt(k) = v·cos(α0 + 2(k−1)·δ̄)
#   时间域（连续近似）：vt(t) = vt(0) − (δ̄·v²/ρ)·t（线性衰减）
#   撞平：k* ≈ 1 + (π/2 − α0)/(2δ̄)，t* ≈ ρ·cos(α0)/(δ̄·v)
#
# ── 判定 ──
#   衰减过快 = 集合平均的 k* 或 t* 比（离散）预测快 15% 以上
#   （阈值高于变率 δ_k 与离散化引起的固有涨落）。

import csv
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

RHO = 124.0          # 球心可达半径 = 容器半径 128 格 − 球半径 4 格
V0 = 60.0            # 速率（格/秒），反射是等距变换，全程守恒
ALPHA0_DEG = 20.0    # 首次撞击入射角（相对切线，度）
TARGETS_DEG = [1.0, 3.0, 5.0]           # 三组目标平均偏差
THETA0_DEG = [0.0, 47.0, 121.0, 215.0, 298.0]   # 集合种子：初始角位置
VT_STOP = 0.5        # vt ≤ 此值（格/秒）视为已撞平
MAXK = 1000
FAST_TOL = 0.15      # 衰减过快判定阈值


def quantize_angle(theta, delta_q):
    """低精度角度存储：向 +∞ 定向舍入到量子 delta_q 的网格。"""
    return delta_q * math.ceil(theta / delta_q)


def simulate(delta_q, theta0_deg):
    """事件驱动精确仿真：直线飞行 + 沿偏差法线的完全弹性反射。"""
    alpha0 = math.radians(ALPHA0_DEG)
    th0 = math.radians(theta0_deg)
    n0 = np.array([math.cos(th0), math.sin(th0)])
    t0 = np.array([-math.sin(th0), math.cos(th0)])
    p = RHO * n0
    v = V0 * (math.cos(alpha0) * t0 - math.sin(alpha0) * n0)
    t_now = 0.0
    recs = []
    for k in range(1, MAXK + 1):
        t_hit = -2.0 * float(p @ v) / float(v @ v)   # 直线与圆求交的正根
        p = p + v * t_hit
        t_now += t_hit
        theta = math.atan2(p[1], p[0]) % (2.0 * math.pi)
        n = np.array([math.cos(theta), math.sin(theta)])
        tang = np.array([-math.sin(theta), math.cos(theta)])
        vn = float(v @ n)
        vt = float(v @ tang)
        speed = float(np.hypot(v[0], v[1]))
        alpha = math.atan2(vn, vt)
        theta_q = quantize_angle(theta, delta_q)
        nq = np.array([math.cos(theta_q), math.sin(theta_q)])
        delta_k = theta_q - theta
        # 无摩擦完全弹性反射（冲量仅沿 ñ）：v' = v − 2(v·ñ)ñ
        v = v - 2.0 * float(v @ nq) * nq
        recs.append(dict(k=k, t=t_now, vt=vt, vn=vn, speed=speed,
                         alpha_deg=math.degrees(alpha),
                         delta_deg=math.degrees(delta_k)))
        if vt <= VT_STOP:
            break
    return recs


def ensemble(delta_q):
    return [simulate(delta_q, th0) for th0 in THETA0_DEG]


def ensemble_mean_delta_deg(runs):
    tot = sum(sum(r["delta_deg"] for r in recs) for recs in runs)
    cnt = sum(len(recs) for recs in runs)
    return tot / cnt


def calibrate_quantum(target_deg):
    """标定量子 Δ，使集合平均偏差 = target_deg。
    集合均值随 Δ 近似单调、分段光滑，扫描取最优即可。"""
    target = target_deg
    best_dq, best_err = None, float("inf")
    # 均匀假设下均值 ≈ Δ/2，在其 ±40% 内细扫
    for i in range(801):
        dq_deg = 2.0 * target * (0.6 + 0.8 * i / 800)
        m = ensemble_mean_delta_deg(ensemble(math.radians(dq_deg)))
        err = abs(m - target) / target
        if err < best_err:
            best_dq, best_err = dq_deg, err
    return math.radians(best_dq)


def t_pred_discrete(d_bar_rad):
    """撞平时间的离散和预测：t* = (2ρ/v)·Σ sin(α_j)，α_j = α0 + 2j·δ̄，
    求和包含越过 90° 的最后一段飞行。"""
    alpha0 = math.radians(ALPHA0_DEG)
    total, j = 0.0, 1
    while True:
        a = alpha0 + 2.0 * j * d_bar_rad
        total += math.sin(min(a, math.pi - a) if a > math.pi / 2 else a)
        if a >= math.pi / 2:
            break
        j += 1
    return (2.0 * RHO / V0) * total


def main():
    alpha0 = math.radians(ALPHA0_DEG)
    rows_out, summary = [], []
    for target_deg in TARGETS_DEG:
        delta_q = calibrate_quantum(target_deg)
        runs = ensemble(delta_q)
        d_bar_deg = ensemble_mean_delta_deg(runs)
        d_bar = math.radians(d_bar_deg)

        k_pred = 1.0 + (90.0 - ALPHA0_DEG) / (2.0 * d_bar_deg)
        t_pred = t_pred_discrete(d_bar)
        k_stars = [len(recs) for recs in runs]
        t_stars = [recs[-1]["t"] for recs in runs]
        k_ratio = float(np.mean(k_stars) / k_pred)
        t_ratio = float(np.mean(t_stars) / t_pred)
        too_fast = (k_ratio < 1.0 - FAST_TOL) or (t_ratio < 1.0 - FAST_TOL)

        map_resid = 0.0
        speed_err = 0.0
        dev_k_all, dev_t_all = [], []
        for recs in runs:
            al = np.array([r["alpha_deg"] for r in recs])
            cum = np.cumsum([r["delta_deg"] for r in recs])
            # 第 k+1 次碰撞的 α 应等于 α0 + 2·Σ_{i≤k}δ_i
            map_resid = max(map_resid, float(np.max(
                np.abs(al[1:] - (ALPHA0_DEG + 2.0 * cum[:-1])))))
            speed_err = max(speed_err, max(abs(r["speed"] - V0) for r in recs))
            ks = np.array([r["k"] for r in recs], dtype=float)
            vt = np.array([r["vt"] for r in recs])
            ts = np.array([r["t"] for r in recs])
            vt_cf = V0 * np.cos(np.radians(ALPHA0_DEG + 2.0 * (ks - 1.0) * d_bar_deg))
            dev_k_all.append(np.max(np.abs(vt - vt_cf)))
            vt_lin = V0 * math.cos(alpha0) - (d_bar * V0 * V0 / RHO) * ts
            dev_t_all.append(np.max(np.abs(vt - vt_lin)))

        summary.append(dict(
            target_deg=target_deg, delta_q_deg=math.degrees(delta_q),
            d_bar_deg=d_bar_deg, map_resid=map_resid, speed_err=speed_err,
            dev_k=float(np.mean(dev_k_all)), dev_t=float(np.mean(dev_t_all)),
            k_pred=k_pred, t_pred=t_pred,
            k_star_mean=float(np.mean(k_stars)), t_star_mean=float(np.mean(t_stars)),
            k_ratio=k_ratio, t_ratio=t_ratio, too_fast=too_fast,
        ))
        for si, recs in enumerate(runs):
            for r in recs:
                rows_out.append(dict(group=f"{target_deg:g}", seed=si, **r))

    with open(os.path.join(HERE, "decay_data.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["group", "seed", "k", "t", "vt", "vn",
                                          "speed", "alpha_deg", "delta_deg"])
        w.writeheader()
        w.writerows(rows_out)
    with open(os.path.join(HERE, "group_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    print(f"{'目标δ̄':>5} {'量子Δ':>7} {'集合δ̄':>7} {'映射残差':>9} "
          f"{'k*均/预测':>12} {'t*均/预测':>14} {'比值k':>6} {'比值t':>6} "
          f"{'vt(k)偏差':>9} {'vt(t)偏差':>9} {'速率误差':>9}  判定")
    for s in summary:
        verdict = "衰减过快!" if s["too_fast"] else "符合预测"
        print(f"{s['target_deg']:>4.1f}° {s['delta_q_deg']:>6.3f}° "
              f"{s['d_bar_deg']:>6.3f}° {s['map_resid']:>9.2e} "
              f"{s['k_star_mean']:>5.1f}/{s['k_pred']:>5.1f} "
              f"{s['t_star_mean']:>6.2f}/{s['t_pred']:>6.2f} "
              f"{s['k_ratio']:>6.3f} {s['t_ratio']:>6.3f} "
              f"{s['dev_k']:>9.3f} {s['dev_t']:>9.3f} {s['speed_err']:>9.1e}  {verdict}")


if __name__ == "__main__":
    main()
