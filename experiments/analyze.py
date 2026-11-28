#!/usr/bin/env python3
"""颤振实验数据分析：从四组轨迹中提取起振帧、周期、包络增长率与极限环振幅。

用法：
    python3 -I experiments/analyze.py experiments/runs experiments/out

输出：
    experiments/out/summary.json   全部数值结果
    控制台打印理论/实测对照表
"""
import json
import sys
from pathlib import Path

import numpy as np

# ---- 实验参数（与 cmd/friction 默认值一致）----
M, K, C = 1.0, 144.0, 0.4
G, N = 2.0, 2.0          # 重力与法向力 N=m*g
H = 1.0 / 60.0
VB = 0.1
ALPHAS = [0.0, 0.1, 0.5, 1.0]
ONSET_A = 0.01           # 起振判据：位移峰幅达到该阈值（格）
LC_FROM = 1200           # 极限环统计起始帧


def load(run_dir: Path, alpha: float):
    name = f"alpha_{alpha:g}.csv"
    d = np.genfromtxt(run_dir / name, delimiter=",", names=True)
    return {k: d[k] for k in d.dtype.names}


def af_initial(x, n):
    """前两个自然周期内的最大峰幅，用作峰高过滤的基准。"""
    m = n <= 70
    return float(np.max(np.abs(x[m])))


def find_peaks(y, n, min_height):
    """简单局部极大检测，按最小峰高过滤数值噪声峰，返回 (帧号, 幅值)。"""
    idx = [i for i in range(1, len(y) - 1)
           if y[i] > y[i - 1] and y[i] > y[i + 1] and y[i] >= min_height]
    if not idx:
        return np.array([]), np.array([])
    idx = np.array(idx)
    return n[idx], y[idx]


def fit_envelope(nf, af, window):
    """在给定帧窗口内对峰幅做指数拟合 ln A = a + sigma*t，返回 sigma 与窗口内峰数。"""
    m = (nf >= window[0]) & (nf <= window[1])
    t, a = nf[m] * H, af[m]
    keep = a > 1e-12
    t, a = t[keep], a[keep]
    if len(t) < 4:
        return float("nan"), len(t)
    coef = np.polyfit(t, np.log(a), 1)
    return float(coef[0]), len(t)


def main():
    run_dir, out_dir = Path(sys.argv[1]), Path(sys.argv[2])
    out_dir.mkdir(parents=True, exist_ok=True)

    omega_n = np.sqrt(K / M)
    period_n = 2 * np.pi / omega_n / H
    alpha_crit = C / N
    results = {"params": {"m": M, "k": K, "c": C, "N": N, "dt": H,
                          "alpha_crit": alpha_crit,
                          "omega_n": omega_n, "period_n_frames": period_n,
                          "onset_threshold": ONSET_A}, "runs": {}}

    print(f"理论: alpha_crit = c/N = {alpha_crit:.3f} s/格")
    print(f"理论: omega_n = sqrt(k/m) = {omega_n:.4f} rad/s, 周期 = {period_n:.2f} 帧 "
          f"({2 * np.pi / omega_n:.4f} s)\n")
    header = f"{'alpha':>6} {'界内/外':>6} {'sigma理论':>10} {'sigma实测':>10} {'周期(帧)':>9} {'起振帧':>7} {'极限环振幅':>10}"
    print(header)

    for alpha in ALPHAS:
        d = load(run_dir, alpha)
        n, x, u, stick = d["frame"], d["x"], d["u"], d["stick"]
        # 峰检测：最小峰高取初始峰幅的 15%，滤掉后期离散摩擦造成的噪声峰。
        nf_all, af_all = find_peaks(x, n, 0.15 * af_initial(x, n))
        # 线性段测量窗口统一取前 320 帧（约 10 个自然周期）：界内组在此期间
        # 仍是干净的指数衰减，界外组在此期间尚未进入极限环。
        win = (1, 320)
        nf, af = nf_all, af_all
        sigma_meas, npeaks = fit_envelope(nf, af, win)
        beta = alpha - alpha_crit
        sigma_th = N * beta / (2 * M)
        # 频率与周期：早期窗口内峰间帧距的中位数。
        early = nf <= 320
        period_meas = float(np.median(np.diff(nf[early])))
        omega_meas = 2 * np.pi / (period_meas * H)
        # 起振帧：界外组首个超过阈值的峰；界内组记 None（无起振）。
        onset = None
        onset_pred_th = None
        onset_pred_fit = None
        if alpha > alpha_crit:
            big = nf_all[af_all >= ONSET_A]
            onset = int(big[0]) if len(big) else None
            # 由包络公式 A(n)=A0*exp(sigma*n*h) 反解起振帧，
            # 分别用连续理论 sigma 与实测拟合 sigma，给出预测区间。
            a0 = float(af_all[0])
            n0 = float(nf_all[0])
            onset_pred_th = int(round(n0 + np.log(ONSET_A / a0) / (sigma_th * H)))
            onset_pred_fit = int(round(n0 + np.log(ONSET_A / a0) / (sigma_meas * H)))
        # 极限环振幅：末段位移的 (max-min)/2 与速度振幅。
        tail = n >= LC_FROM
        lc_x = float((x[tail].max() - x[tail].min()) / 2)
        lc_v = float((d["v"][tail].max() - d["v"][tail].min()) / 2)

        results["runs"][str(alpha)] = {
            "side": "outside" if alpha > alpha_crit else "inside",
            "sigma_theory": sigma_th,
            "sigma_measured": sigma_meas,
            "fit_peaks": npeaks,
            "period_frames": period_meas,
            "omega_measured": omega_meas,
            "onset_frame": onset,
            "onset_pred_theory_sigma": onset_pred_th,
            "onset_pred_fitted_sigma": onset_pred_fit,
            "limit_cycle_amp_x": lc_x,
            "limit_cycle_amp_v": lc_v,
            "stick_fraction": float(stick.mean()),
        }
        print(f"{alpha:>6} {'界外' if alpha > alpha_crit else '界内':>6} "
              f"{sigma_th:>10.4f} {sigma_meas:>10.4f} {period_meas:>9.2f} "
              f"{str(onset):>7} {lc_x:>10.5f}")

    (out_dir / "summary.json").write_text(json.dumps(results, ensure_ascii=False, indent=2))
    print(f"\n已写出 {out_dir / 'summary.json'}")


if __name__ == "__main__":
    main()
