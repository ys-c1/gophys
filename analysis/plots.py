#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""摩擦锥多边形近似：几何、方向偏差、等效摩擦与 μ 上界四张图。

数据来自 analysis/results.json（Go 实验 analysis/frictioncone 输出）。
标签用英文，避免无中文字体的环境里渲染成方块；中文解释在报告正文。
"""
import json
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, "results.json"), encoding="utf-8") as f:
    DATA = json.load(f)

# dataviz 参考调色板（light），已用 validate_palette.js 校验
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, MUTED, GRID, SURFACE = "#0b0b0b", "#52514e", "#e1e0d9", "#fcfcfb"
SERIES = {4: BLUE, 8: ORANGE, 16: AQUA}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Noto Sans CJK SC", "Ubuntu Sans"],
    "font.size": 10,
    "text.color": INK,
    "axes.edgecolor": "#c3c2b7",
    "axes.labelcolor": MUTED,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "axes.grid": True,
    "grid.color": GRID,
    "grid.linewidth": 0.8,
    "axes.facecolor": SURFACE,
    "figure.facecolor": SURFACE,
    "savefig.facecolor": SURFACE,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def fig_geometry(ax):
    """图1：方形 (n=4) 外接多边形与圆摩擦锥（切平面第一象限）。"""
    mu = DATA["mu"]
    theta = np.linspace(0, math.pi / 2, 200)
    ax.plot(mu * np.cos(theta), mu * np.sin(theta), color=MUTED, lw=2,
            label="Coulomb circle (radius = mu*N)")
    # 外接方形：边 x=muN、y=muN
    ax.plot([mu, mu], [0, mu], color=BLUE, lw=2, label="n=4 square facet")
    ax.plot([0, mu], [mu, mu], color=BLUE, lw=2)
    # 45° 顶点
    cx = cy = mu  # 方形顶点 (muN, muN)，半径 sqrt(2)muN
    ax.scatter([cx], [cy], s=45, color=ORANGE, zorder=5)
    ax.annotate("corner at 45 deg\nr = sqrt(2) mu N", (cx, cy),
                xytext=(0.06, 0.335), fontsize=9, color=INK,
                arrowprops=dict(arrowstyle="->", color=MUTED, lw=1))
    ax.plot([0, cx * math.cos(math.pi / 4)], [0, cy * math.sin(math.pi / 4)],
            color=MUTED, lw=1, ls=":")
    ax.set_aspect("equal")
    ax.set_xlabel("tangent impulse p_tx / N")
    ax.set_ylabel("tangent impulse p_ty / N")
    ax.set_title("Square friction cone vs Coulomb circle (mu = %.2f)" % mu)
    ax.legend(frameon=False, fontsize=9, loc="upper left")
    ax.set_xlim(0, 0.46)
    ax.set_ylim(0, 0.46)


def fig_sweep(ax):
    """图2：一个扇形内逐方位的等效摩擦系数比 1/cos(delta)。"""
    for g in DATA["groups"]:
        n = g["n"]
        sw = g["azimuth_sweep"]
        th = [p["theta_deg"] for p in sw]
        ratio = [p["mueff_ratio"] for p in sw]
        ax.plot(th, ratio, lw=2, color=SERIES[n], label="n = %d" % n)
        ax.annotate("n=%d" % n, (th[-1], ratio[-1]),
                    xytext=(4, 0), textcoords="offset points",
                    va="center", fontsize=9, color=SERIES[n])
    ax.axhline(1.0, color=MUTED, lw=1.5, ls="--")
    ax.annotate("exact circle", (1.2, 1.002), fontsize=9, color=MUTED)
    ax.set_xlabel("azimuth within one facet sector theta (deg)")
    ax.set_ylabel("effective friction ratio  mu_eff / mu")
    ax.set_title("Directional bias peaks at the corner (sector end)")
    ax.set_xlim(0, 45)
    ax.set_ylim(0.97, 1.45)


def fig_epsilon(ax):
    """图3：角上方向偏差角 epsilon_max(n,mu) 随 mu 的变化与容差线。"""
    mus = np.linspace(0.001, 1.0, 400)
    for n, color in SERIES.items():
        c = math.cos(math.pi / n)
        eps = np.degrees(np.arctan(mus / c) - np.arctan(mus))
        ax.plot(mus, eps, lw=2, color=color, label="n = %d" % n)
        peak_mu = math.sqrt(c)
        peak = math.degrees(math.atan(peak_mu / c) - math.atan(peak_mu))
        ax.scatter([peak_mu], [peak], s=30, color=color, zorder=5)
    for tol, style in ((2, "-"), (5, "-.")):
        ax.axhline(tol, color=MUTED, lw=1.3, ls=style)
        ax.annotate("tolerance %d deg" % tol, (0.985, tol + 0.12),
                    fontsize=9, color=MUTED, ha="right")
    ax.set_xlabel("friction coefficient mu")
    ax.set_ylabel("worst-case direction error epsilon_max (deg)")
    ax.set_title("Angular error as a function of n and mu")
    ax.legend(frameon=False, fontsize=9, loc="upper right")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 10.5)


def fig_bounds(ax):
    """图4：两档容差下各边数的可模拟 μ 上界 μ1（低摩擦根）。"""
    ns = [4, 8, 16]
    x = np.arange(len(ns))
    w = 0.36
    lows = {2: [], 5: []}
    for n in ns:
        for tol in (2, 5):
            b = next(b for b in DATA["bounds"] if b["n"] == n
                     and b["tolerance_deg"] == tol)
            lows[tol].append(b["low_root"] if b["binds"] else np.nan)
    b2 = ax.bar(x - w / 2, lows[2], w, color=BLUE, label="tolerance 2 deg")
    b5 = ax.bar(x + w / 2, lows[5], w, color=ORANGE, label="tolerance 5 deg")
    for bars, vals in ((b2, lows[2]), (b5, lows[5])):
        for rect, v in zip(bars, vals):
            if math.isnan(v):
                ax.annotate("no cap\n(peak < tol)", (rect.get_x() + rect.get_width() / 2, 0.04),
                            ha="center", fontsize=8.5, color=MUTED)
            else:
                ax.annotate("%.3f" % v, (rect.get_x() + rect.get_width() / 2, v + 0.012),
                            ha="center", fontsize=9, color=INK)
    ax.set_xticks(x)
    ax.set_xticklabels(["n = 4", "n = 8", "n = 16"])
    ax.set_ylabel("simulatable friction upper bound  mu_1")
    ax.set_title("Fewer facets -> smaller simulatable friction")
    ax.legend(frameon=False, fontsize=9, loc="upper left")
    ax.set_ylim(0, 0.68)


def main():
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.5))
    fig_geometry(axes[0, 0])
    fig_sweep(axes[0, 1])
    fig_epsilon(axes[1, 0])
    fig_bounds(axes[1, 1])
    fig.tight_layout(pad=2.2)
    out = os.path.join(HERE, "friction_cone_analysis.png")
    fig.savefig(out, dpi=150)
    print("wrote", out)


if __name__ == "__main__":
    main()
