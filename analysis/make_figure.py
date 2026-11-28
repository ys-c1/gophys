# make_figure.py — 由 decay_data.csv + group_summary.json 绘制三组衰减曲线核对图。
# 英文标注（环境无 CJK 字体）。布局：上行 vt vs 碰撞序号 k，下行 vt vs 时间 t。
import csv
import json
import math
import os
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
V0 = 60.0
RHO = 124.0
ALPHA0 = math.radians(20.0)

# 验证过的分类色（dataviz 参考 palette，light 模式前三槽）
GROUP_COLORS = {"1": "#2a78d6", "3": "#eb6834", "5": "#1baf7a"}
INK_PRIMARY = "#1c1c1a"
INK_SECONDARY = "#6b6a66"
GRID = "#e8e7e2"
SURFACE = "#fcfcfb"

rows = defaultdict(list)
with open(os.path.join(HERE, "decay_data.csv")) as f:
    for r in csv.DictReader(f):
        rows[(r["group"], int(r["seed"]))].append(r)
summary = {s["target_deg"]: s for s in json.load(open(os.path.join(HERE, "group_summary.json")))}

fig, axes = plt.subplots(2, 3, figsize=(10.2, 5.6), sharey=True,
                         gridspec_kw=dict(hspace=0.42, wspace=0.12))
fig.patch.set_facecolor(SURFACE)

for col, g in enumerate(["1", "3", "5"]):
    color = GROUP_COLORS[g]
    s = summary[float(g)]
    db = math.radians(s["d_bar_deg"])
    runs = [rows[(g, sd)] for sd in range(5)]
    mink = min(len(r) for r in runs)
    tmin = min(float(r[-1]["t"]) for r in runs)

    # ── 上行：vt vs 碰撞序号 k ──
    ax = axes[0][col]
    ax.set_facecolor(SURFACE)
    for r in runs:
        ks = [int(x["k"]) for x in r]
        vt = [float(x["vt"]) for x in r]
        ax.plot(ks, vt, color=color, alpha=0.28, lw=1.0, zorder=2)
    kmean = np.arange(1, mink + 1)
    vtmean = [np.mean([float(r[k - 1]["vt"]) for r in runs]) for k in kmean]
    ax.plot(kmean, vtmean, color=color, lw=2.2, marker="o", ms=3.5,
            mfc=color, mec="none", zorder=4)
    kpred = np.arange(1, math.ceil(s["k_pred"]) + 1)
    ax.plot(kpred, V0 * np.cos(ALPHA0 + 2 * (kpred - 1) * db),
            color=INK_SECONDARY, lw=1.6, ls=(0, (4, 2)), zorder=3)
    ax.set_title(f"mean normal bias δ̄ = {g}°", fontsize=10, color=INK_PRIMARY)
    ax.set_xlabel("collision k", fontsize=9, color=INK_SECONDARY)
    if col == 0:
        ax.set_ylabel("vt (cells/s)", fontsize=9, color=INK_SECONDARY)

    # ── 下行：vt vs 时间 t ──
    ax = axes[1][col]
    ax.set_facecolor(SURFACE)
    tg = np.linspace(0, tmin, 200)
    curves = []
    for r in runs:
        tt = np.array([float(x["t"]) for x in r])
        vv = np.array([float(x["vt"]) for x in r])
        ax.plot(tt, vv, color=color, alpha=0.28, lw=1.0, zorder=2)
        tt0 = np.concatenate([[0.0], tt])
        vv0 = np.concatenate([[V0 * math.cos(ALPHA0)], vv])
        curves.append(np.interp(tg, tt0, vv0))
    ax.plot(tg, np.mean(curves, axis=0), color=color, lw=2.2, zorder=4)
    tlin = np.linspace(0, tmin, 50)
    ax.plot(tlin, V0 * math.cos(ALPHA0) - (db * V0 * V0 / RHO) * tlin,
            color=INK_SECONDARY, lw=1.6, ls=(0, (4, 2)), zorder=3)
    ax.set_xlabel("t (s)", fontsize=9, color=INK_SECONDARY)
    if col == 0:
        ax.set_ylabel("vt (cells/s)", fontsize=9, color=INK_SECONDARY)

for ax in axes.flat:
    ax.grid(True, color=GRID, lw=0.7, zorder=0)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(GRID)
    ax.tick_params(colors=INK_SECONDARY, labelsize=8)
axes[0][0].set_ylim(-4, 62)

# 图例行：线型含义（颜色 = 组，由面板标题承载）
from matplotlib.lines import Line2D
handles = [
    Line2D([], [], color=INK_SECONDARY, lw=1.0, alpha=0.4, label="orbit (1 seed)"),
    Line2D([], [], color=INK_PRIMARY, lw=2.2, label="ensemble mean (5 orbits)"),
    Line2D([], [], color=INK_SECONDARY, lw=1.6, ls=(0, (4, 2)),
           label="theory: v·cos(α₀+2(k−1)δ̄) / v·cosα₀−(δ̄v²/ρ)t"),
]
fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False,
           fontsize=8.5, bbox_to_anchor=(0.5, -0.015))
fig.suptitle("Tangential-velocity decay inside a circular container — "
             "biased-normal reflection vs theory (v = 60 cells/s, α₀ = 20°)",
             fontsize=11, color=INK_PRIMARY, y=0.99)
out = os.path.join(HERE, "decay_curves.png")
fig.savefig(out, dpi=200, bbox_inches="tight", facecolor=SURFACE)
print("wrote", out)
