"""生成可辨识性图：图1 单点条带与三组双落高窄带；图2 带宽-落高比曲线。"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np

import model
import invert

# 中文字体
fp = "/home/ys/.local/share/fonts/NotoSansCJKsc-Regular.ttf"
font_manager.fontManager.addfont(fp)
plt.rcParams["font.family"] = "Noto Sans CJK SC"
plt.rcParams["axes.unicode_minus"] = False

BLUE, ORANGE, AQUA, VIOLET = "#2a78d6", "#eb6834", "#1baf7a", "#6250d6"
INK, MUTED, SURFACE = "#0b0b0b", "#52514e", "#fcfcfb"

ESTAR, DSTAR = 0.80, 0.95
E = invert.E_GRID
D = invert.D_GRID
EE, DD = invert.EE, invert.DD


def cloud(H1, H2, continuous=False):
    h1 = float(model.apex_height(H1, ESTAR, DSTAR))
    h2 = float(model.apex_height(H2, ESTAR, DSTAR))
    if continuous:
        m1, m2 = h1, h2
    else:
        m1, m2 = int(round(h1)), int(round(h2))
    pts, b1, b2 = invert.feasible_cloud(H1, H2, m1, m2, continuous)
    g = invert.normalized_halfwidths(pts)
    return pts, g, (m1, b1), (m2, b2)


fig, axes = plt.subplots(2, 2, figsize=(11.5, 9.2), facecolor=SURFACE)
fig.suptitle("恢复系数 e 与阻尼保留率 d 的可辨识区域（高度以格计，容差 5%）",
             fontsize=14, color=INK)

# (a) 单点：一条等高条带，无交叉约束
ax = axes[0, 0]
H = 20.0
hstar = float(model.apex_height(H, ESTAR, DSTAR))
m = int(round(hstar))
w = invert.halfwidth(m)
hh = model.apex_height(H, EE, DD)
strip = np.abs(hh - m) <= w
ax.contourf(EE, DD, strip, levels=[0.5, 1.5], colors=[BLUE], alpha=0.30)
ax.contour(EE, DD, hh, levels=[m - w, m + w], colors=[BLUE], linewidths=1.2)
ax.plot(ESTAR, DSTAR, "*", color=ORANGE, markersize=15, markeredgecolor="white",
        markeredgewidth=0.8, zorder=5)
ax.set_title("(a) 单次下落 H=20：仅一条高度条带，参数不可辨识",
             fontsize=11, color=INK)
ax.set_xlabel("恢复系数 e", color=MUTED)
ax.set_ylabel("阻尼保留率 d", color=MUTED)
ax.annotate("真值 (0.80, 0.95)", (ESTAR, DSTAR), xytext=(0.60, 0.90),
            fontsize=9, color=INK,
            arrowprops=dict(arrowstyle="->", color=MUTED, lw=0.8))

panels = [
    (axes[0, 1], 10.0, 20.0, "(b) G1：落高 10–20，R=2（带过宽）"),
    (axes[1, 0], 20.0, 40.0, "(c) G2：落高 20–40，R=2"),
    (axes[1, 1], 10.0, 40.0, "(d) G3：落高 10–40，R=4"),
]
width_notes = []
for ax, H1, H2, title in panels:
    pts, g, (m1, b1), (m2, b2) = cloud(H1, H2)
    hh1 = model.apex_height(H1, EE, DD)
    hh2 = model.apex_height(H2, EE, DD)
    ok1 = np.abs(hh1 - m1) <= (b1[1] - b1[0]) / 2
    ok2 = np.abs(hh2 - m2) <= (b2[1] - b2[0]) / 2
    ax.contourf(EE, DD, ok1, levels=[0.5, 1.5], colors=[AQUA], alpha=0.16)
    ax.contourf(EE, DD, ok2, levels=[0.5, 1.5], colors=[VIOLET], alpha=0.16)
    ax.contourf(EE, DD, ok1 & ok2, levels=[0.5, 1.5], colors=[BLUE], alpha=0.45)
    ax.plot(ESTAR, DSTAR, "*", color=ORANGE, markersize=15,
            markeredgecolor="white", markeredgewidth=0.8, zorder=5,
            label="真值 (0.80, 0.95)")
    ax.set_title(title, fontsize=11, color=INK)
    ax.set_xlabel("恢复系数 e", color=MUTED)
    ax.set_ylabel("阻尼保留率 d", color=MUTED)
    from matplotlib.patches import Patch
    handles = [
        Patch(facecolor=AQUA, alpha=0.35, label="H=%g 高度条带" % H1),
        Patch(facecolor=VIOLET, alpha=0.35, label="H=%g 高度条带" % H2),
        Patch(facecolor=BLUE, alpha=0.55, label="交集＝可辨识窄带"),
        plt.Line2D([0], [0], marker="*", color="w", markerfacecolor=ORANGE,
                   markersize=13, label="真值"),
    ]
    ax.legend(handles=handles, fontsize=8, loc="upper right", framealpha=0.9)
    note = ("e 半宽 %.3f（%.1f×容差）\nd 半宽 %.4f（%.2f×容差）\n带厚归一 %.2f"
            % (g["e_halfwidth"], g["e_norm"], g["d_halfwidth"],
               g["d_norm"], g["thickness_norm"]))
    width_notes.append((title, note))
    ax.text(0.04, 0.05, note, transform=ax.transAxes, fontsize=8.5,
            color=INK, va="bottom",
            bbox=dict(boxstyle="round,pad=0.4", fc="white", ec=MUTED, alpha=0.85))

for ax in axes.flat:
    ax.set_facecolor(SURFACE)
    ax.grid(True, color="#d8d7d2", lw=0.5, alpha=0.7)
    ax.set_xlim(0.60, 1.0)
    ax.set_ylim(0.86, 1.0)
fig.tight_layout(rect=[0, 0, 1, 0.96])
fig.savefig("fig/bands.png", dpi=150, facecolor=SURFACE)
print("saved fig/bands.png")
for t, n in width_notes:
    print(t, "\n  ", n.replace("\n", " | "))
