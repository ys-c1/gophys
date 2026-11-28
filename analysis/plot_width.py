"""图2：窄带长度/厚度归一宽度随落高比 R 的变化，标注 5% 容差线与临界 R。"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np

from step3f_calib_sweep import calib_band

fp = "/home/ys/.local/share/fonts/NotoSansCJKsc-Regular.ttf"
font_manager.fontManager.addfont(fp)
plt.rcParams["font.family"] = "Noto Sans CJK SC"
plt.rcParams["axes.unicode_minus"] = False

BLUE, ORANGE, AQUA, VIOLET = "#2a78d6", "#eb6834", "#1baf7a", "#6250d6"
INK, MUTED, SURFACE = "#0b0b0b", "#52514e", "#fcfcfb"

Rs = np.linspace(1.3, 12.0, 220)
fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), facecolor=SURFACE, sharex=True)
for ax, (continuous, tag) in zip(axes, [(True, "连续观测 ±5%"),
                                        (False, "格观测（取整 ±0.5 格 ∪ 5%）")]):
    for H1, color in [(10.0, BLUE), (20.0, ORANGE), (40.0, AQUA)]:
        longs, thicks = [], []
        for R in Rs:
            ln, tn = calib_band(H1, H1 * R, continuous)
            longs.append(ln)
            thicks.append(tn)
        ax.plot(Rs, longs, color=color, lw=2, label="长度 H1=%g 格" % H1)
        ax.plot(Rs, thicks, color=color, lw=1.4, ls="--", alpha=0.75)
    ax.axhline(1.0, color=VIOLET, lw=1.6, ls=":", label="5% 容差 (=1)")
    ax.set_title(tag, fontsize=11.5, color=INK)
    ax.set_xlabel("落高比 R = H2 / H1", color=MUTED)
    ax.set_ylabel("归一宽度（× 5% 容差）", color=MUTED)
    ax.set_ylim(0, 4.2)
    ax.grid(True, color="#d8d7d2", lw=0.5, alpha=0.7)
    ax.set_facecolor(SURFACE)
    # 直接标注实线=长度、虚线=厚度（仅首个面板，避免重复）
    if ax is axes[0]:
        ax.text(11.6, 0.55, "虚线=带厚度\n（恒 <1）", fontsize=8.5, color=MUTED,
                ha="right", va="top")
axes[0].legend(fontsize=8.5, framealpha=0.9, loc="upper right")
fig.suptitle("可辨识窄带宽度随落高比 R 变化：厚度始终合格，长度需 R 足够大",
             fontsize=13, color=INK)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig("fig/width_vs_R.png", dpi=150, facecolor=SURFACE)
print("saved fig/width_vs_R.png")

# 输出临界 R 数值表
print("\n长度归一=1 的临界 R（厚度在该点均 ≪1）:")
for continuous, tag in [(True, "连续"), (False, "格")]:
    for H1 in (10.0, 20.0, 40.0):
        prev = None
        for R in Rs:
            ln, _ = calib_band(H1, H1 * R, continuous)
            if prev is not None and prev[1] > 1 >= ln:
                Rc = prev[0] + (1 - prev[1]) * (R - prev[0]) / (ln - prev[1])
                print("  %s H1=%2g: Rcrit=%.2f" % (tag, H1, Rc))
                break
            prev = (R, ln)
        else:
            print("  %s H1=%2g: R≤12 未达标" % (tag, H1))
