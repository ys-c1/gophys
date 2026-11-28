#!/usr/bin/env python3
"""颤振实验配图：三组子图展示衰减/增长、包络拟合与极限环。

用法：
    python3 -I experiments/plot.py experiments/runs experiments/out
输出：
    experiments/out/chatter.png
"""
import sys
import site
from pathlib import Path

sys.path.insert(0, site.getusersitepackages())  # -I 下手动接回用户安装的 matplotlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
import numpy as np

# 显式注册用户目录下的中文字体（-I/最小化环境下字体缓存可能扫不到）。
for _p in Path(site.getusersitepackages()).parent.parent.glob("fonts/**/*.tt[cf]"):
    fm.fontManager.addfont(str(_p))
for _p in Path.home().glob(".local/share/fonts/**/*.tt[cf]"):
    fm.fontManager.addfont(str(_p))

# dataviz 规范：分类槽位 1-4（蓝/橙/青/黄），浅底。
COLORS = {0.0: "#2a78d6", 0.1: "#eb6834", 0.5: "#1baf7a", 1.0: "#eda100"}
LS = {0.0: "-", 0.1: "--", 0.5: "-", 1.0: "--"}  # 线型作为颜色之外的次级编码
SURFACE, GRID, INK, MUTED = "#fcfcfb", "#e1e0d9", "#0b0b0b", "#898781"
H = 1 / 60
ALPHAS = [0.0, 0.1, 0.5, 1.0]
SIGMA_T = {a: 2.0 * (a - 0.2) / 2 for a in ALPHAS}  # N=2, m=1

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Noto Sans CJK SC", "DejaVu Sans"],
    "axes.edgecolor": "#c3c2b7", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK,
    "axes.facecolor": SURFACE, "figure.facecolor": SURFACE,
    "grid.color": GRID, "grid.linewidth": 0.8, "axes.grid": True,
    "font.size": 10,
})


def load(run_dir, a):
    return np.genfromtxt(run_dir / f"alpha_{a:g}.csv", delimiter=",", names=True)


def peaks(x, n):
    i = [j for j in range(1, len(x) - 1) if x[j] > x[j - 1] and x[j] > x[j + 1]]
    return np.array(i)


def main():
    run_dir, out_dir = Path(sys.argv[1]), Path(sys.argv[2])
    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(9, 10), height_ratios=[1.2, 1, 1])

    for a in ALPHAS:
        d = load(run_dir, a)
        n, x, v = d["frame"], d["x"], d["v"]
        t = n * H
        lab = f"α={a:g}"
        c, l = COLORS[a], LS[a]
        ax1.plot(t, x, color=c, ls=l, lw=1.4, label=lab)

        # 早期窗口的峰与指数包络拟合。
        m = n <= 320
        idx = peaks(x[m], n[m])
        tf, af = n[m][idx] * H, np.abs(x[m][idx])
        keep = af >= 0.15 * af.max()
        tf, af = tf[keep], af[keep]
        coef = np.polyfit(tf, np.log(af), 1)
        sig = coef[0]
        ax2.semilogy(tf, af, "o", color=c, ms=5,
                     label=f"{lab}: 实测 σ={sig:+.3f}/s（理论 {SIGMA_T[a]:+.3f}）")
        tt = np.linspace(tf.min(), tf.max(), 50)
        ax2.plot(tt, np.exp(coef[1]) * np.exp(sig * tt), color=c, ls=l, lw=1.2)

        # 末段极限环：速度轨迹。
        tail = n >= 1500
        ax3.plot(n[tail] * H, v[tail], color=c, ls=l, lw=1.1, label=lab)

    ax1.set_title("位移全程：界内两组（α=0、0.1）扰动衰减，界外两组（α=0.5、1）增长后进入极限环",
                  fontsize=11)
    ax1.set_ylabel("位移 x（格）")
    ax1.set_xlabel("时间（秒）")
    ax1.legend(loc="upper right", frameon=False, ncol=4, fontsize=9)

    ax2.set_title("早期峰幅包络（前 320 帧，约 10 个周期）：半对数斜率即增长率 σ", fontsize=11)
    ax2.set_ylabel("峰幅（格，对数轴）")
    ax2.set_xlabel("时间（秒）")
    ax2.set_ylim(3e-3, 2e-2)
    ax2.legend(loc="best", frameon=False, fontsize=8.5)

    ax3.set_title("末段速度（1500 帧之后）：界外两组维持等幅自激振荡，界内两组趋于平衡", fontsize=11)
    ax3.set_ylabel("速度 v（格/秒）")
    ax3.set_xlabel("时间（秒）")
    ax3.legend(loc="upper right", frameon=False, ncol=4, fontsize=9)

    for ax in (ax1, ax2, ax3):
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)

    fig.tight_layout(h_pad=2.2)
    out = out_dir / "chatter.png"
    fig.savefig(out, dpi=160)
    print("写出", out)


if __name__ == "__main__":
    main()
