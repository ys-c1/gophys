#!/usr/bin/env python3
"""
Settlement-order effect on the available static-friction budget.

Physics: a unit-mass point circle (same as internal/solver: no rotation, scalar
invMass) rests on a plane at incline theta. Basis n = outward normal,
t = downhill tangent. Per-frame gravity impulse Jg = m*g*dt splits into
  normal press-in   Jn = Jg*cos(theta)
  tangent slide     Jt = Jg*sin(theta)
Coulomb static-friction budget = mu * (usable normal impulse).

The two settlement orders differ in which "usable normal impulse" the tangent
clamp sees:
  reference (normal settled first, correct normal load): N_ref = Jg*cos(theta)
  tangent-first   (normal not yet set): N_ours = N_ref * f(theta)

We give the analytic geometric factor f(theta)=cos(theta), the parameter-band
boundary from its reciprocal, and cross-check against a sequential-impulse sim.
"""
import csv
import json
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

G = 9.8
M = 1.0
DT = 1.0 / 60.0
JG = M * G * DT
ANGLES = [10.0, 17.0, 24.0]
MUS = [0.3, 0.5]

OUT = os.path.join(os.path.dirname(__file__), "..", "artifacts")
os.makedirs(OUT, exist_ok=True)


def rad(deg):
    return math.radians(deg)


# 1) available static-friction budget under the two orders
def budget_table():
    rows = []
    for theta in ANGLES:
        c, s = math.cos(rad(theta)), math.sin(rad(theta))
        jn = JG * c
        jt = JG * s
        for mu in MUS:
            ref = mu * jn
            f = c
            ours = mu * jn * f
            rows.append({
                "theta_deg": theta, "mu": mu,
                "Jn_normal_impulse": jn, "Jt_tangent_demand": jt,
                "F_ref_normalFirst": ref, "f_factor_cos": f,
                "F_ours_tangentFirst": ours,
                "ratio_ours_over_ref": ours / ref,
            })
    return rows


# 2) the order-induced factor f(theta) and the band boundary from 1/f
def factor_and_bounds():
    rows = []
    for theta in ANGLES:
        c, s = math.cos(rad(theta)), math.sin(rad(theta))
        f = c
        mu_ref = s / c                 # tan(theta)
        mu_ours = mu_ref / f           # tan/f = sin/cos^2
        rows.append({
            "theta_deg": theta, "f_cos": f, "inv_f_sec": 1.0 / f,
            "tan_theta": s / c,
            "mu_crit_ref_normalFirst": mu_ref,
            "mu_crit_ours_tangentFirst": mu_ours,
        })
    return rows


# 3) sequential-impulse simulation mirroring solver.go impulse formulas
def simulate(order, theta_deg, mu, iters=8, warm=True, frames=3600):
    th = rad(theta_deg)
    nx, ny = -math.sin(th), math.cos(th)
    tx, ty = math.cos(th), math.sin(th)
    vx = vy = 0.0
    im = 1.0 / M
    warm_n = warm_t = 0.0
    for _ in range(frames):
        vy -= G * DT
        if warm:
            vx += nx * warm_n * im + tx * warm_t * im
            vy += ny * warm_n * im + ty * warm_t * im
        acc_n = acc_t = 0.0
        for _ in range(iters):
            if order == "normalFirst":
                vn = vx * nx + vy * ny
                if vn < 0:
                    jn = -vn / im
                    vx += nx * jn * im
                    vy += ny * jn * im
                    acc_n += jn
                limit = mu * acc_n
                vt0 = vx * tx + vy * ty
                j = max(-limit, min(limit, -vt0 / im))
                vx += tx * j * im
                vy += ty * j * im
                acc_t += j
            else:
                # tangent first: normal not settled this frame; without warm
                # start the first-pass normal reference is zero -> no budget.
                limit = mu * (warm_n if warm else 0.0)
                vt0 = vx * tx + vy * ty
                j = max(-limit, min(limit, -vt0 / im))
                vx += tx * j * im
                vy += ty * j * im
                acc_t += j
                vn = vx * nx + vy * ny
                if vn < 0:
                    jn = -vn / im
                    vx += nx * jn * im
                    vy += ny * jn * im
                    acc_n += jn
        warm_n, warm_t = acc_n, acc_t
    return vx * tx + vy * ty


def verdicts():
    rows = []
    for theta in ANGLES:
        c = math.cos(rad(theta))
        for mu in MUS:
            vt_ref = simulate("normalFirst", theta, mu)
            vt_ours = simulate("tangentFirst", theta, mu, warm=False)
            ref_hold = mu >= math.tan(rad(theta))
            ours_hold = mu >= (math.tan(rad(theta)) / c)
            rows.append({
                "theta_deg": theta, "mu": mu,
                "sim_vt_normalFirst": vt_ref, "sim_vt_tangentFirst": vt_ours,
                "band_ref_holds": ref_hold, "band_ours_holds": ours_hold,
                "in_overlap": ref_hold and ours_hold,
                "f_cos": c, "inv_f": 1.0 / c,
            })
    return rows


# 4) figure: overlaid parameter bands + per-group verdict + sim cross-check
def make_figure(bounds, verdict_rows):
    BLUE, ORANGE, RED, GREEN = "#2a78d6", "#eb6834", "#d03b3b", "#0ca30c"
    SURFACE, GRID, INK, MUTED = "#fcfcfb", "#e1e0d9", "#0b0b0b", "#52514e"
    fig, (ax1, ax2, ax3) = plt.subplots(
        3, 1, figsize=(11, 11.5),
        gridspec_kw={"height_ratios": [2.2, 1.0, 1.0]})
    fig.patch.set_facecolor(SURFACE)
    for ax in (ax1, ax2, ax3):
        ax.set_facecolor(SURFACE)
        ax.grid(True, color=GRID, lw=0.8)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(colors=MUTED)

    # top: hold bands per angle, reference vs tangent-first
    y = 0
    yticks, ylabels = [], []
    for idx, b in enumerate(bounds):
        th = b["theta_deg"]
        ax1.barh(y, 1.0 - b["mu_crit_ref_normalFirst"],
                 left=b["mu_crit_ref_normalFirst"], height=0.62,
                 color=BLUE, alpha=0.28, edgecolor=BLUE, lw=1.2, zorder=2)
        ax1.barh(y, 1.0 - b["mu_crit_ours_tangentFirst"],
                 left=b["mu_crit_ours_tangentFirst"], height=0.28,
                 color=ORANGE, alpha=0.55, edgecolor=ORANGE, lw=1.2, zorder=3)
        ax1.axvline(b["mu_crit_ref_normalFirst"], color=BLUE, ls=":", lw=1.0, zorder=1)
        ax1.axvline(b["mu_crit_ours_tangentFirst"], color=ORANGE, ls="--", lw=1.0, zorder=1)
        # stagger boundary labels above/below so adjacent rows never collide
        if idx % 2 == 0:
            ax1.text(b["mu_crit_ref_normalFirst"], y + 0.44,
                     f"tan={b['mu_crit_ref_normalFirst']:.3f}",
                     color=BLUE, fontsize=8, va="bottom", ha="left")
            ax1.text(b["mu_crit_ours_tangentFirst"], y - 0.46,
                     f"1/f={b['inv_f_sec']:.3f} -> {b['mu_crit_ours_tangentFirst']:.3f}",
                     color=ORANGE, fontsize=8, va="top", ha="left")
        else:
            ax1.text(b["mu_crit_ref_normalFirst"], y - 0.46,
                     f"tan={b['mu_crit_ref_normalFirst']:.3f}",
                     color=BLUE, fontsize=8, va="top", ha="left")
            ax1.text(b["mu_crit_ours_tangentFirst"], y + 0.44,
                     f"1/f={b['inv_f_sec']:.3f} -> {b['mu_crit_ours_tangentFirst']:.3f}",
                     color=ORANGE, fontsize=8, va="bottom", ha="left")
        yticks.append(y)
        ylabels.append(f"theta={th:.0f} deg")
        y += 1

    for mu in MUS:
        ax1.axvline(mu, color=INK, ls="-", lw=1.4, alpha=0.55, zorder=4)
        ax1.text(mu, y - 0.35, f"mu={mu}", color=INK, fontsize=9,
                 ha="center", va="bottom",
                 bbox=dict(boxstyle="round,pad=0.18", fc=SURFACE, ec="none", alpha=0.85))

    ax1.set_yticks(yticks)
    ax1.set_yticklabels(ylabels, color=INK)
    ax1.set_xlim(0, 1.0)
    ax1.set_ylim(-0.7, y - 0.05)
    ax1.set_xlabel("friction coefficient  mu", color=INK)
    ax1.set_title("Hold (no-slide) parameter bands. Blue = normal-first reference (mu >= tan); "
                  "Orange = tangent-first (mu >= tan/f), f=cos. Overlap = agreement region.",
                  color=INK, fontsize=11, pad=12)
    ax1.legend(handles=[
        Patch(facecolor=BLUE, alpha=0.28, edgecolor=BLUE, label="reference band: mu >= tan(theta)"),
        Patch(facecolor=ORANGE, alpha=0.55, edgecolor=ORANGE,
              label="tangent-first band: mu >= tan(theta)/f(theta), f=cos(theta)")],
        loc="upper left", bbox_to_anchor=(0.32, 0.30), frameon=True,
        facecolor=SURFACE, edgecolor="#c3c2b7", labelcolor=INK, fontsize=8.5)

    # middle: per-group band membership; groups outside overlap get factor callouts
    labels = [f"{r['theta_deg']:.0f}deg\nmu={r['mu']}" for r in verdict_rows]
    xpos = list(range(len(verdict_rows)))
    for p, r in zip(xpos, verdict_rows):
        ax2.bar(p - 0.2, 1 if r["band_ref_holds"] else 0.06, width=0.36,
                color=GREEN if r["band_ref_holds"] else RED, alpha=0.85, zorder=3)
        ax2.bar(p + 0.2, 1 if r["band_ours_holds"] else 0.06, width=0.36,
                color=GREEN if r["band_ours_holds"] else RED, alpha=0.55,
                edgecolor=ORANGE, lw=1.0, zorder=3)
        if not r["in_overlap"]:
            ax2.annotate(f"OUT of overlap\nf=cos={r['f_cos']:.3f}\n1/f={r['inv_f']:.3f}",
                         xy=(p, 0.16), xytext=(0, 4), textcoords="offset points",
                         ha="center", fontsize=7.5, color=RED, fontweight="bold")
    ax2.set_xticks(xpos)
    ax2.set_xticklabels(labels, color=INK, fontsize=8)
    ax2.set_ylim(0, 1.4)
    ax2.set_yticks([0, 1])
    ax2.set_yticklabels(["slides", "holds"], color=INK)
    ax2.set_ylabel("analytic band verdict", color=INK)
    ax2.set_title("Per-group analytic verdict (solid=reference, outlined=tangent-first). "
                  "Groups outside the overlap are annotated with f and 1/f.",
                  color=INK, fontsize=10, pad=10)
    ax2.legend(handles=[
        Patch(facecolor=GREEN, alpha=0.85, label="inside band (holds)"),
        Patch(facecolor=RED, alpha=0.85, label="outside band (slides)")],
        loc="upper right", frameon=False, labelcolor=INK, fontsize=8.5)

    # bottom: sim steady downhill speed, including the zero-budget degenerate swap
    vt_ref = [abs(r["sim_vt_normalFirst"]) for r in verdict_rows]
    vt_ours = [abs(r["sim_vt_tangentFirst"]) for r in verdict_rows]
    w = 0.38
    ax3.bar([p - w / 2 for p in xpos], vt_ref, width=w, color=BLUE,
            label="normal-first |vt|", zorder=3)
    ax3.bar([p + w / 2 for p in xpos], vt_ours, width=w, color=ORANGE,
            label="tangent-first, zero normal budget |vt|", zorder=3)
    ax3.axhline(1e-3, color=MUTED, ls=":", lw=1.0)
    ax3.set_xticks(xpos)
    ax3.set_xticklabels(labels, color=INK, fontsize=8)
    ax3.set_ylabel("steady downhill |vt|", color=INK)
    ax3.set_title("Sequential-impulse cross-check. A literal tangent-first swap has no normal "
                  "reference on its first pass (f->0, budget=0), so it slides at every angle; "
                  "the cos factor above is the geometric envelope, this is the implementation limit.",
                  color=INK, fontsize=9, pad=10)
    ax3.legend(frameon=False, labelcolor=INK, fontsize=8.5)

    fig.tight_layout(h_pad=2.4)
    path = os.path.join(OUT, "friction_bands.png")
    fig.savefig(path, dpi=150, bbox_inches="tight")
    return path


def main():
    budgets = budget_table()
    bounds = factor_and_bounds()
    verd = verdicts()

    with open(os.path.join(OUT, "budget_table.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(budgets[0].keys()))
        w.writeheader()
        w.writerows(budgets)
    with open(os.path.join(OUT, "factor_bounds.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(bounds[0].keys()))
        w.writeheader()
        w.writerows(bounds)
    with open(os.path.join(OUT, "verdicts.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(verd[0].keys()))
        w.writeheader()
        w.writerows(verd)
    with open(os.path.join(OUT, "analysis.json"), "w") as fh:
        json.dump({"constants": {"G": G, "m": M, "dt": DT, "Jg": JG},
                   "budgets": budgets, "bounds": bounds, "verdicts": verd},
                  fh, indent=2, ensure_ascii=False)
    path = make_figure(bounds, verd)

    print(f"Jg = m*g*dt = {JG:.6f} N*s/frame\n")
    print("== available static-friction budget (per-frame impulse, N*s) ==")
    print(f"{'th':>4} {'mu':>4} {'Jn=Jg cos':>10} {'Jt=Jg sin':>10} "
          f"{'F_ref=muJn':>10} {'f=cos':>7} {'F_ours':>10} {'ratio':>6}")
    for r in budgets:
        print(f"{r['theta_deg']:>4.0f} {r['mu']:>4.1f} {r['Jn_normal_impulse']:>10.5f} "
              f"{r['Jt_tangent_demand']:>10.5f} {r['F_ref_normalFirst']:>10.5f} "
              f"{r['f_factor_cos']:>7.4f} {r['F_ours_tangentFirst']:>10.5f} "
              f"{r['ratio_ours_over_ref']:>6.3f}")
    print("\n== factor and band boundaries ==")
    for b in bounds:
        print(f"th={b['theta_deg']:>4.0f}  f=cos={b['f_cos']:.4f}  1/f=sec={b['inv_f_sec']:.4f}  "
              f"ref crit mu=tan={b['mu_crit_ref_normalFirst']:.4f}  "
              f"ours crit mu={b['mu_crit_ours_tangentFirst']:.4f}")
    print("\n== per-angle slide verdicts vs bands ==")
    for r in verd:
        print(f"th={r['theta_deg']:>4.0f} mu={r['mu']:.1f} | sim vt ref={r['sim_vt_normalFirst']:>9.4f} "
              f"ours={r['sim_vt_tangentFirst']:>9.4f} | ref_band={r['band_ref_holds']} "
              f"ours_band={r['band_ours_holds']} overlap={r['in_overlap']}")
    print(f"\nfigure: {os.path.abspath(path)}")


if __name__ == "__main__":
    main()
