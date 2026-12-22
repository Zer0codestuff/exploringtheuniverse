"""Figure of nodes/dr4-black-hole-candidates-blend-test."""
import os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); B, O, T, G = "#257de0", "#f47230", "#191919", "#666666"
plt.rcParams.update({"font.size": 11, "axes.edgecolor": "#bbbbbb", "text.color": T, "axes.labelcolor": G, "xtick.color": G, "ytick.color": G, "font.family": "DejaVu Sans"})
fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.9), gridspec_kw=dict(width_ratios=[1.25, 1], wspace=.12))
a = ax[0]; N = [("0826", "4511290951726598656", (5.44, .70, .82)), ("0521", "GD1382.18.3097", (8.5, 2.9, 10.3)), ("0323", "4055680099471023616", (12.6, 4.0, 8.4)), ("0648", "5968055622725412736", (13.1, 8.1, 23.6))]
for i, (n, e, p) in enumerate(N):
    y = 3 - i; a.errorbar(p[0], y + .24, xerr=[[p[1]], [p[2]]], fmt="D", color=G, ms=6, lw=2)
    for m, c, d in ((1, B, 0), (0, O, -.24)): q = pd.read_parquet(f"{R}/data/ogle/nest/{e}_{m}.parquet").M.quantile([.16, .5, .84]).values; a.errorbar(q[1], y + d, xerr=[[q[1] - q[0]], [q[2] - q[1]]], fmt="o", color=c, ms=8, lw=2)
a.set_xscale("log"); a.set_xlim(.08, 60); a.set_xticks([.1, .3, 1, 3, 10, 30], ["0.1", "0.3", "1", "3", "10", "30"]); a.minorticks_off(); a.set_yticks([3, 2, 1, 0], ["ULENS-" + n[0] for n in N]); a.tick_params(axis="y", length=0, labelcolor=T); a.set_ylim(-.55, 3.75); a.axvline(3, color="#cccccc", lw=1, zorder=0); a.text(3.1, 3.58, "black holes above 3", color=G, fontsize=9.5); a.set_xlabel("Lens mass (solar masses), median and 68%")
for c, m, l in ((G, "D", "published"), (B, "o", "this work, source alone"), (O, "o", "this work, source plus unseen companion")): a.plot([], [], m, color=c, ms=7, label=l)
a.legend(loc="upper left", bbox_to_anchor=(0, .97), frameon=False, fontsize=9.5, labelcolor=T); a.set_title("Mass depends on light Gaia cannot resolve, except for 0826", loc="left", fontsize=12, color=T)
b = ax[1]; bins = np.arange(-1, 46, 1.5)
for n, e, c, o in (("0826", "4511290951726598656", O, .97), ("0521", "GD1382.18.3097", B, 37.73)):
    d = pd.read_parquet(f"{R}/data/lensing/boot_{e}.parquet"); d = d[d.truth == "N"].gain; b.hist(d, bins, histtype="step", color=c, lw=2, label=f"simulated ULENS-{n}, no companion"); b.axvline(o, color=c, lw=2, ls=(0, (4, 2))); b.text(o + (.7 if n == "0826" else -.7), 370, f"observed\n{n}", ha="left" if n == "0826" else "right", va="top", color=T, fontsize=10)
b.set_xlim(-1, 45); b.set_ylim(0, 390); b.set_xlabel("Gain in -2 ln L from adding a companion"); b.set_ylabel("Simulations out of 1,000"); b.legend(loc="center", bbox_to_anchor=(.52, .5), frameon=False, fontsize=9.5, labelcolor=T); b.set_title("0521 needs the companion", loc="left", fontsize=12, color=T); b.yaxis.set_label_position("right"); b.yaxis.tick_right()
for x in ax: [x.spines[s].set_visible(False) for s in ("top", "left", "right")]
fig.savefig(R + "/nodes/dr4-black-hole-candidates-blend-test/figure1.png", dpi=140, bbox_inches="tight", facecolor="white")
