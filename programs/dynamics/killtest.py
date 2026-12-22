"""How often does a matched single star show a source like the one next to HD 7977? Same peak finder on all 552 matched control stars (magnitude, colour, sky area)."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics"]
import resimg as R, resbulk as B; from scipy.ndimage import convolve
T = 510911618569239040; c = pd.read_csv("nodes/hd7977-no-close-flyby/false_acc.csv"); B.fetch(c.source_id.tolist(), 3); disk = (np.hypot(*np.mgrid[-3:4, -3:4]) * 30 < 90).astype(float)
def pk(s):
    z = R.get(s)
    if z is None: return None
    f = np.nan_to_num(z["f"]); m = convolve(f, disk, mode="constant"); k = (R.RR > 120) & (R.RR < 700); j = np.where(k, m, -1e9).argmax(); r = R.RR.flat[j]; dx, dy = R.DX.flat[j], R.DY.flat[j]; opp = m[int(round(-dy / 30 + 50.5)), int(round(-dx / 30 + 50.5))]; ring = np.abs(R.RR - r) < 45; return m.flat[j], r, R.PA.flat[j], m.flat[j] - np.median(m[ring]), opp
t = pk(T); rows = [(s, *q) for s in c.source_id if (q := pk(s)) is not None]; d = pd.DataFrame(rows, columns="source_id ap r pa over opp".split()).merge(c, on="source_id"); d.to_csv("data/dynamics/killtest.csv", index=False)
print("HD 7977: aperture %.0f e/s at r %.0f PA %.0f, over ring median %.0f, opposite %.0f" % t); print(len(d), "controls with image of", len(c)); q = d[(d.sig < 3.5) & (d.ruwe < 1.2)]; print("single-star controls", len(q), "aperture pct 50/90/99/100", np.percentile(q.over, [50, 90, 99, 100]).round(0), "equal or stronger:", (q.over >= t[3]).sum())
print("all controls equal or stronger:", (d.over >= t[3]).sum(), "of", len(d)); print(d[d.over >= .5 * t[3]][["source_id", "r", "pa", "over", "acc", "sig", "ruwe", "ax", "ay"]].round(2).to_string())
