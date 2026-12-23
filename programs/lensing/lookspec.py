"""Plot DESI spectra with galaxy lines marked. usage: lookspec.py <csv> <z> <out.png>"""
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
d = pd.read_csv(sys.argv[1]); z = float(sys.argv[2])
L = {"[OII]": 3728.5, "K": 3934.8, "H": 3969.6, "Hd": 4102.9, "G": 4305.6, "Hb": 4862.7, "[OIII]": 5008.2, "Mgb": 5176.6, "NaD": 5895.6, "Ha": 6564.6}
f, ax = plt.subplots(3, 1, figsize=(15, 12))
for a, b in zip(ax, "BRZ"):
    q = d[d.arm == b]; n = 8; m = len(q) // n * n
    w = q.wave.values[:m].reshape(-1, n).mean(1); iv = q.ivar.values[:m].reshape(-1, n); fl = q.flux.values[:m].reshape(-1, n)
    s = iv.sum(1); y = np.where(s > 0, (fl * iv).sum(1) / np.maximum(s, 1e-9), np.nan)
    a.step(w, y, lw=.7); a.plot(w, 1 / np.sqrt(np.maximum(s, 1e-9)), lw=.4, c="grey"); a.set_ylim(np.nanpercentile(y, [.5, 99.5]) + [-1, 2])
    for k, v in L.items():
        if w[0] < v * (1 + z) < w[-1]: a.axvline(v * (1 + z), c="r", lw=.5); a.text(v * (1 + z), a.get_ylim()[1], k, fontsize=8)
    a.axvspan(1216 * 3.413 - 5, 1216 * 3.413 + 5, alpha=.2) if b == "B" else None
    for k, v in {"CIV": 1549, "CIII]": 1909, "MgII": 2799}.items():
        if w[0] < v * 3.413 < w[-1]: a.axvline(v * 3.413, c="b", lw=.5, ls=":"); a.text(v * 3.413, a.get_ylim()[0], k + " q", color="b", fontsize=8)
f.tight_layout(); f.savefig(sys.argv[3], dpi=65)
