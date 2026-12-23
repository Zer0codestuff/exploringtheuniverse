"""Goal E: eccentricity against period at fixed white dwarf mass, both volumes, pulls consistent with DR4; first-passage table for the node"""
import sys, numpy as np, pandas as pd
from scipy.stats import spearmanr
d = pd.read_csv("nodes/heavy-white-dwarfs-eccentric-orbits/orbits.csv.gz"); d = d[d.dark & ((d.A / d.A_dr4 - 1).abs() < .1)]
for v in ("200 to 350 pc", None):
    print("==", v or "both volumes"); q = d if v is None else d[d.volume == v]
    for lo, hi in ((.55, .7), (.7, .8), (.8, .95), (.95, 1.2)):
        x = q[q.M2_if_dark.between(lo, hi)]; r = spearmanr(x.P, x.e); print(f"{lo} to {hi}: {len(x)} stars, rank correlation {r[0]:.2f} (p {r[1]:.1g})", "; ".join(f"P {a}-{b}: {len(y)}, {y.e.mean():.3f} +- {y.e.std() / len(y)**.5:.3f}" for a, b in ((4, 5), (5, 6.5), (6.5, 9), (9, 30)) for y in [x[x.P.between(a, b)]]))
