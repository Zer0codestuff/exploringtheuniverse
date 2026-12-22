"""Coordinator check: raw epochs, own linear fit with acceleration, for the white dwarf node. Coordinates and motions from gaia_source."""
import sys; sys.path.insert(0, ".")
import numpy as np, pandas as pd
from gdr4 import epochs
d = pd.read_csv("nodes/no-planets-around-white-dwarfs/data/stars.csv", dtype={"source_id": str})
def fit(b, jit=0.):
    s, c, t = np.sin(b.th.values), np.cos(b.th.values), b.t.values
    A = np.column_stack([s, c, s*t, c*t, b.fw.values, (b.fov == b.fov.max())*1., s*t*t/2, c*t*t/2]); sg = np.hypot(b.s.values, jit)
    M = A/sg[:, None]; w = b.w.values/sg; C = np.linalg.inv(M.T@M); x = C@M.T@w
    x5 = np.linalg.lstsq(M[:, :6], w, rcond=None)[0]
    return x, C, ((w-M[:, :6]@x5)**2).sum(), ((w-M@x)**2).sum()
for name in ("EGGR 199", "Stein 2051 B", "van Maanen 2"):
    r = d[d.name == name].iloc[0]; b = epochs.load(int(r.source_id)); b = b[b.s < 5].reset_index(drop=True)
    j = 0.
    for _ in range(30):
        x, C, c5, c7 = fit(b, j); red = c7/(len(b)-8)
        if red < 1: break
        j += .01
    mu = np.array([r.pmra, r.pmdec]); u = mu/np.hypot(*mu); a, Ca = x[6:8], C[6:8, 6:8]
    al, sal = a@u, np.sqrt(u@Ca@u); v = np.array([-u[1], u[0]]); ac, sac = a@v, np.sqrt(v@Ca@v)
    k = 2*np.hypot(*mu)*1e-3*r.parallax*1e-3/4.740470/206264.806*1e6
    print(f"{name}: N={len(b)} jit={1e3*j:.0f} uas chi2 5p {c5:.1f} 7p {c7:.1f} | acc E,N {1e3*a[0]:.1f} {1e3*a[1]:.1f} +- {1e3*np.sqrt(Ca[0,0]):.1f} {1e3*np.sqrt(Ca[1,1]):.1f} uas/yr2 | along motion {1e3*al:.1f}+-{1e3*sal:.1f}, across {1e3*ac:.1f}+-{1e3*sac:.1f} | vr={-1e3*al/k:.0f}+-{1e3*sal/k:.0f} km/s")
