"""Coordinator check: the small-star giants, raw epochs from DataLink, no colour calibration, own circular scan (20 to 3000 d), visit sign-flip null, own rate."""
import sys; sys.path.insert(0, "."); sys.path.insert(0, "programs/planets")
import numpy as np, pandas as pd
from gdr4 import epochs
from scipy.stats import gamma
d = pd.read_csv("nodes/giants-around-smallest-stars/data/detections.csv", dtype={"source_id": str})
q = d[(d.star_mass < .2005)].copy()
print(q[["name", "star_mass", "period", "planet_mass", "S", "ccd_scatter_ratio", "clean"]].to_string())
P = np.exp(np.linspace(np.log(20), np.log(3000), 1500)); rng = np.random.default_rng(5)
epochs.fetch([int(i) for i in q.source_id])
for r in q.itertuples():
    b = epochs.load(int(r.source_id)); b = b[b.s < 5].reset_index(drop=True); N = len(b); t = b.t.values
    s, c = np.sin(b.th.values), np.cos(b.th.values); sg = np.hypot(b.s.values, .05)
    A = np.column_stack([s, c, s*t, c*t, b.fw.values, (b.fov == b.fov.max())*1.])/sg[:, None]; w = b.w.values/sg
    Q0 = np.linalg.qr(A)[0]; res = w-Q0@(Q0.T@w); Q = []; R = []
    for p in P:
        f = 2*np.pi*t*365.25/p; B = np.column_stack([s*np.cos(f), s*np.sin(f), c*np.cos(f), c*np.sin(f)])/sg[:, None]
        B -= Q0@(Q0.T@B); a_, b_ = np.linalg.qr(B); Q.append(a_); R.append(b_)
    Q = np.stack(Q); pw = ((np.einsum("pnk,n->pk", Q, res))**2).sum(1); k = pw.argmax(); tot = (res**2).sum()
    x = np.linalg.solve(R[k], Q[k].T@res); S2 = (x**2).sum()/2; D = x[0]*x[3]-x[1]*x[2]; a0 = np.sqrt(S2+np.sqrt(max(S2**2-D**2, 0)))
    v = np.unique(np.floor(t*365.25/2), return_inverse=True)[1]; Z = res*rng.choice([-1, 1], (400, v.max()+1))[:, v]; Z -= (Z@Q0)@Q0.T
    nul = ((np.einsum("pnk,mn->pmk", Q, Z)**2).sum(2).max(0))/(Z**2).sum(1)
    au = a0/(1000/ (1/ (1))) if False else a0*1.0
    plx = np.linalg.lstsq(A, w, rcond=None)[0][4]; a_au = a0/plx; M = r.star_mass; mp = a_au*(M**2)**(1/3)*(P[k]/365.25)**(-2/3)*1047.6
    print(f"{r.name:12s} N={N} visits={v.max()+1} chi2 {tot:.0f}->{tot-pw[k]:.0f} P={P[k]:.0f} (table {r.period:.0f}) a0={a0:.2f} mas m={mp:.2f} (table {r.planet_mass:.2f}) frac={pw[k]/tot:.2f} null max {nul.max():.2f}", flush=True)
for lab, n, N_, C in (("<0.2, 0.3-3", 8, 901, 8/901/.0151), ("0.2-0.66, 0.3-3", 6, 1738, 6/1738/.0064)):
    print(lab, "implied completeness %.2f" % C, "rate 68%%: %.2f to %.2f %%" % tuple(100*gamma.ppf([.16, .84], n+.5)/N_/C))
