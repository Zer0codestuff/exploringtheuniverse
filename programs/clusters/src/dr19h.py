"""Hot stars (RR Lyrae and horizontal branch) in the N-rich lists: temperature cut, astrometric and velocity ratios redone."""
import sys, io, contextlib, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; from scipy.stats import poisson, gamma
with contextlib.redirect_stdout(io.StringIO()): import dr19rv2 as V, dr19rv3 as W
S = pd.read_parquet("data/clusters/dr19/nodestars.parquet"); B = [3000, 4000, 4500, 5000, 5300, 5600, 9000]; c = S[S.n_rich == 0]
for t in ("first", "new"): s = S[S["sample"] == t]; print(t, "teff counts: normal", np.histogram(s[s.n_rich == 0].teff, B)[0], "rich Ce<=.3", np.histogram(s[(s.n_rich == 1) & (s.ce_fe <= .3)].teff, B)[0], "pairs", np.histogram(s[(s.n_rich == 1) & (s.ce_fe <= .3) & (s.det == 1)].teff, B)[0], "Ce>.3", np.histogram(s[(s.n_rich == 1) & (s.ce_fe > .3)].teff, B)[0], "pairs", np.histogram(s[(s.n_rich == 1) & (s.ce_fe > .3) & (s.det == 1)].teff, B)[0])
g = lambda n, e: f"{n} of {e:.1f} = {n/e:.2f} ({gamma.ppf(.025,max(n,1e-9))/e:.2f} to {gamma.ppf(.975,n+1)/e:.2f})"
def A(s): return V.match(s, V.c[V.c.source_id.isin(keep)], 2)[1:]
def Bt(s, k=8): c = W.c[(W.c.logg > 1.) & W.c.source_id.isin(keep)]; D = ((W.X(s)[:, None] - W.X(c)[None]) ** 2).sum(-1); i = np.argsort(D, 1)[:, :k]; return int((s.std_v_rad > 1).sum()), (c.std_v_rad.values[i] > 1).mean(1).sum()
rA = V.S[(V.S.n_rich == 1) & (V.S.MG > -1.5)]; rB = W.S[(W.S.n_rich == 1) & (W.S.n_good_rvs >= 2) & (W.S.std_v_rad >= 0) & (W.S.logg > 1.3)]
for tm in (9999, 5300, 5200, 5000):
    T = S[S.teff < tm]; keep = set(T.source_id); print("Teff <", tm)
    for nm, f in (("Ce<=.3", lambda s: s.ce_fe <= .3), ("Ce<=.3 halo", lambda s: (s.ce_fe <= .3) & (s.vphi < 100)), ("Ce>.3", lambda s: s.ce_fe > .3)):
        o = []; K = E = 0
        for t, s in T.groupby("sample"): c = s[(s.n_rich == 0) & (s.ce_fe <= .3)]; r = s[(s.n_rich == 1) & f(s)]; e = r.exposure.sum() * (c.det.sum() - c.false.sum()) / c.exposure.sum(); o.append(f"{t} {len(r)}: {g(r.det.sum(), e)} P {poisson.cdf(r.det.sum(), e):.3f}"); K += r.det.sum(); E += e
        a, b = rA[f(rA) & rA.source_id.isin(keep)], rB[f(rB) & rB.source_id.isin(keep)]; b1 = b[b["sample"] == "new"]; print(f"  {nm:12s}", " | ".join(o), f"| both {g(K, E)} P {poisson.cdf(K, E):.4f} || RVS {g(*A(a))} | SDSS {len(b)} stars {g(*Bt(b))}, new {g(*Bt(b1))}")
h = pd.read_parquet("data/clusters/dr19/halo.parquet"); h = h[h.vphi < 100]
for tm in (9999, 5300, 5200, 5000): q = h[h.teff < tm]; print("halo giants Teff <", tm, len(q), q.NR.sum(), round(q.NR.mean(), 4))
