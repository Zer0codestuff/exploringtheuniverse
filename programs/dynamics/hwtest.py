"""Goal E (a, b): kick or untouched orbit for heavy white dwarfs at 200 to 350 pc. hwtest.py phot | light | open
light: control only (0.55 to 0.80 Msun and luminous companions), written to look at the chain before the heavy ones are seen"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import dcan200 as A, tmass, ids; D = A.D; W = "../hw/"; BI = np.linspace(0, 1, 11); g = np.random.default_rng(11)
def phot():
    from gdr4.tap import tap_async
    q = pd.read_parquet(D + W + "sel.parquet"); t = tmass.tmass(q[["source_id", "ra", "dec", "pmra", "pmdec"]].fillna(0)); q.merge(t[["source_id", "k_m", "ph_qual", "sep"]], on="source_id", how="left").to_parquet(D + W + "tmass_sel.parquet"); print("selected", len(q), len(t), flush=True)
    c = tap_async("select source_id, ra, dec, pmra, pmdec, parallax, phot_g_mean_mag, bp_rp, ruwe from gaiadr4.gaia_source where random_index < 30000000 and parallax between 2.857 and 5 and parallax_over_error > 20 and phot_g_mean_mag < 16 and ruwe < 1.1 and bp_rp is not null", poll=4, verbose=False, maxwait=1500); c["MG"] = c.phot_g_mean_mag + 5 * np.log10(c.parallax / 100); c = c[c.MG.between(3, 8.2)]; print("quiet controls", len(c)); c = c.sample(min(4000, len(c)), random_state=1); t = tmass.tmass(c[["source_id", "ra", "dec", "pmra", "pmdec"]]); c.merge(t[["source_id", "k_m", "ph_qual", "sep"]], on="source_id", how="left").to_parquet(D + W + "tmass_ctl.parquet"); print("with 2MASS", len(t))
def census(sg=15): return A.census(sg, (1000 / 350, 5), W + "final.parquet", fits=W + "fit.parquet", tm=W + "tmass_sel.parquet", ctl=W + "tmass_ctl.parquet")
OKM = lambda m: (m.dl > 15) & (m.jit < .5) & (m.e < .93) & (m.red < 2) & (m.Amin / m.A > .8) & (m.A < 1.1)
def acc(m, lo, hi, p0, p1):
    q = m[m.M2.between(lo, hi) & m.P0.between(p0, p1)]; n, k = np.histogram(q.e0, BI)[0], np.histogram(q.e0, BI, weights=OKM(q).astype(float))[0]; r = (k + 1) / (n + 2); r[9] = r[8] if n[9] < 10 else r[9]; return r
def kick(P, M, sig, k=20000):
    """eccentricities of a circular orbit after an isotropic Maxwellian kick (one-dimensional spread sig, km/s)"""
    u = sig / (29.785 * (M / P)**(1 / 3)) * g.standard_normal((k, 3)); v = u + [0, 1, 0]; X = np.array([1., 0, 0]); e = np.linalg.norm(np.cross(v, np.cross(np.tile(X, (k, 1)), v)) - X, axis=1); return e[(v**2).sum(1) < 2]
def dens(h, a): h = h / h.sum() * 10 + .02; h = h * a; return h / h.sum()
def test(z, m, lum, amL, p0, p1, tag, sig=3.5):
    """z: heavy dark companions; m: injections at 200 to 350 pc; lum: luminous companions, amL their acceptance"""
    a = acc(m, .95, 1.2, p0, p1); U = dens(np.histogram(lum.e, BI)[0] / amL, a); b = np.clip((z.e.values * 10).astype(int), 0, 9)
    H = lambda s: np.array([dens(np.histogram(kick(P, M, s), BI)[0] + 0., a) for P, M in zip(z.P, z.M1 + z.m2)]); K = H(sig); i = np.arange(len(z)); T = np.log(K[i, b] / U[b]).sum(); L = np.log(K / U)
    dr = lambda Q: (np.cumsum(Q, 1)[None] < g.random((20000, len(z)))[..., None]).sum(2).clip(0, 9); tk = L[i, dr(K)].sum(1); tu = L[i, dr(np.tile(U, (len(z), 1)))].sum(1)
    print(f"{tag}: {len(z)} heavy, mean e {z.e.mean():.3f} +- {z.e.std() / len(z)**.5:.3f}; luminous {len(lum)}, mean {lum.e.mean():.3f}; T = lnL(kick) - lnL(untouched) = {T:.2f} | kick {sig} expects {tk.mean():.1f} (5% point {np.quantile(tk, .05):.1f}), p(T this low if kick) = {(tk <= T).mean():.4f} | untouched expects {tu.mean():.1f} (95% point {np.quantile(tu, .95):.1f}), p(T this high if untouched) = {(tu >= T).mean():.4f}")
    S = np.array([.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 7, 8, 10, 12, 15]); l = np.array([np.log(H(s)[i, b]).sum() for s in S]); lu = np.log(U[b]).sum(); k = l > l.max() - 1.92; print(f"    any kick: best spread {S[l.argmax()]} km/s ({S[k].min()} to {S[k].max()}), ln(kick/untouched) = {l.max() - lu:.2f}; e histogram {np.bincount(b, minlength=10).tolist()}, kick 3.5 expects {np.round(K.sum(0), 1).tolist()}, untouched {np.round(U * len(z), 1).tolist()}")
def load():
    m = pd.read_parquet(D + W + "mock.parquet"); m = m[m.P0.notna()]; m2 = pd.read_parquet(D + "dcmock200.parquet"); m2 = m2[m2.P0.notna()]; f = pd.read_parquet(D + "final200.parquet"); f = f[f.sg > 15]; return m, m2, f
def lumi(f, p0, p1): return f[f.meas & (f.pd < .2) & f.m2.between(.6, 1.2) & f.P.between(p0, p1)]
if __name__ == "__main__":
    k = sys.argv[1]
    if k == "phot": phot(); sys.exit()
    if k == "light":
        d = census(); m, m2, f = load(); d = ids.chk(d); print("measured", d.meas.sum(), "of", len(d)); l = d[d.dark & d.m2.between(.55, .8) & d.P.between(4, 30)]; f0 = f[f.dark & f.m2.between(.55, .8) & f.P.between(4, 30)]; print("light dark companions, 200 to 350 pc", len(l), "mean e %.3f" % l.e.mean(), "| 100 to 200 pc", len(f0), "%.3f" % f0.e.mean()); a, b = lumi(d, 4, 30), lumi(f, 4, 30); print("luminous 0.6 to 1.2: 200 to 350 pc", len(a), "mean e %.3f" % a.e.mean(), "| 100 to 200 pc", len(b), "%.3f" % b.e.mean()); print("acceptance in e: heavy", acc(m, .95, 1.2, 4, 30).round(2), "luminous at 100 to 200 pc", acc(m2, .6, 1.2, 4, 30).round(2)); print("number of heavy dark ones (e not shown):", (d.dark & d.m2.between(.95, 1.2) & d.P.between(4, 30)).sum(), "above 1.2:", (d.dark & (d.m2 > 1.2) & d.P.between(4, 30)).sum(), "A_min > 1:", d[d.bh].source_id.tolist())
