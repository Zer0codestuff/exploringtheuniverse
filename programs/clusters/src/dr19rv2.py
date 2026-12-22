"""RVS velocity scatter (rv_renormalised_gof) as a test of the two kinds of N-rich giants: control with giants in living clusters. dr19rv2.py control | open"""
import sys, os, numpy as np, pandas as pd; sys.path.insert(0, "."); from scipy.stats import poisson, gamma
C = "data/clusters/dr19/rv_dr4.parquet"
if not os.path.exists(C):
    from gdr4 import tap; d = pd.read_csv("nodes/nitrogen-rich-giants-two-origins/stars.csv.gz"); o = []
    for i in range(0, len(d), 1000): ids = ",".join(map(str, d.source_id[i:i + 1000])); o.append(tap.tap(f"SELECT source_id, ruwe, rv_renormalised_gof, rv_nb_transits, has_systemic_rv, radial_velocity_error, phot_g_mean_mag, bp_rp, parallax FROM gaiadr4.gaia_source WHERE source_id IN ({ids})"))
    pd.concat(o).to_parquet(C)
S = pd.read_parquet("data/clusters/dr19/nodestars_rv.parquet").merge(pd.read_parquet(C), on="source_id", how="left"); S = S[S.rv_renormalised_gof.notna() & (S.rv_nb_transits > 4)]
N = pd.read_csv("nodes/globular-clusters-lack-wide-binaries/stars.csv.gz", low_memory=False); f = pd.concat([pd.read_parquet("data/clusters/rvcols.parquet"), pd.read_parquet("data/clusters/rvcols_field.parquet")]).drop_duplicates("source_id"); N = N.merge(f, on="source_id"); N = N[N.rv_renormalised_gof.notna() & (N.rv_nb_transits > 4)]; N["G"] = N.phot_g_mean_mag; N["dist_kpc"] = N.D; N["MG"] = N.G - 5 * np.log10(N.D * 100)
c = S[(S.n_rich == 0) & (S.ce_fe <= .3)]; X = lambda t: np.c_[t.G / .4, np.log10(t.dist_kpc) / .08, t.feh / .15, t.MG / .5, np.log10(t.rv_nb_transits) / .15]
def match(s, c, T, k=8, dmax=None, col="rv_renormalised_gof"):
    D = ((X(s)[:, None] - X(c)[None]) ** 2).sum(-1); i = np.argsort(D, 1)[:, :k]; ok = np.ones(len(s), bool) if dmax is None else np.sqrt(np.take_along_axis(D, i, 1)).mean(1) < dmax; e = (c[col].values[i] > T).mean(1)[ok].sum(); n = int((s[col].values[ok] > T).sum()); return ok.sum(), n, e
def say(nm, s, c, Ts=(2, 4, 6, 8, 12), **k):
    for T in Ts: m, n, e = match(s, c, T, **k); print(f"  {nm:34s} gof > {T:2d}: {n:4d} of {e:6.1f} in {m}, ratio {n/e:.2f} ({gamma.ppf(.025,max(n,1e-9))/e:.2f} to {gamma.ppf(.975,n+1)/e:.2f}), share {100*n/m:.1f} percent")
if __name__ == "__main__":
    print(N.cluster.value_counts().head(8).to_dict(), "columns", len(N), "controls", len(c)); fld = N.cluster.isna() | N.cluster.astype(str).str.lower().isin(["field", "nan"]); cl = N[~fld & (N.rrh > 1.5)]; print("cluster giants outside 1.5 half-light radii", len(cl), "node 1 field giants", fld.sum())
    print("SHARE variable by M_G: normal field giants of the N-rich test | cluster giants"); B = [-4, -2.2, -1.5, -.8, 0, 1, 3]
    for T in (4, 8): print(T, (100 * (c.rv_renormalised_gof > T).groupby(pd.cut(c.MG, B)).mean()).round(1).tolist(), (100 * (cl.rv_renormalised_gof > T).groupby(pd.cut(cl.MG, B)).mean()).round(1).tolist(), cl.groupby(pd.cut(cl.MG, B)).size().tolist())
    print("cluster giants against matched normal field giants (mean match distance below 1.5)"); say("clusters", cl, c, dmax=1.5); say("clusters, M_G > -1.5", cl[cl.MG > -1.5], c, dmax=1.5); say("clusters, r > 3 rh", cl[cl.rrh > 3], c, dmax=1.5)
    print("astrometric pairs among the controls:"); x = c[c.det == 1]; print({T: (int((x.rv_renormalised_gof > T).sum()), len(x)) for T in (4, 6, 8)})
    if sys.argv[1] == "open":
        r = S[S.n_rich == 1]
        for nm, s in (("Ce <= 0.3", r[r.ce_fe <= .3]), ("Ce > 0.3", r[r.ce_fe > .3])): say(nm, s, c); say(nm + ", M_G > -1.5", s[s.MG > -1.5], c); say(nm + ", halo orbits", s[s.vphi < 100], c)
