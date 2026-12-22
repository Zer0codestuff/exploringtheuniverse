"""Final 100 pc dark companion census (rules frozen in LOG.md, 2026-12-22 14:00). Tables -> data/dynamics/vol/final.parquet"""
import sys, glob, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import dcmock as M, dcwd as W, mlr
from tiorb import m2dark
from scipy.stats import norm
from sklearn.neighbors import NearestNeighbors
D = "data/dynamics/vol/"; NF = 57243; XC = [.3, .6, .8, 1., 1.3, 1.7, 2.1]; YC = [2.2, 3.5, 4.9, 5.8, 7., 8., 9.]; CO = ["source_id", "G", "n", "sg", "plxo", "jit", "red", "P", "e", "A", "Amin", "Pmin", "emin"]


def sample():
    a = pd.read_parquet(D + "fgkfit.parquet")[CO].assign(src="main"); F = [a]
    for k in ("gap", "ext"): q = pd.read_parquet(f"data/dynamics/bhw/{k}_fit.parquet"); q = q[q.n >= 25]; F.append(q[CO].assign(src=k))
    d = pd.concat(F).drop_duplicates("source_id"); d = d[(d.plxo > 10) & (d.sg > 15)].copy(); d["MG"] = d.G + 5 * np.log10(d.plxo / 100); d = d[d.MG.between(3, 8.2)]
    p = pd.concat([pd.read_parquet(f, columns=["source_id", "ra", "dec", "pmra", "pmdec", "phot_g_mean_mag", "bp_rp", "radial_velocity"]) for f in glob.glob(D + "vol_*_*.parquet")]).drop_duplicates("source_id"); d = d.merge(p, on="source_id", how="left")
    d = d[~(d.MG < np.interp(d.bp_rp.fillna(1.), XC, YC) - 1.5)]; d["M1"] = mlr.mass(d.MG.values); d["m2"] = [m2dark(a, m) for a, m in zip(d.A, d.M1)]; d["ok"] = (d.n >= 25) & (d.jit < .5) & (d.e < .93) & (d.red < 2); d["meas"] = d.ok & (d.Amin / d.A > .8) & (d.A < 1.1); d["bh"] = d.ok & (d.Amin > 1)
    # K-band excess: the main sample has it; the added stars get it from the same controls
    s, c = W.excess(); k = d.source_id.isin(s.source_id); d = d.merge(s[["source_id", "dGK"]], on="source_id", how="left"); miss = d[d.dGK.isna() & d.bp_rp.notna()]
    if len(miss):
        import tmass; from sklearn.neighbors import KNeighborsRegressor; f = D + "tmass_add.parquet"
        try: t = pd.read_parquet(f)
        except FileNotFoundError: t = tmass.tmass(miss[["source_id", "ra", "dec", "pmra", "pmdec"]]); t.to_parquet(f)
        t = t[(t.ph_qual.str[2] == "A") & (t.sep < 1.5)]; X = lambda q: np.c_[q.bp_rp / .02, q.MG / .25]; r = KNeighborsRegressor(60).fit(X(c), c.GK); u = miss.drop(columns="dGK").merge(t[["source_id", "k_m"]], on="source_id"); u["dGK"] = u.phot_g_mean_mag - u.k_m - r.predict(X(u)); d = d.set_index("source_id"); d.loc[u.source_id, "dGK"] = u.dGK.values; d = d.reset_index()
    m = pd.read_parquet("data/dynamics/nssbulk/NssMasses.parquet"); m = m.sort_values("m2").drop_duplicates("source_id"); d = d.merge(m[["source_id", "m1", "m2", "m2_lower", "m2_upper", "fluxratio", "fluxratio_lower", "fluxratio_upper", "combination_method"]].rename(columns=dict(m1="dm1", m2="dm2")), on="source_id", how="left"); return d


def msgrid():
    """A, K excess and G light ratio of single and paired dwarfs against host mass"""
    X = W.mixer(); R = {}
    for M1 in np.arange(.55, 1.36, .05):
        for k, n in (("s", 1), ("p", 2)):
            q = np.linspace(.12, min(1., M1) if n == 1 else M1, 60); o = []
            for m in q: dk, f = W.expect(M1, [m] * n, X); o.append((A_(M1, m * n, f), dk, f))
            R[k, round(M1, 2)] = np.array(o)
    return R


def A_(M1, m2, f): M = M1 + m2; return (m2 / M - f / (1 + f)) * M ** (1 / 3)


def pdark(d, R, w0=.5, sk=.035):
    """probability that the companion is dark: white dwarf (no K excess, no light) against single dwarf or equal pair of the same A; prior w0 dark, rest shared"""
    P, T = [], []
    for r in d.itertuples():
        m = round(float(np.clip(np.round(r.M1 / .05) * .05, .55, 1.35)), 2); L = []; mx = 0
        for k in "sp":
            g = R[k, m]; mx = max(mx, g[:, 0].max()); i = np.where(np.diff(np.sign(g[:, 0] - r.A)))[0]
            for j in i: L.append(g[j])
        fr, ef = r.fluxratio, max((r.fluxratio_upper - r.fluxratio_lower) / 2, .008) if np.isfinite(r.fluxratio) and np.isfinite(r.fluxratio_upper) else np.nan
        def like(dk, f): return (norm.pdf(r.dGK, dk, sk) if np.isfinite(r.dGK) else 1.) * (norm.pdf(fr, f, ef) if np.isfinite(ef) and ef < .2 else 1.) + 1e-9
        if r.A > 1.05 * mx: P.append(1. if not (np.isfinite(ef) and fr > 4 * ef or r.dGK > .1) else 0.); T.append("above"); continue
        if not L: L = [R["p", m][R["p", m][:, 0].argmax()]]
        a = w0 * like(0, 0); b = (1 - w0) * np.mean([like(x[1], x[2]) for x in L]); P.append(a / (a + b)); T.append("mix")
    return np.array(P), T


def mocks():
    m = pd.read_parquet(D + "dcmock.parquet"); m = m[m.P0.notna()].copy(); m["sel"] = m.sel.fillna(False).astype(bool); m["ok"] = m.sel & (m.n >= 25) & (m.jit < .5) & (m.e < .93) & (m.red < 2); m["meas"] = m.ok & (m.Amin / m.A > .8) & (m.A < 1.1); m["bh"] = m.ok & (m.Amin > 1); return m


class Eff:
    """efficiency of the measured selection at (P, e, M2) from the dark injections, 80 nearest"""
    def __init__(s, m, kinds=("wd", "ns"), k=80): q = m[m.kind.isin(kinds)]; s.X = lambda P, e, M: np.c_[np.log(P) / .35, np.asarray(e) / .12, np.asarray(M) / .25]; s.y = q.meas.values.astype(float); s.nn = NearestNeighbors(n_neighbors=k).fit(s.X(q.P0, q.e0, q.M2))
    def __call__(s, P, e, M): return np.maximum(s.y[s.nn.kneighbors(s.X(P, e, M))[1]].mean(1), .02)


if __name__ == "__main__":
    d = sample(); R = msgrid(); d["pd"], d["how"] = pdark(d, R); d["dark"] = d.meas & (d.pd > .8); m = mocks(); E = Eff(m); d["eff"] = E(d.P, d.e, d.m2.clip(.45, 2.5)); d.to_parquet(D + "final.parquet")
    print("FGK accelerating, plx > 10:", d.src.value_counts().to_dict(), "| ok", d.ok.sum(), "measured", d.meas.sum(), "| A_min > 1:", d.bh.sum(), d[d.bh].source_id.tolist()); print("max A of dwarfs by host mass:", {k[1]: (round(R["s", k[1]][:, 0].max(), 2), round(v[:, 0].max(), 2)) for k, v in R.items() if k[0] == "p"})
    q = d[d.meas & (d.m2 > .85)].sort_values("m2", ascending=False); pd.set_option("display.width", 250); print(q[["source_id", "src", "G", "M1", "plxo", "P", "e", "A", "m2", "dGK", "dm1", "dm2", "fluxratio", "fluxratio_upper", "pd", "how", "eff"]].round(3).to_string())
    print("dark, by mass:"); z = d[d.dark & d.P.between(3, 30)]; print(z.groupby(pd.cut(z.m2, [.2, .45, .55, .65, .8, .95, 1.2, 1.6, 2.5])).agg(n=("e", "size"), e=("e", "median"), eff=("eff", "median")))
