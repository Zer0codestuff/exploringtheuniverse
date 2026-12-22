"""Goal D: masses and dark flags of companions of FGK dwarfs at 100 to 200 pc. dcan200.py phot | census
Same cuts as the 100 pc census (dcfinal.py). `phot`: 2MASS for the selected stars and 4,000 quiet control stars of the same volume (zero point of the K excess)."""
import sys, glob, os, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import dcfinal as F, dcwd as W, mlr, tmass, ids
from tiorb import m2dark
from sklearn.neighbors import KNeighborsRegressor
D = F.D; X = lambda q: np.c_[q.bp_rp / .02, q.MG / .25]; COL = ["source_id", "ra", "dec", "pmra", "pmdec", "phot_g_mean_mag", "bp_rp", "ruwe", "parallax", "ipd_frac_multi_peak"]


def parents(): return pd.concat([pd.read_parquet(f) for f in glob.glob(D + "p200/*.parquet")]).drop_duplicates("source_id")


def phot():
    p = parents(); print(list(p.columns)); s = pd.read_parquet(D + "sel200b.parquet"); p["MG"] = p.phot_g_mean_mag + 5 * np.log10(p.parallax / 100)
    c = p[(p.ruwe < 1.1) & p.MG.between(3, 8.2) & p.bp_rp.notna() & (p.phot_g_mean_mag < 16)].sample(4000, random_state=1); d = p[p.source_id.isin(s.source_id)]
    for n, q in (("sel", d), ("ctl", c)): t = tmass.tmass(q[["source_id", "ra", "dec", "pmra", "pmdec"]].fillna(0)); q.merge(t[["source_id", "k_m", "ph_qual", "sep"]], on="source_id", how="left").to_parquet(D + f"tmass200_{n}.parquet"); print(n, len(q), len(t))


def phot2():
    """2MASS for the stars of the repaired selection (dcsel4.py)"""
    q = pd.read_parquet(D + "sel200d.parquet").rename(columns=dict(plx_gs="plx_single")); t = tmass.tmass(q[["source_id", "ra", "dec", "pmra", "pmdec"]].fillna(0)); q.merge(t[["source_id", "k_m", "ph_qual", "sep"]], on="source_id", how="left").to_parquet(D + "tmass200_new.parquet"); print(len(q), len(t))


def phot3():
    """2MASS for the accelerating stars without a long DR4 orbit (parents2.py)"""
    q = pd.read_parquet(D + "selacc.parquet"); t = tmass.tmass(q[["source_id", "ra", "dec", "pmra", "pmdec"]].fillna(0)); q.merge(t[["source_id", "k_m", "ph_qual", "sep"]], on="source_id", how="left").to_parquet(D + "tmass200_acc.parquet"); print(len(q), len(t))


def phot4():
    q = pd.read_parquet(D + "sel100e.parquet"); t = tmass.tmass(q[["source_id", "ra", "dec", "pmra", "pmdec"]].fillna(0)); q.merge(t[["source_id", "k_m", "ph_qual", "sep"]], on="source_id", how="left").to_parquet(D + "tmass200_e100.parquet"); print(len(q), len(t))


def census(sg=15, pl=(5, 10), out="final200.parquet", extra=False, fits=None, tm=None, ctl="tmass200_ctl.parquet"):
    r = lambda x: 1.4826 * np.median(np.abs(x - np.median(x))); s0, c0 = W.excess(); knn = KNeighborsRegressor(60).fit(X(c0), c0.GK)
    def ex(q): q = q.copy(); g = (q.ph_qual.str[2] == "A") & (q.sep < 1.5) & q.bp_rp.notna(); q["dGK"] = np.nan; q.loc[g, "dGK"] = q.phot_g_mean_mag[g] - q.k_m[g] - knn.predict(X(q[g])); return q
    c = ex(pd.read_parquet(D + ctl)); c = c[c.dGK.notna()]; zp = KNeighborsRegressor(200).fit(c[["bp_rp"]].values, c.dGK); print("controls at 100 to 200 pc: K excess against the 100 pc sequence: median %.3f, scatter %.3f" % (c.dGK.median(), r(c.dGK)))
    f = pd.read_parquet(D + fits) if fits else pd.concat([pd.read_parquet(D + "fit200b.parquet"), pd.read_parquet(D + "fit200d.parquet"), pd.read_parquet(D + "fitacc.parquet").assign(acc=True)] + ([pd.read_parquet(D + "fit100e.parquet")] if extra else [])); f = f[f.n >= 25].drop_duplicates("source_id"); t = pd.concat([pd.read_parquet(D + tm)] if tm else [pd.read_parquet(D + f"tmass200_{k}.parquet") for k in ("sel", "new", "acc") + (("e100",) if extra else ())]).drop_duplicates("source_id")[["source_id", "ra", "dec", "bp_rp", "phot_g_mean_mag", "k_m", "ph_qual", "sep"]].merge(f[["source_id", "plxo"]], on="source_id"); t["MG"] = t.phot_g_mean_mag + 5 * np.log10(t.plxo.clip(.1) / 100); t = ex(t); k = t.dGK.notna(); t.loc[k, "dGK"] -= zp.predict(t.loc[k, ["bp_rp"]].values); d = f.merge(t[["source_id", "ra", "dec", "bp_rp", "dGK"]], on="source_id").merge(pd.read_parquet(D + "nssall.parquet")[["source_id", "solution_type", "yr", "Ad", "eccentricity", "significance", "plx_gs"]], on="source_id", how="left"); d["old"] = d.source_id.isin(pd.read_parquet(D + "fit200b.parquet").source_id)
    d["MG"] = d.G + 5 * np.log10(d.plxo / 100); d = d[d.plxo.between(*pl) & (d.sg > sg) & d.MG.between(3, 8.2)]; d = d[~(d.MG < np.interp(d.bp_rp.fillna(1.), F.XC, F.YC) - 1.5)]; d["M1"] = mlr.mass(d.MG.values); d["m2"] = [m2dark(a, m) for a, m in zip(d.A, d.M1)]; d["m2lo"] = [m2dark(a, m) for a, m in zip(d.Amin, d.M1)]
    d["ok"] = (d.jit < .5) & (d.e < .93) & (d.red < 2); d["meas"] = d.ok & (d.Amin / d.A > .8) & (d.A < 1.1); d["bh"] = d.ok & (d.Amin > 1)
    m = pd.read_parquet("data/dynamics/nssbulk/NssMasses.parquet", filters=[("source_id", "in", d.source_id.tolist())]).sort_values("m2").drop_duplicates("source_id"); d = d.merge(m[["source_id", "m1", "m2", "m2_lower", "m2_upper", "fluxratio", "fluxratio_lower", "fluxratio_upper", "combination_method"]].rename(columns=dict(m1="dm1", m2="dm2")), on="source_id", how="left")
    d["pd"], d["how"] = F.pdark(d, F.msgrid()); d["dark"] = d.meas & (d.pd > .8); ids.chk(d).to_parquet(D + out); return d


def ecc(d, N=20000):
    """frozen test: light 0.55 to 0.80 against heavy 0.95 to 2.0 Msun; labels permuted only among stars of similar period and host mass. Stars used in the held-out test (dcheld2.py) are left out in the second line."""
    h0 = set(pd.read_parquet(D + "held_an.parquet").source_id); g = np.random.default_rng(3); E = F.Eff(F.mocks()); d = d[d.dark & d.P.between(4, 30) & (d.m2.between(.55, .8) | d.m2.between(.95, 2.))]
    for n, q in (("all", d), ("not used before", d[~d.source_id.isin(h0)]), ("not used before, P > 5 yr", d[~d.source_id.isin(h0) & (d.P > 5)])):
        h = (q.m2 >= .95).values; e = q.e.values
        if h.sum() < 2: print(n, "only", h.sum(), "heavy"); continue
        B = (q.P.rank(pct=True) * 2.999).astype(int).values * 2 + (q.M1 > q.M1.median()).values; o = e[h].mean() - e[~h].mean(); k = [B == b for b in np.unique(B)]
        def one(m):
            x = h.copy()
            if m:
                for i in k: x[i] = g.permutation(x[i])
            else: x = g.permutation(x)
            return e[x].mean() - e[~x].mean()
        print("eccentricity, %s: light %d mean %.3f, heavy %d mean %.3f, difference %.3f, p = %.4f, matched in period and host mass %.4f | efficiency light %.2f heavy %.2f" % (n, (~h).sum(), e[~h].mean(), h.sum(), e[h].mean(), o, *((1 + sum(one(m) >= o for _ in range(N))) / (N + 1) for m in (0, 1)), E(q.P[~h], q.e[~h], q.m2[~h]).mean(), E(q.P[h], q.e[h], q.m2[h]).mean()))


if __name__ == "__main__":
    if sys.argv[1] in ("phot", "phot2", "phot3", "phot4"): {"phot": phot, "phot2": phot2, "phot3": phot3, "phot4": phot4}[sys.argv[1]](); sys.exit()
    for sg in (15, -99):      # 15: the rule of the 100 pc census. No cut: added after the first look, because the DR4 orbit already proves the signal and curvature averages out for P < 10 yr
        d = census(sg); print("\n== curvature cut", sg, "| fitted", len(d), "ok", d.ok.sum(), "measured", d.meas.sum(), "dark", d.dark.sum(), "| A_min > 1:", d[d.bh].source_id.tolist())
        b = [.45, .55, .7, .85, 1.2, 1.4, 1.6, 2.3, 5]; z = d[d.dark & d.P.between(5, 20)]; print("dark, P 5 to 20 yr:", {str(k): v for k, v in pd.cut(z.m2, b).value_counts(sort=False).items()}, "of these new", {str(k): v for k, v in pd.cut(z[~z.old].m2, b).value_counts(sort=False).items()}); ecc(d)
    pd.set_option("display.width", 250); print("accelerating stars without a DR4 orbit: dark", (d.dark & (d.acc == True)).sum()); q = d[(d.meas | (d.ok & (d.Amin > .6))) & (d.pd > .3) & (d.m2 > .95)].sort_values("m2", ascending=False).astype({"source_id": str}); print(q[["source_id", "G", "bp_rp", "M1", "plxo", "sg", "P", "yr", "e", "A", "Amin", "Ad", "m2", "m2lo", "jit", "red", "dGK", "dm1", "dm2", "fluxratio", "fluxratio_upper", "pd", "how", "acc"]].round(3).to_string())
