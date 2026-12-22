"""Goal C check: are nitrogen-rich giants with normal cerium larger or more evolved than their controls? Ratio after matching log g as well."""
import numpy as np, pandas as pd; from scipy.stats import ks_2samp, poisson, gamma
S = pd.read_csv("nodes/nitrogen-rich-giants-two-origins/stars.csv.gz"); sel = pd.read_parquet("data/clusters/dr19/sel.parquet").drop_duplicates("gaia_dr3_source_id").set_index("gaia_dr3_source_id")
m = pd.concat([pd.read_parquet("data/clusters/c1.parquet")[["source_id", "dr3"]], pd.read_parquet("data/clusters/dr19/stars.parquet")[["source_id", "dr3"]]]).drop_duplicates("source_id").set_index("source_id").dr3
S["dr3"] = S.source_id.map(m); S["logg"] = S.dr3.map(sel.logg); S["teff"] = S.dr3.map(sel.teff); S["MG"] = S.G - 5 * np.log10(S.dist_kpc * 100); S["R"] = np.sqrt(.85 * 10 ** (4.438 - S.logg)); print("missing logg", S.logg.isna().sum())
lo = S[S.ce_fe <= .3]
for t, s in lo.groupby("sample"):
    r, c = s[s.n_rich == 1], s[s.n_rich == 0]
    for q in ("logg", "teff", "MG", "R", "feh"): print(t, f"{q:5s} rich {r[q].median():.2f} ({r[q].quantile(.1):.2f}, {r[q].quantile(.9):.2f}) controls {c[q].median():.2f} ({c[q].quantile(.1):.2f}, {c[q].quantile(.9):.2f}) KS p {ks_2samp(r[q].dropna(), c[q].dropna()).pvalue:.3f}")
    print("   pairs with P < 1 yr:", (r.period_yr < 1).sum(), (c.period_yr < 1).sum(), "of", r.det.sum(), c.det.sum())
B = [-1, 1, 1.5, 2, 2.5, 5]
print("controls: pairs per 100 stars and dex by log g"); c = S[(S.n_rich == 0) & (S.ce_fe <= .3)]; g = c.groupby(pd.cut(c.logg, B)); print((100 * (g.det.sum() - g.false.sum()) / g.exposure.sum()).round(1).to_dict(), g.det.sum().tolist())
def exp(s, mt, k=30):
    """expected pairs from the k nearest controls of each rich star in the scaled quantities mt"""
    r, c = s[s.n_rich == 1], s[(s.n_rich == 0) & (s.ce_fe <= .3)].dropna(subset=mt); sc = c[mt].std().values; E = 0
    for x in r.itertuples(): d = (((c[mt].values - np.array([getattr(x, q) for q in mt])) / sc) ** 2).sum(1); n = c.iloc[np.argsort(d)[:k]]; E += x.exposure * (n.det.sum() - n.false.sum()) / n.exposure.sum()
    return E
for nm, f in (("Ce <= 0.3", lambda s: s.ce_fe <= .3), ("Ce > 0.3", lambda s: s.ce_fe > .3)):
    for mt in (["G", "dist_kpc", "feh"], ["logg"], ["G", "dist_kpc", "feh", "logg"], ["logg", "teff", "feh"]):
        for k in (100, 300):
            o = {}
            for t, s in S.groupby("sample"): s = s[(s.n_rich == 0) | f(s)].dropna(subset=mt); o[t] = (int(s[s.n_rich == 1].det.sum()), exp(s, mt, k))
            K, E = o["new"]; K2 = K + o["first"][0]; E2 = E + o["first"][1]; print(f"{nm} {'+'.join(mt):24s} k={k}: new {K} of {E:.1f} ratio {K/E:.2f} P {poisson.cdf(K,E):.3f} | both {K2} of {E2:.1f} ratio {K2/E2:.2f} P {poisson.cdf(K2,E2):.4f}")
print("giants with log g < 1 (R > 48 Rsun): rich %.2f, controls %.2f" % ((lo[lo.n_rich == 1].logg < 1).mean(), (lo[lo.n_rich == 0].logg < 1).mean()))
S.to_parquet("data/clusters/dr19/nodestars.parquet")
