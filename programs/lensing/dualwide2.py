"""Wide doubles of dualwide.py minus stars that stand still by chance: for every pair the share of field stars that would pass the same motion and parallax test with the errors of this pair."""
import numpy as np, pandas as pd; from scipy.stats import poisson; D = "data/lensing/qso/"; O = "data/lensing/dual/"
o = pd.read_csv(O + "wide.csv"); m = pd.read_parquet(D + "match.parquet").drop_duplicates("source_id").set_index("source_id"); f = pd.read_parquet(O + "field_stars.parquet"); f = f[f.pmra.notna() & (f.ps > .5)]
q = o[(o.Gt < 20) & (o.dG < 1.5) & o.sep.between(.2, 1.9)].copy(); rng = np.random.default_rng(0)
def leak(r):      # chance that a star in place of the source of larger motion passes; stars within 0.5 mag of either source
    L = []
    for i, G in ((r.id1, r.G1), (r.id2, r.G2)):
        s = m.loc[i]; x = f[(f.g - G).abs() < .5]; e = [s.pmra_error, s.pmdec_error, s.parallax_error]
        if not np.isfinite(e[0]): L.append(1.); continue
        n = lambda k: rng.normal(0, 1, len(x)) * np.sqrt(np.maximum(e[k] ** 2 - x.pmra_error.values ** 2, 0)); L.append(((np.abs(x.pmra + n(0)) < 3.5 * e[0]) & (np.abs(x.pmdec + n(1)) < 3.5 * e[1]) & (np.abs(x.parallax + n(2) + .02) < 3.5 * e[2])).mean())
    return L[1]      # the star is mostly the fainter one; both are nearly equal in the test
q["leak"] = [leak(r) for r in q.itertuples()]; q["noinfo"] = ~(q.h1 & q.h2); bins = [.2, .3, .5, .7, .9, 1.1, 1.3, 1.5, 1.9]; q["b"] = pd.cut(q.sep, bins); q.to_csv(O + "wide_sel.csv", index=False); T = []
for b, x in q.groupby("b", observed=False):
    mv, st = x[~x.still], x[x.still]; L = x.leak[~x.noinfo].mean(); star = len(mv) * L / (1 - L); w = np.log10(b.right / b.left); T.append(dict(bin=str(b), pairs=len(x), moving=len(mv), still=len(st), noinfo=int(st.noinfo.sum()), leak=round(L, 3), stars=round(star, 1), stars_err=round(np.sqrt(len(mv)) * L / (1 - L), 1), doubles=round(len(st) - star, 1), err=round(np.sqrt(len(st) + len(mv) * (L / (1 - L)) ** 2), 1), per_dex_1e4=round((len(st) - star) / w / 102193 * 1e4, 2)))
print(pd.DataFrame(T).to_string(index=False)); x = q[q.sep.between(.5, 1.5)]
