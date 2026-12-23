"""Round 8, goal 2: K-band excess of the candidates over the colour sequence of single members; prediction for a triple with the same A."""
import numpy as np, pandas as pd
R = "data/clusters/r8/"; m = pd.read_parquet(R + "wdmem.parquet"); t = pd.read_parquet(R + "wdtmass.parquet"); x = pd.read_parquet(R + "wdcand.parquet"); ok = t.ph_qual.str[2].isin(list("ABC")) & (t.k_msigcom < .08); t = t[ok].set_index("source_id"); m["k"] = t.k_m.reindex(m.source_id).values; m["ek"] = t.k_msigcom.reindex(m.source_id).values; m = m[m.k.notna() & m.col.notna()]; m["gk"] = m.Gm - m.k; m["orb"] = m.source_id.isin(x.source_id)
ag = np.digitize(m.logAge50, [7.6, 8, 8.5, 9]); m["ag"] = ag; m["r"] = np.nan; zp = pd.Series(0., m.ID.unique())
for a in range(5):
    w = m.ag == a; z = pd.Series(0., m[w].ID.unique())
    for it in range(6):
        d = m[w]; y = d.gk - z.reindex(d.ID).values; b = np.arange(-.2, 3.2, .05); s = ~d.orb; j = np.digitize(d.col, b); md = y[s].groupby(j[s]).median(); n = s.groupby(j).sum(); md = md[n.reindex(md.index) >= 15]; f = np.interp(d.col, b[md.index.values.clip(1) - 1] + .025, md.values); r = y - f; z = z + r[s & (r.abs() < .3)].groupby(d.ID).median().reindex(z.index).fillna(0) * (s.groupby(d.ID).sum().reindex(z.index) >= 5)
    m.loc[w, "r"] = (d.gk - z.reindex(d.ID).values - f).values
g = lambda v: "median %.3f, half width %.3f, share above 0.1: %.3f (n %d)" % (np.median(v), (np.quantile(v, .84) - np.quantile(v, .16)) / 2, np.mean(v > .1), len(v))
x["dK"] = m.set_index("source_id").r.reindex(x.source_id).values; x["ek"] = m.set_index("source_id").ek.reindex(x.source_id).values
A = lambda q, S: q / (1 + q)**(2 / 3) * (1 - S * (1 + q) / (q * (1 + S))); k = np.linspace(.05, .75, 400); Ak = A(2 * k, 2 * k**4.5); up = k <= k[Ak.argmax()]; kk = np.interp(x.A, Ak[up], k[up]); LK = 2 * kk**2.6; LG = 2 * kk**4.5; x["pred"] = 2.5 * np.log10((1 + LK) / (1 + LG)) - .03 * 0; x["k3"] = kk
good = x.semi_major_axis_error < .1 * x.semi_major_axis; As = .337
for a, l in enumerate(("< 40 Myr", "40-100", "100-300", "300-1000", "> 1000")):
    w = np.digitize(x.logAge50, [7.6, 8, 8.5, 9]) == a; c = w & good & (x.A - 2 * x.eA > As); v = x[c].dK.dropna(); print(l, "\n   single members:", g(m[(m.ag == a) & ~m.orb].r), "\n   orbits below the limit:", g(x[w & good & (x.A < As)].dK.dropna()), "\n   candidates:", g(v), "| predicted for triples: median %.3f" % x[c].pred.median())
x.to_parquet(R + "wdcand2.parquet"); print("candidates with K", x[good & (x.A - 2 * x.eA > As)].dK.notna().sum())
