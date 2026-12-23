"""Try to break the coordinator's result: are the 'dark' companions of 0.95 to 1.2 Msun really luminous? Excess in five bands against matched hosts of ordinary white dwarfs, with cuts on quality, extinction, metallicity, evolution"""
import numpy as np, pandas as pd; from scipy.stats import mannwhitneyu
o = pd.read_parquet("data/dynamics/light/orb.parquet"); o = o[o.dark & o.P.between(4, 30) & o.bp_rp.notna()].copy(); o["MGo"] = o.G + 5 * np.log10(o.plxo) - 10; g = np.random.default_rng(1)
B = dict(J="j_m", H="h_m", K="k_m", W1="w1mpro", W2="w2mpro")
for k, c in B.items(): o["c" + k] = o.G - o[c]
q2 = o.tq.astype(str).str.fullmatch("AAA") & (o.cc_flg.astype(str) == "000") & (o.tsep < 1); qw = o.wq.astype(str).str.startswith("AA") & (o.cc_flags.astype(str).str.zfill(4) == "0000") & (o.w1sat.fillna(1) < .05) & (o.wsep < 1) & (o.w1mpro > 8)
def ex(x, r, c, f, k=8):
    out = np.full(len(x), np.nan); r = r[r[c].notna()]
    for i, s in enumerate(x.itertuples()):
        z = r[r.source_id != s.source_id]; d = np.sqrt(sum(((z[n] - getattr(s, n)) / w)**2 for n, w in f)); n = d.nsmallest(k)
        if len(n) == k and n.max() < 4: out[i] = getattr(s, c) - z.loc[n.index, c].median()
    return out
F0 = (("bp_rp", .05), ("MGo", .3)); FM = F0 + (("mh_gspphot", .12),); FA = F0 + (("azero_gspphot", .06),); FD = F0 + (("plxo", .7),); L = o.m2.between(.55, .7)
def line(nm, m, cols, f=F0):
    s = f"{nm:44s}"
    for c in cols:
        r = o[L & m & o[[a for a, _ in f]].notna().all(axis=1)]; x = o[o.m2.between(.95, 1.2) & m & o[[a for a, _ in f]].notna().all(axis=1)]; a, b = ex(x, r, "c" + c, f), ex(r, r, "c" + c, f); a, b = a[np.isfinite(a)], b[np.isfinite(b)]; s += f" | {c} {np.mean(a):+.3f} +- {np.std(a) / len(a)**.5:.3f} ({len(a)}; ord. {np.mean(b):+.3f}, p {mannwhitneyu(a, b).pvalue:.0e})"
    print(s, flush=True)
T = pd.Series(True, index=o.index); line("all, no quality cut", T, "K"); line("2MASS AAA, no confusion, < 1 arcsec", q2, "JHK"); line("AllWISE clean", qw, ["W1", "W2"]); line("  + metallicity matched", q2, "K", FM); line("  + metallicity matched", qw, ["W1"], FM); line("  + extinction matched", q2, "K", FA); line("  + distance matched", q2, "K", FD)
line("  A0 < 0.1", q2 & (o.azero_gspphot < .1), "K"); line("  |b| > 30", q2 & (o.b.abs() > 30), "K"); line("  M_G > 4.5 (not evolved)", q2 & (o.MGo > 4.5), "K"); line("  no other Gaia light: multi-peak < 2%" , q2 & (o.get("ipd_frac_multi_peak", pd.Series(0, index=o.index)).fillna(0) < 2), "K")
x = o[o.m2.between(.95, 1.2)]; r = o[L]; print("medians heavy / ordinary: [M/H] %.2f / %.2f, A0 %.2f / %.2f, distance %.0f / %.0f pc, M_G %.1f / %.1f" % (x.mh_gspphot.median(), r.mh_gspphot.median(), x.azero_gspphot.median(), r.azero_gspphot.median(), 1000 / x.plxo.median(), 1000 / r.plxo.median(), x.MGo.median(), r.MGo.median()))
