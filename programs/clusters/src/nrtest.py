import sys, numpy as np, pandas as pd
sys.path[:0] = [".", "programs/clusters/src"]; import c1rate as R; from scipy.stats import mannwhitneyu, fisher_exact
m = pd.read_parquet("data/clusters/nr/ab_c1.parquet"); d = R.d; q = d[d.kind == "data"].set_index("source_id"); m["det"] = m.source_id.map(q.det); m["P"] = m.source_id.map(q.P); m["A"] = m.source_id.map(q.A); m = m[m.det.notna()]; m["ce"] = m["[Ce/Fe]"].where((m["f_[Ce/Fe]"].fillna(1) == 0) | True).where(m["e_[Ce/Fe]"] < .25)
for g, z in (("rich", m[m.rich]), ("normal", m[m.norm & ~m.rich])):
    for c in ("ce", "[C/Fe]", "[N/Fe]", "[O/Fe]", "[Na/Fe]", "[Al/Fe]", "[Mg/Fe]", "logg", "Teff"):
        a, b = z[z.det.astype(bool)][c].dropna(), z[~z.det.astype(bool)][c].dropna(); print(f"{g:7s} {c:8s} binaries {a.median():7.2f} ({len(a)})  others {b.median():7.2f} ({len(b)})  p {mannwhitneyu(a,b)[1]:.3f}")
r = m[m.rich]; 
for t in (.3, .4, .5): k = r[r.ce.notna()]; h = k.ce > t; print("Ce >", t, "binaries among Ce rich %d of %d, others %d of %d" % (k[h].det.sum(), h.sum(), k[~h].det.sum(), (~h).sum()), "Fisher p %.4f" % fisher_exact([[k[h].det.sum(), h.sum() - k[h].det.sum()], [k[~h].det.sum(), (~h).sum() - k[~h].det.sum()]])[1])
k = m[m.norm & ~m.rich & m.ce.notna()]; h = k.ce > .4; print("normal stars Ce > 0.4: %d of %d, rest %d of %d" % (k[h].det.sum(), h.sum(), k[~h].det.sum(), (~h).sum()))
z = r[r.det.astype(bool)].copy(); print(z[["source_id", "phot_g_mean_mag", "logg", "feh", "vphi", "[N/Fe]", "[C/Fe]", "[O/Fe]", "[Na/Fe]", "[Al/Fe]", "ce", "e_[Ce/Fe]", "P", "A"]].sort_values("ce").round(2).to_string())
print("--- rates, efficiency corrected"); d = d.copy(); ce = m.set_index("source_id").ce; d["ce"] = d.source_id.map(ce); ri = d[d.rich.astype(bool)]; no = d[d.norm.astype(bool) & ~d.rich.astype(bool)]
for n, z in (("N-rich, Ce > 0.3", ri[ri.ce > .3]), ("N-rich, Ce < 0.3", ri[ri.ce < .3]), ("N-rich, Ce unknown", ri[ri.ce.isna()]), ("normal, Ce > 0.3", no[no.ce > .3]), ("normal, Ce < 0.3", no[no.ce < .3])): r = R.line(n, z); print("     95%% %.1f [%.1f] %.1f" % tuple(R.limits(r)))
from scipy.stats import poisson; r = R.C.rate(ri[ri.ce < .3]); print("Ce-normal N-rich: found %d, expected cluster rate %.1f (P>= %.4f), second generation %.1f (P>= %.5f), normal field %.1f (P<= %.3f)" % (r[0], .0133 * r[2], poisson.sf(r[0] - 1, .0133 * r[2]), .0055 * r[2], poisson.sf(r[0] - 1, .0055 * r[2]), .0798 * r[2], poisson.cdf(r[0], .0798 * r[2])))
for al in (.1,): z = ri[(ri.ce < .3) & (ri.Al > al)]; R.line("  and [Al/Fe] > 0.1", z); R.line("  and halo orbit", ri[(ri.ce < .3) & (ri.vphi < 100)]); R.line("  and halo orbit, Al > 0.1", ri[(ri.ce < .3) & (ri.vphi < 100) & (ri.Al > al)])
