"""Wide-binary rate of cluster giants against halo field giants, same code, matched G and distance range, colour 0.8 to 2.0.
Rate per star per decade of period for companions of 0.1 to 0.8 Msun, P 0.4 to 30 yr; efficiency from injections into each star's own transits."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import wideana as W
from scipy.stats import beta
def load():
    d = W.load(); d = d[d.pmok & ~d.rvbad & (d.cluster != "2MASS-GC01")]
    f = pd.read_parquet("data/clusters/wide_field.parquet"); s = pd.read_parquet("data/clusters/field_sel.parquet").set_index("source_id"); f = f.join(s[["D", "phot_g_mean_mag", "bp_rp", "cluster", "vt", "radial_velocity", "parallax", "parallax_error"]], on="source_id")
    al = ((f.P - 1).abs() < .04) | ((f.P - .5).abs() < .015); f["det"] = ((f.T7 > W.T7) | ((f.To > W.TO) & ~al)) & (f.s2 < 2.5) & (f.A < 1.3)
    cut = lambda x: x[x.D.between(2.2, 9) & x.bp_rp.between(.8, 2)]; return cut(d), cut(f)
def rate(d, m=None, P=(0, 99), dex=3.0):
    """detections, stars, expected detections for 1 per star per dex, false alarms (flips)"""
    D = d[d.kind == "data"]; I = d[d.kind == "inj"]; n = I.groupby("source_id").size(); i = I[I.det & I.P.between(*P)]; e = (dex / i.source_id.map(n)).sum() * len(D) / max(D.source_id.isin(n.index).sum(), 1)
    fl = d[d.kind == "flip"]; k = (D.det & D.P.between(*P)).sum(); b = (fl.det & fl.P.between(*P)).sum() / max(len(fl), 1) * len(D); return k, len(D), e, b
def show(nm, r): k, n, e, b = r; print(f"{nm:34s} stars {n:6d} det {k:4d} false {b:5.2f} exp/unit {e:7.0f}  rate {100*(k-b)/e:5.2f} +- {100*np.sqrt(max(k,1))/e:4.2f} %/dex"); return (k - b) / e
def ratio(a, b):
    """field/cluster rate ratio with an exact 95 percent interval (conditional binomial, false alarms ignored)"""
    k1, k2, e1, e2 = a[0], b[0], a[2], b[2]; lo, hi = beta.ppf(.025, k1, k2 + 1), beta.ppf(.975, k1 + 1, k2); g = lambda p: p / (1 - p) * e2 / e1; return (k1 / e1) / (k2 / e2), g(lo), g(hi)
if __name__ == "__main__":
    c, f = load(); a, b = rate(f), rate(c); show("field halo giants", a); show("all clusters", b); print("ratio field/cluster %.2f (95%% %.2f to %.2f)" % ratio(a, b))
    for P in ((.3, 2.2), (2.2, 4.5), (4.5, 13)): x, y = rate(f, P=P), rate(c, P=P); show(f"field P {P}", x); show(f"cluster P {P}", y); print("   ratio %.2f (%.2f to %.2f)" % ratio(x, y))
    for lo, hi in ((0, 1), (1, 2), (2, 3), (3, 6)): y = rate(c[c.rrh.between(lo, hi)]); show(f"cluster r/rh {lo}-{hi}", y); print("   ratio %.2f (%.2f to %.2f)" % ratio(a, y))
    for lo, hi in ((2.2, 4.2), (4.2, 5.5), (5.5, 9)): x, y = rate(f[f.D.between(lo, hi)]), rate(c[c.D.between(lo, hi)]); show(f"field D {lo}-{hi}", x); show(f"cluster D {lo}-{hi}", y); print("   ratio %.2f (%.2f to %.2f)" % ratio(x, y))
    for lo, hi in ((11, 13.5), (13.5, 14.5), (14.5, 16.1)): x, y = rate(f[f.phot_g_mean_mag.between(lo, hi)]), rate(c[c.phot_g_mean_mag.between(lo, hi)]); show(f"field G {lo}-{hi}", x); show(f"cluster G {lo}-{hi}", y); print("   ratio %.2f (%.2f to %.2f)" % ratio(x, y))
