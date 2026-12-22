"""Part C: wide-binary rates of nitrogen-rich and nitrogen-normal APOGEE field giants (c1.parquet, wide_c1.parquet)"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import compare as C, wideana as W
from scipy.stats import poisson, fisher_exact
s = pd.read_parquet("data/clusters/c1.parquet").drop_duplicates("source_id").set_index("source_id"); d = pd.read_parquet("data/clusters/wide_c1.parquet"); d = d[d.kind != "err"].join(s[["D", "phot_g_mean_mag", "bp_rp", "rich", "norm", "N", "C", "Al", "Mg", "feh", "vphi", "E", "Lz", "vt", "ruwe"]], on="source_id")
al = ((d.P - 1).abs() < .04) | ((d.P - .5).abs() < .015); d["det"] = ((d.T7 > W.T7) | ((d.To > W.TO) & ~al)) & (d.s2 < 2.5) & (d.A < 1.3)
def line(n, x):
    r = C.rate(x); C.show(n, r); return r
def limits(r):
    k, n, e, b = r; g = np.linspace(0, .4, 4001); L = poisson.pmf(k, g * e + b); c = np.cumsum(L) / L.sum(); return [100 * g[np.searchsorted(c, q)] for q in (.025, .5, .975)]
no = d[d.norm.astype(bool)]; ri = d[d.rich.astype(bool)]; kk = lambda x: np.digitize(x.phot_g_mean_mag, [11.5, 12.5, 13.5, 14.5]) * 100 + np.digitize(x.D, [2, 3, 4, 5.5]) * 10 + np.digitize(x.feh, [-1.3, -1.0])
if __name__ == "__main__":
    a = line("N-normal controls", no); b = line("N-rich", ri); print("  ratio normal/rich %.2f (%.2f to %.2f)" % C.ratio(a, b)); print("  N-rich rate 95%% interval %.1f [%.1f] %.1f" % tuple(limits(b)))
    cl, _ = C.load(); c = C.rate(cl); rc = (c[0] - c[3]) / c[2]
    for nm, r2 in (("all cluster giants", rc), ("second generation", .0055)): print(f"  expected N-rich if like {nm}: {r2*b[2]+b[3]:.1f}, found {b[0]}, P(>= found) {poisson.sf(b[0]-1, r2*b[2]+b[3]):.1e}")
    rn = (a[0] - a[3]) / a[2]; print(f"  expected if like controls {rn*b[2]+b[3]:.1f}, P(<= found) {poisson.cdf(b[0], rn*b[2]+b[3]):.3f}")
    for nm, m, m2 in (("[Al/Fe] > 0.1", ri.Al > .1, ri.Al <= .1), ("[Al/Fe] > 0.5", ri.Al > .5, ri.Al <= .5)): x = line("N-rich " + nm, ri[m]); y = line("N-rich rest", ri[m2]); print("   95%% high-Al %.1f [%.1f] %.1f, rest %.1f [%.1f] %.1f" % (*limits(x), *limits(y)))
    for nm, m in (("vphi < 100", lambda x: x.vphi < 100), ("vphi > 100", lambda x: x.vphi > 100), ("[Fe/H] < -1", lambda x: x.feh < -1), ("[Fe/H] > -1", lambda x: x.feh > -1), ("P<4.5", None)):
        for q, z in (("normal", no), ("rich", ri)): (line(f"{q} {nm}", z[m(z)]) if m else C.show(f"{q} P < 4.5", C.rate(z, P=(.3, 4.5))))
    q = ri[(ri.kind == "data") & ri.det]; print(q[["source_id", "phot_g_mean_mag", "D", "feh", "N", "C", "Al", "vphi", "P", "A", "T7", "To"]].round(2).to_string())
