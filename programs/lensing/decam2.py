"""Blind version of decam.py. Cuts (field radius, magnitude range, isolation, Gaia constancy) are chosen by the smallest event-minus-baseline scatter of comparison stars with the target hidden; `open` then prints the target once for the chosen cuts and for the whole grid."""
import sys, itertools; sys.path[:0] = ["programs/lensing", "."]
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
import decam as D
from gdr4 import tap
G = tap.tap(f"SELECT source_id,ra,dec,phot_g_mean_mag AS gm,phot_g_mean_flux_over_error AS fe,phot_g_n_obs AS nobs,phot_bp_mean_mag-phot_rp_mean_mag AS col,ruwe FROM gaiadr4.gaia_source WHERE ra BETWEEN 184.38 AND 184.74 AND dec BETWEEN -62.46 AND -62.30 AND phot_g_mean_mag<19.5")
G = G.rename(columns=dict(gm="g", nobs="n", col="c")); G["X"], G["Y"] = (G.ra - D.R0) * D.C * 3600, (G.dec - D.D0) * 3600; kt = cKDTree(G[["X", "Y"]].values)
G["rms"] = 1.0857 / G.fe * np.sqrt(G.n)
def tables():
    n = pd.read_csv("data/lensing/decam/nsc.csv"); n = n[n.exposure.str.startswith("c4d") & (n["filter"] == "r") & ((n.mjd - 57461.290).abs() > .001)].assign(ex=lambda q: q.exposure, X=lambda q: (q.ra - D.R0) * D.C * 3600, Y=lambda q: (q.dec - D.D0) * 3600)
    d = pd.read_csv("data/lensing/decam/decaps1.csv"); d = d[(d.flux > 0) & (d.filterid == "r")].assign(ex=lambda q: q.mjd_obs.round(4).astype(str), mjd=lambda q: q.mjd_obs, X=lambda q: (q.ra - D.R0) * D.C * 3600, Y=lambda q: (q.dec - D.D0) * 3600, im=lambda q: -2.5 * np.log10(q.flux / q.exptime))
    for q in (n, d): k = kt.query(q[["X", "Y"]].values); q["star"] = np.where(k[0] < .6, G.source_id.values[k[1]], -1)
    return dict(aper8=(n[n.star > 0], "mag_aper8", .87), aper4=(n[n.star > 0], "mag_aper4", .95), psf=(d[d.star > 0], "im", 1.))
TG = D.TG = 6054502667204629760
def iso(sep, dg):
    g, xy = G.g.values, G[["X", "Y"]].values; pr = kt.query_ball_point(xy, sep); return set(G.source_id.values[[all(j == i or g[j] > g[i] + dg for j in p) for i, p in enumerate(pr)]])
def run(q, mag, dil, rad, dm, keep, dc):
    c0 = G.set_index("source_id").c; keep = keep & set(c0.index[(c0 - c0[TG]).abs() < dc]); q = q[q.star.isin(keep | {TG})]; t, r, tg, k, sg = D.ens(q, mag, dm, rad); yr = (t - 57936.375) / 365.25; L = D.lens(yr) * dil; b = L > 3
    v = -np.nanmean(r[:, b], 1) + np.nanmean(r[:, ~b], 1); full = np.isfinite(r[:, b]).sum(1) >= 2; s = v[k & full]; s = s[np.isfinite(s)]; return v[tg], np.median(s), (np.quantile(s, .84) - np.quantile(s, .16)) / 2, s, L[b].mean() - L[~b].mean()
if __name__ == "__main__":
    op = len(sys.argv) > 1; const = set(G.source_id[(G.rms < .02) & (G.ruwe < 1.4)]); T = tables(); print("target G rms %.4f, stars %d" % (G.rms[G.source_id == TG].iloc[0], len(G))); best = {}; out = []
    for nm, (q, mag, dil) in T.items():
        for rad, dm, (sep, dg), dc in itertools.product((180, 260, 360), (.8, 1.3), ((0.1, 0), (3, 3), (5, 2)), (.35, 1.)):
            try: a, m, s, S, f = run(q, mag, dil, rad, dm, iso(sep, dg) & const, dc)
            except Exception: continue
            if len(S) >= 20: out.append((nm, rad, dm, sep, dc, len(S), round(s, 2), round(m, 2), round(a, 2), round(f, 1), round(float((np.abs(S - m) >= abs(a - m)).mean()), 3), round(float(S.std()), 2)))
    o = pd.DataFrame(out, columns="phot rad dm iso dcol n sig med target forecast ptwo std".split()); h = o if op else o.drop(columns=["target", "ptwo"]); print(h.sort_values("sig").groupby("phot").head(5).to_string(index=False))
    if op: print(o.groupby("phot")[["target", "sig", "ptwo"]].describe().T.to_string())
