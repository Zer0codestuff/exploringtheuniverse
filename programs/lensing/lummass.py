"""Lens mass from the epochs of a resolved background source: w = 5p + M * T, T = deflection per solar mass along the scan.
Geometry (source minus lens, mas) from the two DR4 five-parameter solutions; major image only, large-u form checked against the exact one."""
import sys, os, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/lensing"]; os.chdir(R)
from gdr4 import epochs, fit
def geom(t, L, S):
    pE, pN = fit.parallax_factors(t, S.ra, S.dec); d = np.cos(np.radians(S.dec)); dE = ((S.ra - L.ra) * d * 3.6e6 + (S.pmra - L.pmra) * t + (S.parallax - L.parallax) * pE); dN = (S.dec - L.dec) * 3.6e6 + (S.pmdec - L.pmdec) * t + (S.parallax - L.parallax) * pN
    return dE, dN
def template(b, L, S, M0):
    E, N = geom(b.t.values, L, S); r = np.hypot(E, N); t2 = 8.144 * M0 * (L.parallax - max(S.parallax, 0)); D = (np.sqrt(r ** 2 + 4 * t2) - r) / 2 / M0
    return (np.sin(b.th.values) * E + np.cos(b.th.values) * N) / r * D, r, np.sin(b.th.values) * E + np.cos(b.th.values) * N, np.cos(b.th.values) * E - np.sin(b.th.values) * N
def massfit(b, L, S, M0, clip=4.5, floor=.05, verbose=False):
    T, r, al, ac = template(b, L, S, M0); X = np.column_stack([fit.design(b, 1), T]); y = b.w.values; e = np.hypot(b.s.values, floor); k = np.ones(len(b), bool)
    for _ in range(10):
        j = fit.jitter_of(X[k], y[k], e[k]); p, C, rr, c = fit.wlsq(X[k], y[k], np.hypot(e[k], j)); z = np.abs(y - X @ p) / np.hypot(e, j) < clip
        if (z == k).all(): break
        k = z
    p5, C5, r5, c5 = fit.wlsq(X[k][:, :5], y[k], np.hypot(e[k], j)); return dict(M=p[5], eM=np.sqrt(C[5, 5]), n=k.sum(), nclip=(~k).sum(), jit=j, dchi2=c5 - c, chi2=c, rmin=r.min(), tmin=b.t.values[np.argmin(r)] + 2017.5, smax=np.abs(T * M0).max(), res=y - X @ p, k=k, r=r, al=al, ac=ac, T=T)
if __name__ == "__main__":
    import predicted; t = predicted.table(); d = pd.read_parquet("data/lensing/pred_gs.parquet").set_index("source_id")
    for x in t.itertuples():
        if x.lens not in d.index or x.source not in d.index: continue
        L, S = d.loc[x.lens], d.loc[x.source]
        if not np.isfinite(L.parallax) or abs(L.parallax - S.parallax) < 3 or not os.path.exists(f"data/cache/epoch/EPOCH_ASTROMETRY/{x.source}.parquet"): continue
        b = epochs.load(x.source)
        if len(b) < 15: print(x.n, x.name, "few", len(b)); continue
        o = massfit(b, L, S, x.m); print(f"{x.n:3d} {x.name:18s} Gl {L.phot_g_mean_mag:5.1f} Gs {S.phot_g_mean_mag:5.1f} tca {x.tca:.2f}/{o['tmin']:.2f} rmin {o['rmin']:6.0f} mas shift {o['smax']:.2f}  M {o['M']:7.3f} +- {o['eM']:.3f} (in {x.m})  n {o['n']}-{o['nclip']} jit {o['jit']:.2f} dchi2 {o['dchi2']:.1f}")
