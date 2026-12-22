"""Past encounters of 1I, 2I, 3I with DR4 stars in a Galactic potential, against parallel control tracks (same velocity, displaced 4 to 9 pc from the true one).
Reports per track the encounters with P(d < 1 pc) and the relative speed; per-star velocity reliability from rvrel.marg is applied through S/N and speed."""
import os, sys, time, numpy as np, pandas as pd
os.environ.setdefault("NUMBA_NUM_THREADS", "2"); sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
import galorb as O, iso_scan as I
D = "data/dynamics/iso/"; a = pd.read_parquet(D + "all.parquet"); a["plx"] = a.parallax - a.tentative_parallax_bias.astype(float).fillna(-.03); G = O.params(); SV = np.array([O.USUN[0], O.VC + O.USUN[1], O.USUN[2]]); g = np.random.default_rng(3); N = 200; TM = 15.


def enc(P, V, off, w):
    """closest approach of stars (P, V heliocentric Galactic) to a body that is at `off` now and moves with heliocentric velocity w"""
    p, v = P - off, V - w; tl = -(p * v).sum(1) / (v * v).sum(1) / O.KMS; T = -np.clip(np.abs(tl) * 1.25 + .05, .05, TM); T = np.where(tl > 0, -.05, T); n = np.maximum(120, np.abs(T) / .05); return O._many(np.ascontiguousarray(p), np.ascontiguousarray(v), SV + w, G, T, T / n)


R = []; t0 = time.time()
for nm, (v, ra, de) in I.AS.items():
    s = a[(a["m_" + nm] < 12) & (a["t_" + nm] < .05) & (a["t_" + nm] > -TM)].reset_index(drop=True); w = (O.AG @ I.V(v, ra, de)); e1 = np.cross(w, [0, 0, 1.]); e1 /= np.linalg.norm(e1); e2 = np.cross(w, e1); e2 /= np.linalg.norm(e2)
    off = [np.zeros(3)]; 
    while len(off) < 31:
        x = g.uniform(-9, 9, 2)
        if 4 < np.hypot(*x) < 9: off.append(x[0] * e1 + x[1] * e2)
    sd = s[["parallax_error", "pmra_error", "pmdec_error"]].values; C = np.zeros((len(s), 3, 3)); C[:, range(3), range(3)] = 1
    for (i, j), c in zip(((0, 1), (0, 2), (1, 2)), ("parallax_pmra_corr", "parallax_pmdec_corr", "pmra_pmdec_corr")): C[:, i, j] = C[:, j, i] = s[c].fillna(0)
    L = np.linalg.cholesky(C * sd[:, :, None] * sd[:, None, :] + 1e-12 * np.eye(3)); er = np.maximum(s.radial_velocity_error.fillna(5).values, .2)
    P0, V0 = O.state(s.ra.values, s.dec.values, s.plx.values, s.pmra.values, s.pmdec.values, s.radial_velocity.values)
    for k, o in enumerate(off):
        m0 = enc(P0, V0, o, w); sig = np.abs(m0[:, 0]) * np.hypot(4.74 / s.plx.values * np.hypot(sd[:, 1], sd[:, 2]), 0 * er) + 3 * np.abs(m0[:, 0]) * er * .02 + 1; j = np.where((m0[:, 1] < 4) & (m0[:, 0] > -TM + .1) & (m0[:, 0] < -.001))[0]
        for i in j:
            z = L[i] @ g.standard_normal((3, N)); p, vv = O.state(s.ra[i], s.dec[i], np.maximum(s.plx[i] + z[0], .1), s.pmra[i] + z[1], s.pmdec[i] + z[2], s.radial_velocity[i] + er[i] * g.standard_normal(N)); m = enc(p, vv, o, w); q = np.percentile(m[:, 1], [5, 50, 95])
            if q[0] < 1: R.append((nm, k, s.source_id[i], *q, *np.percentile(m[:, 0], [5, 50, 95]), np.median(m[:, 2]), (m[:, 1] < 1).mean(), (m[:, 1] < .5).mean(), s.radial_velocity[i], er[i], s.rv_expected_sig_to_noise[i], s.phot_g_mean_mag[i], s.ruwe[i], s.parallax[i]))
    print(nm, len(s), "%.0fs" % (time.time() - t0), flush=True)
r = pd.DataFrame(R, columns="obj track source_id d05 d50 d95 t05 t50 t95 vrel p1 p05 rv erv sn G ruwe plx".split()); r.to_parquet(D + "enc.parquet")
r["ok"] = (r.sn > 5) & (r.erv < 10)
for nm in I.AS:
    x = r[(r.obj == nm) & r.ok]; f = lambda y: (y.p1.sum(), (y.p1 * (y.vrel < 15)).sum(), (y.p1 * (y.vrel < 8)).sum(), y[y.p1 > .2].vrel.min() if (y.p1 > .2).any() else np.nan); T = f(x[x.track == 0]); Q = np.array([f(x[x.track == k]) for k in range(1, 31)])
    print(nm, "expected passes < 1 pc: all %.1f, v<15 %.2f, v<8 %.2f, slowest %.1f | controls mean" % T, np.nanmean(Q, 0).round(2), "sd", np.nanstd(Q, 0).round(2), "frac of controls >=:", [(Q[:, i] >= T[i]).mean().round(2) for i in range(3)], "slower:", np.nanmean(Q[:, 3] <= T[3]).round(2)); print(x[(x.track == 0) & (x.p1 > .1)].sort_values("vrel").head(8)[["source_id", "G", "d05", "d50", "d95", "t50", "vrel", "p1", "p05", "rv", "erv", "ruwe"]].round(2).to_string())
