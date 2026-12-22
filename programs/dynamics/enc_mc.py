"""Monte Carlo perihelia for the pulled candidates. Full parallax/proper-motion covariance, RV errors, DR4 parallax bias.
Usage: enc_mc.py [NMC]. Writes data/dynamics/enc_mc.parquet (median, 5, 95 percentiles of distance, time, speed)."""
import glob, os, sys, time, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import galorb
D = "data/dynamics/"; n = int(sys.argv[1]) if len(sys.argv) > 1 else 300
f = sorted(glob.glob(D + "enc_12_*.parquet") + glob.glob(D + "enc_36_*.parquet") + glob.glob(D + "enc_144_*.parquet"))
s = pd.concat([pd.read_parquet(x) for x in f], ignore_index=True).drop_duplicates("source_id").reset_index(drop=True); print(len(f), "files", len(s), "stars", flush=True)
s["plx"] = s.parallax - s.tentative_parallax_bias.fillna(-0.03); s = s[s.plx > 0].reset_index(drop=True); s["rv_err"] = s.radial_velocity_error.fillna(5)
rng = np.random.default_rng(7); t0 = time.time()


def mc(s, n):
    out = []
    for a in range(0, len(s), 2000):
        g = s.iloc[a:a + 2000]; m = len(g); sd = g[["parallax_error", "pmra_error", "pmdec_error"]].values; C = np.zeros((m, 3, 3)); C[:, range(3), range(3)] = 1
        for (i, j), c in zip(((0, 1), (0, 2), (1, 2)), ("parallax_pmra_corr", "parallax_pmdec_corr", "pmra_pmdec_corr")): C[:, i, j] = C[:, j, i] = g[c].fillna(0)
        C = C * sd[:, :, None] * sd[:, None, :] + 1e-12 * np.eye(3); z = np.einsum("nij,nkj->nki", np.linalg.cholesky(C), rng.standard_normal((m, n, 3)))
        p = g.plx.values[:, None] + z[..., 0]; bad = p <= 0.05; p = np.where(bad, np.nan_to_num(g.plx.values)[:, None], p); r = g.radial_velocity.values[:, None] + rng.standard_normal((m, n)) * g.rv_err.values[:, None]
        o = galorb.perihelion(np.repeat(g.ra.values, n), np.repeat(g.dec.values, n), p.ravel(), (g.pmra.values[:, None] + z[..., 1]).ravel(), (g.pmdec.values[:, None] + z[..., 2]).ravel(), r.ravel(), nstep=100, tcap=20.0, dtmax=0.1)
        q = [np.percentile(x.reshape(m, n), [50, 5, 95], axis=1).T for x in o]; pc = [np.mean(o[1].reshape(m, n) < c, axis=1) for c in (0.05, 0.1, 0.5, 1.0)]
        out.append(np.column_stack([q[1], q[0], q[2][:, 0], *pc]))
    return np.vstack(out)


c = ["d50", "d05", "d95", "t50", "t05", "t95", "v50", "p005", "p01", "p05", "p1"]; r = mc(s, max(n // 20, 30)); s[c] = r
k = np.where((s.d05 < 1.5) & (s.t50.abs() < 25))[0]; print("refining", len(k), "%.0fs" % (time.time() - t0), flush=True); s.loc[k, c] = mc(s.loc[k], n)
s.to_parquet(D + "enc_mc.parquet"); print("done %.0fs" % (time.time() - t0)); q = s[(s.d50 < 1)]
print("median d<1 pc:", len(q), " bright grvs<=14:", (q.grvs_mag <= 14).sum(), " d<0.1:", (q.d50 < .1).sum())
print(s.sort_values("d50").head(45)[["source_id", "phot_g_mean_mag", "grvs_mag", "plx", "pm", "radial_velocity", "rv_err", "rv_nb_transits", "ruwe", "astrometry_origin", "d50", "d05", "d95", "t50", "p01"]].to_string() if "pm" in s else s.assign(pm=np.hypot(s.pmra, s.pmdec)).sort_values("d50").head(45)[["source_id", "phot_g_mean_mag", "grvs_mag", "plx", "pm", "radial_velocity", "rv_err", "rv_nb_transits", "ruwe", "d50", "d05", "d95", "t50", "p01"]].round(3).to_string())
