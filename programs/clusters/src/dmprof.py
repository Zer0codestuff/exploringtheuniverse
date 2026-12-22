"""Goal 2: proper motion dispersion profiles of globular clusters out to the Jacobi radius from DR4, with a field model from the ring outside.
dmprof.py cluster gmax k -> prints N, field share, rotation, sigma_R, sigma_T per annulus; -> data/clusters/dm/prof_<cluster>_<gmax>.csv
k = inflation of the catalogue errors (1.05 to 1.3 according to the DR4 astrometry paper)."""
import sys, numpy as np, pandas as pd
sys.path[:0] = ["programs/clusters/src"]; from scipy.optimize import minimize; from sklearn.mixture import GaussianMixture
T = pd.read_parquet("data/clusters/gcorb.parquet").set_index("name"); KM = 4.74047
def load(n, gmax=18.0, gmin=11., clean=True, pre=""):
    q = T.loc[n]; d = pd.read_parquet(f"data/clusters/dm/{pre}{n}.parquet"); d = d[d.phot_g_mean_mag.between(gmin, gmax) & d.bp_rp.notna() & d.pmra.notna()].copy(); a0, d0 = np.radians(q.ra), np.radians(q.dec); a, b = np.radians(d.ra.values), np.radians(d.dec.values)
    tr = lambda a, b: (np.stack([-np.sin(a), np.cos(a), 0 * a], -1), np.stack([-np.sin(b) * np.cos(a), -np.sin(b) * np.sin(a), np.cos(b)], -1), np.stack([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)], -1))
    e, no, r = tr(a0, d0); E, N, R = tr(a, b); V = KM * q.D * (q.pmra * e + q.pmdec * no) + q.rv * r; ex, ey = E @ V / KM / q.D, N @ V / KM / q.D
    x, y = R @ e, R @ no; z = R @ r; d["r"] = np.arctan2(np.hypot(x, y), z) * q.D * 1e3; ph = np.arctan2(x, y); d["ph"] = ph                       # pc; position angle
    u, v = (d.pmra - ex) * KM * q.D, (d.pmdec - ey) * KM * q.D; s, c = np.sin(ph), np.cos(ph); d["vr"], d["vt"] = u * s + v * c, u * c - v * s
    d["er"] = KM * q.D * np.sqrt((s * d.pmra_error) ** 2 + (c * d.pmdec_error) ** 2 + 2 * s * c * d.pmra_pmdec_corr * d.pmra_error * d.pmdec_error); d["et"] = KM * q.D * np.sqrt((c * d.pmra_error) ** 2 + (s * d.pmdec_error) ** 2 - 2 * s * c * d.pmra_pmdec_corr * d.pmra_error * d.pmdec_error)
    zp = (d.parallax - (1 / q.D - .03)) / np.hypot(d.parallax_error * 1.2, .02); d = d[zp.abs() < 3.5]
    if clean: d = d[~(d.ruwe > 1.3) & (d.ipd_frac_multi_peak <= 5) & ~(d.ipd_gof_harmonic_amplitude > .15) & (d.visibility_periods_used > 12)]
    # colour-magnitude filter from the inner stars
    i = d[(d.r < 2.5 * q.rhm) & (d.r > .3 * q.rhm) & (np.hypot(d.vr, d.vt) < 3.5 * np.hypot(q.sig0, d.er))]; gb = np.arange(gmin, gmax + .25, .25); md, wd = [], []
    for g in gb: z = i[(i.phot_g_mean_mag - g).abs() < .3].bp_rp; md.append(z.median() if len(z) > 8 else np.nan); wd.append(np.clip(1.4826 * (z - z.median()).abs().median(), .02, .12) if len(z) > 8 else np.nan)
    md, wd = pd.Series(md).interpolate(limit_direction="both").values, pd.Series(wd).interpolate(limit_direction="both").values; d = d[(d.bp_rp - np.interp(d.phot_g_mean_mag, gb, md)).abs() < 3 * np.interp(d.phot_g_mean_mag, gb, wd)]; return d, q
def fieldmodel(d, q, rmin):
    f = d[d.r > rmin]; far = f[np.hypot(f.vr, f.vt) > 3.0 * np.hypot(.35 * q.sig0, f.er)]; X = np.c_[far.pmra, far.pmdec]; m = GaussianMixture(min(4, max(1, len(X) // 150)), random_state=0).fit(X); return m, far
def lnfield(m, d, q): return m.score_samples(np.c_[d.pmra, d.pmdec]) - 2 * np.log(KM * q.D)                       # per (km/s)^2; the field is much wider than the errors
def fit(x, lf, k, fe=None):
    er2, et2 = (k * x.er.values) ** 2, (k * x.et.values) ** 2; vr, vt = x.vr.values, x.vt.values
    def nl(p):
        f, sr, st, mt, mr = np.clip(1 / (1 + np.exp(-p[0])), 1e-6, 1 - 1e-6), np.exp(p[1]), np.exp(p[2]), p[3], p[4]; a, b = er2 + sr ** 2, et2 + st ** 2
        lc = -np.log(2 * np.pi) - .5 * np.log(a * b) - .5 * (vr - mr) ** 2 / a - .5 * (vt - mt) ** 2 / b; return -np.logaddexp(np.log1p(-f) + lc, np.log(f) + lf).sum() + (0 if fe is None else .5 * ((f - fe[0]) / fe[1]) ** 2)
    b = min((minimize(nl, [p0, np.log(s0), np.log(s0), 0, 0], method="Nelder-Mead", options=dict(maxiter=3000, xatol=1e-3, fatol=1e-3)) for p0 in (-2, 1) for s0 in (2., 4.)), key=lambda r: r.fun); h = 1e-2; H = np.zeros((5, 5)); I = np.eye(5) * h
    for i in range(5):
        for j in range(5): H[i, j] = (nl(b.x + I[i] + I[j]) - nl(b.x + I[i] - I[j]) - nl(b.x - I[i] + I[j]) + nl(b.x - I[i] - I[j])) / (4 * h * h)
    s = np.sqrt(np.maximum(np.diag(np.linalg.pinv(H)), 0)); f, sr, st = 1 / (1 + np.exp(-b.x[0])), np.exp(b.x[1]), np.exp(b.x[2]); return dict(f=f, sr=sr, esr=sr * s[1], st=st, est=st * s[2], mt=b.x[3], emt=s[3], mr=b.x[4], emr=s[4])
def profile(n, gmax, k=1.15, bins=None, **kw):
    d, q = load(n, gmax, **kw); rj = q.rJnow; R = []; b = bins if bins is not None else np.r_[np.array([.5, 1, 1.5, 2, 3]) * q.rhm, np.array([.25, .32, .4, .5, .62, .8, 1.0, 1.3]) * rj]; b = np.unique(b); b = b[np.r_[True, np.diff(b) > .04 * rj]]
    sp = np.hypot(d.vr, d.vt); ring = d.r > 1.05 * rj; aring = np.pi * (d.r[ring].quantile(.995) ** 2 - (1.05 * rj) ** 2); dens = ((sp > 7) & (sp < 16) & ring).sum() / aring / (np.pi * (16 ** 2 - 7 ** 2))      # field per pc^2 and (km/s)^2, outside the cluster peak
    for lo, hi in zip(b[:-1], b[1:]):
        Vw = max(12., 5 * q.sig0 / np.sqrt(1 + lo / q.rhm)); x = d[d.r.between(lo, hi) & (sp < Vw)]
        if len(x) < 12: continue
        nfe = dens * np.pi * (hi ** 2 - lo ** 2) * np.pi * Vw ** 2; fe = min(nfe / len(x), .97); z = fit(x, np.full(len(x), -np.log(np.pi * Vw ** 2)), k, (fe, np.hypot(.3 * fe, 1. / len(x)))); R.append(dict(cluster=n, lo=lo, hi=hi, r=x.r.median(), x=x.r.median() / rj, n=len(x), nfe=nfe, ncl=len(x) * (1 - z["f"]), err=np.median(np.hypot(x.er, x.et)) / 1.414, **z))
    return pd.DataFrame(R)
if __name__ == "__main__":
    for n in sys.argv[1].split(","): p = profile(n, float(sys.argv[2]), float(sys.argv[3])); p.to_csv(f"data/clusters/dm/prof_{n}_{sys.argv[2]}.csv", index=False); print(p.round(2).to_string(index=False), flush=True)
