"""Goal K, after the opening: true mass distribution of the white dwarfs beside red dwarfs (0.30 to 0.48) by unfolding the measured one with the simulated response (light, hidden third stars, errors, blue cut)."""
import cut_md as C, joblib; from cut_md import *; import sys
g = np.random.default_rng(5); q = pd.read_parquet(D + "md_quiet.parquet"); q["azero_gspphot"] = 0.; p = joblib.load(D + "blue.joblib"); m, e = F.clean(q); rq = blue(p, m, q.parallax.values); mq = mann(m[:, 5] + 5 * np.log10(q.parallax.values) - 10); iq = np.flatnonzero((mq > .3) & (mq < .48) & np.isfinite(rq)); d = pd.read_parquet(D + "open.parquet"); h = d[(d.m1 < .48) & (d.blue > -.1)]; ho = d[d.m1 < .48]
te = np.arange(.20, 1.001, .02); oe = np.arange(.30, .921, .02); tc = (te[1:] + te[:-1]) / 2
def response(third=.05, slow=1.5, off=0., sm=.03, n=20000):
    R = np.zeros((len(oe) - 1, len(tc)))
    for j, t in enumerate(tc):
        z = ho.sample(n, replace=True, random_state=j); ms = g.uniform(te[j], te[j + 1], n); M = z.m1.values * np.exp(off + sm * g.normal(size=n)); age = g.random(n) * 9e9 / (slow if t < .47 else 1.); W = COOL3(np.c_[np.clip(ms, .3, 1.2), np.log10(np.clip(age, 3e6, None))]); a5 = 5 * np.log10(z.parallax.values) - 10; f = 10**(-.4 * (W - np.c_[z.phot_g_mean_mag, z.phot_bp_mean_mag, z.phot_rp_mean_mag] - a5[:, None])); l = f[:, 0]; w = g.random(n) < third; b = M * g.uniform(.3, 1, n); Mt = np.where(w, M * .93 + b * .8, M)
        a = np.abs(ms / (ms + Mt) - l / (1 + l)) * (ms + Mt)**(1 / 3) * z.Py.values**(2 / 3) * z.parallax.values + z.sa.values * g.normal(size=n); m2 = comp((a / z.parallax.values)**3 / z.Py.values**2, z.m1.values, 40); ok = (rq[g.choice(iq, n)] - 2.5 * np.log10((1 + f[:, 1]) / (1 + f[:, 2])) > -.1) & (m2 > wlow(z.m1.values)); R[:, j] = np.histogram(m2[ok], oe)[0] / n
    return R
def unfold(y, R, it=60):
    x = np.full(R.shape[1], y.sum() / R.shape[1]); ef = R.sum(0)
    for _ in range(it): x = x * (R.T @ (y / np.maximum(R @ x, 1e-9))) / np.maximum(ef, 1e-9); s = np.r_[x[0], x, x[-1]]; x = .9 * x + .1 * (s[:-2] + s[2:]) / 2 if _ < it - 5 else x
    return x
def summ(x): c = x[(tc > .30) & (tc < .47)].sum(); g_ = x[(tc > .47) & (tc < .52)].sum(); n = x[(tc > .52) & (tc < .75)].sum(); lo = x[(tc > .30) & (tc < .42)].sum(); return np.array([c / (c + n), lo / (lo + n), g_ / (g_ + n)])
for nm, kw in (("base", {}), ("third stars 0", dict(third=0.)), ("third stars 15%", dict(third=.15)), ("host masses 5% higher", dict(off=.05)), ("host masses 5% lower", dict(off=-.05)), ("host scatter 6%", dict(sm=.06))):
    R = response(**kw); res = []
    for lab, k in (("all", h.Py > 0), ("P < 2 yr", h.Py < 2)):
        y = np.histogram(h.m2[k & (h.m2 > h.wl)], oe)[0].astype(float); x = unfold(y, R); b = np.array([summ(unfold(g.poisson(y).astype(float), R)) for _ in range(200)]); print(f"{nm:22s} {lab:9s} true share 0.30-0.47: {summ(x)[0]:.3f} ({np.percentile(b[:,0],2.5):.3f} to {np.percentile(b[:,0],97.5):.3f}) | 0.30-0.42: {summ(x)[1]:.3f} (to {np.percentile(b[:,1],97.5):.3f}) | 0.47-0.52: {summ(x)[2]:.3f} | peak {tc[x.argmax()]:.2f}", flush=True)
