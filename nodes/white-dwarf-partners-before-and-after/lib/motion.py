"""Transverse velocities with the solar motion removed, against quiet single stars of the same colour, brightness and distance; and the ratio that a birth-rate model without mass gain expects, for speeds that grow as age^0.33 (textbook) to age^0.6 (needed by the single stars of the two host groups)."""
import numpy as np, parratio as Q; from scipy.spatial import cKDTree
SUN = np.array([11.1, 12.24, 7.25]); G = np.array([[-.0548755604, -.8734370902, -.4838350155], [.4941094279, -.4448296300, .7469822445], [-.8676661490, -.1980763734, .4559837762]]); sig = lambda v: 1.4826 * np.median(np.abs(v))
def vt(d): a, b = np.radians(d.ra.values), np.radians(d.dec.values); p = np.c_[-np.sin(a), np.cos(a), 0 * a]; q = np.c_[-np.sin(b) * np.cos(a), -np.sin(b) * np.sin(a), np.cos(b)]; k = 4.74047 / d.parallax.values; return np.c_[k * d.pmra.values + p @ G.T @ SUN, k * d.pmdec.values + q @ G.T @ SUN]
def ratio(c, h, g):
    ok = lambda d: d[np.isfinite(d.pmra) & np.isfinite(d.phot_bp_mean_mag - d.phot_rp_mean_mag)].reset_index(drop=True); X = lambda d: np.c_[(d.phot_bp_mean_mag - d.phot_rp_mean_mag) / .02, d.MG / .15, np.log(d.parallax) / .3]; h, c = ok(h), ok(c); v, vh = vt(c), vt(h)[cKDTree(X(h)).query(X(c), k=8)[1]]; s, m = sig(v.ravel()), sig(vh.ravel()); n = len(c); b = [sig(v[i].ravel()) / sig(vh[i].ravel()) for i in (g.integers(0, n, n) for _ in range(500))]; return n, s, m, s / m, np.std(b)
def expected(R, host, g, N=2_000_000):
    o = []
    for _, z in R.sort_values("w", ascending=False).head(8).iterrows():
        a, b = .5**(1 - z.slope), 8.**(1 - z.slope); m1 = (a + g.random(N) * (b - a))**(1 / (1 - z.slope)); t = g.random(N) * z["T"]; q = (.1**(z.qp + 1) + g.random(N) * (1 - .1**(z.qp + 1)))**(1 / (z.qp + 1)); m2 = q * m1; w = np.minimum(m1**z.fexp, 2.5); H = lambda m: (m > host[0]) & (m < host[1]); s = H(m1) & (t < .9 * Q.life(m1)); p = H(m2) & (t < .9 * Q.life(m2)) & (t > Q.life(m1)) & (m1 / m2 < z.Smax)
        for e in (.33, .6): mix = lambda x, w: sig(g.standard_normal(200000) * (g.choice(x, 200000, p=w / w.sum()) + .1)**e); o.append(mix(t[p], w[p]) / mix(t[s], np.ones(s.sum())))
    return np.median(o), min(o), max(o)
