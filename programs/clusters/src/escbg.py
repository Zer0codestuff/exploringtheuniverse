"""Round 8 forecast: background of the best clusters from FAKE clusters only (2 to 5 deg away, same distance and motion). The real position is never evaluated. 10 Myr, speed > 100 km/s, distance allowed by the parallax, tidal radius; with and without the colour of an old giant or subgiant branch of the right metallicity (0.1 mag)."""
import glob, sys, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); import ejorb as O
g = pd.read_parquet("data/clusters/r8/escfore.parquet").set_index("name"); N = ["NGC_7099", "NGC_6293", "NGC_6341", "NGC_6541", "NGC_6256", "NGC_6397"]; A = {n: [] for n in N}
for f in sorted(glob.glob("data/clusters/r7/rv/*.parquet")):
    d = pd.read_parquet(f); d = d[(d.phot_g_mean_mag < 15.5) & (d.radial_velocity_error < 6) & (d.ruwe < 1.4) & d.parallax.notna()]
    for n in N:
        q = g.loc[n]; c = np.sin(np.radians(d.dec)) * np.sin(np.radians(q.dec)) + np.cos(np.radians(d.dec)) * np.cos(np.radians(q.dec)) * np.cos(np.radians(d.ra - q.ra)); k = (c > np.cos(np.radians(12))).values
        if k.any(): A[n].append(d[k])
for n in N:
    d = pd.concat(A[n]); q = g.loc[n]; d["plx"] = d.parallax - d.tentative_parallax_bias.fillna(-.045); m = pd.read_parquet(f"data/clusters/members/{n}.parquet"); m = m[np.hypot(m.pmra - q.pmra, m.pmdec - q.pmdec) < 2 * np.hypot(.2, np.hypot(m.pmra_error, m.pmdec_error))]; b = np.arange(max(9, m.phot_g_mean_mag.quantile(.001)), 18, .5); gc = (b[1:] + b[:-1]) / 2; col = np.array([m.bp_rp[m.phot_g_mean_mag.between(l, h)].median() for l, h in zip(b[:-1], b[1:])]); ok = np.isfinite(col); W = []
    for rad in (2., 3., 4., 5.):
        for j in range(int(rad * 3)):
            p = 2 * np.pi * j / int(rad * 3); r0, d0 = q.ra + rad * np.cos(p) / np.cos(np.radians(q.dec)), q.dec + rad * np.sin(p); x = (d.ra.values - r0) * np.cos(np.radians(d0)); y = d.dec.values - d0; e = d[(np.hypot(x, y) < 7) & (np.hypot(x, y) > .3)]; c = O.cart(r0, d0, np.array([q.D]), q.pmra, q.pmdec, q.rv); B = np.full(len(e), np.inf); D = np.ones(len(e)); V0 = np.zeros(len(e))
            for ds in np.arange(.5, 1.6, .01) * q.D:
                al = abs(1 / ds - e.plx.values) < 3.6 * e.parallax_error.values; i = np.flatnonzero(al)
                if not len(i): continue
                z = e.iloc[i]; S = O.cart(z.ra.values, z.dec.values, np.full(len(i), ds), z.pmra.values, z.pmdec.values, z.radial_velocity.values) - c; X, V = S[:3], S[3:] * O.K; t = np.clip(-(X * V).sum(0) / (V * V).sum(0), -10, 0); w = np.sqrt(((X + V * t)**2).sum(0)); h = w < B[i]; B[i[h]] = w[h]; D[i[h]] = ds; V0[i[h]] = np.sqrt((V[:, h]**2).sum(0)) / O.K
            u = (B * 1e3 < q.rt) & (V0 > 100); G0 = e.phot_g_mean_mag.values - 5 * np.log10(D / q.D); cm = abs(e.bp_rp.values - np.interp(G0, gc[ok], col[ok])) < .1; W.append((u.sum(), (u & cm).sum()))
    W = np.array(W); s10 = [q[f"vis_h{k}r"] / 20 for k in (1, 3, 10)]; mu, sd = W[:, 1].mean(), max(W[:, 1].std(), W[:, 1].mean()**.5); print("%s stars %d, fakes %d: background in 10 Myr %.1f +- %.1f, with colour %.1f +- %.1f | Hills signal in 10 Myr for 1e3, 3e3, 1e4: %.2f %.2f %.2f | sigma for 1e4 in 10, 50, 200 Myr: %.2f %.2f %.2f" % (n, len(d), len(W), W[:, 0].mean(), W[:, 0].std(), mu, sd, *s10, s10[2] / sd, s10[2] / sd * 5**.5, s10[2] / sd * 20**.5), flush=True)
