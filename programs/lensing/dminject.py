"""Efficiency of the frozen channel B (chan_b.chain, cuts_b) for dark matter lenses drawn as in dmforecast.py, injected into the real epochs and light curves of real stars.
dminject.py nfiles nstars seed w0 -> data/lensing/dm_inj_<seed>.parquet. A draw with weight w (expected events) is kept with chance min(1, w / w0) and then counts max(w, w0): expected number after the search = sum of weights of the passes / number of stars x 77.3 million."""
import os, sys, time, numpy as np, pandas as pd
import dmforecast as F, store, scan, chan_a, chan_b, cuts_b, lc, ephem; from astropy.coordinates import SkyCoord
N5 = np.array([208, 280, 253, 186, 123, 82, 55, 37, 24, 18, 12, 7.6, 5.1])            # forecast sn5 > 8 per mass (dm_fc_1.out): same number of injections for every mass
def shift(t, th, pE, pN, xe, xn, me, mn, pr, th2):
    x, y = -(xe + me * t + pr * pE), -(xn + mn * t + pr * pN); r = np.hypot(x, y) + 1e-9; u = r / np.sqrt(th2)
    if th2 < 1e4: d = th2 * r / (r * r + 2 * th2); A = (u * u + 2) / (u * np.sqrt(u * u + 4))
    else: d = .5 * (np.sqrt(r * r + 4 * th2) - r); A = (u * u + 2) / (2 * u * np.sqrt(u * u + 4)) + .5
    return d * (np.sin(th) * x + np.cos(th) * y) / r, -2.5 * np.log10(A)
def main(nf, ns, seed, w0, nd=6):
    g = np.random.default_rng(seed); names = store.names(); ixl = lc.index(); rows = []; j = 0; o = np.zeros(6); T0 = time.time()
    for q, nm in enumerate(g.choice(names, nf, replace=False)):
        d, s = store.load(nm); st = pd.read_parquet(f"{store.OUT}/stat/{nm}.parquet"); c = SkyCoord(s.ra0.values, s.dec0.values, unit="deg").galactic; pick = g.choice(len(s), min(max(1, int(round(ns * len(s) / 6200))), len(s)), replace=False); L = lc.get(s.source_id.values[pick], ixl)
        for i in pick:
            j += 1; z = L.get(int(s.source_id[i]))
            if st.nt[i] < 25 or z is None or not np.isfinite(st.plx[i] + st.eplx[i] + st.pmra[i] + st.pmdec[i]): continue
            v, bad = chan_a.star(d, i); tp, m = chan_a.clean(*z, bad)
            if len(v[0]) < 25 or len(tp) < 15: continue
            red = max(1., st.c5[i] / st.nt[i]); red = red if red < 4 else 1.; W = 1 / np.sqrt((v[3] ** 2 * np.maximum(v[4], 1.) + scan.FLOOR ** 2) * red); S, C = np.sin(v[1]), np.cos(v[1]); PE, PN = ephem.factors(tp * ephem.YR + ephem.TREF, s.ra0[i], s.dec0[i])
            l, b = c.l.rad[i], c.b.rad[i]; DS = min(1000 / max(st.plx[i], 2 * st.eplx[i], .1), 10000.); r_ = np.array([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)]); p2 = SkyCoord(s.ra0[i], s.dec0[i] + 1e-5, unit="deg").galactic.cartesian.xyz.value; north = (p2 - r_) / np.linalg.norm(p2 - r_); east = np.cross(north, r_)
            for k in range(len(F.MS)):
                for _ in range(nd):
                    DL = DS * g.uniform() ** .6; wD = .6 * DS * (DL / DS) ** (1 - 1 / .6); P = DL * r_; Rg2 = ((P[0] - 8200.) ** 2 + P[1] ** 2 + (P[2] + 20.) ** 2) / 1e6; rho = F.RHO * (8.2 ** 2 + 25.) / (Rg2 + 25.); V = g.normal(size=3) * 155. - np.array([12.9, 245.6, 7.8]); me, mn = np.array([V @ east, V @ north]) / 4.74 / DL * 1000 - np.array([st.pmra[i], st.pmdec[i]]); pr = 1000 / DL - 1000 / DS; th2 = 8.144 * F.MS[k] * pr; mu = np.hypot(me, mn)
                    Rm = max(3 * mu * F.T, 6 * np.sqrt(th2), (2 * th2 * mu ** 2 * F.T ** 2 / .05) ** (1 / 3)); r0 = .03 * min(np.sqrt(th2), mu * F.T); lg = np.log(Rm / r0); r = r0 * np.exp(lg * g.uniform()); f = g.uniform(0, 2 * np.pi); w = F.NST * rho / F.MS[k] * DL ** 2 * wD * 2 * np.pi * r * r * lg * F.MAS ** 2 / nd
                    w1 = w0 * N5[k] / 100.
                    if g.uniform() > w / w1: continue
                    a = (r * np.sin(f), r * np.cos(f), me, mn, pr, th2); F.sig(v[0], S, C, v[5], v[6], v[7], W, *a, o)
                    if o[0] < 6: continue
                    y = [x.copy() for x in v]; y[2] = v[2] + shift(v[0], v[1], v[6], v[7], *a)[0]; dm = shift(tp, tp * 0, PE, PN, *a)[1]; R = scan.star(*y[:6], scan.GRID, scan.FREQ, scan.PRE, False); X = chan_b.chain(y, R, tp, m + dm, s.ra0[i], s.dec0[i]); h = pd.DataFrame([np.r_[i, len(tp), R, X]], columns=chan_b.COL); ok = int(cuts_b.passed(cuts_b.feats(h))[0]) if h.stage[0] == 4 else 0
                    rows.append((int(s.source_id[i]), s.g[i], k, DS, DL, np.sqrt(th2), mu, max(w, w1), o[0], o[1], o[2], o[3], o[4], h.stage[0], ok, *[h[c_][0] for c_ in ("s_c5", "s_c7", "s_c9", "s_cl", "s_co", "vL", "vK", "v9", "vH", "p_thE", "p_tE", "p_u0", "p_piE", "nev", "sL")], *a[:5]))
        if q % 20 == 19: print(time.strftime("%T"), q + 1, j, len(rows), f"{time.time()-T0:.0f} s", flush=True); save(rows, j, seed)
    return save(rows, j, seed), j
def save(rows, j, seed): x = pd.DataFrame(rows, columns="source_id g k DS DL thE mu w sn5 sn7 sn9 sep big stage ok s_c5 s_c7 s_c9 s_cl s_co vL vK v9 vH p_thE p_tE p_u0 p_piE nev sL xe xn me mn pr".split()); x["w"] /= j; x["M"] = F.MS[x.k]; x.to_parquet(f"{F.R}/data/lensing/dm_inj_{seed}.parquet"); return x
def table(x):
    for M, q in x.groupby("M"): a = lambda c: q.w[c].sum(); print("%8.0f  n %5d | sn5>8 %6.1f sn7>8 %6.1f sn9>8 %6.1f | scan cut %6.1f  stage 4 %6.1f  PASS %6.2f +- %.2f (%d) | pass with u<5: %.2f" % (M, len(q), a(q.sn5 > 8), a(q.sn7 > 8), a(q.sn9 > 8), a(q.stage >= 1), a(q.stage >= 4), a(q.ok > 0), np.sqrt((q.w[q.ok > 0] ** 2).sum()), (q.ok > 0).sum(), a((q.ok > 0) & (q.sep < 5 * q.thE))))
if __name__ == "__main__": x, j = main(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])); print(j, "stars"); table(x)
