"""Expected detections per unit lens density for the two-pass search (channels A and C with tier 1, 2 and 3, then the frozen final rule). density2.py nproc nper out; SEED. Copy of density.py without channel B, with white dwarf and main-sequence lenses as a check
against the events really found, and peaks up to 2.3 yr outside the data. summary: events per 1 lens per pc^3 at the Sun among 7.73e7 stars; u1_th1 = events with u0 < 1 and theta_E > 1 mas inside the data."""
import os, sys, time, numpy as np, pandas as pd, multiprocessing as mp
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import store, lc, scan, joint, ephem, chan_a, chan_c, cuts_a, cuts_v2, final_a
from astropy.coordinates import SkyCoord
from inject import inject
POP = [("bh", 5., 50.), ("bh", 10., 50.), ("bh", 30., 50.), ("ns", 1.4, 200.), ("wd", .6, 45.), ("ms", .3, 40.), ("dm", 1., 155.), ("dm", 3., 155.), ("dm", 10., 155.), ("dm", 30., 155.), ("dm", 100., 155.), ("dm", 300., 155.), ("dm", 1000., 155.)]; UM = 6.; MAS = np.pi / 180 / 3.6e6
_ix = None
def reflex(ra, de, D):
    """Proper motion (mas/yr, east and north) of a point at rest in the Galaxy at D pc: minus the solar motion (12.9, 245.6, 7.8) km/s, seen from the Sun."""
    c = SkyCoord(ra, de, unit="deg"); V = -np.array([12.9, 245.6, 7.8]); e = 1e-4
    x = lambda q: q.galactic.cartesian.xyz.value
    E = x(SkyCoord(ra + e / np.cos(np.radians(de)), de, unit="deg")) - x(c); N = x(SkyCoord(ra, de + e, unit="deg")) - x(c); return np.array([V @ E, V @ N]) / np.radians(e) / 4.74 / D * 1000
def sims(a):
    seed, N, names = a; global _ix
    if _ix is None: _ix = lc.index()
    g = np.random.default_rng(seed); out = []
    while len(out) < N:
        nm = g.choice(names); d, s = store.load(nm); st = pd.read_parquet(f"{store.OUT}/stat/{nm}.parquet"); ok = np.where(st.nt.values >= 25)[0]; ix = g.choice(ok, min(60, len(ok)), replace=False); L = lc.get(s.source_id.values[ix], _ix)
        for i in ix:
            z = L.get(int(s.source_id[i]))
            if z is None: continue
            v, bad = chan_a.star(d, i); tp, m = chan_a.clean(*z, bad)
            if len(v[0]) < 25 or len(tp) < 20: continue
            k = len(out) % len(POP); pop, M, sg = POP[k]; DS = 1000 / max(st.plx[i], 2 * st.eplx[i], .1); DL = g.uniform(0, DS); pr = 1000 / DL - 1000 / DS; thE = np.sqrt(8.144 * M * pr)
            ml = g.normal(size=2) * sg / 4.74 / DL * 1000 + (reflex(s.ra0[i], s.dec0[i], DL) if pop == "dm" else 0.) - np.array([st.pmra[i], st.pmdec[i]]); mu = np.hypot(*ml); phi = np.arctan2(-ml[0], -ml[1]); tE = thE / mu; piE = pr / thE; u0 = g.uniform(-UM, UM); t0 = g.uniform(-5.24, 4.86)
            c = SkyCoord(s.ra0[i], s.dec0[i], unit="deg").galactic; l, b = c.l.rad, c.b.rad; zz = abs(DL * np.sin(b)); Rg = np.sqrt((8200 - DL * np.cos(b) * np.cos(l)) ** 2 + (DL * np.cos(b) * np.sin(l)) ** 2)
            if pop != "dm":                                                                    # exponential disc, scale height 300 pc (bh) or 500 pc (ns)
                rho = np.exp(-(Rg - 8200) / 2600 - zz / (500. if pop == "ns" else 300.))
            else: rho = (8.2 ** 2 + 25.) / ((Rg ** 2 + zz ** 2) / 1e6 + 25.)                              # cored isothermal halo, core 5 kpc, 1 at the Sun
            w = rho * DL ** 2 * DS * 2 * UM * thE * mu * 10.1 * MAS ** 2; q = [seed, i, k, M, w, s.g[i], DS, DL, thE, tE, mu, piE, u0, t0, st.c5[i] / st.nt[i]]
            if thE < .3 or tE > 100: out.append(q + [0, 0, 0]); continue
            y = v[2].copy(); v[2] = inject(v[0], v[1], y, v[6], v[7], t0, tE, u0, phi, piE, thE); pE, pN = ephem.factors(tp * ephem.YR + ephem.TREF, s.ra0[i], s.dec0[i]); dm = np.empty(len(tp)); joint.dmag(np.array([t0, np.log(tE), u0, phi, np.log(piE)]), tp, pE, pN, dm)
            r = scan.star(*v[:6], scan.GRID, scan.FREQ, scan.PRE, False); pa = pb = pf = 0; ra, de = s.ra0[i], s.dec0[i]; mm = m + dm; H = []; g9 = np.fmin(r[3], r[4]); red = max(np.fmin(g9, r[5]) / r[0], 1.)
            f = pd.DataFrame([np.r_[i, len(tp), r, chan_a.chain(v, r, tp, mm, ra, de)]], columns=chan_a.COL)
            if np.isfinite(f.p_c[0]):
                pa = int(cuts_a.tier1(cuts_a.feats(f, "p"))[0])
                if pa or cuts_v2.tier2(cuts_v2.feats(f, "p"))[0]: H.append(f.iloc[0])
            if (r[1] - g9) / red > 20:
                bb = chan_c.bump(*chan_c.days(tp, mm), chan_c.GRID)
                if chan_c.good(bb).any():
                    f = pd.DataFrame([np.r_[i, len(tp), r, chan_c.chain(v, r, tp, mm, ra, de, bb)]], columns=chan_a.COL)
                    if np.isfinite(f.p_c[0]) and cuts_v2.tier3(f, "p")[0]: pb = 1; H.append(f.iloc[0])
            for h in H:
                if pf: break
                try: pf = int(final_a.ok(pd.Series(final_a.score(v, tp, mm, ra, de, np.array([h.p_t0, np.log(h.p_tE), h.p_u0, h.p_phi, np.log(h.p_piE)]), h.p_noise * max(1., (h.p_cp / (len(tp) - 4)) ** .5)))))
                except Exception as e: print("score", repr(e)[:150], flush=True)
            out.append(q + [pa, pb, pf])
    return pd.DataFrame(out[:N], columns="seed i pop M w g DS DL thE tE mu piE u0 t0 c5n pA pB pF".split())
def summary(d, NS):
    rows = []
    for k, x in d.groupby("pop"): n = len(x); f = lambda c: NS * (x.w * c).sum() / n; e = NS * np.sqrt((x.w ** 2 * x.pF).sum()) / n; rows.append((POP[int(k)][0], POP[int(k)][1], n, f((x.u0.abs() < 1) & x.t0.between(-3, 2.6) & (x.thE > 1)), f(x.pA), f(x.pF), e, int(x.pF.sum())))
    return pd.DataFrame(rows, columns="pop M n u1_th1 tier1 final err ndet".split())
if __name__ == "__main__":
    n, N = int(sys.argv[1]), int(sys.argv[2]) * len(POP); nm = chan_a.ready(); T0 = time.time(); s0 = int(os.environ.get("SEED", 1))
    with mp.get_context("spawn").Pool(n) as p: d = pd.concat(p.map(sims, [(s0 * 100000 + q, 200, nm) for q in range(N // 200)], chunksize=1), ignore_index=True)
    d.to_parquet(sys.argv[3]); print(len(d), len(nm), "files", f"{time.time()-T0:.0f} s"); pd.set_option("display.width", 200); print(summary(d, 7.73e7).to_string())
