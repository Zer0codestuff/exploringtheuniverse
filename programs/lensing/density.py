"""Expected detections per unit lens density: injections on random stars of the store with physical lens populations, through channels A and B with the frozen cuts.
density.py nproc nper out -> rows (pop, M, w, g, DS, DL, thE, tE, mu, piE, u0, pA tier 1 of channel A, pF the full final_a filter, pB channel B). Weight w = expected events per star for 1 lens per pc^3 divided by the number of draws of the population:
N_expected = density * N_stars * sum(w * detected). Lens positions: distance uniform in (0, DS), |u0| < 6, t0 within 0.3 yr of the baseline."""
import os, sys, time, numpy as np, pandas as pd, multiprocessing as mp
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import store, lc, scan, joint, ephem, chan_a, chan_b, cuts_a, cuts_b, final_a
from astropy.coordinates import SkyCoord
from inject import inject
POP = [("bh", 5., 50.), ("bh", 10., 50.), ("bh", 30., 50.), ("ns", 1.4, 200.), ("dm", 3., 155.), ("dm", 10., 155.), ("dm", 30., 155.), ("dm", 100., 155.), ("dm", 300., 155.), ("dm", 1000., 155.)]; UM = 6.; MAS = np.pi / 180 / 3.6e6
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
            ml = g.normal(size=2) * sg / 4.74 / DL * 1000 + (reflex(s.ra0[i], s.dec0[i], DL) if pop == "dm" else 0.) - np.array([st.pmra[i], st.pmdec[i]]); mu = np.hypot(*ml); phi = np.arctan2(-ml[0], -ml[1]); tE = thE / mu; piE = pr / thE; u0 = g.uniform(-UM, UM); t0 = g.uniform(-3.24, 2.86)
            c = SkyCoord(s.ra0[i], s.dec0[i], unit="deg").galactic; l, b = c.l.rad, c.b.rad; zz = abs(DL * np.sin(b)); Rg = np.sqrt((8200 - DL * np.cos(b) * np.cos(l)) ** 2 + (DL * np.cos(b) * np.sin(l)) ** 2)
            if pop in ("bh", "ns"):                                                                    # exponential disc, scale height 300 pc (bh) or 500 pc (ns)
                rho = np.exp(-(Rg - 8200) / 2600 - zz / (300. if pop == "bh" else 500.))
            else: rho = (8.2 ** 2 + 25.) / ((Rg ** 2 + zz ** 2) / 1e6 + 25.)                              # cored isothermal halo, core 5 kpc, 1 at the Sun
            w = rho * DL ** 2 * DS * 2 * UM * thE * mu * 6.1 * MAS ** 2; q = [seed, i, k, M, w, s.g[i], DS, DL, thE, tE, mu, piE, u0, t0, st.c5[i] / st.nt[i]]
            if thE < .3 or tE > 100: out.append(q + [0, 0, 0]); continue
            y = v[2].copy(); v[2] = inject(v[0], v[1], y, v[6], v[7], t0, tE, u0, phi, piE, thE); pE, pN = ephem.factors(tp * ephem.YR + ephem.TREF, s.ra0[i], s.dec0[i]); dm = np.empty(len(tp)); joint.dmag(np.array([t0, np.log(tE), u0, phi, np.log(piE)]), tp, pE, pN, dm)
            r = scan.star(*v[:6], scan.GRID, scan.FREQ, scan.PRE, False); pa = pb = pf = 0; ra, de = s.ra0[i], s.dec0[i]
            x = np.r_[i, len(tp), r, chan_a.chain(v, r, tp, m + dm, ra, de)]; f = pd.DataFrame([x], columns=chan_a.COL)
            if np.isfinite(f.p_c[0]): pa = int(cuts_a.tier1(cuts_a.feats(f, "p"))[0])
            if pa:
                h = f.iloc[0]
                try: pf = int(final_a.ok(pd.Series(final_a.score(v, tp, m + dm, ra, de, np.array([h.p_t0, np.log(h.p_tE), h.p_u0, h.p_phi, np.log(h.p_piE)]), h.p_noise))))
                except Exception as e: print("score", repr(e)[:150], flush=True)
            x = np.r_[i, len(tp), r, chan_b.chain(v, r, tp, m + dm, ra, de)]; f = pd.DataFrame([x], columns=chan_b.COL)
            if f.stage[0] == 4: h = cuts_b.feats(f); pb = int((cuts_b.passed(h) & (h.u0 < 5))[0])
            out.append(q + [pa, pb, pf])
    return pd.DataFrame(out[:N], columns="seed i pop M w g DS DL thE tE mu piE u0 t0 c5n pA pB pF".split())
def summary(d, NS):
    rows = []
    for k, x in d.groupby("pop"): n = len(x); f = lambda c: NS * (x.w * c).sum() / n; T = x.thE > 1; det = (x.pF + x.pB) > 0; e = NS * np.sqrt((x.w ** 2 * det).sum()) / n; rows.append((POP[int(k)][0], POP[int(k)][1], f(np.ones(n)), f(T), f(x.pA), f(x.pF), f(x.pB), f(det), e, det.sum()))
    r = pd.DataFrame(rows, columns="pop M events_u6 events_th1 exp_A exp_F exp_B exp_AB err ndet".split()); r["n95"] = 3.0 / r.exp_AB; r["rho95"] = r.n95 * r.M; return r
if __name__ == "__main__":
    n, N = int(sys.argv[1]), int(sys.argv[2]) * len(POP); nm = chan_a.ready(); T0 = time.time(); s0 = int(os.environ.get("SEED", 1))
    with mp.get_context("spawn").Pool(n) as p: d = pd.concat(p.map(sims, [(s0 * 100000 + q, 200, nm) for q in range(N // 200)], chunksize=1), ignore_index=True)
    d.to_parquet(sys.argv[3]); print(len(d), len(nm), "files", f"{time.time()-T0:.0f} s"); pd.set_option("display.width", 200); print(summary(d, 5e7).to_string())
