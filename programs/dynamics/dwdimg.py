"""Goal F: orbits of wide pairs of white dwarfs with the two-image centroid (dwdfit.cen) instead of a point: P, e, relative orbit, mass share and light ratio, with weak priors (total mass 1.24 +- 0.25, mass share 0.50 +- 0.08, magnitude difference 0 to 4).
dwdimg.py data ids... | inj n   (inj: the same fit on injected pairs with known e, a 2.8 to 7 AU)"""
import os, sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import dwdfit as F; from gdr4 import fit; from scipy.optimize import least_squares; O = F.O
def curve(t, s, c, P, e, ph, TI): E = np.array([O.ecc_anom(2 * np.pi * x / P + ph, e) for x in t]); u, v = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); return c * (TI[0] * u + TI[2] * v) + s * (TI[1] * u + TI[3] * v)
def pair(t, s, c, w, sg, X, P0):
    j = 0.; W0 = np.hypot(sg, .03); best = None; T = []; LP = []
    for P in P0 * np.array([.8, 1, 1.25]) if P0 > 4 else [P0]:
        for e in (.02, .25, .5, .75):
            for f in np.arange(12) / 12 * 2 * np.pi:
                E = np.array([O.ecc_anom(2 * np.pi * x / P + f, e) for x in t]); u, v = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); D = np.c_[X, c * u, s * u, c * v, s * v] / W0[:, None]; p = np.linalg.lstsq(D, w / W0, rcond=None)[0]; T.append((np.minimum((w / W0 - D @ p)**2, 400).sum(), P, e, f, p))
    T = sorted(T, key=lambda x: x[0]); S = [T[0]]; S += [x for x in T if x[2] != T[0][2]][:2]; k = np.ones(len(t), bool)
    for _, P, e, f, p in S:
        for dm in (.3, 1.2, 2.5):
            for sgn in (1, -1):
                l = 10**(-.4 * dm); rel = (1.24 * P * P)**(1 / 3) * p[2]; TI = -sgn * p[5:9] * rel / max(O.semi(p[5:9]), 1e-9)
                x0 = np.r_[p[:5], np.log(P), e, f, TI, .5 + .04 * sgn, dm]; lo = np.r_[np.full(5, -np.inf), np.log(P) - .6, 0, -20, np.full(4, -np.inf), .2, 0]; hi = np.r_[np.full(5, np.inf), np.log(P) + 1., .95, 20, np.full(4, np.inf), .8, 5]
                def mod(x): al = curve(t, s, c, np.exp(x[5]), x[6], x[7], x[8:12]); return X @ x[:5] - al * x[12] + F.cen(np.where(np.abs(al) < 1e-6, 1e-6, al), 10**(-.4 * x[13]))
                def res(x): return np.r_[(w - mod(x)) / W0, 3 * (np.log(O.semi(x[8:12]) / x[2]) - np.log(1.24) / 3 - x[5] * 2 / 3) / .07, 3 * (x[12] - .5) / .08]
                try: q = least_squares(res, np.clip(x0, lo + 1e-9, hi - 1e-9), bounds=(lo, hi), x_scale=np.r_[np.full(5, .3), .02, .05, .1, np.full(4, rel * .05), .02, .2], loss="soft_l1", f_scale=3, max_nfev=80)
                except Exception: continue
                if best is None or q.cost < best[0].cost: best = (q, mod)
    q, mod = best; x = q.x; r = (w - mod(x)) / W0; nu = len(t) - 12; C = np.linalg.pinv(q.jac.T @ q.jac) * max(np.minimum(r**2, 25).sum() / nu, 1); return dict(P=np.exp(x[5]), eP=C[5, 5]**.5, e=x[6], ee=C[6, 6]**.5, q2=x[12], dm=x[13], plx=x[2], a=O.semi(x[8:12]) / x[2], x2=np.minimum(r**2, 25).sum() / nu, n=len(t))
def data(i): b = F.epo(i); return b.t.values, b.th.values, b.w.values, b.s.values, fit.design(b, 1)
def star(a):
    i, P = a
    try: t, th, w, sg, X = data(i); return dict(source_id=i) | pair(t, np.sin(th), np.cos(th), w, sg, X, P)
    except Exception as e: return dict(source_id=i, err=repr(e)[:80])
def inj(a):
    i, seed = a; g = np.random.default_rng(seed)
    try:
        t, th, w, sg, X = data(i); s, c = np.sin(th), np.cos(th); px = np.linalg.lstsq(X / sg[:, None], w / sg, rcond=None)[0][2]; a_ = np.exp(g.uniform(np.log(2.8), np.log(7))); m = np.clip(g.normal(.62, .12, 2), .2, 1.2); dm = abs(g.normal(0, 1.5)); P = np.sqrt(a_**3 / m.sum()); e = 0. if g.random() < .4 else g.uniform(0, .9); ci, om, Om, ph = g.uniform(-1, 1), *g.uniform(0, 2 * np.pi, 3); TI = a_ * px * np.array([np.cos(om) * np.cos(Om) - np.sin(om) * np.sin(Om) * ci, np.cos(om) * np.sin(Om) + np.sin(om) * np.cos(Om) * ci, -np.sin(om) * np.cos(Om) - np.cos(om) * np.sin(Om) * ci, -np.sin(om) * np.sin(Om) + np.cos(om) * np.cos(Om) * ci])
        al = curve(t, s, c, P, e, ph, TI); y = w - al * m[1] / m.sum() + F.cen(al, 10**(-.4 * dm)); r = F.search(t, s, c, y, sg, X); o = pair(t, s, c, y, sg, X, min(r["P"], 12)); return dict(source_id=i, ei=e, ai=a_, Pi=P, dmi=dm, pt_e=r["e"], pt_x2=r["x2"], pt_P=r["P"], pt_z=r["z"]) | o
    except Exception as x: return dict(source_id=i, err=repr(x)[:80])
if __name__ == "__main__":
    from multiprocessing import Pool
    with Pool(int(os.environ.get("N", 2))) as p:
        if sys.argv[1] == "data":
            o = pd.read_parquet("data/dynamics/dwd/r2_0_16_16_17.parquet"); o = o[~o.red & (o.a > .6) & (o.a < 7.1)]; r = pd.DataFrame(p.map(star, list(zip(o.source_id, o.P)))).merge(o[["source_id", "P", "e", "x2", "g"]], on="source_id", suffixes=("", "_pt")); r.to_parquet(F.D + "img_data.parquet"); print(r.sort_values("P").round(3).to_string())
        else:
            q = pd.concat([pd.read_parquet(F.D + f"SEALED_data_{t}.parquet") for t in ("0_16", "16_17")]); q = q[(q.z < 14)].sample(int(sys.argv[2]), random_state=2); r = pd.DataFrame(p.map(inj, [(i, n) for n, i in enumerate(q.source_id)], chunksize=2)); r.to_parquet(F.D + "img_inj.parquet"); r["de"] = r.e - r.ei; r["dpt"] = r.pt_e - r.ei; b = pd.cut(r.ei, [-1, 0, .3, .6, .9]); print(r.groupby(b)[["e", "pt_e", "x2", "pt_x2"]].quantile([.16, .5, .84]).unstack().round(2).to_string())
