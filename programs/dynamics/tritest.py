"""Side job: both orbits of the 498 triples refined on the raw epochs, then tested with Gaia's epoch velocities: v = gamma + so * outer + si * inner, curves predicted from the positions alone (signs free). -> data/dynamics/tri/test.parquet"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import cdnraw, gamsrv as V, joint; from gdr4 import fit; from scipy.optimize import least_squares, minimize; O = V.O; T = "data/dynamics/tri/"
def cols(t, s, c, P, e, ph): E = np.array([O.ecc_anom(2 * np.pi * x / P + ph, e) for x in t]); u, v = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); return np.c_[c * u, s * u, c * v, s * v]
def one(a):
    i, Po, eo, To, Pi, ei, Ti, rv = a
    try:
        b = cdnraw.load(i); t, th, w, sg = b.t.values, b.th.values, b.w.values, np.hypot(b.s.values, .02); s, c = np.sin(th), np.cos(th); X = fit.design(b, 1); k = np.ones(len(t), bool)
        lo, hi = [np.log(.03), 0, -9, np.log(.03), 0, -9], [np.log(40), .95, 9, np.log(40), .95, 9]; x = np.array([np.log(Po), min(eo, .94), -2 * np.pi * To / Po, np.log(Pi), min(ei, .94), -2 * np.pi * Ti / Pi]); x[[2, 5]] = (x[[2, 5]] + np.pi) % (2 * np.pi) - np.pi; x = np.clip(x, np.array(lo) + 1e-6, np.array(hi) - 1e-6)
        def des(q): return np.hstack([X, cols(t, s, c, np.exp(q[0]), q[1], q[2]), cols(t, s, c, np.exp(q[3]), q[4], q[5])])
        for it in range(3):
            def f(q): D = des(q)[k] / sg[k, None]; y = w[k] / sg[k]; return y - D @ np.linalg.lstsq(D, y, rcond=1e-9)[0]
            r = least_squares(f, x, bounds=(lo, hi), x_scale=[.02, .05, .1, .01, .05, .1], loss="soft_l1", f_scale=3, max_nfev=80); x = r.x; D = des(x); p = np.linalg.lstsq(D[k] / sg[k, None], w[k] / sg[k], rcond=1e-9)[0]; d = w - D @ p; h = max(1.4826 * np.median(np.abs(d[k])), .02); k2 = np.abs(d) < 5 * np.hypot(h, sg)
            if (k2 == k).all() or k2.mean() < .85: break
            k = k2
        J = r.jac * np.sqrt(max(np.sum((d[k] / sg[k])**2) / max(k.sum() - 19, 1), 1)**-1); sd = np.sqrt(np.diag(np.linalg.pinv(J.T @ J))); px = p[2]; o = dict(source_id=i, Po=np.exp(x[0]), sPo=sd[0], eo=x[1], seo=sd[1], Pi=np.exp(x[3]), sPi=sd[3], ei=x[4], sei=sd[4], plx=px, ao=O.semi(p[5:9]), ai=O.semi(p[9:13]), rms=np.sqrt(np.mean(d[k]**2)), x2=np.sum((d[k] / sg[k])**2) / (k.sum() - 19), n=int(k.sum())); o["Ao"], o["Ai"] = o["ao"] / px / o["Po"]**(2 / 3), o["ai"] / px / o["Pi"]**(2 / 3); n1, n2 = [np.cross([q[0], q[1], 0], [q[2], q[3], 0]) for q in (p[5:9], p[9:13])]
        def inc(q): u = (q @ q) / 2; v_ = q[0] * q[3] - q[1] * q[2]; aa = u + np.sqrt(max(u * u - v_ * v_, 0)); return np.degrees(np.arccos(np.clip(v_ / aa, -1, 1)))
        o["io"], o["ii"] = inc(p[5:9]), inc(p[9:13])
        if rv is not None and len(rv[0]) > 5:
            tv, v, ev = rv; a1, a2 = V.vz(o["Po"], x[1], x[2], p[5:9], px, tv), V.vz(o["Pi"], x[4], x[5], p[9:13], px, tv); m = np.median(v); g = np.abs(v - m) < 60; B = None
            for _ in range(6): M = np.c_[np.ones(g.sum()), a1[g], a2[g]]; W = 1 / np.hypot(ev[g], .3); C = np.linalg.pinv((M * W[:, None]).T @ (M * W[:, None])); q = C @ ((M * W[:, None]).T @ (v[g] * W)); z = v - q[0] - q[1] * a1 - q[2] * a2; h = max(1.4826 * np.median(np.abs(z[g])), .2); g = np.abs(z) < 5 * np.hypot(h, ev)
            ff = max(np.sum((z[g] * 1 / np.hypot(ev[g], .3))**2) / max(g.sum() - 3, 1), 1)**.5; e = np.sqrt(np.diag(C)) * ff; o.update(so=abs(q[1]), eso=e[1], si=abs(q[2]), esi=e[2], nrv=int(g.sum()), Ko=np.ptp(a1) / 2, Ki=np.ptp(a2) / 2, rrv=h, med=np.median(ev), same=np.sign(q[1] * q[2]))
        return o
    except Exception as z: return dict(source_id=i, err=repr(z)[:80])
if __name__ == "__main__":
    from multiprocessing import Pool; q = pd.read_parquet("data/dynamics/odd2.parquet"); r = pd.read_parquet(T + "rv.parquet"); G = {k: joint.rvget(d) for k, d in r.groupby("source_id")}; A = [(int(x.source_id), x.Po, x.eo, x.To, x.Pi, x.ei, x.Ti, G.get(x.source_id)) for x in q.itertuples()]
    with Pool(2) as p: d = pd.DataFrame(p.map(one, A, chunksize=8))
    d.to_parquet(T + "test.parquet"); print(len(d), d.err.notna().sum() if "err" in d else 0)
