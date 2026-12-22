"""Profile likelihood in A = M2/(M1+M2)^(2/3) from velocities + astrometry: ln L max for A fixed, light free (f <= 1) or dark (f = 1). A > 1 needs a black hole (or two bright stars). bhprof.py NPROC out ids|top"""
import sys, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import joint as J, bhwide as B
from scipy.optimize import minimize
from concurrent.futures import ProcessPoolExecutor
D = "data/dynamics/bhw/"; AG = (.5, .7, .85, 1., 1.2, 1.5, 2., 3.); I = [i for i in range(12) if i != 3]; SC = np.array([.15, .06, .15, .06, .15, .15, .5, .1, .3, .3, .02])


def go(a):
    sid, rv = a
    try:
        b = J.C.load(sid); t, s, c, w, sg = b.t.values, np.sin(b.th.values), np.cos(b.th.values), b.w.values, b.s.values; X = J.F_.design(b, 1); rv = [np.asarray(x, float) for x in rv]; ar = (t, s, c, w, sg, X, *rv, J.NOH)
        W = 1 / np.hypot(sg, .02); Q = np.ascontiguousarray(np.linalg.qr(X * W[:, None])[0]); r = w * W; r = r - Q @ (Q.T @ r); o, _ = B.grid(B.PG, B.EG, B.FG, t, s, c, W, Q, r); C = [(B.PG[i], *(lambda u: (B.EG[u[0]], B.FG[u[1]]))(np.unravel_index(o[i].argmin(), o[i].shape))) for i in np.argsort(o.reshape(len(B.PG), -1).min(1))[:10]] + J.rvstarts(t, s, c, W, Q, r, *rv); S = []
        for P, e, ph in C:
            p = B.shape(P, e, ph, t, s, c, W, Q, r)[1]; E = np.array([J.ecc_anom(2 * np.pi * x / P + ph, e) for x in t]); x, y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); px = max(np.linalg.lstsq(X * W[:, None], (w - c * (p[0] * x + p[2] * y) - s * (p[1] * x + p[3] * y)) * W, rcond=None)[0][2], .1); aa, inc, om, Om = J.F_.campbell(*p); ci = np.cos(inc if inc < 7 else np.radians(inc)); om, Om = (om, Om) if max(abs(om), abs(Om)) < 7 else (np.radians(om), np.radians(Om))
            for fl in (0, np.pi):
                for f0 in (.95, .5): S.append(np.array([np.log(P), min(e + .02, .92), ph, aa, np.clip(ci, -.98, .98), om + fl, Om + fl, np.median(rv[1]), f0, np.log(.3), np.log(.03), px]))
        def full(z, A): q = np.empty(12); q[I] = z; q[3] = A * np.exp(q[0] * 2 / 3) * q[11]; return q
        R = {}
        for dark in (False, True):
            best = {}; prev = []
            for A in AG:
                fn = lambda z: 1e9 if z[1] > .93 else -J.lnl(full(z, A), *ar, dark) + (50 * max(0, z[9 - 0] - np.log(.15)) if False else 0); Z = [q[I] for q in S] + prev; Z = sorted(Z, key=fn)[:6]; g0 = None
                for z in Z + prev[-1:]:
                    z = z.copy()
                    for rep in range(2): g = minimize(fn, z, method="Nelder-Mead", options=dict(maxiter=3000, fatol=1e-3, xatol=1e-5, adaptive=True, initial_simplex=np.vstack([z] + [z + SC * np.eye(11)[m] * (-1) ** (rep + (m == 7)) for m in range(11)]))); z = g.x
                    if g0 is None or g.fun < g0[0]: g0 = (g.fun, z)
                best[A] = g0; prev.append(g0[1])
            for A in AG[-2::-1]:  # back pass from the neighbour above
                k = AG[AG.index(A) + 1]; z = best[k][1]; fn = lambda z: 1e9 if z[1] > .93 else -J.lnl(full(z, A), *ar, dark); g = minimize(fn, z, method="Nelder-Mead", options=dict(maxiter=5000, fatol=1e-3, xatol=1e-5, adaptive=True, initial_simplex=np.vstack([z] + [z + SC * np.eye(11)[m] for m in range(11)])))
                if g.fun < best[A][0]: best[A] = (g.fun, g.x)
            R[dark] = best
        lo = min(R[False][A][0] for A in AG); u = dict(source_id=sid, n=len(t), nrv=len(rv[0]), lnL=-lo)
        for d, l in ((False, "f"), (True, "d")):
            for A in AG: u[f"{l}{A}"] = R[d][A][0] - lo
        k = min(AG, key=lambda A: R[False][A][0]); q = full(R[False][k][1], k); u.update(Ab=k, P=np.exp(q[0]), e=q[1], fb=q[8], plx=q[11], rvj=np.exp(q[9]), jit=np.exp(q[10])); return u
    except Exception as e: return dict(source_id=sid, err=repr(e)[:90])


if __name__ == "__main__":
    j = pd.read_parquet(D + "joint2.parquet"); ids = [int(x) for x in sys.argv[3].split(",")] if sys.argv[3] != "top" else j[(j.jit < .15) & (j.nrv >= 8) & (j.A_hi > 1.0) & (j.A > .85)].source_id.astype("int64").tolist()
    RV = pd.concat([pd.read_parquet(D + "rv_all.parquet"), pd.read_parquet(D + "rv.parquet")]).drop_duplicates(); G = {k: d for k, d in RV.groupby("source_id")}; print(len(ids), flush=True); Z = [(i, J.rvget(G[i])) for i in ids]; O = []
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for u in ex.map(go, Z):
            O.append(u)
            if len(O) % 10 == 0: pd.DataFrame(O).to_parquet(D + sys.argv[2] + ".parquet")
    r = pd.DataFrame(O); r.to_parquet(D + sys.argv[2] + ".parquet"); r["dBH"] = r[[f"f{A}" for A in AG if A <= 1]].min(axis=1); print(r.sort_values("dBH", ascending=False)[["source_id", "n", "nrv", "dBH"] + [f"f{A}" for A in AG] + [f"d{A}" for A in AG] + ["P", "e", "fb", "plx", "rvj", "jit"]].head(60).round(1).to_string())
