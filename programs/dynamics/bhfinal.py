"""Deep refit of the wide black hole candidates: dark companion fixed (f = 1) and free light, twelve starts, longer chains; residual checks for velocities and astrometry."""
import sys, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import joint as J; from hd7977 import ecc_anom
from concurrent.futures import ProcessPoolExecutor
D = "data/dynamics/bhw/"; RV = pd.read_parquet(D + "rv.parquet")


def resid(q, sid, rv, dark):
    b = J.C.load(sid); t, s, c, w, sg = b.t.values, np.sin(b.th.values), np.cos(b.th.values), b.w.values, b.s.values; X = J.F_.design(b, 1); P, e = np.exp(q[0]), q[1]; f = 1 if dark else q[8]; a, ci = q[3], q[4]; cw, sw, cO, sO = np.cos(q[5]), np.sin(q[5]), np.cos(q[6]), np.sin(q[6]); A, B, F, G = a * (cw * cO - sw * sO * ci), a * (cw * sO + sw * cO * ci), a * (-sw * cO - cw * sO * ci), a * (-sw * sO + cw * cO * ci)
    def o(t): E = np.array([ecc_anom(2 * np.pi * x / P + q[2], e) for x in t]); return E, np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)
    _, x, y = o(t); W = 1 / np.hypot(sg, np.exp(q[10])); r = (w - s * (B * x + G * y) - c * (A * x + F * y) - q[11] * X[:, 2]) * W; Z = X[:, [0, 1, 3, 4]] * W[:, None]; r = r - Z @ np.linalg.lstsq(Z, r, rcond=None)[0]; E, _, _ = o(rv[0]); K = J.VK * 2 * np.pi / P * a / q[11] / f * np.sqrt(1 - ci * ci); v = K * (-np.sin(E) * sw + np.sqrt(1 - e * e) * np.cos(E) * cw) / (1 - e * np.cos(E)); z = (rv[1] - q[7] - v) / rv[2]; return (r @ r) / (len(r) - 11), (z @ z) / max(len(z) - 3, 1), np.abs(z).max()


def go(a):
    sid, dk = a
    try:
        rv = J.rvget(RV[RV.source_id == sid]); o, H = J.fit(sid, 1., 1., rv, ns=4000, nstart=14, dk=dk); q = H[H[:, 12].argmax(), :12]; o["dk"] = dk; o["rchi_ast"], o["rchi_rv"], o["zmax"] = resid(q, sid, rv, dk); o["jit"] = np.exp(q[10]); o["lnLmax"] = J.lnl(q, *(lambda b: (b.t.values, np.sin(b.th.values), np.cos(b.th.values), b.w.values, b.s.values, J.F_.design(b, 1)))(J.C.load(sid)), *rv, J.NOH, dk); np.save(D + f"H_{sid}_{int(dk)}.npy", H[::5]); return o
    except Exception as e: return dict(source_id=sid, dk=dk, err=repr(e)[:90])


if __name__ == "__main__":
    ids = [int(x) for x in sys.argv[2].split(",")]
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: r = pd.DataFrame(list(ex.map(go, [(i, d) for i in ids for d in (True, False)])))
    r.to_parquet(D + (sys.argv[3] if len(sys.argv) > 3 else "final") + ".parquet"); print(r[["source_id", "dk", "n", "nrv", "lnLmax", "plx", "P_lo", "P", "P_hi", "e", "inc", "f_lo", "f", "K", "A_lo", "A", "A_hi", "A1_lo", "A1", "rvj", "jit", "rchi_ast", "rchi_rv", "zmax"]].round(2).to_string())
