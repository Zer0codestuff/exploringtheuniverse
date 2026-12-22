"""Goal E forecast: dark companions of 0.5 to 1.4 Msun, P 3 to 40 yr, e flat 0 to 0.93, around FGK dwarfs (G < 16) at 200 to 350 pc: hosts of the 100 pc sample moved out, photon noise scaled, same orbit fit
Also returns the chance that DPAC gave an acceleration solution (list used to find the stars). hwmock.py NPROC N -> data/dynamics/hw/mock.parquet"""
import sys, time, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import bhwide as B, bhmock as K, dcmock as M, bhallsky as H
from bhwide import C, fit
from concurrent.futures import ProcessPoolExecutor
D = "data/dynamics/vol/"


def one(z):
    sid, plx, G0, G, M1, jit, seed = z; g = np.random.default_rng(seed)
    try:
        M2 = np.exp(g.uniform(np.log(.5), np.log(1.4))); P = np.exp(g.uniform(np.log(3), np.log(40))); e = g.uniform(0, .93); m = M1 + M2; a = P ** (2 / 3) * M2 / m ** (2 / 3)
        o = dict(M1=M1, M2=M2, P0=P, e0=e, a0=a, ph0=g.uniform(0, 2 * np.pi), ci=g.uniform(-1, 1), om=g.uniform(0, 2 * np.pi), Om=g.uniform(0, 2 * np.pi), A0=M2 / m ** (2 / 3))
        b = C.load(sid); t, s, c = b.t.values, np.sin(b.th.values), np.cos(b.th.values); X = fit.design(b, 1); fl = 10 ** (.2 * (max(G, 13) - max(G0, 13))); sg = np.hypot(b.s.values * fl, jit)
        w = K.signal(o, t, s, c, plx) + plx * X[:, 2] + sg * g.standard_normal(len(t)); f = K.poly(t, s, c, w, sg, X[:, 2]); f["j9"] = np.median(sg) * np.sqrt(max(f["x9"] / (len(t) - 9) - 1, 0)); f["dl"] = (f["x5"] - f["x7"]) / 2
        if f["dl"] > 15: f.update(B.prof(t, s, c, w, b.s.values * fl, X, G, f["plx9"]))
        return dict(source_id=sid, plx=plx, G=G, **o, **f)
    except Exception as x: return dict(source_id=sid, err=repr(x)[:80])


if __name__ == "__main__":
    s = M.fgk(); g = np.random.default_rng(12); N = int(sys.argv[2]); Q = s[(s.sg < 8)]; J = Q.j5.values; o = np.argsort(Q.raw_g_mean_mag.values); qg = Q.raw_g_mean_mag.values[o]; J = J[o]; Z = []; t0 = time.time()
    for r in s.sample(N, random_state=3, replace=True).itertuples():
        d = 100 * (8 + 34.875 * g.uniform()) ** (1 / 3); G = r.MG + 5 * np.log10(d / 10); i = np.searchsorted(qg, G)
        if G < 16: Z.append((int(r.source_id), 1000 / d, r.raw_g_mean_mag, G, r.M1, float(J[np.clip(i + g.integers(-300, 301), 0, len(J) - 1)]), int(g.integers(1 << 40))))
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: R = list(ex.map(one, Z, chunksize=8))
    R = pd.DataFrame(R); R.to_parquet("data/dynamics/hw/mock.parquet"); print("done", len(R), "%.0fs" % (time.time() - t0), R.get("err", pd.Series(dtype=str)).notna().sum())
