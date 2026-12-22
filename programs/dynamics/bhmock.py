"""Injections for bhwide.py: Kepler orbits of a chosen companion put on the scan geometry and noise of real single stars of the selected magnitudes.
kind: bh (5 to 20 Msun dark), ns (1.4 to 2 dark), wd (0.5 to 1.3 dark), ms (0.1 to 1 of M1, light L ~ M^4), tr (close pair as companion, up to 2 M1). Returns catalogue-like a, j, F and the bhwide fit."""
import bhwide as B, numpy as np, pandas as pd, sys, glob, os, time
from bhwide import C, fit, ecc_anom
KM = 4 * np.pi ** 2


def draw(g, kind, plx, Pr=(5, 100)):
    M1 = g.choice([.7, .9, 1.1, 1.4]) * g.uniform(.9, 1.1); F = 0.
    if kind == "bh": M2 = np.exp(g.uniform(np.log(5), np.log(20)))
    elif kind == "ns": M2 = g.uniform(1.2, 2.)
    elif kind == "wd": M2 = g.uniform(.5, 1.3)
    elif kind == "ms": M2 = M1 * g.uniform(.1, 1); F = (M2 / M1) ** 4
    else: q1, q2 = np.sort(g.uniform(.1, 1, 2)); M2 = M1 * (q1 + q2); F = q1 ** 4 + q2 ** 4
    P = np.exp(g.uniform(*np.log(Pr))); e = np.sqrt(g.uniform(0, .9)) if kind != "bh" else g.uniform(0, .9); M = M1 + M2; a = M ** (1 / 3) * P ** (2 / 3) * (M2 / M - F / (1 + F))
    return dict(M1=M1, M2=M2, Fl=F, P0=P, e0=e, a0=a, ph0=g.uniform(0, 2 * np.pi), ci=g.uniform(-1, 1), om=g.uniform(0, 2 * np.pi), Om=g.uniform(0, 2 * np.pi), A0=a / P ** (2 / 3))


def signal(o, t, s, c, plx):
    E = np.array([ecc_anom(2 * np.pi * x / o["P0"] + o["ph0"], o["e0"]) for x in t]); X, Y = np.cos(E) - o["e0"], np.sqrt(1 - o["e0"] ** 2) * np.sin(E); a = o["a0"] * plx; cw, sw, cO, sO, ci = np.cos(o["om"]), np.sin(o["om"]), np.cos(o["Om"]), np.sin(o["Om"]), o["ci"]
    N = a * ((cw * cO - sw * sO * ci) * X + (-sw * cO - cw * sO * ci) * Y); Ea = a * ((cw * sO + sw * cO * ci) * X + (-sw * sO + cw * cO * ci) * Y); return c * N + s * Ea


def poly(t, s, c, w, e, fw):
    """9-parameter fit, returns a, ea, j, ej (mas/yr2, mas/yr3) and chi2 of 5, 7, 9 parameters"""
    cols = [s, c, s * t, c * t, fw, s * t * t / 2, c * t * t / 2, s * t ** 3 / 6, c * t ** 3 / 6]; X = np.array(cols).T / e[:, None]; y = w / e; x2 = []
    for k in (5, 7, 9): p, *_ = np.linalg.lstsq(X[:, :k], y, rcond=None); d = y - X[:, :k] @ p; x2.append(d @ d)
    co = np.linalg.inv(X.T @ X); return dict(a=np.hypot(p[5], p[6]), ea=np.sqrt(co[5, 5] + co[6, 6]), j=np.hypot(p[7], p[8]), ej=np.sqrt(co[7, 7] + co[8, 8]), x5=x2[0], x7=x2[1], x9=x2[2], plx9=p[4])


def one(z):
    sid, kind, plx, seed, full = z; g = np.random.default_rng(seed)
    try:
        b = C.load(sid); t, s, c = b.t.values, np.sin(b.th.values), np.cos(b.th.values); sg = np.hypot(b.s.values, .012 if np.median(b.s) < .06 else .03); o = draw(g, kind, plx); X = B.fit.design(b, 1); w = signal(o, t, s, c, plx) + plx * X[:, 2] + sg * g.standard_normal(len(t)); f = poly(t, s, c, w, sg, X[:, 2]); f["aau"] = f["a"] / f["plx9"]; f["F"] = f["aau"] * (2 * np.pi * f["a"] / max(f["j"], 2 * f["ej"])) ** (4 / 3) / KM; f["selv"] = (f["x5"] - f["x9"]) / 2 > 15 and f["aau"] > .1 and f["F"] > .7; f["sel"] = f["a"] > 5 * f["ea"] and f["aau"] > .3 and f["F"] > 1
        if full == 2 or full == 3 and f["selv"] or full == 1 and f["sel"]: f.update(B.prof(t, s, c, w, b.s.values, X, 12., f["plx9"]))
        return dict(source_id=sid, kind=kind, plx=plx, **o, **f)
    except Exception as e: return dict(source_id=sid, kind=kind, err=repr(e)[:80])


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    np0, N, full, kinds, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4].split(","), sys.argv[5]; g = np.random.default_rng(5); PX = tuple(map(float, sys.argv[6].split(","))) if len(sys.argv) > 6 else (.5, 10.)
    f = sorted(glob.glob(C.RAW + "/*.parquet")); ids = [int(os.path.basename(x)[:-8]) for x in g.choice(f, 3000, replace=False)]; Z = [(ids[g.integers(len(ids))], k, np.exp(g.uniform(*np.log(PX))), int(g.integers(1 << 40)), full) for k in kinds for _ in range(N)]; t0 = time.time()
    with ProcessPoolExecutor(np0) as ex: q = pd.DataFrame(list(ex.map(one, Z, chunksize=8)))
    q.to_parquet(B.D + out + ".parquet"); print(len(q), "%.0fs" % (time.time() - t0))
    for k, d in q.groupby("kind"): print(k, len(d), "sel", d.sel.mean().round(3), "Amin>1 of sel", (d.Amin > 1)[d.sel == True].mean().round(3) if "Amin" in d else "", "n_sel", (d.sel == True).sum())
