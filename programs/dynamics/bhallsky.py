"""All-sky limit on wide black holes from the DPAC acceleration stars (bhwide.py: 24,527 selected, 22,417 fitted, none with A_min > 1).
For parent stars from random sky tiles (bhparent.py): inject a 3 to 30 Msun dark companion, P log-uniform 5 to 100 yr, on the scan geometry of a real star with errors scaled to the parent's magnitude;
apply (1) the chance that DPAC gives an acceleration solution, measured on the 100 pc stars I fitted myself against residual jitter and acceleration, (2) the bhwide selection, (3) the same orbit fit and cuts.
bhallsky.py NPROC N -> bhw/allsky.parquet"""
import sys, glob, os, time, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import bhwide as B, bhmock as K, mlr
from bhwide import C, fit
from concurrent.futures import ProcessPoolExecutor
D = B.D; AB, JB = [0, .1, .3, 1, 3, 1e9], [-1, .05, .1, .2, .5, 1e9]


def dpac():
    """P(DPAC acceleration solution | my 9-parameter acceleration [mas/yr2], jitter left after 9 parameters [mas]) from accelerating stars within 100 pc"""
    q = pd.read_parquet(C.ROOT + "/data/dynamics/nssbulk/NssAccelerationAstro.parquet", columns=["source_id"]); r = pd.read_parquet(C.ROOT + "/data/dynamics/vol/sum.parquet"); r = r[r.sg > 15]; r["a9"] = np.hypot(r.a9x, r.a9y); r["acc"] = r.source_id.isin(q.source_id)
    i, j = np.digitize(r.a9, AB) - 1, np.digitize(r.j9, JB) - 1; n = np.zeros((5, 5)); k = n.copy(); np.add.at(n, (i, j), 1); np.add.at(k, (i, j), r.acc.values); return (k + .5 * k.sum(0) / n.sum(0)) / (n + .5), n


def parent():
    """giants and dwarfs with a mass guess; white dwarfs and the hot stars above the A_min cut's reach are left out"""
    p = pd.read_parquet(D + "parent.parquet"); p["MG"] = p.phot_g_mean_mag + 5 * np.log10(p.parallax / 100); p = p[p.bp_rp.notna() & (p.MG < 3.2 * p.bp_rp + 9.5)]; g = (p.MG < 3.8) & (p.bp_rp > .95); p["cls"] = np.where(g, "giant", np.where(p.MG < 3, "early", np.where(p.MG < 8.2, "FGK", "M"))); p["M1"] = np.where(g, 1.3, mlr.mass(p.MG.clip(1, 15).values)); return p


def one(z):
    sid, G, plx, M1, cls, seed = z; g = np.random.default_rng(seed)
    try:
        b = C.load(sid); t, s, c = b.t.values, np.sin(b.th.values), np.cos(b.th.values); X = fit.design(b, 1); M2 = np.exp(g.uniform(np.log(3), np.log(30))); P = np.exp(g.uniform(np.log(5), np.log(100))); e = min(np.sqrt(g.uniform(0, .81)), .9); M = M1 + M2; a = P ** (2 / 3) * M2 / M ** (2 / 3)
        o = dict(M1=M1, M2=M2, P0=P, e0=e, a0=a, ph0=g.uniform(0, 2 * np.pi), ci=g.uniform(-1, 1), om=g.uniform(0, 2 * np.pi), Om=g.uniform(0, 2 * np.pi), A0=M2 / M ** (2 / 3)); fl = 10 ** (.2 * (max(G, 13) - 13)); jit = .012 if G < 13 else .02; sg = np.hypot(b.s.values * fl, jit)   # photon noise beyond G 13
        w = K.signal(o, t, s, c, plx) + plx * X[:, 2] + sg * g.standard_normal(len(t)); f = K.poly(t, s, c, w, sg, X[:, 2]); f["aau"] = f["a"] / f["plx9"]; f["F"] = f["aau"] * (2 * np.pi * f["a"] / max(f["j"], 2 * f["ej"])) ** (4 / 3) / K.KM; f["j9"] = np.median(sg) * np.sqrt(max(f["x9"] / (len(t) - 9) - 1, 0)); f["sel"] = f["a"] > 5 * f["ea"] and f["aau"] > .3 and f["F"] > 1 and f["plx9"] > 0
        if f["sel"] and f["j9"] < .5: f.update(B.prof(t, s, c, w, b.s.values * fl, X, 12., f["plx9"]))
        return dict(source_id=sid, G=G, plx=plx, cls=cls, **o, **f)
    except Exception as x: return dict(source_id=sid, cls=cls, err=repr(x)[:80])


if __name__ == "__main__":
    p = parent(); print((p.groupby("cls").weight.sum() / 1e6).round(2).to_dict(), "million parents"); T, n = dpac(); print(T.round(2)); print(n); g = np.random.default_rng(3)
    s = pd.read_parquet(C.ROOT + "/data/dynamics/vol/sum.parquet"); s = s[(s.n >= 25) & s.raw_g_mean_mag.between(10.5, 13)].source_id.values; Z = [(int(g.choice(s)), r.phot_g_mean_mag, r.parallax, r.M1, r.cls, int(g.integers(1 << 40))) for r in p.sample(int(sys.argv[2]), replace=True, random_state=5).itertuples()]; t0 = time.time(); R = []
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for i, u in enumerate(ex.map(one, Z, chunksize=8)):
            R.append(u)
            if i % 2000 == 1999: pd.DataFrame(R).to_parquet(D + "allsky.parquet"); print(i + 1, "%.0fs" % (time.time() - t0), flush=True)
    pd.DataFrame(R).to_parquet(D + "allsky.parquet"); print("done", len(R), "%.0fs" % (time.time() - t0))
