"""Check of the epoch veto of the wide-binary test (epveto.py, epinj.py) with REAL known inner companions: spectroscopic orbits (SB9) of 2.5 to 100 yr within 100 pc (list of dcreal.py).
Real: Star.stats on the star's own epochs. Predicted: a companion with the published P, e, K1 and a random tilt (mass from K1, light of an ordinary dwarf) planted on the same scans with the noise recipe of epinj.py. wbreal.py"""
import sys, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import epveto as V, epinj as I
from concurrent.futures import ProcessPoolExecutor
CUT = dict(C2=(10.2, 27.5, 1.93), C3=(5.1, 21.0, 1.32)); D = V.D


def one(a):
    sid, G, P, e, K, M1, plx, Rq = a; z = V.Star(int(sid), G)
    if z.n < 20: return None
    g = np.random.default_rng(int(sid) % 2 ** 32); n = 300; ci = g.uniform(-1, 1, n); x = K / np.sqrt(1 - ci ** 2) * P ** (1 / 3) * np.sqrt(1 - e * e) / 29.785; q = np.linspace(.01, 1.05, 3000) * M1; m2 = np.interp(x, q / (M1 + q) ** (2 / 3), q); keep = x < (q / (M1 + q) ** (2 / 3)).max()
    if keep.sum() < 10: keep[:] = True
    f = I.LF(m2) / I.LF(M1); a_ = (M1 + m2) ** (1 / 3) * P ** (2 / 3) * np.abs(m2 / (M1 + m2) - f / (1 + f)); X, Y = I.xy(np.full(n, P), np.full(n, e), *(g.uniform(0, 2 * np.pi, n) for _ in range(2)), ci, g.uniform(0, 1, n), a_ * plx, z.t)
    rq = g.choice(Rq, n); T = z.stats(z.s * X + z.c * Y + g.standard_normal(X.shape) * z.e * rq[:, None]); R = z.stats(z.w); r = dict(source_id=sid, G=G, P=P, e=e, K=K, plx=plx, T7=R[0][0], TO=R[1][0], R=R[2][0], low=keep.mean())
    for lev, (a7, ao, ar) in CUT.items():
        r["real_" + lev] = not (R[0][0] <= a7 and R[1][0] <= ao and R[2][0] <= ar); r["pred_" + lev] = (~((T[0] <= a7) & (T[1] <= ao) & (T[2] <= ar)))[keep].mean()
        k = keep & (T[2] / rq < 1.4); r["predruwe_" + lev] = (~((T[0] <= a7) & (T[1] <= ao) & (T[2] <= ar)))[k].mean() if k.sum() > 10 else np.nan
    r["pred_ruwe"] = (T[2] / rq < 1.4)[keep].mean(); return r


if __name__ == "__main__":
    st = pd.read_parquet(D + "epstats.parquet"); q = st[(st.T7 < 6) & (st.TO < 20) & (st.R < 2)]; Q = {int(g): q.R[np.abs(q.G - g) < .75].values for g in range(5, 17)}; o = pd.read_parquet(D + "vol/dcreal.parquet")
    with ProcessPoolExecutor(3) as ex: d = pd.DataFrame([x for x in ex.map(one, [(int(r.source_id), r.Gg, r.P, r.e, r.K1, r.M1, r.plx, (lambda v: v if len(v) > 10 else q.R.values)(Q[int(np.clip(round(r.Gg), 5, 16))])) for r in o.itertuples()], chunksize=4) if x])
    d.to_parquet(D + "wbreal.parquet"); er = lambda p: np.sqrt((p * (1 - p)).sum())
    for lo, hi in ((2.5, 5), (5, 10), (10, 20), (20, 100), (2.5, 100)): k = d[d.P.between(lo, hi)]; print(f"P {lo} to {hi} yr, {len(k)} stars:", "; ".join(f"{l} real caught {k['real_' + l].sum()}, predicted {k['pred_' + l].sum():.1f} +- {er(k['pred_' + l]):.1f}" for l in CUT))
    c = pd.read_parquet(D + "vol/sum.parquet", columns=["source_id"]); print("missed by C2:", d[~d.real_C2][["source_id", "G", "P", "e", "K", "T7", "TO", "R", "pred_C2"]].round(2).to_string())
