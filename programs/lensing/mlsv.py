"""Likelihood-profiled visit noise: for each blend mode, sv (common error per visit, mas) is maximised separately with and without deflection.
mlsv.py ev|source_id ...  -> L1 - L0 = 2 ln(likelihood ratio) of theta_E, best parameters."""
import sys, os, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import ofit
GR = np.array([0., .1, .2, .3, .4, .5, .65, .8, 1., 1.3])
def masks(A, S):
    """Light-curve outlier masks and error scales from the most flexible model (free blend, deflection), shared by all models; no astrometric visit is ever dropped."""
    v, ph, og, ra, de = A; D = ofit.prep(ofit.visits(v, .2), ph, og, ra, de); m = dict(ofit.fit(D, S, 1, mode=0.)["masks"]); m["a"] = np.ones(len(D["W"]), bool); return m
def prof(A, S, mode, sg, grid=GR, m=None):
    best = None; q = None; v, ph, og, ra, de = A; m = m or masks(A, S)
    for sv in grid:
        D = ofit.prep(ofit.visits(v, sv), ph, og, ra, de)
        p = ofit.fit(D, (S if len(grid) < 4 or sv in (0., .3, .8) else S[::4]) + ([q] if q is not None else []), sg, m, mode=mode); q = p["q"]; L = p["chi2"] - 2 * np.log(D["W"]).sum()
        if best is None or L < best[0]: best = (L, sv, p, D)
    return best
def both(A, S, mode, m=None): m = m or masks(A, S); a, b = prof(A, S, mode, 1, m=m), prof(A, S, mode, 0, m=m); return dict(dL=b[0] - a[0], L1=a[0], sv1=a[1], sv0=b[1], **{k: a[2][k] for k in "chi2 co cg ca nA t0 tE u0 piE epiE thE ethE plx fs gs".split()}, M=a[2]["thE"] / 8.144 / a[2]["piE"])
def args(ev):
    import variants
    if str(ev).isdigit(): V = pd.read_parquet(R + "/data/allsky/cat/VariMicrolensing.parquet").set_index("source_id").loc[int(ev)]; t0 = V.paczynski1_tmax / 365.25 - 7.5; return variants.data(None, int(ev), False, True), ofit.starts(t0, V.paczynski1_te / 365.25, abs(V.paczynski1_u0))
    r = pd.read_parquet(R + "/data/ogle/targets.parquet").set_index("ev").loc[ev]; return variants.data(ev, int(r.source_id), True, True), ofit.starts(r.t, r.tE / 365.25, r.u0)
def job(ev):
    try: A, S = args(ev); k = masks(A, S); return [dict(ev=ev, mode=n, **both(A, S, m, k)) for n, m in (("VIM", 0.), ("none", 1.), ("lum", 3.))]
    except Exception as e: print(ev, repr(e)[:200]); return []
if __name__ == "__main__":
    import multiprocessing as mp
    pd.set_option("display.width", 260); pd.set_option("display.max_columns", 40); E = sys.argv[1:]
    with mp.get_context("spawn").Pool(min(4, len(E))) as p: d = pd.DataFrame(sum(p.map(job, E, 1), []))
    d.to_parquet(R + "/data/lensing/mlsv_last.parquet"); print(d.round(3).to_string())
