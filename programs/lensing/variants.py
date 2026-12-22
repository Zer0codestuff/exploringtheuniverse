"""Blend variants for chosen OGLE events: variants.py ev [ev ...]"""
import sys, os, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import ofit, faint, oall
def data(ev, sid, use_ogle=True, raw=False):
    v, ra, de, bad = faint.astro(sid); og = ofit.lc(ev) if use_ogle else (np.empty(0),) * 3; x = oall.gphot(sid); x = x[~x.tid.isin(bad)]; ph = (x.t.values.astype(float), x.m.values.astype(float), x.e.values.astype(float)); return (v, ph, og, ra, de) if raw else ofit.prep(v, ph, og, ra, de)
def run(ev):
    """ev: OGLE event name, or a Gaia source_id for a Gaia-only fit started from the DR4 microlensing table."""
    if ev.isdigit():
        V = pd.read_parquet(R + "/data/allsky/cat/VariMicrolensing.parquet").set_index("source_id").loc[int(ev)]; A = data(None, int(ev), False, True); t0 = V.paczynski1_tmax / 365.25 - 7.5; S = ofit.starts(t0, V.paczynski1_te / 365.25, abs(V.paczynski1_u0)) + ofit.starts(t0, V.paczynski0_te / 365.25, abs(V.paczynski0_u0))
    else: T = pd.read_parquet(R + "/data/ogle/targets.parquet").set_index("ev"); r = T.loc[ev]; A = data(ev, int(r.source_id), True, True); S = ofit.starts(r.t, r.tE / 365.25, r.u0)
    L = []; D, base, sv = ofit.fitv(*A, S)
    for nm, mode in (("free blend + VIM", 0.), ("no blend", 1.), ("blend at source", 2.), ("luminous lens", 3.)):
        for sg in (1, 0): p = ofit.fit(D, S + [base["q"]], sg, base["masks"], mode=mode); L.append(dict(ev=ev, model=nm, sg=sg, sv=sv, **{k: p[k] for k in ("chi2", "co", "cg", "ca", "t0", "tE", "etE", "u0", "phi", "piE", "epiE", "thE", "ethE", "plx", "fs", "gs", "nO", "nG", "nA")}, M=p["thE"] / 8.144 / p["piE"], DL=1 / (p["thE"] * p["piE"] + max(p["plx"], .1))))
    return L
if __name__ == "__main__": pd.set_option("display.width", 250); print(pd.DataFrame(sum([run(e) for e in sys.argv[1:]], [])).round(3).to_string())
