"""B1: field over cluster ratio against exposure X for each run of b1mc.py, in the three astrometric period bins and below 146 d; start = field distribution (log-flat in P above 0.4 yr, measured fall below)."""
import sys, glob, numpy as np, pandas as pd
def f0(P): return np.interp(np.log(P), np.log([.055, .16, .4, .8, 4, 200]), [.12, .35, .8, 1, 1, .85])      # relative field rate per dex (velocities 20-60, 60-146, 146-500 d, then flat)
B = [(.055, .4), (.4, 2.2), (2.2, 4.5), (4.5, 13), (13, 30)]
def read(fn, X):
    d = pd.read_parquet(fn); d["P"] = np.sqrt(d.a ** 3 / (.8 + d.m2)); i0 = d[d.X == 0].drop_duplicates("i").set_index("i"); w = f0(i0.P0.values); ini = np.array([w[(i0.P0 >= a) & (i0.P0 < b)].sum() for a, b in B]); N = int(d.N.max()); O = []
    for x in X:
        s = d[d.X <= x].drop_duplicates("i", keep="last").set_index("i").loc[i0.index]; v = s.P.notna() & (s.m2 < 1.5); fin = np.array([w[(v & (s.P >= a) & (s.P < b)).values].sum() for a, b in B]); al = w[(v & s.P.between(.4, 13)).values].sum(); O.append([ini[1:4].sum() / max(al, .5), *(ini / np.maximum(fin, .5)), (s.code == 3).mean(), ((s.code == 2)).mean(), (s.m2 != s.m20).mean()])
    return np.array(O), N
if __name__ == "__main__":
    X = np.array([1e12, 1e13, 3e13, 1e14, 2e14, 3e14, 5e14, 7e14, 1e15])
    for f in sorted(glob.glob("data/clusters/b1/s*.parquet"), key=lambda s: float(s.split("/s")[-1].split("_")[0])):
        O, N = read(f, X); print(f.split("/")[-1], "N", N); print("   X       R(.4-13yr) | R(20-146d) R(.4-2.2) R(2.2-4.5) R(4.5-13) R(13-30) | ionised thrown-out exchanged")
        for x, o in zip(X, O): print(f"   {x:.0e}  " + " ".join(f"{k:7.2f}" for k in o))
