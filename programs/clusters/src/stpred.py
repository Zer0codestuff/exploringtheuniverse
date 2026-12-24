"""Round 10: what the models predict in three directions, measured as in the data: velocities at the track distance (so depth is included), quadratic tracks, same window on the sky."""
import sys, glob, os, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); import ststream as S; R = []
WIN = {"C-19": (-10, 38, 5), "Indus": (-8, 10, 1), "Jhelum": (-13, 15, 1), "ATLAS": (-12, 12, 1)}; LIM = 45.
for f in sorted(glob.glob(S.O + "sim/*.npz")):
    n, c, s = os.path.basename(f)[:-4].rsplit("_", 2); f1, f2, d, m1, m2, v = np.load(f)["o"].astype(float); a, b, w = WIN[n]; Rm = S.rot(n); i = (f1 > a) & (f1 < b) & (np.abs(f2) < 12) & (d < 40)
    if i.sum() < 60: R.append((n, c, s, i.sum())); continue
    x = (f1 - (a + b) / 2) / 15; k = i.copy(); q = lambda y, k, o=2: np.polyval(np.polyfit(x[k], y[k], o), x)
    for _ in range(8): r = f2 - q(f2, k); k = i & (np.abs(r) < w)
    wd = 1.4826 * np.median(np.abs(r[k] - np.median(r[k])))
    dt = q(d, k, 1); sx = S.sun(f1, f2, Rm); al, ac = S.K * dt * m1 + sx[0], S.K * dt * m2 + sx[1]; at, ct = S.K * d * m1 + sx[0], S.K * d * m2 + sx[1]; g = k & (np.abs(v - np.median(v[k])) < 80)
    for _ in range(6): Y = [y - q(y, g) for y in (v, al, ac, at, ct)]; g = k & (np.abs(Y[0]) < LIM) & (np.abs(Y[1]) < 2 * LIM) & (np.abs(Y[2]) < LIM)
    if g.sum() < 40: R.append((n, c, s, g.sum())); continue
    th = np.arctan2(np.mean((ac - sx[1])[g]), np.mean((al - sx[0])[g])); fr = -np.sin(th) * Y[1] + np.cos(th) * Y[2]; rs = lambda y: np.std(y[g][np.abs(y[g]) < 4 * 1.4826 * np.median(np.abs(y[g]))]); R.append((n, c, s, g.sum(), rs(Y[0]), rs(Y[1]), rs(Y[2]), rs(fr), rs(Y[4]), np.degrees(th), wd, 100 * np.std((d / dt - 1)[g]), np.corrcoef(Y[0][g], Y[1][g])[0, 1], np.corrcoef(Y[0][g], Y[2][g])[0, 1], np.corrcoef(Y[0][g], (d / dt - 1)[g])[0, 1], np.corrcoef(Y[1][g], (d / dt - 1)[g])[0, 1]))
R = pd.DataFrame(R, columns="stream case seed n sight along across free across_true theta width depth cVa cVc cVd cad".split()); R.to_csv(S.O + "pred.csv", index=False)
print(R[R.sight.notna()].groupby(["stream", "case"])[["n", "sight", "along", "across", "free", "across_true", "width", "depth", "cVa", "cVc", "cVd", "cad"]].agg(["median"]).droplevel(1, 1).round(1).assign(streams=R[R.sight.notna()].groupby(["stream", "case"]).size(), lost=R[R.sight.isna()].groupby(["stream", "case"]).size()).to_string())
z = R[R.sight.notna()]; print("ratio across/sight and free/sight, 5 50 95 percent:"); print(z.assign(a=z.across / z.sight, f=z.free / z.sight).groupby("case")[["a", "f"]].quantile([.05, .5, .95]).unstack().round(2).to_string())
