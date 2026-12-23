"""10,000 unrelated quasar pairs made of real Gaia G light curves, sampled at the visits of J1528+3637 with its measured errors: how often do they look like one source?"""
import sys, os; sys.path[:0] = [".", "programs/lensing"]; import numpy as np, pandas as pd
l = pd.read_csv(sys.argv[1] if len(sys.argv) > 1 else "data/lensing/qso/j1528_pair_lc.csv"); S = set(pd.read_parquet("data/lensing/qso/S.parquet", columns=["source_id"]).source_id); d = "data/cache/epoch/EPOCH_PHOTOMETRY/"; C = []; from gdr4.epochs import _arr
F = [f for f in os.listdir(d) if f[:-8].isdigit() and int(f[:-8]) in S and int(f[:-8]) != 1375260416649354240]; print("quasars with epoch photometry", len(F))
import pyarrow.parquet as pq; print([c for c in pq.read_schema(d + F[0]).names][:14])
for f in F:
    q = pd.read_parquet(d + f)
    if len(q) == 0: continue
    c = {k.lower(): k for k in q.columns}
    if "g_transit_time" in c: t, m = q[c["g_transit_time"]], q[c["g_transit_mag"]]
    else: k = q[q.band == "G"] if "band" in q else q; t, m = k[[x for x in q.columns if "time" in x][0]], k[[x for x in q.columns if "mag" in x][0]]
    if len(q) < 5 and isinstance(t.iloc[0], str): t, m = _arr(t.iloc[0]), _arr(m.iloc[0])
    t, m = np.asarray(t, float), np.asarray(m, float); k = np.isfinite(t) & np.isfinite(m); t, m = t[k], m[k]
    if len(t) < 15: continue
    if t.max() > 1e10: t = t / (365.25 * 86400e9) - 7.5
    else: t = (t - (2457936.875 - 2455197.5)) / 365.25
    o = np.argsort(t); t, m = t[o], m[o]; k = np.abs(m - np.median(m)) < 1.5; t, m = t[k], m[k]; g = np.round(t * 40) / 40; u = np.unique(g); mm = np.array([np.median(m[g == x]) for x in u]); C.append(np.exp(-.921 * (np.interp(l.t, u, mm) - np.median(mm))))
C = np.array(C); print("usable", len(C), "rms", np.round(np.percentile(C.std(1), [10, 50, 90]), 3)); rng = np.random.default_rng(3); f1, f2 = l.F1.median(), l.F2.median(); e1, e2, c = l.e1.values, l.e2.values, l.c.values; rho = c / e1 / e2
def stat(F1, F2):
    a, b = np.median(F1), np.median(F2); l1, l2 = np.log(np.maximum(F1, .02 * a) / a), np.log(np.maximum(F2, .02 * b) / b); R = l2 - l1; eR = np.sqrt(np.maximum((e1 / a) ** 2 + (e2 / b) ** 2 - 2 * c / a / b, 1e-9)); w = eR ** -2; q = np.clip((R - (R * w).sum() / w.sum()) / eR, -5, 5); return (q ** 2).sum() / (len(q) - 1), np.corrcoef(l1, l2)[0, 1], l1.std(), l2.std()
real = stat(l.F1.values, l.F2.values); print(sys.argv[1:], "chi2 of the ratio %.2f, correlation %.2f, rms %.2f %.2f" % real)
def noise(): x, y = rng.normal(size=(2, len(l))); return e1 * x, e2 * (rho * x + np.sqrt(1 - rho ** 2) * y)
v = C.std(1); O = {"any two quasars": np.arange(len(C)), "two quasars that both vary by 0.15 or more": np.flatnonzero(v > .15)}
for n, I in O.items():
    R = []
    for _ in range(10000): i, j = rng.choice(I, 2, replace=False); a, b = noise(); R.append(stat(f1 * C[i] + a, f2 * C[j] + b))
    R = np.array(R); ok = (R[:, 0] <= real[0]) & (R[:, 1] >= real[1]); print(f"{n} ({len(I)} curves): ratio as steady {(R[:, 0] <= real[0]).mean():.4f}, correlation as high {(R[:, 1] >= real[1]).mean():.4f}, both {ok.mean():.4f} ({ok.sum()} of 10000); smallest chi2 {R[:, 0].min():.2f}, highest correlation {R[:, 1].max():.2f}")
R = []
for _ in range(10000): i = rng.choice(O["two quasars that both vary by 0.15 or more"]); a, b = noise(); R.append(stat(f1 * C[i] + a, f2 * C[i] + b))
R = np.array(R); print("one lensed quasar: chi2 median %.2f, 95%% %.2f, correlation 5%% to 95%% %.2f %.2f" % (np.median(R[:, 0]), np.quantile(R[:, 0], .95), *np.quantile(R[:, 1], [.05, .95])))
