"""Independent test of the wide-binary orbits: the astrometric orbit alone predicts the radial-velocity curve (known distance, no free amplitude, only the sign).
rvcheck.py -> for each detection with epoch RVs: v = gamma + s * prediction; a true orbit of a dark or faint companion has |s| = 1, a false one s = 0."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, "."); sys.path.insert(0, "programs/clusters/src"); import wideana as W, bhscan as B, fitlib as F, nbmask as N, one
from gdr4 import epochs as E
def xy(t, P, e, ph):
    u = np.array([F.ecc_E(2 * np.pi * (x / P - ph), e) for x in t]); q = np.sqrt(1 - e * e); n = 2 * np.pi / P / (1 - e * np.cos(u)); return np.cos(u) - e, q * np.sin(u), -np.sin(u) * n, q * np.cos(u) * n
def orbits(g, D, P0):
    """Kepler solutions within delta chi2 (scaled) < 9 of the best, on a grid around the best fit. Yields (chi2, predict(t) in km/s)."""
    t, th, fw, y, se = B.prep(g); w = 1 / se ** 2; pl = (1 / D + B.ZP, B.EPLX); X = F.base(t, th, fw, 1); k = np.ones(len(t), bool)
    for _ in range(4):
        z = F.kfit(t[k], th[k], fw[k], y[k], w[k], *pl, [P0, P0 * 1.3, P0 * .8], pmax=40.); x, yy, _, _ = xy(t, z["P"], z["e"], z["ph"]); q = z["p"]
        r = (y - X @ q[:5] - x * (q[5] * np.cos(th) + q[6] * np.sin(th)) - yy * (q[7] * np.cos(th) + q[8] * np.sin(th))) / se; k2 = np.abs(r) < 4.5 * max(1, 1.4826 * np.median(np.abs(r)))
        if (k2 == k).all(): break
        k = k2
    s2 = max(1, z["chi2"] / (k.sum() - 12)); S = [(z["chi2"], z["P"], z["e"], z["ph"], q)]; rg = np.random.default_rng(1); c = np.array([np.log(z["P"]), z["e"], z["ph"]]); st = np.array([.02, .05, .02]); cur = z["chi2"]
    for j in range(4000):                                 # short Metropolis chain over (ln P, e, phase); linear parameters at their best
        n = c + st * rg.normal(size=3) * rg.choice([.3, 1, 3])
        if not (0 <= n[1] < .95 and np.log(.3) < n[0] < np.log(60)): continue
        ch, p, _ = F.kchi(t[k], th[k], fw[k], y[k], w[k], np.exp(n[0]), n[1], n[2], *pl)
        if np.log(rg.uniform()) < (cur - ch) / 2 / s2:
            c, cur = n, ch
            if j > 500 and j % 5 == 0: S.append((ch, np.exp(n[0]), n[1], n[2], p))
    return S, s2, z
def curve(s, D, tv):
    ch, P, e, ph, p = s; A, Bq, Fq, G = p[5:9] * D; _, _, dx, dy = xy(tv, P, e, ph)     # AU
    u, v = (A * A + Bq * Bq + Fq * Fq + G * G) / 2, A * G - Bq * Fq; a2 = u + np.sqrt(max(u * u - v * v, 0)); C = np.sqrt(max(a2 - A * A - Bq * Bq, 0)); H = np.sqrt(max(a2 - Fq * Fq - G * G, 0))
    if A * Fq + Bq * G > 0: H = -H                                      # C H = -(A F + B G)
    return 4.74047 * (C * dx + H * dy)
def rv(i):
    f = f"{E.CACHE}/EPOCH_PARAMETERS_RVS_SINGLE/{i}.parquet"
    if not os.path.exists(f): return None
    d = pd.read_parquet(f)
    if not len(d): return None
    ok = np.isfinite(d.radial_velocity.astype(float)) & d.rv_validity_flag.astype(str).str.lower().isin(["true", "t", "1", "1.0"]); d = d[ok]; return d if len(d) >= 5 else None
def check(i, g, D, P0):
    d = rv(i)
    if d is None: return None
    tv = (d.obs_time_rv.values.astype(float) + d.obs_time_bary_corr.values / 86400e9) / 365.25 - 7.5; v = d.radial_velocity.values.astype(float); e = np.hypot(d.radial_velocity_error.values.astype(float), .5)
    m = np.median(v); k = np.abs(v - m) < 5 * max(1.4826 * np.median(np.abs(v - m)), np.median(e)); tv, v, e = tv[k], v[k], e[k]; w = 1 / e ** 2
    c0 = (w * (v - (w * v).sum() / w.sum()) ** 2).sum(); S, s2, z = orbits(g, D, P0); best = (np.inf,); fs = []; mn = min(x[0] for x in S)
    for s in S:
        if (s[0] - mn) / s2 > 9: continue
        p = curve(s, D, tv); p = p - (w * p).sum() / w.sum(); a = (w * p * v).sum() / max((w * p * p).sum(), 1e-9); ea = 1 / np.sqrt((w * p * p).sum()); fs.append((a, ea))
        for sg in (1, -1):                               # amplitude fixed to the prediction
            r = v - sg * p; ch = (w * (r - (w * r).sum() / w.sum()) ** 2).sum() + (s[0] - mn) / s2
            if ch < best[0]: best = (ch, s[1], s[2], a, ea, np.ptp(p) / 2)
    return dict(source_id=i, nrv=len(v), erv=np.median(e), c0=c0, cfix=best[0], P=best[1], e=best[2], s=best[3], es=best[4], Kpred=best[5], P0=P0, sols=len(fs))
if __name__ == "__main__":
    import compare as C, glob
    if len(sys.argv) > 1: d = C.load()[1]
    else: d = W.load(); d = d[d.pmok & ~d.rvbad & (d.cluster != "2MASS-GC01")]
    q = d[(d.kind == "data") & d.det].drop_duplicates("source_id").set_index("source_id"); q = q[[rv(i) is not None for i in q.index]]; R = []
    if len(sys.argv) > 1: ep = pd.concat([e[e.source_id.isin(q.index)] for e in map(pd.read_parquet, glob.glob("data/clusters/ep/field/*.parquet"))])
    else: ep = one.epochs(list(q.index))
    for i, g in ep.groupby("source_id"):
        g = g.sort_values("t"); g = g if q.cluster[i] == "FIELD" else g[~N.hit(N.neigh(q.cluster[i], i), g.th.values)]; r = check(i, g, q.D[i], q.P[i])
        if r: R.append({**r, "cluster": q.cluster[i], "G": q.phot_g_mean_mag[i],  "T7": q.T7[i], "To": q.To[i]})
    R = pd.DataFrame(R); R["dchi"] = R.c0 - R.cfix; R.to_csv("data/clusters/rvcheck%s.csv" % ("_field" if len(sys.argv) > 1 else ""), index=False); pd.set_option("display.width", 250); print(R.sort_values("dchi", ascending=False).round(2).to_string())
