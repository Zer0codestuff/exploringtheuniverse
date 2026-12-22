"""Eclipse timing from TESS light curves. etv.lcs(sid, ra, dec) downloads one light curve per sector (SPOC 2 min, TESS-SPOC, QLP); etv.timing(...) gives one eclipse-time shift per sector [s]
usage: etv.py ids.csv [threads]   (needs columns source_id, ra, dec, pin)  -> data/planets/eb/etv/<sid>.csv"""
import os, sys, io, time, re, requests, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
from astropy.io import fits; from concurrent.futures import ThreadPoolExecutor
D = "data/planets/eb/"; LC = D + "lc/"; OUT = D + "etv/"
for x in (LC, OUT): os.makedirs(x, exist_ok=True)
S = requests.Session(); S.headers["User-Agent"] = "python-requests"
def products(ra, dec, rad=.004):
    q = {"service": "Mast.Caom.Filtered.Position", "format": "json", "params": {"columns": "obs_collection,provenance_name,target_name,sequence_number,t_exptime,distance,dataURL", "filters": [{"paramName": "dataproduct_type", "values": ["timeseries"]}, {"paramName": "obs_collection", "values": ["TESS", "HLSP"]}, {"paramName": "provenance_name", "values": ["SPOC", "TESS-SPOC", "QLP"]}], "position": f"{ra}, {dec}, {rad}"}, "pagesize": 2000, "page": 1}
    import json
    for k in range(5):
        try:
            r = S.post("https://mast.stsci.edu/api/v0/invoke", data={"request": json.dumps(q)}, timeout=180).json()
            if r["status"] in ("COMPLETE", "SUCCESS"): return pd.DataFrame(r["data"])
        except Exception as e: err = e
        time.sleep(3 * 2 ** k)
    raise IOError(ra)
def lcs(sid, ra, dec):
    p = f"{LC}{sid}.parquet"
    if os.path.exists(p): return pd.read_parquet(p)
    d = products(ra, dec); L = []
    if len(d):
        d = d[d.dataURL.astype(str).str.endswith((".fits",))]; d["o"] = d.provenance_name.map({"SPOC": 0, "TESS-SPOC": 1, "QLP": 2}); d = d[~d.dataURL.str.contains("fast")].sort_values(["distance", "o"])
        if len(d): d = d[(d.target_name == d.target_name.iloc[0]) | (d.distance < 1)]
        for sec, g in d.sort_values(["o", "distance"]).groupby("sequence_number"):
            for u in g.dataURL:
                try:
                    b = S.get("https://mast.stsci.edu/api/v0.1/Download/file", params={"uri": u}, timeout=180).content; h = fits.open(io.BytesIO(b)); x = h[1].data; nm = x.names
                    f = x["PDCSAP_FLUX"] if "PDCSAP_FLUX" in nm else x["SAP_FLUX"]; f = np.asarray(f, float); s = np.asarray(x["SAP_FLUX"], float); q = np.asarray(x["QUALITY"]); t = np.asarray(x["TIME"], float); f = f if np.isfinite(f).sum() > .5 * len(f) else s
                    k = np.isfinite(t + f) & ((q & 4095 if "qlp" in u else q) == 0); med = np.nanmedian(f[k]); L.append(pd.DataFrame(dict(sec=int(sec), t=t[k], f=f[k] / med, src=u.split("/")[1] if "HLSP" in u else "spoc", exp=float(g[g.dataURL == u].t_exptime.iloc[0])))); break
                except Exception: continue
    r = pd.concat(L, ignore_index=True) if L else pd.DataFrame(dict(sec=[], t=[], f=[], src=[], exp=[])); r.to_parquet(p); return r
def fold_fit(t, f, P, nh):
    ph = 2 * np.pi * t / P; return np.column_stack([np.ones_like(t)] + [fn(k * ph) for k in range(1, nh + 1) for fn in (np.cos, np.sin)])
def timing(d, P, nh=None, chunk=14.):
    """template (harmonics) from all sectors, iterated with the per-chunk shifts taken out; returns chunks: t, dt[s], err[s], amp"""
    d = d[np.isfinite(d.f)].copy()
    if P > .6 and (d.exp < 500).any():      # bin fast cadences to 10 min: harmonics up to nh need no more
        q = d.exp < 500; z = d[q].assign(b=np.floor(d.t[q] * 144)); z = z.groupby(["sec", "b"]).agg(t=("t", "mean"), f=("f", "mean"), src=("src", "first")).reset_index().drop(columns="b").assign(exp=600.); d = pd.concat([d[~q], z]).sort_values("t", ignore_index=True)
    d["c"] = d.sec * 10 + d.groupby("sec").t.transform(lambda x: np.minimum((x - x.min()) // chunk, 1)); G = [g for _, g in d.groupby("c") if len(g) > 60 and g.t.max() - g.t.min() > 1.2 * P]
    if len(G) < 2: return None, P, None
    nh = nh or (8 if P < 1 else 16 if P < 3 else 30)
    exp = d.exp.values / 86400; Y = []
    for g in G:   # detrend and clip
        t, f = g.t.values, g.f.values; X = np.column_stack([fold_fit(t, f, P, nh), np.vander((t - t.mean()) / 14, 5)[:, :-1]]); w = np.ones(len(t), bool)
        for _ in range(4): c = np.linalg.lstsq(X[w], f[w], rcond=None)[0]; r = f - X @ c; s = 1.4826 * np.median(abs(r[w])); w = abs(r) < 5 * s
        Y.append((t[w], (f - X[:, -4:] @ c[-4:])[w], s, g.exp.iloc[0] / 86400, g.sec.iloc[0], g.src.iloc[0], c[:-4]))
    tm = np.array([y[0].mean() for y in Y]); t0 = tm.mean(); kk = np.arange(1, nh + 1); f0 = 1 / P
    # coherent frequency: complex amplitudes of harmonics 1 to 4 of every chunk against the starting period, scanned over a frequency offset
    H = min(4, nh); C = np.zeros((len(Y), H), complex)
    for j, y in enumerate(Y):
        X = fold_fit(y[0] - t0, None, P, nh); q = np.linalg.lstsq(X, y[1], rcond=None)[0]; C[j] = q[1:2 * H + 1:2] - 1j * q[2:2 * H + 2:2]      # f = Re sum C exp(i k w (t - t0))
    span = tm.max() - tm.min(); df = np.arange(-.25 / 14, .25 / 14, .04 / span); pw = sum(abs((C[:, h, None] * np.exp(-2j * np.pi * (h + 1) * np.outer(tm - t0, df))).sum(0)) ** 2 for h in range(H)); f1 = f0 + df[pw.argmax()]; P = 1 / f1
    coh = pw.max() / sum((abs(C[:, h]).sum()) ** 2 for h in range(H)); sh = np.zeros(len(Y))
    for it in range(6):
        A = np.zeros((2 * nh + 1,) * 2); B = np.zeros(2 * nh + 1)
        for y, s0 in zip(Y, sh):
            X = fold_fit(y[0] - t0 - s0, None, P, nh) * np.r_[1, np.repeat(np.sinc(kk * y[3] / P), 2)]; A += X.T @ X / y[2] ** 2; B += X.T @ y[1] / y[2] ** 2
        c = np.linalg.solve(A + 1e-9 * np.eye(len(B)) * A[0, 0], B); new = []; er = []
        for y, s0 in zip(Y, sh):
            x = s0; sc = np.sinc(kk * y[3] / P); w = 2 * np.pi * kk / P
            for _ in range(5):
                ph = 2 * np.pi * (y[0] - t0 - x)[:, None] * kk / P; cs, sn = np.cos(ph), np.sin(ph); m = cs @ (c[1::2] * sc) + sn @ (c[2::2] * sc); dm = cs @ (c[2::2] * w * sc) - sn @ (c[1::2] * w * sc)   # dm/dt
                Q = np.column_stack([m, -dm, np.ones(len(m))]); q = np.linalg.lstsq(Q, y[1], rcond=None)[0]; r = y[1] - Q @ q; x += np.clip(q[1] / q[0], -.05 * P, .05 * P)
            V = np.linalg.inv(Q.T @ Q) * (r @ r) / max(len(r) - 3, 1); new.append(x); er.append(np.sqrt(V[1, 1]) / q[0])
        new, er = np.array(new), np.array(er); done = np.abs(new - sh - np.median(new - sh)).max() < 2e-6; sh = new - np.median(new)
        if done: break
    if len(tm) > 2: L = np.polyfit(tm - t0, sh, 1, w=1 / np.maximum(er, 5e-5)); sh = sh - np.polyval(L, tm - t0); P = P * (1 + L[0])
    return pd.DataFrame(dict(t=tm, dt=sh * 86400, err=er * 86400, sec=[y[4] for y in Y], src=[y[5] for y in Y], rms=[y[2] for y in Y], coh=coh)), P, c
def eclipses(d, P):
    """detached binaries: every eclipse by itself (ecl.mid), primary and secondary with their own zero point"""
    import ecl; from scipy.ndimage import median_filter
    y = []
    for _, g in d.sort_values("t").groupby("sec"): n = max(int(1. / np.median(np.diff(g.t))) | 1, 5); f = g.f / median_filter(g.f.values, n, mode="nearest"); y.append(g.assign(f=f)[f < 1 + 6 * 1.48 * np.median(abs(f - 1))])
    d = pd.concat(y, ignore_index=True); T = np.ptp(d.t); best = None        # period refined on the depth of the folded minimum
    for p in P * (1 + np.linspace(-1, 1, 201) * .3 / T):
        v = pd.Series(d.f.values).groupby(np.floor((d.t.values / p % 1) * 300).astype(int)).mean()
        if best is None or v.min() < best[0]: best = (v.min(), p, (v.idxmin() + .5) / 300)
    _, p, x0 = best; ph = (d.t / p - x0 + .5) % 1 - .5; b = np.linspace(-.5, .5, 401); v = pd.Series(d.f.values).groupby(np.digitize(ph, b)).median(); x = (b[v.index - 1] + .00125); m = 1.48 * np.median(abs(v - v.median())); L = []
    far = (abs(x) > .06) & (abs(x) < .49); x1 = x[far][np.argmin(v.values[far])]; d1 = 1 - v.values[far].min()
    for o, k in ((0., 1 - v.min()), (x1, d1)):
        if k < 6 * m or k < .004: continue
        lo = abs(x - o) < .06; w = max((abs(x - o)[lo & (v.values < 1 - .15 * k)]).max(), .3 / 24 / p) * p * 1.6; r, _ = ecl.mid(d, p, (x0 + o) * p + p * np.ceil(d.t.min() / p), min(w, .1 * p))
        if r is None: continue
        q = np.polyfit(r.t, r.oc, 1, w=1 / np.hypot(r.e, 3)) if len(r) > 3 else [0, r.oc.median()]; L.append(pd.DataFrame(dict(t=r.t, dt=r.oc - q[1] - q[0] * r.t * 0, err=r.e, sec=r.sec, src=r.src, rms=r.rms, coh=o, A=r.A)))
    return (pd.concat(L, ignore_index=True) if L else None), p
def go(r):
    try:
        d = lcs(int(r.source_id), r.ra, r.dec); o = f"{OUT}{int(r.source_id)}.csv"
        if len(d) < 100: return r.source_id, 0
        if r.pin > 2.5: x, P = eclipses(d, r.pin)
        else: x, P, c = timing(d, r.pin)
        if x is None: return r.source_id, -1
        x["P"] = P; x.to_csv(o, index=False); return r.source_id, len(x)
    except Exception as e: return r.source_id, repr(e)[:80]
if __name__ == "__main__":
    g = pd.read_csv(sys.argv[1])
    with ThreadPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 4) as ex:
        for a in ex.map(go, [r for r in g.itertuples()]): print(*a, flush=True)
