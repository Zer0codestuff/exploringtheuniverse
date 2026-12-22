"""Raw golden-sample epochs (G < 16) from the public bulk files, binned to transits, and the wide-binary statistic of the node."""
import os, time, hashlib, numpy as np, pandas as pd
import fitlib as F
HERE = os.path.dirname(os.path.abspath(__file__)); HOST = "https://cdn.gea.esac.esa.int"; YR_NS = 365.25 * 86400e9; T_REF_NS = 7.5 * YR_NS; BAD_CCD = (1 << 5) | (1 << 10); OK_IPD = np.array([0, 4, 9])
COLS = """source_id transit_id obs_time_tcb obs_time_bary_corr scan_pos_angle parallax_factor_al colour_factor_al nu_eff_used_in_astrometry centroid_pos_al
centroid_pos_error_al centroid_pos_ac transit_proc_flags ccd_proc_flags multipeak blended g_mag""".split()
OUT = ["source_id","tid","t","th","w","s","n","chi","fw","cf","mp","bl","bad","g","ac","fov"]
EPLX, ZP = 0.03, -0.035; FR = np.arange(1 / 12, 2.5, 1 / 36); H = (2, 3)
def binrow(r):
    w, e, th = (np.asarray(x, float) for x in (r.centroid_pos_al, r.centroid_pos_error_al, r.scan_pos_angle)); tt = np.asarray(r.obs_time_tcb, float); n = len(w)
    if n < 3 or not np.isfinite(r.obs_time_bary_corr) or len(tt) != n or len(th) != n: return None
    fl = np.full(n, 32); g = np.nan_to_num(np.asarray(r.ccd_proc_flags, float), nan=32).astype(int)[:n]; fl[:len(g)] = g
    ok = np.isfinite(w) & np.isfinite(e) & (e > 0) & np.isfinite(th) & np.isfinite(tt) & (np.abs(w) < 1e5) & ((fl & BAD_CCD) == 0) & np.isin(fl & 15, OK_IPD); ok[0] = False
    if ok.sum() < 3: return None
    w0, s0 = w[ok], e[ok]; m = np.median(w0); mad = 1.4826 * np.median(np.abs(w0 - m)) + 1e-9; k = np.abs(w0 - m) < 4 * np.maximum(mad, s0)
    if k.sum() < 3: return None
    p = 1 / s0[k] ** 2; W = p.sum(); wb = (p * w0[k]).sum() / W; chi = ((w0[k] - wb) ** 2 * p).sum() / max(k.sum() - 1, 1)
    cf = np.asarray(r.colour_factor_al, float); cf = np.nanmean(cf) if len(cf) else np.nan; ac = np.asarray(r.centroid_pos_ac, float); ac = ac[np.isfinite(ac)]
    t = ((tt[ok][k] * p).sum() / W + r.obs_time_bary_corr - T_REF_NS) / YR_NS; a = np.radians(th[ok][k]); a = np.arctan2((p * np.sin(a)).sum(), (p * np.cos(a)).sum())
    return (r.source_id, r.transit_id, t, a, wb, 1 / np.sqrt(W), int(k.sum()), chi, r.parallax_factor_al, cf, bool(r.multipeak), bool(r.blended), bool((int(r.transit_proc_flags) >> 15) & 1),
            float(r.g_mag) if r.g_mag is not None else np.nan, np.median(ac) if len(ac) else np.nan, 1 + ((int(r.transit_id) >> 15) & 3))

def fetch(ids, cache, nproc=3, chunk=60):
    """dict source_id -> transit table; needs datafusion"""
    os.makedirs(cache, exist_ok=True); from concurrent.futures import ProcessPoolExecutor
    f = pd.read_parquet(HERE + "/findex.parquet").groupby("key").agg(lo=("lo", "min"), hi=("hi", "max")).sort_values("lo"); lo, hi, ks = f.lo.values, f.hi.values, f.index.values; J = {}
    for s in sorted(int(i) for i in ids):
        j = np.searchsorted(lo, s, "right") - 1
        for q in (j, j - 1):
            if q >= 0 and lo[q] <= s <= hi[q]: J.setdefault(ks[q], []).append(s)
    with ProcessPoolExecutor(nproc) as ex: P = list(ex.map(_go, [(k, v[a:a + chunk], cache) for k, v in J.items() for a in range(0, len(v), chunk)]))
    d = pd.concat([p for p in P if p is not None]).drop_duplicates(["source_id", "tid"]); return {i: g.sort_values("t") for i, g in d.groupby("source_id")}
_ctx = None
def _go(a):
    global _ctx
    key, ids, out = a; f = f"{out}/{hashlib.sha1((key + str(ids)).encode()).hexdigest()[:16]}.parquet"
    if os.path.exists(f): return pd.read_parquet(f)
    for k in range(6):
        try:
            if _ctx is None:
                from datafusion import SessionContext, SessionConfig
                from datafusion.object_store import Http
                p = "datafusion.execution.parquet."; _ctx = SessionContext(SessionConfig().set(p + "pushdown_filters", "true").set(p + "enable_page_index", "true").set("datafusion.execution.target_partitions", "1")); _ctx.register_object_store("https://", Http(HOST), "cdn.gea.esac.esa.int")
            n = "t" + str(abs(hash((key, k, ids[0])))); _ctx.register_parquet(n, f"{HOST}/{key}"); d = _ctx.sql(f"select {','.join(COLS)} from {n} where source_id in ({','.join(map(str, ids))})").to_pandas(); _ctx.deregister_table(n)
            r = pd.DataFrame([x for x in map(binrow, d.itertuples(index=False)) if x is not None], columns=OUT); r.to_parquet(f); return r
        except Exception as e: err = e; time.sleep(2 * 2 ** k)
    print("failed", key[-40:], str(err)[:100]); return None
def prep(g):
    """All transits -> arrays (t, th, fw, y, se). Flagged ones keep their measured scatter: multi-peak 1.4, attitude flag 1.15, blended 4 times the
    clean error (318,508 clean and 45,703 flagged transits of cluster members, residuals against the clean fit)."""
    k = np.where(g.bl.values, 4.0, np.where(g.mp.values, 1.4, np.where(g.bad.values, 1.15, 1.0)))
    return g.t.values, g.th.values, g.fw.values, g.w.values, k * g.s.values * np.sqrt(np.maximum(g.chi.values, 1))

def robust(t, th, fw, y, se, model, nit=8, cl=4.5):
    """Iterate fit(k) -> residuals and clip at cl times the MAD scale. model(k) returns residuals for all points."""
    k = np.ones(len(t), bool)
    for _ in range(nit):
        r = model(k) / se; sc = max(1.4826 * np.median(np.abs(r)), 1); k2 = np.abs(r) < cl * sc
        if (k2 == k).all(): break
        k = k2
    return k, sc

def flip(g, D, seed):
    """Null data: residuals of the robust 5p fit with one random sign per visit (transits closer than 1 day), everything else kept."""
    g = g.sort_values("t").copy(); t, th, fw, y, se = prep(g); B = F.base(t, th, fw, 1); w = 1 / se ** 2; plx = 1 / D + ZP
    k, _ = robust(t, th, fw, y, se, lambda k: y - B @ F.lin(t[k], th[k], fw[k], y[k], w[k], 1, plx, EPLX)[1]); m = B @ F.lin(t[k], th[k], fw[k], y[k], w[k], 1, plx, EPLX)[1]
    v = np.r_[0, np.cumsum(np.diff(t) > 1 / 365.25)]; g["w"] = m + (y - m) * np.random.default_rng(seed).choice([-1, 1], v[-1] + 1)[v]; return g

def mask(g, nb):
    """True for transits with a catalogued neighbour (dx, dy, dG arrays) inside the window: along < 0.5, across < 2.0 arcsec, less than 5 mag fainter"""
    if nb is None or not len(nb): return np.zeros(len(g), bool)
    s, c = np.sin(g.th.values)[:, None], np.cos(g.th.values)[:, None]; x, y, m = nb.dx_arcsec.values, nb.dy_arcsec.values, nb.dG.values; return ((np.abs(x * s + y * c) < .5) & (np.abs(x * c - y * s) < 2.) & (m < 5)).any(1)
def quad(X, t, th): q = np.zeros((len(X), 2)); n = len(t); q[:n, 0] = .5 * t ** 2 * np.sin(th); q[:n, 1] = .5 * t ** 2 * np.cos(th); return np.ascontiguousarray(np.hstack([X, q]))
def test(g, D):
    t, th, fw, y, se = prep(g); w = 1 / se ** 2; plx = 1 / D + ZP; X0 = F.xbase(t, th, fw, y, w, plx, EPLX, H)[0][:len(t)]; k = np.ones(len(t), bool); o = {}
    for it in range(8):                                   # clip around the better of the two models, start from the smooth one
        X, yy, ww = F.xbase(t[k], th[k], fw[k], y[k], w[k], plx, EPLX, H); X7 = quad(X, t[k], th[k]); c0, p0 = F._chol_solve_chi2(X, yy, ww); c7, p7 = F._chol_solve_chi2(X7, yy, ww)
        c0_, C, a = F.pgramX(X, yy, ww, t[k], th[k], FR); i = int(np.argmin(C))
        if it and C[i] < c7:
            f = FR[i]; S = lambda t, th: np.c_[np.cos(th) * np.cos(2 * np.pi * f * t), np.sin(th) * np.cos(2 * np.pi * f * t), np.cos(th) * np.sin(2 * np.pi * f * t), np.sin(th) * np.sin(2 * np.pi * f * t)]
            Xo = np.ascontiguousarray(np.hstack([X, np.vstack([S(t[k], th[k]), np.zeros((len(X) - k.sum(), 4))])])); po = F._chol_solve_chi2(Xo, yy, ww)[1]; r = y - np.hstack([X0, S(t, th)]) @ po
        else: r = y - quad(X0, t, th) @ p7
        r = r / se; sc = max(1.4826 * np.median(np.abs(r)), 1); k2 = np.abs(r) < 4.5 * sc
        if it and (k2 == k).all(): break
        k = k2
    n = int(k.sum()); C5 = np.array([F.lin(t[k], th[k], fw[k], y[k], w[k], 1, plx, EPLX)[0], F.lin(t[k], th[k], fw[k], y[k], w[k], 1, 0, -1)[0]])
    cv = np.linalg.pinv((X7 * ww[:, None]).T @ X7); s = max(1, c7 / max(n - 11, 1))
    return dict(n=n, nout=len(t) - n, sc=sc, T7=(n - 11) * np.log(c0 / c7), To=(n - 13) * np.log(c0 / C[i]), P=1 / FR[i], a=a[i], A=a[i] * D * FR[i] ** (2 / 3), acc=np.hypot(p7[-2], p7[-1]) * D, eacc=np.sqrt((cv[-1, -1] + cv[-2, -2]) / 2 * s) * D,
                s2=min(C[i], c7) / max(n - 12, 1), Splx=(n - 5) * np.log(C5[0] / C5[1]))
def xy(t, P, e, ph):
    u = np.array([F.ecc_E(2 * np.pi * (x / P - ph), e) for x in t]); q = np.sqrt(1 - e * e); n = 2 * np.pi / P / (1 - e * np.cos(u)); return np.cos(u) - e, q * np.sin(u), -np.sin(u) * n, q * np.cos(u) * n
def orbits(g, D, P0):
    """Kepler solutions within delta chi2 (scaled) < 9 of the best, on a grid around the best fit. Yields (chi2, predict(t) in km/s)."""
    t, th, fw, y, se = prep(g); w = 1 / se ** 2; pl = (1 / D + ZP, EPLX); X = F.base(t, th, fw, 1); k = np.ones(len(t), bool)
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
def rv(i, cache):
    """valid DR4 epoch velocities of one star (DataLink)"""
    import requests, zipfile, io
    f = f"{cache}/rv_{i}.parquet"
    for k in range(6):
        if os.path.exists(f): break
        try:
            z = zipfile.ZipFile(io.BytesIO(requests.post("https://gea.esac.esa.int/data-server/data", data=dict(ID=str(i), RETRIEVAL_TYPE="EPOCH_PARAMETERS_RVS_SINGLE", DATA_STRUCTURE="DATAMODEL_GAIA", FORMAT="csv", RELEASE="Gaia DR4", USE_ZIP_ALWAYS="true"), timeout=600).content))
            d = pd.concat([pd.read_csv(io.BytesIO(z.read(n)), low_memory=False) for n in z.namelist() if n.endswith(".csv")]); d[["obs_time_rv", "obs_time_bary_corr", "radial_velocity", "radial_velocity_error", "rv_validity_flag"]].to_parquet(f)
        except Exception as e: time.sleep(4 * 2 ** k)
    if not os.path.exists(f): return None
    d = pd.read_parquet(f); d = d[np.isfinite(d.radial_velocity.astype(float)) & d.rv_validity_flag.astype(str).str.lower().isin(["true", "t", "1", "1.0"])]; return d if len(d) >= 5 else None
def check(i, g, D, P0, cache):
    d = rv(i, cache)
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
