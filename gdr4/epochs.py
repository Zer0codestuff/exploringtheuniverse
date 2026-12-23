"""Epoch products from DataLink, cleaning, and transit binning.

Conventions (Gaia DR4 docs, eq. 4.140-4.145):
  w = sin(th)*dRA* + cos(th)*dDec + (t-T)*(sin*pmRA + cos*pmDec) + fw*plx
  th = scan_pos_angle, fw = parallax_factor_al, w = centroid_pos_al [mas]
  T = J2017.5 TCB (JD 2457936.875), t = obs_time_tcb + obs_time_bary_corr (ns since J2010.0 TCB)
Times returned by this module are Julian years from J2017.5 TCB (barycentric).
"""
import io, os, time, zipfile
import numpy as np, pandas as pd, requests

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CACHE = os.path.join(ROOT, "data", "cache", "epoch")
URL = "https://gea.esac.esa.int/data-server/data"
YR_NS = 365.25 * 86400e9
T_REF_NS = 7.5 * YR_NS                      # J2010.0 -> J2017.5
JD_REF = 2457936.875                        # J2017.5 TCB
BAD_CCD = (1 << 5) | (1 << 10)              # result unavailable, no window
OK_IPD = np.array([0, 4, 9])


def yr_to_jd(t):
    return JD_REF + np.asarray(t) * 365.25


def _arr(s, dtype=float):
    s = s.strip().strip("()[]")
    if not s:
        return np.array([], dtype)
    if dtype is bool:
        return np.array([x.strip().lower() in ("true", "t", "1") for x in s.split(",")])
    return np.array([np.nan if x.strip().lower() in ("nan", "null", "") else float(x) for x in s.split(",")])


def fetch(ids, product="EPOCH_ASTROMETRY", chunk=50, retries=5, verbose=False):
    """Download epoch products (one parquet per source, cached). Returns {source_id: DataFrame}."""
    d = os.path.join(CACHE, product)
    os.makedirs(d, exist_ok=True)
    ids = [int(i) for i in np.atleast_1d(ids)]
    todo = [i for i in ids if not os.path.exists(f"{d}/{i}.parquet")]
    for k in range(0, len(todo), chunk):
        part = todo[k:k + chunk]
        r = err = None
        for a in range(retries):
            try:
                r = None
                r = requests.post(URL, data=dict(ID=",".join(map(str, part)), RETRIEVAL_TYPE=product,
                                                 DATA_STRUCTURE="DATAMODEL_GAIA", FORMAT="csv",
                                                 RELEASE="Gaia DR4", USE_ZIP_ALWAYS="true"), timeout=600)
                z = zipfile.ZipFile(io.BytesIO(r.content))
                break
            except (requests.RequestException, zipfile.BadZipFile) as e:
                err = e
                time.sleep(4 * 2 ** a)
        else:
            raise RuntimeError(f"DataLink failed {retries} times for {part[:3]}..., last error {type(err).__name__}: "
                               + (f"HTTP {r.status_code} {r.content[-400:]}" if r is not None else str(err)[:400])) from err
        got = set()
        for n in z.namelist():
            if not n.endswith(".csv"):
                continue
            df = pd.read_csv(io.BytesIO(z.read(n)), low_memory=False)
            if "source_id" not in df:
                continue
            for sid, g in df.groupby("source_id"):
                g.reset_index(drop=True).to_parquet(f"{d}/{int(sid)}.parquet")
                got.add(int(sid))
        for i in set(part) - got:                       # remember empties
            pd.DataFrame().to_parquet(f"{d}/{i}.parquet")
        if verbose:
            print(f"[fetch {product}] {k+len(part)}/{len(todo)}", flush=True)
    return {i: pd.read_parquet(f"{d}/{i}.parquet") for i in ids}


def ccds(df):
    """Explode a DATAMODEL_GAIA epoch-astrometry frame to clean AF CCD measurements (SM dropped)."""
    out = {k: [] for k in ("tr", "t", "th", "w", "s", "fw", "cf", "used", "fov")}
    for j, r in enumerate(df.itertuples(index=False)):
        w = _arr(r.centroid_pos_al) if isinstance(r.centroid_pos_al, str) else np.asarray(r.centroid_pos_al, float)
        e = _arr(r.centroid_pos_error_al); th = _arr(r.scan_pos_angle); tt = _arr(r.obs_time_tcb)
        fl = np.nan_to_num(_arr(r.ccd_proc_flags), nan=1 << 5).astype(int); us = _arr(r.used_by_agis_al, bool)
        cf = _arr(r.colour_factor_al)
        n = len(w)
        ok = np.isfinite(w) & np.isfinite(e) & (e > 0) & np.isfinite(th) & np.isfinite(tt) & (np.abs(w) < 1e5)
        ok &= ((fl & BAD_CCD) == 0) & np.isin(fl & 15, OK_IPD)
        ok[0] = False                                   # SkyMapper: errors unreliable
        if (int(r.transit_proc_flags) >> 15) & 1 or not np.isfinite(r.obs_time_bary_corr):
            continue
        if str(r.multipeak).lower() == "true" or str(r.blended).lower() == "true":
            continue
        i = np.where(ok)[0]
        out["tr"].append(np.full(len(i), j)); out["t"].append((tt[i] + r.obs_time_bary_corr - T_REF_NS) / YR_NS)
        out["th"].append(np.radians(th[i])); out["w"].append(w[i]); out["s"].append(e[i])
        out["fw"].append(np.full(len(i), r.parallax_factor_al)); out["cf"].append(cf[i])
        out["used"].append(us[i]); out["fov"].append(np.full(len(i), 1 + ((int(r.transit_id) >> 15) & 3)))
    return pd.DataFrame({k: np.concatenate(v) if v else [] for k, v in out.items()})


def bin_transits(c, floor=0.0, nclip=4.0, nmin=3):
    """CCD -> field-of-view transit. Robust in-transit clipping, empirical error (max of formal and scatter)."""
    rows = []
    for tr, g in c.groupby("tr", sort=False):
        w, s = g.w.values, g.s.values
        # remove the slope caused by proper motion/parallax over ~40 s: negligible, so use raw w
        m = np.median(w); mad = 1.4826 * np.median(np.abs(w - m)) + 1e-9
        k = np.abs(w - m) < nclip * np.maximum(mad, s)
        if k.sum() < nmin:
            continue
        p = 1 / s[k] ** 2; W = p.sum(); wb = (p * w[k]).sum() / W
        chi = ((w[k] - wb) ** 2 * p).sum() / max(k.sum() - 1, 1)
        rows.append((tr, (p * g.t.values[k]).sum() / W, (p * g.th.values[k]).sum() / W if np.ptp(g.th.values[k]) < 1 else g.th.values[k][0],
                     wb, np.sqrt(max(chi, 1.0) / W + floor ** 2), g.fw.values[0], (p * g.cf.values[k]).sum() / W, g.fov.values[0], k.sum(), chi))
    b = pd.DataFrame(rows, columns=["tr", "t", "th", "w", "s", "fw", "cf", "fov", "n", "chi"])
    return b.sort_values("t").reset_index(drop=True)


def load(sid, floor=0.0):
    """Convenience: clean, transit-binned epoch astrometry for one source."""
    return bin_transits(ccds(fetch([sid])[int(sid)]), floor=floor)


def load_phot(sid, astrom=None):
    """G transit photometry as DataFrame(t, m, e, bp, rp, tid), t in Julian years from J2017.5 TCB (observation times are already
    barycentric). Pass the raw EPOCH_ASTROMETRY frame to drop transits flagged multipeak or blended, as Kaczmarek et al. do."""
    p = fetch([sid], "EPOCH_PHOTOMETRY")[int(sid)]
    if not len(p):
        return pd.DataFrame(columns=["t", "m", "e", "bp", "rp", "tid"])
    d = pd.DataFrame(dict(t=pd.to_numeric(p.g_obs_time, errors="coerce"), m=pd.to_numeric(p.g_mag, errors="coerce"),
                          e=1.0857 / pd.to_numeric(p.g_flux_over_error, errors="coerce"), bp=pd.to_numeric(p.bp_mag, errors="coerce"),
                          rp=pd.to_numeric(p.rp_mag, errors="coerce"), tid=p.transit_id))
    d["t"] = d.t / 365.25 - 7.5 if d.t.median() < 1e5 else (d.t - T_REF_NS) / YR_NS
    if astrom is not None:
        bad = astrom.transit_id[(astrom.multipeak.astype(str).str.lower() == "true") | (astrom.blended.astype(str).str.lower() == "true")]
        d = d[~d.tid.isin(bad)]
    return d[np.isfinite(d.m) & np.isfinite(d.e) & np.isfinite(d.t)].sort_values("t").reset_index(drop=True)
