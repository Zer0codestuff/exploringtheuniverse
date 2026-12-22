"""Raw epoch parquet -> one compact transit table for all cached sources. usage: build.py ids.csv[,ids2.csv] out.parquet [nproc]

One row per field-of-view transit. CCD outliers are clipped in transit. Keeps everything needed for calibration:
fov, CCD row, AC coordinate, colour factor, window class, gate, AC rate, on-board time.
"""
import sys; sys.path.insert(0, '.')
import os, numpy as np, pandas as pd
from multiprocessing import Pool
from gdr4 import epochs
from gdr4.epochs import T_REF_NS, YR_NS, BAD_CCD, OK_IPD, CACHE

D = CACHE + '/EPOCH_ASTROMETRY'
RAW = 'data/planets/raw'


def mat(col, n=10):
    """list of '(a, b, ...)' strings -> (rows, n) float array"""
    if not isinstance(col.iloc[0], str):
        return np.stack([np.asarray(x, dtype=object) for x in col]).astype(float)
    s = ','.join(x.strip()[1:-1] for x in col).replace('null', 'NaN')
    return np.array(s.split(','), float).reshape(len(col), n)


def one(sid, floor=0.0, nmin=3, nclip=4.0):
    p = f'{RAW}/{sid}.parquet'
    if not os.path.exists(p): p = f'{D}/{sid}.parquet'
    if not os.path.exists(p): return None
    d = pd.read_parquet(p)
    if len(d) < 8: return None
    d = d[np.isfinite(d.obs_time_bary_corr.astype(float))]
    try:
        W, E, TH, T, FL, CF, G = [mat(d[c]) for c in ('centroid_pos_al', 'centroid_pos_error_al', 'scan_pos_angle', 'obs_time_tcb', 'ccd_proc_flags', 'colour_factor_al', 'gates')]
    except (ValueError, AttributeError) as e:
        return None
    FLi = np.nan_to_num(FL, nan=1 << 5).astype(np.int64)
    ok = np.isfinite(W) & np.isfinite(E) & (E > 0) & np.isfinite(TH) & np.isfinite(T) & (np.abs(W) < 1e5) & ((FLi & BAD_CCD) == 0) & np.isin(FLi & 15, OK_IPD)
    ok[:, 0] = False
    tp = d.transit_proc_flags.values.astype(np.int64)
    ok[((tp >> 15) & 1) == 1] = False
    bl = (d.multipeak.astype(str).str.lower() == 'true') | (d.blended.astype(str).str.lower() == 'true')
    ok[bl.values] = False
    # AF1 excess noise is handled by clipping; robust clip around the transit median
    Wm = np.where(ok, W, np.nan)
    with np.errstate(all='ignore'):
        import warnings; warnings.simplefilter('ignore')
        med = np.nanmedian(Wm, 1); mad = 1.4826 * np.nanmedian(np.abs(Wm - med[:, None]), 1)
    ok &= np.abs(W - med[:, None]) < nclip * np.maximum(mad[:, None], E)
    n = ok.sum(1); k = n >= nmin
    if k.sum() < 8: return None
    P = np.where(ok, 1 / E ** 2, 0.0)[k]; S = P.sum(1)
    av = lambda A: (P * np.where(np.isfinite(A[k]), A[k], 0)).sum(1) / S
    wb = av(W); chi = (P * (np.where(ok[k], W[k], 0) - wb[:, None]) ** 2).sum(1) / np.maximum(n[k] - 1, 1)
    th = np.radians(TH); c, s = av(np.cos(th)), av(np.sin(th))
    dd = d[k]; tid = dd.transit_id.values.astype(np.int64); tcb = av(T)
    # signed AL trend across the focal plane (AF1..AF9) is a diagnostic of duplicity / colour
    return pd.DataFrame(dict(sid=np.int64(sid), tid=tid, t=(tcb + dd.obs_time_bary_corr.values - T_REF_NS) / YR_NS, tob=(tcb - T_REF_NS) / YR_NS,
        th=np.arctan2(s, c), w=wb, s=1 / np.sqrt(S), n=n[k].astype(np.int8), chi=chi, fw=dd.parallax_factor_al.values, cf=av(CF),
        fov=((tid >> 15) & 1).astype(np.int8), row=((tid >> 12) & 7).astype(np.int8), ac=(tid & 4095).astype(np.int16),
        zeta=dd.zeta.values, acr=dd.ac_rate.values, g=dd.g_mag.values, wc=dd.g_class.values, gate=np.round(np.nanmedian(np.where(ok, G, np.nan)[k], 1)),
        nu=dd.nu_eff_used_in_astrometry.values, een=dd.agis_source_excess_noise.values))


if __name__ == '__main__':
    ids = np.concatenate([pd.read_csv(f).source_id.values for f in sys.argv[1].split(',')])
    with Pool(int(sys.argv[3]) if len(sys.argv) > 3 else 5) as p:
        r = [x for x in p.imap(one, ids, chunksize=20) if x is not None]
    o = pd.concat(r, ignore_index=True); o.to_parquet(sys.argv[2]); print(len(r), 'sources', len(o), 'transits')
