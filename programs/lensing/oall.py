"""Run ofit on every OGLE target whose light curve and Gaia epoch astrometry are on disk. oall.py nproc -> data/ogle/fits.parquet (resumable).
sp = chi2(no deflection) - chi2(theta_E > 0); sm = the same for the impossible theta_E < 0, each with its own outlier mask: a symmetric control."""
import sys, os, time, numpy as np, pandas as pd, multiprocessing as mp
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
O = R + "/data/ogle/fits.parquet"
def gphot(sid):
    """Gaia G photometry from bulk (phot.fetch) if present."""
    import phot
    try: x = phot.load(sid)
    except Exception:
        from gdr4 import epochs
        if not os.path.exists(f"{epochs.CACHE}/EPOCH_PHOTOMETRY/{int(sid)}.parquet"): return None
        x = epochs.load_phot(int(sid))
    return x[np.isfinite(x.m) & np.isfinite(x.e) & (x.e > 0) & (x.e < .3)]
NULL = "--null" in sys.argv or os.environ.get("ONULL") == "1"
def peak(D, p, ofit):
    """Mean squared residual of the ground-based points inside |t - t0| < 0.5 tE relative to the rest: single-lens failure (binary lenses, finite source)."""
    O = D["O"]; A = np.empty(len(O[0])); ofit.amp(p["q"], O[0], O[3], O[4], A); m = p["masks"]["o"]; z = np.empty(len(A))
    for s in np.unique(O[5]): c = O[5] == s; w = O[2][c] / p["masks"]["so"][s]; X = np.c_[A[c], np.ones(c.sum())] * w[:, None]; y = O[1][c] * w; b = np.linalg.lstsq(X[m[c]], y[m[c]], rcond=None)[0]; z[c] = np.minimum((y - X @ b) ** 2, 100)
    k = np.abs(O[0] - p["t0"]) < .5 * p["tE"]; return float(z[k].mean() / max(z[~k].mean(), .5)) if k.sum() > 3 and (~k).sum() > 5 else np.nan
def one(a):
    import ofit, faint
    ev, sid, t, tE, u0, dt = a                                                    # dt: whole-year shift of the light curve (null test, keeps the annual parallax geometry)
    try:
        z = faint.astro(sid)
        if z is None: return None
        v, ra, de, bad = z; og = ofit.ogle(ev); og = (og[0] + dt, og[1], og[2]); t = t + dt; x = gphot(sid) if not NULL else None; x = x[~x.tid.isin(bad)] if x is not None else None; ph = (x.t.values.astype(float), x.m.values.astype(float), x.e.values.astype(float)) if x is not None and len(x) > 10 else (np.empty(0),) * 3
        S = ofit.starts(t, tE / 365.25, u0); D, p, sv = ofit.fitv(v, ph, og, ra, de, S); p0 = ofit.fit(D, S[::3] + [p["q"]], 0, p["masks"]); m = ofit.fit(D, S, -1); m0 = ofit.fit(D, S[::3] + [m["q"]], 0, m["masks"])
        r = {"ev": ev, "source_id": sid, "dt": dt, "sv": sv, "peak": peak(D, p, ofit), "sp": p0["chi2"] - p["chi2"], "sm": m0["chi2"] - m["chi2"], "c0a": p0["ca"]}; r.update({"p_" + k: p[k] for k in ofit.NM}); r.update({"m_" + k: m[k] for k in ofit.NM}); r.update({"n_" + k: p0[k] for k in ("t0", "tE", "u0", "piE", "epiE", "phi")}); return r
    except Exception as e: print(ev, repr(e)[:200], flush=True); return None
if __name__ == "__main__":
    from gdr4 import epochs
    T = pd.read_parquet(R + "/data/ogle/targets.parquet"); D = epochs.CACHE + "/EPOCH_ASTROMETRY"; old = pd.read_parquet(O) if os.path.exists(O) and "--new" not in sys.argv and not NULL else None
    T = T[[os.path.exists(f"{D}/{i}.parquet") and os.path.exists(f"{R}/data/ogle/lc/{e}.dat") for i, e in zip(T.source_id, T.ev)]]
    if old is not None: T = T[~T.ev.isin(old.ev)]
    J = list(zip(T.ev, T.source_id.tolist(), T.t, T.tE, T.u0, np.zeros(len(T))))
    if NULL:
        os.environ["ONULL"] = "1"; T = T[(T.sthE < .8) & (T.t > -2.9) & (T.t < 2.5)]; J = [(*j[:5], float(d)) for j in zip(T.ev, T.source_id.tolist(), T.t, T.tE, T.u0) for d in (0, -4, -3, -2, -1, 1, 2, 3, 4) if -2.9 < j[2] + d < 2.5]; old = None; O = R + "/data/ogle/fits_null.parquet"
    t0 = time.time()
    with mp.get_context("spawn").Pool(int(sys.argv[1])) as p: r = [z for z in p.imap_unordered(one, J) if z]
    r = pd.DataFrame(r); r = r if old is None else pd.concat([old, r], ignore_index=True); r.to_parquet(O); print(len(J), "->", len(r), f"{time.time()-t0:.0f} s")
