"""Velocity of calcium emission: matched filter on the spectrum itself (local median continuum, no star model), summed over Ca II 850.04, 854.44 and 866.45 nm for velocities of -1200 to 1200 km/s."""
import numpy as np, spec as L, remote as RR
C = 299792.458; CA = np.array([850.0354, 854.4437, 866.4521]); V = np.arange(-1200, 1200.1, 4)
def matched(f, e, g):
    ok = np.isfinite(f) & np.isfinite(e) & (e > 0); x = np.where(ok, f, np.nan); W = np.lib.stride_tricks.sliding_window_view(np.pad(x, 60, constant_values=np.nan), 121).copy(); W[:, 48:73] = np.nan
    with np.errstate(all="ignore"): b = np.nanmedian(W, 1)
    b = np.where(np.isfinite(b), b, np.nanmedian(x)); w = np.where(ok, 1 / np.where(ok, e, 1) ** 2, 0); r = np.where(ok, x - b, 0); return np.convolve(r * w, g[::-1], "same") / np.sqrt(np.maximum(np.convolve(w, g[::-1] ** 2, "same"), 1e-30))
def velocity(f, e, rv):
    """strength of the best triplet, its velocity [km/s], strength of the weakest of the three lines"""
    wl = (846 + .025 * np.arange(961)) * (1 + rv / C); best = (-99, 0, 0)
    for w in (1, 3):
        S = matched(f.astype(float), np.abs(e.astype(float)), L.K[w].astype(float)); A = np.array([np.interp(CA * (1 + v / C), wl, S, left=np.nan, right=np.nan) for v in V]); n = np.isfinite(A).sum(1); z = np.where(n >= 2, np.nansum(A, 1) / np.sqrt(n.clip(1)), -99); i = z.argmax()
        if z[i] > best[0]: best = (z[i], V[i], np.nanmin(A[i]))
    return best
def spectrum(key, size, sid):
    f, p = RR.footer(RR.CDN + key, size); m = p.metadata; j = [m.row_group(0).column(c).path_in_schema for c in range(m.num_columns)].index("source_id")
    for g in range(m.num_row_groups):
        s = m.row_group(g).column(j).statistics
        if s is not None and s.has_min_max and not s.min <= sid <= s.max: continue
        cols = ["source_id", "flux", "flux_error"]
        for a, b in RR.spans(m, cols, [g]): f.add(a, RR.rng(RR.CDN + key, a, b))
        T = p.read_row_group(g, columns=cols); f.seg = f.seg[:1]; k = np.flatnonzero(T["source_id"].to_numpy() == sid)
        if len(k): return L._dense(T["flux"], np.float32)[k[0]], L._dense(T["flux_error"], np.float32)[k[0]]
    raise SystemExit(f"{sid} not found")
