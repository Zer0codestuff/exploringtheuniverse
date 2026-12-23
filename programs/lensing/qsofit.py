"""Tests for a hidden second light source in one quasar, from DR4 epochs. One row per source:
c0      chi2/dof of the visits around position + proper motion + parallax (visit errors, no floor)
flux    chi2 gain of a shift linear in the G flux of the same transit (2 numbers), with the shift vector (mas per unit relative flux); fluxn: same after moving the fluxes by whole visits (80 draws, mean and 95%)
k3      chi2 gain of cos(3 th), sin(3 th): the along-scan centre of a half-resolved pair depends on the third harmonic of the scan angle; k3n: same with the visits' angles for this term permuted
gk2     chi2 gain of cos(2 th), sin(2 th) in G (flux that depends on the scan angle), amplitude in mmag
col     chi2 gain of a shift linear in BP-RP along the scan (instrument, not sky)."""
import sys, os; sys.path.insert(0, "."); import numpy as np, pandas as pd; from gdr4 import epochs
def groups(t): return np.r_[0, np.cumsum(np.diff(t) > 2.)] if len(t) else np.array([])
def one(s, all_=False):
    a = epochs.fetch([s])[s]
    if not len(a): return None
    if all_: a = a.assign(multipeak="false", blended="false")
    c = epochs.ccds(a); b = epochs.bin_transits(c); b["tid"] = a.transit_id.values[b.tr.astype(int)]; f = epochs.fetch([s], "EPOCH_PHOTOMETRY")[s]
    if len(b) < 15 or not len(f): return dict(source_id=s, n=len(b))
    f = f.assign(F=pd.to_numeric(f.g_flux, errors="coerce"), fe=pd.to_numeric(f.g_flux_over_error, errors="coerce"), c=pd.to_numeric(f.bp_mag, errors="coerce") - pd.to_numeric(f.rp_mag, errors="coerce")).drop_duplicates("transit_id").set_index("transit_id"); b["F"] = b.tid.map(f.F); b["fe"] = b.tid.map(f.fe); b["c"] = b.tid.map(f.c)
    b = b[b.F > 0].reset_index(drop=True); t, h, e, w = b.t.values, b.th.values, b.s.values, b.w.values
    if len(b) < 15: return dict(source_id=s, n=len(b))
    med = np.median(b.F); k = np.abs(b.F / med - 1) < 5 * max(1.4826 * np.median(np.abs(b.F / med - 1)), .02); b = b[k].reset_index(drop=True); t, h, e, w = (b[x].values for x in ("t", "th", "s", "w"))
    X = np.column_stack([np.sin(h), np.cos(h), b.fw, t * np.sin(h), t * np.cos(h)]) / e[:, None]; y = w / e; use = np.ones(len(y), bool)
    for _ in range(4):
        be = np.linalg.lstsq(X[use], y[use], rcond=None)[0]; r = y - X @ be; sd = max(1.4826 * np.median(np.abs(r[use])), 1); use = np.abs(r) < 5 * sd
    X, y, t, h, e, b = X[use], y[use], t[use], h[use], e[use], b[use].reset_index(drop=True); Q, _ = np.linalg.qr(X); p = lambda v: v - Q @ (Q.T @ v); r = p(y); n = len(y); dof = n - 5; c0 = r @ r / dof
    def gain(A):
        A = p(A / e[:, None]); be, *_ = np.linalg.lstsq(A, r, rcond=None); return r @ (A @ be), be, np.sqrt(np.diag(np.linalg.pinv(A.T @ A)))
    m = b.F.values / b.F.median() - 1; g, be, se = gain(np.column_stack([np.sin(h) * m, np.cos(h) * m])); rg = np.random.default_rng(s % 2 ** 31); G = groups(t * 365.25); u = np.unique(G); null, kn = [], []
    for _ in range(80):
        mm = np.empty(n); q = np.concatenate([m[G == j] for j in np.roll(u, rg.integers(1, len(u)))]); mm[:] = q; null.append(gain(np.column_stack([np.sin(h) * mm, np.cos(h) * mm]))[0]); hh = np.concatenate([h[G == j] for j in rg.permutation(u)]); kn.append(gain(np.column_stack([np.sin(3 * hh), np.cos(3 * hh)]))[0])
    k3, b3, _ = gain(np.column_stack([np.sin(3 * h), np.cos(3 * h)])); cc = b.c.fillna(b.c.median()).values; col = gain((cc - np.median(cc))[:, None])[0] if np.isfinite(cc).all() else np.nan
    # G against the scan angle: slow flicker removed with a running median over 5 visits in time, robust error
    M = -2.5 * np.log10(b.F.values); sl = pd.Series(M).rolling(9, center=True, min_periods=3).median().values; z = M - sl; ez = max(1.4826 * np.median(np.abs(z - np.median(z))), 1e-3); A = np.column_stack([np.ones(n), np.sin(2 * h), np.cos(2 * h)]); bb = np.linalg.lstsq(A, np.clip(z, -4 * ez, 4 * ez), rcond=None)[0]; g2 = (((A[:, 1:] - A[:, 1:].mean(0)) @ bb[1:]) ** 2).sum() / ez ** 2
    return dict(source_id=s, n=n, nout=int((~use).sum()), c0=c0, flux=g / max(c0, 1), sE=be[0], sN=be[1], eE=se[0], eN=se[1], fluxn=np.mean(null) / max(c0, 1), fluxp=np.mean(np.array(null) >= g), k3=k3 / max(c0, 1), a3=np.hypot(*b3), k3n=np.mean(kn) / max(c0, 1), k3p=np.mean(np.array(kn) >= k3), rms=np.std(m), sg=np.median(e), gk2=g2, ga2=1e3 * np.hypot(*bb[1:]), gph=np.degrees(np.arctan2(bb[1], bb[2])) / 2 % 180, col=col / max(c0, 1), nmp=int((a.multipeak.astype(str).str.lower() == "true").sum()), nbl=int((a.blended.astype(str).str.lower() == "true").sum()))
if __name__ == "__main__":
    L = pd.read_csv(sys.argv[1]); d = "data/cache/epoch/"; o = []
    for s, k in zip(L.source_id, L.kind):
        if os.path.exists(f"{d}EPOCH_ASTROMETRY/{s}.parquet") and os.path.exists(f"{d}EPOCH_PHOTOMETRY/{s}.parquet"):
            try: r = one(int(s))
            except Exception as e: print(s, repr(e)[:120]); continue
            if r: o.append(dict(r, kind=k))
    o = pd.DataFrame(o); o.to_csv(sys.argv[2], index=False); print(len(o), o.kind.value_counts().to_dict())
