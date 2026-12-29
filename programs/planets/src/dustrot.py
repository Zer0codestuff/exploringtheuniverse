"""Dusty K dwarf 4404112795931977984: is the Gaia rotation period of 1.979 d real? Gaia, ASAS-SN and ZTF by themselves.
Test: gain of a sine at a period, after a slow trend is taken out; false alarm from shuffled residual blocks."""
import sys; sys.path.insert(0, ".")
import numpy as np, pandas as pd
from gdr4 import tap, epochs
S = 4404112795931977984; P0 = 1.979041
try:
    r = tap.tap(f"select * from gaiadr4.vari_rotation_modulation where source_id={S}")
    print(r.dropna(axis=1).iloc[0].to_string() if len(r) else "no row in vari_rotation_modulation")
except Exception as e: print("archive:", str(e)[:200])
p = epochs.fetch([S], "EPOCH_PHOTOMETRY")[S]; print(p.columns.tolist(), len(p))
out = {}
c = {x.lower(): x for x in p.columns}
if "g_obs_time" in c:
    d = pd.DataFrame(dict(t=p.g_obs_time, m=p.g_mag, e=1.0857 / p.g_flux_over_error)).dropna(); out["Gaia G"] = d

a = pd.read_csv("data/life/dusty/asassn.csv", comment="#"); print(a.columns.tolist()[:14], len(a))
a = a[(a.quality == 0) & (a.detected == 1) & (a.mag_err < .06)] if "detected" in a else a[(a.quality == 0) | (a.quality == "G")]; a["m"] = a.mag - a.groupby(["camera", "band"]).mag.transform("median")
for b, g in a.groupby("band"): out["ASAS-SN " + str(b)] = pd.DataFrame(dict(t=g.bjd if "bjd" in g else g.jd, m=g.m, e=g.mag_err))
for f in ("zg", "zr"):
    z = pd.read_csv(f"data/planets/dusty/zen/x/IRAS_F15452-0120_RNAAS/data/ztf_ens_target_{f}.csv"); print(z.columns.tolist(), len(z)); k = {x.lower(): x for x in z.columns}
    t = k.get("mjd") or k.get("hjd") or z.columns[0]; m = ["cor"]; print("   using", t, m[:1]); out["ZTF " + f] = pd.DataFrame(dict(t=z[t], m=z[m[0]], e=.015)).dropna()
def slow(d, w):
    """subtract running median in windows of w days"""
    t, m = d.t.values, d.m.values; o = np.argsort(t); t, m = t[o], m[o]
    i0, i1 = np.searchsorted(t, t - w / 2), np.searchsorted(t, t + w / 2); return t, m - np.array([np.median(m[i:j]) for i, j in zip(i0, i1)]), i1 - i0
def gain(t, y, P):
    P = np.atleast_1d(P); y = y - y.mean(); g = np.empty(len(P)); A = np.empty(len(P))
    for i, q in enumerate(P):
        X = np.c_[np.ones(len(t)), np.cos(2 * np.pi * t / q), np.sin(2 * np.pi * t / q)]; b, *_ = np.linalg.lstsq(X, y, rcond=None); g[i] = len(t) * np.log((y ** 2).sum() / ((y - X @ b) ** 2).sum()); A[i] = np.hypot(b[1], b[2])
    return g, A
rng = np.random.default_rng(1)
for n, d in out.items():
    d = d[np.isfinite(d.m)]; print(f"\n{n}: {len(d)} points, 5 to 95%: {np.quantile(d.m, .05) - np.median(d.m):+.3f} to {np.quantile(d.m, .95) - np.median(d.m):+.3f}")
    for w in ((None,) if n[:4] == "Gaia" else (30, 10)):
        t, y, k = (d.t.values, d.m.values, None) if w is None else slow(d, w)
        if w and w < 0: pass
        if w: q = k >= 5; t, y = t[q], y[q]
        y = np.clip(y - np.median(y), -.3, .3); T = t.max() - t.min(); f = np.arange(1 / 60, 1.95, .2 / T); P = 1 / f
        if len(f) > 60000: f = np.arange(1 / 60, 1.95, .35 / T); P = 1 / f
        # fast scan through FFT-free vector sums in chunks
        def scan(y):
            y = y - y.mean(); out = np.empty(len(f)); s0 = (y ** 2).sum()
            for i in range(0, len(f), 400):
                ph = 2 * np.pi * np.outer(f[i:i + 400], t - t[0]); c, s = np.cos(ph), np.sin(ph); C, Sx = c.mean(1), s.mean(1); YC, YS = c @ y, s @ y; N = len(t); CC, SS, CS = (c * c).sum(1) - N * C ** 2, (s * s).sum(1) - N * Sx ** 2, (c * s).sum(1) - N * C * Sx; D = CC * SS - CS ** 2; out[i:i + 400] = (YC ** 2 * SS + YS ** 2 * CC - 2 * YC * YS * CS) / D
            return N * np.log(s0 / np.maximum(s0 - out, 1e-12))
        G = scan(y); o = np.argsort(-G); top = []
        for i in o:
            if all(abs(f[i] - f[j]) > 3 / T for j in top): top.append(i)
            if len(top) == 5: break
        near = abs(P / P0 - 1) < max(3 * P0 / T, 1e-3); al = [1 / abs(1 - 1 / P0), P0 / 2, 2 * P0]
        night = np.floor(t); u = np.unique(night); mx = []; nr = []
        for _ in range(20 if len(f) > 20000 else 200):
            sh = dict(zip(u, rng.permutation(u))) ; idx = {v: np.where(night == v)[0] for v in u}; med = {v: np.median(y[idx[v]]) for v in u}; ys = np.array([med[sh[v]] for v in night]) + y - np.array([med[v] for v in night]); q = scan(ys); mx.append(q.max()); nr.append(q[near].max())
        g0, A0 = gain(t, y, P[near][np.argmax(G[near])])
        print(f"  trend window {w}: best periods " + ", ".join(f"{P[i]:.4f} d ({G[i]:.0f})" for i in top) + f"; near 1.979: P {P[near][np.argmax(G[near])]:.4f}, gain {G[near].max():.0f}, amplitude {A0[0]:.4f} mag, rank {(G > G[near].max()).mean():.4f}; shuffled nights: maximum {np.median(mx):.0f} ({np.max(mx):.0f} largest of {len(mx)}), at 1.979 larger in {np.mean(np.array(nr) >= G[near].max()):.3f}")
        print("     aliases", {f"{x:.3f}": f"{gain(t, y, x * (1 + np.linspace(-1, 1, 41) * 2 * x / T))[0].max():.0f}" for x in al}, flush=True)
