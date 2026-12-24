"""Velocity of the red dwarf 312030271703261440 from its 44 Gaia RVS epoch spectra (S/N 0.7 each, no DR4 velocity). All spectra are fitted together: template (bright M4 dwarfs, own frame) shifted by gamma + s * v_orbit(t), with v_orbit from the astrometric orbit (sign of the node free). -> out/hwrvs.txt
Controls: the same code on bright M dwarfs with noise added to the target's level (gamma recovered, s for a made-up orbit recovered)."""
import sys, numpy as np, pandas as pd; sys.path.insert(0, '.'); sys.path.insert(0, 'nodes/heavy-white-dwarf-beside-red-dwarf'); from gdr4 import epochs as E; import light as Li
C = 299792.458; W = 846 + .025 * np.arange(961); out = open('programs/planets/out/hwrvs.txt', 'w'); S = 312030271703261440
def say(*a): print(*a, flush=True); print(*a, file=out, flush=True)
def spec(s):
    d = E.fetch([s], 'EPOCH_SPECTRUM_RVS')[s]; f, e = np.stack([E._arr(x) for x in d.flux]), np.stack([E._arr(x) for x in d.flux_error]); g = np.sign(np.nanmedian(e, 1))[:, None]; g[g == 0] = 1; f, e = f * g, abs(e); k = np.isfinite(f).mean(1) > .5; t = pd.to_numeric(d.obs_time_rv).values / 365.25 - 7.5; w = np.where(np.isfinite(f * e) & (e > 0), 1 / np.where(e > 0, e, 1) ** 2, 0); return np.nan_to_num(f)[k], w[k], t[k]
T = pd.read_csv('data/planets/hwd/rvstpl.csv').set_index('source_id'); ids = [s for s in T.index if __import__('os').path.exists(f'data/cache/epoch/EPOCH_SPECTRUM_RVS/{s}.parquet')]
def norm(f, w): x = np.linspace(-1, 1, 961); c = np.polynomial.polynomial.polyfit(x, f, 3, w=np.sqrt(w)); return np.polynomial.polynomial.polyval(x, c)
TP = {}
for s in ids:
    f, w, t = spec(s); a = (f * w).sum() / w.sum(); m = (f * w).sum(0) / np.maximum(w.sum(0), 1e-30); m /= np.median(m[50:-50]); v = T.radial_velocity[s]; TP[s] = np.interp(W, W / (1 + v / C), m)
say('templates', len(TP), 'bp_rp', T.bp_rp[ids].round(2).tolist()); tt = np.mean(list(TP.values()), 0)
def chi(f, w, v, tpl, deg=1):
    """chi2 gain of template at velocity v (per spectrum), continuum = template x straight line"""
    g = 0.; x = np.linspace(-1, 1, 961); k = slice(15, -15)
    for i in range(len(f)): y = np.interp(W, W * (1 + v[i] / C), tpl); X = np.stack([y * x ** n for n in range(deg + 1)], -1)[k]; w_ = w[i][k]; N = (X * w_[:, None]).T @ X; q = X.T @ (w_ * f[i][k]); g += q @ np.linalg.solve(N + 1e-9 * np.eye(deg + 1) * N[0, 0], q)
    return g
def gamma(f, w, tpl, vo=None, s=0.): V = np.arange(-160, 161, 2.); c = np.array([chi(f, w, np.full(len(f), v) + (0 if vo is None else s * vo), tpl) for v in V]); return V, c
def peak(V, c): i = int(np.clip(c.argmax(), 1, len(c) - 2)); p = np.polyfit(V[i - 1:i + 2] - V[i], c[i - 1:i + 2], 2); return V[i] - p[1] / 2 / p[0], (-1 / p[0]) ** .5, c.max()
f, w, t = spec(S); sn = np.median((f * np.sqrt(w))[:, 100:-100]); say('target', len(f), 'spectra, median S/N per bin %.2f' % sn)
o = np.load('data/planets/hwd/orbit.npz'); b = pd.read_parquet('data/planets/hwd/epochs.parquet'); fo = Li.orbit(b, (float(o['P']), float(o['e']), float(o['ph'])), float(o['j'])); A, B, F, G = fo['lin'][5:9]; ws, wd_ = np.arctan2(B - F, A + G), np.arctan2(-B - F, A - G); om = (ws + wd_) / 2; si = np.sin(np.radians(fo['inc'])); a_au = fo['a'] / fo['plx']
def vorb(t): h = 2e-4; z = lambda t_: (lambda x, y: a_au * si * (np.sin(om) * x + np.cos(om) * y))(*Li.xy(t_, fo['P'], fo['e'], fo['ph'])); return 4.74047 * (z(t + h) - z(t - h)) / (2 * h)
chk = np.hypot(A, B) ** 2; say('orbit check: a %.2f mas, size from angles %.3f' % (fo['a'], fo['a'] ** 2 * (np.cos(om) ** 2 + np.sin(om) ** 2 * np.cos(np.radians(fo['inc'])) ** 2) / chk), 'half range of the velocity if dark %.1f km/s' % (np.ptp(vorb(np.linspace(-3, 3, 800))) / 2), 'at the visits', vorb(t).round(1).min(), vorb(t).round(1).max())
vo = vorb(t); V, c = gamma(f, w, tt); g0 = peak(V, c); s2 = np.sort(c)[::-1]; far = c[abs(V - g0[0]) > 30]; say('constant velocity: %.1f +- %.1f km/s, gain over the best value further than 30 km/s away %.1f' % (*g0[:2], c.max() - far.max()))
def two(f, w, tpl, vo):
    SG = np.arange(-3, 3.01, .25); VG = np.arange(-160, 161, 4.); M = np.array([[chi(f, w, v + s * vo, tpl) for v in VG] for s in SG]); return SG, VG, M
SG, VG, M = two(f, w, tt, vo); i, j_ = np.unravel_index(M.argmax(), M.shape); say('with the orbit: scale s = %.2f (1 = dark, -1 = other node; 1.09 = shining), gamma %.0f, gain %.1f over a constant velocity' % (SG[i], VG[j_], M.max() - c.max())); pr = M.max(1); say('chi2 gain against s, relative to s = 0:', dict(zip(SG[::2].tolist(), (pr - pr[len(SG) // 2]).round(1)[::2].tolist())))
for q in ids[:4]: g = peak(*gamma(f, w, TP[q])); say('   template', q, 'gamma %.1f +- %.1f' % g[:2])
rng = np.random.default_rng(3); R = []
for r in range(24):
    q = ids[r % len(ids)]; f1, w1, t1 = spec(q); k = rng.choice(len(f1), len(f), replace=True); y = f1[k]; y = y / np.median(y, 1)[:, None]; v_ = np.array([np.interp(W, W * (1 + z / C), row) for z, row in zip(vo, y)]); lev = np.median(f[:, 100:-100], 1)[:, None]; noise = np.where(w > 0, 1 / np.sqrt(np.maximum(w, 1e-30)), 0); fk = np.where(w > 0, v_ * max(np.median(lev), .1) + noise * rng.standard_normal(w.shape), 0); tp = np.mean([TP[z] for z in ids if z != q], 0); a = peak(*gamma(fk, w, tp, vo, 1.)); SG, VG, M1 = two(fk, w, tp, vo) if r < 12 else (SG, VG, M1); i, j_ = np.unravel_index(M1.argmax(), M1.shape); R.append((a[0] - T.radial_velocity[q], a[1], SG[i]))
R = np.array(R); say('controls (bright stars made as faint, orbit added): velocity error mean %.1f, scatter %.1f km/s (formal %.1f); recovered s of 12:' % (R[:, 0].mean(), R[:, 0].std(), np.median(R[:, 1])), np.sort(R[:12, 2]))
