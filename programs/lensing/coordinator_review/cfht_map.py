"""Coordinator check, own code: quasar (mean star) + galaxy (three round to elliptical Gaussians, seeing-convolved) per exposure; then the gain from ONE extra point at every place of a grid, first without image 3, then with it."""
import warnings; warnings.simplefilter('ignore')
import sys, numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import shift as sh, gaussian_filter
from scipy.optimize import least_squares, nnls
sys.path.insert(0, 'nodes/gaia-dr4-hidden-quad-lens-j1528')
from ground_images import tap
N = 'nodes/gaia-dr4-hidden-quad-lens-j1528/cache/'; R = 14; yy, xx = np.mgrid[-R:R + 1, -R:R + 1]
q0 = tap("select ra, dec from gaiadr4.gaia_source where source_id=1375260416649354240").iloc[0]; ra, de = q0.ra, q0.dec; c = np.cos(np.radians(de))
st = tap(f"select ra, dec, phot_g_mean_mag as gmag from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{ra},{de},0.12)) and phot_g_mean_mag > 17.3 and phot_g_mean_mag < 19.8")
fr = []
for f in ('2159332p', '2159191p'):
    for h in fits.open(N + f + '.fits'):
        if h.data is None or h.data.ndim != 2: continue
        w = WCS(h.header); x, y = map(float, w.all_world2pix(ra, de, 0))
        if 30 < x < h.data.shape[1] - 30 and 30 < y < h.data.shape[0] - 30: break
    d = h.data.astype(float); bg = d[int(y) - 90:int(y) + 91, int(x) - 90:int(x) + 91]; d -= np.median(bg); sky = 1.4826 * np.median(np.abs(bg - np.median(bg))); g = float(h.header.get('GAIN', 1.6))
    J = np.array([np.subtract(w.all_world2pix(ra + 1 / 3600 / c, de, 0), (x, y)), np.subtract(w.all_world2pix(ra, de + 1 / 3600, 0), (x, y))]).T.reshape(2, 2)
    U = []; sx, sy = w.all_world2pix(st.ra, st.dec, 0)
    for X, Y in zip(sx, sy):
        i, j = int(round(X)), int(round(Y))
        if min(i, j) < 20 or i > d.shape[1] - 20 or j > d.shape[0] - 20 or np.hypot(X - x, Y - y) < 40 or np.hypot(X - x, Y - y) > 1200: continue
        S = d[j - R:j + R + 1, i - R:i + R + 1]
        if S.max() > 45000 or not np.isfinite(S).all(): continue
        px, py = 0., 0.
        for _ in range(15): G = np.exp(-((xx - px) ** 2 + (yy - py) ** 2) / 8) * S; px += 1.4 * ((G * xx).sum() / G.sum() - px); py += 1.4 * ((G * yy).sum() / G.sum() - py)
        u = sh(S, (-py, -px), order=5); U.append(u / u[np.hypot(xx, yy) < 8].sum())
    U = np.array(U); m = np.median(U, 0); k = np.abs(U - m).sum((1, 2)); P = U[k <= np.sort(k)[min(11, len(k) - 1)]].mean(0)
    a, b = int(round(x)), int(round(y)); D = d[b - R:b + R + 1, a - R:a + R + 1]; e = np.sqrt(sky ** 2 + np.maximum(D, 0) / g + (.02 * np.maximum(D, 0)) ** 2)
    fr.append(dict(D=D, e=e, P=P, J=J, o=np.array([x - a, y - b]), n=min(12, len(U)), name=f, sig0=np.sqrt((P > P.max() / 2).sum() / np.pi) / 1.177))
Jinv = [np.linalg.inv(F['J']) for F in fr]
def pt(F, E, Nn): p = F['o'] + F['J'] @ [E, Nn]; return sh(F['P'], (p[1], p[0]), order=5)
def cols(F, Ji, o, G):
    p = F['o'] + F['J'] @ (np.array(o) + G[:2]); e, n = np.einsum('ij,jkl', Ji, np.array([xx - p[0], yy - p[1]])); q, pa = G[2], G[3]; u = e * np.sin(pa) + n * np.cos(pa); v = e * np.cos(pa) - n * np.sin(pa); s0 = F['sig0'] * .187; A = [pt(F, *o)]
    for s in (.12, .35, .9): A.append(np.exp(-.5 * (u * u / (s * s + s0 ** 2) + v * v / (s * s * q * q + s0 ** 2))))
    return A
def run(p, extra=(), full=False):
    G = p[4:8]; out = []; T = []
    for i, F in enumerate(fr):
        o = p[2 * i:2 * i + 2]; A = cols(F, Jinv[i], o, G) + [pt(F, o[0] + x, o[1] + y) for x, y in extra] + [np.ones_like(xx) * 1., -np.ones_like(xx) * 1.]
        e, n = np.einsum('ij,jkl', Jinv[i], np.array([xx - F['o'][0], yy - F['o'][1]])); m = np.hypot(e, n) < 2.4; M = np.array([(a / F['e'])[m] for a in A]).T; z = (F['D'] / F['e'])[m]; cc, _ = nnls(M, z); out.append(z - M @ cc); T.append((cc, M, z))
    return (np.concatenate(out), T) if full else np.concatenate(out)
gx = np.arange(-2.0, 2.01, .1); extra = []
for step in ('no extra point', 'image 3 in the model', 'images 3 and 4 in the model'):
    f = lambda p, k=len(extra): run(p, [tuple(p[8 + 2 * i:10 + 2 * i]) for i in range(k)])
    r = least_squares(f, [0, 0, 0, 0, -.82, .38, .9, 1.] + [v for t in extra for v in t], bounds=([-.4] * 4 + [-1.3, -.1, .3, -4] + [-2.3] * 2 * len(extra), [.4] * 4 + [-.3, .9, 1, 4] + [2.3] * 2 * len(extra)), x_scale=[.02] * 4 + [.05, .05, .2, .5] + [.05] * 2 * len(extra))
    k = len(extra); ex = [tuple(r.x[8 + 2 * i:10 + 2 * i]) for i in range(k)]; res, T = run(r.x, ex, True); chi = (res ** 2).sum(); best = []
    for E in gx:
        for Nn in gx:
            if np.hypot(E, Nn) > .7 and np.hypot(E, Nn) < 2.1: q = (run(r.x, ex + [(E, Nn)]) ** 2).sum(); best.append((chi - q, round(E, 1), round(Nn, 1)))
    best.sort(reverse=True); far = [best[0]]
    for t in best:
        if all(np.hypot(t[1] - u[1], t[2] - u[2]) > .5 for u in far): far.append(t)
        if len(far) == 5: break
    fl = [[round(-2.5 * np.log10(max(cc[4 + i], 1e-9) / cc[0]), 2) for cc, _, _ in T] for i in range(k)]
    print(f"{step}: chi2 {chi:.0f} for {len(res)} pixels; points {[(round(a, 2), round(b, 2)) for a, b in ex]}, magnitudes below the pair per exposure {fl}; best places for one more point (chi2 gain, E, N): {[(round(t[0]), float(t[1]), float(t[2])) for t in far]}")
    extra = ex + [(best[0][1], best[0][2])]
