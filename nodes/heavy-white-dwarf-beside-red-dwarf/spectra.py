"""Archive spectra used by verify.py: LAMOST for the red dwarf with its hidden companion, DESI DR1 for the wide white dwarf. White dwarf models: Koester 2010, from the SVO theory server."""
import gzip, io, re, numpy as np, light as L; from concurrent.futures import ThreadPoolExecutor; from scipy.ndimage import gaussian_filter1d; from scipy.optimize import least_squares; from scipy.interpolate import RegularGridInterpolator as RGI
from astropy.io import fits; WK = np.arange(3500, 7000, 1.); C = 299792.458; vac = lambda w: w * (1.0002735182 + 131.4182 / w ** 2 + 2.76249e8 / w ** 4)
def koester(T0, T1, g0, g1):
    u = 'https://svo2.cab.inta-csic.es/theory/newov2/ssap.php?model=koester2'; t = L.web(u + f'&teff_min={T0}&teff_max={T1}&logg_min={g0}&logg_max={g1}').text; F = re.findall(r'<TR>\s*<TD>(\d+)</TD><TD>([\d.]+)</TD>.*?(https://svo2[^\]]*)\]\]', t, re.S)
    def get(a): v = np.array(re.findall(r'<TD>([\d.eE+-]+)</TD>\s*<TD>([\d.eE+-]+)</TD>', L.web(a[2]).text), float); return float(a[0]), float(a[1]), np.interp(WK, v[:, 0], v[:, 1])
    with ThreadPoolExecutor(3) as p: return list(p.map(get, F))
def lamost(o): t = fits.open(io.BytesIO(gzip.decompress(L.web(f'http://www.lamost.org/dr10/v2.0/spectrum/fits/{o}').content)))[1].data; return tuple(np.ravel(t[c]).astype(float) for c in ('WAVELENGTH', 'FLUX', 'IVAR'))
def share(n=14):
    """share of a hot white dwarf (24,000 K, log g 9.25) at 4700 A in the LAMOST spectrum. Red dwarf: spectra of 7 single stars of type M4 from the same instrument; smooth cubic for the calibration; hydrogen emission lines left out. Controls: the single stars with the noise of the target."""
    W = np.arange(3950, 5650, 1.5); h = next(f for T, g, f in koester(24000, 24000, 9.25, 9.25)); h = gaussian_filter1d(np.interp(W, vac(WK), h), 2); h /= np.interp(4700, W, h); mask = np.min([abs(W - vac(c)) for c in (4861.35, 4340.47, 4101.74, 3970.07)], 0) > 12; X4 = np.stack([((W - 4800) / 850) ** k for k in range(4)], -1)
    def on(o): w, f, v = lamost(o); k = v > 0; return np.interp(W, w[k], f[k]), np.interp(W, w, v)
    T = [on(o)[0] for o in (316308087, 202811209, 350201094, 102506007, 651412239, 132014098, 294905070)]; y, iv = on(7710060); s = np.sqrt(iv * 1.5) * mask
    def fit(y, t):
        c = []
        for f in np.arange(0, .95, .01): m = ((1 - f) * t / np.interp(4700, W, t) + f * h)[:, None] * X4; q = np.linalg.lstsq(m * s[:, None], y * s, rcond=None)[0]; c.append((((y - m @ q) * s) ** 2).sum())
        return np.argmin(c) / 100, c[0] - min(c)
    g = np.random.default_rng(1); K = []
    for r in range(n): a = r % 7; yy = T[a] / np.median(T[a]) * np.median(y) + g.standard_normal(len(W)) / np.sqrt(np.maximum(iv, 1e-9)); K.append(np.median([fit(yy, T[b]) for b in range(7) if b != a], 0))
    return np.array([fit(y, t) for t in T]), np.array(K)
def wide():
    """temperature and log g of the wide white dwarf from the hydrogen lines (DESI DR1, target 39628473047715968); rows read by range request"""
    import fsspec; h = fits.open('https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/healpix/main/bright/22/2217/coadd-main-bright-2217.fits', use_fsspec=True, fsspec_kwargs=dict(block_size=2 ** 20, cache_type='readahead'), lazy_load_hdus=True); i = int(np.where(h['FIBERMAP'].data['TARGETID'] == 39628473047715968)[0][0]); w, f, iv = (np.concatenate([np.asarray(h[a + '_' + n].data if n == 'WAVELENGTH' else h[a + '_' + n].section[i, :], float) for a in 'BR']) for n in ('WAVELENGTH', 'FLUX', 'IVAR'))
    M = koester(13000, 18000, 8, 8.75); uT, ug = (np.unique([m[k] for m in M]) for k in (0, 1)); Z = np.full((len(uT), len(ug), len(WK)), np.nan)
    for T, g, m in M: Z[np.searchsorted(uT, T), np.searchsorted(ug, g)] = m
    I = RGI((uT, ug), Z); LN = ((6564.6, 160), (4862.7, 130), (4341.7, 95), (4102.9, 70), (3971.2, 50), (3890.2, 32), (3836.5, 24))
    def res(p):
        r = []; m0 = gaussian_filter1d(I((p[0], p[1])), .75)
        for c, d in LN: k = (abs(w - c) < d) & (iv > 0); x, y, s = w[k], f[k], np.sqrt(iv[k]); m = np.interp(x, vac(WK) * (1 + p[2] / C), m0); X = np.stack([m, m * (x - c) / d], -1); r.append((y - X @ np.linalg.lstsq(X * s[:, None], y * s, rcond=None)[0]) * s)
        return np.concatenate(r)
    b = min((least_squares(res, [T, 8.4, 50], bounds=([13001, 8.0, -300], [17999, 8.74, 400]), x_scale=[300, .05, 10]) for T in (14000, 16000)), key=lambda r: r.cost); return b.x, np.sqrt(np.diag(np.linalg.inv(b.jac.T @ b.jac)) * max(1, 2 * b.cost / len(b.fun)))
