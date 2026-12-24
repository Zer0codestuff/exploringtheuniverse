"""Radio: VLBI position (Radio Fundamental Catalogue) and VLBA visibilities (astrogeo.org) of J0111+1713. Is there a second core at the place of B?"""
import os, time, requests, numpy as np; from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); CACHE = HERE + "/cache/"; os.makedirs(CACHE, exist_ok=True); mas = np.pi / 180 / 3.6e6
def get(url, name):
    f = CACHE + name
    if not os.path.exists(f):
        for k in range(5):
            try: b = requests.get(url, timeout=300); b.raise_for_status(); break
            except requests.RequestException: time.sleep(5 * 2 ** k)
        else: raise RuntimeError("no answer: " + url)
        open(f, "wb").write(b.content)
    return f
def position(name):
    for l in open(get("https://astrogeo.org/sol/rfc/rfc_2026d/rfc_2026d_cat.txt", "rfc.txt")):
        if l[4:14] == name: s = -1 if l[42] == "-" else 1; return 15 * (int(l[26:28]) + int(l[29:31]) / 60 + float(l[32:41]) / 3600), s * (int(l[43:45]) + int(l[46:48]) / 60 + float(l[49:57]) / 3600), float(l[59:65]), float(l[66:72])
def second_core(band, E, N, seed=1):
    """returns core flux (mJy), brightest flux within 6 mas of (E, N), the same at 30 other angles, and the 95% limit on B / core from injected cores"""
    u0 = "https://astrogeo.org/images/J0111+1713/J0111+1713_%s_2016_05_30_pet_" % band; h = fits.open(get(u0 + "vis.fits", band + "_vis.fits")); c = fits.open(get(u0 + "map.fits", band + "_map.fits"))[1].data; g = h[0].data; H = h[0].header; P = [H[f"PTYPE{i}"] for i in range(1, H["PCOUNT"] + 1)]; ff = H["CRVAL4"] + np.array(h[1].data["IF FREQ"]).ravel(); bw = abs(np.array(h[1].data["TOTAL BANDWIDTH"]).ravel())
    u, v = [np.array(g.par([i for i, p in enumerate(P) if p.startswith(k)][0]), float) for k in ("UU", "VV")]; it = np.array(g.par("INTTIM"), float); d = np.array(g.data)[:, 0, 0, :, 0, 0, :]; V = d[..., 0] + 1j * d[..., 1]; W = np.maximum(d[..., 2], 0); U, X = u[:, None] * ff, v[:, None] * ff; M = sum(a * np.exp(2j * np.pi * (U * np.radians(x) + X * np.radians(y))) for a, x, y in zip(c["FLUX"], c["DELTAX"], c["DELTAY"])); R = V - M; om = 7.292e-5
    def core(e, n): tau = u * e * mas + v * n * mas; return np.sinc(tau[:, None] * bw) * np.sinc((om * np.hypot(u, v) * np.hypot(e, n) * mas * it)[:, None] * ff) * np.exp(2j * np.pi * tau[:, None] * ff)      # bandwidth and time smearing
    def flux(R, e, n): T = core(e, n); return (W * (R * T.conj()).real).sum() / (W * abs(T) ** 2).sum()
    grid = [(a, b) for a in np.arange(-6, 6.1, .5) for b in np.arange(-6, 6.1, .5)]; look = lambda R, e, n: max(flux(R, e + a, n + b) for a, b in grid); s = np.hypot(E, N); th = np.random.default_rng(seed).uniform(0, 2 * np.pi, 30); at = [(s * np.sin(q), s * np.cos(q)) for q in th]; S = c["FLUX"].sum(); b = look(R, E, N); z = [look(R, *p) for p in at]; t = max(np.percentile(z, 95), b); lim = None
    for x in np.arange(.005, .1, .005):
        if np.mean([look(R + x * S * core(*p), *p) > t for p in at[:10]]) >= .95: lim = x; break
    return S * 1e3, b * 1e3, np.array(z) * 1e3, lim, np.mean([look(R + .2 * S * core(*p), *p) for p in at[:5]]) / S
