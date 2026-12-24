"""Heat of a star's surroundings from AllWISE W3 and W4, against the photosphere expected from K, colour and metal content. Black-body constants of Wright et al. 2010, bolometric correction of Andrae et al. 2018."""
import numpy as np
H = 6.62607e-34; C = 2.99792e8; KB = 1.380649e-23; SB = 5.670374e-8
LAM = {"w3": 11.5608e-6, "w4": 22.0883e-6}; F0 = {"w3": 31.674e-26, "w4": 8.363e-26}; ZP = {"w3": 18.0, "w4": 13.0}
TT = np.array([100, 141, 200, 283, 400, 566, 800.]); FC = {"w3": [2.6588, 1.4002, 1.0006, .8791, .8622, .8833, .9125], "w4": [1.0032, .9852, .9833, .9865, .9903, .9935, .9958]}
fc = lambda b, T: np.interp(np.log(T), np.log(TT), FC[b])
def bnu(lam, T): nu = C / lam; return 2 * H * nu ** 3 / C ** 2 / np.expm1(H * nu / KB / T)
def heat(b, F, T): return F * SB * T ** 4 / (np.pi * bnu(LAM[b], T) * fc(b, T))          # band flux density -> W/m2 of a black body of temperature T
def light(g, teff):                                                                      # light of the star at the Earth, W/m2
    T = np.clip(teff, 3400, 7900); x = T - 5772.; a = 6e-2 + 6.731e-5 * x - 6.647e-8 * x ** 2 + 2.859e-11 * x ** 3 - 7.197e-15 * x ** 4; b = 1.749 + 1.977e-3 * x + 3.737e-7 * x ** 2 - 8.966e-11 * x ** 3 - 4.183e-14 * x ** 4
    return 2.518021e-8 * 10 ** (-.4 * (g + np.where(T >= 4000, a, b)))
def photosphere(d, M):
    x = (d.bp_rp.values - 1.2) / .3; m = np.nan_to_num(d.mh.values.astype(float)); X = np.c_[np.ones(len(d)), x, x ** 2, x ** 3, x ** 4, m, m * x, m * x * x]
    for b in ("w3", "w4"):
        c = M[b]; p = 10 ** (-.4 * (d.k_m_2mass.astype(float) - ZP[b])) * 10 ** (.4 * (X[:, :len(c) - 1] @ c[:-1])); f, e = d[b + "flux"].astype(float), d[b + "sigflux"].astype(float)
        d["p" + b] = p; d["e" + b] = np.sqrt(e ** 2 + (c[-1] * p) ** 2); d["x" + b] = (f - p) / d["e" + b]; d["ok" + b] = (d.cc_flags.str[int(b[1]) - 1] == "0") & (d.ext_flg == "0") & np.isfinite(f) & np.isfinite(p) & (e > 0)
    return d
def energy(d):
    """R = heat / light still seen. Temperature from W3/W4 if both show an excess, else the lowest R between 100 and 600 K."""
    fb = light(d.phot_g_mean_mag, d.teff); f = {b: (d[b + "flux"] - d["p" + b]) * 10 ** (-.4 * ZP[b]) * F0[b] for b in ("w3", "w4")}; T = np.geomspace(60, 1000, 80); q = np.array([heat("w4", 1., t) / heat("w3", 1., t) for t in T])
    Tb = np.interp((f["w3"].clip(1e-40) / f["w4"].clip(1e-40)).values, q, T); two = (d.xw3 > 3) & (d.xw4 > 3); lo, lo4 = [min(heat(b, 1., t) for t in np.arange(100, 601, 10)) for b in ("w3", "w4")]
    d["T"] = np.where(two, Tb, np.nan); d["R"] = np.where(two, heat("w4", f["w4"].values, Tb) / fb, np.where(d.xw3 >= d.xw4, lo * f["w3"] / fb, lo4 * f["w4"] / fb)); d["need"] = 2.5 * np.log10(1 + d.R.clip(0)); return d
def cover(d, R, T):
    """the same stars with a cover of temperature T that gives R times the light still seen"""
    d = d.copy(); dm = 2.5 * np.log10(1 + R); fb = light(d.phot_g_mean_mag, d.teff) / (1 + R)
    for b in ("w3", "w4"):
        h = R * fb / heat(b, 1., T) / F0[b] / 10 ** (-.4 * ZP[b]); d[b + "flux"] = d[b + "flux"] / (1 + R) + h; d["p" + b] /= 1 + R; d["e" + b] = np.hypot(d["e" + b], .03 * h); d["x" + b] = (d[b + "flux"] - d["p" + b]) / d["e" + b]
    d["missing"] += dm; d["phot_g_mean_mag"] += dm; return energy(d)
