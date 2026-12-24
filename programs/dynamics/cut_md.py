"""Goal K, red dwarf hosts: shared functions (host mass from M_K, companion mass if dark, mass-free selection, light test, leakage)."""
import os, sys, warnings, numpy as np, pandas as pd; os.environ["FEAT"] = "B"; warnings.filterwarnings("ignore"); sys.path[:0] = ["programs/dynamics", "."]
import lightfam as F
D = "data/dynamics/cut/"; YR = 365.25; MB = [-.642, -.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4]      # Mann et al. 2019, table 6, n = 5
CUT, NOR = (.30, .47), (.52, .75); BINS = ((.3, 1), (1, 2), (2, 3), (3, 5.5)); S0, PL = 20., 30.
mann = lambda mk: 10**sum(b * (np.asarray(mk) - 7.5)**i for i, b in enumerate(MB))
A = lambda m, M: m / (m + M)**(2 / 3)
def comp(f, M, it=80):
    """companion mass if dark, from f = a0^3/P^2 (au, yr)"""
    m = np.full(np.shape(f), .5)
    for _ in range(it): m = np.cbrt(f * (M + m)**2)
    return m
def hosts():
    d = pd.read_parquet(D + "md_hosts.parquet"); m, e = F.clean(d.assign(azero_gspphot=0.)); d["azero_gspphot"] = 0.; d["Kc"], d["eK"] = m[:, 5], e[:, 2]; d["nir"] = np.isfinite(m[:, :6]).all(1); d["MK"] = d.Kc + 5 * np.log10(d.parallax) - 10; d["m1"] = mann(d.MK); d["Py"] = d.period / YR
    d["base"] = d.nir & d.m1.between(.30, .62) & d.MK.between(4.6, 9) & (d.parallax / d.parallax_error > PL) & d.Py.between(.3, 5.5) & (d.period_error / d.period < .05) & d.solution_type.isin(["Orbital", "AstroSpectroSB1"]) & (d.eK < .06); d["sa"] = d.a0 / d.significance; return d
def add_m2(d):
    """opens the companion masses: only after the freeze"""
    d["m2"] = comp((d.a0 / d.parallax)**3 / d.Py**2, d.m1); d["S38"] = d.significance * A(.38, d.m1) / A(d.m2, d.m1); d["A"] = A(d.m2, d.m1); d["eA"] = d.A * np.sqrt(1 / d.significance**2 + (d.parallax_error / d.parallax)**2 + .015**2); return d
def s38(d): return A(.38, d.m1) * d.Py**(2 / 3) * d.parallax / d.sa      # the same quantity without the companion mass (needs only host, period, distance, error)
def wdmass(n, g, kind="normal"):
    """true white dwarf masses: ordinary (Gaussian peak at 0.60 plus a heavy tail, nothing below 0.53) or stripped (flat 0.30 to 0.47)"""
    if kind == "cut": return g.uniform(.30, .47, n)
    x = np.where(g.random(n) < .85, g.normal(.60, .045, 4 * n)[:n], .62 + g.exponential(.12, n)); b = (x < .53) | (x > 1.2)
    while b.any(): x[b] = g.normal(.60, .045, b.sum()); b = (x < .53) | (x > 1.2)
    return x
def observe(d, m, g, sm=.03, off=0.):
    """what the pipeline would give for a dark companion of true mass m beside host d: measured companion mass and S38"""
    n = len(d); M = d.m1.values * np.exp(off + sm * g.normal(size=n)); a = A(m, M) * d.Py.values**(2 / 3) * d.parallax.values; ao = a + d.sa.values * g.normal(size=n); px = d.parallax.values * (1 + (d.parallax_error / d.parallax).values * g.normal(size=n)); return comp((ao / px)**3 / d.Py.values**2, d.m1.values), A(.38, d.m1.values) * d.Py.values**(2 / 3) * px / d.sa.values
# ---- zone where no combination of red dwarfs can fake the companion (cut_zone2.py, faint stars 0.3 mag underluminous), plus 0.02
wlow = lambda m1: np.maximum(.30, np.interp(m1, [.44, .48, .52, .56, .60], [.263, .314, .367, .423, .483]) + .02)
def cool():
    """absolute G of a white dwarf against mass and log age (Montreal tables, hydrogen)"""
    from scipy.interpolate import RegularGridInterpolator as RG
    ms = np.arange(.3, 1.21, .05); la = np.linspace(6.5, 10.1, 80); Z = []
    for m in ms:
        r = []
        for l in open(f"data/dynamics/cool/t/Table_Mass_{m:.2f}").read().split("\n")[2:]:
            x = l.split()
            if len(x) != 49: break
            r.append((np.log10(max(float(x[-1]), 1)), float(x[37])))
        r = np.array(sorted(r)); Z.append(np.interp(la, r[:, 0], r[:, 1]))
    return RG((ms, la), np.array(Z), bounds_error=False, fill_value=None)
def observe_lit(d, m, g, sm=.03, off=0., slow=1., tmax=9., third=.05):
    """observe() with the light of the white dwarf (cooling age uniform 0 to tmax Gyr; slow = factor by which stripped cores cool slower) and, for a share `third` of the hosts, a second red dwarf inside the host"""
    n = len(d); M = d.m1.values * np.exp(off + sm * g.normal(size=n)); age = g.random(n) * tmax * 1e9 / np.where(m < .5, slow, 1.); G = COOL(np.c_[np.clip(m, .3, 1.2), np.log10(np.clip(age, 3e6, None))]); l = 10**(-.4 * (G - (d.phot_g_mean_mag + 5 * np.log10(d.parallax) - 10).values))
    h = g.random(n) < third; b = M * g.uniform(.3, 1, n); Mt = np.where(h, M * .93 + b * .8, M); a = np.abs(m / (m + Mt) - l / (1 + l)) * (m + Mt)**(1 / 3) * d.Py.values**(2 / 3) * d.parallax.values
    ao = a + d.sa.values * g.normal(size=n); px = d.parallax.values * (1 + (d.parallax_error / d.parallax).values * g.normal(size=n)); return comp((ao / px)**3 / d.Py.values**2, d.m1.values), A(.38, d.m1.values) * d.Py.values**(2 / 3) * px / d.sa.values, l
COOL = cool()
# ---- blue excess: light of a young white dwarf shows in BP. BP-RP predicted from RP-K, J-K, H-K, M_K of quiet red dwarfs
def cool3():
    from scipy.interpolate import RegularGridInterpolator as RG
    ms = np.arange(.3, 1.21, .05); la = np.linspace(6.5, 10.1, 80); Z = []
    for m in ms:
        r = []
        for l in open(f"data/dynamics/cool/t/Table_Mass_{m:.2f}").read().split("\n")[2:]:
            x = l.split()
            if len(x) != 49: break
            r.append((np.log10(max(float(x[-1]), 1)), float(x[37]), float(x[38]), float(x[39])))
        r = np.array(sorted(r)); Z.append(np.stack([np.interp(la, r[:, 0], r[:, j]) for j in (1, 2, 3)], -1))
    return RG((ms, la), np.array(Z), bounds_error=False, fill_value=None)
COOL3 = cool3()
def bfeat(m, plx): return np.c_[m[:, 2] - m[:, 5], m[:, 3] - m[:, 5], m[:, 4] - m[:, 5], m[:, 5] + 5 * np.log10(plx) - 10]
def btrain(q):
    from sklearn.pipeline import make_pipeline; from sklearn.preprocessing import PolynomialFeatures, StandardScaler; from sklearn.linear_model import HuberRegressor
    m, e = F.clean(q); x = bfeat(m, q.parallax.values); y = m[:, 1] - m[:, 2]; k = np.isfinite(x).all(1) & np.isfinite(y); p = make_pipeline(StandardScaler(), PolynomialFeatures(3, include_bias=False), StandardScaler(), HuberRegressor(max_iter=2000)); p.fit(x[k], y[k]); return p
def blue(p, m, plx): x = bfeat(m, plx); k = np.isfinite(x).all(1); r = np.full(len(x), np.nan); r[k] = (m[k, 1] - m[k, 2]) - p.predict(x[k]); return r
