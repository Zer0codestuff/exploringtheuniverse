"""Re-derive the headline numbers about HD 7977 from public data (Gaia DR4 epochs, epoch images and residual image; Tycho-2). About 15 minutes; option --quick skips the image fit (4 minutes).
Needs numpy, scipy, pandas, pyarrow, numba, requests, astropy. Downloads are cached in ./cache."""
import os, sys, numpy as np, pandas as pd
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "lib")); K = os.path.join(H, "cache")
import gdr4.epochs as ep, gdr4.tap as tp
ep.CACHE, tp.CACHE = K + "/epoch", K + "/tap"; os.makedirs(tp.CACHE, exist_ok=True); os.makedirs(K + "/img", exist_ok=True)
from gdr4 import fit
import galorb, hd7977 as h7, hd7977c as hc, epimg_fit as F, epimg_get as G, resimg as R
os.makedirs(K + "/res", exist_ok=True); F.O = G.O = K + "/img"; R.OUT = K + "/res"; F.LSF = H + "/epimg_lsf.npz"; S = h7.S; q = lambda x: "%.2f [%.2f, %.2f]" % tuple(np.percentile(x, [50, 5, 95]))
# 0. integrator control
g = tp.tap_async("select ra,dec,parallax,tentative_parallax_bias,pmra,pmdec,radial_velocity from gaiadr4.gaia_source where source_id=4270814637616488064", poll=2, verbose=False).iloc[0]
t, d, v = galorb.perihelion(g.ra, g.dec, g.parallax - g.tentative_parallax_bias, g.pmra, g.pmdec, g.radial_velocity); print("control Gl 710: d = %.3f pc at %.3f Myr (published DR4 value 0.0527 pc at 1.279 Myr)" % (d[0], t[0]))
# 1. acceleration
b = ep.load(S); f5, f7 = fit.linear(b, 1), fit.linear(b, 2); a = f7["p"]; e = f7["err"]
print("1. %d transits, delta lnL %.1f for an acceleration of %.3f +- %.3f, %.3f +- %.3f mas/yr^2 (position angle %.0f)" % (len(b), f7["lnL"] - f5["lnL"], a["accra"], e["accra"], a["accdec"], e["accdec"], np.degrees(np.arctan2(a["accra"], a["accdec"])) % 360))
# 2. residual image: strongest source, and the same finder on the matched controls (table residual_controls.csv)
if R.get(S) is None: R.fetch([S], 1)
from scipy.ndimage import convolve
m = convolve(np.nan_to_num(R.get(S)["f"]), (np.hypot(*np.mgrid[-3:4, -3:4]) * 30 < 90).astype(float), mode="constant"); j = np.where((R.RR > 120) & (R.RR < 700), m, -1e9).argmax(); o = m.flat[j] - np.median(m[np.abs(R.RR - R.RR.flat[j]) < 45])
c = pd.read_csv(H + "/residual_controls.csv"); s = c[(c.sig < 3.5) & (c.ruwe < 1.2)]; print("2. residual image: source at %.0f mas, position angle %.0f, aperture %.0f e/s; matched single stars at least as strong: %d of %d (strongest %.0f)" % (R.RR.flat[j], R.PA.flat[j], o, (s.over >= o).sum(), len(s), s.over.max()))
# 3. the same source in the raw windows
if "--quick" not in sys.argv:
    G.get(S); z = np.load(F.LSF); st = F.Star(S, z["C"], lambda x: np.interp(np.abs(x), np.arange(12) * 50 + 25., z["sp"]))
    for mo in (False, True): p, cv, l = st.fit([-200, -125, 0, 0], mo); print("3. epoch images, %s: X %.1f Y %.1f mas, VX %.1f VY %.1f mas/yr, delta chi2 %.0f, flux ratio %.4f (dG %.2f)" % ("moving" if mo else "static", *p, l[0], l[1], -2.5 * np.log10(l[1])), flush=True)
    for n in (1, 2): p, cv, l = st.fit([-200, -125, 0, 0], False, st.d["fov"] == n); print("   field of view %d alone: X %.1f Y %.1f, flux ratio %.4f" % (n, p[0], p[1], l[1]))
    import epimg_plx as X; x, c2, mm, ee, _ = X.run(); print("   parallax relative to the primary %.1f +- %.1f mas (error x 1.8); a distant star would be at -13.3, delta chi2 lower by %.0f (/ 1.8^2)" % (mm, 1.8 * ee, c2[2] - c2[0]))
i = pd.read_csv(H + "/epimg_inj.csv"); i = i[i.n > 200]; w = lambda x: np.diff(np.percentile(x, [16, 84]))[0] / 2
print("   %d injections: flux %.4f +- %.4f (injected 0.0145), position scatter %.1f and %.1f mas, motion scatter %.1f along and %.1f across; strongest false source delta chi2 %.0f" % (len(i), i.f.mean(), i.f.std(), w(i.dr), w(i.dtan), w(i.dvr), w(i.dvt), i.false_dchi2.max()))
# 4. closest approach
for lab, n, kw in (("companion position and motion, no Tycho-2", 2e7, dict(tycho=False)), ("same with Tycho-2", 4e7, {}), ("position only, no Tycho-2", 1e7, dict(tycho=False, vel=False))):
    r = hc.posterior(int(n), seed=5, **kw); d = r["d"]; print("4. %-42s d %s pc, t %s Myr, period %.0f [%.0f, %.0f] yr, companion %s Msun, P(<0.1 pc) %.1e, P(<0.5) %.1e, effective samples %.0f" % (lab, q(d), q(r["t"]), *np.percentile(r["P"], [50, 5, 95]), q(r["M2"]), (d < .1).mean(), (d < .5).mean(), r["neff"]), flush=True)
