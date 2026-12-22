"""Re-derive every headline number about HD 7977 from public Gaia DR4 epochs and the Tycho-2 position. About 1 minute after download.
Needs numpy, scipy, pandas, pyarrow, numba, requests. Downloads are cached in ./cache."""
import os, sys, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); L = os.path.join(H, "lib"); sys.path.insert(0, L)
import gdr4.epochs as ep, gdr4.tap as tp
ep.CACHE = os.path.join(H, "cache", "epoch"); tp.CACHE = os.path.join(H, "cache", "tap"); os.makedirs(tp.CACHE, exist_ok=True)
from gdr4 import fit
import galorb, hd7977 as h7, hd7977b as hb
q = lambda x: "%.3f [%.3f, %.3f]" % tuple(np.percentile(x, [50, 5, 95])); RA, DE, ZP = 20.131652, 61.882522, 0.0565
G = tp.tap_async("select ra,dec,parallax,tentative_parallax_bias,pmra,pmdec,radial_velocity from gaiadr4.gaia_source where source_id=4270814637616488064", poll=2, verbose=False).iloc[0]
GL = (G.ra, G.dec, G.parallax - G.tentative_parallax_bias, G.pmra, G.pmdec, G.radial_velocity)
# 0. control: Gliese 710 with DR4 values (parallax corrected for the tentative bias)
t, d, v = galorb.perihelion(*GL)
print("control Gl 710: d = %.3f pc at %.3f Myr (published DR4 value 0.0527 pc at 1.279 Myr)" % (d[0], t[0]))
# 1. acceleration in the raw epochs
b = ep.load(h7.S); f5, f7 = fit.linear(b, 1), fit.linear(b, 2)
print("transits %d; 5p jitter %.3f mas, 7p jitter %.3f mas, delta lnL %.1f" % (len(b), f5["jitter"], f7["jitter"], f7["lnL"] - f5["lnL"]))
for k in ("accra", "accdec"): print("  %s = %.3f +/- %.3f mas/yr^2" % (k, f7["p"][k], f7["err"][k]))
for o in np.unique(b.fov):
    g = b[b.fov == o]; z = fit.linear(g, 2); print("  field of view %d alone: %.3f +/- %.3f, %.3f +/- %.3f" % (o, z["p"]["accra"], z["err"]["accra"], z["p"]["accdec"], z["err"]["accdec"]))
# 2. model-free: mean motion between the Tycho-2 1991 position and the DR4 2017.5 position
t, th, w, sg, X = h7.data(True); m = w[-2:] / t[-2:]; em = sg[-2:] / np.abs(t[-2:]); rng = np.random.default_rng(1)
o = galorb.perihelion(RA, DE, 13.2389 + ZP, m[0] + em[0] * rng.standard_normal(4000), m[1] + em[1] * rng.standard_normal(4000), 26.7)
print("26-year mean motion %.2f +/- %.2f, %.2f +/- %.2f mas/yr -> perihelion %s pc" % (m[0], em[0], m[1], em[1], q(o[1])))
# 3. posterior over companion orbits: Tycho-2 good, Tycho-2 outlier (10 x error), no Tycho-2
R = {}
for k, kw in dict(tycho={}, outlier=dict(terr=10.0), none=dict(tycho=False)).items():
    O, n1, n2, lm = hb.posterior(400000, seed=3, nout=40000, **kw)
    tt_, d, v = galorb.perihelion(RA, DE, O[:, 2] + ZP, O[:, 3], O[:, 4], O[:, 5]); R[k] = (d, hb.LNZ, O); np.savez(os.path.join(H, "cache", f"posterior_{k}.npz"), d=d, t=tt_, O=O)
    print("%-8s (effective samples %d): perihelion %s pc at %s Myr; P(<0.064 pc) %.1e, P(<0.1) %.1e, P(<0.5) %.1e, P(<1) %.1e" % (k, n2, q(d), q(tt_), *(np.mean(d < c) for c in (.064, .1, .5, 1))), flush=True)
w = 0.07 * np.exp(R["outlier"][1] - R["tycho"][1]); w /= w + 0.93; mix = lambda c: (1 - w) * np.mean(R["tycho"][0] < c) + w * np.mean(R["outlier"][0] < c)
print("mixture with a 7%% Tycho-2 outlier rate (measured on 394 matched stars): outlier weight %.3f, P(<0.1 pc) %.1e, P(<0.5 pc) %.1e, P(<1 pc) %.1e" % (w, mix(.1), mix(.5), mix(1)))
