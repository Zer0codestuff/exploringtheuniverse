"""The answer over the allowed range of the LMC (mass, distance, motion, centre), the Milky Way, the solar motion and the disc: refit of the near stars. Usage: lmcsys.py"""
import sys, numpy as np; sys.path[:0] = ["programs/dynamics"]
import lmcnew as X, lmcsim as L; from lmchan2 import GRID
def one(nm, s, **k):
    f = X.Fit(s, n=250000, **k); g = np.random.default_rng(8); w, l, T = f.fit(); wc, lc, _ = f.fit(centre=True); r = f.ns / f.D.sum(1) / X.EFF; l3 = f.fit(classes=[0, 1])[1]
    B = np.array([(lambda b: ((f.fit(b, n=700)[0][:5] * r).sum(), f.fit(b, centre=True, n=700)[0][-1]))(g.poisson(f.h.ravel()).astype(float)) for _ in range(30)]); C = f.C.reshape(X.SH); oc = lambda T_: 0
    # centre or disc: directions (phi) of the stars at 240 to 600 km/s, one speed-free template each, disc amplitude and central amplitude fitted alone
    a, b = X.em(f.h.ravel(), np.vstack([f.D[:5], f.S, f.B]) + 1e-9)[1], X.em(f.h.ravel(), np.vstack([f.K, f.S, f.B]) + 1e-9)[1] if hasattr(f, "K") else np.nan
    print("%-62s peri %3.0f Myr | classes %s | supply %.1f (%.1f to %.1f) | central %.1f, 95%% < %.1f, needed %.0f | without > 300 km/s: +%.0f" % (nm, s.tperi, w[:5].round(0).astype(int).tolist(), (w[:5] * r).sum(), *np.percentile(B[:, 0], [16, 84]), wc[-1], np.percentile(B[:, 1], 95), 9.5 / f.nc * f.C.sum() * X.EFF, l3 - l), flush=True)
if __name__ == "__main__":
    for kw in GRID: one(str(kw), L.Sim(**kw))
    s = L.Sim(); one("only G < 18.5 (too bright for halo stars of the LMC)", s, lim=(12.5, 18.5)); one("only G > 18", s, lim=(18, 19.5)); one("central speeds 300 to 700", s, law=(300, 700, 0))
