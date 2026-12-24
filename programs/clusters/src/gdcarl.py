"""Round 9b: is the wide velocity part of GD-1 (7.71 km/s, Carlberg+ 2026: cold against warm dark matter) made by measuring errors and pairs of stars?"""
import sys, numpy as np; sys.argv = sys.argv[:1]; sys.path.insert(0, "programs/clusters/src"); import ejorb as J, pandas as pd
m = pd.read_parquet("data/clusters/r10/stars.parquet"); D = 4.74047 * 8.3
m = m[(m.V_ERR < 5) & m.FEH.between(-3, -1.8) & (m.DELTA_VGSR.abs() < 30) & (m.DELTA_PHI2.abs() < 6) & ((m.DELTA_PM_PHI1 * D).abs() < 40)]; e = m.V_ERR.values; v0 = m.DELTA_VGSR.values; n = len(m)
def gmm(v, it=400):
    """two Gaussians, no error correction, several starts; returns narrow, wide, share wide"""
    best = (-1e99,)
    for w, a, b in ((.3, 2.5, 7.), (.15, 3., 10.), (.5, 2., 5.)):
        ma = mb = np.median(v)
        for _ in range(it):
            A = (1 - w) / a * np.exp(-.5 * ((v - ma) / a)**2); B = w / b * np.exp(-.5 * ((v - mb) / b)**2); q = B / (A + B + 1e-300); w = q.mean(); ma, mb = (v * (1 - q)).sum() / (1 - q).sum(), (v * q).sum() / q.sum(); a, b = np.sqrt(((v - ma)**2 * (1 - q)).sum() / (1 - q).sum() + 1e-3), np.sqrt(((v - mb)**2 * q).sum() / q.sum() + 1e-3)
        L = np.log(A + B + 1e-300).sum()
        if L > best[0]: best = (L, a, b, w) if b > a else (L, b, a, 1 - w)
    return np.array(best[1:])
x = v0 - np.polyval(np.polyfit(m.phi1, v0, 4), m.phi1); rng = np.random.default_rng(1); G = gmm(x); B = np.array([gmm(rng.choice(x, n)) for _ in range(200)]); print("stars %d mean error %.2f | data: narrow %.2f wide %.2f share %.2f; bootstrap wide %.2f (%.2f to %.2f) | published 7.71 +- 0.85, share 0.37" % (n, e.mean(), *G, np.median(B[:, 1]), *np.percentile(B[:, 1], [16, 84])), "| rms %.2f, 1.48 MAD %.2f" % (x.std(), 1.4826 * np.median(np.abs(x - np.median(x)))), flush=True)
for lab, c in (("P > 0.5", m.P_THIN + m.P_COCOON > .5), ("P > 0.8", m.P_THIN + m.P_COCOON > .8), ("P > 0.9", m.P_THIN + m.P_COCOON > .9), ("|V| < 20", np.abs(x) < 20), ("P > 0.8, -72 < phi1 < 0", (m.P_THIN + m.P_COCOON > .8) & m.phi1.between(-72, 0))):
    c = np.asarray(c); y = v0[c] - np.polyval(np.polyfit(m.phi1[c], v0[c], 4), m.phi1[c]); print("  subset", lab, c.sum(), "narrow %.2f wide %.2f share %.2f" % tuple(gmm(y)), "rms %.2f" % y.std())
def sim(thin, wide, share, floor, fb, sb, k=400, field=.043):
    R = []
    for _ in range(k):
        w = rng.random(n) < share; y = rng.normal(size=n) * np.where(w, wide, thin) + rng.normal(size=n) * np.hypot(e, floor) + (rng.random(n) < fb) * rng.normal(size=n) * sb; y = np.where(rng.random(n) < field, rng.uniform(-30, 30, n), y); y = y[np.abs(y) < 30]; R.append(np.r_[gmm(y, 150), y.std()])
    return np.array(R)
print("  now with 4.3 percent field stars (gdtwo.py, chosen without velocity)")
for lab, a in (("across spreads, listed errors", (.9, 3.9, .3, 0, 0, 0)), ("across spreads, floor", (.9, 3.9, .3, 1.36, 0, 0)), ("across spreads, floor and pairs", (.9, 3.9, .3, 1.36, .06, 12)), ("warm dark matter 3.28, listed errors", (.9, 3.28, .37, 0, 0, 0)), ("warm dark matter 3.28, floor and pairs", (.9, 3.28, .37, 1.36, .06, 12)), ("no wide part, floor and pairs", (.9, .9, 0, 1.36, .06, 12)), ("cold dark matter 7.05, listed errors", (.9, 7.05, .37, 0, 0, 0)), ("cold dark matter 7.05, floor and pairs", (.9, 7.05, .37, 1.36, .06, 12))):
    R = sim(*a); p = np.percentile(R[:, 1], [50, 2.5, 97.5]); print("%-42s wide %.2f (95%%: %.2f to %.2f) share %.2f narrow %.2f rms %.2f +- %.2f | as wide as measured in %.3f" % (lab, *p, np.median(R[:, 2]), np.median(R[:, 0]), np.median(R[:, 3]), R[:, 3].std(), np.mean(R[:, 1] >= G[1])), flush=True)
