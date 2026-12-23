"""Round 5 side goal: weights that do not know the noise. zpper5.py"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import zpnui as N, zpper4 as P4, zpper as Z
def fair(d, m=None, cut=.075):
    """a0 and K are replaced by their weighted mean along the known relation before the relative errors are formed"""
    d = d.copy(); pl = d.parallax - d.zp; dr = d.r + np.log(d.parallax / pl) + .9 * d.dim - np.log1p(-.004 / pl); ti2 = (d.rel ** 2 - d.ra ** 2 - d.rK ** 2).clip(lower=0); s1, s2 = d.ra ** 2, d.rK ** 2 + ti2
    for _ in range(3): f = s1 / (s1 + s2); ra = d.ra * np.exp(f * dr); rK = d.rK * np.exp(-(1 - f) * dr * d.rK ** 2 / (d.rK ** 2 + ti2)); s1, s2 = ra ** 2, rK ** 2 + ti2
    d["rel"] = np.sqrt(s1 + s2); return d[d.rel < cut].reset_index(drop=True)
if __name__ == "__main__":
    g = P4.g; S = P4.S; f = P4.T["extra Z for P < 0.8 yr (microarcsec)"]; f1 = P4.T["extra Z for 0.8 to 1.2 yr"]; B = [.1, .3, .5, .8, 1.2, 1.6, 2, 3, 4, 5, 9]
    for nm, F in (("measured weights", lambda d: d[d.rel < .075].reset_index(drop=True)), ("fair weights", fair)):
        x = F(g); c, _ = N.solve(x, [], True); e = N.err(x, [], True, 40); s = np.array([N.solve(F(y), [], True)[0] for y in S]); print(f"{nm}: n {len(x)} Z {1000*c[1]:.2f} +- {1000*e[1]:.2f} ln s {c[0]:.4f} light {c[2]:.2f} | simulated (true 4.0) {1000*s[:, 1].mean():.2f} +- {1000*s[:, 1].std()/8**.5:.2f}, ln s {s[:, 0].mean():.4f}")
        for t, h in (("P < 0.8", f), ("0.8 to 1.2", f1)): c1, _ = N.solve(x, [h], True); e1 = N.err(x, [h], True, 40); s1 = np.array([N.solve(F(y), [h], True)[0][3] for y in S]); print(f"   extra Z {t}: data {c1[3]:.2f} +- {e1[3]:.2f}, simulated {s1.mean():.2f} +- {s1.std()/8**.5:.2f}")
        for a, b in zip(B[:-1], B[1:]): q = Z.fixed(x[x.yr.between(a, b)], c[0], c[2]); v = [Z.fixed(F(y)[lambda k: k.yr.between(a, b)], 0., .9)[0] for y in S]; print(f"   {a}-{b} yr: Z {q[0]:.1f} +- {q[1]:.1f}, simulated {np.mean(v):.1f} +- {np.std(v)/8**.5:.1f}")
