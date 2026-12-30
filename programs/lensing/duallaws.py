"""Three published separation laws (Chen et al. 2512.16844, eq. 2, fig. 8) carried to 0.5 to 1.7 kpc and compared with the count.
P(R) = int da dt/da(a) f(r) time-average over the orbit, projected. Monte Carlo over a (log-uniform with weights), anomaly, direction."""
import numpy as np, pandas as pd
from scipy.stats import poisson
rng = np.random.default_rng(3); M = 400000
exec(open("programs/lensing/dualshare.py").read().split("# models")[0].split("for nm, a, b in")[0])
def B(al, k, a0=.1, a1=30, e=0., lo=(.5, 1.7), hi=(2.5, 12.6), n=2000000):
    a = np.exp(rng.uniform(np.log(a0), np.log(a1), n)); Ea = rng.uniform(0, 2 * np.pi, n); r = a * (1 - e * np.cos(Ea)); w = a ** (1 + k) * r ** al * (1 - e * np.cos(Ea))
    p = r * np.sqrt(1 - rng.uniform(0, 1, n) ** 2); s = lambda x: w[(p > x[0]) & (p < x[1])].sum() / np.log10(x[1] / x[0]); return s(lo) / s(hi)
if __name__ == "__main__":
    laws = {"1 active r^-1, dt/da a^-0.55 (fit to ASTRID)": (-1, -.55), "1b active r^-1.2 (second at least 1/10 as bright)": (-1.2, -.55), "2 active const, dt/da a^-0.55": (0, -.55), "3 active const, dt/da const": (0, 0)}
    h = rng.beta(d + .5, l + .5, M)
    for nm, (al, k) in laws.items():
        for e, a0, a1 in ((0, .1, 30), (0, .5, 30), (.5, .1, 30), (.9, .1, 30), (0, .1, 15), (0, .1, 100)):
            b = B(al, k, a0, a1, e); mu = R * E * h * b
            print(f"{nm:52s} e {e:.1f} a {a0:.1f} to {a1:3d} kpc: B {b:.2f}, expected {np.median(mu):5.1f} ({np.percentile(mu, 16):.1f} to {np.percentile(mu, 84):.1f}), P(<=3) {poisson.cdf(3, mu).mean():.4f}, P(<=4) {poisson.cdf(4, mu).mean():.4f}")
