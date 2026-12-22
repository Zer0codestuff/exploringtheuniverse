"""Can neutron stars born with pulsar kicks keep a Sun-like companion on a 5 to 50 yr orbit? Upper bound: every progenitor has such a companion, and the pre-explosion orbit is the most favourable one."""
import numpy as np; g = np.random.default_rng(2); N = 4_000_000
def surv(P0, sig, Mc=3., e0=0., M2=1., Mn=1.4, lo=5, hi=50, mix=None):
    """probability of a bound orbit with P in [lo, hi] yr after losing Mc - Mn and a Maxwellian kick (1D sigma, km/s); random phase if e0 > 0"""
    M = Mc + M2; a = (M * P0**2) ** (1 / 3); m = g.uniform(0, 2 * np.pi, N); E = m.copy()
    for _ in range(12): E -= (E - e0 * np.sin(E) - m) / (1 - e0 * np.cos(E))
    r = a * (1 - e0 * np.cos(E)); v = 29.785 * np.sqrt(M * (2 / r - 1 / a)); s = np.full(N, sig) if mix is None else np.where(g.random(N) < mix[0], mix[1], sig); k = g.standard_normal((3, N)) * s; vr = np.sqrt((v + k[0]) ** 2 + k[1] ** 2 + k[2] ** 2) / 29.785; x = 2 / r - vr**2 / (Mn + M2); P = np.where(x > 0, np.abs(x) ** -1.5 / np.sqrt(Mn + M2), np.inf); return ((P > lo) & (P < hi)).mean()
IMF = (8**-1.3 - 20**-1.3) / (.6**-1.3 - 1.3**-1.3); NF, eff = 57413, .399
print("progenitors (8 to 20 Msun) per 0.6 to 1.3 Msun star: %.4f; effective stars %.0f" % (IMF, NF * eff))
for name, sig, mix in (("Hobbs 265 km/s", 265, None), ("bimodal: 42% at 75, rest 316 (Verbunt 2017)", 316, (.42, 75)), ("Igoshev-like: 20% at 56, rest 336", 336, (.2, 56)), ("30 km/s", 30, None), ("15 km/s", 15, None)):
    B = max(((surv(P0, sig, Mc, e0, mix=mix), P0, Mc, e0) for P0 in (.3, 1, 3, 6, 10, 20) for Mc in (1.8, 3., 5.) for e0 in (0., .5)))
    print(f"{name}: best case survival {B[0]:.2e} (pre-explosion P {B[1]} yr, core {B[2]} Msun, e {B[3]}); expected systems seen in 100 pc if EVERY progenitor had such a companion: {B[0]*IMF*NF*eff:.3f}")
