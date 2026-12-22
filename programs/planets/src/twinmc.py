"""How many near-equal ultracool binaries pass for planets? Monte Carlo: P log-uniform 100 to 1400 d (or all), q distribution of ultracool binaries (q^gamma, gamma 4.9 [Fontanive+2018] and flat), photocentre from M_G(mass) of field dwarfs.
Prints P(planet-like photocentre), and the share of these that are overluminous by more than the cut."""
import numpy as np
rng = np.random.default_rng(1); MG = np.array([13.8, 14.66, 15.35, 16.0, 16.6, 17.1, 18.1, 18.9, 20.0, 22., 24.]); MK = np.array([9.1, 9.5, 9.82, 10.18, 10.54, 10.84, 11.36, 11.95, 12.9, 13.9, 15.]); MJS = 9.5458e-4
import sys; sys.path.insert(0, 'programs/planets/src'); from ucdbase import hostmass
M = hostmass(MK); o = np.argsort(M)
for M1 in (.09, .08, .075, .07, .065):
    for gam in (0., 4.9):
        n = 400000; q = rng.uniform(.2 ** (gam + 1), 1, n) ** (1 / (gam + 1)); g1 = np.interp(M1, M[o], MG[o]); m2 = q * M1; g2 = np.where(m2 < M.min(), 26, np.interp(m2, M[o], MG[o])); l = 10 ** (-.4 * (g2 - g1)); P = np.exp(rng.uniform(np.log(100), np.log(1400), n)) / 365.25
        a = ((M1 + m2) * P ** 2) ** (1 / 3); ph = abs(q / (1 + q) - l / (1 + l)) * a                    # AU
        mp = np.full(n, .001)                                                                         # invert dark companion mass with the host mass inferred from the blended light (about M1)
        for _ in range(40): mp = ph / P ** (2 / 3) * (M1 + mp) ** (2 / 3)
        dG = 2.5 * np.log10(1 + l); k = (mp / MJS > 1) & (mp / MJS < 13); k0 = (mp / MJS < 1); k3 = (mp / MJS > .3) & (mp / MJS < 3); obs = dG + rng.normal(0, .16, n)
        print(f'M1 {M1} MG {g1:.1f} gamma {gam}: P(1-13 MJ) {k.mean():.4f}, 0.3-3 {k3.mean():.4f}; min dG {dG[k].min():.2f}; share left with over<0.45: {(obs[k]<.45).mean():.4f}, <0.5: {(obs[k]<.5).mean():.4f}')
