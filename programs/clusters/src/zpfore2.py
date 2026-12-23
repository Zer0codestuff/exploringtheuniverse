"""Round 5 goal 2: forecast for systems with a dark companion. Selection on u, the weighted mean of ln(size from the sky) and ln(size from velocities), whose noise is independent of the ratio. The ratio is not printed."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src", "programs/dynamics"]; import zpfore as Z, ocwd as O
def sel(d):
    d = Z.derive(d); P = d.period / 365.25; si = np.sin(np.radians(d.inclination)); d["a1"] = d.semi_amplitude_primary * P * np.sqrt(1 - d.eccentricity ** 2) / (29.7847 * si)      # AU, orbit of the visible star
    d["asky"] = d.semi_major_axis / (d.parallax + .046); s1 = np.hypot(d.ra, .01); s2 = np.sqrt(d.rK ** 2 + d.ri ** 2 + d.re ** 2 + .01 ** 2); u = (np.log(d.asky) / s1 ** 2 + np.log(d.a1) / s2 ** 2) / (1 / s1 ** 2 + 1 / s2 ** 2); d["su"] = 1 / np.sqrt(1 / s1 ** 2 + 1 / s2 ** 2); d["A"] = np.exp(u) / P ** (2 / 3); d["MG"] = d.g + 5 * np.log10((d.parallax + .046) / 100); return d
if __name__ == "__main__":
    d = sel(Z.base()); ok = d.A.notna() & (d.parallax > .3); dw = ok & d.MG.between(3., 8); gi = ok & (d.MG < 2.6) & (d.nueff < 1.55); print("dwarfs", dw.sum(), "giants", gi.sum()); m1 = np.interp(d.MG, [3, 4, 4.8, 5.5, 6.3, 7.2, 8], [1.35, 1.12, 1.0, .9, .78, .68, .6]); d["M1"] = m1
    # largest A of a single luminous companion for a dwarf: about 0.37 to 0.40 m1^(1/3)
    for n, k in (("dwarfs, A > 0.42 m1^(1/3)", dw & (d.A > .42 * m1 ** (1 / 3))), ("dwarfs, A > 0.62 m1^(1/3) (no close pair either)", dw & (d.A > .62 * m1 ** (1 / 3))), ("giants", gi)):
        for q, j in (("all", k), ("total error < 8 percent", k & (d.rel < .08)), ("G 6 to 13, < 8 percent", k & (d.rel < .08) & d.g.between(6, 13)), ("G 6 to 11, < 8 percent", k & (d.rel < .08) & d.g.between(6, 11))):
            x = d[j]; w = 1 / x.ez ** 2; F = np.linalg.inv(np.array([[w.sum(), (w * x.parallax).sum()], [(w * x.parallax).sum(), (w * x.parallax ** 2).sum()]])); print(f"{n:50s} {q:25s} n {len(x):6d} parallax median {x.parallax.median():.2f} | zero point error: scale known {1000/np.sqrt(w.sum()):.2f}, scale free {1000*np.sqrt(F[0,0]):.2f} microarcsec, scale error {100*np.sqrt(F[1,1]):.2f} percent")
    k = dw & (d.A > .42 * m1 ** (1 / 3)) & (d.rel < .08); print(d[k][["period", "eccentricity", "semi_amplitude_primary", "semi_major_axis", "g", "parallax", "rel"]].quantile([.1, .5, .9]).round(2).to_string())
