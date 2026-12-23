"""Independent look at the orbit parallaxes: own formula, plain weighted straight line, no shared code.

a1 sin i [au] = K * P * sqrt(1 - e^2) / (2 pi); orbit parallax = a_phot * sin i / (a1 sin i).
Model: parallax_gaia = s * parallax_orbit + Z. Looks for selection effects of the orbit significance.
"""
import numpy as np, pandas as pd
t = pd.read_csv('nodes/gaia-dr4-parallaxes-checked-with-orbits/stars.csv.gz'); g = t[t.kind == 'giant'].copy()
AU, YR = 149597870.7, 86400.
inc = np.radians(g.inclination)
a1 = g.semi_amplitude_primary * g.period * YR * np.sqrt(1 - g.eccentricity ** 2) / (2 * np.pi) / AU
g['po'] = g.semi_major_axis * np.sin(inc) / a1 / np.exp(-g.companion_light.abs() * .9)
g['ea'] = g.semi_major_axis_error / g.semi_major_axis; g['ek'] = g.semi_amplitude_primary_error / g.semi_amplitude_primary
g['ei'] = np.radians(g.inclination_error) / np.abs(np.tan(inc)); g['rel'] = np.sqrt(g.ea ** 2 + g.ek ** 2 + g.ei ** 2)
rng = np.random.default_rng(5)


def fit(q, corr):
    """Difference d = Gaia minus orbit parallax against the weighted mean of the two, whose error is independent of the error of d."""
    y = q.parallax.values - (q.tentative_parallax_bias.values if corr else 0); x = q.po.values; sy = q.parallax_error.values; rel = np.hypot(q.rel.values, .01)
    m = y.copy()
    for _ in range(4):  # errors from the mean, not from the single values
        sx = rel * m; m = (y / sy ** 2 + x / sx ** 2) / (1 / sy ** 2 + 1 / sx ** 2)
    d = y - x; s = np.hypot(sx, sy); w = np.ones(len(q)); A = np.c_[m, np.ones(len(m))]
    for _ in range(12):
        W = w / s ** 2; c = np.linalg.solve(A.T @ (W[:, None] * A), A.T @ (W * d)); w = (np.abs(d - A @ c) < 3 * s).astype(float)
    return c


print('sign of the DR4 correction column: median', g.tentative_parallax_bias.median())
for name, k in (('all', g.rel < 9), ('orbit error < 4%', g.rel < .04), ('orbit error < 2.5%', g.rel < .025), ('a0 error < 1.5%', g.ea < .015), ('a0 error 1.5 to 3%', g.ea.between(.015, .03)), ('a0 error > 3%', g.ea > .03),
                ('K error < 1.5%', g.ek < .015), ('K error > 3%', g.ek > .03), ('sin i > 0.8', np.sin(inc) > .8), ('sin i < 0.6', np.sin(inc) < .6), ('e < 0.1', g.eccentricity < .1), ('e > 0.4', g.eccentricity > .4),
                ('a0 > 1 mas', g.semi_major_axis > 1), ('a0 < 0.4 mas', g.semi_major_axis < .4), ('P > 2 yr', g.period > 730), ('P < 0.8 yr', g.period < 292)):
    q = g[k & (g.parallax > .3)]; o = []
    for corr in (False, True):
        c = fit(q, corr); b = np.std([fit(q.iloc[rng.integers(0, len(q), len(q))], corr)[1] for _ in range(15)]); o += [f'{1000 * c[1]:+6.1f} +- {1000 * b:.1f} (scale {1 + c[0]:.4f})']
    print(f'{name:20s} n {len(q):6d}  as listed {o[0]}   corrected {o[1]}')
