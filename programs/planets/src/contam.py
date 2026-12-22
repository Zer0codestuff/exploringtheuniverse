"""How many near-equal binaries fake a giant planet? Binaries with q uniform (plus a twin excess) are turned into dark-companion masses; the total is normalised to the binaries found in the same sample and period range."""
import sys; sys.path.insert(0, 'programs/planets/src'); from occ import *
b = pd.read_parquet(O + 'b25k.parquet').drop_duplicates('sid'); al, us = host(b); X = al[(al.S > 22) & al.P.between(100, 1400) & (al.rms1 < 6 * al.se)].copy(); X['mj'] = X.m / MJE; rng = np.random.default_rng(0); n = 1_000_000
m_, g_ = np.array([.075, .08, .1, .15, .2, .3, .4, .5, .6, .7]), np.array([18.5, 17., 14.6, 12.5, 11.6, 10.6, 9.75, 8.9, 8.1, 7.2])
for lo, hi in ((.075, .2), (.2, .35), (.35, .66)):
    x = X[X.M.between(lo, hi)]; h = np.histogram(x.mj, [.3, 3, 13, 40, 80, 400, 5000])[0]; Mt = al.M[al.M.between(lo, hi)].sample(n, replace=True, random_state=1).values; print(f'M* {lo}-{hi}: detected orbits by dark mass [0.3-3, 3-13, 13-40, 40-80, 80-400, >400 MJ]:', h)
    for tw in (0., .1, .3):
        q = np.where(rng.random(n) < tw, rng.uniform(.95, 1, n), rng.uniform(.3 if lo < .1 else .2, 1, n)); P = np.exp(rng.uniform(np.log(100), np.log(1400), n)) / 365.25
        # the catalogue mass of the unresolved pair is read from its total light: brighter by up to 0.75 mag -> primary mass is lower than assumed
        dm = 2.5 * np.log10(1 + 10 ** (-.4 * (np.interp(Mt * q, m_, g_) - np.interp(Mt, m_, g_)))); Ma = np.interp(np.interp(Mt, m_, g_) - dm, g_[::-1], m_[::-1]); L = 10 ** (-.4 * (np.interp(q * Mt, m_, g_) - np.interp(Mt, m_, g_))); a = ((Mt * (1 + q)) * P * P) ** (1 / 3) * abs(q / (1 + q) - L / (1 + L))
        mu = np.full(n, 1e-3)
        for _ in range(40): mu = a * (Ma + mu) ** (2 / 3) / P ** (2 / 3)
        z = np.histogram(mu / 9.546e-4, [.3, 3, 13, 40, 80, 400, 5000])[0] / n; nb = h[3:].sum() / max(z[3:].sum(), 1e-9); print(f'   twin excess {tw:.1f}: P(0.3-3) {z[0]:.4f} P(3-13) {z[1]:.4f} P(>40) {z[3:].sum():.3f}; expected fakes 0.3-3 MJ: {nb * z[0]:.2f}, 3-13 MJ: {nb * z[1]:.2f}')
