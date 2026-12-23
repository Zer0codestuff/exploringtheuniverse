"""Second, final version of the count rules (censusrule.py), after the velocity functions were read in their papers and dust was modelled (census2.py). Written before the wide sample is opened.
CLEAR: discs without dust, mean drawn from the four measured all-galaxy functions; DUSTY: face-on central optical depth 1 to 3.8. Each divided by its own SQLS prediction (26 found), 25% model error."""
import numpy as np; from scipy.stats import poisson; R = np.random.default_rng(1); N = 40000
c = np.array([[20.6, 11.1, 4.7, 3.5], [21.0, 7.4, 4.0, 3.4], [13.2, 6.7, 3.7, 3.1], [19.9, 9.3, 4.3, 3.4]]); j = R.integers(4, size=N); cal = R.gamma(26.5, 1, N) / c[j, 0] * np.exp(R.normal(0, .25, N)); u = R.random(N); M = dict(clear=c[j, 1] * cal, dusty=(c[j, 2] + u * (c[j, 3] - c[j, 2])) * cal)
for k in (1, 1.5, 2, 3, 4, 6, 8):
    f = lambda a, p: max([n for n in range(500) if poisson.cdf(n, k * M[a]).mean() < p] or [-1]); h = lambda a, p: min(n for n in range(2000) if poisson.sf(n - 1, k * M[a]).mean() < p)
    print(f"x{k}: clear {k * M['clear'].mean():.0f}, dusty {k * M['dusty'].mean():.0f}; n <= {f('clear', .003)} excludes clear discs (5%: {f('clear', .05)}); n >= {h('dusty', .003)} excludes dusty; n >= {h('clear', .003)} above all; n <= {f('dusty', .003)} below all; at the dusty mean, chance to exclude clear at 5%: {np.mean(R.poisson(k * M['dusty']) <= f('clear', .05)):.2f}, at 0.3%: {np.mean(R.poisson(k * M['dusty']) <= f('clear', .003)):.2f}")
print("now:", {n: {a: round(poisson.cdf(n, M[a]).mean(), 3) for a in M} for n in (1, 2, 3, 4)})
