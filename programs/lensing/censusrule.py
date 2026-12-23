"""Which number of tight lenses would be a discovery? Frozen before the wide sample is opened. mean = forecast x size of the sample; its uncertainty is integrated over:
normalisation: Gamma(26 + 1/2) / predicted 20 from the SDSS lens search; other model errors: factor exp(N(0, 0.25)); dust: share of tight lenses that stay visible, uniform 0.5 to 1 (all galaxies) or 0.8 to 1 (early types)."""
import numpy as np; from scipy.stats import poisson; R = np.random.default_rng(1); N = 100000; cal = R.gamma(26.5, 1, N) / 20 * np.exp(R.normal(0, .25, N)); dust = dict(all=R.uniform(.5, 1, N), early=R.uniform(.8, 1, N)); mu0 = dict(all=11.1, early=3.4)
for k in (1, 2, 3, 4, 6, 8):
    m = {a: mu0[a] * k * cal * dust[a] for a in mu0}; lo = lambda a, p: max([n for n in range(0, 400) if poisson.cdf(n, m[a][:20000]).mean() < p] or [-1]); hi = lambda a, p: min(n for n in range(0, 900) if poisson.sf(n - 1, m[a][:20000]).mean() < p)
    print(f"sample x{k}: all galaxies mean {m['all'].mean():.0f}, early only {m['early'].mean():.0f}; FEW (excludes all galaxies, p < 0.3%): n <= {lo('all', .003)} (5%: {lo('all', .05)}); MANY (excludes early only): n >= {hi('early', .003)}; above every model: n >= {hi('all', .003)}; fewer than early types alone: n <= {lo('early', .003)}")
for n in (1, 2, 3, 4, 5): print("now, n =", n, {a: round(poisson.cdf(n, mu0[a] * cal * dust[a]).mean(), 4) for a in mu0})
