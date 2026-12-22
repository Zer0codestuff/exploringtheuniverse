"""Can the lens of 4379409552792501376 shine? For every posterior sample (blend mode: light of the lens free) compare the light left for the lens, 1 - fs of G = 15.545, with a normal star of that mass (or two equal ones) at the lens distance, 1 / (pi_rel + source parallax 0.138 +- 0.034)."""
import sys, numpy as np, pandas as pd
d = pd.read_parquet(f"data/lensing/auto/4379409552792501376/joint_{sys.argv[1] if len(sys.argv) > 1 else 'blend'}.parquet"); g = np.random.default_rng(1); D = 1000 / (d.pi_rel + np.abs(g.normal(.138, .034, len(d)))); print("lens distance pc", D.quantile([.025, .16, .5, .84, .975]).round(0).tolist())
m = np.array([.08, .1, .2, .3, .4, .5, .6, .7, .8, .9, 1., 1.1, 1.2, 1.4, 1.6, 2., 3.]); MG = np.array([16., 14.3, 11.7, 10.6, 9.8, 8.9, 7.9, 6.9, 6.1, 5.4, 4.7, 4.3, 3.9, 3.2, 2.8, 2., .5])      # main sequence, Pecaut and Mamajek (2013) scale in Gaia G
f = 1 - d.fs
for n, lab in ((1, "one star"), (2, "two equal stars"), (3, "three equal stars")):
    for A, pop in ((.0, 0), (.6, 0), (.6, 1.)): G = np.interp(d.M / n, m, MG) - 2.5 * np.log10(n) + 5 * np.log10(D) - 5 + A + pop; need = 10 ** (-.4 * (G - 15.545)); print("%-17s A_G %.1f underluminous %.1f mag: G of the lens %.2f (%.2f to %.2f), light share needed %.2f; samples whose light allows it (needed <= 1 - fs): %.5f" % (lab, A, pop, *G.quantile([.5, .16, .84]), need.median(), (need <= f).mean()))
print("light share of the lens: < %.2f (95%%)" % f.quantile(.95)); vt = 4.74 * d.mu * D / 1000; print("transverse velocity relative to the source, km/s", vt.quantile([.16, .5, .84]).round(0).tolist())
