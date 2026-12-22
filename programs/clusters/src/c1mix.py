"""Exploratory: are the N-rich binaries white-dwarf (mass transfer) systems? Amplitudes against controls and injections; orbit and abundance splits."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import c1rate as R, compare as C
from scipy.stats import mannwhitneyu, ks_2samp, fisher_exact
D = lambda z: z[(z.kind == "data") & z.det]
a, b = D(R.no), D(R.ri); F = pd.read_parquet("data/clusters/fieldall.parquet"); f = F[(F.kind == "data") & F.det & (F.vphi < 0)]; h = [0, .15, .25, .35, .45, .55, .7, 1.3]
print("A bins", h); [print(f"{n:9s}", np.histogram(x.A, h)[0], "fraction 0.3-0.6: %.2f" % x.A.between(.3, .6).mean(), "median P %.1f" % x.P.median()) for n, x in (("rich", b), ("normal", a), ("retro", f))]
print("injections", (np.histogram(R.ri[(R.ri.kind == "inj") & R.ri.det].A, h, density=False)[0] / (R.ri.kind == "inj").sum() * 100).round(1))
for n, x in (("normal", a), ("retro", f)): k = b.A.between(.3, .6).sum(); m = x.A.between(.3, .6).sum(); print("rich against", n, "KS p %.3f" % ks_2samp(b.A, x.A)[1], "Fisher p %.3f" % fisher_exact([[k, len(b) - k], [m, len(x) - m]])[1])
print("detected fraction by [N/Fe]:"); 
for lo, hi in ((.5, .6), (.6, .75), (.75, 1), (1, 3)): z = R.ri[R.ri.N.between(lo, hi)]; R.line(f"N {lo}-{hi}", z)
for lo, hi in ((-.5, -.1), (-.1, .0), (0, .1), (.1, .2), (.2, .3)): z = R.no[R.no.N.between(lo, hi)]; R.line(f"N {lo}-{hi}", z)
for n, m in (("C < -0.15", R.ri.C < -.15), ("C > -0.15", R.ri.C > -.15), ("halo Al>0.1", (R.ri.vphi < 100) & (R.ri.Al > .1)), ("halo Al>0.1 C<-0.15", (R.ri.vphi < 100) & (R.ri.Al > .1) & (R.ri.C < -.15)), ("halo Al<0.1", (R.ri.vphi < 100) & (R.ri.Al <= .1)), ("disc", R.ri.vphi > 100)): r = R.line("rich " + n, R.ri[m]); print("      95%% %.1f [%.1f] %.1f" % tuple(R.limits(r)))
