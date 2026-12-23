"""pubcomb.py name ...   one mass posterior per published event: every published solution weighted by exp(-chi2_lightcurve / 2) times the evidence of the astrometry (flat prior in theta_E >= 0, same for all solutions)."""
import sys, numpy as np, pandas as pd, pubfit as F, pubpie as P
o = pd.read_csv(P.D + "/papers.csv"); o["source_id"] = pd.read_csv(P.D + "/papers_id.csv").source_id.values
for n in sys.argv[1:]:
    z = o[o.name == n]; d = F.data(int(z.source_id.iloc[0])); R = [F.fit(d, s.ra, s.dec, s, g=max(s.g, 0.) if s.g == s.g else 0.) for s in z.itertuples()]
    for f in (1., 2.):                                    # f = 2: chi2 differences of the light curve halved (correlated noise)
        l = -.5 * (z.chi2.values - z.chi2.min()) / f + np.array([r["evid"] for r in R]); w = np.exp(l - l.max()); w /= w.sum(); g = np.random.default_rng(3); M, T = [np.concatenate([g.choice(r[k], int(40000 * x)) for r, x in zip(R, w)]) for k in ("M", "thE")]
        print(n, "light-curve chi2 /%g" % f, "weights", dict(zip(z.sol, w.round(3))), "theta_E %.2f (%.2f to %.2f)" % tuple(np.quantile(T, [.5, .16, .84])), "M %.2f (%.2f to %.2f), 5%% %.2f, 95%% %.2f, P(M>1.4) %.3f, P(M>2.3) %.3f" % (*np.quantile(M, [.5, .16, .84, .05, .95]), (M > 1.4).mean(), (M > 2.3).mean()), flush=True)
