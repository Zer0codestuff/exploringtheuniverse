import io, contextlib
s = open('programs/planets/src/uveff.py').read(); i = s.index('H = S[S.grp'); exec(s[:i].replace("'programs/planets/out/uveff.txt'", "'programs/planets/out/uvsum.txt'"))
for d_ in (100, 70, 40):
    z = w[w.Plx > 1000 / d_]; say(d_, 'pc:', len(z), 'white dwarfs; share hotter than 6000, 10000, 15000 K', [(round((z.TeffH > q).mean(), 3)) for q in (6000, 10000, 15000)], '; mass 0.95 to 1.35:', len(z[z.MassH.between(.95, 1.35)]), [(round((z[z.MassH.between(.95, 1.35)].TeffH > q).mean(), 3)) for q in (6000, 10000, 15000)])
for q, g in ((.6, G0), (1.1, P), (1.25, P)): X_ = np.column_stack([np.full(300, q), T]); a = 10 ** g['age'](X_) / 1e9; say('constant birth over 8 Gyr, mass', q, [round(np.interp(np.log10(z), T, a) / 8, 3) for z in (6000, 10000, 15000)])
# HEAVY with 312030271703261440 included: it is part of the sample
H = S[S.grp == 'HEAVY']; L_ = S[S.grp == 'LIGHT']; H = H[H.m2.between(.95, 1.35)]
def lam(d, f): return np.array([f(r) for r in d.itertuples()])
R = {}
for nm, f in (('constant', const), ('single stars', local)):
    eL, eH = lam(L_, f).sum(), lam(H, f).sum(); oL, oH = int(L_.glow.sum()), int(H.glow.sum()); fL, fH = far * len(L_), far * len(H); rng = np.random.default_rng(5); n = 400000
    cal = rng.gamma(oL + 1, 1, n); k = (cal - fL * rng.gamma(5.5, 1 / 5.5, n)) / eL; k = k[k > 0]; g_ = np.linspace(0, 3, 301); fa_ = fH * rng.gamma(5.5, 1 / 5.5, len(k)); post = np.array([poisson.pmf(oH, fa_ + g * k * eH).mean() for g in g_]); c = np.cumsum(post) / post.sum(); say(nm, ': LIGHT %d seen, %.1f + %.1f expected; HEAVY %d seen of %d, %.1f + %.1f expected; HEAVY share relative to LIGHT: median %.2f, 95%% below %.2f; chance of <= %d if equal %.3f; without calibration %.4f' % (oL, eL, fL, oH, len(H), eH, fH, np.interp(.5, c, g_), np.interp(.95, c, g_), oH, poisson.cdf(oH, fa_ + k * eH).mean(), poisson.cdf(oH, fH + eH)))
