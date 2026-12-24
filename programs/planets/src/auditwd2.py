"""Own version of the recipe test: parents = round companions without excess (weights 1 minus a flat background), dying star 1 to 3 solar masses (steady births, Salpeter), radius from L(core) and R(L, M); alpha, gamma and stable transfer; NORMALISATION FREE. Chance from Poisson samples of the best model, refitted. -> out/auditwd2.txt"""
import numpy as np; s_ = open('programs/planets/src/auditwd.py').read(); s_ = s_.replace('auditwd.txt', 'auditwd_dummy.txt'); exec(s_[:s_.index("Z = [(.2, .6)")]); out = open('programs/planets/out/auditwd2.txt', 'w'); RS = 1 / 215.03; g = np.random.default_rng(5)
K = pd.read_csv(N + 'white_dwarf_pairs.csv'); n, e = K.pairs.values.astype(float), K.iloc[:, 2].values; E_ = np.array([.1, .2, .35, .6, .85, 1.7, 2.8, 4, 7.]); de = np.diff(np.log10(E_)); d = C[C.M1.between(.95, 1.25) & C.m2.between(.5, .75) & (C.x < 2 * s) & (C.eccentricity < .15) & (C.a > .1)]; say('parents', len(d))
M = 40000; i = g.integers(0, len(d), M); a0 = d.a.values[i] * np.exp(.05 * g.standard_normal(M)); Mo = d.m2.values[i].clip(.5, .9)
life = lambda m: 10 * m ** -2.6; m = 1 / (1 - g.random(9 * M) * (1 - (1 / 8) ** 1.35)) ** (1 / 1.35); t = g.random(len(m)) * 10; m = m[(t > life(m)) & (t < life(m) + 1.2) & (m > .95)]; Mg = m[g.integers(0, len(m), M)]; say('dying stars, median %.2f, 16 to 84%% %.2f to %.2f' % tuple(np.quantile(Mg, [.5, .16, .84])))
rl = lambda q: .49 * q ** (2 / 3) / (.6 * q ** (2 / 3) + np.log(1 + q ** (1 / 3))); MC = np.r_[np.linspace(.15, .47, 80), np.linspace(.53, 1.0, 120)]
def radius(mc, m): L = np.where(mc < .48, 10 ** 5.3 * mc ** 6, np.maximum(59250 * (mc - .522), 1500)); return 1.1 * m ** -.3 * (L ** .4 + .383 * L ** .76)
ifm = np.where(Mg < 2.85, .489 + .08 * Mg, .184 + .187 * Mg)
def go(rec, p, fr):
    R = radius(MC[None], Mg[:, None]) * RS * fr; R = np.where((MC > .48) & (MC > ifm[:, None]), 0, R); R = np.where((MC < .33) & (Mg[:, None] > 2.1), 0, R); f = R >= (a0 * rl(Mg / Mo))[:, None]; on = f.any(1); mc = MC[f.argmax(1)]; r = radius(mc, Mg) * RS * fr; T = Mg + Mo
    if rec == 'alpha': af = mc * Mo / 2 / (Mg * (Mg - mc) / (p * r) + Mg * Mo / 2 / a0)
    elif rec == 'gamma': h = np.clip(1 - p * (Mg - mc) / T, 1e-3, None); af = a0 * h ** 2 * (Mg * Mo) ** 2 / T * (mc + Mo) / (mc * Mo) ** 2
    else: q0, q = Mg / Mo, mc / Mo; af = p * a0 * (q0 / q) ** 2 * (1 + q0) / (1 + q) * np.exp(2 * (q - q0))
    return np.where(on, af, a0 * T / (ifm + Mo))
def dev(n, l, k): l = np.maximum(l[..., k], 1e-3); l = l * n[..., k].sum(-1, keepdims=True) / l.sum(-1, keepdims=True); l = np.maximum(l, .05); m = n[..., k]; return 2 * (l - m + np.where(m > 0, m * np.log(np.maximum(m, 1e-9) / l), 0)).sum(-1), l
for rec, ps in (('alpha', np.geomspace(.1, 20, 30)), ('gamma', np.linspace(1, 2.4, 30)), ('stable', np.geomspace(.1, 1, 12))):
    G = [(p, fr, np.histogram(go(rec, p, fr), E_)[0] / de * e) for p in ps for fr in (.7, 1., 1.4, 2.)]; L = np.array([x[2] for x in G])
    for lab, k in (('0.1 to 7 AU', np.arange(8)), ('0.1 to 2.8 AU', np.arange(6))):
        D, l = dev(n[None], L, k); b = D.argmin(); sm = np.zeros((4000, 8)); sm[:, k] = g.poisson(l[b], (4000, len(k))); v = np.min([dev(sm, L[j][None], k)[0] for j in range(len(L))], 0); say('%-7s %-14s best parameter %.2f, radius x %.1f: deviance %.1f, chance (parameters fitted again) %.1e; expected' % (rec, lab, G[b][0], G[b][1], D[b], max((v >= D[b]).mean(), 1 / 4000)), l[b].round(1), 'found', n[k].astype(int))
