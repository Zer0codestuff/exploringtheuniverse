"""Tilt of tertiaries with the inner inclination of each eclipsing binary inferred from its own eclipse depth and period (uniform discs, main-sequence radii, third light), then projected through the unknown node,
the inclination error and the detection bias of controls. usage: tiltgeo.py [L3max] [Rscale] -> out/tiltgeo_<L3max>_<Rscale>.csv"""
import sys; A_ = sys.argv[1:]; sys.path.insert(0, 'programs/planets/src'); from tiltown import *
L3M, RSC = float(A_[0]) if A_ else .5, float(A_[1]) if len(A_) > 1 else 1.; rng = np.random.default_rng(3); NI = 300
def roche(q): return .49 * q ** (2 / 3) / (.6 * q ** (2 / 3) + np.log(1 + q ** (1 / 3)))          # lobe radius of the star with mass ratio q = own / other
def overlap(d, a, b):
    """area of overlap of two discs"""
    lo, hi = np.minimum(a, b), np.maximum(a, b); x = np.clip((d * d + a * a - b * b) / (2 * d * a + 1e-12), -1, 1); y = np.clip((d * d + b * b - a * a) / (2 * d * b + 1e-12), -1, 1)
    z = a * a * np.arccos(x) + b * b * np.arccos(y) - .5 * np.sqrt(np.clip((-d + a + b) * (d + a - b) * (d - a + b) * (d + a + b), 0, None)); return np.where(d >= a + b, 0, np.where(d <= hi - lo, np.pi * lo ** 2, z))
def inner(P, M, dep, n=NI):
    """|cos i| of the inner orbit given depth [mag]: rejection sampling"""
    out = []; tot = 0; tol = .12
    for _ in range(12):
        N = 60000; q = rng.uniform(.2, 1, N); m1 = M / (1 + q); m2 = M - m1; a = 4.21 * P ** (2 / 3) * M ** (1 / 3); r = lambda m: np.where(m < 1.2, m ** .9, 1.2 ** .9 * (m / 1.2) ** .6) * RSC * np.exp(rng.normal(0, .12, N)) * (1 + rng.uniform(0, .6, N) * (m > .9)) / a
        l1, l2 = roche(1 / q), roche(q); r1, r2 = r(m1), r(m2); f1, f2 = r1 >= l1, r2 >= l2; con = f1 | f2; g = rng.uniform(1, 1.1, N); r1, r2 = np.where(con, l1 * g, r1), np.where(con, l2 * g, r2); s2 = np.where(con, rng.uniform(.75, 1.05, N), q ** 2.5)
        c = rng.uniform(0, 1, N); ov = overlap(c, r1, r2); L = np.pi * (r1 ** 2 + s2 * r2 ** 2); L = L / (1 - rng.uniform(0, L3M, N)); D = -2.5 * np.log10(1 - np.clip(ov * np.maximum(1, s2) / L, 0, .999)); k = abs(np.log(np.maximum(D, 1e-6) / dep)) < tol; out.append(c[k]); tot += k.sum()
        if tot >= n: break
        tol = min(tol * 1.3, .5)
    o = np.concatenate(out); return rng.choice(o, n) if len(o) >= 20 else None
def templates2(y, IN, w):
    n = len(y); e = y.eci0.clip(.0035, .2).values / np.sqrt(np.clip(1 - y.ci0.values ** 2, .03, 1)); k = np.clip(np.digitize(abs(y.ci0.values), X) - 1, 0, 19); L = np.zeros((n, len(TB) - 1)); Eff = np.zeros((n, len(TB) - 1)); xm = (X[1:] + X[:-1]) / 2
    for j in range(len(TB) - 1):
        cm = rng.uniform(np.cos(TB[j + 1]), np.cos(TB[j]), IN.shape); ci = IN; co = ci * cm + np.sqrt(1 - ci ** 2) * np.sqrt(1 - cm ** 2) * np.cos(rng.uniform(0, 2 * np.pi, IN.shape)); wt = np.interp(abs(co), xm, w)
        ob = abs(np.cos(np.arccos(np.clip(co, -1, 1)) + rng.normal(size=IN.shape) * e[:, None])); b = np.clip(np.digitize(ob, X) - 1, 0, 19); L[:, j] = ((b == k[:, None]) * wt).sum(1) / wt.sum(1); Eff[:, j] = wt.mean(1)
    return np.maximum(L, 1e-4), Eff.mean(0)
def fit(L, E, nb=60):
    g = np.random.default_rng(2); go = lambda ix: (lambda p: p / p.sum())(em(L[ix], 300)[0] / E); return go(np.arange(len(L))), (np.array([go(g.integers(0, len(L), len(L))) for _ in range(nb)]).std(0) if nb else None)
def lnl(L, E, p): q = p * E / (p * E).sum(); return np.log(L @ q).sum()
if __name__ == '__main__':
    d, c, own = load(); d['depth'] = d.derived_primary_ecl_depth.astype(float); d = d[((d.ratio >= 200) | d.conf) & d.ratio.between(10, 1e4) & d.depth.between(.01, 3) & np.isfinite(d.M)].copy(); F = f'data/planets/eb/inner_{L3M}_{RSC}.npz'
    I = [inner(r.pin, r.M, r.depth) for r in d.itertuples()]; ok = np.array([i is not None for i in I]); print('controls:', 'own' if own else 'catalogue', '| binaries whose depth the disc model reaches: %d of %d' % (ok.sum(), len(d))); d = d[ok]; IN = np.array([i for i in I if i is not None]); np.savez(F, sid=d.index.values, inner=IN.astype('f4')); mi = np.median(IN, 1)
    for a, b in ((0, .1), (.1, .2), (.2, .4), (.4, 3)): k = d.depth.between(a, b); print('   depth %.1f-%.1f: median inner |i-90| %.1f deg' % (a, b, np.degrees(np.arcsin(np.median(mi[k])))))
    R = []; tot = 0; rat = d.ratio.values
    for lo, hi in ((10, 100), (100, 200), (200, 400), (400, 800), (800, 1600), (1600, 3200), (3200, 1e4)):
        k = (rat >= lo) & (rat < hi); x = d[k]; w = weights(c, x, lo, hi, 0); L, E = templates2(x, IN[k], w); p, e = fit(L, E); l1, l0 = lnl(L, E, p), lnl(L, E, iso)
        # depth-blind version: inner inclinations shuffled among the binaries of the bin (same overall spread)
        sh = [lnl(*(lambda Q: (*Q, fit(*Q, 0)[0]))(templates2(x, IN[k][rng.permutation(k.sum())], w))) for _ in range(5)]
        R.append(dict(lo=lo, hi=hi, n=k.sum(), **{f't{j}': p[j] for j in range(6)}, **{f'e{j}': e[j] for j in range(6)}, dl_iso=l1 - l0, dl_shuffle=l1 - np.mean(sh), sd_shuffle=np.std(sh))); print('%5d-%5d n %4d tilt shares %s | below 20 deg %.2f | lnL over isotropic %.1f, over shuffled inner inclinations %.1f +- %.1f' % (lo, hi, k.sum(), ' '.join('%.2f+-%.2f' % z for z in zip(p, e)), p[:2].sum(), l1 - l0, l1 - np.mean(sh), np.std(sh)), flush=True)
    print('isotropic', iso.round(3)); pd.DataFrame(R).to_csv(f'programs/planets/out/tiltgeo_{L3M}_{RSC}.csv', index=False)
