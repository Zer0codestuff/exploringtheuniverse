"""Goal I, question 2: glow of white dwarfs beside red dwarfs. usage: rdglow.py train | light | heavy (heavy opens the test; run once)
z = [log10 F_blue - prediction from the red and infrared bands] ; per star likelihoods from made-up white dwarfs added in all bands to similar single red dwarfs."""
import sys, glob, os; sys.path[:0] = ['.', 'programs/planets/src', 'programs/dynamics']; import numpy as np, pandas as pd; from scipy.interpolate import RegularGridInterpolator as RGI; from sklearn.ensemble import HistGradientBoostingRegressor as H; from sklearn.linear_model import RidgeCV; from sklearn.preprocessing import PolynomialFeatures, StandardScaler; from sklearn.pipeline import make_pipeline; D = 'data/planets/hv/'
# white dwarf magnitudes (hydrogen, Montreal); column numbers counted in the header line, 'log g' is one column
def wdgrid():
    M, T = [], {}
    for p in sorted(glob.glob('data/dynamics/cool/t/Table_Mass_*')):
        L = open(p).read().split('\n'); h = L[1].split(); R = []
        for l in L[2:]:
            try: v = [float(x) for x in l.split()]
            except ValueError: break
            if len(v) < 40: break
            R.append(v)
        T[float(p.split('_')[-1])] = np.array(R)
    return T
BAND = dict(G=37, BP=38, RP=39, B=5, V=6, J=9, H=10, K=11, g=25, r=26, i=27, z=28)
AG = np.log10(np.geomspace(2e7, 1.35e10, 120)); T = wdgrid(); MS = np.array(sorted(T))
CUB = {b: np.array([np.interp(AG, np.log10(T[m][::-1, 48] if T[m][0, 48] > T[m][-1, 48] else T[m][:, 48]), (T[m][::-1, c] if T[m][0, 48] > T[m][-1, 48] else T[m][:, c])) for m in MS]) for b, c in BAND.items()}
def wd(m, lage):                                                    # absolute magnitudes of a white dwarf, mass and log10 cooling age arrays
    m = np.clip(m, MS[0], MS[-1]); return {b: RGI((MS, AG), CUB[b])(np.stack([m, np.clip(lage, AG[0], AG[-1])], -1)) for b in BAND}
COL = dict(G='phot_g_mean_mag', BP='phot_bp_mean_mag', RP='phot_rp_mean_mag', B='b_jkc', V='v_jkc', g='g_sdss', r='r_sdss', i='i_sdss', z='z_sdss', J='j_m', H='h_m', K='k_m')
def load():
    a = pd.read_parquet(D + 'glow.parquet').drop_duplicates('source_id').set_index('source_id')
    for b, l in (('J', 'j'), ('H', 'h'), ('K', 'k')): a.loc[~(a[l + '_msigcom'] < .1), l + '_m'] = np.nan
    for b in ('b_jkc', 'v_jkc', 'g_sdss', 'r_sdss', 'i_sdss', 'z_sdss'): a.loc[~(a['e_' + b] < .3), b] = np.nan
    dm = 5 * np.log10(a.parallax / 100); X = pd.DataFrame({b: a[c] + dm for b, c in COL.items()}); X['dm'] = dm; X['kind'] = a.kind; return X[X.BP.notna() & X.RP.notna()], a
def add(X, w):                                                      # white dwarf light in every band (absolute magnitudes)
    Y = X.copy()
    for b in COL: Y[b] = -2.5 * np.log10(10 ** (-.4 * X[b].values) + 10 ** (-.4 * w[b]))
    return Y
def feat(X): return np.column_stack([X.RP, X.BP - X.RP, X.G - X.RP, X.RP - X.J, X.J - X.H, X.H - X.K, X.RP - X.K, X.G - X.dm])   # synthetic B, g, r, i are missing for 99% of the orbit hosts, so not used
def train():
    X, a = load(); t = X[X.kind == 'train']; k = np.random.default_rng(1).random(len(t)) < .5; A, B = t[k], t[~k]; rng = np.random.default_rng(2); F, Y = [feat(A)], [np.zeros(len(A))]
    for j in range(6):
        w = wd(rng.uniform(.5, 1.3, len(A)), np.log10(rng.uniform(.05e9, 10e9, len(A)))); Z = add(A, w); F.append(feat(Z)); Y.append(np.log10(10 ** (-.4 * (w['BP'] - A.BP.values)) + .01) + 2)
    m = H(max_iter=600, learning_rate=.05, max_leaf_nodes=31, min_samples_leaf=40, l2_regularization=1.).fit(np.concatenate(F), np.concatenate(Y)); import joblib; joblib.dump(m, D + 'glow.joblib'); B.to_parquet(D + 'glowB.parquet'); q0 = m.predict(feat(B)); print('null q', np.round(np.percentile(q0, [5, 50, 95, 99, 99.7]), 3), len(B)); c = np.percentile(q0, 99)
    for ms in (.6, 1.05, 1.2): print(ms, 'share above the 1% point of single stars, by cooling age', {g: round(float((m.predict(feat(add(B, wd(np.full(len(B), ms), np.full(len(B), np.log10(g * 1e9)))))) > c).mean()), 2) for g in (.5, 1, 2, 3, 4, 5, 6, 8)})
AGE = np.arange(.25, 10.01, .5)                                     # cooling ages in Gyr
def table(ids, mass, kind='wd', K=150):                            # per star: q, density of q for a dark companion, and for each cooling age
    import joblib; m = joblib.load(D + 'glow.joblib'); X, a = load(); B = pd.read_parquet(D + 'glowB.parquet'); C = lambda z: np.column_stack([z.RP / .3, (z.RP - z.K).fillna(z.RP - z.K.median()) / .15, z.dm / 1., (z.G - z.dm) / 1.]); cb = C(B); q0 = m.predict(feat(B)); O = []
    for s in ids:
        if s not in X.index: continue
        x = X.loc[[s]]; q = m.predict(feat(x))[0]; j = np.argsort(((cb - C(x)) ** 2).sum(1))[:K]; b = B.iloc[j]; h = .06; P = lambda v: np.mean(np.exp(-.5 * ((q - v) / h) ** 2)) / h / 2.5066 * .995 + .005 / 2; R = [P(q0[j])]; M2 = mass[s]; n = len(b); up = np.quantile(q0[j], .98); hit = []
        w = wd(np.full(n * len(AGE), M2 if kind == 'wd' else M2 / 2), np.log10(np.repeat(AGE, n) * 1e9))
        if kind == '2wd': w = {k: v - .7526 for k, v in w.items()}
        Z = add(pd.concat([b] * len(AGE)), w); v = m.predict(feat(Z)).reshape(len(AGE), n); O.append(dict(source_id=s, M2=M2, q=q, p0=(q0[j] >= q).mean(), up=up, **{f'L{i}': P(v[i]) for i in range(len(AGE))}, Ld=R[0], **{f'h{i}': (v[i] > up).mean() for i in range(len(AGE))}))
    return pd.DataFrame(O)
def hist(s, tmax): w = np.exp(s * AGE) * (AGE < tmax); return w / w.sum()
def fitmix(o, w):                                                   # ln L of the dark share d for a given age distribution
    L = o[[f'L{i}' for i in range(len(AGE))]].values @ w; d = np.linspace(0, 1, 101); l = np.log(d[:, None] * o.Ld.values + (1 - d[:, None]) * L).sum(1); return d, l
def rep(o, w, name):
    d, l = fitmix(o, w); p = np.exp(l - l.max()); p /= p.sum(); c = np.cumsum(p); H_ = o[[f'h{i}' for i in range(len(AGE))]].values @ w; print(f'{name}: n {len(o)}, glowing (2% level of single stars) {(o.q > o.up).sum()}, expected if all white dwarfs {H_.sum():.1f}, if all dark {.02 * len(o):.1f}; dark share {d[l.argmax()]:.2f} (95%: {d[np.searchsorted(c, .025)]:.2f} to {d[np.searchsorted(c, .975)]:.2f}); ln L all wd {l[0] - l.max():.1f}, all dark {l[-1] - l.max():.1f}', flush=True)
if __name__ == '__main__':
    S = pd.read_parquet(D + 'rdsel.parquet'); S = S[~S.wdhost.astype(bool) & (S.period > 100)]
    if sys.argv[1] == 'train': train()
    if sys.argv[1] == 'light':
        L = S[S.grp == 'LIGHT']; L = L.sample(min(len(L), 700), random_state=4); o = table(L.index, L.M2); o.to_parquet(D + 'glow_light.parquet'); best = None
        for s in np.arange(-1, 1.01, .1):
            d, l = fitmix(o, hist(s, 8)); best = max(best or (-1e9,), (l.max(), s, d[l.argmax()], l[0])); print(round(s, 1), round(l.max(), 1), d[l.argmax()], round(l[0], 1))
        print(best); rep(o, hist(best[1], 8), 'LIGHT')
    if sys.argv[1] == 'heavy':
        h = S[S.M2 > .85]
        for kind in ('wd', '2wd'):
            o = table(h.index, h.M2, kind); o.to_parquet(D + f'glow_heavy_{kind}.parquet')
            for n, k, tm in ((kind + ' > 0.95', o.M2 > .95, 10), (kind + ' > 0.95, birth over 8 Gyr', o.M2 > .95, 8), (kind + ' 0.95-1.17', o.M2.between(.95, 1.17), 10), (kind + ' >= 1.17', o.M2 >= 1.17, 10), (kind + ' 0.85-0.95', o.M2.between(.85, .95), 10)): rep(o[k], hist(.1, tm), n)
        print(o[['source_id', 'M2', 'q', 'up', 'p0']].sort_values('p0').head(15).round(3).to_string())
