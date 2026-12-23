"""B2: light share f of the companion by a direct fit of a second star image at the place given by the orbit (opposite to the wobble of the light), in every raw window. Free per window: position, flux, sky; free per star: constant width change, its two scan angle terms and the telescope difference;
the common focus drift of the reference stars is removed. Quiet stars of the same flux on the same track give the error; injected second stars check the scale. -> out/bdshare.csv   usage: CLIST=win_bd bdshare.py fit"""
import sys; sys.path[:0] = ['programs/planets/src']; import candwin as cw, bdlight as bl; from candwin import *
def prep(s_or_d, common=True):                                     # one-star fit of all windows, windows after 2014-11-29 only
    d = load(s_or_d) if not isinstance(s_or_d, dict) else {k: v.copy() for k, v in s_or_d.items()}; k = d['t'] > bl.T0; d = {a: b[k] for a, b in d.items()}; d['q'], d['eq'], d['c2'] = moments(d); return d
def share(d, off, boot=0):
    K, u = d['K'], d['x'] - d['x0'][:, None]; Y = d['y'] / d['A'][:, None]; w = d['A'][:, None] ** 2 / (d['v'] + (NF * d['A'][:, None]) ** 2); l_ = val(K, u); T_ = val(K, u - off[:, None]) - l_; Q = der2(K, u) / 2 * 1e3; X = np.stack([l_, der(K, u), np.ones_like(l_) * .01], -1); Ni = np.linalg.inv(np.einsum('nij,nik,ni->njk', X, X, w) + 1e-6 * np.eye(3))
    pr = lambda z: z - np.einsum('nij,nj->ni', X, np.einsum('nij,nj->ni', Ni, np.einsum('nij,ni,ni->nj', X, w, z))); r, T_, Q = pr(Y), pr(T_), pr(Q); q0 = (km[K] + np.where(d['fov'] == 1, np.interp(d['t'], bl.CM[0], bl.CM[1][1]), np.interp(d['t'], bl.CM[0], bl.CM[1][2]))) / 1e3; ok = np.isfinite(q0) & (abs(d['q'] - np.nanmedian(d['q'])) < 6 * np.hypot(d['eq'], 60)); r = r - np.nan_to_num(q0)[:, None] * Q
    s2, c2 = np.sin(2 * d['th']), np.cos(2 * d['th']); B = np.stack([T_, Q, Q * s2[:, None], Q * c2[:, None], Q * (d['fov'] == 1)[:, None]], -1); rms = np.sqrt((w * r ** 2).mean(1)); w = w / np.maximum(1, rms / np.nanmedian(rms[ok]))[:, None] ** 2 * ok[:, None]; N = np.einsum('nij,nik,ni->njk', B, B, w); R_ = np.einsum('nij,ni,ni->nj', B, r, w); uq, g = np.unique(d['tid'], return_inverse=True); NT = np.zeros((len(uq), 5, 5)); RT = np.zeros((len(uq), 5)); np.add.at(NT, g, N); np.add.at(RT, g, R_)
    sol = lambda k: np.linalg.lstsq(NT[k].sum(0), RT[k].sum(0), rcond=None)[0]; p = sol(np.arange(len(uq)))
    if not boot: return p[0]
    rng = np.random.default_rng(1); return p[0], np.std([sol(rng.integers(0, len(uq), len(uq)))[0] for _ in range(boot)]), len(uq), p[1] * 1e3
def one(s):
    try: d = prep(s); r = cw.L.loc[s]; o = orbit(r); fl = np.median(d['A'])
    except Exception as e: return dict(source_id=s, err=repr(e)[:80])
    if len(d['t']) < 100: return dict(source_id=s, err='few')
    P_ = lambda e, o_=o, rot=0.: -proj(o_, e['t'], e['th'], rot); f = share(d, P_(d), 200); g = dict(source_id=s, flux=fl, f=f[0], ef=f[1], nt=f[2], wid0=f[3], f_opp=share(d, -P_(d)), f_rot=share(d, P_(d, o, np.pi / 2)), f_ph=share(d, P_(d, dict(o, ph=o['ph'] + .5)))); near = np.argsort(abs(np.log(FL_ / fl)))[:60]; z = np.array([share(PD[i], P_(PD[i])) for i in near]); g.update(med=np.median(z), sc=(np.quantile(z, .84) - np.quantile(z, .16)) / 2, zmin=z.min(), zmax=z.max(), z95=np.quantile(z, .95))
    for ft in (.02, .1):
        h = []
        for i in near[:10]: D_ = {k: v for k, v in PD[i].items()}; of = P_(D_); D_['y'] = (1 - ft) * D_['y'] + ft * D_['A'][:, None] * val(D_['K'], D_['x'] - D_['x0'][:, None] - of[:, None]); D_['q'], D_['eq'], D_['c2'] = moments(D_); h.append(share(D_, of) - z[list(near).index(i)])
        g[f'inj{ft}'] = np.median(h)
    return g
if __name__ == '__main__':
    t0 = time.time(); NPR = int(os.environ.get('NP', 2))
    with Pool(NPR) as p: RV = p.map(cw._v, range(len(cw.RD)), chunksize=8)
    k = [i for i, v in enumerate(RV) if len(v[0]) > 20]; bl.CM = bl.common([RV[i][0] for i in k]); cw.RD = [cw.RD[i] for i in k]
    with Pool(NPR) as p: PD = p.map(prep, cw.RD, chunksize=8)
    k = [i for i, d in enumerate(PD) if len(d['t']) > 150]; PD = [PD[i] for i in k]; FL_ = np.array([np.median(d['A']) for d in PD]); T = [int(s) for s in cw.L.index[(cw.L.role == 'target') & (cw.L.sep > float(os.environ.get('SEP', 11)))] if os.path.exists(f'{W}/{s}.npz')]; print(len(PD), 'references', len(T), 'targets', f'{time.time() - t0:.0f}s', flush=True)
    with Pool(NPR) as p: R = pd.DataFrame(list(p.imap_unordered(one, T, chunksize=1))).set_index('source_id')
    R.to_csv(O + os.environ.get('OUT', 'bdshare.csv')); R = R.join(cw.L, rsuffix='_L'); R['need'] = R.SS_bmin.fillna(R.bs); print(R.sort_values(['role2', 'sep'])[['role2', 'phot_g_mean_mag', 'sep', 'RK', 'x', 'dMG', 'need', 'SB_bmin', 'f', 'ef', 'med', 'sc', 'zmin', 'zmax', 'f_opp', 'f_rot', 'f_ph', 'inj0.02', 'inj0.1', 'wid0', 'nt']].round(4).to_string()); print('DONE', f'{time.time() - t0:.0f}s')
