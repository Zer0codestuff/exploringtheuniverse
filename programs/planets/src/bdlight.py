"""B2: raw image light test with two repairs: transits before 2014-11-29 (first weeks, images out of shape, not used by DPAC either) are dropped, and the common change of the image width with time (focus) is removed, learned per telescope from the reference stars.
Each star gets its own light share f(1-f) on its orbit, the blank scatter of about 60 quiet stars on the same track, and injected second stars of the light share that the star pair needs. -> out/bdlight.csv    usage: CLIST=win_bd bdlight.py fit"""
import sys; sys.path[:0] = ['programs/planets/src']; import candwin as cw; from candwin import *
T0 = -2.6
def common(RV):                                                    # running median of the reference widths, per telescope
    a = pd.concat([v.assign(q=v.q - v.q.median()) for v in RV]); a = a[a.t > T0]; g = np.arange(T0, 2.6, .01); o = {}
    for f in (1, 2):
        b = a[a.fov == f].sort_values('t'); t, q = b.t.values, b.q.values; y = np.array([np.median(q[slice(*np.searchsorted(t, [x - h, x + h]))]) if (h := next((h for h in (.012, .025, .05, .1) if np.diff(np.searchsorted(t, [x - h, x + h]))[0] >= 25), None)) else np.nan for x in g]); k = np.isfinite(y); o[f] = np.interp(g, g[k], y[k])
    return g, o
def clean(v): v = v[v.t > T0].copy(); v['q'] = v.q - np.where(v.fov == 1, np.interp(v.t, CM[0], CM[1][1]), np.interp(v.t, CM[0], CM[1][2])); return v
def one(s):
    try: d = load(s); v = clean(visits(d)); r = cw.L.loc[s]; o = orbit(r); fl = np.median(d['A'])
    except Exception as e: return dict(source_id=s, err=repr(e)[:80])
    if len(v) < 14: return dict(source_id=s, err='few')
    near = np.argsort(abs(np.log(cw.RFL / fl)))[:60]; a = slope(v, o); g = dict(source_id=s, flux=fl, n=len(v), ff=a[0], eff=a[1], scat=a[2], const=a[3]); C2 = [slope(cw.RV[i], o) for i in near]; z = np.array([c[0] for c in C2]); z = z[np.isfinite(z)]; g.update(med=np.median(z), sc=(np.quantile(z, .84) - np.quantile(z, .16)) / 2, nblank=len(z), consts=np.median([c[3] for c in C2]), sconst=np.std([c[3] for c in C2]))
    for nm, rot, o_ in (('rot', np.pi / 2, o), ('ph', 0., dict(o, ph=o['ph'] + .25))): b = slope(v, o_, rot); g.update({'ff_' + nm: b[0], 'eff_' + nm: b[1]})
    fs = r.SS_bmin if np.isfinite(r.SS_bmin) else r.bs
    if np.isfinite(fs):
        W_ = []
        for i in near[:12]: D_ = cw.RD[i]; W_.append(slope(clean(visits(D_, (fs, proj(o, D_['t'], D_['th'])))), o)[0] - slope(cw.RV[i], o)[0])
        g.update(fneed=fs, inj=np.nanmedian(W_), sinj=np.nanstd(W_))
    return g
if __name__ == '__main__':
    t0 = time.time(); NPR = int(os.environ.get('NP', 2))
    with Pool(NPR) as p: RV = p.map(cw._v, range(len(cw.RD)), chunksize=8)
    for d, r in zip(cw.RD, RV): d['x0'], d['A'] = r[1], r[2]
    k = [i for i, v in enumerate(RV) if len(v[0]) > 20]; cw.RD = [cw.RD[i] for i in k]; RV = [RV[i][0] for i in k]; CM = common(RV); print('common mode, mas^2: percentiles', *[np.percentile(CM[1][f], [0, 5, 50, 95, 100]).round(0) for f in (1, 2)]); cw.RV = [clean(v) for v in RV]; cw.RFL = np.array([np.median(d['A']) for d in cw.RD])
    T = [int(s) for s in cw.L.index[cw.L.role == 'target'] if os.path.exists(f'{W}/{s}.npz')]
    with Pool(NPR) as p: R = pd.DataFrame(list(p.imap_unordered(one, T, chunksize=2))).set_index('source_id')
    R.to_csv(O + os.environ.get('OUT', 'bdlight.csv')); R = R.join(cw.L); R['m'] = R.ff - R.med; R['e'] = np.hypot(R.eff, R.sc); R = R[R.sep > 12].sort_values(['role2', 'sep']); print(R[['role2', 'phot_g_mean_mag', 'sep', 'n', 'RK', 'x', 'dMG', 'fneed', 'inj', 'm', 'eff', 'sc', 'ff_rot', 'ff_ph', 'scat', 'const', 'consts', 'sconst']].round(3).to_string()); print('DONE', f'{time.time() - t0:.0f}s')
