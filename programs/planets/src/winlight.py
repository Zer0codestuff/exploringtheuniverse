"""Second light in the raw Gaia windows, tested against an astrometric orbit. If a small orbit is made by two similar stars, the image is stretched along the line that joins them:
excess along-scan variance q = f(1-f) D^2, D = separation projected on the scan, known in direction and size (Kepler) from the orbit. A dark companion gives 0, an equal pair 0.25.
usage: winlight.py get <group>   |   winlight.py fit <group>       groups: ucd (DataLink), halo (bulk files, G < 16). Needs out/win_<group>.csv: source_id, role (target/ref), P, M"""
import os, sys; act, grp = sys.argv[1:3]; os.environ['SMP'] = grp.split('_')[0]; sys.argv = ['x']; import io, time, zipfile, numpy as np, pandas as pd, requests
R = os.getcwd(); sys.path[:0] = [R, R + '/programs/dynamics', R + '/programs/allsky', R + '/programs/planets/src']; W = R + '/data/planets/win'
import epimg_get as EG; EG.O = W; L = pd.read_csv(f'programs/planets/out/win_{grp}.csv').drop_duplicates('source_id')
from concurrent.futures import ThreadPoolExecutor
def getdl(ids):
    for a in range(5):
        try:
            z = zipfile.ZipFile(io.BytesIO(requests.post('https://gea.esac.esa.int/data-server/data', data=dict(ID=','.join(map(str, ids)), RETRIEVAL_TYPE='EPOCH_IMAGE', DATA_STRUCTURE='DATAMODEL_GAIA', FORMAT='csv', RELEASE='Gaia DR4', USE_ZIP_ALWAYS='true'), timeout=900).content))
            d = pd.concat([pd.read_csv(io.BytesIO(z.read(n))) for n in z.namelist()]); break
        except Exception as e: err = repr(e)[:150]; time.sleep(4 * 2 ** a)
    else: print('ERR', len(ids), err, flush=True); return 0
    for s, g in d.groupby('source_id'): r = parse(g); np.savez_compressed(f'{W}/{s}.npz', tid=np.array([x[0] for x in r], 'int64'), m=np.array([x[1:] for x in r], 'f8'))
    return d.source_id.nunique()
def parse(d): d = d.copy(); d['g_class'] = 0; return EG.parse(d)     # faint stars: window classes 1 and 2 are one-dimensional, same 18 samples
def getbulk(ids):
    X = EG.findex(sorted({EG.region(i) for i in ids})); J = {}
    for s in ids:
        for f in X.f[(X.lo.astype('int64') <= s) & (X.hi.astype('int64') >= s)]: J.setdefault(f, []).append(s)
    def one(a):
        try: return EG.resbulk_sql(EG.HOST + a[0], 'select ' + ','.join(EG.COLS) + ' from {t} where source_id in (' + ','.join(map(str, a[1])) + ')')
        except Exception as e: print('ERR', a[0], str(e)[:100], flush=True)
    K = {}
    with ThreadPoolExecutor(6) as ex:
        for i, d in enumerate(ex.map(one, J.items())):
            if d is None: continue
            for s, g in d.groupby('source_id'): K.setdefault(s, []).extend(parse(g))
            if i % 50 == 49: print(i + 1, 'of', len(J), flush=True)
    for s, r in K.items(): np.savez_compressed(f'{W}/{s}.npz', tid=np.array([x[0] for x in r], 'int64'), m=np.array([x[1:] for x in r], 'f8'))
if act == 'get':
    ids = [int(s) for s in L.source_id if not os.path.exists(f'{W}/{s}.npz')]; t = time.time(); print(len(ids), 'to fetch', flush=True)
    if grp.startswith('ucd'):
        with ThreadPoolExecutor(4) as ex: print(sum(ex.map(getdl, [ids[i:i + 8] for i in range(0, len(ids), 8)])))
    else: getbulk(ids)
    print('DONE', f'{time.time()-t:.0f}s'); sys.exit()

import epimg_fit as EF; EF.O = W; from epimg_fit import load, key, val, der, der2, basis, NB; from ucdblind import *
g = cat(); T = pd.read_parquet(TR, filters=[('sid', 'in', L.source_id.tolist())]); PC = {}
def track(sid, P0, M):
    """relative separation vector (E, N) in mas as a function of time for an equal pair of total mass M on the fitted orbit; None if no orbit"""
    r = g.loc[sid]; b = T[T.sid == sid].drop_duplicates('tid').reset_index(drop=True); st = ustar(sid, b, r, cal=True, floor=FL, clip=7.); q = st.orbit(P0); P, e, ph = q['P'], q['e'], q['ph']; A, B, F_, G = q['p'][-4:]; a = q['a']; s = q['plx'] * (M * (P / 365.25) ** 2) ** (1 / 3) / a
    return dict(P=P, e=e, ph=ph, ti=np.array([A, B, F_, G]) * s, sep=a * s, chi=q['chi'], S=st.pg()[1][0].max(), n=st.n, a=a)
def pos(o, t):
    M = np.mod(2 * np.pi * (t * 365.25 / o['P'] - o['ph']), 2 * np.pi); E = M + o['e'] * np.sin(M)
    for _ in range(40): E -= (E - o['e'] * np.sin(E) - M) / (1 - o['e'] * np.cos(E))
    x = np.cos(E) - o['e']; y = np.sqrt(1 - o['e'] ** 2) * np.sin(E); A, B, F_, G = o['ti']; return B * x + G * y, A * x + F_ * y

have = [s for s in L.source_id if os.path.exists(f'{W}/{s}.npz')]; refs = [s for s in have if L.role[L.source_id == s].iloc[0] == 'ref']; tar = [s for s in have if s not in set(refs)]
def ld(s):
    try: d = load(s)
    except Exception: return None
    if len(d['t']) < 60: return None
    k = d['gate'] == 0; d = {a: b[k] for a, b in d.items()}; d['sid'] = np.full(k.sum(), s); d['K'] = key(d); return d
D = [d for d in map(ld, refs + tar) if d is not None and len(d['t']) > 60]; Z = {k: np.concatenate([d[k] for d in D]) for k in D[0]}; isR = np.isin(Z['sid'], refs); print(len(set(Z['sid'][isR])), 'references', isR.sum(), 'windows;', len(set(Z['sid'][~isR])), 'targets', (~isR).sum(), 'windows', flush=True)
C = np.zeros((126, NB)); good = np.ones(len(isR), bool); NF = .003
for it in range(7):                                                # line-spread function per field, row and strip from the references
    u = Z['x'] - Z['x0'][:, None]; Y = Z['y'] / Z['A'][:, None]; w_ = Z['A'][:, None] ** 2 / (Z['v'] + (NF * Z['A'][:, None]) ** 2)
    for q in np.unique(Z['K']):
        i = np.where((Z['K'] == q) & good & isR)[0]
        if len(i) < 60: C[q] = 0; continue
        b = basis(u[i]).reshape(-1, NB); w = w_[i].ravel(); C[q] = np.linalg.solve((b * w[:, None]).T @ b + 1e-4 * w.mean() * np.eye(NB), (b * w[:, None]).T @ Y[i].ravel())
    c = C[Z['K']]; l_, d1 = val(c, u), der(c, u); X = np.stack([l_, d1, np.ones_like(l_) * .01], -1); N = np.einsum('nij,nik,ni->njk', X, X, w_) + 1e-9 * np.eye(3); p = np.linalg.solve(N, np.einsum('nij,ni,ni->nj', X, w_, Y)[..., None])[..., 0]
    Z['x0'] -= np.clip(np.nan_to_num(p[:, 1]), -20, 20); Z['A'] *= np.clip(np.nan_to_num(p[:, 0], nan=1.), .8, 1.2); r = np.sqrt((((Y - (X @ p[..., None])[..., 0]) ** 2 * w_)).mean(1)); hv = np.abs(c).sum(1) > 0; good = hv & (r < 3 * np.median(r[hv & isR]) if 1 else hv)
good = hv & (r < 12 * np.median(r[hv & isR]))
def moments(y, x, x0, A, v, K, inj=None):
    c = C[K]; x0 = x0.copy(); A = A.copy()
    if inj is not None: f, off = inj; y = (1 - f) * y + f * A[:, None] * val(c, x - x0[:, None] - off[:, None])
    for it in range(4):
        u = x - x0[:, None]; Y = y / A[:, None]; w = A[:, None] ** 2 / (v + (NF * A[:, None]) ** 2); l_ = val(c, u); X = np.stack([l_, der(c, u), der2(c, u) / 2 * 1e3, np.ones_like(l_) * .01], -1); Ni = np.linalg.pinv(np.einsum('nij,nik,ni->njk', X, X, w) + 1e-9 * np.eye(4)); p = np.einsum('nij,nj->ni', Ni, np.einsum('nij,ni,ni->nj', X, w, Y))
        if it < 3: x0 -= np.clip(p[:, 1] / p[:, 0], -20, 20); A *= np.clip(p[:, 0], .5, 1.5)
    return 1e3 * p[:, 2] / p[:, 0], 1e3 * np.sqrt(Ni[:, 2, 2])
A6 = lambda i: [Z[k][i] for k in ('y', 'x', 'x0', 'A', 'v', 'K')]
Z['q'], Z['eq'] = moments(*A6(slice(None))); km = pd.Series(Z['q'][good & isR]).groupby(Z['K'][good & isR]).median()
def visits(i, inj=None):
    """windows of one star -> one q per transit (weighted, robust), constant instrument term removed"""
    q, e = (Z['q'][i], Z['eq'][i]) if inj is None else moments(*A6(i), inj=inj); d = pd.DataFrame(dict(q=q, e=e, K=Z['K'][i], tid=Z['tid'][i], t=Z['t'][i], th=Z['th'][i], fov=Z['fov'][i])); d['q'] -= d.K.map(km); d = d[np.isfinite(d.q + d.e)]; m = d.groupby('tid').q.transform('median'); d = d[abs(d.q - m) < 5 * np.hypot(d.e, 40)]
    d['w'] = 1 / (d.e ** 2 + 40. ** 2); d['qw'] = d.q * d.w; v = d.groupby('tid').agg(qw=('qw', 'sum'), w=('w', 'sum'), t=('t', 'mean'), th=('th', 'mean'), fov=('fov', 'first'), n=('q', 'size')).query('n>=4'); v['q'] = v.qw / v.w; return v.sort_values('t')
def slope(v, o):
    E, N_ = pos(o, v.t.values); D2 = (E * np.sin(v.th) + N_ * np.cos(v.th)).values ** 2; X = np.column_stack([D2, np.ones(len(v)), np.sin(2 * v.th), np.cos(2 * v.th), v.fov == 1]).astype(float); y = v.q.values; w = np.sqrt(v.w.values); k = np.ones(len(y), bool)
    if len(v) < 14: return np.nan, np.nan, np.nan, np.nan, 0
    for _ in range(4): b = np.linalg.lstsq(X[k] * w[k, None], y[k] * w[k], rcond=None)[0]; r = (y - X @ b); s = 1.4826 * np.median(abs(r[k])); k = abs(r) < 5 * max(s, 10)
    cv = np.linalg.pinv((X[k] * w[k, None]).T @ (X[k] * w[k, None])) * ((r[k] * w[k]) ** 2).sum() / max(k.sum() - 5, 1); return b[0], np.sqrt(cv[0, 0]), s, D2[k].std(), k.sum()
IX = {s: np.where((Z['sid'] == s) & good)[0] for s in np.unique(Z['sid'])}; V = {s: visits(i) for s, i in IX.items()}; G_ = pd.Series({s: np.median(Z['A'][i]) for s, i in IX.items()}); RF = [s for s in V if s in set(refs) and len(V[s]) > 20]
if __name__ == '__main__':
    out = []
    for s in tar:
        if s not in V: continue
        rw = L[L.source_id == s].iloc[0]; o = track(s, rw.P, rw.M); a = slope(V[s], o); near = sorted(RF, key=lambda z: abs(np.log(G_[z] / G_[s])))[:60]; z = np.array([slope(V[x], o)[0] for x in near]); z = z[np.isfinite(z)]; sc = (np.quantile(z, .84) - np.quantile(z, .16)) / 2
        E, N_ = pos(o, Z['t'][IX[s]]); off = E * np.sin(Z['th'][IX[s]]) + N_ * np.cos(Z['th'][IX[s]]); inj = slope(visits(IX[s], (.5, off)), o)[0] - a[0]     # an equal second star put on the track of the same windows
        out.append(dict(source_id=s, P=o['P'], e=o['e'], sep=o['sep'], a=o['a'], n=a[4], D2sd=a[3], qscat=a[2], ff=a[0], eff=a[1], refmed=np.median(z), refsc=sc, inj=inj, ff_cal=(a[0] - np.median(z)) / max(inj, .02) * .25, e_cal=np.hypot(sc, a[1] * 0) / max(inj, .02) * .25)); print({k: (round(float(v), 3) if k != 'source_id' else v) for k, v in out[-1].items()}, flush=True)
    pd.DataFrame(out).to_csv(f'programs/planets/out/winlight_{grp}.csv', index=False)
