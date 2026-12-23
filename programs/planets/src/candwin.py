"""Image test of all Gaia DR4 planet candidates on Gaia's own orbits (LOG.md, frozen 2026-12-23 05:05). usage: candwin.py learn | fit [n]   -> out/candwin.csv
Same measurement as winlight.py; new: one line-spread function per TDI gate, so that bright stars count too."""
import os, sys; act = sys.argv[1]; import time, numpy as np, pandas as pd; from multiprocessing import Pool
R = os.getcwd(); sys.path[:0] = [R, R + '/programs/dynamics', R + '/programs/allsky', R + '/programs/planets/src']; W = R + '/data/planets/win'; O = 'programs/planets/out/'; TP = 'data/planets/cand/template.npz'
import epimg_fit as EF; from epimg_fit import key, basis, NB; L = pd.read_csv(O + 'win_cand.csv').drop_duplicates('source_id').set_index('source_id'); u_ = pd.read_csv(O + 'win_ucd.csv'); REF = [int(s) for s in list(L.index[L.role == 'ref']) + list(u_[u_.role == 'ref'].source_id) if os.path.exists(f'{W}/{s}.npz') and not (s in L.index and L.role[s] == 'target')]; GA = [0, 4, 7, 8, 9, 10, 11, 12]; CTL = os.environ.get('CLIST'); NF = .003; GR = np.arange(-900., 901.)
def load(s):
    z = np.load(f"{W}/{s}.npz"); m = z["m"]; y = m[:, 11:] - m[:, 9:10]; w = np.isfinite(y); ns = w.sum(1); y = np.where(w, y, 0.); x = m[:, 5:6] + m[:, 6:7] * np.arange(18)[None]; pk = y.argmax(1); g = np.array([GA.index(int(q)) if int(q) in GA else -1 for q in m[:, 3]]); ok = (pk > 1) & (pk < ns - 2) & (y.max(1) > 0) & (g >= 0); v = np.where(w, np.maximum(y, 0) + 1.3 * np.maximum(m[:, 9:10], 0) + m[:, 10:11] * 20., 1e12)
    d = dict(t=(EF.ephem.tcb(z["tid"]) - EF.ephem.TREF) / EF.ephem.YR, tid=z["tid"], fov=m[:, 0].astype(int), row=m[:, 1].astype(int), k=m[:, 2].astype(int), th=m[:, 4], x=x, y=y, v=v); c = np.clip(y, 0, None) * (abs(np.arange(18)[None] - pk[:, None]) < 3); d["x0"] = (x * c).sum(1) / c.sum(1); d["A"] = c.sum(1) * 1.1; d['K'] = key(d) + 126 * g; d['g'] = g; d['sid'] = np.full(len(pk), s); return {a: b[ok] for a, b in d.items()}
TB = {}
def tables(C):
    c = np.repeat(C, len(GR), 0); u = np.tile(GR, len(C))[:, None]
    for n, f in (('v', EF.val), ('d', EF.der), ('d2', EF.der2)): TB[n] = f(c, u).reshape(len(C), len(GR)).astype('f8')
def look(n):
    def f(K, u): x = np.clip(np.nan_to_num(u, nan=0.) + 900., 0, 1799.999); j = x.astype(np.int32); r = x - j; T_ = TB[n]; k = K[:, None]; return T_[k, j] * (1 - r) + T_[k, j + 1] * r
    return f
val, der, der2 = look('v'), look('d'), look('d2')
def moments(d, inj=None, nit=7):
    y, x, x0, A, v, K = (d[k] for k in ('y', 'x', 'x0', 'A', 'v', 'K')); x0, A = x0.copy(), A.copy()
    if inj is not None: f, off = inj; y = (1 - f) * y + f * A[:, None] * val(K, x - x0[:, None] - off[:, None])
    for it in range(nit):
        u = x - x0[:, None]; Y = y / A[:, None]; w = A[:, None] ** 2 / (v + (NF * A[:, None]) ** 2); l_ = val(K, u); X = np.stack([l_, der(K, u), der2(K, u) / 2 * 1e3, np.ones_like(l_) * .01], -1); Ni = np.linalg.inv(np.einsum('nij,nik,ni->njk', X, X, w) + 1e-6 * np.eye(4)); p = np.einsum('nij,nj->ni', Ni, np.einsum('nij,ni,ni->nj', X, w, Y))
        if it < nit - 1: x0 -= np.nan_to_num(np.clip(p[:, 1] / p[:, 0], -20, 20)); A *= np.nan_to_num(np.clip(p[:, 0], .5, 1.5), nan=1.)
    if inj is None: d['x0'], d['A'] = x0, A
    c2 = np.sqrt((w * (Y - np.einsum('nij,nj->ni', X, p)) ** 2).mean(1)); return 1e3 * p[:, 2] / p[:, 0], 1e3 * np.sqrt(Ni[:, 2, 2]), c2
if act == 'learn':
    Z = [load(s) for s in REF]; Z = {k: np.concatenate([d[k] for d in Z if len(d['t']) > 60]) for k in Z[0]}; n = len(Z['t']); print(len(REF), 'references', n, 'windows', dict(zip(GA, np.bincount(Z['g'], minlength=len(GA)))), flush=True); C = np.zeros((126 * len(GA), NB)); good = np.ones(n, bool); IK = {q: np.where(Z['K'] == q)[0] for q in np.unique(Z['K'])}
    BG = basis(GR[:, None]).reshape(len(GR), NB); c_ = np.random.default_rng(0).random((1, NB)); SG = np.sign(np.corrcoef(EF.der(np.repeat(c_, len(GR), 0), GR[:, None])[300:1500, 0], np.gradient(BG @ c_[0])[300:1500])[0, 1]); print('derivative sign', SG, 'scale', np.median(EF.der(np.repeat(c_, len(GR), 0), GR[:, None])[300:1500, 0] / np.gradient(BG @ c_[0])[300:1500]), flush=True)
    for it in range(8):
        rs = np.full(n, np.inf)
        for q, I in IK.items():                                    # one instrument configuration at a time: template, then position and flux of its windows
            i = I[good[I]]; bk = lambda i: (Z['x'][i] - Z['x0'][i, None], Z['y'][i] / Z['A'][i, None], Z['A'][i, None] ** 2 / (Z['v'][i] + (NF * Z['A'][i, None]) ** 2))
            if len(i) < 60: C[q] = 0; continue
            sub = i if len(i) < 2500 else i[:: len(i) // 2500 + 1]; u, Y, w = bk(sub); b = BG[np.clip(np.nan_to_num(u) + 900., 0, 1800).round().astype(int)].reshape(-1, NB); w1 = w.ravel(); C[q] = np.linalg.solve((b * w1[:, None]).T @ b + 1e-4 * w1.mean() * np.eye(NB), (b * w1[:, None]).T @ Y.ravel()); T0 = BG @ C[q]; T1 = np.gradient(T0); u, Y, w = bk(I); r_ = np.clip(np.nan_to_num(u), -899, 899); l_, d1 = np.interp(r_, GR, T0), np.interp(r_, GR, T1) * SG; X = np.stack([l_, d1, np.ones_like(l_) * .01], -1); p = np.linalg.solve(np.einsum('nij,nik,ni->njk', X, X, w) + 1e-9 * np.eye(3), np.einsum('nij,ni,ni->nj', X, w, Y)[..., None])[..., 0]
            Z['x0'][I] -= np.clip(np.nan_to_num(p[:, 1]), -20, 20); Z['A'][I] *= np.clip(np.nan_to_num(p[:, 0], nan=1.), .8, 1.2); rs[I] = np.sqrt(((Y - np.einsum('nij,nj->ni', X, p)) ** 2 * w).mean(1))
        f = np.isfinite(rs); good = rs < 3 * np.median(rs[f]); print(it, 'configurations', (abs(C).sum(1) > 0).sum(), 'median chi %.3f' % np.median(rs[f]), 'by gate', [round(float(np.median(rs[f & (Z['g'] == g)])), 2) if (f & (Z['g'] == g)).any() else None for g in range(len(GA))], flush=True)
    tables(C); km = np.full(len(C), np.nan)
    for q, I in IK.items():
        if abs(C[q]).sum() > 0: m = moments({k: Z[k][I].copy() for k in ('y', 'x', 'x0', 'A', 'v', 'K')}, nit=2); km[q] = np.nanmedian(m[0][good[I]])
    np.savez_compressed(TP, C=C, km=km); print('LEARNED'); sys.exit()
L = pd.read_csv(O + CTL + '.csv').drop_duplicates('source_id').set_index('source_id') if CTL else L; z_ = np.load(TP); tables(z_['C']); km = z_['km']
def visits(d, inj=None):
    q, e, c2 = moments(d, inj); f = pd.DataFrame(dict(q=q - km[d['K']], e=e, tid=d['tid'], t=d['t'], th=d['th'], fov=d['fov'], c2=c2)); f = f[np.isfinite(f.q + f.e)]; m = f.groupby('tid').q.transform('median'); f = f[abs(f.q - m) < 5 * np.hypot(f.e, 40)]; f['w'] = 1 / (f.e ** 2 + 1600.); f['qw'] = f.q * f.w
    return f.groupby('tid').agg(qw=('qw', 'sum'), w=('w', 'sum'), t=('t', 'mean'), th=('th', 'mean'), fov=('fov', 'first'), n=('q', 'size')).query('n>=3').assign(q=lambda v: v.qw / v.w).sort_values('t')
def orbit(r):
    ms = r.m1 if np.isfinite(r.m1) else .9; sep = r.parallax * ((1.75 if ms > .6 else 1.9) * ms * (r.period / 365.25) ** 2) ** (1 / 3); w, O_, ci = np.radians(r.arg_periastron), np.radians(r.pos_ascending_node), np.cos(np.radians(r.inclination)); cw, sw, cO, sO = np.cos(w), np.sin(w), np.cos(O_), np.sin(O_)
    return dict(P=r.period, e=min(r.eccentricity, .97), ph=r.t_periastron / r.period, ti=sep * np.array([cw * cO - sw * sO * ci, cw * sO + sw * cO * ci, -sw * cO - cw * sO * ci, -sw * sO + cw * cO * ci]), sep=sep, a=r.semi_major_axis)
def pos(o, t):
    M = np.mod(2 * np.pi * (t * 365.25 / o['P'] - o['ph']) + np.pi, 2 * np.pi) - np.pi; E = M + o['e'] * np.sin(M)
    for _ in range(60): E -= (E - o['e'] * np.sin(E) - M) / (1 - o['e'] * np.cos(E))
    x = np.cos(E) - o['e']; y = np.sqrt(1 - o['e'] ** 2) * np.sin(E); A, B, F_, G = o['ti']; return B * x + G * y, A * x + F_ * y
def proj(o, t, th, rot=0.): E, N = pos(o, t); return E * np.sin(th + rot) + N * np.cos(th + rot)
def slope(v, o, rot=0., full=False):
    if len(v) < 14: return (np.nan,) * 4
    D2 = proj(o, v.t.values, v.th.values, rot) ** 2; X = np.column_stack([D2, np.ones(len(v)), np.sin(2 * v.th), np.cos(2 * v.th), v.fov == 1]).astype(float); y = v.q.values; w = np.sqrt(v.w.values); k = np.ones(len(y), bool)
    for _ in range(4): b = np.linalg.lstsq(X[k] * w[k, None], y[k] * w[k], rcond=None)[0]; r = y - X @ b; s = 1.4826 * np.median(abs(r[k])); k = abs(r) < 5 * max(s, 10)
    cv = np.linalg.pinv((X[k] * w[k, None]).T @ (X[k] * w[k, None])) * ((r[k] * w[k]) ** 2).sum() / max(k.sum() - 5, 1); return b[0], np.sqrt(cv[0, 0]), s, b[1]
def one(s):
    try: d = load(s); v = visits(d); r = L.loc[s]; o = orbit(r); fl = np.median(d['A'])
    except Exception as e: return dict(source_id=s, err=repr(e)[:80])
    if len(v) < 14 or not np.isfinite(o['sep']): return dict(source_id=s, err='few')
    near = np.argsort(abs(np.log(RFL / fl)))[:61]; pick = near[hash(s) % 61]; near = [i for i in near if i != pick]; g = {}
    for nm, rot, o_ in (('', 0., o), ('_rot', np.pi / 2, o), ('_ph', 0., dict(o, ph=o['ph'] + .25))): a = slope(v, o_, rot); z = np.array([slope(RV[i], o_, rot)[0] for i in near]); z = z[np.isfinite(z)]; g.update({'ff' + nm: a[0], 'eff' + nm: a[1], 'med' + nm: np.median(z), 'sc' + nm: (np.quantile(z, .84) - np.quantile(z, .16)) / 2}); g.update(dict(scat=a[2], const=a[3]) if nm == '' else {})
    b = slope(RV[pick], o); R_ = []
    for i in near[:4]: D_ = RD[i]; R_.append(slope(visits(D_, (.5, proj(o, D_['t'], D_['th']))), o)[0])
    return dict(source_id=s, flux=fl, n=len(v), gated=np.mean(d['g'] > 0), sep=o['sep'], a=o['a'], **g, blank=b[0], eblank=b[1], equal=np.nanmedian(R_), consts=np.median([slope(RV[i], o)[3] for i in near[:25]]))
RD = [load(s) for s in REF]; RD = [d for d in RD if len(d['t']) > 60]
def _v(i): v = visits(RD[i]); return v, RD[i]['x0'], RD[i]['A']
if __name__ == '__main__':
    t0 = time.time(); NPR = int(os.environ.get('NP', 3))
    with Pool(NPR) as p: RV = p.map(_v, range(len(RD)), chunksize=8)
    for d, r in zip(RD, RV): d['x0'], d['A'] = r[1], r[2]
    RV = [r[0] for r in RV]; k = [i for i, v in enumerate(RV) if len(v) > 20]; RD, RV = [RD[i] for i in k], [RV[i] for i in k]; RFL = np.array([np.median(d['A']) for d in RD]); print(len(RD), 'references ready', f'{time.time() - t0:.0f}s', flush=True)
    T = [int(s) for s in L.index[L.role == 'target'] if os.path.exists(f'{W}/{s}.npz')]; T = T[:int(sys.argv[2])] if len(sys.argv) > 2 else T; old = pd.read_csv(O + (CTL + '_fit.csv' if CTL else 'candwin.csv')) if os.path.exists(O + (CTL + '_fit.csv' if CTL else 'candwin.csv')) and len(sys.argv) <= 2 else None; T = [s for s in T if old is None or s not in set(old.source_id)]; out = []; print(len(T), 'targets', flush=True); F = O + ((CTL + '_fit.csv' if CTL else 'candwin.csv') if len(sys.argv) <= 2 else 'candwin_test.csv')
    def save(): d = pd.DataFrame(out); d = d if old is None else pd.concat([old, d]); d.to_csv(F, index=False); return len(d)
    with Pool(NPR) as p:
        for j, r in enumerate(p.imap_unordered(one, T, chunksize=4)):
            out.append(r)
            if j % 300 == 299: print(j + 1, save(), f'{time.time() - t0:.0f}s', flush=True)
    print('CANDFIT DONE', save(), f'{time.time() - t0:.0f}s')
