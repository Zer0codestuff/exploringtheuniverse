"""Blind search over a transit table with out-of-fold calibration. usage: blind.py transits.parquet out.parquet [nperm]"""
import sys; sys.path.insert(0, 'programs/planets/src')
from search import *; import folds
from multiprocessing import Pool
K = knots(dt=folds.DT); CAL = dict(np.load(O + 'calib.npz')) if os.path.exists(O + 'calib.npz') else {}
def star(sid, b, r, **kw):
    k = folds.klass(r.G); red = r.C > 1.9 and k is not None
    c = CAL.get(f'c{k}_{folds.fold(sid)}') if red else None
    hg = kw.pop('hg', None); s = Star(b, np.clip(r.C, 1.9, 4.8), r.rv, r.ra, r.dec, cal=c, K=K, **kw); s.hg = hg; return s
def hgof(sid, _c={}):
    if not _c: h = pd.read_parquet(O + 'hg.parquet'); _c['h'] = h[~h.index.duplicated()]
    h = _c['h']; return tuple(h.loc[sid][['hra', 'hde', 'era', 'ede', 'tH', 'tG']].astype(float)) if sid in h.index else None
def go(a):
    s, r, b, nperm = a
    try:
        st = star(s, b, r, hg=hgof(s) if os.environ.get('HG') else None); D, S, c0 = st.pg(); i = S[0].argmax(); P0 = 365.25 / F[i]; p, C, res, chi = st.fit(); base_ = st.y0 - res; sc = res / st.e0
        rng = np.random.default_rng(int(s) % 2 ** 32); Sn = np.concatenate([st.pg(np.array([base_ + rng.permutation(sc) * st.e0 for _ in range(50)]))[1].max(1) for _ in range(nperm // 50)])
        be = Sn.std() * np.sqrt(6) / np.pi; mu = Sn.mean() - .5772 * be; lf = -np.log10(np.e) * (S[0, i] - mu) / be            # log10 FAP, Gumbel tail
        q = st.orbit(P0); qc = st.orbit(P0, eccs=(0.02,)); f = lambda x: 1e3 * np.sqrt((x ** 2).mean())
        t, th = st.b.t.values, st.b.th.values; o = dict()
        # same period in each field of view, plus survival when scan-angle harmonics or acceleration are added
        for nm, ex in (('sa', np.column_stack([np.cos(k * th) for k in (2, 3, 4)] + [np.sin(k * th) for k in (2, 3, 4)])), ('acc', np.column_stack([t ** 2 * np.sin(th), t ** 2 * np.cos(th)]))):
            x2 = Star.__new__(Star); x2.__dict__.update(st.__dict__); x2.X = np.column_stack([st.X, ex]); x2.prior = np.r_[st.prior, np.zeros(ex.shape[1])]; x2.np = st.np + ex.shape[1]
            _, S2, _ = x2.pg(); j = S2[0].argmax(); o['S_' + nm] = S2[0, i]; o['P_' + nm] = 365.25 / F[j]; o['Sx_' + nm] = S2[0, j]
        M = r.mass if r.mass == r.mass else (.6 if r.C < 1.5 else np.nan)
        return dict(sid=s, name=r['name'], G=r.G, C=r.C, plx=r.plx, M=M, mult=r['mult'], n=st.n, nn=len(np.unique(np.round(t * 365.25 / 5))), rms0=f(res), rms1=f(q['r']), se=1e3 * np.median(st.e0), S=S[0, i], lfap=lf, P0=P0, P=q['P'], e=q['e'], a=1e3 * q['a'], inc=q['inc'], ac=1e3 * qc['a'], Pc=qc['P'], m=mass(q['a'], q['plx'], q['P'], M) / ME if M == M else np.nan, mc=mass(qc['a'], qc['plx'], qc['P'], M) / ME if M == M else np.nan, alpha=p[6] if st.T.any() else np.nan, ruwe=r.ruwe, mpk=r.mpk, **o)
    except Exception as e: return dict(sid=s, name='ERR ' + repr(e)[:60])
if __name__ == '__main__':
    d = pd.read_parquet(sys.argv[1]); cat = pd.read_parquet(O + 'cat.parquet'); nperm = int(sys.argv[3]) if len(sys.argv) > 3 else 100
    J = [(s, cat.loc[s], b, nperm) for s, b in d.groupby('sid') if s in cat.index and len(b) >= 22 and cat.loc[s].C == cat.loc[s].C]
    with Pool(int(os.environ.get('NP', 5))) as P: R = pd.DataFrame(P.imap_unordered(go, J, chunksize=8))
    R.sort_values('lfap').to_parquet(sys.argv[2]); print(len(R), R.lfap.isna().sum())
