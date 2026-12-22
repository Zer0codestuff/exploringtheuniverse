"""Cross-archive blind search: S_ast(f) + S_rv(f) on a common period grid for every star with 8+ RV nights -> out/rvblind.parquet
Null: independent permutation of astrometric residuals and of nightly velocities (within instrument)."""
import sys; sys.path.insert(0, 'programs/planets/src'); from joint import *
from scipy.stats import gumbel_r
F2 = fgrid(20., 6000., 6)
def rvprep(v, jit=2.):
    I = pd.get_dummies(v.ins).values.astype(float); X = np.column_stack([I, v.t.values]) if np.ptp(v.t) > 1.5 else I; s0 = {i: np.sqrt(max(jit ** 2, 0)) for i in v.ins.unique()}; e = np.hypot(v.e.values, v.ins.map(s0).values.astype(float)); Q, R = np.linalg.qr(X / e[:, None]); k = np.abs(np.diag(R)) > 1e-9; return Q[:, k], e, X.shape[1]
def rvpg(v, Y, f):
    Q, e, p = rvprep(v); W = 1 / e; a = 2 * np.pi * np.outer(f, v.t.values); A = np.stack([np.cos(a) * W, np.sin(a) * W], -1); A = A - np.einsum('nk,fkj->fnj', Q, np.einsum('nk,fnj->fkj', Q, A)); G = np.einsum('fni,fnj->fij', A, A); G += 1e-6 * (np.einsum('fii->f', G)[:, None, None] + 1e-9) * np.eye(2)
    Yw = np.atleast_2d(Y) * W; Yw = Yw - (Yw @ Q) @ Q.T; c0 = (Yw ** 2).sum(1); B = np.einsum('fni,mn->fmi', A, Yw); D = np.einsum('fmi,fim->mf', B, np.linalg.solve(G, np.swapaxes(B, 1, 2))); nu = max(len(v) - p - 2, 1); return nu / 2 * np.log(c0[:, None] / np.maximum(c0[:, None] - D, 1e-3 * c0[:, None] + 1e-9)), c0
def go(a):
    s, v, trp = a
    try:
        v = clean_rv(v, nmin=4)
        if v is None or len(v) < 8: return None
        tr = pd.read_parquet(O + trp, filters=[('sid', '==', s)]); c = CAT.loc[s]
        if len(tr) < 22 or not np.isfinite(c.C): return None
        st = star(s, tr, c, hg=hgof(s)); D, Sa, _ = st.pg(f=F2); Sr, c0 = rvpg(v, v.rv.values, F2); T = Sa[0] + Sr[0]; i = T.argmax(); rng = np.random.default_rng(int(s) % 2 ** 32); res = st.fit()[2]; b0 = st.y0 - res; sc = res / st.e0; n = 60
        Na = st.pg(np.array([b0 + rng.permutation(sc) * st.e0 for _ in range(n)]), f=F2)[1]; g = v.ins.values; Y = []
        for _ in range(n):
            y = v.rv.values.copy()
            for k in np.unique(g): w = np.where(g == k)[0]; y[w] = y[rng.permutation(w)]
            Y.append(y)
        Nr = rvpg(v, np.array(Y), F2)[0]; mx = lambda x: x.max(1); lf = lambda S, N: gumbel_r.logsf(S, *gumbel_r.fit(mx(N))) / np.log(10)
        return dict(sid=s, name=c.get('name'), G=c.G, C=c.C, plx=c.plx, n=st.n, nrv=len(v), span=np.ptp(v.t), rvrms=v.rv.std(), P=365.25 / F2[i], T=T[i], Sa=Sa[0][i], Sr=Sr[0][i], lft=lf(T[i], Na + Nr), Sam=Sa[0].max(), Pa=365.25 / F2[Sa[0].argmax()], lfa=lf(Sa[0].max(), Na), Srm=Sr[0].max(), Pr=365.25 / F2[Sr[0].argmax()], lfr=lf(Sr[0].max(), Nr), rms=1e3 * res.std(), se=1e3 * np.median(st.e0))
    except Exception as e: return dict(sid=s, err=repr(e)[:120])
CAT = pd.read_parquet(O + 'cat.parquet')
if __name__ == '__main__':
    R = pd.read_parquet(O + 'rvsky.parquet'); a = set(pd.read_parquet(O + 'tr25f.parquet', columns=['sid']).sid); b = set(pd.read_parquet(O + 'trrv.parquet', columns=['sid']).sid); J = [(int(s), g[['t', 'rv', 'e', 'ins']], 'tr25f.parquet' if s in a else 'trrv.parquet') for s, g in R.groupby('sid') if (s in a or s in b) and len(g) >= 8]; print(len(J), flush=True); L = []
    with Pool(5) as p:
        for o in p.imap_unordered(go, J, chunksize=2):
            if o: L.append(o)
            if len(L) % 100 == 0 and o: print(len(L), flush=True); pd.DataFrame(L).to_parquet(O + 'rvblind.parquet')
    pd.DataFrame(L).to_parquet(O + 'rvblind.parquet'); print('done', len(L))
