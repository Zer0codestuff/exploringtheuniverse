"""RV-only orbits (unpublished or rejected long-period signals included) tested against the epochs -> out/rv2all.parquet"""
import sys; sys.path.insert(0, 'programs/planets/src'); from rv2ast import *
def go(a):
    s, P0 = a
    try:
        st, v, M = mk(s); L = [rvonly(v, p, n=12, seed=k) for k, p in enumerate((P0, P0 * .7, P0 * 1.4))]; f = lambda r: sum(np.log(v.e.values ** 2 + v.ins.map(r[2]).values.astype(float) ** 2)) + (r[4] ** 2 / (v.e.values ** 2 + v.ins.map(r[2]).values.astype(float) ** 2)).sum(); qr, C, jit, cv, rr = min(L, key=f); sd = np.sqrt(np.diag(C))
        J = Joint(st, pd.DataFrame(dict(t=[-1., 0., 1.], rv=0., e=1., ins='x')), M, jv=1e7); n0 = J.null(); c, q = scan(J, qr, M, 30, 19)
        X, y, e_, m = st.aug(); b = st.b; ac = np.column_stack([.5 * b.t ** 2 * np.sin(b.th), .5 * b.t ** 2 * np.cos(b.th)]); g2 = n0 - solve(np.column_stack([X, np.vstack([ac, np.zeros((m, 2))])]), y, e_)[3]
        return dict(sid=s, M=M, P=np.exp(qr[0]), eP=np.exp(qr[0]) * sd[0], e=qr[1] ** 2 + qr[2] ** 2, K=np.exp(qr[4]), eK=np.exp(qr[4]) * sd[4], nrv=len(v), rv0=v.rv.std(), rvres=rr.std(), n=st.n, c0=n0 / st.n, c1=c / st.n, gain=n0 - c, gacc=g2, inc=np.degrees(np.arccos(q[4])), m=np.exp(q[6]), a=1e3 * J.model(q, True)[3], hg=st.hg is not None)
    except Exception as ex: return dict(sid=s, err=repr(ex)[:80])
if __name__ == '__main__':
    r = pd.read_parquet(O + 'rvblind_k.parquet'); r = r[(r.lfr < -4) & (r.Pr > 250) & (r.nrv >= 10) & (r.rvrms < 250) & (r.rms < 3000)]; print(len(r), flush=True)
    with Pool(5) as p: d = pd.DataFrame(p.map(go, [(int(s), float(x)) for s, x in zip(r.sid, r.Pr)], chunksize=1))
    d = d.merge(r[['sid', 'gj', 'G', 'plx', 'Pr', 'lfr', 'nea', 'known']], on='sid'); d.to_parquet(O + 'rv2all.parquet'); print(d.err.dropna().value_counts().head() if 'err' in d else '')
