"""Control: astrometric acceleration gain (2 parameters) for every RV star -> out/accctl.parquet, with the RV linear slope"""
import sys; sys.path.insert(0, 'programs/planets/src'); from rvfit import *
def go(s):
    try:
        st, v, M = mk(s); X, y, e, m = st.aug(); b = st.b; ac = np.column_stack([.5 * b.t ** 2 * np.sin(b.th), .5 * b.t ** 2 * np.cos(b.th)]); A = np.vstack([ac, np.zeros((m, 2))]); n0 = solve(X, y, e)[3]; p, C, r, c1 = solve(np.column_stack([X, A]), y, e)
        I = pd.get_dummies(v.ins).values.astype(float); w = np.hypot(v.e.values, 3.); Z = np.column_stack([I, v.t.values]); q, Cq, rr, _ = solve(Z, v.rv.values, w); return dict(sid=s, M=M, G=CAT.G[s], C=CAT.C[s], plx=CAT.plx[s], n=st.n, c0=n0 / st.n, gain=n0 - c1, acc=1e3 * np.hypot(*p[-2:]), eacc=1e3 * np.sqrt(np.trace(C[-2:, -2:]) / 2), slope=q[-1], eslope=np.sqrt(Cq[-1, -1]), rvrms=rr.std(), nrv=len(v), span=np.ptp(v.t))
    except Exception as ex: return dict(sid=s, err=repr(ex)[:80])
if __name__ == '__main__':
    r = pd.read_parquet(O + 'rvblind_k.parquet')
    with Pool(5) as p: d = pd.DataFrame(p.map(go, [int(s) for s in r.sid], chunksize=8))
    d.to_parquet(O + 'accctl.parquet'); print(len(d), d.err.dropna().value_counts().head(3) if 'err' in d else '')
