"""For every star with CARMENES DR1 velocities: RV periodogram power at the astrometric period, RV-predicted K, joint fit from the astrometric peak."""
import sys; sys.path.insert(0, 'programs/planets/src'); from joint import *
tr = pd.read_parquet(O + 'tr25f.parquet'); cat = pd.read_parquet(O + 'cat.parquet'); nm = pd.read_parquet(O + 'names.parquet'); B = pd.read_parquet(O + 'b25k.parquet').set_index('sid')
FL = np.arange(1 / 25., 18., 1 / 40.)
def rvper(v, f, jit):
    e = np.hypot(v.e.values, jit); w = 1 / e ** 2; y = v.rv.values; c0 = (w * (y - (w * y).sum() / w.sum()) ** 2).sum(); o = np.empty(len(f))
    for i, x in enumerate(f):
        a = 2 * np.pi * x * v.t.values; X = np.column_stack([np.ones(len(y)), np.cos(a), np.sin(a)]) / e[:, None]; q = np.linalg.lstsq(X, y / e, rcond=None); o[i] = c0 - ((y / e - X @ q[0]) ** 2).sum()
    return o, c0
def go(s, P0=None, n=16):
    v = clean_rv(rv_carm(nm.carm[s])); 
    if v is None or len(v) < 10: return None
    st = star(s, tr[tr.sid == s], cat.loc[s]); jit = np.sqrt(max(v.rv.var() - (v.e ** 2).mean(), .5)); p, c0 = rvper(v, FL, jit); i = p.argmax(); r = B.loc[s]; P0 = P0 or r.P0
    j = np.abs(FL - 365.25 / P0).argmin(); J = Joint(st, v, r.M, jv=jit); n0 = J.null(); f = J.solve(P0, n); q = f.x; J2 = Joint(st, v, r.M, jv=jit); J2.jv = J.jv; J2.reweigh(); A, V, K, a = J.model(q, True); ra, rr = J.parts(q)
    return dict(sid=s, gj=nm.gj.get(s), S=r.S, lfap=r.lfap, P0=P0, nrv=len(v), span=np.ptp(v.t), rvrms=v.rv.std(), rvP=365.25 / FL[i], rvdchi=p[i], rvdchi_atP=p[max(0, j - 2):j + 3].max(), jdchi=J.null() - 2 * f.cost, P=np.exp(q[0]), e=q[1] ** 2 + q[2] ** 2, inc=np.degrees(np.arccos(q[4])), m=np.exp(q[6]), K=K, a=1e3 * a, rms_ast=1e3 * ra.std(), rms_rv=rr.std(), jv=list(J.jv.values())[0])
if __name__ == '__main__':
    pd.set_option('display.width', 250)
    if len(sys.argv) > 1: L = [go(int(s)) for s in sys.argv[1:]]; print(pd.DataFrame([x for x in L if x]).round(2).to_string())
    else:
        L = [s for s in nm.index[nm.carm.notna()] if s in B.index and (B.rms1[s] < 2 * B.se[s])]
        with Pool(5) as p: R = pd.DataFrame([x for x in p.imap_unordered(go, L) if x]); R.to_parquet(O + 'carmjoint.parquet'); print(len(R))
