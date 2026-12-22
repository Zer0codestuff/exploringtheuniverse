"""Try to kill one candidate. usage: vet.py transits.parquet source_id [...]
Tests: permutation FAP, stability against calibration choice, telescope split, time halves, scan-angle terms, near-one-year crosstalk, alias window, chi/ipd."""
import sys; sys.path.insert(0, 'programs/planets/src')
from blind import *
def variant(sid, b, r, **kw):
    try:
        st = star(sid, b.reset_index(drop=True), r, **kw); D, S, c0 = st.pg(); return st, S[0]
    except Exception as e: return None, None
def fixedP(st, P):
    """circular amplitude, its error and phase vector at fixed period"""
    t = st.b.t.values * 365.25; sn, cs = np.sin(st.b.th.values), np.cos(st.b.th.values); c, s = np.cos(2 * np.pi * t / P), np.sin(2 * np.pi * t / P)
    X = np.column_stack([cs * c, sn * c, cs * s, sn * s]); p, C, r, chi = st.fit(X); nu = st.n - st.np - 4; C = C[-4:, -4:] * max(1, chi / nu); return p[-4:], C
def vet(sid, tr, cat, nperm=1000, quiet=False):
    r = cat.loc[sid]; b = tr[tr.sid == sid].sort_values('t').reset_index(drop=True); st, S = variant(sid, b, r); i = S.argmax(); P = 365.25 / F[i]; q = st.orbit(P)
    p, C, res, chi = st.fit(); rng = np.random.default_rng(3); sc = res / st.e0; bs = st.y0 - res; Sn = np.concatenate([st.pg(np.array([bs + rng.permutation(sc) * st.e0 for _ in range(100)]))[1].max(1) for _ in range(nperm // 100)])
    be = Sn.std() * np.sqrt(6) / np.pi; mu = Sn.mean() - .5772 * be; print(f"== {sid} {r['name']} G {r.G:.2f} C {r.C:.2f} plx {r.plx:.2f} M {r.mass:.3f} ruwe {r.ruwe:.2f} mpk {r.mpk} N {st.n}/{len(b)}")
    print(f'S {S[i]:.1f} P {P:.1f} log10FAP {-np.log10(np.e)*(S[i]-mu)/be:.1f} (max of {nperm} perms {Sn.max():.1f}); kepler P {q["P"]:.1f} e {q["e"]:.2f} a {1e3*q["a"]:.0f} inc {q["inc"]:.0f} m {mass(q["a"],q["plx"],q["P"],r.mass)/ME:.0f} ME rms {1e3*np.std(res):.0f}->{1e3*np.std(q["r"]):.0f} formal {1e3*np.median(st.b.s):.0f}')
    pk = []; 
    for j in np.argsort(-S):
        if all(abs(F[j] - F[k]) > .15 for k in pk): pk.append(j)
        if len(pk) == 5: break
    print('peaks', [(round(365.25 / F[j], 1), round(S[j], 1)) for j in pk])
    A0, C0 = fixedP(st, P); print('TI circ [uas]', np.round(1e3 * A0), '+-', np.round(1e3 * np.sqrt(np.diag(C0))))
    med = np.median(b.t)
    cases = dict(nocal=dict(sub=slice(None), k='nocal'), fov0=dict(m=b.fov == 0), fov1=dict(m=b.fov == 1), half1=dict(m=b.t < med), half2=dict(m=b.t >= med), noearly=dict(m=b.t > -2.59), goodchi=dict(m=b.chi < 1.8), alphafree=dict(k='af'), order2=dict(k='o2'), clip3=dict(k='c3'))
    for n, c in cases.items():
        bb = b[c['m']] if 'm' in c else b
        if len(bb) < 16: print(f'{n:9s} too few'); continue
        k = c.get('k')
        if k == 'nocal':
            st2 = Star(bb, 3., r.rv, r.ra, r.dec, floor=.05); S2 = st2.pg()[1][0]
        else: st2, S2 = variant(sid, bb, r, **({'sig_alpha': 3.} if k == 'af' else {'order': 2} if k == 'o2' else {'clip': 3.5} if k == 'c3' else {}))
        if S2 is None: print(n, 'fail'); continue
        A, C = fixedP(st2, P); d = A - A0; z = A @ np.linalg.solve(C, A); j = S2.argmax()
        print(f'{n:9s} N {st2.n:4d} S(P) {S2[i]:6.1f} best {365.25/F[j]:7.1f} S {S2[j]:6.1f}  TI {np.round(1e3*A)} chi2(0) {z:.0f}/4  chi2(vs all) {d @ np.linalg.solve(C, d):.1f}')
    th, t = st.b.th.values, st.b.t.values; ex = np.column_stack([g(k * th) for k in (2, 3, 4) for g in (np.cos, np.sin)]); x2 = Star.__new__(Star); x2.__dict__.update(st.__dict__); x2.X = np.column_stack([st.X, ex]); x2.prior = np.r_[st.prior, np.zeros(6)]; x2.np = st.np + 6
    p2 = x2.fit(); S2 = x2.pg()[1][0]; print('scan-angle harmonics chi2 drop', round(chi - p2[3], 1), 'for 6; S after', round(S2[i], 1), 'best', round(365.25 / F[S2.argmax()], 1), round(S2.max(), 1)); return st, q
if __name__ == '__main__':
    tr = pd.read_parquet(sys.argv[1]); cat = pd.read_parquet(O + 'cat.parquet')
    for s in sys.argv[2:]: vet(int(s), tr, cat)
