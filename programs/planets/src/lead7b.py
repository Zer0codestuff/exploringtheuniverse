import sys; sys.argv = ['x']; sys.path.insert(0, 'programs/planets/src'); from final import *
s = 1952802469918554368; tr = pd.read_parquet(O + 'tr10.parquet', filters=[('sid', '==', s)]); tr = tr if len(tr) else pd.read_parquet(O + 'tr25f.parquet', filters=[('sid', '==', s)]); r = CAT.loc[s]
def acc(st, k=None):
    X, y, e, m = st.aug(); t, th = st.b.t.values, st.b.th.values; Z = np.vstack([np.column_stack([.5 * t ** 2 * np.sin(th), .5 * t ** 2 * np.cos(th)]), np.zeros((m, 2))]); A = np.column_stack([X, Z])
    if k is not None: q = np.r_[k(st.b).values, np.ones(m, bool)]; A, X, y, e = A[q], X[q], y[q], e[q]
    N = np.linalg.pinv((A / e[:, None]).T @ (A / e[:, None])); p = N @ (A.T @ (y / e ** 2)); c1 = (((y - A @ p) / e) ** 2).sum(); c0 = solve(X, y, e)[3]; return p[-2:] * 1e3, np.sqrt(np.diag(N))[-2:] * 1e3, c0 - c1, c0, len(y) - m
class R0: pass
for lab, cal in (('calibrated', True), ('no colour calibration', False)):
    k = folds.klass(r.G); c = CAL.get(f'c{k}_{folds.fold(s)}') if cal else None; st = Star(tr, r.C, r.rv, r.ra, r.dec, cal=c, K=K)
    for n, f in (('all', None), ('fov A', lambda b: b.fov == b.fov.min()), ('fov B', lambda b: b.fov == b.fov.max())):
        a, e, g, c0, m = acc(st, f); print('%-22s %-6s accel RA %.1f +- %.1f  Dec %.1f +- %.1f uas/yr2  dchi2 %.1f (2 dof)  chi2_0 %.1f N %d' % (lab, n, a[0], e[0], a[1], e[1], g, c0, m))
v = pd.read_parquet(O + 'rvset.parquet'); v = v[v.sid == s]; p = np.polyfit(v.t, v.rv, 1, w=1 / np.hypot(v.e, 2)); print('CARMENES', len(v), 'nights, span %.1f yr, rms %.2f m/s, slope %.2f m/s/yr, median err %.2f' % (np.ptp(v.t), v.rv.std(), p[0], v.e.median()))
