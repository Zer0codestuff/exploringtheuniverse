"""Acceleration components along and across the proper motion for every quiet star: is there an excess along the motion? Values in uas/yr2, after removing the perspective term for stars with a catalogue velocity. -> out/accpm.parquet"""
import sys; sys.path.insert(0, 'programs/planets/src'); from occ import *
def f(a):
    s, r, b = a
    try:
        st = star(s, b.reset_index(drop=True), r); t, th = st.b.t.values, st.b.th.values; nc = st.X.shape[1]; pm = st.fit()[0][3:5]; mu = np.hypot(*pm); u = pm / mu; S, C = .5 * t ** 2 * np.sin(th), .5 * t ** 2 * np.cos(th); k = [i for i in range(nc) if i < 5]; X = np.column_stack([st.X[:, k], S * u[0] + C * u[1], S * u[1] - C * u[0]]); W = X / st.e0[:, None]; V = np.linalg.pinv(W.T @ W); p = V @ (W.T @ (st.y0 / st.e0)); c = (((st.y0 - X @ p) / st.e0) ** 2).sum() / (st.n - 7)
        return s, r.G, r.C, r.plx, r.rv, mu, *(1e3 * p[-2:]), *(1e3 * np.sqrt(np.diag(V)[-2:])), c
    except Exception: return None
if __name__ == '__main__':
    cat = pd.read_parquet(O + 'cat.parquet'); D = pd.concat([pd.read_parquet(O + x) for x in ('trwd.parquet', 'trwdf.parquet', 'tr25f.parquet')]).drop_duplicates(['sid', 'tid']); J = [(s, cat.loc[s], b) for s, b in D.groupby('sid') if len(b) >= 30 and s in cat.index and cat.loc[s].C == cat.loc[s].C]
    with Pool(int(os.environ.get('NP', 2))) as p: R = [x for x in p.imap_unordered(f, J, chunksize=30) if x]
    R = pd.DataFrame(R, columns='sid G C plx rv mu al ac eal eac c'.split()); R.to_parquet(O + 'accpm.parquet')
R = pd.read_parquet(O + 'accpm.parquet'); q = R[(R.c < 2.5) & (np.hypot(R.al / R.eal, R.ac / R.eac) < 12)].copy(); q['wd'] = (q.G + 5 * np.log10(q.plx / 100) > 9.5 + 3.2 * q.C - 1.5) & (q.C < 1.7); q['sg'] = np.sqrt(np.maximum(q.c, 1))
def wm(x, e): w = 1 / e ** 2; return '%.1f +- %.1f' % ((x * w).sum() / w.sum(), w.sum() ** -.5)
for lab, k in (('WD', q.wd), ('WD mu > 0.5', q.wd & (q.mu > 500)), ('red, RV', ~q.wd & q.rv.notna()), ('red, no RV', ~q.wd & q.rv.isna()), ('red mu > 1, RV', ~q.wd & q.rv.notna() & (q.mu > 1000)), ('red mu > 1, no RV', ~q.wd & q.rv.isna() & (q.mu > 1000))):
    z = q[k]; print('%-18s n %4d along %s across %s; robust pulls along %.2f (med %.2f) across %.2f (med %.2f)' % (lab, len(z), wm(z.al, z.eal * z.sg), wm(z.ac, z.eac * z.sg), 1.4826 * (z.al / z.eal / z.sg).abs().median(), (z.al / z.eal / z.sg).median(), 1.4826 * (z.ac / z.eac / z.sg).abs().median(), (z.ac / z.eac / z.sg).median()))
print(q[q.wd].assign(z=q.al / q.eal).sort_values('z', key=abs, ascending=False).head(12).round(2).to_string())
