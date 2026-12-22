import sys; sys.path.insert(0, 'programs/planets/src')
from search import *
from multiprocessing import Pool
d = pd.read_parquet(O + 'tr10.parquet'); n = pd.read_parquet(O + 'nsd.parquet'); n = n[n.model_type == 'lin'].set_index('source_id')
cat = pd.DataFrame(dict(C=n.bp_rp.astype(float), G=n.g_mag.astype(float), rv=n.rv_spect.astype(float), ra=n.ra, dec=n.dec, name=n.common_name, mult=n.multiplicity, plx=n.parallax, mass=n.mass.astype(float)))
K = knots(); GR = {s: b for s, b in d.groupby('sid')}
def go(a):
    s, c, H = a; r = cat.loc[s]; b = GR[s]
    red = r.C > 2.0
    try:
        st = Star(b, np.clip(r.C, 2, 4.6), r.rv, r.ra, r.dec, cal=c if red else None, K=K); D, S, c0 = st.pg(); i = S[0].argmax(); P0 = 365.25 / F[i]
        rng = np.random.default_rng(1); f = st.fit(); res = f[2]; base_ = st.y0 - res; sc = res / st.e0
        Y = np.array([base_ + rng.permutation(sc) * st.e0 for _ in range(100)]); Sn = st.pg(Y)[1].max(1)
        q = st.orbit(P0); mm = mass(q['a'], q['plx'], q['P'], r.mass) / ME
        return dict(sid=s, name=r['name'], mult=r['mult'], G=r.G, C=r.C, plx=r.plx, n=st.n, rms=1e3 * np.sqrt((res ** 2).mean()), S=S[0, i], S99=np.percentile(Sn, 99), P0=P0, P=q['P'], e=q['e'], a=1e3 * q['a'], inc=q['inc'], m=mm, rms1=1e3 * np.sqrt((q['r'] ** 2).mean()))
    except Exception as e: return dict(sid=s, name=str(e)[:30])
if __name__ == '__main__':
    p = O + 'cal10.npz'
    if not os.path.exists(p):
        S = load_stars(d, cat, 2.0, 4.6, 6, 14.5); c, H, t = solve_calib(S, K, verbose=False); np.savez(p, c=c)
    c = np.load(p)['c']; ids = [s for s in cat.index if s in GR and len(GR[s]) >= 25]
    with Pool(5) as P: R = pd.DataFrame(P.map(go, [(s, c, None) for s in ids], chunksize=4))
    R['z'] = R.S / R.S99; R = R.sort_values('z', ascending=False); R.to_parquet(O + 'run10.parquet')
    q = R[(R.mult == 1)]; print(len(q)); print(q.head(60).drop(columns='sid').round(2).to_string()); print(q.rms.describe())
