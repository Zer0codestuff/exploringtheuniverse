"""Joint fit of TIC 140659978: eclipse times (three-body) and Gaia raw epochs share m3, P3, e3, w3, tau3, i3. usage: nbjoint.py nstart"""
import os, sys, json; os.environ['SMP'] = 'eb'; sys.path.insert(0, 'programs/planets/src'); import nbfit as N; from nbfit import *; from ebblind import *
g = cat(); B = pd.read_parquet(TR).drop_duplicates(['sid', 'tid']); B = B[B.sid == S]; R_ = g.loc[S]; ST = estar(S, B, R_, floor=FL, clip=7.); Xa, ya, ea, ma = ST.aug(); Wa = 1 / ea; Qa, _ = np.linalg.qr(Xa * Wa[:, None]); Ya = ya * Wa; Ya = Ya - Qa @ (Qa.T @ Ya); NA = ST.n; T175 = 936.875
MT = M1 + M2
def ast(q, i3, Om):
    """photocentre = barycentre of the binary: opposite side of the companion's orbit"""
    m3, P, ec, es, tp3 = q[:5]; e, w = np.hypot(ec, es), np.arctan2(es, ec) + np.pi; a = (P / 365.25) ** (2 / 3) * (MT + m3) ** (1 / 3) * m3 / (MT + m3) * R_.plx; i, O_ = np.radians(i3), Om
    A = a * (np.cos(w) * np.cos(O_) - np.sin(w) * np.sin(O_) * np.cos(i)); B_ = a * (np.cos(w) * np.sin(O_) + np.sin(w) * np.cos(O_) * np.cos(i)); F_ = a * (-np.sin(w) * np.cos(O_) - np.cos(w) * np.sin(O_) * np.cos(i)); G_ = a * (-np.sin(w) * np.sin(O_) + np.cos(w) * np.cos(O_) * np.cos(i))
    k = kcols(ST.b, P, e, ((tp3 - T175) / P) % 1) @ np.array([A, B_, F_, G_]); k = np.r_[k, np.zeros(ma)] * Wa; k = k - Qa @ (Qa.T @ k); return (Ya - k)
def rj(q, wt=1., wa=1.): return np.r_[wt * res(q[:9], q[9], q[10] * 100), wa * ast(q, q[9], q[11])]
XS = [.01, 20, .1, .1, 40, .001, .02, 1, 1, 10, .3, .5]
def fit(q, **k):
    try: f = least_squares(rj, q, x_scale=XS, max_nfev=120, kwargs=k); return f.cost * 2, f.x.tolist()
    except Exception as ex: return None
def start(k):
    r = np.random.default_rng(k); T = json.load(open('programs/planets/out/nbfit.json')); q = list(T[k % 25][1]) + [r.uniform(70, 110), r.uniform(-.2, .2), r.uniform(0, 2 * np.pi)]; return fit(q)
if __name__ == '__main__':
    ca = (Ya ** 2).sum(); print('astrometry: n', NA, 'chi2 without orbit %.1f, timing constant periods %.1f' % (ca, two()), flush=True)
    with Pool(2) as p: L = sorted([x for x in p.map(start, range(int(sys.argv[1]))) if x])
    json.dump(L, open('programs/planets/out/nbjoint.json', 'w'))
    for c, q in L[:10]: r = rj(np.array(q)); n = len(tp) + len(ts); print('%.1f = timing %.1f + astrometry %.1f' % (c, (r[:n] ** 2).sum(), (r[n:] ** 2).sum()), 'm3 %.1f P %.1f e %.3f w %.1f tp %.1f i3 %.1f dO %.1f Om %.1f' % (q[0] * 1047.6, q[1], np.hypot(q[2], q[3]), np.degrees(np.arctan2(q[3], q[2])) % 360, q[4], q[9], q[10] * 100, np.degrees(q[11]) % 360))
