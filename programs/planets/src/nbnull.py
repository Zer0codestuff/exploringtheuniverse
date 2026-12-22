"""Is the agreement of the two data sets chance? The astrometric orbit is given a random offset in periastron time and orientation against the timing orbit, and the joint fit is repeated.
usage: nbnull.py n nproc -> out/nbnull.csv (joint chi2 minimum per random offset; k = 0 is the real, unshifted case)"""
import sys; NN, NPR = int(sys.argv[1]), int(sys.argv[2]); sys.argv = sys.argv[:1]; sys.path.insert(0, 'programs/planets/src'); import nbjoint as J; from nbjoint import *
S0 = json.load(open('programs/planets/out/nbjoint.json')); ST0 = json.load(open('programs/planets/out/nbfit.json')); OFF = [0., 0.]
def rn(q): p = np.array(q); s = p.copy(); w = np.arctan2(p[3], p[2]) + OFF[1]; e = np.hypot(p[2], p[3]); s[2], s[3] = e * np.cos(w), e * np.sin(w); s[4] = p[4] + OFF[0] * p[1]; return np.r_[res(p[:9], p[9], p[10] * 100), ast(s, p[9], p[11])]
def go(a):
    k, j = a; r = np.random.default_rng(1000 + k); OFF[:] = [r.uniform(.1, .9), r.uniform(0, 2 * np.pi)] if k else [0., 0.]; q = np.array(S0[j][1]) if j < 6 else np.r_[ST0[j - 6][1], 90, 0, np.random.default_rng(j + 50 * k).uniform(0, 6.28)]
    if j < 6: q[11] = np.random.default_rng(j + 50 * k).uniform(0, 6.28) if k else q[11]
    try: f = least_squares(rn, q, x_scale=XS, max_nfev=80); n = len(tp) + len(ts); return k, OFF[0], OFF[1], f.cost * 2, (f.fun[:n] ** 2).sum(), (f.fun[n:] ** 2).sum(), f.x[0] * 1047.6, f.x[1], np.hypot(f.x[2], f.x[3])
    except Exception: return k, OFF[0], OFF[1], np.nan, np.nan, np.nan, np.nan, np.nan, np.nan
if __name__ == '__main__':
    with Pool(NPR) as p: R = pd.DataFrame(p.map(go, [(k, j) for k in range(NN + 1) for j in range(12)], chunksize=1), columns='k dphase dw chi2 timing astro m P e'.split())
    b = R.loc[R.groupby('k').chi2.idxmin()]; b.to_csv('programs/planets/out/nbnull.csv', index=False); print(b.round(2).to_string()); print('real', b.chi2.iloc[0], 'shifted: min %.1f median %.1f, n below real %d of %d' % (b.chi2[1:].min(), b.chi2[1:].median(), (b.chi2[1:] <= b.chi2.iloc[0]).sum(), len(b) - 1))
