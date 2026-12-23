"""Goal B1 (b): is the boundary a mass or a mass ratio? One step in [M/H] at companion mass m0 (M1 / 0.77)^k; mean metallicity free per host mass bin, step height common, Student errors."""
import sys; sys.path.insert(0, 'programs/planets/src'); from bdstep import *
s = u[(u.strict_sample == True) & ~u.bad & u.mh.notna() & u.M1.between(.45, 1.3) & u.m2_dark.between(4, 120)].copy(); K = np.arange(-1, 3.01, .1); M0 = np.geomspace(10, 45, 50)
def fit(v, full=False):
    x, y, l1 = np.log(v.m2_dark.values), v.mh.values.copy(), np.log(v.M1.values / .77); b = np.digitize(v.M1.values, [.55, .62, .67, .72, .77, .82, .9, 1.]); B = np.eye(9)[b]; Z = np.zeros((len(M0), len(K)))
    n = B.sum(0); n[n == 0] = 1; dm = lambda q: q - B @ ((B.T @ q) / n); yd = dm(y); 
    for j, k in enumerate(K):
        T = (x[:, None] < np.log(M0)[None] + k * l1[:, None]).astype(float); T = T - B @ ((B.T @ T) / n[:, None]); d = (T * yd[:, None]).sum(0) / np.maximum((T ** 2).sum(0), 1e-9); r = yd[:, None] - T * d; s2 = .2; Z[:, j] = -2.5 * np.log1p(r ** 2 / 4 / s2 ** 2).sum(0)   # Student, 4 degrees of freedom
    i = np.unravel_index(Z.argmax(), Z.shape); return (M0[i[0]], K[i[1]], Z) 
def run(lab, v, nb=300):
    m0, k, Z = fit(v); P = Z.max(0) - Z.max(); r = np.random.default_rng(1); bs = np.array([fit(v.iloc[r.integers(0, len(v), len(v))])[:2] for _ in range(nb)]); print('%-40s n %d: m0 %.1f M_J at 0.77 Msun, exponent %.1f; ln L at 0: %.1f, at 1: %.1f; bootstrap exponent %.2f (%.2f to %.2f, 95%% %.2f to %.2f), m0 %.1f to %.1f' % (lab, len(v), m0, k, P[np.abs(K).argmin()], P[np.abs(K - 1).argmin()], np.median(bs[:, 1]), *np.percentile(bs[:, 1], [16, 84, 2.5, 97.5]), *np.percentile(bs[:, 0], [16, 84])), flush=True)
if __name__ == '__main__':
    run('all strict, clean', s); run('gold only', s[s.gold_sample == True]); run('not gold', s[s.gold_sample != True]); run('significance > 10', s[s.sig > 10]); run('M1 above 0.62', s[s.M1 > .62]); run('mass function M1 from nss_masses', s.assign(M1=s.m1.fillna(s.M1)))
    print(s.groupby([s.gold_sample == True, pd.cut(s.M1, [.45, .55, .62, .67, .72, .77, .82, .9, 1, 1.3])]).size().unstack().to_string())
