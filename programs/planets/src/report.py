"""Joint MCMC and activity checks: report.py sid carmfile P0 [slope] -> out/post_<sid>.npz"""
import sys; sys.path.insert(0, 'programs/planets/src'); from joint import *
from scipy.stats import spearmanr
def nightly(f, cols):
    d = pd.read_csv('data/planets/rv/carm/' + f, usecols=['BJD', 'AVC', 'E_AVC'] + cols, on_bad_lines='skip'); d = d[np.isfinite(d.AVC) & (d.E_AVC < 15)]; m = d.AVC.median(); s = 1.4826 * (d.AVC - m).abs().median(); d = d[(d.AVC - m).abs() < 6 * max(s, 1)]
    d['t'] = (d.BJD - 2457936.875) / 365.25; return d.groupby(np.round(d.t * 365.25)).mean()
def run(s, f, P0, slope=False, nstep=4000):
    tr = pd.read_parquet(O + 'tr25f.parquet'); cat = pd.read_parquet(O + 'cat.parquet'); M = cat.loc[s].mass; st = star(s, tr[tr.sid == s], cat.loc[s]); v = clean_rv(rv_carm(f)); J = Joint(st, v, M, jv=np.sqrt(max(v.rv.var() - (v.e ** 2).mean(), .5)), slope=slope)
    r = J.solve(P0, 24); ra, rr = J.parts(r.x); nu = st.n - st.np - 7; sc = max(1., np.sqrt((((ra / J.eA[:len(ra)]) ** 2).sum()) / nu)); print('jitter', J.jv, 'astrometric error scale %.2f' % sc, 'chi2 gain %.1f' % (J.null() - 2 * r.cost)); J.eA = J.eA * sc; J.reweigh()
    c, S = J.mcmc(r.x, nstep, 32); print('acceptance %.2f, autocorr %s' % (S.acceptance_fraction.mean(), S.get_autocorr_time(quiet=True).round(0)))
    c = c[np.random.default_rng(0).permutation(len(c))[:4000]]; X = [J.model(q, True) for q in c]; K = np.array([x[2] for x in X]); a = 1e3 * np.array([x[3] for x in X])
    out = summary(c, st.plx if hasattr(st, 'plx') else 0, M); out['K'] = np.percentile(K, [16, 50, 84]); out['a_uas'] = np.percentile(a, [16, 50, 84]); P = np.exp(c[:, 0]); out['a_AU'] = np.percentile((M * (P / 365.25) ** 2) ** (1 / 3), [16, 50, 84])
    for k, x in out.items(): print('  %-6s %.3f  +%.3f -%.3f' % (k, x[1], x[2] - x[1], x[1] - x[0]))
    print('  m 2.5-97.5%%: %.0f %.0f ; P: %.0f %.0f ; K>0 min %.2f; rms astro %.1f uas rv %.2f' % (*np.percentile(np.exp(c[:, 6]), [2.5, 97.5]), *np.percentile(P, [2.5, 97.5]), np.percentile(K, .1), 1e3 * ra.std(), rr.std())); np.savez(O + f'post_{s}.npz', c=c, K=K, a=a)
    d = nightly(f, ['CRX', 'DLW', 'HALPHA']); mod = np.interp(d.t, v.t, J.model(r.x, True)[1])
    for k in ['CRX', 'DLW', 'HALPHA']:
        q = np.isfinite(d[k]); print('  activity %-7s vs RV rho %.2f p %.2f | vs planet curve rho %.2f p %.2f' % (k, *spearmanr(d[k][q], d.AVC[q]), *spearmanr(d[k][q], mod[q])))
    return J, r, c
if __name__ == '__main__': run(int(sys.argv[1]), sys.argv[2], float(sys.argv[3]), len(sys.argv) > 4)
