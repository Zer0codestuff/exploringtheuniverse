"""Astrometry-only Kepler posterior, without and with the Hipparcos-Gaia constraint: astro1.py sid P0 nstep [hg|nohg]"""
import sys; sys.path.insert(0, 'programs/planets/src'); from jointall import *
def run(s, P0s, nstep, use):
    tr = pd.read_parquet(O + 'tr25f.parquet', filters=[('sid', '==', s)]); c = pd.read_parquet(O + 'cat.parquet').loc[s]; h = hgof(s) if use else None; st = star(s, tr, c, hg=h); p, C, r, chi = st.fit()
    print(s, 'hg' if h else 'nohg', 'linear fit pm %.3f %.3f' % (p[3], p[4]), 'HG', np.round(h, 3) if h else None, 'chi2 linear %.1f n %d' % (chi, st.n)); v0 = pd.DataFrame(dict(t=[-1., 0., 1.], rv=0., e=1., ins='x')); J = Joint(st, v0, c.mass, jv=1e7); R = [J.fit(P0, 16) for P0 in P0s]; r = min(R, key=lambda x: x.cost); sc = max(1., np.sqrt(2 * r.cost / (st.n - st.np - 7)))
    print('  best P %s chi2 %s scale %.2f' % ([round(float(np.exp(x.x[0]))) for x in R], [round(2 * x.cost, 1) for x in R], sc)); 
    if h: q = r.x; k = J.nA - J.m; full = np.r_[J.model(q)]; print('  HG pull sigma', ((J.y - full - J.X @ np.linalg.lstsq(J.X / J.e[:, None], (J.y - full) / J.e, rcond=None)[0]) / J.e)[J.nA - 2:J.nA].round(2))
    J.eA = J.eA * sc; J.reweigh(); ch, S = J.mcmc(r.x, nstep, 32); o = summary(ch, 0, c.mass); print('  ' + '; '.join('%s %.3g +%.2g -%.2g' % (k_, x[1], x[2] - x[1], x[1] - x[0]) for k_, x in o.items()), 'tau %.0f' % S.get_autocorr_time(quiet=True).max()); return J, r, ch
if __name__ == '__main__': run(int(sys.argv[1]), [float(x) for x in sys.argv[2].split(',')], int(sys.argv[3]), sys.argv[4] == 'hg')
