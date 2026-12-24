"""Reply to the audit of which-gaia-small-orbits-are-real: is the noise scale already in lambda_error, and what do shares do when wrong orbits may move a little?"""
import sys, glob; sys.path.insert(0, 'programs/planets/src'); from orbmix import *; from orbtest import one as raw
t = w[~w.old & w.m2.between(13, 80)]; tab = pd.read_csv('nodes/which-gaia-small-orbits-are-real/data/orbits.csv.gz', index_col=0)
# 1. recompute 300 stars from the epochs: formal error of lambda against the table
c = t[(t.cls == 'Orbital') & t.period.between(1500, 2000) & (t.sig < 40) & (t.es > 1) & (t.f < 9) & (t.f > 1.3)].sample(300, random_state=1); R = []
d = pd.concat([x[x.source_id.isin(c.index)] for x in map(pd.read_parquet, glob.glob(D + 'epochrv/*.parquet'))]); d = d[d.rv_validity_flag.astype(bool) & ~d.rv_assumed_sb2.fillna(False).astype(bool) & np.isfinite(d.radial_velocity + d.radial_velocity_error)]; d['t'] = d.obs_time_rv + d.obs_time_bary_corr.fillna(0) / 86400e9 - 2739.375
for s, x in d.groupby('source_id'):
    y = raw(x.radial_velocity.values.astype(float), x.radial_velocity_error.values.astype(float), x.t.values, c.loc[s], np.random.default_rng(1))
    if y: R.append((1 / np.sqrt(y[1][0] * y[3]), y[3], tab.lambda_error[s], tab.error_scale[s]))
R = np.array(R); print('stars recomputed', len(R), '| table error / formal error: median %.3f; sqrt(error_scale): median %.3f; ratio of the two: median %.3f, 5 to 95%% %.3f to %.3f' % (np.median(R[:, 2] / R[:, 0]), np.median(np.sqrt(R[:, 1])), *np.quantile(R[:, 2] / R[:, 0] / np.sqrt(R[:, 1]), [.5, .05, .95])))
# 2. shares: right orbits as the injections of the class, wrong ones half normal with spread s (0 = published)
z = abs(np.random.default_rng(1).normal(0, 1, 400)); S = [0, .05, .1, .15, .2, .25, .3, .4, .5]
def lik(l, v, k=1.):
    a = np.zeros(len(v)); A, B = v.A.values / k, v.B.values / k
    for i in range(0, len(v), 2000): x = l[None] * B[i:i + 2000, None]; a[i:i + 2000] = np.exp(np.logaddexp(x, -x) - np.log(2) - .5 * l[None] ** 2 * A[i:i + 2000, None]).mean(1)
    return a
def shares(lab, u, J, pr, right, smin=.5, smax=10, k=1.):
    u = use(u); u = u[u.es.between(smin, smax)]; J = J[J.Pf.between(*pr) & J.mf.between(5, 150)]; W = J[abs(np.log(J.Pf / J.P)) >= .2]; J = J[abs(np.log(J.Pf / J.P)) < .2] if right else J; T = []; j = np.digitize(u.sig, SBN) - 1; jj = np.digitize(J.sg, SBN) - 1; a = np.zeros(len(u))
    for q in range(5):
        l = J.al.values[jj == q]; l = l if len(l) >= 5 else J.al.values
        if (j == q).any(): a[j == q] = lik(l, u[j == q], k)
    for s in S: b = lik(z * s, u, k); T.append(np.log(F[:, None] * a[None] + (1 - F[:, None]) * b[None]).sum(1))
    T = np.array(T); pq = lambda x: (lambda c: ' '.join('%.2f' % F[min(np.searchsorted(c, y), 500)] for y in (.5, .025, .975)))(np.cumsum(np.exp(x - x.max())) / np.exp(x - x.max()).sum()); mx = T.max(); m = np.log(np.exp(T - mx).sum(0) + 1e-300)
    print('%-58s n %4d' % (lab, len(u)), '| spread 0:', pq(T[0]), '| 0.2:', pq(T[4]), '| spread free:', pq(m), '| best spread %.2f, ln L better by %.1f' % (S[T.max(1).argmax()], mx - T[0].max()), flush=True)
    if right and len(W) > 5: b = lik(W.al.values, u, k); x = np.log(F[:, None] * a[None] + (1 - F[:, None]) * b[None]).sum(1); print('    wrong orbits = injected pieces of longer orbits (median %.2f):' % W.al.median(), pq(x), 'ln L better by %.1f' % (x.max() - T[0].max()))
    return m
O_ = t[t.cls == 'Orbital']; lg = O_[O_.period.between(1500, 2000) & (O_.sig < 40)]
shares('Orbital 1500 to 2000 d, sig < 40', lg, I, (1500, 2000), True)
for lo, hi in ((.5, 2), (2, 4), (4, 10)): shares(f'   the same, expected S/N {lo} to {hi}', lg, I, (1500, 2000), True, lo, hi)
P_ = t[t.cls == 'Poorly']; shares('Poorly constrained 1500 to 2000 d, sig < 40', P_[P_.period.between(1500, 2000) & (P_.sig < 40)], I, (1500, 2000), True)
shares('Orbital 400 to 1500 d, sig < 10', O_[O_.period.between(400, 1500) & (O_.sig < 10)], I, (400, 1500), False); shares('Orbital < 100 d, sig < 10', O_[(O_.period < 100) & (O_.sig < 10)], I, (50, 300), False)
L_ = t[t.cls == 'OA loose']; shares('OA loose < 100 d, sig < 10', L_[(L_.period < 100) & (L_.sig < 10)], I, (50, 300), False)
g = w[w.gold & w.m2.between(13, 80)]; y = g.period.between(330, 400) & (g.sig < 10); shares('gold one year, sig < 10', g[y], Yj, (330, 400), False); shares('gold all other', g[~y], I, (250, 3500), True)
for i in ((0, 5), (5, 10)): v = t[(t.cls == 'OA strict') & (t.period < 500) & t.sig.between(*i)]; print('OA strict < 500 d, sig', i, 'stack', stack(use(v))[0][[0, 3, 4]])
# 3. is the noise model right? stars shifted in phase must give no signal: distribution of B^2/A for shifted phases, and mock classes with a known share
u = use(lg); x = N[np.sort(u.j.values)][:, :60].astype(float); q = x[..., 1] ** 2 / x[..., 0]; print('phase shifted orbits, B^2/A: median %.2f (0.45 for pure noise), share above 4: %.3f (0.046)' % (np.median(q), (q > 4).mean()))
rng = np.random.default_rng(5); J = I[I.Pf.between(1500, 2000) & I.mf.between(5, 150) & (abs(np.log(I.Pf / I.P)) < .2)]
for tr in (.15, .3): 
    m = u.copy(); ok = rng.random(len(m)) < tr; l = np.where(ok, rng.choice(J.al.values, len(m)), abs(rng.normal(0, .2, len(m)))); m['B'] = m.A * l + np.sqrt(m.A) * rng.normal(size=len(m)); shares('MOCK true share %.2f, wrong ones with spread 0.2' % tr, m, I, (1500, 2000), True)
# 4. what the published table says for the class
p = tab[tab.mass_if_dark_mjup.between(13, 80) & tab.period_d.between(1500, 2000) & (tab.significance < 40)]; print('table: mean probability', p.groupby('solution_type').p_moves_as_predicted.agg(['size', 'mean']).round(3).to_dict()); q = tab[tab.mass_if_dark_mjup.between(13, 80)]
for a, b, n in ((q.period_d < 100, q.significance < 10, 'Orbital < 100 d, sig < 10'),): k = q[a & b & (q.solution_type == 'Orbital')]; print(n, len(k), k.p_moves_as_predicted.mean().round(3))
