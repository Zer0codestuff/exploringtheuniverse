"""After the time x colour calibration, which other groupings still carry systematic along-scan offsets? Excess rms of group means."""
import os; os.environ['OMP_NUM_THREADS'] = '3'
import sys; sys.path.insert(0, 'programs/planets/src'); from calib import *
tr = pd.read_parquet(sys.argv[1]); cat = pd.read_parquet(O + 'cat.parquet'); g0, g1 = float(sys.argv[2]), float(sys.argv[3])
S = load_stars(tr, cat, 2.0, 5.0, g0, g1); rng = np.random.default_rng(1); S = [S[i] for i in rng.permutation(len(S))][:2000]; K = knots(dt=.05)
R = []
for a, te in ((S[::2], S[1::2]), (S[1::2], S[::2])):
    c, H, _ = solve_calib(a, K, verbose=False, iters=4)
    for s in te:
        b = s['b'].copy(); e = np.hypot(b.s.values, .03); p = solve(base(b, 1), b.w.values, e)[0]; T = zmat(b, s['C'], K)[0] @ c
        y = b.w.values - T - nlcorr(b, geom(b, s['ra'], s['dec']), *p[2:5], s['rv'], p[0], p[1]); r = solve(base(b, 2), y, e)[2]; sg = 1.4826 * np.median(np.abs(r))
        if sg > .09: continue
        b['r'] = r * np.sqrt(len(b) / (len(b) - 7)); b['sg'] = sg; b['C'] = s['C']; b['G'] = s['G']; b = b[np.abs(r) < 4 * sg]; R.append(b)
R = pd.concat(R); print(g0, g1, len(S), 'transits', len(R), 'rms %.1f formal %.1f' % (1e3 * R.r.std(), 1e3 * np.sqrt((R.s ** 2).mean())))
R['wtc'] = 1.; col = R.ac + 0; day = (R.t * 365.25)
from gdr4 import epochs
psi = ((R.tob * 365.25) * 4 % 1 * 12).astype(int)     # 6 h spin phase proxy
G = {'row,fov': [R.row, R.fov], 'ac col/50,fov': [col // 50, R.fov], 'ac/50,row,fov': [col // 50, R.row, R.fov], 'gate,fov': [R.gate, R.fov], 'acr bin,fov': [np.round(R.acr * 5), R.fov], 'wc,fov':[R.wc, R.fov], 'theta/10deg': [np.round(np.degrees(R.th) / 10)],
     'fw bin': [np.round(R.fw * 10)], 'day': [day.astype(int)], 'day,fov': [day.astype(int), R.fov], '3 day,fov': [(day / 3).astype(int), R.fov], '10 day,fov': [(day / 10).astype(int), R.fov], '10 day,fov,row': [(day / 10).astype(int), R.fov, R.row],
     '30d,fov,row': [(day / 30).astype(int), R.fov, R.row], '30d,fov,acr': [(day / 30).astype(int), R.fov, np.round(R.acr * 3)], '30d,fov,colour': [(day / 30).astype(int), R.fov, np.round(R.C * 4)], '30d,fov,mag': [(day / 30).astype(int), R.fov, np.round(R.G * 2)], '30d,fov,gate':[(day / 30).astype(int), R.fov, R.gate],
     'random': [rng.integers(0, 400, len(R))], 'n ccd': [R.n], 'cf bin': [np.round(R.cf * 2)], 'spin6h,30d,fov': [psi, (day / 30).astype(int), R.fov]}
for k, g in G.items():
    q = R.r.groupby([np.asarray(x) for x in g]); m, n, v = q.mean(), q.size(), R.r.var(); u = n > 4; m, n = m[u], n[u]
    ex = (n * (m ** 2 - v / n)).sum() / n.sum(); se = np.sqrt((n ** 2 * 2 * (v / n) ** 2).sum()) / n.sum(); print(f'{k:18s} groups {len(m):5d} excess rms {np.sign(ex)*np.sqrt(abs(ex))*1e3:6.1f} uas  z {ex/se:6.1f}')
R.to_parquet(O + f'resid_{g0:.0f}.parquet')
