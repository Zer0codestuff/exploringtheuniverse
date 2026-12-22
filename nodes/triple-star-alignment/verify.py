"""Re-derives the headline numbers on the alignment of triple stars from data/ (our refits of raw Gaia DR4 epochs).
python verify.py          about 5 minutes        python verify.py --raw    also compares a random sample with the Gaia archive
needs numpy, scipy, pandas (requests for --raw)"""
import os, sys, numpy as np, pandas as pd; from scipy.optimize import minimize
H = os.path.dirname(os.path.abspath(__file__)) + '/data/'; rng = np.random.default_rng(3); BAD = []
X = np.linspace(0, 1, 21); XM = (X[1:] + X[:-1]) / 2; TB = np.radians([0, 10, 20, 40, 60, 80, 90]); iso = np.cos(TB[:-1]) - np.cos(TB[1:]); al = np.r_[iso[:2], 0, 0, 0, 0] / iso[:2].sum(); BB = ((10, 100), (100, 200), (200, 400), (400, 800), (800, 1600), (1600, 3200), (3200, 10000))
def check(name, v, lo, hi): ok = lo <= v <= hi; BAD.extend([] if ok else [name]); print(('ok   ' if ok else 'FAIL ') + '%-74s %.4g  [%g, %g]' % (name, v, lo, hi), flush=True)
# ---- inner inclination of an eclipsing binary from its depth, period and mass: uniform discs, main-sequence radii (contact pairs at the Roche lobe), third light up to L3 of the total
def roche(q): return .49 * q ** (2 / 3) / (.6 * q ** (2 / 3) + np.log(1 + q ** (1 / 3)))
def overlap(d, a, b): lo, hi = np.minimum(a, b), np.maximum(a, b); x = np.clip((d * d + a * a - b * b) / (2 * d * a + 1e-12), -1, 1); y = np.clip((d * d + b * b - a * a) / (2 * d * b + 1e-12), -1, 1); z = a * a * np.arccos(x) + b * b * np.arccos(y) - .5 * np.sqrt(np.clip((-d + a + b) * (d + a - b) * (d - a + b) * (d + a + b), 0, None)); return np.where(d >= a + b, 0, np.where(d <= hi - lo, np.pi * lo ** 2, z))
def inner(P, M, dep, n=300, L3=.5, rs=1.):
    out, tot, tol = [], 0, .12
    for _ in range(12):
        N = 60000; q = rng.uniform(.2, 1, N); m1 = M / (1 + q); m2 = M - m1; a = 4.21 * P ** (2 / 3) * M ** (1 / 3); r = lambda m: np.where(m < 1.2, m ** .9, 1.2 ** .9 * (m / 1.2) ** .6) * rs * np.exp(rng.normal(0, .12, N)) * (1 + rng.uniform(0, .6, N) * (m > .9)) / a
        l1, l2 = roche(1 / q), roche(q); r1, r2 = r(m1), r(m2); con = (r1 >= l1) | (r2 >= l2); g = rng.uniform(1, 1.1, N); r1, r2 = np.where(con, l1 * g, r1), np.where(con, l2 * g, r2); s2 = np.where(con, rng.uniform(.75, 1.05, N), q ** 2.5); c = rng.uniform(0, 1, N)
        L = np.pi * (r1 ** 2 + s2 * r2 ** 2) / (1 - rng.uniform(0, L3, N)); D = -2.5 * np.log10(1 - np.clip(overlap(c, r1, r2) * np.maximum(1, s2) / L, 0, .999)); k = abs(np.log(np.maximum(D, 1e-6) / dep)) < tol; out.append(c[k]); tot += k.sum()
        if tot >= n: break
        tol = min(tol * 1.3, .5)
    o = np.concatenate(out); return rng.choice(o, n) if len(o) >= 20 else np.full(n, np.nan)
# ---- likelihood of the observed outer inclination for each tilt class, with unknown node, inclination error and Gaia's inclination preference taken from the controls
def bias(c): h = np.histogram(abs(c), X)[0] + 1.; w = h / h.mean(); return np.convolve(np.r_[w[0], w, w[-1]], [.25, .5, .25], 'valid')
def templates(ci, eci, IN, w):
    e = np.clip(eci, .0035, .2) / np.sqrt(np.clip(1 - ci ** 2, .03, 1)); k = np.clip(np.digitize(abs(ci), X) - 1, 0, 19); L = np.zeros((len(ci), 6)); E = np.zeros(6)
    for j in range(6):
        cm = rng.uniform(np.cos(TB[j + 1]), np.cos(TB[j]), IN.shape); co = IN * cm + np.sqrt(1 - IN ** 2) * np.sqrt(1 - cm ** 2) * np.cos(rng.uniform(0, 2 * np.pi, IN.shape)); wt = np.interp(abs(co), XM, w); ob = abs(np.cos(np.arccos(np.clip(co, -1, 1)) + rng.normal(size=IN.shape) * e[:, None])); b = np.clip(np.digitize(ob, X) - 1, 0, 19); L[:, j] = ((b == k[:, None]) * wt).sum(1) / wt.sum(1); E[j] = wt.mean()
    return np.maximum(L, 1e-4), E
def em(L, E, it=300):
    p = np.ones(6) / 6
    for _ in range(it): r = L * p; r /= r.sum(1, keepdims=True); p = r.mean(0)
    p = p / E; return p / p.sum()
def mix(L, E, p): return L @ (p * E / (p * E).sum())
def lnl(L, E, p): return np.log(mix(L, E, p)).sum()
def share(La, Li): s = np.linspace(0, 1, 401)[:, None]; l = np.log(s * La + (1 - s) * Li).sum(1); p = np.exp(l - l.max()); return np.interp([.025, .16, .5, .84, .975], np.cumsum(p) / p.sum(), s[:, 0])
def nll(b, A, La, Li): s = 1 / (1 + np.exp(-np.clip(A @ b, -30, 30))); return -np.log(s * La + (1 - s) * Li).sum() + .002 * (b[1:] ** 2).sum()
def law(A, La, Li, nb=30): f = lambda i: minimize(nll, np.r_[-1, np.zeros(A.shape[1] - 1)], args=(A[i], La[i], Li[i]), method='BFGS'); r = f(np.arange(len(A))); g = np.random.default_rng(4); return r.x, np.array([f(g.integers(0, len(A), len(A))).x for _ in range(nb)]).std(0), -r.fun
def load(L3=.5, rs=1.):
    d, c = pd.read_csv(H + 'eclipsing.csv'), pd.read_csv(H + 'controls.csv'); IN = np.array([inner(a, b, x, L3=L3, rs=rs) for a, b, x in zip(d.inner_period_d, d.inner_mass_msun, d.eclipse_depth_mag)]); k = np.isfinite(IN[:, 0]); return d[k].reset_index(drop=True), IN[k], c
def likes(ci, eci, ratio, IN, cc, cr):
    La, Li = np.zeros(len(ci)), np.zeros(len(ci))
    for lo, hi in BB: k = (ratio >= lo) & (ratio < hi); L, E = templates(ci[k], eci[k], IN[k], bias(cc[(cr >= lo) & (cr < hi)])); La[k], Li[k] = mix(L, E, al), mix(L, E, iso)
    return La, Li
if __name__ == '__main__':
    d, IN, c = load(); r = d.period_ratio.values; ci, eci = d.cos_i_outer.values, d.cos_i_outer_err.values; cc, cr = c.cos_i_outer.values, c.period_ratio.values; print('%d eclipsing binaries with an outer orbit, %d control orbits' % (len(d), len(c))); check('controls: edge-on share (within 15 deg), random is 0.259', (abs(cc) < .2588).mean(), .23, .28); T = []
    m = pd.Series(np.arange(len(d)), d.source_id); y = c[c.matched_eclipsing_binary.isin(d.source_id)]; La, Li = likes(ci, eci, r, IN, cc, cr); Ca, Ci = likes(y.cos_i_outer.values, y.cos_i_outer_err.values, y.period_ratio.values, IN[m[y.matched_eclipsing_binary].values], cc, cr); gain = 0; ctl = []
    for (lo, hi) in BB:
        k = (r >= lo) & (r < hi); kc = (y.period_ratio.values >= lo) & (y.period_ratio.values < hi); w = bias(cc[(cr >= lo) & (cr < hi)]); L, E = templates(ci[k], eci[k], IN[k], w); p = em(L, E); l = lnl(L, E, p); sh = []
        for _ in range(8): Q = templates(ci[k], eci[k], IN[k][rng.permutation(k.sum())], w); sh.append(lnl(*Q, em(*Q)))
        g = np.random.default_rng(2); B = np.array([em(L[i], E) for i in (g.integers(0, k.sum(), k.sum()) for _ in range(40))]); s, z = share(La[k], Li[k]), share(Ca[kc], Ci[kc]); gain += l - np.mean(sh); ctl.append(z[2]); T.append(dict(ratio_low=lo, ratio_high=hi, n=k.sum(), edge_on=(abs(ci[k]) < .2588).mean(), edge_on_controls=(abs(cc[(cr >= lo) & (cr < hi)]) < .2588).mean(), aligned=s[2], aligned_lo=s[1], aligned_hi=s[3], control_aligned=z[2], control_lo=z[1], control_hi=z[3], below20=p[:2].sum(), below20_err=B[:, :2].sum(1).std(), below40=p[:3].sum(), below40_err=B[:, :3].sum(1).std(), above60=p[4:].sum(), above60_err=B[:, 4:].sum(1).std(), lnL_over_shuffled_depths=l - np.mean(sh), shuffle_sd=np.std(sh)))
    T = pd.DataFrame(T); print(T.round(2).to_string(index=False)); T.to_csv(H + 'alignment_by_ratio.csv', index=False, float_format='%.4g'); lim = [(.75, .95), (.5, .7), (.3, .5), (.24, .42), (.2, .38), (.15, .35), (.04, .2)]
    for a, b in zip(T.itertuples(), lim): check('aligned share, period ratio %d to %d' % (a.ratio_low, a.ratio_high), a.aligned, *b)
    check('controls: largest aligned share in any bin', max(ctl), 0, .13); check('eclipse depth predicts the outer inclination: lnL over shuffled depths, all bins', gain, 80, 200)
    from scipy.stats import spearmanr; z = c.merge(d[['source_id', 'eclipse_depth_mag']], left_on='matched_eclipsing_binary', right_on='source_id'); RK = [(spearmanr(d.eclipse_depth_mag[(r >= lo) & (r < hi)], abs(ci[(r >= lo) & (r < hi)])), spearmanr(z.eclipse_depth_mag[z.period_ratio.between(lo, hi)], abs(z.cos_i_outer[z.period_ratio.between(lo, hi)]))) for lo, hi in BB]
    print('no disc model: rank correlation of eclipse depth with |cos i outer|, triples / controls: ' + ', '.join('%.2f (p %.0e) / %.2f (p %.2f)' % (*a, *b) for a, b in RK)); check('no disc model: bins with deeper eclipses towards edge-on, p < 0.02 (of 7)', sum(a[0] < 0 and a[1] < .02 for a, b in RK), 7, 7); check('no disc model: smallest p among the controls', min(b[1] for a, b in RK), .05, 1)
    lg = lambda v: np.log10(v) - np.median(np.log10(v)); A = np.column_stack([np.ones(len(d)), lg(d.outer_period_d), lg(d.inner_period_d), lg(d.inner_mass_msun)]); b, e, l = law(A, La, Li); print('law: logit(aligned share) = %.2f + %.2f(%.2f) log P_out + %.2f(%.2f) log P_in + %.2f(%.2f) log M_in, medians %.0f d, %.2f d, %.2f Msun' % (b[0], b[1], e[1], b[2], e[2], b[3], e[3], d.outer_period_d.median(), d.inner_period_d.median(), d.inner_mass_msun.median()))
    b2, _, l2 = law(np.column_stack([np.ones(len(d)), lg(r)]), La, Li, 2); check('slope with outer period [per dex]', b[1], -3.4, -2.1); check('slope with inner period [per dex]', b[2], .9, 2.4); check('slope with inner mass [per dex]', b[3], -5.6, -2.4); check('two periods and mass against the ratio alone: lnL gain', l - l2, 25, 90)
    t = pd.read_csv(H + 'tess_period_check.csv'); t = t[t.tess_sectors > 0]; ok = (t.variance_explained_at_period > .12) & (t.variance_explained_at_period > 1.4 * t.best_of_40_random_periods); check('TESS confirms the inner period at ratio 2 to 10 (unstable triples)', (ok & (t.period_ratio < 10)).sum(), 0, 0); check('TESS confirms the inner period at ratio 10 to 200', ok[t.period_ratio.between(10, 200)].mean(), .5, .8)
    check('TESS confirms the inner period above ratio 200, random bright sample', ok[t.period_ratio > 200].mean(), .8, .95)
    if '--raw' in sys.argv:
        import io, requests; u = d.sample(300, random_state=1); q = 'SELECT source_id, period, inclination FROM gaiadr4.nss_two_body_orbit WHERE source_id IN (%s)' % ','.join(map(str, u.source_id)); z = pd.read_csv(io.StringIO(requests.post('https://gea.esac.esa.int/tap-server/tap/sync', data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q), timeout=300).text)); z = u.merge(z, on='source_id'); z = z[abs(z.period / z.outer_period_d - 1) < .1]; check('archive orbits found among 300 systems', z.source_id.nunique(), 280, 300); check('median difference |cos i|, our refit against the archive', (abs(np.cos(np.radians(z.inclination))) - abs(z.cos_i_outer)).abs().median(), 0, .05)
    print('ALL PASSED' if not BAD else 'FAILED: ' + '; '.join(BAD)); sys.exit(bool(BAD))
