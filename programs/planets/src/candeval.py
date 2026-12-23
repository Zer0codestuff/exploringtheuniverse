"""Verdicts and population share of twins for the image test of Gaia's planet candidates (LOG.md, frozen 2026-12-23 05:05 with the additions of 05:40). usage: candeval.py [file]"""
import sys; import numpy as np, pandas as pd; O = 'programs/planets/out/'; LAWS = (3., 4.5, 6.); rng = np.random.default_rng(0)
Q = np.linspace(.05, 1, 191); EPS = np.linspace(-2, 2, 21) * .2; WE = np.exp(-.5 * (EPS / .2) ** 2); WE /= WE.sum()      # mass ratio; scatter of the light ratio in mag
def family(n):
    """all coeval pairs: light share f, wobble in units of the separation, separation against the one assumed for the track (equal stars), prior weight. Luminous branch only: mass ratios above that of the largest wobble"""
    r = Q[:, None] ** n * 10 ** (.4 * EPS[None]); r = np.minimum(r, 1 / np.maximum(r, 1e-9)) if 0 else r; f = r / (1 + r); d = Q[:, None] / (1 + Q[:, None]) - f; y = Q / (1 + Q) - Q ** n / (1 + Q ** n); k = Q >= Q[y.argmax()]; scale = ((1 + Q[:, None]) * (1 + r) ** (-1 / n) / (2 * 2 ** (-1 / n))) ** (1 / 3); return f[k].ravel(), abs(d[k]).ravel(), np.broadcast_to(scale, f.shape)[k].ravel(), np.broadcast_to(WE, f.shape)[k].ravel()
FAM = {n: family(n) for n in LAWS}
def lnlr(x, s, w):
    """ln likelihood ratio pair / dark, averaged over the family of pairs that gives the observed wobble. returns per law: ratio, expected signal, 16 and 84% of the family's light share"""
    out = []
    for n in LAWS:
        f, d, sc, p = FAM[n]; L_, E_, lo_, hi_ = [], [], [], []
        for xi, si, a, sa, sep, eq in zip(x, s, w.a.values, w.semi_major_axis_error.fillna(0).values, w.sep.values, w.equal.clip(lower=.02).values):
            sg = np.hypot(np.hypot(sa, .05 * a) / sep, .004); g = p * np.exp(-.5 * ((d * sc - a / sep) / sg) ** 2); t = g.sum()
            if t < 1e-4 * p.sum() / len(np.unique(d[:21])) or not np.isfinite(t): L_.append(-20.); E_.append(np.nan); lo_.append(np.nan); hi_.append(np.nan); continue
            g = g / t; xt = eq / .25 * f * (1 - f) * sc ** 2; st = np.hypot(si, .1 * xt); L_.append(np.log((g * si / st * np.exp(np.clip(-.5 * ((xi - xt) / st) ** 2 + .5 * (xi / si) ** 2, -700, 700))).sum() + 1e-300)); E_.append((g * xt).sum()); o = np.argsort(f); c = np.cumsum(g[o]); lo_.append(np.interp(.16, c, f[o])); hi_.append(np.interp(.84, c, f[o]))
        out.append((np.clip(L_, -20, 20), np.array(E_), np.array(lo_), np.array(hi_)))
    return out
def share(l, g=np.linspace(0, 1, 1001)):                            # posterior of the twin share F, flat prior; l = ln likelihood ratio pair / single
    r = np.exp(np.clip(l, -20, 20)); p = np.zeros(len(g))
    for i in range(0, len(r), 500): p += np.log(np.maximum(1 - g[:, None] * (1 - r[None, i:i + 500]), 1e-12)).sum(1)
    p = np.exp(p - p.max()); c = np.cumsum(p) / p.sum(); return np.interp([.5, .16, .84, .025, .975], c, g)
def table(f=O + 'candwin.csv'):
    w = pd.read_csv(f); L = pd.read_csv(O + 'win_cand.csv').drop_duplicates('source_id').set_index('source_id'); w = w[w.ff.notna()].drop_duplicates('source_id').set_index('source_id').join(L.drop(columns=['role', 'order'])); w['pexo'] = w.exoplanet_candidate_hrd_proba
    for k in ('', '_rot', '_ph'): w['x' + k] = w['ff' + k] - w['med' + k]; w['s' + k] = np.hypot(1.3 * w['eff' + k], w['sc' + k])
    w['xb'] = w.blank - w.med; w['sb'] = np.hypot(1.3 * w.eblank, w.sc); w = w[np.isfinite(w.x + w.s + w.xb + w.sb + w.equal)]; R = lnlr(w.x.values, w.s.values, w); w['l'], w['xT'], w['f_lo'], w['f_hi'] = R[1]; A = np.array([r[0] for r in R]); w['lo'], w['hi'] = A.min(0), A.max(0); w['verdict'] = np.where(w.lo > 3, 'pair', np.where(w.hi < -3, 'single', 'undecided'))
    for k, a, b in (('l_rot', w.x_rot, w.s_rot), ('l_ph', w.x_ph, w.s_ph), ('lb', w.xb, w.sb)): w[k] = lnlr(a.values, b.values, w)[1][0]
    y = np.clip(w.x.clip(lower=0) + 1.645 * w.s, 0, .25) * .25 / w.equal.clip(lower=.1); a = w.a + 1.645 * w.semi_major_axis_error.fillna(0); m1 = w.m1.fillna(.9); kt = np.where(m1 > .6, 1.75, 1.9); mu = f = pd.Series(.2, w.index)      # 95% limit on the mass of the second body whatever its light: mass share = light share + wobble / separation
    for _ in range(60):                                            # the track assumed two equal stars; with a dark planet the total mass, the separation and the signal are smaller, so solve for them together
        c = (1 - f) ** (1 / 4.5) / (1 - mu).clip(lower=.05) / kt; f = .5 * f + .5 * (.5 - np.sqrt(np.maximum(.25 - (y / c ** (2 / 3)).clip(upper=.25), 0))); mu = (f + a / (w.sep * c ** (1 / 3))).clip(upper=.95)
    w['m2_image_max'] = np.where(f < .45, m1 * (1 - f) ** (1 / 4.5) * mu / (1 - mu), np.nan) * 1047.57
    return w
def line(lab, u):
    f = lambda c: '%.3f (%.3f to %.3f; 95%% %.3f to %.3f)' % tuple(share(u[c].values)); print(f'{lab:16s} n {len(u):5d} pair {(u.verdict == "pair").sum():4d} single {(u.verdict == "single").sum():4d} | F {f("l")} | expected 1-p {1 - u.pexo.mean():.2f} | blank {f("lb")[:5]} rot {f("l_rot")[:5]} phase {f("l_ph")[:5]}', flush=True)
if __name__ == '__main__':
    w = table(*sys.argv[1:]); w.to_parquet(O + 'candeval.parquet' if len(sys.argv) < 2 else O + 'candeval_test.parquet'); print(len(w), 'measured;', w.verdict.value_counts().to_dict()); rs = lambda a: 1.4826 * np.median(abs(a - np.median(a)))
    print('normalised residuals (robust sigma): blank %.2f, rot %.2f, phase %.2f, real %.2f' % tuple(rs(a) for a in (w.xb / w.sb, w.x_rot / w.s_rot, w.x_ph / w.s_ph, w.x / w.s)), 'medians', [round(float(np.median(a)), 2) for a in (w.xb / w.sb, w.x_rot / w.s_rot, w.x_ph / w.s_ph, w.x / w.s)]); print('false pairs: blank', (w.lb > 3).mean().round(4), 'rot', (w.l_rot > 3).mean().round(4), 'phase', (w.l_ph > 3).mean().round(4))
    for lab, k in [('likely (p>0.5)', w.pexo > .5), ('p 1.0', w.pexo > .995), ('p 0.9-0.995', w.pexo.between(.9, .995)), ('p 0.7-0.9', w.pexo.between(.7, .9)), ('p 0.5-0.7', w.pexo.between(.5, .7)), ('p 0.2-0.5', w.pexo.between(.2, .5)), ('p 0.05-0.2', w.pexo.between(.05, .2)), ('p<0.05', w.pexo < .05), ('no p', w.pexo.isna()), ('confirmed', w.known_system.notna()), ('SB2', w.comments.astype(str).str.startswith('SB2'))]:
        if k.sum(): line(lab, w[k])
