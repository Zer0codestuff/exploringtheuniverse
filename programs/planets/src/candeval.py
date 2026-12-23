"""Verdicts and population share of twins for the image test of Gaia's planet candidates"""
import sys; import numpy as np, pandas as pd; O = 'programs/planets/out/'; q_ = np.linspace(.02, 1, 2000)
def lf(delta, n): y = q_ / (1 + q_) - q_ ** n / (1 + q_ ** n); j = y.argmax(); return np.where(delta > y[j], np.nan, np.interp(-delta, -y[j:], (q_ ** n / (1 + q_ ** n))[j:]))
def lnlr(x, s, w, laws=(3., 4.5, 6.)):
    R, T = [], []
    for n in laws: f = lf((w.a / w.sep).values, n); xt = w.equal.clip(lower=.02).values / .25 * f * (1 - f); st = np.hypot(s, .1 * xt); l = np.log(s / st) - .5 * ((x - xt) / st) ** 2 + .5 * (x / s) ** 2; R.append(np.where(np.isfinite(f), l, -20)); T.append(xt)
    return np.clip(np.array(R), -20, 20), np.array(T)
def share(l, g=np.linspace(0, 1, 1001)):                            # posterior of the twin share F, flat prior; l = ln likelihood ratio pair / single
    r = np.exp(np.clip(l, -20, 20)); p = np.log(1 - g[:, None] * (1 - r[None])).sum(1); p = np.exp(p - p.max()); c = np.cumsum(p) / p.sum(); return np.interp([.5, .16, .84, .025, .975], c, g)
def table(f=O + 'candwin.csv'):
    w = pd.read_csv(f); L = pd.read_csv(O + 'win_cand.csv').drop_duplicates('source_id').set_index('source_id'); w = w[w.ff.notna()].set_index('source_id').join(L.drop(columns=['role', 'order'])); w['pexo'] = w.exoplanet_candidate_hrd_proba
    for k in ('', '_rot', '_ph'): w['x' + k] = w['ff' + k] - w['med' + k]; w['s' + k] = np.hypot(1.3 * w['eff' + k], w['sc' + k])
    for k in ('', '_rot', '_ph'): w['l' + k] = lnlr(w['x' + k].values, w['s' + k].values, w)[0][1]
    R, T = lnlr(w.x.values, w.s.values, w); w['xT'] = T[1]; w['lo'], w['hi'] = R.min(0), R.max(0); w['verdict'] = np.where(w.lo > 3, 'PAIR', np.where(w.hi < -3, 'single', 'open')); w['xb'] = w.blank - w.med; w['sb'] = np.hypot(1.3 * w.eblank, w.sc); w['lb'] = lnlr(w.xb.values, w.sb.values, w)[0][1]; return w
if __name__ == '__main__':
    w = table(*sys.argv[1:]); w = w[np.isfinite(w.l + w.lb)]; print(len(w), 'measured;', w.verdict.value_counts().to_dict()); print('normalised residuals (robust sigma): blank %.2f, rot %.2f, phase %.2f, real %.2f' % tuple(1.4826 * np.median(abs(a - np.median(a))) for a in (w.xb / w.sb, w.x_rot / w.s_rot, w.x_ph / w.s_ph, w.x / w.s)), 'medians', [round(float(np.median(a)), 2) for a in (w.xb / w.sb, w.x_rot / w.s_rot, w.x_ph / w.s_ph, w.x / w.s)]); print('false pairs: blank', (w.lb > 3).mean().round(4), 'rot', (w.l_rot > 3).mean().round(4), 'phase', (w.l_ph > 3).mean().round(4))
    for lab, k in [('likely (p>0.5)', w.pexo > .5), ('p 0.9-1', w.pexo > .9), ('p 0.5-0.9', w.pexo.between(.5, .9)), ('p 0.2-0.5', w.pexo.between(.2, .5)), ('p 0.05-0.2', w.pexo.between(.05, .2)), ('p<0.05', w.pexo < .05), ('no p', w.pexo.isna()), ('confirmed/known', w.known_system.notna()), ('SB2', w.comments.astype(str).str.startswith('SB2'))]:
        u = w[k]
        if len(u): f = lambda c: '%.3f (%.3f to %.3f; 95%% %.3f to %.3f)' % tuple(share(u[c].values)); print(f'{lab:16s} n {len(u):5d} pair {(u.verdict == "PAIR").sum():4d} single {(u.verdict == "single").sum():4d} | F {f("l")} | expected 1-p {1 - u.pexo.mean():.2f} | blank {f("lb")[:5]} rot {f("l_rot")[:5]} phase {f("l_ph")[:5]}')
