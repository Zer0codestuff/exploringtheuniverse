"""Injection-recovery on held-out quiet red stars, with and without the out-of-fold calibration. Planets go into the raw along-scan data
before any processing. usage: inject.py transits.parquet out.parquet [nstars]"""
import sys; sys.path.insert(0, 'programs/planets/src')
from blind import *
AMP = [.02, .03, .045, .07, .1, .15, .25]; SCUT = 20.
def orb(b, P, e, a, inc, om, Om, ph):
    i, w, O_ = inc, om, Om; A = a * (np.cos(w) * np.cos(O_) - np.sin(w) * np.sin(O_) * np.cos(i)); B = a * (np.cos(w) * np.sin(O_) + np.sin(w) * np.cos(O_) * np.cos(i))
    F_ = a * (-np.sin(w) * np.cos(O_) - np.cos(w) * np.sin(O_) * np.cos(i)); G_ = a * (-np.sin(w) * np.sin(O_) + np.cos(w) * np.cos(O_) * np.cos(i)); return kcols(b, P, e, ph) @ np.array([A, B, F_, G_])
def gi(a):
    s, r, b = a; rng = np.random.default_rng(int(s) % 2 ** 31); o = []; b = b.reset_index(drop=True); K0 = CAL
    for amp in AMP:
        P = np.exp(rng.uniform(np.log(80), np.log(2200))); e = rng.beta(.9, 3); inc = np.arccos(rng.uniform(-1, 1)); q = b.copy(); q['w'] = b.w + orb(b, P, e, amp, inc, *rng.uniform(0, 2 * np.pi, 2), rng.uniform())
        for cal in (0, 1):
            try:
                st = star(s, q, r) if cal else Star(q, 3., r.rv, r.ra, r.dec, floor=.05); D, S, c0 = st.pg(); i = S[0].argmax(); o.append((s, r.G, r.C, amp, P, e, cal, S[0, i], 365.25 / F[i], abs(F[i] - 365.25 / P) < .2))
            except Exception: pass
    return o
if __name__ == '__main__':
    d = pd.read_parquet(sys.argv[1]); cat = pd.read_parquet(O + 'cat.parquet'); g = d.groupby('sid').size(); c = cat.loc[[s for s in g.index[g >= 40] if s in cat.index]]; c = c[(c.C > 2.1) & (c.G > 6) & (c.G < 16) & (c.ruwe < 1.4) & (c.ruwe > 0)]
    c = c.sample(min(len(c), int(sys.argv[3]) if len(sys.argv) > 3 else 400), random_state=1); G = dict(list(d[d.sid.isin(c.index)].groupby('sid')))
    with Pool(5) as P: R = [x for l in P.imap_unordered(gi, [(s, c.loc[s], G[s]) for s in c.index], chunksize=4) for x in l]
    R = pd.DataFrame(R, columns='sid G C amp P e cal S Pr ok'.split()); R.to_parquet(sys.argv[2]); R['det'] = R.ok & (R.S > SCUT); R['fa'] = (~R.ok) & (R.S > SCUT); R['gb'] = pd.cut(R.G, [6, 11, 13, 16])
    print(len(c), 'stars'); print(R.pivot_table(index=['gb', 'cal'], columns='amp', values='det', observed=True).round(2).to_string()); print('wrong-period detections'); print(R.pivot_table(index='cal', columns='amp', values='fa').round(3).to_string())
