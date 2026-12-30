"""Condition 2: giants known from velocities around the searched stars and inside the box. Expected number found by the blind search: each planet is injected (its P, e, mass; isotropic tilt where only m sin i is known)
into 40 quiet stars of similar brightness and number of transits, scaled to its own distance and star mass. Reads NO detection of the blind search."""
from ucdblind import *; from cjinj import jerk
D = 'data/planets/cj/'; NS = 40
def pl(a):
    i, r, J = a; o = []; rng = np.random.default_rng(int(i) + 77)
    for s, g, b in J:
        b = b.reset_index(drop=True); M = r.M; si = 1.
        if r.pl_bmassprov != 'Mass': ci = rng.uniform(-1, 1); inc = np.arccos(ci); m = r.pl_bmassj / np.sin(inc)
        else: inc = np.arccos(rng.uniform(-1, 1)); m = r.pl_bmassj
        e = r.pl_orbeccen if np.isfinite(r.pl_orbeccen) else .2; mm = m * MJS; aa = mm / (M + mm) * ((M + mm) * (r.pl_orbper / 365.25) ** 2) ** (1 / 3) * r.plx
        q = b.copy(); q['w'] = b.w + orb(b, r.pl_orbper, e, aa, inc, *rng.uniform(0, 2 * np.pi, 2), rng.uniform()); x = dict(i=i, sid=s, m=m, a=aa)
        try:
            st = ustar(s, q, g, floor=FL, clip=7.); S = st.pg()[1][0]; k = S.argmax(); x['S'] = S[k]
            if S[k] > 20: f = st.orbit(365.25 / F[k]); x.update(Pf=f['P'], mf=mass(f['a'], f['plx'], f['P'], g.M) / MJS * (M / g.M) ** (2 / 3) * (g.plx / r.plx), Sacc=acc(st).pg()[1][0].max(), Sj=jerk(st).pg()[1][0].max(), rr=np.sqrt((f['r'] ** 2).mean()) / np.median(st.e0))
        except Exception as ex: x['err'] = repr(ex)[:60]
        o.append(x)
    return o
if __name__ == '__main__':
    n = pd.read_csv(D + 'nasa.csv'); n = n[(n.discoverymethod == 'Radial Velocity') & n.pl_orbper.between(300, 3600) & n.pl_bmassj.between(.7, 25) & n.gaia_dr3_id.notna()].copy(); n['sid'] = n.gaia_dr3_id.str.split().str[-1].astype('int64')
    b_ = pd.read_parquet(O + 'fgk_b.parquet', columns=['sid', 'S', 'mu', 'beta', 'rms1', 'se', 'n', 'lfv', 'M', 'plx', 'G']).drop_duplicates('sid').set_index('sid'); us = b_.S.notna() & (b_.rms1 < 2.2 * b_.se) & (b_.n >= 22); n['searched'] = n.sid.isin(b_.index); n['usable'] = n.sid.isin(b_[us].index); print('velocity giants near the box', len(n), 'searched', n.searched.sum(), 'usable', n.usable.sum()); n = n[n.usable].reset_index(drop=True)
    for c in ('M', 'plx', 'G'): n[c] = n.sid.map(b_[c])
    n['nt'] = n.sid.map(b_.n); g = cat(); t = pd.read_parquet(TR).drop_duplicates(['sid', 'tid']); T = dict(list(t.groupby('sid'))); q = b_[us & (b_.lfv > -2)]; q = q[q.index.isin(T.keys())]; J = []
    for i, r in enumerate(n.itertuples()): d = abs(q.G - r.G) / .4 + abs(np.log(q.n / r.nt)) / .15; J.append((i, r, [(s, g.loc[s], T[s]) for s in d.nsmallest(NS).index]))
    n['Index_'] = range(len(n)); R = []
    with Pool(int(os.environ.get('NP', 3))) as p:
        for x in p.imap_unordered(pl, [(i, __import__('types').SimpleNamespace(**{k: getattr(r, k) for k in ('M', 'plx', 'pl_bmassprov', 'pl_bmassj', 'pl_orbeccen', 'pl_orbper')}), k_) for i, r, k_ in J]): R += x
    R = pd.DataFrame(R); R['lf'] = np.log10(np.maximum(-np.expm1(-np.exp(-(R.S - R.sid.map(b_.mu)) / R.sid.map(b_.beta))), 1e-99)); R.to_parquet(D + 'real_inj.parquet'); n.to_parquet(D + 'real.parquet')
    sig = (R.S > 22) & (R.lf < -3) & (R.rr < 2.2); R['any'] = sig; R['orb'] = sig & (R.Sacc > 15); R['box'] = R.orb & R.Pf.between(365.25, 3000) & R.mf.between(1, 20); R['perr'] = R.orb & (abs(np.log(R.Pf / R.i.map(n.pl_orbper))) < .2)
    z = n.join(R.groupby('i')[['any', 'orb', 'box', 'perr']].mean()); z['inbox'] = z.pl_orbper.between(365.25, 3000) & z.pl_bmassj.between(1, 20); print(z[['pl_name', 'G', 'pl_orbper', 'pl_bmassj', 'pl_bmassprov', 'pl_orbeccen', 'inbox', 'any', 'orb', 'box', 'perr']].sort_values('pl_orbper').round(2).to_string(index=False))
    for lab, k in (('in box', z.inbox), ('in box, P < 1500', z.inbox & (z.pl_orbper < 1500)), ('in box, P > 1500', z.inbox & (z.pl_orbper >= 1500))): f = z[k].drop_duplicates('sid'); w = f.box; print(f'EXPECTED {lab}: planets {k.sum()}, stars {len(f)}; found in the box {w.sum():.1f} +- {np.sqrt((w * (1 - w)).sum()):.1f}; period right to 20% {f.perr.sum():.1f}')
