"""Known velocity giants among the 0.66 to 1.12 Msun stars of the twins page (published mass 1 to 13 M_J, 100 to 1400 d): expected number found, with the repaired chance test (sign flips of the data with the planet inside).
Reads no detection. SMP=fgk knownfgk.py nflips 0|1|2 -> data/planets/cj/knownfgk.parquet (planets with chance p), knownfgk_inj.parquet"""
from ucdblind import *; from cjnull import null; from types import SimpleNamespace; D = 'data/planets/cj/'
def one(a):
    i, r, J, n = a; o = []; rng = np.random.default_rng(i + 177)
    for s, g, b in J:
        b = b.reset_index(drop=True); M = r.M; inc = np.arccos(rng.uniform(-1, 1)); m = r.pl_bmassj / (1 if r.pl_bmassprov == 'Mass' else np.sin(inc)); e = r.pl_orbeccen if np.isfinite(r.pl_orbeccen) else .2; mm = m * MJS; aa = mm / (M + mm) * ((M + mm) * (r.pl_orbper / 365.25) ** 2) ** (1 / 3) * r.plx
        q = b.copy(); q['w'] = b.w + orb(b, r.pl_orbper, e, aa, inc, *rng.uniform(0, 2 * np.pi, 2), rng.uniform()); st = ustar(s, q, g, floor=FL, clip=7.); S = st.pg()[1][0]; k = S.argmax(); x = dict(i=i, sid=s, m=m, S=S[k], ok=False)
        if S[k] > 22:
            f = st.orbit(365.25 / F[k]); x.update(Pf=f['P'], mf=mass(f['a'], f['plx'], f['P'], g.M) / MJS * (M / g.M) ** (2 / 3) * (g.plx / r.plx), Sacc=acc(st).pg()[1][0].max(), rr=np.sqrt((f['r'] ** 2).mean()) / np.median(st.e0))
            if x['Sacc'] > 15 and x['rr'] < 2.2 and 100 <= x['Pf'] <= 1400 and 1 <= x['mf'] <= 13: mu, be = null(st, s, n); x['lf'] = np.log10(max(-np.expm1(-np.exp(-(S[k] - mu) / be)), 1e-99)); x['ok'] = x['lf'] < -3
        o.append(x)
    return o
if __name__ == '__main__':
    n = pd.read_csv(D + 'nasa.csv'); n = n[(n.discoverymethod == 'Radial Velocity') & n.pl_orbper.between(100, 1400) & n.pl_bmassj.between(1, 13) & n.gaia_dr3_id.notna()].copy(); n['sid'] = n.gaia_dr3_id.str.split().str[-1].astype('int64'); b = pd.read_parquet(O + 'fgk_b.parquet').drop_duplicates('sid').set_index('sid'); us = b.S.notna() & (b.rms1 < 2.2 * b.se) & (b.n >= 22); n = n[n.sid.isin(b[us & b.M.between(.66, 1.12)].index)].reset_index(drop=True); print(len(n), 'planets', n.sid.nunique(), 'stars', flush=True)
    for c in ('M', 'plx', 'G'): n[c] = n.sid.map(b[c])
    n['nt'] = n.sid.map(b.n); g = cat(); t = pd.read_parquet(TR).drop_duplicates(['sid', 'tid']); T = dict(list(t.groupby('sid'))); q = b[us & (b.lfv > -2)]; q = q[q.index.isin(T.keys())]; R = []
    PT = int(sys.argv[2])      # part 0 or 1; part 2 joins them
    for i, r in enumerate(n.itertuples() if PT < 2 else ()):
        if i % 2 != PT: continue
        d = abs(q.G - r.G) / .4 + abs(np.log(q.n / r.nt)) / .15; R += one((i, r, [(s, g.loc[s], T[s]) for s in d.nsmallest(40).index], int(sys.argv[1]))); print(r.pl_name, round(np.mean([x['ok'] for x in R if x['i'] == i]), 2), flush=True)
    if PT < 2: pd.DataFrame(R).to_parquet(D + f'knownfgk_{PT}.parquet'); print('DONE', PT); sys.exit()
    R = pd.concat([pd.read_parquet(D + f'knownfgk_{k}.parquet') for k in (0, 1)]); n['p'] = R.groupby('i').ok.mean(); R.to_parquet(D + 'knownfgk_inj.parquet'); n.to_parquet(D + 'knownfgk.parquet'); w = n.sort_values('p', ascending=False).drop_duplicates('sid').p; print(f'EXPECTED {w.sum():.1f} +- {np.sqrt((w * (1 - w)).sum()):.1f} of {len(w)} stars'); print('DONE')
