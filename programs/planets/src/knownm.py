"""Known velocity giants around M dwarfs within 25 pc (0.3 to 13 M_J, 100 to 1400 d, m sin i or mass as published): expected number found by the search, from injections into 40 similar quiet stars. Prints the expectation; the comparison is a separate step."""
from occ import *; D = 'data/planets/cj/'
def pl(a):
    i, r, J = a; o = []; rng = np.random.default_rng(i + 7)
    for s, g, b in J:
        inc = np.arccos(rng.uniform(-1, 1)); m = r['m'] if r['prov'] == 'Mass' else r['m'] / np.sin(inc); e = r['e'] if r['e'] == r['e'] else .2; mu = m * 9.546e-4; M = r['M']; aa = mu / (M + mu) * ((M + mu) * (r['P'] / 365.25) ** 2) ** (1 / 3) * r['plx']; b = b.reset_index(drop=True); q = b.copy(); q['w'] = b.w + orb(b, r['P'], min(e, .85), aa, inc, *rng.uniform(0, 2 * np.pi, 2), rng.uniform())
        st = star(s, q, g); S = st.pg()[1][0]; k = S.argmax(); x = dict(i=i, sid=s, S=S[k])
        if S[k] > 15: f = st.orbit(365.25 / F[k]); x.update(Pf=f['P'], mf=mass(f['a'], f['plx'], f['P'], g.mass) / ME / MJE * (M / g.mass) ** (2 / 3) * (g.plx / r['plx']), Sacc=sacc(st, k))
        o.append(x)
    return o
if __name__ == '__main__':
    n = pd.read_csv(D + 'nasa.csv'); n = n[(n.discoverymethod == 'Radial Velocity') & n.gaia_dr3_id.notna() & n.pl_orbper.between(100, 1400) & n.pl_bmassj.between(.3, 13)]; n = n.assign(sid=n.gaia_dr3_id.str.split().str[-1].astype('int64'))
    b = pd.read_parquet(O + 'b25k.parquet').drop_duplicates('sid'); al, us = host(b); r_ = pd.read_parquet(O + 'ratio.parquet').set_index('sid'); us = us.assign(clean=us.sid.map(r_.clean)); n = n[n.sid.isin(us.sid)].reset_index(drop=True); u = us.set_index('sid'); cat = pd.read_parquet(O + 'cat.parquet'); q = us[us.lfap > -2]; J = []; need = set(); N = []
    for i, x in enumerate(n.itertuples()): h = u.loc[x.sid]; d = abs(q.G - h.G) / .4 + abs(np.log(q.n / h.n)) / .15; k = d.nsmallest(40).index; ids = q.sid[k].tolist(); need |= set(ids); N.append((i, dict(P=x.pl_orbper, m=x.pl_bmassj, prov=x.pl_bmassprov, e=x.pl_orbeccen, M=h.M, plx=h.plx), ids))
    T = pd.concat([pd.read_parquet(O + f, filters=[('sid', 'in', list(need))]) for f in ('tr25f.parquet', 'tr25m.parquet')]).drop_duplicates(['sid', 'tid']); T = dict(list(T.groupby('sid'))); R = []
    for i, r, ids in N: R += pl((i, r, [(s, cat.loc[s], T[s]) for s in ids if s in T])); print(n.pl_name[i], flush=True)
    R = pd.DataFrame(R); R['ok'] = (R.S > 22) & (R.Sacc > 15) & R.Pf.between(100, 1400) & R.mf.between(.3, 13); n['p'] = R.groupby('i').ok.mean(); n['clean'] = n.sid.map(u.clean); n.to_parquet(D + 'knownm.parquet'); print(n[['pl_name', 'pl_orbper', 'pl_bmassj', 'pl_bmassprov', 'clean', 'p']].round(2).to_string()); w = n.sort_values('p', ascending=False).drop_duplicates('sid').p; print(f'EXPECTED found {w.sum():.1f} +- {np.sqrt((w*(1-w)).sum()):.1f} of {len(w)} stars')
