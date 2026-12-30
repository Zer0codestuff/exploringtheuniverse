"""Known velocity giants, new control: minimum masses from velocities only (median pl_msinij of the NASA table ps), isotropic tilt, median period and eccentricity. SMP=fgk known2.py A|B part nparts   (A: comparison stars by G and transits; B: also by noise after the best fit)
-> data/planets/cj/known2_<A|B>_<part>.parquet; known2.py report -> expected numbers for the twins box (100 to 1400 d, 1 to 13 M_J, 0.66 to 1.12 Msun) and the cold box (365.25 to 3000 d, 1 to 20). Reads the detections only with 'compare'."""
from ucdblind import *; from cjnull import null; D = 'data/planets/cj/'
def planets():
    p = pd.read_csv(D + 'ps/ps_rv.csv'); p = p[p.gaia_dr3_id.notna()]; q = p.groupby('pl_name').agg(host=('hostname', 'first'), gid=('gaia_dr3_id', 'first'), P=('pl_orbper', 'median'), e=('pl_orbeccen', 'median'), m=('pl_msinij', 'median')).dropna(subset=['m', 'P']).reset_index(); q['sid'] = q.gid.str.split().str[-1].astype('int64'); q['e'] = q.e.fillna(.2)
    b = pd.read_parquet(O + 'fgk_b.parquet').drop_duplicates('sid').set_index('sid'); b['us'] = b.S.notna() & (b.rms1 < 2.2 * b.se) & (b.n >= 22); q = q[q.sid.isin(b.index[b.us]) & q.P.between(100, 3000) & q.m.between(1, 20)].sort_values('pl_name').reset_index(drop=True)
    for c in ('M', 'plx', 'G', 'n', 'rms1'): q[c] = q.sid.map(b[c])
    return q, b
def one(i, r, J, nf=200):
    o = []; rng = np.random.default_rng(i + 577)
    for s, g, b in J:
        b = b.reset_index(drop=True); M = r.M; inc = np.arccos(rng.uniform(-1, 1)); m = r.m / np.sin(inc); mm = m * MJS; aa = mm / (M + mm) * ((M + mm) * (r.P / 365.25) ** 2) ** (1 / 3) * r.plx; q = b.copy(); q['w'] = b.w + orb(b, r.P, min(r.e, .85), aa, inc, *rng.uniform(0, 2 * np.pi, 2), rng.uniform()); st = ustar(s, q, g, floor=FL, clip=7.); S = st.pg()[1][0]; k = S.argmax(); x = dict(i=i, sid=s, mt=m, S=S[k])
        if S[k] > 22:
            f = st.orbit(365.25 / F[k]); x.update(Pf=f['P'], mf=mass(f['a'], f['plx'], f['P'], g.M) / MJS * (M / g.M) ** (2 / 3) * (g.plx / r.plx), Sacc=acc(st).pg()[1][0].max(), rr=np.sqrt((f['r'] ** 2).mean()) / np.median(st.e0))
            if x['Sacc'] > 15 and x['rr'] < 2.2 and 100 <= x['Pf'] <= 3000 and 1 <= x['mf'] <= 20: mu, be = null(st, s, nf); x['lf'] = np.log10(max(-np.expm1(-np.exp(-(S[k] - mu) / be)), 1e-99))
        o.append(x)
    return o
BX = dict(twins=(100, 1400, 1, 13, .66, 1.12), cold=(365.25, 3000, 1, 20, 0, 9))
if __name__ == '__main__':
    q, b = planets(); md = sys.argv[1]
    if md in 'AB':
        k, K = int(sys.argv[2]), int(sys.argv[3]); g = cat(); t = pd.read_parquet(TR).drop_duplicates(['sid', 'tid']); T = dict(list(t.groupby('sid'))); u = b[b.us & (b.lfv > -2)]; u = u[u.index.isin(T.keys())]; R = []; print(len(q), 'planets', flush=True)
        for i, r in enumerate(q.itertuples()):
            if i % K != k: continue
            d = abs(u.G - r.G) / .4 + abs(np.log(u.n / r.n)) / .15 + (abs(np.log(u.rms1 / r.rms1)) / .1 if md == 'B' else 0); R += one(i, r, [(s, g.loc[s], T[s]) for s in d.nsmallest(40).index]); pd.DataFrame(R).to_parquet(D + f'known2_{md}_{k}.parquet'); print(r.pl_name, flush=True)
        print('DONE', md, k)
    else:
        import glob
        for m in 'AB':
            fs = glob.glob(D + f'known2_{m}_?.parquet')
            if not fs: continue
            R = pd.concat([pd.read_parquet(f) for f in fs]); base = (R.S > 22) & (R.Sacc > 15) & (R.rr < 2.2) & (R.lf < -3)
            for nm, (P0, P1, m0, m1, M0, M1) in BX.items():
                z = q[q.P.between(P0, P1) & q.m.between(m0, m1) & q.M.between(M0, M1)].copy(); ok = base & R.Pf.between(P0, P1) & R.mf.between(m0, m1); z['p'] = ok.groupby(R.i).mean().reindex(z.index); z = z.sort_values('p', ascending=False).drop_duplicates('sid'); w = z.p; print(f'{m} {nm}: {len(z)} stars, computed {w.notna().sum()}; EXPECTED {w.sum():.1f} +- {np.sqrt((w * (1 - w)).sum()):.1f}' + ('' if nm == 'twins' else f'; P < 1500: {w[z.P < 1500].sum():.1f} of {(z.P < 1500).sum()}, above: {w[z.P >= 1500].sum():.1f} of {(z.P >= 1500).sum()}'))
                if md == 'compare':
                    h = b.loc[z.sid]; f = ((h.S > 22) & (h.S_acc > 15) & (h.lfv < -3) & h.P.between(P0, P1) & h.m.between(m0, m1)).values; qt = f | (h.lfv > -2).values; print(f'     FOUND {f.sum()} of {len(z)}; P < 1500: {f[(z.P < 1500).values].sum()}; found in the right period (20%): {(f & (abs(np.log(h.P.values / z.P.values)) < .2)).sum()}'); z['found'] = f; z['Pfit'] = h.P.values; z['mfit'] = h.m.values; z['S'] = h.S.values; z['lfv'] = h.lfv.values
                    if m == 'A': print(z[['pl_name', 'P', 'm', 'e', 'G', 'p', 'Pfit', 'mfit', 'S', 'lfv', 'found']].round(2).to_string(index=False))
                z.to_parquet(D + f'known2_{m}_{nm}.parquet')
