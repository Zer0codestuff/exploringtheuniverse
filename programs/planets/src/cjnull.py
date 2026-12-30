"""The chance test done on the injected data themselves, exactly as in the search: visits of the residuals WITH the planet are sign flipped. cjnull.py box|leak|real nflips. Same seeds as cjinj.py and cjreal.py."""
from ucdblind import *; import glob; from cjinj import light; from types import SimpleNamespace
D = 'data/planets/cj/'
def null(st, s, n):
    res = st.fit()[2]; mod = st.y0 - res; d = st.b.t.values * 365.25; o = np.argsort(d); g = np.zeros(len(d), int); g[o] = np.r_[0, np.cumsum(np.diff(d[o]) > 1.)]; nv = g.max() + 1; rng = np.random.default_rng(int(s) % 2 ** 32)
    Z = np.concatenate([st.pg(np.array([mod + res * rng.choice([-1, 1], nv)[g] for _ in range(50)]))[1].max(1) for _ in range(n // 50)]); be = Z.std() * np.sqrt(6) / np.pi; return Z.mean() - .5772 * be, be
def one2(a):
    s, r, b, X, md, n = a; b = b.reset_index(drop=True); M = r.M; o = []; rng = np.random.default_rng(int(s) % 2 ** 31 + (11 if md == 'box' else 12)); L = dict(box=(200, 8000, .7, 40), leak=(3000, 2e5, 1, 600))[md]
    for x in X:
        P = np.exp(rng.uniform(*np.log(L[:2]))); m = np.exp(rng.uniform(*np.log(L[2:]))); mm = min(m * MJS, M); e = min(rng.beta(.87, 3.03), .85) if m < 13 else rng.uniform(0, .85); inc = np.arccos(rng.uniform(-1, 1)); aa = light(mm, M) * mm / (M + mm) * ((M + mm) * (P / 365.25) ** 2) ** (1 / 3) * r.plx; w1, w2, ph = *rng.uniform(0, 2 * np.pi, 2), rng.uniform()
        assert abs(P / x['P'] - 1) < 1e-9
        if not (x['S'] > 22 and x['Sacc'] > 15 and x['rr'] < 2.2 and 100 <= x['Pf'] <= 3000 and 1 <= x['mf'] <= 20): o.append(dict(k=x['k'], mu2=np.nan, be2=np.nan)); continue
        q = b.copy(); q['w'] = b.w + orb(b, P, e, aa, inc, w1, w2, ph); st = ustar(s, q, r, floor=FL, clip=7.); S = st.pg()[1][0].max(); mu, be = null(st, s, n); o.append(dict(k=x['k'], mu2=mu, be2=be, S2=S))
    return o
def real2(a):
    i, r, J, n = a; o = []; rng = np.random.default_rng(int(i) + 77)
    for s, g, b in J:
        b = b.reset_index(drop=True); M = r.M
        if r.pl_bmassprov != 'Mass': inc = np.arccos(rng.uniform(-1, 1)); m = r.pl_bmassj / np.sin(inc)
        else: inc = np.arccos(rng.uniform(-1, 1)); m = r.pl_bmassj
        e = r.pl_orbeccen if np.isfinite(r.pl_orbeccen) else .2; mm = m * MJS; aa = mm / (M + mm) * ((M + mm) * (r.pl_orbper / 365.25) ** 2) ** (1 / 3) * r.plx; q = b.copy(); q['w'] = b.w + orb(b, r.pl_orbper, e, aa, inc, *rng.uniform(0, 2 * np.pi, 2), rng.uniform())
        st = ustar(s, q, g, floor=FL, clip=7.); S = st.pg()[1][0].max(); x = dict(i=i, sid=s, m2=m, S2=S)
        if S > 22: x['mu2'], x['be2'] = null(st, s, n)
        o.append(x)
    return o
if __name__ == '__main__':
    md, n = sys.argv[1], int(sys.argv[2]); t = pd.read_parquet(TR).drop_duplicates(['sid', 'tid']); T = dict(list(t.groupby('sid'))); g = cat(); out = D + f'null_{md}.parquet'
    if md == 'real':
        z = pd.read_parquet(D + 'real.parquet'); b_ = pd.read_parquet(O + 'fgk_b.parquet', columns=['sid', 'S', 'rms1', 'se', 'n', 'lfv', 'G']).drop_duplicates('sid').set_index('sid'); us = b_.S.notna() & (b_.rms1 < 2.2 * b_.se) & (b_.n >= 22); q = b_[us & (b_.lfv > -2)]; q = q[q.index.isin(T.keys())]; J = []
        for i, r in enumerate(z.itertuples()): d = abs(q.G - r.G) / .4 + abs(np.log(q.n / r.nt)) / .15; J.append((i, SimpleNamespace(**{k: getattr(r, k) for k in ('M', 'plx', 'pl_bmassprov', 'pl_bmassj', 'pl_orbeccen', 'pl_orbper')}), [(s, g.loc[s], T[s]) for s in d.nsmallest(40).index], n))
        f = real2
    else:
        d = pd.concat([pd.read_parquet(p) for p in sorted(glob.glob(D + md + '_0*.parquet'))], ignore_index=True); d['k'] = range(len(d)); J = [(s, g.loc[s], T[s], x[['k', 'P', 'S', 'Sacc', 'rr', 'Pf', 'mf']].to_dict('records'), md, n) for s, x in d.groupby('sid', sort=False)]; f = one2
    print(md, len(J), flush=True); R = []; h = 0; pt = D + f'null_{md}_part.parquet'; dn = pd.read_parquet(pt) if os.path.exists(pt) else pd.DataFrame()
    if len(dn): key = 'i' if md == 'real' else 'k'; ok = set(dn[key]); J = [j for j in J if (j[0] if md == 'real' else j[3][0]['k']) not in ok]; R = dn.to_dict('records'); print('left', len(J), flush=True)
    with Pool(int(os.environ.get('NP', 1))) as p:
        for x in p.imap_unordered(f, J, chunksize=1):
            R += x; h += 1
            if h % (10 if md == 'real' else 150) == 0: pd.DataFrame(R).to_parquet(pt + '.tmp'); os.rename(pt + '.tmp', pt); print(h, flush=True)
    pd.DataFrame(R).to_parquet(out + '.tmp'); os.rename(out + '.tmp', out); print('DONE', md)
