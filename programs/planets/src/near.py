"""Planet mass limits for the nearest stars with clean single-star or single-orbit residuals: 400 injections each, a 0.3 to 3 au, 1 Earth mass to 3 M_J. -> out/near_inj.parquet, out/near.csv"""
import sys; sys.path.insert(0, 'programs/planets/src'); from occ import *
def three(a):
    s, r, b, nk, M = a; rng = np.random.default_rng(int(s) % 2 ** 31 + 5); o = []; b = b.reset_index(drop=True)
    for _ in range(nk):
        sep = np.exp(rng.uniform(np.log(.3), np.log(3))); m = np.exp(rng.uniform(np.log(1), np.log(1000))); e = min(rng.beta(.87, 3.03), .85); inc = np.arccos(rng.uniform(-1, 1)); mu = m * ME; P = 365.25 * np.sqrt(sep ** 3 / (M + mu)); aa = mu / (M + mu) * sep * r.plx; q = b.copy(); q['w'] = b.w + orb(b, P, e, aa, inc, *rng.uniform(0, 2 * np.pi, 2), rng.uniform())
        try: st = star(s, q, r); _, S, _ = st.pg(); i = S[0].argmax(); o.append((s, r['name'], r.G, r.plx, M, P, sep, m, S[0, i], sacc(st, i) if S[0, i] > 15 else np.nan))
        except Exception: pass
    return o
if __name__ == '__main__':
    cat = pd.read_parquet(O + 'cat.parquet'); b = pd.read_parquet(O + 'b10.parquet'); k = pd.read_parquet(O + 'b25k.parquet').drop_duplicates('sid'); x = pd.concat([k, b[~b.sid.isin(k.sid)]]).sort_values('plx', ascending=False); x = x[(x.plx > 165) & (x.S < 22) & (x.rms1 < 2.4 * x.se) & (x.n >= 40)]; G = []
    for f in ('tr25f.parquet', 'tr25m.parquet', 'tr10.parquet', 'trwd.parquet'):
        d = pd.read_parquet(O + f, filters=[('sid', 'in', x.sid.tolist())]).drop_duplicates(['sid', 'tid']); G += [(s, cat.loc[s], q, 400, float(x[x.sid == s].M.iloc[0])) for s, q in d.groupby('sid') if s not in {g[0] for g in G}]
    print('stars', len(G), flush=True)
    with Pool(int(os.environ.get('NP', 3))) as p: R = [z for l in p.imap_unordered(three, G, chunksize=1) for z in l]
    R = pd.DataFrame(R, columns='sid name G plx M P sep m S Sacc'.split()); R.to_parquet(O + 'near_inj.parquet'); out = []; g = np.geomspace(2, 900, 120)
    for s, q in R.groupby('sid'):
        o = dict(sid=s, name=q['name'].iloc[0], d=1e3 / q.plx.iloc[0], M=q.M.iloc[0])
        for lab, lo, hi in (('0.3-1', .3, 1), ('1-3', 1, 3)):
            z = q[q.sep.between(lo, hi)]; c = np.array([np.average(((z.S > 22) & (z.Sacc > 15)), weights=np.exp(-.5 * (np.log(z.m / v) / .25) ** 2)) for v in g]); c = np.maximum.accumulate(c); o['m50_' + lab], o['m90_' + lab] = [g[np.argmax(c >= t)] if (c >= t).any() else np.nan for t in (.5, .9)]
        out.append(o)
    out = pd.DataFrame(out).sort_values('d').merge(x[['sid', 'S', 'P', 'm', 'lfap']], on='sid'); out.to_csv(O + 'near.csv', index=False); print(out.round(2).to_string())
