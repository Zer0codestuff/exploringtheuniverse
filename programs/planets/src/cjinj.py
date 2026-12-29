"""Injections for the cold Jupiter rate, with the jerk test. cjinj.py box|leak n  (SMP=fgk). Parts in data/planets/cj, resumes."""
from ucdblind import *; import glob
D = 'data/planets/cj/'
def jerk(st): t, th = st.b.t.values, st.b.th.values; return ext(st, np.column_stack([f(th) * t ** k for k in (2, 3) for f in (np.sin, np.cos)]))
def light(m, M):      # photocentre factor for a companion of mass m [Msun] beside a main sequence star M: 1 for dark ones
    l = (m / M) ** 4.5 if m > .075 else 0.; q = m / M; return (q / (1 + q) - l / (1 + l)) / (q / (1 + q))
def ij(a):
    s, r, b, nk, md = a; rng = np.random.default_rng(int(s) % 2 ** 31 + (11 if md == 'box' else 12)); o = []; b = b.reset_index(drop=True); M = r.M; L = dict(box=(200, 8000, .7, 40), leak=(3000, 2e5, 1, 600))[md]
    for _ in range(nk):
        P = np.exp(rng.uniform(*np.log(L[:2]))); m = np.exp(rng.uniform(*np.log(L[2:]))); mm = min(m * MJS, M); e = min(rng.beta(.87, 3.03), .85) if m < 13 else rng.uniform(0, .85); inc = np.arccos(rng.uniform(-1, 1)); aa = light(mm, M) * mm / (M + mm) * ((M + mm) * (P / 365.25) ** 2) ** (1 / 3) * r.plx
        x = dict(sid=s, G=r.G, plx=r.plx, M=M, P=P, m=mm / MJS, e=e, a=aa)
        try:
            q = b.copy(); q['w'] = b.w + orb(b, P, e, aa, inc, *rng.uniform(0, 2 * np.pi, 2), rng.uniform()); st = ustar(s, q, r, floor=FL, clip=7.); S = st.pg()[1][0]; i = S.argmax(); x.update(n=st.n, S=S[i])
            if S[i] > 20: f = st.orbit(365.25 / F[i]); x.update(Pf=f['P'], mf=mass(f['a'], f['plx'], f['P'], M) / MJS, ef=f['e'], Sacc=acc(st).pg()[1][0].max(), Sj=jerk(st).pg()[1][0].max(), rr=np.sqrt((f['r'] ** 2).mean()) / np.median(st.e0))
        except Exception as ex: x['err'] = repr(ex)[:60]
        o.append(x)
    return o
if __name__ == '__main__':
    md, n = sys.argv[1], int(sys.argv[2]); lim = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    t = pd.read_parquet(TR).drop_duplicates(['sid', 'tid']); g = cat(); b_ = pd.read_parquet(O + SMP + '_b.parquet'); ok = set(b_[b_.S.notna() & (b_.lfv > -2) & (b_.rms1 < 2.2 * b_.se) & (b_.n >= 22)].sid)
    P_ = sorted(glob.glob(D + md + '_*.parquet')); done = set().union(*[set(pd.read_parquet(p, columns=['sid']).sid) for p in P_]) if P_ else set(); k = len(P_)
    J = [(s, g.loc[s], b, n, md) for s, b in t.groupby('sid') if s in g.index and s in ok and s not in done]; np.random.default_rng(2).shuffle(J); J = J[:lim] if lim else J; print(md, 'stars', len(J), 'done before', len(done), flush=True); B = []; ns = 0
    def save():
        global B, k
        if B: f = D + f'{md}_{k:04d}.parquet'; pd.DataFrame(B).to_parquet(f + '.tmp'); os.rename(f + '.tmp', f); k += 1; B = []
    with Pool(int(os.environ.get('NP', 3))) as p:
        for x in p.imap_unordered(ij, J, chunksize=2):
            B += x; ns += 1
            if ns % 100 == 0: save(); print(ns, flush=True)
    save(); print('DONE', md)
