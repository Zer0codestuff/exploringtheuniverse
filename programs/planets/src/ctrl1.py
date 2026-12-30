"""Is the null of the search the same as the null of nullfix.py? Recompute it on the REAL epochs of the known hosts and compare mu, beta, S"""
from ucdblind import *; from cjnull import null; D = 'data/planets/cj/'
n = pd.read_parquet(D + 'knownfgk.parquet').drop_duplicates('sid'); b = pd.read_parquet(O + 'fgk_b.parquet').drop_duplicates('sid').set_index('sid'); g = cat(); t = pd.read_parquet(TR).drop_duplicates(['sid', 'tid']); T = dict(list(t[t.sid.isin(n.sid)].groupby('sid'))); R = []
for x in n.itertuples():
    q = T[x.sid].reset_index(drop=True); st = ustar(x.sid, q, g.loc[x.sid], floor=FL, clip=7.); S = st.pg()[1][0].max(); mu, be = null(st, x.sid, 200); o = b.loc[x.sid]; l = lambda S, m, c: np.log10(max(-np.expm1(-np.exp(-(S - m) / c)), 1e-99)); R.append((x.pl_name, x.p, o.S, S, len(q), o.n, o.mu, mu, o.beta, be, l(o.S, o.mu, o.beta), l(S, mu, be)))
R = pd.DataFrame(R, columns='name p S_search S_now n n_search mu_search mu_now be_search be_now lf_search lf_now'.split()); R.to_parquet(D + 'ctrl1.parquet'); print(R.round(2).to_string())
I = pd.read_parquet(D + 'knownfgk_inj.parquet'); print(I.groupby('i').agg(S=('S', 'median'), lf=('lf', 'median'), Sacc=('Sacc', 'median'), rr=('rr', 'median'), Pf=('Pf', 'median'), mf=('mf', 'median')).join(pd.read_parquet(D + 'knownfgk.parquet')[['pl_name', 'pl_orbper', 'pl_bmassj', 'pl_orbeccen', 'p']]).round(2).to_string())
