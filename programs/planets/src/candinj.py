"""Injected pairs: how often would the image test call a real pair "single"? For every candidate called single, a second star is put into the raw windows of a quiet star of the same flux, on the candidate's own track, with light share and separation
drawn from the family of coeval pairs that gives the observed wobble (law of light drawn too); then the same measurement and verdict. -> out/candinj.csv      usage: NP=2 candinj.py fit"""
import sys; sys.path[:0] = ['programs/planets/src']; import candwin as cw; from candwin import *; import candeval as ce
E = pd.read_parquet(O + 'candfinal.parquet')
def inj(s):
    r = cw.L.loc[s]; o = orbit(r); w = E.loc[s]; rng = np.random.default_rng(int(s) % 2 ** 32); near = np.argsort(abs(np.log(cw.RFL / w.flux)))[:61]; i = near[rng.integers(5, 61)]; n = ce.LAWS[rng.integers(3)]; f, d, sc, p = ce.FAM[n]; g = p * np.exp(-.5 * ((d * sc - w.a / w.sep) / np.hypot(np.hypot(w.semi_major_axis_error, .05 * w.a) / w.sep, .004)) ** 2)
    if not g.sum() > 0: return dict(source_id=s, law=n)
    j = rng.choice(len(g), p=g / g.sum()); D_ = cw.RD[i]; a = slope(visits(D_, (f[j], sc[j] * proj(o, D_['t'], D_['th']))), o); return dict(source_id=s, law=n, f=f[j], scale=sc[j], ff=a[0], eff=a[1], ref=int(D_['sid'][0]))
if __name__ == '__main__':
    NPR = int(os.environ.get('NP', 2))
    with Pool(NPR) as p: RV = p.map(cw._v, range(len(cw.RD)), chunksize=8)
    for d, r in zip(cw.RD, RV): d['x0'], d['A'] = r[1], r[2]
    k = [i for i, v in enumerate(RV) if len(v[0]) > 20]; cw.RD = [cw.RD[i] for i in k]; cw.RFL = np.array([np.median(d['A']) for d in cw.RD]); T = [int(s) for s in E.index[E.verdict == 'single']]; print(len(T), flush=True)
    with Pool(NPR) as p: R = pd.DataFrame(list(p.imap_unordered(inj, T, chunksize=4)))
    R.to_csv(O + 'candinj.csv', index=False); R = R[R.ff.notna()].set_index('source_id'); w = E.loc[R.index].copy(); w['x'] = R.ff - w.med; w['s'] = np.hypot(1.3 * R.eff, w.sc); A = np.array([z[0] for z in ce.lnlr(w.x.values, w.s.values, w)]); lo, hi = A.min(0), A.max(0); q = (w.orbit_ok == 'yes') & (w.mp < 13)
    for lab, m in (('all single', q | True), ('pass everything', q)): print(lab, m.sum(), 'injected pairs called pair', (lo[m] > 3).sum(), 'undecided', ((lo[m] <= 3) & (hi[m] >= -3)).sum(), 'SINGLE', (hi[m] < -3).sum())
    x = w[(hi < -3)]; print(x.assign(f=R.f, x=x.x)[['phot_g_mean_mag', 'sep', 'a', 'f', 'x', 's', 'xT', 'equal', 'orbit_ok', 'mp']].round(3).to_string()); print('INJ DONE')
