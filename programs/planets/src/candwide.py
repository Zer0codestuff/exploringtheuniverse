"""Wide tracks (assumed separation above 70 mas): the quadratic width law fails when the two images are further apart than the image width, so the test uses the misfit of the one-star image model instead. For each candidate, second stars of light share f
are put into the raw windows of 20 quiet stars of the same flux on the candidate's track; T = mean ln(misfit) over windows with an along-scan distance above 60 mas minus the same below 35 mas. Gives the largest f that the star's own T allows (95%) and whether a coeval pair (family of
candeval.py) is excluded. -> out/candwide.csv     usage: NP=2 candwide.py fit"""
import sys; sys.path[:0] = ['programs/planets/src']; import candwin as cw; from candwin import *; import candeval as ce
E = pd.read_parquet(O + 'candfinal.parquet'); E = E[E.sep > 70]; FG = np.array([.01, .02, .04, .07, .12, .2, .3, .5]); NR = 20
def T(d, u, inj=None, far=60.):                                    # misfit far from the centre against the misfit where both images would fall together: a star whose colour does not suit the image model cancels
    c = np.log(moments(d, inj)[2]); ok = np.isfinite(c); k = (abs(u) > far) & ok; j = (abs(u) < 35) & ok; return c[k].mean() - c[j].mean() if min(k.sum(), j.sum()) >= 20 else np.nan
def scale(f, k): q = f / (1 - f); return ((1 - f) ** (1 / 4.5) * (1 + q) / k) ** (1 / 3)
def one(s):
    try: d = load(s); r = cw.L.loc[s]; o = orbit(r); w = E.loc[s]
    except Exception as e: return dict(source_id=s, err=repr(e)[:80])
    k = 1.75 if w.m1 > .6 else 1.9; moments(d); rng = np.random.default_rng(int(s) % 2 ** 32); near = np.argsort(abs(np.log(cw.RFL / np.median(d['A']))))[:NR]; g = dict(source_id=s, sep=o['sep'], n=len(d['t']))
    U = proj(o, d['t'], d['th']); g['Tstar'] = T(d, U); Tr = []; TF = {f: [] for f in FG}; TP_ = []; P0 = []
    for i in near:
        D_ = cw.RD[i]; u = proj(o, D_['t'], D_['th']); Tr.append(T(D_, u))
        for f in FG: TF[f].append(T(D_, u, (f, scale(f, k) * u)))
        n = ce.LAWS[rng.integers(3)]; f, dd, sc, p = ce.FAM[n]; q = p * np.exp(-.5 * ((dd * sc - w.a / w.sep) / np.hypot(np.hypot(np.nan_to_num(w.semi_major_axis_error), .05 * w.a) / w.sep, .004)) ** 2)
        if q.sum() > 0: j = rng.choice(len(q), p=q / q.sum()); TP_.append(T(D_, u, (f[j], sc[j] * u)))
    g['Tblank'], g['sblank'] = np.nanmedian(Tr), np.nanstd(Tr); g['Tpair'], g['Tpairmin'], g['npair'] = (np.nanmedian(TP_), np.nanmin(TP_), len(TP_)) if TP_ else (np.nan, np.nan, 0)
    for f in FG: g[f'T{f}'], g[f'lo{f}'] = np.nanmedian(TF[f]), np.nanquantile(TF[f], .05)
    lo = np.array([g[f'lo{f}'] for f in FG]); ts = max(g['Tstar'], g['Tblank']); bad = np.where(~(lo > ts))[0]; g['spair'] = np.nanstd(TP_) if len(TP_) > 5 else np.nan; g['gap'] = (g['Tpair'] - g['Tstar']) / max(g['spair'], g['sblank']); g['wide'] = 'single' if g['gap'] > 3 and g['Tstar'] < g['Tpairmin'] and abs(g['Tstar'] - g['Tblank']) < 3 * g['sblank'] else ('pair' if g['Tstar'] - g['Tblank'] > 5 * g['sblank'] and abs(g['gap']) < 2 else 'undecided'); g['f_max'] = FG[bad[-1] + 1] if len(bad) and bad[-1] + 1 < len(FG) else (FG[0] if not len(bad) else np.nan); return g      # smallest share from which on every larger share is excluded
if __name__ == '__main__':
    NPR = int(os.environ.get('NP', 2))
    with Pool(NPR) as p: RV = p.map(cw._v, range(len(cw.RD)), chunksize=8)
    for d, r in zip(cw.RD, RV): d['x0'], d['A'] = r[1], r[2]
    k = [i for i, v in enumerate(RV) if len(v[0]) > 20]; cw.RD = [cw.RD[i] for i in k]; cw.RFL = np.array([np.median(d['A']) for d in cw.RD]); S = [int(s) for s in E.index]; print(len(S), flush=True)
    with Pool(NPR) as p: R = pd.DataFrame(list(p.imap_unordered(one, S)))
    R.to_csv(O + 'candwide.csv', index=False); R = R.set_index('source_id'); R = R.join(E[['phot_g_mean_mag', 'verdict', 'orbit_ok', 'pexo', 'known_system']]); print(R[['phot_g_mean_mag', 'sep', 'n', 'Tstar', 'Tblank', 'sblank', 'Tpair', 'Tpairmin', 'npair', 'gap', 'wide', 'f_max', 'verdict', 'orbit_ok', 'pexo', 'known_system']].sort_values('sep').round(2).to_string()); print('WIDE DONE')
