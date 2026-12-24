"""Goal H: light share of every heavy companion by a direct second-star fit (method of bdshare.py) with bright quiet comparison stars added; own and DR4 orbit; the comparison stars themselves as targets; injections of the light that a normal companion needs.
usage: NP=2 hvshare2.py targets | null      -> out/hvs_targets.csv, out/hvs_null.csv"""
import os, sys; MODE = sys.argv[1]; os.environ['CLIST'] = 'win_hx'; src = open('programs/planets/src/bdshare.py').read(); src = src[:src.rindex("if __name__")]; exec(compile(src, 'bdshare', 'exec'))
Q = pd.read_parquet('data/planets/hv/quiet.parquet').source_id; cw.RD += [d for d in (load(int(s)) for s in Q if os.path.exists(f'{W}/{s}.npz')) if len(d['t']) > 60]; D4 = pd.read_csv(O + 'win_hd.csv').set_index('source_id'); LX = cw.L
def orbit(r): return dict(P=r.period, e=r.eccentricity, ph=r.ph, ti=np.array([r.TA, r.TB, r.TF, r.TG]) / r.semi_major_axis * r.sep, sep=r.sep, a=r.semi_major_axis)
P_ = lambda o, e: -proj(o, e['t'], e['th'])
def measure(d, o, skip=None, need=None, boot=200, full=True):
    fl = np.median(d['A']); near = [i for i in np.argsort(abs(np.log(FL_ / fl))) if i != skip][:60]; f = share(d, P_(o, d), boot); z = np.array([share(PD[i], P_(o, PD[i])) for i in near]); g = dict(flux=fl, f=f[0], ef=f[1], nt=f[2], med=np.median(z), sc=(np.quantile(z, .84) - np.quantile(z, .16)) / 2, zmin=z.min(), zmax=z.max(), dfl=abs(np.log(FL_[near] / fl)).max())
    for ft in [.1] + ([need] if need and np.isfinite(need) and need < .6 else []):
        h = []
        for i in near[:10 if full else 5]: D_ = dict(PD[i]); of = P_(o, D_); D_['y'] = (1 - ft) * D_['y'] + ft * D_['A'][:, None] * val(D_['K'], D_['x'] - D_['x0'][:, None] - of[:, None]); D_['q'], D_['eq'], D_['c2'] = moments(D_); h.append(share(D_, of) - z[near.index(i)])
        g['inj0.1' if ft == .1 else 'injneed'] = np.median(h)
    s = g['inj0.1'] / .1; g['scale'] = s; g['F'] = (g['f'] - g['med']) / s; g['eF'] = np.hypot(g['ef'], g['sc']) / s; g['Fmax'] = (g['zmax'] - g['med']) / s; return g
def tgt(a):
    s, k = a; r = (LX if k == 'own' else D4).loc[s]
    try: d = prep(s)
    except Exception as e: return dict(source_id=s, orbit=k, err=repr(e)[:80])
    if len(d['t']) < 100: return dict(source_id=s, orbit=k, err='few windows after the cuts: %d' % len(d['t']))
    try: o = orbit(r); g = measure(d, o); g['f_opp'] = share(d, -P_(o, d)); g['f_ph'] = share(d, P_(dict(o, ph=o['ph'] + .5), d)); return dict(source_id=s, orbit=k, sep=r.sep, **g)
    except Exception as e: return dict(source_id=s, orbit=k, err=repr(e)[:80])
def nul(a):                                                        # comparison star i on the orbit of target s, its own neighbours as null
    i, s = a; o = orbit(LX.loc[s]); g = measure(PD[i], o, skip=i, boot=60, full=False); return dict(ref=int(PD[i]['sid'][0]), source_id=s, sep=o['sep'], **g)
if __name__ == '__main__':
    t0 = time.time(); NPR = int(os.environ.get('NP', 2))
    with Pool(NPR) as p: RV = p.map(cw._v, range(len(cw.RD)), chunksize=8)
    k = [i for i, v in enumerate(RV) if len(v[0]) > 20]; bl.CM = bl.common([RV[i][0] for i in k]); cw.RD = [cw.RD[i] for i in k]
    with Pool(NPR) as p: PD = p.map(prep, cw.RD, chunksize=8)
    k = [i for i, d in enumerate(PD) if len(d['t']) > 150]; PD = [PD[i] for i in k]; cw.RD = None; FL_ = np.array([np.median(d['A']) for d in PD]); T = [int(s) for s in LX.index if os.path.exists(f'{W}/{s}.npz')]; print(len(PD), 'comparison stars, flux deciles', np.quantile(FL_, np.linspace(0, 1, 11)).round(0), len(T), 'targets', f'{time.time() - t0:.0f}s', flush=True)
    if MODE == 'targets':
        J = [(s, 'own') for s in T] + [(s, 'DR4') for s in T if s in D4.index]
        with Pool(NPR) as p: R = pd.DataFrame(list(p.imap_unordered(tgt, J, chunksize=2)))
        R.to_csv(O + 'hvs_targets.csv', index=False)
    else:
        rng = np.random.default_rng(5); J = []
        for s in T:                                                # three comparison stars per target, drawn among the 60 nearest in flux
            try: fl = np.median(load(s)['A'])
            except Exception: continue
            near = np.argsort(abs(np.log(FL_ / fl)))[:60]; J += [(int(i), s) for i in rng.choice(near, 3, replace=False)]
        with Pool(NPR) as p: R = pd.DataFrame(list(p.imap_unordered(nul, J, chunksize=2)))
        R.to_csv(O + 'hvs_null.csv', index=False)
    print('HVS DONE', len(R), f'{time.time() - t0:.0f}s')
