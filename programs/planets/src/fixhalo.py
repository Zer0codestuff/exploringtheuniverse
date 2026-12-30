"""Repairs nodes/halo-stars-substellar-companions: repeated injections with the chance test on the injected epochs (nullfix.py halo), only searchable stars in the denominator"""
import os, pandas as pd, numpy as np; N = 'nodes/halo-stars-substellar-companions/'; O = 'programs/planets/out/'; B = 'data/planets/cj/bak/halo-stars-substellar-companions/data/injections.csv.gz'
s = pd.read_csv(N + 'data/stars.csv.gz').set_index('source_id'); J = pd.read_csv(B); I = pd.read_parquet(O + 'halo_inj.parquet').reset_index(drop=True); I = I[I.sid.isin(s.index)]; assert len(I) == len(J) and (I.sid.values == J.source_id.values).all()
f = pd.read_parquet('data/planets/cj/fix_halo.parquet'); f = f[~f.bad.astype(bool)].set_index('k'); assert f.same.mean() > .999; did = I.index.isin(f.index); J['log10_fap_visit'] = f.lfn.reindex(I.index).clip(-99).round(2).values; J.loc[did & J.log10_fap_visit.isna(), 'log10_fap_visit'] = 0; J = J[did]; J.to_csv(N + 'data/injections.csv.gz.tmp', index=False, compression='gzip'); os.rename(N + 'data/injections.csv.gz.tmp', N + 'data/injections.csv.gz'); print('injections', len(J), 'stars', J.source_id.nunique(), J.source_id.map(s.group).value_counts().to_dict())
v = open(N + 'verify.py').read()
def r(a, b):
    global v; assert v.count(a) == 1, (v.count(a), a); v = v.replace(a, b)
if 'QUIET' not in v:
    r("J['found'] = (J.S > 22) & (J.S_acc > 15);", "J['found'] = (J.S > 22) & (J.S_acc > 15) & (J.log10_fap_visit < -3);")
    r("spectra.csv.gz: 14 principal", "log10_fap_visit = chance of the signal from sign flips by visit, for injections made on the\nepochs WITH the companion inside, exactly as for the stars (0 if another cut already fails). spectra.csv.gz: 14 principal")
    r("def rate(ids, inj, lo, hi, l, w=None):", "QUIET = lambda ids: int((S.log10_fap_visit.reindex(ids) > -2).sum())      # stars without another signal, the only ones in which a companion can be seen (and in which companions were injected)\ndef rate(ids, inj, lo, hi, l, w=None, every=False):")
    r("completeness = injections found inside the box over injections made inside it", "completeness = injections found inside the box over injections made inside it; stars counted: quiet ones and hosts of the companions (every=True: all, a lower limit)")
    r("return 100 * rng.gamma(k + .5) / (len(ids) * C), C,", "return 100 * rng.gamma(k + .5) / ((len(ids) if every else QUIET(ids) + len(l)) * C), C,")
    r("    n_, k_ = sum(", """    print('   stars without another signal: ' + ', '.join('%s %d of %d (%.1f%%)' % (c, QUIET(T[c]), len(T[c]), 100 * QUIET(T[c]) / len(T[c])) for c in G3))
    for lo, hi in BOX: print('   %d to %d, divided by every star of the sample (lower limits): ' % (lo, hi) + ', '.join('%s %.2f%%' % (c, np.median(R['images+spectrum', c, lo][0]) * (QUIET(T[c]) + sum(t[2] for t in tab if t[0] == c and t[1] == f'{lo}-{hi}')) / len(T[c])) for c in G3))
    n_, k_ = sum(""")
    open(N + 'verify.py', 'w').write(v)
