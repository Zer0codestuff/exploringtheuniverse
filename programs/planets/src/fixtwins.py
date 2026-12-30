"""Repairs nodes/gaia-brown-dwarf-planets-are-twins: repaired chance value of every injection (nullfix.py), only searchable stars in the denominator, known velocity giants as a check"""
import os, pandas as pd, numpy as np; N = 'nodes/gaia-brown-dwarf-planets-are-twins/'; O = 'programs/planets/out/'; D = 'data/planets/cj/'
def add(f, col, val):
    L = open(f).read().rstrip('\n').split('\n'); assert len(L) == len(val) + 1 and col not in L[0].split(','); open(f + '.tmp', 'w').write('\n'.join([L[0] + ',' + col] + [l + ',' + ('' if v != v else '%.3g' % v) for l, v in zip(L[1:], val)]) + '\n'); os.rename(f + '.tmp', f)
J = pd.read_csv(N + 'data/injections.csv', low_memory=False); T = pd.read_csv(N + 'data/stars.csv', low_memory=False)
if 'log10_fap_visit' not in J:
    v = np.full(len(J), np.nan)
    for nm, sm in (('ultracool', 'ucd'), ('fgk', 'fgk')):
        I = pd.read_parquet(O + sm + '_inj.parquet').reset_index(drop=True); f = pd.read_parquet(D + f'fix_{sm}.parquet'); f = f[~f.bad.astype(bool)].set_index('k'); I['lf'] = f.lfn.reindex(I.index); I['did'] = I.index.isin(f.index); w = np.where(J['sample'] == nm)[0]; i = I[I.sid.isin(set(J.source_id.values[w]))]; assert len(i) == len(w) and (i.sid.values == J.source_id.values[w]).all() and np.allclose(i.P, J.true_period.values[w], rtol=1e-3); print(nm, len(i), 'repeated', i.did.mean()); assert i.did.mean() > .99; v[w] = np.where(i.lf.notna(), i.lf.clip(-99), np.where(i.did, 0, np.nan))      # 0: fails another cut, chance not computed
    add(N + 'data/injections.csv', 'log10_fap_visit', v)
m = T['sample'] == 'm_dwarf'
if T.log10_fap_visit[m].isna().any():
    s = pd.read_csv('nodes/giants-around-smallest-stars/data/sample.csv').set_index('source_id').log10_fap; L = open(N + 'data/stars.csv').read().rstrip('\n').split('\n'); k = L[0].split(',').index('log10_fap_visit'); import csv, io; o = [L[0]]
    for l, q, i in zip(L[1:], m, T.source_id):
        if q: c = next(csv.reader([l])); assert c[k] == ''; c[k] = '%g' % s[i]; b = io.StringIO(); csv.writer(b, lineterminator='').writerow(c); l = b.getvalue()
        o.append(l)
    open(N + 'data/stars.csv.tmp', 'w').write('\n'.join(o) + '\n'); os.rename(N + 'data/stars.csv.tmp', N + 'data/stars.csv')
k = pd.read_parquet(D + 'known2_A_twins.parquet').assign(mass_type='m sin i')[['sid', 'pl_name', 'P', 'm', 'mass_type', 'p']].rename(columns=dict(sid='source_id', pl_name='planet', P='period_published', m='mass_published', p='chance_found')); B = 'known2_B_twins.parquet'; k['chance_found_equal_noise'] = k.source_id.map(pd.read_parquet(D + B).set_index('sid').p) if os.path.exists(D + B) else np.nan; k.to_csv(N + 'data/known_giants.csv', index=False, float_format='%.5g')
v = open(N + 'verify.py').read()
def r(a, b):
    global v; assert v.count(a) == 1, (v.count(a), a); v = v.replace(a, b)
if 'quiet=True' not in v:
    r("Z = T[T['sample'] != 'm_dwarf'].set_index('source_id'); J['log10_fap_visit'] = lf(J.S, J.source_id.map(Z.null_loc), J.source_id.map(Z.null_scale))", "J.loc[(J['sample'] != 'm_dwarf') & J.log10_fap_visit.isna(), 'log10_fap_visit'] = 0.      # chance of an injected signal, from sign flips of the epochs WITH the companion inside, exactly as for the stars")
    r("def rate(samples, lo, hi, m0, m1, keep_bright=False, slope=-.3, **k):", "def rate(samples, lo, hi, m0, m1, keep_bright=False, slope=-.3, quiet=True, **k):\n    # quiet: only stars where a companion could be seen count: no other signal (log10_fap_visit > -2, as for the injections) or the companion itself. quiet=False: every star, a lower limit")
    r("n = int(f(s).sum()); good", "h = f(s); s = s[h | (s.log10_fap_visit > -2)] if quiet else s; n = int(h.sum()); good")
    r("c = np.array([((i.S > 22) & (i.S_acc > 15))[k == j].mean()", "c = np.array([((i.S > 22) & (i.S_acc > 15) & (i.log10_fap_visit < -3))[k == j].mean()")
    a = v.index("; x = [rate(*U, m, 13, Sc=14, Sa=10) for m in (1, 3)]"); b = v.index("\n", a); v = v[:a] + v[b:]
    r("    U = (('ultracool',), .02, .2); x = rate(", """    print('   divided by every star of the sample (lower limits), 1 to 13 M_J: ' + ', '.join('%s %.2f%%' % (lab, rate(*B, 1, 13, quiet=False)['med']) for lab, B in (('all ultracool', (('ultracool',), .02, .2)), *zip(('0.13-0.2', '0.2-0.35', '0.35-0.66', '0.66-0.85', '0.85-1.12'), BINS[2:]))))
    t_ = T[T.colour_tested & ~T.too_bright]; print('   stars with another signal: ' + ', '.join('%s %.2f to %.2f Msun %.0f%%' % (b[0][0], b[1], b[2], 100 * (t_.log10_fap_visit[t_['sample'].isin(b[0]) & (t_.host_mass > b[1]) & (t_.host_mass <= b[2])] <= -2).mean()) for b in BINS))
    c_ = pd.read_csv(f'{H}/known_giants.csv').merge(T[T['sample'] == 'fgk'], on='source_id').sort_values('chance_found', ascending=False).drop_duplicates('source_id'); c_['found'] = cut(c_) & c_.companion_mass.between(1, 13); p_ = c_.chance_found; q_ = c_[c_.found | (c_.log10_fap_visit > -2)]; print('   known velocity giants around stars of 0.66 to 1.12 Msun: found %d of %d, expected from injections %.1f +- %.1f; into stars as noisy as the host %.1f' % (c_.found.sum(), len(c_), p_.sum(), np.sqrt((p_ * (1 - p_)).sum()), c_.chance_found_equal_noise.sum()))
    for z in c_.itertuples(): print('     %-14s published %6.1f d, %5.2f M_J (%s), chance %.2f; strongest signal %7.0f d, %6.2f M_J, S %5.1f, log10 chance %6.1f  %s' % (z.planet, z.period_published, z.mass_published, z.mass_type, z.chance_found, z.period, z.companion_mass, z.S, z.log10_fap_visit, 'FOUND' if z.found else 'missed'))
    U = (('ultracool',), .02, .2); x = rate(""")
    r("(T['sample'] == 'ultracool').sum() / sum(w)", "((T['sample'] == 'ultracool') & ((T.log10_fap_visit > -2) | T.source_id.isin(G.source_id))).sum() / sum(w)")
    r("def trend(m0, m1, B=BINS, extra=0):", "def trend(m0, m1, B=BINS, extra=0, **kw):"); r("r = [rate(*b, m0, m1) for b in B]; r[0]", "r = [rate(*b, m0, m1, **kw) for b in B]; r[0]")
    r("    for m in ((1, 13), (3, 13)):\n        a, b, c =", "    print('   exponent if every star counts, 1 to 13 M_J: %.2f [95%%: %.2f, %.2f]' % tuple(trend(1, 13, quiet=False)[0][[2, 0, 4]]))\n    for m in ((1, 13), (3, 13)):\n        a, b, c =")
    open(N + 'verify.py', 'w').write(v)
