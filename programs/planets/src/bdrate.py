"""Occurrence of 5 to 80 M_J (if dark) companions between 1 and 5 au around eclipsing binaries (SMP=eb) and matched single stars (ebc): same pipeline, same cuts, isotropic injections with 1/P-uniform in ln m, ln a.
EB candidates are labelled by eclipse timing: lum (light-travel amplitude above the dark prediction by > 3 sigma and > 1.8 times), dark (consistent with 1 and error below 0.5 of the prediction, or confirmed), open (no usable timing)."""
import sys; sys.path.insert(0, 'programs/planets/src'); import numpy as np, pandas as pd; from etvfit import load, amp, AUS; from scipy.stats import gamma
O = 'programs/planets/out/'; MJ = 9.5458e-4; BM = [(5, 13), (13, 40), (40, 80), (80, 150)]
def au(d, m='m', P='P'): return (d.M + d[m] * MJ) ** (1 / 3) * (d[P] / 365.25) ** (2 / 3)
def lab(r):
    if r.sid == 4653000064764423040: return 'dark'
    x = load(r.sid)
    if x is None: return 'open'
    x = x[~x.src.eq('qlp') | (x.sec < 100)]; A0 = r.a / r.plx * AUS * np.sin(np.radians(r.inc)); q = amp(x, r.P, .03 * r.P, quad=len(x) > 10)
    if not np.isfinite(q['eA']): return 'open'
    if q['A'] > 1.8 * A0 and (q['A'] - A0) / q['eA'] > 3 and q['eA'] < 300: return 'lum'
    return 'dark?' if q['eA'] < .5 * A0 and abs(q['A'] - A0) < 2.5 * q['eA'] else 'open'
def ci(n, N): return [gamma.ppf(p, n + a) / N * 100 for p, a in ((.16, .5), (.5, .5), (.84, .5), (.95, .5))]
R = {}
for s in ('eb', 'ebc'):
    b = pd.read_parquet(O + s + '_b.parquet'); b = b[b.err.isna()] if 'err' in b else b; i = pd.read_parquet(O + s + '_inj.parquet'); i['au'] = au(i); i['det'] = (i.S > 22) & (i.Sacc > 15) & i.mf.notna(); b['au'] = au(b); d = b[(b.S > 22) & (b.S_acc > 15) & (b.lfv < -3) & b.au.between(1, 5) & (b.P < 3000)].copy()
    n0 = len(b); print(s, 'stars', n0, 'injected on', i.sid.nunique(), 'median host mass %.2f' % b.M.median()); d['lab'] = [lab(r) if s == 'eb' and r.m < 150 else '' for r in d.itertuples()]; R[s] = (d, i, n0)
    for lo, hi in BM + [(5, 80), (13, 80)]:
        k = i[i.au.between(1, 5) & i.m.between(lo, hi)]; e = k.det.mean(); q = d[d.m.between(lo, hi)]; c = q.lab.value_counts().to_dict() if s == 'eb' else {}; N = n0 * e; print('  %3d to %3d M_J: complete %.2f, found %3d %s rate %% (16,50,84,95) %s' % (lo, hi, e, len(q), c, np.round(ci(len(q), N), 2)), ('without luminous %s' % np.round(ci(len(q) - c.get('lum', 0), N), 2)) if s == 'eb' else '')
d = R['eb'][0]; d[d.m < 80][['sid', 'G', 'plx', 'M', 'P', 'e', 'inc', 'm', 'S', 'lab']].sort_values('m').round(2).to_csv(O + 'bdrate_eb.csv', index=False); print(d[d.m < 80][['sid', 'G', 'M', 'P', 'inc', 'm', 'lab']].sort_values('m').round(2).to_string())
# mass-ratio matched comparison
for lo, hi in ((.005, .02), (.02, .05), (.05, .1)):
    for s in R: dd, i, n0 = R[s]; k = i[i.au.between(1, 5) & (i.m * MJ / i.M).between(lo, hi)]; q = dd[(dd.m * MJ / dd.M).between(lo, hi)]; print('mass ratio %.3f to %.3f %s complete %.2f found %d (lum %d) rate %s' % (lo, hi, s, k.det.mean(), len(q), (q.lab == 'lum').sum(), np.round(ci(len(q), n0 * k.det.mean()), 2)))
# single stars in the EB mass range
dd, i, n0 = R['ebc']; b = pd.read_parquet(O + 'ebc_b.parquet')
for lo, hi in ((.3, .8), (.8, 1.2), (1.2, 3.)): k = i[i.au.between(1, 5) & i.m.between(13, 80) & i.M.between(lo, hi)]; n = b.M.between(lo, hi).sum(); q = dd[dd.m.between(13, 80) & dd.M.between(lo, hi)]; print('single stars %.1f to %.1f Msun: %d stars, complete %.2f, 13 to 80 M_J found %d, rate %s' % (lo, hi, n, k.det.mean(), len(q), np.round(ci(len(q), n * k.det.mean()), 2)))
dd, i, n0 = R['eb']; b = pd.read_parquet(O + 'eb_b.parquet')
for lo, hi in ((.3, 1.2), (1.2, 2.), (2., 5.)): k = i[i.au.between(1, 5) & i.m.between(13, 80) & i.M.between(lo, hi)]; n = b.M.between(lo, hi).sum(); q = dd[dd.m.between(13, 80) & dd.M.between(lo, hi)]; print('eclipsing pairs %.1f to %.1f Msun: %d, complete %.2f, found %d (lum %d), rate %s' % (lo, hi, n, k.det.mean(), len(q), (q.lab == 'lum').sum(), np.round(ci(len(q), n * k.det.mean()), 2)))
