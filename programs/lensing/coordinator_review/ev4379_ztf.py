"""ZTF tail of 4379409552792501376 with the archive's own colour term (PS1 mag = mag + clrcoeff * (g-r)), night by night offsets from neighbours, against the forecast as a function of piE."""
import json, glob, numpy as np, pandas as pd
S = 4379409552792501376; D = f'data/lensing/auto/{S}/'; L = []
for fn in glob.glob(D + 'ztf_*.json'):
    sid = int(fn.split('_')[-1][:-5])
    for k, v in json.load(open(fn)).items():
        d = pd.DataFrame(v['lc'])
        if len(d) > 20: d['sid'] = sid; d['s'] = v['meta']['fieldid'] * 100 + v['meta']['rcid']; d['f'] = v['meta']['filter']; L.append(d)
d = pd.concat(L); d['T'] = 2000 + (d.mjd + 2400000.5 - 2451545) / 365.25 - 2017.5
md = d.groupby(['sid', 'f']).mag.median().unstack(); gr = (md.zg - md.zr); d['gr'] = d.sid.map(gr); print('g-r star %.3f, neighbours %.2f to %.2f (median %.2f)' % (gr[S], gr.drop(S).min(), gr.drop(S).max(), gr.drop(S).median())); print(d.groupby('f').clrcoeff.describe()[['mean', 'std', 'min', 'max']].round(4).to_string())
B = [(.65, .8), (.8, .95), (.95, 1.1), (1.1, 1.3), (1.5, 1.9), (1.9, 2.4), (2.4, 3.4), (3.4, 4.4), (4.4, 5.4), (5.4, 6.4), (6.4, 8)]
for lab, corr in (('raw', 0), ('colour term', 1)):
    d['m'] = d.mag + corr * d.clrcoeff * d.gr
    for fi, h in d.groupby('f'):
        h = h.copy(); h['r'] = h.m - h.groupby(['sid', 's']).m.transform(lambda x: x[h.loc[x.index, 'T'] > 2.4].median() if (h.loc[x.index, 'T'] > 2.4).any() else np.nan) if False else np.nan
        base = h[h['T'] > 2.4].groupby(['sid', 's']).m.median().rename('b'); h = h.merge(base, left_on=['sid', 's'], right_index=True); h['r'] = 1e3 * (h.b - h.m); o = h[(h.sid != S) & h.gr.between(-.2, 1.2)]; zp = o.groupby(['s', 'mjd']).r.agg(['median', 'size']); m = h[h.sid == S].merge(zp[zp['size'] >= 8], left_on=['s', 'mjd'], right_index=True); m['q'] = m.r - m['median']
        print(lab, fi, ' '.join('%.2f:%+.1f+-%.1f(%d)' % (2017.5 + k['T'].mean(), k.q.median(), 1.25 * 1.48 * (k.q - k.q.median()).abs().median() / len(k) ** .5, len(k)) for k in (m[(m['T'] >= lo) & (m['T'] < hi)] for lo, hi in B) if len(k) > 2))
