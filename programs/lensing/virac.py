"""VIRAC2 Ks light curve of 6054502667204629760 against the Gaia-fitted lens, with ensemble correction from neighbours."""
import numpy as np, pandas as pd, sys
sys.path[:0] = ['programs/lensing', '.', 'programs/allsky']
d = pd.read_csv('data/lensing/virac/lc.csv'); d = d[(d['filter'] == 'Ks') & (d.phot_flag == 0)]; d['t'] = (d.mjdobs - 57936.375) / 365.25; T0 = 16059644002315
z = np.load('data/lensing/blind_6054502667204629760.npz'); p = z['phot']
def shape(t): u2 = ((t - p[0]) / np.exp(p[1])) ** 2 + p[2] ** 2; return 2500 * np.log10((u2 + 2) / np.sqrt(u2 * (u2 + 4)))
g = d.groupby('sourceid').mag; d['r'] = -1e3 * (d.mag - g.transform('median')); sc = d.groupby('sourceid').r.apply(lambda x: 1.4826 * np.median(np.abs(x))); print(len(sc), 'stars; scatter mmag', sc.round(1).describe()[['min', '50%', 'max']].to_dict(), 'target', round(sc[T0], 1))
ref = sc[(sc < 20) & (sc.index != T0)].index; e = d[d.sourceid.isin(ref)].groupby('catid').r.agg(['median', 'size']); d = d.join(e, on='catid'); d['c'] = d.r - d['median'].where(d['size'] >= 8, 0)
def an(s):
    x = d[d.sourceid == s]; y = x.c.values - np.median(x.c); t = x.t.values; q = np.abs(y) < 5 * 1.4826 * np.median(np.abs(y)); y, t = y[q], t[q]; n = np.floor(t * 365.25); N = np.unique(n); Y = np.array([y[n == k].mean() for k in N]); T = np.array([t[n == k].mean() for k in N]); sg = 1.4826 * np.median(np.abs(Y - np.median(Y))); S = shape(T); S = S - S.mean(); a = (S * (Y - Y.mean())).sum() / (S * S).sum(); return a, sg / np.sqrt((S * S).sum()), T, Y, sg
a, ea, T, Y, sg = an(T0); print('nights', len(T), 'nightly scatter %.1f mmag' % sg, 'epochs in event (predicted > 3 mmag):', (shape(T) > 3).sum(), 'near peak >10:', (shape(T) > 10).sum()); print('amplitude relative to the Gaia bump %.2f +- %.2f' % (a, ea))
for i in np.where(shape(T) > 2)[0]: print('%.3f %+.1f model %.1f' % (T[i], Y[i], shape(T[i])))
A = [an(s)[0] for s in ref]; print('same fit on neighbours: std %.2f' % np.std(A)); h = np.histogram(T, np.arange(-7.5, 1.6, .5)); print(dict(zip(h[1].round(1).tolist(), h[0].tolist())))
