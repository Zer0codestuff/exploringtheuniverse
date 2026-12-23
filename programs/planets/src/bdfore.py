"""Goal B2 forecast: largest photocentre orbit that a normal (shining) companion can give, against total light M_G; counts of stars above it. No velocity, image or colour is used."""
import re, numpy as np, pandas as pd; from scipy.interpolate import PchipInterpolator as PI
def eem():
    L = open('data/planets/bd/eem.txt').read().split('\n'); h = [l for l in L if l.startswith('#SpT')][0].split(); R = []
    for l in L:
        if re.match(r'^(G\d|K\d|M\d|L\d)\S*V ', l):
            d = dict(zip(h[1:], l.split()[1:]))
            try: R.append([float(d[k]) if '...' not in d[k] else np.nan for k in ('Msun', 'M_G', 'M_Ks', 'Bp-Rp')])
            except (KeyError, ValueError): pass
    return pd.DataFrame(R, columns='m G K c'.split()).drop_duplicates()
E_ = eem(); q = E_[E_.m.notna()].sort_values('m').drop_duplicates('m'); q = q[q.m >= .078]; q = q[q.G.diff().fillna(-1) < 0]; MG = PI(q.m.values, q.G.values); q2 = E_[E_.m.notna()].sort_values('m').drop_duplicates('m'); q2 = q2[(q2.m >= .078)]; q2 = q2[q2.K.diff().fillna(-1) < 0]; MK = PI(q2.m.values, q2.K.values)
def dark(A, M1):                                                     # A = (a/plx)/P^(2/3) -> companion mass if it gives no light
    x = A * M1 ** (2 / 3)
    for _ in range(60): x = A * (M1 + x) ** (2 / 3)
    return x
def normal(M1, M2): b = 1 / (1 + 10 ** (.4 * (MG(M2) - MG(M1)))); return (M2 / (M1 + M2) - b) * (M1 + M2) ** (1 / 3), -2.5 * np.log10(10 ** (-.4 * MG(M1)) + 10 ** (-.4 * MG(M2)))   # A, total M_G
g1, g2 = np.meshgrid(np.geomspace(.081, 1.0, 700), np.geomspace(.079, 1.0, 700)); ok = g2 <= g1; A, T = normal(g1[ok], g2[ok]); GB = np.arange(6, 14.6, .1); AM = np.array([A[abs(T - g) < .06].max() for g in GB]); amax = lambda G: np.interp(G, GB, AM)
inv = PI(MG(np.linspace(.079, 1, 500))[::-1], np.linspace(.079, 1, 500)[::-1])
if __name__ == '__main__':
    print('total M_G | M1 if alone | largest dark mass a normal companion can mimic (M_J) | A of 75 M_J dark')
    for G in (8, 9, 10, 10.5, 11, 11.5, 12, 12.5, 13, 13.5, 14): m = float(inv(G)); print('%5.1f  %.3f  %6.1f  ratio of A for a dark pair of 2 x 60 M_J: %.2f, 2 x 75: %.2f' % (G, m, dark(amax(G), m) * 1047.6, *[(x / (m + x) ** (2 / 3)) / amax(G) for x in (.1145, .143)]))
