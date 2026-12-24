"""Goal H: smallest light of normal companions. M_G(mass, [M/H]) = Mamajek relation + difference of MIST isochrones (3 Gyr, main sequence). least(A, M1, MGtot, mh) -> smallest light share of one star and of any two stars that give the wobble A (Msun^(1/3)) within 6%, host mass free within 10%"""
import sys, re, glob, os; sys.path[:0] = ['programs/planets/src']; import numpy as np; from bdfore import dark; from scipy.interpolate import PchipInterpolator as PI
def table():                                                       # bdfore.MG ends at 1.06 Msun; here A0 to L0
    L = open('data/planets/bd/eem.txt').read().split('\n'); h = [l for l in L if l.startswith('#SpT')][0].split(); R = {}
    for l in L:
        if re.match(r'^(A\d|F\d|G\d|K\d|M\d|L\d)\S*V ', l):
            d = dict(zip(h[1:], l.split()[1:]))
            try: m, G = float(d['Msun']), float(d['M_G']); R.setdefault(m, G) if m >= .078 else None
            except (KeyError, ValueError): pass
    m = np.array(sorted(R)); G = np.array([R[x] for x in m]); k = np.r_[True, G[1:] < np.minimum.accumulate(G)[:-1]]; return PI(m[k], G[k]), m[k].max()
MG, MMAX = table()
F = sorted(glob.glob('data/planets/iso/x/*/*.iso.cmd')); FE = []; T = []; ms = np.geomspace(.1, 1.3, 120)
for f in F:
    fe = re.search(r'feh_([mp])([\d.]+)', f); fe = float(fe[2]) * (-1 if fe[1] == 'm' else 1); c = None; R = []
    for l in open(f):
        if l.startswith('# EEP'): c = l[1:].split()
        elif not l.startswith('#') and l.strip():
            p = l.split()
            if abs(float(p[1]) - 9.5) < .01: R.append([float(p[c.index('initial_mass')]), float(p[c.index('Gaia_G_EDR3' if 'Gaia_G_EDR3' in c else [x for x in c if x.startswith('Gaia_G')][0])]), float(p[0])])
    R = np.array(R); R = R[(R[:, 2] < 454)]; FE.append(fe); T.append(np.interp(ms, R[:, 0], R[:, 1], left=np.nan, right=np.nan))
o = np.argsort(FE); FE = np.array(FE)[o]; T = np.array(T)[o]; i0 = np.argmin(abs(FE)); D = T - T[i0]
for i in range(len(D)): k = np.isfinite(D[i]); D[i] = np.interp(np.arange(len(ms)), np.flatnonzero(k), D[i][k]) if k.any() else 0
def mg(m, fe=0.):
    fe = np.clip(fe, FE[0], FE[-1]); j = np.clip(np.searchsorted(FE, fe) - 1, 0, len(FE) - 2); w = (fe - FE[j]) / (FE[j + 1] - FE[j]); d = D[j] * (1 - w) + D[j + 1] * w; m = np.asarray(m, float); return MG(np.clip(m, .08, 1.9)) + np.interp(np.clip(m, .1, 1.3), ms, d)
g = np.geomspace(.08, 1.9, 110)
def least(A, M1, MGt, fe=0., tol=.06):
    l = 10 ** (-.4 * (mg(g, fe) - MGt)); a, b = np.meshgrid(g, g); la, lb = np.meshgrid(l, l); f2 = la + lb; M2 = a + b; o1, o2 = np.nan, np.nan; b1 = b2 = None
    for h in np.linspace(.9, 1.1, 9) * M1:
        w = (g / (h + g) - l) * (h + g) ** (1 / 3); k = (abs(w / A - 1) < tol) & (l < .9)
        if k.any() and not l[k].min() > (o1 if o1 == o1 else 9): i = np.flatnonzero(k)[l[k].argmin()]; o1, b1 = l[i], g[i]
        w = (M2 / (h + M2) - f2) * (h + M2) ** (1 / 3); k = (abs(w / A - 1) < tol) & (f2 < .9)
        if k.any() and not f2[k].min() > (o2 if o2 == o2 else 9): i = np.unravel_index(np.where(k, f2, 9).argmin(), k.shape); o2, b2 = f2[i], (a[i], b[i])
    return o1, b1, o2, b2
def hidden(u, MGt, fe=0.):                                         # heaviest single star with less light than u
    l = 10 ** (-.4 * (mg(g, fe) - MGt)); k = l < u; return g[k].max() if k.any() else 0.
if __name__ == '__main__':
    print('[M/H]', FE); [print(m, 'M_G', np.round([mg(m, f) for f in (-2, -1, -.5, 0, .5)], 2)) for m in (.1, .2, .4, .6, .8, 1., 1.2)]; print(least(.62, .9, 5.3)); print(least(.62, .9, 5.3, -1)); print(least(.70, .4, 9.)); print(least(.92, .2, 10.63, -1))
def m2f(A, M1, f): lo, hi = .001, 1e6; F_ = lambda m: (m / (M1 + m) - f) * (M1 + m) ** (1 / 3) - A; return __import__('scipy.optimize', fromlist=['brentq']).brentq(F_, lo, hi)
def least3(A, M1, MGt, fe=0., tol=.06, wd=np.linspace(.5, .75, 11)):   # ordinary white dwarf + star
    l = 10 ** (-.4 * (mg(g, fe) - MGt)); o = np.nan
    for h in np.linspace(.9, 1.1, 9) * M1:
        for c in wd: w = ((c + g) / (h + c + g) - l) * (h + c + g) ** (1 / 3); k = (abs(w / A - 1) < tol) & (l < .9); o = np.nanmin([o, l[k].min()]) if k.any() else o
    return o
def compact(A, M1, MGt, u, fe=0.):                                 # smallest compact mass if a hidden star may give the light u
    l = 10 ** (-.4 * (mg(g, fe) - MGt)); k = (l < u) & (l < .9); return min([m2f(A, M1, 0.)] + [m2f(A, M1, a) - b for a, b in zip(l[k], g[k])])
