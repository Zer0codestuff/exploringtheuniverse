"""Audit, point 1: dust temperature, light and share with own filter integrals (control: colour corrections of Wright et al. 2010) -> out/dust4.txt"""
import numpy as np, requests, io, warnings; warnings.filterwarnings('ignore'); from astropy.io.votable import parse; from scipy.optimize import minimize; out = open('programs/planets/out/dust4.txt', 'w'); c = 2.99792458e14
def say(*a): print(*a, flush=True); print(*a, file=out, flush=True)
F = {}
for f in ('WISE/WISE.W3', 'WISE/WISE.W4', 'AKARI/IRC.L18W', 'IRAS/IRAS.25mu', 'IRAS/IRAS.60mu', 'IRAS/IRAS.100mu', 'IRAS/IRAS.12mu'):
    t = parse(io.BytesIO(requests.get('http://svo2.cab.inta-csic.es/theory/fps/fps.php', params=dict(ID=f), timeout=60).content)).get_first_table().array; F[f] = (np.array(t['Wavelength'], float) / 1e4, np.array(t['Transmission'], float))
L0 = {'WISE/WISE.W3': 11.5608, 'WISE/WISE.W4': 22.0883, 'AKARI/IRC.L18W': 18., 'IRAS/IRAS.25mu': 25., 'IRAS/IRAS.60mu': 60., 'IRAS/IRAS.100mu': 100., 'IRAS/IRAS.12mu': 12.}
bb = lambda l, T: (c / l) ** 3 / (np.exp(14387.77 / l / T) - 1)
def cat(f, S):
    """catalogue flux at L0 of a source S(l) [Jy]: photon counting for WISE (reference nu^-2) and AKARI (reference nu^-1), energy for IRAS (reference nu^-1)"""
    l, r = F[f]; n = c / l; w = r * (1 / n if 'IRAS' not in f else 1); ref = (l / L0[f]) ** (2 if 'WISE' in f else 1); I = lambda y: abs(np.trapezoid(y * w, n)); return I(S(l)) / I(ref)
for T, a, b in ((100, 2.6588, 1.0032), (141, 1.4002, .9852), (200, 1.0006, .9833), (283, .8791, .9865)): x = [cat(f, lambda l: bb(l, T)) / bb(L0[f], T) for f in ('WISE/WISE.W3', 'WISE/WISE.W4')]; say('CONTROL %d K: W3 %.3f (Wright %.3f), W4 %.3f (Wright %.3f)' % (T, x[0], a, x[1], b))
obs = {'WISE/WISE.W3': (31.674e3 * 10 ** (-.4 * 7.321), .04), 'WISE/WISE.W4': (8.363e3 * 10 ** (-.4 * 3.651), .06), 'AKARI/IRC.L18W': (146.2, .06), 'IRAS/IRAS.25mu': (356.5, .10), 'IRAS/IRAS.60mu': (182.4, .18)}; Kj = 666.7e3 * 10 ** (-.4 * (9.986 - .08)); star = lambda l: Kj * bb(l, 4200) / bb(2.159, 4200); D = 1000 / 9.7103 * 3.0857e16; say('star in mJy: W3 %.2f, W4 %.2f' % (cat('WISE/WISE.W3', star), cat('WISE/WISE.W4', star)))
def model(p, beta, two): A = np.exp(p[0]); T = p[1]; S = lambda l: A * bb(l, T) / bb(22, T) * (22 / l) ** beta; return (lambda l: S(l) + np.exp(p[2]) * bb(l, p[3]) / bb(22, p[3]) * (22 / l) ** beta) if two else S
def fit(beta, two=False, floor=0.):
    f = lambda p: 1e9 if p[1] < 30 or (two and (p[3] < 20 or p[3] > p[1])) else sum(((cat(k, lambda l: model(p, beta, two)(l) + star(l)) - v) / (v * np.hypot(e, floor))) ** 2 for k, (v, e) in obs.items()); z = min((minimize(f, p, method='Nelder-Mead', options=dict(maxiter=4000, maxfev=4000)) for p in (([5.7, 130], [5.5, 110]) if not two else ([5.6, 150, 4.5, 60], [5.6, 140, 5, 90], [4, 200, 5.6, 100]))), key=lambda z: z.fun); l = np.geomspace(2, 2000, 3000); S = model(z.x, beta, two)(l) * 1e-29; return z.x, z.fun, abs(np.trapezoid(S, c / l)) * 4 * np.pi * D ** 2 / 3.828e26
for two in (False, True):
    for b in (0, 1, 2): x, chi, L = fit(b, two); say('%s beta %d: T %s K, chi2 %.1f for %d data; dust %.4f suns; share for a star of 0.09, 0.10, 0.11, 0.12 suns: %s%%' % ('two temperatures,' if two else 'one temperature,', b, ', '.join('%.0f' % q for q in x[1::2]), chi, len(obs), L, ', '.join('%.1f' % (100 * L / s) for s in (.09, .10, .11, .12))))
# star: M_Ks and bolometric correction of the K band by temperature (Pecaut and Mamajek 2013, updated table of the authors)
t = [l.split() for l in requests.get('https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt', timeout=60).text.split('\n')]; h = next(l for l in t if l and l[0] == '#SpT'); R = [dict(zip(h, l)) for l in t if len(l) == len(h) and l[0] in ('K4V', 'K5V', 'K5.5V', 'K6V', 'K6.5V', 'K7V', 'K8V', 'K9V', 'M0V', 'M0.5V')]
o = dict(V=13.62, G=12.978, bprp=1.7526, J=10.896, H=10.179, K=9.986); mk = o['K'] + 5 * np.log10(9.7103 / 100)
for r in R:
    try: te, bv, vk, jh, hk, br, bc = (float(r[k]) for k in ('Teff', 'BCv', 'V-Ks', 'J-H', 'H-Ks', 'Bp-Rp', 'BCv')); av1 = (o['bprp'] - br) / .40; av2 = (o['V'] - o['K'] - vk) / .885; av3 = (o['J'] - o['K'] - jh - hk) / .165; av = np.median([av1, av2, av3]); MK = mk - .115 * av; say('%s %d K: A_V from BP-RP %.2f, V-Ks %.2f, J-Ks %.2f; M_Ks %.2f (main sequence %s); light %.3f suns (main sequence 10^%s)' % (r['#SpT'], te, av1, av2, av3, MK, r.get('M_Ks'), 10 ** (-.4 * (MK + vk + bc - 4.74)), r.get('logL')))
    except Exception as e: say(r.get('#SpT'), repr(e)[:80])
