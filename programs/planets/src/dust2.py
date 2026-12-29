"""Audit, point 2: age limit from lithium for other temperatures (EAGLES, Jeffries et al. 2023, their formula and scatter) -> out/dust2.txt"""
import numpy as np; from scipy.stats import norm; out = open('programs/planets/out/dust2.txt', 'w')
def say(*a): print(*a, flush=True); print(*a, file=out, flush=True)
def ew(T, a):
    x = np.log10(T) - 3.524; A = 291.3 - 20687 * x * x / 2 / 3.524; B = .111 + 164.7 * x * x / 2 / 3.524; C = 7.131 + (4.04 if x > 0 else -6.44) * x; u = (a - C) / B; m = A * (1 - np.tanh(u)); f = .079 + (.219 * np.exp(-(a - 8) ** 2 / .08) if 3.62325 < np.log10(T) < 3.716 else 0); return m, np.hypot(84.3 / np.exp(.47 * (a - 6)) + 1.8, f * (A / B) / np.cosh(u) ** 2)
ages = np.linspace(6, 10.1, 800)
for li, e in ((50, 40), (55, 52), (90, 45)):
    say('measured lithium %d +- %d milliangstrom' % (li, e))
    for T in (3900, 4000, 4100, 4200, 4210, 4300, 4400, 4500):
        M = np.array([ew(T, a) for a in ages]); s = np.hypot(M[:, 1], e); z = (M[:, 0] - li) / s; one = 10 ** (ages[np.where(z > 1.645)[0].max()] - 6) if (z > 1.645).any() else 0; z2 = 10 ** (ages[np.where(z > 1.96)[0].max()] - 6) if (z > 1.96).any() else 0; like = np.exp(-.5 * ((M[:, 0] - li) / s) ** 2) / s; w1 = np.cumsum(like) / like.sum(); w2 = np.cumsum(like * 10 ** ages) / (like * 10 ** ages).sum(); q = [ew(T, np.log10(t * 1e6)) for t in (10, 20, 30, 40)]
        say('  T %d: lithium at 10, 20, 30, 40 Myr %s; older than (one-sided 95%%) %.0f Myr, (97.5%%) %.0f; Bayes 95%% lower limit, flat in log age %.0f, flat in age %.0f' % (T, ', '.join('%.0f+-%.0f' % v for v in q), one, z2, 10 ** (ages[np.searchsorted(w1, .05)] - 6), 10 ** (ages[np.searchsorted(w2, .05)] - 6)))
