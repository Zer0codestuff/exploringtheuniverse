"""Attack on the public first star: one heavy white dwarf against two ordinary ones, a neutron star or a red dwarf beside a hot one, with honest (enlarged) errors and every datum left out in turn. Uses the node's own data and model. -> out/hw1attack.txt"""
import sys, os; N = 'nodes/heavy-white-dwarf-beside-red-dwarf'; sys.path[:0] = [N]; sys.dont_write_bytecode = True; s = open(N + '/verify.py').read(); a = s.index("print('1b. MOTION"); b_ = s.index("A, EA = f['A']"); c_ = s.index("print('3b. SPECTRA')"); d_ = s.index("print('4. MODELS')"); e_ = s.index("R1 = mcmc(110000"); exec(s[:a] + s[b_:c_] + s[d_:e_]); out = open('programs/planets/out/hw1attack.txt', 'w')
def say(*a): print(*a, flush=True); print(*a, file=out, flush=True)
ST = lambda m, l: [m, l, .83, 4.146, .015, 20.3, 0, 0, 0, 1.]
def best(starts, **k):
    z = min((minimize(lambda p: -max(lnl(p, **k), -1e6), ST(m, l), method='Nelder-Mead', options=dict(maxiter=8000, maxfev=8000, xatol=1e-4, fatol=1e-3)) for m, l in starts), key=lambda z: z.fun); z2 = minimize(lambda p: -max(lnl(p, **k), -1e6), z.x, method='Nelder-Mead', options=dict(maxiter=8000, maxfev=8000)); return -z2.fun, z2.x[0], 10 ** z2.x[1]
S1, S2 = ((1.28, 4.39), (1.15, 4.3), (.95, 4.25)), ((.55, 4.0), (.6, 4.15), (.7, 4.2), (.7, 4.05), (.9, 4.25))
base = list(OBS); big = {'hu': .08, 'hU': .10, 'hW2': .10, 'wu': .06, 'wg': .03, 'wG': .02, 'wBP': .03, 'wRP': .03, 'wU': .10, 'wW2': .10, 'sN': .15, 'sF': .15}; huge = {k: 2 * v for k, v in big.items()}
def row(nm): o = best(S1); t = best(S2, n=2); say('%-44s one %.1f (%.2f, %.0f K) | two equal %.1f (%.2f each, %.0f K) | difference %.1f' % (nm, *o, *t, o[0] - t[0])); return o
row('as published'); ea = EA
OBS = [(k, v, big[k]) for k, v, _ in base]; row('honest errors (0.06 to 0.15 mag)'); EA = .025; row('honest errors, orbit error x 2.6'); EA = ea
for k0 in ('hu', 'hU', 'hW2', 'sN', 'sF'): OBS = [(k, v, big[k]) for k, v, _ in base if k != k0]; row('honest errors, without ' + k0)
for nm, drop in (('without GALEX', ('sN', 'sF')), ('without Swift', ('hU', 'hW2', 'wU', 'wW2')), ('without Swift UVW2', ('hW2', 'wW2')), ('without SDSS u and Swift U', ('hu', 'hU', 'wu', 'wU'))): OBS = [(k, v, big[k]) for k, v, _ in base if k not in drop]; row('honest errors, ' + nm)
OBS = [(k, v, huge[k]) for k, v, _ in base]; row('errors twice as large again (0.12 to 0.30)')
OBS = [(k, v, big[k]) for k, v, _ in base]; EA = ea; o = best(S1); say('HONEST ERRORS, other companions of the hot star (ln L minus one white dwarf alone; mass of the hot star):')
for c, nm in ((.1, 'dark 0.10 (red or brown dwarf)'), (.2, 'dark 0.20 (red dwarf)'), (.3, 'dark 0.30'), (.4, 'dark 0.40'), (.6, 'dark 0.60'), (.8, 'dark 0.80'), (1.17, 'neutron star 1.17 (lightest known)'), (1.35, 'neutron star 1.35')): z = best(((1.2, 4.35), (.95, 4.28), (.7, 4.2), (.45, 4.1)), c=c); say('   %-38s %.1f, %.2f, %.0f K' % (nm, z[0] - o[0], *z[1:]))
for c in (.45, .6, .8): say('   white dwarf %.2f of any age: ' % c + '; '.join('%d K %.1f, %.2f' % (T, (lambda z: (z[0] - o[0], z[1]))(best(((1.2, 4.35), (.95, 4.28), (.7, 4.2)), c=c, lc=np.log10(T)))[0], best(((1.2, 4.35), (.95, 4.28), (.7, 4.2)), c=c, lc=np.log10(T))[1]) for T in (5800, 7000, 9000, 12000)))
R1 = mcmc(80000, orb=False); say('honest errors, light alone: mass %s, T %s' % (pc(R1[:, 0]), pc(10 ** R1[:, 1], '%.0f'))); R = mcmc(60000); say('honest errors, light and orbit: mass %s, T %s' % (pc(R[:, 0]), pc(10 ** R[:, 1], '%.0f'))); print('DONE')
