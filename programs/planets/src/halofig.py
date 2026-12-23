"""Figure of nodes/halo-stars-substellar-companions"""
import sys; N = 'nodes/halo-stars-substellar-companions/'; sys.path.insert(0, N); sys.argv = ['x', '--rates']; src = open(N + 'verify.py').read(); src = src[:src.index("    print('6. BORN")]; __file__ = N + 'verify.py'; exec(src)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; A, B, K = '#2a5caa', '#c8553d', '.55'
fig, ax = plt.subplots(1, 2, figsize=(11.4, 4.5)); a = ax[0]; x = {c: np.median(fe[c]) for c in G3}
for m, c_, dx, lab in ((5, A, -.015, '5 to 25 Jupiter masses'), (25, B, .015, '25 to 80 Jupiter masses')):
    for c in G3: p = np.percentile(R['images+spectrum', c, m][0], [50, 16, 84]); a.errorbar(x[c] + dx, p[0], [[p[0] - p[1]], [p[2] - p[0]]], fmt='o' if m == 5 else 's', color=c_, ms=7, lw=1.5, label=lab if c == 'halo' else None)
z = np.linspace(-1.15, .1, 50); t0 = np.median(R['images+spectrum', 'thin', 5][0]); a.plot(z, t0 * 10 ** (1.2 * (z - x['thin'])), color=A, lw=1.2, ls='--'); a.text(-.62, .1, 'giant planets of Sun-like\nstars, b = 1.2', fontsize=8.5, color=A)
for c, n in (('halo', 'halo'), ('thick', 'thick disc'), ('thin', 'thin disc')): a.text(x[c], 1.45, n, ha='center', fontsize=9, color='.35')
a.set(yscale='log', ylim=(.025, 1.9), xlim=(-1.2, .12), xlabel='Median metallicity of the stars, [Fe/H]', ylabel='Stars with a dark companion, 100 to 2500 days (%)'); a.set_yticks([.03, .1, .3, 1], ['0.03', '0.1', '0.3', '1']); a.legend(frameon=False, fontsize=8.5, loc='lower right')
a = ax[1]; e = np.linspace(-1, 3, 81)
for m, c_, lab in ((5, A, '5 to 25'), (25, B, '25 to 80')): a.hist(EX['images+spectrum', m], e, density=True, histtype='stepfilled', color=c_, alpha=.45, label=lab + ' Jupiter masses')
a.axvspan(1.2, 2., color='.9', zorder=0); a.text(1.6, 1.45, 'giant planets of\nSun-like stars', ha='center', fontsize=8.5, color='.35'); a.axvline(0, color='.6', lw=1, ls='--', zorder=0); a.text(-.42, 1.75, 'metals do\nnot matter', ha='right', fontsize=8.5, color='.35'); a.set(xlabel='Exponent b in rate ~ 10^(b [Fe/H])', ylabel='Probability density', xlim=(-1, 2.4), ylim=(0, 2.35)); a.legend(frameon=False, fontsize=8.5, loc='upper right')
for a in ax: a.spines[['top', 'right']].set_visible(False)
fig.tight_layout(); fig.savefig(N + 'figure1.png', dpi=150)
