"""the light comes from one hot white dwarf, but the orbit from it plus a second hidden body of mass c: dark, or a white dwarf not older than the system"""
src = open('programs/planets/src/hwages.py').read(); src = src[:src.index("for g in (0, 'ONe'")]; exec(src)
def lnp(p, c, lc, G=0):
    m, l, mw, lw, ebv, hu, zu, zw, dm, hm = p
    if not (.4 < m < TOP[G] and .4 < mw < 1.33 and 0 <= ebv < .08 and 3.75 < l < 4.75 and 3.75 < lw < 4.75): return -1e6
    a, w = L.wd(GR[G], m, l), L.wd(GR[0], mw, lw); D = 5 * np.log10(100 / PLX) + dm
    if not np.isfinite(a['W2'] + w['W2']): return -1e6
    if lc is not None: b = L.wd(GR[0], c, lc); a = {k: L.add(a[k], b[k]) for k in a}
    A_ = {k: v + D + L.KX.get(k, 0) * ebv for k, v in a.items()}; W = {k: v + D + L.KX.get(k, 0) * ebv for k, v in w.items()}; M = dict(hu=L.add(A_['u'], hu), hU=L.add(A_['U'], hu) + zu, hW2=A_['W2'] + zw, wu=W['u'], wg=W['g'], wG=W['G'], wBP=W['BP'], wRP=W['RP'], wU=W['U'] + zu, wW2=W['W2'] + zw, sN=L.add(A_['NUV'], W['NUV']), sF=L.add(A_['FUV'], W['FUV']))
    o = -.5 * sum(((M[k] - v) / e) ** 2 for k, v, e in OBS) - .5 * ((L.pull(m + c, M1 * hm, 10 ** (-.4 * (a['G'] - MG))) - A) / EA) ** 2; return o - .5 * ((hu - 20.35) / .35) ** 2 - .5 * (zu / .1) ** 2 - .5 * (zw / .15) ** 2 - .5 * (dm / (2.17 * EP / PLX)) ** 2 - ebv / .02 - .5 * ((hm - 1) / .035) ** 2
def best(c, lc, G):
    z = min((minimize(lambda p: -lnp(p, c, lc, G), [m, l, .83, 4.146, .015, 20.3, 0, 0, 0, 1.], method='Nelder-Mead', options=dict(maxiter=5000, maxfev=5000)) for m, l in ((1.2, 4.35), (.95, 4.28), (.75, 4.2))), key=lambda z: z.fun); return -z.fun, z.x
TC = np.linspace(3.75, 4.5, 400)
for G in (0, 'ONe'):
    print('hot star models', G); print('  c    dark: lnL  hot mass  T    | white dwarf younger than 0.95 Gyr: coolest T, lnL, hot mass')
    for c in (0, .05, .1, .15, .2, .3, .4, .45, .5, .6, .7, .8):
        l0, x0 = best(c, None, G); t = ''
        if c >= .45: ag = np.array([10 ** L.wd(GR[0], c, q)['age'] / 1e9 for q in TC]); lc = TC[np.nanargmax(np.where(ag < .95, ag, -1))]; l1, x1 = best(c, lc, G); t = '%.0f  %.1f  %.2f' % (10 ** lc, l1, x1[0])
        print('  %.2f  %.1f  %.2f  %.0f  | %s' % (c, l0, x0[0], 10 ** x0[1], t), flush=True)
