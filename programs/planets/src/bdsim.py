"""Goal B2, rule 4: how many NORMAL pairs pass the cut by scatter? Pairs with flat mass ratio, masses 0.08 to 0.6 Msun, common metallicity shift of M_G (0.2 mag), own scatter 0.08 mag in G and 0.05 in K, mass scatter 3%, orbit errors as observed. Brown dwarf pairs of 90 to 150 M_J injected the same way."""
import sys; sys.path.insert(0, 'programs/planets/src'); from bdcap import *; rng = np.random.default_rng(5)
def sim(n, sA, pair=None, sG=.2, sm=.03):
    m1 = np.exp(rng.uniform(np.log(.1), np.log(.55), n)); m2 = m1 * rng.uniform(.1, 1, n) if pair is None else rng.uniform(*pair, n) / 1047.6; ok = (m2 > .079) | (pair is not None); m1, m2 = m1[ok], m2[ok]; n = len(m1); z = rng.normal(0, sG, n); e = lambda s: rng.normal(0, s, n); K1 = K_m(m1 * (1 + e(sm))) + e(.05); G1 = G_K(K1) + z + e(.08)
    if pair is None: K2 = K_m((m2 * (1 + e(sm))).clip(.0752)) + e(.05); G2 = G_K(K2) + z + e(.08)
    else: K2 = np.full(n, 12.); G2 = np.full(n, 20.)
    b = 1 / (1 + 10 ** (.4 * (G2 - G1))); s = rng.choice(sA, n); A = (m2 / (m1 + m2) - b) * (m1 + m2) ** (1 / 3) * (1 + e(1.) * s); T = lambda a, c: -2.5 * np.log10(10 ** (-.4 * a) + 10 ** (-.4 * c)); K, G = T(K1, K2), T(G1, G2); u = pd.DataFrame(dict(MK=K, MG=G, A=np.abs(A), sA=s, m1=m1, m2=m2)); u['RK'] = u.A / capK(u.MK); u['RG'] = u.A / amax(u.MG); u['x'] = dark(u.A, mann(u.MK.clip(4.2, 10.9))) * 1047.6; u['nK'] = (u.RK - 1) / np.sqrt((u.RK * u.sA) ** 2 + .06 ** 2); return u[u.MG.between(9.5, 14) & u.MK.between(5.5, 9.4)]
cut = lambda u: (u.nK > 3) & (u.RK > 1.15) & (u.RG > 1.1) & u.x.between(80, 160)
if __name__ == '__main__':
    sA = 1 / np.exp(rng.uniform(np.log(10), np.log(100), 5000))
    for g in (.2, .3): u = sim(400000, sA, sG=g); n = u.RK.between(.85, 1.); print('normal, G scatter %.1f: pass %d of %d; per star with R_K 0.85 to 1: %.2e; R_K > 1.1: %.2e > 1.15: %.2e > 1.2: %.2e' % (g, cut(u).sum(), len(u), cut(u).sum() / n.sum(), *[(u.RK > y).sum() / n.sum() for y in (1.1, 1.15, 1.2)]))
    for a in ((90, 110), (110, 130), (130, 150)): v = sim(60000, sA, a); print('brown dwarf pair', a, 'found %.2f;' % cut(v).mean(), 'by M_K', v.groupby(pd.cut(v.MK, [5.5, 6, 6.5, 7, 7.5, 8, 9.4])).apply(lambda q: cut(q).mean()).round(2).tolist())
