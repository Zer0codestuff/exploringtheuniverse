"""Can the possible extra body next to the hot star of 312030271703261440 stay dark? A red dwarf there adds light in Ks, G and r - i; a white dwarf glows. -> out/hw1dark.txt"""
import sys; s = open('programs/planets/src/hw1attack.py').read(); s = s[:s.index("row('as published')")].replace('hw1attack.txt', 'hw1dark.txt'); exec(s); OBS = [(k, v, big[k]) for k, v, _ in base]
CK = [-.642, -.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4]; mk = lambda K: 10 ** sum(z * (K - 7.5) ** i for i, z in enumerate(CK)); KG = np.linspace(5, 10.5, 600); MKG = mk(KG); kof = lambda m: np.interp(-m, -MKG, KG); GK = lambda K: 3.62 + .4 * (K - 6.13)      # Mann et al. 2019; colour G - Ks of red dwarfs, tied to the host
FK = 10 ** (-.4 * MK); o = best(S1); say('one white dwarf alone %.1f, %.2f' % o[:2]); pull0 = L.pull
for c in (.08, .1, .15, .2, .25, .3, .35):
    K = kof(c); r_ = FK - 10 ** (-.4 * K)
    if r_ <= 0: say('red dwarf %.2f: brighter in Ks than the whole system' % c); continue
    KH = -2.5 * np.log10(r_); mh = mk(KH); gc, gh = 10 ** (-.4 * (K + GK(K))), 10 ** (-.4 * (KH + GK(KH))); sh = gc / (gc + gh) * .93
    L.pull = lambda m, m1, f: pull0(m, m1, f + sh); z = best(((1.3, 4.4), (1.2, 4.35), (1., 4.28)), c=c, m1=mh); L.pull = pull0; say('red dwarf %.2f beside the hot star: %.0f%% of Ks, %.0f%% of G; host then %.2f; ln L %.1f against one alone; hot star %.2f' % (c, 100 * 10 ** (-.4 * K) / FK, 100 * sh, mh, z[0] - o[0], z[1]))
print('DONE')
