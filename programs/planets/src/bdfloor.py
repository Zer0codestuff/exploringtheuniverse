"""B2: the band between the heaviest look of one normal companion (cap) and the lightest look of a pair of stars (floor)."""
import sys; sys.path.insert(0, 'programs/planets/src'); from bdcap import *
ML = .0785; KS, GS = float(K_m(ML)), float(G_K(min(float(K_m(ML)), 10.55)))
def floor(MKt):                                                      # host + two stars of 0.0785 (more mass adds more pull than light until the light wins: scan)
    best = 9.
    for a in np.geomspace(ML, .25, 60):
        for b in (ML, a):
            k = [float(K_m(a)), float(K_m(b))]; r = 10 ** (-.4 * MKt) - sum(10 ** (-.4 * q) for q in k)
            if r <= 10 ** (-.4 * 10.5): continue
            K1 = -2.5 * np.log10(r); m1 = mann(K1)
            if m1 < a: continue
            g = 10 ** (-.4 * np.array([G_K(K1), G_K(min(k[0], 10.55)), G_K(min(k[1], 10.55))])); m2 = a + b; A = (m2 / (m1 + m2) - g[1:].sum() / g.sum()) * (m1 + m2) ** (1 / 3); best = min(best, A) if a < .12 else best
    return best
FL = np.array([floor(k) for k in KG]); flK = lambda K: np.interp(K, KG, FL)
if __name__ == '__main__':
    print('M at limit: M_K %.2f M_G %.2f' % (KS, GS))
    for k in (6, 6.5, 7, 7.5, 8, 8.5, 9): print('M_K %.1f M1 %.3f cap %.0f M_J, floor of star pairs %.0f M_J' % (k, mann(k), dark(capK(k), mann(k)) * 1047.6, dark(flK(k), mann(k)) * 1047.6))
    u = pd.read_parquet('data/planets/bd/cap.parquet'); p = pd.read_parquet('data/planets/orb/prob.parquet'); u['pf'] = p.pf.reindex(u.index); s = u[u.MK.between(6, 9.2) & u.MG.between(9.5, 14) & (u.ph_qual.str[2] == 'A') & ~(u.pf <= .8) & ~(u.period.between(330, 400)) & ~(u.period.between(1500, 2000) & (u.sig < 40) & ~(u.strict == True))].copy(); s['f'] = np.log(s.A / capK(s.MK)) / np.log(flK(s.MK) / capK(s.MK)); s['fs'] = s.f   # 0 at the cap, 1 at the floor
    print('position between cap (0) and floor (1), sig > 20'); q = s[s.sig > 20]; print(pd.crosstab(pd.cut(q.MK, [6, 6.5, 7, 7.5, 8, 8.5, 9.2]), pd.cut(q.f, [-9, -.4, -.2, 0, .2, .4, .6, .8, 1, 1.2, 1.4, 1.7, 2.5, 9])).to_string())
    s.to_parquet('data/planets/bd/band.parquet')
