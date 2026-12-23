"""B2: for every star above the cap, which companions reproduce orbit size and total M_K, and how much light they give. SS: two stars; SB: star + brown dwarf (dark); BB: two dark bodies below 0.0785 Msun each. -> data/planets/bd/hyp.parquet"""
import sys; sys.path.insert(0, 'programs/planets/src'); from bdcap import *
ML = .0785; m = np.geomspace(ML, .45, 90); km = np.array([float(K_m(max(x, .0755))) for x in m]); gm = G_K(np.minimum(km, 10.55)); LK, LG = 10 ** (-.4 * km), 10 ** (-.4 * gm)
i, j = np.meshgrid(np.arange(90), np.arange(90)); o = j <= i; i, j = i[o], j[o]; mb = np.linspace(.01, ML, 25); I1, J1 = [z.ravel() for z in np.meshgrid(np.arange(90), np.arange(25))]
PS = dict(m=m[i] + m[j], K=LK[i] + LK[j], G=LG[i] + LG[j], a=m[i], b=m[j]); PB = dict(m=m[I1] + mb[J1], K=LK[I1], G=LG[I1], a=m[I1], b=mb[J1])
def solve(P, MK, A, s, dG):                                          # chi2 of orbit size; host from the rest of the K light
    r = 10 ** (-.4 * MK) - P['K']; g = r > 10 ** (-.4 * 10.3); K1 = np.where(g, -2.5 * np.log10(np.where(g, r, 1)), 10.); m1 = mann(K1); g &= m1 >= P['a'] * .8; G1 = 10 ** (-.4 * G_K(np.clip(K1, 4.3, 10.5))); b = P['G'] / (P['G'] + G1); Ap = (P['m'] / (m1 + P['m']) - b) * (m1 + P['m']) ** (1 / 3); c = np.where(g, ((Ap / A - 1) / s) ** 2, 1e9); d = -2.5 * np.log10(P['G'] + G1) - float(G_K(np.clip(MK, 4.3, 10.5))); k = c < 4
    if not k.any(): return [c.min()] + [np.nan] * 6
    q = np.flatnonzero(k)[b[k].argmin()]; return [c.min(), b[q], b[k].max(), d[k].min(), d[k].max(), P['a'][q], P['b'][q]]
if __name__ == '__main__':
    s = pd.read_parquet('data/planets/bd/pass.parquet'); R = []
    for r in s.itertuples():
        e = np.hypot(r.sA, .05); M = r.M1K + r.x / 1047.6; sep = r.parallax * (M * (r.period / 365.25) ** 2) ** (1 / 3); R.append([r.Index, sep] + solve(PS, r.MK, r.A, e, 0) + solve(PB, r.MK, r.A, e, 0))
    h = pd.DataFrame(R, columns=['source_id', 'sep'] + [f'{t}_{c}' for t in ('SS', 'SB') for c in 'chi2 bmin bmax dmin dmax a b'.split()]).set_index('source_id'); h = s.join(h); h.to_parquet('data/planets/bd/hyp.parquet'); h['wid'] = h.SS_bmin * (1 - h.SS_bmin) * h.sep ** 2 / 2
    c = ['period', 'eccentricity', 'sig', 'parallax', 'phot_g_mean_mag', 'c', 'MK', 'dMG', 'M1K', 'x', 'RK', 'sep', 'SS_chi2', 'SS_bmin', 'SS_dmin', 'SS_a', 'SS_b', 'SB_chi2', 'SB_bmin', 'SB_dmin', 'SB_a', 'SB_b', 'wid']; print(h.sort_values('wid', ascending=False)[c].round(2).head(30).to_string()); print(h[['SS_bmin', 'SB_bmin', 'SS_dmin', 'dMG']].describe().round(3).to_string())
