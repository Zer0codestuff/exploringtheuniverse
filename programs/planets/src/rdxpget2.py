"""More BP/RP spectra: 260 random LIGHT hosts and two single red dwarfs like each -> xp2.parquet, xplist2.csv"""
import sys; sys.path[:0] = ['.', 'programs/planets/src', 'programs/dynamics']; import numpy as np, pandas as pd, bulkrows as B; D = 'data/planets/hv/'; P = 'Spectroscopy/XpContinuousMeanSpectrum/'
s = open('programs/planets/src/rdxpget.py').read(); C = s[s.index("C = '") + 5:s.index("'.split()")].split()
if __name__ == '__main__':
    a = pd.read_parquet(D + 'glow.parquet').set_index('source_id'); S = pd.read_parquet(D + 'rdsel.parquet'); S = S[~S.wdhost.astype(bool) & (S.period > 100) & (S.grp == 'LIGHT')].sample(260, random_state=21); dm = 5 * np.log10(a.parallax / 100); F = np.column_stack([(a.phot_rp_mean_mag + dm) / .15, (a.phot_rp_mean_mag - a.k_m) / .08, a.phot_g_mean_mag / .5]); t = np.where((a.kind == 'train') & np.isfinite(F).all(1))[0]; old = set(pd.read_csv(D + 'xplist.csv').source_id); L = [(s, 'light', s) for s in S.index]; used = set(old)
    for s in S.index:
        f = F[a.index.get_loc(s)]
        if np.isfinite(f).all():
            n = 0
            for j in t[np.argsort(((F[t] - f) ** 2).sum(1))[:40]]:
                if a.index[j] not in used: used.add(a.index[j]); L.append((a.index[j], 'single', s)); n += 1
                if n == 2: break
    L = pd.DataFrame(L, columns=['source_id', 'what', 'of']); r = B.rows(P, L.source_id[~L.source_id.isin(old)], C, 2); r.to_parquet(D + 'xp2.parquet'); L.to_csv(D + 'xplist2.csv', index=False); print(len(L), len(r), 'XPGET2 DONE')
