"""Goal I, question 2: 2MASS (IRSA, by position) and Vega/AB magnitudes for glow0.parquet -> data/planets/hv/glow.parquet"""
import sys; sys.path[:0] = ['.', 'programs/planets/src', 'programs/dynamics']; import pandas as pd, numpy as np, bulkrows as B; from tmass import tmass; D = 'data/planets/hv/'
if __name__ == '__main__':
    a = pd.read_parquet(D + 'glow0.parquet'); z = tmass(a, 2000); z = z[z.sep < 1.5][['source_id', 'j_m', 'h_m', 'k_m', 'j_msigcom', 'h_msigcom', 'k_msigcom', 'ph_qual', 'cc_flg', 'sep']].rename(columns=dict(sep='sep2m')); a = a.merge(z, on='source_id', how='left')
    n = ['b_jkc', 'v_jkc', 'g_sdss', 'r_sdss', 'i_sdss', 'z_sdss']; q = a[a.b_jkc_flux.notna() & (a.phot_g_mean_mag < 16)].source_id.sample(60, random_state=1); m = B.rows('Photometry/SyntheticPhotometryGspc/', q, ['source_id'] + [x + '_mag' for x in n], 2).merge(a, on='source_id')
    for x in n: zp = m[x + '_mag'] + 2.5 * np.log10(m[x + '_flux']); print(x, zp.median(), zp.std()); a[x] = -2.5 * np.log10(a[x + '_flux'].where(a[x + '_flux'] > 0)) + zp.median(); a['e_' + x] = 1.0857 * a[x + '_flux_error'] / a[x + '_flux']
    a.to_parquet(D + 'glow.parquet'); print(a.groupby('kind')[['k_m', 'b_jkc', 'g_sdss']].agg(lambda x: x.notna().mean()).round(2)); print(len(a), 'GLOWIR DONE')
