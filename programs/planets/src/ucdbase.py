"""Shared pieces of the ultracool pipeline: catalogue, host masses, star objects with or without the ultracool calibration."""
import sys; sys.path.insert(0, 'programs/planets/src'); from search import *; from calib import *; import json
from multiprocessing import Pool
MJS = 9.5458e-4
def hostmass(mk):
    """field-age mass [Msun] from M_Ks: Mann+2019 to M_K 10, then the Dupuy & Liu 2017 dynamical masses of field L and T dwarfs (about 0.075 at 10.4, 0.070 at 11, 0.062 at 12, 0.050 at 13, 0.040 at 14.5)"""
    mk = np.asarray(mk, float); c = [-0.642, -0.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4]; x = mk - 7.5; m = 10 ** np.polyval(c[::-1], x); return np.where(mk < 10, m, np.interp(mk, [10, 10.4, 11, 12, 13, 14.5, 16], [float(10 ** np.polyval(c[::-1], 2.5)), .077, .070, .062, .050, .040, .030]))
def cat():
    g = pd.read_parquet(O + 'ucd_sel.parquet').set_index('source_id'); d = pd.read_parquet(O + 'ucd_dr4.parquet').drop_duplicates('source_id').set_index('source_id'); g = g.join(d[['ra', 'dec', 'parallax', 'parallax_error', 'pmra', 'pmdec', 'radial_velocity', 'phot_g_mean_mag', 'phot_rp_mean_mag', 'ruwe', 'ipd_frac_multi_peak', 'ipd_gof_harmonic_amplitude', 'ipd_frac_odd_win']], how='inner', rsuffix='4')
    g['G'] = g.phot_g_mean_mag.fillna(g.Gmag); g['grp'] = g.G - g.phot_rp_mean_mag; g['plx'] = g.parallax.fillna(g.Plx); g['rv'] = np.nan; mk = g.MK.copy(); est = np.interp(g.G + 5 * np.log10(g.plx) - 10, [13.8, 14.66, 15.35, 16.0, 16.6, 17.1, 18.1, 18.9, 20.0], [9.1, 9.5, 9.82, 10.18, 10.54, 10.84, 11.36, 11.95, 12.9]); g['mk'] = mk.fillna(pd.Series(est, g.index)); g['M'] = hostmass(g.mk)
    g['C'] = 3 + 4 * (g.grp.fillna(1.58).clip(1.3, 1.9) - 1.6); return g[~g.index.duplicated()]
SMP = os.environ.get('SMP', 'ucd'); TR, CF = O + dict(ucd='trucd.parquet', fgk='trfgk.parquet', eb='treb.parquet', ebc='trebc.parquet', halo='trhalo.parquet', cand='trcand.parquet')[SMP], O + f"calib_{dict(eb='ebc', cand='halo').get(SMP, SMP)}.npz"; FL = dict(ucd=.05, fgk=.03, eb=.03, ebc=.03, halo=.03, cand=.03)[SMP]     # sample switch: SMP=ucd, fgk, eb (eclipsing binaries, calibrated on the controls) or ebc (controls)
def catf():
    g = pd.read_parquet(O + 'fgk_sel.parquet').drop_duplicates('source_id').set_index('source_id'); g['plx'], g['ra'], g['dec'], g['G'], g['rv'], g['bprp'] = g.Plx, g.RA_ICRS, g.DE_ICRS, g.Gmag, np.nan, g.C
    g['C'] = 3 + 2 * (g.C - 1.15); g['grp'], g['mk'], g['sheet'], g['ruwe'], g['ipd_frac_multi_peak'], g['ipd_gof_harmonic_amplitude'] = g.Gmag - g.RPmag, g.Ksmag + 5 * np.log10(g.Plx) - 10, '', g.RUWE, g.IPDfmp, np.nan; return g
def catb():
    """eclipsing binaries or their controls; M = total mass from colour (primary) and excess light (secondary)"""
    g = pd.read_parquet('data/planets/eb/' + dict(eb='ebsel', ebc='ebcsel')[SMP] + '.parquet').drop_duplicates('source_id').set_index('source_id'); g['plx'], g['G'], g['rv'], g['bprp'] = g.parallax, g.phot_g_mean_mag, np.nan, g.bp_rp
    g['C'] = 3 + 2 * (g.bprp.fillna(.8).clip(.15, 2.65) - 1.15); g['grp'], g['mk'], g['sheet'] = np.nan, np.nan, ''; MG = g.G + 5 * np.log10(g.plx) - 10
    cm = np.array([[-.1, .8, 3.0], [.2, 1.8, 2.05], [.4, 2.7, 1.6], [.6, 3.6, 1.28], [.75, 4.4, 1.08], [.85, 4.9, .98], [1.0, 5.6, .88], [1.2, 6.4, .77], [1.5, 7.3, .67], [1.8, 8.2, .59], [2.1, 9.2, .48], [2.5, 10.7, .32], [2.9, 12.2, .19], [3.3, 13.7, .12]])
    m1 = np.interp(g.bprp.fillna(.8), cm[:, 0], cm[:, 2]); M0 = np.interp(g.bprp.fillna(.8), cm[:, 0], cm[:, 1]); tot = np.interp(-MG, -cm[::-1, 1], cm[::-1, 2])     # single star of the same light
    x = 10 ** (-.4 * (MG - M0)) - 1; m2 = np.interp(-(M0 - 2.5 * np.log10(np.clip(x, 1e-3, None))), -cm[::-1, 1], cm[::-1, 2]); m2 = np.clip(m2, .35 * m1, m1); g['M1'] = np.maximum(m1, tot * .8); g['M'] = g.M1 + (m2 if SMP == 'eb' else 0); return g
def cath():
    """halo, thick, thin and metal-poor samples (halomet.py)"""
    g = pd.read_parquet('data/planets/halo/host.parquet').set_index('source_id'); g['plx'], g['G'], g['rv'], g['bprp'] = g.parallax, g.phot_g_mean_mag, np.nan, g.bp_rp
    g['C'] = 3 + 2 * (g.bprp.fillna(1.6).clip(.15, 3.2) - 1.15); g['grp'], g['mk'], g['sheet'] = np.nan, g.MK, g.cls; return g
def catc():
    """Gaia's planet candidates whose images exclude a pair (candeval.py)"""
    g = pd.read_csv(O + 'win_cand.csv'); g = g[g.role == 'target'].drop_duplicates('source_id').set_index('source_id'); g['plx'], g['G'], g['rv'], g['bprp'], g['M'] = g.parallax, g.phot_g_mean_mag, np.nan, g.bp_rp, g.m1.fillna(.9); g['C'] = 3 + 2 * (g.bprp.fillna(1.6).clip(.15, 3.2) - 1.15); g['grp'], g['mk'], g['sheet'] = np.nan, np.nan, g.known_system.astype(str)
    for k in ('ruwe', 'ipd_frac_multi_peak', 'ipd_gof_harmonic_amplitude'): g[k] = np.nan
    return g
if SMP == 'fgk': cat = catf
if SMP == 'cand': cat = catc
if SMP == 'halo': cat = cath
if SMP in ('eb', 'ebc'): cat = catb
KU = knots(dt=.2); CALU = {k: v for k, v in np.load(CF).items()} if os.path.exists(CF) else {}
CALB = {k: v for k, v in np.load(O + 'calib_fgk.npz').items()} if SMP == 'cand' else {}      # bright candidates take the corrections learned from the FGK stars, the others those of the halo and disc sample
def fold(s): return int((int(s) >> 12) * 2654435761 % 2 ** 32 % 5)
def ustar(s, b, r, cal=True, **k): U = CALB if SMP == 'cand' and r.G < 9.5 else CALU; c = U[f'c{fold(s)}'] if cal and f'c{fold(s)}' in U else None; return Star(b, r.C, np.nan, r.ra, r.dec, cal=c, K=KU, **k)
def stats(st): r = st.fit()[2]; return 1.4826 * np.median(abs(r)), np.median(st.e0), ((r / st.e0) ** 2).sum() / max(st.n - st.np, 1)
