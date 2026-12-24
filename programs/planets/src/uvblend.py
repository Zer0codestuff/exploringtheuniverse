"""Goal J completeness: who is removed by the blend rule (written in LOG, not applied in uvmtest.py/uveff.py) and by the photometric dark flag; the counts with the rule applied to all groups alike"""
s = open('programs/planets/src/uveff.py').read(); exec(s[:s.index('H = S[S.grp')].replace("'programs/planets/out/uveff.txt'", "'programs/planets/out/uvblend.txt'")); from gdr4 import tap; from concurrent.futures import ThreadPoolExecutor
import healpy as hp
def cells(r): v = hp.ang2vec(r.ra, r.dec, lonlat=True); return hp.query_disc(2 ** 12, v, np.radians(11 / 3600), inclusive=True, nest=True, fact=4)
def ask(d):
    q = ' or '.join('source_id between %d and %d' % (int(c) << 35, (int(c) + 1 << 35) - 1) for r in d.itertuples() for c in cells(r)); x = tap.tap('select source_id as nb, ra, dec, phot_g_mean_mag as g, bp_rp as c, parallax as plx, parallax_error as eplx, pmra as pa, pmdec as pd from gaiadr4.gaia_source where ' + q); O = []
    for r in d.itertuples(): k = 3600 * np.hypot((x.ra - r.ra) * np.cos(np.radians(r.dec)), x.dec - r.dec); z = x[(k < 10) & (x.nb != r.Index)].copy(); z['d'] = k[z.index]; z['source_id'] = r.Index; O.append(z)
    return pd.concat(O)
S['ra'] = S.ra.astype(float); L1 = [S.iloc[k:k + 60] for k in range(0, len(S), 60)]
with ThreadPoolExecutor(2) as p: N = pd.concat(list(p.map(ask, L1)))
N = N.join(S[['G', 'parallax', 'pmra', 'pmdec']], on='source_id'); hit = ((N.d < 5) & (N.g < N.G + 4)) | ((N.g < 20.5) & ~(N.c >= .8)); S['blend'] = S.index.isin(N[hit].source_id); mate = (N.plx - N.parallax).abs() < 3 * np.hypot(N.eplx, .1); mate &= np.hypot(N.pa - N.pmra, N.pd - N.pmdec) < 3 + .02 * np.hypot(N.pmra, N.pmdec); S['mate'] = S.index.isin(N[mate].source_id); N.to_parquet(D + 'neigh.parquet')
gp = {'LIGHT': S.grp == 'LIGHT', 'HEAVY 0.95 to 1.35': (S.grp == 'HEAVY') & S.m2.between(.95, 1.35), 'BINARY': S.grp == 'BINARY'}
for nm, k in gp.items(): d = S[k]; say('%-20s covered %d; blend rule removes %d (%.1f%%); with a co-moving Gaia star within 10 arcsec %d, of these removed %d; no dark flag (photometry not clean) %d, with a co-moving star %d; glowing %d, removed %d' % (nm, len(d), d.blend.sum(), 100 * d.blend.mean(), d.mate.sum(), (d.mate & d.blend).sum(), d.p_dark_A.isna().sum(), (d.p_dark_A.isna() & d.mate).sum(), d.glow.sum(), (d.glow & d.blend).sum()))
te = S.loc[te.index]; te = te[~te.blend]; far = (te.glow.sum() + .5) / (len(te) + 1); say('false alarms with the rule %d of %d' % (te.glow.sum(), len(te)))
for lab, x in (('rule applied', ~S.blend), ('rule applied and dark flag present', ~S.blend & S.p_dark_A.notna())):
    for nm, k in list(gp.items())[:2]: d = S[k & x]; a = int(d.glow.sum()); e1, e2 = (sum(f(r) for r in d.itertuples()) for f in (const, local)); say('%-36s %-20s covered %d, glow %d; expected %.1f (constant birth), %.1f (single stars), + %.1f false' % (lab, nm, len(d), a, e1, e2, far * len(d)))
say(S[S.glow & S.blend & (S.grp != 'BINARY')][['grp', 'm2', 'G', 'fuv', 'mate']].round(2).to_string())
