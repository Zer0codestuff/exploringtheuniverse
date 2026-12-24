"""Goal H: every DR4 astrometric orbit with a large mass function and a wide separation (bulk files) -> data/planets/hv/orb.parquet, masses of the same stars; quiet bright comparison stars -> data/planets/hv/quiet.parquet. usage: hvall.py orb | quiet"""
import sys; sys.path[:0] = ['.', 'programs/planets/src']; from orbsel import *; D = 'data/planets/hv/'
if sys.argv[1] == 'orb':                                           # fm = mass function in Msun; separation for M1 + M2 = 1.5 fm + 1.7, a rough upper guess: keep above 8 mas
    fm = lambda d: (d.semi_major_axis / d.parallax) ** 3 / (d.period / 365.25) ** 2
    f = lambda d: (d.semi_major_axis > 0) & (d.parallax > .15) & (fm(d) > .04) & (d.parallax * ((d.period / 365.25) ** 2 * (1.5 * fm(d) + 1.7)) ** (1 / 3) > 8)
    a = pd.concat([scan('Non-single_stars/NssTwoBodyOrbit', f, C, 4).assign(tab='main'), scan('Non-single_stars/NssTwoBodyOrbitSupp', f, C, 4).assign(tab='supp')], ignore_index=True); a.to_parquet(D + 'orb0.parquet'); I = np.sort(a.source_id.unique()); g = lambda d: np.isin(d.source_id.values, I); m = pd.concat([scan('Non-single_stars/' + t, g, 'source_id m1 m1_lower m1_upper m2 m2_lower m2_upper fluxratio combination_method m1_ref'.split(), 4) for t in ('NssMasses', 'NssMassesSupp')], ignore_index=True).drop_duplicates('source_id').set_index('source_id'); a = a.join(m, on='source_id'); a.to_parquet(D + 'orb.parquet'); print(len(a), a.source_id.nunique(), a.groupby(['tab', 'solution_type']).size().to_string()); print('ORB DONE')
if sys.argv[1] == 'quiet':
    from gdr4 import tap
    rng = np.random.default_rng(23); R = []                         # 60 random pixels of HEALPix level 4 (source_id range), then a random order
    for p in rng.choice(3072, 60, replace=False):
        a, b = int(p) << 51, (int(p) + 1) << 51
        for k in range(3):
            try: R.append(tap.tap(f"select source_id,phot_g_mean_mag,bp_rp,parallax,ruwe,ipd_frac_multi_peak,astrometric_matched_transits,phot_variable_flag from gaiadr4.gaia_source where source_id between {a} and {b - 1} and phot_g_mean_mag between 6.5 and 11.5")); break
            except Exception as e: print('retry', str(e)[:100], flush=True); time.sleep(5)
    t = pd.concat(R); print(len(t)); t = t[t.ruwe.between(.7, 1.1) & (t.parallax > 2) & (t.astrometric_matched_transits > 40) & (t.ipd_frac_multi_peak < 2) & (t.phot_variable_flag != 'VARIABLE')].sample(frac=1, random_state=23); R = [t[t.phot_g_mean_mag.between(a, b, inclusive='left')].head(90) for a, b in ((6.5, 8), (8, 9), (9, 10), (10, 11.5))]; print(len(t), [len(r) for r in R]); pd.concat(R).to_parquet(D + 'quiet.parquet'); print('QUIET DONE')
