"""B2: reference sequence: M_G - G_K(M_K) and BP-RP of quiet single M dwarfs (parallax > 25 mas, RUWE < 1.2) -> data/planets/bd/seq.parquet"""
import sys; sys.path.insert(0, '.'); from gdr4 import tap; import pandas as pd, time; R = []
for a, b in ((25, 27), (27, 30), (30, 34), (34, 40), (40, 55), (55, 800)):
    for k in range(4):
        try: d = tap.tap_async(f"select g.source_id, g.parallax, g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag, g.ruwe, t.j_m, t.h_m, t.ks_m, t.ks_msigcom, t.ph_qual from gaiadr4.gaia_source g join gaiadr3.tmass_psc_xsc_best_neighbour x on x.source_id = g.source_id join gaiadr3.tmass_psc_xsc_join j on j.clean_tmass_psc_xsc_oid = x.clean_tmass_psc_xsc_oid join gaiadr1.tmass_original_valid t on t.designation = j.original_psc_source_id where g.parallax between {a} and {b} and g.ruwe < 1.2 and g.phot_g_mean_mag + 5 * log10(g.parallax / 100) between 8.5 and 15.5"); R.append(d); print(a, b, len(d), flush=True); break
        except Exception as e: print(a, repr(e)[:200], flush=True); time.sleep(20)
pd.concat(R).to_parquet('data/planets/bd/seq.parquet'); print('SEQ DONE')
