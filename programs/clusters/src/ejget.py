"""Round 7: stars within 25 arcmin of M2 and M15 (all) and the DR4 velocity stars within 6 deg of M2 -> data/clusters/r7/."""
import sys, os; sys.path.insert(0, "."); from gdr4 import tap as T
D = "data/clusters/r7/"; C = "source_id,ra,dec,pmra,pmra_error,pmdec,pmdec_error,pmra_pmdec_corr,parallax,parallax_error,phot_g_mean_mag,bp_rp,ruwe,nu_eff_used_in_astrometry,radial_velocity,radial_velocity_error"
for n, ra, de in (("M2", 323.36258, -0.82325), ("M15", 322.49304, 12.167)):
    if os.path.exists(D + n + "_in.parquet"): continue
    x = T.tap_async(f"SELECT {C} FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{de},0.42)) AND phot_g_mean_mag < 18.5"); x.to_parquet(D + n + "_in.parquet"); print(n, len(x), flush=True)
x = T.tap_async(f"SELECT {C},rv_nb_transits FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',323.36258,-0.82325,6)) AND radial_velocity IS NOT NULL"); x.to_parquet(D + "M2_rv6.parquet"); print("rv6", len(x))
