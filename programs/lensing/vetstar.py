"""Archive vetting of one or more stars: vetstar.py id [id ...]. Catalogue row, membership of the DR4 variable, binary, microlensing, alert and spurious tables, neighbours within 5 arcsec."""
import sys, os, concurrent.futures as cf, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from gdr4 import tap
T = "vari_summary vari_microlensing vari_classifier_result vari_yso vari_rotation_modulation vari_eclipsing_binary vari_long_period_variable vari_short_timescale vari_compact_companion vari_agn science_alerts spurious_signal nss_two_body_orbit nss_acceleration_astro nss_acceleration_astro_supp nss_two_body_orbit_supp nss_multiplicity nss_vim_fl nss_non_linear_spectro qso_candidates galaxy_candidates".split()
def q(a):
    try: return a[0], tap.tap(a[1])
    except Exception as e: return a[0], repr(e)[:150]
def vet(ids):
    I = ",".join(map(str, ids)); J = [("gaia_source", f"select * from gaiadr4.gaia_source where source_id in ({I})")] + [(t, f"select * from gaiadr4.{t} where source_id in ({I})") for t in T]
    with cf.ThreadPoolExecutor(3) as ex: R = dict(ex.map(q, J))
    g = R["gaia_source"]; nb = {}
    for r in g.itertuples():
        nb[r.source_id] = q((0, f"select source_id, distance(point({r.ra},{r.dec}), point(ra,dec))*3600 as sep, phot_g_mean_mag, bp_rp, parallax, pmra, pmdec, ruwe from gaiadr4.gaia_source where 1=contains(point(ra,dec), circle({r.ra},{r.dec},{6/3600})) and source_id<>{r.source_id}"))[1]
    return R, nb
if __name__ == "__main__":
    ids = [int(x) for x in sys.argv[1:]]; R, nb = vet(ids); pd.set_option("display.width", 220, "display.max_columns", 60); C = "source_id ra dec l b phot_g_mean_mag bp_rp parallax parallax_error pmra pmdec ruwe ipd_frac_multi_peak ipd_gof_harmonic_amplitude phot_bp_rp_excess_factor phot_variable_flag radial_velocity rv_amplitude_robust rv_chisq_pvalue teff_gspphot logg_gspphot distance_gspphot ag_gspphot".split()
    g = R["gaia_source"]; print(g[[c for c in C if c in g]].T.to_string())
    for t in T:
        x = R[t]
        if isinstance(x, str): print("##", t, x)
        elif len(x): print("##", t, len(x)); print(x.dropna(axis=1, how="all").iloc[:, :30].T.to_string()[:3000])
    for s, x in nb.items(): print("neighbours", s); print(x if isinstance(x, str) else x.round(3).to_string())
