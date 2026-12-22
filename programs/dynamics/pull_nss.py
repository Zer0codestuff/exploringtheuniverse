"""Encounter candidates among sources whose gaia_source astrometry comes from (or is missing because of) an NSS solution. Usage: pull_nss.py acc|two K N"""
import os, sys
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "../..")))
from gdr4.tap import tap_async
w, k, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); e = [int(i * 12 * 4**12 / n) * 2**35 for i in range(n + 1)]
t = {"acc": "nss_acceleration_astro", "two": "nss_two_body_orbit"}[w]
x = {"acc": "a.significance, a.acceleration_ra, a.acceleration_ra_error, a.acceleration_dec, a.acceleration_dec_error", "two": "a.significance, a.period, a.eccentricity, a.center_of_mass_velocity, a.center_of_mass_velocity_error, a.semi_amplitude_primary"}[w]
q = f"""select a.source_id, a.ra, a.dec, a.parallax, a.parallax_error, a.pmra, a.pmra_error, a.pmdec, a.pmdec_error, a.solution_type, a.gof, {x},
 r.radial_velocity_single, r.radial_velocity_single_error, r.radial_velocity_sys, r.radial_velocity_sys_error, r.grvs_mag, r.rv_nb_transits, r.rv_amplitude_robust
 from gaiadr4.{t} as a join gaiadr4.all_source_rvs as r on a.source_id = r.source_id
 where a.source_id >= {e[k]} and a.source_id < {e[k+1]} and a.parallax > 1 and r.radial_velocity_single is not null
 and 4740.47*sqrt(a.pmra*a.pmra+a.pmdec*a.pmdec)/(a.parallax*a.parallax) < 10*(abs(r.radial_velocity_single)+10)"""
d = tap_async(q, poll=3, maxwait=800); d.to_parquet(f"data/dynamics/nss_{w}_{n}_{k:02d}.parquet"); print(w, k, len(d), flush=True)
