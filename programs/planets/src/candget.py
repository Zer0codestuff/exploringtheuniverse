"""Gaia DR4 planet candidates (gaia_exoplanet_candidates) with their astrometric orbits, masses and photometry -> data/planets/cand/{orb,mass,src}.parquet"""
import sys, os; sys.path.insert(0, '.'); from gdr4 import tap; import pandas as pd; D = 'data/planets/cand/'; os.makedirs(D, exist_ok=True)
C = "from gaiadr4.gaia_exoplanet_candidates as c join "
c = tap.tap("select top 1 * from gaiadr4.nss_two_body_orbit"); print(c.columns.tolist())
m = tap.tap("select top 1 * from gaiadr4.nss_binary_masses") if 0 else None
for k, q in dict(orb=f"select n.* {C} gaiadr4.nss_two_body_orbit as n on n.source_id=c.source_id", src=f"select g.source_id,g.ra,g.dec,g.phot_g_mean_mag,g.bp_rp,g.parallax,g.parallax_error,g.ruwe {C} gaiadr4.gaia_source as g on g.source_id=c.source_id").items():
    d = tap.tap_async(q); d.to_parquet(D + k + '.parquet'); print(k, len(d), d.source_id.nunique(), flush=True)
