import sys; sys.path.insert(0, '.'); from gdr4.tap import tap; import pandas as pd
s = 1952802469918554368; d = tap(f'select * from gaiadr4.gaia_source where source_id={s}').iloc[0]
for k in ('ra','dec','parallax','pmra','pmdec','phot_g_mean_mag','bp_rp','radial_velocity','radial_velocity_error','rv_nb_transits','ruwe','ipd_frac_multi_peak','ipd_gof_harmonic_amplitude','non_single_star','astrometric_n_good_obs_al'): print(k, d.get(k))
print(tap(f'select g.source_id,g.phot_g_mean_mag as gm,g.bp_rp,g.parallax,g.pmra,g.pmdec,distance(point(g.ra,g.dec),point(o.ra,o.dec))*3600 as sep from gaiadr4.gaia_source o join gaiadr4.gaia_source g on 1=contains(point(g.ra,g.dec),circle(o.ra,o.dec,0.0028)) where o.source_id={s}').to_string())
