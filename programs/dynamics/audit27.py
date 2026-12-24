"""Audit of waste-heat-matched-to-missing-light: the dusty star, its place, motion and neighbours"""
import sys;sys.path.insert(0,'.')
from gdr4.tap import tap
import pandas as pd,numpy as np
pd.set_option('display.width',250);S=4404112795931977984
g=tap(f"select source_id,ra,dec,l,b,parallax,parallax_error,pmra,pmra_error,pmdec,pmdec_error,ruwe,phot_g_mean_mag,bp_rp,radial_velocity,radial_velocity_error,rv_nb_transits,phot_variable_flag from gaiadr4.gaia_source where source_id={S} or 1=contains(point('ICRS',ra,dec),circle('ICRS',237.49,-3.92,0.01)) and phot_g_mean_mag<13")
print(g.T.to_string())
v=tap("select source_id,ra,dec,parallax,pmra,pmdec,phot_g_mean_mag,bp_rp,ruwe,radial_velocity from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',236.97,-1.5,8)) and parallax between 8 and 11.5 and parallax_error<0.2 and phot_g_mean_mag<18")
v.to_parquet('data/dynamics/audit27.parquet');print(len(v))
