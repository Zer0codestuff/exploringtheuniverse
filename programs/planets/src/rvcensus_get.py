"""Near and fast solutions of all DR4 orbit and acceleration tables with velocities. parallax*pm > 5000 means 0.01 mas/yr2 per 1000 km/s."""
import sys; sys.path.insert(0,'.')
from gdr4 import tap
P='parallax parallax_error pmra pmdec solution_type significance rv_used'.split()
A='acceleration_ra acceleration_ra_error acceleration_dec acceleration_dec_error'.split()
O='period eccentricity semi_major_axis inclination pos_ascending_node arg_periastron t_periastron'.split()
T={'acceleration_astro':P+A+['rv_used_in_astrometry'],'two_body_orbit':P+O+['rv_used_in_astrometry'],'multiple_orbits':P+A+O}
def get(k):
    b=k.replace('_supp','')
    q="select n.source_id,"+','.join('n.'+c for c in T[b])+f" from gaiadr4.nss_{k} as n where n.parallax>5 and n.parallax*sqrt(n.pmra*n.pmra+n.pmdec*n.pmdec)>5000"
    d=tap.tap_async(q,verbose=False); d['table']=k; d.to_parquet(f'data/planets/rvc/{k}.tmp'); import os; os.rename(f'data/planets/rvc/{k}.tmp',f'data/planets/rvc/{k}.parquet')
    print(k,len(d),d.source_id.nunique(),flush=True)
def vel(k):
    c={'gs':"select g.source_id,g.phot_g_mean_mag,g.bp_rp,g.radial_velocity,g.radial_velocity_error,g.rv_nb_transits from gaiadr4.gaia_source as g",
       'rvs':"select g.source_id,g.radial_velocity_single,g.radial_velocity_single_is_valid,g.rv_invalid_reason from gaiadr4.all_source_rvs as g"}
if __name__=='__main__': get(sys.argv[1])
