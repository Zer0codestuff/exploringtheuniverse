import duckdb,numpy as np
c=duckdb.connect(); c.execute("SET threads=2; SET memory_limit='3GB'")
S="'data/solarsystem/src/*.parquet'"
for r in c.execute(f"select number_mp,denomination,source_id,epoch_state_vector,h_state_vector,h_state_vector_var_covar_matrix,spin_period,pole_lat,pole_long,n_observations_fit,arc_length from {S} where number_mp in (4,2062,1620,6489) ").fetchall(): print(r)
print(c.execute(f"select epoch_state_vector e,count(*) n from {S} where h_state_vector is not null group by 1 order by 2 desc limit 5").df())
O="'data/solarsystem/obs/SsoObservation_00_001.parquet'"
cols="source_id,observation_id%10 ccd,epoch,ra,dec,ra_error_systematic es,dec_error_systematic eds,ra_dec_correlation_systematic cs,ra_error_random er,dec_error_random edr,ra_dec_correlation_random cr,g_mag,position_angle_scan pa,phase_angle ph,al_orbit_residual al,ac_orbit_residual ac,obs_rejected_by_fit rej,al_pos_info ali,ac_pos_info aci,astrometric_outcome_ccd o,astrometric_outcome_transit ot"
d=c.execute(f"select {cols} from {O} where source_id=(select max(source_id) from {O}) order by epoch limit 24").df()
print(d.to_string())
print(c.execute(f"select count(*), count(ra), avg(obs_rejected_by_fit::int), count(al_orbit_residual) from {O}").df())
print(c.execute(f"select al_pos_info,ac_pos_info,astrometric_outcome_ccd,astrometric_outcome_transit,count(*) from {O} group by all order by 5 desc limit 12").df())
# ordering of file
print(c.execute(f"select count(*), sum((source_id<>lag)::int) from (select source_id, lag(source_id) over () lag from {O})").df())
