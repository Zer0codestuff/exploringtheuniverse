import duckdb,numpy as np
c=duckdb.connect(); c.execute("SET threads=3; SET memory_limit='3GB'")
S="'data/solarsystem/src/*.parquet'"
print(c.execute(f"select count(*), count(h_state_vector), count(spin_period), sum((spin_period<0)::int), min(epoch_state_vector),max(epoch_state_vector) from {S}").df())
print(c.execute(f"select type,count(*),count(h_state_vector),count(spin_period) from {S} group by 1").df())
print(c.execute(f"select * from {S} where number_mp in (4,2062,1620,6489) ").df().T.to_string())
O="'data/solarsystem/obs/SsoObservation_00_001.parquet'"
print(c.execute(f"select * from {O} order by source_id,epoch limit 14 ").df().T.to_string())
