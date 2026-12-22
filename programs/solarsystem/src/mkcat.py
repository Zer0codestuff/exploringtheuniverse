"""Compact physical catalogue: DR4 sso_source joined with SsODNet best estimates by number."""
import duckdb
c=duckdb.connect(); c.execute("SET threads=2; SET memory_limit='3GB'")
B="'data/solarsystem/cat/ssoBFT-latest_Asteroid.parquet'"
print(c.execute(f"select number,name,\"spins.lat.value\",\"spins.long.value\",\"spins.obliquity.value\",\"spins.period.value\",\"spins.technique\",\"yarkovsky.A2.value\",\"family.family_name\",\"family.family_status\",\"proper_elements.proper_semi_major_axis.value\" from {B} where number in (8,20,101955,832,5026)").fetchall())
c.execute(f"""copy (select number,name,class,"orbital_elements.semi_major_axis.value" a,"orbital_elements.eccentricity.value" e,"orbital_elements.inclination.value" i,"orbital_elements.node_longitude.value" node,
"proper_elements.proper_semi_major_axis.value" ap,"proper_elements.proper_eccentricity.value" ep,"proper_elements.proper_sine_inclination.value" sip,
"family.family_number" famn,"family.family_name" fam,"family.family_status" famst,"yarkovsky.A2.value" A2lit,"absolute_magnitude.H.value" H,"absolute_magnitude.G.value" G,"diameter.value" D,"diameter.error.min" Dem,"diameter.error.max" Dep,"albedo.value" pV,
"mass.value" mass,"taxonomy.class" tax,"taxonomy.complex" cplx,"thermal_inertia.value" TI,"spins.period.value" sP,"spins.long.value" slon,"spins.lat.value" slat,"spins.obliquity.value" sobl,"spins.technique" stech,"pair.sibling_number" pairn from {B} where number is not null) to 'data/solarsystem/cat/phys.parquet' (format parquet)""")
print(c.execute("select count(*),count(D),count(pV),count(fam),count(ap),count(tax),count(slat) from 'data/solarsystem/cat/phys.parquet'").fetchall())
print(c.execute("select fam,count(*) n from 'data/solarsystem/cat/phys.parquet' group by 1 order by 2 desc limit 25").fetchall())
