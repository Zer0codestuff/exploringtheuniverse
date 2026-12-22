"""DR4 astrometric orbits of Gaia eclipsing binaries: join of the bulk tables, photocentre mass function, dark-companion mass."""
import numpy as np, pandas as pd, pyarrow.parquet as pq, pyarrow.compute as pc, pyarrow as pa
E = pd.read_parquet("data/planets/eb/VariEclipsingBinary.parquet", columns=["source_id", "frequency", "model_type", "derived_primary_ecl_depth", "derived_secondary_ecl_depth", "derived_primary_ecl_duration", "derived_primary_ecl_phase", "derived_secondary_ecl_phase", "sample_classification", "reference_time", "g_median", "global_ranking"])
C = ["source_id", "solution_type", "significance", "gof", "parallax", "parallax_error", "period", "period_error", "eccentricity", "eccentricity_error", "inclination", "inclination_error", "semi_major_axis", "semi_major_axis_error", "t_periastron", "arg_periastron", "pos_ascending_node", "tuwe", "astrometric_jitter", "flags"]
f = pq.ParquetFile("data/planets/eb/NssTwoBodyOrbit.parquet"); C = [c for c in C if c in f.schema_arrow.names]
ids = pa.array(E.source_id.values); L = []
from collections import Counter; k = Counter(); al = 0
for i in range(f.num_row_groups):
    t = f.read_row_group(i, columns=C); t = t.filter(pc.is_valid(t["inclination"])); al += t.num_rows
    L.append(t.filter(pc.is_in(t["source_id"], ids)).to_pandas())
d = pd.concat(L).merge(E, on="source_id"); d.to_parquet("data/planets/eb/eb_nss.parquet")
print("orbits with inclination", al, "of eclipsing binaries", len(d)); print(d.solution_type.value_counts())
