"""Control orbits: every DR4 'Orbital' solution not in the eclipsing table, P 80 to 2500 d, significance > 12 -> data/planets/eb/ctlorb.parquet"""
import numpy as np, pandas as pd, pyarrow.parquet as pq, pyarrow.compute as pc, pyarrow as pa
E = pa.array(pd.read_parquet("data/planets/eb/VariEclipsingBinary.parquet", columns=["source_id"]).source_id.values)
C = ["source_id", "solution_type", "significance", "gof", "parallax", "parallax_error", "period", "period_error", "eccentricity", "inclination", "inclination_error", "semi_major_axis", "semi_major_axis_error", "ref_flux_g", "ra", "dec", "astrometric_n_good_obs_al"]
f = pq.ParquetFile("data/planets/eb/NssTwoBodyOrbit.parquet"); L = []
for i in range(f.num_row_groups):
    t = f.read_row_group(i, columns=C); k = pc.and_(pc.equal(t["solution_type"], "Orbital"), pc.and_(pc.greater(t["significance"], 12), pc.and_(pc.greater(t["period"], 80), pc.less(t["period"], 2500)))); t = t.filter(k); L.append(t.to_pandas())
d = pd.concat(L); d["eb"] = np.isin(d.source_id.values, E.to_numpy()); d["g"] = 25.6874 - 2.5 * np.log10(d.ref_flux_g); d.to_parquet("data/planets/eb/ctlorb.parquet"); print(len(d), d.eb.sum(), d.g.describe())
