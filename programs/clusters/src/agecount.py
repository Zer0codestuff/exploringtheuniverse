"""Round 8, new question: DR4 orbits that give both masses without a stellar model. Whole NssTwoBodyOrbit, needed columns -> data/clusters/r8/nss/ (checkpoint per file)"""
import sys, os, glob, numpy as np, pandas as pd, time; from concurrent.futures import ThreadPoolExecutor
sys.path[:0] = ["programs/clusters/src", "programs/dynamics", "."]; import ejbulk as E, bulkrows as B, re, requests
P = "Non-single_stars/NssTwoBodyOrbit/"; O = "data/clusters/r8/nss2/"; os.makedirs(O, exist_ok=True); E.P = P; E.O = O
E.W = "source_id solution_type parallax parallax_error pmra pmdec ra dec period period_error eccentricity eccentricity_error inclination inclination_error semi_major_axis semi_major_axis_error semi_amplitude_primary semi_amplitude_primary_error semi_amplitude_secondary semi_amplitude_secondary_error center_of_mass_velocity center_of_mass_velocity_error mass_ratio mass_ratio_error significance gof pos_ascending_node pos_ascending_node_error arg_periastron rv_n_good_obs_primary rv_n_good_obs_secondary tuwe".split()
L = [(f, int(n)) for f, n in re.findall(r"(data/\S+?\.parquet)\s+(\d+)", requests.get(B.HOST + P + "_data_file_sizes.txt", timeout=60).text)]; t = time.time()
with ThreadPoolExecutor(12) as ex: n = sum(ex.map(E.one, L))
d = pd.concat([pd.read_parquet(f) for f in glob.glob(O + "*.parquet")], ignore_index=True); print(len(L), len(d), "%.0f s" % (time.time() - t)); print(d.solution_type.value_counts().to_string())
