"""DPAC orbits and masses of everything within 100 pc (bulk files), to extend the dark companion census below the reach of my long-period fits. Output data/dynamics/vol/nss.parquet, nssm.parquet"""
import sys, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import bulkrows as B
def cols(P, want):
    B.index(P); have = open(B.I + P.strip("/").replace("/", "_") + ".cols").read().split(); print(P, [k for k in want if k not in have], flush=True); return [k for k in want if k in have]
if __name__ == "__main__":
    c = "source_id ra dec solution_type subtype period period_error eccentricity eccentricity_error parallax parallax_error significance gof flags semi_amplitude_primary semi_amplitude_primary_error semi_amplitude_secondary a_thiele_innes b_thiele_innes f_thiele_innes g_thiele_innes mass_function astrometric_jitter center_of_mass_velocity".split()
    F = []
    for P in ("Non-single_stars/NssTwoBodyOrbit/", "Non-single_stars/NssMultipleOrbits/"): d = B.scan(P, "parallax > 9.5", cols(P, c), 1); d["table"] = P.split("/")[1]; F.append(d); print(P, len(d), flush=True)
    a = pd.concat(F); a.to_parquet("data/dynamics/vol/nss.parquet")
    P = "Non-single_stars/NssMasses/"; ids = a.source_id.unique(); lo = "m1 is not null"; c = "source_id m1 m1_lower m1_upper m2 m2_lower m2_upper fluxratio fluxratio_lower fluxratio_upper combination_method m1_ref flag".split(); m = B.scan(P, "m2 > 0.9 or m2_lower > 0.9 or m2_upper > 1.2", cols(P, c), 1); m.to_parquet("data/dynamics/vol/nssm.parquet"); print(len(a), len(ids), len(m)); print(a.solution_type.value_counts().head(12)); print(m.combination_method.value_counts().head(20))
