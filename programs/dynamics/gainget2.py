"""Goal H control: 1.0 to 1.2 Msun at 3.6 to 5 mas: motions of single stars in 16 of 48 tiles, orbit solutions of the known companions with their own proper motion and systemic velocity"""
import sys, os; sys.path[:0] = ["programs/dynamics", "."]; import numpy as np, pandas as pd; from concurrent.futures import ThreadPoolExecutor; import parlight as L, gainget as Q; D = Q.D; S = Q.S
def host(i):
    f = D + f"s{i:03d}.parquet"
    if not os.path.exists(f):
        z = L.tapr(f"select source_id, ra, dec, parallax, pmra, pmdec, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, ruwe from gaiadr4.gaia_source where source_id between {i * S} and {(i + 1) * S - 1} and phot_g_mean_mag < 12.6 and parallax > 3.6 and parallax <= 5 and bp_rp between 0.4 and 1.1")
        if z is not None: z.to_parquet(f); print("sun", i, len(z), flush=True)
with ThreadPoolExecutor(3) as x: list(x.map(host, range(0, 48, 3)))
c = pd.read_csv("nodes/white-dwarf-partners-before-and-after/companions.csv.gz", low_memory=False, usecols=["source_id", "sample", "M1", "m2", "eccentricity"]); c = c[(c["sample"] == "new") & c.M1.between(.95, 1.25) & c.m2.between(.48, .75)]; l = c.source_id.tolist(); q = pd.concat([L.tapr(f"select {Q.C} from gaiadr4.nss_two_body_orbit where source_id in ({','.join(map(str, l[k:k + 500]))})") for k in range(0, len(l), 500)]); q = q[q.semi_major_axis.notna() | q.a_thiele_innes.notna()]; q["alt"] = q.solution_type.astype(str).str.contains("Alternative"); q.sort_values("alt").drop_duplicates("source_id").to_parquet(D + "sun_orb.parquet"); print("SUNGOT", len(l), flush=True)
