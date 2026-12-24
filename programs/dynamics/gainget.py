"""Goal H: orbits and hosts of 1.3 to 2 Msun at 2.5 to 5 mas -> data/dynamics/gain/{orb,hosts}.parquet. Restarts by itself (TAP cache, tiles)."""
import sys, os; sys.path[:0] = ["programs/dynamics", "."]; import numpy as np, pandas as pd; from concurrent.futures import ThreadPoolExecutor; import parlight as L; D = "data/dynamics/gain/"; S = 2**59 // 4
def host(j, n=16):
    """one sixteenth of a tile: the crowded tiles time out as a whole"""
    i, k = divmod(j, n); f, u = D + f"h{i:03d}.parquet", D + f"part/{i:03d}_{k:02d}.parquet"; os.makedirs(D + "part", exist_ok=True)
    if os.path.exists(f) or os.path.exists(u): return
    z = L.tapr(f"select source_id, ra, dec, parallax, pmra, pmdec, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, ruwe from gaiadr4.gaia_source where source_id between {i * S + k * S // n} and {i * S + (k + 1) * S // n - 1} and phot_g_mean_mag < 11.4 and parallax > 2.5 and parallax <= 5 and bp_rp between -0.05 and 0.65")
    if z is not None: z.to_parquet(u); print("part", i, k, len(z), flush=True)
C = "source_id, solution_type, period, eccentricity, eccentricity_error, semi_major_axis, semi_major_axis_error, a_thiele_innes, b_thiele_innes, f_thiele_innes, g_thiele_innes, parallax, significance, ra, dec, pmra, pmdec, pmra_error, pmdec_error, center_of_mass_velocity, center_of_mass_velocity_error, inclination"
def orb(b): return L.tapr(f"select {C} from gaiadr4.nss_two_body_orbit where parallax > {b[0]} and parallax <= {b[1]} and period > 90 and period < 3300 and eccentricity < 0.7")
if __name__ == "__main__":
    with ThreadPoolExecutor(3) as x: list(x.map(host, range(48 * 16)))
    for i in range(48):
        p = [D + f"part/{i:03d}_{k:02d}.parquet" for k in range(16)]
        if not os.path.exists(D + f"h{i:03d}.parquet") and all(map(os.path.exists, p)): pd.concat([pd.read_parquet(f) for f in p]).to_parquet(D + f"h{i:03d}.parquet")
    E = np.arange(2.5, 5.001, .05).round(2)
    with ThreadPoolExecutor(3) as x: q = pd.concat([z for z in x.map(orb, list(zip(E[:-1], E[1:]))) if z is not None])
    q["alt"] = q.solution_type.astype(str).str.contains("Alternative"); q = q.sort_values("alt").drop_duplicates("source_id"); q.to_parquet(D + "orb.parquet"); print("orbits", len(q), "GOT", flush=True)
