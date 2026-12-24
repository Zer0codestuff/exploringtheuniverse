"""Goal G, held-out test 1: orbits and hosts of 3.6 to 5 mas -> data/dynamics/par/held/. Steps: get (orbits, hosts, photometry). The analysis is parheldopen.py"""
import sys, os, time; sys.path[:0] = ["programs/dynamics", "."]; import numpy as np, pandas as pd; from concurrent.futures import ThreadPoolExecutor; import parlight as L; from gdr4 import tap; D = "data/dynamics/par/held/"; os.makedirs(D, exist_ok=True)
C = "source_id, solution_type, subtype, period, period_error, eccentricity, eccentricity_error, semi_major_axis, semi_major_axis_error, a_thiele_innes, b_thiele_innes, f_thiele_innes, g_thiele_innes, parallax, parallax_error, significance, ra, dec"
if not os.path.exists(D + "orb.parquet"):
    with ThreadPoolExecutor(3) as x: E = np.arange(3.6, 5.001, .05).round(2); q = pd.concat([z for z in x.map(lambda b: L.tapr(f"select {C} from gaiadr4.nss_two_body_orbit where parallax > {b[0]} and parallax <= {b[1]}"), list(zip(E[:-1], E[1:]))) if z is not None])
    q["alt"] = q.solution_type.astype(str).str.contains("Alternative"); q = q.sort_values("alt").drop_duplicates("source_id"); A, B, F, G = (q[c + "_thiele_innes"].astype(float) for c in "abfg"); u = (A**2 + B**2 + F**2 + G**2) / 2; v = A * G - B * F; q["a0"] = q.semi_major_axis.astype(float).fillna(np.sqrt(u + np.sqrt(np.maximum(u**2 - v**2, 0)))); q["Py"] = q.period / 365.25; q["A"] = q.a0 / q.parallax / q.Py**(2 / 3); q.to_parquet(D + "orb.parquet"); print("orbits", len(q), flush=True)
S = 2**59
def hosts(i):
    f = D + f"h{i:03d}.parquet"
    if not os.path.exists(f):
        z = L.tapr(f"select source_id, parallax, phot_g_mean_mag, bp_rp from gaiadr4.gaia_source where source_id between {i * S // 4} and {(i + 1) * S // 4 - 1} and phot_g_mean_mag < 13.8 and parallax > 3.6 and parallax <= 5")
        if z is not None: z.to_parquet(f); print("hosts", i, len(z), flush=True)
with ThreadPoolExecutor(3) as x: list(x.map(hosts, range(48)))
q = pd.read_parquet(D + "orb.parquet"); q = q[(q.A > .19) & q.Py.between(.05, 9)]; f = D + "phot.parquet"      # a dark 0.45 Msun gives more than 0.30 for every host used here
if not os.path.exists(f):
    c = q.source_id.tolist(); parts = [c[i:i + 1000] for i in range(0, len(c), 1000)]; print("orbits with enough pull", len(c), flush=True)
    with ThreadPoolExecutor(3) as x: z = pd.concat([a for a in x.map(lambda s: L.tapr("select source_id, phot_g_mean_mag, bp_rp from gaiadr4.gaia_source where source_id in (" + ",".join(map(str, s)) + ")"), parts) if a is not None])
    z.to_parquet(f)
q = q.merge(pd.read_parquet(f), on="source_id"); q["MG"] = q.phot_g_mean_mag + 5 * np.log10(q.parallax) - 10; q = q[q.MG.between(3.2, 6.3)]; q["M1"] = L.mass(q.MG.values); q["m2"] = L.m2dark(q.A.values, q.M1.values); q = q[q.m2.between(.45, 1.1) & q.M1.between(.8, 1.3)]; q["pmra"] = np.nan; q["pmdec"] = np.nan; print("candidates", len(q), flush=True); L.D = D; L.phot(q, "cand"); print("GOT", flush=True)
