"""Goal G: all DR4 orbits within 200 pc (parallax > 5 mas) and the host stars -> data/dynamics/par/orb5.parquet, hosts.parquet
Hosts: main-sequence stars with M_G 3.2 to 6.3 (about 0.75 to 1.3 Msun), from the local copy of gaia_source with parallax > 5, plus stars with NULL parallax there (binaries) through the parallax of their orbit."""
import sys, glob, time; sys.path.insert(0, "."); import numpy as np, pandas as pd, pyarrow.parquet as pq; from gdr4 import tap; D = "data/dynamics/par/"
C = "source_id, solution_type, subtype, period, period_error, eccentricity, eccentricity_error, semi_major_axis, semi_major_axis_error, a_thiele_innes, b_thiele_innes, f_thiele_innes, g_thiele_innes, parallax, parallax_error, significance, semi_amplitude_primary, inclination, ra, dec"; R = []
E = np.r_[np.arange(5, 6.6, .1), np.arange(6.6, 8.01, .2), 8.5, 9, 9.5, 10, 11, 12, 13.5, 15.5, 18, 22, 30, 1000].round(2)
for lo, hi in zip(E[:-1], E[1:]):
    for k in range(6):
        try: R.append(tap.tap(f"select {C} from gaiadr4.nss_two_body_orbit where parallax > {lo} and parallax <= {hi}")); print(lo, hi, len(R[-1]), flush=True); break
        except Exception as e: print(repr(e)[-120:], flush=True); time.sleep(20 * (k + 1))
q = pd.concat(R); q["alt"] = q.solution_type.astype(str).str.contains("Alternative"); q = q.sort_values("alt").drop_duplicates("source_id"); ids = set(q.source_id)
S = []; H = []; F_ = []
for f in sorted(glob.glob("data/dynamics/hw/s5/*.parquet")):
    y = pq.read_table(f, columns=["source_id", "phot_g_mean_mag"], filters=[("parallax", ">", 4.5)]).to_pandas(); F_ += y.source_id[y.source_id.isin(ids) & (y.phot_g_mean_mag >= 13.2)].tolist()
    x = pq.read_table(f, columns=["source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "phot_g_mean_mag", "bp_rp", "ruwe"], filters=[("parallax", ">", 4.9), ("phot_g_mean_mag", "<", 13.2)]).to_pandas(); S.append(x[x.source_id.isin(ids)]); mg = x.phot_g_mean_mag + 5 * np.log10(x.parallax) - 10; H.append(x[(x.parallax > 5) & mg.between(3.0, 6.5)])
S = pd.concat(S).drop_duplicates("source_id").set_index("source_id"); H = pd.concat(H).drop_duplicates("source_id"); print("hosts in gaia_source", len(H))
for c in ("phot_g_mean_mag", "bp_rp", "pmra", "pmdec"): q[c] = q.source_id.map(S[c])
A, B, F, G = (q[c + "_thiele_innes"].astype(float) for c in "abfg"); u = (A**2 + B**2 + F**2 + G**2) / 2; v = A * G - B * F; q["a0"] = q.semi_major_axis.astype(float).fillna(np.sqrt(u + np.sqrt(np.maximum(u**2 - v**2, 0)))); q["Py"] = q.period / 365.25; q["A"] = q.a0 / q.parallax / q.Py**(2 / 3)
q = q[~q.source_id.isin(F_)]; print("orbits", len(q), "without photometry", q.phot_g_mean_mag.isna().sum(), flush=True); m = q[q.phot_g_mean_mag.isna()].source_id.tolist(); T = []
for i in range(0, len(m), 1000):
    for k in range(6):
        try: T.append(tap.tap("select source_id, phot_g_mean_mag, bp_rp from gaiadr4.gaia_source where source_id in (" + ",".join(map(str, m[i:i + 1000])) + ")")); break
        except Exception as e: print(repr(e)[-120:], flush=True); time.sleep(20)
T = pd.concat(T).drop_duplicates("source_id").set_index("source_id")
for c in ("phot_g_mean_mag", "bp_rp"): q[c] = q[c].fillna(q.source_id.map(T[c]))
q["MG"] = q.phot_g_mean_mag + 5 * np.log10(q.parallax) - 10; q.to_parquet(D + "orb5.parquet"); H.to_parquet(D + "hosts.parquet"); print(len(q), q.phot_g_mean_mag.isna().sum(), q[q.MG.between(3.2, 6.3)].shape, H.source_id.isin(ids).sum())
