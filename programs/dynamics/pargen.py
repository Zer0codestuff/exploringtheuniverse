"""Goal G: DR4 orbits of the positions within 125 pc, with the size of the light-centre orbit and photometry -> data/dynamics/par/orb.parquet"""
import sys; sys.path.insert(0, "."); import numpy as np, pandas as pd; from gdr4 import tap; D = "data/dynamics/par/"
import glob, time
C = "source_id, solution_type, subtype, period, period_error, eccentricity, eccentricity_error, semi_major_axis, semi_major_axis_error, a_thiele_innes, b_thiele_innes, f_thiele_innes, g_thiele_innes, parallax, parallax_error, significance, semi_amplitude_primary, inclination, ra, dec"; R = []
E = np.r_[8, 8.5, 9, 9.5, 10, 11, 12, 13.5, 15.5, 18, 22, 30, 1000]
for lo, hi in zip(E[:-1], E[1:]):
    for k in range(6):
        try: R.append(tap.tap(f"select {C} from gaiadr4.nss_two_body_orbit where parallax > {lo} and parallax <= {hi}")); print(lo, hi, len(R[-1]), flush=True); break
        except Exception as e: print(repr(e)[-120:], flush=True); time.sleep(20 * (k + 1))
q = pd.concat(R); f = pd.concat([pd.read_parquet(x) for x in sorted(glob.glob("data/dynamics/hw/s5/*.parquet"))]).drop_duplicates("source_id").set_index("source_id"); h = pd.read_parquet("data/dynamics/vol/accphot.parquet").drop_duplicates("source_id").set_index("source_id"); print(list(f.columns), list(h.columns))
for c in ("phot_g_mean_mag", "bp_rp"): q[c] = q.source_id.map(f[c]).fillna(q.source_id.map(h[c])) if c in h else q.source_id.map(f[c]); print(len(q), q.solution_type.value_counts().to_dict())
A, B, F, G = (q[c + "_thiele_innes"].astype(float) for c in "abfg"); u = (A**2 + B**2 + F**2 + G**2) / 2; v = A * G - B * F; q["a0"] = q.semi_major_axis.astype(float).fillna(np.sqrt(u + np.sqrt(np.maximum(u**2 - v**2, 0)))); q["Py"] = q.period / 365.25; q["A"] = q.a0 / q.parallax / q.Py**(2 / 3); q.to_parquet(D + "orb.parquet"); print(q[["a0", "A", "Py"]].describe().round(3)); print(q.groupby("solution_type")[["a0"]].count())
