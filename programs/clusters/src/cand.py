"""Apply the frozen candidate rule to a vet table and list everything near it. cand.py vet.parquet"""
import sys, numpy as np, pandas as pd
v = pd.read_parquet(sys.argv[1]).drop_duplicates("source_id").set_index("source_id"); s = pd.read_parquet("data/clusters/stars.parquet").set_index("source_id")
v = v.drop(columns="D").join(s); v = v[v.mem]; al = np.zeros(len(v), bool)
for n in range(1, 7): al |= (abs(v.P * n - 1) < .03) | (abs(v.P_h23 * n - 1) < .03)
v["alias"] = al; pd.set_option("display.width", 260)
C = ["cluster", "phot_g_mean_mag", "bp_rp", "rrh", "ruwe", "dv", "sig0", "drv", "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude", "n", "S_free", "S_h23", "S_h123", "P", "P_h23", "e", "a", "A", "Amin9", "Amin25", "s2", "S_free0", "plx_free"]
b = v[(v.S_h23 > 50) & (v.s2 < 1.6)]; print("members vetted", len(v), "S_h23>50 & s2<1.6:", len(b), "not alias:", (~b.alias).sum())
c = b[~b.alias & (b.Amin9 > 1)]; print("CANDIDATES", len(c)); print(c.sort_values("S_h23", ascending=False)[C].round(2).to_string())
w = b[~b.alias & (b.Amin9 <= 1)]; print("light companions", len(w)); print(w.sort_values("Amin9", ascending=False)[C].head(25).round(2).to_string())
