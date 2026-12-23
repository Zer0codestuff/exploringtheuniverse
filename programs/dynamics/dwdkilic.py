"""Goal F positive control: known double white dwarfs with periods from Kilic et al. (arXiv:2612.36286, table 4) against the blind search"""
import re, sys; sys.path.insert(0, "programs/dynamics")
import numpy as np, pandas as pd, dwdr2 as R
T = sys.argv[1:]; s = pd.read_parquet("data/dynamics/dwd/sample.parquet"); q = pd.concat([R.stars(t) for t in T]); print("duplicated", q.source_id.duplicated().sum()); q = q.set_index("source_id")
L = "024323.67-143957.37 5.292;172740.51+102337.94 20.621;204922.92+262517.50 25.740;084457.81+453632.94 48.611;211927.07-030002.38 52.772;231443.05-073417.85 69.856;205650.56+062149.68 81.204;023117.04+285939.88 103.9;225123.02+293944.49 278.03;131257.90+580511.29 381.52;003045.78+273333.36 1500;192359.24+214103.62 1500;084417.70+750008.79 1500;233041.67+110206.43 1500".split(";"); A = []
for l in L: n, p = l.split(); m = re.match(r"(\d\d)(\d\d)([\d.]{5})([+-])(\d\d)(\d\d)([\d.]+)", n).groups(); A.append(("WDJ" + n[:4] + n[8:13], float(p), 15 * (int(m[0]) + int(m[1]) / 60 + float(m[2]) / 3600), (int(m[4]) + int(m[5]) / 60 + float(m[6]) / 3600) * (-1 if m[3] == "-" else 1), 20))
A += [("WD 0142+312", 44.432, 26.32, 31.50, 400), ("WD 1418-088", 87.5, 215.22, -9.02, 400), ("WD 2111+261", 219.55, 318.42, 26.34, 400), ("WD 1639+153", 1412.76, 250.41, 15.27, 400), ("WD 0128-387", 60.988, 22.60, -38.51, 400), ("WD 0216+143", 77.634, 34.80, 14.57, 400), ("WD 0101+048", 14.002, 15.94, 5.08, 400), ("HE 0131+0149", 45.526, 23.47, 2.08, 400)]
for n, p, ra, de, rad in A:
    d = np.hypot((s.ra - ra) * np.cos(np.radians(de)), s.dec - de) * 3600; k = s[d < rad]
    if not len(k): print(n, p, "not in the sample"); continue
    for i, g, x in zip(k.source_id, k.g, k.parallax):
        if i in q.index: x = q.loc[[i]].iloc[0]; print(f"{n} {p}: G {x.g:.1f} mine {x.P * 365.25:.2f} d, e {x.e:.2f}, z {x.z:.0f}, pull {x.A:.2f}, accepted {x.acc}, red {x.red}")
        else: print(n, p, f"G {g:.1f}, {1000 / x:.0f} pc: not searched")
