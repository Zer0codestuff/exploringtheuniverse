"""Put the new light test into nodes/dark-companions-100pc: columns p_dark_A, p_dark_B, K_light, K_light_B in both tables, and the quiet neighbours of the named heavy stars (heavy_light.csv.gz)"""
import sys; sys.path[:0] = ["programs/dynamics", "."]
import numpy as np, pandas as pd, lightfam as F, lightstar as S, lightstar_run as R
N = "nodes/dark-companions-100pc/"; A, B = (pd.read_parquet(F.O + f"census{v}.parquet").set_index("source_id") for v in ("", "_B"))
for f in ("orbits.csv", "orbits_200pc.csv"):
    d = pd.read_csv(N + f); d["p_dark_A"] = d.source_id.map(A.pdark).round(3); d["p_dark_B"] = d.source_id.map(B.pdark).round(3); d["K_light"] = d.source_id.map(A.xK).round(4); d["K_light_B"] = d.source_id.map(B.xK).round(4); d.to_csv(N + f, index=False); print(f, len(d), d.p_dark_A.notna().sum())
MA = {6706374111666408960: (.85, .82), 5814431415723089792: (.72, .77), 1522039450816350336: (1.01, .657), 4633684295458208128: (.87, .77), 5219699838168437504: (1.18, .75), 4077255953522605824: (.89, .80), 5267151117889973504: (.60, .84), 2182400190235793536: (.968, .608)}      # host mass and measured pull (joint fits)
q = pd.read_parquet(F.O + "quiet.parquet"); q = q[q.azero_gspphot.notna()].reset_index(drop=True); T = [t for t in R.T[:7]] + [R.T[8]]; d, r = S.star([t[1] for t in T], [t[2] for t in T], [t[3] for t in T])
m, e = F.clean(q); mm, ee = F.clean(d); X = lambda m, p, a: np.c_[(m[:, 1] - m[:, 2] - .42 * a) / .03, (m[:, 0] + 5 * np.log10(p) - 10 - .83 * a) / .25, a / .15]; TX = X(m, q.parallax.values, q.azero_gspphot.clip(0).values); H = X(mm, d.plx.values, d.azero_gspphot.fillna(0).clip(0).values); o = []
for i, t in enumerate(T):
    j = np.argsort(np.sqrt(((TX - H[i])**2).sum(1)))[:60]; a = pd.DataFrame(m[j], columns=["G", "BP", "RP", "J", "H", "Ks", "W1", "W2"]); a.insert(0, "source_id", q.source_id.values[j]); a["parallax"] = q.parallax.values[j]; a["A0"] = q.azero_gspphot.values[j]; b = pd.DataFrame([[d.source_id[i], *mm[i, :3], *[d[k][i] for k in F.BN], d.plx[i], d.azero_gspphot.fillna(0)[i]]], columns=a.columns); a = pd.concat([b, a]); a.insert(0, "star", t[0]); a["M1"], a["A"] = MA[t[1]]; o.append(a)
pd.concat(o).round(5).to_csv(N + "heavy_light.csv.gz", index=False); pd.DataFrame(np.c_[F.MS, F.TS], columns=["mass", "G", "BP", "RP", "J", "H", "Ks", "W1", "W2"]).round(4).to_csv(N + "dwarfs.csv", index=False)
