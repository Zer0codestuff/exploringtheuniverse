"""What DR4 does to the 61 published encounters inside 1 pc (Bailer-Jones 2022). Output data/dynamics/bj22_class.csv"""
import numpy as np, pandas as pd, census_sum as C
b = C.b[C.b.d < 1][["source_id", "t", "d", "rv", "Plx", "e_RV", "Gmag"]].copy(); b["plx3"] = pd.to_numeric(b.Plx); b["erv3"] = pd.to_numeric(b.e_RV)
q = b.merge(C.e[["source_id", "plx", "d50", "d05", "d95", "t50", "radial_velocity", "radial_velocity_error", "rv_expected_sig_to_noise", "preal", "ruwe"]], on="source_id", how="left").merge(C.c[["source_id", "ds", "d05", "d50", "d95", "p100", "w"]].rename(columns=dict(d05="c05", d50="c50", d95="c95")), on="source_id", how="left"); m = pd.read_parquet("data/dynamics/bj22_missing.parquet").set_index("source_id")
new = {4763293626627587840: ("velocity", "new id 4763293626629498880, RV -91 -> -18.6"), 4116451378388951424: ("parallax", "new id 4116451382893433856, plx 11.9 -> 0.14 mas"), 4536673181955253504: ("velocity", "new id 4536673181957094272, no DR4 velocity"), 3320184202856435840: ("parallax", "plx 123 mas withdrawn, RV withdrawn"), 3443909634992792320: ("resolved pair", "now two stars (14.07, 14.88 mag); d not recomputed"), 6726602067616477056: ("binary", "DR4 gives an orbit model only"), 6224087389269263488: ("inside 1 pc", "new id 6224087389270317312, 0.89 pc"), 2020810807491120896: ("parallax", "new id 2020810807494511360, plx 8.2 -> 0.5 mas"), 3676827188919831936: ("binary", "DR4 gives an orbit model only"), 5614610776700908672: ("parallax", "new id 5614610776703184640, plx 15.4 -> 0.57 mas"), 4041250662947214464: ("parallax", "plx withdrawn")}
def cl(r):
    if r.source_id == 510911618569239040: return "companion", "HD 7977: 2.5 pc once its companion is included"
    if r.source_id in new: return new[r.source_id]
    if r.source_id in m.index:
        z = m.loc[r.source_id]
        if np.isnan(z.radial_velocity): return "velocity", "DR4 withdrew the velocity (%.0f km/s, S/N %.1f)" % (r.rv, z.rv_expected_sig_to_noise)
        return "velocity", "RV %.0f -> %.0f" % (r.rv, z.radial_velocity)
    if abs(r.radial_velocity - r.rv) > 15 and r.d50 > 1: return "velocity", "RV %.0f -> %.0f" % (r.rv, r.radial_velocity)
    if r.d50 < 1: return "inside 1 pc", "%.2f pc" % r.d50
    return "moved outside", "%.2f -> %.2f pc" % (r.d, r.d50)
q[["fate", "note"]] = [cl(r) for r in q.itertuples()]; q.to_csv("data/dynamics/bj22_class.csv", index=False); print(q.fate.value_counts()); print(q[["source_id", "Gmag", "t", "d", "rv", "erv3", "d50", "preal", "ds", "c05", "c50", "c95", "p100", "fate", "note"]].round(2).to_string())
