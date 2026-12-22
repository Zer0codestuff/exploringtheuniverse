"""Direction test without a likelihood: angle between the motion relative to the LMC and the direction away from its centre, LMC field against mirror field."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics"]
import lmcnear as N
q = pd.read_parquet("data/dynamics/lmc/find.parquet"); f = 1 / np.cos(np.radians(q.th)); q["x"], q["y"] = q.rr - q.sr * f, q.rt - q.st * f; q["v"] = np.hypot(q.x, q.y) * N.K * N.DL / f; q["phi"] = np.degrees(np.arctan2(q.y, q.x)); q["ds"] = np.degrees(np.arccos(np.clip(np.sin(np.radians(q.dec)) * np.sin(np.radians(-72.8)) + np.cos(np.radians(q.dec)) * np.cos(np.radians(-72.8)) * np.cos(np.radians(q.ra - 13.2)), -1, 1)))
q["blue"] = q.bp_rp < -.08; q.to_parquet("data/dynamics/lmc/find.parquet"); b = np.arange(-180, 181, 30)
print("control HE 0437-5439:"); d = N.load("lmc"); h = d[(np.abs(d.ra - 69.83) < .05) & (np.abs(d.dec + 54.55) < .05)]; print(h[["source_id", "ra", "dec", "phot_g_mean_mag", "bp_rp", "th", "rr", "rt", "sr", "st", "ep", "ruwe"]].round(3).to_string())
for nm, c in (("all, th 6-31", q.th > 6), ("blue", (q.th > 6) & q.blue), ("blue, G<18.8", (q.th > 6) & q.blue & (q.phot_g_mean_mag < 18.8)), ("blue, >10 deg", (q.th > 10) & q.blue)):
    for lo, hi in ((250, 400), (400, 600), (600, 1000), (1000, 3000)):
        for F in ("lmc", "mir"): z = q[c & (q.field == F) & q.v.between(lo, hi) & (q.ds > 9)]; print("%-14s %4d-%4d %s %4d |" % (nm, lo, hi, F, len(z)), " ".join("%3d" % x for x in np.histogram(z.phi, b)[0]), "| within 15 deg:", (np.abs(z.phi) < 15).sum())
