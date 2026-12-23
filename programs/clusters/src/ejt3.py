"""Round 7, T3 for M2: the published selection on the DR4 parent sample (velocity stars within 6 deg), past against future. No orbit curvature needed (< 10 Myr; checked against ejorb)."""
import sys, os, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src", "programs/dynamics", "."]; import bulkrows as B, ejorb as O
D = "data/clusters/r7/"; d = pd.read_parquet(D + "M2_rv6.parquet"); d = d[(d.ruwe < 1.4) & d.parallax.notna() & (d.radial_velocity_error < 10)].reset_index(drop=True); p = D + "M2_rv6_bias.parquet"
if not os.path.exists(p): B.rows(B.GS, d.source_id.values, ["source_id", "tentative_parallax_bias"], 3).to_parquet(p)
d["plx"] = d.parallax - d.source_id.map(pd.read_parquet(p).set_index("source_id").tentative_parallax_bias); d = d[d.plx.notna()].reset_index(drop=True); RA, DE, D0, PM, RV, RT = 323.36258, -.82325, 11.69, (3.473, -2.166), -3.78, 110.8
k = 4.740470464; dv = d.radial_velocity - RV; x = (d.ra - RA) * np.cos(np.radians(DE)) * 60; y = (d.dec - DE) * 60; R = np.hypot(x, y); u, v = (d.pmra - PM[0]) * 1e3 / 60, (d.pmdec - PM[1]) * 1e3 / 60   # arcmin per Myr
ag = lambda sgn: (lambda t: np.hypot(x + u * t, y + v * t))(np.clip(-(x * u + y * v) / (u * u + v * v), *((-10, 0) if sgn < 0 else (0, 10))))
print("parent", len(d), "|dRV|>50:", (abs(dv) > 50).sum()); out = R > 32.6
c = O.cart(RA, DE, np.array([D0]), PM[0], PM[1], RV); res = {}
for sgn, lab in ((-1, "past"), (1, "future")):
    a = ag(sgn); s = (abs(dv) > 50) & (a < 32.6) & out; e = d[s].copy(); e["ang"] = a[s]; e["dv"] = dv[s]; f = 1.3; q = np.full(len(e), np.inf); db = np.zeros(len(e)); tb = np.zeros(len(e)); vb = np.zeros(len(e))
    for ds in np.arange(6, 18, .1):
        ok = abs(1 / ds - e.plx.values) < 3 * f * e.parallax_error.values; S = O.cart(e.ra.values, e.dec.values, np.full(len(e), ds), e.pmra.values, e.pmdec.values, e.radial_velocity.values) - c; X, V = S[:3], S[3:] * O.K; t = -(X * V).sum(0) / (V * V).sum(0); t = np.clip(t, *((-10, 0) if sgn < 0 else (0, 10))); m = np.sqrt(((X + V * t)**2).sum(0)) * 1e3; g = ok & (m < q); q[g] = m[g]; db[g] = ds; tb[g] = t[g]; vb[g] = np.sqrt((V[:, g]**2).sum(0)) / O.K
    e["q"], e["dcond"], e["t"], e["vrel"] = q, db, tb, vb; e["MG"] = e.phot_g_mean_mag - 5 * np.log10(np.maximum(db, .1) * 100); res[lab] = e; z = e[(e.q < RT)]
    print(lab, "angle<32.6':", len(e), "3D<rt with allowed distance:", len(z), "and |dRV|>200:", (abs(z.dv) > 200).sum(), "vrel>300:", (z.vrel > 300).sum(), "vrel>400:", (z.vrel > 400).sum()); print(z.sort_values("q")[["source_id", "phot_g_mean_mag", "bp_rp", "plx", "parallax_error", "dv", "ang", "q", "dcond", "t", "vrel", "MG"]].round(3).head(25).to_string(index=False)); e.to_parquet(D + f"M2_{lab}.parquet")
