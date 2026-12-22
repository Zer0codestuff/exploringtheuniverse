"""Astrometry-free check: fraction of giants whose DR4 radial-velocity scatter exceeds that of single stars, field against clusters.
Scatter = error * sqrt(2 n / pi). Reference scatter = median in bins of spectrum signal-to-noise and colour, from field and clusters together (equal weight)."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import compare as C
c, f = C.load(); O = []
for nm, d, v in (("cl", c, "rvcols"), ("field", f, "rvcols_field")):
    q = d[d.kind == "data"].drop_duplicates("source_id").set_index("source_id")[["cluster", "D", "phot_g_mean_mag", "bp_rp", "det", "P"]].join(pd.read_parquet(f"data/clusters/{v}.parquet").set_index("source_id")[["radial_velocity", "radial_velocity_error", "rv_nb_transits", "rvs_spec_sig_to_noise"]]); q["s"] = nm; O.append(q)
q = pd.concat(O); q = q[q.radial_velocity.notna() & (q.rv_nb_transits >= 8)]; q["MG"] = q.phot_g_mean_mag - 5 * np.log10(q.D * 100); q = q[q.MG > -2]
q["sc"] = q.radial_velocity_error * np.sqrt(q.rv_nb_transits * 2 / np.pi); q["b"] = np.round(np.log10(q.rvs_spec_sig_to_noise) * 6) / 6; m = q.groupby(["s", "b"]).sc.median().unstack(0); print(m.round(2).T.to_string())
q["med"] = q.b.map(m.min(axis=1)); q["ex"] = np.sqrt(np.maximum(q.sc ** 2 - q.med ** 2, 0)); q["x"] = q.sc / q.med; q["sg"] = [m.at[b, s] for b, s in zip(q.b, q.s)]; q["xo"] = q.sc / q.sg
print("astrometric detections with velocities, median scatter ratio:", q[q.det].groupby("s").x.median().round(2).to_dict(), " others", q[~q.det].groupby("s").x.median().round(2).to_dict())
for M in (3, 6, 20):
    for t in (2, 3):
        k = (q.med < M) & (q.x > t); a = q[q.med < M].groupby("s").size(); b = q[k].groupby("s").size().reindex(["cl", "field"]).fillna(0); p = b / a; w = q[(q.med < M)]
        # same signal-to-noise mix: weight field stars to the cluster distribution over the bins
        r = w.assign(v=w.x > t).groupby(["b", "s"]).v.mean().unstack(); n = w[w.s == "cl"].groupby("b").size(); fw = (r["field"].reindex(n.index) * n).sum() / n.sum(); print(f"scatter > {t} x single, single scatter < {M} km/s: clusters {int(b['cl'])}/{a['cl']} = {100*p['cl']:.2f}%  field {int(b['field'])}/{a['field']} = {100*p['field']:.2f}% (matched {100*fw:.2f}%)  ratio {fw/max(p['cl'],1e-9):.1f}")
