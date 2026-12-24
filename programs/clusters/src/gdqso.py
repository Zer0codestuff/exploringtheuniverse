"""Round 9b: is the DR4 proper motion error right at the magnitudes and places of GD-1? Quasars must not move. Chance selection of quasars near the stream."""
import sys, numpy as np, pandas as pd; sys.path.insert(0, "."); from gdr4 import tap
O = "data/clusters/r10/"; s = pd.read_parquet(O + "stars.parquet").dropna(subset=["source_id"]); H = sorted(set((s.source_id.astype("int64").values >> 49).tolist())); out = []; print("level 5 pixels", len(H))
for k in range(0, len(H), 12):
    w = " or ".join("(q.source_id between %d and %d)" % (h << 49, ((h + 1) << 49) - 1) for h in H[k:k + 12]); out.append(tap.tap_async("select g.source_id,g.pmra,g.pmdec,g.pmra_error,g.pmdec_error,g.pmra_pmdec_corr,g.parallax,g.parallax_error,g.phot_g_mean_mag as g,g.bp_rp,g.ruwe,g.ipd_frac_multi_peak,g.astrometric_excess_noise from gaiadr4.qso_candidates as q join gaiadr4.gaia_source as g on g.source_id=q.source_id where g.phot_g_mean_mag<20.3 and g.pmra is not null and q.classprob_dsc_combmod_quasar>0.99 and (%s)" % w))
d = pd.concat(out).drop_duplicates("source_id"); d.to_parquet(O + "qso.parquet"); print(len(d))
