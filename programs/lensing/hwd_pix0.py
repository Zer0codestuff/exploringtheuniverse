import sys, glob, os; sys.path.insert(0, "."); import numpy as np, pandas as pd; from gdr4.tap import tap
F = {}; 
for f in glob.glob("data/planets/win/*.npz"):
    try: m = np.load(f)["m"]; y = m[:, 11:] - m[:, 9:10]; F[int(os.path.basename(f)[:-4])] = (np.nanmedian(np.nansum(y, 1)), len(m), np.isfinite(m[:, 11:]).sum(1).max())
    except Exception as e: pass
d = pd.DataFrame(F, index=["flux", "n", "ns"]).T; h = d.loc[312030271703261440]; print(len(d), h.to_dict()); d = d[d.flux.between(.55 * h.flux, 1.8 * h.flux)]; print(len(d))
ids = d.index.tolist(); O = []
for i in range(0, len(ids), 150): O.append(tap("select source_id, phot_g_mean_mag as g, phot_bp_mean_mag-phot_rp_mean_mag as c, ruwe, ipd_frac_multi_peak as mp, ipd_gof_harmonic_amplitude as amp from gaiadr4.gaia_source where source_id in (%s)" % ",".join(map(str, ids[i:i + 150]))))
o = pd.concat(O).merge(d, left_on="source_id", right_index=True); o.to_csv("data/lensing/hwd/refwin.csv", index=False); print(o.describe().round(2).to_string()); k = (o.mp <= 1) & (o.amp < .08) & o.ruwe.between(.85, 1.15); print(k.sum(), (k & o.c.between(1.6, 3)).sum())
