"""Gaia DR4 ids and columns of the Hubble targets (programme 17455) that are not in sample S -> data/lensing/qso/hst/ids.csv (one row appended per target, restarts where it stopped)."""
import os, sys; sys.path.insert(0, "."); import pandas as pd
from gdr4 import tap
h = pd.read_csv("data/lensing/qso/hst/snapfit_gaia.csv"); O = "data/lensing/qso/hst/ids.csv"; done = set(pd.read_csv(O).name) if os.path.exists(O) else set(); d = .0006
q = h[(h.source_id == 0) & ~h.name.isin(done)].dropna(subset=["ra"])
for i in range(0, len(q), 6):
    k = q.iloc[i:i + 6]
    try: t = pd.concat([tap.tap(f"select source_id,ra,dec,phot_g_mean_mag,ruwe,ipd_gof_harmonic_amplitude,ipd_frac_multi_peak,parallax,parallax_error,pmra,pmdec from gaiadr4.gaia_source where dec>{r.dec-d} and dec<{r.dec+d} and ra>{r.ra-d} and ra<{r.ra+d}").assign(name=r["name"]) for _, r in k.iterrows()])
    except Exception as e: print("fail", str(e)[:80], flush=True); continue
    t.to_csv(O, mode="a", header=not os.path.exists(O), index=False); print(i, len(t), flush=True)
