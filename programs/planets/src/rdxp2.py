"""Calibrated BP/RP spectra (GaiaXPy, own environment data/planets/venv) -> data/planets/hv/xpcal2.npz"""
import numpy as np, pandas as pd; from gaiaxpy import calibrate; D = 'data/planets/hv/'
d = pd.read_parquet(D + 'xp2.parquet').drop_duplicates('source_id'); w = np.arange(340, 1001, 6.); c, s = calibrate(d, sampling=w, save_file=False, truncation=False); np.savez(D + 'xpcal2.npz', w=w, id=c.source_id.values, f=np.stack(c.flux.values), e=np.stack(c.flux_error.values)); print(len(c), 'XPCAL DONE')
