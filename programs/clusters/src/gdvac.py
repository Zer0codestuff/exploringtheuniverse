"""DESI DR1 stellar velocities (public table, first extension only) -> small parquet."""
import requests, numpy as np, pandas as pd, io, sys
from astropy.io import fits
U = "https://data.desi.lbl.gov/public/dr1/vac/dr1/mws/iron/v1.0/mwsall-pix-iron.fits"; W, N, O = 259, 6372607, 14400
head = requests.get(U, headers={"Range": f"bytes=0-{O-1}"}, timeout=120).content; h = fits.open(io.BytesIO(head), ignore_missing_end=True, lazy_load_hdus=True)[1]; dt = h.columns.dtype.newbyteorder(">"); assert dt.itemsize == W, dt.itemsize
K = ["VRAD", "VRAD_ERR", "LOGG", "TEFF", "FEH", "RVS_WARN", "REF_ID", "TARGET_RA", "TARGET_DEC", "TARGETID", "SN_R", "SUCCESS", "RR_SPECTYPE", "SURVEY", "PROGRAM", "PRIMARY"]; out = []; S = 200000
for a in range(0, N, S):
    n = min(S, N - a)
    for k in range(6):
        try: b = requests.get(U, headers={"Range": f"bytes={O+a*W}-{O+(a+n)*W-1}"}, timeout=300).content; assert len(b) == n * W; break
        except Exception as e: print(e, flush=True)
    r = np.frombuffer(b, dt); d = {}
    for c in K:
        x = r[c]; d[c] = np.char.decode(x) if x.dtype.kind == "S" else (x == ord("T") if c in ("SUCCESS", "PRIMARY") else x.astype(x.dtype.newbyteorder("=")))
    d = pd.DataFrame(d); out.append(d[(d.RVS_WARN == 0) & (d.VRAD_ERR < 12) & (d.RR_SPECTYPE == "STAR")])
    print(a, len(out[-1]), flush=True)
pd.concat(out).to_parquet("data/clusters/r10/desi/dr1.parquet")
