"""DESI DR1 coadd spectrum by position. usage: desicoord.py <survey> <program> <healpix> <ra> <dec> <out.csv>"""
import sys; sys.path.insert(0, "programs/lensing"); import numpy as np, pandas as pd, desispec as D; from astropy.io import fits
sv, pr, hp, ra, de, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), sys.argv[6]
h = fits.open(D.Http(f"https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/healpix/{sv}/{pr}/{hp//100}/{hp}/coadd-{sv}-{pr}-{hp}.fits"), memmap=False, lazy_load_hdus=True); m = h["FIBERMAP"].data; d = np.hypot((m["TARGET_RA"] - ra) * np.cos(np.radians(de)), m["TARGET_DEC"] - de) * 3600; i = int(np.argmin(d)); print("distance", d[i], "targetid", m["TARGETID"][i], {k: m[k][i] for k in ("COADD_EXPTIME", "FLUX_G", "FLUX_R", "FLUX_Z") if k in m.names}); o = []
for b in "BRZ": o.append(pd.DataFrame(dict(arm=b, wave=h[b + "_WAVELENGTH"].data.astype(float), flux=np.asarray(h[b + "_FLUX"].section[i:i + 1]).ravel().astype(float), ivar=np.asarray(h[b + "_IVAR"].section[i:i + 1]).ravel().astype(float))))
pd.concat(o).to_csv(out, index=False)
