"""DESI DR1 spectrum of the wide white dwarf 312030267408341504 (TARGETID 39628473047715968), rows read by range request -> data/planets/hwd/desi_wide.npz"""
import numpy as np, fsspec; from astropy.io import fits
U = 'https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/healpix/main/bright/22/2217/coadd-main-bright-2217.fits'; T = 39628473047715968
h = fits.open(U, use_fsspec=True, fsspec_kwargs=dict(block_size=2 ** 20, cache_type='readahead'), lazy_load_hdus=True); f = h['FIBERMAP'].data; i = int(np.where(f['TARGETID'] == T)[0][0]); print(i, f['TARGET_RA'][i], f['TARGET_DEC'][i], {k: f[k][i] for k in ('COADD_NUMEXP', 'COADD_EXPTIME', 'EBV') if k in f.names}); o = {}
d = np.hypot((f['TARGET_RA'] - 13.4503) * .8686, f['TARGET_DEC'] - 29.70485) * 3600; print('targets within 30 arcsec', [(int(f['TARGETID'][j]), round(float(d[j]), 1)) for j in np.where(d < 30)[0]])
for a in 'BRZ': o['w' + a] = h[a + '_WAVELENGTH'].data; o['f' + a] = h[a + '_FLUX'].section[i, :]; o['i' + a] = h[a + '_IVAR'].section[i, :]
np.savez('data/planets/hwd/desi_wide.npz', **o); print({k: v.shape for k, v in o.items()}, [float(np.median(o['f' + a] * np.sqrt(o['i' + a]))) for a in 'BRZ'])
