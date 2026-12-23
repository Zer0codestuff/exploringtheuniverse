"""Wide view of drizzled Hubble files with north up. usage: hstwide.py out.png ra dec half_arcsec file..."""
import sys, numpy as np; from astropy.io import fits; from astropy.wcs import WCS; from scipy.ndimage import map_coordinates, gaussian_filter; import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ra, de, hw = map(float, sys.argv[2:5]); F = sys.argv[5:]; f, ax = plt.subplots(1, len(F), figsize=(6 * len(F), 6)); ax = np.atleast_1d(ax)
for a, n in zip(ax, F):
    h = fits.open(n); w = WCS(h[1].header); g = np.linspace(-hw, hw, 241); E, N = np.meshgrid(g[::-1], g); x, y = w.all_world2pix(ra + E / 3600 / np.cos(np.radians(de)), de + N / 3600, 0); d = np.nan_to_num(h[1].data); d = gaussian_filter(d, 1.2) if "F160W" != h[0].header.get("FILTER") else d; k = map_coordinates(d, [y, x], order=1); s = 1.48 * np.median(np.abs(k - np.median(k))); a.imshow(np.arcsinh((k - np.median(k)) / s / 2), origin="lower", cmap="gray_r", extent=[hw, -hw, -hw, hw], vmin=-1, vmax=5); a.set_title(str(h[0].header.get("FILTER"))); a.set_xlabel("E (arcsec)")
plt.tight_layout(); plt.savefig(sys.argv[1], dpi=55)
