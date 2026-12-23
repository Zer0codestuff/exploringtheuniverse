"""Panel of archive cutouts around a position, north up, all on one grid. usage: showcut.py <name> <ra> <dec> <out.png> [half size arcsec]"""
import sys, glob, warnings; warnings.simplefilter("ignore"); import numpy as np; from astropy.io import fits; from astropy.wcs import WCS; from scipy.ndimage import map_coordinates; import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
def grid(f, ra, de, H=8, px=.1, ext=None):
    for h in fits.open(f):
        if h.data is None or h.data.ndim != 2: continue
        w = WCS(h.header); g = np.arange(-H, H + px / 2, px); E, N = np.meshgrid(-g, g); x, y = w.all_world2pix(ra + E / 3600 / np.cos(np.radians(de)), de + N / 3600, 0)
        if x.min() < 3 or y.min() < 3 or x.max() > h.data.shape[1] - 4 or y.max() > h.data.shape[0] - 4: continue
        d = h.data.astype(float); s = np.median(d[np.isfinite(d)]); return map_coordinates(np.nan_to_num(d, nan=s), [y, x], order=3) - s, 1.4826 * np.median(np.abs(d[np.isfinite(d)] - s)), h
    return None
if __name__ == "__main__":
    nm, ra, de = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]); H = float(sys.argv[5]) if len(sys.argv) > 5 else 8; F = [f for f in sorted(glob.glob(f"data/lensing/qso/cadc/{nm}/*.fits")) if "weight" not in f]; P = [(f, grid(f, ra, de, H)) for f in F]; P = [p for p in P if p[1]]
    n = len(P); f, ax = plt.subplots((n + 4) // 5, 5, figsize=(20, 4.2 * ((n + 4) // 5))); 
    for a, (nme, (im, s, h)) in zip(np.ravel(ax), P): a.imshow(im, origin="lower", extent=[H, -H, -H, H], cmap="gray_r", vmin=-2 * s, vmax=np.percentile(im, 99.3)); a.set_title(nme.split("/")[-1][:14] + " " + str(h.header.get("FILTER", "")) + " " + str(h.header.get("SEEING", h.header.get("IQFINAL", "")))[:5]); a.plot(1.24 * -1 + 0, .43, "r+")
    f.tight_layout(); f.savefig(sys.argv[4], dpi=55)
