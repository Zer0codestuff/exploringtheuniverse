"""Euclid DR1 VIS mosaic cutouts (AWS bucket of IRSA, range requests) around our objects -> data/lensing/qso/euclid/<source_id>.pkl: image, rms, flag (161 px of 0.1 arcsec), PSF stamp of the grid nearest to it. usage: euclidcut.py [source_ids]"""
import sys, os, re, pickle, requests, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); sys.path.insert(0, "programs/lensing"); from desispec import Http; from astropy.io import fits; from astropy.wcs import WCS
O = "data/lensing/qso/euclid/"; os.makedirs(O, exist_ok=True); U = "https://nasa-irsa-euclid-dr1.s3.amazonaws.com/"
def keys(tile): t = requests.get(U, params={"list-type": 2, "prefix": f"dr1/MER/{tile}/VIS/"}, timeout=100).text; return re.findall(r"<Key>([^<]+)", t)
def cut(url, ra, de, n=80):
    h = fits.open(Http(url), memmap=False, lazy_load_hdus=True, use_fsspec=False); i = 0 if h[0].header.get("NAXIS", 0) == 2 else 1; w = WCS(h[i].header); x, y = w.all_world2pix([[ra, de]], 0)[0]; X, Y = int(round(x)), int(round(y)); d = h[i].section[Y - n:Y + n + 1, X - n:X + n + 1]; return np.asarray(d), x - X + n, y - Y + n, w.pixel_scale_matrix, h[i].header
if __name__ == "__main__":
    H = pd.read_csv("data/lensing/qso/euclid_hits.csv"); H = H[H.source_id.isin([int(a) for a in sys.argv[1:]])] if len(sys.argv) > 1 else H
    for r in H.itertuples():
        f = f"{O}{r.source_id}_{r.tile}.pkl"
        if os.path.exists(f): continue
        K = keys(r.tile); o = dict(ra=r.ra, dec=r.dec, tile=r.tile)
        for k in K:
            n = k.split("/")[-1]; t = "img" if "BGSUB-MOSAIC-VIS" in n else "rms" if "RMS" in n else "flag" if "VIS-FLAG" in n else None
            if t and n.endswith("fits"):
                try: d, x, y, cd, hd = cut(U + k, r.ra, r.dec); o[t] = d; o["x"], o["y"], o["cd"] = x, y, cd; 
                except Exception as e: print(r.source_id, n, repr(e)[:100])
                if t == "img": o["zp"] = {q: hd.get(q) for q in ("MAGZERO", "MAGZEROP", "EXPTIME", "GAIN", "DATE-OBS", "BUNIT")}
        pickle.dump(o, open(f, "wb")); print(r.source_id, r.tile, [k.split("/")[-1][:34] for k in K] if r.Index == H.index[0] else "", o.get("zp"), o["img"].shape if "img" in o else None, flush=True)
