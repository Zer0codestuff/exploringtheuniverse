"""HST snapshot programme 17455 (144 quasars, WFC3/UVIS F475W and F625W, 3 x 150 s each): downloads the flt frames one by one from MAST and keeps only a cutout of 161 pixels around the quasar.
usage: hstsnap.py [programme] -> data/lensing/qso/hst/snap/<target>.pkl"""
import sys, os, io, json, time, pickle, requests, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); from astropy.io import fits; from astropy.wcs import WCS; from concurrent.futures import ThreadPoolExecutor
P = sys.argv[1] if len(sys.argv) > 1 else "17455"; O = "data/lensing/qso/hst/snap/"
def esa(q):
    r = requests.post("https://hst.esac.esa.int/tap-server/tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=200); return pd.read_csv(io.StringIO(r.text))
def one(a):
    t, g = a; f = f"{O}{t.replace('/', '_')}.pkl"
    if os.path.exists(f): return
    R = []
    for r in g.itertuples():
        for k in range(4):
            try:
                b = requests.get("https://mast.stsci.edu/api/v0.1/Download/file", params=dict(uri=f"mast:HST/product/{r.observation_id}_flt.fits"), timeout=200)
                if b.status_code == 404: b = None; break
                b.raise_for_status(); h = fits.open(io.BytesIO(b.content)); break
            except Exception as e: b = None; time.sleep(5)
        if b is None: print(t, r.observation_id, "no file", flush=True); continue
        for i in range(1, len(h)):
            if h[i].name != "SCI" or h[i].data is None: continue
            d = h[i].data; hd = h[i].header; w = WCS(hd, h); hd0 = h[0].header; ra, de = hd0["RA_TARG"], hd0["DEC_TARG"]; x, y = w.all_world2pix([[ra, de]], 0)[0]; x, y = int(round(x)), int(round(y))
            if not (30 < x < d.shape[1] - 30 and 30 < y < d.shape[0] - 30): continue
            a0, b0 = max(0, y - 80), max(0, x - 80); s = (slice(a0, y + 81), slice(b0, x + 81)); v = h[i].ver; R.append(dict(id=r.observation_id, filt=r.filter, date=hd0["DATE-OBS"], exp=hd0["EXPTIME"], ra=ra, dec=de, x0=b0, y0=a0, xt=x, yt=y, sci=d[s].astype("f4"), err=h["ERR", v].data[s].astype("f4"), dq=h["DQ", v].data[s], cd=w.pixel_scale_matrix, wcs=hd.tostring(), chip=hd.get("CCDCHIP")))
    pickle.dump(R, open(f, "wb")); print(t, len(R), flush=True)
if __name__ == "__main__":
    L = esa(f"select observation_id, filter, target_name, ra, dec from ehst.archive where proposal_id='{P}' and instrument_name='WFC3/UVIS'"); L = L[L.observation_id.str.len().eq(9) & L.observation_id.str.endswith("q")]; print(len(L), L.target_name.nunique(), flush=True)
    with ThreadPoolExecutor(3) as p: list(p.map(one, list(L.groupby("target_name"))))
    print("DONE")
