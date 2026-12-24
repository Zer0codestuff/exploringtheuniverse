"""Controls for the star test of J0111+1713: same fit on DESI DR1 quasars of z 2.0 to 2.4. usage: startest.py <first> <last neighbour pixel> <out>"""
import sys, os; N = "nodes/gaia-dr4-quasar-pairs-hubble-check"; sys.path.insert(0, N); import numpy as np, pandas as pd, healpy as hp, requests; from astropy.io import fits; import star as D
DM = 21.37 - 19.306; V = np.arange(-600, 601, 25); a, b, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]; c = np.array(hp.pix2vec(64, 19782, nest=True)); near = hp.query_disc(64, c, np.radians(12), nest=True); near = near[np.argsort(-(np.array(hp.pix2vec(64, near, nest=True)).T @ c))][a:b]
U = "https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/healpix/main/dark/"; O = []
def one(d, r, dm, tid, z, p, G=None):
    for k in "GK": x = D.test(d, r + dm, k, V); O.append(dict(tid=tid, pix=p, z=z, r=r, k=k, **{f"b{v}": q[0] for v, q in zip(V, x)}, sig=x[len(V) // 2, 1]))
for p in near:
    u = f"{U}{p//100}/{p}/"
    if requests.head(u + f"redrock-main-dark-{p}.fits", timeout=60).status_code != 200: continue
    try:
        R = fits.open(D.Http(u + f"redrock-main-dark-{p}.fits"), memmap=False, lazy_load_hdus=True); q = R["REDSHIFTS"].data; F = R["FIBERMAP"].data; r = 22.5 - 2.5 * np.log10(np.clip(F["FLUX_R"], 1e-3, None)); k = (q["SPECTYPE"] == "QSO") & (q["ZWARN"] == 0) & (q["Z"] > 2.0) & (q["Z"] < 2.4) & (r > 18.7) & (r < 20.0) | (q["TARGETID"] == 39628196005544736)
        for i in np.flatnonzero(k): one(D.spectrum(p, q["TARGETID"][i]), r[i], DM, q["TARGETID"][i], q["Z"][i], p)
    except Exception as e: print(p, repr(e)[:150], flush=True); continue
    print(p, len(O) // 2, flush=True); pd.DataFrame(O).to_csv(out, index=False)
