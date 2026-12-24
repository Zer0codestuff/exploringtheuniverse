"""Star test split at 4700 A for DESI and BOSS quasars. usage: startest3.py desi|boss <part 0..n-1> <n>  -> data/lensing/qso/star/split_*.csv"""
import sys; A = sys.argv[1:]; sys.argv = ["x"]; sys.path[:0] = ["programs/lensing", "nodes/gaia-dr4-quasar-pairs-hubble-check"]; import os, io, glob, time, numpy as np, pandas as pd, requests; from astropy.io import fits; from scipy.interpolate import BSpline; import star as D
Q = "data/lensing/qso/star/"; V = np.arange(-600, 601, 25); TT = {}
for k in "GK": h = fits.open(f"{Q}star_{k}.fits")[0]; T = h.data[0] * np.sign(np.median(h.data[0])); l = h.header["CRVAL1"] + h.header["CDELT1"] * np.arange(len(T)); l = 10 ** l if h.header["CRVAL1"] < 10 else l; TT[k] = l, T / T[(l > 5600) & (l < 7000)].mean() * 2.998e18 / 6300 ** 2 * 1e17
def split(d, rB, step=40., cut=(3750, 4700, 9200)):
    d = d[(d.ivar > 0) & d.wave.between(3750, 9200)]
    for a, b in ((5570, 5585), (5885, 5900), (6295, 6305), (6860, 6930), (7160, 7340), (7590, 7700), (8130, 8370), (8940, 9200)): d = d[~d.wave.between(a, b)]
    x, y, w = d.wave.values, d.flux.values, d.ivar.values; B = BSpline.design_matrix(x, np.arange(3700 - 3 * step, 9260 + 3 * step, step), 3).toarray(); B = B[:, B.sum(0) > 0]; I = 1e-9 * np.eye(B.shape[1])
    for _ in range(3): c = np.linalg.solve((B * w[:, None]).T @ B + I, B.T @ (w * y)); r = (y - B @ c) * np.sqrt(w); w = np.where(abs(r) > 5 * max(1.48 * np.median(abs(r)), 1), 0, w)
    M = np.linalg.inv((B * w[:, None]).T @ B + I); e = y - B @ c; o = {}; red = x > cut[1]; tri = (x > 8480) & (x < 8720)
    for k, (l, T) in TT.items():
        t = np.array([np.interp(x / (1 + v / 299792.), l, T) for v in V]) * 10 ** (-.4 * (rB + 48.6)); p = t - ((t * w) @ B @ M) @ B.T
        for n, m in (("blue", ~red), ("red", red), ("tri", tri)): S = (w * p * p)[:, m].sum(1); o[k, n] = (w * p * e)[:, m].sum(1) / S, S ** -.5
    return o
if __name__ == "__main__":
    j, n = int(A[1]), int(A[2]); O = []; s = requests.Session(); P = lambda x: pd.DataFrame(dict(wave=10 ** x["loglam"].astype(float), flux=x["flux"].astype(float), ivar=x["ivar"].astype(float))); U = "https://dr16.sdss.org/sas/dr16/eboss/spectro/redux/v5_13_0/spectra/lite/"
    if A[0] == "desi": c = pd.concat([pd.read_csv(f) for f in glob.glob(Q + "c?.csv")]).drop_duplicates("tid").sort_values("tid").iloc[j::n]
    else:
        f = Q + "bosslist.csv"; q = "select top 330 sp.plate,sp.mjd,sp.fiberid,sp.z,sp.specObjID as tid from SpecObj sp where sp.class='QSO' and sp.zwarning=0 and sp.run2d='v5_13_2' and sp.z between 2.0 and 2.4 and sp.snMedian_r between 10 and 20 and sp.plate between 4000 and 6500 order by sp.specObjID % 9973"
        for k in range(40):
            if os.path.exists(f): break
            try: x = s.get("https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch", params=dict(format="csv", cmd=q), timeout=200); x.raise_for_status(); C = pd.read_csv(io.StringIO(x.text), comment="#"); C.plate; C.to_csv(f, index=False)
            except Exception as e: print("list", repr(e)[:80], flush=True); time.sleep(45)
        c = pd.read_csv(f).iloc[j::n]
    for r in c.itertuples():
        try:
            if A[0] == "desi": d, m = D.spectrum(r.pix, r.tid), r.r
            else: x = s.get(f"{U}{r.plate}/spec-{r.plate}-{r.mjd}-{r.fiberid:04d}.fits", timeout=90); d = P(fits.open(io.BytesIO(x.content))[1].data); w = d[d.wave.between(5700, 6900) & (d.ivar > 0)]; m = -2.5 * np.log10(np.median(w.flux) * 1e-17 * 6300 ** 2 / 2.998e18) - 48.6
            O.append(dict(tid=r.tid, r=m, z=r.z, o=split(d, m + 2.064)))
        except Exception as e: print(r.tid, repr(e)[:90], flush=True); continue
        if len(O) % 20 == 0: print(len(O), flush=True); pd.to_pickle(O, f"{Q}split_{A[0]}_{j}.pkl")
    pd.to_pickle(O, f"{Q}split_{A[0]}_{j}.pkl"); print("done", len(O))
