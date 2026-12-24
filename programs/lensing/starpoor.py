"""The red half of the star test with metal-poor stars (PHOENIX, 5000 K, log g 4.5) instead of the DESI templates: J0111+1713 only against the scatter of 120 controls per telescope"""
import sys; sys.argv = ["x"]; sys.path[:0] = ["programs/lensing"]; import numpy as np, pandas as pd, io, requests, glob, os; import startest3 as S; from astropy.io import fits; from scipy.ndimage import gaussian_filter1d
Q, V = S.Q, S.V; w = fits.open(Q + "wave.fits")[0].data.astype(float); k = (w > 3400) & (w < 9700); g = np.arange(np.log(3500), np.log(9600), 3e-5); T = {}; import star as D
for z in ("-0.0", "-1.0", "-1.5", "-2.0"): f = fits.open(f"{Q}ph{z}.fits")[0].data.astype(float)[k]; f = np.interp(g, np.log(w[k]), gaussian_filter1d(f, 3)); f = gaussian_filter1d(f, 1 / 2000 / 2.355 / 3e-5); l = np.exp(g); T[z] = l, f / f[(l > 5600) & (l < 7000)].mean() * 2.998e18 / 6300 ** 2 * 1e17
S.TT.clear(); S.TT.update(T); j0 = list(V).index(375); s = requests.Session()
def show(n, d, C):
    t = S.split(d, 21.37)
    for z in T: c = np.array([o[z, "red"][0] for o in C]); P = (c + 1 <= t[z, "red"][0]).mean(0); print(n, "[M/H]", z, f"red b(375) {t[z, 'red'][0][j0]:.2f}, scatter of controls {1.48 * np.median(np.abs(c[:, j0])):.2f}, star hides with chance: at 375 {P[j0]:.3f}, worst {P.max():.3f} at {V[P.argmax()]}", flush=True); pd.to_pickle((n, z, t[z, "red"], c), f"{Q}poor_{n}_{z}.pkl")
C = []
for r in pd.read_csv(Q + "bosslist.csv").iloc[:160].itertuples():
    try: x = s.get(f"https://dr16.sdss.org/sas/dr16/eboss/spectro/redux/v5_13_0/spectra/lite/{r.plate}/spec-{r.plate}-{r.mjd}-{r.fiberid:04d}.fits", timeout=60); h = fits.open(io.BytesIO(x.content))[1].data; d = pd.DataFrame(dict(wave=10 ** h["loglam"].astype(float), flux=h["flux"].astype(float), ivar=h["ivar"].astype(float))); q = d[d.wave.between(5700, 6900) & (d.ivar > 0)]; C.append(S.split(d, -2.5 * np.log10(np.median(q.flux) * 1e-17 * 6300 ** 2 / 2.998e18) - 48.6 + 2.064))
    except Exception as e: pass
print(len(C)); show("BOSS", pd.read_pickle(Q + "boss0.pkl"), C); C = []; c = pd.concat([pd.read_csv(f) for f in glob.glob(Q + "c?.csv")]).drop_duplicates("tid"); c = c[c.tid != 39628196005544736].sample(150, random_state=1)
for r in c.itertuples():
    try: C.append(S.split(D.spectrum(r.pix, r.tid), r.r + 2.064))
    except Exception as e: pass
print(len(C)); show("DESI", pd.read_pickle(Q + "desi0.pkl"), C)
