"""The same star test on SDSS/BOSS spectra: J0111+1713 and control quasars"""
import sys, io; sys.path.insert(0, "nodes/gaia-dr4-quasar-pairs-hubble-check"); import numpy as np, pandas as pd, requests; from astropy.io import fits; import star as D
V = np.arange(-600, 601, 25); s = requests.Session()
def spec(p, m, f):
    r = s.get(f"https://dr16.sdss.org/sas/dr16/eboss/spectro/redux/v5_13_0/spectra/lite/{p}/spec-{p}-{m}-{f:04d}.fits", timeout=60); h = fits.open(io.BytesIO(r.content))[1].data; return pd.DataFrame(dict(wave=10 ** h["loglam"].astype(float), flux=h["flux"].astype(float), ivar=h["ivar"].astype(float)))
q = "select top 330 s.plate,s.mjd,s.fiberid,s.z,s.snMedian_r as sn,s.psfMag_r as r,s.specObjID from (select sp.plate,sp.mjd,sp.fiberid,sp.z,sp.snMedian_r,p.psfMag_r,sp.specObjID from SpecObj sp join PhotoObjAll p on p.objid=sp.bestobjid where sp.class='QSO' and sp.zwarning=0 and sp.run2d='v5_13_2' and sp.z between 2.0 and 2.4 and p.psfMag_r between 18.7 and 20.0 and sp.plate between 4000 and 6500) s order by s.specObjID % 9973"
import time, os; LST = "data/lensing/qso/star/bosslist.csv"
def one(d, i, z, r, rb): return [dict(tid=i, z=z, r=r, k=k, **{f"b{v}": a[0] for v, a in zip(V, x)}, sig=x[len(V) // 2, 1]) for k in "GK" for x in [D.test(d, rb, k, V)]]
if sys.argv[1:] == ["target"]: o = pd.DataFrame(one(spec(5139, 55866, 518), 0, 2.2, 0, 21.37)); o.to_csv("data/lensing/qso/star/boss0.csv", index=False); print(o.round(2).T.to_string()); sys.exit()
for k in range(40):
    if os.path.exists(LST): break
    try: x = s.get("https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch", params=dict(format="csv", cmd=q), timeout=300); x.raise_for_status(); C = pd.read_csv(io.StringIO(x.text), comment="#"); C.plate; C.to_csv(LST, index=False)
    except Exception as e: print("list", repr(e)[:80], flush=True); time.sleep(60)
C = pd.read_csv(LST); print(len(C), flush=True); O = []
for r in C.itertuples():
    try:
        d = spec(5139, 55866, 518) if r is None else spec(r.plate, r.mjd, r.fiberid)
        w = d[d.wave.between(5700, 6900) & (d.ivar > 0)]; ab = -2.5 * np.log10(np.median(w.flux) * 1e-17 * 6300 ** 2 / 2.998e18) - 48.6      # AB magnitude from the spectrum itself
        for k in "GK": x = D.test(d, 21.37 if r is None else ab + 2.064, k, V); O.append(dict(tid=0 if r is None else r.specObjID, z=2.2 if r is None else r.z, r=ab, k=k, **{f"b{v}": a[0] for v, a in zip(V, x)}, sig=x[len(V) // 2, 1]))
    except Exception as e: print(repr(e)[:100], flush=True); continue
    if r is None: print(pd.DataFrame(O).round(2).T.to_string(), flush=True)
    elif len(O) % 40 == 0: pd.DataFrame(O).to_csv("data/lensing/qso/star/boss.csv", index=False)
pd.DataFrame(O).to_csv("data/lensing/qso/star/boss.csv", index=False); print("done", len(O))
