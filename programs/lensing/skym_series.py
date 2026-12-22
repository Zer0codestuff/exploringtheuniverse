"""SkyMapper DR4 light curve of an event star with an ensemble zero point per image from stars within 0.25 deg, and NEOWISE visit means; appended to data/lensing/auto/<source_id>/ground.csv.gz as series 'SkyMapper <filter>' and 'NEOWISE W1'. skym_series.py source_id"""
import sys, os, io, requests, numpy as np, pandas as pd
s = int(sys.argv[1]); o = f"data/lensing/auto/{s}"; st = pd.read_csv(o + "/stars.csv").iloc[0]; ra, de = st.ra, st.dec; T = "https://api.skymapper.nci.org.au/public/tap/sync"
def tap(q): r = requests.get(T, params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=600); return pd.read_csv(io.StringIO(r.text))
f = o + "/skym.csv"
if not os.path.exists(f):
    m = tap(f"SELECT object_id,raj2000,dej2000,g_psf,z_psf,ngood FROM dr4.master WHERE 1=CONTAINS(POINT('ICRS',raj2000,dej2000),CIRCLE('ICRS',{ra},{de},0.25)) AND r_psf BETWEEN 14 AND 16.6 AND ngood>25 AND class_star>0.9"); m["sep"] = np.hypot((m.raj2000 - ra) * np.cos(np.radians(de)), m.dej2000 - de) * 3600; m = m.sort_values("sep").head(150); P = []
    for k in range(0, len(m), 30): ids = ",".join(str(i) for i in m.object_id[k:k + 30]); P.append(tap(f"SELECT p.object_id,i.date,p.filter,i.exp_time,p.mag_psf,p.e_mag_psf,p.flags,p.image_id FROM dr4.photometry p JOIN dr4.images i ON p.image_id=i.image_id WHERE p.object_id IN ({ids})"))
    d = pd.concat(P); d["target"] = d.object_id == m.object_id.iloc[0]; print("target separation", m.sep.iloc[0]); d.to_csv(f, index=False)
d = pd.read_csv(f); d = d[(d["flags"] < 4) & (d.e_mag_psf < .1)]; R = []
for b, x in d.groupby("filter"):
    tg = x[x.target].object_id.iloc[0]; p = x.pivot_table(index="object_id", columns="image_id", values="mag_psf"); p = p.loc[:, p.loc[tg].notna() & (p.notna().sum() > 15)]; t = x.groupby("image_id").date.first()[p.columns].values; ev = (t > 57800) & (t < 58400)
    if p.shape[1] < 6: continue
    p = p[p.notna().mean(axis=1) > .5]; mu = p.median(axis=1); Z = np.zeros(p.shape[1])
    for _ in range(10): q = p.sub(mu, axis=0).drop(index=tg); Z = q.median(); sc = 1.4826 * (q - Z).abs().median(); mu = (p - Z).loc[:, ~ev].median(axis=1)
    r = 1e3 * (p - Z).sub(mu, axis=0); c = r.drop(index=tg); k = (mu.drop(index=tg) - mu[tg]).abs() < .8; e = np.maximum(1.4826 * c[k].abs().median().values, 5.)
    for j in range(len(t)): R.append(("SkyMapper " + b, "sm" + b, (t[j] - 57936.375) / 365.25, r.loc[tg].values[j], e[j], int(k.sum())))
R = pd.DataFrame(R, columns="series camera t star err ncmp".split()); print(R[(R.t > .1) & (R.t < 1.2)].round(3).to_string()); print(R.groupby("series").star.agg(["size", "std"]))
if os.path.exists(o + "/neowise.csv"):
    w = pd.read_csv(o + "/neowise.csv"); g = w.groupby((w.mjd / 60).round()); W = pd.DataFrame([dict(series="NEOWISE W1", camera="w1", t=(x.mjd.mean() - 57936.375) / 365.25, star=1e3 * x.w1mpro.median(), err=1e3 * 1.25 * x.w1mpro.std() / len(x) ** .5, ncmp=0) for _, x in g if len(x) > 5]); W["star"] -= W[(W.t < -.5) | (W.t > .6)].star.mean(); W["err"] = np.maximum(W.err, W[(W.t < -.5) | (W.t > .6)].star.std()); R = pd.concat([R, W])
R.to_csv(o + "/extra.csv", index=False)
