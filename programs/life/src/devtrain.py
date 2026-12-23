"""Development files: keep clean high S/N spectra to train the template basis."""
import sys, numpy as np, rvsio as R
from concurrent.futures import ThreadPoolExecutor
fl = R.files(); fl = fl[fl.dev]
print(len(fl), fl["size"].sum()/1e9, flush=True)
out=[]; ids=[]; sns=[]
def one(j):
    r=fl.iloc[j]; return R.get(r.key, r["size"], keep=j%6==0)
ex=ThreadPoolExecutor(2)
futs=[ex.submit(one,j) for j in range(4)]; nxt=4
for j in range(len(fl)):
    b=futs.pop(0).result()
    if nxt<len(fl): futs.append(ex.submit(one,nxt)); nxt+=1
    for m,f,e,n in R.groups(b):
        with np.errstate(all='ignore'):
            sn=np.nanmedian(f/e,1)
        k=(sn>25)&(m.normalisation_method.values!=4)&(~m.has_spikes.values)&(m.combined_ccds.values>=20)
        out.append(f[k]); ids.append(m.source_id.values[k]); sns.append(sn[k])
    print(j,len(fl),sum(map(len,out)),flush=True)
np.savez(R.D+"dev/train.npz",f=np.concatenate(out).astype(np.float32),id=np.concatenate(ids),sn=np.concatenate(sns))
