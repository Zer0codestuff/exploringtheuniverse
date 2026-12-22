"""Positive control of the A_min statistic: Gaia BH3 (P 11.6 yr, 33 Msun) from raw epochs, same code"""
import sys; sys.path[:0]=["programs/dynamics","."]
import bhwide as B, pandas as pd, numpy as np
i=4318465066420528000; B.C.fetch([i],1); b=B.C.load(i); print(len(b)); from gdr4 import fit
o=B.prof(b.t.values,np.sin(b.th.values),np.cos(b.th.values),b.w.values,b.s.values,fit.design(b,1),11.2,1.69); print({k:round(float(v),3) for k,v in o.items()})
q=B.table(); print("in DPAC acceleration table:", (q.source_id==i).any()); m=pd.read_parquet("data/dynamics/nssbulk/NssMasses.parquet"); print(m[m.source_id==i].T)
