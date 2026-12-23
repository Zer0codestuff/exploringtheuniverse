"""Do the same transits also sit in the epoch astrometry of the star at that place? And how fast do still stars of the same brightness seem to move inside one transit (control)?"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd; from gdr4 import epochs; D='data/solarsystem/unk/'
v=pd.read_parquet(D+'velstar_type5.parquet'); v=v[(v.ds<.5)&(v.val.abs()<3)]; k=v.drop_duplicates('star').sample(int(sys.argv[1]),random_state=3); r=epochs.fetch([int(x) for x in k.star],'EPOCH_ASTROMETRY',chunk=10,verbose=True); print(type(r)); 
x=r if isinstance(r,pd.DataFrame) else None
if x is None:
    it=list(r.items()) if isinstance(r,dict) else r; print(len(it)); print(it[0][1].columns.tolist() if isinstance(r,dict) else it[0])
else: print(x.columns.tolist(),len(x))
