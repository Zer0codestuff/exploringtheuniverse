"""Wrong names among the unnumbered DR4 designations. make: targets (first and last transit); read: is the named object there, and who is it if not."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd; from unk_look import tracks,summary,D; from unk_ctl import targets
def make():
    o,t=tracks('unnum.parquet'); t.to_parquet(D+'unnum_tracks.parquet'); summary(t).to_csv(D+'unnum_summary.csv',index=False); q=targets(t); q.to_parquet(D+'targets_unnum.parquet'); print(len(q),'targets',o.source_id.nunique(),'sources; sign of ids',np.sign(o.source_id).value_counts().to_dict())
if __name__=='__main__': make()
