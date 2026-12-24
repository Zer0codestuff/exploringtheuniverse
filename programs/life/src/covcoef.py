"""Collect the stored spectrum coefficients (stream.py output) of the stars in cov.parquet -> data/life/covcoef.parquet (development and held-out)."""
import glob, sys, numpy as np, pandas as pd, pyarrow.parquet as pq, pyarrow as pa
def main(out="data/life/covcoef.parquet"):
    ids=np.sort(pq.read_table("data/life/cov.parquet",columns=["source_id"])["source_id"].to_numpy()); C=["source_id","sn","chi","nccd","flag"]+[f"c{i}" for i in range(52)]; o=[]
    for f in sorted(glob.glob("data/life/out/star/*.parquet")):
        t=pd.read_parquet(f,columns=C); t=t[t.sn>10]; k=np.searchsorted(ids,t.source_id.values); k[k==len(ids)]=0; o.append(t[ids[k]==t.source_id.values])
    o=pd.concat(o,ignore_index=True).drop_duplicates("source_id"); o.to_parquet(out,compression="zstd"); print(len(o))
if __name__=="__main__": main()
