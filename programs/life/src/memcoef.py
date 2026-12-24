import pandas as pd,glob,pyarrow.parquet as pq,numpy as np
m=pd.read_csv("data/life/ext/tyc1463/cn_census/members.csv"); ids=set(m.gaia_dr3); o=[]
for f in glob.glob("data/life/out/star/*.parquet"):
    t=pq.read_table(f,columns=["source_id"])["source_id"].to_numpy(); k=np.isin(t,list(ids))
    if k.any(): o.append(pd.read_parquet(f)[k])
o=pd.concat(o); o.to_parquet("data/life/memcoef.parquet"); x=m.merge(o[["source_id","sn","nccd"]],left_on="gaia_dr3",right_on="source_id",how="left"); print(x[["gaia_dr3","kind","G","dist_pc","D_star","teff","feh","sn","nccd"]].sort_values("sn",ascending=False).to_string())
