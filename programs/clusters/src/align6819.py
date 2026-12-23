"""Round 8: inclinations in NGC 6819 and NGC 6791 against the axes claimed for the spins (20 and 30 deg from the line of sight), all members of the catalogue; field matches give the chance level."""
import sys; sys.path.insert(0,"programs/clusters/src"); import numpy as np, pandas as pd, align as Q
N="nodes/binary-orbits-not-aligned-in-star-clusters/cache/"
def t(f): x=pd.read_csv(f,sep="\t",comment="#",dtype=str).iloc[2:]; return x.apply(lambda c:c.str.strip())
c,m=t(N+"clusters.tsv"),t(N+"members.tsv"); o=pd.read_parquet(N+"orbits.parquet"); o=Q.one(o[(o.inclination_error<20)&(o.pos_ascending_node_error<20)]).set_index("source_id")
for n,ax in (("NGC_6819",20),("NGC_6791",30)):
    k=m[(m.ID==c.ID[c.Name==n].iloc[0])&(m.Prob.astype(float)>.5)].GaiaDR3.astype("int64"); g=o.reindex(k).dropna(subset=["inclination"]); f=np.minimum(g.inclination,180-g.inclination); r=o[(np.abs(o.ra-g.ra.median())<8)&(np.abs(o.dec-g.dec.median())<6)&~o.index.isin(m.GaiaDR3.astype("int64"))]; e=np.minimum(r.inclination,180-r.inclination)
    print(n,"orbits",len(g),"tilt to the line of sight",f.round(0).astype(int).sort_values().tolist(),"| field: share below 40 deg %.2f, below 50 deg %.2f (n %d)"%((e<40).mean(),(e<50).mean(),len(e)))
