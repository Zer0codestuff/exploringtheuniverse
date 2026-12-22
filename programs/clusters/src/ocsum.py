import pandas as pd,glob,numpy as np
c=pd.read_parquet("data/clusters/oc/clusters.parquet").set_index("ID"); h=pd.read_parquet("data/clusters/oc/members.parquet")
for f in glob.glob("data/clusters/oc/sel/*.parquet"):
    d=pd.read_parquet(f); i=d.ID.iloc[0]; m=d[d.role==1]; H=h[(h.ID==i)&(h.Gmag<15.95)&(h.inrj==1)&(h.Prob>.5)]; a=d.area.iloc[0]
    print(c.Name[i],"m",len(m),"HR",len(H),"HR found",H.GaiaDR3.isin(m.source_id).mean().round(2),"W %.1f"%d.W.iloc[0]," ".join(f"{k}: {int((m.cls==k).sum())} mem {(d[d.role==2].cls==k).sum()*a:.0f} contam {((d.role==0)&(d.cls==k)).sum()} ctrl;" for k in ("dwarf","giant","hot","x")))
