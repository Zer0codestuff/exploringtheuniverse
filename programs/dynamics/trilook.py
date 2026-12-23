import numpy as np, pandas as pd; T="data/dynamics/tri/"
d=pd.read_parquet(T+"test.parquet").merge(pd.read_parquet(T+"gs.parquet")[["source_id","g","bp_rp"]],on="source_id"); q=pd.read_parquet("data/dynamics/odd2.parquet")[["source_id","L1","L2","Lh","Lp"]]; d=d.merge(q,on="source_id"); d["dL"]=d[["L1","Lh","Lp"]].min(axis=1)-d.L2; d["MG"]=d.g+5*np.log10(d.plx.clip(.01)/100)
n=pd.read_parquet(T+"nss2.parquet"); n["Py"]=n.period/365.25; m=[]
for r in d.itertuples(): z=n[n.source_id==r.source_id].Py.values; m.append(("i" if (abs(z/r.Pi-1)<.03).any() else "")+("o" if (abs(z/r.Po-1)<.15).any() else ""))
d["dr4"]=m; w=pd.read_csv("nodes/light-test-dark-companions-dr4/lib/dwarfs.csv"); w=w[w.mass<2.2].sort_values("G",ascending=False); d["M1"]=np.interp(-d.MG,-w.G.values,w.mass.values)
def m2(A,M): 
    x=A*M**(2/3)+A**3
    for _ in range(300): x=.5*x+.5*A*(M+x)**(2/3)
    return x
d["mi"]=m2(d.Ai,d.M1); d["mo"]=m2(d.Ao,d.M1+d.mi); d["crit"]=4.7*(1-d.eo)**-1.8*(1+d.eo)**.6*1.05; d["stab"]=d.Po/d.Pi/d.crit
