import numpy as np, pandas as pd
d=pd.read_parquet("data/clusters/rvorb.parquet"); p=pd.read_parquet("data/clusters/props.parquet").drop_duplicates("source_id").set_index("source_id"); d=d.join(p[["cluster","MG0","c0","Rs","D","phot_g_mean_mag","feh","ebv"]],on="source_id"); d["cl"]=d.cluster!="FIELD"
s=pd.read_parquet("data/clusters/stars.parquet",columns=["source_id","phot_variable_flag","phot_variable_best_class","rrh","dv","edv","sig0"]).set_index("source_id"); d=d.join(s[["rrh","phot_variable_best_class"]],on="source_id")
print(d.groupby(["kind","cl"]).agg(n=("T","size"),stars=("source_id","nunique")))
for k in("data","flip"):
  for cl in(0,1):
    q=d[(d.kind==k)&(d.cl==cl)&(d.MG0>-2)]; print(k,cl,len(q),{t:int((q["T"]>t).sum()) for t in(15,18,20,22,25,28,32,40)})
n=pd.read_parquet("data/clusters/nssb_NssTwoBodyOrbit.parquet"); n=n[n.solution_type.astype(str).isin(["SB1","AstroSpectroSB1"])&n.period.between(15,2000)].drop_duplicates("source_id"); m=n.merge(d[d.kind=="data"],on="source_id"); print("DPAC in search",len(m),"T>20",(m["T"]>20).mean(),"T>25",(m["T"]>25).mean(),"same period 5%",((m.P/m.period-1).abs()<.05).mean())
i=d[(d.kind=="inj")]; i["b"]=pd.cut(i.iP,[15,30,60,146,500,1000,2000]); print(i.assign(h=i["T"]>25).pivot_table(index="b",columns=["cl",pd.cut(i.MG0,[-3,-1.5,-.5,.5,1.1,3])],values="h").round(3).to_string())
