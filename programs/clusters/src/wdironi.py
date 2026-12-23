"""Round 8, goal 2: the 33 published white dwarf systems of Ironi+ 2025 in DR4: orbit there, member, companion still too heavy for two stars (A), infrared excess."""
import re, numpy as np, pandas as pd
R="data/clusters/r8/"; T=[]
for l in open(R+"pap/ironi.txt").read().split("\n")[1140:1235]:
    g=re.match(r"\s*(\d+)\s+(\d{17,19})\s+(.+?)\s{2,}([\d.]+) ± ([\d.]+)\s+([\d.]+) ± ([\d.]+)",l)
    if g: T.append((int(g[2]),g[3].strip(),float(g[4]),float(g[6]),float(g[7])))
t=pd.DataFrame(T,columns="source_id cluster m1 m2 em2".split()).drop_duplicates("source_id"); o=pd.read_parquet(R+"orb_a.parquet").set_index("source_id"); x=pd.read_parquet(R+"wdcand3.parquet").set_index("source_id"); a=pd.read_parquet(R+"wdcand2.parquet").set_index("source_id"); m=pd.read_parquet(R+"wdmem.parquet").set_index("source_id"); import glob
al=pd.concat([pd.read_parquet(f,columns=["source_id","solution_type"]) for f in glob.glob(R+"nss2/*.parquet")]); al=al[al.source_id.isin(t.source_id)].groupby("source_id").solution_type.agg("+".join)
q0=t.m2/t.m1; t["A3pub"]=(q0/(1+q0)**(2/3)).round(3); t["sol4"]=al.reindex(t.source_id).values; g=o.reindex(t.source_id); t["P4"]=g.period.values.round(0); plx=g.parallax.values; t["A4"]=(g.semi_major_axis.values/plx*t.m1**(-1/3)*(t.P4/365.25)**(-2/3)).round(3); t["eA"]=(t.A4*np.hypot(g.semi_major_axis_error.values/g.semi_major_axis.values,g.parallax_error.values/plx)).round(3)
for c in ("A2","A3","dK","pred","npm","npl","Prob"): t[c]=x[c].reindex(t.source_id).round(2).values
t["inHR"]=t.source_id.isin(m.index); print(t.drop(columns=["em2"]).to_string(index=False))
print("no DR4 orbit",t.sol4.isna().sum(),"| A in DR4 above 0.36:",(t.A4>.36).sum(),"of",t.A4.notna().sum(),"| DR4 minus DR3 A, median and scatter",(t.A4-t.A3pub).median().round(3),(t.A4-t.A3pub).std().round(3))
for s in (1.0,1.03,1.06): v=t[t.A2.notna()]; print("limit x %.2f: safely above two stars (2 sigma) %d of %d; below the limit itself %d"%(s,(v.A4-2*v.eA>s*v.A2).sum(),len(v),(v.A4<s*v.A2).sum()))
