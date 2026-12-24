"""Search 6: natural classes of the hosts from published lists (VizieR mirror): eclipsing binaries (Kirk+2016), timing variations (Holczer+2016), rotation (McQuillan+2013 hosts, Santos+2021)."""
import requests,io,pandas as pd
def viz(src,out):
    t=requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",params={"-source":src,"-out":out,"-out.max":"300000"},timeout=600).text; L=[l for l in t.splitlines() if l and not l.startswith("#")]
    print(src,len(L),L[:1],[l for l in t.splitlines() if "Column" in l][:12] if len(L)<5 else ""); return pd.read_csv(io.StringIO("\n".join([L[0]]+L[3:])),sep="\t") if len(L)>4 else None
D="data/life/tsym/"
for n,s,o in(("eb","J/AJ/151/68/catalog","**"),("ttv","J/ApJS/225/9/table3","**"),("ttv5","J/ApJS/225/9/table5","**"),("rot1","J/ApJ/775/L11/table1","**"),("rot2","J/ApJS/211/24/table1","KIC,Prot,Rper")):
    try:
        d=viz(s,o); 
        if d is not None: d.to_parquet(D+f"cat_{n}.parquet") if n!="x" else 0; print(n,len(d),d.columns.tolist()[:20])
    except Exception as e: print(n,repr(e)[:200])
