"""Read selected sources of any region-split bulk product (files of a region sorted by source_id): row-group statistics are used to find them.
B=Bulk("Gaia/gdr4/Golden_sample/EpochAstrometryGoldenSample/"); B.get(ids, cols) -> DataFrame. Index of row groups cached in data/life/idx_<name>.json"""
import os, sys, json, numpy as np, pandas as pd, rvsio as R
sys.path.insert(0, R.ROOT); sys.path.insert(0, R.ROOT + "/programs/allsky")
import remote as RR
from listing import listing
from concurrent.futures import ThreadPoolExecutor
class Bulk:
    def __init__(s, prefix):
        s.name=prefix.strip("/").split("/")[-1]; p=R.D+f"files_{s.name}.parquet"
        if not os.path.exists(p): listing(prefix).to_parquet(p)
        f=pd.read_parquet(p); f=f[f.key.str.endswith(".parquet")]; f["reg"]=f.key.str.extract(r"region=([^/]+)")[0]; s.f=f.sort_values("key").reset_index(drop=True)
        s.regs=set(s.f.reg); s.p=R.D+f"idx_{s.name}.json"; s.ix=json.load(open(s.p)) if os.path.exists(s.p) else {}
    def region(s, sid):
        h=int(sid)>>35; q="%X"%(h>>24)+"".join(str((h>>(2*(11-k)))&3) for k in range(12))
        for pre in ("","B"):
            for n in range(1,14):
                if pre+q[:n] in s.regs: return pre+q[:n]
    def groups(s, i):
        k=s.f.key[i]
        if k not in s.ix:
            f,p=RR.footer(RR.CDN+k,s.f["size"][i]); md=p.metadata; c=[md.row_group(0).column(q).path_in_schema for q in range(md.num_columns)].index("source_id")
            s.ix[k]=[[str(md.row_group(g).column(c).statistics.min),str(md.row_group(g).column(c).statistics.max)] for g in range(md.num_row_groups)]
        return [(int(a),int(b)) for a,b in s.ix[k]]
    def find(s, sid):
        r=s.region(sid)
        if r is None: return []
        n=s.f.index[s.f.reg==r].to_numpy(); lo,hi=0,len(n)-1; out=[]
        while lo<hi:
            m=(lo+hi)//2
            if s.groups(n[m])[-1][1]<sid: lo=m+1
            else: hi=m
        for i in n[lo:lo+3]:
            g=s.groups(i)
            if g[0][0]>sid: break
            out+=[(i,q) for q,(a,b) in enumerate(g) if a<=sid<=b]
        return out
    def plan(s, ids):
        P={}
        with ThreadPoolExecutor(6) as ex:
            for i,w in zip(ids,ex.map(s.find,map(int,ids))):
                for x in w: P.setdefault(x,[]).append(int(i))
        json.dump(s.ix,open(s.p,"w")); return P
    def get(s, ids, cols, verbose=False):
        out=[]
        for (i,g),ss in sorted(s.plan(ids).items()):
            k=s.f.key[i]; f,p=RR.footer(RR.CDN+k,s.f["size"][i]); c=[x for x in cols if x in p.schema_arrow.names]
            sp=RR.spans(p.metadata,c,[g]); 
            if verbose: print(k.split("/")[-1],g,sum(b-a for a,b in sp)/1e6,"MB",flush=True)
            for a,b in sp: f.add(a,RR.rng(RR.CDN+k,a,b))
            t=p.read_row_group(g,columns=c); q=np.isin(t["source_id"].to_numpy(),ss); out.append(t.filter(q).to_pandas())
        return pd.concat(out,ignore_index=True) if out else None
