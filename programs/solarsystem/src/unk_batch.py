"""All real movers without a match through unk_link.grow; unk_batch.py SHIFT [MAXSIG] -> link_SHIFT.json"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,unk_link as L; D=L.D; sh=float(sys.argv[1]); ms=float(sys.argv[2]) if len(sys.argv)>2 else 600.
o=pd.read_csv(D+'orb_type5.csv'); com={-4164632357,-4161343285,-4172281477,-4171251926}; I=[x for x in o[o.id=='-'].sort_values('span',ascending=False).source_id if x not in com]; R=[]
for x in I:
    try: s,a=L.grow([x],shift=sh,maxsig=ms); e=L.elems(s).iloc[0]; R.append(dict(id=x,acc=[[*map(lambda v:v if isinstance(v,str) else float(v),q)] for q in a],chi2=float(s['chi2']),dof=int(s['dof']),el=e.astype(float).to_dict(),y=s['y'].tolist(),t0=s['t0'],C=s['C'].tolist(),arc=float(np.ptp(s['t']))))
    except Exception as ex: print('fail',x,repr(ex)[:100],flush=True)
    json.dump(R,open(D+f'link_{sh:.0f}.json','w'))
print('done',len(R),'with links',sum(bool(r['acc']) for r in R))
