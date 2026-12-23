"""Published A2 values of JPL: shift of A2 when the affected positions are corrected. a2cons.py run K N | read; and 3I/ATLAS: a2cons.py 3i"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,json,os,time,pandas as pd; import response as Q; from fetchneo import fn,D
def one(des,npar=7,ng0=np.zeros(3)):
    R,rad=Q.parse(open(D+'mpc/'+fn(des)+'.txt').read()); R=[r for r in R if r[0]>-23000]
    if len(R)<10: return None
    st=np.array([r[3] for r in R]); b,q=Q.bias(R,st); z=Q.design(des,R,npar,ng0)
    if z is None: return None
    A,t0,Y,ng,res,r=z; o=dict(des=des,n=len(R),nat=int(q.sum()),radar=rad,gaia=int((st=='258').sum()),resid=float(np.median(np.abs(res))))
    for nm,sa in (('v',1.),('m',.5),('t',.25)): s,_=Q.sigmas(R,sa); C,B,W=Q.normal(A,s,res); dx=-C@(B.T@(W*b.ravel())); o['e_'+nm]=[float(v) for v in np.sqrt(np.diag(C))[6:]]; o['d_'+nm]=[float(v) for v in dx[6:]]; o['w_'+nm]=float(W[np.repeat(q,2)].sum()/W.sum())
    return o
if __name__=='__main__':
    if sys.argv[1]=='3i':
        j=[float(v) for v in sys.argv[2:5]]; o=one('3I',9,np.array(j)); print(json.dumps(o,indent=0)); sys.exit()
    a=json.load(open('data/solarsystem/cat/jplA2.json')); T=[dict(zip(a['fields'],x)) for x in a['data']]; T=[x for x in T if x.get('A2')]
    if sys.argv[1]=='run':
        K,N=int(sys.argv[2]),int(sys.argv[3]); L=T[K::N]; f=D+f'a2c{K}.json'; out=json.load(open(f)) if os.path.exists(f) else []; done={x['des'] for x in out}
        while len(done)<len(L):
            k=0
            for x in L:
                d=x['pdes']
                if d in done or not os.path.exists(D+'mpc/'+fn(d)+'.txt'): continue
                done.add(d); k+=1
                try: o=one(d)
                except Exception as ex: print('fail',d,repr(ex)[:90],flush=True); continue
                if o: o.update(name=x['name'],cls=x['class'],A2=float(x['A2'])*1e13,sA2=float(x['A2_sigma'] or 0)*1e13,H=x['H']); out.append(o)
                if len(done)%25==0: json.dump(out,open(f,'w')); print(len(done),flush=True)
            if not k:
                if 'done' in open(D+'fetch.log').read().split('\n')[-2:]: print('missing',[x['pdes'] for x in L if x['pdes'] not in done]); break
                time.sleep(30)
        json.dump(out,open(f,'w')); print('done',len(out),flush=True)
    else:
        import glob; o=[x for f in glob.glob(D+'a2c?.json') for x in json.load(open(f))]; d=pd.DataFrame(o)
        for v in 'vmt': d['d'+v]=d['d_'+v].str[0]; d['e'+v]=d['e_'+v].str[0]
        d=d[d.sA2>0]; print(len(d),'with affected positions',(d.nat>0).sum()); 
        for v in 'vmt': z=(d['d'+v]/d.sA2).abs(); print('ATLAS weight',v,'median error ratio ours/JPL %.2f'%(d['e'+v]/d.sA2).median(),'shift > 1 JPL sigma',(z>1).sum(),'> 0.5',(z>.5).sum(),'median |shift|/sigma %.3f'%z.median())
        d['z']=(d.dm/d.sA2); print(d.sort_values('z',key=abs,ascending=False)[['des','name','cls','H','n','nat','radar','gaia','A2','sA2','em','dv','dm','dt','z','resid']].head(25).round(4).to_string(index=False))
