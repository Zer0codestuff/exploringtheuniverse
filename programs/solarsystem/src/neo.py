"""Consequences for near-Earth asteroids: shift of the orbit in units of its error, and of coming close approaches. neo.py run K N | read"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,json,os,time,pandas as pd; import response as Q; from fetchneo import fn,D
AU=149597870.7
def lists():
    S={x['des']:x for x in json.load(open(D+'sentry.json')) if x['last_obs']>='2019'}; c=json.load(open(D+'cad.json')); F=c['fields']; C={}
    for x in c['data']: C.setdefault(x[0],[]).append(dict(zip(F,x)))
    return S,C
def dmin(t0,Y,ng,jd):
    """smallest geocentric distance (au) of every trajectory within 1.5 days of jd"""
    g=jd-2455197.5+np.arange(-1.5,1.5001,.02); X=Q.prop(t0,Y,ng,g); e=np.array([Q.planets(a)[3] for a in g]); r=np.linalg.norm(X[:,:,:3]-e[:,None],axis=2)**2; k=np.clip(r.argmin(0),1,len(g)-2); i=np.arange(r.shape[1]); a,b,c=r[k-1,i],r[k,i],r[k+1,i]; q=.5*(a-c)/(a-2*b+c); return np.sqrt(b-.25*(a-c)*q)
def one(des,ca,at):
    f=D+'mpc/'+fn(des)+'.txt'; tx=open(f).read(); R,rad=Q.parse(tx)
    if len(R)<6: return None
    st=np.array([r[3] for r in R]); b,q=Q.bias(R,st)
    if not q.any(): return dict(des=des,n=len(R),nat=0,radar=rad)
    z=Q.design(des,R)
    if z is None: return None
    A,t0,Y,ng,res,r=z; o=dict(des=des,n=len(R),nat=int(q.sum()),radar=rad,arc=max(x[0] for x in R)-min(x[0] for x in R),resid=float(np.median(np.abs(res))),nap=0)
    for nm,sa in (('v',1.),('m',.5),('t',.25)):
        s,_=Q.sigmas(R,sa); C,B,W=Q.normal(A,s,res); dx=-C@(B.T@(W*b.ravel())); N=(B*W[:,None]).T@B; o['wat_'+nm]=float(W[np.repeat(q,2)].sum()/W.sum()); o['S_'+nm]=float(np.sqrt(max(0,dx@N@dx))); ev,U=np.linalg.eigh(C/np.outer(np.r_[1,1,1,1,1,1.],np.ones(6))); o['weak_'+nm]=float(abs(U[:,-1]@dx)/np.sqrt(ev[-1]))
        if ca:
            if nm=='v': G=[(x,dmin(t0,Y,ng,float(x['jd']))) for x in ca]
            o['ca_'+nm]=[(x['cd'],float(x['dist'])*AU,(float(x['dist_max'])-float(x['dist_min']))/6*AU,d[0]*AU,float(np.sqrt(max(0,(d[1:]-d[0])@C@(d[1:]-d[0]))))*AU,float((d[1:]-d[0])@dx)*AU) for x,d in G]
    return o
if __name__=='__main__':
    S,C=lists()
    if sys.argv[1]=='run':
        K,N=int(sys.argv[2]),int(sys.argv[3]); L=[d for d in dict.fromkeys(list(C)+list(S))][K::N]; out=[]; done=set(); t0=time.time(); f=D+f'neo{K}.json'
        while len(done)<len(L):
            k=0
            for d in L:
                if d in done or not os.path.exists(D+'mpc/'+fn(d)+'.txt'): continue
                done.add(d); k+=1
                try: ca=[x for x in C.get(d,[]) if float(x['jd'])>2461398.5][:3]; o=one(d,ca,None)
                except Exception as ex: print('fail',d,repr(ex)[:90],flush=True); continue
                if o: o['sentry']=d in S; out.append(o)
                if len(done)%50==0: json.dump(out,open(f,'w')); print(len(done),len(out),round(time.time()-t0),flush=True)
            if not k:
                if 'done' in open(D+'fetch.log').read().split('\n')[-2:]: break
                time.sleep(30)
        json.dump(out,open(f,'w')); print('done',len(out),flush=True)
