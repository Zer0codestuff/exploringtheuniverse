"""Are there days when Gaia itself is off? Residuals of all asteroids per 0.25 day (joint ballistic fit), and what the top objects lose when those days go. gaiadays.py scan BINS STEP | objects NUM..."""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import jlib as J,numpy as np,pandas as pd,time; from final import load
def scan(bins,st):
    T=[];Z=[]; t0=time.time()
    for b in bins:
        B=J.Bin(b); med=np.diff(B.a)>=12
        for i in np.flatnonzero(med&(np.diff(B.ga)>=25)&(B.rec[:,1]>0))[::st]:
            try: d=B.get(i); p=J.fit(d); c,*_=p.solve()
            except Exception: continue
            k=(d['nu']>0)&(d['sg']<1e3); q=J.Prob(d,gkeep=p.gk); w=q.raw(c)[:q.nG]; T.append(d['geo'][k,0]); Z.append(w/(d['sg'][k]*p.f))
        print(b,round(time.time()-t0),flush=True)
    np.savez('data/solarsystem/fam/gdays.npz',t=np.concatenate(T),z=np.concatenate(Z))
def objects(nums):
    c,g,K=load(); c=c[c.good].drop_duplicates('num').set_index('num')
    for n in nums:
        r=c.loc[n]; J.JD='data/solarsystem/rep/' if r.rep else 'data/solarsystem/joint/'; B=J.Bin(int(r.bin)); d=B.get(int(np.flatnonzero(B.rec[:,1]==n)[0])); p=J.fit(d); t=d['geo'][:,0]; f=lambda **k:(lambda q:(q.scale_gaia(p.f),q.solve(q.Ang[:,1:2]))[1])(J.Prob(d,**k)); a,e,_,_=f(gkeep=p.gk,trkeep=p.tk); v=np.r_[0,np.cumsum(np.diff(t)>1.5)]; o=[]
        for u in np.unique(v[p.tk]): A,E,_,_=f(gkeep=p.gk,trkeep=p.tk&(v!=u)); o.append((abs(A[-1]/E[-1]),A[-1],E[-1],2010+t[v==u].mean()/365.25,int((v==u).sum())))
        for y in range(1995,2027,3): m=p.gk&~((d['h'][:,0]/365.25+2010>=y)&(d['h'][:,0]/365.25+2010<y+3)); A,E,_,_=f(gkeep=m,trkeep=p.tk); o.append((abs(A[-1]/E[-1]),A[-1],E[-1],'ground %d-%d'%(y,y+3),0))
        o.sort(key=lambda x:x[0]); print(n,'A2 %.3f +- %.3f (%.1f)'%(a[-1],e[-1],a[-1]/e[-1]),'| weakest:',['%.3f +- %.3f without %s (%d transits)'%(x[1],x[2],x[3] if isinstance(x[3],str) else '%.3f'%x[3],x[4]) for x in o[:2]],flush=True)
if __name__=='__main__':
    if sys.argv[1]=='scan': scan(range(int(sys.argv[2])),int(sys.argv[3]))
    else: objects([int(x) for x in sys.argv[2:]])
