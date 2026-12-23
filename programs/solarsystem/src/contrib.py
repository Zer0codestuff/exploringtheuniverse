"""Which part of the position error makes which part of the false A2. The solution is linear: the response of A2 to each part of the correction is computed exactly. contrib.py run K N STEP | read"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,time,glob; import sysbias as B,jlib as J; from recipe import offset; from sysmap import near
GR={'ATLAS':['T05','T08','M22','W68'],'Catalina':['G96','703','V06'],'Pan-STARRS':['F51','F52'],'LINEAR':['704'],'other':None}
PART=[f'{g} {c}' for g in GR for c in ('RA','Dec')]+['before 2010','after 2010','recipe ATLAS','recipe Catalina UCAC4','recipe all','all']
def run(K,N,step):
    X=np.load(B.D+'offsets.npz')['X']; R=[]; t0=time.time(); gi=np.full(50000,4)
    for k,g in enumerate(list(GR)[:4]): gi[[B.code(s) for s in GR[g]]]=k
    for b,num,d in B.objs(K,N,step):
        try:
            p=J.fit(d); h=d['h'][p.m]; c=B.corr(num,h,X); ra,de=B.sky(num,h); g=gi[h[:,1].astype(int)]; y=2010+h[:,0]/365.25; 
            _,cat=near(num,h); cat=cat.view('u1').astype(int); n=len(h); Z=np.zeros((p.nG+2*n,len(PART))); r0,r1=slice(p.nG,p.nG+n),slice(p.nG+n,p.nG+2*n)
            for k in range(5): Z[r0,2*k]=np.where(g==k,c[:,0],0); Z[r1,2*k+1]=np.where(g==k,c[:,1],0)
            for k,m in ((10,y<2010),(11,y>=2010),(15,y>0)): Z[r0,k]=np.where(m,c[:,0],0); Z[r1,k]=np.where(m,c[:,1],0)
            rc=offset(h[:,1].astype(int),cat,y,ra,np.radians(de))
            for k,m in ((12,g==0),(13,g==1),(14,y>0)): Z[r0,k]=np.where(m,rc[:,0],0); Z[r1,k]=np.where(m,rc[:,1],0)
            _,a=p.base(p.Ang[:,1:2]); dd=np.sqrt((a**2).sum(0)); dd[dd==0]=1; q=a/dd; C=np.linalg.pinv(q.T@q,rcond=1e-14,hermitian=True); W=np.r_[p.W(Z),np.zeros((len(p.B),len(PART)))]; res=(C@(q.T@W))[-1]/dd[-1]; R.append([num,np.sqrt(C[-1,-1])/dd[-1],*res])
        except Exception as ex: print('fail',num,repr(ex)[:80],flush=True); continue
        if len(R)%2000==0: print(b,len(R),round(time.time()-t0),flush=True)
    np.savez(B.D+f'c{K}.npz',x=np.array(R)); print('done',len(R),round(time.time()-t0),flush=True)
def nogaia(K,N,step):
    """false A2 of the recipe positions for fits without any Gaia data (what most users fit): num, error of A2, response to ATLAS alone and to all affected stations"""
    R=[]
    for b,num,d in B.objs(K,N,step):
        try:
            p0=J.fit(d); p=J.Prob(d,gkeep=p0.gk,gaia=False); h=d['h'][p.m]; ra,de=B.sky(num,h); y=2010+h[:,0]/365.25; _,cat=near(num,h); st=h[:,1].astype(int); rc=offset(st,cat.view('u1').astype(int),y,ra,np.radians(de)); at=np.isin(st,[B.code(s) for s in GR['ATLAS']]); Z=np.array([np.r_[np.where(at,rc[:,0],0),np.where(at,rc[:,1],0)],np.r_[rc[:,0],rc[:,1]]]).T
            _,a=p.base(p.Ang[:,1:2]); dd=np.sqrt((a**2).sum(0)); dd[dd==0]=1; q=a/dd; C=np.linalg.pinv(q.T@q,rcond=1e-14,hermitian=True); W=np.r_[p.W(Z),np.zeros((len(p.B),2))]; res=(C@(q.T@W))[-1]/dd[-1]; R.append([num,d['H'],np.sqrt(C[-1,-1])/dd[-1],*res])
        except Exception as ex: print('fail',num,repr(ex)[:80],flush=True); continue
    np.savez(B.D+f'g{K}.npz',x=np.array(R)); x=np.array(R); w=1/x[:,2]**2; print('no Gaia:',len(R),'asteroids; median error of A2 %.0f e-16; false A2 from ATLAS weighted rms %.0f, median |.| %.0f, mean %.0f; all stations rms %.0f, median %.0f, mean %.0f; |false A2|/error median %.2f, 99%% %.2f'%(1e3*np.median(x[:,2]),1e3*np.sqrt(np.average(x[:,3]**2,weights=w)),1e3*np.median(np.abs(x[:,3])),1e3*np.average(x[:,3],weights=w),1e3*np.sqrt(np.average(x[:,4]**2,weights=w)),1e3*np.median(np.abs(x[:,4])),1e3*np.average(x[:,4],weights=w),np.median(np.abs(x[:,4]/x[:,2])),np.percentile(np.abs(x[:,4]/x[:,2]),99)),flush=True)
def read():
    import famsys as S; d=pd.DataFrame(np.concatenate([np.load(f)['x'] for f in sorted(glob.glob(B.D+'c?.npz'))]),columns=['num','eR']+PART); d['num']=d.num.astype(int); a=S.allc(range(20)); po=S.fit(a[a.famn.isna()],'+ node, perihelion'); m=a.merge(d,on='num'); m['pat']=S.predict(po,m,'+ node, perihelion'); w=1/m.s**2; print(len(m),'asteroids; false A2 in 1e-16 au/d2: weighted rms of the response, share of the observed smooth pattern')
    for c in PART: print('%-28s rms %5.1f  share %.3f'%(c,1e3*np.sqrt(np.average(m[c]**2,weights=w)),(w*m.pat*m[c]).sum()/(w*m.pat**2).sum()))
    print('observed pattern rms %.1f'%(1e3*np.sqrt(np.average(m.pat**2,weights=w))))
if __name__=='__main__': {'run':run,'nogaia':nogaia}[sys.argv[1]](*[int(v) for v in sys.argv[2:5]]) if sys.argv[1]!='read' else read()
