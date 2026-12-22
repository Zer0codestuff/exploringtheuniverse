"""Injection and null test of the ultradense masses through the unmodified pipeline (robust rejection and priors included).
For every forced target of each claimed body: refit with the claimed (Carry 2012) mass added to the raw residuals, and 200 sign flips of whole Gaia visits and station seasons.
massinj.py -> data/solarsystem/massinj.npz, table programs/solarsystem/ultradense_injection.csv"""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import jlib as J, masses as M, numpy as np, pandas as pd, ephem as E, os, time
G=6.6743e-20; f=E.AU**3/86400**2; NF=200
def red(d,c,rng=None):
    p=J.fit(d); 
    if p.f>20: return None
    z,a=p.base(); sc=np.sqrt((a**2).sum(0)); sc[sc==0]=1; a=a[:-p.nm]; z=z[:-p.nm]; Q=J.orth(a[:,:7]); X=a[:,7:]-Q@(Q.T@a[:,7:]); X-=Q@(Q.T@X); r=z-Q@(Q.T@z); r-=Q@(Q.T@r); q,e,rr,_=p.solve(); s2=max(1.,(rr**2).sum()/max(1,len(rr)-len(q)))
    N=X.T@X/s2; v=X.T@r/s2; k=[]
    if rng is not None:   # flip whole visits (gap > 0.5 d) and whole station seasons of the final residuals of the full solution
        n=len(p.t); g=np.empty(n,int); nG=p.nG; t=p.t[:nG]; g[:nG]=np.cumsum(np.r_[0,np.diff(t)>.5]) if nG else 0; g[nG:]=p.grp[nG:]+(g[:nG].max()+1 if nG else 0); w=rr[:len(z)].copy()
        for _ in range(NF): s=rng.choice([-1.,1.],g.max()+1); y=w.copy(); y[:n]*=s[g]; k.append((X[:,c]@y)/s2)
    return N,v,np.array(k),p.ngdrop+p.ntdrop
def main():
    u=pd.read_csv('programs/solarsystem/ultradense_carry2012.csv').set_index('num'); T=[t for t in M.load('data/solarsystem/massf/')]; bad={int(t[0]) for t in T if M.quadbad(t)}; rng=np.random.default_rng(3); J.JD='data/solarsystem/forced/'; O=[]; NU=[]; t0=time.time()
    for b in range(20):
        B=J.Bin(b); mc=B.mc; idx=sorted({int(r[0]) for r in mc if int(r[1]) in u.index})
        for i in idx:
            if B.a[i+1]-B.a[i]<12 or B.ga[i+1]-B.ga[i]<25 or int(B.rec[i,1]) in bad: continue
            d=B.get(i); cs=[(j,int(m[0])) for j,m in enumerate(d['mc']) if int(m[0]) in u.index and m[2]*u.M_kg[int(m[0])]*G/(m[1]*f)>3e-6]   # claimed kick above 3 um/s
            for c,a in cs:
                x=u.M_kg[a]*G/(d['mc'][c,1]*f)-1
                try: A=red(d,c,rng)
                except Exception: continue
                if A is None: continue
                e=dict(d); e['R']=d['R']+x*d['M'][:,c]; h=d['h'].copy(); h[:,4:6]+=x*d['gM'][:,:,c]; e['h']=h
                try: I=red(e,c)
                except Exception: I=None
                if I is None: O.append((a,d['num'],x,A[0][c,c],A[1][c],np.nan,np.nan,A[3],-1)); NU.append(A[2]); continue
                O.append((a,d['num'],x,A[0][c,c],A[1][c],I[0][c,c],I[1][c],A[3],I[3])); NU.append(A[2])
        print(b,len(O),round(time.time()-t0),flush=True)
    d=pd.DataFrame(O,columns=['body','target','x','I0','v0','I1','v1','drop0','drop1']); np.savez('data/solarsystem/massinj.npz',d=d.values,null=np.array(NU)); table()
def table():
    z=np.load('data/solarsystem/massinj.npz'); d=pd.DataFrame(z['d'],columns=['body','target','x','I0','v0','I1','v1','drop0','drop1']); nu=z['null']; R=[]
    for a,g in d.groupby('body'):
        k=g.index; ok=g.I1==g.I1; m0=g.v0[ok].sum()/g.I0[ok].sum(); m1=g.v1[ok].sum()/g.I1[ok].sum(); n=nu[k].sum(0)/g.I0.sum()*np.sqrt(g.I0.sum())
        R.append(dict(num=int(a),targets=len(g),lost=int((~ok).sum()),inj=g.x.iloc[0],real=m0,recovered=m1-m0,frac=(m1-m0)/g.x.iloc[0],err=1/np.sqrt(g.I0.sum()),info_kept=g.I1.sum()/g.I0.sum(),null_rms=n.std(),null_max=abs(n).max(),drop0=g.drop0.mean(),drop1=g.drop1.mean()))
    r=pd.DataFrame(R); r.to_csv('programs/solarsystem/ultradense_injection.csv',index=False,float_format='%.5g'); pd.set_option('display.width',220); print(r.round(3).to_string())
if __name__=='__main__': table() if 'table' in sys.argv else main()
