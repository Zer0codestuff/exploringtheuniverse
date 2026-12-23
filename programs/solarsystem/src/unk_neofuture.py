"""The orbit in time: clones from the covariance, 1950 to 2126: approaches to the Earth under 0.1 au, smallest distance between the orbits (MOID), brightness windows. unk_neofuture.py ORBIT.json NCLONES"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import json,numpy as np,pandas as pd,unk_link as L,unk_neopred as P,unk_near as K,unk_match as MM; D='data/solarsystem/unk/neo/'; Q=L.Q; s=P.load(sys.argv[1]); n=int(sys.argv[2]); tb=s['t0']; Y=P.clones(s,n); Y[0]=s['y']; dt=lambda t:(pd.Timestamp('2010-01-01')+pd.Timedelta(days=float(t))).strftime('%Y-%m-%d')
def moid(y,t):      # distance between the two osculating ellipses
    S0=Q.planets(t)[0]; vs=Q.planets(t+.5)[0]-Q.planets(t-.5)[0]; E=Q.planets(t)[3]; ve=Q.planets(t+.5)[3]-Q.planets(t-.5)[3]
    def ell(r,v,m=4000): h=np.cross(r,v); mu=MM.GMS; e=np.cross(v,h)/mu-r/np.linalg.norm(r); ec=np.linalg.norm(e); a=1/(2/np.linalg.norm(r)-v@v/mu); p=e/ec; q=np.cross(h/np.linalg.norm(h),p); X=np.linspace(0,2*np.pi,m,endpoint=False)[:,None]; return a*((np.cos(X)-ec)*p+np.sqrt(1-ec**2)*np.sin(X)*q)
    from scipy.spatial import cKDTree
    A,B=ell(y[:3]-S0,y[3:]-vs,20000),ell(E-S0,ve,20000); return cKDTree(B).query(A)[0].min()
out={}; X=[]; edges=np.arange(tb,42480.,360.); y=Y.copy(); step=.25; ap={i:[] for i in range(n)}
for d_,(e0,sg) in {'future':(tb,1),'past':(tb,-1)}.items():
    y=Y.copy(); t0=tb; end=42480. if sg>0 else -21900.
    while (end-t0)*sg>1:
        t1=t0+sg*min(400.,abs(end-t0)); T=np.arange(t0+sg*step,t1+sg*step/2,sg*step); X=Q.prop(t0,y,np.zeros((n,3)),T); E=np.array([Q.planets(t)[3] for t in T]); r=np.linalg.norm(X[:,:,:3]-E[:,None],axis=2); pad=r
        for i in range(n):
            k=np.flatnonzero((r[1:-1,i]<=r[:-2,i])&(r[1:-1,i]<r[2:,i])&(r[1:-1,i]<.12))+1
            for j in k: v=X[j,i,3:]-(E[j+1]-E[j-1])/(T[j+1]-T[j-1]); x=X[j,i,:3]-E[j]; u=np.clip(-(x@v)/(v@v),-.3,.3); ap[i].append((T[j]+u,np.linalg.norm(x+v*u)))
        y=X[-1]; t0=T[-1]
        if n>1: print(dt(t0),'spread of clones, km along: %.0f'%(np.linalg.norm(y[:,:3]-y[0,:3],axis=1).std()*1.496e8),'nearest so far %.4f'%min(q[1] for i in ap for q in ap[i]) if any(ap.values()) else '',flush=True) if int(abs(t0-tb)/400)%10==0 else None
    if sg>0: Yend=y
a=pd.DataFrame([(i,t,d) for i in ap for t,d in ap[i]],columns=['clone','t','dist']); a.to_csv(D+'approaches.csv',index=False); a=a.sort_values('t'); g=(a.t.diff()>120).cumsum(); print('approaches under 0.1 au (nominal and clones)')
for _,x in a.groupby(g):
    nom=x[x.clone==0]; print(dt(x.t.median()),'clones %d of %d'%(x.clone.nunique(),n),'time spread d %.2f'%x.t.std(),'distance: nominal',nom.dist.round(4).tolist(),'min %.4f median %.4f max %.4f'%(x.dist.min(),x.dist.median(),x.dist.max()))
print('MOID today-like epochs:',{dt(t):round(float(moid(Q.prop(tb,Y[:1],np.zeros((1,3)),np.array([t]))[0,0],t)),5) for t in (tb-30,tb+100,6200.,15000.,30000.,42000.)})
