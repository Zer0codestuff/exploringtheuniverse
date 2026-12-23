"""Isolated tracklet file of the MPC (observations nobody could give to an object) against the unidentified Gaia movers.
parse -> itf/obs.parquet, itf/trk.parquet ; run [DAYS] [SHIFT] -> tracklets on the predicted path (SHIFT moves the tracklets in time by whole days, as the false alarm test)"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,gzip,unk_orb as U,unk_match as M,unk_fit as F; D=U.D; I=D+'itf/'
def parse():
    R=[]; T0=pd.Timestamp(2010,1,1); day={}
    for l in gzip.open(I+'itf.txt.gz','rt',errors='replace'):
        y=l[15:19]
        if not('2002'<=y<='2026') or l[14] in 'Rrsvx' : continue
        try:
            k=l[15:25]
            if k not in day: day[k]=(pd.Timestamp(int(y),int(l[20:22]),int(l[23:25]))-T0).days
            m=l[65:70].strip(); R.append((l[5:12].strip(),l[77:80],day[k]+float('0'+l[25:32].strip()),15*(int(l[32:34])+int(l[35:37])/60+float(l[38:44])/3600),(-1 if l[44]=='-' else 1)*(int(l[45:47])+int(l[48:50])/60+float(l[51:56] or 0)/3600),float(m) if m else np.nan,l[70],l[71]))
        except ValueError: continue
    d=pd.DataFrame(R,columns='trk st t ra dec mag band cat'.split()); d['t']=d.t+(69.184+.0)/86400*1.0; d=d.sort_values(['st','trk','t']).reset_index(drop=True); new=(d.st!=d.st.shift())|(d.trk!=d.trk.shift())|(d.t-d.t.shift()>.5); d['id']=new.cumsum(); d.to_parquet(I+'obs.parquet'); g=d.groupby('id'); a,b=g.first(),g.last(); t=pd.DataFrame(dict(trk=a.trk,st=a.st,n=g.size(),t=g.t.mean(),t0=a.t,t1=b.t,ra0=a.ra,dec0=a.dec,ra1=b.ra,dec1=b.dec,mag=g.mag.median())); t.to_parquet(I+'trk.parquet'); print(len(d),'observations',len(t),'tracklets',t.st.value_counts().head(8).to_dict())
def samples(g,n=400):
    """states that fit the Gaia track: ranging grid, or draws from the covariance when the free fit is well determined"""
    sal=U.salof(g); d,t0,_=U.fit(g,rho=np.geomspace(.05,6,120),rd=np.linspace(-.022,.022,121),sal=sal,sac=.6); d=d[np.isfinite(d.chi2)]; m=d.chi2.min(); b=d[(d.chi2-m<12)&(d.e<.95)&(d.q>.3)]
    if len(b)>=60: return b[[f'y{k}' for k in range(6)]].values,t0,'grid',len(b)
    o=F.refine(g); rg=np.random.default_rng(0); return rg.multivariate_normal(o['Y'],o['C']*4,n,method='svd'),o['t0'],'fit',n
def uv(r,d): r,d=np.radians(r),np.radians(d); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
def run(W=12.,shift=0.):
    t=pd.read_parquet(I+'trk.parquet'); t=t[(t.t1-t.t0>.003)].copy(); t['t0']+=shift;t['t1']+=shift; t['t']+=shift; t=t.sort_values('t').reset_index(drop=True); eph=U.E.Eph(ast=False); s=pd.read_csv(D+'orb_type5.csv'); s=s[s.id=='-'] if '-all' not in sys.argv else s; out=[]
    tt=t.t.values; u0,u1=uv(t.ra0.values,t.dec0.values),uv(t.ra1.values,t.dec1.values); g0=pd.read_csv(D+'idA_type5.csv')
    for sid in s.source_id:
        g=F.load([sid]); Y,te,kind,ns=samples(g); i0,i1=np.searchsorted(tt,[te-W,te+W]); 
        if i1<=i0: continue
        c=uv(*g[['ra','dec']].iloc[[0]].values.T)[0]; k=np.arange(i0,i1); k=k[(u0[k]@c)>np.cos(np.radians(1.5+1.2*W))]
        if len(k)==0: out.append((sid,kind,0,0)); continue
        x,_,ea,_=eph.sunearth(np.r_[t.t0.values[k],t.t1.values[k]]); E_=(ea-x).T; n=len(k); res=[]
        nights=np.round(t.t0.values[k]*4).astype(int)
        for h in np.unique(nights):
            w=np.where(nights==h)[0]; O=np.empty((len(Y),2*len(w),3)); P=U.pred(Y,np.r_[t.t0.values[k][w],t.t1.values[k][w]],te,np.r_[E_[w],E_[n+w]])
            A,B=P[:,:len(w)],P[:,len(w):]; da=(A-u0[k][w]); db=(B-u1[k][w]); sep=np.linalg.norm(da,axis=2)*U.AS; rt=np.linalg.norm((B-A)-(u1[k][w]-u0[k][w]),axis=2)*U.AS; 
            gr=np.sort(np.linalg.norm(A[:,:1]-A[:1,:1],axis=2)[:,0])[-1]*U.AS/np.sqrt(ns) ; lim=20+2*gr*(kind=='grid')
            z=np.where((sep<lim)&(rt<4),sep,np.inf); j=z.argmin(0)
            for q in range(len(w)):
                if np.isfinite(z[j[q],q]): res.append((k[w[q]],z[j[q],q],rt[j[q],q],lim))
        for a,b_,c_,l in res: r=t.iloc[a]; print(sid,kind,'tracklet',r.trk,r.st,'dt %.2f'%(r.t0-te),'sep %.1f lim %.0f rate %.2f'%(b_,l,c_),'mag',r.mag,'G %.2f'%g.g_mag.mean(),'n',r.n,flush=True)
        out.append((sid,kind,n,len(res)))
    o=pd.DataFrame(out,columns='sid kind near hit'.split()); print('sources',len(o),'with tracklets in the area',(o.near>0).sum(),'tracklets near',o.near.sum(),'hits',o.hit.sum(),'in sources',(o.hit>0).sum())
if __name__=='__main__':
    parse() if sys.argv[1]=='parse' else run(*[float(x) for x in sys.argv[2:4]])
