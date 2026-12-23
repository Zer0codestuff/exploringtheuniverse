"""Orbits of the short DR4 tracks by systematic ranging: for every distance and radial speed the other four elements are fitted to the along-scan (mas) and across-scan (0.1 to 0.6 arcsec) positions.
fit(track) -> table of rho, rhodot, chi2, state at the middle time (heliocentric, equatorial, au, au/d), a, e, i, q. unk_orb.py NAME runs all true movers."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,ephem as E,unk_match as M,numba as nb; D='data/solarsystem/unk/'; AS=206264.806; C=173.1446327
EPH=None
def prep(g):
    global EPH
    if EPH is None: EPH=E.Eph(ast=False)
    g=g.dropna(subset=['ra','dec']).sort_values('epoch'); S=EPH.planets(g.epoch.values)[0]; G=g[['x_gaia','y_gaia','z_gaia']].values-S.T
    a,d=np.radians(g.ra.values),np.radians(g.dec.values); u=np.c_[np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)]; e1=np.c_[-np.sin(a),np.cos(a),0*a]; e2=np.c_[-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)]; P=np.radians(g.position_angle_scan.values)[:,None]; al=e1*np.sin(P)+e2*np.cos(P); ac=-e1*np.cos(P)+e2*np.sin(P)
    return g.epoch.values,G,u,al,ac
@nb.njit(cache=True)
def pred(Y,t,t0,G):
    n=len(Y);m=len(t); O=np.empty((n,m,3))
    for i in range(n):
        for k in range(m):
            tau=0.
            for it in range(3):
                y=Y[i].copy(); M.drift(y,t[k]-t0-tau,M.GMS); a=y[0]-G[k,0];b=y[1]-G[k,1];c=y[2]-G[k,2]; r=np.sqrt(a*a+b*b+c*c); tau=r/C
            O[i,k,0]=a/r;O[i,k,1]=b/r;O[i,k,2]=c/r
    return O
def fit(g,rho=np.geomspace(.03,6,45),rd=np.linspace(-.022,.022,45),sal=None,sac=.35):
    t,G,u,al,ac=prep(g); t0=t.mean(); m=len(t); x=(t-t0); G0=np.array([np.interp(t0,t,G[:,k]) for k in range(3)]); import numpy.linalg as L
    c=np.array([np.polyfit(x,u[:,k],1) for k in range(3)]); u0=c[:,1]; u0/=L.norm(u0); du=c[:,0]-(c[:,0]@u0)*u0; p1=np.cross([0,0,1.],u0); p1/=L.norm(p1); p2=np.cross(u0,p1); q=EPH.planets(np.array([t0-.5,t0+.5]))[0]
    V0=g.sort_values('epoch')[['vx_gaia','vy_gaia','vz_gaia']].mean().values-(q[:,1]-q[:,0])
    R,Q=[z.ravel() for z in np.meshgrid(rho,rd,indexing='ij')]; n=len(R); th=np.zeros((n,4)); 
    if sal is None: sal=np.full(m,.010)
    def state(th):
        uu=u0+th[:,:1]*p1+th[:,1:2]*p2; uu/=L.norm(uu,axis=1)[:,None]; d=du+th[:,2:3]*p1+th[:,3:]*p2; return np.c_[G0+R[:,None]*uu,V0+Q[:,None]*uu+R[:,None]*d]
    def res(th):
        d=pred(state(th),t,t0,G)-u; return np.c_[(d*al).sum(2)*AS/sal,(d*ac).sum(2)*AS/sac]
    for it in range(4):
        r=res(th); J=np.stack([(res(th+np.eye(4)[k]*s)-r)/s for k,s in enumerate((1e-6,1e-6,1e-6,1e-6))],2); A=np.einsum('nij,nik->njk',J,J); b=np.einsum('nij,ni->nj',J,r); A+=np.eye(4)*1e-9*np.trace(A,axis1=1,axis2=2)[:,None,None]; th=th-L.solve(A,b[...,None])[...,0]
    r=res(th); Y=state(th); return pd.DataFrame(dict(rho=R,rd=Q,chi2=(r**2).sum(1),**{f'y{k}':Y[:,k] for k in range(6)})).join(elem(Y)),t0,2*m-6
def elem(Y):
    x,v=Y[:,:3],Y[:,3:]; r=np.linalg.norm(x,axis=1); al=2/r-(v**2).sum(1)/M.GMS; h=np.cross(x,v); o=np.radians(84381.448/3600); hz=-np.sin(o)*h[:,1]+np.cos(o)*h[:,2]; H=np.linalg.norm(h,axis=1); e=np.sqrt(np.maximum(0,1-H**2/M.GMS*al)); a=1/al; return pd.DataFrame(dict(a=a,e=e,i=np.degrees(np.arccos(hz/H)),q=H**2/M.GMS/(1+e),r=r))
def salof(g):
    g=g.dropna(subset=['ra','dec']).sort_values('epoch'); P=np.radians(g.position_angle_scan.values); d0=np.radians(g.dec.mean()); al=((g.ra-g.ra.mean())*np.cos(d0)*np.sin(P)+(g.dec-g.dec.mean())*np.cos(P)).values*3600; t=g.epoch.values; tr=g.transit_id.values; out=np.zeros(len(g)); R=[]
    for k in np.unique(tr):
        w=tr==k; 
        if w.sum()>=4: r=al[w]-np.polyval(np.polyfit(t[w]-t[w].mean(),al[w],1),t[w]-t[w].mean()); R.append((r**2).sum()/(w.sum()-2))
    s=np.sqrt(np.median(R)) if R else .012
    for k in np.unique(tr): w=tr==k; out[w]=np.sqrt(max(s,.003)**2+.002**2*w.sum())
    return out
def describe(g,**k):
    d,t0,dof=fit(g,sal=salof(g),sac=.6,**k); d=d[np.isfinite(d.chi2)]; m=d.chi2.min(); d['dchi']=d.chi2-m; b=d[(d.dchi<9)&(d.e<1)&(d.q>.1)]; h=d[(d.dchi<9)]; o=dict(chi2=m,dof=dof,nb=len(b),nall=len(h))
    for c in ('rho','a','e','i','q'): o[c+'0'],o[c+'1']=(b[c].min(),b[c].max()) if len(b) else (np.nan,np.nan)
    mb=b[(b.a>1.6)&(b.a<5.5)&(b.e<.5)]; o['main']=mb.dchi.min() if len(mb) else np.nan; o['hyponly']=len(b)==0; return d,t0,o
if __name__=='__main__':
    nm=sys.argv[1]; o=pd.read_parquet(D+nm+'.parquet'); 
    if nm=='control':
        tr=pd.read_parquet(D+'control_tracks.parquet'); o=o[o.transit_id.isin(tr.transit_id)]; n=o.groupby('source_id').transit_id.nunique(); ids=n[n>1].index[:40]
    else:
        c=pd.read_csv(D+'census.csv').set_index('source_id'); ids=c.index[c.cls.str.startswith('real')]
    R=[]
    for k in ids: g=o[o.source_id==k]; d,t0,q=describe(g); R.append(dict(source_id=k,ntr=g.transit_id.nunique(),span=np.ptp(g.epoch),G=g.g_mag.mean(),**q))
    r=pd.DataFrame(R)
    if nm!='control':
        r['id']=np.where(r.source_id.isin(c.index[c.A]),'A',np.where(r.source_id.isin(c.index[c.B]),'B','-')); r=r.merge(c[['elong','eclat','rate_ash','ra','dec','t0']],left_on='source_id',right_index=True)
    r.to_csv(D+f'orb_{nm}.csv',index=False); print(r.sort_values(['id','span'] if 'id' in r else 'span').drop(columns=['nall']).round(2).to_string(index=False) if '-v' in sys.argv else r.describe().round(2).to_string())
