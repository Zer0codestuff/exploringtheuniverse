"""Are unmatched movers known asteroids with short arcs? Wide net on the plane, perihelion and size of every one-opposition orbit, then a joint fit of the Gaia track with the MPC observations of each candidate. unk_lost.py cand | fetch | fit [TURN]"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,os,time,unk_orb as U,unk_link as L,unk_known as Kn,response as Q; from unk_oneopp_lib import node,ids58; D=L.D
TURN=(0.,40.,-40.)
def fam(g,n=(90,61)):
    d,t0,_=U.fit(g,rho=np.geomspace(.3,5,n[0]),rd=np.linspace(-.016,.016,n[1]),sal=U.salof(g),sac=.6); d=d[np.isfinite(d.chi2)]; d=d[(d.chi2-d.chi2.min()<16)&(d.e<.95)].reset_index(drop=True); return d,t0
def lon(Y):
    o=np.radians(84381.448/3600); c,s=np.cos(o),np.sin(o); r=lambda p:np.c_[p[:,0],c*p[:,1]+s*p[:,2],-s*p[:,1]+c*p[:,2]]; x,v=r(Y[:,:3]),r(Y[:,3:]); h=np.cross(x,v); e=np.cross(v,h)/U.M.GMS-x/np.linalg.norm(x,axis=1)[:,None]; n=np.c_[-h[:,1],h[:,0],0*h[:,0]]; n/=np.linalg.norm(n,axis=1)[:,None]; k=np.cross(h,n); k/=np.linalg.norm(k,axis=1)[:,None]; return np.degrees(np.arctan2((e*k).sum(1),(e*n).sum(1)))%360
def cand():
    m=pd.read_parquet(D+'mpcorb.parquet'); m=m[m.arc.astype(str).str.contains('day')&m.a.between(.6,7)&(m.e<.97)].reset_index(drop=True); m['days']=m.arc.str.extract(r'(\d+)')[0].astype(float); o=pd.read_parquet(D+'type5.parquet'); R=[]; q=m.a.values*(1-m.e.values); w=lambda x:(x+180)%360-180
    for s in ids58():
        g=o[o.source_id==s].dropna(subset=['ra']); d,t0=fam(g); Y=d[[f'y{k}' for k in range(6)]].values; P=Q.planets(t0); E_=(P[3]-P[0])*1.01; hr=np.linalg.norm(Y[:,:3],axis=1); r=np.linalg.norm(Y[:,:3]-E_,axis=1); al=np.arccos(np.clip((r*r+hr*hr-E_@E_)/(2*r*hr),-1,1)); H=g.g_mag.mean()-5*np.log10(r*hr)+2.5*np.log10(.85*np.exp(-3.33*np.tan(al/2)**.63)+.15*np.exp(-1.87*np.tan(al/2)**1.22)); nd,pe=node(Y),lon(Y)
        k=np.linspace(0,len(d)-1,min(len(d),250)).astype(int); 
        for dn in TURN:
            f=1+4/np.maximum(m.days.values,1); best=np.full(len(m),99.); 
            for j in k: si=np.sin(np.radians(d.i[j])); z=((m.i.values-d.i[j])/(.5*f))**2+(w(m.node.values+dn-nd[j])*si/(.5*f))**2+((q-d.q[j])/(.05*f))**2+(w(m.w.values+m.node.values+dn-pe[j]-nd[j])*max(d.e[j],.1)/(2*f))**2+((m.H.values-H[j])/.5)**2; best=np.minimum(best,z)
            c=np.where(best<6)[0]; R+=[(s,dn,m.name[a],best[a],m.days[a],m.H[a],m.a[a],m.e[a],m.i[a]) for a in c]
    R=pd.DataFrame(R,columns='source_id turn name z days H a e i'.split()); R.to_csv(D+'lost_cand.csv',index=False); print(R.groupby('turn').agg(n=('z','size'),des=('name','nunique')),'names',R.name.nunique()); print(R[R.name=='2018 VX3'])
def fetch():
    R=pd.read_csv(D+'lost_cand.csv'); n=0
    for d in R.name.unique():
        try: Kn.obs(d); n+=1
        except Exception as e: print(d,repr(e)[:80],flush=True); time.sleep(3)
        if n%200==0: print(n,flush=True)
def gadd(S,R,sg=.6):
    t=np.array([r[0] for r in R]); p=np.array([Q.planets(x)[3] for x in t])+Q.topo([r[3] for r in R],t); a=np.array([r[1] for r in R]); d=np.array([r[2] for r in R]); S.add(t,p,np.c_[np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)],np.c_[-np.sin(a),np.cos(a),0*a],np.c_[-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)],np.full(len(R),sg),np.full(len(R),sg),['V']*len(R))
def fit():
    R=pd.read_csv(D+'lost_cand.csv'); o=pd.read_parquet(D+'type5.parquet'); out=[]
    for s,x in R.groupby('source_id'):
        g=o[o.source_id==s].dropna(subset=['ra']); d,t0=fam(g,(45,41)); tb=float(L.E.tcb2tdb(np.array([t0]))[0]); P=Q.planets(tb); V=(Q.planets(tb+.5)[0]-Q.planets(tb-.5)[0]); Y0=d[[f'y{k}' for k in range(6)]].values+np.r_[P[0],V]; S0=L.Set(); S0.gaia([s])
        for r in x.itertuples():
            try: ob=Kn.obs(r.name)
            except Exception: continue
            if len(ob)<3: continue
            # nearest family members at the date of the ground observations
            tm=ob[len(ob)//2][0]; X=Q.prop(tb,Y0,np.zeros((len(Y0),3)),np.array([tm]))[0]; p=X[:,:3]-Q.planets(tm)[3]; p/=np.linalg.norm(p,axis=1)[:,None]; a,b=ob[len(ob)//2][1:3]; u=np.array([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)]); j=np.argsort(-(p@u))[:3]; best=None
            for y in Y0[j]:
                try:
                    S=L.Set(); S.gaia([s]); gadd(S,ob); f=L.solve(S,y,tb,it=18)
                    if best is None or f['chi2']<best['chi2']: best=f
                    if best['chi2']<2*best['dof']: break
                except Exception: pass
            if best is None: continue
            out.append(dict(source_id=s,turn=r.turn,name=r.name,nobs=len(ob),chi2=best['chi2'],dof=best['dof'],dt=tm-tb,days=r.days))
            if best['chi2']<3*best['dof']: print(s,r.turn,r.name,len(ob),L.show(best),'dt %.0f'%(tm-tb),flush=True)
        pd.DataFrame(out).to_csv(D+'lost_fit.csv',index=False)
    f=pd.DataFrame(out); print('fits',f.groupby('turn').size().to_dict(),'good (chi2 < 3 per dof)',f[f.chi2<3*f.dof].groupby('turn').size().to_dict())
if __name__=='__main__': dict(cand=cand,fetch=fetch,fit=fit)[sys.argv[1]]()
