"""Lost asteroids: joint fit of an unmatched Gaia track with every one-opposition object of the wide net (lost_cand.csv), with starts that cover all numbers of revolutions between the two dates. unk_lost.py started only at the 3 family members nearest on the sky and missed 2002 PB161.
Starts: dense family (distance, radial speed), two-body place AND motion at the date of the ground observations; best member of every separate branch, up to 10. unk_lost2.py fit PART NPART | control N
Control: tracks of known asteroids with the ground observations of one single opposition (arc below 40 d, at least 300 d from the Gaia track)."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,unk_orb as U,unk_link as L,unk_known as Kn,response as Q; from unk_lost import fam,gadd,D; AS=L.AS
def unit(a,d): return np.array([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)])
def prep(s,o):
    g=o[o.source_id==s].dropna(subset=['ra']); d,t0=fam(g,(260,161)); tb=float(L.E.tcb2tdb(np.array([t0]))[0]); Y=d[[f'y{k}' for k in range(6)]].values; S0=L.Set().gaia([s]); return dict(s=s,d=d,Y=Y,tb=tb,c0=d.chi2.min())
def link(w,ob,nst=12,el=None):
    t=np.array([r[0] for r in ob]); u=np.array([unit(r[1],r[2]) for r in ob]); i,k=0,len(ob)-1; tm=(t[i]+t[k])/2; T=np.array([t[i],t[k]]); o=np.array([Q.planets(x)[3]-Q.planets(x)[0] for x in T])+Q.topo([ob[i][3],ob[k][3]],T); p=U.pred(w['Y'],T,w['tb'],o); a=p[:,0]-u[i]; b=(p[:,1]-p[:,0])-(u[k]-u[i]); arc=max(np.linalg.norm(u[k]-u[i]),1e-4); gap=abs(tm-w['tb'])
    cost=(np.linalg.norm(a,axis=1)/np.radians(1+gap/1000.))**2+(np.linalg.norm(b,axis=1)/(.03*arc+2/AS))**2+(w['d'].chi2.values-w['c0'])/9
    if el is not None:                                       # elements of the short ground arc, trusted according to its length
        days=max((ob[-1][0]-ob[0][0]),1.); sa=np.clip(.3*(10/days)**1.5,.015,.6); si=np.clip(1.*(10/days),.3,6); d=w['d']; cost=cost+((d.a.values/el[0]-1)/sa)**2+((d.e.values-el[1])/sa)**2+((d.i.values-el[2])/si)**2
    st=[]; per=w['d'].a.values**1.5*365.25; rev=(tm-w['tb'])/per
    for j in np.argsort(cost):
        if all(abs(rev[j]-rev[q])>.12 or abs(w['d'].rho[j]/w['d'].rho[q]-1)>.04 for q in st): st.append(j)
        if len(st)>=nst or cost[j]>3000: break
    P=Q.planets(w['tb']); V=Q.planets(w['tb']+.5)[0]-Q.planets(w['tb']-.5)[0]; best=None
    for j in st:
        try:
            S=L.Set().gaia([w['s']]); pick=ob if len(ob)<13 else [ob[q] for q in np.linspace(0,len(ob)-1,12).astype(int)]; gadd(S,pick); f=L.solve(S,w['Y'][j]+np.r_[P[0],V],w['tb'],it=25)
        except Exception: continue
        if best is None or f['chi2']<best['chi2']: best=f; best['n']=len(pick)
        if best['chi2']<1.6*best['dof']: break
    return best,len(st)
if __name__=='__main__':
    o=pd.read_parquet(D+'type5.parquet')
    if sys.argv[1]=='fit':
        a,b=int(sys.argv[2]),int(sys.argv[3]); R=pd.read_csv(D+'lost_cand.csv'); ids=sorted(R.source_id.unique())[a::b]; out=[]
        for s in ids:
            w=prep(s,o)
            for r in R[R.source_id==s].itertuples():
                try: ob=sorted(Kn.obs(r.name))
                except Exception: continue
                if len(ob)<3: continue
                f,n=link(w,ob,el=(r.a,r.e,r.i))
                if f is None: continue
                out.append(dict(source_id=s,turn=r.turn,name=r.name,nobs=len(ob),chi2=f['chi2'],dof=f['dof'],starts=n,days=r.days))
                if f['chi2']<3*f['dof']: print(s,r.turn,r.name,len(ob),L.show(f),flush=True)
            pd.DataFrame(out).to_csv(D+f'lost2_{a}.csv',index=False)
        f=pd.DataFrame(out); print('fits',f.groupby('turn').size().to_dict(),'good',f[f.chi2<3*f.dof].groupby('turn').size().to_dict())
    else:
        c=pd.read_csv(D+'class.csv'); c=c[c.known&c.name.notna()].sample(int(sys.argv[2]),random_state=3); ok=0;n=0; m=pd.read_parquet(D+'mpcorb.parquet').drop_duplicates('name').set_index('name')
        for r in c.itertuples():
            try: ob=sorted(Kn.obs(r.name.split(') ')[-1] if 0 else r.name))
            except Exception as e: print(r.name,repr(e)[:60]); continue
            t=np.array([x[0] for x in ob]); q=[x for x in ob if x[3]!='258']; t=np.array([x[0] for x in q]); br=np.flatnonzero(np.diff(t)>150); seg=np.split(np.arange(len(t)),br+1); seg=[z for z in seg if len(z)>=6 and abs(t[z].mean()-r.t0)>300 and np.ptp(t[z])>4]
            if not seg: continue
            z=seg[0]; z=z[t[z]<t[z[0]]+40]; 
            if len(z)<4 or np.ptp(t[z])<4: continue
            sub=[q[k] for k in z]; f,ns=link(prep(r.source_id,o),sub,el=(m.a[r.name],m.e[r.name],m.i[r.name]) if len(sys.argv)>3 else None); n+=1; g=f is not None and f['chi2']<3*f['dof']; ok+=g; print(r.name,'gap %.0f d, arc %.1f d'%(t[z].mean()-r.t0,np.ptp(t[z])),'starts',ns,'chi2/dof %.1f'%(f['chi2']/f['dof'] if f else np.nan),'FOUND' if g else 'missed',flush=True)
        print('control',ok,'of',n)
