"""Could an unmatched mover be a catalogued asteroid with a poor orbit (seen in one opposition only)? Every one-opposition orbit is carried (two bodies) to the date of each of the 58; count those near in place, motion and brightness whose plane and shape also lie on the family of orbits allowed by Gaia; control: the same with the node turned."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,unk_orb as U,response as Q,unk_match as M; D='data/solarsystem/unk/'; JD=2455197.5; GM=2.9591220828411956e-4; ob=np.radians(84381.448/3600)
m=pd.read_parquet(D+'mpcorb.parquet'); m=m[m.arc.astype(str).str.contains('day')&m.a.between(.7,6)&(m.e<.95)].reset_index(drop=True); m['days']=m.arc.str.extract(r'(\d+)')[0].astype(float); print(len(m),'one-opposition orbits; arc quantiles',m.days.quantile([.1,.5,.9]).tolist())
def kep(x,t,dn=0.):
    n=np.sqrt(GM/x.a.values**3); ep=x.ep.values-JD if x.ep.iloc[0]>2e6 else x.ep.values; A=np.radians(x.M.values)+n*(t-ep); e=x.e.values; X=A+e*np.sin(A)
    for _ in range(12): X-=(X-e*np.sin(X)-A)/(1-e*np.cos(X))
    a=x.a.values; r=a*(1-e*np.cos(X)); px,py=a*(np.cos(X)-e),a*np.sqrt(1-e*e)*np.sin(X); vx,vy=-np.sin(X)*n*a*a/r,np.sqrt(1-e*e)*np.cos(X)*n*a*a/r; w,N,i=np.radians(x.w.values),np.radians(x.node.values+dn),np.radians(x.i.values); cw,sw,cN,sN,ci,si=np.cos(w),np.sin(w),np.cos(N),np.sin(N),np.cos(i),np.sin(i); f=lambda p,q:np.c_[(cN*cw-sN*sw*ci)*p+(-cN*sw-sN*cw*ci)*q,(sN*cw+cN*sw*ci)*p+(-sN*sw+cN*cw*ci)*q,sw*si*p+cw*si*q]; g=lambda z:np.c_[z[:,0],np.cos(ob)*z[:,1]-np.sin(ob)*z[:,2],np.sin(ob)*z[:,1]+np.cos(ob)*z[:,2]]; return g(f(px,py)),g(f(vx,vy))
def node(Y):
    o=ob; x,v=Y[:,:3],Y[:,3:]; h=np.cross(x,v); h=np.c_[h[:,0],np.cos(o)*h[:,1]+np.sin(o)*h[:,2],-np.sin(o)*h[:,1]+np.cos(o)*h[:,2]]; return np.degrees(np.arctan2(h[:,0],-h[:,1]))%360
c=pd.read_csv(D+'census.csv').set_index('source_id'); com={-4164632357,-4161343285,-4172281477,-4171251926}; ids=[s for s in c.index[c.cls.str.startswith('real')&~c.A&~c.B] if s not in com]; o=pd.read_parquet(D+'type5.parquet'); R=[]; print(len(ids),'movers')
for s in ids:
    g=o[o.source_id==s].dropna(subset=['ra']); d,t0,_=U.fit(g,rho=np.geomspace(.3,5,110),rd=np.linspace(-.016,.016,81),sal=U.salof(g),sac=.6); d=d[np.isfinite(d.chi2)]; d=d[(d.chi2-d.chi2.min()<16)&(d.e<.95)]; nd=node(d[[f'y{k}' for k in range(6)]].values); G0=g.g_mag.mean(); u0=np.array([np.interp(t0,g.epoch.sort_values(),g.sort_values('epoch')[k]) for k in ('ra','dec')]); a,b=np.radians(u0); u0=np.array([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)]); P=Q.planets(t0); E_=(P[3]-P[0])*1.01
    for dn in (0.,25.,-25.,50.,-50.,80.,-80.):
        x,v=kep(m,t0,dn); q=x-E_; r=np.linalg.norm(q,axis=1); sep=np.degrees(np.arccos(np.clip(q@u0/r,-1,1))); hr=np.linalg.norm(x,axis=1); al=np.arccos(np.clip((r*r+hr*hr-E_@E_)/(2*r*hr),-1,1)); V=m.H.values+5*np.log10(r*hr)-2.5*np.log10(.85*np.exp(-3.33*np.tan(al/2)**.63)+.15*np.exp(-1.87*np.tan(al/2)**1.22)); w=np.where((sep<6)&(abs(V-G0)<1.3))[0]
        if not len(w) or not len(d): continue
        N=(m.node.values[w]+dn)%360; z=np.sqrt(((m.a.values[w][:,None]-d.a.values)/.03)**2+((m.e.values[w][:,None]-d.e.values)/.03)**2+((m.i.values[w][:,None]-d.i.values)/.5)**2+(((N[:,None]-nd+180)%360-180)/1.5)**2).min(1)
        for k,j in enumerate(w): 
            if z[k]<4: R.append((s,dn,m.name[j],sep[w[k]],z[k],V[w[k]]-G0,m.days[j],m.a[j],m.e[j],m.i[j]))
R=pd.DataFrame(R,columns='source_id turn name sep z dV days a e i'.split()); R.to_csv(D+'oneopp.csv',index=False)
for zc in (1,2,3,4): x=R[R.z<zc]; print('z <',zc,'true',(x.turn==0).sum(),'turned, mean of 6',(x.turn!=0).sum()/6)
print(R[(R.turn==0)].sort_values('z').head(25).round(2).to_string())
