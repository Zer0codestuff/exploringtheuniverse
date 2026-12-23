"""How complete is the DR4 search for unmatched objects? Objects that got their designation after January 2025 (not in the catalogue DPAC used) and have orbits over several oppositions: predicted Gaia transits (scanning law) against the type 5 sources. Numbered asteroids give the detection rate per transit. unk_eff.py new|miss|cal"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import re,numpy as np,pandas as pd,numba as nb,response as Q,ephem as E,time; D='data/solarsystem/unk/'; mode=sys.argv[1]; K=lambda x:re.sub(' ','',str(x)).upper(); JD=2455197.5; GM=2.9591220828411956e-4
m=pd.read_parquet(D+'mpcorb.parquet'); q=pd.read_parquet(D+'src.parquet').drop_duplicates('source_id')
if mode=='new':
    h=m.name.str.extract(r'(\d{4}) ([A-Z])'); new=(h[0].astype(float)>=2025)&~m.name.str.contains('P-L|T-')&~((h[0]=='2025')&(h[1]=='A')); m=m[new&~m.name.map(lambda x:K(re.sub(r'^\(\d+\)','',x))).isin(set(q.denomination.map(K)))&~m.arc.astype(str).str.contains('day')&(m.H<21)].copy()
elif mode=='miss':
    n=pd.to_numeric(m.name.str.extract(r'^\((\d+)\)')[0]); m['num']=n.fillna(0).astype(int); m=m[~m.num.isin(set(q.number_mp)-{0,-1})&~m.name.map(lambda x:K(re.sub(r'^\(\d+\)','',x))).isin(set(q.denomination.map(K)))&~m.arc.astype(str).str.contains('day')&(m.H<21.5)].copy()
else:
    n=pd.to_numeric(m.name.str.extract(r'^\((\d+)\)')[0]); m=m[n.notna()&(n%60==7)&(n<800000)].copy(); m['num']=n[m.index].astype(int)
m=m[m.a.between(.7,6)&(m.e<.9)].reset_index(drop=True); print(len(m),'objects')
ob=np.radians(84381.448/3600)
def kep(x,t):                                                 # heliocentric equatorial state, two bodies; x: frame, t: days since J2010 TDB
    n=np.sqrt(GM/x.a.values**3); ep=x.ep.values-JD if x.ep.iloc[0]>2e6 else x.ep.values; M=np.radians(x.M.values)+n*(t-ep); e=x.e.values; X=M+e*np.sin(M)
    for _ in range(12): X-=(X-e*np.sin(X)-M)/(1-e*np.cos(X))
    a=x.a.values; r=a*(1-e*np.cos(X)); p=np.array([a*(np.cos(X)-e),a*np.sqrt(1-e*e)*np.sin(X)]); v=np.array([-np.sin(X),np.sqrt(1-e*e)*np.cos(X)])*(n*a*a/r); w,N,i=[np.radians(x[c].values) for c in ('w','node','i')]; cw,sw,cN,sN,ci,si=np.cos(w),np.sin(w),np.cos(N),np.sin(N),np.cos(i),np.sin(i)
    R=np.array([[cN*cw-sN*sw*ci,-cN*sw-sN*cw*ci],[sN*cw+cN*sw*ci,-sN*sw+cN*cw*ci],[sw*si,cw*si]]); f=lambda z:np.einsum('ijk,jk->ki',R,z); o=lambda z:np.c_[z[:,0],np.cos(ob)*z[:,1]-np.sin(ob)*z[:,2],np.sin(ob)*z[:,1]+np.cos(ob)*z[:,2]]; return o(f(p)),o(f(v))
ph=lambda al:-2.5*np.log10(.85*np.exp(-3.33*np.tan(al/2)**.63)+.15*np.exp(-1.87*np.tan(al/2)**1.22))
def mag(h,G,H): r=np.linalg.norm(h,axis=-1); d=h-G; dl=np.linalg.norm(d,axis=-1); R=np.linalg.norm(G,axis=-1); al=np.arccos(np.clip((r*r+dl*dl-R*R)/(2*r*dl),-1,1)); el=np.arccos(np.clip((dl*dl+R*R-r*r)/(2*dl*R),-1,1)); return H+5*np.log10(r*dl)+ph(al),np.degrees(el)
T0,T1=2526.,3672.; ok=np.zeros(len(m),bool)
for t in np.arange(T0,T1,12.): P=Q.planets(t); G=(P[3]-P[0])*1.01; V,el=mag(kep(m,t)[0],G,m.H.values); ok|=(V<(20.9 if mode=="miss" else 21.0))&(el>44)&(el<136)
m=m[ok].reset_index(drop=True); print(len(m),'reach V 21.0 inside the field of regard',flush=True)
te=float(np.round((m.ep.iloc[0]-JD) if m.ep.iloc[0]>2e6 else m.ep.iloc[0])); P=Q.planets(te); vs=Q.planets(te+.5)[0]-Q.planets(te-.5)[0]; h,v=kep(m,te); Y=np.c_[h+P[0],v+vs]; tt=np.arange(T1+4,T0-5,-4.); t_=time.time(); X=[]
for a in range(0,len(m),400): X.append(Q.prop(te,Y[a:a+400],np.zeros((len(Y[a:a+400]),3)),tt).transpose(1,0,2)); print(a,round(time.time()-t_),flush=True) if a%4000==0 else None
X=np.concatenate(X)[:,::-1]; tt=tt[::-1]
z=np.load(D+'scan.npz'); jd,u1,u2=z['jd'],z['u1'].astype(float),z['u2'].astype(float); keep=np.r_[True,np.diff(jd)>0]; ax=np.cross(u1,u2); ax/=np.linalg.norm(ax,axis=1)[:,None]; g=np.array([Q.planets(t) [[0,3]] for t in np.arange(T0-8,T1+8,1.)]); gt=np.arange(T0-8,T1+8,1.)
from scipy.interpolate import CubicSpline as CS; cs=CS(gt,g); W=cs(jd); S,G=W[:,0],W[:,0]+(W[:,1]-W[:,0])*1.01
import duckdb; gp=duckdb.connect(config=dict(threads=2,memory_limit='1GB')).execute("select epoch t,x_gaia x,y_gaia y,z_gaia z from read_parquet('data/solarsystem/obs/SsoObservation_0[0-3]_*.parquet') where epoch>2510 using sample 3 percent (bernoulli,1)").df().sort_values('t').drop_duplicates('t'); gp=gp.groupby((gp.t*4).astype(int)).first(); print('Gaia places',len(gp)); kk=gp.x.abs()>1e3; fk=149597870.7 if kk.any() else 1.; o_=CS(gp.t.values,gp[['x','y','z']].values/fk)(np.clip(jd,gp.t.min(),gp.t.max())); print('Gaia minus 1.01 Earth, au',np.abs(o_-G).max(0),np.median(np.linalg.norm(o_-G,axis=1))); G=np.where((np.linalg.norm(o_-G,axis=1)<.02)[:,None],o_,G)
@nb.njit(cache=True,parallel=False)
def hits(x,tt,jd,u1,u2,ax,G,C=173.14):
    out=[]; n=len(jd); m=len(tt); dt=tt[1]-tt[0]; cl=np.cos(np.radians(.62)); sa=np.sin(np.radians(.345)); last1=-9.; last2=-9.
    for i in range(n):
        s=(jd[i]-.012-tt[0])/dt; k=int(s); 
        if k<0 or k>=m-1: continue
        w=s-k; p=np.empty(3)
        for c in range(3):                                    # cubic Hermite
            a,b,va,vb=x[k,c],x[k+1,c],x[k,c+3]*dt,x[k+1,c+3]*dt; p[c]=a+w*(va+w*(3*(b-a)-2*va-vb+w*(2*(a-b)+va+vb)))-G[i,c]
        r=np.sqrt(p[0]**2+p[1]**2+p[2]**2); q0,q1,q2=p[0]/r,p[1]/r,p[2]/r; z=ax[i,0]*q0+ax[i,1]*q1+ax[i,2]*q2
        if abs(z)>sa: continue
        if u1[i,0]*q0+u1[i,1]*q1+u1[i,2]*q2>cl and jd[i]-last1>.01: out.append((i,1)); last1=jd[i]
        if u2[i,0]*q0+u2[i,1]*q1+u2[i,2]*q2>cl and jd[i]-last2>.01: out.append((i,2)); last2=jd[i]
    return out
R=[]; t_=time.time()
for j in range(len(m)):
    o=hits(X[j],tt,jd,u1,u2,ax,G)
    if not o: continue
    i=np.array([a for a,_ in o]); k=np.clip(((jd[i]-tt[0])/4).astype(int),0,len(tt)-2); w=((jd[i]-tt[0])/4-k)[:,None]; p=X[j][k,:3]*(1-w)+X[j][k+1,:3]*w; V,el=mag(p-S[i],G[i]-S[i],m.H[j]); d=p-G[i]; d/=np.linalg.norm(d,axis=1)[:,None]; R.append(pd.DataFrame(dict(j=j,t=jd[i],fov=[f for _,f in o],V=V,el=el,ra=np.degrees(np.arctan2(d[:,1],d[:,0]))%360,dec=np.degrees(np.arcsin(d[:,2])))))
    if j%2000==0: print(j,round(time.time()-t_),flush=True)
R=pd.concat(R); R['name']=m.name.values[R.j]; R['H']=m.H.values[R.j]; R['num']=m.num.values[R.j] if 'num' in m else 0; R.to_parquet(D+f'eff_{mode}.parquet'); print(len(R),'transits',R.j.nunique(),'objects; V<20.7:',(R.V<20.7).sum())
