"""Is the near-Earth body one of the designated objects? Every MPCORB object with q < 1.4 au is integrated (Sun, planets, Moon) back to 3 April and 3 May 2019 and compared on the sky; all objects of the catalogue are compared by elements. unk_neoid.py ORBIT.json"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,unk_link as L,unk_neopred as P,unk_near as K; D='data/solarsystem/unk/'; Q=L.Q; JD=2455197.5; s=P.load(sys.argv[1]); tb=s['t0']; ob=np.radians(84381.448/3600); GM=2.9591220828411956e-4
m=pd.read_parquet(D+'mpcorb.parquet'); m['q']=m.a*(1-m.e); print(len(m),'objects in MPCORB; q < 1.4:',(m.q<1.4).sum())
def kep(x):
    M=np.radians(x.M.values); e=x.e.values; X=M+e*np.sin(M)
    for _ in range(60): X-=np.clip((X-e*np.sin(X)-M)/(1-e*np.cos(X)),-.5,.5)
    a=x.a.values; n=np.sqrt(GM/a**3); r=a*(1-e*np.cos(X)); p=np.array([a*(np.cos(X)-e),a*np.sqrt(1-e*e)*np.sin(X)]); v=np.array([-np.sin(X),np.sqrt(1-e*e)*np.cos(X)])*(n*a*a/r); w,N,i=[np.radians(x[c].values) for c in ('w','node','i')]; cw,sw,cN,sN,ci,si=np.cos(w),np.sin(w),np.cos(N),np.sin(N),np.cos(i),np.sin(i); R=np.array([[cN*cw-sN*sw*ci,-cN*sw-sN*cw*ci],[sN*cw+cN*sw*ci,-sN*sw+cN*cw*ci],[sw*si,cw*si]]); o=lambda z:np.c_[z[:,0],np.cos(ob)*z[:,1]-np.sin(ob)*z[:,2],np.sin(ob)*z[:,1]+np.cos(ob)*z[:,2]]; return np.c_[o(np.einsum('ijk,jk->ki',R,p)),o(np.einsum('ijk,jk->ki',R,v))]
ep=(m.ep-JD if m.ep.iloc[0]>2e6 else m.ep).round(2); te=float(ep.mode()[0]); y=Q.prop(tb,s['y'][None],np.zeros((1,3)),np.array([te]))[0,0]; k=K.full(dict(y=y,t0=te)); print('our orbit at the catalogue epoch',{a:round(float(b),4) for a,b in k.items()})
w_=lambda x:np.radians((x+180)%360-180)
def dsh(d): i1,i2=np.radians(k['i']),np.radians(d.i); dN=w_(d.node-k['node']); I=np.arccos(np.clip(np.cos(i1)*np.cos(i2)+np.sin(i1)*np.sin(i2)*np.cos(dN),-1,1)); q1=k['a']*(1-k['e']); lp=w_(d.node+d.w-k['node']-k['w']); return np.sqrt((d.e-k['e'])**2+(d.q-q1)**2+(2*np.sin(I/2))**2+((d.e+k['e'])/2*2*np.sin(lp/2))**2)
m['D']=dsh(m); print('closest orbits of the whole catalogue (Southworth-Hawkins D, all angles of the orbit, not the place in it)'); print(m.nsmallest(8,'D')[['name','H','a','e','i','node','w','M','arc','D']].round(3).to_string())
d=m[m.q<1.4].copy(); T=np.array([tb,3380.+29.4]); c,J,r=L.predict(s,T,np.array([Q.planets(t)[3] for t in T])); v2=(L.predict(s,T+.5,np.array([Q.planets(t+.5)[3] for t in T]))[0]-c)*2*np.degrees(1); res=[]
for e_ in ep[d.index].unique():
    x=d[ep[d.index]==e_]; S=Q.planets(e_)[0]; V=Q.planets(e_+.5)[0]-Q.planets(e_-.5)[0]; Y=kep(x)+np.r_[S,V]
    for b in range(0,len(x),300):
        try: X=Q.prop(e_,Y[b:b+300],np.zeros((len(Y[b:b+300]),3)),np.r_[T,T+.5])
        except Exception as err: print('failed',e_,b,err); continue
        out=dict(name=x.name.values[b:b+300] if not callable(x.name) else x['name'].values[b:b+300],H=x.H.values[b:b+300],D=x.D.values[b:b+300],arc=x.arc.values[b:b+300])
        for j in (0,1): E=Q.planets(T[j])[3]; E2=Q.planets(T[j]+.5)[3]; z=X[j,:,:3]-E; rr=np.linalg.norm(z,axis=1); u=z/rr[:,None]; z2=X[j+2,:,:3]-E2; u2=z2/np.linalg.norm(z2,axis=1)[:,None]; out[f'sep{j}']=np.degrees(np.arccos(np.clip(u@c[j],-1,1))); out[f'dist{j}']=rr; out[f'dmot{j}']=np.linalg.norm((u2-u)*2*np.degrees(1)-v2[j],axis=1)
        res.append(pd.DataFrame(out))
        if (b//300)%40==0: print(e_,b,flush=True)
R=pd.concat(res); R.to_parquet(D+'neo/identity.parquet'); print(len(R),'integrated; motion of ours deg/day',np.linalg.norm(v2,axis=1).round(2)); print('nearest on the sky on 3 April 2019'); print(R.nsmallest(10,'sep0').round(3).to_string()); print('nearest on 3 May 2019'); print(R.nsmallest(6,'sep1').round(3).to_string()); R['s']=np.hypot(R.sep0,R.sep1); print('nearest on both dates'); print(R.nsmallest(6,'s').round(3).to_string())
