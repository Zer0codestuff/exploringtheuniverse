"""Matcher: every orbit of the MPC (MPCORB, December 2026) is integrated through 2014 to 2020 (Kepler drift plus kicks of the planets, 4 d step) and compared with target directions seen from Gaia.
unk_match.py run NAME (targets in unk/targets_NAME.parquet: tid,t,x,y,z,gx,gy,gz) -> unk/cand_NAME.parquet"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,numba as nb,gzip,os,time; import ephem as E
D='data/solarsystem/unk/'; GMS=E.GMP['sun']*86400**2/E.AU**3; H=4.; T0,T1=1600.,6400.
def dig(c): return int(c) if c.isdigit() else ord(c)-55
def mpcorb():
    f=D+'mpcorb.parquet'
    if os.path.exists(f): return pd.read_parquet(f)
    R=[]; hd=True; ep={}
    for l in gzip.open(D+'MPCORB.DAT.gz','rt'):
        if hd: hd=not l.startswith('-----'); continue
        if len(l)<160: continue
        e=l[20:25]
        if e not in ep: ep[e]=(pd.Timestamp(100*dig(e[0])+int(e[1:3]),dig(e[3]),dig(e[4]))-pd.Timestamp(2010,1,1)).days
        try: R.append((l[:7].strip(),float(l[8:13] or 99) if l[8:13].strip() else 99.,ep[e],float(l[26:35]),float(l[37:46]),float(l[48:57]),float(l[59:68]),float(l[70:79]),float(l[92:103]),l[105].strip(),int(l[117:122] or 0) if l[117:122].strip() else 0,l[123:126].strip(),l[127:136].strip(),l[166:194].strip()))
        except ValueError: continue
    d=pd.DataFrame(R,columns='des H ep M w node i e a U nobs nopp arc name'.split()); d.to_parquet(f); return d
def states(d):
    r=np.radians; M=r(d.M.values); e=d.e.values; a=d.a.values; X=M+e*np.sin(M)
    for _ in range(30): X=X-(X-e*np.sin(X)-M)/(1-e*np.cos(X))
    w,n,i=r(d.w.values),r(d.node.values),r(d.i.values); cw,sw,cn,sn,ci,si=np.cos(w),np.sin(w),np.cos(n),np.sin(n),np.cos(i),np.sin(i); P=np.array([cn*cw-sn*sw*ci,sn*cw+cn*sw*ci,sw*si]); Q=np.array([-cn*sw-sn*cw*ci,-sn*sw+cn*cw*ci,cw*si]); s=np.sqrt(1-e*e); mm=np.sqrt(GMS/a**3); rr=1-e*np.cos(X); x=a*(np.cos(X)-e)*P+a*s*np.sin(X)*Q; v=(-a*mm*np.sin(X)/rr)*P+(a*mm*s*np.cos(X)/rr)*Q; o=np.radians(84381.448/3600); c,s=np.cos(o),np.sin(o); f=lambda q:np.array([q[0],c*q[1]-s*q[2],s*q[1]+c*q[2]]); return np.r_[f(x),f(v)].T
@nb.njit(cache=True)
def drift(y,dt,gm):
    r0=np.sqrt(y[0]**2+y[1]**2+y[2]**2); v2=y[3]**2+y[4]**2+y[5]**2; al=2/r0-v2/gm
    if al<=1e-6: 
        for k in range(3): y[k]+=y[3+k]*dt
        return
    a=1/al; n=np.sqrt(gm*al)*al; ec=1-r0*al; es=(y[0]*y[3]+y[1]*y[4]+y[2]*y[5])/np.sqrt(gm*a); m=n*dt; x=m+es*0
    for _ in range(25):
        s,c=np.sin(x),np.cos(x); f=x-ec*s+es*(1-c)-m; fp=1-ec*c+es*s; dx=-f/fp; x+=dx
        if abs(dx)<1e-13: break
    s,c=np.sin(x),np.cos(x); fp=1-ec*c+es*s; f=1-a/r0*(1-c); g=dt-(x-s)/n; r=a*fp; fd=-np.sqrt(gm*a)/(r*r0)*s; gd=1-a/r*(1-c)
    for k in range(3): p,v=y[k],y[3+k]; y[k]=f*p+g*v; y[3+k]=fd*p+gd*v
@nb.njit(cache=True)
def kick(y,pl,ind,gmp,dt):
    ax=-ind[0];ay=-ind[1];az=-ind[2]
    for p in range(gmp.shape[0]): a=pl[p,0]-y[0];b=pl[p,1]-y[1];c=pl[p,2]-y[2]; q=a*a+b*b+c*c; k=gmp[p]/(q*np.sqrt(q)); ax+=k*a;ay+=k*b;az+=k*c
    y[3]+=ax*dt;y[4]+=ay*dt;y[5]+=az*dt
@nb.njit(cache=True)
def compare(j,y,t,k,first,T,U,G,sun,cosl,lim,CD,FL,nc):
    for q in range(first[k],first[k+1]):
        dt=T[q]-t; r=np.sqrt(y[0]**2+y[1]**2+y[2]**2); m=-GMS/r**3; rv=(y[0]*y[3]+y[1]*y[4]+y[2]*y[5])/r**2; tau=0.
        d0=d1=d2=dd=0.
        for it in range(2):
            h=dt-tau; h2=h*h/2; h3=h*h*h/6; d0=y[0]+y[3]*h+m*(y[0]*h2+(y[3]-3*rv*y[0])*h3)+sun[q,0]-G[q,0]; d1=y[1]+y[4]*h+m*(y[1]*h2+(y[4]-3*rv*y[1])*h3)+sun[q,1]-G[q,1]; d2=y[2]+y[5]*h+m*(y[2]*h2+(y[5]-3*rv*y[2])*h3)+sun[q,2]-G[q,2]; dd=np.sqrt(d0*d0+d1*d1+d2*d2); tau=dd/173.1446327
        c=(d0*U[q,0]+d1*U[q,1]+d2*U[q,2])/dd
        if c>cosl and nc<lim: CD[nc,0]=j;CD[nc,1]=q; FL[nc,0]=d0/dd;FL[nc,1]=d1/dd;FL[nc,2]=d2/dd;FL[nc,3]=dd;FL[nc,4]=r; nc+=1
    return nc
@nb.njit(cache=True)
def sweep(Y,ep,pl,ind,gmp,t0,h,first,T,U,G,sun,cosl,lim,ka,kb):
    CD=np.zeros((lim,2),np.int64); FL=np.zeros((lim,5)); nc=0
    for j in range(len(Y)):
        k0=int(np.round((ep[j]-t0)/h)); base=Y[j].copy(); de=t0+k0*h-ep[j]
        if de!=0: drift(base,de,GMS)
        for sg in (-1,1):
            y=base.copy(); k=k0
            if sg==-1 and ka<=k<=kb: nc=compare(j,y,t0+k*h,k,first,T,U,G,sun,cosl,lim,CD,FL,nc)
            while (sg==-1 and k>ka) or (sg==1 and k<kb):
                kick(y,pl[k],ind[k],gmp,sg*h/2); drift(y,sg*h,GMS); k+=sg; kick(y,pl[k],ind[k],gmp,sg*h/2)
                if ka<=k<=kb and first[k+1]>first[k]: nc=compare(j,y,t0+k*h,k,first,T,U,G,sun,cosl,lim,CD,FL,nc)
    return CD[:nc],FL[:nc]
def planets():
    f=D+'pl.npz'; g=np.arange(-6000,6800+H,H)
    if not os.path.exists(f):
        e=E.Eph(ast=False); s,p=e.planets(g+0.); p=(p-s[None])/E.K; gm=np.array([E.GMP[q] for q in E.PL])*86400**2/E.AU**3; emb=(p[2]*gm[2]+p[3]*gm[3])/(gm[2]+gm[3]); P=np.array([p[0],p[1],emb,p[4],p[5],p[6],p[7],p[8]]).transpose(2,0,1); G=np.array([gm[0],gm[1],gm[2]+gm[3],*gm[4:9]]); np.savez(f,P=P,G=G,I=(G[None,:,None]*P/(np.linalg.norm(P,axis=2)[:,:,None]**3)).sum(1))
    z=np.load(f); return g[0],z['P'],z['G'],z['I']
def match(tg,rad=.3,d=None,lim=60000000):
    """tg: tid,t (TCB days since 2010.0),x,y,z,gx,gy,gz -> candidates within rad degrees"""
    d=mpcorb() if d is None else d; t0,P,G,I=planets(); tb=E.tcb2tdb(tg.t.values); k=np.round((tb-t0)/H).astype(int); o=np.argsort(k,kind='stable'); tg=tg.iloc[o].reset_index(drop=True); tb=tb[o]; k=k[o]; first=np.searchsorted(k,np.arange(len(P)+2)); sun=E.Eph(ast=False).planets(tg.t.values)[0].T/E.K; lim=min(lim,int(2e4*len(tg)))
    C,F=sweep(states(d),d.ep.values.astype(float)-0.,P,I,G,t0,H,first,tb,tg[['x','y','z']].values,tg[['gx','gy','gz']].values,sun,np.cos(np.radians(rad)),lim,k.min(),k.max())
    if len(C)>=lim: print('LIMIT REACHED')
    c=pd.DataFrame(dict(j=C[:,0],q=C[:,1],px=F[:,0],py=F[:,1],pz=F[:,2],delta=F[:,3],r=F[:,4])); c['tid']=tg.tid.values[c.q]; u=tg[['x','y','z']].values[c.q]; p=c[['px','py','pz']].values; ra=np.arctan2(u[:,1],u[:,0]); s,cc=np.sin(ra),np.cos(ra); z=u[:,2]; cd=np.sqrt(1-z*z); dd=u-p; c['dra']=(-dd[:,0]*s+dd[:,1]*cc)*206264.8; c['dde']=(-dd[:,0]*z*cc-dd[:,1]*z*s+dd[:,2]*cd)*206264.8; c['V']=d.H.values[c.j]+5*np.log10(c.r*c.delta); g=tg[['gx','gy','gz']].values[c.q]-sun[c.q]; R=np.linalg.norm(g,axis=1); ca=np.clip((c.r**2+c.delta**2-R**2)/(2*c.r*c.delta),-1,1); al=np.arccos(ca); ph=.85*np.exp(-3.33*np.tan(al/2)**.63)+.15*np.exp(-1.87*np.tan(al/2)**1.22); c['V']-=2.5*np.log10(np.maximum(ph,1e-9)); return c.drop(columns=['q','px','py','pz'])
if __name__=='__main__':
    n=sys.argv[2]; a=time.time(); d=mpcorb(); print(len(d),'orbits; epochs',d.ep.value_counts().head(3).to_dict(),round(time.time()-a),flush=True); c=match(pd.read_parquet(D+f'targets_{n}.parquet'),float(sys.argv[3]) if len(sys.argv)>3 else .3,d); c.to_parquet(D+f'cand_{n}.parquet'); print('candidates',len(c),'seconds',round(time.time()-a))
