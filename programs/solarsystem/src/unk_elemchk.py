"""Known orbit with the same elements? Osculating elements of a grown orbit against the whole MPC file (a, e, i, node, argument of perihelion): smallest Southworth-Hawkins distance, and the same number for 300 random catalogue orbits against all others (what chance gives). unk_elemchk.py ORBIT.json.."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,unk_link as L; D='data/solarsystem/unk/'; EPS=np.radians(23.43927944); GMS=L.U.M.GMS
def ang(x,v):
    R=np.array([[1,0,0],[0,np.cos(EPS),np.sin(EPS)],[0,-np.sin(EPS),np.cos(EPS)]]); x,v=R@x,R@v; h=np.cross(x,v); r=np.linalg.norm(x); ev=np.cross(v,h)/GMS-x/r; e=np.linalg.norm(ev); a=1/(2/r-v@v/GMS); i=np.arccos(h[2]/np.linalg.norm(h)); n=np.arctan2(h[0],-h[1]); N=np.array([np.cos(n),np.sin(n),0]); w=np.arctan2(np.cross(N,ev)@h/np.linalg.norm(h),N@ev); return a,e,np.degrees(i),np.degrees(n)%360,np.degrees(w)%360
def dsh(m,a,e,i,n,w):
    q=a*(1-e); mq=m.a.values*(1-m.e.values); I1,I2=np.radians(i),np.radians(m.i.values); dn=np.radians((m.node.values-n+180)%360-180); W1,W2=np.radians(w),np.radians(m.w.values); I_=(2*np.sin((I2-I1)/2))**2+np.sin(I1)*np.sin(I2)*(2*np.sin(dn/2))**2; c=np.cos(I_**.5/2) if 0 else np.cos(np.arcsin(np.minimum(np.sqrt(I_)/2,1))); P=(W2-W1)+2*np.arcsin(np.clip(np.cos((I2+I1)/2)*np.sin(dn/2)/c,-1,1)); return np.sqrt((m.e.values-e)**2+(mq-q)**2+I_+((m.e.values+e)/2*2*np.sin(P/2))**2)
if __name__=='__main__':
    m=pd.read_parquet(D+'mpcorb.parquet'); m=m[(m.a>0)&(m.e<1)].reset_index(drop=True); rng=np.random.default_rng(1); r=m[(m.a.between(2.3,3.2))&(m.i>14)].sample(200,random_state=1); z=[np.partition(dsh(m,*r.loc[k,['a','e','i','node','w']]),1)[1] for k in r.index]; print('random orbits with i > 14: nearest other orbit, quantiles 1, 10, 50%%: %s'%np.quantile(z,[.01,.1,.5]).round(4))
    for f in sys.argv[1:]:
        q=json.load(open(f)); y,t=np.array(q['y']),q['t0']
        T=6003.; X=L.Q.prop(t,y[None],np.zeros((1,3)),np.array([T]))[0,0]                # integrate to the epoch of the MPC file
        P=L.Q.planets(T)[0]; v=(L.Q.planets(T+.5)[0]-L.Q.planets(T-.5)[0]); el=ang(X[:3]-P,X[3:6]-v); d=dsh(m,*el); j=np.argsort(d)[:3]; print(f.split('/')[-1],'a %.4f e %.4f i %.3f node %.3f w %.3f Q %.2f H %.2f'%(*el,el[0]*(1+el[1]),q.get('H',np.nan))); print(m.loc[j,['name','H','a','e','i','node','w','nopp','arc','nobs']].assign(D=d[j].round(4)).to_string(index=False))
