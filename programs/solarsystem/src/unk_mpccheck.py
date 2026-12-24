"""Is an orbit (grow2_ID.json) one of the 1.6 million orbits of the MPC file? Two-body places of all objects at the epoch, seen from the Earth, compared with the place and motion of the orbit. Control: the same for known asteroids (-control N). unk_mpccheck.py ID.."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,unk_link as L,unk_oimg as O; D=O.D; EPS=np.radians(23.43927944); K=.01720209895
def state(m,t):
    M=np.radians(m.M.values)+K/m.a.values**1.5*(t-m.ep.values); e=m.e.values; E=M+e*np.sin(M)
    for _ in range(30): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    x,y=m.a.values*(np.cos(E)-e),m.a.values*np.sqrt(1-e*e)*np.sin(E); w,n,i=(np.radians(m[c].values) for c in ('w','node','i')); X=x*(np.cos(w)*np.cos(n)-np.sin(w)*np.sin(n)*np.cos(i))+y*(-np.sin(w)*np.cos(n)-np.cos(w)*np.sin(n)*np.cos(i)); Y=x*(np.cos(w)*np.sin(n)+np.sin(w)*np.cos(n)*np.cos(i))+y*(-np.sin(w)*np.sin(n)+np.cos(w)*np.cos(n)*np.cos(i)); Z_=x*np.sin(w)*np.sin(i)+y*np.cos(w)*np.sin(i); return np.c_[X,Y*np.cos(EPS)-Z_*np.sin(EPS),Y*np.sin(EPS)+Z_*np.cos(EPS)]
def places(m,t):
    P=L.Q.planets(t); o=P[3]-P[0]; d=state(m,t)-o; r=np.linalg.norm(d,axis=1); return d/r[:,None],r
if __name__=='__main__':
    m=pd.read_parquet(D+'mpcorb.parquet'); m=m[(m.a>0)&(m.e<1)].reset_index(drop=True); print(len(m),'orbits, epoch',m.ep.median())
    for a in sys.argv[1:]:
        s=O.orb(int(a)); el=L.elems(s); print('\n',a,el.round(4).to_dict('records')[0],'H %.2f'%s['H']); t=s['t0']; u0,r0=places(m,t); u1,_=places(m,t+1); ra,de,sg,G=O.eph(s,[t,t+1]); q=L.uv(ra,de); sep=np.degrees(np.linalg.norm(u0-q[0],axis=1)); mv=np.degrees(np.linalg.norm((u1-u0)-(q[1]-q[0]),axis=1))*3600/24; x=m.assign(sep=sep,mv=mv,r=r0)[(sep<3)&(mv<8)].sort_values('sep'); x['score']=x.sep/1.+x.mv/2; print(x.sort_values('score')[['name','H','a','e','i','nopp','arc','sep','mv','r']].head(6).round(3).to_string(index=False)); print('within 3 deg (all)',(sep<3).sum())
