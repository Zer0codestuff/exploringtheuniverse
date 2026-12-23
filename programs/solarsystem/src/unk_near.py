"""Is a newly determined orbit already in the catalogue under another place? Nearest orbits of the MPC in (a,e,i,node,peri), and the residual if its orbit were the same body. unk_near.py link_0.json"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,unk_link as L,unk_match as M; D=L.D
def full(s):
    P=L.Q.planets(s['t0'])[0]; v=(L.Q.planets(s['t0']+.5)[0]-L.Q.planets(s['t0']-.5)[0]); y=np.array(s['y'])-np.r_[P,v]; o=np.radians(84381.448/3600); c,q=np.cos(o),np.sin(o); f=lambda p:np.array([p[0],c*p[1]+q*p[2],-q*p[1]+c*p[2]]); x,w=f(y[:3]),f(y[3:]); h=np.cross(x,w); r=np.linalg.norm(x); e=np.cross(w,h)/M.GMS-x/r; a=1/(2/r-w@w/M.GMS); n=np.cross([0,0,1.],h); E_=np.linalg.norm(e); i=np.degrees(np.arccos(h[2]/np.linalg.norm(h))); N=np.degrees(np.arctan2(n[1],n[0]))%360; p=np.degrees(np.arctan2(np.dot(np.cross(n,e),h)/np.linalg.norm(h),n@e))%360; X=np.arctan2(x@w/np.sqrt(M.GMS*a),1-r/a); m=np.degrees(X-E_*np.sin(X))%360; return dict(a=a,e=E_,i=i,node=N,w=p,M=m,epoch_jd=s['t0']+2455197.5)
if __name__=='__main__':
    d=pd.read_parquet(D+'mpcorb.parquet'); w=lambda x:(x+180)%360-180
    for s in json.load(open(D+sys.argv[1])):
        if not s['acc']: continue
        k=full(s); Y=L.Q.prop(s['t0'],np.array([s['y']]),np.zeros((1,3)),np.array([6003.]))[0,0]; k=full(dict(y=Y,t0=6003.)) if s['arc']>300 else k; print(s['id'],{a:round(b,4) for a,b in k.items()},'arc %.1f'%s['arc'],[q if isinstance(q,str) else q[0]+':'+q[1] for q in s['acc']]); z=np.sqrt(((d.a-k['a'])/k['a']/.004)**2+((d.e-k['e'])/.006)**2+((d.i-k['i'])/.25)**2+(w(d.node-k['node'])*np.sin(np.radians(k['i']))/.4)**2+(w(d.node+d.w-k['node']-k['w'])*k['e']/.4)**2); j=np.argsort(z.values)[:3]; print('   nearest',[(d.des[a],d.name[a],round(z[a],1),round(d.a[a],3),round(d.e[a],3),round(d.i[a],2),d.arc[a]) for a in j])
