"""Direct light test of the orbit error: total TESS S/N at the place given by orbits moved along the main error direction (which decides the place in May). unk_neoscan.py ORBIT.json"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import json,numpy as np,unk_tess2 as T2,unk_neopred as P,unk_link as L,unk_neoztf as N; D=T2.D; s=P.load(sys.argv[1]); t0=s['t0']; w,E=np.linalg.eigh(s['C']); tz=np.array([3408.445]); c0,J,_=L.predict(s,tz,np.array([L.Q.planets(x)[3] for x in tz])); K=np.linalg.cholesky(s['C']); A=np.swapaxes(J,1,2)[0]@K; U,S_,V=np.linalg.svd(A); d=K@V[0]; W=((-3.2,1.8),(3.8,5.2),(8.8,12.4)); p0=N.place(s,tz)
for k in (0,-60,-40,-25,-15,-10,-6,-4,-2,-1,1,2,4,6,10,15,25,40,60):
    y=s['y']+d*k*L.ST; r=[]
    for a,b in W:
        n=e=0.
        for q in T2.stamps(y,t0,a,b,h=9): p=T2.psf(q,0.,0.)[0]; n+=(p*q['im']/q['v']).sum(); e+=(p*p/q['v']).sum()
        r.append((n,e))
    r=np.array(r); p=N.place(dict(s,y=y),tz); print('%+d sigma: TESS S/N'%k,(r[:,0]/np.sqrt(r[:,1])).round(1),'all %.1f'%(r[:,0].sum()/np.sqrt(r[:,1].sum())),'place in May moved arcsec %.0f %.0f'%((p[0][0]-p0[0][0])*3600*np.cos(np.radians(p0[1][0])),(p[1][0]-p0[1][0])*3600),flush=True)
