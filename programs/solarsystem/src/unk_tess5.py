"""All TESS windows with one orbit, one rule: window of STEP days, S/N at the predicted place (no search) and at 80 places around it (null). unk_tess5.py ORBIT.json a b step OUT.csv"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import json,numpy as np,pandas as pd,unk_tess2 as T2; D=T2.D
q=json.load(open(sys.argv[1])); y,t0=np.array(q['y']),q['t0']; a,b,st=map(float,sys.argv[2:5]); S=T2.stamps(y,t0,a,b,h=14); tb=float(np.load(D+'fine.npz')['tb']); t=np.array([s['t'] for s in S])-tb; R=[]; h=14; yy,xx=np.mgrid[-h:h+1,-h:h+1]
def allp(I,off):
    dx,dy=np.array(off).T; n=np.zeros(len(dx)); d=np.zeros(len(dx))
    for k in I: q=S[k]; p=T2.psf(q,dx,dy); n+=np.einsum('kyx,yx->k',p,q['im']/q['v']); d+=np.einsum('kyx,yx->k',p**2,1/q['v'])
    return np.c_[n,d]
off=[(r*np.cos(x),r*np.sin(x)) for r in (6,7.5,9,10.5) for x in np.arange(20)*np.pi/10]
for c in sorted({s['ccd'] for s in S}):
    for lo in np.arange(a,b,st):
        I=[k for k in range(len(S)) if lo<=t[k]<lo+st and S[k]['ccd']==c]
        if len(I)<8: continue
        Z=allp(I,[(0.,0.)]+off); n,d=Z[0]; Z=Z[1:]; z=Z[:,0]/np.sqrt(Z[:,1]); w=d*(4*np.pi*1.21); R.append(dict(day=t[I].mean(),ccd=c,n=len(I),num=n,den=d,sn=n/np.sqrt(d),null_sd=z.std(),null_max=z.max(),T=20.44-2.5*np.log10(max(n/d,1e-3)),eT=1.0857/max(n/np.sqrt(d),.1),depth=20.44-2.5*np.log10(5/np.sqrt(d)),znum=Z[:,0].tolist(),zden=Z[:,1].tolist()))
R=pd.DataFrame(R).sort_values('day'); print(R.drop(columns=['num','den','znum','zden']).round(2).to_string(index=False)); g=R[R.null_sd<2]; N=np.array(g.znum.tolist()); E=np.array(g.zden.tolist()); z=N.sum(0)/np.sqrt(E.sum(0)); print('windows with a quiet surrounding',len(g),': sum S/N %.1f'%(g.num.sum()/np.sqrt(g.den.sum())),'; 80 places around: sd %.2f, max %.1f'%(z.std(),z.max()),'; windows above 3:',(g.sn>3).sum(),'null windows above 3: %.3f'%np.mean((N/np.sqrt(E))>3)); R.to_csv(sys.argv[5],index=False)
