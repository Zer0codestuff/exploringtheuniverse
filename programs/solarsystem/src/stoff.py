"""Station residual statistics after the joint fits: offsets per station and 3-year interval -> data/solarsystem/cat/stoff.npz (added to ST offsets)."""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import jlib as J, numpy as np
B=J.Bin(int(sys.argv[1])); rng=np.random.default_rng(1); sel=np.flatnonzero((np.diff(B.a)>=20)&(np.diff(B.ga)>=40)&(B.rec[:,6]>13)); sel=rng.choice(sel,3500,replace=False); out=[]
for i in sel:
    try: p=J.fit(B.get(i))
    except Exception: continue
    if p.f>5: continue
    c,e,r,_=p.solve(); w=p.raw(c); h=p.d['h'][p.m]; n=p.ngp; dec=np.degrees(np.interp(h[:,0],p.d['geo'][:,0],p.d['geo'][:,6])); out.append(np.c_[h[:,1],h[:,0],w[p.nG:p.nG+n],w[p.nG+n:],h[:,2:4],np.full(n,p.d['num']),np.full(n,p.d['H'])])
R=np.concatenate(out); np.save('data/solarsystem/cat/stres.npy',R); mad=lambda x:1.4826*np.median(np.abs(x-np.median(x)))
for u in np.unique(R[:,0]):
    g=R[R[:,0]==u]
    if len(g)<400: continue
    s=J.STN[int(u)]; q=np.floor((g[:,1]+5480)/1096)
    print(J.uncode(int(u)),len(g),'tot %.3f %.3f'%(mad(g[:,2]),mad(g[:,3])),'model %.3f %.3f'%tuple(np.hypot(s[0]/np.sqrt(np.median(g[:,5])),s[1:3])),' '.join('%d:%+.0f/%+.0f'%(1995+3*k,1e3*np.median(g[q==k,2]),1e3*np.median(g[q==k,3])) for k in np.unique(q) if (q==k).sum()>60))
