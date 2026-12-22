import sys; sys.path.insert(0,'programs/solarsystem/src')
import jlib as J, numpy as np
J.JD='data/solarsystem/jt/'; B=J.Bin(0); tks=np.arange(-4500,5900,30.); np.set_printoptions(precision=2,suppress=True,linewidth=200); yr=lambda t:2010+t/365.25
for num in [int(a) for a in sys.argv[1:]]:
    i=np.flatnonzero(B.rec[:,1]==num)[0]; d=B.get(i); p=J.fit(d); k=J.scan(p,tks); a=k[np.argmax(k[:,1])]; c,e,r,_=p.solve(); 
    x,v=J.helio(d); D=J.kick.kickmat(x,v,a[0]-p.tg); ex=np.where(p.t>a[0],1.,0)[:,None]*(p.Ps@D)[:,1:2]; ck,ek,rk,_=p.solve(ex); w0=p.raw(c);w1=p.raw(ck,ex); s=np.sqrt(p.sig**2+p.b**2); nG=p.nG;ng=p.ngp
    print(f'== {num} H {d["H"]:.1f} a {d["rec"][4]:.3f} f {p.f:.2f} kick t={yr(a[0]):.2f} dchi2 {a[1]:.1f} T={a[2]:.1f}+-{a[3]:.1f} um/s; Gaia chi2 {((w0[:nG]/p.sig[:nG])**2).sum():.1f} -> {((w1[:nG]/p.sig[:nG])**2).sum():.1f} (n {nG}); masses:',[(int(q[0]),round(q[2]*1e6,1),round(q[3],4),round(yr(q[4]),1)) for q in d['mc']], 'mass shifts',ck[7:-1]/p.ms)
    for sub in ('ground early','Gaia'):
        pass
    # by station: chi2 change (without season correlation) and mean residuals before/after the kick
    st=d['h'][p.m][:,1].astype(int)
    for u in np.unique(st):
        g=np.flatnonzero(st==u)
        if len(g)<12: continue
        I=np.r_[nG+g,nG+ng+g]; print('  ',J.uncode(u),len(g),'dchi2 %.1f'%(((w0[I]/s[I])**2).sum()-((w1[I]/s[I])**2).sum()),end=';')
    print()
    # leave out subsets
    for lab,kw in (('no ground',dict(ground=False)),):
        q=J.Prob(d,trkeep=p.tk,**kw); q.scale_gaia(p.f); kk=J.scan(q,np.array([a[0]]))[0]; print('   ',lab,'T=%.0f+-%.0f'%(kk[2],kk[3]))
