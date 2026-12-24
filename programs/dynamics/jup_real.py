"""Goal J: fits on the table of transits near the real planets. Blinded unless --open. Values in per cent of general relativity. Usage: jup_real.py [--open]"""
import sys,json,numpy as np,pandas as pd
sys.path[:0]=['programs/dynamics'];from jup_fit import solve
D='data/dynamics/jup/';FL=.04;KN=20.
def load():
    d=pd.read_parquet(D+'near_blind.parquet');d['chi2']=d.chi2.astype(float);d=d[(d.chi2<3)].copy();d['sig']=np.sqrt((d.sg.astype(float)**2+FL**2)*np.clip(d.chi2,1,3)+d.h);d['yr']=2000+(d.jd-2451545)/365.25;return d
def fit(d,cols,kn=KN,bmin=0,full=False,y='y',xmax=1e9):
    """cols: list of arrays; returns estimate, formal covariance, per-passage pieces"""
    B=np.stack(cols,1);k=(d.b.values>bmin);P=[];pas=d.pas.values;t=d.jd.values;e=np.flatnonzero(np.diff(pas))+1
    for a in np.split(np.arange(len(d)),e):
        a=a[k[a]]
        if len(a)<40 or not np.abs(B[a]).sum():continue
        M,V,n,c,x2=solve((t[a]-t[a[0]])*86400,B[a],d[y].values[a],d.sig.values[a],d.ac.values[a],kn);P.append((pas[a[0]],M,V,n,c,x2))
    M=sum(p[1] for p in P);V=sum(p[2] for p in P);C=np.linalg.pinv(M);x=C@V;S=sum(np.outer(p[2]-p[1]@x,p[2]-p[1]@x) for p in P) # sandwich: scatter between passages
    return x,np.sqrt(np.diag(C)),np.sqrt(np.diag(C@S@C)),P
def show(nm,r,s=100,keep=None):
    x,f,e,P=r;keep=range(len(x)) if keep is None else keep;print(f'  {nm:34s}',' '.join(f'{s*x[i]:+8.3f} ({s*f[i]:.3f}|{s*e[i]:.3f})' for i in keep),flush=True)
if __name__=='__main__':
    d=load()
    for p,g in d.groupby('planet'):
        g=g.sort_values(['pas','jd']);m,q,l=g.main.values,g.quad.values,g.inst.values;print(p,len(g),'(formal|between passages), per cent')
        for kn in(0,5,10,40):show(f'm q l, b > 45, knots {kn}',fit(g,[m,q,l],kn=kn,bmin=45))
        for bm in(20,30,45,60,90,120,300):show(f'm q l together, b > {bm}',fit(g,[m,q,l],bmin=bm))
        def sp(nm,ed,v,bm=45):show(f'm in {nm} {ed}',fit(g,[m*((v>=a)&(v<b)) for a,b in zip(ed[:-1],ed[1:])]+[q,l],bmin=bm),keep=range(len(ed)-1))
        sp('b',[30,45,60,90,150,300,600,1200,3600],g.b.values,30);sp('G',[0,10,12,13,14,15,17],g.g.values);sp('nueff',[0,1.35,1.45,1.55,3],g.nueff.fillna(1).values);sp('fov',[0,1,2],g.fov.values);sp('along side',[-1e5,0,1e5],g.al.values);sp('across side',[-1e5,0,1e5],g.ac.values)
        sp('angle to scan',[0,30,60,90],np.degrees(np.arctan2(abs(g.ac.values),abs(g['al'].values))));sp('year',[2014,2016,2017,2018,2020.2],g.yr.values);sp('g faint b<120',[0,13,15,17],np.where(g.b<120,g.g,99))
        x,f,e,P=fit(g,[m,q,l],bmin=45);z=np.array([(v-M@x)[0]/M[0,0]**.5 for _,M,v,*_ in P]);w=np.array([M[0,0] for _,M,*_ in P]);print('  passages',len(z),'scatter chi2/n %.2f'%(z**2).mean(),'largest |z| %.1f'%abs(z).max(),'weight in best 5: %.2f'%(np.sort(w)[-5:].sum()/w.sum()),'clipped',round(sum(v[4] for v in P)/sum(v[3] for v in P),4),'x2 %.2f'%np.average([v[5] for v in P],weights=[v[3] for v in P]))
        lb=np.log(g.b.values/120);r=fit(g,[m,q,l,-m*lb],bmin=45);print('  power n of the law (value hidden): error %.4f | %.4f'%(r[1][3],r[2][3]))
        q0=g.quad.values;so=[(v>=a)&(v<b) for v in(g.al.values,) for a,b in((-1e5,0),(0,1e5))];show('l by along side',fit(g,[m,q]+[l*k for k in so],bmin=45),keep=(2,3));show('l by fov',fit(g,[m,q]+[l*(g.fov.values==i) for i in(0,1)],bmin=45),keep=(2,3));show('l by b 30 60 120 300 4000',fit(g,[m,q]+[l*((g.b.values>=a)&(g.b.values<b)) for a,b in((30,60),(60,120),(120,300),(300,4e3))],bmin=30),keep=(2,3,4,5))
