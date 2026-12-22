"""Vetting of single objects: vet.py NUM...  leave one station out, halves in time, Gaia alone, ground alone, encounter masses freed, step model"""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import jlib as J, numpy as np, glob, os
np.set_printoptions(precision=2,suppress=True,linewidth=200)
def find(num):
    r=[]
    for s in ('rep','joint'):
        for f in sorted(glob.glob(f'data/solarsystem/{s}/b??.npz')):
            z=np.load(f); rec=z['rec']; i=np.flatnonzero(rec[:,1]==num)
            if len(i) and (z['ix']==i[0]).any(): return f'data/solarsystem/{s}/',int(f[-6:-4]),i[0]
def ng(p): 
    o=[]
    for j in range(3): c,e,r,_=p.solve(p.Ang[:,j:j+1]); o+=[c[-1],e[-1],c[-1]/e[-1]]
    return np.array(o)
if __name__=='__main__':
    for num in map(int,sys.argv[1:]):
        w=find(num); J.JD=w[0]; B=J.Bin(w[1]); d=B.get(w[2]); del B; p=J.fit(d); print(f"=== {num} {w[0][-6:]} bin {w[1]} H {d['H']:.2f} a {d['rec'][4]:.3f} e {d['rec'][5]:.3f} Gaia {p.nG} (dropped {p.ntdrop}) span {d['geo'][0,0]/365.25+2010:.1f}-{d['geo'][-1,0]/365.25+2010:.1f} ground {p.ngp} (dropped {p.ngdrop}) f {p.f:.2f}"); print('  A1 A2 A3 (value err z)',ng(p))
        st=d['h'][:,1].astype(int); t=d['h'][:,0]; 
        for lab,gk in [('ground before Gaia',t<1650),('ground after Gaia',t>3700),('ground in Gaia window',(t>1650)&(t<3700)),('Gaia alone',t<-1e9)]: q=J.Prob(d,gkeep=p.gk&gk,trkeep=p.tk); q.scale_gaia(p.f); print('  only',lab,(p.gk&gk).sum(),ng(q))
        q=J.Prob(d,gkeep=p.gk,trkeep=p.tk,gaia=False); print('  ground alone',ng(q))
        for u in np.unique(st):
            if (st==u).sum()>=6: q=J.Prob(d,gkeep=p.gk&(st!=u),trkeep=p.tk); q.scale_gaia(p.f); print('  without',J.uncode(u),(st==u).sum(),ng(q)[[2,5,8]],end=';')
        print(); q=J.Prob(d,gkeep=p.gk,trkeep=p.tk,massfac=10); q.scale_gaia(p.f); print('  masses 10x freer',ng(q)); print('  encounters (num, gm, dv um/s, b, year)',[(int(m[0]),round(m[2]*1e6,1),round(m[3],4),round(2010+m[4]/365.25,1)) for m in d['mc']])
        k=J.scan(p,np.arange(-4600,5900,40.)); k=k[(k[:,3]>0)&(k[:,3]<300)]; a=k[np.argmax(k[:,1])]; b=k[np.argmax(k[:,4])]; print('  best T kick yr %.2f S %.1f T %.1f+-%.1f; RTN yr %.2f S %.1f'%(2010+a[0]/365.25,a[1],a[2],a[3],2010+b[0]/365.25,b[4]),b[5:8])
