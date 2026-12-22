"""Residuals per Gaia visit of the ballistic joint fit and effect of removing each visit: visits.py NUM [A1|A2|A3|K:time]"""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import jlib as J, numpy as np; from vet import find
num=int(sys.argv[1]); m=sys.argv[2] if len(sys.argv)>2 else 'A2'; w=find(num); J.JD=w[0]; B=J.Bin(w[1]); d=B.get(w[2]); del B; p=J.fit(d)
def val(p):
    if m[0]=='A': c,e,_,_=p.solve(p.Ang[:,int(m[1])-1:int(m[1])]); return c[-1],e[-1]
    k=J.scan(p,[float(m[2:])])[0]; return k[2],k[3]
c,e,r,_=p.solve(); t=d['geo'][:,0]; v=np.r_[0,np.cumsum(np.diff(t)>1.5)]; W=np.full(len(t),np.nan); W[p.k]=p.raw(c)[:p.nG]; print('all',val(p),'mag',np.median(d['g']).round(2),'f',p.f)
for u in range(v.max()+1):
    s=v==u; tk=p.tk&~s; q=J.Prob(d,gkeep=p.gk,trkeep=tk); q.scale_gaia(p.f); a=val(q); print('%.3f n %d resid mas %s sig %s PA %s | without: %.2f +- %.2f (z %.1f)'%(2010+t[s][0]/365.25,s.sum(),np.round(W[s],2),np.round(d['sg'][s],2),np.round(np.degrees(d['geo'][s,4])%360),a[0],a[1],a[0]/a[1]))
