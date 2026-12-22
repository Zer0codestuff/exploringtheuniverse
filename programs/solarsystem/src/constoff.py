"""The constant station offsets (removed before every other test): do they follow the mean star motion too? Prediction: -mean(mu)*(t-T0) over the observed places."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np; import atlas as A; from joint import code
d=A.load(); M=A.field(); SM=np.load('data/solarsystem/cat/stmod.npy'); tb=np.clip(((d['t']-2010)*365.25+5480)//1096,0,11).astype(int)
for s,T0 in (('T05',2015.5),('T08',2015.5),('M22',2015.5),('W68',2015.5),('G96',2015.5),('703',2015.5),('F51',2015.5),('F52',2015.5),('I41',2015.5)):
    o=[]
    for b in range(8,12):
        q=(d['st']==code(s))&(tb==b)&(d['t']>2018.6)
        if q.sum()<300: continue
        w=1/d['s'][q]**2; P=-A.pmat(d['ra'][q],d['de'][q],M)*(d['t'][q]-T0)[:,None]; m=(w*P).sum(0)/w.sum(0); o.append('%.1f: RA %+.0f (%+.0f) Dec %+.0f (%+.0f)'%(d['t'][q].mean(),1e3*SM[code(s),b,4],m[0],1e3*SM[code(s),b,5],m[1]))
    print(s,'measured mean offset (predicted if stars are not moved), mas:','; '.join(o))
