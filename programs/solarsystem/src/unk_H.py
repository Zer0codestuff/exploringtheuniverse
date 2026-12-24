"""One absolute magnitude per linked object? H from the Gaia magnitudes and from every tracklet (H, G=0.15), rough colour terms to the Gaia band for an average asteroid."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,unk_link as L,unk_ztf as Z; D=L.D
CT={'V':-.15,'G':0.,'w':0.,'r':.05,'R':.15,'i':.2,'g':-.45,'o':.1,'c':-.2,'z':.2,'':-.15,'B':-.95,'y':.2}     # G minus band, adopted for V-R 0.45
if __name__=='__main__':
    T=L.table(); H={}
    for n in [x['id'] for x in json.load(open(D+'objects.json'))]:
        s=Z.load(n); R=[]; h0=Z.Hmag(s); 
        for x in s['acc']:
            k,st=x.split(':'); z=T[(T.trk==k)&(T.st==st)]; import unk_deep as U; r=min((z.iloc[h] for h in range(len(z))),key=lambda r:U.near(s,r)); g=L.itfobs(int(r.tid)); g=g[g.mag.notna()]
            if len(g)==0: continue
            e=Z.eph(s,g.t.values,st); m=g.mag.values+np.array([CT.get(b.strip(),0.) for b in g.band])-5*np.log10(e[2]*e[3])-Z.phase(e[4]); R.append((x,''.join(sorted(set(g.band))),len(g),float(np.median(m)),float(np.median(g.mag))))
        h=np.array([r[3] for r in R]); H[n]=dict(gaia=h0,ground=float(np.median(h)),all=R); print(n,'H(G) from Gaia',None if h0 is None else round(h0,2),'| ground median %.2f scatter %.2f'%(np.median(h),h.std()),'|',[(r[0],r[1],round(r[3],2)) for r in R])
    json.dump(H,open(D+'H.json','w'))
