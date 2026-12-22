"""How much the ATLAS scatter against the orbit drops with the star motion correction: normal points (about 12 days of one station) and season means."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np; import atlas as A; from joint import code
rs=lambda v:1.4826*np.median(np.abs(v-np.median(v)))
if __name__=='__main__':
    d=A.load(); M=A.field(); print('units mas, robust rms; before | after (mean star field, factor 1)')
    for nm,ss,c,T0 in (('ATLAS',('T05','T08','M22','W68'),86,2015.5),('Catalina UCAC4',('G96','703'),113,2000.),('G96 DR2 (control)',('G96',),86,2015.5),('Pan-STARRS (control)',('F51','F52'),None,2015.5)):
        q0=np.isin(d['st'],[code(s) for s in ss])&((d['cat']==c) if c else d['t']>2018.5)
        for lo,hi in ((2013,2017.5),(2018.5,2021),(2021,2024),(2024,2027)):
            q=q0&(d['t']>=lo)&(d['t']<hi)
            if q.sum()<2000: continue
            P=-A.pmat(d['ra'][q],d['de'][q],M)*(d['t'][q]-T0)[:,None]; r0=d['R'][q]; r1=r0-P; nu,st=d['num'][q],d['st'][q]; g=np.unique(np.c_[nu,st,np.floor(d['t'][q]*1.)],axis=0,return_inverse=True)[1].ravel(); w=1/d['s'][q]**2; W=np.bincount(g,w[:,0]); n=np.bincount(g); se=1/np.sqrt(W)
            o=[]
            for c_ in (0,1):
                sm=[np.bincount(g,w[:,c_]*r[:,c_])/np.bincount(g,w[:,c_]) for r in (r0,r1)]; k=(n>=4)
                fl=[np.sqrt(max(0,rs(x[k])**2)) for x in sm]; o.append('%s: points %.0f | %.0f, season means %.0f | %.0f, mean offset %+.0f | %+.0f'%(('RA','Dec')[c_],rs(r0[:,c_]),rs(r1[:,c_]),*fl,np.median(r0[:,c_]),np.median(r1[:,c_])))
            print('%-20s %.1f-%.1f n %6d seasons %5d  '%(nm,lo,hi,q.sum(),(n>=4).sum())+'   '.join(o),flush=True)
