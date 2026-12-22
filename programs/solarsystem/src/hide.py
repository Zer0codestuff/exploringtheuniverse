"""Blind control of the impulse scan and limit on unseen masses: take a known body out of the model (its deflections stay in the data), scan every asteroid that met it as the census does,
and count how many asteroids would point to it. hide.py BODY... -> data/solarsystem/hide/hNUM.npz"""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import jlib as J, numpy as np, os, glob, time, pandas as pd, ephem as E
from census import TK,best,rc,SMAX
G=6.6743e-20; f=E.AU**3/86400**2
def main(bodies):
    os.makedirs('data/solarsystem/hide',exist_ok=True); out={b:[] for b in bodies}; t0=time.time(); smin=float(os.environ.get('SNRMIN','4'))
    em={b:{int(r.target):r.emass for r in pd.read_csv(f'programs/solarsystem/mass_targets_{b}.csv').itertuples()} for b in bodies}
    for fn in sorted(glob.glob('data/solarsystem/joint/b??.npz')):
        J.JD='data/solarsystem/joint/'; B=J.Bin(int(fn[-6:-4])); mc=B.mc
        for i,b,gm,t in mc[np.isin(mc[:,1],bodies)][:,[0,1,2,5]]:
            i=int(i);b=int(b);num=int(B.rec[i,1]); M=gm*f/G/1e18; e=em[b].get(num)
            if e is None or M/e<smin or B.a[i+1]-B.a[i]<12 or B.ga[i+1]-B.ga[i]<25: continue
            d=B.get(i); c=int(np.flatnonzero(d['mc'][:,0]==b)[0]); k=[j for j in range(len(d['mc'])) if j!=c]
            d['R']=d['R']+d['M'][:,c]; h=d['h'].copy(); h[:,4:6]+=d['gM'][:,:,c]; d['h']=h; d['M']=d['M'][:,k]; d['gM']=d['gM'][:,:,k]; d['mc']=d['mc'][k]
            try: p=J.fit(d); a,q,kk=best(J.scan(p,TK),1.)
            except Exception as ex: continue
            if a is None: continue
            out[b].append((num,M/e,d['mc'].shape[0],t,a[0],a[1],a[2],a[3],q[0],q[4],p.f,p.ngdrop/(p.ngdrop+p.ngp)))
        print(fn[-7:-4],{b:len(v) for b,v in out.items()},round(time.time()-t0),flush=True)
    for b in bodies: x=np.array(out[b]); np.savez(f'data/solarsystem/hide/h{b}.npz',x=x); ok=(x[:,10]<3)&(x[:,11]<.2); s=ok&((x[:,5]>52)|(x[:,9]>90)); print(b,'asteroids with SNR above',smin,':',len(x),'| pointing to it blind (S>52 or S3>90, quality cuts):',s.sum(),'| candidates (38, 66):',(ok&((x[:,5]>38)|(x[:,9]>66))).sum(),'| date error of detections, median days',np.median(np.abs(x[s,4]-x[s,3])) if s.any() else None,flush=True)
if __name__=='__main__': main([int(a) for a in sys.argv[1:]])
