"""Detection thresholds from the sign-flip null of bin 0 only (fixed before any other bin was looked at)."""
import numpy as np,pandas as pd
z=np.load('data/solarsystem/census/c00.npz'); d=pd.DataFrame(z['x'],columns=z['cols']); d=d[(d.f<3)&(d.ngdrop<.2*(d.ngdrop+d.ngp))]; print('n',len(d))
def tail(x,p,u):
    """exponential tail in x^2 above quantile u (exact for a Gaussian up to slow terms, conservative for heavier tails when the slope is fitted)"""
    x=np.sort(x[np.isfinite(x)]); t=np.quantile(x,u); e=x[x>t]; s=(e-t).mean(); return t,s,[t+s*np.log((1-u)/q) for q in p]
N=200000
for nm,v,m in (('A1',d.n_A1.abs(),1),('A2',d.n_A2.abs(),1),('A3',d.n_A3.abs(),1),('|z|^2 A2',d.n_A2**2,1),('|z|^2 A1',d.n_A1**2,1),('|z|^2 A3',d.n_A3**2,1),('impulse T (max over time)',d.n_S,1),('impulse RTN',d.n3_S,1)):
    r=[]
    for u in (.95,.98,.99): t,s,q=tail(v.values.astype(float),[1/N,.01/N],u); r.append(' '.join('%.1f'%(np.sqrt(a) if '^2' in nm else a) for a in q))
    print(nm,'max null %.1f'%np.sqrt(v.max()) if '^2' in nm else (nm,'max null %.1f'%v.max()),'thresholds for 1 false in 200k / 0.01 false in 200k at tail fractions 5,2,1 percent:',r)
