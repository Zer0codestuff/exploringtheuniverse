"""Map of the false A2 that the recipe positions cause (exact linear response, Gaia DR4 + ground fits), against the orbit; size against the real force."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,glob; import sysbias as B,famsys as S; from contrib import PART
d=pd.DataFrame(np.concatenate([np.load(f)['x'] for f in sorted(glob.glob(B.D+'c?.npz'))]),columns=['num','eR']+PART); d['num']=d.num.astype(int); a=S.allc(range(20)); m=a.merge(d,on='num'); m.to_parquet('data/solarsystem/pm/contrib.parquet'); MD='+ node, perihelion'
for c in ('recipe ATLAS','recipe all','all'):
    y=1e3*m[c]; print('%-14s median |false A2| %.1f, 90%% %.1f, 99%% %.1f e-16 au/d2; in units of its own error: median %.3f, 99%% %.3f'%(c,y.abs().median(),y.abs().quantile(.9),y.abs().quantile(.99),(m[c]/m.s).abs().median(),(m[c]/m.s).abs().quantile(.99)))
    q=m.assign(A2s=m[c],s=.03+0*m[c]); p=S.predict(S.fit(q,MD),q,MD); print('   smooth part: rms %.1f, share of the variance %.2f'%(1e3*p.std(),1-((m[c]-p)**2).sum()/((m[c]-m[c].mean())**2).sum()))
    for nm,b in (('a',[1.8,2.1,2.3,2.5,2.7,2.9,3.1,3.6]),('e',[0,.05,.1,.15,.2,.3,.5]),('inc',[0,3,6,10,15,40]),('node',np.arange(0,361,45)),('H',[5,11,13,14,15,16,17,20])):
        g=pd.cut(m[nm],b); t=y.groupby(g,observed=True); print('   %-5s'%nm,' '.join('%s:%+.1f/%.0f'%(str(k.right),v,s) for (k,v),s in zip(t.mean().items(),t.std())))
print('Yarkovsky force at full tilt: 117, 23, 12 e-16 at 1, 5, 10 km')
