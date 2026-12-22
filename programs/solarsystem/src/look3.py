import numpy as np,glob
r=[];O=[]
for f in sorted(glob.glob('data/solarsystem/ng/n*.npz')): z=np.load(f); r.append(z['rec']);O.append(z['O'])
r=np.concatenate(r);O=np.concatenate(O); G=r[:,6]; print(len(r),'failed',(r[:,3]==0).sum(),'scan ok',np.isfinite(O[:,0]).sum())
rc=O[:,0]/(O[:,1]-7); a=r[:,4]
mb=(a>1.8)&(a<3.6)
for lo,hi in [(0,10),(10,11),(11,12),(12,13),(13,14),(14,15),(15,16),(16,17),(17,18.5)]:
    m=mb&(G>=lo)&(G<hi)&np.isfinite(O[:,0])
    if m.sum()<20: continue
    s=np.sqrt(np.maximum(1,rc[m])); f=lambda j:(np.median(O[m,4+3*j]*s)*1e-13, 1.4826*np.median(abs(O[m,3+3*j]/(O[m,4+3*j]*s))), np.median(O[m,3+3*j]/(O[m,4+3*j]*s)))
    print(f"H {lo}-{hi} n={m.sum()} nt={np.median(O[m,1]):.0f} rchi2 med={np.median(rc[m]):.2f} 90%={np.percentile(rc[m],90):.2f}",' '.join('A%d: sig=%.1e scatter=%.2f med=%.2f;'%((j+1,)+f(j)) for j in range(3)))
for j in range(3):
    s=np.sqrt(np.maximum(1,rc)); z=O[:,3+3*j]/(O[:,4+3*j]*s); m=mb&np.isfinite(z); print('A%d'%(j+1),'|z|>4,5,6,8:',[(np.abs(z[m])>k).sum() for k in (4,5,6,8)],'of',m.sum())
