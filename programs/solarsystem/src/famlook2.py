"""Family clocks, second rule (LOG.md 2026-12-22 22:04). Usage: famlook2.py first|second|all"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore'); import famclock as F,famlook as L,famsys as S
MD='+ node, perihelion'
def go(which,nperm=5000):
    m=F.table(); al=sorted(m.bin.unique()); sel={'first':L.FIRST,'second':[b for b in al if b not in L.FIRST],'all':al}[which]; print(which,sel)
    a=S.allc(sel); b=a[a.famn.isna()].reset_index(drop=True); m=m[m.bin.isin(sel)][['num','fam','x','exp','T','sd']].merge(a,on='num'); rng=np.random.default_rng(7); half=rng.random(len(b))<.5
    for md in list(S.MODELS)[3:]:
        p=S.fit(b,md); y=((m.A2s-S.predict(p,m,md))*m.q).values; g=L.halves(m,2); w=(1/m.sd**2).values; k,e=L.slope(y,m.exp.values,w,g)
        r=np.empty(len(b))
        for h in (half,~half): r[~h]=b.A2s.values[~h]-S.predict(S.fit(b[h],md),b[~h],md)
        kb,eb=S.kap(b.assign(A2s=r)); print('%-36s members %d kappa2 %.3f +- %.3f  background %.3f +- %.3f'%(md,len(m),k,e,kb,eb))
        if md!=MD: continue
        q4=L.halves(m,4); o=np.argsort(q4,kind='stable'); x=m.exp.values; W=np.bincount(g,w); P=[]
        for _ in range(nperm): u=np.lexsort((rng.random(len(m)),q4)); xp=np.empty(len(m)); xp[o]=x[u]; P.append((w*y*(xp-(np.bincount(g,w*xp)/W)[g])).sum()*e*e)
        s=np.std(P); print('   permutation scatter %.3f, p %.5f; minus background %.3f +- %.3f = %.1f sigma'%(s,(1+(np.array(P)>=k).sum())/(nperm+1),k-kb,np.hypot(s,eb),(k-kb)/np.hypot(s,eb)))
        z=m.assign(n=m.n_A2.fillna(0)*m.s); print('   flipped data %.3f +- %.3f'%L.slope((z.n*z.q).values,x,w,g)); rows=[]
        for f,h in m.groupby('famn'): gg=pd.factorize(g[h.index])[0]; rows.append((h.fam.iloc[0],int(f),len(h),h['T'].mean(),*L.slope(y[h.index],h.exp.values,w[h.index],gg)))
        t=pd.DataFrame(rows,columns=['fam','num','n','T','kappa','err']); print('   family chi2 %.1f for %d'%((((t.kappa-k)/t.err)**2).sum(),len(t)-1))
        for lab,c in (('inner side',m.x<0),('outer side',m.x>=0),('small half',m.D<m.groupby('famn').D.transform('median')),('large half',m.D>=m.groupby('famn').D.transform('median'))): i=np.flatnonzero(c); print('   %s %.2f +- %.2f'%(lab,*L.slope(y[i],x[i],w[i],pd.factorize(g[i])[0])))
        t.to_csv(f'programs/solarsystem/famclock2_{which}.csv',index=False,float_format='%.4g'); print(t[t.err<1].round(2).to_string(index=False))
if __name__=='__main__': go(sys.argv[1])
