"""Family clocks: the look. Rules in LOG.md (2026-12-22 22:00). Usage: famlook.py first|second|all"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,famclock as F; from final import load
FIRST=[0,1,2,3,4,5,6,7,8,9,10,11,12,14]
def slope(y,x,w,g):
    W=np.bincount(g,w); W[W==0]=1; xc=x-(np.bincount(g,w*x)/W)[g]; yc=y-(np.bincount(g,w*y)/W)[g]; I=(w*xc*xc).sum(); return (w*xc*yc).sum()/I,1/np.sqrt(I)
def halves(m,k): r=m.groupby('famn').D.rank(pct=True,method='first'); return pd.factorize(m.famn.astype(int)*10+np.minimum((r*k).astype(int),k-1))[0]
def values():
    c,g,K=load(); c=c[g].set_index('num'); o=pd.DataFrame({'A2':c.A2s,'A1':c.A1s,'A3':c.A3s,'e1':c.eA1s*K['A1'],'e2':c.eA2s*K['A2'],'e3':c.eA3s*K['A3'],'null':c.n_A2*c.eA2s*K['A2']}); return o
def run(m,v,sel,rng,nperm=5000):
    m=m[m.bin.isin(sel)].join(v,on='num',rsuffix='_v'); m=m[(m.A2/m.e2).abs()<5].reset_index(drop=True); g=halves(m,2); q4=halves(m,4); w=(1/m.sd**2).values; x=m.exp.values; q=m.q.values; out={}
    k,e=slope(m.A2.values*q,x,w,g); o=np.argsort(q4,kind='stable'); P=[]
    for _ in range(nperm): u=np.lexsort((rng.random(len(m)),q4)); xp=np.empty(len(m)); xp[o]=x[u]; P.append(slope(m.A2.values*q,xp,w,g)[0]*(w*(xp-(np.bincount(g,w*xp)/np.bincount(g,w))[g])**2).sum()/(1/e**2))
    P=np.array(P); print('members %d  kappa %.3f +- %.3f (formal), permutation mean %.3f scatter %.3f, p one-sided %.4f'%(len(m),k,e,P.mean(),P.std(),(1+(P>=k).sum())/(nperm+1)))
    print('  visit-flipped A2 %.3f +- %.3f'%slope(m.null.values*q,x,w,g)); 
    for n in ('1','3'): print('  control A%s in the same units %.3f +- %.3f'%(n,*slope(m['A'+n].values*q,x,(1/(m['e'+n]*m.q)**2).values,g)))
    rows=[]
    for f,h in m.groupby('famn'): gg=g[h.index]; gg=pd.factorize(gg)[0]; a,b=slope((h.A2*h.q).values,h.exp.values,(1/h.sd**2).values,gg); rows.append((h.fam.iloc[0],int(f),len(h),h['T'].mean(),a,b))
    r=pd.DataFrame(rows,columns=['fam','num','n','T','kappa','err']); print('  family chi2 about the common value %.1f for %d'%((((r.kappa-k)/r.err)**2).sum(),len(r)-1)); return r,k,P.std()
def background(v,sel):
    c,g,K=load(); c=c[g&c.bin.isin(sel)][['num','H','a','e','eA2s']].copy(); ph=pd.read_parquet('data/solarsystem/cat/phys.parquet').drop_duplicates('number').set_index('number'); c=c.join(ph[['ap','ep','sip','famn','D']],on='num'); c['D']=c.D.astype(float).fillna(1329/np.sqrt(.15)*10**(-c.H/5)); b=c[c.famn.isna()&c.ap.notna()]; R=[]
    n=2*np.pi/(365.25*b.a**1.5); b=b.assign(q=2e-13/(n*b.a**2*(1-b.e**2))*365.25e6); b['sd']=b.eA2s*K['A2']*b.q
    for f,(ti,to,k) in {**F.AGE,**F.EXTRA}.items():
        s=ph[ph.famn==f]; ac=float(s.ap[s.D<30].median()) if f==158 else float(ph.ap.get(f)); m=b[((b.ep-s.ep.median()).abs()<.05)&((b.sip-s.sip.median()).abs()<.05)].copy(); m['x0']=m.ap-ac; m['T']=np.where(m.x0<0,ti,to); m['exp']=m.x0/m['T']; m['famn']=f; R.append(m[(m.x0*m.D/(k*1e-4*m['T'])).abs()<1.2])
    m=pd.concat(R,ignore_index=True).sort_values('num').drop_duplicates('num').join(v,on='num',rsuffix='_v'); m=m[(m.A2/m.e2).abs()<5].reset_index(drop=True); print('  background asteroids %d: %.3f +- %.3f'%(len(m),*slope((m.A2*m.q).values,m.exp.values,(1/m.sd**2).values,halves(m,2))))
if __name__=='__main__':
    m=F.table(); v=values(); al=sorted(m.bin.unique()); s={'first':FIRST,'second':[b for b in al if b not in FIRST],'all':al}[sys.argv[1]]; print(sys.argv[1],'bins',s); r,k,e=run(m,v,s,np.random.default_rng(5)); background(v,s); r.to_csv(f'programs/solarsystem/famclock_{sys.argv[1]}.csv',index=False,float_format='%.4g'); r['z']=r.kappa/r.err; print(r[r.err<1].round(2).to_string(index=False))
