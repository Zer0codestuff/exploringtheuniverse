"""How many asteroids are missing from the catalogue? Horvitz-Thompson: every unmatched track counts 1/lambda, lambda = expected number of listed groups of an object with that orbit and H (random node, perihelion, anomaly; unk_neolim.py belt, neo), group efficiency from unk_epsfit.py.
lambda is smoothed as a function of the magnitude x at quadrature at perihelion and of a. Errors: Poisson of the tracks, class and H of each track (draws), efficiency posterior."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,glob,os,unk_epsfit as S; D='data/solarsystem/unk/'; rng=np.random.default_rng(7)
def xq(a,e,H): q=np.maximum(a*(1-e),1.02); return H+5*np.log10(q*np.sqrt(q*q-1))
def lamtab(kind):
    f=D+f'lam_{kind}.parquet'
    if os.path.exists(f): return pd.read_parquet(f)
    m=pd.read_parquet(D+f'neolim_{kind}.parquet'); R=pd.read_parquet(D+f'neolim_{kind}_tr.parquet'); R=R[(R.rate<80)&(R.p>.002)]; R['name']=R.j; G=S.groups(R[['name','t','p']]); own=G.name.values.astype(int); m['l2']=np.bincount(own,G.p2,minlength=len(m)); m['l3']=np.bincount(own,G.p3,minlength=len(m)); m=m.reset_index(drop=True); m.to_parquet(f); return m
if __name__=='__main__':
    b=pd.concat([lamtab('belt'),lamtab('mc')]); n=lamtab('neo'); b['x']=xq(b.a,b.e,b.H)
    for v in (b,): 
        for z,(lo,hi) in dict(q13_18=(1.3,1.8),q18_21=(1.8,2.1),q21_25=(2.1,2.5),q25_36=(2.5,3.6)).items():
            q=v.a*(1-v.e); w=v[q.between(lo,hi)]; g=w.groupby(pd.cut(w.x,np.arange(15,23,.5))); print(z); print(g.agg(n=('l2','size'),l2=('l2','mean'),l3=('l3','mean')).round(3).T.to_string())
    from scipy.ndimage import gaussian_filter1d
    allo=pd.concat([b,n]); allo['q']=allo.a*(1-allo.e); allo['x']=xq(allo.a,allo.e,allo.H); QE=[0.,1.0,1.3,1.8,2.1,2.5,3.7]; XE=np.arange(14,23.01,.5); XC=(XE[1:]+XE[:-1])/2; TAB={}
    for i in range(len(QE)-1):
        w=allo[allo.q.between(QE[i],QE[i+1])]; k=np.digitize(w.x,XE)-1; o=(k>=0)&(k<len(XC)); cnt=np.bincount(k[o],minlength=len(XC)); T=[]
        for l in ('l2','l3'): s=np.bincount(k[o],w[l].values[o],minlength=len(XC)); T.append(gaussian_filter1d(s,.6)/np.maximum(gaussian_filter1d(cnt.astype(float),.6),1e-9)*(cnt.sum()>0))
        TAB[i]=(T,cnt)
    def lam(d,e2,e3):
        q=np.maximum(d.a*(1-d.e),.05).values; x=xq(d.a.values,d.e.values,d.H.values); qi=np.digitize(q,QE)-1; o=np.zeros(len(d))
        for i in TAB: k=qi==i; g=TAB[i][1]>4; o[k]=e2*np.interp(x[k],XC[g],TAB[i][0][0][g])+e3*np.interp(x[k],XC[g],TAB[i][0][1][g])
        return o
    c=pd.read_csv(D+'class.csv').set_index('source_id'); z=pd.read_parquet(D+'class_smp.parquet').reset_index(drop=True); z['l2']=lam(z,1,0); z['l3']=lam(z,0,1); z=z[~z.source_id.isin([-4162401559,-4163320937,-4161390590,-4156977495,-4159022555,-4161653804])]; Z=np.load(D+'eps_post.npz'); E=Z['e']; pf=(Z['P']/Z['P'].sum()).ravel()
    m=pd.read_parquet(D+'mpcorb.parquet').drop_duplicates('name'); m['q']=m.a*(1-m.e); yr=lambda v: pd.to_numeric(v.astype(str).str.extract(r'(\d{4}) [A-Z]{2}')[0],errors='coerce'); m['year']=yr(m.name); c['year']=yr(c.name); m['new']=m.year>=2024; m['new22']=m.year>=2025
    print('new designations in MPCORB',m.new.sum()); cut=lambda v:np.select([v.q<1.3,v.q<1.666,v.a<2,v.a<3.6],[0,1,2,3],4); m['cls']=cut(m); m['l2']=lam(m,1,0); m['l3']=lam(m,0,1); LAB={0:'NEO',1:'MC',2:'HUN',3:'MB'}; LMIN=float(sys.argv[1]) if len(sys.argv)>1 else .05; R=[]
    for lab,ids in (('unmatched',c.index[~c.known]),('names 2024+ (control)',c.index[c.known&(c.year>=2024)]),('names 2025+ (control)',c.index[c.known&(c.year>=2025)])):
        s=z[z.source_id.isin(ids)]; G={k:v for k,v in s.groupby('source_id')}; keys=list(G); print(lab,'tracks',len(keys))
        for cl in (0,1,2,3):
            for h in (17.5,18.,18.5,20.):
                N=[]; U=[]
                for _ in range(800):
                    j=rng.choice(len(pf),p=pf); e2,e3=E[j//len(E)],E[j%len(E)]; w=rng.poisson(1,len(keys)); t=0; u=0
                    for a,k in zip(w,keys):
                        if a==0: continue
                        g=G[k]; r=rng.integers(len(g)); 
                        if g.cls.values[r]!=cl or g.H.values[r]>=h: continue
                        L=.07*g.l2.values[r]+.5*g.l3.values[r]                                   # reach defined with the central efficiency
                        if L<LMIN: continue
                        t+=a/max(e2*g.l2.values[r]+e3*g.l3.values[r],.01); u+=a
                    N.append(t); U.append(u)
                kn=m[(m.cls==cl)&(m.H<h)&((.07*m.l2+.5*m.l3)>LMIN)]; R.append(dict(set=lab,cls=LAB[cl],H=h,tracks=np.mean(U),lo=np.quantile(N,.05),N=np.quantile(N,.5),mean=np.mean(N),hi=np.quantile(N,.95),known_all=len(kn),known24=int(kn.new.sum()),known25=int(kn.new22.sum())))
    L_=.07*z.l2+.5*z.l3; w=z.assign(L=L_,mb18=((z.cls==3)&(z.H<18)&(L_>LMIN))/np.maximum(L_,.01),mb175=((z.cls==3)&(z.H<17.5)&(L_>LMIN))/np.maximum(L_,.01),mb185=((z.cls==3)&(z.H<18.5)&(L_>LMIN))/np.maximum(L_,.01)); w=w.groupby('source_id').agg(H=('H','median'),chance=('L','median'),mb175=('mb175','mean'),mb18=('mb18','mean'),mb185=('mb185','mean')); w['known']=c.known.reindex(w.index); w['name']=c.name.reindex(w.index); w['year']=c.year.reindex(w.index); w.to_csv(D+'pop_tracks.csv'); print(w[~w.known.astype(bool)][['mb175','mb18','mb185']].sum())
    R=pd.DataFrame(R); R.to_csv(D+'pop.csv',index=False); print(R.round(1).to_string())
