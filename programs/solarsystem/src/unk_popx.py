"""Census within Gaia's reach, defined by brightness: main belt asteroids (q > 1.666 au, 2 < a < 3.6 au) with a magnitude x at quadrature at perihelion below a limit. Horvitz-Thompson as in unk_pop.py; also whole classes of a and H that lie in reach."""
import sys,io,contextlib; sys.path[:0]=['programs/solarsystem/src','.']; src=open('programs/solarsystem/src/unk_pop.py').read().split("    c=pd.read_csv(D+'class.csv')")[0].replace("__name__=='__main__'","True"); sys.argv=['x']
with contextlib.redirect_stdout(io.StringIO()): exec(src)
N='nodes/unknown-asteroids-seen-by-gaia/data/'; k=pd.read_csv(N+'tracks.csv').set_index('source_id'); sets={'unknown':k.index[k.counts_as_unknown],'names of 2025 and 2026':k.index[k.named_2025_or_later]}
z=pd.read_parquet(D+'class_smp.parquet').reset_index(drop=True); m=pd.read_parquet(D+'mpcorb.parquet').drop_duplicates('name'); y=pd.to_numeric(m.name.astype(str).str.extract(r'(\d{4}) [A-Z]{2}')[0],errors='coerce'); m['new']=y>=2025
for v in (z,m): v['l2']=lam(v,1,0); v['l3']=lam(v,0,1); v['L']=.07*v.l2+.5*v.l3; v['x']=xq(v.a,v.e,v.H); v['mb']=(v.a*(1-v.e)>1.666)&v.a.between(2,3.6)
Z=np.load(D+'eps_post.npz'); E=Z['e']; pf=(Z['P']/Z['P'].sum()).ravel(); R=[]; W={}
C={'x < 19.5':lambda v:v.x<19.5,'x < 20':lambda v:v.x<20,'x < 20.25':lambda v:v.x<20.25,'inner belt (a < 2.5) H < 17':lambda v:(v.a<2.5)&(v.H<17),'inner belt (a < 2.5) H < 17.5':lambda v:(v.a<2.5)&(v.H<17.5),'middle belt (2.5 to 2.82) H < 17':lambda v:v.a.between(2.5,2.82)&(v.H<17)}
for lab,f in C.items():
    M=m[m.mb&f(m)]; z['in']=z.mb&f(z)
    for s,ids in sets.items():
        G=[g for _,g in z[z.source_id.isin(ids)].groupby('source_id')]; G=[(g['in'].values,g.l2.values,g.l3.values) for g in G if g['in'].any()]; T=[]; U=[]
        for _ in range(4000):
            j=rng.choice(len(pf),p=pf); e2,e3=E[j//len(E)],E[j%len(E)]; t=u=0
            for a_,(i,l2,l3) in zip(rng.poisson(1,len(G)),G):
                if a_: r=rng.integers(len(i)); t+=a_*i[r]/max(e2*l2[r]+e3*l3[r],.02); u+=a_*i[r]
            T.append(t); U.append(u)
        g=z[z.source_id.isin(ids)]; w=(g['in']/np.maximum(g.L,.02)).groupby(g.source_id).mean(); 
        if lab=='x < 20.25': W.update(w.to_dict())
        q=np.quantile(T,[.05,.5,.95]) if G else [0,0,0]; R.append(dict(group=lab,set=s,runs=round(np.mean(U),1) if G else 0,sum=round(w.sum()),lo90=round(q[0]),median=round(q[1]),hi90=round(q[2]),limit95_if_none=round(3/M.L.mean()),known=len(M),named_2025_or_later=int(M.new.sum()),mean_expected_runs=round(M.L.mean(),3)))
R=pd.DataFrame(R); R.to_csv(N+'census.csv',index=False); print(R.to_string())
k['weight_x2025']=pd.Series(W).reindex(k.index).fillna(0).round(4); k=k.drop(columns=[c for c in ('weight_mb_H18',) if c in k]); k.reset_index().to_csv(N+'tracks.csv',index=False)
