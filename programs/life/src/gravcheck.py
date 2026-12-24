"""Does the gravity test weigh stars, or only repeat that they are faint? (a) gravity offset by class, (b) ordinary stars made faint on paper, (c) LAMOST gravity against metal content."""
import numpy as np, pandas as pd
H="nodes/faint-nitrogen-rich-dwarfs/"; S=pd.read_parquet(H+"stars.parquet"); C=pd.read_csv(H+"candidates.csv"); T=S[S.dg.notna()]; Od=T[(T.r0.abs()<.12)&(T.rs.abs()<.12)]; print("ordinary",len(Od))
def off(b,mh,sn,dg):
    d=((Od.bp_rp-b)/.03)**2+((Od.mh-mh)/.08)**2+(np.log(Od.sn/sn)/.2)**2; l,m,h=np.percentile(Od.dg[d.nsmallest(300).index],[16,50,84]); return dg-m,(h-l)/2
def mean(o):
    w=1/(o.e**2+.05**2); m=(o.d*w).sum()/w.sum(); s=w.sum()**-.5; q=(.4*o.rs*w).sum()/w.sum(); sc=((o.d-m)**2*w).sum()/(len(o)-1) if len(o)>1 else np.nan
    return f"{len(o):3d} stars  dlogg {m:+.3f} +- {s:.3f} (chi2/dof {sc:.2f}, median {o.d.median():+.3f})  expected for normal mass {q:+.2f}  'mass ratio' {10**(m-q):.2f} +- {10**(m-q)*2.303*s:.2f}"
q=C.drop(columns="sn").merge(S[["source_id","dg","sn","r0"]],on="source_id"); q=q[q.dg.notna()]; r=[off(x.bp_rp,x.mh,x.sn,x.dg) for x in q.itertuples()]; q["d"],q["e"]=zip(*r); cn=(q.cnz>4)
print("(a)"); 
for n,k in (("CN strong, cnz>4, grey",cn&(q.cls!="not grey")),("unexplained",q.cls=="unexplained"),("unexplained, cnz<4",(q.cls=="unexplained")&~cn),("unexplained, cnz<2",(q.cls=="unexplained")&(q.cnz<2)),("not grey",q.cls=="not grey"),("not grey, cnz<4",(q.cls=="not grey")&~cn),("all cnz<4",~cn)): print(f"{n:26s}",mean(q[k]) if k.sum()>1 else k.sum())
print("(b)"); rng=np.random.default_rng(5); z=Od[Od.sn>30].sample(3000,random_state=5).copy(); r=[off(x.bp_rp,x.mh,x.sn,x.dg) for x in z.itertuples()]; z["d"],z["e"]=zip(*r); z["rs"]=rng.uniform(.4,.9,len(z)); print("ordinary made faint",mean(z))
for a,b in((.12,.2),(.2,.3),(.3,.4),(.4,2)):
    k=T[T.rs.between(a,b)&(T.sn>30)&~T.source_id.isin(q.source_id[cn])]; k=k.sample(min(400,len(k)),random_state=1).copy()
    if len(k)>2: r=[off(x.bp_rp,x.mh,x.sn,x.dg) for x in k.itertuples()]; k["d"],k["e"]=zip(*r); print(f"really faint {a} to {b}",mean(k))
print("(c)"); R=pd.read_parquet(H+"raw/lamost.parquet"); m=pd.read_parquet(H+"raw/members.parquet"); print(m.kind.value_counts().to_dict()); m=m[m.kind=="member"]
print(m.merge(S,left_on="gaia_dr3",right_on="source_id",how="left")[["teff","feh","logg","D_star","mh","rs"]].round(2).to_string())
for s in(0,-.2,-.4,-.6,-.8):
    d=np.array([x.logg-R.logg[((R.teff-x.teff).abs()<60)&((R.feh-x.feh-s).abs()<.08)].median() for x in m.itertuples()]); d=d[np.isfinite(d)]; print(f"true [Fe/H] lower by {-s:.1f}: LAMOST gravity {d.mean():+.3f} +- {d.std()/len(d)**.5:.3f}, scatter {d.std():.3f}, n {len(d)}")
