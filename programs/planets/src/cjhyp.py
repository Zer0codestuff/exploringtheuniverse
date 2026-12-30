"""What each hypothesis predicts, from the velocity survey, for the known box (100 to 1400 d, 1 to 13), the DPAC box and its two halves, for the stars of our search; also for a sample like DPAC's (0.65 to 1.4 Msun)."""
from cjdef import *
b=pd.read_parquet('programs/planets/out/fgk_b.parquet',columns=['sid','S','rms1','se','n','M','lfv']); b=b[b.S.notna()&(b.rms1<2.2*b.se)&(b.n>=22)&(b.lfv>-2)].drop_duplicates('sid'); G=b.M.values
h=pd.read_parquet('data/planets/cj/mh_gaia.parquet').set_index('source_id').fe; H=b.sid.map(h).values; H=np.clip(np.where(np.isfinite(H),H,np.nanmean(H)),-1,.45); print('quiet stars',len(G),'mean mass',G.mean().round(3),'metals',H.mean().round(3))
L=[l for l in open('data/planets/fgk/gcns.tsv') if not l.startswith('#') and l.strip()]; hd=L[0].rstrip('\n').split('\t'); g=pd.DataFrame([l.rstrip('\n').split('\t') for l in L[3:]],columns=hd)
for c in ('Plx','Gmag','BPmag','RPmag'): g[c]=pd.to_numeric(g[c].str.strip(),errors='coerce')
MG=g.Gmag+5*np.log10(g.Plx)-10; C=g.BPmag-g.RPmag; MGt=[2.7,3.1,3.5,3.8,4.05,4.47,4.79,5.0,5.27,5.55,5.95,6.23,6.55,7.0,7.31,7.70]; Mt=[1.45,1.33,1.21,1.14,1.10,1.02,.98,.95,.91,.88,.83,.79,.75,.71,.68,.65]; k=(g.Plx>25)&MG.between(2.7,7.7)&C.between(.4,1.8); Md=np.interp(MG[k],MGt,Mt); print('volume sample 0.65 to 1.45 Msun:',len(Md),'mean mass',Md.mean().round(3)); Hd=rng.choice(H,len(Md))
Bs=dict(known=(100,1400,1,13),box=(365.25,3000,1,20),short=(365.25,1500,1,20),long=(1500,3000,1,20)); X={}
for nm,B in Bs.items(): X[nm]=data(*B,.63,1.14)
W=data(100,4000,.5,20,.63,1.14); W2=data(100,4000,.5,20,.63,1.4); Xb2=data(*Bs['box'],.63,1.4); ft=f_true(); O={}
for it in range(400):
    i=rng.integers(0,len(W[3]),len(W[3])); q=fit(*[w[i] for w in W]) if it<200 else fit(*[w[i] for w in X['box']])      # half the draws with slopes of the wide box, half with slopes of the box itself
    gf=lambda F_,M_:10**(q[1]*F_)*M_**q[2]
    for nm,(F,M,c,y) in X.items():
        A=y[i].sum()/(c[i]*gf(F[i],M[i])).sum(); O.setdefault(nm,[]).append((y[i].sum()/c[i].sum()*ft,A*gf(H,G).mean()*ft,A*gf(np.zeros(1),np.ones(1)).mean()*ft))
    F,M,c,y=Xb2; j=rng.integers(0,len(y),len(y)); q=fit(*[w[j] for w in (W2 if it<200 else Xb2)]); A=y[j].sum()/(c[j]*gf(F[j],M[j])).sum(); O.setdefault('dpac',[]).append((y[j].sum()/c[j].sum()*ft,A*gf(Hd,Md).mean()*ft,A*ft))
z=lambda v:'%.2f [%.2f, %.2f; 95%% %.2f to %.2f]'%tuple(100*np.nanquantile(v,x) for x in(.5,.16,.84,.025,.975))
for nm,v in O.items(): v=np.array(v); print(f'{nm:6s} true mass, stars of the velocity survey {z(v[:,0])} | our stars {z(v[:,1])} | ratio {np.nanmedian(v[:,1]/v[:,0]):.2f} +- {np.nanstd(v[:,1]/v[:,0]):.2f}')
np.save('data/planets/cj/hyp_box.npy',np.array(O['box']))
