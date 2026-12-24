"""Audit, step 5 and 6: inner cuts, single stars close to Jupiter, chance of the splits"""
import sys; sys.path.insert(0,'programs/lensing'); from jaudfit import *
d=load(); base=lambda h: np.c_[h.main,h.inst,60/h.b,(60/h.b)**2]
for k,n in ((1,'JUPITER'),(2,'SATURN')):
    x=d[d.planet==k]; print(n)
    for bm in (45,60,90,120,180): z=cutA(x,bm); show(f'A b>{bm}',fit(z,colsA(z))); show(f'A b>{bm} no pull',fit(z,base(z)))
# single visits near Jupiter: residual after the pointing curve fitted to stars beyond 60 arcsec
x=d[(d.planet==1)].reset_index(drop=True); R=[]
for p,g in x.groupby('pas'):
    c=g[(g.b<60)&(g.s<.6)]
    if not len(c): continue
    o=g[(g.b>60)&(g.b<3600)&(g.chi0<3)]
    if len(o)<25: continue
    k0=np.linspace(g.tc.min()-1e-3,g.tc.max()+1e-3,max(1,int(np.ptp(g.tc)/20))+1); K=np.r_[[k0[0]]*3,k0,[k0[-1]]*3]; Z=lambda h:np.c_[BSpline.design_matrix(h.tc.values,K,3).toarray(),h.ac.values/1800]; w=1/o.sg.values; A=Z(o); C=np.linalg.pinv((A*w[:,None]**2).T@A+1e-9*np.eye(A.shape[1])); th=C@(A.T@(o.y.values*w**2)); cc=Z(c); e=np.sqrt(c.sg.values**2+((cc@C)*cc).sum(1)); r=c.y.values-cc@th
    for i in range(len(c)): R.append((c.sid.iloc[i],c.g.iloc[i],c.b.iloc[i],c.al.iloc[i],c.ac.iloc[i],c.main.iloc[i],r[i],e[i],c.x.iloc[i],c.q.iloc[i]&15))
R=pd.DataFrame(R,columns='sid G b al ac main res err x n'.split()); R['toward']=-np.sign(R.al)*R.res; R['factor']=1+R.res/R.main; R['ef']=R.err/abs(R.main)
print(R[(R.G<14)|(R.b<30)].sort_values('b').round(3).to_string())
for lo,hi in ((0,35),(35,45),(45,60)):
    for a,b in ((0,13.2),(13.2,15),(15,17)):
        z=R[(R.b>=lo)&(R.b<hi)&(R.G>=a)&(R.G<b)]; w=1/z.ef**2; f=(z.factor*w).sum()/w.sum() if len(z) else 0; print(f'b {lo}-{hi} G {a}-{b}: {len(z)} visits, factor {f:.4f} +- {w.sum()**-.5 if len(z) else 0:.4f}, chi2/n {(((z.factor-f)/z.ef)**2).mean():.2f}, pull {np.average(z.toward,weights=1/z.err**2) if len(z) else 0:+.3f} mas +- {(1/z.err**2).sum()**-.5 if len(z) else 0:.3f}')
S=pd.read_csv('nodes/jupiter-saturn-bend-starlight/systematics.csv'); from scipy.stats import chi2,norm
rg=np.random.default_rng(1)
for p,g in S.groupby('planet'):
    b=g[g.test=='baseline'].iloc[0]; Z=[]; Q=[]
    for t in ('distance [arcsec]','G magnitude','colour nu_eff','telescope','before / after planet','across side','angle to scan [deg]','date'):
        h=g[g.test==t]; w=1/h.error**2; m=(h.value*w).sum()/w.sum(); q=((h.value-m)**2*w).sum(); s=np.sqrt(np.maximum(h.error**2-1/w.sum(),1e-12)); Z+=list((h.value-m)/s); Q.append(chi2.sf(q,len(h)-1)); print(p,t,'chi2 %.1f for %d, p %.3f'%(q,len(h)-1,Q[-1]))
    Z=np.abs(Z); print('  cells',len(Z),'largest deviation from the mean of its split %.2f sigma, chance for so many cells %.2f; smallest split p %.3f, chance among 8 splits %.2f'%(Z.max(),1-(1-2*norm.sf(Z.max()))**len(Z),min(Q),1-(1-min(Q))**8))
