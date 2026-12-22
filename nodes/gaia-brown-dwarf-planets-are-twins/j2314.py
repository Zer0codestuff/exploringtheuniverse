"""2MASS J23140244+6939368: one dwarf or two? Absolute magnitudes (data/lt_absolute_photometry.csv, from the UltracoolSheet; target at the Gaia DR4 parallax of 45.23 mas) against 252 single dwarfs and all their sums in pairs, with a leave-one-out control."""
import os, numpy as np, pandas as pd
B = ["G_Gaia", "i_P1", "z_P1", "y_P1", "J_MKO", "H_MKO", "K_MKO", "W1", "W2"]; d = pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data/lt_absolute_photometry.csv")); S, K = (d[d.kind == k].reset_index(drop=True) for k in ("single", "pair")); M = d[d.kind == "target"].iloc[0][B].astype(float); X = S[B].values.astype(float); sig = np.array([.12, .12, .08, .08, .08, .08, .08, .07, .07])
F=10**(-.4*X); iu=np.triu_indices(len(S)); 
def fit(v,skip=None):
    w=np.isfinite(v); keep=np.ones(len(S),bool); 
    if skip is not None: keep[skip]=False
    d=(v-X)/sig; g=np.where(np.isfinite(d)&w,d**2,np.nan); nb=np.isfinite(g).sum(1); c1=np.where(keep&(nb>=7),np.nansum(g,1)*w.sum()/np.maximum(nb,1),np.inf)
    P=-2.5*np.log10(F[iu[0]]+F[iu[1]]); d=(v-P)/sig; g=d**2; nb=np.isfinite(g).sum(1); c2=np.where(keep[iu[0]]&keep[iu[1]]&(nb>=7),np.nansum(g,1)*w.sum()/np.maximum(nb,1),np.inf); return c1,c2
if __name__=='__main__':
    print('absolute magnitudes',M.round(2).to_dict()); L=S[S.spt.between(17.5,18.5)]; print('median L7.5 to L8.5 single minus target:',{b:round(float(L[b].median()-M[b]),2) for b in B},'n',len(L))
    for s in (14,15,16,17,18,19): L=S[S.spt.between(s-.5,s+.5)]; print('L%d'%(s-10),len(L),{b:round(float(L[b].median()-M[b]),2) for b in B})
    c1,c2=fit(M.values.astype(float)); o=np.argsort(c1)[:8]; print('best singles'); print(S.loc[o,['name','spt']].assign(chi2=c1[o]).round(1).to_string()); q=np.argsort(c2)[:12]; print('best pairs'); [print('  %.1f  %s (%.1f) + %s (%.1f)  dG %.2f dJ %.2f'%(c2[k],S.name[iu[0][k]],S.spt[iu[0][k]],S.name[iu[1][k]],S.spt[iu[1][k]],X[iu[0][k],0]-X[iu[1][k],0],X[iu[0][k],4]-X[iu[1][k],4])) for k in q]
    # classification by leave-one-out: chi2 improvement of pair over single
    R=[]; 
    for i in range(len(S)): a,b=fit(X[i],i); R.append(('single',S.name[i],S.spt[i],a.min(),b.min()))
    for i in range(len(K)): a,b=fit(K.loc[i,B].values.astype(float)); R.append(('pair',K.name[i],K.spt[i],a.min(),b.min()))
    R=pd.DataFrame(R,columns='kind name spt c1 c2'.split()); R['d']=R.c1-R.c2; R=R.replace([np.inf,-np.inf],np.nan); dt=c1.min()-c2.min(); print('target: single chi2 %.1f pair %.1f difference %.1f'%(c1.min(),c2.min(),dt))
    for lo,hi in ((10,26),(14,20)): r=R[R.spt.between(lo,hi)]; s_,k_=r[r.kind=='single'].d.dropna(),r[r.kind=='pair'].d.dropna(); print(lo,hi,'singles',len(s_),'share with difference >= target %.2f'%(s_>=dt).mean(),'pairs',len(k_),'share %.2f'%(k_>=dt).mean(),'medians %.1f %.1f'%(s_.median(),k_.median()))
