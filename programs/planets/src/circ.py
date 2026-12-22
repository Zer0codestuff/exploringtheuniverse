"""GJ 371: how special is the astrometric period for the HIRES velocities alone? circular fit chi2 versus period"""
import sys; sys.path.insert(0,'programs/planets/src'); from joint import *
h=pd.read_parquet('data/planets/rv/hires.parquet'); v=h[h.Name.str.strip()=='HIP48411']; v=pd.DataFrame(dict(t=(v.BJD.astype(float)-2457936.875)/365.25,rv=v.RV.astype(float),e=v.e_RV.astype(float),ins='H')); v=clean_rv(v)
P=np.exp(np.linspace(np.log(100),np.log(3000),20000)); e=np.hypot(v.e.values,3.); y=v.rv.values/e; c=[]
for p in P:
    a=2*np.pi*v.t.values*365.25/p; X=np.column_stack([np.ones(len(a)),np.cos(a),np.sin(a)])/e[:,None]; q=np.linalg.lstsq(X,y,rcond=None)[0]; c.append(((y-X@q)**2).sum())
c=np.array(c); w=(P>375)&(P<415); i=np.where(w)[0][c[w].argmin()]; print('constant chi2 %.0f; best %.1f at %.1f d; best in 375-415 d: %.1f at %.1f d; fraction of log P with chi2 at least as low: %.4f'%(((y-np.average(v.rv,weights=1/e**2)/e)**2).sum(),c.min(),P[c.argmin()],c[i],P[i],(c<=c[i]).mean()))
