import sys; sys.path.insert(0,'programs/planets/src'); from rvtest import *
s=3847128380281953664; tr=pd.read_parquet(O+'tr25f.parquet',filters=[('sid','==',s)]); c=pd.read_parquet(O+'cat.parquet').loc[s]
K=5.956; MK=K+5*np.log10(c.plx/100); print('M_K',round(MK,3)); M=float(sys.argv[1]) if len(sys.argv)>1 else .66
h=pd.read_parquet('data/planets/rv/hires.parquet'); v=h[h.Name.str.strip()=='HIP48411']; v=pd.DataFrame(dict(t=(v.BJD.astype(float)-2457936.875)/365.25,rv=v.RV.astype(float),e=v.e_RV.astype(float),ins='HIRES')); v=clean_rv(v); print('nights',len(v),'rms',v.rv.std())
for lab,hg in (('hg',hgof(s)),):
    st=star(s,tr,c,hg=hg); o,J,ch=rvtest(st,v,M,389.,nperm=20000)
J=Joint(st,v,M,jv=5.); f=J.solve(389.,24); ra,rr=J.parts(f.x); A,V,Kk,a=J.model(f.x,True); print('joint P %.2f e %.3f i %.1f m %.0f ME (%.2f MJ) K %.1f a %.0f uas rms ast %.1f rv %.2f jit %s'%(np.exp(f.x[0]),f.x[1]**2+f.x[2]**2,np.degrees(np.arccos(f.x[4])),np.exp(f.x[6]),np.exp(f.x[6])/317.83,Kk,1e3*a,1e3*ra.std(),rr.std(),J.jv)); print(pd.DataFrame(dict(t=v.t,rv=v.rv,model=V-V.mean()+v.rv.mean(),res=rr)).round(2).to_string())
