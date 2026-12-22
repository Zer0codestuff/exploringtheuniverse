import requests,io,zipfile,numpy as np,pandas as pd,os
S=510911618569239040
if not os.path.exists("hd.csv"):
    r=requests.post("https://gea.esac.esa.int/data-server/data",data=dict(ID=str(S),RETRIEVAL_TYPE="EPOCH_ASTROMETRY",DATA_STRUCTURE="DATAMODEL_GAIA",FORMAT="csv",RELEASE="Gaia DR4",USE_ZIP_ALWAYS="true"),timeout=300)
    z=zipfile.ZipFile(io.BytesIO(r.content)); open("hd.csv","wb").write(z.read(z.namelist()[0]))
d=pd.read_csv("hd.csv"); print(len(d),"transits; ra0,dec0",d.ra0[0],d.dec0[0],"G",d.g_mag[0])
P=lambda s:np.array([np.nan if x.strip().lower() in("nan","null","") else float(x) for x in s.strip("()[] ").split(",")])
rows=[]
for r in d.itertuples():
    w,e,th,t=P(r.centroid_pos_al)[1:],P(r.centroid_pos_error_al)[1:],P(r.scan_pos_angle)[1:],P(r.obs_time_tcb)[1:]
    u=np.array([x.strip().lower()=="true" for x in r.used_by_agis_al.strip("()[] ").split(",")])[1:]
    k=np.isfinite(w)&np.isfinite(e)&np.isfinite(th)&(abs(w)<1e4)
    if k.sum()<4: continue
    med=np.median(w[k]); k&=abs(w-med)<5*max(1.48*np.median(abs(w[k]-med)),.05)
    # plain unweighted mean and scatter-based error: deliberately different from the agent's method
    rows.append(((np.mean(t[k])+r.obs_time_bary_corr)/1e9/86400/365.25-7.5,np.radians(np.nanmedian(th[k])),np.mean(w[k]),np.std(w[k],ddof=1)/np.sqrt(k.sum()),r.parallax_factor_al,1+((int(r.transit_id)>>15)&3),u.mean()))
b=np.array(rows); t,th,w,e,f,fov,u=b.T; s,c=np.sin(th),np.cos(th)
def fit(X,j,m=None):
    m=np.ones(len(w),bool) if m is None else m
    W=1/np.hypot(e,j)[m]; A=X[m]*W[:,None]; p=np.linalg.lstsq(A,w[m]*W,rcond=None)[0]; r=(w[m]-X[m]@p); C=np.linalg.inv(A.T@A); lnL=-.5*np.sum((r*W)**2-2*np.log(W)); return p,np.sqrt(np.diag(C)),r,lnL
X5=np.c_[s,c,f,t*s,t*c]; X7=np.c_[X5,.5*t*t*s,.5*t*t*c]; X9=np.c_[X7,t**3/6*s,t**3/6*c]
J=np.geomspace(.01,3,400)
for nm,X in (("5p",X5),("7p",X7),("9p",X9)):
    L=[fit(X,j)[3] for j in J]; j=J[np.argmax(L)]; p,er,r,l=fit(X,j); print(nm,"n",len(w),"jitter %.3f lnL %.1f rms %.3f"%(j,max(L),r.std()),np.round(p,3),"+-",np.round(er,3))
    if nm=="7p":
        for v in (1,2): q=fit(X,j,fov==v); print("  fov",v,np.round(q[0][5:],3),np.round(q[1][5:],3))
        for nme,m in(("scan-angle halves A",np.cos(2*th)>0),("scan-angle halves B",np.cos(2*th)<=0)): q=fit(X,j,m); print("  ",nme,np.round(q[0][5:],3),np.round(q[1][5:],3))
        Jp,Je=p,er
# drift between release windows (rough): PM from 5p fit over DR2/DR3/DR4 spans
for nm,t1 in (("DR2",2016.39),("DR3",2017.41),("DR4",2020.05)):
    m=t<t1-2017.5; q=fit(X5,.1,m); print(nm,m.sum(),"pm",np.round(q[0][3:5],2))
# kinematics: impact parameter for systemic PM candidates, straight line
plx=Jp[2]
for lab,pm in (("DR4 7p tangent",Jp[3:5]),("26-yr mean (Tycho-2 to 2017.5, from package)",np.array([-.84,1.22])),("DR3 value",np.array([.14,.01]))):
    vt=4.74047*np.hypot(*pm)/plx; print(lab,"vt %.3f km/s  d_min %.3f pc  t %.2f Myr"%(vt,1000/plx*vt/np.hypot(vt,26.8),-1000/plx/26.8*.9778))
# amplitude/companion mass sanity: min accel -> M2 at separation
a=np.hypot(*Jp[5:7])/plx  # AU/yr^2
print("projected accel %.4f AU/yr2 -> M2>= %.3f Msun at 5 AU, %.3f at 10 AU, %.3f at 20 AU"%(a,*(a*r*r/(4*np.pi**2) for r in (5,10,20))))
