"""Which velocity did Gaia's ORBIT solutions use for the white dwarf candidates? Fit: five parameters + published orbit
(fixed, or with free size) + perspective term with free velocity, on the epochs of the node no-planets-around-white-dwarfs."""
import sys; sys.path.insert(0,'.')
import numpy as np,pandas as pd
from gdr4 import tap
N='nodes/no-planets-around-white-dwarfs/data/'; M=pd.read_csv(N+'stars.csv').set_index('name'); A=pd.read_csv(N+'astrometry.csv')
K=("EGGR 199","Stein 2051 B"); I=",".join(str(M.source_id[k]) for k in K)
O=tap.tap(f"select * from gaiadr4.nss_two_body_orbit where source_id in ({I})"); big=[c for c in O if O[c].astype(str).str.len().max()>40]; print(O.drop(columns=big).dropna(axis=1,how='all').T.to_string()[:5000]); print('long columns',big)
V=tap.tap(f"select source_id,radial_velocity_single,radial_velocity_single_error,radial_velocity_single_is_valid from gaiadr4.all_source_rvs where source_id in ({I})").set_index('source_id'); print(V.to_string())
def kep(t,P,e,Tp):
    Mm=2*np.pi*(t-Tp)/P; E=Mm.copy()
    for _ in range(60): E-=(E-e*np.sin(E)-Mm)/(1-e*np.cos(E))
    return np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E)
for k in K:
    m=M.loc[k]; o=O[O.source_id==m.source_id].iloc[0]; d=A[A.source_id==m.source_id]; t,th,pf,w,s=(d[c].values for c in ('t','scan_angle','parallax_factor','w','sigma')); th=np.radians(th) if th.max()>7 else th
    S,C=np.sin(th),np.cos(th); f=(d.fov.values==d.fov.values.max())*1.
    B=np.c_[S,C,t*S,t*C,pf,f]
    # perspective: d(mu)/dt = -2 mu vr plx/(Av*mas), d(plx)/dt = -vr plx^2/(Av*mas); position term half of it
    q=m.parallax/206264806.2/4.740470; pers=lambda v:(-(m.pmra*S+m.pmdec*C)*t*t*q*v-m.parallax*q*v*t*pf)
    a=o.semi_major_axis; W,w0,i=(np.radians(o[c]) for c in ('pos_ascending_node','arg_periastron','inclination'))
    TI=(a*(np.cos(w0)*np.cos(W)-np.sin(w0)*np.sin(W)*np.cos(i)),a*(np.cos(w0)*np.sin(W)+np.sin(w0)*np.cos(W)*np.cos(i)),a*(-np.sin(w0)*np.cos(W)-np.cos(w0)*np.sin(W)*np.cos(i)),a*(-np.sin(w0)*np.sin(W)+np.cos(w0)*np.cos(W)*np.cos(i)))
    X,Y=kep(t,o.period/365.25,o.eccentricity,o.t_periastron/365.25); orb=(TI[1]*X+TI[3]*Y)*S+(TI[0]*X+TI[2]*Y)*C
    def fit(cols,y):
        D=np.c_[B,cols] if cols is not None else B; r=1/s; c,*_=np.linalg.lstsq(D*r[:,None],y*r,rcond=None); cov=np.linalg.inv((D*r[:,None]).T@(D*r[:,None])); return ((y-D@c)*r)@((y-D@c)*r),c,np.sqrt(np.diag(cov))
    v0=V.radial_velocity_single[m.source_id]; print(f"\n{k}: {len(t)} transits, orbit P {o.period:.0f} e {o.eccentricity:.3f} a {a:.3f} mas; invalid Gaia velocity {v0:.1f}; perspective pull at that velocity {2*np.hypot(m.pmra,m.pmdec)*q*abs(v0)*1e3:.0f} microarcsec/yr2")
    p1=pers(1.)[:,None]
    print("  no orbit, v=0: chi2 %.1f"%fit(None,w)[0]); r=fit(p1,w); print("  no orbit, v free: chi2 %.1f, v %.0f +- %.0f"%(r[0],r[1][-1],r[2][-1]))
    print("  no orbit, v=%.0f: chi2 %.1f"%(v0,fit(None,w-pers(v0))[0])); print("  published orbit, v=0: chi2 %.1f"%fit(None,w-orb)[0]); print("  published orbit, v=%.0f: chi2 %.1f"%(v0,fit(None,w-orb-pers(v0))[0]))
    r=fit(p1,w-orb); print("  published orbit, v free: chi2 %.1f, v %.0f +- %.0f"%(r[0],r[1][-1],r[2][-1])); r=fit(orb[:,None],w); print("  v=0, size of the published orbit free: chi2 %.1f, size %.2f +- %.2f of published"%(r[0],r[1][-1],r[2][-1]))
    r=fit(np.c_[(t*t/2*S),(t*t/2*C)],w-pers(v0)); print("  v=%.0f and free constant pull: chi2 %.1f"%(v0,r[0])); r=fit(np.c_[(t*t/2*S),(t*t/2*C)],w); print("  v=0 and free constant pull: chi2 %.1f"%r[0])
