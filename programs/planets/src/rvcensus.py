"""Bend of every published solution along (par) and across (per) the proper motion, in units that need no velocity.
v_imp = velocity error (used minus true) that would make the bend along the motion."""
import numpy as np, pandas as pd, os
K=2.0454e-9
S={f'{k}{s}':pd.read_parquet(f'data/planets/rvc/{k}{s}.parquet') for k in('acceleration_astro','two_body_orbit','multiple_orbits') for s in('','_supp')}
t=np.linspace(-2.93,2.55,200); X=np.c_[np.ones(200),t,t*t]; H=np.linalg.pinv(X)
def orb(r):
    e=min(r.eccentricity if np.isfinite(r.eccentricity) else 0,.99); M=2*np.pi*((t*365.25-r.t_periastron)/r.period); E=M+e*np.sin(M)
    for _ in range(60): E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    x=np.cos(E)-e; y=np.sqrt(1-e*e)*np.sin(E); a=r.semi_major_axis; w,O,i=[np.radians(np.nan_to_num(z)) for z in(r.arg_periastron,r.pos_ascending_node,r.inclination)]
    A=a*(np.cos(w)*np.cos(O)-np.sin(w)*np.sin(O)*np.cos(i)); B=a*(np.cos(w)*np.sin(O)+np.sin(w)*np.cos(O)*np.cos(i))
    F=a*(-np.sin(w)*np.cos(O)-np.cos(w)*np.sin(O)*np.cos(i)); G=a*(-np.sin(w)*np.sin(O)+np.cos(w)*np.cos(O)*np.cos(i))
    return B*x+G*y,A*x+F*y      # east, north
R=[]
for k,d in S.items():
    for r in d.itertuples():
        mu=np.hypot(r.pmra,r.pmdec); u=np.array([r.pmra,r.pmdec])/mu; kk=K*r.parallax*mu
        base=dict(source_id=r.source_id,table=k,type=r.solution_type,plx=r.parallax,mu=mu,k=kk,signif=r.significance,rv_used=r.rv_used,v_used=getattr(r,'rv_used_in_astrometry',np.nan))
        if 'acceleration_ra' in d and np.isfinite(r.acceleration_ra):
            a=np.array([r.acceleration_ra,r.acceleration_dec])/2          # quadratic coefficient: x = a t^2 / 2
            s=np.array([r.acceleration_ra_error,r.acceleration_dec_error])/2
            R.append(dict(base,kind='acc',par=a@u,per=a@[-u[1],u[0]],spar=np.hypot(*(s*u)),sper=np.hypot(s[0]*u[1],s[1]*u[0]),R2=1.,period=np.nan))
        if 'period' in d and np.isfinite(r.period) and np.isfinite(r.semi_major_axis):
            x,y=orb(r); p=x*u[0]+y*u[1]; q=-x*u[1]+y*u[0]; cp=H@p; cq=H@q
            lin=lambda z:z-X[:,:2]@np.linalg.lstsq(X[:,:2],z,rcond=None)[0]
            tot=(lin(p)**2+lin(q)**2).sum(); left=((p-X@cp)**2).sum()+(lin(q)**2).sum()
            R.append(dict(base,kind='orb',par=cp[2],per=cq[2],spar=abs(r.semi_major_axis/max(r.significance,.1))*.3,sper=np.nan,R2=1-left/tot,period=r.period))
d=pd.DataFrame(R); d['v_imp']=d.par/d.k; d['ang']=np.degrees(np.arctan2(abs(d.per),abs(d.par))); d['v_imp2']=d.v_imp/2
d.to_parquet('data/planets/rvc/bend.tmp'); os.rename('data/planets/rvc/bend.tmp','data/planets/rvc/bend.parquet')
pd.set_option('display.width',250,'display.max_rows',200)
c=d[d.source_id.isin([2552928187080872832,470826482637310848,1711005951573009792,3320184202856435840,5717278911884258176])]
print(c.drop(columns=['v_imp2']).round(3).to_string())
