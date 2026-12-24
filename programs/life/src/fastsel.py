"""Repeat the selection of 2612.25759 (727 unbound candidates) on data/life/fast.parquet with MWPotential2014 (v_c 234 km/s, R0 8.2 kpc) written out here."""
import numpy as np, pandas as pd
from scipy.special import gammainc, gamma
from scipy.interpolate import interp1d
R0,V0,Z0=8.2,234.,.025; S=np.array([7.01,10.13,4.95])
def esc(R,z):
    """escape speed; lengths in units of R0, potential in units of V0^2"""
    r=np.sqrt(R*R+z*z)
    # NFW a=2, 0.35 of v_c^2 at R=1
    a=2.; n=(np.log(1+1/a)-1/(1+a)); nf=-.35*np.log(1+r/a)/r/n
    # Miyamoto Nagai a=.375, b=.035, 0.60
    A,B=.375,.035; k=(1+(A+B)**2)**1.5; mn=-.60*k/np.sqrt(R*R+(A+np.sqrt(z*z+B*B))**2)
    # bulge: rho ~ r^-1.8 exp(-(r/rc)^2), rc=1.9/8, 0.05
    rc=1.9/8; al=1.8; M=lambda x: gammainc(1.5-al/2,(x/rc)**2); x=np.logspace(-3,3,4000); mm=M(x)/x**2; phi=-np.cumsum((mm[:-1]+mm[1:])/2*np.diff(x)[...])[::-1]*0
    I=np.concatenate([np.cumsum(((mm[:-1]+mm[1:])/2*np.diff(x))[::-1])[::-1],[0]]); bu=-.05*np.interp(r,x,I)/M(1.)
    return np.sqrt(-2*(nf+mn+bu))*V0
def galvel(d,plx):
    k=4.740470463; ra,de=np.radians(d.ra.values),np.radians(d.dec.values); D=1/plx
    T=np.array([[-0.0548755604,-0.8734370902,-0.4838350155],[0.4941094279,-0.4448296300,0.7469822445],[-0.8676661490,-0.1980763734,0.4559837762]])
    e=np.array([np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]); p=np.array([-np.sin(ra),np.cos(ra),0*ra]); q=np.array([-np.sin(de)*np.cos(ra),-np.sin(de)*np.sin(ra),np.cos(de)])
    v=d.radial_velocity.values*e+k*D*(d.pmra.values*p+d.pmdec.values*q); V=T@v+S[:,None]+np.array([0,V0,0])[:,None]; x=T@e*D; x=np.array([x[0]-R0,x[1],x[2]+Z0]); return x,np.sqrt((V**2).sum(0))
if __name__=="__main__":
    print("escape speed at the Sun",esc(np.array([1.]),np.array([0.003])))
    d=pd.read_parquet("data/life/fast.parquet"); d["plxc"]=d.parallax-d.tentative_parallax_bias.fillna(0); q=d[(d.plxc>0)&(d.unreliable_astrometry==False)&(d.ruwe<1.4)&(d.visibility_periods_used>=15)&(d.astrometric_gof_al<10)&(d.radial_velocity_error<30)&(d.rv_expected_sig_to_noise>5)&(d.rv_nb_transits>=10)&(d.plxc>5*d.parallax_error)].copy()
    x,v=galvel(q,q.plxc.values); q["vgc"]=v; q["vesc"]=esc(np.hypot(x[0],x[1])/R0,x[2]/R0); q=q[q.vgc>q.vesc]; print("unbound candidates (paper: 727)",len(q)); q.to_parquet("data/life/fast727.parquet")
    print(q[["phot_g_mean_mag","bp_rp","radial_velocity","rv_expected_sig_to_noise","rvs_spec_sig_to_noise","rv_single_outlier_probability","fraction_emission_lines"]].describe().round(2).to_string()); print((abs(q.radial_velocity)>500).sum()); print(q.phot_variable_best_class.value_counts().head(12))
