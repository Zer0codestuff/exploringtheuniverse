"""Search 4: main sequence M_G(BP-RP, [M/H], [alpha/Fe]) and residual dm = M_G - model (positive = too faint).
half 0 = development, half 1 = held out (opened only after the freeze)."""
import sys, numpy as np, pandas as pd
D="data/life/"
def half(s):
    s=s.astype(np.uint64); x=(s^(s>>np.uint64(29)))*np.uint64(0x9E3779B97F4A7C15); return (x>>np.uint64(63)).astype(int)
def load(h=0):
    d=pd.read_parquet(D+"cov.parquet"); d=d[half(d.source_id.values)==h].reset_index(drop=True); return derive(d)
def derive(d):
    d["dist"]=1000/d.parallax; d["mg"]=d.phot_g_mean_mag+5*np.log10(d.parallax/100)
    d["e_mg"]=2.17*d.parallax_error/d.parallax
    for p in ("teff","logg","mh","alphafe"): d[p]=d[p+"_gspspec_calib"]; d["e_"+p]=(d[p+"_gspspec_upper_calib"]-d[p+"_gspspec_lower_calib"])/2
    d["fx"]=(d.phot_bp_mean_flux+d.phot_rp_mean_flux)/d.phot_g_mean_flux
    return d
def basic(d):
    """parallax-independent choice of dwarfs with a good spectrum"""
    return d.logg.gt(4.2)&d.bp_rp.between(.85,1.8)&d.teff.between(4000,6000)&d.mh.between(-1.,.5)&d.e_mh.lt(.1)&d.rvs_spec_sig_to_noise.gt(30)
def X(d,n=3):
    a=d.bp_rp.values-1.2; b=d.mh.values; c=d.alphafe.fillna(0).values; o=[]
    for i in range(5):
        for j in range(4):
            for k in range(2):
                if i+j+2*k<=4: o.append(a**i*b**j*c**k)
    return np.array(o,dtype=float).T
def fit(d,it=12):
    x=X(d); y=d.mg.values.astype(float); ok=np.ones(len(y),bool)
    for _ in range(it):
        c=np.linalg.lstsq(x[ok],y[ok],rcond=None)[0]; r=y-x@c; m=np.median(r[ok]); s=1.48*np.median(abs(r[ok]-m)); 
        # binaries are too bright: fit the single-star ridge, clip the bright side harder
        ok=(r>m-1.5*s)&(r<m+3*s)
    return c,s
