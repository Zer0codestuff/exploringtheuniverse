"""Commanded scanning law of Gaia (DR4), one row per minute from 2016-12-01 on -> scan.npz (jd, unit vectors of both fields)."""
import sys; sys.path[:0]=['.']
import numpy as np,pandas as pd; from gdr4.tap import tap_async; P=[]
for a in np.arange(2526,3672,120): P.append(tap_async(f"select jd_time,ra_fov1,dec_fov1,ra_fov2,dec_fov2 from gaiadr4.commanded_scan_law where jd_time>={a} and jd_time<{a+120} and mod(floor(obmt_time/1.0e10),6)=0")); print(a,len(P[-1]),flush=True)
d=pd.concat(P).sort_values('jd_time').drop_duplicates('jd_time'); u=lambda r,e:np.c_[np.cos(np.radians(e))*np.cos(np.radians(r)),np.cos(np.radians(e))*np.sin(np.radians(r)),np.sin(np.radians(e))].astype('f4')
np.savez('data/solarsystem/unk/scan.npz',jd=d.jd_time.values,u1=u(d.ra_fov1,d.dec_fov1),u2=u(d.ra_fov2,d.dec_fov2)); print(len(d),np.quantile(np.diff(d.jd_time)*86400,[0,.5,.99,1]))
