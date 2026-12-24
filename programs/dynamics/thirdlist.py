"""The third stars found around heavy dark companions (after the opening), with limits on the recoil. Same cuts as thirdopen.py"""
import numpy as np,pandas as pd,thirdcount as T
D=T.D;t=pd.read_parquet(D+'targ1.parquet');H,L,S=T.split(t);n=T.pairs(t,'1');n['ev']=n.em*4.7405/t.plx.values[n.i.values];z=T.good(n,1.);A=z[(z.f==0)&(H|S)[z.i.values]].copy();c=n[n.self&(n.f==0)].sort_values('th').drop_duplicates('i').set_index('i').raw_g_mean_mag
for r in A.sort_values('ev').itertuples():
    h=t.iloc[r.i];M=h.m1+h.m2+.5;dv=r.dm*4.7405/h.plx;ve=np.sqrt(T.K2*M/r.sep)
    print(f'{h.source_id} heavy={H[r.i]} counted={r.ev<1}: G {c[r.i]:.2f} d {1000/h.plx:.0f} pc b {h.b:.0f} m1 {h.m1:.2f} m2 {h.m2:.2f} P {h.P:.2f} e {h.eccentricity:.2f} pdark {h.p_dark_A:.2f}/{h.p_dark_B:.2f} | third {r.source_id} G {r.raw_g_mean_mag:.2f} M_G {r.MG:.1f} ruwe {r.ruwe:.2f} sep {r.th:.2f} arcsec {r.sep:.0f} AU dplx {r.dp:.1f} sigma, speed {dv:.2f} +- {r.ev:.2f} km/s, escape {ve:.2f}')
A.to_parquet(D+'found.parquet')
