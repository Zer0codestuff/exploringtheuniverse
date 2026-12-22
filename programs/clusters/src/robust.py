import sys,numpy as np,pandas as pd; sys.path.insert(0,"programs/clusters/src"); import compare as C, wideana as W
c,f=C.load(); fd=f[(f.kind=="data")&f.det&(f.phot_g_mean_mag<13.5)]; fd=fd.sample(60,random_state=2).copy(); fd.to_parquet("data/clusters/fielddet.parquet")
def cmp(nm,a,b): x,y=C.rate(a),C.rate(b); print(f"{nm:46s} field {x[0]:4d} {100*(x[0]-x[3])/x[2]:5.2f}  clusters {y[0]:3d} {100*(y[0]-y[3])/y[2]:5.2f}   ratio %.2f (%.2f-%.2f)"%C.ratio(x,y))
cmp("baseline",f,c)
d=W.load(); d=d[(d.cluster!="2MASS-GC01")&d.D.between(2.2,9)&d.bp_rp.between(.8,2)]; cmp("clusters: loosest membership (no pm/RV refinement)",f,d); cmp("clusters: RV-confirmed members only",f,c[c.rvok]); cmp("both: with DR4 velocity",f[f.radial_velocity.notna()],c[c.drv.notna()])
def thr(x,a,b,s=2.5): y=x.copy(); al=((y.P-1).abs()<.04)|((y.P-.5).abs()<.015); y["det"]=((y.T7>a)|((y.To>b)&~al))&(y.s2<s)&(y.A<1.3); return y
for a,b in ((25,35),(50,60),(70,90)): cmp(f"threshold T7>{a} To>{b}",thr(f,a,b),thr(c,a,b))
cmp("s2<1.5",thr(f,35,45,1.5),thr(c,35,45,1.5))
for lo,hi in ((200,230),(230,300),(300,999)): cmp(f"field vt {lo}-{hi}",f[f.vt.between(lo,hi)],c)
cmp("only orbits (To), P<4 yr",f.assign(det=f.det&(f.P<4)&(f.To>45)),c.assign(det=c.det&(c.P<4)&(c.To>45)))
cmp("low harmonic amplitude, unflagged clean n>=60",f[f.n>=60],c[(c.n>=60)&(c.ipd_gof_harmonic_amplitude<.15)])
for lo,hi in ((0,5),(5,9),(9,20)): cmp(f"clusters sigma0 {lo}-{hi}",f,c[c.sig0.between(lo,hi)])
for x in ("NGC_5139","NGC_104","NGC_6838"): cmp(f"without {x}",f,c[c.cluster!=x])
