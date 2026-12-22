import sys; sys.path[:0]=['programs/dynamics','.']
import dark as K, resbulk as B, pandas as pd, numpy as np, glob
C={'HD159062 (WD 0.6)':1362295082910131200,'12Psc (WD 0.6)':2643862402903084544,'HD4747 (BD .066)':2348830516542653824,'GJ229 (BD .07)':2940856402123426176,'HD33632 (BD .05)':187247281185703296,'HD7977':510911618569239040}
f=pd.read_parquet('data/dynamics/vol/fits.parquet'); v=pd.concat(pd.read_parquet(x) for x in glob.glob('data/dynamics/vol/vol_*_*.parquet')).drop_duplicates('source_id'); d=f.merge(v,on='source_id').set_index('source_id'); d['a']=np.hypot(d.ax,d.ay)/d.parallax; d['dl']=d.l7-d.l5
top=d[(d.n>=25)&(d.dl>15)].sort_values('a',ascending=False).head(16)
B.fetch(list(C.values())+top.index.tolist(),3)
def show(n,s):
    r=K.infer(s,float(d.raw_g_mean_mag[s]),float(d.parallax[s]-np.nan_to_num(d.tentative_parallax_bias[s])),n=200000); q=d.loc[s]
    if 'err' in r: print(n,r); return
    print(f"{n:20s} G {r['G']:.1f} plx {r['plx']:.1f} n {r['n']:.0f} dl7 {q.dl:.0f} a {r['aphys']:.3f} j9 {q.j9:.2f} ruwe {q.ruwe:.1f} chi5/7/9/D {r['chi5']:.0f}/{r['chi7']:.0f}/{r['chi9']:.0f}/{r['chiD']:.0f} M1 {r['M1']:.2f} M2dark {r['m01']:.2f}/{r['m05']:.2f}/{r['m50']:.2f}/{r['m95']:.1f} min {r['m2min']:.2f} P50 {r['P50']:.0f} rho {r['rho05']:.0f}-{r['rho50']:.0f} img {r['img']} seen {r.get('sseen',np.nan):.1f}@{r.get('rseen',np.nan):.0f} opp {r.get('sopp',np.nan):.1f} F {r['fseen']:.4f} lnB {r['lnBL1']:.1f} {r['lnBL2']:.1f} neff {r['neffD']:.0f} nss {q.non_single_star}",flush=True)
for n,s in C.items():
    if s in d.index: show(n,s)
for s in top.index: show(str(s),s)
