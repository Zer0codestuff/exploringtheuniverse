"""Side project B: stars with valid DR4 velocity that pass the quality cuts of 2612.25759 (Table 1) and have a high total velocity -> data/life/fast.parquet
Also every star with |radial velocity| > 400 km/s (valid), without quality cuts."""
import sys; sys.path.insert(0,'programs/allsky'); sys.path.insert(0,'programs/life/src')
import pandas as pd, numpy as np, remote as RR, rvsio as R, fastsel as F
from concurrent.futures import ThreadPoolExecutor
C=["source_id","ra","dec","l","b","parallax","parallax_error","pmra","pmdec","unreliable_astrometry","visibility_periods_used","astrometric_gof_al","ruwe","phot_g_mean_mag","bp_rp","radial_velocity","radial_velocity_error","rv_nb_transits","rv_expected_sig_to_noise","rv_single_outlier_probability","rvs_spec_sig_to_noise","grvs_mag","tentative_parallax_bias","fraction_emission_lines","phot_variable_best_class","teff"]
def one(x):
    f,p=RR.footer(RR.CDN+x.key,x.size); o=[]
    for g in range(p.metadata.num_row_groups):
        for a,b in RR.spans(p.metadata,C,[g]): f.add(a,RR.rng(RR.CDN+x.key,a,b))
        d=p.read_row_group(g,columns=C).to_pandas(); f.seg=f.seg[:1]
        d["plxc"]=d.parallax-d.tentative_parallax_bias.fillna(0); d["cut"]=(d.plxc>5*d.parallax_error)&(d.unreliable_astrometry==False)&(d.ruwe<1.4)&(d.visibility_periods_used>=15)&(d.astrometric_gof_al<10)&(d.radial_velocity_error<30)&(d.rv_expected_sig_to_noise>5)&(d.rv_nb_transits>=10)
        q=d[d.cut]; x,v=F.galvel(q,q.plxc.values); d["ub"]=False; d.loc[q.index,"ub"]=v>F.esc(np.hypot(x[0],x[1])/F.R0,x[2]/F.R0)
        o.append(d[(abs(d.radial_velocity)>400)|d.ub])
    return pd.concat(o)
d=pd.read_parquet(R.D+"files_gswrv.parquet"); out=[]
with ThreadPoolExecutor(5) as ex:
    for i,o in enumerate(ex.map(one,d.itertuples())):
        out.append(o)
        if i%300==0: print(i,sum(map(len,out)),flush=True)
o=pd.concat(out,ignore_index=True); o.to_parquet(R.D+"fast.parquet",compression="zstd"); print("DONE",len(o))
