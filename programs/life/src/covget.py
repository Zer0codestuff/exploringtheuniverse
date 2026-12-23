"""Search 4 input: nearby stars with RVS spectroscopic parameters, photometry and parallax, from the bulk files (columns only).
Kept: parallax > 2 mas, parallax/error > 25, 0.6 < BP-RP < 2.4, spectroscopic parameters present -> data/life/cov.parquet"""
import sys, re; sys.path.insert(0,'programs/allsky'); sys.path.insert(0,'programs/life/src')
import pandas as pd, numpy as np, remote as RR, rvsio as R
from listing import listing
from concurrent.futures import ThreadPoolExecutor
A=["source_id"]+[f"{p}_gspspec{s}" for p in ("teff","logg","mh","alphafe") for s in ("_calib","_lower_calib","_upper_calib")]+["teff_gspspec","logg_gspspec","mh_gspspec","flags_gspspec","logchisq_gspspec"]
G=["source_id","ra","dec","l","b","parallax","parallax_error","pmra","pmdec","astrometric_params","astrometric_params_solved","astrometric_gof_al","astrometric_excess_noise","ruwe","ipd_frac_multi_peak","ipd_frac_odd_win","ipd_frac_high_gof",
 "ipd_gof_harmonic_amplitude","phot_g_mean_flux","phot_bp_mean_flux","phot_rp_mean_flux","phot_g_mean_mag","phot_bp_mean_mag","phot_rp_mean_mag","phot_g_mean_flux_over_error","phot_bp_mean_flux_over_error","phot_rp_mean_flux_over_error","phot_proc_flag","bp_rp","radial_velocity",
 "radial_velocity_error","rv_nb_transits","rv_renormalised_gof","rv_single_outlier_probability","vbroad","grvs_mag","rvs_spec_sig_to_noise","rv_assumed_sb2","fraction_double_lined","fraction_emission_lines","phot_variable_flag","phot_variable_best_class","ag","ebpminrp","non_single_star","in_qso_candidates"]
reg=lambda k: re.search(r"_(\d+-\d+|[0-9a-f]\d\d)\.",k.split("/")[-1])
def rd(key,size,C):
    f,p=RR.footer(RR.CDN+key,size); have=set(p.schema_arrow.names); C=[c for c in C if c in have]; o=[]
    for g in range(p.metadata.num_row_groups):
        for a,b in RR.spans(p.metadata,C,[g]): f.add(a,RR.rng(RR.CDN+key,a,b))
        o.append(p.read_row_group(g,columns=C).to_pandas())
        f.seg=f.seg[:1]
    return pd.concat(o)
def one(x):
    g=rd(x.key_g,x.size_g,G); g=g[(g.parallax>2)&(g.parallax>25*g.parallax_error)&g.bp_rp.between(.6,2.4)]
    a=rd(x.key_a,x.size_a,A); a=a[a.teff_gspspec.notna()|a.teff_gspspec_calib.notna()]
    o=g.merge(a,on="source_id"); 
    return o.astype({c:np.float32 for c in o.columns if o[c].dtype==np.float64 and c not in("ra","dec")}),len(g)
if __name__=="__main__":
    g=pd.read_parquet(R.D+"files_gswrv.parquet"); a=listing("Gaia/gdr4/Astrophysical_parameters/ApRvs/"); a=a[a.key.str.endswith("parquet")]
    for d in (g,a): d["reg"]=d.key.str.split("/").str[-1].str.replace(r"^[A-Za-z]+","",regex=True)
    print(g.reg.iloc[0],a.reg.iloc[0]); m=g[["reg","key","size"]].merge(a[["reg","key","size"]],on="reg",suffixes=("_g","_a")); print(len(g),len(a),len(m),flush=True); assert len(m)==len(g)
    out=[]; ng=0
    with ThreadPoolExecutor(6) as ex:
        for i,(o,n) in enumerate(ex.map(one,m.itertuples())):
            out.append(o); ng+=n
            if i%100==0: print(i,ng,sum(map(len,out)),flush=True)
    o=pd.concat(out,ignore_index=True); o.to_parquet(R.D+"cov.parquet",compression="zstd"); print("DONE",ng,len(o))
