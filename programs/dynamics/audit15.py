"""Audit of faint-nitrogen-stars-low-mass: DR4 orbits, wide companions, DR3 parallaxes, kinematics of the 17 and the 27 stars"""
import sys,numpy as np,pandas as pd;sys.path[:0]=['.']
N='nodes/faint-nitrogen-stars-low-mass/';C=pd.read_csv(N+'candidates.csv');m=pd.read_parquet(N+'raw/members.parquet');E=pd.read_csv(N+'earlier_list.csv')
n=C[(C.cnz>4)&(C.cls!='not grey')];print(C.cls.value_counts().to_dict(),'CN>4 and grey',len(n));o=pd.read_parquet('data/dynamics/third/orbits.parquet',columns=['source_id','solution_type','period','eccentricity','parallax','A','significance'])
print('DR4 orbits, all 59:',o[o.source_id.isin(C.source_id)].to_string());print('members kinds',m.kind.value_counts().to_dict());print('DR4 orbits, earlier list',o[o.source_id.isin(m.gaia_dr3)].to_string())
c=pd.read_parquet(N+'raw/cand.parquet').merge(C[['source_id','cls','cnz','rs','rv_nb_transits']],on='source_id');print(c[c.source_id.isin(n.source_id)][['source_id','phot_g_mean_mag','bp_rp','parallax','parallax_error','mh','alphafe','rs','cnz']].round(3).to_string())
print('members feh',m[m.kind=='member'].feh.describe().round(2).to_dict(),'D',m[m.kind=='member'].D_star.describe().round(2).to_dict())
