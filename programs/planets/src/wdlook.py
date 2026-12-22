import sys; sys.path.insert(0,'.'); import pandas as pd; from gdr4 import tap
O='programs/planets/out/'; L=[643183348419998336,371070026026145792,2813020961166816512,2158285185808357504,1431176943768691328,2983256662868370048,1820678800528443776,4983839647522981504,3478127467639543296,1688618481786030336]
for t in ('two_body_orbit','two_body_orbit_supp','multiple_orbits','acceleration_astro','acceleration_astro_supp'):
    n=pd.read_parquet(O+f'nss_{t}.parquet'); q=n[n.source_id.isin(L)]; c=[x for x in ('source_id','nss_solution_type','solution_type','period','significance','goodness_of_fit') if x in n]; print(t); print(q[c].round(2).to_string()) if len(q) else None
c=pd.read_parquet(O+'cand.parquet'); print('cand',set(L)&set(c.source_id)); cat=pd.read_parquet(O+'cat.parquet'); print(cat.loc[L][['ra','dec','G','C','plx','ruwe','mpk']].round(3))
