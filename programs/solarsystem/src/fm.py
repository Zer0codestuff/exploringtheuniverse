import pandas as pd, numpy as np, ephem as E
def refmass():
    """relative prior errors of the perturber masses, as used by pass2.update_gm: num -> (gm, sigma)"""
    a=pd.read_parquet('data/solarsystem/cat/fm25_t5.parquet'); f=86400**2/E.AU**3*E.K; ref={}
    for r in a.itertuples():
        if r.num!=r.num: continue
        g,e=(r.GMfin,r.e_GMfin) if (r.GMfin==r.GMfin and r.GMfin>5*r.e_GMfin) else (r.GMini,r.e_GMini)
        ref[int(r.num)]=(g*f,max(e*f,0.0005*g*f))
    return ref
