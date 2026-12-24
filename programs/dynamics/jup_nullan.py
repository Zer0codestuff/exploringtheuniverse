"""Goal J: scatter of the factors for fake planets against the formal errors; replicas of the real set. Usage: jup_nullan.py"""
import numpy as np,pandas as pd
d=pd.read_parquet('data/dynamics/jup/null.parquet');rng=np.random.default_rng(1)
for (pl,bm,kn),g in d.groupby(['planet','bm','knot']):
    M=np.stack(g.M).reshape(-1,3,3);V=np.stack(g.v);o=f'{pl:8s} b>{bm} knot {kn:2d} n {len(g):5d} x2 {np.average(g.x2,weights=g.n):.2f} |'
    for a,nm in((0,'m'),(1,'q'),(2,'l')):
        I=M[:,a,a];k=I>0;x=V[k,a]/I[k];w=I[k];chi=(x**2*w);S=np.sqrt(np.sum(V[k,a]**2))/w.sum() # error of the sum allowing each passage its own scatter
        o+=f' {nm}: mean {V[k,a].sum()/w.sum():+.4f} formal {w.sum()**-.5:.4f} empirical {S:.4f} ratio {S*w.sum()**.5:.2f};'
    print(o)
