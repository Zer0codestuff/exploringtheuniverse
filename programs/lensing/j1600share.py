"""Share of the fainter point in F160W (separation and direction fixed from F475W + F625W); test on fake pairs is not made here. Also the fold-lens test with the neighbour galaxy."""
import sys; sys.path.insert(0, "programs/lensing"); import numpy as np, irfit as I, foldmodel as FM
src = open("programs/lensing/j1600ir.py").read().split("M = []")[0]; exec(src); O = []
for nm, g in (("round host", dict(host=True, gal=[(.9, 1.)])), ("free Sersic host", dict(host=False, gal=[(.9, 1.), (.05, .1)]))):
    X0 = None
    for f in (.0, .1, .2, .3, .4, .5, .6, .7, .8, .9): s.run(pair=(.068, 336., f), X0=X0, **g); X0 = s.X; O.append((nm, f, s.chi)); 
    c = np.array([o[2] for o in O if o[0] == nm]); print(nm, "chi2 minus lowest for share 0, .1 ... .9:", (c - c.min()).round(1), "dof", s.dof, "lowest", c.min().round(0), flush=True)
