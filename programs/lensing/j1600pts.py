import sys; sys.path.insert(0, "programs/lensing"); import numpy as np, irfit as I, io, contextlib
src = open("programs/lensing/j1600ir.py").read().split("M = []")[0]; exec(src)
t = s.run(pair=P, host=False); s.dx = t.X[:8].reshape(-1, 2)
for pr, nm in ((P, "pair fixed"), (None, "one point")):
    show(s.run(pair=pr, host=True, gal=[(.9, 1.)]), nm + ", host + galaxy")
    show(s.run(pair=pr, host=True, gal=[(.9, 1.)], pts=[(.1, .35)]), nm + ", + spot")
show(s.run(pair=P, host=False, gal=[(.9, 1.), (.05, .1)]), "pair, free Sersic at the quasar + galaxy")
show(s.run(pair=P, host=False, gal=[(.9, 1.), (.05, .1)], pts=[(.1, .35)]), "same + spot")
