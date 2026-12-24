"""Round 10: the tie between sight and along residuals, statistic of st3d.py (fixed on the DESI stars), on the new C-19 stars alone and on both."""
import sys; w = sys.argv[1]; sys.argv = ["x", "none"]; sys.path.insert(0, "programs/clusters/src"); import numpy as np, stjoint as J; F, S = J.F, J.S
tb = J.both(w); T = S.table; S.table = lambda n: tb; D0 = F.data; j = dict(zip(tb.id, tb.src))
def data(n, **k): D = D0(n, floor=0.); D["eV"] = np.where([j[i] == 0 for i in D["id"]], np.hypot(D["eV"], .92), D["eV"]); return D
F.data = data; src = open("programs/clusters/src/st3d.py").read(); sys.argv = ["x", "C-19"]; exec(compile(src, "st3d", "exec"))
