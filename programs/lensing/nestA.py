"""Posterior of a channel A star from the bulk store: nestA.py source_id mode [nlive]; also prints achromaticity (BP, RP slopes on the lens shape). Same likelihood as nest.py with the 0.5 mmag floor."""
import sys, os, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import mc, nest, ofit, mlsv, look, faint, phot
def setup(sid):
    ofit.GF = .0005; r, v, tp, m, ra, de = look.get(int(sid)); E = np.empty(0); A = (v, (tp, m, np.full(len(m), r.p_noise)), (E, E, E), ra, de); q = [r.p_t0, np.log(r.p_tE), r.p_u0, r.p_phi, np.log(r.p_piE)]; S = [[q[0], q[1], s * q[2], q[3] + f, np.log(p)] for s in (1, -1) for f in (0, 1.57, 3.14, 4.71) for p in (.02, .2)] + [q]; k = mlsv.masks(A, S); L, sv, p, D = mlsv.prof(A, S, 1., 1, m=k); print(sid, "sv %.2f" % sv); return D, S + [p["q"]], k
if __name__ == "__main__":
    sid, mode = sys.argv[1], float(sys.argv[2]); mc.setup = setup; d, i = nest.sample(sid, mode, int(sys.argv[3]) if len(sys.argv) > 3 else 600); d.to_parquet(f"{R}/data/ogle/nest/A{sid}_{int(mode)}.parquet"); print(sid, "mode", int(mode), "lnZ %.1f" % i["logz"], "scales", np.round(i["sc"], 2)); print(d.quantile([.025, .16, .5, .84, .975]).round(3).to_string()); print("P(M>1.4) %.3f P(M>3) %.3f P(M>5) %.3f" % tuple((d.M > x).mean() for x in (1.4, 3, 5)))
    if mode == 1:
        phot.fetch([int(sid)], 1); r = look.get(int(sid))[0]; x = phot.load(sid); s = faint.shape(x.t.values, r.p_t0, r.p_tE, r.p_u0); print({b: np.round(faint.band(x.t.values, x[c].values.astype(float), s), 3).tolist() for b, c in (("G", "m"), ("BP", "bp"), ("RP", "rp"))})
