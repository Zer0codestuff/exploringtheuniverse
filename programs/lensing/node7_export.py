"""Tables of the node position-led-microlensing-dr4: per-transit astrometry and G of the seven events, ground-based residual light curves and the comparison-star matrices they are judged against."""
import sys, json, glob; sys.path[:0] = [".", "programs/allsky", "programs/lensing"]
import numpy as np, pandas as pd, look, ofit, ephem, indep_fit as I
O = "nodes/position-led-microlensing-dr4/data/"; EV = [1823388856154896768, 5913863963069914368, 4048964900863796992, 1784457073519965824, 1995583578305878528, 2934883545734923392, 6054502667204629760]; A, G, L = [], [], []
for s in EV:
    r, v, tp, m, ra, de = look.get(s); V = ofit.visits(v, 0.); t, th, y, e, _, fw, pE, pN = V[:8]; A.append(pd.DataFrame(dict(source_id=s, t=t, scan_angle=th, w=y, sigma=np.hypot(e, .02), parallax_factor=fw, pE=pE, pN=pN))); E, N = ephem.factors(tp * ephem.YR + ephem.TREF, ra, de); G.append(pd.DataFrame(dict(source_id=s, t=tp, mag=m, err=np.hypot(r.p_noise, .0005), pE=E, pN=N))); print(s, len(t), len(tp), "noise %.4f" % r.p_noise, flush=True)
pd.concat(A).round(6).to_csv(O + "astrometry.csv", index=False); pd.concat(G).round(6).to_csv(O + "gaia_g.csv", index=False)
