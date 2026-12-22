"""Compact public-data tables of one event for a node: export.py source_id ogle_name|- outdir tag"""
import sys, os, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import variants, ephem, ofit
sid, ev, out, tag = int(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]; v, ph, og, ra, de = variants.data(None if ev == "-" else ev, sid, ev != "-", True)
d = pd.DataFrame(np.array(v).T, columns="t scan_angle w sigma chi2red parallax_factor pE pN".split()); d["sigma"] = np.sqrt(d.sigma ** 2 * np.maximum(d.chi2red, 1) + ofit.FLOOR ** 2); d.drop(columns="chi2red").to_csv(f"{out}/{tag}_astrometry.csv", index=False, float_format="%.7g")
gE, gN = ephem.factors(ph[0] * ephem.YR + ephem.TREF, ra, de); pd.DataFrame(dict(t=ph[0], mag=ph[1], err=np.hypot(ph[2], .003), pE=gE, pN=gN)).to_csv(f"{out}/{tag}_gaia_g.csv", index=False, float_format="%.7g")
if len(og[0]): oE, oN = ofit.earth(og[0], ra, de); pd.DataFrame(dict(t=og[0], mag=og[1], err=np.hypot(og[2], .003), pE=oE, pN=oN)).to_csv(f"{out}/{tag}_ogle_i.csv", index=False, float_format="%.7g")
