"""Round 7 step 1: can DR4 radial velocities test the central rise or the slow stars of NGC 2516 and NGC 3532? Counts and errors only; no velocity is printed."""
import sys, os, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src", "programs/dynamics", "."]; import bulkrows as B, dcnss
D = "data/clusters/r7/"; os.makedirs(D, exist_ok=True)
s = pd.read_csv("nodes/open-clusters-central-black-holes/stars.csv.gz"); c = pd.read_csv("nodes/open-clusters-central-black-holes/clusters.csv").set_index("cluster")
k = c.index[c.name.isin(["NGC_2516", "NGC_3532"])]; s = s[s.cluster.isin(k)]
p = D + "rv2.parquet"
if not os.path.exists(p):
    cc = dcnss.cols(B.GRV, "source_id radial_velocity radial_velocity_error rv_nb_transits rv_amplitude_robust rv_renormalised_gof rv_chisq_pvalue vbroad grvs_mag".split()); B.rows(B.GRV, s.source_id.values, cc, 2).to_parquet(p)
r = pd.read_parquet(p); m = s.merge(r, on="source_id", how="left")
for q in k:
    x = m[m.cluster == q]; sig = 0.8
    for lo, hi in ((0, .12), (0, .25), (.12, .8)):
        y = x[(x.R >= lo) & (x.R < hi)]; e = y.radial_velocity_error; ok = e.notna()
        # information on the dispersion: d(sigma)/sigma = 1/sqrt(2 sum (sig^2/(sig^2+e^2))^2)
        for lab, fac in (("formal", 1.), ("x1.3+0.3", None)):
            ee = e[ok] if fac else np.hypot(1.3 * e[ok], .3); w = (sig**2 / (sig**2 + ee**2))**2
            print(c.name[q], f"{lo}-{hi}", "stars", len(y), "rv", ok.sum(), "err<0.5:", (e < .5).sum(), "median", round(e.median(), 2), lab, "rel err of sigma", round(1 / np.sqrt(2 * w.sum()), 3) if ok.any() else None)
