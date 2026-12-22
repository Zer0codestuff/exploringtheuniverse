"""HD 15249: old ground-based positions (none used in the orbit) against the predictions of the two orbit fits and of straight-line motion."""
import sys, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import hd15249_pospred as P
d = pd.read_parquet(f"{P.J.C.RAW}/{P.Q.S}.parquet"); ra0, de0 = float(d.ra0.iloc[0]), float(d.dec0.iloc[0]); cd = np.cos(np.radians(de0)) * 3.6e6
def pos(ra, de, pr, pd_, dt): return (ra - ra0) * cd + pr * dt, (de - de0) * 3.6e6 + pd_ * dt
OBS = [("UCAC5 1998.59", 1998.591, *pos(35.3570428, -77.6451269, 73.5, 54.7, 1998.591 - 2015), 22.), ("SPM4 plates 1972.83", 1972.83, *pos(35.3554917, -77.6453521, 85.75, 60.39, -27.17), 35.), ("SPM4 CCD 2007.00", 2007., *pos(35.3554917, -77.6453521, 85.75, 60.39, 7.), 20.), ("Tycho-2 1991.73 (star mapper)", 1991.715, *pos(35.35476028, -77.64550778, 0, 0, 0), 9.), ("Hipparcos 1991.25", 1991.25, *pos(35.35472441, -77.64551595, 0, 0, 0), 1.)]
if __name__ == "__main__":
    rng = np.random.default_rng(0); C = {}
    for k in ("GaiaastrometryRV", "Hipparcos"): H = np.load(f"data/dynamics/hd15249_{k}.npz")["H"]; C[k] = H[rng.integers(len(H), size=800)]
    for n, y, a, b, s in OBS:
        print(f"{n:24s} observed {a:8.1f} {b:8.1f} +- {s:.0f}", end=" ")
        for k, H in C.items(): O = np.array([P.off(q, y) for q in H])[:, :, 0]; m, l = np.median(O, 0), np.percentile(O, [2.5, 97.5], 0); print(f"| {k[:9]} RA {m[0]:.0f} [{l[0,0]:.0f},{l[1,0]:.0f}] Dec {m[1]:.0f} [{l[0,1]:.0f},{l[1,1]:.0f}] chi2 min {(((O - [a, b]) / s) ** 2).sum(1).min():.1f} med {(((m - [a, b]) / s) ** 2).sum():.1f}", end=" ")
        print()
    # straight line joining Hipparcos and Gaia
    G = np.array([P.off(q, 2017.5) for q in C["Hipparcos"][:50]])[:, :, 0].mean(0); h = np.array(OBS[-1][2:4]); print("straight line Hipparcos to Gaia 2017.5:", [(n, (h + (G - h) * (y - 1991.25) / 26.25).round(0).tolist()) for n, y, *_ in OBS[:3]])
