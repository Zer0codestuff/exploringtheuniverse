"""Blue-excess test for the giant primaries of wide black hole candidates: XP spectra against single cool giants with free extinction. Fetches references and spectra."""
import sys, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import bulkrows as B
from gdr4 import epochs as E
T = [4106813510508603264, 4263845000902398592, 5891785116782674944, 2147472313583736704, 5267765603155457408, 2203330008239956864, 5952670190874538368]; D = "data/dynamics/bhw/"
if __name__ == "__main__":
    x = B.index(B.GS); f = [x.file[(x.lo <= t) & (x.hi >= t)].iloc[0] for t in T]; k = np.array([list(x.file).index(a) for a in f]); f = [x.file.iloc[j] for i in k for j in range(max(i - 2, 0), min(i + 3, len(x)))]; f = list(dict.fromkeys(f)); from concurrent.futures import ProcessPoolExecutor
    w = "phot_g_mean_mag < 12.5 and teff between 3700 and 5000 and logg < 3.0"; c = ["source_id", "phot_g_mean_mag", "bp_rp", "teff", "logg", "ebpminrp", "parallax", "ruwe", "radial_velocity_error", "rv_nb_transits"]
    with ProcessPoolExecutor(3) as ex: g = pd.concat([r for r in ex.map(B._go, [(B.GS, a, w, c) for a in f]) if r is not None])
    print(len(g)); g = g[(g.ruwe < 1.2) & (g.radial_velocity_error < .4)]; print(len(g)); g.to_parquet(D + "xpref.parquet")
