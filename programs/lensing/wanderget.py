"""Goal K, step 1: star lists of 20 random HEALPix level 8 pixels (0.0525 square degrees) per region, and wide lists around globular clusters.
Pixels are drawn uniformly in area with a fixed seed, so region means need no weighting. python wanderget.py fields|clusters"""
import sys, os, numpy as np, pandas as pd, healpy as hp
from concurrent.futures import ThreadPoolExecutor
from astropy.coordinates import SkyCoord
import astropy.units as u
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")))
from gdr4 import tap
OUT = "data/lensing/wander"; S8 = 2 ** 43
COL = "source_id,ra,dec,phot_g_mean_mag,bp_rp,pmra,pmdec,pmra_error,pmdec_error,parallax,parallax_error,ruwe,ipd_frac_multi_peak,ipd_gof_harmonic_amplitude,visibility_periods_used"
CL = {"m4": (245.8968, -26.5258), "m22": (279.0998, -23.9047), "ngc6397": (265.1754, -53.6743), "47tuc": (6.0224, -72.0815), "ocen": (201.697, -47.4795), "ngc362": (15.8094, -70.8488)}

def pixels():
    p = np.arange(hp.nside2npix(256)); ra, de = hp.pix2ang(256, p, nest=True, lonlat=True); c = SkyCoord(ra * u.deg, de * u.deg); g = c.galactic
    l = g.l.wrap_at(180 * u.deg).deg; b = g.b.deg
    lmc = c.separation(SkyCoord(81.28 * u.deg, -69.78 * u.deg)).deg; smc = c.separation(SkyCoord(12.80 * u.deg, -73.15 * u.deg)).deg
    bul = (abs(l) < 10) & (abs(b) < 10)
    return p, dict(bulge=bul, disc=(abs(b) < 10) & ~bul, lmc=lmc < 5, smc=smc < 3, high=(abs(b) >= 10) & (lmc >= 5) & (smc >= 3))

def rows(lo, hi):
    """the synchronous service cuts every answer at 50,000 rows without a word: split such ranges"""
    d = tap.tap(f"select {COL} from gaiadr4.gaia_source where source_id between {lo} and {hi - 1}", timeout=600)
    if len(d) < 50000: return d
    q = (hi - lo) // 4; return pd.concat([rows(lo + k * q, lo + (k + 1) * q) for k in range(4)], ignore_index=True)

def get(name, lo, hi):
    f = f"{OUT}/{name}.parquet"
    if not os.path.exists(f):
        rows(lo, hi).to_parquet(f)
    return name, len(pd.read_parquet(f, columns=["source_id"]))

def get3(name):
    """DR3 rows of the same pixel: the change of the motion between DR3 (centre 2016.0) and DR4 (2017.5) measures the acceleration of every star"""
    f = f"{OUT}/dr3_{name}.parquet"
    if not os.path.exists(f):
        q = int(name.split("_")[-1]); N = 2 if name.startswith("cl_") or name.startswith("bulge") else 1; s = S8 // N
        pd.concat([tap.tap(f"select source_id,ra,dec,phot_g_mean_mag,pmra,pmdec,pmra_error,pmdec_error from gaiadr3.gaia_source where source_id between {q * S8 + k * s} and {q * S8 + (k + 1) * s - 1}", timeout=600) for k in range(N)], ignore_index=True).to_parquet(f)
    return name, len(pd.read_parquet(f, columns=["source_id"]))

if __name__ == "__main__":
    if sys.argv[1] == "dr3":
        import glob
        with ThreadPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 6) as ex:
            for n, k in ex.map(get3, sorted(os.path.basename(f)[:-8] for f in glob.glob(OUT + "/*.parquet") if "dr3_" not in f and "/cl_" not in f)): print(n, k, flush=True)
        sys.exit()
    J = []
    if sys.argv[1] == "fields":
        p, R = pixels(); rng = np.random.default_rng(20261224)
        for r, m in R.items():
            print(r, "%.0f square degrees" % (m.sum() * hp.nside2pixarea(256, degrees=True)))
            J += [(f"{r}_{q}", int(q) * S8, (int(q) + 1) * S8) for q in rng.choice(p[m], 20, replace=False)]
    else:
        for c, (ra, de) in [(k, v) for k, v in CL.items() if len(sys.argv) < 3 or k in sys.argv[2:]]:
            v = hp.ang2vec(ra, de, lonlat=True); J += [(f"cl_{c}_{q}", int(q) * S8, (int(q) + 1) * S8) for q in hp.query_disc(256, v, np.radians(.55), inclusive=True, nest=True)]
    print(len(J), "pixels", flush=True)
    with ThreadPoolExecutor(4) as ex:
        for n, k in ex.map(lambda j: get(*j), J): print(n, k, flush=True)
