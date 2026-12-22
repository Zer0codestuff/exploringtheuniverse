"""Positive control: Gl 710 with DR4 values must give 0.0527 pc at 1.279 Myr (RNAAS aeccdb), plus step-size convergence."""
import os, sys, time, numpy as np
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))]
import galorb as g
from gdr4.tap import tap_async
s = tap_async("select source_id,ra,dec,parallax,parallax_error,pmra,pmra_error,pmdec,pmdec_error,radial_velocity,radial_velocity_error,tentative_parallax_bias "
              "from gaiadr4.gaia_source where source_id in (4270814637616488064,5571232118090082816,6608946489396474752,3228991219548947328,1132123559268892288)", poll=2)
rng = np.random.default_rng(1)
for r in s.itertuples():
    n = 2000; z = rng.standard_normal((4, n)); t0 = time.time()
    a = (r.ra, r.dec, r.parallax - np.nan_to_num(r.tentative_parallax_bias) + z[0] * r.parallax_error, r.pmra + z[1] * r.pmra_error, r.pmdec + z[2] * r.pmdec_error, r.radial_velocity + z[3] * r.radial_velocity_error)
    o = g.perihelion(*a); o2 = g.perihelion(*a, nstep=1600)
    print(r.source_id, 't %.3f d %.4f (%.4f, %.4f) v %.1f | dstep %.1e | %.1fs' % (np.median(o[0]), np.median(o[1]), *np.percentile(o[1], [5, 95]), np.median(o[2]), np.abs(o[1] - o2[1]).max(), time.time() - t0))
