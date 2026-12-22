"""Stars with tangential speed > 200 km/s within 1 kpc, G < 19.5 (halo wide-binary forecast). Output data/dynamics/halo/k.parquet"""
import os, sys, time; sys.path[:0] = ["."]
from gdr4.tap import tap_async
N = 96
for r in range(4):
    todo = [k for k in range(N) if not os.path.exists(f"data/dynamics/halo/{k:03d}.parquet")]
    for k in todo:
        a, b = (int(i * 12 * 4**12 / N) * 2**35 for i in (k, k + 1))
        try:
            d = tap_async(f"select source_id, ra, dec, l, b, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, phot_g_mean_mag, bp_rp, radial_velocity, radial_velocity_error, ruwe, ipd_frac_multi_peak from gaiadr4.gaia_source where source_id >= {a} and source_id < {b} and parallax > 1 and parallax_over_error > 10 and phot_g_mean_mag < 19.5 and pmra * pmra + pmdec * pmdec > 1780 * parallax * parallax", cache=False, poll=4, maxwait=900, verbose=False); d.to_parquet(f"data/dynamics/halo/{k:03d}.parquet"); print(k, len(d), flush=True)
        except Exception as e: print(k, "fail", repr(e)[-80:], flush=True); time.sleep(20)
