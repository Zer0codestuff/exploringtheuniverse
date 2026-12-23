"""Epoch velocities and epoch astrometry of the dark GAMS companions, small requests in four threads (the DataLink server is slow today)"""
import sys, time; sys.path[:0] = ["programs/dynamics", "."]
import gamsfit as G, gdr4.epochs as ep; from concurrent.futures import ThreadPoolExecutor
d = G.sample(); r = d[(d.group == "heavy") & d.radial_velocity.notna()].sort_values("phot_g_mean_mag").source_id.tolist(); a = d.sort_values("m2", key=lambda s: (s - 1.05).abs()).source_id.tolist()
J = [(r[k:k + 8], "EPOCH_PARAMETERS_RVS_SINGLE") for k in range(0, len(r), 8)] + [(a[k:k + 8], "EPOCH_ASTROMETRY") for k in range(0, len(a), 8)]
def one(j):
    t = time.time()
    try: ep.fetch(j[0], j[1]); print(j[1][:16], len(j[0]), round(time.time() - t), flush=True)
    except Exception as e: print("fail", repr(e)[:150], flush=True)
with ThreadPoolExecutor(4) as x: list(x.map(one, J))
print("DONE")
