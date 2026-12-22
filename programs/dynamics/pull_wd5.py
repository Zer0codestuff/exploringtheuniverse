"""Goal E (c): every gaia_source star with parallax > 4.9 mas, S/N > 5, in 48 sky chunks (companions and chance pairs of white dwarfs). Output data/dynamics/hw/s5/NN.parquet"""
import os, sys, time; sys.path[:0] = ["."]
from gdr4.tap import tap_async
O = "data/dynamics/hw/s5/"; os.makedirs(O, exist_ok=True); N = 48
M = 16     # the four chunks towards the inner Galaxy abort in one piece: 16 parts each
for k in range(N):
    f = O + f"{k:02d}.parquet"
    if os.path.exists(f): continue
    z = []
    for i in range(M):
        a, b = (int((k * M + j) * 12 * 4**12 / N / M) * 2**35 for j in (i, i + 1))
        for t in range(8):
            try: z.append(tap_async(f"select source_id, ra, dec, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, phot_g_mean_mag, bp_rp, ruwe from gaiadr4.gaia_source where source_id >= {a} and source_id < {b} and parallax > 4.9 and parallax_over_error > 5", poll=4, maxwait=1200, verbose=False)); print(k, i, len(z[-1]), flush=True); break
            except Exception as e: print(k, i, "fail", repr(e)[-80:], flush=True); time.sleep(10)
        else: raise SystemExit("archive")
    import pandas as pd; pd.concat(z).to_parquet(f)
print("all done")
