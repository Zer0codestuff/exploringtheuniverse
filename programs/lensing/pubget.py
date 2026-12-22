"""Missing epochs and G photometry of the published long events, best candidates first (one connection)."""
import os, sys, time; R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); os.chdir(R); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]; sys.dont_write_bytecode = True
from gdr4 import epochs; import phot
D = "data/lensing/long/pub/"; ids = [int(x) for f in ("top20.txt", "missing.txt") for x in open(D + f).read().split()]; ids = list(dict.fromkeys(ids))
for turn in range(3):
    for p in ("EPOCH_ASTROMETRY", "EPOCH_PHOTOMETRY"):
        m = [i for i in ids if not os.path.exists(f"{epochs.CACHE}/{p}/{i}.parquet")]
        for k in range(0, len(m), 5):
            try: epochs.fetch(m[k:k + 5], p, chunk=5)
            except Exception as e: print(p, m[k], repr(e)[:120], flush=True)
        print(time.strftime("%T"), p, "missing before", len(m), flush=True)
try: print("phot", len(phot.fetch(ids, 1)))
except Exception as e: print("phot", repr(e)[:200])
print("PUBGET DONE")
