"""forecast.py for a list: forecast2.py out.csv id[:mirror] ... (one process, printed)"""
import sys, pandas as pd; sys.path[:0] = [".", "programs/allsky", "programs/lensing"]; import forecast
O = []
for a in sys.argv[2:]:
    s, k = (a.split(":") + ["real"])[:2]; r = forecast.job((int(s), k)); O.append(dict(r or {}, source_id=int(s), kind=k)); pd.DataFrame(O).to_csv(sys.argv[1], index=False); print({x: (round(float(y), 3) if isinstance(y, float) else y) for x, y in O[-1].items()}, flush=True)
