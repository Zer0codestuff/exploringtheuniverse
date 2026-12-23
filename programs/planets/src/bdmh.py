"""Host metallicities (GSP-Spec calibrated) of the companion sample of goal B1 and of matched control stars. -> data/planets/bd/mh.parquet, ctl.parquet    usage: bdmh.py host|ctl"""
import sys; sys.path[:0] = ['.']; import numpy as np, pandas as pd, time; from gdr4 import tap; D = 'data/planets/'; C = 'a.source_id, a.mh_gspspec, a.mh_gspspec_calib, a.mh_gspspec_lower_calib, a.mh_gspspec_upper_calib, a.teff_gspspec'
def q(s):
    for t in range(6):
        try: return tap.tap(s)
        except Exception as e: err = str(e)[-200:]; print(err, flush=True); time.sleep(10)
if __name__ == '__main__':
    c = pd.read_parquet(D + 'cand/crit.parquet'); I = c[c.p_dark > .5].source_id.drop_duplicates().tolist(); print(len(I), flush=True); R = [q(f"select {C} from gaiadr4.ap_rvs as a where a.source_id in ({','.join(map(str, I[i:i + 1500]))})") for i in range(0, len(I), 1500)]; R = pd.concat(R).drop_duplicates('source_id').set_index('source_id'); R.to_parquet(D + 'bd/mh.parquet'); print(len(R), R.mh_gspspec_calib.notna().sum(), 'MH DONE')
