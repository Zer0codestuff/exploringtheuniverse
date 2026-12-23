"""Barium and other s-process elements of the hosts of dark companions in GALAH DR4 (Data Central TAP), against field dwarfs of the same temperature, gravity and iron"""
import sys, io, time, requests, numpy as np, pandas as pd; O = "data/dynamics/light/"; U = "https://datacentral.org.au/vo/tap/sync"
def tapq(q):
    for k in range(5):
        r = requests.post(U, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q, MAXREC="200000"), timeout=600)
        if r.ok and "ERROR" not in r.text[:300]: return pd.read_csv(io.StringIO(r.text))
        time.sleep(5)
    raise RuntimeError(r.text[:500])
EL = ["ba_fe", "y_fe", "la_fe", "ce_fe", "nd_fe", "zr_fe", "eu_fe"]
COL = "sobject_id, gaiadr3_source_id, teff, logg, fe_h, e_fe_h, flag_sp, flag_fe_h, snr_px_ccd3, " + ", ".join(f"{e}, e_{e}, flag_{e}" for e in EL)
if __name__ == "__main__":
    if sys.argv[1] == "cols": print(tapq("select column_name from tap_schema.columns where table_name='galah_dr4.mainstartable'").iloc[:, 0].tolist())
    if sys.argv[1] == "get":
        d = pd.read_csv("nodes/light-test-dark-companions-dr4/gams_light.csv.gz"); i = d.source_id.tolist(); o = [tapq(f"select {COL} from galah_dr4.mainstartable where gaiadr3_source_id in ({','.join(map(str, i[k:k + 300]))})") for k in range(0, len(i), 300)]; o = pd.concat(o); o.to_parquet(O + "galah_hosts.parquet"); print(len(o), o.gaiadr3_source_id.nunique())
        f = tapq(f"select top 60000 {COL} from galah_dr4.mainstartable where flag_sp = 0 and flag_ba_fe = 0 and logg > 3.7 and mod(sobject_id, 7) = 3"); f.to_parquet(O + "galah_field.parquet"); print("field", len(f))
