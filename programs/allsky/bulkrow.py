"""Rows of a bulk DR4 table for given sources by range reads: rows('Variability/VariSummary', [ids]) -> DataFrame. Uses the row-group statistics of source_id; nothing is stored."""
import os, sys, re, requests, pandas as pd
from concurrent.futures import ThreadPoolExecutor
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R + "/programs/allsky", R + "/programs/dynamics"]
import remote, resbulk
def rows(tab, ids, where=None):
    H = f"https://cdn.gea.esac.esa.int/Gaia/gdr4/{tab}/"; T = requests.get(H + "_data_file_sizes.txt", timeout=60).text; J = [(a, int(b)) for a, b in re.findall(r"(?:data/)?(\S+?\.parquet)\s+(\d+)", T)]
    def one(j):
        u = H + "data/" + j[0].removeprefix("data/"); m = remote.footer(u, j[1])[1].metadata; c = [i for i in range(m.num_columns) if m.row_group(0).column(i).path_in_schema == "source_id"][0]; s = [m.row_group(g).column(c).statistics for g in range(m.num_row_groups)]; return u, min(x.min for x in s), max(x.max for x in s)
    with ThreadPoolExecutor(8) as ex: F = list(ex.map(one, J))
    out = []
    for u, lo, hi in F:
        I = [i for i in ids if lo <= i <= hi]
        if I: c = resbulk.ctx(); c.register_parquet("x", u); out.append(c.sql("select * from x where source_id in (" + ",".join(map(str, I)) + ")").to_pandas())
    return pd.concat(out) if out else pd.DataFrame()
if __name__ == "__main__":
    d = rows(sys.argv[1], [int(x) for x in sys.argv[2:]])
    for _, r in d.iterrows(): print({k: (str(v)[:80]) for k, v in r.items() if str(v) not in ("nan", "None", "False")})
