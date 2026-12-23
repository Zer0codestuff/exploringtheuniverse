"""Round 5 goal 2: forecast of the zero point error. Prints counts and errors only; the ratio (orbital over trigonometric parallax) is never printed or stored."""
import sys, glob, os, numpy as np, pandas as pd, pyarrow.parquet as pq; sys.path[:0] = ["programs/clusters/src"]
B = "data/clusters/r5/"
def base():
    f = B + "assb1g.parquet"
    if os.path.exists(f): return pd.read_parquet(f)
    from ocsel import index
    d = pd.read_parquet(B + "assb1.parquet").sort_values("source_id").reset_index(drop=True); X = index(); R = []
    for n, lo, hi in zip(X.name, X.lo, X.hi):
        a, b = np.searchsorted(d.source_id.values, [lo, hi + 1])
        if b > a: s = pq.read_table(f"data/allsky/src/{n}.parquet", columns=["source_id", "g", "nueff"]).to_pandas(); s["file"] = n; s["row"] = np.arange(len(s)); R.append(s[s.source_id.isin(d.source_id.values[a:b])])
    d = d.merge(pd.concat(R).drop_duplicates("source_id"), on="source_id", how="left"); d.to_parquet(f); return d
def derive(d):
    d = d.copy(); P = d.period / 365.25; si = np.sin(np.radians(d.inclination)); d["rK"] = d.semi_amplitude_primary_error / d.semi_amplitude_primary; d["ra"] = d.semi_major_axis_error / d.semi_major_axis; d["ri"] = np.abs(np.cos(np.radians(d.inclination)) / si) * np.radians(d.inclination_error); d["re"] = d.eccentricity * d.eccentricity_error / (1 - d.eccentricity ** 2)
    d["rel"] = np.sqrt(d.rK ** 2 + d.ra ** 2 + d.ri ** 2 + d.re ** 2); d["ez"] = np.hypot(d.rel * d.parallax, d.parallax_error); return d
if __name__ == "__main__":
    d = derive(base()); print("AstroSpectroSB1", len(d), "with G", d.g.notna().sum()); pd.set_option("display.width", 220); print(d[["g", "parallax", "parallax_error", "period", "eccentricity", "semi_major_axis", "ra", "semi_amplitude_primary", "rK", "ri", "rel", "ez", "significance"]].quantile([.05, .25, .5, .75, .95]).round(3).to_string())
    G = pd.cut(d.g, [0, 6, 8, 10, 11, 12, 13, 14, 16.5]); w = 1 / d.ez ** 2; print(pd.DataFrame(dict(n=d.groupby(G).size(), med_ez=d.groupby(G).ez.median(), err_all_uas=1000 / np.sqrt(w.groupby(G).sum()))).round(3))
