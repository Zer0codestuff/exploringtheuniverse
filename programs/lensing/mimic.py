"""Is a light curve lens shaped or just slowly variable? Visit medians: chi2 of a constant, the lens template (t0, tE d, u0; sign -1 = reflected) and polynomials. mimic.shape(sid, sign, t0, tE, u0)."""
import sys; sys.path[:0] = [".", "programs/lensing"]
import numpy as np, pandas as pd
from gdr4 import epochs
def shape(s, sg, t0, tE, u0):
    p = epochs.load_phot(s); b = pd.DataFrame(dict(t=p.t, y=-(p.m - p.m.median()) * 1e3 * sg, v=(p.t * 365.25).round())); b = b[b.y.abs() < 150].groupby("v").agg(t=("t", "mean"), y=("y", "median")); e = 1.4826 * np.median(np.abs(np.diff(b.y))) / 2 ** .5; u2 = ((b.t - t0) / (tE / 365.25)) ** 2 + u0 ** 2; L = 2500 * np.log10((u2 + 2) / np.sqrt(u2 * (u2 + 4))); o = np.ones(len(b))
    def c(X): X = np.column_stack(X); r = (b.y - X @ np.linalg.lstsq(X, b.y, rcond=None)[0]) / e; return float(r @ r)
    return dict(nvis=len(b), e=e, flat=c([o]), lens=c([o, L]), quintic=c([b.t ** k for k in range(6)]))
if __name__ == "__main__":
    f = pd.read_parquet("data/lensing/forecast_mirror.parquet").set_index("source_id"); print("event star", shape(6054502667204629760, 1, -.455, 37., 3.11)); s = 6053429131564561536; print("mirror star that passed", shape(s, -1, *f.loc[s, ["t0", "tE", "u0"]]))
