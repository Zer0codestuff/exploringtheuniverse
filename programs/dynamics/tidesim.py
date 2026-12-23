"""Goal E: do tides on the giant branches reproduce the eccentricity step of white dwarf companions? COSMIC/BSE. Run with data/dynamics/cosmic/venv/bin/python programs/dynamics/tidesim.py N NPROC TAG [key=value of BSEDict ...] -> data/dynamics/cosmic/TAG.csv.gz"""
import sys, os, warnings, numpy as np, pandas as pd; warnings.filterwarnings("ignore")
from cosmic.sample.initialbinarytable import InitialBinaryTable; from cosmic.evolve import Evolve
def main():
    N, np_, tag = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]; g = np.random.default_rng(5); kw = {k: float(v) if "." in v else int(v) for k, v in (x.split("=") for x in sys.argv[4:])}; ini = kw.pop("thermal", 0)
    u = g.random(N); a, b = .95**-.3, 8.**-.3; m1 = (a + u * (b - a))**(-1 / .3); m2 = g.uniform(.55, 1.3, N); k = m2 < m1; m1, m2 = m1[k], m2[k]; n = len(m1)      # drawn as m^-1.3, i.e. weight m^-1 against Salpeter
    P = np.exp(g.uniform(np.log(.5), np.log(200), n)) * 365.25; e = np.sqrt(g.uniform(0, .9, n)) if ini else g.beta(1.6, 2.5, n); t = g.uniform(300, 10000, n)
    T = InitialBinaryTable.InitialBinaries(m1=m1, m2=m2, porb=P, ecc=e, tphysf=t, kstar1=np.where(m1 > .7, 1, 0), kstar2=np.where(m2 > .7, 1, 0), metallicity=np.full(n, .014))
    r = Evolve.evolve(initialbinarytable=T, BSEDict=kw, fill_in_defaults=True, nproc=np_) if kw or True else None; bpp, bcm = r[0], r[1]; f = bcm.groupby("bin_num").tail(1).set_index("bin_num"); ro = bpp[bpp.evol_type == 3].groupby("bin_num").size(); ce = bpp[bpp.evol_type == 7].groupby("bin_num").size()
    o = pd.DataFrame(dict(m1i=m1, m2i=m2, Pi=P / 365.25, ei=e, t=t)); o["wt"] = o.m1i**-1.; f = f.reindex(o.index); o = o.join(f[["kstar_1", "kstar_2", "mass_1", "mass_2", "porb", "ecc", "sep"]]); o["rlof"] = o.index.map(ro).fillna(0); o["ce"] = o.index.map(ce).fillna(0); o["P"] = o.porb / 365.25; o = o[o.kstar_1.between(10, 12) & (o.kstar_2 <= 1) & (o.sep > 0)]; os.makedirs("data/dynamics/cosmic", exist_ok=True); o.round(4).to_csv(f"data/dynamics/cosmic/{tag}.csv.gz", index=False); show(o, tag)
def show(o, tag):
    q = o[o.P.between(4, 30)]; print("==", tag, "WD + MS", len(o), "at 4 to 30 yr", len(q)); w = lambda x, c: np.average(x[c], weights=x.wt) if len(x) else np.nan
    for lo, hi in ((.5, .55), (.55, .6), (.6, .65), (.65, .7), (.7, .8), (.8, .95), (.95, 1.2), (1.2, 1.4)):
        x = q[q.mass_1.between(lo, hi)]; print(f"  {lo:.2f} to {hi:.2f}: {len(x):6d}  share {x.wt.sum() / q.wt.sum():.4f}  mean e {w(x, 'ecc'):.3f} (start {w(x, 'ei'):.3f})  start P {w(x, 'Pi'):.1f}  overflow {w(x, 'rlof') if len(x) else 0:.2f} |", " ".join("P %g-%g: %d, %.2f" % (a, b, len(y), w(y, "ecc")) for a, b in ((4, 6), (6, 10), (10, 30)) for y in [x[x.P.between(a, b)]]))
if __name__ == "__main__": main()
