"""Goal E: can any setting of COSMIC make heavy white dwarfs beside FGK stars at 4 to 30 yr? Two strata of primaries (heavy: 4 to 8 Msun, light: 0.95 to 4).
data/dynamics/cosmic/venv/bin/python programs/dynamics/cesim.py NHEAVY NLIGHT NPROC [names] -> data/dynamics/cosmic/set/NAME.csv.gz and one line per setting"""
import sys, os, time, warnings, numpy as np, pandas as pd; warnings.filterwarnings("ignore")
from cosmic.sample.initialbinarytable import InitialBinaryTable; from cosmic.evolve import Evolve
Q = lambda x: [0.] * 3 + [x] * 7 + [0.] * 6        # critical mass ratio for giants and helium stars (types 3 to 9) only
S = {"default": {}, "alpha 0.3": dict(alpha1=[.3, .3]), "alpha 3": dict(alpha1=[3., 3.]), "alpha 1 + ionization energy": dict(lambdaf=1.), "alpha 3 + ionization energy": dict(alpha1=[3., 3.], lambdaf=1.), "qcrit Hurley": dict(qcflag=0), "qcrit Hjellming Webbink": dict(qcflag=1), "qcrit Claeys": dict(qcflag=2),
     "all giants stable": dict(qcrit_array=Q(1000.)), "all stable, wind from donor": dict(qcrit_array=Q(1000.), acc_lim=[0., 0.], gamma=-1.), "all stable, no spin loss": dict(qcrit_array=Q(1000.), acc_lim=[0., 0.], gamma=0.), "companion-boosted wind": dict(bwind=1e4), "boosted wind, no tides": dict(bwind=1e4, tflag=0),
     "alpha 3 + ion., no tides": dict(alpha1=[3., 3.], lambdaf=1., tflag=0), "all stable donor wind, no tides": dict(qcrit_array=Q(1000.), acc_lim=[0., 0.], gamma=-1., tflag=0), "convective tides / 100": dict(fprimc_array=[2 / 2100.] * 16)}
def stratum(n, lo, hi, g):
    a, b = lo**-1.35, hi**-1.35; m1 = (a + g.random(n) * (b - a))**(-1 / 1.35); return pd.DataFrame(dict(m1i=m1, m2i=g.uniform(.6, 1.3, n), Pi=np.exp(g.uniform(np.log(.5), np.log(1000), n)), ei=g.beta(1.6, 2.5, n), t=g.uniform(40 if lo > 3 else 300, 10000, n), wt=(a - b) / n))
def run(nm, kw, nh, nl, np_):
    g = np.random.default_rng(8); o = pd.concat([stratum(nh, 4, 8, g), stratum(nl, .95, 4, g)], ignore_index=True); o = o[o.m2i < o.m1i].reset_index(drop=True); t0 = time.time()
    T = InitialBinaryTable.InitialBinaries(m1=o.m1i.values, m2=o.m2i.values, porb=o.Pi.values * 365.25, ecc=o.ei.values, tphysf=o.t.values, kstar1=np.ones(len(o), int), kstar2=np.where(o.m2i > .7, 1, 0), metallicity=np.full(len(o), .014))
    r = Evolve.evolve(initialbinarytable=T, BSEDict=dict(kw), fill_in_defaults=True, nproc=np_); bpp, f = r[0], r[1].groupby("bin_num").tail(1).set_index("bin_num"); o["rlof"] = o.index.map(bpp[bpp.evol_type == 3].groupby("bin_num").size()).fillna(0); o["ce"] = o.index.map(bpp[bpp.evol_type == 7].groupby("bin_num").size()).fillna(0)
    o = o.join(f[["kstar_1", "kstar_2", "mass_1", "mass_2", "porb", "ecc", "sep"]]); o["P"] = o.porb / 365.25; o = o[o.kstar_1.between(10, 12) & (o.kstar_2 <= 1) & (o.sep > 0)]; os.makedirs("data/dynamics/cosmic/set", exist_ok=True); o.round(5).assign(run=nm).to_csv(f"data/dynamics/cosmic/set/{nm.replace(' ', '_').replace('/', 'over')}.csv.gz", index=False); show(nm, o, time.time() - t0)
def show(nm, o, dt=0):
    h, l = o[o.mass_1.between(.95, 1.2)], o[o.mass_1.between(.55, .8)]; q = lambda x: x[x.P.between(4, 30)]; w = lambda x: x.wt.sum(); e = lambda x: np.average(x.ecc, weights=x.wt) if len(x) else np.nan; H, L = q(h), q(l)
    print(f"{nm:32s} heavy {len(h):6d}, at 4-30 yr {len(H):5d}, mean e {e(H):.3f}, share e > 0.2 {(H.ecc > .2).mean() if len(H) else np.nan:.2f}, 1-4 yr {h.P.between(1, 4).sum():4d}, 30-100 yr {h.P.between(30, 100).sum():5d} | light at 4-30 yr {len(L):5d}, mean e {e(L):.3f} | heavy/light {w(H) / w(L) if len(L) else np.nan:.4f} (measured 0.10) | {dt:.0f} s", flush=True)
if __name__ == "__main__":
    nh, nl, np_ = map(int, sys.argv[1:4]); [run(k, S[k], nh, nl, np_) for k in (sys.argv[4:] or S)]
