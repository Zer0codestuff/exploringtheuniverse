"""Round 5 side goal: the leftover parallax offset against orbital period, 0.8 to 1.2 yr included. zpper.py
Three estimates per period bin: Z with ln s common to all periods, Z with ln s free, and the median ratio of the stars with parallax below 1 mas."""
import sys, inspect, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import zp as Q, zpnui as N
s = inspect.getsource(Q.load); assert "& ~d.yr.between(.8, 1.2) " in s and "(d.yr < 5)" in s; ns = dict(vars(Q)); exec(s.replace("& ~d.yr.between(.8, 1.2) ", "").replace("(d.yr < 5)", "(d.yr < 9)").replace("def load", "def load2"), ns)
BINS = [0, .15, .3, .4, .5, .6, .7, .8, .9, .96, 1.04, 1.1, 1.2, 1.4, 1.7, 2, 2.5, 3, 3.5, 4, 4.5, 5, 6, 9]
def fixed(x, ls, c, tau=.012, clip=3.):
    """Z alone, ln s and light factor given"""
    pl = (x.parallax - x.zp).values; y = x.r.values + np.log(x.parallax.values / pl) - ls + c * x.dim.values; w = 1 / np.hypot(x.rel.values, tau); Z = 0.; k = np.ones(len(x), bool)
    for _ in range(40): q = np.clip(1 - Z / pl, .3, None); J = -1 / (pl * q); u = y - np.log(q); k = abs(u * w) < clip; dz = (J * u * w * w)[k].sum() / (J * J * w * w)[k].sum(); Z += dz
    return 1000 * Z, 1000 / np.sqrt((J * J * w * w)[k].sum()), k.mean()
if __name__ == "__main__":
    d = ns["load2"](); g = d[(d.kind == "G") & (d.nueff < 1.5)].reset_index(drop=True); g["r"] = Q.real(g, False); base = g[~g.yr.between(.8, 1.2) & (g.yr < 5)].reset_index(drop=True); c0, _ = N.solve(base, [], True); print("all", len(base), "ln s, Z, light", np.round(c0, 4)); R = []
    for a, b in zip(BINS[:-1], BINS[1:]):
        x = g[g.yr.between(a, b)].reset_index(drop=True)
        if len(x) < 40: print(a, b, len(x)); continue
        z, e, k = fixed(x, c0[0], c0[2]); c, _ = N.solve(x, [], True); ee = N.err(x, [], True, 20); R.append((a, b, len(x), x.yr.median(), z, e, 1 - k, 1000 * c[1], 1000 * ee[1], c[0], ee[0], x.parallax.median(), x.semi_major_axis.median(), x.ra.median(), x.rK.median(), x.parallax_error.median(), x.MG.median(), x.dim.median(), x.eccentricity.median(), x.g.median()))
    R = pd.DataFrame(R, columns="P0 P1 n P Z eZ clip Zfree eZfree lns elns plx a0 ra rK eplx MG dim ecc G".split()); R.to_parquet("data/clusters/r5/zpper.parquet"); pd.set_option("display.width", 230); print(R.round(4).to_string()); g.to_parquet("data/clusters/r5/zpg.parquet")
