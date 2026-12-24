"""Goal F: what each recipe for the LAST mass transfer predicts for period against masses, compared with the measured masses of every pair.
Pair before the last transfer: giant of mass Mg (core Mc = the younger white dwarf) + older white dwarf Mo. Stable: the giant fills its lobe until the envelope is gone, so P follows from Mc alone (Rappaport et al. 1995; Tauris and Savonije 1999 give the same to 0.2 dex).
Energy balance: G Mg Menv / (lam R) = alpha (G Mc Mo / 2 af - G Mg Mo / 2 ai). Angular momentum: (Ji - Jf) / Ji = gamma Menv / (Mg + Mo).
Core mass gives the radius of the giant at contact: RGB (Rappaport), AGB from the core mass luminosity relation L = 59250 (Mc - 0.522) and R of Hurley et al. 2000."""
import sys, numpy as np, pandas as pd; D = "data/dynamics/dwd/"; RS = 1 / 215.03
rgb = lambda m: 5500 * m**4.5 / (1 + 4 * m**4) + .5
def agb(m, M): L = np.maximum(59250 * (m - .522), 1500.); return 1.125 * M**-.33 * (L**.4 + .383 * L**.76)
def radius(mc, Mg): return np.where(mc < .47, rgb(np.minimum(mc, .47)), agb(mc, Mg))
rl = lambda q: .49 * q**(2 / 3) / (.6 * q**(2 / 3) + np.log(1 + q**(1 / 3)))
def stable(mc, mo): a = radius(mc, mc + .02) * RS / rl(mc / mo); return a
def prog(mc): """progenitor mass of the younger one: core of a low-mass giant fits any 0.9 to 1.8 Msun star, CO core by the initial-final relation of Cummings et al. 2018"""; return np.where(mc < .47, np.nan, np.where(mc < .72, (mc - .489) / .08, (mc - .184) / .187))
def before(mc, mo, Mg): return radius(mc, Mg) * RS / rl(Mg / mo)
def alpha(mc, mo, Mg, al): ai = before(mc, mo, Mg); R = radius(mc, Mg) * RS; return mc * mo / 2 / (Mg * (Mg - mc) / (al * R) + Mg * mo / 2 / ai)
def gam(mc, mo, Mg, g):
    ai = before(mc, mo, Mg); M = Mg + mo; f = 1 - g * (Mg - mc) / M; f = np.where(f > 0, f, np.nan); return ai * f**2 * (Mg * mo)**2 / M * (mc + mo) / (mc * mo)**2
if __name__ == "__main__":
    np.set_printoptions(precision=3, suppress=True, linewidth=160); mc = np.array([.2, .25, .3, .35, .4, .45, .55, .6, .7]); print("core mass", mc)
    for mo in (.5, .65, .8):
        print(f"older star {mo}: stable a", stable(mc, mo))
        for Mg in (1.0, 1.5, 2.0): Mx = np.maximum(Mg, np.nan_to_num(prog(mc), nan=0)); print(f"   giant {Mg}: alpha*lam 0.25", alpha(mc, mo, Mx, .25), "| 1", alpha(mc, mo, Mx, 1.), "| 2", alpha(mc, mo, Mx, 2.), "\n      gamma 1.5", gam(mc, mo, Mx, 1.5), "| 1.75", gam(mc, mo, Mx, 1.75))
