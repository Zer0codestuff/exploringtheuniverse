"""Goal G: how many white dwarfs of my sample should have had a white dwarf partner just before their star died, for one living Sun-like star that has one now.
Stars are born at a constant rate for T Gyr; the first mass transfer is the same for both groups, so its efficiency cancels. R = (pairs with both stars dead / white dwarfs of the sample) / (pairs with one dead / living hosts of 0.8 to 1.25 Msun)."""
import numpy as np
LM = np.log(np.array([.8, .9, 1.0, 1.1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 6, 8])); LT = np.log(np.array([22., 15., 11., 8.0, 5.4, 3.0, 1.35, .75, .46, .20, .115, .078, .043])); life = lambda m: np.exp(np.interp(np.log(m), LM, LT, left=np.log(60)))      # Gyr to the end of the giant phase, solar composition
def run(T=10., tc=1.2, slope=2.3, qp=0., fexp=.5, N=4_000_000, seed=1, wide=.35, close=.35, host=(.8, 1.25), Smax=99., out=False):
    """tc: oldest cooling age in the sample; qp: mass ratio law q^qp; fexp: binary frequency grows as M^fexp; close: share of stars of 1 Msun with a companion closer than about 150 AU (hides the first white dwarf behind the living star); Smax: the first transfer is survived only below this m1/m2"""
    g = np.random.default_rng(seed); u = g.random(N); a, b = .5**(1 - slope), 8.**(1 - slope); m1 = (a + u * (b - a))**(1 / (1 - slope)); age = g.random(N) * T; q = (.1**(qp + 1) + g.random(N) * (1 - .1**(qp + 1)))**(1 / (qp + 1)); m2 = q * m1; t1, t2 = life(m1), life(m2)
    fb = np.minimum(m1**fexp, 2.5); w = fb * .06      # one factor of ten in separation, share of primaries
    dead1, dead2 = age > t1, age > t2; ms2 = age < .9 * t2; ms1 = age < .9 * t1; H = lambda m: (m > host[0]) & (m < host[1])
    S = m1 / m2 < Smax
    par = (w * (dead1 & ms2 & H(m2) & S)).sum(); hosts = (ms1 & H(m1)).sum() + (np.minimum(close * fb, .9) * (ms2 & dead1 & H(m2))).sum()      # light of a pair is that of its primary; a second star counts when its primary is dead; wide pairs neglected
    child = (w * (dead2 & (age - t2 < tc) & S)).sum(); fc = np.minimum(close * fb, .9); wd = (dead1 & (age - t1 < tc)).astype(float) * (1 - fc) + fc * (dead2 & (age - t2 < tc)); wd = wd.sum()
    if out: k = dead2 & (age - t2 < tc) & S; return m1[k], m2[k], w[k], m1[dead1 & ms2 & H(m2) & S], m2[dead1 & ms2 & H(m2) & S]
    return (child / wd) / (par / hosts), child / wd / .06, par / hosts / .06
if __name__ == "__main__":
    B = dict(); print("base", np.round(run(), 3))
    for k, v in (("T", 8.), ("T", 12.), ("tc", .5), ("tc", 3.), ("slope", 2.), ("slope", 2.6), ("qp", -.5), ("qp", 1.), ("fexp", 0.), ("fexp", 1.), ("close", .2), ("close", .45), ("Smax", 2.), ("Smax", 1.5)): print(k, v, np.round(run(**{k: v}), 3))
    for h in ((.8, .95), (.95, 1.1), (1.1, 1.25), (1.25, 1.5)): print("hosts", h, np.round(run(host=h), 3), "Smax 2:", np.round(run(host=h, Smax=2.), 3))
