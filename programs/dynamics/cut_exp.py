"""Expected share of stripped (helium) white dwarfs beside red dwarfs, by period today: an open Monte Carlo.
Births: Salpeter M1 0.9 to 6, companion 0.30 to 0.60 weighted by the mass ratio law and the period law of Moe & Di Stefano 2017 (eqs. 9 to 23), constant star formation over 10 Gyr. Radii and lifetimes: MIST. Lobe: Eggleton.
A star that fills its lobe on the first giant branch leaves its core of that moment (core mass from the radius, Rappaport 1995 relation); on the second (asymptotic) branch a carbon-oxygen white dwarf.
Orbit after mass loss: a none = separation kept; b1 stable, matter leaves from the companion; b2 stable, matter leaves with the donor's own angular momentum (fast wind like); b3 stable, the giant fills its lobe until the end (period follows the core mass); c wind only: those that never touch widen, those that touch are lost; d any envelope loss shrinks the orbit by one factor s."""
import glob, re, sys, numpy as np, pandas as pd
HI = float(sys.argv[1]) if len(sys.argv) > 1 else .3; rng = np.random.default_rng(3); N = 6_000_000
def grid(z):
    f = glob.glob(f"data/planets/iso/x/*/*feh_{z}_afe_p0.0*.cmd")[0]; hd = [l for l in open(f) if l.startswith("# EEP")][0].split()[1:]; t = pd.read_csv(f, sep=r"\s+", comment="#", header=None, names=hd, usecols=["EEP", "log10_isochrone_age_yr", "initial_mass", "star_mass", "log_Teff", "log_L"]); t["R"] = 10**(.5 * t.log_L - 2 * (t.log_Teff - 3.7617)); R = []
    for a, g in t[t.log10_isochrone_age_yr > 7.7].groupby("log10_isochrone_age_yr"):
        r = g[g.EEP.between(454, 606)]; b = g[g.EEP.between(707, 1409)]; w = g[g.EEP > 1450]; h = g[g.EEP.between(631, 707)]
        if len(r) and len(b): R.append((r.initial_mass.max(), 10**(a - 9), r.R.max(), b.R.max(), b.R[b.EEP < 808].max(), w.star_mass.min() if len(w) else np.nan, r.log_L.max()))
    return np.array(sorted(R)).T
KEP = lambda a, m: (a**3 / m)**.5                      # years, au, solar masses
egg = lambda q: .49 * q**(2 / 3) / (.6 * q**(2 / 3) + np.log1p(q**(1 / 3)))      # q = donor / other
def births():
    m1 = (.9**-1.35 + rng.random(N) * (6**-1.35 - .9**-1.35))**(-1 / 1.35); m2 = .3 + HI * rng.random(N); lp = rng.uniform(.5, 5.5, N); L = np.log10(m1); q = m2 / m1; t = np.clip((L - np.log10(1.1)) / (np.log10(3.5 / 1.1)), 0, 1)
    f1, f27, f55 = .02 + .04 * L + .07 * L**2, .039 + .07 * L + .01 * L**2, .078 - .05 * L + .04 * L**2; al, D = .018, .7      # Moe & Di Stefano eqs. 20 to 23, companions with q > 0.3 per decade of period
    f = np.where(lp < 1, f1, np.where(lp < 2, f1 + (lp - 1) * (f27 - f1 - al * D), np.where(lp < 2.7 + D, f27 + al * (lp - 2.7), f27 + al * D + (lp - 2.7 - D) / (2.8 - D) * (f55 - f27 - al * D))))
    gs = .3 + t * (np.interp(lp, [1, 3, 5.5], [.2, .1, -.5]) - .3); gl = -.5 + t * (np.interp(lp, [1, 4.5, 5.5], [-.5, -1.2, -1.5]) + .5)      # slopes of the mass ratio law below and above 0.3
    n = (1 - .3**(gl + 1)) / (gl + 1); pq = np.where(q > .3, q**gl, .3**(gl - gs) * q**gs) / n; return m1, m2, 10**lp / 365.25, f * pq / m1
def run(z, R0, shrink=(1., .5, .25), verb=True):
    m1, m2, P, w = B; mm, age, Rr, Ra, Re, mw, Lt = grid(z); i = lambda y: np.interp(m1, mm, y); live = 10 - np.exp(np.interp(m1, mm, np.log(age))); w = w * np.clip(live, 0, None) / 10; rr, ra, wd = i(Rr), i(Ra), i(np.where(np.isfinite(mw), mw, np.nanmin(mw))); a = (P**2 * (m1 + m2))**(1 / 3); RL = a * egg(m1 / m2) * 215.03
    mc = np.linspace(.16, .47, 300); rc = R0 * mc**4.5 / (1 + 4 * mc**4) + .5; core = np.interp(RL, rc, mc); rgb = (RL < rr) & (RL > 8) & (m1 < 2.1); hot = (RL < rr) & (m1 >= 2.1); agb = (RL >= rr) & (RL < ra); tip = rgb & (RL > .93 * rr); m = np.where(rgb, core, np.where(agb, np.clip(wd - .06 * np.clip(np.log(ra / RL), 0, 1), .5, None), wd)); m[hot] = np.interp(m1[hot], [2.1, 3, 4, 6], [.33, .42, .56, .9]); ok = w > 0; f = {}
    f["a orbit kept"] = KEP(a, m + m2)
    qi, qf = m1 / m2, m / m2; f["b1 matter leaves from companion"] = np.where(rgb | hot | agb, KEP(a * (qi / qf)**2 * (1 + qi) / (1 + qf) * np.exp(2 * (qf - qi)), m + m2), KEP(a * (m1 + m2) / (m + m2), m + m2))
    f["b2 matter leaves from giant"] = KEP(a * (m1 + m2) / (m + m2), m + m2)
    f["b3 lobe filled to the end"] = np.where(rgb | hot | agb, KEP(np.where(rgb, RL, np.where(agb, RL, RL)) / 215.03 / egg(m / m2), m + m2), KEP(a * (m1 + m2) / (m + m2), m + m2))
    for s in shrink: f[f"d shrunk to {s} of wind orbit if touched"] = np.where(rgb | hot | agb, KEP(s * a * (m1 + m2) / (m + m2), m + m2), KEP(a * (m1 + m2) / (m + m2), m + m2))
    c = (m > .30) & (m < .47); n = (m > .52) & (m < .75); T = []
    for k, p in f.items():
        r = [];
        for lo, hi in BINS: b = (p > lo) & (p < hi) & ok; x, y = w[b & c].sum(), w[b & n].sum(); r.append(x / (x + y) if x + y > 0 else np.nan)
        T.append([z, k] + [round(v, 2) for v in r])
    x = f["b3 lobe filled to the end"]; return T
BINS = ((.3, 1), (1, 2), (2, 3), (3, 5.5))
if __name__ == "__main__":
    B = births(); T = run("p0.00", 5500.) + run("m0.50", 4400.); t = pd.DataFrame(T, columns=["feh", "model"] + [f"P {a}-{b} yr" for a, b in BINS]); t.to_csv("data/dynamics/cut/expected.csv", index=False); print(t.to_string())
    mm, age, Rr, Ra, Re, mw, Lt = grid("p0.00"); print("mass, first giant branch tip, second, white dwarf", [(m, round(np.interp(m, mm, Rr)), round(np.interp(m, mm, Ra)), round(float(np.interp(m, mm, mw)), 3)) for m in (1, 1.2, 1.5, 1.8, 2, 2.2, 2.5, 3)])
