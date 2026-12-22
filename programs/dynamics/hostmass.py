"""Host mass from MIST isochrones: Gaia G, BP-RP, 2MASS J, Ks, orbit parallax, metallicity and extinction priors. host(...) -> weighted samples of the present mass"""
import glob, numpy as np, pandas as pd
def grid():
    o = []
    for z in ("m0.25", "p0.00", "p0.25"):
        f = glob.glob(f"data/clusters/iso/MIST*/*feh_{z}_*cmd")[0]; h = [l for l in open(f) if l.startswith("# EEP")][0].split()[1:]; d = pd.read_csv(f, sep=r"\s+", comment="#", header=None, names=h, usecols=["EEP", "log10_isochrone_age_yr", "initial_mass", "star_mass", "log_Teff", "log_g", "Gaia_G_EDR3", "Gaia_BP_EDR3", "Gaia_RP_EDR3", "2MASS_J", "2MASS_Ks"]); d = d[d.EEP.between(202, 605) & d.log10_isochrone_age_yr.between(8.5, 10.13)].copy(); d["feh"] = float(z.replace("m", "-").replace("p", "")); d["dm"] = d.groupby("log10_isochrone_age_yr").initial_mass.diff().clip(0).fillna(0); o.append(d)
    d = pd.concat(o); d["w"] = d.dm * d.initial_mass**-2.35 * 10**d.log10_isochrone_age_yr; return d[d.w > 0]
T = None
def host(G, bprp, J, K, plx, feh, sfeh=.12, av=(0, .4), teff=None, steff=100, sm=.03):
    global T
    if T is None: T = grid()
    mu = 5 * np.log10(100 / plx); L = []
    for a in np.linspace(*av, 17): x = ((T.Gaia_G_EDR3 + mu + .86 * a - G) / sm)**2 + ((T.Gaia_BP_EDR3 - T.Gaia_RP_EDR3 + .43 * a - bprp) / .02)**2 + ((T["2MASS_J"] + mu + .29 * a - J) / .035)**2 + ((T["2MASS_Ks"] + mu + .118 * a - K) / .035)**2 + ((T.feh - feh) / sfeh)**2 + (0 if teff is None else ((10**T.log_Teff - teff) / steff)**2); L.append(-.5 * x.values + np.log(T.w.values))
    L = np.array(L); p = np.exp(L - L.max()); w = p.sum(0); i = np.random.default_rng(0).choice(len(T), 20000, p=w / w.sum()); s = T.iloc[i]; A = (p.sum(1) * np.linspace(*av, 17)).sum() / p.sum(); return s.star_mass.values, dict(mass=np.percentile(s.star_mass, [2.5, 16, 50, 84, 97.5]).round(3), age=np.percentile(10**s.log10_isochrone_age_yr / 1e9, [16, 50, 84]).round(1), teff=np.median(10**s.log_Teff).round(0), logg=round(float(s.log_g.median()), 2), Av=round(float(A), 2), chi2=round(float(-2 * (L - np.log(T.w.values)).max()), 1))
if __name__ == "__main__":
    for n, k in (("4077255953522605824", dict(G=11.610, bprp=.924, J=10.419, K=10.045, plx=5.627)), ("5219699838168437504", dict(G=9.828, bprp=.792, J=8.839, K=8.465, plx=5.167)), ("HD 165353 (control)", None)):
        if k:
            for fe in (-.25, 0., .2): print(n, "[Fe/H]", fe, host(**k, feh=fe)[1])
