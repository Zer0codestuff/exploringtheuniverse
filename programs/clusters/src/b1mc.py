"""B1: Monte Carlo of binary destruction, hardening and exchange by direct three-body integration (scat.py, checked by scatcheck.py).
Target star 0.8 Msun with a companion (uniform 0.1 to 0.8), log-uniform P from 20 d to 200 yr; stopped when a < 0.12 or > 500 au or after 800 encounters, e uniform 0 to 0.95. Perturbers: Kroupa mass function 0.1 to 5 Msun (young cluster) or 0.1 to 0.8 plus 15 percent white dwarfs of 0.6 (old), Maxwellian with one-dimensional dispersion sigma.
Every encounter with periastron < 2 a(1+e) is integrated. The state is a function of the exposure X = integral n dt [stars pc^-3 yr] at fixed sigma, so one run gives all densities and durations.
b1mc.py sigma mf nbin seed Xmax -> data/clusters/b1/<...>.parquet with one row per change of state"""
import sys, os, time, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import scat as S
PC = 206265.; KMS = 29.785; YR = 2 * np.pi   # AU, year in code units
def masses(r, mf):
    if mf == "old" and r.random() < .15: return .6
    hi = 5. if mf == "young" else .8
    while True:
        u = r.random(); m = .1 * (1 - u * (1 - (hi / .1) ** -.3)) ** (-1 / .3)      # slope 1.3, thinned to 2.3 above 0.5
        if m < .5 or r.random() < .5 / m: return m
def one(i, sig, mf, Xmax, r):
    P = np.exp(r.uniform(np.log(20 / 365.25), np.log(200))); m1 = .8; m2 = r.uniform(.1, .8); e = r.uniform(0, .95); a = ((m1 + m2) * P * P) ** (1 / 3); X = 0.; R = [(i, 0., a, e, m2, 0, P, m2)]; P0, m0 = P, m2; n = 0; s = np.sqrt(2) * sig / KMS; un = 0
    while X < Xmax and n < 800:
        # total rate for a mass-averaged envelope: proposal with v from the Maxwellian, b^2 v weighting by thinning
        p = 2 * a * (1 + e); mt = m1 + m2 + 5.; vv = np.abs(r.normal(0, s, 3)); v = np.sqrt((vv ** 2).sum()); vm = 5 * s; m3 = masses(r, mf); bv = p * p * v + 2 * (m1 + m2 + m3) * p / max(v, .02 * s); env = p * p * vm + 2 * mt * p / (.05 * s)
        rate = np.pi * env / PC ** 3 * YR * 1.; X += r.exponential() / rate              # pi b^2 v [AU^3 per code time] -> per (star/pc^3) per yr
        if r.random() > bv / env: continue
        if X > Xmax: break
        b = np.sqrt(r.random() * bv / v); o = S.safe(m1, m2, m3, a, min(e, .995), v, b, r.random(7)); n += 1; c = o[0]
        un += o[5] >= 149999
        if c == 4: continue
        if c == 0: a, e = o[1], o[2]
        elif c == 1: a, e, m2 = o[1], o[2], o[3]
        else: R.append((i, X, np.nan, np.nan, np.nan, c, P0, m0)); break
        R.append((i, X, a, e, m2, c, P0, m0))
        if a < .12 or a > 500: R.append((i, X, a, e, m2, 5, P0, m0)); break
    return R, n, un
if __name__ == "__main__":
    sig, mf, N, seed, Xm = float(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]); os.makedirs("data/clusters/b1", exist_ok=True); r = np.random.default_rng(seed); t = time.time(); L = []; tot = 0; un = 0
    for i in range(N):
        q, n, u = one(i, sig, mf, Xm, r); L += q; tot += n; un += u
        if i % 25 == 24: print(i + 1, "encounters", tot, "unfinished", un, f"{time.time()-t:.0f}s", flush=True); pd.DataFrame(L, columns=["i", "X", "a", "e", "m2", "code", "P0", "m20"]).assign(sig=sig, mf=mf, N=i + 1).to_parquet(f"data/clusters/b1/s{sig:g}_{mf}_{seed}.parquet")
