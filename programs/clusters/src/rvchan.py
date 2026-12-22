"""Velocity-scatter channel: black hole companions of member giants from the DR4 mean RV error alone (independent of astrometry, works in the core).
scatter = error * sqrt(n / 1.57); compared with stars of the same magnitude and colour class. Efficiency by simulated orbits sampled at n random epochs in 5.5 yr."""
import sys, numpy as np, pandas as pd
s = pd.read_parquet("data/clusters/stars.parquet"); r = np.random.default_rng(1)
q = s[s.mem & s.radial_velocity.notna() & (s.rv_nb_transits >= 5) & (s.phot_g_mean_mag < 15.5) & (s.drv.abs() < 100)].copy()
q["sc"] = q.radial_velocity_error * np.sqrt(q.rv_nb_transits / 1.57); q["b"] = np.round(q.phot_g_mean_mag * 4) / 4; q["hot"] = q.bp_rp < .9
q["med"] = q.groupby(["b", "hot"]).sc.transform("median"); q["x"] = q.sc / q.med; q["sig"] = np.sqrt(np.maximum(q.sc ** 2 - q.med ** 2, 0))
cut = (q.x > 4) & (q.sig > 15); print("stars", len(q), "above cut", cut.sum())
from fitlib import ecc_E
def eff(M2, P0, P1, n=4):
    E = np.zeros(len(q))
    for i, (nt, med) in enumerate(zip(q.rv_nb_transits.astype(int), q.med)):
        for _ in range(n):
            P = np.exp(r.uniform(np.log(P0), np.log(P1))); e = min(np.sqrt(r.uniform()), .95) if P > .1 else r.uniform(0, .5); si = np.sqrt(1 - r.uniform() ** 2); om = r.uniform(0, 2 * np.pi)
            K = 29.785 * M2 * si / (M2 + .8) ** (2 / 3) / P ** (1 / 3) / np.sqrt(1 - e * e); t = r.uniform(0, 5.5, nt) / P
            EE = np.array([ecc_E(2 * np.pi * u, e) for u in t]); nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(EE / 2), np.sqrt(1 - e) * np.cos(EE / 2)); v = K * np.cos(nu + om) + r.normal(0, med, nt)
            sc = 1.4826 * np.median(np.abs(v - np.median(v))) if False else np.std(v, ddof=1); E[i] += (sc / med > 4) & (np.sqrt(max(sc ** 2 - med ** 2, 0)) > 15)
    return E / n
if __name__ == "__main__":
    for M2 in (5, 10, 20):
        for P0, P1 in ((.03, .3), (.3, 1), (1, 3), (3, 10)):
            e = eff(M2, P0, P1, 2); print(M2, P0, P1, "sum eff %.0f" % e.sum(), "inside 0.5 rh %.0f" % e[q.rrh < .5].sum(), "95%% limit %.1e" % (3 / e.sum()))
    print(q[cut][["source_id", "cluster", "phot_g_mean_mag", "bp_rp", "rrh", "rv_nb_transits", "drv", "sc", "x", "ruwe", "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude", "phot_variable_best_class"]].sort_values("x").round(2).to_string())
