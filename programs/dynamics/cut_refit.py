"""Goal K: own orbit fits (raw epochs) of the companions in the cut window, and of 15 ordinary ones as a control: companion mass, reduced chi2, jitter, orbit against DR4."""
import cut_md as C; from cut_md import *; from gdr4 import epochs, fit
d = pd.read_parquet(D + "open.parquet"); a = d[(d.m1 < .48) & (d.blue > -.1)]; c = a[(a.m2 > a.wl) & (a.m2 < .47)]; n = a[a.m2.between(*NOR)].sample(15, random_state=3); x = pd.concat([c.assign(k="cut"), n.assign(k="normal")]); epochs.fetch(x.source_id.tolist(), "EPOCH_ASTROMETRY"); R = []
for s in x.itertuples():
    b = epochs.load(s.source_id); r = fit.orbit_scan(b, pmin=.2, pmax=8., nper=1500); j = 0.
    for _ in range(3): j = np.sqrt(max(np.median(r["res"]**2) / .455 - np.median(b.s**2), 0)); r = fit.orbit_scan(b, pmin=.8 * r["P"], pmax=1.25 * r["P"], nper=200, jitter=j)
    m2 = float(comp((r["a"] / r["plx"])**3 / r["P"]**2, s.m1)); rng = np.random.default_rng(1); R.append((s.k, s.source_id, len(b), s.m1, s.m2, m2, s.Py, r["P"], s.eccentricity, r["e"], s.a0, r["a"], s.parallax, r["plx"], j, r["chi2"] / r["dof"])); print(s.k, s.source_id, f"n {len(b)} m1 {s.m1:.3f} | m2 DR4 {s.m2:.3f} own {m2:.3f} | P {s.Py:.3f} {r['P']:.3f} | e {s.eccentricity:.2f} {r['e']:.2f} | a {s.a0:.3f} {r['a']:.3f} | plx {s.parallax:.3f} {r['plx']:.3f} | jitter {j:.3f} chi2 {r['chi2'] / r['dof']:.2f}", flush=True)
pd.DataFrame(R, columns="kind source_id n m1 m2_dr4 m2_own P_dr4 P_own e_dr4 e_own a_dr4 a_own plx_dr4 plx_own jitter chi2".split()).to_csv(D + "refit.csv", index=False)
