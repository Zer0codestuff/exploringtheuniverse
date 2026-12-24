"""Re-derives the numbers of this node (needs numpy, scipy, pandas, astropy, requests). Downloads: Gaia DR4 epoch images of the nine pairs and of four ordinary quasars (DataLink), 200 random quasars and the neighbours of the pairs (Gaia archive)."""
import os
os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"
import sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import io, time, requests, warnings, numpy as np, pandas as pd; warnings.simplefilter("ignore"); import gaia_images as G, limit as L, inject as I; BAD = []; H = G.HERE + "/"
def check(name, value, ref, tol): ok = abs(value - ref) <= tol; BAD.extend([] if ok else [name]); print(f"   {'ok ' if ok else 'NOT'} {name}: {float(value):.4g} (node: {ref:.4g}, tolerance {tol:.2g})", flush=True)
def adql(q):
    for k in range(8):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=300)
            if r.status_code == 200 and not r.text.lstrip().startswith("<"): return pd.read_csv(io.StringIO(r.text))
        except requests.RequestException: pass
        time.sleep(min(120, 5 * 2 ** k))
    raise RuntimeError("the Gaia archive does not answer")
P = pd.read_csv(H + "pairs.csv"); S = pd.read_csv(L.DATA + "spectroscopic_quasars.csv.gz"); W = pd.read_csv(L.DATA + "photometric_quasars_slice.csv"); J = pd.read_csv(L.DATA + "injected_pairs.csv"); K = pd.read_csv(L.DATA + "constant_pairs.csv"); yes = P.counted.str.startswith("yes")
print("1. HOW MANY PAIRS"); F = {}
for n in ("spectroscopic", "photometric"): d = pd.read_csv(L.DATA + n + "_flagged.csv").rename(columns=dict(f="fit_f", ipd_gof_harmonic_amplitude="amp")); F[n] = d[L.passes(d)]; check(f"{n}: objects with an odd shape", len(d), dict(spectroscopic=77, photometric=542)[n], 0); check(f"{n}: pairs that pass the rules", len(F[n]), dict(spectroscopic=12, photometric=3)[n], 0)
f = pd.concat(F.values()).set_index("source_id"); check("the same pairs as in pairs.csv", len(set(f.index) ^ set(P.source_id)), 0, 0); check("pairs counted", yes.sum(), 9, 0); check("spectroscopic pairs counted", (yes & (P["sample"] == "spectroscopic")).sum(), 6, 0); check("spectroscopic quasars", len(S), 174679, 0); check("of these with odd shape in the table", (S.amp > .5).sum(), 77, 1)
check("still pairs above 3.3 sigma motion, of 216", (K.motion_sigma > 3.3).sum(), 23, 0); check("largest motion of a still pair (sigma)", K.motion_sigma.max(), 9.7, .1)
Q = pd.read_csv(L.DATA + "known_pairs.csv"); check("known still pairs that pass the cuts of the photometric sample, of 8", (Q.in_quasar_table & (Q.motion < 3) & (Q.parallax < 4 * Q.parallax_error) & (Q.W1_W2 > .6) & Q.G_W1.between(2.4, 5.1)).sum(), 5, 0)
print("2. EFFICIENCY"); E = L.Efficiency(J); check("injected pairs inside the window", E.n, 363, 0); check("share recovered", E.mean, .78, .01)
print("3. OPTICAL DEPTH AND LIMIT"); [check(f"optical depth to z = {z}, all dark matter in points", L.tau(z), t, .001) for z, t in ((1, .0552), (2, .1662), (3, .2871))]
rg = np.random.default_rng(5); n = 800000; one = L.draw(np.full(10, 2.), np.full(10, 19.), 1, n, rg); check("the same from the random lenses, z = 2", one["w"][one["u"] < 1].sum(), .1662, .003); qs, qw = L.draw(S.z.values, S.G.values, len(S), n, rg), L.draw(W.z.values, W.G.values, 305338, n, rg)
X = lambda m, bias=True: (L.expected(qs, E, m, bias), L.expected(qw, E, m, bias)); m0 = 9.125; a, b = X(m0); a0, b0 = X(m0, False)
check("limit at 1.3e9 suns", L.limit(9, a, b), 5.9e-4, .2e-4); check("same, spectroscopic quasars only", L.limit(6, a), 7.2e-4, .3e-4); check("same, without magnification bias", L.limit(9, a0, b0), 1.43e-3, .06e-3); check("same, naked holes (5 pairs left)", L.limit(5, a, b) / .96, 3.9e-4, .15e-4); check("same, the two Magellanic pairs counted", L.limit(11, a, b), 6.9e-4, .3e-4); check("pairs expected for f = 1%", (a + .6 * b) * .01, 339, 15); check("limit on the mean density (suns per cubic Mpc)", L.limit(9, a, b) * L.RHO, 1.93e7, .08e7)
[check(f"limit at 10^{m} suns", L.limit(9, *X(m)), r, .06 * r) for m, r in ((8, 1.08e-2), (8.65, 1.09e-3), (9.62, 9.6e-4), (10, 3.3e-3))]
print("4. THE NINE PAIRS, FITTED AGAIN FROM GAIA'S IMAGES")
for r in P[yes].itertuples(): q = G.Src(G.read(r.source_id), G.T); g = q.fit(q.th); e = f.loc[r.source_id]; print(f"{r.name}: gain {g['pair']:.0f}, blur {g['blur']:.0f}, chi2 {g['rchi']:.2f}"); check("passes the rules", (g["pair"] > 150) & (g["pair"] - g["blur"] > 50) & (g["rchi"] < 2) & (60 <= g["sep"] <= 200) & (g["f"] > .2), 1, 0); check("separation (mas)", g["sep"], e.sep, 3); check("share of the fainter point", g["f"], e.fit_f, .02)
print("5. ARTIFICIAL PAIRS IN FOUR ORDINARY QUASARS (100 to 170 mas, share 0.3 to 0.5)"); g = J[J.G.between(18.6, 19.6)]; ids = g.source_id.drop_duplicates().iloc[[3, 9, 15, 21]]; k = J[J.D.between(100, 170) & (J.f > .3)]; print(f"   shipped table: {L.passes(k).sum()} of {len(k)} recovered"); hit = 0
for s in ids:
    d = G.read(s); q = G.Src(d, G.T)
    for _ in range(5):
        D, sh, pa = rg.uniform(100, 170), rg.uniform(.3, .5), rg.uniform(0, 2 * np.pi); z = G.Src(I.inject(d, q, D, sh, pa), G.T); o = z.fit(z.th); hit += (I.amplitude(z) > .5) & (o["pair"] > 150) & (o["pair"] - o["blur"] > 50) & (o["rchi"] < 2) & (60 <= o["sep"] <= 200) & (o["f"] > .2)
check("recovered of 20", hit, 20 * L.passes(k).mean(), 5)
print("6. GAIA ARCHIVE"); q = S.sample(200, random_state=3).set_index("source_id"); d = adql("select source_id, raw_g_mean_mag as g, ipd_gof_harmonic_amplitude as a from gaiadr4.all_source_astrometry where source_id in (%s)" % ",".join(map(str, q.index))).set_index("source_id"); q = q.loc[d.index]; check("random quasars found", len(d), 200, 0); check("largest difference in G", (d.g - q.G).abs().max(), 0, .011); check("largest difference in shape amplitude", (d.a - q.amp).abs().max(), 0, .011)
d = adql("select source_id, pmra, pmdec from gaiadr4.all_source_astrometry where source_id in (%s)" % ",".join(map(str, Q.source_id))).set_index("source_id"); k = adql("select source_id from gaiadr4.qso_candidates where source_id in (%s)" % ",".join(map(str, Q.source_id))); check("known pairs: largest difference in motion", (np.hypot(d.pmra, d.pmdec) - Q.set_index("source_id").motion).abs().max(), 0, .011); check("known pairs in the quasar table of Gaia", len(k), 7, 0)
C = 2 ** 35; near = []
for r in P.itertuples():
    d = adql(f"select source_id, ra, dec from gaiadr4.gaia_source where source_id between {r.source_id // C * C} and {r.source_id // C * C + C - 1}").set_index("source_id"); o = d.loc[r.source_id]; h = np.hypot((d.ra - o.ra) * np.cos(np.radians(o.dec)), d.dec - o.dec) * 3.6e6; near.append(((h > 0) & (h < 600)).sum())
near = np.array(near); check("counted pairs that DR4 lists as two sources", (near[yes] > 0).sum(), 0, 0); check("dropped pairs that DR4 lists as two sources", (near[~yes] > 0).sum(), 4, 0)
print("ALL CHECKS PASSED" if not BAD else f"FAILED: {BAD}"); sys.exit(bool(BAD))
