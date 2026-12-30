"""AUDIT recount (own code, archive tables by TAP): white dwarfs beside red dwarfs of 0.30 to 0.48 suns with DR4 orbits of 0.3 to 5.5 years.
usage: audcut.py get | count"""
import sys, os, numpy as np, pandas as pd; sys.path.insert(0, "."); from gdr4 import tap
O = "data/lensing/audcut/"; os.makedirs(O, exist_ok=True)
Q = """select o.source_id, o.solution_type, o.period, o.period_error, o.eccentricity, o.semi_major_axis as sma, o.a_thiele_innes as a, o.b_thiele_innes as b, o.f_thiele_innes as f, o.g_thiele_innes as g, o.significance, o.gof,
o.parallax, o.parallax_error, o.ra, o.dec, o.pmra, o.pmdec, s.phot_g_mean_mag as gmag, s.phot_bp_mean_mag as bp, s.phot_rp_mean_mag as rp
from gaiadr4.nss_two_body_orbit as o join gaiadr4.gaia_source as s using (source_id) where o.period between 100 and 2050 and o.parallax > 2 and o.significance > 12 and s.phot_g_mean_mag + 5*log10(o.parallax) - 10 between 7.8 and 13.2 and o.source_id between {} and {}"""
def get():
    step = 2 ** 63 // 16
    for i in range(16):
        f = f"{O}o{i}.parquet"
        if os.path.exists(f): continue
        d = tap.tap_async(Q.format(i * step, (i + 1) * step - 1), verbose=False); d.to_parquet(f + ".tmp"); os.replace(f + ".tmp", f); print(i, len(d), flush=True)
def mann(k): x = k - 7.5; return 10 ** np.polynomial.polynomial.polyval(x, [-.642, -.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4])      # Mann et al. 2019, table 6
def comp(p, M):      # m / (m + M)^(2/3) = p, Newton
    m = np.full_like(M, .5)
    for _ in range(60): f = m / (m + M) ** (2 / 3) - p; m = np.clip(m - f / ((m + M) ** (-2 / 3) * (1 - 2 / 3 * m / (m + M))), 1e-3, 20)
    return m
def base():
    d = pd.concat([pd.read_parquet(f"{O}o{i}.parquet") for i in range(16)], ignore_index=True)
    for c in d.columns.difference(["source_id", "solution_type"]): d[c] = pd.to_numeric(d[c], errors="coerce").astype(float)
    print("rows", len(d), d.solution_type.value_counts().to_dict())
    A, B, F, G = (d[c].astype(float) for c in "abfg"); k = (A * A + B * B + F * F + G * G) / 2; m = A * G - B * F; d["a0"] = np.sqrt(k + np.sqrt(np.maximum((k - m) * (k + m), 0))).fillna(d.sma)
    both = d[d.a.notna() & d.sma.notna()]; print("elements against semi_major_axis, largest relative difference:", (both.a0 / both.sma - 1).abs().max() if len(both) else "never both")
    d["P"] = d.period / 365.25; d["pull"] = d.a0 / d.parallax / d.P ** (2 / 3); d["MG"] = d.gmag + 5 * np.log10(d.parallax) - 10
    return d[(d.parallax > 30 * d.parallax_error) & d.P.between(.3, 5.5) & (d.period_error < .05 * d.period) & d.MG.between(8.3, 12.6) & d.pull.between(.25, .95) & d.solution_type.isin(["Orbital", "AstroSpectroSB1"])]
def tm():
    d = base(); ids = d.source_id.unique(); print("strong pulls", len(ids)); R = []
    for i in range(0, len(ids), 1500): R.append(tap.tap_async("select n.source_id, n.angular_distance as dist, n.number_of_neighbours as nn, t.j_m, t.h_m, t.ks_m as k, t.ks_msigcom as ek, t.ph_qual as q from gaiadr3.tmass_psc_xsc_best_neighbour as n join gaiadr1.tmass_original_valid as t on t.designation = n.original_ext_source_id where n.source_id in (%s)" % ",".join(map(str, ids[i:i + 1500])), verbose=False)); print(i, len(R[-1]), flush=True)
    pd.concat(R).to_parquet(O + "tm.parquet")
def count(s=1., show=True):
    d = base(); t = pd.read_parquet(O + "tm.parquet"); t["source_id"] = t.source_id.astype("int64"); d = d.merge(t, on="source_id"); d["q"] = d.q.astype(str).str.replace("b'", "").str.strip("'"); d = d[(d.dist < 1) & d.q.str.startswith("AAA") & (d.ek < .06)].copy(); d["M"] = mann((d.k + 5 * np.log10(d.parallax) - 10).values) * s; d = d[d.M.between(.30, .48)].copy(); d["m2"] = comp(d.pull.values, d.M.values); d["S38"] = d.significance * .38 / (.38 + d.M) ** (2 / 3) / d.pull
    print("alternative rows per star:", d.groupby("source_id").size().value_counts().to_dict()); d = d.sort_values("solution_type").drop_duplicates("source_id"); return d
if __name__ == "__main__": globals()[sys.argv[1]]()
