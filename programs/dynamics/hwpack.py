"""Tables of nodes/heavy-white-dwarfs-eccentric-orbits"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import ids; D = "data/dynamics/vol/"; H = "data/dynamics/hw/"; N = "nodes/heavy-white-dwarfs-eccentric-orbits/"
a = pd.read_parquet(H + "final.parquet").assign(volume="200 to 350 pc"); b = pd.read_parquet(D + "final200.parquet").assign(volume="100 to 200 pc"); used = set(pd.read_parquet(D + "held_an.parquet").source_id) | set(pd.read_parquet(D + "held3_an.parquet").source_id)
d = ids.chk(pd.concat([a, b])); d = d[d.meas & (d.sg > 15) & d.P.between(4, 30)]; d["in_first_test"] = d.source_id.isin(used); c = dict(volume="volume", source_id="source_id", ra="ra", dec="dec", G="G", bp_rp="bp_rp", plxo="parallax", M1="M1", P="P", e="e", A="A", Amin="Amin", m2="M2_if_dark", yr="P_dr4", eccentricity="e_dr4", Ad="A_dr4", dGK="K_excess", fluxratio="fluxratio_dr4", pd="p_dark", dark="dark", in_first_test="in_first_test")
d[list(c)].rename(columns=c).round(4).to_csv(N + "orbits.csv.gz", index=False); print(len(d), d.dark.sum())
k = pd.read_parquet(D + "held3_an.parquet"); k[k.dark | (k.pd < .2)][["source_id", "solution_type", "P", "e", "m1", "m2", "significance", "pd", "dark"]].round(4).to_csv(N + "short_orbits_dr4.csv.gz", index=False)
o = []
for f, v in ((H + "mock.parquet", "200 to 350 pc"), (D + "dcmock200.parquet", "100 to 200 pc")):
    m = pd.read_parquet(f); m = m[m.P0.notna()]; m["found"] = (m.dl > 15) & (m.jit < .5) & (m.e < .93) & (m.red < 2) & (m.Amin / m.A > .8) & (m.A < 1.1); o.append(m[["M1", "M2", "P0", "e0", "plx", "G", "P", "e", "A", "found"]].assign(volume=v))
pd.concat(o).round(4).to_csv(N + "injections.csv.gz", index=False)
w = pd.read_parquet(H + "wd_weight.parquet"); p = pd.read_parquet(H + "pairs.parquet"); print(w.GaiaEDR3.dtype, w.GaiaEDR3.duplicated().sum(), p.GaiaEDR3.dtype)
w["GaiaEDR3"] = w.GaiaEDR3.astype("int64"); p["GaiaEDR3"] = p.GaiaEDR3.astype("int64"); w.rename(columns=dict(GaiaEDR3="edr3_id", self="dr4_id", Plx="parallax", pmRA="pmra", pmDE="pmdec", Gmag="G", TeffH="teff", MassH="mass")).round(dict(ra=7, dec=7, parallax=4, pmra=3, pmdec=3, G=3, teff=0, mass=3, weight=5)).to_csv(N + "white_dwarfs.csv.gz", index=False)
p.rename(columns=dict(GaiaEDR3="edr3_id", sid="companion_id", sep="sep_au", th="sep_arcsec", G2="G_companion", MG2="MG_companion"))[["edr3_id", "companion_id", "heavy", "sep_au", "sep_arcsec", "G_companion", "MG_companion"]].round(4).to_csv(N + "wide_pairs.csv.gz", index=False)
import os
o = []
for t, n in (("std", "observed e, tides"), ("notide", "observed e, no tides"), ("thermal", "thermal e, tides")):
    c = pd.read_csv(f"data/dynamics/cosmic/{t}.csv.gz"); c = c[c.mass_1.between(.5, 1.4) & (c.P.between(1, 300) | c.mass_1.between(.95, 1.2))]; o.append(c.rename(columns=dict(mass_1="m_wd", mass_2="m_star", ecc="e", wt="weight", rlof="overflow", ce="common_envelope", Pi="P_start", ei="e_start", m1i="m_start"))[["m_start", "m2i", "P_start", "e_start", "m_wd", "m_star", "P", "e", "overflow", "common_envelope", "weight"]].assign(run=n)); print(n, len(c))
pd.concat(o).round(4).to_csv(N + "tides.csv.gz", index=False)
