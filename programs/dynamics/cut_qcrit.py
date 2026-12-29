"""Published rule tested beside red dwarfs: Yamaguchi, El-Badry & Shahaf 2025 (2505.14786, empirical model) keep an orbit wide after the second swelling only if companion / donor > 0.38.
How many of the counted ORDINARY white dwarfs break it? Donor = initial mass from the white dwarf mass (Cummings et al. 2018, MIST; Kalirai et al. 2008), at least 0.95 Msun (age of the Galaxy). After-opening test."""
import pandas as pd, numpy as np
d = pd.read_csv("nodes/stars-cut-short-missing-at-1-au/companions.csv"); w, h = "companion_mass_if_dark", "red_dwarf_mass"
o = d[d.group.str.startswith("ordinary")]; print(d.group.value_counts().to_dict()); print(len(o), "ordinary; hosts median %.3f; white dwarfs median %.3f" % (o[h].median(), o[w].median()))
c18 = lambda m: np.where(m < .717, (m - .489) / .08, (m - .184) / .187); k08 = lambda m: (m - .394) / .109; g = np.random.default_rng(1)
for nm, f in (("Cummings 2018", c18), ("Kalirai 2008", k08)):
    for s, lab in ((0, "as measured"), (.03, "white dwarf masses 0.03 lower"), (.06, "0.06 lower")): Mi = np.maximum(f(o[w].values - s), .95); q = o[h].values / Mi; print(f"  {nm}, {lab}: companion/donor median {np.median(q):.2f}, below 0.38 in {(q < .38).sum()} of {len(o)}, below 0.30 in {(q < .30).sum()}, below 0.25 in {(q < .25).sum()}")
q = o[h] / .95; print("  even if every donor had only 0.95 Msun: below 0.38 in", (q < .38).sum())
