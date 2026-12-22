# How many comets hide among the asteroids of the main belt?

About a dozen or two objects in the asteroid belt are known to grow tails again and again, driven by buried ice. They matter because the belt may have supplied part of the Earth's water.
Many more could be active without showing it: near the Earth, some asteroids without any visible coma are pushed by forces that sunlight cannot explain ("dark comets",
[Seligman et al. 2023](https://arxiv.org/abs/2212.08115)). Escaping gas acts like a weak rocket, and the orbit records it even when no telescope sees the gas.

**We measured the sideways push on {{mb}} main-belt asteroids and found none above the threshold. At 95 percent confidence, at most 1 in {{pol}} asteroids of the outer belt (beyond 2.82 au, where ice should
survive) and 1 in {{pl}} of the whole belt is pushed like the known main-belt comet 238P/Read.** This is a limit, not a detection.
It assumes that a larger asteroid leaks in proportion to its surface. If every body leaked only the same few hundredths of a kg/s to one side as 238P, large asteroids would hide it, and the outer-belt limit would be a weak 1 in {{gol}}.

![Left: strength of the sideways force in the data and in sign-flipped data, with known objects. Right: upper limit on the share of asteroids that lose gas to one side.](figure1.png)

## What was already known

- Imaging surveys limit asteroids with a *visible* coma or tail: at most 22 to 33 per million down to 1 km ([Waszczak et al. 2013](https://arxiv.org/abs/1305.7176)); targeted searches in the outer belt found about 1 in 300 to 1 in 500
  (summarised by [Taylor et al. 2024](https://arxiv.org/abs/2407.01839)).
- The James Webb telescope measured 0.30 +/- 0.03 kg/s of water from 238P ([Kelley et al. 2023](https://doi.org/10.1038/s41586-023-06152-y)).
- The Gaia DR4 paper on small bodies ([arXiv:2612.04628](https://arxiv.org/abs/2612.04628)) states that a search for unexplained forces and dark comets needs a dedicated study, and does none.
- An unrefereed study ([Zenodo 25466873](https://zenodo.org/records/25466873)) fitted the same kind of force to 133,093 asteroids to detect the average Yarkovsky effect. It does not search for single objects or give limits on comets.

We found no earlier census of hidden outgassing in the main belt from orbits. New here: the individual search, its calibrated threshold, and the limits.

## Measured

For every asteroid one fit joins Gaia DR4 positions (2014 to 2020) with ground astrometry from 1995 to 2026. It includes the pull of 373 large asteroids and of all others that pass close, and three constant
forces that fall with the square of the solar distance: radial, sideways (A2) and normal. A2 is the sensitive one, because a sideways push changes the orbital period and the shift grows with time squared.

- {{good}} asteroids pass the quality cuts, {{mb}} of them in the main belt.
- Largest |A2| in the main belt: {{zmax}} sigma. In data where the signs of whole Gaia visits and station seasons are flipped at random: {{znull}} sigma. Candidates above 6.5 sigma: {{cand}}.
- The threshold was fixed on the flipped data of the first 5 percent of the sample.

**The method finds what it should, without being told.** Ranking all {{good}} asteroids by |A2| (units of 10^-13 au/day^2; near-Earth objects are in the ranking but not in the limits):

| Object | Rank | Sigma | This work | JPL | Raw-data check |
|---|---|---|---|---|---|
{{table}}

2001 ME1 was shown in 2026 to be a covertly active comet from images of a solar observatory ([arXiv:2601.00060](https://arxiv.org/abs/2601.00060)). The others drift because of sunlight (Yarkovsky effect), except Phaethon, which is known to be active.
The last two lie below 6.5 sigma, so they would not have been called candidates; they count as controls because their values agree with JPL.

**A hidden mass would also show.** We removed known asteroids from the model and searched for sudden kicks. Psyche (2.4 x 10^19 kg) is pointed to by {{h16}} asteroids above the detection threshold, Kalliope (7.8 x 10^18 kg) by {{h22}},
Eugenia (6 x 10^18 kg) by {{h45}}, Lutetia (1.6 x 10^18 kg) by {{h21}}. An unknown body on a belt orbit with more than about 10^19 kg, 1 percent of Ceres, would not have been missed.

## Inferred

| Assumed push | Detectable in, whole belt | Limit | Detectable in, outer belt ({{out}}) | Limit |
|---|---|---|---|---|
| like 238P, same active fraction of the surface | {{pn}} | 1 in {{pl}} | {{pon}} | 1 in {{pol}} |
| like 358P, same active fraction | {{qn}} | 1 in {{ql}} | {{qon}} | 1 in {{qol}} |
| like 238P, same gas production | {{gn}} | 1 in {{gl}} | {{gon}} | 1 in {{gol}} |

- "Same active fraction" means that a larger asteroid loses gas in proportion to its surface, so the push falls as 1/diameter. "Same gas production" means the same kilograms per second on every body; then the push falls as 1/diameter^3 and large
  outer asteroids hide it easily. The forces of 238P and 358P are those of JPL, with the distance law of water ice.
- For the median asteroid ({{Dmed}} km) the search sees a gas loss to one side of {{Qmed}} kg/s at 500 m/s. One kg/s to one side, averaged over 30 years, would be seen in {{n1}} asteroids, {{no1}} of them in the outer belt (limit 1 in {{lo1}}).
- Only part of the gas pushes sideways. For 238P the JPL force corresponds to 0.03 to 0.05 kg/s near 2.4 au, about a tenth of the water that Webb measured.
- Ice near the surface that keeps leaking like that of 238P is therefore not common among asteroids of a few kilometres. The limit does not say how much ice is buried and quiet, so it does not measure the water content of the belt.

## Limits, and what could kill it

- Only a lasting sideways push counts. A comet with a spin axis in its orbital plane, or with gas leaving evenly, has little A2. The limits therefore apply to objects with a push like 238P and 358P, not to every icy body. Most known main-belt comets have no measured A2.
- Activity in short bursts is diluted over the 30 years. The search for single kicks covers this only for strong events.
- The sample is made of asteroids bright enough for Gaia, median {{Dmed}} km. Known main-belt comets are mostly smaller than 1 to 2 km. If hidden comets exist only below that size, this census would hardly see them.
- Diameters come from infrared data or from brightness and a typical albedo; densities are assumed (1.7 g/cm3 beyond 2.7 au, 2.3 inside). A 30 percent error in diameter shifts the kg/s scale by a factor of about 2.
- The mean A2 is not exactly zero but varies slowly with the orbit, by up to 0.3 of the error of a single asteroid, because of errors in ground astrometry. This is too small to matter for a 6.5 sigma search, but it forbids reading averages directly.
- (7121), (35353) and (10359) show short irregular shifts that no quality cut removes. They have no lasting force and look like satellites or irregular shapes. They are not counted as comets and were not followed up.
- **Independent check.** `verify.py` shares no code with the main fit. From raw public data it gives the last column of the table; for 20 random main-belt asteroids A2 scatters by {{rrms}} sigma (largest {{rmax}}), and an artificial 10 sigma force comes back
  at {{inj}} percent. For 2001 ME1 it differs from JPL by {{me}} of its own standard errors: the outgassing of a real comet does not follow our simple distance law, so that error is too small.

## Files

`verify.py` (about 8 minutes from raw data; `--table` recomputes ranking and limits in seconds), `census.csv.gz` (all {{rows}} asteroids: forces, errors, flipped-data values), `check_targets.csv`, `perturbers.csv`.
