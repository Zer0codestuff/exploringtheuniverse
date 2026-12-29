# How many comets hide among the asteroids of the main belt?

About a dozen or two objects in the asteroid belt are known to grow tails again and again, driven by buried ice. They matter because the belt may have supplied part of the Earth's water.
Many more could be active without showing it: near the Earth, some asteroids without any visible coma are pushed by forces that sunlight cannot explain ("dark comets",
[Seligman et al. 2023](https://arxiv.org/abs/2212.08115)). Escaping gas acts like a weak rocket, and the orbit records it even when no telescope sees the gas.

**If a hidden comet leaks from the same share of its surface as the known main-belt comet 238P/Read, and as much to one side, at most 1 in 6,000 asteroids of the outer belt (beyond 2.82 au, where ice should survive) is one, and at most 1 in 52,000 of the
whole belt (95 percent confidence).** If it leaks only the same few hundredths of a kg/s to one side as 238P, large asteroids hide it, and the outer-belt limit is a weak 1 in 28. We measured the sideways push on 195,239 main-belt asteroids
and found no convincing case: this is a limit, not a detection.

![Left: strength of the sideways force in the data and in sign-flipped data, with known objects. Right: upper limit on the share of asteroids that lose gas to one side.](figure1.png)

## What was already known

- Imaging surveys limit asteroids with a *visible* coma or tail: at most 22 to 33 per million down to 1 km ([Waszczak et al. 2013](https://arxiv.org/abs/1305.7176)); targeted searches in the outer belt found about 1 in 300 to 1 in 500
  (summarised by [Taylor et al. 2024](https://arxiv.org/abs/2407.01839)).
- The James Webb telescope measured 0.30 +/- 0.03 kg/s of water from 238P ([Kelley et al. 2023](https://doi.org/10.1038/s41586-023-06152-y)).
- The Gaia DR4 paper on small bodies ([arXiv:2612.04628](https://arxiv.org/abs/2612.04628)) states that a search for unexplained forces and dark comets needs a dedicated study, and does none.
- An unrefereed study ([Zenodo 25466873](https://zenodo.org/records/25466873)) fitted the same kind of force to 133,093 asteroids to detect the average Yarkovsky effect. It does not search for single objects or give limits on comets.
- **A smaller search of single objects came first.** B. Jordan ([Skydex](https://github.com/macrogrants/skydex/blob/main/findings/gaia-dr4-3d-icrs-binary-asteroids-phase-gr-yukawa.md), 22 December 2026) fitted all three forces with DR4 data alone to 7,302 orbits, among them 4,505 main-belt asteroids on eccentric orbits, and found no dark comet among the near-Earth asteroids and Mars crossers. It reports one unusual main-belt asteroid, (1104) Syringa, by the normal force: A3 = +5.1 x 10^-13 au/day^2 at 5.6 sigma. Our fit of the same object gives A3 = (4.8 +/- 1.1) x 10^-13 at 4.3 sigma, and a sideways force A2 of zero ((-0.1 +/- 0.3) x 10^-13), so it does not count in our limit on A2.
- R. Pinho ([Skydex](https://github.com/macrogrants/skydex/blob/main/findings/asteroid-area-to-mass-census-2026.md), 13 December 2026) tested the 642 asteroids for which JPL lists such a force, and V. Mathur ([Skydex](https://github.com/macrogrants/skydex/blob/main/findings/2010-lu108-dark-comet-candidate.md), 10 December 2026) proposed the near-Earth asteroid 2010 LU108 as a dark comet. Neither is a census of the main belt.

As of 29 December 2026 we also searched Skydex, Zenodo and GitHub. We found no earlier census of hidden outgassing in the whole main belt from orbits. New here: the individual search of 195,239 objects with Gaia and ground data together, its calibrated threshold, and the limits.

## Measured

For every asteroid one fit joins Gaia DR4 positions (2014 to 2020) with ground astrometry from 1995 to 2026. It includes the pull of 373 large asteroids and of all others that pass close, and three constant
forces that fall with the square of the solar distance: radial, sideways (A2) and normal. A2 is the sensitive one, because a sideways push changes the orbital period and the shift grows with time squared.

- 198,604 asteroids pass the quality cuts (at least 12 Gaia transits, noise factor below 3, enough ground positions, few rejected points), 195,239 of them in the main belt. The limits hold for these.
- 1,067 main-belt asteroids (0.5 percent, the same share in the outer belt) fail the cuts, and five of them have formal values above 6.5 sigma. We tested each one afterwards, and none is real. In (143473), (345022) and (405493) a single false Gaia transit makes the signal. (48718) passed about 90,000 km from Juno in January 2018, and (1764) passed very close to (445) Edna in October 2014; our census computes such close passes only approximately. A full integration from raw data gives 1.5 +/- 0.8 and 0.7 +/- 0.7 in place of -11.7 and 5.9.
- **Second stage, added on 29 December 2026: a strong push can remove itself from the search.** The first stage cuts outliers before it knows the force. We planted forces in real asteroids and sent them through the whole chain. Above 20 sigma many failed the quality cuts, above 80 sigma nearly all (table below).
  So we fitted again every asteroid that the first stage had cut (1,067) or could not join with its ground data (71; 31 of them have 12 or more Gaia transits), now with the force in the model before outliers are cut. With this stage all 2,425 planted forces above 20 sigma come back, at 98 to 102 percent of their size.
  In the real data one asteroid passes: (21839) with 8.7 sigma. It passed 31,000 km from (1952) in August 2020, which our census computes only approximately; the full integration from raw data gives 1.1 +/- 0.7. None of the 71 exceeds 3.5 sigma (`second_stage.csv`).
- One main-belt asteroid lies above 6.5 sigma: (401878) with 7.5. A single Gaia transit of August 2018 makes it: from raw data A2 is -2.4 +/- 0.7 with it and 0.6 +/- 0.7 without it. The rule that a candidate must survive the loss of any one Gaia visit
  was fixed beforehand, so it is rejected.
- The next largest value is 5.1 sigma. In data where the signs of whole Gaia visits and station seasons are flipped at random the largest is 5.3.
- The threshold was fixed on the flipped data of the first 5 percent of the sample.

**The method finds what it should, without being told.** Ranking all 198,604 asteroids by |A2| (units of 10^-13 au/day^2; near-Earth objects are in the ranking but not in the limits):

| Object | Rank | Sigma | This work | JPL | Raw-data check |
|---|---|---|---|---|---|
| (139359) 2001 ME1 | 1 | 9.2 | -2.305 +/- 0.252 | -2.400 +/- 0.190 | -2.714 +/- 0.097 |
| (17511) | 2 | 8.9 | 0.179 +/- 0.020 | 0.180 +/- 0.023 | 0.168 +/- 0.015 |
| (141531) | 4 | 7.5 | 0.222 +/- 0.030 | 0.240 +/- 0.038 | 0.251 +/- 0.032 |
| (152637) | 5 | 7.3 | -0.208 +/- 0.028 | -0.220 +/- 0.065 | -0.243 +/- 0.009 |
| (86667) | 6 | 7.1 | 0.102 +/- 0.014 | 0.130 +/- 0.020 | 0.118 +/- 0.015 |
| (86666) | 8 | 6.3 | -0.206 +/- 0.032 | -0.210 +/- 0.042 | -0.220 +/- 0.033 |
| (3200) Phaethon | 9 | 5.8 | -0.065 +/- 0.011 | -0.063 +/- 0.001 | -0.059 +/- 0.009 |

2001 ME1 was shown in 2026 to be a covertly active comet from images of a solar observatory ([arXiv:2601.00060](https://arxiv.org/abs/2601.00060)). The others drift because of sunlight (Yarkovsky effect), except Phaethon, which is known to be active.
(401878), rejected above, holds rank 3 and the near-Earth asteroid (141498) rank 7: 2002 EZ16 has no JPL value, but -0.142 +/- 0.020 is an ordinary Yarkovsky drift for its 0.7 km.
The last two lie below 6.5 sigma, so they would not have been called candidates; they count as controls because their values agree with JPL.

**A hidden mass would also show.** We removed known asteroids from the model and searched for sudden kicks. Above the detection threshold, Psyche (2.4 x 10^19 kg) is pointed to by 90 asteroids, Iris (1.5 x 10^19) by 22,
Hebe (1.2 x 10^19) by 9, Thisbe (0.9 x 10^19) by 6, but Camilla (1.2 x 10^19), in the thinly sampled outer belt, by 0. An unknown body heavier than Psyche, 2.5 percent of Ceres, would very likely not
have been missed out to about 3 au, and in the inner belt the limit is about 1.5 x 10^19 kg. Beyond 3 au Camilla shows that even 10^19 kg can hide.

## Inferred

| Assumed push | Detectable in, whole belt | Limit | Detectable in, outer belt (58,017) | Limit |
|---|---|---|---|---|
| like 238P, same active fraction of the surface | 154,800 | 1 in 52,000 | 18,000 | 1 in 6,000 |
| like 358P, same active fraction | 169,200 | 1 in 56,000 | 32,200 | 1 in 11,000 |
| like 238P, same gas production | 83,900 | 1 in 28,000 | 83 | 1 in 28 |

"Detectable in" is measured with planted forces that pass every step of the real search, not computed from the error bars (`completeness.csv`):

| True force (sigma) | 6 to 6.5 | 7 to 7.5 | 8 to 9 | 10 to 12 | 20 to 30 | 30 to 50 | 50 to 100 | above 100 |
|---|---|---|---|---|---|---|---|---|
| found by the first stage alone | 33% | 63% | 81% | 95% | 91% | 57% | 10% | 0% |
| found with the second stage | 33% | 63% | 81% | 95% | 99% | 100% | 100% | 100% |

The first version of this page took the share from the error bars and gave 1 in 6,600 and 1 in 38 for the outer belt; the other limits change by less than 3 percent. For the last row all 256 asteroids that carry the limit were tested one by one.
Real objects agree: of 36 asteroids with a force listed by JPL, this curve expects 4 to 10 above 6.5 sigma, and 5 are found. None of them is stronger than 10 sigma, so for the strongest forces only planted ones test the method.

- "Same active fraction" means that a larger asteroid loses gas in proportion to its surface, so the push falls as 1/diameter. "Same gas production" means the same kilograms per second on every body; then the push falls as 1/diameter^3 and large
  outer asteroids hide it easily. The forces of 238P and 358P are those of JPL, with the distance law of water ice.
- For the median asteroid (3.3 km) the search sees a gas loss to one side of 0.06 kg/s at 500 m/s. One kg/s to one side, averaged over 30 years, would be seen in 180,000 asteroids, 46,000 of them in the outer belt (limit 1 in 15,000).
- Only part of the gas pushes sideways. For 238P the JPL force corresponds to 0.03 to 0.05 kg/s near 2.4 au, about a tenth of the water that Webb measured.
- Ice near the surface that keeps leaking like that of 238P is therefore not common among asteroids of a few kilometres. The limit does not say how much ice is buried and quiet, so it does not measure the water content of the belt.

## Limits, and what could kill it

- Only a lasting sideways push counts. A comet with a spin axis in its orbital plane, or with gas leaving evenly, has little A2. The limits therefore apply to objects with a push like 238P and 358P, not to every icy body. Most known main-belt comets have no measured A2.
- A comet with a very irregular push could fail the noise cut in both stages. It would not be counted. The strongest known comet in the sample, 2001 ME1, passes the cut.
- Activity in short bursts is diluted over the 30 years. The search for single kicks covers this only for strong events.
- The sample is made of asteroids bright enough for Gaia, median 3.3 km. Known main-belt comets are mostly smaller than 1 to 2 km. If hidden comets exist only below that size, this census would hardly see them.
- Diameters come from infrared data or from brightness and a typical albedo; densities are assumed (1.7 g/cm3 beyond 2.7 au, 2.3 inside). A 30 percent error in diameter shifts the kg/s scale by a factor of about 2.
- Errors of ground astrometry leave a smooth false A2 that varies with the orbit, about 1 x 10^-14 au/day^2 (rms). The smallest push that counts here is 0.3 x 10^-12 au/day^2 for the median asteroid, 27 times larger, so the pattern does not
  change the census limit. It does forbid reading averages of A2 directly.
- (7121), (35353) and (10359) show short irregular shifts that no quality cut removes. They have no lasting force and look like satellites or irregular shapes. They are not counted as comets and were not followed up.
- **Independent check.** `verify.py` shares no code with the main fit. From raw public data it gives the last column of the table; for 20 random main-belt asteroids A2 scatters by 1.23 sigma (largest 3.0), and an artificial 10 sigma force comes back
  at 100 percent. For 2001 ME1 it differs from JPL by 3.2 of its own standard errors: the outgassing of a real comet does not follow our simple distance law, so that error is too small.

## Files

`verify.py` (about 10 minutes from raw data; `--table` recomputes ranking and limits in seconds), `census.csv.gz` (all 199,698 asteroids: forces, errors, flipped-data values), `second_stage.csv` (the 1,138 asteroids fitted again), `completeness.csv` (share of planted forces found), `check_targets.csv`, `perturbers.csv`.
