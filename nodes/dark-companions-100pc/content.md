# At most a few neutron stars on 5 to 20 year orbits around 450,000 Sun-like stars within 200 parsecs, nothing in the mass gap, and no hidden wide black holes

Gaia DR4 found black holes and neutron stars around ordinary stars, nearly all on orbits shorter than about 8 years. Is there a larger population farther out, where one orbit takes longer than the mission? DR4's own black hole
paper says that [nothing is known beyond about 3,000 days](https://arxiv.org/abs/2612.04279). I fitted the raw Gaia epochs of every accelerating star within 100 pc, of 4,570 candidates at 100 to 200 pc, and of 22,417 accelerating stars over the whole sky.

**Earlier work on the same stars.** Varun Mathur published several of the companions below before this census. HD 165353 ([arXiv](https://arxiv.org/abs/2612.27051), [Zenodo](https://doi.org/10.5281/zenodo.25082242), 11 December 2026) and TYC 9275-2251-1 ([Zenodo](https://doi.org/10.5281/zenodo.25104163), 11 December) came with full studies. Gaia DR4 4077255953522605824 ([note](https://doi.org/10.5281/zenodo.25343851)), 5267151117889973504 ([note](https://doi.org/10.5281/zenodo.25349711)) and HD 110314 ([note](https://doi.org/10.5281/zenodo.25363937)) followed on 17 December as short notes on the DR4 orbits, the first two marked "unconfirmed". This census found them independently and first called two of them new; that was wrong. As of 29 December 2026 we found no earlier report of TYC 9206-1945-1 on arXiv, Zenodo or Skydex.

**Correction of 2026-12-29: too few known binaries come back beyond 10 years.** Until now the completeness rested on planted companions only. I have now tested it with real binaries that were measured without Gaia ([table](#test-with-real-binaries)). At 4 to 10 years the census measures 28 of them, and planted copies predict 28.2. At 10 to 40 years it measures **3 where 6.2 are predicted**. So beyond 10 years my completeness was probably too high: the true one is 0.46 of it (95% range 0.16 to 0.91). The chance of so few is 2% for this range alone and about 6% for the three ranges I looked at. What changes:

| Quantity | Before | Now (95% range) |
|---|---|---|
| White dwarfs at 10 to 20 yr, hosts below 1.05 solar masses, per 1,000 stars and decade | 0.9 to 1.1 | 1.9 to 2.4 (0.3 to 8) |
| White dwarfs at 3 to 20 yr, same hosts | 1 star in 571 to 605 (451 to 854) | 1 star in about 490 (270 to 760) |
| Heavy companions at 5 to 20 yr, if one is a neutron star, per 100,000 | 0.45 (0.01 to 2.5) | 0.53 (0.01 to 3.3) |
| The same, if all four are | 1.8 (0.5 to 4.7) | 2.1 (0.5 to 6.0) |
| Mass gap, per 100,000 | below 1.4 | below 1.4 |

I also wrote that white dwarfs are rarer by a factor of about 3 beyond 10 years. **That is withdrawn: the data do not decide it.** The black hole limits do not change, because that test does not use the cut in question.

**Result 1. No unknown black hole on a wide orbit.** Fewer than 1 star in 280,000 (95% limit) has an unlisted companion of 3 to 30 solar masses on an orbit of 5 to 100 years.
Between 12 and 50 years, a range with no known case, the density per decade of period is at most about 30 times that of the known black holes. So wide orbits do not hide a dominant population, but the limit is **not in
conflict** with the known one: if it continued with its measured slope, I would expect 0.5 detections. Two public searches had found none before: [Mathur](https://doi.org/10.5281/zenodo.25103987) (11 December 2026) for 21,058 stars within 150 pc, and [R. Baig](https://skydex.org/gaia-dr4-acceleration-bh3-scale-null-audit) (20 December) among all accelerating stars of DR4 above 5 solar masses. New here is the rate from injected companions at 5 to 100 years.

**Result 2. Four dark companions of 1.3 to 1.5 solar masses among 452,782 Sun-like stars within 200 pc, on orbits of 5 to 20 years.** Three were listed before by Mathur: HD 165353 with a full study, two others as unconfirmed orbits. This census confirms these two with raw epochs, velocities and older positions. The fourth, TYC 9206-1945-1, is new as far as we know. White dwarfs can reach 1.37 solar masses, and none of the last three is above that with 95% confidence, so I call them **heavy dark companions, not neutron stars**.
If only HD 165353 is a neutron star, the rate is 0.53 per 100,000 stars (95% range 0.01 to 3.3); if all four are, 2.1 (0.5 to 6.0). "Dark" and the masses are measured; no pulse, X-ray or radio signal is known from any of them.

**Result 3. Nothing in the mass gap**: no companion of 2.3 to 5 solar masses at 5 to 20 years, fewer than 1.4 per 100,000 stars (95%). At 120 to 2,500 days [W. C. W. Fung](https://skydex.org/gaia-dr4-dormant-compact-lower-mass-gap) reported an empty gap from 2.5 to 6 solar masses on 20 December 2026.

**Result 4. About one Sun-like star in 490 has a white dwarf of 0.5 to 0.85 solar masses on an orbit of 3 to 20 years**, for stars below 1.05 solar masses (95% range 1 in 270 to 1 in 760). For hotter stars my test cannot tell white dwarfs from faint pairs of red dwarfs well enough, so I give only an upper limit there.

**Correction of 2026-12-23.** Earlier versions listed 14 dark companions of 0.85 to 1.2 solar masses at 100 to 200 pc and said that they have more eccentric orbits than ordinary white dwarfs. Most of them are not dark: they add light in the infrared, as a close pair of unequal red dwarfs, or a white dwarf with a red dwarf at its side, would. [Two to five remain](#a-better-test-for-light), and the claim about eccentricities is withdrawn. Results 1 to 3 do not change. A larger sample of 0.95 to 1.2 solar masses at shorter periods, cleaned with the new test, does show eccentric orbits ([node](../light-test-dark-companions-dr4/content.md)).

An earlier version of this census missed a quarter of the candidates at 100 to 200 pc, because the archive leaves the parallax or the orbit elements of many binaries empty. It wrongly concluded that nothing there exceeds 1.2 solar masses. See [the trap](#a-trap-in-the-archive) below.

![Number of dark companions expected and found at 100 to 200 pc, by mass.](figure1.png)

## Black holes

![Limits on black hole companions by orbital period, against the density of the known ones.](figure2.png)

| Orbital period | Within 100 pc: injected ones found | Limit per star | Whole sky: limit per star |
|---|---|---|---|
| 5 to 10 yr | 75% | 7.0e-5 | |
| 10 to 20 yr | 55% | 9.4e-5 | |
| 20 to 40 yr | 23% | 2.3e-4 | |
| 5 to 50 yr | 48% | 1.1e-4 | |
| 12 to 25 yr | | | 2.5e-6 |
| 25 to 50 yr | | | 6.9e-6 |
| 5 to 100 yr | 37% | 1.4e-4 | **3.5e-6** |

- **Test on a known case.** Gaia BH3, with the same code and only its raw epochs: 11.3 years and 34 solar masses (published: 12.0 and 33).
- **The known ones.** Among the same 45 million parent stars, DR4 lists 12 black holes at 100 to 2,000 days (2.0e-7 per star and decade of period) and 6 at 5 to 12 years (3.5e-7). They have full DR4 orbits, so they are not in my list of accelerating stars.
- **What it means for their birth.** About 15 stars above 20 solar masses form for every 1,000 Sun-like stars. So, apart from the listed cases, fewer than about 1 in 4,000 of them ends as a black hole with such a companion on such an orbit.
  This does not tell kicks, common envelopes and a lack of small companions at birth apart.

## Heavy companions out to 200 pc

I wrote the expected numbers down before I saw a mass at 100 to 200 pc: the counts of the first census within 100 pc times the ratio of the parent stars.

| Dark companion, 5 to 20 yr [solar masses] | Within 100 pc | Expected at 100 to 200 pc (95% range) | Found, first light test | Of these dark in the new test |
|---|---|---|---|---|
| 0.45 to 0.55 | 9 | 59 (27 to 112) | 64 | 30 to 35 |
| 0.55 to 0.70 | 32 | 191 (128 to 274) | 183 | 161 to 166 |
| 0.70 to 0.85 | 4 | 13 (2 to 48) | 17 | 11 |
| 0.85 to 1.20 | 0 | 5 to 20, from the masses of single white dwarfs | 14 | **2 to 4** |
| 1.20 to 1.40 | 1 | 7 (0.2 to 37) | **1** | 1 |
| 1.40 to 2.3 | 1 | 7 (0.2 to 37) | **2** | 2, see below |
| 2.3 to 5 | 0 | 0 to 1 | 0 | 0 |

(The counts within 100 pc include five white dwarfs that I added after the expectation was written. The table uses one simple host mass for all stars. It puts TYC 9275-2251-1 at 1.23 and HD 165353 at 1.48; with better host masses they have 1.18 and 1.40.)

- **The new test also adds stars.** It gives a chance of being dark to every measured companion, also to those that the first test had put aside. Summed over all of them, 86 to 127, 361 to 370, 17, 2 to 5, 1 to 2 and 0 to 1 are dark in the first six rows. The first two numbers are too high, because red dwarf pairs beside hot stars leak in (see [below](#a-better-test-for-light)).
- **The heavy ones were not missed.** Injected companions are recovered equally well (48 to 56%) from 0.45 to 2.3 solar masses. White dwarfs come out at 0.85 +/- 0.14 of the number that the final counts within 100 pc predict, so I count the second volume with a completeness of 0.85.
- **Stars without an orbit in DR4.** 384 more stars of this volume accelerate strongly but have no long orbit in DR4. I fitted them too: none has a dark companion that passes the cuts.
- **A check without my fits.** The DR4 orbits of 4 to 22 years at 100 to 200 pc with the pull of 1.2 solar masses beside a Sun-like star are the three stars below, two cool dwarfs with companions of about 1.1 that stay dark in the new test (668162083644287744, 3661038511182188288), and an evolved star (1952255707704390272), which the census leaves out.

**Does this fit the neutron stars on shorter orbits?** Yes. [Shariat et al. (2026)](https://arxiv.org/abs/2610.00454) corrected the 27 candidates of [Gaia DR3](https://arxiv.org/abs/2405.00089) for selection: 119 (+48, -33) per cubic kiloparsec at 100 to 1,600 days, and a number per day of period that falls as P^-0.75. They call the tail beyond 1,600 days unconstrained and list four options. With one to four neutron stars here:

| Tail beyond 1,600 days | Per 100,000 stars at 5 to 20 yr | Expected here (68%) | Chance of at most 1 | At least 4 |
|---|---|---|---|---|
| Same fall, P^-0.75 | 0.6 | 1.1 (0.5 to 2.4) | 0.63 | 0.11 |
| Flat | 1.2 | 2.2 (1.3 to 3.7) | 0.37 | 0.26 |
| Rising as P^0.5 | 2.0 | 3.7 (2.1 to 6.2) | 0.18 | 0.51 |
| Rising as P | 3.4 | 6.3 (3.6 to 10.6) | 0.06 | 0.77 |

If the three beside HD 165353 are white dwarfs, a steep rise is mildly disfavoured (6%). If they are neutron stars, all four tails are allowed. Their masses decide it.

**What it says about kicks.** Give every star of 8 to 20 solar masses a Sun-like companion on the most favourable orbit. With pulsar kicks for all (265 km/s in one dimension) I would find 4 such binaries here, so even one detection needs a quarter of all massive stars to have such a companion, which is far too many. If [10% of neutron stars get slow kicks, 6.5 km/s in the median](https://arxiv.org/abs/2610.04005), 0.2% are enough.
[Population synthesis](https://arxiv.org/abs/2611.23372) agrees in kind: kicks break most wide pairs, and only 5 to 6% of the surviving ones with a normal companion have orbits beyond 10 years. I found no published prediction for 5 to 20 years to compare the number with.

## The heavy companions one by one

| Star | Distance [pc] | Period [yr] | Eccentricity | Dark companion [solar masses] | Extra light in K [mag] | Reading |
|---|---|---|---|---|---|---|
| HD 165353 | 77 | 9.7 | 0.52 | 1.40 ([published](https://arxiv.org/abs/2612.20262): 1.43 +/- 0.04) | +0.02 +/- 0.03 | neutron star candidate, recovered here as a test |
| **TYC 9206-1945-1** | 194 | 9.8 (9.2 to 10.5) | 0.79 | **1.42 (1.27 to 1.57)** | -0.01 +/- 0.04 | heavy dark companion, 68% chance above 1.38 |
| **Gaia DR4 4077255953522605824** | 178 | 11.9 (10.7 to 13.2) | 0.84 | **1.36 (1.22 to 1.58)** | -0.11 +/- 0.06 | heavy dark companion, 43%; listed first by [Mathur](https://doi.org/10.5281/zenodo.25343851) (15.0 yr, 1.61) |
| **Gaia DR4 5267151117889973504** | 140 | 19 (17 to 21) | 0.42 | **1.33 (1.22 to 1.45)** | -0.02 +/- 0.05 | heavy dark companion, 20%; listed first by [Mathur](https://doi.org/10.5281/zenodo.25349711) (21.3 yr, 1.43) |
| HD 15249 | 75 | 40 | 0.50 | 1.37 to 1.42 | 0.00 +/- 0.04 | neutron star or heaviest white dwarf, outside the 5 to 20 years counted here ([own node](../hd15249-dark-companion/content.md)) |
| TYC 9275-2251-1 | 83 | 6.8 | 0.81 | 1.18 +/- 0.04 | -0.07 +/- 0.04 | heavy white dwarf, or a very light neutron star; published first by [Mathur](https://doi.org/10.5281/zenodo.25104163) (1.21, dark by velocities and light) |
| HD 110314 | 68 | 4.1 | 0.47 | 1.06 +/- 0.03 if dark | +0.05 +/- 0.03 | **undecided**: heavy white dwarf, or an ordinary one with a red dwarf. Known binary; [Mathur](https://doi.org/10.5281/zenodo.25363937) also leaves a close pair open |

**Why the heaviest are safe.** Extra light is measured against the 60 most similar quiet stars. The first six show none, and their pull alone says more. A red dwarf beside a white dwarf adds mass, but its own light holds the image back. So an ordinary white dwarf (up to 0.8 solar masses) cannot pull as hard as these six do, whatever red dwarf comes with it: the white dwarf must have at least 0.95 to 1.2. What stays possible is a heavy white dwarf of 0.95 to 1.15 with a red dwarf of 0.3 to 0.5, which adds only 0.04 to 0.08 mag.
HD 110314 pulls less. A white dwarf of 0.70 with a red dwarf of 0.40 solar masses would do the same and add 0.05 mag, which is what I see. I called it a heavy white dwarf before; that is not established.

**The three beside HD 165353** (95% ranges, flat prior on eccentricity). The orbits come from the raw positions, the Gaia velocities of single visits and positions from 1998 to 1999 (UCAC5) together.
- **The orbits are real.** Both eccentric stars passed periastron during the mission, and their velocities jump there: TYC 9206-1945-1 from -1 km/s until mid 2019 to -20 km/s in early 2020, 4077255953522605824 from -37 km/s in early 2019 to -13 km/s.
- **They are not ordinary white dwarfs made heavy by a poor fit.** I put companions of 0.6 and 1.0 solar masses with eccentricities up to 0.9 on the scans of these three stars. Before the quality cut up to 43% of them come out above 1.3 solar masses and eccentricity 0.8. After the cut, which all three stars pass, none of 298 does.
- **They are dark.** The light of the companion is consistent with zero, and below 16%, 12% and 33% of the total at 95%. Extra infrared light is not seen. No X-ray source is listed (eROSITA, ROSAT).
- **What could make them white dwarfs:** a lighter host. The host masses come from stellar models with solar metallicity: 1.18 +/- 0.09 (a subgiant), 0.89 +/- 0.04 and 0.60 +/- 0.05. For the second star Gaia's own spectral estimate is 1.07, which would raise the companion to 1.5. A spectrum of each host is the next step. The next periastra are near 2030.0 and 2031.3.

If all neutron stars got the kicks of [young pulsars](https://arxiv.org/abs/astro-ph/0504584) (265 km/s in one dimension), the most favourable orbit before the explosion would keep 0.05%, even if **every** such star had a Sun-like companion there. Real companion fractions are far smaller, so a
share of neutron stars must be born with small kicks. [The motions of DR4 binaries](https://arxiv.org/abs/2612.15890) say the same.

**Checks of the four within 100 pc.** All are darker than any single normal star or close pair of normal stars that could swing them: DR4 light ratios for the first, third and fourth are 0.000 +/- 0.02 or better. For HD 110314 the
[GAMS catalogue](https://gams-triage.org/) still allowed a close pair (52%); the best such pair pulls less than observed, would give about 7% of the light and make the star 0.1 mag brighter in K, twice the small excess that I measure. No X-ray or radio source is listed at any of them (eROSITA, ROSAT,
XMM, SUMSS, NVSS, RACS, VLASS, where these cover the position). HD 110314 shows almost no far-ultraviolet light, so a white dwarf there is cooler than about 10,000 K. Gaia's residual images cannot help, because the companions sit closer than 0.1 arcsec. The three orbits shorter than 10 years are in DR4.

## White dwarfs

| Companion of 0.50 to 0.85 solar masses | 3 to 5 yr | 5 to 10 yr | 10 to 20 yr | 3 to 20 yr |
|---|---|---|---|---|
| Hosts below 1.05 solar masses | 1.8 to 2.4 (+/- 0.6) | 3.0 to 3.2 (+/- 0.5) | 1.9 to 2.4 (0.3 to 8) | **1 star in about 490** (1 in 270 to 760) |
| Hosts above 1.05 (upper limits) | | | | 1 star in 115 to 137 |

Rates are per 1,000 Sun-like stars and per decade of period, within 100 pc. The two numbers come from two versions of the light test. The last two columns include the correction from real binaries, with the 95% range of both versions. The second row is not corrected, so its limits could be higher. An earlier version gave 1 in 385 for all hosts together. The new test gives 1 in 335 to 357 for the same stars, so the mean does not move much, but it hides the difference between the two rows.
A fourfold jump at 1.05 solar masses is not credible for white dwarfs. Beside hot stars the light of a red dwarf pair is too weak to see, and the supposed white dwarfs there have more eccentric orbits (mean 0.35) than those beside cooler stars (0.20).
Companions of 0.85 to 1.2 solar masses within 100 pc: 0 to 1 remain of 3.4. Whether ordinary white dwarfs get rarer beyond 10 years is open: a drop by a factor of 3 and no drop at all are both allowed.

## Test with real binaries

168 stars of this census are binaries of 2.5 to 100 years in the [SB9 catalogue](https://sb9.astro.ulb.ac.be/), which collects orbits from ground-based velocities. For 73 of them with a faint companion (below 0.6 of the star for a mean tilt) and 4 to 40 years I put the published orbit back on the star's own scans, nine times each, and ran the same fit and the same cuts.

| Period | Stars | Measured | Planted, noise as in the census | Planted into real data of quiet stars | Planted with the scatter of the binary itself |
|---|---|---|---|---|---|
| 4 to 10 yr | 44 | **28** | 28.2 +/- 2.5 | 28.9 +/- 2.6 | 28.3 +/- 2.1 |
| 10 to 40 yr | 29 | **3** | 6.2 +/- 1.5 | 7.6 +/- 1.5 | 4.9 +/- 1.2 |

- **The orbits are right.** Of the 44 of all 168 that count as measured, 39 have the SB9 period within 10%, and 38 of 39 below 10 years.
- **Where they are lost.** The general quality cuts agree (15 against 16.4 +/- 2.0 beyond 10 years). The loss is in the last cut, which asks that no orbit allowed by the data pulls less than 0.8 of the best one.
- **Why.** Not the noise: real data of quiet stars give the same as synthetic noise. But known binaries scatter 1.6 times more about their orbit than quiet stars do. With that scatter planted, 4.9 are expected instead of 6.2, so it explains part of the loss, and the rest is within chance (1.6 sigma). Light of the companion or a third star may cause the scatter; I did not find out which.
- **Is it the same for dark companions?** Probably, at least in part: companions with the pull and colour of a white dwarf also scatter more than planted ones (0.06 against 0.02 mas in the median). I apply the full correction to all of them.
- **Companions that shine are missed more often.** With more than 0.6 of the mass of the star, 10 are measured and 20.6 expected (4 to 30 years). Any ratio of dark to bright companions from this table would be too high, by up to a factor of 2. This page gives none.

`real_binaries.csv` lists all 168.

## A better test for light

The first test compared the K brightness of a star with that of a hidden red dwarf or an equal pair of them. It forgot two cases: **unequal pairs of red dwarfs, and a white dwarf with a red dwarf at its side**. Such a pair can pull like a heavy white dwarf and add only 0.02 to 0.1 mag. The new test predicts the light of four cases (nothing, one dwarf, two dwarfs of any masses, white dwarf plus dwarf) in eight bands from Gaia, 2MASS and AllWISE, given the measured pull, and compares with 40,000 quiet stars. I fixed it before I looked at the heavy companions.

| Companions of the first list, 3 to 30 yr [solar masses] | Stars | Extra light in K [mag] | Mean chance of being dark |
|---|---|---|---|
| 0.55 to 0.70 | 272 | +0.001 +/- 0.002, -0.020 +/- 0.004 | 0.89, 0.92 |
| 0.70 to 0.85 | 23 | +0.007 +/- 0.007, -0.004 +/- 0.018 | 0.52, 0.68 |
| 0.85 to 1.20 | 18 | **+0.050 +/- 0.015, +0.046 +/- 0.022** | **0.12, 0.25** |
| 1.20 to 2.3 | 4 | +0.047 +/- 0.015, -0.018 +/- 0.041 | 0.50, 1.00 |

The two values are the two versions of the test: with Gaia's metallicity and extinction, and with observed colours only. They disagree for the last row, where bright and evolved stars have few comparison stars. There I trust the direct comparison in the star table, and the pull, which no ordinary white dwarf with a red dwarf can reach.
**What the test cannot see:** red dwarfs below about 0.25 solar masses, and pairs of white dwarfs, which are dark.

## What could still change it

- The all-sky limit uses the chance that DR4 lists an accelerating star. I measured it on my own fits within 100 pc and applied it to fainter stars; it could be off by a factor of about 2.
- The black hole test needs a companion heavier than any pair of dwarfs can explain. A black hole of 3 to 5 solar masses passes it four times less often than one of 10 to 20.
- Giants whose companion might be a hidden pair of Sun-like stars stay undecided. A few exist; none requires a black hole.
- The correction beyond 10 years rests on 29 real binaries, 3 of them measured. Their companions pull less than white dwarfs do, so the true loss for white dwarfs and heavier companions could be smaller.
- Host masses come from brightness. An error of 10% changes the companion masses by about 7%.
- The sample within 100 pc had gaps: a heavy companion shifts the simple parallax, and HD 165353 itself first fell below the 10 mas cut. I added 2,107 such stars and later 185 binaries that lacked a fit quality value in the archive.
- At 100 to 200 pc the candidates come from the DR4 orbit list. All dark companions above 0.45 solar masses that I know within 100 pc have a DR4 orbit that passes the same rule, but only two of them are heavier than 0.85.
- Evolved stars are left out in both volumes. Two of them have heavy companions: Gaia DR4 3413293630635519744 (8.7 years, eccentricity 0.66, about 1.2 to 1.3 solar masses) and 1952255707704390272 (8 years, about 1.3 to 1.4). They are not counted.

## A trap in the archive

Two empty columns in Gaia DR4 hide binaries, and both had hit the first version of this census:
- **No parallax in `gaia_source`.** Of the 17,617 binaries that I had to add at 100 to 200 pc, 17,214 have none. They are stars with an acceleration solution or a poorly constrained orbit. `all_source_astrometry` and the `nss_*` tables have the parallax.
- **No Thiele-Innes elements.** The solution types `Orbital`, `OrbitalPoorlyConstrained` and `AstroSpectroSB1` leave them empty and give `semi_major_axis` instead.

Of 1,043 new candidates, 520 had no such elements, 441 no parallax, and 82 a single-star parallax on the wrong side of the distance limits. Among them were all three heavy companions.

`verify.py` refits eight stars from the public epochs, repeats the correction from `real_binaries.csv` (the planted fits themselves are listed there, not run again), counts the DR4 orbits again, repeats the light comparison of the named stars and recomputes every rate and limit in about 3 minutes. `orbits_200pc.csv` and `injections_200pc.csv.gz` hold the extension; the columns `p_dark_A` and `p_dark_B` are the results of the new light test, `dark` is the first one.
