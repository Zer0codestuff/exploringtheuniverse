# Dark companions of Sun-like stars: no hidden population of wide black holes, and one or two neutron star candidates (1 to 30 per 100,000 stars) within 100 parsecs

Gaia DR4 found black holes and neutron stars around ordinary stars, nearly all on orbits shorter than about 8 years. Is there a larger population farther out, where one orbit takes longer than the mission? DR4's own black hole
paper says that [nothing is known beyond about 3,000 days](https://arxiv.org/abs/2612.04279). I fitted the raw Gaia epochs of every accelerating star within 100 pc, and of 22,417 accelerating stars over the whole sky.

**Result 1. No unknown black hole on a wide orbit.** Fewer than 1 star in 280,000 (95% limit) has an unlisted companion of 3 to 30 solar masses on an orbit of 5 to 100 years.
Between 12 and 50 years, a range with no known case, the density per decade of period is at most about 30 times that of the known black holes. So wide orbits do not hide a dominant population, but the limit is **not in
conflict** with the known one: if it continued with its measured slope, I would expect 0.5 detections.

**Result 2. One or two neutron stars per 57,413 Sun-like stars** at 5 to 50 years: HD 165353, already published, and possibly [HD 15249](../hd15249-dark-companion/content.md). That is 4 to 9 in 100,000 stars, with a 95% range of 1 to 30 in 100,000 for two. "Neutron star" is **inferred from the mass alone** (about 1.4 solar masses, no light); no pulse, X-ray or radio signal is known, and the heaviest white dwarfs reach the same mass.

**Result 3. Dark companions near the white dwarf mass limit have more eccentric orbits than ordinary white dwarfs** (mean 0.33 against 0.13 to 0.16; p = 0.003 with the rule set in advance), but the split is not clean.

![Left: limits on black hole companions against the known ones. Right: eccentricity against the mass of the dark companion.](figure1.png)

## Black holes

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

## Neutron stars

| Star | Distance [pc] | Period [yr] | Eccentricity | Dark companion [solar masses] | Reading |
|---|---|---|---|---|---|
| HD 165353 | 77 | 9.7 | 0.52 | 1.40 ([published](https://arxiv.org/abs/2612.20262): 1.43 +/- 0.04) | neutron star candidate, recovered here as a test |
| HD 15249 | 75 | 40 | 0.50 | 1.37 to 1.42 | neutron star or heaviest white dwarf |
| TYC 9275-2251-1 | 83 | 6.8 | 0.81 | 1.18 +/- 0.04 | heavy white dwarf, or a very light neutron star |
| HD 110314 | 68 | 4.1 | 0.47 | 1.06 +/- 0.03 | heavy white dwarf |

One or two neutron stars mean that 0.12% or 0.23% of all stars of 8 to 20 solar masses leave one beside a Sun-like star at 5 to 50 years (95% range for two: 0.03% to 0.8%). If all neutron stars got the kicks of
[young pulsars](https://arxiv.org/abs/astro-ph/0504584) (265 km/s in one dimension), the most favourable orbit before the explosion would keep 0.07%, even if **every** such star had a Sun-like companion there. Real companion fractions are far smaller, so a
share of neutron stars must be born with small kicks. [The motions of DR4 binaries](https://arxiv.org/abs/2612.15890) say the same.

**Checks of the four.** All darker than any normal star or close pair of normal stars that could swing them: DR4 light ratios for the first, third and fourth are 0.000 +/- 0.02 or better, and none shows extra infrared light. For HD 110314 the
[GAMS catalogue](https://gams-triage.org/) still allowed a close pair (52%); the best such pair pulls less than observed, would give about 7% of the light and make the star 0.1 mag brighter in K. Neither is seen. No X-ray or radio source is listed at any of them (eROSITA, ROSAT,
XMM, SUMSS, NVSS, RACS, VLASS, where these cover the position). HD 110314 shows almost no far-ultraviolet light, so its white dwarf is cooler than about 10,000 K. Gaia's residual images cannot help, because the companions sit closer than 0.1 arcsec. The three orbits shorter than 10 years are in DR4.

## White dwarfs

| Mass of the companion | 3 to 5 yr | 5 to 10 yr | 10 to 20 yr |
|---|---|---|---|
| 0.50 to 0.85 | 3.3 +/- 0.6 | 4.4 +/- 0.5 | 1.3 +/- 0.4 |
| 0.85 to 1.20 | 0.3 +/- 0.2 | 0.01 +/- 0.01 | 0.2 +/- 0.15 |

Rates are per 1,000 Sun-like stars and per decade of period. **About 1 Sun-like star in 420 has a white dwarf of 0.5 to 0.85 solar masses on an orbit of 3 to 20 years.** (1 in 515 above 0.55 solar masses, where red dwarfs are less likely to be mixed in.) Heavier ones are about 5% of the total. Beyond 10 years the white dwarfs become rarer than ordinary
companions by a factor of about 2 (p about 0.02). Such a gap is expected where giants no longer pull the companion in, but the evidence is only suggestive.

Dark and luminous companions were separated by brightness in K: a hidden red dwarf, or pair of them, adds 0.03 to 0.1 mag, a white dwarf nothing.

## Eccentricity and mass

**Companions near the white dwarf mass limit are more eccentric than ordinary white dwarfs.** In DR4 orbits at 100 to 250 pc, which I had not looked at before testing:

| Dark companion [solar masses] | Stars | Mean eccentricity | Share below 0.15 |
|---|---|---|---|
| 0.45 to 0.50 | 114 | 0.28 | 24% |
| 0.50 to 0.55 | 128 | 0.23 | 41% |
| **0.55 to 0.65** | 109 | **0.13** | **71%** |
| 0.65 to 0.80 | 28 | 0.16 | 50% |
| 0.80 to 0.95 | 15 | 0.34 | 20% |
| **0.95 to 2.0** | 19 | **0.33** | 16% |

The relation is not a steady rise with mass: below 0.55 solar masses the eccentricities go up again. Luminous companions have 0.28 to 0.36 at every mass, so faint red dwarfs among the "dark" ones explain this most simply. A real difference of the lightest white dwarfs is possible too.

| Comparison with 0.95 to 2.0 solar masses | Stars | p | p, same period | p, same period and host mass |
|---|---|---|---|---|
| 0.45 to 0.80 (rule written before the test) | 379, 19 | 0.003 | 0.004 | 0.02 |
| 0.55 to 0.80 (without the contaminated range, chosen afterwards) | 137, 19 | < 0.0002 | < 0.0002 | < 0.0002 |

So the orbital period does not cause the difference. The 100 pc sample had suggested the idea (54 and 3 stars, mean 0.23 and 0.60, p = 0.009) and is not independent evidence. About half of the heavy companions still have eccentricities below 0.3, so mass alone does not separate gentle mass loss from
sudden ejection. A trend was [reported before](https://arxiv.org/abs/2612.15890) for DR4 orbits; new are the matching, the contaminated range and the extension beyond the 5 years that Gaia covers.

## What could still change it

- The all-sky limit uses the chance that DR4 lists an accelerating star. I measured it on my own fits within 100 pc and applied it to fainter stars; it could be off by a factor of about 2.
- The black hole test needs a companion heavier than any pair of dwarfs can explain. A black hole of 3 to 5 solar masses passes it four times less often than one of 10 to 20.
- Giants whose companion might be a hidden pair of Sun-like stars stay undecided. A few exist; none requires a black hole.
- Host masses come from brightness. An error of 10% changes the companion masses by about 7%.
- The sample had a gap: a heavy companion shifts the simple parallax, and HD 165353 itself first fell below the 10 mas cut. I added 2,107 such stars.

`verify.py` refits five stars from the public epochs and recomputes every rate, limit and p-value in about 3 minutes.
