# Asteroid Polyhymnia is ordinary rock, not superheavy matter

(33) Polyhymnia, a main-belt asteroid 54 km wide, has a published density of 75 +/- 10 g/cm3, more than three times that of osmium.
Physicists took the number at face value: it was offered as evidence for stable superheavy elements around atomic number 164
([LaForge, Price and Rafelski 2023](https://doi.org/10.1140/epjp/s13360-023-04454-8)) and for a body made of degenerate dark matter
([2024](https://doi.org/10.1140/epjp/s13360-024-05174-3)).

**We weighed it with the asteroids it passed. Its mass is (0.27 +/- 0.20) x 10^18 kg, about 20 times less than the published 6.2 x 10^18 kg. The density is 3.3 +/- 2.5 g/cm3, below 9 at
2 sigma: normal for a stony asteroid.** The same measurement covers 66 asteroids with a published density above 8 g/cm3. None of them needs exotic matter:
all 66 agree with less than 4 g/cm3 within 2 sigma, although 15 are poorly measured. For three of the 66, (481), (491) and (665), the diameter has no published error and only the error of the mass is counted.

![Left: published and measured density of the 49 asteroids measured to better than 4 g/cm3. Right: mass of Polyhymnia from single test asteroids.](figure1.png)

## What was already known

The published value was doubted long ago, so this node does not claim to be the first to distrust it.

- [Carry (2012)](https://arxiv.org/abs/1203.4336), who compiled it from a 2010 planetary ephemeris, called such densities unrealistic himself.
- The planetary ephemeris EPM2021 fits a much smaller mass, (0.06 +/- 0.14) x 10^18 kg, from the pull on Mars and spacecraft.
- An unrefereed 2023 analysis of close approaches gave (1.03 +/- 0.40) x 10^18 kg.
- (675) Ludmilla (74 g/cm3 in 2012) was corrected to 4.0 +/- 1.9 g/cm3 in 2019, and most of the others have also been revised since.
- [Fuentes-Munoz et al. (2025)](https://doi.org/10.3847/1538-3881/ae0cc9), the largest set of asteroid masses from close encounters, measured 16 of the 66 bodies treated here: 15 have
  ordinary densities, and (235) Carolina 8.7 +/- 2.6 g/cm3 (ours: 5.1 +/- 2.1). It gives no measured mass for Polyhymnia, Atala, Mombasa or Ludmilla: the first three enter with a mass assumed from size and spectral class, Ludmilla with a starting value from JPL.
  De Sitter is not listed. Our solution leaves the masses of all 66 bodies free.
- [Rubin and Burbine (2026)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12913343/) argued against exotic matter from composition, without a new mass.

Still, the [SiMDA catalogue](https://astro.kretlow.de/simda/catalog/) (read on 22 December 2026) lists 75.32 +/- 9.72 g/cm3 as its only value for Polyhymnia, and 21 main-belt asteroids above 8 g/cm3.
New here: a direct measurement from deflected asteroids of the most extreme cases (Polyhymnia, Ludmilla, Atala, Mombasa, De Sitter), and of the whole list in one solution, checked on bodies of known
mass and with two independent codes. For the 16 bodies measured in 2025 this is a confirmation: the two sets agree with an rms difference of 1.0 standard errors.
As of 29 December 2026 we also searched Skydex, Zenodo and GitHub for Polyhymnia, very dense asteroids and asteroid masses from Gaia DR4: no earlier work weighs one of the 66 bodies. V. Mathur ([Skydex](https://github.com/macrogrants/skydex/blob/main/findings/gaia-dr4-thisbe-mass-too-high-no-new-binary-asteroids.md), 13 December 2026) used the same data
to weigh one of our test bodies, (88) Thisbe: GM = 0.576 +/- 0.018 km^3/s^2, or (8.6 +/- 0.3) x 10^18 kg, in agreement with our 8.8 +/- 0.1.

## Measured

An asteroid that passes a heavier one is deflected and then drifts away from its old orbit. Gaia DR4 (2014 to 2020) fixes today's orbits to a few hundred metres, and ground astrometry from 1995 to 2026
shows the drift. One solution of about 194,000 asteroids gives the masses of about 490 bodies together.

| Asteroid | Published density | Measured mass (10^18 kg) | Measured density | Raw-data check, mass |
|---|---|---|---|---|
| (33) Polyhymnia | 75 +/- 10 | 0.27 +/- 0.20 | 3.3 +/- 2.5 | 0.05 +/- 0.36 |
| (675) Ludmilla | 74 +/- 15 | 0.26 +/- 0.25 | 1.6 +/- 2.0 | -0.74 +/- 0.45 |
| (152) Atala | 48 +/- 13 | 0.37 +/- 0.34 | 3.4 +/- 3.1 | 1.00 +/- 0.63 |
| (1428) Mombasa | 43 +/- 14 | 0.01 +/- 0.28 | 0.1 +/- 3.4 | not run |
| (1686) De Sitter | 451 +/- 221 | -0.15 +/- 0.16 | -10 +/- 11 | 0.14 +/- 0.22 |
| (346) Hermentaria | 14.9 +/- 1.5 | 1.28 +/- 0.13 | 3.1 +/- 0.4 | not run |

- Polyhymnia: 1,469 test asteroids. (3994) carries 39 percent of the weight; leaving any single one out keeps the density between 2.9 and 3.7 g/cm3.
- 49 of the 66 densities are measured to better than 4 g/cm3. Their median is 2.2, and none exceeds 4 g/cm3 by 2 sigma.
- 37 published masses are too high by more than a factor of 2 (2 sigma limit) and by at least 5 of our standard errors. The full list is in `claims.csv`.

## Why the measurement can be trusted

- **Known masses.** 49 bodies with good masses from spacecraft, satellites or other work (SiMDA ranks A and B) are recovered with an rms deviation of 0.7 standard errors, except (88) Thisbe: 8.8 +/- 0.1 against 7.3 +/- 0.1 in SiMDA.
  Fuentes-Munoz et al. (2025) also find 8.8 for Thisbe, so the catalogue value looks too low; with it the rms is 1.4. Ceres and Vesta agree with
  the Dawn spacecraft to 0.1 percent.
- **Independent code.** `verify.py` shares no code with the main solution. It starts from the raw Gaia and Minor Planet Center data, uses its own integrator, and weighs one body from one test asteroid at a time.
  On 7 bodies of known mass its rms deviation is 1.12 standard errors, and the errors in the last column are enlarged by that factor.
- **Injection.** Adding the full effect of the published mass to the raw positions, before any outlier is rejected, gives it back: 98 percent for Polyhymnia, 97 to 103 percent for the other three,
  and 95 to 104 percent for all 54 claims of the 2012 list in the main code.
- **An error we made first.** An early version of the check gave Ludmilla a mass of -1.2 +/- 0.4. The cause was found: it used outdated masses for the other asteroids that the test asteroids met. With published
  current masses ([Fuentes-Munoz et al. 2025](https://doi.org/10.3847/1538-3881/ae0cc9)) the known bodies came out right and the bias shrank to 1.6 sigma.

## Inferred

- The extreme values were noise: small bodies pull the planets too weakly for an ephemeris fit, and only the high results looked remarkable.
- No asteroid on the list is evidence for superheavy elements or dark matter. This does not limit such matter elsewhere, or as a small part of an asteroid.

## Limits

- Polyhymnia is excluded from being ultradense, but its mass itself is only a 1.4 sigma measurement. The density uses a diameter of 53.7 km from infrared data; an occultation suggests 64 km, which would lower the density.
- 15 small bodies, for example (3176), (1337) and (642), remain poorly constrained, with errors of 4 to 21 g/cm3. Of the 21 bodies that SiMDA still lists above 8 g/cm3, the published mass is above our
  2 sigma limit for 10. The other 11 have large published errors and agree both with their entry and with ordinary rock.
- The weakest control is (21) Lutetia in the raw-data check: 1.42 +/- 0.10 against 1.70 from Rosetta. An error of this kind (0.3 x 10^18 kg) is 20 times too small to rescue the published Polyhymnia mass.
- Test asteroids with flybys closer than the integrator resolves (about 0.5 percent) are removed by a rule that uses only geometry.

## Files

`verify.py` (12 minutes from an empty cache, 1.2 GB of downloads), `claims.csv`, `test_asteroids.csv`, `mass_equations.npz` (combined normal equations), `check_targets.csv`, `perturbers.csv`.
