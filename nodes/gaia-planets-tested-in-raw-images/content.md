# Raw images clear 241 Gaia planets of being pairs of stars, and correct Gaia's planet probabilities

Gaia DR4 lists 7260 stars whose light traces a small orbit, as a planet would make it [1]. Two similar stars in orbit can do the same: their light nearly balances, and the common centre of light moves very little. Gaia judges this risk from the brightness of the star alone. We used a direct test: a pair stretches Gaia's image along the line that joins the two stars, and that line turns with the orbit.

Marquart proposed this use of the images before us [4]. Two of our 241 planets were vetted by others earlier: HIP 64443 b was confirmed with CORALIE velocities by Sharma on 11 December 2026 ([Skydex](https://skydex.org/hip-64443-b)), and Kronander excluded a pair of stars for LP 655-48 (GJ 10655) with images and spectra on 16 December ([Skydex](https://skydex.org/lp-655-48-gaia-dr4-cold-giant)). Others studied single stars of our list before us without excluding a pair of stars by images or spectra: HD 221231 (Rolland, 10 December, [Zenodo](https://doi.org/10.5281/zenodo.25074452)), HD 108572 (Semedo, 14 and 18 December, [Zenodo](https://doi.org/10.5281/zenodo.25358432)) and GJ 3702 (Ozturk, 16 December, [Zenodo](https://doi.org/10.5281/zenodo.25069328)). For the other 239 we found no earlier test against pairs as of 29 December 2026 (searched by star number and name: Zenodo, Skydex; by topic: arXiv, Flywheel).

![Calibration and planets](figure1.png)

*Left: share of pairs measured in the images against the share that Gaia's published probabilities imply. Right: companions below 13 Jupiter masses that pass the tests, 478 in all.*

## Result

- **Few likely planets are pairs of stars.** Among the 2306 candidates with a published planet probability above 0.5, pairs are **0.9%** (95% range 0.3 to 1.8). Gaia's probabilities imply 11%.
- **241 planets are validated here, 239 of them for the first time as far as we know.** For each one the chance of a stellar pair is below 1%, the orbit is found again by our own search, the period is safe, and the mass stays below 13 Jupiter masses at 2 sigma. Masses run from 0.34 to 11.2 Jupiter masses, periods from 330 to 2506 days; 14 lie within 25 pc and 19 orbit stars below 0.3 solar masses. All were already published as Gaia candidates; what is new is the test.
- **The stars move as predicted.** Gaia's velocities were not used for these orbits. Stacked over 258 planets not known before, they show 0.93 (0.81 to 1.05) of the predicted motion. None of 1000 runs with shifted orbital phases comes close (ln likelihood ratio 14.7 against at most 7.1).

## Corrected probabilities

The column to correct is `lowmass_candidate_hrd_proba`, the published probability p that the companion is dark (below 80 Jupiter masses). The images give

ln(odds of dark) = 1.70 + 1.40 ln(p / (1 - p))

| Published p | Pairs implied | Pairs measured (95%) |
|---|---|---|
| 0.20 to 0.35 | 74% | 52% (46 to 58) |
| 0.35 to 0.50 | 55% | 22% (17 to 27) |
| 0.50 to 0.60 | 46% | 10% (6 to 15) |
| 0.60 to 0.90 | 26% | 2.2% (0.8 to 4.4) |
| 0.90 to 0.99 | 5% | 0.9% (0 to 3.4) |

A likely reason: brightness alone ignores the size of the wobble. Two stars must be finely matched to make their light move by less than 1/80 of their separation. For published p of 0.35 to 0.9, pairs are 1.8% below that size and 21% above it, while Gaia implies 40% for both.

`exoplanet_candidate_hrd_proba` also asks for a mass below 20 Jupiter masses, so one minus this number is not a pair share. A stricter list by the Gaia team, the gold sample [2], holds up: of its 678 stars that are candidates here, pairs are 0.5% (0 to 1.7).

## What else could each planet be?

| Scenario | Test | Expected among the 241 |
|---|---|---|
| Two similar stars | image width along the orbit, any mass ratio, three laws of light | 0.04 |
| No orbit at all | visits sign-flipped or moved to other scan phases, 97,800 runs each on 489 stars | below 0.01 |
| Wrong period | orbit put back on shuffled noise and searched again | 1.9 (more than 25% off) |
| Slow pull of a wide star | Gaia neighbours within 60 arcsec, Washington Double Star catalogue, free acceleration in the fit | none above 10% of the wobble |
| Close pair plus a third body | velocity scatter, static image width | flagged stars removed |
| Starspots | 5% spot at the edge of the star | at most 9% of the wobble |
| Unrelated star behind | fixed light gives no periodic motion; static width above 5 sigma removed | not counted separately |
| Faint star on a face-on orbit | excluded: astrometry sees the whole orbit, whatever its tilt | none |

If the planet's own signal is left in the shuffled data, 2 to 3 false orbits would be expected among the 489. That null is too strict, so it is an upper limit.

Our orbits use the same Gaia measurements as the catalogue. Finding a period again is therefore no independent proof of it. The velocities are, for the group and for 15 stars one by one: all 15 agree within 2 sigma.

## Checks of the image test

- Controls: tracks turned by 90 degrees, shifted orbits and quiet stars on the same tracks give 0.0 to 0.2% pairs.
- 1155 artificial pairs in real image windows: 1076 found, 78 undecided, 1 called single. Above 85 mas separation this test fails, so a different one, the misfit of a single-star image, is used there.
- Spectra by others [1, 3]: all 10 double-lined stars that the images decide are pairs. Of 25 stars called planet host or single, 22 are single here. The three exceptions are HD 132406, a star whose lines vary according to [3], and Gaia DR4 1462767459023424512.
- **HD 132406 is a false alarm of ours.** It hosts a planet known from velocities. Its signal rests on one visit; with single visits left out it falls to 1.5 sigma. Of the 12 pairs among likely planets only 4 survive this stricter error, so single pair verdicts there need spectra. Bright stars are not worse as a class.
- Line broadening, with neither images nor astrometry: two stars on these orbits would widen the lines from 8.7 to about 12.7 km/s. For 975 likely planets the width is 8.7, which gives 2.4% pairs (0.5 to 4.9).
- Without any model of a pair: the second light of likely planets is 0.004 +- 0.006 of what pairs would show.
- Known planets with long periods: 35 of 37 agree within 25%.
- **A later independent test of the periods.** Baacke compared Gaia orbits with the motion since Hipparcos (1991) on 29 December 2026 ([Zenodo](https://doi.org/10.5281/zenodo.25754779)). Of our 241 planets 34 are in that table. For 32 nothing conflicts. **HD 123689** (1658 days) and **HD 118448** (1229 days) conflict at more than 3 sigma: a second companion, or a wrong period. For HD 123689 a joint fit rejects periods within 25% of the published one. This fits our estimate of about two wrong periods. The same author finds evidence for a second companion at Gaia DR4 5053432480088544640 and 1054163580654597760, both among our 241 ([Zenodo](https://doi.org/10.5281/zenodo.25721739)).

## Nearest planets validated here

| Star | Distance (pc) | Star mass | Planet mass (Jupiter) | Period (d) |
|---|---|---|---|---|
| GJ 10655 | 9.7 | 0.09 | 0.49 +- 0.08 | 1114 |
| GJ 3631 | 13.9 | 0.16 | 0.98 +- 0.07 | 1016 |
| GJ 13115 | 14.2 | 0.20 | 1.02 +- 0.16 | 436 |
| GJ 12714 B | 16.1 | 0.13 | 0.54 +- 0.07 | 1119 |
| GJ 12961 | 17.0 | 0.16 | 0.77 +- 0.07 | 1147 |
| GJ 12664 | 17.5 | 0.16 | 0.34 +- 0.06 | 527 |
| tau1 Hya B | 18.1 | 0.89 | 3.65 +- 0.90 | 485 |

The images of the six M dwarfs were first tested in our [node on M dwarfs](../giants-around-smallest-stars/content.md).

## Limits

- The images decide 1433 of the 7260 candidates. "Undecided" says nothing against a planet.
- Periods beyond 1500 days are soft: a wrong period in 15% of trials up to 2000 days and 34% above. A planet whose own trials gave a wrong period more than once in 20 is in the table with a note and is not among the 241. Of the 241, 66 have periods beyond 1500 days.
- For most planets a companion of unusual light cannot be excluded by the image alone. For 13 planets the mass is below 13 Jupiter masses whatever the light.
- Several cuts were added after the first look (static width, opposite width, velocity scatter, period safety). They only remove planets.
- The velocity stack over all orbits, before cuts on period, eccentricity and scatter, gave 0.81 +- 0.07.
- The smoothing in the broadening test was narrowed after artificial pairs came back too low. The first choice gave 0.4% pairs, less than the value quoted.

## Data and code

`data/planets.csv` lists the 478 planets with chances per scenario and notes. `data/candidates.csv.gz` holds all 7260 candidates with verdicts and measurements. `verify.py` rebuilds the numbers from these tables; `verify.py --raw` downloads the image windows of four stars and measures them again. False-orbit and wrong-period rates, line-width ratios and companion pulls enter as results of longer runs.

## References

1. Gaia Collaboration, Sozzetti et al. 2026, arXiv:2612.15775
2. Gaia Collaboration, Segransan et al. 2026, arXiv:2612.06171
3. Stefansson et al. 2025, arXiv:2410.05654
4. Marquart 2026, arXiv:2612.32202, found close pairs in the same images for stars brighter than G = 13 and proposed the use for planet hosts
