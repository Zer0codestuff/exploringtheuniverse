# A companion of about 15 Jupiter masses orbits both stars of an eclipsing binary

TIC 140659978 (Gaia DR4 4653000064764423040, G = 11.3, 192 pc) is a pair of stars that eclipse each other every 9.44 days. We found a third body around both of them in two independent data sets: Gaia sees the pair wobble on the sky, and TESS sees the eclipses arrive early and late. Each data set alone gives an orbit of about 1000 days. That the orbit is eccentric comes from the eclipse times: Gaia alone allows eccentricities from 0.02 to 0.90 (95%). Gaia alone puts the mass at 9 to 19 Jupiter masses (95%); TESS alone allows 10 to 91, and the two agree. We found no earlier claim of this companion as of 29 December 2026 (searched by all names and numbers: Zenodo, Skydex, arXiv, Flywheel), and it has no orbit in the Gaia DR4 catalogues.

![Eclipse times, period scans and masses](figure1.png)

*Left: primary eclipse times after removing a constant period; the curve is the three-body model fitted to TESS and Gaia together. Middle: period scans of the two data sets, each scaled to its own peak. Right: 68% and 95% regions of three separate fits.*

## Result

Joint fit of 196 eclipse times and 71 Gaia transits, with the full gravity of three bodies:

| Quantity | Value (68%) |
|---|---|
| Mass | 14.9 +- 2.0 Jupiter masses (95%: 11.1 to 19.7) |
| Period | 949 +- 9 days |
| Eccentricity | 0.69 +- 0.03 |
| Mean distance, closest approach | 2.27 au, 0.70 au |
| Inclination of the outer orbit | 93 +- 8 deg |
| Tilt between the two orbits | below 30 deg at 95% (median 15; consistent with 0) |

The mass lies near the 13 Jupiter mass limit for deuterium burning, with 83% of the probability above it. We therefore call it a companion, most likely a low-mass brown dwarf, and not a planet.

The tilt comes from the dynamics. Gaia gives the direction of the outer orbit on the sky, but nothing gives that of the inner one, so the angle between the two is set only by how the companion pulls the eclipses early and late.

## Why we believe it

- **Found without TESS timing.** The companion came out of a blind search of the raw Gaia epochs of 6178 eclipsing binaries within 300 pc. The orbit statistic is 29.9, with 15.7 and 15.2 in the two telescopes separately. Flipping the signs of whole visits gives a chance of 10^-5.4 for this star, or about 0.02 false detections this strong in the whole search.
- **How it was picked.** The blind search left 39 orbits that would lie below 85 Jupiter masses if dark. We timed the eclipses of the 34 with TESS data. This one was then singled out as the lightest with clean eclipses of its own; two lighter ones failed that.
- **TESS agrees.** A scan of the eclipse times from 50 to 4000 days peaks at 980 days. With starspot noise allowed to be correlated in time, the companion improves the log likelihood by 29.9. Forty simulations with spot noise alone gained at most 8.5. An independent second reduction of the eclipse times, with another method and no shared code, peaks at 972 days and reproduces the modelled shifts with a slope of 1.07 +- 0.10.
- **The companion is dark.** The eclipse times respond to its mass, the sky motion to its mass minus its light. The fitted eclipse shift is about 170 seconds from earliest to latest. On the same orbit, even a star of 0.1 solar masses would shift them by about 1050 seconds.
- **It is the right star.** TESS blends the target with a brighter, unrelated star 21 arcsec away (TIC 140659980). Gaia separates them: the target dims by 0.40 and 0.25 mag at the two eclipses, the neighbour by less than 0.02. A 2025 survey of TESS binaries [1] listed the same eclipses under the neighbour's name, with a weak 37 second timing signal at 407 days (2.8% chance), and suggested apsidal motion or activity. Our longer data set peaks at 980 days.
- **No visible contaminant.** Gaia's residual image shows no extra star, compared with nine similar stars.
- **The system can last.** Eight orbits drawn from the fit all survived a 20,000 year integration.

## What could still be wrong

- **The strong Gaia significance needs our calibration.** It removes offsets common to all stars and was built without this one. Without it, the raw epochs give a statistic of 16.4 and a 1.4% chance over all periods. If the period is limited to the range TESS allows (930 to 1100 days), none of 2000 flipped data sets reaches the raw signal.
- **The two orbits agree in period and mass, less decisively in phase.** With the companion's orbit shifted at random between the data sets, 1 of 40 trials fitted as well as the real one. We ran this test only on this system, but it was the best of 34 timed, so a chance match in phase is not excluded by this test alone.
- **TESS alone does not fix the mass well.** It gives 10 to 91 Jupiter masses at 95%, with a median of 21. The precise mass needs Gaia.
- **The stellar masses are estimates.** We assume 1.70 +- 0.15 solar masses in total, from colour and brightness. No spectra were used.

## How to test it

The binary's own velocity should swing by about 0.30 km/s (half the full range), mostly near the companion's closest approach, next due about 8 January 2028 (BTJD 4779, 68% range 4765 to 4790). That passage should also change the eclipse times abruptly. Both are fitted-model forecasts made on 2026-12-22.

## Context

Few substellar companions of binaries have both a true mass and a measured tilt. KIC 9028474 b has 10.5 Jupiter masses, eccentricity 0.18 and a tilt of 2.5 deg [2]. BEBOP-4 b has a minimum mass of 20.9 and eccentricity 0.43 [3]. A candidate around HD 97841, also from Gaia DR4 and eclipse times, was first published by Paliwal on 2 December 2026 with 9.4 Jupiter masses [6]; a later study gives 11.4, eccentricity 0.33 and a tilt of 5 deg [4]. On 3 December Paliwal also published TIC 401771671, an eclipsing pair with a companion of 11.8 Jupiter masses on a nearly coplanar orbit (3.8 deg) [8]. Several more circumbinary brown dwarf candidates from DR4 were posted after our node, on 25 to 28 December [7]. Of those whose eccentricity is given here, this companion has the most eccentric orbit. It passes the stars at 0.70 au, about seven times their separation of 0.10 au.

## Method

Gaia transits were reduced to along-scan positions and fitted with a five-parameter motion plus an orbit. Eclipses were timed one by one in 42 TESS sectors. The three-body model includes light travel time and the companion's pull on the binary; the posterior comes from 64 chains of 6000 steps, whose halves agree. `verify.py` repeats the main fits from the tables in `data/` in under a minute; `verify.py --raw` also downloads the raw Gaia epochs.

## References

1. Timing of 152 TESS eclipsing binaries: arXiv:2503.20900
2. KIC 9028474 b: arXiv:2611.41553
3. BEBOP-4 b: arXiv:2510.25329
4. HD 97841 candidate: doi:10.5281/zenodo.25161714
5. Gaia DR4 epoch astrometry and photometry (ESA/DPAC); TESS light curves from MAST
6. Paliwal 2026, HD 97841: doi:10.5281/zenodo.24764961
7. Cao and Mitra 2026: doi:10.5281/zenodo.25638336 and doi:10.5281/zenodo.25727003
8. Paliwal 2026, three circumbinary candidates: doi:10.5281/zenodo.24772896
