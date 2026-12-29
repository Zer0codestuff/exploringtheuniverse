# Asteroid positions of the ATLAS survey look as if the motion of their reference stars was never applied

An asteroid's position is measured against the stars in the same image. Stars move, so their catalogue places have to be carried forward to the night of the image. For the ATLAS survey, one of the main asteroid search
programmes, the published positions behave as if this step were missing: as if every star still stood where Gaia saw it in mid 2015.

**About 95 percent (0.88 to 1.01, depending on the method) of the star motion is missing in the ATLAS positions labelled Gaia DR2. The error is a smooth pattern on the sky that reaches about 0.1 arcsec in 2024 to 2026 and grows by about
0.005 to 0.01 arcsec every year. The effect on published orbits is small.** At the ATLAS weights we consider realistic, predictions for objects on JPL's impact risk list, for known close approaches and published non-gravitational accelerations stay within one sigma, with one harmless exception (13 km in a passage at 7 million km). The best-known orbits themselves do move by more than their formal errors in some cases. The size is measured. The cause is our inference from the pattern: the survey has not confirmed it, and we have not seen its software.

![Left: years of star motion missing, by survey and year. Middle: ATLAS offsets of 2024 to 2026 along right ascension, with the offsets expected from unmoved stars (no fit). Right: scatter of ATLAS season means before and after the correction.](figure1.png)

## What was already known

- Star catalogues without proper motions bias asteroid positions. [Farnocchia et al. 2015](https://arxiv.org/abs/1407.8317) and [Eggl et al. 2020](https://arxiv.org/abs/1909.04558) published correction tables for the older catalogues, including Gaia DR1.
  Gaia DR2 is the reference of the present table, so positions labelled Gaia DR2 get no correction.
- The ATLAS system paper ([Tonry et al. 2018a](https://arxiv.org/abs/1802.00879)) expected "negligible systematic error in the positions" with Gaia. The ATLAS star catalogue ([Tonry et al. 2018b](https://arxiv.org/abs/1809.09157)) lists the places for 2015.5
  and the proper motions in separate columns, so everything needed for the step is at hand.
- **The mean offset has been seen before.** A public table of station errors made for comet 3I/ATLAS ([Castle639/3i-station-sigmas](https://github.com/Castle639/3i-station-sigmas), October 2026) states that the ATLAS units carry +0.04 to +0.06 arcsec
  in both coordinates and adds: "No cause is named."

In our searches (arXiv, web, conference pages as far as they are indexed) we found no source for the cause, the growth with time, the pattern on the sky, or a correction. Conference abstracts are poorly covered by such searches. As of 29 December 2026 we also searched Skydex, Zenodo and GitHub and found no other work on it.

## Measured

The test compares the reported positions with the orbit of each asteroid and asks which share k of the star motion since the catalogue date is missing: k = 1 means the stars were never moved, k = 0 that the motions were applied.
The star motions are averages of Gaia DR3 stars in each part of the sky. Errors come from resampling whole asteroids.

| Positions (star catalogue named by the station) | JPL orbits, 40 asteroids (verify.py) | JPL orbits, 60 other asteroids, separate code | Gaia DR4 orbits, 8,370 asteroids |
|---|---|---|---|
| ATLAS, Gaia DR2 | 0.96 +/- 0.02 | 1.01 +/- 0.02 | 0.88 to 0.95 (star brightness assumed) |
| Catalina, Gaia DR2 | 0.04 +/- 0.04 | 0.10 +/- 0.04 | 0.03 |
| Pan-STARRS, Gaia EDR3 | 0.03 +/- 0.03 | 0.03 +/- 0.03 | 0.02 to 0.07 |
| Catalina, UCAC4 (2013 to 2017) | 0.90 +/- 0.06 | | 0.87 to 0.97 |

- **It is there on the same nights and not in other surveys.** The difference between ATLAS and another survey for the same asteroid within one day does not depend on the orbit: ATLAS minus Pan-STARRS gives k = 0.89 +/- 0.02,
  ATLAS minus Catalina 0.80 +/- 0.02, Catalina minus Pan-STARRS 0.07 +/- 0.02, one ATLAS telescope minus another -0.04 +/- 0.03.
- **It starts at the catalogue date.** With the date left free, the error vanishes at 2015.2 +/- 0.3 (ATLAS minus Pan-STARRS), 2015.0 +/- 0.2 (Gaia orbits) and 2014.1 +/- 0.5 (JPL orbits). The catalogue date is 2015.5.
- **The mean offset follows without any fit.** In declination the ATLAS telescope T05 is off by +39, +48 and +60 mas around 2020.5, 2023.7 and 2025.6. Unmoved stars give +32, +50 and +61. The other three telescopes agree as well as that.
- **It keeps growing.** No half year since the change to Gaia DR2 is free of it, up to 2026.
- **The correction works.** The scatter of ATLAS season means in right ascension was 49, 60 and 74 mas in 2018-21, 2021-24 and 2024-27. After the correction it is 38, 39 and 42 mas. The same correction makes Catalina and Pan-STARRS worse, as it should.

**Other stations.** The Space Surveillance Telescope (P07, label Gaia DR2) lacks about 20 years of star motion in 2021 and 23 in 2026, as if its stars stood at their places of about the year 2000. The Purple Mountain station (D29, label UCAC4) lacked 14 to 19 years
until 2020 and is clean in 2021. Positions labelled Gaia DR1, which has no motions for most stars, show the known error (as reported: ZTF 1.08, ATLAS 1.15, Catalina 1.05). The public table of Eggl et al. removes a bit less than half of it for these three.
The Rubin Observatory (X05) is clean: 0.05 +/- 0.01.

## What it does to orbits: little

ATLAS positions are single measurements with a scatter of 0.1 to 0.2 arcsec, and orbit programmes give them a low weight. JPL's weights for ATLAS are not public as far as we know, so we computed every shift for three values: 1.0, 0.5 and 0.25 arcsec.

The table gives the shift caused by the correction, in units of the stated error, from our own orbit fits.

| Sample | With affected positions | ATLAS weight 1.0 arcsec | 0.5 arcsec | 0.25 arcsec |
|---|---|---|---|---|
| JPL risk list (1,484 objects read): shift along the least known direction of the orbit | 222 | max 0.16 | max 0.26 | max 0.51 |
| Same, all six orbit elements together (chance alone gives about 2.3) | 222 | max 0.53 | max 0.79 | max 1.66 |
| Asteroids with known close approaches, all six elements together | 267 | max 1.9; 2 above 1 | max 5.1; 19 above 1 | max 11.4; 112 above 1 |
| Their coming approaches: shift of the distance, in JPL's error | 170 to 174 objects, 184 to 189 approaches | median 0.02, max 0.54 | median 0.04, max 0.65 | median 0.08, max 1.35; 2 above 1 |
| Published drift A2 (636 JPL solutions), in JPL's error | 329 to 341 | median 0.03, max 0.67 | median 0.04, max 0.89 | median 0.06, max 2.0; 3 above 1 |
| Near-Earth asteroids first seen since 2016 with two years of data or more (500 drawn at random from 2,219): predicted place in 2126, 95 percent of the objects | 203 | below 0.15 | below 0.20 | below 0.31 |

- **How to read it.** All six elements together react most in the best-known orbits, whose formal errors are tiny; those errors assume independent random mistakes. Predictions react much less. The rows on approaches and drift contain only cases where our own error is below twice JPL's. Other JPL solutions use radar or Gaia data that our fits did not have, so we cannot judge them.
  In kilometres the shift of a coming approach has a median of 1 to 3 km and reaches 40,000 to 130,000 km for poorly known orbits, less than the error of those orbits.
- **The one exception** is (242450), which passes at 7 million km in July 2029. At 0.5 arcsec the correction moves our distance by 13 km with an error of 9 km. JPL's solution has an error of 0.3 km, far better than ours, so its number is held by other data and the shift there must be much smaller.
  At 0.25 arcsec 7 of 209 approaches move by more than our own error, by up to 2.7 times.
- **The three drifts above one sigma** at the highest weight are (11398), 1865 Cerberus and (85953): 2.0, 1.6 and 1.4 of JPL's errors. At 0.5 arcsec none is above one.
- **The feared case hardly exists yet.** We looked for near-Earth asteroids with years of data, more than half of the positions from ATLAS, and no radar or Gaia data. There is none among the 500, so fewer than about 13 of the 2,219 (95 percent limit). This will change as ATLAS observes on and the error grows.

- **Main belt.** Each asteroid gets its own small false sideways force: 24 x 10^-16 au/day^2 (rms) in fits with Gaia DR4 and 23 x 10^-16 without it. For one asteroid this lies far below the error. It matters for averages: it is
  as large as the real force of sunlight on a 5 km asteroid (about 23 x 10^-16 at most), and for bright asteroids it is negative on average.
- **3I/ATLAS.** 641 of 8,393 positions are affected. The non-gravitational acceleration moves by at most 0.05 of JPL's error.
- **(29075) 1950 DA**, the object with the best known long-term impact chance: its drift moves by at most 0.05 of JPL's error.
- **Bennu** as a test of our fit: ground positions alone give a drift parameter of -0.400 +/- 0.065 before and -0.411 +/- 0.065 after the correction; OSIRIS-REx gives -0.461 (10^-13 au/day^2). Bennu has almost no ATLAS positions.

## The recipe

Add mu x (t - 2015.5) to every ATLAS position labelled Gaia DR2, where mu is the mean proper motion of the reference stars in that field. `star_motions.csv` lists mu for 3,072 parts of the sky and `correct.py` applies it, also for the other stations.
The table is an average over stars of magnitude 15 to 17, not over the stars really used, so 5 to 10 percent of the error can remain. The survey itself can do better: carry each star to the date of the image before the plate solution.
It could test this in an hour by solving one recent image twice, with and without the motions.

The gain is in the slow error, not in single positions. The variance of season means in right ascension falls by a factor of 3 (74 to 42 mas, 2024 to 2026); in declination it hardly changes. Orbit fits that treat season-long errors could give
ATLAS up to that much more weight in right ascension.

## What could be wrong

- The fitted k depends on the stars assumed: 0.88 for magnitudes 14 to 16, 0.93 for 15 to 17, 1.02 for 17 to 19. We did not know the real selection. The spread of 0.1 is the honest error, not the +/- 0.02 of one fit.
- The date of zero error comes out 0.3 to 1.4 years early, and the growth is 0.8 to 0.9 of the expected one. The orbits lean on ATLAS after 2020 and may absorb part of the drift; this is not proven.
- The fine structure of the star field is followed only partly (0.46 +/- 0.05), while unaffected surveys show -0.3 and +0.4 in the same test. This test is too noisy to help.
- ATLAS positions before mid 2018 (labels 2MASS and Gaia DR1) follow no simple law and are not corrected here beyond the known table.
- Another cause with exactly this pattern, date and growth is hard to imagine, but only the survey can confirm the cause.

## Files

`verify.py` downloads positions, JPL orbits and Gaia stars for 40 random asteroids and repeats the main test without our pipeline (about 15 minutes). `correct.py` and `star_motions.csv` are the correction, `years_missing.csv` holds the points of the left panel.
