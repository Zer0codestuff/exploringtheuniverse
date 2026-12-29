# Seven microlensing events and one candidate missing from the Gaia DR4 event list, found with the help of the shift in star positions

When a dark or faint object passes almost in front of a star, its gravity does two things: it brightens the star and it moves the star's apparent position by a fraction of a milliarcsecond. Event searches so far start from the
brightening. The Gaia team did the same for its [DR4 event list](https://arxiv.org/abs/2612.04044) of 1,360 candidates, and states that no candidates based on positions alone were considered.

**That the DR4 list misses events was known before this node.** Lists of missed events, found by their light, were published by [Roberts](https://doi.org/10.5281/zenodo.25137735) (12 December 2026), [Ajmera](https://doi.org/10.5281/zenodo.25235054) (15 December) and [Flanagan](https://doi.org/10.5281/zenodo.25511465) (22 December), and single events by J. J. Kim (from 13 December). None of these contains one of the eight stars below.

We searched Gaia DR4 for stars that show both effects together. Seven events and one weaker candidate are not in the DR4 list, nor in the other event lists we could check. One of them, 1823388856154896768, was also found and weighed independently by [H. Wasserbaech](https://skydex.org/gaia-dr4-missed-microlensing), published on the same day as this node (22 December 2026). For five of them, images from ground-based surveys, which were not
used in the search, show the brightening that Gaia alone predicts, at the predicted time.

![Light curves and position shifts of the eight stars](figure1.png)

*Left: brightness. The black line is a lens fitted to Gaia only; orange squares are ground-based data that the fit never saw. Right: shift of the star along Gaia's scan direction at each visit, with the lens model.*

## The seven events and the candidate

| Star (Gaia DR4) | G | Peak | Date | Einstein radius (mas) | Lens mass (Sun = 1) | Ground-based brightening / forecast | Status |
|---|---|---|---|---|---|---|---|
| 1823388856154896768 | 15.7 | 519 mmag | 2018.0 | 1.06 +/- 0.08 | 0.50 (0.46 to 0.54) | ZTF: 1.01 +/- 0.01 | confirmed |
| 5913863963069914368 | 14.3 | 72 mmag | 2017.0 | 1.39 +/- 0.10 | 0.47 (0.43 to 0.52) | ASAS-SN: 1.11 +/- 0.15 | confirmed |
| 1784457073519965824 | 12.8 | 13 mmag | 2017.7 | 1.24 +/- 0.10 | 1.0 (0.6 to 2.1) | ASAS-SN, ZTF: 1.17 +/- 0.20 | confirmed |
| 1995583578305878528 | 13.3 | 9 mmag | 2019.4 | 1.20 +/- 0.10 | 0.44 (0.28 to 0.77) | ZTF, ASAS-SN: 0.71 +/- 0.16 | confirmed |
| 4092881048951298048 | 15.4 | 66 mmag | 2018.5 | 1.44 +/- 0.14 | 1.4 (0.6 to 3.2) | ZTF: 1.04 +/- 0.10 | confirmed, from the second pass |
| 4048964900863796992 | 13.9 | 272 mmag | 2017.8 | 1.06 +/- 0.05 | 0.15 (0.13 to 0.17) | ASAS-SN: 0.93 +/- 0.40 | clear in Gaia, weak from the ground |
| 6054502667204629760 | 15.0 | 16 mmag | 2017.0 | 2.06 +/- 0.15 | 1.3 (0.8 to 2.8) | 0.67 +/- 0.23 (own node) | strong in Gaia, hint from the ground |
| 2934883545734923392 | 15.9 | 16 mmag | 2019.2 | 1.78 +/- 0.21 | 0.85 (0.4 to 1.8) | no useful data | candidate |

Mass ranges are 68%. The date is the closest approach without the Earth's motion; the peak can fall some months away from it.

- **One event was filed as a variable star.** 1823388856154896768 is in the variable star index as a semiregular star with a period of 282 days (ZTF J195837.12+203304.1). It is a lensing event whose light curve has two bumps, because
  the Earth's orbit changes our view during the event. It brightened by 60%. Wasserbaech's independent mass is 0.62 (0.48 to 0.82, 95%); ours is 0.50 (0.46 to 0.54, 68%). The ranges overlap.
- **Two of the confirmed events brightened by only about 1%.** The shift of the star is what makes them stand out.
- **One lens is probably dark:** 6054502667204629760, described in our earlier node on that star. For 2934883545734923392 we limit the light of the lens to 1.4% of the star (95%), but a faint ordinary star still fits. For the others our
  light test cannot tell, and ordinary low-mass stars explain them well.

- **The seventh event comes from the second pass.** 4092881048951298048 was found by the more tolerant second pass over the same stars, described under completeness. All counts of the first search below (16 stars, 6 new events, 5 of 40) leave
  it out. Its mass is open: adding ZTF to the fit, the best parallax is zero, and the mass range moves by a factor of three with the assumptions (1.4, 0.7 to 3.2, or 3.4, 1.3 to 11.6, for two flat priors on the parallax).

## How the search worked

1. We read the raw epoch positions of the 77.3 million stars in the DR4 files for stars brighter than G = 16.
2. Stars whose positions fit a lens better than a steady motion were fitted together with Gaia's light curve: one lens has to explain both.
3. A final filter, fixed before we applied it to the real stars, left **16 stars**.
4. For each of the 16, a lens fitted to the positions alone had to forecast the star's light curve better than those of other stars (chance below 1 in 1,000), and to beat any binary orbit. Eleven pass.

**Known events come back.** Six of the 16 are in the DR4 event list, though we did not use that list. Our Einstein radii, refitted by `verify.py` from downloaded epochs, against the Gaia team's, which it downloads too and matches by star number:

| Star | Ours (mas) | Gaia team (mas) |
|---|---|---|
| 5842035376687579904 | 3.07 +/- 0.13 | 2.89 +/- 0.10 |
| 4504428594756839168 | 1.67 +/- 0.19 | 1.55 +/- 0.11 |
| 5882451358234169984 | 1.25 +/- 0.14 | 0.97 +/- 0.12 |
| 4042375841302532608 (OGLE-2018-BLG-0988) | 1.40 +/- 0.12 | 1.53 +/- 0.10 |
| 5835099485607694848 | 0.92 +/- 0.11 | 0.57 +/- 0.07 |
| 5230425299224777088 (Gaia19bcm) | 1.12 +/- 0.11 | -0.14 +/- 0.06 (poor fit, chi2 per degree of freedom 6.9) |

The first four agree within 1.5 sigma. The fifth differs by 2.6 sigma. In the last case the two fits contradict each other and we do not know which is right.

**False alarms.** We repeated the search with every light curve turned upside down, which no lens can produce. Two stars pass the final filter, against 16 real ones. Of the 33 upside-down stars that reached the step before the filter, one
passes the forecast test, and a binary orbit fits that one better: none passes both.

**Rejected.** Three of the 16 are not claimed: 4097487315379752576 (an irregular variable), 5639688987654007808 and 5860090560255130624 (no convincing brightening).

## The ground-based test

For each star we fitted the lens to Gaia alone and computed the brightening it predicts for every night of ASAS-SN and ZTF. The only free numbers are the size of the brightening relative to the forecast and one level per camera. A result of
1 means the forecast is right, 0 means no brightening. Up to 40 nearby stars of similar brightness got the same fit; their scatter sets the error where it is larger than the formal one. The ZTF magnitudes used for confirmations include the archive's colour term, without which red and blue stars drift apart by 10 to 20 mmag.

- 5913863963069914368: ASAS-SN V gives 1.10 +/- 0.15; none of 25 comparison stars is as high.
- 1784457073519965824: ASAS-SN V gives 1.19 +/- 0.21; none of 36.
- 1995583578305878528: ZTF g gives 1.07 +/- 0.29 (none of 26 comparison stars is as high), ZTF r 0.53 +/- 0.20 (1 of 25), ASAS-SN g 0.76 +/- 0.53. Together they are 4.4 sigma from no brightening and 1.8 sigma below the forecast, so this is the weakest of the confirmations.
- 1823388856154896768: ZTF started after the peak and follows the predicted decline over 2,430 nightly points in two colours, from half a magnitude down to nothing. ZTF g gives 1.01 +/- 0.01 and ZTF r 1.00 +/- 0.01; none of 30 comparison stars is as high.
- 4092881048951298048: ZTF g gives 1.02 +/- 0.19 and ZTF r 1.05 +/- 0.12; none of 30 comparison stars is as high.

**The date is right too.** We moved the forecast in time by up to two years either way, in steps of 0.1 year, and asked which date the ground-based data prefer. The best shift is zero for ZTF g and r of 1823388856154896768, for ASAS-SN V of
1784457073519965824 and for ZTF g and r of 1995583578305878528. For ASAS-SN V of 5913863963069914368 it is -0.2 years (-0.3 to -0.1), small against an event that lasts about a year and a half. A second fit with separate code gives the same shifts. For 4092881048951298048, whose peak came three months after ZTF began, the best shifts are +0.1 year in g and -0.1 (-0.4 to +0.1) in r;
in g an earlier peak cannot be excluded.

## How this compares with expectations

A [simulation of DR4](https://arxiv.org/abs/2609.10705) predicts 322 +/- 70 events with a measurable shift, 209 +/- 57 of them with a measurable brightening as well. The Gaia team reports 336 with a reliable Einstein radius, at all magnitudes. The 12 secure
events of our first pass are all brighter than G = 16, and half of them were not known: for bright stars, a search that uses the positions doubles the sample that passes our filter. [GAME](https://arxiv.org/abs/2412.14844) is a published filter for
events in the positions alone; it has been tested on simulated data only.

## How complete is the search? Not very

The DR4 event list is a test we did not design. It holds 40 events in our sample of stars whose Einstein radius the Gaia team measures above 5 sigma. Our filter keeps **5 of these 40, or 12% (8 to 19%)**. Artificial events added to real stars had suggested
about 60% for close passages. The difference has three main causes: real measurements in crowded fields scatter more than their stated errors, our test against binary orbits was too strict for events with a strong parallax, and our light curve
filter lost long events.

**An extrapolation, not a measurement.** If our search and the Gaia team's each pick events independently, the overlap tells how many both miss, as in counting fish by tagging them. With 40 events in their list and 11 in ours (5 shared, 6 new), the DR4
list lacks **about 41 +/- 20** events of this strength among stars brighter than G = 16, six of which are given here. The two searches are not truly independent: ours does better on faint bumps in uncrowded fields, theirs on strong brightenings.
That makes the number uncertain by more than the quoted error. A second, more tolerant pass over the same stars tests it; its first new event that images from the ground confirm is in the table above, the others are still being checked.

## Why they were missed

This is our reading of the published selection rules, not a statement by the Gaia team. Their search asks for a single rise and fall, a constant level outside it, and a median colour BP - RP between 1 and 4. Star 1995583578305878528 is
bluer than that (0.64), 1823388856154896768 has two bumps, and the 1% events are close to the noise of a single measurement.

## What could still be wrong

- **The limits in step 4 were written down after we had seen the table** of the 16 stars. The filter in step 3 was not. Without step 4, about 2 of the 16 stars are expected to be false.
- **4048964900863796992 fails the strict form of step 4.** Its best-fit forecast passes (no comparison star does as well), but the average over all allowed lenses does not (chance 1.6%). It is a red giant flagged as a long-period variable. The
  positions favour the lens strongly (chi2 22 for 34 visits, against 437 for a brightening neighbour). It is in no MOA alert list of 2016, 2017 or 2019 (archived copies): the nearest
  MOA event is 49 arcmin away, so the star is probably outside the MOA fields.
- **2934883545734923392 is the weakest.** Its light curve alone fits a smooth curve as well as a lens (chi2 82 and 84), there is no ground-based check, and the lens beats the best orbit only narrowly.
- **Gaia DR4 lists two of the first seven as moving under a companion.** 5913863963069914368 has an orbit of 1627 +/- 216 days in `nss_two_body_orbit`, and 6054502667204629760 a jerk solution in `nss_acceleration_astro`. Such fits see positions only. For the first star our lens beats the best orbit by 7 in log likelihood, and ASAS-SN saw the brightening it forecast, so we keep the lens. Anyone checking these stars will meet those entries first.
- **Positions alone cannot always exclude an orbit.** For 1823388856154896768, 1995583578305878528 and 2934883545734923392 the lens wins by only 0.4, 2.1 and 3.6 in log likelihood. For the first two, the case rests on positions and brightening together. For 4092881048951298048 a very elongated orbit of 3.7 years (eccentricity 0.985, the limit of our grid) even fits the positions better than the lens, by 3.6, with more free numbers. The case for this star is that Gaia's lens fit forecasts what ZTF saw.
- **An oddity:** ASAS-SN g data of 5913863963069914368, taken after the peak, give 6.9 +/- 2.9 times a forecast of only 5 mmag. The excess is 2 sigma, and we do not understand it.
- The masses assume a single lens and all the light coming from the lensed star. Light from a blended star would change them.
- This is not a rate. The search needs bright stars, large Einstein radii and a good light curve, and it misses most events (see above).

We compared the eight positions with the Gaia, OGLE and KMTNet alert lists, the DR3 and DR4 event lists, the variable star index, and four ZTF event papers (Mroz et al. 2020, Rodriguez et al. 2022, Medford et al. 2023, Zhai et al. 2023). SIMBAD's search page does not answer at present; its
name service knows none of the first seven Gaia names. Of the eight, the variable star index lists only 1823388856154896768 (queried again on 2026-12-22).

**Added on 29 December 2026.** The first version had not searched Zenodo, Skydex and GitHub. We have done so now, by star number, survey name and position, with the tables of the lists named at the top. For 1823388856154896768 we found Wasserbaech's entry and an infrared brightening in the [NEOWISE lists of A. Shortz](https://github.com/AlanShortz/oddsky) (30 October 2026), filed there under catalogued variables and not as a lens. For the other seven stars we found no earlier report as of 29 December 2026. A [search of the whole sky by positions alone](https://skydex.org/gaia-dr4-allsky-astrometric-microlensing-acgw-nanograv) by B. Jordan (22 December) recovers six events of the DR4 list; its published list of 100 other stars contains none of our eight. Gaia's automatic classifier labels none of the eight as microlensing.

## How to test it

Existing OGLE or ATLAS images may cover 4048964900863796992, and any survey that watched 2934883545734923392 in early 2019 can settle that star with 5 mmag photometry. The next Gaia release doubles the time span and will tighten all eight.

## Checking the numbers

`verify.py` repeats the Gaia fits, the masses and the ground-based tests for the eight stars from the tables in `data/` (about 10 minutes on 3 cores), with code written separately from the search. The counts of the search, its completeness, the forecast test, the orbit fits, the
lens light and the comparison with the Gaia team's radii come from the search code and are not repeated there. The ground-based result for 6054502667204629760 is derived in that star's own node.

Data: ESA Gaia DR4 epoch astrometry and photometry. ASAS-SN Sky Patrol V3 ([Shappee et al. 2014](https://doi.org/10.1088/0004-637X/788/1/48), [Kochanek et al. 2017](https://doi.org/10.1088/1538-3873/aa80d9)). ZTF public data release light curves through the SNAD service.
