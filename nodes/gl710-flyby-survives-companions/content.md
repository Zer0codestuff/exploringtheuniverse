# Gliese 710's future flyby holds even if the star has an unseen companion

Gliese 710 (Gaia DR4 4270814637616488064, K7 dwarf, 19 pc) will cross the Oort cloud in 1.28 million years. Its
[published distance of closest approach](https://iopscience.iop.org/article/10.3847/2515-5172/ac7b95/ampdf), 0.052 pc with a 90% range of 0.048 to 0.056 pc, assumes a single star.
That matters because the prediction rests on a very small sideways motion, 0.44 mas/yr or 40 m/s, and an unseen companion could easily produce such a motion. The same
assumption failed for HD 7977, the closest claimed past encounter, whose DR4 epochs show orbital acceleration.

![Left: closest distance. Right: companions that the astrometry allows.](figure1.png)

## Result

| Case | Closest distance, median [90%] | P(< 0.06 pc) | P(< 0.1 pc) | P(< 0.5 pc) |
|---|---|---|---|---|
| Single star | 0.053 pc [0.051, 0.054] | 1 | 1 | 1 |
| **35% prior chance of a companion** | **0.053 pc [0.051, 0.055]** | **0.975** | **0.983** | **0.999** |
| Same, Gaia epochs only | 0.053 pc [0.051, 0.055] | 0.959 | 0.970 | 0.995 |
| Worst case: a companion certainly exists | 0.106 pc [0.029, 0.489] | 0.24 | 0.47 | 0.95 |

Changing the period prior (wider, or uniform in log period) moves P(< 0.1 pc) between 0.979 and 0.983.

## Measured

- **No acceleration.** 70 transits over 5.5 years fit a single star with no extra scatter; the acceleration is 1.6 sigma.
- **Same motion for 26 years.** The Hipparcos 1991 position gives a mean motion of (-0.46 +/- 0.06, -0.17 +/- 0.05) mas/yr, against (-0.43, -0.10) in DR4.
- **No companion in the field.** The nearest DR4 sources, at 3.5 and 7.6 arcsec, are background stars (parallaxes 0.67 and 0.39 mas). No source with a well-measured parallax within 3 degrees
  matches both the distance and motion of Gl 710. Around 1,547 stars of similar brightness, DR4 finds neighbours down to G = 19 at the full rate
  beyond about 3 arcsec; the faintest star at 19 pc has G near 18.

## Inferred

Companions are drawn from a log-normal period distribution (0.1 to 100,000 yr), uniform mass ratio from 0.02 and random orientation. Each is weighted by its likelihood given
the epochs and the 1991 position. The astrometry alone leaves 26% of them, 90% of which have periods of 1,400 to 78,000 yr. Such companions would sit 10 to 100 arcsec away, where
Gaia would list them if they were stars. After removing those (assuming 90% completeness beyond 3 arcsec), 6% of the prior is left, half of it brown dwarfs, with periods above about 700 yr.

## What could still change it

- A brown dwarf companion at tens of arcseconds: the main survivor. A deep infrared proper-motion search would settle it.
- The 35% companion prior is an assumption. The last row of the table shows the result with no such assumption.
- The Milky Way model and passing stars add errors not included here. They are small over 1.28 million years for this star but not zero.
- The radial velocity (-14.59 +/- 0.14 km/s) is not corrected for gravitational redshift or convection; this changes the distance by a few percent.

**Check of the method.** In 200 synthetic systems with Gl 710's epochs and observed motion, 121 were sampled well enough to judge; there the 50, 68 and 90% intervals contain the
truth 46, 65 and 88% of the time. The other 79 are strongly accelerating systems that this sampler handles poorly; Gl 710 is not one of them (386,000 effective samples).

`verify.py` repeats the calculation and the field search from public data in about 2 minutes. The single-star distance with DR4 was published before by [Taylor 2026](https://doi.org/10.3847/2515-5172/aeccdb) (0.0527 pc) and [Vats 2026](https://doi.org/10.5281/zenodo.24885341) (0.0517 pc, 6 December). As of 29 December 2026 we found no analysis of this flyby on arXiv, Zenodo or Skydex that allows for an unseen companion.
