# HD 9986: a Jupiter around a solar twin that was dismissed as activity

HD 9986 (HIP 7585, Gaia DR4 2585856120791459584) is a near twin of the Sun at 25.4 pc. The California Legacy Survey [1] found a velocity signal with P = 3103 d and K = 13.2 m/s and listed it as a **false positive, cause "A" (activity)**, because the velocities follow the calcium S index.

Activity cannot move the light centre of this star by 0.16 mas: its whole disc is only 0.36 mas wide. Gaia can therefore decide.

As of 29 December 2026 we found no earlier claim that the planet is real (searched: Zenodo, Skydex, arXiv, Flywheel). On 12 December 2026 a DR4 search still set the star aside because of the activity flag and the reported speckle companion ([Sharma, Zenodo](https://doi.org/10.5281/zenodo.25111781)). After us, on 27 December, Mitra and Cao reached our conclusion from the same Gaia epochs: 0.97 (+0.07, -0.06) Jupiter masses, 8.41 years, eccentricity 0.23 ([Zenodo](https://doi.org/10.5281/zenodo.25688754)). This agrees with the values below.

![Star motion and velocities](figure1.png)

*Left and centre: Gaia motion after removing parallax and proper motion, in nine time bins, with the joint orbit (dark) and posterior draws (light). Right: public velocities, 1997 to 2019.*

## Result

| Quantity | Joint fit (68%) |
|---|---|
| Mass | 1.07 (+0.08, -0.08) Jupiter |
| Period | 3114 (+40, -41) d |
| Semi-major axis | 4.20 (+0.07, -0.07) au |
| Eccentricity | 0.17 (+0.04, -0.03) |
| Inclination | 117 (+7, -8) deg |
| Velocity amplitude | 13.3 (+0.5, -0.5) m/s |

Data: 160 velocity nights (HIRES and others [1], HARPS [2]), 60 Gaia transits, and the 1991 to 2016 mean motion from Hipparcos and Gaia [3]. Stellar mass 1.02 solar (4% error included).

## Tests

**Fixed orbit.** Velocities alone set period, phase, eccentricity and amplitude. Gaia may choose only the two angles that orient the orbit.

| Model | chi2 (60 transits and the Hipparcos-Gaia motion) |
|---|---|
| Single star | 78.5 |
| Constant pull from a distant companion | 68.7 |
| Velocity orbit | **48.8** |

**False alarms.** The same orbit fitted to 226 velocity-quiet G and K stars makes 89% of them worse. The largest gain is 18.7, against 29.7 here. With the transits alone the gain is 24. We tested 35 velocity signals without a published planet; two passed, this one and HD 85488 b.

**Luminous binary.** Horch et al. [4] flagged HD 9986 as "suspected nonsingle" from one speckle night in 2000, without a separation; 63 of their 230 stars got that flag. The Gaia images settle it. A near-equal binary with this period would be 0.21 arcsec wide. A pixel-level fit [5] finds no pair (chi2 gain 0.1 per window); an injected twin gives 2,264 and a 10% companion 87. The DR4 residual image shows nothing within 6.8 magnitudes at 0.15 to 0.3 arcsec, ordinary among 24 controls.

**Wide companion.** Gaia lists a faint source (G = 16.7) 2.3 arcsec away. If bound, it could cause a similar curvature, but a constant pull conflicts with the Hipparcos-Gaia motion (chi2 19.2 for 2 degrees of freedom) and implies a velocity drift near 6 m/s/yr. We measure 0.22 ± 0.12.

**Activity cycle.** Spectropolarimetry from 2008 to 2023 [6] finds magnetic and S-index evolution on 5 to 6 years, not 8.5.

## What is not proven

- Gaia covers 65% of one period. It supports a non-linear motion of the right size, not the period or phase. With orientation refitted, about 40% of wrong phases fit as well. HD 9986 would not have been found by a blind Gaia search.
- The velocities do correlate with the S index (Spearman 0.72). Its amplitude at this period is only 0.004. By rough solar scaling that is about 5 m/s peak to peak, against 27 observed, so activity could bias the mass by up to about 20%. This is an estimate.

The next velocity extremes, or the full Gaia mission data, would settle the orbit.

## Reproduce

`python verify.py` refits everything from `data/` with code independent of the search pipeline. `--raw` compares the table with raw Gaia epochs. `data/null_orbit.csv` holds the control stars, `data/images.csv` the image tests.

[1] Rosenthal et al. 2021, ApJS 255, 8. [2] Trifonov et al. 2020, A&A 636, A74. [3] Brandt 2021, ApJS 254, 42. [4] Horch et al. 2002, AJ 124, 2245. [5] Marquart 2026, arXiv:2612.32202. [6] Bellotti et al., arXiv:2412.09365.
