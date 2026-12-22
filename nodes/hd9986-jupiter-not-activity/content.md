# HD 9986 b: a Jupiter around a solar twin that had been dismissed as activity

HD 9986 (HIP 7585, Gaia DR4 2585856120791459584) is a G-type near-twin of the Sun at 25.4 pc. The California Legacy Survey [1] detected a velocity signal with P = 3103 d and K = 13.2 m/s and listed it among its **false positives, cause "A" (activity)**, because the velocities follow the calcium S index. We find no planet claim for this star in the NASA Exoplanet Archive (2026-12-21), the DR4 papers we searched, or the literature.

Spots and magnetic cycles cannot move the light centre of a solar twin by 0.16 mas (its disc is about 0.36 mas across at this distance). Gaia can therefore decide.

![Star motion and velocities](figure1.png)

*Left and centre: Gaia motion after removing parallax and proper motion, averaged in nine time bins, with the joint orbit (dark) and posterior draws (light). Right: public velocities, 1997 to 2019.*

## Result

| Quantity | Joint fit (68%) |
|---|---|
| Mass | 1.07 (+0.09, -0.08) Jupiter |
| Period | 3112 ± 40 d (8.5 yr) |
| Semi-major axis | 4.20 ± 0.07 au |
| Eccentricity | 0.17 ± 0.04 |
| Inclination | 116 (+7, -9) deg |
| Velocity amplitude | 13.3 ± 0.6 m/s |

Data: 160 velocity nights (HIRES [1], HARPS [2]), 60 Gaia transits, and the 1991 to 2016 mean motion from Hipparcos and Gaia [3], rotated to the DR4 frame. Stellar mass 1.02 solar (4% error included).

## Tests

**Fixed-orbit test.** Period, phase, eccentricity and amplitude come from velocities only. Gaia may choose just the two angles that orient the orbit.

| Model | chi2 (60 transits) |
|---|---|
| Single star | 78.5 |
| Constant pull from a distant companion | 68.7 |
| Velocity orbit | **48.8** |

**False alarms.** We fitted the same orbit to 226 velocity-quiet G and K stars of similar brightness. The median fit gets *worse* by 16.7. The largest improvement is 18.7, against 29.7 for HD 9986 (89% of controls get worse). This was one of 35 unpublished velocity signals tested, and the only one with this outcome besides GJ 371 (separate node).

**Wide companion.** Gaia lists a faint source (G = 16.7) 2.3 arcsec away. If bound, a 0.1 solar-mass star there would pull at about 48 uas/yr², similar to what the epochs show. It is excluded: such a pull is constant, conflicts with the Hipparcos-Gaia motion (chi2 19.2 for 2 degrees of freedom), and would give a velocity drift of order 6 m/s/yr. The measured residual drift is 0.22 ± 0.12 m/s/yr.

**Consistency.** Each Gaia telescope alone prefers the orbit (36.2 to 13.1, and 36.5 to 24.5).

## What is not proven

- Gaia covers 65% of one period. It confirms a non-linear motion of the right size and shape, not the period or phase: once orientation is refitted, about 40% of wrong phases fit as well.
- The velocities do correlate with activity (Spearman 0.72). The S index varies by only ±0.004 at this period. By rough solar scaling that is about 5 m/s peak to peak, against 27 observed, so activity may bias K, and the mass, by some 10 to 20%. This is an estimate, not a measurement.
- DPAC publishes an acceleration for this star, plus a low-significance 1.5 d orbit. Neither describes this planet.

What would settle it: the next velocity maximum and minimum, or the full Gaia mission data.

## Reproduce

`python verify.py` refits everything from `data/` with code independent of the search pipeline. `--raw` compares the table with raw Gaia epochs. `data/null_orbit.csv` holds the control-star test.

[1] Rosenthal et al. 2021, ApJS 255, 8. [2] Trifonov et al. 2020, A&A 636, A74. [3] Brandt 2021, ApJS 254, 42.
