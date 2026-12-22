# HD 7977 almost certainly did not graze the Solar System

HD 7977 (Gaia DR4 510911618569239040, G = 8.9, 75 pc) was the closest known past stellar visitor. Gaia DR3 data gave a passage 0.011 to
0.064 pc from the Sun about 2.5 to 2.8 million years ago ([Dybczynski et al. 2024](https://arxiv.org/abs/2312.11124),
[Bailer-Jones 2022](https://arxiv.org/abs/2207.06258)). That flyby has been used to
[limit how far back Earth's orbit can be reconstructed](https://arxiv.org/abs/2402.08734), to
[explain the orbits of today's long-period comets as a comet shower still in progress](https://arxiv.org/abs/2606.25069), and to
[suggest a link with the Pliocene-Pleistocene transition](https://www.nature.com/articles/s41598-025-29033-y).

The raw Gaia DR4 epochs show that the star is being pulled by an unseen companion. Its tiny measured proper motion, the whole reason for
the close flyby, is a momentary sum of orbital and systemic motion.

![Left: the path of HD 7977 curves. Right: closest distance to the Sun.](figure1.png)

## Measured

| Quantity | Value |
|---|---|
| Sky acceleration (RA, Dec), J2017.5 | -0.510 +/- 0.027, -0.271 +/- 0.036 mas/yr^2 |
| Improvement over a single star, 2 extra parameters | delta lnL = 107.0 (59 transits) |
| Residual scatter, single star to accelerating star | 0.613 to 0.089 mas |
| Field of view 1 alone | -0.487 +/- 0.030, -0.247 +/- 0.040 |
| Field of view 2 alone | -0.537 +/- 0.038, -0.261 +/- 0.051 |
| Mean motion 1991 to 2017.5 (Tycho-2 position to DR4) | -0.84 +/- 0.31, +1.22 +/- 0.31 mas/yr |

One accelerating star also reproduces most of the puzzling drift between releases: the model predicts RA proper motions of +0.46, -0.09 and -0.66
mas/yr over the DR2, DR3 and DR4 time spans, against catalogue values of +0.56, +0.14 and -0.42. The Dec values agree less well
(+0.21, +0.48, -0.23 against +0.01, +0.01, -0.21), as expected from different data weights and a poor single-star fit.

## Inferred: closest approach

Companion orbits (log-normal period prior from 2 to 10,000 yr, eccentricity uniform to 0.95, random orientation, mass ratio 0.02 to 0.95) are
marginalised, then every sample is integrated through a Milky Way potential.

| Assumption | Median [90% interval] | P(< 0.1 pc) | P(< 0.5 pc) |
|---|---|---|---|
| Gaia epochs + Tycho-2 | 1.8 pc [1.2, 2.8] | below 1e-4 (no sample) | about 1e-4 or less |
| Same, with a 7% chance that Tycho-2 is badly wrong | 1.8 pc | 2e-5 | 4e-4 |
| Gaia epochs only, Tycho-2 ignored | 3.9 pc [1.1, 7.2] | 2e-4 to 5e-4 | 1 to 1.5% |
| No orbit model: 26-year mean motion | 1.6 pc [1.1, 2.1] | | |

With Tycho-2, changing the period prior, mass-ratio prior, noise level, first epoch used or radial velocities moves the median only between 1.75 and 1.92 pc.

## Attempts to break it

- **Calibration artefact.** The same code on 514 stars matched in magnitude (8.4 to 9.4), colour and sky area (9 degrees) finds 11 (2.1%) with
  a curvature as strong and as significant. All 11 fail or lack a single-star RUWE, and 7 are already listed as binaries by DPAC, so 2.1% is an
  upper limit on the artefact rate. Quiet controls show errors underestimated by a factor 1.13; the acceleration stays near 18 sigma.
- **Scan-angle signal.** Adding second and third harmonics of the scan angle changes the acceleration by less than 0.06 mas/yr^2.
- **Tycho-2 errors.** On 851 single stars the formal errors are right (pull 1.03 to 1.07), but 7% of 394 matched quiet stars deviate as much as HD 7977
  does. The 1991 anomaly is therefore weak evidence on its own, and the outlier row above allows for it.
- **Sampler.** For 80 synthetic binaries on the same epochs, the 50, 68 and 90% intervals contain the truth 51, 66 and 89% of the time.
- **Orbit integrator.** Gliese 710 comes out at 0.052 pc in 1.279 Myr (published DR4 value 0.0527 pc).

## What is new, and what is not

Binarity was [suspected from DR3](https://arxiv.org/abs/2312.11124). With DR4 catalogue values, [Taylor 2026](https://doi.org/10.3847/2515-5172/aeccdb)
found 0.62 pc, noted a probable companion and called the distance undetermined until the centre-of-mass motion is measured. A
[preregistered analysis](https://doi.org/10.5281/zenodo.24885341) called its HD 7977 tests not evaluable. We found no published work that
uses the epoch data. New here: the measured acceleration, the systemic motion marginalised over the companion, and the resulting probabilities.

## What could still change it

- The companion has not been seen and its orbit is not solved. A third body could shift the systemic motion further.
- DR4 has no radial velocity for this star. Published values disagree (26.45 +/- 0.35 and 26.76 +/- 0.21 km/s from Gaia DR2 and DR3,
  29.93 +/- 0.28 from Errmann et al. 2020). Zero points were not cross-calibrated; including all three gives 1.8 pc.
- The Gaia-only row depends on the orbit prior, because the data then fix the acceleration but not the period.
- The star is not in the Hipparcos catalogue. Older photographic positions disagree with each other by 0.1 arcsec or more and were not used. No co-moving wide companion was found within 2 degrees.
- Consequences for comets and climate are inferences. This result removes the preferred trigger; it does not test those records directly.

Decisive test: a few radial velocities per year, or one adaptive-optics image (expected separation of order 0.1 to 0.2 arcsec for periods of 11 to 46 yr).

`verify.py` re-derives the measurements and the perihelion table from public data (Gaia archive, Tycho-2). `false_acc.csv` lists the matched controls.
