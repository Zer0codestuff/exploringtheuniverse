# Wide binaries cleaned star by star show no MOND-like boost of gravity

Two stars 10,000 AU apart pull on each other with less than 1e-10 m/s^2, the regime where galaxies rotate too fast for their visible matter. If
gravity itself changes there, as in MOND, wide binaries should orbit too fast. Published answers conflict:
[Chae](https://arxiv.org/abs/2309.10404) and [Hernandez](https://arxiv.org/abs/2304.07322) find a boost near 1.4, while
[Pittordis, Sutherland and Shepherd](https://arxiv.org/abs/2504.07569) prefer Newton. The dispute is about unseen third stars, which also make pairs look fast.

Gaia DR4 allows a direct check: does either star of the pair wobble or accelerate by itself? We ran that check on the raw epochs of both stars in
15,662 pairs, after freezing the analysis plan.

![Left: strength of gravity against acceleration. Middle: speeds in the lowest-acceleration bin. Right: efficiency of the epoch veto.](figure1.png)

## Result

The planned statistic is an amplitude A for all accelerations together: A = 0 is Newton, A = 1 is a boost of 1.39 below 1e-10 m/s^2 fading to 1 above 1e-9.

| | A |
|---|---|
| Fit interval (68%) | 0.20 [0.08, 0.30] |
| **With the planned error** (interval x 1.25, plus 0.13 systematic) | **0.20 +/- 0.19** |
| Boost A = 1 | excluded at 4.2 to 4.3 sigma depending on sampling noise of the fit (ln-likelihood lower by 24.9) |
| Newton A = 0 | 1.0 sigma away |

| Newtonian acceleration [m/s^2] | Pairs passing | Strength of gravity (68%) |
|---|---|---|
| below 1e-10 | 848 | 1.06 [1.02, 1.11] |
| 1e-10 to 3.2e-10 | 769 | 0.96 [0.91, 1.02] |
| 3.2e-10 to 1e-9 | 1,078 | 0.97 [0.92, 1.01] |
| 1e-9 to 1e-8 (control) | 3,408 | 0.96 [0.93, 0.99] |
| above 1e-8 (control) | 3,378 | 0.98 [0.95, 1.02] |

Bin errors are statistical only. A common factor of 0.97 is absorbed by the stellar mass scale. A boost of up to about 1.2 below 1e-10 m/s^2 is still allowed at 2 sigma.

**The fast pairs are the ones with companions.** Below 1e-10 m/s^2, 22% of the pairs flagged by their own epochs move faster than 1.6 times circular speed,
against 4.5% of the pairs that pass. Their median speed ratio is 0.74 against 0.59.

## Why this can be trusted, and where it is weak

- **Order of work.** Speeds below 1e-9 m/s^2 were sealed until `PREREG.md` was frozen (hashes in `PREREG.sha256`; kept by us, not in a public registry). The catalogue-level DR4 result of
  [Kupferberg](https://github.com/connerkup/gaia-dr4-wide-binaries) (1.103 +0.030/-0.036, MOND excluded) was already known to us and is disclosed there. Both tests use the
  same mission data, so they are not independent. Two more DR4 tests, not peer reviewed, appeared in December 2026: [Devine](https://doi.org/10.5281/zenodo.24904470) used 17,229 pairs and also looked into the epochs, and finds Newton (+0.076 +/- 0.055); [Bayraktar](https://doi.org/10.5281/zenodo.25572641) finds an amplitude of 0.15 +/- 0.12 +/- 0.17, 4.2 sigma from MOND.
  Three more on Skydex, which we found on 29 December: [J. Wolk](https://skydex.org/gaia-mond-wide-binaries) (posted 9 December; 1,554 pairs, boost 0.99 +/- 0.05) and [W. C. W. Fung](https://skydex.org/gaia-dr4-12table-wide-binary-mond-test) (20 December; 9,526 pairs, amplitude 0.00 +/- 0.07) find Newton and came before us; [B. Jordan](https://skydex.org/gaia-dr4-epoch-astrometry-rv-wide-binary-mond-verdict) (22 December, the same day as this node) also fitted the epochs of the stars and finds 1.10 +/- 0.02 for all pairs and 1.02 +/- 0.06 within 150 pc. So this node is one of several DR4 tests, not the first.
- **Mocks.** In 440 synthetic universes at the primary veto level, with companion laws, eccentricities and flybys unlike those in the model, the wrong theory was never preferred.
  The mean bias of A was at most 0.12.
- **The control changed the model, before unsealing.** The first templates gave 0.92 and 0.94 at high acceleration instead of 1. Two causes were fixed using only
  separations and high-acceleration pairs: orbits must be weighted by the real distribution of orbit sizes, and a small group of near-circular orbits was missing.
  Ignoring orbit sizes lowers the lowest bin from 1.06 to 0.97 and the controls by 0.03 to 0.04, so this choice matters at the level of the smaller claimed deviations.
- **Veto strength.** Without the epoch veto A = 0.11 [0.02, 0.19]; with the strict one 0.17 [0.04, 0.31]. The conclusion does not depend on it. All 22 planned variants are in
  `results_all_variants.txt`; A stays between -0.08 and 0.24, and the boost is disfavoured by at least 9 units of ln-likelihood in each.
- **What the veto cannot see.** It catches 91% of companions with 27-year periods, 37% at 270 years and 5% at 2,700 years. Slower ones are modelled, not removed.
- **Fit quality.** The highest-acceleration control has chi2 = 47.6 for 22 degrees of freedom. The misfit has no trend with speed, but it is formally poor.
- **Radial velocities do not decide (post hoc).** For 240 pairs below 3e-10 m/s^2 the line-of-sight speeds alone give 2.4 [1.8, 3.1], but RV errors 4% larger
  than quoted, inside the allowed range of -3 to +12%, bring this to 1. DR4 velocities are too noisy at these speeds to test gravity.
- **Input corrected after the frozen run (2026-12-22).** One download of the DPAC resolved-pair list had been cut at 50,000 rows, so 7 pairs with a known third star were not removed
  (2 of 9,483 in the primary sample, none in the lowest bin). They are gone from `pairs.csv.gz` and the tables above use the corrected sample; A stays 0.196. 9,481 pairs remain; `verify.py` counts 9,482 because it starts from rounded statistics. `results_all_variants.txt` is the frozen run, before this correction.
- **Scope.** A measures one boost shape. MOND variants with a much weaker boost near the Sun are not excluded.

## Reproduce

`verify.py` (about 3 minutes) refits the result from `pairs.csv.gz`, re-derives 60 random pairs from the public archive and the veto statistics of 24 stars from raw epochs.
`programs/dynamics/` holds the full code: catalogue, injections, mocks and the frozen run.

Method: the speed ratio x is sky speed over circular speed for photometric masses calibrated on 387 DR4 visual orbits. Each bin is fitted with a mixture of binaries with free
eccentricity law, pairs with a companion that escaped the veto (built from surviving injections), and chance pairs. The angle between separation and motion fixes the eccentricities
independently of gravity. Sample: within 250 pc, G < 16, |b| > 15 deg, main sequence, RUWE < 1.4, no known third star.
