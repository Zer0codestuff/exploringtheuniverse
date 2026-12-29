# Two cold planets around nearby red dwarfs

Gaia DR4 lists only an acceleration for GJ 10840 (HIP 28035, Gaia DR4 2910909931633597312) and GJ 362 (HIP 47650, 1071195187567668480). We find no planet claim under any of their names in the NASA Exoplanet Archive, the DR4 papers or arXiv through 2026-12-21, nor on Zenodo or Skydex before that date (searched on 29 December 2026). Pereira found GJ 362 b independently on 27 December, with about 0.2 Jupiter masses and 5.6 years ([Zenodo](https://doi.org/10.5281/zenodo.25696695)), which agrees with the values below within the errors of the period.

Ghavami described the colour-dependent error of Gaia's red dwarf epochs before us, on 13 December 2026, with a correction and 34 candidates ([Zenodo](https://doi.org/10.5281/zenodo.25138179)). GJ 10840 and GJ 362 are not among these candidates. The result tables show a signal for GJ 10840 at the edge of the searched periods, 3000 days.

Two additions turn the accelerations into orbits: our own correction for the colour-dependent offset between Gaia's two telescopes, which reaches 0.2 mas for red stars, and the 1991 Hipparcos position [1].

![GJ 10840](figure1.png)
![GJ 362](figure2.png)

*Star motion after removing parallax and proper motion, in time bins, with the best orbit and posterior draws. GJ 362 also shows its velocities.*

## Results

| | GJ 10840 b | GJ 362 b |
|---|---|---|
| Distance, stellar mass | 14.0 pc, 0.51 solar | 11.9 pc, 0.43 solar |
| Mass | 0.93 (+0.08, -0.07) Jupiter | 69 (+7, -8) Earth |
| Period | 2873 (+311, -333) d | 1650 (+110, -60) d |
| Semi-major axis | 3.16 (+0.23, -0.25) au | 2.06 (+0.10, -0.06) au |
| Eccentricity | below 0.28 (97.5%) | below 0.46 (97.5%) |
| chi2, single star (transits and Hipparcos) | 1113.8 (118 transits) | 200.3 (102 transits) |
| chi2, constant pull since 1991 | 844.4 | 175.2 |
| chi2, orbit | **108.5** | **96.8** |
| False alarm per star, by visit | 5e-17 | 1e-6 |

The false-alarm probabilities flip residual signs per visit (2,000 trials) and extrapolate the tail. For the 4,353 stars searched, GJ 362 has a chance of about 0.5% of being a fluke.

## Why we trust them

- **Blind validation.** The same search flagged HD 85488 at 389 d, and our joint fit gave 402.7 ± 1.6 d. We then learned that the planet had just been announced from velocities, at 402.59 d [2]. It also recovers GJ 876 b, TZ Ari b, GJ 849 b, GJ 463 b and GJ 649 b.
- **Not binaries.** Both stars are 0.6 to 0.7 magnitudes brighter than the median star of their colour (scatter 0.4), as an equal pair would be, so we tested this directly. A twin with these periods would be 0.22 to 0.28 arcsec wide. A pixel-level fit [3] shows chi2 gains of 4.6 and 5.2 per window, normal for red stars (68% range 1.9 to 5.9). An injected twin gives over 1,500, a 10% companion 75 or more. One warning sign remains for GJ 362: its CCDs disagree within a transit by a factor of 1.19, more than in 94 percent of 2,913 red dwarfs, and our study of giant planets drops such stars as possible hidden pairs. The pixel-level fit finds no pair.
- **Injections.** For 60 synthetic planets like GJ 10840 b in real quiet stars, fitted masses are unbiased (median ratio 1.02) and the 68% interval holds the truth 67% of the time. Periods come out 6% long, and their 95% interval covers 88%.
- **Splits and control.** Both telescopes separately prefer each orbit. GJ 360, a wide companion of GJ 362 observed in the same scans, shows no such signal.
- **Second sampler.** An independent method that integrates the orbit shape analytically gives 0.93 (+0.08, -0.06) Jupiter and 2876 (+321, -361) d for GJ 10840 b.
- **Velocities of GJ 362.** The Gaia-only orbit predicts the 27 CARMENES nights [4] with amplitude 0.88 ± 0.26 of the expected value (p = 0.001 for shuffled nights).

## Limits

- GJ 10840 has no public precision velocities. The expected amplitude is about 12 m/s. From Gaia epochs alone the period is 3280 (+870, -550) d and the mass 1.02 (+0.20, -0.12) Jupiter.
- The phase match of GJ 362's velocities is weak by itself (p = 0.19 when slid in time). Gaia alone gives 2116 (+1107, -408) d; the velocities select the shorter period. One activity indicator (line width) follows the orbit mildly (p = 0.03), but activity cannot cause 85 uas of motion.

## Reproduce

`python verify.py` refits everything from `data/` with code independent of the search pipeline. `--raw` compares the table with raw Gaia epochs. `data/images.csv` holds the image tests.

[1] Brandt 2021, ApJS 254, 42. [2] Binnenfeld 2026, arXiv:2612.26186. [3] Marquart 2026, arXiv:2612.32202. [4] Ribas et al. 2023, A&A 670, A139.
