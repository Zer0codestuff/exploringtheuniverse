# Two cold planets around nearby red dwarfs

Gaia DR4 lists only an acceleration for GJ 10840 (HIP 28035, Gaia DR4 2910909931633597312) and GJ 362 (HIP 47650, 1071195187567668480). We find no planet claim for either in the NASA Exoplanet Archive (2026-12-21) or the literature. Two additions to the raw epochs turn the accelerations into orbits: a calibration of the colour-dependent offset between Gaia's two telescopes, which reaches 0.2 mas for red stars, and the 1991 Hipparcos position [1].

![GJ 10840](figure1.png)
![GJ 362](figure2.png)

*Star motion after removing parallax and proper motion, in time bins, with the best orbit and posterior draws. GJ 362 also shows its velocities.*

## Results

| | GJ 10840 b | GJ 362 b |
|---|---|---|
| Distance, stellar mass | 14.0 pc, 0.51 solar | 11.9 pc, 0.43 solar |
| Mass | 0.93 (+0.09, -0.07) Jupiter | 68 (+8, -7) Earth |
| Period | 2814 ± 335 d | 1686 (+160, -84) d |
| Semi-major axis | 3.13 ± 0.25 au | 2.09 (+0.14, -0.08) au |
| Eccentricity | below 0.31 (97.5%) | below 0.46 (97.5%) |
| chi2, single star | 1113.8 (118 transits) | 200.3 (102 transits) |
| chi2, constant pull since 1991 | 844.4 | 175.2 |
| chi2, orbit | **108.5** | **96.5** |

False-alarm probability per star from permuted residuals (extrapolated): about 2e-40 and 1e-10. The search covered 4,353 stars.

## Why we trust them

- **Calibration on held-out stars.** Every star is corrected with coefficients from which it was excluded. Median transit scatter of held-out red dwarfs falls from 64 to 45, 65 to 38 and 90 to 63 uas (bright to faint).
- **Known planets come back.** The same code recovers GJ 876 b, TZ Ari b, GJ 849 b, GJ 463 b and GJ 649 b. Their astrometric orbits predict independent velocity amplitudes to within 1.0 ± 0.1 (GJ 463), 1.1 ± 0.15 (GJ 849) and 1.1 ± 0.15 (TZ Ari).
- **Injections.** For 60 synthetic planets like GJ 10840 b placed in real quiet stars, fitted masses are unbiased (median ratio 1.02) and the 68% interval holds the true mass 67% of the time. Periods come out 6% long, and the 95% interval covers 88%.
- **Splits.** Both telescopes separately prefer each orbit.
- **A natural control.** GJ 360, a red dwarf of similar brightness 89 arcsec away (same parallax and motion, so a wide companion), was observed in the same scans and shows no such signal.
- **GJ 362 velocities.** The orbit from Gaia alone predicts the 27 CARMENES nights [2] with amplitude 0.88 ± 0.26 of the expected value (p = 0.001 for shuffled nights). Velocities alone peak at 1620 d.

## Limits

- GJ 10840 has no public precision velocities. Its period depends on the Hipparcos position: from Gaia epochs alone it is 3280 (+870, -550) d, at 1.02 (+0.20, -0.12) Jupiter masses. The expected signal is about 12 m/s.
- GJ 362's phase match alone is weak (p = 0.19 when velocities are slid in time), and 15 older Keck nights are too noisy to help. One activity indicator (line width) correlates mildly with the orbit (p = 0.03), but activity cannot produce 85 uas of motion.

## Reproduce

`python verify.py` refits everything from `data/` with code independent of the search pipeline. `--raw` compares the table with raw Gaia epochs.

[1] Brandt 2021, ApJS 254, 42. [2] Ribas et al. 2023, A&A 670, A139.
