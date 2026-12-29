# HD 85488 b: true mass and inclination from Gaia DR4 epochs

Binnenfeld [1] announced HD 85488 b on 2026-12-16 from 34 Keck/HIRES velocities: P = 402.59 (+0.90, -0.83) d, K = 36.8 m/s. Velocities give only a minimum mass, and Gaia DR4 publishes no orbit for this K dwarf (GJ 371, HIP 48411, Gaia DR4 3847128380281953664, 20.5 pc).

We found the same planet from the other side. Our blind search of raw Gaia epochs flagged the star before we knew of the paper. The two detections are independent, and together they fix the full orbit.

Two other works contain the Gaia signal. The result tables of Ghavami (13 December 2026, [Zenodo](https://doi.org/10.5281/zenodo.25138179)) list a period of 387 days for this star, but that search left out all periods of 345 to 390 days and does not name it as a candidate. Pereira (27 December, after us, [Zenodo](https://doi.org/10.5281/zenodo.25696695)) fitted Gaia and velocities together and found about 2.0 Jupiter masses and 403 days, in agreement with us. As of 29 December 2026 we found no true mass published before ours (searched: Zenodo, Skydex, arXiv, Flywheel).

![Folded star motion and velocities](figure1.png)

*Gaia motion (left, centre) and HIRES velocities (right), folded on the joint period. Light lines are posterior draws.*

## Result

| Quantity | Joint fit (68%) |
|---|---|
| True mass | **2.00 (+0.17, -0.16) Jupiter** |
| Inclination | 31 (+3, -3) deg |
| Period | 402.5 (+0.8, -0.8) d |
| Semi-major axis | 0.940 (+0.012, -0.013) au |
| Eccentricity | 0.20 (+0.04, -0.04) |
| Velocity amplitude | 36.8 (+1.7, -1.7) m/s |

The velocities are from the updated HIRES catalogue [2]. Stellar mass 0.684 solar from the K-band luminosity (4% error included); a mass of 0.725, as in [1], raises the planet mass by about 4%.

## Evidence

1. **Gaia without velocities** (with the 1991 Hipparcos position). Best period 388 d. chi2 is 40.7, against 186.7 for a single star and 185.4 for a constant pull (55 transits). The joint orbit has 43.5.
2. **Blind agreement.** Before learning of [1], our joint fit to 11 velocities published in 2017 gave P = 402.7 ± 1.6 d and K = 38.6 m/s.
3. **Splits.** Both Gaia telescopes prefer the joint orbit (115.8 to 32.3, and 61.7 to 11.9).
4. **Images.** A near-equal binary with this period would be 58 mas wide. A pixel-level fit [3] finds no pair (chi2 gain 0.08 per window); an injected twin gives 91 and a 10% companion 5.9.

## Limits

- The 55 transits are only 26 visits. With residual signs flipped per visit, no trial in 1,000 matches the observed chi2 drop (0.78 against a maximum of 0.66), but the extrapolated false-alarm probability is 5e-5 per star, or about 0.2 for our 4,353-star search. Gaia alone would be a candidate; the velocities make it certain.
- The period is near one year. Scan-angle terms absorb half of the Gaia signal, though its period survives.
- Gaia alone prefers a larger inclination and mass. The velocities pull the joint solution to 31 deg.

## Reproduce

`python verify.py` refits everything from `data/` with code independent of the search pipeline. `--raw` compares the table with raw Gaia epochs.

[1] Binnenfeld 2026, arXiv:2612.26186. [2] Teklu et al. 2025, A&A 702, A68. [3] Marquart 2026, arXiv:2612.32202.
