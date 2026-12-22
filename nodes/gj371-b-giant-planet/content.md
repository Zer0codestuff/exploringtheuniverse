# GJ 371 b: a giant planet hiding between two archives

GJ 371 (HIP 48411, Gaia DR4 3847128380281953664) is a K dwarf at 20.5 pc. Neither Gaia DR4's orbit tables nor the Keck survey paper [1] reports a companion, and we find no planet claim in the NASA Exoplanet Archive (2026-12-21) or the literature. Each data set is too thin alone. Together they agree on one planet.

![Folded star motion and velocities](figure1.png)

*Gaia motion (left, centre) and Keck velocities (right), folded on the joint period. Light lines are posterior draws.*

## Result

| Quantity | Joint fit (68%) |
|---|---|
| Mass | 2.03 (+0.17, -0.18) Jupiter |
| Period | 402.7 ± 1.6 d |
| Semi-major axis | 0.94 ± 0.01 au |
| Eccentricity | 0.16 (+0.10, -0.08) |
| Inclination | 32 (+7, -5) deg |
| Velocity amplitude | 39 (+6, -5) m/s |

Stellar mass 0.684 solar, from the K-band luminosity (4% error included).

## Evidence

1. **Blind detection.** In a search of 4,353 stars within 25 pc, GJ 371 peaks at 389 d. The false-alarm probability from permuted residuals is about 5e-8 per star (extrapolated), so about 2e-4 for the whole search.
2. **Velocities alone.** A circular fit to the 11 Keck nights, scanned from 100 to 6000 d, has its best period at 404 d. The scatter falls from 21.3 to 2.5 m/s.
3. **Same orbit.** The best orbit from Gaia alone has chi2 = 40.7. The joint orbit, which also satisfies Keck, has 43.4. A single star has 186.7 (55 field transits).
4. **Splits.** Both Gaia telescopes prefer the joint orbit (115.8 to 32.4, and 61.7 to 11.7), and both halves of the mission recover it.
5. **Other pipeline.** The public OpenOrbit code [2] finds P = 389.6 ± 6.3 d and chi2 194.8 to 47.7 on the raw epochs. It leaves the star out of its catalogue because the orbit size is only 2.2 sigma, below its cut of 5.

## What could still be wrong

- The 11 velocities cluster in six epochs. A test that slides them in phase against the Gaia-only orbit gives p = 0.15, so the phase match alone is weak. The case rests on the Gaia detection plus the matching period and amplitude.
- The period is close to one year, where parallax and scanning patterns can interfere. A model of scan-angle harmonics absorbs half of the Gaia signal, but the 389 d peak survives it.
- Gaia alone prefers a more inclined orbit and a larger mass. The joint inclination depends on the velocity amplitude.

A handful of velocities at a precision of 5 m/s would confirm or refute the planet within one season.

## Reproduce

`python verify.py` refits everything from `data/` with code independent of the search pipeline. `--raw` compares the table with raw Gaia epochs.

[1] Butler et al. 2017, AJ 153, 208. [2] El-Badry et al. 2026, arXiv:2612.30798.
