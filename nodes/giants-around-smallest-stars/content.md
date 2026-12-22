# Within M dwarfs, giant planets do not become rarer around the smallest stars

Core accretion should struggle to build giant planets around the smallest stars. A standard population model forms them only above 0.5 solar masses unless migration is slowed [1]. Velocity surveys of 0.1 to 0.3 solar-mass stars gave only upper limits, 1.5% at 95% confidence for more than one Jupiter mass inside the snow line [2].

Gaia DR4 allows a count. Gaia's own analysis gives a planet rate only for Sun-like stars [4]. We found no DR4 rate for M dwarfs through 2026-12-22.

![Planets and rates](figure1.png)

*Left: detected planets, the mass at which half of injected planets are found, and the predicted maximum mass at 1 au [3]. Right: corrected rates with 68% intervals. Labels count planets. The 0.3 to 3 and 1 to 13 ranges overlap.*

## Result

Fraction of stars with a planet of period 100 to 1400 days:

| Stellar mass (Sun) | Stars | 0.3 to 3 Jupiter masses | 1 to 13 Jupiter masses |
|---|---|---|---|
| 0.075 to 0.2 | 901 | 8 found, **1.51%** (1.04 to 2.09) | 4 found, **0.47%** (0.28 to 0.74) |
| 0.2 to 0.66 | 1738 | 6 found, **0.64%** (0.42 to 0.93) | 8 found, **0.49%** (0.34 to 0.68) |
| All | 2639 | 14 found, 0.94% (0.71 to 1.21) | 12 found, 0.48% (0.35 to 0.62) |

- For 0.3 to 3 Jupiter masses, the smallest stars have 2.4 times the rate of larger ones (95% range 0.84 to 7.0). Equal rates give such an excess with probability 0.09, so we do not claim a rise. A drop of more than 16% is excluded at 97.5%.
- Above one Jupiter mass the search finds 97% of planets, so that comparison barely depends on corrections: ratio 0.97 (0.27 to 3.0).
- **Scope.** This holds between 0.075 and 0.66 solar masses only. Our companion node "Gaia's planet hosts among brown dwarfs are mostly too bright to be single, and giant planets there are rare" runs the same search from 0.03 to 1.12 solar masses. There the rate for 1 to 13 Jupiter masses grows as host mass to the power 1.0 (0.5 to 1.6 at 95%), or 0.8 (0.3 to 1.4) if one disputed candidate is a planet. The M dwarfs alone are too few to show or exclude that slope.

The eight planets behind the first rate:

| Star | Distance (pc) | Star mass | Period (d) | Planet mass (Jupiter) | Status |
|---|---|---|---|---|---|
| GJ 10655 | 9.7 | 0.09 | 1122 | 0.55 (0.48 to 0.65) | Gaia planet candidate |
| GJ 12714 B | 16.1 | 0.13 | 1145 | 0.50 (0.46 to 0.56) | Gaia planet candidate |
| GJ 13265 B | 11.9 | 0.14 | 276 | 1.08 (1.02 to 1.17) | Gaia planet candidate |
| GJ 11758 | 15.7 | 0.14 | 394 | 0.52 (0.43 to 0.67) | Gaia acceleration only |
| GJ 12961 | 17.0 | 0.16 | 1131 | 0.79 (0.74 to 0.85) | Gaia planet candidate |
| GJ 12664 | 17.5 | 0.16 | 518 | 0.36 (0.32 to 0.41) | Gaia planet candidate |
| GJ 3631 | 13.9 | 0.16 | 1008 | 1.06 (1.03 to 1.10) | Gaia planet candidate |
| GJ 13115 | 14.2 | 0.20 | 437 | 1.16 (1.06 to 1.28) | Gaia planet candidate |

GJ 11758 b appears new as an orbit. Its false-alarm probability is 2e-5 for that star alone and about 7% over the full search, and its period is close to one year, so it needs velocities. Removing it changes no conclusion.

## Method

1. **Sample.** M dwarfs with parallax above 40 mas, G below 16 and at least 22 usable transits: 3354 stars. We keep the 2816 whose residuals after the best orbit look like noise. The cuts use neither RUWE nor Gaia's count of matched transits, which DR4 leaves empty for stars it has already solved as binaries. Of 43 stars in this volume that Gaia lists as planet candidates, 42 were searched, so known hosts were not lost at this step.
2. **Search.** Circular-orbit periodogram, then a Kepler fit. Red stars get a correction for a colour-dependent offset between Gaia's telescopes, learned on other stars.
3. **Cuts.** Stars, detections and injections pass the same ones: signal S above 22, and S above 15 after allowing a free acceleration.
4. **Hidden binaries.** An equal pair can fake a planet because its light centre barely moves. It also blurs the image differently at each scan, so Gaia's CCDs disagree within a transit. We drop the 5% of stars with the largest disagreement. This catches 40 of 40 catalogued red pairs at 44 to 120 mas [5].
5. **Injections.** Five planets in each of 2450 quiet stars, searched with the same code. Completeness is planets measured inside the box over planets injected inside it, so scatter across the edges is included.

## Tests

- **False alarms.** Flipping residual signs per visit predicts 0.3 to 1.7 signals above threshold across the whole sample, at any period and mass. The box holds 20.
- **Threshold.** With S above 30 the first row becomes 1.84% (1.28 to 2.56) and the second 0.52% (0.31 to 0.81).
- **No image cut.** 1.60% and 0.60%.
- **Known planets.** The search recovers TZ Ari b (GJ 83.1), GJ 317 b and GJ 649 b. The image cut removes TZ Ari, a real host, so the cut costs planets as well as binaries.

## What could still be wrong

- **Closer pairs.** The known pairs that validate the image cut are mostly brighter and wider than an equal pair would be here at periods below 500 days. A binary model scaled to the binaries we detect predicts 0.4 to 1.0 fakes among the small-star planets of 0.3 to 3 Jupiter masses before the cut. Removing one leaves the result unchanged.
- **GJ 773 B** (5.9 Jupiter masses, star of 0.17) is 0.5 magnitudes too bright for its colour and is probably such a pair. It counts in the 1 to 13 column.
- **GJ 12531** (1.8 Jupiter masses, star of 0.23) is 0.56 magnitudes too bright for its colour and may be another. It counts in both columns for the larger stars. Without it their rates are 0.53% (0.33 to 0.80) and 0.43% (0.29 to 0.61), and the 0.3 to 3 ratio becomes 2.8 (0.97 to 9.1). Without both stars the 1 to 13 rates are 0.36% (0.20 to 0.60) and 0.43%.
- **GJ 10241** (star of 0.37, 114 days) has an orbit so eccentric that its mass is loosely tied: fits with eccentricity 0.8 to 0.95 are almost equally good and give 6 to 16 Jupiter masses, with a posterior median of 5.4 (4.5 to 7.0). It counts at its best-fit 10.9, as injected planets do. Without it the 1 to 13 rate of the larger stars is 0.43% (0.29 to 0.61).
- **Stellar masses** come from absolute magnitude, with 0.03 dex scatter.
- **Missed systems.** GJ 3512, which has a published giant and a second planet, fails the one-orbit residual cut. The small-star rate is therefore conservative.
- Most of these planets are candidates in Gaia's own catalogue. The new result is the corrected rate.

## Reading

If confirmed, giants around the smallest stars need slower migration, unusually massive disks or direct collapse. The eight planets lie between 0.35 and 1.2 Jupiter masses, around the ceiling of 0.5 to 1.0 that a runaway-accretion model predicts for these stars and orbits [3]. That is suggestive only, since the search loses planets below 0.6.

## Reproduce

`python verify.py` recomputes every rate from `data/` and refits all 24 detected orbits with separate code, and fails if a refit lies more than 2 sigma from the table. `--raw` compares one star with the Gaia archive.

[1] Burn et al. 2021, arXiv:2105.04596. [2] Pass et al. 2023, arXiv:2305.19357. [3] Chachan & Fortney 2026, arXiv:2611.40732. [4] Gaia Collaboration 2026, arXiv:2612.15775. [5] Marquart 2026, arXiv:2612.32202.
