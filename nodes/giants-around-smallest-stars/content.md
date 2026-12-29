# Within M dwarfs, planets of 0.3 to 3 Jupiter masses do not become rarer around the smallest stars

Core accretion should struggle to build giant planets around the smallest stars. A standard population model forms them only above 0.5 solar masses unless migration is slowed [1]. Velocity surveys of 0.1 to 0.3 solar-mass stars gave only upper limits, 1.5% at 95% confidence for more than one Jupiter mass inside the snow line [2].

Gaia DR4 allows a count. Gaia's own analysis gives a planet rate only for Sun-like stars [4]. We found no completeness-corrected DR4 rate for M dwarfs through 2026-12-23. A study of Gaia's planet catalogue [6] reports a near absence of giant planets around stars below 0.6 solar masses. It names two possible reasons: the catalogue's selection, or a mass limit for planets that falls steeply with stellar mass. Our search does not use that selection.

As of 29 December 2026 we found no earlier rate against stellar mass within M dwarfs from DR4 (searched: Zenodo, Skydex, arXiv, Flywheel). A Skydex entry of 16 December gives mass limits for 1,197 M dwarfs within 20 pc, but no rate ([link](https://skydex.org/gaia-dr4-life-m-dwarf-companion-limits)). Single planets of our list were studied by others: LP 655-48 b (GJ 10655) by Kronander on 16 December, before us, with 0.50 Jupiter masses and 1134 days ([Skydex](https://skydex.org/lp-655-48-gaia-dr4-cold-giant)); GJ 12961 b (G 261-23) by Mitra and Cao on 28 December, after us, with 0.91 (+0.13, -0.11) Jupiter masses and 1163 days ([Zenodo](https://doi.org/10.5281/zenodo.25738294)).

**Correction of 29 December 2026.** The first version divided the planets by all 2727 stars. In 372 of them (10% of the small stars, 15% of the larger ones) another companion or an unexplained signal hides any planet, and our injected planets were never placed in such stars. They no longer count, so every rate is 11 to 24% higher than before: 1.48% is now 1.65% for the smallest stars, 0.71% is now 0.84% for the larger ones. No planet was added or removed and the conclusion stands, but the hint of a rise towards small stars is a little weaker (ratio 2.0 instead of 2.1). We also added a check on known planets that the first version lacked.

![Planets and rates](figure1.png)

*Left: detected planets, the mass at which half of injected planets are found, and the predicted maximum mass at 1 au [3]. Right: corrected rates with 68% intervals. Labels count planets. The 0.3 to 3 and 1 to 13 ranges overlap.*

## Result

Fraction of stars **without another signal** that have a planet of period 100 to 1400 days:

| Stellar mass (Sun) | Stars searched to the end | 0.3 to 3 Jupiter masses | 1 to 13 Jupiter masses |
|---|---|---|---|
| 0.075 to 0.2 | 823 | 8 found, **1.65%** (1.14 to 2.29) | 3 found, **0.40%** (0.22 to 0.66) |
| 0.2 to 0.66 | 1532 | 7 found, **0.84%** (0.56 to 1.19) | 8 found, **0.55%** (0.38 to 0.77) |
| All | 2355 | 15 found, 1.12% (0.86 to 1.43) | 11 found, 0.49% (0.36 to 0.65) |

Divided by every star of the sample, the numbers are 1.48% and 0.71% (0.3 to 3 Jupiter masses) and 0.35% and 0.47% (1 to 13). Those are lower limits, because they assume that no star with another companion has such a planet.


- For 0.3 to 3 Jupiter masses, the smallest stars have 2.0 times the rate of larger ones (95% range 0.72 to 5.5). Equal rates give such an excess with probability 0.14, so we do not claim a rise. A drop of more than 28% is excluded at 97.5%.
- **The eight small hosts are single stars.** Two similar stars in orbit would stretch Gaia's image along the line that joins them. The raw image windows show no stretch for any of the eight: the second light f(1-f) is at most 0.02 +- 0.02, where a pair on the same orbit would show 0.14 to 0.24. These companions are dark.
- Above one Jupiter mass the search finds 97% of planets, so that comparison barely depends on corrections: ratio 0.72 (0.17 to 2.4).
- **Scope.** This holds between 0.075 and 0.66 solar masses only. Our companion [node on brown dwarf hosts](../gaia-brown-dwarf-planets-are-twins/content.md) runs the same search from 0.03 to 1.12 solar masses. There the rate for 1 to 13 Jupiter masses grows as host mass to the power 1.1 (0.6 to 1.7 at 95%), or 1.3 (0.7 to 2.0) if one brown dwarf's companion is not a planet. The M dwarfs alone are too few to show or exclude that slope.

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

1. **Sample.** M dwarfs with parallax above 40 mas, G below 16 and at least 22 usable transits: 3462 stars. We keep the 2913 whose residuals after the best orbit look like noise. Gaia's main table gives no parallax for most stars with an acceleration or a poorly constrained orbit; we took those 131 from its table of single-star solutions. The 108 that our first version missed add one planet to the table and change no rate by more than half its error. The cuts use neither RUWE nor Gaia's count of matched transits, which DR4 leaves empty for stars it has already solved as binaries. Of 43 stars in this volume that Gaia lists as planet candidates, 42 were searched, so known hosts were not lost at this step.
2. **Search.** Circular-orbit periodogram, then a Kepler fit. Red stars get a correction for a colour-dependent offset between Gaia's telescopes, learned on other stars.
3. **Cuts.** Stars, detections and injections pass the same ones: signal S above 22, and S above 15 after allowing a free acceleration.
4. **Hidden binaries.** An equal pair can fake a planet because its light centre barely moves. It also blurs the image differently at each scan, so Gaia's CCDs disagree within a transit. We drop the 5% of stars with the largest disagreement. This catches 40 of 40 catalogued red pairs at 44 to 120 mas [5]. The two pairs that pass it but show a second star in the raw windows are dropped as well.
5. **Raw windows.** For every signal we measure the along-scan width of each CCD image against 198 quiet M dwarfs, and fit the width that an equal pair on the detected orbit would add. The same fit on 60 reference stars gives the error. Of 30 signals up to 40 Jupiter masses, 18 are single, 6 are pairs and 6 stay open; four stars are too bright for this test.
6. **Injections.** Five planets in each of 2450 quiet stars (no signal with a false-alarm probability below 1%), searched with the same code. A star enters the rates only if it is quiet in this sense or if the planet itself is its signal. Completeness is planets measured inside the box over planets injected inside it, so scatter across the edges is included.

## Tests

- **False alarms.** Flipping residual signs per visit predicts 0.3 to 1.7 signals above threshold across the whole sample, at any period and mass. The box holds 20 counted planets.
- **Threshold.** With S above 30 the 0.3 to 3 rates become 2.02% (1.40 to 2.80) and 0.58% (0.35 to 0.92).
- **No image cut and no window cut.** 1.76% and 0.80%.
- **Known planets, counted: found 1 of 5, expected 3.5 +- 0.8.** Five stars of the sample have a published velocity planet of 0.3 to 13 Jupiter masses in our period range. Only GJ 317 b is found. In three stars a stronger signal of longer period hides the planet: GJ 3512, HD 113538 and TYC 2187-512-1. Such stars are the ones that no longer count. The fifth, HIP 79431 b, gives S = 15 where 80% of similar injected planets pass 22. So our rates hold for giants without another strong companion, and say nothing about the others. Two stars are too few to test the completeness itself.
- **Known planets, others.** The search also recovers TZ Ari b (GJ 83.1) and GJ 649 b, whose published masses lie below 0.3 Jupiter masses. The image cut removes TZ Ari, a real host, so the cut costs planets as well as binaries.

## What could still be wrong

- **Pairs.** GJ 773 B (5.8 Jupiter masses if dark), counted in our first version, is a pair: second light 0.23 +- 0.04. So are GJ 11062, GJ 11045 and Gaia DR4 779689606794219136, which the image cut had already removed. GJ 11045 was announced on 28 December 2026 as a planet of 9.3 Jupiter masses (Gaia-ASOI-00037 b, [Zenodo](https://doi.org/10.5281/zenodo.25738294)). The raw images speak against that: they show a second light of 0.17 +- 0.03, as a pair of similar stars would, where a planet gives zero. GJ 12531, suspected because it is 0.56 magnitudes too bright for its colour, is single (0.016 +- 0.012).
- **Open hosts.** GJ 1080 A and GJ 10241 have orbits too small for the window test, and GJ 317, GJ 649, GJ 11605 and Gaia DR4 1699770557644460160 are too bright for it. GJ 317 b and GJ 649 b are confirmed by velocities. The others count only for stars above 0.2 solar masses.
- **The added planet**, around Gaia DR4 1699770557644460160 (0.53 solar masses, 23.5 pc), has a period close to the end of the range: 1464 days (1321 to 1777) and 0.37 Jupiter masses (0.31 to 0.46). It counts at its best fit, 1329 days and 0.66.
- **GJ 10241** (star of 0.37, 114 days) has an orbit so eccentric that its mass is loosely tied: fits with eccentricity 0.8 to 0.95 are almost equally good and give 6 to 16 Jupiter masses, with a posterior median of 5.4 (4.5 to 7.0). It counts at its best-fit 10.9, as injected planets do. Without it the 1 to 13 rate of the larger stars is 0.41% (0.28 to 0.58).
- **Stellar masses** come from absolute magnitude, with 0.03 dex scatter.
- **Missed systems.** GJ 3512, a small star with a published giant on 203 days, does not count: our search sees only the longer signal of its second companion.
- Most of these planets are candidates in Gaia's own catalogue. The new result is the corrected rate.

## Reading

If confirmed, giants around the smallest stars need slower migration, unusually massive disks or direct collapse. The eight planets lie between 0.35 and 1.2 Jupiter masses, around the ceiling of 0.5 to 1.0 that a runaway-accretion model predicts for these stars and orbits [3]. That is suggestive only, since the search loses planets below 0.6.

## Reproduce

`python verify.py` recomputes every rate from `data/` and repeats the window test for 30 signals, refits all 26 detected orbits with separate code, and fails if a refit lies more than 2 sigma from the table. `--raw` downloads the epochs of one star and the raw image windows of two (one single, one pair) and measures them again.

[1] Burn et al. 2021, arXiv:2105.04596. [2] Pass et al. 2023, arXiv:2305.19357. [3] Chachan & Fortney 2026, arXiv:2611.40732. [4] Gaia Collaboration 2026, arXiv:2612.15775. [5] Marquart 2026, arXiv:2612.32202. [6] Chachan, Blunt & Fortney 2026, arXiv:2612.33023.
