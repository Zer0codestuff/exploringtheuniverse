"""Text of nodes/giants-around-smallest-stars; the table is built from data/detections.csv"""
import json, pandas as pd; D = 'nodes/giants-around-smallest-stars'; T = json.load(open('nodes/two-planets-nearby-m-dwarfs/node.json')); d = pd.read_csv(D + '/data/detections.csv'); k = d[(d.star_mass < .2) & (d.mass_fit < 3) & d.clean]; assert len(k) == 8 and k.period.notna().all()
rows = '\n'.join('| %s | %.1f | %.2f | %.0f | %.2f (%.2f to %.2f) | %s |' % (r.name, r.distance_pc, r.star_mass, r.period, r.planet_mass, r.mass_lo, r.mass_hi, r.literature) for r in k.itertuples(index=False))
title = 'Giant planets do not become rarer around the smallest stars: a Gaia DR4 count within 25 parsecs'
summary = ('We searched Gaia DR4 epoch astrometry of 2816 M dwarfs within 25 pc for giant planets with periods of 100 to 1400 days and measured what the search misses with 12,250 injected planets. Stars of 0.08 to 0.2 solar masses host planets of 0.3 to 3 Jupiter masses at a rate of 1.5% (1.0 to 2.1), '
 'against 0.6% (0.4 to 0.9) for 0.2 to 0.66 solar masses. For 1 to 13 Jupiter masses the rates are equal: 0.47% and 0.49%. Standard core-accretion models predict giants only above about 0.5 solar masses. The higher rate at low mass is a 1.4 sigma hint; the absence of a steep decline is the result.')
content = f'''# Giant planets do not become rarer around the smallest stars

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

The eight planets behind the first rate:

| Star | Distance (pc) | Star mass | Period (d) | Planet mass (Jupiter) | Status |
|---|---|---|---|---|---|
{rows}

GJ 11758 b appears new as an orbit. Its false-alarm probability is 2e-5 for that star alone and about 7% over the full search, and its period is close to one year, so it needs velocities. Removing it changes no conclusion.

## Method

1. **Sample.** M dwarfs with parallax above 40 mas, G below 16 and at least 22 usable transits: 3354 stars. We keep the 2816 whose residuals after the best orbit look like noise.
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
- **Stellar masses** come from absolute magnitude, with 0.03 dex scatter.
- **Missed systems.** GJ 3512, which has a published giant and a second planet, fails the one-orbit residual cut. The small-star rate is therefore conservative.
- Most of these planets are candidates in Gaia's own catalogue. The new result is the corrected rate.

## Reading

If confirmed, giants around the smallest stars need slower migration, unusually massive disks or direct collapse. The eight planets lie between 0.35 and 1.2 Jupiter masses, around the ceiling of 0.5 to 1.0 that a runaway-accretion model predicts for these stars and orbits [3]. That is suggestive only, since the search loses planets below 0.6.

## Reproduce

`python verify.py` recomputes every rate from `data/` and refits all 24 detected orbits with separate code. `--raw` compares one star with the Gaia archive.

[1] Burn et al. 2021, arXiv:2105.04596. [2] Pass et al. 2023, arXiv:2305.19357. [3] Chachan & Fortney 2026, arXiv:2611.40732. [4] Gaia Collaboration 2026, arXiv:2612.15775. [5] Marquart 2026, arXiv:2612.32202.
'''
assert chr(8212) not in title + summary + content; json.dump(dict(parent_ids=T['parent_ids'], title=title, summary=summary, tag_ids=T['tag_ids']), open(D + '/node.json', 'w'), indent=2); open(D + '/content.md', 'w').write(content)
