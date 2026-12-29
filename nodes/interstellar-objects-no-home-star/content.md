# Gaia DR4 finds no home star for 1I, 2I and 3I

An interstellar object that was thrown out of a planetary system should once have been very near its home star, moving away from it slowly. I traced the three known interstellar objects back
15 million years and compared their paths with every Gaia DR4 star that has a usable velocity (34.9 million).

**Result: none of the three has a credible home star.** The number of close passes, and the slowest of them, are what chance gives. As of 29 December 2026 we found no earlier search with DR4 on arXiv, Zenodo or Skydex.

| Object | Passes inside 1 pc (expected number) | Same, control paths | Slowest pass | Slowest, control paths (median) | Closest pass |
|---|---|---|---|---|---|
| 1I/'Oumuamua | 22.9 | 28.7 +/- 5.2 | 9.3 km/s | 11.2 km/s | 0.22 pc, 76 km/s |
| 2I/Borisov | 35.2 | 31.2 +/- 3.5 | 18.6 km/s | 13.7 km/s | 0.07 pc, 38 km/s |
| 3I/ATLAS | 34.1 | 28.6 +/- 6.5 | 18.8 km/s | 21.1 km/s | 0.37 pc, 49 km/s |

Planets eject comets at a few km/s. No object has a likely pass inside 1 pc slower than 9 km/s.

## Method

- **Paths.** Arrival directions and speeds come from JPL Horizons vectors for the year 1800, before the planets act: 1I 26.39 km/s from RA 279.50, Dec +33.86; 2I 32.28 km/s from 32.80, +59.44;
  3I 57.97 km/s from 295.04, -19.07.
- **Stars.** Straight lines select 31,690 stars that pass within 12 pc of a path. Those with velocity signal-to-noise above 5 are then integrated in a Milky Way potential, with 200 draws of their
  measurement errors. "Expected number" is the sum of the probabilities of a pass inside 1 pc.
- **Controls.** For each object, 30 imaginary objects with the same velocity, displaced by 4 to 9 pc. They meet the same streams of stars, so they show what chance looks like.

## Checks

- The known pass of 2I by Ross 573 ([Bailer-Jones et al. 2020](https://arxiv.org/abs/1912.10213): 0.07 pc, 0.91 Myr ago) is recovered at 0.09 pc, 0.89 Myr ago.
- The arrival direction and speed of 3I match [arXiv:2509.07678](https://arxiv.org/abs/2509.07678). That DR3 study and [arXiv:2509.03361](https://arxiv.org/abs/2509.03361) also found no origin.
- 40 random stars of the table agree with the Gaia archive.

## Limits

- **Most stars are missing.** For 0.1 stars per cubic parsec, about 210 (1I) to 300 (3I) stars should pass within 1 pc in 15 Myr, counting the motions of the stars themselves. DR4 velocities cover 10 to 15% of them, mostly the brighter ones.
- **Distances blur with time.** A velocity error of 0.2 km/s becomes 1 pc after 5 Myr. Older ejections cannot be traced.
- **Companions were not modelled.** An unseen companion can shift the velocity of a single star by more than its error.

## Reproduce

`verify.py` rebuilds the paths from JPL Horizons and repeats the search and the controls in about 10 minutes. `encounters.csv` lists every pass inside 1 pc with a probability above 10%.
