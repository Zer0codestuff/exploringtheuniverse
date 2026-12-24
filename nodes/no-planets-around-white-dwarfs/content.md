# Raw data support none of Gaia's leading white dwarf planet candidates

Do giant planets survive the death of their star at a few au? Gaia DR4 seemed to offer the first answers. Its candidate catalogue lists 14 companions of white dwarfs [1], and rates four as more likely planets than not. We tested all 14 on the raw epoch astrometry and ran a search of our own.

![Three tests](figure1.png)

*Left: EGGR 199 drifts along its own direction of motion, as an approaching star must. Middle: the two stars of Stein 2051 accelerate toward each other (arrows: measured, perspective removed). Right: 95% limits on planets at 1 to 5 au.*

## The four best candidates

| Star | Catalogue probability of a planet | Catalogue period | What the raw epochs show |
|---|---|---|---|
| Stein 2051 B | 0.99999 | 2011 d | Pull of Stein 2051 A |
| VVV J141159.32-592045.7 | 0.97 | 10.6 d | Not significant |
| van Maanen 2 | 0.96 | 6.24 d | No acceleration, no significant orbit |
| EGGR 199 | 0.78 | 1896 d | Perspective |

**EGGR 199 (16.4 pc).** A star that approaches us appears to speed up across the sky. EGGR 199 moves 3.6 arcsec per year, and Gaia's solution assumed a velocity of zero (`rv_used_in_astrometry` = 0).

- One extra parameter along the motion lowers chi2 from 127.1 to 64.2 for 84 transits. The catalogue orbit then adds 10.7 for seven parameters (p = 0.11).
- The implied velocity is **-159 ± 20 km/s**, and both telescopes agree (-170 ± 27 and -154 ± 31). The space velocity of Gl 699.1, another name of this star, in Fuchs & Jahreiss 1998 [5] implies -199 km/s, 2 sigma away. Their paper does not say how it was measured. Across the motion the acceleration is -15 ± 9 µas/yr².
- With its 280 km/s sideways, the star moves at about 320 km/s relative to the Sun.

**Stein 2051 B (5.5 pc).** A constant acceleration lowers chi2 from 116.2 to 37.8 (69 transits).

- With perspective removed, B accelerates by 62 ± 8 µas/yr² within 8° of the direction to its red dwarf companion A, 10.4 arcsec away.
- A accelerates by 176 ± 10 µas/yr² within 5° of the direction to B. A planet around B could not do that.
- The two pulls give a mass ratio of 2.9 ± 0.4. An independent study of this binary found 2.37 (+0.41, -0.28) [2].

**van Maanen 2 (4.3 pc).** The catalogue combines a 6.24 d orbit with an acceleration of 1330 µas/yr² along the star's motion. The epochs give 14 ± 12 µas/yr². Gaia's solution assumed a velocity of +263 km/s for this star (`rv_used_in_astrometry`), while its own epochs require -5 ± 5 km/s. The +263 was already contradicted by Hipparcos and EDR3 positions, which gave -12 ± 7 [4]. The wrong value distorts the fit (RUWE 2.5) that the orbit search started from. Such an acceleration would also have changed the proper motion by 2 mas/yr between DR3 and DR4, whose values agree to 0.1. At the catalogue period, random sign flips do as well 47% of the time.

**VVV J1411-5920 (14.4 pc).** An orbit at 10.6 d lowers chi2 by 32.5, but one at 2.9 d does better, and 6% of sign-flipped data sets reach the same gain somewhere between 1.5 and 3000 d.

## The other ten

- **No significant signal in a blind search:** LHS 1126, EC 09395-1518 and GALEX J0546-2034.
- **Real signals, nature open:** PG 0945+246, 2MASS J1840+3950, L 279-25, Gaia DR4 2055988582479610240, GALEX J1756-6120 and MCT 0128-3846. The catalogue's minimum masses for most are 17 to 30 Jupiters, and a second white dwarf of similar brightness fits as well. MCT 0128-3846 has a period of 61 d, close to Gaia's 63 d scanning cycle.
- **LP 579-33** has a massive companion on an orbit longer than the data. The catalogue period is not secure.

## How common are such planets?

We searched 950 white dwarfs: 450 brighter than G = 16.6, and 500 fainter ones within 40 pc. No planet-mass orbit passes our threshold. Eight synthetic planets in each of 888 quiet stars, searched with the same code, give the limits for 1 to 5 au:

| Planet mass (Jupiter) | Planets recovered | Upper limit (95%) |
|---|---|---|
| 1 to 3 | 15% | 2.3% |
| 3 to 13 | 58% | 0.6% |
| 1 to 13 | 40% | **0.9%** |

Within 20 pc recovery reaches 84% for 1 to 13 Jupiters, and the limit is 3.9% (91 stars).

This is what engulfment predicts: a red giant clears its inner few au, and survivors move outward. One simulation expects surviving planets only beyond 1.6 au, about 90% of the detectable ones at 3 to 3.9 au [3].

## Limits

- **Sample.** White dwarfs were chosen by position in the colour-magnitude diagram and brightness, not by RUWE or number of matched transits, which DR4 leaves empty for stars it has already solved as binaries. Such stars entered as often as others: 23 of 44 (52%) against 490 of 961 (51%) for G below 16 within 62 pc. The sample is incomplete, but not against stars with companions.
- We cannot exclude a small planet hidden below our threshold in any of these stars. We show that two of the four published signals and the acceleration of van Maanen 2 have other explanations; the orbits of van Maanen 2 and VVV J1411-5920 are not significant.
- **EGGR 199 can be settled with one modern spectrum.** Our velocity plus roughly 25 km/s of gravitational redshift predicts a line shift of about -135 km/s; the 1998 space velocity implies -199, or about -174 if the redshift was already removed. Either value makes perspective the main part of the signal.
- Occurrence limits assume masses spread evenly in the logarithm, 0.6 solar masses per star, and randomly oriented orbits.
- Stars with strong non-planetary signals were left out of the injections (62 of 950).

## Reproduce

`python verify.py` recomputes every number from `data/`. `--raw` compares EGGR 199 with a fresh download from the Gaia archive.

[1] Gaia Collaboration, Sozzetti et al. 2026, arXiv:2612.15775, section 10.4. [2] Giovinazzi et al. 2026, arXiv:2611.41878. [3] Sanderson et al. 2022, as summarised in [1]. [4] Lindegren & Dravins 2021, arXiv:2105.09014. [5] Fuchs & Jahreiss 1998, arXiv:astro-ph/9708209.
