# 381 asteroid names in Gaia DR4 are attached to other bodies

![Distance and brightness for the named object and for the body claimed here](figure1.png)

*Left: at the time of the Gaia observation, distance of the object named in DR4 (horizontal) and of the body we claim instead (vertical). Right: predicted minus measured brightness for both. The named objects are typically 10 arcminutes away and 4.5 magnitudes too faint.*

## Result

The Gaia DR4 table of Solar System objects gives 13,631 asteroids by a provisional designation such as "2014 HJ197", because they had no number yet. We asked for each of them: was the named object really at the place that Gaia measured?

For 381 of them (2.8 percent) it was not. What Gaia observed instead:

| What it is | Sources | Observations | Evidence |
|---|---|---|---|
| Another known asteroid | 301 | 3,057 | place within 1.02 arcsec (median 0.17) for all; the speed or the brightness fits too for 287 |
| A moon of Jupiter, Saturn, Uranus or Neptune | 56 | 1,365 | all 189 transits within 0.4 arcsec of a moon (median 0.04) |
| A star | 20 | 176 | no motion inside the transit, and a Gaia DR4 star within 0.2 arcsec |
| Not found | 4 | 33 | the named object was elsewhere, nothing known fits |

Examples:

- **2014 HJ197** is a body of about 3 metres that was seen for two days in April 2014. In DR4 its nine observations of 20 July 2017 are Jupiter's moon **Himalia**: 0.08 arcsec from Himalia, along-scan speed -11.12 +- 0.19 arcsec per hour against -11.20 for Himalia, G = 15.85 against V = 15.55. 2014 HJ197 itself was 548 arcsec away and had V = 32.
- **2024 WF32**, with 192 observations in 28 transits, is **nine moons of Saturn** under one name: Mimas, Enceladus, Tethys, Dione, Rhea, Hyperion, Helene, Telesto and Calypso.
- 20 of the 56 moon sources mix several moons.

## Why it matters

- **Orbits.** Whoever adds the Gaia positions to the ground-based positions of these objects gets a wrong orbit, with the very high weight of Gaia. Six of the names are on the JPL list of objects with a computed, very small chance of impact: 2006 CM10, 2010 GH7, 2013 XU21, 2014 HJ197, 2014 YN and 2015 EO. This does not make any of them more dangerous. It means that the DR4 positions say nothing about them and must not be used for them. DR4 itself publishes no orbit for any of the 381 names.
- **Colours and classes.** 13 taxonomic classes that DR4 publishes under these asteroid names come from spectra of moons (among them Iapetus, Hyperion, Helene, Pasiphae, Carme, Phoebe). For 2024 WF32 and five others the spectrum is a mixture of several moons.
- **Missing data.** The same observations are missing where they belong. For 217 of the 301 asteroids DR4 has a source under the right name; the misfiled positions extend it.
- We searched the DR4 papers that we have as text (about 30) and found none that uses one of the 381 names.

## How to repair it

`wrong_names.csv` has one row per DR4 source: the name in DR4, the kind, the right body, its own DR4 source if there is one, the measured and predicted speed, the brightness and the kind of evidence (`signs`). For moons use `moon_transits.csv`, which gives the moon for every transit, since one source may hold several.

1. Drop the 381 `source_id` from any work on the named objects.
2. Move the observations of kind `asteroid` to `right_body`, except the rows where `signs` says that the speed does not fit (4), and with care where only the place could be tested (10).
3. Move the moon transits to the moon in `moon_transits.csv`.
4. Drop the kinds `star` and `unknown`.

## Method

**Place.** Orbits of 13,627 of the names are in the orbit file of the Minor Planet Center (December 2026). We computed where each was, seen from Gaia. 13,027 agree. For the other 604 we asked JPL Horizons for the place and its uncertainty. A name counts as wrong if the object is off by more than 10 times its uncertainty, or more than 2 magnitudes too faint, or if another known asteroid fits the place much better. This left 383 names. Two of them, 2016 FR14 and 1997 RN7, are only older names of the numbered asteroids that fit, so 381 remain. For another 221 names the orbit is too poor for a decision. **381 is therefore a lower limit.**

**The right body.** We searched all known asteroids and, near planets, all moons that JPL has.

**Second sign.** The place alone could be chance. Two further quantities were not used in the search and are measured by Gaia itself:

- The speed inside one transit, from up to nine CCDs in 40 seconds. It fits the claimed asteroid or moon in 339 of 346 cases, and the named object in 38.
- The brightness. Where Gaia gives G, the claimed body has V within 1 magnitude of it in 163 of 163 cases, the named object in 3.

This second sign was needed. For 7 sources an asteroid passes within 0.4 to 3.2 arcsec, but the speed is zero and a star lies within 0.2 arcsec: these are stars. In four asteroid cases the speed does not fit and no star is there; they are marked and should be seen as unproven.

## Controls

- 2,000 random numbered asteroids: no wrong name. With 95 percent confidence fewer than 0.15 percent of the numbered names are wrong. That still allows several hundred among more than 400,000.
- 3,000 sources moved by 3 arcminutes along their own motion: at the wrong place another known asteroid fits in 0 cases.
- The 38 planetary moons that DR4 lists on purpose as moons: all right, at each of up to 12 tested transits. The 56 sources here are listed as asteroids.

## Possible cause (inference)

DR4 matched detections to orbits by place and orbit uncertainty; the documentation describes no test of brightness (chapter on Solar System objects, section 12.3). 72 percent of the wrong names belong to objects seen in a single opposition, against 4 percent of all unnumbered names in DR4. Such orbits have a huge uncertainty, so almost anything in a large area is compatible with them. A cut on predicted brightness would have removed most cases. We have not seen the software and cannot prove this.

## A related warning

Stars also sit inside sources with a right name. Of the 44,348 transits of unnumbered asteroids for which the speed could be measured, 392 more (0.9 percent) have a speed below 2 arcsec per hour and a Gaia star within 0.2 arcsec. At places moved by 8 arcsec only 0.1 percent of slow transits have one. For those rows the star, not the asteroid, was measured.

## What was known

The DR4 known issues page (read on 23 December 2026) lists two problems of Solar System data: Eros appears twice, and phase angles are in radians. The validation paper (arXiv:2612.02792) warns of names that changed or were merged later. The documentation warns of false pairs among the *unidentified* sources. We found no mention of asteroid names that belong to moons, to other asteroids or to stars, neither there nor in the DR4 papers on small bodies (arXiv:2612.04628, 2612.04578, 2612.05482, 2612.11155) or in a web search. As of 29 December 2026 we also searched Skydex, Zenodo and GitHub: we found several works that give names to the *unidentified* sources of DR4 (the first by [ClaireBookworm](https://github.com/ClaireBookworm/sci-publications/tree/HEAD/sci/publications/02/0267e5407a05164b98c552866a661b39c3d40c419a40f0270b9196d7dcdc8fa9), 3 December 2026), but none that tests the names DR4 did give.

## What could be wrong

- We rely on JPL orbits. If JPL had joined two different objects under one name, a "wrong" name could be the right one. For the 301 pairs the two published orbits are never similar, so an unrecognised identity is unlikely.
- Two of the original 383 were only old names. We checked every designation known to JPL for both bodies of each pair, but an identification published after 23 December 2026 could change a case.
- Three named objects (2016 HN40, 2020 BH31, 2022 TZ3) really were within 1 arcsec, by chance. They were 3.4 to 3.9 magnitudes too faint and their speed does not fit.

## Check

`verify.py` loads the claims, downloads the positions from the Gaia archive and the places from JPL again, repeats the test of place, speed and brightness for every row, and applies it to 277 names outside the table. It does not repeat the search over all 13,631 names. Its cuts differ slightly from the table (it finds a second sign for 283 instead of 287 asteroids).
