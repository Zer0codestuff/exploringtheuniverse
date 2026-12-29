# No star is mostly covered, and most of the best cases are rich in nitrogen

![Left: stars searched against the light they miss, by class. Right: gravity in the spectrum against faintness, for nitrogen-rich stars, other faint stars, and ordinary stars dimmed on paper.](figure1.png)

*Left: 558,846 dwarf stars by how much fainter they are than their spectrum says. Right: the gravity read from the spectrum. It is the same for nitrogen-rich stars, for faint stars without a clear cause, and for ordinary stars that we dimmed on paper. So it does not tell the mass of any of them.*

## Question

If something covers half of a star, the star looks half as bright, and its spectrum and colour stay the same. Zackrisson et al. (2018) proposed this as a search for giant structures around stars. They had 8,441 stars. Gaia DR4 gives spectra and distances for hundreds of thousands. Do such stars exist? If they do, what are they?

## Result

1. **No star is mostly covered.** Among 558,846 dwarfs none misses more than 0.9 magnitudes (56%) of its light equally at all wavelengths. Fewer than 1 star in 63,000 is 70% covered (95% limit).
2. **59 stars are more than 0.4 magnitudes too faint.** For 44 of them the infrared light is missing by about the same amount. None of these gives extra heat at 12 micrometres. A cover that absorbs light must get warm, and at 150 to 600 kelvin it would shine there.
3. **Most of the best measured ones are one natural kind of star: rich in nitrogen.** 17 of the 44 have strong bands of the molecule CN (above 4 sigma; ordinary stars: 0.5%).
4. **What makes them faint is open.** They can be truly small, or their metal content can be judged wrongly. The gravity in their spectra cannot decide (see below).
5. **They look single and belong to the disc.** Their velocities are constant, and they move like ordinary neighbours of the Sun.

## This kind of star was already known

A public, AI-run project that is not peer reviewed ([DreamScale123/tyc-1463-557-1](https://github.com/DreamScale123/tyc-1463-557-1), December 2026) found 27 CN-strong dwarfs about 0.75 magnitudes below the main sequence with LAMOST spectra. The credit for the class goes there. Two stars are on both lists: Gaia DR4 2860377030053811200, one of the 27, and 3337411930859114368, one of seven edge cases there. The same project had also noted two of our other faint stars, 503157690766684032 (as a near miss, not studied) and 4680412027810359424. H. Wasserbaech ([Skydex](https://skydex.org/dwarfs-too-faint-for-their-distance), first version 23 December 2026) found 39 more faint dwarfs with strong CN and sodium in LAMOST spectra and compares all these lists. What is new here:

- stars found over the whole sky, without the CN band and without any archive value that uses the distance,
- the CN excess in a second instrument at other wavelengths,
- bright and near members, above all StKM 1-522 (36 parsecs, G = 10.7). J. Jewiss had it on a list of 22 unexplained faint stars on 13 December 2026, as needing a spectrum; its strong CN is new,
- a limit on covered stars from their own spectra for 27 times more stars than the search of J. Jewiss.

**Earlier limits on covered stars**, as of 29 December 2026, after a search in arXiv, Zenodo, GitHub and Skydex:

| Who | Stars | Limit (95%) |
|---|---|---|
| Zackrisson et al. 2018 | 8,441, the first search of this kind | their best case, TYC 6111-1162-1, is a double star |
| DreamScale123, 7 December 2026 | LAMOST and Gaia, from the gravity in the spectra | fewer than about 6 in 100,000 are normal-size stars that hide half or more |
| J. Jewiss, 13 December 2026 ([Zenodo](https://doi.org/10.5281/zenodo.25160161)) | 20,854 stars of types F, G and K within 100 parsecs | fewer than 14 in 100,000 hide 90% |
| *this node*, 24 December 2026 | 558,846 | fewer than 1.6 in 100,000 hide 70% |
| H. Wasserbaech, 23 December 2026, compared with ours later | 783,289, LAMOST | fewer than about 1 in 8,000 hide 90% |

## A test that failed: the gravity

A star with the same colour and half the light has half the surface. If its mass is normal, its gravity is twice as high. So the gravity could show the mass. We measured it, and a first version of this text claimed 54% of the normal mass. An audit stopped that claim. Here is why it is wrong.

| Gravity from Gaia spectra | Stars | Above ordinary dwarfs [dex] | Small star of normal mass | "Mass" |
|---|---|---|---|---|
| Nitrogen-rich | 11 | 0.00 +- 0.02 | +0.27 | 54% |
| No clear cause, CN not strong | 10 | -0.02 +- 0.03 | +0.23 | 56% |
| Not faint in the infrared | 8 | +0.08 +- 0.04 | +0.23 | 71% |
| Ordinary stars, dimmed on paper by 0.4 to 0.9 magnitudes | 3,000 | 0.00 | +0.26 | 55% |

The last row has a normal mass by construction and still gives 55%. The test only repeats that the spectrum looks ordinary while the star is faint. It would give the same answer for a star with a wrong metal content.

**LAMOST does not help.** 205 stars of our sample are more than 0.45 magnitudes too faint for their LAMOST temperature and metal content. Their LAMOST gravity is +0.01 +- 0.01, where small stars of normal mass would have +0.22. Either most of them are faint only because of wrong values, or this gravity does not follow the size. For 10 stars of the earlier list there are enough ordinary main sequence stars to compare with. Their gravity is +0.05 +- 0.04, where small stars of normal mass would have +0.37. The same objection holds for them. We make no statement about the mass.

## What could make the nitrogen-rich stars faint

- **They are truly small.** This needs an unusual interior, for example extra helium from matter that went through hydrogen burning. The project named above proposed this and estimates a helium share of about 40 to 50%, as high as in the most helium-rich globular cluster stars or higher. Nothing here measures helium or size.
- **They are poor in metals, and strong CN hides it.** Stars poor in metals are fainter at the same colour. But 13 of the 17 are more than 0.1 magnitudes fainter even than ordinary dwarfs with only 25 to 35% of the metals of the Sun. Their listed metal content is 1 to 3 times that of the Sun. The error would have to be large.
- **Not a wrong distance:** it agrees in both halves of the mission.
- **Not a globular cluster origin**, where nitrogen-rich stars are common: they move like the disc (vertical velocity spread 16 km/s; ordinary stars of the same kind 15 km/s).
- **Not a close white dwarf companion:** their velocities are constant (median scatter 2 km/s in 31 to 75 visits, equal to the errors). Wide orbits are not excluded: our sample leaves out stars with poor astrometry, which removes many of them. The same project excluded close companions for five of its own stars.

A spectrum with high resolution would settle iron, nitrogen, carbon and gravity. The nearest stars are bright enough for a small telescope.

## The stars without a clear cause

26 stars are too faint in all bands and show neither CN above our frozen limit nor another odd line. 10 of them have CN stronger than 97% of ordinary stars, so they may be the same kind with noisier spectra. For the others a wrong metal content or noise in the spectrum is likely, but not shown. We count all of them as possible covered stars in the limits:

| Share covered | Stars in which it would show | Left over | Fewer than (95%) |
|---|---|---|---|
| 40% | 257,000 | 25 | 1 in 7,300 |
| 50% | 260,000 | 9 | 1 in 16,000 |
| 60% | 232,000 | 1 | 1 in 48,000 |
| 70% | 190,000 | 0 | 1 in 63,000 |
| 80% | 120,000 | 0 | 1 in 40,000 |
| 90% | 45,000 | 0 | 1 in 14,000 |

15 more stars are too faint in visible light only, or by another amount in the infrared. They are not covered by something that blocks all colours alike. The most extreme one (Gaia DR4 1981966229871242368, 1.1 magnitudes) moves at 166 km/s and is even fainter in the infrared: probably an old star poor in metals whose listed metal content is wrong.

The seven objects of Hephaistos (arXiv:2405.02927) were proposed as stars covered to 3 to 16%. That is below our reach.

## Method

- **Sample:** Gaia DR4 dwarfs within 500 parsecs with a distance better than 3.5%, spectrum S/N above 20, clean images and astrometry (RUWE below 1.25), colour BP-RP 0.85 to 1.9.
- **Brightness from the spectrum:** each spectrum is reduced to 52 numbers. A regression on these and the colour predicts the absolute magnitude to 0.05 to 0.07 magnitudes. It uses no distance of the star itself and no archive value for temperature or gravity.
- **Rules first:** limit, tests and classes were written down before the second half of the stars was opened. The first half gave 30 stars, the second 29.
- **Distances:** checked in both halves of the mission, and with an extra yearly orbit as a free term.
- **One false alarm:** the only star with extra heat (22 micrometres) has an active galaxy 18 arcseconds away.

## What could still be wrong

- The classes with and without strong CN are separated by a limit of 4 sigma. Stars near it can be in the wrong class.
- A spectrum with unusual lines can mislead the predicted brightness. The nitrogen-rich stars could be such a case.
- The prediction also uses lines that depend on gravity. A small star with a visibly higher gravity would be predicted fainter and would show a smaller deficit. So the search prefers stars with an ordinary gravity.
- A star that is covered evenly and also shows strong CN would be counted as nitrogen-rich here. If all 17 were counted as possible covered stars, the limits at 40% and 50% would be weaker by less than a factor of 2. At 60% and more nothing would change.

## Data and check

`candidates.csv` lists the 59 stars with all measurements, `lamost_match.csv.gz` the 10,615 stars with LAMOST values, `stars.parquet` all stars searched. `verify.py` selects 1/8 of the sample again in the Gaia archive, reads the spectra and single velocities of the candidates from the Gaia files, measures offset, CN and gravity again, dims ordinary stars, and repeats the 2MASS and LAMOST steps. The regression itself is shipped, not trained again. All 250 million published spectra were read.

References: Zackrisson et al. 2018 (arXiv:1804.08351), Gaia DR4 spectra (arXiv:2612.05093), Gaia DR4 parameters (arXiv:2612.03724), LAMOST DR7 (VizieR V/156), 2MASS, AllWISE.
