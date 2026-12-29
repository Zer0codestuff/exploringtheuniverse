# Waste heat matched to missing light in 489,000 nearby stars: one match, and it is the star's own dust

A structure around a star that catches part of its light must do two things at once. It makes the star fainter, and it gives the caught energy back as heat. Most searches look for the heat, and dust and background galaxies give heat too [3]. This search asks for both in the right proportion, and measures the missing light of each star from its own spectrum. Neither half of the idea is new, see "Earlier work".

![Search](figure1.png)

*Left: stars with infrared heat. Red: where a star with a cover must lie. Right: light missing from the one star that matches, by wavelength.*

## Result

- **No star behaves like a star with a grey cover.** 35 of 489,148 stars give off at least 5% of their remaining light as heat. 25 of them are too bright for a cover by more than 2 sigma.
- **One star passes the full energy test**, and its missing light has the colour of dust. The dust belongs to the star, not to the cloud behind it.
- **Limit:** fewer than 1 star in 38,000 has a cover between 100 and 600 kelvin that catches more than 9% of its light (heat of 10% of the light still seen; 95% limit; 401,044 stars more than 10 degrees from the plane of the Milky Way).

| Heat, compared with the light still seen | Stars with it | Not too bright for a cover | Limit (95%) |
|---|---|---|---|
| 3% | 32 | 11 | 1 in 11,000 |
| 10% | 18 | 3 | 1 in 38,000 |
| 30% | 3 | 1 | 1 in 67,000 |

A star is counted when its measured heat is at least 90% of the value in the first column, and the same rule holds for the artificial covers. These limits count every star in the third column as a possible cover, also the dusty one. Our own earlier node on stars that are too faint adds the case without any heat in this range: fewer than 1 in 63,000 stars is 70% covered, at any temperature of the cover.

## The one match

**Gaia DR4 4404112795931977984** (2MASS J15475261-0129565) is a K dwarf of about 4,400 to 4,500 K, 103 parsecs away.

- **Heat:** 10 times the expected light at 12 micrometres and 93 times at 22 micrometres. This is 31% of the light still seen, at about 127 K. The older IRAS and AKARI satellites saw the same source (F15452-0120), so it is not a WISE error.
- **Missing light:** 0.24 mag from the spectrum test, where 0.30 mag is needed.
- **Colour:** compared with 738 stars of the same temperature, 1.16 mag is missing in visible light (G), 0.74 in J, 0.52 in K and 0.40 at 3.4 micrometres. The star is 0.38 mag too red (4.8 sigma). A solid cover takes all colours alike. Small dust grains take more blue light than red light.

### Whose dust is it?

The star lies in the direction of the L134 cloud, so the dust could be cloud dust between us and the star. It is not:

| Test | Result |
|---|---|
| 3D dust map [4], front to the star | A_V = 0.06 +- 0.02 mag. The cloud begins at the distance of the star and lies mostly at 105 to 120 parsecs. |
| 3D dust map, the whole way through the cloud | A_V = 0.32 +- 0.12 mag |
| What the colour of the star needs | A_V of 0.5 mag (temperature from LAMOST, 4,200 K) to 0.9 mag (temperature from Gaia, 4,500 K), 1.5 to 3 times the whole cloud |
| 45 stars within 3 degrees and nearer than 110 parsecs | None is reddened by more than 0.25 mag in BP-RP. The star has 0.39. |
| 66 stars at 130 to 160 parsecs | 18 are: this is the cloud, behind the star |
| Distant stars just beside the line of sight (37 and 55 arcsec) | reddened by 0.22 and 0.15 in Gaia's own values, less than the star itself (0.30) |
| 22 micrometre source | A point, 0.02 arcsec from the star (chi2 of the point shape 0.71). AKARI finds it 0.03 arcsec from the star at 18 micrometres. It is not a warm piece of cloud. |

A knot of the cloud smaller than the 0.2 degree pixels of the map, exactly in front of the star, is the only way out. It would not explain the heat. The lower value of the reddening is only 1.4 sigma above the whole cloud, so the case rests on three things together: the heat, its position exactly on the star, and the unreddened neighbours.

### What kind of star?

So this is a star with much cool dust of its own, part of it in front of the star. It has no extra light at 3.4 and 4.6 micrometres, so the dust has a hole around the star.

It is **not a newborn star**. One of a few million years would be more than a magnitude brighter. Two public LAMOST spectra (2013 and 2016) show no lithium: the line at 670.8 nm is 0.05 +- 0.04 angstrom stronger than in 40 stars of the same temperature, where stars younger than about 20 million years have 0.3 to 0.6. H-alpha is in absorption as in the same 40 stars (0.71 against 0.80 +- 0.10 angstrom), so there is no infalling gas and no strong activity. The age rests on these spectra: probably more than about 20 million years, when most discs are gone. What is left are rare cases, for example a recent collision of large bodies. This is inference; the disc itself was not seen. The star also fades irregularly, by up to about 30% within weeks (ZTF and ASAS-SN). We follow this up in a separate node.

**Others found this star before us.** Its extra light at 12 micrometres is in the catalogue of 1,047 stars with warm dust by Mizuki et al. (2024) [7]: 34 mJy where 3.7 are expected. In November 2026 M. Fomichev published two sets of data and code on Zenodo: a new search of the whole sky for K and M dwarfs with too much heat, with extra checks of this star, and a set on the star alone, for a research note on a K dwarf with cold, luminous dust and irregular fades [5]. The Skydex collection lists it since December 2026 (R. Sullivan) [6], with a follow-up on old photographic plates by J. Guillochon: the star was 0.6 to more than 1.6 mag fainter between April and August 1950. We found it independently and later, with another method, and learned of this work only after the first version of this text, which wrongly said that nothing was published. The Skydex entry also describes the LAMOST spectra without lithium. What this node adds about the star is the comparison of its missing light with its heat, and the test of whose dust it is.

The spectrum test gives a smaller value (0.24) than the comparison of G magnitudes (1.16) because it uses the colour of the star, and a reddened star is compared with cooler and fainter stars. This also means that the test is blind to part of the light taken by reddening dust, but not to a grey cover.

## Earlier work

As of 29 December 2026, after a search in arXiv, VizieR, Zenodo and Skydex. Most of the work from December 2026 is AI-assisted and not peer reviewed, like this node.

| Who | What | How it differs |
|---|---|---|
| Zackrisson et al. 2018 [8] | stars too faint for their spectrum; the best case had no heat | the missing light first, heat only for the best case |
| Suazo et al. 2022, 2024 [1, 2] | models with heat and dimming together, fitted to stars within 100 and 300 parsecs | the dimming is judged against average stars, not against the star's own spectrum |
| [J. Jewiss](https://doi.org/10.5281/zenodo.25160161), 13 December 2026 | 372,226 stars within 100 parsecs: heat and missing light in separate searches | the two are not matched in energy |
| [R. Pinho](https://doi.org/10.5281/zenodo.25159814), 13 December 2026 | heat of 19,804 stars like the Sun within 100 parsecs: fewer than 1 in 6,500 | also excludes covers of 1%, which we cannot |
| [J. Aparicio](https://skydex.org/gaia-dr4-100pc-dyson-audit-dippers), 14 December 2026 | heat of 329,681 stars within 100 parsecs, none left among stars like the Sun: fewer than 1 in 12,000 | noted before us that a covered star must lie below the main sequence, and that the six last cases of that search lie above it |
| [Troy](https://skydex.org/wise-swarm-excess-limits-206k-nearby-stars), 15 December 2026 | heat of 206,420 stars within 300 parsecs: fewer than 1 in 450 | counts 371 stars with heat as possible covers |
| [O. Colegrove](https://skydex.org/ninety-seven-technology-searches), 25 December 2026, after our first version | about 626,000 stars like the Sun: fewer than 1 in 115,000 turn 90% of their light into heat | nearly complete covers only |

Two of the weaker heat sources in our table are also known: Gaia DR4 1768914166695591296 (D. Jiménez Alba, Skydex, 10 December 2026) and 1281536228726977024 (P. Barbaste, Skydex, 10 December 2026).

What is new here is the match itself: heat and missing light of the same star, in the right proportion, for 489,148 stars, and the limit that follows from it.

## Method

1. **Missing light.** The brightness of each star is predicted from its Gaia spectrum and colour, as in our node on [faint nitrogen-rich dwarfs](../faint-nitrogen-rich-dwarfs/content.md). The scatter is 0.13 mag. That node shows the limits of this method.
2. **Heat.** The light of the bare star at 12 and 22 micrometres follows from its K magnitude, colour and metal content, fitted on one half of the stars (scatter 0.018 mag at 12 micrometres). A heat source is an excess of 5 sigma in AllWISE without a warning flag.
3. **Energy.** The two bands give a temperature and the total heat R, in units of the light still seen. A cover must then dim the star by 2.5 log10(1 + R) magnitudes. A dust ring seen from above, or a galaxy behind the star, adds heat and takes nothing away.
4. **Match.** R of at least 5%, missing light within 2 sigma of the expected value, and more missing than in 99.7% of the stars without heat.

The rules were written down before any infrared excess was looked at. They were set on half of the stars, and the other half was opened once: 11 more strong heat sources, no match. The test of the colour was added after the match was found, before the second half was opened. The limits use a softer rule, also added later: a star counts as a possible cover if it is not too bright by more than 2 sigma.

## Checks

- **Artificial covers** put on real stars are found with at least 90% of their true heat in 74% or more of cases for R of 10% or more, and in 48% or more at 3% (100 to 600 kelvin). The rest are mostly double stars, which are too bright to begin with.
- **The strict match rule is weaker for small covers:** it finds 80% at R = 1, 54% at R = 0.3 and only 4% at R = 0.1. The limits therefore use the softer rule.
- **Chance sources:** 0.28% of positions 45 arcsec beside the stars have an unrelated 12 micrometre source. They are weak, and add heat without dimming.
- **Wrong direction as control:** above 10 degrees from the plane, about 950 stars have a 5 sigma excess and about 140 a 5 sigma deficit. Close to the plane, bright clouds make many of both, so the limits leave it out.

## Limits of this result

- Only single, normal looking dwarfs with good spectra are in the sample. A star whose spectrum is changed by its cover is not.
- The cover is taken to send its heat out equally in all directions, and to take the same share of light in our direction. A thin ring seen from above is not found by the energy test.
- WISE measured in 2010, Gaia from 2014 to 2020. 32 of the 35 strong heat sources are variable.
- Eleven stars with 3% or more stay possible in the energy test alone. They are most likely dusty, but they were not studied one by one.

## Data and check

`stars.parquet` has the missing light and the heat of all stars. `verify.py` downloads Gaia and AllWISE data again for 5,000 random stars and all 35 strong sources, repeats the heat, the artificial covers, the chance sources, the counts, the limits, the colour test the lithium and H-alpha of the star against 12 stars of the same temperature, and the tests of whose dust it is (not the two stars beside the line of sight and AKARI). The dust map along the line of sight is in `dust_on_the_way.csv`. The missing light is taken from the earlier node, where it can be checked.

[1] Suazo et al. 2022, arXiv:2201.11123: fewer than 2 in 100,000 stars within 100 parsecs have a nearly complete cover near 300 K. [2] Suazo et al. 2024, arXiv:2405.02927. [3] arXiv:2607.09460 and arXiv:2607.03619: candidates explained by background galaxies. [4] Edenhofer et al. 2024, arXiv:2308.01295. [5] M. Fomichev 2026, Zenodo, doi:10.5281/zenodo.23975456 (the search) and doi:10.5281/zenodo.24047564 (the star, 8 November). [6] Skydex, skydex.org, entry gaia-dr4-4404112795931977984 and its follow-up century-plates (10 December 2026). [7] Mizuki et al. 2024, AJ 167, 275, arXiv:2404.03907; VizieR J/AJ/167/275, record 860. [8] Zackrisson et al. 2018, arXiv:1804.08351. Data: Gaia DR4, AllWISE, 2MASS, IRAS, AKARI, LAMOST DR7.
