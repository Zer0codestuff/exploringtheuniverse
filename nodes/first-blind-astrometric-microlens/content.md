# A dark lens found blind from the motion of a background star

When a compact object passes in front of a star, its gravity shifts the star's apparent position and makes it slightly brighter. Every microlensing event we could find in the literature was
noticed through the brightening, or was predicted from the known path of a nearby star. We searched the other way round: through the raw positions of Gaia DR4, for the shift.

The first clear hit is Gaia DR4 6054502667204629760, a G = 15 star in the Galactic plane (RA 184.5621, Dec -62.3779).

![Top: position shift per visit with the lens fit. Bottom: the brightening forecast by that fit and the measured light curve.](figure1.png)

## The positions forecast the light curve

We fitted a lens to the positions alone and then opened the light curve.

| | Positions only | Brightness only | Both |
|---|---|---|---|
| Date of closest approach | 2017.03 (2016.95 to 2017.03) | 2017.05 +/- 0.02 | 2017.05 |
| Peak brightening [mmag] | 17.8 best fit, 2 to 13 typical | 15.4 | 15 |
| Einstein crossing time [days] | 31 best fit, 17 to 30 typical | 38 | 37 |
| Einstein radius [mas] | 2.3 to 3.7 | | **2.06 +/- 0.16** |

- The brightening forecast by the best position fit is in the light curve with **0.91 +/- 0.06** of the forecast size. A second, separate code gives 1.02 +/- 0.07.
- The positions fix the date well but the height only loosely: a wide pass with a large Einstein radius looks almost like a closer pass with a small one. "Typical" is the 68% range of all allowed fits.
- **Chance match:** of 81,850 other Gaia light curves of similar brightness, 1 matches the forecast better at its best fit, and none does averaged over all allowed fits. We applied the test to the five stars
  that passed the first stage of the search.

## What we tried in order to break it

| Test | Result |
|---|---|
| No lens | chi2 234.7 for 53 visits, against 29.8 with a lens |
| A faint neighbour that brightened (moves the blended image, no lensing) | 156.5 |
| Any binary orbit, period from 11 days | 47.5, with six more free parameters than the lens |
| Leave out any one visit | gain in chi2 stays above 150; Einstein radius 1.98 to 2.10 |
| 773 quiet stars seen in the same visits | flat to 0.6 mmag, so the brightening belongs to this star |
| Same search on reflected light curves (a star that fades cannot be a lens) | 0 of 6 pass; 2 of 5 real stars pass |

The other real star that passed, 4097487315379752576, fails the forecast test and is an irregular variable. We do not claim it.

## The lens gives no light

The lens moves away from the star at 19 (16 to 22) mas per year. If it shone, Gaia's raw images of the star would get wider with time since 2017. We measured the width in 852 raw windows against 107 similar stars
observed in the same visits.

![Extra image width against expected separation: the star follows the reference stars, not the line for a normal 0.5 solar mass lens.](figure2.png)

- The lens contributes **-0.5% +/- 0.5%** of the light. Allowing for every motion that fits, it is below 1.3% (95%), fainter than G = 19.7. Artificial companions added to the raw windows are recovered at 84% of their
  flux, and the numbers above include that factor.
- A normal star heavy enough to be this lens would give at least 2.5% in 99% of the allowed solutions.

## What it is

Without light from the lens, the mass is **1.2 solar masses (68% range 0.7 to 2.3)**, at about 1 kpc. Parallax is barely detected, so the mass has a long upper tail.

Weighting by how common each kind of object is, we get:

| | Normal star | White dwarf | Neutron star | Black hole |
|---|---|---|---|---|
| Before the light test | 77% | | | |
| After it | **about 1%** | 52% | 20% | 27% |

The last three depend directly on the densities we assumed (0.0045, 0.0005 and 0.0003 per cubic parsec) and are only a guide. The firm statement is that the lens is dark. If it is a white dwarf, the mass is 0.71 (0.60 to 0.90).

**A possible companion.** A G = 17 star lies 2.2 arcsec away. If the lens belongs to it, the lens must move at 25 mas per year in a known direction, and the mass becomes 0.54 +/- 0.05, a typical white dwarf. This
costs 12.5 in chi2 for three constraints, so it is possible but not favoured by the fit.

## What we claim, and what we do not

- **Claim:** to our knowledge, the first microlensing event found blind from the shift of a star's position. The Gaia DR4 microlensing catalogue states that
  ["no astrometry-only candidates"](https://arxiv.org/abs/2612.04044) entered it, and this star is not in it. [A simulation for DR4](https://arxiv.org/abs/2609.10705) expects about 300 events with a detectable shift.
- **Not first:** the first shift caused by a star other than the Sun ([Stein 2051 B](https://doi.org/10.1126/science.aal2879), predicted), or the first isolated dark lens
  ([OGLE-2011-BLG-0462](https://arxiv.org/abs/2201.13296), found by its brightening).
- The star is absent from the predicted-event lists of Bramich (2018), McGill et al. (2020) and Mustill et al. (2018). We could not query the lists of Klueter et al., but they need a catalogued lens moving faster than 100 mas per
  year.

## What could still kill it

- **The star varies a little.** It faded by 5 to 9 mmag in mid 2019. A 15 mmag brightening of its own is possible, but it would have to coincide with the shift.
- **No independent light curve exists for early 2017.** VISTA (VVV/VVVX) has 254 images but none during the event; NEOWISE is good to 20 to 60 mmag per visit; TESS observed in 2019; the ASAS-SN server did not answer. OGLE monitors
  this part of the plane, and its photometry could settle the matter.
- Colour is no help: the G = 17 neighbour contaminates Gaia's colours. The ratio to the G brightening is 1.2 +/- 0.3 in blue and 0.7 +/- 0.7 in red.
- The star is one of the first found in about 9% of the search volume. The false-alarm test will be repeated on the full sky.

## How to test it

The lens should be 190 mas (162 to 223) from the star in early 2027, at position angle 275 +/- 5 degrees, and 247 mas (211 to 290) in 2030. If it belongs to the neighbour: 252 and 328 mas, at 279 degrees. A white dwarf there would be
about 7 to 10 magnitudes fainter than the star, a task for a 30 to 40 m telescope. Existing survey images cannot help: the two were less than 150 mas apart when they were taken, well inside the blur of ground-based images. The next Gaia release doubles the time span and should
reach roughly ten times fainter lens light by the same method.

`verify.py` repeats the fits, the forecast, the light test and the mass from the tables in `data/` (5 minutes). The chance-match count and the reflected-star test come from the search code; the best 1,000 matches are listed in `data/`.
Data: ESA Gaia DR4; VISTA VIRAC2; NEOWISE; TESS (TGLC).
