# A dark lens found blind from the motion of a background star

When a compact object passes in front of a star, its gravity shifts the star's apparent position and makes it slightly brighter. To our knowledge, every microlensing event so far was
noticed through the brightening, or was predicted from the known path of a nearby star. We searched the other way round: through the raw positions of Gaia DR4, for the shift.

B. Jordan published an [independent search of the whole sky by positions alone](https://skydex.org/gaia-dr4-allsky-astrometric-microlensing-acgw-nanograv) on the same day as this node (22 December 2026). It recovers six events of the DR4 list without using their light and names no new certain lens. The star below is not in its published list of 100 candidates.

The first clear hit is Gaia DR4 6054502667204629760, a G = 15 star in the Galactic plane (RA 184.5621, Dec -62.3779).

![Top: position shift per visit with the lens fit. Bottom: the brightening allowed by the positions and the measured light curve.](figure1.png)

## The positions forecast the date and duration of the brightening

We fitted a lens to the positions alone and compared the result with the light curve.

| | Positions only | Brightness only | Both |
|---|---|---|---|
| Closest approach | 2017.027 best fit; 2016.95 to 2017.03 (68%) | 2017.048 +/- 0.018 | 2017.045 |
| Einstein crossing time, for the measured height | 32 to 34 days | 41 +/- 4 days | 37 days |
| Peak brightening | **not fixed: 1.5 to 75 mmag fit equally well** | 15 mmag | 15 mmag |
| Einstein radius | 1.6 to 3.8 mas | | **2.06 +/- 0.16 mas** |

- **What is forecast:** the date, and one duration for each height. With the height matched, that forecast explains the light curve: chi2 146 for 103 points, against 417 for constant brightness and 139 for a free fit.
- **What is not:** the height. A wide pass with a large Einstein radius shifts the star almost exactly like a closer pass with a small one.
- **Chance match:** of 81,850 other Gaia light curves of similar brightness, 1 matches the allowed forecasts better at best fit, and none does averaged over all of them. That rules out coincidence with an unrelated star.
- **False passes: 1 of 6.** The same test on six control stars, with their light curves reflected so that no lens is possible, was passed by one. So the test is far weaker than "1 in 81,850" suggests when a star's motion and brightness are
  both unusual. That control star (6053429131564561536) fades by about 20 mmag for 1.5 years, and an orbit fits its motion better than a lens. A smooth curve describes its brightness better than the forecast does (chi2 144 against 220 for 59
  visits). Our star does the opposite: 190 for the smooth curve, 92 for the lens (58 visits), and a lens beats every orbit. The tests in the next section are therefore needed, not optional.

## Ground-based images hint at the same brightening

The Dark Energy Camera took three red images on 2017 January 20 and 21, a few days after the peak. We compared them with its images from 2014 and 2016, using constant neighbouring stars as the reference.

| Measurement | Star in January 2017 | Forecast | Scatter of other stars treated the same way (68%) | Other stars as bright or brighter |
|---|---|---|---|---|
| Aperture 4 arcsec | +11.3 mmag | +15.2 | 4.3 | 3 of 80 |
| Aperture 8 arcsec | +14.6 | +13.9 | 4.9 | 2 of 65 |
| Fitted star profile | +12.2 | +15.8 | 6.0 | 2 of 55 |
| Mean of the three | **+12.7** | +15.0 | 3.7 | **0 of 39** |

- The cuts were chosen on the other stars alone, before looking at this one. The three rows use the same images, so they are not independent.
- **The neighbour is not the source.** The profile fits separate it: it changed by +27 +/- 22 mmag, while it would need about +80 to cause the signal.
- One 2016 image was left out: its aperture values put the star 48 mmag too faint, but its profile fit is normal. We made that choice after seeing the value; keeping the image would make the brightening larger.

We found three more data sets inside the event window. None is sharp enough alone, and two lean the other way. In units of the forecast (1 = brightening as forecast, 0 = none):

| Data | Amplitude |
|---|---|
| Dark Energy Camera, red, January 2017 (above) | 0.85 +/- 0.25 |
| Dark Energy Camera, blue, April 2017 | 0.5 +/- 0.9 |
| SkyMapper, one night, 2017 March 11 | -0.4 +/- 0.95 |
| ASAS-SN, 834 images, 201 of them near the peak | -1.25 +/- 1.2 |
| **All together** | **0.67 +/- 0.23** |

The four agree with each other (chi2 4.6 for 3 degrees of freedom). If the red error is set by the full spread of the other stars, outliers included, the total becomes 0.50 +/- 0.34. So the ground-based data favour the brightening at
1.5 to 3 sigma. They do not confirm it. ASAS-SN is weak because only 39% of the light in its large pixels comes from this star.

## What we tried in order to break it

| Test | Result |
|---|---|
| No lens | chi2 234.7 for 53 visits, against 29.8 with a lens |
| A faint neighbour that brightened (moves the blended image, no lensing) | 156.5 |
| Any binary orbit, period from 11 days | 47.5, with six more free parameters than the lens |
| Gaia DR4's own reading (`nss_acceleration_astro`, `JerkColour`) | motion that speeds up unevenly, as if pulled by a companion. It uses positions only; the brightening is not explained by it |
| Leave out any one visit | gain in chi2 stays above 150; Einstein radius 1.98 to 2.10 mas |
| 773 quiet stars seen in the same visits | flat to 0.6 mmag, so the brightening belongs to this star |
| Same search on reflected light curves (a star that fades cannot be a lens) | 0 of 6 pass; 2 of 5 real stars pass |

The lens fit has chi2 of 29.8 for about 44 degrees of freedom, so the position errors are overestimated by roughly 20%. We did not rescale them. The chi2 differences above are therefore conservative, and the error of the Einstein radius
is slightly too large.

The other real star that passed, 4097487315379752576, is an irregular variable whose motion an orbit fits better. We do not claim it.

## The lens gives no light

The lens moves away from the star at 19 (17 to 22) mas per year. If it shone, Gaia's raw images of the star would get wider with time since 2017. We measured the width in 852 raw windows against 107 similar stars
observed in the same visits.

![Extra image width against expected separation: the star follows the reference stars, not the line for a normal 0.5 solar mass lens.](figure2.png)

- The lens contributes **-0.5% +/- 0.6%** of the light (error from the scatter of the reference stars). Allowing for every motion that fits, it is below 1.1% (95%), fainter than G = 19.9.
- Artificial companions added to the raw windows are recovered at 84% of their flux; the numbers above include that factor.
- A normal star heavy enough to be this lens would give at least 2.5% in 99% of the allowed solutions.

## What it is

Without light from the lens, the mass is **1.4 solar masses (68% range 0.8 to 2.8)**, at about 1.1 kpc. Parallax is barely detected, so the range depends on the prior, which is flat in the two components of the parallax vector. The search
code uses slightly larger position errors and gives 1.2 (0.7 to 2.3), a light limit of 1.3% and G > 19.7.

Weighting the search code's solutions by how common each kind of object is, we get:

| | Normal star | White dwarf | Neutron star | Black hole |
|---|---|---|---|---|
| Before the light test | 77% | | | |
| After it | **about 1%** | 52% | 20% | 27% |

The last three depend directly on the densities we assumed (0.0045, 0.0005 and 0.0003 per cubic parsec) and are only a guide. The firm statement is that the lens is dark. If it is a white dwarf, the mass is 0.71 (0.60 to 0.90).

**A possible companion.** A G = 17 star lies 2.2 arcsec away. If the lens belongs to it, the lens must move at 25 mas per year in a known direction, and the mass becomes 0.54 +/- 0.05, a typical white dwarf. This
costs 12.5 in chi2 for three constraints, so it is possible but not favoured by the fit.

## What we claim, and what we do not

- **Claim:** to our knowledge, as of 29 December 2026, the first new microlensing event found blind from the shift of a star's position. Jordan's search of the same day found known events this way. We searched Skydex, Zenodo (descriptions of all its December 2026 records on these topics, and the files of about 120 of them), and public GitHub code, by star number and position, and found no other report of this star.
- **The idea is not ours.** [Chen et al.](https://arxiv.org/abs/2301.00822) and [Jankovic et al.](https://arxiv.org/abs/2412.14844) designed such searches for Gaia and tested them on simulated data.
  [A DR4 simulation](https://arxiv.org/abs/2609.10705) expects about 300 events with a detectable shift.
- **Not first:** the first shift caused by a star other than the Sun ([Stein 2051 B](https://doi.org/10.1126/science.aal2879), predicted), or the first isolated dark lens
  ([OGLE-2011-BLG-0462](https://arxiv.org/abs/2201.13296), found by its brightening).
- **In Gaia's own catalogues** the star is marked variable, class "other" (0.98), with a microlensing probability of 2 in a million. It is not in the DR4 microlensing table, whose authors state that
  [no astrometry-only candidates](https://arxiv.org/abs/2612.04044) were considered.
- It is absent from the predicted-event lists of Bramich (2018), McGill et al. (2020) and Mustill et al. (2018). We could not query the lists of Klueter et al., but they need a catalogued lens moving faster than 100 mas per year.

## What could still kill it

- **The star varies a little.** It faded by 5 to 9 mmag in mid 2019. A 15 mmag brightening of its own is possible, but it would have to coincide with the shift.
- **There is no decisive independent light curve.** The ground-based data favour the brightening at only 1.5 to 3 sigma, mostly from two nights. VISTA (VVV/VVVX) has 254 images but none during the event; NEOWISE is good to 20 to 60 mmag
  per visit; TESS observed in 2019. OGLE monitors this part of the plane, and its photometry could settle the matter.
- Colour is no help: the G = 17 neighbour contaminates Gaia's colours. The ratio to the G brightening is 1.2 +/- 0.3 in blue and 0.7 +/- 0.7 in red.
- The event comes from the first 9% of the search files. On the full sky, the same filter passes 16 real stars, 6 of them known events, and 2 upside-down light curves. Of 33 upside-down stars given the forecast test, one passes, and an orbit
  fits that one better than a lens.

## How to test it

The lens should be 190 mas (162 to 223) from the star in early 2027, at position angle 275 +/- 5 degrees, and 247 mas (211 to 290) in 2030. If it belongs to the neighbour: 252 and 328 mas, at 279 degrees. A white dwarf there would be
about 7 to 10 magnitudes fainter than the star, a task for a 30 to 40 m telescope. Existing survey images cannot help: the two were less than 150 mas apart when they were taken, well inside the blur of ground-based images. The next Gaia
release doubles the time span and should reach roughly ten times fainter lens light by the same method.

`verify.py` repeats the fits, the forecast, the light test, the mass and the Dark Energy Camera check from the tables in `data/` (8 minutes; `verify_decam.py` alone takes 20 seconds). The chance-match count, the reflected-star tests, the SkyMapper, ASAS-SN and April 2017 numbers, the object-type table and the companion test come from the search code; the
best 1,000 chance matches are listed in `data/`. Data: ESA Gaia DR4; NOIRLab Source Catalog DR2; DECaPS1; SkyMapper DR4; ASAS-SN Sky Patrol V3 ([Shappee et al. 2014](https://doi.org/10.1088/0004-637X/788/1/48), [Kochanek et al. 2017](https://doi.org/10.1088/1538-3873/aa80d9)); VISTA VIRAC2; NEOWISE; TESS (TGLC).
