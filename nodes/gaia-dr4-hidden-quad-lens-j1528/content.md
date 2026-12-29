# A four-image gravitational lens found inside a single Gaia source: SDSS J1528+3637, whose two bright images are 0.08 arcsec apart

A galaxy in front of a quasar can bend its light into four images. About one quasar in a few thousand is lensed, and the rare cases where two images almost merge are the most strongly magnified. Such a pair is too tight for survey telescopes on the ground, and Gaia's catalogue lists it as one star-like source.

The raw Gaia DR4 data hold more than the catalogue. For sources fainter than G = 16 they contain the small image strips of every passage. We fitted these strips for quasars whose shape looks odd in the catalogue, and found that **SDSS J152846.73+363751.5** (Gaia DR4 1375260416649354240, G = 19.28, z = 2.41) consists of two equal points 80.9 mas apart. The rest of the lens was then predicted, searched for in public archives, and found.

![Images, light curves and spectrum of the lens](figure1.png)

*Top: a CFHT image of 2017; the same image after removal of the bright pair and the galaxy, which leaves images 3 and 4; and the pair seen by Gaia. Bottom left: brightness of A and B in Gaia's images. Images 3 and 4 and the galaxy were measured in two r images only, of early 2016 and July 2017, and are drawn from the level of A and B in 2016. Bottom right: the galaxy's spectrum.*

## The evidence

1. **One source, seen twice.** Over 4.7 years A and B both change by a factor of about two, and always together: correlation 0.89, while their ratio B/A = 0.92 stays constant within 4.5%. We drew 10,000 pairs of unrelated quasars from 438 real Gaia light curves and measured them with the same dates and errors. None was as steady and as well correlated. When only strongly variable quasars were drawn (29 light curves), 4 of 10,000 were.
2. **A galaxy in front.** The Legacy Surveys image shows a red galaxy next to the quasar. DESI DR1 took a spectrum of it. The spectrum contains quasar light at z = 2.41 and, once that is removed, an old galaxy at z = 0.484 with calcium, G band, magnesium and sodium absorption (chi2 gain 308 from narrow features alone; the next best redshift gains 72). The DESI pipeline gives 0.4838 independently.
3. **Images 3 and 4.** Two CFHT exposures of 24 and 25 July 2017 (seeing 0.6 arcsec) show two more points, each in both exposures.
4. **They vary with the quasar.** The Legacy Surveys r image was taken between February and April 2016 with another telescope. From 2016 to 2017 the pair faded by 0.65 mag, image 3 by 0.72 (+/- 0.05), image 4 by 0.64 (+/- 0.09). The galaxy changed by 0.06 mag. Gaia itself measures 0.63 mag for the pair between the same seasons. Unrelated objects would not follow the quasar.
5. **A simple lens fits.** An isothermal ellipsoid at the galaxy plus a weak outer shear reproduces the four positions (chi2 = 0.7). It also gives the brightness of images 3 and 4, which the fit did not use: 0.034 and 0.021 of the pair, measured 0.041 and 0.024.

| | East of the pair (arcsec) | North (arcsec) | r (July 2017) |
|---|---|---|---|
| A + B (81 mas apart, direction 209.5 deg) | 0 | 0 | 19.56 |
| Galaxy | -0.821 +/- 0.004 | +0.382 +/- 0.005 | 20.23 |
| Image 3 | -1.387 +/- 0.012 | -0.420 +/- 0.011 | 23.04 |
| Image 4 | -1.109 +/- 0.020 | +1.150 +/- 0.020 | 23.6 |

## What was predicted and what was not

The order of the steps matters, so here it is in full:

- Predicted from the Gaia pair alone, before any image was looked at: a lens galaxy and a fainter third image about 1 arcsec away.
- Predicted with a lens model, after the galaxy's catalogue position was known and before the CFHT images were looked at: two more images, 4.1 and 4.8 mag below the pair. Found: 3.5 and 4.0 mag below.
- Image 4 was found inside the predicted 68% range. Image 3 was 1.6 sigma too far west in the prediction, because the Legacy Surveys catalogue places the galaxy 0.4 arcsec too far from the quasar: it had merged the galaxy with images 3 and 4 into one long object.
- That first model asked for a galaxy with a velocity dispersion of 262 km/s, more than its luminosity suggests (about 170 to 225). With the correct position the value is 215.
- Not predicted: the angle between the pair and the galaxy. It fits a lens, but it was noticed only afterwards.

## The lens

| Quantity | Value (68%) |
|---|---|
| Einstein radius | 0.90 +/- 0.01 arcsec |
| Velocity dispersion of the galaxy (isothermal model) | 215 km/s |
| Mass inside the Einstein radius | 1.8 x 10^11 solar masses |
| Outer shear | 0.08 +/- 0.01 |
| Magnification of A and of B | 112 each (82 to 162) |
| Magnification of all four images together | 238 (176 to 344; 95%: 139 to 493) |
| Arrival times | image 3 first, A and B about 2 days later, image 4 about 5 days after them; A and B within minutes of each other |

**The magnification is an inference, not a measurement.** It comes from how close A and B are to merging, and it changes with the assumed mass profile. If it is right, the quasar would have G of about 25 without the lens, a faint nucleus that no survey would have picked for study at this distance. Published totals for other strongly magnified quasars are [122 +/- 26](https://arxiv.org/abs/1807.05434) for a red quasar at z = 2.5 and [about 50](https://arxiv.org/abs/1810.11924) for one at z = 6.5. We do not claim a record.

The pair is also among the tightest known. The radio lens [CLASS B1555+375](https://www.jb.man.ac.uk/research/gravlens/lensarch/B1555+375/B1555+375.html) has a pair 87 mas apart. We found no closer pair in a quick literature search, which does not prove that there is none.

**The steady ratio of A and B says little about stars in the galaxy.** Stars there should brighten and dim A and B separately. We simulated this for a magnification of 100 per image and a compact quasar disc (one simulated map per case; stars of 0.3 solar masses, 390 km/s across the source plane, 5% or 20% of the critical density in stars). The typical offset between A and B is 0.4 to 0.5 mag, and 5% or 9% of the cases stay as close to equal and as steady over 4.7 years as observed. This is a mild hint at a larger light source or fewer stars, no more.

## What could still be wrong

- **No spectrum of images 3 and 4 exists.** Their identity rests on positions, brightness and common fading. In the g band image 3 has the same share of the pair's light as in r (0.034 +/- 0.007 against 0.041), which is the quasar's colour. Image 4 is not detected in g (0.004 +/- 0.009, expected 0.024). In the u band the images are too shallow to say anything.
- **The fading of images 3 and 4 is measured with two different telescopes.** Eleven field stars tie the two brightness scales to 0.01 mag. The error of the point-spread function in the 2016 image, whose seeing is 1.35 arcsec, may exceed the errors quoted.
- **Chance objects.** 0.05 to 0.07 sources this bright are expected within 2 arcsec, and two or more in about 0.2% of cases. Among 99 other sources on the same CFHT chips, none showed two separate extra points between 0.9 and 1.8 arcsec in both exposures. This last rule was set after seeing the list.
- **A and B show a relative drift** of 1.1 +/- 0.4 mas per year that a lens should not have. It is 2.9 sigma and may come from the line-spread functions, which change during the mission.
- **Prior work.** By position there is nothing in the lens lists of [Huang 2020](https://arxiv.org/abs/1906.00970) and [2021](https://arxiv.org/abs/2005.04730), the [Legacy DR10 list](https://arxiv.org/abs/2508.20087), [He 2023](https://arxiv.org/abs/2301.11080), [Dawes 2023](https://arxiv.org/abs/2208.06356), [Lemon 2023](https://arxiv.org/abs/2206.07714), Gaia GraL, the Gaia FPR, CASTLES or the DR4 lens tables ([arXiv:2612.05683](https://arxiv.org/abs/2612.05683)). NED knows the object only as a quasar. The Cambridge lens database, SLED and SIMBAD did not answer on the day of the search. On 29 December 2026 we also searched Skydex, Zenodo (descriptions of all its December 2026 records on these topics, and the files of about 120 of them), and public GitHub code, by name, Gaia number and position, and found nothing.

## What to do next

One hour with an adaptive optics camera or HST would show all four images and the magnified host galaxy. A spectrum of images 3 and 4 would close the last gap. The object is a radio source (1.4 mJy at 3 GHz), so very long baseline radio images could resolve parts of the quasar smaller than a parsec.

The method can be repeated: every quasar fainter than G = 16 in DR4 has such image strips. Two more quasars from the same search have pairs that vary together, and they are being checked now.

## How to check this

`verify.py` downloads the Gaia epoch images, the DESI spectrum, the CFHT exposures and the Legacy Surveys image and repeats every step (about 7 minutes; `verify.py mc` also samples the lens model). The files in `data/` hold the line-spread functions measured on 85 ordinary quasars. Five ordinary quasars run through the same fit show no second point.

Data: Gaia DR4 (ESA/Gaia/DPAC); DESI DR1; CFHT MegaCam exposures 2159332 and 2159191 from the Canadian Astronomy Data Centre; Legacy Surveys DR9; spectral templates of the DESI redrock project.
