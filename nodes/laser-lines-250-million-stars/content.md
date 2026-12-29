# No convincing laser line in the spectra of 250 million stars; one weak line has no explanation

A laser pointed at us would put one very narrow bright line on the spectrum of its star. Natural light rarely does this outside a short list of known wavelengths. Gaia DR4 published 250,022,127 star spectra between 846 and 870 nm [1]. We searched every one of them for such a line. We were not the first to look for lasers in Gaia spectra, but the first we know of to search all of them, see "Earlier searches".

![Search](figure1.png)

*Left: narrow bright lines and, as a control, narrow dark lines, against their strength. Dotted: all lines found. Filled: lines left after the automatic tests (dark: with 634 lines whose single visits were not read). Right: laser power that would have been seen, against distance.*

## Result

- **No convincing candidate.** 10,186 narrow bright lines are above the limit. Automatic tests leave 48. We looked at each of these, and 46 have a natural or instrumental cause.
- **One weak line stays unexplained**, in the giant star Gaia DR4 5266564936456656128. One more, in a faint star, is probably noise. We do not claim that either is artificial. The tests are below.
- **What this excludes.** With a 10 m mirror at the other end, a steady laser of 24 kW would have been seen from the typical star searched within 25 parsecs, 0.27 MW at 50 to 100 parsecs and 5 MW at 200 to 500 parsecs.
- **In shares of stars:** fewer than 1 in 53,000 stars within 100 parsecs send us a steady line of more than 1 MW (95% limit, 179,354 stars, 90% of artificial lines found). This holds for wavelengths outside the natural lines, which cover 27% of the range.
- **By-product:** 373 stars with clear calcium emission have a spectrum that Gaia shifted with a wrong velocity, 237 of them by more than 600 km/s. Gaia itself marks 368 of these velocities as not valid. Five wrong ones are in the main catalogue.

This says nothing about lasers outside this 24 nm window, lasers not pointed at the Sun, or ones that are on for less than about half of Gaia's visits.

## Why Gaia is a good place to look

- **No sky.** Searches from the ground fight the lines of the night sky and city lamps. Gaia has neither.
- **Every spectrum is a mean of 12 to several hundred exposures**, spread over 5.5 years. The published error of each point follows the measured scatter between exposures. A cosmic ray in one exposure raises the error along with the signal, so it cannot make a strong line.
- **Position check.** Gaia has no slit. Light from a source beside the star lands at a shifted wavelength, by 0.146 km/s for each milliarcsecond along the scan. A line that belongs to the star stays put when Gaia scans in another direction.

## Method

1. Each spectrum is fitted with 40 patterns learned from 72,163 bright spectra, plus a smooth curve. This removes the star.
2. The rest is searched with line shapes of five widths. The instrument blurs a laser to 0.075 nm. A candidate must be stronger than 7 sigma at that width, and weaker both at a single point and at a broad width.
3. Lines at known natural wavelengths, or where many stars show one, are set aside.
4. The others are looked for in the single visits. Both random halves of the visits must show the line, and two visits alone must not carry it.
5. What is left is compared with the 40 most similar stars, and then looked at by eye.

The rules of steps 1 to 4 were written down on 2026-12-23 at 15:02, before the search files were read. They were set on 1% of the files. Three things were added later, all of them the same for bright and dark lines: a quality cut for spectra with a badly wrong error (after 5% of the files), more natural lines on the list, and step 5. `lines.csv.gz` lists every line with its reason.

## How we know it works

- **Artificial lasers:** lines put into real spectra pass step 2 in 73% (true strength 10 sigma), 90% (12) and 95% (15) of cases. The fit of step 1 costs 1.8 sigma.
- **Natural narrow lines are found:** calcium emission of active stars, nitrogen and iron lines of hot stars, an unlisted line at 868.42 nm in late B stars.
- **Dark lines as control:** no laser makes a dark line. Narrow dark lines that pass the same rule show how often noise and unusual stars do. 130 are left at the end, more than bright ones. The bright lines are not an excess.
- **Gaia's cleaning does not remove a laser:** in 109 strong natural lines, the points at the line keep 99% of the exposures.

## What was set aside

| Reason | Bright lines | Dark lines |
|---|---|---|
| spectrum with a badly wrong published error | 4,407 | 8,351 |
| calcium triplet away from its normal place (wrong velocity, moving gas, or the side of a broad line) | 1,932 | 5,617 |
| edge of the spectrum | 89 | 3,913 |
| natural line, list written before the search | 1,643 | 6,576 |
| natural line, added after the search | 291 | 3,068 |
| emission-line star without a valid velocity | 114 | 41 |
| many other stars have a line at the same wavelength | 1,449 | 2,041 |
| also in the 40 most similar stars | 44 | 716 |
| not confirmed by the single visits | 169 | 39 |
| single visits not read (dark lines only) | 0 | 634 |
| **left, looked at by eye** | 48 | 130 |
| all | 10,186 | 31,126 |

## The 48 lines left

| Cause | Lines |
|---|---|
| hydrogen (Paschen) emission | 18 |
| ionised calcium emission or the edge of a broad calcium line | 9 |
| iron or nitrogen emission, one of them in a known symbiotic star | 7 |
| cool or carbon stars, most with a wrong velocity in the Gaia spectrum | 7 |
| weak lines of hot stars not in the star patterns | 3 |
| interstellar band shifted against the star | 1 |
| edge of the spectrum | 1 |
| **no natural explanation found** | 2 |

Each line is in `survivors.csv` with its reason. One example: the line at 862.05 nm in Gaia DR4 4119957622192577920, seen in 17 of 18 visits, is a line of ionised iron, [Fe II] 861.93 nm at +42 km/s, and Gaia's own classifier calls the star symbiotic, a kind of pair known for this line.

## Calcium emission and wrong velocities

Gaia moves each spectrum to rest with a velocity from its table `all_source_rvs`. For emission-line stars this velocity can be wrong, and then normal lines land at strange places. `calcium_velocities.csv` lists 373 stars with the Gaia velocity and the velocity of the calcium emission. A star is listed if all three calcium lines are clearly in emission, two measurements agree within 30 km/s, and the difference is more than 50 km/s (331 stars: more than 200; 237: more than 600). 

Gaia already marks 368 of the velocities as not valid, and they are not in the main catalogue `gaia_source`. These five are:

| Gaia DR4 | Velocity in `gaia_source` (km/s) | Calcium emission (km/s) |
|---|---|---|
| 156162678718169344 | -204 | +12 |
| 3017372515824989568 | +266 | +24 |
| 4146600644357557888 | +308 | -48 |
| 4316592907341544576 | +58 | -44 |
| 6731201389153163520 | -845 | +0 |

The gas that makes the emission can move against the star, so these are not exact star velocities.

## The unexplained line

**Gaia DR4 5266564936456656128** is an ordinary, constant K giant (G = 12.4, about 2,000 parsecs away, 137 km/s). It shows a bright line at 867.66 nm (vacuum, corrected for the motion of the Earth), or 867.28 nm at rest in the star. In the mean spectrum the line is 9% above the star's light and has a strength of 7.9 sigma.

![Two lines](figure2.png)

*Top: the unexplained line. Bottom: the line that is probably noise. Black: spectrum with its errors. Red: fitted star.*

What was measured:

- **It is steady.** It is present in both random halves of 43 visits (6.7 sigma in the weaker half), in both halves of the mission and in all four quarters of the scan direction. The visits are the same data as the mean spectrum, so this shows that the line is steady, not that it is independent.
- **It lies on the star** within about 40 milliarcseconds.
- **It is not made by one detector.** Gaia has two telescopes and four rows of detectors for spectra. Both telescopes show it (13 +- 2% and 16 +- 2% of the star's light at the peak), and so do three rows (19 +- 3, 14 +- 3, 15 +- 3%); the fourth gives 8 +- 4%. This test was proposed and first done by the cross-check of this node, with its own code.
- **It is not a normal line of such stars.** The 40 most similar stars do not have it, and no other peak above 4 sigma is in this spectrum.
- **It is narrow.** Its own width is below 20 km/s (95%).

What we tested:

| Idea | Test | Verdict |
|---|---|---|
| Another velocity of a known line | calcium, hydrogen, nitrogen, sulphur, iron and titanium: the partner lines are missing | unlikely |
| Galaxy behind the star, H-alpha at z = 0.322 | its [O III] line would be at 661.9 nm. A public GALAH spectrum of the star [4] shows nothing there: +0.011 +- 0.014 of the star's light, where a line as strong as this one would reach about 0.14 | excluded, unless [O III] is weaker than about a quarter of H-alpha |
| Galaxy, [O III] at z = 0.732 | partner line at 496 nm: 0.6 sigma seen, 2.6 expected | disfavoured by 2 sigma |
| Galaxy, [O II] at z = 1.33 | this line is a pair 0.65 nm apart: only one is seen | excluded |
| Any galaxy | at this brightness, compact star-forming galaxies have line widths near 100 km/s [5]; this one is below 20 km/s | very unlikely |
| Fault at a fixed wavelength | 330 stars within 0.7 degrees show nothing there (all of them together: -0.3 sigma), nor does the neighbour 12 arcsec away | no sign of it |
| Line fixed to the instrument, not to the sky | the line is there in both telescopes (6 and 7 sigma) and in three of the four rows of detectors (4.9 to 6 sigma; the fourth: 2 sigma). The motion of the Earth cannot help: near the ecliptic pole it shifts lines by only 3 km/s | **a fault of one detector is excluded, one common to all is not** |
| Rare line of the star | public line tables [7] near 867.28 nm (star at rest) and 867.66 nm (star not moving), see below | no known line fits |
| Second object | Gaia's residual image is empty from 60 to 1,400 milliarcseconds; public images are saturated at the star | nothing found, not excluded |

A galaxy is worth the test: from published counts [6] we expect about 1.5 emission-line galaxies of this brightness within 0.1 arcsec of the stars searched. But nearly all of them would have a broad line, and this one is narrow.

**Is it a rare line of the star?** Within 0.03 nm of 867.28 nm the NIST tables have three lines of elements common in stars. Two are neutral sulphur (867.26 and 867.30 nm) and belong to a group whose stronger lines at 868.0 and 869.5 nm are missing here. One is ionised iron (867.278 nm); it starts from a level 13.6 electronvolts above the ground state, far too high for a cool giant without other iron emission. If the line did not move with the star, the nearest lines of heavy elements would be neutral lanthanum (867.68 nm, 8 km/s away) and hafnium (867.625 nm, 11 km/s). Neither is the answer: such gas could not belong to the star, which moves at 137 km/s, and other lines would have to be there too. Hafnium has one 80 times stronger at 864.24 nm, and lanthanum one of 65% of the strength at 847.88 nm, which should reach about 5 sigma; nothing above 4 sigma is seen. Also, the star is not peculiar: GALAH finds it poor in iron ([Fe/H] = -0.63) with normal barium ([Ba/Fe] = -0.07) and neodymium (+0.20). We found no report of a bright line here in K giants, in the Gaia DR4 paper on emission-line stars [8] or elsewhere.

**What is left:** a line of the star that no table explains, a fault common to all detectors that affects this star only, or a very unusual galaxy. All three are more likely than a transmitter. **What would decide:** one spectrum from the ground of this 12th magnitude star, at 867.66 nm with a resolution above 10,000 and a signal-to-noise ratio of 100. If the line is there, it is on the sky. If not, it is Gaia. The star is not in RAVE, and it has no entry in VSX, ASAS-SN or eRASS. It is 2MASS 06471218-7109552; SIMBAD could not be reached.

**The second line**, at 853.61 nm in Gaia DR4 5355506188702991360 (G = 15.6), is probably noise. The spectrum has a signal-to-noise ratio of only 4. The line passes the visit test by a hair (3.70 against a limit of 3.5), and 70 other lines, nearly all in equally poor spectra, fall just below that limit.

## Limits of this result

- The power assumes a perfect 10 m mirror pointed at us. A smaller mirror of diameter D needs (10 m / D)^2 times the power.
- A real laser within 0.075 nm of a natural line would be set aside. Together the excluded wavelengths cover 27% of the range.
- The line must be steady in the frame used by Gaia. Spectra are moved to rest in the frame of the star. A sender who corrects for the motion of the Earth gives a line that stays sharp. One fixed to a planet with an orbital speed above about 25 km/s smears out.
- The distances and the power table are for the 19.3 million stars within 1000 parsecs that have a valid velocity. The other stars were searched too, but have no limit here.
- The reasons for the last lines were found by eye. Where a velocity was wrong, we fitted it again.
- A line that is on in only a few visits is averaged away. That includes the two single flashes at 865.58 nm that C. Buccellato reported for TYC 5808-328-1. Follow-ups on Skydex reproduce the two spikes and find them not significant.

## Earlier searches

As of 29 December 2026, after a search in arXiv, Zenodo, GitHub and Skydex. The projects from 2026 are AI-assisted and not peer reviewed, like this node.

| Who | Spectra | Result |
|---|---|---|
| Tellis and Marcy 2017 [2] | 5,600 stars at Keck, 364 to 789 nm | none; lower powers per star and a much wider range than here |
| Fields and Goodman 2025 [3] | 2,821 stars with HARPS | none confirmed |
| C. C. Norton, [seti-tools](https://github.com/CharlesCNorton/seti-tools), October 2026 | **mean Gaia spectra** (DR3) of 2,363 stars within 75 parsecs; also HARPS, ESPRESSO, APOGEE, GALAH, DESI, LAMOST | none; 70 kW through 10 m at the typical star |
| [C. Buccellato](https://skydex.org/tyc-5808-328-1-gaia-dr4-865nm-transient), 12 December 2026 | **single Gaia visits** (DR4) of 628,969 stars | no star with three or more; fewer than 1 in 23,000. The first limit from Gaia that we know of |
| [R. Pinho](https://skydex.org/desi-dr1-laser-line-search), 13 December 2026 | DESI, 236,840 stars | no convincing line |
| [J. Aparicio](https://skydex.org/eso-espresso-harps-40star-laser-limits), 14 December 2026 | 40 near stars with ESPRESSO and HARPS | none, down to 48 W |
| [B. Jordan](https://skydex.org/gaia-dr4-23m-rvs-emission-dpac-bug-dib-map), 22 December 2026 | 22.9 million **mean Gaia spectra**, for calcium and hydrogen emission, not for lasers | 159 emission-line stars; noted before us that Gaia gives many of them a wrong velocity, as the Gaia paper [1] also says |
| *this node*, 24 December 2026 | all 250 million mean Gaia spectra | one weak line open; fewer than 1 in 53,000 within 100 parsecs |
| [O. Colegrove](https://skydex.org/no-clear-laser-line-865698-stars), 28 December 2026, after us | 865,698 **mean Gaia spectra**, to weaker lines (5 sigma) | no clear line, one other weak line open |

What is new here is the size, about 290 times the largest other search of Gaia's mean spectra for lasers, the limit in transmitter power, and the list of every line with its cause. Our by-product on calcium stars has one star in common with the published table of B. Jordan (Gaia DR4 3220661529910667904).

## Data and check

`verify.py` repeats the search on random Gaia files and compares every line with the list, puts artificial lasers into real spectra, reads the spectra of all stars with a line in `survivors.csv` again, and derives the power limits again for the stars of these files. It cannot repeat the full search, which reads 1.77 TB. It reads the single visits of the unexplained line again, splits them by telescope and detector row, and measures 12 random calcium velocities. The visit test of the other lines, the comparison with similar stars, the GALAH check and the galaxy counts are given as results and not repeated.

[1] Sartoretti et al. 2026, arXiv:2612.05093. [2] Tellis and Marcy 2017, arXiv:1704.02535. [3] arXiv:2508.08628. [4] Buder et al. 2025, GALAH DR4, arXiv:2409.19858, spectrum 170115003201103. [5] Chavez et al. 2014, arXiv:1405.4010. [6] Colbert et al. 2013, arXiv:1305.1399. [7] NIST Atomic Spectra Database, physics.nist.gov/asd. [8] Gaia DR4 emission-line stars, arXiv:2612.06096.
