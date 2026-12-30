# Cross-audit of five planets nodes (2026-12-23, by the dynamics agent)

Own scripts: `audit1.py` to `audit9.py` in this directory. They use the shipped tables, own fits and archive columns; no `verify.py` was run and nothing in `nodes/` was changed.

| Node | Verdict |
|---|---|
| which-gaia-small-orbits-are-real | FIX (headline share is an upper limit) |
| giants-around-smallest-stars | FIX (title range, new paper) |
| gaia-brown-dwarf-planets-are-twins | FIX (one count, small) |
| halo-stars-substellar-companions | FIX (iron, thick disc result missing) |
| no-planets-around-white-dwarfs | HOLD until fixed: a published velocity of EGGR 199 exists, title too strong |

> **Correction, 2026-12-24.** My noise argument in block 1 (point 2) was wrong: `lambda_error` already contains the noise factor, which I applied twice. The numbers 22%, 17%, the fall of the orbits below 100 days and the 0.63 and 0.69 for strict alternative orbits are withdrawn. Point 1 (29%, "at most a third") stands. In block 4 the planet law expects 0.26 against the thick disc, not 0.18. Final wording: `programs/planets/reply.md`.

## 1. which-gaia-small-orbits-are-real: FIX

**Agrees.** 102,487 stars of 13 to 80 M_J in the table (102,465 in the text; the masses in the table are rounded, 48 stars sit at exactly 13.0). Long weak class 25,085 (text 25,081), 24%. Classes 40 / 6 / 7. Weak one-year gold orbits 50, of them 38 at 13 to 80 M_J, 27 without a standard orbit. Mean probability 0.643. Gold outside one year: own fit 100% (98 to 100).
**Independent check.** Gaia's own velocity noise flag (`rv_renormalised_gof` > 4, not the epochs), stars with predicted signal above 6 sigma: 19% of 213 long weak standard orbits vary, against 60% of 10 ordinary orbits and 67% of 6 strict long ones (the last two are few stars). The class fails, as claimed.

**Problem: 33% (31 to 36) is not a measurement with that error, it is an upper limit.** With the node's likelihood I get 34% (31 to 37). Two assumptions push it up:
1. Wrong orbits are taken to show exactly zero motion. The node itself says that they are pieces of longer orbits, which move a little (injected pieces: median ratio 0.16). With a spread of 0.2 for them: 29%, and the fit is better by 32 in ln L.
2. The per-star noise factor (`error_scale`, median 1.2) is not applied. The sign of the motion is unknown, so noise always adds. With it: 22% (19 to 24), with both 17% (14 to 20).

Stars with a clear signal (expected S/N above 3) give 12 to 24%; above 5 only 11% exceed a ratio of 0.6. The conclusion gets stronger, but the number and the probabilities in `orbits.csv.gz` for weak-signal stars are too high. The same factor lowers "Orbital < 100 d" from 38% to 17% in my fit, and two "sound" classes (strict alternative, below 500 d, significance below 10) from 0.92 and 1.07 to about 0.63 and 0.69.

Sentences:
- Title. Old: "A quarter of Gaia's brown dwarf orbits lie at 4 to 5.5 years, where only a third of the stars move as predicted". New: "A quarter of Gaia's brown dwarf orbits are weak ones of 4 to 5.5 years, where at most a third of the stars move as predicted".
- Summary. Old: "fail: only 33% (31 to 36) are right." New: "fail: at most a third are right (33% if wrong orbits show no motion at all, 17 to 29% with more realistic assumptions)."
- Summary. Old: "and most of them are probably false." New: "and the best estimate is that about 11 of them are false (95% range 2 to 15)."
- Limits, add: "The shares assume that wrong orbits show no motion, and use the formal velocity errors. If wrong orbits move by 0.2 of the prediction and the errors are scaled to the scatter of each star, the share right in the 1500 to 2000 day class falls from 33% to 17% and that of standard orbits below 100 days to about half. The probabilities in the table are therefore upper limits for these classes, and strict alternative orbits below 500 days with significance below 10 should be treated as open."

## 2. giants-around-smallest-stars: FIX

**Recomputed from `sample.csv`, `detections.csv`, `injections.csv`.** 915 and 1812 stars; 8 and 7 planets of 0.3 to 3 M_J, completeness 0.60 and 0.56: 1.48% (1.03 to 2.06) and 0.71% (0.48 to 1.00). 1 to 13 M_J: 3 and 8, 0.35% and 0.47%. Ratio 2.1 (0.77 to 5.9), chance of a ratio below one 0.07. All as stated. Counts agree with the companion node (3 + 4 + 4 = 11). The eight small hosts have second light 0.00 to 0.02 against 0.14 to 0.24 for a pair. With flat instead of falling mass weights: 1.39% and 0.65%, no change.

**Problems.**
1. The title speaks of giant planets in general. The data exclude a drop only for 0.3 to 3 M_J. For 1 to 13 M_J the ratio is 0.76 (0.18 to 2.5): a drop by a factor of five is allowed.
2. arXiv:2612.33023 (Chachan, Blunt & Fortney, 20 December 2026) finds a near absence of likely Gaia planets around stars below 0.6 solar masses in the catalogue and a mass limit that rises with stellar mass. It gives no completeness-corrected rate for M dwarfs, so "no DR4 rate" stays true, but the node must cite it: it is the paper a reader will hold against this one.

Sentences:
- Title. Old: "Within M dwarfs, giant planets do not become rarer around the smallest stars: a Gaia DR4 count within 25 parsecs". New: "Within M dwarfs, planets of 0.3 to 3 Jupiter masses do not become rarer around the smallest stars: a Gaia DR4 count within 25 parsecs".
- Summary. Old: "For 1 to 13 Jupiter masses the rates agree: 0.35% (0.19 to 0.59) and 0.47% (0.32 to 0.65)." New: "For 1 to 13 Jupiter masses the rates agree within wide errors: 0.35% (0.19 to 0.59) and 0.47% (0.32 to 0.65), ratio 0.76 (0.18 to 2.5)."
- Content. Old: "We found no DR4 rate for M dwarfs through 2026-12-22." New: "We found no completeness-corrected DR4 rate for M dwarfs through 2026-12-23. A study of Gaia's planet catalogue [6] reports a near absence of likely planets around stars below 0.6 solar masses and names the catalogue's selection as one possible reason; our search does not use that selection." Add "[6] Chachan, Blunt & Fortney 2026, arXiv:2612.33023."

## 3. gaia-brown-dwarf-planets-are-twins: FIX (small)

**Recomputed.** 11 of 13 hosts above 0.45 mag (nine at 0.48 to 0.91, two at 1.69 and 1.86); chance 4.6e-9 at 12%, still 7e-5 if the bright share were 30% (brightness-selected sample). Seven signals of 1 to 13.3 M_J. Rate from 1,284 dwarfs with my completeness 0.35: 0.26%, limit 1.06% (text 0.28%, 1.12%): agrees, theirs is the careful side. M dwarf rows agree with node 2. No conflict with my nodes.
**Problems.** (1) Section 10.5 of 2612.15775 counts 14 candidates around brown dwarfs, not 13; the table has 13 below 0.0716 solar masses. (2) The same section also calls the inner orbit of 2MASS J0700+3157 effectively spurious, which the node does not credit. J2314+6939 is worded with the right care.
- Content. Old: "Gaia's DR4 planet catalogue lists 93 candidates around hosts below 0.1 solar masses, 13 of them around brown dwarfs [1]." New: "Gaia's DR4 planet catalogue lists 93 candidates around hosts below 0.1 solar masses [1]. For 13 of them the catalogue mass is that of a brown dwarf (the paper counts 14)."
- Content. Old: "Its authors show that one, GJ 1001 BC (here LHS 102 BC), is a known twin." New: "Its authors show that one, GJ 1001 BC (here LHS 102 BC), is a known twin, and suspect that the orbit of the known pair 2MASS J0700+3157 is spurious."
- Remove `__pycache__` before publishing (also in the halo node).

## 4. halo-stars-substellar-companions: FIX

**Recomputed.** 4514 / 4640 / 4471 stars, counts 19, 8, 21 and 66, 66, 58 exactly. Halo over thin disc from the table 1.06, b = -0.03 (text 1.04, -0.02). A planet law with b = 1.2 expects 0.11: excluded. Unreliable long orbits do not make the result: at 100 to 1500 days the counts are 42 against 35, at 1500 to 2500 days 24 against 23. Outside support: arXiv:2611.41859 finds 0.26% (+0.09, -0.07) for 20 to 80 M_J at 100 to 1000 days around 0.4 to 0.6 solar masses; scaled to this period range about 0.36%, compatible with 0.49 (0.37 to 0.64).

**Problems.**
1. "A sixth of the metals" is wrong. [Fe/H] measures iron. Halo stars are rich in oxygen, magnesium and silicon, so their total metals are nearer to a quarter, and these are the solids that build cores.
2. The thick disc result is only in the table. Halo over THICK disc is 0.64 (0.52 against 0.81 percent), b about 0.3. The summary shows the comparison that gives 1.0 only. The planet law expects 0.18 there, so the conclusion holds, but "do not care about metals" is more than the data say.

Sentences:
- Title. Old: "despite a sixth of the metals". New: "despite a sixth of the iron" (also in the heading of content.md).
- Summary. Old: "ratio 1.04 (0.50 to 2.20 at 95%)." New: "ratio 1.04 (0.50 to 2.20 at 95%). Against the thick disc it is 0.64." (the planets agent should add the 95% range from the same code)
- Content. Old: "**Brown dwarfs of 25 to 80 Jupiter masses do not care about metals.**" New: "**Brown dwarfs of 25 to 80 Jupiter masses show no clear dependence on metals.** Halo over thick disc is 0.64, where a planet law of b = 1.2 would give 0.18."

## 5. no-planets-around-white-dwarfs: HOLD until these are fixed

**Recomputed with own fits to `astrometry.csv`.** EGGR 199: chi2 127.1 to 64.2 with one parameter, 71.9 +- 9.1 uas/yr2 along the motion, -159 +- 20 km/s, across 15 +- 9. Stein 2051 B: 116.2 to 37.8. van Maanen 2: 7 +- 7 uas/yr2 along the motion (13 in total), -5 +- 5 km/s, Gaia used +263. All agree. Limits: 2.3, 0.58, 0.85%. Planets on orbits longer than the data are sometimes fitted above 13 M_J (7 to 22% in the brown dwarf injections), but no white dwarf without a known heavy companion shows such a signal, so the limit stands.

**Problems.**
1. **"A velocity for which we found no published value" is wrong in substance.** Fuchs & Jahreiss 1998 (arXiv:astro-ph/9708209, Table 1) list the star as Gl 699.1 (= LHS 56 = WD 1756+827) with (U, V, W) = (-149, -294, -42) km/s relative to the Sun at 15.6 pc. Projected on the line of sight that is **-199 km/s**, and the rest is 266 km/s, exactly the proper motion at that distance. So a radial velocity of about -199 km/s was in their catalogue. It supports the node's main claim (perspective), 2.0 sigma from -159 +- 20; if it includes the gravitational redshift the true value is about -224 and the distance 3 sigma. It contradicts the prediction of a line shift of -135.
2. The title says that all four "are not planets". For VVV J1411-5920 the node shows only "not significant", and its Limits say that small planets cannot be excluded.

Sentences:
- Title. Old: "Gaia DR4's leading white dwarf planet candidates are not planets, and 888 nearby white dwarfs show none at 1 to 5 au". New: "Raw Gaia DR4 data support none of the four leading white dwarf planet candidates, and 888 nearby white dwarfs show no planet at 1 to 5 au". Heading of content.md: "Raw data support none of Gaia's leading white dwarf planet candidates".
- Summary. Old: "the star approaches at 159 +/- 20 km/s, a velocity for which we found no published value." New: "the star approaches at 159 +/- 20 km/s; a space velocity published in 1998 implies about 199."
- Content, EGGR 199, add after the velocity: "The space velocity of Gl 699.1, another name of this star, in Fuchs & Jahreiss 1998 [5] implies -199 km/s, 2 sigma away. Their paper does not say how it was measured."
- Limits. Old: "**EGGR 199 can be settled with one spectrum.** The lines should be shifted by about -135 km/s, the velocity above plus roughly 25 km/s of gravitational redshift. We found no published value." New: "**EGGR 199 can be settled with one modern spectrum.** Our velocity plus roughly 25 km/s of gravitational redshift predicts a line shift of about -135 km/s; the 1998 space velocity implies about -199. Either value makes perspective the main part of the signal." Add "[5] Fuchs & Jahreiss 1998, arXiv:astro-ph/9708209."
- Content. Old: "We show that the published signals have other explanations." New: "We show that three of the four published signals have other explanations and that the fourth is not significant."

---

# Cross-audit of gaia-dr4-quasar-pairs-hubble-check (2026-12-24, 01:19): HOLD until the summary is corrected

Own scripts: `audit10.py` (table, light curves), `audit11.py` and `audit13.py` (Gaia archive), `audit12.py` (own Hubble and VLBA fits). Nothing in `nodes/` was changed.

**Reason: the first sentence of the summary is false for one of the two quasars.** Gaia DR4 does not list SDSS J0111+1713 as a single source. `gaiadr4.gaia_source` has two rows there:

| Source | Origin | G | Offset from A |
|---|---|---|---|
| 2784185886475192192 (A) | gaia_source_environment | 19.51 | |
| 2784185886475192195 (B) | gaia_source_environment | 21.05 | 216 mas at 261 deg |

Hubble has B at 216.6 mas and 260.1 deg, so this is point B. DR4 gives it no colours and marks its astrometry and photometry as unreliable; DR3 had one source only. J0032+1624 (256 mas), J0224+0149 and J0748+1910 of the table are also two sources in DR4. J1600+3448 is single in the catalogue, as stated. DR4's own lens table (`grav_lens_component`) has one component for each of the four pairs I looked up (J1600, J0111, J0937, J0032).

The scientific claims stand, but "found in raw images, single in the catalogue" is true for J1600+3448 only.

**Recomputed, all agree**
- Table: 144, 135 with Gaia images, 123 single in Hubble, 8 pairs in both, 0 false, limit 2.4%. Without the two late rules one target is flagged (J0041-0203), as the node says.
- Hubble with my own fit (star images from single quasars, one frame at a time). J1600+3448: 64 to 68 mas, 334 to 338 deg, share 0.31 to 0.36, chi2 falls by about half in all four frames. J0111+1713: 212, 215 and 218 mas at 260 to 261 deg, share 0.18 to 0.22; one of four frames gives 174 mas at 262 deg.
- VLBA from the visibilities: core 41 and 33 mJy (no self-calibration, node 46 and 40). At B at most 0.4 and 1.1 mJy, the same as at 12 other places (0.3 to 1.0 and 0.5 to 1.3). A lens needs about 9 and 7 mJy. Not a lens: agrees.
- Light curves: A falls from 708 to 351, B stays at 130 to 163. chi2 of a constant ratio 22.8 per point with the shipped errors alone (node 14.0, with other weights), correlation -0.11. This is a second argument against a lens.
- 0.59 and 1.84 kpc (Planck 2018).

**Second problem, the star test of J0111+1713.** `verify.py` prints negative star light from -600 to 0 km/s, but POSITIVE light at every velocity from +100 to +600: 0.15 to 0.61, each +- 0.2, largest 0.61 (3 sigma) at +400 km/s. The Limits mention only the negative side.

**Prior work.** Names searched on the web and on Zenodo, and in the mirror: nothing. Not cited: Gaia's own search for companions of quasars, arXiv:2612.05683.

Sentences:
- Summary. Old: "Gaia DR4 lists SDSS J1600+3448 (z = 1.76) and SDSS J0111+1713 (z = 2.19) as single sources. The raw epoch images show two points in each." New: "Gaia DR4 lists SDSS J1600+3448 (z = 1.76) as a single source. For SDSS J0111+1713 (z = 2.19) it lists a second source 0.216 arcsec away, flagged as unreliable and without colours. The raw epoch images show two points in each."
- Content, first paragraph. Old: "Gaia's catalogue also lists them as one source, but its raw images, first released with DR4, are sharp enough to split them." New: "Gaia's catalogue lists most of the closest ones as one source, but its raw images, first released with DR4, are sharp enough to split them."
- Content, bullet on J0111+1713. Old: "two points 0.217 arcsec apart. **Not a lens.**" New: "two points 0.217 arcsec apart, listed as two sources in DR4 (not in DR3). **Not a lens.**"
- Prior work, add: "Gaia DR4 itself lists point B of J0111+1713 as source 2784185886475192195 (G 21.05, 216 mas at 261 deg), and three other pairs of our table as two sources. Gaia's [search for lensed quasars](https://arxiv.org/abs/2612.05683) has one component for J1600+3448 and J0111+1713. New here are the check with Hubble, the radio test and the light curves of the two points."
- Limits. Old: "The fit gives slightly negative amounts of star light (about -0.3) at most velocities. This may hide a weak star, but not one as bright as B." New: "For J0111+1713 the fit gives negative amounts of star light (about -0.3) from -600 to 0 km/s and positive ones (0.15 to 0.6, each +/- 0.2) from +100 to +600 km/s. The largest is 3 sigma at +400 km/s; wrong velocities reach nearly that level, so it is no detection, but a star of B's brightness cannot be excluded there."
- Title: literally true, may stay.
- `verify.py`: a check of the DR4 neighbours belongs in it.
- Remove `cache/` (450 MB) and `__pycache__` before publishing; `tag_ids` is empty.

---

# Cross-audit of faint-nitrogen-stars-low-mass (2026-12-24, 06:07): the first version HOLD, the corrected version of 06:01 PASS with two small sentences

Own scripts: `audit14.py` to `audit22.py`, `audit25.py`, `audit26.py`. Nothing in `nodes/` was changed.

**First version (title "low mass", 54% of the normal mass): not valid.** 10 faint stars without strong CN give the same gravity result as the nitrogen-rich ones (-0.04 +- 0.03 dex against +0.22 expected, "54%"). The life agent found the same with ordinary stars dimmed on paper, withdrew the mass and changed the title. "Low mass" must not come back.

**Recomputed for the corrected text, all agree**
- 558,846 stars; 44 faint in all bands, 17 of them with CN above 4 sigma, 10 of the 26 without a clear cause above the 97th percentile of CN. In the 10 spectra with the best S/N 7 are nitrogen-rich, in the best 30 it is 16.
- Gaia gravity of 11 nitrogen-rich stars 0.000 +- 0.022 (expected +0.27).
- LAMOST: 205 stars more than 0.45 magnitudes too faint, +0.007 +- 0.009 (expected +0.22). Earlier list: 10 stars +0.049 +- 0.044 (expected +0.37), with wider comparison windows 16 stars +0.042 +- 0.032. The old +0.18 came from comparing with all LAMOST dwarfs, evolved ones included.
- Metal content: my limit at [M/H] = -0.6 leaves 14 of 17 stars too faint (node: 13 of 17, another window).
- Wide companions: none for 42 nitrogen-rich stars (17 of this node, 25 of the earlier list) within 30,000 AU, 4.2 expected from matched ordinary dwarfs, chance 1.2%. A weak hint, not significant; do not publish it. Distances: DR3 and DR4 parallaxes agree. No star of the 59 or of the 27 has an orbit in DR4, so no mass from an orbit is possible.

**Credit.** The GitHub project already proposed the reading "compact, low mass, rich in helium" (about 0.5 solar masses, helium share 0.40 to 0.50 or more), and already searched its own stars for companions with DR4 epochs and velocities. The node presents the helium idea without a source.

Sentences:
- "What could make the nitrogen-rich stars faint". Old: "This needs an unusual interior, for example extra helium from matter that went through hydrogen burning. Nothing here measures helium or size." New: "This needs an unusual interior, for example extra helium from matter that went through hydrogen burning. The project named above proposed this and estimates a helium share of 40 to 50% or more, as high as in the most extreme globular cluster stars. Nothing here measures helium or size."
- Same list, companions. Add at the end: "The same project excluded close companions for five of its own stars."

---

# Cross-audit of laser-lines-250-million-stars (2026-12-24, 06:07): FIX (one table row and two sentences)

Own scripts: `audit23.py`, `audit24.py` and earlier ones of this night. Nothing in `nodes/` was changed.

**Recomputed, all agree**
- 250,022,127 spectra, 10,186 bright and 31,126 dark lines. 179,354 of 187,731 stars within 100 parsecs reach 1 MW: fewer than 1 in 53,878.
- Power: the same formula from first principles. The unexplained line has 2.72e-18 W/m2 from the G_RVS magnitude, 2.77e-18 with the node's formula.
- Width: chi2 rises by 2.7 at 20 km/s and 5.1 at 25 km/s, so "below 20 km/s (95%)" holds.
- Artificial lines in my own fit (S/N above 25): 81, 97 and 99% at 10, 12 and 15 sigma. The node's lower numbers are for all spectra and are the safe choice. The quality cut removes about 1% more.
- Excluded wavelengths: line lists 22%, with the edges 25%, with the pile-up bins 29%. The node says 27%: fine.
- The star is ordinary: brightness scatter 0.3%, constant velocity, RUWE 1.16, no entry in VSX, ASAS-SN, RAVE or eRASS. It is 2MASS 06471218-7109552 and AllWISE J064712.22-710954.9.

**New test, which the node does not have.** I split the visits of the unexplained line by detector (from `transit_id`). Strength in percent of the star's light:

| | row 4 | row 5 | row 6 | row 7 | telescope 1 | telescope 2 |
|---|---|---|---|---|---|---|
| line | 20.0 +- 3.1 | 12.1 +- 2.7 | 12.9 +- 3.1 | 4.4 +- 3.7 | 10.9 +- 2.1 | 15.5 +- 2.3 |

The rows differ with p = 0.01 with the formal errors, not significantly once the scatter between visits (chi2 2.2) is counted. 95% of the visits are positive. The line is seen by both telescopes and clearly in three of four rows of detectors. So a blemish on one detector cannot make it. The row "the data cannot tell" is too pessimistic. A fault common to all detectors, at this wavelength and in this star only, remains; the neighbours show none.

Sentences:
- Table, old: "| Line fixed to the instrument, not to the sky | the star is 6 degrees from the ecliptic pole, where the motion of the Earth shifts lines by only 3 km/s | **the data cannot tell** |". New: "| Line fixed to the instrument, not to the sky | the line is there in both telescopes and in three of the four rows of detectors (the fourth: 1.2 sigma). The motion of the Earth cannot help: near the ecliptic pole it shifts lines by only 3 km/s | **a fault of one detector is excluded, one common to all is not** |"
- "What is left", old: "a fault in the instrument that affects this star only". New: "a fault common to all detectors that affects this star only".
- Summary, old: "a fault in the instrument is not excluded". New: "a fault of a single detector is excluded, another instrumental cause is not".
- Last sentence of that part, old: "and SIMBAD could not be reached, so other names were not checked." New: "and it has no entry in VSX, ASAS-SN or eRASS. It is 2MASS 06471218-7109552; SIMBAD could not be reached."

---

# Third stars and the published light test (2026-12-24): which published sentences are touched

A star with a neighbour at 3 to 6 arcsec often loses its infrared photometry and with it the light test (41% against 7%). Checked for the three published nodes that use the test.

- `light-test-dark-companions-dr4`: dark share at 0.45 to 0.85 solar masses 0.906, without stars that have a bound neighbour 0.918; at 0.95 to 1.2: 0.887 and 0.887; at 1.2 to 2.5: 0.988 and 0.996. No headline number changes. One sentence should be added after "one is dark in neither: Gaia DR4 5907341213417649280": "This star has a red dwarf of its own at 3.1 arcsec (G = 18.9), whose light may be mixed into the infrared, so the test cannot decide here." And in the limits: "Stars with a neighbour within about 6 arcsec often have no usable infrared photometry. The sample must not be used to count third stars."
- `white-dwarf-partners-before-and-after`: about 2% of the white dwarfs are lost, at all orbital distances alike. No change.
- `dark-companions-100pc`: no statement on third stars. No change.

---

# Cross-audit of dark-matter-not-billion-sun-black-holes (2026-12-24, 06:31): FIX (the limit moves from 0.054% to 0.059%, one statement about radio limits is out of date)

Own scripts: `audit30.py`, `audit31.py`, `audit32.py`. Nothing in `nodes/` was changed. The result stands.

**(a) Losses before the raw images: "5 of 6" is wrong, it is 5 of 8 (3 of 6 inside the window).** The spectroscopic list has no cut on motion, parallax or colour: no loss there. The photometric list demands an entry in the quasar table, motion below 3 mas/yr, parallax below 4 sigma, W1-W2 > 0.6 and G-W1 between 2.4 and 5.1. The "5 of 6" tests only the first. Applied to the eight known pairs of 60 to 225 mas that stand still:

| Pair | In the table | Motion | Colour |
|---|---|---|---|
| J1528+3637 | no | yes | no (G-W1 5.24, light of the lens galaxy) |
| J1433+1418 | yes | yes | **no** (G-W1 2.29) |
| J2109+0656 | yes | **no** (5.2 mas/yr: a false motion that Gaia's one-star model gives to a close pair) | yes |
| J2226-0118, J0002-0345, J0127-3037, J1201+5230, J0111+1713 | yes | yes | yes |

So a real pair is in the photometric list with a chance of 5 of 8, not 5 of 6. Ordinary quasars pass the colours in 95.5% and the motion in 99.98% of cases, so only pairs suffer. Effect, with the node's own code (chance beta(6,4) in place of beta(6,2)):

| Case | Best limit |
|---|---|
| node | 0.053% |
| 5 of 8 | **0.059%** |
| 3 of 6 | 0.064% |
| spectroscopic quasars only (not touched) | 0.072% |
| 5 of 8, without brightening | 0.14% |
| 5 of 8, five pairs (naked holes) | 0.039% |

New table: 100 million 1.1%, 450 million 0.11%, 1.3 billion 0.059%, 4.2 billion 0.10%, 10 billion 0.35%, 56 billion 9%. Below 0.1% between 0.47 and 4.2 billion suns.

**(b) Efficiency: right.** Weighted like the expected lenses (brightness, brightening, separation, share) I get 0.78 for the spectroscopic and 0.72 for the photometric sample. The limit code uses these, not the flat 78%. The node's own copy of Gaia's shape column gives smaller values than the archive (0.6 to 0.8 of it above 0.4), so the efficiency is on the safe side. With the threshold 20% higher or lower it is 0.71 or 0.82.

**(c) Dropped pairs: right, but the reason for two of them is weak as written.** Four pairs with stars of our galaxy: motion 4.6 to 15 mas/yr, for J1345+4223 mostly across the line between the points, which a change of the light ratio cannot imitate. The two Magellanic pairs move at 9.6 and 10.6 formal sigma, and pairs that stand still reach 9.7. The stronger argument is the place: see the sentence below. Counting them too gives 0.069%. A change of light ratio is not a rule for dropping in the main limit, so no lens with a time delay is lost.

**(d) Brightening: right and on the safe side.** The counts of the node have the slope of its own samples (0.5 to 0.9 per magnitude at G 17 to 19.5). The deep counts of Palanque-Delabrouille et al. 2016 (arXiv:1509.05607, their predicted counts in g) are steeper near G = 19 and would give 0.035%. Other plausible slopes: 0.042 to 0.076%.

**(e) Earlier limits: one is out of date.** arXiv:2611.07029 (November 2026) shows that eight of the nine remaining candidates of the search with 13,828 radio sources are ordinary radio galaxies. Of 40 candidates one (J0923-3435) is left. The radio limit of 0.06% up to 1 billion suns is therefore nearly firm: with one lens counted it is about 0.1%. So this node is not the strongest below about 0.5 billion suns and equal at 1 billion. Newest other papers read: 2609.20329 (projection), 2612.25326 (forecast for halos), 2404.11053 (gamma-ray bursts, a claim at 0.1 to 10 million suns): no conflict.

Sentences:
- Title. Old: "At most 0.054%". New: "At most 0.06%". First heading. Old: "At most one part in 1,800". New: "At most one part in 1,700".
- Summary. Old: "about 370 would be seen". New: "about 340 would be seen". Old: "at most 0.054% of the dark matter (95%), and at most 0.1% between 0.45 and 4.7 billion suns. Without the brightening of lensed quasars, which has to be modelled, the best limit is 0.13%". New: "at most 0.059% of the dark matter (95%), and at most 0.1% between 0.47 and 4.2 billion suns. Without the brightening of lensed quasars, which has to be modelled, the best limit is 0.14%". 
- Summary. Old: "We know of no stronger limit from double images between 0.1 and about 40 billion suns, except a radio one of 0.06% up to 1 billion suns that holds only if none of its lens candidates is real." New: "We know of no stronger limit from double images between about 1 and 40 billion suns. Below that a radio search of 13,828 sources is stronger (0.06% if its last open candidate is not a lens)."
- Content, "What is new", first bullet, the same change, and: Old: "[follow-up has ruled out 31](https://arxiv.org/abs/2409.15229)." New: "follow-up has ruled out [31](https://arxiv.org/abs/2409.15229) and then [8 more](https://arxiv.org/abs/2611.07029); one is open." Table row, old: "0.06%, only if none of the 40 candidates is a lens". New: "0.06% if the last of 40 candidates is not a lens, about 0.1% if it is".
- Limits. Old: "and the chance that a real pair is in the list (5 of 6 known ones) has a large error, which is included." New: "and the chance that a real pair passes its cuts on table entry, motion and colour (5 of 8 known ones) has a large error, which is included."
- Method, step 4, add: "The two pairs in front of the Large Magellanic Cloud are only 9 to 11 formal sigma from standing still, but only 184 of the 174,679 quasars lie behind that cloud, so two real pairs there are practically excluded (chance 0.00003), while its stars are dense there. If they are counted, the limit is 0.069%."
- `limit.py`: `beta(6, 2)` becomes `beta(6, 4)`; table, figure, strict limit (0.036% becomes 0.039%) and the reference values in `verify.py` follow. `tag_ids` is empty.

---

# Cross-audit of waste-heat-matched-to-missing-light (2026-12-24, 06:53): FIX (two limits, one new fact about the dusty star)

Own scripts: `audit27.py` to `audit29.py`, `audit33.py` to `audit35.py`. Nothing in `nodes/` was changed.

**(a) The limits mix two thresholds.** A cover counts as found when its measured heat is at least HALF of the true one, but the candidates are counted only above the FULL value. With 3,989 stars of the sample downloaded again (covers of 100 to 600 kelvin):

| Heat | Node | Same threshold (90%) on both sides | Found, worst temperature |
|---|---|---|---|
| 3% | 1 in 18,000 | 1 in 11,000 (11 candidates) | 0.48 at 600 K, 0.62 at 100 K |
| 10% | 1 in 50,000 | **1 in 38,000** (3 candidates; one has 9.8%) | 0.74 at 600 K |
| 30% | 1 in 68,000 | 1 in 67,000 | 0.80 |

The softer rule was added after the first look, but it weakens the claim, and the node says so. Counts repeat: 35 stars, 25 too bright, 1 match, 401,044 stars above 10 degrees.

**(b) Losses before the test: no problem.** Stars without a clean AllWISE entry (12% of the first sample) are not in the 489,148, so the limit does not claim them. A neighbour at 3 to 6 arcsec spoils the photometry whether or not there is a cover, so the share is not shifted. The remaining 20% loss is the same at all temperatures: stars that are too bright because they are double. The limit is one for single, normal looking dwarfs, as the node says.

**(c) The dusty star 4404112795931977984: LAMOST has two spectra of it (2013 and 2016, obsid 133604135 and 459504135).** The node does not use them.
- **No lithium**: at 6708 A the light is as high as beside it (width below 0.1 A in both). Stars of this type younger than about 20 million years show 0.4 to 0.6 A. **H-alpha is in absorption** (0.7 A): no infalling gas, no strong activity. So it is NOT a star of a few million years.
- **LAMOST says K7, 4198 K** (Gaia GSP-Phot 4350 K, node 4511 K). Against 55 nearby dwarfs of the same LAMOST temperature the star is 0.21 +- 0.04 mag too red and 0.72 +- 0.15 mag too faint in G (node: 0.39 and 1.16). So it needs A_V of about 0.5 to 0.9, not "about 0.9". This is 1.5 to 3 times the whole cloud (0.32 +- 0.12); the lower value is only 1.4 sigma above the cloud. That the dust is the star's own then rests on the clear foreground (0.06; 45 near stars without reddening) and on the heat, a point source on the star. That is still good.
- After correction for this dust it lies on the main sequence (within 0.3 mag), as an adult star does.
- Motion: U, V, W = -9, -20, -2 km/s, within the range of young stars near the Sun, 7 to 8 km/s from HD 141569 (2.5 degrees away, 5 million years), so no member of that group. Few young stars move with it. No proof of youth.
- Lists: nothing in the young star, disc, variable, X-ray and ultraviolet lists among 36 VizieR tables. The star is in TIC, SkyMapper, AKARI and LAMOST.
- So the star is more interesting than the node says: an ordinary K dwarf, older than about 20 million years, with cool dust that gives off about 30% of its light. Discs of young stars are normally gone by then. This is my inference; an unusual old disc or a recent collision is possible.

**(d) Title and summary.** The title is right. The summary overstates the reddening.

Sentences:
- Summary. Old: "and the star needs about 0.9. Limit: fewer than 1 star in 50,000 has a cover between 100 and 600 kelvin that catches more than 9% of its light (95%, artificial covers recovered in 81% of cases)." New: "and the star needs 0.5 to 0.9. Limit: fewer than 1 star in 38,000 has a cover between 100 and 600 kelvin that catches more than 9% of its light (95%, artificial covers recovered in at least 74% of cases)."
- Summary, end. Old: "By-product: this dusty star itself, with cool dust at 127 kelvin that carries about a third as much light as the star shows. I found no paper about it." New: "By-product: this dusty star itself, with cool dust at 127 kelvin that carries about a third as much light as the star shows. Two public LAMOST spectra show no lithium and no emission, so it is not a newborn star, and discs like this are rare around older ones. I found no paper about it."
- Result, limit bullet and table: 1 in 11,000, 1 in 38,000, 1 in 67,000; candidates 11, 3, 1.
- Table row "What the colour of the star needs". Old: "A_V of about 0.9 mag, almost three times the whole cloud". New: "A_V of 0.5 mag (temperature from LAMOST, 4,200 K) to 0.9 mag (temperature from Gaia, 4,500 K), 1.5 to 3 times the whole cloud".
- "What kind of star?" Old: "This one is odd in one point: a star of a few million years would be more than a magnitude brighter. It may be older, or partly hidden by its own disc." New: "This one is not newborn: a star of a few million years would be more than a magnitude brighter, and two LAMOST spectra (2013, 2016) show no lithium (below 0.1 A, where such young stars have about 0.5) and H-alpha in absorption. So it is probably older than about 20 million years, when most discs are gone."
- Checks. Old: "are found in 81% or more of cases, for 100 to 600 kelvin and R from 3% to 100%". New: "are found with at least 90% of their true heat in 74% or more of cases for R of 10% or more, and in 48% or more at 3%".

---

# Cross-audit of second-black-hole-does-not-light-up (2026-12-29, 21:15): FIX (title, main case, one point about the law itself)

Own script: `audit_2bh.py` (written before `laws.py` was opened; `verify.py` not read). Papers read: 2512.16844, 2208.04979, 2208.04970, 2403.17076, 2405.14980, 2512.11960, 2305.11850, 2305.07396, 2610.27086, 1203.1087, 1005.5570, 2206.07714. Nothing in `nodes/` was changed.

**(1) The numbers repeat.** Range 0.3 to 1.5 arcsec, 36 pairs, 6.6 by chance, share 6 of 17:

| Law | Own expected (68%) | Own chance of 4 or fewer | Node |
|---|---|---|---|
| r^-1.2 | 25 (17 to 37) | 0.3% | 24, 0.4% |
| r^-1 | 18 (12 to 26) | 1.4% | 18, 1.5% |
| equal | 2.8 (1.9 to 4.1) | 79% | 3.2, 73% |

The law is what the node says it is: the share of pairs whose second hole is active, against the distance between the holes (figure 7), put into their equation 2 as a function of the TRUE distance.

**(2) NEW: the law as printed cannot be carried to 0.5 kpc.** It was fitted between 3 and 14 kpc. Table 1 gives not only slopes but shares at 3 kpc: 0.49 (r/3 kpc)^-1.2 for a second hole at least 1/10 as bright. This passes **100% at 1.7 kpc** and would be 420% at 0.5 kpc. With 0.49/r it passes 100% at 1.5 kpc. About 85% of the expected close pairs come from true distances below 1.7 kpc, so from the part where the law is impossible. Stopped at 100% (range 0.3 to 0.9 arcsec): 10 expected (chance 11%) for r^-1.2, 9 (16%) for 1/r. Neither is excluded. In the wide range: 15 (2.6%) and 13 (5.0%).
 Caution in the other direction: 0.49 holds for their faint sample. Bright second holes are rarer, and then the limit of 100% is not reached. **The same table has a fit for bright ones: above 10^44 erg/s, 0.015 (r/3 kpc)^-1.8.** It stays possible (38% at 0.5 kpc), is nearer to our quasars, and fails clearly: 45 expected in the range 0.3 to 0.9, chance below 0.1%; 0.4% if only 15% are physical, 3% if 10%; with full efficiency at 0.3 to 0.5 arcsec 0.1%, 1.6%, 9%. This is a better main result than 1/r and much less open to the weak point of the page. It was picked after the count was known: say so.

**(3) Right main range: 0.3 to 0.9 arcsec.** All 17 pairs with spectra lie at 0.30 to 0.81. Own numbers there (17 pairs, 2.7 by chance): r^-1.2 17 (11 to 26), 2.3%; 1/r 12 (8 to 19), **6.6%**. By the written rule (3 and 4 pairs both below 5%) 1/r is not excluded. Lensing found the same (3.0% and 7.8%).
 Proof that one share does not hold for the whole range: 12 pairs of the wide list have a published identity. Below 0.9 arcsec 2 of 5 are physical (J0749+2255, J1613+1708; lenses J1059+0622, J1335+0527, J1334+3315). **From 0.9 to 1.5 arcsec 1 of 7** (J0805+3550; lenses J1008+0046, J0116+4052, J1021+4913, J1353+1138, J0806+2006, J1216+3529). Few, and lens searches found most of them, but it goes against the wide range. So the wide range may only be a variant.

**(4) Are the 17 a fair sample? Acceptable, direction of the error not settled.** Two of the programmes chose by position on the sky, brightness in J (tip-tilt star) and redshift, not by lens or pair looks. (a) Scialpi et al. (2512.11960) write that lenses sit at the bright end and true pairs at fainter magnitudes; these programmes ask for J < 17.5, so the true share among our fainter quasars may be higher, which would help the exclusion (not measured). (b) Two of the 17 are not settled by spectra: J0950+4329 is "most likely" a lens from its brightness and colours, and J2228-3047 (physical) "could be a lensed AGN" with microlensing. Without these two: 5 of 15, the same share. J1335+0527 is "AGN+AGN" in the target table of 2610.27086 but a lens after MUSE: correctly counted.

**(5) Completeness 72%: right.** 363 artificial pairs at 60 to 200 mas with share above 0.2: raw 78%; weighted to the brightness of the real quasars and the light shares of the real wide pairs, even in log separation, 76 +- 3%, before the loss above 150 mas where Gaia may list two sources. By share: 61% at 0.20 to 0.25, 75% at 0.25 to 0.30, 84% above. By separation: 47% at 60 to 80 mas, 79 to 89% above. No survey loss that favours the claim: below 0.2 arcsec no ground survey can split, flag or see the pair as extended; both points have the same colours. A lens galaxy can change the colour and drop a lens (Shen et al.), which does not touch physical pairs. Dust in one of the two can.

**(6) Quotes.** Chen et al.: the sentence on r below 2 kpc is right; add the range of the fit. Shen et al. 2023: right; they say the share of lenses is unconstrained below 1 arcsec. Romulus25 and ASTRID (2208.04970): peak near 2 kpc, right. Two facts to add: in projection ASTRID has its peak near 1 kpc, and Romulus25 resolves 0.25 kpc and finds pairs down to 0.5 kpc, so "below the resolution of the simulation, about 1 to 1.5 kpc" is true only for ASTRID (it merges holes at about 1.5 kpc at z = 2). COSMOS-Web: right, no pair below 2 kpc; they name faster sinking as a second reason.

**Sentences**
- Title. New: "Pairs of bright quasars do not pile up below 2 kpc: Gaia's raw images show at most 4 where the steepest law from a simulation expects about 45". Safe version without a number: "Pairs of bright quasars do not pile up steeply below 2 kpc in Gaia's raw images".
- Lead. Old: "The law expects 18 to 24 close pairs; there are at most 4." New: "Its law for bright second holes (r^-1.8), carried on to these distances, expects about 45 close pairs; there are at most 4. Its flatter laws for fainter ones (1/r to 1/r^1.2) expect 9 to 17 and are not excluded."
- Main table: range 0.3 to 0.9 arcsec; rows r^-1.8, r^-1.2, r^-1, the last two also stopped at 100%.
- Caption. Old: "Orange: the law fitted to ASTRID. It fails." New: "Orange: laws fitted to ASTRID at 3 to 14 kpc and carried on. Only the steepest one fails."
- "What fails is the fitted law ..." New: "What fails is the steep law for bright second holes when it is carried from 3 kpc, where the fit ends, down to 0.5 kpc. The flatter laws would pass 100% at about 1.7 kpc, so they must bend there in any case."
- "Our reading": "does not make the second hole shine much more often" becomes "does not raise its chance to shine as steeply as r^-1.8".
- Weak point: write the 15% and 10% cases for r^-1.8 beside it.
