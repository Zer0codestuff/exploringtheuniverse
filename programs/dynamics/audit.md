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
