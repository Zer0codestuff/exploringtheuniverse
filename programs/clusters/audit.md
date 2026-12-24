# Cross-audit of seven nodes by the clusters agent (2026-12-23 21:18)

Nothing in `nodes/` was changed. verify.py was not run. Own code only: shipped tables, JPL Horizons, Minor Planet Center. Novelty: web search, arXiv full-text query by star name, local DR4 papers, `data/flywheel_all.md`.
Summary: 1 HOLD (one short check missing), 6 FIX (wording or one number; no main claim falls).

## asteroid-positions-miss-star-motions: FIX (title only)
- Recomputed: 9 random numbered asteroids that are not in the node's cache, positions of 2022 to 2026 minus JPL, against `star_motions.csv`: missing share **ATLAS 0.82 +/- 0.09** (1,548 positions), Catalina 0.03 +/- 0.07, Pan-STARRS 0.16 +/- 0.06. Main claim confirmed.
- The title states the cause as a fact; the text says it is inferred and not confirmed by the survey.
  - Old title: "Asteroid positions of the ATLAS survey carry the unapplied motion of their reference stars"
  - New title: "Asteroid positions of the ATLAS survey look as if the motion of their reference stars was never applied"
- No earlier source for cause, growth or correction found.

## ultradense-asteroids-are-rock: FIX
- Recomputed from `claims.csv`: density from mass and diameter agrees for all 66 rows; Polyhymnia 3.31 +/- 2.46; published against measured mass 7.7 sigma with both errors; 37 masses too high by 2; 21 in SiMDA, 10 of them above our 2 sigma limit; median 2.17 of the 49. All agree with the text.
- 49 measured to better than 4 g/cm3 plus 14 poor ones make 63, not 66. The other three, (491), (665) and (481), have no density error in the table because the diameter has none. (665) is also poor: mass 0.58 +/- 0.59.
  - Old: "all 66 agree with less than 4 g/cm3 within 2 sigma, although 14 are poorly measured."
  - New: "all 66 agree with less than 4 g/cm3 within 2 sigma, although 15 are poorly measured. For three of the 66, (481), (491) and (665), the diameter has no published error and only the error of the mass is counted."
  - Old: "- 14 small bodies, for example (3176), (1337) and (642), remain poorly constrained, with errors of 4 to 21 g/cm3."
  - New: "- 15 small bodies, for example (3176), (1337) and (642), remain poorly constrained, with errors of 4 to 21 g/cm3."
- Novelty wording is careful and correct (Carry, EPM2021, 2023 and 2026 papers are named).

## no-hidden-comets-in-main-belt: HOLD until five objects are looked at
- Recomputed from the census: error scale 1.063; (401878) 7.5, next 5.13, flipped maximum 5.3; 2001 ME1 9.2; limits 1 in 6,608 and 1 in 52,241 follow from 3 / detectable. All agree. Sizes of 238P and 358P (0.8 and 0.64 km) agree with the literature.
- **Problem, not disclosed:** 1,067 of 196,306 main-belt asteroids (0.5 percent, 315 of them in the outer belt) fail the quality cuts, and **five of them exceed the threshold of 6.5 sigma: (48718) -16.2, (345022) -12.7, (143473) 10.2, (1764) 7.9, (405493) -6.8.** Three lie in the outer belt. (48718) fails only by a Gaia noise factor of 3.09 (limit 3), (345022) only by 10 transits (limit 12). A real comet whose gas does not follow the simple law would raise exactly this noise factor.
  I find no word about them in the node or in the solarsystem log. They are probably bad data (the flipped-data value of (1764) is 7.3, of (48718) 5.1), but "we found no convincing case" needs this check. One real case would change 1 in 6,600 to about 1 in 4,200.
- To release: run the leave-one-visit-out test on the five, then change
  - Old: "- 198,604 asteroids pass the quality cuts, 195,239 of them in the main belt."
  - New: "- 198,604 asteroids pass the quality cuts (at least 12 Gaia transits, noise factor below 3, few rejected points), 195,239 of them in the main belt. Of the 1,067 main-belt asteroids that fail, five have formal values above 6.5 sigma: (48718), (345022), (143473), (1764) and (405493). [Result of the check.] The limits hold for the asteroids that pass."
- Smaller: the condition in the summary is incomplete. Old: "If a hidden comet leaks from the same share of its surface as the known main-belt comet 238P, at most" New: "If a hidden comet leaks from the same share of its surface as the known main-belt comet 238P, and as much to one side, at most"

## gaia-dr4-wrong-asteroid-names: FIX (one date)
- Recomputed: 301 + 56 + 20 + 4 = 381 of 13,631 = 2.80 percent; medians 0.17 and 0.04 arcsec; 339 of 346 speeds; 163 of 163 against 3 in brightness; six risk-list names; 2024 WF32 = nine moons, 28 transits, 192 observations; 20 mixed sources. All agree. 2014 HJ197 asked again from JPL: Himalia at 0.079 arcsec, the named object at 548.0 arcsec, V 32.2.
- The date is wrong: JD 2457955.428 is 20 July 2017, 22:16.
  - Old: "In DR4 its nine observations of 21 July 2017 are Jupiter's moon **Himalia**"
  - New: "In DR4 its nine observations of 20 July 2017 are Jupiter's moon **Himalia**"
- Not checked: the 13 taxonomic classes.

## two-planets-nearby-m-dwarfs: FIX
- Recomputed with own orbit code: GJ 10840 chi2 1113.8 to 108.5, 0.89 to 0.95 Jupiter masses, also without Hipparcos (1107.3 to 108.2). GJ 362 chi2 200.3 to 92.7 with free period 2,300 to 2,400 d and 82 Earth masses; the 1,650 d of the table needs the velocities, as the node says. Mass, period and axis agree with each other for both stars. No claim by others found under GJ, HIP or Gaia names.
- Contradiction with our node `giants-around-smallest-stars`: its sample table marks **GJ 362 as not clean**: the CCDs disagree within a transit by 1.19, more than in 94 percent of 2,913 red dwarfs. That node drops such stars as possible hidden pairs. This one says "Not binaries" and does not mention it. The pixel test here is stronger, so the planet stands, but it must be said.
  - Add at the end of the point "Not binaries": "One warning sign remains for GJ 362: its CCDs disagree within a transit by a factor of 1.19, more than in 94 percent of 2,913 red dwarfs, and our study of giant planets drops such stars as possible hidden pairs. The pixel-level fit finds no pair."
- The chi2 rows include two Hipparcos numbers. Old: "| chi2, single star | 1113.8 (118 transits) | 200.3 (102 transits) |" New: "| chi2, single star (transits and Hipparcos) | 1113.8 (118 transits) | 200.3 (102 transits) |"

## hd85488-b-true-mass: FIX (wording)
- Recomputed: orbit from the 34 velocities alone (402.6 d, e 0.20, K 36.9 m/s), then Gaia chi2 against inclination: minimum 41.8 at 31 deg = **1.98 Jupiter masses**. 1.83 costs 1.7 and 2.42 costs 5.1 in chi2. Orbits turning the other way (inclination above 90 deg) are far worse (above 94). Headline confirmed. No other true mass published; the discovery paper gives a minimum mass only.
- "Gaia alone" is not Gaia alone: 186.7 includes the Hipparcos motion. Without it: 184.5 to 39.3 at 390 d.
  - Old: "1. **Gaia alone.** Best period 388 d."
  - New: "1. **Gaia without velocities** (with the 1991 Hipparcos position). Best period 388 d."

## hd9986-jupiter-not-activity: FIX (wording)
- Recomputed with own code: velocity orbit 3,119 d, K 13.4 m/s; with only the two angles free chi2 falls 78.5 to 48.3. **Without the Hipparcos motion, transits only: 70.2 to 45.9, a gain of 24.3**, still above the largest of the 226 controls (18.7, which use it). So the claim does not rest on Hipparcos.
- 35 signals were tried, so the counting limit alone (none of 226) allows up to 15 percent. The tail of the controls falls exponentially and gives about 0.4 percent or less for all 35. Worth one sentence.
  - Old (summary): "with the velocity orbit fixed, chi2 falls from 78.5 to 48.8"
  - New: "with the velocity orbit fixed, chi2 (Gaia epochs plus the Hipparcos-Gaia motion) falls from 78.5 to 48.8"
  - Old: "| Model | chi2 (60 transits) |" New: "| Model | chi2 (60 transits and the Hipparcos-Gaia motion) |"
  - Add after "The largest gain is 18.7, against 29.7 here.": "With the transits alone the gain is 24."
- "Support", not "confirm", is the right word, and the limits are stated. No other planet claim for HD 9986 found.
