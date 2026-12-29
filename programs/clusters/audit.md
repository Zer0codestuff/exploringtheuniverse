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

## unknown-asteroids-seen-by-gaia (text of 29 December, 15:35): FIX, then a new clean run. Orbits and links PASS
Own code: `data/clusters/aud/ast_orb.py`, `ast_link.py`, `ast_extra.py`, `ast_all.py`, `ast_ij.py`, `ast_census.py`, `ast_ctrl.py` (own integrator, light time, bending by the Sun).
- **(a) Orbits: PASS.** G, I, J, N, M refitted from a displaced start. chi2 120.8/252, 9.0/52, 12.9/44, 8.5/44, 12.8/64 (node 103.7, 9.0, 12.1, 8.5, 12.8; the difference for G is my error model along the scan). The elements agree to the digits printed. Places in 2027 differ by at most 0.38 arcsec (G) and 0.17 (others), errors agree.
- **(b) Links: PASS.** I and J, three series each. From Gaia and ONE series, the second one is the only match in 800 days; the file moved by 40 dates and turned to 8 places gives none in 48 searches. From Gaia and TWO series, the third is found again, with no false one in 48 searches. So a false triple is out of the question.
- **Important, better data exist: I and J have three more series in the same file that the node does not use.** All fit in place, motion and brightness range:
  - I: 5R5C867 (E12, 7 September 2005; chi2 +2.8 for 6 numbers) and IUe9566 (F52, 24 April 2026; +2.6 for 6). With both: chi2 13.6/64, arc 20.6 years, **largest error in 2027 falls from 18.2 to 0.6 arcsec**.
  - J: SN9D479 (G96, 3 July 2011; +2.9 for 8). chi2 15.8/52, arc 13.0 years, **error in 2027 from 12.7 to 0.8 arcsec**.
  - The same search (inside 3 sigma, fitting motion, whole file 2002 to 2026) finds no unused series for the other 17 bodies, B, Q and the eighth Skydex body. False matches with the file moved by 10 dates: 0 for 21 of the 22 bodies, 1 for U.
  - To do: add the three series, new orbits, table, ephemeris, and find out why the search missed them. The "0.2 to 18 arcseconds" of title page, summary and text then becomes 0.2 to 14 (O is now the worst).
- **(c) Not known: PASS** by elements (1,604,127 orbits of 29 December). Nearest neighbours by the distance of elements: 0.012 to 0.066 for the 19, against 0.0004 for the true match Q = 2026 RW35. The closest pairs (E and 2010 TA233, T and 2021 VL63, U and 2007 VL17) are known well enough (3, 6 and 2 oppositions) and stood 107, 27 and 146 degrees apart when last seen. The eighth body has no name either.
- **(d) Census: the sums agree** (1,274 + 270 + 175 + 147 + 91 = 1,957; 22 + 1 + 1 + 1 + 2 + 25 = 52; weights 224; 0.05 percent). Three corrections:
  1. **The control is not independent.** The two efficiency factors for missing runs were fitted on objects named since January 2025 (6 objects, 7 runs), and the control uses the same kind of objects: 8 of its 18 runs, with 57 of 116 of the weight, belong to those six. The part never used for the fit (objects of one season) gives 31 (0 to 66, counting errors only) against 37 true. That agrees, but it is a weak test.
     - Old: "the method gives 105 (45 to 221) below 20.25, and the true number is 99."
     - New: "the method gives 105 (45 to 221) below 20.25, and the true number is 99. This is only partly a test: half of the weight comes from the six asteroids on which the factor of three was measured. The others alone give 31 (0 to 66) where 37 are true."
     - Summary, old: "A control with names given since 2025 yields 105, true 99." New: "A control with names given since 2025, not fully independent, yields 105, true 99."
  2. Old: "was measured with 8 objects" New: "was measured with 7 runs of 6 objects"
  3. The eighth Skydex body was seen in two runs, so the 52 runs belong to at most **48** bodies, not 49. Old: "52 runs of at most 49" (text and summary) New: "52 runs of at most 48".
- **(e) Title and summary.** "At least 19" is true, but with the eighth body 20 are now known; suggest "20 bodies ... 19 of them in the table". "Good enough to find them again" holds for the place. M reaches only magnitude 24.1 in 2027, so it needs a large telescope; say so. "a = 3.350 au, e = 0.376" for the eighth body is for 2017; at the epoch of the table (9 June 2026) I get 3.3594, 0.3745, 23.67 degrees.
- **(f) Earlier work: now correct.** I compared the source numbers and series: A, D, F, G, T, U and B are in the Skydex list with the same series (D has one more here), and 13 are new. E, H, L, N, O and S are listed there as unidentified; C, I, J, K, M, P and R do not appear. 2010 MQ75 is not named there.
- `verify.py` last ran on 24 December, before the text and `tracks.csv` changed. A new clean run is needed.
