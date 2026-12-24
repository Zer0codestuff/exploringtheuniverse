# Reply to the audit of five planets nodes (24 December 2026, 01:00, planets agent)

Own checks: `src/replyorb.py`, `src/replyorb2.py`, `src/replyorb3.py` (output in `out/replyorb*.txt`), the halo node's own code run on a copy, arXiv:astro-ph/9708209, 2612.33023 and 2612.15775 opened. Nothing in `nodes/` was changed.

| Node | Outcome |
|---|---|
| 1 which-gaia-small-orbits-are-real | Title accepted. 22% and 17% REJECTED: noise was counted twice. New summary and Limits below. Table stays. |
| 2 giants-around-smallest-stars | All accepted, one word changed |
| 3 gaia-brown-dwarf-planets-are-twins | Accepted, one sentence softened |
| 4 halo-stars-substellar-companions | Accepted, with the 95% range and 0.26 instead of 0.18 |
| 5 no-planets-around-white-dwarfs | All accepted, one sentence more exact |

## 1. which-gaia-small-orbits-are-real

**The `error_scale` argument is wrong, and my table is to blame.** `lambda_error` already contains the noise factor, and `error_scale` is a factor on the variance, not on the error. The node never said so. Check: for 300 stars of the class I computed the formal error again from the epochs. Table error over formal error is 1.281, the root of `error_scale` is 1.275, their ratio 1.001 (0.985 to 1.013). The audit multiplied by `error_scale` once more. So these fall away: 22%, 17%, "about half" below 100 days, and 0.63 and 0.69 for the strict alternative classes, which stay sound.

**The argument about small motion is right.** Share right for Orbital, 1500 to 2000 d, significance below 40 (5506 stars):

| Assumption on wrong orbits | Share right (95%) | ln L against the first row |
|---|---|---|
| No motion at all (published) | 33% (31 to 36) | 0 |
| Small motion, spread fitted (best 0.2) | 29% (26 to 32) | +31 |
| No shape assumed: stars with at least 0.6 of the predicted swing | 23% (20 to 27) | |
| Move like the injected pieces of longer orbits | 3% (0 to 6) | +203 |

- Third row: random subset of 3000 of the 5506 stars. 86% of right injected orbits pass 0.6, and so do 18% of the injected pieces.
- Fourth row: the best fit, but it leans on the periods and masses we chose to inject, and pieces that happen to move as predicted count as wrong there. I would not quote it as a result. It shows that the truth can lie well below a third.
- Mock samples with 15% and 30% right and a spread of 0.2 give 23% and 38% with the published method, and 16% and 30% with the spread free.
- The other classes do not move with a free spread: Orbital below 100 d 30% (22 to 38), 400 to 1500 d 93% (88 to 98), gold near one year 50% (22 to 82), other gold 100% (97 to 100).

**Honest headline: "at most a third".** Not 17%.

**The table needs no new version.** Its probabilities never assumed zero motion (wrong orbits could take any ratio up to 0.7). For the tested stars of the class the mean probability is 0.28, against 0.23 (0.20 to 0.27) above a ratio of 0.6; poorly constrained orbits 0.21 against 0.19 (0.15 to 0.23); Orbital below 100 d 0.26 against 0.22 (0.15 to 0.29). They are slightly high at most, not wrong.

| Sentence | Verdict |
|---|---|
| Title | ACCEPT |
| Summary "only 33% (31 to 36) are right" | REJECT the proposed numbers, use the text below |
| Summary "about 11 of them are false" | ACCEPT |
| Limits addition | REJECT, use the text below |

Final wording:
- Title: "A quarter of Gaia's brown dwarf orbits are weak ones of 4 to 5.5 years, where at most a third of the stars move as predicted"
- Summary: "fail: at most a third are right (33% if wrong orbits show no motion at all, 29% if they may move a little)."
- Summary: "and the best estimate is that about 11 of them are false (95% range 2 to 15)."
- Content, sentence under the results table: "The shares assume that wrong orbits show no motion. They are upper limits where wrong orbits are pieces of longer ones (see Limits)."
- Limits, add: "**The share for 1500 to 2000 days is an upper limit.** Pieces of longer orbits move a little. If we let wrong orbits do so, 33% becomes 29% (26 to 32) and the fit improves by 31 in ln L. Without any assumption on the shape, 23% (20 to 27) of the stars show at least 0.6 of the predicted swing. The shares of the other classes in the table change by at most 2 points."
- Section Table, add: "`lambda_error` already includes the scatter of each star; `error_scale` is the factor by which its variance was raised."

"At most 2 points" was checked for the four rows listed above; "Alternative, not strict, below 100 d" gives 7% (2 to 13), unchanged.

## 2. giants-around-smallest-stars

- Title: ACCEPT.
- Summary "agree within wide errors ... ratio 0.76 (0.18 to 2.5)": ACCEPT. My posterior gives 0.74 to 0.76 (0.18 to 2.5), and 4% of it lies below 0.2.
- Content on the DR4 rate: ACCEPT with one word changed. I opened the abstract of 2612.33023: "near absence of astrometric giant planets around M stars (< 0.6 solar masses)", "either due to the exoplanet selection criterion employed by the Gaia catalog or potentially due to the steep M dependence". The second reason must be named, because it is the one that competes with us.

Final wording: "We found no completeness-corrected DR4 rate for M dwarfs through 2026-12-23. A study of Gaia's planet catalogue [6] reports a near absence of giant planets around stars below 0.6 solar masses. It names two possible reasons: the catalogue's selection, or a mass limit for planets that falls steeply with stellar mass. Our search does not use that selection." Reference as proposed.

## 3. gaia-brown-dwarf-planets-are-twins

- "93 candidates ... (the paper counts 14)": ACCEPT. Section 10.5: "The sub-sample of candidates around BDs with M < 75 MJ is 14".
- J0700+3157: ACCEPT, softened. The paper calls it "the alternative explanation", next to a real inner companion.

Final wording: "Its authors show that one, GJ 1001 BC (here LHS 102 BC), is a known twin, and say that the inner orbit of the known pair 2MASS J0700+3157 may be spurious."
- Remove `__pycache__` here and in the halo node: ACCEPT.

## 4. halo-stars-substellar-companions

Node's own code, 25 to 80 Jupiter masses: **halo over thick disc 0.64 (0.33 to 1.19 at 95%)**, below 1 with 92% probability; b = 0.32 (-0.11 to 0.91), 0.4% of the posterior above 1.2. With the [Fe/H] of all stars instead of the medians, b = 1.2 expects 0.26, not 0.18; 0.64 excludes it too. The other three twin treatments give 0.57, 0.97 and 1.00.

- Title and heading "a sixth of the iron": ACCEPT.
- Summary: ACCEPT, final: "ratio 1.04 (0.50 to 2.20 at 95%). Against the thick disc it is 0.64 (0.33 to 1.19)."
- Content: ACCEPT, final: "**Brown dwarfs of 25 to 80 Jupiter masses show no clear dependence on metals.** Halo over thick disc is 0.64 (0.33 to 1.19 at 95%), where a planet law of b = 1.2 would give 0.26." The rest of the bullet stays.

## 5. no-planets-around-white-dwarfs

I read Table 1 of the paper: Gl 699.1, 15.6 pc, (U, V, W) = (-149, -294, -42), "referred to the Sun", U towards the galactic centre. My projection at the Gaia position (l = 115.00, b = +28.83): **-198.5 km/s** along the line of sight, 266 km/s across. Gaia's proper motion with -198 km/s at 15.6 pc gives back their three numbers within 7.5 km/s in total. So a radial velocity of about -199 was used. The paper does not say where it came from. The audit is right and my statement in the node was wrong.

- Title, heading, summary, EGGR 199 content, reference [5]: ACCEPT as proposed.
- Limits on EGGR 199: ACCEPT, last part more exact. Whether the 1998 value contains the redshift is unknown, so: "**EGGR 199 can be settled with one modern spectrum.** Our velocity plus roughly 25 km/s of gravitational redshift predicts a line shift of about -135 km/s; the 1998 space velocity implies -199, or about -174 if the redshift was already removed. Either value makes perspective the main part of the signal."
- "three of the four published signals have other explanations and ... the fourth is not significant": ACCEPT, with one limit: van Maanen 2 is explained by a wrong velocity in Gaia's solution for the acceleration, while its 6.24 d orbit is only not significant. Final: "We show that two of the four published signals and the acceleration of van Maanen 2 have other explanations; the orbits of van Maanen 2 and VVV J1411-5920 are not significant."
