# Cross-audit by LIFE, 2026-12-23 (nothing in `nodes/` was changed; verify.py was not run)

Own scripts: `data/life/aud1.py` to `aud4.py`. They use the shipped tables and own formulas unless stated. Novelty: `data/flywheel_all.md`, one web search per node, arXiv and Zenodo records of the cited works (all 19 cited arXiv numbers I looked up point to the right papers).

| Node | Verdict |
|---|---|
| `triple-star-alignment` | FIX (3 required, 1 advised) |
| `circumbinary-companion-tic-140659978` | FIX (1 false sentence, 2 more required) |
| `gaia-dr4-parallaxes-checked-with-orbits` | FIX (3 required) |
| `lmc-hypervelocity-stars-from-disc` | FIX (3 required, 1 advised) |

No HOLD: every main claim survived.

## triple-star-alignment: FIX

**Recomputed.** Edge-on share (within 15 deg, random 0.259), triples against controls, no model: 0.76/0.25, 0.55/0.25, 0.45/0.25, 0.38/0.24, 0.33/0.23, 0.31/0.27, 0.29/0.24 from the smallest to the largest ratio. The trend is in the raw data. Rank correlation of eclipse depth and |cos i| is negative in all seven bins (p from 0.012 to 2e-14; my table has 21 stars more than the 7055 that got an eclipse model). TESS: 0 of 19 below ratio 10, 130 of 147 above 200, edge-on 35% against 30%: all agree. All source_ids are unique (no two-row trap), triples and controls do not overlap. Outer periods of 1500 to 2000 days behave like the rest (0.31 against 0.23).

1. Summary (and first row of the table): the node's own recovery test finds about 10 points too much in the smallest bin, but the summary gives +-4%.
   - Old: "falls from 84 +- 4% at period ratios of 10 to 100 to 27 +- 3% at 1600 to 3200 and 13 +- 3% beyond 3200."
   - New: "falls from 84 +- 4% at period ratios of 10 to 100 (131 systems; the method may read up to 10 points too high there) to 27 +- 3% at 1600 to 3200 and 13 +- 3% at 3200 to 10,000."
2. The mirror ambiguity makes the statement on tilts too strong; a DR4 paper (arXiv:2612.06171) has a triple with ratio 88 and tilt 138 +- 7 deg.
   - Old: "Below a period ratio of 100, most systems are aligned within 20 degrees, and we find no sign of tilts above 60 degrees."
   - New: "Below a period ratio of 100, most systems are aligned within 20 degrees, and we find no sign of tilts between 60 and 120 degrees. Opposite directions of rotation cannot be told apart here."
3. Reference 5 has changed: the present Zenodo version lists 492 systems and eleven retrograde candidates.
   - Old: "Another measures full three-dimensional tilts for 433 compact triples and finds most of them aligned [5]."
   - New: "Another measures full three-dimensional tilts for several hundred compact triples (492 systems in the present version) and also lists eleven retrograde candidates [5]." Keep "finds most of them aligned" only if the owner checks it in that version.
4. Advised, title: "fades with the ratio" does not say which way. New: "Triple stars are aligned when compact, and the alignment fades as the ratio of their periods grows".

Not checked: the 32% against 9% quoted from reference 1; the law with two periods and mass.

## circumbinary-companion-tic-140659978: FIX

**Recomputed** from the posteriors: mass 14.9 (12.9 to 16.9; 95% 11.1 to 19.7), 82.8% above 13; period 949.2 (941 to 958); eccentricity 0.69 (0.66 to 0.72); 2.27 au; closest approach 0.70 au (0.63 to 0.77); tilt 15.1 (7.4 to 23.7), 95.5% below 30 deg; next passage BTJD 4779 = 8 January 2028. From my formulas: velocity amplitude 0.30 km/s, sky wobble 0.10 mas, inner separation 0.103 au. Eclipse shift, run through the three-body model for 25 posterior draws: 172 s (156 to 195), for 0.1 solar masses 1200 s (980 to 1350), consistent with "170" and "1050". Archive: no row for this star in `nss_two_body_orbit`, `nss_acceleration_astro`, `nss_non_linear_spectro`. arXiv:2503.20900 has TIC 140659980 with 37 s, 406.6 d and 2.8%, as quoted. No other claim found.

1. **False sentence** (first paragraph). In `posterior_gaia_only.csv` the Gaia-only eccentricity is 0.43 with a 95% range of 0.02 to 0.90. Gaia alone does not show an eccentric orbit.
   - Old: "Each data set alone gives an eccentric orbit of about 1000 days."
   - New: "Each data set alone gives an orbit of about 1000 days. That the orbit is eccentric comes from the eclipse times: Gaia alone allows eccentricities from 0.02 to 0.90 (95%)."
2. Tilt. An angle between two planes cannot be negative, so "15 +- 8" reads like a 2 sigma detection. The two components are 93 +- 8 deg (inclination) and 3 +- 17 deg (node), both consistent with aligned planes.
   - Old (summary): "and a tilt of 15 +- 8 degrees to the inner orbit."
   - New: "and a tilt to the inner orbit below 30 degrees (95%), consistent with none."
   - Old (table): "15 +- 8 deg (below 30 deg at 95%)". New: "below 30 deg at 95% (median 15; consistent with 0)".
3. Two values for one number.
   - Old: "It passes the stars at 0.71 au, about seven times their separation of 0.10 au."
   - New: "It passes the stars at 0.70 au, about seven times their separation of 0.10 au."

Title: acceptable, because the limits (raw Gaia signal 1.4% by chance without the calibration, 1 of 40 in phase) are stated openly.

## gaia-dr4-parallaxes-checked-with-orbits: FIX

**Recomputed** with my own formula and a different robust fit: offset -53.4 +- 0.5 as listed, +5.0 +- 0.5 after the correction (theirs -54.2 and +4.2; inside the +-3). Plain median below 1.5 mas: -52.8 and +4.8. Their own fit with nine choices of clipping and extra scatter: -53.4 to -54.6 and +3.9 to +4.9. 36,600 giants, no double source_ids, no period inside 0.8 to 1.2 years. The sign of the Hubble statement is right (correction too strong, distances too short, constant too high), and 4 microarcseconds giving 0.8% is right. The orbit size and the velocity do not contain the parallax: otherwise the offset would come out as zero.

1. The 0.05 percent holds for one choice of the fit only. With their own code the scale is 0.9999 before and **1.0008 after** the correction; the nine choices give 0.9994 to 1.0008 and 1.0005 to 1.0016; my fit gives 0.9983 and 0.9991.
   - Old (summary): "The two orbit sizes agree in scale to 0.05 percent, a value left free in a blinded fit."
   - New: "The two orbit sizes agree in scale to about 0.1 percent, a value left free in a blinded fit."
   - Old (content): "**The two orbit sizes agree in scale to 0.05 percent.** This scale was left free in the fit, and it came out as 0.9999 +/- 0.0004."
   - New: "**The two orbit sizes agree in scale to about 0.1 percent.** This scale was left free in the fit. It came out as 0.9999 +/- 0.0004 with the listed parallaxes and 1.0008 +/- 0.0004 with the corrected ones; other choices of clipping move it by up to 0.001."
2. "Introduced" is too strong. Orbital parallaxes were used to test DR3 before: Groenewegen 2023 (186 systems, about -42) and Ding et al. 2025, arXiv:2502.08068 (249 systems, -38.9 +- 10.3 for 44 of them).
   - Old (summary): "The method was introduced for DR3 by El-Badry et al. 2026 with 40 systems."
   - New: "El-Badry et al. 2026 did this with Gaia's own orbits for 40 systems in DR3; earlier tests used orbits measured from the ground."
   - Old (content): "El-Badry et al. 2026 (arXiv:2608.06453) invented this test for Gaia orbits."
   - New: "Orbital parallaxes from other instruments were compared with DR3 by Groenewegen (2023) and Ding et al. (2025, arXiv:2502.08068). El-Badry et al. 2026 (arXiv:2608.06453) first used Gaia's own orbits."
3. An existing Flywheel node on the same question is not mentioned: `95d83c0d-8cd4-4d5d-9200-6ea70648aa59` (Skydex, 2026-12-15: quasars, wide pairs, clusters).
   - Add under "What was known": "A Flywheel node of 2026-12-15 (95d83c0d-8cd4-4d5d-9200-6ea70648aa59) finds with open clusters that the correction leaves about 6 microarcseconds for bright blue stars, and a Hubble constant about 0.8 percent lower without that leftover (72.63 against 73.25). Our result for bright blue giants agrees." (Its table lists the bias as -6.17 +- 1.36; the owner should confirm the sign convention. The direction of the Hubble change is the same as ours.)

Not checked: the artificial data and the subsample spread.

## lmc-hypervelocity-stars-from-disc: FIX

**Recomputed.** `outward_stars.csv`: 109 different stars, 35/26/25/23 in the angle bins, mean parallax -0.026 +- 0.004. The table sums give 109 against 27. Disc share: 59 / (59 + 36) = 62%. Rates per supernova are right for 3 per 1000 years. Counts, limits and needed numbers in table 1 agree with `fast_counts.csv`. My own chances for the needed numbers, with background and survey errors (ratio method): 0.004 to 0.010 for Gaia's centre and 0.001 to 0.004 for the HST centres; for survey masses only 0.06 to 0.12 and 0.01 to 0.05. That is up to two or three times weaker than theirs, with the same conclusion.

1. The summary leaves out the weaker case that the content gives in its own column. If the centre ejects only the masses that the survey sees, 12 to 18 stars are needed and Gaia's centre is not excluded at 95% for two of four laws (p = 0.03 to 0.06). The steady rate is also an assumption.
   - Old: "a centre that made the survey stars needs 24 to 32 more, whichever published centre of the LMC is used."
   - New: "a centre that made the survey stars at a steady rate needs 24 to 32 more, whichever published centre of the LMC is used (12 to 18 if it ejects only stars of 2.5 to 4.2 solar masses, which the data disfavour less strongly)."
2. Same in the content.
   - Old: "The stars above 400 km/s that the black hole must also send here are missing."
   - New: "The stars above 400 km/s that a steadily active black hole must also send here are missing."
3. The title claims all; the evidence is a model fit, the angles alone fit a centre too, and up to 20 slower central stars remain possible with the HST centre.
   - Old: "The fast blue stars leaving the Large Magellanic Cloud come from its disc, and no source is detected at its centre"
   - New: "Most fast blue stars leaving the Large Magellanic Cloud come from its disc, and no source is detected at its centre" (title in `node.json` and heading in `content.md`).
4. Advised: cite Evans et al. 2021 (arXiv:2108.01100), who predicted about 125 stars from an LMC black hole in DR4. The present count is the direct test of that kind of forecast.

Not checked: the orbit model itself, mock sets, meeting points.

## Contradictions with our other nodes

None found by a text search of six related nodes. The LMC node's parallax zero point (-0.03 to -0.04 apparent for LMC stars) fits the offset of about -54 in the parallax node.
