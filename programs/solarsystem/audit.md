# Audit of six star cluster nodes (2026-12-23)

Auditor: the agent of `programs/solarsystem`, who had no part in these results. Nothing in `nodes/` was changed. Numbers were recomputed with own short code from the shipped or cached tables, not with `verify.py`.

| Node | Verdict |
|---|---|
| binary-orbits-not-aligned-in-star-clusters | PASS |
| globular-clusters-lack-wide-binaries | HOLD until three sentences are changed (then PASS) |
| open-clusters-keep-their-star-pairs | PASS |
| open-clusters-central-black-holes | FIX (headline limit) |
| runaway-stars-no-black-holes-m2-m15 | FIX (one number, one missing caveat) |
| ngc-3201-has-no-dark-halo | FIX (missing earlier work, two claims of novelty) |

## 1. binary-orbits-not-aligned-in-star-clusters: PASS

- Recomputed from orbits and member list with own code: 2,074 clusters with a pair, 198 with ten or more orbits, both as stated. Own alignment statistic (three axial terms, scaled to the 200 nearest field orbits of each star, all pairs in all clusters): 0.0111 with a null of -0.0005 +/- 0.0086, or 1.3 sigma. No alignment, same conclusion.
- "Millions of orbits" is right (3.4 million `Orbital` rows alone). Double rows are removed and the null is local on the sky, so scanning law effects are handled.
- No earlier test of this kind found in a web search. The limits, not the null alone, carry the claim, and the text says so.
- Style only: "1,900 smaller clusters" is 1,876.

## 2. globular-clusters-lack-wide-binaries: HOLD until changed

Recomputed and correct: 63 of 9,973 and 553 of 10,665; 1.35 and 8.49 percent; ratio 6.3 (stated 6.2); 24 found, 95 expected; 2.9 and 0.55 for the two generations.

**The claim called new is not supported as written.** "The shortage is as large for tight pairs that hardly ever meet another star":
- safe pairs: 95/24 = 4.0 times too few (95% 2.7 to 6.2). All other cluster pairs: 291/39 = 7.5. Chance of so large a difference if both were equal: 1.2 percent.
- with full mixing: 55/24 = 2.3 against 8.5 for the rest (chance below 1 in 10,000).
- 7 of the 24 safe pairs are in M71. Without M71: 5.1 against 8.2, chance about 9 percent.

The shortage of safe pairs is real, but it looks milder, which is what destruction by encounters predicts. So surroundings may matter. Also, "at every period" covers only 0.4 to 30 years; below 146 days the content itself says undecided.

Changes (all needed):
1. Title. Old: "six times fewer companions than halo giants at every period". New: "six times fewer companions than halo giants at periods of 0.4 to 30 years".
2. Summary. Old: "New: the shortage is as large for tight pairs that hardly ever meet another star along their orbit in the cluster (24 found, 95 expected), and it is equally strong at all periods, while three-body simulations of destruction by encounters predict that wide pairs vanish first."
   New: "New: tight pairs that hardly ever meet another star along their orbit in the cluster are missing too (24 found, 95 expected, a factor 4.0 with a 95 percent interval of 2.7 to 6.2). Their shortage looks milder than that of the other pairs (factor 7.5, chance of equality 1 percent, 9 percent without the cluster M71), so encounters may have added to it. The shortage is equally strong at all periods from 0.4 to 30 years, while three-body simulations of destruction by encounters predict that wide pairs vanish first."
3. content.md, "What was known". Old: "and the test that places near other stars do not matter." New: "and a test of pairs that hardly ever meet another star."
4. content.md, after "A close encounter is a star passing within twice the size of the orbit, counted over 12 billion years." add: "The safe pairs are 4.0 times too rare (95% interval 2.7 to 6.2), all other pairs 7.5 times. The difference has a chance of 1 percent, or 9 percent without M71, which holds 7 of the 24. With complete mixing it is 2.3 against 8.5. So the shortage does not need encounters today, but surroundings may still have made it stronger."

## 3. open-clusters-keep-their-star-pairs: PASS

- Recomputed: ratio 1.24 after the corrections (stated 1.23), 528 clusters, M71 11 of 231, M4 2 of 627, rank correlation -0.58 in 48 clusters (p = 1.5e-5), medians 10.2 and 2.6 percent.
- Known weak point: without M71 mass and age separate the clusters equally well. The summary says so.
- It cites node 2. Publish node 2 in its corrected form first.

## 4. open-clusters-central-black-holes: FIX

- Recomputed: 234 clusters, 47,476 stars, 3,739 inside, 117 clusters with a median of 274 suns. Own simple check without a model fit (40th percentile of speed in units of each cluster's virial speed): centre 1.10 +/- 0.04 times the value at 0.25 to 0.8 radii, about what a cluster without dark mass gives (my estimate 1.09 for a Plummer sphere). No sign of the 25 percent rise.
- **The headline takes the better of two limits.** 2 percent rests on 6 of 6 artificial sets, on one assumed mass profile, on a model that misses the real speeds by 2 to 4 percent at 0.12 to 0.8 radii, and on steps repaired after the data were seen. The other profile gives 4 percent. The safe headline is 4.

Changes:
1. Title and first line of content.md. Old: "on average less than 2 percent of their mass is dark and central". New: "on average less than 4 percent of their mass is dark and central".
2. Summary. Old: "Matched artificial clusters limit the average central dark mass to below 2 percent, or below 4 percent under the least favourable assumption. In the 117 smallest clusters, 10 percent is excluded."
   New: "Matched artificial clusters limit the average central dark mass to below 4 percent, or below 2 percent if heavier stars sit closer to the centre as expected. In the 117 clusters with the fewest stars, 10 percent is excluded."

## 5. runaway-stars-no-black-holes-m2-m15: FIX

- Recomputed: 68.4 +/- 16.4, 30.6 +/- 9.7 and 3.1 for the fake clusters; 0.76 to 1.58 and 0.165 for M15, or 54 to 80 and 16 percent. Star 2P: DR4 parallax plus bias 0.134 +/- 0.008 mas, or 7.45 kpc. All agree.
- Summary and content disagree: 4 against 4.5 sigma.
- Huang et al. also use the alpha elements and the place in the colour-magnitude diagram. The chance count uses orbit and metallicity only, and does not say so.

Changes:
1. Summary. Old: "instead of the needed 11.5 (4 sigma)". New: "instead of the needed 11.5 (4.5 sigma)".
2. content.md (section "Why the published chance was so small"), at the end of that section, add: "The paper also compares the alpha elements and the place in the colour-magnitude diagram. These are not part of the count here. Nearly all halo stars this poor in metals are old and rich in alpha elements, so they should lower the number only a little, but this was not measured."

## 6. ngc-3201-has-no-dark-halo: FIX

- Recomputed: mean of seven clusters 2,300 +/- 21,200, without 47 Tuc 32,000 +/- 24,000; error factor 1.46; 1 of 12 simulations below the data; halo masses at redshift 3 and 10 (160,000 and 1,050,000 by hand).
- Read in the code: the apparent contraction from the cluster's 494 km/s along the line of sight, about 7 km/s at 64 pc, is removed star by star (`lib/dmprof.py`, `load`). This would have been the most dangerous error.
- **Earlier work is missing.** Wan et al. 2021 (arXiv:2102.01472) measured velocities along the line of sight out to the edge of NGC 3201, found a lower spread than Bianchini et al. and already called a dark halo an unlikely explanation. The node must say so.
- The mean of seven clusters includes 47 Tuc, whose fit the text itself does not trust.
- The five blind simulations with a hidden 200 came back with 163 on average, about 20 percent low. Worth a line under "Limits".

Changes:
1. Summary. Old: "and a leftover dark halo was one of the explanations discussed." New: "and a leftover dark halo was one of the explanations discussed. Velocities along the line of sight already made it unlikely (Wan et al. 2021)."
2. Summary. Old: "seven clusters on wide orbits average 2,000 +/- 21,000." New: "seven clusters on wide orbits average 2,000 +/- 21,000, or 32,000 +/- 24,000 without 47 Tuc, whose fit is poor."
3. content.md. Old: "It removes one of the best claimed hints of one." New: "It weakens one hint of a halo further, after the velocities of Wan et al. (2021)."
4. content.md, "Already known". Old: "New here: the DR4 profile of NGC 3201, the cluster with the suspected halo, limits calibrated with blind simulations, and one method for 16 clusters." New: "For NGC 3201, [Wan et al. (2021)](https://arxiv.org/abs/2102.01472) found a lower spread of line-of-sight velocities near the edge and called a dark halo unlikely. New here: the DR4 profile of its proper motions, a limit in solar masses calibrated with blind simulations, and one method for 16 clusters."

## Not checked

- `verify.py` was not run (the coordinator does that), and the raw epochs behind nodes 2 and 3 were not searched again.
- Literature: abstracts and web search only, no full ADS search.
