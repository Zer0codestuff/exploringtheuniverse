# 234 open star clusters show no central black holes: on average less than 4 percent of their mass is dark and central

![Speeds near the centre, and small clusters against artificial ones](figure1.png)

## Result

Do small star clusters keep the black holes that their most massive stars leave behind? Models of the Hyades, the nearest cluster, fit best with two to three of them, about a tenth of the cluster's mass (Torniamenti et al. 2023). Black holes would sink to the centre and make the stars there move faster.

One cluster has too few stars near its centre to tell. Here 234 clusters are stacked, each scaled to its own size and mass: 47,476 stars, 3,739 of them close to a centre.

- **All clusters:** the average central dark mass is **below 4 percent**, whatever the assumption about where the heavier stars sit.
- **Expected case:** if the heavier visible stars sit closer to the centre, as they do in real clusters, the limit is 2 percent. Artificial clusters with 2 percent look different from the real ones in all 6 trials; those with none look the same.
- **The 117 clusters with fewest stars** (typical mass 270 suns, like the Hyades): **10 percent, the share of two to three black holes, is excluded** (likelihood statistic 2 in the data, 18 to 27 in artificial clusters). One black hole each, 4 percent, is disfavoured: all 6 trials lie above the data, the nearest by 3.
- **The centre is not empty of extra mass.** Stars there are faster than star counts alone would give. The heavier visible stars, which sit closer to the centre, and 5 percent of white dwarfs explain it.

## What it means

Two to three black holes are not the normal state of a small open cluster. Either most black holes are thrown out when they form, or clusters lose them early.

The Hyades themselves are not in this sample: they are so close that their depth disturbs the measurement. They may be an exception.

A minority of clusters may still hold black holes. If half of the small clusters had 10 percent, all 8 trials would lie above the data; if a quarter had it, the data would be normal.

## Three clusters with claimed black holes

A Gaia DR3 study of nine clusters (arXiv:2510.21921) saw a central rise of the radial velocities in NGC 2516, NGC 3532 and NGC 6475, and suggested at least two black holes in the first two. In the motions across the sky the speed is flat to the centre: 0.85 +/- 0.14, 0.90 +/- 0.14 and 0.87 +/- 0.16 km/s inside 0.12 radii, against 0.77, 0.90 and 0.73 at 0.25 to 0.45. These clusters are heavy, so two black holes would be less than 1 percent of their mass. They cannot be excluded, but the rise is not seen here.

## How it was measured

- **Clusters:** Hunt & Reffert 2024, within 1.2 kpc, older than 50 million years, more than 60 stars brighter than G = 16.
- **Motions:** own fits to the raw DR4 epochs of every star, so that double stars are not lost. The typical error is 0.05 km/s.
- **Model:** stars move at random in the gravity of the cluster plus a central point mass. The mass of each cluster is free. Double stars and field stars are described by wider parts, whose share is free at each distance from the centre.
- **Artificial clusters:** the same stars at the same places get new velocities, with and without a dark mass, and go through the same steps. All limits come from this comparison, not from the formal errors, which are too small. The dark mass is placed slightly off the assumed centre, because the centre is uncertain and black holes wander.

## What could be wrong

- **The analysis was repaired after the data were opened.** Rules were fixed before, but three steps turned out to be faulty: a velocity gradient fitted to each cluster removed real motion in small ones, the range allowed for cluster masses was too narrow, and the mean velocity of a cluster depended on the direction of the axes. The first two faked a dark mass of about 10 percent in small clusters. The third made results change by several units of likelihood. The present version replaces all earlier ones.
- **The model is not perfect.** At 0.12 to 0.8 radii real stars are 2 to 4 percent slower than in the artificial clusters, more than chance allows.
- **White dwarfs are assumed, not seen:** 5 percent of the mass, spread like the heaviest fifth of the stars. With 15 percent the clusters need no dark mass either, and the limit gets lower.
- **Few artificial sets** were made per case (4 to 8), so the limits are good to about half a percent, and "all trials" is not a precise probability.
- **Main-table motions give the same answer.** With the proper motions listed in DR4 in place of the own fits (42,969 stars, many double stars missing) the best dark mass is again 0 for all clusters, and 2 percent for the small half with a gain of only 1 over none.
- **Heavy clusters dominate** the result for the full sample.
- **Assumed:** random motions equal in all directions, no rotation, and black holes near the centre.

## What was known

Torniamenti et al. 2023 (arXiv:2303.10188) compared the Hyades with models and could not decide from velocities. The DR4 cluster paper (arXiv:2612.03738) maps velocity fields but does not look for black holes. With DR4, V. Mathur ([Zenodo 25104323](https://zenodo.org/records/25104323), also on Skydex, 11 December 2026) compared the Hyades with 98 simulated clusters: the data fit equally well with and without black holes, and two or more are mildly disfavoured. That was the first DR4 test for black holes in the Hyades, and it agrees with the result here. No earlier stack of many clusters was found. Zenodo and the public collection Skydex were searched again by object and by topic on 29 December 2026.

## Files

- `stars.csv.gz`, `clusters.csv`: all stars and clusters used. `R` is the distance from the centre in half-number radii; `v1` and `v2` are velocities along and across the cluster's motion in km/s.
- `stack.py`: model, fit, artificial clusters. `verify.py`: all numbers, then the test repeated with positions and proper motions downloaded from the DR4 main table.
