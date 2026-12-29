# Runaway stars do not show black holes in the globular clusters M2 and M15: chance gives the same matches

![Distances of the M2 stars, fake clusters, and chance matches for M15](figure1.png)

## Result

Black holes of a hundred to a hundred thousand suns are the missing link between dead stars and the giants in galaxy centres. Globular clusters are the favourite place to look. If a tight pair of stars passes such a black hole, one star can be thrown out at hundreds of km/s. Two papers present such stars:

- **M15:** [Huang et al. (2025)](https://arxiv.org/abs/2406.00923) trace the star J0731+3717 back to the cluster, 21 million years ago, at 548 km/s. They give a chance of 6 in 100 million for a coincidence.
- **M2:** [Zhang et al. (2026)](https://doi.org/10.3847/2041-8213/ae99c8) present three candidates (A, B and 2P) at 430 to 820 km/s, call them candidates, and write that better Gaia data must decide.

Gaia DR4 and a fair count of coincidences take away both arguments:

- **M2, star 2P is not at the right distance.** It is 7.4 kpc away. To come from M2 it would have to be at 11.5 kpc (4.5 sigma). It passes the cluster by more than 1 kpc.
- **M2, star A** is 2.6 sigma from the needed distance. **Star B** fits.
- **But fitting means little: 66 stars in the same field "come from M2" by the same test.** Around 56 fake clusters, placed 2 to 5 degrees away with the distance and motion of M2, the test finds 68 on average (scatter 16). Another 54 stars will reach M2 only in the future, so M2 cannot have thrown them out. There are 3 stars as good as star B; fake clusters have 3.1 on average. The paper also asked for the metallicity of M2. The colour of the giants tests nearly the same: 38 of the 66 lie on the giant branch of M2, against 31 on average (scatter 10) for the fake clusters.
- **M15: the search finds about one star by chance.** The paper compared 943 fast stars with 145 clusters and kept stars that pass inside a cluster's tidal radius and have its metallicity. With real DR4 stars and displaced clusters, 943 stars give 5 to 11 chance passages, **0.8 to 1.6 of them with the right metallicity. The paper found one.**

## Why the published chance was so small

The 6 in 100 million is the chance that *one given star* meets *M15* and also looks like an M15 star. But the search tried 943 stars and all clusters, and M15 was picked because it matched. The question must be: how often does such a search find any star for any cluster? The answer is: in 54 to 80 percent of all tries (16 percent in the extreme case below).

The number depends on the stars in the sample, whose list is not public. Nearby stars give 0.8, farther ones 1.4. Only if all 943 stars were as poor in metals as M15 would it drop to 0.2.

The paper also compares the alpha elements and the place in the colour-magnitude diagram. These are not part of the count here. Nearly all halo stars this poor in metals are old and rich in alpha elements, so they should lower the number only a little, but this was not measured.

## What it means

- The claimed ejections are **no evidence for black holes** in M2 or M15.
- They are not disproved either. With DR4 motions J0731+3717 still passes M15 within its errors, and 57 percent of the error draws lie inside the tidal radius. It may be a former member. The match just does not show it.
- M2 and M15 may still hold such black holes. This test does not limit their mass.
- Up to 26 of the 66 stars in the M2 field could be real escapees (95 percent limit).

A second argument against star B: M2 has only about 50 giants as bright as it. If one of them left 2.6 million years ago, even the lowest rate that allows this (95 percent) removes 3.5 percent of them every 100 million years. If all stars left at that rate, M2 would have lost 99 percent of them since its birth 12 billion years ago. This assumes a steady rate that is the same for all kinds of stars.

## How it was measured

- **Data:** the full DR4 velocity catalogue (84 million stars), corrected with Gaia's own parallax bias column. With it, 105 members of M2 have a mean parallax of 0.086 mas, just as its distance of 11.69 kpc needs.
- **M2 test:** as in the paper: stars within 6 degrees, more than 50 km/s from the cluster in velocity, path within the tidal radius on the sky in the last 10 million years. Then a distance within 3 sigma of the parallax must bring the star inside the tidal radius in space.
- **M15 test:** 1,250 stars faster than 400 km/s within 5 kpc, orbits followed back for 250 million years, metallicities from DR4, a match means within 0.2 dex. The clusters were turned by 4 to 28 degrees around the Galaxy, in 28 sets, half of them mirrored through the disc. This keeps the crowding of orbits and destroys every true origin.
- **Controls:** the published numbers of J0731+3717 give 57 pc, 21 million years and 548 km/s, as in the paper. Artificial stars thrown out of M2 less than 3 million years ago are found in 66 to 83 percent of cases.

## What could be wrong

- **The M15 paper used other surveys.** Its list of stars is not public, so mine may lie at other distances. The range 0.8 to 1.6 covers distance and two Galaxy models. I used 165 clusters, the paper 145. The extreme case is given above.
- **A trap in DR4:** of 65,894 stars that look faster than 400 km/s, nearly all have false velocities at the faint limit. Only velocity errors below 3 km/s were used; of those stars 3 percent move like normal disc stars.
- **Changes after the first look:** the rules were fixed before the DR4 values were opened. After that I added the parallax bias column (star 2P went from 3.2 to 4.5 sigma, star A from 2.8 to 2.6), the fake clusters for M2, and a smoother metallicity match for M15 (from 1.1 to 1.3).
- **The M2 error factor:** real scatter of M2 giants is 1.2 times the catalogue errors. This is included.

## Earlier work

I found no DR4 work that tests either claim (arXiv, web and Flywheel, 23 December 2026; Zenodo and Skydex, 29 December 2026). Another search, of APOGEE and GALAH stars with DR4 motions, also reports no star thrown out of a globular cluster ([Skydex, 15 December 2026](https://github.com/macrogrants/skydex/blob/main/findings/gaia-dr4-apogee-nsc-and-cluster-ejecta.md)). A search of bright stars (G < 15.5) with DR4 (Flywheel node db0911f1) found no new escapee from any cluster and took J0731+3717 as a known case. Without a black hole, about 28 ejected stars are expected in the whole DR4 velocity catalogue ([Evans et al. 2025](https://arxiv.org/abs/2506.14273)).

## What would settle it

A single star could, if it were shown to pass within 10 pc of the centre, which chance does in about 1 of 140 such searches. For J0731+3717 that needs its distance to 0.08 percent and its velocity to 0.5 km/s. Today both are more than ten times worse. A real source would show as an excess: many more stars leading back to the cluster than to the fake ones around it.

## Files

`verify.py` downloads the DR4 tables again and repeats every step (about 8 GB, 10 to 20 minutes). `orbits.py` holds the orbits and both searches, `clusters.csv` the cluster data ([Baumgardt and Vasiliev](https://people.smp.uq.edu.au/HolgerBaumgardt/globular/), metallicities from [Harris 2010](https://physics.mcmaster.ca/~harris/mwgc.dat)), `m2_fake_clusters.csv` and `chance_rate.csv` the counts.
