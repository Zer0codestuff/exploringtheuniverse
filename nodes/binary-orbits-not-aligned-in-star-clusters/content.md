# Binary star orbits inside star clusters are not aligned

![Pairs of orbits in real and fake clusters, cluster by cluster, and Gaia against ground-based orbits](figure1.png)

## Result

A star cluster is born from one cloud of gas, and the cloud turns. Do its stars remember this? If they do, the axes of the stars and of their binary orbits should point the same way.

Some studies say yes:

- [Corsaro et al. (2017)](https://arxiv.org/abs/1703.05588) measured the spin axes of 48 giants in the old clusters NGC 6791 and NGC 6819. About 70 percent of the stars in each cluster share an axis.
- [Klagyivik et al. (2013)](https://arxiv.org/abs/1306.5908) found signs that the binary orbits in the young cluster NGC 2264 are seen nearly edge-on.
- [Rey-Raposo & Read (2018)](https://arxiv.org/abs/1808.02830) simulated two star-forming clouds. In both, the stars were strongly aligned.

Others found spins that fit random directions, for example [Healy et al. (2023)](https://arxiv.org/abs/2301.10249) for 15 clusters.

Gaia DR4 gives the full orientation of millions of binary orbits. I compared all pairs of orbits that belong to the same cluster: 11,389 orbits, 46,849 pairs, 2,074 clusters with at least one pair.

**The orbits point in random directions.** On a scale where 0 is random and 3 is perfect agreement, the mean pair has -0.001. Fake clusters made of field stars scatter by 0.008 around zero.

| Question | Answer |
|---|---|
| Common axis for the same share of orbits in every cluster | 8 percent or more excluded (99 percent of trials); 15 percent would have been a certain discovery |
| Share of clusters in which 70 percent of the orbits share an axis | at most about 3 percent (95 percent confidence) |
| Rich clusters (10 orbits or more) that exclude 70 percent one by one | 143 of 198; still 70 after the correction below |
| Same sense of rotation on the sky | nothing found (chance 10 percent) |
| Strongest single cluster | NGC 752, as expected by chance (72 percent) |

The 70 percent is corrected for wrong members and wrong orbits: 70 percent of the true orbits would look like 52 percent in this sample. The rows on the share of clusters and "still 70" use the 52 percent. The first row is for measured orbits; for true orbits it becomes about 11 percent.

## The two clusters of the claim

- **NGC 6819:** Corsaro et al. see the cluster nearly pole-on, with spin axes about 20 degrees from the line of sight. Gaia has 10 good orbits there. **None is within 40 degrees of the line of sight** (they lie at 44 to 89 degrees). If 70 percent of the orbits followed the claimed axis, this would happen in about 0.3 percent of cases. The estimate includes that Gaia finds fewer pole-on orbits than edge-on ones. I made this check after I had seen the main result.
- **NGC 6791:** only 3 good orbits. No statement is possible. The same is true for NGC 2264.

## What this does and does not say

**An orbit is not a spin.** The claim of Corsaro et al. is about the rotation of single giants. This test is about the planes of binary orbits with periods from months to six years. A random result for orbits does not disprove aligned spins, and an aligned spin does not need an aligned orbit.

But the usual explanation, a turning cloud that hands its rotation down to its stars, should act on both. An orbit of this size mostly keeps its plane in an open cluster: my estimate for a passage of another star within 10 Earth-Sun distances is once in about 4 billion years, even in a dense core (100 stars per cubic parsec). So if clouds align spins, they do it in a way that leaves no trace in the orbits, or they do it in very few clusters.

## How the test works

1. **Orbits.** All DR4 orbits with inclination and node, both known to better than 20 degrees. The members come from [Hunt & Reffert (2024)](https://doi.org/10.1051/0004-6361/202348662), probability above 50 percent.
2. **Three numbers per orbit** that do not depend on which end of the axis points to us (Gaia alone often cannot tell). A fourth number gives the sense of rotation.
3. **Gaia has favourite directions.** Its scanning pattern and its weakness for pole-on orbits make neighbours on the sky look alike. So every orbit is compared with 60 field orbits in the same area, with similar brightness, period and strength.
4. **Fake clusters.** Every member is replaced by one of its field orbits, thousands of times. This gives the level of chance.
5. **Made-up alignment.** I turned a share of the orbits towards a common axis, using real field orbits, and measured what the test finds.

The rules and limits were written down before any orbit of a member was looked at.

## Checks

- **Gaia measures the true orientation.** For 257 binaries with an orbit from the ground ([ORB6](https://www.astro.gsu.edu/wds/orb6.html)) and the same period, the best ground orbits agree at 0.96 (1 is perfect, 0 is random), all of them at 0.75.
- **Fine structure of the scanning pattern.** Clusters moved by 3 to 8 degrees, with field stars in the same tight arrangement, give zero too.
- **Splits** by period, brightness, distance, age and side of the sky: nothing beyond 3 sigma in 26 values.
- **Only the best orbits** (both errors below 5 degrees): zero as well.

## My own errors on the way

- **A false discovery.** The first version showed alignment at 3 to 4 sigma. The reason: 94,320 stars have two rows in the DR4 orbit table, the main solution and an `OrbitalAlternative` with the same period. These stars formed perfectly aligned pairs with themselves. **Anyone who uses the DR4 orbit table should keep one row per star.**
- **An incomplete table.** The exploration ran on three quarters of the sky, because the download was not finished. The numbers here are for all of it. The answer did not change.
- **An unfair cut.** Taking only members with small errors, but all field stars, gave 12 sigma, because the error depends on the inclination. With the same cut on both, the signal is gone.

## Limits

- Periods of 0.3 to 6 years (9 of 10 orbits). Very close and very wide pairs are not tested.
- The members are on average a little more edge-on than field stars (5 sigma, but only 0.05 of the natural spread). All clusters share this, so it cannot be a real axis. It is a side effect of how members were selected.
- The orientation around the line of sight is ambiguous for most orbits. The test uses only what is certain.
- I found no earlier test of this kind. Zenodo and the public collection Skydex were searched again by object and by topic on 29 December 2026. [A DR4 study of wide pairs of binaries](https://arxiv.org/abs/2612.21015) also finds no common sense of rotation, for 632 pairs of neighbours, not for clusters.

## Reproduce

`verify.py` downloads the orbits, magnitudes, members and ground-based orbits from the public archives and derives every number again (about 30 minutes, 3 GB of memory).
