# Open clusters keep their star pairs, globular clusters lost them

Globular clusters have six times fewer star pairs with periods of 0.4 to 30 years than the field around them (node "Star pairs that nothing disturbs are missing from globular clusters too"). Is that true for all star clusters?

**Result: no. Open clusters keep their pairs, at every density, mass and age.** The companion rate in 528 open clusters and moving groups is 1.23 times that of matched field stars (95% interval 1.19 to 1.27). In 79 globular clusters it is 0.16 times the rate of halo stars (0.13 to 0.20).

**The density of today does not decide.** Between 3 and 60 solar masses per cubic parsec, open clusters have 1.21 (1.13 to 1.30) and globular clusters 0.36 (0.24 to 0.52).

**The mass does.** The rate falls between 130,000 and 280,000 solar masses at birth. One light globular cluster, M71, still has its pairs.

![Companion rate against density today and against estimated mass at birth](figure1.png)

## Measured

One code, one rule and one kind of artificial orbit were used on Gaia DR4 epochs of all stars brighter than G = 16. The rule was fixed in earlier work on globular clusters.

| | Stars | Pairs found | Pairs expected at the field rate | Rate relative to the field |
|---|---|---|---|---|
| Open clusters | 51,274 | 5,364 | from 100,932 field stars of the same region, distance and brightness (9,435 pairs) | **1.23 (1.19-1.27)** |
| M71, born with 170,000 solar masses | 230 | 10 | 12.6 | 0.8 (0.4-1.4) |
| Globulars born with 200,000 to 350,000 | 657 | 2 | 19.5 | 0.10 (0.02-0.32) |
| Globulars born with 350,000 to 1 million | 5,193 | 25 | 154 | 0.15 (0.10-0.22) |
| Globulars born with more than 1 million | 7,275 | 37 | 265 | 0.14 (0.10-0.19) |

**Open clusters are all alike.** The rate is 1.16 to 1.31 in every density bin from 0.06 to 30 solar masses per cubic parsec. Giants older than 1 billion years in rich clusters, the stars most like those in globular clusters, have 1.25 (1.05 to 1.47). Clusters above 10,000 solar masses have 1.21 (1.02 to 1.42).

**A prediction that was tested.** The mass limit was first seen in 51 globular clusters. M4 (too near) and very red stars had been left out of that sample. Before their counts were read, the prediction was written down: 0.13 of the field rate. M4 has 2 pairs among 627 giants where 46 are expected, a ratio of 0.04.
All left-out stars of clusters above 300,000 solar masses together have 10 pairs where 72 are expected (0.13).

**Which property separates the clusters best?** One step in one property was fitted to all clusters.

| Property | Step at | How much worse than birth mass (log likelihood) |
|---|---|---|
| Mass at birth | 280,000 solar masses | 0 |
| Mass today | 47,000 solar masses | 0.7 |
| Age | 12 billion years (globular or not) | 7 |
| Escape speed today | 8.4 km/s | 8 |
| Density today | 18 solar masses per cubic parsec | 21 |
| Relaxation time today | 2.3 billion years | 131 |

## Inferred

**Break-up in dense birth clusters gives about the right mass.** Stars that pass close by tear pairs apart. How often depends on how dense the cluster was when young. A relation from [Marks & Kroupa (2012)](https://arxiv.org/abs/1205.1508) gives the size at birth from the mass. Such a cluster then expands slowly.
Three-body simulations give the share of pairs that survives.

- The best fit needs birth clusters 1.2 to 1.6 times larger than that relation, which is about its stated uncertainty. A cluster of 300,000 solar masses was then born with half its mass inside 0.6 to 0.8 parsecs, at 140,000 to 340,000 stars per cubic parsec.
- The model loses almost no pairs below 10,000 solar masses, half of them near 150,000 and nearly all above 1 million. For M71 it predicts 0.55, for the clusters just above M71 about 0.35.
- About 8% of the stars must have escaped the dense phase. Otherwise the heaviest clusters would have no pairs at all.
- It is not a perfect fit. A plain step fits better (by 12 in log likelihood). The model also predicts that pairs above 4.5 years are 11 times rarer than in the field, while 5.5 (3.7 to 8.4) is measured.

**This changes the balance between two explanations.** Either globular cluster stars were born with few companions, or a dense early phase removed them. The second now explains, without a new ingredient, why the change comes near 200,000 solar masses. The first is not excluded.

**Second-generation stars explain only part of it.** Globular clusters contain stars born in a second, chemically different generation, which have the fewest pairs. M71 has the largest share of first-generation stars, 62%, among the well measured clusters ([Milone et al. 2017](https://arxiv.org/abs/1610.00451)).
But first-generation stars in the other clusters also have only a third of the field rate. With M71's mix this gives 3 pairs. It has 10 (chance 0.1%).

## Attempts to break it

- **Pairs pushed out of the member lists.** The orbit of a pair disturbs its measured motion. Members were selected in a wide window of 6 km/s; 98% of the artificial pairs that can be detected stay inside.
- **Field stars in the member lists.** Their share is measured in a ring around each cluster (17% on average) and corrected. With less than 5% contamination the rate is 1.25 (1.11 to 1.41).
- **Quality cuts.** Gaia DR4 has no RUWE value for stars that it solved as pairs, so a cut on it would remove them. No such cut was used. With one, the globular deficit hardly changes (5.6 to 6.1).
- **M71 as a polluted sample.** Its star counts fall by a factor of 300 per area from the centre to the edge, so field stars cannot supply 10 pairs.
- **Raw data again.** `verify.py` fetches the raw epochs of all 857 giants of M71 and M4 and finds the same 12 pairs and no other. Of 400 stars from the open cluster samples, 199 of 200 pairs return and none of 200 other stars turns into one. New artificial orbits are found as often as in the tables (41.0% against 41.5%).

## Limits

- **Mass and age are separated by M71 alone.** Without it, "young clusters keep pairs, old ones do not" fits as well. M71 was noticed after the fit. The chance that it follows the other globulars is 1 in 100,000, or about 1 in 1,000 after allowing for 79 clusters.
- Masses at birth are estimates: published models for globular clusters, and a standard formula for the mass loss of open clusters (Lamers et al. 2005). The mass today gives the same picture.
- The excess of 23% over the field should not be over-read. It is larger in the inner parts of clusters (1.32) than outside (1.10), as expected if heavy pairs sink inwards, and small mismatches of the field stars can add to it.
- The relation of Marks & Kroupa was itself derived in part from pairs in nearby young clusters. Those are other stars, but the idea is the same.

## What was known

[Photometric studies](https://arxiv.org/abs/2609.19847) found that open clusters all have a similar share of unresolved pairs. Much wider pairs, 300 to 3,000 times the Earth-Sun distance, [are rare in dense open clusters](https://arxiv.org/abs/2006.06679). The low rate in globular clusters is known from [velocities](https://arxiv.org/abs/1509.05014).
New here: orbits instead of colours, one method from the loosest groups to the densest globulars, and the mass at which pairs disappear. No earlier work with this comparison was found on arXiv or among the existing nodes (22 December 2026).

## Next test

Light and old globular clusters are the key: IC 1276 and NGC 6366 lie just above the limit and have 2 pairs where 11 are expected. Pal 1, E 3 and the richest old open clusters lie just below. Their fainter stars need Gaia DR5 or velocities. A second light globular with a normal rate would settle mass against age.

## Files

`open_stars.csv.gz` and `globular_stars.csv.gz` (every star searched), `open_clusters.csv`, `globular_clusters.csv`, `halo_field.csv`, `survival.csv` (three-body results), `neighbours.csv.gz`, `lib/` (code). `verify.py --quick` recomputes all numbers from the tables in a minute, `verify.py` also repeats the search on raw epochs.
