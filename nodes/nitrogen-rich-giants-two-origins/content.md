# Nitrogen-rich giants that are also rich in cerium were fed by a companion that died; the others may have escaped from globular clusters

Some giant stars in the field of the Milky Way have far too much nitrogen. Inside globular clusters such stars are common, so the field ones are used to count how many halo stars were born in clusters that no longer exist. But a companion that died can also leave nitrogen behind.

Star pairs can decide. Globular clusters have only 0.16 times the usual share of pairs with periods of 0.4 to 30 years ([node](../globular-clusters-lack-wide-binaries/content.md)). Stars that escaped from clusters must have few pairs. Stars fed by a companion must have many.

**Result: cerium separates two kinds.** Dying giants make cerium, clusters mostly do not. In a new sample, with the prediction written down before:
- **Rich in cerium: 18 pairs where 5.1 are expected** for normal giants, 3.5 times too many (95% range 2.1 to 5.6). A companion that died fed these stars. This is firm.
- **Normal cerium: 7 pairs where 12.3 are expected**, 0.57 of normal (0.23 to 1.17). The direction is as predicted, but normal giants would do this in 8% of cases. With the first sample it is 12 of 22.5, or 1%.

If the second group is a mix of normal stars and stars that escaped from clusters, **about 4.7% of the halo stars studied here were born in dense clusters** (95% range 1.0 to 7.3%). This is an inference, not a detection. Counting every such star as an escaped one would give 8.0%.

![Pairs found against pairs expected, and pair rate against cerium](figure1.png)

*Left: numbers are pairs found / pairs expected. Bars are 95% ranges. Right: bars are 68% ranges.*

## The prediction and the test

The split by cerium was found in a first sample of 181 nitrogen-rich giants, after nine abundances had been tried. So it needed a test with new stars.

SDSS data release 19 gave 230 more with a cerium measurement and Gaia DR4 epochs. Before their epochs were searched, the prediction was written down: many pairs above [Ce/Fe] = 0.3, and a share between the cluster rate and the normal rate below it.

| | **New sample (clean test)** | First sample (used to find the split) | Together | Chance if normal: new alone, together |
|---|---|---|---|---|
| Cerium above 0.3 | **18 of 5.1** (72 stars) | 12 of 3.7 (52) | 30 of 8.9 | below 0.01% |
| Cerium up to 0.3 | **7 of 12.3** (158) | 5 of 10.2 (129) | 12 of 22.5 | 8%, 1% |
| Same, halo orbits only | 3 of 6.7 (93) | 4 of 8.3 (87) | 7 of 15.0 | 10%, 2% |
| All together | 25 of 18.1 (230) | 17 of 14.7 (181) | 42 of 32.8 | |

"7 of 12.3" means 7 pairs found, 12.3 expected. The expected number comes from 3,460 giants with normal nitrogen from the same survey, matched in brightness, distance and iron, and searched with the same code. Artificial orbits measure how many pairs are missed.

**Taken together, nitrogen-rich stars look almost normal** (ratio 1.3, 0.9 to 1.7), because the two kinds partly cancel. This may be why a [velocity study](https://arxiv.org/abs/2608.03288) found the same share of close pairs in nitrogen-rich and normal giants and saw no sign of mass transfer.

## Could something else remove the pairs?

**Size: no.** A larger star cannot have a short orbit. But the stars with normal cerium are as large as their controls (median log g 1.69 against 1.67 in the new sample, 1.85 against 1.85 in the first). With controls matched in log g too, the ratio is 0.55 for both samples together.

**Our search code: no.** Gaia's own goodness of fit (`ruwe` above 1.25, or empty because DR4 solved the star as a pair) gives the same picture in the new sample: 16 where 5.2 are expected (rich in cerium) and 6 where 12.9 are expected (normal cerium). It uses the same epochs, so it checks the code, not the sky.

**Velocities: they neither confirm nor exclude it.** Two surveys saw the same stars several times. Their velocity scatter shows companions with periods of days to a few years. Giants in living clusters show whether a test can see a lack of pairs.

| Test | Giants in living clusters | Nitrogen-rich, normal cerium | Nitrogen-rich, rich in cerium |
|---|---|---|---|
| SDSS scatter above 1 km/s, log g above 1.3 | 23 of 93.5 (0.25) | **4 of 9.0** (0.44, 0.12 to 1.14) | 10 of 3.5 (2.9, 1.4 to 5.3) |
| Gaia `rv_renormalised_gof` above 2, M_G above -1.5 | 19 of 40.8 (0.47) | **17 of 13.1** (1.30, 0.75 to 2.07) | 4 of 4.6 (0.9, 0.2 to 2.2) |

- The SDSS test sees the lack of pairs that escaped stars should have. The Gaia test does not. Together they fit an escaped share of half as well as a share of zero (likelihood ratio 0.8).
- With higher limits (4 or 8) the Gaia test has no clear power: even giants in living clusters show no significant lack (0.61, 0.32 to 1.07, and 0.95, 0.46 to 1.75).
- The brightest giants (M_G below -2.2) must be left out: half of them vary in clusters and in the field alike, because they pulsate.
- Simulated companions: the Gaia test sees over 90% of those with periods up to 3 years and 62% at 3 to 8 years; the SDSS test sees 95% to 66% below 300 days and 43% up to 3 years.

## From pairs to the share of the halo (inferred)

1. If a share x of the nitrogen-rich stars with normal cerium escaped from clusters, their pair rate is 1 - 0.84 x of the normal one. On halo orbits x is 0.59 (68% range 0.35 to 0.78, 95% range 0.12 to 0.91).
2. Of 4,900 giants on halo orbits, 194 (4.0%) are nitrogen-rich with normal cerium.
3. In 23 living globular clusters, 49% of the giants are of this kind, on average.
4. So 0.59 x 4.0% / 49% = **4.7%** (68% range 2.9 to 6.2, 95% range 1.0 to 7.3) of these halo giants were born in clusters.

Earlier counts, without a test of the origin, gave [at least 13%](https://arxiv.org/abs/1605.05792), [11% as an upper limit](https://arxiv.org/abs/1904.02146), and [4.2% at 10 kpc from the Galactic centre](https://arxiv.org/abs/2008.01097).

## Limits

- **A temperature limit was added after the result.** The first version had none, and 82 of its 492 nitrogen-rich "giants" were hotter than 5,300 K (up to 7,800 K), against 15 of 3,464 controls. Nitrogen is measured from molecules that do not survive in such stars, and many of them are pulsating stars. The velocity test exposed them. Without the limit the new sample gave 8 of 16.0 and 20 of 8.4. With a limit of 5,000 K it gives 4 of 8.2 and 14 of 3.7.
- DR4's main table `gaia_source` gives no parallax for stars that it solved as accelerating, so a cut on parallax silently drops pairs. The new sample uses my own fits to the raw epochs and lost none. In the first sample 15 lost normal giants (14 pairs) were put back from `all_source_astrometry` with the same cuts; this raised its expected numbers by 8%. The two lost nitrogen-rich ones were already in the new sample.
- The velocity limits were fixed on cluster giants before the nitrogen-rich stars were read, except that higher Gaia limits had been looked at in a separate check. The temperature limit came after both.
- Step 3 assumes that lost stars had the same mix as the stars still in clusters. If clusters first lost many stars with normal nitrogen, the share of the halo is larger. This is the largest uncertainty, and it is not in the error.
- The numbers are small. With other limits the ratio for normal cerium is 0.42 (cerium up to 0.2), 0.62 (up to 0.4), 0.35 (nitrogen above 0.6) and 0.62 (iron below a tenth of the Sun's). These were tried after the result.
- The share of the halo was computed after the pair counts were known. Restricting it to halo orbits was not part of the prediction.
- Some mass transfer may leave no cerium. Such stars have pairs, so they make x smaller, not larger.
- The halo sample covers iron abundances from 1/60 to 1/5 of the Sun's and distances of 1 to 9 kpc. Halo orbit means a rotation speed below 100 km/s.
- Pairs are found by astrometry only. The companions of the cerium-rich stars are expected to be white dwarfs. That was tested only in the first sample (cluster node).

## What is new

A dead companion was [proposed in 2019](https://arxiv.org/abs/1902.10635) for one nitrogen-rich giant in a pair (2M12451043+1217401, period near 731 days). In SDSS DR19 its cerium is +0.46 and +0.61 in two spectra, above our split at 0.3, so it fits the first group; it is too far away for our sample. Others have [doubted](https://arxiv.org/abs/2603.02327) that all nitrogen-rich field stars come from clusters, from the ages of 13 stars. New here: orbits of 0.4 to 30 years, the many companions of the cerium-rich kind confirmed by a prediction, and a share of the halo that is corrected for false escapees. Zenodo and the public collection Skydex were searched again by object and by topic on 29 December 2026; I found nothing on pairs among nitrogen-rich giants. Barium-rich stars, a related group, were weighed with DR4 orbits by A. Badul ([Zenodo 25115951](https://zenodo.org/records/25115951), 12 December 2026) and on [Skydex](https://github.com/macrogrants/skydex/blob/main/findings/gaia-dr4-galah-dr4-barium-wd-orbits.md) (19 December 2026).

## Check it

`python verify.py --quick` recomputes every number from the tables. Without the option it also fetches the raw Gaia DR4 epochs of the 42 pairs and 150 other nitrogen-rich stars and searches them again (a few minutes). In the clean run it found all 42 pairs again, and 1 of the 150 others crossed the limit.

Files: `stars.csv.gz` (all 3,871 stars), `field_giants.csv.gz`, `cluster_giants.csv`, `cluster_velocities.csv.gz`, `lib/` (search code). Abundances: SDSS DR19, astra 0.6.0, ASPCAP. Epochs and velocity scatter: Gaia DR4.
