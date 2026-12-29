# At most one part in 1,700 of the dark matter can be black holes of a billion suns

Nobody knows what dark matter is. One old idea is that some of it is hidden in black holes, perhaps very heavy ones that formed before the first galaxies. If black holes of a billion suns were common, some would lie by chance between us and a distant quasar. The hole would bend the light, and we would see the quasar twice, two points about a tenth of an arcsecond apart.

Gaia's raw images, first released in December 2026, can split such pairs. We looked at 174,679 quasars with known distances and at about 305,000 more chosen by colour. **If 1% of the dark matter were in objects of 1.3 billion suns, we should have found about 340 pairs. We found 9 that could be such lenses.**

![Limits and expected pairs](figure1.png)

*Left: the largest share of the dark matter that objects of one mass can make up (95% confidence). Everything in the blue area is excluded by this work. Grey: earlier searches for double images. Dotted: a limit from the undisturbed stars in the Milky Way's disc, which counts only objects in our own halo. Right: the pairs expected and the nine seen.*

## Result

| Mass of each object (suns) | Largest share of the dark matter, 95% |
|---|---|
| 100 million | 1.1% |
| 450 million | 0.11% |
| **1.3 billion** | **0.059%** |
| 4.2 billion | 0.10% |
| 10 billion | 0.33% |
| 56 billion | 8.5% |

At the best mass the density of such objects is below 20 million suns per cubic megaparsec.

**All nine pairs are counted as if they were black holes in front of a quasar**, although they need not be. One, J1528+3637, has a visible galaxy as its lens; others are probably two quasars, or lenses made by galaxies. We subtract nothing, so the limit is on the safe side.

A stricter version is possible for naked black holes. They have no stars around them, so the brightness ratio of the two images must stay constant. Four of the nine fail (three vary, one has a galaxy). With five left the limit is 0.039%.

## How it works

1. **The number of lenses needs no model of galaxies.** For point masses it depends only on the total mass in them, on the distances of the quasars and on the cosmology. If all dark matter were in such objects, 17% of all quasars at z = 2 would lie within the Einstein radius of one of them.
2. **The mass sets the separation.** A billion suns gives about 0.1 arcsec, just where Gaia works. We use pairs of 60 to 200 milliarcseconds whose fainter point holds more than 20% of the light.
3. **What we miss was measured.** We put 1,460 artificial pairs into the raw images of 212 ordinary quasars and ran the same search. Inside the window 78% are found.
4. **Which pairs count.** Fifteen pairs pass the rules. Six are dropped because one or both points move across the sky as stars do: four contain a star of our own galaxy, two a star of the Large Magellanic Cloud. The two in front of the Large Magellanic Cloud move only 9 to 11 times their formal error, but just 184 of the 174,679 quasars lie behind that cloud, while its stars are dense there: two real pairs in that place are practically excluded. If they are counted all the same, the limit is 0.069%. `pairs.csv` gives the reason for each.

## What is new

| Earlier limit | Mass (suns) | Share of the dark matter |
|---|---|---|
| [543 radio sources, 2022](https://arxiv.org/abs/2106.11705) | 1 to 100 million | 1.5% |
| [300 radio sources, 2001](https://arxiv.org/abs/astro-ph/0101328) (value from the [2021 review](https://arxiv.org/abs/2002.12778)) | 0.1 to 100 million | 6%, weaker above |
| [13,828 radio sources](https://arxiv.org/abs/2107.06896), limit in the [2022 paper](https://arxiv.org/abs/2106.11705) | 1 million to 1 billion | 0.06% if the last open one of 40 candidates is not a lens, about 0.1% if it is |
| [774 gamma-ray bursts, 2001](https://arxiv.org/abs/astro-ph/0101488) | 0.1 million to 1 billion | about 40% |
| [1,207 bright quasars, 1996](https://www.stsci.edu/stsci/meetings/shst2/claeskensj.html) | 10 billion to 1,000 billion | 4% (at 99.7%) |
| [1,665 radio sources, 2001](https://arxiv.org/abs/astro-ph/0011569) | 3 to 80 billion | about 40% |

- We know of no stronger limit from double images between about 1 and 40 billion suns. **Below that the radio search with 13,828 sources is as strong or stronger:** follow-up has ruled out [31](https://arxiv.org/abs/2409.15229) of its 40 candidates and then [8 more](https://arxiv.org/abs/2611.07029); only J0923-3435 is open. A [projection for 5,000 radio sources](https://arxiv.org/abs/2609.20329) reaches 0.12% if none of them is a lens.
- **Other arguments are of similar strength.** Heavy objects in the Milky Way's halo would stir its disc and sink to its centre. The [2021 review](https://arxiv.org/abs/2002.12778) gives 0.1% at 3 billion suns from the disc and similar numbers from other galaxies, 3% from the survival of star clusters, and 10 to 50% from wide double stars (up to 100 million suns). Those limits depend on the history of galaxies. Ours is independent of that and also holds for objects between the galaxies. Above 10 billion suns a [2026 study of the clustering of matter](https://arxiv.org/abs/2611.07574) is stronger.
- Black holes in the centres of galaxies are far below this limit and are not affected.
- **Public work outside journals:** on 29 December 2026 we searched Skydex, Zenodo and public GitHub code by topic and by the names and positions of the pairs. We found no other limit from close pairs of quasars in Gaia's raw images, and no earlier report of the nine pairs there.

## Limits of this work

- **The number of pairs was known before this test was planned.** The window, the counting rule and the size of the errors were written down before the limit was calculated. Two changes came later and are kept because they weaken the limit or barely change it: a ninth pair was added when a test showed that our rule for motion was too strict (23 of 216 artificial pairs at rest broke it), and the efficiency was lowered for pairs above 150 milliarcseconds, which Gaia may list as two sources.
- **Magnification.** A lens makes a quasar brighter and lifts faint ones into the sample. We include this with standard counts of quasars. Without it the best limit is 0.14%. Our counts are on the safe side: the steeper [published counts of fainter quasars](https://arxiv.org/abs/1509.05607) would give 0.035%.
- **The quasars chosen by colour are less certain.** Their number comes from one random slice of the catalogue, and the chance that a real pair passes its cuts on table entry, motion and colour (5 of 8 known ones, `data/known_pairs.csv`) has a large error, which is included. With the 174,679 quasars with spectra alone, which have no such cuts, the best limit is 0.072%.
- The expected number carries a further error of 30%, included in all limits.
- **One mass at a time.** For a mixture of masses the limit has to be averaged over the curve. The objects must be smaller than about 1,000 light years, otherwise they do not make two images.

## Data

Gaia DR4 (raw epoch images, all-source astrometry) and the Milliquas catalogue of quasars. `verify.py` repeats the fits of the nine pairs from Gaia's images, puts new artificial pairs into four quasars, checks 200 random quasars against the archive and recomputes the limits. The images of the other flagged objects and all 1,460 artificial pairs are given as tables and are not fitted again.
