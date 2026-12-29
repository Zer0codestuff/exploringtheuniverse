# The star stream C-19 is warm along the line of sight (7.7 km/s) but calm across its path on the sky (1.6 km/s)

![Left: the tied speeds of the stars of C-19. Middle: the speeds change in order across the width of the stream. Right: its spread in two directions beside model streams](figure1.png)

## Result

C-19 is the most metal-poor star stream known. Its chemistry looks like a torn star cluster, but its stars move too differently for one: 7 to 11 km/s of spread along the line of sight, where a torn cluster should show 1 to 3. Published explanations are a small dwarf galaxy full of dark matter, dark clumps that shake the stream, a cluster that flew apart at birth, and double stars. All of them rest on one direction, the line of sight.

Gaia DR4 measures the other two directions. I used 47 members: 32 from DESI and 15 brighter ones from Yuan et al. (all ranges are 95 percent).

| Direction | Spread of the speeds |
|---|---|
| along the line of sight | **7.7 km/s** (5.7 to 10.4) |
| on the sky, across the stream | **1.6 km/s** (0.4 to 3.1) |
| on the sky, along the stream | 7.3 km/s (5.1 to 9.7), upper limit: a depth of 2 percent (400 pc) would also give it |

- **The stream is warm in two directions and calm in the third**, across its path on the sky. The calm direction is 20 degrees away from the normal of the orbital plane, and the line of sight is itself 20 degrees out of that plane. Along the normal the spread is 3.4 km/s (2.2 to 5.0). So the data do not say that the stream is calm out of the plane of its orbit.
- **The two warm directions are tied.** Stars that recede faster than the stream also move more slowly along it (correlation -0.6). I found this in the DESI stars after opening the data, then tested it with the same formula on the 15 other stars: shuffled stars do as well in 2.2 percent of the cases, for all 47 stars in none of 20,000.
- **Part of the spread is order, not heat.** The speeds change steadily across the width of the stream: per degree +3.6 ± 0.9 km/s along the line of sight and -3.6 ± 0.8 along the stream. See the next section.
- **Double stars alone do not explain it.** They cannot tie two directions. Among similar giants 18 ± 4 percent change their speed; with 20 percent of such stars, 6.8 km/s (4.7 to 9.6) remain along the line of sight.
- **A dwarf galaxy as parent does not fit my models.** Of 55 model streams from dwarf galaxies of 1 to 30 million suns, 41 get as warm as C-19 along the line of sight. All 41 are also warm across: 4.2 km/s or more.

## Order across the width

Stars at one edge of C-19 recede faster and move more slowly along the stream than stars at the other edge. Both lists show it with the same signs:

| Stars | line of sight, km/s per degree | along | as large by chance |
|---|---|---|---|
| 32 from DESI | +3.0 ± 0.9 | -3.5 ± 1.0 | 0.07 percent |
| 15 others | +6.5 ± 3.1 | -5.3 ± 1.9 | 2.7 percent |
| all 47 | +3.6 ± 0.9 | -3.6 ± 0.8 | none of 20,000 |

- **It was found after opening**, by an independent check of this work. About 15 shapes of the track were looked at in all (five shapes, three directions), so the chance is higher than the table says, but still far below 1 percent for all stars.
- **It makes a part of the warmth.** With the slope taken out, 5.6 km/s (3.5 to 7.9) remain along the line of sight, and 5.1 (3.2 to 7.5) if 20 percent of the stars are double. That removes a third to a half of the squared spread. Before the test I had asked for less than 5.4 km/s left (half of the squared spread) to call C-19 "not hot": close, but not met. In the DESI stars alone, with slope and double stars, a calm stream is allowed (below 3.9).
- **It weakens the tie.** Without the slope the correlation is -0.43 (0.2 percent by chance), and -0.32 in the 15 other stars (16 percent). So much of the tie is this same order.
- **Why it matters:** papers that turn 7 to 11 km/s into a mass of dark matter assume that the stars move at random. A sheared or folded stream breaks this assumption.

Which model streams do the same? I measured each of 209 like C-19: 47 stars at the same places along the stream, with the same errors, 40 times.

| Parent | samples as warm as C-19 | of these with such an ordered slope* |
|---|---|---|
| star cluster, no clumps | 8 percent | 1 percent |
| star cluster, 1 to 5 percent of the halo in dark clumps | 29 percent | **53 percent** |
| star cluster that flew apart at birth | 73 percent | 1 percent |
| dwarf galaxy, 1 to 30 million suns | 71 percent | 5 percent |
| stars inside a dark halo | 9 percent | 0 |

\* Same signs as in C-19, difference of the two slopes at least 4.5 times its error. C-19 has 5.8.

In these models the order is the mark of a stream that was pushed by lumps, not of a warm parent: 10 of 19 warm streams with clumps show it in at least half of their samples, and none of 41 from dwarf galaxies and none of 41 from birth expansion. This is a hint, not a detection of dark clumps. My models hold no dwarf galaxy in a halo with clumps, no Large Magellanic Cloud and no bar. Each of them could shear a stream as well.

## What this does not show

- **My first rule says "undecided".** Before opening I had chosen a third direction for the verdict: on the sky, at right angles to the mean observed motion, where an error in distance does nothing. It had to be below 3.9 km/s for "calm" and above 2.7 for "warm". C-19 has 3.3 (2.1 to 4.8). The direction across the stream was listed beforehand too, but it was not the one for the verdict.
- **It is not a general rule for streams.** I had expected that other warm streams are calm across as well. ATLAS and Aliqa Uma are not: in the direction without distance errors they have 3.5 (2.6 to 4.7) and 5.6 km/s (3.7 to 8.2). Of four cluster streams reported as warm, only the middle part of [GD-1](https://github.com/Zer0codestuff/exploringtheuniverse/tree/master/nodes/star-stream-gd1-calm-sideways) is calm by the rule.
- **It is not a detection of dark clumps.** Cluster streams shaken by clumps are the best of my models, but C-19 is unusual for them too: 1 percent of their samples look like it in all three numbers. Other lumps, such as gas clouds or satellite galaxies, push streams as well.

## Is it geometry?

Stars at one place on the sky can be at different phases of their swing towards and away from the Galaxy. Then the stream looks warm although no star was heated. This can be tested without a free number: the orbit says in which direction such stars must differ.

| Direction of the tie (0° = only line of sight, -90° = only along) | first half of the stream | second half |
|---|---|---|
| measured | **-32°** (-42 to -23) | **-52°** (-74 to -31) |
| same orbit, other phase of the swing | -31° (-19 to -52 for 10 percent in distance) | -79° (-78 to -87) |
| other energy of the orbit | +67° | +47° |

- **A spread of energy alone is excluded:** it gives the wrong sign in both halves.
- **A spread of phase fits the first half exactly and misses the second** by 5 degrees beyond the 95 percent range. I had asked for both halves. So geometry is part of the answer, not shown to be all of it.
- **The slope across the width is a second sign of geometry.** An orbit turned a little inside its plane moves to one side on the sky, gets faster along the line of sight and slower along the stream, with the signs seen in C-19. The sizes do not fit: the simple picture gives 6 to 28 km/s per degree.
- **Two wraps of the stream on top of each other** are not shown: two narrow tracks fit better than one broad one, but 5 percent of broad artificial streams give the same gain. A more curved track does not remove the tie.

## The published explanations

I counted model streams on the orbit of C-19 in two ways. *Generous*: the true spreads of the model lie inside the 95 percent limits of C-19 (at least 5.7 km/s along the line of sight, at most 3.1 across, a tie of -0.5 or stronger). *Fair*: the model is measured like the data, 40 samples of 47 stars each, and must look like C-19 itself (at least 6.4, at most 1.8, tied).

| Parent | Model streams | generous: warm enough | generous: also calm across and tied | fair: samples that look like C-19 |
|---|---|---|---|---|
| star cluster, no clumps | 36 | 2 | 0 | 0 of 1,440 |
| star cluster, 1 to 5 percent of the halo in dark clumps | 54 | 17 | **7** | **1.2 percent** of 2,160 |
| star cluster that flew apart at birth | 52 | 42 | 0, one misses by 0.06 km/s | 1 of 2,080 |
| dwarf galaxy, 1 to 30 million suns | 55 | 41 | 0 | **0 of 2,200** |
| stars inside a dark halo | 12 | 1 | 0 | 0 of 480 |

- **Dwarf galaxy or dark halo** ([Errani et al. 2022](https://arxiv.org/abs/2203.02513)): their model matches the width and the spread along the line of sight. In my copy of it (stars of about 100 pc and 7 km/s in a halo of 20 km/s, torn apart within 2.7 billion years) 11 of 12 streams stay too cool, the warm one has 6.2 km/s across, and the tie is mostly weak. Disfavoured, but this is my copy, not their simulation.
- **Dark clumps** ([Carlberg et al. 2025](https://arxiv.org/abs/2410.22966)): fits in a few runs. Their paper says that the stars keep nearly the same closest point to the Galaxy but reach different distances, which is an ordered change too.
- **Gas expulsion** ([2605.05622](https://arxiv.org/abs/2605.05622)): a young cluster loses its gas and flies apart. In my simple version (all stars leave at once, 12 billion years ago, with 2 to 8 km/s) the tie appears in 32 of 52 streams, more often than for any other parent (half of the cluster streams, 15 percent of the dwarf galaxies). But most of these streams are too warm across (8.5 km/s in the middle of the warm ones) and too wide. One run comes close to C-19 in everything: 8.6 along the line of sight, 3.2 across, 1 degree wide.
- **Double stars** ([Yuan et al. 2025](https://arxiv.org/abs/2502.09710) call their share unknown): there are some. One member changed by 12.3 ± 1.2 km/s between two DESI exposures. They widen the spread a little and do not make it.

A direct comparison of the 47 stars with each model stream does not separate clumps from birth expansion or from a very old cluster: the best single streams of these kinds differ too much from run to run.

## How it was measured

- **Stars:** the members with DESI speeds published by [Mohammed et al. (2026)](https://arxiv.org/abs/2603.11171) with a probability above 50 percent (32 with good DR4 data), and 15 more from the list of Yuan et al. with a speed error below 3 km/s. The rule for the second list was written before its DR4 motions were opened. Alone, the first list gives 0.8 km/s across (below 2.9), the second 1.3 (below 3.5).
- **Errors:** 3,603 quasars in the same field do not move. Their scatter shows that the listed DR4 errors must be multiplied by 1.06 to 1.08.
- **Model:** a core, a wider wing and field stars, with a curved track in each direction.
- **Controls:** the same code finds two known warm objects warm: the Jhelum stream 9.6 km/s (7.8 to 12.0) and the body of the Sagittarius dwarf galaxy 18.6 (17.1 to 20.3), both without distance errors.
- **Could the selection hide a warm stream?** For the DESI list no: artificial streams with 4 and 8 km/s across come out with 3.8 and 7.6. For the second list 8 km/s comes out as 7.8, and as 6.0 in the worst case for the stars found by a stream finder.

## What could be wrong

- **Small numbers.** The calm direction rests on 47 stars, most with errors of 3 to 6 km/s, and mainly on about ten bright ones with errors of 1 to 2 km/s. Without these ten the spread across is 2.4 km/s (0.2 to 4.5). Without the one or two farthest of the 15 other stars, their tie comes by chance in 6 and 10 percent of the cases.
- **The models are simple:** one mean orbit, one shape of the Galaxy, no Large Magellanic Cloud, no bar, no growing Galaxy, 7 to 12 runs per kind. The kinds with 11 or 12 billion years, the dark halo and the birth expansion were added after opening. For the expansion I added more runs at 2 to 4 km/s because the first ones came close.
- **The width is only partly explained.** C-19 is about 0.6 degrees wide in the bright stars and wider in DESI; most of my clump streams have 0.3 to 0.6.
- **Speeds from different telescopes.** [Venn et al. (2026)](https://arxiv.org/abs/2611.35356) find that some speeds in the second list are off by 2 to 6 km/s. With 2 km/s more error for all of them, the line of sight has 7.4 (4.7 to 10.3) and across stays below 2.9.
- **The controls were not perfect.** A third one, the Indus stream, needed three openings, because my model of the field stars had a hole and then lacked the wing. Its value is higher than any model allows, so I do not use it. The model was then fixed for all other streams. Sagittarius came out 0.6 km/s above the range I had set, because it is so wide on the sky that its mean motion looks different from place to place.
- **Steps not repeated by `verify.py`:** the simulation of the model streams (their stars are in `model_stars.parquet`), the leave-out tests of the 15 stars, the test for two wraps, the selection test of the DESI list, and the ten variants of the fit (across 0.6 to 1.4 km/s for the DESI stars).

## Earlier work

I found no measurement of the spread of C-19 on the sky, also not on Zenodo or Skydex (29 December 2026). Mohammed et al. write that the DR3 motions are too uncertain and fixed it to 8 km/s. A search of arXiv, the web and the Flywheel nodes on 24 December 2026 found no DR4 paper on it; the DR4 stream paper [2612.11672](https://arxiv.org/abs/2612.11672) detects C-19 but its passages on it give no spread of speeds.

## What would settle it

The published simulations of all these explanations, measured in the same three directions. And sharp speeds for the faint DESI members: with 100 stars, the slope across the width and the tie in the second half would show how much of the warmth is order. Published models should be asked for this slope: it needs no better data than exist now.

## Files

`verify.py` downloads the member lists, the DR4 columns, the S5 stars and two DESI DR1 files and repeats steps 1 to 9 (10 to 30 minutes, 8.5 GB streamed from DESI). `c19.py` holds the stream model and the orbit, `bulk.py` reads the Gaia files, `model_streams.csv` lists the 209 model streams, `model_stars.parquet` holds up to 400 stars of each.
