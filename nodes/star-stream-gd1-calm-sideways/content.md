# The star stream GD-1 is calm at right angles to its path, and its speeds along the line of sight do not tell cold from warm dark matter

![Spread of star speeds along and across GD-1, and the speeds of the published members](figure1.png)

## Result

GD-1 is a thin ribbon of stars, the remains of a torn star cluster. If the dark matter around the Milky Way comes in clumps, they should shake such a stream and make its stars move in slightly different directions. Two recent papers read the speeds along the line of sight in this way:

- [Nibauer et al. (2026)](https://arxiv.org/abs/2510.02247) find a spread of 1.7, 4.8 and 3.7 km/s in three parts of the stream. The middle part is too warm for an undisturbed stream, which they explain with dark clumps.
- [Carlberg et al. (2026)](https://arxiv.org/abs/2606.15863) find a wide group of speeds of 7.7 ± 0.9 km/s. Their simulated streams give 7.1 ± 2.2 km/s with cold dark matter and 3.3 ± 1.0 km/s with warm dark matter, which has fewer small clumps. They conclude that cold dark matter fits best on average, with considerable scatter.

Gaia DR4 measures another direction well enough for the first time: across the stream, on the sky, at right angles to its path.

- **Across its path the thin stream is calm: 0.87 km/s, below 1.21 (95 percent).** Models without any clumps give 0.4 to 0.5 for a whole stream.
- **The middle part, published as the warmest, is calm too: below 0.84 km/s in the main fit, below 2.1 in the simplest and most cautious one.** With a plain spread like that of Nibauer et al., its 54 stars near the ridge have 1.3 km/s across and 4.3 along the line of sight.
- **The direction along the stream says little.** There the thin part shows 2.7 km/s (2.3 to 3.2). But a star that is 1 percent farther away than assumed seems to move 4.7 km/s differently along the stream, and only 1.1 across. A depth of about 45 pc explains the whole value, and the stream is 32 pc wide on the sky. So this is an upper limit, not a measured warmth.
- **Most of the warmth along the line of sight is not motion of the stream.** The same stars show 2.7 km/s with the listed errors. The errors listed for these DESI speeds leave out a known extra error. With that error, and with 6 percent of double stars or bad spectra, as found in similar stars, 1.2 km/s remains (0.3 to 1.9). That agrees with the direction across.
- **The number 7.7 km/s cannot tell cold from warm dark matter.** An artificial stream as calm as DR4 shows, with real errors, double stars and a few field stars, gives the same picture as the real data. So does an artificial stream with no wide group at all.

## What this does not show

- **It does not rule out dark clumps.** In my models with 5 percent of the halo in clumps, 37 percent of the surviving streams are still as calm across as GD-1. Half of the streams are torn apart at that share, and all of them at 10 percent.
- **One of my own tests failed.** I had fixed in advance: if fewer than 5 percent of the model parts look like the middle third (warm along the line of sight, calm across), clumps do not explain it. The result is 0, 0 and 3 percent for clump shares of 0, 1 and 3 percent, but **7 percent at the highest share of 5 percent**. So clumps are an unlikely cause of the middle part, not an excluded one.
- **The middle part stays warm along the line of sight:** 3.1 km/s (1.7 to 4.4), even with the extra error and double stars. I cannot say why.
- **It does not show that dark matter is warm.** If the wide group holds 37 percent of the stars, as in the published fit, the speeds favour the bare value 3.3 over 7.1 km/s. But the simulated streams differ from each other by 1.0 and 2.2 km/s. With this scatter the factor is only 4 to 10, and an independent check with another star list gave 1 to 5. The paper also does not give the size of the wide group in its *simulated* streams. If that size is left free, neither value is preferred.

## Why the line of sight looks warm

1. **A missing error.** The [DESI DR1 star catalogue](https://arxiv.org/abs/2505.14787) says that its listed speed errors leave out an extra error of 1.0 to 2.0 km/s, and that users should add it. The published GD-1 table holds the raw errors: 249 of the stars are also in DR1 with practically the same values, and the smallest is 0.46 km/s. I measured the extra error on stars like those of GD-1 that DESI observed in two programmes (4,500 to 23,700 stars per pair of programmes): **1.4 to 2.5 km/s**.
2. **Double stars and bad spectra.** The same repeats show an extra scatter of about 12 km/s in 4 to 6 percent of the stars.
3. **Field stars.** About 4 percent of the published members are probably unrelated stars. This share comes from places and motions, not from the speeds.

| Extra error, share of double stars or bad spectra | Thin stream along the line of sight (95 percent) |
|---|---|
| none, none (as published) | 2.7 km/s (2.2 to 3.2) |
| 1.36 km/s, none | 2.3 (1.7 to 3.0) |
| 1.0 km/s, 6 percent | 1.6 (1.1 to 2.2) |
| 1.36 km/s, 6 percent | 1.2 (0.3 to 1.9) |
| 1.65 km/s, 6 percent | 0.2 (0.0 to 1.2) |

The spread across stays between 0.85 and 0.88 km/s in all of these fits.

The 7.7 km/s of the second paper comes from two bell curves fitted to the speeds alone. With my closest copy of their selection (394 stars, theirs has 370) the wide curve has 11.7 km/s. It drops to 6.6 when 16 stars with low membership are left out, and to 5.2 with a stricter limit. The membership itself was computed with the speeds. A few outliers decide the number.

## How it was measured

- **Stars:** 679 members with DESI speeds, published by [Jarvis et al. (2026)](https://arxiv.org/abs/2604.20958). 497 remain between -60 and 0 degrees with good DR4 data and errors below 5 km/s across. I did not use the motion across to select them, nor the published membership.
- **Could the published selection have cut a warm stream?** No. The table keeps every star whose DR3 motion lies within 2 mas/yr of the track, which is 75 km/s at this distance. Artificial streams with 3 and 5 km/s across, sent through this cut with real errors, lose no star and come out with 3.0 and 5.0 km/s. Splitting off a wide part does not make the stream calm either: one bell curve plus field stars, for all stars within 0.3 degrees of the ridge, gives 1.4 km/s (below 1.7).
- **Error scale:** fixed before the motions were opened. Quasars in the same field do not move, so their scatter shows the true error: 1.09 times the listed one across the stream.
- **Model:** a thin part, a wide part and field stars, fitted together in place, speed and both motions, each with its own spread.
- **Controls:** the DR3 motions through the same code return the published values. Seven real star clusters come out within 0.7 km/s of their known values, except one (NGC 7492: 2.4 instead of 1.2, so too warm, not too calm). Artificial streams come out right to about 0.4 km/s.
- **Dark clumps:** 301 own model streams (207 stay whole enough to be measured), 5 billion years old, from two cluster masses, with 0 to 10 percent of the halo mass in clumps of 3 to 300 million suns. All went through the same fit as the data.

## What could be wrong

- **The first opening was void.** It gave 8.5 km/s across, because I had removed the Sun's motion at the wrong distance: a column with the distance of each single star instead of the stream. DR3 showed the error. After the repair nothing else was changed, but it was a second look.
- **The error scale.** With the listed DR4 errors unchanged the thin stream has 1.04 km/s, with a factor of 1.12 it has 0.75. In 15 variants the highest upper limit is 1.6 km/s.
- **Double stars.** Jarvis et al. removed 23 stars with changing speeds and the spread fell by only 0.2 km/s. That finds only pairs whose speed changed between a few visits. My share comes from all repeats of similar stars, not from GD-1 itself, and it includes bad spectra.
- **The extra error may be smaller in the newer DESI data.** The table above shows how much depends on it. The spread across does not depend on it at all.
- **The wide part of the stream is really warm in both directions** (3.9 km/s across, 3.7 to 4.6 along the line of sight). But this depends on the model: without the motion along the stream, or without the speeds, it falls to between 0.9 and 2.0 km/s across.
- **Steps not repeated by `verify.py`:** the model streams (only their table is counted), the star clusters and the 15 variants. In the first fit of all three parts together, which decided the test, the middle part had 0.74 km/s (below 1.38).

## Earlier work

[Gialluca et al. (2021)](https://arxiv.org/abs/2011.12963) found 2.3 ± 0.3 km/s along the line of sight for the middle part, with stars within 7 km/s of the track. Nibauer et al. get the same with that cut: their high value rests on the stars farther out.

DR3 gave 0.70 ± 0.33 km/s across for the thin stream. Its authors drew no conclusion from it, because a single star had an error of 6 km/s; through my code DR3 only gives an upper limit of 2.1. Nibauer et al. named the DR4 motions as the independent test. I found no DR4 paper and no Flywheel node that measures the spread across GD-1 (arXiv and web, 24 December 2026; Flywheel copy of the same day; Zenodo and Skydex, 29 December 2026). Several nodes search for gaps and kinks in the density of streams, which is a different test. One of these searches ([Skydex, 19 December 2026](https://github.com/macrogrants/skydex/blob/main/findings/gaia-dr4-inner-halo-6d-retrograde-streams-null.md)) lists a velocity spread of 5.4 km/s for 27 bright GD-1 stars found with DR4. It does not separate the direction across the stream, nor the thin and the wide part.

## What would settle it

The full simulations of Carlberg et al., passed through the same errors, double stars and field stars, and compared in both directions. And repeated speeds for the few dozen members of the middle part, to find its double stars.

## Files

`verify.py` downloads the published table, the DR4 columns and the DESI DR1 speeds and repeats steps 1 to 6 (about 15 to 25 minutes, 2 GB from DESI alone). `gd1.py` holds the stream model, `bulk.py` reads the Gaia files, `clump_models.csv` lists the model streams.
