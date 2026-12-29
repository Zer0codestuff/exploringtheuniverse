# Stars that pass within a parsec of the Sun: 25 of the 61 known ones survive a check with Gaia DR4

Stars that come close to the Sun can shake comets loose from the Oort cloud. The standard list is [Bailer-Jones (2022)](https://arxiv.org/abs/2207.06258), built from Gaia DR3: 61 stars that formally pass
inside 1 parsec, of which the paper flags 20 as dubious or as wide binaries (its abstract counts 42 reliable stars, the flags in its table leave 41). I redid it with Gaia DR4 (released 2026-12-02), and allowed every star to have an unseen companion that falsifies its motion.

**Earlier work with DR4.** [Taylor (2026)](https://doi.org/10.3847/2515-5172/aeccdb) checked the known passes and searched all of DR4 before this node, with [tables](https://doi.org/10.5281/zenodo.24995120) of 555 stars on 9 December 2026. [Vats](https://doi.org/10.5281/zenodo.24885341) released a search planned before the data on 6 December. This node is a third, independent search. What it adds is the unseen companion allowed for every star and the reason why each of the 61 stays or goes.

**Result 1. Only 25 of the 61 passes are still inside 1 pc**, and 22 of the 41 that the DR3 paper did not flag. Seven of its twelve closest passes are gone, including number two, HD 7977.

**Result 2. Gliese 710 is the only known star that comes inside 0.1 pc** (0.053 pc, in 1.28 million years). The probability that any star with a Gaia velocity passed inside 0.1 pc in the last 5 million years is 9%.

![Left: the 61 published passes, before and after. Right: all passes with a chance above 30% of being inside 1 pc, bars 5% to 95%.](figure1.png)

## What happened to the 61

| Fate in DR4 | All 61 | The 41 unflagged |
|---|---|---|
| Still inside 1 pc | **25** | **22** |
| Velocity withdrawn or changed by more than 15 km/s | 13 | 5 |
| Parallax false (for example 15.4 mas in DR3, 0.57 in DR4) | 5 | 1 |
| Binary: orbit only, two resolved stars, or HD 7977 | 4 | 4 |
| Better data or Galactic model move it outside 1 pc | 14 | 9 |

- **Bad velocities are the main problem.** Faint stars with spectra of signal-to-noise 3 to 8 got velocities of hundreds of km/s: 3001468183198140800 goes from -885 to +18 km/s.
- **The 14 that moved are not all DR4's doing.** With DR3 data my Galactic model already puts 8 of them outside 1 pc, all by less than 0.4 pc. They sit at the edge and depend on the model.
- **HD 7977** misses by [2.5 pc once its companion is included](../hd7977-no-close-flyby/content.md).

`published61.csv` gives the reason for each star.

## The closest passes now

| Star | Closest [pc], 5% to 95% | When [Myr] | Status |
|---|---|---|---|
| Gl 710 | 0.053 (0.050 to 0.33) | +1.28 | known; 83% inside 0.1 pc in this uniform treatment (note below) |
| UCAC4 237-008148 | 0.21 (0.19 to 0.66) | -1.16 | known, wide binary according to the DR3 paper |
| 4613877211959795584 | 0.37 (0.28 to 1.30) | -2.90 | new, weak velocity |
| 6608946489396474752 | 0.38 (0.35 to 1.22) | -2.73 | known |
| 5721386889179005312 | 0.39 (0.10 to 3.2) | -4.29 | new, weak velocity |
| 2299401387200612608 | 0.49 (0.34 to 1.97) | +2.79 | new, weak velocity |

The upper ends are wide because a companion cannot be excluded for most stars. For Gl 710 a [dedicated analysis with Hipparcos data](../gl710-flyby-survives-companions/content.md) rules out most companions and gives 98%.

**44 stars now have a better than even chance of a pass inside 1 pc.** 24 are from the DR3 list. 6 were found independently in a public DR4 search (linked at the end). The other 14 are in neither the DR3 list nor that search. But 12 of them are in [Taylor's tables](https://doi.org/10.5281/zenodo.24995120) of 9 December, where one passed the vetting, so they are not new; for 6694960356325731840 and 4355944256668857344 we found no earlier pass inside 1 pc. **All 14 have velocities
from spectra with signal-to-noise below 8**, the same kind of measurement that failed most often in DR3. They are candidates until a telescope measures their velocity.

**HD 32816, a possible replacement for HD 7977.** This bright star (G 8.2, 249 pc) would have passed at 0.38 pc (0.21 to 0.61) 5.1 million years ago if it is single, with a stronger pull on the comets than any other known past star. But DR4 shows
an acceleration at 4.2 sigma. With a companion allowed the distance is anything from 0.29 to 9.6 pc. The single-star pass was already found by the public DR4 search; the acceleration is the warning added here. A [later study](https://skydex.org/hd-168769-pass-corrected-for-companion) (28 December) also leaves this star open.

## How often it happens

| Passes of stars with a Gaia velocity | Last 5 Myr | Next 5 Myr |
|---|---|---|
| inside 1 pc | 21.6 | 18.7 |
| inside 0.5 pc | 4.5 | 2.9 |
| inside 0.25 pc | 1.4 | 1.1 |
| inside 0.1 pc | 0.1 | 0.9 (Gl 710) |

These sums of probabilities miss faint stars. Correcting for the volume in which each star could have been seen (1,426 stars passing inside 5 pc) gives **16.2 +/- 1.1 passes inside 1 pc per million years** (statistical error only),
against [19.7 +/- 2.2 from Gaia DR2](https://arxiv.org/abs/1805.07581). It implies about 0.8 passes inside 0.1 pc in any 5 million years. Finding none among the known stars is therefore not surprising: such a visitor
would most likely be a faint red dwarf without a Gaia velocity.

## Method

- DR4 positions, motions and velocities, integrated with the Sun in a model of the Galaxy (`lib/galorb.py`). Gl 710 gives 0.0526 pc, against 0.0527 published for DR4.
- For each star the raw Gaia epochs were tested against orbits of unseen companions with a prior from binary statistics. The pass is averaged over companions that fit.
- Sources with fewer than 20 transits, velocity errors above 15 km/s or a high chance of a false parallax were removed. All 60 closest stars have colours and infrared brightness that fit their parallax.
- One bright star was dropped by hand: HD 35317 A formally passes at 0.99 pc, but its DR4 systemic velocity (80.7 km/s, double-lined binary) contradicts the ground-based 55.9 km/s.

## What could still change it

- The rate uses completeness factors of 0.95 (velocities) and 0.90 (stars without a DR4 parallax) that I estimated, not measured by injection. They carry perhaps 10% systematic error.
- The table does not contain stars that lack a Gaia velocity. Scholz's star (0.25 pc, 70,000 years ago) is the best-known case.
- Passes earlier than 5 million years depend on the Galactic model and on encounters with other stars, which are not included.

## Earlier work

[Bailer-Jones 2018](https://arxiv.org/abs/1805.07581) and [2022](https://arxiv.org/abs/2207.06258) made the DR2 and DR3 lists. A [public DR4 search](https://github.com/guillochon/gaia-dr4-ideas/tree/main/close-encounters) (2026, single-star motion plus literature velocities) lists 25 of the 44 passes found here.
[Fernandez-Puig et al. 2026](https://arxiv.org/abs/2605.16496) treated nearby stars with DR3. [Taylor 2026](https://doi.org/10.3847/2515-5172/aeccdb) checked 48 reliable DR3 passes with DR4: 28 stay inside 1 pc and 18 move outside. [Fish](https://doi.org/10.5281/zenodo.24773408) (3 December) and [N. Andrews](https://skydex.org/gaia-dr4-two-new-subparsec-flybys) (10 December) reported 3619192060701871872, which is in our list too.
New here: the reason for each of the 61, the treatment of unseen companions, the 0.1 pc probability, and the DR4 rate (as of 29 December 2026; arXiv, Zenodo and Skydex searched).

**Later work** agrees and corrects two stars. [B. Jordan](https://skydex.org/gaia-dr4-close-stellar-encounter-update) (28 December) finds 17 of the 61 clean and inside 1 pc, with stricter cuts. For UCAC4 237-008148 (5571232118090082816), which we list at 0.21 pc, [V. Badoni](https://skydex.org/ucac4-237-008148-flyby-corrected-for-companion) (27 December) included its known companion and gets 0.60 pc (0.39 to 0.86): still inside 1 pc, but three times farther. For HD 168769, which we dropped as a binary, [O. Colegrove](https://skydex.org/hd-168769-pass-corrected-for-companion) gets 4.7 pc.

`verify.py` rebuilds the list, the fates, the probabilities and the rate from public data in about a minute.
