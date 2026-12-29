# White dwarfs from stars cut short on their first swelling are rare at 1 au from red dwarfs: at most 7 percent, against a third in close pairs

Two others saw parts of this in Gaia DR4 before me. [W. C. W. Fung](https://skydex.org/gaia-dr4-mass-transfer-conservation-bifurcation-bss-wd) (22 December 2026) found that light white dwarfs in wide orbits sit beside heavier stars than ordinary ones do. [C. Logsdon](https://doi.org/10.5281/zenodo.25723597) (28 December 2026) found companions on the predicted relation between mass and period beside old Sun-like stars that look too young. This node differs in two ways: the partners are red dwarfs of 0.30 to 0.48 solar masses (up to 0.56 in a check), and it gives a measured share, with the same chance for light and ordinary ones, against models.

A Sun-like star swells twice before it dies. If a partner strips it during the **first** swelling, its core stops growing and a light white dwarf is left, 0.30 to 0.47 solar masses. If the partner strips it during the **second**, or not at all, the white dwarf is an ordinary one of 0.52 or more. So the mass of a white dwarf tells when its star was cut short.

**What is tested.** The published expectation is that of [Yamaguchi, El-Badry and Shahaf 2025](https://arxiv.org/abs/2505.14786). Their best model for Gaia DR3 sends every star that is stripped on its **first** swelling into an orbit of about a day, and lets orbits stay wide after the **second** only if the partner has more than 0.38 of the giant's mass. It was fitted to partners that are mostly Sun-like. Red dwarfs are the hard case, because every giant is about two or more times heavier than they are.

Calm transfer of the envelope is a yardstick here and not the main rival. The usual expectation is that a giant this much heavier than its partner loses its envelope in a runaway, although newer calculations allow calm transfer for a wider range of mass ratios than older ones (as summed up in the same paper). The yardstick is useful because it says exactly where light ones would sit: a core of 0.30 to 0.45 solar masses belongs to a giant of a certain size, and so to a period of about 60 to 770 days. Gaia DR4 sees exactly these orbits.

**Result 1. They are missing.** Beside red dwarfs of 0.30 to 0.48 solar masses, on orbits of 0.3 to 5.5 years, I count **11 light white dwarfs and 198 ordinary ones**, so 5.3% of the counted ones look light. About 4 of these 11 are expected to be ordinary ones that only look light. After correction for this the true share is **3.2% (95% range 0.8 to 6.8)**.

**Result 2. What this confirms and what it tests.**
- **Confirmed: the usual expectation.** A giant more than about twice as heavy as its partner should lose its envelope in a runaway and end in a close orbit. For scale: if every giant handed over its envelope calmly, or if orbits stayed as they were, 49 to 82% would be light below 2 years (metals as in the Sun). So Gaia would have seen them.
- **Tested and not seen: a recent claim.** The limits of [Temmink et al. 2023](https://arxiv.org/abs/2209.12707) let giants near the top of the first swelling transfer calmly even to partners 2.4 to 8 times lighter. In my model that keeps 6 to 9% of the first-time giants and makes **27 to 33% light ones at 1 to 2 years, where I measure less than 6.2%**. The condition is that the giant fills its limit to the end. (All second-time giants are taken as calm; otherwise the light share would be higher still.) If the matter leaves from the red dwarf, the orbits shrink out of that range and nothing is tested there. Yamaguchi et al. 2025 saw the same problem with these limits beside Sun-like stars and suspect that they are too generous. I made this comparison after opening. It was first found in an independent audit inside this project, and my own code gives the same numbers.

**The puzzle is the other half of the white dwarfs: why do ordinary white dwarfs keep orbits of 1 au beside the same small partners?** Their stars were giants too, and at least as heavy. The limit of 0.38 would forbid between 37 and 196 of the 198, depending on the relation between the mass of a star and of its white dwarf (see [below](#three-readings)).

**Result 3. Gaia does not hide them.** DR4 lists 23 of 24 light and 63 of 68 ordinary ones that I found blindly in the raw data. Planted light ones pass its limits 98.8% as often as ordinary ones.

**Result 4. Among close pairs they are not missing.** Pairs of a red dwarf and a white dwarf with periods of hours to days contain one third light ones, as many as should be born. So beside a red dwarf, a star cut short on its first swelling seems to end in a close orbit, or to merge.

![Left: mass and period of each white dwarf, with the band where calm transfer puts light ones. Right: counted masses against the model with calm transfer.](figure1.png)

*Left: orange points are the 11 light ones. The band is the relation between core mass and period for solar metals (upper edge) and about 1/30 of them (lower edge); its published scatter is a factor of about 2.4 in total. Right: the model is scaled to the ordinary white dwarfs.*

## Who saw what before

- **The lack itself is not new.** [Yamaguchi, El-Badry and Shahaf 2025](https://arxiv.org/abs/2505.14786) showed with Gaia DR3 that the strip of light white dwarfs expected from calm transfer is not seen beside mostly Sun-like stars. [Shahaf et al. 2024](https://arxiv.org/abs/2309.15143) found most masses above 0.55. [El-Badry 2024](https://arxiv.org/abs/2403.12146) warned that part of the lack comes from selection, because a light companion pulls less. [Hallakoun et al. 2024](https://arxiv.org/abs/2311.17145) noted that only small hosts show the full range of masses.
- **Gaia DR4.** Fung (link above) splits round orbits of dark companions into a light group (37%, near 0.38 solar masses) and an ordinary one, and finds that the light ones sit beside heavier stars (1.15 against 0.79 solar masses). That points the same way as this node: the smaller the partner, the fewer light ones. Fung concludes that beside the heavier stars the transfer was calm and that about half of the matter was kept. *My interpretation:* the two results together show where calm transfer stops, somewhere between partners of about 1.1 and 0.5 solar masses. I learned of both reports after my count of 24 December.
- **Close pairs:** [Zorotovic et al. 2010](https://arxiv.org/abs/1006.1621) and [Rebassa-Mansergas et al. 2011](https://arxiv.org/abs/1012.3089), who found that close pairs hold many light white dwarfs and wide pairs hardly any.
- **New here**, as far as I found on arXiv, Zenodo and Skydex on 29 December 2026: the share beside red dwarfs, measured by period with a selection that is the same for light and ordinary ones; a proof of darkness that needs no light test; and the comparison with models and with close pairs.

## How the count works

- **Stars:** 9,701 red dwarfs of 0.30 to 0.48 solar masses (from their K brightness, [Mann et al. 2019](https://arxiv.org/abs/1811.06938)) with a DR4 orbit of 0.3 to 5.5 years and a parallax better than 1 part in 30. Their orbits are mostly caused by other red dwarfs.
- **The same chance for all.** For each orbit I compute how significant it would be if the companion had 0.38 solar masses, and keep it if that is above 20. This number does not contain the measured mass, so light and ordinary companions enter equally.
- **Dark without a light test.** A shining companion pulls the light centre less. Beside these small stars not even four red dwarfs together can pull like a dark body above 0.27 (0.31 if faint dwarfs are 0.3 mag too dim). So the pull alone proves a white dwarf.
- **The one leak:** a young hot white dwarf shines, pulls less, and looks lighter than it is. I drop stars that are too blue by 0.10 mag. Without that cut the share is 9.8% (5.2 to 15.1), mostly such mistakes.
- **A second way that drops no star.** The pull and the blue excess together give the true mass and age of every white dwarf. Done for all 377 in the independent audit ([code](https://github.com/Zer0codestuff/exploringtheuniverse/blob/master/programs/lensing/audblue.py)), this gives a share of **1.5% (0.4 to 4.1)**. Most of the 42 light-looking stars that I dropped are ordinary white dwarfs younger than 1 billion years. Four are probably light after all (Gaia DR4 5465335649255374592, 1456415026297476992, 1650793808618592384 and 2104739381855140480), and 872895173121916672 perhaps.
- **Correction:** simulated pairs with errors, hot white dwarfs and 5% third stars tell how many change group. 1.3% of the ordinary ones land in the light window, 72% of the light ones stay there.
- **Rules first:** windows, cuts and models were frozen before the masses were opened.

| Period [years] | Light (0.30 to 0.47) | Between (0.47 to 0.52) | Ordinary (0.52 to 0.75) | True share of light ones | 95% upper limit |
|---|---|---|---|---|---|
| 0.3 to 1 | 1 | 9 | 25 | 1.9% | 11.9% |
| 1 to 2 | 2 | 12 | 63 | 1.2% | 6.2% |
| 2 to 3 | 3 | 8 | 41 | 4.7% | 12.8% |
| 3 to 5.5 | 5 | 17 | 69 | 4.6% | 10.5% |
| **all** | **11** | **46** | **198** | **3.2%** | **6.1%** |

The first three columns are raw counts. The share is corrected for the stars that land in the wrong group.

**A second correction gives less.** I also fitted the whole distribution of masses instead of two windows. That puts the true share at 1.1% (0 to 4.4%), and at 0 (below 1.1%) between 0.30 and 0.42. **This method was chosen after opening**, so the 3.2% from the frozen rule is the result. None of the 11 is below 0.385.

## Could DR4 simply leave the light ones out?

This is the most likely objection. A light companion moves its star less, orbits near one year are hard to separate from parallax, and DR4 may publish only strong signals. Three answers:

1. **A light one is not a weak one here.** A companion of 0.38 moves these stars about 25% less than one of 0.58. But I keep only orbits in which a companion of 0.38 would still be found at 20 sigma. The smallest motion this allows is about 0.5 milliarcseconds.
2. **Planted orbits.** I put 3,319 such orbits into the raw data of 1,147 quiet red dwarfs, and gave each one companion masses from the whole light window (0.30 to 0.47) and from the whole ordinary one (0.52 to 0.75). The fits were run for 0.33, 0.40 and 0.60 and scaled to the other masses, which agrees within 3%. All pass a limit of 12 sigma, and also the stricter limit that DR3 used for short periods. The table adds the harshest case, that DR4 looked only at stars that fit badly as single (ruwe above 1.4).
3. **What DR4 really did.** I searched 239,888 red dwarfs that do not look single (ruwe above 1.2) blindly, whether DR4 lists an orbit or not. In the planted test 99.8% of the light ones look that disturbed. Of my strong orbits, DR4 lists 23 of 24 with a pull of 0.36 to 0.47 and 63 of 68 with 0.52 to 0.75. For companions of any mass it lists 148 of 154 between 0.9 and 1.1 years, and 95% of the quarter with the smallest motion.

| Planted orbits, harshest case | Light ones pass | Ordinary ones pass | Ratio |
|---|---|---|---|
| 0.3 to 0.9 years | 96.3% | 99.6% | 0.97 |
| 0.9 to 1.1 years | 99.7% | 100% | 1.00 |
| 1.1 to 2 years | 99.9% | 100% | 1.00 |
| 2 to 5.5 years | 100% | 100% | 1.00 |
| Weakest orbits (20 to 30 sigma) | 82.7% | 97.7% | 0.85 |
| Smallest third of the orbits | 95.9% | 99.5% | 0.96 |
| **All** | **98.6%** | **99.9%** | **0.99** |

To hide a true share of 20%, DR4 would have to list light ones five times less often. The planted test copies the known limits, not the whole DR4 pipeline; the blind search tests the pipeline itself, but with only 24 light ones.

## Three readings

**The models** (written down before opening; stars born with the partners of [Moe and Di Stefano 2017](https://arxiv.org/abs/1606.05347), sizes from MIST):

| What happens to the orbit | 0.3 to 1 yr, metals as in the Sun / a third | 1 to 2 yr | Allowed? |
|---|---|---|---|
| Stays as it was | 61 / 64% | 49 / 27% | no |
| Matter is lost from the giant | 82 / 81% | 70 / 70% | no |
| Giant fills its limit calmly to the end | 63 / 66% | 59 / 54% | no |
| Matter is lost from the red dwarf | 22 / 21% | 0% | not below 1 year (limit 11.9%); fits above |
| Only calm above the limits of Temmink et al. 2023, giant fills its limit to the end (added after opening) | 0 / 2% | 27 / 33% | no |
| The same, matter is lost from the red dwarf (added after opening) | 21 / 19% | 0% | not below 1 year; fits above |
| **Measured** | **1.9%, below 11.9%** | **1.2%, below 6.2%** | |

1. **All orbits shrank.** Then the final size must be less than 0.36 of the first one (0.43 with a third of the metals). Shrinking to one half still leaves 38% (23%) light ones at 0.3 to 1 year.
2. **Calm transfer.** It is not the usual expectation beside partners this light, but it is the sharpest yardstick, because it puts light ones into the middle of my window. It fails by a factor of more than ten, but it was not expected to hold for all such pairs. The weaker version with published limits fails too, by a factor of more than four at 1 to 2 years.
3. **Common envelope or merger.** Then the light ones are in close pairs. Births give 37% light ones. Among close pairs with red dwarfs of 0.28 to 0.50 solar masses, 8 are light and 16 ordinary (33%). At 1 au it is 11 against 198. The chance that both have the same share is 1 in 7,000.

Reading 3 fits the shares best, and it is the published expectation: a giant two or three times heavier than its partner cannot transfer calmly. The odd ones are then the **ordinary** white dwarfs at 1 au. Their stars were also giants with a small partner, and the same common envelope would have brought them much closer in. Something let stars on the second swelling keep a wide orbit and did not do so on the first. The loosely bound envelope of a second-time giant is the usual suspect.

**How odd are they?** Yamaguchi et al. need a partner above 0.38 of the giant's mass. The white dwarf mass gives the mass at birth, but the relation is uncertain exactly here. With [Kalirai et al. 2008](https://arxiv.org/abs/0706.3894) 196 of the 198 lie below 0.38 (median 0.26), with [Cummings et al. 2018](https://arxiv.org/abs/1809.01673) 104 (median 0.37). If my white dwarf masses are 0.06 too high, it is 110 and 37. A giant also loses mass by wind before it touches its partner, which helps the rule. So the rule is strained beside red dwarfs, but not refuted. I made this comparison after opening (`programs/dynamics/cut_qcrit.py` in the repository).

**Open problem: the numbers do not add up.** The shares agree with reading 3, but the absolute numbers do not. Ordinary white dwarfs at 0.3 to 5.5 years beside these red dwarfs number 2.4 per million cubic parsecs, about 5% of the stars that the model lets touch their partner on the second swelling. Close pairs are roughly 10 per million, against 28 expected from first-time giants and 47 from second-time ones. So a factor of 5 to 10 is missing. I do not know why. Mergers, magnetic braking or wrong birth rates are possible causes, and I tested none of them. Until this is solved, reading 3 is a suggestion and not a result. Only the shares are measured.

## Attempts to break it

| Change | Light | Ordinary | True share |
|---|---|---|---|
| Red dwarf masses 5% lower | 18 | 175 | 7.1% (limit 10.7%) |
| Red dwarf masses 5% higher | 9 | 215 | 2.1% (limit 4.8%) |
| Window from 0.36 to 0.45 | 7 | 198 | 2.4% (limit 5.1%) |
| Third stars in 15% instead of 5% | 11 | 198 | 0% (limit 2.5%) |
| No third stars | 11 | 198 | 4.8% (2.5 to 8.3) |
| Light white dwarfs cool twice as slowly | 11 | 198 | 4.0% (1.0 to 8.5) |
| Round orbits only (e < 0.1) | 7 | 148 | 2.5% (0.1 to 6.5) |
| Hosts of 0.48 to 0.56 | 10 | 307 | 3.8% (0.2 to 9.2) |
| Second sample, weaker orbits, opened once | 4 | 45 | 4.6% (0 to 15.3) |
| Second sample, K dwarfs with round orbits, light test | 25 of 148 dark | 527 | 4.7% (0.4 to 9.0) |

- **Could the red dwarfs be lighter than I think?** Then the share would rise: with masses 10% lower the raw counts are 33 light and 285 ordinary. But the peak of the ordinary white dwarfs would move from 0.566 to 0.544 solar masses. It is already below the 0.59 to 0.60 of single white dwarfs, so the data do not ask for lighter red dwarfs (independent audit).
- **One warning.** Beside the K dwarfs the share at 1 to 2 years is 11.6% (4.2 to 19.3), higher than beside red dwarfs and just where calm transfer puts light ones. It rests on a light test, and it is one of four period ranges. With Fung's result it suggests that light ones return as the partner gets heavier. It needs a test of its own.
- **If my red dwarf masses are 5% too high,** the limit below 1 year rises to 22.7% and the model with loss from the red dwarf is no longer excluded.
- **Two orbits for one star.** For 82 of the 255 counted stars DR4 also lists an alternative solution. It gives the same periods to 0.1% and nearly the same masses: 11 light and 200 ordinary ones instead of 11 and 198.
- **Are the orbits right?** I fitted the raw epochs of all 11 and of 15 ordinary ones. The masses agree within 0.010 and 0.03.

## The best single case

Gaia DR4 1615313186864479360: a companion of 0.385 solar masses, period 172.6 days, eccentricity 0.08 +/- 0.03, at 124 parsecs. The relation gives 229 to 328 days for this mass (149 with very few metals), so it fits within the scatter. GALEX sees only the faint near-ultraviolet light usual for a red dwarf and nothing in the far ultraviolet, so the white dwarf is cooler than about 6,650 K. If one star of this sample went through calm transfer, it is this one. A search for spectra failed (two archives did not answer).

## Limits

- The masses rest on the K brightness of the red dwarf. A hidden third star can move single cases.
- The stars that become light white dwarfs must be heavier than about 0.9 solar masses today. The model takes constant star formation over 10 billion years.
- The birth model uses measured partner statistics that are weakest for partners this small.
- The comparison with close pairs uses a list built from spectra, with its own selection. The absolute balance shows how rough it is.
- Five percent of third stars is an assumption, varied from 0 to 15%.

## Data

`companions.csv` lists every counted white dwarf, `shares.csv` the share for each variant, `own_orbits.csv` my fits, `planted.csv` the planted orbits. `verify.py` downloads all DR4 orbits, the photometry of the hosts from the full Gaia source table and 2MASS, repeats the count, the correction, the models and the comparison with close pairs with separate code. It finds 11 light, 43 between and 199 ordinary ones and a share of 3.2% (0.7 to 6.9); the small differences come from matching 2MASS in another way. It does not repeat the blind search, the planted orbits, the second samples or my own orbit fits. Helpers shipped with it: `quiet_red_dwarfs.csv.gz` (colours of single red dwarfs), `cooling.csv.gz` ([Montreal cooling models](https://www.astro.umontreal.ca/~bergeron/CoolingModels/)), `mist_giants.csv` (sizes of giants, [MIST](https://waps.cfa.harvard.edu/MIST/)), `temmink_2023_limits.csv` (table B.2 of Temmink et al. 2023 from the CDS).

Relation between core mass and period: [Rappaport et al. 1995](https://doi.org/10.1093/mnras/273.3.731). Masses of other samples compared: [GAMS](https://arxiv.org/abs/2612.15890).
