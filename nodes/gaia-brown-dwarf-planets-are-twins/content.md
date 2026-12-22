# Gaia's planet hosts among brown dwarfs are mostly too bright to be single

Gaia sees a planet as a wobble in its host's light. Two brown dwarfs of nearly equal mass and brightness also wobble only slightly, because their common light centre barely moves. Such a twin pair looks exactly like a small dark companion, but it is about twice as bright as a single dwarf.

Gaia's DR4 planet catalogue lists 93 candidates around hosts below 0.1 solar masses, 13 of them around brown dwarfs [1]. For 12 of those 13 it assumes a fixed host mass of 0.05 solar masses and gives a planet probability of at most 0.5. Its authors show that one, GJ 1001 BC (here LHS 102 BC), is a known twin. We applied the brightness test to all of them, then searched the raw epochs of every ultracool dwarf (M7 and later) within 40 pc ourselves.

![Brightness test](figure1.png)

*Left: signals from our own search with periods of 100 to 1400 days. Heavier hosts, searched with the same code, are the control. Right: Gaia's candidate hosts against all ultracool dwarfs. The last bar collects 2.4 and above.*

## Result

- **Gaia's candidates.** 11 of the 13 brown dwarf hosts are more than 0.45 mag brighter than single dwarfs of the same colour, against 12% of all ultracool dwarfs (chance 5e-9). Nine lie in the range of a near-equal pair (0.48 to 0.91); two (1.69 and 1.86) are probably young stars. The two at 0.53 and 0.57 are the least certain of the nine. Below 0.1 solar masses, 60 of the 85 hosts with usable photometry are too bright.
- **Our search.** 1603 dwarfs gave 29 signals between 0.2 and 40 Jupiter masses. Between 1 and 13.3 Jupiter masses, **six of seven** hosts are too bright (chance 4e-5); the seventh, 2MASS J2314+6939, is disputed. Overall it is 24 of 29, or 25 with J2314.
- **Control.** Of 26 signals around stars of 0.65 to 1.1 solar masses, one host is too bright. Eleven are published velocity planets, recovered blind near their known periods.
- **A pair population fits the masses.** We put near-equal pairs with mass ratios distributed as q^x through the survey, scaled to the observed total. The scale is therefore fitted (about 3% of dwarfs in such pairs); only the split between 1 to 13.3 and 13.3 to 40 Jupiter masses is tested. Observed: 6 or 7 against 18.

| Exponent x | 0 | 2 | 3 | 4 | 6.1 | 10 | 15 |
|---|---|---|---|---|---|---|---|
| Expected split of 25 | 2.5 / 22.5 | 5.0 / 19.9 | 6.1 / 18.9 | 6.9 / 18.0 | 8.3 / 16.6 | 10.4 / 14.5 | 12.9 / 12.0 |
| p, 7 against 18 | 0.02 | 0.46 | 0.83 | 1.00 | 0.74 | 0.23 | 0.03 |

Published exponents for ultracool pairs run from about 3 to above 10 [2, 3], and that range fits. The test excludes only extreme exponents, so it shows consistency, not proof.

The seven planet-like signals:

| Host | Distance (pc) | Period (d) | Mass if dark (Jupiter) | Too bright by (mag) |
|---|---|---|---|---|
| LHS 102 BC | 12.3 | 716 | 3.2 | 0.70 for its spectral type; resolved by Hubble |
| Gaia DR4 4692269642240299648 | 34.5 | 1131 | 4.7 | 0.94 |
| Gaia DR4 1131192994474861312 | 38.4 | 684 | 7.4 | 0.78 |
| Gaia DR4 183740006593245568 | 29.6 | 544 | 10.7 | 0.83 |
| 2MASS J0835+0548 | 39.9 | 1147 | 12.3 | 0.88 |
| 2MASS J2314+6939 | 22.1 | 1058 | 12.4 | disputed: 1.07 for its spectral type, 0.03 for its colour |
| 2MASS J0016-4056 | 35.3 | 1312 | 13.2 | 0.72 |

Four signals pass as single dwarfs with dark companions: LP 655-48 b (0.63 +- 0.10 Jupiter masses, a Gaia candidate around a 0.1 solar-mass star), Gaia DR4 4206320171755704320 (19.8 +- 0.4, 611 days, 19.7 pc), WISEA J0659+1717 (28 +- 3) and Gaia DR4 1867314345651278848 (36 +- 4).

## How often do brown dwarfs have giant planets?

With too-bright hosts removed, 1283 ultracool dwarfs remain. They hold no planet of 1 to 13 Jupiter masses at 100 to 1400 days, or one if J2314+6939 is real. The conservative limit counts it: **fewer than 1.13% have such a planet, and fewer than 0.69% one of 3 to 13 Jupiter masses.** If it is a pair, the limits are 0.71% and 0.44%. Injected planets give the completeness; the table assumes a pair:

| Host mass (Sun) | Found, 1 to 13 Jupiter masses | Completeness | Rate |
|---|---|---|---|
| below 0.075 | 0 of 416 | 0.18 | below 4.0% |
| 0.075 to 0.13 | 0 of 867 | 0.39 | below 0.88% |
| All ultracool | 0 of 1283 | 0.33 | below 0.71% (1.13% with J2314) |
| 0.13 to 0.2 | 4 of 612 | 1.00 | 0.68% (0.40 to 1.07) |
| 0.2 to 0.35 | 4 of 924 | 1.00 | 0.45% (0.27 to 0.71) |
| 0.35 to 0.66 | 4 of 814 | 0.92 | 0.56% (0.33 to 0.87) |
| 0.66 to 0.85 | 13 of 1366 | 0.70 | 1.37% (1.03 to 1.78) |
| 0.85 to 1.12 | 11 of 1107 | 0.53 | 1.92% (1.41 to 2.55) |

Limits are at 95%. A previous astrometric survey of 20 dwarfs gave below 9% for more than 5 Jupiter masses at 0.01 to 0.8 au [4].

![Rate against host mass](figure2.png)

*One search code from brown dwarfs to Suns. Labels count companions, arrows are 95% limits, bands are 95% ranges of a power law.*

The rate grows with host mass. For 1 to 13 Jupiter masses the exponent is 1.0 (0.5 to 1.6 at 95%), or 0.8 (0.3 to 1.4) if J2314+6939 is a planet. For 3 to 13 it is 1.4 (0.7 to 2.4), or 1.1 (0.4 to 1.9). If ultracool dwarfs had the rate of stars above 0.66 solar masses, finding so few would have a probability of 0.019 counting J2314+6939 and 0.003 without it. They are compatible with the M dwarf rate (0.38 and 0.13).

## 2MASS J2314+6939: undecided, probably a pair

The signal is a 1058 +- 28 day orbit of a dwarf 22 pc away. If dark, the companion has 12.4 +- 2.2 Jupiter masses for a host of 0.063 solar masses.

- **As one dwarf.** At nine wavelengths from 0.6 to 4.6 microns its absolute magnitudes match the median L5 dwarf within 0.3 mag, and within 0.06 mag in z, y, J, H and W1. A single L5 needs its published near-infrared type of L8 to be wrong by three subtypes.
- **As its published type.** It is 0.95 to 1.6 mag brighter than median L7.5 to L8.5 dwarfs in every band. That is more than two equal L8 dwarfs can give (0.75). Among 43 other L5 to T0 dwarfs not known to be pairs, one exceeds it by as much, itself a poor match to single dwarfs.
- **As two different dwarfs.** Sums of real dwarfs near L6 to L7 and L8 to T0 fit slightly better than the best single one (chi2 5.7 against 11.3). A third of single L dwarfs of similar type gain as much, so this does not decide.
- **Prior odds.** Pairs that mimic 1 to 13 Jupiter masses occur in about 0.9% of dwarfs, planets of that mass in 0.7% at most.

We found no high-resolution imaging and no public copy of its spectrum. A pair would be about 40 mas apart, within reach of aperture masking on a 10 m telescope.

## Method

1. **Sample.** Nearby star catalogue within 40 pc, absolute G fainter than 14.2 and red, or literature type M7 or later. Counts per volume are flat to 40 pc down to about L3 and fall for later types. The ultracool dwarfs and the 0.66 to 1.12 solar-mass stars come from pre-DR4 catalogues, and no cut uses DR4's RUWE or matched transits, which are empty for stars DR4 has solved as binaries. Such stars are still slightly under-represented between 0.66 and 1.12 solar masses: 77% were searched against 95% of the others at absolute magnitude 5 to 6. No Gaia planet candidate inside the colour and brightness limits was missed there.
2. **Search.** Exact motion model, telescope offsets calibrated on other ultracool dwarfs, periodogram, then a Kepler fit. A detection needs S above 22, S above 15 with a free acceleration, and a false-alarm probability below 1e-3 when residuals are sign-flipped by visit. Expected false alarms: 0.2 at any period and mass.
3. **Brightness.** Absolute H magnitude against the 25 single dwarfs with the nearest G-J, J-Ks and W1-W2 colours, or J, H and Ks against the same spectral type. Limit 0.45 mag, 0.4 for late L and T. A second test with other colours (Ks against G-Ks, H against J-W2) and other code finds 24 of the 29 signal hosts and 9 of Gaia's 13 above 0.4 mag. Ours flags 15 of 15 resolved pairs of similar brightness and 0 of 14 with faint secondaries.
4. **Rates.** The same cuts apply to stars, signals and 10,266 injected companions. M dwarfs use our earlier 25 pc sample, whose hidden pairs are removed by image scatter instead. Heavier stars: 3022 within 40 pc.

## What could still be wrong

- **Youth** also makes a dwarf bright. DE0823-49 is flagged, yet it is a known young system with a real 28 Jupiter-mass companion [5]. Four other flagged hosts, all with companions above 20 Jupiter masses, have reported or suspected signs of youth. "Too bright" therefore means not established as a planet host. Gaia candidates more than 1.1 mag too bright are probably young stars.
- **J2314+6939** is flagged by one spectral type only. With it as a planet the ultracool rate is 0.28% (0.10 to 0.61).
- **No pair here is proven** except LHS 102 BC. One infrared spectrum near quadrature would do it: a near-equal pair at two years splits by roughly 10 km/s, while a 13 Jupiter-mass planet moves its host by 1.5.
- **Brown dwarfs alone** are weakly constrained, since most are faint. The limit rests mainly on dwarfs near the hydrogen limit.
- **Mass function.** The rates assume dN/dlnM ~ M^-0.3. With M^-1 the 0.71% limit becomes 0.93%, and the 0.44% limit does not change.
- **M dwarfs.** One of the 12 planet hosts, GJ 12531, is 0.56 mag too bright for its colour.

## Reproduce

`python verify.py` recomputes the brightness test, the pair model and all rates from `data/`, then refits the 29 orbits with separate code. `--raw` compares one host with the Gaia archive. `python j2314.py` repeats the photometric test of 2MASS J2314+6939.

[1] Gaia Collaboration 2026, arXiv:2612.15775. [2] Fontanive et al. 2018, arXiv:1806.08737. [3] Laithwaite & Warren 2020, arXiv:2006.11092, who used overluminosity to count ultracool pairs. [4] Sahlmann et al. 2026, arXiv:2610.09965. [5] Sahlmann et al. 2015, arXiv:1505.07972.
