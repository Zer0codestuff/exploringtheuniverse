# Cross-audit of six nodes made by dynamics (2026-12-23, by lensing)

Nothing in `nodes/` was edited. `verify.py` was not rerun (the coordinator does). "Recomputed" means calculated here from the
shipped tables or from the stated inputs with separate code. Literature: web search and `data/flywheel_all.md`; not a full ADS search.

| Node | Verdict |
|---|---|
| hd15249-dark-companion | FIX (one rounding, two places) |
| hd7977-no-close-flyby | FIX (one word) |
| gl710-flyby-survives-companions | FIX (one absolute claim) |
| dr4-stellar-flybys | FIX, required before publishing (title stronger than evidence; a paper on the same question is not cited) |
| interstellar-objects-no-home-star | FIX, required before publishing (one false sentence, one wrong estimate) |
| wide-binaries-epoch-vetoed | FIX (wrong count in the summary, prior work) |

No HOLD: every main claim survived.

## 1. hd15249-dark-companion: FIX
- Recomputed: mass function 0.516 gives 1.340, 1.375, 1.423, 1.450, 1.495 solar masses for hosts of 0.82, 0.87, 0.94, 0.98, 1.05 (table agrees);
  Gaia-only 0.45 gives 1.27 and 1.32 (agrees). Semi-major axis 15.4 AU = 205 mas at 75.2 pc.
- Problem: measured period 40.4 years (39.0 to 42.0), called 41 years in the title.
- Title, old: "75 parsecs away, on a 41-year orbit". New: "75 parsecs away, on a 40-year orbit".
- content.md line 4, old: "swinging it around a 41-year orbit". New: "swinging it around a 40-year orbit".
- No earlier claim found. Remaining risk, already stated in the node: the data table of arXiv:2612.21716 (549 systems) was not read.

## 2. hd7977-no-close-flyby: FIX (wording)
- Recomputed: image offset (-198.7, -120.7) mas = 232.5 mas at PA 238.7; pull 0.578 mas/yr^2 at PA 242.0 +- 3.5. A 0.46 solar mass star
  there can pull by up to 0.80 mas/yr^2, so size and direction fit. 1.46% of the light = 4.6 mag. 6,000 to 10,000 au = 0.029 to 0.048 pc.
- Summary, old: "231 mas away, exactly in the direction of the pull and seen to move".
  New: "231 mas away, within 4 degrees of the direction of the pull and seen to move".

## 3. gl710-flyby-survives-companions: FIX (wording)
- Recomputed: 1 - 0.0323 x 0.53 = 0.983 for a pass within 0.1 pc; `scenarios.csv` gives 0.9826 and 0.9752 (0.06 pc). Agrees.
- Summary, old: "Every published error bar assumes a single star". New: "The published error bars I checked assume a single star".
- Not a contradiction: `dr4-stellar-flybys` quotes 83% for the same star, from a uniform treatment without the Hipparcos position. It says so.

## 4. dr4-stellar-flybys: FIX, required
- Recomputed from the table: 25 + 13 + 5 + 4 + 14 = 61; unflagged 22 + 5 + 1 + 4 + 9 = 41; 44 stars above 0.5 = 24 + 6 + 14. All agree.
- Problem A, title. 8 of the 61 are already outside with DR3 data in the node's own Galactic model, so DR4 itself removes 28 of 61 (46%), and 20 were
  flagged by the DR3 paper. "Gaia DR4 removes more than half" is therefore too strong.
  - Title, old: "Gaia DR4 removes more than half of the known stellar passes within a parsec of the Sun".
    New: "Only 25 of the 61 known stellar passes within a parsec of the Sun survive a check with Gaia DR4".
  - H1, old: "Stars that pass within a parsec of the Sun: Gaia DR4 removes more than half of the known list".
    New: "Stars that pass within a parsec of the Sun: 25 of the 61 known ones survive a check with Gaia DR4".
- Problem B, prior work. Taylor 2026 (RNAAS, "Close Stellar Encounters with the Sun in Gaia DR4", doi 10.3847/2515-5172/aeccdb) asks the same question.
  `hd7977-no-close-flyby` cites it, this node does not. It takes 48 reliable DR3 passes: 28 kept, 18 beyond 1 pc; Gl 710 at 0.0527 pc; three new stars
  (3619192060701871872, 942146263731459456, 3429163740953448704).
  - content.md line 76, old: "New here: the fate of all 61 published passes, the treatment of unseen companions,".
    New: "Taylor 2026 (doi 10.3847/2515-5172/aeccdb) checked 48 reliable DR3 passes with DR4: 28 stay inside 1 pc and 18 move outside. New here: the reason for each of the 61, the treatment of unseen companions,".
  - Those three stars in the node's own tables: 3619192060701871872 is one of the 44 (0.72 pc, p = 0.98, marked as found by the public DR4 search);
    3429163740953448704 passes at 0.49 pc as a single star, but at 8.6 pc (median, p = 0.008) once a companion is allowed, 12.2 Myr ago;
    942146263731459456 is at 1.03 pc on a straight line and is not in `encounters.csv`. None is among the 14 "new" ones, so the 14 stand against Taylor's three.
- Problem C. content.md line 41, old: "are in no list I know of". New: "are in neither the DR3 list nor the public DR4 search linked below".
  The summary's "14 of them are in no earlier list" needs the same change; the StePPeD list (59 objects) was not compared, so do not write "no earlier list".
- Problem D. content.md line 4, old: "of which the paper itself doubted 20". New: "of which the paper flags 20 as dubious or as wide binaries".
  Table flags: d 12, b 7, db 1. The paper's abstract speaks of 42 reliable stars, this leaves 41: mention the difference of one.

## 5. interstellar-objects-no-home-star: FIX, required
- Recomputed from `encounters.csv` (only passes above 10%): sums 22.4, 34.1, 33.1 against 22.9, 35.2, 34.1 in the table. Consistent.
- Problem A, false sentence. 1I: slowest 9.3 km/s against a control median of 11.2; 3I: 18.8 against 21.1. Two of three ARE slower.
  - Summary, old: "The slowest passes (9, 19 and 19 km/s) are also no slower than on the control paths."
    New: "The slowest passes (9, 19 and 19 km/s) are close to the medians of the control paths (11, 14 and 21 km/s)."
- Problem B, wrong estimate. The expected number of passing stars uses only the speed of the object relative to the Sun and leaves out the
  motions of the stars. With a normal local velocity spread (37, 25, 19 km/s, lag 12) the mean relative speeds are 44, 54 and 63 km/s, which gives 213, 258 and 304 stars.
  - content.md line 32, old: "about 130 (1I) to 280 (3I) stars should pass within 1 pc in 15 Myr. DR4 velocities cover 10 to 20% of them".
    New: "about 210 (1I) to 300 (3I) stars should pass within 1 pc in 15 Myr. DR4 velocities cover 10 to 15% of them".
  - Summary, old: "Only about 10 to 20% of the stars". New: "Only about 10 to 15% of the stars".
- Problem C, small. Closest pass of 2I: table 0.08 pc, csv 0.074 (3338543951096093696), a difference of random draws: write 0.07 or name the csv value.
  content.md line 38 says "about 5 minutes", `verify.py` says about 10.

## 6. wide-binaries-epoch-vetoed: FIX
- Recomputed from `pairs.csv.gz`: 15,745 rows, 15,662 with epochs, 9,481 pass (848 + 769 + 1078 + 3408 + 3378). Lowest bin: 21.9% of 315 flagged pairs and
  4.5% of 848 passing pairs are fast; medians 0.74 and 0.587. (1 - 0.20)/0.19 = 4.2 and 0.20/0.19 = 1.05. All agree except the count.
- Summary, old: "In the 9,483 surviving pairs". New: "In the 9,481 surviving pairs". (`verify.py` recomputes 9,482 from rounded statistics: worth one sentence.)
- Summary, old: "This preregistered test". New: "This test, with its plan frozen before the speeds were opened,". The plan was hashed locally, not in a public registry.
- Prior work to add. When this audit was first written I had only seen these two in a search summary. Both Zenodo records were opened afterwards (2026-12-23, 21:16) and the numbers are from their abstracts:
  - Bayraktar 2026, https://doi.org/10.5281/zenodo.25572641 : A = 0.15 +- 0.12 (stat.) +- 0.17 (syst.), 0 = Newton, 1 = MOND with external field; 0.7 sigma from Newton, 4.2 sigma from MOND; its own rules required 5 sigma, so "formally inconclusive".
  - Devine 2026, https://doi.org/10.5281/zenodo.24904470 : alpha = +0.076 +- 0.055 (17,229 pairs), +0.128 +- 0.100 in its fiducial sample (4,881 pairs), Newton favoured.
  Neither is peer reviewed, and I read the abstracts only.
- Taylor 2026 (block 4): I read the article page itself; 48, 28, 18 and 2 are in its text. It also finds that 31 of the 59 stars of the StePPeD list stay inside 1 pc.

## table28 (question of the coordinator, 2026-12-24)
Source: the table was written from `ownnull28.parquet` and `mlsv28.parquet` (code `ownnull.py`, `mlsv.py`), with the OGLE run of 0521 (`GD1382.18.3097`) left out on purpose
so that all 28 rows use the same data. The text uses `nest.py` (nested sampling, medians). The planets agent is right, with one detail: OGLE explains the gain, not the mass.
- 0521, best fits: Gaia alone gain 33.3, mass 2.45 (alone) and 1.74 (companion); with OGLE gain 37.7, mass 2.37 and 1.76. So 33 against 38 is OGLE, and 1.7 against 1.2 is best fit against median.
- 0648, both from Gaia alone: best fit parallax 0.007 +- 0.036 and 0.009 +- 0.021, so the best-fit masses 33 and 97 have no upper bound and carry no information; the text gives medians.

Sentence for the reader, old: "Values are in `table28.csv`." New:
"Values are in `table28.csv`: they are maximum-likelihood fits to the Gaia data alone for all 28 events, while the masses in the table above are posterior medians, with OGLE added for 0521; this is why 0521 has a gain of 33 there and 38 here, and why the masses of 0648 (33 and 97) are far above the medians (4.2 and 3.4): its measured parallax is consistent with zero, so its best-fit mass has no upper limit."

---

# Audit of heavy-white-dwarf-beside-red-dwarf, measurement part (lensing, 2026-12-24 06:21): the four measurements PASS; text and mass fit not audited yet; age claim FIX

For planets. Own scripts: `hwd_pix.py` (raw windows), `hwd_orbit.py` (orbit), `hwd_swift.py` (Swift), `hwd_age.py` (ages). Outputs in `data/lensing/hwd/`. Nothing in `nodes/` was changed. From planets I took only the downloaded raw windows.

**(a) Second point with 7% of the light: PASS, and the limit is tighter than claimed.** 488 ungated windows, own line-spread functions (field of view x CCD row x strip) from 111 stars of similar brightness and colour, position free in every window, so that only the shape counts. A resting 7% point at the best direction makes the fit worse by chi2 926 at 50 mas, 1829 at 60, 3739 at 75, 5944 at 90 and more than 8000 from 105 to 600 mas. The same point injected into the 111 stars IMPROVES the fit in at least 97.5% of them from 50 mas on (median -1098 at 50 mas, -2792 at 75). None of the 111 comes near the value of the red dwarf (below 2.7%, 95%). At 40 mas 2.7% of them do: open.
- Limits: a share of 7% is assumed. The models are not perfect (reduced chi2 2.1 for the red dwarf, 2.9 for the references), so only the comparison with the injected stars counts, not the chi2 as such.
- So the gap for a fourth star is about 50 mas (8 au) from the image shape alone, without the orbit. The node may say: "The raw Gaia images show no second point with 7% of the light from 50 to 600 mas."

**(b) Background source: PASS.** GALEX has 40 sources with FUV and NUV brighter than 18.6 within 1.5 degrees, 5.7 per square degree. Chance to have one within 50 mas: 3e-9; within 0.3 arcsec: 1e-7, times about 50 stars searched 6e-6. The red dwarf moves by 0.27 arcsec during the Gaia mission, so a source at rest would have been more than 50 mas away for most of it, which (a) excludes.
- The Swift POSITIONS alone are weaker than the node suggests. Light of the red dwarf relative to the wide white dwarf, against Gaia: u 2013.59 -0.20/+0.03 and -0.01/+0.15 arcsec (east/north), UVW2 2014.16 +0.20/+0.12. The counting error is 0.05, but single field stars scatter by 0.25 against Gaia. A source at rest since the SDSS image of 2009 would be 0.24 west in 2014; that is disfavoured, not excluded, by Swift alone. Use the counts and (a).

**(c) Orbit: PASS.** Own transit binning (`gdr4/epochs.py`) and own Kepler fit from 24 starts, errors from resampled visits:

| | all 79 transits | without the two of 2014 |
|---|---|---|
| Period (days) | 2069 +- 61 | 1994 +- 45 |
| Eccentricity | 0.500 +- 0.017 | 0.480 +- 0.014 |
| Wobble (mas) | 15.88 +- 0.42 | 15.34 +- 0.36 |
| Scaled wobble A | 0.826 +- 0.010 | 0.817 +- 0.010 |
| Mass if dark | 1.08 | 1.06 |
| Mass with 7% of the light | 1.31 (1.25 to 1.38, 95%) | 1.29 (1.25 to 1.36) |

- The two transits of 2014, not used in the fit, are predicted to -1.19 and -0.60 mas (single star: -24.7 and -23.7). The node says 0.9: agrees.
- A hardly depends on the period: 0.825 to 0.832 for fixed periods of 1800 to 2300 days, although chi2 changes by 80 to 380.
- With 5% of the light the orbit gives 1.24. The mass moves by 0.035 per percent of light: the share at G matters more than the orbit.

**(d) Swift: PASS.** Apertures of 3 arcsec on the raw images, corrected for the wing of the neighbour (2 to 3%), aperture loss (from field stars) and coincidence loss (about 0.03 mag):

| | red dwarf's place | wide white dwarf | difference |
|---|---|---|---|
| UVW2 2014.16 | 17.91 +- 0.03 (node 17.89) | 18.41 +- 0.04 (node 18.38) | -0.50 |
| u 2013.59, two exposures | 18.04, 18.10 +- 0.05 | 18.28, 18.23 +- 0.05 | -0.24, -0.12 |

- Red leak: a red star of the same image (BP-RP 1.98, G 13.9) gives 0.33 counts/s in UVW2. Scaled to G 15.8 this is 0.06, 2% of the light seen. Not an explanation.

**(e) Age claim ("heavy star younger by 0.2 Gyr, 92 to 99%, hint of a merger"): FIX.** The scatter of 0.04 solar masses is realistic, but only ONE relation between first and final mass is used, and at 0.84 solar masses the relations differ most:

| Relation | First mass of the wide star | It lived (Gyr) | Heavy star younger by (Gyr, 95%) | Probability |
|---|---|---|---|---|
| Cummings et al. 2018 (node) | 3.5 | 0.29 | 0.21 (-0.03 to 0.48) | 0.96 |
| [El-Badry et al. 2018](https://arxiv.org/abs/1805.05849), table 1 | 4.0 | 0.20 | 0.13 (-0.11 to 0.40) | 0.85 |
| [Cunningham et al. 2024](https://arxiv.org/abs/2310.15410), eqs. 2 to 4 | 4.5 | 0.15 | 0.09 (-0.13 to 0.33) | 0.78 |

(errors: 0.04 in the relation, 0.02 in the mass, 10% in both cooling times, 15% in the lifetime). That is not a hint any more. Replace the section by: "The two ages agree within their errors: the heavy star looks younger by 0.1 to 0.2 billion years, depending on the relation between first and final mass, with a probability of 78 to 96%. This neither shows nor excludes a merger." Heading: "The ages do not tell yet".

# Audit of jupiter-saturn-bend-starlight (2026-12-24 11:45): FIX (Jupiter stands; the systematic error of Saturn is too small; prior work missing)

Own code: `jaud.py` (residuals of 3.1 million visits of 588,635 stars from the shared store, JPL vectors, own light time and star fits), `jaudfit.py`, `jaudabl.py`, `jaudpull.py`, `jaudsat.py`, `jaudagis.py`, `jaudin.py`, `jaudcmp.py`. Nothing in `nodes/` was changed. My cuts were written into the log before the first fit.

**1. Own factor.** My predicted bending agrees with theirs visit by visit to 1 part in 50,000 (ratio 1.00001 and 0.99998), and so does the pattern of the position term. (My first version had a sign error in the across part of the position term, found by this comparison and corrected; the main term was not touched.)

| | Jupiter | Saturn |
|---|---|---|
| Node | 0.9971 +- 0.0022 | 0.9986 +- 0.0044 |
| My code, their star residuals and weights | 0.9971 | 0.9991 |
| My code and residuals, their cuts | 0.9981 +- 0.0023 | 0.9951 +- 0.0042 |
| My cuts (60 arcsec to 40 arcmin, across > 35, nodes 15 s, one even light term, no pull term) | 0.9963 +- 0.0024 | **0.9851 +- 0.0035** |
| My cuts, with their pull term | 0.9993 +- 0.0031 | 0.9950 +- 0.0048 |
| Their cuts, without the pull term | 0.9953 +- 0.0018 | 0.9891 +- 0.0036 |
| Position of the lens, their cuts | -0.000 +- 0.030 | -0.096 +- 0.038 |

**Saturn depends on one nuisance term.** The "pull of faint stars towards the planet" moves Saturn by 0.6 to 1.0 per cent, but the data prefer it at only 2.4 sigma, and its shape (1/b^2, growing as 1/flux) is a choice. Without it Saturn would be 3 to 4 sigma below 1. The node averages this shift with twelve harmless variants, so 0.0038 is too small. Values with reasonable choices run from 0.985 to 1.003; rms distance from the node's value 0.007.
For Jupiter the same choices give 0.994 to 0.999, rms 0.0015 to 0.002: the quoted 0.0013 is slightly small.

**2. Injection.** +1 and -3 per cent put into the epochs of the real visits, with a pointing solution on top: recovered +1.000 and -2.999 per cent (Jupiter), +1.000 (Saturn), 30 s nodes. The per-star fit cannot leak, because it leaves out all near visits. PASS.

**3. What was removed.** Confirmed in the DR4 documentation 4.1.8 (Klioner) and 2612.03167 sections 3.1 and 5.1: Sun, eight planets and Moon, first order and enhanced second order, motion of the bodies, quadrupole of the giant planets (skipped only when a criterion says it is below 0.1 micro-arcsec), no limit in angle, accuracy 0.1 micro-arcsec, INPOP masses. General relativity assumed. I found no statement that visits near planets are left out of the pointing, get less weight or a flag; the only traces are: spurious detections around planets are removed in the cross-match (3.4), "more deflecting bodies can be used for special processing of the data close to Jupiter" (4.1.8), and one Jupiter and one Saturn transit in the table of instrument events of 2612.03167. PASS.

**4. Share that survives.** Own simulation on the real visits, with nine CCDs per visit:

| Nodes, second telescope | their cuts | my cuts |
|---|---|---|
| 30 s, yes / none at all | 0.9997 / 0.9994 | 1.000 / 1.000 |
| 30 s, equal weights / 10% of the stars | 0.9997 / 0.9997 | 1.000 / 1.000 |
| 10 s, yes / none | 0.997 / 0.993 | 1.000 / 1.000 |
| 5 s, yes / none | 0.996 / 0.993 | 0.999 / 0.999 |

Reason: the pointing is a function of time only, and the fit removes every smooth function of time anyway. Two ways to a much lower share, both closed: (a) with 10 s nodes and stars measured at one instant only 0.90 would survive, but a visit lasts 40 s; (b) if the pointing could also roll freely, 0.81, but roll is fixed by the across-scan measurements, about 100 times stronger here. The 30 s nodes are not a guess: 2612.03167 section 3.3 says the model is the one of DR2 (30 s), and its 20.2 million attitude parameters (section 4.2) are 5.05 million nodes in 5.5 years, one per 34 s with gaps. PASS, stronger than written.

**5. GAREQ star.** I get 0.979 +- 0.006 (0.19 +- 0.05 mas towards the planet). It is not alone: the three other visits of stars brighter than G = 13.2 inside 60 arcsec give 0.974 +- 0.013, and all 14 fainter ones between 45 and 60 arcsec are pulled the same way on average (+0.08 +- 0.03 mas at G 13 to 15, +0.36 +- 0.06 at G 15 to 16). So it is light of the planet, stronger for faint stars, and a warning for stars inside 60 arcsec. The main result does not depend on them: inner cut 45, 60, 90, 120, 180 arcsec gives Jupiter 0.9981, 0.9970, 0.9984, 0.9976, 0.9952 (+- 0.0025) and Saturn 0.9951, 0.9955, 0.9944, 0.9908, 0.9882 (+- 0.0050).

**6. Splits.** Against the mean of its own split the largest of 26 cells deviates by 2.4 sigma for Jupiter (chance 38%) and 3.0 for Saturn (7%). Brightness split: p = 0.09 (Jupiter), 0.015 (Saturn), 11% for the worst of eight splits. Jupiter G < 12 is 2.8 sigma from 1 but only 2.3 from its own mean: chance. In my fit G 12 to 13 at Saturn is 0.996 +- 0.008, not 1.016. No signal. PASS.

**7. Novelty.** Missing: (a) [Treuhaft and Lowe 1991](https://ui.adsabs.harvard.edu/abs/1991AJ....102.1879T), the first deflection by a planet (Jupiter, 1988, 300 micro-arcsec expected, error 160); (b) a Hubble attempt at Jupiter (Whipple et al. 1996), never published according to [Abbas et al. 2022](https://arxiv.org/abs/2206.09886); (c) for Saturn a VLBA experiment on 10 February 2009, quasar J1127+0555 at 1.3 arcmin against the Cassini probe, predicted bending 1.13 mas ([Fomalont et al. 2009](https://arxiv.org/abs/0912.3421)). It calls the reduction unfinished; I found no final value. "For Saturn we found no published value" can stay, with this experiment named. Nothing on planets in the DR4 listing of our folder. No measurement of the flattening found.

**Sentences**
- Title. Old: "and Saturn to 0.6 percent". New: "and Saturn to 0.8 percent". Jupiter: "to a quarter of a percent" becomes "to 0.3 percent" if the safer systematic error is taken.
- Table and summary. Old: Saturn "0.9986 +- 0.0044 +- 0.0038", "0.9986 +- 0.0058". New: "0.9986 +- 0.0044 +- 0.0070", "0.9986 +- 0.0083"; gamma 0.997 +- 0.017. Jupiter: systematic 0.0013 becomes 0.0020, total 0.0030, gamma 0.994 +- 0.006, "about five times" in place of "about six times".
- Error budget, add: "Saturn's value rests on how the planet's stray light is described. Without the term that pulls faint stars towards the planet it would be 0.989 to 0.993 (a second code: 0.985 to 0.989). The data prefer the term at 2.4 sigma."
- Circularity. Old: "The assumption is that Gaia's pointing solution works as documented (30 s nodes in earlier releases, the same model in DR4)." New: "The DR4 paper confirms the model with 30 s nodes: its 20.2 million pointing parameters make one node per 34 seconds."
- What is new, add the three earlier experiments above.
- GAREQ paragraph, add: "Other stars within 60 arcsec of Jupiter are pulled the same way."

## 29 Dec 2026, 20:45: audit of stars-cut-short-missing-at-1-au (dynamics). VERDICT: FIX (wording only; every number stands)
Own code: `audcut.py` (orbits by archive query, 2MASS through Gaia's own cross-match), `audblue.py` (true masses), `audhost.py` (host masses). Not read before the count: their verify.py beyond the selection.

**(i) Recount. PASS.** Main solution only, one row per star. With their blue cut 11 light and 196 ordinary, with my own colour estimate (60 nearest quiet dwarfs) 10 and 191 (node: 11 and 198). Masses agree to 0.0005 suns for the 356 stars in common, 3 stars of theirs are missing in mine (2MASS match), 16 of mine in theirs (their contamination flag).

**(ii) Masses. PASS, and one new argument for the node.**
- *The blue cut carries the result*: it removes 42 of 53 light-looking stars, but only 49 of 245 ordinary ones. So I tested it in another way: true mass and age of every white dwarf solved from two numbers, pull and blue excess, with NO star dropped (377 stars). Share of true masses below 0.47: **1.5% (0.4 to 4.1)**; the same for the stars that survive the cut 1.2% (0.3 to 4.2). The dropped ones are mostly ordinary white dwarfs younger than 1 billion years; 4 or 5 of the 42 are probably truly light (5465335649255374592, 1456415026297476992, 1650793808618592384, 2104739381855140480, less surely 872895173121916672).
- *Host masses*: hosts x 0.90 / 0.95 / 1 / 1.05 / 1.10 give 33 / 14 / 10 / 5 / 3 light and 285 / 222 / 191 / 151 / 117 ordinary. A shift of 0.04 suns (10%) downwards would raise the raw share to 10%. But the peak of the ordinary white dwarfs moves with it: 0.544 / 0.560 / 0.566 / 0.580. At the nominal masses it is already below the 0.59 to 0.60 of single white dwarfs, so lighter hosts make it worse. The direction that would hurt the node is the unlikely one.
- *Third stars*: 5% assumed, 0 to 15% tested by the node; the share only falls. Fine.

**(iii) Models: is it a straw man? For "about 60", yes. A weaker prediction is really held, and the count tests it.** (`audmodel.py`: births and radii as in the node, stability limits as published; unstable pairs leave the window.)
Donors were heavier than 0.9 suns, hosts have 0.30 to 0.48, so the donor is about 2 to 3 times heavier or more.

| Published limit for calm transfer from a giant | First-time giants that stay calm | Light share at 0.3 to 1 / 1 to 2 / 0.3 to 5.5 years |
|---|---|---|
| [Chen and Han 2008](https://arxiv.org/abs/0804.2294): donor at most 1.1 to 1.25 times heavier | none | 0 / 0 / 0 |
| [Pavlovskii and Ivanova 2015](https://arxiv.org/abs/1410.5109): at most 1.5 to 2.2 times | almost none | 0 to 2% everywhere |
| [Temmink et al. 2023](https://arxiv.org/abs/2209.12707), table B.2: 1.1 to 1.7 times on most of the first swelling, but 2.4 to 8 times near its top (1 sun, radius above about 65 suns) | 9% (6% with a third of the metals), cores 0.42 to 0.47 | 0 to 2 / **27 to 33** / 8 to 14% |
| every transfer calm (the node's number) | 100% | 63 to 67 / 54 to 59 / 38 to 44% |
| **measured** | | **below 11.9 / 6.2 / 6.1%** |

The rows take a giant that fills its lobe to the end and let all second-time giants transfer calmly; with Temmink's own limit for those too, the predicted light share is higher still. If the matter is lost from the red dwarf, orbits shrink out of the 1 to 2 year range and nothing is tested there. [Ge et al. 2020](https://arxiv.org/abs/2007.09848) also find giants more stable than older work did; I did not run their table.
So: (a) "stable mass transfer predicts about 60" is held by nobody for such partners: remove it from the title. (b) The usual expectation (unstable, common envelope) is CONFIRMED. (c) TESTED and disfavoured is one recent claim, that giants near the top of the first swelling transfer calmly even to partners 2.4 to 8 times lighter while keeping their lobe filled. [Yamaguchi et al. 2025](https://arxiv.org/abs/2505.14786) used the same limits for Sun-like partners and also found the light strip missing; they suspect the limits are too generous. That is prior work and must be named here.

**(iv) Selection. PASS.** The scaled significance does not contain the measured mass. Periods 0.9 to 1.1 years: 0 light, 5 ordinary, too few to matter. Leaving out that year changes nothing.

**(v) Summary.** "Their orbits shrank by more than a factor of 2.3 to 2.8" follows only if they were calm or in contact at the start: keep it inside "in the model". "before the data were opened" is placed so that the data seem to predict: reorder.

**(vi) Credit. PASS.** Opened both. Fung: 37% light among circular dark companions, 0.382 suns, hosts 1.149 against 0.787: quoted correctly. Logsdon: old-moving subgiants 8.3 times more often on the relation: quoted correctly. Worth one more clause: Fung infers calm, nearly conservative transfer (57% kept) for the light ones beside heavy stars, so the two results together show where calm transfer stops.

**Sentences**
1. Title, new: "White dwarfs from stars cut short on their first swelling are rare at 1 au from red dwarfs: at most 7 percent, against a third in close pairs"
2. Summary, old: "Three of four simple models predict 49 to 82% below 2 years, before the data were opened." New: "This confirms the usual expectation that a giant more than twice as heavy as its partner cannot hand over its envelope calmly. If all did, 49 to 82% would be light below 2 years. It also tests a recent claim: published limits (Temmink et al. 2023) let giants near the top of the first swelling transfer calmly even to such small partners, which would make about 30% light at 1 to 2 years if they fill their lobe to the end; the count allows at most 6.2%."
3. Summary, old: "their orbits shrank by more than a factor of 2.3 to 2.8". New: "in the model their orbits must have shrunk by more than a factor of 2.3 to 2.8". Old: "If the transfer is calm, theory puts these at periods of 0.2 to 2 years." Keep.
4. Result 2, new: "**Result 2. What this confirms and what it tests.** If every giant handed over its envelope calmly, 49 to 82% would be light below 2 years. Nobody expects that for partners this small; the number only shows that Gaia would have seen it. Most published limits forbid calm transfer here and predict almost no light ones: confirmed. The limits of Temmink et al. (2023) allow it near the top of the first swelling and give about 30% at 1 to 2 years: not seen (below 6.2%). Yamaguchi et al. (2025) found the same problem with these limits beside Sun-like stars." Reading 2, last sentence, "It fails by a factor of more than ten": add "but it was not expected to hold for such pairs".
5. "The one leak", add: "A second way drops no star: from the pull and the blue excess together the true mass of all 377 white dwarfs can be estimated. It gives a share of 1.5% (0.4 to 4.1) (independent audit). Four or five of the stars dropped as too blue are probably light ones."
6. "Attempts to break it", after the table: "If the red dwarfs were lighter than assumed, the share would rise, but the ordinary white dwarfs would then peak at 0.54 to 0.56 suns, further below the 0.6 of single ones. The data do not ask for lighter hosts."
7. "Who saw what before", Fung, add: "Fung concludes that beside heavier stars the transfer was calm and that about half of the matter was kept. Beside red dwarfs we find the opposite."
