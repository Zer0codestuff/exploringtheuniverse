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
