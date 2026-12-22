# programs/planets log

Goal: planets at the astrometric noise floor from raw Gaia DR4 epochs. Newest entries at the bottom of each section.

## State of jobs (check before restarting)
- `src/cdn.py out/ids_25pc.csv 5` -> `data/planets/raw/<source_id>.parquet` (log `out/cdn25.log`). Resumable: skips files on disk.
- `src/n60.py` -> `out/n60.parquet`, all G < 17.5 stars within 60 pc (log `out/n60.log`). Slices are cached by `gdr4/tap.py`.
- Start long jobs with `setsid nohup bin/capped ... &`.

## Code (`src/`)
- `tables.py`: DPAC candidate, NSS and 10 pc tables -> `out/*.parquet`. `out/nea.csv`: NASA Exoplanet Archive within 100 pc.
- `findex.py` -> `out/findex.parquet`: source_id range of each row group in the 12,435 golden files.
- `cdn.py`: raw epochs of chosen G < 16 stars by page-level range reads (DataFusion). About 3 sources/s, against 12 s per source for DataLink.
- `build.py ids.csv out.parquet`: raw -> one row per transit, with fov, CCD row, AC position, colour factor, window class, gate.
- `pl.py`: exact motion, batched circular periodogram, Kepler fit, companion mass. `calib.py`: colour-dependent offset calibration.

## 2026-12-21
- Archive: synchronous TAP takes 20 to 50 s per query; async queries on gaia_source abort unless sliced by source_id. DataLink is
  very slow for 40 to 50 source chunks. Use the CDN for G < 16 and DataLink only for fainter stars.
- Prior art. DPAC 10 pc paper (2612.03619, Table A.8) lists 18 stars with circular signals: Proxima, eps Eri, TZ Ari, GJ 876 (IL Aqr),
  L 143-23, AD Leo, GJ 832, G 254-29, LP 368-128, G 258-33, L 499-56, GJ 849, V374 Peg, EGGR 41, GJ 3512, L 35-12, PM J20502-3424, LP 655-48.
  Four long-period: L 100-115, LP 666-9, AP Col, UPM J0815-2344. DPAC (2612.15775) lists 14 white dwarf candidates, including
  van Maanen 2, Stein 2051 B, EGGR 199. OpenOrbit fits a telescope-offset template only when it is significant (|Z| >= 4).
- Positive controls, raw transits, no calibration, blind circular period then local Kepler fit:
  GJ 876 b P = 60.82 d, 2.27 M_J, residual rms 61 uas (delta chi2 438 with 50 uas jitter).
  TZ Ari b P = 774 d, 0.41 M_J, rms 79 uas (delta chi2 1368).
  GJ 832 b: detected, but P (2206 d) is not constrained by a 5.5 yr baseline (published 3600 to 3800 d).
  GJ 3512: long-period signal detected (blind 2406 d); a free Kepler fit runs away to an unphysical period. Needs a period prior or RV.
- Exact motion matters. Including perspective acceleration, parallax change and the proper motion x parallax cross term lowers the
  Proxima single-star chi2 from 1039 to 268 (175 transits, 50 uas jitter). Blind peak then 2093 d with delta chi2 57, consistent with the
  published tentative Proxima c. Not a new result. The free eccentric fit hits e = 0.95 and must not be quoted.
- Noise floor for the 299 stars within 10 pc with at least 25 transits: jitter beyond formal errors has median 78 uas with a
  9-parameter model (this includes unresolved binaries); the 60 quietest stars have 0 to 50 uas. Formal transit error 30 to 55 uas.
- Colour-dependent telescope offset (field 0 minus field 1, pairs within 0.3 d, 7804 pairs, 203 stars): near zero for bp_rp < 2.1, up to
  about +200 uas in 2019 for bp_rp > 2.6, with jumps at the 2015-06-03 and 2016-08-22 decontaminations and the 2018-12-03 refocus.
  Same effect as OpenOrbit Appendix C. The aim is a calibration tested on held-out stars and with injections before any claim.
- `src/calib_cv10.py`: first calibration with 170 red stars within 10 pc, two-fold held-out test. Median single-star rms of held-out stars
  81 -> 62 uas and 86 -> 70 uas; 92% and 94% of held-out stars improve.
- DEAD END `src/attcorr.py`: residuals of different stars on the same scan (5 fields, 2070 stars with 8 < G < 13) share only 4 to 5 uas rms at
  separations of 0 to 80 s. Local reference stars cannot lower the noise. Total rms is 44 to 54 uas against 30 to 37 uas formal.
- `src/rv.py`, `src/rvall.py`: public RV series from DACE (`data/planets/rv/<source_id>.parquet` for the 10 pc sample). CDS/VizieR is down tonight.
- `src/mkcat.py` -> `out/cat.parquet`: photometry, RV, mass from an M_G relation fitted to the 10 pc table (scatter 0.03 dex).
- CALIBRATION (`src/calib.py`, `src/folds.py` -> `out/calib.npz`). Offsets c(fov, t) on 0.05 yr knots with breaks at the instrument events, times
  (1, colour, colour^2, AC position, AC x colour, AC^2, AC rate, AC rate^2), per magnitude class (5.5, 9.6, 11, 13, 16.2), 5 folds by source.
  Star parameters are projected out. Every star is corrected with coefficients from which it was excluded.
  Held-out robust per-transit scatter, median (1902 stars): G < 10.8: 64 -> 45 uas (formal 34); 11 to 13: 65 -> 38 (formal 28); G > 13: 90 -> 63 (formal 52).
  Remaining grouped systematics (`src/resid.py`): 8 to 13 uas per (day, fov), 5 uas with AC column or AC rate, below 2 uas with scan angle or parallax factor.
- INJECTION TEST (`src/inject.py`, 350 quiet held-out red stars, threshold S > 20, right period). Completeness without -> with calibration:
  G 6 to 11: 0.09 -> 0.46 at 70 uas, 0.47 -> 0.74 at 100 uas. G 11 to 13: 0.14 -> 0.57 and 0.48 -> 0.88. G 13 to 16: 0.03 -> 0.17 and 0.12 -> 0.39.
  Wrong-period detections stay near 1 to 2% in both cases.
- 10 pc blind search (`src/blind.py`, `src/show.py`, `out/b10.parquet`): recovers the published signals; no new single star passes log10 FAP < -4.
- 25 pc epochs complete: 5035 raw files, 4542 with at least 8 transits, `out/tr25f.parquet`. Blind search of 3204 stars with at least 22 transits:
  `out/b25f.parquet` (with published solutions and GJ names joined: `out/b25k.parquet`). 1907 red dwarfs with a good fit: log10 FAP below -3 is expected for about 2 by chance;
  28 between -6 and -3 are seen, plus the strong ones. Unpublished low-amplitude long-period signals: GJ 10149 (1740 d, 70 uas, about 40 M_E, 14.6 pc),
  GJ 3893, GJ 431, GJ 10861 (1549 d), GJ 3959, GJ 3560. None is proven alone. Signals with P > 2000 d are nearly degenerate with acceleration (column S_acc).
- `out/names.parquet`: CNS5 names, 2MASS K, CARMENES file. VizieR works through vizier.cfa.harvard.edu (large tables get truncated). IRSA TAP works.
- `src/joint.py`: joint astrometry + RV Kepler fit with variable projection. Controls: TZ Ari b P 772.4 d, K 19.0 m/s, i 148 deg, 132 M_E; GJ 849 b P 1768 d.

## 2026-12-21 (late)
- GAP FOUND AND CLOSED: 1186 stars of the 25 pc sample (Galactic plane) had epochs but no catalogue row and were silently skipped by the blind search.
  `src/catfill.py` + `mkcat.py` add them; `out/b25m.parquet` is their search (100% held out from the calibration). `src/merge25.py` -> `out/b25k.parquet` (4353 stars searched).
- `src/names.py` rewritten: CARMENES files matched by truncated J2000 names after proper-motion propagation (319 of 345).
- `src/rvset.py` -> `out/rvset.parquet`: nightly CARMENES DR1 + HARPS RVBank v2 (GitHub 3fon3fonov/HARPS_RVBank), 789 stars.
- `src/hg.py` -> `out/hg.parquet`: Hipparcos-Gaia mean proper motions (HGCA) rotated to the DR4 frame. Quiet stars: scatter/error 0.88 to 1.05 in every
  magnitude bin, spin (0.017, 0.055, -0.016) mas/yr. Used in `Star.aug` and `Joint` as two pseudo-observations with orbital displacement at both epochs.
- `src/rvtest.py`: independent RV test. The orbit comes from astrometry only; its predicted RV curve is compared with velocities, null = permuted nights.
  Controls: GJ 463 amplitude 1.00 +- 0.09 of the prediction (p 2e-4), GJ 849 1.13 +- 0.15 (2e-4), TZ Ari 1.07 +- 0.15 (2e-4), GJ 1148 1.15 +- 0.50 (0.12).
- GJ 362 b (1071195187567668480, 11.9 pc): RV test p = 0.0014, amplitude 0.83 +- 0.25. Joint: P 1698 +143 -105 d, m 67.5 +- 7 M_E, a 2.06 au, K 6.1 +- 0.9 m/s,
  i 114 +- 9. Matched control GJ 360 (89 arcsec away, same transits) is quiet. dLW correlates weakly with the curve (p 0.03): must be reported.
- GJ 10840 b (2910909931633597312 = HIP 28035, 14.0 pc): epochs + HG give P 2850 +- 340 d, m 290 +27 -19 M_E (0.91 M_J), e 0.10, a about 3.1 au. HG pull 0.4 sigma.
  The OpenOrbit code (`data/planets/oo/run.py`, gaiamock 1.1.0) finds the same non-linear signal but P 5788 +- 21285 d, so it fails their a0/sigma > 5 cut.
- KILLED: GJ 3634 "c". Joint HARPS + Gaia gives a neat 1 to 2 M_J orbit, but Keck imaging (arXiv 1806.08799) shows a close pair of low-mass stars at 1.8 arcsec and Gaia DR4
  still sees a G = 17.6 source 1.9 arcsec south after more than 1 arcsec of proper motion: bound, and enough to cause the drift.

## 2026-12-22
- **GJ 371 b** (Gaia DR4 3847128380281953664 = HIP 48411, K dwarf, 20.5 pc). Blind astrometric S 35.4, log10 FAP -7 per star, 389 d, same orbit in both fields of view, both halves,
  without early data, without calibration. Not in any DPAC orbit table, NASA archive (checked 2026-12-21), 29 DR4 papers or Flywheel. 11 public HIRES nights (Butler+2017, no signal flagged there):
  astrometry-only orbit predicts them with amplitude 0.99 +- 0.33; velocity-only circular fit has its global best (100 to 3000 d) at 403.5 d, chi2 427 -> 8.8, 1e-4 of log P as good.
  Joint: P about 402 d, about 2.0 M_J, K 36 m/s, rms 47.5 uas and 2.5 m/s. Weak points: only 6 RV clusters; scan-angle harmonics absorb half of S; period near 1 yr.
- RV tests now have a second, stricter null (slide the RV series by a random phase): GJ 371 p 0.15, GJ 362 p 0.19, TZ Ari 0.045 (floor of the method). So phase agreement alone is weak evidence;
  detections rest on the astrometry, velocities support period and amplitude.
- `src/injhg.py planet 60` (out/injhg_planet.parquet): P 1500 to 4500 d, 250 to 500 uas planets injected in real quiet stars with HG. m_fit/m median 1.02, truth in the 68% interval 67% (m), 62% (P); 95%: 97% and 88%. P biased 6% high.
- `src/rvsky.py` -> `out/rvsky.parquet`: 2033 stars within 60 pc with public RVs (HARPS RVBank v2, HIRES, California Legacy Survey, CARMENES). BUG FIXED: ids were rounded through float NaN.
  Epochs for 568 more stars (`out/trrv.parquet`). `src/rvblind.py` -> `out/rvblind_k.parquet`: joint astrometry + RV periodogram for 1343 stars. `src/rvfit.py` -> joint Kepler fits.
- BUG FIXED in `Star.pg`: Hipparcos-Gaia rows were zeroed in the periodogram (only affected runs after 2026-12-21 23:20; b25 tables were made without HG).
- Lesson: check a background log seconds after launch.
- **HD 9986 b** (Gaia DR4 2585856120791459584 = HIP 7585, G2-G5 V solar twin, 25.4 pc). The California Legacy Survey (Rosenthal+2021, table 7) lists P 3103 d, K 13.19 m/s as a FALSE POSITIVE, cause A (activity).
  160 RV nights (CLS + HARPS): P 3089 +- 37 d, e 0.17, K 13.6 +- 0.6. `src/rv2ast.py`: orbit fixed by RVs, only cos i and Omega free: epochs + HG chi2 78.5 -> 48.5 (60 field transits), i 118, about 1.1 M_J, 4.2 au.
  Activity: RV and S index correlate (rho 0.72) but S amplitude at the period is only 0.004 (solar scaling about 5 m/s peak to peak against 27 observed) and activity cannot move the photocentre by 160 uas.
  Null rate: 0 of 229 velocity-quiet G/K controls of the same magnitude have an acceleration gain >= 20.7 (1 of 229 above 15) (`src/accctl.py`).
  Killer test for the main alternative (`src/hd9986_alt.py`): DR4 lists a G 16.7 two-parameter source 2.3 arcsec away; a bound 0.1 Msun star there would give 48 uas/yr2, the size observed. But a constant
  acceleration over 26 yr gives chi2 68.7 (tension with HG 19.2 for 2 dof) and the residual RV slope is 0.22 +- 0.12 m/s/yr (5.7 expected). Excluded.
  Caveat: Gaia covers 65% of the period; the phase alone is not tested (43% of wrong phases fit as well once orientation is refitted).
- `src/rv2all.py` -> `out/rv2all.parquet`: same test for 97 stars with strong P > 250 d velocity signals. Recovers 25 known giants (47 UMa d, HD 219134 f, GJ 649 b, ...). Of 35 without a published planet,
  only GJ 371 (gain 80.5) and HD 9986 (30.0) are planet-mass and pass. Negative cases (activity cycles) mostly give gain below 10.

### Node packages and final posteriors (2026-12-22, later)
- Packages: `nodes/hd9986-jupiter-not-activity/`, `nodes/gj371-b-giant-planet/`, `nodes/two-planets-nearby-m-dwarfs/` (node.json, content.md, verify.py, data/, figures). `verify.py` is the same file in all three,
  imports nothing from this project; `--raw` also checks the table against DataLink epochs (works for HD 9986 and GJ 371). Built by `src/mknode.py` from `src/final.py` outputs (`out/final_<tag>.json`).
- Final (68%): HD 9986 b P 3112 +41-39 d, e 0.17, i 116, m 1.065 +0.092-0.077 M_J, a 4.20. GJ 371 b P 402.7 +-1.6 d, e 0.16, i 32, m 2.03 +-0.18 M_J, a 0.940, K 38.6.
  GJ 10840 b P 2814 +340-330 d, i 34, m 0.93 +0.09-0.07 M_J, a 3.13 (epochs alone, `src/nohg.py`: P 3280 +870-550, m 1.02 +0.20-0.12, chain only 10 autocorrelation times). GJ 362 b P 1686 +160-84 d, i 117, m 67.7 +7.8-7.0 M_E, a 2.09.
- `src/hdnull.py`: HD 9986's velocity orbit fitted to 226 quiet controls (free cos i, Omega): median gain -16.7, 89% negative, max 18.7; HD 9986 29.7. (The exported table first contained HD 9986 itself; removed.)
- The OpenOrbit public code finds GJ 371 at P 389.6 +- 6.3 d, chi2 194.8 -> 47.7, but a0/sigma 2.2 fails their cut of 5, so it is not in their catalogue. It drops HD 9986 at triage (below_triage, chi2/dof 1.28).
- Chains are shorter than 50 autocorrelation times (HD 9986 50, GJ 371 22, GJ 10840 14, GJ 362 12): intervals good to roughly 10%, not better.

### Resumed 2026-12-22 03:55 after usage reset. Plan from coordinator: (1) harden 4 planets: long chains, DR4 RESIDUAL_IMAGE, luminous-binary probability, novelty; (2) lead 1952802469918554368 (7 pc);
### (3) whole 25 pc sample again with HG, white dwarfs, ultracool dwarfs, completeness and occurrence of cold Jupiters around M dwarfs.
- WHITE DWARFS: `out/bwd.parquet`, 450 white dwarfs with G < 16.6 (blind.py on trwd.parquet, 200 permutations). 14 clear astrometric binaries; no planet-mass signal survives a free acceleration except stellar ones.
  470826482637310848 (Stein 2051 B, S 30) is pure acceleration (S_acc 5). Completeness still to compute.
- `src/epost.py` -> `out/epost.jsonl`: astrometry-only posterior for 41 unpublished 25 pc signals (DPAC gives acceleration only or nothing). GJ 11200: planet at 99% whatever the period, 1.09 (0.79 to 2.7) M_J.
- KILLED lead 1952802469918554368 (GJ 13136, M4, 7.05 pc) from the dynamics agent (`src/lead7b.py`). With the held-out colour/field calibration: acceleration (-3.0 +- 5.7, 10.7 +- 6.2) uas/yr2, delta chi2 3.0 for 2 dof,
  single star chi2 117.4 for 122 transits. Without it chi2 is 326 and the two fields of view give accelerations of different direction. CARMENES: 38 nights over 3.2 yr, rms 2.6 m/s, no trend. Colour systematic, not a companion.
