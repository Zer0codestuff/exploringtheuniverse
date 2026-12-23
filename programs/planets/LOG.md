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

### Coordinator review acted on (2026-12-22, 04:15)
- GJ 371 b is PUBLISHED as HD 85488 b (Binnenfeld 2026, arXiv:2612.26186, 34 HIRES epochs). My miss: searched GJ and HIP names only. The node becomes a blind Gaia detection + true mass. `src/novel.py` now uses HD, HIP, GJ, BD/CD, TYC, Karmn names.
- New velocity source: Teklu+2025 HIRES catalogue to March 2023 (J/A+A/702/A68 at vizier.cfa.harvard.edu, `data/planets/rv/teklu/`). `src/teklu.py` merges it into `out/rvsky.parquet` (old: rvsky_v1.parquet), +2083 nights, 858 stars within 60 pc.
  Velocities alone: GJ 371 P 402.6 +- 0.9 d, K 36.9 +- 1.7 (34 nights). HD 9986 from Teklu only: P 3033 +- 39 d, K 13.2 +- 0.6 (114 nights).
- `src/vperm.py`: visit-level sign-flip null (calibrated data, 2000 flips, Gumbel tail). log10 FAP per star: GJ 10840 -16.3, GJ 10366 -8.5, GJ 4067 -7.0, GJ 362 -6.0, GJ 11200 -5.5, GJ 11758 -4.5, GJ 371 -4.3, GJ 13305 -3.3, HD 9986 -2.3
  (HD 9986 was never a blind detection). Transit-level FAPs quoted before are too optimistic.
- HD 9986 speckle: Horch+2002 (AJ 124, 2245) Table 2 "suspected nonsingle", one night 2000.617, no separation given; 63 of 230 stars got that flag, and the authors expect few to be resolvable.
- HD 9986 activity: BCool (Bellotti+, arXiv:2412.09365) sees magnetic polarity and S-index evolution on 5 to 6 yr, not 8.5 yr.
- Twin alternative (`src/twin.py`): GJ 362 and GJ 10840 lie 0.60 and 0.68 mag above the median of equal-colour stars (scatter 0.45, 0.38), near the 0.75 of an equal twin. But a twin would be 221 and 284 mas wide; both show 0% multi-peak windows,
  and near-equal pairs at 0.15 to 0.36 arcsec with RUWE < 1.35 all show 48 to 92%. Residual images pending (`src/resrun.py`, slow DataLink, 4 images/min).
- Pair test at pixel level: `data/planets/pairs/` holds Marquart 2026 (arXiv:2612.32202, Zenodo 25374000: empirical LSF, code, catalogue of 193k pairs). `src/pairs.py` runs it on my hosts from DR4 epoch images, with injected companions -> `out/pairs.json`, `out/pairs_inj.parquet`.
- Whole-sample visit-level null: `out/vperm.parquet` (5218 stars). 25 pc sample again with Hipparcos-Gaia: `out/bhg.parquet` (1181 stars), no new planet-mass signal, only long-period stellar companions.
- Occurrence run: `src/occ.py 3` -> `out/occ_inj.parquet` (7350 injections in 2450 quiet M dwarfs), `src/occ2.py [Scut]`: S > 22 gives < 0.3 expected false alarms among 2816 usable M dwarfs, 36 detections with fitted P 100 to 2000 d and 0.3 to 13 M_J, effective completeness about 0.8.
- IMAGE TESTS PASSED (all four hosts). Residual images (`src/resana.py`, `out/resana.csv`): brightest residual equals a companion fainter than the host by 5.4 to 6.2 mag at 60 to 150 mas, 6.8 to 7.2 at 150 to 300, 8.2 and more beyond (contrast scale from 6 catalogued
  neighbours, uncertain by about 1 mag); ranks among 20 to 24 controls of the same G and colour are ordinary (GJ 371 is 1st of 25 in the innermost ring only).
- Epoch-image pair fits: HD 9986 and GJ 371 no pair (chi2 gain 0.10 and 0.08 per window, q = 1). GJ 362 (5.2) and GJ 10840 (4.6) formally prefer a 27 mas near-equal pair but q = 0.27, 0.33 (null), and this is the LSF colour limit: 275 random stars with BP-RP 2.3 to 2.7
  have median 3.7 (1.9 to 5.9), 25 mas, f 0.8. Real pairs above 50 mas give 20 to 340. The planets need a pair at 208 to 284 mas (58 for GJ 371) if they were twins: excluded.
- `src/tis.py`: independent sampler (Thiele-Innes integrated analytically). GJ 10840 P 2876 +321-361, m 0.928 +0.080-0.061 (MCMC 60k steps: 2873 +310-330, 0.925). GJ 371 with 34 Teklu nights: P 402.5 +-0.8, e 0.20 +-0.04, i 30.6 +-3, m 2.00 +-0.17, tau 40 of 40000.
- NEW LEAD GJ 11758 (6143501502007380608, 15.7 pc, 0.143 Msun): P 394 +-7 d, m 0.36 to 0.93 M_J, visit-level log FAP -4.6; DPAC has only JerkColour acceleration (signif 5.3). Period near a year: needs vetting.
- Nodes rewritten by `src/nodetext.py` (values read from out/final_*.json): `nodes/hd9986-jupiter-not-activity`, `nodes/hd85488-b-true-mass` (was gj371-b-giant-planet), `nodes/two-planets-nearby-m-dwarfs`. verify.py has the visit-level null; data/images.csv the image tests.
- POPULATION LEAD: `src/occ3.py`. Giants of 0.3 to 3 M_J with P 100 to 1400 d: 1.75% [1.26, 2.35] of M dwarfs with 0.08 to 0.2 Msun (10 of 947), 0.6% for 0.2 to 0.66. First pass, no vetoes. To do: rerun `src/occ.py` with the free-acceleration cut
  (S_acc), image and pair tests of all detections (`src/detimg.py`), twin contamination estimate, prior art.
- GJ 10366 dropped: pair fit q = 0.02 at 33 mas and RVS gof 11: probable close binary.
- `src/contam.py`: binaries with suppressed photocentre, normalised to the binaries seen in the same sample. For hosts below 0.2 Msun: 0.4 to 1.0 fakes expected at 0.3 to 3 M_J (10 found), 1.4 to 2.5 at 3 to 13 M_J (2 found: GJ 11062, GJ 773 B, both 0.5 to 0.6 mag overluminous, so probably twins).
  The late-type 0.3 to 3 M_J hosts have colour-magnitude offsets near 0 (twins: -0.75; scatter 0.15 to 0.35). DPAC computed occurrence for FGK only and warns of this contamination.
- Prior limits: "Mid-to-Late M Dwarfs Lack Jupiter Analogs" (arXiv:2305.19357): < 1.5% (95%) for m sin i > 1 M_J within the snow line, 0.1 to 0.3 Msun.
- Running: `src/occ.py 5` -> `out/occ_inj2.parquet` (with S_acc), `src/detimg.py` -> `out/detimg.parquet`, `out/detpairs.parquet`, tis.py for all box detections -> `out/tis.jsonl`.
- `src/occ4.py` (final occurrence, uses `out/occ_inj2.parquet`, 12,250 injections; writes out/occ4.csv, out/ratio.parquet). Uniform cuts on stars, detections and injections: S > 22, S_acc > 15 (removes GJ 4274), and per-transit CCD scatter
  ratio below the 95% point of singles with the same G and colour (`src/hamp2.py`, `src/chipair.py`: removes 40 of 40 known 44 to 120 mas red pairs with dG < 1.5; removes GJ 11062, 11045, 10267 B and also the real planet host GJ 83.1).
  0.3 to 3 M_J, P 100 to 1400 d, clean: hosts 0.075 to 0.2 Msun 8 of 901, completeness 0.60, 1.51% [1.04, 2.09]; 0.2 to 0.66: 6 of 1738, 0.56, 0.64% [0.42, 0.93]; ratio 2.4 (0.84 to 7.0 at 95%). 1 to 13 M_J: 0.47% [0.28, 0.74] and 0.49% [0.34, 0.68], completeness 0.97.
  All M dwarfs, 0.3 to 13: 1.10% [0.88, 1.36]. The rate does not fall toward the smallest stars. The rise is only 2 sigma: do not claim it.
- Most detections are DPAC candidates; not published as orbits: GJ 11758 and GJ 11580 (JerkColour accelerations). The new result is the rate with completeness, not the planets.
- Theory to compare: Burn+2021 (2105.04596): giants emerge only above 0.5 Msun, late M giants need reduced type I migration. Chachan & Fortney (2611.40732): maximum mass 5.5 M_J (M*)^0.97 (r/au)^0.37, 0.9 M_J at 0.15 Msun and 1 au.
  Sanchez+2026 (2612.07419): giants out to 5 au around 0.1 Msun in some disks. Observed limits: Pass+2023 (2305.19357). Transit rates: Bryant+2023 (2303.00659).
- `src/hamp.py`: DR4 ipd_gof_harmonic_amplitude is NULL for most hosts with NSS orbits, so it cannot vet them; hence the scatter ratio.
- NEXT: node `nodes/giants-around-smallest-stars/` from `src/popnode.py`; white dwarf completeness; then final report.
- NODE BUILT: `nodes/giants-around-smallest-stars/` (`src/popnode.py` data + figure, `src/poptext.py` text, own verify.py; orbitfit.py is a copy of the other nodes' verify.py). False alarms, visit null, stars below threshold: 1.7 expected above S 22 (0.79 below 0.2 Msun), dominated by stars with real sub-threshold signals; about 0.3 for quiet stars.
- WHITE DWARFS DONE: 950 searched (450 G < 16.6 `bwd.parquet`, 500 fainter within 40 pc `bwdf.parquet`), 888 quiet ones injected (`src/wdinj.py` -> `out/wd_inj.parquet`, `src/wdlim.py`). No planet-mass detection. Effective stars at 1 to 5 au: 352 for 1 to 13 M_J (95% limit 0.9%), 519 for 3 to 13 (0.6%), 131 for 1 to 3 (2.3%).
  Dark-companion orbits recovered: 643183348419998336 = LB 11146 (known double degenerate; DPAC lists it as a planet candidate), 371070026026145792 (129.8 d), 2813020961166816512 (247.5 d, 32 M_J if dark: double white dwarf with suppressed photocentre more likely).
- LESSON: DR4 catalogue velocities of white dwarfs are unreliable (+730, -613, -336 km/s) and put a fake perspective acceleration along the proper motion. They explain the signals of WD 1820+609, WD 1633+572 (true -99, catalogue +168.5) and others. HD 100623 B accelerates because of HD 100623 A (141 uas/yr2 expected, 104 seen).
- SIDE LEAD for the coordinator (`src/accpm.py`): perspective acceleration gives astrometric velocities from Gaia alone: Barnard -113.4 +- 1.6 (true -111.1), Kapteyn 245.8 +- 1.7 (244.5). White dwarfs: LAWD 37 +19 +- 6, van Maanen 2 -6 +- 7, Wolf 489 +128 +- 13 km/s: with spectroscopic velocities this is a model-free gravitational redshift.
- NEAREST STARS: `src/near.py` -> `out/near.csv`: 52 quiet stars within 6 pc, 90% detection masses. At 1 to 3 au: Proxima 6 M_E (biased low: its own S 17.6 signal helps), Barnard 48, CN Leo 51, Lalande 21185 39, HH And 39, Lacaille 9352 56, GJ 1061 59, Kapteyn 39. No new signal in any of them (S < 22).
- NEW LEAD (2026-12-22): DPAC (2612.15775 sect. 10.4, Table 2) lists 14 white dwarf companion candidates, 3 of planetary mass at long period (EGGR 199, Stein 2051 B, Gaia DR4 2055988582479610240) plus van Maanen 2. My search finds no orbit at van Maanen 2, LHS 1126, EGGR 199. Hypotheses: EGGR 199 = unmodelled perspective
  acceleration (mu 3.6 arcsec/yr, no velocity; my acceleration is 72 +- 9 along and -15 +- 9 across the motion); Stein 2051 B = orbital pull of Stein 2051 A. Testing all 14 with `src/wd14.py`.
- `src/wd14.py` -> `out/wd14.csv`: the four DPAC white dwarf candidates with P_exo > 0.5 all fail on raw epochs. EGGR 199: one parameter along the proper motion takes chi2 127.1 -> 64.2 (78 dof) = perspective acceleration, true velocity -159 +- 20 km/s (none published that I found), orbit then p 0.09.
  Stein 2051 B: constant acceleration 116.2 -> 37.8; after the perspective part it points within 7 deg of Stein 2051 A. van Maanen 2: catalogue acceleration 1.33 mas/yr2 along the motion is absent (7 +- 7 uas/yr2), 6.24 d orbit p 0.43. VVV J1411-5920: blind p 0.06. LHS 1126 blind p 0.23.
  Real signals: PG 0945+246 (LB 11146, double white dwarf), L 279-25, 2MASS J1840+3950, DR4 2055988, GALEX J1756-6120, MCT 0128-3846, LP 579-33. Next: node `nodes/no-planets-around-white-dwarfs/`.
- NODE BUILT: `nodes/no-planets-around-white-dwarfs/` (`src/wdnode.py`, `src/wdtext.py`, own verify.py, --raw tested). Stein 2051: B pulled 62 +- 8 toward A, A pulled 176 +- 10 toward B, mass ratio 2.87 +- 0.40 (Giovinazzi+2026, arXiv:2611.41878: 2.37 +0.41 -0.28). EGGR 199 velocity -159 +- 20 km/s: no published value found (MWDD, Zuckerman/Pauli tables, web).
- `src/persp.py`: among 430 fast nearby stars with catalogue accelerations, directions along the proper motion are no more common than chance, so missing perspective is not a general DR4 problem, only for rare fast stars without velocity.
- tis posteriors complete for all 24 box detections (`out/tis.jsonl`). GJ 11045 (DPAC planet candidate, 9.4 M_J) is probably an equal pair: residual image rank 1, CCD scatter ratio 1.53, pair fit q 0.01.
- STATE 2026-12-22, end of run: five node packages complete, all verify.py runs pass. `src/detimg.py` still finishing pair fits (not needed by any node). NOT DONE: dedicated ultracool-dwarf search and limits, habitable-zone limits for Sun-like stars, cross-archive RV search with the Teklu velocities (`src/rvblind.py`).
- Most valuable next step: velocities. One spectrum of EGGR 199 (line shift near -135 km/s expected); GJ 11758 and GJ 10840 (K about 12 m/s) in public archives or new data.

### Round 4 (2026-12-22): planets around brown dwarfs and ultracool dwarfs (coordinator order)
- Plan: (1) novelty; (2) sample M7+ L T within 40 pc with DR4 epochs; (3) noise/colour calibration refit on UCDs, held-out; (4) controls (DE0823-49, Dupuy & Liu binaries); (5) blind search, visit null, injections, planet vs equal binary; (6) rate, joint figure of giant frequency vs host mass. Second: white dwarf gravitational redshifts.
- Novelty (2026-12-22): no occurrence rate of planets around ultracool dwarfs from DR4 in arXiv or DR4 papers. Prior art: PALTA (Sahlmann+, arXiv:2610.09965): < 9% for > 5 M_J at 0.01 to 0.8 au (20 dwarfs), PALTA-1 b (0.54 to 0.77 M_J, 9 yr, DE1253-57), tight binaries 15 +11 -5 %. DPAC (2612.15775 sect. 10.5): 87 + 6 candidates with hosts below 0.1 Msun, 14 below 75 M_J; no rate; GJ 1001 BC shown to be a binary false positive.
- Sample: Gaia TAP is overloaded and full of spurious parallaxes, so `src/ucd_gcns.py` uses the EDR3 nearby star catalogue (GCNS, VizieR mirror; has JHK) + UltracoolSheet v2. Core: parallax > 25, M_G > 14.2 (about M7), G - RP > 1.3 or literature type M7+. Counts per equal-volume shell are flat to 40 pc for M_G < 17 (L3), falling beyond M_G 18.5.
  `out/ucd_sel.parquet` (sample), `out/ucd_ids.csv`; epochs by `src/pfetch.py`, then `src/build.py` -> `out/trucd.parquet`.
- STRONG CONFIRMATION for the white dwarf node (`src/rvused.py`, bulk AllSourceAstrometry column rv_used_in_astrometry): Gaia assumed 0 km/s for EGGR 199 and +263 km/s (an old wrong literature value) for van Maanen 2, whose epochs require -5 +- 5. Text and data/stars.csv updated.
- DataLink is slow today (30 to 70 s per request); ultracool epochs come in chunks of 8 with 10 threads.
- Ultracool pipeline: `src/ucdbase.py` (catalogue, host masses from M_Ks), `src/ucdcal.py` (telescope/colour calibration on ultracool dwarfs, 5 folds, 0.2 yr knots -> out/calib_ucd.npz, held-out test), `src/ucdblind.py search|inject n` (visit-level null, Kepler, acceleration and scan tests).
  First 176 stars (G < 16.7): held-out scatter 0.143 -> 0.125 mas at G 15 to 16. LP 655-48 recovered at 1116 d, 0.63 M_J (DPAC 1114 d, 0.49). After every download batch: build.py ucd_ids.csv trucd.parquet, ucdcal.py, ucdblind.py search 400, inject 5.
- White dwarf redshifts (second goal), quantified: Lindegren & Dravins 2021 give van Maanen 2 -12 +- 7 and LAWD 37 +28 +- 5 km/s; DR4 epochs alone give -5 +- 5 and +19 +- 6 (combined about -8 +- 4 and +25 +- 4). LAWD 37 has no usable lines (DQ), van Maanen 2's spectroscopic velocity (+15 to +54) is limited by pressure shifts.
  Every other white dwarf is worse than 12 km/s, against redshifts of 25 to 40. Gain over EDR3 is a factor 1.5, not a new regime: dropped.
- DataLink answers in about 40 s per source whatever the chunk size, so `pfetch.py ucd_ids.csv EPOCH_ASTROMETRY 24 1` (about 0.25 sources/s, 2 h). No bulk epoch file covers G > 16.
- Overluminosity test (`src/ucdlum.py` -> `out/ucd_lum.parquet`): single ultracool dwarfs scatter 0.16 mag (MAD) around the M_G versus G-J, G-K, G-W1 sequence; seven known near-equal pairs sit +0.62 to +1.22 mag above it (median 0.95). `over` > 0.5 marks twins.
- FGK end of the joint figure: `src/fgk_sel.py` -> `out/fgk_sel.parquet` (3128 main-sequence stars within 40 pc, GCNS; density constant to 40 pc), epochs with `cdn.py out/fgk_ids.csv 4` (golden sample, log out/fgk_fetch.log).
- The ultracool scripts now take `SMP=ucd|fgk` (ucdbase.py); `src/chain_smp.sh ucd|fgk nflips ninj` runs build, calibration, search, injections. `src/smpocc.py` gives the rates (S > 22, S_acc > 15, visit-null p < 1e-3, usable stars; ultracool also over < 0.45). `-v` lists box detections.
- FGK done (2026-12-22): 3022 stars within 40 pc searched, 2706 usable. P 100 to 1400 d, 1 to 13 M_J: 24 found, completeness 0.64, 1.41% [1.14, 1.71]; 0.85 to 1.1 Msun 2.02% [1.48, 2.68] (11), 0.66 to 0.85 1.37% [1.03, 1.78] (13). Expected false alarms 0.6 at any period.
  Validation (`src/fgkmatch.py`): 11 of 26 box detections are published velocity planets, recovered blind with the right period (16 Cyg Bb, HD 20782 b, HD 23079 b, HD 50554 b, HD 29021 b, HD 111232 b, HD 128311 c, GJ 3021 b, HD 81040 b, HD 114386 b, HD 181433 c); most others have DR4 orbits of the same period.
- `src/twinmc.py`: near-equal ultracool binaries with P 100 to 1400 d look like dark 1 to 13 M_J planets in 5 to 37% of cases (q distribution flat to q^4.9), always with total light > 0.45 mag above the single sequence; the over < 0.45 cut leaves 15 to 26% of them.
- FIRST ULTRACOOL RESULT (1154 of 1614 core stars; the rest still downloading): DE0823-49 b recovered blind at 248.35 d, 27.7 M_J (published 246 d, about 28 M_J); LP 655-48 b 1122 d, 0.63 M_J; LHS 102 BC 716 d. 23 box detections (P 100 to 1400 d, 0.2 to 40 M_J dark-companion mass).
  KEY FINDING: about 20 of the 23 hosts are overluminous by 0.5 to 1.1 mag (equal pairs or young), against 14% of the sample. Every signal between 1 and 13 M_J is overluminous: twin brown dwarfs, not planets. The same holds for 12 of 20 DPAC candidates (ExoProba) in the sample (`src/ucddpac.py`).
  Twin flag: `src/ucdlum.py` then `src/ucdlum2.py` (colour-space regression over_nn, spectral type over_spt; needed for L and T dwarfs) then `src/ucddpac.py` writes `twin` and `tested` to out/ucd_lum.parquet. All known pairs with dK < 0.8 are flagged, those with dK > 2 are not.
  Clean dark companions: 4206320171755704320 (19.7 pc, 611 d, 19.8 M_J) and WISEA J0659+1717 (889 d, 28 M_J): vet next.
- DPAC HOST TEST (`src/nssmass.py` -> out/dpac_masses.parquet; `src/dpac93.py` -> out/dpac93.csv): DPAC candidate hosts with M1 <= 0.1 Msun (93, as in the paper; 13 below 0.0716 Msun). For the 13 brown dwarf hosts DPAC used a fixed mass 0.05 +- 0.025 and a flat probability 0.5 or less: no twin test was made. My test against the 40 pc single sequence:
  11 of 13 are brighter than 0.45 mag above it (one of them J0700+3157, a known resolved pair, 0.48), against 5.3% of the sample. All 93: 57 of 78 with 2MASS. Offsets peak at 0.65 to 0.95 (twins); above 1.1 the hosts are pre-main-sequence stars 70 to 290 pc away.
  Caveat: youth also makes a dwarf overluminous (DE0823-49 is a juvenile binary, Sahlmann+2015). Decisive test: one infrared spectrum at quadrature; twins with P about 2 yr split by about 10 km/s.
- FULL ULTRACOOL RESULT (1603 core stars searched, 1513 usable, 1283 not flagged as twin): 29 dark-companion signals at 100 to 1400 d and 0.2 to 40 M_J; 25 hosts overluminous, including all 7 with 1 to 13.3 M_J. Clean: LP 655-48 b (0.63 M_J), 4206320171755704320 (19.8), WISEA J0659+1717 (28), 1867314345651278848 (36, 157.5 d).
  Rate 1 to 13 M_J: 0 found, 421 effective stars, < 0.71% (Poisson 95%, 3/N); 3 to 13: 682, < 0.44%. `src/twinpred.py`: a binary population with q^4 to q^6 put through the survey predicts 0 / about 7 / about 18 signals at 0.2-1 / 1-13.3 / 13.3-40 M_J; observed overluminous 0 / 7 / 18. Pair fraction 3.3% at 100 to 1400 d.
  Control: 25 of 26 FGK signal hosts found by the same code lie on the single sequence (offset < 0.3 mag).
- NEXT: node `nodes/gaia-brown-dwarf-planets-are-twins/` (src/ucdnode.py, ucdtext.py, verify.py): signals versus overluminosity, DPAC 13 brown dwarf hosts, joint giant frequency from 0.03 to 1.1 Msun.
- NODE BUILT: `nodes/gaia-brown-dwarf-planets-are-twins/` (`src/ucdnode.py` tables, `src/ucdfig.py` figures, content.md and verify.py edited by hand; verify.py passes, raw check done: 86 of 86 transits). Joint trend 0.03 to 1.12 Msun: rate ~ M^1.0 (0.5 to 1.6) for 1 to 13 M_J, M^1.4 (0.7 to 2.4) for 3 to 13.
  verify.py's own twin model: q^4 predicts 0 / 6.9 / 18.0, observed 0 / 7 / 18. If J2314+6939 (flagged by spectral type only) is single: 0.28%, limit 1.13%.
- STATE: no job of mine running. Not done: posteriors for the four clean companions, spectra or archive search for double lines in the twins, periods above 1400 d around ultracool dwarfs.
- Most valuable next step: one near-infrared high-resolution spectrum of 2MASS J0835+0548 or Gaia DR4 183740006593245568 near quadrature (twin: about 10 km/s split; planet: none).
- 2026-12-22 later: coordinator review of the twin node received (5 corrections: J2314 disputed, twin model tuned, 9 of 11 in twin range, title). Task 0 of round 5 done: giants-around-smallest-stars rescoped, GJ 12531 caveat with rates. Now J2314+6939 vetting (src/j2314.py), then round 5.
- COORDINATOR CORRECTIONS APPLIED to `gaia-brown-dwarf-planets-are-twins`: title "mostly too bright to be single"; six of seven (chance 4e-5), 9 + 2 of 13; conservative limits 1.13% (1 to 13 M_J) and 0.69% (3 to 13), 0.71% and 0.44% if J2314 is a pair; pair model described as scaled to the total, split tested for q^0 to q^15; p = 0.019 (0.003) against stars above 0.66 Msun. New j2314.py in the node. verify.py passes.
- J2314+6939 VERDICT: undecided, probably a pair. Photometry in nine bands equals a median L5 (single), but the published NIR type is L8, for which it is 0.95 to 1.6 mag too bright (more than equal twins). L6.5 + L9 blends fit a little better (5.7 against 11.3), not decisive (33% of singles gain as much). No imaging or public spectrum found. 12.4 +- 2.2 M_J if dark.
- ROUND 5 STARTED: tilts of outer companions of transiting planets and eclipsing binaries.

### 2026-12-22 ROUND 5 novelty search
- (a) tilt of cold giants outside transiting planets: ALREADY PUBLISHED. 2612.10883 (21 systems, epochs + RV: only hot singles tilted), 2612.07913 (13 super-Earth
  systems, sigma 15 deg), 2609.01377 (19 systems, HGCA), 2612.15481 (occurrence, 290 K dwarfs). A repeat adds nothing. DROPPED unless hot Jupiters offer more hosts.
- (b) tertiary stars: 2612.32025 (Dec 19; 1668 DR4 catalogue orbits of eclipsing binaries, 100 to 1600 d, edge-on excess +11.5 points, ZTF + TESS timing);
  DPAC 2612.06171 (730 two-Keplerian solutions; Gaia-14 circumbinary ~20 M_J). 2611.22454 gives a method paper for the tilt distribution.
- OPEN: substellar companions of eclipsing binaries from raw epochs, incl. tilted ones; tilt against companion mass; occurrence rate. ALL EFFORT GOES THERE.
- Key vetting idea: eclipse timing (light-travel time) measures the true motion of the binary, astrometry the motion of the light. A dark companion must give both
  the same size; a luminous tertiary that hides its photocentre motion cannot. Light travel 1 s = 0.002 au.
- Data: bulk tables in data/planets/eb/ (src/ebbulk.py: VariEclipsingBinary 2.39 M, NssTwoBodyOrbit 5.90 M, MultipleOrbits); near.parquet = 1.55 M DR4 stars with
  plx > 3.33, G < 15 (src/ebmatch.py); TESS EB (Prsa 2022) and VSX lists (src/ebext.py). src/ebsel.py merges them: 6693 eclipsing binaries within 300 pc, 6642 matched controls.
- DR4 catalogue: 16280 astrometric orbits (P > 80 d) of Gaia eclipsing binaries, 71 with dark-companion mass < 80 M_J, 320 below 150 (src/dpaceb.py -> out/dpaceb.csv).
- src/etv.py: eclipse timing per half sector from TESS (SPOC, TESS-SPOC, QLP; 2018 to 2026). First tests: Gaia 1569635556837246976 (P 233 d, "71 M_J" if dark) shows +-60 s
  at 233 d, i.e. a companion of >= 0.24 Msun: luminous tertiary. The timing test separates impostors cleanly.
- Pipeline: SMP=eb / SMP=ebc in ucdbase.py (total mass from colour and excess light), ebblind.py (inner orbit wobble in the null model when P_in > 0.8 d). Calibration trained on controls only.
- 08:40 to 09:05: epochs of 13262 stars fetched (EBs + controls). TIMING WORKS: src/etvsum.py compares the TESS timing amplitude at the Gaia period with the dark-companion
  prediction. Confirmed dark: Gaia 1651602052744098560 (P 1020 d, 81 M_J, i 127.8 deg, A 33.1 +- 2.1 s against 33.4 predicted, inner P 0.79 d); consistent: 165794950334184320
  (100 M_J, i 99.7), 3163099931534214656 (125 M_J, i 105), 6073040192709709056 (105 M_J, i 88). Most others are luminous tertiaries (ratio 2 to 30).
- 09:12 POPULATION SIGNAL (src/ebctl.py controls = 1.68 M non-eclipsing DR4 orbits, 10 matched per system on P, significance, size, parallax). 8239 DR4 outer orbits of
  eclipsing binaries: the edge-on share (|i-90| < 15 deg) falls smoothly with the period ratio P_out/P_in: 0.77 (10 to 30), 0.82, 0.73, 0.58 (100 to 200), 0.44, 0.37, 0.33, 0.31, 0.29
  (3200 to 1e4); controls 0.23 to 0.25 everywhere. At fixed ratio the share barely depends on P_in. Explains why 2612.32025 found that no single alignment model fits.
  TO DO: inner-orbit aliases can fake edge-on outer orbits for long P_in (ratio < 10 is unstable, so those 34 are false): refit raw epochs with inner terms; timing check.
- src/tiltmix.py deconvolves the tilt (unknown node, inner inclination spread, Gaia error, control-measured bias): share of tertiaries within 10 deg = 0.71 +- 0.08 (ratio 10 to 30),
  0.69 +- 0.05 (30 to 100), 0.47 +- 0.04 (100 to 200), 0.35 +- 0.03 (200 to 400), 0.13 (400 to 3200), 0.00 +- 0.03 (> 3200). Tilts of 60 to 90 deg are depleted at every ratio.
  src/tiltreg.py: aligned share depends on P_out (slope -3.3 per dex), P_in (+2.1), total mass (-5) and weakly on companion mass.
- Prior claims to cite: Doos 2026 (Zenodo 25047082, abstract read through DataCite; Zenodo refuses this address): edge-on excess above 3 Msun companions, 64 systems; 2612.32025: pooled excess;
  DPAC 2612.06171: ratio below 30 more aligned. None gives the trend with period ratio or a deconvolved tilt distribution of eclipsing triples.
- 10:30 BLIND SEARCH of 6178 EBs done (out/eb_b.parquet; S > 22, S_acc > 15, visit null < 1e-3: 1049 orbits, 39 below 85 M_J if dark and P 60 to 2500 d, out/eb_low.csv). Note: `inc` is in degrees.
  Best: **Gaia 4653000064764423040 = TIC 140659978** (G 11.3, 192 pc, genuine detached eccentric EB, P_in 9.4401 d, eclipses 33% and 20%, 42 TESS sectors): 15 M_J if dark, P 950 d, e 0.62,
  i 90.1 deg, S 29.9 (15.7 and 15.2 in the two telescopes), no DR4 catalogue orbit. src/ecl.py times single eclipses (15 s each, spot noise up to 60 s): a stellar tertiary would give > 200 s.
  5333509423470972416 (7.6 M_J, i 40): eclipse only 1.4% and changing depth: probably a blended EB, not the host's. 6242107594575190016 (7.4 M_J, i 140): "eclipses" of 0.3% (EPIC 204115932), nature unknown.
- 11:30 **TIC 140659978: TIMING CONFIRMS IT INDEPENDENTLY.** Sinusoid scan of the primary-eclipse times, 50 to 4000 d, peaks at 980 d (Gaia 950). src/nbody.py + src/nbfit.py: three-body fit of
  196 eclipse times, no astrometry used, 40 random starts: best chi2 252 (constant periods 597): m 17.4 M_J, P 1060 d, e 0.71, periastron BTJD 2772. Gaia alone: 15 M_J, 950 d, e 0.62.
  Most of the signal is the companion pulling on the binary (about 170 s peak to peak at 16 M_J on the joint orbit; an earlier "96 s" here was wrong), light travel is only 10 s. TO DO: convergence, spot noise null, astrometric posterior, joint fit, images.
- 12:20 JOINT FIT (src/nbjoint.py, three-body timing + raw epochs, 75 starts): chi2 287.9 = timing 251.4 (timing alone 252.1; constant periods 597; 196 times) + astrometry 36.5
  (alone 34.9; no orbit 111; 71 transits). One orbit: 16.0 M_J, P 948.8 d, e 0.656, i 88.5, node offset 11 deg. Astrometry alone (src/astpost.py): 12.7 +2.9 -2.1 M_J, P 973 +- 44, i 91.4 +- 8.5.
- WHICH STAR ECLIPSES: a brighter star (G 9.35, TIC 140659980, 159 pc, unrelated) lies 21 arcsec away inside the TESS aperture. Gaia epoch photometry resolves them: the target is 0.400 mag fainter
  at phase 0.001 and 0.246 at 0.473, the neighbour is constant at the same epochs. So TIC 140659978 IS the binary. 2503.20900 (152 TESS binaries) lists "TIC 140659980", a 37 s signal, and
  dismisses it as apsidal motion or activity: same eclipses, wrong star, no companion claimed. Comparison objects: KIC 9028474 b (2611.41553, 10.5 M_J, tilt 2.5 deg), BEBOP-4 b (2510.25329, m sin i 20.9), Gaia-14.
- TILT TREND SURVIVES raw-epoch refit of 7923 orbits (src/tiltfit.py, own calibration, inner orbit in the model): edge-on share 0.75 (ratio 10 to 30), 0.84, 0.71, 0.59, 0.44, 0.38, 0.33, 0.31, 0.29.
  98% of orbits keep their period and S > 22. The 34 with ratio 2 to 10 are unstable as triples: there the eclipse period must be wrong (the astrometric binary itself eclipses). Must bound the
  same failure at ratio 10 to 200 with TESS periods (list out/tilt_low.csv). TIC 140659978 residual image clean (below all 9 comparison stars at 60 to 300 mas).
- Running: nbmcmc.py joint 6000 2 (posterior), nbnull.py 40 3 (random phase offsets between the two data sets).
- 11:05 New limits from the coordinator: at most 3 processes per agent in total, MEM default 4G, never above 7G. Orders for the tilt node: close the "same binary" loophole, compare with non-eclipsing
  controls processed identically, check prior work on compact triples.
- LOOPHOLE IS REAL at ratio < 100: where DR4 spectroscopic orbits sit at the OUTER period, 23 of 23 are edge-on (same binary, wrong eclipse period). With inner periods confirmed by DR4 velocities
  the trend remains but is shallower: 0.89 (n 9, ratio 30 to 60), 0.48 +- 0.10 (60 to 100), 0.54 +- 0.06, 0.41 +- 0.04 (200 to 400), 0.31 +- 0.03, 0.22 +- 0.04 (800 to 1600), 0.25 +- 0.06.
  Do NOT quote the 0.75 to 0.84 values. src/pincheck.py tests Gaia's eclipse period in TESS for 555 stars with ratio 2 to 200, G < 13.6.
- LOOPHOLE CLOSED (out/pincheck.csv; period confirmed when the TESS fold explains > 12% of the variance and 1.4 times the best of 40 random periods): edge-on share with TESS-confirmed inner period
  0.77 +- 0.12 (13 systems, ratio 10 to 30), 0.85 +- 0.07 (40), 0.71 +- 0.05 (84, 60 to 100), 0.55 +- 0.03 (219, 100 to 200). At ratio 2 to 10: 0 of 17 confirmed, as expected.
- TIC 140659978 phase null (nbnull.py): 1 of 40 random offsets in periastron time and orientation fits as well as the real data (median penalty 17): moderate evidence only.
  Spot noise: red noise of 49 s and 49 d without companion is a decent fit; nbgp.py measures the likelihood gain of the companion and its false-alarm rate. Do not claim confirmation before that.
- PRIOR WORK on triple alignment (must cite): Tokovinin 2026 (2601.05006, 278 resolved triples + 371 with eclipsing inner pairs): alignment grows with smaller outer separation, smaller separation
  ratio, lower primary mass; only 22% of eclipsing ones aligned within 20 deg, more for P_out < 1000 d. Borkovits 2016 (62 Kepler triples, peak near 40 deg). So the DIRECTION of the trend is known;
  new here: 20 times more systems, P_in down to 0.2 d, ratio 10 to 1e4, a deconvolved tilt distribution, and separation of the P_in, P_out and mass effects.
- 11:55 nbgp.py: with correlated spot noise fitted in both cases the companion improves the TIMING-ONLY log likelihood by 29.9 (m 18.0 M_J, P 1053 d, e 0.70). False-alarm simulation (40 noise-only sets) running. Control ids for the tilt test: out/tiltctl_ids.csv (6000, data/planets/eb/tiltctl.parquet).
- 12:35 **TIC 140659978 CONFIRMED.** Timing-only false alarms: 40 spot-noise-only simulations gain at most 8.5 in ln L (median 3.9), the data gain 29.9. Joint posterior (nbmcmc.py joint, 6000 x 64,
  tau 350): m 15.1 +2.4 -1.9 M_J (95% 11.3 to 20.1), P 951 +12 -9 d, e 0.685 +- 0.03, a 2.27 au, periastron 0.71 au, i 90 +- 9 deg, mutual tilt 15 +- 8 deg (< 29 at 95%), stars 1.70 +- 0.15 Msun (prior).
  Next periastron (timing step) BTJD about 4778. Predicted velocity amplitude of the binary about 300 m/s. Running: timing-only posterior; 6000 control orbits (ctlcdn.log).
- 12:15 NODE `nodes/circumbinary-companion-tic-140659978` written (content.md, node.json, verify.py, raw.py; figure from src/cbfig.py waits for out/nbmcmc_timing.npz). IMPORTANT honesty point: WITHOUT the
  calibration the raw epochs give S 16.4 and a 1.4% chance over all periods; limited to the TESS period range (930 to 1100 d) 0 of 2000 visit flips reach the raw signal. Both are in the node.
- tiltfit.py takes TF=ctl for the matched non-eclipsing orbits. After ctlcdn.log ends: `TF=ctl tiltfit.py build`, `TF=ctl tiltfit.py run`, then compare edge-on shares per ratio bin with out/tiltfit.parquet.
- 12:30 PRIOR WORK, more (DataCite and arXiv, 2026-12-22): Zenodo 25456684 (5247 DR4 eclipsing binaries timed in TESS; 153 validated tertiaries; edge-on within 5.7 deg 16% against 9% in controls, up to 32% for
  ratio < 300); 25366162 = 2612.32025 v4 (1668 systems: 35.8% against 24.3%, grows with eclipse depth; its first "coplanar population" claim was withdrawn); 25488115 (492 triples with 3-D tilts from
  phase-locked inner wobbles: 88% within a core of sigma 18 deg); 2611.22454 (Bayesian tilt method). The pooled edge-on excess and a cut in period ratio are therefore PUBLIC. Still ours: the trend over three
  decades of ratio, deconvolved, with confirmed inner periods, and the separate P_in, P_out, mass effects. Must answer the "deeper eclipses" selection worry.
- TIC 140659978: no DataCite, arXiv or web record; not in the 27 apsidal-precession candidates (2512.07934). 2503.20900 lists "TIC 140659980": 407 d, 0.62 min, FAP 2.8%, 121 M_J, dismissed. In the node.
  Related: HD 97841 (Zenodo 24764960, 25161714): 11.4 M_J candidate, tilt 5 deg.
- 12:50 CORRECTION to the tilt deconvolution (src/tiltdepth.py): the edge-on excess depends on eclipse depth exactly as alignment predicts: deep eclipses (> 0.4 mag) concentrate it within 10 deg of edge-on, depth 0.2 to 0.4
  spreads it to 25 deg, shallow ones at large ratio push it to 30 to 50 deg. tiltmix.py ignored depth, so its "0.00 aligned beyond ratio 3200" is NOT trustworthy. New: src/tiltgeo.py infers the inner inclination of
  every binary from its depth and period (simulated discs) before deconvolving. This also explains the depth trend that 2612.32025 / Zenodo 25366162 leaves open as a possible selection effect.
- 13:10 tiltgeo.py (depth-aware deconvolution; own refits, inner periods confirmed below ratio 200, catalogue controls until the own ones are ready): share of tertiaries tilted by less than 20 deg (isotropic 0.06):
  0.77 (ratio 10-100), 0.54 (100-200), 0.37 (200-400), 0.31 (400-800), 0.29 (800-1600), 0.22 (1600-3200), 0.12 (> 3200). Eclipse depth of the inner binary PREDICTS the outer inclination: matched beats shuffled
  inner inclinations within every ratio bin (sum of delta lnL about 135), a test that Gaia's inclination bias cannot fake. tiltinj.py = recovery test. Sensitivity runs: third light 0 to 0.7, radii x0.85 to 1.15.
- 12:50 IDENTICAL CONTROLS DONE (out/tiltfitctl.parquet, 5732 orbits, 97% keep their period, edge-on share 0.246). NODE IN PREPARATION: nodes/triple-star-alignment (data from src/tiltpack.py; verify.py passes in 3 min).
  Aligned share (tilt < 20 deg beyond random): 0.84, 0.61, 0.39, 0.35, 0.31, 0.27, 0.13 for ratio 10-100, 100-200, 200-400, 400-800, 800-1600, 1600-3200, > 3200; controls 0.02 to 0.08. Law per dex: P_out -2.7, P_in +1.5,
  M_in -3.5; outer eccentricity weak; companion mass flat. Matched over shuffled eclipse depths: lnL +144. Residual depth term +0.9 +- 0.2: the disc model is not perfect. Running: TESS check of inner periods above ratio 200.
- 14:00 ROUND 5 DONE. Two nodes complete, verify.py --raw passes for both, nothing published or committed, no job running.
  (1) nodes/circumbinary-companion-tic-140659978: joint 15.1 +2.4 -1.9 M_J; Gaia alone 9 to 19, TESS alone 9.7 to 91 M_J (95%, nbmcmc_timing.npz). The three-body model() returns MODEL MINUS OBSERVED (a plot had the wrong sign; fits were right).
  (2) nodes/triple-star-alignment: aligned share against period ratio with identical controls. TESS confirms 130 of 147 random bright inner periods above ratio 200 (out/pinhigh.csv). tag_ids empty: the coordinator should choose.
  Superseded: every tilt number from tiltmix.py and tiltreg.py (they ignored eclipse depth).
- NEXT: velocities of TIC 140659978 (predicted amplitude 0.30 km/s, periastron BTJD 4779 = 2028-01-08); double-lined orbit for the masses. Gaia 1651602052744098560 (81 M_J, tilted by at least about 38 deg, timing agrees) is the
  best lead for a tilted companion at the hydrogen limit. Occurrence of circumbinary substellar companions needs ebblind.py inject.

## Round 6 (2026-12-22): planets of halo, accreted and metal-poor stars; second goal: Gaia 1651602052744098560 and the brown dwarf desert around binaries
- Orders: write the cuts before looking at any orbit; thick-disc and matched thin-disc controls processed identically; blind search, visit null, injections, occurrence of 1-13 and 13-80 M_J against [Fe/H] and birth place.
- First: tags, two sentences in the TIC 140659978 node, audit of tap_async results cut at exactly 50,000 rows.
- AUDIT of 50,000-row cuts: none of my finished nodes used a cut query (all my tap_async query hashes checked; ultracool sample is from the VizieR nearby-star catalogue; near.parquet was pulled in 48 slices, all below the limit). Nothing to redo.
- BUG FIXED (found by the coordinator) in src/ecl.py: the template was recentred each iteration, so the absolute time of an eclipse type was lost. TIC 140659978 secondaries were 627 s early, primaries 10 s. Zero point now = symmetry
  axis of the template; agrees with the coordinator's independent times to 2 and 3 s. etv.py (which calls ecl.mid) only used relative times: unaffected.
- PRIOR WORK, halo planets: no DR4 epoch occurrence paper (arXiv, DataCite, 2026-12-22). 2605.19000 (transits in the halo), 2612.33023 (DR4 rate against stellar mass), flywheel 36ae61bd (Gaia DR4 4808236061335548544 "10 M_J" on a
  Gaia-Enceladus orbit, equal-mass twin not excluded; 5 halo brown dwarfs) and a set of 5 halo brown dwarf candidates (LP 994-82 and others): all from catalogue orbits, no completeness, no rate. So the blind rate is open; vet these.
- TIC 140659978 refit with absolute eclipse times: chi2 285.4 (was 287.9), m 14.3 M_J, P 950.5 d, e 0.68, ecosw_in -0.0414 (was -0.0428), tilt 3 to 9 deg in the best minima: nothing moves outside the old 68% ranges. New posterior running
  (out/nbmcmc_joint.log, 2 processes; old chain kept as nbmcmc_joint_rel.npz).
- CUTS FOR THE HALO PROJECT, WRITTEN BEFORE ANY ORBIT WAS LOOKED AT (2026-12-22):
  Pool: DR4 parallax > 4 mas, parallax/error > 20, 6 < G < 16, no white dwarfs (drop M_G > 9.5 + 3.2 (BP-RP)), no giants (drop M_G < 3.5 with BP-RP > 0.95), at least 30 transits.
  Velocity: relative to the LSR (Sun 11.1, 12.24, 7.25 km/s). With a DR4 radial velocity (error < 10 km/s, at least 5 transits) the total velocity, else the tangential part alone (a lower limit). A radial velocity that alone
  makes the star fast (tangential < 150 km/s) needs error < 3 km/s and G < 14.5, because faint red stars have spurious ones.
  HALO = v > 200 km/s, or v > 150 and (retrograde or eccentricity > 0.8). THICK = 90 to 150 km/s. THIN = below 50 km/s. 50 to 90 and 150 to 200 unclassified except above.
  ACCRETED flag (needs total velocity, halo only): Gaia-Enceladus = |Lz| < 500 kpc km/s and ecc > 0.8; retrograde (Sequoia-like) = Lz < -500 (retrograde); Helmi = Lz 1000 to 1700 prograde and Lperp 1600 to 3200. HALO IN SITU / heated disc = other
  halo stars with [Fe/H] > -1 or prograde Lz > 500. Chemistry only confirms: accreted stars with [Fe/H] > -0.6 are removed from the accreted class.
  Metallicity: GSP-Spec calibrated (good flags) > published surveys (GALAH, APOGEE, LAMOST) > XP (Andrae+2023) > gaia_source.mh. Bins: < -1.5, -1.5 to -1, -1 to -0.5, > -0.5.
  Controls: one THICK and one THIN star per halo star, nearest in (G / 0.25, log distance / 0.05, transits / 8, BP-RP / 0.3), without replacement. Same code for all.
  Detection: S > 22, S_acc > 15, visit-null p < 1e-3 (as for the other samples), P 60 to 2500 d; look-elsewhere: list false-alarm rate times number of stars. Mass classes with the dark-companion mass: 1 to 13, 13 to 80 M_J.
- SAMPLE (src/halopool.py, src/halosel.py -> data/planets/halo/sel.parquet, out/halo_ids.csv): pool 1,462,537 stars; HALO 4041 (3869 with total velocity), THICK 4041, THIN 4041 (matched, median distance 0.4 to 0.5 units),
  plus 462 slower stars with XP metallicity < -1 (class mpoor). CHANGE to the written cuts, before any orbit was seen: gaia_source.mh is worthless for metal-poor stars (of 16,494 with mh < -1 only 462 have XP [M/H] < -1),
  so it is not used for metallicity at all. Halo median G 14.2, 177 pc, M_G 8.2 (half are M and late K subdwarfs).
- GAIA 1651602052744098560 (P_in 0.79 d, src/lttjoint.py): the eclipse times carry a large curvature (a slow period change or a fourth body, about 200 s over 5.4 yr) ON TOP of the 33 s signal; my round 5 text did not say so.
  With curvature removed timing alone peaks at 968 d (chi2 1806 to 420). Joint (Gaia raw epochs + timing, correlated noise): P 973 +- 10 d, e 0.43, i 131 (115 to 156), 81 (65 to 101) M_J if dark,
  timing amplitude / dark prediction 1.02 +0.36 -0.19. With a linear trend only, the amplitude is not constrained (0.09 to 1.6): the result needs the curvature term.

### Round 6: Gaia 1651602052744098560, light curve and third light (2026-12-22)
- Own Roche model (`src/roche.py`, `src/roche_l3.py`; ellc could not be built, no Fortran compiler) on the folded TESS curve. Inner inclination 74.9 to 84.5 deg
  over all starts and all assumed third-light fractions 0 to 0.4 (chi2 453, 338, 272, 268, 204 for 0, 0.1, 0.2, 0.3, 0.4; none is a formally good fit, gravity darkening
  sits at its bounds, so the preference for 40% foreign light is not trusted). No catalogued neighbour can supply it (next star within 43 arcsec has G 16.9).
- Outer inclination (joint fit) 130.6, lower 0.135% point 109.0. Mirror of the lowest inner inclination is 105.1. So the tilt is nonzero at 3 sigma, by as little as
  4 deg in the worst case; the central minimum tilt is about 35 to 49 deg.
- If the foreign light is a wide unresolved star, the Gaia orbit is diluted and the companion is heavier than 81 M_J by 1/(1-l3), k would be 1/(1-l3); the measured
  k 1.02 (+0.35 -0.19) prefers none but allows 0.4 (k = 1.67). The parabola in the eclipse times also hints at a fourth, wide body.
- Gaia raw epochs alone: 5-parameter chi2 290, with acceleration 287, orbit 89 (n = 77, S 40). The parabola does not show in the astrometry.
- Triple node: model-free rank test (idea and first run by the coordinator, `coordinator_review/tilt_rank.py`) added to content.md and verify.py; verify passes. All seven bins p < 0.02, controls all p > 0.15.
- Halo project host data: `src/halomet.py` -> `data/planets/halo/host.parquet`. Metallicity GSP-Spec calibrated (4731 stars), else XP (5243), else none (2393, mostly halo stars too cool/faint). LAMOST in the archive has no
  metallicity column: dropped. GSP-Spec minus XP: median 0.00, scatter 0.2 (quartiles), halo 0.3. Masses: M_Ks relation of Mann+2019 where 2MASS exists, else MIST v1.2 (`data/planets/iso`); they agree to 8 to 10% (M_Ks higher).
  `ucdbase.py` has SMP=halo.
- TIC 140659978 node UPDATED with corrected eclipse times (+10 s, +627 s) and a new joint chain (6000 x 64, halves 14.8 and 14.9 M_J): m 14.9 +- 2.0 (was 15.1 +2.4 -1.9), P 949 +- 9 d (951), e 0.69 (0.685), tilt 15 +- 8 deg (15 +- 8).
  Nothing moves. Added: 39 blind candidates below 85 M_J, 34 timed; where the tilt comes from; coordinator's independent reduction. verify.py --raw passes. The TESS-only posterior in the figure still uses the old secondary times (a constant offset
  that its free inner e cos w absorbs).
- Gaia 1651602052744098560 false alarms (`src/lttfa.py`): timing alone gains 15.1 in ln L at 967 d over curvature plus correlated noise; 300 noise-only sets reach at most 11.9 (99%: 9.0). So the timing period is real (< 1/300) and 2% from
  Gaia's 985 d. BUT the phase gives no support: the dark companion predicted by Gaia alone fits as well after 12 of 39 phase shifts. No node yet: with only period and amplitude agreeing, an unexplained curvature and possible third light,
  "81 M_J, dark" is not safe, and tilts above 20 deg are common among triples of this period ratio (our own triple node). Kept as candidate.
- RUNNING: halo download (out/halocdn.log), `SMP=eb ebblind.py inject 2` (out/ebinj.log), then SMP=ebc.

### Round 6: is the brown dwarf desert empty around close binaries too? (src/bdrate.py -> out/bdrate.txt, out/bdrate_eb.csv; injections out/eb_inj.parquet, out/ebc_inj.parquet)
- 6178 eclipsing binaries against 6060 single stars matched in colour, G, distance; same blind search, S > 22, S_acc > 15, visit null < 1e-3, 1 to 5 au, two isotropic injections per star.
- 13 to 80 M_J if dark: binaries 27 found (4 shown luminous by eclipse timing, 1 confirmed dark = TIC 140659978, 1 probably dark, 21 without usable timing), completeness 0.70: at most 0.53 +0.12 -0.10% (95% < 0.74%).
  Singles 107 found, completeness 0.80: 2.2 +- 0.2%. CMD offsets of the singles' candidates show almost no equal-brightness twins (0 to 8% at more than 0.9 mag above the sequence, same as non-candidates).
- At the same TOTAL mass there is no significant difference: 0.3 to 1.2 Msun binaries 1.2% (<= , open ones counted) against singles 0.8 to 1.2 Msun 1.4%; 1.2 to 2.0 Msun binaries 0.37% against singles 1.2 to 3 Msun 0.62%.
  Single stars 0.3 to 0.8 Msun: 4.7 +- 0.6%, 1.2 to 3 Msun: 0.6 +- 0.2%: the desert depends strongly on host mass. Answer so far: the desert is there around close binaries too, set by total mass, not by being double.
- Mass ratio 0.02 to 0.05: binaries < 0.6% (95%), singles 0.71 +- 0.12%.
- 15:29 halo download complete (12,364 new sources); chain `src/chain_halo.sh` running (out/chain_halo.log): build done (11,964 stars with enough clean transits), calibration done, blind search running (out/halo_b.parquet at the end).
  Then: `src/haloocc.py`, `SMP=halo ebblind.py inject 3`. Prior work to cite and test: DPAC 2612.06171 finds a jump in host metallicity at 23 to 28 M_J (G9-M1.5 hosts, no completeness, thin disc): planets below, brown dwarfs above.
  Sharp prediction for this sample: companions below 25 M_J should vanish in the halo, those above should not. That is the figure to make: rate ratio halo/thin against companion mass.
- 16:40 FIRST PASS and SELECTION BUG. Blind search of 11,861 stars done (out/halo_b.parquet). Counting gave thin-disc stars 0.2% of 13 to 80 M_J companions, ten times fewer than the 2.2% of the round 6 single-star sample, same code: impossible.
  Cause: gaia_source gives stars that DR4 solved as binaries astrometric_matched_transits = 0 (and no RUWE); my written cut "at least 30 transits" removed every one of them (170,596 of 1.46 M in the pool). All halo, thick and thin groups were
  affected. Repair `src/halonull.py`: 458 halo stars that pass the same cuts, plus 340 thick and 265 thin ones drawn with the local odds around each control (transits judged from phot_g_n_obs/9 >= 30). ebsel/ebcsel are fine (17 to 18% null RUWE).
  The class mpoor is not repaired and is left out of the rates. LESSON for everyone: never cut on ruwe or astrometric_matched_transits in DR4 without allowing null/0.

### FROZEN STATISTIC FOR THE HALO TEST (written before the repaired counts were looked at)
- Honesty note: the FIRST-PASS counts (biased sample, DR4-solved binaries missing) had been seen: halo 0 below 13 M_J, 7 at 13 to 30, 12 at 30 to 80; thick 0/1/10; thin 0/1/5. The repaired counts have not been seen. The rules below use nothing from them.
- Companion: written cuts (S > 22, S_acc > 15, visit null < 1e-3), fitted P 100 to 2500 d, dark-companion mass. LOW = 5 to 25 M_J, HIGH = 25 to 80 M_J. Boundary 25 M_J = the host-metallicity jump of DPAC 2612.06171 (23 to 28 M_J), not tuned.
- Rate of a population = (count + Gamma(1/2) prior) / (stars searched x completeness). Completeness = share of isotropic injections (uniform in ln m, ln P, e from Beta 0.87, 3.03) in the same mass and period box detected by the same cuts, in the same stars.
- Twin guard: count only stars with a colour-magnitude offset dM > -0.35 mag (equal twins sit at -0.75), and multiply the denominator by the share of undetected (S < 15) stars of that population that pass it. Raw counts are always given beside it.
- Primary number: Q = [halo/thin](LOW) / [halo/thin](HIGH), posterior by sampling. "Planets need metals, brown dwarfs do not" predicts Q well below 1. Report median, 68% and 95%, and P(Q < 1). Control: the same with thick in place of halo.
- Populations: halo (all), of which GSE (|Lz| < 500, ecc > 0.8, not richer than -0.6), retrograde, Helmi, halo in situ; thick; thin. The accreted census (GSE + retrograde + Helmi) is reported on its own: counts, completeness, rate or 95% limit for 1 to 13, 5 to 25, 25 to 80 M_J.
- Secondary: pooled over populations, rates in [Fe/H] bins < -1.5, -1.5 to -1, -1 to -0.5, > -0.5.
- After the counts: vet every companion below 80 M_J one by one (scan-angle test S_sa, both telescopes, residual images, epoch velocities); removals are listed with the reason and the numbers are given before and after.
- NULL-RUWE AUDIT of the finished nodes (coordinator request): no rate changes. (1) giants-around-smallest-stars: no cut on ruwe/matched transits. DR4-solved stars are searched less often (40% against 88%), because 2/3 of the missing ones lack a
  BP-RP colour or 22 clean transits (epochs flagged as blended pairs; the 345 missing red stars with colour were rebuilt: none has 22 transits); 42 of 43 DPAC planet candidates in the volume were searched. (2) no-planets-around-white-dwarfs:
  52% of DR4-solved and 51% of other white dwarfs were in the sample: unbiased. (3) twins node: ultracool and FGK samples come from pre-DR4 catalogues; FGK coverage 77 against 95% at M_G 5 to 6 (EDR3 quality of binaries), no DPAC planet
  candidate lost inside the limits. One paragraph on this added to each content.md. ebsel/ebcsel fine.

### 2026-12-22 evening: first halo rates and a CONTROL BIAS (frozen statistic unchanged, controls redrawn)
- Repaired counts with the frozen statistic (src/halorate.py, guard dM): halo/thin LOW 0.48 (95% 0.10 to 2.1), HIGH 2.8 (1.4 to 6.2), Q 0.17 (0.03 to 0.85), P(Q<1) 0.984. NOT YET USABLE, see next point.
- The thin control is biased. 34% of it has excess noise (halo 12, thick 11), rising to 56% at v < 10 km/s, and its share of DR4-solved stars is 4 to 7% instead of the pool's 10%. Reason: I matched colour as well as G and distance.
  Halo subdwarfs lie 1 to 2 mag below the disc main sequence, so a disc star with the same colour, G and distance must also lie below it: that picks spurious parallaxes and avoids binaries (which lie above).
  FIX: controls redrawn matching only G and distance (same absolute magnitude, no colour), all else frozen (src/halodisc.py). Decided from the noise and null shares, though the counts had been seen.
- Same trap in ebcsel (round 6 'single stars' for the binaries): matched in colour, G and distance to eclipsing pairs, which lie ABOVE the sequence, so these controls are over-luminous and rich in hidden pairs (null RUWE 18 against 12%).
  The 2.2% (13 to 80 M_J) of the 'desert' section above is therefore too high and the comparison there is WITHDRAWN until redone with unbiased single stars. The eclipsing-pair limit itself (< 0.74%) stands.
- The triple-star node uses other controls (orbits matched on period, size, significance) for inclinations only: not affected.
- GJ 10241 (coordinator query): not a wrong mass but an unbounded one. chi2 falls by only 2.7 from e 0.80 (5.9 M_J) to e 0.95 (11 to 16 M_J); posterior 5.4 (4.5 to 7.0). Count unchanged; without it the 0.2 to 0.66 Msun rate for 1 to 13 M_J is
  0.43% instead of 0.49%. Text added; verify.py now holds each table mass fixed, refits, and fails above 2 sigma (GJ 10241: 1.2 sigma). ALL PASSED.
- Better light test `src/halolight.py` (dM2: ten colours, scatter 0.20 mag halo, 0.14 thick, 0.11 thin): in the halo 7 of 8 testable companions at 13 to 25 M_J sit about 0.7 to 1.0 mag too high: equal twins, among them the published halo
  "brown dwarf" hosts G 17-27 (Gaia DR4 4354390509300721536) and WT 697 (6423042162885872768).
- LEAD: Gaia DR4 1732989587058316800 (G 15.4, 71 pc, retrograde, 362 km/s with a measured RV of -327 km/s, [Fe/H] about -1): 6.1 M_J if dark, P about 2000 d, e 0.7, S 50, DPAC orbit 1776 +- 246 d (Gaia-ASOI-02496, not known as a halo star
  on flywheel). It is 0.6 mag FAINTER than its colours predict, so not a twin. Vetting next (src/halostar.py).
- Vetting of the two planet-mass halo leads (src/halolead.py, tis.py with TIS=halo). A = 1732989587058316800: chi2 369.5 (line) -> 118.9 (acceleration) -> 30.0 (orbit), 56 transits in 29 visits, 0 of 2000 visit flips, same without calibration, both telescopes agree, CCD scatter normal.
  Posterior m 7.4 M_J (68% 5.9 to 13.6, 95% 5.0 to 55), 83% below 13, period 1954 to 20,000 d (not closed by the data). 1.4 mag fainter than the median halo star of its colours. Remaining risk: twin pair of very low metallicity.
  B = 2198082215349388160 (GSE orbit, 116 pc): 0 of 2000 flips, m 6.3 (5.1 to 10.2), but dM2 -0.30: planet or twin undecided.
- XP plan: regress absolute magnitude from XP coefficients (metallicity sensitive) of quiet halo and thick-disc M dwarfs; a twin sits 0.75 mag too bright. DR3 DataLink service hangs; DR4 bulk files are read by range instead (src/xpbulk.py -> data/planets/halo/xp4.parquet).
- chain_halo3.sh (search of the unbiased controls, then injections) runs since 19:30, log out/chain_halo3.log, ends with CHAIN DONE.
- XP LIGHT TEST DONE (src/xplight.py: Gaussian process, absolute G from the shape of the DR4 XP spectrum alone, 4014 dwarfs). Lead A: dX +0.01 +- 0.25 mag, exactly as bright as one star with its spectrum; an equal twin sits at -0.75; none of 32 spectral neighbours lies above +0.55. Lead B: -0.44 (undecided). The published
  halo hosts G 17-27 and WT 697: -0.77 and -0.95 (equal twins).
- NEW TEST, raw windows (src/winlight.py): two similar stars stretch the image along the line that joins them. Excess along-scan variance q = f(1-f) D^2 with D known from the orbit (direction) and Kepler (size, 30 to 50 mas): 0 for a dark companion, 0.25 for an equal pair. Null: the same track applied to reference stars; calibration: an equal
  star injected in the same windows. First group: the 29 ultracool signals incl. J2314+6939 (DataLink, out/winget_ucd.log), then all companions of the halo comparison (bulk EpochImageGoldenSample). This can replace the photometric guard, star by star. (G > 16 windows have 12 samples and sky summed over 12 pixels x 4.42 s.)
- Coordinator 21:00: archive answers 503, few parallel requests; no home paths in tracked files (fix chain_halo3.sh after it ends); final aim: Gaia-Enceladus against in-situ stars at the same metallicity.

### 2026-12-22 late: HEADLINE COMPARISON, GROUPS FROZEN BEFORE ANY COUNT (coordinator order; src/halogse.py -> data/planets/halo/gse.parquet, forecast src/halofore.py)
- Honest note: the pooled counts with |Lz| < 500, ecc > 0.8 had been seen on Dec 22 with the old controls (GSE 5 to 25 M_J rate 0.15%, 25 to 80 0.75%). The new cuts below were set from orbits and metallicities only; nobody looked at which companions fall in or out.
- Only stars with a measured radial velocity. Energies in the McMillan (2017) potential (galpy), Lz positive for disc rotation. All stars parallax > 4 mas, G < 16.
- GSE: |Lz| < 500 kpc km/s, eccentricity > 0.8, energy > -1.65e5 km2/s2, [Fe/H] -1.6 to -0.7. The energy limit is where, in this sample, the share of stars richer than -0.5 drops from 0.20 to 0.08. 513 stars.
- IN SITU: Lz > 900, eccentricity < 0.7, energy < -1.4e5, same [Fe/H]. 1548 stars (halo 116, thick 872, thick2 327, thin 172, thin2 61), weighted in [Fe/H], G, log parallax and mass to the GSE group (medians agree to 0.14 mag in G, 0.03 mas, 0.01 Msun, 0.01 dex); effective number 646.
  872 + 172 of them come from the old colour-matched controls. That matching is biased against luminous pairs, not against dark companions, so only dark counts are compared, and the result is repeated without them (388 stars left).
- Contamination: stars born here inside the GSE box 15% (template: rotating halo stars of the same energy) to 24% (template: low-energy radial stars). Accreted stars inside the in-situ box: 153 mirror stars at Lz < -900, so 10%. Both dilute a difference by about a quarter; quote observed and corrected ratios.
- WIDER accreted group (secondary): GSE + retrograde (Lz < -500, same [Fe/H]): 916 stars.
- Statistic: ratio GSE / in situ of the rate of DARK companions (window test, else dM guard) in 1 to 13, 13 to 80 and 80 to 400 M_J, periods 100 to 2500 d, completeness from the injections with the same weights; exact conditional binomial test.
- FORECAST at thin-disc rates (0.49% for 1 to 13; 0.43% for 13 to 80; 2.26% above 80, the last two from the old thin control):
  | group | stars | completeness 1-13 / 13-80 / 80-120 | expected 1-13 / 13-80 / >80 | chance of zero |
  | GSE | 513 | 0.19 / 0.86 / 1.00 | 0.5 / 1.9 / 11.6 | 0.62 / 0.15 / 0 |
  | GSE + retrograde | 916 | 0.17 / 0.86 / 0.98 | 0.8 / 3.4 / 20 | 0.46 / 0.03 / 0 |
  | in situ | 1548 | 0.22 / 0.84 / 0.94 | 1.7 / 5.6 / 33 | 0.19 / 0.00 / 0 |
- So: PLANETS cannot be compared with this sample, whatever we find. BROWN DWARFS: only a threefold excess would show, and at 3 sigma only in 12% of cases. STARS above 80 M_J: a ratio of 3 or 0 is seen at 3 sigma in 90% and 99% of cases, a ratio of 1/3 in 18%.
- What enlarges it: distance to 700 pc at G < 16 (bulk files, no DataLink): GSE +3080 stars, +5.0 brown dwarfs, +0.3 planets; in situ +9560, +15, +0.8. That makes 6.9 against 20.8 expected brown dwarfs: enough for "none" or "three times more", not for a factor of 2 or 3 fewer.
  Planets need S/N, so nearby stars: completeness 0.74 inside 60 pc, 0.46 to 100 pc, 0.09 beyond 150 pc. Distance adds almost none; G 16 to 18 inside 100 pc adds late M dwarfs, but they have no Gaia radial velocity, so no energy. Planet rates of the two groups would need about 30 times this sample: not possible with DR4.
- 21:40 WINDOW TEST WORKS (out/winlight_ucd.csv, 29 ultracool signals, 105 references). Known or suspected twins show the stretch directly, e.g. LHS 102 BC f(1-f) = 0.258 +- 0.011 and 4692269642240299648 0.217 +- 0.010. LP 655-48 (0.6 M_J planet): -0.002 +- 0.003, no second light. J2314+6939: 0.036 +- 0.029, where an equal pair gives 0.18: looks SINGLE. Checks next.
- J2314+6939 DECISION (src/winj2314.py, winj2.py): the image is not stretched. f(1-f) = 0.036 +- 0.043 (visit bootstrap 0.040 and reference scatter 0.020); an equal pair injected in 20 faint references gives 0.222, a 23% second star 0.140. With mass and light tied together (light ~ mass^2.6 to ^10) the orbit needs a second star with at least 28% of the light,
  recovered at 0.18 or more: rejected at 3.3 sigma (2.9 with the constant tied to the references). An L6.5 + L9 blend (23%) is 2.4 sigma off and would need a mass ratio of 0.58, not coeval. So: most likely ONE brown dwarf (0.063 Msun) with a dark 12.4 +- 2.2 M_J companion, 1058 d, 22 pc. Still not proven: an adaptive-optics image or a spectrum decides.
  Consequence for the twins node: of the seven planet-like signals five twins are now seen directly (LHS 102 24 sigma, 4692269642240299648 19, 1131192994474861312 7, J0835+0548 4.9, J0016-4056 3.0), 183740006593245568 stays undecided (1.3), J2314 is single. LP 655-48 (0.6 M_J) and 4206320171755704320 (19.8 M_J) have no second light.
- 21:58 FROZEN HALO STATISTIC WITH THE UNBIASED CONTROLS (halorate.py dM; 4349 halo, 4280 thick2, 4117 thin2 stars; 100 to 2500 d): 5 to 25 M_J, found / dark by colour guard: halo 13 / 3, thick2 5 / 3, thin2 16 / 11; 25 to 80 M_J: 58 / 37, 50 / 20, 47 / 19. Completeness LOW 0.48, 0.43, 0.40; HIGH 0.93, 0.90, 0.85.
  Dark halo / thin: LOW 0.21 (95% 0.05 to 0.66), HIGH 1.60 (0.93 to 2.84), Q 0.13 (0.03 to 0.47), P(Q<1) 0.999. Thick control Q 0.27 (0.06 to 0.99). Without the guard Q is 0.60 (0.26 to 1.36): the result hangs on which companions are twins, so the window test of every companion decides (win_halo.csv: 639 companions, 360 references; bulk download running, out/winget_halo.log).
- 21:50 to 22:15 (written 23:55 after a usage stop): the first halo window fit was too slow (spline evaluated 370,000 x 18 x 37 times per step); splines are now tabulated on a 1 mas grid (same numbers for the 29 ultracool signals, 2 min). For every signal the table now also gives `equal`: what an equal pair on the same track shows in six clean stars of the same flux.

### FROZEN 2026-12-22 23:58, before any window verdict of the halo comparison was seen: how the window test enters the halo statistic (src/halowin.py)
1. Data per companion: x = f(1-f) measured minus the median of 60 reference stars of the same flux on the same track; error s = hypot(1.3 x formal error, reference scatter). The factor 1.3 is the ratio of visit bootstrap to formal error for J2314+6939. No use of the population anywhere in x, s or the verdict.
2. Twin hypothesis: a coeval pair with light ~ mass^4 whose light centre moves by the observed amount a. This fixes the mass ratio from a / separation (the branch nearer to equality) and so the light fraction f_T; expected x_T = equal / 0.25 x f_T (1 - f_T), with an extra 10% scatter. Dark hypothesis: x = 0. If the orbit is too large for any luminous coeval pair (a / separation above about 0.24) the companion counts as dark.
3. Likelihood ratio, not a cut. In each population and mass box the found companions are a mixture of dark and twin with two free rates (prior Gamma(1/2) each); the posterior of the dark rate sums over all assignments. Weak tests therefore widen the result and never decide it. Separation, G and scan coverage enter through s and x_T.
4. For the report only: "twin" if the likelihood ratio twin/dark is above 20, "dark" if below 1/20, else "undecided", counts per population.
5. Check: equal pairs injected on each companion's track into quiet stars of ITS OWN population (halo, thick, thin); share recovered as twin and share of blank stars called twin must agree between populations.
6. Then Q as frozen before (5 to 25 against 25 to 80 M_J, halo against thin2, thick2 as control), without the colour guard and without its pass fraction. Secondary, reported beside it: window and colour together (dM of singles and of pairs shifted by -0.75, same mixture). Companions without a window result keep ratio 1 (undecided).
7. Decision rule from the coordinator: P(Q<1) above 0.95 with the 5 to 25 M_J drop and no such drop at 25 to 80: node. Q back near 0.6: written as a limit and closed.
- 2026-12-23 about 00:01 WINDOW TEST ON THE HALO COMPARISON, as frozen (halowin.py). Calibration: blank stars called twin 0 to 1% in every population; equal pairs recognised at 5 to 25 M_J 44% (halo), 31% (thick), 47% (thin), so the power does not favour a population, but it is low: most stars are too far (separation below 10 mas).
  5 to 25 M_J found / twin / dark / undecided: halo 13 / 2 / 0 / 11; thick2 5 / 0 / 3 / 2; thin2 16 / 3 / 3 / 9 (1 without window). 25 to 80: halo 58 / 4 / 4 / 46 (4 without), thick2 50 / 1 / 3 / 44, thin2 47 / 7 / 2 / 35.
  Window alone (primary): halo / thin LOW 0.41 (95% 0 to 1.9), Q 0.32 (0 to 2.3), P(Q<1) 0.865: NOT enough alone. Window + colour (declared secondary; colour as a likelihood per population, not a cut): dark at 5 to 25 M_J about 2.1 of 13 halo, 4.5 of 5 thick2, 9.4 of 16 thin2; LOW 0.18 (0.00 to 0.80), HIGH 1.48 (0.71 to 3.27), Q 0.12 (0.00 to 0.66), P(Q<1) 0.994.
- about 00:03 Robustness (halorob.py): P(Q<1) 0.98 to 0.995 for the disc mean, boundary 20 M_J, periods to 1500 d, clean residuals, colour kernel, light law; weaker with a boundary of 30 M_J (Q 0.38, 0.919) and for 5 to 13 M_J alone (0.842, only 3 against 3 found). So the missing halo companions are those of about 13 to 25 M_J, heavy planets or light brown dwarfs, not "planets" in the strict sense.
- GAIA-ENCELADUS, frozen groups (window + colour): GSE 511 stars: 1 to 13 M_J none found (rate 0.25%, 95% < 2.8%); 13 to 80: 10 found, 1.5 dark; 80 to 400: 12.4 dark, 2.5% (0.8 to 4.7) against 3.1% (2.0 to 4.3) in situ, ratio 0.80 (95% 0.24 to 1.74). With retrograde stars 1.04 (0.50 to 1.94). As forecast, only the stellar box says something: another galaxy made close binaries as often as ours. Brown dwarf ratio 0.66 (0 to 5.4), no answer.
- Next: third light measure, XP spectra (dX) for all 5 to 80 M_J companions and 2500 quiet comparison stars of the three populations (out/xp_ids2.csv), as an independent check of the colour guard.
- about 00:08 THE HALO DEFICIT DOES NOT SURVIVE THE BETTER LIGHT MEASURE. With the XP spectrum in place of the colour (xplight2.py, trained on quiet stars of all three populations, population not given): dark at 5 to 25 M_J: halo 3.9 of 13, thick2 4.9 of 5, thin2 8.3 of 16; at 25 to 80: 14.5 of 58, 22.7 of 50, 16.2 of 47. Halo / thin LOW 0.39 (95% 0.09 to 1.31), HIGH 0.77 (0.31 to 1.81), Q 0.50 (0.10 to 2.27), P(Q<1) 0.81.
  Reason: the colour test uses an uncertain [Fe/H]; lead B (dM -0.63 with [Fe/H] -1.0) lies on the sequence by its spectrum (dX +0.06), and half of the 28 halo "brown dwarfs" that the colour called dark are pairs by spectrum. Decision by the frozen rule: LIMIT, closed. No claim that planets and brown dwarfs form differently in the halo.
  What stands: dark rates (window + spectrum) halo 5 to 25 M_J 0.19% (95% 0.05 to 0.46), 25 to 80 M_J 0.35% (0.17 to 0.62); about 53 of the 71 halo companions of 5 to 80 M_J are twin stars.
- Leads: A = 1732989587058316800 (retrograde, [Fe/H] -0.96) window + spectrum ln ratio -3.7, B = 2198082215349388160 -4.8: both dark at about 97 to 99%. B's metallicity is disputed (-1.00 RVS, -0.44 XP), so its origin in another galaxy is not safe.
- Now: export of templates and per-transit widths for the nodes (winlight.py export), then twins node update (J2314), halo limit node, then the node for lead A.
- about 00:13 NULL-PARALLAX AUDIT (coordinator order; trap found by the dynamics program): gaia_source has no parallax for most acceleration and poorly constrained orbit solutions, so near25/wd60 (tables.py) and the halo and disc pools miss them. src/nullplx.py pulls them from all_source_astrometry (log out/nullplx.log). Then: count per sample, search with the frozen code, rematch the controls.
  The halo numbers above (limit) were opened before this order arrived; the statistic stays frozen, only the samples are completed.
- 00:32 M DWARFS (giants-around-smallest-stars): 131 stars of the box (parallax > 40, G < 16, BP-RP > 1.7) have no parallax in gaia_source, 23 were already searched, 108 new, 97 with clean residuals. Same code: two new detections, 1699770557644460160 (0.66 M_J, 1329 d, star 0.53, clean) and 779689606794219136 (6.7 M_J, 779 d, star 0.13, CCD scatter 1.46: removed by the image cut, a pair).
  Rates 0.3 to 3 M_J: 1.51 -> 1.48% (0.075 to 0.2 Msun), 0.64 -> 0.71% (0.2 to 0.66); 1 to 13: 0.47 -> 0.47%, 0.49 -> 0.47%. No change near the 68% errors; trend unchanged. Tables updated in out/ (old copies out/r6/), node text pending together with the window test of all detected planets (win_m25.csv).
  Ultracool: 17 null-parallax stars in the box, 15 already in the sample. FGK 40 pc (M_G 4 to 8): 325, of which 298 already in (samples come from pre-DR4 catalogues). White dwarfs: 18, 5 searched before, 11 of the other 13 searched now, no planet-like signal (2 stars fainter than G 16 without bulk epochs plus one).
- 00:45 WINDOW TEST OF THE M DWARF PLANETS (out/winlight_m25.csv, 213 references): all eight planet hosts of 0.075 to 0.2 Msun in the 0.3 to 3 M_J column are single: second light f(1-f) below 0.02 to 0.07 (95%) where an equal pair gives 0.14 to 0.24, ln ratio below -19 each. GJ 12531 (suspected for its colour) is single too (0.016 +- 0.012). GJ 773 B IS A PAIR (0.228 +- 0.041; ln ratio +15): leaves the
  1 to 13 M_J count. GJ 11062, 779689606794219136 and GJ 11045, removed by the image cut, are pairs as well. GJ 1080 A and GJ 10241 (17 to 19 mas) stay undecided. GJ 317, 649, 11605 and 1699770557644460160 are too bright (gated windows).
- 00:50 giants-around-smallest-stars UPDATED and bin/cleanverify --raw passes (exit 0): 2913 stars, rates 1.48 / 0.71% (0.3 to 3 M_J) and 0.35 / 0.47% (1 to 13), GJ 773 B removed as a pair by its raw windows, window test of 30 signals added (windows.py, independent code; downloads the image windows of two stars and reproduces the table), one planet added. src/node_windows.py is the shared node module; winlight.py export <group> writes its data.
- NEXT: twins node (J2314 single, windows of Gaia's candidates below 0.1 Msun), halo samples after nullpool ends (halonp.py), halo limit node, lead A.
- 01:15 Window test of the halo leads with colour-matched references (winmodes.py): A 0.133 +- 0.098 where a pair shows 0.276 and a single 0.038 (1.4 sigma from a pair, 1.0 from a single): no decision; its case rests on the spectrum (dX +0.01 and +0.17 in two trainings, a pair needs -0.7). B: 0.09 +- 0.10, no decision, and its images are 4.6 sigma wider than those of its references in all scans (163 against 15 +- 32 mas^2): suspicious, B is dropped as a headline.
- 02:05 COMPLETE POOLS (halonp.py): 69,524 null-parallax stars with parallax > 4, G < 16 added to 1,462,537. Halo stars added 165 to 4515 (3.5%); controls +209 thick and +206 thin by local odds (4.5 and 4.1%), plus 165 each for the new halo stars. The loss was similar in all populations. Search, injections and windows of these 899 stars follow with the frozen code (src/chain_halo4.sh, out/chain_halo4.log).
- 04:50 (Dec 23, after a usage stop) chain_halo4 had finished: 886 of the 891 added stars searched, 614 injections in the 307 quiet ones (halo_b, halo_inj; old copies halo_bprev, halo_inj3). WINDOWS OF GAIA'S 93 CANDIDATE HOSTS below 0.1 Msun (out/win93.csv): 6 pairs seen directly, 25 single, 62 undecided (mostly beyond 50 pc or too small orbits). Of the 13 brown dwarf hosts 3 pairs (LHS 102 BC, J0835+0548, J2036+1051),
  4 single (J0659+1717, 2196804784687454976, 4397352242526760704, 890663968224294400 = J0700+3157), 6 undecided. To check: these use Gaia's own periods and an assumed orbit size.
- 04:58 TWINS NODE UPDATED (gaia-brown-dwarf-planets-are-twins): windows.py plus windows_* (29 signals) and windows93_* (Gaia's hosts), figure 3, J2314+6939 b counted as a dark companion of one dwarf. Verdicts now need every light law from mass^4 to mass^10: signals 8 pairs, 3 single, 18 open; Gaia's 13 brown dwarf hosts 3 pairs, 1 single (J0700+3157), 9 open; all 93: 6, 21, 66.
  Rates: 1 of 1284, 0.28% (0.10 to 0.61), 95% below 1.12%; exponent of host mass 0.94 (0.40 to 1.55). GJ 773 B left the M dwarf bin. giants-around-smallest-stars cites these exponents: text adjusted. bin/cleanverify --raw follows after the halo fit (process limit).
- Halo: gse.parquet rebuilt with the added stars (GSE 525, in situ 1576; old copy gse3.parquet); 71 new companions; src/chain_halo5.sh runs windows, spectra, halowin (out/halowin4.txt) and halorob (out/halorob4.txt).
- 05:01 HALO STATISTIC WITH COMPLETE POOLS (4514 halo, 4640 thick2, 4471 thin2; out/halowin4.txt, halorob4.txt). Window + spectrum: dark at 5 to 25 M_J halo 5.7 of 19 (0.27%, 95% 0.09 to 0.57), thick2 7.7 of 8 (0.39%), thin2 11.1 of 21 (0.61%, 0.30 to 1.08); at 25 to 80: 21.9 of 66 (0.52%), 34.1 of 66 (0.81%), 19.1 of 58 (0.49%).
  Halo / thin: LOW 0.44 (0.13 to 1.24), HIGH 1.04 (0.50 to 2.20), Q 0.41 (0.10 to 1.50), P(Q<1) 0.910; before 0.50 (0.10 to 2.27), 0.81. Window alone Q 0.41 (0.03 to 1.93), 0.868. The thick control gives the same Q (0.39). Still a LIMIT by the frozen rule. GSE / in situ unchanged: 80 to 400 M_J 0.70 (0.18 to 1.69), with retrograde 0.98 (0.46 to 1.89).
- Goal 4, literature first: (a) tilts of cold giants with inner transiting planets are PUBLISHED (2612.07913, 2612.10883, 2612.15394). Raw-image pairs: Marquart 2612.32202 (Dec 19) did G < 13 pairs of 40 to 250 mas and names planet candidate hosts as a use still to be made. Candidate idea (d): image test of all Gaia planet candidates, with Gaia's own orbits.

### 2026-12-23 05:05 GOAL 4: FORECAST AND CHOICE
| Idea | Expected yield | Nearest prior work | Verdict |
|---|---|---|---|
| (a) tilt of cold giants outside transiting planets | 13 to 21 systems | done: 2612.07913, 2612.10883, 2612.15394 | no |
| (b) cold giants against age and birth density | about 3000 members of clusters and groups within 150 pc at G < 14 (rough count), completeness 0.3, rate 0.5 to 1%: 5 to 9 planets, 35 to 45% error | none in DR4 | too few for a trend |
| (c) planets of giants against main-sequence progenitors | 8912 giants within 200 pc, but median G 7.0 (gated, noisy); 88 giant hosts among Gaia's 7260 candidates, none above probability 0.5, 11 within 200 pc: at most 10 to 20 planets after a large effort | velocity surveys of giants (hundreds of stars) | weak |
| (d) which of Gaia's planet candidates are twin stars, from the raw images | 7260 candidates with an orbit; 859 can be decided one by one at 3 sigma (314 of the 2306 that Gaia calls likely planets, probability above 0.5); share of twins in the likely planets to about +- 1% (statistical) | Gaia estimates the probability from brightness only (2612.15775); Marquart 2612.32202 found 40 to 250 mas pairs at G < 13 and names planet hosts as a use still to be made | CHOSEN |
Gaia's own probabilities (mean 0.87 in the likely set) say 13% impostors. A direct measurement tests the first large list of astrometric planets, on which at least eight papers of this month build.

FROZEN BEFORE ANY CANDIDATE WINDOW WAS MEASURED (except the 93 hosts below 0.1 Msun and the overlap with the halo and M dwarf lists):
1. Sample: every entry of gaia_exoplanet_candidates with an astrometric orbit (highest significance if several). Primary set: exoplanet_candidate_hrd_proba > 0.5. Secondary: below 0.5, and none given.
2. Track: Gaia's published orbit, not refitted. Separation of a pair of similar stars: Kepler with total mass 1.75 x m1 (two stars that share the light, light ~ mass^4.5), 1.9 below 0.6 Msun. 10% scatter allowed on the expected signal.
3. Measure f(1-f) as before (winlight.py), reference stars of the same brightness on the same track; error hypot(1.3 x formal, reference scatter). Ungated CCDs only. Verdict: ln ratio > 3 pair, < -3 single, for every light law from mass^3 to mass^6.
4. Population: share of twins F in bins of Gaia's probability, from a mixture (dark: 0; twin: value given by a / separation), prior uniform in F.
5. Controls, all with the same code: (i) the candidates' tracks on reference stars, F must be 0; (ii) each candidate with its track turned by 90 degrees on the sky and with a wrong phase, F must be 0; (iii) hosts of planets confirmed by velocities, F must be 0; (iv) candidates marked SB2, F must be high; (v) equal stars injected on the tracks, recovery against expectation.
6. Headline is F of the primary set with 95% range, next to the 13% that Gaia's probabilities imply.
- 05:23 HALO NODE WRITTEN: nodes/halo-stars-substellar-companions (verify.py with GP spectrum test, windows, rates, refits). Not only a limit: 25 to 80 M_J has no metallicity trend, b = -0.02 (95% -0.36 to 0.38), against 1.2 to 2 for giant planets, stable for all four twin treatments; 5 to 25 M_J undecided, b = 0.47 (-0.11 to 1.54). Prior work found: 2611.21800 (DR3, 368 brown dwarfs, metallicities to -0.5, 70% twins), 2611.12881 (mass-ratio desert), Flywheel 36ae61bd (halo candidates list). cleanverify pending.
- LEAD A CLOSED (1732989587058316800): image test cannot decide (0.10 +- 0.10, pair 0.24), spectrum on the single sequence; new: M_G 11.13 at BP-RP 2.05 is 1.4 mag below quiet stars of similar metallicity, a pair would need two stars at M_G 11.9 (2 of 73,350 pool stars of that colour are at 11.7 to 12.1). Twin probability about 7% with the measured twin / dark odds of the box. Decisive: one infrared spectrum near periastron (lines split by 10 to 25 km/s if a pair, 0.3 km/s wobble if a planet). Written as a section of the halo node, no node of its own.
- GOAL 4 running: src/candget_win.py (raw windows of 7260 candidates, bulk), src/candwin.py learn (done: LSF per gate, field, row, strip from 1198 references) and fit.
- 05:27 halo-stars-substellar-companions passes bin/cleanverify --raw (exit 0). Coordinator pushed it with the twins node.
- 05:40 GOAL 4, ADDITIONS BEFORE THE SAMPLE IS OPENED (only the 240 candidates with Gaia probability 1.00 were looked at, for a code test: 121 single, 0 pairs, normalised scatter of blanks 0.66, so the errors are conservative; they stay as frozen). Coordinator's three points:
  1. Impostor = whole family of coeval pairs that gives the observed wobble: mass ratio q free on the luminous branch (q above the maximum of the wobble), light ratio q^n with 0.2 mag scatter, wobble compared with a_photo within its error; pair likelihood is the mean over the family, one law n = 3, 4.5, 6 at a time; verdict needs all three.
     Beyond any light law: the image limit on f gives a limit on the mass share, q/(1+q) = f +- a/separation. Reported as image upper mass for each candidate.
  2. Group check without an impostor model: candidates called single, in bins of planet mass, against matched quiet stars (same G, colour, parallax, metallicity): mean second light, mean brightness excess in G and Ks, mean image width.
  3. Products: table of all candidates; list of the best confirmed ones (pair excluded by the images, below 13 M_J) with published status.
- 05:56 COLD GIANTS ABOVE TRANSITING PLANETS (coordinator, side task; src/trancross.py, data/planets/tran/sel.parquet): NO GO. Hosts of confirmed planets, KOI, K2 candidates and TOI against all DR4 orbits (2" match, supp and multiple tables included; accelerations have no inclination). With P > 60 d and a0 above 5 sigma: 26 systems with an outer body below 20 M_J if dark (12 confirmed, 14 open candidates), 281 open candidates with an outer STAR.
  Forecast, aligned (Rayleigh, typically 10 deg, random node) against isotropic: ln ratio 12 for the 12 confirmed, 15 for the 14 candidates. Observed 5.5 and 17.9: outer planets are aligned, as published for 13 (2612.07913, width 15 deg), 21 (2612.10883), 23 (2612.15394) and 70 systems (2612.36627, yesterday). Our sample would double the first and change nothing.
  The outer stars are no planet sample: 40% within 10 deg of edge-on (isotropic 17%), but known FALSE POSITIVES show 30% too, because eclipsing pairs in triples are aligned (2612.32025). They measure impostors, not planets.
  Leftover worth a line one day: all 14 open transit candidates with a cold giant have outer orbits within 14 deg of edge-on (chance 2e-9 if unrelated), which speaks for the reality of the inner candidates (TIC 175532955, 48018596, 32497972, 124128680, 279871772, 235902467, 81077799, 371315483, 355058141, 30947715, 421973253, 285505979, KOI-3880, EPIC 214234110).
- 06:16 GOAL 4, SAMPLE OPENED (6704 of 7260 candidates; 396 fainter than G 16 still downloading; out/candeval.parquet). Controls are clean: twin share on blank stars, turned tracks and shifted phases 0.0 to 0.7%, false pairs 0.1%, objects marked SB2 95% (76 to 100%). RESULT: among Gaia's LIKELY PLANETS (probability above 0.5; 2300 stars) twins are 0.9% (95% 0.3 to 1.7%), where Gaia's probabilities imply 13%. Verdicts: 662 single, 12 pairs.
  By Gaia probability: 1.0: 0.5%; 0.9 to 0.995: 1.1%; 0.7 to 0.9: 1.8% (implied 20%); 0.5 to 0.7: 4.1% (41%); 0.2 to 0.5: 28% (65%); 0.05 to 0.2: 41% (87%); below 0.05: 8.9%, but that bin holds many companions of 20 to 30 M_J that are no planets and no twins either. Next: group check, the 12 pairs, the table.
- 06:18 Goal 4, running: (1) candgroup.py select (matched quiet stars), then `list` (control windows for hosts chosen by EXPECTED signal, not by verdict: choosing by verdict would bias the mean light low), candget_win.py ctl, CLIST=candctl candwin.py fit, `show`. (2) cdn.py cand_ids.csv: raw epochs of 860 stars (singles below 13 M_J and the 13 pairs) for an independent check that the ORBIT is real, because images say nothing about a false orbit: Stein 2051 B (470826482637310848, listed by Gaia as 1.4 M_J, single here) is only the slow pull of Stein 2051 A (S_acc 5 in my 25 pc search). Then SMP=cand build.py, ucdblind.py search 200 (sample added to ucdbase.py; corrections of the FGK stars below G 9.5, of the halo sample above).
  m2_image_max corrected: the track assumed two equal stars, a dark planet gives a smaller total mass and separation; solved together now. 31 candidates have an upper limit below 13 M_J whatever the light of the companion, 17 of them in the likely set (before the fix 55).
  False pairs per star in the controls 0.1%, 0.2% below G 8.5: of the 12 likely pairs about 2 are chance. HD 132406 (a known RV planet, ln ratio 4.2) is one of those.
- 06:27 Group check, first pass of the brightness DISCARDED: controls were matched in G and in parallax, which forces equal absolute brightness and hides any excess (the 206 measured pairs came out only 0.10 mag bright). Also the hosts with NULL parallax in gaia_source were lost (the known trap): their orbit parallax is used now. New pool (candpool.py): random quiet stars per parallax shell, complete to G 16; hosts compared at equal colour, metallicity and distance with G free. The old matched stars stay as controls for the image widths and the second light, where equal G is what matters.
- 06:36 Orbits checked independently (own fit of raw epochs, visit sign flips; out/cand_b.parquet): of 843 candidates single in the images and below 13 M_J, 608 pass the usual cuts (S > 22, S_acc > 15, lfv < -3), 490 of them at Gaia's period within 25%; likely set 410 of 586. Known planets 45 of 57. Of the 12 pairs in the likely set several are weak orbits.
  TAP aborts large samples today: candpool.py now reads 150 random bulk GaiaSource files (all quiet stars G < 16, plx > 2) in 65 s.
