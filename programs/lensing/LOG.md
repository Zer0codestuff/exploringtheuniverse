# Lensing program log

## 2026-12-21
- Prior art check: DPAC (2612.04044) says "No astrometry-only candidates were passed to SOS"; Kaczmarek et al. (2612.06217) refit those same
  28 events. No astrometry-first DR4 search found on arXiv. DPAC's acceleration table requires parallax S/N > 20 and G < 18, so distant
  lensed stars are excluded there as well (2612.03167).
- Shared code added: `gdr4/fit.py` lens_fit, lens_mcmc, lens_terms, parallax_factors; `gdr4/epochs.py` load_phot.
- Positive control (`programs/lensing/control_0826.py`): GaiaDR4-ULENS-0826 joint fit gives M = 5.46 +1.32 -0.91 Msun, D = 1.39 kpc,
  theta_E = 4.71 +- 0.39 mas (published 5.44 +0.82 -0.70 Msun, 1.51 kpc). Astrometry alone gives 5.6 Msun, so astrometry-first works.
- `programs/allsky/ingest.py`: reads 11 columns only; scan angle from the parallax factors plus the JPL Gaia ephemeris (3e-6 rad rms), time from
  transit_id (0.3 s rms). Validated against the archive columns on 25 stars: max position difference 0.0005 mas. Store about 62 GB.
- `programs/allsky/scan.py`: robust capped chi2 for 5p/7p/9p/lens/circular orbit. Output `data/allsky/stat/`, schema in the file header.
- `programs/lensing/inject.py`: injection recovery on real stars.
- Rate estimate (`rate.py`, local isolated BH density 1e-4 pc^-3, 10 Msun, u0 < 3, theta_E > 1 mas): 0.6 BH and about 7 NS events over the G < 16
  sample before efficiency. Most BH events are therefore at G 16 to 19, only reachable per source through DataLink (slow under load:
  10 sources in 115 s at 22:06 on Dec 21). Preselection for that channel: `programs/allsky/gs_select.py` (RUWE > 1.15, G < 19.4).
- First injections (9000): blind recovery (c5-cl > 60, c9-cl > 25) 25 to 80% for theta_E > 1 mas and u0 < 4.
- Foreground: about 1.6% of G < 16 stars look lens-like; mostly eccentric binaries with P = 3 to 7 yr caught at periastron. Discriminators:
  predicted light curve scatter must not exceed the catalogue G scatter, and a full Kepler fit (`refine.py`) must not do as well with e < 0.95.
  ULENS-0826 is mimicked only by e = 0.985 (fit limit); ULENS-0001 beats every orbit by 250 in chi2.
- 22:11 coordinator restart: all jobs survived. Downloads now chained by `programs/allsky/run_download.sh` (4 connections: gaia_source selection, then ingest),
  scan restarted from zero with a 3.5x faster code (`scan.py`, 878 grid points; logs data/allsky/{gs,ingest,scan}.out).
- Side quest (predicted luminous lenses, `predicted.py`, `lummass.py`; table 1 of 1911.02584): DR4 shows that most "position only" DR2 sources with the best
  predicted precision are bound companions (same parallax as the lens: L 820-19, L 601-78, G 217-32, HD 146868, HD 149192, HD 110833 ...), so those
  predictions are void. Genuine cases, epochs of the background star only: PM J08503-5848 (WD) M = 0.69 +- 0.45, Gaia 5334619419176460928 (WD)
  M = -0.42 +- 0.66, L 51-47 -4.0 +- 0.5 and L 230-188 -1.1 +- 0.2 (unphysical, systematics), Proxima source 5853498713181091840 -0.16 +- 0.06 with 1 to 2 mas
  outliers inside 4 arcsec (halo of the bright lens). Verdict: systematics limited, no Gaia-only mass above 2 sigma. Dead end unless the halo is modelled.
- `joint.py`: 5 ms joint astrometry + photometry fit with a mirror control (sg = -1: the star must fade instead of brighten). On 0826 it returns 5.44 Msun and
  free photometric amplitude k = 0.999 +- 0.015; the mirror lens is worse by 777 in chi2.
- `gdr4/tap.py`: 503 "server overloaded" replies are now retried.
- Note: 6 stale test files in data/lensing/ref/ (first stage-2 test); the live output is data/lensing/ref_v2/.
- 22:28 RUWE is useless for faint BH events: ULENS-0826 has RUWE 1.08 (median 1.07 for good DPAC events) and 40% of faint events have no RUWE (crowded-field
  pipeline). gs_ruwe is only used for image flags and photometric scatter of G < 16 stars. The faint channel is now an all-sky light-curve pass
  (`programs/allsky/photpass.py`, columns source_id, g_obs_time, g_mag of all 33,470 EpochPhotometry files, G < 18.8) with fadings as the control
  sample, output data/allsky/bump12/. Survivors then get DataLink epoch astrometry and the joint fit. First tests (62k stars): bumps/dips 1191/476
  with loose cuts, balanced (4 vs 3) for box > 12, chi2/n < 2, margin over constant/trend/sinusoid > 80.
- Order of downloads changed (run_download.sh): light curves first, then the rest of the G < 16 epoch ingest (1115 of 12435 files done).
- 22:36 `photpass.py` now also stores compact light curves of every star with G < 16.1 (`data/allsky/lc/`, about 6 GB) and the source_id ranges; `phot.py index` stopped.
- 22:45 `chan_a.py` replaces stage2/stage3 for G < 16: scan cut, light-curve filter, joint fit with real and mirror lens, Kepler only for joint survivors.
  Injections (9500 through the identical chain, u0 0 to 5, M 0.5 to 60): k = 1.00 +- 0.01 to 0.05 for u0 < 3.
- 22:56 FROZEN channel A cuts (`cuts_a.py`, dict C), set on injections and mirror lenses only, before looking at any real candidate:
  margin > 60, astrometric gain > 60 over 5p and > 20 over 9p, best non-lens orbit may not beat the lens by more than 15, light-curve gain > 30, chi2/dof < 2 (astrometry)
  and < 2.5 (light curve), |k - 1| < 3 sigma, sigma_k < 0.25, at least 4 epochs inside the event, tE > 0.05 yr, |u0| < 6.
  Efficiency for theta_E > 1 mas and u0 in 0-1, 1-2, 2-3, 3-4, 4-5: 0.63, 0.49, 0.30, 0.16, 0.03. Mirror (false alarm) detections: 0 in the first 33 files (0.27M stars).
- 23:10 First 379 files: base cuts give 68 real and 42 mirror detections, all but one real with predicted scatter < 7 mmag: 4 to 10 yr binaries
  with slightly correlated photometry. FROZEN tier 1 (`cuts_a.tier1`), defined on injections and mirror lenses: base cuts + 0.05 < M < 150 Msun, 0.5 < mu < 80 mas/yr +
  (predicted light-curve rms > 7 mmag or the lens beats every orbit astrometrically). Efficiency 0.63, 0.49, 0.25, 0.08, 0.02 for u0 0-1 ... 4-5; mirror detections 1 in 379 files.
- Faint channel: `faint.py` (select from bump12, BP/RP achromaticity from bulk photometry at 0.45 s per file, DataLink epochs in chunks of 8, joint fit). DataLink delivers
  only 10 to 30 sources per minute in total for all agents, so the achromaticity cut comes first.
- 23:22 Channel A on 737 files (6% of the sample): tier 1 gives 3 real and 4 mirror detections, base cuts 92 and 84: a null so far. Best real one, 4097487315379752576
  (margin 126), looks like an ordinary variable in the light curve. `look.py` plots a star, `vetstar.py` queries every DR4 variable, binary, spurious and neighbour table.
- Faint channel colour test: long dips are chromatic (BP deeper than G deeper than RP: dust or Be stars), true lenses must have equal amplitudes. Achromatic bumps with
  tE > 0.5 yr that are not in vari_microlensing exist (for example 2028596792934422400, G 17.0, kb 0.92 +- 0.10, kr 0.98 +- 0.03), but the first 38 with epoch astrometry
  show no centroid shift (theta_E below about 0.5 mas). `faint_loop.sh` keeps select, vet and joint running; `faint.py fetch 2` drains the DataLink queue (about 600 sources/h).
- 23:32 New channel O (`ogle.py`, `ogle_early.py`, `ofit.py`, `oall.py`): 16,935 OGLE-IV EWS events 2011 to 2019 (lenses.par and phot.dat from the public EWS pages), 1,973 with
  tE > 30 d, baseline I < 18.5 and a peak near the Gaia window plus 82 long early ones. Bulk GaiaSource cone search by HEALPix source_id ranges (`ogle.bulk_cone`, 298 files in
  4 minutes, no TAP) matches 1,602 targets. Only 19% of the events that peak inside the Gaia window are in vari_microlensing. OGLE gives tE, u0 and the annual parallax,
  Gaia epoch astrometry gives theta_E: together the lens mass. No paper found that does this for DR4 (2612.04044 and 2612.06217 use Gaia photometry only and say that OGLE
  data would help). Control: a negative theta_E is impossible, so fits with sign -1 measure the false-alarm rate. OGLE-2011-BLG-0462 is in the queue as the positive control.
- 23:45 Channel O extended with the OGLE bulge catalogue (1906.02210, 5,790 light curves) and the Galactic plane catalogue (2004.07289, 460) in `data/ogle/{maps,gd}` (`ogle_more.py`).
  `ofit.py` includes the light dilution and the motion of the blended centroid (VIM) with two free offsets. First checks against the DPAC theta_E: 2017-BLG-0019 0.71 +- 0.09
  (DPAC 0.74 +- 0.08), 2017-BLG-0074 1.56 +- 0.21 (1.72 +- 0.19), 2016-BLG-1125 0.49 +- 0.12 (0.54 +- 0.08): the two pipelines agree.
- OGLE-2011-BLG-0462 cannot serve as a control: its Gaia epochs start 2.9 yr after the peak and proper motion absorbs the tail (sigma theta_E = 26 mas). Events that peaked before
  mid 2013 are therefore useless in general; the list is ordered by the predicted theta_E precision.
- 23:56 KEY RESULT IN PROGRESS. The published DR4 dark-lens candidates (2612.06217) that OGLE also observed: 0521 Anubysia 5254312773454650880 = GD1382.18.3097, Erebysia
  5864390372320262144 = GD1262.09.28593, Lethysia 5877397384329104896 = GD1219.15.2476, Niflysia 5963748840026276224 = GD1081.21.615 (all four in the public Galactic plane
  catalogue, 2004.07289); Velysia 0323 = 2018-BLG-0417, Asphodelysia = 2017-BLG-1785, Yamisia 0371 = 2015-BLG-0448 (EWS only: check the OGLE usage terms before publishing).
  `variants.py` fits no blend / blend at a free offset (VIM) / blend at the source / luminous lens. For 0521 (gold BH candidate, published 8.5 +10.3 -2.9 Msun, piE 0.043) OGLE gives
  piE = 0.148 +- 0.025, so M = 2.6 Msun even without a blend, and a 50% blend offset by 7 mas is preferred by 71 in chi2 (3 parameters), with theta_E = 1.7 +- 0.6 mas.
  Control: for ULENS-0826 the same blend terms change nothing (M = 5.5 against 5.1 Msun, chi2 gain 1): that black hole survives.
- Null test (`oall.py --null`): shifting the OGLE light curve by whole years (keeps the annual parallax geometry) gives theta_E detections at dchi2 > 16 in 13% of the trials, 6% after
  scaling the errors to the best fit. Bulge astrometry has non-Gaussian noise: every theta_E needs the scaled chi2 and this per-event null.
- 23:57 `mc.py ev|source_id mode` samples the posterior (emcee, linear terms profiled, errors scaled so the best free-blend model has reduced chi2 of 1). 0521 with OGLE:
  free blend + VIM chi2 349.0, M = 1.6 (0.9 to 2.5), theta_E = 1.7 +- 0.8, P(M > 5) = 0.005; no blend chi2 409.8, M = 2.9 (2.1 to 8.9), P(M > 5) = 0.26, bimodal in piE;
  luminous lens chi2 397.9, M = 3.4 (2.7 to 4.3). The no-blend model, the only one that allows a black hole, is worse by 61 in chi2 for 4 parameters.
- 00:30 (Dec 22) `ofit.visits` merges the transits of one visit and `mlsv.py` profiles a common error per visit (sv) by maximum likelihood, separately with and without deflection, with light-curve
  masks shared by all models. Residuals of successive transits ARE correlated in crowded fields, so per-transit chi2 gains overstate theta_E. All 28 candidates of 2612.06217 rerun
  (`data/lensing/mlsv28.parquet`; dL = 2 ln likelihood ratio of theta_E): 0826 keeps dL 59 (no blend) and 54 (free offset blend), M 5.1 to 5.5. Everything else is below 26. With a free
  offset blend 0521 falls to 5 to 6 (and the blend is preferred by 33 Gaia only, 38 with OGLE), 0323 to 4 to 5, 0555 to 4 or 0 (sv 0.5 to 0.8 mas). Balorysia 4090441747947769856 keeps 15 to 25
  with M 2.2 to 2.4, theta_E 6.3 +- 1.0.
- Early hope for 2017-BLG-1785 (0555, apparent 5 to 6 Msun with OGLE) is dead: its astrometry has 0.5 to 0.8 mas visit noise and public OGLE data stop in 2017.8, before the peak. KMTNet (KMT-2017-BLG-2099)
  also covers only the 2017 wing. ZTF has no public light curve there.
- 00:25 `oscan.py` (all OGLE targets with epochs, visit noise profiled) and `oscan.py --null` (1,711 whole-year shifts), ranked by `rank_os.py`: score s = min(dL_v, dL_n), theta_E > 3 sigma in both models.
  s > 20: 7 of 379 events against 0 of 1,711 null trials; s > 9: 24 of 379 against 1.1% (4 expected). theta_E detections of OGLE events in DR4 epochs are real as a population.
  High-mass leads: 2016-BLG-1292 (not in the DPAC list, theta_E 5.9 +- 1.3, piE 0.06 +- 0.09), 2017-BLG-0687 (1.06 +- 0.13, piE 0.02 +- 0.10), 2018-BLG-0249 (2.2 to 4.3, piE near 0).
- 00:50 Posteriors (`mc.py`): 2016-BLG-1292 M = 4.8 to 7.5, P(M>3) = 0.78 to 0.94; 2018-BLG-0249 M unconstrained above 1. Both DIE on their own null: the light curve shifted by +1 yr
  gives dL 16 to 17 for 1292 and -1 yr gives 15 to 17 for 0249, as large as the real signal (14, 16). New rule: an event counts only if s exceeds 1.5 times its largest own null. 2018-BLG-0988 (dL 56 to 62,
  own null below 6) is clean: theta_E 1.72 +- 0.25, M = 0.77 (0.61 to 0.98).
- KMTNet public light curves (policy: free to publish after 1 July of the following year with citation) match 592 of the 2,158 targets (`data/kmt/match.parquet`).
- 04:20 NODE A READY: `nodes/dr4-black-hole-candidates-blend-test` (28 published dark-lens candidates; 0826 survives, 0521 needs an offset companion at ln BF 21, not a black hole). `nest.py` (dynesty, both u0 signs, analytic
  marginalisation) replaces `mc.py`; `boot.py` parametric bootstrap; `ownnull.py` whole-year null per event; verify.py is a separate implementation and agrees. EWS photometry is not used there (terms need permission).
- Chain: `ingest_chain.sh` now waits for photpass and then runs the G < 16 ingest. KMT light curves downloaded (595 dirs). NEXT: channel O with public data only (PUB=1), then channel A all-sky ranking with visit noise.
- 04:35 `chan_b.py`: channel B, astrometry-first search for lenses WITHOUT a photometric event (light curve only a veto; alternatives: jerk, eccentric Kepler to e = 0.985, scan-angle harmonics; visit-noise likelihoods).
  Cuts to be frozen on `data/lensing/b_inj.parquet` (lenses) and `b_orb.parquet` (binaries) before reading `data/lensing/jb/`.
