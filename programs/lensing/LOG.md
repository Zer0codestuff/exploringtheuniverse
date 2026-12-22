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
- 04:55 Channel B cuts frozen in cuts_b.py (margin 30 etc.): injected lenses 1087/40000 pass, binaries 0/20000. Now reading real data.
- 05:10 Channel B on the first 1,136 files (4.8M stars with 25+ transits): at the frozen cuts ONE star passes (1825551698600745728) and it sits at the edge u0 = 8 where injections are never recovered (a kink, not a lens);
  margin > 10 gives five, all with u0 > 4.9 and Kepler e at the 0.985 limit. The astrometry-first search is nearly background free. Injection efficiency is zero beyond u0 = 5, so the limit uses u0 < 5.
- 05:25 Running unattended: `ingest_chain.sh` (4,800 files/h), `scan.py 3` (2,700 files/h, needs restart if it stops before the ingest ends), `chain_o.sh` (KMT-only light curves, photometry, channel O with PUB=1 and null, then channel B, channel A,
  channel O with EWS). Milestones in data/lensing/chain_o.out. The faint DataLink fetch was stopped: all 1,214 OGLE/KMT priority targets have epochs.
- 05:50 The one blind channel B star is DEAD: a single visit off by 4.7 mas with a simultaneous photometric outlier in a crowded field (`kink.py`). Final vetting must drop the most influential visit and keep the margin.
- `density.py`: injections drawn from a real lens population (importance weights) through channels A and B together, for the space-density limits.
- 06:20 final_a.py: rule frozen (see its docstring) before running it on real channel A stars. density.py first pass: with zero detections the G < 16 sample limits compact dark matter of 10 to 30 Msun near the Sun to about 0.002 Msun/pc^3 (local dark matter 0.0105).
- 04:42 (real clock; stamps from "04:35" to "06:20" above were estimates that ran up to 2 h ahead) FIRST REAL HIT of the astrometry-first search. final_a.py on the first 1,124 files: mirror stars 0 of 6 pass, real 2 of 5 pass. **6054502667204629760** (G 14.96, l about 299, not in vari_microlensing): 17 mmag bump at 2017.05 and a
  0.66 mas centroid wobble at the same time, one lens fits both with k = 0.99 +- 0.06, theta_E = 2.06 +- 0.16 mas, tE = 37 d, u0 = 3.1, s = 58, own null 14. Second: 4097487315379752576 (G 15.86, theta_E 2.6, M about 4,
  s = 42, own null 16, but the star is variable). Vetting next (`nestA.py`).
- 04:52 Vetting of the two hits (`vimtest.py`, `nestA.py`, `compan.py`). A brightening neighbour (photocentre shift, no deflection) is excluded: astrometric chi2 for 6054502667204629760 is 23.2 (lens, one free amplitude) against 106.9 (blend at a free offset)
  and 180.3 (nothing), 53 visits; for 4097487315379752576 33.4 / 158.0 / 195.6, 28 visits. Masses without lens light: 1.15 (0.70 to 2.32) and 1.94 (1.16 to 3.89) Msun, P(M>3) = 0.10 and 0.26: NOT black hole claims, ordinary M dwarf or white dwarf
  lenses are allowed. Brightness ratio is achromatic within large errors (BP 1.21 +- 0.29, RP 0.73 +- 0.73; second 1.04 +- 0.21, 0.84 +- 0.13).
  Hypothesis for the first: the lens is a wide companion of the neighbour 6054502667204630656 (2.2 arcsec, G 17.0, plx 1.83): its relative motion predicts phi 1.73 and mu 25.1; the free fit has 1.53 +- 0.09 and 19.9. Fixing both and pi_rel costs 12.5 in chi2
  (3 constraints) and gives M = 0.54 +- 0.05. Suggestive only (best of 8 rotated directions; two neighbours tried; the same idea is rejected for the second star, chi2 239 against 104).
  Prior art: no blind astrometric discovery found (web, arXiv listing to 2026-12-18); 2609.10705 predicts about 300 DR4 events with a detectable astrometric signal, about 200 of them also photometric.
  `nest.py` now widens the u0 prior to +-5 when the fit has |u0| > 1.2 (it was +-2; the 28 events of node A all peaked photometrically with small u0).
- 05:03 Lens against a single orbit of ANY period (refine.kepler alone starts at 0.5 yr; `odd.first` adds starts from 10 days): visit-level 2 ln L, 6054502667204629760 none -152.9, lens -254.5, best orbit -238.1 (7 terms against 1);
  4097487315379752576 none -40.5, lens -93.6, best orbit -101.1 (P 3.75 yr, e 0.78): the second needs its light curve to be a lens. Every final candidate must pass this check.
- Step 3: `odd.py` (G < 13, motion not explained by one orbit: harmonics, cubic, two orbits, shuffled-residual null). First version reported about 19 two-orbit stars in 7 files; the best ones were ordinary 66 to 440 d binaries because of the
  0.5 yr start of the period grid. Fixed; old output in data/lensing/odd_old. Queued in `chain_3.sh` (after channel A: final_a mirror and real, then odd.py; milestones in data/lensing/chain_o.out).
- 05:07 `density.py` now applies the full frozen final_a filter (column pF), adds the solar reflex motion to halo lenses (checked: a point at the Galactic centre moves -3.13, -5.51 mas/yr, Sgr A* is measured at -3.16, -5.59) and a cored halo
  profile. The earlier limits of 0.0018 to 0.0023 Msun/pc^3 lacked both and are superseded; 5,000 draws per population are queued in `chain_3.sh` (data/lensing/dens_full.out). The 60-draw test has 40 to 60% errors, do not quote it.
- 05:58 Coordinator order: make 6054502667204629760 bulletproof (independent photometry, single-visit robustness, neighbour hypothesis with images, priority, mirror test on all scanned files), briefly the same for 4097487315379752576, then a node.
- 06:05 6054502667204629760 checks so far. (a) `robust.py`: gain of the lens over no lens 146, worst case with one visit dropped 107 (visit t = -0.140), over a brightening neighbour 71, worst 46; theta_E 1.97 to 2.09. (b) `common.py`: 773 quiet comparison stars in the same
  visits are flat to 0.6 mmag, so the bump is on the star; so is a FADE of 5 to 9 mmag at t = 1.7 to 2.25 (2019.2 to 2019.75): the source varies at the several mmag level, say so. (c) `blindpred.py` astrometry-only posterior (free piE, |u0| < 6): t0 = -0.508 (-0.550 to -0.466),
  photometry alone -0.454 +- 0.023; tE and height are degenerate with theta_E (peak 1.9 to 13.1 mmag), so motion forecasts time and duration well and height only loosely; the coordinator's 15.8 mmag / 1.02 is the best-fit point. (d) `chance.py`: 1 of 81,850 comparison
  light curves matches the forecast better (best gain), 0 for the posterior-mean gain. (e) NEOWISE: 20 to 60 mmag per visit, useless; VIRAC2 Ks: 254 epochs, none during the event (nothing between 2016.5 and 2017.4 except one night). (f) DPAC 2612.04044 sect. 3.1: "No astrometry-only candidates were passed to SOS".
  4097487315379752576 is an irregular variable (fades of 48 and 67 mmag) and fails the astrometry-predicts-photometry test: candidate only.
- 06:25 KEY: light of the lens in the raw 1D windows (`win_get.py`, `win_fit.py`: excess along-scan variance growing as (t - t0)^2 along the lens motion, against matched reference stars in the same visits). First pass with 29 references: flux fraction -0.0065 +- 0.005,
  so a main-sequence lens (a few % for M > 0.43 Msun, the 99% lower mass limit) looks excluded: the lens is probably a white dwarf, neutron star or black hole. Injection calibration and 120 references in progress. Source: Teff 6017 K, A_G 0.57 (GSP-Phot DR3).
  TESS sector 11 (TGLC): no periodic signal above about 0.6% (1 d term, scattered light). ASAS-SN light-curve server does not answer; OGLE GVS photometry of this star is not public.
- 06:29 Lens light, 77 references: f(1-f) = -0.0043 +- 0.0048 at the best-fit motion (injections recovered at 0.84); marginalised over the motion f < 0.0125 (95%), G_lens > 19.7. `dark.py`: evidence of a main-sequence lens over a dark lens 1e-3 (same mass prior), 0.03 for stars 1.5 mag underluminous with
  inflated noise. `nature.py` (population priors, assumed densities listed there): MS 0.5 to 1.3%, WD 52%, NS 20%, BH 27%; without the window test MS would be 77%. If a white dwarf: 0.71 (0.60 to 0.90) Msun at 820 pc. So: probably an isolated DARK REMNANT, class undecided.
  Predicted-event lists: Bramich 2018, McGill 2020 and Mustill 2018 have nothing within 1 arcmin; the Klueter lists need lens proper motions above 100 to 150 mas/yr and a catalogued lens. OB110462 (Sahu 2022, Lam 2022) was found photometrically; Stein 2051 B, Proxima, LAWD 37 were predicted.
- 06:30 `chain_main.sh` replaces chain_o.sh and chain_3.sh (both waiting shells were mine and are stopped; the files are kept for reference): channel A runs beside the scan as soon as the ingest ends, then B, final filter (mirror and real), density, odd.py, and the OGLE/KMTNet reruns last.
- 07:11 CORRECTION to the node nodes/first-blind-astrometric-microlens after the coordinator's PASS: the amplitude 0.91 (mine) or 1.02 (coordinator) of the "forecast" brightening was an accident of where the optimiser stopped. At fixed u0 the astrometry-only chi2 is flat
  (28.7 to 29.3) for forecast peaks of 1.5 to 64 mmag. The positions forecast the date (2017.027) and one duration per height; with the height matched the light-curve chi2 is 146 against 417 flat and 139 free. Verifier bug fixed as well (direction vector lost unit length when piE < 1e-6).
  Also: the chance-match test alone is passed by one of six mirror stars (6053429131564561536), so survivors need the neighbour and orbit tests. All five review points applied; numbers now follow verify.py. INGEST finished 07:01; channel A runs beside the scan. `forecast.py` = per-survivor test.
- 07:11 `chain_main2.sh` takes over from chain_main.sh after the scan and adds forecast.py (real survivors, all tier 1 mirror stars) before the density run.
- 07:57 Order: independent photometry 2016.75 to 2017.35, mirror-star mimic, automatic lens-light step, then scan results.

## 2026-12-22 08:05 DECam epochs inside the event of 6054502667204629760
- NSC DR2 and DECaPS1 (programme 2016B-0279) hold three r exposures at t = -0.446, -0.446, -0.444 (MJD 57773.302, 57773.303, 57774.292; forecast +14 to +16 mmag) and three g at t -0.198 to -0.179 (forecast +5 to +6), with baselines in 2014 May (NSC only) and 2016 March. Files data/lensing/decam/{nsc,decaps1}.csv, script decam.py.
- First ensemble result (cuts not tuned): r event minus baseline +11.8 +- 5.2 (8 arcsec aperture), +9.3 +- 5.2 (4 arcsec), +11.6 +- 6.5 mmag (PSF); about 10 percent of comparison stars do as much. Hint, not proof. g is uninformative.
- r exposure MJD 57461.290: NSC apertures have the target 48 mmag faint but PSF photometry of the same frame has it normal (-1.2). It is NOT saturation (stars of equal brightness are normal). Left out of the NSC fit after seeing it; including it would raise the amplitude (1.25), so leaving it out is the conservative choice.
- Next: choose radius, magnitude range, isolation on the comparison stars only (target hidden), then open the target once.
- 08:33 Ground-based photometry finished (order item 1). Recipe frozen on comparison stars with the target hidden (decam2.py, decam3.py), opened once: r +11.3 (4 arcsec), +14.6 (8 arcsec), +12.2 (PSF) mmag against +14 to +16 forecast; mean +12.7, 0 of 39 stars run as targets as bright (68% 3.7, std 6.2). Neighbour by PSF +27 +- 22 (needs +80): not the source.
  Other data in the window: DECam g (April) 0.5 +- 0.9 of the forecast; SkyMapper DR4 2017-03-11 (skym.py) -0.4 +- 0.95; ASAS-SN V3 public API (asn_get.py, asn_fit.py; dilution 0.39) -1.25 +- 1.2 (-0.58 without per-camera trends). Combined 0.67 +- 0.23, or 0.50 +- 0.34 with the full spread for r. A hint (1.5 to 3 sigma), NOT a confirmation.
  No epochs in window: VISTA, TESS, LCO, ESO (raw and phase 3), APASS (no rows). NEOWISE too coarse. ASAS-SN v1 form is behind a reCAPTCHA (not used), v2 catalogue list is empty. Not checked: ATLAS (its two telescopes of 2017 were in Hawaii, Dec -62 out of reach), MASCARA/bRing (G 15 far too faint), OGLE (public releases not searched for this star yet).
- False-pass rate (order item 2): the mirror star that passes (6053429131564561536) fades by 20 mmag for 1.5 years; quintic 144 against lens 220 for 59 visits; our star 190 against 92 (mimic.py). In the node beside 1 of 81,850.
- Order item 3: survivors.py runs vimtest, robust, nestA, win_get, win_fit, dark and mimic for every star in forecast_real.parquet; output data/lensing/surv/. To be inserted in the chain after FORECAST DONE.
- 08:36 chain_main2.sh (sleeping, mine) replaced by chain_main3.sh: same steps plus survivors.py after the forecast test.
- 08:40 survivors.py checked on the event star: 9 minutes, light < 1.26% (95%), same as before. Node verify.py run in full: passes. RESUME: wait for chain_main3.sh (data/lensing/chain_o.out), then read data/lensing/surv/summary.csv, final_*.out, forecast_{real,mirror}.parquet, dens_full.out, odd.out and write the all-sky node.

## 2026-12-22 09:56 New parallel project: weigh single stars by lensing (coordinator order)
- Plan: novelty check; own pair list from DR4 (lens pm > 100 mas/yr, all nearby white dwarfs, pulsars and isolated neutron stars; background sources with closest approach inside or near 2014.56 to 2020.05); shift forecast from real transits; DataLink epochs of the best 100 to 200 sources; one linear parameter (lens mass) on top of five; nulls by reflected or time-shifted lens path; light of the lens at small separation; stack of mass ratio for M dwarfs and white dwarfs. Files programs/lensing/weigh*.py, data/lensing/weigh/. All-sky survivors keep priority when the chain delivers.
- 10:51 New limits (3 processes, 7G): chain_main3.sh replaced by chain_main4.sh, which waits for channel B and then runs the same steps with 3 processes. Weighing project: nobody has published DR4 epoch masses of single nearby stars (arXiv listing, web, Flywheel mirror checked today; only predictions, e.g. Klueter 2020 with 13 masses better than 15 percent expected). Archive now limits anonymous jobs to 60 s and 50,000 rows: weigh_pairs.py works in source_id slices and uploaded batches.
- 10:56 Neutron stars closed (weigh_ns.py): 11 nearest with measured motion, best forecast shift 0.027 mas (RX J1856.5-3754 on a G 19.4 star at 3.5 arcsec); Gaia cannot weigh any.

## 2026-12-22 11:38 ALL-SKY RESULT of channel A (12,435 files; frozen final filter): 16 real stars pass, 2 mirror stars pass
- Mirror passes: 4096360346017930880 (LPV), 5341923543609871744 (own 23). Expected false share of the 16: about 2.
- 6 of the 16 are DR4 microlensing table events (blind recovery, positive control): 5842035376687579904, 4042375841302532608 (= OGLE-2018-BLG-0988, Gaia18ces), 5835099485607694848, 5882451358234169984, 5230425299224777088 (= Gaia19bcm), 4504428594756839168.
- Not in the DR4 microlensing table, Gaia Alerts, OGLE EWS, KMTNet lists, Flywheel or local papers. Clear parallax events by eye (newlook.py, data/lensing/newlook.png): 5913863963069914368 (70 mmag, late 2016), 1823388856154896768 (520 mmag, 2018), 4048964900863796992 (290 mmag, 2017, red giant flagged LPV). Low bumps of 10 to 15 mmag: 1784457073519965824 (G 12.8, 2017.8), 1995583578305878528 (G 13.3, 2019.5), 2934883545734923392 (G 15.9, 2019.2). Plus 6054502667204629760 and the irregular 4097487315379752576. Not convincing: 5639688987654007808, 5860090560255130624 (flat or noisy light curves).
- forecast_real.parquet done for all 16. chain continues with mirror forecast, then survivors.py on all 16.
- Weighing project: pairs.parquet complete: 155,605 lenses, 174,842 pairs, 166,688 background sources.
- 12:21 Survivor vetting so far. Forecast test: 11 of 16 real pass (chance below 1e-3 at best fit and on average, lens better than any orbit), 0 of 33 mirror tier-1 stars (thresholds written down after seeing the table: say so).
  New events: 1784457073519965824 (G 12.8, thE 1.25 +- 0.13, M 0.93 (0.57 to 1.86), gain over neighbour 37, G/BP/RP slopes equal); 1995583578305878528 (G 13.3, thE 1.20 +- 0.13, M 0.49 (0.32 to 0.86), over neighbour 51); 2934883545734923392 (G 15.9, thE 1.79 +- 0.22, M 0.97 (0.52 to 2.26), over neighbour 38, lens light 0.0023 +- 0.0031 where a normal star gives about 4 percent: DARK candidate); 1823388856154896768 (thE 1.05 +- 0.09, M 0.49 +- 0.04, over neighbour 130). VSX lists the last as a ZTF semiregular variable (281.9 d): misclassified lensing event. No other match in VSX, VizieR microlensing tables (DR3 table J/A+A/674/A23 included), alerts, EWS, KMTNet.
  win_get.py: reference field now grows to 1.7 degrees for bright stars; win_fit.py saves its table before the injections (they crashed for some stars).
- Weighing: rank.parquet (clean nearby lenses only): forecast total S/N 6.9 over all pairs (MS 5.4, WD 4.2), no single star above 3 sigma. weigh_fit.py 250 running (archive slow).
- 12:36 5913863963069914368: M 0.47 +- 0.05 (thE 1.25, light-curve parallax). 2934883545734923392: lens light < 1.4% (95%), evidence normal star / dark 0.22: NOT decisive; its light curve alone is no better as a lens (157) than as a quintic (146): weakest of the new ones. Light-curve shape with final parameters: 1784457073519965824 lens 40, quintic 105, flat 190 (47 visits); 1995583578305878528 lens 142, quintic 181, flat 345 (67 visits).
- Gaia archive returns 503 at times: survivors that failed on it (4042375841302532608, 5842035376687579904, 4048964900863796992) and the lens-light step of the two bright stars are queued again (retry.sh, output data/lensing/surv_retry.out).
- RESUME: read surv/*.txt, dens_full.out, odd.out; write node nodes/position-led-microlensing-dr4/ (title idea: events missed by the DR4 microlensing table, found from positions). Weighing: weigh/fit.out then stack.
- 13:02 KEY: 1823388856154896768 CONFIRMED by ZTF (ztf_test.py, SNAD DR light curves, data/lensing/ztf_1823.png). Lens model fitted to Gaia only predicts 3,405 ZTF exposures from 2018 April on; amplitude relative to prediction 0.990 +- 0.009 (g 591), 1.008 +- 0.008 (r 591), 1.003 +- 0.016 (g 592), 1.081 +- 0.012 (r 592, field systematics); flat and quintic fail by thousands in chi2. VSX/Chen 2020 "semiregular" label is wrong.
- Next: same test with ASAS-SN V3 API and ZTF for the other events (indep_get.py, indep_fit.py): Gaia-only posterior, one amplitude, comparison stars as null.
- 13:11 5913863963069914368 CONFIRMED by ASAS-SN V (indep_fit.py): 1.02 +- 0.15 of the Gaia-only forecast (25 comparison stars, none as high).
- 13:27 KEY: 1784457073519965824 (13 mmag at G 12.8) CONFIRMED: ASAS-SN V 1.16 +- 0.25, g 1.14 +- 0.56 of the Gaia-only forecast, 0 of 36 comparison stars as high; all series 1.15 +- 0.23 (ZTF adds nothing: starts after the peak).
- 13:38 KEY: 1995583578305878528 (9 mmag at G 13.3) CONFIRMED: ZTF g 1.00 +- 0.30 (0 of 26 as high), ZTF r 0.63 +- 0.18 (0 of 25), ASAS-SN g 0.77 +- 0.65; all 0.74 +- 0.15 of the Gaia-only forecast.
- 13:48 Weighing, first fit of 201 pairs (weigh/fit.parquet): real mass errors are 1.84 times the forecast, so the whole sample reaches only S/N 3.7. Mean mass ratio: standard cut -1.14 +- 0.33, 3 times wider cut 1.58 +- 0.58 (109 pairs, chi2 143); 90 degree null -1.33 +- 0.40 with chi2 541 for 201: SYSTEMATICS (light of the lens in the window; Proxima gives -0.18 +- 0.07 at 3.7 arcsec). No mass can be claimed. Pause; all-sky node first.
- 13:56 retry.sh and its survivors.py run stopped by me (process limit; what remained was not needed). Node in preparation: nodes/position-led-microlensing-dr4 (node7_export.py).

## 2026-12-22 14:17 Node nodes/position-led-microlensing-dr4 written (content.md, node.json, verify.py, figure1.png)
- Independent verify.py (output data/lensing/verify7.out), ground brightening over Gaia-only forecast: 1823388856154896768 1.01 +- 0.01; 5913863963069914368 1.11 +- 0.15; 1784457073519965824 1.18 +- 0.20; 1995583578305878528 0.78 +- 0.15; 4048964900863796992 0.93 +- 0.40 (weak, 10% of the light in the aperture); 2934883545734923392 0.8 +- 2.4 (no information).
- 77,326,234 stars in the 12,435 files of the store. Mirror tier 1: 33 stars, 2 pass final_a, 1 passes the forecast test (an orbit fits it better), 0 pass both.
- Priority: seven positions not in Mroz 2020, Rodriguez 2022, Medford 2023, Zhai 2023 (ZTF event papers). MOA alert pages unreachable (4048964900863796992 in the bulge remains unchecked there).
- density.py still running since 13:39 (3 processes); it then hands over to odd.py. RESUME: read dens_full.out, write the limits, read odd.out; then the weighing systematics.

## 2026-12-22 14:54 Coordinator: node accepted. New orders: density limit, large theta_E hunt, faint long events. FINDING: real efficiency of channel A is far lower than injected
- Node texts revised (six events and one candidate, date test added to verify.py: best shift 0.0 yr for 1823, 1784, 1995, -0.2 for 5913; yield against 2609.10705; GAME cited).
- known_eff.py: of the 40 DR4-table events with G < 16 and DPAC theta_E S/N > 5, 26 reach the joint fit, 7 pass tier 1 and 5 the final filter (12%), against 60% for injections at u0 < 1. Losses: reduced chi2 limits (real errors are larger than successive-difference noise),
  circular orbit better than the parallax-free scan lens, cl < 4 n, box filter of photpass (only 34% of the 1,360 table events are in bump12). So the injection-based density limits must be scaled down, and a looser second pass should find several times more events.
- cuts_v2.py (tier 2, frozen on table events and mirror counts) + final2.py (unchanged final rule). Then: second preselection from scan + light curves for the stars lost before the joint fit.
- 15:10 chan_c.py: light-curve-led second pass over all G < 16 stars (local light curves; shape ratio > 2, positions follow the shape in some direction, joint fit). On the table events 36 of 40 reach the joint fit and 26 pass tier 3 (channel A: 26 and 7). tier 3 frozen in cuts_v2.py. chain5.sh replaces chain_main4.sh after the density run:
  final2 (ja20, tier 2, mirror then real) -> chan_c over 12,435 files (about 4 h) -> final2 jc (tier 3) -> odd.py. Outputs data/lensing/final2_{mirror,real}[_jc].parquet, jc/, milestones chain_o.out.
- 15:05 Queued behind the density run: chain5.sh (2 processes: final2 ja20, chan_c, final2 jc, odd.py) and long.sh (1 process: long_events.py get, fit; 578 published events with tE > 60 d; data/lensing/long/). density2.py written (efficiency of the two-pass search, with white dwarf and
  main-sequence lenses as a check against the events really found); run it after chan_c. RESUME: dens_full.out -> limits; final2_*.parquet -> forecast.py for the passes -> ground data; long_events.py rank -> nest.py for heavy ones.
- 15:06 density.py stopped on the coordinator's order (it writes only at the end, so nothing was saved; 62 CPU minutes per process). chain5.sh and long.sh start now. density2.py after chan_c.
- 15:08 CORRECTION in the all-sky node: three rows of the Einstein radius comparison carried the wrong star. Right: 4504428594756839168 1.66 +- 0.18 against 1.55 +- 0.11; 4042375841302532608 1.39 +- 0.12 against 1.53 +- 0.10; 5230425299224777088 (Gaia19bcm) 1.09 +- 0.10 against -0.14 +- 0.06 (DPAC chi2/dof 6.9). Values from final_a_real.parquet.
  Completeness (5 of 40) and the tag-and-recapture extrapolation (DR4 list lacks 41 +- 20 events of this strength at G < 16, independence assumed) added to the text and summary.

## 2026-12-22 15:25 FROZEN FORECAST for the second pass (galmodel.py seed 1, 64,125 real stars; written before final2 results of table jc exist; from final2_real of ja20 only the number of passes has been seen)
- Standard Galaxy: MS 0.081 per pc^3 (Kroupa masses 0.08 to 1.1), brown dwarfs 0.02, white dwarfs 0.0047 (0.62 +- 0.12 Msun), neutron stars 1.0e-3 (= 1e9 in the Galaxy, scale height 500 pc, 200 km/s per axis), black holes 1.7e-4 (= 1e8, scale height 300 pc, 60 km/s, 5 to 40 Msun, slope -2.3). Disc lenses only.
- Detectable events (theta_E S/N > 5, light-curve gain > 50, ratio > 2, 3 epochs) among 77.3M stars at 100% completeness:
  theta_E 0.2-0.5: 1.7; 0.5-1: 18.0; 1-1.5: 17.5; 1.5-2: 10.5; 2-3: 7.7 (MS 4.7, WD 1.0, NS 1.0, BH 1.0); 3-5: 4.5 (MS 2.4, WD 0.4, NS 0.3, BH 1.3); > 5: 2.4 (MS 0.6, WD 0.1, NS 0.05, BH 1.6).
  By type: MS 44.3, BD 0.4, WD 7.4, NS 5.4, BH 5.0 (4.6 with the peak inside the data); sum 62. Independent check: 40 table events + 41 +- 20 missed = 81 +- 20 by tag and recapture. The model agrees with that without tuning.
- RULE: prediction for the second pass = these numbers times f, f = share of the 40 strong table events recovered by the union of tier 1, 2 and 3 after the final rule. With f near 0.5 expected: 31 events in all, of which 2.5 black holes (chance of none 8%), 2.7 neutron stars, 3.7 white dwarfs; 3.4 with theta_E > 3, 1.5 of them black holes.
- Main uncertainties: black hole number (1e7 to 1e9) and scale height (300 to 1000 pc) scale the BH column directly; real completeness for long events; light of MS lenses above 0.7 Msun is ignored (overestimates MS).
- 15:31 final2 on ja20 (tier 2) done: 46 real pass, 10 mirror pass; 13 are table events (12 of the 40 strong ones, 30%, against 12% before), 7 are the earlier new events or rejects, 26 are NEW. Best: 6094197820076279936 (G 14.7, peak 1.25 mag in 2015.8, theta_E 2.24 +- 0.15, M about 0.8, own null 0, orbit worse by 13);
  4379409552792501376 (G 15.5, 72 mmag, 2017.7, theta_E 2.91 +- 0.14, piE 0.01 to 0.06, so M 26 to 36: HEAVY candidate, only 3 epochs in the event). Table data/lensing/pass2.parquet. Large theta_E with own null above 30 (4 to 17 mas) are slow variables with orbits: not events.
  (final2 wrote source_id as float when it started from nothing; repaired from the joint table, code fixed.) ground_auto.py = automatic Gaia-only fit, forecast, ASAS-SN and ZTF test with comparison stars and time slide; reproduces 1995583578305878528 and 5913863963069914368. Running on 8 stars (data/lensing/auto1.out).
- Item 3c: VSX queried again (only 1823388856154896768 listed); SIMBAD search pages return 404, its name resolver knows none of the seven Gaia names; MOA lists of 2016, 2017, 2019, 2020, 2021 from web.archive.org: nearest event to 4048964900863796992 is 49 arcmin away.

## 2026-12-22 15:53 KEY: 4379409552792501376 may be a massive dark lens (neutron star or black hole)
- G 15.5, l 17.5, b 25.1. Found by the second pass. Gaia only: position chi2 533 without lens, 334 for a brightening neighbour, 10 for a lens (34 visits); theta_E 2.92 +- 0.13 mas, tE 74 d, u0 1.04, peak 0.32 mag in 2017.7, piE 0.14 (0.08 to 0.21): M = 2.6 (1.7 to 4.7) Msun. ASAS-SN V confirms the brightening: 1.06 +- 0.05 of the forecast, time shift 0.0 yr.
  ZTF tail 1.5 +- 0.2: it will tighten piE. In no list (priorart2.py: Gaia Alerts, EWS, KMTNet, MOA, ASAS-SN, VSX, DR4 tables). Next: joint fit with the ground data (joint_ground.py), light of the lens, blends.
- Also confirmed: 6094197820076279936 (3.5 mag at peak by the model, ASAS-SN V 1.02 +- 0.02, theta_E 2.24 +- 0.20, M 0.77 (0.71 to 0.84); VSX lists it as ASASSN-V J140509.49-475134.9, "YSO": another misclassified event). 3080710501610459776 (ASAS-SN V 0.82 +- 0.05, g 0.90 +- 0.06, ZTF 0.88 and 0.94 +- 0.01, dates right; theta_E 1.23 +- 0.20, M 0.29).
- 16:04 4379409552792501376, joint_ground.py (Gaia + ground light curves): Gaia + ASAS-SN M = 2.7 (1.8 to 5.0), piE 0.13; adding ZTF (tail from 2018.2) M = 1.5 (1.2 to 2.1), piE 0.24 (0.17 to 0.30), 95% 1.0 to 3.4; with free light of the lens 1.8 (1.3 to 2.5), lens light < 42% (95%), so a normal star of that mass at 1.2 kpc
  (G about 14 to 14.5) is excluded: DARK lens above 1 Msun. Third-party point: SkyMapper DR4 z on 2017-09-07 is 0.330 +- 0.017 mag brighter than its baseline (skym_series.py, ensemble zero points), NEOWISE W1 in 2017.63 0.24 +- 0.04 mag: achromatic from 0.5 to 3.4 micron. SkyMapper 2018 April to June also shows a tail of 15 to 20 mmag.
  Alternatives to test: close pair of white dwarfs or K dwarfs, massive white dwarf. auto_list1 done for the first three stars, others running.
- 16:14 4379409552792501376 joint result with all data (Gaia, ASAS-SN, ZTF, SkyMapper, NEOWISE): theta_E 2.91 +- 0.13 mas, piE 0.24 (0.17 to 0.29), M = 1.5 (1.2 to 2.1; 95% 1.0 to 3.5) Msun with a dark lens; 1.7 (1.3 to 2.5; 95% 1.1 to 4.1) with free lens light. Lens at about 1.2 kpc (1.0 to 1.6). dark4379.py: no posterior sample allows a single normal star
  (it would be brighter than the whole image), two equal stars 0.3 to 2% (15% if 1 mag underluminous), three 20 to 40% (not realistic, but light of the lens < 37% only). NEXT: raw-window light test (survivors.py 4379409552792501376) to exclude pairs; population odds white dwarf / neutron star / black hole / white dwarf pair; own node.
- Process limit: between 15:43 and 16:05 up to 5 of my processes ran at once (chan_c 2, long_events get, ground_auto, joint_ground). chan_c was then paused (SIGSTOP) until joint_ground ends and resumes by itself.
- 16:19 then_auto.sh: after survivors.py, ground_auto on 11 more new stars (auto_list2.txt), with the epoch download paused meanwhile.
- 16:33 Window light test of 4379409552792501376: the automatic run (survivors.py) FAILED (2 reference stars, 0 usable visits); its line "f95 0.0, ms_dark nan" is meaningless, do not quote it. Repeated with wider references
  (win_get.py env DG=.7 DC=.3 NRAD=4: 29 stars, 23 usable; win_fit.py NOVIS=1, no visit correction): lens light f(1-f) = 0.015 +- 0.030 (scatter of 23 reference stars 0.028), injections recovered at 82%. So lens light < about 9% (95%).
  Class odds (odds.py, Galactic densities and motions, window light included; prior dependent): close pair of white dwarfs 0.43, neutron star 0.42, pair of normal stars 0.07, single white dwarf 0.06, black hole 0.02, single normal star 0. So: compact remnant(s) 0.93, neutron star NOT proven.
  Without the window light the pair of normal stars is 0.42: the light test carries that result. Decisive test: imaging. Lens and source are now about 120 mas apart (13 mas/yr since 2017.7); a pair of K dwarfs would be about 2.5 mag fainter than the source in G and closer in K.
- 16:33 Item 3d: pub28.csv (28 published dark-lens candidates, DR4 best fits), pub28.py get|table, runs by itself after auto2 (then_pub28.sh, marker PUB28 DONE). Events cut by the DR4 span: 1863548552693642496, 4258874624245218304 (ZTF), 4135677580466393216 (ASAS-SN), 4089281071809783424 (OGLE only).
- 16:43 4379409552792501376, ZTF tail checked (tail4379.py): the 2018 season is 17 (g) and 14 (r) mmag above later seasons; 30 comparison stars shift by 3.2 and 2.0 mmag (robust scatter; rms 10 and 12 from a few outliers): the tail is real. Joint fit with a free 2018 ZTF zero point with those priors (joint_ground.py env SYSG, SYSR; files joint_*_sys.parquet):
  ADOPTED MASS 1.89 (1.40 to 3.01; 95% 1.14 to 5.8) Msun dark; 2.14 (1.56 to 3.31) with free lens light. P(M<1.4) 0.16 / 0.08. Earlier value 1.51 trusted ZTF's zero point too much. Class odds now: neutron star 0.45, white dwarf pair 0.38, black hole 0.10, normal pair 0.03, single white dwarf 0.03.
- New event 5841168686662021632 (auto2): Gaia only, lens 47.9 against neighbour 90.6, theta_E 1.17 (1.01 to 1.33), M 0.16; no ground survey available: unconfirmed.
