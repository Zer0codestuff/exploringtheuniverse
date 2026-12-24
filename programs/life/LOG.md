# Program `life`: signs of life or technology in public data

Rules: `AGENTS.md` plus the stricter evidence rules of this program: never claim life or technology; state the anomaly, its significance
after the look-elsewhere effect, the natural explanations tested and those still open. Freeze selection and statistic before looking at a
ranked list. Report a serious candidate to the coordinator at once.

## 2026-12-23 Phase 1: what exists already

The field was combed in December 2026 by several AI-run repositories. They are not peer reviewed, but the same data must not be done again
at the same depth. Copies of their ledgers: `data/life/ext/` (git-ignored).
- `rpinho/aliens` (45 releases, 112 small studies): laser lines in 1.0 M single DESI DR1 exposures (236,840 stars), GALAH fission products,
  industrial gases in 323 JWST spectra, Dyson 100 pc FGK, deep dimmers in ZTF and Gaia DR4 VariSummary, Enceladus INMS, Mars methane, Venus
  phosphine, Titan, K2-18 b / TOI-270 d / LHS 1140 b, POSS transients, Hephaistos in SPHEREx, asteroid colours and glints.
- `CharlesCNorton/seti-tools` (about 100 approaches): laser lines in HARPS, ESPRESSO, UVES, FEROS, SOPHIE, APOGEE, GALAH, LAMOST MRS, CARMENES and
  Gaia RVS (2363 FGK stars within 75 pc), industrial gases, cold shells, clockwork flares, transit shapes, short-lived elements.
- `jonathanmaxberman/seti-public` (10 searches): Gaia DR4 epoch RVS laser lines for 1711 stars of the Earth transit zone, CCD spike flags for 44,112
  stars within 50 pc, IR-only steps, NEO kicks, Hephaistos co-motion.
- `Skitourer/gaia-technosignatures`: planned, in progress: DR4 epoch photometry plus WISE, SN 1987A ellipsoid.
- Journals: Project Hephaistos IV (arXiv:2607.09460, JWST: candidates D and E are background galaxies), archival diagnostics (2607.03619: A, B, C, G,
  H, J contaminated); K2-18 b DMS not significant in joint reanalyses (2501.18477, 2505.13407); HARPS laser search, 2821 stars (2508.08628);
  Keck laser search, 5600 stars (1704.02535). DPAC treats emission lines only for G_RVS < 13 and natural lines (2612.06096).

### Ranked table

FA = expected false alarms after the planned vetoes. Rank = decisive answer x importance x novelty.

| # | Search | Positive | Natural imitators | Positive control | FA | Sample against earlier | Done with same data? | Hours |
|---|---|---|---|---|---|---|---|---|
| 1 | Unresolved emission line in all 250 M combined RVS spectra, then in the single visits | one line, as narrow as the instrument, fixed wavelength, every visit, zero offset from the star | cosmic rays, neighbours' emission lines, Ca II, Paschen, N I, [Fe II] cores, background galaxies | injection into spectra; natural narrow lines; background galaxies | below 1 per 1e11 trials (empirical scatter in the error array, epoch test) | 250 M stars against 0.24 M (DESI): 1000 times | only 2363 + 1711 stars | 15 |
| 2 | Common wavelength: stack of all line peaks and dips in the frames of the Sun, the star and the Galaxy | excess of emission peaks at one wavelength without a natural line | natural lines (star frame), detector (barycentric frame) | Ca II, DIB 862 nm | set by the dips | first of its kind | no | 3 after 1 |
| 3 | Pulsed or part-time lines: 9 TB of epoch RVS spectra of bright stars | line in at least 2 visits, absent in the mean | cosmic rays, flares, neighbours | injection | about 1 | 100 to 1000 times | 1711 stars | 40 |
| 4 | Grey missing light: DR4 distance + spectrum against brightness, with WISE heat | main-sequence star, too faint by the same factor in all colours, with matching waste heat | wrong parallax, binaries, metal-poor stars, edge-on discs, background galaxies | edge-on discs, injected swarms | many (background galaxies) | 10 times Suazo et al. | planned by others | 20 |
| 5 | Neighbouring dimmers: deep aperiodic dips in DR4 photometry, clustering in space | group of KIC 8462852-like stars away from young regions | young stars, dust clouds, crowding | Orion, Taurus dippers | many | 400 M stars | partly (rpinho, VariSummary) | 20 |
| 6 | SETI ellipsoid with DR4 epoch photometry | flash or line at the predicted time | flares | off-time | near chance | small | planned by others | 10 |
| 7 | Joint retrieval of all temperate JWST planets | same biological molecule in many planets, others absent | methane, haze, detector offsets | WASP-39 b | about 5 percent | 6 planets | partly | 60, not decisive with public noise |
| 8 | Vanished or new stars in Gaia visits | star absent in later visits, present before | long-period and cataclysmic variables, crossmatch errors | novae | high | 2.8 G sources | rpinho partly | 20 |
| 9 | Enceladus, Mars | complex organics | abiotic chemistry | none | not decisive | same data | yes | 40 |
| 10 | White dwarfs with industrial element patterns | alloys or refined elements | natural differentiation | core-rich debris | high | about 1000 stars | GALAH and PEWDD partly | 15 |
| 11 | Earth transit zone in radio data | narrow drifting line | interference | Voyager 1 | high | few stars observed | yes | 30 |
| 12 | Waste heat, dimming, missing light against position in the Galaxy | patch or front | dust, scanning law, metallicity gradient | open clusters | systematics limited | large | no | 30, needs 4 or 5 |

Decision: 1, then 2 (free by-product), then 3. Reasons: Gaia sees no sky lines, which dominate the ground-based searches; the error array
of the combined spectra is the measured scatter between CCD exposures, so one cosmic ray cannot give a high signal to noise; the wavelength of a line
in a slitless spectrum shifts by 0.146 km/s per mas of offset along the scan, so the visits locate the emitter relative to the star.

### Facts about the RVS data (Sartoretti et al. 2026, arXiv:2612.05093, checked on the files)
- `Gaia/gdr4/Spectroscopy/RvsMeanSpectrum/`: 6535 files, 1.77 TB, 250,022,156 spectra, 961 bins of 0.025 nm (846 to 870 nm), about 45,000 spectra a file.
  Stream speed 115 MB/s, decoding 0.5 s a file: 5 hours in all.
- Combined spectra are in the frame of the star (`combination_method` 2: one constant shift; 1, brighter than G_RVS 12: shift of each visit;
  0, emission-line stars: none). Mean, not median, of the CCD spectra. `flux_error` = scatter / sqrt(n) for each bin.
- Not covered: sources with one visit, assumed SB2 stars, stars without spectrum.
- Epoch spectra (barycentric frame): DataLink for all, bulk only for the golden sample (9 TB).

## 2026-12-23 Search 1: laser lines in all combined RVS spectra

Code (`programs/life/src/`): `rvsio.py` (read files), `linefind.py` (statistic), `mkbasis.py` (stellar basis), `stream.py` (full stream), `inject.py`
(injection), `devtrain.py`. Development set: every 100th file (65 files, `R.files().dev`); eleven of them kept in `data/life/raw`.
- Basis: 40 components from a clipped PCA of 72,163 development spectra with S/N > 25, plus 12 smooth cosines. Residual scatter of the training spectra
  is 0.95 to 0.97 times the published error up to S/N 200, so nearly all structure is described.
- Development result (380,000 spectra): the statistic behaves like Gaussian noise. Above 7 sigma 43 peaks and 180 dips. By eye the
  peaks are Ca II cores and known-type emission in stars with S/N > 25, or spectra with fewer than 12 CCD spectra; not yet checked one by one.

### FROZEN 2026-12-23 15:02, before any file outside the development set was read
(written to this log in the command that then started the stream; the times first noted here, 15:05 and 15:06, were guesses and are corrected from the file times)
- L1 selection: emission peak with S3 >= 7 (S3 = matched filter with the instrument width, 3 bins), S3 > S1 (not a single bin) and S3 > S8 (not
  broad), at least 12 CCD spectra, not `is_contaminated`.
- L2 natural lines: in the frame of the star, any peak within 3 bins (0.075 nm) of a wavelength where the peaks of all stars pile up, or of a listed line
  (Ca II triplet, Paschen, N I, Fe II, [Fe II], O I, He I, C I, Mg I), is natural.
- L3 visits: amplitude at the fixed wavelength in each epoch spectrum. Both random halves of the visits above 3.5 sigma, amplitude not carried by one
  or two visits (sum without the two strongest above 5 sigma), offset of the emitter from the star (from wavelength against scan angle, 0.146 km/s per
  mas) compatible with zero.
- Null: dips passing the same rule (sign reversed), and random wavelengths in the epoch test.
- Injection (`inject.py`, development files): lines of expected S 12 pass L1 in 90 percent, of 15 in 95 percent. The template fit costs 1.8 sigma. S 9 passes in 54 percent.

### Stream (started 15:02:26, about 3.9 s per file, 7 hours)
`stream.py k 3` for k = 0, 1, 2, detached, resumable: a file is done when it is in a `out/stack/*.npz` list and has `out/star/<file>.parquet`. Restart with
`programs/life/src/run_stream.sh`. Output in `data/life/out/`: `star` (every star: S/N, chi square, strongest peak and dip with bin and width, magnitude, template
temperature, 52 coefficients when S/N > 10), `peak` (all |S| >= 4.5), `spec` (full spectra of |S| >= 6 or chi square > 1.6 at S/N > 3, and a random 1 in 2000),
`stack` (weighted residual sums: A[class, frame star/Sun, (wr, w, emission count, absorption count), bin], class = (teff bin x 2 + giant) x 5 + S/N bin;
B[HEALPix level 4 cell, velocity valid/invalid, (wr, w), bin] in the frame of the Sun).
- 15:23 the shared 18 GB memory slice overflowed; the kernel killed worker 2 and the epoch collector. Memory per worker cut from 3 to 1.6 GB (chunks of 5000 spectra, one file
  waiting). Restarted 15:27. After any stop: `programs/life/src/run_stream.sh` (three workers) and `programs/life/src/run_epget.sh` (epoch spectra of lone peaks). Logs `data/life/log/`.

### First look at 325 of 6535 files (after the freeze; the L1 rule is unchanged)
- L1: 486 peaks, 1613 dips. Most faint "lone" peaks are broken spectra: in a section of the spectrum one badly deblended CCD exposure dominates (flux = error, both tens of times
  too large), and the good bins between look like structure. Quality cut added after the look, same for peaks and dips (`vet.py`): 90th/10th percentile of the error within
  +-20 bins < 1.8, and fewer than 3 percent of the bins with an error off the median by more than a factor 2.5. Bins below 846.5 and above 869.7 nm dropped (edge defects).
- Velocities near +-600 to 980 km/s flagged invalid: the DR4 velocity code locks its Ca II absorption template onto Ca II EMISSION one gap away. `vet.py` finds the triplet at free velocity (`vtri`):
  these are emission-line stars (young accreting stars, cataclysmic and symbiotic stars) fainter than the G_RVS 13 limit of the DPAC emission-line module. By-product catalogue.
- `lone()` = good peaks of stars without the triplet and more than 0.08 nm from a listed line. The list in `natural.py` has more lines (Fe I, Ti I, S I, Si I, Cs I) than the frozen text; the peaks it removes
  must be looked at separately before any limit is quoted.
- Narrow common features in cool, hot and B stars: 868.42 nm in late B stars (emission, 1 to 3 percent), 848.65 nm in two cool stars in Carina, 850.28 nm absorption in O stars (C III).
- Stack of residuals in the frame of the Sun shows the interstellar band at 862.3 nm at a depth of 0.002 with noise 1e-4 after 240 files: the full stack reaches about 2e-5, good for unknown weak bands.
- Epoch spectra: DataLink was failing at 15:15 (errors 500). The bulk golden sample has them for stars up to about G 16 (`gsget.py`, 2.5 s per star by row group). `eptest.py` runs the L3 test.
- Transmitter model (`limits.py`): RVS collecting area 0.34 m2 from the zero point; a line of expected S 12 at G_RVS 14 with 60 CCD spectra is 4.9e-18 W/m2, that is 0.44 MW through a
  diffraction-limited 10 m mirror at 100 pc.
- Memory: arrow and malloc fragmentation grew the workers to 2.5 GB; now memory is returned after each file, cap 3.5 GB, stacks written every 15 files. Restarted 15:41.
- A real narrow line is not eaten by the cosmic-ray cleaning: in 109 strong natural peaks the number of CCD spectra in the core is 0.99 (minimum 0.91) of that beside the line.
- `power.py` (needs `data/life/plx.parquet`: 19.4 M stars with valid velocity and parallax > 1 mas from the bulk file): median power that would have been seen (S 12, 10 m mirror): 22 kW within 25 pc,
  78 kW at 25 to 50 pc, 0.27 MW at 50 to 100 pc, 1 MW at 100 to 200 pc, 5 MW at 200 to 500 pc, 20 MW at 500 to 1000 pc (from 1/15 of the data).
- `faint.py`: lone faint peaks with the visit test. In 476 files about 15, nearly all with S 7.0 to 7.7 and 17 to 42 CCD spectra: tails of the small-number statistic, to be compared with the dips.

## 2026-12-23 Search 3: narrow lines in single visits (part-time or pulsed lines)
`epstream.py`: 8.9 TB, 30,735 bulk files of epoch RVS spectra (golden sample), 1.4 billion visits. Template = clipped mean of all visits of the star. Development: 20 files (every 200th file, `dev`),
22,703 stars, 862,676 visits: the known signal is recovered (flares of red dwarfs in Ca II, variable emission stars). Isolated peaks above 6: one per 1200 visits, mostly residual cosmic
rays (704 emission against 73 absorption in quiet stars), so one visit alone can never be evidence.
### FROZEN 2026-12-23 before the other files were read
- A signal of interest: at least 3 visits of a star with S3 >= 6 at the same wavelength (within 1 bin, frame of the Sun), S3 above S1 and S8 in most of them, on at least 2 different days,
  away from listed lines (0.12 nm), in a star where fewer than 30 percent of the peaks lie at listed lines, not contaminated.
- Two such visits: list only; about 20 to 50 chance pairs of cosmic rays are expected in 30 M stars. Null: the same rule for dips, and pairs at shuffled wavelengths.
- Starts by itself when search 1 is DONE (`run_epstream.sh`, about 24 hours). Output `data/life/epout/`.

## Side project A: unknown weak interstellar bands (from the same stream)
- `dib.py`: residual stacks per sky cell in the frame of the Sun, regressed on the depth of the 862.3 nm band. `dibfit.py`: undoes the ripples that the template projection makes from a real band
  (s = M t). Test with 535 of 6535 files: the inversion returns the known 862.3 nm band AND the broad weak 864.8 nm band, which was not put in (only its window was allowed). Two halves of
  the sky agree to 0.036 on a scale where 862.3 nm has depth 2.0. Repeatable structure of 0.1 to 0.3 remains elsewhere (sharp dips near 846.6, 847.4, 853.3, 857.5, 858.2 nm): unknown bands, or stellar
  lines whose strength follows the dust (metal-rich stars at low latitude). To decide with the full data: hot stars alone, star frame against Sun frame, invert M for the whole range.
## Side project B: emission-line stars fainter than the DPAC limit
- Ca II triplet emission found at free velocity (`vet.py`, `ztri`, `vtri`); DR4 lists such stars with invalid velocities of 600 to 980 km/s. DPAC detects emission lines only for G_RVS < 13 (2612.06096).

## 2026-12-23 Search 4: covered stars (grey dimming) at Gaia DR4 scale
Idea (Zackrisson et al. 2018, 8,441 stars, f > 0.7): a structure that covers a fraction f of a star makes it fainter by -2.5 log(1-f) in all bands and leaves spectrum and colour alone.
- `covget.py`: 5,474,690 stars with velocity, parallax > 2 mas, error < 4%, 0.6 < BP-RP < 2.4; 3,880,679 with GSP-Spec parameters -> `data/life/cov.parquet` (bulk columns only, 5 minutes).
- `covfit.half()`: hash of source_id splits all stars in half 0 (development, open) and half 1 (held out, CLOSED).
- Trap: the DR4 calibrated gravity `logg_gspspec_calib` of dwarfs is computed from the parallax (2612.03724, section 3.2), so it cannot be used to test the parallax luminosity.
  Calibrated Teff, [M/H], [alpha/Fe] do not use it (checked: no dependence of the calibration step on it).
- The faint edge of the main sequence is very sharp. With BP-RP, [M/H], [alpha/Fe]: scatter 0.05 to 0.08 mag, 110,306 clean development dwarfs, 67 fainter than 0.3 mag, 15 than 0.5, none than 1 mag.
  Half of these are blends (BP/RP flux excess, multiple peaks).
- `covspec.py`: M_G predicted from the 52 stored coefficients of the RVS spectrum and BP-RP, no parallax and no archive parameter. In 38,191 development stars (1/6 of the stream): sigma 0.05 to 0.07,
  only 4 stars above 0.40 mag, and the parameter errors that made the first tail are gone.
- What survives is a real natural class: stars 0.45 to 0.76 mag too faint in all bands with normal spectra, thin-disc motions and solar metallicity. Eight looked at in detail (`cov_spec8.parquet`):
  3173599339864084096 (StKM 1-522, 36 pc, G 10.7), 2855386174976559488 (28 pc, G 9.2), 2094620400248732032, 6519654565991261440, 1769331465717624320, 1771174384644397696, 2860377030053811200,
  434902001780563840. Parallaxes confirmed by halves of the epoch astrometry and against a hidden one-year orbit (`covast.py`). No WISE 12 micron excess.
- Their mean RVS spectrum minus that of ordinary stars of equal colour and metallicity shows many weak lines; the pattern agrees with the CN red system at zero shift (r = 0.35, other shifts 0.07 rms, `cntemp.py`);
  5 of 8 have a CN amplitude above 99.6% or more of 10,001 ordinary stars.
- PRIOR ART: github.com/DreamScale123/tyc-1463-557-1 (public, AI-run, 8 Dec 2026, not peer reviewed; copy of the notes in `data/life/ext/tyc1463/`) already describes this class from LAMOST spectra: 27 CN-strong dwarfs
  0.75 mag below the main sequence; 2860377030053811200 is in its list, the other seven are not. So the class is not our discovery. New here: all sky, chosen without parallax-dependent parameters,
  a second instrument for the CN signature, much brighter members, a rate, and the limit on covered stars.
### FROZEN 2026-12-23 16:35, before the held-out half was read (development: 1/6 of the stream seen)
- Sample: `covrun.sample()` (raw logg > 3.3, 0.85 < BP-RP < 1.9, -0.6 < [M/H] < 0.6, RVS S/N > 20, M_G error < 0.075, M_G > 4, RUWE < 1.25, no BP/RP excess, <= 2% multiple peaks, coefficients present).
- Statistic: rs from `covspec.py`, model trained on the development half only. Candidate: rs > 0.40 mag (f > 0.31).
- Tests of each candidate, in this order: T1 parallax by mission halves and against a free one-year ellipse; T2 deficit in J, H, Ks equal to that in G within 0.25 mag (model from ordinary stars);
  T3 heat in WISE W3, W4 (offset positions give the background rate); T4 chemistry: CN amplitude or any spectrum anomaly above 99.7% of ordinary stars -> natural class of compact CN-strong stars.
- Left over = passes T1, T2 and shows no T4 anomaly. Limits per f: 95% Poisson limit on the left-over number over `neff(f)`.
- To run when the stream is DONE: `covcoef.py`, `covrun.py dev`, `covrun.py held`.

## 2026-12-23 20:15 State after the usage pause
- Stream crash 16:45 to 19:50: a tiny file without any peak made `pd.concat` fail and the worker looped on it. Fixed (empty table). No file lost or counted twice: stacks are written with their list of files, and unfinished files are redone.
  Supervisors now run in their own systemd scope (`loop.sh`), because plain `setsid` bash loops were killed with the agent session. `run_all.sh` = three lanes (search 1, rest of worker 0 in thirds, then search 3); safe to call again.
- Search 4, 63% of the stream: development 180,996 stars, 20 with rs > 0.40; HELD-OUT HALF OPENED 20:05 with the model frozen in `cov_model_frozen.pkl`: 181,569 stars, 22 with rs > 0.40, none above 1 mag. Same rate: the class is real.
  Tests in `covvet.py` (files `covvet_dev/held.parquet`). About a third have no deficit in J, H, Ks (T2 fails: dust, wrong spectrum). Most of the others have CN above 99% of ordinary stars. The remaining files must be run with the same frozen model.
- Only heat signal: Gaia DR4 2856225652104398592 (115 pc, 0.79 mag too faint, CN strongest of all): WISE W4 7.67 +- 0.17 (6.4 sigma), 2.3 mag above the star, W3 normal within 1.4 sigma. A black body cover of f = 0.52 would need
  about 39 K. RESOLVED: the W4 source is a neighbour 18 arcsec away, AllWISE J002413.31+272342.9 (W4 6.66, blue, radio source: an active galaxy) whose wing falls on the star. No star has heat.

## 2026-12-23 20:30 Search 4: classes, limits and the gravity test
- `covall.sh` = final chain with the frozen model on all stars streamed so far (`covcoef`, `covrun all`, `covvet all`, `covfinal`, `covgrav`). Run it again when search 1 is DONE.
- At 63% of the stream (362,565 stars): 42 with rs > 0.40: 12 nitrogen-rich (CN), 2 odd, 11 not grey, 17 left over by the frozen 99.7% rule (7 of these 17 still have CN above 97%: same class at lower S/N).
  Limits (95%, left-over stars counted as possible): f = 0.5: < 7.7e-5 of the stars, 0.7: < 2.4e-5, 0.8: < 3.8e-5, 0.9: < 1.0e-4.
- NEW, `covgrav.py`: gravity from the spectra, calibrated on evolved stars of equal colour and metallicity (5,709 stars with 0.85 < BP-RP < 1.15, 1.1 to 1.6 mag above the main sequence; the scale is right within 20 to 40%).
  A small star of normal mass 0.7 mag below the main sequence must have log g higher by 0.27. The 10 CN stars have +0.00 +- 0.02 dex. So they have about half of the normal mass, or half of their light is missing; compact stars of
  normal mass are excluded at more than 6 sigma even with the lowest scale (0.6). The selection does not cause this: +0.27 dex would lower rs by only 0.08 mag. None of them shows variable radial velocity (12 to 75 visits).
  Not tested: how extra helium changes the lines (more helium looks like higher gravity, so the true gravity would be still lower).

## 2026-12-23 20:55 Node of search 4 in draft, tools for the end of search 1
- Node `nodes/faint-nitrogen-stars-low-mass/`: content, node.json, figure, `verify.py` (ALL CHECKS PASSED on 384,936 stars = 63% of the stream). To finish: `covall.sh`, `covnode.py` (exports model, stars, candidates, limits), update the
  numbers in content.md and node.json, `verify.py --figure`, `bin/cleanverify faint-nitrogen-stars-low-mass`.
- Second gravity: LAMOST log g of the 27 CN stars of the GitHub list minus the median of LAMOST DR7 dwarfs of equal Teff and [Fe/H]: +0.18 +- 0.02 dex (normal mass +0.36). Mass ratios 0.54 (Gaia) and 0.66 (LAMOST).
- Velocities of the 15 CN stars from the bulk single-visit file: constant (median reduced chi square 0.94). The goodness-of-fit of 80 for 1636977757819982976 comes from ONE bad visit (717 km/s). Space motions: ordinary disc.
- Archive TAP: the sample query must be cut in sky patches of 2^57 source_id; patch 41 never ended.
- Search 1: `final1.py` has a new class "no velocity: emission-line star" (teff 0, combination method 0). `twins.py`: is a lone line of a bright star (S/N > 100) also in the 40 most similar stars? 67 of 85 bright and 581 of 726 dark lines are:
  natural features or template errors. Rest: 862.28 nm in stars with +50 to +120 km/s = interstellar band 862.3 displaced against the template, etc. Verify script and lib of the laser node written, not run.
- To keep at most 3 processes: pause lane A (`kill -STOP` on `stream.py 0 9`) during analysis, then `kill -CONT`.

## 2026-12-23 21:15 Preview of the last step of search 1 (71% of the files)
- `end1.sh` (own scope, log `data/life/log/end1.log`) waits until s0, s1, s2, s3, s6 are DONE and then runs vet, final1, twins, eptest, faint, power, fastpeak, memcoef and covall (search 4, incl. node export). If it is not running: start it again.
- Bright lines left after classes: 189. With single visits: 46 pass, 57 fail; 86 have no public visits (faint stars, DataLink is failing). Of the 46, 16 are also in the most similar stars (`twins.py`, now for S/N > 10).
  The other 30: emission-line stars with a wrong velocity (broad Ca II and Paschen lines, `lookplot.py`), one red star with narrow variable Ca II emission at +39 km/s (4265432837533964160), and features of very bright stars.
- Best looking single line: Gaia DR4 4119957622192577920, 862.05 nm (frame of the Sun), S 7.1, G_RVS 12.2, seen in 17 of 18 visits over 4.5 years, stable, as narrow as the instrument. NATURAL: Gaia's own classifier calls it a symbiotic star
  (probability 0.976); the line is [Fe II] 861.93 nm at +42 km/s. Not a candidate.
- Same-star test of the gravity (`covgrav2.py`, bluer stars): 5 CN stars of the earlier list have Gaia RVS gravity +0.05 +- 0.05 against +0.28 for normal mass. Here the scale is also calibrated above normal gravity (+0.05 to +0.14 found where +0.05 is expected).
- Node laser: `lasernode.py` still to be written (files.csv.gz, lines.csv.gz, survivors.csv with column `why`, limits.csv, lib/basis.npz).

## What to do on a restart
1. `tail -qn1 data/life/log/s?.log` (search 1: s0, s1, s2, s3, s6), `data/life/log/e?.log` (search 3: e0, e1, e2). If nothing runs: `bash programs/life/src/run_all.sh` (safe to call twice).
2. When s0, s1, s2, s3 and s6 all end with DONE: `covall.sh` (search 4), then for search 1 `vet.py`, `final1.py`, `faint.py`, `eptest.py`, `power.py`; by-products `dib.py`, `dibfit.py`, `fastpeak.py`.
3. Nodes: `laser-lines-250-million-stars` (search 1), too-faint stars (search 4), emission-line stars, then search 3 after about 24 hours.

- 2026-12-23 21:25: cross-audit of four nodes of other agents written to `audit.md` (all FIX, no HOLD). Back to search 1 / node work; lanes s0 340/439, s1 450/584, s2 2020/2095 at 21:18.

## 2026-12-24 01:05 Search 1 is complete; search 5 chosen and frozen
- Search 1 and the chain `end1.sh` ended at 23:11 (6535 files, 250,022,127 spectra). `lasernode.py` run: bright/dark lines left after all classes 35/125, no public visits 98/643. Every one of the 43 lines in `survivors.csv` gets a reason
  in `programs/life/survivors_by_eye.csv`. Visits of the 76 unseen stars: `data/life/tmp_ep.py` (DataLink works again, log `tmp_ep.log`).
- Search 4 on the full stream: 558,846 stars, 59 above 0.40 mag (30 development, 29 held out), one above 1 mag (1981966229871242368, 166 km/s: old metal-poor dwarf at the red edge, to be checked).
- Lanes 0 and 2 of search 3 and `epget.py` are paused (`kill -STOP`) while I analyse. Resume: `pkill -CONT -f "epstream.py|epget.py"`.
### Choice of the next search: waste heat with an energy balance (search 5)
- Why this one. Project Hephaistos looks for heat alone (WISE), and its ten candidates are falling to background galaxies one by one (JWST: arXiv:2607.09460; archives: 2607.03619). Heat alone cannot separate a cover from dust or from a
  galaxy behind the star. Energy can: a cover that takes a fraction f of the light makes the star fainter by 2.5 log10(1+R), where R = f/(1-f) = heat / light still seen. A dust ring or a galaxy adds heat and does not dim the star.
  Search 4 already has the missing light of 558,846 stars from their spectra (0.06 mag). No free parameter is left. Heat catches small covers at 100 to 600 K (f of 0.1 to 1 percent), dimming catches covers of any temperature with f > 0.3: together
  they close the energy budget of each star.
- Rejected for now: (b) K2-18 b and other spectra: at least a dozen reanalyses exist, the answer depends on models and not on our work. (c) vanished stars on plates: plate defects dominate and no Gaia epoch can say what a plate saw in 1950;
  a version inside Gaia (stars seen for years and then gone) is worth a later look. (d) transit shapes in Kepler and TESS: good second choice, start after search 5.
- What a detection would look like: G, J, H, K too faint by the same amount, ordinary spectrum, a black body of 100 to 600 K in W3 and W4 that carries exactly the missing light, centred on the star.
- How it is killed, in this order: W3/W4 image centre off the star or extended; a Gaia, 2MASS or radio neighbour; the missing light differs from the heat; dust signs (reddening, silicate, youth, accretion); magnitudes of single WISE frames unstable.
### FROZEN before any W3 or W4 excess was looked at
- Data: `heatget.py`: AllWISE of all 558,846 stars, and of two positions 45 arcsec beside one in four stars (null for unrelated sources).
- Photosphere: K-W3 and K-W4 as smooth functions of BP-RP and [M/H], fitted on half 0 only. Excess in flux, error = catalogue error and the scatter of ordinary bright stars added in quadrature.
- Heat source: excess >= 5 sigma in W3 or W4, no artefact flag in that band, ext_flg = 0. Null: deficits of 5 sigma, and the offset positions.
- R(T) from a black body with T from W3/W4 (or the T between 100 and 600 K that gives the lowest R if only one band is detected).
- Candidate: heat source with R >= 0.05 and deficit rs within 2 sigma of 2.5 log10(1+R), and rs above the 99.7% point of stars without heat.
- Population test: slope of rs against 2.5 log10(1+R) for all heat sources with R > 0.02 (1 = covers, 0 = dust and galaxies); null = rs shuffled among stars of equal colour and magnitude.
- Limits: 95% upper limits on the share of stars with R above 0.001, 0.01, 0.1 at 100, 150, 200, 300, 600 K, with the detection threshold of each star; combined with search 4 for any temperature.
- Everything is tuned on half 0. Half 1 is opened once.
- 01:20 Search 5, half 0 only (84,247 stars, `heatfit.py 0`): photosphere scatter 0.018 mag in W3. Deficits of 5 sigma (null) are 0.01% above galactic latitude 10 deg but 1 to 4% below 5 deg (nebulae). Decided on half 0: the population numbers and limits
  use |b| > 10 deg; the search for R >= 0.05 uses the whole sky. K-W1 > 0.3 marks a wrong 2MASS partner or hot dust and is looked at by eye.
- Search 1: 41 of the 43 lines left are natural or instrumental (`programs/life/survivors_by_eye.csv`). DataLink works again: visits of the 76 unseen bright lines downloaded, `laserend.sh` repeats the visit test and the export (log `laserend.log`).
- Search 4: content.md and node.json updated to the full stream (558,846 stars). `verify.py --figure` runs (log `verify_n.log`), then `bin/cleanverify faint-nitrogen-stars-low-mass`.
- Next in line, search 6 (transit shapes): a round body on a nearly circular orbit gives a transit that is the same forwards and backwards in time, whatever the limb darkening. The test A(t) = f(t) - f(-t) needs no model. A 2026-12-24 search
  found no completed limit on non-round bodies in Kepler or TESS (theory: 1510.04606; reviews ask for one). Natural causes: gravity darkening, star spots, rings, dust tails, moons, wrong ephemeris. Data: Kepler DR25 time series at MAST. To freeze after search 5.
- `heatstat.py dev` works on half 0: five stars with R >= 0.05, all known variable young-type stars that are too BRIGHT, none passes the energy test.

## 2026-12-24 02:00 Two unexplained lines tested, search 5 half 0 finished
- Laser node: 48 bright lines left (47 stars), 46 with natural or instrumental reasons, 2 without. Reported to the coordinator at 01:35; tests A to D that the coordinator asked for:
  - 5266564936456656128 (K giant G 12.4, line 867.66 nm barycentric, S 7.9, 43 visits): own width < 20 km/s (95%); flux 2.4e-15 erg/s/cm2. GALAH DR4 spectrum 170115003201103 (public, `data/life/img/galah_*.fits`): no [O III] at 661.94 nm
    (+0.011 +- 0.014, about 0.14 expected), so not H alpha of a galaxy. [O III] at z 0.7325: partner 0.6 sigma against 2.6 expected. [O II] excluded (pair). Expected number of galaxies of any width within 0.1 arcsec of the searched stars: 1.5
    (Colbert 2013), but such galaxies have widths near 100 km/s (Chavez 2014). 330 stars within 0.7 deg: nothing at that wavelength. Residual image empty. Sky or instrument frame: no power (ecliptic pole; injections separate the two by 0.8 sigma).
    Stays unexplained. RAVE and APOGEE do not have the star. A ground spectrum would decide.
  - 5355506188702991360 (G 15.6, S/N 4): 70 other bright lines, nearly all in poor spectra, have visit halves of 2.5 to 3.5, just below the limit; this one has 3.70. Noise tail. Follows the sky rather than the instrument (D chi2 +3; instrument 2.5%).
- `lib/visits.py` in the node repeats the visit test and the GALAH check. `verify.py --figure` running (log `verify_l.log`), then `bin/cleanverify laser-lines-250-million-stars`.
- `bin/cleanverify faint-nitrogen-stars-low-mass` PASSED (01:46). That node is ready.
- Search 5, half 0, full (276,449 stars, 244,133 usable, 199,981 above 10 deg): 477 heat sources against 65 deficits above 10 deg; unrelated W3 source within 6 arcsec: 0.28% of positions. 24 stars with R >= 0.05, ONE passes the frozen energy test:
  4404112795931977984 (103 pc, l 6.2, b +38.8; 0.24 mag missing, 0.30 needed; dust at 127 K, 31% of the light). Killed by colour: BP-RP is 0.37 redder than 594 stars of the same temperature (G-K 0.61, J-K 0.21), so the light is missing because of dust, not a
  grey cover. A dusty star without hot dust and without H alpha emission, in the L134 cloud area, 2.3 deg from HD 141569. IRAS F15452-0120. No paper found; SIMBAD down.
- Added kill test before half 1 is opened (rule fixed 02:00): a survivor must also have BP-RP and G-K within 3 sigma of stars of its temperature. Then half 1 once.

## 2026-12-24 02:20 Search 5 finished: node `waste-heat-matched-to-missing-light`
- Half 1 opened once (`heatfit.py 1`, `heatstat.py all`, log `heatall.log`): 11 more stars with R >= 0.05, none passes. Whole sample: 489,148 usable stars, 35 with R >= 0.05 (25 too bright for a cover by > 2 sigma), one pass = 4404112795931977984.
- Colour of its missing light (738 stars of the same temperature): G 1.16, J 0.74, H 0.59, K 0.52, W1 0.40 mag; BP-RP 0.38 too red (4.8 sigma): dust, not a grey cover. Open: why a star with this much dust is not over-luminous (older than a few Myr, or hidden by
  its own disc). UVW (-9.4, -19.6, -2.4) km/s, no clear group within 25 pc. No paper found, SIMBAD down.
- `heatfinal.py`: artificial covers are recovered in 80% (softer rule, added after the freeze: heat source, not too bright by > 2 sigma); the frozen strict rule finds 80% at R = 1, 54% at 0.3, 4% at 0.1. Limit for R >= 0.1: 1 in 50,000 (95%).
- Population test is not useful: young bright stars dominate (slope -1.05, shuffled -0.39 +- 0.25). Reported nowhere as evidence.
- `bin/cleanverify waste-heat-matched-to-missing-light` PASSED (02:14); afterwards only the look of the left figure panel was changed and `verify.py --figure` passed again.
- Search 3 lanes 0, 1, 2 and `epget.py` run again since 01:52. Deleted regenerable tables (`cov.parquet`, `plx.parquet`, development tables). `data/life` is 17 GB, above the 15 GB of the brief (`out/star` 9.9 GB is still needed for the emission-line stars).
- Next: search 6 (time symmetry of transits), emission-line star node, search 3 evaluation.

## 2026-12-24 05:50 to 06:10
- **Waste heat node:** dust test done (section 6 of `verify.py`). The one match 4404112795931977984 (103 pc, L134 field) is dimmed by its own dust: the Edenhofer 3D map gives A_V 0.06 +- 0.02 in front of it (about 0.9 needed), none of 45 stars within 3 degrees and nearer than 110 pc is reddened, the 22 micrometre source is a point 0.02 arcsec from the star. SIMBAD is still down. Cleanverify passed 02:34.
- **Laser node:** calcium emission table `calcium_velocities.csv`. My earlier count "1,124 stars with wrong published velocity" was FALSE. Right: 373 stars with clear calcium emission whose velocity differs by more than 50 km/s from the velocity Gaia used to shift the spectrum (331 above 200, 237 above 600); Gaia itself marks 368 of the 373 as not valid, only 5 are in `gaia_source`. No separate node. Cleanverify passed with this section (run 1224-023448).
- **Nitrogen node: the mass claim is withdrawn** (audit by dynamics was right, `gravcheck.py`, `gravlam.py`). The Gaia gravity test gives "54%" for CN-strong stars, 56% for faint stars without strong CN, 55% for ordinary stars dimmed on paper. LAMOST: 205 stars 0.45 mag or more too faint have gravity +0.01 +- 0.01 (normal mass +0.22). The earlier +0.18 for the CN stars came from comparison stars that included evolved ones; against main sequence stars it is +0.05 +- 0.04 (10 stars). Node now claims: the limit on covered stars, the CN class (credit to the earlier project), no mass. The slug still says `low-mass`; better slug: `faint-nitrogen-rich-dwarfs`.
- Deleted `out/star` (9.9 GB).

## 2026-12-24 Search 6: is a transit the same forwards and backwards in time? (frozen about 06:10, before the held half was opened)
- **Why:** any round body with a round or even a flattened disc gives f(+t) = f(-t) for a circular orbit, without a model of the star. A silhouette without left-right symmetry (triangle, sail, louvre, swarm with a front and a back) does not.
- **Data:** Kepler DR25 long cadence PDCSAP from the public S3 bucket (`tsget.py`), all KOIs not called false positive, model S/N > 30, duration > 1 h: about 1,500 planets at 1,249 stars. Dev half: even kepid. Held half: odd kepid. TESS only if the Kepler result needs a second instrument.
- **Statistic (`tsym.py`):** per transit polynomial (order 1 to 3, chosen on null transits only) outside |x| > 0.6, x = time / duration, window |x| < 2; each transit centred by itself when its timing error is below 0.02 durations; fit of S(|x|) + sign(x) A(|x|)/2 on nodes of 0.05 to 0.8; the part of A that a shift of the centre can make is removed; four shapes (tilt, tail, edge, half); T2 = Hotelling statistic of the four against 200 null transits.
- **Null:** the symmetric model injected into the same light curve at other phases (same sampling, same noise, same code).
- **Trap found on the dev half:** the Kepler cosmic ray cleaner lowers the last cadence before a deep ingress (44% flagged against 2%; Kepler-5) and never the one after egress. This makes every deep hot Jupiter asymmetric by 1 to 2% of the depth next to the contacts. Flagged cadences are dropped; where their excess is above 5 points, 0.5 < |x| < 0.5 + 1.5 cadences is not used on either side.
- **Candidate rule:** p below 1/(10 x number of planets), after calibration of p on left-out null transits; same sign and at least 2 sigma along its own direction in even and odd transits. Then natural classes: spots crossed (star variable, amplitude above 0.3%), hot fast rotators (T > 6,500 K), dust tails (P < 1 day), timing variations, second planets, blends. What is left is looked at by hand.
- **Controls:** KIC 12557548 p = 1e-55 (tail), HAT-P-11 1e-27 (spots), Kepler-63 1e-17 (spots), KOI-13 3e-5 (gravity darkening). Kepler-5, -6, -8, -41 are symmetric after the repair (0.3% of the depth).

## 2026-12-24 Search 7: the edge of Earth's transit zone (frozen about 06:15, before any latitude was computed)
- Stars at ecliptic latitude |b| < 0.264 degrees can see Earth cross the Sun. Question: do unresolved lines occur more often there than just outside?
- Position from `source_id` (HEALPix level 12, 0.9 arcmin; good enough). Zone Z: |b| < 0.264. Controls: strips of the same width centred at 0.8 to 9.8 degrees on both sides, steps of 0.6 (32 false zones).
- Counts, each divided by the number of noise peaks with S 4.5 to 5.5 (dips and lines) in the same strip, which follows the number of spectra: (1) bright lines of the published table, sgn > 0, no natural class; (2) all lines S >= 6.5
  in the combined spectra more than 0.12 nm from listed lines in the frame of the star and of the Sun, unresolved (S0 or S1 the largest width); (3) single visits S3 >= 6, same mask, not marked `cont`, per visit.
- Null 1: scatter of the 32 false zones around a straight line in |b|. Null 2: the same for dips. Claim only for p < 1e-4 after 3 trials, and the excess must sit inside 0.264 degrees and not at 0.264 to 0.6.
- **Result with the data at hand (06:18):** `etz.py`. Bright lines without a class: 0 in the zone. All bright lines 35 (36.4 expected). Unresolved lines in combined spectra 48 against 34.0 (z +1.4; dips +1.5). Single visits: 1502 peaks against 1280 (z +3.6), but two stars with moving calcium lines give 157 of them. Counted as stars with at least one peak: 1152 against 1088 (z +1.9, the 32 false zones scatter as expected, chi2/dof 0.95).
- **Second part, frozen 06:20:** the statistic is the number of stars with at least one peak (`star3`), on the files of search 3 not yet read then (list of the read ones: `data/life/etz_files1.txt`; run `etz.py 2`). Claim only if z > 4 in the new files alone.

## 2026-12-24 06:35 Search 3, first evaluation (8,933 of 30,735 files, 10.3 M stars, 387 M visits; `ep3.py`)
- Frozen rule: 1,202 stars with lines, 790 with dips. Two traps: (1) one broken visit with far too small errors spoils the mean spectrum, then all other visits "show" a line (example 5615714892522773760); cut: mean spectrum between 0.5 and 1.6 at the line. (2) calcium lines at the velocity of the star: the mask of 0.12 nm covers only 42 km/s; cut: 0.65 nm around the calcium lines.
- After both cuts 27 lines and 33 dips: no excess of lines. At least 13 of the 27 are calcium of giants with velocities of 200 to 410 km/s, others are pulsating stars or binaries. **No candidate so far.** Final evaluation when the lanes have finished (about 20 hours).

## 2026-12-24 06:35 Search 6, first 374 planets of the dev half
- p calibrated on left-out nulls: right at 0.1, too small by 5 at 1e-3 and flat at 0.4% below (planets with few transits). So p < 1e-4 only selects, and each case needs a second look.
- 16 of 374 below 1e-4. By eye: KOI-648 and KOI-820 are heartbeat stars (binaries on eccentric orbits, 35 h "transits" with a bump), KOI-7360 the same kind or a variable star (44 h), KOI-1271 and Kepler-419 have large timing variations, KOI-437 and KOI-1784 are V-shaped (probably binaries with spots), HAT-P-11, Kepler-210 have spots, Kepler-1520 the dust tail. Nothing without a natural class.

## 2026-12-24 06:37 Audit answers
- Laser node: detector split added (`lib/visits.py`, `detectors`): 13.4 +- 2.1 and 16.1 +- 2.3% in the two telescopes; rows 19.5 +- 3.1, 13.7 +- 2.8, 15.2 +- 3.1, 8.2 +- 3.8%. A fault of one detector is excluded. Credit to the cross-check is in the text.
- Line tables (NIST): at rest 867.28 nm only S I 867.26/867.30 (stronger partners missing) and Fe II 867.278 (upper level 13.6 eV). In the frame of the Sun 867.66 nm: La I 867.680, Hf I 867.625. GALAH DR4: Teff 4666, log g 2.36, [Fe/H] -0.63, [Ba/Fe] -0.07, [Nd/Fe] +0.20: not a peculiar star. No report of such a line found (web, arXiv, text of 2612.06096).
- `faint-nitrogen-stars-low-mass` is renamed to `faint-nitrogen-rich-dwarfs`, two credit sentences added. (Older entries of this log use the old name.)

## 2026-12-24 Search 7, full version, FROZEN before the new zone, the flashes and the infrared were looked at
**Zone.** A star at distance d can have answered to a transit only if it saw one 2d years ago (light there and back). In the frame of the Sun the direction we see now is the right direction for that moment, whatever the motion of the star. But the plane of Earth's orbit turns by 0.47 arcsec per year: 0.26 degrees in about 2,000 years. So the zone of a star at 300 parsecs is not today's ecliptic.
- **Z1 (main zone):** latitude against the ecliptic of the year 2017.5 - 2d (long-term model of Vondrak et al. 2011, `erfa.ltpecl`), for stars with parallax/error > 5 whose distance error moves the plane by less than 0.05 degrees (error of d below 58.7 pc).
- **Z2 (second zone):** latitude against the ecliptic of 2017.5, all stars.
- **Half width:** asin(R_sun / r), r = distance Earth to Sun when Earth is at the longitude of the star (0.262 to 0.271 degrees): the centre of Earth touches the disc of the Sun. The motion of the Sun around the barycentre does not enter (only the vector Sun to Earth counts); the wobble of Earth around the Earth-Moon barycentre is 0.002 degrees and is ignored.
**Bands.** Control stars: 0.8 to 10.3 degrees on both sides. False zones: 100, the same width, centres shifted by +-(0.8 + 0.19 k), k = 0 to 49. Rim: from the edge to 0.8 degrees.
**Matching.** The expected number in the zone is N(stars) times a rate from the control stars, fitted as a product of factors for G (1 mag bins), BP-RP (0.7, 1.0, 1.4), number of visits (4 groups), |galactic latitude| (5, 15, 30 degrees), galactic longitude (quadrants) and hemisphere of ecliptic latitude. The number of visits stands for the scan geometry.
**Channels** (always stars with at least one event, so that no single star counts twice):
1. unresolved bright lines in combined spectra, S >= 6.5, mask as in the first pass (null: dark lines). For Z2 this was seen in the first pass (48 peaks against 34.0).
2. unresolved bright lines in single visits, S3 >= 6 (null: dark), only search 3 files not read in the first pass; so it waits for the lanes.
3. flashes: one visit brighter than the median by 6 robust sigma and 0.02 mag, while the nearest other visit, not more than 0.3 days away, is within 2 sigma; all stars with G < 16.1, light curves of `data/allsky/lc` (null: the same for fades).
4. infrared: heat sources of search 5 (5 sigma in W3 or W4, clean flags) in the 489,148 dwarfs.
**Statistic:** z = (observed - expected) / sqrt(expected x phi), phi = scatter of the 100 false zones (at least 1). Eight numbers (2 zones x 4 channels). Claim only if the one-sided p x 8 is below 1e-4 (z > 4.2), no false zone reaches it, the null channel is quiet, and the excess ends at the edge: the rate in the rim must agree with the control. A scanning law or asteroid effect goes over the edge.

## 2026-12-24 06:52 Proposal C (one fair test of all cool planets): power calculation, DROPPED
- `jwget.py` (54 published transmission tables, 16 planets below 500 K), `jwxs.py` (cross sections from HITRAN), `jwpow.py` (expected significance with the published errors; free per table: offset, slope, curvature, water pattern of starspots). The measured depths were not looked at.
- Ozone: at most 0.6 sigma for any planet even with 10 ppm of ozone, and about 0.9 sigma for all 11 rocky planets together. Only K2-18 b and LTT 3780 c have data on the 9.6 micron band. The pair ozone plus methane, the only strong sign of life in this list, cannot be tested.
- Rocky planets with today's Earth air: 3.2 sigma at best (TRAPPIST-1 e, b, L 98-59 d), all from carbon dioxide. With 1% carbon dioxide and 0.1% methane: 5 sigma at best (TRAPPIST-1 e), white noise only. Real spectra of these planets are ruled by starspots well above the white noise.
- Sub-Neptunes: methane and carbon dioxide at 10 to 70 sigma, but both are expected there without life, and are published planet by planet.
- What exists: uniform MIRI survey of 10 planets (arXiv 2609.05264, with K2-18 b, TOI-732 c, TOI-270 d), uniform eclipse reanalyses (2604.15421, 2507.02052), K2-18 b and TOI-1231 b in one model (2607.00973), many reanalyses of K2-18 b. The only claims of a sign of life in this set concern K2-18 b.
- So a new uniform fit would repeat known gases and could not test the interesting pair. It adds nothing: dropped.

## 2026-12-24 07:05 Search 7, forecast (control stars only; the zone was not opened)
- Catalogue `etzcat.py`: 47.6 M stars within 12.5 degrees of the ecliptic. Light curves `etzflash.py`: 18.2 M stars with G < 16.1. Events `etzev.py`. Counts and rates `etz2.py build | forecast | run`. Visits in the matching = `phot_g_n_obs`/9, groups split at 42, 55, 68.
- Stars inside: channel 1 (spectra) Z1 195,201, Z2 994,921; channel 3 (light curves) 126,301 and 385,508; channel 4 (infrared) 1,790 and 1,771. In Z1 within 100 parsecs: 1,351 stars, 1,266 with a spectrum.
- Expected by chance and excess needed for the claim (z > 4.2): channel 1 7.0 and 11 more (Z1), 25.2 and 21 more (Z2); channel 3 15,105 and 516 more (Z1), 54,969 and 4,043 more (Z2, the false zones scatter 4 times more than Poisson); channel 4 4.2 and 9 more.
- So a claim needs that 1 star in 17,600 of the zone (Z1) sends a steady line, 1 in 47,000 (Z2), 1 in 240 a visible flash, 1 in 200 heat. Laser seen from the median star with a 10 m mirror: 27 kW inside 25 parsecs, 0.3 MW at 50 to 100, 1.1 MW at 100 to 200, 5.8 MW at 200 to 500.
- Honest judgement: channels 3 and 4 are weak. The flash rule accepts 12% of all stars (variable stars), so only a large effect would show. Channel 1 is the strong one.

## 2026-12-24 07:05 Search 7, result of channels 1, 3 and 4 (`etz2.py run`): NULL
| channel | zone | stars | observed | expected | z | rim z |
|---|---|---|---|---|---|---|
| bright lines (dark lines) | Z1 | 195,201 | 8 (22) | 7.0 (29.8) | +0.4 (-1.4) | -1.3 (+1.4) |
| bright lines (dark lines) | Z2 | 994,921 | 32 (108) | 25.2 (102.2) | +1.3 (+0.5) | +1.6 (+0.4) |
| flashes (fades) | Z1 | 126,301 | 15,066 (21,632) | 15,105 (21,908) | -0.3 (-1.4) | -0.5 (+0.3) |
| flashes (fades) | Z2 | 385,508 | 55,044 (67,876) | 54,969 (68,960) | +0.1 (-0.7) | -0.9 (-1.5) |
| infrared | Z1 | 1,790 | 3 | 4.2 | -0.6 | -1.9 |
| infrared | Z2 | 1,771 | 1 | 4.2 | -1.5 | -0.9 |
The largest of 100 false zones reaches 1.5 to 2.9. Nothing in the zone, nothing at its edge. Channel 2 (single visits, new files) stays closed until search 3 has read them. Then the node.

## 2026-12-24 07:05 Dusty star 4404112795931977984: it dims irregularly (new, not in the node or in the audit)
- ZTF (321 g, 399 r points, 2018 to 2025): fades of 0.15 to 0.35 mag that last days to weeks (deepest 2020-12-21 and 2021-06-18 to 07-04). Slope dg/dr = 1.37 over all pairs, the value of interstellar dust (starspots about 1.1 to 1.2). Gaia: 12.92 to 13.08 mag.
- NEOWISE 2014 to 2024: W1 and W2 constant to about 0.03 mag. WISE 12 micrometres the same in February and August 2010. IRAS 25 micrometres in 1983 357 mJy, AKARI 18 micrometres 146 mJy.
- `ipd_gof_harmonic_amplitude` 0.51 (normal below 0.1?) with RUWE 1.06: to be checked with the residual image. Scripts so far in `data/life/dusty/` and `dusty_get.py`.

## 2026-12-24 07:20 Dusty star, second round (all in `data/life/dusty/`; main scripts to be moved to the node)
- **LAMOST** (2013, 2016): lithium 0.05 +- 0.04 A above 40 stars of 4150 to 4250 K measured the same way, H alpha 0.71 against 0.80 +- 0.10 A, [O I] the same as the others. An ordinary old K7 star to the spectrograph.
- **ASAS-SN** (Sky Patrol V3, star 86013530, 2014 to 2026, V and g): irregular fades all the time, 5 to 95% = -0.09 to +0.13 mag, deepest +0.27 (V, May 2015) and +0.38 (g, June 2021, also in ZTF). No period between 1 and 2000 days.
- **DASCH** plates 1899 to 1989 (311 points): B about 14.6 to 15.0 in every decade: no large change in 120 years.
- **Infrared in time:** IRAS 25 um 1983 357 mJy, AKARI 18 um 2006 146, WISE 12 and 22 um 2010 37 and 290. One temperature (115 to 140 K) fits to 15 to 20%, 22 and 25 um lie above it, 18 um below. Dust light 4 to 5e-14 W/m2, about 13 to 15% of the light of a dereddened K7 star.
- **Gaia residual image:** after subtraction of 8 similar stars two lobes at about 0.12 arcsec on both sides of the star along position angle about 120 degrees, 5 times stronger than any pattern left in the controls: the star is elongated. RUWE is only 1.06 and the light centre does not move. Null with about 1,500 stars is running (`discimg.py`).
- TESS: star falls 2 rows off the detector in sector 51, no data.
- Waste heat node: audit points done (limits 1 in 11,000 / 38,000 / 67,000, LAMOST test in verify.py section 7), clean run started 07:15.

## 2026-12-24 07:27
- Clean runs PASSED: laser (06:38), nitrogen (06:52), waste heat with the audit changes (07:15). All three reported as SLUG READY.
- Image null (`discimg.py`, `discstat.py`): 1,220 stars of the same brightness within 14 degrees; width along the long axis 12.6 mas^2, only two larger (16.1 and 14.0, RUWE 1.18 and 1.20). Light bent along position angle 120 to 155 degrees.
- dg/dr = 1.37 +- 0.04 (208 nights, resampled by night). DASCH: star and 8 field stars of B 15.1: no change above about 0.4 mag since 1899.
- Search 6 finished for both halves (793 + 700 planets): p < 1e-4 in 18 + 9; all are heartbeat or contact binaries, timing variations, spots or incomplete edges by eye. Injections (`tsinj.py`) nearly done: a wedge or half disc is seen for k > 0.08 in 30 to 64% of cases, summed chance 57 and 71 planets of the first 1,143.
- Node to write next: `k-dwarf-hidden-by-its-own-dust`.

## 2026-12-24 07:31 Dusty star: age
- Lithium model EAGLES (Jeffries 2023) at 4200 K: 417 +- 61 mA at 20 Myr, 304 +- 73 at 30, 209 +- 71 at 40, 143 +- 62 at 50, 53 +- 42 at 80. Measured 50 +- 40: 20 Myr excluded (5 sigma), 30 Myr 3 sigma, above about 40 Myr at 95%.
- Rotation: ASAS-SN, ZTF, V, g, r: highest peak 16 days (0.01 mag), but the same peaks come from red noise with the measured structure function (season mean 65% of simulations, coherent 3%). NO rotation period.
- Not in ROSAT, XMM slew, 4XMM (no pointing?), GALEX.
- Motion U, V, W = -9.4, -19.6, -2.4 km/s: 2.0 from Tuc-Hor, 2.4 from IC 2602 (both 45 Myr) but 130 to 170 pc from their centres. 0.09% of field stars at 80 to 130 pc come that close.
- **Three stars within 30 pc move with it to 1.6 km/s in 3D (0.1 expected), all variable:** 4348365460463591296 (0.14 km/s, 29.6 pc), 4401036289378803712 (1.2, 11.8 pc), 1154778236148798464 (1.55, 22.4 pc). `data/life/dusty/comov.py` on `heat_all.parquet`. Next: full search for a group, their lithium and rotation = age of the dusty star.

## 2026-12-24 10:54 Dusty star: the co-moving group does NOT hold (correction of the entry above)
- Right null: count the same thing around other stars. Of 483 field stars whose motion lies within 6 km/s of this one, 30% have 3 or more neighbours within 30 pc and 1.6 km/s (mean 3.7). The "0.1 expected" came from stars 45 to 100 pc away and was wrong. The three co-moving K dwarfs are no evidence. (`comov2.py`)
- One of them (1154778236148798464, 4650 K) has no lithium (older than about 100 Myr), another (4348365460463591296) turns in about 12.3 days (as in Praesepe, 700 Myr).
- M dwarfs within 30 pc and 1.5 km/s in the sky plane: 13 of 20 lie 0.35 mag or more above the field sequence (4.2 expected). But their median height is 0.48 mag, like the Pleiades (0.64) or Praesepe (0.61, metal rich), not like the 46 to 50 Myr old clusters IC 2602 and IC 2391 (1.28, 1.21). So: no 45 Myr group around the star. (`young.py`, `clus.py`)
- The age rests on lithium (above about 40 Myr), the normal H alpha and the place on the main sequence. No upper limit.

## 2026-12-24 11:18 Dusty star: node finished, SLUG READY `k-dwarf-hidden-by-its-own-dust`
- Clean run passed 11:16 (`data/life/log/cv_k.log`). ZTF light curves in verify.py come from the bulk Parquet of data release 23 on Amazon (`ipac-irsa-ztf`, one file, one row group read in seconds); the IRSA light curve service did not answer within 10 minutes per star.
- **Share of the light corrected:** 13% (11 to 15%), not 12 to 16%. The 16% came from a fit without the 60 micrometre point, which overshoots it by a factor 2. Direct integral through the measured points: 4.1e-14 W/m2 = 0.0138 suns; star 0.10 to 0.12 suns (Mamajek table at 4,200 K and at its K magnitude).
- Ring: 100 to 140 K, black grains at 1.3 to 2.6 AU, dust at least 7 degrees above and below the plane, collision time 1.4, 3.9, 8.4 years at 1.5, 3, 5 AU, mass in micrometre grains 0.004 to 0.05 Moon.
- IRAS 25 over WISE 22: 1.23 +- 0.14, 1.12 to 1.18 expected for constant dust. No change.
- Raw windows (`discwin.py`, `win2.py`): widest of 61 similar stars (25.7 mas^2, scatter of the others 7.4), direction uncertain. Residual image: 12.6 mas^2 at position angle 155, 2 of 1,220 wider, both with RUWE near 1.2.
- Gaia RVS lines: extra width 6 km/s best, 10 disfavoured by delta chi2 10.5, 20 by 134: two close equal stars excluded at about 3 sigma.
- Archives: nothing in ALMA, Spitzer, Herschel, HST, ESO raw, Keck NIRC2. SIMBAD still down (11:06).
- Gaia archive TAP answers again (11:06).

## 2026-12-24 11:18 Proposal B (technetium and promethium) started
- Why: every isotope of promethium decays within 18 years (half-life of Pm-145), technetium within 4.2 million years. A dwarf star cannot make them; red giants of the asymptotic branch make technetium. Whitmire & Wright 1980 proposed to look for dumped nuclear waste, best in A5 to F2 stars with thin convection zones. No survey of dwarfs found in the literature. Przybylski's star: claimed (Cowley 2004, Fivet 2007), doubted (Andrievsky 2023, arXiv:2304.13623: lines blended).
- Lines (NIST handbook): Tc I 4238.19, 4262.27, 4297.06 (resonance, A 0.38 to 0.42), 4031.63, 4095.67, 3984.97, 4853.59; Pm II 3892.15, 3910.26, 3919.10, 3936.48, 3957.74, 3998.96, 4075.84, 4086.10, 4297.78, 4417.96, 4453.95, 4529.21, 5546.08, 5576.02. Pm I 4734 to 5146 for cool stars.
- Data: ESO archive, 262,752 public HARPS spectra with S/N > 60 (`pmlist.py`, table `data/life/pm/harps.parquet`); two best spectra of 2,939 stars with S/N > 100 plus 400 spectra of sunlight as null (`pmget.py`, streamed, 0.8 s each, log `pmget.log`, done about 12:35).
- `epget.py` and lane 2 of search 3 are paused (SIGSTOP) while `pmget.py` runs. Resume: `pkill -CONT -f "epstream.py|epget.py"`.

## 2026-12-24 11:24 Dusty star: did it catch its dust from a cloud? (question of the coordinator; rules written BEFORE the dust maps and the list of discs were opened)
The idea came after the fact: the star has v(LSR) near that of the clouds L183/L134, 2 to 3 degrees away. So chance is counted with controls.
1. **Cloud distance:** step in reddening of Gaia stars against distance in the fields of L183, L134 and of the star itself; density of the 3D dust map (Edenhofer 2024) along these lines. "Near" means: cloud distance and star distance agree within the errors and the gas within 5 pc of the star is denser than the average of the map at that distance.
2. **Velocity:** v(LSR) of the star against CO/NH3/HI of the clouds.
3. **Chance:** K dwarfs of 60 to 150 pc with a Gaia velocity, all sky: fraction with (a) at least as much dust within 5 pc (largest density in the map), (b) |v(LSR) of the star - v(LSR) of the gas| no larger. (b) with the 21 cm spectrum of HI4PI at the position of each star if it can be read, else with the fixed cloud velocity for stars in the same region.
4. **Budget:** Bondi-Hoyle capture, settling radius, time, against the grinding time of 1 to 8 years.
5. (11:35, before the test was opened: the Gaia archive is too slow, so the controls are the dwarfs of search 5 with the same rule for distance and latitude but any brightness.) **Population test, frozen:** stars = discs of the table in arXiv:2607.06684 inside the map (69 to 1,250 pc), this star NOT included. X = mean dust density of the map in a ball of 10 pc around the star. Controls: 200 real Gaia stars each, distance within 5%, galactic latitude within 3 degrees (same sign), G within 1 mag, any longitude. Statistic: mean over the discs of the rank of X among the controls (0 to 1), one-sided p from the uniform law (sd 1/sqrt(12 n)). Opened once. p < 0.01 = yes; p > 0.1 = no. Second list, only as support: single dwarfs with strong heat of search 5 without other class.

## 2026-12-24 11:29 Search 6: decision: log entry, NO node. The limit reported earlier was too good
- The 27 planets with p < 1e-4, each with a class: timing variations or errors of the catalogue centre (Kepler-9 b, KOI-1271, -134, Kepler-419 b, -396 c, -1716 b, -51 d, -539 b), eclipsing and heartbeat binaries (KOI-648, -820, -3761, -5156, -7360, -7061), dust tail (Kepler-1520 b), spots (Kepler-3 b, -63 b, -210 c, -1627 b, -1524 b, KOI-437, -1784, -883, -7415), gravity darkening (Kepler-13 b), only 3 to 7 passages (Kepler-90 h, -1514 b).
- Kepler-1514 b (7 passages, S/N 1,244, quiet star, p = 3e-6) was the only one without a class. A perfectly round planet put at the same 7 times gives p < 1.5e-7 in half of the trials: the 30 minute sampling of a steep edge, not a shape (`data/life/tmp_1514.py`). So p is not valid for planets with few, very precise passages.
- **Correction:** the injections counted "seen" cases in which the fit of `tsym.measure` broke down (all points at the edges clipped, numbers of 1e5 ppm; KOI-883 with a half disc). With the exact shapes and the null covariance (`tsshape.py`) only 31 planets can tell a wedge from a disc at 3 sigma, and 20 a half disc: free centring and 30 minute exposures hide most of the signal. Limit: fewer than about 10% (95%) of such planets are wedges, not 4%.
- That limit is too weak for a node. A better test needs short cadence data of the 100 deepest transits. Low priority.

## 2026-12-24 11:29 Dusty star: a mistake in the node, found while checking the cloud idea
- The text says that the grains "grind down and are blown away". Mie calculation (`data/life/dusty/beta.py`): the light of a star of 0.11 suns pushes silicate grains with at most 0.14 of its gravity, dirty ice 0.38, pure carbon 0.64. Only pure carbon grains near 0.1 micrometres can leave (limit 0.5). So the dust can grind but it stays, until light drag takes it: 3,000 to 18,000 years from 2 AU, longer for 1 micrometre grains. A constant heat over 27 years is NOT a puzzle. The puzzle that remains is the age: the dust must be younger than some 10,000 to 100,000 years around a star older than 40 million.
- Gas at the place of the star: Edenhofer map along the line of sight: about 3 H atoms per cm3 at 103 pc, peak 8 per cm3 at 111 pc (smeared by about 10 pc). 21 cm line towards the star (HI4PI tool, `clhi.py`): 6.4e20 per cm2, peak at v(LSR) = 0.0 km/s, not +2.4. Star: +3.6 +- 0.6, so it moves away from us faster than the gas, INTO the sheet from the near side.
- SFD map within 2.5 arcmin of the star is smooth to 2% (E(B-V) 0.134 +- 0.002): no small dense clump at the star.
- Star against LSR across the sky: -4.4 (l), +3.9 (b) km/s. If the cloud rests there, the relative speed is 6 to 7 km/s, not 2.

## 2026-12-24 11:33 Proposal B: method and rules, FROZEN before any result at a technetium or promethium line was computed
- `pmget.py` puts every HARPS spectrum on one grid (0.8 km/s, rest frame). `pmfit.py`: for each spectrum and line, the 60 most similar spectra of OTHER stars (compared in 4150 to 5280 angstrom without all target lines) predict 5 angstrom around the line; the line itself (+-0.10 angstrom) is left out of the fit; what is left there is the width EW. Test on 40 stars with europium and samarium: scatter 0.3 to 0.6 milliangstrom per line.
- Lines (`pmlines.py`): 15 of Pm II with calculated strengths (Fivet 2007), 7 of Tc I (NIST). Weights: expected strength / variance, variance = squared robust scatter over 40 common velocity shifts of the whole list (24 to 150 km/s) in the same star plus squared scatter of that line over all stars.
- Statistic T per element = weighted sum / its error; z = T / (robust width of T over all stars). Null: the same with the shifted lists, and the negative side.
- Candidate: z > 6, at least 3 lines (technetium 2) above 2 sigma alone, no line that contradicts by more than 3 sigma, seen in the second spectrum too when there is one; not a giant below 4,000 K for technetium (natural there). Then: rare earth abundances of the star, blends, binaries, by eye.
- Controls: europium and samarium with the same code (stars known to be rich in them must come out); red giants with technetium.
- dev half = even star numbers; look at held half once.

## 2026-12-24 11:38 Dusty star and the cloud L134/L183: results of the six tests
1. **Place:** L183 121 pc, L134 105 pc, front edge 105 +- 8 pc (A&A 611, A9). Edenhofer map (`clmap.py`, mean cube in `data/life/eden_mean.npy`, 1.6 GB, can be deleted): peak at 111 pc on the line to the star; mean within 5 pc of the star 5 H per cm3. Only 1.5% of 33,471 K dwarfs at 80 to 150 pc have more (0.2 to 4% when the distances are off by 5 pc).
2. **Speed:** v(LSR) star +3.6 +- 0.6, core of L183 +2.41 (arXiv:0906.3632), hydrogen towards the star 0.0. Across the sky the star moves at 5.9 km/s against the LSR; the cloud is not measured. For cloud drifts of 2, 3, 4.5 km/s per axis the chance to agree within 2 km/s is 1, 4, 4%.
3. **Chance of the speed:** 12 of 150 random K dwarfs (4,000 to 4,600 K, 85 to 120 pc, |b| > 20) are within 3.6 km/s of the peak of their own hydrogen (`clchance.py`).
4. **Budget (1% dust, sound speed 1 km/s, 0.004 to 0.05 Moon):** 3 atoms per cm3: 5,400 to 68,000 years at 1.2 km/s, 74,000 to 920,000 at 3.6, 0.5 to 6 million at 7. Light drag removes the grains from 2 AU in 4,000 to 50,000 years. So only a nearly co-moving cloud works. The coordinator's number (1000 H2 per cm3) needs a dense clump, and the infrared map excludes more than about 40 per cm3 on 0.2 pc at the star.
5. **Population test, opened once at 11:36:** 19 discs of arXiv:2607.06684, mean rank 0.492 (expected 0.5 +- 0.066), p = 0.55. **NO link between extreme dust discs and clouds.** High ranks: HD 145263, HD 166191 (10 to 15 million years, still near their birth clouds), HD 23514 (Pleiades), BD+20 307. The second list (own heat matches) was not used: cirrus itself makes false heat sources, so the test would be biased.
6. **Literature:** Scicluna 2014 (arXiv:1405.6051) proposes new discs from clouds for stars of 5 to 10 million years or more; Kalas 2002: dust lit up by a star inside a cloud, far out and cold, not our case. No paper on this star found under IRAS F15452-0120, TIC or 2MASS name. SIMBAD still down.
- Node changed: new section on the cloud, blow-out claim corrected (light drag instead), summary shortened from 1,240 to 729 characters, verify.py section 6.

## 2026-12-24 11:46 Proposal B: two others were there days before (found before any own result was seen)
- Guillochon, arXiv:2612.32630 (19 Dec 2026): technetium as a beacon, limits for 222 selected stars, no detection. Promethium not searched.
- Public repository troymessinger/technosignature-search, "track N" (AI-run, not peer reviewed): Tc, Pm, Th, U in 4,591 HARPS stars against 30 twins; no candidate; 5 sigma limits 15.5 (Tc) and 12.4 milliangstrom (Pm, two lines). 10 milliangstrom lines are recovered in 6% (Tc) and 0.5% (Pm) of the stars.
- What is new here: the 60 star prediction leaves only 0.3 to 0.4 milliangstrom of scatter per line, and 15 Pm lines with calculated strengths are added up. That is 20 to 40 times deeper. Worth finishing as "the same question, 20 times deeper", with credit to both in the first paragraph.
- Clean run passed 11:46 (`cv_k2.log`). SLUG READY sent. `eden_mean.npy` deleted (make again with `clmap.py`).

## 2026-12-24 11:48 Coordinator: dusty star goes to the auditor (planets). Orders for proposal B and after
- B: (1) limits as physical amounts: grams of Tc/Pm in the mixed outer layer, tonnes per year for the half-lives, against world nuclear waste, as a function of stellar type; rank stars by this. (2) Positive controls from the same code: Tc in S/AGB stars, Przybylski's star and other peculiar stars. (3) Every candidate line in ALL lines with the right ratios, temperature scaling, not following metals or neighbours (Ru, Mo, Nd, Sm). One opening. (4) Candidates are anomalies with natural explanations.
- Then three proposals for the next goal, one about life itself (not technology), where a yes or no would change minds.

## 2026-12-24 12:00 Proposal B: controls passed, main run started (rules of 11:33 unchanged)
- **Positive control technetium** (`pmuves.py`, `pmuves2.py`; UVES spectra of red giants with a published verdict, Uttenthaler 2019): the 5 highest z of 41 usable stars (7.8, 7.8, 7.4, 5.6, 3.7: S Gru, R Hor, Plaut 3-1347, W Cet, L2 Pup) are all published as rich in technetium; no star without it is above 2.5. Rank test p = 5e-4. Missed: three carbon stars, R Hya, Plaut 3-626 (low S/N or bad velocity).
- **Positive control in dwarfs** (europium, samarium as if unknown, 1,052 spectra): the code finds 18 Sco (HIP 79672, known for its small excess of heavy elements), HD 222368, HD 189567, and so on, with errors of 0.36 milliangstrom.
- First spectra of all 2,939 stars and the sunlight set are read (3,700 files); `pmget.py` stopped, second spectra are fetched only for candidates. Lanes 1 and 2 of search 3 and epget are paused (SIGSTOP) while `pmfit.py dev` and `held` run (logs `pmfit_dev.log`, `pmfit_held.log`).
- Width per abundance: `pmsyn.py` (PySME, LTE, own environment `data/life/venv`), table `data/life/pm/ew_grid.csv`. Sun: log eps(Pm) = 1 gives 22 mA at 4186.03, log eps(Tc) = 2 gives 35 mA at 4031.63.

## 2026-12-24 12:01 Next goal: three proposals (to be sent with the result of proposal B)
1. **LIFE: how often does the search for signs of life find life where there can be none?** The recipe that gave dimethyl sulfide in K2-18 b (3 sigma), applied unchanged to all published JWST transmission spectra of planets too hot for it (32 planets above 700 K, about 100 tables, NASA archive), plus injections. Answer: the true false alarm rate of "3 sigma" for DMS, DMDS, methane, ammonia and every other claimed molecule. No such control sample found in the literature (searched 12:05). Cheap: tables, HITRAN cross sections and code exist from proposal C.
2. **LIFE: air on TRAPPIST-1 e, with planet b as the control.** Visits in which e and the airless b cross the star within hours (programme 9256): the ratio e/b removes the star's spots without a model. Checked at MAST 12:02: public are 4 visits of programme 1331, 6 of 6456 and 8 of 9256 (NIRSpec PRISM).
3. **Technology: finish the search for laser flashes** in single Gaia visits (search 3, about 45% read) with the Earth transit zone channel: a limit for 35 million stars.

## 2026-12-24 Coordinator: YES to proposal 1 (false alarms of the search for life, on hot planets). Orders
1. Novelty: has anybody used hot planets as a null? 2. Copy the published recipe (Madhusudhan 2023, 2025: molecules, priors, clouds, offsets, evidence with and without the molecule, conversion to sigma). First control: K2-18 b must give the published strength for CH4, CO2, DMS. 3. Two versions: complete hot background, and the temperate recipe unchanged; second null: smooth model spectra with real noise, white and correlated. 4. Frozen list of molecules that cannot be there (DMS, DMDS, CH3Cl, C2H6, N2O, CH3OH, PH3, isoprene ...): sigma found against sigma expected. 5. Injections of the claimed amount. 6. Several reductions of one planet. 7. Freeze, open once; K2-18 b is only a control. 8. No team is accused. **Report after the K2-18 b control in five lines.**
