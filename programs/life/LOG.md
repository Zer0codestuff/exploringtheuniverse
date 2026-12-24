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
