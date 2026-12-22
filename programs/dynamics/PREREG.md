# Preregistration: does gravity between wide-binary stars change at low acceleration? (Gaia DR4, epoch-vetoed sample)

Frozen 2026-12-21, before any velocity statistic of a pair with g_N < 1e-9 m/s^2 was looked at. File hashes are in `PREREG.sha256`; `wb_run.py unseal`
refuses to run if any of them changed.

## What was already known when this was written
- Kupferberg (github connerkup/gaia-dr4-wide-binaries, Zenodo 24962685) unblinded DR4 on 2026-12-07 using catalogue vetoes only. Seen: low-acceleration
  gamma = 1.103 +0.030/-0.036, high-acceleration control 1.035 +0.015/-0.017, simple QUMOND excluded at 12.9 sigma, 2.3 sigma offset from Newton.
  The outcome of a catalogue-level DR4 test was therefore known to the analyst. The blind protects against tuning, not against that prior knowledge.
- DR3 papers disagree (Chae and Hernandez: boost near 1.4; Banik, Pittordis, Sutherland, Shepherd: Newton). Boufourou (arXiv:2608.24556) shows that the
  coupling of eccentricity and residual triples can fake gamma near 1.1.
- What is new here: raw epoch astrometry of both stars of each pair, a veto on their own accelerations, orbits and scatter, the efficiency of that veto
  measured by injections into the real scanning sequences, and residual-triple templates made of the injected companions that survive it.
- High-acceleration pairs (g_N > 1e-9) were not blinded; their fit (stage `control`) was run before the freeze and is listed below.

## Sample
Gaia DR4, parallax > 4 mas at S/N > 20, |b| > 15 deg, G < 16 for both stars, projected separation 100 to 30,000 AU, parallaxes consistent within 3 sigma,
x < 5, both on the main sequence (dms between -0.5 and 0.8 mag), RUWE < 1.4 for both (this also removes DPAC binaries), velocity noise below 0.2 v_c,
no third star brighter than G = 17 in a loosely bound configuration, no bound star with 17 < G < 20.5 inside the pair separation, no DPAC resolved inner pair.
x = v_sky / sqrt(G M / s); psi = angle between separation and relative velocity, folded to 0..90 deg. Perspective is removed with the radial velocity.
Masses come from `mlr.py`, calibrated on 387 DR4 visual orbits. Bins in log10 g_N [m/s^2]: [-11.6,-10], [-10,-9.5], [-9.5,-9], [-9,-8], [-8,-6] (control).

## Epoch veto (per star; a pair passes if both stars pass)
T7 = N ln(RSS5/RSS7) (acceleration), TO = max over 200 frequencies of N ln(RSS5/RSS9) (orbit), R = scatter over the magnitude noise floor.
C1: no veto. C2 (primary): T7 <= 10.2, TO <= 27.5, R <= 1.93 (99th percentiles of the null trials). C3: 5.1, 21.0, 1.32 (90th).

## Model and primary statistic
Per bin, a mixture of binaries, p(e) = (1-w)(1+alpha)e^alpha + w U(0, 0.7), pairs with a surviving hidden companion (fraction f3, 0 to 0.7), and chance pairs. Gravity scales x by
sqrt(gamma). alpha, w and f3 are free in every bin with flat priors. At fixed projected separation an orbit with s/a = rho is weighted by rho^beta, where
dN/dlog a ~ a^-beta; beta = (0.70, 0.60, 0.55, 0.38, 0.20) per bin comes from the separation distribution alone.
**Primary: the amplitude A in gamma_i = K [1 + A (B_i - 1)], B = (1.390, 1.280, 1.076, 1.004, 1.000), K flat in 0.85 to 1.15, sample C2, f3 free per bin.**
A = 0 is Newton. A = 1 is a MOND-like boost with the Galactic external field, 1.40 in the deep regime.
Secondary: gamma per bin; ratio of the lowest bin to the control; the tied fit, where one companion occurrence per star predicts f3 in all bins; C1 and C3.
Quoted error on A: the 68% interval widened by 1.25 (mock coverage), and 0.13 systematic added in quadrature (largest mock bias 0.124, for a companion law rich in low masses).

## Decision rules, with sigma_A the quoted error
- MOND-like boost excluded if A + 3 sigma_A < 1. Newton excluded if A - 3 sigma_A > 0. Otherwise the test is reported as inconclusive for that hypothesis.
- A detection of a boost needs, in addition: K between 0.9 and 1.1; A(C3) and A(C1) consistent with A(C2) within 2 sigma of their independent parts;
  no sign change under any template law; both mass halves and both distance halves positive. If A falls steadily from C1 to C2 to C3, the boost is attributed to triples.
- The pairs rejected by C2 must show a larger f3 than the accepted ones; if they do not, the veto is not doing its job and this is said in the abstract.
- All variants listed in `wb_run.py: everything` are reported, whichever way they fall. Any analysis added after unsealing is labelled post hoc.

## Gates passed before the freeze
- `wb_mock2.py`: 11 universes (7 Newton, 4 MOND-like) x 40 seeds x 3 veto levels, with companion laws, eccentricities and flybys that differ from the templates
  (`data/dynamics/mock6_summary.txt`). At C2 the mean A is 0.005 to 0.124 for Newton and 1.04 to 1.10 for MOND; scatter 0.07 to 0.22; the wrong hypothesis is
  never preferred in 440 universes. With the true semi-major-axis slope
  off by +-0.25 in all bins (320 more universes), mean A stays within 0.05 of the truth and one universe prefers the wrong hypothesis.

- High-acceleration control (stage `control`), C2: gamma = 0.964 [0.933, 0.991] in [-9,-8] and 0.985 [0.952, 1.020] in [-8,-6]. chi2 of the x histogram 13.1/23
  and 47.6/22; the second is formally poor, its residuals scatter without a trend and there is no excess beyond sqrt(2).
- Changes made because of the control, all before unsealing: the first templates assumed log-uniform semi-major axes and a pure power law in e and gave
  0.917 and 0.943. The rho^beta weight (slopes from separations only) and the U(0, 0.7) term (+26 in ln L on the control) were added for this reason.

## Known limits
The veto finds 91% of companions with P = 1e4 d, 38% at 1e5 d and 5% at 1e6 d. Companions with periods of 100 to 3000 yr survive any DR4 epoch test and are
modelled, not removed. MOND predictions depend on the interpolating function and external field; A measures the boost in units of the quoted B_i only.
