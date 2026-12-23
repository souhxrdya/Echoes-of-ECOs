# Protocol

Written on 2026-12-23, before any new case was computed. Base commit
`757c752a31475ac7a29dec24e3bb3f8434bbcb26` (corrected wormhole junction). Changes made after a result was seen are
listed at the end, with the reason.

Units: G = c = 1, axial quadrupole, exp(-i omega t). "Residual" means object minus Schwarzschild response.

## What has already been seen

These inputs and numbers informed the design and count as training data, not as tests.

- The library's E0 experiment (ingoing Gaussian, width 4, centre x = 55, observer x = 95, record 520 M) for BH, GS,
  WH and BS, and the pilot numbers in `bh.json`, `pulses.json`, `moments.json`, `controls.json`, which a rerun
  reproduces byte for byte.
- Study A: the pair C = 0.403730967954, eta = 1.205185351226; the windows [170,230) and [130,170); the refits in
  [130,190), [160,220), [190,250), [220,280).
- Study B: WH 2.005 with GS 0.47716923 and the three-pulse design.
- Study C: the time integrals of 5 GS, 4 WH and 3 BS records with three hand-chosen tapers, including the failure at
  WH 2.0005 (about 404 %); the static coefficients of the listed objects; the first-moment values near 12.5-12.8.

## Study A: a black hole and a gravastar with one common complex frequency

Question: a model that fits the ringdown fails on the earlier signal by 43 %. Is that failure caused by the interior?

- **Signals.** Total field at fixed areal radius. Three conventions: (a) the pilot's scaled tortoise positions;
  (b) equal areal radii and equal physical pulse on both spacetimes; (c) the same incident waveform at one exterior
  reference radius, matched on the ingoing part only.
- **Windows.** Relative to the time t_p of the largest |y| of the target: early [t_p-20, t_p+15), ringdown
  [t_p+20, t_p+80), late [t_p+85, t_p+130). The 5 M gaps are guard bands, equal to the delay bound. Half-open, step
  0.07 M on the target's clock.
- **Statistic.** E = residual norm^2 / target norm^2 in the window, and the same residual divided by the norm^2 of the
  target over [t_p-20, t_p+130), so that windows can be compared.
- **Freedoms.** N1: real gain, delay |d| <= 5. N2: N1 plus a constant phase rotation of the source (its Hilbert
  transform). N3: N1 plus free mass, prior half-widths 1 %, 5 %, 25 %. N4: any incident waveform of limited duration
  and limited incident energy. Both hypotheses always get the same freedom, and both fitting directions are run.
- **Prediction.** Parameters are fitted in the ringdown window only and then frozen. All local minima in the delay are
  kept; predictions are quoted as a range over every parameter set whose ringdown error is within a factor 2 of the
  best.
- **Withheld cases.** Sources: compact bump exp(1-1/(1-u^2)), half-width 12, centre 55; packet of width 6 with
  carrier 0.55, centre 55; Gaussians of width 2 and 7, centre 55; Gaussian of width 4, centre 45. Compactnesses 0.396
  and 0.412.
- **Controls.** BH-BH and GS-GS: identical source on different grids (numerical null), and different sources from the
  list above (confounding control).
- **Decision.** The early failure counts as a signature of the interior only if, at the same freedom, it exceeds the
  largest early failure of the BH-BH pairs whose ringdown error is no larger than that of the BH-GS pair. Otherwise
  the result is "conditional degeneracy", and the freedom that removes the distinction is named.
- **Floor.** Differences count only when they exceed 10 times the change between grids and between the time-domain and
  frequency-domain calculations.

## Study C: the static response in the time-integrated residual

Statement under test, for data supported in a common Schwarzschild exterior:

    int_0^inf R dt = B N,     N = D(x_o) J_Pi / 5,     J_f = int D f dx,

and, if the object absorbs nothing, -int_0^inf (t + J_g/J_Pi) R dt = (64/5) N. B is the coefficient of the decaying
static solution, computed without any time-domain input.

- **Estimator.** The running integral I(T) is averaged over endpoints with nonnegative weights that sum to one. The
  weights are fixed from the object's quasinormal frequencies alone. They may not depend on R, on I(T) or on B.
- **Bias.** For each case the signed bias left by every mode is predicted from frequency-domain residues before the
  time-domain integral is compared with B. This includes the pilot's failure at WH 2.0005 and WH 2.005 as control.
- **Withheld cases.** GS 0.455; WH 2.01; a reflecting wall at x = -20; partially absorbing walls at x = -10. For each,
  the predictions are written to a file and committed before the evolution is run. Withheld data: a compact bump
  closer to the object (centre 30, half-width 10, observer 50).
- **Decision.** Uncertainty U = grid error + predicted mode leakage + truncation bound (added, not in quadrature).
  Agreement: |estimate - prediction| <= U and U below 1 % of the prediction. Failure: difference above 3 U. Otherwise
  undetermined. Every case is reported, whatever the outcome.

## Study B: hiding slow modes with the source

- The complex amplitude of each mode is predicted from frequency-domain residues times F(z) = sum a_j exp(i z d_j),
  then compared with a direct evolution in which the copies are injected one after the other.
- Controls with equal span and equal output norm. Jitter of delays, weights and poles.
- Withheld: throat 2.006 with the unchanged 2.005 filter (transfer) and with a redesigned filter; excitation by the
  compact bump. The two claims are reported separately.
- No statement about a universal minimum span.

## How failures are reported

A case that misses its rule stays in the results table with its numbers. A calculation that was not run is called not
run. A quantity without an uncertainty is not used for a decision.

## Changes after results

1. 2026-12-23, study C. While the evolution code was being tested, absorbing walls at x = -10 (zeta = 3 and 0.4) and
   the small-frequency limit of a reflecting wall at x = -20 were computed. They are therefore no longer withheld and
   are reported as seen cases. The withheld walls are now: reflecting at x = -16; absorbing at x = -13 with zeta = 2
   and zeta = 0.6. GS 0.455 and WH 2.01 had not been computed and stay withheld.
2. 2026-12-23, study C. WH 2.01 was evolved once with the E0 data, to compare the two solvers, before its prediction
   was committed. Its time integral was not looked at, but it no longer counts as withheld. WH 2.013 replaces it.
3. 2026-12-23, study C, after the withheld comparison. The uncertainty of the extrapolated integrals left out that the
   extrapolation multiplies the rounding noise of the three grids by up to 85/45. With the first formula no case
   failed, but many zeroth moments came out "undetermined" although they differ from the prediction by less than
   1e-4 N. The corrected uncertainty is used in the tables; the verdicts of the first formula are stored next to it.
4. 2026-12-23, study A, after the pair matrix. When no BH-BH pair reaches the ringdown error of the BH-GS pair, the
   decision rule has nothing to compare with. The first version of the script counted such cases as a signature of the
   interior. They are now reported as "no eligible control".
5. 2026-12-23, study A. N4 fixed neither durations nor energies in advance. Ten symmetric and twelve one-sided time
   supports and four energy budgets were computed, and all of them are in `results/a_imitation.json`.
6. 2026-12-23, study A. A frequency-domain check of the gravastar with the bump pulse first disagreed with the
   evolution by 6e-3. The frequency sum had been cut at omega = 2.4, while a gravastar returns the bump's high
   frequencies. The difference fell steadily as the cutoff was raised and is 8e-6 with the cutoff at 14.
7. Analyses that were added after results were seen, and are therefore exploratory: the map of mode coincidences, the
   exact imitation formula and its direct evolution (`locus`, `exact`, `demo`), overtone sums, other source histories
   and whole-record comparison in study B (`histories`, `whole`), the diffuse star and the comparison with published
   Love numbers in study C (`star`, `love`). For the star the first moment missed 64/5 by up to 0.83; the effect of the
   truncated tail was computed afterwards and accounts for it.
8. 2026-12-23, study A, while the write-up was checked. One control pulse starts 10 M closer to the object. That is almost
   a pure time shift, but the delay bound of 5 M does not allow for it, and this pulse supplied the largest control errors
   (950 % and 893 %). All comparisons were repeated with delays up to 15 M (`matrix 0-3:15`). The outcome of the
   decision rule changes from 3 exceeded, 3 not exceeded, 6 without a control to 6, 3 and 3. Both sets are in
   `results/a_matrix.json`. The rule depends on the delay bound, so no conclusion is based on it alone.
9. 2026-12-23, study A. The error range over all nearly equivalent parameter sets now always includes the best fit.
   Before, some very good fits fell between the points of the delay grid and had no range.
10. 2026-12-23, study C. After the predictions had been committed, the integral over the late-time tail was refined from 24
    to 60 nodes. `results/c_predictions.json` is kept as committed. Computed again, its values change by at most 9e-9.
