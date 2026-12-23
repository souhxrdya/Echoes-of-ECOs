# Protocol

Written before any object of section 3 was evolved. `results/predictions.json` holds the predictions; `study.py` refuses to evolve these objects unless that file is
committed and unchanged. Later changes are listed in section 6 and never replace an earlier number.

## 1. What is tested

DERIVATION.md predicts, for object minus hole with identical data, two numbers q0 = B J_Pi and q1 = alpha J_Pi + B J_g that control

- the time integrals at finite radius, M0 = int R dt and M1 = int t R dt, at x = 6 (between object and most of the source) and x = 34 (outside most of it);
- the radiation field at null infinity: zeroth and first moment zero, second moment (2/15) q0, third moment -(2/5) q1 after the known logarithm.

In addition: two absorbing walls at the same radius (q0 = 0), the complete field of one object for data chosen so that only absorption contributes, a boundary that
imitates both numbers of the hole (q0 = q1 = 0), data without projection on the static solution (q0 = q1 = 0), and l = 3.

## 2. Already seen (development)

| Case | Role |
|---|---|
| the exploratory table for walls at x = -13, WH 2.005, GS 0.455 with two pulses | hypothesis; reproduced to the printed digits by the new solver (`tests/test_solutions.py`), and repeated with 45 digits down to s = 1e-11 |
| walls at r = 4 (zeta = 2, 0.5), GS 0.455, imitation at r = 4; pulses in, out, kick, zero | choice of the numerical method, of the uncertainty rule and of the targets (`results/development.json`) |
| all objects of `boundary-tests` | finite-radius results known; used again only as an audit of that calculation |

## 3. New cases

Objects: GS of compactness 0.4273; WH with throat 2.337; Dirichlet wall at x = -7.3; walls at x = -4.6 with zeta = 3.2 and 0.37 (same B, different absorption); imitation of the hole at r = 3.
None of these values occurs in the tracked files of the repository. Pulses: `in`, `out`, `kick`, `zero`, and for single objects `no_impulse` (`radiation/cases.py`). J_Pi is positive for `in` and
negative for `out` and `kick`; `zero` has J_Pi = J_g = 0 with large g and Pi.

## 4. Measurement

The wave equation is evolved from the slice t = 0 to future null infinity with spectral elements (`radiation/evolve.py`), object and hole separately. No amplitude or time shift is fitted, nothing is
filtered, smoothed or detrended. (q0, q1) follow from the truncated second and third moments of the record and the universal tail, which contains the mass and the clock but no
property of the object. The raw truncated moments are kept.

**Uncertainty.** Sum of the absolute changes when (i) elements are 20 per cent shorter and of degree 22 instead of 18, (ii) the time step is halved, (iii) the slices bend elsewhere, near the hole and far out, plus
the largest change while the record grows from U/1.5 to U. U is the record end with the smallest uncertainty, separately for every number. **The prediction is never used**: not
in the uncertainty, not in the choice of U.

**Checks that do not involve the moments:** exact flat-space waves; two different discretisations of the hole; energy balance between the slice, null infinity and the horizon; the waveform point by point
against an inverse Fourier transform of the older, separate frequency-domain solver.

**A caution.** For any autonomous linear scheme the time integral of the discrete solution is the static solution of the same discrete operator. This holds for the characteristic scheme of `boundary-tests` and for this
one. Agreement of a time integral with a static solution is therefore evidence about the evolution only to the extent that the evolution itself is tested independently, which is the purpose of the checks above.

## 5. Verdicts

Precision targets are fixed in `predictions.json`: 1e-3 of max(|B|,1) int D|Pi| for q0, 1e-2 of max(|alpha|,1) int D|Pi| + max(|B|,1) int D|g| for q1, 1e-5 of the same sizes for M0, M1; for single objects
1e-2 of the hole's absorption for q1. Absolute sizes are used because several predictions are zero.

- **inconclusive**: uncertainty above the target;
- **agreement**: uncertainty within the target and |measured - predicted| <= 3 uncertainties;
- **disagreement**: uncertainty within the target and a larger difference.

What would refute the theory: a disagreement that survives refinement for any object that satisfies the hypotheses; a non-zero converged zeroth or first moment; a second moment for the pair or for the imitation;
a third moment of a lossless single object with `no_impulse`.

## 6. Deviations and failures

**1. First results of the withheld objects** (`withheld.json`, first part of `withheld_more.json`; rule of sections 4 and 5 unchanged). Object minus hole, l = 2: 100 agreements, 44 inconclusive, no
disagreement; first minus second wall: 24 of 24 agreements. Inconclusive are nearly all numbers of WH 2.337 and of the Dirichlet wall at -7.3, and five numbers of other objects. One object alone:
2 of 14 are agreements, the rest inconclusive. l = 3: the 12 finite-radius numbers at x = 6 agree, everything else is inconclusive. A repetition gives the same numbers to the last digit.

**2. A second reading of the same records, added after these results.** (q0, q1) are also read from the transform of the record at small real s, where waves that still ring at the end of the record are suppressed:
the polynomial through (2l+1) c(s) H(s) at 11 points of 0.008 <= s <= 0.06, value and slope at s = 0; uncertainty: the same variants, a 30 per cent larger range of s and a record shorter by a quarter. Range and
number of points were chosen on GS 0.455 and on the wall r = 4, zeta = 2, not on the withheld objects. Because it was added afterwards its results
(`withheld_transform.json`, `withheld_more_transform.json`) are reported separately and do not replace those of item 1. The transform uses the prefactor c(s) of outgoing waves, computed once for the hole exterior.

**3. Cause of the inconclusive cavities.** The slowest modes are 0.3637 - 0.0193i for WH 2.337 and 0.3681 - 0.0093i for the Dirichlet wall. The time step was 0.5 from t = 400 and is doubled every 200 steps, so
that it does not resolve these waves while they still ring; the integrator is stable but the ringing is then integrated wrongly, which the halved time step detects. The method was at fault, not the rule.
The two objects are evolved again with steps of at most 1 until t = 3000 (`withheld_second.json`).

**4. l = 3 at null infinity.** The precision goals of `predictions.json` cannot be reached: q0 and q1 follow from the third and fourth moments, weighted by u^3 and u^4, of a residual of size 1e-4 to 1e-6.
A stronger signal is needed. The walls at r = 4, used in development for l = 2 only, are taken for l = 3; predictions in `predictions_second.json`, committed before the evolution.

**5. Results of the repetition** (`withheld_second.json`). First reading: the finite-radius numbers of WH 2.337 and of the Dirichlet wall agree (15 of 16 for M0, 13 of 16 for M1), while (q0, q1) stay inconclusive but
for one: weighted by u^2 and u^3 the ringing is still too large. l = 3: all 24 numbers agree. Second reading: q0 agrees in 8 of 8 cases, q1 in 5 of 8; the other three belong to the Dirichlet wall.

**6. One disagreement, and a second one that the verdicts hide.** Second reading, l = 3, wall r = 4 with zeta = 2, pulse `kick`, M1 at x = 34: measured -2.10488229e-4, predicted -2.10489523e-4, difference 1.3e-9,
uncertainty 3.7e-10. It stays in the table. A number with the verdict "inconclusive" (imitation at r = 3, `kick`, M1 at x = 34; predicted 0, measured -1.6e-9, uncertainty 1.1e-10) is also far outside its uncertainty.
The evolution is not the cause: the transforms of the high-precision solver, taken at the same 11 points, give the same wrong values with the same polynomial, and the first reading of the same two records agrees
(8e-13 and 1e-12). The polynomial is too crude at x = 34, and its error happens to be nearly the same for the two ranges of s that the uncertainty compares.

The same defect was present in the development cases and was overlooked: the range of s had been chosen by looking at q0 and q1 only, and `development.json` had been written before the final choice. Written again with
the final range it contains five disagreements of the second reading, all at x = 34 and up to 88 uncertainties large; the first reading of the same five numbers agrees. `second_reading` in `checks.json` applies the
polynomial to exact transforms for all 288 numbers of the second reading, development included. The deviations are reproduced to about 1 per cent, so they come from the polynomial. For q0, q1 and at x = 6 its bias stays below the
quoted uncertainty (at most 0.5, 0.7 and 0.93 of it); at x = 34 it exceeds the uncertainty in 13 of 96 cases. **Finite-radius numbers are therefore taken from the first reading only.**

**7. The audit of the older finite-radius cases needed three attempts.** Three formerly withheld objects of `boundary-tests` (GS 0.455, wall x = -13 with zeta = 0.6, WH 2.013) were evolved with the older compact pulse
(half-width 10, observer at x = 50). First attempt, ten cases with the default settings: inconclusive throughout; the trapped waves were not resolved and, for WH 2.013, the slices bent so close to the
throat that they were not spacelike (`evolve.py` now refuses such slices). Second attempt, shorter time steps: B to 5 per cent; elements of degree 18 do not resolve this pulse, which is not analytic at
its ends. Third attempt, degree 26 and a record of 3500 M for the wormhole: `audit.json`. The uncertainties of this audit do not use the static solution, unlike the numerical floor of the older study, which was set by comparing with the static solution of the same grid.
All three agree with the static values, with uncertainties far larger than the older ones; the table is in RESULTS.md, section 2.

The older predictions for finite records contain an integral along the branch cut, first with 24 and later with 60 nodes; both versions remain in the history. Its accuracy (`old_cut.json`, three objects, units of the static values): 24 to 100
nodes change the correction of the first moment by at most 9e-9, a cut to 0.06 ... 0.18 instead of 0.12 by at most 4e-9; 12 nodes change it by 5e-5 and a cut to 0.03 by 1e-7. The path must lie on the cut: at a distance of 1e-12 the first moment is
wrong by 2e-6, at 1e-8 by 0.02 and at 1e-6 by 2, because the regular part of the transform then enters. The audit does not use this integral.

**8. A statement in the first version of DERIVATION.md was wrong.** It said that the second moment in t - x at a finite radius equals the one at null infinity if M = 0. The term 3 q1/(q0 r) was missing. Equation (6) is
the corrected formula, checked in `checks.py` (`finite_radius`).

**9. A prediction that could not be tested directly.** For the hole alone and data with int U Pi = 0 the leading late field should be (16/5) q1 u^-5. The records show u^-6 with an amplitude a hundred times larger. The next
coefficient of the same expansion explains it (`hole_alone` in `checks.json`); the u^-5 term would dominate only beyond u = 7e4 M. For such data the third moment is confirmed and the tail is not.

**10. Third set of predictions** (`predictions_third.json`, committed before the evolution): absorbing surfaces at x = -20 with amplitude reflectivity 1/2 and -1/2. Their static response is 3e-4, so that q0 is
practically zero and the third moment is the leading one; DERIVATION.md, section 6. Results (`withheld_third.json`): with the usual time steps 4 of 24 numbers agree in each reading and the others are inconclusive, for the
reason of item 3. After seeing this the two objects were evolved again with the steps of item 3. Then all 16 finite-radius numbers agree in the first reading, and in the second q0 and q1 agree for reflectivity 1/2 (both pulses)
and for reflectivity -1/2 with the pulse `in`; `kick` with reflectivity -1/2 stays inconclusive. The response of this last surface changes on the scale ln 2/(2 x 17.8) = 0.019, which is inside the range of s of
the second reading: the polynomial through exact transforms has nearly the same error as the measurement.

**11. Tally** (`python study.py tally`). 266 predictions were frozen. 166 are confirmed by the procedure fixed in advance, 33 more by the same procedure with resolved time steps, 31 only by the second reading. 36 never reached the
target: 24 for l = 3 behind the potential barrier, 8 for the Dirichlet wall, 2 for the imitation at x = 34, 2 for one membrane. None of the 36 deviates by more than 1.15 uncertainties. No prediction
fails in the first reading; one fails in the second (item 6).

**12. Added after the first write-up.** (a) Equation (6) and its values from transforms were committed before any record at a finite distance had been evolved. `extraction` evolves two objects and two pulses to 30M, 100M and 300M. For the pulse
`in` the ratios agree with the transforms (`finite_radius` in `checks.json`) within the change under finer elements or 5e-5, whichever is larger; the estimate (6) itself is off by up to 0.13, 0.017 and 0.004 at the three distances. The first
version of the text gave 40 per cent at 100M, which holds for one pulse only. (b) `absorption` in `checks.json` was added after the evolutions. Its limit A/64 follows from the
A of the frozen predictions; no value of it was predicted separately. (c) The first version said that the tail of the difference of two walls follows the prediction within 1 per cent up to u = 2000. The uncertainty is 2 to 6 per cent beyond
u = 1350, so the statement was too strong; it now ends there. No number was computed again for this.
