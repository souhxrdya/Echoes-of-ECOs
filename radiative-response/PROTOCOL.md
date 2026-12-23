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
| the exploratory table for walls at x = -13, WH 2.005, GS 0.455 with two pulses | hypothesis; reproduced, and repeated with 45 digits down to s = 1e-11 |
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

(none yet)
