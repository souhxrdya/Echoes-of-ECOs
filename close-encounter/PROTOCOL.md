# Protocol

Written before any case of section 3 was evolved. `results/predictions.json` holds the predictions; `study.py withheld` refuses to run unless that file is committed and unchanged. Later changes are listed in
section 6 and never replace an earlier number.

## 1. What is tested

A body of small mass passes an object without a horizon and, on the same orbit, a black hole. R is the difference of the two waves. For every harmonic, with D the decaying static solution, S the source of the moving body,
B and A the static response and the absorption of the object, alpha = (64 - A)/5,

    J = int int D S dt dx ,   J1 = int int t D S dt dx ,   q0 = B J ,   q1 = alpha J - B J1 ,

- at null infinity: zeroth and first moment of R zero, second moment (2/15) q0, third moment -(2/5) q1 after the known logarithm (for polar waves with q1 - q0/2 in place of q1);
- at a fixed place: int R dt = D q0/5 and int t R dt = -D q1/5;
- at real frequency: R = b(w) Psi_H, with Psi_H the wave that enters the horizon of the hole and b a function of the object alone.

New compared with `radiative-response/`: the source is a body on a geodesic instead of a pulse, and polar waves (Zerilli-Moncrief function) are included.

## 2. Already seen (development)

Orbit with periastron 4.4 and velocity 0.1 at infinity; gravastars 0.4273 (axial) and 0.30 (polar, shell with v^2 = 0.9), wall at x = -7.3 with zeta = 3 (both). The same orbit was used while the evolution code was written, together with WH 2.337
and gravastars 0.40 and 0.4273 in polar waves; those two ring for more than 300M and their moments cannot be read from a record of 3000M. Results of the final procedure: `development_*.json`.

One change of the rule came from these cases: the uncertainty of the two integrals at a fixed place now contains the rounding level of the record (section 4). Without it one of 96 numbers, M0 at x = 34 for the wall, missed the prediction by
1.3e-11 with a quoted uncertainty of 0.9e-12.

## 3. Withheld cases

Orbits (periastron, velocity at infinity): (4.15, 0), (5.3, 0.25), (7.2, 0). Axial waves, m = 1: gravastar 0.435, wormhole with throat 2.25, wall at x = -5.1 with zeta = 2.2. Polar waves, m = 2 and 0: gravastar 0.33 whose shell has v^2 = 0.8,
reflecting sphere at x = 0.4 (Psi = 0), the same wall. None of these objects or orbits has been evolved, and no other result for them has been looked at.

## 4. Measurement

The body acts as a source inside r = 28 and is switched off smoothly until r = 45; it is spread over a Gaussian of width 0.25 in x. Predictions use exactly this source. Object and hole are evolved separately to null infinity
(`encounter/evolve.py`); no amplitude, time or phase is fitted. (q0, q1) follow from the truncated second and third moments and the universal tail, as in the previous stage.

**Uncertainty.** The rule of the previous stage: sum of the changes under finer elements, halved time steps and other slices, plus the change while the record grows from U/1.5 to U; U is the end with the smallest uncertainty. For the integrals at a
fixed place the rounding level, measured in the last fifth of the record, times the length of the record is added. The prediction is not used anywhere in this.

## 5. Verdicts

Targets are stored with the predictions. In units of s0 = max(|B|, 1) int |D S| and s1 = max(|alpha|, 1) int |D S| + max(|B|, 1) int |t D S| they are 1e-9 s0 and 1e-6 s0 for the zeroth and first moment, 1e-4 s0 for q0, 1e-3 s1 for q1,
and 1e-7 s0 D/5 and 1e-7 s1 D/5 for the integrals at a fixed place. This is ten to a million times stricter than in the previous stage; the development cases reach it. The sizes are integrals of absolute values because several
predictions are zero or nearly zero: for m = 2 the contributions of the two halves of the orbit cancel.

- **inconclusive**: uncertainty above the target;
- **agreement**: uncertainty within the target and |measured - predicted| <= 3 uncertainties;
- **disagreement**: uncertainty within the target and a larger difference.

The complete transforms at eight frequencies are compared as well; there the prediction is b(w) Psi_H from the frequency-domain code, and the relative difference is reported without a verdict.

What would refute the theory: a disagreement that survives refinement, for either parity.

## 6. Deviations and additions

Sections 1 to 5 are as committed before the first withheld evolution.

1. **A wrong statement in section 2.** The last sentences there say that the rounding term removed the only mismatch in development. They were written before the development cases were run again. The mismatch is still there: M0 at x = 34 for the wall
   and m = 1 differs from the prediction, -1.3429264e-5, by -1.3e-11, 15 times the quoted uncertainty. It is counted as a disagreement. The offset is steady for records from 700M to 2900M, so it does not come from the late field. The static
   problem of the same grids, solved without any evolution, has the same offset (-1.4e-11), and a change of the matrix entries by at most one unit in the last digit scatters it by 5e-12: the two fields that are subtracted have
   time integrals of 3.45. Rounding of the matrix is the same in every time step, the variant with halved steps shares it, and the two other variants happened to agree within 1e-12. The rule of section 4 can therefore miss an error of about 1e-11
   in the integrals at a fixed place. It was not changed.
2. **The first run of the polar cases stopped with an index error** before it gave any number. Next to a wall with Psi = 0 the smeared body reaches the first element, whose node at the wall does not exist. Corrected in `encounter/evolve.py` and
   tested on a sphere at x = 0.9 with the development orbit, which is not a withheld case: complete transforms within 1e-6 to 6e-12. The predictions are unchanged, and the axial cases, evolved before, are not affected.
3. **Two of the withheld numbers disagree**: Im q1 of the reflecting sphere for m = 2, by -7.9e-3 with a quoted uncertainty of 0.8e-3 (orbit 4.15, prediction 64.3157) and by -5.4e-3 with 1.6e-3 (orbit 5.3, prediction 42.2025). They stay counted as
   disagreements. The cause is the reading, not the evolution. The rule corrects a finite record with the first two orders of the late tail. The same rule, applied to the exact late field, which is an integral along the branch cut of the transform
   and needs no evolution, gives -7.9e-3 and -5.2e-3 (`checks.py late`). The quoted uncertainty is too small because the neglected order passes through an extremum near U = 700M, where the change with the length of the record is small. In all 90
   readings of q0 and q1 the measured difference minus that of the exact late field is within the uncertainty (at most 0.95 of it); without this step 9 of 90 are outside. This check was written after the results were known. No verdict was changed.
4. **Some of the numbers cannot fail.** For m = 0 the source is even in time and real, so the imaginary parts vanish in the predictions and in the evolutions. That concerns 72 of the 432 withheld and 16 of the 96 development numbers. Counts in RESULTS.md
   leave them out: withheld 312 agree, 46 are inconclusive (40 of them integrals at x = 34) and 2 disagree, of 360; development 72, 7 and 1, of 80. The sentence in section 5 that the development cases reach the targets is therefore not true
   for all of them: 7 numbers, all at x = 34, do not.
5. **Added after all evolutions**: the checks `love`, `distant`, `scattering` and `rigid`, the module `encounter/sphere.py` with `sphere.py`, and an upper limit for the number of integration panels on orbits with eccentricity above 8, which only
   saves time; no withheld or development case has such an orbit. The tables of RESULTS.md, section 3, were never predictions.

## 7. A second set of predictions: the equivalent sphere

Written after everything above, and before the wave of any object listed here was computed. While the results were written up it turned out that the amplitude of R at the frequencies of an encounter is not described by the low-frequency form, but
that objects with the same static response give nearly the same R. The law below was found with the cases stored in `results/sphere_scan.json`. `results/sphere_predictions.json` holds the predictions for other cases; `sphere.py withheld` refuses to
run unless that file is committed and unchanged. The predictions are made without evaluating the wave of the objects.

**Law.** An object without absorption has the static field Y = U + B D outside. r_B is the radius where Y = 0 (B < 0) or dY/dx = 0 (B > 0). The object changes the wave of an encounter like a wall at r_B with Psi = 0 or Psi_x = 0. In the energy norm
and relative to R the two differ by about

    |delta| Omega_2 ,   delta = (N - I)/((2l+1) B) ,   Omega_2^2 = int w^6 |R_wall|^2 dw / int w^2 |R_wall|^2 dw ,

N being the norm of the static field inside the object, with the inertia of a shell, and I = int Y^2 dx from r_B to the edge. Nothing is fitted: B, N and I are static quantities, R_wall belongs to the wall.

**Claims**, for objects without a growing mode, r_B >= 2.05M and |delta| Omega_2 <= 0.05:

- periastron below 10M: the difference is at most 2 |delta| Omega_2;
- periastron from 10M on: it lies between 0.75 and 1.25 times |delta| Omega_2.

The limits come from the scan, where the ratio is 0.62 to 1.88 in 53 close cases of this kind and 0.85 to 1.03 in 38 distant ones. Outside of these conditions no claim is made. There the scan has differences up to 30 times the estimate: either a
vibration of the object lies in the band, or waves are trapped between a wall near the horizon and the barrier.

**Cases.** l = 2, orbits (periastron, velocity) (4.5, 0), (5, 0.5), (6.5, 0.15), (10, 0.1), (20, 0), (30, 0), each used if the body stays outside the object. Polar waves, gravastars (compactness, v^2): (0.25, 0.5), (0.25, 1.3), (0.35, 0.7),
(0.35, 1.2), (0.35, 3), (0.38, 2.5), (0.43, 4), (0.45, 6). Axial waves: gravastars 0.25, 0.35, 0.44 and uniform stars 0.25, 0.35. l = 3, orbits (4.5, 0), (10, 0.1): polar gravastar (0.35, 3), axial gravastar 0.35 and star 0.25. Of some of these
objects B, r_B and delta were known before, which is input. No wave of any of them was looked at, and no wave of the law for l = 3.

**Verdicts**: "within" or "outside" the stated interval; "no prediction" where the conditions are not met. All cases are reported, and none is dropped or moved between the groups afterwards. The law would be refuted, in the range stated, by cases
outside that remain when the panels are refined.

**Outcome** (added after the computation; the text above is as committed). 84 cases: 67 with a claim, of which 65 are within and 2 outside; 17 without a claim.

- Close orbits: 26 of 28 within. Distant orbits: 39 of 39, difference over estimate 0.76 to 1.05.
- **Outside**: the polar gravastar (0.45, 6) and the axial gravastar 0.44, both on the orbit (5, 0.5). Difference 0.0299 and 0.0368, allowed 0.0227 and 0.0342. They stay when other panels are used. By the criterion above the claim for close orbits is therefore refuted as it was stated: twice the estimate is not a safe limit for fast orbits when the sphere lies near the horizon. The sphere itself still describes R
  within 3.7 per cent there. The scan contained parabolic orbits only; on the orbit (5, 0.5) 60 and 40 per cent of the energy of R lie above M omega = 0.4, and the spheres of these two objects lie at 2.08M and 2.11M.
- **Cause.** delta contains the low-frequency form of the wave between sphere and edge. With the exact wave there, the difference in first order of (N - I) is 0.0204 and 0.0274: waves caught between a sphere near the horizon and the barrier are stronger
  than their low-frequency form. The rest is of higher order in the frequency. This column ("difference in first order") was added afterwards, for all cases; the recomputed differences agree with the first run to 3e-14.
- Where the difference in first order is at most 0.02, the true one is 1.0 to 1.7 times as large, in all 148 cases of scan and test, without any condition on r_B, on the sign of B or on the orbit. As a rule for new cases this has not been tested.
- **Both failures were also seen in evolutions in time** (`sphere.py evolved`, added afterwards): object and sphere differ at null infinity by the same amounts as in the frequency domain.
- **Added afterwards**: the column "difference with two numbers", in which the sphere also has the norm N of the object (DERIVATION.md, equation (20)). It is not part of any prediction. The two cases outside fall from 0.0299 and 0.0368 to
  0.0019 and 0.0016.
