# Results

Linear axial quadrupole perturbations of nonrotating objects, G = c = M = 1, signals at finite radius. Proofs are in [THEORY.md](THEORY.md),
the rules fixed beforehand and every later change in [PROTOCOL.md](PROTOCOL.md). E0 is the library's Gaussian pulse (width 4 M). All
errors are squared-norm fractions unless stated otherwise. Bounds are rounded up, measured values to the nearest digit.

## Summary

| Question | Answer | Status |
|---|---|---|
| C. Does the time-integrated residual contain a zero-frequency property? | Yes, two. Its integral is the static response B of the object. Its first moment is the absorption the object lacks compared with the hole: 64/5 for every object that absorbs nothing. | proved under stated conditions; confirmed by evolution for 16 objects and 2 stars |
| A. Does a gravastar with the hole's ringdown frequency betray itself before the ringdown? | Only if the shape of the incident pulse is known. A hole hit by a longer and stronger pulse returns the gravastar's signal to 0.15 %. | conditional degeneracy; the freedom that causes it is the incident waveform |
| B. Can a source hide the wormhole's slow modes? | Yes, late in the signal, with timing tuned to a few parts in a thousand and a loss of about 90 % of the late signal. Over the whole record the wormhole then looks less like the gravastar, not more. | confirmed by direct evolution; not generic |

## C. The time-integrated residual

Object minus hole, integrated over all times, divided by a factor N that depends on the data and the observer only:

![Zeroth and first moment](figures/c_moments.png)

- **Integral = static response.** B ranges from 0.011 (absorbing wall) to -4651 (diffuse star). For 16 gravastars, wormholes and walls with two
  sets of initial data each, the largest difference is 7.2e-5 N. Both sides are computed independently: B from the static equation, the integral
  from the evolved residual.
- **First moment = missing absorption.** It is 12.8 N for gravastars, wormholes, a reflecting wall and stars alike. Partly absorbing walls give
  other values (8.203, -21.679, 6.261, -8.995), each within 0.01 N of its prediction. The largest difference is 0.02 N, for the reflecting wall.
- **Withheld test.** Predictions for five objects were committed (39f429f) before they were evolved, ten cases in all. By the rule written beforehand
  all ten first moments agree. Of the ten zeroth moments three agree, seven are undetermined and none fails (all 32 cases: 10, 22 and 0).
  "Undetermined" came from the uncertainty formula, which left out that the extrapolation amplifies rounding noise. With the corrected formula,
  introduced after the comparison, all 32 cases agree in both moments.
- **Diffuse stars** (boson-star interior joined to an exact Schwarzschild exterior). The zeroth moment agrees to 2 parts in 10^6.
  The first moment came out as 13.626 and 13.102 instead of 12.8. The truncated late-time tail, computed afterwards, predicts 13.621 and 13.101.

**The earlier failure at the wormhole r_0 = 2.0005 M is explained.** The exploratory integral gave -2.579 instead of B = -0.512. The mode calculation
predicts -2.579173, and the stored record gives -2.579144. The slowest mode was still ringing when the record was cut. Averaging over
two end points half a period apart gives -0.51175 from the same record, and a record of 1000 M gives B to 5e-5.

![Error against the end of the averaging window](figures/c_taper.png)

The plateau below 5e-5 is the error of the library solver at its finest step, 0.05 M. It does not depend on the end point, and at steps of 0.1 M and
0.2 M it is about 1e-3 and 1e-2. The dashed lines are a rule that uses only the frequency of the slowest mode.

**Is B a Love number?** B/12 is the axial quadrupole Love number of any object with a vacuum exterior (THEORY.md, section 1), provided that the interior is in
the state the time integral selects. For a shell this is the irrotational state of the fluid. For compact wormholes this gives a Love number
16/(5(25 + 12 ln xi)) with xi = r_0/2 - 1. The published formula has 31 instead of 25 (arXiv:1701.01116, Table I). Leaving out the shell's
contribution to the junction reproduces 31. The published mirror and gravastar formulas are reproduced as they stand.

**What it is not.** N falls as 1/r_o^2, so neither moment reaches a distant detector. They are a parameter-free check for simulations: a time-domain code
for an object without absorption must return B N and 12.8 N.

## A. One shared ringdown frequency

The gravastar with C = 0.403730967954 and mass 1.205185351224 has the hole's least-damped frequency to 6e-16. Nothing else matches: the second modes
differ by 28.6 %.

**Same pulse for both.** Gain and delay are fitted in the ringdown and then frozen:

| Signal | Fitted by | Pulse | Ringdown | Before | Largest control*, delay up to 5 M | Largest control*, delay up to 15 M |
|---|---|---|---|---|---|---|
| hole | gravastar | E0 | 0.087 % | 43.5 % | 24 % | 24 % |
| hole | gravastar | bump | 0.50 % | 42.2 % | 950 % | 950 % |
| gravastar | hole | E0 | 0.080 % | 336 % | 36 % | 36 % |
| gravastar | hole | bump | 0.45 % | 281 % | 893 % | 71 % |

\* Same object with a different pulse, if its ringdown error is no larger.

By the rule fixed beforehand the early error counts as a signature of the interior only if it exceeds every control. Of twelve comparisons three do, three do
not, and six have no control that fits the ringdown well enough. With delays up to 15 M, which also allow for a pulse that starts 10 M closer, the count
is six, three and three. The rule gives no uniform answer, and its answer depends on the allowed delay. Nothing below rests on it alone.

![Error of the fit and of the prediction](figures/a_controls.png)

Each point is one fit with delays up to 5 M: six pulses for each object. Further left is a better fit of the ringdown, further up a worse prediction of the signal before
it. In 43 of 60 fits a wrong pulse (orange) does at least as much damage as the wrong object with the right pulse (blue).

- *It is real.* The numerical null is below 3.2e-6. Two solvers, two coordinate conventions and three observer positions (75, 95, 140 M) give
  42-44 %. A free mass (up to 25 %) does not remove it, nor does a free constant phase.
- *Where it comes from.* The same pulse makes the gravastar ring 2.6 times louder than the hole. A gain that is right for the ringdown is therefore wrong
  before it. The mode amplitudes alone predict a gain of 0.365 for the hole, against 0.381 fitted.
- *A model with more modes loses it.* Three hole modes with free amplitudes describe the gravastar's signal from its peak on to 0.19 %, almost as well as
  the hole's own signal (0.16 %).

**Free pulse shape.** This removes the difference:

![Signals and residuals](figures/a_signals.png)

The right column is one direct evolution of a hole. The pulse is a sum of 25 delayed E0 pulses over 36 M with 1.8 times the energy. Over the whole
window the difference is 0.15 %. "Energy" means the time integral of the squared incident field at a fixed radius.

![Imitation error](figures/a_imitation.png)

| Largest duration, energy at most 2x | hole imitates gravastar | gravastar imitates hole | hole imitates itself |
|---|---|---|---|
| 16 M | 2.8 % | 10 % | 2e-7 |
| 24 M | 0.53 % | 3.8 % | 5e-12 |
| 48 M | 0.13 % | 0.31 % | < 1e-14 |

- **An exact formula exists**: S' = S T_1/T_2. The two directions cost different things. The gravastar needs *time*: 96 % of the energy, but a
  part that grows at the mode's rate 0.089/M before the main pulse. The hole needs *energy*: 49 times as much for a perfect copy, 99.9 % of it within 26 M.
- **The exact coincidence is not special.** For gravastars with C = 0.396, 0.404 (the pair), 0.412, 0.44, 0.47 and 0.49 the hole's best imitation within
  24 M leaves 0.39, 0.53, 1.1, 5.0, 8.7 and 3.0 %. The error changes smoothly through the matched case. A similar frequency helps, an equal one is not needed.
- **Shared frequencies are points, not a curve.** Two conditions (frequency, damping) fix the two free parameters (compactness, mass). For C between 0.372
  and 0.485 there are three such points: (0.40373, 1.2052), (0.41241, 1.5408) and (0.48450, 1.4124). Only the first joins the two least-damped modes.
  For the first point the match holds within 1 % for C = 0.3996-0.4078 and within 10 % for 0.372 (edge of the scan) to 0.443.

**What would separate the two:** an independent limit on the incident pulse, or one source that has to explain several multipoles at once. With 20 M and
twice the energy the imitation error is still 1.8 % for the hole and 4.6 % for the gravastar. The second idea was not tested.

## B. A source that hides slow modes

Wormhole r_0 = 2.005 M against the gravastar C = 0.47717. Three copies of the pulse, 25.8 M in total, cancel the two slowest modes.

| Check | Result |
|---|---|
| Mode amplitudes, predicted from residues against direct evolution | agree to 0.5 % of the uncancelled amplitude or better |
| Late misfit between wormhole and gravastar | single 72 %, equal spacing 9.5 %, designed 0.010 % |
| Late signal power that is left | 11 % of a single pulse (equal spacing: 9.5 %) |
| Random errors in delays and weights | 0.1 %: misfit 0.013 %; 0.3 %: 0.04 %; 1 %: 0.29 % (median), 7 % (worst of 40) |
| Same source on a wormhole with r_0 = 2.006 M | 3.9 % of the late signal is not the wanted mode; redesigned: 0.002 % |
| The same with the compact pulse | 41 %; redesigned: below 0.0001 % |
| When the slow modes return for a 1 % timing error | 540 M instead of 293 M |
| Whole record, best gain and delay | misfit rises from 4.4 % to 12.5 % |

![Source histories](figures/b_histories.png)

- **Ordinary pulse shapes do not do it.** Gaussian or decaying envelopes weaken the faster mode first and leave the slow ones.
- **One simple history comes close.** A steady source that lasts one period of the second slow mode (20.35 M) leaves 0.72 %. The duration must be right to about
  2 % for an error below 5 %.
- **Relation to C.** The same weights applied to the end of the time integral instead of to the source repair the truncated integral. With a pulse
  made of two copies half a period apart, a single averaging window returns -0.51174 at r_0 = 2.0005 M (B = -0.51191).

No statement is made about a shortest possible source in general.

## Answers to the comments on report 2

| No. | Point | Answer |
|---|---|---|
| 1 | Map the locus (C, mass ratio) | isolated points; see A |
| 2 | Can overtones match too? | no; one complex frequency uses up both free parameters |
| 3 | Residues and transfer functions | predicted gain 0.365, delay -3.88 M; fitted 0.381, -3.99 M; fits in later windows scatter around the predicted gain by up to 5.3 %, and by 17 % in the last one |
| 4 | Fixed independent windows | done, frozen and refitted |
| 5 | Vary pulse and observer | six pulses, three observers |
| 6 | Evolve the composite source directly | done; agrees with the residues |
| 7 | Perturb delays and weights | see table in B |
| 8, 9 | Number of copies, duration, smooth and motivated histories | thirteen histories, two of them steady sources; designed smooth sources of 26-60 M also work |
| 10 | Late norm, relative error, noise-weighted difference | late norm 11 %, relative error 0.010 %, difference in white noise over the whole record 0.255 -> 0.150 M. Not weighted with a detector curve |
| 11 | Corrected wormhole junction | used throughout |
| 12-16 | Laplace solution, zero-frequency limit, basis, N, conditions | THEORY.md, sections 1-5 |
| 17 | Tractable examples | sphere in flat space, THEORY.md, section 9 |

## What each statement rests on

| Kind of evidence | Statements |
|---|---|
| Replay | The exploratory scripts reproduce their four output files byte for byte (SHA-256 eb0122a2, afce91e1, d4c44ab5, 5e375e5e). The exploratory tapers applied to the stored wormhole records. |
| Proof | Both moments; one function carries everything about the interior; error of a truncated integral; exact imitation formula; sphere in flat space (THEORY.md) |
| New calculation, checked with a second method | B (also from 40-digit integrals and from the small-frequency response), signals (time and frequency domain, 6e-9 to 8e-6), frequencies (contour count, library values), mode amplitudes of the composite source (residues and evolution), the hole with the composite pulse (evolved directly) |
| New calculation, one method | imitation errors for the other durations and compactnesses, timing errors, source histories, map of shared frequencies |
| Estimate, not tested | why the library's boson-star records miss the first moment |
| Conjecture | several multipoles with one common source break the degeneracy of A |

## Relation to published work

Checked on 2026-12-23. For the longer papers only parts were read in full, so "not found" is weaker than "not there".

- That the static response is the zero-frequency limit of the retarded Green function, and that the dissipation number of a Schwarzschild hole is 1/15,
  is known (arXiv:2407.07156, arXiv:2507.22994). For horizonless objects the zero-frequency limit can differ from the strictly static answer
  (arXiv:2310.06023). That the limit of the Regge-Wheeler equation forces an irrotational fluid is known for stars (arXiv:1810.01094).
- The echo signal as hole signal plus transfer function is known (arXiv:1706.06155). That the source contaminates ringdown models built on the hole's
  transmission is known (arXiv:2309.05725). Cancelling vibration with delayed impulses is standard in control engineering (input shaping).
- **Not found in the sources searched:** the two moments as statements about the time-domain residual; the universal first moment as a test for
  simulations; the measured price of the imitation in time and energy; the use of one factor for both hiding modes and repairing truncated integrals; the
  constant 25 for the wormhole with its shell.

These are candidates for new results. They need a full literature review before any claim of priority.

## Limits

- Linear, nonrotating, axial, l = 2. Polar perturbations, spin and other multipoles were not calculated.
- Master field at finite radius. No strain, no detector noise, no real event.
- The imitation assumes that the incident wave of this one multipole is free.
- The quantum-horizon model is not covered. Its reflection law is not a retarded boundary condition (`response-library/docs/METHOD.md`, section 7).
- For the library's own boson-star records only the exploratory zeroth moments exist. Their first moment did not come out near 12.8. The likely reason is that the
  integral of the hole signal alone is about 10^8 N, so that small errors of the background dominate. This is an estimate and was not tested.
  The star used here has an exact vacuum exterior instead.
- With a constant phase as extra freedom the late error is large (up to 1500 %), because the rotated template is not causal. These late errors
  are not used for any statement.

## What would change these conclusions

- C: an object without absorption and without growing or undamped modes whose first moment, corrected for modes and tail, is not 12.8 N.
- A: a physical limit on the incident pulse, shorter than about 20 M and with little extra energy. The degeneracy would then be broken at the percent level.
- B: a natural source mechanism that produces the required timing to a few parts in a thousand without tuning.

## Next step

Before any detector study, three things have to be specified: the map from the master field to strain, the source model that ties the multipoles together, and the prior on
the incident pulse. The most useful calculation is a test with several multipoles and one common source, because it attacks the only freedom that
makes A degenerate.
