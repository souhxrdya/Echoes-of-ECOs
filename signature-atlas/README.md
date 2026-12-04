# Signature atlas (stage 4): late-time responses of four ECO families, experiment E0

**Question.** If the Schwarzschild black hole (BH) is replaced by an exotic compact object (ECO), which features of
the late-time gravitational-wave response differ, what produces them, and which are shared by several ECO families
and which belong to one? This stage answers that for one controlled numerical experiment on four families: thin-shell
gravastars (GS), thin-shell Schwarzschild wormholes (WH), mini boson stars (BS), and Schwarzschild with the
Oshita–Wang–Afshordi near-horizon reflectivity (QH, a reflection prescription, not a spacetime).

**Experiment E0.** Linear axial (odd-parity) l = 2 perturbations of nonrotating objects, G = c = M = 1: a unit
left-going Gaussian pulse (σ = 4 M) starting at tortoise radius r* = 55 M, observed at r* = 95 M for 520 M. Each of the
14 accepted entries of the version-1 response library (stage 2: four GS, four WH, three BS and three QH points; two
further entries are display-only) is compared with the BH response computed the same way. Amplitudes are over
A_ref = 0.6220, the BH prompt peak. There is no detector noise.

**Scope.** A sampled, nonrotating, axial l = 2 study of noise-free responses at three or four parameter points per
family (nothing is claimed between them), for one source and one observer plus three targeted controls. It does not
address detector observability or parameter estimation, and it does not show that a family can be identified uniquely
from a signal.

## Reading order

1. This README: question, findings, open questions, figures, scope and reproduction. The optional
   [walkthrough.ipynb](walkthrough.ipynb) tours the committed results without running simulations or writing files.
2. [NARRATIVE.md](NARRATIVE.md): the mechanisms family by family, with the numbers and the comparison with the
   literature.
3. [CLAIMS.md](CLAIMS.md): the 17 claims (status, evidence basis, the clause that did not pass) and their caveats.
   The full evidence of each claim (inputs with SHA-256, calculation, every clause and number) is in
   [atlas.json](atlas.json).
4. The figures (captions below). Each figure's audit notes (for example the full packet table of fig9 and the
   per-row notes of fig8) are recorded in `figures/figures_status.json`.
5. [HANDOFF.md](HANDOFF.md): §0 the latest correction pass, §3 how the conclusions changed in review, §6 what blocks
   each undetermined claim and what was tried, §7 reproduction.

## What was computed

* The residual r = ECO − BH at the observer, with a pointwise numerical *floor*: refinement over three resolution
  levels (no ECO/BH error cancellation credited), the library's 26 systematic control runs re-run and applied as
  waveforms, and interpolation.
* Late ringing after 190 M: stable damped components (matrix pencil over start, end, decimation and rank variants, on
  every level), matched one to one to the library's verified complex-frequency poles. For a component that is not
  found, the injection threshold A_thr above which the method would have recovered it.
* Cavity tests of the GS and WH poles with the library's reflection functions: the first-order damping and resonance
  phase of the loop L = R_b R_i, and the exact loop condition L(ω) = 1 by analytic continuation.
* Packet searches against the floor, the QH hierarchy delay, and the QH loop's forward prediction of a later packet
  from the earlier record alone.
* A class for each late response from evidence tables, and 17 claims decided clause by clause, each clause with its
  evidence basis (COMPLETE, REFINEMENT_ONLY or UNQUANTIFIED).
* Targeted additions, not version 1 (recomputed with the library's production code and kept apart from it):
  source-width (σ = 3, 5 M) and observer (r* = 120 M) controls at four points (CTL-1); root checks of six unlisted late
  components (UNL-1); QH E_Pl M = 10^8 recorded to 1000 M (QH-3).

Three kinds of number are kept apart throughout. *Assessed uncertainties* are estimates from refinement, systematic
controls, interpolation and, for fitted quantities, method variants; they are Richardson-type estimates, not rigorous
bounds. *Descriptive finite-resolution comparisons*: where a refinement ladder is NON_ASYMPTOTIC its level spread is
reported but never used as an uncertainty, and the quantity is decided on each refinement level. *Thresholds* are
fixed in `../signatures/eco_signatures/rules.py`; none was changed after seeing a result. No rigorous error bound is
claimed anywhere.

## Findings

Strongest first; the status of each claim is in the next table.

1. **Gravastar: one trapped cavity pole** (GS-1, GS-2, CAV-1). The late residual of every gravastar is carried by one
   cavity pole between the de Sitter centre and the photon-sphere barrier. It equals the library's verified pole within
   3σ, separately in Re and Im. Toward M/a = 1/2 it moves down in frequency (Mω = 0.450 → 0.337) and its decay time
   grows from 9.0 to 285 M (25 times the BH n = 0 decay time), each step resolved.
2. **Wormhole: long-lived even/odd throat-cavity doublets** (WH-1, WH-2, CAV-1). Several cavity poles lie between the
   two barriers. As r0 → 2M the slowest decay time grows from 170 M to 754, 7.2e3 and 1.5e5 M. The doublets beat, but
   under our criteria they form no clean separated echo train in the sampled E0 records (NEG-1).
3. **The cavity picture holds pole by pole for the damping** (CAV-1: 10 of 10 poles with Q ≥ 10 within 10% of
   ln|L|/τ_loop). It holds for the resonance phase with one exception (CAV-2: 9 of 10). WH r0/M = 2.0005 at
   Mω = 0.389 misses by 0.159 rad against 0.1 rad, where the first-order approximation's neglected terms are themselves
   0.14 rad. The exact loop condition holds at 19 of 20 poles (CAV-3; the twentieth is untested).
4. **The BH ringing enters the GS, WH and BS residuals as subtracted reference signal** (BHQ-1). At six entries the
   residual's n = 0 component equals minus the BH reference's ringing, as a complex amplitude, to 2.2e-6 or better. At
   the other five the comparison is uninformative. No stable n = 0 component of the total ECO signal is recovered above
   the injection threshold at any of them.
5. **Mini boson star: a stellar prompt response, then the removed BH ringdown** (BS-1). The response differs already in
   the prompt window (residual peak 0.38–0.47 A_ref). After 190 M the residual is minus the BH signal to 99.2% of its
   energy, plus a resolved remainder that no stable pole models.
6. **Quantum-horizon prescription: a delayed packet set by the reflectivity phase** (QH-1, QH-3). Within the
   implemented prescription (γ = 1) E_Pl M acts as a pure delay of 8 ln(E_Pl M/γ) M of an unchanged first packet; this
   is internal consistency of the prescription. Recorded to 1000 M at E_Pl M = 10^8, the record has five packets
   supported by the complete assessed uncertainty. The loop L = R_b R_QH predicts packets 3–5 from the earlier record
   alone.
7. **Negative finding** (NEG-1). No accepted E0 record shows a clean separated echo train under these criteria: at
   least three separated pulse-like packets, a count stable across levels, regular spacing consistent with the loop
   delay, and a first packet after the causal onset. In GS and WH the round trip is comparable with the packet
   duration; in QH at most two packets fit in 520 M.

## Literature: agreement and what this study adds

The following agree with published pictures. They are consistency checks, not independent derivations for these
models.

* Axial thin-shell gravastar modes become long-lived as the shell approaches the would-be horizon (Pani et al. 2009).
  The agreement is qualitative; no tabulated value was compared.
* The thin-shell wormhole poles are the library's, benchmarked in stage 2 against Yang, Xia and Miao (2025).
  Damour–Solodukhin wormholes (Damour and Solodukhin 2007; Qian et al. 2024) are a different geometry and are not used.
* Mark et al. (2017, arXiv:1706.06155) treat a reflecting boundary in a Schwarzschild exterior. There the early
  waveform is the BH waveform, ringing at the BH frequencies until the reflections return (their §III D), and the BH
  frequencies are not poles of the full Green's function (§IV A). The GS and WH residuals behave consistently with that
  picture. It concerns a test scalar field with a fixed reflection coefficient and is used here for interpretation only.
* The QH delay 8 ln(E_Pl M/γ) M is built into the Oshita–Wang–Afshordi prescription (arXiv:1905.00464). QH-1 confirms
  that the implementation and the analysis reproduce it; it is not a new physical result.

What this study adds:

* The four families are compared in one experiment, with assessed numerical uncertainties on every number and a
  clause-by-clause evidence basis for every claim.
* Late time-domain components are identified one to one with verified complex-plane poles, and six further stable
  components are shown to be poles missing from the library's non-exhaustive lists (UNL-1).
* The cavity (loop) picture is tested at each long-lived pole, to first order and exactly, including where the
  first-order approximation fails (CAV-2).
* Non-detections are calibrated by injection ("not recovered above A_thr"), never stated as "absent".
* For QH, a long record separates five packets and tests the loop's forward prediction. This needed a start-plane
  artefact of the construction to be identified first: the plane-wave start reflects weakly, and at the library's
  production x_R = 200 its copies dominate packets 4 and 5. It was moved beyond the record (x_R = 600).

## Open questions

These are the undetermined claims and what blocks each one; HANDOFF §6 gives the calculations attempted.

* **CAV-3 at GS M/a = 0.40** (Q = 2). One continuation variant of the loop function does not converge, so that pole's
  exact loop condition is untested.
* **BHQ-1 at GS 0.49 and the four WH points.** The residual's n = 0 amplitude is −1 times the BH's within 3.5e-5, but
  its method term (1.4–2.3e-3) exceeds the 1e-3 tolerance. These are the entries with long-lived cavity poles in the
  same window.
* **BS-1 and the BS class.** A resolved late remainder (0.13–0.24% rms) is not modelled by any stable pole. Whether it
  is tail, prompt leakage or stellar structure is not decided.
* **QH-2 and the QH classes.** Whether the QH loop has a long-lived pole on the packet band cannot be decided. The
  first-order Q there is 5.9–9.3, outside the expansion's domain, and this implementation has no validated
  complex-frequency continuation of its reflectivity (it is given on the real axis through |ω|).
* **QH-3.** Its one open criterion is packet 2's forward prediction. The mismatch is 0.0289, and with the
  comparison-window edge term 0.0228 the total exceeds the 0.05 tolerance; the cause is the first packet's tail inside
  the comparison window. The E0 waveform classes are not applied to this targeted record, and one record at one
  parameter point says nothing about other E_Pl M, γ or sources.
* **CTL-1.** The BS and QH class comparisons are INCONCLUSIVE against INCONCLUSIVE. A new WH component at σ = 3 has an
  excitation ratio that no measurement brackets.
* **UNT-2.** Modal shifts relative to BH overtones are undefined (no branch proof), not zero.

## Status of the claims

| Status | Claims |
|---|---|
| established (accepted entries, complete numerical evidence) | GS-2, WH-2 |
| internal consistency (two computations of the same frozen equations or prescription agree) | GS-1, WH-1, CAV-1, QH-1; targeted addition UNL-1 (the six unlisted GS/WH components are roots of the library's pole conditions) |
| not established (a clause fails on a complete basis) | CAV-2 (resonance phase: 9 of 10 poles with Q ≥ 10 pass; WH 2.0005 at Mω = 0.389 has −0.159 rad) |
| undetermined (a required clause could not be decided) | CAV-3, BHQ-1, BS-1, QH-2; targeted additions CTL-1, QH-3 (five long-record packets supported by the complete assessed uncertainty; packet 2's forward prediction not decided) |
| negative | NEG-1 (no clean separated echo train in the sampled E0 records) |
| untested | UNT-2 (modal shifts vs BH overtones: undefined, not zero) |
| limitation | LIM-1 (inconclusive library entries, display only) |

## Model by model

| Family (accepted points) | Computed class of the late response | What carries the late residual | Feature that differs from the BH |
|---|---|---|---|
| GS, M/a = 0.40, 0.44, 0.47, 0.49 | TRAPPED_RESONANCE | one dominant gravastar cavity pole, Mω = 0.450−0.111i → 0.337−0.0035i | late ringing at the gravastar pole, not at the BH mode; frequency falls and decay time grows (9.0 → 285 M) toward M/a = 1/2 |
| WH, r0/M = 2.0005, 2.005, 2.02, 2.05 | TRAPPED_RESONANCE | several long-lived even/odd throat-cavity poles (beating) | slowest decay times 1.5e5, 7.2e3, 754, 170 M: lines narrower than a 520 M record resolves |
| BS, σ_c = 0.18, 0.22, 0.25 | INCONCLUSIVE (STELLAR_RESPONSE undetermined: an unmodelled resolved late remainder) | prompt distortion (0.38–0.47 A_ref); afterwards the residual is the removed BH ringdown (f_0 = 0.992) | no damped component recovered above A_thr ≤ 3.2e-8 A_ref at three test poles (not "absent") |
| QH, E_Pl M = 10^8, 10^10, 10^12 | INCONCLUSIVE (loop Q < 10 on the packet band: the trapped-resonance test cannot be evaluated) | one delayed packet of 1.1e-3 A_ref (two at 10^8); recorded to 1000 M (10^8, targeted) five supported packets; the loop predicts packets 3–5 from the earlier record (packet 2's prediction not decided) | delay 8 ln(E_Pl M/γ) M (γ = 1 fixed) after the BH signal; shape and amplitude independent of E_Pl M within the prescription |

Inconclusive library entries (BS σ_c = 0.270963, QH E_Pl M = 10^6) are drawn for display only and support no claim
(LIM-1).

## Figures

Each caption says whether a figure shows the total signal, the residual (ECO − BH) or modal content (complex
frequencies).

* `figures/fig1_residuals.png`: the residual of all 16 entries at the observer (fine level), with the refinement
  indicator |r_m − r_f| (not an uncertainty) and each entry's causal onset.
* `figures/fig2_modes_complex_plane.png`: modal content of the GS, WH and BS late residuals after 190 M. The library's
  verified poles are drawn as rings and the stable time-domain components as markers by kind; the star is the
  Schwarzschild l = 2, n = 0 mode. There is no QH panel because no mode spectrum is computed for QH.
* `figures/fig3_cavity.png`: modal content and the loop L = R_b R_i of GS and WH. It shows |L| on the exported grid and
  at each verified pole, the first-order damping ratio and resonance phase at each pole, and the exact loop condition
  L(ω) = 1 by analytic continuation.
* `figures/fig4_late_spectra.png`: spectra of the late residual window with the verified pole positions.
* `figures/fig5_qh.png`: QH residual (the stored correction, QH total − BH waveform): the packets, the hierarchy shift,
  and the loop recurrence in E0 with the forward prediction of the second packet.
* `figures/fig6_bs.png`: BS residual. It shows the late residual against the removed BH ringdown (BH_DEFICIT), the
  prompt modification (peak of the prompt residual), and the injection calibration at three test poles and in the BS
  total signal.
* `figures/fig7_trends.png`: trends over the sampled points: the decay time of the slowest cavity pole (GS, WH) and
  the first QH packet's peak time against log10 E_Pl M.
* `figures/fig8_controls.png` (targeted): each late-residual component under the σ = 3, 5 M and observer r* = 120 M
  controls against E0, as z = difference / 3σ by category (object poles, the subtracted Schwarzschild mode, tail
  approximants, other components), and the ratio of late residual amplitudes.
* `figures/fig9_qh_long.png` (targeted): QH residual (the stored correction) at E_Pl M = 10^8 recorded to 1000 M. It
  shows the five packets with their total uncertainties and forward-prediction verdicts, the packet search interval
  198–985 M, the record's 15 M edge zone, and a compact packet table.
* `figures/figures_status.json`: each figure's outcome (drawn, drawn from stale input, or replaced by the reasons it
  is not drawn), the SHA-256 of its inputs and its audit notes.

## Files

| File | Content |
|---|---|
| `atlas.json` | per-entry summary, claims with inputs (file + SHA-256), calculation, numbers, clauses with evidence basis, scope, staleness report |
| `atlas_entries.csv` | the per-entry summary as a table |
| `CLAIMS.md` | the claim table and caveats (generated from atlas.json) |
| `figures/` | the nine figures and `figures_status.json` |
| [NARRATIVE.md](NARRATIVE.md) | mechanisms, undetermined and negative findings, literature |
| [HANDOFF.md](HANDOFF.md) | the review passes: corrections, what survived, blockers, reproduction, files to review |

Per-entry measurements with every level value and uncertainty term are in `../signatures/results/signatures.json`.
The targeted additions are in `../signatures/results/controls.json`, `unlisted_poles.json` and
`qh_long_packets.json`. Every output records its inputs: data files by the SHA-256 of their raw bytes, source code by
the SHA-256 of its LF-normalized text (so a CRLF checkout has the same identity).

## Reproduction

**What this checkout contains.** It has the analysis code (`../signatures/eco_signatures`) with its tests, the
derived results (`../signatures/results`), and this atlas with its figures. It also has the frozen baseline
(`../baseline`) and the version-1 response library with its exported results (`../response-library`).

**What it does not contain.** The raw targeted runs in `../signatures/runs` (about 370 MB) are untracked: the re-run
E0 systematic-control blocks, the three control experiments, and the long-QH records with their construction and
artefact controls. They are needed to regenerate or verify the results. The commands that produce them, with their
run times, are in [`../signatures/README.md`](../signatures/README.md) ("Run").

**Quick inspection from a fresh clone.** The README, walkthrough, committed tables, figures and claim records can
be read immediately. `python -m eco_library audit` checks the frozen response-library inputs without the targeted
raw runs. Tests that require those runs skip when they are absent; a passing reduced suite is not the full release
verification. Keep the local `signatures/runs/` directory if you need to recheck exact provenance or regenerate
the published atlas.

**Requirements.** Python 3.10 or 3.11 with the pinned packages of `../signatures/requirements.txt` (NumPy 1.26.4,
SciPy 1.15.3, h5py 3.13.0, Matplotlib 3.10.3, pytest).

```
cd response-library
python -m eco_library audit                     # the frozen library and its results are unchanged (seconds)
cd ../signatures
python -m pytest tests -q -p no:cacheprovider   # synthetic tests and checks of the stored results
python -m eco_signatures verify --workers 8     # needs signatures/runs: regenerates every output, figures
                                                # included, into a temporary folder and compares (about 17 min)
```

Without `signatures/runs` the tests that read raw records are skipped and everything else runs. In that case
`python -m eco_signatures atlas` refuses to build (`StaleInputError`, because the recorded raw inputs are missing)
rather than computing from stale data.
