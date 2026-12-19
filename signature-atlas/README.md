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

*(Correction, 2026-12-18.)* The library's thin-shell wormhole now uses the throat junction of its perfect-fluid shell,
Λ = −2(r0 − 2M)/r0², in place of the coefficient printed by Yang, Xia and Miao
([`../response-library/docs/JUNCTION.md`](../response-library/docs/JUNCTION.md)). Every WH result here was recomputed
from raw runs made with the corrected library; [NARRATIVE.md](NARRATIVE.md) §3 describes the corrected wormhole. In
the same pass the convergence test of the exact loop condition (CAV-3) was amended, without changing its criterion,
after it had accepted one continuation on a single step that roundoff put below the criterion
([VALIDATION.md](VALIDATION.md) §5). The earlier atlas is kept at the tag `wh-junction-yxm-historical`.

## Reading order

1. This README: question, findings, status of the claims, limitations and open questions, figures. The optional
   [walkthrough.ipynb](walkthrough.ipynb) tours the committed results without running simulations or writing files.
2. [NARRATIVE.md](NARRATIVE.md): the mechanisms family by family, with the numbers and the comparison with the
   literature.
3. [CLAIMS.md](CLAIMS.md): the 17 claims (status, evidence basis, the clause that did not pass) and their caveats.
   The full evidence of each claim (inputs with SHA-256, calculation, every clause and number) is in
   [atlas.json](atlas.json).
4. The figures (captions below). Each figure's audit notes (for example the full packet table of fig9 and the
   per-row notes of fig8) are recorded in `figures/figures_status.json`.
5. How each number is measured, with its uncertainty terms: [`../signatures/README.md`](../signatures/README.md)
   (stage 3).
6. [VALIDATION.md](VALIDATION.md): how the outputs were produced and checked, what a fresh clone can check and what
   needs the raw runs, and what blocks each undetermined claim and what was tried.

## How the numbers were obtained

The atlas measures nothing itself. Every number is read from the stage-3 measurements in
[`../signatures/results`](../signatures/results) (methods in [`../signatures/README.md`](../signatures/README.md)), and
each of the 17 claims is a list of clauses evaluated on those numbers as PASS, FAIL or UNTESTED, each with the evidence
basis of its own inputs (COMPLETE, REFINEMENT_ONLY or UNQUANTIFIED). Assessed uncertainties (refinement, systematic
controls, interpolation, method variants) are Richardson-type estimates, not rigorous bounds; where a refinement ladder
is NON_ASYMPTOTIC its level spread is reported as descriptive and the quantity is decided on each refinement level.
Thresholds are fixed in `../signatures/eco_signatures/rules.py`; no threshold value was changed after seeing a result,
and the one convergence test amended after a run is declared there (VALIDATION.md §5). No rigorous error bound is
claimed anywhere.

## Findings

Strongest first; the status of each claim is in the next table.

1. **Gravastar: one trapped cavity pole** (GS-1, GS-2, CAV-1). The late residual of every gravastar is carried by one
   cavity pole between the de Sitter centre and the photon-sphere barrier. It equals the library's verified pole within
   3σ, separately in Re and Im. Toward M/a = 1/2 it moves down in frequency (Mω = 0.450 → 0.337) and its decay time
   grows from 9.0 to 285 M (25 times the BH n = 0 decay time), each step resolved.
2. **Wormhole: one cavity across a nearly transparent throat** (CAV-1, CAV-2; WH-1 and WH-2 undetermined). With the
   corrected throat junction the throat reflects little, and the late residual rings at cavity poles trapped between
   the barriers on its two sides, alternating in parity. The 13 pole–component matches that decide agree within 3σ;
   the two matches of the lowest even pole at r0/M = 2.0005 (a pole the library could not quantify) and 2.02 (a match
   that changes with resolution) decide nothing, so WH-1 and the slowest-pole trend WH-2 are undetermined. In the
   library that pole's decay time grows from 1242 M (2.05) to 8866 M, 1.33e5 M and 4.1e6 M (the last unquantified) as
   r0 → 2M. Under our criteria the poles form no clean separated echo train in the sampled E0 records (NEG-1).
3. **The cavity picture holds pole by pole** for the damping and the resonance phase (CAV-1, CAV-2: each of the 10
   poles with Q ≥ 10 within 10% of ln|L|/τ_loop and within 0.1 rad of a multiple of 2π). The exact loop condition
   L(ω_n) = 1 holds at 13 of 19 verified poles. At the other six, all with Q ≤ 7 (GS M/a = 0.40 and 0.44, WH
   r0/M = 2.005 at Mω = 0.474, WH 2.05 at 0.411, 0.482 and 0.561), one continuation of the loop function reaches only
   a noise level near the convergence criterion, so their exact condition is untested (CAV-3 undetermined).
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

## Status of the claims

| Status | Claims |
|---|---|
| established (accepted entries, complete numerical evidence) | GS-2 |
| internal consistency (two computations of the same frozen equations or prescription agree) | GS-1, CAV-1, CAV-2, QH-1; targeted addition UNL-1 (the six unlisted GS/WH components are roots of the library's pole conditions) |
| not established (a clause fails on a complete basis) | none |
| undetermined (a required clause could not be decided) | WH-1, WH-2, CAV-3, BHQ-1, BS-1, QH-2; targeted additions CTL-1, QH-3 (five long-record packets supported by the complete assessed uncertainty; packet 2's forward prediction not decided) |
| negative | NEG-1 (no clean separated echo train in the sampled E0 records) |
| untested | UNT-2 (modal shifts vs BH overtones: undefined, not zero) |
| limitation | LIM-1 (inconclusive library entries, display only) |

## Model by model

| Family (accepted points) | Computed class of the late response | What carries the late residual | Feature that differs from the BH |
|---|---|---|---|
| GS, M/a = 0.40, 0.44, 0.47, 0.49 | TRAPPED_RESONANCE | one dominant gravastar cavity pole, Mω = 0.450−0.111i → 0.337−0.0035i | late ringing at the gravastar pole, not at the BH mode; frequency falls and decay time grows (9.0 → 285 M) toward M/a = 1/2 |
| WH, r0/M = 2.0005, 2.005, 2.02, 2.05 | TRAPPED_RESONANCE | several long-lived cavity poles of alternating parity, trapped between the barriers on the two sides of a nearly transparent throat (beating at 2.0005) | slowest measured decay times 1.33e5 M (2.005) and 1242 M (2.05), undetermined at 2.0005 and 2.02: lines narrower than a 520 M record resolves |
| BS, σ_c = 0.18, 0.22, 0.25 | INCONCLUSIVE (STELLAR_RESPONSE undetermined: an unmodelled resolved late remainder) | prompt distortion (0.38–0.47 A_ref); afterwards the residual is the removed BH ringdown (f_0 = 0.992) | no damped component recovered above A_thr ≤ 3.2e-8 A_ref at three test poles (not "absent") |
| QH, E_Pl M = 10^8, 10^10, 10^12 | INCONCLUSIVE (loop Q < 10 on the packet band: the trapped-resonance test cannot be evaluated) | one delayed packet of 1.1e-3 A_ref (two at 10^8); recorded to 1000 M (10^8, targeted) five supported packets; the loop predicts packets 3–5 from the earlier record (packet 2's prediction not decided) | delay 8 ln(E_Pl M/γ) M (γ = 1 fixed) after the BH signal; shape and amplitude independent of E_Pl M within the prescription |

Inconclusive library entries (BS σ_c = 0.270963; QH E_Pl M = 10^6, whose original independent-PDE test compared unlike
kernels and failed by design, a failed test and not a failed model, and which lies outside the validated prescription
domain) are drawn for display only and support no claim (LIM-1).

## Limitations and open questions

These are the undetermined claims and what blocks each one; [VALIDATION.md](VALIDATION.md) §5 gives the calculations
attempted.

* **CAV-3 at six low-Q poles** (GS M/a = 0.40 and 0.44; WH r0/M = 2.005 at Mω = 0.474; WH 2.05 at 0.411, 0.482 and
  0.561; Q = 1.2–7.0). The continuation of the loop function that starts 1.5 times further out reaches only a noise
  level near the 1e-8 convergence criterion (the largest of its last six Newton steps is 1.2e-8 to 4.0e-8), so these
  poles' exact loop condition is untested. The test was amended after the first run with the corrected library
  (signature-rules/6): the earlier one accepted a single step below the criterion, which GS 0.40's continuation passed
  in one run and failed in another, by roundoff.
* **WH-1 and WH-2.** At r0/M = 2.0005 the lowest even pole (Q = 2.5e5) is UNQUANTIFIED in the library: its variants
  agree with it to roundoff, so its numerical spread is unknown, and its match (3.7e-9 away) decides nothing. At 2.02
  the match of the lowest even pole changes with resolution. The slowest cavity pole is therefore undetermined at
  those two points, and WH-2's trend cannot be tested.
* **BHQ-1 at GS 0.49 and the four WH points.** The residual's n = 0 amplitude is −1 times the BH's within 3.1e-5, but
  its uncertainty (mostly the method term, 3.7e-4 to 2.9e-3 of |a_BH|) is too large: three times it exceeds the 1e-3
  tolerance. These are the entries with long-lived cavity poles in the same window.
* **BS-1 and the BS class.** A resolved late remainder (0.13–0.24% rms) is not modelled by any stable pole. Whether it
  is tail, prompt leakage or stellar structure is not decided.
* **QH-2 and the QH classes.** Whether the QH loop has a long-lived pole on the packet band cannot be decided. The
  first-order Q there is 5.9–9.3, outside the expansion's domain, and this implementation has no validated
  complex-frequency continuation of its reflectivity (it is given on the real axis through |ω|).
* **QH-3.** Its one open criterion is packet 2's forward prediction. The mismatch is 0.0289, and with the
  comparison-window edge term 0.0228 the total exceeds the 0.05 tolerance; the cause is the first packet's tail inside
  the comparison window. The E0 waveform classes are not applied to this targeted record, and one record at one
  parameter point says nothing about other E_Pl M, γ or sources.
* **CTL-1.** The BS and QH class comparisons are INCONCLUSIVE against INCONCLUSIVE. The WH control at σ = 3 is itself
  INCONCLUSIVE: a maximum of its pulse search lies where its floor is unknown (the BH reference's refinement term is
  UNQUANTIFIED at 492–505 M). A new WH component at σ = 3 has an excitation ratio that no measurement brackets.
* **UNT-2.** Modal shifts relative to BH overtones are undefined (no branch proof), not zero.

## Literature: agreement and what this study adds

The following agree with published pictures. They are consistency checks, not independent derivations for these
models.

* Axial thin-shell gravastar modes become long-lived as the shell approaches the would-be horizon (Pani et al. 2009).
  The agreement is qualitative; no tabulated value was compared.
* The thin-shell wormhole poles are the library's, with the throat junction of a perfect-fluid shell
  ([`../response-library/docs/JUNCTION.md`](../response-library/docs/JUNCTION.md)). We found no published poles for
  that model (search of 2026-12-19, JUNCTION.md, "Relation to earlier work"; a search is not proof of absence): the
  library's comparison with Yang, Xia and Miao (2025) checks its exterior solver with their printed coefficient only.
  Damour–Solodukhin wormholes (Damour and Solodukhin 2007; Qian et al. 2024) are a different geometry and are not
  used.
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
* The cavity (loop) picture is tested at each long-lived pole, to first order with an estimate of the approximation's
  neglected terms, and exactly where the continuation converges (CAV-1 to CAV-3).
* Non-detections are calibrated by injection ("not recovered above A_thr"), never stated as "absent".
* For QH, a long record separates five packets and tests the loop's forward prediction. This needed a start-plane
  artefact of the construction to be identified first: the plane-wave start reflects weakly, and at the library's
  production x_R = 200 its copies dominate packets 4 and 5. It was moved beyond the record (x_R = 600).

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
| [walkthrough.ipynb](walkthrough.ipynb) | a read-only tour of the committed results |
| `eco_atlas/` | the stage-4 code: `atlas.py` (claims, clauses, staleness guard, tables), `figures.py`, `paths.py` (write guard), `audit.py` (read-only audit of the committed outputs), `__main__.py` (commands) |
| `tests/` | the stage-4 tests (synthetic claim and figure cases, the stored atlas against its own clauses, the command line, the audit and its tamper tests) |
| [VALIDATION.md](VALIDATION.md) | how the outputs were produced and checked, what each check needs, the calculations behind each undetermined claim |

Per-entry measurements with every level value and uncertainty term are in `../signatures/results/signatures.json`.
The targeted additions are in `../signatures/results/controls.json`, `unlisted_poles.json` and
`qh_long_packets.json`. Every output records its inputs: data files by the SHA-256 of their raw bytes, source code by
the SHA-256 of its LF-normalized text (so a CRLF checkout has the same identity); `atlas.json` and
`figures/figures_status.json` also record the source hashes of `eco_atlas/atlas.py` and `eco_atlas/figures.py`.

## Reproduction

This stage depends on stage 3: it reads the four stage-3 results and accepts them only when they come from the current
analysis code, rules and library and every raw input they record (library exports, the re-run control blocks, the
control experiments and the long-QH records in `../signatures/runs`) still exists and re-hashes to its recorded SHA-256.
Stage 3 in turn reads the frozen response library. Install the repository once from its root
(`python -m pip install -e ".[test]"`, see the [root README](../README.md)); then, from any folder:

```
python -m eco_atlas audit        # read-only check of the committed outputs; runs without the raw runs (under a minute)
python -m eco_atlas check        # is each stage-3 result consistent with the current code and its raw inputs?
python -m eco_atlas all          # atlas.json, atlas_entries.csv, CLAIMS.md and the figures (about 1 minute)
python -m eco_atlas verify       # rebuild everything into a temporary folder and compare with the stored files
python -m eco_atlas compare DIR  # build from DIR/results (eco_signatures all --output DIR) into DIR, compare
python -m pytest signature-atlas/tests     # the stage-4 tests (from the repository root)
```

The raw runs (`../signatures/runs`, about 370 MB) are not in the repository. Without them `audit` checks that the
committed stage-3 results, claims, tables and figures 1–8 are consistent with one another and with the current code.
Figure 9's presence, DRAWN state and input hashes are checked, but its image content and remaining status-entry
details are not verified without the long-QH records. The audit says `RAW_INPUTS_NOT_VERIFIED`
([VALIDATION.md](VALIDATION.md) §3: what it checks and what it cannot). `check` reports
the stored stage-3 results as unverifiable (their recorded raw inputs are missing), and `atlas`, `figures`, `all` and
`verify` refuse to rebuild (`StaleInputError`) rather than compute from unverified inputs; of the stage-4 tests only a
smoke test of fig9 on the long-QH production records skips. To regenerate everything from the raw inputs, follow the
full path of the [root README](../README.md): create the raw runs, then stage 3, then this stage.
