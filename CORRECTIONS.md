# Corrections

This file is the record of what was wrong in the first published version of this repository, what replaced it, how the
results changed, and which rules or methods were changed after a result had been seen. The other pages describe the
current version only.

**The first version is kept, complete and unchanged**, on the branch `historical` and at the tag
`wh-junction-yxm-historical` (both commit 6bc7590):

```
git switch historical
```

"Earlier" and "historical" below mean that version, except where an earlier run of the current one is named.

## What was wrong

The thin-shell wormhole used the throat coefficient printed by Yang, Xia and Miao (Eur. Phys. J. C 85, 742, 2025),
Λ_old = +2(r0 − M)/r0², in the jump Ψ′(0+) − Ψ′(0−) = Λ Ψ(0). That is not the junction condition of the perfect-fluid
shell the model describes. The perturbed Israel conditions of that shell give

  **Λ = −2(r0 − 2M)/r0²**

([`response-library/docs/JUNCTION.md`](response-library/docs/JUNCTION.md): derivation, assumptions, regularised limit,
numerical checks, and the relation to earlier work). At the parameter points used here Λ_old is about +0.5/M: of the
opposite sign, and 21 to 2000 times larger in magnitude. The earlier wormhole therefore had a strongly reflecting
throat, with two half-cavities whose resonances came in even/odd pairs. The corrected throat is nearly transparent, and
the resonances are those of one cavity between the two potential barriers.

Every result that involves the wormhole was computed again: stages 2 to 5 on 2026-12-18, from new raw runs, and stage 1
on 2026-12-22, by running the corrected notebook. The black hole, gravastar, boson star and quantum horizon do not
involve the coefficient.

## What changed, stage by stage

### Stage 1

The notebook now uses Λ in `wormhole_grid`, `wh_pole_residual` and `wormhole_transfer_chain`. Its pole continuation
starts the even family from the two lowest even roots for Λ (the pole census of JUNCTION.md, section 5) instead of roots
for Λ_old, and `wh_seam_transfer` accepts Λ < 0 (the pole of the isolated-throat amplitudes at ω = i|Λ|/2 cancels in
every composed response). The check against published frequencies is still computed with the coefficient printed there,
so it gives the same numbers as before; it checks the exterior solver and the matching code. This correction changed no
criterion, threshold, grid, source or observer. One clause of the r0 scan's cavity criterion was dropped afterwards (last
section). The notebook's SHA-256 was `64e873da4b7afbb0f2abec91e4aa077a0493e998854582374af0a7a46c6513b9` before the
correction, `6e96a713a480f98cf34b40e4cac64d4a1d6a47fb83e7db37894098f732b5bbb9` between the two edits, and is
`527e95e8c35b2af3b07fde6668d8b4a9a400a3838e0d340d0d21148bae93a762` now.

Against the historical outputs:
* 59 files contain wormhole results and changed: every `wormhole_*` and `wh_*` file, the WH groups of the three
  `.h5` files, the WH rows and columns of the multi-model tables, `echo_time_uncertainty.csv` (the WH's echo-time
  budget) and the figures that show the WH;
* 6 files without wormhole content differ, because the historical outputs were made on another machine (a Linux
  one, by their line endings): four GS, QH and analytic-signal controls by at most 1.2e-15 relative, the size of
  rounding (`characteristic_controls.csv`, `gs_first_return_narrowband.csv`,
  `qh_fixed_physics_interface_invariance.csv`, `qh_independent_td_checks.csv`); and two fits by more, the gravastar
  TD/FD distance by 2.8e-10 relative (`gravastar_qnm_root_clusters.csv`) and the error of the BH free time-domain
  linear-prediction fit by 1.6e-5 relative (`schwarzschild_td_modes.csv`; 9.5753e-3 → 9.5754e-3, against a limit of
  8e-2). These two are computed in cells 11 and 13, which precede every edited cell and have the same code and
  bitwise the same input waveforms, so they are not effects of the correction;
* the other 38 files are byte for byte the historical ones. In the `.h5` files the BH, GS, BS and QH data are
  bitwise the historical ones; their metadata differ only in the recorded run time.

What changed for the WH (at r0/M = 2.0005 unless stated):
* the even poles, 0.186918 − 6.62e-6 i and 0.347123 − 3.25e-3 i, are now 0.121868 − 2.46e-7 i and
  0.316686 − 1.32e-3 i. The odd poles obey Ψ(0) = 0, which does not involve the coefficient, and are bitwise
  unchanged in every pole table;
* the transfer reconstruction error (raw late-window L2): 6.4e-7 → 3.7e-7; over both parities and observers:
  8.0e-7 → 4.1e-7;
* the approach to the BH waveform as the throat offset decreases (`finite_time_BH_approach*.csv`): early-window
  L2 1.6e-3, 2.9e-5 and 8.2e-8 at r0/M − 2 = 0.01, 0.001 and 0.0001 with grid step 0.2 M (historical 3.6e-2, 5.7e-3
  and 4.6e-4). At 0.0001 the 0.1 M grid gives 4.9e-8 and the waveform itself changes by 1.5e-6 between the two grids,
  so this last difference lies below the resolution and its size is not measured. All five checks pass, as before;
* the classification of the fiducial experiment (`standard_echo_validity_report.csv`, whose cavity criterion is
  that the barrier peak lies outside the throat) stays TRAPPED_RESONANCE. Its matched-packet recurrence time is
  46.1 M (historical 30.9 M), and the same five criteria fail as before: separated pulses, stable spacing,
  resolution, and agreement with the group delay and with the QNM spacing;
* the r0 scan (`waveform_parameter_map.csv`, r0/M = 2.0005, 2.005, 2.02, 2.1) classifies every radius
  TRAPPED_RESONANCE, as the historical one did. Its cavity criterion is now the fiducial one: r0 < 3M, with the barrier
  peak outside the throat. Until 2026-12-22 it also required a positive coefficient (`Lambda > 0`), which Λ is not for
  any r0 > 2M, so the first run of the corrected notebook gave INCONCLUSIVE at every radius whatever the response. The
  clause was dropped after this had been seen (listed [below](#rules-and-methods-changed-after-a-result-was-seen)); in the outputs only the scan's cavity flag, its label and its list of failed criteria changed. At
  r0/M = 2.0005 and 2.005 the scan now resolves a recurrence, 83.2 M and 66.9 M, against loop group delays of 83.03 M
  and 64.33 M (the historical scan resolved none at any radius); no radius passes as a clean echo. These tables agree
  with the scan made earlier with the historical notebook's code and Λ
  (`response-library/results/checks/wh-stage1-scan.json`) to 7.3e-14 relative in every number, and exactly in every
  label and flag of its classification with this cavity criterion; JUNCTION.md, section 5, "Stage 1's r0 scan",
  discusses them.


In [`baseline/VALIDATION.md`](baseline/VALIDATION.md) the wormhole row of the reconstruction table changed from
6.43457e-07 to 3.67531e-07 (over both parities and both observers 7.97e-07 to 4.13e-07; limit 1e-2). The earlier
version also came with an executed copy of the notebook and a separate replay script, `verify_freeze_release.py`.
Neither is part of this repository, and the script was not run on the corrected outputs. The executed copy in `baseline`
is of the corrected notebook.

### Stage 2

The four wormhole entries, their modes and reflection coefficients and every check that uses them were recomputed, and
the whole library was regenerated.

* **Poles.** The odd poles are unchanged: their condition, Ψ(0) = 0, does not contain the coefficient. Every even pole
  moved to a lower frequency and a slower decay. The lowest went from 0.186918, 0.250230, 0.306042 and 0.349460 to
  0.121868, 0.178070, 0.233264 and 0.279585 (r0/M = 2.0005, 2.005, 2.02 and 2.05), and the slowest decay time from
  1.5e5, 7.2e3, 754 and 170 M to 4.1e6, 1.3e5, 8.9e3 and 1.2e3 M, 7.3 to 27 times longer. The slowest 2.0005 pole is
  UNQUANTIFIED (RESULTS.md, section 2); the slowest verified one there is the odd 0.228126 − 4.76e-5 i (2.1e4 M), unchanged.
* **Throat and cavity.** The throat now reflects little (RESULTS.md, section 3): the smallest |R_interface| on the reflection grid
  fell from 0.13–0.16 to 6.5e-5–8.5e-3. The cavity runs between the two barriers, and its round trip from barrier peak
  to barrier peak is 31–68 M, twice the one-sided value used before (15–34 M;
  `response-library/results/checks/record-length-requirements.json`).
* **Signals.** Before 190 M the residual is 0.001 to 0.44 of its earlier size: the nearly transparent throat returns
  little of the incoming pulse early. The late residual (190–500 M) changed by 0.51 to 1.32 of its earlier norm, so it
  is a different signal, not a perturbed one. Between the arrival of the prompt signal and the end of the 520 M record
  the slowest verified pole decays by 0.003 to 0.30 e-folds (0.002 to 2.2 before).
* **States and checks.** All four entries remain ACCEPTED_V1 with no reason; the observed orders still confirm the
  declared one (late window 4.04–4.07); the transfer checks remain VALIDATED_AGAINST_TD, at 0.26–0.56 of the combined
  budget (0.40–0.69 before). The GS, BS and QH entries keep every state and reason ([VALIDATION.md](response-library/docs/VALIDATION.md),
  section 8, says what a regeneration on another computer changes).

| r0/M | even poles, earlier | even poles, now | odd poles (unchanged) | slowest decay time, earlier → now | late residual change | smallest \|R_interface\|, earlier → now | transfer check, earlier → now |
|---|---|---|---|---|---|---|---|
| 2.0005 | 0.186918 − 6.62e-6 i, 0.347123 − 3.25e-3 i | 0.121868 − 2.46e-7 i (UNQUANTIFIED), 0.316686 − 1.32e-3 i | 0.228126 − 4.76e-5 i, 0.388968 − 1.05e-2 i | 1.5e5 → 4.1e6 M (slowest verified 2.1e4 M) | 1.00 | 0.16 → 6.5e-5 | 0.40 → 0.33 |
| 2.005 | 0.250230 − 1.38e-4 i, 0.425369 − 2.69e-2 i | 0.178070 − 7.52e-6 i, 0.398902 − 1.67e-2 i | 0.309047 − 1.35e-3 i, 0.473652 − 6.04e-2 i | 7.2e3 → 1.3e5 M | 1.32 | 0.16 → 8.9e-4 | 0.56 → 0.30 |
| 2.02 | 0.306042 − 1.33e-3 i, 0.479064 − 7.60e-2 i | 0.233264 − 1.13e-4 i, 0.452244 − 5.61e-2 i | 0.370614 − 1.00e-2 i, 0.531922 − 1.41e-1 i | 754 → 8.9e3 M | 0.51 | 0.16 → 3.5e-3 | 0.54 → 0.26 |
| 2.05 | 0.349460 − 5.89e-3 i, 0.511723 − 1.37e-1 i | 0.279585 − 8.05e-4 i, 0.481549 − 1.10e-1 i | 0.411297 − 2.96e-2 i, 0.560957 − 2.30e-1 i | 170 → 1.2e3 M | 1.09 | 0.13 → 8.5e-3 | 0.69 → 0.56 |

The decay time is 1/|Im Mω| of the slowest pole listed. The late residual change is ‖r_now − r_earlier‖ / ‖r_earlier‖
for the fine-level residual r = WH − BH on 190–500 M: values near 1 mean a different signal, not a perturbed one. The
smallest |R_interface| is taken over the reflection grid (`response-library/docs/RESULTS.md`, section 3). The transfer check is the
larger of the late- and full-window disagreements between the frequency- and the time-domain constructions, as a share
of their combined numerical budget (`response-library/docs/VALIDATION.md`, section 3). The odd poles do not involve the coefficient
(JUNCTION.md, section 6) and agree to 4e-15 in absolute value; every even pole moved to a lower frequency and a slower decay. All
four entries remain ACCEPTED_V1 with no reason added, and each transfer check remains VALIDATED_AGAINST_TD. Nothing
that does not involve the throat changed beyond the floating-point floor: the barrier reflection R_barrier agrees with
the earlier one to 1.8e-14 and the BH reference records to 1.0e-14 (absolute differences), and the GS, BS and QH
entries keep every state and reason, their numbers differing only as a regeneration on another computer does
(`response-library/docs/VALIDATION.md`, section 8).

`response-library/results/checks/wh-junction-impact.json` holds this comparison entry by entry. It is made by
`response-library/scripts/studies/wh_junction_impact.py`, which reads the earlier files from Git.

The quantum-horizon entry at E_Pl M = 10^6 keeps its state; its failed independent test was explained and a
like-for-like test was added ([VALIDATION.md](response-library/docs/VALIDATION.md), section 6).

### Stages 3 and 4

The results were recomputed from raw runs made with the corrected library. No threshold was changed. The rules went from
`signature-rules/5` to `signature-rules/6` for the two changes listed in the last section.

* The slowest wormhole pole at r0/M = 2.0005 is now UNQUANTIFIED in the library, and the match of the slowest pole at
  2.02 changes with resolution, so the claims WH-1 and WH-2 are undetermined.
* CAV-2 was not established before, because of one pole: WH 2.0005, Mω = 0.389, Q = 18.5, with a phase residual of
  −0.159 rad against the 0.1 rad tolerance. That pole is odd and has not moved, but the loop function it is tested with
  has: the estimate of the neglected higher-order terms fell from 0.14 rad to 3.3e-5 rad, and the residual is now
  −0.0044 rad. CAV-2 passes.
* The first resolved wormhole residual (1e-3 A_ref) comes at 158–205 M (earlier 151–170 M).
* CAV-3 is undetermined under the amended convergence test (last section).

The record of the review passes of the first version is in the Git history:
`git show e45e290:signature-atlas/docs/HANDOFF.md`.

### Stage 5

The protocol was rerun as it stood; no rule, constant or threshold of it was changed.

* The wormhole entries now differ from the black hole mostly after 190 M (85–100 % of ‖T − B‖²_F lies in the late
  window), and the closest gravastar–wormhole pair is a different one: WH 2.05 has taken the place of WH 2.005.
* C* moved from 0.4694 (between GS 0.44 and GS 0.47) to 0.4772 (between GS 0.47 and GS 0.49), because the quality factor
  of WH 2.005's dominant late component is 11.963600 instead of 7.901809 (Mω = 0.3989017 − 0.0166715i instead of
  0.4253690 − 0.0269159i). At C* the alignment of the dominant frequencies lowers the late-window mismatch by 0.028 % and
  the mass fit by 1.3 % (earlier 15.5 % and 29.4 %).
* The 12 ECO–ECO mass fits are chosen at equal mass, so two of them are now of other pairs: GS 0.47–WH 2.05 and GS 0.49–QH 10^12 replace
  GS 0.47–QH 10^8 and GS 0.49–WH 2.05. The 17 fits without a wormhole entry that the earlier version also ran agree with
  it to 3×10^-10 of M_1, with no decision or state changed.
* WH 2.02 and QH 10^8 had packet spacings 1.3 M apart; the corrected WH 2.02 has no packet spacing.
* The follow-up's first target, WH 2.005, was chosen on the earlier records, where it was the wormhole member of the
  closest gravastar–wormhole pair and of the pair closest in quality factor. The target was kept.
* **Withdrawn values.** All values of the two versions of the unknown-mass fit that preceded the published one are
  withdrawn, among them GS 0.4–BH's 6.49×10^-3 at μ* = 0.8912, and the C* pair's 0.1228 at μ* = 1.0527 and 0.1298 at the
  pole-aligning ratio (all on the earlier wormhole records).
* Three unit tests that described the earlier matched point were adapted to the new one, and one that forbade any "105"
  in a paragraph on rankings now forbids only a wrong number of ranked pairs (`test_cstar.py`, `test_cstar_record.py`,
  `test_results.py`).
* Statements in [`distinguishability/METHOD.md`](distinguishability/METHOD.md) marked *(earlier WH records)* quote values
  seen on the earlier records, to say why a rule was adopted.

## The earlier files

These are the library files of the first version that contain wormhole numbers. They are in the folder
`response-library/results` of the branch `historical`. Some recorded results of the current version name them under
`results/historical/wh-yxm-printed/`, where a copy was kept until 2026-12-22.

| File | What it is | SHA-256 |
|---|---|---|
| `catalogue.json` | catalogue 1.1 before the correction (all entries; the WH entries use the earlier coefficient) | c62d01fd0b2cbadb68d443173ecf3e7b8eb640cb22794202538a71eaa92c3995 |
| `entries/wh-r0_over_M-2.0005-E0.h5` | entry file, r0/M = 2.0005 | be6aba83e0d36a5f8da4ca88d726aa9d3a229fee257e7ac6c9afdfec40ac8eb7 |
| `entries/wh-r0_over_M-2.005-E0.h5` | entry file, r0/M = 2.005 | a23f0dfb980030e75f4bd4154270be3d889af53b751ce0b65f065f3ebb5ecd30 |
| `entries/wh-r0_over_M-2.02-E0.h5` | entry file, r0/M = 2.02 | 1ccabb314dd189edca295d7f1ad9c2f218219701809c9754d8fb570ea51fe433 |
| `entries/wh-r0_over_M-2.05-E0.h5` | entry file, r0/M = 2.05 | c66fcaa73baaccb5b053f2ec552d8679dd7d97a37ac6a34dd8537271a8e8d857 |
| `checks/edge-robustness-o120.json` | observer-position check (includes WH 2.0005) | fdcd25ce4a825edc3ac519cb731e0dec72e044e4ebf9ac8fc1218dad4ba9d03f |
| `checks/long-record-check-wh.json` | 1000 M wormhole records | db661a6459ee8c8ea35d276b770c0bf00512848a84b7f70df3050ed893f85e92 |
| `checks/record-length-requirements.json` | record lengths implied by the slowest modes | 420b29ef218f99030d84b2fe76cd89994a45a31bc0b11b2f0f09f5ecfbc725a4 |
| `checks/robustness-report-summary.json` | source-width and observer controls of the B0 points | c3068934b649a21d52b476418a3a6f6a86fb80c5820028c40170a042a54cbc93 |
| `checks/transfer-gate-review.json` | frequency-domain transfer check (GS and WH) | bb862048b39fd564b4b9bcd1de43e7f526767d1c28c3917e53287b2aa2242045 |
| `checks/waveform-audit.json` | waveform audit | 4cf76698c57e23e8155097a60def2f33499b0b39637935f51e7c7d363d41bd7b |

The earlier coefficient can be recomputed with the current code: `throat_prescription="yxm-printed"` in
`eco_library.solvers.run_td` and `eco_library.transfer.chain`, or `prescription="yxm-printed"` in
`eco_library.modes.wh_modes` and `eco_library.reflection.interface`. `response-library/tests/test_throat.py` checks that
it reproduces the earlier notebook's coefficient and mode condition bit for bit, and its seam transfer to rounding.

Three records of the current version name an earlier hash of a file they were made with. Stage 5's validation of its
record driver on GS 0.47 (`distinguishability/results/cstar-record/rebuild-gs-0.47.json`) names the `cstar.json` it was
made with, whose numbers are those of the current file. Stage 2's pole census and smooth-throat study
(`wh-pole-census.json` and `wh-smooth-throat-limit.json` in `response-library/results/checks/`) name the `throat.py` they
were made with, which differs from the current one in a comment and a docstring only.

## Rules and methods changed after a result was seen

This list covers the changes of 2026-12-18, 19 and 22. No existing threshold value was changed. One condition was
dropped (`Lambda > 0`, in stage 1's r0 scan). Two values are new and were chosen after a result was seen, the parity
test's τ = 0.5 % and the bound |Mω| ≤ 10. The list is meant to be complete for these changes, and anything missing from
it is an omission to report. The amendments of stage 5's unknown-mass fit are declared in
[`distinguishability/METHOD.md`](distinguishability/METHOD.md), section 5.

* **CAV-3's convergence test** (stage 3, `signature-rules/6`, 2026-12-18). *Seen:* the first stage-3 run with the
  corrected library accepted GS M/a = 0.40's start-radius ×1.5 continuation on one Newton step that fell below the
  1e-8 criterion (9.8e-9, after 4.3e-9), which made CAV-3 INTERNAL_CONSISTENCY; the earlier run had found that
  continuation NOT_CONVERGED. *Change:* a continuation now converges only when each of its last six steps is below
  1e-8; the criterion is unchanged. *Effect:* six low-Q continuations do not converge and CAV-3 is undetermined; under
  the earlier test the five others had been accepted
  ([`signature-atlas/VALIDATION.md`](signature-atlas/VALIDATION.md), section 5;
  [`signatures/README.md`](signatures/README.md)).
* **The dominant and slowest cavity pole, `classify._trapping`, and UNQUANTIFIED poles** (stage 3,
  `signature-rules/6`, 2026-12-18). *Seen:* the corrected library lists WH 2.0005's slowest pole as UNQUANTIFIED, and
  some components of unknown cavity status are larger or slower than every confirmed pole. *Change:* such a pole is
  accepted with its spread unknown, never zero, so every comparison with it decides nothing; the dominant or slowest
  cavity pole is UNDETERMINED when a component of unknown status is larger or slower than every confirmed one (before:
  the largest or slowest confirmed one was reported). *Effect:* the slowest cavity pole is undetermined at WH 2.0005
  and 2.02; all four WH entries stay TRAPPED_RESONANCE ([`signatures/README.md`](signatures/README.md)).
* **The C* locator** (stage 5, `cstar.py`, 2026-12-18). *Seen:* the corrected WH moved the target outside the bracket
  the locator searched (it tracked the GS pole only from M/a = 0.47 down to 0.465), and its branch check, a circle of
  fixed radius 0.02, crossed the real axis at the less damped roots towards the new target. *Change:* the GS pole is
  tracked from 0.47 towards the target's Q in either direction, and the circle's radius is min(0.02, 0.8 |Im ω|).
  *Effect:* C* = 0.47716923 lies above 0.47 and could be located; extending the code to two and then four targets
  changed none of the earlier results ([`distinguishability/RESULTS.md`](distinguishability/RESULTS.md), section 14).
* **A rule for a dominant component that the catalogue does not list** (stage 5, 2026-12-18). *Seen:* WH 2.0005's
  dominant late component (WH-even-4) is not a catalogue pole. *Change:* declared before C*(2.0005) was computed: such
  a component is accepted if stage 3 confirms it as a cavity pole, COMPLETE and VERIFIED_BY_VARIATION, and the
  library's solver finds it again within its numerical spread. *Effect:* C*(2.0005) is located on that pole (RESULTS,
  section 14).
* **The parity test's threshold τ = 0.5 %, and its rule R2** (stage 5, 2026-12-19). *Seen:* τ was chosen after the
  four matched points, between their larger odd offset (0.120 %) and their smaller even one (2.66 %); R2 was added
  because the pole census already showed an odd pole far from the GS branch. *Effect:* with the stored values R2 holds
  for every τ with 0.4323221 % < τ ≤ 2.5317894 %: the lower end is WH-odd-1's largest offset, at r0/M = 2.5, where the
  throat grid ends and its offset has risen to 0.4323 % (from 0.10–0.12 % up to r0/M = 2.05); the upper end is
  WH-even-2's smallest, at r0/M = 2.00199. No τ makes R1 hold (RESULTS, section 14, "The parity pattern at pole
  level").
* **Two method changes of the parity test** (stage 5, 2026-12-19, before the production result was read). *Seen:* in a
  reduced-grid trial the library's solver often failed to reach WH-even-0 below r0/M = 2.02; the first full run failed
  a check where −arg Mω reached the default contour angle (Q = 0.658), and a repeat stopped on an overflow. *Change:*
  a root the solver does not reach is solved again for (Re, ln|Im|) Mω; every root uses the pole census's contour
  angle; a trial point whose residual overflows counts as not evaluable. *Effect:* the production run repeated the
  whole calculation and the earlier outputs were set aside; how much they differ was not measured.
* **The model-definition version in the dominance records** (stage 5, 2026-12-19, before any record at a new throat).
  *Seen:* the first validation run on block B1's WH 2.0005 archives failed on five fields: the copied assembly wrote
  definition version 1, the library writes 2 for WH. *Change:* the version is taken from the library. *Effect:* every
  number was identical before and after; the validation passes.
* **The bound |Mω| ≤ 10 on stage 3's root-check searches in the dominance study** (stage 5, 2026-12-19, after six of
  the seven records). *Seen:* at r0/M = 2.001991 a search ran to |Mω| ≈ 8500 and the analysis had not finished after
  37 minutes. *Change:* a search that evaluates the pole condition beyond |Mω| = 10 stops, and its component is not
  named. *Effect:* one search stopped, of the seventh of eight components there (|a(190 M)| = 0.0021 A_ref); no
  dominant or runner-up pole changed (RESULTS, section 14, "The dominant pole between the sampled throats").
* **The like-for-like QH test** (stage 2, 2026-12-18). *Seen:* the original independent check at E_Pl M = 10^6 failed.
  *Change:* a second test was added; the entry's state still follows the original, predeclared rule. *Effect:* no
  state changed. A study of 2026-12-22 explains the part of the second test's difference that does not fall with the
  step, after it had been seen; it changes no rule or setting
  ([`response-library/docs/VALIDATION.md`](response-library/docs/VALIDATION.md), section 6).
* **Stage 1's cavity criterion in the wormhole r0 scan** (stage 1, cell 33 of the notebook, 2026-12-22). *Seen:* with
  the corrected coefficient the scan gave INCONCLUSIVE at all four radii. Its cavity criterion was
  `r0 < 3M and x_peak > 0 and Lambda > 0`, and the last clause is false for that coefficient at every radius, whatever
  the response. The form without the clause, declared as a variant on 2026-12-19 before the corrected scan was first run
  (`response-library/scripts/studies/wh_stage1_scan.py`), had given TRAPPED_RESONANCE at all four. *Change:* the clause
  was dropped after both results had been seen. The cavity is the region between the two barriers, which exists for
  either sign of the coefficient, and the notebook's classification of the fiducial wormhole never had such a clause.
  *Effect:* TRAPPED_RESONANCE at all four radii, the label the historical scan had. No number and no other criterion or
  threshold changed, no radius is a clean echo, and no later stage uses these labels
  ([`response-library/docs/JUNCTION.md`](response-library/docs/JUNCTION.md), section 5).
* **The correction of the stage-1 notebook** (2026-12-22). *Seen:* the scan above and the pole census. *Change:* the
  coefficient in three functions; the two even starting points of the pole continuation, which were roots of the
  printed coefficient, replaced by the census's two lowest even roots (as in the scan); the seam transfer accepts a
  negative coefficient; the published-frequency check labelled as a solver check made with the coefficient printed
  in its source. The correction itself changed no criterion, threshold, grid, source or observer (the scan's cavity
  criterion is the item above). *Effect:* the outputs listed under [Stage 1](#stage-1) above; all 80 required checks pass, and the scan's numbers agree with the scan
  above to 7.3e-14.
