# Distinguishability of the sampled responses (stage 5), experiment E0

**Status: frozen for the sampled E0 responses.** This release contains the final computation, numerical evidence,
figures and walkthrough. Detector observability is not established here and remains stage 6.

**Correction, 2026-12-18.** The response library's thin-shell wormhole was recomputed with the throat junction of its
perfect-fluid shell (`../response-library/docs/JUNCTION.md`), and this study was rerun on the new stage-3 inputs.
Every number below that involves a WH entry or C* comes from that rerun. The WH entries now differ from the BH mostly
after 190 M, the closest GS–WH pair is a different one, and C* moved from 0.4694 to 0.4772. RESULTS.md marks the
statements that quote the earlier records; the earlier results are kept at the tag `wh-junction-yxm-historical`.

**Question.** At the sampled parameters, which responses resemble the Schwarzschild black hole (BH) or another exotic
compact object (ECO)? Under which comparison assumptions? Which available signatures separate them?

**Inputs.** The study reads earlier stages and changes none of them:
* The 14 accepted E0 entries of the version-1 response library (stage 2), read through the checked stage-3 adapter:
  * GS: thin-shell gravastar, compactness 0.40, 0.44, 0.47, 0.49;
  * WH: thin-shell Schwarzschild wormhole, r0/M 2.0005, 2.005, 2.02, 2.05;
  * BS: axial perturbations on a fixed mini-boson-star background, σ_c 0.18, 0.22, 0.25;
  * QH: a phenomenological near-horizon reflectivity prescription, E_Pl M 10^8, 10^10, 10^12.
* Each entry's matched BH reference.
* The stage-3 measurements (`signatures/results/signatures.json`).
* The stage-3 source controls at the four B0 points: source width 3 M and 5 M, observer at r* = 120 M.

The two INCONCLUSIVE library entries (BS σ_c 0.270963, QH E_Pl M 10^6) are excluded and listed as excluded.

**Scope.**
* The study reports similarities at sampled points of one nonrotating, axial ℓ = 2 experiment.
* It does not report regions, contours or unique identifications.
* It is not a detector study. The aLIGO design curve (LIGO-T1800044-v5) only weights the comparison of strain shapes at
  30–200 M_⊙. No detection probability, Bayes factor, event rate or mismatch threshold is computed or implied:
  observability is stage 6.
* Missing modes, echo times and packet spacings stay missing; none is set to zero.

## Reading order

1. This README: findings in brief, figures, commands, what can be checked where.
2. [RESULTS.md](RESULTS.md): the findings with their numbers, including the negative and undecided ones, and the
   follow-up at the four matched points C*, C*(2.05), C*(2.0005) and C*(2.02): the pole, the E0 record and the pair
   for each.
3. [METHOD.md](METHOD.md): the protocol, fixed before any cross-model comparison was computed. It covers windows,
   statistics, time and phase handling, strain conversion and noise weighting, uncertainty propagation, method variants
   and failure states. Its SHA-256 is recorded in the results file.
4. [walkthrough.ipynb](walkthrough.ipynb): a read-only tour of every figure. It uses the standard library and the
   stored results files, runs no simulation and writes nothing.

## Findings in brief

Details and numbers are in [RESULTS.md](RESULTS.md).

1. **QH is numerically unresolved from the BH before 190 M.** In P and R the difference is at the level of numerical
   error (UNRESOLVED). The whole difference is a late correction carrying 1.2×10^-6 of the BH's whole-record norm².
   The BH itself keeps only 1.8×10^-4 of its whole-record norm² in the late window, so whole-record matches are
   prompt-dominated: M_τφ(F) = 6×10^-7, against M_τφ(L) = 3.4×10^-3 for the late window alone.
2. **The closest GS–WH pair is GS 0.4–WH 2.05 under every whole-record statistic.** The pair needs almost no time or
   phase alignment: it shares the prompt.
   * Its late windows differ: M_τφ(L) = 0.34, with the delay at its −5 M bound. Under the late-window statistics
     M_τφ(L) and M_PA(L), the closest GS–WH pair is GS 0.47–WH 2.05 instead (0.128 and 0.172).
   * At equal mass, every quantified stage-3 observable separates it: the dominant late component's frequency,
     damping and quality factor, the residual onset, and the residual amplitudes.
3. **Frequency can be matched by the unknown mass; damping cannot.** The GS–WH pair closest in frequency,
   GS 0.4–WH 2.0005 (0.9 %), still differs in the mass-invariant quality factor by 105 %. The pair closest in quality
   factor, GS 0.47–WH 2.05, differs by 15 %. No GS–WH pair among the library's points is close in both. At the four GS
   points added for that purpose, one for each WH point, the quality factors agree and a mass ratio aligns the
   frequencies (findings 8–10).
4. **Most late-window similarities disappear once timing and amplitude are retained.** GS 0.4's late window matches the
   BH's after a free phase (M_τφ(L) = 0.097), but it is anti-correlated with it at the prompt-anchored alignment
   (M_PA(L) = 1.81).
5. **BS differs from the BH already in the prompt.** The three BS points are each other's nearest competitors under
   every statistic.
6. **Robustness.**
   * Source width changes the sizes of differences by factors of 2–4 but no whole-record conclusion.
   * The observer radius changes nothing material.
   * Whole-record conclusions survive every method variant, except two at 100 and 200 M_⊙ (the conversion order and
     the 20 Hz cut, for GS 0.4 and GS 0.44).
   * Late-window conclusions change under several variants, mostly for WH entries: the shift ranges ±20 M and ±50 M
     change the late nearest competitor of WH 2.0005, 2.005 and 2.02.
7. **A fitted mass ratio lowers late-window mismatches by up to 95 %. What remains depends on the window and on how
   well the source time is assumed to be known.** The fit reads b's whole record at the other's mass and delay about
   the shared source time, and only then cuts both to the same fixed samples of Lu = [190, 398.9] M. Two earlier
   versions are withdrawn (RESULTS section 7).
   * All 26 fitted minima are numerically resolved, with uncertainties of at most 2.2×10^-5. These include a
     comparison-grid term, from repeating every fit at two finer node spacings, which is most of the uncertainty in
     16 fits. All 26 are stable: the same minimum is lowest in every realization, every numerical check and every
     grid level. QH against the BH stays at μ* ≈ 1 (within 1.3×10^-5 of it, but not exactly 1): a mass change cannot
     remove the late correction.
   * 11 fitted locations are interior and identified, and 15 hold a coordinate at its bound. A bound is a constraint
     of the question, not a determined mass ratio or delay.
   * 15 fits hold the delay at its ±5 M bound, and a wider delay range lowers their minima by up to 98 %. The window,
     the gate, the clock and the reference move the minimum of 24 fits by more than 2 % in μ or 1 M in τ; only QH
     10^8 and 10^10 against the BH stay put.
   * A departure from the BH does not name the ECO. GS 0.4 and the three QH points depart from a rescaled BH by
     similar amounts (1.6–3.4×10^-3) and stay 0.026 apart from each other.
   * A fitted minimum is a nonzero mismatch under these assumptions, not a detection statement.
8. **At C* the dominant poles match, and the late-window mismatch hardly moves.** At C* = 0.47716923, between GS 0.47
   and GS 0.49, the GS dominant late pole has WH 2.005's quality factor within the uncertainties. The new E0 record
   measures Q = 11.96392 ± 4.9×10^-4, against WH 2.005's 11.963600 ± 1.3×10^-5 (WITHIN). The mass ratio that aligns
   the two dominant frequencies, μ_f = 1.026650, therefore also aligns their damping rates within those uncertainties
   (they differ by 2.7×10^-5, relative). This is an agreement within uncertainty, not an exact equality of the
   complex poles.
   * At equal mass the pair separates in all 87 decided statistics.
   * On Lu with |τ| ≤ 5 M the mismatch is 0.18919 at μ = 1, 0.18914 at μ_f and 0.18678 at the free fit,
     μ* = 1.019852, with an interior delay. These are minima of one statistic on the same samples. The change at μ_f
     (−5.3×10^-5, 0.028 % of the μ = 1 value) is not a decomposition of the mismatch into a frequency part and a
     remainder.
   * The fit's numerical precision is u(M_fit) = 5.1×10^-6, comparison-grid term included. Separately, the question
     variants, which change what is compared, give minima from 0.106 to 0.193. That range is descriptive, not an
     uncertainty.
   * With the mass fitted, GS 0.47 and GS C*, whose dominant Q are 8.11 and 11.96, come to 0.0180 of each other,
     about a tenth of GS C*'s mismatch with WH 2.005.
   * The two residual amplitude ratios are windowed in t/M, so they move with the mass. In the late window GS C*'s is
     2.4 times WH 2.005's under every alignment tried (descriptive).

   This is one sampled pair, at E0 only. Whether the remaining mismatch separates the pair in detector data is stage
   6's question.
9. **At C*(2.05), matched to WH 2.05, the dominant poles nearly coincide even at equal mass, and the pair still
   separates.** WH 2.05 forms the closest GS–WH pairs of the corrected records. At C*(2.05) = 0.46634595, between GS
   0.44 and GS 0.47, the GS dominant late pole has its quality factor: the new E0 record measures
   Q = 6.95304 ± 2.9×10^-4, against WH 2.05's 6.952852 ± 2.2×10^-6 (WITHIN). The aligning mass ratio is
   μ_f = 0.998798, so at equal mass the two dominant poles already differ by only 0.12 %.
   * At equal mass the pair separates in all 86 decided statistics; the 87th is UNQUANTIFIED.
   * On Lu with |τ| ≤ 5 M the mismatch is 0.08491 at μ = 1, 0.08457 at μ_f and 0.08368 at the free fit, μ* = 0.991834,
     with an interior delay.
   * GS 0.47, whose dominant Q differs from WH 2.05's by 15 %, comes closer to WH 2.05 with the mass fitted (0.0772,
     with the delay at its +5 M bound), and it is the closer of the two under six of the eight question variants. For
     GS C*(2.05) the variants give minima from 0.036 to 0.095 (descriptive).
   * With the mass fitted, GS C*(2.05) and GS 0.47 come to 0.0028 of each other, about a thirtieth of GS C*(2.05)'s
     mismatch with WH 2.05.
10. **At C*(2.0005) and C*(2.02), matched to WH 2.0005 and WH 2.02, both pairs separate at equal mass, and a mismatch
    remains with the mass fitted.** C*(2.0005) = 0.46441492 lies between GS 0.44 and GS 0.47, and
    C*(2.02) = 0.48275811 between GS 0.47 and GS 0.49. WH 2.0005's dominant late component is an even pole that the
    library's catalogue does not list; a rule declared before the calculation accepts it on stage 3's confirmation and
    a second solution with the library's own WH condition (RESULTS section 14). Each new E0 record's dominant Q is
    WITHIN the target's.
   * At equal mass the matched poles differ by 9.4 % (μ_f = 1.094204) and by 0.11 % (μ_f = 0.998878). Each pair
     separates in all 86 decided statistics; the 87th is UNQUANTIFIED.
   * On Lu with |τ| ≤ 5 M, GS C*(2.0005)–WH 2.0005's mismatch is 0.66334 at μ = 1, 0.52644 at μ_f and 0.27881 at the
     free fit, μ* = 0.875699, with the delay at its −5 M bound. GS C*(2.02)–WH 2.02's is 0.048720, 0.050384 and
     0.042298, at μ* = 1.007617 with an interior delay.
   * Unlike GS C* and GS C*(2.05), both come closer to their WH point with the mass fitted than GS 0.47 does (0.279
     against 0.324, and 0.0423 against 0.0658). The question variants give minima from 0.115 to 0.494 and from 0.0035
     to 0.103 (descriptive).
   * Across the four matched points the dominant frequencies nearly coincide at equal mass only where the WH pole is
     odd: they are 0.11 % and 0.12 % apart for WH 2.02 and WH 2.05, against 2.7 % and 9.4 % for the even poles of
     WH 2.005 and WH 2.0005. Tested at pole level between r0/M = 2.00005 and 2.5 (RESULTS section 14, fig12), the
     pattern follows one pole, not the parity: WH-odd-1 lies 0.102–0.433 % from the GS-axial-0 pole with its Q at all
     33 throats where it can be matched, and every other WH pole, the odd ones included, 2.53 % or more. E0 records
     at seven throats between the sampled ones (RESULTS section 14, fig13) find the dominant pole stepping down one
     rank at a time as the throat moves out (WH-even-4, WH-odd-3, WH-even-2, WH-odd-1), every margin decided, with
     WH-odd-1 dominant from 2.02 to 2.05. So of these eleven throats, only those three have nearly coinciding
     dominant frequencies; the change to WH-odd-1 lies between 2.015811 and 2.02.

   At all four matched points a late-window mismatch remains with the mass fitted. They are four sampled pairs, at E0
   only.

## Figures

All figures are drawn from `results/distinguishability.json` and the library records, fig12 from
`results/parity.json`, and fig13 from `results/dominance.json` and `results/parity.json`
(`python -m eco_distinguish figures`). Family colours and markers are those of the signature
atlas. `figures/manifest.json` records the SHA-256 of the results file and of each image.

| Figure | Shows |
|---|---|
| `fig1_eco_vs_bh.png` | each entry against its matched BH in the windows P, R, L and F: D_SC (source clock, amplitude kept), M_τφ (shape only) and M_τφ with the aLIGO-design weighting at 60 M_⊙. Hollow markers with an arrow mark UNRESOLVED values, drawn at 3 × their uncertainty: a plotting position, not an upper limit, since u is a numerical-error estimate and 3u is not a rigorous bound; a hollow marker alone has no uncertainty (UNQUANTIFIED) |
| `fig2_pair_maps.png` | six 15 × 15 maps of the 14 entries and the BH: D_SC, M_SC and M_τφ on the whole record F, and D_SC, M_PA and M_τφ on the late window L. A dot in each row marks that entry's nearest competitor, filled when the ordering is decided |
| `fig3_nearest_competitors.png` | each entry's nearest competitor under twelve statistics, with whether the ordering against the runner-up is decided |
| `fig4_gs_wh.png` | GS against WH: the closest pair overlaid with its fitted nuisances, whole record and late window. Also the stable late components of every GS and WH entry in the complex plane, and the one-observable comparison table for two pairs |
| `fig5_qh.png` | QH: the stored corrections against the BH record (where the difference lies, and the hierarchy delay), M_SC against the BH by window (the prompt dilution), what free time shifts of ±5, 20 and 50 M remove, and two corrections overlaid at their own times and with the fitted shift |
| `fig6_source_dependence.png` | S3, S5 and O120 against E0 at the four B0 points: values and nearest competitors |
| `fig7_method_and_mass.png` | which method variants change which conclusions; and the unknown-mass fit, one row per pair on Lu = [190, 398.9] M: the minimum at equal mass M_1 (open), the minimum over the mass ratio M_fit (filled), its range over the question variants of the fit, a ring where the winner is neither STABLE nor SINGLE, and μ* with its location class and any active bound named |
| `fig8_cstar_mass.png` | the pair at C* with the mass fitted: the objective of GS C*–WH 2.005 over the mass ratio and the delay, with its labelled minima, μ = 1, the frequency-aligning ratio and its stage-3 band; and for the three C* ECO–ECO pairs the profile min over τ of M against μ, with M_1, the value at the frequency-aligning ratio and M_fit marked |
| `fig9_cstar_wh2.05_mass.png` | the same for the pair at C*(2.05): the objective of GS C*(2.05)–WH 2.05 over the mass ratio and the delay, with its labelled minima, μ = 1 and the frequency-aligning ratio; and the profiles of the three C*(2.05) ECO–ECO pairs |
| `fig10_cstar_wh2.0005_mass.png` | the same for GS C*(2.0005)–WH 2.0005 and the three C*(2.0005) ECO–ECO pairs |
| `fig11_cstar_wh2.02_mass.png` | the same for GS C*(2.02)–WH 2.02 and the three C*(2.02) ECO–ECO pairs |
| `fig12_parity_poles.png` | the parity test at pole level: each WH pole's offset from the GS pole of its Q |
| `fig13_dominant_pole.png` | the dominant late component of the WH records at the four sampled and seven intermediate throats: every stable component's starting amplitude, with a line joining each pole that is dominant or runner-up somewhere, and the offset from the GS pole of its Q of the poles that dominate somewhere |

## Files

| Path | Content |
|---|---|
| `results/distinguishability.json` | Stored outputs (4.3 MB). Contains: the protocol constants, the production settings and the SHA-256 of the code, METHOD.md and every input; per pair, every statistic (white and at four masses, five windows), each with value, uncertainty basis, uncertainty and decision; the 91 residual pairs; the method-variant tables; the source-control comparisons; the unknown-mass fits with their uncertainty records, labelled local minima, stability, location classes, numerical checks and comparison-grid levels, their question variants, and the support table of their windows; the derived analysis (`analysis`), which `python -m eco_distinguish analyse` recomputes from the records |
| `results/cstar.json` | C*, the GS compactness at which the dominant GS pole has WH 2.005's quality factor (RESULTS.md section 14): the finer pole track, the solution and its interval, the branch-identity checks, the mass ratio, and the SHA-256 of its inputs and code |
| `results/cstar-record/` | The E0 record at C* (RESULTS.md section 14, step 3), made by the response library's own code: a one-entry catalogue in the library's format (`catalogue.json`, version 1.1), its export (`entries/gs-compactness-0.477169-E0.h5`, about 1 MB) and index. `build.json` records every step's outcome and the deviations from the library's pipeline. `rebuild-gs-0.47.json` is the validation of the same steps on the published GS 0.47 entry. `signature.json` is stage 3's signature record of the new entry |
| `results/cstar_pair.json` | Step 4: the pair (GS C*, WH 2.005) and its neighbours by the main study's computation, with the mass fitted. For the three ECO–ECO pairs it also holds the fit's profile on its own grid (for GS C*–WH 2.005 also the map over μ and τ), the values at the mass ratio that aligns the dominant frequencies and at the two ends of its stage-3 band (with their uncertainty), and the residual amplitude ratios at equal mass, under the dilation alone and at the fitted alignment. Every one of the six comparisons has the question variants of the fit. It also holds the comparison with the main results where they overlap and the derived findings |
| `results/cstar-wh2.05.json` | C*(2.05), the GS compactness at which the dominant GS pole has WH 2.05's quality factor, in the layout of `results/cstar.json` (`cstar --target 2.05`) |
| `results/cstar-record-wh2.05/` | The E0 record at C*(2.05), in the layout of `results/cstar-record/` (`entries/gs-compactness-0.466346-E0.h5`). Its `build.json` names its target. It has no rebuild file: the validation on GS 0.47 serves every record |
| `results/cstar_pair-wh2.05.json` | Step 4 at C*(2.05): the pair (GS C*(2.05), WH 2.05) with GS 0.47, in the layout of `results/cstar_pair.json`, with the map over μ and τ for GS C*(2.05)–WH 2.05 |
| `results/cstar-wh2.0005.json` | C*(2.0005), for WH 2.0005 in the same layout, with the target pole solved again |
| `results/cstar-record-wh2.0005/` | The E0 record at C*(2.0005) (`entries/gs-compactness-0.464415-E0.h5`) |
| `results/cstar_pair-wh2.0005.json` | Step 4 at C*(2.0005): GS C*(2.0005) and WH 2.0005, with GS 0.47 |
| `results/cstar-wh2.02.json` | C*(2.02), for WH 2.02 in the same layout |
| `results/cstar-record-wh2.02/` | The E0 record at C*(2.02) (`entries/gs-compactness-0.482758-E0.h5`) |
| `results/cstar_pair-wh2.02.json` | Step 4 at C*(2.02): GS C*(2.02) and WH 2.02, with GS 0.47 |
| `results/parity.json` | The parity test at pole level: its rule, checks, tracks and every matched pole |
| `results/dominance/` | The E0 records of WH at seven throats between the sampled ones (`wh<r0>/`, each a one-entry library in the library's format with its export, `build.json` and stage 3's `signature.json`), and `validation-wh2.0005.json`, the validation of the same steps on block B1's own WH 2.0005 archives against the published entry |
| `results/dominance.json` | Which WH pole dominates the late response at those seven throats and at the four sampled ones: its rule, the validation's state, and for each throat every stable component, the dominant one with its pole and δ, the runner-up and the margin |
| `figures/` | the thirteen figures and their manifest |
| `data/aLIGODesign_T1800044-v5.txt` | the aLIGO design ASD, with its URL, retrieval date and SHA-256 in the `.json` beside it |
| `eco_distinguish/` | the package: see the module list below |
| `tests/` | the unit tests (see Commands, "Unit tests") |

**Modules of `eco_distinguish`:**
* `conventions` (constants);
* `core` (frames, gating, time shift and phase, optimizers);
* `noise` (strain conversion, finite-radius factor, noise curve);
* `inputs` (library records through the stage-3 adapter, exclusions, controls);
* `evaluate` (all equal-mass statistics of a pair);
* `massfit` (the unknown-mass fit: objective, search, labelled minima and their tracking);
* `uncertainty` (refinement ladders, controls, interpolation, decisions);
* `features` (stage-3 observables, one at a time);
* `analysis` (derived findings);
* `study` (the run);
* `check` (verification);
* `figures`;
* `cstar` (the follow-up: the four matched points C*, C*(2.05), C*(2.0005) and C*(2.02) from the frozen library's GS
  pole);
* `cstar_record` (the E0 records at the four matched points, made with the library's own code, and their validation on
  GS 0.47);
* `cstar_pair` (the pairs at the four matched points with the mass fitted);
* `parity` (the parity pattern of the four matched points, tested at pole level between and beyond the sampled WH
  throats);
* `whrecord` (the E0 records of WH at seven throats between the sampled ones, made with the library's own code, and
  their validation on block B1's WH 2.0005);
* `dominance` (which WH pole dominates those records and the four sampled ones, read with stage 3's analysis).

## Commands

Run these from the repository root after `python -m pip install -e .`, which installs the four stage packages in
editable mode.

```
python -m eco_distinguish check --workers 8  # verify the stored results (fresh clone; 28-36 minutes)
python -m eco_distinguish check --raw --workers 8   # also uncertainty records and source controls
                                                    # (needs signatures/runs; ~39 min)
python -m eco_distinguish run --workers 7  # recompute everything (needs signatures/runs; 25-30 minutes)
python -m eco_distinguish analyse          # recompute the derived findings from the stored records
python -m eco_distinguish figures          # redraw the figures from the stored results
python -m eco_distinguish cstar            # locate C* again and rewrite results/cstar.json (under a minute)
python -m eco_distinguish cstar-record     # make the E0 record at C* (11 runs, 9 CPU-minutes; ~8 min with 4 workers)
python -m eco_distinguish cstar-record --rebuild --workers 7   # validate them on GS 0.47 (B1's 44 jobs, ~15 min)
python -m eco_distinguish cstar-pair --workers 7   # the pair at C* (needs the record's raw runs and signatures/runs; ~4 min)
python -m eco_distinguish cstar --target 2.05        # the same for WH 2.05: C*(2.05), results/cstar-wh2.05.json
python -m eco_distinguish cstar-record --target 2.05 --workers 8   # the E0 record at C*(2.05) (10 CPU-minutes)
python -m eco_distinguish cstar-pair --target 2.05 --workers 8     # the pair at C*(2.05) (~4.5 min)
python -m eco_distinguish cstar --target 2.0005      # and for WH 2.0005: C*(2.0005), results/cstar-wh2.0005.json
python -m eco_distinguish cstar-record --target 2.0005 --workers 8   # the E0 record at C*(2.0005) (11 CPU-minutes)
python -m eco_distinguish cstar-pair --target 2.0005 --workers 8     # the pair at C*(2.0005) (~4.5 min)
python -m eco_distinguish cstar --target 2.02        # and for WH 2.02: C*(2.02), results/cstar-wh2.02.json
python -m eco_distinguish cstar-record --target 2.02 --workers 8   # the E0 record at C*(2.02) (13 CPU-minutes)
python -m eco_distinguish cstar-pair --target 2.02 --workers 8     # the pair at C*(2.02) (~4.5 min)
python -m eco_distinguish parity --workers 8   # the parity test at pole level: results/parity.json (~20 min)
python -m eco_distinguish dominance --workers 8   # seven WH records and the reading (needs signatures/runs; ~40 min)
```

**What a fresh clone can check, and what needs the raw runs.** The stage-3 raw control runs (`signatures/runs/`) are
not tracked; `python -m eco_signatures runs make` regenerates them (root README).

| Command | Fresh clone | With `signatures/runs` |
|---|---|---|
| `check` | Checks the protocol, settings and code hashes; the library fingerprints with the library's own audit, `signatures.json` and the noise curve; the pair sets and exclusions. Recomputes every stored nominal value of the 105 pairs, a fixed sample of method-variant values, the 26 unknown-mass fits (labelled minima, values, the seven numerical checks and the three comparison-grid levels read from the native records) with a sample of their variants, the rules every stored unknown-mass record must obey, and the derived findings. Checks the figure manifest and redraws the figures. Recomputes the four matched points from the library's GS pole, and WH 2.0005's target pole from the library's WH condition. Loads the four records through the stage-3 adapter with the library's audit, checks that they and the validation were made by the current driver, and recomputes, for each target, the pairs' nominal values, their agreement with the main results, the mass fits with their marks, the profiles, every variant of the fits, the rescaled amplitude ratios and the findings. Recomputes the parity test at pole level from the library's WH pole census and solvers, and requires its own eight checks to have passed. Checks that the dominance validation passed with the current code, loads its seven records through the stage-3 adapter with the library's audit, matches each to its build file and signature, and recomputes the reading from them. The uncertainty records and source controls are reported SKIPPED, never passed | `--raw` also recomputes a sample of full uncertainty records, the uncertainty records of one unknown-mass fit, every source-control value, each record's stage-3 signature, and for each target the uncertainty records of two pairs and of the mass fit with its WH entry; the seven dominance records' stage-3 signatures and the validation's stage-3 comparison, from their raw runs |
| `cstar` | Runs, for any target: it needs only tracked files (the library code and catalogue, the baseline seed and notebook, `signatures.json`) | the same |
| `cstar-record` | Runs: it needs only tracked files and makes its own raw runs (`distinguishability/runs/`, not tracked) | `--rebuild` validates the steps on GS 0.47 against the published entry |
| `cstar-pair` | Refuses: the uncertainties need the record's control runs (made by `cstar-record`) and `signatures/runs` | Recomputes `results/cstar_pair.json`, or with `--target 2.0005`, `2.02` or `2.05` that target's `results/cstar_pair-wh<target>.json` |
| `parity` | Runs: it needs only tracked files (the library, its WH pole census and the four C* files) | the same |
| `dominance` | Refuses: its validation needs block B1's archives in `signatures/runs/E0-B1`, and no record is made before it passes | Validates the steps on block B1's WH 2.0005, makes the seven records with their own raw runs (`distinguishability/runs/dominance/`, not tracked) and writes `results/dominance.json` |
| `run` | Refuses, because the uncertainties need the control runs. `--allow-incomplete --out <file>` writes a result labelled REFINEMENT_ONLY to another file | Recomputes `results/distinguishability.json` |

**Unit tests.** `tests/` holds 213 unit tests. They are not among the `testpaths` of the root `pyproject.toml`, so
`python -m pytest` alone does not run them; from the repository root:

```bash
python -m pytest distinguishability/tests -q
```

They take about 3.5 minutes, 2.6 of them in one test of the unknown-mass fit (`test_mass.py`, the zero-extension limit
of the phase). They need no raw run. They test the numerics on synthetic signals with known answers; the rules of the
parity test, the dominance reading, the bounded root check and the C* locator on constructed inputs; and the stored
results, including tampered copies that the checker must reject. One test, of the systematic control waveforms, needs
stage 3's raw runs (`signatures/runs`) and is skipped without them, with that reason.

The tests were written with stage 5 (development branch `distinguishability-v1`, not published, up to 4428d0c) and were left out when the stage
was published to `main` (6bc7590, whose README said they were kept locally). They were restored on 2026-12-19
unchanged except for four tests. Three described the earlier WH: C* now lies above 0.47, so its track runs towards
larger M/a, its winding radius is reduced below 0.02, its path check lists every library step, and the pair of GS 0.47
and GS C* has 0.47 first (`test_cstar.py`, `test_cstar_record.py`). The fourth, a regression test for the Kendall
rankings, forbade any 105 in a paragraph that mentions them; it now forbids only the error it was written for, giving
the number of ranked pairs as 105, since a quality-factor difference of 105 % now appears in such a paragraph
(`test_results.py`). `test_wh_studies.py` was added for `parity.py`, `dominance.py`, `whrecord.py` and the
two-direction C* locator. The supported verification of the published outputs remains `check`, with `--raw` when the
raw runs are available.

**A missing control never silently downgrades a COMPLETE result.** Three guards enforce this:
* `run` stops when any control set is missing.
* An incomplete or `--quick` result is never written over the stored file.
* `check` fails on any REFINEMENT_ONLY record and on any record whose evidence tally does not match.

Records the stage-3 refinement rule leaves UNQUANTIFIED (135 of 11760) carry no uncertainty and no decision. They are
counted and listed in the results.

**Reproducibility notes.**
* `check` compares recomputed values at a relative 10^-8, and τ and φ at 10^-6. A recomputed numerical or
  comparison-grid term (u_num, u_grid) must agree to 10^-6 of itself or within 16 resolutions of its statistic. The
  resolution is the finest change the method resolves: the larger of the statistic's optimizer floor and 10^-12 of
  its scale, which for a delay or a phase is at least the extent of its domain (5 M, π). Rules that combine stored
  values (sums of uncertainty terms, grid differences, regraded grid terms) allow for the storage rounding to 10
  significant digits, and nothing looser.
* The recorded SHA-256 of the computing modules and of METHOD.md is compared with either line ending, as in stage 3:
  git may check these files out with CRLF (core.autocrlf), and any edit is still detected. The noise curve, the
  results file and the figure images are stored byte for byte (`.gitattributes`).
* BLAS threading moves roundoff-level digits. OpenBLAS splits a dot product longer than 10,000 elements between
  threads, and only the finest comparison grid (11,936 nodes) is that long. Where the objective is flat, as in the
  QH–BH valleys, the minimum located on that grid moves with the rounding, by of order 10^-12 M in τ, and with it the
  grid terms (u_grid) that use it.
  * The stored results were computed with single-threaded BLAS in the worker processes. The command line sets
    OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and MKL_NUM_THREADS to 1 for its workers unless they are already set, so the
    recomputation in `check` reproduces the stored digits on the machine that made them.
  * Stage 2's library also sets these variables to 1 when the raw-run audit imports it. Without the command line's
    setting, a fresh clone (no raw runs) would recompute with every core: 8 threads on that machine (below).
  * Measured on 2026-12-18 for the 32 mass fits that `check` recomputed before C*(2.05) was added (26 of the study, 6
    of C*; 1,206 numerical and grid terms). Recomputed with one thread, every term equals the stored one, and a second
    run at the same thread count repeats the first exactly. With 2, 4 and 8 threads the nominal fits are
    bit-identical; only the minima located on the finest grid move, by at most 1.2×10^-12 M in τ (QH 10^12 against the
    BH, 4 threads). Then 9, 8 and 7 terms differ by more than 10^-6 of themselves, all of them grid terms of the three
    QH–BH fits, by at most 0.55 of a resolution (the allowance is 16), and `check` passes. The 18 fits of C*(2.05),
    C*(2.0005) and C*(2.02) were checked with one thread only.
  * Another CPU changes the rounding in the same way; that was not tested here. With `--workers 1` the jobs run in the
    command's own process, with its default threads.
* The stage-3 signatures of the seven dominance records depend on BLAS threading in the same way. They were made
  in a process per throat, with single-threaded BLAS, and `check --raw` recomputes them in worker processes set up
  the same way, even with `--workers 1`: all seven are identical to the stored ones. With 8 threads, 973 numbers of
  the signature at r0/M = 2.000998 change in their rounding and two texts change, with every state the same
  (RESULTS section 14).
* The figures redraw byte-identically only with the matplotlib version recorded in the manifest (3.10.3).

## Limitations

* **Sampled points of one experiment.** Nonrotating, axial ℓ = 2, one Gaussian source and one observer, with the B0
  controls at four points. Nothing is claimed between parameter points.
* **Equal mass, except the unknown-mass fit.** Every comparison is at equal mass except the unknown-mass fit (RESULTS
  section 7 and the pairs at the four matched points). That fit rests on a declared scaling assumption: each record's
  whole experiment scales with its own mass, and the two share the source time to within |τ| ≤ 5 M. It uses one
  window, Lu = [190, 398.9] M, the longest the records support from 190 M, which cuts QH 10^12's late correction. In
  15 of the 26 fits the delay bound is active. The minima change with the delay range by up to 98 %, and with the
  window start by up to 655 %.
* **The residual amplitude ratios are equal-mass diagnostics.** Their windows are fixed in t/M from the source time,
  so a mass rescaling moves them across the residual.
* **Noise weighting is a weighting, not a detection statement.** The noise-weighted values depend on the
  low-frequency treatment at the 10–40 % level; their orderings are the robust part.
* **Late-window conclusions are METHOD_DEPENDENT** for three WH entries, and for GS 0.47 under one noise ramp
  (RESULTS section 9).
* **Inherited from stage 3.** Packet times carry refinement levels only (NOT_DECISIVE). BS and QH have no
  dominant-mode identification. Some late residual peak times are UNQUANTIFIED.

## Follow-up

The smallest useful next calculation (RESULTS section 14) started from one observation: the GS quality factor passes
WH 2.005's value of 11.96 between the sampled GS 0.47 and GS 0.49. It has been carried out on the corrected records,
and then repeated for each of the other three sampled WH points: WH 2.05, which the corrected records made the WH
member of the closest GS–WH pairs (dominant Q 6.95, between GS 0.44 and GS 0.47), WH 2.0005 (6.47, also between
GS 0.44 and GS 0.47) and WH 2.02 (18.5, between GS 0.47 and GS 0.49). The C* steps changed no published library
result:
1. The GS axial-0 pole, continued from GS 0.47, has the quality factor of WH 2.005 at C* = 0.47716923, of WH 2.05 at
   C*(2.05) = 0.46634595, of WH 2.0005 at C*(2.0005) = 0.46441492 and of WH 2.02 at C*(2.02) = 0.48275811 (`cstar`,
   and `cstar --target` with 2.05, 2.0005 or 2.02). WH 2.0005's dominant late component is a pole that the library's
   catalogue does not list; a rule declared before the calculation accepts it on stage 3's confirmation and a second
   solution with the library's own WH condition.
2. One E0 record was made at each with the response library's own code, after the same steps were validated on GS 0.47
   (`cstar-record`). All four are ACCEPTED_V1.
3. This comparison was rerun on each with the mass fitted (`cstar-pair`). All four pairs separate at equal mass. With
   the mass fitted, aligning the dominant frequencies changes the late-window mismatch by −0.028 % (C*), −0.40 %
   (C*(2.05)), −20.6 % (C*(2.0005)) and +3.42 % (C*(2.02)) of its μ = 1 value; the lowest mismatch lies 1.3 %, 1.45 %,
   58.0 % and 13.2 % below that value; and a mismatch remains whose size depends on the window and the delay range
   (findings 8–10).

The pattern in the dominant frequencies at equal mass (finding 10) was then tested at pole level, from the library's
poles alone (`parity`; RESULTS section 14, fig12): between r0/M = 2.00005 and 2.5 it follows one WH pole, WH-odd-1,
not the parity. Which pole dominates was then measured at seven throats between the four sampled WH points, from
records made with the library's own code (`dominance`; RESULTS section 14, fig13): it steps down one rank at a time as
the throat moves out, and WH-odd-1, the one pole near the GS pole of its Q, dominates at three of the eleven throats,
from r0/M = 2.02 up (the change lies between 2.015811 and 2.02). The
rule was amended once, after six of the records, to bound stage 3's root-check searches; the bound can only withhold
a pole's name, and withheld one, of a minor component.

The four entries leave four things open:
* other source widths and observers at the four matched points;
* what carries the mismatch that remains with the mass fitted. It is not decomposed here, and the window's start
  weighs heavily;
* which WH pole dominates the late response beyond the four sampled WH points, and where exactly it changes between
  them: it was measured at seven throats between them (RESULTS section 14, fig13). At pole level only WH-odd-1
  nearly coincides with the GS pole of its Q (finding 10), so this decides where the dominant frequencies can nearly
  coincide;
* anything about noise or detection, which is stage 6.

During the first C* calculation, the library's `gs_modes` was found to skip its continuation for targets within
0.0025 of 0.47. It was reported first and then fixed in the library: such a target now takes one step, every published
path is unchanged, and the results that record the solver's hash were regenerated (RESULTS section 14, step 3). The
library's variation rule, which had labelled that root verified, now also checks that the root it is given solves the
target point; no published row changes.
