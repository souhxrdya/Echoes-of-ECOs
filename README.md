# Echoes of ECOs

Which features of the late-time gravitational-wave response of an exotic compact object (ECO) differ from those of a
Schwarzschild black hole, what produces them, and which are shared by several ECO families and which belong to one?
This repository answers that for one controlled numerical experiment: linear axial (odd-parity) l = 2 perturbations of
nonrotating objects, G = c = M = 1, a Gaussian pulse observed at a fixed radius, and four ECO families compared with the
black hole computed the same way, and asks which of the sampled responses resemble the BH or one another under stated
comparison assumptions. Later stages (planned) ask whether the differences are measurable in detector noise.

## Models

| | Model | Description |
|---|---|---|
| BH | Black hole | Schwarzschild; the reference every ECO is compared with |
| GS | Gravastar | thin shell with a de Sitter interior and a Schwarzschild exterior |
| WH | Wormhole | two Schwarzschild exteriors joined at a thin-shell throat of perfect fluid |
| BS | Boson star | mini boson star (a self-gravitating scalar field); axial test-field perturbation on the star |
| QH | Quantum horizon | Schwarzschild with a phenomenological, frequency-dependent reflection near the horizon |

## Stages

Each stage reads the outputs of the stages before it and never writes into them. Stages 1 to 5 are frozen at the
scope stated below; stages 6 to 8 have planning folders but no implementation yet.

**Correction (2026-12-18).** The thin-shell wormhole used the throat coefficient printed by Yang, Xia and Miao (2025),
which is not the junction condition of its perfect-fluid shell. Stage 2 now uses the coefficient that the perturbed
Israel conditions give ([`response-library/docs/JUNCTION.md`](response-library/docs/JUNCTION.md)), and every wormhole
result of stages 2 to 5 was recomputed from new raw runs, including stage 5's gravastar–wormhole matched point C*.
Stage 1 was not changed: its hash-pinned notebook and its wormhole outputs still use the printed coefficient and are
kept as the record of the historical prescription (the notice at the top of
[`baseline/README.md`](baseline/README.md) lists them). Its r0 scan was run again with the corrected coefficient, with
the notebook's own code and outside stage 1 (JUNCTION.md, section 5, "Stage 1's r0 scan"). The independent check of the quantum-horizon entry at
E_Pl M = 10^6 was explained and complemented by a like-for-like test
([`response-library/docs/VALIDATION.md`](response-library/docs/VALIDATION.md), section 6). Every rule or method
changed in this pass after a result had been seen, CAV-3's convergence test among them, is listed with its effect
under [Rules and methods changed after a result was seen](#rules-and-methods-changed-after-a-result-was-seen) below.
The earlier state of the repository is the tag `wh-junction-yxm-historical`; the earlier wormhole results are also
kept in `response-library/results/historical/`.

| Stage | Folder | Content | Depends on | Status |
|---|---|---|---|---|
| 1 | [`baseline`](baseline) | the equations of all models implemented and validated in one notebook | — | done, frozen; its wormhole is the historical prescription (notice in its README); its r0 scan was run again with the corrected coefficient in stage 2's studies |
| 2 | [`response-library`](response-library) | converged, independently checked responses of each model at four parameter points | 1 | done, frozen |
| 3 | [`signatures`](signatures) | per-entry measurements: residual floors, late ringing, cavity poles, packets, classes; targeted source/observer controls and a long QH record | 2 (exports, library code read-only) and the raw runs in `signatures/runs` | first version (E0 only) |
| 4 | [`signature-atlas`](signature-atlas) | the atlas: 17 claims decided clause by clause, per-entry summary, figures | 3 (its results and the raw inputs they record) | first version (E0 only) |
| 5 | [`distinguishability`](distinguishability) | which sampled responses resemble the BH or another entry, under which comparison assumptions (source clock, free time and phase, prompt anchoring, aLIGO-design weighting), and which stage-3 signatures separate them | 2 (exports, through the stage-3 adapter), 3 (signatures.json; the raw control runs for the uncertainties) | done, frozen (sampled E0 responses) |
| 6 | [`observability`](observability) | whether the differences are measurable with real detector noise | | planned |
| 7 | [`injection-recovery`](injection-recovery) | synthetic signals in detector noise, analysed under BH and ECO hypotheses | | planned |
| 8 | [`extensions`](extensions) | rotation, tides and binary systems | | later |

Stage 3 is the Python package `eco_signatures` (`signatures/eco_signatures`), stage 4 the package `eco_atlas`
(`signature-atlas/eco_atlas`) and stage 5 the package `eco_distinguish` (`distinguishability/eco_distinguish`); they
import the frozen library's package `eco_library` read-only. The four are installed together from the repository root
(below).

**Scope.** Noise-free responses of nonrotating objects, axial l = 2, one source and observer (experiment E0) plus three
targeted controls, at three or four parameter points per family; nothing is claimed between the sampled points.
Numerical uncertainties are Richardson-type estimates from refinement, systematic controls, interpolation and method
variants, not rigorous bounds. There is no detector, noise or parameter estimation in stages 1–4. Stage 5 uses the
Advanced LIGO design noise spectrum only as a frequency weighting of waveform comparisons at four assumed masses: no
signal amplitude, detection statistic, threshold or parameter estimation. No stage claims that a family can be
identified uniquely from a signal.

### Rules and methods changed after a result was seen

This list covers the correction pass of 2026-12-18 and 19. Each item is also declared where it applies. No existing
threshold value was changed; two values are new and were chosen after a result was seen, the parity test's τ = 0.5 %
and the bound |Mω| ≤ 10. The list is meant to be complete for this pass, and anything missing from it is an omission
to report.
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
  changed none of the earlier results ([`distinguishability/METHOD.md`](distinguishability/METHOD.md);
  [`distinguishability/RESULTS.md`](distinguishability/RESULTS.md), section 14).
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
  state changed ([`response-library/docs/VALIDATION.md`](response-library/docs/VALIDATION.md), section 6).
* **Stage 1's cavity criterion, for the scan run again with the corrected coefficient** (stage 1's rule, used by
  `response-library/scripts/studies/wh_stage1_scan.py`, 2026-12-19). *Seen:* nothing of the corrected scan; it was
  known from the code that the criterion's clause `Lambda > 0` is false for the corrected coefficient at every radius.
  *Change:* none to the rule; declared before the run, the classification is reported by the rule as written and,
  labelled as a variant, with the cavity criterion reduced to `r0 < 3M and x_peak > 0`. *Effect:* INCONCLUSIVE at all
  four radii as written, TRAPPED_RESONANCE at all four with the variant
  ([`response-library/docs/JUNCTION.md`](response-library/docs/JUNCTION.md), section 5).

## Reading order

1. [`signature-atlas/README.md`](signature-atlas/README.md): the findings, the status of the 17 claims, the open
   questions and the figures. [`signature-atlas/walkthrough.ipynb`](signature-atlas/walkthrough.ipynb) tours the
   committed results without running simulations or writing files.
2. [`signature-atlas/NARRATIVE.md`](signature-atlas/NARRATIVE.md): the mechanisms family by family and the literature;
   [`signature-atlas/CLAIMS.md`](signature-atlas/CLAIMS.md): every claim with its evidence basis and caveats.
3. [`signatures/README.md`](signatures/README.md): how each quantity is measured, its uncertainty terms and the
   stage-3 outputs.
4. [`response-library/README.md`](response-library/README.md) and its walkthrough: the inputs, and
   [`baseline/README.md`](baseline/README.md): the validated equations.
5. [`distinguishability/README.md`](distinguishability/README.md) and
   [`distinguishability/RESULTS.md`](distinguishability/RESULTS.md): which sampled responses resemble the BH or one
   another, under which assumptions, and which signatures separate them (stage 5; method in
   [`distinguishability/METHOD.md`](distinguishability/METHOD.md)).

How the published results were produced and checked, what a clone can check and what needs the raw runs, and what
blocks each undetermined claim: [`signature-atlas/VALIDATION.md`](signature-atlas/VALIDATION.md). The record of the
review passes is kept in the Git history (VALIDATION.md says where).

## Quick path: install and check the published outputs (no raw runs)

Python 3.10 or 3.11. In PowerShell:

```powershell
git clone https://github.com/souhxrdya/Echoes-of-ECOs.git
cd Echoes-of-ECOs
python -m venv .venv                  # or: py -3.11 -m venv .venv
.venv\Scripts\Activate.ps1            # if scripts are disabled: Set-ExecutionPolicy -Scope Process RemoteSigned
python -m pip install -e ".[test]"
python -m eco_library audit           # the frozen library and its exported results are unchanged
python -m eco_signatures check        # every library export read through the stage-3 adapter
python -m eco_atlas audit             # the committed results, claims and figures: PASS, RAW_INPUTS_NOT_VERIFIED
python -m eco_distinguish check --workers 8  # stage 5: inputs, code and stored comparisons recomputed (28-36 min)
python -m pytest                      # the published regression tests of stages 3 and 4
```

In a Unix shell (bash, zsh):

```sh
git clone https://github.com/souhxrdya/Echoes-of-ECOs.git
cd Echoes-of-ECOs
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[test]"
python -m eco_library audit
python -m eco_signatures check
python -m eco_atlas audit
python -m eco_distinguish check --workers 8
python -m pytest
```

The install puts the pinned NumPy 1.26.4, SciPy 1.15.3, h5py 3.13.0, Matplotlib 3.10.3 and pytest 9.2.0 and the
four packages in editable mode into the environment (they find the repository's data relative to their own source
files, so a non-editable install is not supported). The `python -m eco_…` commands then run from any folder;
`python -m pytest` runs from the repository root.

Stage 5 publishes its final code, method, results, thirteen figures and read-only walkthrough. Its public verification
command is `python -m eco_distinguish check`; the development-only synthetic and regression test suite is retained
locally, not shipped with this release. Raw simulations, scratch work and exploratory insight studies are not included.

Optional diagnostic, separate from the successful quick-check sequence:

```
python -m eco_signatures runs
```

This lists the 337 declared raw-run files and their state. It exits with status 1 in a fresh clone because the raw
runs are intentionally not in Git; this is not a failure of the committed-output audit.

`python -m eco_atlas audit` is the read-only check of the committed outputs. It checks that the four stage-3 results
come from the current analysis code, rules and package version and from the library catalogue, exports, pole solver
and long-QH construction code they record; that the results, the atlas and the figure manifest name one another by
SHA-256; and that `atlas.json`, `atlas_entries.csv`, `CLAIMS.md` (the 17 claims with their clauses, numbers and
caveats), `figures/figures_status.json` and figures 1 to 8 are what the atlas code rebuilds from those results (JSON
value by value, text line by line, figures by bytes or else by pixels). Figure 9 is drawn from the long-QH records
and is not redrawn without them: its presence, DRAWN state and recorded input hashes are checked, but its PNG bytes,
pixels and remaining status-entry details are not verified. Differences in the compared outputs fail the audit
under the comparison rules below; this does not cover figure 9's image content in a clone. The audit ends with
`RAW_INPUTS_NOT_VERIFIED`: whether the stage-3 results follow from the raw runs is not checked without them.

## Full path: raw runs, rebuild, verification (needs `signatures/runs`)

The raw runs of stage 3 (`signatures/runs`: 337 files, about 370 MB) are not in Git. They are made by the production
commands that `python -m eco_signatures runs make` lists and, with `--yes`, runs (about 11 CPU-hours; resumable; a
file that exists is never recomputed or overwritten; [`signatures/README.md`](signatures/README.md), "Raw runs").
A successful `runs make` dry run exits with status 0; it prints commands but performs no simulations without `--yes`.
In the environment of the quick path, from any folder:

```
python -m eco_signatures runs make                          # 1. the commands for the missing raw runs (nothing is run)
python -m eco_signatures runs make --yes --workers 8        #    run them
python -m eco_signatures all --output rebuilt --workers 8   # 2. stage 3 from these runs into rebuilt/results (~17 min)
python -m eco_atlas compare rebuilt                         # 3. stage 4 from rebuilt/results into rebuilt/signature-atlas,
                                                            #    compared with the committed atlas (~1 min)
python -m eco_signatures compare rebuilt                    # 4. rebuilt/results compared with the published results
```

Regenerated runs have the recorded arrays but not in general the recorded bytes (a run record stores its producer's
environment, a long-QH control record its wall time), so the published folders refuse them and the rebuild goes to a
folder of its own; the two `compare` commands match each recorded raw-run hash to the rebuilt one for the same file and
compare every other value. With the raw runs the published results record (a copy of the original `signatures/runs`:
`python -m eco_signatures runs` then says "complete"), the published outputs themselves are regenerated in temporary
folders and compared:

```
python -m eco_signatures verify --workers 8   # stage 3 regenerated into a temporary folder and compared (~17 min)
python -m eco_atlas verify                    # stage 4 rebuilt into a temporary folder and compared (~1 min)
python -m eco_atlas audit                     # also re-hashes the 323 recorded raw-run files: RAW_INPUTS_VERIFIED
```

and `python -m eco_signatures all --workers 8` and then `python -m eco_atlas all` rewrite them in place.

**Numerical equivalence is not bitwise identity.** Every comparison is value by value: numbers to relative 1e-9, text
line by line, figures by bytes or else by pixels. On another platform, BLAS or library version the raw runs and the
quantities fitted from them can differ at roundoff level; `compare` then lists every value beyond the tolerance, and
agreement means numerical equivalence to it, not bitwise reproduction. The stage-3 numbers also depend on the BLAS
threading at that level: they were computed with NumPy's bundled OpenBLAS at its default threading (8 threads); with
one BLAS thread three of the four results differ beyond 1e-9, while every state, class and claim status, `CLAIMS.md`
and the figures stay the same ([VALIDATION.md](signature-atlas/VALIDATION.md) §2). Verify with `OMP_NUM_THREADS` and
`OPENBLAS_NUM_THREADS` unset.

### What needs the raw runs

| Command | In a clone (no raw runs) | With `signatures/runs` |
|---|---|---|
| `python -m eco_library audit`, `python -m eco_signatures check` | complete | the same |
| `python -m eco_atlas audit` | the committed outputs checked as above, figure 9 not redrawn; `RAW_INPUTS_NOT_VERIFIED` | also re-hashes the 323 recorded raw-run files and redraws figure 9; `RAW_INPUTS_VERIFIED` |
| `python -m pytest` | every published test but five, which skip and name the raw runs they lack | every published test |
| `python -m eco_signatures runs`, `python -m eco_atlas check` | report the raw runs missing (exit status 1) | each raw-run file's state; each result's identity and recorded inputs |
| `python -m eco_signatures analyse`, `controls`, `all`, `verify`; `python -m eco_atlas atlas`, `figures`, `all`, `verify`, `compare` | refuse and write nothing | regenerate and compare (`verify`, and writing the published folders: only with the recorded runs) |
| `python -m eco_distinguish check` | inputs, code, every stored nominal value, the derived findings and the figures; the uncertainty records and source controls are reported SKIPPED | with `--raw` also recomputes a sample of uncertainty records and every source-control value |
| `python -m eco_distinguish run` | refuses (the uncertainties need the control runs); `--allow-incomplete --out <file>` writes a REFINEMENT_ONLY result elsewhere | recomputes `distinguishability/results` (~20 min with 7 workers) |
| `python -m eco_distinguish cstar-record`, `cstar-pair` | `cstar-record` makes the E0 record at C* (with `--target 2.0005`, `2.02` or `2.05`, at the GS point matched to that WH entry) with the library's own code and its own raw runs in `distinguishability/runs/` (not tracked); `cstar-pair` refuses without those runs | `cstar-record --rebuild` validates the record's steps on GS 0.47; `cstar-pair` recomputes `distinguishability/results/cstar_pair.json` (`cstar_pair-wh<target>.json` with `--target`) |
| `python -m eco_distinguish dominance` | refuses: its validation needs block B1's archives in `signatures/runs/E0-B1` | validates the record steps on block B1's WH 2.0005, makes the E0 records of WH at seven throats between the sampled ones with their own raw runs in `distinguishability/runs/dominance/` (not tracked), and recomputes `distinguishability/results/dominance.json` |

## References

The papers the models are based on are listed, with links, in [`references/README.md`](references/README.md).
