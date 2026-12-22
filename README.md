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

| Stage | Folder | Content | Depends on | Status |
|---|---|---|---|---|
| 1 | [`baseline`](baseline) | the equations of all models implemented and validated in one notebook | — | done, frozen |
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

## Reading order

Read the stages in order, 1 to 5. Each stage takes its inputs from the ones before it, and each folder's README says
what it takes and what it adds.

1. **Stage 1, the equations.** [`baseline/README.md`](baseline/README.md): the five models, what was validated, and
   which stage-1 statements later stages withdrew or qualified. Then the notebook
   with its results, [`baseline/eco-waveform-final-executed.ipynb`](baseline/eco-waveform-final-executed.ipynb), and
   [`baseline/VALIDATION.md`](baseline/VALIDATION.md).
2. **Stage 2, the responses.** [`response-library/README.md`](response-library/README.md) and its
   [walkthrough](response-library/walkthrough.ipynb); then [METHOD](response-library/docs/METHOD.md),
   [RESULTS](response-library/docs/RESULTS.md), [VALIDATION](response-library/docs/VALIDATION.md) and, for the
   wormhole's throat condition, [JUNCTION](response-library/docs/JUNCTION.md).
3. **Stage 3, the measurements.** [`signatures/README.md`](signatures/README.md): how each quantity is measured, its
   uncertainty terms and the outputs. What the measurements show is stated in stage 4.
4. **Stage 4, the findings.** [`signature-atlas/README.md`](signature-atlas/README.md): the findings, the status of the
   17 claims, the open questions and the figures, with a [walkthrough](signature-atlas/walkthrough.ipynb) of the
   committed results. Then [NARRATIVE](signature-atlas/NARRATIVE.md) (the mechanisms family by family, and the
   literature), [CLAIMS](signature-atlas/CLAIMS.md) (every claim with its evidence basis and caveats) and
   [VALIDATION](signature-atlas/VALIDATION.md) (how the results were produced and checked, what a clone can check and
   what needs the raw runs, and what blocks each undetermined claim).
5. **Stage 5, the comparisons.** [`distinguishability/README.md`](distinguishability/README.md): which sampled responses
   resemble the BH or one another, under which assumptions, and which signatures separate them, with a
   [walkthrough](distinguishability/walkthrough.ipynb) of the figures. Then [RESULTS](distinguishability/RESULTS.md) and
   [METHOD](distinguishability/METHOD.md).

For the findings alone, read the READMEs of stages 4 and 5.

## Corrections

The first published version of this repository used a wrong throat condition for the wormhole. What was wrong, how the
results changed, which rules were changed after a result had been seen, and where that version is kept, is in
[`CORRECTIONS.md`](CORRECTIONS.md). The other pages describe the current version only.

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
`python -m pytest` runs from the repository root, and there it runs the tests of stages 3 and 4 only. Stages 2 and 5
have their own:

```
python -m pytest distinguishability/tests -q    # stage 5, from the repository root (about 3.5 minutes)
cd response-library
python -m pytest tests -q                       # stage 2, from its folder
```

Stage 5 publishes its final code, method, results, thirteen figures, read-only walkthrough and tests. Its published
outputs are verified by `python -m eco_distinguish check`. Raw simulations, scratch work and exploratory studies are
not included.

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
| `python -m pytest` | every published test of stages 3 and 4 but five, which skip and name the raw runs they lack | every published test |
| `python -m eco_signatures runs`, `python -m eco_atlas check` | report the raw runs missing (exit status 1) | each raw-run file's state; each result's identity and recorded inputs |
| `python -m eco_signatures analyse`, `controls`, `all`, `verify`; `python -m eco_atlas atlas`, `figures`, `all`, `verify`, `compare` | refuse and write nothing | regenerate and compare (`verify`, and writing the published folders: only with the recorded runs) |
| `python -m eco_distinguish check` | inputs, code, every stored nominal value, the derived findings and the figures; the uncertainty records and source controls are reported SKIPPED | with `--raw` also recomputes a sample of uncertainty records and every source-control value |
| `python -m eco_distinguish run` | refuses (the uncertainties need the control runs); `--allow-incomplete --out <file>` writes a REFINEMENT_ONLY result elsewhere | recomputes `distinguishability/results` (~20 min with 7 workers) |
| `python -m eco_distinguish cstar-record`, `cstar-pair` | `cstar-record` makes the E0 record at C* (with `--target 2.0005`, `2.02` or `2.05`, at the GS point matched to that WH entry) with the library's own code and its own raw runs in `distinguishability/runs/` (not tracked); `cstar-pair` refuses without those runs | `cstar-record --rebuild` validates the record's steps on GS 0.47; `cstar-pair` recomputes `distinguishability/results/cstar_pair.json` (`cstar_pair-wh<target>.json` with `--target`) |
| `python -m eco_distinguish dominance` | refuses: its validation needs block B1's archives in `signatures/runs/E0-B1` | validates the record steps on block B1's WH 2.0005, makes the E0 records of WH at seven throats between the sampled ones with their own raw runs in `distinguishability/runs/dominance/` (not tracked), and recomputes `distinguishability/results/dominance.json` |

## References

The papers the models are based on are listed, with links and what each is used for, in [`references/README.md`](references/README.md).
