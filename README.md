# Echoes of ECOs

Which features of the late-time gravitational-wave response of an exotic compact object (ECO) differ from those of a
Schwarzschild black hole, what produces them, and which are shared by several ECO families and which belong to one?
This repository answers that for one controlled numerical experiment: linear axial (odd-parity) l = 2 perturbations of
nonrotating objects, G = c = M = 1, a Gaussian pulse observed at a fixed radius, and four ECO families compared with the
black hole computed the same way. Later stages (planned) ask whether the differences are measurable in detector noise.

## Models

| | Model | Description |
|---|---|---|
| BH | Black hole | Schwarzschild; the reference every ECO is compared with |
| GS | Gravastar | thin shell with a de Sitter interior and a Schwarzschild exterior |
| WH | Wormhole | two Schwarzschild exteriors joined at a thin-shell throat |
| BS | Boson star | mini boson star (a self-gravitating scalar field); axial test-field perturbation on the star |
| QH | Quantum horizon | Schwarzschild with a phenomenological, frequency-dependent reflection near the horizon |

## Stages

Each stage reads the outputs of the stages before it and never writes into them; stages 1 and 2 are frozen.

| Stage | Folder | Content | Depends on | Status |
|---|---|---|---|---|
| 1 | [`baseline`](baseline) | the equations of all models implemented and validated in one notebook | — | done, frozen |
| 2 | [`response-library`](response-library) | converged, independently checked responses of each model at four parameter points | 1 | done, frozen |
| 3 | [`signatures`](signatures) | per-entry measurements: residual floors, late ringing, cavity poles, packets, classes; targeted source/observer controls and a long QH record | 2 (exports, library code read-only) and the raw runs in `signatures/runs` | first version (E0 only) |
| 4 | [`signature-atlas`](signature-atlas) | the atlas: 17 claims decided clause by clause, per-entry summary, figures | 3 (its results and the raw inputs they record) | first version (E0 only) |
| 5 | [`distinguishability`](distinguishability) | degeneracies: noise-weighted mismatches between the BH and the ECOs and among ECOs | | planned |
| 6 | [`observability`](observability) | whether the differences are measurable with real detector noise | | planned |
| 7 | [`injection-recovery`](injection-recovery) | synthetic signals in detector noise, analysed under BH and ECO hypotheses | | planned |
| 8 | [`extensions`](extensions) | rotation, tides and binary systems | | later |

Stage 3 is the Python package `eco_signatures` (`signatures/eco_signatures`) and stage 4 the package `eco_atlas`
(`signature-atlas/eco_atlas`); both import the frozen library's package `eco_library` read-only. The three are installed
together from the repository root (below).

**Scope.** Noise-free responses of nonrotating objects, axial l = 2, one source and observer (experiment E0) plus three
targeted controls, at three or four parameter points per family; nothing is claimed between the sampled points.
Numerical uncertainties are Richardson-type estimates from refinement, systematic controls, interpolation and method
variants, not rigorous bounds. There is no detector, noise or parameter estimation in stages 1–4, and no claim that a
family can be identified uniquely from a signal.

## Reading order

1. [`signature-atlas/README.md`](signature-atlas/README.md): the findings, the status of the 17 claims, the open
   questions and the figures. [`signature-atlas/walkthrough.ipynb`](signature-atlas/walkthrough.ipynb) tours the
   committed results without running anything.
2. [`signature-atlas/NARRATIVE.md`](signature-atlas/NARRATIVE.md): the mechanisms family by family and the literature;
   [`signature-atlas/CLAIMS.md`](signature-atlas/CLAIMS.md): every claim with its evidence basis and caveats.
3. [`signatures/README.md`](signatures/README.md): how each quantity is measured, its uncertainty terms and the
   stage-3 outputs.
4. [`response-library/README.md`](response-library/README.md) and its walkthrough: the inputs, and
   [`baseline/README.md`](baseline/README.md): the validated equations.

The review record of stages 3 and 4 (corrections, what survived review, the blockers of each undetermined claim) is
technical documentation: [`signature-atlas/docs/HANDOFF.md`](signature-atlas/docs/HANDOFF.md).

## Install

Python 3.10 or 3.11. From the repository root:

```
python -m pip install -e ".[test]"
```

This installs the pinned NumPy 1.26.4, SciPy 1.15.3, h5py 3.13.0, Matplotlib 3.10.3 and pytest 9.2.0 and the three
packages in editable mode (they find the repository's data relative to their own source files, so a non-editable
install is not supported). The `python -m eco_…` commands below then run from any folder; `python -m pytest` runs
from the repository root.

## Quick check (a fresh clone)

```
python -m eco_library audit          # the frozen library and its exported results are unchanged (seconds)
python -m eco_signatures check       # every library export read through the stage-3 adapter (seconds)
python -m pytest                     # the tests of stages 3 and 4 (from the repository root)
```

A clone does not contain the raw targeted runs of stage 3 (`signatures/runs`, about 370 MB, untracked). Without them
four tests skip, each naming the records it lacks: two read the re-run E0 control blocks (a floor check and the
recomputation of two stored entries) and two the long-QH records (the artefact-control check and a smoke test of
fig9); all other tests run. `python -m eco_atlas check` reports the stage-3 results that record raw runs
(`signatures.json`, `controls.json`, `qh_long_packets.json`) as unverifiable, and `python -m eco_atlas atlas`,
`figures`, `all` and `verify` refuse to rebuild rather than compute from unverified inputs. The committed results,
tables and figures can still be read, but a clone cannot run the full verification below until the runs are recreated
with the commands in [`signatures/README.md`](signatures/README.md) ("Raw runs", several CPU-hours).

## Full reproduction (needs `signatures/runs`)

```
python -m eco_signatures all --workers 8      # stage 3: the four results from the library and the raw runs (~17 min)
python -m eco_atlas all                       # stage 4: atlas, claim table and figures from the stage-3 results (~1 min)
python -m eco_signatures verify --workers 8   # stage 3 regenerated into a temporary folder and compared (~17 min)
python -m eco_atlas verify                    # stage 4 rebuilt into a temporary folder and compared (~1 min)
```

`python -m eco_atlas check` reports, for each stage-3 result, whether it comes from the current code and rules and whether
every raw input it records still re-hashes to its recorded SHA-256; `atlas`, `figures` and `all` refuse stale inputs.

## References

The papers the models are based on are listed, with links, in [`references/README.md`](references/README.md).
