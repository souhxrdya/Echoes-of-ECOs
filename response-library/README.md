# Response library

The responses of the four ECO models, computed from the frozen equations of [stage 1](../baseline)
and checked until every number has a stated, controlled error. For each model there are four parameter
points spanning a declared domain; each entry is the axial l = 2 response to one fixed experiment (a
Gaussian pulse of width 4 M from r* = 55 M, observed at r* = 95 M for 520 M), computed at three
resolutions together with a matched black-hole reference.

**Correction (2026-12-18).** The wormhole's throat condition was replaced. The library first used the coefficient
printed by Yang, Xia and Miao (2025), +2(r0 − M)/r0²; the perturbed Israel conditions of a perfect-fluid shell give
Λ = −2(r0 − 2M)/r0² ([docs/JUNCTION.md](docs/JUNCTION.md)). The four WH entries, their modes and reflection
coefficients, and every check that uses them were recomputed, and the whole library was regenerated with the
corrected code on another computer than the earlier results. The other twelve entries keep every state; their
signals agree with the earlier ones to 3e-14 of their size, and only quantities that are themselves differences at
the floating-point floor differ by more ([docs/VALIDATION.md](docs/VALIDATION.md), section 8). The earlier results
are kept for comparison in `results/historical/` and at the Git tag `wh-junction-yxm-historical`.

## Start here

* **[walkthrough.ipynb](walkthrough.ipynb)**: a guided tour with the code, the numbers and the figures:
  how one entry is computed and checked, the whole library as a table and as figures, the reflection
  coefficients and modes, and one result file opened up. It opens on GitHub with all outputs.
* [docs/RESULTS.md](docs/RESULTS.md): the results and what can and cannot be concluded from them.
* [docs/METHOD.md](docs/METHOD.md): the equations, the computation and the acceptance rule.
* [docs/VALIDATION.md](docs/VALIDATION.md): every check and its outcome.
* [docs/JUNCTION.md](docs/JUNCTION.md): the wormhole's throat condition: model, assumptions, derivation from the
  Israel conditions, validation, and what the correction changed.

## Results

| Model | Parameter | State | Error budget / size (late, full) | Independent check | Modes |
|---|---|---|---|---|---|
| GS | M/a = 0.4 | accepted | 5e-05, 6e-05 | pass, 0.85 of budget | 1 verified |
| GS | M/a = 0.44 | accepted | 8e-05, 7e-05 | pass, 0.83 of budget | 1 verified |
| GS | M/a = 0.47 | accepted | 1e-04, 8e-05 | pass, 0.82 of budget | 1 verified |
| GS | M/a = 0.49 | accepted | 2e-04, 1e-04 | pass, 0.81 of budget | 1 verified |
| WH | r0/M = 2.0005 | accepted | 8e-08, 2e-07 | pass, 0.33 of budget | 3 verified, 1 unquantified |
| WH | r0/M = 2.005 | accepted | 8e-08, 2e-07 | pass, 0.30 of budget | 4 verified |
| WH | r0/M = 2.02 | accepted | 7e-08, 2e-07 | pass, 0.26 of budget | 4 verified |
| WH | r0/M = 2.05 | accepted | 1e-07, 2e-07 | pass, 0.56 of budget | 4 verified |
| BS | σ_c = 0.18 | accepted | 5e-08, 3e-07 | none (gap) | withdrawn |
| BS | σ_c = 0.22 | accepted | 5e-08, 5e-07 | none (gap) | withdrawn |
| BS | σ_c = 0.25 | accepted | 5e-08, 7e-07 | none (gap) | withdrawn |
| BS | σ_c = 0.270963 | **inconclusive** | 5e-08, 8e-07 | none (gap) | withdrawn |
| QH | E_Pl M = 10^6 | **inconclusive** | 2e-04, 2e-04 | fails by design, 5.2%; same kernel: pass, 0.023% | none |
| QH | E_Pl M = 10^8 | accepted | 4e-06, 4e-06 | pass, 0.053%; same kernel: pass, 0.0082% | none |
| QH | E_Pl M = 10^10 | accepted | 3e-06, 4e-06 | pass, 0.0083%; same kernel: pass, 0.0082% | none |
| QH | E_Pl M = 10^12 | accepted | 3e-06, 4e-06 | pass, 0.0082%; same kernel: pass, 0.0082% | none |

14 entries are accepted and 2 are inconclusive; their reasons are in [docs/RESULTS.md](docs/RESULTS.md).
The error budget column is the numerical error of the observable (the BH-subtracted residual; for QH
the reflected correction) divided by its size, in the late and full windows; an entry needs at most
0.1. GS and WH have their own complex modes (`verified`: their spread under changed numerical settings is
measured); at WH 2.0005 the variants of the longest-lived pole agree to roundoff, so its spread is not quantified.
The boson-star poles of the baseline turned out to be artefacts of the matching and are withdrawn; the
quantum-horizon prescription has no modes. The QH independent check has two tests. The original one compares the
production response with a causal wall solver; at 10^6 it fails by design, because the production kernel keeps the
leading edge of the prescription's pole, which the causal wall omits. The like-for-like test gives both methods the
same kernel and passes at all four points; the 10^6 entry stays inconclusive, as the record of the original test
([docs/VALIDATION.md](docs/VALIDATION.md), section 6).

## Use it

From this folder, with Python 3.10 or 3.11:

```
pip install -r requirements.txt
python -m eco_library audit          # a few seconds: checks every committed result against its evidence
jupyter notebook walkthrough.ipynb   # the guided tour
python -m pytest tests -q            # the test suite (about two minutes)
```

To recompute the whole library from the frozen equations and compare it with the committed results:

```
python -m eco_library reproduce --workers 4
python -m eco_library compare
```

With 4 workers it took 2.0 hours on the computer that produced the committed results (8 logical processors, shared
with other runs at the time). `reproduce` can be stopped at any time and continues where it stopped when run again
(`--budget SECONDS` stops it after a given time). Everything it writes goes to `runs/`, which Git ignores. `compare`
passes when every number and array agrees with `results/` to 1e-12 relative. A reproduction on the computer that
produced the committed results agrees with them exactly; on another computer the quantities at the floating-point
floor (differences between nearly equal runs, delay uncertainties) differ by more, and `compare` lists them
([docs/VALIDATION.md](docs/VALIDATION.md), section 8).

## Folder contents

| Path | Content |
|---|---|
| `walkthrough.ipynb` | the guided tour |
| `results/catalogue.json` | all 16 entries: state, convergence, error budgets, controls, independent checks, modes, reflection summary, reasons |
| `results/entries/` | one HDF5 file per entry: ECO and BH signals at three resolutions, residual, reflection coefficients and delays, modes, with checksums |
| `results/entries-index.json` | index of the entry files |
| `results/checks/` | the supporting studies (robustness, QH and BS studies, transfer review, record lengths, the throat derivation and its validation) |
| `results/historical/` | earlier results kept for comparison: the library with the printed throat coefficient, and the first QH 10^6 study |
| `results/figures/` | the walkthrough's figures as PNG files |
| `eco_library/` | the code (`python -m eco_library` lists the commands) |
| `scripts/` | scripts the runs import, and the supporting studies in `scripts/studies/` |
| `tests/` | the test suite |
| `docs/` | method, results, validation, and the wormhole's throat condition |
| `requirements.txt` | the package versions used |

## Scope

Linear, nonrotating, axial perturbations, one experiment. The boson-star perturbation is a test field
on a fixed background, and the quantum horizon is a reflection prescription, not a spacetime. Echo
classification, distinguishability and detectability are later stages of the project.
