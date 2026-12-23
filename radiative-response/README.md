# Radiative response

Does the gravitational radiation of a disturbed compact object contain its static tidal response and its absorption, and when can they be read from it? Axial waves on a non-rotating background,
from the initial slice to future null infinity, for black holes, gravastars, wormholes and partly reflecting surfaces.

Start with [RESULTS.md](RESULTS.md). [DERIVATION.md](DERIVATION.md) has the theory, [PROTOCOL.md](PROTOCOL.md) the rules, the frozen predictions and every deviation, [LITERATURE.md](LITERATURE.md) the
comparison with published work.

The work starts from commit `cc878e1` and continues investigation C of `boundary-tests/`. It reads one result file of that folder for comparison and changes nothing outside this one.

## Contents

| Path | What it is |
|---|---|
| `radiation/exact.py` | frequency domain with arbitrary precision: static and outgoing solutions, response of each object, radiation field |
| `radiation/evolve.py` | time domain: spectral elements on slices that reach future null infinity |
| `radiation/moments.py` | the universal part: tail, truncated moments, how (q0, q1) are read from a record |
| `radiation/measure.py`, `cases.py` | uncertainties and verdicts; objects, pulses, predictions |
| `study.py`, `checks.py`, `plots.py` | evolutions and comparisons; high-precision tests of the theory; figures |
| `results/`, `figures/`, `tests/` | all numbers as JSON; six figures; 22 tests |

| Result | Command | Content |
|---|---|---|
| `predictions*.json` | `study.py freeze`, `freeze_second`, `freeze_third` | predictions from static solutions, committed before the evolutions. Do not run these again |
| `development.json` | `develop` | cases used to choose the method |
| `withheld*.json` | `withheld`, `withheld_more`, `withheld_second`, `withheld_third` | measured against predicted, with verdicts |
| `tails.json`, `curves.json` | `tails`, `curves` | late field; records of growing length, convergence |
| `extraction.json` | `extraction` | second moment of records taken at a finite distance |
| `transfer.json`, `recovery.json` | `transfer`, `recover` | what can be read without knowing the pulse |
| `budget.json` | `budget` | size of the moments and of the low-frequency part |
| `audit.json`, `old_cut.json` | `audit`, `old_cut` | three cases of `boundary-tests` with this independent code; accuracy of the integral along the branch cut used there |
| `checks.json` | `checks.py` | tests of the low-frequency statements, absorption at real frequency, and the size of errors that would imitate an object |

## Running it

Used here: Python 3.11.9, numpy 1.26.4, scipy 1.15.3, mpmath 1.3.0, matplotlib 3.10.3 (figures only), Windows 11 with four cores. Run everything from this folder. The tests take less than a minute, `reproduce.sh` about 25 minutes.

```
python -m unittest tests.test_solutions
python -m unittest tests.test_evolution
python -m unittest tests.test_moments
python study.py show withheld
python study.py tally
sh reproduce.sh
```

Checked in a clean clone on the same machine: at commit 096de06 `reproduce.sh` gave all 14 computed result files and the six figures again, identical byte for byte; at b65460a the same holds for `extraction.json`, `old_cut.json`,
`checks.json` and the figures. The three prediction files are not computed again. Other versions or processors may change the last digits.
