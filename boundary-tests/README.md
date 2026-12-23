# Boundary tests

Three questions about compact objects without a horizon, asked with linear axial quadrupole waves:

- **A.** A gravastar shares one ringdown frequency with a black hole. Can the earlier signal tell them apart?
- **B.** Can the source hide the slow modes of a wormhole?
- **C.** Does the time-integrated difference between object and black hole contain the static response?

Start with [RESULTS.md](RESULTS.md). [THEORY.md](THEORY.md) has the proofs, [PROTOCOL.md](PROTOCOL.md) the rules and all later changes.

The work starts from commit `757c752a31475ac7a29dec24e3bb3f8434bbcb26` (corrected wormhole junction). It reads the response library and changes nothing outside this
folder. The numbers come from new solvers in `eco_boundary/`. The library's own solver and records serve as a cross-check.

## Contents

| Path | What it is |
|---|---|
| `eco_boundary/static.py`, `star.py` | static solutions, B and absorption of each object; diffuse star |
| `eco_boundary/frequency.py` | frequency-domain solver, frequencies with an independent count, amplitudes, reflection |
| `eco_boundary/evolve.py` | time evolution on a characteristic grid, also of the difference to the black hole itself |
| `eco_boundary/moments.py`, `fits.py` | time integrals and their errors; gain-and-delay fits |
| `eco_boundary/study_a.py`, `study_b.py`, `study_c.py`, `plots.py` | the three studies and the figures |
| `reproduce.sh` | every command in the right order |
| `results/` | all numbers as JSON; `inputs.json` has the hashes of the files read |
| `figures/`, `tests/` | six figures; 22 tests |
| `runs/` | part files and logs, not under version control |

## Running it

Python 3.11 with numpy 1.26, scipy 1.15, matplotlib, sympy, mpmath and h5py. Run everything from this folder.

Tests, under fifteen seconds each and independent of each other:

```
python -m unittest tests.test_static
python -m unittest tests.test_theory
python -m unittest tests.test_solvers
python -m unittest tests.test_moments
python -m unittest tests.test_studies
```

All results and figures again takes about 20 minutes with four processes. The script overwrites `results/`, so keep a copy to compare with:

```
cp -r results stored
sh reproduce.sh
python -m eco_boundary.compare stored
```

In a fresh clone every number came out identical, except the committed predictions and what is derived from them (up to 9e-9, see PROTOCOL.md, change 10).

A single step looks like `python -m eco_boundary.study_a demo`. `reproduce.sh` shows which steps come before it.
