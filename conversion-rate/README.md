# How fast does matter convert, and what does gravity know about it?

Where one phase of dense matter meets another, a disturbance pushes matter across the boundary, and it takes time to convert. Whether a star with such a density jump rings with two strong resonances or with one depends on this time, and no static measurement contains it.
This folder follows the conversion time from the physics of the boundary to the response of the star: slow tides, inspiral, ringing. Stars without rotation and without shear stress, linear tides, normal (not paired) matter.

Main results. A slow tide is nearly blind to the speed of every reaction: the density profile alone limits what friction by reactions can take, so tightly that the published limit from GW170817 excludes no bulk viscosity.
Boundaries at which flavour, lepton number or the number of quasi-particles changes convert slowly at every temperature up to 1e10 K; such stars ring with two lines. A published law for the speed of the boundary between nuclear and strange matter produces more heat than it has free energy;
with the correct condition weak vibrations see slow conversion, and the damping of r modes derived from it becomes too weak to matter. All lines at all speeds follow from one function of the star, which three numbers of the slowly converting star fix well; a prediction for six new stars, committed beforehand, came out right.
What gravity can tell about the speed is the damping of the boundary's own resonance beyond what it radiates.

Start with [RESULTS.md](RESULTS.md). [DERIVATION.md](DERIVATION.md) has the theory, [LITERATURE.md](LITERATURE.md) the comparison with published work.

The work starts from commit `952004f` (`hidden-structure/`) and uses its stars and its solver. Nothing outside this folder was changed.

## Contents

| Path | What it is |
|---|---|
| `reacting.py` | response of a relativistic star whose matter reacts at finite rates: viscosity, relaxation, finite conversion time at density jumps |
| `ritz.py` | Newtonian stars by a variational method that shares nothing with the relativistic solver |
| `flows.py` | inertia of circulating matter in general relativity by finite elements, without the solver |
| `tide.py`, `kinetics.py`, `front.py`, `ringing.py`, `layers.py`, `foresee.py` | the studies, see the table |
| `store.py` | paths, reading and writing of results |
| `plots.py` | the figures, from stored results only |
| `results/`, `figures/`, `tests/` | all numbers as JSON; seven figures; tests |

| Result | Command | Content |
|---|---|---|
| `tide_newton.json` | `tide.py newton` | Newtonian stars: the two flows, sum rule, half disc, limit for all friction up to a frequency |
| `tide_modes.json` | `tide.py modes` | relativity: what all buoyancy modes carry together |
| `tide_disc.json`, `tide_whole.json` | `tide.py disc`, `whole` | relativity: random laws of viscosity, relaxation and conversion against both limits |
| `tide_jump.json` | `tide.py jump` | a density jump with a finite conversion time against the formula with one pole |
| `tide_stars.json` | `tide.py stars` | 47 neutron stars: largest dissipative deformability, largest phase shift |
| `flows.json` | `flows.py` | 55 stars: what reactions have to work with, from the flows alone against the solver; loss by 75 given viscosities, the same way |
| `tide_viscosity.json` | `tide.py viscosity` | bulk viscosity from small to large against the published linear law |
| `tide_finite.json` | `tide.py finite` | Newtonian stars: how far the limit for one frequency carries |
| `kinetics_boundaries.json`, `kinetics_rates.json`, `kinetics_strong.json` | `kinetics.py boundaries`, `rates`, `strong` | boundaries of eight stars in physical units; conversion times against temperature; strong oscillations of a blocked boundary |
| `front_budget.json`, `front_swing.json` | `front.py budget`, `swing` | heat and free energy of steady fronts; oscillating fronts, solved in time |
| `front_weak.json`, `front_rmode.json` | `front.py weak`, `rmode` | the front in a star against amplitude and temperature; damping of r modes with the published and with the correct condition |
| `layers.json` | `layers.py` | two homogeneous layers in closed form; the relativistic solver in the limit of weak gravity; bodies with two boundaries against the exact form of the limit |
| `ringing_weights.json`, `ringing_paths.json`, `ringing_fates.json` | `ringing.py weights`, `paths`, `fates` | sensitivity of the lines; lines from slow to rapid conversion and their radiated part; eleven stars and two kinds of kinetics: which line survives and how broad it gets |
| `ringing_real.json`, `ringing_sweep.json` | `ringing.py real`, `sweep` | lines at the rates of `kinetics.py`; phase of an inspiral |
| `foresee_prediction.json` | `foresee.py predict` | prediction for six new stars, committed before the check |
| `foresee_outcome.json` | `foresee.py verify` | the outcome |

## Running it

Used here: Python 3.11.9, numpy 1.26.4, scipy 1.15.3, matplotlib 3.10.3 (figures only), Windows 11 with four cores. Run everything from this folder; `boundary-tests/`, `radiative-response/`, `close-encounter/`, `interior-response/` and `hidden-structure/` have to be next to it.
The two test modules take about 20 seconds each, `reproduce.sh` 15 to 40 minutes with three processes, depending on what else the computer does (the variable WORKERS sets another number). It writes over `results/` and `figures/`, so run it in a copy of the repository. `foresee_prediction.json` is a record of the commit `9087b72`; no script writes over it.

```
python -m unittest tests.test_tide
python -m unittest tests.test_boundary
sh reproduce.sh
```
