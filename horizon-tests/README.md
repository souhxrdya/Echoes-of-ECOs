# What does an orbiting body notice when the horizon is missing?

A black hole swallows energy from the waves of a small body that orbits it, and it has no static tide. Gravastars, wormholes and other bodies whose surface lies just outside the place of the horizon reflect the waves and have a small static tide. Both facts are used in the literature to search for such objects.
This folder applies the tools of the star studies (`close-encounter/` to `conversion-rate/`) to them: one causal function for everything the outside can learn, resonances as single oscillators, limits from passivity, solutions in time as an independent check.

Main results. An object of this kind is a hole that replays, after a fixed delay, what it has swallowed. On average over frequency it takes as much energy from the orbit as a hole, even if it reflects perfectly, but in packets: the orbit jumps ahead at each resonance and loses nothing extra in between. An inspiral passes only a few resonances, so that a fitted strength of the heating can come out anywhere between -22 and +17 times that of a hole.
A rotating object can stop the orbit at a resonance for good. The static tide is the sum of the replayed heating, k = -(32/15) M/(delay of the echo); it needs a surface without friction and turns into extra heat at low frequency otherwise, k = (16/15) iω/(16πη - iωL). A static tide sets a smallest echo.
Of the gravastars and wormholes in `response-library/` only the wormhole with r₀ = 2.0005 M has such a jump in the band of a circular inspiral. A quantum horizon of natural size passes many broad resonances and looks almost like a hole.
A prediction for three new objects from their static tide alone (one wave, axial with l = 2, m = 1), committed beforehand, was right in every run on whether the orbit passes or is caught; the first check of it broke down for numerical reasons and is documented.

Start with [RESULTS.md](RESULTS.md). [DERIVATION.md](DERIVATION.md) has the theory, [LITERATURE.md](LITERATURE.md) the comparison with published work.

The work starts from commit `b57759b` (`conversion-rate/`). It uses the wave solver of `close-encounter/`. Nothing outside this folder was changed.

## Contents

| Path | What it is |
|---|---|
| `circular.py` | loss of a circular orbit around any object with a surface near the horizon, by the work done on the body and by the fluxes |
| `surfaces.py` | reflection K(ω) of walls, gravastars, wormholes, thermal surfaces; static tides in closed form |
| `lines.py` | the resonances as single oscillators, and an inspiral that passes them |
| `field.py` | the wave equation with an orbiting body, solved in time, with reaction on the orbit; uses none of the above |
| `kerr.py` | circular orbits in the equatorial plane of a rotating hole |
| `heating.py`, `tides.py`, `foresee.py`, `inspiral.py` | the studies, see the table |
| `store.py`, `plots.py` | paths and storage; the figures, from stored results only |
| `results/`, `figures/`, `tests/` | all numbers as JSON; six figures; tests |

| Result | Command | Content |
|---|---|---|
| `heating_balance.json` | `heating.py balance` | the formula for the loss against the energy fluxes, 480 cases |
| `heating_average.json` | `heating.py average` | averages over frequency against the limit |
| `heating_sweeps.json`, `heating_stairs.json` | `heating.py sweeps`, `stairs` | bodies that spiral inwards, solved in time, against the sum over resonances |
| `heating_passage.json` | `heating.py passage` | passage of one resonance with reaction of the orbit; threshold for capture |
| `tides_depth.json` | `tides.py depth` | static tide against depth for three families, l = 2 to 4; the shell at rest or not |
| `tides_friction.json` | `tides.py friction` | the slow tide with friction in the shell |
| `tides_range.json`, `tides_switch.json` | `tides.py range`, `switch` | Love number against frequency; a tide that is switched on, in time |
| `tides_budget.json` | `tides.py budget` | depth = delay + storage + loss; smallest echo for a given static tide |
| `tides_thermal.json` | `tides.py thermal` | the thermal surface against the smallest delay that causality allows |
| `inspiral_depth.json`, `inspiral_reflectivity.json` | `inspiral.py depth`, `reflectivity` | phase of inspirals against depth and reflectivity, with a fitted heating |
| `inspiral_limit.json` | `inspiral.py limit` | surfaces that can hold the energy of the inspiral: number and size of the jumps |
| `inspiral_rotating.json`, `inspiral_caught.json` | `inspiral.py rotating`, `caught` | rotating objects: the window in which an orbit is caught; examples |
| `inspiral_library.json` | `inspiral.py library` | the objects of `response-library/`: resonances, shell of the gravastar, inspirals into quantum horizons; published modes of gravastars |
| `foresee_prediction.json` | `foresee.py predict` | the prediction, committed before the check |
| `foresee_outcome_first.json` | (code of `e0a358f`) | the first check, which broke down |
| `foresee_loop.json`, `foresee_trial.json` | `foresee.py loop`, `trial` | why it broke down; two remedies, tried on another object |
| `foresee_outcome.json` | `foresee.py verify` | the second check |

## Running it

Used here: Python 3.11.9, numpy 1.26.4, scipy 1.15.3, numba 0.62.1, matplotlib 3.10.3 (figures only), Windows 11 with four cores. Run everything from this folder; `close-encounter/` and the folders it uses have to be next to it.
The two test modules take less than a minute each. `reproduce.sh` took 7 to 9 minutes in a fresh clone and gave every stored number and figure again; it runs two independent halves at the same time with two processes each (the variable WORKERS sets another number). It writes over `results/` and `figures/`, so run it in a copy of the repository. `foresee_prediction.json` and `foresee_outcome_first.json` are records of the commit `e0a358f`; no script writes over them.

```
python -m unittest tests.test_surface
python -m unittest tests.test_orbit
sh reproduce.sh
```
