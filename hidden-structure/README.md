# What the gravitational field hides about the interior

Can two compact stars have the same mass and the same static tidal responses and still behave differently, and which measurement tells them apart? Fluid stars with and without a density jump, without rotation, in linear order. Main result: static tides of all
multipoles depend on the equilibrium of a star only, not on how its matter reacts when it is displaced. The reaction decides whether one strong resonance or two carry the static response. Pairs of stars with equal mass and equal responses for l = 2, 3 and 4, one with a single
resonance and one with two, exist also with nuclear crust and envelope and with matter that carries two solar masses. The equilibrium still fixes the centre and the spread of the resonances and the sum of their damping rates, so that a resonance that is damped too slowly
reveals a hidden partner. Encounter waves of such a pair agree until the two resonances get out of step. From the mass and two static responses follow a least radius and a least value of every higher response, for any matter whose density does not rise outwards and, in general relativity, whose most dilute layers meet a mild condition.

Start with [RESULTS.md](RESULTS.md). [DERIVATION.md](DERIVATION.md) has the theory, [LITERATURE.md](LITERATURE.md) the comparison with published work.

The work starts from commit `d41bc94` (`interior-response/`) and from a pair of stars found in its review. It imports the equations of state, the solver and the encounter waves of the earlier folders. Outside this folder only the choice of the main mode in `interior-response/` was corrected (commit `f3a128c`),
which changes none of its stored frequencies.

## Contents

| Path | What it is |
|---|---|
| `fluid.py` | response of a star whose equilibrium and whose reaction to a disturbance are separate inputs: frozen sound speed, slow, rapid or finite conversion at density jumps; levels, outgoing modes and the parts of the static response they carry |
| `shoot.py` | the same by a second method, independent of the first |
| `bodies.py`, `multipoles.py` | the three matched pairs and the search for them; static responses of many multipoles from one equation |
| `scale.py`, `radial.py`, `second.py`, `crossing.py`, `families.py`, `laws.py`, `damping.py`, `newton.py`, `bounds.py`, `audit.py`, `neighbours.py`, `foresee.py`, `passage.py`, `inspiral.py` | the studies, see the table |
| `plots.py` | the figures, from stored results only |
| `results/`, `figures/`, `tests/` | all numbers as JSON; thirteen figures; tests |

| Result | Command | Content |
|---|---|---|
| `scale.json` | `scale.py` | the pairs at 1.4 solar masses in physical units, static responses from a second equation, moments of inertia, density profiles, heaviest stars |
| `shoot.json` | `shoot.py` | response of eight stars against the second method, l = 2 and 3 |
| `radial.json` | `radial.py` | radial stability of the pairs and of a sequence with a phase transition, slow and rapid conversion; extrema of the mass; search for growing modes with l = 2 and 3 |
| `second.json` | `second.py` | the second resonance of the pairs from the first one |
| `crossing_core.json`, `crossing_published.json` | `crossing.py core`, `published` | exchange of strength between the two resonances; the same for published sequences of hybrid stars |
| `crossing_hybrids.json`, `crossing_heavy.json`, `crossing_limit.json` | `crossing.py hybrids`, `heavy`, `limit` | how often and how strongly hybrid stars split: random samples, samples that carry two solar masses, largest split found at given mass |
| `crossing_needed.json` | `crossing.py needed` | the density jump that a strong split needs, against the one that interrupts the sequence of masses |
| `families_toy.json`, `families_directions.json` | `families.py toy`, `directions` | continuous families with equal B_2, B_3, B_4; what static responses do not see |
| `laws_moments.json`, `laws_window.json` | `laws.py moments`, `window` | what does not depend on the reaction of the matter |
| `laws_rate.json`, `laws_layer.json` | `laws.py rate`, `layer` | resonances against the conversion time; a density jump as the limit of a thin layer |
| `damping.json` | `damping.py` | the sum over the damping of all resonances |
| `newton_*.json` | `newton.py moments`, `radii`, `centre`, `split`, `elastic` | Newtonian bodies: closed forms, one equation per effective radius, the excess mass that a multipole sees and the bounds from two multipoles, range of the mean frequency at given static responses, the two modes of two uniform layers, solid spheres and shells |
| `bounds_*.json` | `bounds.py surface`, `radius`, `third`, `fourth`, `slopes`, `masses`, `rising`, `inwards`, `reach`, `gravastars` | large multipoles, bounds on radius and further multipoles, the test for a fluid at rest, how deep a static tide can see, the condition of the bounds from two multipoles in general relativity, where it holds, and how close stars come to them, gravastars |
| `audit_stars.json`, `audit_relation.json` | `audit.py stars`, `relation` | the 189 stars of `interior-response/` again: strongest resonance, and what B_2 and B_3 predict |
| `neighbours.json` | `neighbours.py` | weak modes next to a strong one in published data |
| `foresee_prediction.json` | `foresee.py predict` | predictions for ten new stars, committed before the check |
| `foresee_check.json` | `foresee.py check` | their outcome, and what remains with the star's own mean and sum (no prediction) |
| `passage.json`, `passage_curves_*.json`, `passage_fit.json` | `passage.py waves`, `compare`, `fit` | encounters with the pairs; best imitation of a star with two lines by one with a single line |
| `inspiral.json` | `inspiral.py` | phase of an inspiral: tides in the pairs below the resonances; shift by the mode of a density jump from the complete star, with the gravitational field held fixed, from the damping time; 45 published stars again |

## Running it

Used here: Python 3.11.9, numpy 1.26.4, scipy 1.15.3, sympy 1.13.3 (identities), matplotlib 3.10.3 (figures only), Windows 11 with four cores. Run everything from this folder; the folders `boundary-tests/`, `radiative-response/`, `close-encounter/` and `interior-response/` have to be next to it. The two test modules take about 20
seconds each, `reproduce.sh` about two hours with three processes (the variable WORKERS sets another number). It writes over `results/` and `figures/`, so run it in a copy of the repository. `foresee_prediction.json` is a record of the commit `8ac93ff`; no script writes over it.

```
python -m unittest tests.test_pairs
python -m unittest tests.test_theory
sh reproduce.sh
```
