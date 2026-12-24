# What an encounter can learn about the interior

How much must be known about the inside of a compact object to predict the wave of a small body that passes it, and what does the wave then say about the inside? Fluid stars with realistic matter, stars with a
phase transition and gravastars, without rotation, in linear order. Main result: for polar waves of one multipole a neutron star is, over the band of an encounter, one strong oscillator in front of the response
that its space-time has without any motion of matter. The static tidal response, the frequency of the f mode and M/R fix the oscillator; its damping follows from them. Whatever shares these numbers gives
practically the same wave, also an object of another kind. What they miss are weakly coupled oscillations: p modes, which only fast encounters strike, and that of a phase transition. The error from these can be
stated in advance if the modes are known, but no finite set of numbers can exclude further ones. The static responses of two multipoles, with the mass, can show that a body is not a fluid star, whatever
equation of state that star might have; those of all multipoles determine a fluid star completely.

Start with [RESULTS.md](RESULTS.md). [DERIVATION.md](DERIVATION.md) has the theory, [LITERATURE.md](LITERATURE.md) the comparison with published work.

The work starts from commit `2b728c6` (`close-encounter/`), whose question it continues: why does a sphere with the static response of a stiff object act like the object, and what replaces it for objects that yield? It
imports the solutions of the hole, the orbits and the evolutions of that folder and changes nothing outside this one.

## Contents

| Path | What it is |
|---|---|
| `interior/matter.py` | equations of state (polytropes, uniform and causal matter, quark matter, piecewise polytropes of Read et al., phase transitions) and the static star |
| `interior/star.py` | polar and axial perturbations of a star by collocation; response at the surface, its levels and their strengths |
| `interior/waves.py` | waves of an encounter for any response, models that know one level, modes, closed damping formula |
| `stars.py`, `ladder.py`, `radii.py`, `order.py`, `transition.py`, `limits.py`, `whirl.py`, `withheld.py`, `in_time.py` | the studies, see the table |
| `plots.py` | the figures, from stored results only |
| `results/`, `figures/`, `tests/` | all numbers as JSON; six figures; 21 tests |

| Result | Command | Content |
|---|---|---|
| `benchmark.json` | `stars.py benchmark` | 18 stars against published Love numbers, slopes, frequencies and damping rates |
| `stars.json`, `stars_l3_l4.json` | `stars.py table`, `octupole` | response, levels and mode of 59 stars (l = 2) and 14 (l = 3, 4); damping and frequency that follow from static numbers |
| `reference.json` | `stars.py reference` | damping if the rest of the response is taken from the polytrope with the same M/R and static response |
| `closed.json` | `stars.py closed` | damping from the closed formulas; published modes of five stars of two other groups |
| `weak.json` | `stars.py weak` | polar minus axial response in first order against the formula |
| `stars_equal.json` | `stars.py equal` | modes of different stars with the same static response |
| `ladder_stars.json` | `ladder.py stars` | waves of 12 stars on eight orbits against models that know one to four numbers |
| `twins.json`, `octupole.json`, `curves.json` | `ladder.py twins`, `octupole`, `curves` | stars against gravastars with the same two numbers; the same for l = 3; the two responses |
| `equal.json` | `ladder.py equal` | waves of different stars with the same static response |
| `resolution.json` | `ladder.py resolution` | static response, f mode, first p mode and strengths of 21 stars with fewer and with more nodes |
| `radii_newton.json`, `radii.json` | `radii.py newton`, `bodies` | effective radii of the multipoles l = 2, 3, 4: random layered Newtonian bodies; relativistic stars and gravastars |
| `order.json` | `order.py` | one equation for the static fields of all multipoles: against the spectral code; closed form of the uniform star; every step of the proof of the order of the radii, on stars of many kinds, some with a density that rises outwards somewhere. `order.py algebra` derives the equations (needs sympy) |
| `two_layers.json`, `transition.json` | `transition.py benchmark`, `stars` | density jump against Newtonian theory; stars with a phase transition |
| `forecast.json`, `hidden_level.json`, `stable_wall.json`, `absorption.json` | `limits.py forecast`, `hidden`, `wall`, `absorption` | error of a one-level model foreseen; a further level that the static response and the f mode do not show; stable replacement of the loaded wall; absorption factor |
| `whirl_speeds.json`, `whirl_approach.json` | `whirl.py speeds`, `approach` | encounters close to capture |
| `withheld_prediction.json` | `withheld.py predict` | predictions for five other stars and four other orbits, committed before the exact calculation |
| `withheld_check.json`, `withheld_again.json` | `withheld.py check`, `again` | the exact calculation; the same stars once more with the reference polytrope (no prediction) |
| `withheld_prediction_2.json`, `withheld_check_2.json` | `withheld.py predict2`, `check2` | predictions for five further stars with allowed errors, committed before the exact calculation; its outcome |
| `withheld_why.json` | `withheld.py why` | the part of the p modes in the errors of the second set |
| `springs.json`, `in_time.json`, `surface_in_time.json`, `p_mode_in_time.json` | `in_time.py run`, `compare`, `surface`, `pmode` | the same in the time domain; the stable surface; amplitude of the p mode after a fast encounter |

## Running it

Used here: Python 3.11.9, numpy 1.26.4, scipy 1.15.3, mpmath 1.3.0, matplotlib 3.10.3 (figures only), sympy 1.13.3 (`order.py algebra` only), Windows 11 with four cores. Run everything from this folder. The two test modules take less than a minute each, `reproduce.sh` a little
less than an hour with three processes. It writes over `results/` and `figures/`, so run it in a copy of the repository. The two files of predictions are records of the commits `763eacd` and `f756a9a`; the scripts compare
with them and never write over them.

```
python -m unittest tests.test_response
python -m unittest tests.test_encounter
sh reproduce.sh
```
