# Close encounter

How much does the gravitational wave of a small body that passes a compact object change if the object has no horizon, and what does the static tidal response have to do with it? Axial and polar waves
of unbound orbits around non-rotating black holes, gravastars, uniform stars and wormholes (axial) and reflecting surfaces, up to future null infinity. Main result: a stiff object that does not absorb
changes the wave like a reflecting sphere whose radius is fixed by its static response.

Start with [RESULTS.md](RESULTS.md). [DERIVATION.md](DERIVATION.md) has the theory, [PROTOCOL.md](PROTOCOL.md) the rules, the frozen predictions and every deviation, [LITERATURE.md](LITERATURE.md) the
comparison with published work.

The work starts from commit `6da43e5` and answers the question named as next step in `radiative-response/`: does the effect found there for pulses reach the per cent level in an encounter? It imports
slices, elements, static solutions and the measuring rules of that folder and changes nothing outside this one.

## Contents

| Path | What it is |
|---|---|
| `encounter/radial.py` | static and outgoing solutions of the hole at real frequency, axial and polar |
| `encounter/objects.py` | response of each object; polar waves of a gravastar with a vibrating shell |
| `encounter/orbit.py` | geodesics and the source of the body, bound and unbound orbits |
| `encounter/sphere.py` | the sphere with the static response of an object, and the norms that measure how good it is |
| `encounter/evolve.py` | time domain: the moving body on slices that reach future null infinity |
| `study.py`, `encounters.py`, `sphere.py`, `checks.py`, `plots.py` | predictions and evolutions; size of the change; the equivalent sphere and its predictions; comparison with published numbers and tests of the theory; figures |
| `results/`, `figures/`, `tests/` | all numbers as JSON; five figures; 24 tests |

| Result | Command | Content |
|---|---|---|
| `predictions.json` | `study.py freeze` | predictions from static solutions and integrals over the orbit, committed before the evolutions. Do not run this again |
| `development_*.json` | `study.py develop` | cases used to set up the method |
| `withheld_*.json` | `study.py withheld axial`, `polar` | measured against predicted, with verdicts |
| `encounters.json`, `encounters_l3.json` | `encounters.py table`, `octupole` | size of the change for eight orbits and six objects, l = 2; two orbits, l = 3 |
| `refit.json` | `encounters.py refit` | full fits with another mass, clock and orbit, four cases |
| `waveforms.json` | `encounters.py waveforms` | waves of one encounter |
| `sphere_scan.json` | `sphere.py scan` | object against the sphere with one and with two of its static numbers, 29 objects on six orbits: the cases with which the law was found |
| `sphere_predictions.json` | `sphere.py freeze` | predictions for other objects and orbits, committed before their waves were computed. Do not run this again |
| `sphere_withheld.json` | `sphere.py withheld` | the waves compared with these predictions, with verdicts |
| `sphere_sizes.json`, `sphere_same.json` | `sphere.py sizes`, `same` | size of the change for spheres of five radii; waves of different objects with one static response |
| `sphere_evolved.json` | `sphere.py evolved` | four objects and their spheres in the time domain, among them the two cases in which the predictions failed |
| `checks.json` | `checks.py <name>` | `solver`, `bound`, `parabola`, `hyperbola`, `star`, `love`, `distant`, `scattering`: against other codes and published numbers. `rigid`: what the static response does not decide. `low`: net tidal kick. `shell`, `growth`, `vibration`: polar waves of the gravastar. `late`: error of the reading rule |

## Running it

Used here: Python 3.11.9, numpy 1.26.4, scipy 1.15.3, mpmath 1.3.0, matplotlib 3.10.3 (figures only), Windows 11 with four cores. Run everything from this folder. The tests take about two minutes,
`reproduce.sh` up to two hours; the commands of `study.py` and `checks.py` can run at the same time as those of `encounters.py` and `sphere.py`, which halves this.

Checked in a fresh clone from which all computed files had been removed: every result file and every figure came out identical byte for byte (all parts at commit `b1ddc6c`, the parts of `sphere.py`
again at commit `dd77254`).

```
python -m unittest tests.test_waves
python -m unittest tests.test_encounters
python -m unittest tests.test_sphere
sh reproduce.sh
```
