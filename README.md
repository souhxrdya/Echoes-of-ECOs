# Echoes of ECOs

Gravitational-wave signatures of exotic compact objects (ECOs). The aim is not only to produce
waveforms that differ from a black hole's, but to find which physical properties of an ECO produce
observable differences, whether those differences are robust, and whether they can tell one ECO model
from another in realistic gravitational-wave observations.

## Models

| | Model | Description |
|---|---|---|
| BH | Black hole | Schwarzschild; the reference every ECO is compared with |
| GS | Gravastar | thin shell with a de Sitter interior and a Schwarzschild exterior |
| WH | Wormhole | two Schwarzschild exteriors joined at a thin-shell throat |
| BS | Boson star | mini boson star (a self-gravitating scalar field); axial test-field perturbation on the star |
| QH | Quantum horizon | Schwarzschild with a phenomenological, frequency-dependent reflection near the horizon |

Throughout: linear, nonrotating, axial (odd-parity) l = 2 perturbations, G = c = M = 1.

## Stages

| Stage | Folder | Content | Status |
|---|---|---|---|
| 1 | [`baseline`](baseline) | the equations of all models implemented and validated in one notebook | done |
| 2 | [`response-library`](response-library) | converged, independently checked responses of each model at four parameter points | done |
| 3 | [`signatures`](signatures) | ECO–BH differences in ringdown, echoes, spectra, phase and group delay | first version (E0 only) |
| 4 | [`signature-atlas`](signature-atlas) | model-by-model atlas of which features are generic and which are model specific | first version (E0 only; open items in its HANDOFF) |
| 5 | [`distinguishability`](distinguishability) | degeneracies: noise-weighted mismatches between the BH and the ECOs and among ECOs | planned |
| 6 | [`observability`](observability) | whether the differences are measurable with real detector noise | planned |
| 7 | [`injection-recovery`](injection-recovery) | synthetic signals in detector noise, analysed under BH and ECO hypotheses | planned |
| 8 | [`extensions`](extensions) | rotation, tides and binary systems | later |

Each stage folder is self-contained: its README explains what it does, what it found and how to
reproduce it, and it holds its own code, tests, documents and results.

## Where to start

The current research result is the signature atlas: [`signature-atlas/README.md`](signature-atlas/README.md) states
the question, the experiment, the findings, the open questions and the reading order;
[`signature-atlas/walkthrough.ipynb`](signature-atlas/walkthrough.ipynb) gives a short read-only tour of the committed
results; and [`signature-atlas/NARRATIVE.md`](signature-atlas/NARRATIVE.md) explains the mechanisms. For the inputs it is built on:

1. [`baseline/README.md`](baseline/README.md): what the validated notebook computes and how to view or run it.
2. [`response-library/walkthrough.ipynb`](response-library/walkthrough.ipynb): a guided tour of the
   response library with its code and figures; it opens on GitHub without running anything.
3. [`response-library/README.md`](response-library/README.md): the results, and the commands that
   check and reproduce them.

```
git clone https://github.com/souhxrdya/Echoes-of-ECOs.git
cd Echoes-of-ECOs/response-library
pip install -r requirements.txt
python -m eco_library audit        # checks the committed results in a few seconds
jupyter notebook walkthrough.ipynb
```

Python 3.10 or 3.11 is assumed.

## References

The papers the models are based on are listed, with links, in [`references/README.md`](references/README.md).
