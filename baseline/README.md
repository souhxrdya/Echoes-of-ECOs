# Baseline: the validated equation code

`eco-waveform-final.ipynb` is the notebook that implements the equations of every model in this
project. It is frozen: later stages load its declarations directly from this file and check its SHA-256
(`527e95e8c35b2af3b07fde6668d8b4a9a400a3838e0d340d0d21148bae93a762`) before using it.

`eco_outputs_final/` holds the outputs of one run of the notebook (2026-12-22, on Windows with Python 3.11.9 and the
versions of `requirements.txt`, 42 minutes). Its tables are stored with LF line endings: the run wrote CRLF, only the line
endings were converted, and every table reads back identically. `corrections3_coverage.csv` is a text-only table of an
earlier release that the notebook does not write.

## What the notebook does

All models are linear, nonrotating, axial (odd-parity) l = 2 gravitational perturbations, with
G = c = M = 1 and time dependence e^{-iωt}.

| Model | What is implemented | Independent check inside the notebook |
|---|---|---|
| Black hole (BH) | Schwarzschild, Regge–Wheeler equation | quasinormal modes from Leaver's continued fraction |
| Gravastar (GS) | thin-shell gravastar: de Sitter interior, Schwarzschild exterior, zero surface energy (Pani et al. 2009) | frequency-domain resonances against the time-domain evolution |
| Wormhole (WH) | thin-shell Schwarzschild wormhole: a perfect-fluid shell, with the axial throat jump that the perturbed Israel conditions give (`../response-library/docs/JUNCTION.md`) | the solver against published quasinormal frequencies (Yang, Xia and Miao 2025), computed with the throat coefficient printed there |
| Boson star (BS) | mini boson star (Macedo et al. 2013): equilibrium solved afresh, axial perturbation on the fixed background | published equilibrium table |
| Quantum horizon (QH) | Schwarzschild with the Oshita–Wang–Afshordi horizon reflectivity; a reflection prescription, not a spacetime | independent time-domain checks of the reflected signal |

The notebook evolves a Gaussian pulse with fourth-order finite differences and RK4 (`∂²Ψ/∂t² − ∂²Ψ/∂x² + VΨ = 0`),
extracts the signal at a fixed observer, and then:

* checks the BH against Leaver's quasinormal frequencies, and the time steps, grid spacing and
  boundaries by convergence and contamination tests;
* reconstructs each ECO signal a second way, from the BH signal and the frequency-dependent reflection
  of the ECO, and compares the two without any fitting;
* computes complex modes (poles) of each model by root finding, not from FFT peaks;
* measures BH-subtracted residuals, spectra, energy flux and echo-time estimators, and classifies the
  late-time response from explicit diagnostics.

Its sections, in order: physical models; architecture; the common evolution and extraction;
Schwarzschild benchmark; gravastar; boson star; wormhole; quantum horizon; waveform, phase-delay and
echo-time uncertainty; additional complex modes; transfer reconstruction; BH-subtracted residuals and
mismatch; parameter scan; resolution and time-step convergence; structured outputs; interpretation.

## Main results

* All 80 required validation checks pass (`eco_outputs_final/validation_summary.csv`), together with
  13 limiting-case checks, 9 independently regenerated comparisons, 20 controlled-geometry checks and
  408 replay checks; see `VALIDATION.md`.
* BH quasinormal frequencies (n = 0, 1, 2) agree with Leaver's values to 1.6e-8 (relative).
* The transfer reconstruction reproduces the directly evolved ECO signal without any fitted time,
  amplitude or phase: relative error in the late window 3.2e-4 (GS), 3.7e-7 (WH), 1.41e-3 (QH), against a
  limit of 1e-2. The figure below shows the two signals on top of each other.
* No model shows a clean echo train in this experiment: GS, WH and QH are trapped resonances, BS is
  inconclusive, and the BH has none. For the WH this is the fiducial experiment at r0/M = 2.0005; the r0 scan
  (r0/M = 2.0005, 2.005, 2.02 and 2.1) classifies its four radii as trapped resonances too. At 2.0005 and 2.005 it
  resolves a recurrence, 83.2 M and 66.9 M, against loop group delays of 83.03 M and 64.33 M; no radius passes as a clean
  echo ([`../response-library/docs/JUNCTION.md`](../response-library/docs/JUNCTION.md), section 5, "Stage 1's r0 scan").

![Directly evolved ECO correction and its frequency-domain reconstruction](eco_outputs_final/transfer_vs_direct_waveforms.png)

## What later stages withdrew or qualified

The notebook is kept as validated, so these points are not repeated in it:

* **Boson-star modes: withdrawn in stage 2.** The boson-star poles listed here move by 19–29% when the radius at which
  the interior and exterior solutions are matched changes. They are numerical artefacts of the matching, not modes of
  the star ([`../response-library/docs/VALIDATION.md`](../response-library/docs/VALIDATION.md), section 5). The
  boson-star waveform is unaffected.
* **Quantum-horizon poles: not used later.** The library gives no modes for this model
  ([`../response-library/docs/METHOD.md`](../response-library/docs/METHOD.md) says why).
* **Barrier coefficients: replaced in stage 2.** The notebook starts the outer solution as a plane wave, which costs up
  to 9.7e-5 in the barrier's reflection and transmission coefficients; the library starts from the asymptotic outgoing
  series.
* **Quantum-horizon class: undecided in stage 3.** This notebook calls its fiducial quantum-horizon response a trapped
  resonance. Stage 3 applies its own criteria to the library's entries and finds them INCONCLUSIVE
  ([`../signature-atlas/README.md`](../signature-atlas/README.md)).

## Files

| Path | Content |
|---|---|
| `eco-waveform-final-executed.ipynb` | **the notebook to read**: the same cells with the figures, tables and printed results of the stored run |
| `eco-waveform-final.ipynb` | the notebook without outputs: the file that later stages load and check by its SHA-256 |
| `eco_outputs_final/` | everything the notebook writes: figures (`.png`), tables (`.csv`), waveforms and validation data (`.h5`, `.npz`); and `corrections3_coverage.csv`, a table of an earlier release |
| `VALIDATION.md` | the validation of the notebook and of its stored run |
| `requirements.txt` | the package versions of the validated run |

## How to view it

Open `eco-waveform-final-executed.ipynb` on GitHub to read the code and the explanations with every figure and table
in place. It is the run that produced `eco_outputs_final/`; the only edits are that two printed folder paths are
shortened to `eco_outputs_final` and that its metadata say it was executed and no longer name a local source file. Its code is that of
`eco-waveform-final.ipynb`, which stays without outputs because later stages check that file byte for byte.
The figures and tables are also files in `eco_outputs_final/`, which open
directly on GitHub as well. Useful starting points: `validation_summary.csv`, `schwarzschild_qnms.csv`,
`selected_complex_modes_all_models.csv`, `transfer_vs_direct_waveforms.png`,
`unified_eco_reflection_response.png` and `all_models_complex_modes.png`.

## How to run it

The notebook needs no downloaded data. Either upload it to Kaggle and use Run All on a CPU session, or run
it locally (the stored run used Python 3.11.9 and took 42 minutes):

```
cd baseline
pip install -r requirements.txt notebook
jupyter nbconvert --to notebook --execute eco-waveform-final.ipynb --output executed.ipynb --ExecutePreprocessor.timeout=-1
```

It writes its outputs to `eco_outputs_final/` in the folder it runs from (on Kaggle, to
`/kaggle/working/eco_outputs_final`), so running it here replaces the committed copy. To keep the
committed outputs for comparison, run it in a copy of this folder.

## Scope

Linear, nonrotating, axial perturbations only. The boson-star perturbation is a fixed-background axial
test field, not a coupled scalar–metric perturbation, and the quantum-horizon model is a
phenomenological boundary prescription, not a spacetime. The validation is evidence for these models in
the tested parameter range, not for a full merger waveform.
