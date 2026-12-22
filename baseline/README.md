# Baseline: the validated equation code

> **Notice (2026-12-22): the wormhole of stage 1 was corrected, and its outputs were regenerated.** Until then (and so
> at the tag `wh-junction-yxm-historical`, commit 6bc7590) the notebook's thin-shell wormhole (WH) used the throat
> coefficient printed by Yang, Xia and Miao (2025), Λ_old = +2(r0 − M)/r0², in the jump Ψ′(0+) − Ψ′(0−) = Λ Ψ(0). That
> is not the junction condition of the perfect-fluid shell the model describes, which gives Λ = −2(r0 − 2M)/r0²
> ([`../response-library/docs/JUNCTION.md`](../response-library/docs/JUNCTION.md)). The notebook now uses Λ in
> `wormhole_grid`, `wh_pole_residual` and `wormhole_transfer_chain`; its pole continuation starts the even family from
> the two lowest even roots for Λ (the pole census of JUNCTION.md, section 5) instead of roots for Λ_old; and
> `wh_seam_transfer` accepts Λ < 0 (the pole of the isolated-throat amplitudes at ω = i|Λ|/2 cancels in every composed
> response). The correction changed no criterion, threshold, grid, source or observer. The check against published
> frequencies (three values of Table 6 of Yang, Xia and Miao) is kept as a check of the exterior solver and the matching
> code: it is computed with the coefficient printed there, as before, and gives the same numbers.
>
> One criterion was changed afterwards, on the same day: the r0 scan no longer requires a positive throat coefficient
> before it calls the region between the two barriers a cavity (the item on the r0 scan below).
>
> `eco_outputs_final/` holds the outputs of one run of the corrected notebook (2026-12-22, on Windows with Python 3.11.9
> and the versions of `requirements.txt`, 42 minutes; all 80 required checks pass, as do the 13 limiting-case checks,
> the 13 correction groups, the 9 regenerated baseline comparisons, the 20 geometry checks and the 408 replay checks).
> Its tables are stored with LF line endings, as the earlier ones were: the run wrote CRLF, only the line endings were
> converted, and every table reads back identically. The one exception is `corrections3_coverage.csv`, a text-only table
> of an earlier release that the notebook does not write; it is kept unchanged. Against the historical outputs:
> * 59 files contain wormhole results and changed: every `wormhole_*` and `wh_*` file, the WH groups of the three
>   `.h5` files, the WH rows and columns of the multi-model tables, `echo_time_uncertainty.csv` (the WH's echo-time
>   budget) and the figures that show the WH;
> * 6 files without wormhole content differ, because the historical outputs were made on another machine (a Linux
>   one, by their line endings): four GS, QH and analytic-signal controls by at most 1.2e-15 relative, the size of
>   rounding (`characteristic_controls.csv`, `gs_first_return_narrowband.csv`,
>   `qh_fixed_physics_interface_invariance.csv`, `qh_independent_td_checks.csv`); and two fits by more, the gravastar
>   TD/FD distance by 2.8e-10 relative (`gravastar_qnm_root_clusters.csv`) and the error of the BH free time-domain
>   linear-prediction fit by 1.6e-5 relative (`schwarzschild_td_modes.csv`; 9.5753e-3 → 9.5754e-3, against a limit of
>   8e-2). These two are computed in cells 11 and 13, which precede every edited cell and have the same code and
>   bitwise the same input waveforms, so they are not effects of the correction;
> * the other 38 files are byte for byte the historical ones. In the `.h5` files the BH, GS, BS and QH data are
>   bitwise the historical ones; their metadata differ only in the recorded run time.
>
> What changed for the WH (at r0/M = 2.0005 unless stated):
> * the even poles, 0.186918 − 6.62e-6 i and 0.347123 − 3.25e-3 i, are now 0.121868 − 2.46e-7 i and
>   0.316686 − 1.32e-3 i. The odd poles obey Ψ(0) = 0, which does not involve the coefficient, and are bitwise
>   unchanged in every pole table;
> * the transfer reconstruction error (raw late-window L2): 6.4e-7 → 3.7e-7; over both parities and observers:
>   8.0e-7 → 4.1e-7;
> * the approach to the BH waveform as the throat offset decreases (`finite_time_BH_approach*.csv`): early-window
>   L2 1.6e-3, 2.9e-5 and 8.2e-8 at r0/M − 2 = 0.01, 0.001 and 0.0001 with grid step 0.2 M (historical 3.6e-2, 5.7e-3
>   and 4.6e-4). At 0.0001 the 0.1 M grid gives 4.9e-8 and the waveform itself changes by 1.5e-6 between the two grids,
>   so this last difference lies below the resolution and its size is not measured. All five checks pass, as before;
> * the classification of the fiducial experiment (`standard_echo_validity_report.csv`, whose cavity criterion is
>   that the barrier peak lies outside the throat) stays TRAPPED_RESONANCE. Its matched-packet recurrence time is
>   46.1 M (historical 30.9 M), and the same five criteria fail as before: separated pulses, stable spacing,
>   resolution, and agreement with the group delay and with the QNM spacing;
> * the r0 scan (`waveform_parameter_map.csv`, r0/M = 2.0005, 2.005, 2.02, 2.1) classifies every radius
>   TRAPPED_RESONANCE, as the historical one did. Its cavity criterion is now the fiducial one: r0 < 3M, with the barrier
>   peak outside the throat. Until 2026-12-22 it also required a positive coefficient (`Lambda > 0`), which Λ is not for
>   any r0 > 2M, so the first run of the corrected notebook gave INCONCLUSIVE at every radius whatever the response. The
>   clause was dropped after this had been seen (listed in the main README under "Rules and methods changed after a
>   result was seen"); in the outputs only the scan's cavity flag, its label and its list of failed criteria changed. At
>   r0/M = 2.0005 and 2.005 the scan now resolves a recurrence, 83.2 M and 66.9 M, against loop group delays of 83.03 M
>   and 64.33 M (the historical scan resolved none at any radius); no radius passes as a clean echo. These tables agree
>   with the scan made earlier with the historical notebook's code and Λ
>   (`../response-library/results/checks/wh-stage1-scan.json`) to 7.3e-14 relative in every number, and exactly in every
>   label and flag of its classification with this cavity criterion; JUNCTION.md, section 5, "Stage 1's r0 scan",
>   discusses them.
>
> `VALIDATION.md` describes the validation of the corrected run; its notice lists what changed in it.

`eco-waveform-final.ipynb` is the notebook that implements the equations of every model in this
project and was validated before any later stage was built on it. It was edited twice after it was frozen, both on
2026-12-22: for the correction above, and to drop one clause of the r0 scan's cavity criterion. Later stages load its
declarations directly from this file and check its SHA-256
(`527e95e8c35b2af3b07fde6668d8b4a9a400a3838e0d340d0d21148bae93a762`; between the two edits
`6e96a713a480f98cf34b40e4cac64d4a1d6a47fb83e7db37894098f732b5bbb9`, before the correction
`64e873da4b7afbb0f2abec91e4aa077a0493e998854582374af0a7a46c6513b9`) before using it.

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
  classifies its four radii as trapped resonances too (notice above).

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
| `eco-waveform-final.ipynb` | the notebook (code and explanations; it stores no outputs) |
| `eco_outputs_final/` | everything the notebook writes: figures (`.png`), tables (`.csv`), waveforms and validation data (`.h5`, `.npz`); and `corrections3_coverage.csv`, a table of an earlier release (notice above) |
| `VALIDATION.md` | the validation of the notebook: written when it was frozen, updated for the corrected run |
| `requirements.txt` | the package versions of the validated run |

## How to view it

Open `eco-waveform-final.ipynb` on GitHub to read the code and the explanations. The notebook was frozen
without stored outputs, so its figures and tables are the files in `eco_outputs_final/`, which open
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
