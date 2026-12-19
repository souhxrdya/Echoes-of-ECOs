# Baseline: the validated equation code

> **Notice (2026-12-19): the wormhole of stage 1 is the historical model.** The notebook's thin-shell wormhole (WH)
> uses the throat coefficient printed by Yang, Xia and Miao (2025), Λ_old = +2(r0 − M)/r0², in the jump
> Ψ′(0+) − Ψ′(0−) = Λ Ψ(0). That is not the junction condition of the perfect-fluid shell the model describes, which
> gives Λ = −2(r0 − 2M)/r0² ([`../response-library/docs/JUNCTION.md`](../response-library/docs/JUNCTION.md)). The
> notebook and `eco_outputs_final/` are hash-pinned (stage 2 loads the notebook's solver by its SHA-256), so they are
> kept unchanged, as the record of the historical prescription. From stage 2 on, the library passes the corrected Λ
> to the notebook's solver, and every wormhole result of stages 2 to 5 was recomputed. **The files of this folder
> were not recomputed.** Stage 1's r0 scan was run again with the corrected coefficient, with the notebook's own code
> and outside this folder: `../response-library/scripts/studies/wh_stage1_scan.py` and
> `../response-library/results/checks/wh-stage1-scan.json`, described in
> [`../response-library/docs/JUNCTION.md`](../response-library/docs/JUNCTION.md), section 5, "Stage 1's r0 scan". Its
> control run reproduces the wormhole rows of the scan tables stored here. The other wormhole outputs of stage 1
> were not run again; the corrected model's counterparts are in the later stages: poles, records and
> classifications at r0/M = 2.0005, 2.005, 2.02 and 2.05 (stages 2 and 3), records at seven more throats and poles
> at 42 throats up to r0/M = 2.5 (stage 5), and the corrected poles at the 19 radii of the published table that
> stage 1 was checked against, r0/M = 2.12 to 20 (JUNCTION.md, section 5, "The published frequencies").
>
> Files of `eco_outputs_final/` that hold the historical WH:
> * wormhole only: `wormhole_complex_poles.csv`, `wormhole_complex_pole_continuation.csv`,
>   `wormhole_complex_pole_convergence.csv`, `wormhole_complex_branches_r0_*.csv` (r0/M = 2.0005, 2.005, 2.02, 2.1),
>   `wormhole_qnm_map.csv`, `wormhole_qnm_spacing.png`, `wormhole_published_QNM_benchmark.csv`,
>   `wormhole_pulse_convergence.csv`, `wormhole_timing_audit.csv`, `wormhole_timing_discrepancy_audit.png`,
>   `wormhole_wigner_uncertainty.png`, `wormhole_window_sensitivity.csv`, `wh_observer_domain_convergence.csv`,
>   `wh_scattering_checks.csv`, `wh_transfer_parity.csv` and `wh_transfer_parity.png`;
> * the WH groups, rows or columns of the multi-model files: `ECO_waveforms.h5` (among them
>   `schwarzschild_thin_shell_wormhole_axial_matching` and `controlled_comparison/WH`),
>   `controlled_bank_exercises.h5`,
>   `finite_time_BH_approach.h5`, `finite_time_BH_approach.csv`, `finite_time_BH_approach_checks.csv`,
>   `characteristic_convergence.csv`, `characteristic_convergence_waveforms.npz`,
>   `characteristic_real_axis_diagnostic.csv`, `controlled_bank_baseline_replay.csv`, `controlled_bank_geometry.csv`,
>   `controlled_bank_matrices.csv`, `controlled_bank_observed_variability.csv`, `controlled_bank_readback.csv`,
>   `controlled_comparison_geometry.csv`, `controlled_comparison_readback.csv`, `controlled_distances.csv`,
>   `controlled_late_spectra.npz`, `controlled_spectral_windows.csv`, `corrections3_coverage.csv`,
>   `early_late_residual_metrics.csv`, `eco_central_reflection_comparison.csv`, `energy_by_window.csv`,
>   `hilbert_mask_counts.csv`, `instantaneous_frequency_threshold_sensitivity.csv`,
>   `reconstruction_numerical_sensitivity.csv`, `reconstruction_records.npz`, `reconstruction_reference_planes.csv`,
>   `scan_measurements.csv` and `scan_resolution_and_extraction.csv` (the r0 scan: r0/M = 2.0005, 2.005, 2.02, 2.1),
>   `selected_complex_modes_all_models.csv`, `standard_echo_validity_report.csv`,
>   `transfer_reconstruction_comparison.csv`, `validation_summary.csv` (its WH checks), `waveform_parameter_map.csv`,
>   and the WH curves and panels of the figures drawn from these files.
>
> The odd-parity poles obey Ψ(0) = 0 and do not involve the coefficient (JUNCTION.md, section 6), so the odd rows of
> the pole tables are unaffected. The even rows, every WH waveform and everything derived from one are not the
> corrected model's. Statements below that describe the historical WH and not the corrected one:
> * the table row "axial throat matching of Yang, Xia and Miao (2025)": that is the historical prescription;
> * its check against "published quasinormal frequencies": the three frequencies of their Table 6 (Prony estimates
>   at r0/M = 2.12, 2.2 and 2.4) were computed with the printed coefficient, so reproducing them checks the exterior
>   solver and the matching code, not the corrected junction, for which we found no published poles (JUNCTION.md,
>   "Relation to earlier work");
> * the WH transfer error of 6.4e-7: measured on the historical model. The corrected entries pass stage 2's own
>   transfer check (VALIDATED_AGAINST_TD at 0.13 to 0.56 of the numerical budget; JUNCTION.md, section 5);
> * "GS, WH and QH are trapped resonances", for the WH: stage 1's classification was made on the historical model.
>   Run again with the corrected coefficient, its rule as written gives INCONCLUSIVE at all four radii, because its
>   cavity criterion requires a positive coefficient; with the cavity taken as the region between the two barriers
>   it gives TRAPPED_RESONANCE at all four (JUNCTION.md, section 5). Stage 3 classifies all four corrected WH entries
>   TRAPPED_RESONANCE by its own criteria;
> * the WH checks among the 80 required checks of `validation_summary.csv`, and every WH number in `VALIDATION.md`.

`eco-waveform-final.ipynb` is the frozen notebook that implements the equations of every model in this
project and was validated before any later stage was built on it. It is not edited; later stages load
its declarations directly from this file and check its SHA-256
(`64e873da4b7afbb0f2abec91e4aa077a0493e998854582374af0a7a46c6513b9`) before using it.

## What the notebook does

All models are linear, nonrotating, axial (odd-parity) l = 2 gravitational perturbations, with
G = c = M = 1 and time dependence e^{-iωt}.

| Model | What is implemented | Independent check inside the notebook |
|---|---|---|
| Black hole (BH) | Schwarzschild, Regge–Wheeler equation | quasinormal modes from Leaver's continued fraction |
| Gravastar (GS) | thin-shell gravastar: de Sitter interior, Schwarzschild exterior, zero surface energy (Pani et al. 2009) | frequency-domain resonances against the time-domain evolution |
| Wormhole (WH) | thin-shell Schwarzschild wormhole with the axial throat matching of Yang, Xia and Miao (2025) | published quasinormal frequencies |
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
  amplitude or phase: relative error in the late window 3.2e-4 (GS), 6.4e-7 (WH), 1.41e-3 (QH), against a
  limit of 1e-2. The figure below shows the two signals on top of each other.
* No model shows a clean echo train in this experiment: GS, WH and QH are trapped resonances, BS is
  inconclusive, and the BH has none.

![Directly evolved ECO correction and its frequency-domain reconstruction](eco_outputs_final/transfer_vs_direct_waveforms.png)

## Files

| Path | Content |
|---|---|
| `eco-waveform-final.ipynb` | the frozen notebook (code and explanations; it stores no outputs) |
| `eco_outputs_final/` | everything the notebook writes: figures (`.png`), tables (`.csv`), waveforms and validation data (`.h5`, `.npz`) |
| `VALIDATION.md` | the validation record written when the notebook was frozen |
| `requirements.txt` | the package versions of the validated run |

## How to view it

Open `eco-waveform-final.ipynb` on GitHub to read the code and the explanations. The notebook was frozen
without stored outputs, so its figures and tables are the files in `eco_outputs_final/`, which open
directly on GitHub as well. Useful starting points: `validation_summary.csv`, `schwarzschild_qnms.csv`,
`selected_complex_modes_all_models.csv`, `transfer_vs_direct_waveforms.png`,
`unified_eco_reflection_response.png` and `all_models_complex_modes.png`.

## How to run it

The notebook needs no downloaded data. Either upload it to Kaggle and use Run All on a CPU session, or run
it locally (the validated run used Python 3.11.9 and took about 70 minutes):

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
