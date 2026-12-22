> **Notice (2026-12-22): updated for the corrected wormhole.** This document was written for the historical release of
> the notebook. It now describes the corrected notebook and its run of 2026-12-22, whose outputs are in
> `eco_outputs_final/`. The historical release used the throat coefficient printed by Yang, Xia and Miao (2025),
> +2(r0 - M)/r0^2, which is not the junction condition of its perfect-fluid shell, -2(r0 - 2M)/r0^2
> (`../response-library/docs/JUNCTION.md`). That release and its own validation record are kept at the tag
> `wh-junction-yxm-historical`. What changed in this document:
> - the WH row of the reconstruction table: 6.43457e-07 then, 3.67531e-07 now; over both parities and both observers
>   7.97e-07 then, 4.13e-07 now (limit 1e-2);
> - the source of the throat matching, which is now the perfect-fluid shell's junction condition. The three Table 6
>   frequencies are still computed with the coefficient printed there, so they give the same number as before
>   (0.000150444) and check the exterior solver and the matching code, not the junction condition;
> - the approach to the BH waveform as the WH throat offset decreases, where the differences are now smaller
>   ("Source and limiting-case tests" below);
> - items 7 and 8 of "Corrections that materially changed this release": the coefficient, and one clause of the r0
>   scan's cavity criterion.
>
> The other numbers are the same in both runs at the digits given. The notice of `README.md` lists every effect of the
> correction on the outputs.
>
> The historical release also came with an executed copy of the notebook and a separate replay script,
> `verify_freeze_release.py`. Neither is part of this repository, and the script was not run on the corrected outputs:
> for the corrected run, the checks it repeated are those that the notebook makes itself and stores in the tables named
> below.

# ECO axial waveform release - validation and freeze record

## Decision

Ready to freeze this tested linear-axial release. The corrected notebook was
executed from a fresh kernel, in order. All 80 required regression checks passed
(`validation_summary.csv`). No fitted time, amplitude or phase adjustment enters
the transfer-reconstruction acceptance criteria. In addition, 13 limiting-case
checks (`finite_time_BH_approach_checks.csv` and
`qh_hierarchy_depth_not_absorption.csv`), 9 independently regenerated baseline
comparisons (`controlled_bank_baseline_replay.csv`), 20 controlled-geometry checks
(`controlled_bank_geometry.csv`) and 408 extra-bank matrix/input replay checks
(`controlled_bank_readback.csv`) passed. For the historical release the separate
verifier also recalculated these from the saved records.

The scope is the five explicitly specified linear axial models and the recorded
parameter ranges. This is not a certificate for arbitrary parameters, polar or
rotating perturbations, nonlinear mergers, all ECO models in the bibliography,
or the absence of every possible software defect.

## Reconstructed versus independently evolved signals

Raw relative L2 on 190 <= t/M <= 500, divided by the direct correction norm:

| model   |   raw_relative_L2 |
|:--------|------------------:|
| GS      |       0.000322501 |
| WH      |       3.67531e-07 |
| QH      |       0.00141394  |

The acceptance threshold is 1%. Both sides of the wormhole and its separate
spatial-reflection families are additionally checked. The source is measured
as field plus spatial derivative, not inferred from a fitted output waveform.
All 44 analytic characteristic controls and 36 one-factor trials are retained.

## Independent literature tests

- Schwarzschild: three independently solved Leaver frequencies reproduce known
  reference values; free time-domain fits are separate evidence.
- Pani gravastar: 45 evaluations of the published analytic regular
  hypergeometric interior, real and complex frequencies, analytic derivatives,
  and metric-variable shell junctions. Maximum reflection-coefficient error:
  1.43228e-14. This is the zero-surface-energy
  shell subclass, not every gravastar family.
- Schwarzschild thin-shell axial wormhole: three published Table 6 frequencies
  reproduced with maximum relative complex discrepancy
  0.000150444, computed with the throat coefficient printed in that paper. They
  check the exterior solver and the matching code. The junction condition the
  notebook uses is derived and checked in `../response-library/docs/JUNCTION.md`;
  we found no published frequencies for it. Complex outgoing zeros replace phase
  crossings. The parameter scan follows identified branches continuously and
  logs exclusions; it does not relabel a converged wrong overtone.
- Mini-boson star I: both published axial frequencies reproduced with maximum
  relative discrepancy 0.00103256. The paper's
  finite scalar-tail truncation is included explicitly. Its matching-radius
  sensitivity is as large as 4.5483%,
  separate from tightly converged numerical integration. It is not legitimate
  to report the untruncated star's frequencies at machine precision.
- OWA horizon: the published amplitude and phase, including the standard-r*
  lapse constant, are used. Its complex poles are derived effective-model
  predictions with residual/convergence tests, not claimed published frequency
  benchmarks.

Primary references: [Pani et al.](https://arxiv.org/abs/0909.0287),
[Yang, Xia and Miao](https://doi.org/10.1140/epjc/s10052-025-14446-w) (for the solver check),
[Macedo et al.](https://arxiv.org/html/1307.4812),
[Oshita, Wang and Afshordi](https://arxiv.org/html/1905.00464), and
[Mark et al.](https://arxiv.org/abs/1706.06155).

The supplied Damour-Solodukhin and Qian et al. papers describe different
wormhole/scalar-potential problems; their results are not misrepresented as
axial thin-shell benchmarks. Rogue Echoes includes a more general gravastar
family than the massless-shell axial subclass here. The duplicate Pani PDF is
one reference, not two independent confirmations.

## Corrections that materially changed this release

1. The OWA coefficient is global. It is rephased to the computational plane
   before insertion into the local transfer formula, removing the previous
   double counting of propagation distance. Moving only that plane by 10M
   changes the physical waveform by 5.63771e-08 in
   relative norm. Independent PDE errors and negative-lag kernel truncation
   are recorded for both planes, not hidden.
2. Actual complex modes are computed for every model. WH scan branch identity
   is maintained by continuation. No FFT peak or real-axis phase crossing is
   accepted as an exact QNM.
3. Cross-model matrices use one bank with the same ADM mass, source/observer
   areal radii, initial strength and width. All 100 pair entries are replayed
   from the exported bank. Native reconstruction experiments remain separately
   identified, with matching BH controls, including the native BS experiment.
4. Wormhole timing refinement holds duration and sampling support fixed. Its
   peak-index timing uncertainty uses the observed grid spread and sampling
   floor, not an unjustified fourth-order Richardson divisor.
5. Published analytic/numerical benchmarks and saved-data replay complement
   internal TD/FD agreement, which alone cannot exclude a shared physics error.
6. The energy calculation distinguishes the evolved Regge-Wheeler field from
   the CPM strain master; finite-radius flux estimates use the RW normalization.
   The detector overlap converts the tapered RW spectra to strain shape in
   the detector band. Intrinsic mismatches compare the unconverted RW fields.
   A known-tone leakage calibration and Parseval identity accompany the PSDs.
   See [Martel and Poisson](https://doi.org/10.1103/PhysRevD.71.104003).
7. The wormhole's throat coefficient is the one that the perturbed Israel
   conditions give for its perfect-fluid shell; it replaces the coefficient printed
   by Yang, Xia and Miao (2026-12-22). At r0/M = 2.0005 the even poles
   0.186918 - 6.62e-6 i and 0.347123 - 3.25e-3 i become 0.121868 - 2.46e-7 i and
   0.316686 - 1.32e-3 i. The odd poles do not involve the coefficient and are bitwise
   unchanged.
8. The r0 scan's cavity criterion for the wormhole no longer requires a positive throat
   coefficient (2026-12-22). It is r0 < 3M with the barrier peak outside the throat, as in
   the fiducial classification. The clause was dropped after the corrected scan had been
   seen: it is false for the corrected coefficient at every radius, whatever the response.
   The four scan radii are TRAPPED_RESONANCE; with the clause they were INCONCLUSIVE. No
   number, no other criterion and no required check changed.

## Source and limiting-case tests

The complete five-model experiment is regenerated for the baseline, widths
3M and 5M, and a second parameter configuration. All 16 matrices (400 entries)
are recalculated from the exported waveforms. QH inputs are independently
measured in every source run. Geometry, normalization, boundary margins,
baseline agreement and the observed ranges are recorded in
`controlled_bank_*.csv` and `controlled_bank_exercises.h5`. These finite
experiments measure sensitivity; they do not assert source-independent model
identification or universal mismatch rankings.

Increasing GS compactness and decreasing WH throat offset yield a resolved
approach to the BH waveform in the fixed early observation window, tested at
two resolutions near the limit. For the WH the relative L2 difference from the BH
is 1.6e-3, 2.9e-5 and 8.2e-8 at r0/M - 2 = 0.01, 0.001 and 0.0001 with grid step
0.2 M (historical release: 3.6e-2, 5.7e-3 and 4.6e-4). At 0.0001 the 0.1 M grid
gives 4.9e-8, and the waveform itself changes by 1.5e-6 between the two grids: there
the difference lies below the resolution, and its size is not measured. Later-time
differences remain. These checks
therefore do not imply that the ECO spectra converge to the BH spectrum.
Increasing the QH Planck hierarchy changes phase and delay, not the reflection
magnitude at fixed dimensionless frequency. The chosen mini-boson-star family
has no BH limit; none is manufactured for the comparison.

## Reproducibility

Run `eco-waveform-final.ipynb` as `README.md` describes, locally or on Kaggle with
Run All on CPU. Standard NumPy, SciPy, Matplotlib, Pandas, h5py and mpmath are
required; no data downloads occur. The HDF5 database includes both native and
controlled waveform records and the selected complex-mode inventory. The SHA-256
in `README.md`, which the later stages check, identifies the notebook.

Scientific claims should cite the stated model, mode subset, pulse, time window
and numerical/systematic error separately. Failure to identify clean repeated
echoes is a valid physical result, not a reason to insert or tune echo trains.
