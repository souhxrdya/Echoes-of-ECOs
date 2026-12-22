# Historical results (superseded, kept for comparison)

These files are the library's results before two corrections. They are kept unchanged and are not read by any
current code, except that `scripts/studies/qh_kernel_study.py` reads the old QH study to relabel its numbers. The
complete earlier state of the repository is the annotated tag `wh-junction-yxm-historical` (commit 6bc7590).

## `wh-yxm-printed/`: thin-shell wormhole with the printed throat coefficient

Before the correction, the wormhole throat used Λ = +2(r0 − M)/r0², the coefficient printed in Yang, Xia and Miao
(EPJC 85, 742). The perturbed Israel conditions of the perfect-fluid shell that this geometry requires give
Λ = −2(r0 − 2M)/r0² (`docs/JUNCTION.md`). The earlier value is neither that result nor the 2/r0 that setting the
shell's (xφ) stress to zero (δT₁₃ = 0) would give. It equals half of the shell-pressure term alone, 8π√(1 − 2M/r0) p.
Every wormhole number changed, and the current results use the corrected coefficient: after stage 1 from
2026-12-18, in stage 1 from 2026-12-22, when its notebook was corrected and its outputs regenerated. Stage 1's
earlier notebook and outputs are at the tag.

| File | What it is | SHA-256 |
|---|---|---|
| `catalogue.json` | catalogue 1.1 before the correction (all entries; the WH entries use the earlier coefficient) | c62d01fd0b2cbadb68d443173ecf3e7b8eb640cb22794202538a71eaa92c3995 |
| `entries/wh-r0_over_M-2.0005-E0.h5` | entry file, r0/M = 2.0005 | be6aba83e0d36a5f8da4ca88d726aa9d3a229fee257e7ac6c9afdfec40ac8eb7 |
| `entries/wh-r0_over_M-2.005-E0.h5` | entry file, r0/M = 2.005 | a23f0dfb980030e75f4bd4154270be3d889af53b751ce0b65f065f3ebb5ecd30 |
| `entries/wh-r0_over_M-2.02-E0.h5` | entry file, r0/M = 2.02 | 1ccabb314dd189edca295d7f1ad9c2f218219701809c9754d8fb570ea51fe433 |
| `entries/wh-r0_over_M-2.05-E0.h5` | entry file, r0/M = 2.05 | c66fcaa73baaccb5b053f2ec552d8679dd7d97a37ac6a34dd8537271a8e8d857 |
| `checks/edge-robustness-o120.json` | observer-position check (includes WH 2.0005) | fdcd25ce4a825edc3ac519cb731e0dec72e044e4ebf9ac8fc1218dad4ba9d03f |
| `checks/long-record-check-wh.json` | 1000 M wormhole records | db661a6459ee8c8ea35d276b770c0bf00512848a84b7f70df3050ed893f85e92 |
| `checks/record-length-requirements.json` | record lengths implied by the slowest modes | 420b29ef218f99030d84b2fe76cd89994a45a31bc0b11b2f0f09f5ecfbc725a4 |
| `checks/robustness-report-summary.json` | source-width and observer controls of the B0 points | c3068934b649a21d52b476418a3a6f6a86fb80c5820028c40170a042a54cbc93 |
| `checks/transfer-gate-review.json` | frequency-domain transfer check (GS and WH) | bb862048b39fd564b4b9bcd1de43e7f526767d1c28c3917e53287b2aa2242045 |
| `checks/waveform-audit.json` | waveform audit | 4cf76698c57e23e8155097a60def2f33499b0b39637935f51e7c7d363d41bd7b |

The `checks/` files also contain GS, BS and QH numbers. Their current versions are in `results/checks/`; they were
recomputed on another computer and differ from these only at the floating-point floor (`docs/VALIDATION.md`,
section 8).

You can reproduce the earlier coefficient with the current code. Pass `throat_prescription="yxm-printed"` to
`eco_library.solvers.run_td` and `eco_library.transfer.chain`, or `prescription="yxm-printed"` to
`eco_library.modes.wh_modes` and `eco_library.reflection.interface`. For that prescription,
`tests/test_throat.py` checks that the coefficient is the one the historical notebook hard-coded, that the mode
condition equals the notebook's function given that coefficient bit for bit, and that the seam transfer agrees with
the notebook's to rounding (at most 8e-15 of each quantity at the four radii). The section "Wormhole: corrected throat junction" of `docs/RESULTS.md` sets the two
sets of results side by side.

## `qh-1e6-study/`: the original quantum-horizon E_Pl M = 10^6 study

| File | SHA-256 |
|---|---|
| `qh-1e6-study.json` | 9793495a4645eb5123701ded17a62cf66f0e93a5f428ebee2acedf2798149f97 |

This file is the record of the original independent-PDE test at E_Pl M = 10^6 (`original_record`, state INCONCLUSIVE).
Its numbers were made by `scripts/studies/qh_kernel_screen.py` (kernel fractions) and `scripts/studies/qh_pde_wall.py`
(the wall PDE against the stored correction), which are kept unchanged so that the record can be reproduced; some of
its blocks were written from their output by hand. That record stays valid as a record: the test compared the
production response, which keeps the kernel's leading edge, with a wall PDE that omits it. The two compute different
kernels, so the test's failure does not mean the physical model failed (`docs/VALIDATION.md`, section 6).
`results/checks/qh-kernel-study.json` supersedes the file, and two of its numbers must not be read as measurements:

* The kernel fractions `neg_nfft_x4` at E_Pl M = 10^10 and 10^12 (4.3e-6) are the wrap-around floor of that FFT
  period, not measured fractions. They are upper limits. The residue values are 2.5e-7 and 2.5e-9.
* The `neg_h0.05` and `neg_h0.0125` values at 10^10 and 10^12 (3.5e-5), and at 10^8 (4.35e-5), are dominated or
  contaminated by the same floor at the shorter period.

`qh-kernel-study.json` gives each of these values its label (MEASURED or UPPER_LIMIT_NUMERICAL_FLOOR), its FFT
period, its floor estimate and its residue value (`kernel_fractions.historical_values`).
