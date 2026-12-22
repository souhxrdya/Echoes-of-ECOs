# The original quantum-horizon study at E_Pl M = 10^6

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

## Files named under `wh-yxm-printed/`

Some recorded results name files under `results/historical/wh-yxm-printed/`. They belong to the first version of this
library and are in `response-library/results/` of the branch `historical` (tag `wh-junction-yxm-historical`). Their
SHA-256 values are in `CORRECTIONS.md` in the repository root. No current code reads them from this folder.
