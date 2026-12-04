# Validation of stages 3 and 4 (signature analysis and atlas)

How the published stage-3 results (`signatures/results`) and atlas outputs (this folder) were produced and checked,
what a fresh clone can check without the raw runs, what needs them, and what blocks each undetermined claim. The
findings and the claim statuses are in [README.md](README.md), [NARRATIVE.md](NARRATIVE.md) and [CLAIMS.md](CLAIMS.md).
The record of the review passes that led to this version (each correction, how the conclusions changed, the first
version and the earlier branch it was compared with) is kept in the Git history:
`git show e45e290:signature-atlas/docs/HANDOFF.md`.

## 1. The published outputs and their inputs

* **Code and rules.** Rules `signature-rules/5`, package `eco_signatures` 0.5.0, analysis-code SHA-256 `a21e1a3e…`
  (over the LF-normalized analysis modules: all of `signatures/eco_signatures/` except the command line `__main__.py`
  and the comparison `compare.py`). Every result records these; the atlas records the source hashes of
  `eco_atlas/atlas.py` and `eco_atlas/figures.py` in addition.
* **Environment.** Produced on Windows with Python 3.11.9 and the versions pinned in `pyproject.toml` (NumPy 1.26.4,
  SciPy 1.15.3, h5py 3.13.0, Matplotlib 3.10.3), on an 8-core x86-64 machine with NumPy's bundled OpenBLAS 0.3.23 at
  its default threading (8 threads; kernels selected for the CPU, SkylakeX).
* **Frozen inputs.** The version-1 response library at catalogue SHA-256 `c62d01fd…3995`
  (`python -m eco_library audit`: PASS). Nothing under `baseline/` or `response-library/` was modified and no library
  solver was changed.
* **Outputs.** Four stage-3 results (`signatures.json`, `unlisted_poles.json`, `controls.json`,
  `qh_long_packets.json`) and thirteen stage-4 outputs (`atlas.json`, `atlas_entries.csv`, `CLAIMS.md`,
  `figures/figures_status.json` and the nine figures).
* **Raw runs** (`signatures/runs`, not in Git): 337 declared files, 368 MB. Seven roots of the library's off-fiducial
  runner (the E0 systematic-control blocks `E0-B0`…`E0-B3` and the control experiments `S3-B0`, `S5-B0`, `O120-B0`),
  each a `plan.json` and 44 jobs (18 production and the library's 26 systematic controls; the plan's 9 other jobs are
  not run), and 22 long-QH records (`qh-long`, `qh-long-controls`). The published results record 323 of these files
  by SHA-256 (356 MB); the other 14, the `BS_PROFILE_5001` and `BS_PROFILE_10001` controls of each root, are run but
  read by no result. `python -m eco_signatures runs` lists every file and its state.

## 2. What "reproduces" means

* **Exact provenance.** Every stage-3 result records the SHA-256 of every input it read: the library catalogue,
  entries index and exports, the library's pole solver, the raw-run plans, archives and records, and the long-QH
  construction code. Data files are hashed as raw bytes; source code as LF-normalized text, so a CRLF checkout has the
  same identity. The atlas accepts its inputs only when all of these match (`StaleInputError` otherwise), and the
  derived outputs name one another by SHA-256. They are written with the platform's line endings, so Git keeps them
  byte for byte (`.gitattributes`); a line-ending conversion would break those links.
* **`verify`** (both stages) regenerates the outputs into a temporary folder and compares each with the stored file:
  JSON value by value and the CSV field by field (numbers to relative tolerance 1e-9), text line by line, figures by
  their bytes or else their decoded pixels, which must be equal. Generation timestamps are excluded, and the hash that
  one output records of another compared output is matched to its regenerated counterpart. `python -m eco_signatures
  verify` runs only with the exact raw runs the published results record; it does not run otherwise.
* **Regenerated raw runs do not in general have the recorded bytes.** Each runner record stores its producer
  provenance (Git commit and dirty flag, the installed packages) and its wall time, and each long-QH control record
  its wall time, so these never do; a long-QH production record would only if every computed value were bitwise
  identical. On the machine that produced the published runs, two jobs of `E0-B0` (`GS_coarse`, `BH_coarse`) were
  regenerated: their waveform arrays (`t`, `psi`, `x`, `r`, `V`) were bitwise identical and the file bytes differed.
  `plan.json` is reproduced byte for byte by the `plan` command (all seven roots). Results computed from regenerated
  runs are therefore compared with `compare DIR` (§3), which matches each raw-run hash the two result sets record for
  the same file and requires every other value to agree to the comparison tolerance.
* **The stage-3 numbers depend on the BLAS threading at roundoff level.** Recomputed from the same raw runs with BLAS
  restricted to one thread (as the library's runner sets for its own runs), three of the four results differ beyond
  1e-9 relative: poles by about 1e-13 relative, and the largest relative differences in quantities of order 1e-11 to
  1e-15 (pole differences, residuals near machine precision, small uncertainty terms). Every state, flag, label and
  class of the results, all 17 claim statuses and every clause status and evidence basis are unchanged, and
  `CLAIMS.md` and the nine figures are byte-identical; only numbers in `atlas.json` and `atlas_entries.csv` move. The
  atlas itself does not depend on the threading (`eco_atlas verify` with one BLAS thread: all thirteen outputs
  identical). Because the 1e-9 tolerance is tighter than this sensitivity, `verify` reproduces the published numbers
  only under the BLAS configuration above; other thread counts or CPUs were not tested. The command line therefore runs
  the analysis in the caller's environment: its raw-run check, which imports the library's runner, runs in a separate
  process.
* **Numerical equivalence is not bitwise identity.** On another platform, compiler, BLAS or library version the raw
  runs, and the quantities fitted from them, can differ at roundoff level. `compare DIR` then tests agreement to
  relative 1e-9 value by value and reports every value beyond it; agreement is numerical equivalence to that
  tolerance, not bitwise reproduction, and a reported difference is a measured sensitivity to be read in the regenerated
  atlas (its claim statuses and clause states), not hidden. Figures are compared by pixels: they were drawn with the
  pinned Matplotlib 3.10.3, and another Matplotlib version may render differently.

## 3. Checks and what each needs

| Check | Raw runs | What it establishes |
|---|---|---|
| `python -m eco_library audit` | no | the frozen library and its exported results are unchanged |
| `python -m eco_signatures check` | no | every library export reads through the stage-3 adapter and the library's own audit |
| `python -m pytest` | no (five tests skip without them, naming the records they lack) | the unit, synthetic and stored-result tests of stages 3 and 4, including the tamper tests of the audit |
| `python -m eco_atlas audit` | no | read-only: the committed stage-3 results come from the current rules, version and analysis code and the recorded library, catalogue, pole solver and long-QH construction code, and name one another by SHA-256; `atlas.json` and `figures_status.json` name these results and the current atlas and figure code; the atlas rebuilt from these results equals the committed atlas (12 of 13 outputs: fig9 and its status entry are drawn from the long-QH records, whose input hashes are checked instead). Says `RAW_INPUTS_NOT_VERIFIED`: whether the results follow from the raw runs is not checked. With the raw runs present it also re-hashes all 323 recorded files, compares fig9 and says `RAW_INPUTS_VERIFIED` |
| `python -m eco_signatures runs` | reads them | each declared raw-run file: present with its recorded SHA-256, present but not the recorded file, missing or unreadable (exit status 0 only when complete as recorded) |
| `python -m eco_atlas check` | yes | each stage-3 result against the current code and every raw input it records (the atlas's strict staleness test) |
| `python -m eco_signatures verify` | yes, the recorded files | the four stage-3 results reproduce from the recorded raw runs (§2) |
| `python -m eco_atlas verify` | yes | the thirteen atlas outputs reproduce from the stage-3 results |
| `python -m eco_signatures all --output DIR`, then `compare DIR` of both stages | a complete set, any bytes | results from regenerated raw runs agree with the published ones to the comparison tolerance (§2) |

For outputs it compares, the audit detects differences under the comparison rules in §2 (its tests change a claim
status, a CLAIMS.md row, a table number, a figure manifest entry, a pixel of fig1, a truncated fig2, each stage-3
result and the recorded code identities). Without the long-QH records, fig9's presence, DRAWN state and recorded
input hashes are checked, but its PNG bytes, pixels and remaining status-entry details are not verified; an edit
to that image alone is not detected in a clone. The audit also cannot detect
a change made consistently through the stage-3 results and every hash recorded of them; only `verify`, from the raw
runs, establishes the stage-3 values themselves.

## 4. The long-QH endpoint convention

One convention (`qhlong.endpoints()`, recorded in `qh_long_packets.json` under `record.endpoints`):
(a) record coverage [0, 1000] M: every record read starts at 0 and ends within one native step of the declared
length; (b) envelope samples: the analysis grid runs to 999.95 M, the last grid time inside every record read (the
earliest record end is the construction control `half_dt-medium.npz`); (c) packet search: from the QH causal onset
t_c(8) = 198 M to 985 M, with no window edge beyond 985 M, the record's last 15 M being its one edge zone, excluded
once; (d) record-edge sensitivity: the envelope variant from the record cut at 985 M, part of the method term of the
amplitude, peak time and FWHM. Everything in the long-QH result is internal consistency of the implemented
prescription's construction: the independent causal solver used as one of its terms shares the prescription.

## 5. What blocks each undetermined claim (calculations attempted)

No threshold, tolerance or criterion was changed to decide any of these.

* **CAV-3 at GS M/a = 0.40** (Q = 2.02, Mω = 0.4502 − 0.1114i). The continued loop function gives |1 − L| = 7.3e-9 at
  the library pole, and Newton on 1 − L converges for the base continuation (start radius 53.9 M = 6/|Im ω|) and the
  half-step variant. The start-radius ×1.5 variant (80.8 M) gives |1 − L| = 1.1e-6 at the pole, and its Newton steps
  stall at about 2.5e-8 for 12 iterations, above the 1e-8 criterion (`rules.CAVITY_NEWTON_STALL`): the continuation
  spread cannot be identified, and that pole's exact loop condition stays untested.
* **BHQ-1 at GS 0.49 and the four WH points.** The residual's n = 0 amplitude is −1 times the BH's within 3.5e-5, but
  its uncertainty, 1.4–2.3e-3 of |a_BH|, exceeds the 1e-3 tolerance. It is the method term: the spread of the
  residual's BH-mode amplitude over the start, end, decimation and rank variants is 1.1–4.4e-5 A_ref per axis there,
  against ≤ 1.4e-6 at GS 0.40–0.47 and ≤ 2e-7 for BS (controls ≤ 1e-10 A_ref; refinement 3.2e-9 A_ref at the WH
  points; at GS 0.49 the ladders are NON_ASYMPTOTIC and each refinement level is uninformative). The large method
  values occur exactly where long-lived cavity poles share the window (GS 0.49: Q = 48 at Mω = 0.337; WH: Q up to
  1.4e4). Uninformative, not a failure.
* **BS-1 and the BS class.** After the stable poles (the Schwarzschild mode only) the late residual leaves a resolved
  oscillatory remainder of 0.13–0.24% rms (resolved over 92–100% of the window, largest just after 190 M, 2.6–4.7e4
  times the floor). No stable pole decides whether it is tail, prompt leakage or stellar structure, so "only the
  Schwarzschild mode" is NOT_RUN and the class is INCONCLUSIVE rather than STELLAR_RESPONSE.
* **QH-2 and the QH classes.** The trapped-resonance criterion needs the loop's first-order Q on the packet band, which
  is 5.9–9.3 (< 10, outside the expansion's validity), and this implementation has no validated complex-frequency
  continuation of its reflectivity (it is given on the real axis through |ω|). So neither TRAPPED_RESONANCE nor
  WEAK_DELAYED_CORRECTION can be decided. In E0 the loop's forward prediction of the second packet is 0.0289 on every
  level and 0.0517 with the window start 2.5 M earlier (as for QH-3).
* **QH-3, packet 2's forward prediction.** max|c − prediction| is 0.0289 of max|c| on every level. By the stored
  decomposition this is the direct term c_1 inside the window, the tail of packet 1, which the loop prediction does not
  contain; the data after the cut add 0.0015. Moving the window start 2.5 M (1/8 carrier period) earlier gives 0.0517
  and the other three edge variants 0.0289, so the edge term is 0.0228 and 0.0289 + 0.0228 exceeds the 0.05
  tolerance: not decided. For packets 3–5 the previous packet's tail is small and they pass. Comparing the loop part
  alone (c − c_1 against L∗c) would remove the tail, but c_1 is a construction quantity, not the earlier record, and
  that test was not introduced after seeing this result.
* **CTL-1.** Seven of 38 clauses are undecided; the other 31 pass on a complete basis. Six are the BS and QH class
  comparisons, INCONCLUSIVE against INCONCLUSIVE (untested by rule; they need the BS and QH blockers above). The seventh
  is the new WH component at σ = 3, 0.6438 − 0.1950i at 5.6e-3 A_ref: E0 recovers injected poles at that frequency from
  0.01 A_ref (3.2e-3 fails), but its expected E0 amplitude needs the excitation ratio at Re(ω²) = 0.376, outside the
  span of the matched object poles (0.063–0.317, ratios 1.04–2.55), and the ratio is not extrapolated. Deciding it
  needs a matched object pole above that frequency in both experiments.
* **CAV-2** is not a blocker but a negative result of the first-order approximation at one Q = 18.5 pole (WH 2.0005 at
  Mω = 0.389: −0.159 rad against the 0.1 rad threshold, where the estimate of the neglected second-order terms is
  itself 0.14 rad), kept as a FAIL on a complete basis. **UNT-2**: modal shifts relative to BH overtones are undefined
  (no branch proof), not zero.

## 6. Limitations that apply throughout

* Experiment E0 (one source and one observer, 520 M) at three or four sampled points per family, plus three targeted
  controls at the four B0 points; nothing is claimed between the sampled points, for other sources or observers, or
  at the edge points under the controls (GS 0.49, WH 2.0005 were not re-run).
* Assessed uncertainties (refinement, systematic controls, interpolation, method variants) are Richardson-type
  estimates, not rigorous bounds; a NON_ASYMPTOTIC level spread is descriptive, never an uncertainty. Thresholds are
  fixed in `signatures/eco_signatures/rules.py` and none was changed after seeing a result.
* The QH results are internal consistency of the implemented Oshita–Wang–Afshordi prescription (γ = 1 fixed), not
  tests against an independent physical model. The pole lists (library and UNL-1) are not exhaustive.
* There is no detector, noise, parameter estimation, unique family identification or observability statement.
* Reproduction: the raw runs are not in Git, so a clone checks the committed outputs against one another and the code
  but not against the raw runs (§3); recreating them takes about 11 CPU-hours. The published numbers were reproduced
  to 1e-9 on the producing machine and BLAS configuration only (§2); no other platform, CPU or thread count was
  tested, so agreement elsewhere is to be measured with `compare`, not assumed.

## 7. Recorded checks of the publication pass (52a3056)

Run on 2026-12-05 on the machine that produced the published outputs (§1), with no thread variable set.

With the local raw runs (all 337 declared files present, the 323 recorded ones with their recorded SHA-256):

| Command | Outcome |
|---|---|
| `python -m eco_signatures verify --workers 8` | the four results reproduce (16 min) |
| `python -m eco_signatures all --output DIR --workers 8`, then `python -m eco_signatures compare DIR` | every value agrees; the 323 raw-run files recorded by both have the recorded bytes |
| `python -m eco_atlas compare DIR` | the thirteen outputs built from `DIR/results` agree with the committed ones |
| `python -m eco_atlas verify` | the thirteen outputs reproduce from the stage-3 results |
| `python -m eco_atlas audit` | PASS; `RAW_INPUTS_VERIFIED` (323 of 323) |
| `python -m pytest` | 2586 passed, 53 subtests passed, none skipped |

Without the raw runs, on this version's tracked files as a clone checks them out (294 files, about 49 MB) and in a
fresh environment: `python -m eco_library audit` PASS; `python -m eco_signatures check` reads every export;
`python -m eco_atlas audit` PASS with `RAW_INPUTS_NOT_VERIFIED` (323 of 323 recorded raw-run files absent; 12 of the
13 outputs compared, fig9 not redrawn; 22 s); `python -m pytest` 2581 passed, 5 skipped (each naming the raw runs it
lacks), 53 subtests passed; `python -m eco_signatures runs` reports all 337 files missing (exit status 1) and
`runs make` lists the 36 production commands without running them (exit status 2 in that recorded run; subsequently
corrected to status 0 for a successful dry run); `analyse`, `controls`, `all`
(also with `--output DIR`) and `verify`, and `python -m eco_atlas check`, `atlas`, `figures`, `all` and `verify`,
refuse with exit status 1 and write nothing; the walkthrough notebook runs without error; no committed file changes.

Against the previous version (e45e290): the four stage-3 results and the thirteen atlas outputs are byte-identical,
and with them the 17 claim statuses, every clause, number and caveat, the tables and the pixels of the nine figures;
the analysis code is unchanged (`code_sha256` `a21e1a3e…`: of `signatures/eco_signatures/` only the command line and
`compare.py`, which it excludes, changed); `baseline/` and `response-library/` are byte-identical.

The threading sensitivity of §2 was found in this pass. A first run of `python -m eco_signatures verify` with the new
raw-run check inside the analysis process failed (three of the four results differed beyond 1e-9): importing the
library's runner there had restricted BLAS to one thread. No published output was changed. The check now runs in a
process of its own, and `signatures/tests/test_rawruns.py` tests that the analysis process keeps the caller's thread
settings.
