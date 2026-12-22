# Signature analysis (stage 3)

Reads the version-1 response library ([`../response-library`](../response-library), stage 2) read-only, measures the
late-time signatures of every entry with explicit numerical evidence, classifies each late response, and writes the
per-entry and targeted results that the signature atlas ([`../signature-atlas`](../signature-atlas), stage 4) is built
from. Nothing here re-computes or edits the library or the frozen baseline, and nothing here writes into the atlas
(`paths.assert_writable` accepts only `results/` and the raw runs in `runs/`). The findings are stated in the atlas;
this folder holds the measurements and how they are made.

*(Correction, 2026-12-18.)* The library's thin-shell wormhole now uses the throat junction of its perfect-fluid shell,
Λ = −2(r0 − 2M)/r0², in place of the coefficient printed by Yang, Xia and Miao
([`../response-library/docs/JUNCTION.md`](../response-library/docs/JUNCTION.md)). The four results here were
recomputed from raw runs made with the corrected library, and the cavity tests take the corrected interface reflection
from it. No threshold was changed. The rules are now `signature-rules/6` (`eco_signatures/__init__.py`), because the
corrected library raised two cases the earlier rules had not met. It lists one pole, the slowest of WH r0/M = 2.0005,
as UNQUANTIFIED (its four variants agree with it to roundoff, so its numerical spread is not known): the adapter now
accepts such a pole with its spread unknown, never zero, so every comparison with it decides nothing
(SEEN_UNQUANTIFIED), and a component matched to it names its evidence. And a component whose cavity-pole status is
unknown can now be larger or slower than every confirmed pole: the dominant or slowest cavity pole is then
UNDETERMINED (`classify._trapping`), where the earlier code would have reported the largest or slowest confirmed one.
The WH cavity basis now describes the nearly transparent throat. In the spectral rows, `verified_mode` and
`n_peaks_associated_with_verified_modes` associate a line by frequency with any listed library pole, the UNQUANTIFIED
one included. The earlier results are kept at the tag `wh-junction-yxm-historical`, and the raw runs they were
computed from in `runs/historical-yxm-printed/` (untracked, moved there unchanged).

*(Amendment, 2026-12-18, declared in `eco_signatures/rules.py`.)* One convergence test was changed after the first run
with the corrected library, without changing its criterion. The exact loop root of a cavity pole is found by Newton
steps on three continuations (`cavity.exact_roots`). Up to /5 a continuation counted as converged at the first step
below 1e-8 that no longer halved. In that run this accepted GS M/a = 0.40's start-radius ×1.5 continuation on one step
that fell below 1e-8 by roundoff, although its steps scatter around 1.6e-8; the /5 run had found it NOT_CONVERGED, and
GS 0.40's inputs differed from /5 only at roundoff. A continuation that does not reach tol now runs 16 steps and has
converged only when each of its last six lies below 1e-8 (`cavity.newton_stall`); every continuation's steps and
decision are recorded. Under this test the ×1.5 continuation does not converge at six poles, GS 0.40 and 0.44 and the
three lowest-Q poles of WH 2.05 and the lowest-Q pole of WH 2.005, so their exact loop condition is untested (CAV-3 in
the atlas).

## Methods in brief

* The residual r = ECO − BH at the observer, with a pointwise numerical *floor*: refinement over three resolution
  levels (no ECO/BH error cancellation credited), the library's 26 systematic control runs re-run and applied as
  waveforms, and interpolation. Each floor is COMPLETE (every term assessed), REFINEMENT_ONLY (the controls term not
  assessed) or UNQUANTIFIED; an unknown term is never zero.
* Late ringing after 190 M: stable damped components (matrix pencil over start, end, decimation and rank variants, on
  every level), matched one to one to the library's verified complex-frequency poles. For a component that is not
  found, the injection threshold A_thr above which the method would have recovered it ("not recovered above A_thr",
  never "absent").
* Cavity tests of the GS and WH poles with the library's reflection functions: the first-order damping and resonance
  phase of the loop L = R_b R_i, and the exact loop condition L(ω) = 1 by analytic continuation.
* Packet searches against the floor, the QH hierarchy delay, and the QH loop's forward prediction of a later packet
  from the earlier record alone.
* A class for each late response from evidence tables; a criterion that was not run is never a pass or a fail.
* Targeted additions, not version 1 (recomputed with the library's production code and kept apart from it):
  source-width (σ = 3, 5 M) and observer (r* = 120 M) controls at four points; root checks of the unlisted late
  components with the library's pole solver; QH E_Pl M = 10^8 recorded to 1000 M and analysed packet by packet.

Three kinds of number are kept apart. *Assessed uncertainties* are estimates from refinement, systematic controls,
interpolation and, for fitted quantities, method variants; they are Richardson-type estimates, not rigorous bounds.
*Descriptive finite-resolution comparisons*: where a refinement ladder is NON_ASYMPTOTIC its level spread is reported
but never used as an uncertainty, and the quantity is decided on each refinement level. *Thresholds* are fixed in
`eco_signatures/rules.py` (`RULES_VERSION = signature-rules/6`); no threshold value was changed after seeing a result,
and the one convergence test amended after a run is declared there (above).

## Outputs (`results/`, committed)

| File | Content |
|---|---|
| `signatures.json` | per entry: library state and adapter checks, windows and floors, amplitudes, onset, late ringing and its mode comparison, spectra, cavity tests, packets, delays, warnings, the class with its evidence tables; the QH hierarchy shifts; the code, rules and input hashes |
| `controls.json` | source-width (σ = 3, 5 M) and observer (r* = 120 M) controls at the four B0 points: each component and class against E0, with the run records (plans and archives with SHA-256) |
| `unlisted_poles.json` | root checks of the stable late components that match no listed library pole, with the library's pole solver |
| `qh_long_packets.json` | the 1000 M QH record (E_Pl M = 10^8): endpoints, packets with every uncertainty term, support, forward predictions, construction and artefact controls, construction-code hashes |

## Run

Install the repository once from its root (`python -m pip install -e ".[test]"`, see the
[root README](../README.md)); the commands then run from any folder:

```
python -m eco_signatures check               # every library export read through the adapter and the library's audit (seconds)
python -m eco_signatures runs                # the raw runs in runs/ (below): every declared file and its state (seconds)
python -m eco_signatures all --workers 8     # analyse, then controls: the four results from the raw inputs (~17 min)
python -m eco_signatures verify --workers 8  # regenerate the four results into a temporary folder and compare (~17 min)
python -m pytest signatures/tests            # the stage-3 tests (from the repository root)
```

`analyse` writes `signatures.json` alone and `controls` the three targeted results from it. The atlas, the claim table
and the figures are stage 4: `python -m eco_atlas all` after this stage (see
[`../signature-atlas/README.md`](../signature-atlas/README.md)).

**The worker count and `adapter_checks` (noted 2026-12-19).** The published `signatures.json` was made with more than
one worker. With `--workers 1` (the default), `all` and `verify` give a `signatures.json` that differs from it in one
place only: each entry's `adapter_checks` list gains the line "library audit_export: no contradictions" (16 entries).
The library's audit runs either way: in the main process, when the library is loaded, where any contradiction stops
the run. With more than one worker each entry is loaded again in a worker process without the audit
(`signatures._analyse_one`), and the list stored is that process's. So `verify` reproduces the published results with
more than one worker, as in the commands above (run on 2026-12-19 with 8: all four identical), and with one worker it
reports `DIFFERENT results/signatures.json: 16 values`. This is documented, not changed: a change to the code would
change `code_sha256` and so every stored stage-3 result.

**What needs the raw runs.** `analyse`, `controls`, `all` and `verify` read the raw runs in `runs/` (untracked, about
370 MB) and check them before writing anything. Into the published folder (`results/`) they write only when every
declared raw-run file is present and readable and every file the published results record has its recorded SHA-256,
that is, when they recompute the published results from their own inputs, and `verify` runs only then; otherwise they
name the missing or different files and write nothing. Results from other raw runs are written elsewhere:

```
python -m eco_signatures all --output DIR --workers 8                # complete raw runs that are not the recorded files (regenerated)
python -m eco_signatures compare DIR                                 # DIR/results against the published results
python -m eco_signatures all --output DIR --exploratory --workers 8  # also an incomplete set: exploratory, never the published results
```

`compare DIR` matches the SHA-256 each published result records for a raw-run file to the one `DIR/results` records
for the same file (a regenerated run does not in general have the recorded bytes) and compares every other value,
numbers to relative 1e-9: agreement is numerical equivalence to that tolerance, not bitwise identity. With
`--exploratory`, entries whose control runs are missing get NOT_ASSESSED controls terms (REFINEMENT_ONLY floors) and
targeted results without their inputs fail.

Without the raw runs (a fresh clone) `check` runs, `runs` reports every file missing, and `analyse`, `controls`,
`all` and `verify` refuse. The committed results are then checked read-only by `python -m eco_atlas audit` (stage 4:
code and rules identities, the hash links between the results, the claim table and the figures), which reports
`RAW_INPUTS_NOT_VERIFIED`. Four stage-3 tests skip, each naming what it lacks: a floor check and the recomputation of
two stored entries read the E0 blocks, the artefact-control check the long QH records, and one test re-hashes every
recorded raw-run file; the stored-result checks of `tests/test_targeted.py` skip only when a result does not come from
the current code.

**BLAS threading.** The published numbers were computed with NumPy's bundled OpenBLAS at its default threading and
depend on the threading at roundoff level, which the fitted quantities amplify beyond the 1e-9 tolerance of `verify`
(states, classes and claim statuses do not change; [`VALIDATION.md`](../signature-atlas/VALIDATION.md) §2). The
command line leaves the caller's environment as it is (the raw-run check, which imports the library's runner and with
it one-thread BLAS settings, runs in a separate process); verify without `OMP_NUM_THREADS` or `OPENBLAS_NUM_THREADS`
set.

## Provenance

Every result records the rules version, the package version and `code_sha256`, the SHA-256 over the analysis modules'
LF-normalized source (all of `eco_signatures/` except the command line `__main__.py` and the comparison `compare.py`),
and the SHA-256 of every input it read. Hashes of data files (exports, plans, archives, records) are of their raw bytes;
hashes of source code (the analysis modules, the library's `modes.py`, the long-QH construction code, and in stage 4
`atlas.py` and `figures.py`) are of the LF-normalized source (CRLF replaced by LF before hashing, `paths.source_sha256`),
so a CRLF checkout of the same code has the same identity; the published JSON labels each such hash. The derived outputs
(`results/*.json` and the atlas files) record the raw-byte SHA-256 of `signatures.json` and of one another, so Git keeps
them byte for byte (`.gitattributes`, as for the library's results). They are written with the platform's line endings;
`verify` compares their values, not their bytes, and maps each recorded hash of a compared file to its regenerated
counterpart. The two scripts in `scripts/` are kept byte for byte: their source hashes are recorded with the long-QH
records they produced, and they import the library from the repository layout themselves.

## Raw runs (`runs/`, untracked)

The published results were computed from 337 raw-run files (368 MB), all made by production commands and never edited
by hand: seven roots of the library's off-fiducial runner (`python -m eco_library offfiducial`), each a `plan.json` and
the archives of the same 44 jobs (the 18 production jobs and the library's 26 systematic controls of the root's four
points; the 9 further jobs each plan lists, BH_RUNTIME_REPLAY, BS_BACKGROUND_SEQUENCE, BS_TABLE_BENCHMARK, QH_CAUSAL_*
and QH_PDE_*, are not run), and 22 long-QH records made by the two scripts in `scripts/`. The results record 323 of
them by SHA-256 (356 MB); the other 14 are each root's 5001- and 10001-sample members of the library's BS
profile-sampling sequence, which no listed control differences. The campaign is declared in
`eco_signatures/__main__.py` (`RUN_ROOTS`, `JOBS`, `LONG_QH`) and made by one driver, from any folder:

```
python -m eco_signatures runs                                  # every declared file: recorded SHA-256, missing, other bytes or unreadable
python -m eco_signatures runs make                             # the commands that would create the missing files (nothing is run)
python -m eco_signatures runs make --yes --workers 8           # run them: about 11 CPU-hours for the full set
python -m eco_signatures runs make --yes --workers 8 --only E0-B0 qh-long   # a subset: root names, or qh-long
```

For each root with a missing file, `runs make` runs from the repository root
`python -m eco_library offfiducial plan --output signatures/runs/ROOT OPTIONS` (only when `plan.json` is absent) and
then one `python -m eco_library offfiducial run --output signatures/runs/ROOT --workers N --budget S --only JOBS` with
the 44 jobs, root by root; then the missing long-QH records, each with its script and arguments (`LONG_QH`), up to N at
a time. Nothing runs without `--yes`; a successful dry run exits with status 0 (invalid arguments or unreadable inputs
still fail). The separate `runs` diagnostic exits with status 1 when the recorded run set is incomplete, as expected in
a fresh clone. It is resumable: the runner keeps every archive that exists and runs only the
missing jobs, and `make` never recomputes or overwrites a declared file that exists. An unreadable file (an archive the
runner cannot read back, a plan that is not the declared one, a record without its arrays) stops `make` before
anything runs; a failed command stops it with its exit status (`--retry-failed` is passed to the runner, which
otherwise does not repeat a job with a recorded failure); the runner starts a job only while its estimated cost fits
the rest of `--budget` (its wall-time budget per call, default 36000 s here), and a job left out is run by the next
`make`. Workers and budget change the scheduling, not what is computed: the runner computes every job in a worker
process with one BLAS thread. A regenerated file has the recorded arrays but not in general the recorded bytes (a
runner archive stores its producer's environment and wall time, a long-QH control record its wall time), so `runs`
reports it as "readable but not the recorded file" and the published folder refuses it; compute from regenerated runs
with `all --output DIR` and `compare DIR` (above).

*(2026-12-18.)* The seven runner roots behind the current results were not made by `runs make`. They are the response
library's own runs of the same declared plans, made with the corrected throat by the block steps of its `reproduce`
(B0 to B3) and by `offfiducial run` (the σ = 3, σ = 5 and observer experiments), and copied here: each root's
`plan.json` equals the declared plan, every one of the 44 declared archives was read back with the library's archive
checks, and the root's `COPIED_FROM.json` names its source and every file's SHA-256. `runs make --yes --only ROOT`
recomputes any of them independently. The 22 long-QH records were made here by `runs make`. The raw runs of the
earlier results are kept, unchanged, in `runs/historical-yxm-printed/`, which no current command reads.

**E0 controls** (`E0-B0` to `E0-B3`; `--block B1` to `--block B3`, B0 takes no option). The library's systematic
controls of every E0 entry, re-run together with the production sequences they are differenced against, one root per
catalogue block; 68, 142, 113 and 84 CPU-minutes for B0 to B3 (on 6 workers). `numerics.load_controls` uses a block
only when every listed control is present and the re-run production reproduces the exported levels to 1e-12. Each
root's `plan.json` is the one `offfiducial plan` writes for it (re-planning all seven roots into an empty folder gives
the stored plans, same SHA-256).

**Targeted runs (not version 1)** (`S3-B0`, `S5-B0`, `O120-B0`; `--experiment sigma=3`, `sigma=5`, `observer=120`).
Source-width and observer controls of the four B0 points: the production sequences (about 15 CPU-minutes per
experiment) and the same 26 control jobs as `E0-B0` (about 50 CPU-minutes per experiment, 6 minutes of wall time on 8
workers). `controls.load_control` reads each experiment's own control jobs at the record's retarded time (O120:
t - 25 M); the controls term of a control record is ASSESSED only when every listed control is present, covers the
analysis span and the root reproduces the record, otherwise NOT_ASSESSED and its floors REFINEMENT_ONLY.

**The long QH record** (`qh-long/`, `qh-long-controls/`; about 70 CPU-minutes, the fine record and `series1300 fine`
about 11 minutes each). `scripts/qh_long_record.py` makes the 1000 M QH record (E_Pl M = 1e8) at three levels
(x_R = 600, Jost data at the FFT nodes), the earlier default-grid construction (`medium 600 --default-grid`: only the
descriptive aliasing demonstration) and the x_R artefact controls (`coarse 200`, `coarse 300`: the library's start
plane x_R = 200 and 300, otherwise the production construction, descriptive); `scripts/qh_long_controls.py` the
construction and start controls (`base` at coarse and medium; at medium `jost_step`, `plane50`, `fftgrid2`, `lowfreq`,
`cutoff2`, `half_dt`, `right_dom`, `left_dom`, `source_rec`, `radius1200`; `series1300` at fine) and the independent
causal PDE (`independent` 0.05, 0.025, 0.0125).

The production record uses `scattering_x_right` = 600 (the library's production value is 200) and the Jost data at
the reconstruction's own FFT frequencies, so that the weak reflection of the plane-wave start plane neither falls
inside the 1000 M record nor folds back into it through the frequency grid (`qh_long_record.py` docstring; the
alias guard refuses any run where it could). The two artefact controls show what x_R = 600 avoids: with x_R = 200 the
start-plane copies of the first packet appear at about 532 and 732 M, with x_R = 300 at about 732 and 932 M
(`qh_long_packets.json`, `artefact_controls`; about 20 s each). `qhlong.py` refuses records produced by other versions
of these scripts or of the library's `quantum_horizon.py` / `reflection.py`.

## Modules (`eco_signatures/`)

| Module | Content |
|---|---|
| `adapter.py` | read-only adapter from `eco-analysis-export/0.2`; independent checksum reader; identity, experiment, level, BH-reference, residual-source, mode and reflectivity checks; the library's own `audit_export` as a second audit; refuses on any inconsistency |
| `evidence.py` | three-level ladder (library order band and 1.25 safety factor; NON_ASYMPTOTIC spreads are descriptive, never convergence estimates); window and pointwise floors with separate refinement, controls, interpolation and method terms: residual floor max(e_ECO + e_BH, e_res) with no cancellation credited for matched-resolution references; states COMPLETE / REFINEMENT_ONLY (controls not assessed) / UNQUANTIFIED, an unknown term never zero; a pointwise floor's refinement term is labelled ESTIMATE (CONVERGED) or DESCRIPTIVE_SPREAD (a NON_ASYMPTOTIC segment: the larger level difference, not a bound); QH graded on its stored correction |
| `numerics.py` | the library's systematic controls re-run into `runs/E0-B*` (and, for the control experiments, into their own roots, read at the retarded time) as actual control-difference waveforms, used only when every listed control is present and the re-run reproduces the levels to 1e-12; common-grid interpolation error (signed estimate per signal: a cubic spline through every native sample minus one through every other sample, /15; NaN where the native samples do not reach) |
| `measures.py` | late/prompt amplitudes and flux-proxy energies over A_ref (BH prompt peak), kappa = ECO/BH late norm, residual onset vs causal onset t_c(n) |
| `ringing.py` | matrix-pencil extraction of stable damped exponentials from the late residual: fit window ended locally (crest envelope against the pointwise floor, stopping at the first undefined floor sample), floor state graded on the realized fit window, start/end/decimation/rank variants, candidate selection once in production; each stable component's frequency, damping and complex amplitude carry a method term (the variants), a control term and an interpolation term (the refit on the fine record plus its signed interpolation estimate over the fit window, `signatures.interp_sensitivity`; packets, spacings and the BHQ-1 sum get theirs the same way): COMPLETE needs both, NOT_ASSESSED leaves one out (REFINEMENT_ONLY), a term lost in its refit is unknown; an unknown floor at the start is FLOOR_UNKNOWN, never NO_SIGNAL; one-to-one comparison with verified poles; injection recoverability (a pole "not recovered above A_thr", never "absent") |
| `cavity.py` | loop function L = R_b R_i of the exported coefficients; exact loop condition L(ω) = 1 by analytic continuation of the library's outgoing series and seam integrator, from a per-pole start radius min(band radius, CAVITY_EXACT_SCALE/\|Im ω\|) (Newton root; its uncertainty is the largest complex distance of the start-radius ×1.5 and half-step variants' roots from the base root plus the iteration uncertainty; a variant converges when a Newton step falls below tol or each of its last 6 of 16 steps lies below CAVITY_NEWTON_STALL, `newton_stall`, signature-rules/6, else the pole is NOT_CONVERGED); first-order estimates (damping ln\|L\|/τ_loop, resonance phase) evaluated directly at Re ω with derivative spread, a second-order estimate of the neglected terms and the grid-interpolation shift; a pole with Q < 10 is below the gate (not tested by CAV-1/2) |
| `spectral.py` | late-window spectra with the taper's own measured width, window-limited vs resolved linewidths, taper-leakage (sidelobe) rejection, line-pole association |
| `pulses.py` | separated packets on a local crest envelope against the pointwise floor on every level; local analytic-envelope support test; realized search limitations only: FLOOR_UNKNOWN when a crest maximum met an unknown floor, LEAKAGE_LIMITED when the support test rejected one (counted as a possible packet downstream) |
| `delays.py`, `qh.py` | correction delay; QH: OWA reflectivity rebuilt and checked against the frozen notebook, Schwarzschild barrier from the library integrator, loop recurrence test, hierarchy-shift test (the free delay and the shape mismatch with refinement, systematic controls applied per record, interpolation and method terms) |
| `warnings_.py` | BH-deficit and pre-onset warnings with follow-up tests |
| `classify.py` | evidence-table classes: clean echo train, trapped resonance, stellar response, weak delayed correction, no resolved deviation, inconclusive; a criterion that was not run is never a pass or a fail |
| `signatures.py` | the per-entry pipeline (`analyse_entry`, `analyse_library`): every measurement above, the interpolation term of each fitted or detected observable (`interp_sensitivity`), the BH comparison and the class, written to `results/signatures.json` with the code, rules and input hashes |
| `rootcheck.py`, `controls.py`, `qhlong.py`, `../scripts/qh_long_*.py` | targeted additions (not version 1): unlisted components checked with the library's pole solver; source-width/observer controls recomputed with the library's own production code and systematic controls (an unmatched pole judged against the injection threshold over the measured excitation-ratio range, never its median alone); the 1000 M QH record, its construction and start controls and the independent causal PDE, analysed packet by packet (`results/qh_long_packets.json`) |
| `rules.py` | every threshold, with its basis (`RULES_VERSION = signature-rules/6`) |
| `paths.py`, `compare.py` | repository layout, write guard and source hashes (`code_sha256` over the analysis modules, `source_sha256` LF-normalized); the output comparison of `verify`, shared with stage 4 |

## Relation to the earlier signature-analysis branch

The design ideas of an earlier development branch, `claude/signature-analysis` (e9090e0, not part of this repository),
were reviewed module by module; its code was not
copied. Its suite passes (190) only under NumPy 2; under this repository's NumPy 1.26.4 it gives 31 failed
and 7 errors, all from `numpy.trapezoid`. Kept: the evidence ladder and its roundoff refusals, the
no-cancellation rule, causal onset, the plane/loop conventions, the BH-deficit idea, "no index pairing".
Replaced: the scalar-uncertainty rule (out-of-band orders made observables unusable; now a conservative level
spread), the spectral width test (2 pi/T regardless of taper), pulse separation (1.5x BH prompt width, i.e.
54 M) and the analytic envelope (Hilbert leakage), the single-mode ringing fit anchored at the BH ringdown
(now matrix pencil on the late residual), the BH-deficit follow-up (degenerate for damped sinusoids).
Not ported: the baseline adapter and targets, mismatch, detector proxy, pairwise and source-width modules
(baseline- or stage-5-specific). The review record is in the Git history
([`../signature-atlas/VALIDATION.md`](../signature-atlas/VALIDATION.md) says where).

## Scope

Experiment E0 only (sigma 4 M, r*_s 55, r*_o 95, 520 M); axial l = 2; the library's four points per family.
Numerical uncertainties are Richardson-type estimates, not rigorous bounds; a NON_ASYMPTOTIC level spread is
descriptive (DESCRIPTIVE_SPREAD), neither demonstrated asymptotic convergence nor a guaranteed bound. Results and their status are in
[`../signature-atlas`](../signature-atlas).
