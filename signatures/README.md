# Signatures that distinguish ECOs from black holes (stage 3)

First version. Reads the version-1 response library ([`../response-library`](../response-library)) read-only,
measures the late-time signatures of every entry with explicit numerical evidence, classifies each late
response, and writes the per-entry record that the [signature atlas](../signature-atlas) is built from.
Nothing here re-computes or edits the library or the frozen baseline.

## Run

From this folder, with the library's Python environment (Python 3.10/3.11, `requirements.txt`):

```
python -m eco_signatures check               # verify every library export (read-only adapter), seconds
python -m eco_signatures all --workers 8     # every result, the atlas and the figures from the raw inputs
python -m eco_signatures verify --workers 8  # regenerate everything (figures included) into a temporary folder and
                                             # compare with the stored files
python -m pytest tests -q -p no:cacheprovider
```

`all` and `verify` need the re-run blocks, control experiments and long QH records below in `runs/` (untracked,
regenerated, never edited by hand). Without them `analyse` still runs but records every E0 controls term as
NOT_ASSESSED (no re-run block root), so its `signatures.json` is not the published one, and `atlas` refuses to build
(`StaleInputError`): the published results record raw inputs in `runs/` (the E0 block plans and archives, the control
experiments' plans and archives, the long QH records), each of which must exist and re-hash to its recorded SHA-256.
Hashes of data files (exports, plans, archives, records) are of their raw bytes; hashes of source code (the analysis
modules, `atlas.py`, `figures.py`, the library's `modes.py`, the long-QH construction code) are of the LF-normalized
source (CRLF replaced by LF before hashing, `paths.source_sha256`), so a CRLF checkout of the same code has the same
identity; the published JSON labels each such hash. The derived outputs (`results/*.json`, `atlas.json`, `atlas_entries.csv`,
`CLAIMS.md`, `figures_status.json`) record the raw-byte SHA-256 of `signatures.json` and of one another, so Git keeps them
byte for byte (`.gitattributes`, as for the library's results). They are written with the platform's line endings; `verify`
compares their values, not their bytes, and maps each recorded hash of a compared file to its regenerated counterpart.

E0 controls. The library's systematic controls of every E0 entry are re-run, together with the production sequences
they are differenced against, into one root per catalogue block (`runs/E0-B0` to `runs/E0-B3`; the same 18 production
and 26 control jobs in each; 68, 142, 113 and 84 CPU-minutes for B0 to B3, on 6 workers). `numerics.load_controls`
uses a block only when every listed control is present and the re-run production reproduces the exported levels to
1e-12; the 9 further jobs each plan lists are not run:

```
cd ../response-library
python -m eco_library offfiducial plan --output ../signatures/runs/E0-B0              # B0 takes no --block
python -m eco_library offfiducial plan --output ../signatures/runs/E0-B1 --block B1   # also E0-B2 --block B2,
                                                                                      # E0-B3 --block B3
python -m eco_library offfiducial run  --output ../signatures/runs/E0-B1 --workers 6 --budget 36000 --only LABELS
```

where `LABELS` is the 18 production labels and the 26 control labels of the two `--only` lists below, as one list.
Each `plan` command here and below reproduces its root's stored `plan.json` exactly (checked for all seven roots by
re-planning into an empty folder: same plan SHA-256).

Targeted runs (not version 1). Source-width and observer controls of the four B0 points: the production sequences
(about 15 CPU-minutes per experiment) and the library's systematic controls of each point, the same 26 control jobs as
the E0 block `runs/E0-B0` (about 50 CPU-minutes per experiment, 6 minutes of wall time on 8 workers):

```
cd ../response-library
python -m eco_library offfiducial plan --output ../signatures/runs/S3-B0 --experiment sigma=3     # also S5-B0 sigma=5,
                                                                                                # O120-B0 observer=120
python -m eco_library offfiducial run  --output ../signatures/runs/S3-B0 --workers 8 --budget 3600 \
       --only BH_coarse BH_medium BH_fine BHGS_coarse BHGS_medium BHGS_fine GS_coarse GS_medium GS_fine \
              WH_coarse WH_medium WH_fine BS_coarse BS_medium BS_fine QH_coarse QH_medium QH_fine
python -m eco_library offfiducial run  --output ../signatures/runs/S3-B0 --workers 8 --budget 7200 \
       --only BHGS_HALF_TIMESTEP BHGS_LEFT_DOMAIN BHGS_RIGHT_DOMAIN BH_HALF_TIMESTEP BH_LEFT_DOMAIN BH_RIGHT_DOMAIN \
              BS_BVP_TOL BS_DOMAIN_24001 BS_HALF_TIMESTEP BS_PROFILE_10001 BS_PROFILE_20001 BS_PROFILE_5001 \
              BS_RIGHT_DOMAIN GS_HALF_TIMESTEP GS_RIGHT_DOMAIN QH_GRID2 QH_HALF_TIMESTEP QH_JOST_STEP QH_LEFT_DOMAIN \
              QH_PADDING2 QH_PLANE_50 QH_RADIUS300 QH_RIGHT_DOMAIN WH_HALF_TIMESTEP WH_LEFT_DOMAIN WH_RIGHT_DOMAIN
```

`controls.load_control` reads each experiment's own control jobs at the record's retarded time (O120: t - 25 M); the
controls term of a control record is ASSESSED only when every listed control is present, covers the analysis span
and the root reproduces the record, otherwise NOT_ASSESSED and its floors REFINEMENT_ONLY.  The 9 further jobs each
plan lists (BH_RUNTIME_REPLAY, BS_BACKGROUND_SEQUENCE, BS_TABLE_BENCHMARK, QH_CAUSAL_*, QH_PDE_*) are not run, as in E0.

The 1000 M QH record (E_Pl M = 1e8) and its construction controls, from the repository root, about 70 CPU-minutes
(the fine record and `series1300 fine` take about 11 minutes each):

```
python signatures/scripts/qh_long_record.py coarse      # also medium and fine: x_R = 600, Jost data at the FFT nodes
python signatures/scripts/qh_long_record.py medium 600 --default-grid   # earlier default-grid construction: only
                                                                        # the descriptive aliasing demonstration
python signatures/scripts/qh_long_record.py coarse 200   # x_R artefact controls (descriptive): the library's start
python signatures/scripts/qh_long_record.py coarse 300   # plane x_R = 200 and 300, otherwise the production construction
python signatures/scripts/qh_long_controls.py base coarse     # base medium; then at medium each of jost_step plane50
                                                              # fftgrid2 lowfreq cutoff2 half_dt right_dom left_dom
                                                              # source_rec radius1200 series1300; series1300 fine
python signatures/scripts/qh_long_controls.py independent 0.05      # also 0.025 and 0.0125 (independent causal PDE)
```

The production record uses `scattering_x_right` = 600 (the library's production value is 200) and the Jost data at
the reconstruction's own FFT frequencies, so that the weak reflection of the plane-wave start plane neither falls
inside the 1000 M record nor folds back into it through the frequency grid (`qh_long_record.py` docstring; the
alias guard refuses any run where it could). The two artefact controls show what x_R = 600 avoids: with x_R = 200 the
start-plane copies of the first packet appear at about 532 and 732 M, with x_R = 300 at about 732 and 932 M
(`qh_long_packets.json`, `artefact_controls`; about 20 s each). `qhlong.py` refuses records produced by other versions
of these scripts or of the library's `quantum_horizon.py` / `reflection.py`.

## What is computed, per entry (`eco_signatures/`)

| Module | Content |
|---|---|
| `adapter.py` | read-only adapter from `eco-analysis-export/0.2`; independent checksum reader; identity, experiment, level, BH-reference, residual-source, mode and reflectivity checks; the library's own `audit_export` as a second audit; refuses on any inconsistency |
| `evidence.py` | three-level ladder (library order band and 1.25 safety factor; NON_ASYMPTOTIC spreads are descriptive, never convergence estimates); window and pointwise floors with separate refinement, controls, interpolation and method terms: residual floor max(e_ECO + e_BH, e_res) with no cancellation credited for matched-resolution references; states COMPLETE / REFINEMENT_ONLY (controls not assessed) / UNQUANTIFIED, an unknown term never zero; a pointwise floor's refinement term is labelled ESTIMATE (CONVERGED) or DESCRIPTIVE_SPREAD (a NON_ASYMPTOTIC segment: the larger level difference, not a bound); QH graded on its stored correction |
| `numerics.py` | the library's systematic controls re-run into `runs/E0-B*` (and, for the control experiments, into their own roots, read at the retarded time) as actual control-difference waveforms, used only when every listed control is present and the re-run reproduces the levels to 1e-12; common-grid interpolation error (signed estimate per signal: a cubic spline through every native sample minus one through every other sample, /15; NaN where the native samples do not reach) |
| `measures.py` | late/prompt amplitudes and flux-proxy energies over A_ref (BH prompt peak), kappa = ECO/BH late norm, residual onset vs causal onset t_c(n) |
| `ringing.py` | matrix-pencil extraction of stable damped exponentials from the late residual: fit window ended locally (crest envelope against the pointwise floor, stopping at the first undefined floor sample), floor state graded on the realized fit window, start/end/decimation/rank variants, candidate selection once in production; each stable component's frequency, damping and complex amplitude carry a method term (the variants), a control term and an interpolation term (the refit on the fine record plus its signed interpolation estimate over the fit window, `signatures.interp_sensitivity`; packets, spacings and the BHQ-1 sum get theirs the same way): COMPLETE needs both, NOT_ASSESSED leaves one out (REFINEMENT_ONLY), a term lost in its refit is unknown; an unknown floor at the start is FLOOR_UNKNOWN, never NO_SIGNAL; one-to-one comparison with verified poles; injection recoverability (a pole "not recovered above A_thr", never "absent") |
| `cavity.py` | loop function L = R_b R_i of the exported coefficients; exact loop condition L(ω) = 1 by analytic continuation of the library's outgoing series and seam integrator, from a per-pole start radius min(band radius, CAVITY_EXACT_SCALE/\|Im ω\|) (Newton root; its uncertainty is the largest complex distance of the start-radius ×1.5 and half-step variants' roots from the base root plus the iteration uncertainty; a Newton iteration whose steps stop halving at or above CAVITY_NEWTON_STALL is NOT_CONVERGED); first-order estimates (damping ln\|L\|/τ_loop, resonance phase) evaluated directly at Re ω with derivative spread, a second-order estimate of the neglected terms and the grid-interpolation shift; a pole with Q < 10 is below the gate (not tested by CAV-1/2) |
| `spectral.py` | late-window spectra with the taper's own measured width, window-limited vs resolved linewidths, taper-leakage (sidelobe) rejection, line-pole association |
| `pulses.py` | separated packets on a local crest envelope against the pointwise floor on every level; local analytic-envelope support test; realized search limitations only: FLOOR_UNKNOWN when a crest maximum met an unknown floor, LEAKAGE_LIMITED when the support test rejected one (counted as a possible packet downstream) |
| `delays.py`, `qh.py` | correction delay; QH: OWA reflectivity rebuilt and checked against the frozen notebook, Schwarzschild barrier from the library integrator, loop recurrence test, hierarchy-shift test (the free delay and the shape mismatch with refinement, systematic controls applied per record, interpolation and method terms) |
| `warnings_.py` | BH-deficit and pre-onset warnings with follow-up tests |
| `classify.py` | evidence-table classes: clean echo train, trapped resonance, stellar response, weak delayed correction, no resolved deviation, inconclusive; a criterion that was not run is never a pass or a fail |
| `signatures.py`, `atlas.py`, `figures.py` | pipeline, claims (status computed from stated clauses; a FAIL only on a complete basis), staleness guard against the analysis code and raw runs, figures from the same rules |
| `rootcheck.py`, `controls.py`, `qhlong.py`, `../scripts/qh_long_*.py` | targeted additions (not version 1): unlisted components checked with the library's pole solver; source-width/observer controls recomputed with the library's own production code and systematic controls (an unmatched pole judged against the injection threshold over the measured excitation-ratio range, never its median alone); the 1000 M QH record, its construction and start controls and the independent causal PDE, analysed packet by packet (`results/qh_long_packets.json`) |
| `rules.py` | every threshold, with its basis (`RULES_VERSION = signature-rules/5`) |

## Relation to the earlier signature-analysis branch

The design ideas of `claude/signature-analysis` (e9090e0) were reviewed module by module; its code was not
copied. Its suite passes (190) only under NumPy 2; under this repository's NumPy 1.26.4 it gives 31 failed
and 7 errors, all from `numpy.trapezoid`. Kept: the evidence ladder and its roundoff refusals, the
no-cancellation rule, causal onset, the plane/loop conventions, the BH-deficit idea, "no index pairing".
Replaced: the scalar-uncertainty rule (out-of-band orders made observables unusable; now a conservative level
spread), the spectral width test (2 pi/T regardless of taper), pulse separation (1.5x BH prompt width, i.e.
54 M) and the analytic envelope (Hilbert leakage), the single-mode ringing fit anchored at the BH ringdown
(now matrix pencil on the late residual), the BH-deficit follow-up (degenerate for damped sinusoids).
Not ported: the baseline adapter and targets, mismatch, detector proxy, pairwise and source-width modules
(baseline- or stage-5-specific). Details: [`../signature-atlas/HANDOFF.md`](../signature-atlas/HANDOFF.md).

## Scope

Experiment E0 only (sigma 4 M, r*_s 55, r*_o 95, 520 M); axial l = 2; the library's four points per family.
Numerical uncertainties are Richardson-type estimates, not rigorous bounds; a NON_ASYMPTOTIC level spread is
descriptive (DESCRIPTIVE_SPREAD), neither demonstrated asymptotic convergence nor a guaranteed bound. Results and their status are in
[`../signature-atlas`](../signature-atlas).
