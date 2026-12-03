# Signatures that distinguish ECOs from black holes (stage 3)

First version. Reads the version-1 response library ([`../response-library`](../response-library)) read-only,
measures the late-time signatures of every entry with explicit numerical evidence, classifies each late
response, and writes the per-entry record that the [signature atlas](../signature-atlas) is built from.
Nothing here re-computes or edits the library or the frozen baseline.

## Run

From this folder, with the library's Python environment (Python 3.10/3.11, `requirements.txt`):

```
python -m eco_signatures check      # verify every library export (read-only adapter), seconds
python -m eco_signatures all        # signatures -> results/signatures.json, atlas, figures (~1.5 min)
python -m pytest tests -q           # 37 tests, ~20 s
```

## What is computed, per entry (`eco_signatures/`)

| Module | Content |
|---|---|
| `adapter.py` | read-only adapter from `eco-analysis-export/0.2`; independent checksum reader; identity, experiment, level, BH-reference, residual-source, mode and reflectivity checks; the library's own `audit_export` as a second audit; refuses on any inconsistency |
| `evidence.py` | three-level ladder (library order band and 1.25 safety factor); residual floor max(e_ECO + e_BH, e_res) plus the library's non-subdominant control differences (no cancellation credited for matched-resolution references); QH graded on its stored correction; scalar observables graded on their own level values |
| `measures.py` | late/prompt amplitudes and flux-proxy energies over A_ref (BH prompt peak), kappa = ECO/BH late norm, residual onset vs causal onset t_c(n) |
| `ringing.py` | matrix-pencil extraction of stable damped exponentials from the late residual (all start variants and levels); comparison with verified poles by distance, never by index |
| `cavity.py` | loop function L = R_b R_i of the exported coefficients; first-order cavity checks (resonance phase, damping = ln|L|/tau_loop) |
| `spectral.py` | late-window spectra with the taper's own measured width, window-limited vs resolved linewidths, taper-leakage (sidelobe) rejection, line-pole association |
| `pulses.py` | separated packets on a local crest envelope (no Hilbert leakage), pulse-likeness, spacings and ratios on every level |
| `delays.py`, `qh.py` | correction delay; QH: OWA reflectivity rebuilt and checked against the frozen notebook, Schwarzschild barrier from the library integrator, loop recurrence test, hierarchy-shift test |
| `warnings_.py` | BH-deficit and pre-onset warnings with follow-up tests |
| `classify.py` | evidence-table classes: clean echo train, trapped resonance, stellar response, weak delayed correction, no resolved deviation, inconclusive |
| `signatures.py`, `atlas.py`, `figures.py` | pipeline, claims (status computed from stated conditions), figures |
| `rules.py` | every threshold, with its basis (`RULES_VERSION = signature-rules/1`) |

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
Numerical uncertainties are Richardson-type estimates, not rigorous bounds. Results and their status are in
[`../signature-atlas`](../signature-atlas).
