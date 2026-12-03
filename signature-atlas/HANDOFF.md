# Handoff for independent review (signature analysis and atlas, first version)

Reviewer: please re-derive, do not trust. Everything below is reproducible with
`cd signatures && python -m eco_signatures all && python -m pytest tests -q` (targeted additions: §7) (Python 3.11.9, NumPy 1.26.4,
SciPy 1.15.3, h5py 3.13.0, Windows). Inputs: `response-library/results` at catalogue SHA-256
`c62d01fd…3995` (unchanged; `python -m eco_library audit` → PASS before and after). Rules:
`signature-rules/1` (`signatures/eco_signatures/rules.py`).

## 1. What was implemented

* `signatures/eco_signatures/` — read-only adapter, evidence, measures, matrix-pencil ringing, cavity, spectra,
  pulses, delays, QH loop, warnings, classes, pipeline, atlas, figures (module table in `signatures/README.md`).
* `signatures/tests/` — 42 tests (37 below, plus 5 for the targeted additions in §7): adapter on the real library and 9 tampering cases (experiment, areal radius,
  interface, level checksum, usable flag, declared order, QH correction, residual source, mode counterpart /
  sigma_num / exhaustiveness / evidence, BS modes, identical reflectivity variants, relabelled delay state,
  array bytes in a file copy, index/catalogue mismatch), write guard; synthetic controls (ladder orders,
  identical/NaN/non-monotone/out-of-band levels, no cancellation credit, two-mode matrix pencil, stable vs
  level-only components, amplitude-only levels must stay unquantified, taper own widths, resolved vs
  window-limited linewidths against the exact one-sided Lorentzian, blended lines, 3-packet train, single and
  double packets, merged close packets, two-mode beat not pulse-like, no spurious pulse before a sharp onset,
  below-floor packet, constant-modulus cavity, BH-deficit removal and delayed copy); library regressions
  (floors vs library budgets within 25%, OWA = frozen notebook, hierarchy shift, QH loop recurrence, classes,
  mode recovery, BH-mode amplitude identity, claim inputs accepted-only, deterministic recomputation).
* Outputs: `signatures/results/signatures.json`; `signature-atlas/atlas.json`, `atlas_entries.csv`,
  `CLAIMS.md`, `figures/fig1…fig7`, `README.md`, `NARRATIVE.md`, this file.
* No file under `baseline/` or `response-library/` was modified; the write guard refuses both.

## 2. Donor branch (`claude/signature-analysis` @ e9090e0, read-only)

Verified in a scratch export: 190 passed only with a NumPy-2 shim; as is, under NumPy 1.26.4, 31 failed +
7 errors (all `numpy.trapezoid`). Reused as design (re-implemented, not copied): three-level ladder with
roundoff refusal and non-finite refusal; no-cancellation residual composition; causal onset t_c(n);
interface/barrier plane conventions and L = R_b R_i at a common plane; "modal shift only with a branch
proof"; BH-deficit idea; evidence-table classes with "not run ≠ passed". Replaced, with the reason:

| Donor element | Problem found | Replacement |
|---|---|---|
| scalar observable ladder | an order outside ±0.5 made the observable NOT_CONVERGED (unusable) even at 1e-9 relative change | NON_ASYMPTOTIC with the conservative level spread max(d_cm, d_mf) |
| spectral width test vs 2π/T | ignores the taper (Hann is 1.44×2π/T wide) | measured own FWHM of the taper; WINDOW_LIMITED below 1.5× |
| line–pole association max(FWHM/2, 2π/T) | broad lines claimed poles 0.08 away; sidelobes of truncated long-lived lines associated | sidelobe (taper-leakage) rejection; tolerance max(0.5 own width, 0.25 FWHM); one line per pole |
| pulse separation ≥ 1.5× BH prompt width (54 M) | excludes short-period echoes by construction | valley ≤ 0.5 + spacing ≥ 2 carrier periods + duty ≤ 0.5 |
| analytic (Hilbert) envelope for pulses | non-local leakage created "pulses" at 1e-5 of a nearby packet where |r| ~ 1e-10 (found on WH 2.0005, BS) | local crest envelope; analytic envelope only for timing |
| single damped sinusoid in windows at the BH ringdown | cannot represent multi-pole WH ringing; wrong time | matrix pencil on the late residual with start/level stability |
| BH-deficit f_E on the full residual | degenerate: a delayed damped sinusoid is a rescaled one (BS: f_0 = 0.992, f_E = 0.98 → wrongly CLEARED) | zero-lag fraction decides; delayed copy fitted to the remainder |

Not ported: baseline adapter/targets, mismatch, detector proxy, pairwise, source-width, stored-K actions.

## 3. Development corrections (made before any claim was frozen; record for audit)

1. Matrix-pencil start variants whose window holds < 40 M of signal are dropped (≥ 3 must remain): GS 0.40
   decays to its floor by 270 M. 2. Crest envelope and control floor in pulses (above). 3. BH-deficit logic
   (above). 4. Sidelobe rejection and tighter association (above). 5. Trapping qualifier added (decay time of
   the slowest cavity pole vs 2× the BH n = 0 decay time). 6. CAV split into damping (CAV-1) and phase
   (CAV-2), both thresholds unchanged; CAV-2 fails for one pole and is reported so. 7. Test specifications
   corrected (A_ref expectation, ladder spread, exact one-sided Lorentzian, realistic level convergence); no
   code tolerance was loosened to pass a test.

## 4. Results and status (numbers in atlas.json)

| Claim | Status | Core evidence |
|---|---|---|
| GS-1 time-domain pole = verified GS pole | internal consistency | Δω ≤ 2.2e-6, within 3× combined σ at all 4 points |
| GS-2 pole lower and longer-lived with compactness | established | decay 9.0, 15.7, 40.0, 285 M; |L| 0.41 → 0.90 |
| WH-1 verified WH poles recovered | internal consistency | Δω ≤ 6e-8; unseen poles have |Im ω| ≥ 0.13 |
| WH-2 lifetime grows as r0 → 2M | established | 170, 754, 7.2e3, 1.5e5 M |
| CAV-1 damping = leakage per round trip (Q ≥ 10) | internal consistency | 10/10 within 5% |
| CAV-2 resonance phase (Q ≥ 10) | not established | 9/10; WH 2.0005 Mω = 0.389: 0.17 rad |
| BHQ-1 no BH ringing in late GS/WH/BS signals | established | residual BH-mode amplitude = BH's to 1e-3; none in ECO totals |
| BS-1 stellar response, missing BH ringing | established | f_0 = 0.992, c_0 = −1.005; prompt 0.38–0.47 A_ref |
| QH-1 hierarchy = pure delay 8 ln(E_Pl M) | internal consistency | 36.84135 vs 36.84136 M; mismatch 6e-7, 9e-8 |
| QH-2 weak delayed packet, one recurrence at 1e8 | established | 2nd packet: suppression 2% after L∗c; ratio 0.0099 vs 0.0099 |
| NEG-1 no clean echo train in E0 | negative | pulse counts stable on 3 levels |
| CTL-1 poles/classes independent of width and observer (targeted) | established | 12 control rows; largest relative pole change 1.1e-6 (within 3σ); amplitudes ×0.53–1.63 |
| UNL-1 unlisted components are poles (targeted) | internal consistency | library solver seeded from the TD values; Δ ≤ 1.1e-6; one parity each |
| QH-3 clean echo train to 1000 M at 1e8 (targeted) | established | 5 packets on 3 levels; scatter 0.08; L∗c leaves 0.009–3.4% of packets 2–5 |
| UNT-2 | untested | modal shifts vs BH overtones undefined |

## 5. Open limitations

* Controls cover the four B0 points only; the edge points (GS 0.49, WH 2.0005) and the QH hierarchy identity
  under other sources were not re-run. Only the production sequences were re-run for the controls (no library
  systematic controls), so the control floors have no control term.
* The long QH record exists only for E_Pl M = 10^8; its classification uses the E0 rules unchanged, and it uses
  `scattering_x_right` = 600 instead of the production 200 (reason in §7).
* BS: no independent waveform method (library gap); fixed-background axial test field only.
* No exhaustive pole search: the lists (library + UNL-1) remain non-exhaustive.
* The control-term propagation to scalar observables is not done (controls enter the waveform floors only);
  for the claims above the controls are ≤ 2e-6 of the observable.

## 6. Files to audit first

`signatures/eco_signatures/adapter.py` (every refusal), `evidence.py` (`window_evidence` composition and
controls), `ringing.py` (`extract` stability rule, `compare_with_modes`), `cavity.py` (sign/plane convention
vs `response-library/eco_library/reflection.py`), `pulses.py` (`detect`), `qh.py` + `delays.py` (the
rfft-conjugate convention in `qh_loop_consistency`), `classify.py`, `atlas.py` (claim conditions), and the
figures against the numbers in `atlas.json`.

## 7. Targeted additions (run after the first commit; not version 1)

Runs (outputs in `signatures/runs/`, untracked; commands in `signatures/README.md`), all with the library's own
production code, unchanged:

* **Controls** `S3-B0`, `S5-B0`, `O120-B0`: `python -m eco_library offfiducial plan --experiment sigma=3 | sigma=5 |
  observer=120`, then `run --only` the 18 production labels (three levels of GS, WH, BS, QH and the BH/BHGS
  references). Every record check passed. The runner's default wall-time budget (150 s) left `QH_fine` pending
  in each block; it was resumed with `--budget 3600` (same job, reused archives verified by the runner).
  `controls.py` turns the archives into analysis records (O120 at retarded time t − 25 M, the library's
  convention) and compares every observable with the E0 entry; → `results/controls.json`, claim CTL-1.
* **Unlisted poles**: `rootcheck.py` seeds `eco_library.modes.solve` (exact pole condition, library tolerance)
  with each unlisted time-domain component and runs `variation` with `CONTOUR_VARIANTS`; WH tries both
  parities; → `results/unlisted_poles.json`, claim UNL-1.
* **Long QH record**: `signatures/scripts/qh_long_record.py` calls `run_quantum_horizon` for E_Pl M = 1e8 at the
  three levels with t_end 1000, x_left −480, x_right 640, source_t_end 1150, source_x_left −600 (every run check
  passed, including both boundary-causality checks). A first run with the production `scattering_x_right` = 200
  showed a resolution-independent packet at 732 M (2.3e-7 A_ref). Coarse reruns with 300 and 600 moved it to
  932 M and beyond 1000 M, as a weak reflection at the plane-wave start plane predicts (delays ≈ 2(x_R − 95) and
  ≈ 2x_R + τ_b after each packet). The analysed record therefore uses x_R = 600. Inside E0 the same effect is the
  library's `QH_RADIUS300` control (1.6e-6 relative in [190, 500] M; pointwise ≤ 4e-9 A_ref up to 500 M), already
  in the QH floors, so no E0 claim changes. → `results/qh_long.json` (with the start-plane test), claim QH-3.

Development corrections in this step: the CTL-1 condition first required poles for QH, which has none by
construction; it now judges QH on class and delay (no threshold changed). A tick-label string bug in the new
figure was fixed. Tests: `tests/test_targeted.py` (5 tests) reads the stored results back; suite 42 passed.

Additional files to audit: `signatures/eco_signatures/controls.py` (retarded-time shift, comparison rule),
`rootcheck.py` (consistency rule), `signatures/scripts/qh_long_record.py` (settings), `results/qh_long.json`
(`scattering_plane_test`), and `figures/fig8_controls.png`, `fig9_qh_long.png`.
